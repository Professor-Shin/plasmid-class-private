#!/usr/bin/env python3
"""Refuse to ship a dataset that repeats a defect we already paid for.

Every gate here is a property the 500-assembly build got wrong and that was only
noticed afterwards, by hand, once model numbers looked strange. Each one is cheap
to check and expensive to miss, so the build fails instead of the report.

    python server/_audit_gates.py                       # current mixed dataset
    python server/_audit_gates.py --dataset-dir ... --min-test-plasmid-replicons 300
    python server/_audit_gates.py --warn-only           # report, exit 0

Exit code is the number of failed gates (0 = all pass), capped at 125.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SPLITS = ("train", "validation", "test")


def tvd(a: pd.Series, b: pd.Series) -> float:
    """Total variation distance between two categorical distributions."""
    j = pd.concat([a.value_counts(normalize=True).rename("a"),
                   b.value_counts(normalize=True).rename("b")], axis=1).fillna(0.0)
    return float((j["a"] - j["b"]).abs().sum() / 2)


def cohens_d(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 2 or len(y) < 2:
        return float("nan")
    pooled = np.sqrt((x.var(ddof=1) + y.var(ddof=1)) / 2)
    return float("nan") if pooled == 0 else float((x.mean() - y.mean()) / pooled)


def load(dataset_dir: Path) -> pd.DataFrame:
    frames = []
    for s in SPLITS:
        p = dataset_dir / f"{s}.csv"
        if not p.exists():
            sys.exit(f"FATAL: missing {p}")
        frames.append(pd.read_csv(p).assign(split=s))
    d = pd.concat(frames, ignore_index=True)
    d["genus"] = d["organism_name"].astype(str).str.split().str[0]
    return d


def build_gates(d: pd.DataFrame, reps: pd.DataFrame | None, args) -> list[tuple]:
    """Each gate: (name, passed, observed, expected)."""
    gates: list[tuple] = []

    # 1 - an isolate must not contribute sequence to two splits. The 500-assembly
    #     build had 112 of 500 straddling, putting 90% of test plasmids' own host
    #     chromosomes into train.
    n_cross = int((d.groupby("assembly_accession")["split"].nunique() > 1).sum())
    gates.append(("assembly ไม่ข้าม split", n_cross == 0, f"{n_cross} assemblies", "0"))

    # 2 - identical sequence on both sides of the split is leakage whatever the
    #     clustering said.
    if "sequence_sha256" in d:
        n_h = int((d.groupby("sequence_sha256")["split"].nunique() > 1).sum())
        gates.append(("ไม่มี sequence hash ซ้ำข้าม split", n_h == 0, f"{n_h} hashes", "0"))

    # 3 - replicon and cluster must not straddle either (step06 guarantees it;
    #     the gate is here to catch a future change that silently stops doing so).
    for col, label in (("replicon_id", "replicon"), ("cluster_id", "cluster")):
        if col in d:
            n = int((d.groupby(col)["split"].nunique() > 1).sum())
            gates.append((f"{label} ไม่ข้าม split", n == 0, f"{n}", "0"))

    # 4 - train and test must be drawn from a comparable taxonomic mix. At 0.639
    #     the two splits were effectively different corpora.
    t = tvd(d.loc[d.split == "train", "genus"], d.loc[d.split == "test", "genus"])
    gates.append(("genus TVD(train,test)", t < args.max_genus_tvd,
                  f"{t:.3f}", f"< {args.max_genus_tvd}"))

    # 5 - the main composition signal must at least point the same way in every
    #     split. Train had plasmids GC-poor (d=-0.175) and test GC-rich (d=+0.097),
    #     which is why the GC-only baseline scored a NEGATIVE MCC.
    ds = {}
    for s in SPLITS:
        g = d[d.split == s]
        ds[s] = cohens_d(g.loc[g.label == 1, "gc_content"].to_numpy(),
                         g.loc[g.label == 0, "gc_content"].to_numpy())
    #     A sign is only worth comparing when there is an effect to have one.
    #     v2 came out tra=+0.020 val=+0.270 tes=-0.035: the flip between +0.020
    #     and -0.035 is noise, and an all-same-sign test calls it a failure -
    #     reporting the confound's near-disappearance, which is what the whole
    #     rebuild was for, as a defect to go and "fix".
    #
    #     But a floor applied to every split is worse than no floor: under it
    #     the v1 case passes, because only train (-0.175) clears 0.10 and one
    #     split trivially agrees with itself. That case is the reason this gate
    #     exists.
    #
    #     The model learns the direction from train, so train decides whether
    #     there is anything to contradict. Below the floor nothing is learnable
    #     and the other splits' signs cannot mislead; above it, every split must
    #     agree - including one near zero, since a feature that carries a real
    #     effect in train and none in test does not transfer either.
    d_tr = ds.get("train", float("nan"))
    vals = {k: v for k, v in ds.items() if not np.isnan(v)}
    if np.isnan(d_tr) or abs(d_tr) < args.gc_effect_floor:
        same = True
        want = f"train |d| < {args.gc_effect_floor} (ไม่มีทิศให้เรียน)"
    else:
        same = all((v > 0) == (d_tr > 0) for v in vals.values())
        want = f"ทุก split ไปทางเดียวกับ train ({d_tr:+.3f})"
    gates.append(("GC effect size ทิศเดียวกับ train", same,
                  " ".join(f"{k[:3]}={v:+.3f}" for k, v in vals.items()), want))

    # 6 - the test set needs enough INDEPENDENT positives. Fragments of one
    #     plasmid are pseudo-replicates; 416 of them came from 54 replicons.
    te = d[d.split == "test"]
    n_rep = int(te.loc[te.label == 1, "replicon_id"].nunique())
    gates.append(("test plasmid replicons", n_rep >= args.min_test_plasmid_replicons,
                  f"{n_rep}", f">= {args.min_test_plasmid_replicons}"))

    # 7 - and no single plasmid may dominate them. One replicon was 14.2% of all
    #     test positives, so dropping it alone moved every metric.
    c = te.loc[te.label == 1].groupby("replicon_id").size()
    share = float(c.max() / c.sum()) if len(c) else 0.0
    gates.append(("replicon เดียวกินสัดส่วน positive", share < args.max_replicon_share,
                  f"{share:.1%}", f"< {args.max_replicon_share:.0%}"))

    # 8 - a plasmid whose own host chromosome sits in another split is trained
    #     against its own genomic background. Should follow from gate 1, but it is
    #     the property we actually care about, so it is asserted directly.
    worst, worst_split = 1.0, "-"
    for s in SPLITS:
        g = d[d.split == s]
        pa = set(g.loc[g.label == 1, "assembly_accession"])
        ca = set(g.loc[g.label == 0, "assembly_accession"])
        if pa:
            frac = len(pa & ca) / len(pa)
            if frac < worst:
                worst, worst_split = frac, s
    gates.append(("positive ที่มี host chromosome ใน split เดียวกัน",
                  worst >= args.min_host_paired,
                  f"{worst:.0%} (แย่สุด: {worst_split})", f">= {args.min_host_paired:.0%}"))

    # 9 - class balance should reflect replicon biology, not replicon length.
    pos = float(d["label"].mean())
    gates.append(("positive rate", pos >= args.min_positive_rate,
                  f"{pos:.1%}", f">= {args.min_positive_rate:.0%}"))

    return gates


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset-dir", default="dataset pipeline1/data/dataset_mixed")
    ap.add_argument("--replicons", default="dataset pipeline1/data/metadata/replicons.csv")
    ap.add_argument("--max-genus-tvd", type=float, default=0.15)
    ap.add_argument("--gc-effect-floor", type=float, default=0.10,
                    help="|Cohen's d| ของ train ที่ต่ำกว่านี้ถือว่าไม่มีทิศให้เรียน")
    ap.add_argument("--min-test-plasmid-replicons", type=int, default=300)
    ap.add_argument("--max-replicon-share", type=float, default=0.05)
    ap.add_argument("--min-host-paired", type=float, default=0.90)
    ap.add_argument("--min-positive-rate", type=float, default=0.10)
    ap.add_argument("--warn-only", action="store_true", help="รายงานอย่างเดียว exit 0")
    args = ap.parse_args(argv)

    d = load(Path(args.dataset_dir))
    rp = Path(args.replicons)
    reps = pd.read_csv(rp, keep_default_na=False) if rp.exists() else None

    print(f"dataset   {args.dataset_dir}")
    print(f"          {len(d):,} fragments · {d['replicon_id'].nunique():,} replicons · "
          f"{d['assembly_accession'].nunique():,} assemblies\n")

    gates = build_gates(d, reps, args)
    width = max(len(g[0]) for g in gates)
    failed = 0
    for name, ok, observed, expected in gates:
        if not ok:
            failed += 1
        print(f"  {'PASS' if ok else 'FAIL'}  {name:<{width}}  {observed:>28}   (ต้องการ {expected})")

    print()
    if failed == 0:
        print("ทุก gate ผ่าน")
        return 0
    print(f"{failed} gate ไม่ผ่าน")
    if args.warn_only:
        print("(--warn-only: ไม่ทำให้ build ล้ม)")
        return 0
    return min(failed, 125)


if __name__ == "__main__":
    raise SystemExit(main())
