#!/usr/bin/env python3
"""Pick the assemblies the v2 dataset is built from - and simulate the choice first.

Replaces step01's blind ``species_balanced`` sampling. The difference that matters:
step01 drew 500 assemblies knowing only taxonomy, then downloaded them and found
out afterwards what replicons they held. This script can see the replicon
inventory *before* any genome is downloaded, because ``*_assembly_report.txt``
is a few kB and carries both molecule type and sequence length.

Two modes:

  --simulate            print what several target sizes would give. Reads
                        metadata only, writes nothing, takes seconds.
  (default)             write data/metadata/assemblies.csv for step02.

The inventory (``04_fetch_reports.sh`` -> ``05_ingest.sh``) is used when present.
Without it the script falls back to ``replicon_count`` from assembly_summary and
a per-genus estimate of chromosomes per assembly, which is what --simulate uses
before any report has been fetched.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Calibration for the fallback estimate: the real 500-assembly run produced 381
# plasmid replicons where the raw replicon_count estimate predicts ~533. Applied
# only when no inventory is available. Re-derive if the sampling strategy changes.
FALLBACK_CALIBRATION = 0.715
# Mean of min(fragments, cap) per plasmid at cap=8, measured on the 500-assembly
# dataset. Used only to predict fragment counts in --simulate.
PLASMID_FRAGS_AT_CAP8 = 4.48


def genus_of(series: pd.Series) -> pd.Series:
    return series.astype(str).str.split().str[0]


def load_pool(meta_dir: Path, summary: Path | None) -> pd.DataFrame:
    """The assemblies eligible for selection, with a plasmid-count column."""
    if summary and summary.exists():
        df = pd.read_csv(summary, low_memory=False)
    else:
        path = meta_dir / "assemblies_filtered_all.csv"
        if not path.exists():
            sys.exit(f"FATAL: no candidate pool. Expected {path} (step01) or --summary")
        df = pd.read_csv(path, low_memory=False)
    df["genus"] = genus_of(df["organism_name"])
    for col in ("replicon_count", "genome_size"):
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def attach_counts(pool: pd.DataFrame, inventory: Path, replicons: Path) -> tuple[pd.DataFrame, str]:
    """Add n_chromosome / n_plasmid. Exact from the inventory, estimated otherwise."""
    if inventory.exists():
        inv = pd.read_csv(inventory)
        agg = (inv.assign(is_p=inv["molecule_type"].eq("plasmid"))
                  .groupby("assembly_accession")
                  .agg(n_plasmid=("is_p", "sum"), n_replicon=("is_p", "size")))
        agg["n_chromosome"] = agg["n_replicon"] - agg["n_plasmid"]
        out = pool.merge(agg, on="assembly_accession", how="inner")
        return out, "inventory (exact)"

    # ---- fallback: estimate chromosomes per assembly from whatever we observed
    chr_per_genus = None
    if replicons.exists():
        r = pd.read_csv(replicons, keep_default_na=False)
        r = r[r["replicon_type"].isin(["chromosome", "plasmid"])].copy()
        r["genus"] = genus_of(r["organism_name"])
        per_asm = (r[r["replicon_type"] == "chromosome"]
                   .groupby("assembly_accession").size().rename("n"))
        gmap = r.drop_duplicates("assembly_accession").set_index("assembly_accession")["genus"]
        chr_per_genus = pd.DataFrame({"n": per_asm, "genus": gmap}).groupby("genus")["n"].mean()

    out = pool.copy()
    est = out["genus"].map(chr_per_genus) if chr_per_genus is not None else np.nan
    out["n_chromosome"] = pd.Series(est, index=out.index).fillna(1.0).clip(lower=1.0)
    out["n_plasmid"] = (out["replicon_count"] - out["n_chromosome"]).clip(lower=0) * FALLBACK_CALIBRATION
    return out, f"estimated from replicon_count (x{FALLBACK_CALIBRATION} calibration)"


def select(pool: pd.DataFrame, n: int, max_per_species: int, max_per_genus: int | None,
           seed: int) -> pd.DataFrame:
    """Quota sampling: shuffle once, then take under each cap, then truncate.

    Shuffling first and taking ``head`` per group is what makes the caps
    unbiased - without it the winner of each species is whichever row the
    source file happened to list first.
    """
    d = pool.sample(frac=1.0, random_state=seed)
    d = d.groupby("species_taxid", sort=False).head(max_per_species)
    if max_per_genus:
        d = d.groupby("genus", sort=False).head(max_per_genus)
    # No preference for plasmid-rich assemblies here, deliberately. Sorting by
    # n_plasmid and taking the head looks like a cheap way to get more positives,
    # but it selects a biased slice of the corpus: measured on this pool it drove
    # the positive rate from ~29% to 75%, which is not a property of RefSeq but
    # of the sort. The natural rate is the thing the dataset is supposed to report.
    return d.head(n)


def describe(sel: pd.DataFrame, cap: int) -> dict:
    pl = float(sel["n_plasmid"].sum())
    ch = float(sel["n_chromosome"].sum())
    test_pl = pl * 0.15
    frag = ch * cap + pl * PLASMID_FRAGS_AT_CAP8
    return {
        "assemblies": len(sel),
        "plasmid": pl,
        "chromosome": ch,
        "test_plasmid_replicons": test_pl,
        "ci_halfwidth_pts": 1.96 * np.sqrt(0.25 / test_pl) * 100 if test_pl > 0 else float("nan"),
        "fragments_at_cap": frag,
        "positive_rate": (pl * PLASMID_FRAGS_AT_CAP8 / frag) if frag else 0.0,
        "species": sel["species_taxid"].nunique(),
        "genera": sel["genus"].nunique(),
        "gbp": float(sel["genome_size"].sum()) / 1e9 if "genome_size" in sel else float("nan"),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--meta-dir", default="dataset pipeline1/data/metadata")
    ap.add_argument("--summary", default=None,
                    help="assembly_summary-derived pool; defaults to assemblies_filtered_all.csv")
    ap.add_argument("--target-n", type=int, default=1000)
    ap.add_argument("--max-per-species", type=int, default=2)
    ap.add_argument("--max-per-genus", type=int, default=0,
                    help="0 = auto (target_n/25, floor 30)")
    ap.add_argument("--cap", type=int, default=8, help="fragments per replicon, for prediction only")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--simulate", action="store_true", help="print a ladder and write nothing")
    ap.add_argument("--ladder", type=int, nargs="+",
                    default=[500, 1000, 1500, 2000, 3000, 4000, 5000])
    ap.add_argument("--out", default=None, help="default: <meta-dir>/assemblies.csv")
    args = ap.parse_args(argv)

    meta = Path(args.meta_dir)
    pool = load_pool(meta, Path(args.summary) if args.summary else None)
    pool, source = attach_counts(pool, meta / "replicon_inventory.csv", meta / "replicons.csv")
    print(f"pool            {len(pool):,} assemblies")
    print(f"replicon counts {source}")
    print(f"seed            {args.seed}  max_per_species={args.max_per_species}")

    def cap_genus(n: int) -> int:
        return args.max_per_genus or max(30, n // 25)

    if args.simulate:
        print(f"\n{'N':>7} {'plasmid':>9} {'chrom':>9} {'test_pl':>8} {'95%CI':>7} "
              f"{'frags':>10} {'pos':>6} {'genera':>7} {'Gbp':>6}")
        for n in args.ladder:
            s = describe(select(pool, n, args.max_per_species, cap_genus(n), args.seed), args.cap)
            if s["assemblies"] < n * 0.9:
                print(f"{n:>7}   (pool ให้ได้แค่ {s['assemblies']:,})")
                continue
            print(f"{n:>7} {s['plasmid']:>9,.0f} {s['chromosome']:>9,.0f} "
                  f"{s['test_plasmid_replicons']:>8,.0f} {'±'+format(s['ci_halfwidth_pts'],'.1f'):>7} "
                  f"{s['fragments_at_cap']:>10,.0f} {s['positive_rate']:>5.1%} "
                  f"{s['genera']:>7,} {s['gbp']:>6.1f}")
        print("\n(simulate: ไม่ได้เขียนไฟล์อะไร)")
        return 0

    sel = select(pool, args.target_n, args.max_per_species, cap_genus(args.target_n), args.seed)
    if len(sel) < args.target_n:
        print(f"WARN: ขอ {args.target_n:,} แต่ pool ให้ได้ {len(sel):,} หลังใส่ cap", file=sys.stderr)
    s = describe(sel, args.cap)
    print(f"\nselected        {s['assemblies']:,} assemblies "
          f"({s['species']:,} species, {s['genera']:,} genera)")
    print(f"predicted       {s['plasmid']:,.0f} plasmid / {s['chromosome']:,.0f} chromosome replicons")
    print(f"                ~{s['test_plasmid_replicons']:,.0f} plasmid replicons in test "
          f"(95% CI ±{s['ci_halfwidth_pts']:.1f} pts)")
    print(f"                ~{s['fragments_at_cap']:,.0f} fragments at cap={args.cap}, "
          f"positive rate {s['positive_rate']:.1%}")

    out = Path(args.out) if args.out else meta / "assemblies.csv"
    drop = [c for c in ("genus", "n_plasmid", "n_chromosome", "n_replicon") if c in sel]
    out.parent.mkdir(parents=True, exist_ok=True)
    sel.drop(columns=drop).to_csv(out, index=False)
    print(f"\nwrote           {out}  ({len(sel):,} rows) - step02 reads this next")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
