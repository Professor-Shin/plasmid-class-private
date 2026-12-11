"""Pick the chromosome fragments that make each genus look the same on both sides.

Why: 1,368 of the pool's genera carry chromosomes and no plasmid at all, because
plasmid carriage is phylogenetically uneven - Enterobacteriaceae and Borrelia
carry many, reduced-genome lineages carry none. A model can exploit that: learn
the genus, answer "chromosome", never look at the sequence. That shortcut dies
outside RefSeq, so a score that rests on it overstates what the model can do.

Matching within genus removes it. Measured on dataset_v2, no plasmid fragment
loses its match - every genus holding a plasmid also holds a chromosome, in all
three splits - so this costs nothing on the positive side.

The ratio is preserved rather than forced to 1:1. Keeping each split's own
chromosome:plasmid ratio means the matched arm differs from the full arm in the
genus mix and in nothing else; a 1:1 cap would change the class prior at the same
time and leave the comparison unable to say which change moved the metric.

Writes fragment id lists, not new datasets: the embedding cache stores
fragment_id in its meta (esm2/data.py META_KEYS), so the matched arm is a row
filter at training time and needs no re-embedding.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SPLITS = ("train", "validation", "test")


def match_one(d: pd.DataFrame, ratio: float | None, rng: np.random.Generator):
    d = d.copy()
    d["genus"] = d["organism_name"].astype(str).str.split().str[0]
    pos = d[d["label"] == 1]
    neg = d[d["label"] == 0]
    if len(pos) == 0 or len(neg) == 0:
        raise ValueError("split has only one class")

    r = (len(neg) / len(pos)) if ratio is None else ratio

    keep_neg: list[str] = []
    short = 0
    for genus, want_pos in pos.groupby("genus").size().items():
        avail = neg[neg["genus"] == genus]
        want = int(round(r * want_pos))
        if len(avail) <= want:
            keep_neg.extend(avail["fragment_id"].tolist())
            short += want - len(avail)
        else:
            pick = rng.choice(avail["fragment_id"].to_numpy(), size=want,
                              replace=False)
            keep_neg.extend(pick.tolist())

    # A plasmid genus with no chromosome would have to be dropped. Measured as
    # zero on dataset_v2; the count is reported rather than assumed.
    pos_genera = set(pos["genus"])
    neg_genera = set(neg["genus"])
    orphan_pos = pos[~pos["genus"].isin(neg_genera)]

    keep = pos[~pos["fragment_id"].isin(orphan_pos["fragment_id"])]
    ids = keep["fragment_id"].tolist() + keep_neg
    return ids, {
        "ratio_used": round(r, 4),
        "plasmid_in": len(pos),
        "plasmid_kept": len(keep),
        "plasmid_orphan": len(orphan_pos),
        "chromosome_in": len(neg),
        "chromosome_kept": len(keep_neg),
        "chromosome_short_of_quota": short,
        "genera_plasmid": len(pos_genera),
        "genera_chromosome": len(neg_genera),
        "positive_rate": round(len(keep) / max(len(ids), 1), 4),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset-dir", required=True)
    ap.add_argument("--out-suffix", default="genus_matched")
    ap.add_argument("--ratio", type=float, default=None,
                    help="chromosome:plasmid per genus; default = the split's own")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    ddir = Path(args.dataset_dir)
    if not ddir.is_dir():
        print(f"FATAL: {ddir} is not a directory", file=sys.stderr)
        return 1

    rows = []
    for split_i, split in enumerate(SPLITS):
        src = ddir / f"{split}.csv"
        if not src.exists():
            print(f"FATAL: {src} does not exist", file=sys.stderr)
            return 1
        d = pd.read_csv(src)
        for col in ("fragment_id", "organism_name", "label"):
            if col not in d.columns:
                print(f"FATAL: {src} has no column {col!r}", file=sys.stderr)
                return 1

        # str.hash is salted per process, so the split index is the offset.
        rng = np.random.default_rng(args.seed + split_i)
        ids, stats = match_one(d, args.ratio, rng)

        # Written in the dataset's own row order so the list is diffable and the
        # order carries no information about the sampling.
        order = d[d["fragment_id"].isin(set(ids))]["fragment_id"]
        out = ddir / f"{split}_{args.out_suffix}.ids"
        out.write_text("\n".join(order.tolist()) + "\n", encoding="utf-8")

        stats["split"] = split
        stats["fragments_in"] = len(d)
        stats["fragments_kept"] = len(order)
        rows.append(stats)
        print(f"{split:11s} {len(d):6d} -> {len(order):6d} fragments "
              f"(plasmid {stats['plasmid_kept']}, chromosome "
              f"{stats['chromosome_kept']}, positive rate "
              f"{stats['positive_rate']:.3f}, ratio {stats['ratio_used']})")
        if stats["plasmid_orphan"]:
            print(f"            WARNING {stats['plasmid_orphan']} plasmid "
                  f"fragments dropped: their genus has no chromosome")

    rep = pd.DataFrame(rows)[[
        "split", "fragments_in", "fragments_kept", "plasmid_in", "plasmid_kept",
        "plasmid_orphan", "chromosome_in", "chromosome_kept",
        "chromosome_short_of_quota", "genera_plasmid", "genera_chromosome",
        "ratio_used", "positive_rate"]]
    rep_path = ddir / f"{args.out_suffix}_summary.csv"
    rep.to_csv(rep_path, index=False)
    print(f"\nwrote {rep_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
