"""Gather every blastn shard into one fragment-level table.

Reads out_dir/blastn/<shard>/blastn.csv for each shard in the manifest and
reproduces, line for line, the two numbers PLASMe derives from the same file
(PLASMe.py:229-262) and no others:

    reported    the contig has at least one hit whose coverage exceeds min_cov
    identity    best hit's percent identity / 100          (blastn field 3)
    coverage    best hit's alignment length / contig length (field 4 / index)

Three details are copied from PLASMe rather than chosen here, because the point
of this table is to BE PLASMe's first stage:

  * "best hit" is the FIRST line blastn prints for a query, not the highest
    identity. blastn orders its hits per query by bitscore, and PLASMe takes
    the first and skips the rest (`if query in query_set: continue`).
  * the coverage denominator is the contig's own length, taken from
    fragment_index_<split>.csv, not the alignment's reference length.
  * min_cov is 0.0, not the 0.15 in PLASMe's signature: PLASMe.py:571 passes
    0.0 from the CLI, so the only contigs dropped are those with no alignment.

NOT reproduced: the taxonomy order and the overlap-region string. Both need
plsdb_taxon.tsv and plas_overlap.csv, neither feeds identity or coverage, and
neither is used by any rule scored off this table. Adding them later must not
change the three columns above.

An empty blastn.csv is a result (nothing in the shard resembles PLSDB), so its
fragments appear with reported=False, not as missing rows. A shard with no
.done sentinel is fatal, as in the other collectors: blastn writes its output
file before it has finished, so the file's presence is not proof it ran.

Writes results_dir/predictions_blastn_<split>.csv.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from toolbase import cfg  # noqa: E402

MIN_COV = 0.0  # PLASMe.py:571


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=None)
    ap.add_argument("--split", default=None)
    ap.add_argument("--allow-missing-shards", action="store_true",
                    help="warn instead of failing when a shard carries no .done")
    args = ap.parse_args()

    conf = cfg.load_config(args.config)
    split = args.split or conf["split"]
    # load_config already resolves every path key against the config's own
    # directory and creates the three output roots (toolbase/cfg.py:24-31).
    shard_dir = Path(conf["shard_dir"])
    out_dir = Path(conf["out_dir"]) / "blastn"
    results_dir = Path(conf["results_dir"])
    log = lambda m: print(m, flush=True)  # noqa: E731

    index = pd.read_csv(shard_dir / f"fragment_index_{split}.csv")
    manifest = pd.read_csv(shard_dir / "manifest.csv")
    length_of = dict(zip(index["fragment_id"], index["length"]))

    best: dict[str, tuple[float, float]] = {}
    missing, empty = [], 0

    for shard in manifest["shard"]:
        d = out_dir / str(shard)
        if not (d / ".done").exists():
            missing.append(str(shard))
            continue
        path = d / "blastn.csv"
        if path.stat().st_size == 0:
            empty += 1
            continue
        seen: set[str] = set()
        with open(path) as fh:
            for line in fh:
                f = line.split()
                q = f[0]
                if q in seen:          # first line per query wins, as PLASMe does
                    continue
                seen.add(q)
                qlen = length_of.get(q)
                if qlen is None:
                    raise SystemExit(
                        f"FATAL: blastn reported contig {q!r} in shard {shard}, which "
                        f"fragment_index_{split}.csv does not list. The shards and the "
                        "index came from different runs of 10_shard.sh.")
                cov = int(f[3]) / qlen
                if cov <= MIN_COV:
                    continue
                best[q] = (float(f[2]) / 100.0, cov)

    if missing:
        msg = (f"{len(missing)} of {len(manifest)} shards carry no .done sentinel "
               f"(first: {', '.join(missing[:5])})")
        if not args.allow_missing_shards:
            raise SystemExit(
                f"FATAL: {msg}\n"
                "       Resubmit; 18_blastn.sh skips shards that already carry one.")
        log(f"WARNING: {msg}")

    out = index.copy()
    out["reported"] = out["fragment_id"].isin(best)
    out["identity"] = out["fragment_id"].map(lambda q: best.get(q, (float("nan"),))[0])
    out["coverage"] = out["fragment_id"].map(
        lambda q: best[q][1] if q in best else float("nan"))

    if out["fragment_id"].duplicated().any():
        raise SystemExit("FATAL: a fragment id appears more than once in the index")
    if len(out) != len(index):
        raise SystemExit("FATAL: the join changed the row count")

    dest = results_dir / f"predictions_blastn_{split}.csv"
    out.to_csv(dest, index=False)

    n = len(out)
    r = int(out["reported"].sum())
    log(f"{split}: {n:,} fragments, {r:,} aligned to PLSDB ({r / n:.2%}), "
        f"{empty:,} of {len(manifest):,} shards aligned nothing")
    log(f"wrote {dest}")


if __name__ == "__main__":
    main()
