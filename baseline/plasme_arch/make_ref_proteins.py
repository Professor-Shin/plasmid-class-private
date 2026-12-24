"""Collect the nucleotide sequences PLASMe's protein clusters must be built from.

PLASMe builds its PC vocabulary from plasmid proteins only (Tang et al. 2023,
NAR 51:e83): 151,086 clusters out of 33,125 PLSDB plasmids. The published DB is
therefore derived from essentially all of RefSeq's plasmids, which includes the
replicons our test fragments were cut from. Running the released PLASMe against
our test set, or retraining on its DB, leaks. The paper says as much: for its own
benchmark it replaced the DB with the training set.

So the reference set here is the train split's plasmid replicons and nothing
else. Full replicons, not fragments, because that is what the paper clusters and
because a 1 kb fragment carries too few proteins to cluster usefully. That choice
means the PC vocabulary sees more sequence than the model's own inputs do; it is
a deliberate asymmetry and belongs in the write-up.

Writes --chunks FASTA files so prodigal can be run in parallel over them.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd


def open_maybe_gzip(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def read_fasta(path: Path):
    """Yield (id, sequence) without a Biopython dependency."""
    name, chunks = None, []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True,
                    help="replicons_split_<tag>.csv from step06 (v3: data/metadata_v3/replicons_split_v3.csv)")
    ap.add_argument("--split", default="train")
    ap.add_argument("--replicon-type", default="plasmid")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chunks", type=int, default=16)
    ap.add_argument("--fasta-root", default=None,
                    help="prepended to source_fasta when it is a relative path")
    args = ap.parse_args()

    meta = pd.read_csv(args.metadata)
    for col in ("split", "replicon_type", "sequence_id", "source_fasta", "length"):
        if col not in meta.columns:
            print(f"FATAL: {args.metadata} has no column {col!r}; "
                  f"found {sorted(meta.columns)}", file=sys.stderr)
            return 1

    want = meta[(meta["split"] == args.split)
                & (meta["replicon_type"] == args.replicon_type)]
    if want.empty:
        print(f"FATAL: no rows with split={args.split} "
              f"replicon_type={args.replicon_type}", file=sys.stderr)
        return 1

    root = Path(args.fasta_root) if args.fasta_root else None
    wanted_by_file: dict[Path, set[str]] = {}
    for src, sid in zip(want["source_fasta"], want["sequence_id"]):
        p = Path(src)
        if not p.is_absolute() and root is not None:
            p = root / p
        wanted_by_file.setdefault(p, set()).add(str(sid))

    missing = [p for p in wanted_by_file if not p.exists()]
    if missing:
        print(f"FATAL: {len(missing)} source FASTA files do not exist, e.g.\n"
              f"  {missing[0]}\n"
              f"pass --fasta-root if source_fasta is relative", file=sys.stderr)
        return 1

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    handles = [open(out_dir / f"ref_{i:02d}.fna", "w") for i in range(args.chunks)]

    # Round-robin by descending length so every chunk gets a similar workload;
    # prodigal time tracks base pairs, not record count.
    order = want.sort_values("length", ascending=False)
    target = {str(sid): i % args.chunks
              for i, sid in enumerate(order["sequence_id"])}

    found, total_bp = 0, 0
    for path, ids in sorted(wanted_by_file.items()):
        for name, seq in read_fasta(path):
            if name in ids:
                h = handles[target[name]]
                h.write(f">{name}\n")
                for i in range(0, len(seq), 70):
                    h.write(seq[i:i + 70] + "\n")
                found += 1
                total_bp += len(seq)
    for h in handles:
        h.close()

    print(f"replicons requested : {len(want)}")
    print(f"replicons written   : {found}")
    print(f"base pairs written  : {total_bp:,}")
    print(f"chunks              : {args.chunks} -> {out_dir}")
    if found != len(want):
        print(f"FATAL: {len(want) - found} replicon ids were not found inside "
              f"their source_fasta", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
