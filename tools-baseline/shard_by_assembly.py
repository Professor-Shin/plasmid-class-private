"""Split one dataset split into per-assembly FASTA files, one per Slurm array task.

Why per assembly and not per fragment or one big file: Platon and MOB-recon are
built to take *the contigs of one draft assembly*, so the fragments of one
isolate belong together rather than scattered among unrelated sequences. The
fragments tile each replicon without overlap, so a shard really is a contig set
rather than an arbitrary batch.

What a shard is NOT, and this matters when reading the results: a complete draft
assembly. The dataset splits at cluster/replicon level, not assembly level, so an
isolate's chromosome and its plasmids can land in different splits - 112 of the
500 assemblies do span splits. In the test split that leaves 70 of 116 shards
holding only chromosome fragments, 42 holding only plasmid fragments, and 4
holding both, with a median of half the isolate's replicons present. A
plasmid-only shard is an easier input than a real assembly and a chromosome-only
shard a harder one, and neither is the input these tools were designed for.
`analysis/dataset_stats.py` measures this (dataset_shard_composition.csv) and the
report carries the table next to the tool results.

116 shards of a few Mbp each is also a convenient array size.

Outputs in shard_dir:
    <assembly_accession>.fasta   the shard, FASTA with fragment ids as contig ids
    manifest.csv                 one row per shard; Slurm array index i reads line i+1
    fragment_index.csv           one row per fragment; the join key for the collectors

The FASTA is streamed, never loaded: test.fasta alone is 367 MB.
"""

from __future__ import annotations

import argparse
import collections
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from toolbase import cfg  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=None)
    ap.add_argument("--split", default=None,
                    help="override config's split (test by default)")
    ap.add_argument("--force", action="store_true",
                    help="rewrite shards that already exist")
    args = ap.parse_args()

    conf = cfg.load_config(args.config)
    data, _ = cfg.use_baseline_metrics()
    split = args.split or conf["split"]
    dataset_dir, shard_dir = Path(conf["dataset_dir"]), Path(conf["shard_dir"])
    log = lambda m: print(m, flush=True)  # noqa: E731

    table = data.load_table(dataset_dir, split)
    key = conf["shard_by"]
    log(f"{split}: {len(table):,} fragments, {table[key].nunique()} {key} values, "
        f"{int((table['label'] == 1).sum())} plasmid "
        f"({(table['label'] == 1).mean():.2%}), {table['length'].sum() / 1e6:.1f} Mbp")

    # The fragment-level index every collector joins against. Writing it here, from
    # the same table that drove the sharding, is what lets the collectors assert
    # that no fragment was lost between sharding and scoring.
    index_cols = [c for c in ("fragment_id", "replicon_id", "assembly_accession",
                              "replicon_type", "label", "length", "length_bucket",
                              "cluster_id", "gc_content") if c in table.columns]
    index = table[index_cols].copy()
    index["shard"] = table[key]
    index.to_csv(shard_dir / f"fragment_index_{split}.csv", index=False)
    log(f"wrote {shard_dir / f'fragment_index_{split}.csv'}")

    # Fragment id -> shard, so the single streaming pass can route each record.
    shard_of = dict(zip(table["fragment_id"], table[key]))
    order = list(dict.fromkeys(table[key]))          # first-appearance order, stable

    existing = {p.stem for p in shard_dir.glob("*.fasta")}
    if existing and not args.force:
        wanted = set(order)
        if wanted <= existing:
            log(f"all {len(wanted)} shards already present; use --force to rewrite")
            write = False
        else:
            log(f"{len(wanted - existing)} of {len(wanted)} shards missing; rewriting all "
                "(a partially written shard cannot be detected from its name alone)")
            write = True
    else:
        write = True

    if write:
        for stale in shard_dir.glob("*.fasta"):
            stale.unlink()
        t0 = time.time()
        # One open handle per shard does not scale. v1 had 116 shards; v3 test has
        # 5,470 and the soft nofile limit is 1,024 (hard 4,096, so raising it would
        # not have been enough either) - job 442993 died with EMFILE after 1,021
        # shards. The FASTA is emitted in CSV order and the CSV is grouped by
        # assembly (measured on v3 test: 5,470 runs for 5,470 distinct accessions,
        # none revisited), so a small cache evicts only handles that are finished.
        # Reopening with "ab" is safe because every stale *.fasta was unlinked just
        # above; truncating here would silently drop a revisited shard's earlier
        # fragments if the ordering ever changed.
        max_open = 64
        handles = collections.OrderedDict()
        shards_written = set()

        def handle_for(shard):
            fh = handles.get(shard)
            if fh is not None:
                handles.move_to_end(shard)
                return fh
            while len(handles) >= max_open:
                handles.popitem(last=False)[1].close()
            fh = handles[shard] = open(shard_dir / f"{shard}.fasta", "ab")
            shards_written.add(shard)
            return fh

        try:
            written, expected = 0, table["fragment_id"].to_numpy()
            for i, (name, seq) in enumerate(data.iter_fasta(dataset_dir / f"{split}.fasta")):
                # Same guard the other scripts use: the FASTA and the CSV must be in
                # the same order, or every downstream label would be shifted.
                if i >= len(expected) or name != expected[i]:
                    raise ValueError(
                        f"{split}: FASTA record {i} is {name}, CSV says "
                        f"{expected[i] if i < len(expected) else '<past end>'}")
                fh = handle_for(shard_of[name])
                fh.write(b">" + name.encode() + b"\n")
                for off in range(0, len(seq), 70):
                    fh.write(seq[off:off + 70] + b"\n")
                written += 1
                if written % 5000 == 0:
                    log(f"  {written:,}/{len(expected):,} fragments "
                        f"({time.time() - t0:.0f}s)")
            if written != len(expected):
                raise ValueError(f"{split}: wrote {written} fragments, CSV holds "
                                 f"{len(expected)}")
        finally:
            for fh in handles.values():
                fh.close()
        log(f"wrote {len(shards_written)} shards in {time.time() - t0:.0f}s")

    # The manifest IS the array mapping: task $SLURM_ARRAY_TASK_ID reads line i+1.
    # Grouped once rather than a `table[key] == shard` scan per shard: that is
    # O(shards x rows), which cost nothing at v1's 116 shards and is 5,470 full
    # passes over 60,665 rows on v3.
    grouped = table.groupby(key, sort=False)
    n_fragments = grouped.size()
    n_plasmid = grouped["label"].apply(lambda col: int((col == 1).sum()))
    total_bp = grouped["length"].sum()

    rows = []
    for shard in order:
        path = shard_dir / f"{shard}.fasta"
        rows.append({
            "shard": shard,
            "n_fragments": int(n_fragments[shard]),
            "n_plasmid": int(n_plasmid[shard]),
            "bp": int(total_bp[shard]),
            "fasta": path.name,
            "fasta_bytes": path.stat().st_size if path.exists() else 0,
        })
    manifest = pd.DataFrame(rows)
    manifest.to_csv(shard_dir / "manifest.csv", index=False)

    if manifest["n_fragments"].sum() != len(table):
        raise SystemExit("manifest does not account for every fragment")
    log(f"\nwrote {shard_dir / 'manifest.csv'}: {len(manifest)} shards, "
        f"{manifest['n_fragments'].sum():,} fragments, {manifest['bp'].sum() / 1e6:.1f} Mbp")
    log(f"  fragments/shard  min {manifest['n_fragments'].min()} "
        f"median {manifest['n_fragments'].median():.0f} "
        f"max {manifest['n_fragments'].max()}")
    log(f"  Mbp/shard        min {manifest['bp'].min() / 1e6:.2f} "
        f"median {manifest['bp'].median() / 1e6:.2f} "
        f"max {manifest['bp'].max() / 1e6:.2f}")
    log(f"\nsubmit the arrays as 1-{len(manifest)}")


if __name__ == "__main__":
    main()
