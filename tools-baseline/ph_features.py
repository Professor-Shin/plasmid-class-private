"""Dump PlasmidHunter's gene-content profile for one shard, instead of a prediction.

WHY. PlasmidHunter's released model is a Gaussian naive Bayes over a 630,200-wide
binary vector of "which reference gene families did this contig hit", and the
package throws that vector away: PlasmidHunter.py deletes its temp directory and
writes only predictions.tsv, so the 5,470 shards already scored on v3 test left
nothing a model could be refitted on. This runs the SAME featurisation and keeps
the profile.

IDENTICAL BY CONSTRUCTION. The three steps - the <1 kb filter, Prodigal in meta
mode, and DIAMOND at --max-target-seqs 1 --max-hsps 1 --evalue 1e-5 --id 30
--query-cover 70 - are not reimplemented here. `filter_fasta` and
`gene_content_profile` are imported from the installed PlasmidHunter.functions,
so a refit model and the released model see the same features or neither does.

WHAT IS WRITTEN. One gzipped TSV per shard, `hits.tsv.gz`:

    <fragment_id>\t<gene_id>,<gene_id>,...

A fragment with no DIAMOND hit carries no line, exactly as it carries no row in
predictions.tsv; the collector re-joins it as an all-zero vector. A fragment
below 1 kb is dropped by PlasmidHunter's own filter and is recorded in
`dropped.txt` so the collector can tell "shorter than the tool accepts" apart
from "accepted and hit nothing" - the released tool cannot, and reports both as
unclassified.

Hits are written with their multiplicity collapsed, because `list_to_df` in
PlasmidHunter.functions does `df[df>0] = 1`: the model only ever sees presence.
"""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

from Bio import SeqIO
from PlasmidHunter.functions import filter_fasta, gene_content_profile, prodigal


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--database", required=True)
    ap.add_argument("--cpu", type=int, default=4)
    args = ap.parse_args()

    fasta = Path(args.fasta)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    kept = out / "input.fasta"
    n = filter_fasta(str(fasta), str(kept), 1000)
    all_ids = [rec.id for rec in SeqIO.parse(str(fasta), "fasta")]
    kept_ids = {rec.id for rec in SeqIO.parse(str(kept), "fasta")}
    dropped = [i for i in all_ids if i not in kept_ids]
    (out / "dropped.txt").write_text("\n".join(dropped) + ("\n" if dropped else ""),
                                     encoding="utf-8")
    print(f"{fasta.name}: {len(all_ids)} contigs, {n} >= 1 kb, {len(dropped)} dropped",
          flush=True)

    if n == 0:
        with gzip.open(out / "hits.tsv.gz", "wt", encoding="utf-8") as fh:
            pass
        kept.unlink()
        print("no contig reaches 1 kb; wrote an empty profile", flush=True)
        return

    hits = gene_content_profile(str(kept), prodigal, args.database,
                                cpu=min(n, args.cpu))
    kept.unlink()

    with gzip.open(out / "hits.tsv.gz", "wt", encoding="utf-8") as fh:
        for contig, genes in hits.items():
            fh.write(f"{contig}\t{','.join(sorted(set(genes)))}\n")

    n_genes = len({g for genes in hits.values() for g in genes})
    print(f"wrote {out / 'hits.tsv.gz'}: {len(hits)} contigs with >=1 hit, "
          f"{n_genes} distinct gene families", flush=True)


if __name__ == "__main__":
    main()
