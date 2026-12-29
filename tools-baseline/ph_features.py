"""Dump PlasmidHunter's gene-content profile for a BATCH of shards.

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

WHY A BATCH AND NOT ONE SHARD. Measured on 20 ordinary train shards (235
contigs), one call per shard costs 54.8 CPU-s and one call over all twenty
costs 120.0 CPU-s - a 9.1x difference, because the cost is dominated by a fixed
per-call charge, mostly loading the 1.57 GB DIAMOND database. Fitting the two
points gives 51.4 CPU-s fixed plus 0.29 CPU-s per contig, so the train split's
23,305 shards would cost 355 CPU-hr one at a time and about 38 CPU-hr batched.
Contigs are independent in this pipeline - Prodigal runs per sequence and
DIAMOND aligns each protein on its own - so batching changes the cost and
nothing else.

WHAT IS WRITTEN, per batch:

    hits.tsv.gz    <fragment_id>\t<gene_id>,<gene_id>,...   one line per contig
                   WITH at least one hit; a contig that hit nothing carries no
                   line, exactly as it carries no row in predictions.tsv
    dropped.txt    contigs the <1 kb filter removed - the released tool cannot
                   tell these apart from "accepted and hit nothing"
    processed.txt  EVERY fragment id the batch saw, hit or not. This is what
                   makes completeness checkable: without it, a batch that died
                   after writing an empty hits.tsv.gz is indistinguishable from
                   a batch where nothing aligned.

Hits are written with their multiplicity collapsed, because `list_to_df` in
PlasmidHunter.functions does `df[df>0] = 1`: the model only ever sees presence.
"""
from __future__ import annotations

import argparse
import gzip
import shutil
from pathlib import Path

from Bio import SeqIO
from PlasmidHunter.functions import filter_fasta, gene_content_profile, prodigal


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta-list", required=True,
                    help="file of shard FASTA paths, one per line")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--database", required=True)
    ap.add_argument("--cpu", type=int, default=4)
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    paths = [Path(p) for p in Path(args.fasta_list).read_text().split() if p]
    if not paths:
        raise SystemExit(f"FATAL: {args.fasta_list} lists no FASTA")

    merged = out / "batch.fasta"
    with open(merged, "w") as fh:
        for p in paths:
            if not p.is_file():
                raise SystemExit(f"FATAL: missing shard FASTA {p}")
            shutil.copyfileobj(open(p), fh)

    all_ids = [rec.id for rec in SeqIO.parse(str(merged), "fasta")]
    if len(set(all_ids)) != len(all_ids):
        raise SystemExit("FATAL: a fragment id appears in more than one shard of "
                         "this batch; the hits file would be ambiguous")
    (out / "processed.txt").write_text("\n".join(all_ids) + "\n", encoding="utf-8")

    kept = out / "input.fasta"
    n = filter_fasta(str(merged), str(kept), 1000)
    kept_ids = {rec.id for rec in SeqIO.parse(str(kept), "fasta")}
    dropped = [i for i in all_ids if i not in kept_ids]
    (out / "dropped.txt").write_text("\n".join(dropped) + ("\n" if dropped else ""),
                                     encoding="utf-8")
    merged.unlink()
    print(f"{len(paths)} shards: {len(all_ids)} contigs, {n} >= 1 kb, "
          f"{len(dropped)} dropped", flush=True)

    if n == 0:
        with gzip.open(out / "hits.tsv.gz", "wt", encoding="utf-8"):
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
