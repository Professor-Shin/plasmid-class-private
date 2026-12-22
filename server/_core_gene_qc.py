#!/usr/bin/env python3
"""Decide chromosome vs plasmid by GENE EVIDENCE, not by size.

This is the one idea taken from geNomad (Camargo et al. 2024, Nat Biotechnol).
Their rule: a scaffold carrying two or more bacterial/archaeal single-copy core
genes is a chromosome, whatever its length and whatever the annotation says.

It replaces the size cutoff we considered copying from PlasmidHunter
(chromosome >900 kbp / plasmid <600 kbp). Measured on the 500-assembly build,
that cutoff made the class imbalance WORSE (1:35.7 -> 1:51.9, because the
plasmids it removed were the largest and so produced 31% of all positive
fragments) and it deleted two genuine endosymbiont chromosomes - Candidatus
Portiera (358 kb) and Candidatus Kinetoplastidibacterium (822 kb) - whose
genomes are small for real biological reasons. A core-gene test keeps both,
because they still carry the core genes, while still catching the Burkholderia
multivorans third replicon, which is a chromid.

    python server/_core_gene_qc.py --shard 1 --n-shards 8     # one array task
    python server/_core_gene_qc.py --merge                    # combine + relabel

Needs prodigal and hmmsearch on PATH and $GTDB_MARKERS holding the HMMs
(bac120 / ar122 from GTDB). Resumable: an assembly with a finished hit table is
skipped.

NOT YET RUN AGAINST REAL DATA - written from the tool docs and geNomad's methods.
Validate on one shard before trusting a whole-corpus run; `--merge` prints the
known chromids it did and did not catch so that is a one-glance check.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

# Replicons we already know the answer for, used as a smoke test of the rule.
#
# Run 2026-12-10 (server/logs/smoke-core-gene.txt). The first two notes below
# said the opposite of what they say now: chr3 was written as a chromid the rule
# "ควรถูกจับ". It scored core=0, and that is the right answer - the third
# replicon of the B. cepacia complex was reclassified as the megaplasmid pC3
# (Agnoli 2012, PMC3911052): curing it leaves the cell viable, and a transposon
# screen puts ~10 essential genes on it against 358 on chromosome 1 (PMC5648868).
# RefSeq still files it under molecule_type=chromosome, so the stale label is
# NCBI's, not ours. Trinickia was split out of Burkholderia sensu lato and its
# 105 kb third replicon reads the same way.
#
# None of these three is labelled plasmid by RefSeq, so none of them can exercise
# the plasmid -> chromid path this file exists to apply. What they test is the
# other direction: that a small replicon is not called plasmid-like for being
# small. Portiera is the case that matters, and it is the reason the PlasmidHunter
# size cutoff was rejected.
KNOWN = {
    "GCF_023374435.1": "Burkholderia multivorans chr3 816 kb - megaplasmid pC3, core=0 ถูกแล้ว",
    "GCF_000292685.1": "Candidatus Portiera 358 kb - โครโมโซมจริง ต้องไม่ถูกตัด (เคสชี้ขาด)",
    "GCF_005280735.1": "Trinickia violacea chr3 105 kb - พลาสมิดโดยพฤตินัย core=0 ถูกแล้ว",
}


def need(tool: str) -> str:
    p = shutil.which(tool)
    if not p:
        sys.exit(f"FATAL: ไม่เจอ {tool} บน PATH - source env.sh แล้ว activate env ก่อน")
    return p


def contig_of(protein_id: str) -> str:
    """Prodigal names proteins '<contig>_<n>'. Contig ids contain underscores too."""
    return protein_id.rsplit("_", 1)[0]


def run_assembly(acc: str, fasta: Path, work: Path, hmm: Path, cpus: int) -> Path:
    """Predict proteins once per assembly, then score every contig against the HMMs."""
    out_tbl = work / f"{acc}.tbl"
    if out_tbl.exists() and out_tbl.stat().st_size > 0:
        return out_tbl
    work.mkdir(parents=True, exist_ok=True)
    faa = work / f"{acc}.faa"

    if not faa.exists() or faa.stat().st_size == 0:
        # -p meta because fragments and small replicons are far below the ~20 kb
        # Prodigal needs to train its own model on - the same reason Platon
        # switches to meta mode under 50 kb (tools-baseline/README.md).
        src = fasta
        decompressed = None
        if fasta.suffix == ".gz":
            src = decompressed = work / f"{acc}.fna"
            if not src.exists():
                with open(src, "wb") as fh:
                    subprocess.run(["gunzip", "-c", str(fasta)], stdout=fh, check=True)
        try:
            subprocess.run([need("prodigal"), "-m", "-p", "meta", "-q",
                            "-i", str(src), "-a", str(faa), "-o", os.devnull], check=True)
        finally:
            if decompressed is not None and decompressed.exists():
                decompressed.unlink()

    tmp = out_tbl.with_suffix(".tbl.part")
    subprocess.run([need("hmmsearch"), "--cut_ga", "--cpu", str(cpus),
                    "--tblout", str(tmp), "-o", os.devnull, str(hmm), str(faa)], check=True)
    tmp.replace(out_tbl)
    # Only the .tbl is read again - by --merge - and the resume check at the top
    # of this function keys off it, so neither intermediate is needed once it
    # exists. Kept, they come to roughly 13 GB of decompressed genomes and 4 GB
    # of proteins across 3,000 assemblies: more than the FASTA the whole build
    # downloaded, for files nothing reads.
    faa.unlink(missing_ok=True)
    return out_tbl


def parse_tbl(path: Path) -> dict[str, set[str]]:
    """contig -> set of distinct marker HMMs hit (one gene may hit one marker)."""
    hits: dict[str, set[str]] = {}
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 4:
                continue
            hits.setdefault(contig_of(f[0]), set()).add(f[3] if f[3] != "-" else f[2])
    return hits


def cmd_shard(args) -> int:
    reps = pd.read_csv(args.replicons, keep_default_na=False)
    status = pd.read_csv(args.download_status, keep_default_na=False)
    fa = status.set_index("assembly_accession")["fasta_path"].to_dict()

    accs = sorted(set(reps["assembly_accession"]))
    mine = [a for i, a in enumerate(accs) if i % args.n_shards == (args.shard - 1)]
    print(f"shard {args.shard}/{args.n_shards}: {len(mine):,} assemblies จาก {len(accs):,}")

    hmm = Path(args.hmm)
    if not hmm.exists():
        sys.exit(f"FATAL: ไม่เจอไฟล์ HMM ที่ {hmm} (ตั้ง $GTDB_MARKERS หรือ --hmm)")
    work = Path(args.work)
    done = 0
    for acc in mine:
        path = fa.get(acc, "")
        if not path or not Path(path).exists():
            print(f"  ข้าม {acc}: ไม่มี FASTA", file=sys.stderr)
            continue
        run_assembly(acc, Path(path), work, hmm, args.cpus)
        done += 1
        if done % 25 == 0:
            print(f"  {done}/{len(mine)}", flush=True)
    print(f"shard {args.shard} เสร็จ: {done} assemblies")
    return 0


def cmd_merge(args) -> int:
    reps = pd.read_csv(args.replicons, keep_default_na=False)
    work = Path(args.work)
    counts: dict[str, int] = {}
    checked: set[str] = set()
    for tbl in sorted(work.glob("*.tbl")):
        checked.add(tbl.stem)          # <assembly_accession>.tbl
        for contig, markers in parse_tbl(tbl).items():
            counts[contig] = len(markers)

    if not counts:
        sys.exit("FATAL: ไม่มีไฟล์ .tbl เลย - รัน --shard ให้ครบก่อน")

    reps["core_genes"] = reps["sequence_id"].map(counts).fillna(0).astype(int)
    reps["label_qc"] = reps["replicon_type"]
    reps["qc_evidence"] = ""

    hit = (reps["replicon_type"] == "plasmid") & (reps["core_genes"] >= args.min_core_genes)
    reps.loc[hit, "label_qc"] = args.relabel_as
    reps.loc[hit, "qc_evidence"] = ("core_gene_qc:" + reps.loc[hit, "core_genes"].astype(str)
                                    + f" single-copy core genes >= {args.min_core_genes}")

    # A replicon that was searched and simply has no core gene is absent from
    # counts, exactly like one whose assembly was never searched at all. Those
    # two mean opposite things - the first is the expected result for a plasmid,
    # the second is a hole in the QC - so they are counted apart. Reporting them
    # together once read as "43% unchecked" when nothing was missing.
    no_tbl = ~reps["assembly_accession"].isin(checked)
    zero_hit = (~no_tbl) & reps["sequence_id"].map(counts).isna()
    print(f"replicons ตรวจทั้งหมด        {len(reps):,}  (.tbl {len(checked):,} assemblies)")
    print(f"ไม่ได้ตรวจ (ขาด .tbl)         {int(no_tbl.sum()):,}"
          + ("   << รูใน QC ต้องเป็น 0" if no_tbl.any() else ""))
    zc = int((zero_hit & reps["replicon_type"].eq("chromosome")).sum())
    print(f"ตรวจแล้วไม่เจอ core gene   {int(zero_hit.sum()):,}"
          f"  (โครโมโซม {zc:,}"
          + ("  << น่าสงสัย" if zc else "") + ")")
    print(f"พลาสมิดที่ถูกเปลี่ยนป้าย      {int(hit.sum()):,} -> {args.relabel_as}")

    # An assembly whose core-gene set is all there but spread thin over many
    # records was never finished, whatever its assembly report says. The 168
    # GTDB markers are single-copy and sit together on the primary chromosome,
    # so a real genome puts almost all of them on one replicon: measured over
    # v3's 34,298 assemblies the median assembly total is 121 and the median
    # best single replicon is 120, p5 106. Finding the total but not the
    # concentration means the chromosome was cut into contigs.
    #
    # The two thresholds together are what makes this safe. A reduced genome -
    # Candidatus Carsonella at 0.16 Mb carries 12 markers in total - is below
    # BOTH, so it is never caught: it is complete, just small. Testing the
    # maximum alone would delete every endosymbiont in the set.
    per_asm = reps.groupby("assembly_accession")["core_genes"].agg(["sum", "max"])
    shattered = set(per_asm.index[(per_asm["sum"] >= args.min_assembly_core)
                                  & (per_asm["max"] < args.min_primary_core)])
    is_shattered = reps["assembly_accession"].isin(shattered)
    # Wins over chromid: the whole assembly is unusable, not this one replicon.
    reps.loc[is_shattered, "label_qc"] = "shattered"
    reps.loc[is_shattered, "qc_evidence"] = (
        "assembly_qc:core genes present but scattered "
        f"(assembly sum >= {args.min_assembly_core}, best replicon "
        f"< {args.min_primary_core})")
    print(f"assembly ที่แตกเป็นชิ้น        {len(shattered):,} "
          f"-> {int(is_shattered.sum()):,} replicons ถูกกันออก")
    for a in sorted(shattered):
        g = reps[reps["assembly_accession"] == a]
        print(f"  {a}  records={len(g):<4} sum={int(g['core_genes'].sum()):<4} "
              f"max={int(g['core_genes'].max()):<4} {str(g['organism_name'].iloc[0])[:44]}")
    if hit.any():
        big = reps.loc[hit].nlargest(10, "length")[["replicon_id", "organism_name",
                                                     "length", "core_genes"]]
        print("\nตัวที่ใหญ่ที่สุดที่ถูกเปลี่ยน:")
        for _, r in big.iterrows():
            print(f"  {r.length/1000:>9,.0f} kb  core={r.core_genes:<4} {str(r.organism_name)[:46]}")

    print("\n--- ตรวจกับเคสที่รู้คำตอบอยู่แล้ว ---")
    n_known = 0
    for acc, note in KNOWN.items():
        g = reps[reps["assembly_accession"] == acc]
        if g.empty:
            print(f"  (ไม่มี {acc} ในชุดนี้) {note}")
            continue
        n_known += 1
        for _, r in g.iterrows():
            print(f"  {acc} {r.replicon_type:>10} {r.length/1000:>8,.0f} kb "
                  f"core={r.core_genes:<4} -> {r.label_qc}")
        print(f"      คาดหวัง: {note}")

    if n_known == 0:
        # These three are the only end-to-end check that the rule does what it
        # claims, and a sample of 3,000 จาก 69,428 will almost never contain a
        # named accession. Silence here reads like a pass, so say otherwise.
        print("\n  !! ไม่มีเคสตรวจสอบสักตัวในชุดนี้ - การตรวจข้างบนไม่ได้ยืนยันอะไรเลย")
        print("     ถ้าอยากยืนยันกฎจริง ต้องรันกับ accession พวกนี้แยกต่างหาก")

    reps.to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--replicons", default="dataset pipeline1/data/metadata/replicons.csv")
    ap.add_argument("--download-status",
                    default="dataset pipeline1/data/metadata/download_status.csv")
    ap.add_argument("--work", default="dataset pipeline1/data/label_qc")
    ap.add_argument("--hmm", default=os.environ.get("GTDB_MARKERS", "") + "/gtdb_markers.hmm")
    ap.add_argument("--cpus", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--n-shards", type=int, default=1)
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--min-core-genes", type=int,
                    default=int(os.environ.get("CORE_GENE_MIN", "2")))
    ap.add_argument("--relabel-as", default="chromid", choices=["chromid", "chromosome"])
    ap.add_argument("--min-assembly-core", type=int,
                    default=int(os.environ.get("ASSEMBLY_CORE_MIN", "100")),
                    help="ต่ำกว่านี้ถือว่าจีโนมหดจริง ไม่ใช่แตกเป็นชิ้น (default 100)")
    ap.add_argument("--min-primary-core", type=int,
                    default=int(os.environ.get("PRIMARY_CORE_MIN", "50")),
                    help="replicon ที่ดีที่สุดต้องมี marker อย่างน้อยเท่านี้ (default 50)")
    ap.add_argument("--out", default="dataset pipeline1/data/metadata/replicons_label_qc.csv")
    args = ap.parse_args(argv)

    if args.merge:
        return cmd_merge(args)
    if args.shard < 1:
        sys.exit("ต้องระบุ --shard >= 1 หรือ --merge")
    return cmd_shard(args)


if __name__ == "__main__":
    raise SystemExit(main())
