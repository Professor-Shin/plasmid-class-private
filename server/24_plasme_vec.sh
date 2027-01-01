#!/bin/bash
#SBATCH --job-name=plasme_vec
#SBATCH --qos=cpu40h
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
#
# Encode our fragments as PLASMe "sentences" of protein-cluster ids, the input
# its transformer actually trains on. Runs ONE set per job:
#
#   SET=train_pos   56,581 fragments    963.7 Mbp
#   SET=train_neg  200,686 fragments  4,321.2 Mbp
#   SET=val_pos     13,147 fragments    215.8 Mbp
#   SET=val_neg     47,513 fragments  1,028.6 Mbp
#   SET=test        60,665 fragments  1,248.3 Mbp   (both labels, predict() needs one dir)
#
# Stage 1 writes all five fasta files once and is skipped afterwards, so the
# four later jobs only pay for their own ntseq2vector().
#
# Environment: $ENV_ML with $ENV_PLASME/bin APPENDED to PATH for diamond -
# appended so $ENV_ML's python stays in front. $ENV_ML has sklearn 1.7.2 and
# torch 2.5.1+cu124, so unlike stage 3 of 23_plasme_pc.sh this needs no sklearn
# stub, and train()/predict() can use a GPU later. Verified by job 444803.
#
# Cost, from job 444803 (5,000 test fragments, 387 s wall on 16 threads):
# roughly 8 h wall and 130 CPU-h for all five sets. That is a LINEAR
# extrapolation and linear extrapolation of diamond has already failed once on
# this pipeline - 444803 ran Query-indexed with reference block 1/1, while the
# all-vs-all in 23_plasme_pc.sh split its index 4 ways and cost twice what the
# probe predicted. Run train_pos first and re-read the real number off it.
#
# WHAT THIS STEP DROPS: a fragment whose proteins hit nothing in the PC
# database is absent from sentence.feat and sentence_id.list, not encoded as an
# empty sentence. Job 444803 measured that at 1.32% of test (4.56% of
# fragments under 3.1 kb, 0% above 31 kb). Stage 3 re-reports it per set so the
# number that reaches the thesis is measured on the real data, not the sample.

set -euo pipefail

PROJECT="${PROJECT:?source server/env.sh first}"
source "$PROJECT/server/env.sh"
source "$PROJECT/server/lib.sh" 2>/dev/null || true

CPUS="${SLURM_CPUS_PER_TASK:-16}"
SET="${SET:?set SET=train_pos|train_neg|val_pos|val_neg|test}"
DATA="$PROJECT/dataset pipeline1/data/dataset_v3"
REF_DIR="$PROJECT/baseline/plasme_arch/pc/db"
OUT="$PROJECT/baseline/plasme_arch/vec"

case "$SET" in
  train_pos|train_neg|val_pos|val_neg|test) ;;
  *) echo "FATAL: SET=$SET is not one of train_pos train_neg val_pos val_neg test" >&2; exit 1 ;;
esac

for f in "$REF_DIR/prot.p2a" "$REF_DIR/prot_db.dmnd"; do
  [[ -s "$f" ]] || { echo "FATAL: missing $f - run 23_plasme_pc.sh first" >&2; exit 1; }
done

cuaim_modules
cuaim_activate "$ENV_ML"
export PATH="$PATH:$ENV_PLASME/bin"
PY="$ENV_ML/bin/python"
command -v diamond >/dev/null || { echo "FATAL: diamond not on PATH" >&2; exit 1; }
command -v prodigal >/dev/null || { echo "FATAL: prodigal not on PATH" >&2; exit 1; }

mkdir -p "$OUT"
FNA="$OUT/$SET.fna"
VEC="$OUT/$SET"

echo "=== 1/3  split the v3 fastas by split and label"
if [[ -s "$OUT/train_pos.fna" && -s "$OUT/train_neg.fna" && -s "$OUT/val_pos.fna" \
      && -s "$OUT/val_neg.fna" && -s "$OUT/test.fna" ]]; then
  echo "    SKIP  all five fasta files already present"
else
  "$PY" - "$DATA" "$OUT" <<'PY'
import os, sys, pandas as pd
data, out = sys.argv[1], sys.argv[2]

# Write to .tmp and rename only once a file is complete. Stage 1 is skipped
# when all five fasta files exist, so a job killed halfway through the split
# must not leave a truncated file that looks finished to the next run.

# Stream the fasta line by line rather than through SeqIO: the headers are a
# bare ">fragment_00000014" with no description, so tracking the current target
# handle is enough, and it avoids parsing 7.8 GB into objects.
plan = {"train": ("train_pos", "train_neg"),
        "validation": ("val_pos", "val_neg")}
handles = {}
counts = {}
for split, (pos, neg) in plan.items():
    lab = pd.read_csv(f"{data}/{split}.csv", usecols=["fragment_id", "label"])
    target = {fid: (pos if l == 1 else neg) for fid, l in
              zip(lab["fragment_id"], lab["label"])}
    for name in (pos, neg):
        handles[name] = open(f"{out}/{name}.fna.tmp", "w")
        counts[name] = 0
    cur = None
    with open(f"{data}/{split}.fasta") as fh:
        for line in fh:
            if line[0] == ">":
                fid = line[1:].strip()
                name = target.get(fid)
                if name is None:
                    raise SystemExit(f"FATAL: {fid} is in {split}.fasta but not {split}.csv")
                cur = handles[name]
                counts[name] += 1
            cur.write(line)
    for name in (pos, neg):
        handles[name].close()
        os.replace(f"{out}/{name}.fna.tmp", f"{out}/{name}.fna")
    print(f"    {split}: " + ", ".join(f"{n}={counts[n]}" for n in (pos, neg)))

# test keeps both labels in one file: predict() reads a single directory and
# the labels are rejoined afterwards from test.csv by fragment_id.
n = 0
with open(f"{data}/test.fasta") as fh, open(f"{out}/test.fna.tmp", "w") as fo:
    for line in fh:
        if line[0] == ">":
            n += 1
        fo.write(line)
os.replace(f"{out}/test.fna.tmp", f"{out}/test.fna")
print(f"    test: test={n}")
PY
fi
echo "    $SET: $(grep -c '^>' "$FNA") fragments"

echo "=== 2/3  ntseq2vector() on $SET"
if [[ -s "$VEC/sentence.feat" ]]; then
  echo "    SKIP  $VEC/sentence.feat exists"
else
  t0=$(date +%s)
  cd "$PLASME_DIR"
  "$PY" - "$FNA" "$REF_DIR" "$VEC" "$CPUS" <<'PY'
import sys
sys.path.insert(0, ".")
from train_pc_model import ntseq2vector
nt, ref, out, threads = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
ntseq2vector(input_nt_path=nt, ref_dir=ref, out_dir=out, vec_len=400, threads=threads)
PY
  echo "    ntseq2vector wall: $(( $(date +%s) - t0 )) s on $CPUS threads"
fi

echo "=== 3/3  what $SET kept"
"$PY" - "$FNA" "$VEC" <<'PY'
import pickle, sys
import numpy as np

fna, vec = sys.argv[1], sys.argv[2]
n_in = sum(1 for l in open(fna) if l[0] == ">")
kept = [l.strip() for l in open(f"{vec}/sentence_id.list") if l.strip()]
sent = np.asarray(pickle.load(open(f"{vec}/sentence.feat", "rb")))
n_prot = (sent >= 1).sum(axis=1)
n_pc = (sent >= 2).sum(axis=1)

print(f"    in          {n_in}")
print(f"    encoded     {len(kept)}  ({100*len(kept)/n_in:.2f}%)")
print(f"    dropped     {n_in-len(kept)}  ({100*(1-len(kept)/n_in):.2f}%)")
print(f"    sentences   {sent.shape[0]} x {sent.shape[1]}")
print(f"    proteins/fragment  median {np.median(n_prot):.0f}  mean {n_prot.mean():.1f}"
      f"  p95 {np.percentile(n_prot,95):.0f}  max {n_prot.max():.0f}")
print(f"    PC hits/fragment   median {np.median(n_pc):.0f}  mean {n_pc.mean():.1f}")
print(f"    at the 400 cap     {(n_prot>=400).sum()}  ({100*(n_prot>=400).mean():.2f}%)")
print(f"    clusters used      {np.unique(sent[sent>=2]).size}"
      f" of {len(pickle.load(open(f'{vec}/pc2wordsid.dict','rb')))}")
PY

echo
echo "=== done  $SET"
