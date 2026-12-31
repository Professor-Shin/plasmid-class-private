#!/bin/bash
#SBATCH --job-name=plasme_vec_probe
#SBATCH --qos=cpu40h
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
#
# Measure what PLASMe's ntseq2vector() throws away, before paying ~115 CPU-h to
# run it over all 378,592 fragments.
#
# Why this probe exists. ntseq2vector() builds contig2pcs only from fragments
# whose proteins got a diamond hit into the PC database, and sentence.feat /
# sentence_id.list are built from that dict. A fragment with no hit is not
# encoded as an empty sentence - it is ABSENT from the output entirely. So:
#   - in training, chromosome fragments with no plasmid-protein homolog drop
#     out of the negative set and the model never sees them;
#   - at test time, predict() writes no row for them, and they fall back to the
#     "unreported => chromosome" policy, exactly the coverage hole we already
#     measured for stock PLASMe.
# Our PC database comes from the 13,542 train-split plasmids, far narrower than
# the PLSDB that stock PLASMe clusters, so the hole may be WIDER, not narrower.
# This probe measures the drop rate on a stratified test sample first.
#
# It also exercises the environment plan for the remaining stages: $ENV_ML
# (torch 2.5.1+cu124, sklearn 1.7.2) with $ENV_PLASME/bin APPENDED to PATH for
# diamond. Appended, not prepended, so $ENV_ML's python still wins. If this
# probe runs clean, train() and predict() need no new environment and no
# sklearn stub.
#
# N=<n> changes the sample size (default 5000, stratified by label).

set -euo pipefail

PROJECT="${PROJECT:?source server/env.sh first}"
source "$PROJECT/server/env.sh"
source "$PROJECT/server/lib.sh" 2>/dev/null || true

CPUS="${SLURM_CPUS_PER_TASK:-16}"
N="${N:-5000}"
SPLIT="${SPLIT:-test}"
DATA="$PROJECT/dataset pipeline1/data/dataset_v3"
REF_DIR="$PROJECT/baseline/plasme_arch/pc/db"
OUT="$PROJECT/baseline/plasme_arch/vec_probe"
SUB="$OUT/sub_${SPLIT}.fna"
VEC="$OUT/out"

for f in "$REF_DIR/prot.p2a" "$REF_DIR/prot_db.dmnd" "$DATA/$SPLIT.csv" "$DATA/$SPLIT.fasta"; do
  [[ -s "$f" ]] || { echo "FATAL: missing $f" >&2; exit 1; }
done

# $ENV_ML has sklearn and a CUDA torch; it does NOT have diamond. Append rather
# than prepend so $ENV_ML/bin/python stays in front of $ENV_PLASME/bin/python.
cuaim_modules
cuaim_activate "$ENV_ML"
export PATH="$PATH:$ENV_PLASME/bin"
PY="$ENV_ML/bin/python"
command -v diamond >/dev/null || { echo "FATAL: diamond not on PATH" >&2; exit 1; }
command -v prodigal >/dev/null || { echo "FATAL: prodigal not on PATH" >&2; exit 1; }

mkdir -p "$OUT"

echo "=== 1/3  sample $N $SPLIT fragments, stratified by label"
if [[ -s "$SUB" ]]; then
  echo "    SKIP  $SUB exists ($(grep -c '^>' "$SUB") fragments)"
else
  "$PY" - "$DATA/$SPLIT.csv" "$DATA/$SPLIT.fasta" "$SUB" "$OUT/sub_${SPLIT}.labels.tsv" "$N" <<'PY'
import sys, pandas as pd
from Bio import SeqIO
csv_p, fa_p, out_fa, out_lab, n = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
df = pd.read_csv(csv_p, usecols=["fragment_id", "label", "length"])
# Stratify on the split's own label ratio so the drop rate can be read per
# class: a pooled number would hide the asymmetry we expect, since the PC
# database holds plasmid proteins only.
# Sample each label separately rather than groupby.apply: pandas 2.x warns on
# apply over the grouping column, and a plain loop is easier to read anyway.
frac = n / len(df)
take = pd.concat([g.sample(n=max(1, round(len(g) * frac)), random_state=20261231)
                  for _, g in df.groupby("label")], ignore_index=True)
want = dict(zip(take["fragment_id"], take["label"]))
print(f"    asked {n}, taking {len(want)}: "
      + ", ".join(f"label={k} n={v}" for k, v in sorted(take['label'].value_counts().items())))
with open(out_fa, "w") as fo, open(out_lab, "w") as lo:
    lo.write("fragment_id\tlabel\tlength\n")
    seen = 0
    for rec in SeqIO.parse(fa_p, "fasta"):
        if rec.id in want:
            fo.write(f">{rec.id}\n{str(rec.seq)}\n")
            seen += 1
    for fid, lab, ln in zip(take["fragment_id"], take["label"], take["length"]):
        lo.write(f"{fid}\t{lab}\t{ln}\n")
print(f"    wrote {seen} records to {out_fa}")
assert seen == len(want), f"fasta held {seen} of {len(want)} sampled ids"
PY
fi

echo "=== 2/3  ntseq2vector() on the sample"
if [[ -s "$VEC/sentence.feat" ]]; then
  echo "    SKIP  $VEC/sentence.feat exists"
else
  t0=$(date +%s)
  cd "$PLASME_DIR"
  "$PY" - "$SUB" "$REF_DIR" "$VEC" "$CPUS" <<'PY'
import sys
sys.path.insert(0, ".")
from train_pc_model import ntseq2vector
nt, ref, out, threads = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
ntseq2vector(input_nt_path=nt, ref_dir=ref, out_dir=out, vec_len=400, threads=threads)
PY
  echo "    ntseq2vector wall: $(( $(date +%s) - t0 )) s on $CPUS threads"
fi

echo "=== 3/3  coverage"
"$PY" - "$OUT/sub_${SPLIT}.labels.tsv" "$VEC" "$SUB" <<'PY'
import collections, pickle, sys
import numpy as np
import pandas as pd

lab_p, vec_dir, sub_fa = sys.argv[1], sys.argv[2], sys.argv[3]
lab = pd.read_csv(lab_p, sep="\t")
kept = [l.strip() for l in open(f"{vec_dir}/sentence_id.list") if l.strip()]
kept_set = set(kept)
lab["kept"] = lab["fragment_id"].isin(kept_set)

print(f"\nsampled      {len(lab)}")
print(f"encoded      {len(kept)}  ({100*len(kept)/len(lab):.2f}%)")
print(f"dropped      {len(lab)-len(kept)}  ({100*(1-len(kept)/len(lab)):.2f}%)")
print("\nper label (label 1 = plasmid)")
for l, g in lab.groupby("label"):
    k = g["kept"].sum()
    print(f"  label={l}  n={len(g):>6}  encoded={k:>6}  ({100*k/len(g):6.2f}%)"
          f"  dropped={len(g)-k:>6}")

print("\ndropped fragments by length quartile of the sample")
lab["q"] = pd.qcut(lab["length"], 4, duplicates="drop")
for q, g in lab.groupby("q", observed=True):
    print(f"  {str(q):>22}  n={len(g):>6}  dropped={100*(1-g['kept'].mean()):6.2f}%")

# How much of each encoded sentence is real signal. Position values: 0 = pad,
# 1 = protein present but no PC hit, >=2 = PC id + 2.
sent = pickle.load(open(f"{vec_dir}/sentence.feat", "rb"))
sent = np.asarray(sent)
n_prot = (sent >= 1).sum(axis=1)
n_pc = (sent >= 2).sum(axis=1)
print(f"\nencoded sentences {sent.shape[0]} x {sent.shape[1]}")
print(f"  proteins per fragment   median {np.median(n_prot):.0f}  mean {n_prot.mean():.1f}"
      f"  p95 {np.percentile(n_prot,95):.0f}  max {n_prot.max():.0f}")
print(f"  PC hits per fragment    median {np.median(n_pc):.0f}  mean {n_pc.mean():.1f}"
      f"  p95 {np.percentile(n_pc,95):.0f}  max {n_pc.max():.0f}")
print(f"  fragments hitting the 400 cap: {(n_prot >= 400).sum()}"
      f"  ({100*(n_prot>=400).mean():.2f}%)")
frac = np.divide(n_pc, n_prot, out=np.zeros_like(n_pc, float), where=n_prot > 0)
print(f"  fraction of proteins with a PC hit: mean {frac.mean():.3f}"
      f"  median {np.median(frac):.3f}")

# Vocabulary actually exercised, against the 124,770 clusters the db holds.
pc2w = pickle.load(open(f"{vec_dir}/pc2wordsid.dict", "rb"))
used = np.unique(sent[sent >= 2]).size
print(f"\nvocabulary {len(pc2w)} clusters in db, {used} distinct clusters used by this sample")

aa_count = f"{sub_fa}.aa.aa_count"
tot_prot = sum(int(l.split()[1]) for l in open(aa_count))
print(f"prodigal called {tot_prot} proteins over the sample "
      f"({tot_prot/len(lab):.1f} per fragment)")
PY

echo
echo "=== done"
