#!/bin/bash -l
#SBATCH --job-name=mixed_baselines
#SBATCH --output=server/logs/mixed_baselines-%j.out
#SBATCH --error=server/logs/mixed_baselines-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=2-00:00:00
#
# PlasClass and PlasFlow on the mixed-length v3 dataset.
#
# 19_composition.sh says these two were deliberately left out: they were last
# run on the OLD fixed-5-kb dataset (baseline/results/) and prepare_features.py
# still encodes sequences as (n_fragments, 5000), which a mixed-length split has
# no single value for. baseline/baselines/kmer_mixed.py is the replacement
# staging path - it counts k-mers per fragment into a uint32 memmap instead -
# and run_plasclass_mixed.py / run_plasflow_mixed.py are the two models on top
# of it. This script is what makes them reproducible rather than hand-run.
#
# TWO PHASES, ON PURPOSE. --counts-only builds the k-mer caches and stops.
# Both models are then trained from the same caches. Counting is the part that
# reads all 7,777.6 Mbp of FASTA, and it is shared: PlasClass needs canonical
# k=3..7, PlasFlow needs non-canonical k=5,6,7, and nothing is counted twice.
# Splitting it also means a job killed during training does not recount.
#
# DISK. The caches are dense uint32, four bytes a column:
#   k=7 non-canonical 16,384 cols  -> 64 KiB a fragment
#   k=7 canonical      8,192 cols  -> 32 KiB a fragment
# the eight files are 32,456 columns together, 126.8 KiB a fragment, so over all
# 378,592 fragments of the three splits they come to 45.8 GiB. /data had 903 T
# free on 2026-12-30, so this is not a constraint - but do not put cache_dir on
# a home quota either.
#
# WALL TIME IS A GUESS. Nobody has timed count_kmers_one on 7.8 Gbp; the v1
# runs were 2.4 Gbp and PlasFlow's 50,000 steps x 3 models were never run on a
# mixed-length split at all. 2 days is picked to be clearly over, not because it
# was measured. Both phases are resumable - a cache file is only trusted once
# its .json sidecar matches, and each model writes its own results file - so if
# this hits the wall, resubmit it unchanged.
#
# Submitting it by hand needs the account flag, which only submit_all.sh adds:
#   sbatch --account="$CUAIM_ACCOUNT" server/19b_mixed_baselines.sh

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "mixed-length PlasClass + PlasFlow | config $(basename "$BASELINE_CONFIG")"
cuaim_modules
cuaim_activate "$ENV_ML"
cd "$PROJECT/baseline"

require_dirs "$DATASET_DIR"
for split in train validation test; do
  for ext in csv fasta; do
    [[ -s "$DATASET_DIR/$split.$ext" ]] || {
      echo "FATAL: missing $DATASET_DIR/$split.$ext" >&2
      echo "       Both models train, so they need every split - not just test." >&2
      exit 1; }
  done
done

# Same reasoning as 19_composition.sh: the thread counts in the config were
# picked on the laptop, so let the allocation win, capped where OpenMP
# synchronisation starts costing more than it buys.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$(( ${SLURM_CPUS_PER_TASK:-8} < 8 ? ${SLURM_CPUS_PER_TASK:-8} : 8 ))}"
echo "  OMP_NUM_THREADS=$OMP_NUM_THREADS of ${SLURM_CPUS_PER_TASK:-?} allocated"

# --config must always be passed: the default inside both scripts is
# baseline/config.yaml, which is still v1 and writes into results_mixed/.
banner "phase 1/3 | k-mer counts for PlasClass (canonical k=3..7)"
srun python -u run_plasclass_mixed.py --config "$BASELINE_CONFIG" --counts-only

banner "phase 2/3 | k-mer counts for PlasFlow (non-canonical k=5,6,7)"
srun python -u run_plasflow_mixed.py --config "$BASELINE_CONFIG" --counts-only

banner "phase 3/3 | training"
srun python -u run_plasclass_mixed.py --config "$BASELINE_CONFIG" ${PLASCLASS_ARGS:-}
srun python -u run_plasflow_mixed.py --config "$BASELINE_CONFIG" ${PLASFLOW_ARGS:-}

banner "mixed baselines done"
BASELINE_RESULTS="$(python - "$BASELINE_CONFIG" <<'PYEOF'
import sys, pathlib, yaml
p = pathlib.Path(sys.argv[1]).resolve()
print((p.parent / yaml.safe_load(p.read_text(encoding="utf-8"))["results_dir"]).resolve())
PYEOF
)"
ls -la "$BASELINE_RESULTS/" | grep -E "plasclass|plasflow" || true
