#!/bin/bash -l
#SBATCH --job-name=composition
#SBATCH --output=server/logs/composition-%j.out
#SBATCH --error=server/logs/composition-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#
# The composition baselines: gc_only, ori_only, gc+ori, kmer5, kmer5+gc+ori.
# They answer "how much of this is just GC?", which is the question the audit
# gate on GC effect size exists for, so they belong beside the ESM-2 ladder.
#
# Why this script exists at all: on the v1 mixed-length dataset, composition and
# Zou are the only two self-implemented baselines that were ever run
# (baseline/results_mixed/ holds composition_baselines.json and zou_mixed.json
# and nothing else). Zou had 18_zou.sh; composition had no server script and was
# run by hand, so v3 would have had no way to reproduce it. PlasFlow and
# PlasClass are deliberately NOT here - they were last run on the OLD fixed-5-kb
# dataset (baseline/results/), never on a mixed-length one, and
# prepare_features.py still encodes sequences as (n_fragments, 5000). Putting
# them on v3 is a separate decision, not a wiring change.
#
# Resumable: run_composition.py caches <cache_dir>/comp_kmer5_<split>.npy and
# comp_aux_<split>.npy per split and reuses them, so a job that hits the wall is
# simply resubmitted and only redoes the split it was in the middle of. 24 h
# rather than 18_zou.sh's 8 h because nobody has ever timed this on 7.8 Gbp -
# v1 was 2.4 Gbp and ran on the laptop. Trim it once there is a measurement.
#
# Submitting it by hand needs the account flag, which only submit_all.sh adds:
#   sbatch --account="$CUAIM_ACCOUNT" server/19_composition.sh

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "composition baselines | config $(basename "$BASELINE_CONFIG")"
cuaim_modules
cuaim_activate "$ENV_ML"
cd "$PROJECT/baseline"

require_dirs "$DATASET_DIR"
for split in train validation test; do
  for ext in csv fasta; do
    [[ -s "$DATASET_DIR/$split.$ext" ]] || {
      echo "FATAL: missing $DATASET_DIR/$split.$ext" >&2
      echo "       These models train, so they need every split - not just test." >&2
      exit 1; }
  done
done

# Same reasoning as 18_zou.sh: torch/sklearn thread counts in the config were
# picked on the laptop, so let the allocation win unless the caller says
# otherwise, capped where OpenMP synchronisation starts costing more than it buys.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$(( ${SLURM_CPUS_PER_TASK:-8} < 8 ? ${SLURM_CPUS_PER_TASK:-8} : 8 ))}"
echo "  OMP_NUM_THREADS=$OMP_NUM_THREADS of ${SLURM_CPUS_PER_TASK:-?} allocated"

# --config must always be passed: the default inside run_composition.py is
# baseline/config.yaml, which is still v1 and writes into results_mixed/.
srun python -u run_composition.py --config "$BASELINE_CONFIG" ${COMPOSITION_ARGS:-}

banner "composition baselines done"
BASELINE_RESULTS="$(python - "$BASELINE_CONFIG" <<'PYEOF'
import sys, pathlib, yaml
p = pathlib.Path(sys.argv[1]).resolve()
print((p.parent / yaml.safe_load(p.read_text(encoding="utf-8"))["results_dir"]).resolve())
PYEOF
)"
ls -la "$BASELINE_RESULTS/" | grep -E "composition" || true
