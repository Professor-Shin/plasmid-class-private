#!/bin/bash -l
#SBATCH --job-name=select
#SBATCH --output=server/logs/select-%j.out
#SBATCH --error=server/logs/select-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#
#   TARGET_ASSEMBLIES=1000 sbatch server/06_select.sh
#   SIMULATE=1 bash server/06_select.sh      # print the ladder, write nothing
#
# Replaces step01's blind species_balanced sampling. Writes assemblies.csv, which
# is the file step02 reads, so everything downstream is unchanged.
#
# Run with SIMULATE=1 first. The ladder it prints is the whole point of having
# fetched the reports: it shows what each target size buys before any genome is
# downloaded. See PLAN-scaling-ladder.md - composition stabilises by N~1000 and
# only the confidence interval keeps improving after that.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "06 select assemblies  (target=${TARGET_ASSEMBLIES})"
cuaim_modules
cuaim_activate "$ENV_ML"

ARGS=(--meta-dir "$PROJECT/dataset pipeline1/data/metadata"
      --target-n "$TARGET_ASSEMBLIES"
      --max-per-species "${MAX_PER_SPECIES:-2}"
      --cap "${FRAG_CAP:-8}"
      --seed "${SELECT_SEED:-42}")
[[ -n "${SIMULATE:-}" ]] && ARGS+=(--simulate)

if [[ -n "${SIMULATE:-}" ]]; then
  python -u server/_select_assemblies.py "${ARGS[@]}"
else
  srun python -u server/_select_assemblies.py "${ARGS[@]}"
fi

banner "06 เสร็จ"
