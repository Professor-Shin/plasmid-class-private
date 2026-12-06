#!/bin/bash -l
#SBATCH --job-name=ingest
#SBATCH --output=server/logs/ingest-%j.out
#SBATCH --error=server/logs/ingest-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#
# Turn the fetched reports into one replicon inventory table. No network, so it
# runs as a job. After this, 06_select has exact per-replicon molecule types and
# lengths for the entire RefSeq complete-genome catalogue.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "05 build replicon inventory"
cuaim_modules
cuaim_activate "$ENV_ML"

srun python -u server/_assembly_reports.py \
  --pool "$PROJECT/dataset pipeline1/data/metadata/assemblies_filtered_all.csv" \
  --reports-dir "$REPORTS_CACHE" \
  inventory --out "$PROJECT/dataset pipeline1/data/metadata/replicon_inventory.csv"

banner "05 เสร็จ"
