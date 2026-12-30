#!/bin/bash -l
#SBATCH --job-name=report
#SBATCH --output=server/logs/report-%j.out
#SBATCH --error=server/logs/report-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#
# The last step: one document holding the dataset statistics, every baseline and
# the ESM-2 ladder.
#
# dataset_stats.py computes the dataset section (class balance at three levels,
# length and GC by class, what a per-assembly shard actually contains, taxonomy,
# and the split-integrity check), gc_signal.py answers "is the signal just GC?",
# and dump_tables.py renders every artefact as markdown.
#
# Every default below is v3, the current dataset. Until 2026-12-25 they were v1
# (dataset_mixed / results_server / cache_server / results_mixed) and
# dataset_stats.py was called with no --dataset at all, so a report about the v3
# run would have carried v1's dataset section without saying so. Override any of
# them to report on an older run:
#
#   DATASET_DIR=... BASE_RESULTS=... ESM_RESULTS=... ESM_CACHE=... sbatch server/30_report.sh

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "render the report tables"
cuaim_modules
cuaim_activate "$ENV_ML"
cd "$PROJECT"

mkdir -p "$SERVER_LOGS"
OUT="$SERVER_LOGS/report_$(date +%Y%m%d_%H%M).md"

DATASET_DIR="${DATASET_DIR:-$PROJECT/dataset pipeline1/data/dataset_v3}"

echo "--- dataset statistics  ($(basename "$DATASET_DIR"))"
# Reads only the split CSVs, so this is the one section that is always available
# and always current. It exits non-zero if a cluster or replicon turns up in two
# splits, which would invalidate every result below it - so that failure is NOT
# swallowed.
srun python -u analysis/dataset_stats.py --dataset "$DATASET_DIR"

echo
echo "--- GC-signal analysis"
# Analyse the run this report is about. results_mixed from the laptop is tracked
# in git, so without these defaults gc_signal.py would quietly describe the
# laptop's capped-ORF ladder inside a report about the server run.
ESM_RES_DIR="${ESM_RESULTS:-results_v3}"
ESM_CACHE_DIR="${ESM_CACHE:-cache_v3}"
if [[ -f "$PROJECT/esm2-attention/$ESM_RES_DIR/esm2_variants.json" ]]; then
  echo "    reading esm2-attention/$ESM_RES_DIR and $ESM_CACHE_DIR"
  # DATASET_DIR and REPLICONS_CSV matter as much as the three result paths:
  # gc_signal.py merges on fragment_id, which is a sequence number reused across
  # dataset versions, so pointing it at v3 results and v1 fragments pairs rows
  # that have nothing to do with each other and reports it as a thin result.
  BASE_RESULTS="${BASE_RESULTS:-results_v3}" \
  ESM_RESULTS="$ESM_RES_DIR" ESM_CACHE="$ESM_CACHE_DIR" \
  DATASET_DIR="$DATASET_DIR" \
  REPLICONS_CSV="${REPLICONS_CSV:-$PROJECT/dataset pipeline1/data/metadata_v3/replicons.csv}" \
    srun python -u analysis/gc_signal.py || echo "    (gc_signal.py failed; non-fatal)"
else
  echo "    SKIPPED: no esm2-attention/$ESM_RES_DIR/esm2_variants.json yet."
  echo "    Set ESM_RESULTS/ESM_CACHE to analyse a different run."
fi

echo
echo "--- every artefact as markdown -> $OUT"
# ESM_CACHE and SERVER_LOGS are for the provenance section: record counts come
# from the embedding cache, timings from the per-shard logs, and the compute
# table from sacct (job ids are read off the log file names).
ESM_RESULTS="$ESM_RES_DIR" \
BASE_RESULTS="${BASE_RESULTS:-results_v3}" \
ESM_CACHE="$ESM_CACHE_DIR" \
SERVER_LOGS="$SERVER_LOGS" \
  srun python -u analysis/dump_tables.py | tee "$OUT"

banner "report written"
echo "$OUT"
echo
echo "Copy it to the laptop with:"
echo "  scp -i <key> <user>@161.200.107.77:$OUT ."
