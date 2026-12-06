#!/bin/bash -l
# Fetch every assembly report in the filtered catalogue. RUN ON THE LOGIN NODE.
#
#   nohup bash server/04_fetch_reports.sh > server/logs/fetch-reports.txt 2>&1 &
#
# ~66k files, ~1 GB, 1-2 hours. It is the one download that makes informed
# selection possible: a report is a few kB but carries NCBI's own molecule
# assignment AND the length of every replicon, so after this stage the
# composition of ANY candidate dataset size can be computed in seconds without
# downloading a single genome.
#
# Login node only: probe.txt section 6 tested outbound network from the login
# node and nowhere else, and 00_setup_envs.sh already pre-fetches model weights
# "in case compute nodes have no internet". Until that is actually tested
# (see README-v2.md), all network stages stay here.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "04 fetch assembly reports"
cuaim_modules
cuaim_activate "$ENV_ML"

python -u server/_assembly_reports.py \
  --pool "$PROJECT/dataset pipeline1/data/metadata/assemblies_filtered_all.csv" \
  --reports-dir "$REPORTS_CACHE" \
  fetch --workers "${DL_WORKERS:-8}" ${FETCH_LIMIT:+--limit "$FETCH_LIMIT"}

banner "04 เสร็จ - รันซ้ำได้ ไฟล์ที่โหลดแล้วจะถูกข้าม"
