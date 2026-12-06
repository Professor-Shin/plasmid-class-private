#!/bin/bash -l
# Download genomic FASTA for the SELECTED assemblies only. RUN ON THE LOGIN NODE.
#
#   nohup bash server/07_fetch_fasta.sh > server/logs/fetch-fasta.txt 2>&1 &
#
# This is step02 unchanged - it reads assemblies.csv, which 06_select just
# rewrote. The saving is in what it no longer downloads: v1 picked 500 genomes
# blind and fetched them all; here the reports have already told us what each
# assembly holds, so only the chosen N are fetched (~1 GB at N=1000, ~6 GB at
# N=5000, gzipped).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "07 fetch FASTA for selected assemblies"
cuaim_modules
cuaim_activate "$ENV_ML"

N=$(( $(wc -l < "$PROJECT/dataset pipeline1/data/metadata/assemblies.csv") - 1 ))
echo "    assemblies ที่จะโหลด: $N"

cd "$PROJECT/dataset pipeline1"
python -u run_pipeline.py --config "$DATASET_CONFIG" --steps 2

banner "07 เสร็จ - resumable, รันซ้ำแล้วข้ามไฟล์ที่มีอยู่"
