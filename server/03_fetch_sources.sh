#!/bin/bash -l
# Freeze the source catalogue, then filter it. RUN ON THE LOGIN NODE.
#
#   bash server/03_fetch_sources.sh
#
# v1 refused to rebuild the dataset on the server because assembly_summary.txt
# changes weekly, so a rebuild could silently produce a different corpus and
# invalidate every number already reported (01_sync_from_laptop.sh says exactly
# this). That reasoning was right, but the fix was to build elsewhere - which
# does not scale past a laptop.
#
# The fix here instead: download the catalogue ONCE into a dated, checksummed
# snapshot directory, and have every later stage read only that copy. Re-running
# 04-09 any time reproduces the same dataset, and the snapshot id goes into the
# run manifest. That is a stronger guarantee than v1 had: md5-against-the-laptop
# proved the files matched, but never proved which NCBI state they came from.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "03 freeze source catalogue  (snapshot=$SOURCE_SNAPSHOT)"
mkdir -p "$SNAPSHOT_DIR"
SUM="$SNAPSHOT_DIR/assembly_summary.txt"

if [[ -s "$SUM" ]]; then
  echo "    snapshot มีอยู่แล้ว ข้ามการดาวน์โหลด: $SUM"
else
  echo "--- ดาวน์โหลด assembly_summary.txt"
  curl -fSL --retry 3 --retry-delay 5 \
       -A "refseq-plasmid-chromosome-pipeline/2.0 (academic dataset build)" \
       -o "$SUM.part" \
       "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt"
  mv "$SUM.part" "$SUM"
fi

echo "--- บันทึก provenance"
{
  echo "snapshot_id   $SOURCE_SNAPSHOT"
  echo "captured_at   $(date -Is)"
  echo "source_url    https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt"
  echo "sha256        $(sha256sum "$SUM" | cut -d' ' -f1)"
  echo "bytes         $(stat -c%s "$SUM")"
  echo "data_rows     $(grep -vc '^#' "$SUM" || true)"
} | tee "$SNAPSHOT_DIR/MANIFEST.txt"

echo
echo "--- step01: กรอง catalogue (sampling ปิดอยู่ใน config v2 จึงได้ pool เต็ม)"
cuaim_modules
cuaim_activate "$ENV_ML"
cd "$PROJECT/dataset pipeline1"
cp -f "$SUM" data/raw/assembly_summary.txt 2>/dev/null || {
  mkdir -p data/raw && cp -f "$SUM" data/raw/assembly_summary.txt; }
python -u run_pipeline.py --config "$DATASET_CONFIG" --steps 1

banner "03 เสร็จ - ต่อด้วย 04_fetch_reports.sh (login node เช่นกัน)"
