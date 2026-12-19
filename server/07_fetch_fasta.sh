#!/bin/bash -l
# Download genomic FASTA for the SELECTED assemblies only. RUN ON THE LOGIN NODE.
#
#   tmux new -s v3        # แล้วรันข้างใน แล้ว Ctrl-b d  (กลับมา: tmux attach -t v3)
#   DATASET_CONFIG=config_v3.yaml bash server/07_fetch_fasta.sh
#
# หรือถ้าไม่ต้องการหน้าจอกลับมาดู:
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

# metadata_dir มาจาก config ไม่ฮาร์ดโค้ด - ก่อนหน้านี้บรรทัดนี้นับจาก data/metadata
# เสมอ ส่วน step02 ข้างล่างอ่าน paths.metadata_dir จาก config สองที่นี้ชี้คนละที่ได้
resolve_meta_dir

ASSEMBLIES="$META_DIR/assemblies.csv"
[[ -r "$ASSEMBLIES" ]] || {
  echo "FATAL: ไม่มี $ASSEMBLIES - รัน 06_select.sh แบบไม่ใส่ SIMULATE ก่อน" >&2
  exit 1
}
N=$(( $(wc -l < "$ASSEMBLIES") - 1 ))
echo "    assemblies ที่จะโหลด: $N  (จาก $ASSEMBLIES)"

cd "$PROJECT/dataset pipeline1"
python -u run_pipeline.py --config "$DATASET_CONFIG" --steps 2

banner "07 เสร็จ - resumable, รันซ้ำแล้วข้ามไฟล์ที่มีอยู่"
