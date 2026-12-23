#!/bin/bash -l
#SBATCH --job-name=cluster-build
#SBATCH --output=server/logs/cluster-build-%j.out
#SBATCH --error=server/logs/cluster-build-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#
#   sbatch --array=1-20%10 server/08b_sketch.sh   # ทำก่อนเสมอที่สเกลใหญ่
#   sbatch server/09_cluster_build.sh
#
# cpus-per-task=4: job 432966 จอง 16 คอร์ ใช้เฉลี่ย 0.90 (TotalCPU 27:30 จาก
# elapsed 30:30) ขั้นนี้เป็นเธรดเดียวแทบทั้งหมด 4 คือเผื่อ pandas กับ IO
#
# mem=128G: v2 พีค 1.70 GiB ที่ 5,731 replicon โครงสร้างที่กินคือ inverted index
# ของ hash — 2,000 hash ต่อ replicon = 11.46M รายการ คิดเป็น ~140 ไบต์/รายการ
# ที่ 155,321 replicon เป็น 310.6M รายการ ≈ 43.5 GB บวก sketch array 2.5 GB
# ≈ 47 GB และยังไม่รวม candidate set ซึ่งประเมินล่วงหน้าไม่ได้ 64G เดิมจึงตึงเกิน
# cuaim-fat-02 มี 2.96 TB ขอ 128G ไม่ทำให้รอคิวนานขึ้นอย่างมีนัยสำคัญ
#
# time=24:00:00: หลังมี 08b แล้ว sketching ~9.1 ชม. หายออกจากขั้นนี้ ที่เหลือคือ
# QC, pairwise (ประเมินไม่ได้), split, fragments (~1.1 ชม. ถอดจาก 162.5 s ของ v2)
# เพดาน cpu40h คือ 4 วัน ยังเหลือที่ให้ขยายถ้า pairwise โตกว่าที่คิด
#
# QC -> cluster -> split -> fragment -> audit, all from the v2 config. The three
# things that differ from v1 live in that config, not here:
#   keep_assembly_together: true   an isolate stays in one split (v1 had 112 of
#                                  500 straddling, putting 90% of test plasmids'
#                                  own host chromosomes into train)
#   max_per_replicon: 8            caps how much one replicon can contribute, so
#                                  class balance follows biology instead of
#                                  replicon length (1:35.7 -> 1:2.5)
#
#   stratify_by: "genus"           train and test drawn from the same mix of
#                                  genera (v1 genus TVD was 0.639)
#
# stratify_by IS implemented - step06_split.py reads it at line 130 and splits
# the strata at 147-155. An earlier note here claimed it was not, which was
# wrong and would have sent this run out under AUDIT_WARN_ONLY=1 for no reason.
# It takes a single string; a list raises at line 131. config_v3.yaml sets
# "genus", config_v2.yaml does not set it at all.
#
# The gates at the end are not advisory. Every one of them is a defect the v1
# build shipped and that was only caught by hand afterwards.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "09 cluster / split / fragment"
cuaim_modules
cuaim_activate "$ENV_ML"
resolve_meta_dir
resolve_dataset_dir

cd "$PROJECT/dataset pipeline1"
# PIPELINE_STEPS ตั้งทับได้เมื่อรันซ้ำโดยที่ขั้นต้นน้ำไม่เปลี่ยน เช่นแก้เฉพาะ
# กฎการแบ่งใน step06 ซึ่ง clusters*.csv ของเดิมยังใช้ได้ -> PIPELINE_STEPS="6 7"
# ประหยัด pairwise ของ step05 ที่วัดได้ ~3 ชม. ที่สเกล v3
srun python -u run_pipeline.py --config "$DATASET_CONFIG" --steps ${PIPELINE_STEPS:-4 5 6 7}
cd "$PROJECT"

banner "09 audit gates"
set +e
# ตรวจชุดที่ build นี้เพิ่งเขียน ไม่ใช่ path ตายตัว: $DATASET_DIR คือ v1
# (dataset_mixed) ที่ 11-18/20-22 ยังอ่านอยู่ ส่วน $DATASET_V2_DIR ที่เคยอยู่ตรงนี้
# ผิดทันทีที่ DATASET_CONFIG ขยับไป v3 - build เขียน dataset_v3 แต่ audit ไปตรวจ
# dataset_v2 ของเดิมแล้วรายงานว่าผ่าน resolve_dataset_dir อ่านคีย์เดียวกับที่
# step07 ใช้ จึงขยับตาม config เสมอ
srun python -u server/_audit_gates.py \
    --dataset-dir "$DATASET_OUT_DIR" \
    --replicons "$META_DIR/replicons.csv" \
    --min-test-plasmid-replicons "${MIN_TEST_PLASMID_REPLICONS:-300}" \
    ${AUDIT_WARN_ONLY:+--warn-only}
rc=$?
set -e

if [[ $rc -ne 0 ]]; then
  echo
  echo "FATAL: $rc gate ไม่ผ่าน - อย่าเพิ่งเอาชุดข้อมูลนี้ไปใช้" >&2
  echo "       ถ้าเป็นรอบทดลองที่ N เล็ก ให้ตั้ง AUDIT_WARN_ONLY=1 แล้วอ่านรายงานแทน" >&2
  exit $rc
fi
# --warn-only makes the audit exit 0 whatever it found, so rc says nothing about
# the gates - the first v2 build printed "ผ่าน gate ทั้งหมด" directly under the
# audit's own "2 gate ไม่ผ่าน". The claim is only made when it was actually tested.
if [[ -n "${AUDIT_WARN_ONLY:-}" ]]; then
  banner "09 เสร็จ - อ่านผล gate ข้างบนเอง (--warn-only ไม่ตัดสินให้)"
else
  banner "09 เสร็จ - ชุดข้อมูลผ่าน gate ทั้งหมด"
fi
