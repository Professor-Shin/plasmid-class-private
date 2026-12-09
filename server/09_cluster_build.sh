#!/bin/bash -l
#SBATCH --job-name=cluster-build
#SBATCH --output=server/logs/cluster-build-%j.out
#SBATCH --error=server/logs/cluster-build-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#
#   sbatch server/09_cluster_build.sh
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
# The plan also calls for stratify_by: [genus, size], to stop train and test
# being drawn from different mixes (v1 genus TVD was 0.639). step06_split.py
# does not implement it yet and config_v2.yaml does not set it, so expect that
# gate to fail here - run with AUDIT_WARN_ONLY=1 and read the number before
# deciding whether it is worth writing (README-v2.md 0.3).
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

cd "$PROJECT/dataset pipeline1"
srun python -u run_pipeline.py --config "$DATASET_CONFIG" --steps 4 5 6 7
cd "$PROJECT"

banner "09 audit gates"
set +e
# $DATASET_DIR is v1's data/dataset_mixed and 11-18/20-22 still read it. Auditing
# that path here would have reported gates for the dataset this build replaces,
# while the build's own output sat unexamined in data/dataset_v2.
srun python -u server/_audit_gates.py \
    --dataset-dir "$DATASET_V2_DIR" \
    --replicons "$PROJECT/dataset pipeline1/data/metadata/replicons.csv" \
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
