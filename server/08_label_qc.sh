#!/bin/bash -l
#SBATCH --job-name=label-qc
#SBATCH --output=server/logs/label-qc-%A_%a.out
#SBATCH --error=server/logs/label-qc-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#
#   PREP=1 sbatch server/08_label_qc.sh            # step03 ครั้งเดียว ต้องทำก่อน
#   sbatch --array=1-8%5 server/08_label_qc.sh     # ตรวจ
#   MERGE=1 sbatch server/08_label_qc.sh           # รวมผล + เปลี่ยนป้าย
#
# The geNomad rule: a replicon carrying >= CORE_GENE_MIN single-copy core genes
# is chromosome-like, whatever its length. This replaces the PlasmidHunter size
# cutoff we measured and rejected - that rule made the imbalance worse
# (1:35.7 -> 1:51.9) and deleted two real endosymbiont chromosomes.
#
# Must run AFTER 07 because it needs the sequence, and it runs step03 first so
# that replicons.csv exists to annotate.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

cuaim_modules
cuaim_activate "$ENV_ML"
export META="$PROJECT/dataset pipeline1/data/metadata"

if [[ -n "${MERGE:-}" ]]; then
  banner "08 merge core-gene QC + apply labels"
  srun python -u server/_core_gene_qc.py --merge \
      --replicons "$META/replicons.csv" \
      --work "$PROJECT/dataset pipeline1/data/label_qc" \
      --min-core-genes "${CORE_GENE_MIN:-2}" \
      --relabel-as chromid \
      --out "$META/replicons_label_qc.csv"

  echo "--- ใช้ผล QC กับ replicons.csv (เก็บต้นฉบับไว้)"
  cp -n "$META/replicons.csv" "$META/replicons.pre_qc.csv"
  # ไม่ใช้ srun ตรงนี้: srun กิน stdin (HANDOFF ข้อ 13) และ heredoc ก็มาทาง stdin
  # งานนี้เบามาก รันบน node ที่จองไว้อยู่แล้วได้เลย
  CHROMID_POLICY="${CHROMID_POLICY:-separate}" python -u - <<'PY'
import os, pandas as pd
meta = os.environ["META"]; policy = os.environ["CHROMID_POLICY"]
qc = pd.read_csv(f"{meta}/replicons_label_qc.csv", keep_default_na=False)
hit = qc["label_qc"].eq("chromid")
print(f"chromid ที่ตรวจพบ: {int(hit.sum())}  · policy={policy}")
if policy == "plasmid":        # รวมเป็นพลาสมิดเหมือนเดิม
    qc.loc[hit, "replicon_type"] = "plasmid"
elif policy == "chromosome":   # นับเป็นโครโมโซม
    qc.loc[hit, "replicon_type"] = "chromosome"
elif policy == "exclude":      # ตัดออกจากชุดข้อมูล
    qc = qc[~hit]
else:                          # separate: กันออกเป็นคลาสที่สาม step03 จะไม่เอาเข้า 2 คลาส
    qc.loc[hit, "replicon_type"] = "chromid"
qc["label"] = qc["replicon_type"].map({"chromosome": 0, "plasmid": 1})
qc.to_csv(f"{meta}/replicons.csv", index=False)
print(f"เขียน {meta}/replicons.csv แล้ว ({len(qc):,} replicons)")
PY
  banner "08 merge เสร็จ"
  exit 0
fi

# step03 runs in its own submission, never from inside the array. Every array
# task sees the same missing file at the same moment, so a "build it if absent"
# guard here means all eight of them run step03 concurrently and write over each
# other in data/metadata/replicons.csv - and the shards that then read it get
# whichever half-written state they happened to catch.
if [[ -n "${PREP:-}" ]]; then
  banner "08 PREP - step03 parse replicons (ครั้งเดียว)"
  ( cd "$PROJECT/dataset pipeline1" && srun python -u run_pipeline.py --config "$DATASET_CONFIG" --steps 3 )
  echo "    replicons: $(( $(wc -l < "$META/replicons.csv") - 1 ))"
  banner "08 PREP เสร็จ - ต่อด้วย sbatch --array=1-${N_SHARDS:-8}%5 server/08_label_qc.sh"
  exit 0
fi

[[ -s "$META/replicons.csv" ]] || {
  echo "FATAL: ไม่มี $META/replicons.csv - รัน PREP=1 sbatch server/08_label_qc.sh ก่อน" >&2
  exit 1; }

banner "08 core-gene QC  (shard ${SLURM_ARRAY_TASK_ID:-1}/${N_SHARDS:-8})"

srun python -u server/_core_gene_qc.py \
    --replicons "$META/replicons.csv" \
    --download-status "$META/download_status.csv" \
    --work "$PROJECT/dataset pipeline1/data/label_qc" \
    --hmm "$GTDB_MARKERS/gtdb_markers.hmm" \
    --cpus "${SLURM_CPUS_PER_TASK:-8}" \
    --shard "${SLURM_ARRAY_TASK_ID:-1}" --n-shards "${N_SHARDS:-8}"

banner "08 shard เสร็จ - เมื่อครบทุก shard ให้รัน MERGE=1"
