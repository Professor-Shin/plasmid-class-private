#!/bin/bash -l
#SBATCH --job-name=label-qc
#SBATCH --output=server/logs/label-qc-%A_%a.out
#SBATCH --error=server/logs/label-qc-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=13
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#
#   PREP=1 sbatch --cpus-per-task=13 --mem=8G --time=04:00:00 \
#       server/08_label_qc.sh                                  # step03 ครั้งเดียว ต้องทำก่อน
#   N_SHARDS=39 SHARDS_PER_TASK=13 sbatch --array=1-3 \
#       server/08_label_qc.sh                                  # ตรวจ (ดูเพดานด้านล่าง)
#   MERGE=1 sbatch --cpus-per-task=1 --mem=8G --time=08:00:00 \
#       server/08_label_qc.sh                                  # รวมผล + เปลี่ยนป้าย
#
# เพดานจริงของคลัสเตอร์ ไม่ใช่การประมาณ [วัด 2026-12-20]:
#   scontrol show partition cpu  -> QoS=limit_job_cpu
#   sacctmgr show qos limit_job_cpu -> MaxSubmitPU=30  MaxJobsPU=3
#   sacctmgr show qos cpu40h        -> MaxTRESPU=cpu=40,mem=1T
#
# แปลว่า submit ค้างได้ 30 job แต่ **รันพร้อมกันได้แค่ 3** และรวมกันไม่เกิน 40 คอร์
# `--array=1-200%40` ที่เคยเขียนไว้ตรงนี้ถูกตีกลับทั้งก้อนด้วย QOSMaxSubmitJobPerUserLimit
# และต่อให้ submit ผ่าน `%40` ก็ไม่มีผลเพราะรันได้ทีละ 3 อยู่ดี การขนานที่เกิน 3
# จึงต้องเกิด **ข้างใน** จ็อบ: 3 job x 13 shard = 39 ขนาน ใต้เพดาน 40 คอร์พอดี
#
# ที่ 31,301 assembly (หักของที่มี .tbl แล้ว 2,994) งานรวม ~464 shard-ชม.
# [ถอด จาก 44.35 shard-ชม. ของ v2 ที่ 2,994 asm] -> 39 ขนานคือ ~12 ชม.
# ส่วน array 29 ตัวแบบเดิมที่รันได้ทีละ 3 คือ ~155 ชม. = 6.4 วัน
#
# --cpus-per-task=13 คู่กับ SHARDS_PER_TASK=13: shard ละ 1 คอร์ ไม่ใช่ hmmsearch
# --cpu 13 เพราะวัดแล้วมันใช้ได้ไม่เกิน 1.11 คอร์ (ดูย่อหน้าถัดไป)
# --mem=16G: MaxRSS ที่วัดได้ 173-228 MB ต่อ shard x 13 = ~3 GB ที่เหลือเผื่อ
# --time=24:00:00: 12 ชม. ที่ถอดไว้ x 2 เพดาน cpu40h คือ 4 วัน ยังขยายได้
# PREP ขนานได้แล้ว (step03 อ่าน SLURM_CPUS_PER_TASK เป็นจำนวน worker) จึงขอ 13 คอร์
# เท่ากัน ส่วน MERGE ยังเป็นงานเธรดเดียว ให้ override กลับเป็น 1 คอร์ตามบรรทัดบน
#
# cpus-per-task=1 ไม่ใช่การประหยัดแบบขอไปที: วัดจาก array 431995 (2,994 assembly)
# งานจอง 8 คอร์ต่อ shard แต่ใช้เฉลี่ย 1.11 คอร์ เพราะ prodigal เป็นเธรดเดียวโดย
# ธรรมชาติ และ hmmsearch ที่ได้ --cpu 8 ก็ดึงไปได้ไม่ถึง ผลคือจอง 354.8 CPU-h
# เพื่อใช้จริง 49.2 CPU-h — 86% ของที่จองถูกคิดเงินไปกับคอร์ที่นั่งว่าง
# ที่ 65,691 assembly ส่วนต่างนี้คือ 7,784 เทียบกับ 1,079 CPU-h
#
# แลกมาด้วย wall ต่อ shard ที่ยาวขึ้นไม่เกิน 11% (ขอบบนจากอัตราขนาน 1.11 ที่วัดได้)
# ชดเชยด้วยการเพิ่มจำนวน shard แทน: ที่ 200 shard คาด ~5.4 ชม./shard จาก 973
# shard-ชม. ที่ถอดจาก 44.35 shard-ชม. ของ v2 — ยังอยู่ใต้ --time=08:00:00
# เพดาน array ของคลัสเตอร์คือ MaxArraySize=1001 อย่าเกิน
#
# mem=4G: MaxRSS ที่วัดได้ของ shard หนัก ๆ อยู่ที่ 173-228 MB ส่วน 16G เดิม
# ไม่มีที่มา การขอน้อยลงทำให้ shard ลงโหนดเดียวกันได้มากขึ้น คิวจึงเดินเร็วขึ้น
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
# META มาจาก paths.metadata_dir ของ $DATASET_CONFIG ไม่ฮาร์ดโค้ดแล้ว - เดิมบรรทัด
# นี้เป็น data/metadata ตรง ๆ ซึ่งแปลว่า MERGE ของ v3 จะไป QC แล้วเขียนทับ
# replicons.csv ของ v2 ส่วน v3 ไม่ได้ QC เลย โดยไม่มี error
resolve_meta_dir
export META="$META_DIR"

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
# assembly ที่แตกเป็นชิ้นถูกกันออกก่อนเสมอ ไม่ขึ้นกับ CHROMID_POLICY เพราะปัญหา
# อยู่ที่ทั้ง assembly ไม่ใช่ที่ replicon ตัวใดตัวหนึ่ง · step05/step06 กรองด้วย
# replicon_type.isin(["chromosome","plasmid"]) อยู่แล้ว ชนิดใหม่จึงหลุดออกเอง
shat = qc["label_qc"].eq("shattered")
qc.loc[shat, "replicon_type"] = "shattered"
print(f"assembly ที่แตกเป็นชิ้น: {int(shat.sum())} replicons ถูกกันออก")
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
  banner "08 PREP เสร็จ - ต่อด้วย N_SHARDS=39 SHARDS_PER_TASK=13 sbatch --array=1-3 server/08_label_qc.sh"
  exit 0
fi

[[ -s "$META/replicons.csv" ]] || {
  echo "FATAL: ไม่มี $META/replicons.csv - รัน PREP=1 sbatch server/08_label_qc.sh ก่อน" >&2
  exit 1; }

# array task หนึ่งตัวถือ shard ติดกันหนึ่งช่วง แล้วรันทั้งช่วงขนานกันเองด้วย xargs
# เหตุผลอยู่หัวไฟล์: partition นี้รันได้ทีละ 3 job ขนาดของ array จึงเพิ่มความเร็วไม่ได้
N="${N_SHARDS:-8}"
SPT="${SHARDS_PER_TASK:-1}"
T="${SLURM_ARRAY_TASK_ID:-1}"
FIRST=$(( (T - 1) * SPT + 1 ))
LAST=$(( T * SPT ))
(( LAST > N )) && LAST=$N

if (( FIRST > N )); then
  banner "08 task $T ไม่มี shard ให้ทำ (N_SHARDS=$N SHARDS_PER_TASK=$SPT) - ข้าม"
  exit 0
fi

NPAR=$(( LAST - FIRST + 1 ))
banner "08 core-gene QC  task ${T}: shard ${FIRST}-${LAST} จาก ${N} (ขนาน ${NPAR})"
echo "  cpus  | จอง ${SLURM_CPUS_PER_TASK:-?} · hmmsearch --cpu ${HMM_CPUS:-1} ต่อ shard"
if (( NPAR > ${SLURM_CPUS_PER_TASK:-NPAR} )); then
  echo "  WARN  | ขนาน $NPAR shard บน ${SLURM_CPUS_PER_TASK} คอร์ - จะแย่งคอร์กันเอง" >&2
fi

# ไม่ใช้ srun กับ shard ย่อย: srun step หนึ่งตัวจะขอ allocation ทั้งก้อนแล้ว step
# ที่เหลือต้องรอคิวกันเอง ซึ่งทำให้การขนานในจ็อบหายไปทั้งหมด งานพวกนี้รันตรง ๆ
# ใน batch step ได้เพราะคอร์ถูกจองมาแล้วด้วย --cpus-per-task
SHARD_LOGDIR="$SERVER_LOGS/label-qc-${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}"
mkdir -p "$SHARD_LOGDIR"
echo "  log   | $SHARD_LOGDIR/shard-<n>.log  (tail -f ได้ระหว่างรัน)"

run_shard() {
  python -u server/_core_gene_qc.py \
      --replicons "$META/replicons.csv" \
      --download-status "$META/download_status.csv" \
      --work "$PROJECT/dataset pipeline1/data/label_qc" \
      --hmm "$GTDB_MARKERS/gtdb_markers.hmm" \
      --cpus "${HMM_CPUS:-1}" \
      --shard "$1" --n-shards "$N" \
      > "$SHARD_LOGDIR/shard-$1.log" 2>&1
}
export -f run_shard
export META PROJECT GTDB_MARKERS HMM_CPUS N SHARD_LOGDIR

rc=0
seq "$FIRST" "$LAST" | xargs -P "$NPAR" -I{} bash -c 'run_shard "$@"' _ {} || rc=$?

echo
for s in $(seq "$FIRST" "$LAST"); do
  printf "  shard %-4s %s\n" "$s" "$(tail -n 1 "$SHARD_LOGDIR/shard-$s.log" 2>/dev/null)"
done

if (( rc != 0 )); then
  echo >&2
  echo "FATAL: มี shard ที่ล้ม (xargs rc=$rc) - ดู $SHARD_LOGDIR/shard-*.log" >&2
  echo "       รัน task เดิมซ้ำได้เลย shard ที่เสร็จแล้วถูกข้ามด้วย .tbl ที่มีอยู่" >&2
  exit 1
fi

banner "08 task ${T} (shard ${FIRST}-${LAST}) เสร็จ - ครบทุก task แล้วค่อยรัน MERGE=1"
