#!/bin/bash -l
#SBATCH --job-name=select
#SBATCH --output=server/logs/select-%j.out
#SBATCH --error=server/logs/select-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#
#   DATASET_CONFIG=config_v3.yaml SIMULATE=1 bash server/06_select.sh   # ดูอย่างเดียว
#   DATASET_CONFIG=config_v3.yaml sbatch server/06_select.sh             # เขียนจริง
#
# ตั้งแต่ v3 พารามิเตอร์การเลือก (target_assemblies, max_per_species, seed,
# require_genus_both_classes) อยู่ในบล็อก selection: ของ config ไม่ใช่ env.sh
# เพราะมันเปลี่ยนชุดข้อมูล และ env var หายไปกับเทอร์มินัลที่รัน ไม่เหลือใน repo
# config ที่ไม่มีบล็อกนั้น (config.yaml, config_v2.yaml) ยังใช้ค่าจาก env.sh เหมือนเดิม
#
# และ metadata_dir ไม่ฮาร์ดโค้ดแล้ว resolve_meta_dir อ่านจาก config ให้ ส่วน POOL_DIR
# คือที่อยู่ของพูลที่ใช้ร่วมกันทุกเวอร์ชัน (assemblies_filtered_all.csv,
# replicon_inventory.csv) ซึ่งยังเป็น data/metadata
#
# Replaces step01's blind species_balanced sampling. Writes assemblies.csv, which
# is the file step02 reads, so everything downstream is unchanged.
#
# Run with SIMULATE=1 first. The ladder it prints is the whole point of having
# fetched the reports: it shows what each target size buys before any genome is
# downloaded. See PLAN-scaling-ladder.md - composition stabilises by N~1000 and
# only the confidence interval keeps improving after that.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

banner "06 select assemblies"
cuaim_modules
cuaim_activate "$ENV_ML"

# metadata_dir มาจาก config ไม่ฮาร์ดโค้ดแล้ว - v3 เขียนลง data/metadata_v3
resolve_meta_dir
echo "  pool  | $POOL_DIR"

# พารามิเตอร์การเลือกอ่านจากบล็อก selection: ของ config ถ้ามี (v3 เป็นต้นไป)
# v1/v2 ไม่มีบล็อกนี้ จึงตกไปใช้ค่าจาก env.sh เหมือนเดิม
# อยากลองค่าอื่นชั่วคราวตอน SIMULATE ใช้ TARGET_N_OVERRIDE / MPS_OVERRIDE
# ค่าที่ใช้จริงต้องกลับไปแก้ใน config เพราะมันเปลี่ยนชุดข้อมูล
eval "$(python - "$PROJECT/dataset pipeline1/$DATASET_CONFIG" <<'PYEOF'
import sys, yaml
sel = (yaml.safe_load(open(sys.argv[1], encoding="utf-8")) or {}).get("selection") or {}
if "target_assemblies" in sel:          print(f'CFG_TARGET_N={int(sel["target_assemblies"])}')
if "max_per_species" in sel:            print(f'CFG_MPS={int(sel["max_per_species"])}')
if "seed" in sel:                       print(f'CFG_SEED={int(sel["seed"])}')
if "require_genus_both_classes" in sel: print(f'CFG_BOTH={1 if sel["require_genus_both_classes"] else 0}')
PYEOF
)"

TARGET_N="${TARGET_N_OVERRIDE:-${CFG_TARGET_N:-$TARGET_ASSEMBLIES}}"
MPS="${MPS_OVERRIDE:-${CFG_MPS:-${MAX_PER_SPECIES:-2}}}"
SEED="${CFG_SEED:-${SELECT_SEED:-42}}"
BOTH="${CFG_BOTH:-0}"

if [[ -n "${CFG_TARGET_N:-}${CFG_MPS:-}${CFG_BOTH:-}" ]]; then
  echo "  เลือก | จาก selection: ของ $DATASET_CONFIG"
else
  echo "  เลือก | จาก env.sh ($DATASET_CONFIG ไม่มีบล็อก selection:)"
fi
echo "        | target_n=$TARGET_N  max_per_species=$MPS  seed=$SEED  genus_both_classes=$BOTH"
[[ -n "${TARGET_N_OVERRIDE:-}${MPS_OVERRIDE:-}" ]] && \
  echo "        | *_OVERRIDE ถูกตั้งไว้ - ค่านี้ไม่ได้อยู่ใน config ห้ามใช้สร้างชุดจริง"

ARGS=(--meta-dir "$META_DIR"
      --pool-dir "$POOL_DIR"
      --target-n "$TARGET_N"
      --max-per-species "$MPS"
      --cap "${FRAG_CAP:-8}"
      --seed "$SEED")
[[ "$BOTH" == "1" ]] && ARGS+=(--require-genus-both-classes)

if [[ -n "${SIMULATE:-}" ]]; then
  read -r -a _ladder <<< "${LADDER:-$TARGET_N}"
  ARGS+=(--simulate --ladder "${_ladder[@]}")
  python -u server/_select_assemblies.py "${ARGS[@]}"
else
  mkdir -p "$META_DIR"
  srun python -u server/_select_assemblies.py "${ARGS[@]}"
fi

banner "06 เสร็จ"
