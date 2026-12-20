#!/bin/bash -l
#SBATCH --job-name=sketch
#SBATCH --output=server/logs/sketch-%A_%a.out
#SBATCH --error=server/logs/sketch-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#
#   sbatch --array=1-20%10 server/08b_sketch.sh
#   N_SKETCH_SHARDS=20 sbatch --array=1-20%10 server/08b_sketch.sh   # ต้องตรงกัน
#
# MinHash sketch ของทุก replicon ที่ step05 จะ cluster ทำไว้ล่วงหน้า เพื่อให้ 09
# ไม่ต้อง sketch เอง เหตุผลเต็มอยู่หัวไฟล์ _sketch_prepass.py สรุปสั้น ๆ สามข้อ:
#
#   1. step05 เขียน sketch cache หลังลูป sketching จบทั้งหมดเท่านั้น ที่ 287 Gbp
#      ลูปนั้นกินราว 9 ชั่วโมง ถ้าโดน --time ตัดกลางทางคืองานหายทั้งหมด
#   2. sketching ขนานได้เต็มตัวแต่ไม่เคยถูกขนาน job 432966 จอง 16 คอร์ ใช้ 0.90
#   3. prepass เขียน chunk ทันทีที่เต็ม 2,000 replicon รันซ้ำแล้วข้ามของเดิม
#      ชน walltime ก็แค่ sbatch ใหม่
#
# --cpus-per-task=1 ตั้งใจ: sketch() เป็น numpy เธรดเดียว ขอมากกว่านี้คือจ่ายเปล่า
# --time=06:00:00 เขียนเป็นตัวหนังสือเพราะ #SBATCH อ่านตัวแปร shell ไม่ได้
# ที่ 20 shard คาดว่า shard ละ ~30 นาที ตั้ง 6 ชั่วโมงเผื่อ shard ที่ได้จีโนมใหญ่
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

N="${N_SKETCH_SHARDS:-20}"
S="${SLURM_ARRAY_TASK_ID:-1}"

banner "08b sketch prepass  (shard ${S}/${N}, config=${DATASET_CONFIG})"
cuaim_modules
cuaim_activate "$ENV_ML"
# _sketch_prepass.py อ่าน metadata_dir จาก config อยู่แล้ว เรียกตรงนี้เพื่อให้
# บรรทัดตรวจท้ายไฟล์พิมพ์ path ของเวอร์ชันที่รันจริง ไม่ใช่ data/metadata ตายตัว
resolve_meta_dir

srun python -u server/_sketch_prepass.py \
    --config "$PROJECT/dataset pipeline1/$DATASET_CONFIG" \
    --shard "$S" --n-shards "$N" \
    --flush-every "${SKETCH_FLUSH_EVERY:-2000}"

banner "08b shard ${S} เสร็จ"
echo "ครบทุก shard แล้วค่อย sbatch server/09_cluster_build.sh"
echo "ตรวจก่อนว่าครบ: ls \"$META_DIR/\"sketch_cache_k*_s*/ | wc -l"
