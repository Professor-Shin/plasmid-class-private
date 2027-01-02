#!/bin/bash
#SBATCH --job-name=plasme_train
#SBATCH --partition=gpu
#SBATCH --qos=gpu40g
#SBATCH --gres=gpu:7g.40gb:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
#
# Train PLASMe's transformer on our v3 sentences and score the held-out sets.
#
#   1  baseline/plasme_arch/train_plasme.py  -> model.pt, history.csv
#   2  train_pc_model.predict() on test, val_pos, val_neg -> *.pred.tsv
#
# Stage 1 is OURS, stage 2 is THEIRS. The model class, every hyperparameter and
# the inference path all come from tools/PLASMe; what we replaced is the
# training loop, because theirs saves only the final epoch while our ESM-2 side
# picks its checkpoint on validation. The four deviations are listed at the top
# of train_plasme.py. 30 epochs, selection on validation MCC at threshold 0.5.
#
# Runs in $ENV_ML, which carries torch 2.5.1+cu124 and sklearn 1.7.2.
# $ENV_PLASME's torch is the +cpu build, which is why training does not use it.
# No diamond here, so unlike 24_plasme_vec.sh nothing is appended to PATH.
#
# Needs all five sets from 24_plasme_vec.sh: 253,627 training sentences and
# 59,657 validation ones. Cost was estimated at ~16 min on the GPU from
# 9.6 PFLOP of arithmetic at an assumed 10 TFLOPS - a guess, hence the 8 h
# wall. EPOCHS= overrides.

set -euo pipefail

PROJECT="${PROJECT:?source server/env.sh first}"
source "$PROJECT/server/env.sh"
source "$PROJECT/server/lib.sh" 2>/dev/null || true

VEC="$PROJECT/baseline/plasme_arch/vec"
OUT="${PLASME_TRAIN_OUT:-$PROJECT/baseline/plasme_arch/model_v3}"
EPOCHS="${EPOCHS:-30}"

for s in train_pos train_neg val_pos val_neg test; do
  [[ -s "$VEC/$s/sentence.feat" ]] || {
    echo "FATAL: missing $VEC/$s/sentence.feat - run 24_plasme_vec.sh SET=$s" >&2
    exit 1; }
done

cuaim_modules gpu
cuaim_activate "$ENV_ML"
PY="$ENV_ML/bin/python"

mkdir -p "$OUT"

echo "=== 1/2  train ($EPOCHS epochs, best epoch by validation MCC)"
if [[ -s "$OUT/model.pt" ]]; then
  echo "    SKIP  $OUT/model.pt exists"
else
  t0=$(date +%s)
  "$PY" "$PROJECT/baseline/plasme_arch/train_plasme.py" \
      --vec-dir "$VEC" --out-dir "$OUT" --plasme-dir "$PLASME_DIR" --epochs "$EPOCHS"
  echo "    train wall: $(( $(date +%s) - t0 )) s"
fi

echo "=== 2/2  predict() on test, val_pos, val_neg"
cd "$PLASME_DIR"
for s in test val_pos val_neg; do
  dst="$OUT/$s.pred.tsv"
  if [[ -s "$dst" ]]; then
    echo "    SKIP  $dst exists"
    continue
  fi
  "$PY" - "$VEC/$s" "$OUT/model.pt" "$dst" <<'PY'
import sys
sys.path.insert(0, ".")
from train_pc_model import predict
test_dir, model_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
predict(test_dir=test_dir, model_path=model_path, pred_ouput=out, logit_thres=0.5)
PY
  echo "    $s: $(wc -l < "$dst") rows -> $dst"
done

echo
echo "=== done"
[[ -s "$OUT/summary.json" ]] && cat "$OUT/summary.json"
