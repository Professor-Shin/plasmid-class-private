#!/bin/bash
#SBATCH --job-name=plasme_pc
#SBATCH --qos=cpu40h
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
#
# Build the protein-cluster vocabulary PLASMe's transformer reads, from OUR
# train split only. Three stages, each skipped if its output is already there,
# so a job that hits the wall is simply resubmitted:
#
#   1  extract train plasmid replicons        -> pc/ref_*.fna
#   2  prodigal over the chunks in parallel   -> pc/ref_protein.faa
#   3  PLASMe's own build_pc_db()             -> pc/db/prot.p2a  (diamond + mcl)
#
# Stage 3 calls build_pc_db() out of $PLASME_DIR/train_pc_model.py rather than
# reimplementing diamond+mcl, so the clustering is theirs, not ours.
#
# NOTE: mcl and mcxload come from bioconda and are NOT in $ENV_PLASME by
# default. Install them before the first run:
#   conda install -p "$ENV_PLASME" -c bioconda mcl   # ships mcl and mcxload
# (do NOT run conda clean - ~/.conda/pkgs is shared with other users)
#
# STOP_AFTER=1 or STOP_AFTER=2 ends the run after that stage. 23b_plasme_pc_probe.sh
# uses STOP_AFTER=2 to get ref_protein.faa without paying for stage 3, whose
# cost is the thing it is measuring.
#
# What that probe measured (job 444548, 2026-12-31), on the real reference of
# 1,647,578 proteins: diamond blastp all-vs-all scales as K^1.38 in time and
# K^1.31 in memory, which puts the full run near 30 min wall on 16 threads and
# near 50 GB peak RSS. The --mem above is 128G because of that 50 GB, not
# because anything needs it - 64G, what this script asked for until then, would
# have been OOM-killed. mcl is the cheap half: ~4 min and ~4 GB on the ~37M
# edges diamond is expected to emit.

set -euo pipefail

PROJECT="${PROJECT:?source server/env.sh first}"
source "$PROJECT/server/env.sh"
source "$PROJECT/server/lib.sh" 2>/dev/null || true

CPUS="${SLURM_CPUS_PER_TASK:-16}"
OUT="$PROJECT/baseline/plasme_arch/pc"
# The split table PLASMe's vocabulary is built from. It was hardcoded to v2
# (data/metadata/replicons_split_v2.csv) until 2026-12-25, which would have
# built the vocabulary from v2's train split while everything else ran on v3 -
# silently, because the file still exists. Default to v3 and refuse to run if
# the file is missing; override with META=... for a different dataset version.
META="${META:-$PROJECT/dataset pipeline1/data/metadata_v3/replicons_split_v3.csv}"
FASTA_ROOT="$PROJECT/dataset pipeline1"
PY="$ENV_PLASME/bin/python"

[[ -r "$META" ]] || {
  echo "FATAL: ไม่มีตาราง split ที่ $META" >&2
  echo "       รัน 09_cluster_build.sh ให้จบก่อน หรือสั่ง META=<path> ถ้าจะใช้ชุดอื่น" >&2
  exit 1; }

mkdir -p "$OUT"

for exe in prodigal diamond mcl mcxload; do
  command -v "$ENV_PLASME/bin/$exe" >/dev/null 2>&1 || [[ -x "$ENV_PLASME/bin/$exe" ]] || {
    echo "FATAL: $exe is not in $ENV_PLASME" >&2
    echo "       conda install -p \"\$ENV_PLASME\" -c bioconda $exe" >&2
    exit 1; }
done
export PATH="$ENV_PLASME/bin:$PATH"

echo "=== 1/3  extract train plasmid replicons"
if compgen -G "$OUT/ref_*.fna" > /dev/null; then
  echo "    SKIP  $(ls "$OUT"/ref_*.fna | wc -l) chunks already present"
else
  "$PY" "$PROJECT/baseline/plasme_arch/make_ref_proteins.py" \
      --metadata "$META" --split train --replicon-type plasmid \
      --fasta-root "$FASTA_ROOT" --out-dir "$OUT" --chunks "$CPUS"
fi

if [[ "${STOP_AFTER:-}" == "1" ]]; then
  echo "=== STOP_AFTER=1 — หยุดหลังแตก chunk ตามที่สั่ง"
  exit 0
fi

echo "=== 2/3  prodigal -p meta over the chunks ($CPUS in parallel)"
if [[ -s "$OUT/ref_protein.faa" ]]; then
  echo "    SKIP  ref_protein.faa exists ($(grep -c '^>' "$OUT/ref_protein.faa") proteins)"
else
  ls "$OUT"/ref_*.fna | xargs -P "$CPUS" -I{} \
      prodigal -m -p meta -q -i {} -a {}.faa -o /dev/null
  cat "$OUT"/ref_*.fna.faa > "$OUT/ref_protein.faa"
  echo "    $(grep -c '^>' "$OUT/ref_protein.faa") proteins"
fi

if [[ "${STOP_AFTER:-}" == "2" ]]; then
  echo "=== STOP_AFTER=2 — หยุดก่อนขั้น build_pc_db() ตามที่สั่ง"
  echo "    ref_protein.faa: $(grep -c '^>' "$OUT/ref_protein.faa") proteins"
  exit 0
fi

echo "=== 3/3  build_pc_db(): diamond all-vs-all + mcl"
if [[ -s "$OUT/db/prot.p2a" ]]; then
  echo "    SKIP  $OUT/db/prot.p2a exists"
else
  mkdir -p "$OUT/db"
  cd "$PLASME_DIR"
  "$PY" - "$OUT/ref_protein.faa" "$OUT/db" "$CPUS" <<'PY'
import sys, types

# train_pc_model.py imports sklearn.metrics at the top of the file, for the
# precision/recall line that train() prints - and $ENV_PLASME has no sklearn,
# so the import alone killed job 444575 twelve seconds in. build_pc_db() itself
# touches nothing but os and subprocess, so stand a stub in front of the import
# rather than reshape an environment that PLASMe inference also runs in. The
# stub RAISES if anything actually calls it, so a later step that really does
# need sklearn cannot slide past this quietly.
def _absent(*a, **k):
    raise RuntimeError("sklearn is not installed in $ENV_PLASME; install it "
                       "before running anything but build_pc_db()")

_metrics = types.ModuleType("sklearn.metrics")
_metrics.precision_score = _absent
_metrics.recall_score = _absent
_sklearn = types.ModuleType("sklearn")
_sklearn.metrics = _metrics
sys.modules.setdefault("sklearn", _sklearn)
sys.modules.setdefault("sklearn.metrics", _metrics)

sys.path.insert(0, ".")
from train_pc_model import build_pc_db
faa, db_dir, threads = sys.argv[1], sys.argv[2], int(sys.argv[3])
build_pc_db(faa, db_dir, threads)
PY
fi

echo
echo "=== done"
ls -la "$OUT" "$OUT/db" | sed 's/^/  /'
