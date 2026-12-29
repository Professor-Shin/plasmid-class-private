#!/bin/bash -l
#SBATCH --job-name=ph_features
#SBATCH --output=server/logs/ph_features-%A_%a.out
#SBATCH --error=server/logs/ph_features-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-500%10
#
# PlasmidHunter's featurisation, kept instead of thrown away.
#
# 17_plasmidhunter.sh runs the released tool, which deletes its temp directory
# and leaves only predictions.tsv - so the gene-content profile its Gaussian
# naive Bayes is computed from is gone, and nothing on disk can be refitted on
# our training split. This runs the same Prodigal + DIAMOND steps through the
# same functions (tools-baseline/ph_features.py imports them from the installed
# package) and writes the profile.
#
# 10 concurrent tasks x 4 CPUs = the 40-CPU cpu40h ceiling, so this script wants
# the queue to itself; it is the expensive stage of the PlasmidHunter refit and
# there is no point running it beside another array that would halve both.
#
# Same two upstream behaviours 17_plasmidhunter.sh works around apply: the
# output directory is a disposable stage, and the DIAMOND database must already
# be installed (00_setup_envs.sh), because a compute node may have no internet
# and 10 tasks would try to download it at once.
#
# Resumable: a shard whose output directory carries a .done sentinel is skipped.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

MANIFEST="$SHARD_DIR/manifest.csv"

cuaim_modules
cuaim_activate "$ENV_PH"

PH_PKG="$(python -c 'import os, PlasmidHunter; print(os.path.dirname(PlasmidHunter.__file__))')"
PH_DBFILE="$PH_PKG/database/database.dmnd"
if [[ ! -s "$PH_DBFILE" ]]; then
  echo "FATAL: PlasmidHunter's DIAMOND database is not installed at" >&2
  echo "       $PH_DBFILE" >&2
  echo "       Run: bash server/00_setup_envs.sh" >&2
  exit 1
fi
mkdir -p "$TOOL_OUT/ph_features"

run_shard() {
  local LINE="$1" SHARD="$2"
  local OUT="$TOOL_OUT/ph_features/$SHARD"
  local FASTA="$SHARD_DIR/$SHARD.fasta"

  banner "ph_features | shard $SHARD (manifest line $LINE)"

  if [[ -f "$OUT/.done" ]]; then
    echo "SKIP: $OUT/.done exists"
    return 0
  fi
  if [[ ! -s "$FASTA" ]]; then
    echo "FATAL: missing or empty shard FASTA $FASTA - run 10_shard.sh" >&2
    return 1
  fi

  local N_CONTIGS N_BP STAGE RC
  N_CONTIGS="$(shard_field "$MANIFEST" "$SHARD" n_fragments)"
  N_BP="$(shard_field "$MANIFEST" "$SHARD" bp)"
  echo "  input    $FASTA ($N_CONTIGS contigs, $N_BP bp)"

  STAGE="$TOOL_OUT/ph_features/.stage-$SHARD-${SLURM_JOB_ID:-$$}-$LINE"
  rm -rf "$STAGE"

  RC=0
  timed_tool "$STAGE.runtime.json" python "$SHARD" "$N_CONTIGS" "$N_BP" -- \
      tools-baseline/ph_features.py \
      --fasta "$FASTA" --outdir "$STAGE" \
      --database "$PH_DBFILE" --cpu "$CPUS_PER_TOOL" || RC=$?

  if [[ $RC -ne 0 ]]; then
    echo "FATAL: ph_features.py exited $RC on shard $SHARD" >&2
    ls -la "$STAGE" >&2 || true
    return 1
  fi
  # An EMPTY hits.tsv.gz is a result (nothing in the shard hit the database), so
  # only its absence is fatal. -f, not -s.
  if [[ ! -f "$STAGE/hits.tsv.gz" ]]; then
    echo "FATAL: ph_features.py wrote no hits.tsv.gz in $STAGE" >&2
    ls -la "$STAGE" >&2 || true
    return 1
  fi

  rm -rf "$OUT"
  mv "$STAGE" "$OUT"
  [[ -f "$STAGE.runtime.json" ]] && mv -f "$STAGE.runtime.json" "$OUT/runtime.json"
  touch "$OUT/.done"
  banner "ph_features done | shard $SHARD"
}

foreach_shard "$MANIFEST" run_shard
