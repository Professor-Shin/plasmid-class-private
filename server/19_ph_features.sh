#!/bin/bash -l
#SBATCH --job-name=ph_features
#SBATCH --output=server/logs/ph_features-%A_%a.out
#SBATCH --error=server/logs/ph_features-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=13
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --array=1-30%3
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
# ONE CALL PER TASK, NOT PER SHARD - the one way this differs from
# 17_plasmidhunter.sh and the only reason the train split is affordable.
# Measured on 20 ordinary train shards: 54.8 CPU-s a shard alone against 120.0
# CPU-s for all twenty together, i.e. 51.4 CPU-s of fixed per-call cost (mostly
# loading the 1.57 GB DIAMOND database) plus 0.29 CPU-s a contig. The train
# split's 23,305 shards are 355 CPU-hr one at a time and about 38 CPU-hr
# batched. foreach_shard still decides WHICH shards this task owns - the body
# appends their paths to a list instead of running the tool - so the slicing is
# the same code every other array script uses.
#
# WHY 30 TASKS, 3 AT A TIME, 13 CPUS. The cpu partition carries a partition QoS
# (limit_job_cpu) that nobody reads until it rejects a submission:
#
#   MaxSubmitJobsPerUser  30     an array element is a job, so --array=1-500 is
#                                refused outright with QOSMaxSubmitJobPerUserLimit
#   MaxJobsPerUser         3     only three elements ever run at once
#
# and QoS cpu40h caps the account at 40 CPUs. Three running tasks x 13 CPUs = 39,
# which is as much of the ceiling as 3 jobs can hold. The 30-job limit is per
# USER and this is a shared account, so the three splits are submitted one
# after another, not together.
#
# The DIAMOND database must already be installed (00_setup_envs.sh): a compute
# node may have no internet and 10 tasks would try to download it at once.
#
# Resumable at TASK granularity: a task whose output directory carries a .done
# sentinel exits immediately. A task that dies redoes its whole batch, which is
# the price of amortising the database load.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

MANIFEST="$SHARD_DIR/manifest.csv"
TASK="${SLURM_ARRAY_TASK_ID:-1}"

# foreach_shard's slice size CANNOT be left to default here. env.sh:216 sets
# SHARDS_PER_TASK=1 unconditionally, and foreach_shard checks SHARDS_PER_TASK
# BEFORE SLURM_ARRAY_TASK_MAX (lib.sh:297), so "one shard per task" wins over
# the derived slice and a 30-task array silently covers 30 of 23,305 shards and
# reports COMPLETED. That is exactly what job 444232 did. submit_all.sh gets
# this right by computing PER_TASK itself and exporting it; this script is
# submitted by hand, so it computes its own and overrides. PH_SHARDS_PER_TASK
# is the only way to ask for something else.
TOTAL_SHARDS=$(( $(wc -l < "$MANIFEST") - 1 ))
N_TASKS="${SLURM_ARRAY_TASK_MAX:-1}"
SHARDS_PER_TASK="${PH_SHARDS_PER_TASK:-$(( (TOTAL_SHARDS + N_TASKS - 1) / N_TASKS ))}"
export SHARDS_PER_TASK
echo "slice: $TOTAL_SHARDS shards / $N_TASKS tasks = $SHARDS_PER_TASK per task"
OUT="$TOOL_OUT/ph_features/task_$(printf '%05d' "$TASK")"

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

if [[ -f "$OUT/.done" ]]; then
  echo "SKIP: $OUT/.done exists ($(wc -l < "$OUT/processed.txt") fragments)"
  exit 0
fi

STAGE="$TOOL_OUT/ph_features/.stage-task$(printf '%05d' "$TASK")-${SLURM_JOB_ID:-$$}"
rm -rf "$STAGE"
mkdir -p "$STAGE"
LIST="$STAGE/shards.txt"
: > "$LIST"

# foreach_shard owns the slicing; the body only records which FASTA to read.
collect_shard() {
  local LINE="$1" SHARD="$2"
  local FASTA="$SHARD_DIR/$SHARD.fasta"
  [[ -s "$FASTA" ]] || { echo "FATAL: missing or empty $FASTA - run 10_shard.sh" >&2; return 1; }
  echo "$FASTA" >> "$LIST"
}
foreach_shard "$MANIFEST" collect_shard

if [[ ! -s "$LIST" ]]; then
  echo "this task owns no shard; nothing to do"
  rm -rf "$STAGE"
  exit 0
fi
N_SHARDS=$(wc -l < "$LIST")
banner "ph_features | task $TASK | $N_SHARDS shards"

RC=0
timed_tool "$STAGE.runtime.json" python "task_$TASK" "$N_SHARDS" 0 -- \
    tools-baseline/ph_features.py \
    --fasta-list "$LIST" --outdir "$STAGE" \
    --database "$PH_DBFILE" --cpu "$CPUS_PER_TOOL" || RC=$?

if [[ $RC -ne 0 ]]; then
  echo "FATAL: ph_features.py exited $RC on task $TASK" >&2
  ls -la "$STAGE" >&2 || true
  exit 1
fi
# An EMPTY hits.tsv.gz is a result (nothing in the batch hit the database), so
# only its absence is fatal. -f, not -s. processed.txt must be non-empty: it is
# the proof the batch was read at all.
[[ -f "$STAGE/hits.tsv.gz" ]] || { echo "FATAL: no hits.tsv.gz in $STAGE" >&2; exit 1; }
[[ -s "$STAGE/processed.txt" ]] || { echo "FATAL: no processed.txt in $STAGE" >&2; exit 1; }

rm -rf "$OUT"
mv "$STAGE" "$OUT"
[[ -f "$STAGE.runtime.json" ]] && mv -f "$STAGE.runtime.json" "$OUT/runtime.json"
touch "$OUT/.done"
banner "ph_features done | task $TASK | $(wc -l < "$OUT/processed.txt") fragments"
