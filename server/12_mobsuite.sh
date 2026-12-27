#!/bin/bash -l
#SBATCH --job-name=mobsuite
#SBATCH --output=server/logs/mobsuite-%A_%a.out
#SBATCH --error=server/logs/mobsuite-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=1-500%1
#
# One array task per SLICE of the shard manifest, the same structure as
# 11_platon.sh: MaxArraySize caps the array index at 1001 and v3's test split
# has 5,470 shards, so a task walks a slice and calls the tool once per shard
# (foreach_shard in lib.sh carries the full reasoning and the measurement that
# ruled out merging the FASTAs instead). At 4 CPUs a task, the four tool arrays
# split the 40-CPU cpu40h ceiling as platon 3, plasme 4, plasmidhunter 2,
# mob_recon 1.
# A shard whose contig_report.txt already exists is skipped, so the array is
# resumable.
#
# mob_recon reconstructs plasmids from the contigs of ONE isolate, which is why
# the shard is an assembly rather than an arbitrary batch of fragments. Note it
# discards contigs below its --min_length (1000 bp by default); the collector
# re-joins those as unclassified instead of dropping them from the denominator.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

MANIFEST="$SHARD_DIR/manifest.csv"

# Hoisted above the loop: the env, the database check and the three `mob_recon
# --help` probes below are per-TASK costs, and re-running them once per shard
# would dwarf mob_recon's own 14 CPU-seconds of fixed cost per invocation.
cuaim_modules
cuaim_activate "$ENV_MOB"
require_dirs "$MOB_DB"
mkdir -p "$TOOL_OUT/mobsuite"

# The flag that points mob_recon at a database directory has been renamed between
# releases, and the upstream README does not document every option, so discover
# it instead of guessing. 00_setup_envs.sh saved the full --help for reference.
MOB_HELP="$(mob_recon --help 2>&1 || true)"
DB_ARGS=()
for f in --database_directory -d; do
  if grep -q -- "$f" <<<"$MOB_HELP"; then
    DB_ARGS=("$f" "$MOB_DB")
    break
  fi
done
if [[ ${#DB_ARGS[@]} -eq 0 ]]; then
  echo "  note: mob_recon exposes no database-directory flag; relying on its default"
  echo "        location. If it tries to download the database on a compute node"
  echo "        without internet, this task will fail here."
fi

THREAD_ARGS=()
for f in --num_threads -n; do
  if grep -q -- "$f" <<<"$MOB_HELP"; then
    THREAD_ARGS=("$f" "$CPUS_PER_TOOL")
    break
  fi
done

MIN_LEN="$(awk -F': *' '/min_length/ {print $2; exit}' "$TOOLS_CONFIG" 2>/dev/null || echo 1000)"
LEN_ARGS=()
if grep -q -- "--min_length" <<<"$MOB_HELP"; then
  LEN_ARGS=(--min_length "${MIN_LEN:-1000}")
fi

run_shard() {
  local LINE="$1" SHARD="$2"
  local OUT="$TOOL_OUT/mobsuite/$SHARD"
  local FASTA="$SHARD_DIR/$SHARD.fasta"

  banner "mob_recon | shard $SHARD (manifest line $LINE)"

  if [[ -s "$OUT/contig_report.txt" ]]; then
    echo "SKIP: $OUT/contig_report.txt already exists"
    return 0
  fi
  if [[ ! -s "$FASTA" ]]; then
    echo "FATAL: missing or empty shard FASTA $FASTA - run 10_shard.sh" >&2
    return 1
  fi

  local N_CONTIGS N_BP STAGE
  N_CONTIGS="$(shard_field "$MANIFEST" "$SHARD" n_fragments)"
  N_BP="$(shard_field "$MANIFEST" "$SHARD" bp)"
  echo "  input    $FASTA ($N_CONTIGS contigs, $N_BP bp, $(du -h "$FASTA" | cut -f1))"
  echo "  database ${DB_ARGS[*]:-<tool default>}"
  echo "  threads  ${THREAD_ARGS[*]:-<tool default>}"
  echo "  min len  ${LEN_ARGS[*]:-<tool default>}"

  # Staged, then moved on success, so an interrupted task cannot leave a partial
  # contig_report.txt that the skip check above would treat as finished.
  STAGE="$TOOL_OUT/mobsuite/.stage-$SHARD-${SLURM_JOB_ID:-$$}"
  rm -rf "$STAGE"

  # The runtime record goes BESIDE the stage, not inside it: mob_recon --force
  # recreates its output directory, which would take any file written there first
  # with it. See 11_platon.sh for why these timings are collected at all.
  timed_tool "$STAGE.runtime.json" mob_recon "$SHARD" "$N_CONTIGS" "$N_BP" -- \
       --infile "$FASTA" \
       --outdir "$STAGE" \
       "${DB_ARGS[@]}" "${THREAD_ARGS[@]}" "${LEN_ARGS[@]}" \
       --force

  if [[ ! -s "$STAGE/contig_report.txt" ]]; then
    echo "FATAL: mob_recon produced no contig_report.txt in $STAGE" >&2
    ls -la "$STAGE" >&2 || true
    return 1
  fi

  rm -rf "$OUT"
  mv "$STAGE" "$OUT"
  [[ -f "$STAGE.runtime.json" ]] && mv -f "$STAGE.runtime.json" "$OUT/runtime.json"

  echo "  rows in contig_report: $(( $(wc -l < "$OUT/contig_report.txt") - 1 ))"
  banner "mob_recon done | shard $SHARD"
}

foreach_shard "$MANIFEST" run_shard
