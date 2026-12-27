#!/bin/bash -l
#SBATCH --job-name=platon
#SBATCH --output=server/logs/platon-%A_%a.out
#SBATCH --error=server/logs/platon-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=1-500%3
#
# One array task per SLICE of the shard manifest - see foreach_shard in lib.sh
# for why it is a slice and not a single shard (MaxArraySize caps the array
# index at 1001 and v3's test split has 5,470 shards). submit_all.sh overrides
# the array range, partition, qos and account from env.sh on the command line,
# because #SBATCH directives cannot read variables - the values above are only
# sane defaults.
#
# Why --array=...%3 : the documented cpu40h QoS grants 40 CPUs (sacctmgr agrees)
# and the manual (5.1.2) warns limits may apply to a user's COMBINED activity.
# At 4 CPUs a task that is 10 tasks in total, and these four tool arrays are
# meant to run together, so their throttles are split by measured cost:
# platon 3, plasme 4, plasmidhunter 2, mob_recon 1.
#
# Why --characterize : it deactivates Platon's filters and reports RDS and every
# hallmark column for EVERY contig. Without it the TSV holds only the contigs
# already classified as plasmid, and neither a continuous score nor the other two
# filter modes could be recovered. The three published modes are then re-derived
# offline by tools-baseline/toolbase/rules.py, and 13_smoke_tools.sh proves that
# re-derivation against a real `--mode accuracy` run before this is trusted.
#
# Resumable: a shard whose TSV already exists is skipped, so a task that hit the
# time limit or a node failure can be resubmitted with the same command.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

MANIFEST="$SHARD_DIR/manifest.csv"

# Hoisted above the loop on purpose: loading the modules, activating the env and
# checking the database cost the same whether the task runs one shard or eleven,
# and the v3 probe measured Platon's fixed cost per invocation at 94 CPU-seconds
# against 231 per Mbp - on a median 0.20 Mbp shard the setup IS the run.
cuaim_modules
cuaim_activate "$ENV_PLATON"
require_dirs "$PLATON_DB"
mkdir -p "$TOOL_OUT/platon"

run_shard() {
  local LINE="$1" SHARD="$2"
  local OUT="$TOOL_OUT/platon/$SHARD"
  local FASTA="$SHARD_DIR/$SHARD.fasta"

  banner "platon | shard $SHARD (manifest line $LINE)"

  if [[ -s "$OUT/$SHARD.tsv" ]]; then
    echo "SKIP: $OUT/$SHARD.tsv already exists ($(wc -l < "$OUT/$SHARD.tsv") lines)"
    return 0
  fi
  if [[ ! -s "$FASTA" ]]; then
    echo "FATAL: missing or empty shard FASTA $FASTA - run 10_shard.sh" >&2
    return 1
  fi

  mkdir -p "$OUT"

  local N_CONTIGS N_BP STAGE
  N_CONTIGS="$(shard_field "$MANIFEST" "$SHARD" n_fragments)"
  N_BP="$(shard_field "$MANIFEST" "$SHARD" bp)"
  echo "  input    $FASTA ($N_CONTIGS contigs, $N_BP bp, $(du -h "$FASTA" | cut -f1))"
  echo "  database $PLATON_DB"
  echo "  threads  $CPUS_PER_TOOL"

  # Write into a scratch directory and move it into place only on success, so an
  # interrupted task never leaves a half-written TSV that the skip check above
  # would mistake for a finished shard.
  STAGE="$TOOL_OUT/platon/.stage-$SHARD-${SLURM_JOB_ID:-$$}"
  rm -rf "$STAGE"
  mkdir -p "$STAGE"

  # Called directly rather than through srun: run_tool is a shell function (it
  # switches between conda and a Singularity image on one variable) and srun execs
  # a binary, so it cannot launch one. A single-task array element needs no job
  # step of its own - the manual's own batch example in 4.4.5 calls its program
  # directly too.
  #
  # timed_tool wraps run_tool and writes wall clock, CPU seconds and peak RSS to
  # runtime.json inside the stage, which is moved into $OUT with the rest. sacct
  # accounts per JOB and a task now holds a whole slice of shards, so this is the
  # only place a per-SHARD cost can come from. A shard that already has output is
  # skipped above and keeps whatever record it had - re-running finished shards
  # just to collect timings would change the results they produced.
  timed_tool "$STAGE/runtime.json" platon "$SHARD" "$N_CONTIGS" "$N_BP" -- \
       --db "$PLATON_DB" \
       --output "$STAGE" \
       --prefix "$SHARD" \
       --characterize \
       --threads "$CPUS_PER_TOOL" \
       --verbose \
       "$FASTA"

  if [[ ! -s "$STAGE/$SHARD.tsv" ]]; then
    echo "FATAL: platon produced no $SHARD.tsv in $STAGE" >&2
    ls -la "$STAGE" >&2 || true
    return 1
  fi

  mv -f "$STAGE"/* "$OUT"/
  rmdir "$STAGE"

  echo "  rows in TSV: $(( $(wc -l < "$OUT/$SHARD.tsv") - 1 ))"
  banner "platon done | shard $SHARD"
}

foreach_shard "$MANIFEST" run_shard
