#!/bin/bash -l
#SBATCH --job-name=blastn
#SBATCH --output=server/logs/blastn-%A_%a.out
#SBATCH --error=server/logs/blastn-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-500%4
#
# PLASMe's first stage ON ITS OWN: blastn against the packaged PLSDB copy, and
# nothing after it. Same per-shard structure as 16_plasme.sh.
#
# WHY THIS EXISTS. Two separate uses, both measured before it was written:
#
#   1. As a baseline in its own right. Scored off the identity and coverage
#      already captured for the test split, blastn alone reaches MCC 0.6250,
#      ahead of PlasmidHunter, MOB-recon and Platon, at 9.1 CPU-hours for the
#      whole split - 1.7% of what the full PLASMe pipeline costs. A reviewer
#      will ask what the learned parts buy over a database lookup; this is the
#      row that answers it.
#
#   2. To tune the BLASTn+ESM-2 hybrid OUTSIDE the test split. The thresholds
#      reported so far were swept on test, which makes them an oracle. Tuning
#      them needs blastn on the validation split, which no earlier run produced
#      because tools-baseline only ever ran on test (config_v3.yaml:60-62).
#
# THE COMMAND IS COPIED, NOT RE-DERIVED. PLASMe.py:189 is
#   blastn -query {contigs} -db {plsdb_Mar30} -num_threads {n} -outfmt 6
# with no -evalue, no -perc_identity and no -max_target_seqs. Any flag added
# here would make these numbers something other than PLASMe's first stage.
#
# An empty blastn.csv is a RESULT, not a failure: it means no contig in the
# shard resembles anything in PLSDB. PLASMe crashes on that case (16_plasme.sh
# carries the reasoning); here there is nothing downstream to crash, so the
# empty file is kept and the shard is marked done.
#
# Resumable through the same .done sentinel as the other tools.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

MANIFEST="$SHARD_DIR/manifest.csv"

cuaim_modules
cuaim_activate "$ENV_PLASME"
require_dirs "$PLASME_DB"
if [[ ! -f "$PLASME_DB/plsdb_Mar30.nsq" ]]; then
  echo "FATAL: $PLASME_DB holds no plsdb_Mar30.nsq, so the BLAST database was" >&2
  echo "       never built. Re-run 00_setup_envs.sh." >&2
  exit 1
fi
mkdir -p "$TOOL_OUT/blastn"

run_shard() {
  local LINE="$1" SHARD="$2"
  local OUT="$TOOL_OUT/blastn/$SHARD"
  local FASTA="$SHARD_DIR/$SHARD.fasta"

  banner "blastn | shard $SHARD (manifest line $LINE)"

  if [[ -f "$OUT/.done" ]]; then
    echo "SKIP: $OUT/.done exists ($(wc -l < "$OUT/blastn.csv" 2>/dev/null || echo 0) hit rows)"
    return 0
  fi
  if [[ ! -s "$FASTA" ]]; then
    echo "FATAL: missing or empty shard FASTA $FASTA - run 10_shard.sh" >&2
    return 1
  fi

  local N_CONTIGS N_BP STAGE
  N_CONTIGS="$(shard_field "$MANIFEST" "$SHARD" n_fragments)"
  N_BP="$(shard_field "$MANIFEST" "$SHARD" bp)"
  echo "  input    $FASTA ($N_CONTIGS contigs, $N_BP bp)"
  echo "  database $PLASME_DB/plsdb_Mar30"
  echo "  threads  $CPUS_PER_TOOL"

  STAGE="$TOOL_OUT/blastn/.stage-$SHARD-${SLURM_JOB_ID:-$$}-$LINE"
  rm -rf "$STAGE"; mkdir -p "$STAGE"

  # No program name after `--`: timed_tool hands the args to run_tool, which
  # resolves the TOOL LABEL (argument 2) on PATH and execs it. Repeating
  # "blastn" here makes blastn its own first positional argument and it exits 1
  # with "Too many positional arguments".
  timed_tool "$STAGE/runtime.json" blastn "$SHARD" "$N_CONTIGS" "$N_BP" -- \
      -query "$FASTA" -db "$PLASME_DB/plsdb_Mar30" \
      -num_threads "$CPUS_PER_TOOL" -out "$STAGE/blastn.csv" -outfmt 6

  # -out always creates the file; an empty one means no contig aligned.
  [[ -f "$STAGE/blastn.csv" ]] || { echo "FATAL: blastn wrote no file" >&2; return 1; }

  rm -rf "$OUT"; mkdir -p "$OUT"
  mv "$STAGE/blastn.csv" "$STAGE/runtime.json" "$OUT/"
  rm -rf "$STAGE"

  echo "  hit rows: $(wc -l < "$OUT/blastn.csv") over $N_CONTIGS contigs"
  touch "$OUT/.done"
  banner "blastn done | shard $SHARD"
}

foreach_shard "$MANIFEST" run_shard
