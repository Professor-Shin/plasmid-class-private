#!/bin/bash -l
#SBATCH --job-name=tools-serial
#SBATCH --output=server/logs/tools-serial-%j.out
#SBATCH --error=server/logs/tools-serial-%j.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=40
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#
# All shards of ONE tool inside ONE Slurm job, instead of an array.
#
#   bash/sbatch server/15_tools_serial.sh platon|mobsuite|plasme|plasmidhunter
#
# Why this exists: cpu40h rejects any array over 30 elements with
# QOSMaxSubmitJobPerUserLimit, because every element counts as a submitted job
# against that per-user limit - measured by bisection on 2026-12-27, 30 accepted
# and 31 refused. v3's test split is 5,470 shards, so the array route cannot run
# this at all; MaxArraySize=1001 would block it even if the submit limit did not.
# The manual's own answer to "a numbered series of programs that must fit one
# allocation" is the loop in section 5.3.2, which is what this is - with the
# shards run a few at a time so the 40 CPUs are not left idle.
#
# It calls 11_platon.sh / 12_mobsuite.sh unchanged, but gives each worker a
# CONTIGUOUS BLOCK of the manifest through SHARD_RANGE rather than one shard,
# because those scripts hoist their module load, conda activation and database
# lookup above the per-shard loop. One invocation per shard would pay that setup
# 5,470 times instead of once per block. Those scripts skip a shard whose output
# already exists, so this stays resumable: submit it again and it picks up where
# it stopped.
#
# Four tools chained so each one gets the whole 40-CPU quota in turn, which
# finishes sooner than four jobs sharing it - the slowest would otherwise run on
# a quarter of the machine while the others sat idle:
#
#   J=$(sbatch --parsable server/15_tools_serial.sh plasme)
#   for t in platon plasmidhunter mobsuite; do
#     J=$(sbatch --parsable --dependency=afterany:$J server/15_tools_serial.sh $t)
#   done
#
# TOOL_PARALLEL blocks run at once, each with CPUS_PER_TOOL threads; the product
# is kept at or below the CPUs this job asked for, and CPUS_PER_TOOL is derived
# from that division rather than inherited.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

TOOL="${1:-${TOOL:-platon}}"
case "$TOOL" in
  platon)        SCRIPT="server/11_platon.sh" ;;
  mobsuite)      SCRIPT="server/12_mobsuite.sh" ;;
  plasme)        SCRIPT="server/16_plasme.sh" ;;
  plasmidhunter) SCRIPT="server/17_plasmidhunter.sh" ;;
  blastn)        SCRIPT="server/18_blastn.sh" ;;
  *) echo "FATAL: usage: $0 platon|mobsuite|plasme|plasmidhunter|blastn" >&2; exit 2 ;;
esac

# PLASMe used to be throttled to 2 on the assumption that it holds its 12 GB
# BLAST database in memory per shard. The v3 probe (job 442998, runtime.json)
# measured peak RSS at 2.0-2.1 GiB, below Platon's 3.4 GiB, so the assumption was
# wrong and the throttle is gone. PLASME_PARALLEL still overrides it if a run
# ever proves otherwise; raise --mem to match if you use it.
if [[ "$TOOL" == "plasme" && -n "${PLASME_PARALLEL:-}" && -z "${TOOL_PARALLEL:-}" ]]; then
  TOOL_PARALLEL="$PLASME_PARALLEL"
fi

MANIFEST="$SHARD_DIR/manifest.csv"
[[ -f "$MANIFEST" ]] || { echo "FATAL: no manifest $MANIFEST - run 10_shard.sh" >&2; exit 1; }
N="$(( $(wc -l < "$MANIFEST") - 1 ))"
PAR="${TOOL_PARALLEL:-$MAX_PARALLEL}"
CPUS="${SLURM_CPUS_PER_TASK:-$(( PAR * 4 ))}"

# env.sh defaults CPUS_PER_TOOL to SLURM_CPUS_PER_TASK so an array task's threads
# always match its allocation. Here the allocation is the WHOLE job and $PAR
# shards share it, so the division has to happen before any child sees it.
PER_SHARD_CPUS=$(( CPUS / PAR ))
(( PER_SHARD_CPUS >= 1 )) || PER_SHARD_CPUS=1
export CPUS_PER_TOOL="$PER_SHARD_CPUS"

# Blocks, not shards: more blocks than workers so a slow block cannot leave a
# worker idle at the end, but few enough that the per-block setup stays noise.
BLOCKS="${TOOL_BLOCKS:-$(( PAR * 8 ))}"
(( BLOCKS > N )) && BLOCKS=$N
(( BLOCKS >= 1 )) || BLOCKS=1
WIDTH=$(( (N + BLOCKS - 1) / BLOCKS ))

banner "$TOOL | $N shards in blocks of $WIDTH, $PAR blocks at a time, $CPUS_PER_TOOL threads each ($CPUS cpus allocated)"
mkdir -p "$SERVER_LOGS"

# One log per BLOCK, named by the manifest line it starts at.
seq 1 "$WIDTH" "$N" | xargs -P "$PAR" -I{} bash -c '
    first="$1"; width="$2"; n="$3"; script="$4"; logs="$5"; tool="$6"
    last=$(( first + width - 1 )); (( last > n )) && last=$n
    log="$logs/$tool-serial-$(printf %05d "$first").out"
    if SHARD_RANGE="$first-$last" bash "$script" > "$log" 2>&1; then
      echo "  ok   shards $first-$last"
    else
      echo "  FAIL shards $first-$last (see $log)"
      exit 1
    fi
  ' _ {} "$WIDTH" "$N" "$SCRIPT" "$SERVER_LOGS" "$TOOL" && rc=0 || rc=$?

if (( rc != 0 )); then
  echo
  echo "FATAL: at least one block failed; the lines above name them." >&2
  echo "       Finished shards are kept, so resubmitting this script retries" >&2
  echo "       only what is missing." >&2
  exit 1
fi

banner "$TOOL complete - all $N shards have output"
