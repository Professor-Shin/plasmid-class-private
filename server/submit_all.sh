#!/bin/bash -l
# Submit the whole pipeline with the right dependencies, from the login node.
#
#   bash server/submit_all.sh                # everything
#   bash server/submit_all.sh tools          # the four published tools + Zou
#   bash server/submit_all.sh esm            # only the ESM-2 chain
#   TOOLS="plasme plasmidhunter" bash server/submit_all.sh tools
#                                            # only those tools (plus the gate,
#                                            # collection and report). Use this to
#                                            # add a tool without re-running the
#                                            # ones that already have results.
#   DRY_RUN=1 bash server/submit_all.sh      # print the sbatch commands only
#
# Resource values come from env.sh and are passed on the sbatch COMMAND LINE,
# which overrides the #SBATCH directives inside each script - those directives
# cannot read variables, so they only carry defaults.
#
#   10_shard ──┬─ 11_platon[1-N%P] ───────┬─ 14_collect_score ─┐
#              ├─ 12_mobsuite[1-N%P] ──────┤                    │
#              ├─ 16_plasme[1-N%P] ────────┤                    ├─ 30_report
#              ├─ 17_plasmidhunter[1-N%P] ─┤                    │
#              └─ 13_smoke_tools (gate) ───┘                    │
#   18_zou ───────────────────────────────────────────────────  ┤
#   20_esm_embed ── 21_esm_merge ── 22_esm_train ──────────────  ┘
#
# 13_smoke_tools is a GATE and runs in parallel with the tool jobs rather than
# before them: it runs all four tools on 20 fragments and proves that the two
# offline rule re-derivations (Platon's filter modes, PLASMe's presets) are
# exact. 14_collect_score depends on it with afterok, so if the gate fails
# nothing is scored.
#
# 18_zou depends on nothing: it is the one baseline that trains, so it reads the
# dataset directly rather than the per-assembly shards, and it asks for 16 CPUs
# rather than 40 so it fits alongside a tool job inside the cpu40h cap.

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/env.sh"

WHAT="${1:-all}"
cd "$PROJECT"
mkdir -p "$SERVER_LOGS"

ACCOUNT_FLAG=()
[[ -n "$CUAIM_ACCOUNT" ]] && ACCOUNT_FLAG=(--account="$CUAIM_ACCOUNT")

CPU_FLAGS=(--partition="$PART_CPU" --qos="$QOS_CPU" "${ACCOUNT_FLAG[@]}")
GPU_FLAGS=(--partition="$PART_GPU" --qos="$QOS_GPU" --gres="$GRES_GPU"
           --cpus-per-task="$GPU_CPUS" --mem="$GPU_MEM" "${ACCOUNT_FLAG[@]}")
TOOL_FLAGS=(--cpus-per-task="$CPUS_PER_TOOL" --mem="$MEM_PER_TOOL"
            --time="$TIME_PER_TOOL")

submit() {   # submit <description> <sbatch args...> ; echoes the job id
  local desc="$1"; shift
  if [[ -n "${DRY_RUN:-}" ]]; then
    echo "DRY  sbatch $*" >&2
    echo "0"
    return
  fi
  local out
  out="$(sbatch "$@")"
  local id="${out##* }"
  printf '%-22s job %s\n' "$desc" "$id" >&2
  echo "$id"
}

# Which of the four published tools to run. Default is all of them; TOOLS=...
# narrows it, which is how a newly added tool is run without touching the ones
# whose results are already collected. Every per-shard runner skips a shard that
# already has output, so re-running a finished tool is cheap but pointless.
ALL_TOOLS="platon mobsuite plasme plasmidhunter"
TOOLS="${TOOLS:-$ALL_TOOLS}"
for t in $TOOLS; do
  case " $ALL_TOOLS " in
    *" $t "*) ;;
    *) echo "FATAL: unknown tool '$t'; TOOLS must be a subset of: $ALL_TOOLS" >&2
       exit 2 ;;
  esac
done

echo "=== submitting on $(hostname) as $(whoami)"
echo "    project  $PROJECT"
echo "    cpu      partition=$PART_CPU qos=$QOS_CPU  ${CPUS_PER_TOOL} cpus x ${MAX_PARALLEL} parallel"
echo "    tools    $TOOLS"
echo "    gpu      partition=$PART_GPU qos=$QOS_GPU gres=$GRES_GPU"
echo

TOOLS_LAST=""
if [[ "$WHAT" == "all" || "$WHAT" == "tools" ]]; then
  SHARD_ID="$(submit "10_shard" "${CPU_FLAGS[@]}" --cpus-per-task=2 --mem=8G \
                     --time=01:00:00 "$HERE/10_shard.sh")"

  # The array size is the number of shards, which is the number of assemblies in
  # the test split. Read from the manifest when it already exists; otherwise fall
  # back to the count _dataset_facts.py asserts, since 10_shard has not run yet.
  N_SHARDS=116
  if [[ -f "$SHARD_DIR/manifest.csv" ]]; then
    N_SHARDS="$(( $(wc -l < "$SHARD_DIR/manifest.csv") - 1 ))"
    echo "    shards   $N_SHARDS (from manifest.csv)"
  else
    echo "    shards   $N_SHARDS (default; manifest.csv not written yet)"
    echo "             if 10_shard reports a different count, cancel the arrays and"
    echo "             resubmit this script - the manifest will then be read directly"
  fi

  # MaxArraySize on this cluster is 1001 and it caps the array INDEX, not the
  # task count, so a manifest longer than that cannot be addressed one task per
  # shard at all - v3's test split has 5,470 and `sbatch --array=2898` is simply
  # refused. The array is capped at ARRAY_MAX instead and each task walks a slice
  # of the manifest; foreach_shard in lib.sh derives the slice width from
  # SLURM_ARRAY_TASK_MAX, so it stays correct whatever ARRAY_MAX is set to.
  ARRAY_MAX="${ARRAY_MAX:-500}"
  N_TASKS="$N_SHARDS"
  (( N_TASKS > ARRAY_MAX )) && N_TASKS="$ARRAY_MAX"
  PER_TASK=$(( (N_SHARDS + N_TASKS - 1) / N_TASKS ))
  echo "    array    $N_TASKS tasks x $PER_TASK shards each"

  # The %throttles have to SUM to MAX_PARALLEL, because the 40-CPU cpu40h cap is
  # per USER: four arrays each throttled to MAX_PARALLEL would ask for four times
  # the quota and simply queue. They are split in proportion to the total wall
  # clock the v3 probe measured per tool (job 442996-442999): platon 72.7 h,
  # plasme 126.4 h, plasmidhunter 37.9 h, mob_recon 19.4 h.
  declare -A TOOL_THROTTLE=( [platon]=3 [plasme]=4 [plasmidhunter]=2 [mobsuite]=1 )

  # Every element of a job array counts against the QoS limit on submitted jobs
  # per user, and cpu40h rejects 116 of them with QOSMaxSubmitJobPerUserLimit.
  # TOOLS_MODE=serial runs the same per-shard scripts from one job each instead
  # (the manual's section 5.3.2 pattern); both modes skip finished shards, so
  # either can be resubmitted to finish the other's work.
  declare -A TOOL_SCRIPT=( [platon]="11_platon.sh" [mobsuite]="12_mobsuite.sh"
                           [plasme]="16_plasme.sh" [plasmidhunter]="17_plasmidhunter.sh" )
  declare -A TOOL_LABEL=( [platon]="11_platon" [mobsuite]="12_mobsuite"
                          [plasme]="16_plasme" [plasmidhunter]="17_plasmidhunter" )
  TOOL_IDS=()
  for t in $TOOLS; do
    if [[ "${TOOLS_MODE:-array}" == "serial" ]]; then
      # PLASMe keeps a 12 GB BLAST database resident per concurrent shard, so it
      # gets fewer of them and the memory follows. 15_tools_serial.sh applies the
      # same default on its own; it is repeated here because the job's --mem has
      # to be decided at submission time, before that script runs.
      PAR="$MAX_PARALLEL"
      [[ "$t" == "plasme" ]] && PAR="${PLASME_PARALLEL:-2}"
      SERIAL_CPUS=$(( PAR * CPUS_PER_TOOL ))
      PER_SHARD_MEM="${MEM_PER_TOOL%G}"
      [[ "$t" == "plasme" ]] && PER_SHARD_MEM="${PLASME_MEM_PER_SHARD:-32}"
      SERIAL_MEM="$(( PAR * PER_SHARD_MEM ))G"
      # --export rather than a prefix assignment: the value has to reach the
      # job's environment, and sbatch's default --export=ALL only copies what is
      # exported from this shell - a `VAR=x submit ...` prefix is not.
      TOOL_IDS+=("$(submit \
            "${TOOL_LABEL[$t]} (serial, $N_SHARDS shards)" "${CPU_FLAGS[@]}" \
            --export="ALL,TOOL_PARALLEL=$PAR" \
            --cpus-per-task="$SERIAL_CPUS" --mem="$SERIAL_MEM" \
            --time="${TIME_TOOLS_SERIAL:-1-00:00:00}" \
            --dependency="afterok:$SHARD_ID" \
            "$HERE/15_tools_serial.sh" "$t")")
    else
      PAR="${TOOL_THROTTLE[$t]:-1}"
      TFLAGS=("${TOOL_FLAGS[@]}")
      if [[ "$t" == "plasme" ]]; then
        TFLAGS=(--cpus-per-task="$CPUS_PER_TOOL" --mem="${PLASME_MEM_PER_SHARD:-32}G"
                --time="${TIME_PLASME:-04:00:00}")
      fi
      TOOL_IDS+=("$(submit "${TOOL_LABEL[$t]}[$N_TASKS x $PER_TASK]" "${CPU_FLAGS[@]}" \
            "${TFLAGS[@]}" --array="1-${N_TASKS}%${PAR}" \
            --dependency="afterok:$SHARD_ID" "$HERE/${TOOL_SCRIPT[$t]}")")
    fi
  done
  SMOKE_ID="$(submit "13_smoke_tools" "${CPU_FLAGS[@]}" \
                     --cpus-per-task="$CPUS_PER_TOOL" --mem="$MEM_PER_TOOL" \
                     --time=03:00:00 --dependency="afterok:$SHARD_ID" \
                     "$HERE/13_smoke_tools.sh")"
  DEP="$SMOKE_ID"
  for id in "${TOOL_IDS[@]}"; do DEP="$DEP:$id"; done
  COLLECT_ID="$(submit "14_collect_score" "${CPU_FLAGS[@]}" --cpus-per-task=4 \
                       --mem=16G --time=01:00:00 \
                       --dependency="afterok:$DEP" \
                       "$HERE/14_collect_score.sh")"
  TOOLS_LAST="$COLLECT_ID"

  # The fifth baseline. No dependency on the sharding: it trains, so it reads the
  # dataset itself. Skipped when TOOLS was narrowed to specific published tools,
  # since a narrowed TOOLS means "add this one tool", not "retrain everything".
  if [[ "$TOOLS" == "$ALL_TOOLS" || -n "${RUN_ZOU:-}" ]]; then
    ZOU_ID="$(submit "18_zou (retrain)" "${CPU_FLAGS[@]}" \
                     --cpus-per-task="$ZOU_CPUS" --mem="$ZOU_MEM" --time="$TIME_ZOU" \
                     "$HERE/18_zou.sh")"
    TOOLS_LAST="$TOOLS_LAST:$ZOU_ID"
  else
    echo "    (18_zou skipped: TOOLS was narrowed. Set RUN_ZOU=1 to retrain it too)"
  fi
fi

ESM_LAST=""
if [[ "$WHAT" == "all" || "$WHAT" == "esm" ]]; then
  EMBED_ID="$(submit "20_esm_embed" "${GPU_FLAGS[@]}" --time="$TIME_EMBED" \
                     "$HERE/20_esm_embed.sh")"
  MERGE_ID="$(submit "21_esm_merge" "${CPU_FLAGS[@]}" --cpus-per-task=4 --mem=32G \
                     --time=02:00:00 --dependency="afterok:$EMBED_ID" \
                     "$HERE/21_esm_merge.sh")"
  TRAIN_ID="$(submit "22_esm_train" "${GPU_FLAGS[@]}" --time="$TIME_TRAIN" \
                     --dependency="afterok:$MERGE_ID" "$HERE/22_esm_train.sh")"
  ESM_LAST="$TRAIN_ID"
fi

DEPS=""
for id in ${TOOLS_LAST//:/ } $ESM_LAST; do
  [[ -n "$id" && "$id" != "0" ]] && DEPS="${DEPS:+$DEPS:}$id"
done
if [[ -n "$DEPS" ]]; then
  submit "30_report" "${CPU_FLAGS[@]}" --cpus-per-task=4 --mem=16G --time=02:00:00 \
         --dependency="afterok:$DEPS" "$HERE/30_report.sh" >/dev/null
fi

echo
echo "=== submitted. Watch with:"
echo "    squeue -u \"\$USER\" -o '%.18i %.9P %.12j %.8T %.10M %.9l %R %b'"
echo "=== if a job fails:"
echo "    sacct -j <id> --format=JobID,JobName%18,State,ExitCode,Elapsed"
echo "    the arrays and the embedding job both SKIP finished work, so the fix is"
echo "    usually to resubmit the same script rather than to start over:"
echo "      sbatch ${CPU_FLAGS[*]} ${TOOL_FLAGS[*]} --array=1-500%3 server/11_platon.sh"
echo "      sbatch ${GPU_FLAGS[*]} --time=$TIME_EMBED server/20_esm_embed.sh"
echo "=== cancel everything:  scancel -u \"\$USER\""
