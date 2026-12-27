#!/bin/bash
# Shared helpers for every CU-AIM job script. Source env.sh first.

# Where this file lives, resolved once at source time. Everything here that
# needs a sibling script uses this rather than $PROJECT/$REPO: those are
# configuration and can be wrong or still a placeholder, whereas this is simply
# where the code being executed actually is.
CUAIM_LIB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# `module` is a shell function defined by /etc/profile.d, which only a login
# shell sources. Every job script therefore uses `#!/bin/bash -l` (as all the
# manual's listings do), but `bash script.sh` from an already-set-up shell does
# not pass the function on to the child, so re-create it from MODULESHOME when
# it is missing rather than failing with "module: command not found".
cuaim_init_modules() {
  declare -F module >/dev/null && return 0
  command -v module >/dev/null && return 0
  local init
  for init in "${MODULESHOME:-/usr/share/Modules}/init/bash" \
              /etc/profile.d/modules.sh /etc/profile.d/lmod.sh \
              /usr/share/lmod/lmod/init/bash; do
    [[ -r "$init" ]] && { source "$init"; declare -F module >/dev/null && return 0; }
  done
  echo "FATAL: 'module' is unavailable and no modules init script was found." >&2
  echo "       Run this script with bash -l, or set MODULESHOME." >&2
  return 1
}

# Load the shared software stack. A batch job starts in a fresh non-interactive
# shell and does NOT inherit the modules of the terminal that submitted it
# (manual 4.4.5), so every job script must call this itself.
cuaim_modules() {
  cuaim_init_modules || return 1
  module purge 2>/dev/null || true
  module load "$MODULE_CONDA" || { echo "FATAL: module load $MODULE_CONDA failed" >&2; return 1; }
  if [[ "${1:-}" == "gpu" ]]; then
    module load "$MODULE_CUDA" || echo "WARN: module load $MODULE_CUDA failed (torch wheels ship their own runtime)" >&2
  fi
  eval "$(conda shell.bash hook)" || return 1
  module list 2>&1 | sed 's/^/  module| /'
}

# Activate a conda environment by absolute prefix. Using --prefix paths keeps the
# environments in project storage instead of the small home quota.
cuaim_activate() {
  local prefix="$1"
  [[ -d "$prefix" ]] || { echo "FATAL: no conda env at $prefix - run 00_setup_envs.sh" >&2; return 1; }
  conda activate "$prefix" || return 1
  echo "  python| $(command -v python) ($(python --version 2>&1))"
}

# metadata_dir เป็นของ config ไม่ใช่ของ env.sh ที่ผ่านมาสคริปต์เขียน
# "data/metadata" ทับไว้ตรง ๆ ซึ่งแปลว่า config_v2 กับ config_v3 ชี้คนละที่ได้
# โดยที่ 06 ยังเขียนลงที่เดิม แล้ว step02 ไปอ่านอีกที่แบบเงียบ ๆ ตัวนี้อ่านค่าจริง
# จาก paths.metadata_dir ของ $DATASET_CONFIG มาตั้งให้ $META_DIR
#
# ตั้ง META_DIR มาเองได้ แต่ถ้าไม่ตรงกับ config จะ "หยุด" ไม่ใช่เตือน เพราะความ
# ไม่ตรงแบบนี้คือเคสที่พังเงียบที่สุด - ได้ชุดข้อมูลที่ผสม metadata สองเวอร์ชัน
# ต้องเรียกหลัง cuaim_activate เพราะใช้ pyyaml
resolve_meta_dir() {
  local cfg="$PROJECT/dataset pipeline1/$DATASET_CONFIG"
  [[ -r "$cfg" ]] || { echo "FATAL: อ่าน config ไม่ได้: $cfg" >&2; return 1; }
  local rel
  rel="$(python - "$cfg" <<'PYEOF'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1], encoding="utf-8")) or {}
print(cfg["paths"]["metadata_dir"])
PYEOF
)" || { echo "FATAL: อ่าน paths.metadata_dir จาก $cfg ไม่ได้" >&2; return 1; }
  local want="$PROJECT/dataset pipeline1/$rel"
  if [[ -z "${META_DIR:-}" ]]; then
    META_DIR="$want"
  elif [[ "$META_DIR" != "$want" ]]; then
    echo "FATAL: META_DIR ไม่ตรงกับ paths.metadata_dir ของ $DATASET_CONFIG" >&2
    echo "       META_DIR = $META_DIR" >&2
    echo "       config   = $want" >&2
    echo "       แก้อย่างใดอย่างหนึ่งให้ตรงกัน แล้วรันใหม่" >&2
    return 1
  fi
  export META_DIR
  echo "  meta  | $META_DIR"
  echo "  config| $DATASET_CONFIG"
}

# ชุดข้อมูลที่ build เขียนออกมาก็เป็นของ config เหมือนกัน step07 ใช้
# paths[fragments.output_dir_key] (step07_fragments.py:153) แต่ 09 เคยส่ง
# $DATASET_V2_DIR ที่ฮาร์ดโค้ดไว้ให้ audit พอ DATASET_CONFIG ขยับไป v3 การ build
# จะเขียนลง dataset_v3 ส่วน audit ไปตรวจ dataset_v2 ของเดิมแล้วรายงานว่าผ่าน
# ตัวนี้อ่านคีย์เดียวกับที่ step07 ใช้ มาตั้งให้ $DATASET_OUT_DIR
#
# ตั้ง DATASET_OUT_DIR มาเองได้ แต่ถ้าไม่ตรงกับ config จะหยุด ด้วยเหตุผลเดียวกับ
# resolve_meta_dir - audit ที่ตรวจผิดชุดคือความผิดพลาดที่อ่านจากผลลัพธ์ไม่ออก
# ต้องเรียกหลัง cuaim_activate เพราะใช้ pyyaml
resolve_dataset_dir() {
  local cfg="$PROJECT/dataset pipeline1/$DATASET_CONFIG"
  [[ -r "$cfg" ]] || { echo "FATAL: อ่าน config ไม่ได้: $cfg" >&2; return 1; }
  local rel
  rel="$(python - "$cfg" <<'PYEOF'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1], encoding="utf-8")) or {}
key = (cfg.get("fragments") or {}).get("output_dir_key", "dataset_dir")
print(cfg["paths"][key])
PYEOF
)" || { echo "FATAL: อ่าน paths[fragments.output_dir_key] จาก $cfg ไม่ได้" >&2; return 1; }
  local want="$PROJECT/dataset pipeline1/$rel"
  if [[ -z "${DATASET_OUT_DIR:-}" ]]; then
    DATASET_OUT_DIR="$want"
  elif [[ "$DATASET_OUT_DIR" != "$want" ]]; then
    echo "FATAL: DATASET_OUT_DIR ไม่ตรงกับ fragments.output_dir_key ของ $DATASET_CONFIG" >&2
    echo "       DATASET_OUT_DIR = $DATASET_OUT_DIR" >&2
    echo "       config          = $want" >&2
    echo "       แก้อย่างใดอย่างหนึ่งให้ตรงกัน แล้วรันใหม่" >&2
    return 1
  fi
  export DATASET_OUT_DIR
  echo "  data  | $DATASET_OUT_DIR"
}

# ตรวจว่า SHARD_DIR / TOOL_OUT / dataset ของ shell ตรงกับ $TOOLS_CONFIG
# เหตุผลเดียวกับ resolve_meta_dir: ชื่อ shard กับไฟล์ใน out/ ไม่ได้บอกว่ามาจากชุดไหน
# ถ้าสองฝั่งไม่ตรงกัน เครื่องมือจะเห็น shard ของชุดเก่าแล้วข้ามทุกตัวโดยไม่มี error
# ต้องเรียกหลัง cuaim_activate เพราะใช้ pyyaml
resolve_tools_dirs() {
  local cfg="${TOOLS_CONFIG:?ตั้ง TOOLS_CONFIG ก่อน (server/env.sh ตั้งให้แล้ว)}"
  [[ -r "$cfg" ]] || { echo "FATAL: อ่าน config ไม่ได้: $cfg" >&2; return 1; }
  local vals
  vals="$(python - "$cfg" <<'PYEOF'
import sys, pathlib, yaml
p = pathlib.Path(sys.argv[1]).resolve()
cfg = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
for key in ("shard_dir", "out_dir", "dataset_dir", "results_dir"):
    print((p.parent / cfg[key]).resolve())
PYEOF
)" || { echo "FATAL: อ่าน path keys จาก $cfg ไม่ได้" >&2; return 1; }
  local want_shard want_out want_data want_res
  { read -r want_shard; read -r want_out; read -r want_data; read -r want_res; } <<< "$vals"

  if [[ "$SHARD_DIR" != "$want_shard" || "$TOOL_OUT" != "$want_out" \
        || "$DATASET_DIR" != "$want_data" ]]; then
    echo "FATAL: shell กับ $(basename "$cfg") ชี้คนละชุดข้อมูล" >&2
    echo "       SHARD_DIR   = $SHARD_DIR" >&2
    echo "       config      = $want_shard" >&2
    echo "       TOOL_OUT    = $TOOL_OUT" >&2
    echo "       config      = $want_out" >&2
    echo "       DATASET_DIR = $DATASET_DIR" >&2
    echo "       config      = $want_data" >&2
    echo "       แก้ฝั่งใดฝั่งหนึ่งให้ตรงกัน แล้วรันใหม่" >&2
    return 1
  fi
  echo "  tools | $(basename "$cfg")"
  echo "  data  | $DATASET_DIR"
  echo "  shard | $SHARD_DIR"
  echo "  out   | $TOOL_OUT"
  echo "  res   | $want_res"
}

# Run one of the external tools under whichever runtime env.sh selects, so that
# falling back from bioconda to a Singularity image is a one-variable change.
#   run_tool platon <args...>   |   run_tool mob_recon <args...>
run_tool() {
  local tool="$1"; shift
  if [[ "$TOOL_RUNTIME" == "singularity" ]]; then
    local sif
    case "$tool" in
      platon)    sif="$SIF_PLATON" ;;
      mob_recon) sif="$SIF_MOB" ;;
      plasme|plasmidhunter)
        echo "FATAL: no Singularity image is defined for '$tool'. Neither upstream" >&2
        echo "       publishes one, so these two run under conda only - set" >&2
        echo "       TOOL_RUNTIME=conda for them." >&2
        return 2 ;;
      *) echo "FATAL: run_tool does not know '$tool'" >&2; return 2 ;;
    esac
    [[ -f "$sif" ]] || { echo "FATAL: missing image $sif" >&2; return 1; }
    singularity exec --bind "$PROJECT:$PROJECT:rw" "$sif" "$tool" "$@"
  elif [[ "$tool" == "plasme" ]]; then
    # PLASMe is a git checkout, not an installed command: PLASMe.py imports
    # bio_script / trans_model / trans_data as siblings, which Python resolves
    # from the SCRIPT's directory, so invoking it by absolute path works from
    # any working directory - but invoking a copy of it would not.
    [[ -f "$PLASME_DIR/PLASMe.py" ]] || {
      echo "FATAL: no PLASMe.py at $PLASME_DIR - run 00_setup_envs.sh" >&2; return 1; }
    # The env's own lib goes first, and this one is not optional. PLASMe.py
    # imports trans_model -> torch (a pip manylinux wheel, deliberately linked
    # against the SYSTEM libstdc++) at line 4, and pandas (a conda-forge build
    # needing CXXABI_1.3.9) at line 8. Once torch has pulled
    # /lib64/libstdc++.so.6 into the process, the loader has a library with that
    # SONAME already mapped and reuses it for pandas rather than following
    # pandas' RPATH into the env - and RHEL 7's copy stops at CXXABI_1.3.7, so
    # pandas fails to import and PLASMe dies before it opens the FASTA. Each
    # import works perfectly well on its own, which is what made this look like
    # a node or an environment problem for far longer than it should have.
    #
    # Putting $ENV_PLASME/lib first means the first libstdc++ loaded is the
    # env's 1.3.17, which satisfies torch and pandas both. Scoped to this one
    # command on purpose: exporting it from cuaim_activate would also hand conda
    # libcurl/libssl to srun and the other system binaries the job runs.
    LD_LIBRARY_PATH="$ENV_PLASME/lib:${LD_LIBRARY_PATH:-}" \
      python "$PLASME_DIR/PLASMe.py" "$@"
  else
    command -v "$tool" >/dev/null || { echo "FATAL: $tool not on PATH" >&2; return 1; }
    "$tool" "$@"
  fi
}

# run_tool, with wall clock, CPU seconds and peak RSS recorded to a JSON file.
# Used by every per-shard tool runner so the report can compare what the five
# baselines cost on the same input, which sacct cannot do: it accounts per JOB,
# and the serial runner puts all 116 shards of a tool in one job.
#
#   timed_tool <runtime.json> <tool> <shard> <contigs> <bp> -- <args...>
timed_tool() {
  local json="$1" tool="$2" shard="$3" contigs="$4" bp="$5"; shift 5
  [[ "${1:-}" == "--" ]] && shift
  local wrapper="$CUAIM_LIB_DIR/_timed_run.py"
  if [[ ! -f "$wrapper" ]]; then
    echo "WARN: $wrapper missing; running untimed" >&2
    run_tool "$tool" "$@"
    return
  fi
  # run_tool is a shell FUNCTION (it picks conda vs Singularity vs a path
  # invocation), and the wrapper execs a program, so the function is re-entered
  # through a child bash rather than passed as a command. `bash -l` is not used:
  # the environment is already set up by the caller and a login shell would
  # reset PATH out from under the activated conda env.
  python "$wrapper" --json "$json" --tool "$tool" --shard "$shard" \
      --threads "${CPUS_PER_TOOL:-0}" --contigs "${contigs:-0}" --bp "${bp:-0}" \
      -- bash -c '
        set -euo pipefail
        source "$1/env.sh"
        source "$1/lib.sh"
        shift
        run_tool "$@"
      ' _ "$CUAIM_LIB_DIR" "$tool" "$@"
}

# One field of one shard's manifest row, by column NAME: the manifest's column
# order is not a contract, and the timing record needs n_fragments and bp.
shard_field() {
  local manifest="$1" shard="$2" column="$3"
  awk -F',' -v s="$shard" -v c="$column" '
    NR==1 { for (i = 1; i <= NF; i++) if ($i == c) col = i; next }
    $1 == s && col { print $col; exit }' "$manifest"
}

# One array task maps to one line of the shard manifest. Line 1 is the header, so
# array index i reads line i+1 and the array is submitted as 1-N.
shard_for_task() {
  local manifest="$1" idx="$2"
  [[ -f "$manifest" ]] || { echo "FATAL: no manifest $manifest - run 10_shard.sh" >&2; return 1; }
  awk -F',' -v n="$((idx + 1))" 'NR==n {print $1}' "$manifest"
}

# Run `body <manifest-line> <shard>` over the slice of the manifest that belongs
# to this array task. Call it as the LAST command of a job script, never inside
# an `if` or a `||` list - see the failure note below.
#
# Why a slice and not one shard per task: this cluster's MaxArraySize is 1001 and
# that caps the array INDEX, not the task count, so `sbatch --array=2898` is
# refused outright with "Invalid job array specification". v1's test split had
# 116 shards and fitted; v3's has 5,470 and cannot be addressed one-per-task at
# all. MaxJobCount is 10,000 besides, and four tools x 5,470 is 21,880 records.
#
# Why not fewer, bigger shards instead: job 443009 concatenated three assemblies
# into one FASTA and compared every tool's per-contig output against the same
# assemblies run separately. mob_recon, PLASMe and PlasmidHunter were identical;
# Platon was not - Coverage moved on 80/80 contigs, "# ORFs" on 35/80 and RDS on
# 7/80, because Prodigal trains its gene model on whatever is in the file. So the
# tool still gets exactly one assembly per invocation; only the Slurm packaging
# changed.
#
# How many shards a task takes:
#   SHARDS_PER_TASK=<n>   explicit, wins over everything
#   otherwise             ceil(shards / SLURM_ARRAY_TASK_MAX), so the array
#                         covers the whole manifest whatever size it was
#                         submitted at
#   otherwise             1 (not an array job)
# SHARD_RANGE="first-last" or "n" replaces the computed slice outright, which is
# how a single shard anywhere in the manifest gets re-run by hand despite the
# index cap.
#
# A failing shard aborts the whole task. That is deliberate: bash drops errexit
# for the entire duration of a call made from `if` or `||` - nested functions and
# subshells included - so "log it and carry on" would also silence every
# unchecked mv, cp and mkdir inside the body. Retrying is cheap instead, because
# each script skips shards that already have output; if one shard is broken for
# good, step over it with SHARD_RANGE.
foreach_shard() {
  local manifest="$1" body="$2"
  local task="${SLURM_ARRAY_TASK_ID:-1}"
  local total per first last idx shard

  [[ -f "$manifest" ]] || { echo "FATAL: no manifest $manifest - run 10_shard.sh" >&2; return 1; }
  total=$(( $(wc -l < "$manifest") - 1 ))
  (( total > 0 )) || { echo "FATAL: $manifest lists no shards" >&2; return 1; }

  if [[ -n "${SHARDS_PER_TASK:-}" ]]; then
    per="$SHARDS_PER_TASK"
  elif [[ -n "${SLURM_ARRAY_TASK_MAX:-}" ]] && (( SLURM_ARRAY_TASK_MAX > 0 )); then
    per=$(( (total + SLURM_ARRAY_TASK_MAX - 1) / SLURM_ARRAY_TASK_MAX ))
    echo "  SHARDS_PER_TASK unset; derived $per from $total shards / array max $SLURM_ARRAY_TASK_MAX"
  else
    per=1
    echo "  SHARDS_PER_TASK unset and no SLURM_ARRAY_TASK_MAX: one shard this task"
  fi
  (( per > 0 )) || { echo "FATAL: SHARDS_PER_TASK must be positive, got '$per'" >&2; return 1; }

  if [[ -n "${SHARD_RANGE:-}" ]]; then
    first="${SHARD_RANGE%%-*}"; last="${SHARD_RANGE##*-}"
    echo "  SHARD_RANGE=$SHARD_RANGE replaces the slice this task would have taken"
  else
    first=$(( (task - 1) * per + 1 )); last=$(( first + per - 1 ))
  fi
  (( last > total )) && last=$total
  if (( first > total )); then
    echo "task $task starts at manifest line $first, past the $total shards on file: nothing to do"
    return 0
  fi

  echo "task $task covers shards $first..$last of $total"
  for (( idx = first; idx <= last; idx++ )); do
    shard="$(shard_for_task "$manifest" "$idx")"
    [[ -n "$shard" ]] || {
      echo "FATAL: no shard on manifest line $((idx + 1)) of $manifest" >&2; return 1; }
    "$body" "$idx" "$shard"
  done
}

# Fail loudly and early rather than producing a half-written result directory.
require_dirs() {
  local d
  for d in "$@"; do
    [[ -d "$d" ]] || { echo "FATAL: missing directory: $d" >&2; return 1; }
  done
}

banner() { echo; echo "=== $* ==="; echo "    host=$(hostname) job=${SLURM_JOB_ID:-none} task=${SLURM_ARRAY_TASK_ID:-none} at $(date -Is)"; }
