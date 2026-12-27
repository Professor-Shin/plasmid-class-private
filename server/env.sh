#!/bin/bash
# Every CU-AIM-specific knob lives here. All other scripts `source` this file and
# nothing else, so moving to a different account, project directory or QoS is a
# one-file edit.
#
# Fill the <...> placeholders from `bash server/probe_server.sh` output BEFORE
# submitting anything. Values are documented in survival-manual-cuaim.pdf:
#   QoS table    section 3.2.2
#   partitions   section 3.3
#   modules      section 4.4
#   storage      section 3.1  (/data/home has a small quota - do not use it)
#
# PER-MACHINE VALUES GO IN server/env.local.sh, NOT HERE. That file is
# gitignored, so `git pull` never conflicts with the values this machine needs:
#
#   cp server/env.local.sh.example server/env.local.sh   # then edit it
#
# Everything below is a default of the form : "${VAR:=...}", which means "use
# this only if VAR has no value yet" - so env.local.sh (and any VAR=... on the
# command line) wins. The same rule has one sharp edge: a variable already
# exported in your shell keeps its OLD value when you re-source this file after
# editing it. Open a fresh shell, or `unset` the variable first.
HERE_ENV="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[[ -r "$HERE_ENV/env.local.sh" ]] && source "$HERE_ENV/env.local.sh"

# ---------------------------------------------------------------- identity ----
# Assigned project directory. The whole repository lives here, keeping the same
# layout as the laptop (including the space in "dataset pipeline1") so that no
# existing config.yaml needs editing.
: "${PROJECT:=/data/project/<group>/<firstname>_<initial>_plasmid}"

# Slurm account from `check_group`. Left empty, --account is simply not passed.
: "${CUAIM_ACCOUNT:=}"

# ------------------------------------------------------------------- Slurm ----
# CPU work: Platon and MOB-suite. cpu40h is 40 CPUs / 1 TB / 4 days, confirmed
# against check_qos on the live cluster (unlike the GPU wall clock below).
: "${QOS_CPU:=cpu40h}"
: "${PART_CPU:=cpu}"
# Follows the allocation when Slurm made one, so the tool's thread count can
# never disagree with --cpus-per-task. The standalone default dropped from 8 to
# 4 on 2026-12-27: the v3 timing probes (job 442996-442999, runtime.json) measured
# cpu_seconds/wall_seconds of 1.69-4.70 across all four tools, so no tool was
# using more than five of the eight CPUs it reserved, and the fourth to eighth
# were idle for the whole run.
: "${CPUS_PER_TOOL:=${SLURM_CPUS_PER_TASK:-4}}"
# 10 x 4 = 40 CPUs, the cpu40h ceiling (sacctmgr: MaxTRESPU cpu=40). The manual
# (5.1.2) warns that limits may apply to the COMBINED activity of a user or QoS,
# so the throttle has to hold across every array running at once, not per job:
# four tools submitted together need their %throttles to SUM to this.
: "${MAX_PARALLEL:=10}"
: "${MEM_PER_TOOL:=16G}"
: "${TIME_PER_TOOL:=02:00:00}"

# GPU work: ESM-2. gpu40g gives 16 CPUs / 1x7g.40gb / 64 GB, and 7g.40gb is a
# whole A100-40GB, so there is no MIG memory ceiling to design around.
#
# WALL CLOCK: the manual's Table 3.1 says 8 days for gpu40g; `check_qos` on the
# live cluster says MaxWall = 08:00:00 - eight HOURS. The manual tells you to
# treat check_qos as authoritative, so both GPU stages are sized for 8 h. Both
# are resumable (20_esm_embed skips cached shards, and a merge skips finished
# splits), so hitting the wall costs a resubmit, not a restart.
#
# If embedding needs more than one wall clock window, gpu10gh is the long option:
# 4 days, 16 CPUs, 64 GB, but a 2g.10gb MIG slice instead of the whole A100 -
# slower per shard, yet it can run the whole split in one job.
: "${QOS_GPU:=gpu40g}"
: "${PART_GPU:=gpu}"
: "${GRES_GPU:=gpu:7g.40gb:1}"
: "${GPU_CPUS:=16}"
: "${GPU_MEM:=60G}"
: "${TIME_EMBED:=08:00:00}"
: "${TIME_TRAIN:=08:00:00}"

# ----------------------------------------------------------------- modules ----
: "${MODULE_CONDA:=Anaconda3}"
# CUDA/11.8.0 is only the manual's example (4.4.1). Pick the module closest to
# the driver that probe_server.sh section 7 reports - on CU-AIM the driver is
# 12.4, so a CUDA/12.x module matches the cu124 torch wheel 00_setup_envs.sh
# selects. The torch wheels ship their own CUDA runtime, so a mismatch here only
# matters for anything compiled against the module (cuaim_modules just warns).
: "${MODULE_CUDA:=CUDA/11.8.0}"

# ------------------------------------------------- environments and databases -
: "${ENV_ML:=$PROJECT/envs/plasmid-ml}"
: "${ENV_PLATON:=$PROJECT/envs/platon}"
: "${ENV_MOB:=$PROJECT/envs/mobsuite}"
: "${ENV_PLASME:=$PROJECT/envs/plasme}"
: "${ENV_PH:=$PROJECT/envs/plasmidhunter}"
: "${PLATON_DB:=$PROJECT/db/platon}"
: "${MOB_DB:=$PROJECT/db/mobsuite}"
# PLASMe ships as a git checkout, not a package: PLASMe.py imports bio_script,
# trans_model and trans_data as sibling modules, so it has to be invoked by path
# inside its own clone rather than installed into an environment.
: "${PLASME_DIR:=$PROJECT/tools/PLASMe}"
: "${PLASME_DB:=$PROJECT/db/plasme}"
# PlasmidHunter downloads its DIAMOND database into its own site-packages on
# first use. Compute nodes may have no internet, so 00_setup_envs.sh fetches it
# on the login node and puts it exactly where the tool looks for it.
: "${PH_DB:=$ENV_PH/lib/python3.10/site-packages/PlasmidHunter/database}"

# "conda" (default) or "singularity". The manual (chapter 6) says to reach for a
# container only when conda cannot provide compatible dependencies; run_tool() in
# lib.sh switches on this single variable.
: "${TOOL_RUNTIME:=conda}"
: "${SIF_PLATON:=$PROJECT/containers/platon.sif}"
: "${SIF_MOB:=$PROJECT/containers/mobsuite.sif}"

# Platon's database is versioned separately from the tool and an older Platon
# cannot read a newer database. Override if the project README names a newer one.
: "${PLATON_DB_URL:=https://zenodo.org/record/4066768/files/db.tar.gz}"
: "${MOB_DB_URL:=https://zenodo.org/records/10304948/files/data.tar.gz}"
# PLASMe: the 12.4 GB archive and the md5 PLASMe_db.py itself checks against, so
# a truncated download is caught before 116 shards are run against half a index.
: "${PLASME_REPO_URL:=https://github.com/HubertTang/PLASMe.git}"
: "${PLASME_REPO_REF:=main}"
: "${PLASME_DB_URL:=https://zenodo.org/records/8046934/files/DB.zip?download=1}"
: "${PLASME_DB_MD5:=b32263ad4fb20c04044700170b1609ef}"
: "${PH_DB_URL:=https://zenodo.org/records/10431696/files/database.dmnd.gz?download=1}"

# --------------------------------------------------- keep /data/home empty ----
# THE trap of this whole setup: `conda create` defaults to ~/.conda/envs and pip,
# HuggingFace and Singularity all cache under $HOME. Three conda environments
# (~8 GB) plus two tool databases (~7 GB) blow the home quota instantly.
export CONDA_ENVS_DIRS="$PROJECT/envs"
export CONDA_PKGS_DIRS="$PROJECT/.conda-pkgs"
export PIP_CACHE_DIR="$PROJECT/.pip-cache"
export HF_HOME="$PROJECT/.hf"
export TMPDIR="$PROJECT/tmp"
export SINGULARITY_CACHEDIR="$PROJECT/.singularity-cache"
export SINGULARITY_TMPDIR="$PROJECT/.singularity-tmp"

# Stop a stray ~/.local (user site-packages, e.g. a pip --user install) from
# shadowing the conda env's own packages - a classic "it works in my shell but
# not in the job" trap, and another thing that would otherwise land in the small
# home quota.
export PYTHONNOUSERSITE=1

# -------------------------------------------------------------- work layout ---
export REPO="$PROJECT"

# ทั้งสี่ตัวนี้ชี้ v3 ตั้งแต่ 2026-12-25 (ก่อนหน้านั้นชี้ v1 ทั้งหมด) ตั้งทับได้ทุกตัว
# ถ้าจะรันของเก่า เช่น DATASET_DIR="$DATASET_V1_DIR" sbatch server/18_zou.sh
#
# ชื่อ shard กับไฟล์ใน out/ ไม่ได้บอกว่ามาจากชุดข้อมูลไหน ถ้า SHARD_DIR ยังชี้ shards/
# ของ v1 อยู่ 11/12/16/17 จะเห็นผลเก่าแล้วข้ามทุก shard แล้วรายงานว่าเสร็จ
: "${DATASET_DIR:=$PROJECT/dataset pipeline1/data/dataset_v3}"
: "${SHARD_DIR:=$PROJECT/tools-baseline/shards_v3}"
: "${TOOL_OUT:=$PROJECT/tools-baseline/out_v3}"
export DATASET_DIR SHARD_DIR TOOL_OUT
export DATASET_V1_DIR="$PROJECT/dataset pipeline1/data/dataset_mixed"

# config ของสอง baseline — ส่งให้สคริปต์ python ด้วย --config ทุกครั้ง ไม่มีตัวไหนเดา
# เอาเองได้ เพราะ default ในโค้ดคือ config.yaml ซึ่งยังเป็น v1 และเขียนทับ results_mixed/
: "${TOOLS_CONFIG:=$PROJECT/tools-baseline/config_v3.yaml}"
: "${BASELINE_CONFIG:=$PROJECT/baseline/config_v3.yaml}"
export TOOLS_CONFIG BASELINE_CONFIG

export SERVER_LOGS="$PROJECT/server/logs"

# Where the retrained Zou et al. baseline writes. It is the fifth tool in the
# comparison but the only one that is trained here, so it runs from baseline/
# rather than tools-baseline/ and needs no database.
: "${TIME_ZOU:=08:00:00}"
: "${ZOU_CPUS:=16}"
: "${ZOU_MEM:=64G}"

export PROJECT CUAIM_ACCOUNT QOS_CPU PART_CPU CPUS_PER_TOOL MAX_PARALLEL \
       MEM_PER_TOOL TIME_PER_TOOL QOS_GPU PART_GPU GRES_GPU GPU_CPUS GPU_MEM \
       TIME_EMBED TIME_TRAIN MODULE_CONDA MODULE_CUDA ENV_ML ENV_PLATON ENV_MOB \
       ENV_PLASME ENV_PH PLASME_DIR PLASME_DB PH_DB \
       PLATON_DB MOB_DB TOOL_RUNTIME SIF_PLATON SIF_MOB PLATON_DB_URL MOB_DB_URL \
       PLASME_REPO_URL PLASME_REPO_REF PLASME_DB_URL PLASME_DB_MD5 PH_DB_URL \
       TIME_ZOU ZOU_CPUS ZOU_MEM

# ============================================================ dataset v2 ======
# ตัวแปรของ pipeline 03-09 (สร้างชุดข้อมูลใหม่บนเซิร์ฟเวอร์) ดู README-v2.md
#
# หลักการ: ทุก stage อ่านจาก snapshot ที่แช่แข็งไว้ ไม่แตะเน็ตซ้ำ ดังนั้นรัน 04-09
# ซ้ำเมื่อไหร่ก็ได้ชุดข้อมูลเดิม และ snapshot id เข้าไปอยู่ใน run manifest
: "${SOURCE_SNAPSHOT:=2026-12-06}"
export SNAPSHOT_DIR="$PROJECT/data/sources/$SOURCE_SNAPSHOT"
# assembly report ~66k ไฟล์ ~1 GB - แยกจาก data/fasta เพราะคนละวงจรชีวิต
: "${REPORTS_CACHE:=$PROJECT/dataset pipeline1/data/reports_cache}"
# config ของ pipeline ที่ 03/07/08/09 เรียก (v2 = cap + keep_assembly_together)
: "${DATASET_CONFIG:=config_v2.yaml}"
# metadata_dir ไม่ได้ตั้งตายตัวที่นี่โดยตั้งใจ resolve_meta_dir (lib.sh) อ่านจาก
# paths.metadata_dir ของ $DATASET_CONFIG ให้ ตั้งทับได้ แต่ถ้าไม่ตรงกับ config
# สคริปต์จะหยุด - v2 กับ v3 ชี้คนละโฟลเดอร์ การเดาเอาเองคือที่มาของการผสมเวอร์ชัน
: "${META_DIR:=}"
# พูลที่ทุกเวอร์ชันใช้ร่วมกัน ไม่ใช่ output ของเวอร์ชันไหน: assemblies_filtered_all.csv
# (step01) กับ replicon_inventory.csv (05_ingest) มาจาก snapshot ของ RefSeq ตรง ๆ
# v3 จึงอ่านพูลจากที่นี่ แต่เขียน assemblies.csv ลง $META_DIR ของตัวเอง
: "${POOL_DIR:=$PROJECT/dataset pipeline1/data/metadata}"

# --- การเลือก assembly (06_select.sh) ---
# เริ่มที่ 1000 ตามบันไดใน PLAN-scaling-ladder.md: องค์ประกอบนิ่งตั้งแต่ N~1000
# แล้วค่อยกระโดดไป 3000-4000 รอบเดียว ไม่ต้องแวะ 2000
: "${TARGET_ASSEMBLIES:=1000}"
: "${MAX_PER_SPECIES:=2}"
: "${SELECT_SEED:=42}"
: "${DL_WORKERS:=8}"

# --- core-gene label QC (08_label_qc.sh) ---
# กฎของ geNomad: replicon ที่มี single-copy core gene >= CORE_GENE_MIN คือ
# โครโมโซม ไม่ว่าขนาดเท่าไหร่ - แทนกฎขนาดของ PlasmidHunter ที่วัดแล้วว่าทำให้
# imbalance แย่ลงและตัดโครโมโซม endosymbiont จริงทิ้ง
: "${GTDB_MARKERS:=$PROJECT/db/gtdb_markers}"
: "${CORE_GENE_MIN:=2}"
# separate | plasmid | chromosome | exclude - รายงานทั้งสามแบบคือข้อเสนอในแผน
: "${CHROMID_POLICY:=separate}"
: "${N_SHARDS:=8}"
# จำนวน shard ที่ array task หนึ่งตัวรันขนานกันเอง 1 = พฤติกรรมเดิม (task ละ shard)
# partition cpu จำกัด 3 job ที่รันพร้อมกัน (QoS limit_job_cpu) การขนานที่เกิน 3
# จึงต้องเกิดข้างในจ็อบ ไม่ใช่จากขนาด array
: "${SHARDS_PER_TASK:=1}"
# คอร์ที่ hmmsearch ได้ต่อหนึ่ง shard วัดแล้วมันใช้ได้ไม่เกิน ~1.1 คอร์
# เพิ่มค่านี้คือจ่ายเปล่า ขนานด้วย SHARDS_PER_TASK แทน
: "${HMM_CPUS:=1}"

# --- fragment / audit (09_cluster_build.sh) ---
: "${FRAG_CAP:=8}"                       # ต้องตรงกับ fragments.max_per_replicon
: "${MIN_TEST_PLASMID_REPLICONS:=300}"   # gate นี้เริ่มผ่านที่ N ~3,500-4,000

# ชุด v2 เขียนแยกโฟลเดอร์ (config_v2.yaml: output_dir_key = dataset_v2_dir)
# DATASET_DIR ด้านบนชี้ v3 แล้วตั้งแต่ 2026-12-25 ของ v1 อยู่ที่ DATASET_V1_DIR
: "${DATASET_V2_DIR:=$PROJECT/dataset pipeline1/data/dataset_v2}"
# ชุดที่ build ปัจจุบันเขียนออกมา ว่างโดยตั้งใจ: resolve_dataset_dir อ่าน
# paths[fragments.output_dir_key] ของ $DATASET_CONFIG มาตั้งให้ ตั้งทับได้
# แต่ถ้าไม่ตรงกับ config จะหยุด
: "${DATASET_OUT_DIR:=}"

export SOURCE_SNAPSHOT REPORTS_CACHE DATASET_CONFIG META_DIR POOL_DIR TARGET_ASSEMBLIES \
       MAX_PER_SPECIES SELECT_SEED DL_WORKERS GTDB_MARKERS CORE_GENE_MIN \
       CHROMID_POLICY N_SHARDS SHARDS_PER_TASK HMM_CPUS FRAG_CAP MIN_TEST_PLASMID_REPLICONS DATASET_V2_DIR \
       DATASET_OUT_DIR
