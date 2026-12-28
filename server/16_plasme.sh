#!/bin/bash -l
#SBATCH --job-name=plasme
#SBATCH --output=server/logs/plasme-%A_%a.out
#SBATCH --error=server/logs/plasme-%A_%a.err
#SBATCH --partition=cpu
#SBATCH --qos=cpu40h
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-500%4
#
# One array task per SLICE of the shard manifest, the same structure as
# 11_platon.sh: MaxArraySize caps the array index at 1001 and v3's test split
# has 5,470 shards, so a task walks a slice and calls the tool once per shard
# (foreach_shard in lib.sh carries the full reasoning). At 4 CPUs a task, the
# four tool arrays split the 40-CPU cpu40h ceiling as platon 3, plasme 4,
# plasmidhunter 2, mob_recon 1.
#
# PLASMe runs on CPU here. Its second stage is a Transformer and would be faster
# on a GPU, but its first stage is BLASTn against a 12 GB plasmid database and
# its third is DIAMOND, both CPU-bound, and the GPU QoS caps the wall clock at
# 8 hours against cpu40h's 4 days. Running it beside Platon and mob_recon on the
# same partition also makes the measured time and memory directly comparable.
#
# WHY THE TEMPORARY DIRECTORY IS KEPT: PLASMe's visible output is a FASTA of the
# contigs it called plasmid plus a `_report.csv` listing only those contigs -
# neither carries a denominator or a rejected contig. The file with one row per
# ALIGNED contig, and with the BLASTn identity/coverage and the Transformer
# probability on it, is <temp>/PLASMe_candidate.csv. All three published preset
# modes are threshold triples over those three numbers, so keeping that one file
# turns a single run into all three modes plus a continuous score, exactly as
# --characterize does for Platon.
#
# Resumable: a shard whose output directory carries a .done sentinel is skipped.
# The sentinel, not the presence of the CSV, is the test - PLASMe calls exit(0)
# on several of its own error paths, so "the file exists" is not proof it ran.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

MANIFEST="$SHARD_DIR/manifest.csv"

# Hoisted above the loop. PLASMe is the extreme case for this: the v3 probe
# measured 238 CPU-seconds of fixed cost per invocation against 133 per Mbp, so
# on a median 0.20 Mbp shard nine tenths of the run is startup, and anything
# that can be paid once per task instead of once per shard should be.
cuaim_modules
cuaim_activate "$ENV_PLASME"
require_dirs "$PLASME_DB"
if [[ ! -f "$PLASME_DB/plsdb_Mar30.dmnd" ]]; then
  echo "FATAL: $PLASME_DB holds no plsdb_Mar30.dmnd, so the database was never" >&2
  echo "       built. Re-run 00_setup_envs.sh; do NOT let a compute node build it" >&2
  echo "       (every task would otherwise try to build the same 12 GB index)." >&2
  exit 1
fi
mkdir -p "$TOOL_OUT/plasme"

run_shard() {
  local LINE="$1" SHARD="$2"
  local OUT="$TOOL_OUT/plasme/$SHARD"
  local FASTA="$SHARD_DIR/$SHARD.fasta"

  banner "plasme | shard $SHARD (manifest line $LINE)"

  if [[ -f "$OUT/.done" ]]; then
    echo "SKIP: $OUT/.done exists ($(wc -l < "$OUT/PLASMe_candidate.csv" 2>/dev/null || echo 0) candidate rows)"
    return 0
  fi
  if [[ ! -s "$FASTA" ]]; then
    echo "FATAL: missing or empty shard FASTA $FASTA - run 10_shard.sh" >&2
    return 1
  fi

  local N_CONTIGS N_BP STAGE CAND RC ROWS CALLED
  N_CONTIGS="$(shard_field "$MANIFEST" "$SHARD" n_fragments)"
  N_BP="$(shard_field "$MANIFEST" "$SHARD" bp)"
  echo "  input    $FASTA ($N_CONTIGS contigs, $N_BP bp, $(du -h "$FASTA" | cut -f1))"
  echo "  database $PLASME_DB"
  echo "  threads  $CPUS_PER_TOOL"
  echo "  device   CPU (torch sees no GPU on the $PART_CPU partition, by design)"

  # Staged, then moved on success. PLASMe refuses to start when its output file
  # already exists ("Please rename the output file"), so the stage must be gone
  # before it runs, not merely empty. The stage name carries the manifest line as
  # well as the job id, because one job now runs several shards in turn.
  STAGE="$TOOL_OUT/plasme/.stage-$SHARD-${SLURM_JOB_ID:-$$}-$LINE"
  rm -rf "$STAGE"
  mkdir -p "$STAGE/temp"

  # PLASMe writes its own temp files relative to --temp and nothing relative to the
  # working directory, but it does resolve its DEFAULT database against the cwd, so
  # the run happens inside the stage to keep any stray file out of the repo.
  RC=0
  ( cd "$STAGE" && timed_tool "$STAGE/runtime.json" plasme "$SHARD" "$N_CONTIGS" "$N_BP" -- \
      "$FASTA" "$STAGE/plasmid.fna" \
      --database "$PLASME_DB" \
      --thread "$CPUS_PER_TOOL" \
      --temp "$STAGE/temp" ) || RC=$?

  CAND="$STAGE/temp/PLASMe_candidate.csv"

  # A shard where BLASTn aligns nothing is a correct answer, not a failed run,
  # and PLASMe cannot express it: with no alignments it writes an empty align.fna
  # and then asks split_fasta to divide its length by the thread count, which
  # gives range(0, 0, 0) and a ValueError. Upstream bug (bio_script.py:68),
  # deterministic, so a resubmit reproduces it exactly.
  #
  # The answer it was trying to give - "none of these contigs resembles a known
  # plasmid" - is a shard where every fragment is unclassified, which is already
  # one of the three policies the scorer reports. So the shard is recorded with
  # an empty candidate table rather than thrown away; dropping it would quietly
  # bias the denominator towards shards that happen to look like PLSDB.
  #
  # This matters far more on v3 than it did on v1: the median shard is 0.20 Mbp
  # against v1's 3.12, so many more shards can miss PLSDB entirely.
  #
  # Recognised narrowly: PLASMe must have got far enough to produce both
  # intermediates, and both must be empty. Anything else is still a failure.
  if [[ $RC -ne 0 && -f "$STAGE/temp/blastn.csv" && ! -s "$STAGE/temp/blastn.csv" \
        && -f "$STAGE/temp/align.fna" && ! -s "$STAGE/temp/align.fna" ]]; then
    echo "  NOTE: BLASTn aligned 0 of $N_CONTIGS contigs to PLSDB. That crashes"
    echo "        PLASMe in split_fasta (upstream bug), but the result is well"
    echo "        defined: nothing reported, every fragment unclassified."
    printf 'order,query,identity,coverage,PLASMe,overlap\n' > "$CAND"
    RC=0
  fi

  # Second way to reach the same answer, one stage later. BLASTn hits something,
  # so align.fna is written and Prodigal runs - but Prodigal finds no gene at all
  # on the contigs it was given, leaving align.fna.aa empty. DIAMOND then refuses
  # the empty query ("First line seems to be blank"), no .diamond file appears,
  # and PLASMe dies in trans_data.contig2sentance with FileNotFoundError.
  #
  # Seen on shard GCF_037897505.1 (job 443356): one 1,969 bp contig aligned, and
  # its Prodigal gff carries a header and not one CDS row - the same ORF-free
  # short fragment that limits our own protein representation.
  #
  # We record an empty candidate table rather than reconstructing the row
  # ourselves: PLASMe would have written that contig with PLASMe=-1, a
  # BLASTn-only verdict, but deriving identity, coverage, order and the overlap
  # regions the way it does means reimplementing its rule, and a baseline we
  # partly wrote is not the baseline we claim to compare against. The cost is
  # one contig's BLASTn verdict; the alternative risks a whole column.
  if [[ $RC -ne 0 && -s "$STAGE/temp/align.fna" \
        && -f "$STAGE/temp/align.fna.aa" && ! -s "$STAGE/temp/align.fna.aa" ]]; then
    echo "  NOTE: Prodigal predicted no protein on the contigs BLASTn aligned, so"
    echo "        PLASMe has nothing to feed its Transformer and crashes in"
    echo "        contig2sentance (upstream bug). Recorded as nothing reported."
    printf 'order,query,identity,coverage,PLASMe,overlap\n' > "$CAND"
    RC=0
  fi

  if [[ $RC -ne 0 ]]; then
    echo "FATAL: PLASMe exited $RC on shard $SHARD" >&2
    ls -la "$STAGE" "$STAGE/temp" >&2 || true
    return 1
  fi
  if [[ ! -s "$CAND" ]]; then
    # PLASMe exits 0 when its database is missing or its output path is taken, so
    # the absence of this file - not the exit code - is what catches a non-run.
    echo "FATAL: PLASMe produced no $CAND (it exits 0 on several error paths, so" >&2
    echo "       check the output above for 'Database directory does not exist' or" >&2
    echo "       'The output file already exists')" >&2
    ls -la "$STAGE" "$STAGE/temp" >&2 || true
    return 1
  fi

  mkdir -p "$OUT"
  cp -f "$CAND" "$OUT/PLASMe_candidate.csv"
  [[ -f "$STAGE/plasmid.fna" ]]         && cp -f "$STAGE/plasmid.fna" "$OUT/"
  [[ -f "$STAGE/plasmid.fna_report.csv" ]] && cp -f "$STAGE/plasmid.fna_report.csv" "$OUT/"
  [[ -f "$STAGE/runtime.json" ]]        && cp -f "$STAGE/runtime.json" "$OUT/"

  # The BLASTn table against a 12 GB plasmid database is the one intermediate worth
  # keeping for an audit and the one large enough to matter; everything else is
  # re-derivable from it in seconds.
  if [[ -s "$STAGE/temp/blastn.csv" ]]; then
    gzip -c "$STAGE/temp/blastn.csv" > "$OUT/blastn.csv.gz"
  fi
  if [[ -n "${PLASME_KEEP_TEMP:-}" ]]; then
    cp -r "$STAGE/temp" "$OUT/temp"
    echo "  PLASME_KEEP_TEMP set: kept the whole temp directory"
  fi
  rm -rf "$STAGE"

  ROWS=$(( $(wc -l < "$OUT/PLASMe_candidate.csv") - 1 ))
  CALLED=$(( $(wc -l < "$OUT/plasmid.fna_report.csv" 2>/dev/null || echo 1) - 1 ))
  echo "  aligned contigs: $ROWS / $N_CONTIGS"
  echo "  called plasmid at the CLI defaults (i>=0.9, c>=0.9, p>0.5): $CALLED"
  echo "  (the other two preset modes are re-derived offline from the same table)"
  touch "$OUT/.done"
  banner "plasme done | shard $SHARD"
}

foreach_shard "$MANIFEST" run_shard
