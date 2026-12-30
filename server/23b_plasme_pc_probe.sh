#!/bin/bash
#SBATCH --job-name=plasme_pc_probe
#SBATCH --account=naruemon
#SBATCH --qos=cpu40h
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
#
# What does stage 3 of 23_plasme_pc.sh cost? It is the one step of the PLASMe
# retrain whose price has never been measured: diamond all-against-all over
# every protein of our train plasmids, then mcl over the hits. Both time and
# peak memory are unknown, and neither can be read off the code - all-vs-all
# grows faster than linearly in the number of proteins, and mcl's footprint
# follows the number of edges diamond emits, which is itself unknown.
#
# So measure it on subsets and extrapolate, instead of submitting the full job
# blind and finding out by being OOM-killed eight hours in.
#
#   1  run stages 1-2 of 23_plasme_pc.sh (STOP_AFTER=2) for ref_protein.faa.
#      Those outputs are the real ones, reused by the real run's skip logic,
#      so nothing here is thrown away.
#   2  for K in 50k 100k 200k 400k proteins, evenly strided through the file so
#      a subset is not just the first few replicons: diamond makedb + diamond
#      blastp all-vs-all with build_pc_db()'s own flags, timed, with peak RSS
#      and the number of hit lines.
#   3  at the largest K: mcxload + mcl with build_pc_db()'s own flags, timed,
#      with peak RSS and the number of clusters.
#
# The number to watch is how the hit count grows. diamond's default
# --max-target-seqs is 25 and build_pc_db() does not override it, so the edge
# list - and therefore mcl's memory - may well grow LINEARLY even while
# diamond's runtime does not. That is a guess until this job prints the counts.
#
# Resumable: every K whose hits file is already there is skipped, so a job that
# hits the wall is simply resubmitted.

set -euo pipefail

PROJECT="${PROJECT:?source server/env.sh first}"
source "$PROJECT/server/env.sh"
source "$PROJECT/server/lib.sh" 2>/dev/null || true

CPUS="${SLURM_CPUS_PER_TASK:-16}"
OUT="$PROJECT/baseline/plasme_arch/pc"
PROBE="$OUT/probe"
KS="${KS:-50000 100000 200000 400000}"
export PATH="$ENV_PLASME/bin:$PATH"

TIME=/usr/bin/time
[[ -x "$TIME" ]] || { echo "FATAL: $TIME ไม่มี จะวัด peak RSS ไม่ได้" >&2; exit 1; }

echo "=== 0  stages 1-2 of 23_plasme_pc.sh"
STOP_AFTER=2 bash "$PROJECT/server/23_plasme_pc.sh"

FAA="$OUT/ref_protein.faa"
[[ -s "$FAA" ]] || { echo "FATAL: ไม่มี $FAA" >&2; exit 1; }
N=$(grep -c '^>' "$FAA")
AA=$(grep -v '^>' "$FAA" | tr -d '\n' | wc -c)
echo "    reference: $N proteins, $AA amino acids"
mkdir -p "$PROBE"
echo "$N proteins $AA aa" > "$PROBE/reference_size.txt"

# One line per K, appended as each finishes, so a killed job still leaves its
# measurements behind.
SUMMARY="$PROBE/summary.tsv"
[[ -s "$SUMMARY" ]] || printf 'K\tproteins\tstep\tseconds\tpeak_rss_kb\tcount\n' > "$SUMMARY"

# $1 label, $2 output file for /usr/bin/time, rest: the command
timed() {
  local label="$1" tf="$2"; shift 2
  echo "--- $label"
  "$TIME" -v -o "$tf" "$@"
  local secs rss
  secs=$(awk -F': ' '/Elapsed \(wall clock\)/{print $NF}' "$tf")
  rss=$(awk -F': ' '/Maximum resident set size/{print $NF}' "$tf")
  echo "    $label  wall $secs  peak RSS ${rss} kB"
}

# wall clock as h:mm:ss or m:ss -> seconds
to_secs() {
  awk -F: '{s=0; for(i=1;i<=NF;i++) s=s*60+$i; printf "%.0f", s}' <<< "$1"
}

for K in $KS; do
  if [[ "$K" -ge "$N" ]]; then
    echo "=== K=$K  SKIP (reference only has $N proteins)"
    continue
  fi
  sub="$PROBE/sub_$K.faa"
  hits="$PROBE/hits_$K.tsv"
  echo "=== K=$K"
  if [[ ! -s "$sub" ]]; then
    # every STRIDE-th record, so the subset spans the whole file rather than
    # the first few replicons, whose proteins are correlated with each other
    STRIDE=$(( N / K ))
    [[ "$STRIDE" -ge 1 ]] || STRIDE=1
    awk -v every="$STRIDE" 'BEGIN{n=-1} /^>/{n++; keep=(n%every==0)} keep' \
        "$FAA" > "$sub"
    echo "    subset: $(grep -c '^>' "$sub") proteins (stride $STRIDE)"
  fi
  got=$(grep -c '^>' "$sub")

  if [[ ! -s "$hits" ]]; then
    timed "makedb K=$K" "$PROBE/time_makedb_$K.txt" \
        diamond makedb --in "$sub" -d "$PROBE/db_$K" -p "$CPUS"
    timed "blastp K=$K" "$PROBE/time_blastp_$K.txt" \
        diamond blastp -d "$PROBE/db_$K" -q "$sub" -o "$hits" \
                -p "$CPUS" -f 6 --sensitive
  else
    echo "    SKIP diamond, $hits already there"
  fi
  edges=$(wc -l < "$hits")
  for step in makedb blastp; do
    tf="$PROBE/time_${step}_$K.txt"
    [[ -s "$tf" ]] || continue
    w=$(awk -F': ' '/Elapsed \(wall clock\)/{print $NF}' "$tf")
    r=$(awk -F': ' '/Maximum resident set size/{print $NF}' "$tf")
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$K" "$got" "diamond_$step" \
        "$(to_secs "$w")" "$r" "$edges" >> "$SUMMARY"
  done
  echo "    hits: $edges lines  ($(awk -v e="$edges" -v g="$got" \
        'BEGIN{printf "%.1f", e/g}') per protein)"
done

# --- mcl, on the largest subset that actually ran ----------------------------
BIG=""
for K in $KS; do
  [[ -s "$PROBE/hits_$K.tsv" ]] && BIG="$K"
done
[[ -n "$BIG" ]] || { echo "FATAL: ไม่มี hits ไฟล์ไหนเลย" >&2; exit 1; }

echo "=== mcl on K=$BIG"
abc="$PROBE/prot_$BIG.abc"
# build_pc_db() drops self-hits and keeps column 11, the e-value
[[ -s "$abc" ]] || awk '$1!=$2 {print $1, $2, $11}' "$PROBE/hits_$BIG.tsv" > "$abc"
echo "    abc: $(wc -l < "$abc") edges"

if [[ ! -s "$PROBE/prot_$BIG.mci" ]]; then
  timed "mcxload K=$BIG" "$PROBE/time_mcxload_$BIG.txt" \
      mcxload -abc "$abc" --stream-mirror --stream-neg-log10 \
              -stream-tf 'ceil(200)' -o "$PROBE/prot_$BIG.mci" \
              -write-tab "$PROBE/prot_$BIG.tab"
fi
if [[ ! -s "$PROBE/prot_$BIG.clusters" ]]; then
  timed "mcl K=$BIG" "$PROBE/time_mcl_$BIG.txt" \
      mcl "$PROBE/prot_$BIG.mci" -I 2.0 -use-tab "$PROBE/prot_$BIG.tab" \
          -o "$PROBE/prot_$BIG.clusters" -te "$CPUS"
fi
clusters=$(wc -l < "$PROBE/prot_$BIG.clusters")
for step in mcxload mcl; do
  tf="$PROBE/time_${step}_$BIG.txt"
  [[ -s "$tf" ]] || continue
  w=$(awk -F': ' '/Elapsed \(wall clock\)/{print $NF}' "$tf")
  r=$(awk -F': ' '/Maximum resident set size/{print $NF}' "$tf")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$BIG" "$BIG" "$step" \
      "$(to_secs "$w")" "$r" "$clusters" >> "$SUMMARY"
done
echo "    clusters: $clusters"

echo
echo "=== summary ($SUMMARY)"
column -t -s $'\t' "$SUMMARY"
echo
echo "reference has $N proteins; extrapolate each row's seconds and peak RSS"
echo "from its K to that, and the exponent is the slope of log(seconds) on"
echo "log(K). Nothing here is the answer on its own."
