#!/bin/bash -l
# Build $GTDB_MARKERS/gtdb_markers.hmm - the single-copy core gene set that
# 08_label_qc.sh searches against. RUN ON THE LOGIN NODE (needs network).
#
#   bash server/_fetch_gtdb_markers.sh
#
# README-v2.md listed three candidate routes to these HMMs and said none had a
# verified URL. This is the third and smallest of them, now verified:
#
#   - GTDB-Tk's full reference package is ~100 GB, nearly all of it genomes and
#     alignments we do not use.
#   - markers/pfam/Pfam-A.hmm (0.9 MB) and markers/tigrfam/tigrfam.hmm (22.7 MB)
#     are right there, but tigrfam.hmm is ALL of TIGRFAM 15.0, roughly 4,400
#     profiles. Searching against it would count hits to genes that are not core
#     markers at all, and the rule we apply is a COUNT ("two or more single-copy
#     core genes means chromosome"), so extra profiles do not just add noise -
#     they push plasmids over the threshold and relabel them as chromosomes.
#   - markers/{pfam,tigrfam}/individual_hmms/ hold one file per marker. Counted
#     2026-12-08: 16 Pfam + 152 TIGRFAM = 168, which is exactly |bac120 u ar53|
#     (120 + 53 share 5 markers). That is the set, and nothing else.
#
# So the accession list is taken from the release's own marker tables rather
# than from a directory listing: the tables define the marker sets, the listing
# merely happens to agree with them today.
#
# Note on naming: geNomad's paper and our PLAN say "ar122", which was the
# archaeal set up to GTDB R202. From R207 it is ar53 - same purpose, revised
# membership. R214 is used here; $GTDB_RELEASE overrides.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

REL="${GTDB_RELEASE:-214}"
AUX="https://data.gtdb.ecogenomic.org/releases/release${REL}/${REL}.0/auxillary_files"
MARK="$AUX/gtdbtk_r${REL}_data/markers"
OUT="$GTDB_MARKERS"
HMM="$OUT/gtdb_markers.hmm"

banner "fetch GTDB core-gene markers  (release $REL)"

if [[ -s "$HMM" ]]; then
  echo "    มีอยู่แล้ว ข้าม: $HMM"
  echo "    (ลบไฟล์นั้นก่อนถ้าต้องการสร้างใหม่)"
  exit 0
fi

mkdir -p "$OUT"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

echo "--- ดาวน์โหลดบัญชี marker"
for f in "bac120_msa_marker_info_r${REL}.tsv" "ar53_msa_marker_info_r${REL}.tsv"; do
  curl -fsSL --retry 3 --retry-delay 5 -o "$TMP/$f" "$AUX/$f"
  echo "    $f : $(( $(wc -l < "$TMP/$f") - 1 )) markers"
done

# PFAM_PF00380.20 -> pfam/individual_hmms/PF00380.20.hmm
# TIGR_TIGR00006  -> tigrfam/individual_hmms/TIGR00006.HMM
cut -f1 "$TMP"/*_msa_marker_info_r${REL}.tsv | grep -v '^Marker' | sort -u > "$TMP/acc.txt"
N_ACC=$(wc -l < "$TMP/acc.txt")
echo "    union ไม่ซ้ำ : $N_ACC"

echo "--- ดาวน์โหลด HMM ทีละตัว ($N_ACC ไฟล์)"
mkdir -p "$TMP/hmm"
fail=0
while read -r acc; do
  case "$acc" in
    PFAM_*) url="$MARK/pfam/individual_hmms/${acc#PFAM_}.hmm" ;;
    TIGR_*) url="$MARK/tigrfam/individual_hmms/${acc#TIGR_}.HMM" ;;
    *) echo "    WARN: ไม่รู้จัก prefix: $acc" >&2; fail=$((fail+1)); continue ;;
  esac
  if ! curl -fsSL --retry 3 --retry-delay 2 -o "$TMP/hmm/$acc" "$url"; then
    echo "    FAIL: $acc  <- $url" >&2
    fail=$((fail+1))
  fi
done < "$TMP/acc.txt"

n_got=$(find "$TMP/hmm" -type f | wc -l)
echo "    ได้มา $n_got / $N_ACC  (fail=$fail)"
[[ "$fail" -eq 0 && "$n_got" -eq "$N_ACC" ]] || {
  echo "FATAL: โหลดไม่ครบ - ไม่สร้างไฟล์รวม" >&2; exit 1; }

echo "--- รวมเป็นไฟล์เดียว"
# Sorted so the concatenation is byte-identical on a rebuild, which is what
# makes the sha256 below worth recording at all.
find "$TMP/hmm" -type f | sort | xargs cat > "$TMP/gtdb_markers.hmm"

echo "--- ตรวจว่า HMMER อ่านได้และนับโมเดลได้ครบ"
cuaim_modules
cuaim_activate "$ENV_ML"
HMMSTAT="$ENV_ML/bin/hmmstat"
[[ -x "$HMMSTAT" ]] || { echo "FATAL: ไม่เจอ $HMMSTAT - ลง hmmer ก่อน (README-v2.md 0.2)" >&2; exit 1; }

n_model=$("$HMMSTAT" "$TMP/gtdb_markers.hmm" | grep -vc '^#')
echo "    hmmstat นับได้ $n_model โมเดล"
[[ "$n_model" -eq "$N_ACC" ]] || {
  echo "FATAL: hmmstat นับได้ $n_model ควรเป็น $N_ACC - ไฟล์เสียหรือ parse ไม่ผ่าน" >&2; exit 1; }

# --cut_ga is what 08 runs with, and hmmsearch refuses the whole file if even one
# model lacks a GA line. Catching that here costs a second; catching it inside a
# 3-6 hour job array does not.
n_ga=$(grep -c '^GA ' "$TMP/gtdb_markers.hmm" || true)
echo "    มีบรรทัด GA : $n_ga / $N_ACC"
[[ "$n_ga" -eq "$N_ACC" ]] || {
  echo "FATAL: บาง HMM ไม่มีเกณฑ์ GA - --cut_ga ใน 08 จะพัง" >&2; exit 1; }

mv "$TMP/gtdb_markers.hmm" "$HMM"

echo "--- hmmpress"
"$ENV_ML/bin/hmmpress" -f "$HMM" >/dev/null

{
  echo "release       GTDB r$REL"
  echo "marker_sets   bac120 + ar53  (ar53 = ar122 ก่อน r207)"
  echo "n_markers     $N_ACC  (PFAM $(grep -c '^PFAM_' "$TMP/acc.txt"), TIGR $(grep -c '^TIGR_' "$TMP/acc.txt"))"
  echo "source        $MARK/{pfam,tigrfam}/individual_hmms/"
  echo "accessions    $AUX/{bac120,ar53}_msa_marker_info_r${REL}.tsv"
  echo "captured_at   $(date -Is)"
  echo "sha256        $(sha256sum "$HMM" | cut -d' ' -f1)"
  echo "bytes         $(stat -c%s "$HMM")"
} | tee "$OUT/MANIFEST.txt"

banner "เสร็จ - $HMM พร้อมใช้กับ 08_label_qc.sh"
