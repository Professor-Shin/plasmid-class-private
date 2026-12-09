#!/bin/bash -l
# Run the core-gene rule against the three accessions whose answer is already
# known, and print whether each one came out the way it must.
#
#   bash server/_smoke_core_gene.sh          # login node (needs network)
#
# 08's own smoke test fires only when one of these lands in the sampled set,
# and 3,000 drawn from 69,428 almost never contains a named accession - the
# first real run matched none of the three. So the rule has been applied to
# 5,792 replicons without a single case where we knew the right answer. This
# fetches the three directly and runs the same code path on them.
#
# The negative case is the one that matters: Candidatus Portiera is a real
# chromosome of 358 kb. A size cutoff deletes it, which is why we rejected the
# PlasmidHunter rule. If the core-gene rule also mishandles it, the rule is
# wrong and 08's output cannot be used.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source server/env.sh
source server/lib.sh

WORK="$PROJECT/dataset pipeline1/data/label_qc_smoke"
SUM="$SNAPSHOT_DIR/assembly_summary.txt"
ACCS=(GCF_023374435.1 GCF_000292685.1 GCF_005280735.1)

banner "smoke test - core gene rule vs 3 เคสที่รู้คำตอบ"
[[ -s "$SUM" ]] || { echo "FATAL: ไม่เจอ $SUM - รัน 03 ก่อน" >&2; exit 1; }
mkdir -p "$WORK/fasta"

# Before any python: _smoke_urls.py reaches _assembly_reports.py, which imports
# pandas. The login node's bare python3 has no pandas, so calling it first dies
# on the import before a single byte is downloaded. 07 runs on this same node and
# activates the env up top for the same reason.
cuaim_modules
cuaim_activate "$ENV_ML"

# The summary's column order is NCBI's to change, and ftp_path is written as
# ftp:// in a file served over HTTPS. Reading the header by name and reusing
# _assembly_reports.https_url keeps this in step with the rest of the pipeline;
# a hardcoded `cut -f20` here produced a 404 that named neither the accession
# nor the URL it had built.
echo "--- หา URL จากหัวคอลัมน์ (ไม่นับตำแหน่ง)"
python -I server/_smoke_urls.py "$SUM" "${ACCS[@]}" > "$WORK/urls.tsv"
[[ -s "$WORK/urls.tsv" ]] || { echo "FATAL: หา URL ไม่ได้" >&2; exit 1; }

echo "--- ดาวน์โหลด 3 จีโนม"
while IFS=$'\t' read -r acc base asm org; do
  printf "    %-18s %s\n" "$acc" "$org"
  for suf in _genomic.fna.gz _assembly_report.txt; do
    dest="$WORK/fasta/${asm}${suf}"
    [[ -s "$dest" ]] && continue
    curl -fsSL --retry 3 -o "$dest" "$base/${asm}${suf}" || {
      echo "FATAL: โหลดไม่ได้" >&2
      echo "       $base/${asm}${suf}" >&2
      echo "       404 = RefSeq ถอด assembly นี้ออกหลัง snapshot $(basename "$SNAPSHOT_DIR")" >&2
      exit 1; }
  done
done < "$WORK/urls.tsv"

echo "--- สร้าง replicons.csv / download_status.csv จิ๋ว (parse_report ตัวเดียวกับ pipeline)"
python -I server/_smoke_urls.py --build "$WORK"

echo "--- Prodigal + hmmsearch (เส้นทางโค้ดเดียวกับ 08)"
# CU-AIM rejects an allocation with no qos ("Invalid qos specification"), and the
# names live in env.sh rather than being spelled out in sixteen #SBATCH headers.
srun --partition="$PART_CPU" --qos="$QOS_CPU" \
     --cpus-per-task=4 --mem=8G --time=00:30:00 \
  python -u server/_core_gene_qc.py \
    --replicons "$WORK/replicons.csv" --download-status "$WORK/download_status.csv" \
    --work "$WORK" --hmm "$GTDB_MARKERS/gtdb_markers.hmm" --cpus 4 --shard 1 --n-shards 1

echo "--- ใช้กฎเดียวกับ 08 แล้วตัดสิน"
python -u server/_core_gene_qc.py --merge \
    --replicons "$WORK/replicons.csv" --work "$WORK" \
    --min-core-genes "${CORE_GENE_MIN:-2}" --relabel-as chromid \
    --out "$WORK/replicons_label_qc.csv"

banner "smoke test เสร็จ - อ่านบล็อก 'ตรวจกับเคสที่รู้คำตอบอยู่แล้ว' ข้างบน"
