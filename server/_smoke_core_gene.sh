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

echo "--- ดาวน์โหลด 3 จีโนม"
for acc in "${ACCS[@]}"; do
  line=$(awk -F'\t' -v a="$acc" '$1==a {print; exit}' "$SUM")
  [[ -n "$line" ]] || { echo "FATAL: ไม่เจอ $acc ใน assembly_summary" >&2; exit 1; }
  ftp=$(cut -f20 <<<"$line"); base="${ftp##*/}"
  url="${ftp/ftp:\/\//https://}"
  for suf in _genomic.fna.gz _assembly_report.txt; do
    dest="$WORK/fasta/${base}${suf}"
    [[ -s "$dest" ]] || curl -fsSL --retry 3 -o "$dest" "$url/${base}${suf}"
  done
  printf "    %s  %s\n" "$acc" "$(cut -f8 <<<"$line")"
done

echo "--- สร้าง replicons.csv / download_status.csv ขนาดจิ๋ว (ใช้ parse_report ตัวเดียวกับ pipeline)"
python3 -I - "$WORK" "$SUM" "${ACCS[@]}" <<'PY'
import csv, sys, importlib.util
from pathlib import Path
work, summ, accs = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
spec = importlib.util.spec_from_file_location("ar", "server/_assembly_reports.py")
ar = importlib.util.module_from_spec(spec); spec.loader.exec_module(ar)

meta = {}
with open(summ, encoding="utf-8", errors="replace") as fh:
    for ln in fh:
        if ln.startswith("#"): continue
        f = ln.rstrip("\n").split("\t")
        if f[0] in accs: meta[f[0]] = (f[7], f[19].rsplit("/", 1)[-1])

reps, stat = [], []
for acc in accs:
    org, base = meta[acc]
    stat.append({"assembly_accession": acc,
                 "fasta_path": str(work / "fasta" / f"{base}_genomic.fna.gz")})
    for r in ar.parse_report(work / "fasta" / f"{base}_assembly_report.txt"):
        reps.append({"replicon_id": f"{acc}:{r['sequence_id']}",
                     "sequence_id": r["sequence_id"], "assembly_accession": acc,
                     "replicon_type": r["molecule_type"], "length": r["length"],
                     "organism_name": org})
for name, rows in (("replicons.csv", reps), ("download_status.csv", stat)):
    with open(work / name, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"    {name}: {len(rows)} แถว")
PY

cuaim_modules
cuaim_activate "$ENV_ML"

echo "--- Prodigal + hmmsearch (เส้นทางโค้ดเดียวกับ 08)"
srun --partition=cpu --cpus-per-task=4 --mem=8G --time=00:30:00 \
  python -u server/_core_gene_qc.py \
    --replicons "$WORK/replicons.csv" --download-status "$WORK/download_status.csv" \
    --work "$WORK" --hmm "$GTDB_MARKERS/gtdb_markers.hmm" --cpus 4 --shard 1 --n-shards 1

echo "--- ใช้กฎเดียวกับ 08 แล้วตัดสิน"
python -u server/_core_gene_qc.py --merge \
    --replicons "$WORK/replicons.csv" --work "$WORK" \
    --min-core-genes "${CORE_GENE_MIN:-2}" --relabel-as chromid \
    --out "$WORK/replicons_label_qc.csv"

banner "smoke test เสร็จ - อ่านบล็อก 'ตรวจกับเคสที่รู้คำตอบอยู่แล้ว' ข้างบน"
