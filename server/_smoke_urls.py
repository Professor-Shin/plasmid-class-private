#!/usr/bin/env python3
"""Helper for _smoke_core_gene.sh: resolve download URLs, then build the two
tiny CSVs the QC code reads.

    python3 -I server/_smoke_urls.py <assembly_summary.txt> <acc> [<acc> ...]
    python3 -I server/_smoke_urls.py --build <work dir>

Kept apart from the shell script because both halves need
_assembly_reports.https_url and parse_report, and nesting two Python heredocs
inside one bash heredoc is how the first version went wrong.
"""
from __future__ import annotations

import csv
import importlib.util
import sys
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "ar", str(Path(__file__).with_name("_assembly_reports.py")))
ar = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ar)


def cmd_urls(summary: str, accs: list[str]) -> int:
    """acc, base URL, directory name, organism - one tab-separated line each."""
    want = set(accs)
    header: list[str] | None = None
    with open(summary, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                cols = line.lstrip("#").strip().split("\t")
                # Two comment lines carry no header; only the one naming both
                # of these is the real column list.
                if "assembly_accession" in cols and "ftp_path" in cols:
                    header = cols
                continue
            if header is None:
                continue
            d = dict(zip(header, line.rstrip("\n").split("\t")))
            acc = d.get("assembly_accession", "")
            if acc not in want:
                continue
            ftp = (d.get("ftp_path") or "").strip()
            if not ftp or ftp == "na":
                sys.exit(f"FATAL: {acc} ไม่มี ftp_path ใน summary (ftp_path={ftp!r})")
            base = ar.https_url(ftp)
            print("\t".join([acc, base, base.rstrip("/").split("/")[-1],
                             d.get("organism_name", "")]))
            want.discard(acc)
    if want:
        sys.exit("FATAL: ไม่เจอใน assembly_summary: " + ", ".join(sorted(want)))
    return 0


def cmd_build(work: Path) -> int:
    reps: list[dict] = []
    stat: list[dict] = []
    for line in open(work / "urls.tsv", encoding="utf-8"):
        acc, _base, asm, org = line.rstrip("\n").split("\t")
        stat.append({"assembly_accession": acc,
                     "fasta_path": str(work / "fasta" / f"{asm}_genomic.fna.gz")})
        rows = ar.parse_report(work / "fasta" / f"{asm}_assembly_report.txt")
        if not rows:
            sys.exit(f"FATAL: อ่าน assembly report ของ {acc} ไม่ได้ หรือไม่มี replicon")
        for r in rows:
            reps.append({"replicon_id": f"{acc}:{r['sequence_id']}",
                         "sequence_id": r["sequence_id"],
                         "assembly_accession": acc,
                         "replicon_type": r["molecule_type"],
                         "length": r["length"],
                         "organism_name": org})
    for name, rows in (("replicons.csv", reps), ("download_status.csv", stat)):
        with open(work / name, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"    {name}: {len(rows)} แถว")
    return 0


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--build":
        raise SystemExit(cmd_build(Path(sys.argv[2])))
    if len(sys.argv) >= 3:
        raise SystemExit(cmd_urls(sys.argv[1], sys.argv[2:]))
    raise SystemExit(__doc__)
