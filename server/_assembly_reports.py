#!/usr/bin/env python3
"""Fetch and parse *_assembly_report.txt for the whole filtered catalogue.

Why this exists: the v1 build sampled 500 assemblies blind, downloaded ~3 GB of
genomes, and only then discovered what replicons it had bought - which is why
megaplasmids ended up as 37% of the positives and 25.7% of the test set came
from genera never seen in training.

An assembly report is a few kB and already carries, per sequence, NCBI's own
molecule assignment AND the sequence length. Fetching all 66k of them costs
about 1 GB and buys a complete replicon inventory of RefSeq's complete genomes
*before* a single genome is downloaded. Selection then has full information.

    python server/_assembly_reports.py fetch      [--workers 8] [--limit N]
    python server/_assembly_reports.py inventory

``fetch`` is resumable: a report already on disk and non-empty is skipped, so a
dropped VPN costs a re-run, not a restart. It must run on the login node -
compute nodes are not confirmed to have outbound network.
"""
from __future__ import annotations

import argparse
import concurrent.futures as futures
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

USER_AGENT = "refseq-plasmid-chromosome-pipeline/2.0 (academic dataset build)"
NCBI_BASE = "https://ftp.ncbi.nlm.nih.gov"


def https_url(ftp_path: str) -> str:
    """Mirror of step02's helper: ftp:// in the summary, HTTPS in practice."""
    p = str(ftp_path).strip().rstrip("/")
    for prefix in ("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov",
                   "http://ftp.ncbi.nlm.nih.gov"):
        if p.startswith(prefix):
            return NCBI_BASE + p[len(prefix):]
    return p


def report_target(ftp_path: str, out_dir: Path) -> tuple[str, Path]:
    base = https_url(ftp_path)
    asm = base.rstrip("/").split("/")[-1]          # GCF_000005845.2_ASM584v2
    name = f"{asm}_assembly_report.txt"
    return f"{base}/{name}", out_dir / asm[:16] / name


def fetch_one(url: str, dest: Path, retries: int, backoff: float) -> str:
    if dest.exists() and dest.stat().st_size > 0:
        return "skipped"
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=60) as r, open(tmp, "wb") as fh:
                fh.write(r.read())
            tmp.replace(dest)
            return "ok"
        except Exception:  # noqa: BLE001 - any transport failure is retryable
            tmp.unlink(missing_ok=True)
            if attempt == retries:
                return "failed"
            time.sleep(backoff * attempt)
    return "failed"


def cmd_fetch(args) -> int:
    pool = pd.read_csv(args.pool, low_memory=False)
    if args.limit:
        pool = pool.head(args.limit)
    out_dir = Path(args.reports_dir)
    jobs = [report_target(p, out_dir) for p in pool["ftp_path"]]
    print(f"reports to fetch : {len(jobs):,}  ->  {out_dir}")
    print(f"workers          : {args.workers}   (login node only - compute nodes may have no network)")

    counts = {"ok": 0, "skipped": 0, "failed": 0}
    t0 = time.time()
    with futures.ThreadPoolExecutor(max_workers=args.workers) as pool_ex:
        futs = {pool_ex.submit(fetch_one, u, d, args.retries, args.backoff): d for u, d in jobs}
        for i, fut in enumerate(futures.as_completed(futs), start=1):
            counts[fut.result()] += 1
            if i % 2000 == 0 or i == len(jobs):
                rate = i / max(time.time() - t0, 1e-9)
                print(f"  {i:>7,}/{len(jobs):,}  ok={counts['ok']:,} "
                      f"skip={counts['skipped']:,} fail={counts['failed']:,}  "
                      f"{rate:.0f}/s", flush=True)
    print(f"\ndone in {(time.time()-t0)/60:.1f} min: {counts}")
    if counts["failed"]:
        print(f"WARN: {counts['failed']:,} ไม่สำเร็จ - รันซ้ำได้ ตัวที่โหลดแล้วจะถูกข้าม",
              file=sys.stderr)
    return 0


# --------------------------------------------------------------------- inventory
def parse_report(path: Path) -> list[dict]:
    """One row per assembled molecule. Mirrors step03's classify_from_report."""
    rows: list[dict] = []
    header: list[str] | None = None
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.rstrip("\n\r")
                if line.startswith("#"):
                    s = line.lstrip("#").strip()
                    if s.startswith("Sequence-Name"):
                        header = [c.strip() for c in s.split("\t")]
                    continue
                if not line.strip() or header is None:
                    continue
                parts = line.split("\t")
                parts += [""] * (len(header) - len(parts))
                d = dict(zip(header, parts))
                if (d.get("Sequence-Role") or "").strip().lower() != "assembled-molecule":
                    continue                      # unplaced scaffolds are not replicons
                mol = (d.get("Assigned-Molecule-Location/Type") or "").strip().lower()
                if mol == "plasmid":
                    mtype = "plasmid"
                elif mol in ("chromosome", "linkage group"):
                    mtype = "chromosome"
                else:
                    mtype = "unknown"
                try:
                    length = int((d.get("Sequence-Length") or "0").strip())
                except ValueError:
                    length = 0
                rows.append({
                    "sequence_id": (d.get("RefSeq-Accn") or d.get("GenBank-Accn") or "").strip(),
                    "molecule_type": mtype,
                    "assigned_molecule": (d.get("Assigned-Molecule") or "").strip(),
                    "length": length,
                })
    except OSError:
        return []
    return rows


def cmd_inventory(args) -> int:
    pool = pd.read_csv(args.pool, low_memory=False)
    out_dir = Path(args.reports_dir)
    recs, missing = [], 0
    for acc, ftp in zip(pool["assembly_accession"], pool["ftp_path"]):
        _, path = report_target(ftp, out_dir)
        rows = parse_report(path) if path.exists() else []
        if not rows:
            missing += 1
            continue
        for r in rows:
            r["assembly_accession"] = acc
            recs.append(r)
    inv = pd.DataFrame(recs)
    if inv.empty:
        sys.exit("FATAL: ไม่มี report ที่อ่านได้เลย - รัน `fetch` ก่อน")
    inv.to_csv(args.out, index=False)

    n_asm = inv["assembly_accession"].nunique()
    by = inv["molecule_type"].value_counts()
    print(f"assemblies ที่มี report : {n_asm:,} / {len(pool):,}  (ขาด {missing:,})")
    print(f"replicons ทั้งหมด       : {len(inv):,}")
    for k in ("chromosome", "plasmid", "unknown"):
        print(f"  {k:<11} {int(by.get(k, 0)):>9,}")
    pl = inv[inv.molecule_type == "plasmid"]
    if len(pl):
        q = (pl["length"] / 1000).quantile([.5, .9, .99]).round(1)
        print(f"ขนาดพลาสมิด (kb)       : median {q[.5]}  p90 {q[.9]}  p99 {q[.99]}  "
              f"max {pl['length'].max()/1000:,.0f}")
    print(f"\nwrote {args.out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pool", default="dataset pipeline1/data/metadata/assemblies_filtered_all.csv")
    ap.add_argument("--reports-dir", default="dataset pipeline1/data/reports_cache")
    sub = ap.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fetch", help="โหลด assembly report ทั้งหมด (login node)")
    f.add_argument("--workers", type=int, default=8)
    f.add_argument("--retries", type=int, default=3)
    f.add_argument("--backoff", type=float, default=5.0)
    f.add_argument("--limit", type=int, default=0, help="ทดสอบกับ N ตัวแรก")
    f.set_defaults(func=cmd_fetch)

    i = sub.add_parser("inventory", help="แปลง report ที่โหลดแล้วเป็นตาราง replicon")
    i.add_argument("--out", default="dataset pipeline1/data/metadata/replicon_inventory.csv")
    i.set_defaults(func=cmd_inventory)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
