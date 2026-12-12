#!/usr/bin/env python3
"""Sketch every clusterable replicon before 09 runs - in shards, and resumably.

Why this exists. step05 sketches inside the same process that clusters, splits
and fragments, and it writes its sketch cache only once the last replicon is
done (``step05_cluster.py``, after the sketching loop). Measured on the v2
build that loop took about 25 minutes for 13.115 Gbp; the v3 pool is 287.35
Gbp, so the same loop is roughly 9 hours - against the ``--time=12:00:00`` in
``09_cluster_build.sh``, with QC, the pairwise pass, the split and fragmenting
still to come after it. A job killed at the wall clock mid-loop writes nothing,
and the next submission starts again from zero.

Sketching is also embarrassingly parallel and was not being parallelised: job
432966 held 16 CPUs and averaged 0.90 of them.

So: same sketches, same function, but one cache chunk written as soon as it is
filled, and anything already cached is skipped. step05 then finds every sketch
waiting for it and computes none.

    python server/_sketch_prepass.py --config "dataset pipeline1/config_v3.yaml" \
        --shard 3 --n-shards 20

Chunks land in ``<metadata_dir>/sketch_cache_k<k>_s<size>/``. step05 reads them
alongside the legacy single-file cache, so the 5,731 sketches already sitting
in ``sketch_cache_k21_s2000.npz`` are not recomputed either.

Shards are cut by source FASTA, not by replicon, so one genome file is opened
by exactly one shard. Splitting by replicon would have every shard reading the
same multi-replicon files.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "dataset pipeline1"))
from pipeline.step05_cluster import sketch                      # noqa: E402
from pipeline.utils import (load_config, min_fragment_length,   # noqa: E402
                            path_for, read_fasta)


def load_cached_ids(legacy: Path, chunk_dir: Path) -> set[str]:
    """Which replicon_ids already have a sketch on disk, from either cache form."""
    done: set[str] = set()
    if legacy.exists():
        with np.load(legacy) as npz:
            done.update(npz.files)
    if chunk_dir.is_dir():
        for part in sorted(chunk_dir.glob("*.npz")):
            with np.load(part) as npz:
                done.update(npz.files)
    return done


def flush(chunk_dir: Path, tag: str, part: int, buf: dict[str, np.ndarray]) -> None:
    """Write one chunk, atomically - a half-written .npz would poison every rerun."""
    chunk_dir.mkdir(parents=True, exist_ok=True)
    final = chunk_dir / f"{tag}_part{part:04d}.npz"
    tmp = final.with_suffix(".npz.tmp")
    # Handed a path whose name does not end in .npz, savez_compressed appends
    # one - so the write lands on <name>.npz.tmp.npz and the rename below looks
    # for a file that was never created. Given an open handle it writes exactly
    # where it is told, which is what keeps the .tmp outside the *.npz glob.
    with open(tmp, "wb") as fh:
        np.savez_compressed(fh, **buf)
    os.replace(tmp, final)
    print(f"    wrote {final.name}  ({len(buf):,} sketches)", flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, help="เช่น 'dataset pipeline1/config_v3.yaml'")
    ap.add_argument("--shard", type=int, default=1, help="1-based")
    ap.add_argument("--n-shards", type=int, default=1)
    ap.add_argument("--flush-every", type=int, default=2000,
                    help="เขียน chunk ทุกกี่ replicon (0 = เขียนครั้งเดียวตอนจบ)")
    args = ap.parse_args(argv)

    if not (1 <= args.shard <= args.n_shards):
        sys.exit(f"FATAL: --shard {args.shard} ต้องอยู่ใน 1..{args.n_shards}")

    import pandas as pd

    cfg = load_config(args.config)
    scfg = cfg["similarity"]
    k, size = int(scfg["kmer_size"]), int(scfg["sketch_size"])
    meta_dir = path_for(cfg, "metadata_dir")

    rep_path = meta_dir / "replicons.csv"
    if not rep_path.exists():
        sys.exit(f"FATAL: ไม่มี {rep_path} - ต้องรัน step03 (08 PREP) ก่อน")
    rep = pd.read_csv(rep_path, keep_default_na=False)

    # เลือก replicon ชุดเดียวกับ step05 เป๊ะ ๆ ถ้าเงื่อนไขสองที่นี้หลุดจากกัน
    # prepass จะ sketch คนละชุดกับที่ step05 ขอ แล้วมันจะไป sketch เองเงียบ ๆ
    usable = rep[rep["replicon_type"].isin(["chromosome", "plasmid"])]
    min_len = min_fragment_length(cfg)
    usable = usable[usable["length"] >= min_len].reset_index(drop=True)

    legacy = meta_dir / f"sketch_cache_k{k}_s{size}.npz"
    chunk_dir = meta_dir / f"sketch_cache_k{k}_s{size}"
    done = load_cached_ids(legacy, chunk_dir)

    # แบ่ง shard ตามไฟล์ FASTA ไม่ใช่ตาม replicon
    files = sorted(usable["source_fasta"].unique())
    mine = {f for i, f in enumerate(files) if i % args.n_shards == (args.shard - 1)}
    todo = usable[usable["source_fasta"].isin(mine) & ~usable["replicon_id"].isin(done)]

    print(f"shard {args.shard}/{args.n_shards}  k={k} size={size}")
    print(f"  replicon ที่เข้าเกณฑ์ทั้งหมด {len(usable):,}  (length >= {min_len})")
    print(f"  มี sketch อยู่แล้ว          {len(done):,}")
    print(f"  ไฟล์ FASTA ของ shard นี้    {len(mine):,} / {len(files):,}")
    print(f"  ต้อง sketch ใน shard นี้    {len(todo):,}", flush=True)
    if todo.empty:
        print("ไม่มีอะไรต้องทำ - ชุดนี้ครบแล้ว")
        return 0

    wanted: dict[str, dict[str, str]] = {}
    for row in todo.itertuples(index=False):
        wanted.setdefault(row.source_fasta, {})[row.sequence_id] = row.replicon_id

    tag = f"shard{args.shard:03d}of{args.n_shards:03d}"
    existing = len(list(chunk_dir.glob(f"{tag}_part*.npz"))) if chunk_dir.is_dir() else 0
    buf: dict[str, np.ndarray] = {}
    part, n, t0 = existing, 0, time.time()

    for fasta_path, want in wanted.items():
        for defline, seq in read_fasta(fasta_path):
            rid = want.get(defline.split()[0])
            if rid is None:
                continue
            buf[rid] = sketch(seq, k, size)
            n += 1
            if args.flush_every and len(buf) >= args.flush_every:
                flush(chunk_dir, tag, part, buf)
                part += 1
                buf = {}
            if n % 500 == 0:
                rate = n / max(time.time() - t0, 1e-9)
                left = (len(todo) - n) / rate if rate else float("nan")
                print(f"  sketched {n:,}/{len(todo):,}  "
                      f"({rate:.1f}/s, เหลือราว {left/60:.0f} นาที)", flush=True)

    if buf:
        flush(chunk_dir, tag, part, buf)

    dt = time.time() - t0
    print(f"\nเสร็จ: {n:,} sketches ใน {dt/60:.1f} นาที ({n/max(dt,1e-9):.1f}/s)")
    if n != len(todo):
        print(f"!! ขอไว้ {len(todo):,} แต่ได้ {n:,} - มี sequence_id ที่หาไม่เจอใน FASTA",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
