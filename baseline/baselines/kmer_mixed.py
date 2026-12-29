"""k-mer count caches for VARIABLE-LENGTH fragments, and a stream over them.

WHY A SECOND CACHE. features.build_features stages a rectangular
(n_fragments, frag_len) base-code buffer and counts k-mers across whole blocks
of it. That is only possible when every fragment is the same length. v3 runs
from 1 kb to 100 kb, so each fragment is counted on its own with
features.count_kmers_one - the same counter run_zou_mixed.py already uses, and
the one verified to agree with the block counter element for element, including
how both skip a window containing a non-ACGT base.

WHY uint32 AND NOT uint16. The fixed-length cache stores counts as uint16,
which is safe at 5 kb: no 5-kb fragment can contain 65,535 copies of one k-mer.
A 100 kb fragment can, for small k - 65,535 copies of one 3-mer needs 66% of
its windows, which is not a sequence anyone expects but is not ruled out by
anything either, and the failure would be a silent wraparound. uint32 costs
twice the disk and removes the question.

WHY NOT PERMUTED. prepare_features.py stores the train rows in a pre-shuffled
order (train_perm.npy) so that a sequential read of the memmap is already
shuffled. These caches keep the CSV's own order, as run_zou_mixed.py does: the
dataset tables are the join key for labels, replicon ids and lengths everywhere
else in this tree, and a second row order is one more thing to get wrong.
Shuffling happens in the stream instead.

Files written into cache/:

    kmix_{split}_k{K}{f|c}.u32        counts, (n_fragments, n_features) uint32
    kmix_{split}_k{K}{f|c}.json       {n, cols, k, canonical} - written LAST, so
                                      its presence is what marks the cache valid
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from . import data, features

DTYPE = np.uint32


def counts_path(cache: Path, split: str, k: int, canonical: bool) -> Path:
    return Path(cache) / f"kmix_{split}_k{k}{'c' if canonical else 'f'}.u32"


def build_counts(dataset_dir: Path, cache: Path, split: str, table, k: int,
                 canonical: bool, log=print) -> Path:
    """Count k-mers per fragment into a uint32 memmap, in the table's row order."""
    out = counts_path(cache, split, k, canonical)
    meta = out.with_suffix(".json")
    n_rows = len(table)
    n_cols = features.n_features(k, canonical)
    want = {"n": n_rows, "cols": n_cols, "k": k, "canonical": bool(canonical)}
    if out.exists() and meta.exists() and json.loads(meta.read_text()) == want:
        log(f"  {split} k={k}{'c' if canonical else 'f'}: cached "
            f"({out.stat().st_size / 2**30:.2f} GiB)")
        return out

    colmap = features.canonical_colmap(k) if canonical else None
    expected = table["fragment_id"].to_numpy()
    mm = np.memmap(out, dtype=DTYPE, mode="w+", shape=(n_rows, n_cols))
    t0 = time.time()
    i = -1
    for i, (name, seq) in enumerate(data.iter_fasta(Path(dataset_dir) / f"{split}.fasta")):
        if i >= n_rows:
            raise SystemExit(f"{split}: FASTA has more records than the CSV")
        # The FASTA and the CSV must be in the same order or every label below
        # is attached to the wrong sequence, and nothing downstream notices.
        if name != expected[i]:
            raise SystemExit(f"{split}: FASTA record {i} is {name}, CSV says {expected[i]}")
        codes = data.CODE_LUT[np.frombuffer(seq, dtype=np.uint8)]
        row = features.count_kmers_one(codes, k, colmap, n_cols)
        if row.max(initial=0) > np.iinfo(DTYPE).max:
            raise SystemExit(f"{split}: fragment {name} overflows {DTYPE.__name__}")
        mm[i] = row
        if (i + 1) % 20000 == 0:
            log(f"    {split} k={k}: {i + 1:,}/{n_rows:,} ({time.time() - t0:.0f}s)")
    if i + 1 != n_rows:
        raise SystemExit(f"{split}: FASTA holds {i + 1} records, CSV holds {n_rows}")
    mm.flush()
    del mm
    meta.write_text(json.dumps(want))
    log(f"  {split} k={k}{'c' if canonical else 'f'}: counted in {time.time() - t0:.0f}s "
        f"-> {out.name} ({out.stat().st_size / 2**30:.2f} GiB)")
    return out


def open_counts(cache: Path, split: str, k: int, canonical: bool, n_rows: int):
    n_cols = features.n_features(k, canonical)
    return np.memmap(counts_path(cache, split, k, canonical), dtype=DTYPE,
                     mode="r", shape=(n_rows, n_cols))


def iter_blocks(mm, block_rows: int):
    for s in range(0, mm.shape[0], block_rows):
        yield np.asarray(mm[s:s + block_rows])


def fit_tfidf(mm, block_rows: int) -> features.TfidfTransform:
    """TfidfTransform.fit, but over a uint32 memmap this module opened.

    features._iter_blocks hardcodes uint16 and derives its block size from a
    2-byte itemsize, so it cannot read these files; the arithmetic below is the
    same line for line (idf = ln(n/df) + 1, df counted over nonzero entries).
    """
    n_rows, n_cols = mm.shape
    df = np.zeros(n_cols, dtype=np.int64)
    for block in iter_blocks(mm, block_rows):
        df += (block > 0).sum(axis=0)
    return features.TfidfTransform(np.log(n_rows / np.maximum(df, 1)) + 1.0)


class CountStream:
    """Minibatches over a uint32 count memmap, optionally restricted to a subset.

    data.MemmapStream does this for the uint16 cache and shuffles whole blocks
    because an 11 GB matrix cannot be held in RAM. Here the subset path loads
    into memory (the balanced train subset of v3 is ~5 GB at k=7) and the full
    path keeps the block shuffle.
    """

    def __init__(self, mm, labels, batch_size, block_rows, subset=None,
                 transform=None, seed=0):
        self.mm = mm
        self.batch_size = batch_size
        self.block_rows = max(batch_size, block_rows)
        self.transform = transform
        self.rng = np.random.default_rng(seed)
        if subset is None:
            self.buf, self.labels, self.n = None, labels, mm.shape[0]
        else:
            self.buf = np.asarray(mm[subset])
            self.labels, self.n = labels[subset], len(subset)

    def _emit(self, X, y, order):
        for i in range(0, len(order), self.batch_size):
            sel = order[i:i + self.batch_size]
            xb = X[sel]
            yield (self.transform(xb) if self.transform else xb.astype(np.float32)), y[sel]

    def epoch(self, shuffle=True):
        if self.buf is not None:
            order = self.rng.permutation(self.n) if shuffle else np.arange(self.n)
            yield from self._emit(self.buf, self.labels, order)
            return
        starts = list(range(0, self.n, self.block_rows))
        if shuffle:
            self.rng.shuffle(starts)
        for s in starts:
            block = np.asarray(self.mm[s:s + self.block_rows])
            y = self.labels[s:s + len(block)]
            order = (self.rng.permutation(len(block)) if shuffle
                     else np.arange(len(block)))
            yield from self._emit(block, y, order)

    def forever(self):
        while True:
            yield from self.epoch(shuffle=True)
