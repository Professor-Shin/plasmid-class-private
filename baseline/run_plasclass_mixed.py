"""PlasClass (Pellow, Zorea & Shamir 2020), retrained on the MIXED-LENGTH dataset.

run_plasclass.py trains the same model on the fixed-5-kb dataset and reads the
rectangular uint16 feature cache prepare_features.py builds. That cache cannot
exist for v3, whose fragments run from 1 kb to 100 kb, so this is its
mixed-length counterpart - the same relationship run_zou_mixed.py has to
run_zou.py, and written as a separate file for the same reason: results_mixed/
and results/ must stay reproducible from the code that made them.

Three things differ from run_plasclass.py, and only three:

1. **Where the k-mers come from.** features.count_kmers_one per fragment
   instead of features.count_kmers over a rectangular block, through
   baselines/kmer_mixed.py.

2. **Counts are uint32, not uint16.** A 100 kb fragment can hold more than
   65,535 copies of a 3-mer; at 5 kb it cannot. See kmer_mixed.py.

3. **One length bin, for a different reason.** PlasClass trains one model per
   sequence-length bin and `plasclass._get_scale` routes by length, so the
   fixed-5-kb run trained exactly one model (the 1000 bp bin). v3 spans four of
   PlasClass's bins, and routing fragments to four models would compare a
   four-model ensemble against everything else's single model. One model is
   trained on all lengths instead, and THAT IS A DEPARTURE FROM THE PUBLISHED
   PIPELINE - it is recorded in the output JSON as `length_bins: "pooled"` so
   the table cannot quietly present it as PlasClass-as-published.

Everything else is unchanged: canonical k-mer frequencies for k = 3..7, each k
normalised to sum to one and concatenated (32 + 136 + 512 + 2080 + 8192 =
10,952 features), standardised, L2 logistic regression. The balanced regime
only, because PlasClass's own training code samples equal numbers per class.

    python baseline/run_plasclass_mixed.py --config config_v3.yaml
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from baselines import data, features, kmer_mixed, metrics, train  # noqa: E402


class Frequencies:
    """Concatenated per-k canonical frequency vectors, assembled from count memmaps."""

    def __init__(self, cache: Path, split: str, n_rows: int, ks):
        self.ks = list(ks)
        self.widths = [features.n_features(k, True) for k in self.ks]
        self.n_cols = sum(self.widths)
        self.n_rows = n_rows
        self.mms = [kmer_mixed.open_counts(cache, split, k, True, n_rows) for k in self.ks]

    def _fill(self, rows, out):
        start = 0
        for mm, width in zip(self.mms, self.widths):
            counts = np.asarray(mm[rows]).astype(np.float32)
            totals = counts.sum(axis=1, keepdims=True)
            np.maximum(totals, 1.0, out=totals)
            out[:, start:start + width] = counts / totals
            start += width

    def take(self, rows, chunk_rows=2000) -> np.ndarray:
        rows = np.asarray(rows)
        out = np.empty((len(rows), self.n_cols), dtype=np.float32)
        for i in range(0, len(rows), chunk_rows):
            self._fill(rows[i:i + chunk_rows], out[i:i + chunk_rows])
        return out

    def chunks(self, chunk_rows=2000):
        buf = np.empty((chunk_rows, self.n_cols), dtype=np.float32)
        for start in range(0, self.n_rows, chunk_rows):
            stop = min(start + chunk_rows, self.n_rows)
            view = buf[:stop - start]
            self._fill(slice(start, stop), view)
            yield view


def predict_split(clf, scaler, feats: Frequencies, chunk_rows: int) -> np.ndarray:
    out = np.empty(feats.n_rows, dtype=np.float64)
    at = 0
    for block in feats.chunks(chunk_rows):
        out[at:at + len(block)] = clf.predict_proba(scaler.transform(block))[:, 1]
        at += len(block)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=None)
    ap.add_argument("--counts-only", action="store_true",
                    help="build the k-mer caches and stop (they are the slow part)")
    args = ap.parse_args()

    cfg = data.load_config(args.config or HERE / "config.yaml")
    pc = cfg["plasclass"]
    cache, results = cfg["cache_dir"], cfg["results_dir"]
    (results / "probs").mkdir(parents=True, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    run_t0 = time.time()

    tables = {s: data.load_table(cfg["dataset_dir"], s) for s in data.SPLITS}
    labels = {s: tables[s]["label"].to_numpy().astype(np.int64) for s in data.SPLITS}

    log(f"building canonical k-mer counts for k={list(pc['ks'])}")
    for split in data.SPLITS:
        for k in pc["ks"]:
            kmer_mixed.build_counts(cfg["dataset_dir"], cache, split, tables[split],
                                    k, True, log)
    if args.counts_only:
        log(f"counts only, done in {time.time() - run_t0:.0f}s")
        return

    feats = {s: Frequencies(cache, s, len(labels[s]), pc["ks"]) for s in data.SPLITS}
    log(f"PlasClass features: k={pc['ks']} -> {feats['train'].n_cols} columns, "
        "one model over ALL lengths (see the module docstring)")

    regime = "balanced"
    subset = data.balanced_subset(labels["train"], np.random.default_rng(cfg["random_seed"]))
    y_train = labels["train"][subset]
    log(f"=== PlasClass mixed | regime={regime} | train fragments={len(subset):,} "
        f"({int(y_train.sum()):,} plasmid) ===")

    t0 = time.time()
    X = feats["train"].take(subset, pc["chunk_rows"])
    log(f"  assembled train matrix {X.shape} ({X.nbytes / 2**30:.2f} GiB) "
        f"in {time.time() - t0:.1f}s")
    scaler = StandardScaler().fit(X)
    X = scaler.transform(X, copy=False)

    t0 = time.time()
    clf = LogisticRegression(solver=pc["solver"], C=pc["C"], max_iter=pc["max_iter"])
    clf.fit(X, y_train)
    train_seconds = time.time() - t0
    log(f"  fitted {pc['solver']} in {train_seconds:.1f}s, n_iter={int(clf.n_iter_[0])}")
    del X

    probs = {}
    for split in ("validation", "test"):
        t0 = time.time()
        probs[split] = predict_split(clf, scaler, feats[split], pc["chunk_rows"])
        np.save(results / "probs" / f"plasclass_mixed_{regime}_lr_{split}.npy", probs[split])
        log(f"  predicted {split} ({len(probs[split]):,} fragments) in {time.time() - t0:.1f}s")

    tuned = metrics.best_f1_threshold(labels["validation"], probs["validation"])
    payload = {
        "method": "PlasClass (Pellow, Zorea & Shamir 2020), retrained, mixed length",
        "regime": regime,
        "length_bins": "pooled",
        "length_bins_note": ("PlasClass trains one model per length bin and routes by "
                             "length. v3 spans four of its bins; one model is trained "
                             "over all lengths so the comparison stays one model per "
                             "method. This is a departure from the published pipeline."),
        "n_train_fragments": int(len(subset)),
        "n_features": int(feats["train"].n_cols),
        "per_model": {"logreg": {"solver": pc["solver"], "C": pc["C"],
                                 "n_iter": int(clf.n_iter_[0]),
                                 "train_seconds": train_seconds,
                                 "test": metrics.binary_metrics(labels["test"], probs["test"])}},
        "ensemble": {
            "validation": metrics.binary_metrics(labels["validation"], probs["validation"]),
            "test": metrics.binary_metrics(labels["test"], probs["test"]),
            "test_tuned_threshold": metrics.binary_metrics(labels["test"], probs["test"], tuned),
            "validation_tuned_threshold": float(tuned),
            "test_replicon_level": metrics.replicon_metrics(tables["test"], probs["test"]),
        },
        "total_seconds": time.time() - run_t0,
    }
    train.save_json(results / f"plasclass_mixed_{regime}.json", payload)
    t = payload["ensemble"]["test"]
    log(f"  TEST: mcc={t['mcc']:.4f} f1={t['f1']:.4f} precision={t['precision']:.4f} "
        f"recall={t['recall']:.4f} auprc={t['auprc']:.4f} | replicon mcc="
        f"{payload['ensemble']['test_replicon_level']['mcc']:.4f}")


if __name__ == "__main__":
    main()
