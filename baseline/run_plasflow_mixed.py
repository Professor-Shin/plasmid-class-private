"""PlasFlow (Krawczyk et al., NAR 2018), retrained on the MIXED-LENGTH dataset.

run_plasflow.py trains the same three DNNs on the fixed-5-kb dataset and reads
the rectangular uint16 feature cache prepare_features.py builds. That cache
cannot exist for v3, whose fragments run from 1 kb to 100 kb, so this is its
mixed-length counterpart - the same relationship run_zou_mixed.py has to
run_zou.py, and a separate file for the same reason: results_mixed/ and
results/ must stay reproducible from the code that made them.

Three things differ from run_plasflow.py, and only three:

1. **Where the k-mers come from.** features.count_kmers_one per fragment
   through baselines/kmer_mixed.py, instead of features.count_kmers over a
   rectangular block.

2. **Counts are uint32, not uint16.** A 100 kb fragment can hold more than
   65,535 copies of a 5-mer. See kmer_mixed.py.

3. **TF-IDF is fitted on THIS cache.** features.TfidfTransform.fit reads the
   uint16 files through features._iter_blocks, which hardcodes a 2-byte
   itemsize; kmer_mixed.fit_tfidf repeats the same arithmetic over uint32. The
   idf vector is saved as tfidf_mixed_k{K}.npy so it cannot be confused with
   the fixed-length one, which was fitted on different numbers.

Everything else is unchanged: three DNNClassifiers (5-mer [20,20], 6-mer
[20,20], 7-mer [30], ReLU) on TF-IDF transformed NON-canonical counts, Adagrad
at 0.05, batch 32, 50,000 steps, averaged into a vote.

A note on what the length normalisation does here. TF-IDF L2-normalises each
row, so a fragment's length cancels out of the input the same way it does on
the fixed-length dataset - which is why there is no counts/lengthnorm pair here
as there is in run_zou_mixed.py. Zou feeds raw counts to a StandardScaler and
so does carry length; PlasFlow does not.

    python baseline/run_plasflow_mixed.py --config config_v3.yaml
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import torch
from torch import nn

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from baselines import data, features, kmer_mixed, metrics, models, train  # noqa: E402


def predict_proba(model, mm, labels, transform, block_rows, subset=None) -> np.ndarray:
    stream = kmer_mixed.CountStream(mm, labels, 512, block_rows, subset=subset,
                                    transform=transform)
    model.eval()
    out = []
    with torch.no_grad():
        for xb, _ in stream.epoch(shuffle=False):
            out.append(torch.softmax(model(torch.from_numpy(xb)), dim=1)[:, 1].numpy())
    return np.concatenate(out)


def train_one(pf, hidden, mm_train, mm_val, labels, transform, subset, eval_rows,
              block_rows, seed, log):
    train.set_seed(seed)
    stream = kmer_mixed.CountStream(mm_train, labels["train"], pf["batch_size"],
                                    block_rows, subset=subset, transform=transform,
                                    seed=seed)
    model = models.PlasFlowDNN(mm_train.shape[1], hidden)
    opt = model.optimizer(pf["learning_rate"])
    criterion = nn.CrossEntropyLoss()

    history, running, t0 = [], [], time.time()
    batches = stream.forever()
    model.train()
    for step in range(1, pf["max_steps"] + 1):
        xb, yb = next(batches)
        opt.zero_grad()
        loss = criterion(model(torch.from_numpy(xb)), torch.from_numpy(yb))
        loss.backward()
        opt.step()
        running.append(loss.item())
        if step % pf["eval_every"] == 0:
            proba = predict_proba(model, mm_val, labels["validation"], transform,
                                  block_rows, subset=eval_rows)
            y = labels["validation"][eval_rows]
            auprc = metrics.average_precision_score(y, proba) if y.sum() else float("nan")
            history.append({"step": step, "train_loss": float(np.mean(running)),
                            "val_auprc": float(auprc)})
            log(f"    step {step}/{pf['max_steps']} loss={np.mean(running):.4f} "
                f"val_auprc={auprc:.4f} ({time.time() - t0:.0f}s)")
            running = []
            model.train()
    return model, history


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=None)
    ap.add_argument("--regimes", nargs="*", default=None)
    ap.add_argument("--max-steps", type=int, help="override config (smoke tests)")
    ap.add_argument("--counts-only", action="store_true",
                    help="build the k-mer caches and stop (they are the slow part)")
    args = ap.parse_args()

    cfg = data.load_config(args.config or HERE / "config.yaml")
    pf = cfg["plasflow"]
    if args.max_steps:
        pf["max_steps"] = args.max_steps
        pf["eval_every"] = max(1, args.max_steps // 2)
    train.set_threads(pf.get("torch_threads"))
    cache, results = cfg["cache_dir"], cfg["results_dir"]
    (results / "probs").mkdir(parents=True, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731
    run_t0 = time.time()

    tables = {s: data.load_table(cfg["dataset_dir"], s) for s in data.SPLITS}
    labels = {s: tables[s]["label"].to_numpy().astype(np.int64) for s in data.SPLITS}
    ks = [spec["k"] for spec in pf["models"]]

    log(f"building non-canonical k-mer counts for k={ks}")
    for split in data.SPLITS:
        for k in ks:
            kmer_mixed.build_counts(cfg["dataset_dir"], cache, split, tables[split],
                                    k, False, log)
    if args.counts_only:
        log(f"counts only, done in {time.time() - run_t0:.0f}s")
        return

    rng = np.random.default_rng(cfg["random_seed"])
    for regime in (args.regimes or cfg["regimes"]):
        if regime == "balanced":
            subset = data.balanced_subset(labels["train"],
                                          np.random.default_rng(cfg["random_seed"]))
            eval_rows = data.balanced_subset(labels["validation"],
                                             np.random.default_rng(cfg["random_seed"]))
        else:
            subset = None
            eval_rows = np.sort(rng.choice(len(labels["validation"]),
                                           size=pf["eval_subset"], replace=False))
        n_train = len(subset) if subset is not None else len(labels["train"])
        n_pos = int(labels["train"][subset].sum()) if subset is not None \
            else int(labels["train"].sum())
        log(f"\n=== PlasFlow mixed | regime={regime} | train fragments={n_train:,} "
            f"({n_pos:,} plasmid) ===")

        probs = {"validation": [], "test": []}
        per_model, histories = {}, {}
        for spec in pf["models"]:
            k, hidden = spec["k"], list(spec["hidden"])
            n_cols = features.n_features(k, False)
            block_rows = max(1, int(cfg["block_bytes"] // (n_cols * kmer_mixed.DTYPE().itemsize)))
            mms = {s: kmer_mixed.open_counts(cache, s, k, False, len(labels[s]))
                   for s in data.SPLITS}
            idf_path = cache / f"tfidf_mixed_k{k}.npy"
            if idf_path.exists():
                transform = features.TfidfTransform.load(idf_path)
            else:
                transform = kmer_mixed.fit_tfidf(mms["train"], block_rows)
                transform.save(idf_path)
                log(f"  fitted TF-IDF on train k={k} -> {idf_path.name}")
            log(f"  model k={k} hidden={hidden} features={n_cols} "
                f"block_rows={block_rows}")
            t0 = time.time()
            model, history = train_one(pf, hidden, mms["train"], mms["validation"],
                                       labels, transform, subset, eval_rows,
                                       block_rows, cfg["random_seed"] + k, log)
            histories[f"k{k}"] = history
            for split in ("validation", "test"):
                p = predict_proba(model, mms[split], labels[split], transform, block_rows)
                np.save(results / "probs" / f"plasflow_mixed_{regime}_k{k}_{split}.npy", p)
                probs[split].append(p)
            per_model[f"k{k}"] = {
                "hidden": hidden, "n_features": n_cols,
                "train_seconds": time.time() - t0,
                "test": metrics.binary_metrics(labels["test"], probs["test"][-1]),
            }
            m = per_model[f"k{k}"]["test"]
            log(f"    k={k} test: mcc={m['mcc']:.4f} f1={m['f1']:.4f} "
                f"auprc={m['auprc']:.4f}")

        vote = {s: np.mean(probs[s], axis=0) for s in probs}
        # TF_Vote_Classifier.predict is a majority vote over the members' argmax,
        # while its reported probabilities are the average - both are kept here.
        majority = (np.mean([(p >= 0.5).astype(float) for p in probs["test"]], axis=0) >= 0.5)
        for split in vote:
            np.save(results / "probs" / f"plasflow_mixed_{regime}_vote_{split}.npy", vote[split])
        tuned = metrics.best_f1_threshold(labels["validation"], vote["validation"])
        payload = {
            "method": "PlasFlow (Krawczyk et al. 2018), retrained, mixed length",
            "regime": regime,
            "n_train_fragments": int(n_train),
            "per_model": per_model,
            "history": histories,
            "ensemble": {
                "validation": metrics.binary_metrics(labels["validation"], vote["validation"]),
                "test": metrics.binary_metrics(labels["test"], vote["test"]),
                "test_majority_vote": metrics.binary_metrics(labels["test"],
                                                             majority.astype(float)),
                "test_tuned_threshold": metrics.binary_metrics(labels["test"], vote["test"], tuned),
                "validation_tuned_threshold": float(tuned),
                "test_threshold_rule": metrics.plasflow_threshold_rule(
                    labels["test"], vote["test"], pf["threshold"]),
                "test_replicon_level": metrics.replicon_metrics(tables["test"], vote["test"]),
            },
            "total_seconds": time.time() - run_t0,
        }
        train.save_json(results / f"plasflow_mixed_{regime}.json", payload)
        t = payload["ensemble"]["test"]
        log(f"  VOTE test: mcc={t['mcc']:.4f} f1={t['f1']:.4f} precision={t['precision']:.4f} "
            f"recall={t['recall']:.4f} auprc={t['auprc']:.4f} | replicon mcc="
            f"{payload['ensemble']['test_replicon_level']['mcc']:.4f}")


if __name__ == "__main__":
    main()
