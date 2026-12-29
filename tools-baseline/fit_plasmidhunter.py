"""Refit PlasmidHunter's Gaussian naive Bayes on our training split, and score.

WHAT IS REFITTED AND WHAT IS NOT. PlasmidHunter has three learned parts:

    1. database.dmnd     3.9 M reference proteins, built by the authors
    2. feature_genes     the 630,200 gene families that became the vector
    3. theta_ / var_     the Gaussian naive Bayes parameters

This refits 2 and 3 on our train split and keeps 1, exactly as the PLASMe
comparison keeps PLSDB: rebuilding the reference database would mean rebuilding
the authors' genome collection and its clustering, which is a different
experiment. Every number this writes has to be reported with that boundary
stated, or it reads as an end-to-end retrain and is not one.

WHY NO FEATURE MATRIX. A dense train matrix would be 257,267 x 630,200 bytes =
1.30 TB, and sklearn's GaussianNB wants one. It is not needed. The features are
binary (functions.list_to_df does `df[df>0] = 1`), so the fit is a pair of
per-gene counts, and the posterior is sparse in the hits:

    log N(x; mu, v) = -0.5 log(2 pi v) - (x - mu)^2 / (2 v)

so for a fragment whose hit set is H,

    log P(x | c) = SUM_j log N(0; mu_cj, v_cj)          <- one constant per class
                 + SUM_{j in H} [ log N(1; .) - log N(0; .) ]
                 = S_c + SUM_{j in H} -(1 - 2 mu_cj) / (2 v_cj)

which is exact, not an approximation, and costs O(|H|) per fragment.

VOCABULARY. Genes never seen in train are dropped. That is exact too: for such
a gene mu and v are identical in both classes, so its term cancels out of the
posterior - and it is also what the released model does with any gene outside
its own feature_genes list.

VARIANCE FLOOR. sklearn adds `var_smoothing * max_j Var(x_j)` to every variance
(GaussianNB.fit), which for binary features is at most 1e-9 * 0.25. A gene that
appears in one class and never in the other therefore gets a variance of 2.5e-10
and an enormous delta. That is not a bug introduced here: it is how the released
model is fitted, and changing it would make the two incomparable.

Writes results_dir/proba_plasmidhunter_refit_<split>.npy (in the order of
fragment_index_<split>.csv) and results_dir/plasmidhunter_refit.json.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from toolbase import cfg  # noqa: E402

VAR_SMOOTHING = 1e-9  # sklearn GaussianNB default


def read_batches(out_dir: Path, expected: set[str], allow_missing: bool):
    """Return {fragment_id: [gene, ...]} over every finished batch, and check coverage.

    19_ph_features.sh writes one directory per ARRAY TASK, not per shard, so
    there is no manifest to check against. processed.txt is what makes the run
    checkable: a fragment that hit nothing carries no line in hits.tsv.gz and is
    indistinguishable from a fragment that was never read, unless the batch says
    which fragments it saw.
    """
    hits: dict[str, list[str]] = {}
    seen: set[str] = set()
    batches = sorted((out_dir / "ph_features").glob("task_*"))
    done = 0
    for d in batches:
        if not (d / ".done").exists():
            continue
        done += 1
        for frag in (d / "processed.txt").read_text(encoding="utf-8").split():
            if frag in seen:
                raise SystemExit(f"FATAL: fragment {frag!r} appears in two batches; "
                                 f"{d.name} overlaps an earlier one")
            seen.add(frag)
        with gzip.open(d / "hits.tsv.gz", "rt", encoding="utf-8") as fh:
            for line in fh:
                frag, _, genes = line.rstrip("\n").partition("\t")
                hits[frag] = genes.split(",") if genes else []

    unknown = seen - expected
    if unknown:
        raise SystemExit(f"FATAL: {len(unknown):,} fragments in the batches are not "
                         f"in the index (first: {sorted(unknown)[:3]}); the shards "
                         "and the index came from different runs of 10_shard.sh")
    absent = expected - seen
    if absent:
        msg = (f"{len(absent):,} of {len(expected):,} fragments were never processed "
               f"({done} finished batches)")
        if not allow_missing:
            raise SystemExit(f"FATAL: {msg}\n"
                             "       Resubmit 19_ph_features.sh; it skips finished tasks.")
        print(f"WARNING: {msg}", flush=True)
    return hits, seen


def fit(train_conf, allow_missing):
    shard_dir = Path(train_conf["shard_dir"])
    index = pd.read_csv(shard_dir / "fragment_index_train.csv")
    label_of = dict(zip(index["fragment_id"], index["label"]))

    hits, _ = read_batches(Path(train_conf["out_dir"]), set(label_of), allow_missing)
    counts = [Counter(), Counter()]
    for frag, genes in hits.items():
        counts[int(label_of[frag])].update(set(genes))
    n_hit_rows = len(hits)
    # Fragments with no hit carry no line, so the class totals come from the
    # index, not from the number of lines read.
    n_class = [int((index["label"] == 0).sum()), int((index["label"] == 1).sum())]

    vocab = sorted(set(counts[0]) | set(counts[1]))
    idx = {g: i for i, g in enumerate(vocab)}
    k = len(vocab)
    theta = np.zeros((2, k))
    for c in (0, 1):
        for g, n in counts[c].items():
            theta[c, idx[g]] = n / n_class[c]
    var = theta * (1.0 - theta)
    # sklearn: epsilon_ = var_smoothing * max over features of the WHOLE sample's
    # variance, not of the per-class variance.
    p_all = np.zeros(k)
    for c in (0, 1):
        for g, n in counts[c].items():
            p_all[idx[g]] += n
    p_all /= (n_class[0] + n_class[1])
    epsilon = VAR_SMOOTHING * float(np.max(p_all * (1.0 - p_all))) if k else 0.0
    var = var + epsilon

    prior = np.array([n_class[0], n_class[1]], dtype=float)
    prior /= prior.sum()

    # S_c = SUM_j log N(0; mu_cj, v_cj), the all-zero fragment's log-likelihood.
    s_const = np.array([
        float(np.sum(-0.5 * np.log(2 * np.pi * var[c]) - theta[c] ** 2 / (2 * var[c])))
        for c in (0, 1)])
    # delta_cj = log N(1; .) - log N(0; .)
    delta = -(1.0 - 2.0 * theta) / (2.0 * var)

    model = {"vocab": vocab, "idx": idx, "theta": theta, "var": var,
             "prior": prior, "s_const": s_const, "delta": delta,
             "n_class": n_class, "epsilon": epsilon, "n_hit_rows": n_hit_rows}
    print(f"train: {sum(n_class):,} fragments ({n_class[1]:,} plasmid), "
          f"{n_hit_rows:,} with >=1 DIAMOND hit, {k:,} gene families kept "
          f"(released model uses 630,200), epsilon {epsilon:.3e}", flush=True)
    return model


def score(model, conf, split, allow_missing):
    shard_dir = Path(conf["shard_dir"])
    index = pd.read_csv(shard_dir / f"fragment_index_{split}.csv")
    row = {f: i for i, f in enumerate(index["fragment_id"])}

    hits, _ = read_batches(Path(conf["out_dir"]), set(row), allow_missing)
    logp = np.tile(np.log(model["prior"]) + model["s_const"], (len(index), 1))
    idx, delta = model["idx"], model["delta"]
    n_hit, n_known = len(hits), 0
    for frag, genes in hits.items():
        cols = [idx[g] for g in genes if g in idx]
        n_known += len(cols)
        if cols:
            logp[row[frag]] += delta[:, cols].sum(axis=1)

    m = logp.max(axis=1, keepdims=True)
    p = np.exp(logp - m)
    proba = (p / p.sum(axis=1, keepdims=True))[:, 1]
    print(f"{split}: {len(index):,} fragments, {n_hit:,} with >=1 hit, "
          f"{n_known:,} hits inside the train vocabulary", flush=True)
    return index, proba


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train-config", required=True)
    ap.add_argument("--score-config", action="append", default=[],
                    metavar="SPLIT=CONFIG",
                    help="repeatable, e.g. --score-config test=config_v3.yaml")
    ap.add_argument("--results-dir", required=True,
                    help="where the probabilities and the summary are written")
    ap.add_argument("--allow-missing-shards", action="store_true")
    args = ap.parse_args()

    _, metrics = cfg.use_baseline_metrics()
    results = Path(args.results_dir)
    results.mkdir(parents=True, exist_ok=True)

    model = fit(cfg.load_config(args.train_config), args.allow_missing_shards)
    payload = {
        "note": ("Gaussian naive Bayes and the feature vocabulary are refitted on "
                 "the v3 train split. PlasmidHunter's DIAMOND reference database "
                 "(3.9 M proteins, built by the authors) is NOT rebuilt, exactly as "
                 "the PLASMe comparison keeps PLSDB."),
        "n_features": len(model["vocab"]),
        "n_features_released": 630200,
        "n_train": model["n_class"],
        "epsilon": model["epsilon"],
        "splits": {},
    }
    for spec in args.score_config:
        split, _, path = spec.partition("=")
        conf = cfg.load_config(path)
        index, proba = score(model, conf, split, args.allow_missing_shards)
        np.save(results / f"proba_plasmidhunter_refit_{split}.npy", proba)
        y = index["label"].to_numpy()
        entry = {"fragment": metrics.binary_metrics(y, proba, 0.5),
                 "replicon": metrics.replicon_metrics(index, proba, 0.5)}
        payload["splits"][split] = entry
        f, r = entry["fragment"], entry["replicon"]
        print(f"  {split}: mcc {f['mcc']:.4f} f1 {f['f1']:.4f} prec {f['precision']:.4f} "
              f"rec {f['recall']:.4f} auprc {f['auprc']:.4f} | replicon mcc {r['mcc']:.4f}",
              flush=True)

    dest = results / "plasmidhunter_refit.json"
    dest.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"wrote {dest}", flush=True)


if __name__ == "__main__":
    main()
