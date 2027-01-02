"""Compare PLASMe retrained on our v3 split against the shipped PLASMe.

The two are not scored the same way by default, so this script forces them onto
one footing:

  * Coverage. Stock PLASMe leaves a fragment unreported when BLASTn finds it
    nothing; the retrained model leaves one out when ntseq2vector() found its
    proteins no protein cluster. Both gaps are filled the same way - the
    project's standing policy, score 0.0, i.e. chromosome - and both counted.
  * Aggregation. Replicon scores come from baseline/baselines/metrics.py
    replicon_metrics(), the same mean-then-threshold rule every other tool in
    the thesis is scored with, rather than a rule invented here.
  * Thresholds. Stock PLASMe ships three hard-label policies and has no dial;
    the retrained model emits a probability, so it is reported at 0.5 AND at
    the threshold picked on VALIDATION - never on test.

Prints only; writes nothing.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd


def load_retrained(pred_path, table):
    """Retrained scores aligned to `table`, with unreported fragments at 0.0."""
    p = pd.read_csv(pred_path, sep="\t", header=None,
                    names=["fragment_id", "pred", "logit"])
    dup = p["fragment_id"].duplicated().sum()
    if dup:
        raise SystemExit(f"{pred_path}: {dup} duplicated fragment ids")
    s = table[["fragment_id"]].merge(p, on="fragment_id", how="left")
    missing = int(s["logit"].isna().sum())
    return s["logit"].fillna(0.0).to_numpy(), missing


def show(name, frag, rep, missing, n):
    print(f"\n{name}")
    print(f"  unreported {missing} of {n} ({100*missing/n:.2f}%) -> scored chromosome")
    for lvl, m in (("fragment", frag), ("replicon", rep)):
        print(f"  {lvl:9s} MCC {m['mcc']:.4f}  F1 {m['f1']:.4f}  "
              f"precision {m['precision']:.4f}  recall {m['recall']:.4f}  "
              f"tp {m['tp']} fp {m['fp']} fn {m['fn']} tn {m['tn']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", default=os.environ.get("PROJECT", "."))
    ap.add_argument("--model-dir", default=None)
    ap.add_argument("--stock", default=None)
    args = ap.parse_args()

    proj = args.project
    sys.path.insert(0, os.path.join(proj, "baseline"))
    from baselines.metrics import binary_metrics, replicon_metrics

    data = os.path.join(proj, "dataset pipeline1", "data", "dataset_v3")
    model_dir = args.model_dir or os.path.join(proj, "baseline", "plasme_arch", "model_v3")
    stock_p = args.stock or os.path.join(proj, "baseline", "results_v3",
                                         "predictions_plasme_test.csv")

    test = pd.read_csv(os.path.join(data, "test.csv"),
                       usecols=["fragment_id", "replicon_id", "label", "length"])
    n = len(test)
    y = test["label"].to_numpy()
    print(f"test {n} fragments, {int(y.sum())} plasmid ({100*y.mean():.2f}%), "
          f"{test['replicon_id'].nunique()} replicons")

    # ---- stock, all three shipped policies -------------------------------
    stock = pd.read_csv(stock_p)
    stock = test[["fragment_id"]].merge(stock, on="fragment_id", how="left",
                                        suffixes=("", "_s"))
    if len(stock) != n:
        raise SystemExit(f"stock table joined to {len(stock)} rows, expected {n}")
    unreported = int((~stock["reported"].fillna(False).astype(bool)).sum())
    for pol in ("pred_high_sensitivity", "pred_balance", "pred_high_precision"):
        score = stock[pol].fillna(0).to_numpy().astype(float)
        show(f"stock PLASMe / {pol}",
             binary_metrics(y, score, 0.5),
             replicon_metrics(test, score, 0.5),
             unreported, n)

    # ---- retrained -------------------------------------------------------
    pred_p = os.path.join(model_dir, "test.pred.tsv")
    if not os.path.exists(pred_p):
        print(f"\n(no {pred_p} yet - retrained half skipped)")
        return
    score, missing = load_retrained(pred_p, test)

    # Threshold tuned on validation, never on test.
    tuned = None
    val_parts = []
    for part, lab in (("val_pos", 1), ("val_neg", 0)):
        fp = os.path.join(model_dir, f"{part}.pred.tsv")
        if os.path.exists(fp):
            v = pd.read_csv(fp, sep="\t", header=None,
                            names=["fragment_id", "pred", "logit"])
            v["label"] = lab
            val_parts.append(v)
    if val_parts:
        val = pd.read_csv(os.path.join(data, "validation.csv"),
                          usecols=["fragment_id", "label"])
        vp = val[["fragment_id"]].merge(pd.concat(val_parts), on="fragment_id", how="left")
        vy = val["label"].to_numpy()
        vs = vp["logit"].fillna(0.0).to_numpy()
        grid = np.unique(np.round(np.linspace(0.01, 0.99, 99), 2))
        mccs = [binary_metrics(vy, vs, t)["mcc"] for t in grid]
        tuned = float(grid[int(np.argmax(mccs))])
        print(f"\nvalidation-tuned threshold {tuned:.2f} "
              f"(validation MCC {max(mccs):.4f}, {len(val)} fragments, "
              f"{int(vp['logit'].isna().sum())} unreported)")

    for t in [0.5] + ([tuned] if tuned is not None and tuned != 0.5 else []):
        show(f"retrained PLASMe / threshold {t:.2f}",
             binary_metrics(y, score, t),
             replicon_metrics(test, score, t),
             missing, n)

    m5 = binary_metrics(y, score, 0.5)
    print(f"\nretrained ranking quality, threshold-free: "
          f"AUROC {m5['auroc']:.4f}  AUPRC {m5['auprc']:.4f}")


if __name__ == "__main__":
    main()
