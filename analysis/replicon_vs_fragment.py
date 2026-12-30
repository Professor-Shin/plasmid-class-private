"""Why do fragment-level and replicon-level rankings disagree?

On v3 test the two levels order the models differently, and the pair that
inverts hardest is PLASMe (fragment 0.7385 / replicon 0.8171) against
ESM-2+gc+ori (0.6783 / 0.9335 for the balanced-best array). Both levels use the
same fragments; the only thing between them is `metrics.replicon_metrics`, which
averages a replicon's fragment scores and thresholds the mean. Averaging cancels
errors that are INDEPENDENT across a replicon's fragments and cannot touch
errors that the whole replicon shares.

This script separates the three candidate explanations so the answer can be
defended instead of asserted:

  (a) aggregation rule - PLASMe's output is a hard 0/1, so its replicon score is
      a majority vote, while ESM-2 gets a mean of real probabilities. Re-scoring
      ESM-2 as a vote prices this.
  (b) threshold - the replicon mean is thresholded at 0.5, which need not be
      where either model's replicon score is best. The replicon-level oracle
      threshold prices this.
  (c) information - if (a) and (b) are small, the replicon ORDERING really is
      worse, which the threshold-free replicon AUPRC/AUROC shows.

Then it measures the mechanism directly: for plasmid replicons with >=3
fragments, how often is EVERY fragment wrong. An all-wrong replicon is the
signature of a correlated error, and PLASMe's first stage is an alignment to
PLSDB, which is a property of the plasmid rather than of the fragment.

Reads only prediction files that already exist; writes nothing.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import (average_precision_score, matthews_corrcoef,
                             roc_auc_score)

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "esm2-attention"))
from esm2 import data as esm_data  # noqa: E402

# All four default to v3 and have to move together - see the note at the top of
# gc_signal.py for what happens when half of them point at another version.
BASE_RESULTS = ROOT / "baseline" / os.environ.get("BASE_RESULTS", "results_v3")
ESM_RESULTS = ROOT / "esm2-attention" / os.environ.get("ESM_RESULTS", "results_v3")
ESM_CACHE = ROOT / "esm2-attention" / os.environ.get("ESM_CACHE", "cache_v3")
ESM_ARRAY = os.environ.get("ESM_ARRAY",
                           "esm2_gc_ori_balanced_ensemble_best_test.npy")
SPLIT = os.environ.get("SPLIT", "test")


def mcc_at(y, score, t=0.5) -> float:
    return float(matthews_corrcoef(y, (np.asarray(score) >= t).astype(int)))


def best_threshold(y, score) -> tuple[float, float]:
    """The replicon score's own optimum, tuned on this split - a ceiling only."""
    grid = np.unique(np.round(np.asarray(score), 4))
    m, t = max((mcc_at(y, score, t), t) for t in grid)
    return m, float(t)


def confusion(y, call) -> dict:
    y, call = np.asarray(y), np.asarray(call)
    tp = int(((call == 1) & (y == 1)).sum())
    fp = int(((call == 1) & (y == 0)).sum())
    fn = int(((call == 0) & (y == 1)).sum())
    tn = int(((call == 0) & (y == 0)).sum())
    return {"tp": tp, "fp": fp, "fn": fn, "tn": tn,
            "recall": tp / max(tp + fn, 1), "precision": tp / max(tp + fp, 1)}


def load() -> pd.DataFrame:
    probs = ESM_RESULTS / "probs" / ESM_ARRAY
    es = esm_data.open_split(ESM_CACHE, SPLIT)
    proba = np.load(probs)
    if len(proba) != len(es.fragment_id):
        raise SystemExit(f"FATAL: {probs.name} has {len(proba):,} rows but the "
                         f"{SPLIT} cache has {len(es.fragment_id):,} fragments")
    frame = pd.DataFrame({"fragment_id": es.fragment_id,
                          "label": np.asarray(es.label, dtype=int),
                          "replicon_id": es.replicon_id,
                          "esm": proba})
    es.close()

    pred = BASE_RESULTS / f"predictions_plasme_{SPLIT}.csv"
    pl = pd.read_csv(pred, usecols=["fragment_id", "length", "reported",
                                    "pred_balance"])
    df = frame.merge(pl, on="fragment_id", how="inner", validate="one_to_one")
    if len(df) != len(frame):
        raise SystemExit(f"FATAL: {len(frame) - len(df):,} of {len(frame):,} "
                         f"{SPLIT} fragments are absent from {pred.name}")
    # Policy "chromosome", the one the headline PLASMe row uses: a fragment
    # PLASMe never reported counts as a 0 call rather than being dropped.
    df["plasme"] = np.where(df["reported"].astype(bool),
                            df["pred_balance"].astype(int), 0)
    df["esm_call"] = (df["esm"] >= 0.5).astype(int)
    print(f"read {ESM_ARRAY} and {pred.name}")
    print(f"fragments {len(df):,} | plasmid {int(df['label'].sum()):,} "
          f"({df['label'].mean():.2%}) | PLASMe reported {df['reported'].mean():.2%}")
    return df


def main() -> int:
    df = load()
    y_f = df["label"].to_numpy()

    print("\n== fragment level ==")
    for name, col in [("PLASMe balance", "plasme"), ("ESM-2+gc+ori", "esm_call")]:
        c = confusion(y_f, df[col])
        print(f"  {name:15s} MCC {matthews_corrcoef(y_f, df[col]):.4f} | "
              f"recall {c['recall']:.4f} precision {c['precision']:.4f} | "
              f"TP {c['tp']:,} FP {c['fp']:,} FN {c['fn']:,} TN {c['tn']:,}")

    g = df.groupby("replicon_id")
    rep = pd.DataFrame({
        "label": g["label"].first(),
        "n": g.size(),
        "plasme_mean": g["plasme"].mean(),     # hard labels -> majority vote
        "esm_mean": g["esm"].mean(),           # real probabilities -> mean
        "esm_vote": g["esm_call"].mean(),      # ESM-2 under PLASMe's rule
        "reported_frac": g["reported"].mean(),
    })
    y = rep["label"].to_numpy()
    print(f"\nreplicons {len(rep):,} | plasmid {int(y.sum()):,} ({y.mean():.2%}) | "
          f"median fragments: plasmid {rep.loc[y == 1, 'n'].median():.0f} "
          f"chromosome {rep.loc[y == 0, 'n'].median():.0f}")

    print("\n== replicon level: rule, threshold, information ==")
    rows = []
    for name, col in [("PLASMe balance (vote)", "plasme_mean"),
                      ("ESM-2 (mean proba)", "esm_mean"),
                      ("ESM-2 (vote, PLASMe's rule)", "esm_vote")]:
        s = rep[col].to_numpy()
        m, t = best_threshold(y, s)
        rows.append({"replicon score": name, "mcc@0.5": round(mcc_at(y, s), 4),
                     "mcc@oracle": round(m, 4), "oracle_t": round(t, 3),
                     "auprc": round(average_precision_score(y, s), 4),
                     "auroc": round(roc_auc_score(y, s), 4)})
    print(pd.DataFrame(rows).to_string(index=False))

    rep["plasme_call"] = (rep["plasme_mean"] >= 0.5).astype(int)
    rep["esm_call"] = (rep["esm_mean"] >= 0.5).astype(int)
    print("\n== replicon confusion at 0.5 ==")
    for name, col in [("PLASMe", "plasme_call"), ("ESM-2", "esm_call")]:
        c = confusion(y, rep[col])
        print(f"  {name:7s} TP {c['tp']:,} FP {c['fp']:,} FN {c['fn']:,} "
              f"TN {c['tn']:,} | recall {c['recall']:.4f} "
              f"precision {c['precision']:.4f}")

    print("\n== the mechanism: plasmid replicons with >=3 fragments ==")
    multi = rep[(y == 1) & (rep["n"] >= 3)]
    print(f"   {len(multi):,} replicons; share by how many of their fragments "
          "were called plasmid")
    for name, col in [("PLASMe", "plasme_mean"), ("ESM-2", "esm_vote")]:
        f = multi[col].to_numpy()
        parts = [("=0 all wrong", (f == 0)), ("0<f<0.5", (f > 0) & (f < 0.5)),
                 ("0.5<=f<1", (f >= 0.5) & (f < 1)), ("=1 all right", f == 1)]
        print(f"  {name:7s} " + "  ".join(
            f"{lab} {int(sel.sum()):,} ({sel.mean():.1%})" for lab, sel in parts))
        missed = float(((1 - f) * multi["n"]).sum())
        whole = float(multi.loc[f == 0, "n"].sum())
        print(f"          {missed:,.0f} missed plasmid fragments here, "
              f"{whole:,.0f} ({whole / max(missed, 1):.1%}) inside replicons "
              "missed whole")

    print("\n== is 'PLSDB holds this plasmid' a per-replicon property? ==")
    f = multi["reported_frac"].to_numpy()
    print(f"  BLASTn reported none of a replicon's fragments in "
          f"{int((f == 0).sum()):,} ({(f == 0).mean():.1%}), all of them in "
          f"{int((f == 1).sum()):,} ({(f == 1).mean():.1%}), part in "
          f"{int(((f > 0) & (f < 1)).sum()):,} ({((f > 0) & (f < 1)).mean():.1%})")
    miss = rep[(y == 1) & (rep["plasme_call"] == 0)]
    hit = rep[(y == 1) & (rep["plasme_call"] == 1)]
    print(f"  plasmid replicons PLASMe misses: {len(miss):,}, BLASTn reached "
          f"{miss['reported_frac'].mean():.1%} of their fragments on average; "
          f"the {len(hit):,} it catches, {hit['reported_frac'].mean():.1%}")
    print(f"  {int((miss['reported_frac'] == 0).sum()):,} of the missed had NO "
          f"fragment reported at all; ESM-2 calls "
          f"{int(miss['esm_call'].sum()):,} of the {len(miss):,} correctly")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
