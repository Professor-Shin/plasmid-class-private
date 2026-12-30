"""Is there a cheap win in stacking ESM-2 with the refitted PlasmidHunter?

Both already have probability arrays on validation AND test, so a stack can be
fitted on validation and applied once to test with no new compute at all. The
question is only whether their errors are complementary enough to be worth it.

They are: at 0.5 on test, ESM-2 is wrong on 7,855 fragments and PlasmidHunter on
6,428, but only 2,609 are wrong for both. A logistic stack of the two reaches
0.7628 against 0.6783 for ESM-2 alone and 0.7197 for PlasmidHunter alone.

TWO ORDERS, NOT ONE. baseline/results_v3/proba_*.npy follow the row order of
dataset_v3/<split>.csv, while esm2-attention/results_v3/probs/*.npy follow the
embedding cache's own order. Neither carries ids, so each is paired with the ids
of the file that produced it and the two are then merged on fragment_id. The
assert on label agreement after the merge is what catches a wrong pairing -
fragment_id is a sequence number reused across dataset versions, so a merge
against the wrong version succeeds silently.

HONEST PROTOCOL. Every threshold and every stack coefficient is fitted on
validation; test is scored once, at the validation choice. Each model alone is
reported the same way so the stack is not flattered by a tuned operating point
the baselines did not get.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import matthews_corrcoef, average_precision_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "esm2-attention"))
from esm2 import data as esm_data

DS = ROOT / "dataset pipeline1" / "data" / "dataset_v3"
BR = ROOT / "baseline" / "results_v3"
EP = ROOT / "esm2-attention" / "results_v3" / "probs"
CACHE = ROOT / "esm2-attention" / "cache_v3"


def load(split):
    # baseline arrays follow <split>.csv row order
    base = pd.read_csv(DS / f"{split}.csv",
                       usecols=["fragment_id", "label", "replicon_id"])
    ph = np.load(BR / f"proba_plasmidhunter_refit_{split}.npy")
    assert len(ph) == len(base), (split, len(ph), len(base))
    base["ph"] = ph
    # esm arrays follow the embedding cache's own order
    es = esm_data.open_split(CACHE, split)
    e = pd.DataFrame({"fragment_id": es.fragment_id,
                      "esm": np.load(EP / f"esm2_gc_ori_balanced_ensemble_best_{split}.npy"),
                      "label_e": np.asarray(es.label, dtype=int)})
    es.close()
    df = base.merge(e, on="fragment_id", validate="one_to_one")
    assert (df["label"] == df["label_e"]).all(), f"{split}: labels disagree"
    return df.drop(columns=["label_e"])


def mcc(y, s, t=0.5):
    return float(matthews_corrcoef(y, (np.asarray(s) >= t).astype(int)))


def best_t(y, s):
    grid = np.unique(np.round(np.asarray(s), 3))
    return max((mcc(y, s, t), float(t)) for t in grid)


def rep_mcc(df, col, t=0.5):
    a = df.groupby("replicon_id").agg(label=("label", "first"), p=(col, "mean"))
    return mcc(a["label"], a["p"], t)


va, te = load("validation"), load("test")
print(f"validation {len(va):,} fragments | test {len(te):,}")

print("\n== each alone ==")
for name, col in [("ESM-2+gc+ori", "esm"), ("PlasmidHunter refit", "ph")]:
    print(f"  {name:22s} val {mcc(va.label, va[col]):.4f}  test {mcc(te.label, te[col]):.4f} "
          f"| test replicon {rep_mcc(te, col):.4f}")

print("\n== are the errors complementary? (test, at 0.5) ==")
ew = (te["esm"] >= 0.5).astype(int) != te["label"]
pw = (te["ph"] >= 0.5).astype(int) != te["label"]
print(f"  ESM-2 wrong {int(ew.sum()):,} | PH wrong {int(pw.sum()):,} | "
      f"both wrong {int((ew & pw).sum()):,} | either wrong {int((ew | pw).sum()):,}")
print(f"  of the {int(ew.sum()):,} ESM-2 gets wrong, PH is right on "
      f"{int((ew & ~pw).sum()):,} ({(ew & ~pw).sum() / max(ew.sum(), 1):.1%})")
print(f"  of the {int(pw.sum()):,} PH gets wrong, ESM-2 is right on "
      f"{int((pw & ~ew).sum()):,} ({(pw & ~ew).sum() / max(pw.sum(), 1):.1%})")
print(f"  phi(error, error) = {np.corrcoef(ew.astype(float), pw.astype(float))[0,1]:.4f}  "
      "(0 = independent, 1 = same mistakes)")

print("\n== blends: fitted on validation, applied ONCE to test ==")
rows = []
# 1. plain mean
for name, f in [("mean of the two", lambda d: (d["esm"] + d["ph"]) / 2)]:
    sv, st = f(va), f(te)
    m, t = best_t(va.label, sv)
    rows.append({"blend": name, "val@0.5": round(mcc(va.label, sv), 4),
                 "val@tuned": round(m, 4), "t": round(t, 3),
                 "test@that t": round(mcc(te.label, st, t), 4),
                 "test replicon": round(rep_mcc(te.assign(s=st), "s", t), 4)})
# 2. logistic stack on the two probabilities (and on their logits)
def logit(p):
    p = np.clip(np.asarray(p, dtype=float), 1e-6, 1 - 1e-6)
    return np.log(p / (1 - p))

for name, cols in [("logreg on probabilities", ["esm", "ph"]),
                   ("logreg on logits", ["esm", "ph"])]:
    Xv = va[cols].to_numpy()
    Xt = te[cols].to_numpy()
    if "logits" in name:
        Xv, Xt = logit(Xv), logit(Xt)
    lr = LogisticRegression(max_iter=2000).fit(Xv, va.label)
    sv, st = lr.predict_proba(Xv)[:, 1], lr.predict_proba(Xt)[:, 1]
    m, t = best_t(va.label, sv)
    rows.append({"blend": name, "val@0.5": round(mcc(va.label, sv), 4),
                 "val@tuned": round(m, 4), "t": round(t, 3),
                 "test@that t": round(mcc(te.label, st, t), 4),
                 "test replicon": round(rep_mcc(te.assign(s=st), "s", t), 4),
                 "coef": np.round(lr.coef_[0], 3).tolist()})
print(pd.DataFrame(rows).to_string(index=False))

print("\n== for reference, each alone at its own validation-tuned threshold ==")
for name, col in [("ESM-2+gc+ori", "esm"), ("PlasmidHunter refit", "ph")]:
    m, t = best_t(va.label, va[col])
    print(f"  {name:22s} val {m:.4f} @t={t:.3f} -> test {mcc(te.label, te[col], t):.4f} "
          f"| test replicon {rep_mcc(te, col, t):.4f} "
          f"| test AUPRC {average_precision_score(te.label, te[col]):.4f}")
