"""Tune and score the BLASTn-shortcut / ESM-2-fallback hybrid.

THE RULE. PLASMe puts BLASTn FIRST as an admission gate: a contig that aligns to
PLSDB above (identity, coverage) is called plasmid, and a contig that aligns to
nothing never reaches the Transformer at all, which is why its coverage on v3
test is 0.605. This inverts the second half: BLASTn stays the shortcut, but
every contig it does not claim falls through to ESM-2 instead of falling out.

    score = 1.0                       if identity >= I and coverage >= C
          = ESM-2 ensemble probability otherwise

Thresholded at 0.5 this is "aligned to PLSDB -> plasmid, else ask the model".
Coverage is 1.000 by construction, so the hybrid is comparable to ESM-2 alone
rather than to PLASMe, whose numbers are computed on 60.5% of the fragments.

WHICH ESM-2 ARRAY. predict_split.py can only rebuild the "best" ensemble, since
train_eval.py:316-323 saves `best_state` and nothing else, so the thresholds
tuned here are only valid against probs/<slug>_<regime>_ensemble_best_test.npy.
The header of every run prints which array it read; a run that mixes a
validation threshold into the "final" test array is wrong and is not detectable
from the output file, so the check is to read that line.

HONEST TUNING. (I, C) is chosen on the validation split only, and the chosen
pair is then applied once to test. ESM-2 alone is reported on both splits at
0.5 AND at its own validation-tuned threshold, because a hybrid that only moved
the operating point would beat ESM-2@0.5 without containing any information
from BLASTn, and the two have to be told apart.

Writes results_dir/hybrid_blastn_esm.json and prints the table.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "esm2-attention"))
sys.path.insert(0, str(ROOT / "baseline"))
from esm2 import data as esm_data  # noqa: E402
from baselines import metrics  # noqa: E402

IDENTITY_GRID = np.round(np.arange(0.70, 1.001, 0.01), 3)
COVERAGE_GRID = np.round(np.arange(0.05, 0.951, 0.05), 3)


def load_split(cache_dir: Path, split: str, blastn_csv: Path, probs_npy: Path):
    """Return one frame per fragment: label, replicon, ESM-2 probability, BLASTn hit.

    The join is on fragment_id, never on row order: the embedding cache is
    written in the dataset table's order and fragment_index_<split>.csv is
    written grouped by assembly, so the two agree on contents and not on order.
    """
    es = esm_data.open_split(cache_dir, split)
    proba = np.load(probs_npy)
    if len(proba) != len(es.fragment_id):
        raise SystemExit(f"FATAL: {probs_npy.name} has {len(proba):,} rows but the "
                         f"{split} cache has {len(es.fragment_id):,} fragments")
    frame = pd.DataFrame({"fragment_id": es.fragment_id,
                          "label": np.asarray(es.label, dtype=int),
                          "replicon_id": es.replicon_id,
                          "esm": proba})
    es.close()

    bl = pd.read_csv(blastn_csv, usecols=["fragment_id", "reported",
                                          "identity", "coverage"])
    merged = frame.merge(bl, on="fragment_id", how="left", validate="one_to_one")
    unmatched = int(merged["reported"].isna().sum())
    if unmatched:
        raise SystemExit(f"FATAL: {unmatched:,} of {len(merged):,} {split} fragments "
                         f"are absent from {blastn_csv.name}; the shards and the "
                         "embedding cache were built from different dataset tables")
    merged["identity"] = merged["identity"].fillna(-1.0)
    merged["coverage"] = merged["coverage"].fillna(-1.0)
    return merged


def hybrid_score(df: pd.DataFrame, identity: float, coverage: float) -> np.ndarray:
    gate = (df["identity"].to_numpy() >= identity) & (df["coverage"].to_numpy() >= coverage)
    return np.where(gate, 1.0, df["esm"].to_numpy())


def mcc_at(y: np.ndarray, score: np.ndarray, threshold: float) -> float:
    pred = (score >= threshold).astype(int)
    if len(np.unique(pred)) < 2:
        return 0.0
    from sklearn.metrics import matthews_corrcoef
    return float(matthews_corrcoef(y, pred))


def entry(name: str, df: pd.DataFrame, score: np.ndarray, threshold: float) -> dict:
    y = df["label"].to_numpy()
    out = {"model": name, "threshold": float(threshold),
           "fragment": metrics.binary_metrics(y, score, threshold),
           "replicon": metrics.replicon_metrics(df, score, threshold)}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache-dir", required=True,
                    help="esm2-attention cache_dir holding both splits' embeddings")
    ap.add_argument("--probs-dir", required=True,
                    help="esm2-attention results_dir/probs")
    ap.add_argument("--slug", default="esm2_gc_ori")
    ap.add_argument("--regime", default="full")
    ap.add_argument("--validation-blastn", required=True)
    ap.add_argument("--test-blastn", required=True)
    ap.add_argument("--out", required=True, help="JSON to write")
    args = ap.parse_args()

    cache = Path(args.cache_dir)
    probs = Path(args.probs_dir)
    log = lambda m: print(m, flush=True)  # noqa: E731

    tag = f"{args.slug}_{args.regime}_ensemble_best"
    paths = {s: probs / f"{tag}_{s}.npy" for s in ("validation", "test")}
    for s, p in paths.items():
        if not p.exists():
            raise SystemExit(f"FATAL: no {p}\n"
                             "       run esm2-attention/predict_split.py --split " + s)
    log(f"ESM-2 arrays: {paths['validation'].name} / {paths['test'].name}  "
        "(tag 'best', never 'final')")

    val = load_split(cache, "validation", Path(args.validation_blastn), paths["validation"])
    tst = load_split(cache, "test", Path(args.test_blastn), paths["test"])
    for name, df in (("validation", val), ("test", tst)):
        log(f"{name}: {len(df):,} fragments, {int(df['label'].sum()):,} plasmid "
            f"({df['label'].mean():.2%}), {int(df['reported'].sum()):,} with a "
            f"PLSDB alignment ({df['reported'].mean():.2%})")

    # ------------------------------------------------- tune on validation only --
    yv = val["label"].to_numpy()
    grid = []
    for i in IDENTITY_GRID:
        for c in COVERAGE_GRID:
            grid.append({"identity": float(i), "coverage": float(c),
                         "mcc": mcc_at(yv, hybrid_score(val, i, c), 0.5)})
    grid_df = pd.DataFrame(grid).sort_values("mcc", ascending=False)
    best = grid_df.iloc[0]
    I, C = float(best["identity"]), float(best["coverage"])
    log(f"\nbest on validation: identity >= {I:.2f}, coverage >= {C:.2f} "
        f"-> mcc {best['mcc']:.4f}")
    log("next four:\n" + grid_df.iloc[1:5].to_string(index=False))

    # ESM-2's own validation-tuned threshold, the control the hybrid has to beat.
    esm_t = metrics.best_mcc_threshold(yv, val["esm"].to_numpy())
    log(f"ESM-2 alone, best-MCC threshold on validation: {esm_t:.4f}")

    payload = {
        "esm_array_tag": tag,
        "identity": I, "coverage": C,
        "esm_tuned_threshold": float(esm_t),
        "grid_top20": grid_df.head(20).to_dict("records"),
        "splits": {},
    }
    for name, df in (("validation", val), ("test", tst)):
        rows = [
            entry("esm2_alone@0.5", df, df["esm"].to_numpy(), 0.5),
            entry("esm2_alone@val_tuned", df, df["esm"].to_numpy(), esm_t),
            entry("hybrid@val_tuned", df, hybrid_score(df, I, C), 0.5),
        ]
        payload["splits"][name] = rows
        log(f"\n=== {name}")
        for r in rows:
            f, rp = r["fragment"], r["replicon"]
            log(f"  {r['model']:22s} mcc {f['mcc']:.4f}  f1 {f['f1']:.4f}  "
                f"prec {f['precision']:.4f}  rec {f['recall']:.4f}  "
                f"auprc {f['auprc']:.4f} | replicon mcc {rp['mcc']:.4f}")

        # Where the gain comes from. The two groups have different prevalences,
        # so an MCC in one is NOT comparable with an MCC in the other - only the
        # three models inside one group are comparable with each other.
        groups = {}
        for gname, sel in (("aligned", df["reported"].to_numpy(dtype=bool)),
                           ("not_aligned", ~df["reported"].to_numpy(dtype=bool))):
            sub = df.loc[sel]
            if len(sub) == 0 or sub["label"].nunique() < 2:
                continue
            groups[gname] = [
                entry("esm2_alone@0.5", sub, sub["esm"].to_numpy(), 0.5),
                entry("esm2_alone@val_tuned", sub, sub["esm"].to_numpy(), esm_t),
                entry("hybrid@val_tuned", sub, hybrid_score(sub, I, C), 0.5),
            ]
            log(f"  -- {gname}: {len(sub):,} fragments, "
                f"{sub['label'].mean():.2%} plasmid "
                "(prevalence differs between groups; compare models, not groups)")
            for r in groups[gname]:
                f = r["fragment"]
                log(f"     {r['model']:22s} mcc {f['mcc']:.4f}  "
                    f"prec {f['precision']:.4f}  rec {f['recall']:.4f}  "
                    f"auprc {f['auprc']:.4f}")
        payload.setdefault("groups", {})[name] = groups

    dest = Path(args.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    log(f"\nwrote {dest}")


if __name__ == "__main__":
    main()
