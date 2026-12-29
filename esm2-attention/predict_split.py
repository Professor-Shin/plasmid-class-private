"""Score a split with the checkpoints train_eval.py already wrote, and stop.

WHY THIS EXISTS. train_eval.py computes validation probabilities on its way to
the tuned threshold but saves only the test arrays (train_eval.py:467, 482-484),
so there is no way to tune anything outside the test split from what is on disk.
Re-running the training would produce them, but it would also overwrite
probs/*_test.npy and esm2_variants.csv, and every number already reported from
those files would move. This reads the checkpoints instead and writes new files.

WHICH TAG. train_eval.py:316-323 saves `best_state` only - the epoch with the
highest weighted validation AUPRC - so the ensemble this script rebuilds is the
"best" one, never "final". Anything tuned on its output must be applied to
probs/<slug>_<regime>_ensemble_best_test.npy, not to the "final" array. Mixing
the two compares thresholds across different weights.

WHAT IT REPRODUCES. train_eval.py averages the per-seed probabilities
(run_variant, train_eval.py:310-327), so this does the same: load every
checkpoint matching (regime, variant), predict, take the mean. The auxiliary
features are standardised on TRAIN statistics exactly as aux_tensors does, which
is why the train split is opened even when it is not being scored.

Writes results_dir/probs/<slug>_<regime>_ensemble_best_<split>.npy and prints
the split's own MCC at 0.5 so the run can be checked against esm2_variants.csv
when --split test is used.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from esm2 import composition, data, embed, metrics, model as model_mod  # noqa: E402
from train_eval import aux_tensors, predict  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=str(HERE / "config.yaml"))
    ap.add_argument("--split", default="validation")
    ap.add_argument("--device", default=None)
    ap.add_argument("--overwrite", action="store_true",
                    help="rewrite an output array that already exists")
    args = ap.parse_args()

    cfg = data.load_config(args.config)
    torch.set_num_threads(cfg["train"]["torch_threads"])
    results, cache = cfg["results_dir"], cfg["cache_dir"]
    ckpt_dir = results / "checkpoints"
    out_dir = results / "probs"
    out_dir.mkdir(parents=True, exist_ok=True)
    log = lambda m: print(m, flush=True)  # noqa: E731

    if not ckpt_dir.is_dir() or not any(ckpt_dir.glob("*.pt")):
        raise SystemExit(f"FATAL: no checkpoints in {ckpt_dir}. They are only written "
                         "when train.save_checkpoints is true.")

    device = embed.pick_device(args.device or cfg["train"].get("device", "cpu"))
    log(f"device: {embed.describe_device(device)}")

    # train is opened for the aux standardisation, not to be scored.
    sets = {s: data.open_split(cache, s) for s in ("train", args.split)}
    es = sets[args.split]
    log(f"{args.split}: {len(es):,} fragments, {int(es.label.sum()):,} plasmid "
        f"({es.label.mean():.2%})")

    regimes = list(cfg["train"].get("regimes") or ["default"])
    for name, blocks in cfg["variants"].items():
        slug = name.replace("+", "_")
        aux, aux_dim, _ = aux_tensors(sets, blocks)
        for regime in regimes:
            dest = out_dir / f"{slug}_{regime}_ensemble_best_{args.split}.npy"
            if dest.exists() and not args.overwrite:
                log(f"{name} [{regime}]: {dest.name} มีอยู่แล้ว ข้าม")
                continue
            ckpts = sorted(ckpt_dir.glob(f"{regime}_{slug}_seed*.pt"))
            if not ckpts:
                log(f"{name} [{regime}]: ไม่มี checkpoint ข้าม")
                continue
            probs = []
            for c in ckpts:
                blob = torch.load(c, map_location=device, weights_only=False)
                if blob["aux_dim"] != aux_dim:
                    raise SystemExit(
                        f"FATAL: {c.name} was trained with aux_dim={blob['aux_dim']} but "
                        f"the config asks for {aux_dim}. The variant blocks changed since "
                        "the checkpoint was written; retrain or fix the config.")
                net = model_mod.EsmAttentionClassifier(
                    es.hidden_size, cfg["train"]["classifier_hidden"],
                    cfg["train"]["dropout"], aux_dim=aux_dim).to(device)
                net.load_state_dict(blob["state_dict"])
                probs.append(predict(net, es, aux[args.split], device))
            mean = np.mean(probs, axis=0)
            np.save(dest, mean)
            m = metrics.binary_metrics(es.label, mean, 0.5)
            log(f"{name} [{regime}]: {len(ckpts)} seeds -> {dest.name}  "
                f"mcc {m['mcc']:.4f} f1 {m['f1']:.4f} auprc {m['auprc']:.4f}")


if __name__ == "__main__":
    main()
