"""Train PLASMe's transformer on our v3 sentences, with best-epoch selection.

This replaces train_pc_model.train() rather than editing it. The model itself
is still theirs - Transformer comes straight out of tools/PLASMe/trans_model.py
and every hyperparameter below matches train_pc_model.py: embed 512, 1 layer,
8 heads, forward_expansion 4, dropout 0.1, max_len 400, Adam lr 1e-3,
BCEWithLogitsLoss, batch 256, vocab = len(pc2wordsid) + 2, pad id 0.

Four deliberate deviations, all of them recorded in WORKLOG:

  1. 30 epochs. Their train() signature defaults to 30 but the __main__ they
     ship passes 5; the two disagree, so neither is "their" number.
  2. Best-epoch selection on validation MCC. Their loop prints precision and
     recall each epoch but torch.save sits AFTER the loop, so only the last
     epoch survives and no earlier epoch can be recovered. Our ESM-2 side picks
     its checkpoint on validation, so leaving PLASMe on last-epoch would tilt
     the comparison our way.
  3. Seeded. Their code seeds nothing.
  4. Validation loader is not shuffled. Theirs passes flag=True for validation,
     which shuffles it; the metrics are order-invariant so this changes no
     number, it only makes reruns identical.

Writes into --out-dir: model.pt (best epoch), last.pt, history.csv,
val_logit_best.npy, val_id.txt, summary.json.
"""
import argparse
import json
import os
import pickle
import random
import sys

import numpy as np
import torch
import torch.utils.data as Data
from sklearn.metrics import matthews_corrcoef, precision_score, recall_score
from torch import nn, optim


def load_dir(d):
    """Sentences and the fragment ids they belong to, in the same order."""
    feat = np.asarray(pickle.load(open(os.path.join(d, "sentence.feat"), "rb")))
    ids = [l.strip() for l in open(os.path.join(d, "sentence_id.list")) if l.strip()]
    if len(ids) != feat.shape[0]:
        raise SystemExit(f"{d}: {feat.shape[0]} sentences but {len(ids)} ids")
    return feat, ids


def batches(x, y, shuffle):
    ds = Data.TensorDataset(torch.from_numpy(x), torch.from_numpy(y).float())
    return Data.DataLoader(ds, batch_size=256, shuffle=shuffle, num_workers=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vec-dir", required=True, help="directory holding the five encoded sets")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--plasme-dir", required=True, help="so trans_model.py can be imported")
    ap.add_argument("--epochs", type=int, default=30)
    ap.add_argument("--seed", type=int, default=20270102)
    args = ap.parse_args()

    sys.path.insert(0, args.plasme_dir)
    from trans_model import Transformer

    random.seed(args.seed)
    np.random.seed(args.seed)
    torch.manual_seed(args.seed)
    torch.cuda.manual_seed_all(args.seed)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"device {device}", flush=True)
    if device.type == "cuda":
        print(f"gpu {torch.cuda.get_device_name(0)}", flush=True)

    os.makedirs(args.out_dir, exist_ok=True)
    v = args.vec_dir

    tr_pos, _ = load_dir(os.path.join(v, "train_pos"))
    tr_neg, _ = load_dir(os.path.join(v, "train_neg"))
    va_pos, va_pos_ids = load_dir(os.path.join(v, "val_pos"))
    va_neg, va_neg_ids = load_dir(os.path.join(v, "val_neg"))

    train_x = np.vstack((tr_pos, tr_neg))
    train_y = np.concatenate((np.ones(tr_pos.shape[0]), np.zeros(tr_neg.shape[0])))
    val_x = np.vstack((va_pos, va_neg))
    val_y = np.concatenate((np.ones(va_pos.shape[0]), np.zeros(va_neg.shape[0])))
    val_ids = va_pos_ids + va_neg_ids

    # The vocabulary is a property of the PC database, so every set's
    # pc2wordsid.dict is the same file's worth of content; read it from
    # train_pos the way their train() does, then prove the claim instead of
    # trusting it, because a mismatch here would shift every token id.
    pcs2idx = pickle.load(open(os.path.join(v, "train_pos", "pc2wordsid.dict"), "rb"))
    for other in ("train_neg", "val_pos", "val_neg", "test"):
        p = os.path.join(v, other, "pc2wordsid.dict")
        if os.path.exists(p) and pickle.load(open(p, "rb")) != pcs2idx:
            raise SystemExit(f"FATAL: {other}/pc2wordsid.dict differs from train_pos'")
    vocab = len(set(pcs2idx.keys())) + 2

    print(f"train {train_x.shape[0]} ({int(train_y.sum())} positive)  "
          f"val {val_x.shape[0]} ({int(val_y.sum())} positive)  vocab {vocab}", flush=True)

    train_loader = batches(train_x, train_y, shuffle=True)
    val_loader = batches(val_x, val_y, shuffle=False)

    model = Transformer(src_vocab_size=vocab, src_pad_idx=0, num_layers=1,
                        device=device, max_length=400, dropout=0.1).to(device)
    n_par = sum(p.numel() for p in model.parameters())
    print(f"parameters {n_par:,}", flush=True)
    optimizer = optim.Adam(model.parameters(), lr=0.001)
    loss_func = nn.BCEWithLogitsLoss()

    best = {"mcc": -2.0, "epoch": -1}
    best_state, best_logit = None, None
    hist = open(os.path.join(args.out_dir, "history.csv"), "w")
    hist.write("epoch,train_loss,val_precision,val_recall,val_mcc,val_mcc_best_t,best_t\n")

    for epoch in range(args.epochs):
        model.train()
        tot, nb = 0.0, 0
        for bx, by in train_loader:
            pred = model(bx.to(device).to(torch.int64))
            loss = loss_func(pred.squeeze(1), by.to(device))
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
            tot += float(loss)
            nb += 1

        model.eval()
        logits = []
        with torch.no_grad():
            for bx, _ in val_loader:
                out = torch.sigmoid(model(bx.to(device).to(torch.int64)).squeeze(1))
                logits.append(out.cpu().numpy())
        logit = np.concatenate(logits)
        pred = (logit > 0.5).astype(int)

        mcc = matthews_corrcoef(val_y, pred)
        prec = precision_score(val_y, pred, zero_division=0)
        rec = recall_score(val_y, pred, zero_division=0)
        # Reported, never used for selection: selection stays at 0.5 so the
        # epoch we pick is the epoch PLASMe's own threshold would pick.
        grid = np.unique(np.round(np.linspace(0.01, 0.99, 99), 2))
        mccs = [matthews_corrcoef(val_y, (logit > t).astype(int)) for t in grid]
        j = int(np.argmax(mccs))

        hist.write(f"{epoch},{tot/max(nb,1):.6f},{prec:.6f},{rec:.6f},{mcc:.6f},"
                   f"{mccs[j]:.6f},{grid[j]:.2f}\n")
        hist.flush()
        print(f"epoch {epoch:>2}  loss {tot/max(nb,1):.4f}  precision {prec:.4f}  "
              f"recall {rec:.4f}  MCC {mcc:.4f}   (best t={grid[j]:.2f} -> {mccs[j]:.4f})",
              flush=True)

        if mcc > best["mcc"]:
            best = {"mcc": float(mcc), "epoch": epoch, "precision": float(prec),
                    "recall": float(rec), "mcc_best_t": float(mccs[j]),
                    "best_t": float(grid[j])}
            # .clone() because state_dict hands back live tensors that the next
            # optimizer.step() would overwrite in place.
            best_state = {k: t.detach().cpu().clone() for k, t in model.state_dict().items()}
            best_logit = logit.copy()

    hist.close()
    torch.save(model.state_dict(), os.path.join(args.out_dir, "last.pt"))
    torch.save(best_state, os.path.join(args.out_dir, "model.pt"))
    np.save(os.path.join(args.out_dir, "val_logit_best.npy"), best_logit)
    with open(os.path.join(args.out_dir, "val_id.txt"), "w") as fh:
        fh.write("\n".join(val_ids) + "\n")
    with open(os.path.join(args.out_dir, "summary.json"), "w") as fh:
        json.dump({"best": best, "epochs": args.epochs, "seed": args.seed,
                   "vocab": vocab, "parameters": n_par,
                   "n_train": int(train_x.shape[0]), "n_val": int(val_x.shape[0]),
                   "device": str(device)}, fh, indent=2)
    print(f"\nbest epoch {best['epoch']}  val MCC {best['mcc']:.4f}  -> model.pt", flush=True)


if __name__ == "__main__":
    main()
