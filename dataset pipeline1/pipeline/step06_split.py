"""Step 6 - train / validation / test split at the CLUSTER level.

Splitting happens before any fragment exists. The unit is the similarity
cluster from step 5 (a cluster of one replicon is just that replicon), so:

  * every fragment of a replicon lands in exactly one split;
  * identical and near-identical parent replicons cannot straddle splits.

Quota filling is class-aware. Clusters are bucketed by the replicon types they
contain (chromosome-only / plasmid-only / mixed) and each bucket is filled
towards the 70/15/15 target independently, weighted by the number of fragments
the cluster will eventually produce. That keeps the class balance of the
splits close to the balance of the corpus without touching the corpus itself.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .utils import (StageLog, get_logger, load_config, min_fragment_length, path_for,
                    report_tag, update_manifest)

SPLITS = ("train", "validation", "test")


def cluster_weight(group: pd.DataFrame, cfg: dict) -> int:
    basis = cfg["split"]["balance_by"]
    if basis == "replicon_count":
        return len(group)
    if basis == "bases":
        return int(group["length"].sum())
    # fragment_count has to respect fragments.max_per_replicon, because step 7
    # does. Without the cap a 5-Mb chromosome counts 5,000 while it will emit
    # at most 8, so the quota is filled by length and the realised split is not
    # the planned one: measured on the v3 build, genus TVD came out 0.20 with
    # the uncapped weight and 0.17 with this one, everything else equal.
    per = group["length"] // min_fragment_length(cfg)
    cap = int((cfg.get("fragments") or {}).get("max_per_replicon", 0) or 0)
    if cap > 0:
        per = per.clip(upper=cap)
    return int(per.sum())


def run(cfg: dict | None = None) -> pd.DataFrame:
    cfg = cfg or load_config()
    logger = get_logger(cfg, "step06.split")
    slog = StageLog("step06_split")

    meta_dir = path_for(cfg, "metadata_dir")
    tag = report_tag(cfg)
    clusters = pd.read_csv(meta_dir / f"clusters{tag}.csv", keep_default_na=False)

    n_all = len(clusters)
    usable = clusters[
        (clusters["cluster_id"].astype(str).str.len() > 0)
        & clusters["replicon_type"].isin(["chromosome", "plasmid"])
    ].copy()
    slog.record("replicons available for splitting", n_all, len(usable),
                "unknown / sub-fragment-length replicons excluded")

    ratios = {
        "train": float(cfg["split"]["train_ratio"]),
        "validation": float(cfg["split"]["validation_ratio"]),
        "test": float(cfg["split"]["test_ratio"]),
    }
    total_ratio = sum(ratios.values())
    if abs(total_ratio - 1.0) > 1e-6:
        raise ValueError(f"split ratios must sum to 1.0, got {total_ratio}")

    # ------------------------------------ dedup: one plasmid per cluster
    # Plasmids move between genera, so holding a whole plasmid cluster in one
    # split does not isolate a lineage - it chains together every assembly
    # carrying a member of that family. At v3 scale (34,292 assemblies) that
    # chaining percolated: 7,647 clusters fused into a single split group of
    # 30,963 replicons spanning 191 genera, 33.9% of the corpus, which then has
    # to land in one split. genus TVD(train,test) came out 0.533 against a gate
    # of 0.15, and the GC effect size pointed the opposite way in train
    # (-0.143) from test (+0.198).
    #
    # Measured on that build, the largest component is 30,963 replicons with
    # all links, 19,532 with plasmid-plasmid links only, and 953 with
    # chromosome-chromosome links only: the plasmid links are the chain.
    #
    # Deduplicating removes the near-duplicates rather than co-assigning them.
    # With one representative per plasmid cluster there is no second copy left
    # to straddle a split, so the rule that caused the chaining is not needed.
    # The cap has to be 1: at 2 the largest group returns to 6,945 (11.9%), so
    # the percolation threshold sits between the two.
    #
    # Chromosomes are kept whole on purpose. They are inherited vertically,
    # their clusters stay inside one genus, and co-assigning them costs
    # nothing (largest group 953). Deduplicating them would drop 73% of them
    # and leave 24,885 assemblies with no chromosome at all.
    cap = cfg["split"].get("max_plasmids_per_cluster")
    if cap is not None:
        cap = int(cap)
        is_plasmid = usable["replicon_type"].eq("plasmid")
        n_before = int(is_plasmid.sum())
        # A random representative, not the longest. Longest-wins would strip the
        # small ColE1 / rolling-circle plasmids out of precisely the clusters
        # that have several members, which is the group random_length fragments
        # were introduced to keep.
        shuffled = usable[is_plasmid].sample(frac=1.0,
                                             random_state=int(cfg["random_seed"]))
        keep_ids = set(shuffled.groupby("cluster_id").head(cap)["replicon_id"])
        usable = usable[~is_plasmid | usable["replicon_id"].isin(keep_ids)].copy()
        n_after = int(usable["replicon_type"].eq("plasmid").sum())
        logger.info("plasmid dedup: %d -> %d plasmids (<=%d per cluster, %d dropped)",
                    n_before, n_after, cap, n_before - n_after)
        slog.record(f"plasmid dedup (<={cap} per cluster)", n_before, n_after,
                    "near-identical plasmids removed, not co-assigned")

    # --------------------------------------- optional: keep assemblies intact
    # The instruction's split unit is the parent replicon / cluster, so by
    # default an assembly's chromosome and its plasmids may land in different
    # splits - they are different molecules carrying different labels, so this
    # is not fragment-level leakage. Some designs prefer the stricter rule that
    # no strain contributes sequence to more than one split; that is this flag.
    usable["split_group_id"] = usable["cluster_id"]
    if bool(cfg["split"].get("keep_assembly_together", False)):
        parent: dict[str, str] = {}

        def find(x: str) -> str:
            while parent.get(x, x) != x:
                parent[x] = parent.get(parent[x], parent[x])
                x = parent[x]
            return x

        def union(a: str, b: str) -> None:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)

        for cid in usable["cluster_id"].unique():
            parent.setdefault(cid, cid)
        for _, grp in usable.groupby("assembly_accession", sort=True):
            cids = sorted(set(grp["cluster_id"]))
            for other in cids[1:]:
                union(cids[0], other)
        usable["split_group_id"] = [find(c) for c in usable["cluster_id"]]
        logger.info("keep_assembly_together: %d clusters merged into %d split groups",
                    usable["cluster_id"].nunique(), usable["split_group_id"].nunique())

    # ------------------------------------------------- describe every cluster
    usable["genus"] = usable["organism_name"].astype(str).str.split().str[0]
    rows = []
    for cid, group in usable.groupby("split_group_id", sort=True):
        types = set(group["replicon_type"])
        bucket = "mixed" if len(types) > 1 else next(iter(types))
        # One split group can span organisms, because keep_assembly_together
        # merges clusters that share an assembly. Stratification needs a single
        # key per group, so the genus carrying most of the sequence wins.
        rows.append({
            "split_group_id": cid,
            "genus": group.groupby("genus")["length"].sum().idxmax(),
            "cluster_ids": ";".join(sorted(set(group["cluster_id"]))),
            "bucket": bucket,
            "n_replicons": len(group),
            "n_chromosomes": int((group["replicon_type"] == "chromosome").sum()),
            "n_plasmids": int((group["replicon_type"] == "plasmid").sum()),
            "n_assemblies": int(group["assembly_accession"].nunique()),
            "total_bp": int(group["length"].sum()),
            "weight": cluster_weight(group, cfg),
        })
    cdf = pd.DataFrame(rows)
    logger.info("Splitting %d clusters (%d replicons) by %s",
                len(cdf), len(usable), cfg["split"]["balance_by"])

    # ------------------------------------------------------ greedy quota fill
    rng = np.random.default_rng(int(cfg["random_seed"]))
    assignment: dict[str, str] = {}

    # Without stratification the quota fill is blind to taxonomy, so a genus
    # holding a single cluster lands wholly in one split - and at a 70/15/15
    # target that split is train 70% of the time. v2 came out with 465 of 750
    # genera present in train alone and genus TVD(train,test) = 0.603 against a
    # gate of 0.15. Measured on that same split, only 7.2% of the corpus sits in
    # genera with one cluster, i.e. in genera that genuinely cannot span splits;
    # the rest of the distance was the blind fill, not a structural limit.
    strat_by = cfg["split"].get("stratify_by") or None
    if strat_by is not None and strat_by not in cdf.columns:
        raise ValueError(f"split.stratify_by={strat_by!r} is not a cluster column; "
                         f"available: {sorted(cdf.columns)}")

    # With stratify_by set, the fill runs once over the whole corpus with the
    # genus as the unit. Splitting it per bucket first halves the granularity
    # each genus has to work with - its chromosome-only groups and its mixed
    # groups get rounded to 70/15/15 independently - and that rounding is what
    # is left of the distance once the giant component is gone. Measured on the
    # v3 build: 0.1655 filling per bucket, 0.1425 filling once, with a bigger
    # test set (67,982 fragments against 67,683), the split ratios closer to
    # target (0.682/0.159/0.159), no genus in test that is absent from train,
    # and the class balance unchanged (positive rate 0.314/0.277/0.319). The
    # gate wants < 0.15, so the difference decides it.
    #
    # Without stratify_by the per-bucket fill stays exactly as it was, which is
    # what v1 and v2 were built with.
    if strat_by is not None:
        total_w = int(cdf["weight"].sum())
        quota = {s: ratios[s] * total_w for s in SPLITS}
        filled = {s: 0 for s in SPLITS}
        order = cdf.groupby(strat_by)["weight"].sum().sort_values(
            ascending=False, kind="mergesort")
        for key in order.index:
            sdf = cdf[cdf[strat_by] == key].sort_values(
                ["weight", "split_group_id"], ascending=[False, True], kind="mergesort")
            s_total = int(sdf["weight"].sum())
            s_quota = {s: ratios[s] * s_total for s in SPLITS}
            s_filled = {s: 0 for s in SPLITS}
            for row in sdf.itertuples(index=False):
                # Same rule the per-bucket fill uses: this stratum's own
                # relative deficit first, the corpus-wide one as tie-break. The
                # tie-break is what decides a genus holding a single group,
                # whose stratum deficits are all still 1.0. Dropping it and
                # going by absolute deficit sends all 306 of those to train and
                # costs 22% of the test set (55,919 fragments against 67,982)
                # to buy 0.004 of TVD.
                sd = {s: (s_quota[s] - s_filled[s]) / max(s_quota[s], 1e-9) for s in SPLITS}
                gd = {s: (quota[s] - filled[s]) / max(quota[s], 1e-9) for s in SPLITS}
                target = max(SPLITS, key=lambda s: (sd[s], gd[s], -SPLITS.index(s)))
                assignment[row.split_group_id] = target
                s_filled[target] += int(row.weight)
                filled[target] += int(row.weight)
        logger.info("stratified fill: %d strata, %d groups, weight=%d -> %s",
                    len(order), len(cdf), total_w, filled)
        cdf_iter = []
    else:
        cdf_iter = list(cdf.groupby("bucket", sort=True))

    for bucket, bdf in cdf_iter:
        bdf = bdf.sort_values("split_group_id", kind="mergesort")
        order = rng.permutation(len(bdf))
        bdf = bdf.iloc[order]
        # Largest clusters first: placing the heavy ones while all quotas are
        # still open keeps the final proportions close to the target.
        bdf = bdf.sort_values("weight", ascending=False, kind="mergesort")

        total_w = int(bdf["weight"].sum())
        quota = {s: ratios[s] * total_w for s in SPLITS}
        filled = {s: 0 for s in SPLITS}

        if strat_by is None:
            strata = [(None, bdf)]
        else:
            # Heaviest stratum first, for the same reason the heaviest cluster
            # goes first: the mass that is hardest to place should land while
            # every quota is still open.
            order = bdf.groupby(strat_by)["weight"].sum().sort_values(
                ascending=False, kind="mergesort")
            strata = [(k, bdf[bdf[strat_by] == k]) for k in order.index]

        for _key, sdf in strata:
            s_total = int(sdf["weight"].sum())
            s_quota = {s: ratios[s] * s_total for s in SPLITS}
            s_filled = {s: 0 for s in SPLITS}
            for row in sdf.itertuples(index=False):
                # Primary key - this stratum's own deficit. A genus with two or
                # more clusters therefore spreads across splits instead of
                # arriving whole, which is the entire point.
                #
                # Tie-break - the bucket-wide deficit. It is what decides a
                # single-cluster genus, whose stratum deficits are all still 1.0.
                # Without it the fixed SPLITS order would send every singleton to
                # train, which is worse for TVD than the blind fill it replaces.
                # With it they distribute towards 70/15/15 as before.
                sd = {s: (s_quota[s] - s_filled[s]) / max(s_quota[s], 1e-9) for s in SPLITS}
                gd = {s: (quota[s] - filled[s]) / max(quota[s], 1e-9) for s in SPLITS}
                target = max(SPLITS, key=lambda s: (sd[s], gd[s], -SPLITS.index(s)))
                assignment[row.split_group_id] = target
                s_filled[target] += int(row.weight)
                filled[target] += int(row.weight)
        logger.info("  bucket %-11s clusters=%4d weight=%8d strata=%s -> %s",
                    bucket, len(bdf), total_w,
                    len(strata) if strat_by else "-",
                    {s: filled[s] for s in SPLITS})

    missing = set(cdf["split_group_id"]) - set(assignment)
    if missing:
        raise RuntimeError(f"{len(missing)} split groups were never assigned, "
                           f"e.g. {sorted(missing)[:3]}")

    usable["split"] = usable["split_group_id"].map(assignment)
    cdf["split"] = cdf["split_group_id"].map(assignment)

    # -------------------------------------------------------------- outputs
    split_dir = path_for(cfg, "split_dir")
    cols = ["replicon_id", "assembly_accession", "sequence_id", "organism_name",
            "taxid", "species_taxid", "replicon_type", "label", "length",
            "cluster_id", "split_group_id", "split", "sequence_sha256", "source_fasta"]
    for s in SPLITS:
        sub = usable[usable["split"] == s][cols].sort_values("replicon_id")
        sub.to_csv(split_dir / f"{s}_replicons{tag}.csv", index=False)
        logger.info("Wrote %s (%d replicons)", split_dir / f"{s}_replicons{tag}.csv", len(sub))

    all_path = meta_dir / f"replicons_split{tag}.csv"
    usable[cols].sort_values(["split", "replicon_id"]).to_csv(all_path, index=False)
    cdf.sort_values("split_group_id").to_csv(meta_dir / f"cluster_assignments{tag}.csv", index=False)

    # ----------------------------------------------------------- leakage check
    leaks = usable.groupby("cluster_id")["split"].nunique()
    n_leaks = int((leaks > 1).sum())
    if n_leaks:
        raise RuntimeError(f"{n_leaks} clusters were assigned to more than one split")
    if int(usable.groupby("replicon_id")["split"].nunique().max()) > 1:
        raise RuntimeError("a replicon was assigned to more than one split")

    frag_len = min_fragment_length(cfg)
    usable["expected_fragments"] = usable["length"] // frag_len
    summary_rows = []
    for s in SPLITS:
        sub = usable[usable["split"] == s]
        chrom = sub[sub["replicon_type"] == "chromosome"]
        plas = sub[sub["replicon_type"] == "plasmid"]
        summary_rows.append({
            "split": s,
            "target_ratio": ratios[s],
            "clusters": int(sub["cluster_id"].nunique()),
            "split_groups": int(sub["split_group_id"].nunique()),
            "assemblies": int(sub["assembly_accession"].nunique()),
            "replicons": len(sub),
            "chromosomes": len(chrom),
            "plasmids": len(plas),
            "total_bp": int(sub["length"].sum()),
            "expected_fragments": int(sub["expected_fragments"].sum()),
            "expected_fragments_chromosome": int(chrom["length"].sum() // frag_len) if len(chrom) else 0,
            "expected_fragments_plasmid": int(plas["length"].sum() // frag_len) if len(plas) else 0,
        })
    summary = pd.DataFrame(summary_rows)
    total_frag = summary["expected_fragments"].sum()
    summary["actual_fragment_ratio"] = (summary["expected_fragments"] / max(total_frag, 1)).round(4)

    reports = path_for(cfg, "reports_dir")
    summary.to_csv(reports / f"split_summary{tag}.csv", index=False)
    logger.info("\n%s", summary.to_string(index=False))

    # The gate that stratification exists for is computed on fragments, which do
    # not exist yet. Weighting replicons by the fragments they will produce gives
    # the same quantity up to step07's per-replicon cap, so this is an ESTIMATE -
    # close enough to tell a working stratification from a broken one without
    # waiting for step09, and not a substitute for the gate itself.
    def _mix(split_name: str) -> pd.Series:
        sub = usable[usable["split"] == split_name]
        w = sub.groupby("genus")["expected_fragments"].sum()
        return w / max(w.sum(), 1)

    mix = pd.concat([_mix("train").rename("a"), _mix("test").rename("b")],
                    axis=1).fillna(0.0)
    genus_tvd = float((mix["a"] - mix["b"]).abs().sum() / 2)
    tr_only = set(usable.loc[usable["split"] == "train", "genus"])
    te_only = set(usable.loc[usable["split"] == "test", "genus"])
    logger.info("genus TVD(train,test) ~= %.3f  (ประมาณจาก expected_fragments; "
                "gate ต้องการ < 0.15) · genus train=%d test=%d ร่วม=%d · stratify_by=%s",
                genus_tvd, len(tr_only), len(te_only), len(tr_only & te_only),
                strat_by or "-")

    # Assemblies must not straddle splits either - they normally cannot,
    # because the whole assembly's replicons share cluster membership only by
    # similarity, so this is reported rather than enforced.
    asm_splits = usable.groupby("assembly_accession")["split"].nunique()
    n_asm_multi = int((asm_splits > 1).sum())
    logger.info("Assemblies whose replicons span >1 split: %d "
                "(expected: chromosome and plasmid of one assembly may cluster apart)",
                n_asm_multi)

    slog.record("replicons assigned to a split", len(usable), len(usable))
    slog.flush(cfg)
    update_manifest(cfg, "step06_split", {
        "unit": cfg["split"]["unit"],
        "ratios": ratios,
        "balance_by": cfg["split"]["balance_by"],
        "random_seed": cfg["random_seed"],
        "keep_assembly_together": bool(cfg["split"].get("keep_assembly_together", False)),
        "stratify_by": strat_by,
        "genus_tvd_train_test_estimate": round(genus_tvd, 4),
        "split_groups": int(usable["split_group_id"].nunique()),
        "clusters_assigned": int(usable["cluster_id"].nunique()),
        "replicons_assigned": int(len(usable)),
        "clusters_spanning_multiple_splits": n_leaks,
        "assemblies_spanning_multiple_splits": n_asm_multi,
        "per_split": summary.to_dict("records"),
    })
    return usable


if __name__ == "__main__":
    run()
