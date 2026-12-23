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

from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from .step07_fragments import fragment_offsets, random_windows, replicon_rng
from .utils import (StageLog, get_logger, load_config, min_fragment_length, path_for,
                    report_tag, update_manifest)

SPLITS = ("train", "validation", "test")


def expected_fragment_counts(lengths, replicon_ids, cfg: dict) -> np.ndarray:
    """How many fragments step 7 will emit for each replicon - exactly.

    ``step07.random_windows`` tiles a replicon with windows drawn from an RNG
    seeded by the replicon id alone, so the count depends only on (random_seed,
    replicon_id, length) and nothing the split does. Replaying it here costs a
    few seconds and is exact; checked against the 441763 build it reproduced
    378,593 of the 378,592 fragments written, every replicon matching.

    Estimating it instead is what broke the quota. ``length // 1000`` capped at
    8 calls a 40-kb plasmid 8 fragments when the mean drawn window is 21.5 kb
    and it emits 2: on that build it was right for only 74% of replicons and
    over-counted plasmids by 1.8x (7.4 against 4.14), so the fill balanced a
    corpus that was not the one step 7 produced.
    """
    fcfg = cfg["fragments"]
    cap = int(fcfg.get("max_per_replicon", 0) or 0)
    if fcfg.get("mode") == "random_length":
        lcfg = fcfg.get("length_sampling") or {}
        lmin, lmax = int(lcfg.get("min", 1000)), int(lcfg.get("max", 100000))
        dist = str(lcfg.get("dist", "log_uniform"))
        seed = int(cfg.get("random_seed", 42))
        n = np.array([len(random_windows(int(L), replicon_rng(seed, str(r)),
                                         lmin, lmax, dist))
                      for L, r in zip(lengths, replicon_ids)], dtype=np.int64)
    else:
        fl = int(fcfg["length"])
        step = int(fcfg.get("step", fl))
        drop = bool(fcfg.get("drop_last_partial", True))
        n = np.array([len(fragment_offsets(int(L), fl, step, drop)) for L in lengths],
                     dtype=np.int64)
    return np.minimum(n, cap) if cap > 0 else n


def cluster_weight(group: pd.DataFrame, cfg: dict) -> int:
    basis = cfg["split"]["balance_by"]
    if basis == "replicon_count":
        return len(group)
    if basis == "bases":
        return int(group["length"].sum())
    return int(group["expected_fragments"].sum())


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

    # ------------------------------------------- dedup near-identical plasmids
    # Plasmid families cross genera, so holding a whole plasmid cluster in one
    # split does not isolate a lineage - it chains every assembly carrying a
    # member. At v3 scale that chaining percolated: 7,647 clusters fused into
    # one split group of 30,963 replicons over 191 genera, 33.9% of the corpus,
    # indivisible, and genus TVD(train,test) came out 0.533 against a 0.15 gate.
    #
    # Removing the near-duplicates instead leaves nothing to co-assign. But the
    # unit has to be the PAIR, not the cluster. Clusters here are single-linkage
    # components, so cluster_000469 holds 3,037 plasmids from 1,033 bp to
    # 490,750 bp across 71 genera - A links B links C with A and C nothing
    # alike. Keeping one member of that would delete the Enterobacteriaceae
    # resistance plasmids almost entirely: 3,036 of 17,562 dropped plasmids
    # came from that one cluster.
    #
    # So this is CD-HIT's actual rule: walk the plasmids longest first, keep one
    # unless it is directly linked to something already kept. The invariant is
    # the one that matters - no two kept plasmids are linked - and it holds
    # without touching anything a link does not reach. Measured: 20,149 kept
    # (56.7%) against 17,969 for whole-cluster removal, 738 of them from
    # cluster_000469 over 46 genera, and the largest split group still 0.68%.
    usable["raw_cluster_id"] = usable["cluster_id"]
    dedup = bool(cfg["split"].get("dedup_plasmids", False))
    if dedup:
        pairs_path = path_for(cfg, "reports_dir") / f"similarity_pairs{tag}.csv"
        if not pairs_path.exists():
            raise FileNotFoundError(
                f"split.dedup_plasmids needs {pairs_path}, which step 5 writes. "
                f"Run step 5 before step 6, or set dedup_plasmids: false.")
        pairs = pd.read_csv(pairs_path)
        plasmids = usable[usable["replicon_type"].eq("plasmid")]
        pl_ids = set(plasmids["replicon_id"])
        linked = pairs[pairs["linked"].astype(bool)
                       & pairs["replicon_id_a"].isin(pl_ids)
                       & pairs["replicon_id_b"].isin(pl_ids)]
        adj: dict[str, set] = defaultdict(set)
        for a, b in zip(linked["replicon_id_a"], linked["replicon_id_b"]):
            adj[a].add(b)
            adj[b].add(a)
        kept: set = set()
        removed: set = set()
        for rid in plasmids.sort_values(["length", "replicon_id"],
                                        ascending=[False, True])["replicon_id"]:
            if rid in removed:
                continue
            kept.add(rid)
            removed |= (adj[rid] - kept)
        usable = usable[usable["replicon_type"].ne("plasmid")
                        | usable["replicon_id"].isin(kept)].copy()
        logger.info("plasmid dedup: %d -> %d plasmids (%d dropped, %d linked pairs)",
                    len(pl_ids), len(kept), len(pl_ids) - len(kept), len(linked))
        slog.record("plasmid dedup", len(pl_ids), len(kept),
                    "greedy longest-first; no two kept plasmids are linked")
        # Rebuild the clusters from the links that SURVIVED dedup, instead of
        # reusing step 5's. Step 5's clusters are components of the full link
        # set, which is what chained the corpus; these are components of what
        # is left, and nothing else means the same thing:
        #   - two kept plasmids are never linked, so neither ends up co-assigned
        #     with the other, which is the whole point of deduplicating;
        #   - a kept plasmid linked to a chromosome still joins it. Calling
        #     every kept plasmid a cluster of one instead left 9 of the 724
        #     cross-type links straddling the split, which the check below
        #     caught;
        #   - chromosomes keep the components they had.
        # raw_cluster_id still holds step 5's answer, and clusters<tag>.csv is
        # untouched.
        all_linked = pairs[pairs["linked"].astype(bool)]
        alive = set(usable["replicon_id"])
        comp = {r: r for r in alive}

        def croot(x: str) -> str:
            while comp[x] != x:
                comp[x] = comp[comp[x]]
                x = comp[x]
            return x

        for a, b in zip(all_linked["replicon_id_a"], all_linked["replicon_id_b"]):
            if a in alive and b in alive:
                ra, rb = croot(a), croot(b)
                if ra != rb:
                    comp[max(ra, rb)] = min(ra, rb)
        usable["cluster_id"] = [croot(r) for r in usable["replicon_id"]]
        sizes = usable.groupby("cluster_id").size()
        logger.info("clusters rebuilt from surviving links: %d clusters, largest %d replicons",
                    int(sizes.size), int(sizes.max()))
    else:
        all_linked = None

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

        # Merge the groups set just above, NOT cluster_id. Reading cluster_id
        # here threw the deduplicated plasmids back into their clusters and
        # rebuilt the giant component: run 441763 came out with a group holding
        # 20.09% of the replicons and genus TVD 0.378. With dedup off the two
        # are the same column, so v1 and v2 are unaffected.
        for gid in usable["split_group_id"].unique():
            parent.setdefault(gid, gid)
        for _, grp in usable.groupby("assembly_accession", sort=True):
            gids = sorted(set(grp["split_group_id"]))
            for other in gids[1:]:
                union(gids[0], other)
        n_before = usable["split_group_id"].nunique()
        usable["split_group_id"] = [find(g) for g in usable["split_group_id"]]
        logger.info("keep_assembly_together: %d groups merged into %d split groups",
                    n_before, usable["split_group_id"].nunique())

    # ------------------------------------------------- describe every cluster
    usable["genus"] = usable["organism_name"].astype(str).str.split().str[0]
    usable["expected_fragments"] = expected_fragment_counts(
        usable["length"].to_numpy(), usable["replicon_id"].to_numpy(), cfg)
    logger.info("expected fragments: %d over %d replicons (%.2f per replicon)",
                int(usable["expected_fragments"].sum()), len(usable),
                float(usable["expected_fragments"].mean()))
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
            "cluster_id", "raw_cluster_id", "split_group_id", "split",
            "sequence_sha256", "source_fasta"]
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
    # The invariant the cluster check only approximates: nothing step 5 called
    # linked may sit on two sides of the split. Cheap, and it is the statement
    # the write-up actually makes.
    if all_linked is not None:
        where = dict(zip(usable["replicon_id"], usable["split"]))
        sa = all_linked["replicon_id_a"].map(where)
        sb = all_linked["replicon_id_b"].map(where)
        both = sa.notna() & sb.notna()
        straddle = int((sa[both] != sb[both]).sum())
        logger.info("linked pairs with both ends in the dataset: %d, straddling a split: %d",
                    int(both.sum()), straddle)
        if straddle:
            raise RuntimeError(f"{straddle} linked replicon pairs straddle a split")

    frag_len = min_fragment_length(cfg)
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
            "expected_fragments_chromosome": int(chrom["expected_fragments"].sum()) if len(chrom) else 0,
            "expected_fragments_plasmid": int(plas["expected_fragments"].sum()) if len(plas) else 0,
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
