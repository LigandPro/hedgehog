"""Independent reproducible validation benchmark: scaffold splits, baselines, enrichment, and shuffle stability."""

from __future__ import annotations

import json
import math
import random
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from hedgehog.funnelkit import __version__
from hedgehog.funnelkit.compare import (
    _evaluate_cached_against_policy,
    _precompute_features,
)
from hedgehog.funnelkit.engine import load_input_records
from hedgehog.funnelkit.identity import validate_ids
from hedgehog.funnelkit.lilly_compat import resolve_lilly_backend
from hedgehog.funnelkit.presets import resolve_policy
from hedgehog.funnelkit.selection import (
    assign_clusters_and_novelty,
    compute_strategy_scores,
    select_pareto_shortlist,
    select_strategy_shortlist,
)
from hedgehog.funnelkit.settings import FunnelKitSettings, load_settings
from hedgehog.funnelkit.stock import StockCatalogIndex

DEFAULT_BENCHMARK_METHODS: tuple[str, ...] = (
    "random",
    "baseline:qed",
    "baseline:sa",
    "baseline:qed_sa",
    "funnelkit:balanced",
    "funnelkit:lead-like",
    "funnelkit:complex-oral",
    "funnelkit:cns",
    "funnelkit:diversity-exploration",
    "funnelkit:portfolio",
    "funnelkit:pareto",
)


def _parse_binary_label(val: Any) -> int:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        raise ValueError("Missing binary activity label")
    s = str(val).strip().lower()
    if s in {"1", "1.0", "true", "yes", "active", "pos", "positive"}:
        return 1
    if s in {"0", "0.0", "false", "no", "inactive", "decoy", "neg", "negative"}:
        return 0
    try:
        return 1 if float(s) > 0 else 0
    except ValueError as exc:
        raise ValueError(f"Unrecognized binary label: {val!r}") from exc


def load_labeled_benchmark_records(
    *,
    mols_path: str | Path | None = None,
    label_col: str | None = None,
    actives_path: str | Path | None = None,
    inactives_path: str | Path | None = None,
) -> list[dict[str, Any]]:
    """Load labeled active (1) and inactive/background (0) records from one file or two separate files."""
    if actives_path and inactives_path:
        act = load_input_records(actives_path, default_model="active")
        inact = load_input_records(inactives_path, default_model="inactive")
        records: list[dict[str, Any]] = []
        seen_ids: set[str] = set()
        for lbl, group, prefix in ((1, act, "act"), (0, inact, "inact")):
            for r in group:
                mid = str(r["mol_idx"])
                if mid in seen_ids:
                    mid = f"{prefix}_{mid}"
                seen_ids.add(mid)
                records.append({**r, "mol_idx": mid, "is_active": lbl})
        validate_ids(r["mol_idx"] for r in records)
        return records

    if not mols_path:
        raise ValueError(
            "Pass either --mols <labeled.csv> or both --actives and --inactives."
        )
    p = Path(mols_path).expanduser().resolve()
    sep = "\t" if p.suffix.lower() == ".tsv" else ","
    raw_df = pd.read_csv(p, sep=sep, keep_default_na=False, dtype=str)
    lower_cols = {c.lower(): c for c in raw_df.columns}
    chosen_lbl = None
    if label_col:
        chosen_lbl = lower_cols.get(label_col.lower(), label_col)
        if chosen_lbl not in raw_df.columns:
            raise ValueError(
                f"Label column {label_col!r} not found in {list(raw_df.columns)}"
            )
    else:
        for cand in ("active", "is_active", "label", "class", "y", "p_np", "target"):
            if cand in lower_cols:
                chosen_lbl = lower_cols[cand]
                break
    if chosen_lbl is None:
        raise ValueError(
            f"Could not infer binary label column from {list(raw_df.columns)}; pass --label-col."
        )

    base_records = load_input_records(p)
    out: list[dict[str, Any]] = []
    for rec, raw_val in zip(base_records, raw_df[chosen_lbl].tolist()):
        out.append({**rec, "is_active": _parse_binary_label(raw_val)})
    validate_ids(r["mol_idx"] for r in out)
    return out


def compute_auroc(labels: list[int], scores: list[float]) -> float | None:
    """Compute exact Mann-Whitney U / AUROC (None if single class)."""
    n_pos = sum(1 for y in labels if y == 1)
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return None
    order = sorted(range(len(scores)), key=lambda i: scores[i])
    ranks = [0.0] * len(scores)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and scores[order[j + 1]] == scores[order[i]]:
            j += 1
        avg_rank = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_rank
        i = j + 1
    pos_rank_sum = sum(ranks[idx] for idx, y in enumerate(labels) if y == 1)
    auc = (pos_rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
    return round(float(auc), 4)


def compute_bedroc(
    labels: list[int], scores: list[float], alpha: float = 20.0
) -> float | None:
    """Compute Truchon & Bayly BEDROC(alpha) early-recognition metric in [0, 1]."""
    n = len(labels)
    n_pos = sum(1 for y in labels if y == 1)
    if n == 0 or n_pos == 0 or n_pos == n:
        return None
    order = sorted(range(n), key=lambda i: scores[i], reverse=True)
    ra = n_pos / n
    sum_exp = 0.0
    for rank_idx, idx in enumerate(order):
        if labels[idx] == 1:
            sum_exp += math.exp(-alpha * (rank_idx + 1) / n)
    denom = (n_pos / n) * ((1.0 - math.exp(-alpha)) / (math.exp(alpha / n) - 1.0))
    if denom <= 0:
        return None
    rie = sum_exp / denom
    rie_min = (1.0 - math.exp(alpha * ra)) / (ra * (1.0 - math.exp(alpha)))
    rie_max = (1.0 - math.exp(-alpha * ra)) / (ra * (1.0 - math.exp(-alpha)))
    if abs(rie_max - rie_min) < 1e-12:
        return 0.5
    bedroc = (rie - rie_min) / (rie_max - rie_min)
    return round(max(0.0, min(1.0, float(bedroc))), 4)


def _make_scaffold_folds(df: pd.DataFrame, n_folds: int = 5) -> list[list[int]]:
    """Partition row indices into balanced Murcko-scaffold-disjoint folds."""
    scaf_groups: dict[str, list[int]] = defaultdict(list)
    for idx, row in df.iterrows():
        raw = row.get("murcko_smiles")
        key = (
            str(raw).strip()
            if (raw is not None and pd.notna(raw) and str(raw).strip())
            else f"ACYCLIC_{row['mol_idx']}"
        )
        scaf_groups[key].append(idx)
    ordered_groups = sorted(
        scaf_groups.items(),
        key=lambda kv: (-len(kv[1]), kv[0]),
    )
    eff_folds = max(2, min(n_folds, len(ordered_groups)))
    folds: list[list[int]] = [[] for _ in range(eff_folds)]
    fold_pos = [0] * eff_folds
    fold_tot = [0] * eff_folds
    for _scaf, idxs in ordered_groups:
        grp_pos = int(df.loc[idxs, "is_active"].sum())
        target = min(range(eff_folds), key=lambda f: (fold_pos[f], fold_tot[f], f))
        folds[target].extend(idxs)
        fold_pos[target] += grp_pos
        fold_tot[target] += len(idxs)
    return [f for f in folds if f]


def _rank_scores_for_method(pool: pd.DataFrame, method: str) -> pd.Series:
    if method == "baseline:qed":
        return pool["qed"].fillna(0.0).astype(float)
    if method == "baseline:sa":
        return (10.0 - pool["sa_score"].fillna(10.0).astype(float)) / 10.0
    if method == "baseline:qed_sa":
        qed = pool["qed"].fillna(0.0).astype(float)
        sa = ((6.5 - pool["sa_score"].fillna(6.5).astype(float)) / 4.5).clip(0.0, 1.0)
        return 0.5 * qed + 0.5 * sa
    if method.startswith("funnelkit:"):
        sub = method.split(":", 1)[1]
        col_map = {
            "balanced": "score_balanced",
            "lead-like": "score_lead_like",
            "complex-oral": "score_complex_oral",
            "cns": "score_cns",
            "synthetic-accessibility": "score_synthetic",
            "diversity-exploration": "score_diversity",
        }
        if sub in col_map and col_map[sub] in pool.columns:
            return pool[col_map[sub]].fillna(0.0).astype(float)
    return pool["composite_score"].fillna(0.0).astype(float)


def _select_top_k_ids(
    df: pd.DataFrame,
    method: str,
    *,
    top_k: int,
    max_per_scaffold: int,
    max_per_cluster: int,
    tanimoto_radius: float,
    route: str,
    rng: random.Random,
) -> list[str]:
    """Select top-K mol_idx list for a benchmark method."""
    if method == "random":
        pool_ids = df["mol_idx"].astype(str).tolist()
        return rng.sample(pool_ids, min(top_k, len(pool_ids)))

    if method.startswith("baseline:"):
        tmp = df.copy()
        tmp["_bench_score"] = _rank_scores_for_method(tmp, method)
        ordered = tmp.sort_values(
            ["_bench_score", "mol_idx"], ascending=[False, True], kind="mergesort"
        )
        return ordered.head(top_k)["mol_idx"].astype(str).tolist()

    surv = df[df["survived"].astype(bool)].copy()
    if surv.empty:
        return []
    sub = method.split(":", 1)[1]
    if sub == "pareto":
        sel = select_pareto_shortlist(
            surv,
            n_select=min(top_k, len(surv)),
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            tanimoto_radius=tanimoto_radius,
            only_survived=False,
            route=route,
        )
        return sel["mol_idx"].astype(str).tolist()

    sel = select_strategy_shortlist(
        surv,
        strategy=sub,
        n_select=min(top_k, len(surv)),
        max_per_scaffold=max_per_scaffold,
        max_per_cluster=max_per_cluster,
        tanimoto_radius=tanimoto_radius,
        only_survived=False,
        route=route,
    )
    return sel["mol_idx"].astype(str).tolist()


def _evaluate_selection_metrics(
    df: pd.DataFrame,
    selected_ids: list[str],
    *,
    top_k: int,
) -> dict[str, float | int]:
    n_total = len(df)
    n_actives = int(df["is_active"].sum())
    base_rate = n_actives / max(1, n_total)
    id_to_row = df.set_index("mol_idx")
    valid_sel = [mid for mid in selected_ids if mid in id_to_row.index]
    k_eff = len(valid_sel)
    hits = int(id_to_row.loc[valid_sel, "is_active"].sum()) if k_eff else 0
    hit_rate = hits / max(1, k_eff)
    ef = (hit_rate / base_rate) if base_rate > 0 else 0.0
    recall = hits / max(1, n_actives)

    active_df = df[df["is_active"] == 1]
    total_active_scafs = int(
        active_df["murcko_smiles"].fillna("ACYCLIC").replace("", "ACYCLIC").nunique()
    )
    if k_eff and hits > 0:
        sel_act = id_to_row.loc[valid_sel]
        sel_act = sel_act[sel_act["is_active"] == 1]
        rec_scafs = int(
            sel_act["murcko_smiles"].fillna("ACYCLIC").replace("", "ACYCLIC").nunique()
        )
    else:
        rec_scafs = 0
    return {
        "k_selected": k_eff,
        "actives_found": hits,
        "recall_at_k": round(recall, 4),
        "ef_at_k": round(ef, 4),
        "active_scaffolds_at_k": rec_scafs,
        "active_scaffold_recall_at_k": round(rec_scafs / max(1, total_active_scafs), 4),
    }


def _mean_pairwise_jaccard(sets: list[set[str]]) -> float:
    if len(sets) <= 1:
        return 1.0
    vals: list[float] = []
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            union = sets[i] | sets[j]
            vals.append((len(sets[i] & sets[j]) / len(union)) if union else 1.0)
    return round(float(np.mean(vals)), 4) if vals else 1.0


def run_validation_benchmark(
    *,
    mols_path: str | Path | None = None,
    label_col: str | None = None,
    actives_path: str | Path | None = None,
    inactives_path: str | Path | None = None,
    preset_name: str = "auto",
    policy_path: str | Path | None = None,
    modality: str | None = None,
    route: str | None = None,
    stage: str | None = None,
    assay: str | None = None,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    top_k: int | None = None,
    top_fraction: float = 0.05,
    max_per_scaffold: int = 2,
    max_per_cluster: int = 2,
    tanimoto_radius: float = 0.35,
    n_folds: int = 5,
    n_repeats: int = 20,
    seed: int = 42,
    methods: list[str] | None = None,
    lilly_backend: str = "auto",
    standalone: bool = True,
    stock_dir: str | Path | None = None,
    site_config: str | Path | None = None,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Run reproducible validation benchmark with scaffold splits, baselines, and shuffle stability."""
    records = load_labeled_benchmark_records(
        mols_path=mols_path,
        label_col=label_col,
        actives_path=actives_path,
        inactives_path=inactives_path,
    )
    n_total = len(records)
    n_actives = sum(1 for r in records if r["is_active"] == 1)
    n_inactives = n_total - n_actives
    if n_actives == 0 or n_inactives == 0:
        raise ValueError(
            f"Benchmark requires both actives and inactives (got actives={n_actives}, inactives={n_inactives})."
        )

    policy = resolve_policy(
        preset_name=preset_name,
        policy_path=policy_path,
        modality=modality,
        route=route,
        stage=stage,
        assay=assay,
        allow_warheads=allow_warheads,
        exempt_smarts=exempt_smarts,
        probe_smiles=[r["smiles_raw"] for r in records],
    )
    settings = FunnelKitSettings() if standalone else load_settings(site_config)
    inventory = None if standalone else settings.resolve_stock_dir(stock_dir)
    prices = None if standalone else settings.resolve_buyables_sqlite()
    stock_index = StockCatalogIndex(stock_dir=inventory, buyables_sqlite=prices).load()
    eff_lilly = resolve_lilly_backend(lilly_backend)

    cache = _precompute_features(
        records, base_policy=policy, eff_lilly=eff_lilly, stock_index=stock_index
    )
    full_df, _meta = _evaluate_cached_against_policy(
        cache, policy, deduplicate=False, tanimoto_radius=tanimoto_radius
    )
    label_map = {r["mol_idx"]: r["is_active"] for r in records}
    full_df["is_active"] = full_df["mol_idx"].map(label_map).astype(int)
    full_df = assign_clusters_and_novelty(full_df, tanimoto_radius=tanimoto_radius)
    full_df = compute_strategy_scores(full_df, route=policy.route)

    act_mask = full_df["is_active"] == 1
    inact_mask = full_df["is_active"] == 0
    act_surv = int(full_df.loc[act_mask, "survived"].astype(bool).sum())
    inact_surv = int(full_df.loc[inact_mask, "survived"].astype(bool).sum())
    act_surv_rate = act_surv / max(1, n_actives)
    inact_surv_rate = inact_surv / max(1, n_inactives)
    filter_enrichment = (
        round(act_surv_rate / inact_surv_rate, 4) if inact_surv_rate > 0 else None
    )

    eff_top_k = (
        top_k
        if (top_k is not None and top_k > 0)
        else max(1, int(round(n_total * top_fraction)))
    )
    eff_top_k = min(eff_top_k, n_total)
    method_list = list(methods) if methods else list(DEFAULT_BENCHMARK_METHODS)

    rng_null = random.Random(seed)
    null_repeats = max(200, n_repeats * 10)
    null_hits_dist: list[int] = []
    all_ids = full_df["mol_idx"].astype(str).tolist()
    active_id_set = set(full_df.loc[act_mask, "mol_idx"].astype(str).tolist())
    for _ in range(null_repeats):
        picked = rng_null.sample(all_ids, eff_top_k)
        null_hits_dist.append(sum(1 for mid in picked if mid in active_id_set))

    full_results: list[dict[str, Any]] = []
    rng_shuf = random.Random(seed + 1000)
    shuffle_orders = [list(range(n_total)) for _ in range(max(1, n_repeats))]
    for ord_idx in range(1, len(shuffle_orders)):
        rng_shuf.shuffle(shuffle_orders[ord_idx])

    need_funnelkit = any(m.startswith("funnelkit:") for m in method_list)
    shuffled_raw_frames: list[pd.DataFrame] = []
    shuffled_fk_frames: list[pd.DataFrame] = []
    for order in shuffle_orders:
        raw_shuf = full_df.iloc[order].reset_index(drop=True)
        shuffled_raw_frames.append(raw_shuf)
        if need_funnelkit:
            fk_shuf = assign_clusters_and_novelty(
                raw_shuf, tanimoto_radius=tanimoto_radius
            )
            fk_shuf = compute_strategy_scores(fk_shuf, route=policy.route)
            shuffled_fk_frames.append(fk_shuf)

    for m_name in method_list:
        rep_ef: list[float] = []
        rep_rec: list[float] = []
        rep_scaf: list[float] = []
        rep_hits: list[int] = []
        rep_sets: list[set[str]] = []

        frames = (
            shuffled_fk_frames
            if m_name.startswith("funnelkit:")
            else shuffled_raw_frames
        )
        for r_idx, shuf_df in enumerate(frames):
            sel_ids = _select_top_k_ids(
                shuf_df,
                m_name,
                top_k=eff_top_k,
                max_per_scaffold=max_per_scaffold,
                max_per_cluster=max_per_cluster,
                tanimoto_radius=tanimoto_radius,
                route=policy.route,
                rng=random.Random(seed + r_idx * 31),
            )
            met = _evaluate_selection_metrics(shuf_df, sel_ids, top_k=eff_top_k)
            rep_ef.append(float(met["ef_at_k"]))
            rep_rec.append(float(met["recall_at_k"]))
            rep_scaf.append(float(met["active_scaffolds_at_k"]))
            rep_hits.append(int(met["actives_found"]))
            rep_sets.append(set(sel_ids))

        if m_name == "random":
            auroc_val = 0.5
            bedroc_val = None
        else:
            if m_name.startswith("funnelkit:"):
                if m_name == "funnelkit:pareto":
                    surv_sub = full_df[full_df["survived"].astype(bool)].copy()
                    if not surv_sub.empty:
                        p_sel = select_pareto_shortlist(
                            surv_sub,
                            n_select=len(surv_sub),
                            max_per_scaffold=0,
                            max_per_cluster=0,
                            tanimoto_radius=tanimoto_radius,
                            only_survived=False,
                            route=policy.route,
                        )
                        rank_score_map = {
                            str(r["mol_idx"]): 1.0
                            - (int(r["selection_rank"]) - 1) / max(1, len(p_sel))
                            for _, r in p_sel.iterrows()
                        }
                        score_vec = [
                            rank_score_map.get(str(mid), -1.0)
                            for mid in full_df["mol_idx"]
                        ]
                    else:
                        score_vec = [0.0] * len(full_df)
                elif m_name == "funnelkit:portfolio":
                    surv_sub = full_df[full_df["survived"].astype(bool)].copy()
                    if not surv_sub.empty:
                        p_sel = select_strategy_shortlist(
                            surv_sub,
                            strategy="portfolio",
                            n_select=len(surv_sub),
                            max_per_scaffold=0,
                            max_per_cluster=0,
                            tanimoto_radius=tanimoto_radius,
                            only_survived=False,
                            route=policy.route,
                        )
                        rank_score_map = {
                            str(r["mol_idx"]): 1.0
                            - (int(r["selection_rank"]) - 1) / max(1, len(p_sel))
                            for _, r in p_sel.iterrows()
                        }
                        score_vec = [
                            rank_score_map.get(str(mid), -1.0)
                            for mid in full_df["mol_idx"]
                        ]
                    else:
                        score_vec = [0.0] * len(full_df)
                else:
                    raw_s = _rank_scores_for_method(full_df, m_name).tolist()
                    score_vec = [
                        s if bool(ok) else (s - 2.0)
                        for s, ok in zip(
                            raw_s, full_df["survived"].astype(bool).tolist()
                        )
                    ]
            else:
                score_vec = _rank_scores_for_method(full_df, m_name).tolist()
            labels_vec = full_df["is_active"].tolist()
            auroc_val = compute_auroc(labels_vec, score_vec)
            bedroc_val = compute_bedroc(labels_vec, score_vec, alpha=20.0)

        mean_hits = float(np.mean(rep_hits))
        p_emp = (sum(1 for h in null_hits_dist if h >= mean_hits) + 1) / (
            len(null_hits_dist) + 1
        )
        full_results.append(
            {
                "method": m_name,
                "top_k": eff_top_k,
                "actives_found_mean": round(mean_hits, 2),
                "actives_found_sd": round(float(np.std(rep_hits)), 2),
                "recall_at_k_mean": round(float(np.mean(rep_rec)), 4),
                "recall_at_k_sd": round(float(np.std(rep_rec)), 4),
                "ef_at_k_mean": round(float(np.mean(rep_ef)), 4),
                "ef_at_k_sd": round(float(np.std(rep_ef)), 4),
                "active_scaffolds_at_k_mean": round(float(np.mean(rep_scaf)), 2),
                "auroc": auroc_val,
                "bedroc_20": bedroc_val,
                "shuffle_jaccard_stability": _mean_pairwise_jaccard(rep_sets),
                "p_value_vs_random": round(float(p_emp), 4),
            }
        )

    folds = _make_scaffold_folds(full_df, n_folds=n_folds)
    scaffold_split_summary: dict[str, dict[str, Any]] = {}
    for m_name in method_list:
        fold_efs: list[float] = []
        fold_recs: list[float] = []
        fold_scafs: list[float] = []
        for f_idx, idxs in enumerate(folds):
            fold_df = full_df.loc[idxs].reset_index(drop=True)
            if int(fold_df["is_active"].sum()) == 0 or int(
                fold_df["is_active"].sum()
            ) == len(fold_df):
                continue
            fold_k = max(
                1,
                min(
                    len(fold_df),
                    int(round(len(fold_df) * (eff_top_k / max(1, n_total)))),
                ),
            )
            sel_ids = _select_top_k_ids(
                fold_df,
                m_name,
                top_k=fold_k,
                max_per_scaffold=max_per_scaffold,
                max_per_cluster=max_per_cluster,
                tanimoto_radius=tanimoto_radius,
                route=policy.route,
                rng=random.Random(seed + 5000 + f_idx),
            )
            met = _evaluate_selection_metrics(fold_df, sel_ids, top_k=fold_k)
            fold_efs.append(float(met["ef_at_k"]))
            fold_recs.append(float(met["recall_at_k"]))
            fold_scafs.append(float(met["active_scaffold_recall_at_k"]))
        scaffold_split_summary[m_name] = {
            "n_valid_folds": len(fold_efs),
            "ef_at_k_mean": round(float(np.mean(fold_efs)), 4) if fold_efs else None,
            "ef_at_k_sd": round(float(np.std(fold_efs)), 4) if fold_efs else None,
            "recall_at_k_mean": round(float(np.mean(fold_recs)), 4)
            if fold_recs
            else None,
            "active_scaffold_recall_mean": round(float(np.mean(fold_scafs)), 4)
            if fold_scafs
            else None,
        }

    for row in full_results:
        ss = scaffold_split_summary.get(row["method"], {})
        row["scaffold_split_ef_mean"] = ss.get("ef_at_k_mean")
        row["scaffold_split_ef_sd"] = ss.get("ef_at_k_sd")
        row["scaffold_split_recall_mean"] = ss.get("recall_at_k_mean")
        row["scaffold_split_active_scaffold_recall"] = ss.get(
            "active_scaffold_recall_mean"
        )

    total_unique_scaffolds = int(
        full_df["murcko_smiles"].fillna("ACYCLIC").replace("", "ACYCLIC").nunique()
    )
    active_unique_scaffolds = int(
        full_df.loc[act_mask, "murcko_smiles"]
        .fillna("ACYCLIC")
        .replace("", "ACYCLIC")
        .nunique()
    )
    report: dict[str, Any] = {
        "funnelkit_version": __version__,
        "policy": policy.to_dict(),
        "dataset": {
            "total": n_total,
            "actives": n_actives,
            "inactives": n_inactives,
            "active_base_rate": round(n_actives / max(1, n_total), 5),
            "total_unique_scaffolds": total_unique_scaffolds,
            "active_unique_scaffolds": active_unique_scaffolds,
            "top_k": eff_top_k,
            "n_scaffold_folds": len(folds),
            "n_shuffle_repeats": max(1, n_repeats),
            "seed": seed,
        },
        "filter_gate_summary": {
            "actives_survived": act_surv,
            "actives_survival_rate": round(act_surv_rate, 4),
            "inactives_survived": inact_surv,
            "inactives_survival_rate": round(inact_surv_rate, 4),
            "filter_enrichment": filter_enrichment,
        },
        "methods": full_results,
        "artifacts": {},
    }

    if out_dir:
        out_p = Path(out_dir).expanduser().resolve()
        out_p.mkdir(parents=True, exist_ok=True)
        json_p = out_p / "benchmark.json"
        csv_p = out_p / "benchmark_methods.csv"
        pd.DataFrame(full_results).to_csv(csv_p, index=False)
        report["artifacts"] = {
            "benchmark_json": str(json_p),
            "benchmark_methods_csv": str(csv_p),
        }
        json_p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report
