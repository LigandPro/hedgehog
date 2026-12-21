"""Murcko/Tanimoto clustering, reference novelty, quota-based selection, and single-cut MMP pairs."""

from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdMMPA

SELECTION_STRATEGIES: tuple[str, ...] = (
    "balanced",
    "lead-like",
    "complex-oral",
    "cns",
    "synthetic-accessibility",
    "diversity-exploration",
    "portfolio",
)

STRATEGY_SCORE_COLUMNS: dict[str, str] = {
    "balanced": "score_balanced",
    "lead-like": "score_lead_like",
    "complex-oral": "score_complex_oral",
    "cns": "score_cns",
    "synthetic-accessibility": "score_synthetic",
    "diversity-exploration": "score_diversity",
}

DEFAULT_PORTFOLIO_WEIGHTS: dict[str, float] = {
    "balanced": 0.35,
    "complex-oral": 0.25,
    "diversity-exploration": 0.20,
    "synthetic-accessibility": 0.20,
}

CNS_PORTFOLIO_WEIGHTS: dict[str, float] = {
    "cns": 0.40,
    "balanced": 0.25,
    "diversity-exploration": 0.20,
    "synthetic-accessibility": 0.15,
}


def _morgan_fp(mol: Chem.Mol, radius: int = 2, n_bits: int = 2048):
    return AllChem.GetMorganFingerprintAsBitVect(
        mol, radius, nBits=n_bits, useChirality=True
    )


def assign_clusters_and_novelty(
    df: pd.DataFrame,
    *,
    tanimoto_radius: float = 0.35,
    reference_smiles: list[tuple[str, str]] | None = None,
) -> pd.DataFrame:
    """Assign Murcko scaffold IDs, chirality-aware Tanimoto sphere clusters, and nearest reference similarity."""
    out = df.copy()
    scaf_to_id: dict[str, str] = {}
    scaf_ids: list[str] = []
    for val in out.get("murcko_smiles", pd.Series([None] * len(out))):
        key = str(val) if pd.notna(val) and str(val).strip() else "ACYCLIC"
        if key not in scaf_to_id:
            scaf_to_id[key] = f"S{len(scaf_to_id) + 1:04d}"
        scaf_ids.append(scaf_to_id[key])
    out["scaffold_cluster_id"] = scaf_ids

    fps: list[Any] = []
    smiles_series = out["smiles_std"].fillna(out.get("smiles_raw", ""))
    for smi in smiles_series:
        mol = (
            Chem.MolFromSmiles(str(smi)) if pd.notna(smi) and str(smi).strip() else None
        )
        fps.append(_morgan_fp(mol) if mol is not None else None)

    similarity_cutoff = max(0.0, min(1.0, 1.0 - tanimoto_radius))
    if "composite_score" in out.columns:
        sort_cols = ["composite_score"]
        ascending = [False]
        if "mol_idx" in out.columns:
            sort_cols.append("mol_idx")
            ascending.append(True)
        tmp_sort = out[sort_cols].reset_index(drop=True)
        tmp_sort["composite_score"] = tmp_sort["composite_score"].fillna(-1e9)
        order = tmp_sort.sort_values(
            sort_cols, ascending=ascending, kind="mergesort"
        ).index.tolist()
    else:
        order = list(range(len(out)))

    cluster_ids: list[str | None] = [None] * len(out)
    centers: list[tuple[str, Any]] = []
    for row_pos in order:
        fp = fps[row_pos]
        if fp is None:
            cluster_ids[row_pos] = "C_INVALID"
            continue
        if not centers:
            cid = "C0001"
            centers.append((cid, fp))
            cluster_ids[row_pos] = cid
            continue
        center_fps = [c[1] for c in centers]
        sims = DataStructs.BulkTanimotoSimilarity(fp, center_fps)
        best_idx = max(range(len(sims)), key=lambda i: sims[i])
        if sims[best_idx] >= similarity_cutoff:
            cluster_ids[row_pos] = centers[best_idx][0]
        else:
            cid = f"C{len(centers) + 1:04d}"
            centers.append((cid, fp))
            cluster_ids[row_pos] = cid
    out["tanimoto_cluster_id"] = cluster_ids

    if reference_smiles:
        ref_ids: list[str] = []
        ref_fps: list[Any] = []
        for ref_id, ref_smi in reference_smiles:
            rmol = Chem.MolFromSmiles(ref_smi)
            if rmol is not None:
                ref_ids.append(ref_id)
                ref_fps.append(_morgan_fp(rmol))
        nearest_sim: list[float | None] = []
        nearest_id: list[str | None] = []
        for fp in fps:
            if fp is None or not ref_fps:
                nearest_sim.append(None)
                nearest_id.append(None)
                continue
            sims = DataStructs.BulkTanimotoSimilarity(fp, ref_fps)
            best_i = max(range(len(sims)), key=lambda i: sims[i])
            nearest_sim.append(round(float(sims[best_i]), 4))
            nearest_id.append(ref_ids[best_i])
        out["nearest_ref_tanimoto"] = nearest_sim
        out["nearest_ref_id"] = nearest_id
    else:
        if "nearest_ref_tanimoto" not in out.columns:
            out["nearest_ref_tanimoto"] = None
        if "nearest_ref_id" not in out.columns:
            out["nearest_ref_id"] = None

    return out


def select_diverse_shortlist(
    df: pd.DataFrame,
    *,
    n_select: int = 24,
    max_per_scaffold: int = 2,
    max_per_cluster: int = 2,
    tanimoto_radius: float = 0.35,
    score_column: str = "composite_score",
    only_survived: bool = True,
) -> pd.DataFrame:
    """Select a diverse top-N shortlist enforcing per-scaffold and per-cluster quotas."""
    pool = df.copy()
    if only_survived and "survived" in pool.columns:
        pool = pool[pool["survived"].astype(bool)].copy()
    if pool.empty:
        return pool

    if (
        "scaffold_cluster_id" not in pool.columns
        or "tanimoto_cluster_id" not in pool.columns
    ):
        pool = assign_clusters_and_novelty(pool, tanimoto_radius=tanimoto_radius)

    if score_column in pool.columns:
        sort_cols = [score_column]
        ascending = [False]
        if "composite_score" in pool.columns and score_column != "composite_score":
            sort_cols.append("composite_score")
            ascending.append(False)
        if "mol_idx" in pool.columns:
            sort_cols.append("mol_idx")
            ascending.append(True)
        pool = pool.sort_values(
            sort_cols, ascending=ascending, na_position="last", kind="mergesort"
        ).reset_index(drop=True)

    selected_indices: list[int] = []
    scaf_counts: dict[str, int] = defaultdict(int)
    clus_counts: dict[str, int] = defaultdict(int)

    for idx, row in pool.iterrows():
        if len(selected_indices) >= n_select:
            break
        raw_murcko = row.get("murcko_smiles")
        is_acyclic = (
            raw_murcko is None or pd.isna(raw_murcko) or not str(raw_murcko).strip()
        )
        scaf = str(row.get("scaffold_cluster_id") or "ACYCLIC")
        clus = str(row.get("tanimoto_cluster_id") or f"ROW_{idx}")
        if (
            not is_acyclic
            and max_per_scaffold > 0
            and scaf_counts[scaf] >= max_per_scaffold
        ):
            continue
        if max_per_cluster > 0 and clus_counts[clus] >= max_per_cluster:
            continue
        selected_indices.append(idx)
        scaf_counts[scaf] += 1
        clus_counts[clus] += 1

    selected = pool.loc[selected_indices].copy().reset_index(drop=True)
    selected.insert(0, "selection_rank", range(1, len(selected) + 1))
    return selected


def find_single_cut_mmp_pairs(
    df: pd.DataFrame,
    *,
    max_molecules: int = 250,
    max_pairs: int = 200,
) -> list[dict[str, Any]]:
    """Identify single-cut Matched Molecular Pairs (MMPs) in a shortlist for SAR/activity-cliff review."""
    subset = df.head(max_molecules)
    core_to_members: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for _, row in subset.iterrows():
        mol_id = str(row.get("mol_idx", ""))
        smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
        if not smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            frags = rdMMPA.FragmentMol(
                mol, maxCuts=1, resultsAsMols=False, maxCutBonds=20
            )
        except Exception:
            continue
        seen_for_mol: set[tuple[str, str]] = set()
        total_heavy = mol.GetNumHeavyAtoms()
        for _core, side in frags:
            if not side:
                continue
            parts = side.split(".")
            if len(parts) == 2:
                for c_part, r_part in ((parts[0], parts[1]), (parts[1], parts[0])):
                    c_mol = Chem.MolFromSmiles(c_part)
                    r_mol = Chem.MolFromSmiles(r_part)
                    if c_mol is None or r_mol is None:
                        continue
                    c_heavy = sum(1 for a in c_mol.GetAtoms() if a.GetAtomicNum() > 0)
                    r_heavy = sum(1 for a in r_mol.GetAtoms() if a.GetAtomicNum() > 0)
                    if c_heavy < 6 or c_heavy < r_heavy or c_heavy < 0.5 * total_heavy:
                        continue
                    if (c_part, r_part) not in seen_for_mol:
                        seen_for_mol.add((c_part, r_part))
                        core_to_members[c_part].append((mol_id, smi, r_part))

    pairs: list[dict[str, Any]] = []
    seen_pairs: set[tuple[str, str]] = set()
    for core_smi, members in core_to_members.items():
        if len(members) < 2:
            continue
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                id_a, smi_a, r_a = members[i]
                id_b, smi_b, r_b = members[j]
                if id_a == id_b or r_a == r_b:
                    continue
                pair_key = (min(id_a, id_b), max(id_a, id_b))
                if pair_key in seen_pairs:
                    continue
                seen_pairs.add(pair_key)
                pairs.append(
                    {
                        "mol_a": id_a,
                        "mol_b": id_b,
                        "core_smarts": core_smi,
                        "transform": f"{r_a} >> {r_b}",
                        "smiles_a": smi_a,
                        "smiles_b": smi_b,
                    }
                )
                if len(pairs) >= max_pairs:
                    return pairs
    return pairs


def write_shortlist_sdf(df: pd.DataFrame, output_sdf: Path) -> int:
    """Export selected molecules to SDF with embedded properties for Burette / 3D review."""
    output_sdf.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(output_sdf))
    written = 0
    try:
        for _, row in df.iterrows():
            smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
            if not smi:
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            mol.SetProp("_Name", str(row.get("mol_idx", f"mol_{written + 1}")))
            for col in (
                "selection_rank",
                "composite_score",
                "modality",
                "mw",
                "clogp",
                "tpsa",
                "qed",
                "sa_score",
                "cns_mpo",
                "scaffold_cluster_id",
                "tanimoto_cluster_id",
                "in_stock_exact",
                "in_stock_core",
            ):
                if col in row and pd.notna(row[col]):
                    mol.SetProp(col, str(row[col]))
            writer.write(mol)
            written += 1
    finally:
        writer.close()
    return written


def _norm_clip(
    val: Any, low: float, high: float, *, invert: bool = False
) -> float | None:
    if val is None or pd.isna(val):
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    if high <= low:
        return 0.5
    x = max(0.0, min(1.0, (f - low) / (high - low)))
    return (1.0 - x) if invert else x


def _trapezoid_desirability(
    val: Any,
    low_zero: float,
    low_opt: float,
    high_opt: float,
    high_zero: float,
) -> float | None:
    if val is None or pd.isna(val):
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    if f <= low_zero or f >= high_zero:
        return 0.0
    if low_opt <= f <= high_opt:
        return 1.0
    if f < low_opt:
        return max(0.0, min(1.0, (f - low_zero) / max(1e-9, low_opt - low_zero)))
    return max(0.0, min(1.0, (high_zero - f) / max(1e-9, high_zero - high_opt)))


def alert_cleanliness_from_row(row: Any, *, include_putative: bool = True) -> float:
    """Compute [0, 1] cleanliness from calibrated evidence tiers (ignoring Tier 4 informational noise)."""
    has_tiers = any(
        col in row and pd.notna(row.get(col))
        for col in (
            "alert_tier1_specific_count",
            "alert_tier2_validated_count",
            "alert_tier3_putative_count",
        )
    )
    if has_tiers:
        t1 = int(row.get("alert_tier1_specific_count") or 0)
        t2 = int(row.get("alert_tier2_validated_count") or 0)
        t3 = int(row.get("alert_tier3_putative_count") or 0) if include_putative else 0
        penalty = 0.40 * min(t1, 3) + 0.22 * min(t2, 4) + 0.05 * min(t3, 4)
        return round(max(0.0, 1.0 - penalty), 4)
    raw_hits = (
        int(row.get("eff_common_alert_hits") or 0)
        if pd.notna(row.get("eff_common_alert_hits"))
        else 0
    )
    return round(max(0.0, 1.0 - 0.14 * min(raw_hits, 6)), 4)


def compute_strategy_scores(
    df: pd.DataFrame, *, route: str | None = None
) -> pd.DataFrame:
    """Compute per-strategy [0, 1] scores covering distinct medicinal chemistry spaces."""
    out = df.copy()
    if out.empty:
        for col in STRATEGY_SCORE_COLUMNS.values():
            out[col] = pd.Series(dtype=float)
        return out

    scaf_series = (
        out["scaffold_cluster_id"].fillna("ACYCLIC").astype(str)
        if "scaffold_cluster_id" in out.columns
        else pd.Series(["ACYCLIC"] * len(out), index=out.index)
    )
    clus_series = (
        out["tanimoto_cluster_id"].fillna("C_NONE").astype(str)
        if "tanimoto_cluster_id" in out.columns
        else pd.Series(["C_NONE"] * len(out), index=out.index)
    )
    scaf_freq = scaf_series.value_counts().to_dict()
    clus_freq = clus_series.value_counts().to_dict()

    s_bal: list[float] = []
    s_lead: list[float] = []
    s_comp: list[float] = []
    s_cns: list[float] = []
    s_syn: list[float] = []
    s_div: list[float] = []

    for idx, row in out.iterrows():
        clean = alert_cleanliness_from_row(row, include_putative=True)
        clean_strict_only = alert_cleanliness_from_row(row, include_putative=False)
        qed_v = _norm_clip(row.get("qed"), 0.0, 1.0)
        qed_f = 0.5 if qed_v is None else qed_v
        pfi_v = _norm_clip(row.get("pfi"), 3.0, 8.0, invert=True)
        pfi_f = 0.5 if pfi_v is None else pfi_v
        sa_v = _norm_clip(row.get("sa_score"), 1.5, 6.5, invert=True)
        sa_f = 0.5 if sa_v is None else sa_v
        fsp3_v = _norm_clip(row.get("fsp3"), 0.05, 0.60)
        fsp3_f = 0.4 if fsp3_v is None else fsp3_v
        mm_n = (
            int(row.get("modern_motif_count") or 0)
            if pd.notna(row.get("modern_motif_count"))
            else 0
        )
        mm_f = min(1.0, mm_n / 2.0)

        in_exact = (
            bool(row.get("in_stock_exact"))
            if pd.notna(row.get("in_stock_exact"))
            else False
        )
        in_core = (
            bool(row.get("in_stock_core"))
            if pd.notna(row.get("in_stock_core"))
            else False
        )
        stock_b = 1.0 if in_exact else (0.65 if in_core else 0.0)

        comp_raw = row.get("composite_score")
        if comp_raw is not None and pd.notna(comp_raw):
            bal_val = float(comp_raw)
        else:
            bal_val = (
                0.25 * qed_f
                + 0.20 * pfi_f
                + 0.15 * sa_f
                + 0.15 * stock_b
                + 0.15 * clean
                + 0.10 * mm_f
            )
        s_bal.append(round(max(0.0, min(1.0, bal_val)), 4))

        mw_lead = _trapezoid_desirability(row.get("mw"), 120.0, 200.0, 380.0, 500.0)
        mw_lead_f = 0.5 if mw_lead is None else mw_lead
        clogp_lead = _trapezoid_desirability(row.get("clogp"), -1.5, 0.5, 3.2, 5.0)
        clogp_lead_f = 0.5 if clogp_lead is None else clogp_lead
        lead_val = (
            0.22 * qed_f
            + 0.20 * mw_lead_f
            + 0.16 * clogp_lead_f
            + 0.14 * pfi_f
            + 0.14 * sa_f
            + 0.14 * clean
        )
        s_lead.append(round(max(0.0, min(1.0, lead_val)), 4))

        mps_v = _norm_clip(row.get("abbvie_mps"), 6.0, 22.0, invert=True)
        mps_f = 0.5 if mps_v is None else mps_v
        logd_val = (
            row.get("admet_logd74")
            if (
                pd.notna(row.get("admet_logd74"))
                and bool(row.get("admet_ranking_eligible", False))
            )
            else row.get("est_logd74")
        )
        if logd_val is None or pd.isna(logd_val):
            logd_val = row.get("clogp")
        logd_comp = _trapezoid_desirability(logd_val, -3.0, -1.0, 4.2, 6.8)
        logd_comp_f = 0.5 if logd_comp is None else logd_comp
        mw_comp = _trapezoid_desirability(row.get("mw"), 260.0, 390.0, 750.0, 1100.0)
        mw_comp_f = 0.5 if mw_comp is None else mw_comp
        imhb_n = (
            int(row.get("imhb_count") or 0) if pd.notna(row.get("imhb_count")) else 0
        )
        imhb_f = min(1.0, imhb_n / 3.0)
        comp_oral_val = (
            0.16 * mps_f
            + 0.20 * logd_comp_f
            + 0.30 * mw_comp_f
            + 0.14 * clean_strict_only
            + 0.10 * sa_f
            + 0.05 * imhb_f
            + 0.05 * mm_f
        )
        s_comp.append(round(max(0.0, min(1.0, comp_oral_val)), 4))

        cns_mpo_v = _norm_clip(row.get("cns_mpo"), 0.0, 6.0)
        cns_mpo_f = 0.4 if cns_mpo_v is None else cns_mpo_v
        ion_cls = str(row.get("ionization_class") or "").lower()
        bbb_ion_ok = (
            0.25 if ion_cls in {"acid", "polyacid", "quaternary_cation"} else 1.0
        )
        herg_ok = (
            0.5 if str(row.get("herg_risk_proxy") or "").lower() == "high" else 1.0
        )
        cns_val = (
            0.45 * cns_mpo_f
            + 0.20 * clean
            + 0.15 * pfi_f
            + 0.10 * sa_f
            + 0.10 * (0.6 * bbb_ion_ok + 0.4 * herg_ok)
        )
        s_cns.append(round(max(0.0, min(1.0, cns_val)), 4))

        proc = str(row.get("procurement_status") or "")
        if proc == "In-Stock" or in_exact:
            syn_base = 1.0
        elif proc == "Core-in-Stock" or in_core:
            syn_base = 0.85
        elif str(row.get("retro_status") or "").lower() == "solved":
            lls_v = _norm_clip(row.get("retro_best_lls"), 1.0, 8.0, invert=True)
            rt_v = _norm_clip(row.get("retro_round_trip_pass_rate"), 0.0, 1.0)
            syn_base = 0.45 + 0.35 * (
                0.6 * (0.5 if lls_v is None else lls_v)
                + 0.4 * (0.5 if rt_v is None else rt_v)
            )
        else:
            syn_base = 0.15 + 0.65 * sa_f
        cro_n = (
            int(row.get("cro_red_flag_count") or 0)
            if pd.notna(row.get("cro_red_flag_count"))
            else 0
        )
        stock_mit = (
            bool(row.get("stock_mitigates_complexity", False))
            if pd.notna(row.get("stock_mitigates_complexity"))
            else False
        )
        if cro_n > 0 and not stock_mit:
            syn_base = max(0.05, syn_base - 0.12 * min(cro_n, 4))
        stereo_n = (
            int(row.get("stereoisomer_count") or 1)
            if pd.notna(row.get("stereoisomer_count"))
            else 1
        )
        stereo_s = 1.0 / (1.0 + 0.25 * math.log2(max(1, stereo_n)))
        syn_val = 0.65 * syn_base + 0.20 * stereo_s + 0.15 * clean
        s_syn.append(round(max(0.0, min(1.0, syn_val)), 4))

        scaf_k = scaf_series.loc[idx]
        clus_k = clus_series.loc[idx]
        scaf_rarity = 1.0 / (1.0 + math.log1p(max(0, scaf_freq.get(scaf_k, 1) - 1)))
        clus_rarity = 1.0 / (1.0 + math.log1p(max(0, clus_freq.get(clus_k, 1) - 1)))
        ref_sim = row.get("nearest_ref_tanimoto")
        novelty = (
            max(0.0, min(1.0, 1.0 - float(ref_sim)))
            if ref_sim is not None and pd.notna(ref_sim)
            else clus_rarity
        )
        div_val = (
            0.30 * scaf_rarity
            + 0.20 * novelty
            + 0.20 * clean_strict_only
            + 0.15 * fsp3_f
            + 0.10 * sa_f
            + 0.05 * mm_f
        )
        s_div.append(round(max(0.0, min(1.0, div_val)), 4))

    out["score_balanced"] = s_bal
    out["score_lead_like"] = s_lead
    out["score_complex_oral"] = s_comp
    out["score_cns"] = s_cns
    out["score_synthetic"] = s_syn
    out["score_diversity"] = s_div
    return out


def _allocate_portfolio_slots(
    n_select: int, weights: dict[str, float]
) -> dict[str, int]:
    valid = {
        k: float(v)
        for k, v in weights.items()
        if k in STRATEGY_SCORE_COLUMNS and float(v) > 0
    }
    if not valid:
        valid = dict(DEFAULT_PORTFOLIO_WEIGHTS)
    total_w = sum(valid.values())
    raw = {k: n_select * (v / total_w) for k, v in valid.items()}
    alloc = {k: int(math.floor(val)) for k, val in raw.items()}
    remainder = n_select - sum(alloc.values())
    for k in sorted(
        raw.keys(), key=lambda key: (raw[key] - alloc[key], valid[key]), reverse=True
    ):
        if remainder <= 0:
            break
        alloc[k] += 1
        remainder -= 1
    return alloc


def select_strategy_shortlist(
    df: pd.DataFrame,
    *,
    strategy: str = "balanced",
    n_select: int = 24,
    max_per_scaffold: int = 2,
    max_per_cluster: int = 2,
    tanimoto_radius: float = 0.35,
    portfolio_weights: dict[str, float] | None = None,
    only_survived: bool = True,
    route: str | None = None,
) -> pd.DataFrame:
    """Select a diverse top-N shortlist using a named chemical-space strategy or multi-strategy portfolio."""
    strat_key = (strategy or "balanced").strip().lower().replace("_", "-")
    if strat_key not in SELECTION_STRATEGIES:
        raise ValueError(
            f"Unknown selection strategy {strategy!r}. Valid: {SELECTION_STRATEGIES}"
        )
    pool = df.copy()
    if only_survived and "survived" in pool.columns:
        pool = pool[pool["survived"].astype(bool)].copy()
    if pool.empty:
        return pool

    if (
        "scaffold_cluster_id" not in pool.columns
        or "tanimoto_cluster_id" not in pool.columns
    ):
        pool = assign_clusters_and_novelty(pool, tanimoto_radius=tanimoto_radius)
    pool = compute_strategy_scores(pool, route=route).reset_index(drop=True)

    if strat_key != "portfolio":
        score_col = STRATEGY_SCORE_COLUMNS[strat_key]
        selected = select_diverse_shortlist(
            pool,
            n_select=n_select,
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            tanimoto_radius=tanimoto_radius,
            score_column=score_col,
            only_survived=False,
        )
        selected["selection_strategy"] = strat_key
        selected["selection_slot"] = strat_key
        return selected

    eff_weights = (
        dict(portfolio_weights)
        if portfolio_weights
        else (
            dict(CNS_PORTFOLIO_WEIGHTS)
            if str(route or "").strip().lower() == "cns"
            else dict(DEFAULT_PORTFOLIO_WEIGHTS)
        )
    )
    quotas = _allocate_portfolio_slots(n_select, eff_weights)
    strat_order = list(quotas.keys())

    ranked_by_strat: dict[str, list[int]] = {}
    for s_name in strat_order:
        scol = STRATEGY_SCORE_COLUMNS[s_name]
        sort_cols = [scol]
        asc = [False]
        if "composite_score" in pool.columns:
            sort_cols.append("composite_score")
            asc.append(False)
        if "mol_idx" in pool.columns:
            sort_cols.append("mol_idx")
            asc.append(True)
        ranked_by_strat[s_name] = pool.sort_values(
            sort_cols, ascending=asc, na_position="last", kind="mergesort"
        ).index.tolist()

    selected_indices: list[int] = []
    selected_strat_map: dict[int, str] = {}
    selected_set: set[int] = set()
    scaf_counts: dict[str, int] = defaultdict(int)
    clus_counts: dict[str, int] = defaultdict(int)
    filled_by_strat: dict[str, int] = defaultdict(int)
    cursors: dict[str, int] = {s_name: 0 for s_name in strat_order}

    def _try_pick_for(s_name: str) -> bool:
        ranked = ranked_by_strat[s_name]
        while cursors[s_name] < len(ranked):
            idx = ranked[cursors[s_name]]
            cursors[s_name] += 1
            if idx in selected_set:
                continue
            row = pool.loc[idx]
            raw_murcko = row.get("murcko_smiles")
            is_acyclic = (
                raw_murcko is None or pd.isna(raw_murcko) or not str(raw_murcko).strip()
            )
            scaf = str(row.get("scaffold_cluster_id") or "ACYCLIC")
            clus = str(row.get("tanimoto_cluster_id") or f"ROW_{idx}")
            if (
                not is_acyclic
                and max_per_scaffold > 0
                and scaf_counts[scaf] >= max_per_scaffold
            ):
                continue
            if max_per_cluster > 0 and clus_counts[clus] >= max_per_cluster:
                continue
            selected_indices.append(idx)
            selected_set.add(idx)
            selected_strat_map[idx] = s_name
            filled_by_strat[s_name] += 1
            if not is_acyclic:
                scaf_counts[scaf] += 1
            clus_counts[clus] += 1
            return True
        return False

    progressed = True
    while len(selected_indices) < n_select and progressed:
        progressed = False
        for s_name in strat_order:
            if len(selected_indices) >= n_select:
                break
            if filled_by_strat[s_name] >= quotas[s_name]:
                continue
            if _try_pick_for(s_name):
                progressed = True

    progressed = True
    while len(selected_indices) < n_select and progressed:
        progressed = False
        for s_name in strat_order:
            if len(selected_indices) >= n_select:
                break
            if _try_pick_for(s_name):
                progressed = True

    selected = pool.loc[selected_indices].copy().reset_index(drop=True)
    selected.insert(0, "selection_rank", range(1, len(selected) + 1))
    selected["selection_strategy"] = [selected_strat_map[i] for i in selected_indices]
    selected["selection_slot"] = [
        f"portfolio:{selected_strat_map[i]}" for i in selected_indices
    ]
    return selected


def compute_pareto_axes(df: pd.DataFrame, *, route: str | None = None) -> pd.DataFrame:
    """Compute four orthogonal [0, 1] objectives: 3D binding, ADMET reliability, synthesis feasibility, and medchem quality."""
    out = df.copy()
    a3d_list: list[float] = []
    aadmet_list: list[float] = []
    asyn_list: list[float] = []
    amed_list: list[float] = []
    is_cns = str(route or "").strip().lower() == "cns"

    for _, row in out.iterrows():
        # Axis 1: 3D binding & physical pose validity
        c3d: list[float] = []
        for v in (
            _norm_clip(row.get("cofold_pic50"), 4.0, 9.0),
            _norm_clip(row.get("cofold_affinity_prob"), 0.0, 1.0),
            _norm_clip(row.get("cofold_ipsae"), 0.2, 0.9),
            _norm_clip(row.get("cofold_iptm"), 0.3, 0.95),
            _norm_clip(row.get("cofold_consensus_rmsd"), 0.0, 3.0, invert=True),
        ):
            if v is not None:
                c3d.append(v)
        pb = row.get("cofold_posebusters_pass")
        ik_ok = row.get("cofold_inchikey27_preserved")
        base_3d = sum(c3d) / len(c3d) if c3d else 0.5
        if pd.notna(pb) and not bool(pb):
            base_3d *= 0.25
        if pd.notna(ik_ok) and not bool(ik_ok):
            base_3d *= 0.10
        a3d_list.append(round(base_3d, 4))

        # Axis 2: ADMET reliability & developability
        cadmet: list[float] = []
        p_win = _norm_clip(row.get("admet_prob_in_window"), 0.0, 1.0)
        eligible = row.get("admet_ranking_eligible", True)
        advisory = row.get("admet_oral_advisory_only", False)
        use_predictions = (
            pd.notna(eligible)
            and bool(eligible)
            and not (pd.notna(advisory) and bool(advisory))
        )
        if use_predictions and p_win is not None:
            cadmet.append(p_win)
        pfi_s = _norm_clip(row.get("pfi"), 3.0, 8.0, invert=True)
        if pfi_s is not None:
            cadmet.append(pfi_s)
        base_admet = sum(cadmet) / len(cadmet) if cadmet else 0.5
        if use_predictions and (
            bool(row.get("admet_high_conf_in_domain_tox", False))
            if pd.notna(row.get("admet_high_conf_in_domain_tox"))
            else False
        ):
            base_admet *= 0.2
        if (
            bool(row.get("cad_phospholipidosis_risk", False))
            if pd.notna(row.get("cad_phospholipidosis_risk"))
            else False
        ):
            base_admet *= 0.8
        if str(row.get("herg_risk_proxy") or "").lower() == "high":
            base_admet *= 0.75
        aadmet_list.append(round(base_admet, 4))

        # Axis 3: Synthesis & procurement feasibility (explicit None checks so 0.0 is never replaced!)
        proc = str(row.get("procurement_status") or "")
        if proc == "In-Stock" or (
            pd.notna(row.get("in_stock_exact")) and bool(row.get("in_stock_exact"))
        ):
            syn = 1.0
        elif proc == "Core-in-Stock" or (
            pd.notna(row.get("in_stock_core")) and bool(row.get("in_stock_core"))
        ):
            syn = 0.85
        elif str(row.get("retro_status") or "").lower() == "solved":
            lls_raw = _norm_clip(row.get("retro_best_lls"), 1.0, 8.0, invert=True)
            lls_score = 0.5 if lls_raw is None else lls_raw
            rt_raw = _norm_clip(row.get("retro_round_trip_pass_rate"), 0.0, 1.0)
            rt_rate = 0.5 if rt_raw is None else rt_raw
            syn = 0.45 + 0.35 * (0.6 * lls_score + 0.4 * rt_rate)
        else:
            sa_raw = _norm_clip(row.get("sa_score"), 1.5, 6.5, invert=True)
            sa_s = 0.4 if sa_raw is None else sa_raw
            syn = 0.2 + 0.45 * sa_s
        cro_n = (
            int(row.get("cro_red_flag_count") or 0)
            if pd.notna(row.get("cro_red_flag_count"))
            else 0
        )
        stock_mit = (
            bool(row.get("stock_mitigates_complexity", False))
            if pd.notna(row.get("stock_mitigates_complexity"))
            else False
        )
        if cro_n > 0 and not stock_mit:
            syn = max(0.05, syn - 0.12 * min(cro_n, 4))
        asyn_list.append(round(syn, 4))

        # Axis 4: MedChem cleanliness, modern motifs & property desirability
        cmed: list[float] = []
        med_inputs = [
            _norm_clip(row.get("qed"), 0.0, 1.0),
            _norm_clip(row.get("composite_score"), 0.0, 1.0),
        ]
        if is_cns or str(row.get("policy_route") or "").strip().lower() == "cns":
            med_inputs.append(_norm_clip(row.get("cns_mpo"), 0.0, 6.0))
        for v in med_inputs:
            if v is not None:
                cmed.append(v)
        clean = alert_cleanliness_from_row(row, include_putative=True)
        cmed.append(clean)
        mm_n = (
            int(row.get("modern_motif_count") or 0)
            if pd.notna(row.get("modern_motif_count"))
            else 0
        )
        if mm_n > 0:
            cmed.append(min(1.0, 0.5 + 0.25 * mm_n))
        amed_list.append(round(sum(cmed) / len(cmed), 4))

    out["axis_3d_binding"] = a3d_list
    out["axis_admet"] = aadmet_list
    out["axis_synthesis"] = asyn_list
    out["axis_medchem"] = amed_list
    return out


def _fast_nondominated_sort(
    points: list[tuple[float, ...]], *, max_points: int | None = None
) -> list[list[int]]:
    """Partition indices into Pareto fronts (front 0 = non-dominated)."""
    n = len(points)
    if n == 0:
        return []
    arr = np.asarray(points, dtype=np.float64)
    uniq_arr, inv = np.unique(arr, axis=0, return_inverse=True)
    m = len(uniq_arr)
    groups: list[list[int]] = [[] for _ in range(m)]
    for orig_idx, u_idx in enumerate(inv.tolist()):
        groups[u_idx].append(orig_idx)
    group_sizes = np.array([len(g) for g in groups], dtype=np.int32)

    fronts: list[list[int]] = []
    order = np.argsort(-uniq_arr.sum(axis=1), kind="mergesort").astype(np.int32)
    remaining = order
    peeled_total = 0
    while len(remaining) > 0:
        sub = uniq_arr[remaining]
        front_local: list[int] = []
        front_pts: list[np.ndarray] = []
        dominated = np.zeros(len(sub), dtype=bool)
        for i in range(len(sub)):
            pt = sub[i]
            is_dom = False
            for fp in front_pts:
                if np.all(fp >= pt) and np.any(fp > pt):
                    is_dom = True
                    break
            if is_dom:
                dominated[i] = True
            else:
                front_local.append(i)
                front_pts.append(pt)
        front_u = remaining[np.asarray(front_local, dtype=np.int32)]
        expanded: list[int] = []
        for u_idx in front_u.tolist():
            expanded.extend(groups[u_idx])
        fronts.append(expanded)
        peeled_total += int(group_sizes[front_u].sum())
        remaining = remaining[dominated]
        if max_points is not None and peeled_total >= max_points:
            if len(remaining) > 0:
                rest: list[int] = []
                for u_idx in remaining.tolist():
                    rest.extend(groups[u_idx])
                fronts.append(rest)
            break
    return fronts


def _crowding_distances(
    front: list[int], points: list[tuple[float, ...]]
) -> dict[int, float]:
    dist = {idx: 0.0 for idx in front}
    if len(front) <= 2:
        for idx in front:
            dist[idx] = 1e9
        return dist
    n_obj = len(points[front[0]])
    for k in range(n_obj):
        ordered = sorted(front, key=lambda idx: points[idx][k])
        dist[ordered[0]] = 1e9
        dist[ordered[-1]] = 1e9
        span = points[ordered[-1]][k] - points[ordered[0]][k]
        if span <= 1e-12:
            continue
        for pos in range(1, len(ordered) - 1):
            if dist[ordered[pos]] < 1e8:
                dist[ordered[pos]] += (
                    points[ordered[pos + 1]][k] - points[ordered[pos - 1]][k]
                ) / span
    return dist


def select_pareto_shortlist(
    df: pd.DataFrame,
    *,
    n_select: int = 24,
    max_per_scaffold: int = 2,
    max_per_cluster: int = 2,
    tanimoto_radius: float = 0.35,
    ood_quota: float = 0.15,
    only_survived: bool = True,
    route: str | None = None,
) -> pd.DataFrame:
    """Multi-objective Pareto-front shortlist with scaffold/cluster quotas and quality-gated OOD novelty quota."""
    pool = df.copy()
    if only_survived and "survived" in pool.columns:
        pool = pool[pool["survived"].astype(bool)].copy()
    if pool.empty:
        return pool
    if (
        "scaffold_cluster_id" not in pool.columns
        or "tanimoto_cluster_id" not in pool.columns
    ):
        pool = assign_clusters_and_novelty(pool, tanimoto_radius=tanimoto_radius)

    pool = compute_pareto_axes(pool, route=route).reset_index(drop=True)

    # Drop zero-variance inactive axes (e.g., axis_3d_binding when CofoldKit did not run)
    all_axis_cols = [
        "axis_3d_binding",
        "axis_admet",
        "axis_synthesis",
        "axis_medchem",
    ]
    active_axis_cols = [
        col for col in all_axis_cols if float(pool[col].max() - pool[col].min()) > 1e-9
    ]
    if not active_axis_cols:
        active_axis_cols = all_axis_cols

    cofold_ran = any(
        col in pool.columns and pool[col].notna().any()
        for col in ("cofold_pic50", "cofold_iptm", "cofold_ipsae", "cofold_status")
    )

    points = [
        tuple(float(row[col]) for col in active_axis_cols) for _, row in pool.iterrows()
    ]
    peel_cap = None if n_select >= len(points) else max(n_select * 8, 500)
    fronts = _fast_nondominated_sort(points, max_points=peel_cap)
    front_rank: dict[int, int] = {}
    crowd_map: dict[int, float] = {}
    ordered_indices: list[int] = []
    for f_idx, front in enumerate(fronts, start=1):
        cd = _crowding_distances(front, points)
        for idx in front:
            front_rank[idx] = f_idx
            crowd_map[idx] = cd[idx]
        ordered_indices.extend(
            sorted(front, key=lambda i: (cd[i], sum(points[i])), reverse=True)
        )

    pool["pareto_front"] = [
        front_rank.get(i, len(fronts) + 1) for i in range(len(pool))
    ]
    pool["pareto_crowding"] = [
        round(crowd_map.get(i, 0.0), 4) for i in range(len(pool))
    ]

    def _is_ood(row: pd.Series) -> bool:
        zone = str(row.get("admet_ood_zone") or "").strip().lower()
        bucket = str(row.get("admet_policy_bucket") or "").strip().lower()
        zone_ood = zone not in {"", "id", "in-domain", "in_domain", "in domain"} and (
            "ood" in zone or "out" in zone or zone in {"far", "high"}
        )
        return (
            zone_ood
            or ("ood" in bucket)
            or bool(
                row.get("admet_abstain", False)
                if pd.notna(row.get("admet_abstain"))
                else False
            )
        )

    def _ood_passes_qc(row: pd.Series) -> bool:
        pb = row.get("cofold_posebusters_pass")
        if pd.notna(pb) and not bool(pb):
            return False
        ik_ok = row.get("cofold_inchikey27_preserved")
        if pd.notna(ik_ok) and not bool(ik_ok):
            return False
        tox = row.get("admet_high_conf_in_domain_tox")
        if pd.notna(tox) and bool(tox):
            return False
        if float(row["axis_synthesis"]) < 0.5:
            return False
        if cofold_ran:
            if float(row["axis_3d_binding"]) < 0.6:
                return False
        else:
            if float(row["axis_medchem"]) < 0.55:
                return False
        return True

    ood_slots = (
        int(round(n_select * max(0.0, min(0.5, ood_quota)))) if ood_quota > 0 else 0
    )

    selected_indices: list[int] = []
    selected_slots_type: dict[int, str] = {}
    scaf_counts: dict[str, int] = defaultdict(int)
    clus_counts: dict[str, int] = defaultdict(int)

    def _try_add(idx: int, slot_label: str) -> bool:
        if idx in selected_slots_type:
            return False
        row = pool.loc[idx]
        raw_murcko = row.get("murcko_smiles")
        is_acyclic = (
            raw_murcko is None or pd.isna(raw_murcko) or not str(raw_murcko).strip()
        )
        scaf = str(row.get("scaffold_cluster_id") or "ACYCLIC")
        clus = str(row.get("tanimoto_cluster_id") or f"ROW_{idx}")
        if (
            not is_acyclic
            and max_per_scaffold > 0
            and scaf_counts[scaf] >= max_per_scaffold
        ):
            return False
        if max_per_cluster > 0 and clus_counts[clus] >= max_per_cluster:
            return False
        selected_indices.append(idx)
        selected_slots_type[idx] = slot_label
        if not is_acyclic:
            scaf_counts[scaf] += 1
        clus_counts[clus] += 1
        return True

    # 1. Fill protected OOD novelty quota ONLY with QC-passing, high-quality OOD chemotypes
    if ood_slots > 0:
        ood_candidates = [
            i
            for i in range(len(pool))
            if _is_ood(pool.loc[i]) and _ood_passes_qc(pool.loc[i])
        ]
        ood_candidates.sort(
            key=lambda i: (
                float(pool.loc[i, "axis_3d_binding"])
                + float(pool.loc[i, "axis_synthesis"]),
                float(pool.loc[i, "axis_medchem"]),
            ),
            reverse=True,
        )
        added_ood = 0
        for idx in ood_candidates:
            if added_ood >= ood_slots:
                break
            if _try_add(idx, "ood_novelty_quota"):
                added_ood += 1

    # 2. Fill remaining slots along Pareto fronts with scaffold/cluster quotas
    for idx in ordered_indices:
        if len(selected_indices) >= n_select:
            break
        _try_add(idx, "pareto_front")

    # Reorder so Pareto front 1 leads cleanly while keeping slot provenance
    selected_indices.sort(
        key=lambda i: (
            pool.loc[i, "pareto_front"],
            -sum(points[i]),
            str(pool.loc[i].get("mol_idx", i)),
        )
    )
    selected = pool.loc[selected_indices].copy().reset_index(drop=True)
    selected.insert(0, "selection_rank", range(1, len(selected) + 1))
    selected["selection_slot"] = [selected_slots_type[i] for i in selected_indices]
    return selected
