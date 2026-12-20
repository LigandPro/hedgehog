"""Murcko/Tanimoto clustering, reference novelty, quota-based selection, and single-cut MMP pairs."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdMMPA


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
        order = out["composite_score"].fillna(-1e9).argsort()[::-1].tolist()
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
        pool = pool.sort_values(
            score_column, ascending=False, na_position="last"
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
        alert_hits = (
            int(row.get("eff_common_alert_hits") or 0)
            if pd.notna(row.get("eff_common_alert_hits"))
            else 0
        )
        clean = max(0.0, 1.0 - 0.15 * min(alert_hits, 6))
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


def _fast_nondominated_sort(points: list[tuple[float, ...]]) -> list[list[int]]:
    """Partition indices into Pareto fronts (front 0 = non-dominated)."""
    n = len(points)
    dominates: list[list[int]] = [[] for _ in range(n)]
    dom_count = [0] * n
    fronts: list[list[int]] = [[]]
    for p in range(n):
        for q in range(n):
            if p == q:
                continue
            ge_all = all(points[p][k] >= points[q][k] for k in range(len(points[p])))
            gt_any = any(points[p][k] > points[q][k] for k in range(len(points[p])))
            if ge_all and gt_any:
                dominates[p].append(q)
            elif all(
                points[q][k] >= points[p][k] for k in range(len(points[p]))
            ) and any(points[q][k] > points[p][k] for k in range(len(points[p]))):
                dom_count[p] += 1
        if dom_count[p] == 0:
            fronts[0].append(p)
    i = 0
    while i < len(fronts) and fronts[i]:
        next_front: list[int] = []
        for p in fronts[i]:
            for q in dominates[p]:
                dom_count[q] -= 1
                if dom_count[q] == 0:
                    next_front.append(q)
        i += 1
        if next_front:
            fronts.append(next_front)
    return [f for f in fronts if f]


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
    fronts = _fast_nondominated_sort(points)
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
    selected_indices.sort(key=lambda i: (pool.loc[i, "pareto_front"], -sum(points[i])))
    selected = pool.loc[selected_indices].copy().reset_index(drop=True)
    selected.insert(0, "selection_rank", range(1, len(selected) + 1))
    selected["selection_slot"] = [selected_slots_type[i] for i in selected_indices]
    return selected
