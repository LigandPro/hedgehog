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
        scaf = str(row.get("scaffold_cluster_id") or "ACYCLIC")
        clus = str(row.get("tanimoto_cluster_id") or f"ROW_{idx}")
        if max_per_scaffold > 0 and scaf_counts[scaf] >= max_per_scaffold:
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
