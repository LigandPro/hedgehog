"""Ecosystem export/ingest bridges for CofoldKit (3D cofolding + QC) and RetroKit (CASP + silent-failure audit)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import yaml
from rdkit import Chem
from rdkit.Chem import rdMolAlign

from hedgehog.funnelkit.modality import ALL_METAL_SYMBOLS, RLT_CHELATOR_SMARTS

_COMPILED_CHELATOR_CORES = [
    (name, Chem.MolFromSmarts(smarts)) for name, smarts in RLT_CHELATOR_SMARTS.items()
]

COMMERCIAL_SAFE_COFOLD_ENGINES: tuple[str, ...] = ("boltz", "openfold3", "protenix")
FORBIDDEN_DOCKER_POOLS: tuple[str, ...] = ("molab", "colab", "kaggle")


def _load_registry(source_path: str | Path) -> tuple[Path, pd.DataFrame]:
    src = Path(source_path).expanduser().resolve()
    if src.is_dir():
        candidate = src / "molecules.csv"
        if not candidate.is_file():
            candidate = src / "survived.csv"
        src = candidate
    if not src.is_file():
        raise FileNotFoundError(f"FunnelKit registry not found: {src}")
    df = pd.read_parquet(src) if src.suffix.lower() == ".parquet" else pd.read_csv(src)
    return src, df


def _save_registry(src_path: Path, df: pd.DataFrame) -> dict[str, str | None]:
    csv_path = (
        src_path if src_path.suffix.lower() == ".csv" else src_path.with_suffix(".csv")
    )
    df.to_csv(csv_path, index=False)
    parquet_path: Path | None = None
    try:
        pq = csv_path.with_suffix(".parquet")
        df.to_parquet(pq, index=False)
        parquet_path = pq
    except Exception:
        parquet_path = None
    return {
        "registry_csv": str(csv_path),
        "registry_parquet": str(parquet_path) if parquet_path else None,
    }


def strip_rlt_chelator_to_vector(smiles: str) -> tuple[str, str | None]:
    """Disconnect metal ion and cleave a DOTA/NOTA/DTPA/HBED chelator core to isolate the targeting vector."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles, None

    # Remove metal atoms first
    rw = Chem.RWMol(mol)
    metal_indices = [
        a.GetIdx() for a in rw.GetAtoms() if a.GetSymbol() in ALL_METAL_SYMBOLS
    ]
    for idx in sorted(metal_indices, reverse=True):
        rw.RemoveAtom(idx)
    organic = rw.GetMol()
    try:
        Chem.SanitizeMol(organic)
    except Exception:
        return smiles, None

    frags = list(Chem.GetMolFrags(organic, asMols=True, sanitizeFrags=True))
    if not frags:
        return smiles, None
    main_frag = max(frags, key=lambda m: m.GetNumHeavyAtoms())

    matched_core_name: str | None = None
    core_atoms: set[int] = set()
    for name, pat in _COMPILED_CHELATOR_CORES:
        if pat is not None and main_frag.HasSubstructMatch(pat):
            matched_core_name = name
            core_atoms = set(main_frag.GetSubstructMatches(pat)[0])
            break

    if not matched_core_name:
        return Chem.MolToSmiles(main_frag, isomericSmiles=True, canonical=True), (
            "metal_stripped" if metal_indices else None
        )

    # Expand core to include acetate/amide pendant arms directly hanging off chelator nitrogens
    # Keep cutting boundary bonds leaving the chelator macrocycle+arms into the targeting vector.
    boundary_bonds: list[int] = []
    for bond in main_frag.GetBonds():
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if (a1 in core_atoms) != (a2 in core_atoms):
            boundary_bonds.append(bond.GetIdx())

    if not boundary_bonds:
        return Chem.MolToSmiles(
            main_frag, isomericSmiles=True, canonical=True
        ), f"chelator_only:{matched_core_name}"

    # Select the largest non-chelator, non-acetate substituent fragment as the targeting vector.
    frag_mol = Chem.FragmentOnBonds(main_frag, boundary_bonds, addDummies=False)
    candidates: list[Chem.Mol] = []
    for frag in Chem.GetMolFrags(frag_mol, asMols=True, sanitizeFrags=True):
        is_chel = any(
            pat is not None and frag.HasSubstructMatch(pat)
            for _, pat in _COMPILED_CHELATOR_CORES
        )
        if is_chel:
            continue
        if frag.GetNumHeavyAtoms() >= 6:
            candidates.append(frag)
    if not candidates:
        return Chem.MolToSmiles(
            main_frag, isomericSmiles=True, canonical=True
        ), f"chelator_no_separate_vector:{matched_core_name}"
    vector = max(candidates, key=lambda m: m.GetNumHeavyAtoms())
    vec_smi = Chem.MolToSmiles(vector, isomericSmiles=True, canonical=True)
    note = f"stripped_{matched_core_name}; conjugate_late_stage_with_commercial_chelator_ester"
    return vec_smi, note


def export_for_cofoldkit(
    source_path: str | Path,
    out_dir: str | Path,
    *,
    protein: str | None = None,
    af3_json: str | None = None,
    ccd: str | None = None,
    models: str | None = None,
    n_models: int = 1,
    seeds: str = "42",
    top_n: int | None = 100,
    commercial_only: bool = True,
    msa_mode: str = "auto",
    confidential: bool = False,
    force: bool = False,
) -> dict[str, Any]:
    """Export filtered FunnelKit shortlist into CofoldKit --ligands and batch manifests with safety guards."""
    src_path, df = _load_registry(source_path)
    pool = (
        df[df["survived"].astype(bool)].copy()
        if "survived" in df.columns
        else df.copy()
    )
    if "composite_score" in pool.columns:
        pool = pool.sort_values("composite_score", ascending=False, na_position="last")
    if top_n is not None and top_n > 0:
        pool = pool.head(top_n)

    chosen_models = models or ";".join(COMMERCIAL_SAFE_COFOLD_ENGINES)
    engine_tokens = [
        t.strip().lower()
        for t in chosen_models.replace(",", ";").split(";")
        if t.strip()
    ]
    if commercial_only and any(
        t in {"af3", "alphafold3", "alphafast"} for t in engine_tokens
    ):
        raise ValueError(
            f"Commercial-only guard blocked non-commercial AlphaFold 3 engine in models={chosen_models!r}. "
            "Use commercial 3-engine consensus boltz;openfold3;protenix (-bop) or pass --no-commercial-only."
        )

    # Check metal charge conservation for RLT complexes before burning GPU
    skipped_charge: list[str] = []
    if "metal_charge_ok" in pool.columns and not force:
        bad_mask = ~pool["metal_charge_ok"].fillna(True).astype(bool)
        if bad_mask.any():
            skipped_charge = pool.loc[bad_mask, "mol_idx"].astype(str).tolist()
            pool = pool.loc[~bad_mask].copy()

    out_p = Path(out_dir).expanduser().resolve()
    out_p.mkdir(parents=True, exist_ok=True)

    ligands_rows: list[dict[str, Any]] = []
    batch_rows: list[dict[str, Any]] = []
    for _, row in pool.iterrows():
        mid = str(row.get("mol_idx", ""))
        smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
        if not smi:
            continue
        ligands_rows.append({"id": mid, "smiles": smi})
        batch_row: dict[str, Any] = {
            "id": mid,
            "smiles": smi,
            "models": chosen_models,
            "n_models": int(n_models),
            "seeds": str(seeds),
        }
        if af3_json:
            batch_row["af3_json"] = str(af3_json)
        elif protein:
            batch_row["protein"] = str(protein)
        if ccd:
            batch_row["ccd"] = str(ccd)
        if (
            pd.notna(row.get("warhead_matched"))
            and str(row.get("warhead_matched")).strip()
        ):
            batch_row["warhead"] = str(row["warhead_matched"])
        batch_rows.append(batch_row)

    ligands_csv = out_p / "cofold_ligands.csv"
    batch_csv = out_p / "cofold_batch_manifest.csv"
    pd.DataFrame(ligands_rows).to_csv(ligands_csv, index=False)
    pd.DataFrame(batch_rows).to_csv(batch_csv, index=False)

    warnings: list[str] = []
    if skipped_charge:
        warnings.append(
            f"Excluded {len(skipped_charge)} RLT/metal complexes with broken formal charge conservation: {skipped_charge[:5]}."
        )
    if confidential and msa_mode.lower() == "auto":
        warnings.append(
            "CONFIDENTIALITY WARNING: --msa auto may query external MMseqs2 servers on cloud pools; precompute local MSA or pass --msa none/local."
        )

    manifest = {
        "target_tool": "cofoldkit",
        "source_registry": str(src_path),
        "exported_count": len(batch_rows),
        "commercial_only": commercial_only,
        "models": chosen_models,
        "msa_mode": msa_mode,
        "skipped_metal_charge_ids": skipped_charge,
        "warnings": warnings,
        "artifacts": {
            "ligands_csv": str(ligands_csv),
            "batch_manifest_csv": str(batch_csv),
        },
        "recommended_commands": {
            "boltz_screen_1xM": f"cofoldkit run {af3_json or protein or 'receptor.json'} {out_p / 'cofold_out'} -b --ligands {ligands_csv} --no_server",
            "consensus_batch": f"cofoldkit batch {batch_csv} {out_p / 'cofold_batch_out'} -bop --no_server",
        },
    }
    (out_p / "cofold_export_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def _extract_ligand_mol_from_structure(path: Path) -> Chem.Mol | None:
    """Read a ligand molecule from SDF or best non-polymer HETATM residue from CIF/PDB."""
    if not path.is_file():
        return None
    ext = path.suffix.lower()
    if ext == ".sdf":
        sup = Chem.SDMolSupplier(str(path), removeHs=False)
        for m in sup:
            if m is not None:
                return m
        return None
    if ext == ".pdb":
        return Chem.MolFromPDBFile(str(path), removeHs=False)
    return None


def _compute_consensus_rmsd(structure_paths: list[Path]) -> float | None:
    """Compute mean pairwise symmetry-corrected heavy-atom RMSD across available 3D ligand structures."""
    mols: list[Chem.Mol] = []
    for p in structure_paths:
        m = _extract_ligand_mol_from_structure(p)
        if m is not None:
            try:
                mols.append(Chem.RemoveHs(m))
            except Exception:
                mols.append(m)
    if len(mols) < 2:
        return None
    rmsds: list[float] = []
    for i in range(len(mols)):
        for j in range(i + 1, len(mols)):
            try:
                if mols[i].GetNumAtoms() == mols[j].GetNumAtoms():
                    val = float(rdMolAlign.GetBestRMS(mols[i], mols[j]))
                    rmsds.append(val)
            except Exception:
                continue
    return round(sum(rmsds) / len(rmsds), 3) if rmsds else None


def ingest_cofoldkit(
    source_path: str | Path,
    cofold_dir: str | Path,
    *,
    run_posebusters: bool = True,
) -> tuple[int, dict[str, Any]]:
    """Ingest CofoldKit batch_status.json and report.json outputs into FunnelKit registry with 3D QC."""
    src_path, df = _load_registry(source_path)
    cf_root = Path(cofold_dir).expanduser().resolve()
    if not cf_root.exists():
        raise FileNotFoundError(f"CofoldKit output path not found: {cf_root}")

    report_files: list[Path] = []
    if cf_root.is_file() and cf_root.name.endswith(".json"):
        report_files = [cf_root]
    else:
        report_files = sorted(cf_root.rglob("report.json"))

    batch_status_path = cf_root / "batch_status.json" if cf_root.is_dir() else None
    batch_failed_ids: set[str] = set()
    if batch_status_path and batch_status_path.is_file():
        try:
            bstat = json.loads(batch_status_path.read_text(encoding="utf-8"))
            entries = (
                bstat
                if isinstance(bstat, list)
                else bstat.get("jobs", bstat.get("items", []))
            )
            if isinstance(entries, dict):
                for k, v in entries.items():
                    st = str(v.get("status", "") if isinstance(v, dict) else v).lower()
                    if st in {"failed", "error", "timeout"}:
                        batch_failed_ids.add(str(k))
            elif isinstance(entries, list):
                for item in entries:
                    if isinstance(item, dict) and str(
                        item.get("status", "")
                    ).lower() in {"failed", "error", "timeout"}:
                        batch_failed_ids.add(
                            str(item.get("id") or item.get("mol_idx") or "")
                        )
        except Exception:
            pass

    ref_ik27_by_id = {
        str(row["mol_idx"]): str(row["inchikey_27"])
        for _, row in df.iterrows()
        if pd.notna(row.get("inchikey_27"))
    }

    parsed_by_id: dict[str, dict[str, Any]] = {}
    burette_files: list[dict[str, Any]] = []
    degraded_reasons: list[str] = []

    for rf in report_files:
        try:
            rep = json.loads(rf.read_text(encoding="utf-8"))
        except Exception:
            degraded_reasons.append(f"unreadable_report:{rf}")
            continue
        mol_id = str(
            rep.get("id") or rep.get("mol_idx") or rep.get("name") or rf.parent.name
        )
        engines_raw = rep.get("engines") or rep.get("models") or {}
        engines_ok: list[str] = []
        engines_failed: list[str] = []
        aff_y_vals: list[float] = []
        aff_prob_vals: list[float] = []
        iptm_vals: list[float] = []
        ipsae_vals: list[float] = []
        struct_paths: list[Path] = []
        sdf_paths: list[Path] = []
        receptor_path: Path | None = None

        def _collect_metrics(
            src_dict: dict[str, Any],
            base_dir: Path,
            aff_y_out: list[float],
            aff_prob_out: list[float],
            iptm_out: list[float],
            ipsae_out: list[float],
            structs_out: list[Path],
            sdfs_out: list[Path],
        ) -> None:
            nonlocal receptor_path
            y = src_dict.get("affinity_pred_value")
            if y is not None:
                try:
                    aff_y_out.append(float(y))
                except (TypeError, ValueError):
                    pass
            ap = src_dict.get("affinity_probability_binary")
            if ap is not None:
                try:
                    aff_prob_out.append(float(ap))
                except (TypeError, ValueError):
                    pass
            for k, bucket in (
                ("iptm", iptm_out),
                ("ipTM", iptm_out),
                ("ipsae", ipsae_out),
                ("ipSAE", ipsae_out),
            ):
                val = src_dict.get(k)
                if val is not None:
                    try:
                        bucket.append(float(val))
                    except (TypeError, ValueError):
                        pass
            for pk in (
                "structure",
                "cif",
                "cif_path",
                "best_structure",
                "ligand_sdf",
                "sdf_path",
            ):
                raw_p = src_dict.get(pk)
                if raw_p:
                    p = Path(str(raw_p))
                    if not p.is_absolute():
                        p = (base_dir / p).resolve()
                    if p.is_file():
                        structs_out.append(p)
                        if p.suffix.lower() == ".sdf":
                            sdfs_out.append(p)
            if src_dict.get("receptor_pdb") or src_dict.get("receptor_path"):
                rp = Path(
                    str(src_dict.get("receptor_pdb") or src_dict.get("receptor_path"))
                )
                if not rp.is_absolute():
                    rp = (base_dir / rp).resolve()
                if rp.is_file():
                    receptor_path = rp

        _collect_metrics(
            rep,
            rf.parent,
            aff_y_vals,
            aff_prob_vals,
            iptm_vals,
            ipsae_vals,
            struct_paths,
            sdf_paths,
        )
        if isinstance(engines_raw, dict):
            for eng_name, eng_data in engines_raw.items():
                if not isinstance(eng_data, dict):
                    continue
                st = str(eng_data.get("status", "ok")).lower()
                if st in {"failed", "error", "timeout"}:
                    engines_failed.append(eng_name)
                else:
                    engines_ok.append(eng_name)
                    _collect_metrics(
                        eng_data,
                        rf.parent,
                        aff_y_vals,
                        aff_prob_vals,
                        iptm_vals,
                        ipsae_vals,
                        struct_paths,
                        sdf_paths,
                    )

        # Boltz-2 affinity_pred_value y = log10(IC50 in uM): more negative = stronger => pIC50 = 6 - y
        best_y = min(aff_y_vals) if aff_y_vals else None
        cofold_pic50 = round(6.0 - best_y, 3) if best_y is not None else None
        cofold_aff_prob = round(max(aff_prob_vals), 4) if aff_prob_vals else None
        cofold_iptm = round(max(iptm_vals), 4) if iptm_vals else None
        cofold_ipsae = round(max(ipsae_vals), 4) if ipsae_vals else None
        consensus_rmsd = _compute_consensus_rmsd(sdf_paths)

        ik27_preserved: bool | None = None
        pb_pass: bool | None = None
        if sdf_paths:
            lig_mol = _extract_ligand_mol_from_structure(sdf_paths[0])
            if lig_mol is not None:
                try:
                    pose_ik27 = Chem.MolToInchiKey(Chem.RemoveHs(lig_mol))
                    expected_ik27 = ref_ik27_by_id.get(mol_id)
                    if expected_ik27 and pose_ik27:
                        ik27_preserved = pose_ik27 == expected_ik27
                except Exception:
                    pass
            if run_posebusters:
                try:
                    from posebusters import PoseBusters

                    mode = "dock" if receptor_path is not None else "mol"
                    buster = PoseBusters(config=mode)
                    res_df = (
                        buster.bust([str(sdf_paths[0])], None, str(receptor_path))
                        if mode == "dock"
                        else buster.bust([str(sdf_paths[0])])
                    )
                    bool_cols = [c for c in res_df.columns if res_df[c].dtype == bool]
                    pb_pass = (
                        bool(res_df[bool_cols].all(axis=1).iloc[0])
                        if bool_cols and len(res_df) > 0
                        else None
                    )
                except Exception:
                    pb_pass = None

        if engines_failed:
            degraded_reasons.append(f"{mol_id}:failed_engines={engines_failed}")

        primary_struct = str(struct_paths[0]) if struct_paths else None
        if primary_struct:
            burette_files.append(
                {
                    "mol_idx": mol_id,
                    "path": primary_struct,
                    "cofold_pic50": cofold_pic50,
                    "cofold_iptm": cofold_iptm,
                }
            )

        parsed_by_id[mol_id] = {
            "cofold_status": "failed"
            if (not engines_ok and engines_failed)
            else ("partial" if engines_failed else "ok"),
            "cofold_engines_ok": ";".join(engines_ok),
            "cofold_engines_failed": ";".join(engines_failed),
            "cofold_affinity_y": round(best_y, 4) if best_y is not None else None,
            "cofold_pic50": cofold_pic50,
            "cofold_affinity_prob": cofold_aff_prob,
            "cofold_iptm": cofold_iptm,
            "cofold_ipsae": cofold_ipsae,
            "cofold_consensus_rmsd": consensus_rmsd,
            "cofold_inchikey27_preserved": ik27_preserved,
            "cofold_posebusters_pass": pb_pass,
            "cofold_structure_path": primary_struct,
        }

    for fid in batch_failed_ids:
        if fid and fid not in parsed_by_id:
            degraded_reasons.append(f"{fid}:batch_status_failed")
            parsed_by_id[fid] = {
                "cofold_status": "failed",
                "cofold_engines_ok": "",
                "cofold_engines_failed": "all",
                "cofold_affinity_y": None,
                "cofold_pic50": None,
                "cofold_affinity_prob": None,
                "cofold_iptm": None,
                "cofold_ipsae": None,
                "cofold_consensus_rmsd": None,
                "cofold_inchikey27_preserved": None,
                "cofold_posebusters_pass": None,
                "cofold_structure_path": None,
            }

    out = df.copy()
    cols = (
        "cofold_status",
        "cofold_engines_ok",
        "cofold_engines_failed",
        "cofold_affinity_y",
        "cofold_pic50",
        "cofold_affinity_prob",
        "cofold_iptm",
        "cofold_ipsae",
        "cofold_consensus_rmsd",
        "cofold_inchikey27_preserved",
        "cofold_posebusters_pass",
        "cofold_structure_path",
    )
    for col in cols:
        out[col] = (
            out["mol_idx"]
            .astype(str)
            .map(lambda k, c=col: parsed_by_id.get(k, {}).get(c))
        )

    # Compute predicted LE and LLE from cofold_pic50
    cofold_le: list[float | None] = []
    cofold_lle: list[float | None] = []
    for _, row in out.iterrows():
        pic = row.get("cofold_pic50")
        if pd.isna(pic):
            cofold_le.append(None)
            cofold_lle.append(None)
            continue
        pic_f = float(pic)
        hac = row.get("n_heavy_atoms")
        le_v = (
            round(1.37 * pic_f / float(hac), 3)
            if pd.notna(hac) and float(hac) > 0
            else None
        )
        lip = (
            row.get("admet_logd74")
            if pd.notna(row.get("admet_logd74"))
            else (
                row.get("est_logd74")
                if pd.notna(row.get("est_logd74"))
                else row.get("clogp")
            )
        )
        lle_v = round(pic_f - float(lip), 3) if pd.notna(lip) else None
        cofold_le.append(le_v)
        cofold_lle.append(lle_v)
    out["cofold_le"] = cofold_le
    out["cofold_lle"] = cofold_lle

    saved = _save_registry(src_path, out)
    burette_json = src_path.parent / "burette_structures.json"
    burette_files.sort(
        key=lambda x: (x["cofold_pic50"] is not None, x["cofold_pic50"] or -999.0),
        reverse=True,
    )
    burette_json.write_text(
        json.dumps({"structures": burette_files}, indent=2) + "\n", encoding="utf-8"
    )

    exit_code = 2 if (degraded_reasons or not parsed_by_id) else 0
    summary = {
        "tool": "cofoldkit",
        "status": "degraded" if exit_code != 0 else "ok",
        "exit_code": exit_code,
        "reports_found": len(report_files),
        "ingested_count": len(parsed_by_id),
        "degraded_reasons": degraded_reasons,
        "burette_structures_json": str(burette_json),
        **saved,
    }
    (src_path.parent / "cofoldkit_ingest.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return exit_code, summary


def export_for_retrokit(
    source_path: str | Path,
    out_dir: str | Path,
    *,
    top_n: int = 30,
    include_in_stock: bool = False,
    engine: str = "retrochimera",
    stocks: list[str] | None = None,
    cro_inventory_smiles: list[str] | None = None,
    max_transforms: int = 6,
    time_limit: int = 120,
) -> dict[str, Any]:
    """Export non-in-stock finalists into valid RetrosynthesisSpec YAML files with SPPS bypass and RLT chelator stripping."""
    src_path, df = _load_registry(source_path)
    pool = (
        df[df["survived"].astype(bool)].copy()
        if "survived" in df.columns
        else df.copy()
    )
    if "composite_score" in pool.columns:
        pool = pool.sort_values("composite_score", ascending=False, na_position="last")
    if top_n > 0:
        pool = pool.head(top_n)

    out_p = Path(out_dir).expanduser().resolve()
    specs_dir = out_p / "specs"
    specs_dir.mkdir(parents=True, exist_ok=True)

    spec_files: list[str] = []
    spps_rows: list[dict[str, Any]] = []
    in_stock_skipped: list[str] = []
    rlt_stripped_notes: list[dict[str, Any]] = []

    for _, row in pool.iterrows():
        mid = str(row.get("mol_idx", ""))
        smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
        if not smi:
            continue
        mod = str(row.get("modality") or "small_molecule").lower()
        in_stock_exact = (
            bool(row.get("in_stock_exact", False))
            if pd.notna(row.get("in_stock_exact"))
            else False
        )

        if in_stock_exact and not include_in_stock:
            in_stock_skipped.append(mid)
            continue
        if mod == "peptide":
            spps_rows.append(
                {
                    "mol_idx": mid,
                    "smiles": smi,
                    "route": "SPPS",
                    "note": "Bypassed small-molecule CASP; route directly to SPPS.",
                }
            )
            continue

        target_smi = smi
        extra_opts: dict[str, Any] = {}
        if mod in {"rlt_chelator", "rlt-chelator", "organometallic"}:
            vec_smi, note = strip_rlt_chelator_to_vector(smi)
            target_smi = vec_smi
            extra_opts["rlt_chelator_conjugation_note"] = note
            rlt_stripped_notes.append(
                {"mol_idx": mid, "vector_smiles": vec_smi, "note": note}
            )
        if (
            mod == "covalent"
            and pd.notna(row.get("warhead_matched"))
            and str(row.get("warhead_matched")).strip()
        ):
            extra_opts["covalent_strategy"] = (
                f"install_{row['warhead_matched']}_warhead_late_stage"
            )

        spec = {
            "name": mid[:120],
            "smiles": target_smi,
            "engine": engine,
            "max_transforms": int(max_transforms),
            "time_limit": int(time_limit),
            "stocks": list(stocks or ["bldpharm", "public_catalogues"]),
            "inventory_smiles": list(cro_inventory_smiles or []),
            "solved_only": True,
            "fallback_engines": ["aizynthfinder"] if engine == "retrochimera" else [],
            "replan_unsupported": True,
            "max_replan_rounds": 2,
            "options": extra_opts,
        }
        safe_name = "".join(c if c.isalnum() or c in "._-" else "_" for c in mid)[:80]
        spec_path = specs_dir / f"{safe_name}.yaml"
        spec_path.write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
        spec_files.append(str(spec_path))

    spps_csv: Path | None = None
    if spps_rows:
        spps_csv = out_p / "spps_candidates.csv"
        pd.DataFrame(spps_rows).to_csv(spps_csv, index=False)

    batch_script = out_p / "run_retrokit_cluster.sh"
    script_lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        "# GUARD: RetroKit Docker CASP requires internal cluster GPU/CPU hosts (gauss/kolmogorov/lobachevsky/drug).",
        f"# FORBIDDEN POOLS (no Docker / internal registry): {', '.join(FORBIDDEN_DOCKER_POOLS)}",
        'if [[ "${FLEET_POOL:-}" =~ ^(molab|colab|kaggle)$ ]]; then',
        "  echo 'ERROR: RetroKit Docker CASP cannot run on molab/colab/kaggle pools.' >&2",
        "  exit 1",
        "fi",
        f'SPECS_DIR="{specs_dir}"',
        f'OUT_DIR="{out_p / "reports"}"',
        'mkdir -p "$OUT_DIR"',
        'echo "Ready to run RetroKit Docker CASP + postprocess (--precedents) + check (--image) for $(ls -1 "$SPECS_DIR"/*.yaml 2>/dev/null | wc -l) specs."',
    ]
    batch_script.write_text("\n".join(script_lines) + "\n", encoding="utf-8")

    manifest = {
        "target_tool": "retrokit",
        "source_registry": str(src_path),
        "casp_specs_exported": len(spec_files),
        "spps_bypassed_count": len(spps_rows),
        "in_stock_skipped_count": len(in_stock_skipped),
        "rlt_vectors_stripped": rlt_stripped_notes,
        "forbidden_compute_pools": list(FORBIDDEN_DOCKER_POOLS),
        "artifacts": {
            "specs_dir": str(specs_dir),
            "spec_files": spec_files,
            "spps_csv": str(spps_csv) if spps_csv else None,
            "cluster_script": str(batch_script),
        },
    }
    (out_p / "retrokit_export_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def ingest_retrokit(
    source_path: str | Path,
    retrokit_path: str | Path,
) -> tuple[int, dict[str, Any]]:
    """Ingest retrokit-report-v1 JSON file(s) with hard silent-failure audit for empty round_trip or unscored evidence."""
    src_path, df = _load_registry(source_path)
    rk_p = Path(retrokit_path).expanduser().resolve()
    if not rk_p.exists():
        raise FileNotFoundError(f"RetroKit report path not found: {rk_p}")

    report_files = [rk_p] if rk_p.is_file() else sorted(rk_p.rglob("*.json"))
    smi_to_id: dict[str, str] = {}
    ik27_to_id: dict[str, str] = {}
    for _, row in df.iterrows():
        mid = str(row["mol_idx"])
        smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
        if smi:
            smi_to_id[smi] = mid
        if pd.notna(row.get("inchikey_27")):
            ik27_to_id[str(row["inchikey_27"])] = mid

    parsed_by_id: dict[str, dict[str, Any]] = {}
    silent_failures: list[dict[str, Any]] = []
    reports_loaded = 0

    for rf in report_files:
        try:
            doc = json.loads(rf.read_text(encoding="utf-8"))
        except Exception:
            continue
        if (
            not isinstance(doc, dict)
            or doc.get("schema_version") != "retrokit-report-v1"
        ):
            continue
        reports_loaded += 1
        summary = doc.get("summary") or {}
        target_smi = doc.get("target_smiles")
        mol_id: str | None = None
        if isinstance(doc.get("parameters"), dict) and doc["parameters"].get("name"):
            cand = str(doc["parameters"]["name"])
            if cand in set(df["mol_idx"].astype(str)):
                mol_id = cand
        if mol_id is None and target_smi:
            t_mol = Chem.MolFromSmiles(str(target_smi))
            if t_mol is not None:
                t_can = Chem.MolToSmiles(t_mol, isomericSmiles=True, canonical=True)
                t_ik = Chem.MolToInchiKey(t_mol)
                mol_id = smi_to_id.get(t_can) or ik27_to_id.get(t_ik)
        if mol_id is None and rf.stem in set(df["mol_idx"].astype(str)):
            mol_id = rf.stem
        if mol_id is None:
            continue

        routes_total = int(summary.get("routes_total", 0) or 0)
        routes_solved = int(summary.get("routes_solved", 0) or 0)
        evidence = summary.get("evidence") or {}
        round_trip = summary.get("round_trip") or {}

        target_failures: list[str] = []
        if routes_total > 0:
            if not round_trip:
                target_failures.append(
                    "silent_failure:empty_round_trip_check_likely_swallowed_docker_error"
                )
            ev_keys = {str(k).lower() for k, v in evidence.items() if (v or 0) > 0}
            if not ev_keys or ev_keys == {"unscored"}:
                target_failures.append(
                    "silent_failure:evidence_unscored_precedents_db_omitted"
                )

        if target_failures:
            silent_failures.append(
                {"mol_idx": mol_id, "report": str(rf), "issues": target_failures}
            )

        rt_pass_count = sum(
            int(v)
            for k, v in round_trip.items()
            if str(k).lower() in {"pass", "passed", "ok", "exact", "verified"}
        )
        rt_total = sum(int(v) for v in round_trip.values())
        parsed_by_id[mol_id] = {
            "retro_status": "degraded"
            if target_failures
            else ("solved" if routes_solved > 0 else "unsolved"),
            "retro_routes_total": routes_total,
            "retro_routes_solved": routes_solved,
            "retro_best_lls": summary.get("best_lls"),
            "retro_min_steps": summary.get("min_steps"),
            "retro_min_material_ppg_usd": summary.get("min_material_ppg_usd"),
            "retro_evidence_json": json.dumps(evidence, sort_keys=True),
            "retro_round_trip_json": json.dumps(round_trip, sort_keys=True),
            "retro_round_trip_pass_rate": round(rt_pass_count / rt_total, 4)
            if rt_total > 0
            else None,
            "retro_audit_issues": "; ".join(target_failures),
        }

    out = df.copy()
    cols = (
        "retro_status",
        "retro_routes_total",
        "retro_routes_solved",
        "retro_best_lls",
        "retro_min_steps",
        "retro_min_material_ppg_usd",
        "retro_evidence_json",
        "retro_round_trip_json",
        "retro_round_trip_pass_rate",
        "retro_audit_issues",
    )
    for col in cols:
        out[col] = (
            out["mol_idx"]
            .astype(str)
            .map(lambda k, c=col: parsed_by_id.get(k, {}).get(c))
        )

    saved = _save_registry(src_path, out)
    exit_code = 2 if (silent_failures or reports_loaded == 0) else 0
    report_summary = {
        "tool": "retrokit",
        "status": "degraded" if exit_code != 0 else "ok",
        "exit_code": exit_code,
        "reports_loaded": reports_loaded,
        "ingested_count": len(parsed_by_id),
        "silent_failures": silent_failures,
        **saved,
    }
    (src_path.parent / "retrokit_ingest.json").write_text(
        json.dumps(report_summary, indent=2) + "\n", encoding="utf-8"
    )
    return exit_code, report_summary
