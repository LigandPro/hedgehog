"""FunnelKit execution engine: inspect, calibrate, run, and select with unified registry & manifest."""

from __future__ import annotations

import json
import math
import platform
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from hedgehog.funnelkit import __version__
from hedgehog.funnelkit.alerts import evaluate_dual_track_alerts
from hedgehog.funnelkit.cro import evaluate_cro_red_flags
from hedgehog.funnelkit.crosscheck import (
    run_admetforge_crosscheck,
    run_posebusters_crosscheck,
    run_retrokit_crosscheck,
)
from hedgehog.funnelkit.lilly_compat import resolve_lilly_backend
from hedgehog.funnelkit.medchem_scores import compute_physichem_and_medchem_scores
from hedgehog.funnelkit.modality import detect_modality
from hedgehog.funnelkit.modern_medchem import (
    evaluate_modern_motifs,
    summarize_modern_coverage,
)
from hedgehog.funnelkit.presets import FunnelPreset, get_preset
from hedgehog.funnelkit.selection import (
    assign_clusters_and_novelty,
    find_single_cut_mmp_pairs,
    select_diverse_shortlist,
    write_shortlist_sdf,
)
from hedgehog.funnelkit.settings import FunnelKitSettings, load_settings
from hedgehog.funnelkit.stock import StockCatalogIndex, compute_inchikeys

MANIFEST_SCHEMA_VERSION = "1.0.0"
EXIT_OK = 0
EXIT_ERROR = 1
EXIT_PARTIAL = 2

_LARGEST_FRAG = rdMolStandardize.LargestFragmentChooser()
_NORMALIZER = rdMolStandardize.Normalizer()
_REIONIZER = rdMolStandardize.Reionizer()
_METAL_DISCONNECTOR = rdMolStandardize.MetalDisconnector()


def _extract_p_activity(row: dict[str, Any]) -> float | None:
    lower = {str(k).lower(): v for k, v in row.items()}
    for key in ("pic50", "pki", "pkd", "pec50", "pactivity", "pchembl_value"):
        val = lower.get(key)
        if val is not None and pd.notna(val):
            try:
                return float(val)
            except (TypeError, ValueError):
                pass
    for key in ("ic50_um", "ki_um", "kd_um", "ec50_um", "activity_um"):
        val = lower.get(key)
        if val is not None and pd.notna(val):
            try:
                um = float(val)
                if um > 0:
                    return round(6.0 - math.log10(um), 4)
            except (TypeError, ValueError):
                pass
    return None


def load_input_records(
    path: str | Path, *, default_model: str | None = None
) -> list[dict[str, Any]]:
    """Read CSV/TSV/SMI/SDF input preserving every raw row (including empty/invalid SMILES)."""
    file_path = Path(path).expanduser().resolve()
    if not file_path.is_file():
        raise FileNotFoundError(f"Input molecule file not found: {file_path}")

    ext = file_path.suffix.lower().lstrip(".")
    model_fallback = default_model or file_path.stem
    records: list[dict[str, Any]] = []

    if ext == "sdf":
        supplier = Chem.SDMolSupplier(str(file_path), removeHs=False)
        for idx, mol in enumerate(supplier):
            if mol is None:
                records.append(
                    {
                        "input_row_idx": idx,
                        "mol_idx": f"{model_fallback}_{idx + 1}",
                        "model_name": model_fallback,
                        "smiles_raw": "",
                        "p_activity": None,
                    }
                )
                continue
            props = mol.GetPropsAsDict(includePrivate=False, includeComputed=False)
            name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
            mol_idx = str(
                props.get("mol_idx")
                or props.get("id")
                or name
                or f"{model_fallback}_{idx + 1}"
            )
            model_name = str(props.get("model_name") or model_fallback)
            try:
                smi = Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
            except Exception:
                smi = ""
            records.append(
                {
                    "input_row_idx": idx,
                    "mol_idx": mol_idx,
                    "model_name": model_name,
                    "smiles_raw": smi,
                    "p_activity": _extract_p_activity(props),
                }
            )
        return records

    if ext in {"smi", "smiles", "txt"}:
        with file_path.open(encoding="utf-8", errors="ignore") as handle:
            for idx, line in enumerate(handle):
                raw = line.strip()
                if not raw:
                    records.append(
                        {
                            "input_row_idx": idx,
                            "mol_idx": f"{model_fallback}_{idx + 1}",
                            "model_name": model_fallback,
                            "smiles_raw": "",
                            "p_activity": None,
                        }
                    )
                    continue
                parts = raw.split()
                smi = parts[0]
                mol_idx = parts[1] if len(parts) > 1 else f"{model_fallback}_{idx + 1}"
                records.append(
                    {
                        "input_row_idx": idx,
                        "mol_idx": mol_idx,
                        "model_name": model_fallback,
                        "smiles_raw": smi,
                        "p_activity": None,
                    }
                )
        return records

    sep = "\t" if ext == "tsv" else ","
    df = pd.read_csv(file_path, sep=sep, keep_default_na=False)
    lower_cols = {c.lower(): c for c in df.columns}
    smi_col = (
        lower_cols.get("smiles")
        or lower_cols.get("canonical_smiles")
        or lower_cols.get("smiles_std")
    )
    if smi_col is None and len(df.columns) == 1:
        df = pd.read_csv(file_path, sep=sep, header=None, keep_default_na=False)
        df.columns = ["smiles"]
        smi_col = "smiles"
        lower_cols = {"smiles": "smiles"}
    if smi_col is None:
        raise ValueError(
            f"Input file {file_path} is missing a SMILES column (columns={list(df.columns)})"
        )

    id_col = (
        lower_cols.get("mol_idx")
        or lower_cols.get("id")
        or lower_cols.get("compound_id")
        or lower_cols.get("name")
    )
    model_col = lower_cols.get("model_name") or lower_cols.get("generator")

    for idx, row in df.iterrows():
        row_dict = row.to_dict()
        raw_smi = str(row_dict.get(smi_col, "")).strip()
        if raw_smi.lower() in {"nan", "none", "null"}:
            raw_smi = ""
        mol_idx = str(row_dict.get(id_col, "")).strip() if id_col else ""
        if not mol_idx:
            mol_idx = f"{model_fallback}_{idx + 1}"
        model_name = (
            str(row_dict.get(model_col, "")).strip() if model_col else model_fallback
        )
        if not model_name:
            model_name = model_fallback
        records.append(
            {
                "input_row_idx": int(idx),
                "mol_idx": mol_idx,
                "model_name": model_name,
                "smiles_raw": raw_smi,
                "p_activity": _extract_p_activity(row_dict),
            }
        )
    return records


def standardize_molecule(
    smiles_raw: str,
    *,
    allow_metals: bool = False,
    keep_largest_fragment: bool = True,
) -> tuple[Chem.Mol | None, str | None, str | None]:
    """Parse and standardize one SMILES string preserving stereochemistry. Returns (mol, std_smiles, error_code)."""
    text = (smiles_raw or "").strip()
    if not text:
        return None, None, "empty_smiles"
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return None, None, "invalid_smiles"
    try:
        mol = Chem.RemoveHs(mol)
        if not allow_metals:
            mol = _METAL_DISCONNECTOR.Disconnect(mol)
        if keep_largest_fragment and len(Chem.GetMolFrags(mol)) > 1:
            mol = _LARGEST_FRAG.choose(mol)
        if not allow_metals:
            mol = _NORMALIZER.normalize(mol)
            mol = _REIONIZER.reionize(mol)
        Chem.SanitizeMol(mol)
        std_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        return mol, std_smi, None
    except Exception:
        return None, None, "standardization_failed"


def _has_radicals(mol: Chem.Mol) -> bool:
    return any(atom.GetNumRadicalElectrons() > 0 for atom in mol.GetAtoms())


def _disallowed_elements(mol: Chem.Mol, allowed: tuple[str, ...]) -> list[str]:
    allowed_set = set(allowed)
    return sorted(
        {
            atom.GetSymbol()
            for atom in mol.GetAtoms()
            if atom.GetSymbol() not in allowed_set
        }
    )


def _compute_composite_score(
    row: dict[str, Any],
    preset: FunnelPreset,
) -> float:
    weights = preset.ranking_weights or {
        "qed": 0.30,
        "sa_desirability": 0.20,
        "stock_bonus": 0.20,
        "alert_cleanliness": 0.20,
        "modern_motif_bonus": 0.10,
    }
    qed_val = float(row.get("qed") or 0.0)
    sa_raw = row.get("sa_score")
    if sa_raw is None:
        sa_des = 0.5
    else:
        sa_des = max(0.0, min(1.0, (10.0 - float(sa_raw)) / 9.0))
    if row.get("in_stock_exact"):
        sa_des = max(sa_des, 0.95)
        stock_bonus = 1.0
    elif row.get("in_stock_core"):
        sa_des = max(sa_des, 0.80)
        stock_bonus = 0.65
    else:
        stock_bonus = 0.0

    n_alerts = int(row.get("alerts_masked_count") or 0)
    n_cro = int(row.get("cro_red_flag_count") or 0)
    alert_clean = max(0.0, 1.0 - 0.12 * n_alerts - 0.15 * n_cro)
    modern_bonus = 1.0 if int(row.get("modern_motif_count") or 0) > 0 else 0.0
    cns_norm = max(0.0, min(1.0, float(row.get("cns_mpo") or 0.0) / 6.0))

    components = {
        "qed": qed_val,
        "sa_desirability": sa_des,
        "stock_bonus": stock_bonus,
        "alert_cleanliness": alert_clean,
        "modern_motif_bonus": modern_bonus,
        "cns_mpo_norm": cns_norm,
    }
    total_w = sum(weights.values()) or 1.0
    score = sum(weights.get(k, 0.0) * components.get(k, 0.0) for k in weights) / total_w
    return round(score, 4)


def inspect_molecules(
    targets: list[str],
    *,
    preset_name: str = "hit-triage",
    allow_warheads: list[str] | None = None,
    lilly_backend: str = "auto",
    settings: FunnelKitSettings | None = None,
    stock_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Zero-folder instant inspection for one or more SMILES strings or molecule files."""
    cfg = settings or load_settings()
    preset = get_preset(preset_name)
    eff_lilly = resolve_lilly_backend(lilly_backend)
    stock_index = StockCatalogIndex(
        stock_dir=cfg.resolve_stock_dir(stock_dir),
        buyables_sqlite=cfg.resolve_buyables_sqlite(),
    ).load()

    items: list[dict[str, Any]] = []
    for idx, target in enumerate(targets):
        p = Path(target).expanduser()
        if p.is_file():
            items.extend(load_input_records(p))
        else:
            items.append(
                {
                    "input_row_idx": idx,
                    "mol_idx": f"inspect_{idx + 1}",
                    "model_name": "inspect",
                    "smiles_raw": target,
                    "p_activity": None,
                }
            )

    warheads = list(allow_warheads or [])
    if preset.enable_warhead_masking and not warheads:
        warheads = [
            "acrylamide",
            "chloroacetamide",
            "vinyl_sulfone",
            "nitrile",
            "sulfonyl_fluoride",
            "epoxide",
        ]

    parsed_entries: list[
        tuple[
            dict[str, Any],
            Chem.Mol | None,
            str | None,
            str | None,
            tuple[str | None, str | None, str | None, str | None],
        ]
    ] = []
    for item in items:
        mol, std_smi, err = standardize_molecule(
            item["smiles_raw"],
            allow_metals=preset.allow_metals,
            keep_largest_fragment=preset.require_single_fragment,
        )
        iks = compute_inchikeys(mol)
        parsed_entries.append((item, mol, std_smi, err, iks))

    stock_hits = stock_index.lookup_batch(
        [(e[4][0], e[4][1], e[4][3]) for e in parsed_entries]
    )

    results: list[dict[str, Any]] = []
    for (item, mol, std_smi, err, (ik, ik14, murcko_smi, _murcko_ik14)), st in zip(
        parsed_entries, stock_hits
    ):
        mod = detect_modality(mol)
        scores = compute_physichem_and_medchem_scores(
            mol, p_activity=item.get("p_activity")
        )
        alerts = evaluate_dual_track_alerts(
            mol,
            allow_warheads=warheads,
            lilly_cutoff=preset.lilly_demerit_cutoff,
            lilly_backend=eff_lilly,
            include_atom_indices=True,
        )
        modern = evaluate_modern_motifs(mol)
        cro = evaluate_cro_red_flags(
            mol,
            in_stock_exact=st["in_stock_exact"],
            in_stock_core=st["in_stock_core"],
        )
        results.append(
            {
                "mol_idx": item["mol_idx"],
                "smiles_raw": item["smiles_raw"],
                "smiles_std": std_smi,
                "parse_ok": mol is not None,
                "parse_error": err,
                "inchikey": ik,
                "inchikey_14": ik14,
                "murcko_smiles": murcko_smi,
                "modality": mod.to_dict(),
                "physichem": scores,
                "alerts": alerts,
                "modern_medchem": modern,
                "stock": st,
                "cro": cro,
            }
        )

    return {
        "funnelkit_version": __version__,
        "preset": preset.name,
        "lilly_backend": eff_lilly,
        "stock_sources_loaded": stock_index.sources,
        "count": len(results),
        "molecules": results,
    }


def _evaluate_record_gates(
    *,
    mol: Chem.Mol | None,
    parse_error: str | None,
    raw_smiles: str,
    preset: FunnelPreset,
    mod_dict: dict[str, Any],
    scores: dict[str, Any],
    alerts: dict[str, Any],
    effective_bounds: dict[str, tuple[float | None, float | None]],
) -> tuple[bool, str | None, str | None, str | None, list[str]]:
    """Evaluate all hard gates and return (survived, first_stage, first_code, first_reason, all_failed_rules)."""
    failed_rules: list[str] = []
    first_stage: str | None = None
    first_code: str | None = None
    first_reason: str | None = None

    def _fail(stage: str, code: str, reason: str) -> None:
        nonlocal first_stage, first_code, first_reason
        failed_rules.append(code)
        if first_stage is None:
            first_stage, first_code, first_reason = stage, code, reason

    if mol is None:
        _fail(
            "stage0_parse",
            parse_error or "invalid_smiles",
            f"Failed to parse/standardize SMILES: {raw_smiles!r}",
        )
        return False, first_stage, first_code, first_reason, failed_rules

    if _has_radicals(mol):
        _fail(
            "stage0_invariants",
            "radical_detected",
            "Molecule contains radical electrons",
        )
    bad_elems = _disallowed_elements(mol, preset.allowed_atoms)
    if bad_elems:
        _fail(
            "stage0_invariants",
            f"disallowed_elements:{','.join(bad_elems)}",
            f"Disallowed elements: {bad_elems}",
        )
    if preset.require_single_fragment and len(Chem.GetMolFrags(mol)) > 1:
        _fail(
            "stage0_invariants",
            "multi_fragment",
            "Molecule contains multiple disconnected fragments",
        )
    if preset.check_metal_charge_conservation and not mod_dict.get(
        "metal_charge_ok", True
    ):
        issues = "; ".join(mod_dict.get("metal_charge_issues") or [])
        _fail(
            "stage0_modality",
            "metal_charge_conservation_failed",
            issues or "Metal complex formal charge error",
        )

    for key, (low, high) in effective_bounds.items():
        val = scores.get(key)
        if val is None:
            continue
        if low is not None and val < low:
            _fail("stage1_descriptors", f"desc_low:{key}", f"{key}={val} < min {low}")
        if high is not None and val > high:
            _fail("stage1_descriptors", f"desc_high:{key}", f"{key}={val} > max {high}")

    eff = alerts.get("effective") or {}
    if preset.enforce_pains and eff.get("pains_hit"):
        _fail("stage2_alerts", "alert:PAINS", "Matched PAINS structural alert")
    if preset.enforce_nibr and (
        not eff.get("nibr_pass", True)
        or int(eff.get("nibr_severity", 0)) >= preset.nibr_max_severity
    ):
        _fail(
            "stage2_alerts",
            "alert:NIBR",
            f"NIBR severity={eff.get('nibr_severity')} pass={eff.get('nibr_pass')}",
        )
    if preset.enforce_lilly and not eff.get("lilly_pass", True):
        _fail(
            "stage2_alerts",
            "alert:Lilly",
            f"Lilly demerit={eff.get('lilly_demerit')} ({eff.get('lilly_backend')})",
        )
    if (
        preset.enforce_molgraph
        and int(eff.get("molgraph_severity", 0)) >= preset.molgraph_max_severity
    ):
        _fail(
            "stage2_alerts",
            "alert:MolGraph",
            f"MolGraph severity={eff.get('molgraph_severity')} >= {preset.molgraph_max_severity}",
        )
    if preset.enforce_protecting_groups and eff.get("protecting_group_hit"):
        _fail(
            "stage2_alerts",
            "alert:ProtectingGroup",
            "Residual protecting group detected",
        )
    undef = int(eff.get("undefined_stereocenters", 0))
    if undef > preset.max_undefined_stereo:
        _fail(
            "stage2_alerts",
            "alert:UndefinedStereo",
            f"Undefined stereocenters={undef} > max {preset.max_undefined_stereo}",
        )

    return first_stage is None, first_stage, first_code, first_reason, failed_rules


def run_funnel(
    mols_path: str | Path,
    out_dir: str | Path,
    *,
    preset_name: str = "hit-triage",
    modality_override: str | None = None,
    allow_warheads: list[str] | None = None,
    reference_actives_path: str | Path | None = None,
    patent_table_path: str | Path | None = None,
    crosschecks: list[str] | None = None,
    pose_sdf_path: str | Path | None = None,
    sample_size: int | None = None,
    lilly_backend: str = "auto",
    tanimoto_radius: float = 0.35,
    stock_dir: str | Path | None = None,
    site_config: str | Path | None = None,
    overwrite: bool = False,
    resume: bool = False,
) -> tuple[int, dict[str, Any]]:
    """Execute the deterministic FunnelKit pipeline and return (exit_code, manifest)."""
    started_at = datetime.now(timezone.utc)
    settings = load_settings(site_config)
    preset = get_preset(preset_name)
    eff_lilly = resolve_lilly_backend(lilly_backend)

    out_path = Path(out_dir).expanduser().resolve()
    manifest_path = out_path / "manifest.json"
    registry_csv = out_path / "molecules.csv"
    if out_path.exists() and any(out_path.iterdir()):
        if resume and manifest_path.is_file() and registry_csv.is_file():
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
            existing["resumed_from_cache"] = True
            return int(existing.get("exit_code", EXIT_OK)), existing
        if not overwrite:
            raise FileExistsError(
                f"Output directory {out_path} is non-empty. Pass --overwrite or --resume."
            )
    out_path.mkdir(parents=True, exist_ok=True)

    records = load_input_records(mols_path)
    total_input = len(records)
    if sample_size is not None and sample_size > 0 and len(records) > sample_size:
        records = records[:sample_size]

    effective_bounds = dict(preset.descriptor_bounds)
    ref_smiles_pairs: list[tuple[str, str]] = []
    if reference_actives_path:
        ref_recs = load_input_records(reference_actives_path)
        ref_scores_by_key: dict[str, list[float]] = {}
        for r in ref_recs:
            rmol, rstd, _ = standardize_molecule(
                r["smiles_raw"],
                allow_metals=preset.allow_metals,
                keep_largest_fragment=preset.require_single_fragment,
            )
            if rmol is not None and rstd:
                ref_smiles_pairs.append((r["mol_idx"], rstd))
                rscores = compute_physichem_and_medchem_scores(rmol)
                for k in effective_bounds:
                    v = rscores.get(k)
                    if v is not None:
                        ref_scores_by_key.setdefault(k, []).append(float(v))
        for k, (low, high) in list(effective_bounds.items()):
            vals = ref_scores_by_key.get(k)
            if not vals:
                continue
            new_low = min(low, min(vals)) if low is not None else None
            new_high = max(high, max(vals)) if high is not None else None
            effective_bounds[k] = (new_low, new_high)

    if patent_table_path:
        pat_recs = load_input_records(patent_table_path)
        for r in pat_recs:
            if r["smiles_raw"]:
                ref_smiles_pairs.append((f"patent:{r['mol_idx']}", r["smiles_raw"]))

    warheads = list(allow_warheads or [])
    if preset.enable_warhead_masking and not warheads:
        warheads = [
            "acrylamide",
            "chloroacetamide",
            "vinyl_sulfone",
            "nitrile",
            "sulfonyl_fluoride",
            "epoxide",
        ]

    stock_index = StockCatalogIndex(
        stock_dir=settings.resolve_stock_dir(stock_dir),
        buyables_sqlite=settings.resolve_buyables_sqlite(),
    ).load()

    parsed: list[
        tuple[
            dict[str, Any],
            Chem.Mol | None,
            str | None,
            str | None,
            tuple[str | None, str | None, str | None, str | None],
        ]
    ] = []
    for rec in records:
        mol, std_smi, err = standardize_molecule(
            rec["smiles_raw"],
            allow_metals=preset.allow_metals,
            keep_largest_fragment=preset.require_single_fragment,
        )
        iks = compute_inchikeys(mol)
        parsed.append((rec, mol, std_smi, err, iks))

    stock_hits = (
        stock_index.lookup_batch([(p[4][0], p[4][1], p[4][3]) for p in parsed])
        if preset.compute_stock_triage
        else [
            {
                "in_stock_exact": False,
                "in_stock_connectivity": False,
                "in_stock_core": False,
                "stock_sources": [],
                "core_stock_sources": [],
            }
            for _ in parsed
        ]
    )

    registry_rows: list[dict[str, Any]] = []
    modern_records_for_summary: list[dict[str, Any]] = []
    seen_std_smiles_by_model: dict[str, set[str]] = {}
    duplicate_count = 0

    for (rec, mol, std_smi, err, (ik, ik14, murcko_smi, _murcko_ik14)), st in zip(
        parsed, stock_hits
    ):
        model_name = rec["model_name"]
        is_duplicate = False
        if std_smi:
            model_seen = seen_std_smiles_by_model.setdefault(model_name, set())
            if std_smi in model_seen:
                is_duplicate = True
                duplicate_count += 1
            else:
                model_seen.add(std_smi)

        mod = detect_modality(mol)
        mod_dict = mod.to_dict()
        eff_modality = modality_override or mod.primary_modality
        scores = compute_physichem_and_medchem_scores(
            mol, p_activity=rec.get("p_activity")
        )
        alerts = evaluate_dual_track_alerts(
            mol,
            allow_warheads=warheads,
            lilly_cutoff=preset.lilly_demerit_cutoff,
            lilly_backend=eff_lilly,
            include_atom_indices=False,
        )
        modern = (
            evaluate_modern_motifs(mol)
            if preset.compute_modern_medchem
            else {
                "design_motifs": [],
                "design_families": [],
                "context_motifs": [],
                "exclude_motifs": [],
                "modern_motif_count": 0,
                "topology_key": "ACYCLIC",
            }
        )
        if mol is not None:
            modern_records_for_summary.append(modern)

        cro = (
            evaluate_cro_red_flags(
                mol,
                in_stock_exact=st["in_stock_exact"],
                in_stock_core=st["in_stock_core"],
            )
            if preset.compute_cro_flags
            else {
                "cro_red_flags": [],
                "cro_red_flag_count": 0,
                "dsc_n_ratio": None,
                "chiral_centers_total": 0,
                "chiral_centers_undefined": 0,
                "stereoisomer_count": 1,
                "stock_mitigates_complexity": False,
            }
        )

        survived, rej_stage, rej_code, rej_reason, failed_rules = (
            _evaluate_record_gates(
                mol=mol,
                parse_error=err,
                raw_smiles=rec["smiles_raw"],
                preset=preset,
                mod_dict=mod_dict,
                scores=scores,
                alerts=alerts,
                effective_bounds=effective_bounds,
            )
        )
        if survived and is_duplicate:
            survived = False
            rej_stage = "stage0_dedup"
            rej_code = "duplicate_in_model"
            rej_reason = "Duplicate standardized SMILES within model"
            failed_rules.append("duplicate_in_model")

        raw_al = alerts.get("raw") or {}
        eff_al = alerts.get("effective") or {}
        row: dict[str, Any] = {
            "input_row_idx": rec["input_row_idx"],
            "mol_idx": rec["mol_idx"],
            "model_name": model_name,
            "smiles_raw": rec["smiles_raw"],
            "smiles_std": std_smi,
            "parse_ok": mol is not None,
            "is_duplicate": is_duplicate,
            "inchikey": ik,
            "inchikey_14": ik14,
            "murcko_smiles": murcko_smi,
            "modality": eff_modality,
            "modality_flags": ";".join(mod.flags),
            "formal_charge": mod.formal_charge,
            "metal_charge_ok": mod.metal_charge_ok,
            "survived": survived,
            "rejected_stage": rej_stage,
            "rejection_code": rej_code,
            "rejection_reason": rej_reason,
            "all_failed_rules": ";".join(failed_rules),
            **scores,
            "alerts_raw_count": raw_al.get("total_common_alert_hits", 0),
            "alerts_masked_count": eff_al.get("total_common_alert_hits", 0),
            "pains_hit": eff_al.get("pains_hit", False),
            "nibr_severity": eff_al.get("nibr_severity", 0),
            "molgraph_severity": eff_al.get("molgraph_severity", 0),
            "lilly_demerit": eff_al.get("lilly_demerit"),
            "lilly_backend": eff_al.get("lilly_backend", eff_lilly),
            "warhead_masked": alerts.get("warhead_masked", False),
            "warhead_matched": alerts.get("warhead_matched"),
            "assay_risk_flags": ";".join(alerts.get("assay_risk_flags") or []),
            "modern_motif_count": modern.get("modern_motif_count", 0),
            "modern_families": ";".join(modern.get("design_families") or []),
            "modern_motifs": ";".join(modern.get("design_motifs") or []),
            "topology_key": modern.get("topology_key"),
            "in_stock_exact": st["in_stock_exact"],
            "in_stock_connectivity": st["in_stock_connectivity"],
            "in_stock_core": st["in_stock_core"],
            "stock_sources": ";".join(st["stock_sources"]),
            "core_stock_sources": ";".join(st["core_stock_sources"]),
            "cro_red_flags": ";".join(cro["cro_red_flags"]),
            "cro_red_flag_count": cro["cro_red_flag_count"],
            "dsc_n_ratio": cro["dsc_n_ratio"],
            "chiral_centers_total": cro["chiral_centers_total"],
            "chiral_centers_undefined": cro["chiral_centers_undefined"],
            "stock_mitigates_complexity": cro["stock_mitigates_complexity"],
        }
        row["composite_score"] = (
            _compute_composite_score(row, preset) if mol is not None else 0.0
        )
        registry_rows.append(row)

    registry_df = pd.DataFrame(registry_rows)
    if not registry_df.empty:
        registry_df = assign_clusters_and_novelty(
            registry_df,
            tanimoto_radius=tanimoto_radius,
            reference_smiles=ref_smiles_pairs or None,
        )

    crosscheck_reports: list[dict[str, Any]] = []
    degraded_oracles: list[dict[str, Any]] = []
    for oracle in [c.strip().lower() for c in (crosschecks or []) if c.strip()]:
        if oracle == "admetforge":
            registry_df, rep = run_admetforge_crosscheck(registry_df, settings)
            crosscheck_reports.append(rep)
            if rep.get("status") == "degraded":
                degraded_oracles.append(rep)
        elif oracle == "retrokit":
            registry_df, rep = run_retrokit_crosscheck(registry_df, settings)
            crosscheck_reports.append(rep)
            if rep.get("status") == "degraded":
                degraded_oracles.append(rep)
        elif oracle in {"posebusters", "cofoldkit"}:
            ik_map = {
                str(r["mol_idx"]): str(r["inchikey"])
                for _, r in registry_df.iterrows()
                if pd.notna(r.get("inchikey"))
            }
            sdf = Path(pose_sdf_path).expanduser().resolve() if pose_sdf_path else None
            rep = run_posebusters_crosscheck(sdf, reference_inchikey_map=ik_map)
            crosscheck_reports.append(rep)
            if rep.get("status") == "degraded":
                degraded_oracles.append(rep)
        else:
            rep = {
                "oracle": oracle,
                "status": "degraded",
                "reason": f"Unknown crosscheck oracle {oracle!r}",
            }
            crosscheck_reports.append(rep)
            degraded_oracles.append(rep)

    registry_df.to_csv(registry_csv, index=False)
    parquet_path: Path | None = out_path / "molecules.parquet"
    try:
        registry_df.to_parquet(parquet_path, index=False)
    except Exception:
        parquet_path = None

    survived_df = (
        registry_df[registry_df["survived"].astype(bool)].sort_values(
            "composite_score", ascending=False
        )
        if not registry_df.empty
        else registry_df
    )
    rejected_df = (
        registry_df[~registry_df["survived"].astype(bool)]
        if not registry_df.empty
        else registry_df
    )
    survived_csv = out_path / "survived.csv"
    rejected_csv = out_path / "rejected.csv"
    survived_df.to_csv(survived_csv, index=False)
    rejected_df.to_csv(rejected_csv, index=False)

    n_processed = len(registry_df)
    n_parse_ok = int(registry_df["parse_ok"].sum()) if n_processed else 0
    n_unique_valid = n_parse_ok - duplicate_count
    n_survived = len(survived_df)
    stage_drop_counts = (
        Counter(rejected_df["rejected_stage"].dropna().astype(str))
        if len(rejected_df)
        else Counter()
    )
    code_drop_counts = (
        Counter(rejected_df["rejection_code"].dropna().astype(str))
        if len(rejected_df)
        else Counter()
    )

    per_model: dict[str, dict[str, Any]] = {}
    if not registry_df.empty:
        for m_name, grp in registry_df.groupby("model_name", sort=True):
            m_in = len(grp)
            m_valid = int(grp["parse_ok"].sum())
            m_surv = int(grp["survived"].sum())
            per_model[str(m_name)] = {
                "input": m_in,
                "parse_valid": m_valid,
                "survived": m_surv,
                "survival_rate": round(m_surv / max(1, m_in), 4),
            }

    modern_summary = (
        summarize_modern_coverage(
            modern_records_for_summary, total_attempts=max(1, n_processed)
        )
        if preset.compute_modern_medchem
        else None
    )

    exit_code = EXIT_PARTIAL if degraded_oracles else EXIT_OK
    finished_at = datetime.now(timezone.utc)
    manifest: dict[str, Any] = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "funnelkit_version": __version__,
        "exit_code": exit_code,
        "status": "partial" if degraded_oracles else "ok",
        "started_at": started_at.isoformat(),
        "finished_at": finished_at.isoformat(),
        "elapsed_seconds": round((finished_at - started_at).total_seconds(), 3),
        "platform": {
            "system": platform.system(),
            "machine": platform.machine(),
            "python": sys.version.split()[0],
        },
        "preset": preset.name,
        "modality_override": modality_override,
        "allow_warheads": warheads,
        "lilly_backend": eff_lilly,
        "stock_sources": stock_index.sources,
        "site_config_sources": settings.sources,
        "input_path": str(Path(mols_path).expanduser().resolve()),
        "sample_size_applied": sample_size,
        "counts": {
            "total_input_rows": total_input,
            "processed_rows": n_processed,
            "parse_valid": n_parse_ok,
            "duplicates_within_model": duplicate_count,
            "unique_valid": n_unique_valid,
            "survived": n_survived,
            "rejected": len(rejected_df),
            "survival_rate_of_total": round(n_survived / max(1, n_processed), 4),
            "survival_rate_of_valid": round(n_survived / max(1, n_parse_ok), 4),
        },
        "drops_by_stage": dict(stage_drop_counts),
        "top_rejection_codes": [
            {"code": k, "count": v} for k, v in code_drop_counts.most_common(15)
        ],
        "per_model": per_model,
        "modern_medchem_summary": modern_summary,
        "crosschecks": crosscheck_reports,
        "degraded_oracles": degraded_oracles,
        "artifacts": {
            "out_dir": str(out_path),
            "manifest_json": str(manifest_path),
            "registry_csv": str(registry_csv),
            "registry_parquet": str(parquet_path) if parquet_path else None,
            "survived_csv": str(survived_csv),
            "rejected_csv": str(rejected_csv),
        },
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return exit_code, manifest


def calibrate_preset(
    actives_path: str | Path,
    *,
    decoys_path: str | Path | None = None,
    preset_name: str = "hit-triage",
    allow_warheads: list[str] | None = None,
    lilly_backend: str = "auto",
    out_dir: str | Path | None = None,
    site_config: str | Path | None = None,
) -> dict[str, Any]:
    """Batch-0 calibration: audit active survival, decoy rejection, and rules cutting the active series."""
    preset = get_preset(preset_name)
    eff_lilly = resolve_lilly_backend(lilly_backend)
    warheads = list(allow_warheads or [])
    if preset.enable_warhead_masking and not warheads:
        warheads = [
            "acrylamide",
            "chloroacetamide",
            "vinyl_sulfone",
            "nitrile",
            "sulfonyl_fluoride",
            "epoxide",
        ]

    def _eval_set(file_path: str | Path) -> dict[str, Any]:
        recs = load_input_records(file_path)
        n_total = len(recs)
        n_survived = 0
        rule_hits: Counter[str] = Counter()
        cut_examples: list[dict[str, Any]] = []
        for rec in recs:
            mol, std_smi, err = standardize_molecule(
                rec["smiles_raw"],
                allow_metals=preset.allow_metals,
                keep_largest_fragment=preset.require_single_fragment,
            )
            mod = detect_modality(mol)
            scores = compute_physichem_and_medchem_scores(mol)
            alerts = evaluate_dual_track_alerts(
                mol,
                allow_warheads=warheads,
                lilly_cutoff=preset.lilly_demerit_cutoff,
                lilly_backend=eff_lilly,
            )
            ok, stage, code, reason, failed = _evaluate_record_gates(
                mol=mol,
                parse_error=err,
                raw_smiles=rec["smiles_raw"],
                preset=preset,
                mod_dict=mod.to_dict(),
                scores=scores,
                alerts=alerts,
                effective_bounds=preset.descriptor_bounds,
            )
            if ok:
                n_survived += 1
            else:
                for rule in failed:
                    rule_hits[rule] += 1
                if len(cut_examples) < 10:
                    cut_examples.append(
                        {
                            "mol_idx": rec["mol_idx"],
                            "smiles": std_smi or rec["smiles_raw"],
                            "modality": mod.primary_modality,
                            "first_rejection": code,
                            "failed_rules": failed,
                        }
                    )
        return {
            "total": n_total,
            "survived": n_survived,
            "rejected": n_total - n_survived,
            "survival_rate": round(n_survived / max(1, n_total), 4),
            "rejection_rate": round((n_total - n_survived) / max(1, n_total), 4),
            "rules_cutting_set": [
                {"rule": k, "count": v} for k, v in rule_hits.most_common(15)
            ],
            "sample_rejected": cut_examples,
        }

    actives_report = _eval_set(actives_path)
    decoys_report = _eval_set(decoys_path) if decoys_path else None

    recommendations: list[str] = []
    for item in actives_report["rules_cutting_set"][:5]:
        rule = item["rule"]
        if rule.startswith("desc_"):
            recommendations.append(
                f"Pass --reference-actives {actives_path} to expand {rule} bounds automatically."
            )
        elif rule in {"alert:Lilly", "alert:NIBR"}:
            recommendations.append(
                "If actives carry an intentional covalent warhead, use --preset covalent or --allow-warhead <name>."
            )
        elif rule == "alert:PAINS":
            recommendations.append(
                "Inspect PAINS hits on actives with funnelkit inspect before disabling PAINS globally."
            )
        elif (
            rule.startswith("disallowed_elements")
            or rule == "metal_charge_conservation_failed"
        ):
            recommendations.append(
                "Switch to --preset peptide-rlt for metallated chelators or peptide conjugates."
            )

    enrichment: float | None = None
    if decoys_report is not None:
        d_surv = decoys_report["survival_rate"]
        a_surv = actives_report["survival_rate"]
        enrichment = (
            round(a_surv / d_surv, 3)
            if d_surv > 0
            else (float("inf") if a_surv > 0 else 0.0)
        )

    report = {
        "funnelkit_version": __version__,
        "preset": preset.name,
        "lilly_backend": eff_lilly,
        "actives": actives_report,
        "decoys": decoys_report,
        "enrichment_ratio": None if enrichment == float("inf") else enrichment,
        "enrichment_infinite": enrichment == float("inf"),
        "recommendations": list(dict.fromkeys(recommendations)),
    }
    if out_dir:
        target_dir = Path(out_dir).expanduser().resolve()
        target_dir.mkdir(parents=True, exist_ok=True)
        (target_dir / "calibration.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8"
        )
    return report


def select_candidates(
    source_path: str | Path,
    *,
    n_select: int = 24,
    max_per_scaffold: int = 2,
    max_per_cluster: int = 2,
    tanimoto_radius: float = 0.35,
    score_column: str = "composite_score",
    compute_mmp: bool = True,
    out_dir: str | Path | None = None,
    sdf_path: str | Path | None = None,
) -> dict[str, Any]:
    """Select diverse top-N candidates from a FunnelKit run directory or registry CSV/Parquet."""
    src = Path(source_path).expanduser().resolve()
    if src.is_dir():
        candidate_csv = src / "molecules.csv"
        if not candidate_csv.is_file():
            candidate_csv = src / "survived.csv"
        src = candidate_csv
    if not src.is_file():
        raise FileNotFoundError(f"Registry file not found: {src}")

    df = pd.read_parquet(src) if src.suffix.lower() == ".parquet" else pd.read_csv(src)
    selected = select_diverse_shortlist(
        df,
        n_select=n_select,
        max_per_scaffold=max_per_scaffold,
        max_per_cluster=max_per_cluster,
        tanimoto_radius=tanimoto_radius,
        score_column=score_column,
        only_survived=True,
    )
    mmp_pairs = (
        find_single_cut_mmp_pairs(selected)
        if (compute_mmp and not selected.empty)
        else []
    )

    artifacts: dict[str, str | None] = {
        "selected_csv": None,
        "mmp_pairs_json": None,
        "selected_sdf": None,
    }
    if out_dir:
        out_p = Path(out_dir).expanduser().resolve()
        out_p.mkdir(parents=True, exist_ok=True)
        sel_csv = out_p / "selected.csv"
        selected.to_csv(sel_csv, index=False)
        artifacts["selected_csv"] = str(sel_csv)
        if compute_mmp:
            mmp_file = out_p / "mmp_pairs.json"
            mmp_file.write_text(
                json.dumps(mmp_pairs, indent=2) + "\n", encoding="utf-8"
            )
            artifacts["mmp_pairs_json"] = str(mmp_file)
        target_sdf = (
            Path(sdf_path).expanduser().resolve()
            if sdf_path
            else (out_p / "selected.sdf")
        )
        write_shortlist_sdf(selected, target_sdf)
        artifacts["selected_sdf"] = str(target_sdf)
    elif sdf_path:
        target_sdf = Path(sdf_path).expanduser().resolve()
        write_shortlist_sdf(selected, target_sdf)
        artifacts["selected_sdf"] = str(target_sdf)

    n_scaffolds = (
        int(selected["scaffold_cluster_id"].nunique())
        if "scaffold_cluster_id" in selected.columns and not selected.empty
        else 0
    )
    n_clusters = (
        int(selected["tanimoto_cluster_id"].nunique())
        if "tanimoto_cluster_id" in selected.columns and not selected.empty
        else 0
    )
    return {
        "funnelkit_version": __version__,
        "source": str(src),
        "requested": n_select,
        "selected_count": len(selected),
        "distinct_scaffolds": n_scaffolds,
        "distinct_tanimoto_clusters": n_clusters,
        "mmp_pair_count": len(mmp_pairs),
        "mmp_pairs_preview": mmp_pairs[:10],
        "artifacts": artifacts,
        "selected": selected.to_dict(orient="records"),
    }
