"""FunnelKit execution engine: 5-axis policy, inspect, 3-point calibrate, run, export/ingest, and Pareto select."""

from __future__ import annotations

import hashlib
import json
import math
import platform
import sys
from collections import Counter
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

from hedgehog.funnelkit import __version__
from hedgehog.funnelkit.alerts import (
    ALERT_EVIDENCE_TIERS,
    ASSAY_RELEVANT_RULESETS,
    ASSAY_RISK_GUIDANCE,
    RISK_FLAG_TIER,
    evaluate_dual_track_alerts,
    highest_evidence_tier,
)
from hedgehog.funnelkit.cro import evaluate_cro_red_flags
from hedgehog.funnelkit.crosscheck import (
    run_admetforge_crosscheck,
    run_posebusters_crosscheck,
    run_retrokit_crosscheck,
)
from hedgehog.funnelkit.identity import read_registry, validate_ids
from hedgehog.funnelkit.lilly_compat import resolve_lilly_backend
from hedgehog.funnelkit.medchem_scores import compute_physichem_and_medchem_scores
from hedgehog.funnelkit.modality import detect_modality
from hedgehog.funnelkit.modern_medchem import (
    evaluate_modern_motifs,
    summarize_modern_coverage,
)
from hedgehog.funnelkit.policy import FilterPolicy
from hedgehog.funnelkit.presets import resolve_policy
from hedgehog.funnelkit.selection import (
    alert_cleanliness_from_row,
    assign_clusters_and_novelty,
    compute_strategy_scores,
    find_single_cut_mmp_pairs,
    select_diverse_shortlist,
    select_pareto_shortlist,
    select_strategy_shortlist,
    write_shortlist_sdf,
)
from hedgehog.funnelkit.settings import FunnelKitSettings, load_settings
from hedgehog.funnelkit.stock import (
    StockCatalogIndex,
    classify_procurement_status,
    compute_inchikeys,
)

RDLogger.DisableLog("rdApp.info")

MANIFEST_SCHEMA_VERSION = "2.0.0"
EXIT_OK = 0
EXIT_ERROR = 1
EXIT_PARTIAL = 2

_APPROVED_DRUGS_PATH = (
    Path(__file__).resolve().parent / "data" / "approved_drugs_ref.json"
)

_LARGEST_FRAG = rdMolStandardize.LargestFragmentChooser()
_UNCHARGER = rdMolStandardize.Uncharger()
_AZIDE_YNE_SMARTS = Chem.MolFromSmarts("[#6][NX2-][NX2+]#[NX1]")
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
            props = mol.GetPropsAsDict(
                includePrivate=False, includeComputed=False, autoConvertStrings=False
            )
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
    df = pd.read_csv(file_path, sep=sep, keep_default_na=False, dtype=str)
    lower_cols = {c.lower(): c for c in df.columns}
    smi_col = (
        lower_cols.get("smiles")
        or lower_cols.get("canonical_smiles")
        or lower_cols.get("smiles_std")
    )
    if smi_col is None and len(df.columns) == 1:
        df = pd.read_csv(
            file_path, sep=sep, header=None, keep_default_na=False, dtype=str
        )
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
    """Parse and standardize one SMILES string preserving stereochemistry."""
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
            mol = _NORMALIZER.normalize(mol)
            mol = _REIONIZER.reionize(mol)
            if keep_largest_fragment and len(Chem.GetMolFrags(mol)) > 1:
                mol = _LARGEST_FRAG.choose(mol)
            mol = _UNCHARGER.uncharge(mol)
        if _AZIDE_YNE_SMARTS is not None and mol.HasSubstructMatch(_AZIDE_YNE_SMARTS):
            rw = Chem.RWMol(mol)
            for match in mol.GetSubstructMatches(_AZIDE_YNE_SMARTS):
                _, n1, n2, n3 = match
                rw.GetAtomWithIdx(n1).SetFormalCharge(0)
                rw.GetAtomWithIdx(n2).SetFormalCharge(1)
                rw.GetAtomWithIdx(n3).SetFormalCharge(-1)
                b12 = rw.GetBondBetweenAtoms(n1, n2)
                b23 = rw.GetBondBetweenAtoms(n2, n3)
                if b12 is not None and b23 is not None:
                    b12.SetBondType(Chem.BondType.DOUBLE)
                    b23.SetBondType(Chem.BondType.DOUBLE)
            mol = rw.GetMol()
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


def _collect_tiered_risk_flags(
    *,
    policy: FilterPolicy,
    scores: dict[str, Any],
    alerts: dict[str, Any],
    cro: dict[str, Any],
) -> tuple[list[str], list[str], list[str]]:
    """Split counterscreen flags into (all_flags, actionable_tier12_flags, putative_tier3_flags)."""
    actionable: set[str] = set()
    putative: set[str] = set()
    for flag in alerts.get("assay_risk_flags") or []:
        tier = RISK_FLAG_TIER.get(flag, "putative_risk")
        if tier in {"specific_violation", "validated_risk"}:
            actionable.add(flag)
        else:
            putative.add(flag)

    if scores.get("aggregation_risk"):
        putative.add("aggregation_risk")
    if scores.get("cad_phospholipidosis_risk"):
        if str(scores.get("cad_risk_tier") or "") == "high":
            actionable.add("cad_phospholipidosis_risk")
        else:
            putative.add("cad_phospholipidosis_risk")
    herg_tier = str(scores.get("herg_risk_proxy") or "")
    if herg_tier == "high":
        actionable.add("herg_risk_proxy")
    elif herg_tier == "moderate":
        putative.add("herg_risk_proxy")
    if scores.get("phototoxicity_risk"):
        actionable.add("phototoxicity_risk")
    if str(scores.get("pfi_risk_tier") or "") == "high":
        actionable.add("pfi_high_risk")
    if policy.route == "cns" and scores.get("has_carboxylic_acid"):
        putative.add("cns_carboxylic_acid_bbb_risk")
    if any("dsc_" in f or "energetic_" in f for f in (cro.get("cro_red_flags") or [])):
        actionable.add("dsc_energetic_risk")

    putative -= actionable
    all_flags = sorted(actionable | putative)
    return all_flags, sorted(actionable), sorted(putative)


def _collect_counterscreen_flags(
    *,
    policy: FilterPolicy,
    scores: dict[str, Any],
    alerts: dict[str, Any],
    cro: dict[str, Any],
) -> list[str]:
    all_flags, _act, _put = _collect_tiered_risk_flags(
        policy=policy, scores=scores, alerts=alerts, cro=cro
    )
    return all_flags


def _compute_composite_score(row: dict[str, Any], policy: FilterPolicy) -> float:
    weights = policy.ranking_weights or {
        "qed": 0.25,
        "pfi_desirability": 0.15,
        "sa_desirability": 0.15,
        "stock_bonus": 0.20,
        "alert_cleanliness": 0.15,
        "modern_motif_bonus": 0.10,
    }
    qed_val = float(row.get("qed") or 0.0)
    cns_val = max(0.0, min(1.0, float(row.get("cns_mpo") or 0.0) / 6.0))
    pfi_raw = row.get("pfi")
    pfi_des = (
        0.5 if pfi_raw is None else max(0.0, min(1.0, (8.0 - float(pfi_raw)) / 5.0))
    )
    imhb_n = int(row.get("imhb_count") or 0)
    imhb_bonus = min(1.0, imhb_n / 3.0)

    sa_raw = row.get("sa_score")
    sa_des = 0.5 if sa_raw is None else max(0.0, min(1.0, (6.5 - float(sa_raw)) / 4.5))
    if row.get("in_stock_exact"):
        sa_des = max(sa_des, 0.95)
        stock_bonus = 1.0
    elif row.get("in_stock_core"):
        sa_des = max(sa_des, 0.80)
        stock_bonus = 0.65
    else:
        stock_bonus = 0.0

    alert_clean = alert_cleanliness_from_row(row, include_putative=True)
    if policy.family_modes.get("bioactivation_genotox") == "soft_penalize":
        if row.get("strict_genotox_hit"):
            alert_clean *= 0.45
        elif row.get("reactive_metabolite_hit"):
            alert_clean *= 0.94
    if policy.family_modes.get("developability_risk") == "soft_penalize":
        if str(row.get("cad_risk_tier") or "") == "high":
            alert_clean *= 0.85
        if str(row.get("herg_risk_proxy") or "") == "high":
            alert_clean *= 0.80
        if row.get("phototoxicity_risk"):
            alert_clean *= 0.85
    if policy.family_modes.get("synthesis_cro") == "soft_penalize":
        cro_n = int(row.get("cro_red_flag_count") or 0)
        if cro_n > 0 and not row.get("stock_mitigates_complexity"):
            alert_clean *= max(0.4, 1.0 - 0.12 * cro_n)

    mm_count = int(row.get("modern_motif_count") or 0)
    modern_bonus = min(1.0, mm_count / 2.0)
    metal_bonus = 1.0 if row.get("metal_charge_ok", True) else 0.0

    components = {
        "qed": qed_val,
        "cns_mpo": cns_val,
        "pfi_desirability": pfi_des,
        "imhb_bonus": imhb_bonus,
        "sa_desirability": sa_des,
        "stock_bonus": stock_bonus,
        "alert_cleanliness": alert_clean,
        "modern_motif_bonus": modern_bonus,
        "metal_charge_bonus": metal_bonus,
    }
    total_w = sum(weights.values()) or 1.0
    score = sum(components.get(k, 0.0) * w for k, w in weights.items()) / total_w
    return round(score, 4)


def _evaluate_record_gates(
    *,
    mol: Chem.Mol | None,
    parse_error: str | None,
    raw_smiles: str,
    policy: FilterPolicy,
    mod_dict: dict[str, Any],
    scores: dict[str, Any],
    alerts: dict[str, Any],
    effective_bounds: dict[str, tuple[float | None, float | None]],
) -> tuple[bool, str | None, str | None, str | None, list[str], dict[str, Any]]:
    """Evaluate 5-axis hard gates and return (survived, first_stage, first_code, first_reason, failed_rules, rule_atoms)."""
    failed_rules: list[str] = []
    rule_atoms: dict[str, Any] = {}
    first_stage: str | None = None
    first_code: str | None = None
    first_reason: str | None = None

    def _fail(stage: str, code: str, reason: str, atoms: Any = None) -> None:
        nonlocal first_stage, first_code, first_reason
        failed_rules.append(code)
        if atoms:
            rule_atoms[code] = atoms
        if first_stage is None:
            first_stage, first_code, first_reason = stage, code, reason

    # Axis 1: Chemical validity invariants (always hard)
    if mol is None:
        _fail(
            "stage0_parse",
            parse_error or "invalid_smiles",
            f"Failed to parse/standardize SMILES: {raw_smiles!r}",
        )
        return False, first_stage, first_code, first_reason, failed_rules, rule_atoms

    if _has_radicals(mol):
        _fail(
            "stage0_invariants",
            "radical_detected",
            "Molecule contains radical electrons",
        )
    bad_elems = _disallowed_elements(mol, policy.allowed_atoms)
    if bad_elems:
        bad_joined = ",".join(bad_elems)
        _fail(
            "stage0_invariants",
            f"disallowed_elements:{bad_joined}",
            f"Disallowed elements: {bad_elems}",
        )
    if policy.require_single_fragment and len(Chem.GetMolFrags(mol)) > 1:
        _fail(
            "stage0_invariants",
            "multi_fragment_input",
            "Disconnected multi-fragment molecule",
        )
    if policy.check_metal_charge_conservation and not mod_dict.get(
        "metal_charge_ok", True
    ):
        issues = "; ".join(mod_dict.get("metal_charge_issues") or [])
        _fail(
            "stage0_invariants",
            "metal_charge_conservation_failed",
            issues or "Metal complex formal charge error",
        )

    eff = alerts.get("effective") or {}
    ring_info = eff.get("ring_systems") or {}
    if policy.enforce_bredt and ring_info.get("bredt_violation"):
        _fail(
            "stage0_invariants",
            "invariant:Bredt",
            "Bridgehead double bond violates Bredt rule",
            ring_info.get("bredt_atom_indices"),
        )

    # Axis 2: Modality x Route descriptor bounds
    for key, (low, high) in effective_bounds.items():
        val = scores.get(key)
        if val is None:
            continue
        if low is not None and float(val) < low:
            _fail("stage1_descriptors", f"desc_{key}_low", f"{key}={val} < {low}")
        if high is not None and float(val) > high:
            _fail("stage1_descriptors", f"desc_{key}_high", f"{key}={val} > {high}")

    # Axis 3 & 4: Six separated alert families governed by policy.family_modes
    fmodes = policy.family_modes

    if fmodes.get("chemical_instability") == "hard_reject":
        if policy.enforce_protecting_groups and eff.get("protecting_group_hit"):
            pg_atoms = [
                h.get("atom_indices")
                for h in (eff.get("protecting_group_hits") or [])
                if h.get("atom_indices")
            ]
            _fail(
                "stage2_alerts",
                "alert:ProtectingGroup",
                "Residual synthesis protecting group detected",
                pg_atoms,
            )
        if int(eff.get("molgraph_severity", 0)) >= policy.molgraph_max_severity:
            _fail(
                "stage2_alerts",
                "alert:MolGraph",
                f"MolGraph instability severity={eff.get('molgraph_severity')}",
            )
        if (
            policy.enforce_ring_systems
            and int(ring_info.get("ring_system_unseen_non_macrocycle_count", 0)) > 0
        ):
            unseen = ring_info.get("unseen_non_macrocycle_ring_systems") or []
            unseen_text = ", ".join(unseen[:3])
            _fail(
                "stage2_alerts",
                "alert:RingSystems",
                f"Unseen ChEMBL ring system(s): {unseen_text}",
            )

    if fmodes.get("assay_interference") == "hard_reject":
        rel_sets = ASSAY_RELEVANT_RULESETS.get(
            policy.assay.lower(), ASSAY_RELEVANT_RULESETS["unknown"]
        )
        if "PAINS" in rel_sets and eff.get("pains_hit"):
            pains_atoms = [
                h.get("atom_indices")
                for h in (eff.get("pains_hits") or [])
                if h.get("atom_indices")
            ]
            _fail(
                "stage2_alerts",
                "alert:PAINS",
                f"PAINS alert hit (assay={policy.assay})",
                pains_atoms,
            )
        elif int(eff.get("assay_relevant_hit_count", 0)) > 0:
            rel_hits = eff.get("assay_relevant_hits") or []
            rel_atoms = [
                h.get("atom_indices") for h in rel_hits if h.get("atom_indices")
            ]
            names = sorted({h.get("ruleset", "") for h in rel_hits})
            names_text = ", ".join(names)
            _fail(
                "stage2_alerts",
                "alert:AssayInterference",
                f"Assay interference ({policy.assay}): {names_text}",
                rel_atoms,
            )

    if fmodes.get("direct_electrophile") == "hard_reject":
        if (not eff.get("nibr_pass", True)) or int(
            eff.get("nibr_severity", 0)
        ) >= policy.nibr_max_severity:
            _fail(
                "stage2_alerts",
                "alert:NIBR",
                f"NIBR severity={eff.get('nibr_severity')}",
            )
        if not eff.get("lilly_pass", True):
            _fail(
                "stage2_alerts",
                "alert:Lilly",
                f"Lilly demerit={eff.get('lilly_demerit')} ({eff.get('lilly_backend')})",
                eff.get("lilly_atom_indices"),
            )

    if fmodes.get("bioactivation_genotox") == "hard_reject":
        if eff.get("strict_genotox_hit"):
            g_atoms = [
                h.get("atom_indices")
                for h in (eff.get("strict_genotox_hits") or [])
                if h.get("atom_indices")
            ]
            names = sorted(
                {
                    h.get("description", "")
                    for h in (eff.get("strict_genotox_hits") or [])
                }
            )
            _fail(
                "stage2_alerts",
                "alert:Genotox",
                f"High-specificity Ames/genotox hazard ({', '.join(names[:3])})",
                g_atoms,
            )

    undef = int(eff.get("undefined_stereocenters", 0))
    if undef > policy.max_undefined_stereo:
        _fail(
            "stage2_alerts",
            "alert:UndefinedStereo",
            f"undefined_stereocenters={undef} > {policy.max_undefined_stereo}",
        )

    return (
        first_stage is None,
        first_stage,
        first_code,
        first_reason,
        failed_rules,
        rule_atoms,
    )


def inspect_molecules(
    targets: list[str],
    *,
    preset_name: str = "auto",
    policy_path: str | Path | None = None,
    modality: str | None = None,
    route: str | None = None,
    stage: str | None = None,
    assay: str | None = None,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    lilly_backend: str = "auto",
    settings: FunnelKitSettings | None = None,
    stock_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Instantly inspect SMILES strings or molecule files without creating output folders."""
    cfg = settings or load_settings()
    eff_lilly = resolve_lilly_backend(lilly_backend)

    items: list[dict[str, Any]] = []
    for idx, target in enumerate(targets):
        p = Path(target).expanduser()
        if p.is_file():
            items.extend(load_input_records(p))
        else:
            items.append(
                {
                    "input_row_idx": idx,
                    "mol_idx": f"mol_{idx + 1}",
                    "model_name": "inspect",
                    "smiles_raw": target,
                    "p_activity": None,
                }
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
        probe_smiles=[x["smiles_raw"] for x in items],
    )

    stock_index = StockCatalogIndex(
        stock_dir=cfg.resolve_stock_dir(stock_dir),
        buyables_sqlite=cfg.resolve_buyables_sqlite(),
    ).load()

    parsed_entries = []
    for item in items:
        mol, std_smi, err = standardize_molecule(
            item["smiles_raw"],
            allow_metals=policy.allow_metals,
            keep_largest_fragment=policy.require_single_fragment,
        )
        iks = compute_inchikeys(mol)
        parsed_entries.append((item, mol, std_smi, err, iks))

    stock_hits = stock_index.lookup_batch(
        [(x[4][0], x[4][1], x[4][3]) for x in parsed_entries]
    )
    price_hits = stock_index.lookup_prices([x[2] for x in parsed_entries])

    results: list[dict[str, Any]] = []
    for (item, mol, std_smi, err, (ik, ik14, murcko_smi, murcko_ik14)), st, pr in zip(
        parsed_entries, stock_hits, price_hits
    ):
        mod = detect_modality(mol)
        scores = compute_physichem_and_medchem_scores(
            mol, p_activity=item.get("p_activity")
        )
        alerts = evaluate_dual_track_alerts(
            mol,
            allow_warheads=list(policy.allow_warheads),
            exempt_smarts=list(policy.exempt_smarts),
            assay=policy.assay,
            lilly_cutoff=policy.lilly_demerit_cutoff,
            lilly_backend=eff_lilly,
            include_atom_indices=True,
        )
        modern = evaluate_modern_motifs(mol)
        cro = evaluate_cro_red_flags(
            mol,
            in_stock_exact=st["in_stock_exact"],
            in_stock_core=st["in_stock_core"],
        )
        st_full = {
            **st,
            **pr,
            "procurement_status": classify_procurement_status(
                modality=mod.primary_modality,
                in_stock_exact=st["in_stock_exact"],
                in_stock_core=st["in_stock_core"],
            ),
        }
        survived, stage_f, code_f, reason_f, failed_rules, rule_atoms = (
            _evaluate_record_gates(
                mol=mol,
                parse_error=err,
                raw_smiles=item["smiles_raw"],
                policy=policy,
                mod_dict=mod.to_dict(),
                scores=scores,
                alerts=alerts,
                effective_bounds=policy.descriptor_bounds,
            )
        )
        cs_flags, act_flags, put_flags = _collect_tiered_risk_flags(
            policy=policy, scores=scores, alerts=alerts, cro=cro
        )
        tier_counts = dict(alerts.get("tier_counts") or {})
        for f in act_flags:
            if f in {
                "pfi_high_risk",
                "phototoxicity_risk",
                "dsc_energetic_risk",
                "herg_risk_proxy",
                "cad_phospholipidosis_risk",
            }:
                tier_counts["validated_risk"] = tier_counts.get("validated_risk", 0) + 1
        for f in put_flags:
            if f in {
                "aggregation_risk",
                "herg_risk_proxy",
                "cad_phospholipidosis_risk",
                "cns_carboxylic_acid_bbb_risk",
            }:
                tier_counts["putative_risk"] = tier_counts.get("putative_risk", 0) + 1
        results.append(
            {
                "mol_idx": item["mol_idx"],
                "smiles_raw": item["smiles_raw"],
                "smiles_std": std_smi,
                "parse_error": err,
                "survived": survived,
                "first_rejection_stage": stage_f,
                "first_rejection_code": code_f,
                "first_rejection_reason": reason_f,
                "failed_rules": failed_rules,
                "failed_rule_atom_indices": rule_atoms,
                "inchikey": ik,
                "inchikey_14": ik14,
                "murcko_smiles": murcko_smi,
                "murcko_inchikey_14": murcko_ik14,
                "modality": mod.to_dict(),
                "physichem": scores,
                "alerts": alerts,
                "modern_medchem": modern,
                "stock": st_full,
                "cro": cro,
                "alert_tier_counts": tier_counts,
                "highest_alert_tier": highest_evidence_tier(tier_counts),
                "actionable_risk_flags": act_flags,
                "putative_risk_flags": put_flags,
                "counterscreen_flags": cs_flags,
                "counterscreen_guidance": [
                    ASSAY_RISK_GUIDANCE[f] for f in cs_flags if f in ASSAY_RISK_GUIDANCE
                ],
            }
        )

    return {
        "funnelkit_version": __version__,
        "preset": policy.name,
        "policy": policy.to_dict(),
        "lilly_backend": eff_lilly,
        "stock_sources": stock_index.sources,
        "count": len(results),
        "molecules": results,
    }


def _digest(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def _run_outputs(directory: Path) -> dict[str, str]:
    names = ["policy.toml", "molecules.csv", "survived.csv", "rejected.csv"]
    if (directory / "molecules.parquet").is_file():
        names.append("molecules.parquet")
    return {name: _digest(directory / name) for name in names}


def run_funnel(
    mols_path: str | Path,
    out_dir: str | Path,
    *,
    preset_name: str = "auto",
    policy_path: str | Path | None = None,
    modality_override: str | None = None,
    route: str | None = None,
    stage: str | None = None,
    assay: str | None = None,
    commercial_only: bool | None = None,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    reference_actives_path: str | Path | None = None,
    patent_table_path: str | Path | None = None,
    crosschecks: list[str] | None = None,
    predict_endpoints: list[str] | None = None,
    pose_sdf_path: str | Path | None = None,
    sample_size: int | None = None,
    lilly_backend: str = "auto",
    tanimoto_radius: float = 0.35,
    stock_dir: str | Path | None = None,
    site_config: str | Path | None = None,
    overwrite: bool = False,
    resume: bool = False,
    standalone: bool = False,
) -> tuple[int, dict[str, Any]]:
    """Execute the deterministic 5-axis FunnelKit pipeline and return (exit_code, manifest)."""
    started_at = datetime.now(timezone.utc)
    predictor_names = {
        "predict-kit",
        "predictkit",
        "admetforge",
    }
    requested = [
        name.strip().lower()
        for name in crosschecks or []
        if name.strip().lower() in predictor_names
    ]
    if len(requested) > 1 or (predict_endpoints and not requested):
        raise ValueError("Select exactly one predictor with --crosscheck predict-kit.")
    if standalone and (crosschecks or stock_dir or site_config):
        raise ValueError(
            "--standalone cannot be combined with external checks, stocks or site config."
        )
    if resume and overwrite:
        raise ValueError("Choose only one of --resume and --overwrite.")
    settings = FunnelKitSettings() if standalone else load_settings(site_config)
    eff_lilly = resolve_lilly_backend(lilly_backend)
    inventory = None if standalone else settings.resolve_stock_dir(stock_dir)
    prices = None if standalone else settings.resolve_buyables_sqlite()
    reusable = not (crosschecks or inventory or prices)
    inputs = [
        mols_path,
        policy_path,
        reference_actives_path,
        patent_table_path,
        pose_sdf_path,
        site_config,
    ]
    request = [
        __version__,
        rdBase.rdkitVersion,
        platform.system(),
        eff_lilly,
        lilly_backend,
        [(str(Path(p).resolve()), _digest(Path(p))) if p else None for p in inputs],
        asdict(settings),
        standalone,
        preset_name,
        modality_override,
        route,
        stage,
        assay,
        commercial_only,
        allow_warheads,
        exempt_smarts,
        sample_size,
        tanimoto_radius,
        crosschecks or [],
        predict_endpoints,
        str(inventory),
        str(prices),
        str(stock_dir),
    ]
    signature = hashlib.sha256(
        json.dumps(request, sort_keys=True, default=str).encode()
    ).hexdigest()

    out_path = Path(out_dir).expanduser().resolve()
    manifest_path = out_path / "manifest.json"
    registry_csv = out_path / "molecules.csv"
    if out_path.exists() and any(out_path.iterdir()):
        if resume and manifest_path.is_file() and registry_csv.is_file():
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
            if (
                not reusable
                or existing.get("exit_code") != EXIT_OK
                or existing.get("request_digest") != signature
                or existing.get("output_digests") != _run_outputs(out_path)
            ):
                raise ValueError(
                    "Cannot resume changed, external, incomplete or unverified run. Choose a fresh --out."
                )
            existing["resumed_from_cache"] = True
            return int(existing.get("exit_code", EXIT_OK)), existing
        if not overwrite:
            raise FileExistsError(
                f"Output directory {out_path} is non-empty. Pass --overwrite or --resume."
            )
    out_path.mkdir(parents=True, exist_ok=True)

    records = load_input_records(mols_path)
    if not records:
        raise ValueError("No molecule records in input")
    validate_ids(record["mol_idx"] for record in records)
    total_input = len(records)
    if sample_size is not None and sample_size > 0 and len(records) > sample_size:
        records = records[:sample_size]

    policy = resolve_policy(
        preset_name=preset_name,
        policy_path=policy_path,
        modality=modality_override,
        route=route,
        stage=stage,
        assay=assay,
        commercial_only=commercial_only,
        allow_warheads=allow_warheads,
        exempt_smarts=exempt_smarts,
        probe_smiles=[r["smiles_raw"] for r in records],
    )

    effective_bounds = dict(policy.descriptor_bounds)
    ref_smiles_pairs: list[tuple[str, str]] = []
    if reference_actives_path:
        ref_recs = load_input_records(reference_actives_path)
        ref_scores_by_key: dict[str, list[float]] = {}
        for r in ref_recs:
            rmol, rstd, _ = standardize_molecule(
                r["smiles_raw"],
                allow_metals=policy.allow_metals,
                keep_largest_fragment=policy.require_single_fragment,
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

    stock_index = StockCatalogIndex(
        stock_dir=inventory,
        buyables_sqlite=prices,
    ).load()

    parsed = []
    for rec in records:
        mol, std_smi, err = standardize_molecule(
            rec["smiles_raw"],
            allow_metals=policy.allow_metals,
            keep_largest_fragment=policy.require_single_fragment,
        )
        iks = compute_inchikeys(mol)
        parsed.append((rec, mol, std_smi, err, iks))

    stock_hits = (
        stock_index.lookup_batch([(x[4][0], x[4][1], x[4][3]) for x in parsed])
        if policy.compute_stock_triage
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
    price_hits = (
        stock_index.lookup_prices([x[2] for x in parsed])
        if policy.compute_stock_triage
        else [
            {
                "min_price_usd_per_g": None,
                "best_supplier": None,
                "offer_count": 0,
                "price_sources": [],
                "price_coverage_note": None,
            }
            for _ in parsed
        ]
    )

    seen_by_model: dict[str, set[str]] = {}
    rows: list[dict[str, Any]] = []
    stage_drop_counts: Counter[str] = Counter()
    code_drop_counts: Counter[str] = Counter()
    unique_kills_by_rule: Counter[str] = Counter()
    counterscreen_counter: Counter[str] = Counter()
    actionable_flag_counter: Counter[str] = Counter()
    putative_flag_counter: Counter[str] = Counter()
    survivor_tier_counter: Counter[str] = Counter()
    duplicate_count = 0
    modern_records_for_summary: list[dict[str, Any]] = []

    for (rec, mol, std_smi, err, (ik, ik14, murcko_smi, murcko_ik14)), st, pr in zip(
        parsed, stock_hits, price_hits
    ):
        model_name = rec["model_name"]
        seen = seen_by_model.setdefault(model_name, set())
        is_duplicate = False
        if std_smi is not None:
            if std_smi in seen:
                is_duplicate = True
                duplicate_count += 1
            else:
                seen.add(std_smi)

        mod = detect_modality(mol)
        mod_dict = mod.to_dict()
        scores = compute_physichem_and_medchem_scores(
            mol, p_activity=rec.get("p_activity")
        )
        alerts = evaluate_dual_track_alerts(
            mol,
            allow_warheads=list(policy.allow_warheads),
            exempt_smarts=list(policy.exempt_smarts),
            assay=policy.assay,
            lilly_cutoff=policy.lilly_demerit_cutoff,
            lilly_backend=eff_lilly,
            include_atom_indices=False,
        )
        modern = (
            evaluate_modern_motifs(mol)
            if policy.compute_modern_medchem
            else {
                "design_motifs": [],
                "design_families": [],
                "design_motif_count": 0,
                "topology_key": None,
            }
        )
        cro = (
            evaluate_cro_red_flags(
                mol,
                in_stock_exact=st["in_stock_exact"],
                in_stock_core=st["in_stock_core"],
            )
            if policy.compute_cro_flags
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

        survived, stage_f, code_f, reason_f, failed_rules, _rule_atoms = (
            _evaluate_record_gates(
                mol=mol,
                parse_error=err,
                raw_smiles=rec["smiles_raw"],
                policy=policy,
                mod_dict=mod_dict,
                scores=scores,
                alerts=alerts,
                effective_bounds=effective_bounds,
            )
        )
        if is_duplicate:
            survived = False
            if stage_f is None:
                stage_f, code_f, reason_f = (
                    "stage0_dedup",
                    "duplicate_within_model",
                    "Duplicate canonical stereoisomeric SMILES within model",
                )
            failed_rules.append("duplicate_within_model")

        if not survived:
            stage_drop_counts[stage_f or "unknown"] += 1
            code_drop_counts[code_f or "unknown"] += 1
            if len(failed_rules) == 1:
                unique_kills_by_rule[failed_rules[0]] += 1

        cs_flags, act_flags, put_flags = _collect_tiered_risk_flags(
            policy=policy, scores=scores, alerts=alerts, cro=cro
        )

        raw_al = alerts.get("raw") or {}
        eff_al = alerts.get("effective") or {}
        fam_counts = eff_al.get("family_counts") or {}
        ring_info = eff_al.get("ring_systems") or {}
        base_tier_counts = dict(eff_al.get("tier_counts") or {})
        t1_cnt = int(base_tier_counts.get("specific_violation", 0))
        t2_cnt = int(base_tier_counts.get("validated_risk", 0)) + sum(
            1
            for f in act_flags
            if f
            in {
                "pfi_high_risk",
                "phototoxicity_risk",
                "dsc_energetic_risk",
                "herg_risk_proxy",
                "cad_phospholipidosis_risk",
            }
        )
        t3_cnt = int(base_tier_counts.get("putative_risk", 0)) + sum(
            1
            for f in put_flags
            if f
            in {
                "aggregation_risk",
                "herg_risk_proxy",
                "cad_phospholipidosis_risk",
                "cns_carboxylic_acid_bbb_risk",
            }
        )
        t4_cnt = int(base_tier_counts.get("informational_match", 0))
        row_tier_counts = {
            "specific_violation": t1_cnt,
            "validated_risk": t2_cnt,
            "putative_risk": t3_cnt,
            "informational_match": t4_cnt,
        }
        row_highest_tier = highest_evidence_tier(row_tier_counts)
        if survived:
            survivor_tier_counter[row_highest_tier] += 1
            for f in cs_flags:
                counterscreen_counter[f] += 1
            for f in act_flags:
                actionable_flag_counter[f] += 1
            for f in put_flags:
                putative_flag_counter[f] += 1
            if policy.compute_modern_medchem:
                modern_records_for_summary.append(modern)
        eff_modality = modality_override or mod.primary_modality
        proc_status = classify_procurement_status(
            modality=eff_modality,
            in_stock_exact=st["in_stock_exact"],
            in_stock_core=st["in_stock_core"],
        )

        row: dict[str, Any] = {
            "input_row_idx": rec["input_row_idx"],
            "mol_idx": rec["mol_idx"],
            "model_name": model_name,
            "smiles_raw": rec["smiles_raw"],
            "smiles_std": std_smi,
            "parse_ok": mol is not None,
            "is_duplicate": is_duplicate,
            "survived": survived,
            "first_rejection_stage": stage_f,
            "first_rejection_code": code_f,
            "first_rejection_reason": reason_f,
            "failed_rules": ";".join(failed_rules),
            "inchikey_27": ik,
            "inchikey_14": ik14,
            "murcko_smiles": murcko_smi,
            "murcko_inchikey_14": murcko_ik14,
            "modality": eff_modality,
            "modality_flags": ";".join(mod.flags),
            "warheads_detected": ";".join(mod.warheads),
            "warhead_masked": alerts["warhead_masked"],
            "warhead_matched": alerts["warhead_matched"],
            "warhead_reactivity_class": alerts["warhead_reactivity_class"],
            "exempt_pharmacophores": ";".join(alerts["exempt_pharmacophores_matched"]),
            "chelators_detected": ";".join(mod.chelators),
            "metals_detected": ";".join(mod.metals),
            "peptide_chain_length": mod.peptide_chain_length,
            "max_ring_size": mod.max_ring_size,
            "formal_charge": mod.formal_charge,
            "metal_charge_ok": mod.metal_charge_ok,
            "metal_charge_issues": ";".join(mod.metal_charge_issues),
            "mw": scores["mw"],
            "clogp": scores["clogp"],
            "est_logd74": scores["est_logd74"],
            "tpsa": scores["tpsa"],
            "hbd": scores["hbd"],
            "hba": scores["hba"],
            "rotb": scores["rotb"],
            "fsp3": scores["fsp3"],
            "n_heavy_atoms": scores["n_heavy_atoms"],
            "n_rings": scores["n_rings"],
            "n_arom_rings": scores["n_arom_rings"],
            "qed": scores["qed"],
            "sa_score": scores["sa_score"],
            "ionization_class": scores["ionization_class"],
            "est_basic_pka": scores["est_basic_pka"],
            "est_acidic_pka": scores["est_acidic_pka"],
            "has_carboxylic_acid": scores["has_carboxylic_acid"],
            "cns_mpo": scores["cns_mpo"],
            "pfi": scores["pfi"],
            "pfi_risk_tier": scores["pfi_risk_tier"],
            "cad_phospholipidosis_risk": scores["cad_phospholipidosis_risk"],
            "cad_risk_tier": scores["cad_risk_tier"],
            "herg_risk_proxy": scores["herg_risk_proxy"],
            "aggregation_risk": scores["aggregation_risk"],
            "aggregation_risk_reasons": ";".join(
                scores.get("aggregation_risk_reasons") or []
            ),
            "phototoxicity_risk": scores["phototoxicity_risk"],
            "imhb_count": scores["imhb_count"],
            "chameleon_potential": scores["chameleon_potential"],
            "pfizer_3_75_pass": scores["pfizer_3_75_pass"],
            "gsk_4_400_pass": scores["gsk_4_400_pass"],
            "abbvie_mps": scores["abbvie_mps"],
            "le": scores["le"],
            "lle": scores["lle"],
            "raw_common_alert_hits": raw_al.get("total_common_alert_hits", 0),
            "eff_common_alert_hits": eff_al.get("total_common_alert_hits", 0),
            "fam_chemical_instability_hits": fam_counts.get("chemical_instability", 0),
            "fam_assay_interference_hits": fam_counts.get("assay_interference", 0),
            "fam_direct_electrophile_hits": fam_counts.get("direct_electrophile", 0),
            "fam_bioactivation_genotox_hits": fam_counts.get(
                "bioactivation_genotox", 0
            ),
            "pains_hit": eff_al.get("pains_hit", False),
            "protecting_group_hit": eff_al.get("protecting_group_hit", False),
            "reactive_metabolite_hit": eff_al.get("reactive_metabolite_hit", False),
            "genotox_hit": eff_al.get("genotox_hit", False),
            "strict_genotox_hit": eff_al.get("strict_genotox_hit", False),
            "alert_tier1_specific_count": t1_cnt,
            "alert_tier2_validated_count": t2_cnt,
            "alert_tier3_putative_count": t3_cnt,
            "alert_tier4_informational_count": t4_cnt,
            "highest_alert_tier": row_highest_tier,
            "ring_system_min_freq": ring_info.get("ring_system_min_freq"),
            "ring_system_unseen_non_macrocycle_count": ring_info.get(
                "ring_system_unseen_non_macrocycle_count", 0
            ),
            "bredt_violation": ring_info.get("bredt_violation", False),
            "nibr_severity": eff_al.get("nibr_severity", 0),
            "lilly_demerit": eff_al.get("lilly_demerit"),
            "lilly_pass": eff_al.get("lilly_pass", False),
            "molgraph_severity": eff_al.get("molgraph_severity", 0),
            "undefined_stereocenters": eff_al.get("undefined_stereocenters", 0),
            "assay_risk_flags": ";".join(alerts["assay_risk_flags"]),
            "actionable_risk_flags": ";".join(act_flags),
            "putative_risk_flags": ";".join(put_flags),
            "counterscreen_flags": ";".join(cs_flags),
            "modern_motifs": ";".join(modern["design_motifs"]),
            "modern_families": ";".join(modern["design_families"]),
            "modern_motif_count": len(modern.get("design_motifs") or []),
            "topology_key": modern["topology_key"],
            "in_stock_exact": bool(
                st["in_stock_exact"] or (pr["offer_count"] or 0) > 0
            ),
            "in_stock_connectivity": st["in_stock_connectivity"],
            "in_stock_core": st["in_stock_core"],
            "stock_sources": ";".join(st["stock_sources"]),
            "core_stock_sources": ";".join(st["core_stock_sources"]),
            "min_price_usd_per_g": pr["min_price_usd_per_g"],
            "best_supplier": pr["best_supplier"],
            "offer_count": pr["offer_count"],
            "price_coverage_note": pr["price_coverage_note"],
            "procurement_status": proc_status,
            "cro_red_flags": ";".join(cro["cro_red_flags"]),
            "cro_red_flag_count": cro["cro_red_flag_count"],
            "dsc_n_ratio": cro["dsc_n_ratio"],
            "chiral_centers_total": cro["chiral_centers_total"],
            "stereoisomer_count": cro["stereoisomer_count"],
            "stock_mitigates_complexity": cro["stock_mitigates_complexity"],
        }
        row["composite_score"] = (
            _compute_composite_score(row, policy) if survived else 0.0
        )
        rows.append(row)

    df = pd.DataFrame(rows)
    df = assign_clusters_and_novelty(
        df,
        tanimoto_radius=tanimoto_radius,
        reference_smiles=ref_smiles_pairs or None,
    )
    df = compute_strategy_scores(df, route=policy.route)

    crosscheck_reports: list[dict[str, Any]] = []
    degraded_oracles: list[str] = []
    for check in crosschecks or []:
        key = check.strip().lower()
        if not key:
            continue
        if key in predictor_names:
            df, rep = run_admetforge_crosscheck(
                df,
                settings,
                route=policy.route,
                modality=policy.modality,
                commercial_only=policy.commercial_only,
                source="auto" if key == "admetforge" else "local",
                endpoints=predict_endpoints,
            )
            if rep.get("status") == "ok" and "admet_logd74" in df.columns:
                new_scores: list[float] = []
                for _, r_row in df.iterrows():
                    if bool(r_row.get("survived", False)):
                        new_scores.append(
                            _compute_composite_score(r_row.to_dict(), policy)
                        )
                    else:
                        new_scores.append(0.0)
                df["composite_score"] = new_scores
                df = compute_strategy_scores(df, route=policy.route)
            rep["oracle"] = "admetforge" if key == "admetforge" else "predict-kit"
            crosscheck_reports.append(rep)
            if rep.get("status") == "degraded":
                degraded_oracles.append(rep["oracle"])
        elif key == "retrokit":
            df, rep = run_retrokit_crosscheck(df, settings)
            crosscheck_reports.append(rep)
            if rep.get("status") == "degraded":
                degraded_oracles.append("retrokit")
        elif key == "posebusters":
            ref_ik_map = {
                str(r["mol_idx"]): str(r["inchikey_27"])
                for _, r in df.iterrows()
                if pd.notna(r.get("inchikey_27"))
            }
            rep = run_posebusters_crosscheck(
                Path(pose_sdf_path).expanduser().resolve() if pose_sdf_path else None,
                reference_inchikey_map=ref_ik_map,
            )
            crosscheck_reports.append(rep)
            if rep.get("status") == "degraded":
                degraded_oracles.append("posebusters")
        else:
            crosscheck_reports.append(
                {
                    "oracle": key,
                    "status": "degraded",
                    "reason": f"Unknown crosscheck oracle: {key}",
                }
            )
            degraded_oracles.append(key)

    survived_df = df[df["survived"].astype(bool)].sort_values(
        "composite_score", ascending=False
    )
    rejected_df = df[~df["survived"].astype(bool)]

    df.to_csv(registry_csv, index=False)
    survived_csv = out_path / "survived.csv"
    rejected_csv = out_path / "rejected.csv"
    survived_df.to_csv(survived_csv, index=False)
    rejected_df.to_csv(rejected_csv, index=False)
    policy_toml_path = out_path / "policy.toml"
    policy_toml_path.write_text(policy.to_toml(), encoding="utf-8")

    parquet_path: Path | None = None
    try:
        pq = out_path / "molecules.parquet"
        df.to_parquet(pq, index=False)
        parquet_path = pq
    except Exception:
        parquet_path = None

    n_processed = len(df)
    n_parse_ok = int(df["parse_ok"].sum()) if n_processed else 0
    n_unique_valid = max(0, n_parse_ok - duplicate_count)
    n_survived = len(survived_df)

    per_model: dict[str, dict[str, Any]] = {}
    if n_processed:
        for m_name, grp in df.groupby("model_name"):
            m_in = len(grp)
            m_valid = int(grp["parse_ok"].sum())
            m_surv = int(grp["survived"].sum())
            per_model[str(m_name)] = {
                "input_rows": m_in,
                "parse_valid": m_valid,
                "survived": m_surv,
                "survival_rate": round(m_surv / max(1, m_in), 4),
            }

    modern_summary = (
        summarize_modern_coverage(
            modern_records_for_summary, total_attempts=max(1, n_processed)
        )
        if policy.compute_modern_medchem
        else None
    )
    counterscreen_checklist = [
        {
            "flag": k,
            "surviving_count": v,
            "evidence_tier": RISK_FLAG_TIER.get(k, "putative_risk"),
            "recommended_assay": ASSAY_RISK_GUIDANCE.get(k, "Review manually."),
        }
        for k, v in counterscreen_counter.most_common()
    ]
    alert_tier_summary = {
        "by_highest_tier_among_survivors": {
            tier: int(survivor_tier_counter.get(tier, 0))
            for tier in ("none", *reversed(ALERT_EVIDENCE_TIERS))
        },
        "survivors_with_actionable_risk": int(
            sum(
                1
                for _, r in survived_df.iterrows()
                if str(r.get("actionable_risk_flags") or "").strip()
            )
        )
        if n_survived
        else 0,
        "survivors_with_putative_risk_only": int(
            sum(
                1
                for _, r in survived_df.iterrows()
                if (not str(r.get("actionable_risk_flags") or "").strip())
                and str(r.get("putative_risk_flags") or "").strip()
            )
        )
        if n_survived
        else 0,
        "survivors_clean_of_actionable_and_putative": int(
            sum(
                1
                for _, r in survived_df.iterrows()
                if (not str(r.get("actionable_risk_flags") or "").strip())
                and (not str(r.get("putative_risk_flags") or "").strip())
            )
        )
        if n_survived
        else 0,
        "actionable_flags": [
            {"flag": k, "surviving_count": v}
            for k, v in actionable_flag_counter.most_common()
        ],
        "putative_flags": [
            {"flag": k, "surviving_count": v}
            for k, v in putative_flag_counter.most_common()
        ],
    }

    exit_code = EXIT_PARTIAL if degraded_oracles else EXIT_OK
    finished_at = datetime.now(timezone.utc)
    manifest: dict[str, Any] = {
        "request_digest": signature,
        "output_digests": _run_outputs(out_path),
        "standalone": standalone,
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
        "preset": policy.name,
        "policy": policy.to_dict(),
        "modality_override": modality_override,
        "allow_warheads": list(policy.allow_warheads),
        "exempt_smarts": list(policy.exempt_smarts),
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
        "unique_kills_by_rule": [
            {"rule": k, "count": v} for k, v in unique_kills_by_rule.most_common(15)
        ],
        "alert_tier_summary": alert_tier_summary,
        "counterscreen_checklist": counterscreen_checklist,
        "per_model": per_model,
        "modern_medchem_summary": modern_summary,
        "crosschecks": crosscheck_reports,
        "degraded_oracles": degraded_oracles,
        "artifacts": {
            "out_dir": str(out_path),
            "manifest_json": str(manifest_path),
            "policy_toml": str(policy_toml_path),
            "registry_csv": str(registry_csv),
            "registry_parquet": str(parquet_path) if parquet_path else None,
            "survived_csv": str(survived_csv),
            "rejected_csv": str(rejected_csv),
        },
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return exit_code, manifest


def _load_approved_drugs_reference(
    modality: str | None = None, route: str | None = None
) -> list[dict[str, Any]]:
    if not _APPROVED_DRUGS_PATH.is_file():
        return []
    payload = json.loads(_APPROVED_DRUGS_PATH.read_text(encoding="utf-8"))
    drugs = payload.get("drugs", []) if isinstance(payload, dict) else payload
    mod_matched = [d for d in drugs if not modality or d.get("modality") == modality]
    if route and route != "oral":
        exact = [d for d in mod_matched if d.get("route") == route]
        if len(exact) >= 2:
            return exact
    return mod_matched


def calibrate_preset(
    actives_path: str | Path,
    *,
    decoys_path: str | Path | None = None,
    preset_name: str = "auto",
    policy_path: str | Path | None = None,
    modality: str | None = None,
    route: str | None = None,
    stage: str | None = None,
    assay: str | None = None,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    lilly_backend: str = "auto",
    out_dir: str | Path | None = None,
    site_config: str | Path | None = None,
) -> dict[str, Any]:
    """3-point Batch-0 calibration: actives (with atom indices), decoys, approved FDA drugs FPR, unique_kills_by_rule, and counterscreens."""
    actives_recs = load_input_records(actives_path)
    policy = resolve_policy(
        preset_name=preset_name,
        policy_path=policy_path,
        modality=modality,
        route=route,
        stage=stage,
        assay=assay,
        allow_warheads=allow_warheads,
        exempt_smarts=exempt_smarts,
        probe_smiles=[r["smiles_raw"] for r in actives_recs],
    )
    eff_lilly = resolve_lilly_backend(lilly_backend)

    def _eval_records(
        recs: list[dict[str, Any]], *, include_atoms: bool = False
    ) -> dict[str, Any]:
        n_total = len(recs)
        n_survived = 0
        rule_hits: Counter[str] = Counter()
        unique_kills: Counter[str] = Counter()
        cs_counts: Counter[str] = Counter()
        cut_examples: list[dict[str, Any]] = []
        for rec in recs:
            mol, std_smi, err = standardize_molecule(
                rec["smiles_raw"],
                allow_metals=policy.allow_metals,
                keep_largest_fragment=policy.require_single_fragment,
            )
            mod = detect_modality(mol)
            scores = compute_physichem_and_medchem_scores(mol)
            alerts = evaluate_dual_track_alerts(
                mol,
                allow_warheads=list(policy.allow_warheads),
                exempt_smarts=list(policy.exempt_smarts),
                assay=policy.assay,
                lilly_cutoff=policy.lilly_demerit_cutoff,
                lilly_backend=eff_lilly,
                include_atom_indices=include_atoms,
            )
            cro = evaluate_cro_red_flags(mol)
            ok, _stage, code, _reason, failed, rule_atoms = _evaluate_record_gates(
                mol=mol,
                parse_error=err,
                raw_smiles=rec["smiles_raw"],
                policy=policy,
                mod_dict=mod.to_dict(),
                scores=scores,
                alerts=alerts,
                effective_bounds=policy.descriptor_bounds,
            )
            if ok:
                n_survived += 1
                for f in _collect_counterscreen_flags(
                    policy=policy, scores=scores, alerts=alerts, cro=cro
                ):
                    cs_counts[f] += 1
            else:
                for rule in failed:
                    rule_hits[rule] += 1
                if len(failed) == 1:
                    unique_kills[failed[0]] += 1
                if len(cut_examples) < 10:
                    cut_examples.append(
                        {
                            "mol_idx": rec["mol_idx"],
                            "smiles": std_smi or rec["smiles_raw"],
                            "modality": mod.primary_modality,
                            "first_rejection": code,
                            "failed_rules": failed,
                            "atom_indices": rule_atoms if include_atoms else {},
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
            "unique_kills_by_rule": [
                {"rule": k, "count": v} for k, v in unique_kills.most_common(15)
            ],
            "counterscreen_checklist": [
                {
                    "flag": k,
                    "surviving_count": v,
                    "recommended_assay": ASSAY_RISK_GUIDANCE.get(k, "Review manually."),
                }
                for k, v in cs_counts.most_common()
            ],
            "sample_rejected": cut_examples,
        }

    actives_report = _eval_records(actives_recs, include_atoms=True)
    decoys_report = (
        _eval_records(load_input_records(decoys_path), include_atoms=False)
        if decoys_path
        else None
    )

    fda_raw = _load_approved_drugs_reference(
        modality=policy.modality, route=policy.route
    )
    fda_recs = [
        {"mol_idx": d["name"], "smiles_raw": d["smiles"], "model_name": "fda_ref"}
        for d in fda_raw
    ]
    fda_eval = _eval_records(fda_recs, include_atoms=False)
    fda_rule_fpr = [
        {
            "rule": item["rule"],
            "count": item["count"],
            "fpr": round(item["count"] / max(1, len(fda_recs)), 4),
        }
        for item in fda_eval["rules_cutting_set"]
    ]

    recommendations: list[str] = []
    for item in actives_report["rules_cutting_set"][:6]:
        rule = item["rule"]
        if rule.startswith("desc_"):
            recommendations.append(
                f"Pass --reference-actives {actives_path} to expand {rule} bounds automatically."
            )
        elif rule in {"alert:Lilly", "alert:NIBR"}:
            recommendations.append(
                "If actives carry an intentional covalent warhead, pass --modality covalent --allow-warhead <name>."
            )
        elif rule in {"alert:PAINS", "alert:AssayInterference"}:
            recommendations.append(
                "Inspect atom indices on cut actives: switch --assay spr/dsf for biophysical screening or pass --exempt-smarts <pharmacophore>."
            )
        elif rule == "alert:Genotox":
            recommendations.append(
                "Review genotox alert on actives; verify Ames data or exempt intentional motif via --exempt-smarts."
            )
        elif (
            rule.startswith("disallowed_elements")
            or rule == "metal_charge_conservation_failed"
        ):
            recommendations.append(
                "Switch to --modality rlt-chelator (or --preset peptide-rlt) for metallated chelators."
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
        "preset": policy.name,
        "policy": policy.to_dict(),
        "lilly_backend": eff_lilly,
        "actives": actives_report,
        "decoys": decoys_report,
        "approved_drugs_benchmark": {
            "interpretation": "Structural control rejection only; includes clinical and apo compounds. Not a validated false-positive rate.",
            "benchmark_status": "ok"
            if len(fda_recs) >= 4
            else "insufficient_reference_set",
            "reference_count": len(fda_recs),
            "modality": policy.modality,
            "route": policy.route,
            "survival_rate": fda_eval["survival_rate"] if len(fda_recs) >= 4 else None,
            "overall_fpr": fda_eval["rejection_rate"] if len(fda_recs) >= 4 else None,
            "rule_fpr": fda_rule_fpr if len(fda_recs) >= 4 else [],
            "unique_kills_by_rule": fda_eval["unique_kills_by_rule"]
            if len(fda_recs) >= 4
            else [],
            "sample_rejected": fda_eval["sample_rejected"]
            if len(fda_recs) >= 4
            else [],
        },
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
        (target_dir / "policy.toml").write_text(policy.to_toml(), encoding="utf-8")
    return report


def select_candidates(
    source_path: str | Path,
    *,
    n_select: int = 24,
    max_per_scaffold: int = 2,
    max_per_cluster: int = 2,
    tanimoto_radius: float = 0.35,
    score_column: str = "composite_score",
    strategy: str | None = None,
    portfolio_weights: dict[str, float] | None = None,
    pareto: bool = False,
    ood_quota: float = 0.15,
    compute_mmp: bool = True,
    out_dir: str | Path | None = None,
    sdf_path: str | Path | None = None,
) -> dict[str, Any]:
    """Select diverse top-N candidates (scalar or 4-axis Pareto front with OOD novelty quota)."""
    src = Path(source_path).expanduser().resolve()
    route_hint: str | None = None
    if src.is_dir():
        man_p = src / "manifest.json"
        if man_p.is_file():
            try:
                route_hint = (
                    json.loads(man_p.read_text(encoding="utf-8"))
                    .get("policy", {})
                    .get("route")
                )
            except Exception:
                route_hint = None
        candidate_csv = src / "molecules.csv"
        if not candidate_csv.is_file():
            candidate_csv = src / "survived.csv"
        src = candidate_csv
    if not src.is_file():
        raise FileNotFoundError(f"Registry file not found: {src}")

    df = read_registry(src)
    if pareto:
        selected = select_pareto_shortlist(
            df,
            n_select=n_select,
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            tanimoto_radius=tanimoto_radius,
            ood_quota=ood_quota,
            only_survived=True,
            route=route_hint,
        )
        mode_label = "pareto"
    elif strategy:
        selected = select_strategy_shortlist(
            df,
            strategy=strategy,
            n_select=n_select,
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            tanimoto_radius=tanimoto_radius,
            portfolio_weights=portfolio_weights,
            only_survived=True,
            route=route_hint,
        )
        mode_label = f"strategy:{strategy}"
    else:
        selected = select_diverse_shortlist(
            df,
            n_select=n_select,
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            tanimoto_radius=tanimoto_radius,
            score_column=score_column,
            only_survived=True,
        )
        mode_label = "scalar"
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
    n_ood_slots = (
        int((selected["selection_slot"] == "ood_novelty_quota").sum())
        if "selection_slot" in selected.columns and not selected.empty
        else 0
    )
    strategy_breakdown = (
        selected["selection_strategy"].value_counts().to_dict()
        if "selection_strategy" in selected.columns and not selected.empty
        else {}
    )
    return {
        "funnelkit_version": __version__,
        "source": str(src),
        "mode": mode_label,
        "strategy": strategy,
        "strategy_breakdown": strategy_breakdown,
        "requested": n_select,
        "selected_count": len(selected),
        "ood_novelty_quota_filled": n_ood_slots,
        "distinct_scaffolds": n_scaffolds,
        "distinct_tanimoto_clusters": n_clusters,
        "mmp_pair_count": len(mmp_pairs),
        "mmp_pairs_preview": mmp_pairs[:10],
        "artifacts": artifacts,
        "selected": selected.to_dict(orient="records"),
    }
