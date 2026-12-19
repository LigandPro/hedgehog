"""Dual-track structural alert engine with single-warhead masking and assay risk labels."""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem import FindMolChiralCenters

from hedgehog.funnelkit.lilly_compat import (
    resolve_lilly_backend,
    score_mol_lilly_compat,
)
from hedgehog.funnelkit.modality import WARHEAD_SMARTS

_STRUCT_DATA_DIR = Path(__file__).resolve().parents[1] / "struct_filters" / "data"

ASSAY_RISK_BY_RULESET: dict[str, str] = {
    "PAINS": "alphascreen_or_assay_interference",
    "AlphaScreen-Hitters": "alphascreen_interference",
    "LuciferaseInhibitor": "luciferase_interference",
    "Frequent-Hitter": "aggregation_risk",
    "Alarm-NMR": "thiol_redox_reactive",
    "Electrophilic": "thiol_redox_reactive",
    "GST-Hitters": "thiol_redox_reactive",
    "HIS-Hitters": "metal_chelator_interference",
    "Chelator": "metal_chelator_interference",
    "Reactive-Unstable-Toxic": "thiol_redox_reactive",
}

ASSAY_RISK_GUIDANCE: dict[str, str] = {
    "aggregation_risk": "Run detergent counterscreen (0.01% Tween-20 / Triton X-100) and DLS.",
    "thiol_redox_reactive": "Run GSH/DTT thiol-reactivity and redox-cycling counterscreens; confirm by SPR/DSF.",
    "alphascreen_interference": "Confirm activity in orthogonal non-AlphaScreen format (SPR/ITC/TR-FRET).",
    "alphascreen_or_assay_interference": "PAINS motif: verify orthogonal binding (SPR/DSF) before hit expansion.",
    "luciferase_interference": "Confirm outside luciferase reporter assay.",
    "metal_chelator_interference": "Check metal-ion dependence and metalloenzyme selectivity.",
    "protecting_group_residual": "Strip synthesis protecting group (Boc/Fmoc) prior to biological assay.",
}


@dataclass(frozen=True)
class CompiledRule:
    ruleset: str
    rule_id: str
    description: str
    smarts: str
    pattern: Chem.Mol


_COMMON_ALERTS_CACHE: list[CompiledRule] | None = None
_PROTECTING_GROUPS_CACHE: list[CompiledRule] | None = None
_NIBR_FILTER_INSTANCE: Any = None
_NIBR_LOAD_ATTEMPTED: bool = False
_MOLGRAPH_CATALOG_CACHE: Any = None
_MOLGRAPH_SEVERITY_CACHE: list[int] | None = None
_MOLGRAPH_LOAD_ATTEMPTED: bool = False


def load_common_alerts() -> list[CompiledRule]:
    """Compile all 23 Common Alerts rulesets (2,458 SMARTS) packaged with HEDGEHOG."""
    global _COMMON_ALERTS_CACHE
    if _COMMON_ALERTS_CACHE is None:
        catalog_path = _STRUCT_DATA_DIR / "common_alerts_catalog.json"
        payload = json.loads(catalog_path.read_text(encoding="utf-8"))
        compiled: list[CompiledRule] = []
        for ruleset, meta in payload.get("rulesets", {}).items():
            for entry in meta.get("rules", []):
                smarts = entry.get("smarts", "")
                if not smarts:
                    continue
                pat = Chem.MolFromSmarts(smarts)
                if pat is None:
                    continue
                compiled.append(
                    CompiledRule(
                        ruleset=ruleset,
                        rule_id=str(entry.get("rule_id", "")),
                        description=str(entry.get("description", smarts)),
                        smarts=smarts,
                        pattern=pat,
                    )
                )
        _COMMON_ALERTS_CACHE = compiled
    return _COMMON_ALERTS_CACHE


def load_protecting_groups() -> list[CompiledRule]:
    """Compile packaged protecting-group SMARTS rules."""
    global _PROTECTING_GROUPS_CACHE
    if _PROTECTING_GROUPS_CACHE is None:
        pg_path = _STRUCT_DATA_DIR / "protecting_groups.csv"
        compiled: list[CompiledRule] = []
        with pg_path.open(encoding="utf-8", newline="") as handle:
            for idx, row in enumerate(csv.DictReader(handle)):
                smarts = (row.get("smarts") or "").strip()
                if not smarts:
                    continue
                pat = Chem.MolFromSmarts(smarts)
                if pat is None:
                    continue
                compiled.append(
                    CompiledRule(
                        ruleset="ProtectingGroups",
                        rule_id=f"pg_{idx}",
                        description=(row.get("name") or smarts).strip(),
                        smarts=smarts,
                        pattern=pat,
                    )
                )
        _PROTECTING_GROUPS_CACHE = compiled
    return _PROTECTING_GROUPS_CACHE


def _get_nibr_filter():
    global _NIBR_FILTER_INSTANCE, _NIBR_LOAD_ATTEMPTED
    if not _NIBR_LOAD_ATTEMPTED:
        _NIBR_LOAD_ATTEMPTED = True
        try:
            import medchem as mc

            _NIBR_FILTER_INSTANCE = mc.structural.NIBRFilters()
        except Exception:
            _NIBR_FILTER_INSTANCE = None
    return _NIBR_FILTER_INSTANCE


def _get_molgraph_catalog():
    global _MOLGRAPH_CATALOG_CACHE, _MOLGRAPH_SEVERITY_CACHE, _MOLGRAPH_LOAD_ATTEMPTED
    if not _MOLGRAPH_LOAD_ATTEMPTED:
        _MOLGRAPH_LOAD_ATTEMPTED = True
        try:
            import medchem as mc
            import pandas as pd

            graph_path = mc.utils.loader.get_data_path("graph.csv")
            graph_df = pd.read_csv(graph_path)
            _MOLGRAPH_SEVERITY_CACHE = graph_df["severity"].astype(int).tolist()
            _MOLGRAPH_CATALOG_CACHE = mc.catalogs.NamedCatalogs.unstable_graph(
                severity_threshold=1
            )
        except Exception:
            _MOLGRAPH_CATALOG_CACHE = None
            _MOLGRAPH_SEVERITY_CACHE = None
    return _MOLGRAPH_CATALOG_CACHE, _MOLGRAPH_SEVERITY_CACHE


def resolve_warhead_patterns(
    allow_warheads: list[str] | None,
) -> list[tuple[str, Chem.Mol]]:
    """Resolve named warheads or raw SMARTS into compiled (label, pattern) pairs."""
    if not allow_warheads:
        return []
    out: list[tuple[str, Chem.Mol]] = []
    for item in allow_warheads:
        key = item.strip()
        if not key:
            continue
        smarts = WARHEAD_SMARTS.get(key.lower(), key)
        pat = Chem.MolFromSmarts(smarts)
        if pat is None:
            raise ValueError(f"Invalid warhead name or SMARTS: {item!r}")
        out.append((key, pat))
    return out


def mask_single_warhead(
    mol: Chem.Mol,
    warhead_patterns: list[tuple[str, Chem.Mol]],
) -> tuple[Chem.Mol, str | None, list[int]]:
    """Mask strictly ONE target warhead occurrence on a copy of mol.

    Returns (masked_mol, matched_warhead_label, masked_atom_indices).
    If a molecule carries two electrophilic warheads, only the first occurrence
    is neutralized so the second extraneous electrophile is still caught.
    """
    for label, pat in warhead_patterns:
        matches = mol.GetSubstructMatches(pat)
        if not matches:
            continue
        target_atoms = set(matches[0])
        rw = Chem.RWMol(mol)

        for bond in list(rw.GetBonds()):
            a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a1 in target_atoms and a2 in target_atoms:
                btype = bond.GetBondType()
                atom1 = rw.GetAtomWithIdx(a1)
                atom2 = rw.GetAtomWithIdx(a2)
                is_carbonyl_or_sulfonyl_o = btype == Chem.BondType.DOUBLE and {
                    atom1.GetAtomicNum(),
                    atom2.GetAtomicNum(),
                } in ({6, 8}, {16, 8})
                if not is_carbonyl_or_sulfonyl_o and btype in (
                    Chem.BondType.DOUBLE,
                    Chem.BondType.TRIPLE,
                ):
                    bond.SetBondType(Chem.BondType.SINGLE)
                    if {atom1.GetAtomicNum(), atom2.GetAtomicNum()} == {6, 7}:
                        for a in (atom1, atom2):
                            if a.GetAtomicNum() == 7:
                                a.SetAtomicNum(6)

        atoms_to_remove: list[int] = []
        for idx in sorted(target_atoms):
            atom = rw.GetAtomWithIdx(idx)
            anum = atom.GetAtomicNum()
            if anum in (9, 17, 35, 53) and atom.GetDegree() == 1:
                atoms_to_remove.append(idx)
            elif anum == 5:
                atom.SetAtomicNum(6)
                for nb in list(atom.GetNeighbors()):
                    if (
                        nb.GetIdx() in target_atoms
                        and nb.GetAtomicNum() == 8
                        and nb.GetDegree() == 1
                    ):
                        atoms_to_remove.append(nb.GetIdx())
            elif anum == 8 and atom.IsInRingSize(3):
                atom.SetAtomicNum(6)
            elif anum == 8 and atom.GetDegree() == 1:
                nbs = list(atom.GetNeighbors())
                if len(nbs) == 1 and nbs[0].GetIdx() in target_atoms:
                    parent = nbs[0]
                    if parent.GetAtomicNum() == 6 and parent.GetDegree() == 2:
                        atoms_to_remove.append(idx)

        for idx in sorted(set(atoms_to_remove), reverse=True):
            rw.RemoveAtom(idx)

        masked = rw.GetMol()
        try:
            Chem.SanitizeMol(masked)
            return masked, label, list(matches[0])
        except Exception:
            return Chem.Mol(mol), label, list(matches[0])

    return Chem.Mol(mol), None, []


def _evaluate_single_pass(
    mol: Chem.Mol,
    *,
    lilly_cutoff: int,
    lilly_backend: str,
    include_atom_indices: bool = False,
) -> dict[str, Any]:
    common_rules = load_common_alerts()
    pg_rules = load_protecting_groups()

    hits_by_ruleset: dict[str, list[dict[str, Any]]] = {}
    pains_hits: list[dict[str, Any]] = []
    assay_risks: set[str] = set()

    for rule in common_rules:
        if not mol.HasSubstructMatch(rule.pattern):
            continue
        rec: dict[str, Any] = {
            "rule_id": rule.rule_id,
            "description": rule.description,
            "smarts": rule.smarts,
        }
        if include_atom_indices:
            rec["atom_indices"] = [
                list(m) for m in mol.GetSubstructMatches(rule.pattern)
            ]
        hits_by_ruleset.setdefault(rule.ruleset, []).append(rec)
        if rule.ruleset == "PAINS":
            pains_hits.append(rec)
        risk = ASSAY_RISK_BY_RULESET.get(rule.ruleset)
        if risk:
            assay_risks.add(risk)

    pg_hits: list[dict[str, Any]] = []
    for rule in pg_rules:
        if not mol.HasSubstructMatch(rule.pattern):
            continue
        rec = {
            "rule_id": rule.rule_id,
            "description": rule.description,
            "smarts": rule.smarts,
        }
        if include_atom_indices:
            rec["atom_indices"] = [
                list(m) for m in mol.GetSubstructMatches(rule.pattern)
            ]
        pg_hits.append(rec)
        assay_risks.add("protecting_group_residual")

    nibr_pass = True
    nibr_severity = 0
    nibr_reasons: list[str] = []
    nibr_filter = _get_nibr_filter()
    if nibr_filter is not None:
        try:
            res = nibr_filter([mol], n_jobs=1, scheduler="threads", keep_details=True)
            if len(res) > 0:
                row = res.iloc[0]
                nibr_pass = bool(row.get("pass_filter", True))
                sev = row.get("severity", 0)
                nibr_severity = int(sev) if sev is not None and sev == sev else 0
                reasons_raw = row.get("reasons")
                if reasons_raw and str(reasons_raw) != "nan":
                    nibr_reasons = [str(reasons_raw)]
        except Exception:
            pass

    effective_lilly_backend = resolve_lilly_backend(lilly_backend)
    if effective_lilly_backend == "native":
        try:
            from medchem.structural.lilly_demerits import LillyDemeritsFilters

            lf = LillyDemeritsFilters(dthresh=lilly_cutoff)
            ldf = lf([mol], n_jobs=1, scheduler="threads")
            row = ldf.iloc[0]
            demerit_val = row.get("demerit_score")
            lilly_res = {
                "pass_filter": bool(row.get("pass_filter", False)),
                "status": str(row.get("status", "ok")),
                "demerit_score": int(demerit_val)
                if demerit_val is not None and demerit_val == demerit_val
                else 0,
                "reasons": [str(row.get("reasons"))] if row.get("reasons") else [],
                "atom_indices": {},
                "backend": "native",
            }
        except Exception:
            lilly_res = score_mol_lilly_compat(mol, demerit_cutoff=lilly_cutoff)
    else:
        lilly_res = score_mol_lilly_compat(mol, demerit_cutoff=lilly_cutoff)

    chiral_centers = FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False
    )
    undefined_stereo = sum(1 for _, label in chiral_centers if label == "?")

    molgraph_severity = 0
    mg_catalog, mg_severities = _get_molgraph_catalog()
    if mg_catalog is not None and mg_severities is not None:
        try:
            for entry in mg_catalog.GetMatches(mol):
                try:
                    entry_idx = int(entry.GetDescription())
                except (TypeError, ValueError):
                    continue
                if 0 <= entry_idx < len(mg_severities):
                    molgraph_severity = max(
                        molgraph_severity, int(mg_severities[entry_idx])
                    )
        except Exception:
            pass

    total_common_hits = sum(len(v) for v in hits_by_ruleset.values())
    return {
        "total_common_alert_hits": total_common_hits,
        "rulesets_hit": sorted(hits_by_ruleset.keys()),
        "hits_by_ruleset": hits_by_ruleset,
        "pains_hit": len(pains_hits) > 0,
        "pains_hits": pains_hits,
        "protecting_group_hit": len(pg_hits) > 0,
        "protecting_group_hits": pg_hits,
        "nibr_pass": nibr_pass,
        "nibr_severity": nibr_severity,
        "nibr_reasons": nibr_reasons,
        "molgraph_severity": molgraph_severity,
        "lilly_pass": bool(lilly_res["pass_filter"]),
        "lilly_demerit": lilly_res["demerit_score"],
        "lilly_reasons": lilly_res["reasons"],
        "lilly_atom_indices": lilly_res.get("atom_indices", {}),
        "lilly_backend": lilly_res["backend"],
        "undefined_stereocenters": undefined_stereo,
        "assay_risk_flags": sorted(assay_risks),
    }


def evaluate_dual_track_alerts(
    mol: Chem.Mol | None,
    *,
    allow_warheads: list[str] | None = None,
    lilly_cutoff: int = 160,
    lilly_backend: str = "auto",
    include_atom_indices: bool = False,
) -> dict[str, Any]:
    """Evaluate raw structural alerts and, when warheads are allowed, single-warhead masked alerts."""
    if mol is None:
        return {
            "raw": None,
            "effective": None,
            "warhead_masked": False,
            "warhead_matched": None,
            "warhead_atom_indices": [],
            "assay_risk_flags": [],
            "assay_guidance": [],
        }

    raw = _evaluate_single_pass(
        mol,
        lilly_cutoff=lilly_cutoff,
        lilly_backend=lilly_backend,
        include_atom_indices=include_atom_indices,
    )

    patterns = resolve_warhead_patterns(allow_warheads)
    warhead_masked = False
    warhead_matched: str | None = None
    warhead_atoms: list[int] = []
    effective = raw

    if patterns:
        masked_mol, matched_label, matched_atoms = mask_single_warhead(mol, patterns)
        if matched_label is not None:
            warhead_masked = True
            warhead_matched = matched_label
            warhead_atoms = matched_atoms
            effective = _evaluate_single_pass(
                masked_mol,
                lilly_cutoff=lilly_cutoff,
                lilly_backend=lilly_backend,
                include_atom_indices=include_atom_indices,
            )

    assay_flags = list(effective["assay_risk_flags"])
    guidance = [ASSAY_RISK_GUIDANCE[f] for f in assay_flags if f in ASSAY_RISK_GUIDANCE]
    return {
        "raw": raw,
        "effective": effective,
        "warhead_masked": warhead_masked,
        "warhead_matched": warhead_matched,
        "warhead_atom_indices": warhead_atoms,
        "assay_risk_flags": assay_flags,
        "assay_guidance": guidance,
    }
