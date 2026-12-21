"""Six-family structural alert engine with single-warhead masking, pharmacophore exemption, and assay-aware counterscreens."""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from rdkit import Chem

from hedgehog.funnelkit.lilly_compat import (
    resolve_lilly_backend,
    score_mol_lilly_compat,
)
from hedgehog.funnelkit.modality import WARHEAD_SMARTS
from hedgehog.funnelkit.ring_systems import (
    count_true_undefined_stereocenters,
    evaluate_ring_systems,
)

_STRUCT_DATA_DIR = Path(__file__).resolve().parents[1] / "struct_filters" / "data"

ALERT_FAMILIES: tuple[str, ...] = (
    "chemical_instability",
    "assay_interference",
    "direct_electrophile",
    "bioactivation_genotox",
    "developability_risk",
    "synthesis_cro",
)

ALERT_EVIDENCE_TIERS: tuple[str, ...] = (
    "specific_violation",
    "validated_risk",
    "putative_risk",
    "informational_match",
)

RULESET_TO_EVIDENCE_TIER: dict[str, str] = {
    "Bredt": "specific_violation",
    "StrictGenotox": "specific_violation",
    "ProtectingGroups": "specific_violation",
    "RingSystems": "specific_violation",
    "MolGraph": "specific_violation",
    "PAINS": "validated_risk",
    "AlphaScreen-Hitters": "validated_risk",
    "LuciferaseInhibitor": "validated_risk",
    "Frequent-Hitter": "validated_risk",
    "Chelator": "validated_risk",
    "HIS-Hitters": "validated_risk",
    "GST-Hitters": "validated_risk",
    "Electrophilic": "validated_risk",
    "Lilly": "validated_risk",
    "NIBR": "validated_risk",
    "ReactiveMetabolites": "putative_risk",
    "Glaxo": "putative_risk",
    "BMS": "putative_risk",
    "SureChEMBL": "putative_risk",
    "Inpharmatica": "putative_risk",
    "Genotoxic-Carcinogenicity": "informational_match",
    "Non-Genotoxic-Carcinogenicity": "informational_match",
    "DNABinder": "informational_match",
    "Toxicophore": "informational_match",
    "Skin": "informational_match",
    "Reactive-Unstable-Toxic": "informational_match",
    "Alarm-NMR": "informational_match",
    "MLSMR": "informational_match",
    "Dundee": "informational_match",
    "LINT": "informational_match",
    "LD50-Oral": "informational_match",
}

RISK_FLAG_TIER: dict[str, str] = {
    "protecting_group_residual": "specific_violation",
    "genotoxicity_risk": "specific_violation",
    "alphascreen_or_assay_interference": "validated_risk",
    "alphascreen_interference": "validated_risk",
    "luciferase_interference": "validated_risk",
    "thiol_redox_reactive": "validated_risk",
    "metal_chelator_interference": "validated_risk",
    "pfi_high_risk": "validated_risk",
    "phototoxicity_risk": "validated_risk",
    "dsc_energetic_risk": "validated_risk",
    "herg_risk_proxy": "putative_risk",
    "cad_phospholipidosis_risk": "putative_risk",
    "aggregation_risk": "putative_risk",
    "reactive_metabolite_risk": "putative_risk",
    "cns_carboxylic_acid_bbb_risk": "putative_risk",
}


NON_ELECTROPHILIC_OVERRIDES: dict[tuple[str, str], str] = {
    ("Electrophilic", "1592"): "bicyclic_naphthalene_misclassified_as_pah",
    ("Electrophilic", "1632"): "aromatic_sulfonic_acid_non_electrophilic",
}


def classify_ruleset_tier(
    ruleset: str,
    *,
    assay: str = "unknown",
    assay_relevant: bool = True,
    rule_id: str = "",
) -> str:
    """Map a hit ruleset into one of the four evidence/specificity tiers."""
    if (ruleset, str(rule_id)) in NON_ELECTROPHILIC_OVERRIDES:
        return "informational_match"
    if ruleset == "Alarm-NMR":
        return "putative_risk" if assay.lower() == "nmr" else "informational_match"
    base = RULESET_TO_EVIDENCE_TIER.get(ruleset, "informational_match")
    if (
        base == "validated_risk"
        and RULESET_TO_FAMILY.get(ruleset) == "assay_interference"
        and not assay_relevant
    ):
        return "putative_risk"
    return base


def highest_evidence_tier(tier_counts: dict[str, int]) -> str:
    """Return the highest populated evidence tier or 'none'."""
    for tier in ALERT_EVIDENCE_TIERS:
        if int(tier_counts.get(tier, 0)) > 0:
            return tier
    return "none"


# Strict, non-overlapping mechanistic partition of all 23 HEDGEHOG common_alerts rulesets.
RULESET_TO_FAMILY: dict[str, str] = {
    # Family 1: Chemical instability & generative/synthesis artifacts
    "Reactive-Unstable-Toxic": "chemical_instability",
    "Glaxo": "chemical_instability",
    "MLSMR": "chemical_instability",
    "Dundee": "chemical_instability",
    "Inpharmatica": "chemical_instability",
    "BMS": "chemical_instability",
    "LINT": "chemical_instability",
    "SureChEMBL": "chemical_instability",
    "ProtectingGroups": "chemical_instability",
    # Family 2: Assay-specific interference (never blindly equate with bad chemistry)
    "PAINS": "assay_interference",
    "AlphaScreen-Hitters": "assay_interference",
    "LuciferaseInhibitor": "assay_interference",
    "Frequent-Hitter": "assay_interference",
    "Chelator": "assay_interference",
    "HIS-Hitters": "assay_interference",
    "Alarm-NMR": "assay_interference",
    "GST-Hitters": "assay_interference",
    # Family 3: Direct electrophilic reactivity
    "Electrophilic": "direct_electrophile",
    # Family 4: Bioactivation, reactive metabolites & genotoxicity
    "Genotoxic-Carcinogenicity": "bioactivation_genotox",
    "Non-Genotoxic-Carcinogenicity": "bioactivation_genotox",
    "DNABinder": "bioactivation_genotox",
    "Toxicophore": "bioactivation_genotox",
    "LD50-Oral": "bioactivation_genotox",
    "Skin": "bioactivation_genotox",
    "ReactiveMetabolites": "bioactivation_genotox",
}

GENOTOX_RULESETS: frozenset[str] = frozenset(
    {
        "Genotoxic-Carcinogenicity",
        "DNABinder",
    }
)

ASSAY_RELEVANT_RULESETS: dict[str, frozenset[str]] = {
    "unknown": frozenset(
        {"PAINS", "AlphaScreen-Hitters", "LuciferaseInhibitor", "Frequent-Hitter"}
    ),
    "biochemical": frozenset(
        {"PAINS", "Frequent-Hitter", "Chelator", "HIS-Hitters", "GST-Hitters"}
    ),
    "alphascreen": frozenset(
        {"PAINS", "AlphaScreen-Hitters", "Frequent-Hitter", "Chelator", "HIS-Hitters"}
    ),
    "fluorescence": frozenset({"PAINS", "AlphaScreen-Hitters", "Frequent-Hitter"}),
    "luciferase": frozenset({"LuciferaseInhibitor", "PAINS", "Frequent-Hitter"}),
    "nmr": frozenset({"Alarm-NMR", "Frequent-Hitter"}),
    "cell": frozenset({"Frequent-Hitter", "Chelator"}),
    # Biophysical / structural formats are largely immune to optical AlphaScreen/Luciferase/PAINS artifacts.
    "spr": frozenset(),
    "dsf": frozenset(),
    "xray": frozenset(),
}

SOFT_TUNABLE_WARHEADS: frozenset[str] = frozenset(
    {
        "acrylamide",
        "methacrylamide",
        "propiolamide",
        "vinyl_sulfone",
        "vinyl_sulfonamide",
        "nitrile",
        "cyanamide",
        "alpha_ketoamide",
        "boronic_acid",
        "beta_lactam",
    }
)

HYPER_REACTIVE_WARHEADS: frozenset[str] = frozenset(
    {
        "chloroacetamide",
        "bromoacetamide",
        "sulfonyl_fluoride",
        "epoxide",
        "aldehyde",
        "michael_enone",
    }
)

EXEMPT_PHARMACOPHORE_SMARTS: dict[str, str] = {
    "hydroxamate": "[#6](=[OX1])[NX3H1][OX2H1]",
    "boronic_acid": "[BX3]([OX2H1])[OX2H1]",
    "carboxylic_acid": "[CX3](=[OX1])[OX2H1,OX1-]",
    "phthalimide": "[#7;r5]1-[#6](=[#8])-c2ccccc2-[#6]1=[#8]",
    "catechol": "[OX2H1]c1ccccc1[OX2H1]",
    "nitro": "[$([NX3](=O)=O),$([NX3+](=O)[O-])](~[OX1,OX1-])~[OX1,OX1-]",
    "tetrazole": "c1nnn[nH]1",
    "sulfonamide": "[SX4](=[OX1])(=[OX1])[NX3]",
    "thiol": "[#6][SX2H1]",
    "michael_acceptor": "[CH2,CH1]=[CH1][CX3](=[OX1])",
}

REACTIVE_METABOLITE_SMARTS: tuple[tuple[str, str, str], ...] = (
    ("rm_furan", "furan_cyp_bioactivation", "c1ccoc1"),
    ("rm_thiophene", "thiophene_s_oxide_epoxide", "c1ccsc1"),
    ("rm_aniline", "primary_aniline_bioactivation", "[NX3H2][c]"),
    (
        "rm_nitro_arom",
        "aromatic_nitro_reduction_risk",
        "[a][$([NX3](=O)=O),$([NX3+](=O)[O-])]",
    ),
    ("rm_acyl_gluc", "carboxylic_acid_acyl_glucuronide", "[CX3](=[OX1])[OX2H1,OX1-]"),
    ("rm_term_alkyne", "terminal_alkyne_cyp_mbi", "[CX2H1]#[CX2]"),
    ("rm_catechol", "catechol_ortho_quinone_risk", "[OX2H1]c1ccccc1[OX2H1]"),
    ("rm_hydroquinone", "hydroquinone_quinone_risk", "[OX2H1]c1ccc([OX2H1])cc1"),
    ("rm_aminophenol", "para_aminophenol_quinoneimine", "[NX3;H2,H1]c1ccc([OX2H1])cc1"),
    ("rm_hydrazine", "hydrazine_hydrazide_bioactivation", "[NX3][NX3]"),
    ("rm_thioamide", "thioamide_thiourea_hepatotox", "[#6](=[SX1])[NX3]"),
    ("rm_mdp", "methylenedioxyphenyl_cyp_mbi", "c1cc2OCOc2cc1"),
)

# High-specificity Kazius / Benigni-Bossa Ames mutagenicity hazards for lead-opt hard gate
# (separates true mutagens from broad low-specificity anilide/aromatic hits in DNABinder/Genotoxic-Carcinogenicity).
STRICT_GENOTOX_SMARTS: tuple[tuple[str, str, str], ...] = (
    ("gtx_nitrosamine", "n_nitrosamine_mutagen", "[#7]-[#7]=[OX1]"),
    ("gtx_arom_nitroso", "aromatic_nitroso_mutagen", "[a][NX2]=[OX1]"),
    ("gtx_aziridine", "aziridine_alkylator", "[NX3r3]1[#6r3][#6r3]1"),
    ("gtx_mustard", "nitrogen_sulfur_mustard", "[#7,#16][CH2][CH2][Cl,Br,I]"),
    (
        "gtx_alkyl_sulfonate",
        "alkyl_sulfonate_alkylator",
        "[CX4][OX2][SX4](=[OX1])(=[OX1])[#6,#8]",
    ),
    ("gtx_triazene", "triazene_alkylator", "[#7]=[#7]-[#7]"),
    (
        "gtx_diazonium",
        "diazo_diazonium_mutagen",
        "[$([#6]=[NX2+]=[NX1-]),$([#6][NX2+]#[NX1])]",
    ),
    (
        "gtx_11_hydrazine",
        "1,1-Disubstituted hydrazine (UDMH-class mutagen)",
        "[NX3;H2][NX3;!$([#7][CX3,SX4]=O)]",
    ),
    (
        "gtx_aryl_hydroxylamine",
        "Aromatic hydroxylamine (direct Ames mutagen)",
        "[a][NX3;H1,H0][OX2H1]",
    ),
    (
        "gtx_aminobiphenyl",
        "4-Aminobiphenyl / 2-naphthylamine class carcinogen",
        "[$([NX3H2]c1ccc(-c2ccccc2)cc1),$([NX3H2]c1ccc2ccccc2c1)]",
    ),
    (
        "gtx_azide",
        "organic_azide_mutagen",
        "[$([#6][NX2]=[NX2+]=[NX1-]),$([#6][NX2-][NX2+]#[NX1])]",
    ),
    ("gtx_hydrazine", "hydrazine_mutagen", "[NX3;H2,H1][NX3;H2,H1]"),
    ("gtx_acyl_halide", "acyl_halide_alkylator", "[CX3](=[OX1])[Cl,Br,I]"),
)

ASSAY_RISK_BY_RULESET: dict[str, str] = {
    "PAINS": "alphascreen_or_assay_interference",
    "AlphaScreen-Hitters": "alphascreen_interference",
    "LuciferaseInhibitor": "luciferase_interference",
    "Frequent-Hitter": "aggregation_risk",
    "Electrophilic": "thiol_redox_reactive",
    "GST-Hitters": "thiol_redox_reactive",
    "HIS-Hitters": "metal_chelator_interference",
    "Chelator": "metal_chelator_interference",
    "StrictGenotox": "genotoxicity_risk",
    "ReactiveMetabolites": "reactive_metabolite_risk",
}

ASSAY_RISK_GUIDANCE: dict[str, str] = {
    "aggregation_risk": "Run detergent counterscreen (0.01% Tween-20 / Triton X-100) and DLS.",
    "thiol_redox_reactive": "Run GSH/DTT thiol-reactivity and redox-cycling counterscreens; confirm by SPR/DSF.",
    "alphascreen_interference": "Confirm activity in orthogonal non-AlphaScreen format (SPR/ITC/TR-FRET).",
    "alphascreen_or_assay_interference": "PAINS motif: verify orthogonal binding (SPR/DSF) before hit expansion.",
    "luciferase_interference": "Confirm outside luciferase reporter assay.",
    "metal_chelator_interference": "Check metal-ion dependence (EDTA/Zn titration) and metalloenzyme selectivity.",
    "protecting_group_residual": "Strip synthesis protecting group (Boc/Fmoc/Cbz/TBS/etc.) prior to biological assay.",
    "genotoxicity_risk": "Run Ames / micronucleus assay before advancing past hit-to-lead.",
    "reactive_metabolite_risk": "Run GSH trapping + CYP TDI (time-dependent inhibition) and evaluate bioisostere MMP replacements.",
    "cad_phospholipidosis_risk": "Monitor basic pKa / cLogP; evaluate phospholipidosis (HCS) and hERG patch-clamp.",
    "herg_risk_proxy": "Run automated hERG patch-clamp early; attenuate basicity or cLogP via MMP.",
    "phototoxicity_risk": "Check UV-Vis molar absorptivity (290-700 nm) and 3T3 NRU phototoxicity if absorbing.",
    "pfi_high_risk": "Measure shake-flask logD7.4 and kinetic solubility; reduce aromatic ring count.",
    "dsc_energetic_risk": "Run DSC thermal hazard screening before scale-up synthesis.",
}


@dataclass(frozen=True)
class CompiledRule:
    ruleset: str
    family: str
    rule_id: str
    description: str
    smarts: str
    pattern: Chem.Mol


_COMMON_ALERTS_CACHE: list[CompiledRule] | None = None
_PROTECTING_GROUPS_CACHE: list[CompiledRule] | None = None
_REACTIVE_METABOLITES_CACHE: list[CompiledRule] | None = None
_STRICT_GENOTOX_CACHE: list[CompiledRule] | None = None
_NIBR_FILTER_INSTANCE: Any = None
_NIBR_LOAD_ATTEMPTED: bool = False
_MOLGRAPH_CATALOG_CACHE: Any = None
_MOLGRAPH_SEVERITY_CACHE: list[int] | None = None
_MOLGRAPH_LOAD_ATTEMPTED: bool = False


def load_common_alerts() -> list[CompiledRule]:
    """Compile all 23 Common Alerts rulesets (2,458 SMARTS) tagged with mechanistic family."""
    global _COMMON_ALERTS_CACHE
    if _COMMON_ALERTS_CACHE is None:
        catalog_path = _STRUCT_DATA_DIR / "common_alerts_catalog.json"
        payload = json.loads(catalog_path.read_text(encoding="utf-8"))
        compiled: list[CompiledRule] = []
        for ruleset, meta in payload.get("rulesets", {}).items():
            family = RULESET_TO_FAMILY.get(ruleset, "chemical_instability")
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
                        family=family,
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
                        family="chemical_instability",
                        rule_id=f"pg_{idx}",
                        description=(row.get("name") or smarts).strip(),
                        smarts=smarts,
                        pattern=pat,
                    )
                )
        _PROTECTING_GROUPS_CACHE = compiled
    return _PROTECTING_GROUPS_CACHE


def load_reactive_metabolite_rules() -> list[CompiledRule]:
    """Compile curated reactive-metabolite bioactivation SMARTS."""
    global _REACTIVE_METABOLITES_CACHE
    if _REACTIVE_METABOLITES_CACHE is None:
        compiled: list[CompiledRule] = []
        for rule_id, desc, smarts in REACTIVE_METABOLITE_SMARTS:
            pat = Chem.MolFromSmarts(smarts)
            if pat is None:
                continue
            compiled.append(
                CompiledRule(
                    ruleset="ReactiveMetabolites",
                    family="bioactivation_genotox",
                    rule_id=rule_id,
                    description=desc,
                    smarts=smarts,
                    pattern=pat,
                )
            )
        _REACTIVE_METABOLITES_CACHE = compiled
    return _REACTIVE_METABOLITES_CACHE


def load_strict_genotox_rules() -> list[CompiledRule]:
    """Compile high-specificity Ames mutagenicity SMARTS."""
    global _STRICT_GENOTOX_CACHE
    if _STRICT_GENOTOX_CACHE is None:
        compiled: list[CompiledRule] = []
        for rule_id, desc, smarts in STRICT_GENOTOX_SMARTS:
            pat = Chem.MolFromSmarts(smarts)
            if pat is None:
                continue
            compiled.append(
                CompiledRule(
                    ruleset="StrictGenotox",
                    family="bioactivation_genotox",
                    rule_id=rule_id,
                    description=desc,
                    smarts=smarts,
                    pattern=pat,
                )
            )
        _STRICT_GENOTOX_CACHE = compiled
    return _STRICT_GENOTOX_CACHE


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


def resolve_exempt_patterns(
    exempt_smarts: list[str] | None,
) -> list[tuple[str, Chem.Mol]]:
    """Resolve named pharmacophores or raw SMARTS into compiled (label, pattern) pairs."""
    if not exempt_smarts:
        return []
    out: list[tuple[str, Chem.Mol]] = []
    for item in exempt_smarts:
        key = item.strip()
        if not key:
            continue
        smarts = EXEMPT_PHARMACOPHORE_SMARTS.get(key.lower(), key)
        pat = Chem.MolFromSmarts(smarts)
        if pat is None:
            raise ValueError(f"Invalid exempt pharmacophore name or SMARTS: {item!r}")
        out.append((key, pat))
    return out


def classify_warhead_reactivity(warhead_label: str | None) -> str | None:
    """Classify a covalent warhead as soft_tunable, hyper_reactive, or custom."""
    if not warhead_label:
        return None
    low = warhead_label.strip().lower()
    if low in SOFT_TUNABLE_WARHEADS:
        return "soft_tunable"
    if low in HYPER_REACTIVE_WARHEADS:
        return "hyper_reactive"
    return "custom"


def _mask_exempt_atoms_for_nibr(mol: Chem.Mol, exempt_atoms: set[int]) -> Chem.Mol:
    """Neutralize exempted pharmacophore atoms cleanly before NIBR/MolGraph/Lilly evaluation."""
    if not exempt_atoms:
        return mol
    rw = Chem.RWMol(mol)
    atoms_to_remove: list[int] = []
    for idx in sorted(exempt_atoms):
        if idx >= rw.GetNumAtoms():
            continue
        atom = rw.GetAtomWithIdx(idx)
        anum = atom.GetAtomicNum()
        if atom.IsInRing():
            if not atom.GetIsAromatic() and anum in {7, 8, 16}:
                atom.SetAtomicNum(6)
                atom.SetFormalCharge(0)
            continue
        if anum == 5:
            atom.SetAtomicNum(6)
            atom.SetFormalCharge(0)
        elif anum == 16 and atom.GetTotalNumHs() >= 1:
            atom.SetAtomicNum(6)
            atom.SetFormalCharge(0)
        elif anum == 7 and atom.GetFormalCharge() == 1:
            # Nitro group [N+](=O)[O-] -> methyl
            for nbr in atom.GetNeighbors():
                if nbr.GetIdx() in exempt_atoms and nbr.GetAtomicNum() == 8:
                    atoms_to_remove.append(nbr.GetIdx())
            atom.SetAtomicNum(6)
            atom.SetFormalCharge(0)
        elif anum == 7 and atom.GetFormalCharge() == 0:
            # Check hydroxamate -C(=O)-NH-OH or neutral nitro -N(=O)=O
            o_nbrs = [
                n
                for n in atom.GetNeighbors()
                if n.GetIdx() in exempt_atoms and n.GetAtomicNum() == 8
            ]
            c_carb_nbrs = [
                n
                for n in atom.GetNeighbors()
                if n.GetIdx() in exempt_atoms
                and n.GetAtomicNum() == 6
                and any(
                    cn.GetIdx() in exempt_atoms
                    and cn.GetAtomicNum() == 8
                    and rw.GetBondBetweenAtoms(n.GetIdx(), cn.GetIdx()).GetBondType()
                    == Chem.BondType.DOUBLE
                    for cn in n.GetNeighbors()
                )
            ]
            if len(o_nbrs) == 2:
                for n in o_nbrs:
                    atoms_to_remove.append(n.GetIdx())
                atom.SetAtomicNum(6)
                atom.SetFormalCharge(0)
            elif o_nbrs and c_carb_nbrs:
                # Hydroxamate C(=O)-NH-OH -> neutralize carbonyl O= and remove -NH-OH so cinnamoyl enone is not flagged
                for cn in c_carb_nbrs:
                    for c_nbr in cn.GetNeighbors():
                        if c_nbr.GetIdx() in exempt_atoms and c_nbr.GetAtomicNum() == 8:
                            atoms_to_remove.append(c_nbr.GetIdx())
                for n in o_nbrs:
                    atoms_to_remove.append(n.GetIdx())
                atoms_to_remove.append(idx)
        elif anum == 8 and atom.GetDegree() == 1:
            nbr = atom.GetNeighbors()[0]
            bond = rw.GetBondBetweenAtoms(idx, nbr.GetIdx())
            if bond is not None and bond.GetBondType() == Chem.BondType.SINGLE:
                if nbr.GetAtomicNum() == 7 and nbr.GetIdx() in exempt_atoms:
                    atoms_to_remove.append(idx)
                elif nbr.GetAtomicNum() == 6 and nbr.GetIsAromatic():
                    # Catechol / phenol OH -> methyl
                    atom.SetAtomicNum(6)
                    atom.SetFormalCharge(0)
                else:
                    atom.SetAtomicNum(6)
                    atom.SetFormalCharge(0)
    for idx in sorted(set(atoms_to_remove), reverse=True):
        if idx < rw.GetNumAtoms():
            rw.RemoveAtom(idx)
    masked = rw.GetMol()
    try:
        Chem.SanitizeMol(masked)
        return masked
    except Exception:
        return mol


def mask_single_warhead(
    mol: Chem.Mol,
    warhead_patterns: list[tuple[str, Chem.Mol]],
) -> tuple[Chem.Mol, str | None, list[int], bool]:
    """Neutralize strictly ONE covalent warhead occurrence."""
    for label, pat in warhead_patterns:
        matches = mol.GetSubstructMatches(pat)
        if not matches:
            continue
        target_atoms = set(matches[0])
        if label in {"beta_lactam", "epoxide"}:
            return Chem.Mol(mol), label, sorted(target_atoms), True

        rw = Chem.RWMol(mol)
        atoms_to_remove: list[int] = []
        mutated = False

        if label in {
            "acrylamide",
            "methacrylamide",
            "michael_enone",
            "vinyl_sulfone",
            "vinyl_sulfonamide",
        }:
            for bond in rw.GetBonds():
                if bond.GetBondType() == Chem.BondType.DOUBLE:
                    a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                    if a1 in target_atoms and a2 in target_atoms:
                        if (
                            rw.GetAtomWithIdx(a1).GetAtomicNum() == 6
                            and rw.GetAtomWithIdx(a2).GetAtomicNum() == 6
                        ):
                            bond.SetBondType(Chem.BondType.SINGLE)
                            mutated = True
        elif label == "propiolamide":
            for bond in rw.GetBonds():
                if bond.GetBondType() == Chem.BondType.TRIPLE:
                    a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                    if a1 in target_atoms and a2 in target_atoms:
                        bond.SetBondType(Chem.BondType.SINGLE)
                        mutated = True
        elif label in {"chloroacetamide", "bromoacetamide"}:
            for idx in target_atoms:
                if rw.GetAtomWithIdx(idx).GetAtomicNum() in {17, 35}:
                    atoms_to_remove.append(idx)
                    mutated = True
        elif label == "sulfonyl_fluoride":
            for idx in target_atoms:
                if rw.GetAtomWithIdx(idx).GetAtomicNum() == 9:
                    rw.GetAtomWithIdx(idx).SetAtomicNum(6)
                    mutated = True
        elif label in {"nitrile", "nitrile_peptidomimetic", "cyanamide"}:
            for bond in rw.GetBonds():
                if bond.GetBondType() == Chem.BondType.TRIPLE:
                    a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                    if a1 in target_atoms and a2 in target_atoms:
                        bond.SetBondType(Chem.BondType.SINGLE)
                        for i in (a1, a2):
                            a = rw.GetAtomWithIdx(i)
                            if a.GetAtomicNum() == 7:
                                a.SetAtomicNum(6)
                        mutated = True
        elif label == "aldehyde":
            for bond in rw.GetBonds():
                if bond.GetBondType() == Chem.BondType.DOUBLE:
                    a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                    if a1 in target_atoms and a2 in target_atoms:
                        if {
                            rw.GetAtomWithIdx(a1).GetAtomicNum(),
                            rw.GetAtomWithIdx(a2).GetAtomicNum(),
                        } == {6, 8}:
                            bond.SetBondType(Chem.BondType.SINGLE)
                            mutated = True
        elif label == "alpha_ketoamide":
            for idx in target_atoms:
                atom = rw.GetAtomWithIdx(idx)
                if atom.GetAtomicNum() != 6:
                    continue
                nbrs = list(atom.GetNeighbors())
                if not any(n.GetAtomicNum() == 7 for n in nbrs):
                    for nbr in nbrs:
                        if nbr.GetAtomicNum() == 8:
                            b = rw.GetBondBetweenAtoms(idx, nbr.GetIdx())
                            if (
                                b is not None
                                and b.GetBondType() == Chem.BondType.DOUBLE
                            ):
                                atoms_to_remove.append(nbr.GetIdx())
                                mutated = True
        elif label == "boronic_acid":
            for idx in target_atoms:
                if rw.GetAtomWithIdx(idx).GetAtomicNum() == 5:
                    rw.GetAtomWithIdx(idx).SetAtomicNum(6)
                    mutated = True
                    for nbr in rw.GetAtomWithIdx(idx).GetNeighbors():
                        if nbr.GetIdx() in target_atoms and nbr.GetAtomicNum() == 8:
                            atoms_to_remove.append(nbr.GetIdx())

        if not mutated:
            return Chem.Mol(mol), label, sorted(target_atoms), True

        for idx in sorted(set(atoms_to_remove), reverse=True):
            rw.RemoveAtom(idx)

        masked = rw.GetMol()
        try:
            Chem.SanitizeMol(masked)
            return masked, label, sorted(target_atoms), False
        except Exception:
            return Chem.Mol(mol), label, sorted(target_atoms), True

    return Chem.Mol(mol), None, [], False


def _match_is_exempt(
    match_atoms: tuple[int, ...],
    exempt_atoms: set[int],
    *,
    mol: Chem.Mol | None = None,
    strict: bool = False,
) -> bool:
    if not exempt_atoms or not match_atoms:
        return False
    m_set = set(match_atoms)
    if m_set.issubset(exempt_atoms):
        return True
    if strict or mol is None:
        return False
    # Allow at most 1 non-exempt anchor carbon (e.g. [#6]-C(=O)NO, [c]-NO2, [#6]-SH)
    # ONLY when EVERY heteroatom in the alert match is inside exempt_atoms.
    outside = m_set - exempt_atoms
    if len(outside) > 1:
        return False
    if any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in outside):
        return False
    heteros = [i for i in m_set if mol.GetAtomWithIdx(i).GetAtomicNum() != 6]
    return bool(heteros) and all(i in exempt_atoms for i in heteros)


def _evaluate_single_pass(
    mol: Chem.Mol,
    *,
    lilly_cutoff: int,
    lilly_backend: str,
    assay: str = "unknown",
    exempt_atoms: set[int] | None = None,
    ring_systems_db: str | Path | None = None,
    ring_systems_mol: Chem.Mol | None = None,
    include_atom_indices: bool = False,
) -> dict[str, Any]:
    common_rules = load_common_alerts()
    pg_rules = load_protecting_groups()
    rm_rules = load_reactive_metabolite_rules()
    strict_gtx_rules = load_strict_genotox_rules()
    exempt_set = exempt_atoms or set()
    relevant_assay_sets = ASSAY_RELEVANT_RULESETS.get(
        assay.lower(), ASSAY_RELEVANT_RULESETS["unknown"]
    )

    hits_by_ruleset: dict[str, list[dict[str, Any]]] = {}
    hits_by_family: dict[str, list[dict[str, Any]]] = {
        fam: [] for fam in ALERT_FAMILIES
    }
    hits_by_tier: dict[str, list[dict[str, Any]]] = {
        tier: [] for tier in ALERT_EVIDENCE_TIERS
    }
    exempted_hits: list[dict[str, Any]] = []
    pains_hits: list[dict[str, Any]] = []
    assay_relevant_hits: list[dict[str, Any]] = []
    genotox_hits: list[dict[str, Any]] = []
    strict_genotox_hits: list[dict[str, Any]] = []
    assay_risks: set[str] = set()

    for rule in common_rules:
        if not mol.HasSubstructMatch(rule.pattern):
            continue
        matches = mol.GetSubstructMatches(rule.pattern)
        kept_matches = [
            m
            for m in matches
            if not _match_is_exempt(
                m,
                exempt_set,
                mol=mol,
                strict=(
                    rule.ruleset in GENOTOX_RULESETS or rule.ruleset == "StrictGenotox"
                ),
            )
        ]
        if not kept_matches:
            exempted_hits.append(
                {
                    "ruleset": rule.ruleset,
                    "family": rule.family,
                    "rule_id": rule.rule_id,
                    "description": rule.description,
                }
            )
            continue
        rec: dict[str, Any] = {
            "ruleset": rule.ruleset,
            "family": rule.family,
            "rule_id": rule.rule_id,
            "description": rule.description,
            "smarts": rule.smarts,
            "evidence_tier": classify_ruleset_tier(
                rule.ruleset,
                assay=assay,
                assay_relevant=(
                    rule.family != "assay_interference"
                    or rule.ruleset in relevant_assay_sets
                ),
                rule_id=rule.rule_id,
            ),
        }
        if include_atom_indices:
            rec["atom_indices"] = [list(m) for m in kept_matches]
        hits_by_ruleset.setdefault(rule.ruleset, []).append(rec)
        hits_by_family[rule.family].append(rec)
        hits_by_tier[rec["evidence_tier"]].append(rec)
        if rule.ruleset == "PAINS":
            pains_hits.append(rec)
        if rule.family == "assay_interference" and rule.ruleset in relevant_assay_sets:
            assay_relevant_hits.append(rec)
        if rule.ruleset in GENOTOX_RULESETS:
            genotox_hits.append(rec)
        risk: str | None = None
        if (rule.ruleset, str(rule.rule_id)) in NON_ELECTROPHILIC_OVERRIDES:
            risk = None
        elif rule.ruleset == "Alarm-NMR" and assay.lower() == "nmr":
            risk = "thiol_redox_reactive"
        elif rule.family == "assay_interference":
            if rule.ruleset in relevant_assay_sets:
                risk = ASSAY_RISK_BY_RULESET.get(rule.ruleset)
        else:
            risk = ASSAY_RISK_BY_RULESET.get(rule.ruleset)
        if risk:
            assay_risks.add(risk)

    pg_hits: list[dict[str, Any]] = []
    for rule in pg_rules:
        if not mol.HasSubstructMatch(rule.pattern):
            continue
        matches = mol.GetSubstructMatches(rule.pattern)
        kept_matches = [
            m
            for m in matches
            if not _match_is_exempt(
                m,
                exempt_set,
                mol=mol,
                strict=(
                    rule.ruleset in GENOTOX_RULESETS or rule.ruleset == "StrictGenotox"
                ),
            )
        ]
        if not kept_matches:
            exempted_hits.append(
                {
                    "ruleset": rule.ruleset,
                    "family": rule.family,
                    "rule_id": rule.rule_id,
                    "description": rule.description,
                }
            )
            continue
        rec = {
            "ruleset": rule.ruleset,
            "family": rule.family,
            "rule_id": rule.rule_id,
            "description": rule.description,
            "smarts": rule.smarts,
            "evidence_tier": "specific_violation",
        }
        if include_atom_indices:
            rec["atom_indices"] = [list(m) for m in kept_matches]
        pg_hits.append(rec)
        hits_by_family["chemical_instability"].append(rec)
        hits_by_tier["specific_violation"].append(rec)
        assay_risks.add("protecting_group_residual")

    rm_hits: list[dict[str, Any]] = []
    for rule in rm_rules:
        if not mol.HasSubstructMatch(rule.pattern):
            continue
        matches = mol.GetSubstructMatches(rule.pattern)
        kept_matches = [
            m
            for m in matches
            if not _match_is_exempt(
                m,
                exempt_set,
                mol=mol,
                strict=(
                    rule.ruleset in GENOTOX_RULESETS or rule.ruleset == "StrictGenotox"
                ),
            )
        ]
        if not kept_matches:
            exempted_hits.append(
                {
                    "ruleset": rule.ruleset,
                    "family": rule.family,
                    "rule_id": rule.rule_id,
                    "description": rule.description,
                }
            )
            continue
        rec = {
            "ruleset": rule.ruleset,
            "family": rule.family,
            "rule_id": rule.rule_id,
            "description": rule.description,
            "smarts": rule.smarts,
            "evidence_tier": "putative_risk",
        }
        if include_atom_indices:
            rec["atom_indices"] = [list(m) for m in kept_matches]
        rm_hits.append(rec)
        hits_by_family["bioactivation_genotox"].append(rec)
        hits_by_tier["putative_risk"].append(rec)
        assay_risks.add("reactive_metabolite_risk")

    for rule in strict_gtx_rules:
        if not mol.HasSubstructMatch(rule.pattern):
            continue
        matches = mol.GetSubstructMatches(rule.pattern)
        kept_matches = [
            m
            for m in matches
            if not _match_is_exempt(
                m,
                exempt_set,
                mol=mol,
                strict=(
                    rule.ruleset in GENOTOX_RULESETS or rule.ruleset == "StrictGenotox"
                ),
            )
        ]
        if not kept_matches:
            exempted_hits.append(
                {
                    "ruleset": rule.ruleset,
                    "family": rule.family,
                    "rule_id": rule.rule_id,
                    "description": rule.description,
                }
            )
            continue
        rec = {
            "ruleset": rule.ruleset,
            "family": rule.family,
            "rule_id": rule.rule_id,
            "description": rule.description,
            "smarts": rule.smarts,
            "evidence_tier": "specific_violation",
        }
        if include_atom_indices:
            rec["atom_indices"] = [list(m) for m in kept_matches]
        strict_genotox_hits.append(rec)
        hits_by_family["bioactivation_genotox"].append(rec)
        hits_by_tier["specific_violation"].append(rec)
        assay_risks.add("genotoxicity_risk")

    ring_info = evaluate_ring_systems(
        ring_systems_mol if ring_systems_mol is not None else mol
    )
    if ring_info["bredt_violation"]:
        bredt_rec = {
            "ruleset": "Bredt",
            "family": "chemical_instability",
            "rule_id": "bredt_bridgehead_double_bond",
            "description": "Bridgehead double bond violating Bredt rule",
            "evidence_tier": "specific_violation",
            "atom_indices": [ring_info["bredt_atom_indices"]]
            if include_atom_indices
            else [],
        }
        hits_by_family["chemical_instability"].append(bredt_rec)
        hits_by_tier["specific_violation"].append(bredt_rec)
    if ring_info["ring_system_unseen_non_macrocycle_count"] > 0:
        rs_rec = {
            "ruleset": "RingSystems",
            "family": "chemical_instability",
            "rule_id": "chembl_unseen_ring_system",
            "description": "Unseen non-macrocycle ring system in ChEMBL: "
            + ", ".join(ring_info["unseen_non_macrocycle_ring_systems"][:3]),
            "evidence_tier": "specific_violation",
        }
        hits_by_family["chemical_instability"].append(rs_rec)
        hits_by_tier["specific_violation"].append(rs_rec)

    nibr_pass = True
    nibr_severity = 0
    nibr_reasons: list[str] = []
    nibr_filter = _get_nibr_filter()
    if nibr_filter is not None:
        try:
            nibr_mol = (
                _mask_exempt_atoms_for_nibr(mol, exempt_atoms) if exempt_atoms else mol
            )
            res = nibr_filter(
                [nibr_mol], n_jobs=1, scheduler="threads", keep_details=True
            )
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
    if (
        effective_lilly_backend == "native"
        and not exempt_atoms
        and mol.GetNumHeavyAtoms() <= 45
    ):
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
            lilly_res = score_mol_lilly_compat(
                mol, demerit_cutoff=lilly_cutoff, exempt_atoms=exempt_atoms
            )
    else:
        lilly_mol = (
            _mask_exempt_atoms_for_nibr(mol, exempt_atoms) if exempt_atoms else mol
        )
        lilly_res = score_mol_lilly_compat(
            lilly_mol,
            demerit_cutoff=lilly_cutoff,
            exempt_atoms=exempt_atoms if lilly_mol is mol else None,
        )

    if not lilly_res["pass_filter"]:
        lilly_summary = ", ".join(lilly_res["reasons"][:3])
        lilly_rec = {
            "ruleset": "Lilly",
            "family": "direct_electrophile",
            "rule_id": "lilly_demerit",
            "description": f"Lilly demerits={lilly_res['demerit_score']} ({lilly_summary})",
            "evidence_tier": "validated_risk",
            "atom_indices": lilly_res.get("atom_indices", {})
            if include_atom_indices
            else {},
        }
        hits_by_family["direct_electrophile"].append(lilly_rec)
        hits_by_tier["validated_risk"].append(lilly_rec)
    if not nibr_pass:
        nibr_rec = {
            "ruleset": "NIBR",
            "family": "direct_electrophile",
            "rule_id": "nibr_filter",
            "description": f"NIBR severity={nibr_severity}"
            + (f" ({'; '.join(nibr_reasons[:2])})" if nibr_reasons else ""),
            "evidence_tier": "validated_risk",
        }
        hits_by_family["direct_electrophile"].append(nibr_rec)
        hits_by_tier["validated_risk"].append(nibr_rec)

    undefined_stereo = count_true_undefined_stereocenters(mol)

    molgraph_severity = 0
    mg_catalog, mg_severities = _get_molgraph_catalog()
    if mg_catalog is not None and mg_severities is not None:
        try:
            mg_mol = (
                _mask_exempt_atoms_for_nibr(mol, exempt_atoms) if exempt_atoms else mol
            )
            for entry in mg_catalog.GetMatches(mg_mol):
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
    family_counts = {fam: len(hits_by_family[fam]) for fam in ALERT_FAMILIES}
    if molgraph_severity >= 5:
        mg_rec = {
            "ruleset": "MolGraph",
            "family": "chemical_instability",
            "rule_id": "molgraph_instability",
            "description": f"MolGraph instability severity={molgraph_severity}",
            "evidence_tier": "specific_violation",
        }
        hits_by_family["chemical_instability"].append(mg_rec)
        hits_by_tier["specific_violation"].append(mg_rec)
        family_counts["chemical_instability"] = len(
            hits_by_family["chemical_instability"]
        )
    tier_counts = {tier: len(hits_by_tier[tier]) for tier in ALERT_EVIDENCE_TIERS}
    return {
        "total_common_alert_hits": total_common_hits,
        "rulesets_hit": sorted(hits_by_ruleset.keys()),
        "hits_by_ruleset": hits_by_ruleset,
        "hits_by_family": hits_by_family,
        "family_counts": family_counts,
        "hits_by_tier": hits_by_tier,
        "tier_counts": tier_counts,
        "highest_alert_tier": highest_evidence_tier(tier_counts),
        "exempted_hits": exempted_hits,
        "pains_hit": len(pains_hits) > 0,
        "pains_hits": pains_hits,
        "assay_relevant_hits": assay_relevant_hits,
        "assay_relevant_hit_count": len(assay_relevant_hits),
        "protecting_group_hit": len(pg_hits) > 0,
        "protecting_group_hits": pg_hits,
        "reactive_metabolite_hit": len(rm_hits) > 0,
        "reactive_metabolite_hits": rm_hits,
        "genotox_hit": len(genotox_hits) > 0,
        "genotox_hits": genotox_hits,
        "strict_genotox_hit": len(strict_genotox_hits) > 0,
        "strict_genotox_hits": strict_genotox_hits,
        "ring_systems": ring_info,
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
        "assay_guidance": [
            ASSAY_RISK_GUIDANCE[f]
            for f in sorted(assay_risks)
            if f in ASSAY_RISK_GUIDANCE
        ],
    }


def evaluate_dual_track_alerts(
    mol: Chem.Mol | None,
    *,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    assay: str = "unknown",
    lilly_cutoff: int = 160,
    lilly_backend: str = "auto",
    ring_systems_db: str | Path | None = None,
    ring_systems_mol: Chem.Mol | None = None,
    include_atom_indices: bool = False,
) -> dict[str, Any]:
    """Evaluate 6-family alerts with optional single-warhead masking and pharmacophore exemption."""
    if mol is None:
        return {
            "raw": None,
            "effective": None,
            "warhead_masked": False,
            "warhead_matched": None,
            "warhead_reactivity_class": None,
            "warhead_atom_indices": [],
            "exempt_pharmacophores_matched": [],
            "exempt_atom_indices": [],
            "assay_risk_flags": [],
            "assay_guidance": [],
            "tier_counts": {tier: 0 for tier in ALERT_EVIDENCE_TIERS},
            "highest_alert_tier": "none",
        }

    exempt_patterns = resolve_exempt_patterns(exempt_smarts)
    exempt_atoms: set[int] = set()
    exempt_matched_labels: list[str] = []
    for label, pat in exempt_patterns:
        matches = mol.GetSubstructMatches(pat)
        if matches:
            exempt_matched_labels.append(label)
            for m in matches:
                exempt_atoms.update(m)

    raw = _evaluate_single_pass(
        mol,
        lilly_cutoff=lilly_cutoff,
        lilly_backend=lilly_backend,
        assay=assay,
        exempt_atoms=None,
        ring_systems_db=ring_systems_db,
        ring_systems_mol=mol,
        include_atom_indices=include_atom_indices,
    )

    patterns = resolve_warhead_patterns(allow_warheads)
    warhead_masked = False
    warhead_matched: str | None = None
    warhead_atoms: list[int] = []
    effective = raw

    if patterns:
        masked_mol, matched_label, matched_atoms, use_exempt_only = mask_single_warhead(
            mol, patterns
        )
        if matched_label is not None:
            warhead_masked = True
            warhead_matched = matched_label
            warhead_atoms = matched_atoms
            masked_exempt_atoms: set[int] = set()
            for _lbl, pat in exempt_patterns:
                for m in masked_mol.GetSubstructMatches(pat):
                    masked_exempt_atoms.update(m)
            if use_exempt_only:
                masked_exempt_atoms.update(matched_atoms)
            effective = _evaluate_single_pass(
                masked_mol,
                lilly_cutoff=lilly_cutoff,
                lilly_backend=lilly_backend,
                assay=assay,
                exempt_atoms=masked_exempt_atoms,
                ring_systems_db=ring_systems_db,
                ring_systems_mol=mol,
                include_atom_indices=include_atom_indices,
            )
    if not warhead_masked and exempt_atoms:
        effective = _evaluate_single_pass(
            mol,
            lilly_cutoff=lilly_cutoff,
            lilly_backend=lilly_backend,
            assay=assay,
            exempt_atoms=exempt_atoms,
            ring_systems_db=ring_systems_db,
            ring_systems_mol=mol,
            include_atom_indices=include_atom_indices,
        )

    return {
        "raw": raw,
        "effective": effective,
        "warhead_masked": warhead_masked,
        "warhead_matched": warhead_matched,
        "warhead_reactivity_class": classify_warhead_reactivity(warhead_matched),
        "warhead_atom_indices": warhead_atoms,
        "exempt_pharmacophores_matched": exempt_matched_labels,
        "exempt_atom_indices": sorted(exempt_atoms),
        "assay_risk_flags": effective["assay_risk_flags"],
        "assay_guidance": effective["assay_guidance"],
        "tier_counts": effective["tier_counts"],
        "highest_alert_tier": effective["highest_alert_tier"],
    }
