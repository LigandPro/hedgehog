"""Five-axis composable filtering policy engine with TOML serialization and auto-selection."""

from __future__ import annotations

import hashlib
import heapq
import sys
from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

from rdkit import Chem

from hedgehog.funnelkit.alerts import ALERT_FAMILIES
from hedgehog.funnelkit.modality import detect_modality

VALID_MODALITIES: tuple[str, ...] = (
    "auto",
    "fragment",
    "small-molecule",
    "covalent",
    "macrocycle",
    "protac",
    "peptide",
    "rlt-chelator",
)
VALID_ROUTES: tuple[str, ...] = (
    "oral",
    "cns",
    "iv",
    "topical",
    "inhaled",
    "chemical-probe",
)
VALID_STAGES: tuple[str, ...] = (
    "generative-rl",
    "virtual-screen",
    "hts-hit-triage",
    "hit-to-lead",
    "lead-opt",
)
VALID_ASSAYS: tuple[str, ...] = (
    "unknown",
    "biochemical",
    "alphascreen",
    "fluorescence",
    "luciferase",
    "spr",
    "dsf",
    "nmr",
    "cell",
    "xray",
)
VALID_FAMILY_MODES: tuple[str, ...] = (
    "hard_reject",
    "soft_penalize",
    "flag_counterscreen",
    "off",
)

_SMALL_MOL_ATOMS: tuple[str, ...] = (
    "C",
    "N",
    "O",
    "S",
    "F",
    "Cl",
    "Br",
    "I",
    "P",
    "H",
    "B",
    "Si",
)
_RLT_ATOMS: tuple[str, ...] = _SMALL_MOL_ATOMS + (
    "Lu",
    "Ac",
    "Ga",
    "In",
    "Cu",
    "Zr",
    "Pb",
    "Y",
    "Tc",
    "Re",
    "Gd",
    "La",
    "Bi",
    "Sc",
    "Tb",
    "Sm",
)


def _normalize_modality_name(raw: str) -> str:
    low = raw.strip().lower().replace("_", "-")
    aliases = {
        "small-mol": "small-molecule",
        "small": "small-molecule",
        "rlt": "rlt-chelator",
        "bro5": "macrocycle",
        "organometallic": "rlt-chelator",
        "oligosaccharide": "macrocycle",
        "nucleotide": "macrocycle",
    }
    val = aliases.get(low, low)
    if val not in VALID_MODALITIES:
        raise ValueError(f"Unknown modality {raw!r}. Valid: {VALID_MODALITIES}")
    return val


@dataclass
class FilterPolicy:
    """Composable 5-axis filtering and ranking policy."""

    name: str
    description: str
    modality: str = "small-molecule"
    route: str = "oral"
    stage: str = "hts-hit-triage"
    assay: str = "unknown"
    commercial_only: bool = True
    allow_warheads: tuple[str, ...] = ()
    exempt_smarts: tuple[str, ...] = ()
    allowed_atoms: tuple[str, ...] = _SMALL_MOL_ATOMS
    allow_metals: bool = False
    require_single_fragment: bool = True
    check_metal_charge_conservation: bool = False
    max_undefined_stereo: int = 2
    nibr_max_severity: int = 10
    lilly_demerit_cutoff: int = 160
    molgraph_max_severity: int = 5
    enforce_ring_systems: bool = True
    enforce_bredt: bool = True
    enforce_protecting_groups: bool = True
    preserve_invalid_rows: bool = True
    compute_modern_medchem: bool = True
    compute_stock_triage: bool = True
    compute_cro_flags: bool = True
    descriptor_bounds: dict[str, tuple[float | None, float | None]] = field(
        default_factory=dict
    )
    family_modes: dict[str, str] = field(default_factory=dict)
    family_rationales: dict[str, str] = field(default_factory=dict)
    ranking_weights: dict[str, float] = field(default_factory=dict)
    selection_reason: str = ""

    # Backward-compatible derived properties matching legacy FunnelPreset interface
    @property
    def target_modalities(self) -> tuple[str, ...]:
        mapping = {
            "small-molecule": ("small_molecule",),
            "fragment": ("fragment",),
            "covalent": ("covalent", "small_molecule"),
            "macrocycle": ("macrocycle", "protac"),
            "protac": ("protac", "macrocycle"),
            "peptide": ("peptide", "rlt_chelator"),
            "rlt-chelator": ("rlt_chelator", "peptide", "organometallic"),
        }
        return mapping.get(self.modality, ("small_molecule",))

    @property
    def enforce_pains(self) -> bool:
        return self.family_modes.get("assay_interference") == "hard_reject"

    @property
    def enforce_nibr(self) -> bool:
        return self.family_modes.get("direct_electrophile") == "hard_reject"

    @property
    def enforce_lilly(self) -> bool:
        return self.family_modes.get("direct_electrophile") == "hard_reject"

    @property
    def enforce_molgraph(self) -> bool:
        return self.family_modes.get("chemical_instability") == "hard_reject"

    @property
    def enable_warhead_masking(self) -> bool:
        return self.modality == "covalent" or bool(self.allow_warheads)

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["target_modalities"] = list(self.target_modalities)
        payload["allowed_atoms"] = list(self.allowed_atoms)
        payload["allow_warheads"] = list(self.allow_warheads)
        payload["exempt_smarts"] = list(self.exempt_smarts)
        payload["descriptor_bounds"] = {
            k: [lo, hi] for k, (lo, hi) in self.descriptor_bounds.items()
        }
        payload["enforce_pains"] = self.enforce_pains
        payload["enforce_nibr"] = self.enforce_nibr
        payload["enforce_lilly"] = self.enforce_lilly
        payload["enforce_molgraph"] = self.enforce_molgraph
        payload["enable_warhead_masking"] = self.enable_warhead_masking
        return payload

    def to_toml(self) -> str:
        """Render a transparent, self-documenting policy.toml."""
        warheads_toml = ", ".join(repr(w) for w in self.allow_warheads)
        exempts_toml = ", ".join(repr(e) for e in self.exempt_smarts)
        lines = [
            "# FunnelKit 5-axis declarative filtering policy",
            f"name = {self.name!r}",
            f"description = {self.description!r}",
            f"selection_reason = {self.selection_reason!r}",
            "",
            "[axes]",
            f"modality = {self.modality!r}",
            f"route = {self.route!r}",
            f"stage = {self.stage!r}",
            f"assay = {self.assay!r}",
            f"commercial_only = {str(self.commercial_only).lower()}",
            f"allow_warheads = [{warheads_toml}]",
            f"exempt_smarts = [{exempts_toml}]",
            "",
            "[invariants]",
            f"allow_metals = {str(self.allow_metals).lower()}",
            f"require_single_fragment = {str(self.require_single_fragment).lower()}",
            f"check_metal_charge_conservation = {str(self.check_metal_charge_conservation).lower()}",
            f"enforce_bredt = {str(self.enforce_bredt).lower()}",
            f"enforce_protecting_groups = {str(self.enforce_protecting_groups).lower()}",
            f"enforce_ring_systems = {str(self.enforce_ring_systems).lower()}",
            f"max_undefined_stereo = {int(self.max_undefined_stereo)}",
            f"lilly_demerit_cutoff = {int(self.lilly_demerit_cutoff)}",
            f"nibr_max_severity = {int(self.nibr_max_severity)}",
            f"molgraph_max_severity = {int(self.molgraph_max_severity)}",
            "",
            "[alert_families]",
        ]
        for fam in ALERT_FAMILIES:
            mode = self.family_modes.get(fam, "flag_counterscreen")
            rationale = self.family_rationales.get(fam, "")
            if rationale:
                lines.append(f"# {fam}: {rationale}")
            lines.append(f"{fam} = {mode!r}")
        lines.append("")
        lines.append("[descriptor_bounds]")
        for k, (lo, hi) in self.descriptor_bounds.items():
            lo_s = "null" if lo is None else str(lo)
            hi_s = "null" if hi is None else str(hi)
            lines.append(f"# {k}: [{lo_s}, {hi_s}]")
            if lo is not None:
                lines.append(f"{k}_min = {lo}")
            if hi is not None:
                lines.append(f"{k}_max = {hi}")
        lines.append("")
        lines.append("[ranking_weights]")
        for k, v in self.ranking_weights.items():
            lines.append(f"{k} = {v}")
        return "\n".join(lines) + "\n"


def _envelope_for_modality_and_route(
    modality: str, route: str
) -> dict[str, tuple[float | None, float | None]]:
    """Build Axis-2 hard physical/compartment bounds (leaving MW/QED/PFI/CNS MPO optimization to ranking)."""
    if modality == "fragment":
        bounds: dict[str, tuple[float | None, float | None]] = {
            "mw": (100.0, 300.0),
            "clogp": (-2.0, 3.5),
            "tpsa": (0.0, 120.0),
            "hbd": (0.0, 3.0),
            "hba": (0.0, 6.0),
            "rotb": (0.0, 4.0),
            "n_heavy_atoms": (7.0, 20.0),
        }
    elif modality in {"macrocycle", "protac"}:
        bounds = {
            "mw": (350.0, 1350.0),
            "clogp": (-3.0, 9.0),
            "tpsa": (30.0, 320.0),
            "hbd": (0.0, 8.0),
            "hba": (2.0, 22.0),
            "rotb": (0.0, 25.0),
        }
    elif modality in {"peptide", "rlt-chelator"}:
        bounds = {
            "mw": (250.0, 2500.0),
            "tpsa": (50.0, 900.0),
            "hbd": (0.0, 30.0),
            "hba": (2.0, 40.0),
        }
    else:
        # Generous modern drug-space physical envelope (no brittle MW<=500 or QED>=0.35 cuts).
        bounds = {
            "mw": (120.0, 950.0),
            "clogp": (-2.5, 8.5),
            "tpsa": (0.0, 200.0),
            "hbd": (0.0, 5.0),
            "hba": (0.0, 14.0),
            "rotb": (0.0, 14.0),
            "n_heavy_atoms": (8.0, 70.0),
        }

    if route == "cns" and modality in {"small-molecule", "covalent", "fragment"}:
        # Passive CNS compartment constraints; refined cns_mpo stays in ranking rather than hard cut.
        bounds["hbd"] = (0.0, 3.0)
        bounds["tpsa"] = (10.0, 115.0)
        bounds["mw"] = (bounds["mw"][0], min(bounds["mw"][1] or 550.0, 550.0))
        bounds["rotb"] = (0.0, 10.0)
    elif route in {"iv", "chemical-probe"} and modality in {
        "small-molecule",
        "covalent",
    }:
        bounds["hbd"] = (0.0, 7.0)
        bounds["tpsa"] = (0.0, 240.0)
    return bounds


def _family_modes_for_context(
    modality: str,
    stage: str,
    assay: str,
) -> tuple[dict[str, str], dict[str, str]]:
    """Determine Axis-3 & Axis-4 modes and explicit rationales for all 6 alert families."""
    modes: dict[str, str] = {}
    rationales: dict[str, str] = {}

    # 1. Chemical instability (protecting groups, Bredt, MolGraph, unseen non-macrocycle rings)
    if modality in {"peptide", "rlt-chelator"}:
        modes["chemical_instability"] = "hard_reject"
        rationales["chemical_instability"] = (
            "Reject residual protecting groups, Bredt violations, and invalid metal-complex valence; exempt macrocycle rings."
        )
    else:
        modes["chemical_instability"] = "hard_reject"
        rationales["chemical_instability"] = (
            "Hard-reject chemically unstable motifs, residual protecting groups, Bredt violations, and unseen ChEMBL ring artifacts."
        )

    # 2. Assay interference (PAINS, AlphaScreen, Luciferase, Chelator, Aggregation)
    if modality in {"macrocycle", "protac", "peptide", "rlt-chelator"}:
        modes["assay_interference"] = "flag_counterscreen"
        rationales["assay_interference"] = (
            "bRo5/peptide/chelator modality: flag PAINS/aggregation/chelator hits for orthogonal counterscreens instead of hard-deleting."
        )
    elif stage in {"generative-rl", "virtual-screen"}:
        if assay in {"spr", "dsf", "xray"}:
            modes["assay_interference"] = "flag_counterscreen"
            rationales["assay_interference"] = (
                f"Biophysical assay ({assay}) is immune to optical AlphaScreen/Luciferase artifacts; flag aggregation/PAINS as advisory."
            )
        else:
            modes["assay_interference"] = "hard_reject"
            rationales["assay_interference"] = (
                f"Pre-screening ({stage}, assay={assay}): hard-reject assay-relevant interference motifs to protect docking/cofolding/purchase budget."
            )
    else:
        modes["assay_interference"] = "flag_counterscreen"
        rationales["assay_interference"] = (
            f"Experimental/lead stage ({stage}, assay={assay}): convert PAINS and aggregation risks into counterscreen checklists instead of blindly dropping real hits."
        )

    # 3. Direct electrophilic reactivity (Electrophilic, Lilly, NIBR)
    if modality in {"peptide", "rlt-chelator", "macrocycle", "protac"}:
        modes["direct_electrophile"] = "flag_counterscreen"
        rationales["direct_electrophile"] = (
            "Large/complex modality: small-molecule Lilly/NIBR demerits are advisory flags."
        )
    elif stage == "hts-hit-triage":
        modes["direct_electrophile"] = "flag_counterscreen"
        rationales["direct_electrophile"] = (
            "HTS hit triage: flag electrophiles for GSH/DTT reactivity counterscreens rather than silently discarding covalent hits."
        )
    elif modality == "covalent":
        modes["direct_electrophile"] = "hard_reject"
        rationales["direct_electrophile"] = (
            "Covalent series: mask strictly ONE target warhead and hard-reject any second extraneous electrophile."
        )
    else:
        modes["direct_electrophile"] = "hard_reject"
        rationales["direct_electrophile"] = (
            f"Non-covalent {stage}: hard-reject direct electrophiles (Lilly/NIBR/Electrophilic)."
        )

    # 4. Bioactivation, reactive metabolites & genotoxicity
    if modality in {"peptide", "rlt-chelator"}:
        modes["bioactivation_genotox"] = "flag_counterscreen"
        rationales["bioactivation_genotox"] = (
            "Peptide/RLT modality: bioactivation alerts kept as advisory flags."
        )
    elif stage == "lead-opt":
        modes["bioactivation_genotox"] = "hard_reject"
        rationales["bioactivation_genotox"] = (
            "Lead optimization: block genotoxic / DNA-binder hazards (unless cleared via --exempt-smarts) and flag reactive metabolites for GSH/MMP mitigation."
        )
    elif stage in {"hit-to-lead", "generative-rl", "virtual-screen"}:
        modes["bioactivation_genotox"] = "soft_penalize"
        rationales["bioactivation_genotox"] = (
            f"Stage {stage}: soft-penalize reactive metabolites and genotox flags in ranking and surface MMP bioisostere/GSH-trap guidance."
        )
    else:
        modes["bioactivation_genotox"] = "flag_counterscreen"
        rationales["bioactivation_genotox"] = (
            "HTS hit triage: flag reactive metabolites (furan/thiophene/aniline/nitro) for GSH-trapping instead of deleting hits."
        )

    # 5. Developability risks (CAD phospholipidosis, hERG proxy, PFI, phototoxicity, CNS acid)
    modes["developability_risk"] = (
        "soft_penalize"
        if stage in {"hit-to-lead", "lead-opt"}
        else "flag_counterscreen"
    )
    rationales["developability_risk"] = (
        "Ionization class, CAD/phospholipidosis, hERG proxy, GSK PFI, and phototoxicity guide ranking and optional PredicateKit escalation."
    )

    # 6. Synthesis & CRO feasibility (DSC, 1,2,3-oxadiazole, aryl-TMS, atropisomerism, SFC, stock)
    modes["synthesis_cro"] = "soft_penalize"
    rationales["synthesis_cro"] = (
        "CRO red flags (DSC energetics, SFC chirality, atropisomerism) and BLDpharm/public stock prices feed ranking and RetroKit escalation."
    )

    return modes, rationales


def _ranking_weights_for_context(
    modality: str, route: str, stage: str
) -> dict[str, float]:
    if route == "cns":
        return {
            "cns_mpo": 0.35,
            "pfi_desirability": 0.15,
            "sa_desirability": 0.15,
            "stock_bonus": 0.15,
            "alert_cleanliness": 0.15,
            "modern_motif_bonus": 0.05,
        }
    if modality in {"macrocycle", "protac"}:
        return {
            "imhb_bonus": 0.25,
            "pfi_desirability": 0.15,
            "sa_desirability": 0.20,
            "stock_bonus": 0.15,
            "alert_cleanliness": 0.15,
            "modern_motif_bonus": 0.10,
        }
    if modality in {"peptide", "rlt-chelator"}:
        return {
            "metal_charge_bonus": 0.40,
            "sa_desirability": 0.25,
            "stock_bonus": 0.20,
            "alert_cleanliness": 0.15,
        }
    if stage == "lead-opt":
        return {
            "pfi_desirability": 0.25,
            "qed": 0.20,
            "sa_desirability": 0.15,
            "stock_bonus": 0.15,
            "alert_cleanliness": 0.15,
            "modern_motif_bonus": 0.10,
        }
    return {
        "qed": 0.25,
        "pfi_desirability": 0.15,
        "sa_desirability": 0.15,
        "stock_bonus": 0.20,
        "alert_cleanliness": 0.15,
        "modern_motif_bonus": 0.10,
    }


def build_policy(
    *,
    modality: str = "small-molecule",
    route: str = "oral",
    stage: str = "hts-hit-triage",
    assay: str = "unknown",
    commercial_only: bool = True,
    allow_warheads: list[str] | tuple[str, ...] | None = None,
    exempt_smarts: list[str] | tuple[str, ...] | None = None,
    family_overrides: dict[str, str] | None = None,
    name: str | None = None,
    description: str | None = None,
    selection_reason: str = "",
) -> FilterPolicy:
    """Synthesize a transparent 5-axis FilterPolicy from orthogonal task parameters."""
    mod = _normalize_modality_name(modality)
    if mod == "auto":
        mod = "small-molecule"
    rt = route.strip().lower()
    if rt not in VALID_ROUTES:
        raise ValueError(f"Unknown route {route!r}. Valid: {VALID_ROUTES}")
    st = stage.strip().lower()
    if st not in VALID_STAGES:
        raise ValueError(f"Unknown stage {stage!r}. Valid: {VALID_STAGES}")
    asy = assay.strip().lower()
    if asy not in VALID_ASSAYS:
        raise ValueError(f"Unknown assay {assay!r}. Valid: {VALID_ASSAYS}")

    modes, rationales = _family_modes_for_context(mod, st, asy)
    if family_overrides:
        for fam, mode in family_overrides.items():
            if fam not in ALERT_FAMILIES:
                raise ValueError(
                    f"Unknown alert family {fam!r}. Valid: {ALERT_FAMILIES}"
                )
            if mode not in VALID_FAMILY_MODES:
                raise ValueError(
                    f"Unknown mode {mode!r} for {fam}. Valid: {VALID_FAMILY_MODES}"
                )
            modes[fam] = mode
            rationales[fam] = f"Explicit user/policy override: {mode}."

    bounds = _envelope_for_modality_and_route(mod, rt)
    weights = _ranking_weights_for_context(mod, rt, st)

    warheads = tuple(w.strip() for w in (allow_warheads or ()) if w and w.strip())
    if mod == "covalent" and not warheads:
        warheads = (
            "acrylamide",
            "methacrylamide",
            "propiolamide",
            "chloroacetamide",
            "bromoacetamide",
            "vinyl_sulfone",
            "vinyl_sulfonamide",
            "sulfonyl_fluoride",
            "alpha_ketoamide",
            "beta_lactam",
            "boronic_acid",
            "epoxide",
            "nitrile_peptidomimetic",
            "cyanamide",
            "nitrile",
        )
    exempts = tuple(e.strip() for e in (exempt_smarts or ()) if e and e.strip())
    if mod == "protac" and "phthalimide" not in [e.lower() for e in exempts]:
        exempts = exempts + ("phthalimide",)

    is_rlt = mod in {"rlt-chelator", "peptide"}
    allow_metals = mod == "rlt-chelator"
    max_undef = (
        4
        if mod in {"macrocycle", "protac", "peptide", "rlt-chelator"}
        else (1 if st == "lead-opt" else 2)
    )
    lilly_cut = 100 if st == "lead-opt" else (160 if mod != "fragment" else 120)

    pol_name = name or f"{mod}/{rt}/{st}"
    pol_desc = description or (
        f"5-axis policy (modality={mod}, route={rt}, stage={st}, assay={asy}, commercial_only={commercial_only})."
    )
    return FilterPolicy(
        name=pol_name,
        description=pol_desc,
        modality=mod,
        route=rt,
        stage=st,
        assay=asy,
        commercial_only=commercial_only,
        allow_warheads=warheads,
        exempt_smarts=exempts,
        allowed_atoms=_RLT_ATOMS if allow_metals else _SMALL_MOL_ATOMS,
        allow_metals=allow_metals,
        require_single_fragment=not is_rlt,
        check_metal_charge_conservation=allow_metals,
        max_undefined_stereo=max_undef,
        nibr_max_severity=10,
        lilly_demerit_cutoff=lilly_cut,
        molgraph_max_severity=5,
        enforce_ring_systems=mod not in {"peptide", "rlt-chelator"},
        enforce_bredt=True,
        enforce_protecting_groups=True,
        preserve_invalid_rows=True,
        compute_modern_medchem=mod not in {"peptide", "rlt-chelator"},
        compute_stock_triage=True,
        compute_cro_flags=True,
        descriptor_bounds=bounds,
        family_modes=modes,
        family_rationales=rationales,
        ranking_weights=weights,
        selection_reason=selection_reason
        or f"Synthesized from 5 axes ({mod}, {rt}, {st}, assay={asy}).",
    )


def infer_batch_modality(
    smiles_list: list[str],
    *,
    max_probe: int = 200,
) -> tuple[str, list[str], str]:
    """Auto-infer dominant chemical modality and warheads from an input batch."""
    mod_counts: Counter[str] = Counter()
    warhead_counts: Counter[str] = Counter()
    probed = 0
    sample = heapq.nsmallest(
        max_probe,
        (s for s in smiles_list if s and s.strip()),
        key=lambda s: hashlib.sha256(s.encode()).digest(),
    )
    for smi in sample:
        if not smi or not smi.strip():
            continue
        mol = Chem.MolFromSmiles(smi.strip())
        if mol is None:
            continue
        res = detect_modality(mol)
        mod_counts[res.primary_modality] += 1
        for w in res.warheads:
            warhead_counts[w] += 1
        probed += 1
        if probed >= max_probe:
            break

    if probed == 0:
        return (
            "small-molecule",
            [],
            "No valid molecules probed; defaulted to small-molecule.",
        )

    def _frac(k: str) -> float:
        return mod_counts[k] / probed

    if _frac("rlt_chelator") + _frac("organometallic") >= 0.30:
        chosen = "rlt-chelator"
    elif _frac("peptide") >= 0.40:
        chosen = "peptide"
    elif _frac("protac") >= 0.30:
        chosen = "protac"
    elif _frac("macrocycle") >= 0.30:
        chosen = "macrocycle"
    elif _frac("covalent") >= 0.40:
        chosen = "covalent"
    elif _frac("fragment") >= 0.60:
        chosen = "fragment"
    else:
        chosen = "small-molecule"

    detected_warheads = (
        [w for w, _ in warhead_counts.most_common(3)] if chosen == "covalent" else []
    )
    top_summary = ", ".join(f"{k}={v}" for k, v in mod_counts.most_common(3))
    reason = f"Auto-selected modality={chosen} from {probed} probed molecules ({top_summary})."
    return chosen, detected_warheads, reason


def load_policy_toml(path: str | Path) -> FilterPolicy:
    """Load a declarative policy.toml into a validated FilterPolicy."""
    p = Path(path).expanduser().resolve()
    data = tomllib.loads(p.read_text(encoding="utf-8"))
    axes = data.get("axes", {})
    inv = data.get("invariants", {})
    fams = data.get("alert_families", {})
    pol = build_policy(
        modality=str(axes.get("modality", "small-molecule")),
        route=str(axes.get("route", "oral")),
        stage=str(axes.get("stage", "hts-hit-triage")),
        assay=str(axes.get("assay", "unknown")),
        commercial_only=bool(axes.get("commercial_only", True)),
        allow_warheads=list(axes.get("allow_warheads", [])),
        exempt_smarts=list(axes.get("exempt_smarts", [])),
        family_overrides=dict(fams) if isinstance(fams, dict) else None,
        name=str(data.get("name", p.stem)),
        description=str(data.get("description", f"Loaded from {p}")),
        selection_reason=f"Loaded from policy file {p}.",
    )
    if isinstance(inv, dict):
        for k in (
            "allow_metals",
            "require_single_fragment",
            "check_metal_charge_conservation",
            "enforce_bredt",
            "enforce_protecting_groups",
            "enforce_ring_systems",
            "max_undefined_stereo",
            "lilly_demerit_cutoff",
            "nibr_max_severity",
            "molgraph_max_severity",
        ):
            if k in inv:
                setattr(pol, k, inv[k])
    raw_bounds = data.get("descriptor_bounds", {})
    if isinstance(raw_bounds, dict) and raw_bounds:
        updated = dict(pol.descriptor_bounds)
        keys = {k[:-4] for k in raw_bounds if k.endswith(("_min", "_max"))}
        for k in keys:
            lo = raw_bounds.get(f"{k}_min", updated.get(k, (None, None))[0])
            hi = raw_bounds.get(f"{k}_max", updated.get(k, (None, None))[1])
            updated[k] = (
                float(lo) if lo is not None else None,
                float(hi) if hi is not None else None,
            )
        pol.descriptor_bounds = updated
    raw_weights = data.get("ranking_weights", {})
    if isinstance(raw_weights, dict) and raw_weights:
        pol.ranking_weights = {str(k): float(v) for k, v in raw_weights.items()}
    return pol
