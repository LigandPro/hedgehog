"""Cross-platform RDKit SMARTS Lilly-compatible demerit scorer."""

from __future__ import annotations

import platform
import shutil
from dataclasses import dataclass
from typing import Any

from rdkit import Chem


@dataclass(frozen=True)
class LillyCompatRule:
    name: str
    smarts: str
    demerit: int
    hard_exclude: bool = False
    category: str = "reactivity"


_LILLY_COMPAT_RULES: tuple[LillyCompatRule, ...] = (
    LillyCompatRule(
        "acyl_halide", "[CX3](=[OX1])[F,Cl,Br,I]", 200, True, "electrophile"
    ),
    LillyCompatRule(
        "sulfonyl_halide", "[SX4](=[OX1])(=[OX1])[F,Cl,Br,I]", 200, True, "electrophile"
    ),
    LillyCompatRule(
        "anhydride", "[CX3](=[OX1])[OX2][CX3](=[OX1])", 200, True, "electrophile"
    ),
    LillyCompatRule(
        "isocyanate_isothiocyanate", "[NX2]=[CX2]=[OX1,SX1]", 200, True, "electrophile"
    ),
    LillyCompatRule(
        "acid_azide", "[CX3](=[OX1])[NX2]=[NX2+]=[NX1-]", 200, True, "energetic"
    ),
    LillyCompatRule(
        "organic_azide",
        "[$([#6][NX2]=[NX2+]=[NX1-]),$([#6][NX2-][NX2+]#[NX1])]",
        160,
        False,
        "energetic",
    ),
    LillyCompatRule("diazo", "[#6]=[NX2+]=[NX1-]", 200, True, "energetic"),
    LillyCompatRule("peroxide", "[OX2][OX2]", 200, True, "unstable"),
    LillyCompatRule("nitroso", "[#6,N][NX2]=[OX1]", 160, False, "mutagenic"),
    LillyCompatRule("epoxide", "[OX2r3]1[#6r3][#6r3]1", 160, False, "electrophile"),
    LillyCompatRule("aziridine", "[NX3r3]1[#6r3][#6r3]1", 160, False, "electrophile"),
    LillyCompatRule(
        "beta_lactone", "[OX2r4]1[#6r4](=O)[#6r4][#6r4]1", 140, False, "electrophile"
    ),
    LillyCompatRule(
        "alkyl_halide_primary", "[CX4;H2,H3][Cl,Br,I]", 120, False, "electrophile"
    ),
    LillyCompatRule(
        "alpha_halo_carbonyl", "[CX3](=[OX1])[CX4][Cl,Br,I]", 180, True, "electrophile"
    ),
    LillyCompatRule("aldehyde", "[CX3H1](=O)[#6]", 100, False, "electrophile"),
    LillyCompatRule(
        "michael_acceptor_enone",
        "[#6;!$([#6;r6](-[#7;r6])=[#6;r6])]=[#6][CX3](=[OX1])[#6,#7,#8]",
        100,
        False,
        "electrophile",
    ),
    LillyCompatRule(
        "vinyl_sulfone",
        "[#6]=[#6][SX4](=[OX1])(=[OX1])[#6,#7,#8]",
        120,
        False,
        "electrophile",
    ),
    LillyCompatRule("quinone_para", "O=C1C=CC(=O)C=C1", 160, False, "redox"),
    LillyCompatRule("quinone_ortho", "O=C1C(=O)C=CC=C1", 160, False, "redox"),
    LillyCompatRule("catechol", "c1ccc(O)c(O)c1", 80, False, "redox"),
    LillyCompatRule("hydroquinone", "c1cc(O)ccc1O", 90, False, "redox"),
    LillyCompatRule("rhodanine", "O=C1CSC(=S)N1", 160, False, "pains_core"),
    LillyCompatRule("thiol", "[SX2H1][#6]", 100, False, "thiol_redox"),
    LillyCompatRule("disulfide", "[#6][SX2][SX2][#6]", 90, False, "thiol_redox"),
    LillyCompatRule("thiourea", "[NX3][CX3](=[SX1])[NX3]", 80, False, "reactivity"),
    LillyCompatRule("hydrazine", "[NX3][NX3]", 90, False, "mutagenic"),
    LillyCompatRule("hydrazone", "[#6]=[NX2][NX3]", 70, False, "unstable"),
    LillyCompatRule("imine_acyclic", "[#6;R0]=[NX2;R0][#6,#1]", 70, False, "unstable"),
    LillyCompatRule("oxime", "[#6]=[NX2][OX2H1]", 50, False, "unstable"),
    LillyCompatRule(
        "nitro_aromatic",
        "[c][$([NX3](=O)=O),$([NX3+](=O)[O-])]",
        60,
        False,
        "mutagenic",
    ),
    LillyCompatRule(
        "nitro_aliphatic",
        "[C][$([NX3](=O)=O),$([NX3+](=O)[O-])]",
        100,
        False,
        "mutagenic",
    ),
    LillyCompatRule("aniline_unsubstituted", "[c][NX3H2]", 30, False, "metabolic"),
    LillyCompatRule(
        "poly_nitro",
        "[$([NX3](=O)=O),$([NX3+](=O)[O-])].[$([NX3](=O)=O),$([NX3+](=O)[O-])]",
        100,
        False,
        "energetic",
    ),
    LillyCompatRule(
        "long_aliphatic_chain",
        "[CH2][CH2][CH2][CH2][CH2][CH2][CH2][CH2]",
        80,
        False,
        "aggregation",
    ),
    LillyCompatRule("crown_ether_repeat", "OCCOCCOCCO", 80, False, "chelator"),
    LillyCompatRule(
        "quaternary_ammonium", "[NX4+]([#6])([#6])([#6])[#6]", 60, False, "permeability"
    ),
    LillyCompatRule(
        "phosphorus_ester_reactive",
        "[PX4](=[OX1])([OX2])([OX2])[F,Cl,Br,O]",
        120,
        False,
        "electrophile",
    ),
    LillyCompatRule(
        "triazenyl_or_azide_chain", "[#7]=[#7][#7]", 120, False, "energetic"
    ),
    LillyCompatRule(
        "sulfonate_ester_leaving",
        "[CX4][OX2][SX4](=O)(=O)[C]",
        140,
        False,
        "electrophile",
    ),
    LillyCompatRule(
        "polyhalogenated_carbon",
        "[CX4]([F,Cl,Br,I])([F,Cl,Br,I])([Cl,Br,I])",
        80,
        False,
        "reactivity",
    ),
    LillyCompatRule("boronic_acid", "[BX3]([OX2H1])[OX2H1]", 80, False, "covalent"),
)

_COMPILED_RULES: list[tuple[LillyCompatRule, Chem.Mol]] | None = None


def _get_compiled_rules() -> list[tuple[LillyCompatRule, Chem.Mol]]:
    global _COMPILED_RULES
    if _COMPILED_RULES is None:
        compiled: list[tuple[LillyCompatRule, Chem.Mol]] = []
        for rule in _LILLY_COMPAT_RULES:
            pattern = Chem.MolFromSmarts(rule.smarts)
            if pattern is not None:
                compiled.append((rule, pattern))
        _COMPILED_RULES = compiled
    return _COMPILED_RULES


def native_lilly_supported() -> bool:
    """Return True if native medchem Lilly binaries are importable and runnable."""
    if platform.system() != "Linux" or platform.machine().lower() not in {
        "x86_64",
        "amd64",
    }:
        if shutil.which("iwdemerit") is None:
            return False
    try:
        from medchem.structural.lilly_demerits import LillyDemeritsFilters

        return LillyDemeritsFilters is not None
    except Exception:
        return False


def resolve_lilly_backend(requested: str = "auto") -> str:
    """Resolve effective Lilly backend: native or rdkit_compat."""
    mode = (requested or "auto").strip().lower()
    if mode not in {"auto", "native", "rdkit_compat"}:
        raise ValueError(
            f"Unsupported lilly_backend {requested!r}; expected auto, native, or rdkit_compat"
        )
    if mode == "rdkit_compat":
        return "rdkit_compat"
    if native_lilly_supported():
        return "native"
    if mode == "native":
        raise RuntimeError(
            "Requested lilly_backend=native, but native Lilly binaries are unavailable on this host."
        )
    return "rdkit_compat"


def score_mol_lilly_compat(
    mol: Chem.Mol | None,
    demerit_cutoff: int = 160,
    *,
    exempt_atoms: set[int] | None = None,
) -> dict[str, Any]:
    """Score one RDKit Mol using the cross-platform Lilly-compatible SMARTS ruleset."""
    if mol is None:
        return {
            "pass_filter": False,
            "status": "exclude",
            "demerit_score": None,
            "reasons": ["invalid_molecule"],
            "atom_indices": {},
            "backend": "rdkit_compat",
        }

    total_demerit = 0
    hard_excluded = False
    reasons: list[str] = []
    atom_indices: dict[str, list[list[int]]] = {}

    heavy_atoms = mol.GetNumHeavyAtoms()
    if heavy_atoms < 7:
        total_demerit += 60
        reasons.append("too_few_heavy_atoms(<7)")
    elif heavy_atoms > 60:
        total_demerit += 80
        reasons.append("too_many_heavy_atoms(>60)")

    carbon_count = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6)
    if heavy_atoms > 0 and carbon_count == 0:
        hard_excluded = True
        total_demerit += 200
        reasons.append("no_carbon_atoms")

    for rule, pattern in _get_compiled_rules():
        matches = mol.GetSubstructMatches(pattern)
        if exempt_atoms:
            matches = tuple(m for m in matches if not set(m).issubset(exempt_atoms))
        if not matches:
            continue
        count = len(matches)
        increment = int(rule.demerit * min(3.0, 1.0 + 0.5 * (count - 1)))
        total_demerit += increment
        if rule.hard_exclude:
            hard_excluded = True
        reasons.append(f"{rule.name}(x{count},+{increment})")
        atom_indices[rule.name] = [list(m) for m in matches]

    passed = (not hard_excluded) and (total_demerit < demerit_cutoff)
    status = "ok" if passed else ("exclude" if hard_excluded else "demerit_exceeded")
    return {
        "pass_filter": passed,
        "status": status,
        "demerit_score": total_demerit,
        "reasons": reasons,
        "atom_indices": atom_indices,
        "backend": "rdkit_compat",
    }
