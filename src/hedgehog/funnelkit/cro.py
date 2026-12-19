"""CRO synthesis refusal red flags and stock-priority complexity annotations."""

from __future__ import annotations

from typing import Any

from rdkit import Chem
from rdkit.Chem import FindMolChiralCenters

from hedgehog.funnelkit.ring_systems import count_true_undefined_stereocenters

_OXADIAZOLE_123 = Chem.MolFromSmarts("o1nnc[c,C]1")
_OXADIAZOLE_123_ALT = Chem.MolFromSmarts("[#8]1:[#7]:[#7]:[#6]:[#6]:1")
_ARYL_TMS = Chem.MolFromSmarts("[c][Si]([CH3])([CH3])[CH3]")
_ENERGETIC_MOTIFS = [
    ("azide", Chem.MolFromSmarts("[NX2]=[NX2+]=[NX1-]")),
    ("diazo", Chem.MolFromSmarts("[#6]=[NX2+]=[NX1-]")),
    ("tetrazole", Chem.MolFromSmarts("c1nnnn1")),
    ("peroxide", Chem.MolFromSmarts("[OX2][OX2]")),
    (
        "poly_nitro",
        Chem.MolFromSmarts(
            "[$([NX3](=O)=O),$([NX3+](=O)[O-])].[$([NX3](=O)=O),$([NX3+](=O)[O-])]"
        ),
    ),
]
_BIARYL_BOND = Chem.MolFromSmarts("[c;R1,R2]-[c;R1,R2]")


def _has_hindered_atropisomer_biaryl(mol: Chem.Mol) -> bool:
    if _BIARYL_BOND is None:
        return False
    for a_idx, b_idx in mol.GetSubstructMatches(_BIARYL_BOND):
        bond = mol.GetBondBetweenAtoms(a_idx, b_idx)
        if bond is None or bond.IsInRing() or bond.GetIsAromatic():
            continue
        ortho_subs = 0
        for pivot_idx, other_idx in ((a_idx, b_idx), (b_idx, a_idx)):
            pivot = mol.GetAtomWithIdx(pivot_idx)
            for nb in pivot.GetNeighbors():
                if nb.GetIdx() == other_idx or not nb.GetIsAromatic():
                    continue
                ext = [
                    x
                    for x in nb.GetNeighbors()
                    if x.GetAtomicNum() > 1 and not x.GetIsAromatic()
                ]
                ring_fused = [
                    x
                    for x in nb.GetNeighbors()
                    if x.GetIdx() != pivot_idx and x.GetIsAromatic()
                ]
                if ext or len(ring_fused) >= 2:
                    ortho_subs += 1
        if ortho_subs >= 3:
            return True
    return False


def evaluate_cro_red_flags(
    mol: Chem.Mol | None,
    *,
    in_stock_exact: bool = False,
    in_stock_core: bool = False,
) -> dict[str, Any]:
    """Compute CRO synthesis/DSC/purification red flags for one molecule."""
    if mol is None:
        return {
            "cro_red_flags": ["invalid_molecule"],
            "cro_red_flag_count": 1,
            "dsc_n_ratio": None,
            "chiral_centers_total": 0,
            "chiral_centers_undefined": 0,
            "stereoisomer_count": 1,
            "stock_mitigates_complexity": False,
        }

    flags: list[str] = []
    atoms = list(mol.GetAtoms())
    n_c = sum(1 for a in atoms if a.GetAtomicNum() == 6)
    n_o = sum(1 for a in atoms if a.GetAtomicNum() == 8)
    n_n = sum(1 for a in atoms if a.GetAtomicNum() == 7)

    dsc_ratio: float | None = None
    if n_n > 0:
        dsc_ratio = round((n_c + n_o) / n_n, 3)
        energetic_hits = [
            name
            for name, pat in _ENERGETIC_MOTIFS
            if pat is not None and mol.HasSubstructMatch(pat)
        ]
        if dsc_ratio < 3.0 and (n_n >= 3 or bool(energetic_hits)):
            flags.append("dsc_energetic_nitrogen_ratio_lt_3")
        for hit in energetic_hits:
            if hit in {"azide", "diazo", "peroxide", "poly_nitro"}:
                flags.append(f"energetic_motif:{hit}")

    if (_OXADIAZOLE_123 is not None and mol.HasSubstructMatch(_OXADIAZOLE_123)) or (
        _OXADIAZOLE_123_ALT is not None and mol.HasSubstructMatch(_OXADIAZOLE_123_ALT)
    ):
        flags.append("unstable_123_oxadiazole")

    if _ARYL_TMS is not None and mol.HasSubstructMatch(_ARYL_TMS):
        flags.append("acid_labile_aryl_tms")

    if _has_hindered_atropisomer_biaryl(mol):
        flags.append("atropisomerism_hindered_biaryl")

    chiral_centers = FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False
    )
    chiral_defined = sum(1 for _, label in chiral_centers if label != "?")
    chiral_total = chiral_defined + count_true_undefined_stereocenters(mol)
    chiral_undef = count_true_undefined_stereocenters(mol)
    stereoisomers = 2 ** min(chiral_total, 10)
    if chiral_total >= 3:
        flags.append("chiral_sfc_high_stereocenter_load")
    if chiral_undef >= 1:
        flags.append("undefined_stereocenter_separation_needed")

    return {
        "cro_red_flags": flags,
        "cro_red_flag_count": len(flags),
        "dsc_n_ratio": dsc_ratio,
        "chiral_centers_total": chiral_total,
        "chiral_centers_undefined": chiral_undef,
        "stereoisomer_count": stereoisomers,
        "stock_mitigates_complexity": bool(in_stock_exact or in_stock_core),
    }
