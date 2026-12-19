"""Physicochemical descriptors and medicinal chemistry composite scores (CNS MPO, Pfizer, GSK, AbbVie, LE/LLE)."""

from __future__ import annotations

import math
from typing import Any

from rdkit import Chem
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Contrib.SA_Score import sascorer

_BASIC_AMINE_SMARTS = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=C)]"
)


def _ramp_down(value: float, good_max: float, bad_min: float) -> float:
    if value <= good_max:
        return 1.0
    if value >= bad_min:
        return 0.0
    return (bad_min - value) / (bad_min - good_max)


def _tpsa_cns_mpo(tpsa: float) -> float:
    if tpsa <= 20.0:
        return 0.0
    if tpsa < 40.0:
        return (tpsa - 20.0) / 20.0
    if tpsa <= 90.0:
        return 1.0
    if tpsa < 120.0:
        return (120.0 - tpsa) / 30.0
    return 0.0


def compute_cns_mpo(
    *,
    mw: float,
    clogp: float,
    tpsa: float,
    hbd: int,
    logd74: float | None = None,
    basic_pka: float | None = None,
    has_aliphatic_amine: bool = False,
) -> float:
    """Compute Wager (2010) 6-parameter CNS MPO score in [0, 6]."""
    eff_logd = logd74 if logd74 is not None else clogp
    if basic_pka is None:
        est_pka = 9.0 if has_aliphatic_amine else 7.0
    else:
        est_pka = basic_pka

    score = (
        _ramp_down(clogp, 3.0, 5.0)
        + _ramp_down(eff_logd, 2.0, 4.0)
        + _ramp_down(mw, 360.0, 500.0)
        + _tpsa_cns_mpo(tpsa)
        + _ramp_down(float(hbd), 0.5, 3.5)
        + _ramp_down(est_pka, 8.0, 10.0)
    )
    return round(score, 3)


def compute_physichem_and_medchem_scores(
    mol: Chem.Mol | None,
    *,
    p_activity: float | None = None,
    logd74: float | None = None,
) -> dict[str, Any]:
    """Compute physicochemical descriptors plus CNS MPO, Pfizer 3/75, GSK 4/400, AbbVie MPS, LE, LLE."""
    if mol is None:
        return {
            "mw": None,
            "exact_mass": None,
            "clogp": None,
            "tpsa": None,
            "hbd": None,
            "hba": None,
            "rotb": None,
            "fsp3": None,
            "n_heavy_atoms": None,
            "n_rings": None,
            "n_arom_rings": None,
            "qed": None,
            "sa_score": None,
            "cns_mpo": None,
            "pfizer_3_75_pass": None,
            "gsk_4_400_pass": None,
            "abbvie_mps": None,
            "le": None,
            "lle": None,
        }

    mw = float(Descriptors.MolWt(mol))
    exact_mass = float(Descriptors.ExactMolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    rotb = int(Lipinski.NumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    hac = int(mol.GetNumHeavyAtoms())
    n_rings = int(rdMolDescriptors.CalcNumRings(mol))
    n_arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    try:
        qed_val = float(QED.qed(mol))
    except Exception:
        qed_val = 0.0
    try:
        sa_val = float(sascorer.calculateScore(mol))
    except Exception:
        sa_val = None

    has_amine = bool(
        _BASIC_AMINE_SMARTS is not None and mol.HasSubstructMatch(_BASIC_AMINE_SMARTS)
    )
    cns_mpo = compute_cns_mpo(
        mw=mw,
        clogp=clogp,
        tpsa=tpsa,
        hbd=hbd,
        logd74=logd74,
        has_aliphatic_amine=has_amine,
    )
    pfizer_pass = not (clogp > 3.0 and tpsa < 75.0)
    gsk_pass = (mw <= 400.0) and (clogp <= 4.0)
    abbvie_mps = round(abs(clogp - 3.0) + n_arom_rings + rotb, 3)

    le_val: float | None = None
    lle_val: float | None = None
    if p_activity is not None and not math.isnan(p_activity):
        if hac > 0:
            le_val = round(1.37 * p_activity / hac, 3)
        lle_val = round(p_activity - (logd74 if logd74 is not None else clogp), 3)

    return {
        "mw": round(mw, 2),
        "exact_mass": round(exact_mass, 4),
        "clogp": round(clogp, 3),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rotb": rotb,
        "fsp3": round(fsp3, 3),
        "n_heavy_atoms": hac,
        "n_rings": n_rings,
        "n_arom_rings": n_arom_rings,
        "qed": round(qed_val, 4),
        "sa_score": round(sa_val, 3) if sa_val is not None else None,
        "cns_mpo": cns_mpo,
        "pfizer_3_75_pass": pfizer_pass,
        "gsk_4_400_pass": gsk_pass,
        "abbvie_mps": abbvie_mps,
        "le": le_val,
        "lle": lle_val,
    }
