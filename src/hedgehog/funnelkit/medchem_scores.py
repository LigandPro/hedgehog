"""Medicinal chemistry composite scores, ionization/pKa heuristics, and developability flags."""

from __future__ import annotations

import math
import os
import sys
from typing import Any

from rdkit import Chem
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, RDConfig, rdMolDescriptors

_SASCORER_MOD: Any = None


def _calc_sa_score(mol: Chem.Mol) -> float:
    global _SASCORER_MOD
    if _SASCORER_MOD is None:
        sa_dir = os.path.join(RDConfig.RDContribDir, "SA_Score")
        if sa_dir not in sys.path:
            sys.path.insert(0, sa_dir)
        import importlib

        _SASCORER_MOD = importlib.import_module("sascorer")
    return float(_SASCORER_MOD.calculateScore(mol))


# Atom-0 in each SMARTS is the ionizable center.
# Basic nitrogen SMARTS support both neutral NX3 and explicitly protonated NX4+ (excluding permanent quat NX4+;H0).
_BASIC_N_EXCLUDE = (
    "!$([#7][CX3]=[OX1,SX1])!$([#7][SX4](=O)=O)!$([#7][PX4]=O)"
    "!$([#7][a])!$([#7]#[#6])!$([#7][CX2]#[NX1])!$([#7][#7])!$([#7][#8])"
    "!$([#7][CX3]=[CX3][CX3]=[OX1])!$([#7][CX3]=[NX2])!$([#7][CX4](F)F)"
)

_QUAT_AMMONIUM_SMARTS = Chem.MolFromSmarts(
    "[NX4+;H0;!$([N+](=O)[O-]);!$([N+]#[#7]);!$([N+]=[N-])]"
)

_BIGUANIDE_SMARTS = Chem.MolFromSmarts("[#7][CX3](=[NX2])[NX3][CX3](=[NX2])[#7]")
_GUANIDINE_SMARTS = Chem.MolFromSmarts(
    "[CX3](=[NX2;!$([NX2][#8]);!$([NX2][CX2]#[NX1]);!$([NX2][a])])([NX3,NX4+;!$([#7][CX3]=O);!$([#7][SX4]=O);!$([#7][CX2]#[NX1]);!$([#7][a])])[NX3,NX4+;!$([#7][CX3]=O);!$([#7][SX4]=O);!$([#7][CX2]#[NX1]);!$([#7][a])]"
)
_AMIDINE_SMARTS = Chem.MolFromSmarts(
    "[CX3]([#6;!$([#6]=[OX1])])(=[NX2;!$([NX2][#8]);!$([NX2][a]);!$([NX2][CX2]#[NX1])])[NX3,NX4+;!$([#7][CX3]=O);!$([#7][SX4]=O);!$([#7][a]);!$([#7][#7])]"
)
_PIPERAZINE_SMARTS = Chem.MolFromSmarts(
    "[NX3,NX4+;r6]1[CH2][CH2][NX3,NX4+;r6][CH2][CH2]1"
)
_MORPHOLINE_SMARTS = Chem.MolFromSmarts(
    "[NX3,NX4+;r6;!$([#7][CX3]=O);!$([#7][SX4]=O);!$([#7][a])]1[CH2][CH2][OX2][CH2][CH2]1"
)
_BETA_O_ACYCLIC_AMINE_SMARTS = Chem.MolFromSmarts(
    f"[NX3,NX4+;!$([NX4+;H0]);!R;{_BASIC_N_EXCLUDE}][CX4][CX4][OX2]"
)
_BENZYLIC_AMINE_SMARTS = Chem.MolFromSmarts(
    f"[NX3,NX4+;!$([NX4+;H0]);{_BASIC_N_EXCLUDE}][CH2][c]"
)
_ALIPHATIC_AMINE_SMARTS = Chem.MolFromSmarts(
    f"[NX3,NX4+;!$([NX4+;H0]);H2,H1,H0;{_BASIC_N_EXCLUDE}]"
)
_FOUR_AMINOPYRIDINE_SMARTS = Chem.MolFromSmarts(
    "[nX2;r6]1[cH][cH]c([NX3;!$([#7][CX3]=O)])[cH][cH]1"
)
_IMIDAZOLE_SMARTS = Chem.MolFromSmarts("[nX2;r5]1[c;r5][nX3;r5][c;r5][c;r5]1")
_PYRIDINE_SMARTS = Chem.MolFromSmarts("[nX2;r6;!$([nX2]1cccc(N)c1)]")
_ANILINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1;!$([#7][CX3]=O);!$([#7][SX4]=O)][c]")

_ACIDIC_RULES: tuple[tuple[str, Chem.Mol, float], ...] = tuple(
    (name, Chem.MolFromSmarts(smarts), pka)
    for name, smarts, pka in (
        ("sulfonic_acid", "[SX4](=[OX1])(=[OX1])[OX2H1,OX1-]", 1.0),
        ("phosphoric_acid", "[PX4](=[OX1])([OX2H1,OX1-])[OX2]", 1.8),
        ("carboxylic_acid", "[CX3](=[OX1])[OX2H1,OX1-]", 4.2),
        ("tetrazole_1h", "[nH,n-;r5]1[n;r5][n;r5][n;r5][c;r5]1", 4.8),
        ("tetrazole_2h", "[nH,n-;r5]1[n;r5][c;r5][n;r5][n;r5]1", 4.8),
        ("acylsulfonamide", "[CX3](=[OX1])[NX3H1,NX2-][SX4](=[OX1])(=[OX1])", 4.5),
        (
            "oxicam",
            "[OX2H1,OX1-][CX3]=1[CX3](=[CX3][SX4](=[OX1])(=[OX1])[NX3])[c,C]1",
            4.5,
        ),
        (
            "thiazolidinedione",
            "[NX3H1,NX2-;r5]1[CX3](=[OX1])[SX2][CX4][CX3]1=[OX1]",
            5.8,
        ),
        ("heteroaryl_sulfonamide", "[SX4](=[OX1])(=[OX1])[NX3H1,NX2-][c;r5,r6]", 6.0),
        ("hydroxamic_acid", "[CX3](=[OX1])[NX3H1][OX2H1]", 8.8),
        ("phenol", "[OX2H1][c]", 9.8),
    )
)

_AGGREGATION_SMARTS: tuple[tuple[str, Chem.Mol], ...] = tuple(
    (name, Chem.MolFromSmarts(smarts))
    for name, smarts in (
        ("rhodanine_like", "O=C1NC(=S)SC1=C"),
        ("catechol_polyphenol", "c1ccc(O)c(O)c1"),
        ("curcuminoid_keto", "O=C(CC(=O)C=Cc1ccccc1)C=Cc1ccccc1"),
        ("curcuminoid_enol", "O=C(C=C(O)C=Cc1ccccc1)C=Cc1ccccc1"),
        ("azo_dye", "c1ccccc1N=Nc2ccccc2"),
        ("polycyclic_hydrocarbon", "c1ccc2c(c1)ccc3ccccc23"),
        ("long_lipophilic_chain", "[CH2][CH2][CH2][CH2][CH2][CH2][CH2][CH2]"),
    )
)

_PHOTOTOX_SMARTS: tuple[tuple[str, Chem.Mol], ...] = tuple(
    (name, Chem.MolFromSmarts(smarts))
    for name, smarts in (
        ("fluoroquinolone", "O=C([OX2H1,OX1-])c1cn([#6])c2cc([#7,#6,#8,F])c(F)cc2c1=O"),
        ("phenothiazine", "c1ccc2c(c1)[#7]c1ccccc1[#16]2"),
        ("diiodobenzofuran", "c1cc(I)c(O)c(I)c1"),
        ("tetracycline_core", "O=C1C=C(O)C2C(=O)C3=C(O)c4ccccc4CC3CC2C1"),
    )
)


def classify_ionization(
    mol: Chem.Mol | None, clogp: float | None = None
) -> dict[str, Any]:
    """Estimate micro-pKa, ionization class, and pH 7.4 logD with chemically grounded rules."""
    if mol is None:
        return {
            "ionization_class": "unknown",
            "est_basic_pka": None,
            "est_acidic_pka": None,
            "est_logd74": None,
            "n_strong_basic_centers": 0,
            "n_strong_acidic_centers": 0,
            "is_permanent_quat": False,
            "has_carboxylic_acid": False,
        }

    is_quat = bool(
        _QUAT_AMMONIUM_SMARTS and mol.HasSubstructMatch(_QUAT_AMMONIUM_SMARTS)
    )
    basic_groups: list[tuple[frozenset[int], float]] = []
    claimed_basic_atoms: set[int] = set()

    # 0. Biguanides (e.g., metformin: pKa1 ~12.4, pKa2 ~2.8 => monocationic at pH 7.4)
    if _BIGUANIDE_SMARTS is not None:
        for m in mol.GetSubstructMatches(_BIGUANIDE_SMARTS):
            grp = frozenset(m)
            if grp & claimed_basic_atoms:
                continue
            claimed_basic_atoms.update(grp)
            basic_groups.append((grp, 12.4))

    # 1. Guanidines (1 basic center per central carbon, excluding cyanoguanidines/arylamidines)
    if _GUANIDINE_SMARTS is not None:
        seen_c: set[int] = set()
        for m in mol.GetSubstructMatches(_GUANIDINE_SMARTS):
            c_idx = m[0]
            if c_idx in seen_c or c_idx in claimed_basic_atoms:
                continue
            seen_c.add(c_idx)
            grp = frozenset(m)
            claimed_basic_atoms.update(grp)
            basic_groups.append((grp, 12.2))

    # 2. Amidines (1 basic center per central carbon)
    if _AMIDINE_SMARTS is not None:
        seen_c = set()
        for m in mol.GetSubstructMatches(_AMIDINE_SMARTS):
            c_idx = m[0]
            if c_idx in seen_c or c_idx in claimed_basic_atoms:
                continue
            seen_c.add(c_idx)
            grp = frozenset(m)
            claimed_basic_atoms.update(grp)
            basic_groups.append((grp, 11.2))

    # 3. Piperazines: count strictly ONE protonatable center at pH 7.4 (electrostatic delta-pKa ~ 4)
    if _PIPERAZINE_SMARTS is not None:
        seen_pip: set[frozenset[int]] = set()
        for m in mol.GetSubstructMatches(_PIPERAZINE_SMARTS):
            ring_set = frozenset(m)
            if ring_set in seen_pip:
                continue
            seen_pip.add(ring_set)
            n1, n2 = m[0], m[3]
            claimed_basic_atoms.update({n1, n2})
            n_atoms = [mol.GetAtomWithIdx(n1), mol.GetAtomWithIdx(n2)]
            # Check if either piperazine N is deactivated by amide/sulfonamide/aryl
            n_deact = 0
            n_aryl = 0
            for na in n_atoms:
                for nbr in na.GetNeighbors():
                    if nbr.GetIdx() in ring_set:
                        continue
                    if nbr.GetIsAromatic():
                        n_aryl += 1
                    elif nbr.GetAtomicNum() in {6, 16}:
                        if any(
                            b.GetBondType() == Chem.BondType.DOUBLE
                            and b.GetOtherAtom(nbr).GetAtomicNum() == 8
                            for b in nbr.GetBonds()
                        ):
                            n_deact += 1
            if n_deact >= 2:
                continue
            if n_deact == 1:
                pka = 6.8
            elif n_aryl >= 2:
                pka = 7.6
            elif n_aryl == 1:
                pka = 8.4
            else:
                pka = 8.4
            basic_groups.append((frozenset({n1, n2}), pka))

    # 4. Morpholines (inductive beta-O lowers cyclic morpholine pKa to ~7.6)
    if _MORPHOLINE_SMARTS is not None:
        for m in mol.GetSubstructMatches(_MORPHOLINE_SMARTS):
            n_idx = m[0]
            if n_idx in claimed_basic_atoms:
                continue
            claimed_basic_atoms.add(n_idx)
            basic_groups.append((frozenset({n_idx}), 7.6))

    # 5. Acyclic beta-alkoxy/hydroxy alkylamines (amiodarone ~8.5, tamoxifen ~8.7, propranolol ~9.4)
    if _BETA_O_ACYCLIC_AMINE_SMARTS is not None:
        for m in mol.GetSubstructMatches(_BETA_O_ACYCLIC_AMINE_SMARTS):
            n_idx = m[0]
            if n_idx in claimed_basic_atoms:
                continue
            claimed_basic_atoms.add(n_idx)
            basic_groups.append((frozenset({n_idx}), 8.8))

    # 6. Benzylic amines
    if _BENZYLIC_AMINE_SMARTS is not None:
        for m in mol.GetSubstructMatches(_BENZYLIC_AMINE_SMARTS):
            n_idx = m[0]
            if n_idx in claimed_basic_atoms:
                continue
            claimed_basic_atoms.add(n_idx)
            basic_groups.append((frozenset({n_idx}), 8.9))

    # 7. Remaining aliphatic amines
    if _ALIPHATIC_AMINE_SMARTS is not None:
        for m in mol.GetSubstructMatches(_ALIPHATIC_AMINE_SMARTS):
            n_idx = m[0]
            if n_idx in claimed_basic_atoms:
                continue
            claimed_basic_atoms.add(n_idx)
            basic_groups.append((frozenset({n_idx}), 9.6))

    # 8. Weak/moderate basic heterocycles
    for smarts, pka in (
        (_FOUR_AMINOPYRIDINE_SMARTS, 9.0),
        (_IMIDAZOLE_SMARTS, 6.8),
        (_PYRIDINE_SMARTS, 5.2),
        (_ANILINE_SMARTS, 4.6),
    ):
        if smarts is None:
            continue
        for m in mol.GetSubstructMatches(smarts):
            n_idx = m[0]
            if n_idx in claimed_basic_atoms:
                continue
            claimed_basic_atoms.add(n_idx)
            basic_groups.append((frozenset({n_idx}), pka))

    # Acidic centers
    atom_acidic_pka: dict[int, float] = {}
    for _name, patt, pka in _ACIDIC_RULES:
        if patt is None:
            continue
        for m in mol.GetSubstructMatches(patt):
            a_idx = m[0]
            if a_idx not in atom_acidic_pka or pka < atom_acidic_pka[a_idx]:
                atom_acidic_pka[a_idx] = pka

    basic_pkas = [pka for _, pka in basic_groups]
    acidic_pkas = list(atom_acidic_pka.values())
    max_bpka = max(basic_pkas) if basic_pkas else None
    min_apka = min(acidic_pkas) if acidic_pkas else None

    n_strong_basic = sum(1 for v in basic_pkas if v >= 8.0) + (1 if is_quat else 0)
    n_weak_basic = sum(1 for v in basic_pkas if 6.0 <= v < 8.0)
    n_strong_acidic = sum(1 for v in acidic_pkas if v <= 6.2)

    if is_quat and n_strong_acidic == 0:
        ion_class = "quaternary_cation"
    elif n_strong_basic >= 1 and n_strong_acidic >= 1:
        ion_class = "zwitterion"
    elif n_strong_basic >= 2:
        ion_class = "polycation"
    elif n_strong_acidic >= 2:
        ion_class = "polyacid"
    elif n_strong_basic == 1:
        ion_class = "strong_base"
    elif n_strong_acidic == 1:
        ion_class = "acid"
    elif n_weak_basic >= 1:
        ion_class = "weak_base"
    else:
        ion_class = "neutral"

    base_logp = float(Crippen.MolLogP(mol)) if clogp is None else float(clogp)
    acid_shift = 0.0
    base_shift = 0.0
    if min_apka is not None and min_apka < 8.5:
        acid_shift = min(3.2, math.log10(1.0 + 10.0 ** (7.4 - min_apka)))
    if max_bpka is not None and max_bpka > 6.0:
        base_shift = min(3.0, math.log10(1.0 + 10.0 ** (max_bpka - 7.4)))
    if is_quat:
        base_shift = max(base_shift, 3.0)
    if ion_class == "zwitterion":
        # Dipolar zwitterions do not double-stack full acid + base shifts
        logd_shift = min(
            2.5, max(acid_shift, base_shift) + 0.35 * min(acid_shift, base_shift)
        )
    else:
        logd_shift = min(3.5, acid_shift + base_shift)
    est_logd74 = base_logp - logd_shift

    return {
        "ionization_class": ion_class,
        "est_basic_pka": round(max_bpka, 2) if max_bpka is not None else None,
        "est_acidic_pka": round(min_apka, 2) if min_apka is not None else None,
        "est_logd74": round(est_logd74, 3),
        "n_strong_basic_centers": n_strong_basic,
        "n_strong_acidic_centers": n_strong_acidic,
        "is_permanent_quat": is_quat,
        "has_carboxylic_acid": bool(
            mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,OX1-]"))
        ),
    }


def _wager_piecewise(val: float, low_opt: float, high_zero: float) -> float:
    if val <= low_opt:
        return 1.0
    if val >= high_zero:
        return 0.0
    return (high_zero - val) / (high_zero - low_opt)


def compute_cns_mpo(
    mol: Chem.Mol | None = None,
    *,
    mw: float | None = None,
    clogp: float | None = None,
    tpsa: float | None = None,
    hbd: int | None = None,
    logd74: float | None = None,
    est_basic_pka: float | None = None,
    est_acidic_pka: float | None = None,
    has_carboxylic_acid: bool | None = None,
    ionization_info: dict[str, Any] | None = None,
) -> float:
    """Compute Wager CNS MPO (0-6) with ionization-aware BBB penalties for acids and quats."""
    if mol is not None:
        mw = Descriptors.MolWt(mol) if mw is None else float(mw)
        clogp = Crippen.MolLogP(mol) if clogp is None else float(clogp)
        tpsa = rdMolDescriptors.CalcTPSA(mol) if tpsa is None else float(tpsa)
        hbd = Lipinski.NumHDonors(mol) if hbd is None else int(hbd)
        ion = ionization_info or classify_ionization(mol, clogp=clogp)
    else:
        mw = float(mw or 0.0)
        clogp = float(clogp or 0.0)
        tpsa = float(tpsa or 0.0)
        hbd = int(hbd or 0)
        ion = ionization_info or {
            "est_basic_pka": est_basic_pka,
            "est_acidic_pka": est_acidic_pka,
            "est_logd74": logd74 if logd74 is not None else clogp,
            "ionization_class": "acid" if has_carboxylic_acid else "neutral",
            "is_permanent_quat": False,
        }
    eff_logd = (
        float(logd74) if logd74 is not None else float(ion.get("est_logd74") or clogp)
    )
    bpka = est_basic_pka if est_basic_pka is not None else ion.get("est_basic_pka")
    is_quat = bool(ion.get("is_permanent_quat", False))

    t_clogp = _wager_piecewise(clogp, 3.0, 5.0)
    t_logd = _wager_piecewise(eff_logd, 2.0, 4.0)
    t_mw = _wager_piecewise(mw, 360.0, 500.0)
    if tpsa <= 20.0:
        t_tpsa = 0.0
    elif tpsa < 40.0:
        t_tpsa = (tpsa - 20.0) / 20.0
    elif tpsa <= 90.0:
        t_tpsa = 1.0
    elif tpsa < 120.0:
        t_tpsa = (120.0 - tpsa) / 30.0
    else:
        t_tpsa = 0.0
    t_hbd = _wager_piecewise(float(hbd), 0.5, 3.5)
    if is_quat:
        t_pka = 0.0
    elif bpka is None:
        t_pka = 1.0
    else:
        t_pka = _wager_piecewise(float(bpka), 8.0, 10.0)

    score = t_clogp + t_logd + t_mw + t_tpsa + t_hbd + t_pka
    # Permanent quaternary cations and anionic carboxylates have severely impaired passive BBB entry
    if is_quat:
        score = max(0.0, score - 2.5)
    elif ion.get("ionization_class") in {"acid", "polyacid"}:
        score = max(0.0, score - 1.5)
    return float(score)


def compute_pfi(
    mol: Chem.Mol,
    *,
    logd74: float | None = None,
    ionization_info: dict[str, Any] | None = None,
) -> tuple[float, str]:
    """Compute GSK Property Forecast Index (PFI = logD7.4 + #ArRings) and risk tier."""
    clogp = Crippen.MolLogP(mol)
    ion = ionization_info or classify_ionization(mol, clogp=clogp)
    eff_logd = (
        float(logd74) if logd74 is not None else float(ion.get("est_logd74") or clogp)
    )
    ar_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    pfi = eff_logd + float(ar_rings)
    if pfi <= 5.0:
        tier = "low"
    elif pfi <= 7.0:
        tier = "moderate"
    else:
        tier = "high"
    return round(pfi, 3), tier


def assess_cad_and_herg(
    mol: Chem.Mol,
    *,
    clogp: float,
    ionization_info: dict[str, Any],
) -> dict[str, Any]:
    """Flag cationic amphiphilic drug (CAD) phospholipidosis risk and heuristic hERG risk."""
    bpka = ionization_info.get("est_basic_pka")
    ion_class = ionization_info.get("ionization_class")
    is_quat = bool(ionization_info.get("is_permanent_quat", False))
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    ar_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    eff_bpka = 12.0 if is_quat else bpka

    cad_risk = False
    cad_tier = "low"
    if eff_bpka is not None and eff_bpka >= 8.0 and clogp >= 3.0:
        if clogp >= 4.0 and (eff_bpka >= 8.4 or (eff_bpka >= 8.0 and tpsa < 75.0)):
            cad_risk = True
            cad_tier = "high"
        else:
            cad_risk = True
            cad_tier = "moderate"

    herg_tier = "low"
    if eff_bpka is not None and eff_bpka >= 7.5 and clogp >= 3.0 and ar_rings >= 1:
        if (eff_bpka >= 8.4 and clogp >= 4.0 and tpsa < 80.0) or (
            clogp >= 5.0 and eff_bpka >= 8.0
        ):
            herg_tier = "high"
        else:
            herg_tier = "moderate"
    elif clogp >= 4.5 and ar_rings >= 3 and tpsa < 65.0:
        herg_tier = "moderate"

    cns_acid_flag = ion_class in {"acid", "polyacid"}
    return {
        "cad_phospholipidosis_risk": cad_risk,
        "cad_risk_tier": cad_tier,
        "herg_risk_proxy": herg_tier,
        "cns_acid_warning": cns_acid_flag,
    }


def assess_colloidal_aggregation(
    mol: Chem.Mol,
    *,
    clogp: float,
    pfi: float,
    fsp3: float,
) -> tuple[bool, list[str]]:
    """Shoichet-style colloidal aggregation risk flag with actionable reasons."""
    reasons: list[str] = []
    ar_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    for name, patt in _AGGREGATION_SMARTS:
        if patt is not None and mol.HasSubstructMatch(patt):
            reasons.append(f"motif:{name}")
    if clogp >= 4.5 and fsp3 < 0.25 and ar_rings >= 3:
        reasons.append("high_clogp_flat_aromatic")
    if pfi >= 7.5 and fsp3 < 0.30:
        reasons.append("high_pfi_low_fsp3")
    return bool(reasons), reasons


def assess_phototoxicity(mol: Chem.Mol) -> bool:
    """Flag polyaromatic chromophores and known clinical phototoxic scaffolds."""
    for _name, patt in _PHOTOTOX_SMARTS:
        if patt is not None and mol.HasSubstructMatch(patt):
            return True
    ri = mol.GetRingInfo()
    arom_rings = [
        set(r)
        for r in ri.AtomRings()
        if all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in r)
    ]
    if len(arom_rings) < 3:
        return False
    visited: set[int] = set()
    for start in range(len(arom_rings)):
        if start in visited:
            continue
        comp: set[int] = {start}
        stack = [start]
        while stack:
            cur = stack.pop()
            for nxt in range(len(arom_rings)):
                if nxt not in comp and len(arom_rings[cur] & arom_rings[nxt]) >= 2:
                    comp.add(nxt)
                    stack.append(nxt)
        visited |= comp
        if len(comp) >= 3:
            return True
    return False


def estimate_imhb_count(mol: Chem.Mol) -> int:
    """Estimate topologically feasible 5- or 6-membered intramolecular H-bonds (IMHB).

    Excludes geometrically impossible rigid meta/para pairs on the same aromatic ring.
    """
    donors: list[int] = []
    acceptors: list[int] = []
    for atom in mol.GetAtoms():
        anum = atom.GetAtomicNum()
        if anum not in {7, 8}:
            continue
        if atom.GetTotalNumHs() > 0:
            donors.append(atom.GetIdx())
        if anum == 8 or (anum == 7 and atom.GetFormalCharge() <= 0):
            acceptors.append(atom.GetIdx())
    if not donors or not acceptors:
        return 0
    # Precompute aromatic 6-rings to reject impossible rigid meta/para substituent pairs
    arom6_rings = [
        set(r)
        for r in mol.GetRingInfo().AtomRings()
        if len(r) == 6 and all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in r)
    ]
    dmat = Chem.GetDistanceMatrix(mol)
    pairs = 0
    for d in donors:
        d_ring_nbrs = {nbr.GetIdx() for nbr in mol.GetAtomWithIdx(d).GetNeighbors()}
        for a in acceptors:
            if d == a:
                continue
            dist = int(dmat[d, a])
            if dist not in {3, 4}:
                continue
            # Reject rigid meta/para pairs attached to (or inside) the same 6-membered aromatic ring
            a_ring_nbrs = {nbr.GetIdx() for nbr in mol.GetAtomWithIdx(a).GetNeighbors()}
            d_touch = d_ring_nbrs | {d}
            a_touch = a_ring_nbrs | {a}
            rigid_impossible = False
            for r in arom6_rings:
                d_in = d_touch & r
                a_in = a_touch & r
                if d_in and a_in:
                    # Only ortho (ring distance == 1) allows a 5/6-membered IMHB
                    min_ring_d = min(int(dmat[di, ai]) for di in d_in for ai in a_in)
                    if min_ring_d >= 2:
                        rigid_impossible = True
                        break
            if not rigid_impossible:
                pairs += 1
    return pairs


def compute_all_medchem_scores(
    mol: Chem.Mol | None,
    *,
    potency_pic50: float | None = None,
    logd74_override: float | None = None,
) -> dict[str, Any]:
    """Compute comprehensive medicinal chemistry descriptors, ionization, and developability flags."""
    if mol is None:
        return {
            "qed": None,
            "cns_mpo": None,
            "pfi": None,
            "pfi_risk_tier": None,
            "abbvie_mps": None,
            "le": None,
            "lle": None,
            "ionization_class": "unknown",
            "est_basic_pka": None,
            "est_acidic_pka": None,
            "est_logd74": None,
            "cad_phospholipidosis_risk": False,
            "cad_risk_tier": "low",
            "herg_risk_proxy": "low",
            "cns_acid_warning": False,
            "aggregation_risk": False,
            "aggregation_reasons": [],
            "phototoxicity_risk": False,
            "imhb_count": 0,
            "chameleon_potential": False,
        }

    clogp = float(Crippen.MolLogP(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    ar_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    hac = int(mol.GetNumHeavyAtoms())
    ion = classify_ionization(mol, clogp=clogp)
    eff_logd74 = (
        float(logd74_override)
        if logd74_override is not None
        else float(ion["est_logd74"])
    )

    qed_val = float(QED.qed(mol))
    cns_mpo = compute_cns_mpo(mol, logd74=eff_logd74, ionization_info=ion)
    pfi, pfi_tier = compute_pfi(mol, logd74=eff_logd74, ionization_info=ion)
    # DeGoey et al. (2018) AbbVie MPS = |cLogD7.4 - 3| + NAR + NRB
    abbvie_mps = abs(eff_logd74 - 3.0) + float(ar_rings) + float(rotb)
    cad_herg = assess_cad_and_herg(mol, clogp=clogp, ionization_info=ion)
    agg_risk, agg_reasons = assess_colloidal_aggregation(
        mol, clogp=clogp, pfi=pfi, fsp3=fsp3
    )
    phototox = assess_phototoxicity(mol)
    imhb_count = estimate_imhb_count(mol)

    le = None
    lle = None
    if potency_pic50 is not None and not math.isnan(potency_pic50):
        if hac > 0:
            le = round(1.37 * float(potency_pic50) / float(hac), 4)
        lle = round(float(potency_pic50) - eff_logd74, 3)

    return {
        "qed": round(qed_val, 4),
        "cns_mpo": round(cns_mpo, 3),
        "pfi": pfi,
        "pfi_risk_tier": pfi_tier,
        "abbvie_mps": round(abbvie_mps, 3),
        "le": le,
        "lle": lle,
        "ionization_class": ion["ionization_class"],
        "est_basic_pka": ion["est_basic_pka"],
        "est_acidic_pka": ion["est_acidic_pka"],
        "est_logd74": round(eff_logd74, 3),
        "cad_phospholipidosis_risk": cad_herg["cad_phospholipidosis_risk"],
        "cad_risk_tier": cad_herg["cad_risk_tier"],
        "herg_risk_proxy": cad_herg["herg_risk_proxy"],
        "cns_acid_warning": cad_herg["cns_acid_warning"],
        "aggregation_risk": agg_risk,
        "aggregation_reasons": agg_reasons,
        "phototoxicity_risk": phototox,
        "imhb_count": imhb_count,
        "chameleon_potential": imhb_count >= 2,
    }


def compute_physichem_and_medchem_scores(
    mol: Chem.Mol | None,
    *,
    logd74: float | None = None,
    p_activity: float | None = None,
) -> dict[str, Any]:
    """Compute full physicochemical + medicinal chemistry score dictionary for engine/inspect."""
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
            "ionization_class": None,
            "est_basic_pka": None,
            "est_acidic_pka": None,
            "has_carboxylic_acid": False,
            "est_logd74": None,
            "cns_mpo": None,
            "pfi": None,
            "pfi_risk_tier": None,
            "cad_phospholipidosis_risk": False,
            "cad_risk_tier": None,
            "herg_risk_proxy": None,
            "cns_acid_warning": False,
            "aggregation_risk": False,
            "aggregation_risk_reasons": [],
            "phototoxicity_risk": False,
            "phototoxicity_reasons": [],
            "fused_aromatic_rings_max": 0,
            "imhb_count": 0,
            "chameleon_potential": None,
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
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    hac = int(mol.GetNumHeavyAtoms())
    n_rings = int(rdMolDescriptors.CalcNumRings(mol))
    n_arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    try:
        sa_val = round(float(_calc_sa_score(mol)), 3)
    except Exception:
        sa_val = None

    mc = compute_all_medchem_scores(
        mol, potency_pic50=p_activity, logd74_override=logd74
    )
    ion = classify_ionization(mol, clogp=clogp)
    pfizer_pass = not (clogp > 3.0 and tpsa < 75.0)
    gsk_pass = (mw <= 400.0) and (clogp <= 4.0)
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
        "qed": mc["qed"],
        "sa_score": sa_val,
        "ionization_class": mc["ionization_class"],
        "est_basic_pka": mc["est_basic_pka"],
        "est_acidic_pka": mc["est_acidic_pka"],
        "has_carboxylic_acid": ion["has_carboxylic_acid"],
        "est_logd74": mc["est_logd74"],
        "cns_mpo": mc["cns_mpo"],
        "pfi": mc["pfi"],
        "pfi_risk_tier": mc["pfi_risk_tier"],
        "cad_phospholipidosis_risk": mc["cad_phospholipidosis_risk"],
        "cad_risk_tier": mc["cad_risk_tier"],
        "herg_risk_proxy": mc["herg_risk_proxy"],
        "cns_acid_warning": mc["cns_acid_warning"],
        "aggregation_risk": mc["aggregation_risk"],
        "aggregation_risk_reasons": mc["aggregation_reasons"],
        "phototoxicity_risk": mc["phototoxicity_risk"],
        "phototoxicity_reasons": ["phototoxic_scaffold"]
        if mc["phototoxicity_risk"]
        else [],
        "fused_aromatic_rings_max": 3 if mc["phototoxicity_risk"] else 0,
        "imhb_count": mc["imhb_count"],
        "chameleon_potential": "high" if mc["chameleon_potential"] else "low",
        "pfizer_3_75_pass": pfizer_pass,
        "gsk_4_400_pass": gsk_pass,
        "abbvie_mps": mc["abbvie_mps"],
        "le": mc["le"],
        "lle": mc["lle"],
    }
