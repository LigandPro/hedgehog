"""Physicochemical descriptors, ionization/pKa, CNS MPO, GSK PFI, CAD/hERG, aggregation, phototoxicity, IMHB, and LE/LLE."""

from __future__ import annotations

import math
from typing import Any

from rdkit import Chem
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Contrib.SA_Score import sascorer

_BASIC_RULES: tuple[tuple[str, float, Chem.Mol | None], ...] = (
    (
        "guanidine",
        12.5,
        Chem.MolFromSmarts("[NX3;!$(NC=O)][CX3](=[NX2,NX3+])[NX3;!$(NC=O)]"),
    ),
    ("amidine", 11.4, Chem.MolFromSmarts("[#6][CX3](=[NX2])[NX3;!$(NC=O)]")),
    (
        "morpholine_beta_o_amine",
        7.6,
        Chem.MolFromSmarts(
            "[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=C);!$(N#C)][CX4][CX4][OX2,FX1]"
        ),
    ),
    (
        "benzylic_amine",
        8.8,
        Chem.MolFromSmarts(
            "[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=C);!$(NCC[OX2,FX1])][CH2,CH1][a]"
        ),
    ),
    (
        "aliphatic_amine",
        9.6,
        Chem.MolFromSmarts(
            "[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=C);!$(N#C);!$(NCC[OX2,FX1])]"
        ),
    ),
    ("imidazole", 6.9, Chem.MolFromSmarts("c1cnc[nH]1")),
    ("pyridine", 5.2, Chem.MolFromSmarts("[nX2;r6]")),
    ("aniline", 4.6, Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O)][a]")),
)

_ACIDIC_RULES: tuple[tuple[str, float, Chem.Mol | None], ...] = (
    (
        "sulfonic_phosphonic_acid",
        1.5,
        Chem.MolFromSmarts(
            "[$([SX4](=[OX1])(=[OX1])[OX2H1,OX1-]),$([PX4](=[OX1])([OX2H1,OX1-])[OX2H1,OX1-])]"
        ),
    ),
    ("carboxylic_acid", 4.2, Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,OX1-]")),
    (
        "acylsulfonamide",
        4.5,
        Chem.MolFromSmarts("[CX3](=[OX1])[NX3H1,NX2-][SX4](=[OX1])(=[OX1])"),
    ),
    ("tetrazole", 4.9, Chem.MolFromSmarts("c1nnn[nH]1")),
    ("phenol", 9.8, Chem.MolFromSmarts("[OX2H1][a]")),
)

_CARBOXYLIC_ACID_PAT = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,OX1-]")
_AGGREGATOR_SMARTS: tuple[tuple[str, Chem.Mol | None], ...] = (
    ("rhodanine_scaffold", Chem.MolFromSmarts("O=C1NC(=S)SC1")),
    ("curcuminoid_bis_enone", Chem.MolFromSmarts("O=C(C=Cc1ccccc1)CC(=O)C=Cc2ccccc2")),
    ("polyhydroxy_flavone", Chem.MolFromSmarts("O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12")),
    ("azo_dye", Chem.MolFromSmarts("[a][NX2]=[NX2][a]")),
    (
        "quinone_scaffold",
        Chem.MolFromSmarts("[#6]1(=[OX1])[#6]=,:[#6][#6](=[OX1])[#6]=,:[#6]1"),
    ),
    (
        "detergent_long_chain",
        Chem.MolFromSmarts("[CH3][CH2][CH2][CH2][CH2][CH2][CH2][CH2][CH2][CH2]"),
    ),
)
_HBD_ATOM_PAT = Chem.MolFromSmarts("[#7,#8,#16;!H0]")
_HBA_ATOM_PAT = Chem.MolFromSmarts(
    "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=!@[O,N,P,S])]),$([nH0,o,s;+0])]"
)


def classify_ionization(
    mol: Chem.Mol | None, clogp: float | None = None
) -> dict[str, Any]:
    """Estimate micro-pKa, ionization class at pH 7.4, and Henderson-Hasselbalch logD7.4."""
    if mol is None:
        return {
            "ionization_class": None,
            "est_basic_pka": None,
            "est_acidic_pka": None,
            "has_carboxylic_acid": False,
            "n_strong_basic_centers": 0,
            "n_acidic_centers": 0,
            "est_logd74": None,
        }

    atom_basic_pka: dict[int, float] = {}
    for _name, pka, pat in _BASIC_RULES:
        if pat is None:
            continue
        matches = mol.GetSubstructMatches(pat)
        if not matches:
            continue
        for m in matches:
            atom_idx = m[0]
            if atom_idx not in atom_basic_pka:
                atom_basic_pka[atom_idx] = pka
    basic_pkas = list(atom_basic_pka.values())
    n_strong_base_atoms = {idx for idx, pka in atom_basic_pka.items() if pka >= 8.0}

    acidic_pkas: list[float] = []
    n_acid_atoms: set[int] = set()
    for _name, pka, pat in _ACIDIC_RULES:
        if pat is None:
            continue
        matches = mol.GetSubstructMatches(pat)
        if not matches:
            continue
        acidic_pkas.append(pka)
        if pka <= 6.0:
            for m in matches:
                n_acid_atoms.add(m[0])

    est_basic_pka = max(basic_pkas) if basic_pkas else None
    est_acidic_pka = min(acidic_pkas) if acidic_pkas else None
    has_cooh = bool(
        _CARBOXYLIC_ACID_PAT is not None and mol.HasSubstructMatch(_CARBOXYLIC_ACID_PAT)
    )

    has_strong_acid = est_acidic_pka is not None and est_acidic_pka <= 6.0
    has_sig_base = est_basic_pka is not None and est_basic_pka >= 7.0
    has_strong_base = est_basic_pka is not None and est_basic_pka >= 8.5

    if has_strong_acid and has_sig_base:
        ion_class = "zwitterion"
    elif len(n_strong_base_atoms) >= 2:
        ion_class = "polycation"
    elif len(n_acid_atoms) >= 2:
        ion_class = "polyacid"
    elif has_strong_base:
        ion_class = "strong_base"
    elif has_sig_base:
        ion_class = "weak_base"
    elif has_strong_acid:
        ion_class = "acid"
    else:
        ion_class = "neutral"

    est_logd74: float | None = None
    if clogp is not None:
        shift = 0.0
        if est_basic_pka is not None and est_basic_pka > 6.4:
            shift += math.log10(1.0 + 10.0 ** (est_basic_pka - 7.4))
        if est_acidic_pka is not None and est_acidic_pka < 8.4:
            shift += math.log10(1.0 + 10.0 ** (7.4 - est_acidic_pka))
        shift = min(shift, 3.5)
        est_logd74 = round(clogp - shift, 3)

    return {
        "ionization_class": ion_class,
        "est_basic_pka": round(est_basic_pka, 2) if est_basic_pka is not None else None,
        "est_acidic_pka": round(est_acidic_pka, 2)
        if est_acidic_pka is not None
        else None,
        "has_carboxylic_acid": has_cooh,
        "n_strong_basic_centers": len(n_strong_base_atoms),
        "n_acidic_centers": len(n_acid_atoms),
        "est_logd74": est_logd74,
    }


def _piecewise_desirability(value: float, low_opt: float, high_bad: float) -> float:
    if value <= low_opt:
        return 1.0
    if value >= high_bad:
        return 0.0
    return (high_bad - value) / (high_bad - low_opt)


def compute_cns_mpo(
    *,
    mw: float,
    clogp: float,
    tpsa: float,
    hbd: int,
    logd74: float | None = None,
    est_basic_pka: float | None = None,
    est_acidic_pka: float | None = None,
    has_aliphatic_amine: bool = False,
    has_carboxylic_acid: bool = False,
) -> float:
    """Compute Wager CNS MPO (0-6 scale) using refined micro-pKa, logD7.4, and acidic BBB penalty."""
    d_logp = _piecewise_desirability(clogp, 3.0, 5.0)
    eff_logd = logd74 if logd74 is not None else clogp
    d_logd = _piecewise_desirability(eff_logd, 2.0, 4.0)
    d_mw = _piecewise_desirability(mw, 360.0, 500.0)
    if tpsa < 20.0 or tpsa > 120.0:
        d_tpsa = 0.0
    elif 40.0 <= tpsa <= 90.0:
        d_tpsa = 1.0
    elif tpsa < 40.0:
        d_tpsa = (tpsa - 20.0) / 20.0
    else:
        d_tpsa = (120.0 - tpsa) / 30.0
    d_hbd = (
        1.0 if hbd <= 0 else (0.0 if hbd >= 4 else max(0.0, 1.0 - (hbd - 0.5) / 3.0))
    )
    if est_basic_pka is not None:
        pka_val = est_basic_pka
    else:
        pka_val = 9.0 if has_aliphatic_amine else 7.0
    d_pka = _piecewise_desirability(pka_val, 8.0, 10.0)
    score = d_logp + d_logd + d_mw + d_tpsa + d_hbd + d_pka
    if has_carboxylic_acid or (est_acidic_pka is not None and est_acidic_pka <= 5.5):
        score = max(0.0, score - 2.0)
    return round(score, 3)


def estimate_imhb_count(mol: Chem.Mol | None) -> int:
    """Estimate topological 5- or 6-membered intramolecular H-bond (IMHB) donor-acceptor pairs."""
    if mol is None or _HBD_ATOM_PAT is None or _HBA_ATOM_PAT is None:
        return 0
    donors = {m[0] for m in mol.GetSubstructMatches(_HBD_ATOM_PAT)}
    acceptors = {m[0] for m in mol.GetSubstructMatches(_HBA_ATOM_PAT)}
    if not donors or not acceptors:
        return 0
    dist_mat = Chem.GetDistanceMatrix(mol)
    pairs: set[tuple[int, int]] = set()
    for d_idx in donors:
        for a_idx in acceptors:
            if d_idx == a_idx:
                continue
            dist = int(dist_mat[d_idx][a_idx])
            if dist not in (3, 4):
                continue
            path = Chem.GetShortestPath(mol, d_idx, a_idx)
            if not path or len(path) - 1 != dist:
                continue
            has_triple = any(
                mol.GetBondBetweenAtoms(path[i], path[i + 1]).GetBondType()
                == Chem.BondType.TRIPLE
                for i in range(len(path) - 1)
            )
            if has_triple:
                continue
            pairs.add((min(d_idx, a_idx), max(d_idx, a_idx)))
    return len(pairs)


def _max_fused_aromatic_ring_cluster(mol: Chem.Mol) -> int:
    """Return the largest number of mutually fused aromatic rings."""
    ring_info = mol.GetRingInfo()
    arom_rings: list[set[int]] = []
    for r in ring_info.AtomRings():
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r):
            arom_rings.append(set(r))
    if not arom_rings:
        return 0
    visited: set[int] = set()
    best = 1
    for i in range(len(arom_rings)):
        if i in visited:
            continue
        stack = [i]
        comp: set[int] = set()
        while stack:
            cur = stack.pop()
            if cur in comp:
                continue
            comp.add(cur)
            for j in range(len(arom_rings)):
                if j not in comp and len(arom_rings[cur] & arom_rings[j]) >= 2:
                    stack.append(j)
        visited |= comp
        best = max(best, len(comp))
    return best


def evaluate_developability_risks(
    mol: Chem.Mol | None,
    *,
    clogp: float,
    eff_logd74: float,
    tpsa: float,
    fsp3: float,
    n_arom_rings: int,
    mw: float,
    ion_info: dict[str, Any],
) -> dict[str, Any]:
    """Compute GSK PFI, CAD/phospholipidosis, basic hERG proxy, Shoichet aggregation, phototoxicity, and bRo5 IMHB."""
    pfi = round(eff_logd74 + n_arom_rings, 3)
    pfi_tier = "low" if pfi <= 5.0 else ("moderate" if pfi <= 7.0 else "high")

    ion_class = ion_info.get("ionization_class")
    basic_pka = ion_info.get("est_basic_pka")
    has_acid = (
        ion_info.get("est_acidic_pka") is not None and ion_info["est_acidic_pka"] <= 6.0
    )

    cad_risk = False
    cad_tier = "low"
    if not has_acid and basic_pka is not None:
        if (ion_class == "polycation" and clogp >= 2.5) or (
            basic_pka >= 8.5 and clogp >= 4.0
        ):
            cad_risk = True
            cad_tier = "high"
        elif basic_pka >= 8.0 and clogp >= 3.0:
            cad_risk = True
            cad_tier = "moderate"

    herg_tier = "low"
    if (
        not has_acid
        and basic_pka is not None
        and basic_pka >= 7.8
        and clogp >= 4.0
        and n_arom_rings >= 2
        and tpsa < 75.0
    ):
        herg_tier = "high"
    elif (
        not has_acid and basic_pka is not None and basic_pka >= 7.5 and clogp >= 3.5
    ) or (clogp >= 5.0 and n_arom_rings >= 3):
        herg_tier = "moderate"

    agg_reasons: list[str] = []
    if clogp >= 4.0 and n_arom_rings >= 3 and fsp3 < 0.25:
        agg_reasons.append("lipophilic_planar_aromatic_burden")
    if clogp >= 5.0 and tpsa < 60.0:
        agg_reasons.append("high_clogp_low_tpsa_colloid_risk")
    if mol is not None:
        for label, pat in _AGGREGATOR_SMARTS:
            if pat is not None and mol.HasSubstructMatch(pat):
                agg_reasons.append(f"shoichet_motif:{label}")
    aggregation_risk = len(agg_reasons) > 0

    photo_reasons: list[str] = []
    fused_arom = _max_fused_aromatic_ring_cluster(mol) if mol is not None else 0
    if fused_arom >= 3:
        photo_reasons.append(f"fused_polyaromatic_rings:{fused_arom}")
    if n_arom_rings >= 4 and fsp3 < 0.20:
        photo_reasons.append("extended_aromatic_chromophore")
    phototoxicity_risk = len(photo_reasons) > 0

    imhb_count = estimate_imhb_count(mol)
    if mw > 500.0 and imhb_count >= 2:
        chameleon = "high"
    elif mw > 500.0 and imhb_count >= 1:
        chameleon = "moderate"
    else:
        chameleon = "low"

    return {
        "pfi": pfi,
        "pfi_risk_tier": pfi_tier,
        "cad_phospholipidosis_risk": cad_risk,
        "cad_risk_tier": cad_tier,
        "herg_risk_proxy": herg_tier,
        "aggregation_risk": aggregation_risk,
        "aggregation_risk_reasons": agg_reasons,
        "phototoxicity_risk": phototoxicity_risk,
        "phototoxicity_reasons": photo_reasons,
        "fused_aromatic_rings_max": fused_arom,
        "imhb_count": imhb_count,
        "chameleon_potential": chameleon,
    }


def compute_physichem_and_medchem_scores(
    mol: Chem.Mol | None,
    *,
    p_activity: float | None = None,
    logd74: float | None = None,
) -> dict[str, Any]:
    """Compute physicochemical descriptors, ionization/pKa, CNS MPO, GSK PFI, CAD/hERG, aggregation, phototoxicity, IMHB, and LE/LLE."""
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

    ion = classify_ionization(mol, clogp=clogp)
    eff_logd74 = (
        logd74
        if logd74 is not None
        else (ion["est_logd74"] if ion["est_logd74"] is not None else clogp)
    )
    cns_mpo = compute_cns_mpo(
        mw=mw,
        clogp=clogp,
        tpsa=tpsa,
        hbd=hbd,
        logd74=eff_logd74,
        est_basic_pka=ion["est_basic_pka"],
        est_acidic_pka=ion["est_acidic_pka"],
        has_carboxylic_acid=ion["has_carboxylic_acid"],
    )
    dev = evaluate_developability_risks(
        mol,
        clogp=clogp,
        eff_logd74=eff_logd74,
        tpsa=tpsa,
        fsp3=fsp3,
        n_arom_rings=n_arom_rings,
        mw=mw,
        ion_info=ion,
    )
    pfizer_pass = not (clogp > 3.0 and tpsa < 75.0)
    gsk_pass = (mw <= 400.0) and (clogp <= 4.0)
    abbvie_mps = round(abs(clogp - 3.0) + n_arom_rings + rotb, 3)

    le_val: float | None = None
    lle_val: float | None = None
    if p_activity is not None and not math.isnan(p_activity):
        if hac > 0:
            le_val = round(1.37 * p_activity / hac, 3)
        lle_val = round(p_activity - eff_logd74, 3)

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
        "ionization_class": ion["ionization_class"],
        "est_basic_pka": ion["est_basic_pka"],
        "est_acidic_pka": ion["est_acidic_pka"],
        "has_carboxylic_acid": ion["has_carboxylic_acid"],
        "est_logd74": ion["est_logd74"],
        "cns_mpo": cns_mpo,
        **dev,
        "pfizer_3_75_pass": pfizer_pass,
        "gsk_4_400_pass": gsk_pass,
        "abbvie_mps": abbvie_mps,
        "le": le_val,
        "lle": lle_val,
    }
