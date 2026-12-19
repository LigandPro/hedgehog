"""Stage 0 chemical modality detection, warhead catalog, and metal-complex charge guard."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Any

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

WARHEAD_SMARTS: dict[str, str] = {
    "acrylamide": "[CX3;H2,H1]=[CX3;!$([CX3]=O)][CX3](=[OX1])[NX3]",
    "methacrylamide": "[CH2]=C([CH3])[CX3](=[OX1])[NX3]",
    "propiolamide": "[#6]#[#6][CX3](=[OX1])[NX3]",
    "chloroacetamide": "[Cl][CH2][CX3](=[OX1])[NX3]",
    "bromoacetamide": "[Br][CH2][CX3](=[OX1])[NX3]",
    "vinyl_sulfone": "[CX3;H2,H1]=[CX3][SX4](=[OX1])(=[OX1])[#6,#7]",
    "vinyl_sulfonamide": "[CX3;H2,H1]=[CX3][SX4](=[OX1])(=[OX1])[NX3]",
    "sulfonyl_fluoride": "[SX4](=[OX1])(=[OX1])[F]",
    "nitrile_peptidomimetic": "[$([NX3]([CX3]=[OX1])[CX4][CX2]#[NX1]),$([NX3;H1,H2][CX4][CX2]#[NX1])]",
    "nitrile": "[#6][CX2]#[NX1]",
    "cyanamide": "[NX3][CX2]#[NX1]",
    "epoxide": "[OX2r3]1[#6r3][#6r3]1",
    "aldehyde": "[CX3H1](=[OX1])[#6]",
    "alpha_ketoamide": "[#6][CX3](=[OX1])[CX3](=[OX1])[NX3]",
    "boronic_acid": "[BX3]([OX2H1])[OX2H1]",
    "michael_enone": "[CH2,CH1]=[CH1][CX3](=[OX1])[#6]",
    "beta_lactam": "[NX3r4]1[#6r4](=[OX1])[#6r4][#6r4]1",
}

RLT_CHELATOR_SMARTS: dict[str, str] = {
    "cyclen_dota_core": "N1CCNCCNCCNCC1",
    "tacn_nota_core": "N1CCNCCNCC1",
    "dtpa_core": "N(CCN(CC(=O)[O,OH])CC(=O)[O,OH])CCN(CC(=O)[O,OH])CC(=O)[O,OH]",
    "hbed_core": "Oc1ccccc1CNCCNCCc2ccccc2O",
    "dfo_core": "C(=O)N(O)CCCCCNC(=O)CCC(=O)N(O)",
    "macropa_core": "N1CCOCCOCCN(CCOCCOCC1)",
    "dotam_tcmc_core": "N1CCN(CC(=O)N)CCN(CC(=O)N)CCN(CC(=O)N)CC1",
}

PROTAC_E3_SMARTS: dict[str, str] = {
    "crbn_glutarimide": "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",
    "crbn_lenalidomide": "O=C1CCC(N2Cc3ccccc3C2=O)C(=O)N1",
    "vhl_hydroxyproline": "O[C@H]1CN([C@@H](C1)C(=O)N)C(=O)C",
}

_CLASS_SMARTS: dict[str, tuple[str, ...]] = {
    "nucleotide": (
        "[#7,#8]1C(COP)C(O)CC1-[#7]2~[#6]~[#6]~[#6]~[#7]~[#6](=[#8])2",
        "[#7,#8]1C(COP)C(O)CC1-[#7]2~[#6]~[#7]~[#6]3~[#6]2~[#7]~[#6]~[#7]~[#6]3",
    ),
    "oligosaccharide": (
        "[#7,#8]1C([#7,#8])C([#7,#8])C([#7,#8])C([#7,#8])C(C[#7,#8])1",
        "[#7,#8]1[CH]([#7,#8])C([#7,#8])C([#7,#8])C(C[#7,#8])1",
    ),
    "lipid_steroid": (
        "[#6]12~[#6]~[#6]~[#6]~[#6]~[#6]~1~[#6]1~[#6](~[#6]3~[#6]~[#6]~[#6]~[#6]~3~[#6]~[#6]~1)~[#6]~[#6]~2",
        "[O][#6](=[O])~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]",
    ),
}

METAL_EXPECTED_OXIDATION: dict[str, int] = {
    "Lu": 3,
    "Ac": 3,
    "Ga": 3,
    "In": 3,
    "Y": 3,
    "Gd": 3,
    "La": 3,
    "Sc": 3,
    "Tb": 3,
    "Sm": 3,
    "Bi": 3,
    "Cu": 2,
    "Pb": 2,
    "Zn": 2,
    "Mg": 2,
    "Ca": 2,
    "Zr": 4,
}
ALL_METAL_SYMBOLS: frozenset[str] = frozenset(
    set(METAL_EXPECTED_OXIDATION)
    | {
        "Li",
        "Na",
        "K",
        "Ag",
        "Au",
        "Fe",
        "Co",
        "Ni",
        "Pd",
        "Pt",
        "Rh",
        "Ru",
        "Ir",
        "Os",
        "Ti",
        "V",
        "Cr",
        "Mn",
        "Mo",
        "Re",
        "Tc",
        "Al",
        "Hg",
        "Cd",
        "Sr",
        "Ba",
    }
)

_PEPTIDE_UNIT_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[CX4;H1,H2,H0][NX3]")
AUTO_COVALENT_WARHEADS: frozenset[str] = frozenset(WARHEAD_SMARTS) - {"nitrile"}
_CARBOXYLATE_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[O-]")
_CARBOXYLIC_ACID_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")
_AMIDE_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")

_COMPILED_WARHEADS: dict[str, Chem.Mol] = {
    k: m for k, s in WARHEAD_SMARTS.items() if (m := Chem.MolFromSmarts(s)) is not None
}
_COMPILED_CHELATORS: dict[str, Chem.Mol] = {
    k: m
    for k, s in RLT_CHELATOR_SMARTS.items()
    if (m := Chem.MolFromSmarts(s)) is not None
}
_COMPILED_E3: dict[str, Chem.Mol] = {
    k: m
    for k, s in PROTAC_E3_SMARTS.items()
    if (m := Chem.MolFromSmarts(s)) is not None
}
_COMPILED_CLASSES: dict[str, tuple[Chem.Mol, ...]] = {
    k: tuple(m for s in smarts_list if (m := Chem.MolFromSmarts(s)) is not None)
    for k, smarts_list in _CLASS_SMARTS.items()
}


def find_peptide_chain_length(mol: Chem.Mol | None) -> int:
    """Estimate longest connected peptide-unit chain length (LigandsAnnotation logic)."""
    if mol is None or _PEPTIDE_UNIT_SMARTS is None:
        return 0
    matches = mol.GetSubstructMatches(_PEPTIDE_UNIT_SMARTS)
    if len(matches) < 2:
        return len(matches)

    match_sets = [set(m) for m in matches]
    graph: dict[int, set[int]] = defaultdict(set)
    for i in range(len(matches)):
        for j in range(i + 1, len(matches)):
            connected = bool(match_sets[i] & match_sets[j])
            if not connected:
                for atom_idx in matches[i]:
                    atom = mol.GetAtomWithIdx(atom_idx)
                    if any(nb.GetIdx() in match_sets[j] for nb in atom.GetNeighbors()):
                        connected = True
                        break
            if connected:
                graph[i].add(j)
                graph[j].add(i)

    visited: set[int] = set()
    longest = 1
    for start in range(len(matches)):
        if start in visited:
            continue
        stack = [start]
        comp: set[int] = set()
        while stack:
            node = stack.pop()
            if node in comp:
                continue
            comp.add(node)
            stack.extend(graph[node] - comp)
        visited |= comp
        longest = max(longest, len(comp))
    return longest


def check_metal_charge_conservation(
    mol: Chem.Mol | None, chelators: list[str]
) -> tuple[bool, list[str]]:
    """Check formal charge conservation for metallated chelator complexes."""
    if mol is None:
        return False, ["invalid_molecule"]
    metals = [a for a in mol.GetAtoms() if a.GetSymbol() in ALL_METAL_SYMBOLS]
    if not metals:
        return True, []

    issues: list[str] = []
    for atom in metals:
        sym = atom.GetSymbol()
        fc = atom.GetFormalCharge()
        expected = METAL_EXPECTED_OXIDATION.get(sym)
        degree = atom.GetDegree()
        all_dative = degree > 0 and all(
            b.GetBondType() == Chem.BondType.DATIVE for b in atom.GetBonds()
        )
        if expected is not None and (degree == 0 or all_dative) and fc != expected:
            issues.append(
                f"metal_ion_charge_mismatch:{sym}_charge_{fc}_expected_{expected}"
            )
        if expected is not None and fc < 0:
            issues.append(f"negative_metal_charge:{sym}_{fc}")

    if "cyclen_dota_core" in chelators:
        cyclen_pat = _COMPILED_CHELATORS.get("cyclen_dota_core")
        cyclen_n_idxs: set[int] = set()
        if cyclen_pat is not None:
            for match in mol.GetSubstructMatches(cyclen_pat):
                for idx in match:
                    if mol.GetAtomWithIdx(idx).GetAtomicNum() == 7:
                        cyclen_n_idxs.add(idx)
        dmat = Chem.GetDistanceMatrix(mol) if cyclen_n_idxs else None

        def _near_chelator(atom_idx: int) -> bool:
            if dmat is None or not cyclen_n_idxs:
                return True
            return any(dmat[atom_idx, ni] <= 3 for ni in cyclen_n_idxs)

        n_carboxylates = (
            sum(
                1
                for m in mol.GetSubstructMatches(_CARBOXYLATE_SMARTS)
                if _near_chelator(m[0])
            )
            if _CARBOXYLATE_SMARTS
            else 0
        )
        n_acids = (
            sum(
                1
                for m in mol.GetSubstructMatches(_CARBOXYLIC_ACID_SMARTS)
                if _near_chelator(m[0])
            )
            if _CARBOXYLIC_ACID_SMARTS
            else 0
        )
        n_amides = (
            sum(
                1
                for m in mol.GetSubstructMatches(_AMIDE_SMARTS)
                if _near_chelator(m[0])
            )
            if _AMIDE_SMARTS
            else 0
        )
        trivalent_metals = [
            a for a in metals if METAL_EXPECTED_OXIDATION.get(a.GetSymbol()) == 3
        ]
        if trivalent_metals:
            metal_fc = sum(a.GetFormalCharge() for a in trivalent_metals)
            chelator_core_charge = metal_fc - n_carboxylates
            if n_carboxylates == 3 and n_amides >= 1 and n_acids == 0:
                if metal_fc == 0 and chelator_core_charge <= -3:
                    issues.append("dota_m3_unbalanced_metal_charge:expected_core_net_0")
                elif metal_fc == 3 and chelator_core_charge == -1:
                    issues.append(
                        "dota_monoamide_m3_charge_error:expected_core_net_0_not_-1"
                    )
            elif n_carboxylates >= 4 and metal_fc == 3 and chelator_core_charge < -1:
                issues.append(f"dota_m3_excess_negative_charge:{chelator_core_charge}")

    return len(issues) == 0, issues


@dataclass
class ModalityResult:
    primary_modality: str
    flags: list[str]
    warheads: list[str]
    chelators: list[str]
    metals: list[str]
    peptide_chain_length: int
    max_ring_size: int
    formal_charge: int
    metal_charge_ok: bool
    metal_charge_issues: list[str]
    recommended_preset: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "primary_modality": self.primary_modality,
            "flags": self.flags,
            "warheads": self.warheads,
            "chelators": self.chelators,
            "metals": self.metals,
            "peptide_chain_length": self.peptide_chain_length,
            "max_ring_size": self.max_ring_size,
            "formal_charge": self.formal_charge,
            "metal_charge_ok": self.metal_charge_ok,
            "metal_charge_issues": self.metal_charge_issues,
            "recommended_preset": self.recommended_preset,
        }


def detect_modality(mol: Chem.Mol | None) -> ModalityResult:
    """Classify molecular modality, warheads, chelators, and metal charge state."""
    if mol is None:
        return ModalityResult(
            primary_modality="invalid",
            flags=["invalid_molecule"],
            warheads=[],
            chelators=[],
            metals=[],
            peptide_chain_length=0,
            max_ring_size=0,
            formal_charge=0,
            metal_charge_ok=False,
            metal_charge_issues=["invalid_molecule"],
            recommended_preset="hit-triage",
        )

    mw = Descriptors.MolWt(mol)
    hac = mol.GetNumHeavyAtoms()
    rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
    clogp = Crippen.MolLogP(mol)
    formal_charge = int(Chem.GetFormalCharge(mol))
    ring_sizes = [len(r) for r in mol.GetRingInfo().AtomRings()]
    max_ring_size = max(ring_sizes) if ring_sizes else 0
    peptide_len = find_peptide_chain_length(mol)

    metals = sorted(
        {a.GetSymbol() for a in mol.GetAtoms() if a.GetSymbol() in ALL_METAL_SYMBOLS}
    )
    chelators = [
        name for name, pat in _COMPILED_CHELATORS.items() if mol.HasSubstructMatch(pat)
    ]
    warheads = [
        name for name, pat in _COMPILED_WARHEADS.items() if mol.HasSubstructMatch(pat)
    ]
    e3_hits = [name for name, pat in _COMPILED_E3.items() if mol.HasSubstructMatch(pat)]

    flags: list[str] = []
    if chelators:
        flags.append("rlt_chelator")
    if metals:
        flags.append("contains_metal")
    if peptide_len >= 3:
        flags.append("peptide")
    if max_ring_size >= 12:
        flags.append("macrocycle")
    elif max_ring_size >= 8:
        flags.append("medium_macrocycle")
    if e3_hits and mw >= 600:
        flags.append("protac")
    auto_warheads = [w for w in warheads if w in AUTO_COVALENT_WARHEADS]
    if auto_warheads:
        flags.append("covalent_warhead")
    for cls_name, patterns in _COMPILED_CLASSES.items():
        if any(mol.HasSubstructMatch(p) for p in patterns):
            flags.append(cls_name)
    is_ro3_fragment = mw <= 300.0 and hac <= 20 and rotb <= 4 and clogp <= 3.5
    if is_ro3_fragment and not flags:
        flags.append("fragment")

    metal_charge_ok, metal_charge_issues = check_metal_charge_conservation(
        mol, chelators
    )

    if chelators or (metals and peptide_len >= 2):
        primary, rec_preset = "rlt_chelator", "peptide-rlt"
    elif peptide_len >= 3:
        primary, rec_preset = "peptide", "peptide-rlt"
    elif "protac" in flags:
        primary, rec_preset = "protac", "macrocycle-bro5"
    elif max_ring_size >= 12:
        primary, rec_preset = "macrocycle", "macrocycle-bro5"
    elif mw > 700.0 or hac > 52:
        flags.append("bro5")
        primary, rec_preset = "macrocycle", "macrocycle-bro5"
    elif metals:
        primary, rec_preset = "organometallic", "peptide-rlt"
    elif "oligosaccharide" in flags:
        primary, rec_preset = "oligosaccharide", "macrocycle-bro5"
    elif "nucleotide" in flags:
        primary, rec_preset = "nucleotide", "macrocycle-bro5"
    elif auto_warheads:
        primary, rec_preset = "covalent", "covalent"
    elif is_ro3_fragment:
        primary, rec_preset = "fragment", "fragment-ro3"
    else:
        primary, rec_preset = "small_molecule", "hit-triage"

    return ModalityResult(
        primary_modality=primary,
        flags=flags,
        warheads=warheads,
        chelators=chelators,
        metals=metals,
        peptide_chain_length=peptide_len,
        max_ring_size=max_ring_size,
        formal_charge=formal_charge,
        metal_charge_ok=metal_charge_ok,
        metal_charge_issues=metal_charge_issues,
        recommended_preset=rec_preset,
    )
