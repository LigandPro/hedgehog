"""ChEMBL ring-system frequency lookup (Pat Walters RingSystems) and Bredt's rule check."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

_DEFAULT_RING_DB = (
    Path(__file__).resolve().parent / "data" / "chembl_ring_systems.csv.gz"
)
_RING_DB_PAT = Chem.MolFromSmarts("[#6R,#16R]=[OR0,SR0,CR0,NR0]")
_RING_ATOM_PAT = Chem.MolFromSmarts("[R]")
_UNCHARGER = rdMolStandardize.Uncharger()

_RING_FREQ_CACHE: dict[str, dict[str, int]] = {}


def load_ring_system_frequencies(db_path: str | Path | None = None) -> dict[str, int]:
    """Load canonical ring-system SMILES -> ChEMBL frequency dictionary."""
    target = Path(db_path).expanduser().resolve() if db_path else _DEFAULT_RING_DB
    key = str(target)
    if key in _RING_FREQ_CACHE:
        return _RING_FREQ_CACHE[key]

    freqs: dict[str, int] = {}
    if not target.is_file():
        _RING_FREQ_CACHE[key] = freqs
        return freqs

    opener = gzip.open if target.suffix == ".gz" else open
    with opener(target, "rt", encoding="utf-8", errors="ignore") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            smi = (row.get("smiles") or row.get("SMILES") or "").strip()
            raw_cnt = row.get("count") or row.get("Count") or "0"
            if not smi:
                continue
            try:
                cnt = int(float(raw_cnt))
            except (TypeError, ValueError):
                cnt = 0
            if smi not in freqs or cnt > freqs[smi]:
                freqs[smi] = cnt
    _RING_FREQ_CACHE[key] = freqs
    return freqs


def _cleave_ring_systems(mol: Chem.Mol) -> list[Chem.Mol]:
    """Extract contiguous ring systems preserving exocyclic ring carbonyl/imine double bonds."""
    work = Chem.Mol(mol)
    for bnd in work.GetBonds():
        bnd.SetBoolProp("fk_protected", False)
    if _RING_DB_PAT is not None:
        for bgn, end in work.GetSubstructMatches(_RING_DB_PAT):
            bnd = work.GetBondBetweenAtoms(bgn, end)
            if bnd is not None:
                bnd.SetBoolProp("fk_protected", True)

    cleave_indices = [
        bnd.GetIdx()
        for bnd in work.GetBonds()
        if not bnd.IsInRing()
        and not bnd.GetBoolProp("fk_protected")
        and bnd.GetBondType() == Chem.BondType.SINGLE
    ]
    if cleave_indices:
        try:
            frag_mol = Chem.FragmentOnBonds(work, cleave_indices)
            Chem.SanitizeMol(frag_mol)
        except Exception:
            frag_mol = work
    else:
        frag_mol = work

    systems: list[Chem.Mol] = []
    for frag in Chem.GetMolFrags(frag_mol, asMols=True, sanitizeFrags=False):
        try:
            Chem.FastFindRings(frag)
        except Exception:
            continue
        if _RING_ATOM_PAT is None or not frag.HasSubstructMatch(_RING_ATOM_PAT):
            continue
        rw = Chem.RWMol(frag)
        for atom in rw.GetAtoms():
            if atom.GetAtomicNum() == 0:
                atom.SetAtomicNum(1)
                atom.SetIsotope(0)
        cleaned = rw.GetMol()
        try:
            Chem.SanitizeMol(cleaned)
            cleaned = Chem.RemoveAllHs(cleaned)
            cleaned = _UNCHARGER.uncharge(cleaned)
            Chem.RemoveStereochemistry(cleaned)
            systems.append(cleaned)
        except Exception:
            try:
                cleaned = Chem.RemoveAllHs(cleaned, sanitize=False)
                Chem.RemoveStereochemistry(cleaned)
                systems.append(cleaned)
            except Exception:
                continue
    return systems


def extract_ring_systems(mol: Chem.Mol | None) -> list[str]:
    """Return canonical SMILES for each ring system in mol."""
    if mol is None or mol.GetRingInfo().NumRings() == 0:
        return []
    out: list[str] = []
    for frag in _cleave_ring_systems(mol):
        try:
            smi = Chem.MolToSmiles(frag, isomericSmiles=False, canonical=True)
            if smi:
                out.append(smi)
        except Exception:
            continue
    return out


def has_bredt_violation(mol: Chem.Mol | None) -> tuple[bool, list[int]]:
    """Detect bridgehead double bonds violating Bredt's rule in small bridged rings (<= 7 atoms)."""
    if mol is None:
        return False, []
    ring_info = mol.GetRingInfo()
    atom_rings = [set(r) for r in ring_info.AtomRings()]
    if len(atom_rings) < 2:
        return False, []

    violating_atoms: set[int] = set()
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE or not bond.IsInRing():
            continue
        if bond.GetIsAromatic():
            continue
        for atom in (bond.GetBeginAtom(), bond.GetEndAtom()):
            a_idx = atom.GetIdx()
            containing = [r for r in atom_rings if a_idx in r]
            if len(containing) < 2:
                continue
            for i in range(len(containing)):
                for j in range(i + 1, len(containing)):
                    shared = containing[i] & containing[j]
                    if len(shared) >= 3:
                        union_size = len(containing[i] | containing[j])
                        if union_size <= 8:
                            violating_atoms.add(a_idx)
    return len(violating_atoms) > 0, sorted(violating_atoms)


def evaluate_ring_systems(
    mol: Chem.Mol | None,
    *,
    db_path: str | Path | None = None,
    rare_threshold: int = 5,
) -> dict[str, Any]:
    """Evaluate ChEMBL ring-system frequencies and Bredt's rule violations."""
    if mol is None:
        return {
            "ring_systems": [],
            "ring_system_min_freq": None,
            "ring_system_unseen_count": 0,
            "ring_system_rare_count": 0,
            "unseen_ring_systems": [],
            "rare_ring_systems": [],
            "bredt_violation": False,
            "bredt_atom_indices": [],
        }

    freqs = load_ring_system_frequencies(db_path)
    systems = extract_ring_systems(mol)
    scored: list[dict[str, Any]] = []
    unseen: list[str] = []
    rare: list[str] = []

    for smi in systems:
        cnt = freqs.get(smi, 0)
        rmol = Chem.MolFromSmiles(smi)
        max_r = (
            max((len(r) for r in rmol.GetRingInfo().AtomRings()), default=0)
            if rmol is not None
            else 0
        )
        is_macro_ring = max_r >= 12
        scored.append(
            {"smiles": smi, "chembl_freq": cnt, "is_macrocycle_ring": is_macro_ring}
        )
        if cnt == 0:
            unseen.append(smi)
        elif cnt < rare_threshold:
            rare.append(smi)

    min_freq = min((x["chembl_freq"] for x in scored), default=None)
    unseen_non_macro = [
        x["smiles"]
        for x in scored
        if x["chembl_freq"] == 0 and not x["is_macrocycle_ring"]
    ]
    bredt_bad, bredt_atoms = has_bredt_violation(mol)
    return {
        "ring_systems": scored,
        "ring_system_min_freq": min_freq,
        "ring_system_unseen_count": len(unseen),
        "ring_system_unseen_non_macrocycle_count": len(unseen_non_macro),
        "ring_system_rare_count": len(rare),
        "unseen_ring_systems": unseen,
        "unseen_non_macrocycle_ring_systems": unseen_non_macro,
        "rare_ring_systems": rare,
        "bredt_violation": bredt_bad,
        "bredt_atom_indices": bredt_atoms,
    }
