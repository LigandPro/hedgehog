"""ChEMBL ring-system frequency lookup (Pat Walters RingSystems) and Wiseman-Bredt rule check."""

from __future__ import annotations

import csv
import gzip
from functools import lru_cache
from importlib import resources
from pathlib import Path
from typing import Any

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

_TAUT_ENUM = rdMolStandardize.TautomerEnumerator()
_TAUT_ENUM.SetMaxTautomers(32)
_TAUT_ENUM.SetMaxTransforms(64)


@lru_cache(maxsize=1)
def load_chembl_ring_frequencies() -> dict[str, int]:
    """Load canonical ChEMBL ring-system SMILES -> count dictionary."""
    freqs: dict[str, int] = {}
    try:
        data_path = (
            Path(__file__).resolve().parent / "data" / "chembl_ring_systems.csv.gz"
        )
        if data_path.exists():
            raw_stream = data_path.open("rb")
        else:
            raw_stream = (
                resources.files("hedgehog.funnelkit")
                .joinpath("data/chembl_ring_systems.csv.gz")
                .open("rb")
            )
        with raw_stream, gzip.open(raw_stream, "rt", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                smi = (row.get("smiles") or row.get("SMILES") or "").strip()
                if not smi:
                    continue
                try:
                    cnt = int(row.get("count") or row.get("Count") or 0)
                except ValueError:
                    cnt = 0
                if cnt > freqs.get(smi, 0):
                    freqs[smi] = cnt
    except Exception:
        return {}
    return freqs


def load_ring_system_frequencies(db_path: str | Path | None = None) -> dict[str, int]:
    """Load ChEMBL ring-system frequencies from default packaged DB or optional custom CSV/CSV.GZ."""
    if db_path is None:
        return load_chembl_ring_frequencies()
    p = Path(db_path)
    if not p.is_file():
        return {}
    freqs: dict[str, int] = {}
    opener = gzip.open if p.suffix.lower() == ".gz" else open
    try:
        with opener(p, "rt", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                smi = (row.get("smiles") or row.get("SMILES") or "").strip()
                if not smi:
                    continue
                try:
                    cnt = int(row.get("count") or row.get("Count") or 0)
                except ValueError:
                    cnt = 0
                if cnt > freqs.get(smi, 0):
                    freqs[smi] = cnt
    except Exception:
        return {}
    return freqs


def _tag_bonds_to_preserve(mol: Chem.Mol) -> None:
    """Preserve exocyclic double bonds to O/S/N and ring-linker sp2 bonds."""
    for bond in mol.GetBonds():
        if bond.IsInRing():
            continue
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            a1, a2 = bond.GetBeginAtom(), bond.GetEndAtom()
            if (a1.IsInRing() and a2.GetAtomicNum() in {7, 8, 16}) or (
                a2.IsInRing() and a1.GetAtomicNum() in {7, 8, 16}
            ):
                bond.SetBoolProp("_fk_keep", True)


def _cleave_ring_systems(mol: Chem.Mol) -> list[tuple[str, int]]:
    """Extract canonical ring-system SMILES and their max ring size."""
    if mol is None:
        return []
    rw = Chem.RWMol(mol)
    _tag_bonds_to_preserve(rw)
    bonds_to_break: list[int] = []
    for bond in rw.GetBonds():
        if bond.IsInRing():
            continue
        if bond.HasProp("_fk_keep"):
            continue
        if bond.GetBondType() == Chem.BondType.SINGLE:
            bonds_to_break.append(bond.GetIdx())
    if bonds_to_break:
        frag_mol = Chem.FragmentOnBonds(rw, bonds_to_break, addDummies=False)
    else:
        frag_mol = rw.GetMol()
    try:
        frags = Chem.GetMolFrags(frag_mol, asMols=True, sanitizeFrags=False)
    except Exception:
        return []

    systems: list[tuple[str, int]] = []
    for frag in frags:
        try:
            Chem.FastFindRings(frag)
        except Exception:
            pass
        if not any(atom.IsInRing() for atom in frag.GetAtoms()):
            continue
        try:
            Chem.SanitizeMol(frag)
        except Exception:
            try:
                for atom in frag.GetAtoms():
                    if atom.GetIsAromatic() and atom.GetAtomicNum() == 7:
                        if atom.GetTotalValence() == 2 and atom.GetFormalCharge() == 0:
                            atom.SetNumExplicitHs(1)
                Chem.SanitizeMol(frag)
            except Exception:
                continue
        Chem.RemoveStereochemistry(frag)
        ring_sizes = [len(r) for r in frag.GetRingInfo().AtomRings()]
        max_r = max(ring_sizes) if ring_sizes else 0
        smi = Chem.MolToSmiles(frag, canonical=True, isomericSmiles=False)
        if smi:
            systems.append((smi, max_r))
    return systems


def _lookup_freq_with_tautomers(smi: str, freqs: dict[str, int]) -> int:
    """Look up ring-system frequency with tautomer enumeration fallback."""
    direct = freqs.get(smi, 0)
    if direct > 0:
        return direct
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return 0
    best = 0
    with rdBase.BlockLogs():
        try:
            for taut in _TAUT_ENUM.Enumerate(mol):
                Chem.RemoveStereochemistry(taut)
                t_smi = Chem.MolToSmiles(taut, canonical=True, isomericSmiles=False)
                cnt = freqs.get(t_smi, 0)
                if cnt > best:
                    best = cnt
        except Exception:
            pass
    return best


def has_bredt_violation(mol: Chem.Mol | None) -> tuple[bool, list[int]]:
    """Detect anti-Bredt bridgehead double bonds using Wiseman's (1967) ring-size rule.

    A non-aromatic ring double bond violates Bredt's rule when at least one endpoint
    is a true bridged bridgehead atom (ring-bond degree >= 3 and endpoint of a shared
    path of >= 3 atoms between two SSSR rings) and the largest simple cycle of that
    bicyclic bridge system containing the double bond has <= 7 atoms (trans-cycloheptene
    or smaller).
    """
    if mol is None:
        return False, []
    ring_info = mol.GetRingInfo()
    atom_rings = [set(r) for r in ring_info.AtomRings()]
    if len(atom_rings) < 2:
        return False, []

    violating_atoms: set[int] = set()
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        if bond.GetIsAromatic() or not bond.IsInRing():
            continue
        u = bond.GetBeginAtomIdx()
        v = bond.GetEndAtomIdx()
        for bh_idx, other_idx in ((u, v), (v, u)):
            bh_atom = mol.GetAtomWithIdx(bh_idx)
            ring_nbrs = {
                nbr.GetIdx()
                for nbr in bh_atom.GetNeighbors()
                if mol.GetBondBetweenAtoms(bh_idx, nbr.GetIdx()).IsInRing()
            }
            if len(ring_nbrs) < 3:
                continue
            containing = [r for r in atom_rings if bh_idx in r]
            if len(containing) < 2:
                continue
            for i in range(len(containing)):
                for j in range(i + 1, len(containing)):
                    r1, r2 = containing[i], containing[j]
                    shared = r1 & r2
                    if len(shared) < 3:
                        continue
                    only1 = r1 - r2
                    only2 = r2 - r1
                    # bh_idx must be an actual bridgehead endpoint (neighbors in all 3 branches)
                    if not (
                        (ring_nbrs & only1)
                        and (ring_nbrs & only2)
                        and (ring_nbrs & shared)
                    ):
                        continue
                    b1 = len(only1)
                    b2 = len(only2)
                    b3 = len(shared) - 2
                    if other_idx in only1:
                        c_a, c_b = b1 + b2 + 2, b1 + b3 + 2
                    elif other_idx in only2:
                        c_a, c_b = b2 + b1 + 2, b2 + b3 + 2
                    elif other_idx in shared:
                        c_a, c_b = b3 + b1 + 2, b3 + b2 + 2
                    else:
                        continue
                    if max(c_a, c_b) <= 7:
                        violating_atoms.add(bh_idx)
    return bool(violating_atoms), sorted(violating_atoms)


def evaluate_ring_systems(
    mol: Chem.Mol | None,
    *,
    rare_threshold: int = 10,
) -> dict[str, Any]:
    """Evaluate ChEMBL ring-system frequencies (with tautomer fallback) and Bredt's rule."""
    if mol is None:
        return {
            "ring_system_count": 0,
            "ring_system_min_freq": None,
            "ring_system_unseen_count": 0,
            "ring_system_unseen_non_macrocycle_count": 0,
            "ring_system_rare_count": 0,
            "unseen_ring_systems": [],
            "unseen_non_macrocycle_ring_systems": [],
            "rare_ring_systems": [],
            "bredt_violation": False,
            "bredt_atom_indices": [],
            "bredt_atoms": [],
        }
    freqs = load_chembl_ring_frequencies()
    systems = _cleave_ring_systems(mol)
    bredt_bad, bredt_atoms = has_bredt_violation(mol)
    if not systems:
        return {
            "ring_system_count": 0,
            "ring_system_min_freq": None,
            "ring_system_unseen_count": 0,
            "ring_system_unseen_non_macrocycle_count": 0,
            "ring_system_rare_count": 0,
            "unseen_ring_systems": [],
            "unseen_non_macrocycle_ring_systems": [],
            "rare_ring_systems": [],
            "bredt_violation": bredt_bad,
            "bredt_atom_indices": bredt_atoms,
            "bredt_atoms": bredt_atoms,
        }
    counts: list[int] = []
    unseen: list[str] = []
    unseen_non_macro: list[str] = []
    rare: list[str] = []
    for smi, max_r in systems:
        cnt = _lookup_freq_with_tautomers(smi, freqs) if freqs else -1
        counts.append(cnt)
        if freqs:
            if cnt == 0:
                unseen.append(smi)
                if max_r < 12:
                    unseen_non_macro.append(smi)
            elif cnt < rare_threshold and max_r < 12:
                rare.append(smi)
    valid_counts = [c for c in counts if c >= 0]
    return {
        "ring_system_count": len(systems),
        "ring_system_min_freq": min(valid_counts) if valid_counts else None,
        "ring_system_unseen_count": len(unseen),
        "ring_system_unseen_non_macrocycle_count": len(unseen_non_macro),
        "ring_system_rare_count": len(rare),
        "unseen_ring_systems": unseen,
        "unseen_non_macrocycle_ring_systems": unseen_non_macro,
        "rare_ring_systems": rare,
        "bredt_violation": bredt_bad,
        "bredt_atom_indices": bredt_atoms,
        "bredt_atoms": bredt_atoms,
    }


def _locked_bridgehead_components(mol: Chem.Mol) -> tuple[set[int], list[set[int]]]:
    ri = mol.GetRingInfo()
    rings = [set(r) for r in ri.AtomRings() if len(r) <= 7]
    if len(rings) < 2:
        return set(), []
    locked: set[int] = set()
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        rnbrs = {
            nbr.GetIdx()
            for nbr in atom.GetNeighbors()
            if mol.GetBondBetweenAtoms(idx, nbr.GetIdx()).IsInRing()
        }
        if len(rnbrs) < 3:
            continue
        containing = [r for r in rings if idx in r]
        for i in range(len(containing)):
            for j in range(i + 1, len(containing)):
                shared = containing[i] & containing[j]
                if (
                    len(shared) >= 3
                    and (rnbrs & (containing[i] - containing[j]))
                    and (rnbrs & (containing[j] - containing[i]))
                    and (rnbrs & shared)
                ):
                    locked.add(idx)
    if not locked:
        return set(), []
    adj: dict[int, set[int]] = {u: set() for u in locked}
    for r in rings:
        in_r = r & locked
        for u in in_r:
            adj[u].update(in_r - {u})
    seen: set[int] = set()
    comps: list[set[int]] = []
    for u in locked:
        if u in seen:
            continue
        comp: set[int] = set()
        stack = [u]
        while stack:
            cur = stack.pop()
            if cur in comp:
                continue
            comp.add(cur)
            stack.extend(adj[cur] - comp)
        seen |= comp
        comps.append(comp)
    return locked, comps


def count_true_undefined_stereocenters(mol: Chem.Mol | None) -> int:
    """Count undefined stereocenters while collapsing geometrically locked achiral bridged cages."""
    if mol is None:
        return 0
    centers = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False
    )
    unspec = {idx for idx, code in centers if code == "?"}
    if not unspec:
        return 0
    locked, comps = _locked_bridgehead_components(mol)
    if not locked:
        return len(unspec)
    free_unspec = unspec - locked
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))
    small_rings = [set(r) for r in mol.GetRingInfo().AtomRings() if len(r) <= 7]
    cage_bits = 0
    for comp in comps:
        if not (comp & unspec):
            continue
        cage_atoms: set[int] = set()
        for r in small_rings:
            if r & comp:
                cage_atoms |= r
        bh_ranks = [ranks[u] for u in comp]
        has_mirror = len(bh_ranks) != len(set(bh_ranks))
        if not has_mirror:
            for u in comp:
                nbr_ranks = [
                    ranks[n.GetIdx()]
                    for n in mol.GetAtomWithIdx(u).GetNeighbors()
                    if n.GetIdx() in cage_atoms
                ]
                if len(nbr_ranks) != len(set(nbr_ranks)):
                    has_mirror = True
                    break
        if not has_mirror:
            cage_bits += 1
    return len(free_unspec) + cage_bits
