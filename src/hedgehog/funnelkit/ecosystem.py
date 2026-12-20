"""Ecosystem export/ingest bridges for CofoldKit (3D cofolding + QC) and RetroKit (CASP + silent-failure audit)."""

from __future__ import annotations

import copy
import json
import shlex
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize

from hedgehog.funnelkit.identity import read_registry
from hedgehog.funnelkit.modality import (
    ALL_METAL_SYMBOLS,
    RLT_CHELATOR_SMARTS,
    detect_modality,
)

_COMPILED_CHELATOR_CORES = [
    (name, Chem.MolFromSmarts(smarts)) for name, smarts in RLT_CHELATOR_SMARTS.items()
]
_UNCHARGER = rdMolStandardize.Uncharger()

COMMERCIAL_SAFE_COFOLD_ENGINES: tuple[str, ...] = ("boltz", "openfold3", "protenix")
FORBIDDEN_DOCKER_POOLS: tuple[str, ...] = ("molab", "colab", "kaggle")

_WATER_AND_BUFFER_RESNAMES: frozenset[str] = frozenset(
    {
        "HOH",
        "WAT",
        "DOD",
        "H2O",
        "NA",
        "K",
        "CL",
        "BR",
        "IOD",
        "MG",
        "CA",
        "ZN",
        "MN",
        "FE",
        "CU",
        "SO4",
        "PO4",
        "GOL",
        "EDO",
        "DMS",
        "DMSO",
        "PEG",
        "ACT",
        "ACE",
        "MES",
        "TRS",
        "EPE",
        "FMT",
        "CIT",
    }
)


def _export_names(pool: pd.DataFrame) -> dict[str, str]:
    names = {
        mid: "".join(c if c.isalnum() or c in "._-" else "_" for c in mid)[:80]
        for mid in pool["mol_idx"]
    }
    if len({v.casefold() for v in names.values()}) != len(names):
        raise ValueError(
            "Molecule IDs collide after filename normalization. Use distinct IDs."
        )
    return names


def _merge_results(
    df: pd.DataFrame, cols: tuple[str, ...], results: dict[str, dict[str, Any]]
) -> None:
    for col in cols:
        previous = df[col].tolist() if col in df else [None] * len(df)
        df[col] = [
            results[mid].get(col) if mid in results else old
            for mid, old in zip(df["mol_idx"], previous)
        ]


def _load_registry(source_path: str | Path) -> tuple[Path, pd.DataFrame]:
    src = Path(source_path).expanduser().resolve()
    if src.is_dir():
        candidate = src / "molecules.csv"
        if not candidate.is_file():
            candidate = src / "survived.csv"
        src = candidate
    if not src.is_file():
        raise FileNotFoundError(f"FunnelKit registry not found: {src}")
    df = read_registry(src)
    return src, df


def _save_registry(src_path: Path, df: pd.DataFrame) -> dict[str, str | None]:
    csv_path = (
        src_path if src_path.suffix.lower() == ".csv" else src_path.with_suffix(".csv")
    )
    df.to_csv(csv_path, index=False)
    parquet_path: Path | None = None
    try:
        pq = csv_path.with_suffix(".parquet")
        df.to_parquet(pq, index=False)
        parquet_path = pq
    except Exception:
        parquet_path = None
    return {
        "registry_csv": str(csv_path),
        "registry_parquet": str(parquet_path) if parquet_path else None,
    }


def _expand_chelator_pendant_arms(mol: Chem.Mol, core_atoms: set[int]) -> set[int]:
    """Expand chelator macrocycle/core atoms to include acetate/glutarate/amide pendant arms up to the amide C=O."""
    expanded = set(core_atoms)

    def _is_carbonyl_carbon(atom: Chem.Atom) -> bool:
        if atom.GetAtomicNum() != 6:
            return False
        for b in atom.GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE:
                other = b.GetOtherAtom(atom)
                if other.GetAtomicNum() in {8, 16}:
                    return True
        return False

    frontier = list(core_atoms)
    for _depth in range(4):
        next_frontier: list[int] = []
        for idx in frontier:
            atom = mol.GetAtomWithIdx(idx)
            for nbr in atom.GetNeighbors():
                n_idx = nbr.GetIdx()
                if n_idx in expanded or nbr.IsInRing():
                    continue
                if nbr.GetAtomicNum() == 6:
                    if _is_carbonyl_carbon(nbr):
                        expanded.add(n_idx)
                        for c_nbr in nbr.GetNeighbors():
                            cn_idx = c_nbr.GetIdx()
                            if cn_idx in expanded:
                                continue
                            b = mol.GetBondBetweenAtoms(n_idx, cn_idx)
                            if (
                                b is not None
                                and b.GetBondType() == Chem.BondType.DOUBLE
                                and c_nbr.GetAtomicNum() in {8, 16}
                            ):
                                expanded.add(cn_idx)
                            elif c_nbr.GetAtomicNum() == 8 and c_nbr.GetDegree() == 1:
                                expanded.add(cn_idx)
                            elif c_nbr.GetAtomicNum() == 7 and c_nbr.GetDegree() == 1:
                                expanded.add(cn_idx)
                    elif nbr.GetHybridization() == Chem.HybridizationType.SP3:
                        has_nearby_carbonyl = False
                        seen_loc = set(expanded) | {n_idx}
                        q = [(n_idx, 0)]
                        while q:
                            cur, d = q.pop(0)
                            if d > 3:
                                continue
                            ca = mol.GetAtomWithIdx(cur)
                            if _is_carbonyl_carbon(ca):
                                has_nearby_carbonyl = True
                                break
                            if d == 3:
                                continue
                            for nb2 in ca.GetNeighbors():
                                nb2_idx = nb2.GetIdx()
                                if (
                                    nb2_idx not in seen_loc
                                    and not nb2.IsInRing()
                                    and nb2.GetAtomicNum() == 6
                                ):
                                    seen_loc.add(nb2_idx)
                                    q.append((nb2_idx, d + 1))
                        if has_nearby_carbonyl:
                            expanded.add(n_idx)
                            next_frontier.append(n_idx)
        frontier = next_frontier
        if not frontier:
            break

    for idx in list(expanded):
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetAtomicNum() != 6:
            continue
        for nbr in atom.GetNeighbors():
            n_idx = nbr.GetIdx()
            if n_idx in expanded or nbr.IsInRing():
                continue
            if _is_carbonyl_carbon(nbr):
                non_term = [
                    x
                    for x in nbr.GetNeighbors()
                    if x.GetIdx() != idx and x.GetDegree() > 1
                ]
                if not non_term:
                    expanded.add(n_idx)
                    for x in nbr.GetNeighbors():
                        if x.GetIdx() != idx:
                            expanded.add(x.GetIdx())
    return expanded


def strip_rlt_chelator_to_vector(smiles: str) -> tuple[str, str | None]:
    """Disconnect metal ion and cleave a chelator + pendant arms to isolate the free targeting vector."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles, None

    rw = Chem.RWMol(mol)
    metal_indices = [
        a.GetIdx() for a in rw.GetAtoms() if a.GetSymbol() in ALL_METAL_SYMBOLS
    ]
    for idx in sorted(metal_indices, reverse=True):
        rw.RemoveAtom(idx)
    organic = rw.GetMol()
    try:
        Chem.SanitizeMol(organic)
    except Exception:
        return smiles, None

    frags = list(Chem.GetMolFrags(organic, asMols=True, sanitizeFrags=True))
    if not frags:
        return smiles, None
    main_frag = max(frags, key=lambda m: m.GetNumHeavyAtoms())

    matched_core_name: str | None = None
    core_atoms: set[int] = set()
    for name, pat in _COMPILED_CHELATOR_CORES:
        if pat is not None and main_frag.HasSubstructMatch(pat):
            matched_core_name = name
            core_atoms = set(main_frag.GetSubstructMatches(pat)[0])
            break

    if not matched_core_name:
        try:
            main_frag = _UNCHARGER.uncharge(main_frag)
            Chem.SanitizeMol(main_frag)
        except Exception:
            pass
        return Chem.MolToSmiles(main_frag, isomericSmiles=True, canonical=True), (
            "metal_stripped" if metal_indices else None
        )

    expanded_core = _expand_chelator_pendant_arms(main_frag, core_atoms)
    boundary_bonds: list[int] = []
    for bond in main_frag.GetBonds():
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if (a1 in expanded_core) != (a2 in expanded_core):
            boundary_bonds.append(bond.GetIdx())

    if not boundary_bonds:
        return Chem.MolToSmiles(
            main_frag, isomericSmiles=True, canonical=True
        ), f"chelator_only:{matched_core_name}"

    frag_mol = Chem.FragmentOnBonds(main_frag, boundary_bonds, addDummies=False)
    candidates: list[Chem.Mol] = []
    for frag in Chem.GetMolFrags(frag_mol, asMols=True, sanitizeFrags=True):
        is_chel = any(
            pat is not None and frag.HasSubstructMatch(pat)
            for _, pat in _COMPILED_CHELATOR_CORES
        )
        if is_chel:
            continue
        if frag.GetNumHeavyAtoms() >= 6:
            candidates.append(frag)
    if not candidates:
        return Chem.MolToSmiles(
            main_frag, isomericSmiles=True, canonical=True
        ), f"chelator_no_separate_vector:{matched_core_name}"

    vector = max(candidates, key=lambda m: m.GetNumHeavyAtoms())
    try:
        vector = _UNCHARGER.uncharge(vector)
        Chem.SanitizeMol(vector)
    except Exception:
        pass
    vec_smi = Chem.MolToSmiles(vector, isomericSmiles=True, canonical=True)
    note = f"stripped_{matched_core_name}; conjugate_late_stage_with_commercial_chelator_ester"
    return vec_smi, note


def _read_protein_sequence_if_fasta(protein: str | None) -> str | None:
    if not protein:
        return None
    p = Path(protein).expanduser()
    if p.is_file() and p.suffix.lower() in {".fasta", ".fa", ".faa", ".seq", ".txt"}:
        chains: list[str] = []
        current: list[str] = []
        for raw_line in p.read_text(encoding="utf-8").splitlines():
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current:
                    chains.append("".join(current))
                    current = []
            else:
                current.append(line.replace(" ", ""))
        if current:
            chains.append("".join(current))
        if chains:
            return ":".join(chains)
    return str(protein)


def _merge_ligand_into_af3_json(
    receptor_doc: dict[str, Any], mol_id: str, smiles: str
) -> dict[str, Any]:
    doc = copy.deepcopy(receptor_doc)
    doc["name"] = mol_id
    seqs = doc.setdefault("sequences", [])
    used_ids: set[str] = set()
    for entry in seqs:
        if not isinstance(entry, dict):
            continue
        for val in entry.values():
            if isinstance(val, dict) and "id" in val:
                raw_id = val["id"]
                if isinstance(raw_id, list):
                    used_ids.update(str(x) for x in raw_id)
                else:
                    used_ids.add(str(raw_id))
    lig_id = "L"
    if lig_id in used_ids:
        for cand in "LMNOPQRSTUVWXYZABCDEFGHIJK":
            if cand not in used_ids:
                lig_id = cand
                break
        else:
            lig_id = "LIG1"
    seqs.append({"ligand": {"id": lig_id, "smiles": smiles}})
    return doc


def export_for_cofoldkit(
    source_path: str | Path,
    out_dir: str | Path,
    *,
    protein: str | None = None,
    af3_json: str | None = None,
    ccd: str | None = None,
    models: str | None = None,
    n_models: int = 1,
    seeds: str = "42",
    top_n: int | None = 100,
    commercial_only: bool = True,
    msa_mode: str = "auto",
    confidential: bool = False,
    force: bool = False,
) -> dict[str, Any]:
    """Export filtered FunnelKit shortlist into CofoldKit --ligands and batch manifests with safety guards."""
    src_path, df = _load_registry(source_path)
    pool = (
        df[df["survived"].astype(bool)].copy()
        if "survived" in df.columns
        else df.copy()
    )
    if "composite_score" in pool.columns:
        pool = pool.sort_values("composite_score", ascending=False, na_position="last")
    if top_n is not None and top_n > 0:
        pool = pool.head(top_n)

    chosen_models = models or ";".join(COMMERCIAL_SAFE_COFOLD_ENGINES)
    engine_tokens = [
        t.strip().lower()
        for t in chosen_models.replace(",", ";").split(";")
        if t.strip()
    ]
    if commercial_only and any(
        t in {"af3", "alphafold3", "alphafast"} for t in engine_tokens
    ):
        raise ValueError(
            f"Commercial-only guard blocked non-commercial AlphaFold 3 engine in models={chosen_models!r}. "
            "Use commercial 3-engine consensus boltz;openfold3;protenix (-bop) or pass --no-commercial-only."
        )

    skipped_charge: list[str] = []
    if "metal_charge_ok" in pool.columns and not force:
        bad_mask = ~pool["metal_charge_ok"].fillna(True).astype(bool)
        if bad_mask.any():
            skipped_charge = pool.loc[bad_mask, "mol_idx"].astype(str).tolist()
            pool = pool.loc[~bad_mask].copy()

    out_p = Path(out_dir).expanduser().resolve()
    out_p.mkdir(parents=True, exist_ok=True)

    protein_seq = _read_protein_sequence_if_fasta(protein)
    af3_template_doc: dict[str, Any] | None = None
    af3_inputs_dir: Path | None = None
    if af3_json:
        af3_p = Path(af3_json).expanduser()
        if af3_p.is_file():
            try:
                loaded = json.loads(af3_p.read_text(encoding="utf-8"))
                if isinstance(loaded, dict):
                    af3_template_doc = loaded
                    af3_inputs_dir = out_p / "af3_inputs"
                    af3_inputs_dir.mkdir(parents=True, exist_ok=True)
            except Exception:
                af3_template_doc = None

    names = _export_names(pool)
    ligands_rows: list[dict[str, Any]] = []
    batch_rows: list[dict[str, Any]] = []
    for _, row in pool.iterrows():
        mid = str(row.get("mol_idx", ""))
        smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
        if not smi:
            continue
        ligands_rows.append({"id": mid, "smiles": smi})
        batch_row: dict[str, Any] = {
            "id": mid,
            "models": chosen_models,
            "n_models": int(n_models),
            "seeds": str(seeds),
        }
        if af3_template_doc is not None and af3_inputs_dir is not None:
            safe_name = names[mid]
            merged_path = af3_inputs_dir / f"{safe_name}.json"
            merged_doc = _merge_ligand_into_af3_json(af3_template_doc, mid, smi)
            merged_path.write_text(
                json.dumps(merged_doc, indent=2) + "\n", encoding="utf-8"
            )
            batch_row["af3_json"] = str(merged_path)
        elif af3_json:
            batch_row["af3_json"] = str(af3_json)
        else:
            batch_row["smiles"] = smi
            if protein_seq:
                batch_row["protein"] = protein_seq
        if ccd and af3_template_doc is None:
            batch_row["ccd"] = str(ccd)
        if (
            pd.notna(row.get("warhead_matched"))
            and str(row.get("warhead_matched")).strip()
        ):
            batch_row["warhead"] = str(row["warhead_matched"])
        batch_rows.append(batch_row)

    ligands_csv = out_p / "cofold_ligands.csv"
    batch_csv = out_p / "cofold_batch_manifest.csv"
    pd.DataFrame(ligands_rows).to_csv(ligands_csv, index=False)
    pd.DataFrame(batch_rows).to_csv(batch_csv, index=False)

    warnings: list[str] = []
    if skipped_charge:
        warnings.append(
            f"Excluded {len(skipped_charge)} RLT/metal complexes with broken formal charge conservation: {skipped_charge[:5]}."
        )
    if confidential and msa_mode.lower() == "auto":
        warnings.append(
            "CONFIDENTIALITY WARNING: --msa auto may query external MMseqs2 servers on cloud pools; precompute local MSA or pass --msa none/local."
        )
    if af3_json and af3_template_doc is None:
        warnings.append(
            f"af3_json path {af3_json!r} was not readable locally; prefer cofoldkit run <receptor.json> <out> -bop --ligands {ligands_csv} --no_server for 1 receptor x M ligands."
        )

    receptor_arg = af3_json or protein or "receptor.json"
    manifest = {
        "target_tool": "cofoldkit",
        "source_registry": str(src_path),
        "exported_count": len(batch_rows),
        "commercial_only": commercial_only,
        "models": chosen_models,
        "msa_mode": msa_mode,
        "skipped_metal_charge_ids": skipped_charge,
        "warnings": warnings,
        "artifacts": {
            "ligands_csv": str(ligands_csv),
            "batch_manifest_csv": str(batch_csv),
            "af3_inputs_dir": str(af3_inputs_dir) if af3_inputs_dir else None,
        },
        "recommended_commands": {
            "boltz_screen_1xM": f"cofoldkit run {receptor_arg} {out_p / 'cofold_out'} -b --ligands {ligands_csv} --no_server",
            "consensus_1xM": f"cofoldkit run {receptor_arg} {out_p / 'cofold_consensus_out'} -bop --ligands {ligands_csv} --no_server",
            "consensus_batch": f"cofoldkit batch {batch_csv} {out_p / 'cofold_batch_out'} -- -bop --no_server",
        },
    }
    (out_p / "cofold_export_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def _parse_mmcif_atom_site(
    path: Path,
) -> tuple[
    dict[tuple[str, str], np.ndarray],
    dict[tuple[str, str, str], list[dict[str, Any]]],
    list[str],
]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    cols: list[str] = []
    in_loop = False
    in_atom_site = False
    ca_coords: dict[tuple[str, str], np.ndarray] = {}
    het_groups: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    receptor_pdb_lines: list[str] = []
    serial = 1

    for raw in lines:
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        if s == "loop_":
            in_loop = True
            in_atom_site = False
            cols = []
            continue
        if in_loop and s.startswith("_atom_site."):
            in_atom_site = True
            cols.append(s.split(".", 1)[1].strip())
            continue
        if in_loop and s.startswith("_"):
            if in_atom_site:
                in_atom_site = False
            continue
        if in_atom_site:
            if s.startswith("data_") or s.startswith("save_") or s.startswith("stop_"):
                in_atom_site = False
                in_loop = False
                continue
            try:
                toks = shlex.split(s)
            except ValueError:
                toks = s.split()
            if len(toks) < len(cols):
                continue
            rec = dict(zip(cols, toks))
            group = rec.get("group_PDB", "ATOM").upper()
            atom_name = rec.get("label_atom_id") or rec.get("auth_atom_id") or ""
            res_name = (
                rec.get("label_comp_id") or rec.get("auth_comp_id") or "LIG"
            ).upper()
            chain = rec.get("auth_asym_id") or rec.get("label_asym_id") or "A"
            resseq = rec.get("auth_seq_id") or rec.get("label_seq_id") or "1"
            elem = (rec.get("type_symbol") or atom_name[:1] or "C").strip().upper()
            if len(elem) == 2:
                elem = elem[0] + elem[1].lower()
            try:
                x = float(rec["Cartn_x"])
                y = float(rec["Cartn_y"])
                z = float(rec["Cartn_z"])
            except (KeyError, ValueError):
                continue
            if group == "ATOM":
                if atom_name == "CA":
                    ca_coords[(chain, str(resseq))] = np.array([x, y, z], dtype=float)
                try:
                    seq_int = int(resseq)
                except ValueError:
                    seq_int = 1
                receptor_pdb_lines.append(
                    f"ATOM  {serial:5d} {atom_name[:4]:^4s} {res_name[:3]:>3s} {chain[:1]:1s}{seq_int:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}"
                )
                serial += 1
            elif group == "HETATM":
                if res_name in _WATER_AND_BUFFER_RESNAMES or elem.upper() in {"H", "D"}:
                    continue
                het_groups.setdefault((chain, str(resseq), res_name), []).append(
                    {
                        "atom_name": atom_name,
                        "res_name": res_name,
                        "chain": chain,
                        "resseq": resseq,
                        "elem": elem,
                        "xyz": (x, y, z),
                    }
                )
    return ca_coords, het_groups, receptor_pdb_lines


def _parse_pdb_complex(
    path: Path,
) -> tuple[
    dict[tuple[str, str], np.ndarray],
    dict[tuple[str, str, str], list[dict[str, Any]]],
    list[str],
]:
    ca_coords: dict[tuple[str, str], np.ndarray] = {}
    het_groups: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    receptor_pdb_lines: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        rec_type = line[:6].strip()
        if rec_type == "ATOM" and len(line) >= 54:
            receptor_pdb_lines.append(line)
            atom_name = line[12:16].strip()
            chain = line[21:22].strip() or "A"
            resseq = line[22:26].strip() or "1"
            if atom_name == "CA":
                try:
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    ca_coords[(chain, resseq)] = np.array([x, y, z], dtype=float)
                except ValueError:
                    pass
        elif rec_type == "HETATM" and len(line) >= 54:
            res_name = line[17:20].strip().upper()
            if res_name in _WATER_AND_BUFFER_RESNAMES:
                continue
            atom_name = line[12:16].strip()
            chain = line[21:22].strip() or "L"
            resseq = line[22:26].strip() or "1"
            elem = line[76:78].strip() if len(line) >= 78 else ""
            if not elem:
                elem = "".join(c for c in atom_name if c.isalpha())[:1] or "C"
            elem = (
                (elem[0].upper() + elem[1].lower()) if len(elem) == 2 else elem.upper()
            )
            if elem.upper() in {"H", "D"}:
                continue
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            except ValueError:
                continue
            het_groups.setdefault((chain, resseq, res_name), []).append(
                {
                    "atom_name": atom_name,
                    "res_name": res_name,
                    "chain": chain,
                    "resseq": resseq,
                    "elem": elem,
                    "xyz": (x, y, z),
                }
            )
    return ca_coords, het_groups, receptor_pdb_lines


def _build_ligand_mol_from_het_atoms(
    atoms: list[dict[str, Any]], ref_smiles: str | None = None
) -> Chem.Mol | None:
    if not atoms:
        return None
    pdb_lines: list[str] = []
    for i, a in enumerate(atoms, start=1):
        x, y, z = a["xyz"]
        pdb_lines.append(
            f"HETATM{i:5d} {a['atom_name'][:4]:^4s} {a['res_name'][:3]:>3s} {a['chain'][:1]:1s}{1:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {a['elem']:>2s}"
        )
    pdb_lines.append("END")
    pdb_block = "\n".join(pdb_lines) + "\n"
    lig = Chem.MolFromPDBBlock(
        pdb_block, sanitize=False, removeHs=False, proximityBonding=True
    )
    if lig is None:
        return None
    if ref_smiles:
        ref = Chem.MolFromSmiles(ref_smiles)
        if ref is not None:
            ref_noh = Chem.RemoveHs(ref)
            try:
                assigned = AllChem.AssignBondOrdersFromTemplate(ref_noh, lig)
                Chem.SanitizeMol(assigned)
                Chem.AssignStereochemistryFrom3D(assigned)
                return assigned
            except Exception:
                pass
    try:
        Chem.SanitizeMol(lig)
        Chem.AssignStereochemistryFrom3D(lig)
    except Exception:
        pass
    return lig


def _extract_complex_and_ligand(
    path: Path, ref_smiles: str | None = None
) -> tuple[dict[tuple[str, str], np.ndarray], Chem.Mol | None, list[str]]:
    if not path.is_file():
        return {}, None, []
    ext = path.suffix.lower()
    if ext == ".sdf":
        sup = Chem.SDMolSupplier(str(path), removeHs=False)
        for m in sup:
            if m is not None:
                return {}, m, []
        return {}, None, []
    if ext in {".cif", ".mmcif"}:
        ca, het_groups, rec_lines = _parse_mmcif_atom_site(path)
    elif ext == ".pdb":
        ca, het_groups, rec_lines = _parse_pdb_complex(path)
    else:
        return {}, None, []

    if not het_groups:
        return ca, None, rec_lines

    target_hac: int | None = None
    if ref_smiles:
        rm = Chem.MolFromSmiles(ref_smiles)
        if rm is not None:
            target_hac = rm.GetNumHeavyAtoms()

    if target_hac is not None:
        best_atoms = min(
            het_groups.values(),
            key=lambda g: (abs(len(g) - target_hac), -len(g)),
        )
    else:
        best_atoms = max(het_groups.values(), key=len)
    lig_mol = _build_ligand_mol_from_het_atoms(best_atoms, ref_smiles=ref_smiles)
    return ca, lig_mol, rec_lines


def _extract_ligand_mol_from_structure(
    path: Path, ref_smiles: str | None = None
) -> Chem.Mol | None:
    _, lig_mol, _ = _extract_complex_and_ligand(path, ref_smiles=ref_smiles)
    return lig_mol


def _kabsch_transform(
    mobile: np.ndarray, target: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    c_mob = mobile.mean(axis=0)
    c_tgt = target.mean(axis=0)
    p = mobile - c_mob
    q = target - c_tgt
    h = p.T @ q
    u, _s, vt = np.linalg.svd(h)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1.0
        r = vt.T @ u.T
    t = c_tgt - c_mob @ r.T
    return r, t


def _nofit_symm_heavy_rmsd(
    mol_ref: Chem.Mol, coords_ref: np.ndarray, mol_mob: Chem.Mol, coords_mob: np.ndarray
) -> float | None:
    if coords_ref.shape != coords_mob.shape or len(coords_ref) == 0:
        return None
    matches = mol_ref.GetSubstructMatches(mol_mob, uniquify=False, maxMatches=2048)
    if matches:
        best = float("inf")
        for match in matches:
            diff = coords_ref[list(match)] - coords_mob
            val = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
            if val < best:
                best = val
        return best
    elems_ref = [a.GetAtomicNum() for a in mol_ref.GetAtoms()]
    elems_mob = [a.GetAtomicNum() for a in mol_mob.GetAtoms()]
    if elems_ref == elems_mob:
        diff = coords_ref - coords_mob
        return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
    return None


def _compute_consensus_rmsd(
    structure_paths: list[Path], *, ref_smiles: str | None = None
) -> float | None:
    """Compute mean pairwise pocket-frame symmetry-corrected NO-FIT heavy-atom RMSD."""
    entries: list[tuple[dict[tuple[str, str], np.ndarray], Chem.Mol, np.ndarray]] = []
    for p in structure_paths:
        ca, m, _ = _extract_complex_and_ligand(p, ref_smiles=ref_smiles)
        if m is None or m.GetNumConformers() == 0:
            continue
        try:
            m_noh = Chem.RemoveHs(m)
        except Exception:
            m_noh = m
        if m_noh.GetNumConformers() == 0 or m_noh.GetNumAtoms() == 0:
            continue
        conf = m_noh.GetConformer()
        coords = np.array(
            [list(conf.GetAtomPosition(k)) for k in range(m_noh.GetNumAtoms())],
            dtype=float,
        )
        entries.append((ca, m_noh, coords))
    if len(entries) < 2:
        return None

    rmsds: list[float] = []
    for i in range(len(entries)):
        ca_i, mol_i, coords_i = entries[i]
        for j in range(i + 1, len(entries)):
            ca_j, mol_j, coords_j = entries[j]
            if mol_i.GetNumAtoms() != mol_j.GetNumAtoms():
                continue
            aligned_coords_j = coords_j
            shared_keys = sorted(set(ca_i.keys()) & set(ca_j.keys()))
            if len(shared_keys) >= 4:
                pocket_keys = [
                    k
                    for k in shared_keys
                    if float(np.min(np.linalg.norm(coords_i - ca_i[k], axis=1))) <= 10.0
                ]
                align_keys = pocket_keys if len(pocket_keys) >= 6 else shared_keys
                tgt = np.array([ca_i[k] for k in align_keys], dtype=float)
                mob = np.array([ca_j[k] for k in align_keys], dtype=float)
                r_mat, t_vec = _kabsch_transform(mob, tgt)
                aligned_coords_j = coords_j @ r_mat.T + t_vec
            val = _nofit_symm_heavy_rmsd(mol_i, coords_i, mol_j, aligned_coords_j)
            if val is not None:
                rmsds.append(val)
    return round(sum(rmsds) / len(rmsds), 3) if rmsds else None


def ingest_cofoldkit(
    source_path: str | Path,
    cofold_dir: str | Path,
    *,
    run_posebusters: bool = True,
) -> tuple[int, dict[str, Any]]:
    """Ingest CofoldKit batch_status.json and cofolding-report-v2 report.json outputs into FunnelKit registry with 3D QC."""
    src_path, df = _load_registry(source_path)
    cf_root = Path(cofold_dir).expanduser().resolve()
    if not cf_root.exists():
        raise FileNotFoundError(f"CofoldKit output path not found: {cf_root}")

    if cf_root.is_file() and cf_root.name.endswith(".json"):
        report_files = [cf_root]
    else:
        report_files = sorted(cf_root.rglob("report.json"))

    batch_status_path = cf_root / "batch_status.json" if cf_root.is_dir() else None
    batch_failed_ids: set[str] = set()
    if batch_status_path and batch_status_path.is_file():
        try:
            bstat = json.loads(batch_status_path.read_text(encoding="utf-8"))
            entries = (
                bstat
                if isinstance(bstat, list)
                else bstat.get("jobs", bstat.get("items", []))
            )
            if isinstance(entries, dict):
                for k, v in entries.items():
                    st = str(v.get("status", "") if isinstance(v, dict) else v).lower()
                    if st in {"failed", "error", "timeout"}:
                        batch_failed_ids.add(str(k))
            elif isinstance(entries, list):
                for item in entries:
                    if isinstance(item, dict) and str(
                        item.get("status", "")
                    ).lower() in {"failed", "error", "timeout"}:
                        batch_failed_ids.add(
                            str(item.get("id") or item.get("mol_idx") or "")
                        )
        except Exception:
            pass

    ref_ik27_by_id = {
        str(row["mol_idx"]): str(row["inchikey_27"])
        for _, row in df.iterrows()
        if pd.notna(row.get("inchikey_27"))
    }
    ref_smi_by_id = {
        str(row["mol_idx"]): str(row.get("smiles_std") or row.get("smiles_raw") or "")
        for _, row in df.iterrows()
    }

    parsed_by_id: dict[str, dict[str, Any]] = {}
    burette_files: list[dict[str, Any]] = []
    degraded_reasons: list[str] = []

    for rf in report_files:
        try:
            rep = json.loads(rf.read_text(encoding="utf-8"))
        except Exception:
            degraded_reasons.append(f"unreadable_report:{rf}")
            continue
        mol_id = str(
            rep.get("id") or rep.get("mol_idx") or rep.get("name") or rf.parent.name
        )
        if mol_id not in ref_smi_by_id or mol_id in parsed_by_id:
            degraded_reasons.append(f"{mol_id}:unknown_or_duplicate_id")
            continue
        engines_raw = rep.get("engines") or rep.get("models")
        samples_raw = rep.get("samples") or []
        engines_ok: list[str] = []
        engines_failed: list[str] = []
        aff_y_vals: list[float] = []
        aff_prob_vals: list[float] = []
        iptm_vals: list[float] = []
        ipsae_vals: list[float] = []
        struct_paths: list[Path] = []
        seen_structs: set[Path] = set()
        receptor_path: Path | None = None

        def _collect_metrics(
            src_dict: dict[str, Any],
            base_dir: Path,
            y_out: list[float] = aff_y_vals,
            ap_out: list[float] = aff_prob_vals,
            iptm_out: list[float] = iptm_vals,
            ipsae_out: list[float] = ipsae_vals,
            seen_out: set[Path] = seen_structs,
            structs_out: list[Path] = struct_paths,
        ) -> None:
            nonlocal receptor_path
            y = src_dict.get("affinity_pred_value")
            if y is not None:
                try:
                    y_out.append(float(y))
                except (TypeError, ValueError):
                    pass
            ap = src_dict.get("affinity_probability_binary")
            if ap is not None:
                try:
                    ap_out.append(float(ap))
                except (TypeError, ValueError):
                    pass
            for k, bucket in (
                ("iptm", iptm_out),
                ("ipTM", iptm_out),
                ("ipsae", ipsae_out),
                ("ipSAE", ipsae_out),
            ):
                val = src_dict.get(k)
                if val is not None:
                    try:
                        bucket.append(float(val))
                    except (TypeError, ValueError):
                        pass
            for pk in (
                "structure",
                "cif",
                "cif_path",
                "best_structure",
                "ligand_sdf",
                "sdf_path",
            ):
                raw_p = src_dict.get(pk)
                if raw_p:
                    p = Path(str(raw_p))
                    if not p.is_absolute():
                        p = (base_dir / p).resolve()
                    if p not in seen_out and p.is_file():
                        seen_out.add(p)
                        structs_out.append(p)
            if src_dict.get("receptor_pdb") or src_dict.get("receptor_path"):
                rp = Path(
                    str(src_dict.get("receptor_pdb") or src_dict.get("receptor_path"))
                )
                if not rp.is_absolute():
                    rp = (base_dir / rp).resolve()
                if rp.is_file():
                    receptor_path = rp

        _collect_metrics(rep, rf.parent)

        if isinstance(engines_raw, list):
            for eng_data in engines_raw:
                if not isinstance(eng_data, dict):
                    continue
                eng_name = str(
                    eng_data.get("engine") or eng_data.get("name") or "unknown"
                )
                st = str(eng_data.get("status", "ok")).lower()
                if st in {"failed", "error", "timeout"}:
                    engines_failed.append(eng_name)
                else:
                    engines_ok.append(eng_name)
                    _collect_metrics(eng_data, rf.parent)
        elif isinstance(engines_raw, dict):
            for eng_name, eng_data in engines_raw.items():
                if not isinstance(eng_data, dict):
                    continue
                st = str(eng_data.get("status", "ok")).lower()
                if st in {"failed", "error", "timeout"}:
                    engines_failed.append(str(eng_name))
                else:
                    engines_ok.append(str(eng_name))
                    _collect_metrics(eng_data, rf.parent)

        if isinstance(samples_raw, list):
            for sample in samples_raw:
                if not isinstance(sample, dict):
                    continue
                _collect_metrics(sample, rf.parent)
                s_eng = str(sample.get("engine") or "").strip()
                if s_eng and s_eng not in engines_ok and s_eng not in engines_failed:
                    engines_ok.append(s_eng)

        top_status = str(rep.get("status") or "").lower()
        if top_status in {"failed", "error"} and not engines_failed:
            engines_failed.append("report_failed")

        best_y = min(aff_y_vals) if aff_y_vals else None
        cofold_pic50 = round(6.0 - best_y, 3) if best_y is not None else None
        cofold_aff_prob = round(max(aff_prob_vals), 4) if aff_prob_vals else None
        cofold_iptm = round(max(iptm_vals), 4) if iptm_vals else None
        cofold_ipsae = round(max(ipsae_vals), 4) if ipsae_vals else None

        ref_smi = ref_smi_by_id.get(mol_id) or None
        consensus_rmsd = _compute_consensus_rmsd(struct_paths, ref_smiles=ref_smi)

        ik27_preserved: bool | None = None
        pb_pass: bool | None = None
        if struct_paths:
            primary_p = struct_paths[0]
            _ca, lig_mol, rec_pdb_lines = _extract_complex_and_ligand(
                primary_p, ref_smiles=ref_smi
            )
            if lig_mol is not None:
                try:
                    pose_ik27 = Chem.MolToInchiKey(Chem.RemoveHs(lig_mol))
                    expected_ik27 = ref_ik27_by_id.get(mol_id)
                    if expected_ik27 and pose_ik27:
                        ik27_preserved = pose_ik27 == expected_ik27
                except Exception:
                    pass
            if run_posebusters and lig_mol is not None:
                try:
                    from posebusters import PoseBusters

                    with tempfile.TemporaryDirectory(prefix="funnelkit_pb_") as pb_tmp:
                        if primary_p.suffix.lower() == ".sdf":
                            lig_sdf_for_pb = primary_p
                            rec_for_pb = receptor_path
                        else:
                            lig_sdf_for_pb = Path(pb_tmp) / "lig.sdf"
                            w = Chem.SDWriter(str(lig_sdf_for_pb))
                            w.write(lig_mol)
                            w.close()
                            if receptor_path is not None:
                                rec_for_pb = receptor_path
                            elif rec_pdb_lines:
                                rec_for_pb = Path(pb_tmp) / "rec.pdb"
                                rec_for_pb.write_text(
                                    "\n".join(rec_pdb_lines) + "\nEND\n",
                                    encoding="utf-8",
                                )
                            else:
                                rec_for_pb = None
                        mode = "dock" if rec_for_pb is not None else "mol"
                        buster = PoseBusters(config=mode)
                        res_df = (
                            buster.bust([str(lig_sdf_for_pb)], None, str(rec_for_pb))
                            if mode == "dock"
                            else buster.bust([str(lig_sdf_for_pb)])
                        )
                        bool_cols = [
                            c for c in res_df.columns if res_df[c].dtype == bool
                        ]
                        pb_pass = (
                            bool(res_df[bool_cols].all(axis=1).iloc[0])
                            if bool_cols and len(res_df) > 0
                            else None
                        )
                except Exception:
                    pb_pass = None

        if ik27_preserved is False:
            degraded_reasons.append(f"{mol_id}:structure_mismatch")
            continue
        if engines_failed:
            degraded_reasons.append(f"{mol_id}:failed_engines={engines_failed}")

        primary_struct = str(struct_paths[0]) if struct_paths else None
        if primary_struct:
            burette_files.append(
                {
                    "mol_idx": mol_id,
                    "path": primary_struct,
                    "cofold_pic50": cofold_pic50,
                    "cofold_iptm": cofold_iptm,
                }
            )

        parsed_by_id[mol_id] = {
            "cofold_status": "failed"
            if (not engines_ok and engines_failed)
            else ("partial" if engines_failed else "ok"),
            "cofold_engines_ok": ";".join(engines_ok),
            "cofold_engines_failed": ";".join(engines_failed),
            "cofold_affinity_y": round(best_y, 4) if best_y is not None else None,
            "cofold_pic50": cofold_pic50,
            "cofold_affinity_prob": cofold_aff_prob,
            "cofold_iptm": cofold_iptm,
            "cofold_ipsae": cofold_ipsae,
            "cofold_consensus_rmsd": consensus_rmsd,
            "cofold_inchikey27_preserved": ik27_preserved,
            "cofold_posebusters_pass": pb_pass,
            "cofold_structure_path": primary_struct,
        }

    for fid in batch_failed_ids:
        if fid and fid not in parsed_by_id:
            degraded_reasons.append(f"{fid}:batch_status_failed")
            parsed_by_id[fid] = {
                "cofold_status": "failed",
                "cofold_engines_ok": "",
                "cofold_engines_failed": "all",
                "cofold_affinity_y": None,
                "cofold_pic50": None,
                "cofold_affinity_prob": None,
                "cofold_iptm": None,
                "cofold_ipsae": None,
                "cofold_consensus_rmsd": None,
                "cofold_inchikey27_preserved": None,
                "cofold_posebusters_pass": None,
                "cofold_structure_path": None,
            }

    out = df.copy()
    cols = (
        "cofold_status",
        "cofold_engines_ok",
        "cofold_engines_failed",
        "cofold_affinity_y",
        "cofold_pic50",
        "cofold_affinity_prob",
        "cofold_iptm",
        "cofold_ipsae",
        "cofold_consensus_rmsd",
        "cofold_inchikey27_preserved",
        "cofold_posebusters_pass",
        "cofold_structure_path",
    )
    _merge_results(out, cols, parsed_by_id)

    cofold_le: list[float | None] = []
    cofold_lle: list[float | None] = []
    for _, row in out.iterrows():
        pic = row.get("cofold_pic50")
        if pd.isna(pic):
            cofold_le.append(None)
            cofold_lle.append(None)
            continue
        pic_f = float(pic)
        hac = row.get("n_heavy_atoms")
        le_v = (
            round(1.37 * pic_f / float(hac), 3)
            if pd.notna(hac) and float(hac) > 0
            else None
        )
        lip = (
            row.get("admet_logd74")
            if pd.notna(row.get("admet_logd74"))
            else (
                row.get("est_logd74")
                if pd.notna(row.get("est_logd74"))
                else row.get("clogp")
            )
        )
        lle_v = round(pic_f - float(lip), 3) if pd.notna(lip) else None
        cofold_le.append(le_v)
        cofold_lle.append(lle_v)
    out["cofold_le"] = cofold_le
    out["cofold_lle"] = cofold_lle

    saved = (
        _save_registry(src_path, out)
        if parsed_by_id
        else {"registry_csv": str(src_path)}
    )
    burette_json = src_path.parent / "burette_structures.json"
    burette_files.sort(
        key=lambda x: (x["cofold_pic50"] is not None, x["cofold_pic50"] or -999.0),
        reverse=True,
    )
    burette_json.write_text(
        json.dumps({"structures": burette_files}, indent=2) + "\n", encoding="utf-8"
    )

    exit_code = 2 if (degraded_reasons or not parsed_by_id) else 0
    summary = {
        "tool": "cofoldkit",
        "status": "degraded" if exit_code != 0 else "ok",
        "exit_code": exit_code,
        "reports_found": len(report_files),
        "ingested_count": len(parsed_by_id),
        "degraded_reasons": degraded_reasons,
        "burette_structures_json": str(burette_json),
        **saved,
    }
    (src_path.parent / "cofoldkit_ingest.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return exit_code, summary


def export_for_retrokit(
    source_path: str | Path,
    out_dir: str | Path,
    *,
    top_n: int = 30,
    include_in_stock: bool = False,
    engine: str = "retrochimera",
    stocks: list[str] | None = None,
    cro_inventory_smiles: list[str] | None = None,
    max_transforms: int = 6,
    time_limit: int = 120,
) -> dict[str, Any]:
    """Export non-in-stock finalists into valid RetrosynthesisSpec YAML files with SPPS bypass and RLT chelator stripping."""
    src_path, df = _load_registry(source_path)
    pool = (
        df[df["survived"].astype(bool)].copy()
        if "survived" in df.columns
        else df.copy()
    )
    if "composite_score" in pool.columns:
        pool = pool.sort_values("composite_score", ascending=False, na_position="last")
    if top_n > 0:
        pool = pool.head(top_n)

    out_p = Path(out_dir).expanduser().resolve()
    specs_dir = out_p / "specs"
    specs_dir.mkdir(parents=True, exist_ok=True)

    names = _export_names(pool)
    if any(specs_dir.glob("*.yaml")):
        raise FileExistsError(
            "Choose a fresh export directory; existing jobs would be mixed."
        )
    spec_files: list[str] = []
    spps_rows: list[dict[str, Any]] = []
    in_stock_skipped: list[str] = []
    rlt_stripped_notes: list[dict[str, Any]] = []

    for _, row in pool.iterrows():
        mid = str(row.get("mol_idx", ""))
        smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
        if not smi:
            continue
        mod = str(row.get("modality") or "small_molecule").lower()
        in_stock_exact = (
            bool(row.get("in_stock_exact", False))
            if pd.notna(row.get("in_stock_exact"))
            else False
        )
        pep_len = (
            int(row.get("peptide_chain_length") or 0)
            if pd.notna(row.get("peptide_chain_length"))
            else 0
        )

        if in_stock_exact and not include_in_stock:
            in_stock_skipped.append(mid)
            continue
        if mod == "peptide":
            spps_rows.append(
                {
                    "mol_idx": mid,
                    "smiles": smi,
                    "vector_smiles": smi,
                    "route": "SPPS",
                    "note": "Bypassed small-molecule CASP; route directly to SPPS.",
                }
            )
            continue

        target_smi = smi
        extra_opts: dict[str, Any] = {}
        if mod in {"rlt_chelator", "rlt-chelator", "organometallic"}:
            vec_smi, note = strip_rlt_chelator_to_vector(smi)
            target_smi = vec_smi
            extra_opts["rlt_chelator_conjugation_note"] = note
            rlt_stripped_notes.append(
                {"mol_idx": mid, "vector_smiles": vec_smi, "note": note}
            )
            vec_mol = Chem.MolFromSmiles(vec_smi) if vec_smi else None
            vec_mod = detect_modality(vec_mol) if vec_mol is not None else None
            if pep_len >= 3 or (
                vec_mod is not None
                and (
                    vec_mod.peptide_chain_length >= 3
                    or vec_mod.primary_modality == "peptide"
                )
            ):
                spps_rows.append(
                    {
                        "mol_idx": mid,
                        "smiles": smi,
                        "vector_smiles": vec_smi,
                        "route": "SPPS + late-stage chelator conjugation",
                        "note": f"Peptide RLT conjugate bypassed small-molecule CASP ({note}).",
                    }
                )
                continue

        if (
            mod == "covalent"
            and pd.notna(row.get("warhead_matched"))
            and str(row.get("warhead_matched")).strip()
        ):
            extra_opts["covalent_strategy"] = (
                f"install_{row['warhead_matched']}_warhead_late_stage"
            )

        spec = {
            "name": mid,
            "smiles": target_smi,
            "engine": engine,
            "max_transforms": int(max_transforms),
            "time_limit": int(time_limit),
            "stocks": list(stocks or ["bld", "public_catalogues"]),
            "inventory_smiles": list(cro_inventory_smiles or []),
            "solved_only": True,
            "fallback_engines": ["aizynthfinder"] if engine == "retrochimera" else [],
            "replan_unsupported": True,
            "max_replan_rounds": 2,
            "options": extra_opts,
        }
        safe_name = names[mid]
        spec_path = specs_dir / f"{safe_name}.yaml"
        spec_path.write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
        spec_files.append(str(spec_path))

    spps_csv: Path | None = None
    if spps_rows:
        spps_csv = out_p / "spps_candidates.csv"
        pd.DataFrame(spps_rows).to_csv(spps_csv, index=False)

    with (out_p / "targets.tsv").open("w", encoding="utf-8") as stream:
        for spec_file in spec_files:
            spec_path = Path(spec_file)
            target = yaml.safe_load(spec_path.read_text(encoding="utf-8"))["smiles"]
            stream.write(f"{spec_path.stem}\t{target}\n")
    batch_script = out_p / "run_retrokit_cluster.sh"
    script_lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        "# GUARD: RetroKit Docker CASP requires internal cluster GPU/CPU hosts (gauss/kolmogorov/lobachevsky/drug).",
        f"# FORBIDDEN POOLS (no Docker / internal registry): {', '.join(FORBIDDEN_DOCKER_POOLS)}",
        'if [[ "${FLEET_POOL:-}" =~ ^(molab|colab|kaggle)$ ]]; then',
        "  echo 'ERROR: RetroKit Docker CASP cannot run on molab/colab/kaggle pools.' >&2",
        "  exit 1",
        "fi",
        'RETROKIT_BIN="${RETROKIT_BIN:-retrokit}"',
        'PRECEDENTS_DB="${RETROKIT_PRECEDENTS_DB:?Set RETROKIT_PRECEDENTS_DB}"',
        'CHECK_IMAGE="${RETROKIT_CHECK_IMAGE:?Set RETROKIT_CHECK_IMAGE}"',
        'BASE="$(cd "$(dirname "$0")" && pwd)"',
        "while IFS=$'\\t' read -r name target; do",
        '  target_dir="$BASE/reports/$name"',
        '  test -s "$target_dir/routes.json" || { echo "Supply external planner routes for $name" >&2; exit 1; }',
        '  "$RETROKIT_BIN" postprocess --routes "$target_dir/routes.json" --precedents "$PRECEDENTS_DB" --output "$target_dir/routes_checked.json"',
        '  "$RETROKIT_BIN" check --routes "$target_dir/routes_checked.json" --image "$CHECK_IMAGE"',
        '  "$RETROKIT_BIN" report --routes "$target_dir/routes_checked.json" --target "$target" --output "$target_dir/report.json"',
        'done < "$BASE/targets.tsv"',
    ]
    batch_script.write_text("\n".join(script_lines) + "\n", encoding="utf-8")
    try:
        batch_script.chmod(0o755)
    except OSError:
        pass

    manifest = {
        "target_tool": "retrokit",
        "source_registry": str(src_path),
        "external_planner_required": True,
        "casp_specs_exported": len(spec_files),
        "spps_bypassed_count": len(spps_rows),
        "in_stock_skipped_count": len(in_stock_skipped),
        "rlt_vectors_stripped": rlt_stripped_notes,
        "forbidden_compute_pools": list(FORBIDDEN_DOCKER_POOLS),
        "artifacts": {
            "specs_dir": str(specs_dir),
            "spec_files": spec_files,
            "spps_csv": str(spps_csv) if spps_csv else None,
            "cluster_script": str(batch_script),
        },
    }
    (out_p / "retrokit_export_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def ingest_retrokit(
    source_path: str | Path,
    retrokit_path: str | Path,
) -> tuple[int, dict[str, Any]]:
    """Ingest retrokit-report-v1 JSON file(s) with hard silent-failure audit for empty round_trip or unscored evidence."""
    src_path, df = _load_registry(source_path)
    rk_p = Path(retrokit_path).expanduser().resolve()
    if not rk_p.exists():
        raise FileNotFoundError(f"RetroKit report path not found: {rk_p}")

    report_files = [rk_p] if rk_p.is_file() else sorted(rk_p.rglob("*.json"))
    mol_id_set = set(df["mol_idx"].astype(str))
    targets: dict[str, set[str]] = {}
    for _, row in df.iterrows():
        mid = str(row["mol_idx"])
        smi = row.get("smiles_std")
        if pd.isna(smi) or not smi:
            continue
        options = [str(smi)]
        if str(row.get("modality")).lower() in {
            "rlt_chelator",
            "rlt-chelator",
            "organometallic",
        }:
            vector, _ = strip_rlt_chelator_to_vector(str(smi))
            if vector:
                options.append(vector)
        for option in options:
            mol = Chem.MolFromSmiles(option)
            if mol is not None:
                targets.setdefault(Chem.MolToSmiles(mol), set()).add(mid)

    parsed_by_id: dict[str, dict[str, Any]] = {}
    silent_failures: list[dict[str, Any]] = []
    reports_loaded = 0

    for rf in report_files:
        try:
            doc = json.loads(rf.read_text(encoding="utf-8"))
        except Exception:
            continue
        if (
            not isinstance(doc, dict)
            or doc.get("schema_version") != "retrokit-report-v1"
        ):
            continue
        reports_loaded += 1
        summary = doc.get("summary") or {}
        target_smi = doc.get("target_smiles")
        params = doc.get("parameters")
        name = params.get("name") if isinstance(params, dict) else None
        target = (
            Chem.MolFromSmiles(target_smi)
            if isinstance(target_smi, str) and target_smi
            else None
        )
        matches = (
            targets.get(Chem.MolToSmiles(target), set())
            if target is not None
            else set()
        )
        hints = {token for token in (rf.stem, rf.parent.name) if token in mol_id_set}
        if name is not None:
            hints.add(str(name))
        candidates = matches & hints if hints else matches
        if len(hints) > 1 or len(candidates) != 1:
            silent_failures.append(
                {
                    "report": str(rf),
                    "issues": ["missing_ambiguous_or_conflicting_target"],
                }
            )
            continue
        mol_id = next(iter(candidates))
        if mol_id in parsed_by_id:
            silent_failures.append({"report": str(rf), "issues": ["duplicate_report"]})
            continue

        routes_total = int(summary.get("routes_total", 0) or 0)
        routes_solved = int(summary.get("routes_solved", 0) or 0)
        evidence = summary.get("evidence") or {}
        round_trip = summary.get("round_trip") or {}

        target_failures: list[str] = []
        if routes_total > 0:
            if not round_trip:
                target_failures.append(
                    "silent_failure:empty_round_trip_check_likely_swallowed_docker_error"
                )
            ev_keys = {str(k).lower() for k, v in evidence.items() if (v or 0) > 0}
            if not ev_keys or ev_keys == {"unscored"}:
                target_failures.append(
                    "silent_failure:evidence_unscored_precedents_db_omitted"
                )

        if target_failures:
            silent_failures.append(
                {"mol_idx": mol_id, "report": str(rf), "issues": target_failures}
            )

        rt_pass_count = sum(
            int(v)
            for k, v in round_trip.items()
            if str(k).lower()
            in {"pass", "passed", "ok", "exact", "verified", "confirmed"}
        )
        rt_total = sum(int(v) for v in round_trip.values())
        parsed_by_id[mol_id] = {
            "retro_status": "degraded"
            if target_failures
            else ("solved" if routes_solved > 0 else "unsolved"),
            "retro_routes_total": routes_total,
            "retro_routes_solved": routes_solved,
            "retro_best_lls": summary.get("best_lls"),
            "retro_min_steps": summary.get("min_steps"),
            "retro_min_material_ppg_usd": summary.get("min_material_ppg_usd"),
            "retro_evidence_json": json.dumps(evidence, sort_keys=True),
            "retro_round_trip_json": json.dumps(round_trip, sort_keys=True),
            "retro_round_trip_pass_rate": round(rt_pass_count / rt_total, 4)
            if rt_total > 0
            else None,
            "retro_audit_issues": "; ".join(target_failures),
        }

    out = df.copy()
    cols = (
        "retro_status",
        "retro_routes_total",
        "retro_routes_solved",
        "retro_best_lls",
        "retro_min_steps",
        "retro_min_material_ppg_usd",
        "retro_evidence_json",
        "retro_round_trip_json",
        "retro_round_trip_pass_rate",
        "retro_audit_issues",
    )
    _merge_results(out, cols, parsed_by_id)

    saved = (
        _save_registry(src_path, out)
        if parsed_by_id
        else {"registry_csv": str(src_path)}
    )
    exit_code = 2 if (silent_failures or not parsed_by_id) else 0
    report_summary = {
        "tool": "retrokit",
        "status": "degraded" if exit_code != 0 else "ok",
        "exit_code": exit_code,
        "reports_loaded": reports_loaded,
        "ingested_count": len(parsed_by_id),
        "silent_failures": silent_failures,
        **saved,
    }
    (src_path.parent / "retrokit_ingest.json").write_text(
        json.dumps(report_summary, indent=2) + "\n", encoding="utf-8"
    )
    return exit_code, report_summary
