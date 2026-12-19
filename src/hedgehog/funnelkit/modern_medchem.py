"""Modern medchem motif matcher and set-level RL saturation metrics (LigandPro/modern-medchem)."""

from __future__ import annotations

import json
from collections import defaultdict
from dataclasses import dataclass
from importlib import resources
from typing import Any

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


@dataclass(frozen=True)
class ModernMotif:
    id: str
    label: str
    family: str
    role: str
    smarts: str
    reward_eligible: bool
    pattern: Chem.Mol


_COMPILED_PANEL: tuple[str, list[ModernMotif]] | None = None


def load_modern_medchem_panel() -> tuple[str, list[ModernMotif]]:
    """Load and compile the bundled 59-motif panel (38 design / 28 families, 12 context, 9 exclude)."""
    global _COMPILED_PANEL
    if _COMPILED_PANEL is None:
        raw = (
            resources.files("hedgehog.funnelkit") / "data/modern_medchem_motifs.json"
        ).read_text(encoding="utf-8")
        payload = json.loads(raw)
        version = str(payload.get("version", "broad-v1"))
        motifs: list[ModernMotif] = []
        for item in payload.get("motifs", []):
            pat = Chem.MolFromSmarts(item["smarts"])
            if pat is None:
                continue
            motifs.append(
                ModernMotif(
                    id=item["id"],
                    label=item.get("label", item["id"]),
                    family=item["family"],
                    role=item["role"],
                    smarts=item["smarts"],
                    reward_eligible=bool(item.get("reward_eligible", False)),
                    pattern=pat,
                )
            )
        _COMPILED_PANEL = (version, motifs)
    return _COMPILED_PANEL


def compute_topology_key(mol: Chem.Mol | None) -> str:
    """Compute stereochemistry-invariant Murcko/ring topology key (acyclic molecules share one key)."""
    if mol is None:
        return "INVALID"
    try:
        bare = Chem.Mol(mol)
        Chem.RemoveStereochemistry(bare)
        scaf = MurckoScaffold.GetScaffoldForMol(bare)
        if scaf is None or scaf.GetNumHeavyAtoms() == 0:
            return "ACYCLIC"
        generic = MurckoScaffold.MakeScaffoldGeneric(scaf)
        return Chem.MolToSmiles(generic, isomericSmiles=False, canonical=True)
    except Exception:
        return "ACYCLIC"


def evaluate_modern_motifs(mol: Chem.Mol | None) -> dict[str, Any]:
    """Match one molecule against the 59-motif modern-medchem broad panel."""
    version, motifs = load_modern_medchem_panel()
    if mol is None:
        return {
            "panel_version": version,
            "design_motifs": [],
            "design_families": [],
            "context_motifs": [],
            "exclude_motifs": [],
            "modern_motif_count": 0,
            "topology_key": "INVALID",
        }

    design_motifs: list[str] = []
    design_families: list[str] = []
    context_motifs: list[str] = []
    exclude_motifs: list[str] = []
    seen_families: set[str] = set()

    for motif in motifs:
        if not mol.HasSubstructMatch(motif.pattern):
            continue
        if motif.role == "design":
            design_motifs.append(motif.id)
            if motif.family not in seen_families:
                seen_families.add(motif.family)
                design_families.append(motif.family)
        elif motif.role == "context_only":
            context_motifs.append(motif.id)
        elif motif.role == "exclude":
            exclude_motifs.append(motif.id)

    return {
        "panel_version": version,
        "design_motifs": design_motifs,
        "design_families": design_families,
        "context_motifs": context_motifs,
        "exclude_motifs": exclude_motifs,
        "modern_motif_count": len(design_motifs),
        "topology_key": compute_topology_key(mol),
    }


def summarize_modern_coverage(
    records: list[dict[str, Any]],
    total_attempts: int,
    min_attempt_fraction: float = 0.005,
    min_topologies_per_family: int = 3,
) -> dict[str, Any]:
    """Compute set-level modern-medchem coverage and RL topology saturation metrics."""
    version, motifs = load_modern_medchem_panel()
    all_design_families = sorted({m.family for m in motifs if m.role == "design"})
    denom = max(1, int(total_attempts))

    family_counts: dict[str, int] = defaultdict(int)
    family_topologies: dict[str, set[str]] = defaultdict(set)
    molecules_with_design_motif = 0

    for rec in records:
        fams = rec.get("design_families") or []
        topo = str(rec.get("topology_key") or "ACYCLIC")
        if fams:
            molecules_with_design_motif += 1
        for fam in fams:
            family_counts[fam] += 1
            family_topologies[fam].add(topo)

    covered_families: list[str] = []
    saturated_families: list[str] = []
    per_family: dict[str, dict[str, Any]] = {}
    for fam in all_design_families:
        count = family_counts.get(fam, 0)
        n_topos = len(family_topologies.get(fam, set()))
        frac = count / denom
        meets_coverage = (
            frac >= min_attempt_fraction and n_topos >= min_topologies_per_family
        )
        if meets_coverage:
            covered_families.append(fam)
        if count >= 5 and n_topos <= 1:
            saturated_families.append(fam)
        if count > 0:
            per_family[fam] = {
                "count": count,
                "attempt_fraction": round(frac, 5),
                "distinct_topologies": n_topos,
                "meets_coverage_gate": meets_coverage,
            }

    return {
        "panel_version": version,
        "total_design_families": len(all_design_families),
        "active_design_families": len(per_family),
        "covered_design_families": len(covered_families),
        "covered_family_names": covered_families,
        "rl_saturated_families": saturated_families,
        "molecules_with_design_motif": molecules_with_design_motif,
        "design_motif_fraction": round(molecules_with_design_motif / denom, 5),
        "per_family": per_family,
    }
