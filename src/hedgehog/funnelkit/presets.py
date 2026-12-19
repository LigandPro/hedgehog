"""Preset catalog for FunnelKit built cleanly on top of the 5-axis FilterPolicy engine."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from hedgehog.funnelkit.policy import (
    FilterPolicy,
    build_policy,
    infer_batch_modality,
    load_policy_toml,
)

# Backward-compatible alias so callers importing FunnelPreset continue working seamlessly.
FunnelPreset = FilterPolicy

PRESETS: dict[str, FilterPolicy] = {
    "hit-triage": build_policy(
        name="hit-triage",
        description=(
            "Early-discovery virtual-library triage: hard-rejects chemical instability, protecting groups, "
            "Bredt violations, unseen ChEMBL rings, direct electrophiles, and assay-relevant PAINS while "
            "keeping reactive metabolites and developability risks in soft ranking/counterscreens (no brittle MW/QED cuts)."
        ),
        modality="small-molecule",
        route="oral",
        stage="virtual-screen",
        assay="unknown",
        selection_reason="Named preset hit-triage (small-molecule / oral / virtual-screen).",
    ),
    "hts-triage": build_policy(
        name="hts-triage",
        description=(
            "Experimental HTS hit triage: hard-rejects only chemical instability, protecting groups, and Bredt violations "
            "while converting PAINS, aggregation, electrophiles, and reactive metabolites into counterscreen checklists "
            "so real experimental hits are never blindly deleted."
        ),
        modality="small-molecule",
        route="oral",
        stage="hts-hit-triage",
        assay="unknown",
        selection_reason="Named preset hts-triage (small-molecule / oral / hts-hit-triage; real hits preserved with counterscreens).",
    ),
    "lead-opt": build_policy(
        name="lead-opt",
        description=(
            "Lead optimization: strict genotoxicity/instability/electrophile gates and tight stereochemistry "
            "(undefined<=1), without brittle hard MW<=500 or QED>=0.35 cutoffs; optimizes PFI, LLE, and QED in ranking."
        ),
        modality="small-molecule",
        route="oral",
        stage="lead-opt",
        assay="unknown",
        selection_reason="Named preset lead-opt (small-molecule / oral / lead-opt; no hard MW/QED cuts).",
    ),
    "fragment-ro3": build_policy(
        name="fragment-ro3",
        description=(
            "Rule-of-3 fragment library triage (MW<=300, HBD<=3, RotB<=4) with strict instability and "
            "electrophile hygiene suitable for biophysical fragment screening."
        ),
        modality="fragment",
        route="oral",
        stage="virtual-screen",
        assay="unknown",
        selection_reason="Named preset fragment-ro3 (fragment / oral / virtual-screen).",
    ),
    "covalent": build_policy(
        name="covalent",
        description=(
            "Covalent inhibitor triage with single-warhead masking (masks strictly ONE target warhead, "
            "still blocking any second extraneous electrophile and assay-relevant PAINS)."
        ),
        modality="covalent",
        route="oral",
        stage="virtual-screen",
        assay="unknown",
        selection_reason="Named preset covalent (covalent / oral / virtual-screen).",
    ),
    "cns": build_policy(
        name="cns",
        description=(
            "CNS/BBB triage with passive-compartment bounds (HBD<=3, TPSA<=115), carboxylic-acid BBB warning, "
            "and strong ranking priority on refined CNS MPO (no brittle hard approximate cns_mpo cutoff)."
        ),
        modality="small-molecule",
        route="cns",
        stage="hit-to-lead",
        assay="unknown",
        selection_reason="Named preset cns (small-molecule / cns / hit-to-lead; CNS MPO in ranking).",
    ),
    "macrocycle-bro5": build_policy(
        name="macrocycle-bro5",
        description=(
            "Beyond-Rule-of-5 macrocycles and PROTACs (MW<=1250, TPSA<=260, IMHB chameleon scoring): "
            "PAINS, NIBR, and Lilly demerits are advisory counterscreen flags; macrocycle rings exempt from RingSystems."
        ),
        modality="macrocycle",
        route="oral",
        stage="hit-to-lead",
        assay="unknown",
        selection_reason="Named preset macrocycle-bro5 (macrocycle / oral / hit-to-lead; PAINS/NIBR advisory).",
    ),
    "peptide-rlt": build_policy(
        name="peptide-rlt",
        description=(
            "Peptides, peptidomimetics, and radiopharmaceutical chelator complexes (DOTA/NOTA/DTPA/HBED): "
            "allows metals and multi-fragment complexes, enforces formal charge conservation, and flags small-mol alerts."
        ),
        modality="rlt-chelator",
        route="iv",
        stage="hit-to-lead",
        assay="unknown",
        selection_reason="Named preset peptide-rlt (rlt-chelator / iv / hit-to-lead).",
    ),
    "gen-audit": build_policy(
        name="gen-audit",
        description=(
            "Strict generative-RL / virtual-screen audit preserving every invalid/empty row for honest denominator, "
            "enforcing ChEMBL RingSystems, Bredt, protecting groups, direct electrophiles, and assay interference."
        ),
        modality="small-molecule",
        route="oral",
        stage="generative-rl",
        assay="unknown",
        selection_reason="Named preset gen-audit (small-molecule / oral / generative-rl).",
    ),
}


PRESET_ALIASES: dict[str, str] = {
    "fragment": "fragment-ro3",
    "macrocycle": "macrocycle-bro5",
    "protac": "macrocycle-bro5",
    "peptide": "peptide-rlt",
    "rlt-chelator": "peptide-rlt",
    "rlt": "peptide-rlt",
    "small-molecule": "hit-triage",
}


def get_preset(name: str) -> FilterPolicy:
    """Look up a packaged preset by name or alias."""
    key = (name or "").strip().lower()
    key = PRESET_ALIASES.get(key, key)
    if key not in PRESETS:
        available = ", ".join(["auto", *sorted(PRESETS.keys())])
        raise KeyError(f"Unknown preset {name!r}. Available presets: {available}")
    return PRESETS[key]


def list_presets() -> list[FilterPolicy]:
    """Return all packaged presets in stable order."""
    return list(PRESETS.values())


def resolve_policy(
    *,
    preset_name: str | None = "auto",
    policy_path: str | Path | None = None,
    modality: str | None = None,
    route: str | None = None,
    stage: str | None = None,
    assay: str | None = None,
    commercial_only: bool | None = None,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    probe_smiles: list[str] | None = None,
) -> FilterPolicy:
    """Resolve an effective 5-axis FilterPolicy from policy.toml, preset (or auto), and composable CLI axes."""
    if policy_path is not None:
        base = load_policy_toml(policy_path)
    elif preset_name and preset_name.strip().lower() != "auto":
        base = get_preset(preset_name)
    else:
        inferred_mod, inferred_warheads, auto_reason = infer_batch_modality(
            probe_smiles or []
        )
        chosen_mod = modality or inferred_mod
        chosen_stage = stage or "virtual-screen"
        chosen_route = route or (
            "iv" if chosen_mod in {"peptide", "rlt-chelator"} else "oral"
        )
        chosen_assay = assay or "unknown"
        chosen_warheads = list(allow_warheads) if allow_warheads else inferred_warheads
        return build_policy(
            name=f"auto:{chosen_mod}/{chosen_route}/{chosen_stage}",
            modality=chosen_mod,
            route=chosen_route,
            stage=chosen_stage,
            assay=chosen_assay,
            commercial_only=True if commercial_only is None else commercial_only,
            allow_warheads=chosen_warheads,
            exempt_smarts=exempt_smarts,
            selection_reason=auto_reason,
        )

    # Apply composable axis overrides on top of a named preset or policy.toml
    structural_override = any(x is not None for x in (modality, route, stage, assay))
    meta_override = (
        commercial_only is not None or bool(allow_warheads) or bool(exempt_smarts)
    )
    if not structural_override and not meta_override:
        return base

    eff_warheads = tuple(allow_warheads) if allow_warheads else base.allow_warheads
    eff_exempt = (
        tuple(dict.fromkeys((*base.exempt_smarts, *exempt_smarts)))
        if exempt_smarts
        else base.exempt_smarts
    )
    eff_comm = (
        base.commercial_only if commercial_only is None else bool(commercial_only)
    )

    if not structural_override:
        return replace(
            base,
            commercial_only=eff_comm,
            allow_warheads=eff_warheads,
            exempt_smarts=eff_exempt,
        )

    eff_mod = modality or base.modality
    eff_route = route or base.route
    eff_stage = stage or base.stage
    eff_assay = assay or base.assay
    override_desc = ", ".join(
        f"{k}={v}"
        for k, v in (
            ("modality", modality),
            ("route", route),
            ("stage", stage),
            ("assay", assay),
            ("allow_warheads", allow_warheads),
            ("exempt_smarts", exempt_smarts),
        )
        if v
    )
    rebuilt = build_policy(
        modality=eff_mod,
        route=eff_route,
        stage=eff_stage,
        assay=eff_assay,
        commercial_only=eff_comm,
        allow_warheads=eff_warheads,
        exempt_smarts=eff_exempt,
        name=f"{base.name}+{override_desc}" if override_desc else base.name,
        selection_reason=f"Base {base.name} with CLI overrides ({override_desc}).",
    )
    if policy_path is not None:
        rebuilt = replace(
            rebuilt,
            lilly_demerit_cutoff=base.lilly_demerit_cutoff
            if stage is None
            else rebuilt.lilly_demerit_cutoff,
            max_undefined_stereo=base.max_undefined_stereo
            if modality is None and stage is None
            else rebuilt.max_undefined_stereo,
            descriptor_bounds=base.descriptor_bounds
            if modality is None and route is None
            else rebuilt.descriptor_bounds,
            ranking_weights=base.ranking_weights
            if modality is None and route is None and stage is None
            else rebuilt.ranking_weights,
        )
    return rebuilt
