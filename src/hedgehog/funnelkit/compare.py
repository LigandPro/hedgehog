"""Multi-policy comparison engine (lenient vs standard vs strict) with actives loss, diversity, and downstream cost."""

from __future__ import annotations

import json
from collections import Counter
from dataclasses import replace
from pathlib import Path
from typing import Any

import pandas as pd

from hedgehog.funnelkit import __version__
from hedgehog.funnelkit.alerts import evaluate_dual_track_alerts, highest_evidence_tier
from hedgehog.funnelkit.cro import evaluate_cro_red_flags
from hedgehog.funnelkit.engine import (
    _collect_tiered_risk_flags,
    _compute_composite_score,
    _evaluate_record_gates,
    _load_approved_drugs_reference,
    load_input_records,
    standardize_molecule,
)
from hedgehog.funnelkit.identity import validate_ids
from hedgehog.funnelkit.lilly_compat import resolve_lilly_backend
from hedgehog.funnelkit.medchem_scores import compute_physichem_and_medchem_scores
from hedgehog.funnelkit.modality import detect_modality
from hedgehog.funnelkit.modern_medchem import evaluate_modern_motifs
from hedgehog.funnelkit.policy import (
    FilterPolicy,
    build_policy,
    infer_batch_modality,
    load_policy_toml,
)
from hedgehog.funnelkit.selection import (
    assign_clusters_and_novelty,
    compute_strategy_scores,
    select_strategy_shortlist,
)
from hedgehog.funnelkit.settings import FunnelKitSettings, load_settings
from hedgehog.funnelkit.stock import (
    StockCatalogIndex,
    classify_procurement_status,
    compute_inchikeys,
)

DEFAULT_COFOLD_GPU_HOURS_PER_LIGAND = 0.05
DEFAULT_COST_IN_STOCK_USD = 50.0
DEFAULT_COST_CORE_STOCK_USD = 450.0
DEFAULT_COST_CUSTOM_SYNTH_USD = 2500.0


def build_policy_trio(
    *,
    modality: str = "small-molecule",
    route: str = "oral",
    assay: str = "unknown",
    commercial_only: bool = True,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    custom_policy_path: str | Path | None = None,
) -> list[tuple[str, FilterPolicy]]:
    """Construct matched lenient, standard, and strict policies for one chemical context."""
    lenient_base = build_policy(
        modality=modality,
        route=route,
        stage="hts-hit-triage",
        assay=assay,
        commercial_only=commercial_only,
        allow_warheads=allow_warheads,
        exempt_smarts=exempt_smarts,
        name=f"lenient:{modality}/{route}",
        description="Lenient triage: enforces chemical invariants and Bredt/MolGraph; keeps RingSystems, protecting groups, PAINS, and electrophiles as advisory flags.",
        selection_reason="Policy comparison tier: lenient (maximum active retention).",
    )
    lenient = replace(
        lenient_base,
        enforce_ring_systems=False,
        enforce_protecting_groups=False,
        max_undefined_stereo=4,
        lilly_demerit_cutoff=220,
        family_modes={
            **lenient_base.family_modes,
            "assay_interference": "flag_counterscreen",
            "direct_electrophile": "flag_counterscreen",
            "bioactivation_genotox": "flag_counterscreen",
            "developability_risk": "flag_counterscreen",
        },
    )

    standard = build_policy(
        modality=modality,
        route=route,
        stage="virtual-screen",
        assay=assay,
        commercial_only=commercial_only,
        allow_warheads=allow_warheads,
        exempt_smarts=exempt_smarts,
        name=f"standard:{modality}/{route}",
        description="Standard virtual-screen policy: enforces instability, RingSystems, protecting groups, assay-relevant interference, and direct electrophiles; soft-penalizes bioactivation.",
        selection_reason="Policy comparison tier: standard (balanced triage).",
    )

    strict_base = build_policy(
        modality=modality,
        route=route,
        stage="lead-opt",
        assay=assay,
        commercial_only=commercial_only,
        allow_warheads=allow_warheads,
        exempt_smarts=exempt_smarts,
        name=f"strict:{modality}/{route}",
        description="Strict lead-opt policy: adds StrictGenotox hard gate, Lilly<=100, assay interference rejection, and undefined_stereo<=1.",
        selection_reason="Policy comparison tier: strict (high-purity lead optimization).",
    )
    strict = replace(
        strict_base,
        family_modes={
            **strict_base.family_modes,
            "assay_interference": (
                "flag_counterscreen"
                if assay.lower() in {"spr", "dsf", "xray"}
                or modality in {"macrocycle", "protac", "peptide", "rlt-chelator"}
                else "hard_reject"
            ),
        },
    )

    trio: list[tuple[str, FilterPolicy]] = [
        ("lenient", lenient),
        ("standard", standard),
        ("strict", strict),
    ]
    if custom_policy_path:
        custom_pol = load_policy_toml(custom_policy_path)
        trio.append(("custom", custom_pol))
    return trio


def _precompute_features(
    records: list[dict[str, Any]],
    *,
    base_policy: FilterPolicy,
    eff_lilly: str,
    stock_index: StockCatalogIndex,
) -> list[dict[str, Any]]:
    """Compute RDKit standardization, descriptors, alerts, stock, and CRO once per record."""
    parsed = []
    for rec in records:
        mol, std_smi, err = standardize_molecule(
            rec["smiles_raw"],
            allow_metals=base_policy.allow_metals,
            keep_largest_fragment=base_policy.require_single_fragment,
        )
        iks = compute_inchikeys(mol)
        parsed.append((rec, mol, std_smi, err, iks))

    stock_hits = stock_index.lookup_batch([(x[4][0], x[4][1], x[4][3]) for x in parsed])
    price_hits = stock_index.lookup_prices([x[2] for x in parsed])

    cache: list[dict[str, Any]] = []
    for (rec, mol, std_smi, err, (ik, ik14, murcko_smi, murcko_ik14)), st, pr in zip(
        parsed, stock_hits, price_hits
    ):
        mod = detect_modality(mol)
        scores = compute_physichem_and_medchem_scores(
            mol, p_activity=rec.get("p_activity")
        )
        alerts = evaluate_dual_track_alerts(
            mol,
            allow_warheads=list(base_policy.allow_warheads),
            exempt_smarts=list(base_policy.exempt_smarts),
            assay=base_policy.assay,
            lilly_cutoff=base_policy.lilly_demerit_cutoff,
            lilly_backend=eff_lilly,
            include_atom_indices=False,
        )
        modern = (
            evaluate_modern_motifs(mol)
            if base_policy.compute_modern_medchem
            else {"design_motifs": [], "design_families": [], "topology_key": None}
        )
        cro = evaluate_cro_red_flags(
            mol,
            in_stock_exact=st["in_stock_exact"],
            in_stock_core=st["in_stock_core"],
        )
        cache.append(
            {
                "rec": rec,
                "mol": mol,
                "std_smi": std_smi,
                "err": err,
                "ik": ik,
                "ik14": ik14,
                "murcko_smi": murcko_smi,
                "murcko_ik14": murcko_ik14,
                "mod": mod,
                "mod_dict": mod.to_dict(),
                "scores": scores,
                "alerts": alerts,
                "modern": modern,
                "cro": cro,
                "stock": st,
                "price": pr,
            }
        )
    return cache


def _alerts_for_policy(alerts: dict[str, Any], policy: FilterPolicy) -> dict[str, Any]:
    """Re-evaluate Lilly pass flag against a policy cutoff without recomputing SMARTS."""
    eff = alerts.get("effective")
    if not eff:
        return alerts
    demerit = eff.get("lilly_demerit")
    if demerit is None:
        return alerts
    lilly_pass = int(demerit) < int(policy.lilly_demerit_cutoff)
    if lilly_pass == bool(eff.get("lilly_pass", True)):
        return alerts
    eff_copy = dict(eff)
    eff_copy["lilly_pass"] = lilly_pass
    out = dict(alerts)
    out["effective"] = eff_copy
    return out


def _evaluate_cached_against_policy(
    cache: list[dict[str, Any]],
    policy: FilterPolicy,
    *,
    deduplicate: bool = True,
    tanimoto_radius: float = 0.35,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    seen_by_model: dict[str, set[str]] = {}
    rows: list[dict[str, Any]] = []
    code_drops: Counter[str] = Counter()
    unique_kills: Counter[str] = Counter()

    for item in cache:
        rec = item["rec"]
        mol = item["mol"]
        std_smi = item["std_smi"]
        model_name = rec["model_name"]
        is_dup = False
        if deduplicate and std_smi is not None:
            seen = seen_by_model.setdefault(model_name, set())
            if std_smi in seen:
                is_dup = True
            else:
                seen.add(std_smi)

        alerts = _alerts_for_policy(item["alerts"], policy)
        survived, stage_f, code_f, reason_f, failed_rules, _ = _evaluate_record_gates(
            mol=mol,
            parse_error=item["err"],
            raw_smiles=rec["smiles_raw"],
            policy=policy,
            mod_dict=item["mod_dict"],
            scores=item["scores"],
            alerts=alerts,
            effective_bounds=policy.descriptor_bounds,
        )
        if is_dup:
            survived = False
            if stage_f is None:
                stage_f, code_f, reason_f = (
                    "stage0_dedup",
                    "duplicate_within_model",
                    "Duplicate canonical stereoisomeric SMILES within model",
                )
            failed_rules.append("duplicate_within_model")

        if not survived:
            code_drops[code_f or "unknown"] += 1
            if len(failed_rules) == 1:
                unique_kills[failed_rules[0]] += 1

        cs_flags, act_flags, put_flags = _collect_tiered_risk_flags(
            policy=policy, scores=item["scores"], alerts=alerts, cro=item["cro"]
        )
        eff_al = alerts.get("effective") or {}
        base_tc = dict(eff_al.get("tier_counts") or {})
        t1 = int(base_tc.get("specific_violation", 0))
        t2 = int(base_tc.get("validated_risk", 0)) + sum(
            1
            for f in act_flags
            if f
            in {
                "pfi_high_risk",
                "phototoxicity_risk",
                "dsc_energetic_risk",
                "herg_risk_proxy",
                "cad_phospholipidosis_risk",
            }
        )
        t3 = int(base_tc.get("putative_risk", 0)) + sum(
            1
            for f in put_flags
            if f
            in {
                "aggregation_risk",
                "herg_risk_proxy",
                "cad_phospholipidosis_risk",
                "cns_carboxylic_acid_bbb_risk",
            }
        )
        t4 = int(base_tc.get("informational_match", 0))
        st = item["stock"]
        pr = item["price"]
        in_exact = bool(st["in_stock_exact"] or (pr["offer_count"] or 0) > 0)
        in_core = bool(st["in_stock_core"])
        proc_status = classify_procurement_status(
            modality=item["mod"].primary_modality,
            in_stock_exact=in_exact,
            in_stock_core=in_core,
        )
        sc = item["scores"]
        row = {
            "mol_idx": rec["mol_idx"],
            "smiles_raw": rec["smiles_raw"],
            "smiles_std": std_smi,
            "survived": survived,
            "first_rejection_code": code_f,
            "first_rejection_reason": reason_f,
            "failed_rules": ";".join(failed_rules),
            "murcko_smiles": item["murcko_smi"],
            "mw": sc["mw"],
            "clogp": sc["clogp"],
            "est_logd74": sc["est_logd74"],
            "tpsa": sc["tpsa"],
            "fsp3": sc["fsp3"],
            "qed": sc["qed"],
            "sa_score": sc["sa_score"],
            "pfi": sc["pfi"],
            "cns_mpo": sc["cns_mpo"],
            "abbvie_mps": sc["abbvie_mps"],
            "imhb_count": sc["imhb_count"],
            "ionization_class": sc["ionization_class"],
            "cad_phospholipidosis_risk": sc["cad_phospholipidosis_risk"],
            "cad_risk_tier": sc["cad_risk_tier"],
            "herg_risk_proxy": sc["herg_risk_proxy"],
            "phototoxicity_risk": sc["phototoxicity_risk"],
            "strict_genotox_hit": eff_al.get("strict_genotox_hit", False),
            "reactive_metabolite_hit": eff_al.get("reactive_metabolite_hit", False),
            "alert_tier1_specific_count": t1,
            "alert_tier2_validated_count": t2,
            "alert_tier3_putative_count": t3,
            "alert_tier4_informational_count": t4,
            "highest_alert_tier": highest_evidence_tier(
                {
                    "specific_violation": t1,
                    "validated_risk": t2,
                    "putative_risk": t3,
                    "informational_match": t4,
                }
            ),
            "actionable_risk_flags": ";".join(act_flags),
            "putative_risk_flags": ";".join(put_flags),
            "counterscreen_flags": ";".join(cs_flags),
            "modern_motif_count": len(item["modern"].get("design_motifs") or []),
            "in_stock_exact": in_exact,
            "in_stock_core": in_core,
            "min_price_usd_per_g": pr["min_price_usd_per_g"],
            "procurement_status": proc_status,
            "cro_red_flag_count": item["cro"]["cro_red_flag_count"],
            "stereoisomer_count": item["cro"]["stereoisomer_count"],
            "stock_mitigates_complexity": item["cro"]["stock_mitigates_complexity"],
            "metal_charge_ok": item["mod"].metal_charge_ok,
        }
        row["composite_score"] = (
            _compute_composite_score(row, policy) if survived else 0.0
        )
        rows.append(row)

    df = pd.DataFrame(rows)
    surv = df[df["survived"].astype(bool)].copy()
    if not surv.empty:
        surv = assign_clusters_and_novelty(surv, tanimoto_radius=tanimoto_radius)
        surv = compute_strategy_scores(surv, route=policy.route)
    return df, {
        "survived_df": surv,
        "top_rejection_codes": [
            {"code": k, "count": v} for k, v in code_drops.most_common(10)
        ],
        "unique_kills_by_rule": [
            {"rule": k, "count": v} for k, v in unique_kills.most_common(10)
        ],
    }


def _estimate_downstream_cost(
    surv: pd.DataFrame,
    *,
    cofold_gpu_h_per_ligand: float = DEFAULT_COFOLD_GPU_HOURS_PER_LIGAND,
) -> dict[str, Any]:
    n_surv = len(surv)
    if n_surv == 0:
        return {
            "downstream_candidates": 0,
            "in_stock_count": 0,
            "core_in_stock_count": 0,
            "custom_synthesis_count": 0,
            "retrokit_casp_jobs": 0,
            "cofold_gpu_hours_est": 0.0,
            "estimated_procurement_cost_usd": 0.0,
            "actionable_counterscreen_candidates": 0,
            "putative_only_counterscreen_candidates": 0,
            "cost_model_note": "Planning heuristic ($50 stock / $450 core / $2500 custom; 0.05 GPU-h/ligand).",
        }
    in_stock = int(surv["in_stock_exact"].astype(bool).sum())
    core_stock = int(
        (
            ~surv["in_stock_exact"].astype(bool) & surv["in_stock_core"].astype(bool)
        ).sum()
    )
    custom = max(0, n_surv - in_stock - core_stock)
    est_usd = 0.0
    for _, r in surv.iterrows():
        if bool(r["in_stock_exact"]):
            price = r.get("min_price_usd_per_g")
            est_usd += (
                float(price)
                if (price is not None and pd.notna(price) and float(price) > 0)
                else DEFAULT_COST_IN_STOCK_USD
            )
        elif bool(r["in_stock_core"]):
            est_usd += DEFAULT_COST_CORE_STOCK_USD
        else:
            est_usd += DEFAULT_COST_CUSTOM_SYNTH_USD
    n_act_cs = int(
        surv["actionable_risk_flags"].fillna("").astype(str).str.strip().ne("").sum()
    )
    n_put_only = int(
        (
            surv["actionable_risk_flags"].fillna("").astype(str).str.strip().eq("")
            & surv["putative_risk_flags"].fillna("").astype(str).str.strip().ne("")
        ).sum()
    )
    return {
        "downstream_candidates": n_surv,
        "in_stock_count": in_stock,
        "core_in_stock_count": core_stock,
        "custom_synthesis_count": custom,
        "retrokit_casp_jobs": custom,
        "cofold_gpu_hours_est": round(n_surv * cofold_gpu_h_per_ligand, 2),
        "estimated_procurement_cost_usd": round(est_usd, 2),
        "actionable_counterscreen_candidates": n_act_cs,
        "putative_only_counterscreen_candidates": n_put_only,
        "cost_model_note": f"Planning heuristic (${int(DEFAULT_COST_IN_STOCK_USD)} stock / ${int(DEFAULT_COST_CORE_STOCK_USD)} core / ${int(DEFAULT_COST_CUSTOM_SYNTH_USD)} custom; {cofold_gpu_h_per_ligand} GPU-h/ligand).",
    }


def compare_policies(
    mols_path: str | Path,
    *,
    actives_path: str | Path | None = None,
    modality: str = "auto",
    route: str | None = None,
    assay: str = "unknown",
    commercial_only: bool = True,
    allow_warheads: list[str] | None = None,
    exempt_smarts: list[str] | None = None,
    custom_policy_path: str | Path | None = None,
    shortlist_n: int = 100,
    tanimoto_radius: float = 0.35,
    cofold_gpu_h_per_ligand: float = DEFAULT_COFOLD_GPU_HOURS_PER_LIGAND,
    sample_size: int | None = None,
    lilly_backend: str = "auto",
    stock_dir: str | Path | None = None,
    site_config: str | Path | None = None,
    standalone: bool = False,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Compare lenient, standard, and strict policies on one library (actives loss, diversity, downstream cost)."""
    if standalone and (stock_dir or site_config):
        raise ValueError(
            "--standalone cannot be combined with --stock-dir or --site-config."
        )
    records = load_input_records(mols_path)
    if not records:
        raise ValueError("No molecule records in input")
    validate_ids(r["mol_idx"] for r in records)
    if sample_size is not None and sample_size > 0 and len(records) > sample_size:
        records = records[:sample_size]

    chosen_mod = modality
    inferred_warheads: list[str] = []
    selection_note = ""
    if (modality or "auto").strip().lower() == "auto":
        chosen_mod, inferred_warheads, selection_note = infer_batch_modality(
            [r["smiles_raw"] for r in records]
        )
    eff_route = route or ("iv" if chosen_mod in {"peptide", "rlt-chelator"} else "oral")
    eff_warheads = list(allow_warheads) if allow_warheads else inferred_warheads

    trio = build_policy_trio(
        modality=chosen_mod,
        route=eff_route,
        assay=assay,
        commercial_only=commercial_only,
        allow_warheads=eff_warheads,
        exempt_smarts=exempt_smarts,
        custom_policy_path=custom_policy_path,
    )
    settings = FunnelKitSettings() if standalone else load_settings(site_config)
    inventory = None if standalone else settings.resolve_stock_dir(stock_dir)
    prices = None if standalone else settings.resolve_buyables_sqlite()
    stock_index = StockCatalogIndex(stock_dir=inventory, buyables_sqlite=prices).load()
    eff_lilly = resolve_lilly_backend(lilly_backend)

    base_pol = trio[1][1]
    lib_cache = _precompute_features(
        records, base_policy=base_pol, eff_lilly=eff_lilly, stock_index=stock_index
    )

    actives_cache: list[dict[str, Any]] | None = None
    if actives_path:
        act_recs = load_input_records(actives_path)
        validate_ids(r["mol_idx"] for r in act_recs)
        actives_cache = _precompute_features(
            act_recs, base_policy=base_pol, eff_lilly=eff_lilly, stock_index=stock_index
        )

    ref_raw = _load_approved_drugs_reference(modality=chosen_mod, route=eff_route)
    ref_recs = [
        {
            "mol_idx": d["name"],
            "smiles_raw": d["smiles"],
            "model_name": "structural_ref",
            "p_activity": None,
        }
        for d in ref_raw
    ]
    ref_cache = (
        _precompute_features(
            ref_recs, base_policy=base_pol, eff_lilly=eff_lilly, stock_index=stock_index
        )
        if ref_recs
        else []
    )

    profiles_out: list[dict[str, Any]] = []
    baseline_scaffolds: int | None = None
    baseline_clusters: int | None = None
    baseline_cost_usd: float | None = None
    baseline_gpu_h: float | None = None

    for tier_name, pol in trio:
        full_df, meta = _evaluate_cached_against_policy(
            lib_cache, pol, deduplicate=True, tanimoto_radius=tanimoto_radius
        )
        surv = meta["survived_df"]
        n_total = len(full_df)
        n_surv = len(surv)
        n_scaf = int(surv["scaffold_cluster_id"].nunique()) if n_surv else 0
        n_clus = int(surv["tanimoto_cluster_id"].nunique()) if n_surv else 0

        shortlist_scaf = 0
        shortlist_clus = 0
        if n_surv > 0 and shortlist_n > 0:
            sel = select_strategy_shortlist(
                surv,
                strategy="portfolio",
                n_select=min(shortlist_n, n_surv),
                tanimoto_radius=tanimoto_radius,
                only_survived=False,
                route=pol.route,
            )
            shortlist_scaf = (
                int(sel["scaffold_cluster_id"].nunique()) if not sel.empty else 0
            )
            shortlist_clus = (
                int(sel["tanimoto_cluster_id"].nunique()) if not sel.empty else 0
            )

        cost = _estimate_downstream_cost(
            surv, cofold_gpu_h_per_ligand=cofold_gpu_h_per_ligand
        )
        if baseline_scaffolds is None:
            baseline_scaffolds = n_scaf
            baseline_clusters = n_clus
            baseline_cost_usd = cost["estimated_procurement_cost_usd"]
            baseline_gpu_h = cost["cofold_gpu_hours_est"]

        scaf_ret = (
            round(n_scaf / max(1, baseline_scaffolds), 4) if baseline_scaffolds else 0.0
        )
        clus_ret = (
            round(n_clus / max(1, baseline_clusters), 4) if baseline_clusters else 0.0
        )
        cost_red_pct = (
            round(
                (1.0 - cost["estimated_procurement_cost_usd"] / baseline_cost_usd)
                * 100.0,
                2,
            )
            if baseline_cost_usd and baseline_cost_usd > 0
            else 0.0
        )
        gpu_red_pct = (
            round((1.0 - cost["cofold_gpu_hours_est"] / baseline_gpu_h) * 100.0, 2)
            if baseline_gpu_h and baseline_gpu_h > 0
            else 0.0
        )

        actives_summary: dict[str, Any] | None = None
        if actives_cache is not None:
            act_df, _ = _evaluate_cached_against_policy(
                actives_cache, pol, deduplicate=False, tanimoto_radius=tanimoto_radius
            )
            a_tot = len(act_df)
            a_surv = int(act_df["survived"].astype(bool).sum())
            lost = act_df[~act_df["survived"].astype(bool)]
            actives_summary = {
                "total": a_tot,
                "survived": a_surv,
                "lost": a_tot - a_surv,
                "retention_rate": round(a_surv / max(1, a_tot), 4),
                "loss_rate": round((a_tot - a_surv) / max(1, a_tot), 4),
                "lost_examples": [
                    {
                        "mol_idx": str(r["mol_idx"]),
                        "first_rejection_code": r["first_rejection_code"],
                        "failed_rules": r["failed_rules"],
                    }
                    for _, r in lost.head(15).iterrows()
                ],
            }

        ref_summary: dict[str, Any] | None = None
        if ref_cache:
            ref_df, _ = _evaluate_cached_against_policy(
                ref_cache, pol, deduplicate=False, tanimoto_radius=tanimoto_radius
            )
            r_tot = len(ref_df)
            r_surv = int(ref_df["survived"].astype(bool).sum())
            ref_summary = {
                "reference_count": r_tot,
                "survived": r_surv,
                "lost": r_tot - r_surv,
                "survival_rate": round(r_surv / max(1, r_tot), 4),
            }

        profiles_out.append(
            {
                "profile": tier_name,
                "policy_name": pol.name,
                "description": pol.description,
                "library": {
                    "total": n_total,
                    "survived": n_surv,
                    "rejected": n_total - n_surv,
                    "survival_rate": round(n_surv / max(1, n_total), 4),
                    "top_rejection_codes": meta["top_rejection_codes"],
                    "unique_kills_by_rule": meta["unique_kills_by_rule"],
                },
                "actives": actives_summary,
                "structural_reference_panel": ref_summary,
                "diversity": {
                    "distinct_scaffolds": n_scaf,
                    "distinct_tanimoto_clusters": n_clus,
                    "scaffold_retention_vs_lenient": scaf_ret,
                    "cluster_retention_vs_lenient": clus_ret,
                    "internal_diversity_ratio": round(n_clus / max(1, n_surv), 4),
                    "shortlist_n": min(shortlist_n, n_surv),
                    "shortlist_scaffolds": shortlist_scaf,
                    "shortlist_clusters": shortlist_clus,
                },
                "downstream_cost": {
                    **cost,
                    "procurement_cost_reduction_vs_lenient_pct": cost_red_pct,
                    "cofold_gpu_reduction_vs_lenient_pct": gpu_red_pct,
                },
            }
        )

    recommendations: list[str] = []
    by_name = {p["profile"]: p for p in profiles_out}
    std_p = by_name.get("standard")
    str_p = by_name.get("strict")
    if std_p and std_p["actives"] is not None:
        if std_p["actives"]["lost"] > 0:
            recommendations.append(
                f"Standard profile loses {std_p['actives']['lost']}/{std_p['actives']['total']} known actives; inspect lost_examples and pass --exempt-smarts or use lenient profile."
            )
        elif str_p and str_p["actives"] is not None and str_p["actives"]["lost"] == 0:
            recommendations.append(
                f"Strict profile retains 100% of known actives while cutting downstream CofoldKit load by {str_p['downstream_cost']['cofold_gpu_reduction_vs_lenient_pct']:.1f}% vs lenient."
            )
        else:
            recommendations.append(
                f"Standard profile retains 100% of known actives and reduces CofoldKit load by {std_p['downstream_cost']['cofold_gpu_reduction_vs_lenient_pct']:.1f}% vs lenient (strict drops actives)."
            )
    elif std_p:
        recommendations.append(
            f"Standard profile retains {std_p['diversity']['scaffold_retention_vs_lenient']:.1%} of lenient scaffolds while cutting downstream load by {std_p['downstream_cost']['cofold_gpu_reduction_vs_lenient_pct']:.1f}%."
        )

    report: dict[str, Any] = {
        "funnelkit_version": __version__,
        "input_path": str(Path(mols_path).expanduser().resolve()),
        "actives_path": str(Path(actives_path).expanduser().resolve())
        if actives_path
        else None,
        "context": {
            "modality": chosen_mod,
            "route": eff_route,
            "assay": assay,
            "standalone": standalone,
            "selection_note": selection_note,
        },
        "profiles": profiles_out,
        "recommendations": recommendations,
        "artifacts": {},
    }

    if out_dir:
        out_p = Path(out_dir).expanduser().resolve()
        out_p.mkdir(parents=True, exist_ok=True)
        json_p = out_p / "policy_comparison.json"
        csv_p = out_p / "policy_comparison.csv"
        flat_rows = []
        for p in profiles_out:
            flat_rows.append(
                {
                    "profile": p["profile"],
                    "policy_name": p["policy_name"],
                    "library_total": p["library"]["total"],
                    "library_survived": p["library"]["survived"],
                    "library_survival_rate": p["library"]["survival_rate"],
                    "actives_survived": p["actives"]["survived"]
                    if p["actives"]
                    else None,
                    "actives_total": p["actives"]["total"] if p["actives"] else None,
                    "actives_lost": p["actives"]["lost"] if p["actives"] else None,
                    "actives_retention_rate": p["actives"]["retention_rate"]
                    if p["actives"]
                    else None,
                    "ref_survival_rate": p["structural_reference_panel"][
                        "survival_rate"
                    ]
                    if p["structural_reference_panel"]
                    else None,
                    "distinct_scaffolds": p["diversity"]["distinct_scaffolds"],
                    "distinct_clusters": p["diversity"]["distinct_tanimoto_clusters"],
                    "scaffold_retention_vs_lenient": p["diversity"][
                        "scaffold_retention_vs_lenient"
                    ],
                    "cofold_gpu_hours_est": p["downstream_cost"][
                        "cofold_gpu_hours_est"
                    ],
                    "retrokit_casp_jobs": p["downstream_cost"]["retrokit_casp_jobs"],
                    "estimated_procurement_cost_usd": p["downstream_cost"][
                        "estimated_procurement_cost_usd"
                    ],
                    "procurement_cost_reduction_vs_lenient_pct": p["downstream_cost"][
                        "procurement_cost_reduction_vs_lenient_pct"
                    ],
                    "actionable_counterscreen_candidates": p["downstream_cost"][
                        "actionable_counterscreen_candidates"
                    ],
                }
            )
        pd.DataFrame(flat_rows).to_csv(csv_p, index=False)
        policy_files = {}
        for tier_name, pol in trio:
            pf = out_p / f"policy_{tier_name}.toml"
            pf.write_text(pol.to_toml(), encoding="utf-8")
            policy_files[tier_name] = str(pf)
        report["artifacts"] = {
            "comparison_json": str(json_p),
            "comparison_csv": str(csv_p),
            "policy_files": policy_files,
        }
        json_p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report
