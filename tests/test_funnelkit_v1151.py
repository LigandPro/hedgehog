"""Tests for 4-tier medchem alert calibration, policy comparison, multi-strategy selection, and validation benchmark."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from rdkit import Chem

from hedgehog.funnelkit import engine
from hedgehog.funnelkit.alerts import ALERT_EVIDENCE_TIERS, evaluate_dual_track_alerts
from hedgehog.funnelkit.benchmark import run_validation_benchmark
from hedgehog.funnelkit.compare import compare_policies
from hedgehog.funnelkit.selection import (
    SELECTION_STRATEGIES,
    compute_strategy_scores,
    select_strategy_shortlist,
)

ATORVASTATIN = (
    "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O"
)
VALSARTAN = "CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1)[C@@H](C(C)C)C(=O)O"
TELMISARTAN = "CCCc1nc2c(C)cc(-c3nc4ccccc4n3C)cc2n1Cc1ccc(-c2ccccc2C(=O)O)cc1"
NAPROXEN = "COc1ccc2cc([C@H](C)C(=O)O)ccc2c1"
NITROSAMINE = "CCN(CC)N=O"
ACRYLAMIDE_MOL = "C=CC(=O)Nc1ccccc1"


def test_four_tier_alert_calibration_separates_noise_from_hazards(tmp_path: Path):
    assert ALERT_EVIDENCE_TIERS == (
        "specific_violation",
        "validated_risk",
        "putative_risk",
        "informational_match",
    )
    for smi in (ATORVASTATIN, VALSARTAN, TELMISARTAN, NAPROXEN):
        al = evaluate_dual_track_alerts(Chem.MolFromSmiles(smi), assay="unknown")
        eff = al["effective"]
        assert eff["tier_counts"]["specific_violation"] == 0
        assert "genotoxicity_risk" not in eff["assay_risk_flags"]
        assert "thiol_redox_reactive" not in eff["assay_risk_flags"]

    al_mut = evaluate_dual_track_alerts(
        Chem.MolFromSmiles(NITROSAMINE), assay="unknown"
    )
    assert al_mut["effective"]["tier_counts"]["specific_violation"] >= 1
    assert "genotoxicity_risk" in al_mut["effective"]["assay_risk_flags"]
    assert al_mut["highest_alert_tier"] == "specific_violation"

    al_el = evaluate_dual_track_alerts(
        Chem.MolFromSmiles(ACRYLAMIDE_MOL), assay="unknown"
    )
    assert al_el["effective"]["tier_counts"]["validated_risk"] >= 1
    assert "thiol_redox_reactive" in al_el["effective"]["assay_risk_flags"]

    src = tmp_path / "mols.csv"
    src.write_text(
        f"mol_idx,smiles\natorv,{ATORVASTATIN}\nvals,{VALSARTAN}\nnap,{NAPROXEN}\n"
    )
    rc, man = engine.run_funnel(
        src, tmp_path / "run", preset_name="gen-audit", standalone=True
    )
    assert rc == 0
    assert "alert_tier_summary" in man
    df = pd.read_csv(tmp_path / "run" / "molecules.csv").set_index("mol_idx")
    assert int(df.loc["vals", "alert_tier1_specific_count"]) == 0
    assert "genotoxicity_risk" not in str(df.loc["atorv", "actionable_risk_flags"])
    assert "thiol_redox_reactive" not in str(df.loc["nap", "actionable_risk_flags"])
    assert "score_complex_oral" in df.columns


def test_multi_strategy_and_portfolio_selection_rescues_complex_oral_drugs(
    tmp_path: Path,
):
    compact_bg = [
        f"bg_{i:02d},{smi}"
        for i, smi in enumerate(
            [
                "Cc1ccc(C(=O)NC2CC2)cc1",
                "COc1ccc(C(=O)NC(C)C)cc1",
                "CCc1ccc(NC(=O)C2CC2)cc1",
                "Fc1ccc(C(=O)N2CCOCC2)cc1",
                "Clc1ccc(NC(=O)C2CCC2)cc1",
                "Cc1cc(C)cc(C(=O)NC2CCC2)c1",
                "COc1cc(OC)cc(C(=O)NC)c1",
                "Cc1ccc(S(=O)(=O)N2CCCC2)cc1",
                "O=C(Nc1ccccc1)C1CCCC1",
                "COc1ccc(CN2CCOCC2)cc1",
                "Cc1ncc(C(=O)NC2CC2)s1",
                "CC(C)NC(=O)c1ccncc1",
            ]
        )
    ]
    lines = [
        "mol_idx,smiles",
        *compact_bg,
        f"valsartan,{VALSARTAN}",
        f"atorvastatin,{ATORVASTATIN}",
        f"telmisartan,{TELMISARTAN}",
    ]
    src = tmp_path / "mixed.csv"
    src.write_text("\n".join(lines) + "\n")
    run_dir = tmp_path / "run"
    rc, _ = engine.run_funnel(src, run_dir, preset_name="gen-audit", standalone=True)
    assert rc == 0
    df = pd.read_csv(run_dir / "molecules.csv")
    scored = compute_strategy_scores(df)

    complex_sel = select_strategy_shortlist(
        scored,
        strategy="complex-oral",
        n_select=5,
        max_per_scaffold=2,
        max_per_cluster=2,
    )
    assert any(
        mid in set(complex_sel["mol_idx"])
        for mid in {"valsartan", "atorvastatin", "telmisartan"}
    )

    port = engine.select_candidates(
        run_dir, n_select=8, strategy="portfolio", max_per_scaffold=2, max_per_cluster=2
    )
    assert port["mode"] == "strategy:portfolio"
    assert port["selected_count"] == 8
    assert len(port["strategy_breakdown"]) >= 2
    assert set(SELECTION_STRATEGIES) >= {
        "balanced",
        "lead-like",
        "complex-oral",
        "cns",
        "synthetic-accessibility",
        "diversity-exploration",
        "portfolio",
    }


def test_compare_policies_reports_actives_diversity_and_cost(tmp_path: Path):
    lib = tmp_path / "lib.csv"
    lib.write_text(
        "mol_idx,smiles\n"
        f"m1,{NAPROXEN}\n"
        f"m2,{VALSARTAN}\n"
        f"m3,{ACRYLAMIDE_MOL}\n"
        f"m4,{NITROSAMINE}\n"
        "m5,CC(C)(C)OC(=O)Nc1ccccc1\n"
        "m6,COc1ccc(C(=O)NC2CC2)cc1\n"
    )
    acts = tmp_path / "acts.csv"
    acts.write_text(
        f"mol_idx,smiles\na1,{NAPROXEN}\na2,O=C1NC(=S)SC1=Cc2ccccc2\na3,{ACRYLAMIDE_MOL}\n"
    )
    out = tmp_path / "cmp"
    rep = compare_policies(lib, actives_path=acts, standalone=True, out_dir=out)
    by_p = {p["profile"]: p for p in rep["profiles"]}
    assert set(by_p.keys()) == {"lenient", "standard", "strict"}
    assert (
        by_p["lenient"]["library"]["survived"]
        >= by_p["standard"]["library"]["survived"]
        >= by_p["strict"]["library"]["survived"]
    )
    assert by_p["lenient"]["actives"]["lost"] == 0
    assert by_p["standard"]["actives"]["lost"] >= 1
    assert by_p["strict"]["actives"]["lost"] >= by_p["standard"]["actives"]["lost"]
    assert (
        by_p["strict"]["downstream_cost"]["cofold_gpu_hours_est"]
        <= by_p["lenient"]["downstream_cost"]["cofold_gpu_hours_est"]
    )
    assert (out / "policy_comparison.json").is_file()
    assert (out / "policy_comparison.csv").is_file()
    assert (out / "policy_lenient.toml").is_file()


def test_validation_benchmark_scaffold_split_baselines_and_stability(tmp_path: Path):
    rows = [
        ("act_1", NAPROXEN, 1),
        ("act_2", VALSARTAN, 1),
        ("act_3", ATORVASTATIN, 1),
        ("act_4", "CC(C)Cc1ccc(C(C)C(=O)O)cc1", 1),
        ("act_5", "COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1", 1),
        ("act_6", "Cc1ccc(C(=O)Nc2ccc(CN3CCN(C)CC3)cc2)cc1", 1),
        ("in_1", "CCCCCCCCCCCC(=O)O", 0),
        ("in_2", "CCN(CC)N=O", 0),
        ("in_3", "C=CC(=O)Nc1ccccc1", 0),
        ("in_4", "CC(C)(C)OC(=O)Nc1ccccc1", 0),
        ("in_5", "O=C(Cl)c1ccccc1", 0),
        ("in_6", "c1ccc(C=Cc2ccccc2)cc1", 0),
        ("in_7", "Cc1ccc(C(=O)NC2CC2)cc1", 0),
        ("in_8", "COc1ccc(C(=O)NC(C)C)cc1", 0),
        ("in_9", "Fc1ccc(C(=O)N2CCOCC2)cc1", 0),
        ("in_10", "Clc1ccc(NC(=O)C2CCC2)cc1", 0),
        ("in_11", "Cc1ccc(S(=O)(=O)N2CCCC2)cc1", 0),
        ("in_12", "O=C(Nc1ccccc1)C1CCCC1", 0),
    ]
    src = tmp_path / "bench.csv"
    src.write_text(
        "mol_idx,smiles,active\n" + "\n".join(f"{i},{s},{y}" for i, s, y in rows) + "\n"
    )
    out = tmp_path / "bench_out"
    rep = run_validation_benchmark(
        mols_path=src,
        label_col="active",
        preset_name="gen-audit",
        top_k=5,
        n_folds=3,
        n_repeats=5,
        seed=7,
        standalone=True,
        out_dir=out,
    )
    assert rep["dataset"]["actives"] == 6
    assert rep["dataset"]["inactives"] == 12
    by_m = {m["method"]: m for m in rep["methods"]}
    assert {
        "random",
        "baseline:qed",
        "baseline:sa",
        "funnelkit:balanced",
        "funnelkit:complex-oral",
        "funnelkit:portfolio",
        "funnelkit:pareto",
    } <= set(by_m.keys())
    assert by_m["funnelkit:balanced"]["shuffle_jaccard_stability"] == 1.0
    assert by_m["funnelkit:portfolio"]["shuffle_jaccard_stability"] == 1.0
    assert by_m["funnelkit:complex-oral"]["scaffold_split_ef_mean"] is not None
    assert (out / "benchmark.json").is_file()
    assert (out / "benchmark_methods.csv").is_file()
