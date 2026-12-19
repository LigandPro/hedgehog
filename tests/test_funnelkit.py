"""Comprehensive unit and CLI tests for FunnelKit."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from rdkit import Chem
from typer.testing import CliRunner

from hedgehog.funnelkit.alerts import evaluate_dual_track_alerts
from hedgehog.funnelkit.cli import app as funnelkit_app
from hedgehog.funnelkit.cro import evaluate_cro_red_flags
from hedgehog.funnelkit.crosscheck import classify_ood_2x2, estimate_prob_in_window
from hedgehog.funnelkit.engine import (
    EXIT_OK,
    EXIT_PARTIAL,
    calibrate_preset,
    run_funnel,
    select_candidates,
)
from hedgehog.funnelkit.lilly_compat import (
    resolve_lilly_backend,
    score_mol_lilly_compat,
)
from hedgehog.funnelkit.medchem_scores import compute_physichem_and_medchem_scores
from hedgehog.funnelkit.modality import detect_modality
from hedgehog.funnelkit.modern_medchem import (
    compute_topology_key,
    evaluate_modern_motifs,
    load_modern_medchem_panel,
    summarize_modern_coverage,
)
from hedgehog.funnelkit.presets import get_preset, list_presets
from hedgehog.funnelkit.settings import load_settings
from hedgehog.funnelkit.stock import StockCatalogIndex, compute_inchikeys

runner = CliRunner()


def test_presets_catalog_and_lookup():
    names = {p.name for p in list_presets()}
    expected = {
        "hit-triage",
        "lead-opt",
        "fragment-ro3",
        "covalent",
        "macrocycle-bro5",
        "peptide-rlt",
        "cns",
        "gen-audit",
    }
    assert expected.issubset(names)
    assert get_preset("covalent").enable_warhead_masking is True
    assert get_preset("peptide-rlt").check_metal_charge_conservation is True
    with pytest.raises(KeyError):
        get_preset("nonexistent-preset")


def test_settings_layered_override(tmp_path: Path, monkeypatch):
    cfg_file = tmp_path / "custom_funnelkit.toml"
    cfg_file.write_text(
        '[paths]\nstock_dir = "' + str(tmp_path) + '"\n[defaults]\npreset = "cns"\n',
        encoding="utf-8",
    )
    monkeypatch.setenv("FUNNELKIT_CONFIG", str(cfg_file))
    settings = load_settings()
    assert settings.defaults["preset"] == "cns"
    assert settings.resolve_stock_dir() == tmp_path.resolve()
    assert str(cfg_file.resolve()) in settings.sources


def test_lilly_compat_cross_platform_scoring():
    assert resolve_lilly_backend("rdkit_compat") == "rdkit_compat"
    ibuprofen = Chem.MolFromSmiles("CC(C)Cc1ccc(C(C)C(=O)O)cc1")
    clean_res = score_mol_lilly_compat(ibuprofen, demerit_cutoff=160)
    assert clean_res["pass_filter"] is True
    assert clean_res["demerit_score"] == 0

    acyl_chloride = Chem.MolFromSmiles("CC(=O)Cl")
    bad_res = score_mol_lilly_compat(acyl_chloride, demerit_cutoff=160)
    assert bad_res["pass_filter"] is False
    assert bad_res["status"] == "exclude"
    assert "acyl_halide" in bad_res["atom_indices"]


def test_modality_detection_and_rlt_charge_guard():
    frag = detect_modality(Chem.MolFromSmiles("c1ccc2ncccc2c1"))
    assert frag.primary_modality == "fragment"

    cov = detect_modality(Chem.MolFromSmiles("C=CC(=O)Nc1ccccc1"))
    assert cov.primary_modality == "covalent"
    assert "acrylamide" in cov.warheads

    macro = detect_modality(Chem.MolFromSmiles("C1CCCCCCCCCCCCCCC1"))
    assert macro.primary_modality == "macrocycle"
    assert macro.max_ring_size == 16

    pep = detect_modality(
        Chem.MolFromSmiles("CC(N)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)O")
    )
    assert pep.primary_modality == "peptide"
    assert pep.peptide_chain_length >= 3

    dota_lu_ok = Chem.MolFromSmiles(
        "[Lu+3].O=C([O-])CN1CCN(CC(=O)[O-])CCN(CC(=O)[O-])CCN(CC(=O)NC)CC1"
    )
    rlt_ok = detect_modality(dota_lu_ok)
    assert rlt_ok.primary_modality == "rlt_chelator"
    assert rlt_ok.formal_charge == 0
    assert rlt_ok.metal_charge_ok is True

    dota_lu_bad = Chem.MolFromSmiles(
        "[Lu].O=C([O-])CN1CCN(CC(=O)[O-])CCN(CC(=O)[O-])CCN(CC(=O)NC)CC1"
    )
    rlt_bad = detect_modality(dota_lu_bad)
    assert rlt_bad.primary_modality == "rlt_chelator"
    assert rlt_bad.metal_charge_ok is False
    assert len(rlt_bad.metal_charge_issues) >= 1


def test_dual_track_single_warhead_masking():
    mono = Chem.MolFromSmiles("C=CC(=O)Nc1ccc(C)cc1")
    res_mono = evaluate_dual_track_alerts(
        mono,
        allow_warheads=["acrylamide"],
        lilly_cutoff=100,
        lilly_backend="rdkit_compat",
        include_atom_indices=True,
    )
    assert res_mono["warhead_masked"] is True
    assert res_mono["warhead_matched"] == "acrylamide"
    assert res_mono["raw"]["lilly_demerit"] >= 100
    assert res_mono["effective"]["lilly_demerit"] == 0
    assert res_mono["effective"]["lilly_pass"] is True

    bis = Chem.MolFromSmiles("C=CC(=O)Nc1ccc(NC(=O)C=C)cc1")
    res_bis = evaluate_dual_track_alerts(
        bis,
        allow_warheads=["acrylamide"],
        lilly_cutoff=100,
        lilly_backend="rdkit_compat",
    )
    assert res_bis["warhead_masked"] is True
    assert res_bis["effective"]["lilly_demerit"] >= 100
    assert res_bis["effective"]["lilly_pass"] is False

    pains_cov = Chem.MolFromSmiles("C=CC(=O)Nc1ccc(C=C2SC(=S)NC2=O)cc1")
    res_pains = evaluate_dual_track_alerts(
        pains_cov,
        allow_warheads=["acrylamide"],
        lilly_backend="rdkit_compat",
    )
    assert res_pains["effective"]["pains_hit"] is True
    assert "alphascreen_or_assay_interference" in res_pains["assay_risk_flags"]


def test_modern_medchem_panel_and_saturation():
    version, motifs = load_modern_medchem_panel()
    assert version == "broad-v1"
    assert len(motifs) == 59

    bcp_mol = Chem.MolFromSmiles("O=C(O)C12CC(C1)(C2)c1ccccc1")
    ev = evaluate_modern_motifs(bcp_mol)
    assert "bcp" in ev["design_motifs"]
    assert "bcp" in ev["design_families"]

    m_r = Chem.MolFromSmiles("C[C@H](O)c1ccccc1")
    m_s = Chem.MolFromSmiles("C[C@@H](O)c1ccccc1")
    assert compute_topology_key(m_r) == compute_topology_key(m_s)
    assert compute_topology_key(Chem.MolFromSmiles("CCCCCO")) == "ACYCLIC"

    summary = summarize_modern_coverage([ev] * 6, total_attempts=10)
    assert "bcp" in summary["rl_saturated_families"]
    assert summary["covered_design_families"] == 0


def test_cro_red_flags_distinguish_oxadiazole_isomers_and_dsc():
    ox123 = evaluate_cro_red_flags(Chem.MolFromSmiles("Cc1cnno1"))
    assert "unstable_123_oxadiazole" in ox123["cro_red_flags"]

    ox124 = evaluate_cro_red_flags(Chem.MolFromSmiles("Cc1nc(C)no1"))
    ox134 = evaluate_cro_red_flags(Chem.MolFromSmiles("Cc1nnc(C)o1"))
    assert "unstable_123_oxadiazole" not in ox124["cro_red_flags"]
    assert "unstable_123_oxadiazole" not in ox134["cro_red_flags"]

    energetic = evaluate_cro_red_flags(Chem.MolFromSmiles("c1nnnn1C"))
    assert energetic["dsc_n_ratio"] is not None and energetic["dsc_n_ratio"] < 3.0
    assert "dsc_energetic_nitrogen_ratio_lt_3" in energetic["cro_red_flags"]

    tms = evaluate_cro_red_flags(Chem.MolFromSmiles("C[Si](C)(C)c1ccccc1"))
    assert "acid_labile_aryl_tms" in tms["cro_red_flags"]

    atrop = evaluate_cro_red_flags(Chem.MolFromSmiles("Cc1cccc(C)c1-c2c(C)cccc2"))
    assert "atropisomerism_hindered_biaryl" in atrop["cro_red_flags"]

    chiral = evaluate_cro_red_flags(
        Chem.MolFromSmiles("CC(O)C(F)C(Cl)c1ccccc1"), in_stock_core=True
    )
    assert "chiral_sfc_high_stereocenter_load" in chiral["cro_red_flags"]
    assert chiral["stock_mitigates_complexity"] is True


def test_stock_index_exact_and_murcko_core(tmp_path: Path):
    mol_full = Chem.MolFromSmiles("CC(=O)Nc1ccc(OC)cc1")
    ik, ik14, _, core_ik14 = compute_inchikeys(mol_full)
    assert ik is not None and core_ik14 is not None

    bld_csv = tmp_path / "bld.csv"
    bld_csv.write_text(f"inchi_key\n{ik}\n", encoding="utf-8")
    pub_csv = tmp_path / "public_catalogues.csv"
    pub_csv.write_text(f"inchi_key\n{core_ik14}-UHFFFAOYSA-N\n", encoding="utf-8")

    idx = StockCatalogIndex(stock_dir=tmp_path).load()
    hits = idx.lookup_batch([(ik, ik14, core_ik14)])
    assert hits[0]["in_stock_exact"] is True
    assert "bld" in hits[0]["stock_sources"]
    assert hits[0]["in_stock_core"] is True
    assert "public_catalogues" in hits[0]["core_stock_sources"]


def test_medchem_scores_and_ligand_efficiency():
    mol = Chem.MolFromSmiles("CN1C=NC2=C1C(=O)N(C(=O)N2C)C")
    scores = compute_physichem_and_medchem_scores(mol, p_activity=7.5)
    assert 0.0 <= scores["cns_mpo"] <= 6.0
    assert scores["pfizer_3_75_pass"] is True
    assert scores["gsk_4_400_pass"] is True
    assert scores["le"] is not None and scores["le"] > 0.5
    assert scores["lle"] is not None


def test_ood_2x2_policy_never_hard_rejects_on_wide_conformal_interval():
    p_win = estimate_prob_in_window(
        point=2.0, interval_low=-0.2, interval_high=4.2, window_low=1.0, window_high=3.0
    )
    assert p_win is not None and 0.3 < p_win < 0.7
    bucket = classify_ood_2x2(
        point_prediction=2.0,
        window_low=1.0,
        window_high=3.0,
        prob_in_window=p_win,
        ood_distance=0.82,
    )
    assert bucket["policy_bucket"] == "high_ood_in_window"
    assert bucket["recommendation"] == "escalate_fast_experimental_screen"


def test_run_funnel_honest_denominator_deterministic_out_and_exit_codes(tmp_path: Path):
    in_csv = tmp_path / "candidates.csv"
    pd.DataFrame(
        [
            {
                "mol_idx": "m1",
                "model_name": "genA",
                "smiles": "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
                "pIC50": 7.2,
            },
            {
                "mol_idx": "m2",
                "model_name": "genA",
                "smiles": "COc1ccc2nc(S(=O)Cc3ncc(C)c(OC)c3C)[nH]c2c1",
                "pIC50": 6.8,
            },
            {
                "mol_idx": "m3",
                "model_name": "genA",
                "smiles": "not_a_valid_smiles",
                "pIC50": None,
            },
            {"mol_idx": "m4", "model_name": "genA", "smiles": "", "pIC50": None},
            {
                "mol_idx": "m5",
                "model_name": "genB",
                "smiles": "O=C1CSC(=S)N1Cc2ccccc2",
                "pIC50": 5.5,
            },
            {
                "mol_idx": "m6",
                "model_name": "genB",
                "smiles": "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
                "pIC50": 7.2,
            },
        ]
    ).to_csv(in_csv, index=False)

    out_dir = tmp_path / "exact_run_dir"
    code, manifest = run_funnel(
        in_csv,
        out_dir,
        preset_name="gen-audit",
        lilly_backend="rdkit_compat",
    )
    assert code == EXIT_OK
    assert Path(manifest["artifacts"]["out_dir"]) == out_dir.resolve()
    assert manifest["sample_size_applied"] is None
    assert manifest["counts"]["total_input_rows"] == 6
    assert manifest["counts"]["parse_valid"] == 4

    reg = pd.read_csv(out_dir / "molecules.csv")
    assert len(reg) == 6
    assert set(reg["mol_idx"]) == {"m1", "m2", "m3", "m4", "m5", "m6"}
    assert bool(reg.loc[reg["mol_idx"] == "m5", "pains_hit"].iloc[0]) is True

    with pytest.raises(FileExistsError):
        run_funnel(
            in_csv, out_dir, preset_name="gen-audit", lilly_backend="rdkit_compat"
        )

    code_res, man_res = run_funnel(
        in_csv,
        out_dir,
        preset_name="gen-audit",
        lilly_backend="rdkit_compat",
        resume=True,
    )
    assert code_res == EXIT_OK
    assert man_res["resumed_from_cache"] is True

    out_dir2 = tmp_path / "partial_run"
    code2, man2 = run_funnel(
        in_csv,
        out_dir2,
        preset_name="hit-triage",
        crosschecks=["nonexistent_oracle"],
        lilly_backend="rdkit_compat",
    )
    assert code2 == EXIT_PARTIAL
    assert man2["status"] == "partial"
    assert len(man2["degraded_oracles"]) == 1


def test_calibrate_and_select_with_scaffold_quotas_and_mmp(tmp_path: Path):
    actives_csv = tmp_path / "actives.csv"
    pd.DataFrame(
        [
            {"mol_idx": "a1", "smiles": "CC(=O)Nc1ccc(C)cc1"},
            {"mol_idx": "a2", "smiles": "CC(=O)Nc1ccc(F)cc1"},
            {"mol_idx": "a3", "smiles": "CC(=O)Nc1ccc(Cl)cc1"},
            {"mol_idx": "a4", "smiles": "Cc1ccc(C(=O)Nc2ccccn2)cc1"},
        ]
    ).to_csv(actives_csv, index=False)

    decoys_csv = tmp_path / "decoys.csv"
    pd.DataFrame(
        [
            {"mol_idx": "d1", "smiles": "O=C1CSC(=S)N1Cc2ccccc2"},
            {"mol_idx": "d2", "smiles": "CC(=O)Cl"},
        ]
    ).to_csv(decoys_csv, index=False)

    cal = calibrate_preset(
        actives_csv,
        decoys_path=decoys_csv,
        preset_name="hit-triage",
        lilly_backend="rdkit_compat",
        out_dir=tmp_path / "cal_out",
    )
    assert cal["decoys"]["rejection_rate"] == 1.0
    assert (tmp_path / "cal_out" / "calibration.json").is_file()

    run_dir = tmp_path / "sel_run"
    run_funnel(
        actives_csv, run_dir, preset_name="fragment-ro3", lilly_backend="rdkit_compat"
    )
    sel = select_candidates(
        run_dir,
        n_select=10,
        max_per_scaffold=1,
        max_per_cluster=2,
        out_dir=tmp_path / "sel_out",
    )
    assert sel["selected_count"] == sel["distinct_scaffolds"]
    assert (tmp_path / "sel_out" / "selected.csv").is_file()
    assert (tmp_path / "sel_out" / "selected.sdf").is_file()

    sel_mmp = select_candidates(
        run_dir, n_select=10, max_per_scaffold=3, max_per_cluster=5, compute_mmp=True
    )
    assert sel_mmp["mmp_pair_count"] >= 1


def test_cli_smoke_json_commands(tmp_path: Path):
    r_ver = runner.invoke(funnelkit_app, ["version", "--json"])
    assert r_ver.exit_code == 0
    assert json.loads(r_ver.stdout)["name"] == "funnelkit"

    r_doc = runner.invoke(funnelkit_app, ["doctor", "--json"])
    assert r_doc.exit_code == 0
    doc = json.loads(r_doc.stdout)
    assert doc["rules"]["common_alerts_smarts_count"] == 2458
    assert doc["rules"]["modern_medchem_motifs"] == 59

    r_pre = runner.invoke(funnelkit_app, ["presets", "--json"])
    assert r_pre.exit_code == 0
    assert len(json.loads(r_pre.stdout)) >= 8

    r_ins = runner.invoke(
        funnelkit_app,
        ["inspect", "C=CC(=O)Nc1ccccc1", "--allow-warhead", "acrylamide", "--json"],
    )
    assert r_ins.exit_code == 0
    ins = json.loads(r_ins.stdout)
    assert ins["count"] == 1
    assert ins["molecules"][0]["alerts"]["warhead_masked"] is True


def test_expanded_protecting_groups_and_ring_systems_and_bredt():
    from hedgehog.funnelkit.alerts import load_protecting_groups
    from hedgehog.funnelkit.ring_systems import (
        evaluate_ring_systems,
        load_ring_system_frequencies,
    )

    pgs = load_protecting_groups()
    pg_names = {r.description for r in pgs}
    assert len(pgs) >= 28
    for expected in (
        "fmoc",
        "cbz_benzyl_carbamate",
        "alloc_allyl_carbamate",
        "trityl_trt",
        "tbs_tbdms_silyl",
        "thp_acetal_ether",
        "phthalimide_phth",
        "mom_acetal_ether",
        "sem_protected",
        "pbf_sulfonyl",
    ):
        assert expected in pg_names

    # Check representative protecting groups trigger
    for smi in (
        "NC(=O)OCc1ccccc1",
        "C[Si](C)(OC)C(C)(C)C",
        "COC1CCCCO1",
        "CN1C(=O)c2ccccc2C1=O",
        "C[Si](C)(C)CCOCN",
    ):
        res = evaluate_dual_track_alerts(
            Chem.MolFromSmiles(smi), lilly_backend="rdkit_compat"
        )
        assert res["effective"]["protecting_group_hit"] is True

    # ChEMBL RingSystems + Bredt
    freqs = load_ring_system_frequencies()
    assert len(freqs) > 50000
    bredt = evaluate_ring_systems(Chem.MolFromSmiles("C1=C2CCC(C1)C2"))
    assert bredt["bredt_violation"] is True
    weird = evaluate_ring_systems(Chem.MolFromSmiles("C12=NC3=NN1C23"))
    assert weird["ring_system_unseen_non_macrocycle_count"] >= 1
    lorlatinib = evaluate_ring_systems(
        Chem.MolFromSmiles("C[C@H]1Oc2cc(cnc2N)-c2c(C#N)nn(C)c2CN(C)C(=O)c2ccc(F)cc21")
    )
    assert lorlatinib["ring_system_unseen_non_macrocycle_count"] == 0


def test_ionization_cns_mpo_fix_cad_herg_pfi_aggregation_phototox_imhb():
    morph = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("COc1ccc(CN2CCOCC2)cc1")
    )
    piper = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("COc1ccc(CN2CCCCC2)cc1")
    )
    assert morph["ionization_class"] == "weak_base"
    assert piper["ionization_class"] == "strong_base"
    assert morph["cns_mpo"] > piper["cns_mpo"]

    ibu = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("CC(C)Cc1ccc(C(C)C(=O)O)cc1")
    )
    assert ibu["ionization_class"] == "acid"
    assert ibu["has_carboxylic_acid"] is True
    assert 4.0 <= ibu["cns_mpo"] <= 5.5  # Standard Wager (2010) CNS MPO

    gaba = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("NCC1(CC(=O)O)CCCCC1")
    )
    assert gaba["ionization_class"] == "zwitterion"

    fluox = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1")
    )
    assert fluox["cad_phospholipidosis_risk"] is True
    assert fluox["herg_risk_proxy"] == "high"
    assert fluox["pfi"] is not None

    anth = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("c1ccc2cc3ccccc3cc2c1")
    )
    assert anth["phototoxicity_risk"] is True
    assert anth["fused_aromatic_rings_max"] == 3

    rhod = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("O=C1NC(=S)SC1=Cc1ccccc1")
    )
    assert rhod["aggregation_risk"] is True

    sal = compute_physichem_and_medchem_scores(Chem.MolFromSmiles("NC(=O)c1ccccc1O"))
    assert sal["imhb_count"] >= 1


def test_six_alert_families_assay_filtering_exempt_smarts_and_5axis_policy(
    tmp_path: Path,
):
    from hedgehog.funnelkit.alerts import (
        ALERT_FAMILIES,
        RULESET_TO_FAMILY,
        load_common_alerts,
    )
    from hedgehog.funnelkit.policy import load_policy_toml
    from hedgehog.funnelkit.presets import resolve_policy

    # Every single one of the 23 common_alerts rulesets is mapped to one of the 6 families
    rulesets = {r.ruleset for r in load_common_alerts()}
    assert len(rulesets) == 23
    assert all(RULESET_TO_FAMILY[rs] in ALERT_FAMILIES for rs in rulesets)

    # Assay-aware PAINS filtering: AlphaScreen vs SPR
    pains_mol = Chem.MolFromSmiles("O=C1NC(=S)SC1=Cc1ccccc1")
    al_alpha = evaluate_dual_track_alerts(
        pains_mol, assay="alphascreen", lilly_backend="rdkit_compat"
    )
    al_spr = evaluate_dual_track_alerts(
        pains_mol, assay="spr", lilly_backend="rdkit_compat"
    )
    assert al_alpha["effective"]["assay_relevant_hit_count"] >= 1
    assert al_spr["effective"]["assay_relevant_hit_count"] == 0

    # --exempt-smarts protects hydroxamate Chelator hits while preserving unrelated alerts
    vorinostat = Chem.MolFromSmiles("O=C(CCCCCCC(=O)Nc1ccccc1)NO")
    al_no_ex = evaluate_dual_track_alerts(vorinostat, lilly_backend="rdkit_compat")
    al_ex = evaluate_dual_track_alerts(
        vorinostat, exempt_smarts=["hydroxamate"], lilly_backend="rdkit_compat"
    )
    assert "Chelator" in al_no_ex["effective"]["rulesets_hit"]
    assert "Chelator" not in al_ex["effective"]["rulesets_hit"]
    assert len(al_ex["effective"]["exempted_hits"]) >= 1

    # Composable 5-axis policy: cns + covalent + generative-rl + spr + TOML round-trip
    pol = resolve_policy(
        preset_name="cns",
        modality="covalent",
        stage="generative-rl",
        assay="spr",
        allow_warheads=["acrylamide"],
        exempt_smarts=["boronic_acid"],
    )
    assert pol.modality == "covalent"
    assert pol.route == "cns"
    assert pol.stage == "generative-rl"
    assert pol.assay == "spr"
    assert pol.family_modes["assay_interference"] == "flag_counterscreen"
    pol_file = tmp_path / "policy.toml"
    pol_file.write_text(pol.to_toml(), encoding="utf-8")
    reloaded = load_policy_toml(pol_file)
    assert (
        reloaded.modality == "covalent"
        and reloaded.route == "cns"
        and reloaded.assay == "spr"
    )

    # Fixed presets: lead-opt has no hard MW<=500 or QED>=0.35; macrocycle-bro5 has PAINS/NIBR off
    lo = get_preset("lead-opt")
    assert lo.descriptor_bounds["mw"][1] >= 700.0
    assert "qed" not in lo.descriptor_bounds
    cns_p = get_preset("cns")
    assert "cns_mpo" not in cns_p.descriptor_bounds
    macro_p = get_preset("macrocycle-bro5")
    assert macro_p.enforce_pains is False
    assert macro_p.enforce_nibr is False

    # Auto preset infers modality from input batch
    auto_cov = resolve_policy(
        preset_name="auto", probe_smiles=["C=CC(=O)Nc1ccccc1", "C=CC(=O)N1CCCC1"]
    )
    assert auto_cov.modality == "covalent"

    # lead-opt blocks strict Ames mutagen (N-nitrosamine) while passing acetaminophen
    test_csv = tmp_path / "gtx.csv"
    pd.DataFrame(
        [
            {"mol_idx": "acet", "smiles": "CC(=O)Nc1ccc(O)cc1"},
            {"mol_idx": "nitros", "smiles": "CCN(CC)N=O"},
        ]
    ).to_csv(test_csv, index=False)
    _, man_lo = run_funnel(
        test_csv,
        tmp_path / "lo_out",
        preset_name="lead-opt",
        lilly_backend="rdkit_compat",
    )
    reg_lo = pd.read_csv(tmp_path / "lo_out" / "molecules.csv")
    assert bool(reg_lo.loc[reg_lo["mol_idx"] == "acet", "survived"].iloc[0]) is True
    assert bool(reg_lo.loc[reg_lo["mol_idx"] == "nitros", "survived"].iloc[0]) is False


def test_stock_sqlite_prices_and_admetforge_predict_kit_v2_parser(tmp_path: Path):
    import sqlite3

    from hedgehog.funnelkit.crosscheck import apply_admetforge_predictions

    db = tmp_path / "catalogue.sqlite"
    conn = sqlite3.connect(str(db))
    conn.execute(
        "CREATE TABLE offers (smiles TEXT NOT NULL, source TEXT NOT NULL, data TEXT NOT NULL)"
    )
    conn.execute(
        "INSERT INTO offers VALUES (?, ?, ?)",
        (
            "CC(=O)Oc1ccccc1C(=O)O",
            "SA",
            json.dumps({"supplier": "Sigma-Aldrich", "price_per_gram_usd": 1.5}),
        ),
    )
    conn.execute(
        "INSERT INTO offers VALUES (?, ?, ?)",
        (
            "CC(=O)Oc1ccccc1C(=O)O",
            "EM",
            json.dumps({"supplier": "eMolecules", "price_per_gram_usd": 42.0}),
        ),
    )
    conn.commit()
    conn.close()

    idx = StockCatalogIndex(buyables_sqlite=db).load()
    prices = idx.lookup_prices(["CC(=O)Oc1ccccc1C(=O)O", "c1ccccc1"])
    assert prices[0]["min_price_usd_per_g"] == 1.5
    assert prices[0]["best_supplier"] == "Sigma-Aldrich"
    assert prices[0]["price_coverage_note"] == "public_catalogues_only_not_bldpharm"
    assert prices[1]["min_price_usd_per_g"] is None

    df = pd.DataFrame(
        [
            {
                "mol_idx": "m1",
                "mw": 300.0,
                "clogp": 2.5,
                "tpsa": 55.0,
                "hbd": 1,
                "n_arom_rings": 2,
                "est_basic_pka": 7.6,
                "est_acidic_pka": None,
                "has_carboxylic_acid": False,
            },
            {
                "mol_idx": "m2",
                "mw": 350.0,
                "clogp": 4.2,
                "tpsa": 40.0,
                "hbd": 0,
                "n_arom_rings": 3,
                "est_basic_pka": None,
                "est_acidic_pka": None,
                "has_carboxylic_acid": False,
            },
        ]
    )
    pk_rows = [
        {
            "mol_id": "m1",
            "endpoint_id": "logd_7_4",
            "prediction": 2.1,
            "lower_90": 1.4,
            "upper_90": 2.8,
            "abstain": False,
            "ood_zone": "In-Domain",
            "ood_routing_gate": 0.92,
            "batch_shift_status": "ok",
            "release_id": "rel-1",
        },
        {
            "mol_id": "m2",
            "endpoint_id": "logd_7_4",
            "prediction": 2.5,
            "lower_90": 0.5,
            "upper_90": 4.5,
            "abstain": False,
            "ood_zone": "Out-of-Domain",
            "ood_routing_gate": 0.25,
            "batch_shift_status": "ok",
            "release_id": "rel-1",
        },
    ]
    enriched = apply_admetforge_predictions(
        df, pk_rows, route="cns", modality="small-molecule"
    )
    assert enriched.loc[0, "admet_policy_bucket"] == "in_domain_in_window"
    assert enriched.loc[1, "admet_policy_bucket"] == "high_ood_in_window"
    assert enriched.loc[0, "pfi"] == 4.1


def test_cofoldkit_retrokit_export_ingest_and_pareto_ood_quota(tmp_path: Path):
    from rdkit.Chem import AllChem

    from hedgehog.funnelkit.ecosystem import (
        export_for_cofoldkit,
        export_for_retrokit,
        ingest_cofoldkit,
        ingest_retrokit,
    )

    in_csv = tmp_path / "lib.csv"
    pd.DataFrame(
        [
            {"mol_idx": "m1", "smiles": "CC(=O)Nc1ccc(C)cc1"},
            {"mol_idx": "m2", "smiles": "Cc1ccc(C(=O)Nc2ccccn2)cc1"},
            {"mol_idx": "m3", "smiles": "COc1ccc(CN2CCOCC2)cc1"},
            {"mol_idx": "m4", "smiles": "CC(C)Cc1ccc(C(C)C(=O)O)cc1"},
        ]
    ).to_csv(in_csv, index=False)
    run_dir = tmp_path / "run"
    run_funnel(in_csv, run_dir, preset_name="hit-triage", lilly_backend="rdkit_compat")

    # CofoldKit export: commercial guard blocks AF3
    with pytest.raises(ValueError):
        export_for_cofoldkit(
            run_dir, tmp_path / "cf_bad", models="af3;boltz", commercial_only=True
        )

    cf_man = export_for_cofoldkit(
        run_dir, tmp_path / "cf_exp", af3_json="rec.json", confidential=True
    )
    assert cf_man["exported_count"] == 4
    assert any("CONFIDENTIALITY" in w for w in cf_man["warnings"])
    assert (tmp_path / "cf_exp" / "cofold_batch_manifest.csv").is_file()

    # CofoldKit ingest with 3D SDF + Boltz affinity normalization (y=-2.0 -> pIC50=8.0)
    cf_out = tmp_path / "cf_out" / "m1"
    cf_out.mkdir(parents=True)
    m1 = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Nc1ccc(C)cc1"))
    AllChem.EmbedMolecule(m1, randomSeed=42)
    w = Chem.SDWriter(str(cf_out / "m1.sdf"))
    w.write(m1)
    w.close()
    (cf_out / "report.json").write_text(
        json.dumps(
            {
                "id": "m1",
                "engines": {
                    "boltz": {
                        "status": "ok",
                        "affinity_pred_value": -2.0,
                        "affinity_probability_binary": 0.91,
                        "iptm": 0.88,
                        "ligand_sdf": "m1.sdf",
                    },
                    "openfold3": {"status": "ok", "iptm": 0.85, "ligand_sdf": "m1.sdf"},
                },
            }
        )
    )
    ec_cf, rep_cf = ingest_cofoldkit(
        run_dir, tmp_path / "cf_out", run_posebusters=False
    )
    assert ec_cf == 0
    reg = pd.read_csv(run_dir / "molecules.csv")
    assert float(reg.loc[reg["mol_idx"] == "m1", "cofold_pic50"].iloc[0]) == 8.0
    assert (
        bool(reg.loc[reg["mol_idx"] == "m1", "cofold_inchikey27_preserved"].iloc[0])
        is True
    )
    assert (run_dir / "burette_structures.json").is_file()

    # RetroKit export + silent-failure ingest audit (empty round_trip -> exit code 2!)
    rk_exp = export_for_retrokit(run_dir, tmp_path / "rk_exp", top_n=4)
    assert rk_exp["casp_specs_exported"] == 4
    assert "molab" in rk_exp["forbidden_compute_pools"]

    bad_rep = tmp_path / "m1_bad_report.json"
    bad_rep.write_text(
        json.dumps(
            {
                "schema_version": "retrokit-report-v1",
                "target_smiles": "CC(=O)Nc1ccc(C)cc1",
                "summary": {
                    "routes_total": 2,
                    "routes_solved": 2,
                    "best_lls": 3,
                    "evidence": {"unscored": 4},
                    "round_trip": {},
                },
                "routes": [],
            }
        )
    )
    ec_rk, rep_rk = ingest_retrokit(run_dir, bad_rep)
    assert ec_rk == EXIT_PARTIAL
    assert len(rep_rk["silent_failures"]) == 1

    # Pareto selection with protected OOD novelty quota
    reg = pd.read_csv(run_dir / "molecules.csv")
    reg["admet_ood_zone"] = ["In-Domain", "In-Domain", "Out-of-Domain", "In-Domain"]
    reg["admet_prob_in_window"] = [0.9, 0.85, 0.2, 0.8]
    reg["cofold_pic50"] = [7.0, 6.5, 8.5, 6.0]
    reg.to_csv(run_dir / "molecules.csv", index=False)
    sel = select_candidates(
        run_dir,
        n_select=3,
        pareto=True,
        ood_quota=0.34,
        max_per_scaffold=2,
        max_per_cluster=2,
    )
    assert sel["mode"] == "pareto"
    assert sel["ood_novelty_quota_filled"] >= 1
    selected_ids = {r["mol_idx"] for r in sel["selected"]}
    assert "m3" in selected_ids


def test_three_point_calibrate_and_policy_cli(tmp_path: Path):
    act_csv = tmp_path / "act.csv"
    pd.DataFrame(
        [
            {"mol_idx": "vor", "smiles": "O=C(CCCCCCC(=O)Nc1ccccc1)NO"},
            {"mol_idx": "asp", "smiles": "CC(=O)Oc1ccccc1C(=O)O"},
        ]
    ).to_csv(act_csv, index=False)
    cal = calibrate_preset(
        act_csv, preset_name="hit-triage", lilly_backend="rdkit_compat"
    )
    assert cal["approved_drugs_benchmark"]["reference_count"] >= 20
    assert cal["approved_drugs_benchmark"]["survival_rate"] >= 0.90
    assert "unique_kills_by_rule" in cal["actives"]

    pol_out = tmp_path / "cli_policy.toml"
    r = runner.invoke(
        funnelkit_app,
        [
            "policy",
            "init",
            "--modality",
            "covalent",
            "--route",
            "cns",
            "--stage",
            "lead-opt",
            "--assay",
            "spr",
            "--out",
            str(pol_out),
        ],
    )
    assert r.exit_code == 0
    assert pol_out.is_file()
    r_show = runner.invoke(funnelkit_app, ["policy", "show", str(pol_out), "--json"])
    assert r_show.exit_code == 0
    assert json.loads(r_show.stdout)["assay"] == "spr"
