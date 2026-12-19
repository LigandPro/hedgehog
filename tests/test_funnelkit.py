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
    assert len(json.loads(r_pre.stdout)) == 8

    r_ins = runner.invoke(
        funnelkit_app,
        ["inspect", "C=CC(=O)Nc1ccccc1", "--allow-warhead", "acrylamide", "--json"],
    )
    assert r_ins.exit_code == 0
    ins = json.loads(r_ins.stdout)
    assert ins["count"] == 1
    assert ins["molecules"][0]["alerts"]["warhead_masked"] is True
