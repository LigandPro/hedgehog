"""Regression tests locking in medicinal chemistry hygiene and cross-tool contracts."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

from hedgehog.funnelkit.crosscheck import (
    ADMET_PANELS_BY_ROUTE,
    apply_admetforge_predictions,
    estimate_prob_in_window,
)
from hedgehog.funnelkit.ecosystem import (
    _compute_consensus_rmsd,
    export_for_cofoldkit,
    export_for_retrokit,
    ingest_cofoldkit,
    ingest_retrokit,
    strip_rlt_chelator_to_vector,
)
from hedgehog.funnelkit.engine import calibrate_preset, run_funnel, standardize_molecule
from hedgehog.funnelkit.medchem_scores import compute_physichem_and_medchem_scores
from hedgehog.funnelkit.modality import detect_modality
from hedgehog.funnelkit.presets import get_preset, resolve_policy
from hedgehog.funnelkit.ring_systems import (
    count_true_undefined_stereocenters,
    evaluate_ring_systems,
    has_bredt_violation,
)
from hedgehog.funnelkit.selection import compute_pareto_axes, select_pareto_shortlist


def test_salt_neutralization_and_azide_normalization():
    m_f, s_f, _ = standardize_molecule("CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1")
    m_fh, s_fh, _ = standardize_molecule(
        "C[NH2+]CCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1.[Cl-]"
    )
    assert s_f == s_fh
    assert Chem.GetFormalCharge(m_fh) == 0
    sc_f = compute_physichem_and_medchem_scores(m_f)
    sc_fh = compute_physichem_and_medchem_scores(m_fh)
    assert sc_f["ionization_class"] == sc_fh["ionization_class"] == "strong_base"
    assert sc_f["cad_risk_tier"] == sc_fh["cad_risk_tier"] == "high"
    assert sc_f["herg_risk_proxy"] == sc_fh["herg_risk_proxy"] == "high"

    m_ib, _, _ = standardize_molecule("CC(C)Cc1ccc(C(C)C(=O)[O-])cc1.[Na+]")
    assert Chem.GetFormalCharge(m_ib) == 0

    m_tio, _, _ = standardize_molecule(
        "C[N+]1(C)[C@H]2C[C@H](OC(=O)C(O)(c3cccs3)c3cccs3)C[C@@H]1[C@H]1O[C@@H]21"
    )
    assert Chem.GetFormalCharge(m_tio) == 1
    sc_tio = compute_physichem_and_medchem_scores(m_tio)
    assert sc_tio["ionization_class"] == "quaternary_cation"
    assert sc_tio["cns_mpo"] < 3.0

    _, s_az, _ = standardize_molecule("COc1ccc([N-][N+]#N)cc1")
    assert "N=[N+]=[N-]" in s_az


def test_wiseman_bredt_ring_tautomers_and_bridged_cage_stereocenters():
    # Stable bridged alkenes must NOT trigger Bredt
    for smi in (
        "CC1=CC[C@@H]2C[C@H]1C2(C)C",  # alpha-pinene
        "C1=CC2CCC1CC2",  # bicyclo[2.2.2]oct-2-ene
        "C1=CC2C=CC1C=C2",  # barrelene
        "C1=CN2CCC1CC2",  # quinuclidin-2-ene
        "CCC(C)(O)[C@H]1C[C@@]23C=C[C@@]1(OC)[C@H]1Oc4c(O)ccc5c4[C@@]21CCN(C)[C@H]3C5",  # etorphine
    ):
        viol, _ = has_bredt_violation(Chem.MolFromSmiles(smi))
        assert viol is False, f"False Bredt positive on {smi}"

    # Anti-Bredt strained bridgehead alkenes MUST trigger Bredt
    for smi in (
        "C1=C2CCC(C1)C2",  # norborn-1-ene
        "C1=C2CCC(CC1)CC2",  # bicyclo[2.2.2]oct-1-ene
        "C1=C2CC3CC1CC(C2)C3",  # adamant-1-ene
        "C1=C2CCC(CCC2)C1",  # bicyclo[3.2.2]non-1-ene on 2C bridge
    ):
        viol, _ = has_bredt_violation(Chem.MolFromSmiles(smi))
        assert viol is True, f"Missed anti-Bredt violator {smi}"

    # Tautomer-aware ChEMBL RingSystems lookup
    for smi in (
        "Cc1ccc(-n2nccn2)c(C(=O)N2CCN(c3nc4ccccc4o3)CC[C@H]2C)c1",  # suvorexant
        "COc1ccc(C(=O)N2CCC[C@@]2(C)c2nc3cc(Cl)ccc3[nH]2)c(-n2nccn2)c1",  # daridorexant
        "Cc1ccc(Nc2nccc(N(C)c3ccc4c(C)n(C)nc4c3)n2)cc1S(N)(=O)=O",  # pazopanib
    ):
        rs = evaluate_ring_systems(Chem.MolFromSmiles(smi))
        assert rs["ring_system_unseen_non_macrocycle_count"] == 0

    none_rs = evaluate_ring_systems(None)
    assert "ring_system_unseen_non_macrocycle_count" in none_rs
    assert "unseen_non_macrocycle_ring_systems" in none_rs

    # Bridged-cage stereocenter count
    for smi in (
        "NC12CC3CC(CC(C3)C1)C2",  # amantadine
        "CC12CC3CC(C)(C1)CC(N)(C3)C2",  # memantine
        "N#C[C@@H]1CCCN1C(=O)CNC12CC3CC(CC(O)(C3)C1)C2",  # vildagliptin
        "O=C(O)C12CC(C1)(C2)c1ccccc1",  # bicyclo[1.1.1]pentane
    ):
        assert count_true_undefined_stereocenters(Chem.MolFromSmiles(smi)) == 0
    assert (
        count_true_undefined_stereocenters(Chem.MolFromSmiles("CC1(C)C2CCC1(C)C(=O)C2"))
        == 1
    )


def test_micro_pka_cad_herg_phototox_and_imhb():
    amio = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("CCCCc1oc2ccccc2c1C(=O)c1cc(I)c(OCCN(CC)CC)c(I)c1")
    )
    assert amio["cad_risk_tier"] == "high"
    assert amio["herg_risk_proxy"] == "high"

    tam = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles(r"CC/C(=C(\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1")
    )
    assert tam["cad_risk_tier"] == "high"

    for smi in (
        "NC(=N)c1ccccc1",  # benzamidine
        "CN(C)C(=N)NC(=N)N",  # metformin
        "Cc1nc[nH]c1CSCCNC(=NC)NC#N",  # cimetidine
    ):
        sc = compute_physichem_and_medchem_scores(Chem.MolFromSmiles(smi))
        assert sc["ionization_class"] != "polycation"

    cipro = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O")
    )
    assert cipro["phototoxicity_risk"] is True

    resorcinol = compute_physichem_and_medchem_scores(
        Chem.MolFromSmiles("Oc1cccc(O)c1")
    )
    assert resorcinol["imhb_count"] == 0


def test_fda_drugs_genotox_exempt_smarts_and_covalent_warheads(tmp_path: Path):
    def _run_one(name: str, smi: str, **kwargs) -> pd.Series:
        inp = tmp_path / f"{name}.csv"
        out = tmp_path / f"out_{name}"
        inp.write_text(f"smiles,mol_idx\n{smi},{name}\n")
        run_funnel(inp, out, **kwargs)
        return pd.read_csv(out / "molecules.csv").iloc[0]

    # Approved drugs must survive (PG/tautomer/stereo/modality/covalent fixes)
    for name, smi, kw in (
        (
            "suvorexant",
            "Cc1ccc(-n2nccn2)c(C(=O)N2CCN(c3nc4ccccc4o3)CC[C@H]2C)c1",
            {"preset_name": "lead-opt"},
        ),
        (
            "pazopanib",
            "Cc1ccc(Nc2nccc(N(C)c3ccc4c(C)n(C)nc4c3)n2)cc1S(N)(=O)=O",
            {"preset_name": "lead-opt"},
        ),
        (
            "vildagliptin",
            "N#C[C@@H]1CCCN1C(=O)CNC12CC3CC(CC(O)(C3)C1)C2",
            {"preset_name": "auto"},
        ),
        (
            "amantadine",
            "NC12CC3CC(CC(C3)C1)C2",
            {"preset_name": "fragment-ro3"},
        ),
        (
            "memantine",
            "CC12CC3CC(C)(C1)CC(N)(C3)C2",
            {"preset_name": "fragment-ro3"},
        ),
        (
            "clotrimazole",
            "Clc1ccccc1C(c1ccccc1)(c1ccccc1)n1ccnc1",
            {"preset_name": "lead-opt"},
        ),
        (
            "thalidomide",
            "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",
            {"preset_name": "lead-opt"},
        ),
        (
            "vorinostat",
            "O=C(CCCCCCC(=O)Nc1ccccc1)NO",
            {"preset_name": "auto", "exempt_smarts": ["hydroxamate"]},
        ),
        (
            "tofacitinib",
            "C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12",
            {"preset_name": "auto"},
        ),
        (
            "venetoclax",
            "CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCOCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1",
            {"preset_name": "auto"},
        ),
        (
            "lu_psma_617",
            "[Lu+3].O=C([O-])CN1CCN(CC(=O)[O-])CCN(CC(=O)[O-])CCN(CC(=O)NC[C@H]2CC[C@H](CNC(=O)[C@H](Cc3ccc4ccccc4c3)NC(=O)CCCC[C@H](NC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-])CC2)CC1",
            {"preset_name": "peptide-rlt"},
        ),
        (
            "afatinib",
            "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
            {"preset_name": "covalent"},
        ),
        (
            "adagrasib",
            "C=C(F)C(=O)N1CCN(c2nc(OC[C@@H]3CCCN3C)nc3c2CCN(c2cccc4cccc(Cl)c24)C3)CC1",
            {"preset_name": "covalent"},
        ),
        (
            "acalabrutinib",
            "CC#CC(=O)N1CCC[C@H]1c1nc(-c2ccc(C(=O)Nc3ccccn3)cc2)c2c(N)nccn12",
            {"preset_name": "covalent"},
        ),
        ("nitrile_so2f", "N#Cc1ccc(S(=O)(=O)F)cc1", {"preset_name": "covalent"}),
        (
            "levodopa",
            "N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O",
            {"preset_name": "hit-triage", "exempt_smarts": ["catechol"]},
        ),
        (
            "captopril",
            "C[C@H](CS)C(=O)N1CCC[C@H]1C(=O)O",
            {"preset_name": "lead-opt", "exempt_smarts": ["thiol"]},
        ),
        (
            "panobinostat",
            "Cc1c(CCNCCc2ccc(/C=C/C(=O)NO)cc2)c2ccccc2[nH]1",
            {"preset_name": "lead-opt", "exempt_smarts": ["hydroxamate"]},
        ),
        (
            "nifedipine",
            "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]",
            {"preset_name": "lead-opt", "exempt_smarts": ["nitro"]},
        ),
    ):
        row = _run_one(name, smi, **kw)
        assert bool(row["survived"]) is True, f"{name} failed: {row['failed_rules']}"

    assert (
        detect_modality(
            Chem.MolFromSmiles("O=C(CCCCCCC(=O)Nc1ccccc1)NO")
        ).primary_modality
        == "small_molecule"
    )
    # Non-covalent tofacitinib must stay small_molecule
    assert (
        detect_modality(
            Chem.MolFromSmiles("C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12")
        ).primary_modality
        == "small_molecule"
    )

    # Mutagens / carcinogens / azide resonance / genotox bypass attempt MUST fail
    for name, smi, kw in (
        ("azide_res", "COc1ccc([N-][N+]#N)cc1", {"preset_name": "lead-opt"}),
        (
            "hydrazide_bypass",
            "NNS(=O)(=O)c1ccccc1",
            {"preset_name": "lead-opt", "exempt_smarts": ["sulfonamide"]},
        ),
        ("udmh", "NN(Cc1ccccc1)Cc1ccccc1", {"preset_name": "lead-opt"}),
        ("4_aminobiphenyl", "Nc1ccc(-c2ccccc2)cc1", {"preset_name": "lead-opt"}),
        ("hydroxylamine", "ONc1ccc(Cl)cc1", {"preset_name": "lead-opt"}),
        ("dimethyl_sulfate", "COS(=O)(=O)OC", {"preset_name": "lead-opt"}),
        ("aryl_diazonium", "Clc1ccc([N+]#N)cc1", {"preset_name": "lead-opt"}),
    ):
        row = _run_one(name, smi, **kw)
        assert bool(row["survived"]) is False, f"{name} should have been rejected"


def test_preset_aliases_policy_toml_preservation_and_fda_calibration(tmp_path: Path):
    for alias, target in (
        ("fragment", "fragment-ro3"),
        ("protac", "macrocycle-bro5"),
        ("peptide", "peptide-rlt"),
        ("rlt-chelator", "peptide-rlt"),
    ):
        assert get_preset(alias).name == target

    custom_toml = tmp_path / "custom.toml"
    custom_toml.write_text(
        "name = 'custom'\ndescription = 'c'\nselection_reason = 'c'\n"
        "[axes]\nmodality = 'small-molecule'\nroute = 'oral'\nstage = 'lead-opt'\nassay = 'unknown'\n"
        "[invariants]\nlilly_demerit_cutoff = 75\nmax_undefined_stereo = 0\n"
        "[alert_families]\nassay_interference = 'hard_reject'\ndevelopability_risk = 'off'\n"
        "[descriptor_bounds]\nmw_min = 150.0\nmw_max = 480.0\n"
        "[ranking_weights]\nqed = 0.8\nstock_bonus = 0.2\n"
    )
    pol = resolve_policy(policy_path=custom_toml, exempt_smarts=["tetrazole"])
    assert pol.lilly_demerit_cutoff == 75
    assert pol.max_undefined_stereo == 0
    assert pol.descriptor_bounds["mw"] == (150.0, 480.0)
    assert pol.family_modes["assay_interference"] == "hard_reject"
    assert pol.family_modes["developability_risk"] == "off"
    assert pol.ranking_weights == {"qed": 0.8, "stock_bonus": 0.2}

    ref_path = (
        Path(__file__).resolve().parents[1]
        / "src/hedgehog/funnelkit/data/approved_drugs_ref.json"
    )
    drugs = {d["name"]: d["smiles"] for d in json.loads(ref_path.read_text())["drugs"]}
    assert (
        rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(drugs["rivaroxaban"]))
        == "C19H18ClN3O5S"
    )
    assert (
        rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(drugs["pacritinib"]))
        == "C28H32N4O3"
    )
    assert (
        rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(drugs["cyclosporine_a"]))
        == "C62H111N11O12"
    )

    act = tmp_path / "act.csv"
    act.write_text("smiles,mol_idx\nCC(=O)Oc1ccccc1C(=O)O,aspirin\n")
    for pname in ("fragment-ro3", "cns", "macrocycle-bro5", "peptide-rlt"):
        bench = calibrate_preset(act, preset_name=pname)["approved_drugs_benchmark"]
        assert bench["benchmark_status"] == "ok"
        assert bench["overall_fpr"] == 0.0
        assert "sample_rejected" in bench


def test_admetforge_v2_contract_and_bernoulli_probabilities():
    assert "openadmet_expansionrx__logd" in ADMET_PANELS_BY_ROUTE["oral"]
    assert "b3db_full_bbb_cls" in ADMET_PANELS_BY_ROUTE["cns"]
    assert estimate_prob_in_window(0.0, None, None, None, 0.5, is_binary=True) == 1.0
    assert estimate_prob_in_window(0.99, None, None, None, 0.5, is_binary=True) == 0.01

    df = pd.DataFrame(
        [
            {
                "mol_idx": "c1",
                "n_arom_rings": 2,
                "mw": 350.0,
                "clogp": 2.5,
                "tpsa": 60.0,
                "hbd": 1,
                "pfi": 4.5,
                "pfi_risk_tier": "low",
            },
            {
                "mol_idx": "c2",
                "n_arom_rings": 3,
                "mw": 420.0,
                "clogp": 3.5,
                "tpsa": 70.0,
                "hbd": 1,
                "pfi": 6.5,
                "pfi_risk_tier": "moderate",
            },
        ]
    )
    rows = [
        {
            "row_id": "c1",
            "endpoint_id": "openadmet_expansionrx__logd",
            "prediction": 2.1,
            "lower_90": 1.3,
            "upper_90": 2.9,
            "ood_zone": "ID",
            "abstain": False,
        },
        {
            "row_id": "c1",
            "endpoint_id": "unitox_cardiotoxicity",
            "prediction": 0.85,
            "calibrated_probability": 0.85,
            "task_type": "binary_classification",
            "ood_zone": "ID",
            "abstain": False,
        },
        {
            "row_id": "c2",
            "endpoint_id": "openadmet_expansionrx__logd",
            "prediction": 4.5,
            "lower_90": 3.0,
            "upper_90": 6.0,
            "ood_zone": "Severe-OOD",
            "abstain": False,
        },
    ]
    out = apply_admetforge_predictions(df, rows, route="oral")
    assert out.iloc[0]["admet_logd74"] == 2.1
    assert bool(out.iloc[0]["admet_high_conf_in_domain_tox"]) is True
    assert out.iloc[1]["admet_ood_zone"] == "Severe-OOD"
    assert "ood" in str(out.iloc[1]["admet_policy_bucket"]).lower()
    assert out.iloc[1]["admet_logd74"] == 4.5
    assert not out.iloc[1]["admet_ranking_eligible"]
    assert out.iloc[1]["pfi"] == 6.5 and out.iloc[1]["pfi_risk_tier"] == "moderate"


def test_cofoldkit_v2_cif_pocket_rmsd_and_retrokit_contracts(tmp_path: Path):
    lu_psma = "[Lu+3].O=C([O-])CN1CCN(CC(=O)[O-])CCN(CC(=O)[O-])CCN(CC(=O)NC[C@H]2CC[C@H](CNC(=O)[C@H](Cc3ccc4ccccc4c3)NC(=O)CCCC[C@H](NC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-])CC2)CC1"
    lu_tate = "[Lu+3].O=C([O-])CN1CCN(CC(=O)[O-])CCN(CC(=O)[O-])CCN(CC(=O)N[C@H](Cc2ccccc2)C(=O)N[C@@H]2CSSC[C@H](NC(=O)[C@H](C(O)C)NC(=O)[C@@H](CCCCN)NC(=O)[C@H](Cc3c[nH]c4ccccc34)NC(=O)[C@H](Cc3ccc(O)cc3)NC2=O)C(=O)N[C@@H](C(O)C)C(=O)[O-])CC1"
    vec_psma, _ = strip_rlt_chelator_to_vector(lu_psma)
    vec_tate, _ = strip_rlt_chelator_to_vector(lu_tate)
    assert not vec_psma.startswith("CC(=O)N")
    assert not vec_tate.startswith("CC(=O)N")
    assert Chem.GetFormalCharge(Chem.MolFromSmiles(vec_psma)) == 0
    assert Chem.GetFormalCharge(Chem.MolFromSmiles(vec_tate)) == 0

    # NO-FIT RMSD on 42.16 A translated SDF pose must NOT return 0.0
    qmol = Chem.AddHs(Chem.MolFromSmiles("c1ccc2ncccc2c1"))
    AllChem.EmbedMolecule(qmol, randomSeed=42)
    qmol2 = Chem.Mol(qmol)
    for i in range(qmol2.GetNumAtoms()):
        p = qmol2.GetConformer().GetAtomPosition(i)
        qmol2.GetConformer().SetAtomPosition(i, (p.x + 42.16, p.y, p.z))
    s1, s2 = tmp_path / "p1.sdf", tmp_path / "p2.sdf"
    w1 = Chem.SDWriter(str(s1))
    w1.write(qmol)
    w1.close()
    w2 = Chem.SDWriter(str(s2))
    w2.write(qmol2)
    w2.close()
    assert (
        abs(_compute_consensus_rmsd([s1, s2], ref_smiles="c1ccc2ncccc2c1") - 42.16)
        < 0.05
    )

    def _write_cif(path: Path, rot: np.ndarray, trans: np.ndarray, shift: np.ndarray):
        ca_pts = np.array(
            [
                [0.0, 0.0, 5.0],
                [3.8, 0.0, 5.0],
                [7.6, 0.0, 5.0],
                [0.0, 3.8, 5.0],
                [3.8, 3.8, 5.0],
                [7.6, 3.8, 5.0],
                [0.0, 0.0, -5.0],
                [3.8, 0.0, -5.0],
            ]
        )
        lines = [
            "data_m",
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.id",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_seq_id",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
        ]
        aid = 1
        for idx, pt in enumerate(ca_pts, start=1):
            p = pt @ rot.T + trans
            lines.append(
                f"ATOM {aid} C CA ALA A {idx} {p[0]:.3f} {p[1]:.3f} {p[2]:.3f}"
            )
            aid += 1
        noh = Chem.RemoveHs(qmol)
        for k in range(noh.GetNumAtoms()):
            a = noh.GetAtomWithIdx(k)
            p = (
                np.array(list(noh.GetConformer().GetAtomPosition(k))) + shift
            ) @ rot.T + trans
            lines.append(
                f"HETATM {aid} {a.GetSymbol()} {a.GetSymbol()}{k + 1} LIG L 1 {p[0]:.3f} {p[1]:.3f} {p[2]:.3f}"
            )
            aid += 1
        path.write_text("\n".join(lines) + "\n")

    rot90 = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    c1, c2, c3 = tmp_path / "b.cif", tmp_path / "p.cif", tmp_path / "o.cif"
    _write_cif(c1, np.eye(3), np.zeros(3), np.zeros(3))
    _write_cif(c2, rot90, np.array([20.0, -15.0, 7.0]), np.zeros(3))
    _write_cif(c3, rot90, np.array([20.0, -15.0, 7.0]), np.array([5.0, 0.0, 0.0]))
    assert _compute_consensus_rmsd([c1, c2], ref_smiles="c1ccc2ncccc2c1") < 0.02
    assert (
        abs(_compute_consensus_rmsd([c1, c3], ref_smiles="c1ccc2ncccc2c1") - 5.0) < 0.05
    )

    reg_csv = tmp_path / "molecules.csv"
    q_ik27 = Chem.MolToInchiKey(Chem.MolFromSmiles("c1ccc2ncccc2c1"))
    pd.DataFrame(
        [
            {
                "mol_idx": "mol_q",
                "smiles_std": "c1ccc2ncccc2c1",
                "inchikey_27": q_ik27,
                "n_heavy_atoms": 10,
                "est_logd74": 2.0,
                "survived": True,
                "composite_score": 0.9,
                "modality": "small_molecule",
            },
            {
                "mol_idx": "lu_psma",
                "smiles_std": lu_psma,
                "inchikey_27": Chem.MolToInchiKey(Chem.MolFromSmiles(lu_psma)),
                "n_heavy_atoms": 70,
                "est_logd74": -2.0,
                "survived": True,
                "composite_score": 0.8,
                "modality": "rlt_chelator",
                "peptide_chain_length": 1,
            },
            {
                "mol_idx": "lu_tate",
                "smiles_std": lu_tate,
                "inchikey_27": Chem.MolToInchiKey(Chem.MolFromSmiles(lu_tate)),
                "n_heavy_atoms": 95,
                "est_logd74": -3.0,
                "survived": True,
                "composite_score": 0.7,
                "modality": "rlt_chelator",
                "peptide_chain_length": 8,
            },
        ]
    ).to_csv(reg_csv, index=False)

    fa = tmp_path / "rec.fasta"
    fa.write_text(">chainA\nMKTAYIAK\nLEERLG\n")
    exp_fa = export_for_cofoldkit(reg_csv, tmp_path / "cf_fa", protein=str(fa))
    assert (
        pd.read_csv(exp_fa["artifacts"]["batch_manifest_csv"]).iloc[0]["protein"]
        == "MKTAYIAKLEERLG"
    )
    assert " -- -bop " in exp_fa["recommended_commands"]["consensus_batch"]

    af3 = tmp_path / "rec.json"
    af3.write_text(
        json.dumps(
            {
                "name": "rec",
                "sequences": [{"protein": {"id": "A", "sequence": "MKTAYIAK"}}],
            }
        )
    )
    exp_af3 = export_for_cofoldkit(reg_csv, tmp_path / "cf_af3", af3_json=str(af3))
    bm_af3 = pd.read_csv(exp_af3["artifacts"]["batch_manifest_csv"])
    assert "smiles" not in bm_af3.columns
    assert (
        len(json.loads(Path(bm_af3.iloc[0]["af3_json"]).read_text())["sequences"]) == 2
    )

    cf_dir = tmp_path / "cf_out" / "mol_q"
    cf_dir.mkdir(parents=True)
    (cf_dir / "report.json").write_text(
        json.dumps(
            {
                "schema_version": "cofolding-report-v2",
                "name": "mol_q",
                "engines": [
                    {"engine": "boltz", "status": "ok"},
                    {"engine": "protenix", "status": "failed", "error": "OOM"},
                ],
                "samples": [
                    {
                        "engine": "boltz",
                        "cif": str(c1),
                        "iptm": 0.81,
                        "affinity_pred_value": -1.8,
                    },
                    {"engine": "openfold3", "cif": str(c2), "iptm": 0.79},
                ],
            }
        )
    )
    ec, _ = ingest_cofoldkit(reg_csv, tmp_path / "cf_out", run_posebusters=False)
    rq = pd.read_csv(reg_csv).set_index("mol_idx").loc["mol_q"]
    assert (
        ec == 2
        and rq["cofold_pic50"] == 7.8
        and rq["cofold_iptm"] == 0.81
        and bool(rq["cofold_inchikey27_preserved"]) is True
    )

    rk_exp = export_for_retrokit(reg_csv, tmp_path / "rk_exp")
    assert rk_exp["spps_bypassed_count"] == 1
    assert list(pd.read_csv(rk_exp["artifacts"]["spps_csv"])["mol_idx"]) == ["lu_tate"]
    psma_spec = yaml.safe_load(
        (Path(rk_exp["artifacts"]["specs_dir"]) / "lu_psma.yaml").read_text()
    )
    assert psma_spec["stocks"] == ["bld", "public_catalogues"]

    rk_dir = tmp_path / "rk_reports" / "lu_psma"
    rk_dir.mkdir(parents=True)
    (rk_dir / "report.json").write_text(
        json.dumps(
            {
                "schema_version": "retrokit-report-v1",
                "parameters": None,
                "target_smiles": vec_psma,
                "summary": {
                    "routes_total": 4,
                    "routes_solved": 4,
                    "best_lls": 3,
                    "min_steps": 3,
                    "evidence": {"strong": 4},
                    "round_trip": {"confirmed": 4, "not_confirmed": 0},
                },
            }
        )
    )
    ec_rk, _ = ingest_retrokit(reg_csv, tmp_path / "rk_reports")
    assert ec_rk == 0
    assert (
        pd.read_csv(reg_csv)
        .set_index("mol_idx")
        .loc["lu_psma", "retro_round_trip_pass_rate"]
        == 1.0
    )


def test_pareto_monotonic_synthesis_acyclic_diversity_and_ood_qc_gate():
    df_syn = pd.DataFrame(
        [
            {
                "mol_idx": "bad10",
                "retro_status": "solved",
                "retro_best_lls": 10,
                "retro_round_trip_pass_rate": 0.0,
                "sa_score": 3.0,
            },
            {
                "mol_idx": "med7",
                "retro_status": "solved",
                "retro_best_lls": 7,
                "retro_round_trip_pass_rate": 0.1,
                "sa_score": 3.0,
            },
            {"mol_idx": "sa8", "retro_status": "unsolved", "sa_score": 8.0},
            {"mol_idx": "sa55", "retro_status": "unsolved", "sa_score": 5.5},
        ]
    )
    ax = compute_pareto_axes(df_syn).set_index("mol_idx")["axis_synthesis"]
    assert ax["med7"] > ax["bad10"]
    assert ax["sa55"] > ax["sa8"]

    acyc = [
        "CCCCCCC(=O)O",
        "CC(C)CC(N)C(=O)O",
        "CCN(CC)CCOC(=O)C",
        "CCOCCOCCOC",
        "CCC(O)CC(O)CC",
        "CC(=O)NCC(=O)NC",
        "CCCCSC(=O)N",
        "CC(F)(F)CCC(=O)N",
    ]
    df_a = pd.DataFrame(
        [
            {
                "mol_idx": f"l{i}",
                "smiles_std": s,
                "murcko_smiles": None,
                "survived": True,
                "qed": 0.6,
                "composite_score": 0.7 - i * 0.01,
                "pfi": 3.0,
                "sa_score": 2.5,
            }
            for i, s in enumerate(acyc)
        ]
    )
    assert (
        len(
            select_pareto_shortlist(
                df_a, n_select=6, max_per_scaffold=2, max_per_cluster=2
            )
        )
        == 6
    )

    df_ood = pd.DataFrame(
        [
            {
                "mol_idx": "ood_junk",
                "smiles_std": "Cc1ccccc1",
                "murcko_smiles": "c1ccccc1",
                "survived": True,
                "admet_ood_zone": "Severe-OOD",
                "admet_high_conf_in_domain_tox": True,
                "cofold_posebusters_pass": False,
                "cofold_inchikey27_preserved": False,
                "cofold_pic50": 8.0,
                "qed": 0.7,
                "composite_score": 0.7,
                "pfi": 4.0,
                "sa_score": 2.5,
            },
            {
                "mol_idx": "ood_clean",
                "smiles_std": "CCc1ccncc1",
                "murcko_smiles": "c1ccncc1",
                "survived": True,
                "admet_ood_zone": "Severe-OOD",
                "admet_high_conf_in_domain_tox": False,
                "cofold_posebusters_pass": True,
                "cofold_inchikey27_preserved": True,
                "cofold_pic50": 8.2,
                "cofold_iptm": 0.85,
                "qed": 0.7,
                "composite_score": 0.7,
                "pfi": 4.0,
                "sa_score": 2.5,
            },
            {
                "mol_idx": "id_lead_1",
                "smiles_std": "COc1ccccc1",
                "murcko_smiles": "c1ccccc1",
                "survived": True,
                "admet_ood_zone": "ID",
                "admet_high_conf_in_domain_tox": False,
                "cofold_posebusters_pass": True,
                "cofold_inchikey27_preserved": True,
                "cofold_pic50": 8.4,
                "cofold_iptm": 0.88,
                "qed": 0.8,
                "composite_score": 0.85,
                "pfi": 3.5,
                "sa_score": 2.0,
            },
            {
                "mol_idx": "id_lead_2",
                "smiles_std": "Fc1ccccc1",
                "murcko_smiles": "c1ccccc1",
                "survived": True,
                "admet_ood_zone": "ID",
                "admet_high_conf_in_domain_tox": False,
                "cofold_posebusters_pass": True,
                "cofold_inchikey27_preserved": True,
                "cofold_pic50": 8.3,
                "cofold_iptm": 0.86,
                "qed": 0.78,
                "composite_score": 0.82,
                "pfi": 3.6,
                "sa_score": 2.1,
            },
        ]
    )
    sel = select_pareto_shortlist(
        df_ood, n_select=3, max_per_scaffold=2, max_per_cluster=2, ood_quota=0.33
    )
    assert "ood_junk" not in set(sel["mol_idx"])
    assert (
        sel.set_index("mol_idx").loc["ood_clean", "selection_slot"]
        == "ood_novelty_quota"
    )
