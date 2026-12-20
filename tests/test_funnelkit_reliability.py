import csv
import json
from pathlib import Path

import pytest
from rdkit import Chem

from hedgehog.funnelkit import engine
from hedgehog.funnelkit.ecosystem import export_for_retrokit, ingest_retrokit
from hedgehog.funnelkit.identity import read_registry
from hedgehog.funnelkit.policy import infer_batch_modality

ASA = "CC(=O)Oc1ccccc1C(=O)O"
OTHER = "CC(=O)Nc1ccc(O)cc1"


@pytest.fixture
def library(tmp_path):
    src = tmp_path / "library.csv"
    src.write_text(f"mol_idx,smiles\n001,{ASA}\n002,{OTHER}\n")
    return src


def test_independent_run_and_content_checked_resume(library, tmp_path, monkeypatch):
    out = tmp_path / "run"

    def forbidden(*args, **kwargs):
        pytest.fail("standalone run attempted external access")

    monkeypatch.setattr(engine, "load_settings", forbidden)
    monkeypatch.setattr(engine, "run_admetforge_crosscheck", forbidden)
    args = dict(standalone=True, preset_name="hts-triage")
    rc, report = engine.run_funnel(library, out, **args)
    assert rc == 0 and not report["crosschecks"] and not report["stock_sources"]
    assert engine.run_funnel(library, out, resume=True, **args)[1]["resumed_from_cache"]
    with pytest.raises(ValueError, match="standalone"):
        engine.run_funnel(library, out, crosschecks=["predicate-kit"], **args)
    with pytest.raises(ValueError, match="resume"):
        engine.run_funnel(library, out, resume=True, standalone=True, preset_name="cns")
    original = library.read_text()
    library.write_text(original.replace("001", "003"))
    with pytest.raises(ValueError, match="resume"):
        engine.run_funnel(library, out, resume=True, **args)
    library.write_text(original)
    registry = out / "molecules.csv"
    assert read_registry(registry)["mol_idx"].tolist() == ["001", "002"]
    selected = engine.select_candidates(out, n_select=2, out_dir=tmp_path / "selected")
    assert {m["mol_idx"] for m in selected["selected"]} == {"001", "002"}
    registry.write_text("changed")
    with pytest.raises(ValueError, match="resume"):
        engine.run_funnel(library, out, resume=True, **args)


def test_id_collisions(library, tmp_path):
    library.write_text(library.read_text().replace("002", "001"))
    with pytest.raises(ValueError, match="duplicate"):
        engine.run_funnel(library, tmp_path / "duplicate")
    src = tmp_path / "jobs.csv"
    src.write_text(f"mol_idx,smiles_std,survived\na/b,{ASA},True\na_b,{OTHER},True\n")
    with pytest.raises(ValueError, match="collide"):
        export_for_retrokit(src, tmp_path / "jobs")


def test_report_needs_matching_chemical_identity(library, tmp_path):
    out = tmp_path / "run"
    engine.run_funnel(library, out, preset_name="hts-triage", standalone=True)
    path = tmp_path / "report.json"

    def submit(name, smi):
        path.write_text(
            json.dumps(
                dict(
                    schema_version="retrokit-report-v1",
                    parameters={"name": name},
                    target_smiles=smi,
                    summary=dict(
                        routes_total=1,
                        routes_solved=1,
                        round_trip={"confirmed": 1},
                        evidence={"strong": 1},
                    ),
                )
            )
        )
        return ingest_retrokit(out, path)

    assert submit("001", ASA)[0] == 0
    reg = out / "molecules.csv"
    snapshot = reg.read_bytes()
    for name, smi in [("001", OTHER), ("foreign", ASA), ("001", None), ("001", "CCO")]:
        rc, report = submit(name, smi)
        assert rc == 2 and report["ingested_count"] == 0
        assert reg.read_bytes() == snapshot
    assert submit("002", OTHER)[0] == 0
    assert [(x["mol_idx"], x["retro_status"]) for x in csv.DictReader(reg.open())] == [
        ("001", "solved"),
        ("002", "solved"),
    ]


def test_reference_identity_and_order_invariance():
    panel = json.loads(
        (Path(engine.__file__).parent / "data/approved_drugs_ref.json").read_text()
    )["drugs"]
    assert len({row["pubchem_cid"] for row in panel}) == len(panel)
    for row in panel:
        assert (
            Chem.MolToInchiKey(Chem.MolFromSmiles(row["smiles"])) == row["inchikey"]
        ), row["name"]
    macro = next(r["smiles"] for r in panel if r["name"] == "erythromycin")
    values = [ASA] * 201 + [macro] * 201
    assert infer_batch_modality(values) == infer_batch_modality(values[::-1])


@pytest.mark.parametrize("name", ["predicate-kit", "predict-kit", "admetforge"])
def test_external_only_when_requested(library, tmp_path, monkeypatch, name):
    from hedgehog.funnelkit.settings import FunnelKitSettings

    monkeypatch.setattr(engine, "load_settings", lambda *args: FunnelKitSettings())
    monkeypatch.setattr(FunnelKitSettings, "resolve_executable", lambda *args: None)
    rc, report = engine.run_funnel(
        library, tmp_path / "run", crosschecks=[name], preset_name="hts-triage"
    )
    assert rc == 2 and report["counts"]["survived"] == 2
    assert report["crosschecks"][0]["status"] == "degraded"


def test_external_prediction_pairing():
    from hedgehog.funnelkit.crosscheck import _validate_prediction_rows

    spec = {"001": ASA}
    row = dict(row_id="001", endpoint_id="logd", input_smiles=ASA, prediction=0.0)
    _validate_prediction_rows([row], spec, ["logd"])
    for rows in (
        [],
        [row, row],
        [dict(row, row_id="1")],
        [dict(row, input_smiles=OTHER)],
        [dict(row, prediction=None)],
    ):
        with pytest.raises(ValueError):
            _validate_prediction_rows(rows, spec, ["logd"])
