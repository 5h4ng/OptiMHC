"""MS2 prediction is shared by all rescoring experiments in an analysis."""

import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
from unittest.mock import patch

import mokapot
import pandas as pd
import pytest

from optimhc.core.pipeline import Pipeline
from optimhc.rescore.mokapot import to_mokapot_dataframe, write_pin


@pytest.fixture
def workflow(tmp_path, mzml_files, rescoring_candidates, koina):
    candidates = rescoring_candidates
    candidates.df.loc[1, "rank"] = 1  # Same rank and spectrum as the competing decoy.
    write_pin(candidates, tmp_path / "input.pin")
    mzml_files(
        {
            f"run_{run}.mzML": [
                (scan, 2, [100.0, 200.0], [100.0, intensity]) for scan in range(1, 301)
            ]
            for run, intensity in (("a", 30.0), ("b", 90.0))
        }
    )
    koina.return_value.model_inputs.update(
        collision_energies=([-1, 1], "FP32"), instrument_types=([-1, 1], "BYTES")
    )
    return {
        "inputType": "pin",
        "inputFile": ["input.pin"],
        "outputDir": "results",
        "mzmlDir": ".",
        "prediction": {
            "ms2": {
                "backend": "koina",
                "model": "AlphaPeptDeep_ms2_generic",
                "url": "example.invalid:8500",
                "ssl": False,
                "instrument": "QE",
                "collisionEnergy": 28,
            }
        },
        "featureGenerator": [{"name": "SpectralSimilarity"}],
        "experiments": [
            {"name": "all", "source": ["Original", "SpectralSimilarity"]},
            {"name": "subset", "features": ["score", "cosine_similarity"]},
        ],
        "rescore": {"trainFDR": 0.2, "testFDR": 0.2, "seed": 42},
        "toFlashLFQ": False,
        "saveModels": False,
        "visualization": False,
    }


def _read_metadata(output):
    metadata = output / "intermediate_results" / "prediction_metadata.json"
    assert list(output.rglob(metadata.name)) == [metadata]
    assert list(metadata.parent.iterdir()) == [metadata]
    assert "PEPTIDE" not in metadata.read_text()
    return json.loads(metadata.read_text())["ms2"]


def _check_worker(folder, psms, columns):
    name = folder.name
    pin = pd.read_csv(folder / f"{name}.pin", sep="\t")
    pd.testing.assert_frame_equal(pin, to_mokapot_dataframe(psms, columns), check_dtype=False)
    results = pd.concat(
        [
            pd.read_csv(folder / f"{name}.mokapot.{prefix}psms.txt", sep="\t")
            for prefix in ("", "decoy.")
        ]
    )
    assert len(results) == 600
    assert set(results.filename) == {"run_a", "run_b"}
    assert not results.duplicated(["filename", "ScanNr"]).any()
    assert results["mokapot q-value"].between(0, 1).all()
    assert not pd.read_csv(folder / f"{name}.mokapot.peptides.txt", sep="\t").empty


@pytest.mark.parametrize("backend", ["koina", "alphapeptdeep"])
def test_experiments_share_predictions_and_metadata(
    workflow, koina, backend, request, monkeypatch
):
    # Spawn forces worker arguments through serialization even on platforms that fork.
    # Both simulated runtimes contain unpicklable mocks.
    monkeypatch.setattr("optimhc.core.pipeline.Process", get_context("spawn").Process)
    if backend == "alphapeptdeep":
        local = request.getfixturevalue("runtime")
        Path("ms2.pth").write_bytes(b"synthetic")
        workflow["prediction"]["ms2"] = dict(
            backend=backend,
            model="generic",
            instrument="QE",
            collisionEnergy=28,
            device="cpu",
            modelPath="ms2.pth",
        )
    experiments = Pipeline({**workflow, "experimentName": "experiments"})
    experiments.run_experiments()
    output = Path(experiments.output_dir)
    record = _read_metadata(output)
    assert record["unique_requests"] == 2
    assert record["backend"] == backend
    assert record["instrument"] == "QE"
    assert record["prediction_nce"] == 28
    assert record["model"] == workflow["prediction"]["ms2"]["model"]
    assert record["versions"]["optimhc"]
    if backend == "koina":
        assert record["url"] == "example.invalid:8500"
        assert record["ssl"] is False
        assert record["remote_version"] == "unknown"
        assert record["versions"]["koinapy"]
        koina.return_value.client.close.assert_called_once()
        predict = koina.return_value.predict
        sequence = "peptide_sequences"
    else:
        assert record["device"] == "cpu"
        assert (
            record["weight_source"]
            == "explicit sha256:" + hashlib.sha256(b"synthetic").hexdigest()
        )
        assert "url" not in record
        assert record["versions"].keys() >= {"torch", "peptdeep", "alphabase"}
        koina.assert_not_called()
        predict = local.predict
        sequence = "sequence"
    predict.assert_called_once()
    assert sorted(predict.call_args.args[0][sequence]) == ["PEPTIDEAK", "PEPTIDECK"]

    pipeline = Pipeline({**workflow, "experimentName": "single"})
    with patch.object(mokapot, "brew", wraps=mokapot.brew) as brew:
        psms, _, _ = pipeline.run()
    brew.assert_called_once()
    assert brew.call_args.kwargs["rng"] == 42
    assert len(brew.call_args.args[0].data) == 1200
    assert set(brew.call_args.args[0].data.filename) == {"run_a", "run_b"}
    assert predict.call_count == 2
    assert _read_metadata(Path(pipeline.output_dir)) == record
    assert set(psms.df) == {
        *pipeline.read_input().df,
        *pipeline.feature_groups["SpectralSimilarity"],
    }
    assert len(pipeline.feature_groups["SpectralSimilarity"]) == 8
    shared = pd.read_csv(output / "optimhc.experiments.pin", sep="\t")
    original = pd.read_csv("input.pin", sep="\t")
    pd.testing.assert_frame_equal(original, shared[original.columns])
    assert set(shared) == {*original.columns, *pipeline.feature_groups["SpectralSimilarity"]}
    _check_worker(output / "all", psms, None)
    _check_worker(output / "subset", psms, ["score", "cosine_similarity"])
    disabled = Pipeline({**workflow, "experimentName": "disabled", "keepIntermediate": False})
    disabled.run()
    assert not (Path(disabled.output_dir) / "intermediate_results").exists()
    assert predict.call_count == 3
    for extension in ("pin", "mokapot.psms.txt", "mokapot.peptides.txt"):
        single = Path(pipeline.output_dir) / f"optimhc.{extension}"
        grouped = output / "all" / f"all.{extension}"
        assert single.read_bytes() == (Path(disabled.output_dir) / single.name).read_bytes()
        pd.testing.assert_frame_equal(
            pd.read_csv(single, sep="\t"), pd.read_csv(grouped, sep="\t")
        )


def test_disabled_export_logs_predictions_without_touching_files(workflow, caplog):
    pipeline = Pipeline({**workflow, "keepIntermediate": False})
    folder = Path(pipeline.output_dir) / "intermediate_results"
    folder.mkdir()
    metadata = folder / "prediction_metadata.json"
    metadata.write_text("preserve")
    caplog.set_level("INFO")
    pipeline.run()
    assert metadata.read_text() == "preserve"
    assert list(folder.iterdir()) == [metadata]
    reports = [message for message in caplog.messages if message.startswith("MS2 prediction: ")]
    assert len(reports) == 1
    assert "PEPTIDE" not in reports[0]
    assert json.loads(reports[0].removeprefix("MS2 prediction: "))["unique_requests"] == 2


def test_binding_and_ms2_exports_are_independent_of_rescoring(workflow):
    # mhctools otherwise replaces the application's logging configuration at import.
    with patch("logging.config.fileConfig"):
        from optimhc.feature import netmhcpan

    workflow.update(allele=["A"], numProcesses=1)
    workflow["featureGenerator"].append({"name": "NetMHCpan"})
    with patch.object(netmhcpan, "NetMHCpan41_BA", autospec=True) as binding:
        binding.return_value.predict_peptides.return_value.to_dataframe.return_value = (
            pd.DataFrame(
                [
                    ("PEPTIDEAK", "A", 0.9, 10.0, 2.0),
                    ("PEPTIDECK", "A", 0.4, 80.0, 3.0),
                ],
                columns=["peptide", "allele", "score", "affinity", "percentile_rank"],
            )
        )
        enabled = Pipeline({**workflow, "experimentName": "enabled"})
        disabled = Pipeline({**workflow, "experimentName": "disabled", "keepIntermediate": False})
        enabled.run()
        disabled.run()
    folder = Path(enabled.output_dir) / "intermediate_results"
    assert sorted(path.name for path in folder.iterdir()) == [
        "BA.parquet",
        "prediction_metadata.json",
    ]
    table = pd.read_parquet(folder / "BA.parquet")
    assert table.netmhcpan_affinity.to_dict() == {"PEPTIDEAK": 10.0, "PEPTIDECK": 80.0}
    assert not (Path(disabled.output_dir) / "intermediate_results").exists()
    for path in Path(enabled.output_dir).glob("optimhc.*"):
        assert path.read_bytes() == (Path(disabled.output_dir) / path.name).read_bytes()
