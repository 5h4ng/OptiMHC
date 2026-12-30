"""Measured spectra are validated before any MS2 prediction."""

import traceback
from pathlib import Path
from unittest.mock import Mock

import pandas as pd
import pytest
import yaml
from pyteomics import mzml

from optimhc.core.config import Config, load_config
from optimhc.core.feature_generation import generate_features
from optimhc.core.pipeline import Pipeline


@pytest.fixture
def analysis(tmp_path):
    pin = tmp_path / "search.pin"
    pin.write_text(
        "SpecId\tLabel\tScanNr\tfilename\tscore\tCharge\tPeptide\tProteins\n"
        "psm-1\t1\t10\traw/run_a.mzML\t5.0\t2\tPEPTIDE\tP1\n"
        "psm-2\t1\t10\traw/run_b.mzML\t4.0\t2\tPEPTIDE\tP2\n"
        "psm-3\t-1\t10\traw/run_a.mzML\t3.0\t2\tEDITPEP\tDECOY_P3\n"
    )
    (tmp_path / "run_a.mzML").touch()
    return {
        "inputType": "pin",
        "inputFile": [str(pin)],
        "outputDir": str(tmp_path / "out"),
        "toFlashLFQ": False,
        "featureGenerator": [
            {"name": "SpectralSimilarity", "params": {"model": "custom", "mzmlDir": str(tmp_path)}}
        ],
    }


def test_missing_last_run_stops_before_reading_or_predicting(analysis, koina, monkeypatch):
    koina.side_effect = AssertionError("Koina constructed before validating all runs")
    read = Mock()
    monkeypatch.setattr(mzml, "read", read)
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    original = psms.df.copy()
    with pytest.raises(ValueError, match=r"run_b.*10.*missing"):
        generate_features(psms, pipeline.config)
    read.assert_not_called()
    koina.assert_not_called()
    koina.return_value.predict.assert_not_called()
    pd.testing.assert_frame_equal(psms.df, original)


@pytest.mark.parametrize("selection", [None, {}, {"backend": "unknown"}])
def test_active_unsupported_ms2_cannot_fall_back_to_koina(analysis, koina, selection):
    analysis["prediction"] = {"ms2": selection}
    with pytest.raises(ValueError, match=r"prediction.ms2"):
        Pipeline(analysis)
    koina.assert_not_called()


def test_duplicate_spectral_similarity_rejected_before_dispatch(analysis, koina):
    analysis["featureGenerator"] *= 2
    with pytest.raises(ValueError, match=r"SpectralSimilarity.*once"):
        Pipeline(analysis)
    koina.assert_not_called()


@pytest.mark.parametrize("mode", ["run", "run_experiments"])
def test_missing_last_scan_prevents_prediction_in_both_workflows(
    analysis, koina, mzml_files, mode
):
    read = mzml_files(
        {
            "run_a.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])],
            "run_b.mzML": [(11, 2, [100.0, 200.0], [100.0, 30.0])],
        }
    )
    analysis["mzmlDir"] = analysis["featureGenerator"][0]["params"].pop("mzmlDir")
    pipeline = Pipeline(analysis)
    with pytest.raises(ValueError, match=r"run_b.*10.*missing"):
        getattr(pipeline, mode)()
    assert read.call_count == 2
    koina.assert_not_called()
    koina.return_value.predict.assert_not_called()


@pytest.mark.parametrize("input_type", ["pin", "pepxml"])
def test_both_directory_locations_match_each_candidate_to_its_run(
    analysis, koina, mzml_files, tmp_path, input_type
):
    read = mzml_files(
        {
            "run_a.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])],
            "run_b.mzML": [(10, 2, [300.0, 400.0], [100.0, 30.0])],
        }
    )
    expected = [2, 0, 2]
    if input_type == "pepxml":
        fixture = Path(__file__).parents[1] / "parser" / "multi_rank_sample.pep.xml"
        second = tmp_path / "second.pep.xml"
        second.write_text(fixture.read_text().replace("run_a", "run_b"))
        analysis.update(inputType="pepxml", inputFile=[str(fixture), str(second)])
        expected = [2, 2, 0, 0]

    frames = []
    for top_level in (False, True):
        params = analysis["featureGenerator"][0]["params"]
        params["mzmlDir"] = "."
        if top_level:
            analysis["mzmlDir"] = params.pop("mzmlDir")
        config = Config(analysis)
        config.validate()
        before = config.to_dict()
        pipeline = Pipeline(config)
        assert pipeline.config.to_dict() == before
        psms = pipeline.read_input()
        original = psms.df.copy()
        result = generate_features(psms, pipeline.config)
        assert read.call_count == 2
        read.reset_mock()
        pd.testing.assert_frame_equal(original, psms.df[original.columns])
        columns = result.feature_groups["SpectralSimilarity"]
        assert len(columns) == 8
        assert set(psms.df) == {*original.columns, *columns}
        assert psms.df["predicted_seen_nonzero"].tolist() == expected
        frames.append(psms.df)
    pd.testing.assert_frame_equal(*frames)


def test_absent_charge_uses_each_candidate_charge_in_prediction(koina, mzml_files, caplog):
    from optimhc.feature.spectral_similarity import SpectralSimilarityFeatureGenerator

    mzml_files({"explicit.mzML": [(10, None, [100.0, 200.0], [100.0, 30.0])]})
    generator = SpectralSimilarityFeatureGenerator(
        spectrum_ids=[7, 3],
        peptides=["PEPTIDE", "PEPTIDE"],
        charges=[2, 3],
        scan_ids=[10, 10],
        mz_file_paths=["explicit.mzML"] * 2,
        model_type="custom",
    )
    features = generator.generate_features()
    assert features["spectrum_id"].tolist() == [7, 3]
    assert koina.return_value.predict.call_args.args[0]["precursor_charges"].tolist() == [2, 3]
    assert sum("measured charge absent" in message for message in caplog.messages) == 1


def test_python_factory_rejects_unsupported_backend_before_legacy_dispatch(analysis, koina):
    from optimhc.feature.spectral_similarity import SpectralSimilarityFeatureGenerator

    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    config = pipeline.config.to_dict()
    config["prediction"] = {"ms2": {"backend": "unknown"}}
    params = config["featureGenerator"][0]["params"]
    with pytest.raises(ValueError, match=r"prediction.ms2"):
        SpectralSimilarityFeatureGenerator.from_config(psms, config, params)
    koina.assert_not_called()


def test_local_selection_rejects_legacy_model_before_dispatch(analysis, koina):
    analysis["prediction"] = {
        "ms2": {
            "backend": "alphapeptdeep",
            "model": "generic",
            "instrument": "QE",
            "collisionEnergy": 28,
        }
    }
    with pytest.raises(ValueError, match=r"prediction.ms2.*SpectralSimilarity.params.*model"):
        Pipeline(analysis)
    koina.assert_not_called()


GENERIC = {"model": "AlphaPeptDeep_ms2_generic", "instrument": "QE", "collisionEnergy": 28}


@pytest.mark.parametrize("endpoint", [{}, {"url": "example.invalid:8500", "ssl": False}])
def test_model_and_directory_migrate_independently(analysis, koina, mzml_files, endpoint, caplog):
    from optimhc.rescore.mokapot import to_mokapot_dataframe

    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    koina.return_value.model_inputs.update(
        collision_energies=([-1, 1], "FP32"), instrument_types=([-1, 1], "BYTES")
    )
    reference = None
    for modern in (False, True):
        for nested in (False, True):
            params = {} if modern else {**GENERIC, **endpoint}
            settings = (
                {"prediction": {"ms2": {"backend": "koina", **GENERIC, **endpoint}}}
                if modern
                else {}
            )
            (params if nested else settings)["mzmlDir"] = "."
            config = Config(
                {
                    **analysis,
                    **settings,
                    "featureGenerator": [{"name": "SpectralSimilarity", "params": params}],
                }
            )
            config.validate()
            before = config.to_dict()
            pipeline = Pipeline(config)
            psms = pipeline.read_input()
            generated = generate_features(psms, pipeline.config)
            assert config.to_dict() == before
            koina.assert_called_with(
                GENERIC["model"],
                endpoint.get("url", "koina.wilhelmlab.org:443"),
                ssl=endpoint.get("ssl", True),
            )
            assert koina.return_value.predict.call_args.args[0].to_dict("list") == {
                "peptide_sequences": ["PEPTIDE", "EDITPEP"],
                "precursor_charges": [2, 2],
                "collision_energies": [28, 28],
                "instrument_types": ["QE", "QE"],
            }
            assert len(generated.feature_groups["SpectralSimilarity"]) == 8
            pin = to_mokapot_dataframe(psms)
            if reference is None:
                reference = pin
            pd.testing.assert_frame_equal(pin, reference)
    assert "deprecated" not in caplog.text


@pytest.mark.parametrize(
    ("options", "reason"),
    [
        (None, "mapping"),
        ([], "mapping"),
        ({}, "backend"),
        ({"backend": "other"}, "backend"),
        ({"backend": "koina"}, "model"),
        ({"backend": "koina", **GENERIC, "instrument": None}, "instrument"),
        ({"backend": "koina", **GENERIC, "instrument": "unknown"}, "instrument"),
        ({"backend": "koina", **GENERIC, "model": "other"}, "model"),
        ({"backend": "koina", **GENERIC, "device": "cpu"}, "device"),
        ({"backend": "koina", **GENERIC, "fragmentationType": "HCD"}, "fragmentationType"),
        ({"backend": "koina", **GENERIC, "ssl": "false"}, "ssl"),
        ({"backend": "koina", **GENERIC, "url": "user:secret@example.invalid"}, "url"),
        *[
            ({"backend": "koina", **GENERIC, "collisionEnergy": value}, "collisionEnergy")
            for value in [None, False, [28], {"a": 28}, float("inf"), "28"]
        ],
        *[
            ({"backend": "alphapeptdeep", **GENERIC, "model": "generic", key: value}, key)
            for key, value in [("url", "example.invalid"), ("ssl", True), ("device", "invalid")]
        ],
        (
            {"backend": "alphapeptdeep", **GENERIC, "model": "generic", "modelPath": None},
            "modelPath",
        ),
    ],
)
def test_active_settings_fail_closed(analysis, koina, options, reason, caplog):
    caplog.set_level("DEBUG")
    del analysis["featureGenerator"][0]["params"]["model"]
    analysis["prediction"] = {"ms2": options}
    with pytest.raises(ValueError, match=reason) as caught:
        Pipeline(analysis)
    assert "secret" not in caplog.text + str(caught.value)
    koina.assert_not_called()


@pytest.mark.parametrize("key", ["model", "instrument", "collisionEnergy", "url", "ssl"])
def test_even_equal_model_fields_cannot_be_mixed(analysis, koina, key):
    params = analysis["featureGenerator"][0]["params"]
    del params["model"]
    options = {"backend": "koina", **GENERIC, "url": "example.invalid", "ssl": True}
    params[key] = options[key]
    analysis["prediction"] = {"ms2": options}
    with pytest.raises(ValueError, match=f"prediction.ms2.*{key}"):
        Pipeline(analysis)
    koina.assert_not_called()


@pytest.mark.parametrize("mapping", [None, {}, {"[UNIMOD:35]": ""}])
def test_legacy_map_applies_once_and_requires_manual_migration(
    analysis, koina, mzml_files, caplog, mapping
):
    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    pin = Path(analysis["inputFile"][0])
    pin.write_text(pin.read_text().replace("EDITPEP", "M[15.9949]PEPTIDE"))
    analysis["modificationMap"] = mapping
    config = Config(analysis)
    config.validate()
    pipeline = Pipeline(config)
    psms = pipeline.read_input()
    generate_features(psms, config)
    assert sum("deprecated" in message for message in caplog.messages) == bool(mapping)
    expected = "MPEPTIDE" if mapping else "M[UNIMOD:35]PEPTIDE"
    assert koina.return_value.predict.call_args.args[0]["peptide_sequences"].iat[-1] == expected
    assert psms.df["mods"].iat[-1] == "Oxidation@M"
    del analysis["featureGenerator"][0]["params"]["model"]
    analysis["prediction"] = {"ms2": {"backend": "koina", **GENERIC}}
    if mapping:
        with pytest.raises(ValueError, match="modificationMap"):
            Pipeline(analysis)
    else:
        Pipeline(analysis)
    koina.assert_called_once()


@pytest.mark.parametrize("mode", ["run", "run_experiments"])
@pytest.mark.parametrize("modern", [False, True])
def test_selected_endpoint_is_reported_before_connection_and_errors_are_private(
    analysis, koina, mzml_files, caplog, mode, modern
):
    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    caplog.set_level("INFO")
    params = analysis["featureGenerator"][0]["params"]
    del params["model"]
    settings = {**GENERIC, "url": "example.invalid:8500", "ssl": False}
    if modern:
        analysis["prediction"] = {"ms2": {"backend": "koina", **settings}}
    else:
        params.update(settings)
    koina.return_value.model_inputs.update(
        collision_energies=([-1, 1], "FP32"), instrument_types=([-1, 1], "BYTES")
    )

    def connect(*args, **kwargs):
        assert "example.invalid:8500" in caplog.text and "TLS=False" in caplog.text
        return koina.return_value

    koina.side_effect = connect
    koina.return_value.predict.side_effect = RuntimeError("PEPTIDE EDITPEP")
    with pytest.raises(RuntimeError, match="Koina.*request") as caught:
        getattr(Pipeline(analysis), mode)()
    koina.return_value.predict.assert_called_once()
    assert "RuntimeError" in str(caught.value)
    assert "PEPTIDE" not in caplog.text + "".join(traceback.format_exception(caught.value))
    assert caught.value.__suppress_context__
    koina.return_value.client.close.assert_called_once()


@pytest.mark.parametrize("error", [ConnectionError, ValueError])
def test_initialization_errors_report_only_the_category(analysis, koina, mzml_files, error):
    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    koina.side_effect = error("private server message")
    with pytest.raises(RuntimeError, match=error.__name__) as caught:
        Pipeline(analysis).run()
    assert "private server message" not in "".join(traceback.format_exception(caught.value))


def test_out_of_range_canonical_site_cannot_disappear_in_projection(analysis, koina, mzml_files):
    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    psms.df.loc[2, ["mods", "mod_sites"]] = ["Oxidation@M", "8"]
    with pytest.raises(ValueError, match="candidate 2.*site 8"):
        generate_features(psms, pipeline.config)
    koina.assert_not_called()


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"batchsize": 0}, "batch"),
        ({"model_outputs": {"mz": "FP32"}}, "intensities"),
        ({"model_outputs": {"mz": "FP32", "intensities": "BYTES"}}, "intensities"),
        ({"model_inputs": {"precursor_charges": ([-1, 2], "INT32")}}, "precursor_charges"),
        ({"model_inputs": {"collision_energies": ([-1, 1], "INT32")}}, "collision_energies"),
        ({"model_inputs": {"instrument_types": ([-1, 1], "FP32")}}, "instrument_types"),
        ({"model_inputs": {"another_field": ([-1, 1], "BYTES")}}, "another_field"),
    ],
)
def test_incompatible_deployment_stops_before_any_submission(
    analysis, koina, mzml_files, change, reason
):
    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    analysis["featureGenerator"][0]["params"].update(GENERIC)
    client = koina.return_value
    client.model_inputs.update(
        collision_energies=([-1, 1], "FP32"), instrument_types=([-1, 1], "BYTES")
    )
    if "model_inputs" in change:
        client.model_inputs.update(change["model_inputs"])
    else:
        client.configure_mock(**change)
    pipeline = Pipeline(analysis)
    with pytest.raises(ValueError, match=reason):
        generate_features(pipeline.read_input(), pipeline.config)
    client.predict.assert_not_called()
    client.client.close.assert_called_once()


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("tolerance", float("nan")),
        ("tolerance", -1),
        ("numTopPeaks", 0),
        ("numTopPeaks", 3.5),
        ("url", "example.invalid:99999"),
        ("fragmentationType", ["HCD"]),
    ],
)
def test_invalid_legacy_options_stop_before_connection(analysis, koina, key, value):
    analysis["featureGenerator"][0]["params"][key] = value
    with pytest.raises(ValueError, match=key):
        Pipeline(analysis)
    koina.assert_not_called()


@pytest.mark.parametrize("mode", ["run", "run_experiments"])
@pytest.mark.parametrize("location", ["prediction.ms2", "generator", "ms2", "backend"])
def test_misplaced_local_settings_never_reach_legacy_koina(
    analysis, koina, mzml_files, mode, location
):
    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    local = {
        "backend": "alphapeptdeep",
        "model": "generic",
        "instrument": "QE",
        "collisionEnergy": 28,
    }
    if location == "generator":
        analysis["featureGenerator"][0]["prediction"] = {"ms2": local}
    else:
        analysis[location] = local["backend"] if location == "backend" else local
    koina.side_effect = AssertionError("unexpected remote connection")
    with pytest.raises(ValueError, match=r"prediction.ms2"):
        getattr(Pipeline(analysis), mode)()
    koina.assert_not_called()


@pytest.mark.parametrize("loader", [Config, load_config])
@pytest.mark.parametrize(
    "duplicate",
    [
        "prediction: {ms2: {backend: private}}\nprediction: {ms2: {backend: koina}}",
        "prediction: {ms2: {backend: private}, ms2: {backend: koina}}",
        "prediction: {ms2: {backend: private, backend: koina}}",
        "mzmlDir: private\nmzmlDir: .",
        "featureGenerator: [{name: SpectralSimilarity, params: {model: private, model: custom}}]",
        "featureGenerator: [{name: SpectralSimilarity, params: {mzmlDir: private, mzmlDir: .}}]",
    ],
)
def test_duplicate_active_yaml_settings_are_rejected_without_values(tmp_path, loader, duplicate):
    config = tmp_path / "input.yaml"
    prefix = (
        ""
        if duplicate.startswith("featureGenerator")
        else "featureGenerator: [{name: SpectralSimilarity}]\n"
    )
    config.write_text(prefix + duplicate)
    with pytest.raises(ValueError, match="Duplicate") as caught:
        loader(str(config))
    assert "private" not in str(caught.value)


@pytest.mark.parametrize("loader", [Config, load_config])
def test_yaml_merges_and_inactive_settings_keep_their_existing_behavior(tmp_path, loader):
    config = tmp_path / "input.yaml"
    config.write_text(
        "defaults: &model {backend: alphapeptdeep, device: auto}\n"
        "prediction: {ms2: {<<: *model, device: cpu}}\n"
        "featureGenerator: [{name: SpectralSimilarity}]\n"
    )
    assert loader(str(config))["prediction"]["ms2"] == {
        "backend": "alphapeptdeep",
        "device": "cpu",
    }
    config.write_text(
        "prediction: {ms2: {backend: alphapeptdeep, backend: koina}}\n"
        "featureGenerator: [{name: Basic}]\n"
    )
    assert loader(str(config))["prediction"]["ms2"]["backend"] == "koina"


@pytest.mark.parametrize("mode", ["run", "run_experiments"])
def test_duplicate_yaml_cannot_override_local_selection(analysis, koina, mzml_files, mode):
    mzml_files({f"run_{run}.mzML": [(10, 2, [100.0, 200.0], [100.0, 30.0])] for run in "ab"})
    del analysis["featureGenerator"][0]["params"]["model"]
    path = Path("input.yaml")
    path.write_text(
        yaml.safe_dump(analysis)
        + "prediction:\n"
        + "  ms2: {backend: alphapeptdeep, model: generic, instrument: QE, collisionEnergy: 28}\n"
        + "  ms2: {backend: koina, model: AlphaPeptDeep_ms2_generic, instrument: QE, collisionEnergy: 28}\n"
    )
    with pytest.raises(ValueError, match="Duplicate.*ms2"):
        getattr(Pipeline(str(path)), mode)()
    koina.assert_not_called()
