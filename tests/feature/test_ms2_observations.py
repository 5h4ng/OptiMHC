"""Measured spectra are validated before any MS2 prediction."""

from pathlib import Path
from unittest.mock import Mock, create_autospec

import pandas as pd
import pytest
from pyteomics import mzml

from optimhc.core.config import Config
from optimhc.core.feature_generation import generate_features
from optimhc.core.pipeline import Pipeline
from optimhc.prediction import koina as transport


@pytest.fixture
def koina(monkeypatch):
    client = create_autospec(transport.Koina)
    monkeypatch.setattr(transport, "Koina", client)
    client.return_value.client = Mock()
    client.return_value.model_inputs = dict.fromkeys(["peptide_sequences", "precursor_charges"])
    client.return_value.batchsize = 32
    client.return_value.predict.side_effect = lambda batch, **kwargs: {
        "mz": [[100.0, 200.0]] * len(batch),
        "intensities": [[1.0, 0.3]] * len(batch),
    }
    return client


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
