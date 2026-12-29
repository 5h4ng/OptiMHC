"""Local MS2 inference through the configured spectral similarity workflow."""

import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest

from optimhc.core.feature_generation import generate_features
from optimhc.core.pipeline import Pipeline


@pytest.fixture
def analysis(tmp_path, mzml_files, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    pin = tmp_path / "search.pin"
    pin.write_text(
        "SpecId\tLabel\tScanNr\tfilename\tscore\tCharge\tPeptide\tProteins\n"
        "psm-1\t1\t10\trun.mzML\t5.0\t2\tMPEPTIDE\tP1\n"
        "psm-2\t-1\t11\trun.mzML\t4.0\t1\tPEPTIDE\tDECOY_P2\n"
        "psm-3\t1\t12\trun.mzML\t3.0\t2\tMPEPTIDE\tP3\n"
    )
    mzml_files(
        {
            "run.mzML": [
                (scan, charge, [100.0, 200.0], [100.0, 30.0])
                for scan, charge in [(10, 2), (11, 1), (12, 2)]
            ]
        }
    )
    checkpoint = tmp_path / "ms2.pth"
    checkpoint.write_bytes(b"synthetic")
    return {
        "inputType": "pin",
        "inputFile": [str(pin)],
        "outputDir": str(tmp_path / "out"),
        "toFlashLFQ": False,
        "mzmlDir": str(tmp_path),
        "prediction": {
            "ms2": {
                "backend": "alphapeptdeep",
                "model": "generic",
                "instrument": "QE",
                "collisionEnergy": 28,
                "device": "cpu",
                "modelPath": str(checkpoint),
            }
        },
        "featureGenerator": [{"name": "SpectralSimilarity"}],
    }


@pytest.fixture
def peaks():
    # Two ions tie at the top-two boundary. Only the lower m/z matches.
    return {
        2: ([100.0, 300.0, 200.0, 600.0, 700.0, 800.0], [1.0, 0.3, 0.3, 0.00009, 0.0001, 0.00011]),
        1: ([400.0, 500.0], [1.0, 0.5]),
    }


@pytest.fixture
def runtime(monkeypatch, peaks):
    """Simulate the dense pDeepModel and AlphaBase output for unequal lengths."""
    labels = [
        "b_z1",
        "b_z2",
        "y_z1",
        "y_z2",
        "b_modloss_z1",
        "b_modloss_z2",
        "y_modloss_z1",
        "y_modloss_z2",
    ]
    model = Mock(charged_frag_types=labels)
    model.device.type = "cpu"
    model.model.supported_charged_frag_types = labels

    def predict(rows):
        rows["nAA"] = rows.sequence.str.len()
        rows.sort_values("nAA", inplace=True, ignore_index=True)
        rows["frag_stop_idx"] = (rows.nAA - 1).cumsum()
        rows["frag_start_idx"] = rows.frag_stop_idx - rows.nAA + 1
        values = pd.DataFrame(0.0, columns=labels, index=range(rows.frag_stop_idx.iloc[-1]))
        for row in rows.itertuples():
            data = peaks[row.charge][1]
            values.iloc[row.frag_start_idx : row.frag_start_idx + len(data), 0] = data
            values.iloc[row.frag_start_idx, 5] = 0.9  # Masked neutral loss.
        return values

    def masses(rows, labels, reference_fragment_df):
        values = reference_fragment_df * 0
        for row in rows.itertuples():
            data = peaks[row.charge][0]
            values.iloc[row.frag_start_idx : row.frag_start_idx + len(data), 0] = data
        return values

    model.predict.side_effect = predict
    torch = Mock()
    torch.load.return_value = {"weight": np.ones(1)}
    torch.isfinite.side_effect = np.isfinite
    modifications = {"Oxidation@M", "Acetyl@Any_N-term", "Amidated@Any_C-term"}
    modules = {
        "peptdeep.settings": SimpleNamespace(MOD_TO_FEATURE=modifications),
        "alphabase.constants.modification": SimpleNamespace(MOD_MASS=modifications),
        "torch": torch,
        "peptdeep.model.ms2": SimpleNamespace(pDeepModel=Mock(return_value=model)),
        "alphabase.peptide.fragment": SimpleNamespace(
            create_fragment_mz_dataframe=Mock(side_effect=masses)
        ),
    }
    for name, module in modules.items():
        monkeypatch.setitem(sys.modules, name, module)
    return model


def test_explicit_checkpoint_runs_offline_without_a_base_cache(analysis, runtime, koina):
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    result = generate_features(psms, pipeline.config)
    columns = result.feature_groups["SpectralSimilarity"]
    assert len(columns) == 8
    assert np.isfinite(psms.df[list(columns)]).all().all()
    assert psms.df.predicted_seen_nonzero.tolist() == [2, 0, 2]
    assert psms.df.predicted_not_seen.tolist() == [2, 2, 2]
    assert runtime.predict.call_args.args[0].precursor_idx.tolist() == [1, 0]
    assert runtime.min_inten == 0
    weights = sys.modules["torch"].load
    assert Path(weights.call_args.args[0].name) == Path(analysis["prediction"]["ms2"]["modelPath"])
    assert weights.call_args.kwargs == {"weights_only": True, "map_location": "cpu"}
    runtime.model.load_state_dict.assert_called_once_with(weights.return_value, strict=True)
    assert not (Path.home() / "peptdeep").exists()
    koina.assert_not_called()


@pytest.mark.parametrize("problem", ["missing", "corrupt", "incompatible", "nonfinite", "labels"])
def test_bad_weights_never_fall_back_or_predict(analysis, runtime, koina, problem):
    checkpoint = Path(analysis["prediction"]["ms2"]["modelPath"])
    torch = sys.modules["torch"]
    if problem == "missing":
        checkpoint.unlink()
    if problem == "corrupt":
        torch.load.side_effect = RuntimeError("invalid archive")
    if problem == "incompatible":
        runtime.model.load_state_dict.side_effect = RuntimeError("wrong shape")
    if problem == "nonfinite":
        torch.load.return_value = {"weight": np.array([np.nan])}
    if problem == "labels":
        runtime.model.supported_charged_frag_types = runtime.charged_frag_types[::-1]
    pipeline = Pipeline(analysis)
    with pytest.raises(ValueError, match="checkpoint.*ms2.pth"):
        generate_features(pipeline.read_input(), pipeline.config)
    assert (
        not checkpoint.exists()
        if problem == "missing"
        else checkpoint.read_bytes() == b"synthetic"
    )
    runtime.predict.assert_not_called()
    koina.assert_not_called()


def test_missing_optional_runtime_names_the_extra(analysis, monkeypatch, koina):
    monkeypatch.setitem(sys.modules, "peptdeep.settings", None)
    pipeline = Pipeline(analysis)
    with pytest.raises(ImportError, match=r"optimhc\[alphapeptdeep\]"):
        generate_features(pipeline.read_input(), pipeline.config)
    koina.assert_not_called()


@pytest.mark.parametrize(
    ("sequence", "mods", "sites", "reason"),
    [
        ("XPEPTIDE", "", "", "residue"),
        ("M" * 199, "", "", "length"),
        ("M", "", "", "length"),
        ("MPEPTIDE", "Unknown@M", "1", "Unknown@M"),
        ("MPEPTIDE", "Oxidation@M", "3", "site 3"),
        ("MPEPTIDE", "Oxidation@M", "0", "site 0"),
        ("MPEPTIDE", "Oxidation@M", "", "aligned"),
    ],
)
def test_invalid_final_candidate_prevents_loading_weights(
    analysis, runtime, koina, sequence, mods, sites, reason
):
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    psms.df.loc[2, ["sequence", "mods", "mod_sites"]] = [sequence, mods, sites]
    with pytest.raises(ValueError, match=f"candidate 2.*{reason}"):
        generate_features(psms, pipeline.config)
    sys.modules["torch"].load.assert_not_called()
    runtime.predict.assert_not_called()
    koina.assert_not_called()


@pytest.mark.parametrize(("key", "value"), [("instrument", "unknown"), ("collisionEnergy", 1e50)])
def test_unsupported_model_conditions_fail_locally(analysis, runtime, koina, key, value):
    analysis["prediction"]["ms2"][key] = value
    with pytest.raises(ValueError, match=key):
        Pipeline(analysis)
    sys.modules["torch"].load.assert_not_called()
    koina.assert_not_called()


def test_equal_simulated_spectra_give_identical_eight_features(analysis, runtime, koina, peaks):
    from optimhc.feature.spectral_similarity import SpectralSimilarityFeatureGenerator

    def response(batch, **kwargs):
        mz, intensities = [], []
        for charge in batch["precursor_charges"]:
            x, y = peaks[charge]
            mz.append(x + [-1.0] * (6 - len(x)))
            intensities.append(y + [-1.0] * (6 - len(y)))
        return {"mz": mz, "intensities": intensities}

    koina.return_value.predict.side_effect = response
    koina.return_value.model_inputs.update(
        collision_energies=([-1, 1], "FP32"), instrument_types=([-1, 1], "BYTES")
    )
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    params = {"numTopPeaks": 2}
    local = SpectralSimilarityFeatureGenerator.from_config(psms, pipeline.config, params)
    remote = SpectralSimilarityFeatureGenerator.from_config(
        psms,
        {
            **analysis,
            "prediction": {
                "ms2": {
                    "backend": "koina",
                    "model": "AlphaPeptDeep_ms2_generic",
                    "instrument": "QE",
                    "collisionEnergy": 28,
                }
            },
        },
        params,
    )
    expected = remote.generate_features()
    assert expected.predicted_seen_nonzero.tolist() == [2, 0, 2]
    actual = local.generate_features()
    pd.testing.assert_frame_equal(actual, expected)
    assert local.get_full_data().pred_mz.apply(len).tolist() == [4, 2, 4]
    raw = local.get_raw_predictions()
    assert raw.annotation.isna().all()
    assert sorted(raw.intensities) == [0.00011, 0.3, 0.3, 0.5, 1.0, 1.0]
    local.save_raw_predictions("out.csv", index=False)
    assert len(pd.read_csv("out.csv")) == 6
    runtime.predict.assert_called_once()


@pytest.mark.parametrize(
    ("problem", "reason"),
    [
        ("missing", "Missing"),
        ("duplicate", "Duplicate"),
        ("labels", "fragment"),
        ("offsets", "range"),
        ("empty", "Empty"),
        ("nonfinite", "Malformed"),
    ],
)
def test_invalid_local_results_leave_original_candidates_intact(
    analysis, runtime, problem, reason
):
    dense = runtime.predict.side_effect

    def predict(rows):
        values = dense(rows)
        if problem == "missing":
            rows.drop(index=1, inplace=True)
        if problem == "duplicate":
            rows["precursor_idx"] = 1
        if problem == "labels":
            values = values.rename(columns={"b_z1": "a_z1"})
        if problem == "offsets":
            rows.loc[1, "frag_start_idx"] -= 1
        if problem == "empty":
            values[:] = 0.0
        if problem == "nonfinite":
            values.iloc[0, 0] = np.nan
        return values

    runtime.predict.side_effect = predict
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    original = psms.df.copy()
    with pytest.raises(ValueError, match=reason):
        generate_features(psms, pipeline.config)
    pd.testing.assert_frame_equal(psms.df, original)


def test_local_modifications_survive_residue_conversion_and_pin_export(analysis, runtime, caplog):
    from optimhc.feature.spectral_similarity import SpectralSimilarityFeatureGenerator
    from optimhc.rescore.mokapot import to_mokapot_dataframe

    pin = Path(analysis["inputFile"][0])
    pin.write_text(
        pin.read_text()
        .replace("MPEPTIDE", "[UNIMOD:1]-M[UNIMOD:35]PEPUTIDE-[UNIMOD:2]", 1)
        .replace("\tMPEPTIDE\t", "\t[UNIMOD:1]-M[UNIMOD:35]PEPCTIDE-[UNIMOD:2]\t")
    )
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    original = to_mokapot_dataframe(psms)
    generator = SpectralSimilarityFeatureGenerator.from_config(psms, pipeline.config, {})
    generator.apply(psms)
    submitted = runtime.predict.call_args.args[0].sort_values("precursor_idx")
    assert submitted[
        ["sequence", "mods", "mod_sites", "charge", "instrument", "nce"]
    ].values.tolist() == [
        ["MPEPCTIDE", "Acetyl@Any_N-term;Oxidation@M;Amidated@Any_C-term", "0;1;-1", 2, "QE", 28],
        ["PEPTIDE", "", "", 1, "QE", 28],
    ]
    assert caplog.text.count("Replacing residue U with C") == 1
    pd.testing.assert_frame_equal(original, to_mokapot_dataframe(psms)[original.columns])
    diagnostics = generator.get_full_data()
    assert diagnostics.spectrum_id.tolist() == [0, 1, 2]
    assert diagnostics.peptide.tolist() == original.Peptide.tolist()
    assert diagnostics.processed_peptide.iat[0] == "[UNIMOD:1]-M[UNIMOD:35]PEPCTIDE-[UNIMOD:2]"
    assert set(generator.raw_predictions.peptide_sequences) == {
        "[UNIMOD:1]-M[UNIMOD:35]PEPCTIDE-[UNIMOD:2]",
        "PEPTIDE",
    }
    runtime.predict.assert_called_once()


def test_missing_final_observation_prevents_weight_loading(analysis, runtime, koina):
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    psms.df.loc[2, "scan"] = 99
    with pytest.raises(ValueError, match=r"run.*99.*missing"):
        generate_features(psms, pipeline.config)
    sys.modules["torch"].load.assert_not_called()
    runtime.predict.assert_not_called()
    koina.assert_not_called()


@pytest.mark.parametrize("problem", ["missing", "mislabelled", "shifted", "changed_range"])
def test_mz_must_match_intensity_labels_and_ranges(analysis, runtime, problem):
    fragment = sys.modules["alphabase.peptide.fragment"].create_fragment_mz_dataframe
    original = fragment.side_effect

    def masses(rows, labels, reference_fragment_df):
        values = original(rows, labels, reference_fragment_df)
        if problem == "missing":
            return None
        if problem == "mislabelled":
            return values.rename(columns={"b_z1": "a_z1"})
        if problem == "shifted":
            values.index += 1
        if problem == "changed_range":
            rows.loc[0, "frag_stop_idx"] += 1
        return values

    fragment.side_effect = masses
    pipeline = Pipeline(analysis)
    psms = pipeline.read_input()
    with pytest.raises(ValueError, match="m/z"):
        generate_features(psms, pipeline.config)
    assert "predicted_seen_nonzero" not in psms.df
