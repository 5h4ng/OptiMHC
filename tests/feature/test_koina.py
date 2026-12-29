from unittest.mock import Mock, create_autospec

import pandas as pd
import pytest

from optimhc.feature import spectral_similarity


@pytest.fixture
def koina_spectra(monkeypatch):
    koina = create_autospec(spectral_similarity.Koina)
    monkeypatch.setattr(spectral_similarity, "Koina", koina)
    predict = koina.return_value.predict
    # The response lists charge 3 first, opposite to the input order.
    predict.return_value = pd.DataFrame(
        {
            "peptide_sequences": ["PEPTIDE"] * 4,
            "precursor_charges": [3, 3, 2, 2],
            "collision_energies": [30, 30, 25, 25],
            "mz": [300.0, 400.0, 100.0, 200.0],
            "intensities": [0.5, 1.0, 1.0, 0.5],
            "annotation": ["b1", "b2", "b1", "b2"],
        }
    )
    observed = pd.DataFrame(
        {
            "scan": [10, 20],
            "charge": [2, 3],
            "mz": [[100.0, 200.0], [300.0, 500.0]],
            "intensity": [[20.0, 10.0], [10.0, 20.0]],
        }
    )
    monkeypatch.setattr(spectral_similarity, "extract_mzml_data", Mock(return_value=observed))
    generator = spectral_similarity.SpectralSimilarityFeatureGenerator(
        spectrum_ids=[0, 1],
        peptides=["PEPTIDE", "PEPTIDE"],
        charges=[2, 3],
        scan_ids=[10, 20],
        mz_file_paths=["run.mzML"] * 2,
        model_type="test-model",
        collision_energies=[25, 30],
    )
    return generator, predict


def test_koina_matches_predictions_by_peptide_and_charge(koina_spectra):
    generator, predict = koina_spectra
    features = generator.generate_features().set_index("spectrum_id")

    assert predict.call_args.args[0].to_dict("list") == {
        "peptide_sequences": ["PEPTIDE", "PEPTIDE"],
        "precursor_charges": [2, 3],
        "collision_energies": [25, 30],
    }
    assert features.loc[0, "cosine_similarity"] == pytest.approx(1.0)
    assert features["predicted_seen_nonzero"].to_dict() == {0: 2, 1: 1}
    assert features["predicted_not_seen"].to_dict() == {0: 0, 1: 1}


def test_koina_rejects_a_missing_prediction(koina_spectra):
    generator, predict = koina_spectra
    predict.return_value = predict.return_value.iloc[:2]

    with pytest.raises(ValueError, match="predicted spectra"):
        generator.generate_features()


def test_repeated_precursor_matches_individual_energy_controls(monkeypatch):
    def predict(inputs):
        response = inputs.loc[inputs.index.repeat(2)].reset_index(drop=True)
        response["mz"] = [100.0, 200.0] * len(inputs)
        response["intensities"] = [
            value
            for nce in inputs["collision_energies"]
            for value in (1.0, {28: 0.3, 32: 0.9}[nce])
        ]
        response["annotation"] = ["b1", "y1"] * len(inputs)
        return response

    koina = create_autospec(spectral_similarity.Koina)
    monkeypatch.setattr(spectral_similarity, "Koina", koina)
    koina.return_value.predict.side_effect = predict
    observed = pd.DataFrame(
        {
            "scan": [10, 20, 30],
            "charge": [2] * 3,
            "mz": [[100.0, 200.0]] * 3,
            "intensity": [[100.0, 30.0]] * 3,
        }
    )
    monkeypatch.setattr(spectral_similarity, "extract_mzml_data", Mock(return_value=observed))

    def run(ids, scans, energies):
        return spectral_similarity.SpectralSimilarityFeatureGenerator(
            spectrum_ids=ids,
            peptides=["PEPTIDE"] * len(ids),
            charges=[2] * len(ids),
            scan_ids=scans,
            mz_file_paths=["run.mzML"] * len(ids),
            model_type="AlphaPeptDeep_ms2_generic",
            collision_energies=energies,
            instruments=["QE"] * len(ids),
        ).generate_features()

    ids, scans, energies = [8, 2, 7], [10, 20, 30], [28, 28, 32]
    batch = run(ids, scans, energies)
    assert batch["spectrum_id"].tolist() == ids
    assert batch["predicted_seen_nonzero"].tolist() == [2, 2, 2]
    assert batch["cosine_similarity"].tolist() == pytest.approx([1, 1, 0.904172])
    submitted = koina.return_value.predict.call_args.args[0]
    assert submitted["collision_energies"].tolist() == [28, 32]
    controls = [run([i], [s], [e]) for i, s, e in zip(ids, scans, energies)]
    pd.testing.assert_frame_equal(batch, pd.concat(controls, ignore_index=True))
