import numpy as np
import pandas as pd
import pytest

from optimhc.feature import spectral_similarity
from optimhc.prediction import koina as transport


@pytest.fixture
def koina_client(koina):
    koina.return_value.model_inputs["collision_energies"] = ([-1, 1], "FP32")
    koina.return_value.predict.side_effect = None
    return koina.return_value


@pytest.fixture
def koina_spectra(mzml_files, koina_client):
    predict = koina_client.predict
    predict.return_value = {
        "mz": np.array([[100.0, 200.0], [300.0, 400.0]]),
        "intensities": np.array([[1.0, 0.5], [0.5, 1.0]]),
        "annotation": np.array([["b1", "b2"], ["b1", "b2"]]),
    }
    mzml_files(
        {
            "run.mzML": [
                (10, 2, [100.0, 200.0], [20.0, 10.0]),
                (20, 3, [300.0, 500.0], [10.0, 20.0]),
            ]
        }
    )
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
    predict.return_value = {k: v[:1] for k, v in predict.return_value.items()}

    with pytest.raises(ValueError, match="predicted spectra"):
        generator.generate_features()


def test_repeated_precursor_matches_individual_energy_controls(mzml_files, koina_client):
    def predict(inputs, *, df_output, **kwargs):
        assert not df_output
        return {
            "mz": np.tile([100.0, 200.0], (len(inputs), 1)),
            "intensities": np.array(
                [[1.0, {28: 0.3, 32: 0.9}[e]] for e in inputs["collision_energies"]]
            ),
            "annotation": np.tile(["b1", "y1"], (len(inputs), 1)),
        }

    koina_client.predict.side_effect = predict
    koina_client.model_inputs["instrument_types"] = ([-1, 1], "BYTES")
    mzml_files({"run.mzML": [(scan, 2, [100.0, 200.0], [100.0, 30.0]) for scan in (10, 20, 30)]})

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
    submitted = koina_client.predict.call_args.args[0]
    assert submitted["collision_energies"].tolist() == [28, 32]
    controls = [run([i], [s], [e]) for i, s, e in zip(ids, scans, energies)]
    pd.testing.assert_frame_equal(batch, pd.concat(controls, ignore_index=True))


def test_unannotated_predictions_reuse_one_batch_for_raw_export(koina_spectra, tmp_path):
    generator, predict = koina_spectra
    del predict.return_value["annotation"]
    raw = generator.raw_predictions
    assert raw["annotation"].isna().all()
    assert raw["mz"].tolist() == [100, 200, 300, 400]
    assert generator.generate_features()["predicted_seen_nonzero"].tolist() == [2, 1]
    assert generator.get_full_data()["annotation"].isna().all()
    pd.testing.assert_frame_equal(raw, generator.get_raw_predictions())
    generator.save_raw_predictions(tmp_path / "ions.csv")
    exported = pd.read_csv(tmp_path / "ions.csv")
    assert exported["annotation"].isna().all()
    assert exported["peptide_sequences"].tolist() == ["PEPTIDE"] * 4
    predict.assert_called_once()


def test_batches_returning_in_reverse_order_have_independent_fragment_widths(koina_client):
    from threading import Event

    client = koina_client
    del client.model_inputs["collision_energies"]
    client.batchsize = 1
    finished = Event()

    def predict(inputs, **kwargs):
        assert len(inputs) == 1
        if inputs["peptide_sequences"].iat[0] == "PEPTIDE":
            assert finished.wait(timeout=5)
            return {"mz": np.array([[100.0, 200.0]]), "intensities": np.array([[1.0, 0.3]])}
        finished.set()
        return {"mz": np.array([[300.0]]), "intensities": np.array([[1.0]])}

    client.predict.side_effect = predict
    requests = pd.DataFrame(
        {
            "precursor_idx": [40, 12],
            "sequence": ["PEPTIDE", "PEPTIDER"],
            "mods": ["", ""],
            "mod_sites": ["", ""],
            "charge": [2, 1],
        },
        index=[4, 1],
    )
    result = transport.KoinaMS2Predictor(client).predict_ms2(requests)
    assert result.precursor_df["precursor_idx"].tolist() == [40, 12]
    assert result.precursor_df["flat_frag_start_idx"].tolist() == [0, 2]
    assert result.precursor_df["flat_frag_stop_idx"].tolist() == [2, 3]
    assert result.fragment_df.to_dict("list") == {
        "mz": [100.0, 200.0, 300.0],
        "intensity": [1.0, 0.3, 1.0],
    }


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"mz": [[100.0, 200.0]] * 3, "intensities": [[1.0, 0.3]] * 3}, "Duplicate or unexpected"),
        ({"mz": [[100.0], [300.0]]}, "Malformed"),
        ({"annotation": [["b1", "y1"]]}, "Malformed"),
        ({"mz": [[100.0, 200.0], [float("nan"), 400.0]]}, "Malformed"),
        ({"intensities": [[1.0, 0.3], [0.0, 0.0001]]}, "Empty.*request 1"),
        ({"intensities": [[1.0, 0.3], [-0.1, 0.3]]}, "Malformed"),
        ({"intensities": [[1.0, 0.3], [float("inf"), 0.3]]}, "Malformed"),
        (
            {"mz": [[100.0, 200.0], [300.0, np.inf]], "intensities": [[1, 0.3], [1, -1]]},
            "Malformed",
        ),
        ({"intensities": None}, "Missing"),
    ],
)
def test_invalid_predictions_leave_candidates_unchanged(koina_spectra, change, reason):
    from optimhc.psm_container import PsmContainer

    generator, predict = koina_spectra
    predict.return_value.update(change)
    psms = PsmContainer(
        pd.DataFrame(
            {
                "psm_id": [0, 1],
                "run": "run",
                "scan": [10, 20],
                "rank": 1,
                "sequence": "PEPTIDE",
                "mods": "",
                "mod_sites": "",
                "charge": [2, 3],
                "proteins": ["P1", "DECOY_P2"],
                "is_decoy": [False, True],
            }
        )
    )
    original = psms.df.copy()
    with pytest.raises(ValueError, match=reason):
        generator.apply(psms)
    pd.testing.assert_frame_equal(original, psms.df)
    predict.assert_called_once()


def test_padding_masks_and_cutoff_preserve_distinct_ions_and_zero_matches(koina_spectra):
    generator, predict = koina_spectra
    predict.return_value = {
        "mz": [
            [100.001, 100.001, 200.0, 205.0, 210.0, -1.0],
            [120.0, 121.0, 122.0, 123.0, 124.0, 125.0],
        ],
        "intensities": [
            [1.0, 0.000101, 0.0001, 0.000099, -1.0, -1.0],
            [1.0, 0.5, 0.0, 0.0, 0.0, 0.0],
        ],
    }
    features = generator.generate_features()
    assert generator.raw_predictions["mz"].tolist() == [100.001, 100.001, 120.0, 121.0]
    assert features["predicted_seen_nonzero"].tolist() == [2, 0]
    assert features["predicted_not_seen"].tolist() == [0, 2]
    assert np.isfinite(features[generator.feature_columns]).all().all()


def test_top_n_breaks_intensity_ties_by_lower_predicted_mz(koina_spectra):
    generator, predict = koina_spectra
    generator.top_n = 2
    mz = np.arange(100.0, 140.0)
    mz[1:] += 99
    predict.return_value = {"mz": np.stack([mz, mz[::-1]]), "intensities": np.ones((2, 40))}
    features = generator.generate_features()
    assert features["predicted_seen_nonzero"].tolist() == [2, 0]
    assert [
        indices[:, 0].tolist() for indices in generator.get_full_data()["top_matched_indices"]
    ] == [[0, 1], [0, 1]]


def test_legacy_projection_changes_only_residues_before_sharing(koina_spectra, caplog):
    _, predict = koina_spectra
    predict.return_value = {k: v[:1] for k, v in predict.return_value.items()}
    original = ["[UNIMOD:1]-UPEPUM[UNIMOD:35]K-[UNIMOD:2]", "[UNIMOD:1]-CPEPCMK-[UNIMOD:2]"]
    generator = spectral_similarity.SpectralSimilarityFeatureGenerator(
        spectrum_ids=[4, 9],
        peptides=original,
        charges=[2, 2],
        scan_ids=[10, 10],
        mz_file_paths=["run.mzML"] * 2,
        model_type="test-model",
        collision_energies=[28, 28],
        mod_dict={"[UNIMOD:35]": ""},
    )
    features = generator.generate_features()
    assert features["peptide"].tolist() == original
    assert predict.call_args.args[0]["peptide_sequences"].tolist() == [original[1]]
    assert sum("residue U" in message for message in caplog.messages) == 1
    assert sum("deprecated" in message for message in caplog.messages) == 1
    assert len(generator.raw_predictions) == 2


def test_only_identical_effective_conditions_share_requests(mzml_files, koina_client, caplog):
    client = koina_client
    client.model_inputs.update(
        instrument_types=([-1, 1], "BYTES"), fragmentation_types=([-1, 1], "BYTES")
    )
    client.predict.return_value = {
        "mz": np.tile([100.0, 200.0], (6, 1)),
        "intensities": np.array([[1.0, value] for value in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]]),
    }
    first, second = "M[UNIMOD:35]MPEPTIDE", "MM[UNIMOD:35]PEPTIDE"
    charges = [2, 2, 2, 2, 3, 2, 2]
    mzml_files(
        {
            "run.mzML": [
                (scan, charge, [100.0, 200.0], [100.0, 30.0])
                for scan, charge in enumerate(charges)
            ]
        }
    )
    generator = spectral_similarity.SpectralSimilarityFeatureGenerator(
        spectrum_ids=list(range(7)),
        peptides=[first] * 5 + [second, first],
        charges=charges,
        scan_ids=list(range(7)),
        mz_file_paths=["run.mzML"] * 7,
        model_type="custom",
        collision_energies=[28, 28.000001] + [28] * 5,
        instruments=["QE", "QE", "Lumos"] + ["QE"] * 4,
        fragmentation_types=["HCD"] * 3 + ["CID"] + ["HCD"] * 3,
    )
    generator.generate_features()
    assert client.predict.call_args.args[0]["peptide_sequences"].tolist() == [first] * 5 + [second]
    assert [ions[1] for ions in generator.get_full_data()["pred_intensity"]] == [
        0.1,
        0.2,
        0.3,
        0.4,
        0.5,
        0.6,
        0.1,
    ]
    assert not caplog.messages


def test_shared_predictions_preserve_psm_identity_and_pin(koina_spectra, mzml_files, tmp_path):
    from optimhc.core.feature_generation import generate_features
    from optimhc.psm_container import PsmContainer
    from optimhc.rescore.mokapot import to_mokapot_dataframe

    _, predict = koina_spectra
    predict.return_value = {k: v[:1] for k, v in predict.return_value.items()}

    mzml_files(
        {
            "a.mzML": [(42, 2, [100.0, 200.0], [100.0, 50.0])],
            "b.mzML": [(42, 2, [100.0, 200.0], [50.0, 0.0])],
        }
    )
    psms = PsmContainer(
        pd.DataFrame(
            {
                "psm_id": [8, 4, 3],
                "run": ["a", "b", "a"],
                "scan": 42,
                "rank": 1,
                "sequence": ["UPEPMK", "CPEPMK", "CPEPMK"],
                "mods": "Acetyl@Any_N-term;Oxidation@M",
                "mod_sites": "0;5",
                "charge": 2,
                "proteins": ["P1", "P2", "DECOY_P3"],
                "is_decoy": [False, False, True],
            }
        )
    )
    before = psms.df.copy()
    pin = to_mokapot_dataframe(psms)
    result = generate_features(
        psms,
        {
            "removePreNxtAA": False,
            "featureGenerator": [
                {
                    "name": "SpectralSimilarity",
                    "params": {
                        "model": "test-model",
                        "mzmlDir": str(tmp_path),
                        "url": "example.invalid",
                        "collisionEnergy": 28,
                    },
                }
            ],
        },
    )
    assert predict.call_args.args[0]["peptide_sequences"].tolist() == [
        "[UNIMOD:1]-CPEPM[UNIMOD:35]K"
    ]
    assert list(result.feature_groups) == ["Original", "SpectralSimilarity"]
    assert len(result.feature_groups["SpectralSimilarity"]) == 8
    assert psms.df["predicted_seen_nonzero"].tolist() == [2, 1, 2]
    assert not result.raw_predictions
    pd.testing.assert_frame_equal(before, psms.df[before.columns])
    pd.testing.assert_frame_equal(pin, to_mokapot_dataframe(psms, ("rank",)))


def test_missing_model_field_fails_before_first_submission(koina_spectra, koina_client):
    generator, predict = koina_spectra
    client = koina_client
    client.model_inputs["instrument_types"] = ([-1, 1], "BYTES")
    with pytest.raises(ValueError, match="instrument_types"):
        generator.generate_features()
    predict.assert_not_called()
    client.client.close.assert_called_once()


def test_malformed_zero_mz_above_cutoff_names_the_request(koina_spectra):
    generator, predict = koina_spectra
    predict.return_value["mz"][1, 1] = 0
    with pytest.raises(ValueError, match="Malformed.*request 1"):
        generator.generate_features()


@pytest.mark.parametrize(
    ("field", "invalid", "reason"),
    [
        ("peptides", "P", "length"),
        ("peptides", "PEPTIXE", "residue.*6"),
        ("peptides", "PEPP[UNIMOD:4]IDE", "site 4"),
        ("peptides", "[UNIMOD:28]-QPEPTIDE", "site 0"),
        ("peptides", "PEPQ[UNIMOD:28]TIDE", "site 4"),
        ("peptides", "M[UNIMOD:35][UNIMOD:35]PEP", "site 1"),
        ("peptides", "PEPTIDE-[UNIMOD:1]", "site -1"),
        ("peptides", "PEP[UNIMOD:99999]TIDE", "site 3"),
        ("charges", 2.75, "charge"),
        ("charges", 2**31, "charge"),
        ("collision_energies", float("nan"), "NCE"),
        ("collision_energies", 1e50, "NCE"),
        ("instruments", "typo", "instrument"),
    ],
)
def test_last_invalid_candidate_prevents_any_connection(
    mzml_files, koina_client, field, invalid, reason
):
    mzml_files({"run.mzML": [(10, None, [100, 200], [100, 30])]})
    rows = dict(
        peptides=["PEPTIDE", "EDITPEP"],
        charges=[2, 2],
        collision_energies=[28, 28],
        instruments=["QE", "QE"],
    )
    rows[field][-1] = invalid
    with pytest.raises(ValueError, match=rf"candidate 17.*{reason}"):
        spectral_similarity.SpectralSimilarityFeatureGenerator(
            spectrum_ids=[2, 17],
            scan_ids=[10, 10],
            mz_file_paths=["run.mzML"] * 2,
            model_type="AlphaPeptDeep_ms2_generic",
            **rows,
        ).generate_features()
    transport.Koina.assert_not_called()


def test_custom_models_use_their_declared_tensor_types_only(koina_spectra, koina_client):
    generator, predict = koina_spectra
    koina_client.model_inputs = {
        "peptide_sequences": ([-1, 1], "BYTES"),
        "precursor_charges": ([-1, 1], "INT64"),
    }
    koina_client.model_outputs = {"mz": "FP64", "intensities": "FP64"}
    generator.generate_features()
    assert list(predict.call_args.args[0]) == ["peptide_sequences", "precursor_charges"]


def test_generic_accepts_paired_terminal_and_residue_modifications(mzml_files, koina_client):
    mzml_files({"run.mzML": [(10, 2, [100, 200], [100, 30])]})
    koina_client.model_inputs["instrument_types"] = ([-1, 1], "BYTES")
    koina_client.predict.return_value = {
        "mz": [[100.0, 200.0]] * 2,
        "intensities": [[1.0, 0.3]] * 2,
    }
    peptides = ["[UNIMOD:1]-UM[UNIMOD:35]PEP-[UNIMOD:2]", "Q[UNIMOD:28]PEP"]
    generator = spectral_similarity.SpectralSimilarityFeatureGenerator(
        spectrum_ids=[5, 7],
        peptides=peptides,
        charges=[2, 2],
        scan_ids=[10, 10],
        mz_file_paths=["run.mzML"] * 2,
        model_type="AlphaPeptDeep_ms2_generic",
        collision_energies=[28, 28],
        instruments=["Lumos", "timsTOF"],
    )
    generator.generate_features()
    assert koina_client.predict.call_args.args[0]["peptide_sequences"].tolist() == [
        "[UNIMOD:1]-CM[UNIMOD:35]PEP-[UNIMOD:2]",
        "Q[UNIMOD:28]PEP",
    ]


@pytest.mark.parametrize("generic", [False, True])
def test_only_declared_conditions_distinguish_requests_and_appear_in_outputs(
    generic, koina, mzml_files
):
    client = koina.return_value
    if generic:
        client.model_inputs.update(
            collision_energies=([-1, 1], "FP32"), instrument_types=([-1, 1], "BYTES")
        )
    mzml_files({"run.mzML": [(10, 2, [100, 200], [100, 30]), (11, 2, [100], [20])]})
    generator = spectral_similarity.SpectralSimilarityFeatureGenerator(
        spectrum_ids=[5, 3],
        peptides=["PEPTIDE"] * 2,
        charges=[2, 2],
        scan_ids=[10, 11],
        mz_file_paths=["run.mzML"] * 2,
        model_type="AlphaPeptDeep_ms2_generic" if generic else "custom",
        collision_energies=[28, 28 if generic else 30],
        instruments=["QE", "QE" if generic else "Lumos"],
        fragmentation_types=["HCD", "CID"],
    )
    features = generator.generate_features()
    assert features["predicted_seen_nonzero"].tolist() == [2, 1]
    submitted = client.predict.call_args.args[0]
    assert len(submitted) == 1
    assert set(submitted) == set(client.model_inputs)
    raw = generator.get_raw_predictions()
    assert len(raw) == 2
    assert set(raw) == {*client.model_inputs, "mz", "intensities", "annotation"}
    record = generator.prediction_metadata
    assert record["unique_requests"] == 1
    assert "fragmentation" not in record
    if generic:
        assert record["prediction_nce"] == 28 and record["instrument"] == "QE"
    else:
        assert "prediction_nce" not in record and "instrument" not in record
    client.client.close.assert_called_once()
