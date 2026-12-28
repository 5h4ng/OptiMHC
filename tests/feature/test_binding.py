from unittest.mock import create_autospec, patch

import pandas as pd
import pytest

from optimhc.psm_container import PsmContainer

# mhctools reconfigures the root logger on import and disables pytest log capture.
with patch("logging.config.fileConfig"):
    from optimhc.feature import netmhciipan, netmhcpan


@pytest.fixture(
    params=[
        (netmhcpan, "NetMHCpan41_BA", netmhcpan.NetMHCpanFeatureGenerator),
        (netmhciipan, "NetMHCIIpan43_BA", netmhciipan.NetMHCIIpanFeatureGenerator),
    ],
    ids=["NetMHCpan", "NetMHCIIpan"],
)
def binding_generator(request, monkeypatch):
    module, predictor, generator = request.param
    client = create_autospec(getattr(module, predictor))
    monkeypatch.setattr(module, predictor, client)
    predict = client.return_value.predict_peptides
    predict.return_value.to_dataframe.return_value = pd.DataFrame(
        [
            ("PEPTIDECK", "A", 0.4, 80.0, 3.0),
            ("PEPTIDEAK", "A", 0.9, 10.0, 2.0),
            ("PEPTIDEAK", "B", 0.8, 20.0, 1.0),
        ],
        columns=["peptide", "allele", "score", "affinity", "percentile_rank"],
    )
    return generator, predict


def test_binding_joins_lowest_percentile_rank_to_each_psm(binding_generator, rescoring_candidates):
    generator, predict = binding_generator
    psms = PsmContainer(rescoring_candidates.df.iloc[:3].copy())
    config = {"allele": ["A", "B"], "removePreNxtAA": False, "numProcesses": 1}
    binding = generator.from_config(psms, config, {})
    binding.apply(psms)

    assert sorted(predict.call_args.args[0]) == ["PEPTIDEAK", "PEPTIDECK"]
    assert psms.df["psm_id"].tolist() == [0, 1, 2]
    assert psms.df[binding.feature_columns].values.tolist() == [
        [0.8, 20.0, 1.0],
        [0.4, 80.0, 3.0],
        [0.8, 20.0, 1.0],
    ]


def test_binding_fills_missing_prediction_with_column_medians(binding_generator):
    generator, _ = binding_generator
    binding = generator(
        peptides=["PEPTIDEAK", "PEPTIDECK", "PEPTIDEGK"],
        alleles=["A", "B"],
        remove_pre_nxt_aa=False,
    )
    features = binding.generate_features().set_index("Peptide")

    assert features.loc["PEPTIDEGK"].tolist() == pytest.approx([0.6, 50.0, 2.0])
