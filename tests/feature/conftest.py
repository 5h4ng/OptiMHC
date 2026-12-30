import json
import sys
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, create_autospec

import numpy as np
import pandas as pd
import pytest
from pyteomics import mzml


@pytest.fixture
def read_ms2_log(caplog):
    """Read the single prediction summary logged since the last check."""
    caplog.set_level("INFO", logger="optimhc.feature.spectral_similarity")

    def read():
        prefix = "MS2 prediction: "
        reports = [message for message in caplog.messages if message.startswith(prefix)]
        assert len(reports) == 1
        assert "PEPTIDE" not in reports[0]
        caplog.clear()
        return json.loads(reports[0].removeprefix(prefix))

    return read


@pytest.fixture
def mzml_files(tmp_path, monkeypatch):
    """Supply Pyteomics records from (scan, charge, m/z, intensity) tuples."""
    monkeypatch.chdir(tmp_path)

    def records(rows):
        for scan, charge, mz, intensity in rows:
            ion = {} if charge is None else {"charge state": charge}
            yield {
                "id": f"scan={scan}",
                "ms level": 2,
                "precursorList": {"precursor": [{"selectedIonList": {"selectedIon": [ion]}}]},
                "m/z array": mz,
                "intensity array": intensity,
            }

    def install(runs):
        for name in runs:
            (tmp_path / name).touch()
        read = Mock(side_effect=lambda path: nullcontext(records(runs[Path(path).name])))
        monkeypatch.setattr(mzml, "read", read)
        return read

    return install


@pytest.fixture
def koina(monkeypatch):
    """Simulate Koinapy's deployment metadata and synchronous tensor transport."""
    from optimhc.prediction import koina as transport

    client = create_autospec(transport.Koina)
    monkeypatch.setattr(transport, "Koina", client)
    client.return_value.client = Mock()
    client.return_value.model_inputs = {
        "peptide_sequences": ([-1, 1], "BYTES"),
        "precursor_charges": ([-1, 1], "INT32"),
    }
    client.return_value.model_outputs = {"mz": "FP32", "intensities": "FP32"}
    client.return_value.batchsize = 32
    client.return_value.predict.side_effect = lambda batch, **kwargs: {
        "mz": [[100.0, 200.0]] * len(batch),
        "intensities": [[1.0, 0.3]] * len(batch),
    }
    return client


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
        values = pd.DataFrame(0.0, index=reference_fragment_df.index, columns=labels)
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
