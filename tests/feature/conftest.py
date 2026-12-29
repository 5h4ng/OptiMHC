from contextlib import nullcontext
from pathlib import Path
from unittest.mock import Mock, create_autospec

import pytest
from pyteomics import mzml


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
