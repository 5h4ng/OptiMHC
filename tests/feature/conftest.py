from contextlib import nullcontext
from pathlib import Path
from unittest.mock import Mock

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
