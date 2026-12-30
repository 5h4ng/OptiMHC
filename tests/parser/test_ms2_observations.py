"""Exercise raw Pyteomics records before any scan or precursor reduction."""

from base64 import b64encode
from contextlib import nullcontext
from struct import pack

import pytest
from pyteomics import mzml

from optimhc.parser.ms2 import read_ms2_observations


@pytest.fixture
def spectrum():
    return {
        "id": "controllerType=0 controllerNumber=1 scan=10",
        "ms level": 2,
        "precursorList": {
            "precursor": [
                {
                    "isolationWindow": {"ms level": 1},
                    "selectedIonList": {"selectedIon": [{"charge state": 2}]},
                }
            ]
        },
        "m/z array": [100.0, 200.0],
        "intensity array": [100.0, 30.0],
    }


@pytest.fixture
def read(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "run_a.mzML").touch()

    def load(records, charges=(2,)):
        monkeypatch.setattr(mzml, "read", lambda path: nullcontext(records))
        return read_ms2_observations(("run_a.mzML", 10, charge) for charge in charges)

    return load


def test_require_one_requested_record_even_for_competing_candidates(read, spectrum):
    with pytest.raises(ValueError, match=r"run_a.*10.*duplicate"):
        read([spectrum, spectrum])
    with pytest.raises(ValueError, match=r"run_a.*10.*missing"):
        read([])
    other = {"id": "scan=11", "ms level": 1}
    observations = read([other, spectrum, other], charges=(2, 2))
    assert list(observations) == [("run_a.mzML", 10)]


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"ms level": 1}, "MS level"),
        ({"ms level": None}, "MS level"),
        ({"m/z array": None}, "m/z"),
        ({"intensity array": None}, "intensity"),
        ({"m/z array": []}, "m/z"),
        ({"intensity array": []}, "intensity"),
        ({"m/z array": [100.0]}, "length"),
        ({"intensity array": [float("inf"), 2.0]}, "intensity"),
        ({"m/z array": [100.0, float("nan")]}, "m/z"),
        ({"m/z array": [[1.0, 2.0]]}, "m/z"),
        ({"intensity array": ["invalid"]}, "intensity"),
    ],
)
def test_validate_spectrum_level_and_paired_arrays(read, spectrum, change, reason):
    with pytest.raises(ValueError, match=rf"run_a.*10.*{reason}"):
        record = {**spectrum, **change}
        if next(iter(change.values())) is None:
            del record[next(iter(change))]
        read([record])


@pytest.mark.parametrize("level", ["precursor", "selectedIon"])
@pytest.mark.parametrize("count", [0, 2])
def test_precursor_and_selected_ion_must_be_unambiguous(read, spectrum, level, count):
    precursors = spectrum["precursorList"]["precursor"]
    entries = (
        precursors if level == "precursor" else precursors[0]["selectedIonList"]["selectedIon"]
    )
    entries[:] = entries * count
    with pytest.raises(ValueError, match=r"run_a.*10.*precursor"):
        read([spectrum])


@pytest.mark.parametrize(
    "charge", [None, False, "", "invalid", 2.1, 0, -2, float("nan"), float("inf")]
)
def test_malformed_charge_cannot_use_candidate_fallback(read, spectrum, charge):
    ion = spectrum["precursorList"]["precursor"][0]["selectedIonList"]["selectedIon"][0]
    ion["charge state"] = charge
    with pytest.raises(ValueError, match=r"run_a.*10.*malformed.*charge"):
        read([spectrum])


def test_observed_charge_must_match_every_candidate(read, spectrum):
    with pytest.raises(ValueError, match=r"run_a.*10.*charge 2.*3"):
        read([spectrum], charges=(2, 3))


def test_missing_charge_warns_once_and_allows_distinct_candidates(read, spectrum, caplog):
    ion = spectrum["precursorList"]["precursor"][0]["selectedIonList"]["selectedIon"][0]
    del ion["charge state"]
    observed = read([spectrum], charges=(2, 3))
    assert len(observed) == 1
    assert len(caplog.messages) == 1
    assert "run_a.mzML, scan 10: measured charge absent" in caplog.messages[0]


def test_unreadable_mzml_reports_run(tmp_path):
    path = tmp_path / "run_a.mzML"
    path.write_text("<mzML>")
    with pytest.raises(ValueError, match=r"run_a.*cannot read"):
        read_ms2_observations([(str(path), 10, 2)])


def test_skip_unrelated_identifiers_and_read_a_scan_token_before_other_fields(read, spectrum):
    spectrum["id"] = "scan=10 other=1"
    observed = read([{"id": "index=99"}, spectrum])
    assert list(observed) == [("run_a.mzML", 10)]


def _binary(name, accession, value):
    encoded = b64encode(pack("<d", value)).decode()
    return f"""<binaryDataArray encodedLength="{len(encoded)}">
        <cvParam cvRef="MS" accession="MS:{accession}" name="{name}" value=""/>
        <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
        <cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>
        <binary>{encoded}</binary>
    </binaryDataArray>"""


@pytest.mark.parametrize(
    ("level", "charge", "error"),
    [("2", "2", None), ("2.5", "2", "MS level"), ("2", "2.5", "malformed.*charge")],
)
def test_mzml_numeric_fields_are_checked_before_integer_conversion(tmp_path, level, charge, error):
    path = tmp_path / "run_a.mzML"
    path.write_text(f"""<?xml version="1.0" encoding="UTF-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="run"><spectrumList count="1">
    <spectrum id="scan=10" index="0" defaultArrayLength="1">
      <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{level}"/>
      <precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
        <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="{charge}"/>
      </selectedIon></selectedIonList></precursor></precursorList>
      <binaryDataArrayList count="2">
        {_binary("m/z array", "1000514", 100.0)}
        {_binary("intensity array", "1000515", 20.0)}
      </binaryDataArrayList>
    </spectrum>
  </spectrumList></run>
</mzML>""")
    candidates = [(str(path), 10, 2)]
    if error:
        with pytest.raises(ValueError, match=rf"run_a.*10.*{error}"):
            read_ms2_observations(candidates)
    else:
        observed = read_ms2_observations(candidates)
        assert observed[str(path), 10].mz.tolist() == [100.0]
