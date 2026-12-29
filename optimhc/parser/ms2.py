"""Read only requested MS/MS observations for spectral similarity."""

import logging
import re
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
from numpy.typing import NDArray
from pyteomics import mzml

logger = logging.getLogger(__name__)


class ObservedSpectrum(NamedTuple):
    mz: NDArray[np.float64]
    intensity: NDArray[np.float64]


def _required_scans(candidates: Iterable[tuple[str, int, int]]) -> dict[str, dict[int, set[int]]]:
    """Check all files before loading peaks and group candidate charges by file and scan."""
    required: dict[str, dict[int, set[int]]] = {}
    for path, scan, charge in candidates:
        required.setdefault(path, {}).setdefault(scan, set()).add(charge)
    for path, scans in required.items():
        if not Path(path).is_file():
            raise ValueError(f"{path}, scan {next(iter(scans))}: missing mzML file.")
    return required


def _check_charge(spectrum: dict[str, Any], charges: set[int], context: str) -> None:
    try:
        (precursor,) = spectrum["precursorList"]["precursor"]
        (ion,) = precursor["selectedIonList"]["selectedIon"]
        if not isinstance(ion, dict):
            raise TypeError("Invalid selected ion")
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"{context}: expected one precursor and one selected ion.") from exc

    if "charge state" not in ion:
        logger.warning("%s: measured charge absent, using each candidate's charge.", context)
        return
    value = ion["charge state"]
    try:
        charge = int(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{context}: malformed precursor charge {value!r}.") from exc
    if isinstance(value, bool) or charge < 1 or (not isinstance(value, str) and value != charge):
        raise ValueError(f"{context}: malformed precursor charge {value!r}.")
    if charges != {charge}:
        raise ValueError(
            f"{context}: measured charge {charge} conflicts with candidate charge(s) "
            f"{sorted(charges - {charge})}."
        )


def _peak_array(values: object, field: str, context: str) -> NDArray[np.float64]:
    try:
        peaks = np.asarray(values)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{context}: malformed {field} array.") from exc
    if (
        peaks.ndim != 1
        or not peaks.size
        or peaks.dtype.kind not in "iuf"
        or not np.isfinite(peaks).all()
    ):
        raise ValueError(f"{context}: expected a nonempty finite {field} array.")
    return np.asarray(peaks, dtype=np.float64)


def _records(path: str) -> Iterator[dict[str, Any]]:
    try:
        with mzml.read(path) as reader:
            yield from reader
    except Exception as exc:
        raise ValueError(f"{path}: cannot read mzML spectra: {exc}") from exc


def read_ms2_observations(
    candidates: Iterable[tuple[str, int, int]],
) -> dict[tuple[str, int], ObservedSpectrum]:
    """Load one observed spectrum per requested (mzML path, scan) before prediction."""
    observations: dict[tuple[str, int], ObservedSpectrum] = {}
    for path, scans in _required_scans(candidates).items():
        for spectrum in _records(path):
            identifier = spectrum.get("id", "")
            match = re.search(r"(?:^|\s)scan=(\d+)(?=\s|$)|^(\d+)$", identifier)
            if match is None:
                continue
            scan = int(match[1] or match[2])
            if scan not in scans:
                continue
            key = (path, scan)
            if key in observations:
                raise ValueError(f"{path}, scan {scan}: duplicate spectrum.")
            context = f"{path}, scan {scan}"
            if spectrum.get("ms level") != 2:
                raise ValueError(f"{context}: expected MS level 2.")
            _check_charge(spectrum, scans[scan], context)
            mz = _peak_array(spectrum.get("m/z array"), "m/z", context)
            intensity = _peak_array(spectrum.get("intensity array"), "intensity", context)
            if len(mz) != len(intensity):
                raise ValueError(f"{context}: m/z and intensity arrays differ in length.")
            observations[key] = ObservedSpectrum(mz, intensity)
        for scan in scans:
            if (path, scan) not in observations:
                raise ValueError(f"{path}, scan {scan}: missing spectrum.")
    return observations
