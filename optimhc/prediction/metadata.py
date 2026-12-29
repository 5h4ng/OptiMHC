"""Analysis-level MS2 prediction settings, independent of the fragment tables."""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

from optimhc import __version__
from optimhc.prediction.ms2 import MS2Prediction


def _version(package: str) -> str:
    try:
        return version(package)
    except PackageNotFoundError:
        return "unknown"


def ms2_metadata(
    prediction: MS2Prediction, backend: str, model: str, url: str, ssl: bool
) -> dict[str, object]:
    """Report only prediction conditions and deployment details, never candidate data."""
    requests = prediction.precursor_df
    versions = {"optimhc": __version__}
    record: dict[str, object] = {
        "backend": backend,
        "model": model,
        "unique_requests": len(requests),
        "versions": versions,
    }
    if backend == "koina":
        versions["koinapy"] = _version("koinapy")
        record.update(url=url, ssl=ssl, remote_version="unknown")
    else:
        for package in ("peptdeep", "alphabase", "torch"):
            versions[package] = _version(package)
        record.update(device=prediction.device, weight_source=prediction.weight_source)
    for column, key in (
        ("nce", "prediction_nce"),
        ("instrument", "instrument"),
        ("fragmentation", "fragmentation"),
    ):
        if column in requests:
            values = requests[column].drop_duplicates().tolist()
            record[key] = values[0] if len(values) == 1 else values
    return record
