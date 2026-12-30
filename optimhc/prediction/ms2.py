"""MS2 requests and flat fragment tables shared by the built-in predictors."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Protocol

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from optimhc.peptidoform import to_proforma

MS2_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")


def validate_charge(charge: object) -> None:
    """Require a positive integral charge representable by both MS2 backends."""
    if (
        isinstance(charge, bool)
        or not isinstance(charge, (int, float))
        or not (1 <= charge <= np.iinfo(np.int32).max and int(charge) == charge)
    ):
        raise ValueError("Expected a positive integer precursor charge.")


def render_candidates(rows: pd.DataFrame) -> list[str]:
    """Render paired sites once, before any legacy substitutions or sharing."""
    peptides = []
    for row in rows[["psm_id", "sequence", "mods", "mod_sites"]].itertuples(index=False):
        try:
            if bool(row.mods) != bool(row.mod_sites):
                raise ValueError("Modification names and sites must be aligned.")
            if row.mod_sites:
                for site in map(int, row.mod_sites.split(";")):
                    if not -1 <= site <= len(row.sequence):
                        raise ValueError(f"Modification site {site} lies outside the peptide.")
            peptides.append(to_proforma(row.sequence, row.mods, row.mod_sites))
        except ValueError as error:
            raise ValueError(f"MS2 candidate {row.psm_id}: {error}") from error
    return peptides


@dataclass(frozen=True)
class MS2Prediction:
    """One row per request with half-open offsets into the retained linear intensities."""

    precursor_df: pd.DataFrame
    fragment_df: pd.DataFrame
    device: str | None = None
    weight_source: str | None = None

    def validate(self, requests: pd.DataFrame) -> None:
        """Require complete request coverage and a partition of the fragment table."""
        rows = self.precursor_df
        validate_request_ids(rows, requests)
        ids = rows["precursor_idx"]
        starts = rows["flat_frag_start_idx"].to_numpy()
        stops = rows["flat_frag_stop_idx"].to_numpy()
        if starts.dtype.kind not in "iu" or stops.dtype.kind not in "iu":
            raise ValueError("Malformed MS2 fragment offsets")
        if (starts == stops).any():
            raise ValueError(f"Empty MS2 prediction for request {ids[starts == stops].iloc[0]}")
        order = np.argsort(starts)
        if (starts > stops).any() or not np.array_equal(
            np.r_[starts[order], len(self.fragment_df)], np.r_[0, stops[order]]
        ):
            raise ValueError("Malformed MS2 fragment ranges must cover all ions without overlap")
        values = self.fragment_df[["mz", "intensity"]].to_numpy()
        if values.dtype.kind not in "iuf" or not np.isfinite(values).all() or (values <= 0).any():
            raise ValueError("Malformed MS2 fragments require positive finite m/z and intensity")


def validate_request_ids(rows: pd.DataFrame, requests: pd.DataFrame) -> None:
    """Require exactly one response for every submitted precursor index."""
    if "precursor_idx" not in rows or rows["precursor_idx"].dtype.kind not in "iu":
        raise ValueError("Malformed or missing MS2 request indices")
    ids = rows["precursor_idx"]
    if ids.duplicated().any():
        raise ValueError(f"Duplicate MS2 prediction for request {ids[ids.duplicated()].iloc[0]}")
    missing = set(requests["precursor_idx"]).difference(ids)
    if missing:
        raise ValueError(f"Missing MS2 prediction for request {min(missing)}")
    if len(rows) != len(requests):
        raise ValueError("Unexpected MS2 prediction request ID")


class MS2Predictor(Protocol):
    """A single model and deployment or set of weights for one analysis."""

    def predict_ms2(self, precursor_df: pd.DataFrame) -> MS2Prediction: ...


def predict_candidates(
    predictor: MS2Predictor, candidates: pd.DataFrame
) -> tuple[MS2Prediction, pd.Series]:
    """Deduplicate effective inputs in encounter order and retain the candidate mapping."""
    inputs = candidates.drop(columns="psm_id")
    keys = (
        inputs.drop(columns=["sequence", "mods", "mod_sites"])
        if "model_peptide" in inputs
        else inputs
    )
    indices, _ = pd.factorize(pd.MultiIndex.from_frame(keys), sort=False)
    requests = inputs.loc[~keys.duplicated()].reset_index(drop=True)
    requests.insert(0, "precursor_idx", np.arange(len(requests)))
    mapping = pd.Series(indices, index=candidates["psm_id"], name="precursor_idx")
    result = predictor.predict_ms2(requests)
    result.validate(requests)
    return result, mapping


def validate_dense_fragments(mz: NDArray[Any], intensity: NDArray[Any], context: str) -> None:
    """Check model values before padding or unavailable ions can hide invalid cells."""
    for values in (mz, intensity):
        if values.dtype.kind not in "iuf" or not np.isfinite(values).all():
            raise ValueError(f"Malformed fragments for {context}: expected finite numbers.")


def pack_fragments(
    precursors: pd.DataFrame,
    fragments: pd.DataFrame,
    counts: NDArray[np.int64],
    *,
    device: str | None = None,
    weight_source: str | None = None,
) -> MS2Prediction:
    """Filter decoded ions once on the model's linear scale and pack contiguous ranges."""
    rows = precursors.reset_index(drop=True)
    if len(counts) != len(rows) or (counts < 0).any() or counts.sum() != len(fragments):
        raise ValueError("Malformed MS2 fragment counts")
    mz = fragments["mz"].to_numpy()
    intensity = fragments["intensity"].to_numpy()
    if mz.dtype.kind not in "iuf" or intensity.dtype.kind not in "iuf":
        raise ValueError("Malformed MS2 prediction requires numeric fragments")
    boundaries = counts.cumsum()
    invalid = (
        ~np.isfinite(mz)
        | ~np.isfinite(intensity)
        | (mz < 0)
        | (intensity < 0)
        | ((mz == 0) & (intensity > 0))
    )
    if invalid.any():
        row = boundaries.searchsorted(invalid.argmax(), side="right")
        request = rows["precursor_idx"].iat[row]
        raise ValueError(
            f"Malformed MS2 prediction for request {request}: invalid m/z or intensity"
        )
    keep = intensity > 0.0001
    # Map each original row boundary to the number of retained ions before it.
    stops = np.cumsum(np.r_[False, keep])[boundaries]
    rows["flat_frag_start_idx"] = np.r_[0, stops[:-1]]
    rows["flat_frag_stop_idx"] = stops
    return MS2Prediction(rows, fragments.loc[keep].reset_index(drop=True), device, weight_source)
