"""Translate MS2 prediction requests to the ordered Koina tensor protocol."""

from __future__ import annotations

import logging
from collections.abc import Mapping
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
import pandas as pd
from koinapy import Koina

from optimhc.core.ms2_config import KOINA_GENERIC, validate_koina_endpoint
from optimhc.peptidoform import to_proforma
from optimhc.prediction.ms2 import (
    MS2Prediction,
    pack_fragments,
    predict_candidates,
    validate_dense_fragments,
)

logger = logging.getLogger(__name__)

_INPUTS = {
    "charge": "precursor_charges",
    "nce": "collision_energies",
    "instrument": "instrument_types",
    "fragmentation": "fragmentation_types",
}


def koina_inputs(rows: pd.DataFrame) -> pd.DataFrame:
    """Render only the temporary model input, preserving paired modification sites."""
    inputs = pd.DataFrame(index=rows.index)
    if "model_peptide" in rows:
        inputs["peptide_sequences"] = rows["model_peptide"]
    else:
        inputs["peptide_sequences"] = [
            to_proforma(seq, mods, sites)
            for seq, mods, sites in zip(rows["sequence"], rows["mods"], rows["mod_sites"])
        ]
    for field, name in _INPUTS.items():
        if field in rows:
            inputs[name] = rows[field]
    return inputs


def raw_predictions(prediction: MS2Prediction) -> pd.DataFrame:
    """Expand legacy Koina columns only when a caller requests them."""
    rows = prediction.precursor_df.sort_values("flat_frag_start_idx")
    counts = rows["flat_frag_stop_idx"] - rows["flat_frag_start_idx"]
    inputs = koina_inputs(rows)
    raw = inputs.loc[inputs.index.repeat(counts)].reset_index(drop=True)
    fragments = prediction.fragment_df
    raw["mz"] = fragments["mz"].to_numpy()
    raw["intensities"] = fragments["intensity"].to_numpy()
    raw["annotation"] = fragments["annotation"].to_numpy() if "annotation" in fragments else None
    return raw


def _check_deployment(model: Koina, generic: bool, inputs: pd.DataFrame) -> None:
    """Validate tensor declarations before Koinapy casts or submits any row."""
    if type(model.batchsize) is not int or model.batchsize < 1:
        raise ValueError("Koina must declare a positive batch size.")
    expected = {
        "peptide_sequences": "BYTES",
        "precursor_charges": "INT32",
        "collision_energies": "FP32",
        "instrument_types": "BYTES",
    }
    if generic and model.model_inputs.keys() != expected.keys():
        raise ValueError(
            f"Incompatible Koina model inputs: {sorted(model.model_inputs.keys() ^ expected.keys())}."
        )
    if not model.model_inputs:
        raise ValueError("Koina did not declare model inputs.")
    for name, (shape, dtype) in model.model_inputs.items():
        if name not in inputs:
            raise ValueError(f"Missing required Koina input {name}.")
        valid = dtype == expected.get(name, "BYTES")
        if not generic and name in ("precursor_charges", "collision_energies"):
            if dtype in ("INT16", "INT32", "INT64"):
                bounds = np.iinfo(dtype.lower())
                values = inputs[name]
                valid = values.between(bounds.min, bounds.max).all() and (values % 1 == 0).all()
            elif dtype == "FP32":
                valid = True
        if list(shape) != [-1, 1] or not valid:
            raise ValueError(f"Incompatible Koina tensor for {name}.")
    supported = {"FP32"} if generic else {"FP16", "FP32", "FP64"}
    for name in ("mz", "intensities"):
        if model.model_outputs.get(name) not in supported:
            raise ValueError(f"Missing or incompatible Koina output {name}.")


def predict_koina_candidates(
    candidates: pd.DataFrame, *, model_name: str, url: str, ssl: bool
) -> tuple[MS2Prediction, pd.Series]:
    """Bind one deployment and share requests only by its applicable conditions."""
    validate_koina_endpoint(url, ssl)
    logger.info("Connecting to Koina at %s (TLS=%s), model %s", url, ssl, model_name)
    try:
        model = Koina(model_name, url, ssl=ssl)
    except Exception as error:
        raise RuntimeError(
            f"Could not initialize Koina model {model_name} at {url} ({type(error).__name__})."
        ) from None
    try:
        _check_deployment(model, model_name == KOINA_GENERIC, koina_inputs(candidates))
        unused = [
            field
            for field, name in _INPUTS.items()
            if field != "charge" and field in candidates and name not in model.model_inputs
        ]
        return predict_candidates(KoinaMS2Predictor(model), candidates.drop(columns=unused))
    finally:
        model.client.close()


@dataclass(frozen=True)
class KoinaMS2Predictor:
    """Koina responses have no IDs and must preserve order within each submission."""

    model: Koina

    def predict_ms2(self, precursor_df: pd.DataFrame) -> MS2Prediction:
        model = self.model
        inputs = koina_inputs(precursor_df)[list(model.model_inputs)]
        size = model.batchsize

        def submit(start: int) -> tuple[pd.DataFrame, list[int]]:
            batch = inputs.iloc[start : start + size]
            request = precursor_df["precursor_idx"].iat[start]
            context = f"Koina batch starting at request {request}"
            try:
                response = model.predict(
                    batch, df_output=False, mode="sync", disable_progress_bar=True
                )
            except Exception as error:
                # Server errors can echo an entire batch of peptide sequences.
                raise RuntimeError(
                    f"{context} failed during prediction ({type(error).__name__})."
                ) from None
            return _decode_batch(response, len(batch), context)

        # map yields submission order even when a later response arrives first.
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = pool.map(submit, range(0, len(inputs), size))
            tables, widths = zip(*results)
        return pack_fragments(
            precursor_df, pd.concat(tables, ignore_index=True), np.concatenate(widths)
        )


def _decode_batch(
    response: Mapping[str, object], expected: int, context: str
) -> tuple[pd.DataFrame, list[int]]:
    """Decode only one batch because tensor widths can vary between submissions."""
    if not response or response.get("mz") is None or response.get("intensities") is None:
        raise ValueError(f"Missing predicted spectra for {context}")
    mz = np.asarray(response["mz"])
    intensity = np.asarray(response["intensities"])
    if mz.ndim != 2 or intensity.shape != mz.shape:
        raise ValueError(f"Malformed m/z or intensity shape for {context}")
    if len(mz) < expected:
        raise ValueError(f"Missing predicted spectra for {context}")
    if len(mz) > expected:
        raise ValueError(f"Duplicate or unexpected predicted spectra for {context}")
    validate_dense_fragments(mz, intensity, context)
    # The generic model pads with (-1, -1). A masked ion may retain its m/z.
    masked = (intensity == -1) & ((mz == -1) | (mz >= 0))
    fragments = pd.DataFrame({"mz": mz[~masked], "intensity": intensity[~masked]})
    if "annotation" in response:
        annotation = np.asarray(response["annotation"])
        if annotation.shape != mz.shape:
            raise ValueError(f"Malformed annotation shape for {context}")
        fragments["annotation"] = annotation[~masked]
    return fragments, (~masked).sum(axis=1).tolist()
