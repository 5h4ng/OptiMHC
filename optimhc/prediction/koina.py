"""Translate MS2 prediction requests to the ordered Koina tensor protocol."""

from __future__ import annotations

from collections.abc import Mapping
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
import pandas as pd
from koinapy import Koina

from optimhc.peptidoform import to_proforma
from optimhc.prediction.ms2 import MS2Prediction, pack_fragments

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


@dataclass(frozen=True)
class KoinaMS2Predictor:
    """Koina responses have no IDs and must preserve order within each submission."""

    model: str
    url: str
    ssl: bool

    def predict_ms2(self, precursor_df: pd.DataFrame) -> MS2Prediction:
        inputs = koina_inputs(precursor_df)
        model = Koina(self.model, self.url, ssl=self.ssl)
        try:
            missing = set(model.model_inputs).difference(inputs.columns)
            if missing:
                raise ValueError(
                    f"Missing required Koina inputs for {self.model}: {sorted(missing)}"
                )
            inputs = inputs[list(model.model_inputs)]
            size = model.batchsize

            def submit(start: int) -> tuple[pd.DataFrame, list[int]]:
                batch = inputs.iloc[start : start + size]
                response = model.predict(
                    batch, df_output=False, mode="sync", disable_progress_bar=True
                )
                request = precursor_df["precursor_idx"].iat[start]
                context = f"Koina batch starting at request {request}"
                return _decode_batch(response, len(batch), context)

            # map yields submission order even when a later response arrives first.
            with ThreadPoolExecutor(max_workers=4) as pool:
                results = pool.map(submit, range(0, len(inputs), size))
                tables, widths = zip(*results)
            return pack_fragments(
                precursor_df, pd.concat(tables, ignore_index=True), np.concatenate(widths)
            )
        finally:
            model.client.close()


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
    if mz.dtype.kind not in "iuf" or intensity.dtype.kind not in "iuf":
        raise ValueError(f"Malformed nonnumeric fragments for {context}")
    # The generic model pads with (-1, -1). A masked ion may retain its m/z.
    masked = (intensity == -1) & ((mz == -1) | (mz >= 0))
    fragments = pd.DataFrame({"mz": mz[~masked], "intensity": intensity[~masked]})
    if "annotation" in response:
        annotation = np.asarray(response["annotation"])
        if annotation.shape != mz.shape:
            raise ValueError(f"Malformed annotation shape for {context}")
        fragments["annotation"] = annotation[~masked]
    return fragments, (~masked).sum(axis=1).tolist()
