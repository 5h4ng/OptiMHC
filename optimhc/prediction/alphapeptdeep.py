"""Local prediction with the generic AlphaPeptDeep MS2 model."""

from __future__ import annotations

import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from optimhc.prediction.ms2 import MS2Prediction, pack_fragments, validate_request_ids

if TYPE_CHECKING:
    from peptdeep.model.ms2 import pDeepModel

_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")
_INSTALL = "Local MS2 prediction requires optimhc[alphapeptdeep]."


def validate_local_candidates(rows: pd.DataFrame) -> None:
    """Check the full candidate set before deduplication or loading any weights."""
    try:
        from alphabase.constants.modification import MOD_MASS
        from peptdeep.settings import MOD_TO_FEATURE
    except ImportError as error:
        raise ImportError(_INSTALL) from error

    for row in rows.itertuples(index=False):
        try:
            if not 2 <= len(row.sequence) <= 198:
                raise ValueError("Peptide length must be 2–198 residues.")
            if set(row.sequence) - _RESIDUES:
                raise ValueError("Unsupported residue.")
            if (
                isinstance(row.charge, bool)
                or not isinstance(row.charge, (int, float))
                or not 1 <= row.charge <= np.iinfo(np.int32).max
                or int(row.charge) != row.charge
            ):
                raise ValueError("Expected a positive integer charge.")
            names = row.mods.split(";") if row.mods else []
            sites = row.mod_sites.split(";") if row.mod_sites else []
            if len(names) != len(sites):
                raise ValueError("Modification names and sites must be aligned.")
            for name, site in zip(names, sites):
                if (
                    name not in MOD_TO_FEATURE
                    or name not in MOD_MASS
                    or not _matches_site(row.sequence, name, int(site))
                ):
                    raise ValueError(f"Unsupported modification {name} at site {site}.")
        except ValueError as error:
            raise ValueError(f"AlphaPeptDeep candidate {row.psm_id}: {error}") from error


def _matches_site(sequence: str, name: str, site: int) -> bool:
    location = name.rsplit("@", 1)[-1]
    if site in (0, -1):
        end = "N" if site == 0 else "C"
        return location.endswith(f"_{end}-term") and (
            "^" not in location or location.startswith(sequence[site] + "^")
        )
    return 1 <= site <= len(sequence) and location == sequence[site - 1]


@dataclass(frozen=True)
class AlphaPeptDeepMS2Predictor:
    model_path: str

    def predict_ms2(self, precursor_df: pd.DataFrame) -> MS2Prediction:
        try:
            from alphabase.peptide.fragment import create_fragment_mz_dataframe

            model = load_ms2_model(Path(self.model_path))
        except ImportError as error:
            raise ImportError(_INSTALL) from error
        rows = precursor_df.copy()
        intensity = model.predict(rows)
        validate_request_ids(rows, precursor_df)
        labels = model.charged_frag_types
        if not isinstance(intensity, pd.DataFrame) or list(intensity.columns) != labels:
            raise ValueError("Missing or malformed AlphaPeptDeep fragment intensities.")
        if not {"frag_start_idx", "frag_stop_idx"}.issubset(rows):
            raise ValueError("Missing AlphaPeptDeep fragment ranges.")
        ordered = rows.sort_values("frag_start_idx")
        starts = ordered["frag_start_idx"].to_numpy()
        stops = ordered["frag_stop_idx"].to_numpy()
        lengths = ordered["sequence"].str.len().to_numpy() - 1
        if (
            starts.dtype.kind not in "iu"
            or stops.dtype.kind not in "iu"
            or not np.array_equal(stops, lengths.cumsum())
            or not np.array_equal(starts, stops - lengths)
            or stops[-1] != len(intensity)
        ):
            raise ValueError("Malformed AlphaPeptDeep fragment ranges.")
        mz = create_fragment_mz_dataframe(rows, labels, reference_fragment_df=intensity)
        if (
            not isinstance(mz, pd.DataFrame)
            or not mz.columns.equals(intensity.columns)
            or not mz.index.equals(intensity.index)
            or not ordered.equals(rows.sort_values("frag_start_idx"))
        ):
            raise ValueError("Mismatched AlphaPeptDeep m/z and intensity fragment tables.")
        # Zero m/z masks unavailable neutral losses and fragment charges.
        intensity = intensity.mask(mz == 0, 0)
        fragments = pd.DataFrame(
            {"mz": mz.to_numpy().ravel(), "intensity": intensity.to_numpy().ravel()}
        )
        return pack_fragments(ordered[precursor_df.columns], fragments, lengths * len(labels))


def load_ms2_model(path: Path) -> pDeepModel:
    """Load a complete generic state dict without touching the base model bundle."""
    import torch
    from peptdeep.model.ms2 import pDeepModel

    model = pDeepModel(device="cpu")
    try:
        with path.open("rb") as stream:
            # PyTorch reads ZIP records without checking their CRCs.
            if zipfile.is_zipfile(stream):
                with zipfile.ZipFile(stream) as archive:
                    if archive.testzip() is not None:
                        raise ValueError("Checkpoint checksum mismatch")
            stream.seek(0)
            state = torch.load(stream, map_location="cpu", weights_only=True)
        if not all(torch.isfinite(tensor).all().item() for tensor in state.values()):
            raise ValueError("Nonfinite checkpoint parameters")
        model.model.load_state_dict(state, strict=True)
        if model.model.supported_charged_frag_types != model.charged_frag_types:
            raise ValueError("Incompatible charged fragment types")
    except Exception as error:
        raise ValueError(f"Cannot load AlphaPeptDeep MS2 checkpoint {path}: {error}") from error
    model.min_inten = 0
    return model
