"""Local prediction with the generic AlphaPeptDeep MS2 model."""

from __future__ import annotations

import hashlib
import logging
import shutil
import tempfile
import urllib.request
import zipfile
from dataclasses import dataclass
from http.client import HTTPException, HTTPMessage
from pathlib import Path
from typing import IO, TYPE_CHECKING

import numpy as np
import pandas as pd

from optimhc.prediction.ms2 import MS2Prediction, pack_fragments, validate_request_ids

if TYPE_CHECKING:
    from peptdeep.model.ms2 import pDeepModel

BUNDLE_SHA256 = "345cb24154843ad320181b6feaeaf6e7a284d88f1b52dfe9648e0aa5d594b958"
MS2_SHA256 = "af337d4047639beca05e7def59bc4c55b063329cc2fb43c4130a1018992bb8a8"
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
    model_path: str | None
    device: str

    def predict_ms2(self, precursor_df: pd.DataFrame) -> MS2Prediction:
        try:
            import torch
            from alphabase.peptide.fragment import create_fragment_mz_dataframe

            device = self.device
            if device == "auto":
                device = "cuda" if torch.cuda.is_available() else "cpu"
            elif device == "cuda" and not torch.cuda.is_available():
                raise ValueError("Requested CUDA for AlphaPeptDeep but CUDA is unavailable.")
            model, source = (
                load_ms2_model(Path(self.model_path))
                if self.model_path is not None
                else _default_model()
            )
        except ImportError as error:
            raise ImportError(_INSTALL) from error
        if device == "cuda":
            model.set_device("cuda", device_ids=[0])
        if model.device.type != device:
            raise ValueError(f"AlphaPeptDeep failed to select {device.upper()}.")
        logging.getLogger(__name__).info(
            "AlphaPeptDeep MS2 device=%s weights=%s", model.device.type, source
        )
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
        return pack_fragments(
            ordered[precursor_df.columns],
            fragments,
            lengths * len(labels),
            device=model.device.type,
            weight_source=source,
        )


def load_ms2_model(path: Path, *, expected_sha256: str | None = None) -> tuple[pDeepModel, str]:
    """Load a complete generic state dict without touching the base model bundle."""
    import torch
    from peptdeep.model.ms2 import pDeepModel

    model = pDeepModel(device="cpu")
    try:
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
            if expected_sha256 is not None and digest != expected_sha256:
                raise ValueError("Checkpoint SHA-256 mismatch")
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
    source = "explicit" if expected_sha256 is None else "pretrained_models_v3.zip/generic/ms2.pth"
    return model, f"{source} sha256:{digest}"


class _HTTPSRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(
        self,
        req: urllib.request.Request,
        fp: IO[bytes],
        code: int,
        msg: str,
        headers: HTTPMessage,
        newurl: str,
    ) -> urllib.request.Request | None:
        if not newurl.startswith("https://"):
            raise ValueError("AlphaPeptDeep weights require HTTPS throughout the download.")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _default_model() -> tuple[pDeepModel, str]:
    cache = Path.home() / ".cache/optimhc/alphapeptdeep/v3/ms2.pth"
    if cache.exists():
        return load_ms2_model(cache, expected_sha256=MS2_SHA256)

    cache.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache.parent) as directory:
        bundle = Path(directory) / "pretrained_models_v3.zip"
        checkpoint = Path(directory) / "ms2.pth"
        request = urllib.request.Request(
            "https://api.github.com/repos/MannLabs/alphapeptdeep/releases/assets/251096179",
            headers={"Accept": "application/octet-stream"},
        )
        opener = urllib.request.build_opener(_HTTPSRedirect())
        try:
            with opener.open(request, timeout=60) as response, bundle.open("wb") as stream:
                shutil.copyfileobj(response, stream)
            with bundle.open("rb") as source:
                if hashlib.file_digest(source, "sha256").hexdigest() != BUNDLE_SHA256:
                    raise ValueError("AlphaPeptDeep bundle SHA-256 mismatch.")
            with zipfile.ZipFile(bundle) as archive:
                checkpoint.write_bytes(archive.read("generic/ms2.pth"))
        except (OSError, HTTPException, zipfile.BadZipFile, KeyError) as error:
            raise ValueError("Cannot prepare the AlphaPeptDeep MS2 weights.") from error
        loaded = load_ms2_model(checkpoint, expected_sha256=MS2_SHA256)
        checkpoint.replace(cache)
        return loaded
