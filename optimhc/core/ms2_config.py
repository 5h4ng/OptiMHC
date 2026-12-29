"""Resolve measured MS/MS inputs and model selection without mutating configuration."""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    from optimhc.core.config import Config


KOINA_URL = "koina.wilhelmlab.org:443"
KOINA_GENERIC = "AlphaPeptDeep_ms2_generic"
KOINA_INSTRUMENTS = frozenset({"QE", "LUMOS", "TIMSTOF", "SCIEXTOF"})


@dataclass(frozen=True)
class MS2Settings:
    directory: str
    backend: str
    model: str
    instrument: str | None
    nce: float | None
    fragmentation: str | None
    url: str
    ssl: bool
    model_path: str | None = None
    device: str = "auto"


def resolve_ms2(config: Config | dict[str, Any], params: dict[str, Any]) -> MS2Settings:
    """Resolve the active model independently of the mzML directory."""
    misplaced = ("prediction.ms2", "ms2", "backend", "modelPath", "device")
    if any(key in config for key in misplaced) or any(
        isinstance(entry, dict)
        and entry.get("name") == "SpectralSimilarity"
        and any(key in entry for key in ("prediction", *misplaced))
        for entry in config.get("featureGenerator") or []
    ):
        raise ValueError("Nest prediction.ms2 under the top-level prediction mapping.")
    if not isinstance(params, dict):
        raise ValueError("SpectralSimilarity.params must be a mapping.")
    if ("mzmlDir" in config) == ("mzmlDir" in params):
        raise ValueError(
            "Specify exactly one of top-level mzmlDir and SpectralSimilarity.params.mzmlDir."
        )
    directory = config.get("mzmlDir", params.get("mzmlDir"))
    if not isinstance(directory, str) or not directory.strip() or not os.path.isdir(directory):
        raise ValueError(f"mzmlDir must name an existing directory, got {directory!r}.")

    validate_comparison(params.get("tolerance", 20), params.get("numTopPeaks", 36))
    prediction = config.get("prediction", {})
    if not isinstance(prediction, dict) or ("prediction" in config and "ms2" not in prediction):
        raise ValueError("Expected prediction.ms2 settings in a mapping.")
    modern = "ms2" in prediction
    options = prediction["ms2"] if modern else params
    if not isinstance(options, dict):
        raise ValueError("prediction.ms2 must be a mapping.")
    comparison = {"mzmlDir", "tolerance", "numTopPeaks"}
    if modern and (mixed := params.keys() - comparison):
        raise ValueError(
            f"Cannot mix prediction.ms2 with SpectralSimilarity.params keys {sorted(mixed)}."
        )

    substitutions = config.get("modificationMap")
    if substitutions is not None and not isinstance(substitutions, dict):
        raise ValueError("modificationMap must be a mapping.")
    if modern and substitutions:
        raise ValueError("Review and remove modificationMap before using prediction.ms2.")

    backend = options.get("backend") if modern else "koina"
    if backend not in ("koina", "alphapeptdeep"):
        raise ValueError("prediction.ms2.backend must be koina or alphapeptdeep.")
    allowed = {"model", "instrument", "collisionEnergy"}
    allowed |= {"backend"} if modern else comparison | {"fragmentationType"}
    allowed |= {"url", "ssl"} if backend == "koina" else {"modelPath", "device"}
    source = "prediction.ms2" if modern else "SpectralSimilarity.params"
    if extra := options.keys() - allowed:
        raise ValueError(f"Unsupported {source} keys for {backend}: {sorted(extra)}.")

    model = options.get("model")
    expected = KOINA_GENERIC if backend == "koina" else "generic"
    if not isinstance(model, str) or not model.strip() or (modern and model != expected):
        raise ValueError(f"Invalid or missing {source}.model for {backend}.")
    generic = modern or model == KOINA_GENERIC
    instrument = options.get("instrument")
    if generic or instrument is not None:
        if not isinstance(instrument, str) or not instrument.strip():
            raise ValueError(f"{source}.instrument must be a nonempty string.")
        if model == KOINA_GENERIC and instrument.upper() not in KOINA_INSTRUMENTS:
            raise ValueError(f"Unsupported {source}.instrument for {model}.")
    nce = options.get("collisionEnergy")
    if generic or nce is not None:
        if isinstance(nce, bool) or not isinstance(nce, (float, int)) or not math.isfinite(nce):
            raise ValueError(f"{source}.collisionEnergy requires one finite prediction NCE.")

    if backend == "alphapeptdeep":
        if instrument is None or instrument.upper() not in KOINA_INSTRUMENTS | {"THERMOTOF"}:
            raise ValueError(f"Unsupported {source}.instrument for {backend}.")
        if nce is None or abs(nce) > np.finfo(np.float32).max:
            raise ValueError(f"{source}.collisionEnergy must fit in FP32.")
        device = options.get("device", "auto")
        if device not in ("auto", "cpu", "cuda"):
            raise ValueError("prediction.ms2.device must be auto, cpu or cuda.")
        path = options.get("modelPath")
        if "modelPath" in options and (not isinstance(path, str) or not path.strip()):
            raise ValueError("prediction.ms2.modelPath must specify a local checkpoint.")
        return MS2Settings(
            directory, backend, model, instrument, nce, None, "", False, path, device
        )

    fragmentation = options.get("fragmentationType")
    if fragmentation is not None and (
        not isinstance(fragmentation, str) or not fragmentation.strip()
    ):
        raise ValueError("fragmentationType must be a nonempty string.")
    url, ssl = options.get("url", KOINA_URL), options.get("ssl", True)
    validate_koina_endpoint(url, ssl)
    return MS2Settings(
        directory,
        backend,
        model,
        instrument,
        nce,
        fragmentation,
        url,
        ssl,
    )


def validate_comparison(tolerance: float, peaks: int) -> None:
    """Check peak matching options before any prediction work."""
    if (
        isinstance(tolerance, bool)
        or not isinstance(tolerance, (float, int))
        or not math.isfinite(tolerance)
        or tolerance <= 0
    ):
        raise ValueError("tolerance must be a positive finite number in ppm.")
    if type(peaks) is not int or peaks <= 0:
        raise ValueError("numTopPeaks must be a positive integer.")


def validate_koina_endpoint(url: str, ssl: bool) -> None:
    """Require a bare host and optional port, without credentials or a URI path."""
    if not isinstance(url, str) or not re.fullmatch(
        r"(?:[a-zA-Z0-9_.-]+|\[[a-fA-F0-9:]+\])(?::[0-9]{1,5})?", url
    ):
        raise ValueError("Koina url must be a host with optional port and no credentials.")
    port = url.rsplit(":", 1)[-1]
    if ":" in url and port.isdigit() and not 1 <= int(port) <= 65535:
        raise ValueError("Koina url port must be between 1 and 65535.")
    if not isinstance(ssl, bool):
        raise ValueError("Koina ssl must be a boolean.")


def validate_ms2_config(config: Config | dict[str, Any]) -> None:
    """Validate active spectral similarity settings before dispatching generators."""
    active = [
        entry
        for entry in config.get("featureGenerator") or []
        if isinstance(entry, dict) and entry.get("name") == "SpectralSimilarity"
    ]
    if not active:
        return
    if len(active) > 1:
        raise ValueError("SpectralSimilarity can only be configured once.")
    resolve_ms2(config, active[0].get("params", {}))
