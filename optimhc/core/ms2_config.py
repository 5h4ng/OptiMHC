"""Resolve the measured MS/MS input without modifying the user's configuration."""

from __future__ import annotations

import os
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from optimhc.core.config import Config


def resolve_mzml_dir(config: Config | dict[str, Any], params: dict[str, Any]) -> str:
    """Return the single configured mzML directory relative to the working directory."""
    prediction = config.get("prediction", {})
    if not isinstance(prediction, dict) or "ms2" in prediction:
        raise ValueError("Unsupported prediction.ms2 settings for SpectralSimilarity.")
    if not isinstance(params, dict):
        raise ValueError("SpectralSimilarity.params must be a mapping.")
    if ("mzmlDir" in config) == ("mzmlDir" in params):
        raise ValueError(
            "Specify exactly one of top-level mzmlDir and SpectralSimilarity.params.mzmlDir."
        )
    directory = config.get("mzmlDir", params.get("mzmlDir"))
    if not isinstance(directory, str) or not directory.strip() or not os.path.isdir(directory):
        raise ValueError(f"mzmlDir must name an existing directory, got {directory!r}.")
    return directory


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
    resolve_mzml_dir(config, active[0].get("params", {}))
