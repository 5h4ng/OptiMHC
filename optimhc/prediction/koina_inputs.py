"""Check candidate inputs against the Koina MS2 model before connecting."""

from __future__ import annotations

import re
from functools import cache

import numpy as np
import pandas as pd

from optimhc.core.ms2_config import KOINA_GENERIC, KOINA_INSTRUMENTS
from optimhc.peptidoform import modification_ids
from optimhc.prediction.ms2 import MS2_RESIDUES, validate_charge

_TAG = re.compile(r"\[UNIMOD:([0-9]+)\]")


@cache
def _generic_sites() -> set[tuple[int, str]]:
    """Map the bundled site names to the generic model's UniMod vocabulary."""
    # Differences from Koina's AlphaPeptDeep_ms2_generic modification table
    # (wilhelm-lab/koina d1761699, modification CSV blob 4907c512).
    excluded = {
        737: "Y",
        **dict.fromkeys(range(1321, 1325), "ST"),
        1830: "CW",
        **dict.fromkeys(range(1885, 1890), "STY"),
        1899: "STY",
    }
    sites = set()
    for name, accession in modification_ids().items():
        site = name.rsplit("@", 1)[-1]
        if 1 <= accession <= 2027 and site not in excluded.get(accession, ""):
            sites.add((accession, site))
    return sites


def _check_peptide(peptide: str) -> None:
    """Validate each rendered token without moving terminal tags onto residues."""
    sequence = _TAG.sub("", peptide).strip("-")
    length = len(sequence)
    site = 0
    tagged = False
    pos = 0
    while pos < len(peptide):
        if peptide.startswith("-[", pos) and site == length:
            site, tagged, pos = -1, False, pos + 1
        if peptide[pos] == "[":
            tag = _TAG.match(peptide, pos)
            if not tag or tagged:
                raise ValueError(f"Invalid or duplicate modification at site {site}.")
            accession = int(tag[1])
            residue = sequence[site - 1] if site > 0 else ""
            locations = {residue}
            for end, terminal, position in (("N", 0, 1), ("C", -1, length)):
                if site == terminal or site == position:
                    prefix = f"{residue}^" if residue else ""
                    locations.update(f"{prefix}{scope}_{end}-term" for scope in ("Any", "Protein"))
            if not any((accession, loc) in _generic_sites() for loc in locations):
                raise ValueError(f"Unsupported UNIMOD:{accession} at site {site}.")
            pos, tagged = tag.end(), True
            if site == 0:
                if not peptide.startswith("-", pos):
                    raise ValueError("Expected a separator after modification at site 0.")
                pos += 1
            continue
        if peptide[pos] not in MS2_RESIDUES or site == -1:
            raise ValueError(f"Unsupported residue at site {site + 1}.")
        site, tagged, pos = site + 1, False, pos + 1
    if length < 2:
        raise ValueError("Peptide length must be at least two residues.")


def validate_candidates(rows: pd.DataFrame, model: str) -> None:
    """Check all rows while errors can still identify the original candidate."""
    generic = model == KOINA_GENERIC
    for row in rows.itertuples(index=False):
        try:
            validate_charge(row.charge)
            if generic or "nce" in rows:
                nce = getattr(row, "nce", None)
                if (
                    isinstance(nce, bool)
                    or not isinstance(nce, (int, float))
                    or not (abs(nce) <= np.finfo(np.float32).max)
                ):
                    raise ValueError("Expected a finite FP32 prediction NCE.")
            if generic:
                instrument = getattr(row, "instrument", None)
                if not isinstance(instrument, str) or instrument.upper() not in KOINA_INSTRUMENTS:
                    raise ValueError("Unsupported or missing instrument.")
                _check_peptide(row.model_peptide)
        except ValueError as error:
            raise ValueError(f"Koina candidate {row.psm_id}: {error}") from error
