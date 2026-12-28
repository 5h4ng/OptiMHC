import pandas as pd
import pytest

from optimhc.psm_container import PsmContainer


@pytest.fixture
def rescoring_candidates():
    records = []
    for spectrum_index in range(600):
        winning_candidate_is_decoy = spectrum_index % 10 == 0
        for rank in (1, 2):
            is_decoy = winning_candidate_is_decoy if rank == 1 else not winning_candidate_is_decoy
            records.append(
                {
                    "psm_id": len(records),
                    "run": "run_a" if spectrum_index < 300 else "run_b",
                    "scan": spectrum_index % 300 + 1,
                    "rank": rank,
                    "sequence": "PEPTIDEAK" if rank == 1 else "PEPTIDECK",
                    "mods": "",
                    "mod_sites": "",
                    "charge": 2,
                    "proteins": "DECOY_P1" if is_decoy else "P1",
                    "is_decoy": is_decoy,
                    "score": float(20 - rank + spectrum_index / 1000),
                }
            )
    return PsmContainer(pd.DataFrame.from_records(records), feature_columns=("score", "rank"))
