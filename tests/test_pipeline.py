import subprocess
import sys

import pandas as pd

from optimhc.rescore.mokapot import write_pin


def test_pipeline_cli_writes_basic_features_and_rescored_results(tmp_path, rescoring_candidates):
    write_pin(rescoring_candidates, tmp_path / "input.pin")
    (tmp_path / "config.yaml").write_text(
        """
experimentName: smoke
inputType: pin
inputFile: [input.pin]
mzmlDir: missing-directory
prediction:
  ms2: {backend: unused}
outputDir: results
featureGenerator:
  - name: Basic
rescore:
  trainFDR: 0.2
  testFDR: 0.2
visualization: false
saveModels: false
toFlashLFQ: false
"""
    )

    subprocess.run(
        [sys.executable, "-m", "optimhc", "pipeline", "--config", "config.yaml"],
        cwd=tmp_path,
        check=True,
    )

    output = tmp_path / "results" / "smoke"
    pin = pd.read_csv(output / "optimhc.pin", sep="\t")
    assert len(pin) == len(rescoring_candidates)
    assert pin["unique_aa_count"].eq(7).all()
    for level in ("psms", "peptides"):
        results = pd.read_csv(output / f"optimhc.mokapot.{level}.txt", sep="\t")
        assert not results.empty
        assert results["mokapot q-value"].between(0, 1).all()
