# Pipeline Workflow

OptiMHC rescores candidate peptide–spectrum matches (PSMs) from a database
search and reports confidence at the PSM and peptide levels. The
[Quick Start](../getting-started/quickstart.md) walks through a complete HLA-I example.

## Stage 1: Configuration

Choose your input files, feature generators and output directory in a YAML
file. Run the analysis with `optimhc pipeline --config my_config.yaml`.
Command-line options override the corresponding YAML settings. OptiMHC uses
[defaults](../getting-started/configuration.md) for settings you omit.

## Stage 2: Input Parsing

Use one input format per analysis. Each file should include both target and
decoy candidates from your database search.

- **pepXML** — Set `decoyPrefix` to match your database. OptiMHC keeps all
  candidate ranks and reads the search scores for each spectrum.
- **PIN** — The `Label` column identifies targets and decoys. Check the
  [PIN input requirements](pin-format.md) for charge and retention-time formats.

When you combine runs, the same scan number can occur in several files.
OptiMHC uses the run and scan number together to identify each spectrum.

## Stage 3: Feature Generation

OptiMHC starts with the [original search features](features/original.md).
Choose additional features in `featureGenerator` according to the data you
have. For example, `Basic` uses peptide sequences, `DeepLC` needs measured
retention times and `SpectralSimilarity` needs an mzML file for each run.

See the [feature overview](features/index.md) for the evidence each generator
adds to rescoring.

## Stage 4: Rescoring

[Mokapot](https://mokapot.readthedocs.io/) uses three-fold cross-validation
to score each candidate with a model trained on other spectra. Candidates
for the same spectrum compete with one another. When you combine runs,
Mokapot estimates confidence jointly across the runs.

The default model is `Percolator`. You can also choose `XGBoost` or
`RandomForest` under [`rescore.model`](../getting-started/configuration.md#rescoring).

Use the q-values in the results table that matches your question. For example,
to report peptides at a 1% false discovery rate, filter the peptide table
to `mokapot q-value` ≤ `0.01`. For individual spectrum matches, apply that
threshold to the PSM table.

## Stage 5: Output & Visualization

### Output Files

- **mokapot result files** — PSM-level and peptide-level results with scores and q-values.
- **PIN file** — the complete feature matrix in Percolator input format (useful for downstream tools).
- **Models** — serialized rescoring models (when `saveModels: true`).
- **FlashLFQ file** — accepted peptides in quantification-ready format (when
  `toFlashLFQ: true`). Retention time is written in minutes; missing calculated masses are
  derived from the normalized peptidoform.
- **[MS2 prediction record](features/spectral-similarity.md#prediction-record)** — one shared `prediction_metadata.json` when `SpectralSimilarity` and `keepIntermediate` are enabled.
- **BA Parquet intermediate results** — best binding prediction per peptide and predictor, documented under [Binding-Affinity Intermediate Results](features/binding-affinity.md#binding-affinity-intermediate-results).

### Visualizations

When `visualization: true`, the pipeline produces:

| Plot                           | Description                                                                                              |
| ------------------------------ | -------------------------------------------------------------------------------------------------------- |
| **qvalues.png**                | Number of PSMs and peptides accepted at each q-value threshold.                                          |
| **feature_importance.png**     | Bar chart showing the weight or importance of each feature in the trained model.                         |
| **feature_correlation.png**    | Heatmap of pairwise Pearson correlations among all rescoring features.                                   |
| **target_decoy_histogram.png** | KDE histograms comparing the distribution of each feature for targets vs. decoys (top-ranked hits only). |

## Experiment Mode

Use `optimhc experiment --config experiment_example.yaml` to compare feature
sets or models on the same candidate PSMs. OptiMHC calculates the features
once and writes each experiment's results to a separate directory.
Set `visualization: false` to skip the shared correlation plot and each
experiment's q-value and feature importance plots.

Use `source` to select whole feature groups or `features` to select individual
columns. Choose one per experiment. The [experiment example](examples.md#experiment-mode)
compares the original search features with a larger feature set.
