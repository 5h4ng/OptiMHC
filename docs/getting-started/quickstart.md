# Quick Start

Rescore an HLA-I pepXML file using Basic descriptors, Context scores and motif
scores. This example runs locally with the matrices included in OptiMHC.

## 1. Prepare a Configuration File

Save the following as `my_config.yaml`. Replace the input path, set
`decoyPrefix` to match your search database and list the HLA alleles
in your sample. The example uses `HLA-A*02:01`.

```yaml
experimentName: my_first_run
inputType: pepxml
inputFile:
  - path/to/your/search_results.pep.xml
decoyPrefix: DECOY_
outputDir: ./results

allele:
  - HLA-A*02:01

featureGenerator:
  - name: Basic
  - name: OverlappingPeptide
    params:
      minOverlapLength: 7
      minLength: 7
      maxLength: 20
  - name: PWM
    params:
      class: I

rescore:
  model: Percolator
```

## 2. Run the Pipeline

From the directory containing `my_config.yaml`, run

```bash
optimhc pipeline --config my_config.yaml
```

## 3. Inspect the Output

Open `results/my_first_run/optimhc.mokapot.peptides.txt` to see peptide-level
results. For a 1% peptide-level false discovery rate, keep rows with
`mokapot q-value` at or below `0.01`. To inspect individual peptide–spectrum
matches (PSMs), open `optimhc.mokapot.psms.txt`.

```
results/
└── my_first_run/
    ├── optimhc.mokapot.psms.txt         # Rescored PSMs with q-values
    ├── optimhc.mokapot.peptides.txt     # Peptide-level results
    ├── optimhc.pin                      # PIN file with all features
    ├── optimhc.FlashLFQ.txt             # FlashLFQ export (toFlashLFQ: true)
    ├── models/                          # Saved rescoring model(s)
    └── figures/
        ├── qvalues.png                  # Q-value curves
        ├── feature_importance.png       # Feature importance bar chart
        ├── feature_correlation.png      # Feature correlation heatmap
        └── target_decoy_histogram.png   # Target vs decoy distributions
```

If a binding-affinity generator such as NetMHCpan, NetMHCIIpan, or MHCflurry yields an exportable best-prediction summary, the default `keepIntermediate: true` setting also produces:

```text
results/
└── my_first_run/
    └── intermediate_results/
        └── BA.parquet                    # Best binding prediction per peptide and predictor
```

See [HLA binding and presentation predictions](../tutorial/features/binding-affinity.md#binding-affinity-intermediate-results) for the schema and generation method.

## What's Next?

- See [Examples](../tutorial/examples.md) for complete HLA-I, HLA-II and experiment-mode configurations
- Read [Pipeline Workflow](../tutorial/workflow.md) for a detailed explanation of each pipeline step
- Explore [Features](../tutorial/features/index.md) to understand what each feature computes
