# Configuration Reference

OptiMHC combines three configuration sources in this order:

1. Command-line options
2. Values in the YAML file
3. Built-in defaults

You only need to write values that you want to change. Nested mappings such as
`rescore` are merged with their defaults. Lists such as `inputFile`, `allele`,
and `featureGenerator` replace the default list.

Run a YAML configuration with:

```bash
optimhc pipeline --config config.yaml
```

## Pipeline settings

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `experimentName` | String | `optimhc_experiment` | Output subdirectory name. |
| `inputType` | String | `pepxml` | Input format: `pepxml` or `pin`. |
| `inputFile` | String or list | Required | One or more PSM input files. |
| `mzmlDir` | String | Required for `SpectralSimilarity` | Directory containing one mzML file per acquisition run. |
| `prediction.ms2` | Mapping | Legacy Koina settings | Select the MS2 backend and model for `SpectralSimilarity`. |
| `decoyPrefix` | String | `DECOY_` | Protein prefix used to identify decoys in pepXML. |
| `outputDir` | String | `./results` | Base output directory. |
| `visualization` | Boolean | `true` | Generate result plots. |
| `saveModels` | Boolean | `true` | Save trained rescoring models. |
| `numProcesses` | Integer | `4` | Worker processes used by supported steps. |
| `showProgress` | Boolean | `true` | Display progress information. |
| `logLevel` | String | `INFO` | Logging level. |
| `keepIntermediate` | Boolean | `true` | Save available [binding predictions](../tutorial/features/binding-affinity.md#binding-affinity-intermediate-results) to `BA.parquet`. |
| `toFlashLFQ` | Boolean | `true` | Write peptides passing `rescore.testFDR` in FlashLFQ format. |
| `retentionTimeColumn` | String | Auto-detected | PIN column containing retention time. |
| `allele` | List | `[]` | HLA alleles used for binding predictions and motif scores. |
| `featureGenerator` | List | Not set | Feature generators and their parameters. |
| `rescore` | Mapping | See below | Mokapot model and FDR settings. |

The full templates set `numProcesses: 36` as a practical starting point for a
large workstation. The built-in default remains `4`. Reduce this value when
memory or CPU resources are limited.

## Input and output

`inputFile` accepts one path or a list of paths. All files in one run must use
the format selected by `inputType`:

```yaml
inputType: pepxml
inputFile:
  - /data/run_01.pep.xml
  - /data/run_02.pep.xml
```

`outputDir` is the base directory. `experimentName` creates one directory
inside it:

```yaml
experimentName: hla_i_full_model
outputDir: ./results
```

This example writes results to `./results/hla_i_full_model/`.

For `SpectralSimilarity`, add `mzmlDir` alongside `inputFile`. Each acquisition
run needs a file at `<mzmlDir>/<run>.mzML`. Relative paths start in the working
directory where you run OptiMHC. Use distinct run names across acquisitions.

During 0.x, you can keep `mzmlDir` under `SpectralSimilarity.params` or move
it to the top level without changing any Koina settings. Define it in only
one place, even when both paths would be identical. Without
`SpectralSimilarity`, OptiMHC ignores `mzmlDir` and `prediction.ms2`. DeepLC and FlashLFQ still
require retention times in the search inputs.

## Alleles

Define the sample's HLA alleles once at the top level. The configured
predictors and the `PWM` motif generator reuse this list.

```yaml
allele:
  - HLA-A*02:01
  - HLA-B*07:02
  - HLA-C*07:02
```

Use standard HLA names. `PWM` also requires a matching bundled matrix. External
predictors validate alleles against their own supported lists.

## Feature generators

Each generator is configured with a `name` and optional `params`:

```yaml
mzmlDir: /path/to/mzml
prediction:
  ms2:
    backend: koina
    model: AlphaPeptDeep_ms2_generic
    collisionEnergy: 28
    instrument: QE
featureGenerator:
  - name: Basic
  - name: DeepLC
    params:
      calibrationCriteria: expect
      lowerIsBetter: true
      calibrationSize: 0.1
  - name: SpectralSimilarity
    params:
      tolerance: 20
      numTopPeaks: 36
```

Select `SpectralSimilarity` once. The notation `prediction.ms2` means an
`ms2` mapping nested under the top-level `prediction` key, as shown above.
OptiMHC rejects a literal `prediction.ms2` key, a prediction block inside
the generator entry and duplicate active MS2 keys. Specify the backend,
model, instrument and one numeric prediction NCE (`collisionEnergy`).
To keep peptide data on your machine, follow the [local AlphaPeptDeep example](../tutorial/features/spectral-similarity.md#local-ms2-prediction).
With `backend: koina`, the server receives the modified peptide sequences, charges, instrument and NCE
at `koina.wilhelmlab.org:443` over TLS by default. Set `url` and `ssl` in
the same block to use a self-hosted endpoint. See the
[migration guide](../tutorial/features/spectral-similarity.md#migrating-existing-analyses)
before moving legacy model settings.

`NetMHCpan` and `NetMHCIIpan` use executables on `PATH`. If necessary, set
`params.executablePath` to the installed executable.

See the [feature reference](../tutorial/features/index.md) for generator-specific
requirements and parameters.

## Rescoring

```yaml
rescore:
  model: Percolator
```

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `testFDR` | Float | `0.01` | FDR threshold used to evaluate and report results. |
| `trainFDR` | Float | `0.01` | FDR threshold used during model training. |
| `model` | String | `Percolator` | `Percolator`, `XGBoost`, or `RandomForest`. |
| `numJobs` | Integer | `1` | Parallel jobs used by supported models. |
| `seed` | Integer | `1` | Random seed passed to the model and Mokapot. |

The example only states the model because all other values use their defaults.

See [Configuration Examples](../tutorial/examples.md) for complete HLA-I,
HLA-II, and experiment-mode files.
