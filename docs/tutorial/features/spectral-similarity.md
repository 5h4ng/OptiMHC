# Spectral Similarity

`SpectralSimilarity` compares each observed MS/MS spectrum with the spectrum
predicted for its candidate peptide. Choose [Koina](https://koina.proteomicsdb.org/)
or local AlphaPeptDeep to generate the same eight LC–MS/MS features. Different
models or weights can change their values.

## Configuration

Put one mzML file per acquisition run in `mzmlDir`. The file name must match
the run name. For example, a run named `sample_01` needs `sample_01.mzML`.

Set `mzmlDir` alongside `inputFile` in pipeline or experiment mode.
Set `collisionEnergy` to the prediction NCE for your model and instrument.
OptiMHC does not use acquisition energy in eV from mzML as prediction NCE.

```yaml
mzmlDir: ../data
prediction:
  ms2:
    backend: koina
    model: AlphaPeptDeep_ms2_generic
    instrument: QE
    collisionEnergy: 28
featureGenerator:
  - name: SpectralSimilarity
    params:
      tolerance: 20      # Peak matching tolerance in ppm
      numTopPeaks: 36    # Number of top peaks to compare
```

!!! warning "Remote prediction"
    OptiMHC sends peptide sequences, modifications, precursor charges and
    prediction settings to the configured server. If these inputs must stay
    local, use [local prediction](#local-ms2-prediction) or a [self-hosted Koina server](https://github.com/wilhelm-lab/koina).

Koina defaults to `koina.wilhelmlab.org:443` with TLS. For a self-hosted
server running without TLS, set `url: 127.0.0.1:8500` and `ssl: false`
under `prediction.ms2`. Supply only the host and port. OptiMHC logs the
endpoint and TLS setting before connecting. Measured spectra stay on
your machine.

The generic Koina model requires one numeric prediction NCE and an instrument
(`QE`, `Lumos`, `timsTOF` or `SciexTOF`, case-insensitive). Before connecting,
OptiMHC checks every candidate for a positive integer charge, at least two
supported residues and compatible UniMod tags at their specified sites.
It checks the server's tensor declarations before sending any candidate.
A failed selection or prediction stops the analysis.

## Local MS2 prediction

[Install the optional extra](../../getting-started/installation.md#optional-local-ms2-prediction)
and select the generic model. Peptide data and measured spectra stay on your
machine. Omit the Koina-only `url` and `ssl` settings.

```yaml
mzmlDir: ../data
prediction:
  ms2:
    backend: alphapeptdeep
    model: generic
    device: auto
    instrument: QE
    collisionEnergy: 28
featureGenerator:
  - name: SpectralSimilarity
```

Without `modelPath`, the first run needs HTTPS access to GitHub to download
the [AlphaPeptDeep v3 pretrained bundle](https://github.com/MannLabs/alphapeptdeep/releases/download/pre-trained-models/pretrained_models_v3.zip).
OptiMHC verifies the bundle and checkpoint checksums and loads only
`generic/ms2.pth`. It saves the validated checkpoint as
`~/.cache/optimhc/alphapeptdeep/v3/ms2.pth`. Later runs verify and reuse
that file offline. If the cached file fails validation, move it aside and
rerun with network access to prepare a fresh copy.

For offline use from the first run, add `modelPath: ./generic/ms2.pth` under
`prediction.ms2` and supply a trusted generic MS2 checkpoint at that path.
Relative paths start in your working directory. An explicit path bypasses
the cache and download. Missing, corrupt or incompatible weights stop the
analysis. OptiMHC never replaces supplied weights or switches to Koina.

The default `device: auto` uses CUDA when PyTorch reports it available and
CPU otherwise. Set `device: cpu` to require CPU or `device: cuda` to require
CUDA. A requested device that cannot be selected stops the analysis.
The log reports the device used, weight source and checkpoint SHA-256.

The local model accepts `QE`, `Lumos`, `timsTOF`, `SciexTOF` and `ThermoTOF`
(case-insensitive). Supply peptides of 2–198 residues and a positive integer
charge. OptiMHC checks modification names and sites before loading the weights.
It passes sequences, modifications and positions separately to AlphaPeptDeep.

## Prediction record

OptiMHC logs the MS2 prediction settings once per analysis. With the default
`keepIntermediate: true`, it also saves the record in
`<outputDir>/<experimentName>/intermediate_results/prediction_metadata.json`.
All [experiments](../workflow.md#experiment-mode) share this file and the
same generated features. To compare two prediction backends, run separate
analyses with different output directories.

The `ms2` entry lists the backend, model, software versions, instrument,
prediction NCE and number of unique requests. For example, two scans of
the same peptidoform at the same charge and prediction settings count as
one request (`unique_requests: 1`) and two candidate comparisons. Koina
records include the endpoint, TLS setting and `unknown` for the remote
version. Only conditions declared by the Koina model distinguish requests
and appear in the record and raw predictions. For example, two candidates
that differ only in prediction NCE share one request when a custom model
accepts only peptidoform and charge. Local records include the device used and the checkpoint source
and SHA-256. The record excludes peptide sequences and credentials.

OptiMHC never exports MS2 fragments automatically. The
[binding prediction table](binding-affinity.md#binding-affinity-intermediate-results)
is written separately when binding predictions are available. Set
`keepIntermediate: false` to skip both files while retaining the log,
features and rescoring results. Existing intermediate files are left in place.

## Migrating existing analyses

During 0.x, you can migrate the directory and model in either order.

1. Move only `SpectralSimilarity.params.mzmlDir` to the top level. Keep
   your existing model settings. Python callers can still pass
   `mz_file_paths` directly.
2. For the generic model, move `model`, `instrument`, `collisionEnergy`
   and any `url` and `ssl` settings together into `prediction.ms2`.
   Add `backend: koina` as above. Keep `tolerance` and `numTopPeaks` under
   `SpectralSimilarity.params`. Their defaults are 20 ppm and 36 peaks.

Remove each old key when moving it. OptiMHC rejects mixed model settings
and duplicate directories even when the values agree. For a custom Koina
model, keep the model settings under `SpectralSimilarity.params` and omit
`prediction.ms2`. Depending on the model, Koina may also receive
`fragmentationType`. A nonempty `modificationMap` requires this legacy
configuration. Review its substitutions before switching. An empty or
null map has no effect.

Recompute spectral similarity features if a precursor occurred more than
once. Earlier versions could count the same predicted peaks multiple times.
For example, two scans of the same precursor with two matching fragments
each could report four matches per scan.

The Python generator accepts per-candidate prediction settings. Earlier
versions could combine fragments from different prediction energies and
give both candidates the same similarity score. Predictions now share
fragments only when the effective peptidoform, charge, prediction NCE,
instrument and fragmentation settings used by the model agree within one deployment.
Each candidate still uses its own observed spectrum.

If several predicted peaks tie at the `numTopPeaks` cutoff, lower m/z now
wins. This can change counts and similarity scores even for a precursor
observed only once.

The Python accessors `raw_predictions`, `get_raw_predictions()` and
`save_raw_predictions()` now return or write fragments once per distinct
request. This can reduce the row count. For one row per candidate, use
`get_full_data()` after `generate_features()`. These views reuse the same
prediction. Missing fragment annotations are allowed and appear as missing
values in raw output.

Review any nonempty `modificationMap` (Python `mod_dict`). These deprecated
literal replacements still run before prediction. For example, mapping
`[UNIMOD:35]` to an empty string removes oxidation from a prediction input.
Confirm that the input file encodes the intended peptidoform before removing
the map. The readers resolve modifications and their sites automatically.

For MS2 prediction only, OptiMHC warns and changes residue U to C.
For example, `PEPUM[UNIMOD:35]K` becomes `PEPCM[UNIMOD:35]K`.
The original sequence and modifications remain available to other feature
generators and in the exported PIN.

## Output Columns

| Column | Description |
|---|---|
| `spectral_angle_similarity` | Normalized spectral angle between experimental and predicted spectra |
| `cosine_similarity` | Cosine similarity between intensity vectors |
| `pearson_correlation` | Pearson correlation coefficient |
| `spearman_correlation` | Spearman rank correlation coefficient |
| `mean_squared_error` | Mean squared error on L2-normalized intensity vectors |
| `unweighted_entropy_similarity` | Entropy-based similarity measure |
| `predicted_seen_nonzero` | Count of predicted peaks that were observed in the experimental spectrum |
| `predicted_not_seen` | Count of predicted peaks that were not observed |

## Computation

### Step 1: Spectrum Extraction

OptiMHC checks that all required mzML files exist, then reads each run once.
Candidates assigned to the same scan in one run share the measured spectrum.
The same scan number in another run identifies a separate spectrum.

Before connecting to Koina or loading local weights, OptiMHC requires one MS2 record per requested
scan, one precursor with one selected ion, and nonempty, finite m/z and
intensity arrays of equal length. If the measured charge is absent, OptiMHC
warns and uses each candidate's charge. A fractional MS level, a malformed
charge or a disagreement with any candidate stops the analysis. A valid spectrum with no matching
peaks yields zero matched peaks.

### Step 2: Theoretical Spectrum Prediction

For local prediction, AlphaPeptDeep predicts linear intensities normalized
to the highest intensity per precursor. AlphaBase calculates the matching
fragment m/z values for b and y ions, including modification losses and
fragment charges 1 and 2. A zero m/z masks an unavailable ion.

For remote prediction, Koina returns fragment m/z values and intensities. For details on Koina, see
[Lautenbacher *et al.* (2025)](https://doi.org/10.1038/s41467-025-64870-5).

Koina returns one unlabelled tensor row per request. OptiMHC checks the
number and shape of the rows and matches them in submission order within
each batch. A server that silently reorders rows within a response cannot
be detected.

OptiMHC treats Koina intensities as linear relative intensities and preserves
the model's normalization. Both backends reject nonfinite m/z or intensity
values before removing padding and masked ions. OptiMHC then retains
only intensities strictly greater than 0.0001, without rescaling. Distinct
ions with the same m/z remain separate. A missing or empty prediction stops
the analysis. A valid prediction with no matching observed peaks gives zero
matches.

### Step 3: Peak Alignment

For each predicted peak at m/z value \( m \), a tolerance window is computed in parts-per-million (ppm):

\[
m_\mathrm{low} = m \cdot \left(1 - \frac{\tau}{10^6}\right), \quad
m_\mathrm{high} = m \cdot \left(1 + \frac{\tau}{10^6}\right)
\]

where \( \tau \) is the ppm tolerance (default 20). Within this window, the experimental peak with the **highest intensity** is selected as the match. If no experimental peak falls within the window, the aligned experimental intensity is set to 0.

This produces an aligned experimental intensity vector \( \mathbf{e} \) of the same length as the predicted intensity vector \( \mathbf{p} \).

### Step 4: Top-N Peak Selection

Only the top \( N \) peaks by predicted intensity are retained for similarity computation (default \( N = 36 \)). Ties are resolved by ascending predicted m/z, independently of the observed spectrum.

### Step 5: Similarity Metrics

All metrics are computed on the aligned, top-N intensity vectors \( \mathbf{e} \) (experimental) and \( \mathbf{p} \) (predicted).

#### Spectral Angle Similarity

The spectral angle similarity \( S_\mathrm{SA} \) is derived from the cosine of the angle \( \theta \) between the two vectors:

\[
\cos\theta = \frac{\mathbf{e} \cdot \mathbf{p}}{\|\mathbf{e}\| \, \|\mathbf{p}\|}
\]

\[
S_\mathrm{SA} = 1 - \frac{2 \arccos(\cos\theta)}{\pi}
\]

\( S_\mathrm{SA} \) ranges from 0 (orthogonal spectra) to 1 (identical spectra). The \( 2/\pi \) normalization maps the angle from \([0, \pi/2]\) to \([0, 1]\).

#### Cosine Similarity

The cosine similarity \( S_{\mathrm{cos}} \) is:

\[
S_{\mathrm{cos}} = \frac{\mathbf{e} \cdot \mathbf{p}}{\|\mathbf{e}\| \, \|\mathbf{p}\|}
\]

#### Pearson Correlation

The Pearson correlation coefficient \( r \) is:

\[
r = \frac{\sum_{i} (e_i - \bar{e})(p_i - \bar{p})}{\sqrt{\sum_{i} (e_i - \bar{e})^2} \sqrt{\sum_{i} (p_i - \bar{p})^2}}
\]

where \( \bar{e} \) and \( \bar{p} \) are the means of the experimental and predicted vectors.

#### Spearman Correlation

The Spearman correlation \( \rho \) is the Pearson correlation computed on the **ranks** of the values (using average ranking for ties) rather than the values themselves.

#### Mean Squared Error

The MSE is computed on L2-normalized vectors. Let \( \hat{e}_i = e_i / \|\mathbf{e}\| \) and \( \hat{p}_i = p_i / \|\mathbf{p}\| \). Then:

\[
\mathrm{MSE} = \frac{1}{n} \sum_{i=1}^{n} (\hat{e}_i - \hat{p}_i)^2
\]

#### Unweighted Entropy Similarity

The unweighted entropy similarity is based on the concept of spectral entropy introduced by Li *et al.* ([Nature Methods, 2021](https://doi.org/10.1038/s41592-021-01331-z)).

First, normalize intensities to probability distributions \( \mathbf{q}^{(e)} \) and \( \mathbf{q}^{(p)} \):

\[
q_i^{(e)} = \frac{e_i}{\sum_j e_j}, \quad q_i^{(p)} = \frac{p_i}{\sum_j p_j}
\]

Compute the Shannon entropy of each distribution and their mixture \( \mathbf{m} \):

\[
S_e = -\sum_i q_i^{(e)} \ln q_i^{(e)}, \quad
S_p = -\sum_i q_i^{(p)} \ln q_i^{(p)}
\]

\[
m_i = \frac{1}{2}\left(q_i^{(e)} + q_i^{(p)}\right), \quad
S_m = -\sum_i m_i \ln m_i
\]

The entropy similarity \( S_\mathrm{ent} \) is:

\[
S_\mathrm{ent} = 1 - \frac{2 S_m - S_e - S_p}{\ln 4}
\]

The numerator is related to the Jensen-Shannon divergence. Dividing by \( \ln 4 \) normalizes the result to \([0, 1]\).

#### Peak Matching Counts

- **`predicted_seen_nonzero`** — the number of predicted peaks (with intensity > 0) that have a matched experimental peak with intensity > 0.
- **`predicted_not_seen`** — the number of predicted peaks (with intensity > 0) that have no matching experimental peak (aligned intensity = 0).
