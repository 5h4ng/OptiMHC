# Changelog

## Unreleased

### Breaking

- OptiMHC now requires Python 3.11 or 3.12. If you use Python 3.10, create a
  new environment with a supported Python version and reinstall OptiMHC.
  Python 3.13 and later remain unsupported because the current MHCflurry
  integration fails with NumPy 2.

### Security

- Updated lxml for safer pepXML parsing and refreshed locked dependencies,
  including Pillow, Keras, filelock and virtualenv.

### Added

- Spectral similarity logs the model settings and unique MS2 request count.
  With `keepIntermediate: true` (the default), pipeline and experiment mode
  save one `intermediate_results/prediction_metadata.json` per analysis.
  Only conditions that the model accepts distinguish requests and appear
  in metadata and raw predictions. No MS2 fragment tables are exported automatically.
- Run local MS2 prediction with the `alphapeptdeep` extra. In
  `prediction.ms2`, set `backend: alphapeptdeep`, `model: generic`, `instrument`
  and `collisionEnergy`. The first run downloads and verifies the default
  weights for offline reuse. Supply `modelPath` to skip the download.
  The default `device: auto` uses CUDA if available and CPU otherwise.
  Set `device: cpu` or `device: cuda` to require a specific device. Changing
  weights can change the values of all eight spectral similarity features.
- Configure `AlphaPeptDeep_ms2_generic` under `prediction.ms2` with
  `backend: koina`, `model`, `instrument` and one `collisionEnergy`. Move
  these model settings and any `url` and `ssl` together, independently of
  `mzmlDir`. Keep legacy settings for custom models or nonempty
  `modificationMap` substitutions.
- Set `mzmlDir` alongside `inputFile` for spectral similarity in pipeline and
  experiment mode. The nested `SpectralSimilarity.params.mzmlDir` remains
  supported during 0.x. Use one location and keep existing model settings.
- Preview and prepare patch, minor and major releases with `scripts/bump_version.py`.
- Added a short guide to reporting bugs, improving the manual and submitting code.

### Changed

- Koina now defaults to `koina.wilhelmlab.org:443` over TLS when the URL
  is omitted from YAML. OptiMHC reports the endpoint before connecting,
  checks generic model inputs for every candidate and verifies server
  tensor declarations before sending peptide data. Active MS2 configurations
  with duplicate or misplaced model settings now fail before connection.
  Nest `ms2` under the top-level `prediction` key.
- Spectral similarity validates all requested MS/MS spectra before prediction.
  Missing, duplicate or malformed observations and conflicting precursor
  charges stop the analysis. If measured charge is absent, OptiMHC warns
  and uses each candidate's charge.
- Ties at the `numTopPeaks` cutoff now favor lower predicted m/z. This can
  change peak counts and similarity scores even for a single observation.
- Spectral similarity accepts predictions without fragment annotations.
  Missing, malformed and empty predictions now report distinct errors.
  Nonfinite values stop the analysis even on masked ions. Koina failures
  report the exception type without including server messages.
- Python MS2 raw prediction views and CSV exports now list fragments once per
  distinct request. Both `generate_features()` and `get_full_data()` retain
  candidate peptidoforms, including modification sites.
- The Python package and CLI now read the version from installed package metadata.

### Deprecated

- Nonempty MS2 `modificationMap` and Python `mod_dict` still apply literal
  replacements and now warn. Review their effect on model inputs before
  switching to reader-resolved modifications.

### Fixed

- PIN input now rejects fractional `Charge` values in all workflows. MS2
  observation checks reject fractional mzML charge states and MS levels.
  Earlier readers could truncate these values to integers. Correct the
  source files before rerunning an affected analysis.

- Experiment mode now honors `visualization: false` for both the shared
  correlation plot and each experiment's result plots.
- The temporary MS2 substitution of residue U with C preserves UniMod tags.
- Repeated observations of one precursor no longer multiply predicted peak
  counts. Recompute spectral similarity features for affected PSMs.
- Python batches now keep predictions at different collision energies,
  instruments and fragmentation settings separate when the model uses them. Mixing those spectra
  previously changed similarity scores.
- Wheel installations now include the HLA-I and HLA-II matrices used for motif scoring.

## 0.2.1 - 2026-08-29

### Fixed

- DeepLC calibration and retention-time prediction now run separately for each
  acquisition run, preventing pooled calibration across different chromatographic gradients.

## 0.2.0 - 2026-07-27

### Breaking

- Replaced the configurable `PsmContainer` constructor with
  `PsmContainer(psm_df, feature_columns=...)`.
- Removed `spectrumIdPattern`. Spectral similarity now resolves each run as
  `<mzmlDir>/<run>.mzML`.
- The legacy `modificationMap` key no longer controls PIN/pepXML parsing or DeepLC input.
  Readers now identify supported modifications using the bundled AlphaBase table before
  feature generation. Existing configurations are still accepted, but the key should be
  removed. DeepLC and spectral prediction now use reader-normalized modifications even when
  this key is absent.

### Changed

- PIN and pepXML readers now produce the same internal PSM DataFrame schema.
- PIN readers now ignore unknown non-numeric columns with a warning, recognize `rt` metadata,
  and convert retention times from minutes to seconds when the maximum value is below 500.
- PIN peptide parsing now accepts optional flanks and both Comet/MSFragger and Sage numeric
  terminal-modification syntax.
- pepXML readers preserve every candidate rank.
- Multi-file inputs retain file order and use `run` plus `scan` for spectrum identity.
- Feature generators declare their output groups while existing `source` YAML remains supported.

### Fixed

- In-process Mokapot rescoring and exported PIN files now use the same PIN DataFrame.
- Charge one-hot features no longer cause an additional scalar charge feature.
- FlashLFQ output remains available through `toFlashLFQ`.
