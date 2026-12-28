# Features Overview

OptiMHC starts with the [original search features](original.md) in each candidate peptide–spectrum match (PSM). The optional [Basic](basic.md) generator adds five descriptors of peptide length and composition. Additional generators contribute three classes of evidence.

## Evidence and feature generators

Use the exact generator names in the YAML `featureGenerator` list. The evidence classes below explain what each generator measures.

| Evidence | Generator | Rescoring features |
| --- | --- | --- |
| LC–MS/MS | [`SpectralSimilarity`](spectral-similarity.md) | Eight measures comparing experimental and predicted MS/MS spectra |
| LC–MS/MS | [`DeepLC`](rt-deviation.md) | Five retention-time features, including signed and absolute deviations |
| Presentation | [`NetMHCpan`, `NetMHCIIpan`](binding-affinity.md) | Binding score, affinity and percentile rank for the selected HLA allele |
| Presentation | [`MHCflurry`](binding-affinity.md) | Affinity, processing score, presentation score and presentation percentile |
| Presentation | [`PWM`](pwm.md) | Allele-specific motif scores for the full peptide and anchors (HLA-I) or the binding core and flanks (HLA-II) |
| Context | [`OverlappingPeptide`](overlapping.md) | Four contig descriptors plus two optional aggregates per selected score column |

In [experiment mode](../examples.md#experiment-mode), `Original` selects the input features. Each generator supplies a feature group with its own name. Setting `overlappingScore` also makes the `ContigFeatures` group available.

## Feature Architecture

Feature generators inherit from `BaseFeatureGenerator` and share these methods and properties.

- **`feature_columns`** — the list of output column names.
- **`feature_groups(name)`** — the experiment category and columns exposed by the generator.
- **`id_column`** — the identifiers in the generator's output.
- **`generate_features()`** — computes and returns a DataFrame of features.
- **`apply(psms)`** — attaches the declared features using the appropriate PSM or sequence keys.

The pipeline calls `apply(psms)` and checks that the added columns match the declared groups. A group name must be unique within an analysis.

## Peptide representation

PIN and pepXML readers provide the unmodified peptide sequence to feature
generators. Modifications and their positions are stored separately for features
that need them.

??? note "Selenocysteine (U) handling"
    `PWM`, `OverlappingPeptide`, `SpectralSimilarity`, `MHCflurry`, `NetMHCpan` and `NetMHCIIpan` substitute cysteine (`C`) for selenocysteine (`U`) during their own preprocessing. The canonical PSM sequence stays unchanged.

## Missing Value Handling

Several generators fill missing values with the median of the available values in that column, for example when a peptide length lacks a motif matrix. Each generator handles its own missing values. `PsmContainer.add_features` rejects non-finite values, including a missing median when no values are available.
