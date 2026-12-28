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

## Missing Scores

Some generators fill a missing score with the median of the available scores
in that column. For example, this can happen when a motif matrix is unavailable
for a particular peptide length. If the entire column is missing, OptiMHC
cannot calculate a median and stops before rescoring.
