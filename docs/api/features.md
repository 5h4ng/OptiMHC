# Feature Generators

## Feature Architecture

All feature generators inherit from `BaseFeatureGenerator`. The pipeline
constructs each generator with `from_config(psms, config, params)` and
calls `apply(psms)` to add its features to the candidate PSMs.

| Member | Role |
| --- | --- |
| `feature_columns` | Names the numeric features the generator produces. |
| `id_column` | Identifies the key columns in the generated table. |
| `generate_features()` | Returns a DataFrame of features and their identifiers. |
| `apply(psms)` | Attaches the features to the matching candidates. |
| `feature_groups(name)` | Maps experiment group names to their feature columns. |

Each group name must be unique within an analysis. The pipeline checks that
the columns added by `apply(psms)` match those declared by `feature_groups(name)`.
See [Feature Generation](core.md#feature-generation) for the pipeline API.

## Base Class

::: optimhc.feature.base_feature_generator
    options:
      members: true

## Basic

::: optimhc.feature.basic
    options:
      members: true

## Spectral Similarity

::: optimhc.feature.spectral_similarity
    options:
      members: true

## DeepLC

::: optimhc.feature.deeplc
    options:
      members: true

## Overlapping Peptide

::: optimhc.feature.overlapping_peptide
    options:
      members: true

## PWM

::: optimhc.feature.pwm
    options:
      members: true
      show_source: false

## MHCflurry

::: optimhc.feature.mhcflurry
    options:
      members: true

## NetMHCpan

::: optimhc.feature.netmhcpan
    options:
      members: true

## NetMHCIIpan

::: optimhc.feature.netmhciipan
    options:
      members: true
