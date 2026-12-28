# Original Features

OptiMHC starts with the scores from your database search. With pepXML input,
it also calculates features such as precursor mass error and the fraction of
matched ions. With PIN input, it uses the numeric features in the file.

To measure how much additional features improve identification, use
`source: [Original]` as the baseline in [experiment mode](../examples.md#experiment-mode).

## PepXML Features

### Search Engine Scores

OptiMHC reads the scores reported by your search engine. Common Comet scores include

- `xcorr` — cross-correlation score
- `deltacn` — delta correlation (difference to next-best match)
- `deltacnstar` — delta CN star
- `spscore` — preliminary score
- `sprank` — SP rank
- `expect` — expectation value (E-value)

Other search engines, such as X!Tandem and MSFragger, supply their own score columns.

### Mass Difference Features

Let \( m_\mathrm{exp} \) and \( m_\mathrm{calc} \) denote the experimental and calculated precursor neutral masses, respectively. The mass difference \( \Delta m \) is:

\[
\Delta m = m_\mathrm{exp} - m_\mathrm{calc}
\]

The experimental and calculated m/z values are derived from the charge state \( z \) using the proton mass \( m_\mathrm{H} = 1.00727646677 \) Da:

\[
(m/z)_\mathrm{exp} = \frac{m_\mathrm{exp}}{z} + m_\mathrm{H}, \quad
(m/z)_\mathrm{calc} = \frac{m_\mathrm{calc}}{z} + m_\mathrm{H}
\]

The absolute m/z difference \( \Delta_{mz} \) is:

\[
\Delta_{mz} = \left|(m/z)_\mathrm{exp} - (m/z)_\mathrm{calc}\right|
\]

### Matched Ion Ratio

When the search engine reports matched and total ions, the matched ion ratio \( R_\mathrm{ion} \) is computed:

\[
R_\mathrm{ion} = \frac{n_\mathrm{matched}}{n_\mathrm{total}}
\]

This feature is only included if both values are present and \( n_\mathrm{total} > 0 \) for all PSMs.

### Charge One-Hot Encoding

The precursor charge state is one-hot encoded into binary columns:

- `charge_1`, `charge_2`, `charge_3`, ...

For a PSM with charge 2, `charge_2 = 1` and all other charge columns are 0. This allows the rescoring model to learn charge-specific effects without treating charge as a continuous variable.

### Log Transformation of P-values and E-values

Many search engine scores span several orders of magnitude (e.g., E-values from \( 10^{-20} \) to \( 10^{2} \)). Following the approach used in mokapot, OptiMHC applies automatic log-transformation to compress these ranges into a scale more suitable for machine learning models.

**Scientific notation values:** If values contain scientific notation and span 4 or more orders of magnitude, the log transform for a value \( x = a \times 10^{b} \) is:

\[
\log_{10}(x) = \log_{10}(a) + b
\]

For zero values, the log is set to one less than the minimum observed log value.

**Numeric columns:** For non-negative, non-binary numeric columns where \( x_\mathrm{max} / x_\mathrm{min}^{+} \geq 10{,}000 \) (where \( x_\mathrm{min}^{+} \) is the smallest nonzero value):

\[
x' = \begin{cases}
\log_{10}(x) & \text{if } x > 0 \\
\min\!\big(\log_{10}(x_\mathrm{min}^{+})\big) - 1 & \text{if } x = 0
\end{cases}
\]

The `num_matched_peptides` column is always log-transformed as \( \log_{10}(x) \).

### Decoy Detection

OptiMHC labels a candidate as a decoy only if every matching protein
accession starts with `decoyPrefix` (default `DECOY_`).

### Candidate Rank

OptiMHC keeps every candidate reported for a spectrum and uses its search
rank as a feature. If the search engine omits the rank, OptiMHC uses `1`.

## PIN Features

OptiMHC keeps numeric feature columns, including the input charge columns.
It skips non-numeric extra columns with a warning. The `Label` column
identifies targets (`1`) and decoys (`-1`).

OptiMHC uses the `rank` column when available. Otherwise, it reads a trailing
`_<rank>` from `SpecId` or uses `1` if neither is available.

See [PIN Input](../pin-format.md) for the required fields, supported charge
formats and retention-time units.
