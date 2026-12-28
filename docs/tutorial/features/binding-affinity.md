# HLA Binding and Presentation Predictions

NetMHCpan and NetMHCIIpan report predicted binding affinity (BA) and its percentile rank. MHCflurry also reports antigen processing and presentation scores. Together with [motif scores](pwm.md), these predictions provide presentation evidence for candidate peptides.

## Allele Names

Specify HLA alleles once in the top-level `allele` field. The configured predictors and the `PWM` generator reuse this list.

```yaml
allele:
  - HLA-A*02:01
  - HLA-B*07:02
  - HLA-C*07:02
```

Use standard HLA names for NetMHCpan, NetMHCIIpan, and MHCflurry. Examples:

| HLA class      | Example allele names                                       |
| -------------- | ---------------------------------------------------------- |
| HLA-I          | `HLA-A*02:01`, `HLA-A*02:02`, `HLA-B*07:02`, `HLA-C*07:02` |
| HLA-II DR      | `DRB1*15:01`                                                |
| HLA-II DP/DQ   | `HLA-DPA1*02:01-DPB1*01:01`, `HLA-DQA1*05:01-DQB1*02:01`  |

NetMHCpan, NetMHCIIpan and MHCflurry validate alleles through their own model packages or executables. [Motif scoring](pwm.md#allele-support-and-format) requires a matching matrix in `optimhc/PWMs/`.

## Binding-Affinity Intermediate Results

When `keepIntermediate` is `true` (the default), OptiMHC writes the available binding-affinity predictions to:

```text
<outputDir>/<experimentName>/intermediate_results/BA.parquet
```

The table is created from the configured binding-affinity predictors. It contains one row per preprocessed peptide and the best prediction from each predictor. NetMHCpan and NetMHCIIpan select the allele with the lowest percentile rank; MHCflurry uses its best-allele result. The Parquet index is `peptide`.

The available columns depend on which predictors were configured:

| Predictor   | Columns in `BA.parquet`                                             |
| ----------- | ------------------------------------------------------------------- |
| NetMHCpan   | `netmhcpan_allele`, `netmhcpan_affinity`, `netmhcpan_ba_rank`       |
| NetMHCIIpan | `netmhciipan_allele`, `netmhciipan_affinity`, `netmhciipan_ba_rank` |
| MHCflurry   | `mhcflurry_allele`, `mhcflurry_affinity`, `mhcflurry_el_rank`       |

The existing column name `mhcflurry_el_rank` stores MHCflurry's `presentation_percentile`. Interpret this value as a presentation percentile. The two `*_ba_rank` columns report binding-affinity ranks. An eluted-ligand (EL) rank from NetMHCpan would measure a different quantity.

## NetMHCpan (MHC Class I)

**Config name:** `NetMHCpan` | **Source name:** `NetMHCpan`

[NetMHCpan 4.1](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) predicts peptide binding to MHC Class I molecules. OptiMHC uses NetMHCpan in binding affinity (BA) mode.

### Rescoring Feature Columns

| Column                      | Description                                             |
| --------------------------- | ------------------------------------------------------- |
| `netmhcpan_score`           | Binding score for the selected allele                   |
| `netmhcpan_affinity`        | Predicted binding affinity (nM) for the selected allele |
| `netmhcpan_percentile_rank` | Percentile rank for the selected allele                 |

### Computation

1. **Filter** peptide sequences to length 8–30 (the supported range for NetMHCpan).
2. **Predict** binding affinity for all peptide-allele combinations using `NetMHCpan 4.1 BA`.
3. **Allele selection**: for each peptide, select the allele \( a^\* \) with the minimum percentile rank \( r \):

\[
a^\* = \arg\min\_{a} \; r(\text{peptide}, a)
\]

Missing values (peptides outside the length range) are filled with the column median.

### Configuration

```yaml
featureGenerator:
  - name: NetMHCpan
```

If `netMHCpan` is not on your `PATH`, provide the executable explicitly:

```yaml
featureGenerator:
  - name: NetMHCpan
    params:
      executablePath: /path/to/netMHCpan
```

!!! warning "External installation required"
    NetMHCpan is a standalone executable that must be downloaded from [DTU Health Tech](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) and added to your `PATH`. See [Installation](../../getting-started/installation.md#netmhcpan-netmhciipan-setup) for details.

---

## NetMHCIIpan (MHC Class II)

**Config name:** `NetMHCIIpan` | **Source name:** `NetMHCIIpan`

[NetMHCIIpan 4.3](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/) predicts peptide binding to MHC Class II molecules. It uses binding affinity (BA) mode.

### Rescoring Feature Columns

| Column                        | Description                                             |
| ----------------------------- | ------------------------------------------------------- |
| `netmhciipan_score`           | Binding score for the selected allele                   |
| `netmhciipan_affinity`        | Predicted binding affinity (nM) for the selected allele |
| `netmhciipan_percentile_rank` | Percentile rank for the selected allele                 |

### Computation

1. **Filter** peptide sequences to length 9–50 (the supported range for NetMHCIIpan).
2. **Predict** binding for all peptide-allele combinations using `NetMHCIIpan 4.3 BA`.
3. **Allele selection**: for each peptide, select the allele with the minimum percentile rank.

Missing values are filled with the column median.

### Configuration

```yaml
featureGenerator:
  - name: NetMHCIIpan
```

If `netMHCIIpan` is not on your `PATH`, provide the executable explicitly:

```yaml
featureGenerator:
  - name: NetMHCIIpan
    params:
      executablePath: /path/to/netMHCIIpan
```

!!! warning "External installation required"
    NetMHCIIpan is a standalone executable that must be downloaded from [DTU Health Tech](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/) and added to your `PATH`. See [Installation](../../getting-started/installation.md#netmhcpan-netmhciipan-setup) for details.

---

## MHCflurry (MHC Class I)

**Config name:** `MHCflurry` | **Source name:** `MHCflurry`

[MHCflurry](https://github.com/openvax/mhcflurry) provides HLA-I binding, processing and presentation predictions.

### Rescoring Feature Columns

| Column                              | Description                                     |
| ----------------------------------- | ----------------------------------------------- |
| `mhcflurry_affinity`                | Predicted binding affinity (nM)                 |
| `mhcflurry_processing_score`        | Predicted antigen processing score              |
| `mhcflurry_presentation_score`      | Composite presentation score                    |
| `mhcflurry_presentation_percentile` | Percentile rank of the presentation score       |

### Computation

1. **Filter** peptide sequences to length 8–15 (the supported range for MHCflurry).
2. **Predict** affinity, processing score, presentation score and presentation percentile.

Missing values (peptides outside the 8–15 length range) are filled with the column median.

### Configuration

```yaml
featureGenerator:
  - name: MHCflurry
```

No additional parameters are required. The alleles are taken from the top-level `allele` configuration.

---

## Choosing Between Tools

| Tool        | MHC Class | Peptide Length | Score                                    | External Setup                 |
| ----------- | --------- | -------------- | ---------------------------------------- | ------------------------------ |
| NetMHCpan   | I         | 8–30           | Binding score, affinity, percentile rank | Manual download, add to `PATH` |
| NetMHCIIpan | II        | 9–50           | Binding score, affinity, percentile rank | Manual download, add to `PATH` |
| MHCflurry   | I         | 8–15           | Affinity, processing and presentation    | None (pip installed)           |

For HLA-I analyses, you can use NetMHCpan and MHCflurry together. For HLA-II analyses, use NetMHCIIpan.
