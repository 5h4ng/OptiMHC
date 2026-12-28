

# OptiMHC

<div align="center">
  <a href="https://github.com/5h4ng/OptiMHC">
    <img src="assets/optimhc_logo.svg" alt="OptiMHC logo" width="520">
  </a>
</div>

OptiMHC rescores candidate peptide–spectrum matches (PSMs) to identify HLA-bound peptides in immunopeptidomics data. It reads pepXML or PIN files and uses Mokapot to estimate confidence at the PSM and peptide levels.

You can combine search-engine features and Basic sequence descriptors with three classes of [evidence](tutorial/features/index.md).

- **LC–MS/MS evidence** compares predicted and observed spectra and retention times.
- **Presentation evidence** assesses how well a peptide matches the sample's HLA alleles using binding predictions and motif scores.
- **Context evidence** captures relationships among candidate peptides through sequence overlaps.

## Getting Started

- [Installation](getting-started/installation.md) — set up OptiMHC on your system
- [Quick Start](getting-started/quickstart.md) — run your first rescoring pipeline in minutes

## Learn More

- [Tutorial](tutorial/index.md) — examples, pipeline walkthrough, and feature explanations
- [API Reference](api/index.md) — detailed module and class documentation
- [Development](development/index.md) — set up a development environment
