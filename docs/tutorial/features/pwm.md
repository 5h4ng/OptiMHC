# Motif Scores

The `PWM` generator measures how closely a peptide sequence matches an HLA allele's motif. It uses position-weight matrices (PWMs) to score amino acids at specific positions. These motif scores complement [predicted binding affinities](binding-affinity.md) as presentation evidence.

**Source name:** `PWM`

OptiMHC uses matrices derived from HLA-bound peptides in the [SysteMHC Atlas](https://systemhc.sjtu.edu.cn/).

> Shao, W.; Pedrioli, P.G.A. *et al.* The SysteMHC Atlas project. *Nucleic Acids Res* (2018). [doi:10.1093/nar/gkx664](https://doi.org/10.1093/nar/gkx664)
>
> Huang, X.; Gan, Z. *et al.* The SysteMHC Atlas v2.0, an updated resource for mass spectrometry-based immunopeptidomics. *Nucleic Acids Res* (2024). [doi:10.1093/nar/gkad1068](https://doi.org/10.1093/nar/gkad1068)

## Allele Support and Format

Motif scoring requires a local matrix for each requested allele under `optimhc/PWMs/`.

Use standard HLA names in the top-level `allele` config. OptiMHC maps them to the local PWM directory names internally:

| HLA class | Config allele format | PWM directory format | Examples available in OptiMHC |
|---|---|---|---|
| HLA-I | `HLA-A*02:02` | `HLA-A02_02` | `HLA-A*02:02`, `HLA-B*07:02` |
| HLA-II DP/DQ   | `HLA-DPA1*02:01-DPB1*01:01` | `HLA-DPA10201-DPB10101` | `HLA-DPA1*02:01-DPB1*01:01`, `HLA-DQA1*05:01-DQB1*02:01` |
| HLA-II DR | `DRB1*01:01` | `DRB1_0101` | `DRB1*01:01`, `DRB1*15:01` |

To check all available PWM alleles, list the matrix directories:

```bash
ls optimhc/PWMs/I
ls optimhc/PWMs/II
```

If a requested allele has no matching directory, `PWM` fails during matrix loading. NetMHCpan, NetMHCIIpan and MHCflurry have their own lists of supported alleles.

## Output Columns

The number and names of output columns depend on the HLA class and alleles.

### HLA-I

| Column | Description |
|---|---|
| `PWM_Score_{allele}` | Full-length motif score |
| `Anchor_Score_{allele}` | Anchor score at the two most conserved positions |

### HLA-II

| Column | Description |
|---|---|
| `PWM_Score_{allele}` | Highest motif score across nine-residue binding cores |
| `N_Flank_PWM_Score_{allele}` | Score for the N-terminal flanking residues |
| `C_Flank_PWM_Score_{allele}` | Score for the C-terminal flanking residues |

## Computation

### HLA-I Scoring

For HLA-I, the generator loads a matrix for each allele and peptide length. Each entry \( W_{a,j} \) gives the weight of amino acid \( a \) at position \( j \).

**Full-length motif score.** For a peptide of length \( L \) with amino acid \( a_j \) at position \( j \), the score is

\[
S = \sum_{j=1}^{L} W_{a_j, j}
\]

**Anchor score.** The anchor positions are identified as the \( n \) most conserved positions in the PWM (default \( n = 2 \)). Conservation is measured by the positional Shannon entropy \( H_j \):

\[
H_j = -\sum_{a \in \mathcal{A}} p_{a,j} \log_2(p_{a,j})
\]

The generator derives the values \( p_{a,j} \) from the stored matrix weights using

\[
p_{a,j} = 2^{W_{a,j}}
\]

The \( n \) positions with the **lowest** \( H_j \) (highest conservation) are selected as anchor positions. The anchor score \( S_\mathrm{anc} \) is:

\[
S_\mathrm{anc} = \sum_{j \in \mathcal{J}_\mathrm{anc}} W_{a_j, j}
\]

where \( \mathcal{J}_\mathrm{anc} \) is the set of anchor positions.

### HLA-II Scoring

For HLA-II, the generator scores a nine-residue binding core and its flanking residues.

**Core motif score.** A sliding window scores each nine-residue frame and retains the highest score. With \( s \) as the zero-based offset, the score is

\[
S = \max_{s} \sum_{j=1}^{9} W_{a_{s+j}, j}
\]

**Flanking scores.** Once the best core position is determined, the flanking residues are scored:

- **N-terminal flank**: up to 3 residues immediately preceding the binding core. If fewer than 3 residues are available, the sequence is padded with `X` (unknown amino acid).
- **C-terminal flank**: up to 3 residues immediately following the binding core, similarly padded.

Each flank is scored against its own 3-position PWM. Let \( W^{(N)} \) and \( W^{(C)} \) denote the N-flank and C-flank matrices. The flanking scores \( S_N \) and \( S_C \) are:

\[
S_N = \sum_{j=1}^{3} W^{(N)}_{a_j, j}, \quad
S_C = \sum_{j=1}^{3} W^{(C)}_{a_j, j}
\]

### Preprocessing

- The feature uses the unmodified peptide sequence provided by the PSM reader.
- Peptides for which no matching PWM is available (e.g., unsupported length for HLA-I) receive median-imputed values.

## Configuration

```yaml
featureGenerator:
  - name: PWM
    params:
      class: I           # "I" or "II"
```

| Parameter | Default | Description |
|---|---|---|
| `class` | `I` | Use `"I"` for HLA-I or `"II"` for HLA-II |

The generator reads HLA alleles from the top-level `allele` field. For HLA-I, it uses two anchor positions.
