# Context Scores

Context evidence describes how a candidate peptide relates to other candidate sequences in the same analysis. The `OverlappingPeptide` generator builds a directed **peptide network** from exact suffix–prefix overlaps. It groups sequences into **peptide contigs** and supplies contig-level Context scores for rescoring.

The generator uses the combined candidate table. To calculate context separately for each sample, group only files from that sample in a pipeline invocation. A contig describes a sequence relationship. Identifying a hotspot in a source protein would also require protein coordinates.

## Output Columns

| Column | Description |
|---|---|
| `contig_member_count` | Number of peptides in the contig that this peptide belongs to |
| `contig_extension_ratio` | How much the contig extends beyond the peptide itself |
| `contig_member_rank` | Descending rank of the member count across eligible peptide sequences |
| `contig_length` | Length of the assembled contig sequence |

In experiment mode, select `OverlappingPeptide` for these four descriptors. Setting `overlappingScore` adds a separate [`ContigFeatures` group](#optional-score-aggregates).

## Computation

### Step 1: Preprocessing and Filtering

OptiMHC removes modification annotations, treats `U` as `C` for this calculation and filters distinct sequences by length and sequence entropy.

### Step 2: Contained Peptides

The generator sets aside sequences that occur as exact substrings of longer peptides. It counts each contained peptide when it maps the sequence back to its contig.

### Step 3: Peptide Network Construction

A directed graph \( G = (V, E) \) is built where:

- **Nodes** \( V \) represent the remaining peptide sequences.
- **Edge** \( A \to B \in E \) exists if a suffix of peptide \( A \) matches a prefix of peptide \( B \) with overlap length \( \geq \ell_\mathrm{min} \) (the `minOverlapLength` parameter).

For efficient overlap detection, a prefix index is built: for each peptide, all prefixes of length \( \ell_\mathrm{min} \) to \( |seq| \) are stored. Then for each peptide, its suffixes are looked up in the index to find overlapping partners.

When multiple overlaps exist between the same pair of peptides, only the **longest** overlap is kept. The edge weight stores the overlap length.

### Step 4: Transitive Edge Removal

The generator removes a direct edge only when another path places the destination peptide at the same sequence offset. An edge advances by the source peptide length minus the overlap length. The advances along the alternative path must add up to the direct advance.

### Step 5: Contig Assembly

Contigs are identified as **non-branching paths** in the graph — chains of nodes where each internal node has exactly one predecessor and one successor.

The contig sequence starts with the first peptide and appends the non-overlapping suffix of each successive peptide. For peptides \( P_1, P_2, \ldots, P_k \) with overlap lengths \( o_1, o_2, \ldots, o_{k-1} \), the resulting sequence is

\[
C = P_1 \,\|\, P_2[o_1\!:] \,\|\, P_3[o_2\!:] \,\|\, \cdots \,\|\, P_k[o_{k-1}\!:]
\]

where \( P_i[o:] \) denotes the suffix of \( P_i \) beyond the first \( o \) characters, and \( \| \) denotes concatenation.

### Step 6: Peptide-to-Contig Mapping

Each peptide in a contig receives the contig's index. Contained peptides from Step 2 inherit the assignment of the longer peptide that contains them.

### Step 7: Feature Computation

Let \( n_c \) denote the number of distinct peptide sequences in a contig (including contained peptides), \( L_c \) the contig span, and \( L \) the length of the individual peptide.

The **contig member count** is simply \( n_c \).

The **contig length** is \( L_c \).

The **contig member rank** orders eligible peptide sequences by decreasing \( n_c \). Ties receive the lowest rank in the group. For example, if three peptides belong to the largest contig and two to the next, their ranks are 1, 1, 1, 4 and 4.

The **contig extension ratio** \( E_c \) measures how much the contig extends beyond the peptide:

\[
E_c = \frac{L_c - L}{L}
\]

A value of 0 means the peptide spans the entire contig. A value of 1 means the contig is twice the peptide's length.

### Optional Score Aggregates

Set `overlappingScore` to an existing numeric PSM column or a list of columns. For example, `overlappingScore: expect` adds two features to the `ContigFeatures` group.

| Column | Calculation |
| --- | --- |
| `expect_contig_avg` | Mean of `expect` across PSM rows assigned to the same contig sequence |
| `expect_contig_sum` | That mean multiplied by `contig_member_count` |

Multiple PSMs can refer to one peptide sequence, so the count-scaled mean can differ from the sum over PSM rows. When an aggregate is missing, the generator uses that PSM's original score.

### Missing Values

Peptides filtered out in Step 1 receive the median of each of the four contig descriptors when the generator is configured through YAML.

## Configuration

```yaml
featureGenerator:
  - name: OverlappingPeptide
    params:
      minOverlapLength: 7      # Minimum suffix-prefix overlap to form an edge
      minLength: 7             # Minimum peptide length to include
      maxLength: 20            # Maximum peptide length to include
      overlappingScore: expect # Optional PSM column for contig aggregates
```

| Parameter | Default | Description |
|---|---|---|
| `minOverlapLength` | `8` | Minimum overlap length for edge creation |
| `minLength` | `8` | Minimum peptide length to include in the graph |
| `maxLength` | `25` | Maximum peptide length to include |
| `overlappingScore` | Not set | One or more PSM score columns for optional aggregates |

!!! tip
    The [HLA-I and HLA-II examples](../examples.md) show how to set the length limits and minimum overlap for each analysis.
