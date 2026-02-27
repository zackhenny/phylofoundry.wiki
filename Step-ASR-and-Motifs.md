# Step 10 & 11: ASR Parsing, Motif Scoring & Motif Discovery

These steps extend PhyloFoundry's analysis into **ancestral sequence reconstruction**, **structural motif attention scoring**, and **unsupervised motif discovery** — connecting phylogenetics with protein language model attention mechanisms.

---

## Overview: From Phylogeny to Functional Mechanisms

```
trees_iqtree/<HMM>.state               fasta_per_hmm/<HMM>.faa
        │                                       │
        ▼                                       │
┌──────────────────────────┐                   │
│  ASR Parsing (asr.py)    │                   │
│  Parse IQ-TREE .state    │                   │
│  → ancestral_nodes.fasta │                   │
└───────────┬──────────────┘                   │
            │                                   │
            ▼                                   ▼
┌─────────────────────────────────────────────────────┐
│  Combined Embedding (embed.py)                       │
│  Embed modern + ancestral sequences together         │
│  UMAP: ● modern (circles)  ▲ ancestral (triangles) │
│  HDBSCAN clustering on combined space                │
│  → combined_with_ancestors.umap.png                  │
│  → clade_assignment.tsv (updated)                    │
└───────────┬─────────────────────────────────────────┘
            │
     ┌──────┴───────┐
     │              │
     ▼              ▼
┌──────────┐  ┌──────────────┐
│  Step 10 │  │  Step 11      │
│  Motif   │  │  Motif        │
│  Scoring │  │  Discovery    │
│          │  │               │
│  ESM-2   │  │  Comparative  │
│  Attn at │  │  attention    │
│  known   │  │  delta btw    │
│  motifs  │  │  HDBSCAN      │
│          │  │  clades       │
└─────┬────┘  └──────┬───────┘
      │              │
      ▼              ▼
motif_         discovered_
attention_     motifs.tsv
scores.tsv
```

---

## Ancestral Sequence Reconstruction (ASR)

### Scientific Background

**Ancestral Sequence Reconstruction** (ASR) is the inference of protein sequences at internal nodes of a phylogenetic tree — the sequences that existed in extinct ancestors. First proposed by Pauling and Zuckerkandl (1963), ASR has become a powerful tool for:

- **Enzyme resurrection**: Reconstructing ancient enzymes to study how function evolved
- **Evolutionary trajectory analysis**: Tracing the path of amino acid substitutions through evolutionary history
- **Identifying conserved vs. divergent functional residues**: Residues that changed at key phylogenetic transitions

### IQ-TREE's Marginal ASR Method

When PhyloFoundry runs IQ-TREE with the `-asr` flag (default, controlled by `phylo.no_asr`), IQ-TREE performs **marginal ancestral state reconstruction** using the Empirical Bayes approach:

1. **Fit the substitution model** to the alignment and tree
2. For each internal node and each alignment site:
   - Compute the **posterior probability** of each amino acid state
   - Record the **most probable state** (the marginal reconstruction)
3. Output a `.state` file with per-node, per-site probabilities

The `.state` file format:
```
# Columns: Node  Site  State  p_A  p_R  p_N  p_D  ...
Node1   1   A   0.999   0.000   0.001   ...
Node1   2   R   0.002   0.995   0.003   ...
Node2   1   M   0.800   0.100   0.050   ...
```

### PhyloFoundry's ASR Parser (`asr.py`)

The `run_asr_parse()` function:

1. Scans `trees_iqtree/` for all `.state` files
2. For each node, reconstructs the full ancestral sequence by taking the most probable amino acid at each site
3. Filters out gap-dominant or very short sequences (< 10 non-gap, non-X residues)
4. Writes `fasta_per_hmm/<HMM>.ancestral_nodes.fasta`

```python
ancestral_seqs = parse_iqtree_state("trees_iqtree/CoxA.state")
# Returns: {"Node42": "MFKLV...", "Node43": "MFKLI...", ...}
```

### Output

| File | Description |
|------|-------------|
| `fasta_per_hmm/<HMM>.ancestral_nodes.fasta` | Reconstructed ancestral sequences (FASTA) |
| `fasta_per_hmm/combined_all_hits.ancestral_nodes.fasta` | Combined tree ancestral sequences (if `combined_tree: true`) |

---

## Combined Ancestral + Modern Embedding

### Motivation

Placing ancestral reconstructions **alongside modern sequences** in the same embedding space reveals:
- Whether ancient proteins occupy a distinct region of functional space
- Whether the ancestral sequences branch into modern functional clusters (or sit between them)
- The evolutionary **trajectory** from ancestral to modern functions — visible as paths in UMAP space

### How It Works

After ASR parsing, PhyloFoundry:

1. Collects **all modern sequences** from per-HMM FASTAs
2. Adds **all ancestral sequences** with an `ANC|` prefix (e.g., `ANC|CoxA_Node42`)
3. Embeds the combined set through ESM-2 using the standard pipeline
4. Runs UMAP and HDBSCAN on the combined embedding matrix

### UMAP Visualization

The combined UMAP plot uses **distinct markers**:

| Marker | Shape | Meaning |
|--------|-------|---------|
| ● (circle) | Modern | Extant protein sequences |
| ▲ (triangle, black edge) | Ancestral | Reconstructed sequences from internal tree nodes |

If HDBSCAN clustering is enabled, both marker types are colored by cluster assignment. This reveals whether ancestral sequences fall into existing functional clusters or form their own.

### Output

| File | Description |
|------|-------------|
| `embeddings/combined_with_ancestors.embeddings.npy` | Raw embeddings (modern + ancestral) |
| `embeddings/combined_with_ancestors.umap.png` | UMAP with modern/ancestral markers |
| `embeddings/combined_with_ancestors.umap.clustered.png` | UMAP colored by HDBSCAN cluster |
| `summary/clade_assignment.tsv` | Updated with combined assignments (includes `type: modern/ancestral`) |

---

## Step 10: Motif Scoring (`score_motifs`)

### Scientific Background: Transformer Attention as Structural Importance

ESM-2's **self-attention mechanism** computes a weight matrix for every pair of residues in a protein. The attention weight `A[i,j]` indicates how much residue `j` influences the representation of residue `i`. Research has shown that:

- **Attention patterns correlate with structural contacts** (Rao et al., 2021) — residues that are close in 3D space tend to attend strongly to each other
- **High-attention columns** (residues that receive attention from the rest of the sequence) often correspond to **catalytic residues**, **binding sites**, and **structurally critical positions**
- The **last few layers** of ESM-2 encode the most functionally relevant information

### The Motif Scoring Approach

For a known motif (e.g., `HPEVY` — a conserved active site in cytochrome c oxidases), PhyloFoundry:

1. **Finds all occurrences** of the motif string in each protein sequence
2. Passes the full sequence through ESM-2 with `return_contacts=False` but retaining `attentions`
3. Extracts the **attention column sum** at motif positions — how much the rest of the sequence "looks at" the motif residues
4. Averages attention over the **last N layers** (default: 4) and all attention heads
5. Normalizes by sequence length to allow cross-sequence comparison

```python
# Attention tensor shape: (1, n_layers, n_heads, seq_len, seq_len)
attn_avg = attentions[0, -4:, :, :, :].mean(dim=(0, 1))  # (seq_len, seq_len)
motif_score = attn_avg[:, motif_positions].sum() / seq_len
```

### Interpreting Motif Scores

| Score | Interpretation |
|-------|---------------|
| **High attention** (> 0.5 normalized) | The motif is a structural/functional hub — many residues across the protein coordinate with it |
| **Low attention** (< 0.1 normalized) | The motif has minimal structural influence — may be located in a flexible loop |
| **Score = 0** | The motif is absent from the sequence |

### Comparing Ancestral vs. Modern Motif Scores

If ancestral sequences are available, PhyloFoundry scores motifs in both modern and reconstructed ancestral proteins. The `type` column in the output distinguishes them:

- **Increasing attention score** from ancestral → modern: the motif has become more structurally important over evolution
- **Decreasing attention score**: the motif has become less constrained (structural relaxation)
- **Same score**: the motif's structural role is conserved across evolutionary time

### CLI Usage

```bash
phylofoundry --config config.json --motifs HPEVY,HPEVF
```

Or in `config.json`:
```json
{
    "motifs": {
        "enabled": true,
        "motif_list": ["HPEVY", "HPEVF"],
        "attention_layers": 4
    }
}
```

### Output: `summary/motif_attention_scores.tsv`

| Column | Description |
|--------|-------------|
| `hmm` | HMM family |
| `seq_id` | Protein identifier (or `ANC\|node_id` for ancestral) |
| `motif` | Motif string (e.g., `HPEVY`) |
| `start_pos` | Start position of motif in the sequence (0-indexed, -1 if absent) |
| `end_pos` | End position of motif |
| `attention_score` | Normalized attention score at the motif |
| `motif_present` | Whether the motif was found in the sequence |
| `clade_id` | HDBSCAN cluster ID (from `clade_assignment.tsv`) |
| `type` | `modern` or `ancestral` |

---

## Step 11: Motif Discovery (`discover_motifs`)

### Scientific Background: Comparative Attention Profiling

While motif scoring requires **known motifs**, motif discovery identifies **novel structural hubs** by comparing attention patterns between HDBSCAN clades. The key principle:

> If a group of proteins (e.g., a novel clade) has consistently high attention at certain positions that the reference group does not, those positions likely encode structural or functional features that are **unique to the novel group**.

This is analogous to **differential gene expression analysis** but applied to ESM-2 attention weights instead of RNA-seq read counts.

### Discovery Modes

**Default: 1-vs-All** — When `standard_clade` and `novel_clade` are both `null`, PhyloFoundry iterates over every HDBSCAN cluster (and any auto-detected clades from `detected_clades.tsv`). For each focal clade, it compares the attention profiles against **all other sequences combined**. This provides a fully automated, unbiased survey of all available clades.

**Manual: Pairwise** — When both `standard_clade` and `novel_clade` are specified, PhyloFoundry compares only those two clades. Use this when you have a specific hypothesis about which groups to compare.

### The Discovery Algorithm

1. **Compute per-residue 1D attention profiles** for each sequence:
   - For each residue position, sum how much attention it **receives** from all other positions (column-sum of the attention matrix)
   - This produces a 1D vector of length `seq_len` for each protein

2. **Align profiles to a common grid**:
   - Since proteins have different lengths, profiles are interpolated to a fixed-length grid (500 bins) using linear interpolation
   - This allows averaging across sequences of different lengths

3. **Compute the attention delta**:
   - Average all profiles within the **standard (reference) clade**
   - Average all profiles within the **novel clade**
   - Subtract: `attention_delta = novel_mean - standard_mean`

4. **Find peaks** in the attention delta:
   - Use `scipy.signal.find_peaks` to identify peak positions in the delta signal
   - Peaks where `delta > 0` indicate positions where the novel clade has **higher attention** than the reference
   - Top-N peaks are retained (default: 20)

5. **Extract k-mers** at peak positions:
   - Map each peak's normalized position back to raw sequence coordinates
   - Extract a centered k-mer (default: 5 amino acids) at each peak position
   - Aggregate k-mer frequencies across all sequences in the novel clade

### CLI Usage

```bash
phylofoundry --config config.json \
    --standard-clade 0 \
    --novel-clade 1
```

Where `0` and `1` are HDBSCAN cluster IDs from `clade_assignment.tsv`.

Or in `config.json`:
```json
{
    "discover": {
        "enabled": true,
        "standard_clade": 0,
        "novel_clade": 1,
        "kmer_size": 5,
        "top_n_peaks": 20,
        "attention_layers": 4
    }
}
```

### Output: `summary/discovered_motifs.tsv`

| Column | Description |
|--------|-------------|
| `kmer` | Candidate motif k-mer (e.g., `HPEVF`) |
| `n_sequences` | Number of novel-clade sequences containing this k-mer at a peak position |
| `mean_attention_delta` | Mean attention difference (novel − standard) at the peak |
| `median_position` | Median position in the protein sequence |
| `representative_seq_id` | An example sequence containing this k-mer |
| `source_clade` | The HDBSCAN cluster ID of the novel clade |
| `reference_clade` | The HDBSCAN cluster ID of the reference clade |

### Interpreting Discovered Motifs

High-ranking discovered motifs are candidates for:
- **Novel active site variants** (e.g., `HPEVF` instead of canonical `HPEVY`)
- **Structural innovations** unique to the novel clade
- **Compensatory mutations** that co-evolve with known catalytic residues
- **Lineage-specific regulatory motifs**

These candidates should be validated by:
1. **Structural analysis**: Map k-mers onto 3D structures (AlphaFold, ChimeraX)
2. **Conservation analysis**: Check if k-mers are conserved within the novel clade (high conservation = functional constraint)
3. **Literature search**: Cross-reference with known functional motifs from UniProt/Pfam annotations

---

## HA-Enrichment Integration

When `ha.enabled: true` and `discover.use_ha: true`, the discover step additionally performs **alignment-aware HA enrichment analysis** (see [HA Site Analysis](Step-HA-Sites) for full details). This analysis:

1. Maps per-sequence HA sites to MSA columns
2. Computes per-column HA fraction for each clade vs. all others
3. Uses Fisher's exact test with BH FDR correction for significance
4. Calls contiguous HA-enriched "hubs" using a sliding window

Output files are written to `discover/<HMM>.ha_enrichment.tsv` and `discover/<HMM>.ha_hubs.tsv`.

> **Important**: HA analysis requires `embeddings.write_full_vectors: true` to be set.

---

## Configuration Reference (New Sections)

### `motifs` Section

| Key | Default | Description |
|-----|---------|-------------|
| `motifs.enabled` | `false` | Enable the motif attention scoring step |
| `motifs.motif_list` | `[]` | List of motif strings to score (e.g., `["HPEVY", "HPEVF"]`) |
| `motifs.attention_layers` | `4` | Number of ESM-2 layers (from the end) to average attention over |

### `discover` Section

| Key | Default | Description |
|-----|---------|-------------|
| `discover.enabled` | `false` | Enable the motif discovery step |
| `discover.standard_clade` | `null` | Reference clade ID/name for manual pairwise mode. `null` = 1-vs-all mode |
| `discover.novel_clade` | `null` | Focal clade ID/name for manual pairwise mode. `null` = 1-vs-all mode |
| `discover.kmer_size` | `5` | Length of k-mers to extract at attention peaks |
| `discover.top_n_peaks` | `20` | Number of top attention delta peaks to report |
| `discover.attention_layers` | `4` | Number of ESM-2 layers to average attention over |
| `discover.use_ha` | `false` | Enable HA-enrichment analysis alongside attention profiling |
| `discover.ha_window` | `9` | Sliding window size for HA delta smoothing |
| `discover.ha_delta_min` | `0.2` | Minimum smoothed HA delta to call an HA hub |
| `discover.ha_gap_frac_max` | `0.6` | Maximum gap fraction to retain an HA hub |

---

## Hardware Considerations

| Step | GPU Required | Memory | Time Estimate |
|------|-------------|--------|---------------|
| ASR parsing | No | Minimal | Seconds |
| Combined embedding | Yes (recommended) | ~8 GB VRAM | Minutes per HMM |
| Motif scoring | Yes (recommended) | ~8 GB VRAM | 1-5 minutes per HMM |
| Motif discovery | Yes (recommended) | ~8 GB VRAM | 5-15 minutes per HMM |

Motif scoring and discovery require full ESM-2 attention matrices, which use significantly more GPU memory than embedding alone. For the default 650M model:
- Attention tensor size: `(1, 33, 20, seq_len, seq_len)` — scales **quadratically** with sequence length
- For sequences > 500 aa, consider reducing `batch_size` to 1

---

## Example Workflow: Discovering Novel CcO Active Site Variants

Imagine studying **cytochrome c oxidase (CcO)** across Asgard archaea:

1. **Initial pipeline**: Run prep → hmmer → extract → embed → phylo
2. **Inspect UMAP**: The embedding UMAP reveals two distinct clusters (HDBSCAN clusters 0 and 1)
3. **ASR parsing**: Ancestral sequences are reconstructed from the phylogenetic tree
4. **Combined embedding**: Modern + ancestral proteins plotted together — ancestral sequences cluster between the two modern groups
5. **Motif scoring**: Score `HPEVY` (the canonical binuclear center motif) — novel clade scores lower at `HPEVY`
6. **1-vs-all motif discovery**: Each HDBSCAN cluster is compared against all others:
   - Cluster 0 (standard): No novel peaks — attention profile matches the canonical pattern
   - Cluster 1 (novel): Discovers `HPEVF` as a top-ranked k-mer — this clade has higher attention at a **phenylalanine variant** position
   - This suggests a **phenylalanine substitution** at the active site that may alter oxygen binding affinity
7. **HA enrichment** (optional): With `use_ha: true`, HA hubs in the MSA alignment reveal that the novel clade has elevated structural attention in a 7-residue region spanning the active site, with q-value < 0.01

This workflow transforms a computational observation (UMAP clusters) into a **testable biochemical hypothesis** (active site variant with altered function).
