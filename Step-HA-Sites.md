# High-Attention (HA) Site Analysis

The HA (High-Attention) analysis identifies **structurally and functionally important residues** by analyzing transformer attention patterns from ESM-2. HA sites mark positions that receive disproportionately high attention from the rest of the protein — structural "hubs" that ESM-2 has learned are critical for the protein's fold or function.

---

## Overview

```
Input:  ESM-2 attention tensors (computed during discover/motif steps)
         │
         ├── Select layer range (middle-third by default)
         │
         ├── Compute attention-received per residue per layer
         │     → Sum incoming attention at each position
         │     → L1-normalize each layer's vector
         │     → Aggregate across layers (median)
         │
         ├── Call HA sites
         │     → Select top percentile (default: top 5%) or top-k positions
         │     → Clamp between min_sites and max_sites
         │
         └── Output
               → attention/<HMM>.ha_sites.tsv
               → summary/ha_summary.tsv
```

---

## Scientific Background

The HA methodology implemented in PhyloFoundry is based on the work of **Nayar, Tartici & Altman (2025)**, who demonstrated that high-attention residues in ESM-2 correspond to structurally and functionally important positions that define protein families.

> **Citation**: Nayar G, Tartici A, Altman RB (2025). Paying attention to attention: High attention sites as indicators of protein family and function in language models. *PLoS Computational Biology*, 21(7): e1013424. doi:[10.1371/journal.pcbi.1013424](https://doi.org/10.1371/journal.pcbi.1013424)

### Attention as Structural Proxy

ESM-2's self-attention mechanism produces, at every layer and head, an **L × L attention matrix** for a protein of length *L*. Each entry `A[i,j]` represents how much residue *i* "attends to" residue *j* when computing its contextual representation.

Research has shown that attention patterns correlate with:
- **3D structural contacts** — residue pairs close in space have elevated mutual attention
- **Catalytic residues** — active site positions tend to receive high attention from many positions
- **Binding interfaces** — protein-protein and protein-ligand contact sites show elevated attention
- **Allosteric networks** — propagation of conformational information through the protein

The **column sum** at position *j* (how much all other residues attend to *j*) is a particularly robust signal for identifying structural hubs.

> **Citation**: Vig J et al. (2021). BERTology meets biology: Interpreting attention in protein language models. *ICLR 2021*. arXiv:2006.15222.

> **Citation**: Rao R et al. (2021). MSA Transformer. *Proceedings of ICML 2021*. PMLR 139:8844–8856.

### Layer Selection

Different transformer layers encode different types of information:

| Layer Range | Information Type |
|-------------|-----------------|
| **Early layers** (1–10) | Short-range sequence patterns, local secondary structure motifs |
| **Middle layers** (11–22) | Medium-range contacts, domain boundaries, **structural contacts** |
| **Late layers** (23–33) | Global functional information, long-range interactions |

PhyloFoundry defaults to the **middle third** of layers (layers 11–22 for 33-layer ESM-2) because this range best captures **structural contact patterns** without being dominated by the short-range local patterns of early layers or the highly abstract functional representations of late layers.

---

## Algorithm Details

### Step 1: Compute Attention-Received Vectors

For each sequence and each layer *l* in the selected range, compute the attention-received at each position *j*:

```
AttentionReceived[l, j] = Σ_h Σ_i  A[l, h, i, j]
```

where the sum is over all heads *h* and all source positions *i*. This produces a matrix of shape `(n_selected_layers, seq_len)`.

### Step 2: L1 Normalization

Each layer's attention-received vector is L1-normalized independently. This prevents layers with numerically larger attention values from dominating:

```python
def _normalize_layer_vector(v):
    tot = np.sum(v)
    return v / tot if tot > 0 else np.zeros_like(v)
```

### Step 3: Aggregation

The normalized vectors are aggregated across layers using the **median** (default) or mean:

```python
agg_scores = np.median(normalized_layers, axis=0)  # shape: (seq_len,)
```

The median is preferred because it is robust to outlier layers where attention may be dominated by a single structural motif.

### Step 4: HA Site Calling

Sites are called based on either **percentile** or **top-k** mode:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `call_mode` | `"percentile"` | Selection method: `"percentile"` or `"topk"` |
| `percentile` | `0.05` | Fraction of positions to select (top 5%) |
| `topk` | `20` | Fixed number of positions if `call_mode="topk"` |
| `min_sites` | `8` | Minimum number of HA sites (clamp floor) |
| `max_sites` | `60` | Maximum number of HA sites (clamp ceiling) |

The selected positions are returned as a binary mask. Ties are broken deterministically by residue index (lower index preferred).

---

## Configuration

### Section: `ha`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `ha.enabled` | bool | `false` | Enable HA site computation |
| `ha.layer_mode` | string | `"middle"` | Layer selection mode: `"middle"` (middle third) or `"range"` (explicit range) |
| `ha.layer_start` | int or null | `null` | Start layer (0-indexed, inclusive). Required when `layer_mode="range"` |
| `ha.layer_end` | int or null | `null` | End layer (0-indexed, exclusive). Required when `layer_mode="range"` |
| `ha.agg` | string | `"median"` | Aggregation method across layers: `"median"` or `"mean"` |
| `ha.call_mode` | string | `"percentile"` | Site selection mode: `"percentile"` or `"topk"` |
| `ha.percentile` | float | `0.05` | Fraction of positions to select (top N%) |
| `ha.topk` | int | `20` | Number of positions to select when `call_mode="topk"` |
| `ha.min_sites` | int | `8` | Minimum number of HA sites per sequence |
| `ha.max_sites` | int | `60` | Maximum number of HA sites per sequence |

### Example Config

```json
{
    "ha": {
        "enabled": true,
        "layer_mode": "middle",
        "agg": "median",
        "call_mode": "percentile",
        "percentile": 0.05,
        "min_sites": 8,
        "max_sites": 60
    }
}
```

---

## Integration with Motif Discovery

When both `ha.enabled` and `discover.use_ha` are `true`, the motif discovery step performs **alignment-aware HA enrichment analysis**:

### HA Enrichment Algorithm

1. **Map ungapped HA positions to MSA columns**: Each sequence's HA sites (in ungapped coordinates) are mapped to their corresponding MSA column positions.

2. **Per-column HA fraction**: For each MSA column, compute the fraction of sequences in the focal clade and the reference group that have an HA site at that column.

3. **HA delta**: `delta = f_clade - f_rest` — how much more frequently a column is a HA site in the focal clade vs. all others.

4. **Statistical significance**: Fisher's exact test (one-sided, greater) tests whether the focal clade has significantly elevated HA density at each column. Benjamini-Hochberg FDR correction is applied across all columns.

5. **HA hub calling**: A sliding window of size `ha_window` (default: 9) smooths the delta signal. Contiguous regions where the smoothed delta exceeds `ha_delta_min` (default: 0.2) are called as **HA hubs** — stretches of the alignment where the focal clade has significantly elevated structural attention.

6. **Gap filtering**: HA hubs with mean gap fraction > `ha_gap_frac_max` (default: 0.6) are discarded to avoid calling hubs in poorly aligned regions.

### HA-Enrichment Output Files

| File | Description |
|------|-------------|
| `discover/<HMM>.ha_enrichment.tsv` | Per-column HA enrichment: clade fraction, delta, p-value, q-value |
| `discover/<HMM>.ha_hubs.tsv` | Called HA hubs: start/end columns, width, delta, consensus, gap fraction, significance |

### HA Hub Columns

| Column | Description |
|--------|-------------|
| `clade_id` | Focal clade (cluster ID) |
| `hub_start` | MSA column start of HA hub |
| `hub_end` | MSA column end of HA hub |
| `width` | Number of MSA columns in hub |
| `delta_mean` | Mean HA delta within the hub |
| `qval_min` | Minimum FDR-corrected p-value in the hub |
| `consensus` | Consensus amino acid sequence across the hub |
| `gap_frac_mean` | Mean gap fraction across hub columns |

---

## HA Site Output Columns

### `attention/<HMM>.ha_sites.tsv`

| Column | Description |
|--------|-------------|
| `hmm` | HMM family name |
| `seq_id` | Protein identifier |
| `pos_ungapped` | 1-based position in the ungapped sequence |
| `aa` | Amino acid at this position |
| `ha_score` | Aggregated attention-received score |
| `is_ha` | 1 if called as HA site, 0 otherwise |
| `layer_start` | Start layer of the selected range |
| `layer_end` | End layer of the selected range |

### `summary/ha_summary.tsv`

| Column | Description |
|--------|-------------|
| `hmm` | HMM family name |
| `seq_id` | Protein identifier |
| `n_sites` | Number of HA sites called for this sequence |
| `percentile_used` | Percentile threshold used (NaN if topk mode) |
| `layer_start` | Start layer |
| `layer_end` | End layer |

---

## Biological Interpretation

### HA Sites Mark Structural Hubs

Residues called as HA sites are positions that the transformer model identifies as **receiving disproportionate attention from the rest of the protein**. In biological terms, these are positions whose identity strongly influences the model's predictions for many other positions — suggesting they are:

- **Structurally central**: Located in the hydrophobic core or at domain interfaces
- **Catalytically important**: Active site residues, metal-coordinating residues
- **Structurally constrained**: Positions where mutations would disrupt the overall fold
- **Allosteric nodes**: Part of communication networks within the protein

### Cross-Clade Comparison

The power of HA analysis emerges when comparing HA profiles across clades:

| Pattern | Interpretation |
|---------|---------------|
| HA site conserved across all clades | Universally important structural/functional position |
| HA site enriched in focal clade only | Clade-specific structural innovation or adaptation |
| HA site lost in focal clade | Structural relaxation or compensatory reshuffling |
| HA hub spanning multiple positions | Extended structural motif unique to the focal clade |

### Validation

HA predictions should be validated against:
1. **Crystal/cryo-EM structures**: Map HA sites onto 3D structures in ChimeraX/PyMOL
2. **AlphaFold models**: Check whether HA sites correspond to high-confidence structural regions
3. **Conservation**: Cross-reference with site conservation scores from the `post` step
4. **Literature**: Compare with known functional residues from UniProt annotations

---

## Configuration for HA + Discovery

To run a full HA-integrated motif discovery analysis:

```json
{
    "embeddings": {
        "enabled": true,
        "write_full_vectors": true,
        "cluster_embeddings": true
    },
    "ha": {
        "enabled": true,
        "layer_mode": "middle",
        "percentile": 0.05
    },
    "discover": {
        "enabled": true,
        "use_ha": true,
        "ha_window": 9,
        "ha_delta_min": 0.2,
        "ha_gap_frac_max": 0.6
    }
}
```

> **Important**: HA motif discovery requires `embeddings.write_full_vectors: true` to ensure attention-derived per-residue vectors are available and reproducible.
