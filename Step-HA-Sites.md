# High-Attention (HA) Site Analysis

The HA (High-Attention) analysis identifies **structurally and functionally important residues** by analyzing transformer attention patterns from ESM-2. HA sites mark positions that receive disproportionately high attention from the rest of the protein — structural "hubs" that ESM-2 has learned are critical for the protein's fold or function.

PhyloFoundry supports **two independent HA methods** that can be selected via `ha.method`:

| Method | Key | Description |
|--------|-----|-------------|
| **Middle-third aggregation** | `"middle"` | Classic approach: aggregate attention over the middle-third of layers, then call top percentile/topk sites. Default. |
| **Layer of Convergence (LoC)** | `"loc"` | Data-driven approach: finds the single optimal layer where attention converges to a bimodal distribution via piecewise-linear fitting (PWLF), then calls HA sites from that layer. |

---

## Overview

```
Input:  ESM-2 attention tensors (computed during discover/motif steps)
         │
    ┌────┴────────────────────────────────────────────┐
    │ Method = "middle" (default)                     │
    │  ├── Select middle-third layer range           │
    │  ├── Compute attention-received per position   │
    │  ├── L1-normalize each layer                   │
    │  ├── Aggregate across layers (median/mean)     │
    │  └── Call HA sites (percentile or topk)         │
    │                                                 │
    │ Method = "loc"                                  │
    │  ├── Normalize each layer (max or sum)          │
    │  ├── Sort scores descending per layer           │
    │  ├── Fit 2-segment PWLF to sorted scores       │
    │  ├── Compute theta (angle between segments)     │
    │  ├── Select LoC layer closest to target θ       │
    │  └── HA sites = positions above breakpoint      │
    └─────────────────────────────────────────────────┘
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

### Layer Selection: Middle-Third vs. LoC

Different transformer layers encode different types of information:

| Layer Range | Information Type |
|-------------|-----------------|
| **Early layers** (1–10) | Short-range sequence patterns, local secondary structure motifs |
| **Middle layers** (11–22) | Medium-range contacts, domain boundaries, **structural contacts** |
| **Late layers** (23–33) | Global functional information, long-range interactions |

The **middle-third** method (default) uses layers `floor(N/3)` to `floor(2N/3)` because this range best captures structural contact patterns.

The **LoC (Layer of Convergence)** method instead searches for the single layer where the attention distribution transitions from diffuse to concentrated — the layer where the model first "decides" which residues are important. This is defined as the layer whose sorted attention scores best fit a **two-segment piecewise-linear function** with a sharp elbow. Nayar et al. showed that this convergence point consistently lies in the middle layers, but finding it per-sequence adapts to the protein's complexity:

- **Small, simple proteins** may converge earlier
- **Large, multi-domain proteins** tend to converge later
- **Disordered regions** produce flatter distributions, naturally reducing their influence

### Piecewise-Linear Fitting (PWLF) Theory

The LoC method models the sorted attention scores as two linear segments joined at a breakpoint. The mathematical formulation:

Given a sequence of length *L* with per-layer attention-received scores, sort the max/sum-normalized attention scores in descending order to obtain *y₁ ≥ y₂ ≥ ... ≥ yL*. Map residue ranks to *x ∈ [0, 1]* evenly spaced.

Then fit:

```
f(x) = { m₁·x + b₁   if x ≤ x_break
        { m₂·x + b₂   if x > x_break
```

where `x_break` is the breakpoint (optimized by `pwlf.PiecewiseLinFit`).

The **angle θ** between the two segments quantifies how sharply attention concentrates:

```
θ = arctan( (m₂ - m₁) / (1 + m₁·m₂) )
```

The LoC layer is chosen as the layer where θ is closest to a target (default: 90°). The positions above the breakpoint (the steep descent segment) are called as HA sites.

> **Citation**: Jekel CF, Venter G (2019). pwlf: A Python library for fitting 1D continuous piecewise linear functions. [https://github.com/cjekel/piecewise_linear_fit_py](https://github.com/cjekel/piecewise_linear_fit_py)

### LoC Parameters

| Parameter | Config Key | Default | Description |
|-----------|-----------|---------|-------------|
| **Normalization mode** | `ha.loc_norm_mode` | `"max"` | How to normalize each layer's attention-received vector. `"max"` divides by the maximum value; `"sum"` divides by the sum (L1). `"max"` yields scale [0,1], making the PWLF breakpoint easier to interpret. Options: `"max"`, `"sum"` |
| **Target θ** | `ha.loc_theta_target_deg` | `90` | Target angle (degrees) between the two PWLF segments. 90° represents a perfect "elbow" — high-attention sites drop steeply while the remaining sites are flat. |
| **PWLF segments** | `ha.loc_pwlf_segments` | `2` | Number of segments for the PWLF fit (currently only `2` is supported) |
| **Breakpoint adjustment** | `ha.loc_break_adjust` | `-1` | Integer offset applied to the breakpoint rank. `-1` removes the last position above the breakpoint (conservative). Set to `0` for unadjusted. |

---

## Algorithm Details (Method: `"middle"`)

### Step 1: Compute Attention-Received Vectors

For each sequence and each layer *l* in the selected range, compute the attention-received at each position *j*:

```
AttentionReceived[l, j] = mean_h( Σ_i  A[l, h, i, j] )
```

where the sum is over all source positions *i* and the mean is across all heads *h*. This produces a matrix of shape `(n_selected_layers, seq_len)`.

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

| Parameter | Default | Options | Description |
|-----------|---------|---------|-------------|
| `call_mode` | `"percentile"` | `"percentile"`, `"topk"` | Selection method |
| `percentile` | `0.05` | 0.0–1.0 | Fraction of positions to select (top 5%) |
| `topk` | `20` | Any positive integer | Fixed number of positions if `call_mode="topk"` |
| `min_sites` | `8` | Any positive integer | Minimum number of HA sites (clamp floor) |
| `max_sites` | `60` | Any positive integer | Maximum number of HA sites (clamp ceiling) |

The selected positions are returned as a binary mask. Ties are broken deterministically by residue index (lower index preferred).

---

## Algorithm Details (Method: `"loc"`)

### Step 1: Normalize Each Layer

For each layer, normalize the attention-received vector using `loc_norm_mode`:

| Mode | Formula | Range | Use Case |
|------|---------|-------|----------|
| `"max"` | `v / max(v)` | [0, 1] | Default. Breakpoint on normalized scale. |
| `"sum"` | `v / sum(v)` | Probability simplex | Classic L1 normalization. |

### Step 2: Sort and Fit PWLF

For each layer, sort the normalized scores in descending order and fit a 2-segment piecewise linear function:

```python
import pwlf
x = np.linspace(0.0, 1.0, n)
model = pwlf.PiecewiseLinFit(x, sorted_scores)
breaks = model.fit(2)          # [0, x_break, 1]
k = floor(breaks[1] * n)       # rank index of breakpoint
```

### Step 3: Select LoC Layer

The layer whose PWLF angle is closest to the target θ is selected:

```python
theta = arctan( (m₂ - m₁) / (1 + m₁ * m₂) )
dist = |theta - theta_target|
best_layer = argmin(dist)
```

### Step 4: Call HA Sites

All positions above the breakpoint (in rank order) are called as HA sites. The `loc_break_adjust` parameter shifts the cutoff:

```python
cutoff = k + break_adjust  # default: k - 1 (conservative)
mask[top_ranked[:cutoff]] = 1
```

---

## Configuration

### Section: `ha`

| Key | Type | Default | Options | Description |
|-----|------|---------|---------|-------------|
| `ha.enabled` | bool | `false` | `true`, `false` | Enable HA site computation |
| `ha.method` | string | `"middle"` | `"middle"`, `"loc"` | HA algorithm to use. `"middle"` uses middle-third layer aggregation; `"loc"` uses Layer-of-Convergence piecewise-linear fitting |
| `ha.layer_mode` | string | `"middle"` | `"middle"`, `"range"` | Layer selection mode (only used when `method="middle"`). `"middle"` selects the middle third of layers; `"range"` requires explicit `layer_start`/`layer_end` |
| `ha.layer_start` | int or null | `null` | 0–32 | Start layer (0-indexed, inclusive). Required when `layer_mode="range"` |
| `ha.layer_end` | int or null | `null` | 1–33 | End layer (0-indexed, exclusive). Required when `layer_mode="range"` |
| `ha.agg` | string | `"median"` | `"median"`, `"mean"` | Aggregation method across layers (only used when `method="middle"`) |
| `ha.call_mode` | string | `"percentile"` | `"percentile"`, `"topk"` | Site selection mode (only used when `method="middle"`) |
| `ha.percentile` | float | `0.05` | 0.0–1.0 | Fraction of positions to select (top N%) |
| `ha.topk` | int | `20` | Any positive integer | Number of positions to select when `call_mode="topk"` |
| `ha.min_sites` | int | `8` | Any positive integer | Minimum number of HA sites per sequence |
| `ha.max_sites` | int | `60` | Any positive integer | Maximum number of HA sites per sequence |
| `ha.loc_norm_mode` | string | `"max"` | `"max"`, `"sum"` | Normalization for LoC: `"max"` scales to [0,1]; `"sum"` is L1 (only used when `method="loc"`) |
| `ha.loc_theta_target_deg` | float | `90` | 0–180 | Target angle for the PWLF breakpoint (degrees). 90° is a sharp right-angle elbow. (only used when `method="loc"`) |
| `ha.loc_break_adjust` | int | `-1` | Any integer | Offset applied to the breakpoint rank. Negative values = more conservative (fewer HA sites). (only used when `method="loc"`) |

### Example: Middle-Third Method (Default)

```json
{
    "ha": {
        "enabled": true,
        "method": "middle",
        "layer_mode": "middle",
        "agg": "median",
        "call_mode": "percentile",
        "percentile": 0.05,
        "min_sites": 8,
        "max_sites": 60
    }
}
```

### Example: LoC Method

```json
{
    "ha": {
        "enabled": true,
        "method": "loc",
        "loc_norm_mode": "max",
        "loc_theta_target_deg": 90,
        "loc_break_adjust": -1
    }
}
```

> **Note**: The LoC method requires the `pwlf` package. Install it with `pip install phylofoundry[attention]` or `pip install pwlf`.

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
| `ha_score` | Aggregated attention-received score (normalized) |
| `is_ha` | 1 if called as HA site, 0 otherwise |
| `layer_start` | Start layer of the selected range (or LoC layer index) |
| `layer_end` | End layer of the selected range (or LoC layer + 1) |
| `loc_layer` | LoC layer index (only when `method="loc"`, NaN otherwise) |

### `summary/ha_summary.tsv`

| Column | Description |
|--------|-------------|
| `hmm` | HMM family name |
| `seq_id` | Protein identifier |
| `n_sites` | Number of HA sites called for this sequence |
| `percentile_used` | Percentile threshold used (NaN if topk or LoC mode) |
| `layer_start` | Start layer |
| `layer_end` | End layer |
| `method` | Method used: `"middle"` or `"loc"` |
| `loc_layer` | LoC layer index (NaN when method is `"middle"`) |
| `norm_mode` | Normalization mode used for LoC (NaN when method is `"middle"`) |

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

### Middle vs. LoC: When to Use Each

| Scenario | Recommended Method | Rationale |
|----------|-------------------|-----------|
| **First-pass exploratory analysis** | `"middle"` | Simple, reliable, no extra dependency |
| **Per-sequence adaptive calling** | `"loc"` | Automatically adapts to each protein's attention landscape |
| **Multi-domain proteins** | `"loc"` | Finds convergence layer per-protein, better for complex architectures |
| **Very short proteins** (<50 aa) | `"middle"` | PWLF may not converge reliably on very short sequences |
| **Publication-quality results** | Both, then compare | Run both methods and compare overlap — high-confidence sites appear in both |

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
        "method": "loc",
        "loc_norm_mode": "max",
        "loc_theta_target_deg": 90,
        "loc_break_adjust": -1
    },
    "discover": {
        "enabled": true,
        "use_ha": true,
        "ha_window": 9,
        "ha_delta_min": 0.2,
        "ha_gap_frac_max": 0.6,
        "candidates": {
            "enabled": true,
            "min_delta_ha": 0.1,
            "min_cons_frac": 0.6,
            "max_gap_frac": 0.6,
            "w_delta_ha": 1.0,
            "w_aa_shift": 1.0,
            "w_js": 0.5,
            "top_n": 200
        }
    }
}
```

> **Important**: HA motif discovery requires `embeddings.write_full_vectors: true` to ensure attention-derived per-residue vectors are available and reproducible.

> **Important**: The LoC method requires the `pwlf` package. Install via `pip install phylofoundry[attention]`.
