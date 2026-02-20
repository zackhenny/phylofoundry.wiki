# Step 4: Embed — Protein Language Model Embeddings

This optional step uses **Protein Language Models** (PLMs) to generate dense vector representations of each protein sequence, enabling unsupervised clustering, functional space visualization, and clade diversity quantification.

---

## Overview

```
Input:  fasta_per_hmm/<HMM>.faa (sequences from extract step)
         │
         ├── ESM2 forward pass (or HuggingFace transformer)
         │     → per-residue embeddings (seq_len × 1280)
         │     → mean-pooled per-protein vector (1280-dim)
         │
         ├── PCA dimensionality reduction
         │     → embeddings/<HMM>.pca.tsv
         │     → embeddings/<HMM>.pca.meta.json
         │
         ├── UMAP dimensionality reduction + scatter plot
         │     → embeddings/<HMM>.umap.tsv
         │     → embeddings/<HMM>.umap.png
         │
         ├── HDBSCAN clustering on raw embeddings
         │     → embeddings/<HMM>.umap.clustered.png
         │     → summary/clade_assignment.tsv
         │
         ├── Optional: clade dispersion in PCA space
         │     → embeddings/<HMM>.dispersion.tsv
         │
         └── Raw embeddings (for downstream ML)
               → embeddings/<HMM>.embeddings.npy
```

---

## Protein Language Models: Background

### Why Use PLMs Instead of Sequence Identity?

Traditional comparisons (BLAST scores, % identity) fail when sequences have diverged beyond ~30% identity — the "twilight zone" of homology detection. Protein Language Models overcome this by learning **evolutionary grammar**: patterns of co-variation, conservation, and allowed substitutions across millions of sequences.

ESM2 (Evolutionary Scale Modeling, v2) was trained on the **UniRef50 database** (~250 million protein sequences) using a **masked language modeling objective** — the model learns to predict masked amino acids from context. This forces the model to learn:
- Local sequence motifs (active sites, binding interfaces)
- Long-range co-evolutionary constraints (residues that must co-evolve to maintain structure)
- Broad functional categories (enzyme vs. structural vs. regulatory proteins)

As a result, sequences encoding similar **structures** or **functions** cluster together in embedding space, even when they share <20% sequence identity.

### Model Variants

| Model | Layers | Parameters | Embedding Dim | Typical Use |
|-------|--------|-----------|---------------|------------|
| `esm2_t6_8M_UR50D` | 6 | 8M | 320 | Fast prototyping |
| `esm2_t12_35M_UR50D` | 12 | 35M | 480 | Moderate accuracy |
| `esm2_t30_150M_UR50D` | 30 | 150M | 640 | Good accuracy |
| `esm2_t33_650M_UR50D` | 33 | 650M | **1280** | **Default in PhyloFoundry** |
| `esm2_t36_3B_UR50D` | 36 | 3B | 2560 | High accuracy, needs GPU RAM |
| `esm2_t48_15B_UR50D` | 48 | 15B | 5120 | SOTA, requires A100-class GPU |

The default `esm2_t33_650M_UR50D` provides an excellent accuracy/performance tradeoff and runs on consumer GPUs (≥8GB VRAM).

---

## ESM Backend (`backend: "esm"`)

```python
model, alphabet = esm.pretrained.load_model_and_alphabet(model_name)
model.eval()
model = model.to(device)  # "cuda" or "cpu"
```

### Tokenization

Each sequence is tokenized to integer indices using the ESM alphabet:
- 20 standard amino acids + special tokens (BOS, EOS, PAD, MASK)
- Arbitrary-length sequences are handled naturally (unlike models with fixed context windows)
- Sequences are padded within a batch to equal length

### Representation Extraction

```python
out = model(toks, repr_layers=[repr_layer], return_contacts=False)
reps = out["representations"][repr_layer]  # shape: (batch, seq_len, embed_dim)
```

By default, `repr_layer = model.num_layers` (the last layer). Later layers tend to encode **functional information**, while earlier layers encode more **syntactic/structural** information. You can change this via `embeddings.repr_layer`.

### Mean Pooling

```python
mask = (toks != pad_idx).float()   # exclude padding
mask[:, 0] = 0.0                    # exclude BOS token
mask = mask * (toks != eos_idx).float()  # exclude EOS token

denom = mask.sum(dim=1).clamp(min=1.0).unsqueeze(-1)
pooled = (reps * mask.unsqueeze(-1)).sum(dim=1) / denom
```

Each residue's embedding is averaged (masked mean pooling) to produce a single **fixed-size vector per protein**. This is the most common pooling strategy for per-protein embeddings — it's simple, interpretable, and robust to sequence length variation.

---

## HuggingFace Backend (`backend: "transformers"`)

Allows using any HuggingFace-hosted PLM, including:
- ESM (via `facebook/esm2_t33_650M_UR50D`)
- ProtBert (`Rostlab/prot_bert`)
- ProtT5 (`Rostlab/prot_t5_xl_uniref50`)
- Ankh (`ElnaggarLab/ankh-base`)

```python
tok = AutoTokenizer.from_pretrained(model_id_or_path)
model = AutoModel.from_pretrained(model_id_or_path)
```

Pooling uses the `attention_mask` from the tokenizer to correctly exclude padding.

---

## Dimensionality Reduction

### PCA (Principal Component Analysis)

```python
from sklearn.decomposition import PCA
pca = PCA(n_components=3, random_state=0)
Z = pca.fit_transform(X)  # X: (n_sequences, 1280), Z: (n_sequences, 3)
```

PCA finds the linear combination of dimensions that explains the most variance:
- **PC1** captures the dominant axis of variation in the protein family
- **PC2** captures the second-most variation, orthogonal to PC1
- Further PCs continue explaining residual variation

**Output** (`embeddings/<HMM>.pca.tsv`):

| Column | Description |
|--------|-------------|
| `hmm` | HMM family name |
| `tip` | Protein identifier (`genome\|protein`) |
| `genome` | Genome name |
| `protein` | Protein id |
| `PC1`, `PC2`, `PC3` | PCA coordinates |

**Metadata** (`embeddings/<HMM>.pca.meta.json`):

```json
{
    "hmm": "CoxA",
    "backend": "esm",
    "model": "esm2_t33_650M_UR50D",
    "pca_components": 3,
    "explained_variance_ratio": [0.412, 0.183, 0.094],
    "n_sequences": 247,
    "vector_dim": 1280
}
```

The `explained_variance_ratio` tells you how much of the total embedding variance is captured by each PC. In the example above, PC1 + PC2 + PC3 explain 68.9% of the total variance.

### UMAP (Uniform Manifold Approximation and Projection)

```python
import umap
reducer = umap.UMAP(n_components=2, random_state=42)
U = reducer.fit_transform(X)   # X: (n_sequences, 1280), U: (n_sequences, 2)
```

UMAP works differently from PCA:
1. Constructs a **fuzzy topological representation** of the high-dimensional data (a k-nearest-neighbor graph)
2. Optimizes a low-dimensional representation that preserves the topology
3. Based on Riemannian geometry and algebraic topology (manifold hypothesis)

**UMAP advantages over PCA**:
- Preserves **local neighborhood structure** better (sequences that are functionally similar cluster together)
- Non-linear, so it can capture complex functional "islands" or continuous gradients
- Generally produces more interpretable 2D plots than the first 2 PCA axes

**Output** (`embeddings/<HMM>.umap.tsv`):

| Column | Description |
|--------|-------------|
| `hmm` | HMM family name |
| `tip` | Protein identifier |
| `genome` | Genome name |
| `protein` | Protein id |
| `UMAP1` | First UMAP coordinate |
| `UMAP2` | Second UMAP coordinate |

---

## Clade Dispersion Analysis

When a `clades_tsv` is provided (via `post.clades_tsv`), PhyloFoundry computes **dispersion** metrics for each user-defined clade in PCA space:

```python
centroid = M.mean(axis=0)              # centroid in PCA space
d = np.sqrt(((M - centroid)**2).sum(axis=1))  # Euclidean distances to centroid
```

**Output** (`embeddings/<HMM>.dispersion.tsv`):

| Column | Description |
|--------|-------------|
| `hmm` | HMM family |
| `clade` | Clade name (from clades_tsv) |
| `n` | Number of sequences in clade |
| `mean_dist_to_centroid` | Mean distance from centroid |
| `median_dist_to_centroid` | Median distance from centroid |

### Ecological Interpretation

- **Low dispersion** (tightly clustered in embedding space) → Functionally homogeneous group — all proteins in this clade have very similar functions
- **High dispersion** (spread in embedding space) → Functionally diverse group — proteins vary substantially in their functional properties
- **Comparing dispersion across clades** → Identifies clades that have diversified functionally vs. those under strong purifying selection

This metric can be used to quantify **functional specialization** — for example, whether a protein family in aerobic organisms has converged to a narrower functional space than the same family in anaerobes.

---

## Hardware Considerations

| Setup | Speed | Notes |
|-------|-------|-------|
| NVIDIA A100 80GB | Very fast | Can handle large batches |
| NVIDIA V100 32GB | Fast | Common HPC GPU |
| NVIDIA RTX 3090 24GB | Good | Consumer GPU |
| CPU only | Slow | 10-50x slower than GPU |

**Batch size tuning**: If you encounter CUDA out-of-memory errors, reduce `embeddings.batch_size` (default: 8). For very long proteins (>1000 aa), `batch_size: 1` may be needed.

**Sequence length limit**: ESM2 was trained on sequences up to 1022 amino acids. Very long sequences will be truncated by the tokenizer. Consider running separately for very long sequences.

---

## Example Use Case: Interpreting CoxA Embeddings

Imagine running PhyloFoundry on **cytochrome c oxidase subunit A (CoxA)** across diverse Asgard archaeal genomes. The UMAP plot might reveal:

- A tight cluster of canonical **high-oxygen affinity (caa₃-type)** oxidases
- A separate cluster of **low-oxygen affinity (cbb₃-type)** variants  
- A dispersed "intermediate" region containing **mixed functional types** or **recently diverged paralogs**

Without embeddings, you'd need explicit functional annotation or active site profiling to identify these groups. With ESM2 embeddings, the functional diversity is immediately apparent from the geometric structure of the point cloud.

---

## HDBSCAN Clustering

PhyloFoundry automatically clusters the raw embedding vectors using **HDBSCAN** (Hierarchical Density-Based Spatial Clustering of Applications with Noise). Unlike k-means, HDBSCAN does not require specifying the number of clusters in advance — it discovers them from the data density.

### Configuration

| Key | Default | Description |
|-----|---------|-------------|
| `embeddings.cluster_embeddings` | `true` | Enable/disable HDBSCAN clustering |
| `embeddings.hdbscan_min_cluster_size` | `5` | Minimum number of points to form a cluster |

### How It Works

```python
from sklearn.cluster import HDBSCAN
clusterer = HDBSCAN(min_cluster_size=5)
labels = clusterer.fit_predict(X)  # X: (n_sequences, 1280)
```

Points assigned label `-1` are classified as **noise** (not belonging to any cluster).

### Output: `summary/clade_assignment.tsv`

All cluster assignments across all HMMs are combined into a single TSV:

| Column | Description |
|--------|-------------|
| `hmm` | HMM family name |
| `protein` | Protein identifier |
| `genome` | Source genome |
| `cluster_id` | HDBSCAN cluster ID (-1 = noise) |
| `taxonomy` | GTDB taxonomy (if available) |

This file enables downstream analysis of which functional clusters span which taxonomic groups, and can serve as an automated alternative to manually defining the `clades_tsv`.

### Cluster-Colored UMAP Plot

The file `embeddings/<HMM>.umap.clustered.png` shows the UMAP projection with points colored by HDBSCAN cluster assignment. Noise points are colored light grey.

### UMAP Scatter Plot

The file `embeddings/<HMM>.umap.png` shows the UMAP projection colored by user-provided clades (from `clades_tsv`) if available, or plain blue otherwise.

Both plots are saved at 200 DPI resolution.

---

## Combined Ancestral + Modern Embedding

After phylogenetic tree inference and ASR parsing (see [Step 10 & 11](Step-ASR-and-Motifs)), PhyloFoundry can embed **reconstructed ancestral sequences alongside modern proteins** in a single UMAP space. This reveals evolutionary trajectories in embedding space.

### How It Works

1. **Collects all modern sequences** from per-HMM FASTAs
2. **Adds ancestral sequences** (from `fasta_per_hmm/<HMM>.ancestral_nodes.fasta`) with an `ANC|` prefix
3. **Embeds the combined set** through ESM-2 using the same backend and model as the per-HMM embeddings
4. **Runs UMAP and HDBSCAN** on the combined embedding matrix

### UMAP Marker Distinction

The combined UMAP plot uses distinct markers to differentiate sequence types:

| Marker | Shape | Color (unclustered) | Description |
|--------|-------|-------------------|-------------|
| ● (circle, no edge) | Modern | Steel blue | Extant protein sequences from input proteomes |
| ▲ (triangle, black edge) | Ancestral | Firebrick red | Reconstructed sequences from internal tree nodes |

When HDBSCAN clustering is enabled, both marker types are colored by cluster assignment. Noise points (-1) are shown in light grey.

### Output Files

| File | Description |
|------|-------------|
| `embeddings/combined_with_ancestors.embeddings.npy` | Raw embedding matrix (modern + ancestral) |
| `embeddings/combined_with_ancestors.umap.png` | UMAP scatter with modern/ancestral markers |
| `embeddings/combined_with_ancestors.umap.clustered.png` | UMAP colored by HDBSCAN cluster |
| `summary/clade_assignment.tsv` | Updated with combined entries (includes `type: modern/ancestral`) |

### Ecological Interpretation

- **Ancestral sequences clustering with a modern clade**: The ancestral protein already had that clade's functional profile
- **Ancestral sequences between modern clades**: The ancestor was a "generalist" that later specialized
- **Ancestral sequences forming their own cluster**: The ancestral function has no modern equivalent (function was lost or replaced)
- **Trajectory from ancestral → modern**: Visualizes the evolutionary path through functional space

