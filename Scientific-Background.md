# Scientific Background

This page provides the theoretical foundation for the methods used in PhyloFoundry. Understanding these concepts will help you make informed decisions about pipeline parameters and interpret outputs correctly.

---

## 1. Profile Hidden Markov Models (pHMMs)

### What is a Profile HMM?

A **Profile Hidden Markov Model (pHMM)** is a probabilistic graphical model that represents the consensus architecture of a protein family alignment. Unlike simple consensus sequences or position-specific scoring matrices (PSSMs), a pHMM captures:

- **Position-specific residue frequencies** — the emission probability of each amino acid at each aligned (match) position
- **Position-specific gap penalties** — insertion and deletion transition probabilities at each position
- **Match, Insert, and Delete states** — a Markov chain that models the evolutionary variability of a family through a left-to-right architecture

> **Citation**: Krogh A, Brown M, Mian IS, Sjölander K, Haussler D (1994). Hidden Markov models in computational biology: Applications to protein modeling. *Journal of Molecular Biology*, 235(5): 1501–1531. doi:[10.1006/jmbi.1994.1104](https://doi.org/10.1006/jmbi.1994.1104)

### The Plan7 Architecture

HMMER3's pHMMs use the **Plan7** architecture, consisting of:

```
                ┌─────────────────────────────────────────────────┐
                │            Profile Model (L positions)          │
                │                                                 │
    BEGIN─►M₁→M₂→ ··· →M_L → END                                │
             │↘  │↘          ↗│                                   │
    N─►      I₁  I₂  ···  I_L                                    │
             │↗  │↗          ↘│                                   │
             D₁→D₂→ ··· →D_L                                     │
                │                                                 │
                └─────────────────────────────────────────────────┘
```

At each position *k*:
- **M_k** (Match state): emits an amino acid according to position-specific emission probability `e_M(k, a)`
- **I_k** (Insert state): emits amino acids according to a position-specific insertion emission distribution
- **D_k** (Delete state): a "silent" state that emits nothing (represents gaps in the target sequence)

Transition probabilities between states encode the expected pattern of insertions and deletions at each position. Highly conserved core regions have low deletion probabilities; variable loops have high insertion/deletion probabilities.

### Scoring: The Forward and Viterbi Algorithms

Given a sequence **x** of length *n* and a profile HMM **M** of length *L*, HMMER computes:

**Viterbi score** — the log-odds of the single most probable path:

$$
V = \log_2 \frac{P(\mathbf{x} | \text{best path through } M)}{P(\mathbf{x} | \text{null model})}
$$

**Forward score** — the total probability integrated over all paths:

$$
F = \log_2 \frac{\sum_{\text{all paths } \pi} P(\mathbf{x}, \pi | M)}{P(\mathbf{x} | \text{null model})}
$$

The **null model** is a position-independent random sequence model with amino acid frequencies estimated from the Swiss-Prot database. Scores are reported in **bits** (log base 2).

### HMMER3: The Standard Implementation

[HMMER](http://hmmer.org/) is the canonical software for pHMM construction and searching. Key HMMER3 statistics:

| Statistic | Meaning |
|-----------|---------|
| **Bitscore** | Log-odds score comparing the probability of the sequence given the model vs. a null random sequence model. Higher = better match. |
| **E-value** | Expected number of false positives with this score or better in a database of a given size. Accounts for multiple testing via extreme value distribution (Gumbel or exponential). |
| **Coverage** | Fraction of the query that aligns to the model. Low coverage may indicate domain fragments. |
| **Domain score** | Bitscore for a specific domain hit, as opposed to full-sequence score. PhyloFoundry uses domain-level hits from `--domtblout`. |

> **Citation**: Eddy SR (2011). Accelerated profile HMM searches. *PLoS Computational Biology*, 7(10): e1002195. doi:[10.1371/journal.pcbi.1002195](https://doi.org/10.1371/journal.pcbi.1002195)

### The HMMER3 Pipeline Filter

HMMER3 speeds up homology search by implementing a tiered acceleration pipeline:

1. **SSV (Single Segment Viterbi)**: Ultra-fast pre-filter operating on MSV (Multiple ungapped Segment Viterbi) diagonal scores. Eliminates >99% of non-homologous sequences.
2. **Viterbi filter**: Full Viterbi algorithm with gapped alignment. Eliminates most remaining false positives.
3. **Forward filter**: Full Forward algorithm (summing over all alignments). Remaining candidates are reported.

This achieves speeds approaching BLAST while maintaining the superior sensitivity of profile HMMs for detecting remote homologs at 10–20% sequence identity.

> **Citation**: Eddy SR (2008). A probabilistic model of local sequence alignment that simplifies statistical significance estimation. *PLoS Computational Biology*, 4(5): e1000069. doi:[10.1371/journal.pcbi.1000069](https://doi.org/10.1371/journal.pcbi.1000069)

---

## 2. Competitive HMM Assignment

### The Core Problem

In a database with many HMMs, proteins often match **multiple profiles**:
- A protein may contain two different functional domains
- Paralogs within a gene family may match multiple related HMMs
- Multi-domain proteins may span two functional categories

Naively accepting all hits leads to **double-counting** and ambiguous assignments. For phylogenomics, we typically need **one definitive functional assignment per protein**.

### PhyloFoundry's Dual-Search Strategy

PhyloFoundry runs two complementary searches:

#### `hmmscan` (Proteins → Profiles)
- Each proteome file is used as the **query**
- The concatenated HMM database is the **target**
- Coverage is calculated relative to the **query protein length**
- Best for detecting which *profile* best explains a given protein

#### `hmmsearch` (Profiles → Proteins)
- Each HMM profile is used as the **query**
- The concatenated proteome database is the **target**
- Coverage is calculated relative to the **target protein length**
- Best for finding all proteins that match a given profile, especially for detecting rare genes

The combination of both approaches maximizes sensitivity — `hmmsearch` is better at finding **rare genes** in genomes where a protein present at low abundance may be missed by the per-genome `hmmscan`, while `hmmscan` is better at resolving **multi-domain proteins** by simultaneously considering all profiles.

### The Competitive Resolution Algorithm

For each protein in each genome, PhyloFoundry selects the **single best HMM match** using this logic:

```
For each (genome, protein) pair:
    1. Collect all HMM hits passing E-value/coverage/bitscore thresholds
    2. Sort hits by bitscore (descending)
    3. Select the hit with the highest bitscore as the "winner"
    4. Compute delta_bitscore = winner_score - second_best_score
       (delta = winner_score if only one hit)
```

The `delta_bitscore` field in `best_hits.competitive.tsv` is a **confidence metric**: a high delta means the winning HMM is clearly the best assignment; a low delta means there is ambiguity between two profiles.

This approach follows the logic used in tools like MetaCyc pathway annotation and competitive PhyEco marker gene detection (Wu and Eisen, 2008).

> **Citation**: Wu M, Eisen JA (2008). A simple, fast, and accurate method of phylogenomic inference. *Genome Biology*, 9(10): R151. doi:[10.1186/gb-2008-9-10-r151](https://doi.org/10.1186/gb-2008-9-10-r151)

---

## 3. Multiple Sequence Alignment (MSA)

### Why Alignment is Required for Phylogenetics

Phylogenetic tree inference requires knowing which residues are **homologous** across sequences — i.e., which positions share common ancestry. A multiple sequence alignment establishes this correspondence by introducing gaps to align equivalent residues. The quality of downstream phylogenetic inference is **strictly limited** by the quality of the input alignment.

### MAFFT: Multiple Alignment Strategies

[MAFFT](https://mafft.cbrc.jp/) implements several alignment strategies with different speed/accuracy tradeoffs:

| Mode | Algorithm | Use Case | Complexity |
|------|-----------|----------|------------|
| `--auto` | Heuristic selection | General purpose | O(n log n) |
| `--fftns` | FFT-based progressive alignment | Speed priority, large datasets | O(n log n) |
| `--fftnsi` | FFT-NS-i (iterative refinement) | Large datasets with iterations | O(n²) |
| `--ginsi` | G-INS-i (global pairs) | Globally alignable sequences | O(n²) |
| `--linsi` | L-INS-i (local pairs) | Sequences with locally conserved domains | O(n²) |
| `--einsi` | E-INS-i (generalized affine gap) | Sequences with multiple conserved motifs and long gaps | O(n²) |

The core mathematical principle behind MAFFT's FFT-NS methods is the use of **Fast Fourier Transform** to rapidly identify homologous regions. The pairwise similarity between two sequences is approximated by converting amino acid sequences into numerical vectors and computing their cross-correlation spectrum in Fourier space, identifying blocks of local similarity without full dynamic programming.

> **Citation**: Katoh K, Misawa K, Kuma K, Miyata T (2002). MAFFT: a novel method for rapid multiple sequence alignment based on fast Fourier transform. *Nucleic Acids Research*, 30(14): 3059–3066. doi:[10.1093/nar/gkf436](https://doi.org/10.1093/nar/gkf436)

> **Citation**: Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Molecular Biology and Evolution*, 30(4): 772–780. doi:[10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)

### hmmalign: Profile-Guided Alignment

PhyloFoundry also supports **profile-guided alignment** via `hmmalign`. Instead of finding a de novo multiple alignment, `hmmalign` aligns each sequence to the **reference HMM profile**, placing gaps according to the model's architecture. This approach:

- Is faster than MAFFT for very large datasets
- Produces alignments that are **anchored to conserved model positions**
- Can be more appropriate when you have a trusted reference alignment
- Does NOT require all sequences to be globally alignable

The Stockholm format output from `hmmalign` is then converted to aligned FASTA (`.afa`) using `esl-reformat`.

---

## 4. Alignment Trimming

### The Problem with Gappy Alignment Columns

Raw MSAs often contain columns with many gaps due to:
- Sequences that are poorly alignable at the termini
- Lineage-specific insertions
- Low-confidence alignment regions

These gappy columns add noise to phylogenetic inference and can cause substitution model parameters to be poorly estimated.

### ClipKit: Smart Alignment Trimming

[ClipKit](https://jlsteenwyk.com/ClipKit/) uses **parsimony-informative site (PIS) retention** to trim alignments. Unlike older tools (TrimAl, Gblocks) that use gap thresholds, ClipKit by default uses the `smart-gap` mode which:

1. Calculates the **gap score** for each column: proportion of sequences with gaps
2. Uses parsimony-informativeness: retains columns where at least two characters appear at least twice
3. Retains columns that are parsimony-informative **regardless of gap content**

The key insight is that even gappy columns can be phylogenetically informative if the gap pattern itself reflects shared evolutionary history. ClipKit's default behavior is generally superior for divergent sequence datasets.

> **Citation**: Steenwyk JL, Buida TJ, Li Y, Shen X-X, Rokas A (2020). ClipKIT: A multiple sequence alignment trimming software for accurate phylogenomic inference. *PLoS Biology*, 18(12): e3001007. doi:[10.1371/journal.pbio.3001007](https://doi.org/10.1371/journal.pbio.3001007)

---

## 5. Maximum Likelihood Phylogenetics

### Substitution Models

Phylogenetic inference under **Maximum Likelihood (ML)** requires a parametric model of how amino acids change over evolutionary time. The likelihood of a tree **T** with branch lengths **b** and model parameters **θ** given data **D** (the MSA) is:

$$
L(T, \mathbf{b}, \theta) = P(D \mid T, \mathbf{b}, \theta) = \prod_{i=1}^{L_{\text{aln}}} P(D_i \mid T, \mathbf{b}, \theta)
$$

where the product is over alignment columns (sites), assuming sites evolve independently and identically (up to rate variation).

For proteins, common empirical substitution matrices include:

| Model | Description |
|-------|-------------|
| **LG** | Le-Gascuel (2008), derived from a large Pfam alignment database. Often best-fit for diverse protein families. |
| **WAG** | Whelan-Goldman (2001), derived from globular proteins. |
| **JTT** | Jones-Taylor-Thornton (1992), one of the earliest empirical models. |
| **+G** | Gamma-distributed rate variation across sites, with shape parameter α. Allows some positions to evolve faster/slower. |
| **+I** | Proportion of invariant sites. Sites that are highly conserved never change. |
| **+F** | Empirical amino acid frequencies from the alignment (rather than model-derived). |
| **+R** | Free-rate model: discrete rates for multiple rate categories without gamma assumption. |

> **Citation**: Le SQ, Gascuel O (2008). An improved general amino acid replacement matrix. *Molecular Biology and Evolution*, 25(7): 1307–1320. doi:[10.1093/molbev/msn067](https://doi.org/10.1093/molbev/msn067)

### IQ-TREE ModelFinder

PhyloFoundry uses [IQ-TREE](http://www.iqtree.org/) with the `-m MFP` flag, invoking **ModelFinder Plus**. ModelFinder evaluates candidate substitution models using the **Bayesian Information Criterion (BIC)**:

$$
\text{BIC} = -2 \ln(L) + k \ln(n)
$$

where *L* is the maximum likelihood, *k* is the number of free parameters, and *n* is the number of alignment columns. BIC penalizes model complexity — a model must improve the likelihood enough to justify its additional parameters. The model with the **lowest BIC** is selected.

> **Citation**: Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nature Methods*, 14(6): 587–589. doi:[10.1038/nmeth.4285](https://doi.org/10.1038/nmeth.4285)

### IQ-TREE Tree Search

IQ-TREE implements the **stochastic perturbation NNI** search algorithm:
1. Starts from a BioNJ (neighbor-joining) or random tree
2. Uses **NNI (nearest-neighbor interchange)** moves for local topology optimization
3. Applies **random perturbation** to escape local optima (a fraction of NNI moves are applied randomly)
4. Applies **SPR (Subtree Pruning and Regrafting)** moves for global topology changes
5. Multiple independent runs are compared to find the global optimum

> **Citation**: Nguyen L-T, Schmidt HA, von Haeseler A, Minh BQ (2015). IQ-TREE: A fast and effective stochastic algorithm for estimating maximum-likelihood phylogenies. *Molecular Biology and Evolution*, 32(1): 268–274. doi:[10.1093/molbev/msu300](https://doi.org/10.1093/molbev/msu300)

> **Citation**: Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, von Haeseler A, Lanfear R (2020). IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era. *Molecular Biology and Evolution*, 37(5): 1530–1534. doi:[10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)

### Bootstrap Support

By default, PhyloFoundry runs **1000 ultrafast bootstraps** (`-B 1000`). IQ-TREE's ultrafast bootstrap (UFBoot2):

- Is 10–40× faster than standard Felsenstein bootstrap
- Uses a resampling approach where bootstrap trees are generated by resampling alignment columns with replacement
- Corrects for the overconfidence bias of the original UFBoot algorithm by adding a stochastic NNI perturbation
- Values ≥95 are generally considered well-supported (vs. ≥70 for standard bootstrap)

> **Citation**: Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS (2018). UFBoot2: Improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution*, 35(2): 518–522. doi:[10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)

### Ancestral Sequence Reconstruction (ASR)

When `no_asr: false` (the default), IQ-TREE also reconstructs ancestral sequences at internal nodes using the **Empirical Bayes** method. For each internal node *v* and each alignment site *i*, the marginal posterior probability of ancestral state *a* is:

$$
P(x_v^{(i)} = a \mid D, T, \theta) \propto P(D_{\text{subtree}(v)} \mid x_v^{(i)} = a) \cdot P(D_{\text{rest}} \mid x_v^{(i)} = a)
$$

The most probable state at each position is taken as the point estimate of the ancestral sequence.

> **Citation**: Pauling L, Zuckerkandl E (1963). Chemical paleogenetics: Molecular "restoration studies" of extinct forms of life. *Acta Chemica Scandinavica*, 17(suppl): 9–16.

> **Citation**: Yang Z, Kumar S, Nei M (1995). A new method of inference of ancestral nucleotide and amino acid sequences. *Genetics*, 141(4): 1641–1650.

---

## 6. Protein Language Models (ESM-2)

### What is a Protein Language Model?

**Protein Language Models (pLMs)** are large neural networks trained on billions of protein sequences using **self-supervised learning** (similar to how GPT models are trained on text). The most widely used family for computational biology is **ESM (Evolutionary Scale Modeling)** from Meta AI Research (formerly Facebook AI Research).

### ESM-2 Architecture

ESM-2 uses a **transformer encoder** architecture:
- **Input**: Protein sequence tokenized as amino acid tokens plus special BOS/EOS tokens
- **Positional encoding**: Rotary position embedding (RoPE), which injects position information directly into the attention computation
- **Attention layers**: Multi-head self-attention captures relationships between all pairs of positions
- **Output**: Per-position **embedding vectors** (hidden states) from any layer

The default model in PhyloFoundry is `esm2_t33_650M_UR50D`:
- **t33**: 33 transformer layers
- **650M**: 650 million parameters
- **UR50D**: Trained on UniRef50 database (clustered at 50% identity), database version D
- **Embedding dimension**: 1280 per residue

> **Citation**: Lin Z, Akin H, Rao R, Hie B, Zhu Z, Lu W, Smedt N, Verkuil R, Kabeli O, Shmueli Y, dos Santos Costa A, Fazel-Zarandi M, Sercu T, Candido S, Rives A (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, 379(6637): 1123–1130. doi:[10.1126/science.ade2574](https://doi.org/10.1126/science.ade2574)

### How Embeddings Are Generated

For each protein sequence:
1. The sequence is tokenized (each amino acid → integer token)
2. Tokens are passed through all 33 transformer layers
3. The **representation layer** (by default, the last layer) produces a **(length, 1280)** matrix of per-residue embeddings
4. **Mean pooling** averages across all residue positions (excluding BOS/EOS tokens and padding), producing a single **1280-dimensional vector** per protein

### Why Embeddings Capture Function

Proteins with similar **structure** or **function** will have similar ESM-2 embeddings, even if their sequences have diverged significantly. This is because:
- The model learned from evolutionary co-variation patterns across >250 million sequences
- Conserved structural/functional constraints impose regularities in sequence space that the model captures
- Unlike alignment-based distances, embeddings don't require sequences to be globally similar

> **Citation**: Rives A, Meier J, Sercu T, Goyal S, Lin Z, Liu J, Guo D, Ott M, Zitnick CL, Ma J, Fergus R (2021). Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. *Proceedings of the National Academy of Sciences*, 118(15): e2016239118. doi:[10.1073/pnas.2016239118](https://doi.org/10.1073/pnas.2016239118)

### Dimensionality Reduction

Since 1280-dimensional vectors are impossible to visualize, PhyloFoundry applies two dimensionality reduction methods:

#### Principal Component Analysis (PCA)

PCA finds orthogonal linear projections that maximize explained variance. Given an *n × d* embedding matrix **X**, PCA solves:

$$
\mathbf{Z} = \mathbf{X} \mathbf{W}_k \quad \text{where } \mathbf{W}_k = [\mathbf{w}_1, \ldots, \mathbf{w}_k]
$$

and each **w_j** maximizes variance subject to orthogonality constraints. Equivalently, the columns of **W_k** are the top-*k* eigenvectors of the covariance matrix **X**ᵀ**X**.

> **Citation**: Jolliffe IT (2002). *Principal Component Analysis*, 2nd ed. Springer. ISBN 978-0-387-95442-4.

#### UMAP (Uniform Manifold Approximation and Projection)

UMAP is a **non-linear** dimensionality reduction technique based on Riemannian geometry and algebraic topology. It operates in two phases:

1. **Construct a fuzzy topological representation**: Build a weighted *k*-nearest-neighbor graph in high-dimensional space. Edge weights are:

$$
w_{ij} = \exp\left(-\frac{d(\mathbf{x}_i, \mathbf{x}_j) - \rho_i}{\sigma_i}\right)
$$

where *ρ_i* is the distance to the nearest neighbor of *x_i*, and *σ_i* is calibrated to match a target effective number of neighbors (the `n_neighbors` parameter).

2. **Optimize a low-dimensional layout**: Minimize the cross-entropy between the high-dimensional fuzzy set and a low-dimensional representation using stochastic gradient descent.

UMAP preserves **local neighborhood structure** better than t-SNE and also preserves more **global structure** (inter-cluster distances are more meaningful).

> **Citation**: McInnes L, Healy J, Melville J (2018). UMAP: Uniform Manifold Approximation and Projection for dimension reduction. *arXiv*:1802.03426. doi:[10.48550/arXiv.1802.03426](https://doi.org/10.48550/arXiv.1802.03426)

---

## 7. HDBSCAN Clustering

### Theory

**HDBSCAN (Hierarchical Density-Based Spatial Clustering of Applications with Noise)** is an extension of DBSCAN that does not require the user to specify a fixed density threshold (ε). Instead, it constructs a **cluster hierarchy** over all density levels and extracts the most stable clusters.

#### Algorithm Steps:

1. **Compute core distances**: For each point *x*, the core distance at a given `min_samples` is the distance to the `min_samples`-th nearest neighbor.

2. **Build the mutual reachability graph**: Edge weights are:

$$
d_{\text{mreach}}(x_i, x_j) = \max(\text{core}(x_i), \text{core}(x_j), d(x_i, x_j))
$$

3. **Construct minimum spanning tree (MST)** of the mutual reachability graph.

4. **Build the cluster hierarchy**: Process MST edges in increasing distance order, creating a dendrogram.

5. **Extract flat clusters**: Use the **excess of mass** method to select the most persistent clusters from the hierarchy. Clusters that exist over a large range of densities are preferred over transient ones.

Points not assigned to any cluster are labeled as **noise** (cluster ID = −1).

The key parameter is `min_cluster_size` (default: 5 in PhyloFoundry), which controls the minimum number of points that must be in a dense region to be considered a cluster.

> **Citation**: Campello RJGB, Moulavi D, Sander J (2013). Density-Based Clustering Based on Hierarchical Density Estimates. In: *Advances in Knowledge Discovery and Data Mining (PAKDD)*. Lecture Notes in Computer Science, vol 7819. Springer. doi:[10.1007/978-3-642-37456-2_14](https://doi.org/10.1007/978-3-642-37456-2_14)

> **Citation**: McInnes L, Healy J, Astels S (2017). hdbscan: Hierarchical density based clustering. *The Journal of Open Source Software*, 2(11): 205. doi:[10.21105/joss.00205](https://doi.org/10.21105/joss.00205)

---

## 8. Sequence Conservation Analysis

### Shannon Entropy and Inverse Conservation

For each column *i* in a multiple sequence alignment, PhyloFoundry (via scikit-bio) computes **inverse Shannon uncertainty** as a conservation score:

$$
\text{Conservation}(i) = 1 - H(i)
$$

$$
H(i) = -\sum_{a \in \mathcal{A}} p(a) \cdot \log_2 p(a)
$$

where `p(a)` is the frequency of amino acid `a` at position `i` (gaps excluded), and *𝒜* is the standard 20 amino acid alphabet. Conservation values range from 0 (maximum entropy, no conservation) to 1 (perfectly conserved position).

This is analogous to what the [ConSurf server](https://consurf.tau.ac.il/) computes, but applied directly to the aligned dataset rather than an evolutionary model.

> **Citation**: Ashkenazy H, et al. (2016). ConSurf 2016: An improved methodology to estimate and visualize evolutionary conservation in macromolecules. *Nucleic Acids Research*, 44(W1): W344–W350. doi:[10.1093/nar/gkw408](https://doi.org/10.1093/nar/gkw408)

### KL Divergence Between Clades

**Kullback-Leibler (KL) divergence** measures how much one probability distribution differs from another. Applied to alignment columns:

$$
D_{\text{KL}}(P \| Q) = \sum_{a \in \mathcal{A}} P(a) \cdot \log_2 \frac{P(a)}{Q(a)}
$$

where **P** and **Q** are amino acid frequency distributions from two different clades at the same alignment position. A pseudocount of `1e-6` is added to avoid division by zero.

KL divergence is **asymmetric**: `KL(P||Q) ≠ KL(Q||P)`. High KL at a position indicates substantial amino acid distribution difference between clades — a signature of adaptive change, substrate specificity divergence, or co-evolutionary compensation.

> **Citation**: Kullback S, Leibler RA (1951). On information and sufficiency. *The Annals of Mathematical Statistics*, 22(1): 79–86. doi:[10.1214/aoms/1177729694](https://doi.org/10.1214/aoms/1177729694)

---

## 9. Codon Analysis and Molecular Evolution

### Why Codon-Level Analysis?

The **dN/dS ratio** (also called **ω**, omega) compares rates of nonsynonymous to synonymous substitution:

$$
\omega = \frac{d_N}{d_S}
$$

| ω = dN/dS | Interpretation |
|-----------|----------------|
| ω < 1 | **Purifying selection** — constraint against amino acid changes (function is conserved) |
| ω = 1 | **Neutral evolution** — amino acid changes accumulate randomly |
| ω > 1 | **Positive selection** — amino acid changes are favored (adaptation) |

### PAL2NAL: Generating Codon Alignments

[PAL2NAL](http://www.bork.embl.de/pal2nal/) maps each amino acid in the protein alignment back to its corresponding codon, producing a nucleotide alignment with the **same gap structure** as the protein alignment. This ensures that comparisons are made between truly homologous codon positions.

> **Citation**: Suyama M, Torrents D, Bork P (2006). PAL2NAL: robust conversion of protein sequence alignments into the corresponding codon alignments. *Nucleic Acids Research*, 34(Web Server issue): W609–W612. doi:[10.1093/nar/gkl315](https://doi.org/10.1093/nar/gkl315)

---

## 10. HyPhy Selection Tests

[HyPhy (Hypothesis testing using Phylogenies)](http://www.hyphy.org/) is a software package for evolutionary hypothesis testing on phylogenetic trees. PhyloFoundry supports three main tests:

### RELAX — Detecting Relaxed/Intensified Selection

RELAX fits a codon substitution model where the ω distribution on "test" branches is a **power-scaling** of the "reference" distribution:

$$
\omega_{\text{test}} = \omega_{\text{reference}}^k
$$

- **k < 1**: Selection **relaxed** (fitness constraints loosened)
- **k > 1**: Selection **intensified** (constraints tightened)
- **k = 1**: Null hypothesis (same strength)

Significance is assessed via a likelihood-ratio test (LRT).

> **Citation**: Wertheim JO, Murrell B, Smith MD, Kosakovsky Pond SL, Scheffler K (2015). RELAX: Detecting relaxed selection in a phylogenetic framework. *Molecular Biology and Evolution*, 32(3): 820–832. doi:[10.1093/molbev/msu400](https://doi.org/10.1093/molbev/msu400)

### aBSREL — Adaptive Branch-Site Random Effects

aBSREL tests for **episodic positive selection** on individual branches. For each branch, it adaptively determines the optimal number of ω rate categories and tests whether any sites evolved with ω > 1. P-values are corrected via **Holm-Bonferroni** step-down procedure.

> **Citation**: Smith MD, Wertheim JO, Weaver S, Murrell B, Scheffler K, Kosakovsky Pond SL (2015). Less is more: an adaptive branch-site random effects model for efficient detection of episodic diversifying selection. *Molecular Biology and Evolution*, 32(5): 1342–1353. doi:[10.1093/molbev/msv022](https://doi.org/10.1093/molbev/msv022)

### MEME — Mixed Effects Model of Evolution

MEME tests for **site-specific episodic positive selection** — individual codon positions that experienced positive selection on a **subset of lineages**. It is the finest-grained test, detecting selection even when most branches show purifying selection at that site.

> **Citation**: Murrell B, Wertheim JO, Moola S, Weighill T, Scheffler K, Kosakovsky Pond SL (2012). Detecting individual sites subject to episodic diversifying selection. *PLoS Genetics*, 8(7): e1002764. doi:[10.1371/journal.pgen.1002764](https://doi.org/10.1371/journal.pgen.1002764)

> **HyPhy Platform Citation**: Kosakovsky Pond SL, Poon AFY, Velazquez R, et al. (2020). HyPhy 2.5 — A Customizable Platform for Evolutionary Hypothesis Testing Using Phylogenies. *Molecular Biology and Evolution*, 37(1): 295–299. doi:[10.1093/molbev/msz197](https://doi.org/10.1093/molbev/msz197)

---

## 11. Gene Synteny

### What is Synteny?

**Synteny** (from Greek *synteny* = "on the same thread") refers to the conservation of gene order and co-localization on chromosomes/contigs across different species. At the gene neighborhood scale (microsynteny):

- Genes in the same metabolic pathway are often encoded in **operons** (Bacteria) or **gene clusters** (Archaea)
- **Co-occurrence of genes** in neighborhoods across diverse genomes supports functional linkage
- **Disruption of synteny** may indicate genomic rearrangement, horizontal gene transfer, or functional divergence

### Visualization

PhyloFoundry uses **clinker** for interactive HTML synteny visualizations. Clinker dynamically identifies homologous gene clusters across multiple loci and renders them with color-coded homology links.

> **Citation**: Gilchrist CLM, Chooi Y-H (2021). clinker & clustermap.js: automatic generation of gene cluster comparison figures. *Bioinformatics*, 37(16): 2473–2475. doi:[10.1093/bioinformatics/btab007](https://doi.org/10.1093/bioinformatics/btab007)

For some configurations, **pyGenomeViz** is used for programmatic genome visualization with integrated MMseqs2-based homology search:

> **Citation**: Shimoyama Y (2022). pyGenomeViz: A genome visualization python package for comparative genomics. GitHub: [https://github.com/moshi4/pyGenomeViz](https://github.com/moshi4/pyGenomeViz)

---

## 12. Ancestral Sequence Reconstruction (ASR)

### Historical Context

Ancestral Sequence Reconstruction was first proposed by **Pauling and Zuckerkandl (1963)** as a way to infer the amino acid sequences of proteins that existed in extinct ancestral organisms. Modern implementations use **maximum likelihood** or **Bayesian** methods to compute posterior probabilities for each amino acid at each alignment position at each internal node.

### Marginal vs. Joint Reconstruction

| Method | Description | Use Case |
|--------|-------------|----------|
| **Marginal** | Independently reconstructs each site at each node by computing the marginal posterior probability | Default in IQ-TREE. More robust to uncertainty. **Used by PhyloFoundry.** |
| **Joint** | Finds the single most probable set of ancestral sequences across all nodes simultaneously | Can give different results from marginal. More prone to model artifacts. |

### Confidence Assessment

The `.state` file from IQ-TREE reports the full posterior probability distribution at each site. Positions where the most probable state has posterior probability < 0.7 should be interpreted with caution — they may represent genuinely ambiguous reconstructions.

---

## 13. Transformer Attention as a Structural Probe

### Self-Attention in Protein Language Models

ESM-2 uses **multi-head self-attention**. For a sequence of length *L*, each attention head *h* in layer *l* computes an **L × L attention matrix**:

$$
A_{ij}^{(l,h)} = \text{softmax}\left(\frac{\mathbf{Q}_i^{(l,h)} \cdot \mathbf{K}_j^{(l,h)}}{\sqrt{d_k}}\right)
$$

where **Q**, **K**, **V** are query, key, and value projections of dimension *d_k*. ESM-2 (650M) has 33 layers × 20 heads = **660 attention matrices** per sequence.

### Biological Relevance of Attention Patterns

Research has demonstrated that attention patterns encode biologically meaningful information:

| Attention Pattern | Biological Correlate |
|-------------------|---------------------|
| **High column sum** (many residues attend to position *j*) | Position *j* is a structural/functional hub — catalytic residues, metal-binding sites, core hydrophobic residues |
| **Symmetric attention** (A[i,j] ≈ A[j,i]) | Residues *i* and *j* are in **3D structural contact** |
| **Long-range attention** (|i−j| > 12 with high weight) | Residues far in sequence but close in **tertiary structure** |
| **Layer-specific patterns** | Early layers capture local motifs; later layers encode long-range functional contacts |

> **Citation**: Rao R, Bhatt J, Hie B, Khare A, Ullman M, Snoek J, Lin Z, Tóth-Petróczy Á, Meier J, Fergus R, Rives A (2021). MSA Transformer. *Proceedings of the 38th International Conference on Machine Learning (ICML)*. PMLR 139:8844–8856.

> **Citation**: Vig J, Madani A, Varshney LR, Xiong C, Socher R, Rajani NF (2021). BERTology meets biology: Interpreting attention in protein language models. *ICLR 2021*. arXiv:2006.15222.

### High-Attention (HA) Site Calling

PhyloFoundry implements the HA scoring system from **Nayar, Tartici & Altman (2025)**, which collapses attention into per-residue "attention received" scores:

> **Citation**: Nayar G, Tartici A, Altman RB (2025). Paying attention to attention: High attention sites as indicators of protein family and function in language models. *PLoS Computational Biology*, 21(7): e1013424. doi:[10.1371/journal.pcbi.1013424](https://doi.org/10.1371/journal.pcbi.1013424)

Two methods are available:

#### Method 1: Middle-Third Aggregation (Default)

1. **Select layers**: By default, the **middle third** of transformer layers (layers 11–22 for 33-layer ESM-2).
2. **Compute attention received**: For each position *j* and layer *l*, sum how much attention *j* receives from all other positions:

$$
\text{AttentionReceived}^{(l)}_j = \sum_{h=1}^{H} \sum_{i=1}^{L} A_{ij}^{(l,h)}
$$

3. **Normalize per-layer**: L1-normalize each layer’s attention-received vector.
4. **Aggregate across layers**: Compute the **median** (or mean) of normalized vectors across the layer range.
5. **Call HA sites**: Select the top-*k* residues by score (percentile or top-k mode), with clamping between `min_sites` and `max_sites`.

#### Method 2: Layer of Convergence (LoC)

The LoC method finds the single transformer layer where attention converges to a bimodal distribution — a small set of highly-attended residues and a large background. For each layer:

1. **Normalize** the attention-received vector (using max or sum normalization)
2. **Sort** the normalized scores in descending order
3. **Fit a 2-segment piecewise-linear function** (PWLF) to the sorted scores:

$$
f(x) = \begin{cases}
m_1 x + b_1 & \text{if } x \leq x_{\text{break}} \\
m_2 x + b_2 & \text{if } x > x_{\text{break}}
\end{cases}
$$

4. **Compute the angle θ** between the two segments:

$$
\theta = \arctan\left(\frac{m_2 - m_1}{1 + m_1 \cdot m_2}\right)
$$

5. **Select the LoC layer** as the layer where |θ − θₜₐᵣᵍᵉₜ| is minimized (default target: 90°).
6. **Call HA sites**: All positions above the PWLF breakpoint (in rank order) are called as HA sites.

The LoC method adapts to each protein's complexity — simple proteins may converge earlier while multi-domain proteins converge later.

> **Citation**: Jekel CF, Venter G (2019). pwlf: A Python library for fitting 1D continuous piecewise linear functions. [https://github.com/cjekel/piecewise_linear_fit_py](https://github.com/cjekel/piecewise_linear_fit_py)

### HA-Enrichment and Candidate Residue Scoring in Motif Discovery

When HA is enabled alongside motif discovery, PhyloFoundry performs two complementary analyses:

**HA-Enrichment Analysis**:
1. Map ungapped HA positions to MSA columns
2. Compute per-column HA fraction in focal clade and reference
3. Score HA delta (focal − reference) and smooth with a sliding window
4. Call HA hubs: contiguous regions where smoothed HA delta exceeds a threshold
5. Apply Benjamini-Hochberg FDR correction
6. Report HA-enriched hubs with per-hub HA density, mean gap fraction, and significance

**Candidate Residue Scoring** (composite metric):
For each MSA column, compute a composite score integrating three signals:

$$
\text{score} = w_{\delta} \cdot \max(\Delta_{\text{HA}}, 0) + w_{\text{shift}} \cdot s_{\text{AA}} + w_{\text{JS}} \cdot \text{JSD}(P \| Q)
$$

where:
- Δₕₐ = fraction of focal clade with HA site at this column minus rest-of-tree fraction
- sₐₐ = amino acid shift strength (0 or max consensus fraction) when consensus AA differs between clades
- JSD = Jensen-Shannon divergence between focal and rest AA frequency distributions:

$$
\text{JSD}(P \| Q) = \frac{1}{2} \text{KL}(P \| M) + \frac{1}{2} \text{KL}(Q \| M), \quad M = \frac{1}{2}(P + Q)
$$

JSD is symmetric, bounded [0, 1], and always defined even with zero-mass amino acids via the mixture M.

### Motif Scoring with Attention

For known motifs (e.g., `HPEVY` at positions 380–384):
1. Extract attention from the last *N* layers (default: 4)
2. Average across all attention heads
3. Sum the **column** at motif positions: sum over all *i* of `A[i, motif_pos]`
4. This "column sum" quantifies how much the **rest of the protein looks at the motif**
5. Normalize by sequence length for cross-sequence comparability

### Caveats

- Attention weights are **not causal** — high attention does not prove functional importance, but is a strong correlate
- The relationship between attention and structure is best calibrated for **globular proteins** (the training data distribution)
- Results should be validated with structural analysis (e.g., AlphaFold + ChimeraX) and biochemical experiments

---

## 14. TreeCluster: Tree-Based Clade Detection

PhyloFoundry integrates **TreeCluster** for automatic clade detection from phylogenetic trees. TreeCluster identifies clusters of tips in a tree based on a distance threshold.

### Algorithm

Given a rooted tree *T* and a distance threshold *t*, TreeCluster identifies the largest set of non-overlapping subtrees such that all within-clade pairwise distances are ≤ *t*.

Available methods include:
- **max_clade** (default): Maximum distance within a clade must be ≤ *t*
- **avg_clade**: Average within-clade distance ≤ *t*
- **single_linkage_clade**: Minimum distance between clades > *t*

> **Citation**: Balaban M, Moshiri N, Mai U, Jia X, Mirarab S (2019). TreeCluster: Clustering biological sequences using phylogenetic trees. *PLoS ONE*, 14(8): e0221068. doi:[10.1371/journal.pone.0221068](https://doi.org/10.1371/journal.pone.0221068)

---

## 15. TreeShrink: Outlier Detection in Phylogenies

PhyloFoundry's optional `curate` step uses **TreeShrink** to automatically detect and remove sequences with abnormally long branches in phylogenetic trees.

TreeShrink uses a statistical model based on the distribution of branch lengths to identify branches that are significantly longer than expected, indicating potential contamination, misassembly, or extreme divergence that could distort downstream analyses.

> **Citation**: Mai U, Mirarab S (2018). TreeShrink: fast and accurate detection of taxonomic erors in phylogenetic datasets. *BMC Genomics*, 19(Suppl 5): 272. doi:[10.1186/s12864-018-4620-2](https://doi.org/10.1186/s12864-018-4620-2)

---

## 16. External Tool Citations

When publishing results generated with PhyloFoundry, cite the following tools:

| Tool | Citation |
|------|----------|
| **HMMER** | Eddy SR (2011). Accelerated Profile HMM Searches. *PLoS Comput Biol*, 7(10): e1002195. |
| **MAFFT** | Katoh K, Standley DM (2013). MAFFT Multiple Sequence Alignment Software Version 7. *Mol Biol Evol*, 30(4): 772–780. |
| **ClipKit** | Steenwyk JL et al. (2020). ClipKIT: A multiple sequence alignment trimming software. *PLoS Biol*, 18(12): e3001007. |
| **IQ-TREE** | Minh BQ et al. (2020). IQ-TREE 2: New Models and Efficient Methods. *Mol Biol Evol*, 37(5): 1530–1534. |
| **ESM-2** | Lin Z et al. (2023). Evolutionary-scale prediction of atomic-level protein structure. *Science*, 379(6637): 1123–1130. |
| **HyPhy** | Kosakovsky Pond SL et al. (2020). HyPhy 2.5 — A Customizable Platform. *Mol Biol Evol*, 37(1): 295–299. |
| **DIAMOND** | Buchfink B, Reuter K, Drost H-G (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*, 18: 366–368. |
| **MMseqs2** | Steinegger M, Söding J (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35: 1026–1028. |
| **UMAP** | McInnes L et al. (2018). UMAP: Uniform Manifold Approximation and Projection. arXiv:1802.03426. |
| **HDBSCAN** | McInnes L et al. (2017). hdbscan: Hierarchical density based clustering. *JOSS*, 2(11): 205. |
| **PAL2NAL** | Suyama M et al. (2006). PAL2NAL: robust conversion of protein sequence alignments into codon alignments. *NAR*, 34(W): W609–W612. |
| **scikit-bio** | scikit-bio development team (2024). scikit-bio: A bioinformatics library for data scientists. [https://scikit.bio/](https://scikit.bio/) |
| **clinker** | Gilchrist CLM, Chooi Y-H (2021). clinker & clustermap.js. *Bioinformatics*, 37(16): 2473–2475. |
| **pyGenomeViz** | Shimoyama Y (2022). pyGenomeViz: genome visualization python package. GitHub. |
| **TreeCluster** | Balaban M et al. (2019). TreeCluster: Clustering biological sequences using phylogenetic trees. *PLoS ONE*, 14(8): e0221068. |
| **TreeShrink** | Mai U, Mirarab S (2018). TreeShrink: fast and accurate detection of taxonomic errors. *BMC Genomics*, 19(Suppl 5): 272. |
| **GTDB-Tk** | Chaumeil P-A, Mussig AJ, Hugenholtz P, Parks DH (2022). GTDB-Tk v2: memory friendly classification with the GTDB. *Bioinformatics*, 38(23): 5315–5316. |
| **HA Sites** | Nayar G, Tartici A, Altman RB (2025). Paying attention to attention: High attention sites as indicators of protein family and function in language models. *PLoS Comput Biol*, 21(7): e1013424. |
| **PWLF** | Jekel CF, Venter G (2019). pwlf: A Python library for fitting 1D continuous piecewise linear functions. GitHub. |
| **scikit-learn** | Pedregosa F et al. (2011). Scikit-learn: Machine Learning in Python. *JMLR*, 12: 2825–2830. |
