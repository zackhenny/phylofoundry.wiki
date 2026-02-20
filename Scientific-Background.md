# Scientific Background

This page provides the theoretical foundation for the methods used in PhyloFoundry. Understanding these concepts will help you make informed decisions about pipeline parameters and interpret outputs correctly.

---

## 1. Profile Hidden Markov Models (pHMMs)

### What is a Profile HMM?

A **Profile Hidden Markov Model (pHMM)** is a probabilistic representation of a protein family. Unlike a simple consensus sequence, a pHMM captures:

- **Position-specific residue frequencies** — the probability of observing each amino acid at each aligned position
- **Position-specific gap penalties** — the probability of insertions and deletions at each position
- **Match, Insert, and Delete states** — a Markov chain architecture that models the evolutionary variability of a family

Profile HMMs are the gold standard for detecting remote homologs. While BLAST can find proteins with ≥30-40% sequence identity, a well-built pHMM can detect true homologs at only 10-20% identity by leveraging the conservation patterns of the entire family alignment.

### HMMER: The Standard Implementation

[HMMER](http://hmmer.org/) is the canonical software for pHMM construction and searching. It implements two key algorithms:

- **Forward-Backward algorithm**: Computes the probability of a sequence given the model, integrating over all possible alignments.
- **Viterbi algorithm**: Finds the single most probable alignment between a sequence and a model.

The key statistics output by HMMER are:

| Statistic | Meaning |
|-----------|---------|
| **Bitscore** | Log-odds score comparing the probability of the sequence given the model vs. a null random sequence model. Higher = better match. |
| **E-value** | Expected number of false positives with this score or better in a database of a given size. Accounts for multiple testing. |
| **Coverage** | Fraction of the query that aligns to the model. Low coverage may indicate domain fragments. |
| **Domain score** | Bitscore for a specific domain hit, as opposed to full-sequence score. PhyloFoundry uses domain-level hits from `--domtblout`. |

### The HMMER3 Model Architecture

HMMER3 speeds up homology search by implementing a tiered system:
1. **SSV (Single Segment Viterbi)**: Ultra-fast pre-filter to eliminate obvious non-matches
2. **Viterbi filter**: More stringent, eliminates most false positives
3. **Forward/Backward**: Full probabilistic computation for remaining candidates

This allows HMMER to scan proteomes at speeds approaching BLAST but with far superior sensitivity for divergent sequences.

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

This approach follows the logic used in tools like MetaCyc pathway annotation and competitive PhyEco marker gene detection.

---

## 3. Multiple Sequence Alignment (MSA)

### Why Alignment is Required for Phylogenetics

Phylogenetic tree inference requires knowing which residues are **homologous** across sequences — i.e., which positions share common ancestry. A multiple sequence alignment establishes this correspondence by introducing gaps to align equivalent residues.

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

For protein sequences with conserved functional domains (like enzyme active sites), `--linsi` is generally recommended. For more globally conserved markers, `--ginsi` may be better.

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

---

## 5. Maximum Likelihood Phylogenetics

### Substitution Models

Phylogenetic inference under **Maximum Likelihood (ML)** requires a parametric model of how amino acids (or nucleotides) change over evolutionary time. For proteins, common models include:

| Model | Description |
|-------|-------------|
| **LG** | Le-Gascuel, derived from large protein databases. Often the best-fit model. |
| **WAG** | Whelan-Goldman, derived from globular proteins. |
| **JTT** | Jones-Taylor-Thornton, one of the earliest empirical models. |
| **EHO/UL2/etc.** | Specialized models for specific protein classes. |
| **+G** | Gamma-distributed rate variation across sites. Allows some positions to evolve faster/slower. |
| **+I** | Proportion of invariant sites. Sites that are highly conserved never change. |
| **+F** | Empirical amino acid frequencies from the alignment (rather than model-derived). |
| **+R** | Free-rate model: discrete rates for multiple rate categories without gamma assumption. |

### IQ-TREE ModelFinder

PhyloFoundry uses [IQ-TREE](http://www.iqtree.org/) with the `-m MFP` flag, invoking **ModelFinder Plus**. ModelFinder:

1. Tests dozens of candidate substitution models
2. Computes BIC (Bayesian Information Criterion) for each
3. Selects the model that best explains the alignment while penalizing excess complexity
4. Reports the selected model in the `.iqtree` log file

### Tree Search Algorithm

IQ-TREE implements the **IQPNNI** algorithm for tree topology search:
1. Starts from a BioNJ (neighbor-joining) or random tree
2. Applies perturbations (NNI — nearest-neighbor interchange) to explore tree space
3. Applies **SPR (Subtree Pruning and Regrafting)** moves to escape local optima
4. Multiple independent runs are performed to avoid getting stuck

### Bootstrap Support

By default, PhyloFoundry runs **1000 ultrafast bootstraps** (`-B 1000`). IQ-TREE's ultrafast bootstrap approximation (UFBoot2):

- Is 10-40x faster than standard bootstrap
- Corrects for the overconfidence bias of the original UFBoot algorithm
- Values ≥95 are generally considered well-supported (vs. ≥70 for standard bootstrap)

Bootstrap values appear on internal nodes of the Newick tree and indicate the percentage of bootstrap replicates that recover a given clade.

### Ancestral Sequence Reconstruction (ASR)

When `no_asr: false` (the default), IQ-TREE also reconstructs ancestral sequences at internal nodes using the **Empirical Bayes** method. This enables:
- Inference of ancient protein sequences
- Visualization of amino acid changes along branches
- Integration with protein resurrection experiments

---

## 6. Protein Language Models (ESM2)

### What is a Protein Language Model?

**Protein Language Models (pLMs)** are large neural networks trained on billions of protein sequences using **self-supervised learning** (similar to how GPT models are trained on text). The most widely used family for computational biology is **ESM (Evolutionary Scale Modeling)** from Meta AI Research.

### ESM2 Architecture

ESM2 uses a **transformer encoder** architecture:
- Input: Protein sequence as a sequence of amino acid tokens
- Positional encoding: Rotary position embedding (RoPE)
- Attention layers: Multi-head self-attention captures relationships between all pairs of positions
- Output: Per-position **embedding vectors** from any layer

The default model in PhyloFoundry is `esm2_t33_650M_UR50D`:
- **t33**: 33 transformer layers
- **650M**: 650 million parameters
- **UR50D**: Trained on UniRef50 database (clustered at 50% identity), database version D

Other available models range from 8M to 15B parameters, trading off computational cost for representation quality.

### How Embeddings Are Generated

For each protein sequence:
1. The sequence is tokenized (each amino acid → integer token)
2. Tokens are passed through all 33 transformer layers
3. The **representation layer** (by default, the last layer) produces a (length, 1280) matrix of per-residue embeddings
4. **Mean pooling** averages across all residue positions (excluding BOS/EOS tokens and padding), producing a single **1280-dimensional vector** per protein

The mean-pooling approach produces a fixed-size vector regardless of sequence length, suitable for downstream ML tasks.

### Why Embeddings Capture Function

Proteins with similar **structure** or **function** will have similar ESM2 embeddings, even if their sequences have diverged significantly. This is because:
- The model learned from evolutionary co-variation patterns across millions of sequences
- Conserved structural/functional constraints impose regularities in sequence space that the model captures
- Unlike alignment-based distances, embeddings don't require sequences to be globally similar

Empirically, ESM2 embeddings outperform sequence identity for predicting:
- Structural similarity (TM-score)
- GO annotation similarity
- Enzymatic function

### Dimensionality Reduction: PCA and UMAP

Since 1280-dimensional vectors are hard to visualize, PhyloFoundry applies two dimensionality reduction methods:

#### Principal Component Analysis (PCA)
- **Linear** method
- Finds orthogonal axes of maximum variance in the high-dimensional space
- PC1 explains the most variance, PC2 the second most, etc.
- Fast and deterministic
- `pca_components` controls how many PCs are retained (default: 3)
- Explained variance ratio for each PC is saved in the metadata JSON

#### UMAP (Uniform Manifold Approximation and Projection)
- **Non-linear** method based on topological data analysis
- Preserves **local neighborhood structure** — sequences that cluster together in high dimensions tend to cluster together in 2D UMAP space
- Better than t-SNE for preserving global structure
- Stochastic but seedable for reproducibility (`random_state=42`)
- Excellent for visualizing protein families with multiple functional subtypes

---

## 7. Sequence Conservation Analysis

### Shannon Entropy and Inverse Conservation

For each column *i* in a multiple sequence alignment, PhyloFoundry (via scikit-bio) computes **inverse Shannon uncertainty** as a conservation score:

```
Conservation(i) = 1 - H(i)

H(i) = -Σ p(a) * log2(p(a))
```

where `p(a)` is the frequency of amino acid `a` at position `i` (gaps excluded). Conservation values range from 0 (maximum entropy, no conservation) to 1 (perfectly conserved position).

This is analogous to what the [ConSurf server](https://consurf.tau.ac.il/) computes, but applied directly to the aligned dataset rather than an evolutionary model. Conserved positions often correspond to:
- Catalytic residues
- Structural contacts important for fold stability
- Ligand-binding residues

### KL Divergence Between Clades

**Kullback-Leibler (KL) divergence** measures how much one probability distribution differs from another. In PhyloFoundry's `post` step, it is used to compare amino acid frequency distributions at each alignment position between user-defined clades:

```
KL(P || Q) = Σ_a  P(a) * log2( P(a) / Q(a) )
```

With a pseudocount added to avoid division by zero.

A high KL divergence at a position means the amino acid distributions are very different between the two clades — a potential signature of:
- **Adaptive evolutionary change** between lineages
- **Substrate specificity differences** between paralogs
- **Co-evolutionary compensation** for structural differences

The `kl_pairs` configuration allows specifying which clade pairs to compare (e.g., `lowC:highC` or `cladeA:background`).

---

## 8. Codon Analysis and Molecular Evolution

### Why Codon-Level Analysis?

Amino acid sequences are the product of natural selection acting on **codons** — triplets of nucleotides that encode amino acids. Synonymous (silent) mutations change the codon but not the amino acid. Nonsynonymous mutations change the amino acid.

The **dN/dS ratio** (also called ω, omega) compares rates:
- **dN**: Nonsynonymous substitution rate (changes that alter the protein)
- **dS**: Synonymous substitution rate (changes that don't alter the protein)

| ω = dN/dS | Interpretation |
|-----------|----------------|
| ω < 1 | **Purifying selection** — constraint against amino acid changes (function is conserved) |
| ω = 1 | **Neutral evolution** — amino acid changes accumulate randomly |
| ω > 1 | **Positive selection** — amino acid changes are favored (adaptation) |

### PAL2NAL: Generating Codon Alignments

Before running dN/dS analyses, a **codon alignment** must be generated. This requires:
1. Protein alignment (from MAFFT/hmmalign → ClipKit)
2. Corresponding nucleotide CDS sequences

[PAL2NAL](http://www.bork.embl.de/pal2nal/) maps each amino acid in the protein alignment back to its corresponding codon, producing a nucleotide alignment with the **same gap structure** as the protein alignment. This ensures that comparisons are made between truly homologous codon positions.

---

## 9. HyPhy Selection Tests

[HyPhy (Hypothesis testing using Phylogenies)](http://www.hyphy.org/) is a software package for evolutionary hypothesis testing on phylogenetic trees. PhyloFoundry supports three main tests:

### RELAX — Detecting Relaxed/Intensified Selection

**RELAX** tests whether the strength of natural selection has been **relaxed** or **intensified** along specified branches of the tree.

The model fits two nested models:
- **Null**: Same ω distribution on all branches
- **Alternative**: Two ω distributions — "test" branches vs. "reference" branches — with a scaling parameter *k*

A **k < 1** indicates **relaxed selection** on the test branches (fitness constraints loosened).
A **k > 1** indicates **intensified selection** (constraints tightened).

This is useful for identifying protein families that have relaxed constraint in organisms with reduced genomes or specific ecological niches.

### aBSREL — Adaptive Branch-Site Random Effects

**aBSREL** (adaptive Branch-Site Random Effects Likelihood) tests for **episodic positive selection** on individual branches.

For each branch, it tests whether a proportion of codons evolved under ω > 1 at any point in the history of that branch. It adaptively determines the number of ω rate categories, avoiding model overparameterization.

This is appropriate for finding **specific branches** where positive selection occurred — e.g., during the origin of a new ecological clade or acquisition of a novel substrate.

### MEME — Mixed Effects Maximum Likelihood Estimation

**MEME** (Mixed Effects Model of Evolution) tests for **site-specific episodic positive selection**.

Unlike branch-level tests, MEME identifies individual **codon positions** that experienced positive selection on a **subset of branches**. This is the most appropriate test when:
- Positive selection is rare and branch-specific
- You want to identify specific functional residues under adaptive evolution
- You suspect convergent evolution at particular sites

MEME is generally more powerful than FEL (Fixed Effects Likelihood) for detecting episodic selection.

---

## 10. Gene Synteny

### What is Synteny?

**Synteny** (from Greek *synteny* = "on the same thread") refers to the conservation of gene order and co-localization on chromosomes/contigs across different species. At the **gene neighborhood** scale (sometimes called **microsynteny** or **gene context**):

- Genes in the same metabolic pathway are often encoded in **operons** in Bacteria or **gene clusters** in Archaea
- **Co-occurrence of genes** in neighborhoods across diverse genomes supports functional linkage
- **Disruption of synteny** may indicate genomic rearrangement, horizontal gene transfer, or functional divergence

### PhyloFoundry's Synteny Analysis

For each HMM hit protein, PhyloFoundry extracts a window of **±N genes** (default: 10) from GenBank (`.gbk`) or GFF3 (`.gff`) annotation files. The analysis:

1. **Identifies the focal gene** (the HMM target) in the genome annotation
2. **Extracts neighborhood features** (gene coordinates, strand, labels, protein sequences)
3. **Computes pairwise similarity** between all neighborhood proteins using DIAMOND blastp
4. **Visualizes tracks** using pyGenomeViz, with:
   - Focal genes colored **red** (tomato)
   - Neighboring genes colored **blue** (skyblue)
   - Homologous links shown as grey bars proportional to identity
5. **Orders tracks by phylogeny** (from the IQ-TREE result for that HMM) for visual coherence

The result is a publication-ready synteny diagram showing how gene neighborhoods for a given protein family compare across the tree of life.

---

## 11. Ancestral Sequence Reconstruction (ASR)

### Historical Context

Ancestral Sequence Reconstruction (ASR) was first proposed by **Pauling and Zuckerkandl (1963)** as a way to infer the amino acid sequences of proteins that existed in extinct ancestral organisms. Modern implementations use **maximum likelihood** or **Bayesian** methods to compute posterior probabilities for each amino acid at each alignment position at each internal node of a phylogenetic tree.

### Marginal vs. Joint Reconstruction

There are two approaches to ASR:

| Method | Description | Use Case |
|--------|-------------|----------|
| **Marginal** | Independently reconstructs each site at each node by computing the marginal posterior probability | Default in IQ-TREE. More robust to uncertainty. **Used by PhyloFoundry.** |
| **Joint** | Finds the single most probable set of ancestral sequences across all nodes simultaneously | Can give different results from marginal. More prone to model artifacts. |

IQ-TREE uses the **Empirical Bayes marginal reconstruction** method, which:
1. Fits the substitution model to the data (using the ML tree and alignment)
2. Computes the posterior probability `P(state | data, model, tree)` for each amino acid at each site at each node
3. Selects the most probable state as the point estimate

### Confidence Assessment

The `.state` file from IQ-TREE reports the full posterior probability distribution at each site. Positions where the most probable state has a posterior probability < 0.7 should be interpreted with caution — they may represent genuinely ambiguous reconstructions (e.g., rapidly evolving sites or positions near the root with limited phylogenetic signal).

### Applications in PhyloFoundry

PhyloFoundry uses reconstructed ancestral sequences for:
- **Combined embedding**: Placing ancestral proteins alongside modern proteins in UMAP space to visualize evolutionary trajectories
- **Motif scoring**: Comparing ESM-2 attention at functional motifs in ancestral vs. modern sequences to track how structural importance evolved
- **Temporal analysis**: Identifying when functional changes occurred along the phylogeny (by comparing ancestral nodes at different depths)

---

## 12. Transformer Attention as a Structural Probe

### Self-Attention in Protein Language Models

ESM-2 uses **multi-head self-attention** — the same mechanism underlying GPT and other transformer architectures, but applied to protein sequences instead of natural language. For a sequence of length *L*:

1. Each residue position is projected into **queries (Q)**, **keys (K)**, and **values (V)** via learned linear transformations
2. The attention weight `A[i,j]` between positions *i* and *j* is computed as:

```
A[i,j] = softmax( Q_i · K_j / √d_k )
```

3. This produces an **L × L attention matrix** for each attention head in each layer
4. ESM-2 (650M) has 33 layers × 20 attention heads = **660 attention matrices** per sequence

### Biological Relevance of Attention Patterns

Research has demonstrated that transformer attention patterns in protein language models encode biologically meaningful information (Rao et al., *Proceedings of NeurIPS*, 2020; Vig et al., *ICLR*, 2021):

| Attention Pattern | Biological Correlate |
|-------------------|---------------------|
| **High column sum** (many residues attend to position *j*) | Position *j* is a structural or functional hub — often catalytic residues, metal-binding sites, or core hydrophobic residues |
| **Symmetric attention** (A[i,j] ≈ A[j,i]) | Residues *i* and *j* are in **3D structural contact** |
| **Long-range attention** (|i−j| > 12 with high weight) | Residues that are far in sequence but close in **tertiary structure** |
| **Layer-specific patterns** | Early layers capture local motifs; later layers encode long-range and functional contacts |

### PhyloFoundry's Use of Attention

PhyloFoundry extracts attention weights for two purposes:

#### Motif Scoring (Known Motifs)
For a known motif (e.g., `HPEVY` at positions 380–384):
1. Extract the attention matrix from the last *N* layers (default: 4)
2. Average across all attention heads
3. Sum the **column** at motif positions: `Σ_i A[i, motif_pos]`
4. This "column sum" quantifies how much the **rest of the protein looks at the motif**
5. Normalize by sequence length for cross-sequence comparability

#### Motif Discovery (Novel Motifs)
For comparing two groups of proteins:
1. Compute the 1D **attention profile** for each sequence: `profile[j] = Σ_i A[i,j]`
2. Average profiles within each HDBSCAN clade
3. Compute the **attention delta**: `Δ[j] = novel_mean[j] - standard_mean[j]`
4. Peaks in Δ identify positions where the novel clade has **uniquely high attention**
5. Extract k-mers at peak positions as candidate motifs

### Caveats

- Attention weights are **not causal** — high attention at a position does not prove functional importance, but it is a strong correlate
- The relationship between attention and structure is best calibrated for **globular proteins** (the training data distribution)
- Results should be validated with structural analysis (e.g., AlphaFold prediction + ChimeraX visualization) and biochemical experiments

