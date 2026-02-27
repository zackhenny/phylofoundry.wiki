# PhyloFoundry Wiki

Welcome to the **PhyloFoundry** wiki — the comprehensive documentation for the PhyloFoundry bioinformatics pipeline.

PhyloFoundry is an HPC-ready pipeline for **competitive HMM-based protein classification**, **phylogenetic tree inference**, and **protein functional landscape analysis**. It was designed for large-scale comparative genomics — particularly for studying protein families across diverse microbial genomes, including metagenome-assembled genomes (MAGs).

---

## 📄 Wiki Pages

| Page | Description |
|------|-------------|
| [Scientific Background](Scientific-Background) | In-depth theory: pHMMs, phylogenetics, ESM-2, attention, HDBSCAN, KL divergence, dN/dS, TreeShrink, TreeCluster, and complete citations |
| [Pipeline Overview](Pipeline-Overview) | A conceptual walkthrough of the full pipeline, output structure, and parallelization |
| **Step 1: Prep** | Proteome concatenation and HMM database preparation (see Pipeline Overview) |
| [Step 2: HMMER — Competitive HMM Search](Step-HMMER) | The dual hmmscan/hmmsearch strategy and competitive resolution algorithm |
| **Step 3: Extract** | Pulling protein sequences per HMM family (see Pipeline Overview for output structure) |
| [Step 4: Embed — Protein Language Models](Step-Embed) | ESM2-based embeddings, PCA, UMAP, HDBSCAN clustering, and combined ancestral+modern embedding |
| [Step 5: Phylo — Phylogenetics](Step-Phylo) | Alignment (MAFFT/hmmalign), trimming (ClipKit), tree inference (IQ-TREE), and ASR |
| [Step 6: Curate — Tree Curation](Step-Curate) | Automated outlier detection via TreeShrink and ESM-based DBSCAN filtering |
| [Step 7: Post — Conservation & Divergence](Step-Post) | Site conservation, KL divergence, MRCA validation, auto clade detection, and taxonomy integration |
| [Step 8: Synteny](Step-Synteny) | Gene neighborhood extraction, homology identification, and clinker/pyGenomeViz visualization |
| [Step 9 & 10: Codon Alignments & HyPhy](Step-Codon-and-HyPhy) | PAL2NAL codon alignments (with stop codon handling) and HyPhy clade-aware selection tests |
| [Step 11 & 12: ASR, Motif Scoring & Discovery](Step-ASR-and-Motifs) | Ancestral reconstruction, ESM-2 attention motif scoring, and 1-vs-all motif discovery |
| [High-Attention (HA) Site Analysis](Step-HA-Sites) | Transformer attention-based structural hub detection and HA enrichment analysis |
| [Configuration Reference](Configuration-Reference) | Complete documentation of all `config.json` options with defaults |
| [Input Format Guide](Input-Format-Guide) | How to prepare proteomes, HMMs, CDS files, taxonomy, and clades TSV |
| [Installation & HPC Deployment](Installation) | Conda, Docker, and Apptainer/Singularity setup with Slurm examples |
| [Checkpointing & Resume](Checkpointing) | How to resume interrupted runs, add new HMMs, genomes, or analyses |
| [Frequently Asked Questions](FAQ) | Common questions, interpretation tips, and troubleshooting |

---

## 🚀 Quick Start

```bash
git clone https://github.com/yourusername/phylofoundry.git
cd phylofoundry
conda env create -f environment.yml
conda activate phylofoundry
pip install -e .

phylofoundry \
  --inputs.faa_dir ./data/proteomes \
  --inputs.hmm_input ./data/markers \
  --output.outdir ./results
```

---

## Key Concepts at a Glance

| Concept | Description |
|---------|-------------|
| **Competitive HMM** | Each protein is assigned to **at most one** HMM — the one with the highest bitscore. This prevents double-counting paralogs or multi-domain proteins. |
| **hmmscan + hmmsearch** | Two complementary search modes ensure sensitivity: profiles queried against genomes AND genomes queried against profiles. |
| **Per-HMM Trees** | A separate maximum-likelihood phylogenetic tree is inferred for each HMM protein family. |
| **Automated Curation** | Optional TreeShrink + ESM DBSCAN filtering removes outlier sequences from phylogenetic trees. |
| **ESM2 Embeddings** | Protein Language Model vectors encode evolutionary and functional information, enabling unsupervised clustering via HDBSCAN. |
| **Ancestral Reconstruction** | IQ-TREE `.state` files are parsed to reconstruct ancestral protein sequences, which are co-embedded with modern proteins. |
| **Auto Clade Detection** | Clades can be detected automatically from taxonomy, TreeCluster, or combined tree+embedding analysis. |
| **Motif Scoring** | ESM-2 attention weights at user-specified motifs quantify structural importance. |
| **Motif Discovery** | 1-vs-all comparative attention profiling discovers novel structural hubs across all HDBSCAN clades. |
| **HA Site Analysis** | High-Attention site calling identifies structurally important residues from transformer attention patterns. |
| **Synteny** | Gene neighborhood context helps distinguish orthologs from paralogs and reveals co-evolution of gene clusters. |
| **KL Divergence** | Kullback-Leibler divergence between amino acid distributions identifies residues that differ most between evolutionary clades. |
| **Selection Tests** | HyPhy tools detect positive selection (MEME, aBSREL) or relaxed purifying selection (RELAX) at the codon level, with clade-aware branch labeling. |
