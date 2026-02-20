# PhyloFoundry Wiki

Welcome to the **PhyloFoundry** wiki — the comprehensive documentation for the PhyloFoundry bioinformatics pipeline.

PhyloFoundry is an HPC-ready pipeline for **competitive HMM-based protein classification**, **phylogenetic tree inference**, and **protein functional landscape analysis**. It was designed for large-scale comparative genomics — particularly for studying protein families across diverse microbial genomes, including metagenome-assembled genomes (MAGs).

---

## 📄 Wiki Pages

| Page | Description |
|------|-------------|
| [Scientific Background](Scientific-Background) | The theory behind HMM-based protein detection, phylogenetics, protein language models, and transformer attention |
| [Pipeline Overview](Pipeline-Overview) | A conceptual walkthrough of the full pipeline, output structure, and parallelization |
| **Step 1: Prep** | Proteome concatenation and HMM database preparation (see Pipeline Overview) |
| [Step 2: HMMER — Competitive HMM Search](Step-HMMER) | The dual hmmscan/hmmsearch strategy and competitive resolution algorithm |
| **Step 3: Extract** | Pulling protein sequences per HMM family (see Pipeline Overview for output structure) |
| [Step 4: Embed — Protein Language Models](Step-Embed) | ESM2-based embeddings, PCA, UMAP, HDBSCAN clustering, and combined ancestral+modern embedding |
| [Step 5: Phylo — Phylogenetics](Step-Phylo) | Alignment (MAFFT/hmmalign), trimming (ClipKit), tree inference (IQ-TREE), and ASR |
| [Step 6: Post — Conservation & Divergence](Step-Post) | Site conservation, KL divergence, MRCA validation, and taxonomy integration |
| [Step 7: Synteny](Step-Synteny) | Gene neighborhood extraction, DIAMOND similarity, and pyGenomeViz visualization |
| [Step 8 & 9: Codon Alignments & HyPhy](Step-Codon-and-HyPhy) | PAL2NAL codon alignments (with stop codon handling) and HyPhy selection tests |
| [Step 10 & 11: ASR, Motif Scoring & Discovery](Step-ASR-and-Motifs) | Ancestral reconstruction, ESM-2 attention motif scoring, and unsupervised motif discovery |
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
| **ESM2 Embeddings** | Protein Language Model vectors encode the evolutionary and functional information in sequences, enabling unsupervised clustering. |
| **Ancestral Reconstruction** | IQ-TREE `.state` files are parsed to reconstruct ancestral protein sequences, which are co-embedded with modern proteins. |
| **Motif Scoring** | ESM-2 attention weights at user-specified motifs quantify structural importance. |
| **Motif Discovery** | Comparative attention profiling between HDBSCAN clades discovers novel structural hubs. |
| **Synteny** | Gene neighborhood context helps distinguish orthologs from paralogs and reveals co-evolution of gene clusters. |
| **KL Divergence** | Kullback-Leibler divergence between amino acid distributions at each column, used to identify residues that differ most between evolutionary clades. |
| **Selection Tests** | HyPhy tools detect positive selection (MEME, aBSREL) or relaxed purifying selection (RELAX) at the codon level. |
