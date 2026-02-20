# Pipeline Overview

## Architecture

PhyloFoundry is a **modular, sequential pipeline** where each step builds on the outputs of the previous one. Steps can be enabled, disabled, or run in isolation using the `start_at` / `stop_after` parameters.

```
Inputs: Proteomes (.faa) + HMM Profiles (.hmm)
         │
         ▼
┌──────────────────────────────────────────────────────┐
│  STEP 1: prep                                        │
│  Concatenate proteomes → combined_proteomes.faa      │
│  Concatenate + press HMMs → combined.hmm             │
└───────────────────────┬──────────────────────────────┘
                        │
                        ▼
┌──────────────────────────────────────────────────────┐
│  STEP 2: hmmer                                       │
│  hmmscan + hmmsearch + competitive resolution        │
└───────────────────────┬──────────────────────────────┘
                        │
                        ▼
┌──────────────────────────────────────────────────────┐
│  STEP 3: extract                                     │
│  Pull sequences for each HMM's best hits             │
└───────────────────────┬──────────────────────────────┘
                        │
             ┌──────────┴──────────┐
             │                     │
             ▼                     ▼
┌────────────────────┐   ┌──────────────────────────────┐
│  STEP 4: embed     │   │  STEP 5: phylo               │
│  (if enabled)      │   │  Align → Trim → IQ-TREE     │
│  ESM2 embeddings   │   │  + ASR (.state files)        │
│  PCA + UMAP plots  │   └──────────────┬───────────────┘
│  HDBSCAN clusters  │                │
└────────────────────┘      ┌─────────┴───────────────┐
                             │                          │
                             ▼                          ▼
              ┌─────────────────────┐   ┌────────────────────┐
              │  ASR Parsing           │   │  STEP 6: post      │
              │  Parse .state files     │   │  Conservation      │
              │  → ancestral_nodes.fasta│   │  KL divergence     │
              └──────────┬───────────┘   └────────────────────┘
                         │
                         ▼
              ┌─────────────────────┐   ┌────────────────────┐
              │  Combined Embedding    │   │  STEP 7: synteny   │
              │  Modern + ancestral    │   │  Gene neighborhoods │
              │  in UMAP space         │   │  pyGenomeViz plots  │
              └──────────┬───────────┘   └────────────────────┘
                         │
              ┌──────────┴───────────┐
              │                        │
              ▼                        ▼
┌─────────────────────┐   ┌─────────────────────┐
│  STEP 8: codon        │   │  STEP 10: motifs       │
│  PAL2NAL codon align  │   │  ESM-2 attention       │
│  (stop codon fix)     │   │  at known motifs       │
└──────────┬──────────┘   └─────────────────────┘
             │
             ▼                 ┌─────────────────────┐
┌─────────────────────┐   │  STEP 11: discover    │
│  STEP 9: hyphy        │   │  Comparative attn     │
│  RELAX, aBSREL, MEME  │   │  delta between clades  │
└─────────────────────┘   └─────────────────────┘
```

---

## Step Ordering and Dependencies

| Step | Depends On | Optional |
|------|-----------|---------|
| `prep` | Nothing | No |
| `hmmer` | `prep` | No |
| `extract` | `hmmer` | No |
| `embed` | `extract` | Yes (`embeddings.enabled: true`) |
| `phylo` | `extract` | No |
| `ASR parsing` | `phylo` | No |
| `Combined embed` | `ASR parsing`, `embed` | No |
| `post` | `phylo` | Yes (`post.enabled: true`) |
| `synteny` | `hmmer`, `phylo` | Yes (`synteny.enabled: true`) |
| `codon` | `phylo`, CDS inputs | Yes (`codon.enabled: true`) |
| `hyphy` | `codon` | Yes (`hyphy.enabled: true`) |
| `motifs` | `extract` | Yes (`motifs.enabled: true` or `--motifs`) |
| `discover` | `Combined embed` | Yes (`discover.enabled: true`) |

---

## Data Flow Between Steps

### Protein Identity Scheme

PhyloFoundry uses a **pipe-delimited** identifier convention for proteins in combined datasets:

```
{genome_filename}~{protein_id}  ← used internally in combined FASTA
{genome}|{protein}              ← used in output tables and tree tip labels
```

This convention allows the genome of origin and the protein identifier to be recovered from any sequence header, enabling proper grouping and labeling throughout the pipeline.

### HMM Name Propagation

The `NAME` field from the HMM profile header is used as the canonical identifier for each protein family throughout the pipeline. This name:
- Becomes the key in `best_hits.competitive.tsv` (the `hmm` column)
- Names the per-HMM FASTA files: `fasta_per_hmm/<NAME>.faa`
- Names the alignment files: `alignments_clipkit/<NAME>.clipkit.faa`
- Names the tree files: `trees_iqtree/<NAME>.treefile`

**Important**: The `NAME` field in the HMM file must match the filename (without `.hmm` extension) for `hmmalign` to work correctly. If running with `mafft: true`, this constraint is relaxed.

### The HMM Manifest

The optional `hmm_manifest` config key allows you to specify a text file listing HMM names to process (one per line). This is useful for:
- Focusing analysis on a subset of HMMs after an initial broad scan
- Parallel processing of HMM subsets on HPC systems
- Excluding low-quality HMMs or outlier families

---

## Parallelization Strategy

PhyloFoundry uses Python's `concurrent.futures.ProcessPoolExecutor` for parallelization:

| Step | Parallelization Unit |
|------|---------------------|
| `hmmer` | One process per genome (hmmscan) or per HMM (hmmsearch) |
| `phylo` | Per-HMM tasks distributed across workers |
| `synteny` | Per-HMM neighborhood extraction (sequential DIAMOND, parallel could be added) |

The number of parallel workers is controlled by `resources.cpu`. On Slurm, this is auto-detected from `$SLURM_CPUS_PER_TASK`.

For the `phylo` step, PhyloFoundry uses a **dynamic threading strategy**:

```python
threads_per = max(1, min(4, cpu // 2))  # threads per IQ-TREE job
workers = max(1, cpu // threads_per)     # number of parallel jobs
```

This prevents IQ-TREE from being over-threaded (which provides diminishing returns) while maximizing parallelism across multiple HMM families simultaneously.

---

## Checkpointing Logic

PhyloFoundry implements **file-existence-based checkpointing**. Before running any sub-task, it checks if the expected output file already exists:

```python
if os.path.exists(output_file) and not force:
    return  # skip this unit
```

This means:
- The pipeline can be **safely interrupted** (Ctrl+C, walltime kill) and resumed with the exact same command
- Partial outputs are detected and skipped
- Previous results are **never overwritten** unless `--force` is passed

The `--force` flag can be applied to specific step ranges using `--start_at` and `--stop_after` to selectively recompute without affecting other steps.

---

## Output Directory Structure

```
{outdir}/
├── combined_proteomes.faa          # All proteomes concatenated
├── combined.hmm                    # All HMMs concatenated + pressed
├── hmmscan_tbl/                    # Per-genome domtblout files (if keep_tbl=true)
│   └── genome1.faa.tbl
├── hmmsearch_tbl/                  # Per-HMM domtblout files (if keep_tbl=true)
│   └── HMM_NAME_combined.tbl
├── fasta_per_hmm/                  # Per-HMM extracted sequences
│   └── HMM_NAME.faa
├── alignments_hmm/                 # Raw alignments
│   ├── HMM_NAME.afa                # From hmmalign (Stockholm→AFA)
│   ├── HMM_NAME.sto                # Stockholm format from hmmalign
│   └── HMM_NAME.mafft.fasta       # From MAFFT (if mafft=true)
├── alignments_clipkit/             # Trimmed alignments
│   └── HMM_NAME.clipkit.faa
├── trees_iqtree/                   # Phylogenetic trees
│   ├── HMM_NAME.treefile           # Newick tree (best ML tree)
│   ├── HMM_NAME.iqtree             # Full IQ-TREE log + model info
│   ├── HMM_NAME.log                # IQ-TREE run log
│   └── HMM_NAME.state              # Marginal ancestral states (if ASR enabled)
├── embeddings/                     # Protein embeddings
│   ├── HMM_NAME.embeddings.npy    # Raw embeddings (numpy array)
│   ├── HMM_NAME.pca.tsv            # PCA coordinates
│   ├── HMM_NAME.pca.meta.json     # PCA metadata + variance explained
│   ├── HMM_NAME.umap.tsv          # UMAP 2D coordinates
│   ├── HMM_NAME.umap.png          # UMAP scatter plot
│   ├── HMM_NAME.umap.clustered.png # UMAP colored by HDBSCAN cluster
│   ├── HMM_NAME.dispersion.tsv    # Clade dispersion metrics
│   ├── HMM_NAME.vectors.tsv       # Full embedding vectors (if write_full_vectors=true)
│   ├── combined_with_ancestors.embeddings.npy  # Combined modern+ancestral embeddings
│   ├── combined_with_ancestors.umap.png        # Combined UMAP (● modern, ▲ ancestral)
│   └── combined_with_ancestors.umap.clustered.png  # Combined UMAP by HDBSCAN cluster
├── synteny/                        # Synteny analysis
│   └── HMM_NAME/
│       ├── synteny.HMM_NAME.pdf   # Synteny visualization
│       ├── neighborhood_proteins.faa  # All neighborhood protein sequences
│       └── gene_similarity.tsv    # DIAMOND all-vs-all hits
├── codon_alignments/               # Codon-aware alignments
│   ├── HMM_NAME.cds.fna            # Nucleotide CDS subset
│   └── HMM_NAME.codon.fasta       # PAL2NAL codon alignment
└── summary/
    ├── best_hits.competitive.tsv   # ★ MAIN OUTPUT — best HMM per protein
    ├── best_hits.with_taxonomy.tsv # ★ With GTDB taxonomy merged
    ├── genome_taxonomy.tsv         # genome → GTDB classification
    ├── hmmscan_hits.filtered.tsv   # All filtered hmmscan hits
    ├── hmmsearch_hits.filtered.tsv # All filtered hmmsearch hits
    ├── resolved_config.json        # Exact config used (provenance)
    ├── hyphy/                      # Selection test results
    │   └── HMM_NAME.RELAX.json
    ├── ancestral_nodes.fasta       # Ancestral sequences from ASR parsing
    ├── motif_attention_scores.tsv  # ESM-2 attention at user motifs
    ├── discovered_motifs.tsv       # Novel k-mers from comparative attention
    ├── clade_assignment.tsv        # HDBSCAN cluster assignments (from embed step)
    └── post_scikitbio/             # Post-processing metrics
        ├── conservation.tsv        # Per-site conservation scores
        ├── kl_divergence.tsv       # Per-site KL divergence between clades
        └── mrca_sanity.tsv         # MRCA validation for clade assignments
```
