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
│  HDBSCAN clusters  │                  │
└────────────────────┘                  ▼
                        ┌──────────────────────────────┐
                        │  STEP 6: curate (if enabled)  │
                        │  TreeShrink outlier detection  │
                        │  ESM DBSCAN embedding filter   │
                        └───────────────┬──────────────┘
                                        │
                     ┌──────────────────┴──────────────┐
                     │                                  │
                     ▼                                  ▼
       ┌──────────────────────┐          ┌──────────────────────┐
       │  STEP 7: post         │          │  STEP 8: synteny     │
       │  Conservation         │          │  Gene neighborhoods  │
       │  KL divergence        │          │  clinker/pyGV plots  │
       │  Auto clade detection │          └──────────────────────┘
       │  MRCA validation      │
       └──────────┬───────────┘
                  │
    ┌─────────────┼──────────────┐
    │             │              │
    ▼             ▼              ▼
┌─────────┐  ┌─────────────┐  ┌────────────────┐
│ STEP 9: │  │ STEP 11:    │  │ STEP 12:       │
│ codon   │  │ score_motifs│  │ discover_motifs│
│ PAL2NAL │  │ ESM-2 attn  │  │ 1-vs-all attn  │
└────┬────┘  │ at motifs   │  │ delta + HA     │
     │       └─────────────┘  └────────────────┘
     ▼
┌─────────────────────┐
│  STEP 10: hyphy      │
│  RELAX, aBSREL, MEME │
│  (clade-aware)       │
└─────────────────────┘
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
| `curate` | `phylo`, optionally `embed` | Yes (`curate.enabled: true`) |
| `post` | `phylo` (or `curate`) | Yes (`post.enabled: true`) |
| `synteny` | `hmmer`, `phylo` | Yes (`synteny.enabled: true`) |
| `codon` | `phylo`, CDS inputs | Yes (`codon.enabled: true`) |
| `hyphy` | `codon`, optionally `post` (for clade labels) | Yes (`hyphy.enabled: true`) |
| `score_motifs` | `extract`, ESM-2 model | Yes (`motifs.enabled: true` or `--motifs`) |
| `discover_motifs` | `embed` (for clade assignments), ESM-2 model | Yes (`discover.enabled: true`) |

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
│   ├── HMM_NAME.faa
│   └── HMM_NAME.ancestral_nodes.fasta  # ASR reconstructed ancestors
├── alignments/                     # Raw alignments
│   ├── HMM_NAME.afa                # From hmmalign (Stockholm→AFA)
│   ├── HMM_NAME.sto                # Stockholm format from hmmalign
│   └── HMM_NAME.mafft.fasta       # From MAFFT (if mafft=true)
├── alignments_clipkit/             # Trimmed alignments
│   └── HMM_NAME.clipkit.faa
├── trees_iqtree/                   # Phylogenetic trees
│   ├── HMM_NAME.treefile           # Newick tree (best ML tree)
│   ├── HMM_NAME.raw.treefile       # Pre-curation backup (if curate ran)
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
├── attention/                      # HA site analysis (if ha.enabled)
│   └── HMM_NAME.ha_sites.tsv     # Per-residue HA scores and calls
├── discover/                       # HA enrichment results (if discover.use_ha)
│   ├── HMM_NAME.ha_enrichment.tsv # Per-column HA enrichment by clade
│   ├── HMM_NAME.ha_hubs.tsv      # Called HA hubs
│   ├── HMM_NAME.candidate_residues.tsv # Per-column composite candidate scores
│   └── HMM_NAME.candidate_regions.tsv  # Merged contiguous candidate regions
├── synteny/                        # Synteny analysis
│   └── HMM_NAME/
│       └── synteny.HMM_NAME.html  # Interactive clinker synteny visualization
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
    ├── clade_assignment.tsv        # HDBSCAN cluster assignments (from embed step)
    ├── detected_clades.tsv         # Auto-detected clades (from post step)
    ├── ha_summary.tsv              # HA site summary per sequence (if ha.enabled)
    ├── motif_attention_scores.tsv  # ESM-2 attention at user motifs
    ├── discovered_motifs.tsv       # Novel k-mers from 1-vs-all attention
    ├── hyphy/                      # Selection test results
    │   ├── HMM_NAME.RELAX.json
    │   ├── HMM_NAME.aBSREL.json
    │   └── HMM_NAME.MEME.json
    └── post_scikitbio/             # Post-processing metrics
        ├── conservation.tsv        # Per-site conservation scores
        ├── kl_divergence.tsv       # Per-site KL divergence between clades
        └── mrca_sanity.tsv         # MRCA validation for clade assignments
```
