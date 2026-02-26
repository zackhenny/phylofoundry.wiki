# Configuration Reference

Complete documentation for all `config.json` options. Generate a template with:

```bash
phylofoundry --dump_default_config > config.json
```

---

## Full Default Configuration

```json
{
    "inputs": {
        "faa_dir": null,
        "hmm_input": null,
        "cds_dir": null,
        "gtdb_dir": null,
        "taxonomy_file": null,
        "pfam_dir": null
    },
    "output": {
        "outdir": null
    },
    "resources": {
        "cpu": 8
    },
    "workflow": {
        "start_at": null,
        "stop_after": null,
        "force": false,
        "hmm_manifest": null
    },
    "hmmer": {
        "run_scan": true,
        "run_search": true
    },
    "filtering": {
        "scores_tsv": null,
        "global_min_score": 25.0,
        "min_coverage": 0.5,
        "keep_tbl": false
    },
    "phylo": {
        "mafft": false,
        "also_mafft": false,
        "mafft_for_tree": false,
        "mafft_mode": "auto",
        "no_trim_hmmalign": false,
        "skip_clipkit": false,
        "no_asr": false,
        "iq_boot": 1000,
        "use_hmmsearch_alignment": false,
        "keep_all_hits": false,
        "combined_tree": false,
        "iqtree_bin": "iqtree"
    },
    "embeddings": {
        "enabled": false,
        "backend": "esm",
        "model": "esm2_t33_650M_UR50D",
        "device": "cuda",
        "batch_size": 8,
        "repr_layer": null,
        "pooling": "mean",
        "pca_components": 3,
        "write_full_vectors": false,
        "cluster_embeddings": true,
        "hdbscan_min_cluster_size": 5
    },
    "curate": {
        "enabled": false,
        "use_treeshrink": true,
        "use_esm_filter": true
    },
    "post": {
        "enabled": false,
        "compute_conservation": false,
        "conservation_metric": "inverse_shannon_uncertainty",
        "compute_kl": false,
        "clades_tsv": null,
        "kl_pairs": null
    },
    "synteny": {
        "enabled": false,
        "gbk_dir": null,
        "gff_dir": null,
        "genome_fasta_dir": null,
        "window_genes": 10,
        "max_hits_per_hmm": 50,
        "dedup_by_genome": true,
        "prefer_best_hit": true,
        "protein_id_field": [
            "ID",
            "protein_id",
            "locus_tag"
        ],
        "gene_label_field": [
            "gene",
            "product",
            "Name",
            "locus_tag"
        ],
        "plot_width": 14,
        "include_tree": true
    },
    "codon": {
        "enabled": false,
        "build_codon_alignments": false,
        "cds_id_mode": "after_last_pipe",
        "pal2nal_cmd": "pal2nal.pl"
    },
    "hyphy": {
        "enabled": false,
        "run_hyphy": false,
        "hyphy_bin": "hyphy",
        "hyphy_tests": "RELAX,aBSREL,MEME",
        "hyphy_args": {
            "MEME": [
                "--branches",
                "All"
            ],
            "aBSREL": [
                "--branches",
                "All"
            ],
            "RELAX": [
                "--test",
                "Test"
            ]
        }
    },
    "motifs": {
        "enabled": false,
        "motif_list": [],
        "attention_layers": 4
    },
    "discover": {
        "enabled": false,
        "kmer_size": 5,
        "top_n_peaks": 20,
        "attention_layers": 4
    }
}
```

---

## Section: `inputs`

| Key | Type | Required | Description |
|-----|------|----------|-------------|
| `faa_dir` | string | **Yes** | Path to directory of `.faa` proteome files, or a single merged `.faa` file |
| `hmm_input` | string | **Yes** | Path to directory of `.hmm` profile files, or a single `.hmm` file |
| `cds_dir` | string | No | Directory of nucleotide CDS `.fna` files (one per genome). Required for `codon` step |
| `gtdb_dir` | string | No | Directory containing GTDB-Tk summary TSVs (e.g., `gtdbtk.bac120.summary.tsv`) |
| `taxonomy_file` | string | No | Custom taxonomy TSV with columns `genome` and `lineage` |
| `pfam_dir` | string | No | Directory containing Pfam `.dat` and `.hmm` files for local annotation |

**Proteome naming convention**: Each `.faa` filename should match the genome identifier used in annotation files. E.g., if `GCA_001234.faa` is your proteome, then GenBank file should be `GCA_001234.gbk`.

**Protein header convention for `hmmsearch`**: Protein IDs in the combined proteome are prefixed with `{genome_filename}~` (tilde-separated) to allow genome identity to be recovered from any hit. Example: `GCA_001234.faa~WP_012345.1`.

---

## Section: `output`

| Key | Type | Required | Description |
|-----|------|----------|-------------|
| `outdir` | string | **Yes** | Root directory for all output. Created if it does not exist |

---

## Section: `resources`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `cpu` | int | `8` | Number of CPU threads to use. On Slurm, auto-detected from `$SLURM_CPUS_PER_TASK` |

**Note**: The actual parallelism strategy varies by step:
- `hmmer`: `cpu` individual processes (each HMMER job uses 1 thread)
- `phylo`: `cpu // min(4, cpu//2)` parallel IQ-TREE jobs
- `synteny`: sequential DIAMOND, single-threaded

---

## Section: `workflow`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `start_at` | string | `null` | Start pipeline at this step. `null` = from the beginning |
| `stop_after` | string | `null` | Stop after this step. `null` = run to completion |
| `force` | bool | `false` | Overwrite existing output files for active steps |
| `hmm_manifest` | string | `null` | Path to text file listing HMM names to process (one per line) |

**Valid step names** (in order): `prep`, `hmmer`, `extract`, `embed`, `phylo`, `post`, `synteny`, `codon`, `hyphy`

**Example resume patterns**:
```bash
# Run from phylo onwards
phylofoundry --config config.json --workflow.start_at phylo

# Run only the embed step
phylofoundry --config config.json --workflow.start_at embed --workflow.stop_after embed

# Force redo phylo and post only
phylofoundry --config config.json --workflow.start_at phylo --workflow.stop_after post --workflow.force true
```

---

## Section: `filtering`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `scores_tsv` | string | `null` | TSV with per-HMM score thresholds: `HMM_NAME  threshold` |
| `global_min_score` | float | `25.0` | Minimum bitscore for any hit to be retained. HMM-specific thresholds (from `scores_tsv`) override this per HMM |
| `min_coverage` | float | `0.5` | Minimum required alignment coverage (0.0–1.0). Coverage computed differently for scan vs. search (see Step HMMER) |
| `keep_tbl` | bool | `false` | If `true`, raw HMMER `.tbl` domtblout files are kept on disk. These can be very large; `false` saves disk space |

**Choosing thresholds**: 
- For single-copy markers (e.g., ribosomal proteins): `global_min_score: 30`, `min_coverage: 0.7`
- For enzyme families with paralogs: `global_min_score: 50`, `min_coverage: 0.6`
- For detecting very divergent homologs: `global_min_score: 20`, `min_coverage: 0.3`

---

## Section: `phylo`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `mafft` | bool | `false` | Use MAFFT for alignment instead of `hmmalign` |
| `also_mafft` | bool | `false` | Generate MAFFT alignment in addition to `hmmalign` |
| `mafft_for_tree` | bool | `false` | Use MAFFT alignment for tree building (even if `hmmalign` was primary) |
| `mafft_mode` | string | `"auto"` | MAFFT algorithm: `auto`, `linsi`, `ginsi`, `einsi`, `fftns`, `fftnsi` |
| `no_trim_hmmalign` | bool | `false` | Skip `--trim` when running `hmmalign` (keeps insertion columns) |
| `skip_clipkit` | bool | `false` | Skip ClipKit trimming; use raw alignment for tree building |
| `no_asr` | bool | `false` | Skip ancestral sequence reconstruction in IQ-TREE (saves memory/time) |
| `iq_boot` | int | `1000` | Number of ultrafast bootstrap replicates |
| `combined_tree` | bool | `false` | Combine all HMM hits across the entire run into a single unified tree |
| `iqtree_bin` | string | `"iqtree"` | IQ-TREE binary name or full path (use `"iqtree2"` if installed as `iqtree2`) |

---

## Section: `embeddings`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable protein embedding step |
| `backend` | string | `"esm"` | Embedding backend: `"esm"` (Meta ESM) or `"transformers"` (HuggingFace) |
| `model` | string | `"esm2_t33_650M_UR50D"` | Model name (ESM pretrained name, or HuggingFace model ID/path) |
| `device` | string | `"cuda"` | Compute device: `"cuda"` or `"cpu"` |
| `batch_size` | int | `8` | Sequences per embedding batch. Reduce if CUDA OOM errors occur |
| `repr_layer` | int or null | `null` | Layer to extract representations from. `null` = final layer |
| `pooling` | string | `"mean"` | Pooling strategy. Only `"mean"` is currently implemented |
| `pca_components` | int | `3` | Number of PCA dimensions to retain |
| `write_full_vectors` | bool | `false` | Write full 1280-dim vectors to TSV (warning: very large files) |
| `cluster_embeddings` | bool | `true` | Run HDBSCAN clustering on raw embedding vectors |
| `hdbscan_min_cluster_size` | int | `5` | Minimum cluster size for HDBSCAN. Smaller values find more clusters |

---

## Section: `curate`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable curation step |
| `use_treeshrink` | bool | `true` | Use TreeShrink to identify and remove unusually long branches |
| `use_esm_filter` | bool | `true` | Filter sequences lacking structural embedding proximity |

---

## Section: `post`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable post-processing step |
| `compute_conservation` | bool | `false` | Compute per-site conservation using inverse Shannon entropy |
| `conservation_metric` | string | `"inverse_shannon_uncertainty"` | Metric for conservation (scikit-bio `TabularMSA.conservation()` metric name) |
| `compute_kl` | bool | `false` | Compute per-site KL divergence between clades |
| `clades_tsv` | string | `null` | TSV mapping tip names to clade names. Required for `compute_kl` |
| `kl_pairs` | string | `null` | Comma-separated clade pairs to compare. E.g., `"A:B,A:background"`. If `null`, all pairs computed automatically |

---

## Section: `synteny`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable synteny step |
| `gbk_dir` | string | `null` | Path to directory of GenBank files |
| `gff_dir` | string | `null` | Path to directory of GFF3 files (fallback if GBK not found) |
| `genome_fasta_dir` | string | `null` | Path to genome FASTA files (used for translation fallback) |
| `window_genes` | int | `10` | Genes to extract upstream and downstream of focal gene |
| `max_hits_per_hmm` | int | `50` | Max genomes shown per HMM (to keep plots manageable) |
| `dedup_by_genome` | bool | `true` | Show only best-scoring hit per genome |
| `prefer_best_hit` | bool | `true` | Use `best_hits.competitive.tsv` rather than all filtered hits |
| `protein_id_field` | list | `["ID","protein_id","locus_tag"]` | Annotation fields tried in order to match focal protein |
| `gene_label_field` | list | `["gene","product","Name","locus_tag"]` | Annotation fields tried in order for gene labels |
| `plot_width` | int | `14` | Figure width for pygenomeviz plots |
| `include_tree` | bool | `true` | Order tracks by phylogenetic tree (if available) |

---

## Section: `codon`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable codon alignment step |
| `cds_id_mode` | string | `"after_last_pipe"` | Strategy for matching protein IDs to CDS IDs. Options: `"same"`, `"strip_pipe"`, `"after_last_pipe"` |
| `pal2nal_cmd` | string | `"pal2nal.pl"` | Path to PAL2NAL Perl script |

---

## Section: `hyphy`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable HyPhy selection tests |
| `run_hyphy` | bool | `false` | Specify true to execute HyPhy |
| `hyphy_bin` | string | `"hyphy"` | HyPhy binary name or full path |
| `hyphy_tests` | string | `"RELAX,aBSREL,MEME"` | Comma-separated list of HyPhy tests to run |
| `hyphy_args` | dict | `{...}` | Arguments mapped to each respective HyPhy test |

**Available tests**: `RELAX`, `aBSREL`, `MEME`, `FEL`, `FUBAR`, `BUSTED` (any test supported by your installed HyPhy version).

---

## Section: `motifs`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable ESM-2 attention-based motif scoring |
| `motif_list` | list | `[]` | List of motif strings to score (e.g., `["HPEVY", "HPEVF"]`). Can also be a comma-separated string. |
| `attention_layers` | int | `4` | Number of ESM-2 layers (from the last) to average attention weights over |

**Quick enable via CLI**: `--motifs HPEVY,HPEVF` automatically sets `enabled: true` and populates `motif_list`.

---

## Section: `discover`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable unsupervised motif discovery |
| `kmer_size` | int | `5` | Length of k-mers to extract at attention peaks |
| `top_n_peaks` | int | `20` | Number of top attention delta peaks to report |
| `attention_layers` | int | `4` | Number of ESM-2 layers to average attention over |

**Quick enable via CLI**: `--standard-clade 0 --novel-clade 1` automatically sets `enabled: true`.

**Prerequisite**: The `embed` step must have been run with `cluster_embeddings: true` to produce `clade_assignment.tsv`, which is required for identifying which sequences belong to which clade.

---

## Command-Line Overrides

PhyloFoundry supports several CLI flags that override config values:

```bash
phylofoundry \
  --config config.json \
  --faa_dir /new/proteomes \
  --hmm_dir /new/hmms \
  --outdir /new/output \
  --cpu 32 \
  --start_at embed \
  --stop_after phylo \
  --force \
  --combined \
  --motifs HPEVY,HPEVF \
  --standard-clade 0 \
  --novel-clade 1
```

| Flag | Override | Description |
|------|---------|-------------|
| `--config` | — | Path to config JSON file |
| `--dump_default_config` | — | Print default config and exit |
| `--faa_dir` | `inputs.faa_dir` | Proteome directory or file |
| `--hmm_dir` | `inputs.hmm_input` | HMM directory or file |
| `--outdir` | `output.outdir` | Output directory |
| `--cpu` | `resources.cpu` | Number of CPUs |
| `--start_at` | `workflow.start_at` | Start pipeline at this step |
| `--stop_after` | `workflow.stop_after` | Stop pipeline after this step |
| `--force` | `workflow.force` | Overwrite existing outputs |
| `--combined` | `phylo.combined_tree` | Enable combined tree from all HMMs |
| `--motifs` | `motifs.motif_list` | Comma-separated motifs for attention scoring |
| `--standard-clade` | `discover.standard_clade` | HDBSCAN cluster ID for reference clade |
| `--novel-clade` | `discover.novel_clade` | HDBSCAN cluster ID for novel clade |
