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
    "prep": {
        "cleanup_combined_faa": false
    },
    "filtering": {
        "scores_tsv": null,
        "global_min_score": 25.0,
        "min_coverage": 0.5,
        "keep_tbl": false,
        "max_evalue": null,
        "use_evalue": false,
        "disable_bitscore_filter": false,
        "disable_coverage_filter": false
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
        "kl_pairs": null,
        "detect_clades_method": null,
        "taxonomy_clade_level": "genus",
        "treecluster_threshold": 0.045,
        "treecluster_method": "max_clade",
        "embedtree_support_min": 80,
        "embedtree_min_size": 5,
        "embedtree_max_size": 5000,
        "embedtree_top_k": 10,
        "embedtree_pcs": 10,
        "embedtree_distance": "euclidean",
        "embedtree_allow_nested": false,
        "embedtree_require_monophyly": true,
        "embedtree_emit_all": false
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
        "protein_id_field": ["ID", "protein_id", "locus_tag"],
        "gene_label_field": ["gene", "product", "Name", "locus_tag"],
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
        "use_detected_clades": true,
        "min_clade_size": 4,
        "label_mode": "crown",
        "relax_label_reference": true,
        "hyphy_args": {
            "MEME": ["--branches", "All"],
            "aBSREL": ["--branches", "All"],
            "RELAX": ["--test", "test", "--reference", "reference"]
        }
    },
    "ha": {
        "enabled": false,
        "method": "middle",
        "layer_mode": "middle",
        "layer_start": null,
        "layer_end": null,
        "agg": "median",
        "call_mode": "percentile",
        "percentile": 0.05,
        "topk": 20,
        "min_sites": 8,
        "max_sites": 60,
        "loc_norm_mode": "max",
        "loc_theta_target_deg": 90,
        "loc_break_adjust": -1
    },
    "motifs": {
        "enabled": false,
        "motif_list": [],
        "attention_layers": 4,
        "use_ha": false
    },
    "discover": {
        "enabled": false,
        "standard_clade": null,
        "novel_clade": null,
        "kmer_size": 5,
        "top_n_peaks": 20,
        "attention_layers": 4,
        "use_ha": false,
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

**Valid step names** (in order): `prep`, `hmmer`, `extract`, `embed`, `phylo`, `curate`, `post`, `synteny`, `codon`, `hyphy`, `score_motifs`, `discover_motifs`

**Example resume patterns**:
```bash
# Run from phylo onwards
phylofoundry --config config.json --workflow.start_at phylo

# Run only the embed step
phylofoundry --config config.json --workflow.start_at embed --workflow.stop_after embed

# Force redo phylo and post only
phylofoundry --config config.json --workflow.start_at phylo --workflow.stop_after post --workflow.force true

# Run only curation
phylofoundry --config config.json --workflow.start_at curate --workflow.stop_after curate
```

---

## Section: `hmmer`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `run_scan` | bool | `true` | Run `hmmscan` (protein → profile database) |
| `run_search` | bool | `true` | Run `hmmsearch` (profile → combined proteome) |

Setting both to `true` maximizes sensitivity. You can disable one search type if your dataset characteristics strongly favor the other (see [Step HMMER](Step-HMMER) for details).

---

## Section: `prep`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `cleanup_combined_faa` | bool | `false` | Remove the combined proteome FASTA after HMMER search to save disk space |

---

## Section: `filtering`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `scores_tsv` | string | `null` | TSV with per-HMM score thresholds: `HMM_NAME	threshold` |
| `global_min_score` | float | `25.0` | Minimum bitscore for any hit to be retained. HMM-specific thresholds (from `scores_tsv`) override this per HMM |
| `min_coverage` | float | `0.5` | Minimum required alignment coverage (0.0–1.0). Coverage computed differently for scan vs. search (see [Step HMMER](Step-HMMER)) |
| `keep_tbl` | bool | `false` | If `true`, raw HMMER `.tbl` domtblout files are kept on disk. These can be very large; `false` saves disk space |
| `max_evalue` | float | `null` | Maximum E-value threshold. If `null`, E-value filtering is not applied |
| `use_evalue` | bool | `false` | Use E-value filtering instead of bitscore |
| `disable_bitscore_filter` | bool | `false` | Completely disable bitscore-based filtering |
| `disable_coverage_filter` | bool | `false` | Completely disable coverage-based filtering |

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
| `use_hmmsearch_alignment` | bool | `false` | Use hmmsearch-derived sequences for alignment instead of the default hmmscan source |
| `keep_all_hits` | bool | `false` | Include all filtered hits, not just competitive best hits |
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
| `write_full_vectors` | bool | `false` | Write full 1280-dim vectors to TSV (warning: very large files). **Required for HA analysis.** |
| `cluster_embeddings` | bool | `true` | Run HDBSCAN clustering on raw embedding vectors |
| `hdbscan_min_cluster_size` | int | `5` | Minimum cluster size for HDBSCAN. Smaller values find more clusters |

---

## Section: `curate`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable curation step |
| `use_treeshrink` | bool | `true` | Use TreeShrink to identify and remove unusually long branches |
| `use_esm_filter` | bool | `true` | Filter sequences lacking structural embedding proximity (requires embed step) |

See [Step Curate](Step-Curate) for full details on the curation algorithms.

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

### Automatic Clade Detection

If a `clades_tsv` is not provided, PhyloFoundry can **automatically** detect clades using several strategies:

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `detect_clades_method` | string | `null` | Auto-detect clades: `null` (disabled), `"taxonomy"`, `"treecluster"`, or `"tree_embed"` |

#### Method: `taxonomy`

Groups tree tips by GTDB taxonomic rank:

| Key | Default | Description |
|-----|---------|-------------|
| `taxonomy_clade_level` | `"genus"` | Taxonomic rank to group by: `"species"`, `"genus"`, `"family"`, `"order"`, `"class"`, `"phylum"`, `"domain"` |

#### Method: `treecluster`

Uses TreeCluster to identify clades based on branch-length distance thresholds:

| Key | Default | Description |
|-----|---------|-------------|
| `treecluster_threshold` | `0.045` | Maximum within-clade distance threshold |
| `treecluster_method` | `"max_clade"` | TreeCluster method: `"max_clade"`, `"avg_clade"`, `"single_linkage_clade"` |

> **Citation**: Balaban M et al. (2019). TreeCluster: Clustering biological sequences using phylogenetic trees. *PLoS ONE*, 14(8): e0221068.

#### Method: `tree_embed`

Combines phylogenetic tree topology with ESM-2 embedding distances for integrated clade detection:

| Key | Default | Description |
|-----|---------|-------------|
| `embedtree_support_min` | `80` | Minimum bootstrap support to consider a clade |
| `embedtree_min_size` | `5` | Minimum number of tips in a clade |
| `embedtree_max_size` | `5000` | Maximum number of tips in a clade |
| `embedtree_top_k` | `10` | Number of top embedding-divergent clades to report |
| `embedtree_pcs` | `10` | Number of PCA dimensions for embedding distance |
| `embedtree_distance` | `"euclidean"` | Distance metric: `"euclidean"` or `"cosine"` |
| `embedtree_allow_nested` | `false` | Allow nested clades in results |
| `embedtree_require_monophyly` | `true` | Require clades to be monophyletic |
| `embedtree_emit_all` | `false` | Emit all candidate clades, not just top-k |

Output from auto-detection is written to `summary/detected_clades.tsv`, which can then be used by downstream steps (`hyphy`, `discover`).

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
| `build_codon_alignments` | bool | `false` | Actually build codon alignments (both `enabled` and this must be `true`) |
| `cds_id_mode` | string | `"after_last_pipe"` | Strategy for matching protein IDs to CDS IDs. Options: `"same"`, `"strip_pipe"`, `"after_last_pipe"` |
| `pal2nal_cmd` | string | `"pal2nal.pl"` | Path to PAL2NAL Perl script |

---

## Section: `hyphy`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable HyPhy selection tests |
| `run_hyphy` | bool | `false` | Actually execute HyPhy (both `enabled` and this must be `true`) |
| `hyphy_bin` | string | `"hyphy"` | HyPhy binary name or full path |
| `hyphy_tests` | string | `"RELAX,aBSREL,MEME"` | Comma-separated list of HyPhy tests to run |
| `use_detected_clades` | bool | `true` | Use auto-detected clades from `detected_clades.tsv` for clade-aware labeling. If `false`, runs unlabeled tests. |
| `min_clade_size` | int | `4` | Minimum number of tips in a clade for it to be tested |
| `label_mode` | string | `"crown"` | Branch labeling strategy: `"crown"` (only clade members) or `"stem"` (clade members + stem branch) |
| `relax_label_reference` | bool | `true` | Label the reference (non-test) branches for RELAX analysis |
| `hyphy_args` | dict | `{...}` | Arguments mapped to each respective HyPhy test |

**Available tests**: `RELAX`, `aBSREL`, `MEME`, `FEL`, `FUBAR`, `BUSTED` (any test supported by your installed HyPhy version).

### Clade-Aware HyPhy Analysis

When `use_detected_clades: true`, PhyloFoundry automatically labels the phylogenetic tree with clade annotations from `detected_clades.tsv` (produced by the `post` step's auto-detection). This enables clade-specific selection tests:

- **RELAX**: Tests whether a specific clade has experienced relaxed or intensified selection compared to the rest of the tree
- **aBSREL**: Tests individual branches within a clade for episodic positive selection
- **MEME**: Tests individual sites for episodic positive selection on clade-associated branches

The `label_mode` controls how branches are labeled:
- `"crown"`: Only terminal branches leading to clade members are labeled. Best for testing selection at the tips.
- `"stem"`: Clade branches plus the stem branch (the branch leading to the MRCA of the clade) are labeled. Better for detecting selection at the origin of a clade.

---

## Section: `ha`

High-Attention site analysis settings. PhyloFoundry supports two HA methods: the default **middle-third** layer aggregation, and the data-driven **LoC** (Layer of Convergence) method that uses piecewise-linear fitting to find the optimal layer per sequence. See [Step HA Sites](Step-HA-Sites) for full documentation.

| Key | Type | Default | Options | Description |
|-----|------|---------|---------|-------------|
| `enabled` | bool | `false` | `true`, `false` | Enable HA site computation |
| `method` | string | `"middle"` | `"middle"`, `"loc"` | HA algorithm: `"middle"` uses middle-third layer aggregation; `"loc"` uses Layer-of-Convergence piecewise-linear fitting |
| `layer_mode` | string | `"middle"` | `"middle"`, `"range"` | Layer range selection (only for `method="middle"`): `"middle"` selects the middle third; `"range"` uses explicit `layer_start`/`layer_end` |
| `layer_start` | int or null | `null` | 0–32 | Start layer (0-indexed, inclusive). Required if `layer_mode="range"` |
| `layer_end` | int or null | `null` | 1–33 | End layer (0-indexed, exclusive). Required if `layer_mode="range"` |
| `agg` | string | `"median"` | `"median"`, `"mean"` | Aggregation across layers (only for `method="middle"`) |
| `call_mode` | string | `"percentile"` | `"percentile"`, `"topk"` | Site selection mode (only for `method="middle"`) |
| `percentile` | float | `0.05` | 0.0–1.0 | Fraction of positions to select (top N%) |
| `topk` | int | `20` | Positive integer | Fixed number of top positions (used when `call_mode="topk"`) |
| `min_sites` | int | `8` | Positive integer | Minimum number of HA sites per sequence |
| `max_sites` | int | `60` | Positive integer | Maximum number of HA sites per sequence |
| `loc_norm_mode` | string | `"max"` | `"max"`, `"sum"` | Normalization for LoC: `"max"` scales to [0,1]; `"sum"` is L1 normalization. Only used when `method="loc"` |
| `loc_theta_target_deg` | float | `90` | 0–180 | Target angle (degrees) between the two PWLF segments. 90° = sharp elbow. Only used when `method="loc"` |
| `loc_break_adjust` | int | `-1` | Any integer | Offset applied to the PWLF breakpoint rank. Negative = more conservative (fewer sites). Only used when `method="loc"` |

> **Note**: The `loc` method requires the `pwlf` package. Install with `pip install phylofoundry[attention]`.

---

## Section: `motifs`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | `false` | Enable ESM-2 attention-based motif scoring |
| `motif_list` | list | `[]` | List of motif strings to score (e.g., `["HPEVY", "HPEVF"]`). Can also be a comma-separated string. |
| `attention_layers` | int | `4` | Number of ESM-2 layers (from the last) to average attention weights over |
| `use_ha` | bool | `false` | Use HA-derived metrics alongside attention scoring |

**Quick enable via CLI**: `--motifs HPEVY,HPEVF` automatically sets `enabled: true` and populates `motif_list`.

---

## Section: `discover`

| Key | Type | Default | Options | Description |
|-----|------|---------|---------|-------------|
| `enabled` | bool | `false` | `true`, `false` | Enable unsupervised motif discovery |
| `standard_clade` | string/int | `null` | Clade ID/name or `null` | Manually specify reference clade. `null` = 1-vs-all mode. |
| `novel_clade` | string/int | `null` | Clade ID/name or `null` | Manually specify focal clade. `null` = 1-vs-all mode. |
| `kmer_size` | int | `5` | Positive integer | Length of k-mers to extract at attention peaks |
| `top_n_peaks` | int | `20` | Positive integer | Number of top attention delta peaks to report |
| `attention_layers` | int | `4` | Positive integer | Number of ESM-2 layers to average attention over |
| `use_ha` | bool | `false` | `true`, `false` | Enable HA-enrichment analysis alongside motif discovery |
| `ha_window` | int | `9` | Positive odd integer | Sliding window size for HA delta smoothing |
| `ha_delta_min` | float | `0.2` | 0.0–1.0 | Minimum smoothed HA delta to call an HA hub |
| `ha_gap_frac_max` | float | `0.6` | 0.0–1.0 | Maximum gap fraction to retain an HA hub |

### `discover.candidates` Subsection

Candidate residue scoring integrates HA enrichment, amino acid shifts, and Jensen-Shannon divergence into a single composite score per MSA column. See [Candidate Residue Scoring](Step-ASR-and-Motifs#candidate-residue-scoring) for full algorithm details.

| Key | Type | Default | Options | Description |
|-----|------|---------|---------|-------------|
| `enabled` | bool | `true` | `true`, `false` | Enable candidate residue scoring. **On by default** when HA is available. |
| `min_delta_ha` | float | `0.1` | 0.0–1.0 | Minimum HA delta to pass gating |
| `min_cons_frac` | float | `0.6` | 0.0–1.0 | Minimum consensus fraction for AA shift detection |
| `max_gap_frac` | float | `0.6` | 0.0–1.0 | Maximum allowed gap fraction at a column |
| `w_delta_ha` | float | `1.0` | ≥ 0 | Weight for HA delta in composite score |
| `w_aa_shift` | float | `1.0` | ≥ 0 | Weight for AA shift strength in composite score |
| `w_js` | float | `0.5` | ≥ 0 | Weight for Jensen-Shannon divergence in composite score |
| `top_n` | int | `200` | Positive integer | Max candidate residues to report per clade |

### Discovery Modes

**1-vs-All mode** (default when `standard_clade` and `novel_clade` are both `null`): Iterates over every HDBSCAN cluster and detected clade. For each focal clade, it compares the attention profiles against all other sequences combined. This mode provides a comprehensive, unbiased survey of all clades.

**Manual mode** (when both are specified): Compares `novel_clade` against `standard_clade` only. Use when you have a specific hypothesis about which clades to compare.

**Prerequisite**: The `embed` step must have been run with `cluster_embeddings: true` to produce `clade_assignment.tsv`.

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
| `--standard-clade` | `discover.standard_clade` | Reference clade ID for motif discovery |
| `--novel-clade` | `discover.novel_clade` | Novel clade ID for motif discovery |
