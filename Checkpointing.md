# Checkpointing & Resuming Runs

PhyloFoundry is designed with **fault tolerance** in mind. It uses file-existence-based checkpointing so that any interrupted run can be seamlessly resumed.

---

## How Checkpointing Works

Before processing any unit of work (a genome, an HMM, a tree), PhyloFoundry checks whether the **expected output file** already exists:

```python
if os.path.exists(output_file) and not force:
    return  # skip this task unit
```

The granularity of checkpointing varies by step:

| Step | Checkpoint Unit |
|------|----------------|
| `prep` | `combined_proteomes.faa`, `combined.hmm` |
| `hmmer` | Per-genome `.tbl` (scan); per-HMM `.tbl` (search); `best_hits.competitive.tsv` |
| `extract` | Per-HMM `fasta_per_hmm/<HMM>.faa` |
| `embed` | Per-HMM: `.pca.tsv`, `.umap.tsv`, `.embeddings.npy` (all three must exist) |
| `phylo` | Per-HMM `trees_iqtree/<HMM>.treefile` |
| `post` | `conservation.tsv`, `kl_divergence.tsv`, `mrca_sanity.tsv` (all or none) |
| `synteny` | Per-HMM `synteny/<HMM>/synteny.<HMM>.pdf` |
| `codon` | Per-HMM `codon_alignments/<HMM>.codon.fasta` |
| `hyphy` | Per-HMM-per-test `summary/hyphy/<HMM>.<TEST>.json` |

---

## Scenario A: Pipeline Interrupted

If the pipeline crashes (e.g., power failure, Slurm walltime kill, Ctrl+C):

```bash
# Simply re-run the exact same command
phylofoundry --config config.json
```

PhyloFoundry will:
1. Skip any step whose output already exists
2. Resume processing within partially-completed steps (e.g., continue processing remaining HMMs if the `phylo` step was 60% done)
3. Never overwrite completed work

---

## Scenario B: Adding New Analysis

To add an analysis you didn't run initially:

### Add embeddings to an existing run
```bash
# Edit config.json to set embeddings.enabled = true
phylofoundry --config config.json --workflow.start_at embed --workflow.stop_after embed
```

### Add synteny after phylo
```bash
# Edit config.json to set synteny.enabled = true, gbk_dir = "..."
phylofoundry --config config.json --workflow.start_at synteny --workflow.stop_after synteny
```

### Run post-processing for the first time
```bash
# Requires post.enabled = true and post.clades_tsv if computing KL divergence
phylofoundry --config config.json --workflow.start_at post --workflow.stop_after post
```

---

## Scenario C: Adding New HMMs

To add new HMMs to an existing run without re-running everything:

1. Add new `.hmm` files to your HMM input directory
2. Re-run from the `prep` step to rebuild the combined HMM database

```bash
# Force re-run of prep and hmmer (to pick up new HMMs)
phylofoundry --config config.json \
  --workflow.start_at prep \
  --workflow.stop_after hmmer \
  --workflow.force true
```

3. Then extract, align, and build trees for only the new HMMs by creating a manifest:
```bash
echo "NewHMM1\nNewHMM2" > new_hmms.txt

phylofoundry --config config.json \
  --workflow.start_at extract \
  --workflow.hmm_manifest new_hmms.txt
```

---

## Scenario D: Adding New Genomes

To add new genomes to an existing run:

1. Add new `.faa` files to the proteome directory
2. Re-run `prep` to rebuild the combined proteome (if using `hmmsearch`)
3. Re-run `hmmer` with `force: true` to scan new genomes

```bash
# Force-redo hmmer to get hits for new genomes
phylofoundry --config config.json \
  --workflow.start_at prep \
  --workflow.stop_after hmmer \
  --workflow.force true
```

4. Then re-extract sequences and rebuild trees (old results will be overwritten since new sequences changed the FASTAs):

```bash
phylofoundry --config config.json \
  --workflow.start_at extract \
  --workflow.force true
```

---

## Scenario E: Changing Parameters

### Re-do alignment with a different MAFFT mode

```bash
# Change mafft_mode from "auto" to "linsi" in config.json, then:
phylofoundry --config config.json \
  --workflow.start_at phylo \
  --workflow.stop_after phylo \
  --workflow.force true
```

### Re-do filtering with stricter thresholds

```bash
# Change global_min_score and min_coverage in config.json, then:
phylofoundry --config config.json \
  --workflow.start_at hmmer \
  --workflow.force true
```

### Re-run only specific HMMs

```bash
# Create manifest with only HMMs of interest
echo "CoxA\nCoxB" > focus_hmms.txt

phylofoundry --config config.json \
  --workflow.start_at phylo \
  --workflow.stop_after phylo \
  --workflow.hmm_manifest focus_hmms.txt \
  --workflow.force true
```

---

## The `--force` Flag Behavior

`--force` applies **only within the active step range** (`start_at` to `stop_after`). Steps outside this range are unaffected.

```bash
# force: true applies to phylo and post only, not hmmer or extract
phylofoundry --config config.json \
  --workflow.start_at phylo \
  --workflow.stop_after post \
  --workflow.force true
```

---

## Checking Pipeline State

To see what has already been completed:

```bash
# Count completed trees
ls results/trees_iqtree/*.treefile | wc -l

# Count completed embeddings
ls results/embeddings/*.pca.tsv | wc -l

# Check if main hit table exists
ls -lh results/summary/best_hits.competitive.tsv

# Count HMMs in combined database
grep "^NAME" results/combined.hmm | wc -l
```

---

## Provenance Tracking

Every run saves the **exact configuration** used to `summary/resolved_config.json`. This enables you to:
- Reproduce results on different systems
- Share the exact parameters in publications
- Audit differences between runs

```bash
diff results_run1/summary/resolved_config.json results_run2/summary/resolved_config.json
```
