# Frequently Asked Questions

---

## General

### Q: What is the difference between `hmmscan` and `hmmsearch`? Why run both?

**A:** Both tools search for matches between HMM profiles and protein sequences, but they operate in opposite directions:

- **`hmmscan`** queries each protein against a **database of HMMs** — it finds all profiles that match a given protein
- **`hmmsearch`** queries a single **HMM profile against a database of proteins** — it finds all proteins that match a specific HMM

The key scientific reason to run both is **sensitivity and specificity**:
- `hmmscan` excels at resolving which HMM best explains a protein (important for competitive assignment)
- `hmmsearch` is better at detecting rare genes because it searches exhaustively against all proteins at once
- Together, they provide maximum sensitivity for gene detection and maximum specificity for functional assignment

### Q: What does "competitive" HMM assignment mean?

**A:** "Competitive" means each protein is assigned to **at most one HMM** — the one with the highest bitscore, after filtering. If a protein hits multiple HMMs, only the top hit is retained. This prevents multi-domain proteins from being double-counted and gives a clean one-protein-per-family table for downstream analysis.

### Q: Why does the pipeline use both hmmalign and MAFFT? When should I use each?

**A:** 
- **hmmalign** (profile-guided) is faster and anchors sequences to conserved HMM positions. Best when your HMM was built from a curated seed alignment (like Pfam or TIGRFAM). Only works when the HMM `NAME` matches your filename.
- **MAFFT** (de novo) performs a fresh multiple sequence alignment without a reference. Better for exploratory analysis, custom protein families, or when sequences are too divergent for the reference HMM to align well.

Use `mafft: true` if you're working with highly divergent sequences or if your HMM is a broad family model.

### Q: How many bootstrap replicates do I need?

**A:** PhyloFoundry defaults to 1000 UFBoot2 replicates. In practice:
- 1000 replicates is the standard for publications
- 500 replicates provides nearly identical results but runs faster
- For exploratory runs, 100 replicates (plus `-bnni` in IQ-TREE) may be sufficient
- Values ≥95 are generally considered "strongly supported" with UFBoot2

### Q: Can I use PhyloFoundry with nucleotide sequences instead of proteins?

**A:** No. PhyloFoundry is designed exclusively for **protein sequences**. All tools (HMMER, MAFFT, IQ-TREE protein models, ESM2) operate on amino acid sequences. For nucleotide-level analysis, the `codon` and `hyphy` steps operate on coding sequences derived from the protein analysis.

---

## Inputs

### Q: My protein headers have long descriptions with spaces. Will this cause problems?

**A:** PhyloFoundry uses the first whitespace-delimited token as the protein ID. Everything after the first space is ignored. Long descriptions shouldn't cause problems, but pipe characters `|` have special meaning in the pipeline's ID convention (`genome|protein`), so avoid having them in ids beyond the first pipe if using them as delimiters.

### Q: How do I handle multi-genome FASTA files (where one `.faa` contains proteins from multiple genomes)?

**A:** PhyloFoundry assumes **one `.faa` file = one genome**. If you have a merged FASTA, split it by genome first. You can use a tool like `seqkit split` or a simple Python script to separate sequences by their header prefix.

### Q: My HMM file has `NAME  MyHMM` but my file is called `myfamily.hmm`. Will this break?

**A:** When using `hmmalign` (the default), PhyloFoundry maps HMM names from the `NAME` field and uses these to find alignment files. If the `NAME` field doesn't match the filename stem, `hmmalign` won't know which HMM to use. **Solution**: Either rename the `.hmm` file to match the `NAME` field, or set `phylo.mafft: true` to use MAFFT instead.

### Q: What if a genome has multiple proteins that match the same HMM?

**A:** PhyloFoundry's competitive resolution assigns **at most one HMM per protein**, but multiple proteins in the same genome can win the same HMM. This is expected — paralogs naturally both match the same HMM. Both will appear in `best_hits.competitive.tsv` and will be included in the per-HMM phylogenetic tree. The synteny step has a `dedup_by_genome` option to show only the best-scoring hit per genome in synteny plots.

---

## HMMER & Filtering

### Q: What bitscore threshold should I use?

**A:** There's no universal answer — it depends on the HMM and the divergence of your protein set. General guidelines:

| Scenario | Suggested `global_min_score` |
|----------|------------------------------|
| Single-copy universal marker genes | 30–50 |
| Well-characterized enzyme family | 40–80 |
| Detecting remote homologs in divergent organisms | 20–30 |
| Strict specificity (fewer false positives) | 80–100 |

Always examine the score distribution of your hits. A clear bimodal distribution (real hits vs. noise) will guide you to the appropriate threshold.

### Q: What does `delta_bitscore` measure, and when should I worry about it?

**A:** `delta_bitscore` is the margin between the best HMM hit and the second-best for a given protein. A **small delta** (<5 bits) means two HMMs explain the protein almost equally well — the assignment may be ambiguous. These cases are worth investigating manually: was the protein annotated correctly? Does it span a domain boundary between two families?

### Q: Why is min_coverage calculated differently for hmmscan vs hmmsearch?

**A:** This is a subtle but important difference:
- In `hmmscan`, the protein is the **query** → coverage = alignment length / protein length
- In `hmmsearch`, the protein is the **target** → coverage = alignment length / protein length (of the target)

Both measure how much of the protein aligns to the HMM, just from different computational perspectives. The biological meaning is the same: what fraction of the protein was aligned.

---

## Phylogenetics

### Q: IQ-TREE selected model `LG+G4+F` — what does this mean?

**A:** 
- **LG**: Le-Gascuel substitution matrix — a set of 20×20 exchange rates between amino acids, derived empirically from >2000 protein alignments
- **+G4**: 4-category discrete gamma distribution of substitution rates across sites. Different columns evolve faster or slower, modeled with a gamma shape parameter α
- **+F**: Amino acid frequencies estimated from the data (empirical frequencies) rather than from the LG model's own frequency vector

This model is one of the most commonly selected for diverse protein families.

### Q: My tree has very long branches for some sequences. Should I be concerned?

**A:** Long branches can indicate:
1. **Real evolutionary distance**: The sequence is genuinely divergent from the rest
2. **Long-branch attraction artifact**: Fast-evolving sequences may cluster together spuriously (a well-known phylogenetic artifact)
3. **Contamination or misassembly**: A foreign sequence in your dataset
4. **HMM false positive**: A protein that shouldn't have been included

Check: Is the long-branch protein actually well-aligned in the ClipKit output? Does it have a high bitscore and delta_bitscore? If the alignment is poor for that sequence, consider excluding it.

### Q: How do I visualize the phylogenetic trees?

**A:** PhyloFoundry outputs standard **Newick format** trees. They can be opened in:
- **iTOL** (https://itol.embl.de/) — web-based, excellent for annotating with metadata
- **FigTree** — desktop application, good for checking bootstrap values
- **ggtree** (R package) — programmatic, publication-quality
- **ETE3** (Python) — programmatic tree manipulation and visualization
- **Dendroscope** — fast viewer for very large trees

### Q: What does ASR (Ancestral Sequence Reconstruction) output? How do I use it?

**A:** The `.state` file from IQ-TREE contains, for each internal node, the probability distribution across all 20 amino acids at each alignment site. The most probable amino acid at each position is the reconstructed ancestral sequence.

To extract ancestral sequences:
```python
# Simple extraction of most probable state
import pandas as pd
df = pd.read_csv("CoxA.state", sep="\t", comment="#")
# Pivot to get ancestral sequences per node
ancestral = df.pivot(index="Node", columns="Site", values="State")
```

You can then synthesize reconstructed ancient proteins and biochemically characterize them — a field called **ancestral protein resurrection**.

---

## Embeddings

### Q: I get CUDA out-of-memory errors during embedding. How do I fix this?

**A:** Reduce `embeddings.batch_size`. Start with 1 for very large proteins:
```json
"embeddings": {
    "batch_size": 1,
    "device": "cuda"
}
```

If still failing, switch to CPU (`"device": "cpu"`). The embedding will be slower but won't run out of VRAM.

### Q: Why is UMAP missing from my outputs?

**A:** UMAP requires the `umap-learn` package. Install it:
```bash
conda install -c conda-forge umap-learn
# or
pip install umap-learn
```

If `umap-learn` is not installed, PhyloFoundry prints a warning and skips UMAP without failing.

### Q: What is `write_full_vectors`? Should I enable it?

**A:** When `true`, PhyloFoundry writes a TSV containing the full **1280-dimensional embedding vector** for each protein. This is huge — for a family with 500 proteins, it's a 500×1280 matrix of floats.

Enable it only if:
- You plan to use the raw embeddings for downstream ML (e.g., training a classifier)
- You want to compute custom distance metrics or run your own dimensionality reduction

For most users, the PCA and UMAP TSVs are sufficient.

---

## Post-processing

### Q: How do I define clades for KL divergence analysis?

**A:** Create a TSV file with two columns: `clade_name` and `tip`. The tip must exactly match the tip label in the IQ-TREE newick file. You can extract tip labels with:

```bash
# Grep tip labels from newick (quick & dirty)
cat CoxA.treefile | tr ',' '\n' | grep -oP '[^()\[\],;:]+(?=:)' | sort > tips.txt
```

Or in Python:
```python
from Bio import Phylo
t = Phylo.read("CoxA.treefile", "newick")
tips = [c.name for c in t.get_terminals()]
```

Then group tips into clades based on your scientific question.

### Q: What does the MRCA sanity check tell me?

**A:** It confirms that your defined clade forms a **monophyletic group** in the phylogenetic tree (all members share a common ancestor not shared with non-members). If tips are scattered non-monophyletically, the MRCA of your group encompasses many non-members — suggesting gene transfers, paralogy, or incorrect tip assignments.

---

## HPC & Performance

### Q: The pipeline finished but the job used only half my requested CPUs?

**A:** PhyloFoundry's parallelism has theoretical limits:
- In `hmmer`, max parallelism = number of genomes (for scan) or number of HMMs (for search)
- In `phylo`, max parallelism = number of HMMs ÷ threads_per_job (default: 4)
- In `synteny`, DIAMOND runs single-threaded per HMM

If you have more CPUs than HMMs × 4, some CPUs will be idle. This is expected.

### Q: How much memory does PhyloFoundry need?

**A:** Memory depends on:
- **hmmer step**: Low (≤4GB for typical datasets)
- **phylo step**: Moderate — IQ-TREE needs ~1-4GB per tree for large alignments
- **embed step**: High — ESM2 (650M) requires ~4GB VRAM on GPU, or ~20GB RAM on CPU
- **Overall**: 32–128GB RAM for large multi-genome studies; 256GB if running large ESM2 models on CPU

### Q: Can I run multiple PhyloFoundry instances simultaneously (different HMM manifests)?

**A:** Yes, as long as they write to **different output directories** (`outdir`). The only shared resource is the input data. Make sure each instance uses a non-overlapping set of HMMs (via `hmm_manifest`) to avoid file conflicts in shared output directories.

---

## Outputs & Interpretation

### Q: I have 200 genomes but only 150 are in `best_hits.competitive.tsv`. Why?

**A:** Genomes absent from the hit table had no proteins that passed both the bitscore and coverage filters for any HMM. This could mean:
1. These organisms genuinely lack the queried protein families (e.g., obligate fermenters may lack respiratory chain components)
2. The protein is highly divergent in those genomes, falling below the bitscore threshold
3. There was an issue with the genome file format

Check: Are the missing genomes in the `hmmscan_tbl/` files (if `keep_tbl: true`)? Do they have lower scores that fall below `global_min_score`?

### Q: What do I do with `best_hits.with_taxonomy.tsv`?

**A:** This file merges GTDB phylogenomic classification with functional hits. Typical uses:
- Group hits by phylum/class and count occurrences
- Compare functional gene presence/absence across taxonomic groups
- Filter results to specific lineages of interest
- Feed into ecological analysis pipelines

```python
import pandas as pd
df = pd.read_csv("best_hits.with_taxonomy.tsv", sep="\t")

# Count HMM families per class
df["class"] = df["taxonomy"].str.extract(r"c__([^;]+)")
table = df.groupby(["hmm", "class"]).size().unstack(fill_value=0)
```

### Q: How should I cite PhyloFoundry?

**A:** When publishing results generated with PhyloFoundry, also cite the underlying tools:
- **HMMER**: Eddy SR (2011). Accelerated Profile HMM Searches. PLoS Computational Biology. 7(10): e1002195.
- **MAFFT**: Katoh K, Standley DM (2013). MAFFT Multiple Sequence Alignment Software. Molecular Biology and Evolution. 30(4): 772-780.
- **ClipKit**: Steenwyk JL et al. (2020). ClipKIT: A multiple sequence alignment trimming software for accurate phylogenomic inference. PLoS Biology.
- **IQ-TREE**: Minh BQ et al. (2020). IQ-TREE 2: New Models and Methods for Phylogenetic Inference. Molecular Biology and Evolution. 37(5): 1530-1534.
- **ESM2**: Lin Z et al. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 379(6637): 1123-1130.
- **HyPhy**: Pond SLK et al. (2020). HyPhy 2.5 - A Customizable Platform for Evolutionary Hypothesis Testing. Molecular Biology and Evolution.
- **DIAMOND**: Buchfink B et al. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. Nature Methods.

---

## Codon Alignments & PAL2NAL

### Q: PAL2NAL produces empty output files for all my HMMs. What's wrong?

**A:** The most common cause is a **stop codon mismatch**. ClipKit removes terminal `*` characters from the protein alignment, but the CDS nucleotide file retains the stop codon (TAA/TAG/TGA). PAL2NAL verifies that the CDS translates to match the protein — when the protein has no stop but the CDS does, this verification fails silently (producing empty output with no error message).

PhyloFoundry v0.1.0+ automatically handles this by stripping `*` from the protein alignment and trimming terminal stop codons from CDS before passing them to PAL2NAL. If you're still seeing empty output, check:

1. **Are CDS files present** in `inputs.cds_dir` for the genomes in question?
2. **Do CDS headers match protein headers?** Check the `cds_id_mode` setting and review warning messages in stderr.
3. **Do the CDS translate correctly?** Some CDS files contain gene fragments or frameshifted sequences.

### Q: I upgraded PhyloFoundry but still have empty codon alignments from a previous run. Do I need to re-run everything?

**A:** No. Use `--start_at codon --stop_after codon --force` to only re-run the codon step with the new stop codon handling:

```bash
phylofoundry --config config.json --start_at codon --stop_after codon --force
```

---

## ASR & Ancestral Embedding

### Q: The combined UMAP shows ancestral sequences clustered in a single area. What does this mean?

**A:** This is common and biologically meaningful. If most ancestral sequences cluster together (and separately from modern proteins), it suggests the ancestral protein occupied a **distinct functional space** that diversified into multiple modern forms. The ancestral cluster represents the "root" of the functional radiation.

If ancestral sequences are scattered across modern clusters, it suggests the functional diversity already existed in the ancestors, and modern clades inherited rather than evolved their functional specialization.

### Q: Why are some ancestral sequences labeled with `X` residues?

**A:** `X` is substituted when the IQ-TREE `.state` file lacks a posterior probability for a particular site at a particular node. This can occur at:
- Positions with many gaps in the alignment (ambiguous reconstruction)
- Very deep nodes near the root (limited phylogenetic signal)
- Sites where the substitution model assigns roughly equal probability to multiple amino acids

These positions should be interpreted cautiously.

---

## Motif Scoring & Discovery

### Q: How do I choose which motifs to score?

**A:** Use motifs that are biologically important for your protein family. Good candidates include:
- **Known active site sequences** (e.g., `HPEVY` for cytochrome c oxidase binuclear center)
- **Conserved binding motifs** (e.g., `CXXC` for redox-active cysteines)
- **Literature-reported variants** (e.g., both `HPEVY` and `HPEVF` to compare standard vs. novel)

### Q: How do I choose `standard_clade` and `novel_clade` for motif discovery?

**A:** First, run the pipeline through the `embed` step with HDBSCAN clustering enabled. Then inspect `summary/clade_assignment.tsv` and the UMAP clustered plot to identify which cluster IDs correspond to reference (well-characterized) and novel (understudied) groups. Use those integer IDs as `--standard-clade` and `--novel-clade`.

### Q: Motif scoring runs very slowly or runs out of GPU memory. Why?

**A:** Motif scoring and discovery require extracting full **attention matrices**, which scale as `O(seq_len²)` in GPU memory — much more expensive than embedding (which only requires the final-layer representations). For a 500-residue protein, the attention tensor is `(1, 33, 20, 502, 502)` ≈ 660 million float values.

Solutions:
- Reduce `batch_size` to `1` (attention extraction is already per-sequence)
- Use a **smaller ESM model** (e.g., `esm2_t12_35M_UR50D`) for attention — attention patterns are surprisingly consistent across model sizes
- Reduce `attention_layers` from 4 to 2 (fewer layers = less memory)
- Fall back to CPU (`device: cpu`) — slower but unlimited memory

### Q: What does `1-vs-all` motif discovery mean? Do I still need to specify `standard_clade` and `novel_clade`?

**A:** By default (when both `standard_clade` and `novel_clade` are `null`), PhyloFoundry uses **1-vs-all** mode: it iterates over every HDBSCAN cluster and every auto-detected clade, comparing each one against all other sequences combined. This is fully automated and does not require any user input.

If you want to compare only **two specific clades**, you can set both `standard_clade` and `novel_clade` to the desired cluster IDs or clade names.

---

## Curate

### Q: When should I enable the curate step? Is it safe?

**A:** Enable curation when you're working with large datasets (especially MAGs) that may contain contaminated or misassembled genomes. The curate step is **non-destructive** — it backs up all original files (trees, FASTAs, alignments) as `*.raw.*` copies before applying any modifications. You can always restore the originals.

### Q: TreeShrink failed for some HMMs. Is this a problem?

**A:** TreeShrink may fail silently for very small trees (fewer than 4 tips). A warning is printed to stderr and the step is skipped for that HMM. This is not a problem — the original tree is preserved unchanged.

### Q: The ESM filter removed too many sequences. What can I adjust?

**A:** The ESM filter uses DBSCAN with ε=0.3 and cosine distance. This threshold is empirically tuned for ESM-2 embeddings. If it is too aggressive, disable it with `"use_esm_filter": false` and rely only on TreeShrink. Alternatively, inspect the UMAP plots from the embed step to check whether the removed sequences are genuinely outliers.

---

## High-Attention (HA) Sites

### Q: What does an HA site represent biologically?

**A:** HA sites are positions where ESM-2's self-attention mechanism directs a disproportionate amount of attention to a particular residue. Biologically, these tend to correspond to **structurally central positions** — catalytic residues, metal-binding sites, core hydrophobic contacts, and allosteric nodes. Think of HA sites as positions that the entire protein "pays attention to."

### Q: Which layer range should I use for HA analysis?

**A:** The default `"middle"` mode (middle third of layers, ~layers 11–22 for 33-layer ESM-2) is recommended for first-pass analysis. The `"loc"` (Layer of Convergence) mode is data-driven — it uses piecewise-linear fitting (PWLF) to find the single layer per sequence where attention converges from diffuse to concentrated. Use `"loc"` when:
- Working with multi-domain proteins that may converge at different layers
- You want adaptive per-sequence calling rather than a fixed layer range
- You’re publishing and want to report the LoC layer for each sequence

Note that `"loc"` requires the `pwlf` package: `pip install phylofoundry[attention]`.

### Q: What are candidate residues and how do they differ from HA hubs?

**A:** Candidate residues and HA hubs both identify structurally interesting positions, but use different scoring:

- **HA hubs** are contiguous regions where the focal clade has significantly more HA sites than the rest (smoothed HA delta > threshold). Pure attention-based.
- **Candidate residues** integrate three orthogonal signals into a composite score: HA delta, amino acid shift strength (whether the consensus AA changes between clades), and Jensen-Shannon divergence (how different the AA distributions are). This combined approach better identifies positions that are both structurally important *and* biochemically substituted.

Candidate residue scoring is enabled by default when HA is available (`discover.candidates.enabled: true`).

---

## Clade-Aware Analysis

### Q: How does auto clade detection work? Which method should I choose?

**A:** PhyloFoundry supports three auto-detection methods via `post.detect_clades_method`:

1. **`taxonomy`** — Groups tips by GTDB taxonomic rank. Best when you have GTDB annotations and want taxonomic-level comparisons.
2. **`treecluster`** — Identifies clades from tree branch lengths alone (no external data needed). Best for quick phylogenetic clustering.
3. **`tree_embed`** — Combines tree topology with ESM-2 embeddings to find clades that are both monophyletic and functionally divergent. Most sophisticated but requires the embed step.

### Q: How do I enable clade-aware HyPhy analysis?

**A:** Set `hyphy.use_detected_clades: true` (which is the default) and make sure the `post` step has run with a `detect_clades_method` or you provide a manual `clades_tsv`. PhyloFoundry will automatically label tree branches for RELAX, aBSREL, and MEME tests based on the detected clades. Each clade is tested independently against the rest of the tree.

