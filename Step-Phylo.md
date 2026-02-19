# Step 5: Phylo — Phylogenetic Inference

This step builds a maximum-likelihood phylogenetic tree for **each HMM protein family** independently. The resulting per-family trees can be used to explore evolutionary relationships, identify lateral gene transfer, and contextualize functional variation.

---

## Overview

```
Input:  fasta_per_hmm/<HMM>.faa  (unaligned sequences)
         │
         ├── Alignment
         │     OPTION A: hmmalign (profile-guided) → .sto → .afa
         │     OPTION B: MAFFT (de novo) → .mafft.fasta
         │
         ├── Trimming (ClipKit)
         │     → alignments_clipkit/<HMM>.clipkit.faa
         │
         └── Tree Inference (IQ-TREE)
               → trees_iqtree/<HMM>.treefile
```

---

## Combined Tree Feature

PhyloFoundry supports generating a **combined macro-tree** representing all sequences across all HMM families simultaneously. 

By setting `phylo.combined_tree: true`, the pipeline will:
1. Aggregate all sequences that passed the `hmmer` step filters across all HMM families.
2. Drop duplicate sequences (if a sequence matched multiple HMMs).
3. Generate a massive multi-family FASTA file.
4. Align the massive set using MAFFT.
5. Trim the massive alignment with ClipKit.
6. Infer a unified phylogenetic tree.

This is computationally intensive for large runs but is incredibly valuable for mapping the overarching divergence of many protein sub-families into a single conceptual framework. The output files are saved under `combined_all_hits.*` in the relevant alignment and tree directories.

---

## Alignment

### Option A: Profile-Guided Alignment (`hmmalign`)

Default mode when `phylo.mafft: false` (the default).

```bash
hmmalign --trim --outformat stockholm -o HMM.sto HMM.hmm HMM.faa
esl-reformat afa HMM.sto > HMM.afa
```

**Mechanism**: Each sequence is aligned to the **reference HMM profile** independently, then all alignments are merged using the profile columns as anchors. This:

- Anchors sequences to **conserved profile positions**, which are biologically meaningful
- Handles sequences with very different lengths more gracefully than progressive alignment
- Is extremely fast (O(n) in number of sequences) since it's a profile-vs-sequence alignment, not an MSA problem
- The `--trim` flag removes positions in the alignment that fall in insertion states of the HMM (positions not in the consensus columns), producing a cleaner alignment

**When to use**: When you have high-confidence reference HMMs built from curated seed alignments (e.g., Pfam, TIGRFAM, or custom reference alignments).

### Option B: De Novo MAFFT Alignment

Enabled with `phylo.mafft: true`.

```bash
mafft {mode_flags} --thread {threads} --quiet input.faa > output.mafft.fasta
```

#### Alignment Mode Selection

| Config `mafft_mode` | MAFFT flags | Algorithm | Best for |
|--------------------|-------------|-----------|----------|
| `auto` | `--auto` | Auto-selects best strategy | General purpose default |
| `linsi` | `--localpair --maxiterate 1000` | L-INS-i (local pairwise, iterative) | Sequences with conserved domains and variable flanks |
| `ginsi` | `--globalpair --maxiterate 1000` | G-INS-i (global pairwise, iterative) | Globally alignable sequences |
| `einsi` | `--genafpair --maxiterate 1000` | E-INS-i (generalized affine gap) | Sequences with multiple conserved regions separated by long gaps |
| `fftns` | `--fftns` | FFT-NS-1 (heuristic) | Speed, large datasets |
| `fftnsi` | `--fftnsi` | FFT-NS-i (iterative) | Balance of speed and accuracy |

**Scientific recommendation**: For **enzyme active site phylogenetics**, `linsi` is preferred because enzyme sequences typically have well-conserved catalytic and substrate-binding motifs flanked by variably-structured loops. `ginsi` is better for ribosomal proteins or other globally conserved markers.

**Also-MAFFT mode**: Set `also_mafft: true` to generate BOTH a MAFFT and hmmalign alignment. Set `mafft_for_tree: true` to use the MAFFT alignment for tree-building even in hmmalign mode.

---

## Alignment Trimming: ClipKit

```bash
clipkit alignment.afa -o alignment.clipkit.faa
```

ClipKit is run with its default **smart-gap** mode. This mode:

1. Calculates the gap score for each column as the fraction of sequences containing a gap
2. **Retains columns** that are parsimony-informative (at least 2 different characters each observed at least twice)
3. **Removes columns** that are neither parsimony-informative nor gapped enough to fail the threshold

Unlike TrimAl's gap-threshold approach (which can remove conserved but gappy positions), ClipKit's parsimony-informativeness criterion ensures that **columns containing real phylogenetic signal are retained**, even if they are gappy.

**Skip trimming**: Use `phylo.skip_clipkit: true` if your alignment is already curated or if you want to use the raw alignment for tree inference.

---

## Tree Inference: IQ-TREE

```bash
iqtree -s alignment.clipkit.faa -m MFP -B 1000 -T {threads} -pre {prefix} -quiet -asr
```

### ModelFinder Plus (`-m MFP`)

IQ-TREE's **ModelFinder Plus** evaluates substitution models by:
1. Testing all models in a predefined model set (LG, WAG, JTT, and others, each with variations like +G, +I, +F, +R)
2. Computing the **Bayesian Information Criterion (BIC)** for each:

```
BIC = -2 * log(L) + k * log(n)

L = maximum likelihood under the model
k = number of free parameters
n = number of characters in the alignment
```

BIC penalizes model complexity — a model must improve the likelihood enough to justify its additional parameters. The model with the **lowest BIC** is selected.

**Example**: If ModelFinder selects `LG+G4+F`:
- **LG**: Le-Gascuel empirical substitution matrix (a 20×20 matrix of amino acid exchange rates)
- **+G4**: 4 discrete gamma rate categories (variation in evolutionary rate across sites)
- **+F**: Empirical amino acid frequencies from the alignment data

### IQ-TREE Tree Search

IQ-TREE performs simultaneous tree topology search and model parameter optimization:

1. **Starting tree**: Neighbor-joining (BioNJ) or random
2. **NNI moves**: Nearest-neighbor interchange on promising subtrees
3. **Perturbation**: Random NNI to escape local optima
4. **Stochastic pruning**: SPR moves for global topology changes
5. **Multiple independent runs**: Best tree across all runs is kept

### Ultrafast Bootstrap (`-B 1000`)

IQ-TREE implements **UFBoot2** (Ultrafast Bootstrap, version 2):

- Bootstrap trees are generated by resampling columns of the alignment with replacement
- The percentage of bootstrap trees that contain a given clade = **bootstrap support**
- UFBoot2 is ~10-40x faster than standard bootstrap
- UFBoot2 corrects the **overconfidence bias** of original UFBoot by adding a stochastic component

**Interpretation**:
- ≥95: Strong support (equivalent to ≥70 in standard bootstrap)
- 80-94: Moderate support
- <80: Weak support — treat cautiously

### Ancestral Sequence Reconstruction (ASR)

When `phylo.no_asr: false` (default), IQ-TREE adds `-asr` to compute **marginal ancestral states**:

- For each internal node in the tree, the most probable ancestral amino acid at each site is estimated
- Uses the **empirical Bayes approach**: integrates over branch lengths and model parameters
- Results stored in `.state` file (per-node amino acid probabilities)

This enables:
- **Ancestral protein resurrection**: synthesize and biochemically characterize ancient protein variants
- **Visualization of state changes**: identify where key functional mutations occurred on the tree
- **Ancestral sequence reconstruction studies**: test hypotheses about the origins of enzymatic functions

---

## Output Files

### `trees_iqtree/<HMM>.treefile`

**Newick format** phylogenetic tree. Tip labels follow the `genome|protein` convention. Internal node labels are **bootstrap support** values (0–100). Branch lengths are in **substitutions per site**.

### `trees_iqtree/<HMM>.iqtree`

Full IQ-TREE report containing:
- Selected substitution model and parameters
- Log-likelihood of the tree
- Tree topology (ASCII art)
- ModelFinder scores for all tested models

### `trees_iqtree/<HMM>.state`

Ancestral sequence file (if ASR was not disabled). Tab-separated file with:
- Node identifier
- Site number
- Amino acid probability distribution at each internal node

---

## Parallelization Details

Tree inference is the most computationally intensive step. PhyloFoundry distributes work efficiently:

```python
threads_per = max(1, min(4, cpu // 2))   # IQ-TREE threads per job
workers = max(1, cpu // threads_per)      # parallel jobs
```

**Example**: With 32 CPUs:
- `threads_per = 4`
- `workers = 8`
- → 8 HMMs processed simultaneously, each IQ-TREE using 4 threads

IQ-TREE's parallelization via multithreading has diminishing returns above ~4-8 threads for most protein alignments. Running many parallel jobs with fewer threads is more efficient than one job with all threads.

---

## Tips

### Minimum Sequences
PhyloFoundry requires ≥3 sequences to run IQ-TREE. With fewer sequences, tree inference is trivial (only one possible tree topology) and is skipped.

### Very Large Alignments
For hundreds or thousands of sequences, `--auto` mode in MAFFT and potentially `--skip_clipkit` may be more practical. Consider using `hmmalign` for families with >500 sequences.

### Checklist for Good Trees
1. ✅ At least 50+ sequences for robust bootstrap values
2. ✅ Alignment covers ≥70% of the model length
3. ✅ ClipKit retains ≥50% of columns
4. ✅ Maximum pairwise distance <3 substitutions/site (over-saturation is a concern)
5. ✅ Bootstrap ≥95 for the clades of interest
