# Step 8 & 9: Codon Alignments and Selection Analysis

These optional steps extend phylogenetic analysis to the **codon (nucleotide) level**, enabling molecular evolutionary analyses that test for natural selection.

---

## Step 8: Codon — PAL2NAL Codon Alignments

### Scientific Background

Protein-level phylogenetics can only detect that sequences differ; it cannot distinguish **synonymous** substitutions (silent, at the DNA level) from **nonsynonymous** substitutions (changing the amino acid). This distinction is crucial for understanding selection:

- **Synonymous substitutions (dS)**: change the codon but not the amino acid; largely neutral, accumulate at the neutral rate
- **Nonsynonymous substitutions (dN)**: change the amino acid; under selection pressure

The **ω ratio (dN/dS)** is the primary metric for detecting selection:

| ω | Biological interpretation |
|---|--------------------------|
| ω < 1 | Purifying (negative) selection — amino acid changes are deleterious |
| ω = 1 | Neutral evolution — no selection on amino acids |
| ω > 1 | Positive (Darwinian) selection — amino acid changes are advantageous |

### Why Codon Alignments Are Required

Codon analyses require that homologous **codons** (not just residues) are aligned. Inserting or removing even one nucleotide would shift the reading frame catastrophically. PAL2NAL solves this by mapping the protein alignment's gap structure onto the underlying nucleotides.

#### Input Requirements

1. **Protein alignment** (from `alignments_clipkit/<HMM>.clipkit.faa` or similar)
2. **CDS nucleotide sequences** (`.fna` format in `inputs.cds_dir`)
   - These should be the raw coding sequences **without stop codons** (or with, PAL2NAL handles it)
   - Must have matching identifiers to the protein sequences

### PAL2NAL Process

```bash
pal2nal.pl protein.aln.faa cds_sequences.fna -output fasta -nogap -nomismatch > codon_alignment.fasta
```

PAL2NAL:
1. Reads the protein multiple sequence alignment (`.faa`)
2. Finds the corresponding CDS sequence in the nucleotide file for each sequence
3. **Verifies the CDS translates to match the protein sequence** (this is the step that fails if stop codons mismatch)
4. Maps each aligned amino acid back to its three-nucleotide codon
5. Inserts three `---` gap characters wherever the protein alignment has a `-`
6. Outputs a nucleotide alignment of codons

The result is a codon alignment where:
- Each aligned column triplet encodes one codon
- The alignment length is exactly 3× the protein alignment length (minus any columns lost)

### Stop Codon Handling (Critical Fix)

A common source of **silent PAL2NAL failures** (empty output, no error message) is stop codon mismatch:

| Sequence Type | Contains Stop Codon? | After ClipKit Trimming |
|--------------|---------------------|------------------------|
| Protein (`.faa`) | Terminal `*` character | `*` is **removed** by ClipKit |
| CDS (`.cds.fna`) | Terminal TAA/TAG/TGA codons | **Not affected** by ClipKit |

When PAL2NAL verifies that the CDS translates to match the protein alignment, it encounters:
- Protein alignment: `...MVKL` (no stop — ClipKit removed `*`)
- CDS sequence: `...ATGGTGAAACTGTAA` (TAA stop codon present)

The translation verification fails silently and PAL2NAL produces an empty output file.

**PhyloFoundry's solution**: Before calling PAL2NAL, the `codon.py` module:

1. **Strips `*` from the protein alignment** — removes trailing `*` and any internal `*` characters
2. **Trims terminal stop codons from CDS** — removes the last 3 nucleotides if they are TAA, TAG, or TGA
3. Writes cleaned sequences to **temporary files** that PAL2NAL can process
4. Runs PAL2NAL with `-nogap -nomismatch` flags for additional robustness
5. Validates that output is non-empty; warns and continues if PAL2NAL still fails
6. **Cleans up temporary files** after completion

```python
# From codon.py — stop codon stripping
def _strip_stop_from_protein(seq: str) -> str:
    seq = seq.rstrip("-").rstrip("*").rstrip("-")
    return seq.replace("*", "")

def _trim_stop_codon_from_cds(seq: str) -> str:
    seq = seq.rstrip()
    if len(seq) >= 3 and seq[-3:].upper() in {"TAA", "TAG", "TGA"}:
        return seq[:-3]
    return seq
```

The `-nogap` flag tells PAL2NAL to tolerate gap characters in the protein alignment that don't correspond to CDS insertions. The `-nomismatch` flag tolerates minor sequence mismatches (e.g., X residues, ambiguous bases).

### Sequence ID Matching

PhyloFoundry handles the common problem of protein and CDS IDs not matching exactly via the `cds_id_mode` option:

| Mode | Behavior | Example |
|------|----------|---------|
| `after_last_pipe` | Takes the part after the last `\|` in the protein ID | `genome\|prot001` → `prot001` |
| `strip_pipe` | Takes the part after the first `\|` | `genome\|locus\|tag` → `locus\|tag` |
| `same` | Uses the full protein ID unchanged | `genome\|prot001` → `genome\|prot001` |

PhyloFoundry also tries a few variants automatically (plain ID, split on `|`, replace `|` with `_`) to maximize the chance of ID matching across annotation formats.

The CDS subset is written using the **same header names** as the protein alignment so that PAL2NAL can match sequences by name. This is critical — if the names don't match, PAL2NAL will produce empty output.

> **Diagnostic logging**: If CDS files cannot be found for a genome, or if protein IDs cannot be matched to CDS headers, warning messages are printed to stderr with the specific genomes and IDs that failed. Check these messages to troubleshoot empty codon alignments.

### Output

- `codon_alignments/<HMM>.cds.fna` — CDS subset (only sequences that could be matched)
- `codon_alignments/<HMM>.codon.fasta` — PAL2NAL codon alignment

---

## Step 9: HyPhy — Molecular Evolution Tests

[HyPhy (Hypothesis testing using Phylogenies)](http://www.hyphy.org/) is the standard tool for likelihood-based selection analysis on phylogenetic trees. PhyloFoundry wraps three key tests:

```bash
hyphy RELAX --alignment codon.fasta --tree tree.treefile --output results.RELAX.json
```

### Input Requirements

HyPhy requires **both** a codon alignment and a phylogenetic tree:
- Codon alignment: `codon_alignments/<HMM>.codon.fasta`
- Tree: `trees_iqtree/<HMM>.treefile`

**Critical**: The tree must contain the **same tip labels** as the codon alignment. If sequences were excluded during PAL2NAL (CDS not found), ensure the tree is pruned to match.

---

## RELAX: Relaxed or Intensified Selection

### Purpose

RELAX tests whether **selective constraint** on a set of "test" branches has been relaxed or intensified compared to "reference" branches. This is a **branch-level** test.

### Model

RELAX fits a model where the ω distribution on test branches is a scaled version of the reference:

```
ω_test = ω_reference^k
```

- **k > 1**: Selection is **intensified** on test branches (amino acids more tightly constrained)
- **k < 1**: Selection is **relaxed** on test branches (amino acid changes accumulate more freely)
- **k = 1**: Same strength of selection (null model)

A likelihood-ratio test compares the alternative (k ≠ 1) to the null (k = 1).

### Biological Applications

| Scenario | Expected RELAX result |
|---------|-----------------------|
| Gene loss / pseudogenization in a lineage | k << 1 (relaxed) |
| Organism with reduced effective population size (e.g., endosymbiont) | k < 1 |
| Protein under functional constraint in highly competitive environment | k > 1 |
| Recent gene duplication with functional redundancy | k < 1 |
| Gene taking on a new critical function | k > 1 |

**Example**: Testing whether CoxA in facultative anaerobes (test) shows relaxed selection compared to obligate aerobes (reference). A significant k < 1 suggests the aerobic respiratory chain is under less constraint, possibly because organisms rely more on anaerobic pathways.

---

## aBSREL: Adaptive Branch-Site Random Effects

### Purpose

aBSREL tests for **episodic positive selection** on **individual branches** of the tree. Unlike RELAX (which compares grouped branch sets), aBSREL tests each branch independently.

### Model

For each branch *b*, aBSREL tests:
- **Null**: No ω > 1 on this branch
- **Alternative**: Some proportion of sites evolved with ω > 1 on this branch

aBSREL is "adaptive" because it determines the optimal number of ω rate categories for each branch automatically, avoiding both under-fitting (missing selection signals) and over-fitting (false positives).

### Multiple Testing Correction

Because aBSREL tests each branch independently, p-values are corrected for multiple comparisons using the **Holm-Bonferroni step-down procedure**.

### Biological Applications

aBSREL is most powerful for detecting positive selection that occurred:
- **At the origin of a new ecological clade** (e.g., aerobic → anaerobic transition)
- **At specific horizontal gene transfer events**
- **During niche diversification within a radiation**

Branches with significant aBSREL p-values are labeled in the output JSON with the proportion of sites under selection and their ω values.

---

## MEME: Mixed Effects Model of Evolution

### Purpose

MEME identifies **specific amino acid sites** that experienced positive selection on a **subset of lineages**. This is the finest-grained test available — operating at the level of individual residues.

### Model

MEME uses a fixed-effects approach for lineage-wide effects (γ) and a random-effects term for site-specific branch effects:

```
MEME: dN/dS(site i, branch b) = α + β(b)

α = synonymous rate (fixed effect, site-level)
β(b) = nonsynonymous rate on branch b (random effect over branches)
```

For each site, MEME tests whether the distribution of β values is consistent with positive selection on at least one branch.

### Why MEME is Different from FEL

- **FEL (Fixed Effects Likelihood)**: Assumes ω is **constant across all branches** at a site. Misses episodic positive selection.
- **MEME**: Allows ω to **vary across branches** at a site, detecting selection even when most branches show purifying selection.

MEME is more powerful than FEL for detecting **lineage-specific functional innovation** at specific residues.

### Biological Applications

Sites identified as positive by MEME are candidates for:
- **Substrate binding specificity residues** in enzymes
- **Protein-protein interaction interfaces** under co-evolutionary pressure
- **Antigenic sites** in host-pathogen interactions
- **Active site gate residues** that control access to the catalytic pocket

---

## Output Files

### HyPhy JSON Format

Each test produces a JSON file with detailed model-fitting results. Key fields (test-specific):

**RELAX output** (`HMM.RELAX.json`):
```json
{
    "test results": {
        "p-value": 0.0034,
        "LR": 8.72,
        "k": 0.43          // < 1 = relaxed selection
    }
}
```

**aBSREL output** (`HMM.aBSREL.json`):
```json
{
    "branch attributes": {
        "GenomeA|prot001": {
            "Corrected P-value": 0.012,
            "uncorrected P-value": 0.0018,
            "Rate classes": 2,
            "Rates and weights": [[0.1, 0.7], [4.2, 0.3]]
        }
    }
}
```

**MEME output** (`HMM.MEME.json`):
- Per-site table with p-values and β estimates
- Sites with p < 0.1 are typically considered positively selected

### Parsing HyPhy Results

The output JSON files can be parsed with standard Python:

```python
import json
with open("CoxA.RELAX.json") as f:
    results = json.load(f)
k = results["test results"]["k"]
pval = results["test results"]["p-value"]
print(f"RELAX k={k:.3f}, p={pval:.4f}")
```

---

## Tips and Pitfalls

### Codon Alignment Quality

PAL2NAL will fail or produce incorrect alignments if:
- The CDS contains internal stop codons (pseudogene contamination)
- The protein and CDS sequences don't match (annotation errors)
- Frame-shifts exist in the CDS

Always check that `cds_subset.fna` translates correctly before running HyPhy.

### Tree Branch Labels for RELAX

RELAX requires branch labels to distinguish test from reference branches. The tree can be annotated using FigTree or the Newick format with `{name}` labels. If no labels are provided, all branches are included in a single test.

### Selection vs. Alignment Errors

Apparent positive selection (ω > 1) can be caused by:
- Alignment errors (misaligned regions inflate dN)
- Frameshifts in CDS input
- Saturated (highly divergent) sequences where synonymous sites are randomized

Always inspect the codon alignment manually for suspicious regions before interpreting HyPhy results.

---

## Troubleshooting: Empty Codon Alignments

If `codon_alignments/<HMM>.codon.fasta` is empty or missing, check the following:

### 1. CDS File Discovery

PhyloFoundry searches `inputs.cds_dir` by trying multiple glob patterns based on the genome name:
```
{genome}*.fna, {genome}*.ffn, {genome_normalized}*.fna, etc.
```

If the genome column in hit tables has `.faa` extension (e.g., `genomeA.faa`), the code strips this to produce `genomeA` and searches for `genomeA*.fna`.

**Fix**: Ensure your CDS filenames match your proteome filenames (minus the `.faa` suffix). E.g.:
- Proteome: `genomeA.faa` → CDS: `genomeA.fna` or `genomeA.cds.fna`

### 2. CDS Header Matching

The protein alignment uses tip labels like `genomeA.faa|protein_A1`. The code extracts `protein_A1` (via `after_last_pipe` mode) and searches for it in the CDS FASTA headers. Additional fallback strategies include:
- Substring matching (if `protein_A1` appears anywhere in a CDS header)
- Suffix stripping (removing `_cds`, `_CDS`, `.cds`, `.p01`, `_1`)
- Underscore replacement for pipe characters

**Fix**: Ensure CDS headers contain the protein ID. Common working formats:
```
>protein_A1
>genomeA_protein_A1
>lcl|protein_A1
```

### 3. PAL2NAL Validation

After running PAL2NAL, PhyloFoundry checks if the output file is non-empty. If empty, it:
- Logs a warning with the HMM name
- Removes the empty file so subsequent runs re-attempt it

### 4. Minimum Sequence Count

At least 3 CDS sequences must match for a codon alignment to be built. If fewer match, the HMM is skipped with a diagnostic message.
