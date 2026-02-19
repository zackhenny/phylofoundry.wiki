# Step 6: Post — Conservation, KL Divergence & Taxonomy

The `post` step performs three independent analyses using phylogenetic trees, trimmed alignments, and genome-level metadata, all orchestrated via [scikit-bio](https://scikit.bio/).

---

## Overview

```
Input:  trees_iqtree/<HMM>.treefile
        alignments_clipkit/<HMM>.clipkit.faa
        (optional) post.clades_tsv
        (optional) inputs.gtdb_dir or inputs.taxonomy_file
         │
         ├── Taxonomy integration
         │     → summary/genome_taxonomy.tsv
         │     → summary/best_hits.with_taxonomy.tsv
         │
         ├── Site conservation (inverse Shannon entropy)
         │     → summary/post_scikitbio/conservation.tsv
         │
         ├── KL divergence between clades
         │     → summary/post_scikitbio/kl_divergence.tsv
         │
         └── MRCA sanity check for clade assignments
               → summary/post_scikitbio/mrca_sanity.tsv
```

---

## Taxonomy Integration

### GTDB-Tk Integration

PhyloFoundry can incorporate **GTDB-Tk** (Genome Taxonomy Database Toolkit) phylogenomic classification directly into summary tables.

GTDB (https://gtdb.ecogenomic.org/) provides a **standardized, rank-normalized taxonomy** for Bacteria and Archaea based on phylogenomics rather than 16S rRNA similarity. It resolves many polyphyletic taxa that appear in NCBI taxonomy.

**Input format**: GTDB-Tk summary files are automatically discovered in `inputs.gtdb_dir`:
```
gtdbtk.bac120.summary.tsv    ← Bacterial genomes classified with BAC120 markers
gtdbtk.ar122.summary.tsv     ← Archaeal genomes classified with AR122 markers
```

Expected columns: `user_genome` (genome name) and `classification` (full lineage string, e.g., `d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria;...`).

### Custom Taxonomy File

A custom TSV with columns `genome` and `lineage` can be provided via `inputs.taxonomy_file`. This overrides GTDB for any genome present in the custom file.

### Output

`best_hits.with_taxonomy.tsv` adds a `taxonomy` column to the main competitive hits table, enabling direct queries like "how many genomes in the class Thermoprotei have this protein family?"

---

## Site Conservation

### Inverse Shannon Uncertainty

Using scikit-bio's `TabularMSA.conservation()` method with `metric="inverse_shannon_uncertainty"`:

```python
H(i) = -Σ_a  p(a) * log2( p(a) )     # Shannon entropy
Conservation(i) = 1 - H(i)             # Inverse uncertainty (= conservation)
```

Where `p(a)` is the frequency of amino acid `a` at alignment position `i`, gaps excluded.

**Range**: 0 (all 20 amino acids equally frequent) to 1 (only one amino acid observed at this position, perfectly conserved).

**Output** (`conservation.tsv`):

| Column | Description |
|--------|-------------|
| `hmm` | HMM family |
| `scope` | `"global"` (uses all sequences) |
| `site_1based` | Alignment column (1-indexed) |
| `conservation` | Inverse Shannon uncertainty score |

### Biological Interpretation

| Conservation Range | Common interpretation |
|--------------------|----------------------|
| >0.9 | Likely catalytic, structurally essential, or ligand-contact residue |
| 0.7–0.9 | Strongly conserved — functional constraint |
| 0.4–0.7 | Moderately conserved — some functional role |
| <0.4 | Hypervariable — solvent-exposed loops, linker regions |
| ≈0 | Random — likely alignment artifact |

These scores complement structural annotations. When mapped onto a protein structure, conserved positions often correspond to enzyme active sites (catalytic triads, metal-coordinating residues) or hydrophobic core residues essential for fold stability.

---

## KL Divergence Between Clades

### Theory

**Kullback-Leibler (KL) divergence** measures the information loss when using distribution *Q* to approximate distribution *P*:

```
KL(P || Q) = Σ_a  P(a) * log2( P(a) / Q(a) )
```

Applied to alignment columns:
- **P** = amino acid frequency distribution at site *i* in clade A
- **Q** = amino acid frequency distribution at site *i* in clade B (or background)
- **KL** = information content of the difference (in bits)

A pseudocount of 1e-6 is added to each frequency before computing to avoid log(0).

### Clade Definition (`clades_tsv`)

Users provide a TSV file mapping **tip names** (which must match the tree tip labels exactly) to **clade names**:

```
clade_name	tip
lowC	Genome1|prot001
lowC	Genome2|prot004
highC	Genome5|prot011
```

**CRITICAL NOTE ON TIP ALIASING:** 
Tree tip names are determined by the fasta sequences given to `iqtree`. 
- If the HMM sequence source was from `hmmalign` (default), sequence IDs are piped: `genome|protein`.
- If the HMM sequence was obtained during HMMER hit extraction, sequence IDs may contain tildes: `genome~protein`.

To guarantee formatting parses correctly for `post`, explicitly check the names found in your generated `trees_iqtree/<HMM>.treefile` and ensure `clades.tsv` `tip` column uses the exact same `genome|protein` or `genome_protein` syntax seen on the tree branches.

### KL Pair Specification

The `post.kl_pairs` option (e.g., `"lowC:highC,lowC:background"`) defines which comparisons to perform:
- `lowC:highC` → Compare AAs in low-oxygen vs high-oxygen clade
- `lowC:background` → Compare AAs in low-oxygen clade vs the complete alignment

If `kl_pairs` is not specified, all pairwise combinations are computed automatically.

### Output (`kl_divergence.tsv`)

| Column | Description |
|--------|-------------|
| `hmm` | HMM family |
| `pair` | E.g., `lowC:highC` |
| `site_1based` | Alignment column (1-indexed) |
| `kl_bits` | KL divergence in bits |
| `nA` | Residue count in group A at this site |
| `nB` | Residue count in group B at this site |

### Biological Interpretation

Sites with **high KL divergence** between ecologically-defined clades are candidates for:

1. **Substrate specificity determinants** — residues that differ between organisms using different electron donors/acceptors, substrates, or co-factors
2. **Adaptation to environmental conditions** — residues that differ between aerobic/anaerobic or thermophilic/mesophilic organisms
3. **Convergent functional shifts** — positions where multiple independent lineages made the same amino acid change
4. **Co-evolving residue pairs** — when multiple sites have correlated high KL values

KL divergence is asymmetric: `KL(P||Q) ≠ KL(Q||P)`. High asymmetry at a site means the distribution in one clade is extreme relative to the other.

---

## MRCA Sanity Check

The **Most Recent Common Ancestor (MRCA)** analysis validates that the sequences you assigned to a clade actually form a monophyletic group in the phylogenetic tree.

```python
t = TreeNode.read(tree_fp, format="newick")
mrca = t.lca(tips2)  # lowest common ancestor of clade tips
```

**Output** (`mrca_sanity.tsv`):

| Column | Description |
|--------|-------------|
| `hmm` | HMM family |
| `clade` | Clade name |
| `status` | `ok` or `missing_tips` |
| `mrca_id` | Internal node ID of the MRCA |
| `mrca_name` | Node name (if internal nodes are labeled) |
| `detail` | For `missing_tips`: list of missing tip names |

### Why This Matters

If a protein family has experienced **lateral gene transfer (LGT)**, sequences from a supposed "clade" may actually be scattered across the tree in non-monophyletic positions. The MRCA sanity check flags this situation — if the MRCA of your clade encompasses many sequences *outside* your clade, that's evidence of a polyphyletic group or possible LGT.

---

## Usage Example

In `config.json`, enable post-processing with KL divergence:

```json
"post": {
    "enabled": true,
    "compute_conservation": true,
    "conservation_metric": "inverse_shannon_uncertainty",
    "compute_kl": true,
    "clades_tsv": "/path/to/clades.tsv",
    "kl_pairs": "aerobic:anaerobic,aerobic:background"
}
```

The `clades_tsv` file format:
```
clade_name	tip
aerobic	GCA_000001.faa|prot0042
aerobic	GCA_000002.faa|prot0017
anaerobic	GCA_000099.faa|prot0003
```

**Tip labels must exactly match what appears in the tree file tip labels.**
