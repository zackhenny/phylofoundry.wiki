# Step 7: Synteny — Gene Neighborhood Analysis

The synteny step visualizes the **genomic context** of HMM hit proteins across all genomes, ordered by the inferred phylogenetic tree. This reveals whether genes occur in conserved operons or gene clusters, and how gene neighborhoods have changed across evolutionary time.

---

## Overview

```
Input:  summary/best_hits.competitive.tsv
        trees_iqtree/<HMM>.treefile  (for ordering tracks)
        synteny.gbk_dir or synteny.gff_dir  (genome annotations)
         │
         ├── For each HMM:
         │     ├── Extract ±N gene neighborhoods from GBK/GFF
         │     ├── Write neighborhood protein sequences → neighborhood_proteins.faa
         │     ├── DIAMOND all-vs-all blastp → gene_similarity.tsv
         │     ├── Order tracks by IQ-TREE phylogeny
         │     └── Visualize with pyGenomeViz → synteny.<HMM>.pdf
         │
         └── Output:  synteny/<HMM>/
```

---

## Scientific Background

### Why Study Gene Neighborhoods?

In **Bacteria and Archaea**, genes involved in the same metabolic pathway are frequently co-localized in **operons** — polycistronic transcriptional units regulated by a single promoter. This co-localization:

1. **Facilitates co-regulation**: All genes in an operon are transcribed together, ensuring co-expression of functionally linked genes
2. **Enables horizontal gene transfer (HGT)**: Entire metabolic pathways can be transferred in a single HGT event if they are in close proximity
3. **Reflects functional coupling**: If gene A is always found next to gene B across diverse lineages, they likely interact physically or functionally

**Synteny conservation** is therefore a powerful signal:
- Genes found together in **all examined organisms** are likely obligately co-functional
- Genes found together in only **some lineages** may indicate more recently evolved functional associations
- **Synteny breaks** reveal genomic rearrangements, gene losses, or HGT events

### Example: Respiratory Chain Operons

In aerobic bacteria, subunits of cytochrome oxidase (CoxA, CoxB, CoxC, CoxD) are typically encoded in a single operon. In Asgard archaea, these may be split across two operons or fused in different configurations. The synteny step reveals this variability instantly as a visual track diagram.

---

## Gene Neighborhood Extraction

### From GenBank Files (`.gbk` / `.gbff`)

GenBank format files are the richest source — they contain gene coordinates, strand information, product names, and (for annotated CDS features) protein translations.

PhyloFoundry:
1. Scans all `CDS` features in the record
2. Locates the **focal protein** by matching `protein_id`, `locus_tag`, or `ID` from the HMM hit table
3. Extracts a window of **±N genes** (default: ±10) around the focal gene
4. Records: contig, start, end, strand, gene label, protein ID, and translation

**Configurable lookup fields** (`synteny.protein_id_field`):
```json
["ID", "protein_id", "locus_tag"]
```

**Configurable gene label fields** (`synteny.gene_label_field`):
```json
["gene", "product", "Name", "locus_tag"]
```

### From GFF3 Files (`.gff`)

GFF3 files are parsed as plain text. CDS features are collected and searched for the focal protein ID in their attribute fields (`ID=`, `protein_id=`, `locus_tag=`). Protein sequences must be provided separately (from the proteome FASTAs) since GFF3 does not embed translations.

> **Fallback behavior**: If both `gbk_dir` and `gff_dir` are provided, GenBank files are tried first. If the focal protein is not found in the GBK file, the GFF file is tried as fallback. This allows mixed annotation formats.

---

## Similarity Analysis

After extracting neighborhoods, PhyloFoundry computes **all-vs-all protein similarity** across all neighborhoods for a given HMM. This establishes which genes in different genomes are likely homologous.

### DIAMOND blastp

```bash
diamond makedb --in neighborhood_proteins.faa --db diamond_db
diamond blastp --query neighborhood_proteins.faa --db diamond_db \
  --outfmt 6 qseqid sseqid pident bitscore evalue \
  --out gene_similarity.tsv
```

Output is filtered by:
- `min_identity` (default: 30%) — removes highly divergent or non-homologous pairs
- `min_bitscore` (default: 50) — removes low-scoring alignments

### Gene Unique IDs

Each gene in the neighborhood is assigned a **unique identifier** structured as:
```
{genome}|{contig}|{protein_id}|{position_index}
```

This UID system allows the same protein ID to appear in multiple genomes without collision, and enables DIAMOND similarity results to be mapped back to specific track features for visualization.

---

## Phylogenetic Ordering

One of the most powerful features of PhyloFoundry's synteny module is ordering the synteny tracks by the **IQ-TREE phylogenetic tree** inferred in Step 5.

```python
from Bio import Phylo
t = Phylo.read(tree_fp, "newick")
t.ladderize()
leaves = [term.name for term in t.get_terminals()]
```

The track order follows the leaf order from a ladderized tree, so:
- **Genomes that are phylogenetically close** appear adjacent in the plot
- **Conserved operons** show as straight horizontal bands
- **Gene gains and losses** appear as discontinuities in the horizontal bands
- **Gene rearrangements** show as crossing links between tracks

This ordering converts the synteny plot from a simple catalog of neighborhoods into a **phylogenetically-informed evolutionary narrative**.

---

## Visualization: pyGenomeViz

PhyloFoundry uses [pyGenomeViz](https://moshi4.github.io/pyGenomeViz/) to render the synteny plot. The implementation is compatible with both **v0.x** and **v1.0+** APIs — version detection is automatic.

> **Note**: If you encounter import errors with pygenomeviz, ensure you have it installed: `pip install pygenomeviz` or `conda install -c conda-forge pygenomeviz`. Both v0.4.x and v1.0+ are supported.

### Track Structure

Each genome gets one horizontal track:
```python
gv = GenomeViz(fig_width=14, fig_track_height=0.35, align_type="center")
track = gv.add_feature_track(genome_name, track_length_bp)
```

### Gene Arrow Coloring

| Color | Meaning |
|-------|---------|
| `tomato` (red) | Focal gene — the HMM target protein |
| `skyblue` | Neighboring genes |

### Homology Links

Genes with ≥30% identity and ≥50-bit score are connected by **grey shaded links** between tracks. The link alpha (transparency) is 0.3 — lighter links indicate less prominent connections.

```python
gv.add_link(feature_A, feature_B, color="grey", alpha=0.3)
```

### Output Controls

| Config key | Default | Description |
|-----------|---------|-------------|
| `plot_width` | 14 | Figure width in inches |
| `plot_height_per_track` | 0.35 | Height per genome track in inches |
| `max_hits_per_hmm` | 50 | Maximum genomes shown per HMM |
| `dedup_by_genome` | true | Show best-scoring hit per genome |
| `output_format` | `"pdf"` | Output format: `pdf`, `png`, `html` |
| `window_genes` | 10 | Genes shown ±upstream/downstream |

---

## Output Files

| File | Description |
|------|-------------|
| `synteny/<HMM>/synteny.<HMM>.pdf` | Synteny visualization (publication-quality) |
| `synteny/<HMM>/neighborhood_proteins.faa` | All protein sequences from all neighborhoods |
| `synteny/<HMM>/gene_similarity.tsv` | DIAMOND all-vs-all results (cols: query, subject, %id, bitscore, evalue) |

---

## Interpreting Synteny Plots

### Conservation Patterns

| Pattern | Interpretation |
|---------|---------------|
| **Solid horizontal band across all genomes** | Strong operon conservation — genes are co-functional across all lineages |
| **Band present in some, absent in others** | Gene gain or loss in certain lineages |
| **Band present but gene order varies** | Gene cluster rearrangement — still linked but not syntenic |
| **Focal gene always isolated** | Standalone gene, not part of an operon |
| **Crossing links** | Genes in different positions that are homologous |

### Example Interpretation

In a study of terminal oxidase diversity:
- CoxA proteins in *Candidatus Kariarchaeum* may cluster with CoxB and CoxC in a putative three-subunit oxidase operon
- In other Asgard lineages, the same protein might be flanked by completely different genes
- If CoxD (assembly factor) consistently co-occurs nearby, it suggests the assembly pathway is conserved even when the structural genes rearrange
