# Input Format Guide

This page describes how to prepare all input files for PhyloFoundry.

---

## Proteome Files (`.faa`)

### Format Requirements

- Standard **FASTA amino acid** format
- One file per genome (recommended) OR a single pre-merged file
- File extension must be `.faa`
- Sequence headers are used as protein identifiers throughout the pipeline

### Naming Conventions

**Genome files**: Name each file with a stable genome identifier:
- NCBI accession: `GCA_001234567.1.faa`
- Custom name: `Kariarchaeum_MAG_001.faa`
- Do not include spaces in filenames

**Protein headers**: Keep headers short and consistent. Avoid special characters other than `|`, `_`, `.`. A common format is:
```
>WP_012345678.1 cytochrome c oxidase subunit A [Organism name]
```

PhyloFoundry extracts the first whitespace-delimited token as the protein identifier.

**Important**: In `hmmsearch` mode, all proteomes are merged into a single FASTA. Each protein is given a combined ID: `genome_filename~protein_id`. For downstream matching, the genome filename (without `.faa`) is the genome key. Therefore:
- `GCA_001234.faa` containing `>WP_001` becomes `GCA_001234.faa~WP_001` in the combined file
- The genome key is `GCA_001234.faa` (including the `.faa` extension)
- When merging with GTDB taxonomy, genome IDs are normalized (extension stripped) for matching

### Example Directory Structure

```
proteomes/
├── GCA_001234567.faa
├── GCA_002345678.faa
├── MAG_sample001.faa
└── Kariarchaeum_sp1.faa
```

---

## HMM Profile Files (`.hmm`)

### Format Requirements

- **HMMER3 format** profile HMMs
- One profile per `.hmm` file (recommended)
- File extension must be `.hmm`
- Each file **must contain a `NAME` field**

### HMM File Header

The `NAME` field is **critical** — it is used as the canonical identifier for the protein family throughout the pipeline:

```
HMMER3/f [3.3.2 | Nov 2020]
NAME  CoxA
ACC   PF00115.21
DESC  Cytochrome c and quinol oxidase polypeptide I
LENG  489
...
```

If using `hmmalign` (default), the `NAME` field in the HMM **must match the `.hmm` filename** (without extension). For example: `CoxA.hmm` must have `NAME  CoxA`.

If using MAFFT (`mafft: true`), this constraint is relaxed.

### Building Custom HMM Profiles

To build a new HMM from a reference alignment:

```bash
# 1. Create a curated multiple alignment of representative sequences
mafft --linsi reference_seeds.faa > reference_alignment.faa

# 2. Build the HMM
hmmbuild --trim CoxA.hmm reference_alignment.faa

# 3. Verify the NAME field
head -5 CoxA.hmm

# 4. Optionally set a specific gathering threshold
#    (used in place of global_min_score for this HMM only)
# Edit CoxA.hmm manually or add to scores_tsv
```

### HMM Manifest File

An optional `hmm_manifest` file (text, one HMM name per line) restricts which HMMs are processed:

```text
# Lines starting with # are comments
CoxA
CoxB
CoxC
CoxD
```

---

## CDS Nucleotide Files (`.fna`)

Required only for the `codon` step. One `.fna` file per genome containing **coding sequences** (not whole genome).

### Format

```fasta
>WP_012345678.1
ATGAACGCTATCGATAAAACGAAAGGTGTTCGT...
>WP_012345679.1
ATGCGTCAGTTACACAAGAAAGA...
```

**Critical**: Sequence IDs must be matchable to the protein IDs in your `.faa` files. PhyloFoundry uses `cds_id_mode` to handle common format differences.

### CDS Format Requirements

- CDS sequences should be **in-frame** starting with ATG or the first codon
- Optional: may or may not include stop codon (PAL2NAL handles both)
- Sequences should **not** contain introns
- Must be the same reading frame as the annotated protein

### Naming

CDS files should have the same base name as the corresponding proteome:
```
proteomes/GCA_001234.faa
cds/GCA_001234.fna
```

---

## GTDB-Tk Output

PhyloFoundry reads GTDB-Tk summary files directly. These are produced when you run GTDB-Tk on your genome set:

```bash
gtdbtk classify_wf --genome_dir ./genomes --out_dir ./gtdbtk_out --extension faa
```

PhyloFoundry scans for files matching `gtdbtk.*.summary.tsv` in the specified `gtdb_dir`. The expected columns are:

| Column | Description |
|--------|-------------|
| `user_genome` | Your genome identifier (filename without extension) |
| `classification` | Full GTDB lineage string (e.g., `d__Bacteria;p__...`) |
| *(other columns not used)* | |

### GTDB Lineage Format

```
d__Archaea;p__Asgardarchaeota;c__Thermoarchaeia;o__P15208-3-4;f__P15208-3-4;g__Kariarchaeum;s__Kariarchaeum pelagius
```

This full 7-rank lineage string is merged into `best_hits.with_taxonomy.tsv` as the `taxonomy` column.

---

## Custom Taxonomy File

If not using GTDB-Tk, provide a custom TSV:

```tsv
genome	lineage
GCA_001234.faa	d__Archaea;p__Asgardarchaeota;s__Kariarchaeum sp
Kariarchaeum_MAG_001.faa	d__Archaea;p__Asgardarchaeota
```

Required columns: `genome` and `lineage`. The `genome` field is normalized (extension stripped, special chars replaced) before matching.

---

## Clades TSV (for Post-processing)

Defines user-specified clades for conservation and KL divergence analysis:

```tsv
clade_name	tip
aerobic	GCA_001234.faa|WP_012345678.1
aerobic	GCA_002345.faa|WP_999001234.1
anaerobic	GCA_777888.faa|WP_456789012.3
anaerobic	GCA_888999.faa|WP_321654987.6
```

**Tip format**: `{genome_filename}|{protein_id}` — must exactly match tree tip labels.

To get tip labels from a tree file:
```python
from Bio import Phylo
t = Phylo.read("CoxA.treefile", "newick")
tips = [tip.name for tip in t.get_terminals()]
```

Or using scikit-bio:
```python
from skbio import TreeNode
t = TreeNode.read("CoxA.treefile", format="newick")
tips = [n.name for n in t.tips()]
```

---

## GenBank Files (`.gbk` / `.gbff`) for Synteny

GenBank files must contain annotated CDS features for neighborhood extraction:

```genbank
LOCUS       CONTIG_001        12345 bp   DNA
...
FEATURES             Location/Qualifiers
     CDS             complement(1234..2567)
                     /locus_tag="gene001"
                     /gene="coxA"
                     /product="cytochrome c oxidase subunit I"
                     /protein_id="WP_012345678.1"
                     /translation="MAIDDKTKGVR..."
```

The `protein_id` or `locus_tag` field is used to match the focal protein. The `gene` or `product` field is used as the display label.

---

## GFF3 Files for Synteny

GFF3 files (with attributes in column 9):

```gff
CONTIG_001    Prodigal    CDS    1234    2567    .    -    0    ID=gene001;product=cytochrome c oxidase subunit I;locus_tag=gene001
```

GFF3 does not embed protein translations, so PhyloFoundry relies on the proteome files for protein sequences when computing similarity links.
