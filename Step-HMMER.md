# Step 2: HMMER — Competitive HMM Search

This is the **central step** of PhyloFoundry. It determines which proteins belong to which functional families using a dual-search competitive assignment strategy.

---

## Overview

```
Input:  combined_proteomes.faa, combined.hmm, per-genome .faa, per-HMM .hmm
         │
         ├── hmmscan  (per genome, parallel)
         │     → genome1.faa.tbl (domtblout format)
         │
         ├── hmmsearch  (per HMM, parallel)
         │     → HMM_NAME_combined.tbl (domtblout format)
         │
         ├── Parse + filter both
         │     → hmmscan_hits.filtered.tsv
         │     → hmmsearch_hits.filtered.tsv
         │
         └── Competitive resolution
               → best_hits.competitive.tsv
```

---

## Why Two Searches?

### `hmmscan`: Genome-Centric

```bash
hmmscan --cpu 1 --domtblout genome1.tbl combined.hmm genome1.faa
```

- The **protein sequence** is the query
- The **HMM database** is the target
- HMMER scans every protein against every profile simultaneously
- Coverage is calculated as `alignment_length / query_protein_length`
- Naturally resolves **which HMM best explains each protein**
- Fast for datasets with many HMMs relative to proteome sizes

### `hmmsearch`: Profile-Centric

```bash
hmmsearch --cpu 1 --domtblout HMM_NAME_combined.tbl HMM_NAME.hmm combined_proteomes.faa
```

- The **HMM profile** is the query
- The **combined proteome** is the target
- Coverage is calculated as `alignment_length / target_protein_length`
- Better **sensitivity** for rare gene families or single-copy genes
- More appropriate when you have just a few HMMs but many genomes

### Complementarity

The two searches are **not redundant** — they handle different edge cases:

| Scenario | Better Method |
|----------|---------------|
| A protein matches multiple HMMs (paralogs) | `hmmscan` — scans all at once |
| A rare gene present in only a few genomes | `hmmsearch` — exhaustive database scan |
| Large HMM database, moderate proteomes | `hmmscan` |
| Few HMMs, very many genomes | `hmmsearch` |

---

## HMMER Output: `--domtblout`

PhyloFoundry parses the domain-level table output (`--domtblout`), which reports **individual domain hits** rather than full-sequence hits. This is important because:
- A protein can contain multiple domains
- Domain-level scores better reflect the alignment quality for functional fragments
- Coverage calculations are meaningful at the domain level

**Parsed columns** (from fixed-field indices):

| Index | Field | Description |
|-------|-------|-------------|
| 0 | `target` | Target name (protein or HMM) |
| 2 | `tlen` | Target sequence length |
| 3 | `query` | Query name (HMM or protein) |
| 5 | `qlen` | Query length |
| 6 | `evalue` | E-value |
| 7 | `bitscore` | Domain bitscore |
| 17 | `ali_from` | Aligned region start |
| 18 | `ali_to` | Aligned region end |

---

## Filtering

After parsing, two filters are applied:

### 1. Coverage Filter (`min_coverage`)

```python
coverage = (ali_to - ali_from + 1) / protein_length
```

- **hmmscan**: divided by the query **protein** length
- **hmmsearch**: divided by the target **protein** length
- Default: `min_coverage = 0.5` — at least 50% of the protein must align
- Prevents detecting only a small domain fragment as a "hit"

### 2. Bitscore Filter (`global_min_score`)

- Default: `global_min_score = 25.0`
- Removes hits below this threshold regardless of E-value
- Bitscore is database-size-independent (unlike E-value), making it more stable across differently-sized databases
- **Custom per-HMM thresholds** can be specified via `scores_tsv` — a two-column file with `HMM_NAME  threshold`

---

## Competitive Resolution Algorithm

The key innovation in PhyloFoundry is resolving the **"which HMM wins?" question** when a single protein matches multiple profiles.

```python
def best_hits(df):
    # Sort all hits for each (genome, protein) descending by bitscore
    df_sorted = df.sort_values(["genome", "protein", "bitscore"],
                                ascending=[True, True, False])
    rows = []
    for (genome, prot), chunk in df_sorted.groupby(["genome", "protein"]):
        best = chunk.iloc[0]
        delta = float(best.bitscore)
        if len(chunk) > 1:
            delta -= float(chunk.iloc[1].bitscore)
        rows.append({
            "genome": genome,
            "protein": prot,
            "hmm": best.hmm,             # winning HMM
            "bitscore": float(best.bitscore),
            "evalue": float(best.evalue),
            "coverage": float(best.coverage),
            "delta_bitscore": float(delta)
        })
    return pd.DataFrame(rows)
```

### The `delta_bitscore` Confidence Metric

| `delta_bitscore` | Interpretation |
|-----------------|----------------|
| High (>20 bits) | Unambiguous assignment — this protein clearly belongs to this HMM family |
| Moderate (5–20) | Some ambiguity, but assignment is likely correct |
| Low (<5 bits) | Strong ambiguity — another HMM is nearly as good a match |
| Single hit | `delta = bitscore` (no competition) |

A low delta_bitscore may indicate:
- A **bifunctional protein** that spans two families
- A **multi-domain protein** where different domains match different HMMs  
- A **rapidly-evolving gene** where the HMM profile is a poor fit
- A **misclassified protein** in the reference database

---

## Parallelization

Both searches are parallelized using `ProcessPoolExecutor`:

```python
with ProcessPoolExecutor(max_workers=cpu) as exe:
    for res in exe.map(worker_hmmscan, scan_tasks):
        # each worker: runs hmmscan, parses output, returns DataFrame
```

Each worker:
1. Runs the HMMER command (`subprocess.run`)
2. Parses the `--domtblout` output
3. Optionally deletes the raw table (if `keep_tbl: false`)
4. Returns a filtered DataFrame

Workers run with `--cpu 1` per HMMER job — all parallelism is managed by Python, not HMMER. This avoids over-subscription on shared HPC nodes.

---

## Output Files

### `summary/best_hits.competitive.tsv`

The **primary output** of the HMMER step. One row per protein that passed filtering.

| Column | Description |
|--------|-------------|
| `genome` | Genome filename (e.g., `GCA_001234.faa`) |
| `protein` | Protein identifier |
| `hmm` | Winning HMM (after competitive resolution) |
| `bitscore` | HMMER domain bitscore of the winning hit |
| `evalue` | E-value of the winning hit |
| `coverage` | Alignment coverage of the winning hit |
| `delta_bitscore` | Margin over second-best (confidence metric) |
| `source` | `hmmscan` or `hmmsearch` |

### `summary/hmmscan_hits.filtered.tsv` and `hmmsearch_hits.filtered.tsv`

All hits passing filtering (before competitive resolution). Useful for checking:
- How many HMMs each protein matched
- Coverage and score distributions
- Detecting proteins with very low-scoring hits

---

## Tips and Considerations

### Score Thresholds

For **marker genes** (single-copy universals), lax thresholds (25 bits, 50% coverage) are fine. For **enzyme families** with many paralogs, stricter thresholds (50+ bits, 70+ coverage) may be needed to avoid false positives.

### HMM Quality

The quality of competitive assignment depends heavily on the quality of HMM profiles. Profiles should be:
- Built from curated, representative alignments
- Not too broad (capturing unrelated sequences) or too narrow (missing true homologs)
- Named clearly with meaningful `NAME` and `DESC` fields

### When to Use `hmmscan` vs `hmmsearch` Priority

By default, `hmmscan` is preferred (if results are available) for competitive resolution because it naturally tests all profiles simultaneously against each protein. If `hmmscan` results are empty for a genome (e.g., no protein passed filtering), `hmmsearch` results are used as a fallback.
