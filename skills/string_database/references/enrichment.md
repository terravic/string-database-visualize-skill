# Functional Enrichment and Statistical Testing

This reference document explains how STRING performs functional enrichment analysis across Gene Ontology, pathway databases, and protein domain classifications, as well as protein-protein interaction (PPI) enrichment testing.

---

## Statistical Principles

### Over-Representation Analysis (Hypergeometric Test)
For a user-submitted gene list of size $k$, STRING compares the number of observed genes annotated with a specific term against the background proteome of the target organism.

The p-value is calculated using the standard hypergeometric distribution (one-sided Fisher's exact test):
$$P(X \ge x) = \sum_{i=x}^{\min(k, M)} \frac{\binom{M}{i} \binom{N-M}{k-i}}{\binom{N}{k}}$$
Where:
- $N$ = Total number of annotated proteins in the background genome.
- $M$ = Number of proteins in the genome annotated with the specific term.
- $k$ = Total number of query proteins mapped in the analysis.
- $x$ = Number of query proteins annotated with the term.

### Multiple Testing Correction
STRING adjusts raw p-values across all tested terms within each category using the Benjamini-Hochberg False Discovery Rate (FDR) procedure:
$$\text{FDR} \le 0.05$$
is the standard threshold for statistically significant enrichment.

---

## Annotation Categories in STRING

STRING indexes annotations from a wide variety of classification systems:

| Category Code | Description | Source |
| :--- | :--- | :--- |
| `Process` | GO Biological Process | Gene Ontology Consortium |
| `Component` | GO Cellular Component | Gene Ontology Consortium |
| `Function` | GO Molecular Function | Gene Ontology Consortium |
| `KEGG` | Canonical Metabolic & Signaling Pathways | Kyoto Encyclopedia of Genes and Genomes |
| `Reactome` | Curated Biological Reactions & Pathways | Reactome Knowledgebase |
| `WikiPathways`| Community Curated Pathways | WikiPathways |
| `Pfam` | Protein Domain Families | Pfam / InterPro |
| `InterPro` | Protein Families, Domains & Functional Sites | InterPro |
| `SMART` | Modular Signaling Domains | SMART |
| `Keyword` | UniProt Functional Keywords | UniProtKB |
| `PubMed` | Textmining Document Co-mentions | Medline / PubMed |

---

## CLI Enrichment Subcommand (`enrichment`)

```bash
uv run skills/string_database/scripts/string_cli.py enrichment \
  --identifiers TP53 MDM2 CDKN1A RB1 ATM CHEK2 BRCA1 \
  --species 9606 \
  --category KEGG \
  --fdr 0.01 \
  --limit 10 \
  --summary \
  --output results/kegg_enrichment.tsv
```

### Filtering Options
- `--category`: Filter results to a specific classification category (case-insensitive, e.g. `KEGG`, `Reactome`, `Process`, `Component`, `Function`, `Pfam`).
- `--fdr`: Float threshold (e.g. `0.05` or `0.01`). Retains only rows with `fdr <= threshold`.
- `--limit`: Integer to truncate results to top N most significant terms.
- `--summary`: Print a summary table of the top 5 terms to stdout while preserving full dataset in `--output`.

---

## Enrichment TSV Output Schema

| Column Name | Type | Description |
| :--- | :--- | :--- |
| `category` | String | Functional category (e.g. `KEGG`, `Process`, `Reactome`). |
| `term` | String | Stable term identifier (e.g. `hsa04115`, `GO:0006977`). |
| `number_of_genes` | Integer | Number of user genes annotated with this term ($x$). |
| `number_of_genes_in_background` | Integer | Total genes in genome annotated with this term ($M$). |
| `ncbiTaxonId` | Integer | NCBI Taxon ID. |
| `inputGenes` | String | Comma-separated list of user gene symbols present in this term. |
| `preferredNames` | String | Canonical STRING preferred names for mapped genes. |
| `p_value` | Float | Raw uncorrected hypergeometric p-value. |
| `fdr` | Float | Benjamini-Hochberg corrected false discovery rate. |
| `description` | String | Human-readable title of pathway or GO term. |

---

## PPI Network Enrichment (`ppi-enrichment`)

The `ppi-enrichment` subcommand assesses whether the input proteins have significantly more interactions among themselves than would be expected for a random set of proteins of similar size and degree distribution drawn from the genome.

```bash
uv run skills/string_database/scripts/string_cli.py ppi-enrichment \
  --identifiers TP53 MDM2 CDKN1A RB1 ATM CHEK2 BRCA1 \
  --species 9606 \
  --required_score 400 \
  --output results/ppi_stats.tsv
```

### Statistical Metrics
- `number_of_nodes`: Count of proteins included in the network.
- `number_of_edges`: Observed number of interactions exceeding the confidence threshold.
- `expected_number_of_edges`: Theoretical expectation based on node degrees across the whole proteome.
- `average_node_degree`: Mean number of interactions per node.
- `p_value`: Probability that observed edge count occurred by chance ($P < 0.05$ indicates biologically cohesive functional module).

---

## Searching Functional Terms (`functional-terms`)

To find genes associated with a specific disease, biological keyword, or pathway:

```bash
uv run skills/string_database/scripts/string_cli.py functional-terms \
  --term_text "DNA repair" \
  --species 9606 \
  --limit 25 \
  --output results/dna_repair_terms.tsv
```
