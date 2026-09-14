# Genome-Wide Ranked Analysis (Values/Ranks GSEA)

This reference document explains how to perform cutoff-free gene set enrichment analysis (GSEA-style) using the STRING Values/Ranks API endpoints.

---

## Methodological Background

Traditional over-representation analysis requires researchers to select an arbitrary statistical threshold (e.g. $p < 0.05$ or $|\text{log}_2\text{FC}| > 1.0$) to define a discrete list of "differentially expressed" genes. This approach discards subtle but coordinated expression changes across entire biological pathways.

STRING Values/Ranks operates on a continuously ranked dataset containing all measured genes in the experiment. It computes running enrichment statistics to determine whether members of a given pathway or Gene Ontology category are preferentially concentrated at the top or bottom of the ranked list.

---

## Input File Specification

The input file must be a tab-separated values (TSV) file containing two columns with no header:
1. **Column 1**: Gene identifier (Gene Symbol, UniProt Accession, or Ensembl Protein ID).
2. **Column 2**: Numeric ranking metric (floating point number).

### Recommended Ranking Metrics
- **Signed $-\log_{10}(p\text{-value})$**: $\text{sign}(\text{log}_2\text{FC}) \times (-\log_{10} p)$
- **Log2 Fold Change**: $\log_2(\text{Treatment} / \text{Control})$
- **Wald Statistic / t-statistic**: From DESeq2, edgeR, or limma differential analysis.

### Example Input (`ranked_genes.tsv`)

```tsv
TP53	8.452
CDKN1A	6.120
MDM2	5.801
ATM	4.230
RB1	3.110
MYC	-4.201
BCL2	-6.105
```

---

## Three-Step Execution Workflow

The Values/Ranks analysis is asynchronous because large genome-wide rankings require compute time.

```mermaid
sequenceDiagram
    participant User as Agent / CLI
    participant API as STRING API
    User->>API: 1. valuesranks-key
    API-->>User: API Key
    User->>API: 2. valuesranks-submit (dataset + key)
    API-->>User: Job ID
    User->>API: 3. valuesranks-status (--wait)
    API-->>User: Final Enriched Pathways TSV
```

### Step 1: Request an Anonymous API Key

```bash
uv run skills/string_database/scripts/string_cli.py valuesranks-key \
  --output results/api_key.json
```

### Step 2: Submit the Ranked Dataset

```bash
uv run skills/string_database/scripts/string_cli.py valuesranks-submit \
  --input_file sample_data/synthetic_ranked_expression.tsv \
  --species 9606 \
  --api_key "<API_KEY>" \
  --ge_fdr 0.05 \
  --output results/job_meta.json
```

`string_cli.py` automatically validates all rows in `--input_file` before upload, skipping comments and warning about non-numeric values.

### Step 3: Check Status and Download Results

```bash
# Polling with automatic exponential backoff and TSV download
uv run skills/string_database/scripts/string_cli.py valuesranks-status \
  --job_id "<JOB_ID>" \
  --api_key "<API_KEY>" \
  --wait \
  --timeout 300 \
  --output results/valuesranks_results.tsv
```

---

## Output Schema

The final output TSV contains:
- `category`: Functional category (e.g. `KEGG`, `Process`, `Reactome`).
- `term`: Identifier of the enriched pathway or term.
- `fdr`: Genome-wide adjusted false discovery rate.
- `p_value`: Empirical permutation p-value.
- `score`: Directional enrichment score (positive indicates up-regulated pathway, negative indicates down-regulated pathway).
- `description`: Pathway or term title.
- `genes`: Contributing leading-edge genes.
