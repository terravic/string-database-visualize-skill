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

### Underlying REST endpoints

| CLI subcommand | HTTP method and endpoint | Notes |
| :--- | :--- | :--- |
| `valuesranks-key` | `GET json/get_api_key` | Returns a single-element list `[{"api_key": ..., "note": ...}]`. |
| `valuesranks-submit` | `POST json/valuesranks_enrichment_submit` | Ranked pairs go in the `identifiers` parameter. |
| `valuesranks-status` | `GET json/valuesranks_enrichment_status` | Returns `status`, `page_url`, `download_url`, `graph_url`. |
| (results download) | absolute `download_url` from the status record | e.g. `https://version-12-0.string-db.org/api/tsv/downloadenrichmentresults?networkId=...`. There is **no** separate results endpoint. |

STRING also exposes `json/valuesranks_enrichment_remove` for deleting jobs; the CLI
does not wrap it.

### Step 1: Request an Anonymous API Key

```bash
uv run skills/string_database/scripts/string_cli.py valuesranks-key \
  --output results/api_key.json
```

> [!IMPORTANT]
> The response carries a `note` field warning that the key is activated "within 30
> minutes". In practice a new key is often usable straight away, but if a submit
> comes back as `{"status": "error"}` (the CLI exits 1 and logs the message) the
> key is most likely not active yet - wait and retry rather than minting another.
> Store the key in `STRING_API_KEY` and reuse it across runs.

### Step 2: Submit the Ranked Dataset

```bash
export STRING_API_KEY="<API_KEY>"

uv run skills/string_database/scripts/string_cli.py valuesranks-submit \
  --input_file sample_data/synthetic_ranked_expression.tsv \
  --species 9606 \
  --ge_fdr 0.05 \
  --output results/job_meta.json
```

`string_cli.py` validates every row in `--input_file` before upload, skipping
comments and warning about non-numeric values. The validated pairs are sent as
newline-separated `identifier<TAB>value` records in the `identifiers` parameter.

Optional: `--rank_direction {-1,0,1}` maps to STRING's
`ge_enrichment_rank_direction` and restricts testing to the low-value tail (`-1`),
the high-value tail (`1`), or both ends (`0`, the STRING default).

An `--api_key` flag is still accepted and takes precedence over `STRING_API_KEY`.

### Step 3: Check Status and Download Results

```bash
# Polling with exponential backoff; downloads the TSV once status == "success"
uv run skills/string_database/scripts/string_cli.py valuesranks-status \
  --job_id "<JOB_ID>" \
  --wait \
  --timeout 600 \
  --output results/valuesranks_results.tsv
```

Without `--wait` the command performs a single poll and writes the raw status JSON
to `--output`. Job statuses are `queued`, `running`, `failed` and `success`.
Transient transport failures are retried (up to five consecutive failures) inside
the `--timeout` budget.

---

## Output Schema

The downloaded TSV is produced by `downloadenrichmentresults`. The column names
below are the literal header emitted by the API (verified against a live job):

| Column | Description |
| :--- | :--- |
| `category` | High-level category of the term (GO Process, KEGG, Reactome, ...). |
| `termID` | Identifier of the enriched term (e.g. `HSA-69563`, `hsa00520`). |
| `termDescription` | Human-readable term name. |
| `genesMapped` | Proteins associated with the term in your input. |
| `genesInSet` | Total proteins associated with the term in STRING. |
| `enrichmentScore` | How far the term's mean value deviates from the input mean. |
| `direction` | Where the signal was detected: `top`, `bottom`, or `both ends`. |
| `falseDiscoveryRate` | Benjamini-Hochberg adjusted p-value within each category. |
| `method` | `afc` (Aggregate Fold Change) or `ks` (Kolmogorov-Smirnov). |
| `proteinIDs` | Comma-separated STRING identifiers (e.g. `9606.ENSP00000269305`). |
| `proteinLabels` | Canonical gene symbols. |
| `proteinInputLabels` | The identifiers exactly as you supplied them. |
| `proteinInputValues` | The values you supplied for those proteins. |
| `proteinRanks` | Rank of each protein by input value. |

The FDR is computed against the distribution of values in **your entire input**,
which acts as the statistical background - not against the whole genome.
