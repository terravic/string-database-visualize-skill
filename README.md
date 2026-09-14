# STRING Database Science Skill and CLI Tool

A production-grade Science Skill and command-line interface (CLI) for interacting with the STRING Database API v12.0. This skill enables AI agents and human researchers to query protein-protein interaction (PPI) networks, retrieve functional enrichment annotations (Gene Ontology, KEGG, Reactome), analyze cross-species homology, generate network visualizations, and perform genome-wide ranked gene set enrichment analysis (Values/Ranks GSEA).

---

## Project Overview

The STRING (Search Tool for the Retrieval of Interacting Genes/Proteins) database is a comprehensive repository of known and predicted protein-protein interactions covering physical interactions and functional associations across thousands of organisms.

![Biomedical PPI and Functional Enrichment Workflow](assets/workflow_overview.png)

This repository provides:
- **`skills/string_database/SKILL.md`**: Complete skill specification for AI agent harnesses using progressive disclosure.
- **`skills/string_database/scripts/string_cli.py`**: A robust Python CLI built with inline PEP 723 script metadata, strict 1 QPS rate-limiting via `polite-http`, output redirection to protect context windows, and diagnostic error reporting.
- **`skills/string_database/scripts/dashboard_builder.py`**: A standalone HTML dashboard builder generating interactive visualization dashboards.
- **`skills/string_database/references/`**: Domain reference manuals covering identifier mapping, network topologies, statistical enrichment models, values/ranks GSEA, and Bayesian score calibrations.
- **`sample_data/`**: Fully synthetic, PHI-free sample datasets for testing mapping, pathway enrichment, and continuous expression ranking.
- **`tests/`**: Automated unit and live API smoke test suites.

---

## Project Structure

```
string-database-visualize-skill/
├── .gitignore
├── .licenses/
│   └── string_database_LICENSE.txt
├── assets/
│   └── workflow_overview.png
├── LICENSE
├── README.md
├── results/
│   └── dashboard.html
├── sample_data/
│   ├── synthetic_cancer_genes.txt
│   ├── synthetic_mapping_queries.txt
│   └── synthetic_ranked_expression.tsv
├── skills/
│   └── string_database/
│       ├── SKILL.md
│       ├── references/
│       │   ├── enrichment.md
│       │   ├── interactions.md
│       │   ├── mapping.md
│       │   ├── scores_and_metrics.md
│       │   └── valuesranks.md
│       └── scripts/
│           ├── dashboard_builder.py
│           └── string_cli.py
└── tests/
    ├── __init__.py
    ├── test_cli_parsing.py
    ├── test_enrichment_filtering.py
    ├── test_live_smoke.py
    ├── test_species_lookup.py
    └── test_valuesranks_validation.py
```

---

## Prerequisites and Installation

The CLI requires Python 3.10+ and `uv` (the fast Python package and tool runner). When executed via `uv run`, all required dependencies (such as `polite-http`) are resolved and cached automatically in an isolated environment.

### 1. Verify or Install `uv`

To check if `uv` is installed:
```bash
uv --version
```

If `uv` is not installed on your system:
```bash
# Linux / macOS
curl -LsSf https://astral.sh/uv/install.sh | sh

# Windows (PowerShell)
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

### 2. Licensing and Terms of Use

- **Project Code and Skill**: This project, its CLI tool (`string_cli.py`), test suite, and skill definitions are licensed under the [Apache License, Version 2.0](LICENSE).
- **STRING Database Access and Data**: Non-commercial and academic use of the STRING database is freely permitted under the Creative Commons Attribution 4.0 (CC-BY 4.0) license.
- Commercial entities must obtain a commercial license from the STRING consortium.
- Access terms: https://string-db.org/cgi/access
- The CLI automatically verifies and logs license compliance in `.licenses/string_database_LICENSE.txt`.

---

## Non-Technical User Guide

This guide is for researchers, bioinformaticians, and non-programmers interacting with an AI assistant equipped with this skill. You do not need to write code or execute terminal commands manually.

### How It Works
When you ask biological questions involving gene lists, protein interactions, or pathway enrichment, the AI assistant automatically uses this skill to:
1. Verify the organism and resolve your gene names to canonical identifiers.
2. Query the STRING database for interaction networks, confidence scores, and enriched pathways.
3. Save structured data files and generate an interactive visual dashboard for your browser or preview pane.

### What Data Files You Can Provide

#### 1. Simple Gene List
A plain text file containing gene symbols or protein IDs (one per line).

Example (`my_genes.txt`):
```text
TP53
MDM2
CDKN1A
RB1
E2F1
ATM
CHEK2
BRCA1
PTEN
PIK3CA
```

#### 2. Ranked Expression Table
A two-column tab-separated table containing gene symbols in column 1 and numerical rank metrics (such as log2 fold-change, signed p-values, or t-statistics) in column 2.

Example (`ranked_expression.tsv`):
```text
TP53	9.45
CDKN1A	8.12
MDM2	7.80
ATM	6.23
MYC	-3.50
BCL2	-4.70
```

### Example Prompts for Common Research Scenarios

#### Scenario 1: Identifying Interaction Partners for a Target Protein
> "Find the top 10 highest-confidence interaction partners for human TP53 using STRING. Summarize what cellular roles each partner plays."

#### Scenario 2: Pathway Enrichment for a Differentially Expressed Gene Set
> "I have a list of 15 upregulated genes in my experiment: `TP53, MDM2, CDKN1A, RB1, E2F1, ATM, CHEK2, BRCA1, PTEN, PIK3CA, AKT1, MTOR, EGFR, KRAS, BRAF`. Run KEGG and Reactome pathway enrichment on these genes in human (Taxon ID 9606), and report any pathways with FDR < 0.01."

#### Scenario 3: Generating an Interactive Network Dashboard
> "Analyze the interaction network for the attached file `my_genes.txt` in human. Generate an interactive dashboard with the network graph and pathway table so I can explore the results."

#### Scenario 4: Cross-Species Ortholog Comparison
> "Map the human proteins TP53 and MDM2 to their mouse orthologs (Taxon ID 10090), and check if their interaction score is conserved."

#### Scenario 5: Cutoff-Free Genome-Wide GSEA
> "Run a Values/Ranks gene set enrichment analysis on my ranked differential expression file `ranked_expression.tsv` for human. Identify the biological processes most enriched at the positive and negative ends of the ranking."

---

## Command-Line Reference (`string_cli.py`)

Run any command using `uv run skills/string_database/scripts/string_cli.py <subcommand> [options]`.

### 1. Species Resolution (`species`)
Resolve common names or scientific names to NCBI Taxonomy IDs, or view the built-in top 20 model organisms table.

```bash
# Search for an organism
uv run skills/string_database/scripts/string_cli.py species --query "mouse"

# View table of common model organisms
uv run skills/string_database/scripts/string_cli.py species
```

### 2. Identifier Mapping (`map`)
Map gene symbols, UniProt accessions, or Ensembl IDs to canonical STRING identifiers (`stringId`).

```bash
uv run skills/string_database/scripts/string_cli.py map \
  --identifiers TP53 MDM2 CDKN1A \
  --species 9606 \
  --limit_to_best \
  --output results/mapped_genes.tsv
```

### 3. Interaction Networks (`network`)
Extract interaction edges between query proteins with confidence score filtering.

```bash
uv run skills/string_database/scripts/string_cli.py network \
  --identifiers TP53 MDM2 CDKN1A RB1 \
  --species 9606 \
  --required_score 700 \
  --summary \
  --output results/network.tsv
```

### 4. Interaction Partners (`partners`)
Retrieve top interaction partners for seed proteins.

```bash
uv run skills/string_database/scripts/string_cli.py partners \
  --identifiers 9606.ENSP00000269305 \
  --species 9606 \
  --limit 15 \
  --required_score 700 \
  --output results/tp53_partners.tsv
```

### 5. PPI Network Enrichment (`ppi-enrichment`)
Calculate whether the query proteins have significantly more interactions than expected by chance.

```bash
uv run skills/string_database/scripts/string_cli.py ppi-enrichment \
  --identifiers TP53 MDM2 CDKN1A RB1 ATM \
  --species 9606 \
  --output results/ppi_stats.tsv
```

### 6. Functional Enrichment (`enrichment`)
Perform over-representation analysis against Gene Ontology, KEGG, Reactome, and protein domain databases.

```bash
uv run skills/string_database/scripts/string_cli.py enrichment \
  --identifiers @sample_data/synthetic_cancer_genes.txt \
  --species 9606 \
  --category KEGG \
  --fdr 0.05 \
  --summary \
  --output results/kegg_enrichment.tsv
```

### 7. Functional Terms Search (`functional-terms`)
Search for functional annotations, disease associations, or Gene Ontology terms matching a text keyword.

```bash
uv run skills/string_database/scripts/string_cli.py functional-terms \
  --term_text "DNA repair" \
  --species 9606 \
  --limit 20 \
  --output results/dna_repair_terms.tsv
```

### 8. Protein Functional Annotation (`functional-annotation`)
Retrieve functional descriptions and domain summaries for a set of proteins.

```bash
uv run skills/string_database/scripts/string_cli.py functional-annotation \
  --identifiers TP53 MDM2 \
  --species 9606 \
  --output results/annotations.tsv
```

### 9. Cross-Species Homology (`homology` / `homology-best`)
Map orthologous proteins between species.

```bash
uv run skills/string_database/scripts/string_cli.py homology-best \
  --identifiers TP53 MDM2 \
  --species 9606 \
  --species_b 10090 \
  --output results/human_mouse_orthologs.tsv
```

### 10. Network Visualization (`image`)
Generate high-resolution PNG or vector SVG network diagrams.

```bash
uv run skills/string_database/scripts/string_cli.py image \
  --identifiers TP53 MDM2 CDKN1A RB1 \
  --species 9606 \
  --format svg \
  --network_flavor confidence \
  --output results/network.svg
```

### 11. Ranked Dataset GSEA (`valuesranks` Workflow)
Perform cutoff-free gene set enrichment on a continuously ranked dataset (e.g., differential expression log2FC or signed p-value).

```bash
# 1. Fetch anonymous API key
uv run skills/string_database/scripts/string_cli.py valuesranks-key \
  --output results/key.json

# 2. Submit ranked dataset
uv run skills/string_database/scripts/string_cli.py valuesranks-submit \
  --input_file sample_data/synthetic_ranked_expression.tsv \
  --species 9606 \
  --api_key "<API_KEY>" \
  --output results/job.json

# 3. Poll and download final results
uv run skills/string_database/scripts/string_cli.py valuesranks-status \
  --job_id "<JOB_ID>" \
  --api_key "<API_KEY>" \
  --wait \
  --timeout 300 \
  --output results/ranked_enrichment.tsv
```

### 12. Interactive HTML Dashboard (`dashboard`)
Generate a self-contained, responsive HTML dashboard for agent harnesses with HTML / iframe preview panes.

Features included in the dashboard:
- Light and dark theme toggle with icon-only button (Sun / Moon SVG icons).
- Real-time physics simulation with drag-and-drop nodes, zooming, panning, anti-overlap constraints, and live minimum confidence score slider.
- Metric summary cards (mapped proteins count, observed/expected edges, average node degree, PPI p-value).
- Functional enrichment explorer with search filtering, category dropdown (KEGG, Reactome, GO Process, etc.), FDR significance bars, and CSV export.
- Protein details inspector modal upon clicking any seed protein chip or network node.

```bash
uv run skills/string_database/scripts/string_cli.py dashboard \
  --title "Synthetic Cancer Gene Network & Pathway Analysis" \
  --map_file results/mapped_genes.tsv \
  --network_file results/network.tsv \
  --ppi_file results/ppi_stats.tsv \
  --enrichment_file results/kegg_enrichment.tsv \
  --output results/dashboard.html
```

---

## Agent Harness Integration

This skill conforms to standard Agent Skill specifications and can be used across various AI agent harnesses:

### 1. Workspace Configuration
1. Place the repository in the workspace or add `skills/string_database` to your agent's skill search paths.
2. The agent discovers `skills/string_database/SKILL.md` automatically.
3. When answering questions about protein interactions or gene enrichment, the agent invokes `string_cli.py` to fetch data, inspects results safely, and presents structured answers.

### 2. Execution Environment
- Ensure the agent environment has Python 3.10+ and `uv` installed to execute CLI commands and generate interactive HTML artifacts.

---

## Synthetic Sample Datasets

All datasets in `sample_data/` are 100% synthetic, containing public gene symbols and simulated numerical values. They contain no protected health information (PHI):

- `sample_data/synthetic_cancer_genes.txt`: 15 canonical cancer-associated gene symbols for testing mapping and over-representation analysis.
- `sample_data/synthetic_ranked_expression.tsv`: 30 ranked gene entries with simulated signed scores for testing the Values/Ranks workflow.
- `sample_data/synthetic_mapping_queries.txt`: Mixed symbols, UniProt accessions, and Ensembl protein IDs for testing batch normalization.

---

## Testing and Verification

Run the full automated test suite:

```bash
uv run --with pytest --with polite-http pytest tests/ -v
```

### Test Suite Components
- `tests/test_cli_parsing.py`: Unit tests for all CLI subcommands, flags, and argument resolvers.
- `tests/test_species_lookup.py`: Unit tests verifying model organism Taxon ID mappings.
- `tests/test_enrichment_filtering.py`: Unit tests for category and FDR threshold filtering.
- `tests/test_valuesranks_validation.py`: Unit tests validating input TSV formats.
- `tests/test_live_smoke.py`: Live integration smoke tests querying STRING API v12.0 endpoints for mapping, network retrieval, PPI enrichment, functional enrichment, and SVG rendering.

---

## License

This software and skill suite are distributed under the terms of the Apache License, Version 2.0. See the [LICENSE](LICENSE) file for the full text.
