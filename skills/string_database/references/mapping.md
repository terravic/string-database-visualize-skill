# Mapping Identifiers in STRING Database

This reference document explains how STRING resolves gene names, protein symbols, UniProt accessions, and Ensembl identifiers to internal STRING protein identifiers (`stringId`).

---

## Identifier Resolution Mechanics

STRING Database maps user-supplied queries through an internal alias table that indexes:
- Official gene symbols (e.g. `TP53`, `EGFR`, `BRCA1`)
- UniProtKB Accessions & IDs (e.g. `P04637`, `P53_HUMAN`)
- Ensembl Gene and Protein IDs (e.g. `ENSG00000141510`, `ENSP00000269305`)
- NCBI Gene IDs (Entrez Gene, e.g. `7157`)
- RefSeq Protein IDs (e.g. `NP_000537`)

### Ambiguity and Isoforms
When an input identifier matches multiple proteins (e.g. alternative splice isoforms, duplicated paralogs, or common aliases), the STRING API returns multiple candidate matches sorted in descending order of matching confidence score.

Using `--limit_to_best` in `string_cli.py` retains only the top-scoring candidate per query item.

---

## CLI Mapping Command

```bash
uv run skills/string_database/scripts/string_cli.py map \
  --identifiers TP53 MDM2 CDKN1A \
  --species 9606 \
  --limit_to_best \
  --format tsv \
  --output results/mapped_identifiers.tsv
```

### Command Flags
- `--identifiers`: One or more space-separated identifier strings, or `@<file_path>` pointing to a file with one identifier per line.
- `--species`: NCBI Taxon ID (e.g. `9606` for Human). Required.
- `--echo_query`: `1` (default) to include the original query item in output, `0` to omit.
- `--limit_to_best`: Filter output to keep only the highest-scoring candidate per input query item.
- `--format`: Output format, either `tsv` (default) or `json`.
- `--output`: File path where results will be written.

---

## Output Schema (TSV Columns)

When `--format tsv` is selected, the output TSV contains the following columns:

| Column Name | Type | Description |
| :--- | :--- | :--- |
| `queryIndex` | Integer | Zero-based index of the query item in the input list. |
| `queryItem` | String | Original query string entered by the user (if `--echo_query 1`). |
| `stringId` | String | Fully qualified STRING protein identifier (e.g. `9606.ENSP00000269305`). |
| `ncbiTaxonId` | Integer | NCBI Taxonomy ID for the organism. |
| `taxonName` | String | Scientific name of the species (e.g. `Homo sapiens`). |
| `preferredName` | String | Canonical gene/protein symbol used by STRING (e.g. `TP53`). |
| `annotation` | String | Concise functional summary and protein description from UniProt/RefSeq. |

### Sample TSV Output

```tsv
queryIndex	queryItem	stringId	ncbiTaxonId	taxonName	preferredName	annotation
0	TP53	9606.ENSP00000269305	9606	Homo sapiens	TP53	Cellular tumor antigen p53; Acts as a tumor suppressor in many tumor types...
1	MDM2	9606.ENSP00000258149	9606	Homo sapiens	MDM2	E3 ubiquitin-protein ligase Mdm2; E3 ubiquitin-protein ligase that mediates ubiquitination of p53/TP53...
```

---

## Best Practices

1. **Batch Mapping**: For gene lists with more than 10 identifiers, store them in a clean text file and pass `--identifiers @<file_path>`.
2. **Reviewing Unmapped Identifiers**: Compare input count against output row count to detect deprecated symbols or typos.
3. **Use Canonical IDs in Subsequent Steps**: Downstream CLI subcommands (`network`, `enrichment`, `ppi-enrichment`, `image`) accept both original symbols and fully qualified STRING IDs (`stringId`), but using `stringId` guarantees zero ambiguity.
