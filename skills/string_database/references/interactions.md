# Protein-Protein Interactions and Network Extraction

This reference document details interaction querying, subnetwork extraction, interaction partner retrieval, and image generation using STRING API v12.0.

---

## Interaction Types: Functional vs. Physical

STRING distinguishes between two primary network modes:

1. **Functional Networks (`functional`, default)**:
   - Includes physical binding complexes as well as indirect functional links (e.g. participation in the same pathway, shared upstream regulators, transcriptional co-regulation, or shared multi-protein machinery).
   - Recommended for biological context discovery, hypothesis generation, and pathway exploration.

2. **Physical Networks (`physical`)**:
   - Strictly limited to direct physical protein-protein interactions (e.g. binary interactions from yeast two-hybrid, cross-linking mass spectrometry, co-immunoprecipitation, or direct crystal/cryo-EM complexes).
   - Recommended when modeling structural complexes or direct enzymatic modification targets (e.g. kinase-substrate pairs).

---

## CLI Interaction Subcommands

### 1. Retrieve Network Interactions (`network`)

Extracts the internal interaction network among a set of user-provided seed proteins.

```bash
uv run skills/string_database/scripts/string_cli.py network \
  --identifiers 9606.ENSP00000269305 9606.ENSP00000258149 9606.ENSP00000256078 \
  --species 9606 \
  --required_score 700 \
  --network_type functional \
  --add_nodes 5 \
  --summary \
  --output results/network.tsv
```

#### Flags
- `--identifiers`: List of identifiers or `@<filepath>`.
- `--species`: NCBI Taxon ID. Required.
- `--required_score`: Integer threshold between `0` and `1000` (e.g. `400` for medium, `700` for high confidence).
- `--network_type`: `functional` (default) or `physical`.
- `--add_nodes`: Number of additional interactor proteins to pull into the network to connect isolated seeds.
- `--summary`: Print node count, edge count, and mean confidence score to stdout.
- `--output`: Output file destination.

---

### 2. Retrieve Interaction Partners (`partners`)

Retrieves the top interactors for a set of seed proteins, sorted by interaction confidence score.

```bash
uv run skills/string_database/scripts/string_cli.py partners \
  --identifiers 9606.ENSP00000269305 \
  --species 9606 \
  --limit 20 \
  --required_score 700 \
  --output results/tp53_top_partners.tsv
```

#### Flags
- `--limit`: Maximum number of partners to retrieve per seed protein.
- `--required_score`: Confidence score threshold (0-1000).

---

### 3. Generate Network Visualizations (`image`)

Generates high-resolution raster (PNG) or scalable vector graphics (SVG) diagrams of the interaction network.

```bash
uv run skills/string_database/scripts/string_cli.py image \
  --identifiers TP53 MDM2 CDKN1A RB1 \
  --species 9606 \
  --format svg \
  --network_flavor confidence \
  --output results/network_visualization.svg
```

#### Flags
- `--format`: Image format: `image` (standard PNG), `highres_image` (high-resolution PNG), or `svg` (vector graphic).
- `--network_flavor`:
  - `evidence`: Edge color denotes evidence type (green for neighborhood, red for fusion, blue for co-occurrence, black for coexpression, purple for experimental, cyan for curated databases, yellow for textmining).
  - `confidence`: Edge thickness reflects confidence score.
  - `actions`: Edge style reflects molecular action modes (activation, inhibition, binding, catalysis, post-translational modification).
- `--add_color_nodes`: Number of additional interactors to pull into the graph (rendered as white nodes).
- `--hide_node_labels`: Flag to hide protein names inside nodes for dense networks.

---

## Network TSV Output Columns

| Column Name | Type | Description |
| :--- | :--- | :--- |
| `stringId_A` | String | STRING identifier for protein A. |
| `stringId_B` | String | STRING identifier for protein B. |
| `preferredName_A` | String | Gene symbol for protein A. |
| `preferredName_B` | String | Gene symbol for protein B. |
| `ncbiTaxonId` | Integer | NCBI Taxon ID. |
| `score` | Float | Combined confidence score (0.000 to 1.000). |
| `nscore` | Float | Gene neighborhood score. |
| `fscore` | Float | Gene fusion score. |
| `pscore` | Float | Phylogenetic co-occurrence score. |
| `ascore` | Float | Co-expression score. |
| `escore` | Float | Experimental / biochemical data score. |
| `dscore` | Float | Curated database score. |
| `tscore` | Float | Textmining co-mention score. |

---

## Best Practices

1. **Threshold Selection**: Use `--required_score 700` when focusing on verified pathways to suppress false positives from textmining.
2. **Subnetwork Bridging**: When seed proteins appear disconnected, use `--add_nodes 5` or `--add_nodes 10` to identify intermediate hub proteins bridging the pathways.
3. **Publication Figures**: For publications and reports, select `--format svg` for scalable vectors, or `--format highres_image` for raster figures.
