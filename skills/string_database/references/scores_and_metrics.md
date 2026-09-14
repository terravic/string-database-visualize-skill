# STRING Scoring Calibration and Benchmarking

This reference document explains how STRING scores interaction confidence, calibrates individual evidence channels against gold standards, and integrates multiple channels into a combined confidence score.

---

## Bayesian Integration Framework

STRING integrates multiple independent evidence sources using a naive Bayesian framework.

### The Gold Standard Benchmark
Each evidence channel is independently benchmarked against a gold standard of functional association: **co-membership in the same KEGG pathway map**.

For any given evidence type $i$ with raw feature value $x_i$, STRING computes the posterior probability $S_i$ that the protein pair functions within the same pathway:
$$S_i = P(\text{functional association} \mid x_i)$$

Scores are calibrated on a scale from $0.0$ to $1.0$ (multiplied by $1000$ in integer parameters):
- $S_i = 0.500$ indicates a $50\%$ probability of sharing a KEGG pathway.
- $S_i = 0.900$ indicates a $90\%$ probability of sharing a KEGG pathway.

---

## Evidence Channels Breakdown

| Channel Code | Channel Name | Data Sources & Calibration |
| :--- | :--- | :--- |
| `escore` | **Experiments** | Direct interaction assays from IntAct, BioGRID, MINT, DIP, and PDB structural complexes. |
| `dscore` | **Databases** | Manually curated pathway databases including KEGG, Reactome, BioCyc, and GO annotations. |
| `tscore` | **Textmining** | Co-occurrence of gene names across Medline abstracts and full-text PMC articles, weighted by sentence proximity and semantic context. |
| `ascore` | **Coexpression** | Pearson correlation of gene expression levels across diverse GEO/ArrayExpress microarray and RNA-seq experiments. |
| `nscore` | **Neighborhood** | Physical proximity of genes on chromosomes across bacterial and archaeal genomes (operon conservation). |
| `fscore` | **Gene Fusion** | Gene fusion events where two separate orthologs in one organism are fused into a single polypeptide chain in another. |
| `pscore` | **Co-occurrence** | Phylogenetic profile correlation indicating coordinated evolutionary conservation or loss across phylogenetic clades. |

---

## Combined Confidence Score Calculation

Assuming conditional independence between evidence channels, STRING combines scores using a probabilistic combination formula adjusted for the prior probability of random association ($S_{\text{prior}} \approx 0.041$):

$$1 - S_{\text{combined}} = (1 - S_{\text{prior}}) \prod_{i} \frac{1 - S_i}{1 - S_{\text{prior}}}$$

This Bayesian combination ensures that:
1. Multiple weak, independent evidence channels (e.g. low textmining + moderate coexpression) combine into higher overall confidence.
2. A single high-confidence experimental interaction remains high confidence regardless of absence of other channels.
3. Scores never exceed $1.000$ ($1000$).

---

## Confidence Tiers & Usage Guidance

| Tier | Score Threshold | Recommended Use Case |
| :--- | :--- | :--- |
| **Highest Confidence** | $\ge 0.900$ | Mechanistic modeling, structural biology, drug target discovery, and publication diagrams. |
| **High Confidence** | $0.700 - 0.899$ | High-throughput functional genomics, pathway enrichment, and subnetwork module extraction. |
| **Medium Confidence** | $0.400 - 0.699$ | Default discovery mode, hypothesis exploration, and general network visualization. |
| **Low Confidence** | $0.150 - 0.399$ | Exploratory searches in non-model organisms with limited experimental coverage. |
