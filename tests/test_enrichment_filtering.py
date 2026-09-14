"""Unit tests for enrichment filtering logic."""

import json
import unittest


class TestEnrichmentFiltering(unittest.TestCase):
    def setUp(self):
        self.sample_tsv = (
            "category\tterm\tnumber_of_genes\tnumber_of_genes_in_background\tncbiTaxonId\tinputGenes\tpreferredNames\tp_value\tfdr\tdescription\n"
            "KEGG\thsa04115\t5\t70\t9606\tTP53,MDM2\tTP53,MDM2\t1.2e-6\t0.0001\tp53 signaling pathway\n"
            "Process\tGO:0006915\t4\t200\t9606\tTP53,MDM2\tTP53,MDM2\t3.5e-4\t0.0250\tapoptotic process\n"
            "Process\tGO:0008283\t2\t500\t9606\tTP53\tTP53\t0.045\t0.1200\tcell proliferation\n"
            "Reactome\tR-HSA-5633007\t3\t90\t9606\tTP53,MDM2\tTP53,MDM2\t5.1e-5\t0.0050\tRegulation of TP53 Activity\n"
        )

    def test_tsv_filtering_fdr_and_category(self):
        lines = [l for l in self.sample_tsv.splitlines() if l.strip()]
        header = lines[0].split("\t")
        rows = lines[1:]

        cat_idx = header.index("category")
        fdr_idx = header.index("fdr")

        # Filter by category KEGG
        kegg_rows = [r for r in rows if r.split("\t")[cat_idx] == "KEGG"]
        self.assertEqual(len(kegg_rows), 1)
        self.assertIn("p53 signaling pathway", kegg_rows[0])

        # Filter by FDR <= 0.05
        sig_rows = [r for r in rows if float(r.split("\t")[fdr_idx]) <= 0.05]
        self.assertEqual(len(sig_rows), 3)

    def test_json_filtering(self):
        data = [
            {"category": "KEGG", "term": "hsa04115", "fdr": 0.0001, "description": "p53 signaling pathway"},
            {"category": "Process", "term": "GO:0006915", "fdr": 0.025, "description": "apoptotic process"},
            {"category": "Process", "term": "GO:0008283", "fdr": 0.12, "description": "cell proliferation"},
        ]

        # Category Process and FDR <= 0.05
        filtered = [r for r in data if r["category"].lower() == "process" and float(r["fdr"]) <= 0.05]
        self.assertEqual(len(filtered), 1)
        self.assertEqual(filtered[0]["term"], "GO:0006915")


if __name__ == "__main__":
    unittest.main()
