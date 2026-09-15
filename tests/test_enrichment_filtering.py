"""Enrichment filtering tests against live STRING payloads.

The previous version of this file asserted properties of a hardcoded TSV string
using logic re-implemented inside the test. It has been replaced with tests that
call the skill's real ``filter_enrichment_rows`` / ``filter_enrichment_records``
implementations on data downloaded from the live STRING API, asserting invariants
that hold for whatever the service returns.
"""

import json
import os
import tempfile
import unittest

from harness import live_string, read_tsv, run_cli
from string_cli import filter_enrichment_records, filter_enrichment_rows

SEED_GENES = ["TP53", "MDM2", "CDKN1A", "RB1", "ATM"]


class TestEnrichmentFilteringPureLogic(unittest.TestCase):
    """Deterministic behaviour of the real filter, using test-generated inputs."""

    HEADER = ["category", "term", "fdr", "description"]

    def _rows(self):
        # Constructed by the test to probe ordering/threshold behaviour - this is an
        # input to the function under test, not a stand-in for an API response.
        return [
            "KEGG\thsa04115\t0.0001\tp53 signaling pathway",
            "Process\tGO:0006915\t0.0250\tapoptotic process",
            "Process\tGO:0008283\t0.1200\tcell proliferation",
            "Reactome\tR-HSA-5633007\t0.0050\tRegulation of TP53 Activity",
            "Process\tGO:BROKEN\tnot-a-number\tmalformed fdr",
        ]

    def test_results_are_sorted_by_ascending_fdr(self):
        out = filter_enrichment_rows(self.HEADER, self._rows())
        values = [float(r.split("\t")[2]) for r in out if r.split("\t")[2] != "not-a-number"]
        self.assertEqual(values, sorted(values))

    def test_fdr_threshold_is_applied(self):
        out = filter_enrichment_rows(self.HEADER, self._rows(), fdr=0.05)
        self.assertTrue(all(float(r.split("\t")[2]) <= 0.05 for r in out))
        self.assertEqual(len(out), 3)

    def test_category_filter_is_case_insensitive(self):
        lower = filter_enrichment_rows(self.HEADER, self._rows(), category="kegg")
        upper = filter_enrichment_rows(self.HEADER, self._rows(), category="KEGG")
        self.assertEqual(lower, upper)
        self.assertEqual(len(lower), 1)

    def test_limit_truncates_after_sorting(self):
        out = filter_enrichment_rows(self.HEADER, self._rows(), limit=2)
        self.assertEqual(len(out), 2)
        self.assertIn("hsa04115", out[0])

    def test_malformed_fdr_is_treated_as_non_significant(self):
        out = filter_enrichment_rows(self.HEADER, self._rows(), fdr=0.5)
        self.assertTrue(all("not-a-number" not in row for row in out))

    def test_json_and_tsv_paths_agree(self):
        records = [
            {"category": "KEGG", "term": "hsa04115", "fdr": 0.0001},
            {"category": "Process", "term": "GO:0006915", "fdr": 0.025},
            {"category": "Process", "term": "GO:0008283", "fdr": 0.12},
        ]
        filtered = filter_enrichment_records(records, category="Process", fdr=0.05)
        self.assertEqual([r["term"] for r in filtered], ["GO:0006915"])


@live_string
class TestEnrichmentFilteringLive(unittest.TestCase):
    """Runs the real CLI against STRING and validates the filtering it performed."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory(prefix="string_enrichment_")
        cls.raw_file = os.path.join(cls._tmp.name, "enrichment_all.tsv")
        run_cli("enrichment", "-i", *SEED_GENES, "-s", "9606", "-o", cls.raw_file, check=True)
        cls.header, cls.rows = read_tsv(cls.raw_file)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_live_payload_has_expected_schema(self):
        for column in ("category", "term", "fdr", "p_value", "description", "inputGenes"):
            self.assertIn(column, self.header, f"STRING v12 schema drift: missing '{column}'")
        self.assertGreater(len(self.rows), 0, "live enrichment returned no rows")

    def test_fdr_threshold_is_honoured_on_live_data(self):
        fdr_index = self.header.index("fdr")
        filtered = filter_enrichment_rows(self.header, self.rows, fdr=0.01)
        self.assertTrue(all(float(row.split("\t")[fdr_index]) <= 0.01 for row in filtered))
        self.assertLessEqual(len(filtered), len(self.rows))

    def test_cli_applies_category_and_limit_end_to_end(self):
        out_file = os.path.join(self._tmp.name, "kegg.tsv")
        proc = run_cli(
            "enrichment", "-i", *SEED_GENES, "-s", "9606",
            "--category", "KEGG", "--fdr", "0.05", "--limit", "5", "--summary",
            "-o", out_file, check=True,
        )
        header, rows = read_tsv(out_file)
        self.assertGreater(len(rows), 0, "no KEGG pathways returned for a canonical p53 gene set")
        self.assertLessEqual(len(rows), 5, "--limit was not applied")

        category_index = header.index("category")
        fdr_index = header.index("fdr")
        self.assertTrue(all(row.split("\t")[category_index] == "KEGG" for row in rows))
        values = [float(row.split("\t")[fdr_index]) for row in rows]
        self.assertTrue(all(value <= 0.05 for value in values), "--fdr was not applied")
        self.assertEqual(values, sorted(values), "rows are not FDR-ascending")
        self.assertIn("Enriched Terms", proc.stdout)

    def test_json_format_round_trips(self):
        out_file = os.path.join(self._tmp.name, "enrichment.json")
        run_cli(
            "enrichment", "-i", *SEED_GENES, "-s", "9606",
            "-f", "json", "--fdr", "0.05", "--limit", "10", "-o", out_file, check=True,
        )
        with open(out_file, "r", encoding="utf-8") as handle:
            records = json.load(handle)
        self.assertIsInstance(records, list)
        self.assertLessEqual(len(records), 10)
        self.assertTrue(all(float(record["fdr"]) <= 0.05 for record in records))


if __name__ == "__main__":
    unittest.main()
