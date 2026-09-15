"""Species lookup tests: behaviour of the subcommand plus live validation of taxon IDs."""

import os
import random
import tempfile
import unittest

from harness import live_string, run_cli
from string_cli import MODEL_ORGANISMS


class TestSpeciesLookupBehaviour(unittest.TestCase):
    """Exercises the search logic in cmd_species rather than restating the table."""

    def test_table_is_internally_consistent(self):
        self.assertGreaterEqual(len(MODEL_ORGANISMS), 20)
        taxon_ids = [org["taxon_id"] for org in MODEL_ORGANISMS]
        self.assertEqual(len(taxon_ids), len(set(taxon_ids)), "duplicate taxon IDs in table")
        for org in MODEL_ORGANISMS:
            self.assertIsInstance(org["taxon_id"], int)
            self.assertTrue(org["scientific_name"].strip())
            self.assertTrue(org["common_name"].strip())

    def test_listing_without_query_prints_every_organism(self):
        proc = run_cli("species")
        self.assertEqual(proc.returncode, 0)
        for org in MODEL_ORGANISMS:
            self.assertIn(str(org["taxon_id"]), proc.stdout)

    def test_search_is_case_insensitive(self):
        upper = run_cli("species", "--query", "MOUSE")
        lower = run_cli("species", "--query", "mouse")
        self.assertEqual(upper.stdout, lower.stdout)
        self.assertIn("10090", upper.stdout)
        self.assertIn("Mus musculus", upper.stdout)

    def test_search_matches_scientific_name_substring(self):
        proc = run_cli("species", "--query", "sapiens")
        self.assertIn("9606", proc.stdout)

    def test_search_matches_taxon_id(self):
        proc = run_cli("species", "--query", "7227")
        self.assertIn("Drosophila melanogaster", proc.stdout)

    def test_unknown_query_reports_no_match_and_exits_zero(self):
        proc = run_cli("species", "--query", "zzz_not_an_organism")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("No built-in match", proc.stdout)
        self.assertIn("ncbi.nlm.nih.gov/taxonomy", proc.stdout)


@live_string
class TestSpeciesIdsAreRealLive(unittest.TestCase):
    """Guards against a typo'd taxon ID shipping in the built-in table."""

    def test_sampled_taxon_ids_are_accepted_by_string(self):
        sample = random.sample(MODEL_ORGANISMS, 3)  # sampled to respect the 1 QPS limit
        with tempfile.TemporaryDirectory() as tmp:
            for org in sample:
                out_file = os.path.join(tmp, f"{org['taxon_id']}.tsv")
                proc = run_cli(
                    "functional-terms", "--term_text", "kinase",
                    "-s", org["taxon_id"], "--limit", "1", "-o", out_file,
                )
                self.assertEqual(
                    proc.returncode, 0,
                    f"STRING rejected taxon {org['taxon_id']} ({org['scientific_name']}): {proc.stderr}",
                )


if __name__ == "__main__":
    unittest.main()
