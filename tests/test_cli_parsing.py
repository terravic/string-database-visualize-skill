"""Unit tests for string_cli.py CLI argument parsing."""

import os
import sys
import unittest

# Add scripts directory to path
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "skills", "string_database", "scripts")))
from string_cli import build_parser, resolve_identifiers


class TestCLIParsing(unittest.TestCase):
    def setUp(self):
        self.parser = build_parser()

    def test_species_parser(self):
        args = self.parser.parse_args(["species", "--query", "human"])
        self.assertEqual(args.subcommand, "species")
        self.assertEqual(args.query, "human")

    def test_map_parser(self):
        args = self.parser.parse_args(["map", "-i", "TP53", "MDM2", "-s", "9606", "-o", "results/test_out.tsv", "--limit_to_best"])
        self.assertEqual(args.subcommand, "map")
        self.assertEqual(args.identifiers, ["TP53", "MDM2"])
        self.assertEqual(args.species, 9606)
        self.assertEqual(args.output, "results/test_out.tsv")
        self.assertTrue(args.limit_to_best)
        self.assertEqual(args.format, "tsv")

    def test_network_parser(self):
        args = self.parser.parse_args([
            "network", "-i", "TP53", "MDM2", "-s", "9606", "--required_score", "700",
            "--network_type", "physical", "--add_nodes", "3", "--summary", "-o", "results/test_net.tsv"
        ])
        self.assertEqual(args.subcommand, "network")
        self.assertEqual(args.species, 9606)
        self.assertEqual(args.required_score, 700)
        self.assertEqual(args.network_type, "physical")
        self.assertEqual(args.add_nodes, 3)
        self.assertTrue(args.summary)
        self.assertEqual(args.output, "results/test_net.tsv")

    def test_enrichment_parser(self):
        args = self.parser.parse_args([
            "enrichment", "-i", "TP53", "MDM2", "-s", "9606",
            "--category", "KEGG", "--fdr", "0.01", "--limit", "15", "--summary", "-o", "results/test_enrich.tsv"
        ])
        self.assertEqual(args.subcommand, "enrichment")
        self.assertEqual(args.category, "KEGG")
        self.assertEqual(args.fdr, 0.01)
        self.assertEqual(args.limit, 15)
        self.assertTrue(args.summary)

    def test_ppi_enrichment_parser(self):
        args = self.parser.parse_args([
            "ppi-enrichment", "-i", "TP53", "MDM2", "-s", "9606", "--required_score", "500", "-o", "results/test_ppi.tsv"
        ])
        self.assertEqual(args.subcommand, "ppi-enrichment")
        self.assertEqual(args.required_score, 500)

    def test_image_parser(self):
        args = self.parser.parse_args([
            "image", "-i", "TP53", "MDM2", "-s", "9606", "-f", "svg",
            "--network_flavor", "confidence", "--hide_node_labels", "-o", "results/test_img.svg"
        ])
        self.assertEqual(args.subcommand, "image")
        self.assertEqual(args.format, "svg")
        self.assertEqual(args.network_flavor, "confidence")
        self.assertTrue(args.hide_node_labels)

    def test_valuesranks_parsers(self):
        # key
        args_key = self.parser.parse_args(["valuesranks-key", "-o", "results/test_key.json"])
        self.assertEqual(args_key.subcommand, "valuesranks-key")
        self.assertEqual(args_key.output, "results/test_key.json")

        # submit
        args_sub = self.parser.parse_args([
            "valuesranks-submit", "--input_file", "sample_data/synthetic_ranked_expression.tsv",
            "-s", "9606", "--api_key", "testkey", "-o", "results/test_submit.json"
        ])
        self.assertEqual(args_sub.subcommand, "valuesranks-submit")
        self.assertEqual(args_sub.species, 9606)
        self.assertEqual(args_sub.api_key, "testkey")

        # status
        args_st = self.parser.parse_args([
            "valuesranks-status", "--job_id", "job123", "--api_key", "testkey", "--wait", "-o", "results/test_results.tsv"
        ])
        self.assertEqual(args_st.subcommand, "valuesranks-status")
        self.assertEqual(args_st.job_id, "job123")
        self.assertTrue(args_st.wait)

    def test_dashboard_parser(self):
        args = self.parser.parse_args([
            "dashboard", "--title", "Test Dashboard",
            "--map_file", "results/test_map.tsv",
            "--network_file", "results/test_net.tsv",
            "--output", "results/test_dash.html"
        ])
        self.assertEqual(args.subcommand, "dashboard")
        self.assertEqual(args.title, "Test Dashboard")
        self.assertEqual(args.map_file, "results/test_map.tsv")
        self.assertEqual(args.output, "results/test_dash.html")

    def test_resolve_identifiers(self):
        # Direct list
        res = resolve_identifiers(["TP53", "MDM2,CDKN1A", "RB1"])
        self.assertEqual(res, ["TP53", "MDM2", "CDKN1A", "RB1"])

        # File reference
        tmp_file = "results/test_ids_resolver.txt"
        with open(tmp_file, "w") as f:
            f.write("# comment line\nTP53\nMDM2\n\nCDKN1A\n")
        res_file = resolve_identifiers([f"@{tmp_file}"])
        self.assertEqual(res_file, ["TP53", "MDM2", "CDKN1A"])
        if os.path.exists(tmp_file):
            os.remove(tmp_file)


if __name__ == "__main__":
    unittest.main()
