"""Unit tests for string_cli.py CLI argument parsing and identifier resolution.

These tests exercise the real parser and resolver imported from the skill; no
network access and no fixtures on disk are required.
"""

import os
import tempfile
import unittest

from harness import run_cli  # noqa: F401  (ensures scripts dir is on sys.path)
from string_cli import build_parser, resolve_identifiers


class TestCLIParsing(unittest.TestCase):
    def setUp(self):
        self.parser = build_parser()

    def test_species_parser(self):
        args = self.parser.parse_args(["species", "--query", "human"])
        self.assertEqual(args.subcommand, "species")
        self.assertEqual(args.query, "human")

    def test_map_parser(self):
        args = self.parser.parse_args(["map", "-i", "TP53", "MDM2", "-s", "9606", "-o", "out.tsv", "--limit_to_best"])
        self.assertEqual(args.subcommand, "map")
        self.assertEqual(args.identifiers, ["TP53", "MDM2"])
        self.assertEqual(args.species, 9606)
        self.assertEqual(args.output, "out.tsv")
        self.assertTrue(args.limit_to_best)
        self.assertEqual(args.format, "tsv")

    def test_network_parser(self):
        args = self.parser.parse_args([
            "network", "-i", "TP53", "MDM2", "-s", "9606", "--required_score", "700",
            "--network_type", "physical", "--add_nodes", "3", "--summary", "-o", "net.tsv"
        ])
        self.assertEqual(args.subcommand, "network")
        self.assertEqual(args.species, 9606)
        self.assertEqual(args.required_score, 700)
        self.assertEqual(args.network_type, "physical")
        self.assertEqual(args.add_nodes, 3)
        self.assertTrue(args.summary)

    def test_enrichment_parser(self):
        args = self.parser.parse_args([
            "enrichment", "-i", "TP53", "MDM2", "-s", "9606",
            "--category", "KEGG", "--fdr", "0.01", "--limit", "15", "--summary", "-o", "enrich.tsv"
        ])
        self.assertEqual(args.category, "KEGG")
        self.assertEqual(args.fdr, 0.01)
        self.assertEqual(args.limit, 15)
        self.assertTrue(args.summary)

    def test_ppi_enrichment_parser(self):
        args = self.parser.parse_args(["ppi-enrichment", "-i", "TP53", "-s", "9606", "--required_score", "500", "-o", "p.tsv"])
        self.assertEqual(args.subcommand, "ppi-enrichment")
        self.assertEqual(args.required_score, 500)

    def test_image_parser(self):
        args = self.parser.parse_args([
            "image", "-i", "TP53", "-s", "9606", "-f", "svg",
            "--network_flavor", "confidence", "--hide_node_labels", "-o", "img.svg"
        ])
        self.assertEqual(args.format, "svg")
        self.assertEqual(args.network_flavor, "confidence")
        self.assertTrue(args.hide_node_labels)

    def test_valuesranks_parsers(self):
        args_key = self.parser.parse_args(["valuesranks-key", "-o", "key.json"])
        self.assertEqual(args_key.subcommand, "valuesranks-key")

        args_sub = self.parser.parse_args([
            "valuesranks-submit", "--input_file", "ranked.tsv",
            "-s", "9606", "--api_key", "supplied-key", "-o", "job.json"
        ])
        self.assertEqual(args_sub.species, 9606)
        self.assertEqual(args_sub.api_key, "supplied-key")

        args_st = self.parser.parse_args([
            "valuesranks-status", "--job_id", "job123", "--api_key", "supplied-key", "--wait", "-o", "res.tsv"
        ])
        self.assertEqual(args_st.job_id, "job123")
        self.assertTrue(args_st.wait)

    def test_api_key_defaults_to_environment_variable(self):
        """Credentials may come from the environment instead of the command line."""
        os.environ["STRING_API_KEY"] = "env-provided-key"
        try:
            parser = build_parser()  # defaults are read when the parser is built
            args = parser.parse_args([
                "valuesranks-submit", "--input_file", "ranked.tsv", "-s", "9606", "-o", "job.json"
            ])
            self.assertEqual(args.api_key, "env-provided-key")
        finally:
            del os.environ["STRING_API_KEY"]

    def test_dashboard_parser_flags(self):
        args = self.parser.parse_args([
            "dashboard", "--title", "Test Dashboard",
            "--map_file", "map.tsv", "--network_file", "net.tsv",
            "--no-fetch-structures", "--structure-timeout", "2.5",
            "--output", "dash.html"
        ])
        self.assertEqual(args.title, "Test Dashboard")
        self.assertFalse(args.fetch_structures)
        self.assertEqual(args.structure_timeout, 2.5)

        default_args = self.parser.parse_args(["dashboard", "--map_file", "map.tsv", "-o", "d.html"])
        self.assertTrue(default_args.fetch_structures)

    def test_log_level_option(self):
        args = self.parser.parse_args(["--log-level", "DEBUG", "species"])
        self.assertEqual(args.log_level, "DEBUG")

    def test_parser_rejects_missing_required_output(self):
        with self.assertRaises(SystemExit):
            self.parser.parse_args(["map", "-i", "TP53", "-s", "9606"])

    def test_parser_rejects_invalid_choice(self):
        with self.assertRaises(SystemExit):
            self.parser.parse_args(["map", "-i", "TP53", "-s", "9606", "-f", "xml", "-o", "out"])

    def test_resolve_identifiers_inline_tokens(self):
        self.assertEqual(
            resolve_identifiers(["TP53", "MDM2,CDKN1A", "RB1"]),
            ["TP53", "MDM2", "CDKN1A", "RB1"],
        )

    def test_resolve_identifiers_from_file(self):
        """Uses a temp directory so the test is independent of the working directory."""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "ids.txt")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("# comment line\nTP53\nMDM2\n\nCDKN1A\n")
            self.assertEqual(resolve_identifiers([f"@{path}"]), ["TP53", "MDM2", "CDKN1A"])

    def test_resolve_identifiers_from_string_result_tsv(self):
        """A STRING result table can be piped back in: header and extra columns are dropped."""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "mapped.tsv")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("queryItem\tqueryIndex\tstringId\tannotation\n")
                handle.write("TP53\t0\t9606.ENSP00000269305\tCellular tumor antigen p53; acts as a suppressor\n")
                handle.write("MDM2\t1\t9606.ENSP00000258149\tE3 ubiquitin-protein ligase Mdm2\n")
            self.assertEqual(resolve_identifiers([f"@{path}"]), ["TP53", "MDM2"])

    def test_resolve_identifiers_keeps_non_header_first_row(self):
        """A plain list whose first entry is not a STRING header keeps every line."""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "ids.txt")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("TP53\nMDM2\n")
            self.assertEqual(resolve_identifiers([f"@{path}"]), ["TP53", "MDM2"])

    def test_resolve_identifiers_missing_file_exits(self):
        with self.assertRaises(SystemExit) as ctx:
            resolve_identifiers(["@sample_data/nonexistent_ids.txt"])
        self.assertEqual(ctx.exception.code, 1)


class TestCLIErrorPaths(unittest.TestCase):
    """Offline error paths: these must fail loudly without touching the network."""

    def test_missing_identifier_file_exits_nonzero(self):
        proc = run_cli("map", "-i", "@sample_data/nonexistent_genes.txt", "-s", "9606", "-o", "results/should_not_exist.tsv")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("Identifier file not found", proc.stderr)

    def test_dashboard_requires_at_least_one_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            proc = run_cli("dashboard", "-o", os.path.join(tmp, "dash.html"))
            self.assertEqual(proc.returncode, 2)
            self.assertIn("No input files supplied", proc.stderr)

    def test_dashboard_missing_input_file_fails_loudly(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = os.path.join(tmp, "dash.html")
            proc = run_cli("dashboard", "--map_file", os.path.join(tmp, "absent.tsv"), "-o", output)
            self.assertEqual(proc.returncode, 1)
            self.assertIn("not found", proc.stderr)
            self.assertFalse(os.path.exists(output), "a dashboard was written despite missing inputs")

    def test_valuesranks_submit_requires_api_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            ranked = os.path.join(tmp, "ranked.tsv")
            with open(ranked, "w", encoding="utf-8") as handle:
                handle.write("TP53\t1.0\n")
            env_key = os.environ.pop("STRING_API_KEY", None)
            try:
                proc = run_cli(
                    "valuesranks-submit", "--input_file", ranked, "-s", "9606",
                    "-o", os.path.join(tmp, "job.json"),
                )
            finally:
                if env_key is not None:
                    os.environ["STRING_API_KEY"] = env_key
            self.assertEqual(proc.returncode, 2)
            self.assertIn("No API key supplied", proc.stderr)

    def test_diagnostics_go_to_stderr_not_stdout(self):
        """stdout stays machine-consumable; diagnostics are logged to stderr."""
        proc = run_cli("map", "-i", "@sample_data/nonexistent_genes.txt", "-s", "9606", "-o", "results/test_diagnostic.tsv")
        self.assertEqual(proc.stdout.strip(), "")
        self.assertIn("ERROR", proc.stderr)


if __name__ == "__main__":
    unittest.main()
