"""Live integration tests against the STRING Database API v12.0.

Every test here performs real HTTP requests through the real CLI and inspects the
payloads that come back - there are no mocks, no recorded responses and no
committed fixtures. Outputs are written to a private temporary directory (kept on
request via ``KEEP_TEST_OUTPUT=1`` for debugging a red build).
"""

import json
import os
import tempfile
import unittest

from harness import live_string, read_tsv, run_cli, slow_async, SAMPLE_DATA_DIR

SEED_GENES = ["TP53", "MDM2", "CDKN1A", "RB1", "ATM"]
TP53_STRING_ID = "9606.ENSP00000269305"
MDM2_STRING_ID = "9606.ENSP00000258149"


@live_string
class TestLiveSmoke(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory(prefix="string_smoke_")
        cls.test_dir = cls._tmp.name

    @classmethod
    def tearDownClass(cls):
        if os.getenv("KEEP_TEST_OUTPUT") == "1":
            print(f"\n[tests] smoke outputs kept in {cls.test_dir}")
            return
        cls._tmp.cleanup()

    def out(self, name: str) -> str:
        return os.path.join(self.test_dir, name)

    # ------------------------------------------------------------------
    # Identifier resolution
    # ------------------------------------------------------------------
    def test_live_species(self):
        proc = run_cli("species", "--query", "human")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("9606", proc.stdout)
        self.assertIn("Homo sapiens", proc.stdout)

    def test_live_map(self):
        out_file = self.out("map.tsv")
        run_cli("map", "-i", "TP53", "MDM2", "-s", "9606", "--limit_to_best", "-o", out_file, check=True)
        header, rows = read_tsv(out_file)
        for column in ("queryItem", "stringId", "preferredName", "ncbiTaxonId"):
            self.assertIn(column, header, f"mapping schema drift: missing '{column}'")
        self.assertEqual(len(rows), 2, "--limit_to_best should return one row per query")
        content = "\n".join(rows)
        self.assertIn(TP53_STRING_ID, content)
        self.assertIn(MDM2_STRING_ID, content)

    def test_live_map_rejects_invalid_species(self):
        """Error diagnostics must actually fire against the live service."""
        proc = run_cli("map", "-i", "TP53", "-s", "999999999", "-o", self.out("bad.tsv"))
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("HINT", proc.stderr)

    # ------------------------------------------------------------------
    # Networks
    # ------------------------------------------------------------------
    def test_live_network_respects_score_threshold(self):
        out_file = self.out("network.tsv")
        proc = run_cli(
            "network", "-i", *SEED_GENES, "-s", "9606",
            "--required_score", "700", "--summary", "-o", out_file, check=True,
        )
        header, rows = read_tsv(out_file)
        self.assertIn("Network summary:", proc.stdout)
        self.assertGreater(len(rows), 0, "no interactions returned for a canonical p53 network")
        for column in ("stringId_A", "stringId_B", "preferredName_A", "preferredName_B", "score"):
            self.assertIn(column, header, f"network schema drift: missing '{column}'")
        score_index = header.index("score")
        self.assertTrue(
            all(float(row.split("\t")[score_index]) >= 0.7 for row in rows),
            "--required_score 700 was not honoured by the returned edges",
        )

    def test_live_network_json_format(self):
        out_file = self.out("network.json")
        run_cli("network", "-i", "TP53", "MDM2", "-s", "9606", "-f", "json", "-o", out_file, check=True)
        with open(out_file, "r", encoding="utf-8") as handle:
            edges = json.load(handle)
        self.assertIsInstance(edges, list)
        self.assertGreater(len(edges), 0)
        self.assertIn("score", edges[0])

    def test_live_partners_respects_limit_and_score(self):
        out_file = self.out("partners.tsv")
        run_cli(
            "partners", "-i", TP53_STRING_ID, "-s", "9606",
            "--limit", "10", "--required_score", "700", "-o", out_file, check=True,
        )
        header, rows = read_tsv(out_file)
        self.assertGreater(len(rows), 0)
        self.assertLessEqual(len(rows), 10, "--limit was not honoured")
        score_index = header.index("score")
        self.assertTrue(all(float(row.split("\t")[score_index]) >= 0.7 for row in rows))

    def test_live_ppi_enrichment_reports_statistics(self):
        out_file = self.out("ppi.tsv")
        proc = run_cli("ppi-enrichment", "-i", *SEED_GENES, "-s", "9606", "-o", out_file, check=True)
        self.assertIn("PPI Enrichment Statistical Report:", proc.stdout)
        header, rows = read_tsv(out_file)
        self.assertEqual(len(rows), 1, "PPI enrichment should return a single statistics row")
        record = dict(zip(header, rows[0].split("\t"), strict=False))
        self.assertEqual(int(record["number_of_nodes"]), len(SEED_GENES))
        self.assertGreater(int(record["number_of_edges"]), 0)
        self.assertLess(float(record["p_value"]), 0.05, "a canonical p53 module should be PPI-enriched")

    # ------------------------------------------------------------------
    # Enrichment and annotation
    # ------------------------------------------------------------------
    def test_live_enrichment_applies_fdr_filter(self):
        out_file = self.out("enrichment.tsv")
        run_cli(
            "enrichment", "-i", *SEED_GENES, "-s", "9606",
            "--fdr", "0.05", "--summary", "-o", out_file, check=True,
        )
        header, rows = read_tsv(out_file)
        self.assertGreater(len(rows), 1, "live enrichment produced no rows")
        fdr_index = header.index("fdr")
        values = [float(row.split("\t")[fdr_index]) for row in rows]
        self.assertTrue(all(value <= 0.05 for value in values), "--fdr 0.05 was not applied")
        self.assertEqual(values, sorted(values), "rows are not sorted by FDR")

    def test_live_functional_terms_search(self):
        out_file = self.out("terms.tsv")
        run_cli(
            "functional-terms", "--term_text", "DNA repair", "-s", "9606",
            "--limit", "10", "-o", out_file, check=True,
        )
        _, rows = read_tsv(out_file)
        self.assertGreater(len(rows), 0)
        self.assertTrue(
            any("repair" in row.lower() for row in rows),
            "search results do not mention the queried term",
        )

    def test_live_functional_annotation(self):
        out_file = self.out("annotation.tsv")
        run_cli("functional-annotation", "-i", "TP53", "MDM2", "-s", "9606", "-o", out_file, check=True)
        header, rows = read_tsv(out_file)
        self.assertGreater(len(rows), 0)
        self.assertIn("description", header)

    # ------------------------------------------------------------------
    # Cross-species homology
    # ------------------------------------------------------------------
    def test_live_homology_best_cross_species(self):
        out_file = self.out("orthologs.tsv")
        run_cli(
            "homology-best", "-i", "TP53", "MDM2", "-s", "9606",
            "--species_b", "10090", "-o", out_file, check=True,
        )
        _, rows = read_tsv(out_file)
        self.assertGreater(len(rows), 0, "no mouse orthologs returned for TP53/MDM2")
        self.assertTrue(any("10090." in row for row in rows), "no mouse STRING IDs in the ortholog table")

    def test_live_homology_within_species(self):
        out_file = self.out("homology.tsv")
        run_cli("homology", "-i", "TP53", "-s", "9606", "-o", out_file, check=True)
        self.assertTrue(os.path.isfile(out_file))

    # ------------------------------------------------------------------
    # Images
    # ------------------------------------------------------------------
    def test_live_image_svg_is_really_svg(self):
        out_file = self.out("network.svg")
        run_cli(
            "image", "-i", "TP53", "MDM2", "-s", "9606", "-f", "svg",
            "--network_flavor", "confidence", "-o", out_file, check=True,
        )
        with open(out_file, "r", encoding="utf-8", errors="ignore") as handle:
            head = handle.read(4096)
        self.assertIn("<svg", head, "response was not an SVG document")
        self.assertNotIn("<html", head.lower(), "received an HTML error page instead of an image")

    def test_live_image_png_has_png_magic_bytes(self):
        out_file = self.out("network.png")
        run_cli("image", "-i", "TP53", "MDM2", "-s", "9606", "-f", "image", "-o", out_file, check=True)
        with open(out_file, "rb") as handle:
            self.assertEqual(handle.read(8), b"\x89PNG\r\n\x1a\n", "file is not a valid PNG")

    # ------------------------------------------------------------------
    # Values/Ranks asynchronous workflow
    # ------------------------------------------------------------------
    def test_live_valuesranks_key(self):
        out_file = self.out("api_key.json")
        proc = run_cli("valuesranks-key", "-o", out_file, check=True)
        self.assertIn("API Key:", proc.stdout)
        with open(out_file, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
        key = payload.get("api_key") if isinstance(payload, dict) else payload[0].get("api_key")
        self.assertTrue(key, "STRING did not return an anonymous API key")

    @slow_async
    def test_live_valuesranks_end_to_end(self):
        key_file = self.out("vr_key.json")
        run_cli("valuesranks-key", "-o", key_file, check=True)
        with open(key_file, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
        api_key = payload.get("api_key") if isinstance(payload, dict) else payload[0].get("api_key")

        job_file = self.out("vr_job.json")
        proc = run_cli(
            "valuesranks-submit",
            "--input_file", os.path.join(SAMPLE_DATA_DIR, "synthetic_ranked_expression.tsv"),
            "-s", "9606", "--api_key", api_key, "-o", job_file, check=True,
        )
        self.assertIn("Job ID:", proc.stdout)
        with open(job_file, "r", encoding="utf-8") as handle:
            job_payload = json.load(handle)
        job_id = job_payload.get("job_id") if isinstance(job_payload, dict) else job_payload[0].get("job_id")
        self.assertTrue(job_id)

        results_file = self.out("vr_results.tsv")
        run_cli(
            "valuesranks-status", "--job_id", job_id, "--api_key", api_key,
            "--wait", "--timeout", "900", "-o", results_file, check=True, timeout=1000,
        )
        self.assertGreater(os.path.getsize(results_file), 0)

        # The payload must be the real enrichment table STRING documents, not a
        # status blob that happened to be written to the results path.
        with open(results_file, "r", encoding="utf-8") as handle:
            header = handle.readline().rstrip("\r\n").split("\t")
            first_row = handle.readline().rstrip("\r\n").split("\t")
        for column in ("category", "termID", "falseDiscoveryRate", "proteinLabels", "proteinInputValues"):
            self.assertIn(column, header, f"missing '{column}' in GSEA results header")
        self.assertEqual(len(first_row), len(header), "result row does not match header width")

        record = dict(zip(header, first_row, strict=False))
        float(record["falseDiscoveryRate"])  # must be numeric
        # Every reported protein must come from the ranking we submitted.
        with open(os.path.join(SAMPLE_DATA_DIR, "synthetic_ranked_expression.tsv"), encoding="utf-8") as handle:
            submitted = {
                line.split("\t")[0].strip()
                for line in handle
                if line.strip() and not line.startswith("#")
            }
        reported = {label for label in record["proteinInputLabels"].split(",") if label}
        self.assertTrue(reported, "no proteins reported for the enriched term")
        self.assertTrue(
            reported <= submitted,
            f"STRING reported proteins that were never submitted: {sorted(reported - submitted)}",
        )


if __name__ == "__main__":
    unittest.main()
