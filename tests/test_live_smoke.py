"""Live integration smoke tests against the STRING Database API v12.0."""

import os
import subprocess
import sys
import unittest

CLI_PATH = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "skills", "string_database", "scripts", "string_cli.py")
)


class TestLiveSmoke(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.test_dir = os.path.join(os.path.dirname(__file__), "..", "results", "smoke_test_outputs")
        os.makedirs(cls.test_dir, exist_ok=True)

    @classmethod
    def tearDownClass(cls):
        if os.path.exists(cls.test_dir):
            for f in os.listdir(cls.test_dir):
                try:
                    os.remove(os.path.join(cls.test_dir, f))
                except OSError:
                    pass
            try:
                os.rmdir(cls.test_dir)
            except OSError:
                pass

    def test_live_species(self):
        cmd = ["uv", "run", CLI_PATH, "species", "--query", "human"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("9606", proc.stdout)
        self.assertIn("Homo sapiens", proc.stdout)

    def test_live_map(self):
        out_file = os.path.join(self.test_dir, "test_map.tsv")
        cmd = [
            "uv", "run", CLI_PATH, "map",
            "--identifiers", "TP53", "MDM2",
            "--species", "9606",
            "--limit_to_best",
            "--output", out_file
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertTrue(os.path.isfile(out_file))
        with open(out_file, "r") as f:
            content = f.read()
        self.assertIn("9606.ENSP00000269305", content)
        self.assertIn("9606.ENSP00000258149", content)

    def test_live_network(self):
        out_file = os.path.join(self.test_dir, "test_network.tsv")
        cmd = [
            "uv", "run", CLI_PATH, "network",
            "--identifiers", "9606.ENSP00000269305", "9606.ENSP00000258149",
            "--species", "9606",
            "--required_score", "400",
            "--summary",
            "--output", out_file
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertTrue(os.path.isfile(out_file))
        self.assertIn("Network summary:", proc.stdout)

    def test_live_ppi_enrichment(self):
        out_file = os.path.join(self.test_dir, "test_ppi.tsv")
        cmd = [
            "uv", "run", CLI_PATH, "ppi-enrichment",
            "--identifiers", "TP53", "MDM2", "CDKN1A", "RB1", "ATM",
            "--species", "9606",
            "--output", out_file
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertTrue(os.path.isfile(out_file))
        self.assertIn("PPI Enrichment Statistical Report:", proc.stdout)

    def test_live_enrichment(self):
        out_file = os.path.join(self.test_dir, "test_enrich.tsv")
        cmd = [
            "uv", "run", CLI_PATH, "enrichment",
            "--identifiers", "TP53", "MDM2", "CDKN1A", "RB1",
            "--species", "9606",
            "--fdr", "0.05",
            "--summary",
            "--output", out_file
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertTrue(os.path.isfile(out_file))

    def test_live_image_svg(self):
        out_file = os.path.join(self.test_dir, "test_image.svg")
        cmd = [
            "uv", "run", CLI_PATH, "image",
            "--identifiers", "TP53", "MDM2",
            "--species", "9606",
            "--format", "svg",
            "--output", out_file
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertTrue(os.path.isfile(out_file))
        self.assertGreater(os.path.getsize(out_file), 500)


if __name__ == "__main__":
    unittest.main()
