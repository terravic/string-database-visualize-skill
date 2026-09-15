"""Dashboard tests: the HTML must be built purely from live data.

Covers the previously untested ``dashboard_builder`` module and locks in the
anti-fabrication guarantees: no hardcoded fallback identifiers, no procedurally
generated structures, and an embedded payload that matches its source files.
"""

import json
import os
import re
import tempfile
import unittest

from dashboard_builder import (
    build_dashboard_html,
    parse_pdb_ca_atoms,
    parse_ppi_stats,
    parse_tsv,
    resolve_protein_annotation,
)
from harness import live_string, live_uniprot, run_cli

SEED_GENES = ["TP53", "MDM2", "CDKN1A", "RB1", "ATM"]
APP_DATA_RE = re.compile(r"const appData = (\{.*?\});\n", re.S)

# A minimal, syntactically real PDB fragment used to test the parser itself.
PDB_FRAGMENT = "\n".join([
    "ATOM      1  N   MET A   1      10.000  10.000  10.000  1.00 90.00           N",
    "ATOM      2  CA  MET A   1      11.000  10.000  10.000  1.00 90.00           C",
    "ATOM      3  C   MET A   1      12.000  10.000  10.000  1.00 90.00           C",
    "ATOM      4  CA  GLY A   2      13.000  10.000  10.000  1.00 70.00           C",
    "HETATM    5  CA  CA  A 101      99.000  99.000  99.000  1.00 20.00          CA",
])


def extract_app_data(html: str) -> dict:
    match = APP_DATA_RE.search(html)
    assert match, "dashboard does not embed an appData payload"
    return json.loads(match.group(1))


class TestPdbParsing(unittest.TestCase):
    def test_only_protein_ca_atoms_are_kept_and_centered(self):
        residues = parse_pdb_ca_atoms(PDB_FRAGMENT)
        self.assertEqual(len(residues), 2, "expected exactly the two ATOM/CA records")
        self.assertEqual([r[4] for r in residues], ["MET", "GLY"])
        self.assertAlmostEqual(sum(r[0] for r in residues), 0.0, places=2, msg="not centered on origin")

    def test_empty_input_returns_no_residues(self):
        self.assertEqual(parse_pdb_ca_atoms(""), [])


class TestOfflineDashboard(unittest.TestCase):
    """Deterministic build (--no-fetch-structures) from files written by the CLI."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory(prefix="dash_offline_")
        self.addCleanup(self._tmp.cleanup)
        self.map_file = os.path.join(self._tmp.name, "map.tsv")
        self.net_file = os.path.join(self._tmp.name, "net.tsv")
        self.ppi_file = os.path.join(self._tmp.name, "ppi.tsv")
        with open(self.map_file, "w", encoding="utf-8") as handle:
            handle.write(
                "queryItem\tqueryIndex\tstringId\tncbiTaxonId\ttaxonName\tpreferredName\tannotation\n"
                "GENE_A\t0\t9606.ENSPTEST1\t9606\tHomo sapiens\tGENE_A\tdescription A\n"
                "GENE_B\t1\t9606.ENSPTEST2\t9606\tHomo sapiens\tGENE_B\tdescription B\n"
            )
        with open(self.net_file, "w", encoding="utf-8") as handle:
            handle.write(
                "stringId_A\tstringId_B\tpreferredName_A\tpreferredName_B\tscore\tescore\tdscore\ttscore\tascore\n"
                "9606.ENSPTEST1\t9606.ENSPTEST2\tGENE_A\tGENE_B\t0.912\t0.8\t0.7\t0.6\t0.5\n"
            )
        with open(self.ppi_file, "w", encoding="utf-8") as handle:
            handle.write(
                "number_of_nodes\tnumber_of_edges\taverage_node_degree\texpected_number_of_edges\tp_value\n"
                "2\t1\t1.0\t0.3\t1.5e-04\n"
            )

    def build(self, **kwargs) -> str:
        return build_dashboard_html(fetch_structures=False, **kwargs)

    def test_payload_matches_source_files_exactly(self):
        html = self.build(map_file=self.map_file, network_file=self.net_file, ppi_file=self.ppi_file)
        app = extract_app_data(html)

        _, net_rows = parse_tsv(self.net_file)
        self.assertEqual(len(app["edges"]), len(net_rows))
        self.assertEqual(app["edges"][0]["score"], 0.912)
        self.assertEqual(app["edges"][0]["source"], "GENE_A")

        ppi = parse_ppi_stats(self.ppi_file)
        self.assertEqual(str(app["ppi"]["pValue"]), str(ppi["p_value"]))
        self.assertEqual(str(app["ppi"]["edges"]), str(ppi["number_of_edges"]))
        self.assertEqual(str(app["ppi"]["expectedEdges"]), str(ppi["expected_number_of_edges"]))

        self.assertEqual([p["preferredName"] for p in app["proteins"]], ["GENE_A", "GENE_B"])
        self.assertEqual(app["proteins"][0]["stringId"], "9606.ENSPTEST1")

    def test_no_hardcoded_fallback_identifiers(self):
        """Regression: unresolved proteins must never be labelled with TP53's IDs."""
        html = self.build(map_file=self.map_file)
        self.assertNotIn("P04637", html)
        self.assertNotIn("1TUP", html)

    def test_no_procedural_structure_generator(self):
        """Regression: the viewer must never fabricate coordinates or pLDDT values."""
        html = self.build(map_file=self.map_file)
        self.assertNotIn("generateProceduralBackbone", html)
        self.assertNotIn("Guarantees every protein has a realistic 3D model", html)

    def test_unresolved_proteins_get_empty_annotation_not_placeholders(self):
        app = extract_app_data(self.build(map_file=self.map_file))
        for protein in app["proteins"]:
            self.assertEqual(protein["uniprotId"], "")
            self.assertEqual(protein["seqLength"], 0)
            self.assertEqual(protein["domainList"], [])
        self.assertEqual(app["structures"], {})

    def test_viewer_renders_empty_state_when_no_structure(self):
        html = self.build(map_file=self.map_file)
        self.assertIn("molEmptyState", html)
        self.assertIn("No structure available for", html)

    def test_nodes_are_derived_from_edges_when_no_map_file(self):
        app = extract_app_data(self.build(network_file=self.net_file))
        self.assertEqual({p["preferredName"] for p in app["proteins"]}, {"GENE_A", "GENE_B"})

    def test_title_is_escaped(self):
        html = self.build(map_file=self.map_file, title="<script>alert(1)</script>")
        self.assertNotIn("<title><script>", html)
        self.assertIn("&lt;script&gt;", html)


@live_uniprot
class TestLiveAnnotationResolution(unittest.TestCase):
    """Annotation must work for arbitrary proteins, not a curated shortlist."""

    def test_resolves_accession_for_a_protein_outside_any_demo_list(self):
        info = resolve_protein_annotation(preferred_name="SOCS3", string_id="", taxon_id="9606")
        self.assertTrue(info["uniprot"], "no UniProt accession resolved for SOCS3")
        self.assertGreater(info["length"], 0)
        self.assertTrue(info["domain_list"], "no domains resolved for SOCS3")

    def test_resolves_via_string_cross_reference(self):
        info = resolve_protein_annotation(
            preferred_name="TP53", string_id="9606.ENSP00000269305", taxon_id="9606"
        )
        self.assertEqual(info["uniprot"], "P04637")
        self.assertEqual(info["length"], 393)

    def test_unknown_protein_returns_empty_record(self):
        info = resolve_protein_annotation(preferred_name="ZZZ_NOT_A_GENE_XYZ", taxon_id="9606")
        self.assertEqual(info["uniprot"], "")
        self.assertEqual(info["domain_list"], [])


@live_string
@live_uniprot
class TestDashboardLive(unittest.TestCase):
    """Full pipeline: live STRING queries -> CLI files -> dashboard payload."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory(prefix="dash_live_")
        directory = cls._tmp.name
        cls.map_file = os.path.join(directory, "map.tsv")
        cls.net_file = os.path.join(directory, "net.tsv")
        cls.ppi_file = os.path.join(directory, "ppi.tsv")
        cls.enr_file = os.path.join(directory, "enrichment.tsv")
        run_cli("map", "-i", *SEED_GENES, "-s", "9606", "--limit_to_best", "-o", cls.map_file, check=True)
        run_cli("network", "-i", *SEED_GENES, "-s", "9606", "-o", cls.net_file, check=True)
        run_cli("ppi-enrichment", "-i", *SEED_GENES, "-s", "9606", "-o", cls.ppi_file, check=True)
        run_cli("enrichment", "-i", *SEED_GENES, "-s", "9606", "--fdr", "0.05", "-o", cls.enr_file, check=True)

        cls.output = os.path.join(directory, "dashboard.html")
        run_cli(
            "dashboard", "--title", "Live Integration Test",
            "--map_file", cls.map_file, "--network_file", cls.net_file,
            "--ppi_file", cls.ppi_file, "--enrichment_file", cls.enr_file,
            "-o", cls.output, check=True, timeout=600,
        )
        with open(cls.output, "r", encoding="utf-8") as handle:
            cls.html = handle.read()
        cls.app = extract_app_data(cls.html)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_embedded_payload_matches_live_source_files(self):
        _, net_rows = parse_tsv(self.net_file)
        self.assertEqual(len(self.app["edges"]), len(net_rows))

        _, map_rows = parse_tsv(self.map_file)
        self.assertEqual(len(self.app["proteins"]), len(map_rows))

        ppi = parse_ppi_stats(self.ppi_file)
        self.assertEqual(str(self.app["ppi"]["pValue"]), str(ppi["p_value"]))
        self.assertEqual(str(self.app["ppi"]["edges"]), str(ppi["number_of_edges"]))

        _, enrichment_rows = parse_tsv(self.enr_file)
        self.assertEqual(len(self.app["enrichment"]), min(150, len(enrichment_rows)))

    def test_enrichment_terms_are_real_and_sorted(self):
        fdr_values = [term["fdr"] for term in self.app["enrichment"]]
        self.assertTrue(all(value <= 0.05 for value in fdr_values))
        self.assertEqual(fdr_values, sorted(fdr_values))
        self.assertTrue(all(term["term"] for term in self.app["enrichment"]))

    def test_structures_are_real_and_attributed(self):
        self.assertTrue(self.app["structures"], "no live structures were embedded")
        for name, residues in self.app["structures"].items():
            source = self.app["structureSources"].get(name)
            self.assertIn(source, ("alphafold", "rcsb"), f"{name} has an unattributed structure")
            self.assertGreater(len(residues), 10)
            self.assertEqual(len(residues[0]), 6, "residue records must be [x,y,z,metric,name,num]")

    def test_live_build_still_contains_no_fabricated_identifiers(self):
        for protein in self.app["proteins"]:
            if protein["uniprotId"]:
                continue
            self.assertEqual(protein["domainList"], [], "domains present without an accession")
        self.assertNotIn("|| 'P04637'", self.html)
        self.assertNotIn("|| '1TUP'", self.html)


if __name__ == "__main__":
    unittest.main()
