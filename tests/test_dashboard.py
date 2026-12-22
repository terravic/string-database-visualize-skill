"""Dashboard tests: the HTML must be built purely from live data.

Covers the previously untested ``dashboard_builder`` module and locks in the
anti-fabrication guarantees: no hardcoded fallback identifiers, no procedurally
generated structures, and an embedded payload that matches its source files.
"""

from html.parser import HTMLParser
import gzip
import json
import os
import re
import tempfile
import unittest
import urllib.error
import urllib.request

from dashboard_builder import (
    _DashboardTemplateContext,
    _HTTPS_OPENER,
    _HttpsOnlyProxyHandler,
    _SafeRedirectHandler,
    _decompress_response_bytes,
    _http_get,
    _render_dashboard_template,
    _safe_finite_float,
    _safe_int,
    _validate_https_url,
    build_dashboard_html,
    parse_pdb_ca_atoms,
    parse_ppi_stats,
    parse_records,
    parse_tsv,
    resolve_protein_annotation,
)
from harness import REPO_ROOT, live_string, live_uniprot, run_cli

SEED_GENES = ["TP53", "MDM2", "CDKN1A", "RB1", "ATM"]
APP_DATA_RE = re.compile(
    r'<script id="appDataJson" type="application/json">(\{.*?\})</script>',
    re.S,
)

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


class _ThemeSelectorParser(HTMLParser):
    """Extract the #themeSelector container, its buttons, SVG counts, and text nodes."""

    def __init__(self) -> None:
        super().__init__()
        self.selector_depth = 0
        self.selector_attrs: dict[str, str] = {}
        self.current_btn: dict | None = None
        self.buttons: list[dict] = []
        self.selector_outer_text: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attr_map = {k: (v or "") for k, v in attrs}
        if self.selector_depth == 0:
            if attr_map.get("id") == "themeSelector":
                self.selector_depth = 1
                self.selector_attrs = attr_map
            return
        self.selector_depth += 1
        if tag == "button":
            self.current_btn = {"attrs": attr_map, "svg_count": 0, "text": []}
            self.buttons.append(self.current_btn)
        elif tag == "svg" and self.current_btn is not None:
            self.current_btn["svg_count"] += 1

    def handle_endtag(self, tag: str) -> None:
        if self.selector_depth == 0:
            return
        if tag == "button" and self.current_btn is not None:
            self.current_btn = None
        self.selector_depth -= 1

    def handle_data(self, data: str) -> None:
        if self.selector_depth == 0:
            return
        if self.current_btn is not None:
            self.current_btn["text"].append(data)
        else:
            self.selector_outer_text.append(data)


class TestPdbParsing(unittest.TestCase):
    def test_only_protein_ca_atoms_are_kept_and_centered(self):
        residues = parse_pdb_ca_atoms(PDB_FRAGMENT)
        self.assertEqual(len(residues), 2, "expected exactly the two ATOM/CA records")
        self.assertEqual([r[4] for r in residues], ["MET", "GLY"])
        self.assertAlmostEqual(sum(r[0] for r in residues), 0.0, places=2, msg="not centered on origin")

    def test_empty_input_returns_no_residues(self):
        self.assertEqual(parse_pdb_ca_atoms(""), [])

    def test_filters_multimodel_multichain_and_altloc(self):
        pdb = "\n".join([
            "MODEL        1",
            "ATOM      1  CA AMET A   1      10.000  10.000  10.000  0.60 90.00           C",
            "ATOM      2  CA BMET A   1      15.000  10.000  10.000  0.40 85.00           C",
            "ATOM      3  CA  GLY A   2      12.000  10.000  10.000  1.00 80.00           C",
            "ATOM      4  CA  ALA B   1      50.000  50.000  50.000  1.00 70.00           C",
            "ENDMDL",
            "MODEL        2",
            "ATOM      5  CA  LEU A   1      99.000  99.000  99.000  1.00 60.00           C",
            "ENDMDL",
        ])
        residues = parse_pdb_ca_atoms(pdb)
        self.assertEqual([(r[4], r[5]) for r in residues], [("MET", 1), ("GLY", 2)])

    def test_handles_blank_and_short_bfactor_columns(self):
        pdb = "\n".join([
            "ATOM      1  CA  MET A   1      10.000  10.000  10.000  1.00                  C",
            "ATOM      2  CA  GLY A   2      12.000  10.000  10.000  1.00 85.5",
        ])
        residues = parse_pdb_ca_atoms(pdb)
        self.assertEqual(len(residues), 2)
        self.assertEqual(residues[0][3], 0.0)
        self.assertEqual(residues[1][3], 85.5)


class TestOfflineDashboard(unittest.TestCase):
    """Deterministic build (--no-fetch-structures) from files written by the CLI."""

    def _write_text(self, name: str, content: str, *, encoding: str = "utf-8") -> str:
        path = os.path.join(self._tmp.name, name)
        with open(path, "w", encoding=encoding) as handle:
            handle.write(content)
        return path

    def _write_json(self, name: str, payload: object) -> str:
        path = os.path.join(self._tmp.name, name)
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
        return path

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory(prefix="dash_offline_")
        self.addCleanup(self._tmp.cleanup)
        self.map_file = self._write_text(
            "map.tsv",
            "queryItem\tqueryIndex\tstringId\tncbiTaxonId\ttaxonName\tpreferredName\tannotation\n"
            "GENE_A\t0\t9606.ENSPTEST1\t9606\tHomo sapiens\tGENE_A\tdescription A\n"
            "GENE_B\t1\t9606.ENSPTEST2\t9606\tHomo sapiens\tGENE_B\tdescription B\n",
        )
        self.net_file = self._write_text(
            "net.tsv",
            "stringId_A\tstringId_B\tpreferredName_A\tpreferredName_B\tscore\tescore\tdscore\ttscore\tascore\n"
            "9606.ENSPTEST1\t9606.ENSPTEST2\tGENE_A\tGENE_B\t0.912\t0.8\t0.7\t0.6\t0.5\n",
        )
        self.ppi_file = self._write_text(
            "ppi.tsv",
            "number_of_nodes\tnumber_of_edges\taverage_node_degree\texpected_number_of_edges\tp_value\n"
            "2\t1\t1.0\t0.3\t1.5e-04\n",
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

    def test_script_breakout_and_metric_xss_are_escaped(self):
        malicious_title = '</script><script>alert("xss")</script>\u2028\u2029'
        xss_ppi = self._write_text(
            "xss_ppi.tsv",
            "number_of_nodes\tnumber_of_edges\taverage_node_degree\texpected_number_of_edges\tp_value\n"
            "2\t<svg/onload=alert(1)>\t1.0\t<b>0.3</b>\t0.01\n",
        )
        html = self.build(map_file=self.map_file, ppi_file=xss_ppi, title=malicious_title)
        self.assertNotIn("</script><script>alert", html)
        self.assertNotIn("<svg/onload=alert(1)>", html)
        self.assertIn("&lt;svg/onload=alert(1)&gt;", html)
        script_payload = APP_DATA_RE.search(html).group(1)
        self.assertNotIn("\u2028", script_payload)
        self.assertNotIn("\u2029", script_payload)
        self.assertNotIn("<", script_payload)
        self.assertNotIn(">", script_payload)
        # Payload still decodes identically back to the original title
        app = extract_app_data(html)
        self.assertEqual(app["title"], malicious_title)
        # Safe-by-construction DOM updates: zero innerHTML sinks, Map lookups for structures,
        # safe link attributes, and spreadsheet formula neutralization on CSV export.
        self.assertNotIn(".innerHTML", html)
        self.assertIn("JSON.parse(document.getElementById('appDataJson').textContent)", html)
        self.assertIn("const structuresMap = new Map(Object.entries(appData.structures || {}));", html)
        self.assertIn("const structureSourcesMap = new Map(Object.entries(appData.structureSources || {}));", html)
        self.assertIn("`${protein.preferredName} Ego-Network`", html)
        self.assertIn("`${nearest[4]} ${nearest[5]}`", html)
        self.assertIn("rel: 'noopener noreferrer'", html)
        self.assertIn("functional_enrichment.csv", html)
        self.assertIn(r"/^[\t\r\n ]*[=+\-@]/.test(text)", html)
        self.assertIn('id="valPval" data-significance="significant"', html)
        self.assertNotIn('id="valPval" style=', html)

    def test_template_single_pass_rendering_and_no_unexpanded_tokens(self):
        tricky_title = "__APP_DATA_JSON__ __EDGES_COUNT__ \\1"
        tricky_ppi = self._write_text(
            "tricky_ppi.tsv",
            "number_of_nodes\tnumber_of_edges\taverage_node_degree\texpected_number_of_edges\tp_value\n"
            "2\t__DASHBOARD_TITLE__\t1.0\t0.3\t0.01\n",
        )
        html_doc = self.build(map_file=self.map_file, ppi_file=tricky_ppi, title=tricky_title)
        self.assertIn(f"<title>{tricky_title}</title>", html_doc)
        self.assertIn(f"<h1>{tricky_title}</h1>", html_doc)
        self.assertIn('<div class="metric-value" id="valEdges">__DASHBOARD_TITLE__</div>', html_doc)
        app = extract_app_data(html_doc)
        self.assertEqual(app["title"], tricky_title)
        self.assertEqual(app["ppi"]["edges"], "__DASHBOARD_TITLE__")

        # Standard render must leave zero unexpanded __TOKEN__ placeholders anywhere.
        clean_html = self.build(map_file=self.map_file, network_file=self.net_file, ppi_file=self.ppi_file)
        self.assertEqual(re.findall(r"__[A-Z][A-Z0-9_]*__", clean_html), [])

        # Invalid significance state is rejected fail-closed by the template renderer.
        with self.assertRaises(ValueError):
            _render_dashboard_template(_DashboardTemplateContext(
                title="Test",
                nodes_count=1,
                species_label="Homo sapiens",
                edges_count=0,
                expected_edges=0,
                avg_degree=0,
                ppi_significance="red; background:url(javascript:alert(1))",
                ppi_pval="0.01",
                ppi_subtext="sub",
                enrichment_count=0,
                enrichment_subtext="sub",
                app_data={},
            ))

    def test_overflow_integers_do_not_crash_numeric_parsers(self):
        huge = 10**400
        self.assertEqual(_safe_finite_float(huge, 0.5), 0.5)
        self.assertEqual(_safe_finite_float(-huge, 0.5), 0.5)
        self.assertEqual(_safe_int(float("inf"), 7), 7)
        huge_net = self._write_json("huge_net.json", [{
            "stringId_A": "A",
            "stringId_B": "B",
            "preferredName_A": "GENE_A",
            "preferredName_B": "GENE_B",
            "score": huge,
            "escore": 0.25,
            "dscore": 0.0,
            "tscore": 0.0,
            "ascore": 0.0,
        }])
        app = extract_app_data(self.build(map_file=self.map_file, network_file=huge_net))
        self.assertEqual(app["edges"][0]["score"], 0.0)
        self.assertEqual(app["edges"][0]["escore"], 0.25)

    def test_json_input_parity_with_tsv(self):
        map_json = self._write_json("map.json", [
            {
                "queryItem": "GENE_A",
                "queryIndex": 0,
                "stringId": "9606.ENSPTEST1",
                "ncbiTaxonId": 9606,
                "taxonName": "Homo sapiens",
                "preferredName": "GENE_A",
                "annotation": "description A",
            },
            {
                "queryItem": "GENE_B",
                "queryIndex": 1,
                "stringId": "9606.ENSPTEST2",
                "ncbiTaxonId": 9606,
                "taxonName": "Homo sapiens",
                "preferredName": "GENE_B",
                "annotation": "description B",
            },
        ])
        net_json = self._write_json("net.json", [
            {
                "stringId_A": "9606.ENSPTEST1",
                "stringId_B": "9606.ENSPTEST2",
                "preferredName_A": "GENE_A",
                "preferredName_B": "GENE_B",
                "score": 0.912,
                "escore": 0.8,
                "dscore": 0.7,
                "tscore": 0.6,
                "ascore": 0.5,
            },
        ])
        ppi_json = self._write_json("ppi.json", [{
            "number_of_nodes": 2,
            "number_of_edges": 1,
            "average_node_degree": 1.0,
            "expected_number_of_edges": 0.3,
            "p_value": 1.5e-4,
        }])
        enr_json = self._write_json("enrichment.json", [{
            "category": "KEGG",
            "term": "hsa04115",
            "description": "p53 signaling pathway",
            "fdr": 0.001,
            "p_value": 0.0001,
            "number_of_genes": 2,
            "inputGenes": ["9606.ENSPTEST1", "9606.ENSPTEST2"],
            "preferredNames": ["GENE_A", "GENE_B"],
        }])

        html = self.build(
            map_file=map_json, network_file=net_json, ppi_file=ppi_json, enrichment_file=enr_json
        )
        app = extract_app_data(html)
        self.assertEqual([p["preferredName"] for p in app["proteins"]], ["GENE_A", "GENE_B"])
        self.assertEqual(app["proteins"][0]["ncbiTaxonId"], "9606")
        self.assertEqual(len(app["edges"]), 1)
        self.assertEqual(app["edges"][0]["score"], 0.912)
        self.assertEqual(app["ppi"]["edges"], 1)
        self.assertEqual(len(app["enrichment"]), 1)
        self.assertEqual(app["enrichment"][0]["inputGenes"], "GENE_A,GENE_B")

    def test_malformed_json_fails_loudly(self):
        bad_json = self._write_text("bad.json", "{not valid json")
        with self.assertRaises(json.JSONDecodeError):
            parse_ppi_stats(bad_json)
        with self.assertRaises(json.JSONDecodeError):
            parse_records(bad_json)
        out = os.path.join(self._tmp.name, "bad_dash.html")
        proc = run_cli("dashboard", "--ppi_file", bad_json, "--no-fetch-structures", "-o", out)
        self.assertEqual(proc.returncode, 1)
        self.assertFalse(os.path.exists(out))

    def test_parse_tsv_handles_bom_and_unmatched_quotes(self):
        path = self._write_text(
            "quoted_bom.tsv",
            'preferredName\tannotation\n'
            'GENE_A\t"unmatched quote in description\n'
            'GENE_B\tnormal description\n'
            'GENE_C\tanother row\n',
            encoding="utf-8-sig",
        )
        header, rows = parse_tsv(path)
        self.assertEqual(header, ["preferredName", "annotation"])
        self.assertEqual([r["preferredName"] for r in rows], ["GENE_A", "GENE_B", "GENE_C"])

    def test_parse_tsv_skips_whitespace_lines_and_indented_comments(self):
        path = self._write_text(
            "noisy.tsv",
            "   \n"
            "\t\t\n"
            "  # leading indented comment\n"
            "preferredName\tstringId\n"
            "GENE_A\t9606.ENSPTEST1\n"
            "   \n"
            "\t\n"
            "GENE_B\t9606.ENSPTEST2\n",
        )
        header, rows = parse_tsv(path)
        self.assertEqual(header, ["preferredName", "stringId"])
        self.assertEqual([r["preferredName"] for r in rows], ["GENE_A", "GENE_B"])

    def test_map_file_with_only_string_id_uses_string_id_as_preferred_name(self):
        minimal_map = self._write_text(
            "minimal_map.tsv",
            "stringId\tannotation\n"
            "9606.ENSPTEST1\tminimal protein\n",
        )
        app = extract_app_data(self.build(map_file=minimal_map))
        self.assertEqual(app["proteins"][0]["preferredName"], "9606.ENSPTEST1")
        self.assertEqual(app["proteins"][0]["queryItem"], "9606.ENSPTEST1")

    def test_non_numeric_and_non_finite_edge_subscores_do_not_crash(self):
        bad_net = self._write_text(
            "bad_scores.tsv",
            "stringId_A\tstringId_B\tpreferredName_A\tpreferredName_B\tscore\tescore\tdscore\ttscore\tascore\n"
            "A\tB\tGENE_A\tGENE_B\tNaN\tNA\tinf\t-inf\t0.5\n",
        )
        html = self.build(map_file=self.map_file, network_file=bad_net)
        app = extract_app_data(html)
        edge = app["edges"][0]
        self.assertEqual((edge["score"], edge["escore"], edge["dscore"], edge["tscore"], edge["ascore"]), (0.0, 0.0, 0.0, 0.0, 0.5))

    def test_dynamic_species_ppi_and_enrichment_headers(self):
        mouse_map = self._write_text(
            "mouse_map.tsv",
            "queryItem\tqueryIndex\tstringId\tncbiTaxonId\ttaxonName\tpreferredName\tannotation\n"
            "Trp53\t0\t10090.ENSMUSP00000104298\t10090\tMus musculus\tTrp53\tCellular tumor antigen p53\n",
        )
        nonsig_ppi = self._write_text(
            "nonsig_ppi.tsv",
            "number_of_nodes\tnumber_of_edges\taverage_node_degree\texpected_number_of_edges\tp_value\n"
            "1\t0\t0.0\t0.0\t0.99\n",
        )
        enr_file = self._write_text(
            "enr.tsv",
            "category\tterm\tdescription\tfdr\tp_value\tnumber_of_genes\tpreferredNames\n"
            "Process\tGO:0001\ttest term\t0.42\t0.1\t1\tTrp53\n",
        )
        html = self.build(map_file=mouse_map, ppi_file=nonsig_ppi, enrichment_file=enr_file)
        self.assertIn("Mus musculus (NCBI: 10090)", html)
        self.assertNotIn("Homo sapiens (NCBI: 9606)", html)
        self.assertIn('data-significance="not-significant"', html)
        self.assertIn("Not statistically significant (p &gt; 0.05)", html)
        self.assertNotIn("Significant network connectivity", html)
        self.assertIn("Max FDR: 0.4200", html)
        self.assertNotIn("FDR &le; 0.05", html)

        sig_html = self.build(map_file=self.map_file, ppi_file=self.ppi_file)
        self.assertIn('data-significance="significant"', sig_html)

        # Unspecified species and missing PPI/enrichment
        minimal = self.build(network_file=self.net_file)
        self.assertIn("Species unspecified", minimal)
        self.assertIn('data-significance="unknown"', minimal)
        self.assertIn("PPI enrichment not provided", minimal)
        self.assertIn("No enrichment terms loaded", minimal)

    def test_http_get_blocks_file_ssrf_redirects_and_bad_timeouts(self):
        secret_file = self._write_text("secret.txt", "TOP_SECRET_LOCAL_DATA")
        # file://, plaintext http://, unapproved hosts, embedded credentials, malformed DNS hosts,
        # and non-443/bad ports must return None
        for url in (
            f"file://{secret_file}",
            "http://rest.uniprot.org/uniprotkb/P04637",
            "https://169.254.169.254/latest/meta-data/",
            "https://evil.example/model.pdb",
            "https://user:pass@rest.uniprot.org/uniprotkb/P04637",
            "https://@rest.uniprot.org/uniprotkb/P04637",
            "https://:@rest.uniprot.org/uniprotkb/P04637",
            "https://rest.uniprot.org:abc/uniprotkb/P04637",
            "https://rest.uniprot.org:99999/uniprotkb/P04637",
            "https://rest.uniprot.org:8443/uniprotkb/P04637",
            "https://rest.uniprot.org:0/uniprotkb/P04637",
            "https://169.254.169.254\\.uniprot.org/latest/meta-data/",
            "https://.uniprot.org/uniprotkb/P04637",
            "https://evil.com%2f.uniprot.org/uniprotkb/P04637",
            "https://rest.uniprot.org.../uniprotkb/P04637",
            "https://rest.uniprot.org./uniprotkb/P04637",
        ):
            with self.subTest(url=url):
                self.assertIsNone(_http_get(url, timeout=1.0))

        self.assertEqual(
            _validate_https_url("https://REST.UNIPROT.ORG:443/uniprotkb/P04637?format=json#frag"),
            "https://rest.uniprot.org:443/uniprotkb/P04637?format=json",
        )

        # Redirect handler must refuse redirects to file://, http://, unapproved/malformed hosts, or non-443 ports
        handler = _SafeRedirectHandler()
        orig_req = urllib.request.Request("https://alphafold.ebi.ac.uk/api/prediction/P04637")
        for target in (
            f"file://{secret_file}",
            "http://alphafold.ebi.ac.uk/files/test.pdb",
            "https://127.0.0.1/admin",
            "https://evil.example/pwn.pdb",
            "https://169.254.169.254\\.ebi.ac.uk/latest/meta-data/",
            "https://alphafold.ebi.ac.uk:8443/files/test.pdb",
        ):
            with self.subTest(redirect=target), self.assertRaises(urllib.error.URLError):
                handler.redirect_request(orig_req, None, 302, "Found", {}, target)

        # Allowed redirect must strip Proxy-Authorization, Authorization, and Cookie headers.
        authed_req = urllib.request.Request(
            "https://alphafold.ebi.ac.uk/api/prediction/P04637",
            headers={
                "Proxy-authorization": "Basic cHJveHk6c2VjcmV0",
                "Authorization": "Bearer secret-token",
                "Cookie": "sid=secret-cookie",
                "User-Agent": "test-agent",
            },
        )
        authed_req.add_unredirected_header("Proxy-Authorization", "Basic dW5yZWRpcmVjdGVk")
        redirected = handler.redirect_request(
            authed_req, None, 302, "Found", {}, "https://files.rcsb.org/download/1TUP.pdb"
        )
        self.assertIsNotNone(redirected)
        for hdr_dict in (redirected.headers, redirected.unredirected_hdrs):
            lowered = {k.lower() for k in hdr_dict}
            self.assertNotIn("proxy-authorization", lowered)
            self.assertNotIn("authorization", lowered)
            self.assertNotIn("cookie", lowered)
        self.assertEqual(redirected.headers.get("User-agent"), "test-agent")

        # Warning logs for rejected URLs must omit userinfo credentials and query parameters.
        with self.assertLogs("dashboard_builder", level="WARNING") as captured:
            self.assertIsNone(
                _http_get("https://alice:topsecret@rest.uniprot.org/uniprotkb/P04637?api_key=SECRET123", timeout=1.0)
            )
        joined_warnings = "\n".join(captured.output)
        self.assertNotIn("topsecret", joined_warnings)
        self.assertNotIn("SECRET123", joined_warnings)
        self.assertIn("<REDACTED>@rest.uniprot.org/uniprotkb/P04637", joined_warnings)

        # Bounded decompression supports double-gzipped responses and rejects decompression bombs.
        payload_bytes = b"ATOM      1  CA  MET A   1\n"
        self.assertEqual(
            _decompress_response_bytes(gzip.compress(gzip.compress(payload_bytes)), "gzip", max_bytes=1024),
            payload_bytes,
        )
        with self.assertRaises(ValueError):
            _decompress_response_bytes(gzip.compress(b"A" * 2048), "gzip", max_bytes=128)

        # Non-positive or non-finite timeouts fail closed
        for bad_timeout in (0, -5.0, float("nan"), float("inf")):
            with self.subTest(timeout=bad_timeout):
                with self.assertRaises(ValueError):
                    _http_get("https://rest.uniprot.org/uniprotkb/P04637", timeout=bad_timeout)
                with self.assertRaises(ValueError):
                    build_dashboard_html(map_file=self.map_file, fetch_structures=False, structure_timeout=bad_timeout)

    def test_https_opener_supports_https_proxy_without_registering_other_schemes(self):
        # Strictly HTTPS-only opener (no http/file/ftp handlers).
        self.assertEqual(sorted(_HTTPS_OPENER.handle_open.keys()), ["https"])

        proxy_vars = (
            "HTTP_PROXY", "http_proxy",
            "HTTPS_PROXY", "https_proxy",
            "ALL_PROXY", "all_proxy",
            "NO_PROXY", "no_proxy",
        )
        saved = {var: os.environ.pop(var, None) for var in proxy_vars}
        for var, prev in saved.items():
            if prev is not None:
                self.addCleanup(os.environ.__setitem__, var, prev)
            else:
                self.addCleanup(os.environ.pop, var, None)

        handler = _HttpsOnlyProxyHandler()
        os.environ["HTTPS_PROXY"] = "http://proxy.example:8080"
        req = urllib.request.Request("https://rest.uniprot.org/uniprotkb/P04637")
        self.assertIsNone(handler.https_open(req))
        self.assertEqual(req.host, "proxy.example:8080")
        self.assertEqual(req._tunnel_host, "rest.uniprot.org")

        os.environ["NO_PROXY"] = "rest.uniprot.org"
        req_bypass = urllib.request.Request("https://rest.uniprot.org/uniprotkb/P04637")
        self.assertIsNone(handler.https_open(req_bypass))
        self.assertEqual(req_bypass.host, "rest.uniprot.org")
        self.assertIsNone(req_bypass._tunnel_host)

    def _assert_icon_only_theme_selector(self, html_doc: str) -> None:
        parser = _ThemeSelectorParser()
        parser.feed(html_doc)

        self.assertEqual(parser.selector_attrs.get("role"), "group")
        self.assertEqual(parser.selector_attrs.get("aria-label"), "Color theme")
        self.assertEqual("".join(parser.selector_outer_text).strip(), "")
        self.assertEqual(
            [btn["attrs"].get("id") for btn in parser.buttons],
            ["themeBtnLight", "themeBtnDark", "themeBtnSystem"],
        )
        self.assertEqual(
            [btn["attrs"].get("data-theme") for btn in parser.buttons],
            ["light", "dark", "system"],
        )
        for btn in parser.buttons:
            self.assertEqual(btn["attrs"].get("type"), "button")
            self.assertIn("theme-selector-btn", btn["attrs"].get("class", "").split())
            self.assertEqual(btn["attrs"].get("aria-pressed"), "false")
            self.assertTrue(btn["attrs"].get("aria-label"))
            self.assertTrue(btn["attrs"].get("title"))
            self.assertEqual(btn["svg_count"], 1)
            self.assertEqual("".join(btn["text"]).strip(), "", "theme buttons must be icon-only with zero visible text")

        # Legacy 1-button toggle removed and no inline onclick handlers
        self.assertNotIn("themeToggle", html_doc)
        self.assertNotIn("theme-toggle-btn", html_doc)
        self.assertNotIn("onclick=", html_doc)

        # CSS selectors for data-theme must be scoped to :root so buttons do not match
        style_match = re.search(r"<style>(.*?)</style>", html_doc, re.S)
        self.assertIsNotNone(style_match)
        style_css = style_match.group(1)
        self.assertIn(':root[data-theme="dark"]', style_css)
        self.assertIsNone(re.search(r'(?<!:root)(?<!html)\[data-theme="', style_css))

        # Anti-FOUC head init, localStorage persistence, and live system preference listener
        head_match = re.search(r"<head>(.*?)</head>", html_doc, re.S)
        self.assertIsNotNone(head_match)
        self.assertIn("prefers-color-scheme: dark", head_match.group(1))
        self.assertIn("localStorage.getItem('string-dashboard-theme')", head_match.group(1))
        self.assertIn("addEventListener('change'", html_doc)
        apply_match = re.search(r"function applyTheme\b.*?\n  \}", html_doc, re.S)
        self.assertIsNotNone(apply_match)
        self.assertIn("renderBubblePlot()", apply_match.group(0))

    def test_icon_only_three_way_theme_selector_generated_and_committed(self):
        generated_html = self.build(map_file=self.map_file, network_file=self.net_file, ppi_file=self.ppi_file)
        with self.subTest(source="generated"):
            self._assert_icon_only_theme_selector(generated_html)

        committed_path = os.path.join(REPO_ROOT, "results", "dashboard.html")
        with open(committed_path, "r", encoding="utf-8") as handle:
            committed_html = handle.read()
        with self.subTest(source="committed"):
            self._assert_icon_only_theme_selector(committed_html)

    def test_dashboard_html_contains_no_raw_nul_bytes(self):
        generated_html = self.build(map_file=self.map_file, network_file=self.net_file, ppi_file=self.ppi_file)
        self.assertNotIn("\x00", generated_html)
        self.assertIn(r"${row.description}\0${row.term}\0${row.inputGenes || ''}", generated_html)

        committed_path = os.path.join(REPO_ROOT, "results", "dashboard.html")
        with open(committed_path, "r", encoding="utf-8") as handle:
            committed_html = handle.read()
        self.assertNotIn("\x00", committed_html)
        self.assertIn(r"${row.description}\0${row.term}\0${row.inputGenes || ''}", committed_html)

    def test_modal_accessibility_drag_guard_domain_pinning_and_committed_structures(self):
        generated_html = self.build(map_file=self.map_file, network_file=self.net_file, ppi_file=self.ppi_file)
        committed_path = os.path.join(REPO_ROOT, "results", "dashboard.html")
        with open(committed_path, "r", encoding="utf-8") as handle:
            committed_html = handle.read()

        for label, doc in (("generated", generated_html), ("committed", committed_html)):
            with self.subTest(source=label):
                self.assertIn('role="dialog" aria-modal="true" aria-labelledby="modalTitle"', doc)
                self.assertIn('aria-label="Close modal"', doc)
                self.assertIn("e.key === 'Escape'", doc)
                self.assertIn("didDragGraph", doc)
                self.assertIn("pinnedDomainRange", doc)

        committed_app = extract_app_data(committed_html)
        self.assertEqual(len(committed_app["structures"]), 15)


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
