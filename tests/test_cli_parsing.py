"""Unit tests for string_cli.py CLI argument parsing and identifier resolution.

These tests exercise the real parser and resolver imported from the skill; no
network access and no fixtures on disk are required.
"""

import email.utils
import gzip
import http.client
import io
import logging
import os
import sys
import tempfile
import tomllib
import unittest
import urllib.error
import urllib.request
import zlib
from datetime import datetime, timedelta, timezone

from polite_http.http_client import HttpError

from harness import REPO_ROOT, run_cli
from string_cli import (
    _RedactingFormatter,
    _STRING_HTTPS_OPENER,
    _SafeStringRedirectHandler,
    _decode_http_text,
    _handle_valuesranks_success,
    _parse_finite_float,
    _parse_retry_after,
    _read_bounded,
    _read_error_summary_body,
    _redact_secrets,
    _require_json_record_list,
    _sanitize_url_for_log,
    _validate_string_https_url,
    _wait_poll_backoff,
    api_guard,
    build_parser,
    emit,
    fetch_absolute_text,
    handle_api_error,
    require_api_key,
    resolve_identifiers,
    summarize_network_records,
    summarize_network_rows,
)


class TestCLIParsing(unittest.TestCase):
    def setUp(self):
        for var in ("STRING_API_KEY", "STRING_CLI_LOG_LEVEL"):
            prev = os.environ.pop(var, None)
            if prev is not None:
                self.addCleanup(os.environ.__setitem__, var, prev)
            else:
                self.addCleanup(os.environ.pop, var, None)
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
        parser = build_parser()  # defaults are read when the parser is built
        args = parser.parse_args([
            "valuesranks-submit", "--input_file", "ranked.tsv", "-s", "9606", "-o", "job.json"
        ])
        self.assertEqual(args.api_key, "env-provided-key")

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
        lower_args = self.parser.parse_args(["--log-level", "debug", "species"])
        self.assertEqual(lower_args.log_level, "DEBUG")

    def test_parser_rejects_out_of_bounds_numeric_flags(self):
        bad_invocations = [
            ["network", "-i", "TP53", "-s", "9606", "--required_score", "-1", "-o", "out.tsv"],
            ["network", "-i", "TP53", "-s", "9606", "--required_score", "1001", "-o", "out.tsv"],
            ["network", "-i", "TP53", "-s", "9606", "--add_nodes", "-2", "-o", "out.tsv"],
            ["enrichment", "-i", "TP53", "-s", "9606", "--limit", "0", "-o", "out.tsv"],
            ["enrichment", "-i", "TP53", "-s", "9606", "--limit", "-5", "-o", "out.tsv"],
            ["enrichment", "-i", "TP53", "-s", "9606", "--fdr", "nan", "-o", "out.tsv"],
            ["enrichment", "-i", "TP53", "-s", "9606", "--fdr", "1.5", "-o", "out.tsv"],
            ["enrichment", "-i", "TP53", "-s", "9606", "--fdr", "-0.1", "-o", "out.tsv"],
            ["valuesranks-status", "--job_id", "j1", "--timeout", "0", "-o", "out.tsv"],
            ["dashboard", "--map_file", "m.tsv", "--structure-timeout", "-5", "-o", "d.html"],
            ["dashboard", "--map_file", "m.tsv", "--structure-timeout", "nan", "-o", "d.html"],
            ["dashboard", "--svg_file", "net.svg", "-o", "d.html"],
            ["dashboard", "--ranked_file", "r.tsv", "-o", "d.html"],
            ["valuesranks-key", "--output", ""],
            ["map", "-i", "TP53", "-s", "9606", "-o", "   "],
            ["map", "-i", "TP53", "-s", "0", "-o", "out.tsv"],
            ["dashboard", "--map_file", "", "--network_file", "net.tsv", "-o", "d.html"],
            ["dashboard", "--network_file", "   ", "-o", "d.html"],
            ["valuesranks-submit", "--input_file", "", "-s", "9606", "-o", "job.json"],
            ["valuesranks-status", "--job_id", "   ", "-o", "out.tsv"],
            ["functional-terms", "--term_text", "  ", "-o", "terms.tsv"],
            ["homology", "-i", "TP53", "-s", "9606", "--species_b", "not_a_taxon", "-o", "h.tsv"],
            ["homology-best", "-i", "TP53", "-s", "9606", "--species_b", "10090,0", "-o", "h.tsv"],
            ["homology-best", "-i", "TP53", "-s", "9606", "--species_b", "10090,", "-o", "h.tsv"],
        ]
        for argv in bad_invocations:
            with self.subTest(argv=argv), self.assertRaises(SystemExit) as ctx:
                self.parser.parse_args(argv)
            self.assertEqual(ctx.exception.code, 2)

    def test_homology_species_b_accepts_single_and_comma_separated_taxon_ids(self):
        single = self.parser.parse_args(["homology-best", "-i", "TP53", "-s", "9606", "--species_b", "10090", "-o", "h.tsv"])
        self.assertEqual(single.species_b, "10090")
        multi = self.parser.parse_args(["homology", "-i", "TP53", "-s", "9606", "--species_b", "10090, 10116", "-o", "h.tsv"])
        self.assertEqual(multi.species_b, "10090,10116")

    def test_require_api_key_rejects_whitespace(self):
        for bad in (None, "", "   ", "\t\n"):
            with self.subTest(api_key=bad), self.assertRaises(SystemExit) as ctx:
                require_api_key(bad)
            self.assertEqual(ctx.exception.code, 2)
        self.assertEqual(require_api_key("  valid-key  "), "valid-key")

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

    def test_resolve_identifiers_from_echo_query_zero_tsv(self):
        """Chaining `map --echo_query 0` extracts stringId instead of queryIndex integers."""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "mapped_no_echo.tsv")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("queryIndex\tstringId\tncbiTaxonId\ttaxonName\tpreferredName\n")
                handle.write("0\t9606.ENSP00000269305\t9606\tHomo sapiens\tTP53\n")
                handle.write("1\t9606.ENSP00000258149\t9606\tHomo sapiens\tMDM2\n")
            self.assertEqual(
                resolve_identifiers([f"@{path}"]),
                ["9606.ENSP00000269305", "9606.ENSP00000258149"],
            )

    def test_resolve_identifiers_handles_utf8_bom(self):
        """UTF-8 BOM before a STRING header must not corrupt header detection."""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "bom_mapped.tsv")
            with open(path, "w", encoding="utf-8-sig") as handle:
                handle.write("queryItem\tqueryIndex\tstringId\n")
                handle.write("TP53\t0\t9606.ENSP00000269305\n")
            self.assertEqual(resolve_identifiers([f"@{path}"]), ["TP53"])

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
        with tempfile.TemporaryDirectory() as tmp:
            proc = run_cli(
                "map", "-i", "@sample_data/nonexistent_genes.txt", "-s", "9606",
                "-o", os.path.join(tmp, "should_not_exist.tsv"),
            )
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
            env = {k: v for k, v in os.environ.items() if k != "STRING_API_KEY"}
            proc = run_cli(
                "valuesranks-submit", "--input_file", ranked, "-s", "9606",
                "-o", os.path.join(tmp, "job.json"),
                env=env,
            )
            self.assertEqual(proc.returncode, 2)
            self.assertIn("No API key supplied", proc.stderr)

    def test_valuesranks_submit_rejects_whitespace_api_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            ranked = os.path.join(tmp, "ranked.tsv")
            with open(ranked, "w", encoding="utf-8") as handle:
                handle.write("TP53\t1.0\n")
            proc = run_cli(
                "valuesranks-submit", "--input_file", ranked, "-s", "9606",
                "--api_key", "   ", "-o", os.path.join(tmp, "job.json"),
            )
            self.assertEqual(proc.returncode, 2)
            self.assertIn("No API key supplied", proc.stderr)

    def test_diagnostics_go_to_stderr_not_stdout(self):
        """stdout stays machine-consumable; diagnostics are logged to stderr."""
        with tempfile.TemporaryDirectory() as tmp:
            proc = run_cli(
                "map", "-i", "@sample_data/nonexistent_genes.txt", "-s", "9606",
                "-o", os.path.join(tmp, "test_diagnostic.tsv"),
            )
        self.assertEqual(proc.stdout.strip(), "")
        self.assertIn("ERROR", proc.stderr)

    def test_invalid_env_log_level_fails_closed(self):
        for bad_level in ("INVALID", "BASIC_FORMAT", ""):
            with self.subTest(level=bad_level):
                env = dict(os.environ, STRING_CLI_LOG_LEVEL=bad_level)
                proc = run_cli("species", "--query", "human", env=env)
                self.assertEqual(proc.returncode, 2)
                self.assertIn("Invalid log level", proc.stderr)

    def test_lowercase_env_log_level_is_accepted(self):
        env = dict(os.environ, STRING_CLI_LOG_LEVEL="debug")
        proc = run_cli("species", "--query", "human", env=env)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("9606", proc.stdout)

    def test_cp1252_console_encoding_does_not_crash(self):
        env = dict(os.environ, PYTHONIOENCODING="cp1252")
        proc = run_cli("species", "--query", "\u03b1-tubulin", env=env)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("No built-in match", proc.stdout)

    def test_emit_handles_strict_cp1252_stream(self):
        buf = io.BytesIO()
        wrapper = io.TextIOWrapper(buf, encoding="cp1252", errors="strict")
        orig_stdout = sys.stdout
        sys.stdout = wrapper
        try:
            emit("Protein \u03b1-tubulin \u2192 ok")
            wrapper.flush()
        finally:
            sys.stdout = orig_stdout
        decoded = buf.getvalue().decode("cp1252")
        self.assertIn("tubulin", decoded)
        self.assertIn("ok", decoded)

    def test_valuesranks_success_fails_closed_without_corrupting_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "results.tsv")
            # Missing download_url must exit 1 and NOT write JSON to out.
            with self.assertRaises(SystemExit) as ctx:
                _handle_valuesranks_success({"status": "success"}, out, timeout=30.0)
            self.assertEqual(ctx.exception.code, 1)
            self.assertFalse(os.path.exists(out))

            # Rejected/unreachable download_url must exit 1 and NOT write JSON to out.
            with self.assertRaises(SystemExit) as ctx:
                _handle_valuesranks_success(
                    {"status": "success", "download_url": "http://evil.example/payload.tsv"},
                    out,
                    timeout=30.0,
                )
            self.assertEqual(ctx.exception.code, 1)
            self.assertFalse(os.path.exists(out))

            # Exhausted timeout budget must exit 1 without touching out.
            with self.assertRaises(SystemExit) as ctx:
                _handle_valuesranks_success(
                    {"status": "success", "download_url": "https://version-12-0.string-db.org/api/tsv/test"},
                    out,
                    timeout=0.0,
                )
            self.assertEqual(ctx.exception.code, 1)
            self.assertFalse(os.path.exists(out))

    def test_fetch_absolute_text_rejects_disallowed_urls_and_timeouts(self):
        bad_urls = [
            "file:///etc/passwd",
            "http://string-db.org/api/tsv/version",
            "https://evil.example/api/tsv/version",
            "https://string-db.org.evil.example/api/tsv/version",
            "https://user:pass@string-db.org/api/tsv/version",
            "https://@string-db.org/api/tsv/version",
            "https://:@string-db.org/api/tsv/version",
            "https://string-db.org:abc/api/tsv/version",
            "https://string-db.org:99999/api/tsv/version",
            "https://string-db.org:0/api/tsv/version",
            "https://string-db.org:8443/api/tsv/version",
            "https://169.254.169.254\\.string-db.org/latest/meta-data/",
            "https://evil.example\\.string-db.org/payload",
            "https://.string-db.org/api/tsv/version",
            "https://evil.com%2f.string-db.org/api/tsv/version",
            "https://string-db.org.../api/tsv/version",
            "https://string-db.org./api/tsv/version",
        ]
        for url in bad_urls:
            with self.subTest(url=url), self.assertRaises(ValueError):
                fetch_absolute_text(url, timeout=5.0)
        for bad_timeout in (0, -1.0, float("nan"), float("inf")):
            with self.subTest(timeout=bad_timeout), self.assertRaises(ValueError):
                fetch_absolute_text("https://string-db.org/api/tsv/version", timeout=bad_timeout)

        # Normalized URL reconstruction preserves valid host/port and strips fragments.
        self.assertEqual(
            _validate_string_https_url("https://VERSION-12-0.STRING-DB.ORG:443/api/tsv/dl?id=1#frag"),
            (
                "https://version-12-0.string-db.org:443/",
                "https://version-12-0.string-db.org:443/api/tsv/dl?id=1",
            ),
        )
        # Strictly HTTPS-only opener with redirect re-validation against string-db.org.
        self.assertEqual(sorted(_STRING_HTTPS_OPENER.handle_open.keys()), ["https"])
        handler = _SafeStringRedirectHandler()
        orig_req = urllib.request.Request("https://version-12-0.string-db.org/api/tsv/download")
        for target in (
            "file:///etc/passwd",
            "http://version-12-0.string-db.org/api/tsv/download",
            "https://169.254.169.254/latest/meta-data/",
            "https://169.254.169.254\\.string-db.org/latest/meta-data/",
            "https://version-12-0.string-db.org:8443/api/tsv/download",
            "https://evil.example/payload",
        ):
            with self.subTest(redirect=target), self.assertRaises(urllib.error.URLError):
                handler.redirect_request(orig_req, None, 302, "Found", {}, target)

        # Allowed redirect must strip Proxy-Authorization, Authorization, and Cookie headers.
        authed_req = urllib.request.Request(
            "https://string-db.org/api/tsv/download",
            headers={
                "Proxy-authorization": "Basic cHJveHk6c2VjcmV0",
                "Authorization": "Bearer secret-token",
                "Cookie": "session=secret-cookie",
                "User-Agent": "science-skills",
            },
        )
        authed_req.add_unredirected_header("Authorization", "Bearer unredirected-secret")
        redirected = handler.redirect_request(
            authed_req, None, 302, "Found", {}, "https://version-12-0.string-db.org/api/tsv/download"
        )
        self.assertIsNotNone(redirected)
        for hdr_dict in (redirected.headers, redirected.unredirected_hdrs):
            lowered = {k.lower() for k in hdr_dict}
            self.assertNotIn("proxy-authorization", lowered)
            self.assertNotIn("authorization", lowered)
            self.assertNotIn("cookie", lowered)
        self.assertEqual(redirected.headers.get("User-agent"), "science-skills")

    def test_api_key_and_userinfo_are_redacted_in_error_logs_and_formatter(self):
        secret = "SUPER_SECRET_KEY_98765"
        leaky_url = (
            f"https://string-db.org/api/json/valuesranks_enrichment_status"
            f"?job_id=job42&api_key={secret}&caller_identity=science-skills"
        )
        self.assertNotIn(secret, _redact_secrets(leaky_url))
        self.assertIn("api_key=<REDACTED>", _redact_secrets(leaky_url))

        # Cover userinfo, semicolon, bare form, percent-encoded, JSON, and delimiter-bearing secrets.
        samples = [
            f"https://alice:{secret}@string-db.org/api/tsv/version",
            f"https://string-db.org/api;api_key={secret};x=1",
            f"api_key={secret}&job_id=1",
            f"https://string-db.org/api?next=x%3Fapi_key%3D{secret}%26y=1",
            f'{{"api_key": "{secret}", "status": "error"}}',
            f"https://string-db.org/api?api_key=part'quote{secret}&job_id=1",
        ]
        for sample in samples:
            with self.subTest(sample=sample):
                self.assertNotIn(secret, _redact_secrets(sample))

        # Rejected URL with userinfo + query string never echoes raw credentials in ValueError.
        with self.assertRaises(ValueError) as val_ctx:
            _validate_string_https_url(f"https://alice:{secret}@string-db.org/api/dl?api_key={secret}#frag")
        self.assertNotIn(secret, str(val_ctx.exception))
        self.assertEqual(
            _sanitize_url_for_log(f"https://alice:{secret}@string-db.org/api/dl?api_key={secret}#frag"),
            "https://<REDACTED>@string-db.org/api/dl",
        )

        # Central _RedactingFormatter redacts third-party root logger records (e.g. polite_http).
        formatter = _RedactingFormatter("%(levelname)s:%(message)s")
        record = logging.LogRecord(
            "root", logging.INFO, __file__, 1, "HttpClient: backpressure from %s", (leaky_url,), None
        )
        formatted = formatter.format(record)
        self.assertNotIn(secret, formatted)
        self.assertIn("api_key=<REDACTED>", formatted)

        exc = HttpError(f"HTTP Error 503 while fetching {leaky_url}", status_code=503, url=leaky_url)
        with self.assertLogs("string_cli", level="ERROR") as captured:
            with self.assertRaises(SystemExit) as ctx:
                handle_api_error(exc)
        self.assertEqual(ctx.exception.code, 1)
        joined_logs = "\n".join(captured.output)
        self.assertNotIn(secret, joined_logs)
        self.assertIn("api_key=<REDACTED>", joined_logs)

    def test_decode_http_text_double_gzip_unknown_charset_and_size_bounds(self):
        raw_text = "category\tterm\nKEGG\thsa04115\n"
        raw_bytes = raw_text.encode("utf-8")
        once_gz = gzip.compress(raw_bytes)
        twice_gz = gzip.compress(once_gz)

        self.assertEqual(_decode_http_text(raw_bytes, None, "utf-8"), raw_text)
        self.assertEqual(_decode_http_text(once_gz, "gzip", "utf-8"), raw_text)
        self.assertEqual(_decode_http_text(twice_gz, "gzip", "utf-8"), raw_text)
        self.assertEqual(_decode_http_text(b"", "gzip", "utf-8"), "")
        self.assertEqual(_decode_http_text(raw_bytes, None, "bogus-nonexistent-charset"), raw_text)

        # Bounded read and decompression reject oversized payloads fail-closed.
        with self.assertRaises(ValueError):
            _read_bounded(io.BytesIO(b"A" * 20), 10)
        bomb = gzip.compress(b"A" * 2048)
        with self.assertRaises(ValueError):
            _decode_http_text(bomb, "gzip", "utf-8", max_bytes=128)

        # Truncated gzip error body is safely decompressed without leaking raw gzip bytes to HttpError.
        trunc_gz = gzip.compress(b"Service temporarily unavailable: overloaded " * 20)[:48]
        err = urllib.error.HTTPError(
            "https://string-db.org/api/tsv/dl",
            503,
            "Service Unavailable",
            {"Content-Encoding": "gzip"},
            io.BytesIO(trunc_gz),
        )
        snippet = _read_error_summary_body(err)
        self.assertFalse(snippet.startswith(b"\x1f\x8b"))
        http_err = HttpError("HTTP Error 503", status_code=503, body=snippet, url="https://string-db.org/api/tsv/dl")
        self.assertIn("503", str(http_err))

    def test_parse_retry_after_delta_seconds_and_http_date(self):
        self.assertIsNone(_parse_retry_after(None))
        self.assertIsNone(_parse_retry_after("not-a-date-or-number"))
        self.assertIsNone(_parse_retry_after("NaN"))
        self.assertEqual(_parse_retry_after("12.5"), 12.5)
        self.assertEqual(_parse_retry_after("-5"), 0.0)

        future = datetime.now(timezone.utc) + timedelta(seconds=30)
        future_delay = _parse_retry_after(email.utils.format_datetime(future, usegmt=True))
        self.assertIsNotNone(future_delay)
        self.assertGreater(future_delay, 20.0)
        self.assertLessEqual(future_delay, 35.0)

        past = datetime.now(timezone.utc) - timedelta(seconds=60)
        self.assertEqual(_parse_retry_after(email.utils.format_datetime(past, usegmt=True)), 0.0)

    def test_wait_poll_backoff_formats_self_contained_messages(self):
        with self.assertLogs("string_cli", level="WARNING") as captured:
            next_interval = _wait_poll_backoff(
                3.0, 0.0, logging.WARNING, "Transient failure %d/%d (%s); retrying", 1, 5, "boom"
            )
        self.assertAlmostEqual(next_interval, 4.5)
        self.assertIn("Transient failure 1/5 (boom); retrying in 0.0s", "\n".join(captured.output))

    def test_invalid_utf8_and_oversized_csv_field_input_files_exit_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad_utf8 = os.path.join(tmp, "latin1.txt")
            with open(bad_utf8, "wb") as handle:
                handle.write(b"\xff\xfeTP53\n")
            oversized_tsv = os.path.join(tmp, "oversized.tsv")
            with open(oversized_tsv, "w", encoding="utf-8") as handle:
                handle.write("preferredName\tannotation\nTP53\t" + ("A" * 140_000) + "\n")

            for bad_path in (bad_utf8, oversized_tsv):
                with self.subTest(cmd="map", path=bad_path):
                    proc = run_cli("map", "-i", f"@{bad_path}", "-s", "9606", "-o", os.path.join(tmp, "m.tsv"))
                    self.assertEqual(proc.returncode, 1)
                    self.assertNotIn("Traceback", proc.stderr)
                with self.subTest(cmd="valuesranks-submit", path=bad_path):
                    proc = run_cli(
                        "valuesranks-submit", "--input_file", bad_path, "-s", "9606",
                        "--api_key", "validation-only", "-o", os.path.join(tmp, "vr.json"),
                    )
                    self.assertEqual(proc.returncode, 1)
                    self.assertNotIn("Traceback", proc.stderr)
                with self.subTest(cmd="dashboard", path=bad_path):
                    out = os.path.join(tmp, "dash.html")
                    proc = run_cli("dashboard", "--map_file", bad_path, "--no-fetch-structures", "-o", out)
                    self.assertEqual(proc.returncode, 1)
                    self.assertNotIn("Traceback", proc.stderr)
                    self.assertFalse(os.path.exists(out))

    def test_json_record_list_and_network_summary_validation(self):
        for bad_payload in (None, 123, {"error": "bad"}, ["not-a-dict"]):
            with self.subTest(payload=bad_payload), self.assertRaises(ValueError):
                _require_json_record_list(bad_payload, "json/test")
        with self.assertRaises(ValueError):
            summarize_network_records(["not-a-dict"])

        stats_json = summarize_network_records([
            {"stringId_A": "A", "stringId_B": "B", "score": 0.8},
            {"stringId_A": "B", "stringId_B": "C", "score": float("nan")},
            {"stringId_A": "C", "stringId_B": "D", "score": float("inf")},
            {"stringId_A": "D", "stringId_B": "E", "score": True},
            {"stringId_A": "E", "stringId_B": "F", "score": 10**400},
        ])
        self.assertEqual(stats_json["nodes"], 6)
        self.assertEqual(stats_json["edges"], 5)
        self.assertAlmostEqual(stats_json["average_score"], 0.8)
        self.assertIsNone(_parse_finite_float(10**400))
        self.assertIsNone(_parse_finite_float(-(10**400)))

        stats_tsv = summarize_network_rows(
            ["stringId_A", "stringId_B", "score"],
            ["A\tB\t0.6", "B\tC\tNaN", "C\tD\tinf"],
        )
        self.assertAlmostEqual(stats_tsv["average_score"], 0.6)

    def test_api_guard_handles_stream_truncation_and_corrupt_gzip(self):
        for exc in (
            http.client.IncompleteRead(b"partial"),
            EOFError("truncated gzip"),
            zlib.error("corrupt stream"),
        ):
            with self.subTest(exc=type(exc).__name__), self.assertRaises(SystemExit) as ctx:
                with api_guard():
                    raise exc
            self.assertEqual(ctx.exception.code, 1)

    def test_pyproject_setuptools_packaging_config(self):
        pyproject_path = os.path.join(REPO_ROOT, "pyproject.toml")
        with open(pyproject_path, "rb") as handle:
            data = tomllib.load(handle)
        self.assertEqual(data["build-system"]["build-backend"], "setuptools.build_meta")
        setuptools_cfg = data["tool"]["setuptools"]
        pkg_dir = setuptools_cfg["package-dir"][""]
        modules = setuptools_cfg["py-modules"]
        self.assertIn("string_cli", modules)
        self.assertIn("dashboard_builder", modules)
        for mod in modules:
            self.assertTrue(
                os.path.isfile(os.path.join(REPO_ROOT, pkg_dir, f"{mod}.py")),
                f"Configured module {mod}.py missing under {pkg_dir}",
            )
        self.assertEqual(data["project"]["scripts"]["string-cli"], "string_cli:main")


if __name__ == "__main__":
    unittest.main()
