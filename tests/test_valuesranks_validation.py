"""Validation tests for the ranked-dataset (Values/Ranks) input parser.

These call the skill's real ``parse_ranked_tsv`` implementation with inputs the
test generates on the fly, instead of re-implementing the parse loop over a
committed sample file.
"""

import os
import tempfile
import unittest

from harness import run_cli
from string_cli import parse_ranked_tsv


class TestRankedInputValidation(unittest.TestCase):
    def _write(self, text: str) -> str:
        handle = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False, encoding="utf-8")
        handle.write(text)
        handle.close()
        self.addCleanup(os.unlink, handle.name)
        return handle.name

    def test_accepts_well_formed_rows(self):
        path = self._write("TP53\t9.45\nCDKN1A\t-8.12\n")
        valid, malformed = parse_ranked_tsv(path)
        self.assertEqual(valid, ["TP53\t9.45", "CDKN1A\t-8.12"])
        self.assertEqual(malformed, [])

    def test_rejects_non_numeric_scores(self):
        path = self._write("TP53\t1.5\nMDM2\tNOT_A_NUMBER\nATM\t-2.0\n")
        valid, malformed = parse_ranked_tsv(path)
        self.assertEqual(len(valid), 2)
        self.assertEqual(malformed[0][0], 2, "malformed row line number is wrong")
        self.assertIn("Non-numeric", malformed[0][1])

    def test_flags_rows_with_too_few_columns(self):
        path = self._write("TP53\t1.5\nLONELY_GENE\n")
        valid, malformed = parse_ranked_tsv(path)
        self.assertEqual(len(valid), 1)
        self.assertIn("Fewer than 2 columns", malformed[0][1])

    def test_skips_comments_and_blank_lines(self):
        path = self._write("# ranked differential expression\n\nTP53\t1.5\n\nMDM2\t0.25\n")
        valid, malformed = parse_ranked_tsv(path)
        self.assertEqual(len(valid), 2)
        self.assertEqual(malformed, [])

    def test_flags_empty_identifiers(self):
        path = self._write("\t1.5\nTP53\t2.0\n")
        valid, malformed = parse_ranked_tsv(path)
        self.assertEqual(len(valid), 1)
        self.assertIn("Empty identifier", malformed[0][1])

    def test_scientific_notation_and_negative_values(self):
        path = self._write("A\t1e-3\nB\t-4.2E2\n")
        valid, _ = parse_ranked_tsv(path)
        self.assertEqual([row.split("\t")[1] for row in valid], ["0.001", "-420.0"])

    def test_rejects_nan_and_infinity_scores(self):
        path = self._write("TP53\tnan\nMDM2\tinf\nRB1\t-Infinity\nATM\t2.5\n")
        valid, malformed = parse_ranked_tsv(path)
        self.assertEqual(valid, ["ATM\t2.5"])
        self.assertEqual(len(malformed), 3)
        self.assertTrue(all("Non-finite" in reason for _, reason in malformed))

    def test_handles_utf8_bom_and_unmatched_quotes(self):
        handle = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False, encoding="utf-8-sig")
        handle.write('# header comment\n"GENE_A\t1.5\nGENE_B\t-2.0\n')
        handle.close()
        self.addCleanup(os.unlink, handle.name)
        valid, malformed = parse_ranked_tsv(handle.name)
        self.assertEqual(malformed, [])
        self.assertEqual(valid, ['"GENE_A\t1.5', "GENE_B\t-2.0"])

    def test_cli_exits_nonzero_when_no_valid_rows(self):
        """Validation must fail the pipeline before any request is sent."""
        path = self._write("# only a comment\nBROKEN_ROW\n")
        with tempfile.TemporaryDirectory() as tmp:
            proc = run_cli(
                "valuesranks-submit", "--input_file", path, "-s", "9606",
                "--api_key", "validation-only", "-o", os.path.join(tmp, "job.json"),
            )
        self.assertEqual(proc.returncode, 1)
        self.assertIn("No valid data rows", proc.stderr)

    def test_cli_exits_nonzero_for_missing_input_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            proc = run_cli(
                "valuesranks-submit", "--input_file", os.path.join(tmp, "absent.tsv"),
                "-s", "9606", "--api_key", "validation-only", "-o", os.path.join(tmp, "job.json"),
            )
        self.assertEqual(proc.returncode, 1)
        self.assertIn("Input file not found", proc.stderr)

    def test_bundled_sample_dataset_is_parseable(self):
        """The shipped example must satisfy the documented format contract."""
        sample = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "sample_data", "synthetic_ranked_expression.tsv",
        )
        valid, malformed = parse_ranked_tsv(sample)
        self.assertEqual(malformed, [], "shipped sample dataset contains malformed rows")
        self.assertGreater(len(valid), 0)


if __name__ == "__main__":
    unittest.main()
