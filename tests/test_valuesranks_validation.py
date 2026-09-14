"""Unit tests for valuesranks input TSV validation."""

import csv
import os
import unittest


class TestValuesranksValidation(unittest.TestCase):
    def test_valid_synthetic_dataset(self):
        sample_path = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "..", "sample_data", "synthetic_ranked_expression.tsv")
        )
        self.assertTrue(os.path.isfile(sample_path))

        valid_rows = []
        with open(sample_path, "r", encoding="utf-8") as f:
            reader = csv.reader(f, delimiter="\t")
            for row in reader:
                if not row or row[0].startswith("#"):
                    continue
                self.assertGreaterEqual(len(row), 2)
                ident = row[0].strip()
                score = float(row[1].strip())
                self.assertTrue(len(ident) > 0)
                self.assertIsInstance(score, float)
                valid_rows.append((ident, score))

        self.assertEqual(len(valid_rows), 30)


if __name__ == "__main__":
    unittest.main()
