"""Unit tests for built-in model organism species lookup."""

import os
import sys
import unittest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "skills", "string_database", "scripts")))
from string_cli import MODEL_ORGANISMS


class TestSpeciesLookup(unittest.TestCase):
    def test_model_organisms_count(self):
        self.assertGreaterEqual(len(MODEL_ORGANISMS), 20)

    def test_key_organisms_present(self):
        lookup = {org["taxon_id"]: org for org in MODEL_ORGANISMS}
        
        # Human
        self.assertIn(9606, lookup)
        self.assertEqual(lookup[9606]["scientific_name"], "Homo sapiens")
        
        # Mouse
        self.assertIn(10090, lookup)
        self.assertEqual(lookup[10090]["scientific_name"], "Mus musculus")
        
        # Rat
        self.assertIn(10116, lookup)
        
        # Zebrafish
        self.assertIn(7955, lookup)
        
        # Fruit Fly
        self.assertIn(7227, lookup)
        
        # C. elegans
        self.assertIn(6239, lookup)
        
        # Baker's Yeast
        self.assertIn(4932, lookup)
        
        # Arabidopsis
        self.assertIn(3702, lookup)
        
        # E. coli K-12
        self.assertIn(511145, lookup)


if __name__ == "__main__":
    unittest.main()
