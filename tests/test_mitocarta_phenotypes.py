"""MitoCarta uses reported HON terms, not custom gene scores."""
import sys
import unittest
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from annotate_mitocarta_context import count_hon_phenotypes


class MitoCartaPhenotypeTests(unittest.TestCase):
    def test_count_distinct_core_terms(self):
        rows = pd.DataFrame([
            {"gene_symbol": "OPA1", "hpo_id": "HP:0000648", "optic_neuropathy_anchor": "1"},
            {"gene_symbol": "OPA1", "hpo_id": "HP:0000648", "optic_neuropathy_anchor": "1"},
            {"gene_symbol": "OPA1", "hpo_id": "HP:0004322", "optic_neuropathy_anchor": "0"},
            {"gene_symbol": "OPA1", "hpo_id": "HP:0000505", "optic_neuropathy_anchor": "1"},
            {"gene_symbol": "OTHER", "hpo_id": "HP:0004322", "optic_neuropathy_anchor": "0"},
        ])
        self.assertEqual(count_hon_phenotypes(rows), {"OPA1": 2})


if __name__ == "__main__":
    unittest.main()
