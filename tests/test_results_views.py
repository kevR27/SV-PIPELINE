import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from results_views import sv_gene_rows, event_rows

class ResultsViewTests(unittest.TestCase):
    def test_sources_models_and_intergenic(self):
        a = dict(SOURCE="SV", SV_ID="x", GENE="A", SV_RANK_CATEGORY="ACMG_CLASSIFIED_CNV", SV_RANK="1", SVTYPE="DEL")
        rows = [a, {**a, "GENOMISER_MOI":"AD"}, {**a, "GENE":"B"},
                {**a, "SV_ID":"y", "GENE":".", "SV_RANK_CATEGORY":"OTHER_SV"},
                {**a, "SOURCE":"SV_PAIR"}, {**a, "SOURCE":"GENOMISER_SMALL"}]
        self.assertEqual(len(sv_gene_rows(rows)), 3)
        self.assertEqual(len(event_rows(rows)), 2)
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            sv_gene_rows([a, {**a, "SVTYPE":"DUP"}])
        with self.assertRaisesRegex(ValueError, "Conflicting event"):
            event_rows([a, {**a, "GENE":"B", "SVTYPE":"DUP"}])

if __name__ == "__main__":
    unittest.main()
