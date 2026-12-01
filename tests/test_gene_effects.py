"""Gene effects are evidence, not a rank."""
import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from sv_gene_effects import evidence_rows


class GeneEffectTests(unittest.TestCase):
    def test_inversion_spanning_gene_is_not_disruption(self):
        row = {"SV_ID": "s1", "GENES": "A", "SVTYPE": "INV",
               "SV_GENE_RELATIONSHIP": "INVERSION_SPANS_INTACT_GENE",
               "GENCC_MOI": "Autosomal dominant", "GENE_RELEVANCE_SCORE": "9",
               "EVENT_RANK_GLOBAL": "1"}
        result = evidence_rows([row])[0]
        self.assertEqual(result["GENE"], "A")
        self.assertEqual(result["SV_GENE_EFFECT"], "GENE_FULLY_SPANNED_BY_INVERSION")
        self.assertEqual(result["INHERITANCE_MECHANISM_CLASS"], "INTERVAL_CONTEXT_ONLY")
        self.assertNotIn("GENE_RELEVANCE_SCORE", result)
        self.assertNotIn("EVENT_RANK_GLOBAL", result)

    def test_preserve_unannotated_cnv_for_depth(self):
        row = {"SV_ID": "s2", "GENES": ".", "SVTYPE": "DEL",
               "CHROM": "chr1", "START": "100", "END": "200100",
               "SVLEN": "-200000"}
        result = evidence_rows([row])[0]
        self.assertEqual(result["GENE"], ".")
        self.assertEqual(result["SV_SPAN_BP"], 200000)

    def test_keep_phase_and_recessive_model(self):
        row = {"SV_ID": "s3", "GENES": "A", "SVTYPE": "DEL",
               "SV_GENE_RELATIONSHIP": "PARTIAL_GENE_OVERLAP",
               "GENCC_MOI": "Autosomal recessive",
               "LONGPHASE_GT": "0|1", "LONGPHASE_PS": "100",
               "LONGPHASE_PHASED": "YES"}
        result = evidence_rows([row])[0]
        self.assertEqual(result["GENE_MOI_SET"], "AR")
        self.assertEqual(result["LONGPHASE_GT"], "0|1")
        self.assertEqual(result["LONGPHASE_PS"], "100")
        self.assertEqual(result["SV_GENE_EFFECT"], "PARTIAL_GENE_DELETION")


if __name__ == "__main__":
    unittest.main()
