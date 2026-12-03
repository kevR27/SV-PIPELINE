import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from build_results import add_genomiser
from assess_sv_alleles import hypothesis_key


class UnifiedRankingTests(unittest.TestCase):
    def test_comparison_preserves_native_event_rank_and_model_identity(self):
        sv = {"SOURCE":"SV","SV_ID":"a","GENE":"A","CHROM":"chr1",
              "START":"100","END":"200","SVTYPE":"DEL","REF":"N","ALT":"<DEL>",
              "SV_RANK_CATEGORY":"ACMG_CLASSIFIED_CNV","SV_RANK":"2"}
        reported = {"VCF_ID":"a","GENE_SYMBOL":"A","CONTIG":"1","START":"100",
                    "END":"200","REF":"N","ALT":"<DEL>","#RANK":"1","MOI":"AD"}
        rows = add_genomiser([sv],[reported,dict(reported,VCF_ID="c")])
        self.assertEqual(rows[0]["SV_RANK"],"2")
        self.assertEqual(rows[0]["GENOMISER_MODEL_RANK"],"1")
        self.assertEqual(rows[1]["SOURCE"],"GENOMISER_UNMATCHED_SV")
        self.assertNotIn("SV_RANK",rows[1])

    def test_hypothesis_selection_is_categorical(self):
        compatible = {"ALLELE_DISEASE_HON_RELEVANCE": "SUPPORTS_HON",
                      "ALLELE_DISEASE_MECHANISM_STATUS": "DISEASE_MECHANISM_COMPATIBLE",
                      "ALLELE_DISEASE_VALIDITY": "STRONG"}
        conflict = {**compatible, "ALLELE_DISEASE_MECHANISM_STATUS": "MECHANISM_MISMATCH_REVIEW"}
        self.assertLess(hypothesis_key(compatible), hypothesis_key(conflict))
        self.assertEqual(hypothesis_key(compatible), hypothesis_key({**compatible, "ALLELE_EVIDENCE_COMPLETENESS": 0}))


if __name__ == "__main__":
    unittest.main()
