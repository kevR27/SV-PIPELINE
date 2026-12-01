"""Check that the results table keeps evidence and does not invent ranks."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from build_results import merge_sv, add_genomiser, add_evidence, value


class ResultsTests(unittest.TestCase):
    def test_numeric_zero_is_not_missing(self):
        self.assertEqual(value({"AF": 0}, "AF"), "0")
        self.assertEqual(value({"AF": None}, "AF"), ".")

    def test_merge_and_keep_unmatched_gene(self):
        ranks = [{"SV_ID": "s1", "GENE": "A", "SV_RANK": "1",
                  "RANK_GROUP": "CLASSIFIED_CNV", "PRIORITY_GENES": "A",
                  "SVTYPE": "DEL", "CHROM": "chr1", "START": "100", "END": "200",
                  "EXOMISER_HPO_SCORE": "0.9"}]
        evidence = [
            {"SV_ID": "s1", "GENE": "A", "CALLER_COUNT": "2",
             "EVENT_RANK_GLOBAL": "3", "GENOMISER_GENE_RANK": "4"},
            {"SV_ID": "s1", "GENE": "B", "VEP_CONSEQUENCES": "intron_variant"},
        ]
        rows = merge_sv(ranks, evidence)
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["CALLER_COUNT"], "2")
        self.assertNotIn("EVENT_RANK_GLOBAL", rows[0])
        self.assertNotIn("GENOMISER_GENE_RANK", rows[0])
        self.assertEqual(rows[1]["SV_RANK"], "1")
        self.assertNotIn("EXOMISER_HPO_SCORE", rows[1])
        self.assertEqual(rows[1]["VEP_CONSEQUENCES"], "intron_variant")

    def test_no_gene_only_genomiser_transfer(self):
        sv = {"SV_ID": "s1", "GENE": "A", "SV_RANK": "1", "SVTYPE": "DEL",
              "CHROM": "chr1", "START": "100", "END": "200", "REF": "N", "ALT": "<DEL>"}
        reported = {"VCF_ID": "s1", "GENE_SYMBOL": "A", "CONTIG": "1",
                    "START": "100", "END": "200", "REF": "N", "ALT": "<DEL>",
                    "#RANK": "5", "MOI": "AD", "CONTRIBUTING_VARIANT": "1"}
        different = {**reported, "VCF_ID": "s2"}
        wrong_allele = {**reported, "REF": "A"}
        rows = add_genomiser([sv], [reported, different, wrong_allele])
        self.assertEqual(rows[0]["GENOMISER_MODEL_RANK"], "5")
        self.assertEqual(rows[0]["SV_RANK"], "1")
        self.assertEqual(rows[1]["SOURCE"], "GENOMISER_UNMATCHED_SV")
        self.assertNotIn("SV_RANK", rows[1])
        self.assertEqual(rows[2]["SOURCE"], "GENOMISER_UNMATCHED_SV")
        self.assertNotIn("SV_RANK", rows[2])

    def test_evidence_without_old_rank(self):
        ranks = [{"SV_ID": "s1", "GENE": "A", "SV_RANK": "1",
                  "RANK_GROUP": "CLASSIFIED_CNV", "SVTYPE": "DEL",
                  "SVLEN": "200000"}]
        raw = [{"SV_ID": "s1", "GENES": "A", "CALLER_COUNT": "2"}]
        rows = merge_sv(ranks, raw)
        add_evidence(rows,
                     [{"SV_ID": "s1", "GENE": "A", "SV_GENE_EFFECT": "PARTIAL_GENE_DELETION"}],
                     [{"SV_ID": "s1", "DEPTH_PATTERN": "CONSISTENT_WITH_LOSS"}],
                     [{"SV_ID": "s1", "GENE": "A", "RECESSIVE_PAIR_STATUS": "AR_TRANS_SNV_SV_CANDIDATE"}],
                     100000)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["SV_RANK"], "1")
        self.assertEqual(rows[0]["DEPTH_SUPPORT_CLASS"], "SUPPORTS_CALLED_COPY_CHANGE")
        self.assertEqual(rows[0]["SECOND_HIT_STATUS"], "AR_TRANS_SNV_SV_CANDIDATE")
        self.assertNotIn("CLINICAL_REVIEW_RANK", rows[0])
        self.assertNotIn("CLINICAL_REVIEW_GROUP", rows[0])

    def test_unknown_sv_id_fails(self):
        with self.assertRaises(ValueError):
            merge_sv([{"SV_ID": "s1", "GENE": "A"}],
                     [{"SV_ID": "s2", "GENE": "A"}])


if __name__ == "__main__":
    unittest.main()
