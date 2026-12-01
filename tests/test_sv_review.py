"""Boundary and evidence-semantics tests; all variants are synthetic."""
import json
from pathlib import Path
import sys
import unittest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "plots"))
import sv_review as filtering


def base_row():
    return {"SV_ID": "synthetic1", "GENE": "TEST_GENE", "CHROM": "chr1",
            "START": "10000", "END": "12000", "SVTYPE": "DEL", "SVLEN": "-2000",
            "FINAL_EVENT_RANK_GLOBAL": "7", "PANEL_STATUS": "PANEL_GENE",
            "CALLER_COUNT": "3", "CALLERS": "Sniffles2;cuteSV;Delly",
            "CALLER_READ_SUPPORT": "Sniffles2:3;cuteSV:4;Delly:5",
            "NEEDLR_AF": "0.01", "VEP_MATCH_STATUS": "GENE_TRANSCRIPT_MATCH",
            "VEP_TRANSCRIPT_REGION_CLASS": "CODING"}


class DownstreamFilteringTests(unittest.TestCase):
    def annotate(self, **updates):
        row = {**base_row(), **updates}
        return filtering.annotate_row(row, "SYNTHETIC", 1, 1000, 0.01, 3, 5)

    def test_size_cutoff_and_signed_lengths(self):
        for size, expected in [(999, "LT_CUTOFF"), (1000, "AT_CUTOFF"), (1001, "GT_CUTOFF"), (10_000_000, "GT_CUTOFF")]:
            with self.subTest(size=size):
                row = self.annotate(SVLEN=str(-size))
                self.assertEqual(row["DOWNSTREAM_SIZE_GROUP"], expected)
                self.assertEqual(row["DOWNSTREAM_SIZE_BP"], size)

    def test_insertion_and_breakend_lengths_are_not_invented(self):
        row = {**base_row(), "SVTYPE": "INS", "SVLEN": ".", "SV_SPAN_BP": "5000", "END": "50000"}
        self.assertIsNone(filtering.event_size(row)[0])
        row.update(REF="N", ALT="N" + "A"*1001)
        self.assertEqual(filtering.event_size(row), (1001, "LITERAL_INSERTED_SEQUENCE"))
        self.assertIsNone(filtering.event_size({**base_row(), "SVTYPE": "BND", "SVLEN": "100000"})[0])

    def test_y_and_mt_are_removed_from_either_endpoint(self):
        for update in [{"CHROM": "chrY"}, {"CHR2": "Y"}, {"ALT": "N[chrY:100["}]:
            self.assertIn("EXCLUDE_Y", self.annotate(**update)["DOWNSTREAM_EXCLUSION_REASONS"])
        for update in [{"CHROM": "chrM"}, {"CHROM": "MT"}, {"ALT": "N]chrMT:100]"}]:
            self.assertIn("EXCLUDE_MITOGENOME", self.annotate(**update)["DOWNSTREAM_EXCLUSION_REASONS"])
        self.assertEqual(self.annotate(MITOCARTA="NUCLEAR_ENCODED")["DOWNSTREAM_CHROMOSOME_SCOPE"], "NUCLEAR_WITHOUT_Y")

    def test_af_boundary_zero_and_unknown_are_distinct(self):
        for af in ["0", "0.001", "0.01"]:
            row = self.annotate(NEEDLR_AF=af)
            self.assertEqual(row["DOWNSTREAM_AF_STATUS"], "MEASURED_AT_OR_BELOW_CUTOFF")
            self.assertEqual(row["DOWNSTREAM_EXCLUSION_REASONS"], ".")
        self.assertIn("AF_ABOVE_CUTOFF", self.annotate(NEEDLR_AF="0.01001")["DOWNSTREAM_EXCLUSION_REASONS"])
        row = self.annotate(NEEDLR_AF=".", AF="0.5", ALLELE_AF="0.5")
        self.assertEqual(row["DOWNSTREAM_AF_STATUS"], "AF_UNKNOWN")
        self.assertEqual(row["DOWNSTREAM_MAX_AF"], ".")

    def test_highest_population_af_wins_and_invalid_values_are_reviewed(self):
        row = self.annotate(NEEDLR_AF="0.001", GNOMAD_SV_AF="0.004;0.2", GNOMAD_SV_EXACT_MATCH="YES")
        self.assertEqual(row["DOWNSTREAM_MAX_AF"], 0.2)
        self.assertIn("AF_ABOVE_CUTOFF", row["DOWNSTREAM_EXCLUSION_REASONS"])
        for af in ["1.5", "-0.1", "garbage", "0.001;garbage"]:
            self.assertEqual(self.annotate(NEEDLR_AF=af)["DOWNSTREAM_AF_STATUS"], "INVALID_AF_REVIEW")
        row = self.annotate(NEEDLR_AF="0.8", NEEDLR_STATUS="NO_MATCH", GNOMAD_SV_AF="0.4", GNOMAD_SV_EXACT_MATCH="NO")
        self.assertEqual(row["DOWNSTREAM_AF_STATUS"], "AF_UNKNOWN")

    def test_actual_vep_region_labels_and_mixed_transcripts(self):
        for fields, expected in [({"VEP_TRANSCRIPT_REGION_CLASS": "CODING"}, "EXONIC_OR_SPLICE"),
                                 ({"VEP_TRANSCRIPT_REGION_CLASS": "INTRONIC"}, "INTRONIC"),
                                 ({"VEP_TRANSCRIPT_REGION_CLASS": "CODING;INTRONIC"}, "EXONIC_AND_INTRONIC"),
                                 ({"VEP_TRANSCRIPT_REGION_CLASS": ".", "VEP_CONSEQUENCES": "splice_donor_variant"}, "EXONIC_OR_SPLICE"),
                                 ({"VEP_TRANSCRIPT_REGION_CLASS": "TRANSCRIPT_ABLATION"}, "EXONIC_OR_SPLICE")]:
            self.assertEqual(self.annotate(**fields)["DOWNSTREAM_CONTEXT"], expected)
        self.assertEqual(self.annotate(VEP_TRANSCRIPT_REGION_CLASS=".", SV_GENE_EFFECT="PARTIAL_GENE_DELETION")["DOWNSTREAM_CONTEXT"], "GENIC_UNRESOLVED")
        self.assertEqual(self.annotate(VEP_MATCH_STATUS="NO_GENE_MATCH")["DOWNSTREAM_CONTEXT"], "GENIC_UNRESOLVED")

    def test_inversion_gene_span_is_not_breakpoint_disruption(self):
        row = self.annotate(SVTYPE="INV", SV_GENE_RELATIONSHIP="INVERSION_SPANS_INTACT_GENE")
        self.assertEqual(row["DOWNSTREAM_INV_EFFECT_SCOPE"], "INTACT_GENE_SPAN_CONTEXT")
        self.assertEqual(row["DOWNSTREAM_CONTEXT_SCOPE"], "ANNOTATED_FEATURES_NOT_EXACT_BREAKPOINTS")

    def test_inversion_support_uses_maximum_not_sum(self):
        row = self.annotate(SVTYPE="INV", CALLER_READ_SUPPORT="Sniffles2:2;cuteSV:2;Delly:2")
        self.assertEqual(row["DOWNSTREAM_MAX_READ_SUPPORT"], 2)
        self.assertIn("INV_READ_SUPPORT_BELOW_MINIMUM", row["DOWNSTREAM_EXCLUSION_REASONS"])
        for reads, group in [(3, "MINIMUM_TO_STRONG"), (4, "MINIMUM_TO_STRONG"), (5, "AT_OR_ABOVE_STRONG")]:
            row = self.annotate(SVTYPE="INV", EVENT_MAX_CALLER_READ_SUPPORT=str(reads))
            self.assertEqual(row["DOWNSTREAM_INV_READ_GROUP"], group)
        row = self.annotate(SVTYPE="INV", CALLER_READ_SUPPORT=".")
        self.assertIn("INV_READ_SUPPORT_UNKNOWN", row["DOWNSTREAM_REVIEW_REASONS"])

    def test_structured_read_support_and_caller_count_conflicts(self):
        count, source = filtering.max_read_support({"CALLER_EVIDENCE_JSON": json.dumps([{"CALLER_SUPPORT": "3"}, {"CALLER_SUPPORT": "5"}])})
        self.assertEqual((count, source), (5, "CALLER_EVIDENCE_JSON"))
        self.assertIn("CALLER_COUNT_CONFLICT", self.annotate(CALLER_COUNT="2")["DOWNSTREAM_REVIEW_REASONS"])
        self.assertIn("CALLER_COUNT_CONFLICT", self.annotate(CALLER_COUNT=".", SUPP_VEC="110")["DOWNSTREAM_REVIEW_REASONS"])
        row = self.annotate(SVTYPE="INV", CALLER_READ_SUPPORT="Sniffles2:5;cuteSV:.;Delly:NA")
        self.assertEqual(row["DOWNSTREAM_MAX_READ_SUPPORT"], 5)
        self.assertEqual(row["DOWNSTREAM_REVIEW_REASONS"], ".")
        self.assertEqual(row["DOWNSTREAM_EXCLUSION_REASONS"], ".")

    def test_af_group_combines_measured_and_missing_without_inventing_frequency(self):
        measured = self.annotate(NEEDLR_AF="0.01")
        missing = self.annotate(NEEDLR_AF=".")
        self.assertEqual(measured["DOWNSTREAM_AF_REVIEW_GROUP"], missing["DOWNSTREAM_AF_REVIEW_GROUP"])
        self.assertEqual(missing["DOWNSTREAM_MAX_AF"], ".")
        self.assertNotEqual(measured["DOWNSTREAM_AF_STATUS"], missing["DOWNSTREAM_AF_STATUS"])

    def test_rejected_resource_states_cannot_supply_af(self):
        for state in ["RESOURCE_NOT_CONFIGURED", "NOT_EVALUABLE"]:
            row = self.annotate(NEEDLR_AF=".", GNOMAD_SV_AF="0.001", GNOMAD_SV_EXACT_MATCH=state)
            self.assertEqual(row["DOWNSTREAM_AF_STATUS"], "AF_UNKNOWN")
        row = self.annotate(NEEDLR_AF=".", GNOMAD_SV_AF="0.001", GNOMAD_SV_EXACT_MATCH="YES", GNOMAD_SV_FILTER="FAIL")
        self.assertEqual(row["DOWNSTREAM_AF_STATUS"], "INVALID_AF_REVIEW")

    def test_caller_vector_and_invalid_support_are_not_silently_accepted(self):
        self.assertIn("CALLER_COUNT_CONFLICT", self.annotate(SUPP_VEC="100")["DOWNSTREAM_REVIEW_REASONS"])
        self.assertIn("INVALID_CALLER_COUNT", self.annotate(CALLER_COUNT="2.5")["DOWNSTREAM_REVIEW_REASONS"])
        row = self.annotate(SVTYPE="INV", CALLER_READ_SUPPORT="Sniffles2:5;Delly:garbage")
        self.assertIn("INV_READ_SUPPORT_UNKNOWN", row["DOWNSTREAM_REVIEW_REASONS"])
        self.assertEqual(filtering.caller_count({"CALLER_COUNT": "0"})[0], 0)

    def test_keep_all_events_and_flag_conflicts(self):
        rows = [base_row(), {**base_row(), "GENE": "B", "NEEDLR_AF": "0.5"},
                {**base_row(), "SV_ID": "noncoding", "VEP_MATCH_STATUS": "NO_GENE_MATCH"}]
        result = filtering.add_review_flags(rows)
        self.assertEqual(len(result), 3)
        self.assertIn("SV_SIZE_BP", result[0])
        self.assertIn("POPULATION_AF", result[0])
        self.assertIn("GENE_REGION", result[0])
        self.assertIn("INVERSION_SUPPORT", result[0])
        self.assertIn("MAX_CALLER_READS", result[0])
        self.assertIn("EVENT_WIDE_EVIDENCE_CONFLICT", result[0]["QUALITY_CHECK"])
        self.assertIn("AF_ABOVE_CUTOFF", result[1]["POPULATION_CHECK"])
        self.assertEqual(result[0]["FINAL_EVENT_RANK_GLOBAL"], "7")

    def test_separate_check_columns(self):
        row = {**base_row(), "CLINICAL_REVIEW_FLAGS": "CLASS_CONFLICT",
               "CLINICAL_MISSING_OR_CONTEXT_NOTES": "UNKNOWN_INHERITANCE",
               "EVIDENCE_WARNINGS": "EVENT_EVIDENCE_CONFLICT"}
        filtering.add_review_flags([row])
        self.assertIn("CLASS_CONFLICT", row["CLASSIFICATION_CHECK"].split(";"))
        self.assertIn("UNKNOWN_INHERITANCE", row["GENE_DISEASE_CHECK"].split(";"))
        self.assertIn("EVENT_EVIDENCE_CONFLICT", row["QUALITY_CHECK"].split(";"))
        self.assertNotIn("EVIDENCE_WARNINGS", row)
        self.assertNotIn("CLINICAL_REVIEW_FLAGS", row)
        self.assertNotIn("CLINICAL_MISSING_OR_CONTEXT_NOTES", row)


if __name__ == "__main__":
    unittest.main()
