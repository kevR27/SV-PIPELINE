"""Check that the results table keeps evidence and does not invent ranks."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from build_results import merge_sv, add_genomiser, add_evidence, value, genomiser_match


class ResultsTests(unittest.TestCase):
    def test_tie_break_only_refines_equal_native_ranks_and_counts_events(self):
        from build_results import refine_tied_sv_ranks
        base=dict(SOURCE="SV",SV_RANK_CATEGORY="ACMG_CLASSIFIED_CNV",SV_RANK="1",
                  GENE="A",ALLELE_TECHNICAL_STATUS="SINGLE_CALLER_READ_SUPPORTED",
                  CALLER_EVIDENCE_MATCH="IDLIST", BLACKLIST_STATUS="NO_OVERLAP",
                  CLINICAL_TECHNICAL_STATUS="READ_SUPPORTED_NOT_INDEPENDENT_VALIDATION")
        rows=[dict(base,SV_ID="weak",ALLELE_TECHNICAL_STATUS="LOW_READ_SUPPORT"),
              dict(base,SV_ID="strong"),dict(base,SV_ID="strong",GENE="B"),
              dict(base,SV_ID="unknown",ALLELE_TECHNICAL_STATUS="UNKNOWN_READ_SUPPORT"),
              dict(base,SV_ID="later",SV_RANK="2"),
              dict(base,SV_ID="inv",SV_RANK_CATEGORY="OTHER_SV")]
        refine_tied_sv_ranks(rows)
        by_id={r["SV_ID"]:r for r in rows}
        self.assertEqual(by_id["strong"]["SV_RANK"],1)
        self.assertEqual(by_id["strong"]["SV_RANK_TIE_COUNT"],1)
        self.assertEqual(by_id["weak"]["SV_RANK"],2)
        self.assertEqual(by_id["unknown"]["SV_RANK"],2)
        self.assertEqual(by_id["weak"]["SV_RANK_TIE_COUNT"],2)
        self.assertEqual(by_id["later"]["SV_RANK"],3)
        self.assertEqual(by_id["inv"]["SV_RANK"],1)
        self.assertEqual(len(rows),6)

    def test_candidate_status_not_based_on_native_rank(self):
        from build_results import candidate_status
        base=dict(SOURCE="SV",SV_RANK="1",
                  ALLELE_TECHNICAL_STATUS="SINGLE_CALLER_READ_SUPPORTED",
                  CALLER_EVIDENCE_MATCH="IDLIST", BLACKLIST_STATUS="NO_OVERLAP",
                  CLINICAL_TECHNICAL_STATUS="READ_SUPPORTED_NOT_INDEPENDENT_VALIDATION",
                  SV_GENE_RELATIONSHIP="PARTIAL_GENE_OVERLAP",
                  ALLELE_DISRUPTION_STATUS="CDS_LOSS_PREDICTED")
        self.assertEqual(candidate_status(base,.01),"PRIORITY_REVIEW")
        self.assertEqual(candidate_status(dict(base,BLACKLIST_STATUS="NOT_EVALUATED_NO_MASK"),.01),"TECHNICAL_REVIEW")
        self.assertEqual(candidate_status(dict(base,BLACKLIST_STATUS="BREAKPOINT_OVERLAP"),.01),"TECHNICAL_REVIEW")
        self.assertEqual(candidate_status(dict(base,DEPTH_EVALUATION="REQUIRED_DEPTH_UNRESOLVED"),.01),"TECHNICAL_REVIEW")
        self.assertEqual(candidate_status(dict(base,BLACKLIST_STATUS="INTERVAL_OVERLAP_ONLY"),.01),"PRIORITY_REVIEW")
        self.assertEqual(candidate_status(dict(base,ALLELE_TECHNICAL_STATUS="LOW_READ_SUPPORT"),.01),
                         "TECHNICAL_REVIEW")
        self.assertEqual(candidate_status(dict(base,AF_STATUS="MEASURED_ABOVE_CUTOFF"),.01),
                         "EVIDENCE_REVIEW")
        self.assertEqual(candidate_status(dict(base,ALLELE_POPULATION_AF="0.02",ALLELE_POPULATION_MATCH="EXACT_ALLELE",
                                               ALLELE_POPULATION_SOURCE="reviewed"),.01),"LOW_PRIORITY")
        self.assertEqual(candidate_status(dict(base,ALLELE_DISRUPTION_STATUS="UNKNOWN"),.01),"EVIDENCE_REVIEW")
        self.assertEqual(candidate_status(dict(SOURCE="GENOMISER_SMALL",GENOMISER_CONTRIBUTING="0"),.01),
                         "NONCONTRIBUTING_MODEL")
        self.assertEqual(candidate_status(dict(SOURCE="GENOMISER_SMALL",GENOMISER_CONTRIBUTING="1"),.01),
                         "GENOMISER_CONTRIBUTING_REVIEW")

    def test_panel_status_and_column_order(self):
        from build_results import panel_status, FIRST
        self.assertEqual(FIRST.index("PANEL_STATUS"), FIRST.index("GENE")+1)
        self.assertEqual(panel_status("opa1", {"OPA1"}), "PANEL_GENE")
        self.assertEqual(panel_status("NEWGENE", {"OPA1"}), "NONPANEL_GENE")
        self.assertEqual(panel_status(".", {"OPA1"}), "UNRESOLVED")
        self.assertEqual(panel_status("OPA1;OTHER", {"OPA1"}), "UNRESOLVED")

    def test_numeric_zero_is_not_missing(self):
        self.assertEqual(value({"AF": 0}, "AF"), "0")
        self.assertEqual(value({"AF": None}, "AF"), ".")

    def test_merge_and_keep_unmatched_gene(self):
        ranks = [{"SV_ID": "s1", "GENE": "A", "SV_RANK": "1",
                  "SV_RANK_CATEGORY": "ACMG_CLASSIFIED_CNV", "PRIORITY_GENES": "A",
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
                  "SV_RANK_CATEGORY": "ACMG_CLASSIFIED_CNV", "SVTYPE": "DEL",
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

    def test_event_reporting_status_distinguishes_unmatched_from_unsupported(self):
        sv = dict(SV_ID="del", GENE="A", SVTYPE="DEL", CHROM="chr1",
                  START="100", END="200", REF="N", ALT="<DEL>")
        report = dict(VCF_ID="del", GENE_SYMBOL="A", CONTIG="1",
                      START="100", END="200", REF="N", ALT="<DEL>")
        rows = add_genomiser([sv,dict(sv,GENE="B"),
            dict(sv,SV_ID="bnd",SVTYPE="BND"),
            dict(sv,SV_ID="dup",SVTYPE="DUP",GENOMISER_INPUT_GT="./.",GENOMISER_GT_STATUS="CONFLICTING_CALLER_GT"),
            dict(sv,SV_ID="other"),dict(sv,SV_ID="mismatch")],
            [report,dict(report,VCF_ID="mismatch",GENE_SYMBOL="C")])
        self.assertEqual(rows[0]["GENOMISER_EVENT_REPORT_STATUS"],"REPORTED_MATCHED_SV")
        self.assertEqual(rows[1]["GENOMISER_EVENT_REPORT_STATUS"],"REPORTED_MATCHED_SV")
        self.assertEqual(rows[1]["GENOMISER_MATCH"],"NOT_MATCHED")
        self.assertEqual(rows[2]["GENOMISER_EVENT_REPORT_STATUS"],"BND_ANNOTATION_UNSUPPORTED_15_1")
        self.assertEqual(rows[3]["GENOMISER_EVENT_REPORT_STATUS"],"NOT_REPORTED_INPUT_GT_MISSING")
        self.assertEqual(rows[4]["GENOMISER_EVENT_REPORT_STATUS"],"NOT_REPORTED_REASON_UNRESOLVED")
        self.assertEqual(rows[5]["GENOMISER_EVENT_REPORT_STATUS"],"REPORTED_ID_CHECK_ALLELE_OR_GENE")

    def test_phenotype_basis_reports_network_and_direct_scores_without_ranking(self):
        from build_results import phenotype_basis, model_fields
        row = dict(HUMAN_PHENO_SCORE="0", MOUSE_PHENO_SCORE="0", FISH_PHENO_SCORE="0", WALKER_SCORE="0.72")
        self.assertEqual(phenotype_basis(row),"PPI_ONLY")
        self.assertEqual(phenotype_basis(dict(row,MOUSE_PHENO_SCORE="0.6")),"PPI_HIGHER")
        self.assertEqual(phenotype_basis(dict(row,HUMAN_PHENO_SCORE="0.8")),"DIRECT_PHENOTYPE_HIGHER")
        self.assertEqual(phenotype_basis(dict(row,FISH_PHENO_SCORE="0.72")),"DIRECT_AND_PPI_TIED")
        self.assertEqual(phenotype_basis(dict(row,WALKER_SCORE=".")),"UNKNOWN")
        self.assertEqual(phenotype_basis(dict(row,WALKER_SCORE="0")),"NO_POSITIVE_SCORE")
        self.assertEqual(model_fields(row)["GENOMISER_PHENOTYPE_BASIS"],"PPI_ONLY")
        self.assertNotIn("GENOMISER_PHENOTYPE_BASIS",model_fields({"#RANK":"1"}))

    def test_multiple_native_models_do_not_repeat_primary_sv_evidence(self):
        sv = dict(SOURCE="SV",SV_ID="v",GENE="A",SVTYPE="DEL",CHROM="chr1",
                  START="100",END="200",REF="N",ALT="<DEL>",
                  SV_RANK="3",SV_RANK_CATEGORY="ACMG_CLASSIFIED_CNV",ALLELE_DISEASE_NAME="Disease A",
                  ALLELE_GENOTYPE="HET")
        report = dict(VCF_ID="v",GENE_SYMBOL="A",CONTIG="1",START="100",END="200",
                      REF="N",ALT="<DEL>",CONTRIBUTING_VARIANT="1")
        top = dict(report,**{"#RANK":"2","MOI":"AD","EXOMISER_GENE_COMBINED_SCORE":"0.92"})
        alt = dict(report,**{"#RANK":"7","MOI":"AR","EXOMISER_GENE_COMBINED_SCORE":"0.65"})
        gene_model = {"#RANK":"2","GENE_SYMBOL":"A","MOI":"AD","EXOMISER_GENE_PHENO_SCORE":"0.9"}
        rows = add_genomiser([sv],[alt,top,top],[gene_model,gene_model])
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0]["SOURCE"],"SV")
        self.assertEqual(rows[0]["GENOMISER_MODEL_RANK"],"2")
        self.assertEqual(rows[0]["GENOMISER_MODEL_COUNT"],2)
        self.assertEqual(rows[0]["GENOMISER_HPO_SCORE"],"0.9")
        self.assertEqual(rows[0]["SV_RANK"],"3")
        self.assertEqual(rows[0]["ALLELE_DISEASE_NAME"],"Disease A")
        summary = rows[0]["GENOMISER_MODEL_SUMMARY"]
        self.assertIn("MOI=AD, rank=2, combined=0.92, contributing=1",summary)
        self.assertIn("MOI=AR, rank=7, combined=0.65, contributing=1",summary)
        self.assertEqual(summary.count("MOI=AD"),1)
        filtered = [r for r in rows if float(r["GENOMISER_SCORE"]) >= .7]
        self.assertEqual(filtered[0]["GENOMISER_MODEL_RANK"],"2")
        self.assertEqual(filtered[0]["SV_RANK"],"3")

    def test_evidence_sources_only_identify_available_evidence(self):
        from build_results import evidence_sources, FIRST
        row = dict(CALLERS="MANTA;DELLY",GENE_ANNOTATION_SOURCE="ANNOTSV_AND_VEP",
                   ACMG_CLASS="VUS", EXOMISER_HPO_STATUS="EVALUATED",EXOMISER_HPO_SCORE="0",
                   ALLELE_DISEASE_PHENOTYPE_SOURCE="HPOA",
                   POPULATION_AF="0",AF_SOURCE="GNOMAD_SV_AF",
                   GENOMISER_MATCH="ID_GENE_ALLELE")
        sources = evidence_sources(row)
        for expected in ("MANTA;DELLY","Gene annotation: AnnotSV, VEP",
                         "CNV class: AnnotSV","Native phenotype score: AnnotSV/Exomiser",
                         "Disease phenotype: HPOA","Population: GNOMAD_SV_AF",
                         "Variant/model report: Genomiser"):
            self.assertIn(expected,sources)
        self.assertEqual(evidence_sources({"AF_SOURCE":"NEEDLR_AF","GENOMISER_MATCH":"NOT_MATCHED"}),".")
        self.assertLess(FIRST.index("SV_RANK"),FIRST.index("ACMG_CLASS"))
        self.assertGreater(FIRST.index("GENOMISER_MODEL_RANK"),FIRST.index("ALLELE_DISEASE_NAME"))

    def test_literal_structural_variants_are_not_small_variants(self):
        sv = dict(SV_ID="ins", GENE="A", SVTYPE="INS", CHROM="chr1",
                  START="100", END="100", REF="A", ALT="A"+"C"*60)
        report = dict(VCF_ID="ins", GENE_SYMBOL="A", CONTIG="1",
                      START="100", END="100", REF=sv["REF"], ALT=sv["ALT"],
                      FUNCTIONAL_CLASS="intron_variant")
        result = add_genomiser([sv],[report])
        self.assertEqual(len(result),1)
        self.assertEqual(result[0]["GENOMISER_MATCH"],"ID_GENE_ALLELE")
        self.assertEqual(result[0]["GENOMISER_FUNCTIONAL_CLASS"],"intron_variant")
        self.assertEqual(add_genomiser([sv],[dict(report,VCF_ID="other")])[1]["SOURCE"],
                         "GENOMISER_UNMATCHED_SV")

    def test_prepared_large_deletion_reconciliation_is_exact(self):
        sv = dict(SV_ID="del", GENE="A", SVTYPE="DEL", CHROM="chr1",
                  START="100", END="1099", SVLEN="-999", REF="A"*1000, ALT="A")
        report = dict(VCF_ID="del", GENE_SYMBOL="A", CONTIG="1",
                      START="100", END="1099", REF="A", ALT="<DEL>", MOI="AD")
        result = add_genomiser([sv],[report])
        self.assertEqual(len(result),1)
        self.assertEqual(result[0]["GENOMISER_MATCH"],"ID_GENE_PREPARED_DELETION")
        self.assertEqual(result[0]["REF"], sv["REF"])
        self.assertEqual(genomiser_match(dict(sv, END="1100"),report),"CHECK_SV_ID_OR_REPRESENTATION")
        self.assertEqual(genomiser_match(sv,dict(report, REF="C")),"CHECK_SV_ID_OR_REPRESENTATION")
        self.assertEqual(add_genomiser([sv],[dict(report,VCF_ID="other")])[1]["SOURCE"],"GENOMISER_UNMATCHED_SV")

    def test_evidence_only_gene_uses_native_event_class_and_geometry(self):
        rank = dict(SV_ID="v",GENE="A",SV_RANK_CATEGORY="OTHER_SV",
                    SV_RANK="1",SVTYPE="DEL",CHROM="chr1",START="100",END="200",
                    ACMG_CLASS=".", ACMG_STATUS="CONFLICTING_FULL_CLASSES")
        old = dict(SV_ID="v",GENE="B",ACMG_CLASS="PATHOGENIC",CHROM="1",START="100",END="200")
        rows = merge_sv([rank],[old])
        self.assertEqual(rows[1]["ACMG_CLASS"], ".")
        self.assertEqual(rows[1]["CHROM"], "chr1")
        with self.assertRaisesRegex(ValueError,"Different variant"):
            merge_sv([rank],[dict(old, END="300")])

    def test_depth_check_uses_event_span_and_current_sample_depth(self):
        for length in ("0", ".", "nan"):
            row = dict(SV_ID="del", GENE="A", SVTYPE="DEL", START="100", END="100100",
                       SVLEN=length, DEPTH_PATTERN="CONSISTENT_WITH_LOSS", DEPTH_RATIO="0.5")
            add_evidence([row], [], [], [], 100000)
            self.assertEqual(row["DEPTH_EVALUATION"], "REQUIRED_DEPTH_UNRESOLVED")
            self.assertEqual(row["DEPTH_RATIO"], ".")
            self.assertEqual(row["DEPTH_SUPPORT_CLASS"], "NO_DEPTH_RESULT")
        short = dict(SV_ID="dup", GENE="B", SVTYPE="DUP", START="100", END="100099")
        add_evidence([short], [], [], [], 100000)
        self.assertEqual(short["DEPTH_EVALUATION"], "NOT_APPLICABLE")

    def test_depth_conflict_is_not_support(self):
        from sv_review import support_class
        self.assertEqual(support_class("CONSISTENT_WITH_GAIN", "DEL"),
                         "DOES_NOT_SHOW_EXPECTED_COPY_CHANGE")

    def test_genomiser_input_gt_is_not_a_clinical_genotype(self):
        from build_results import attach_genomiser_genotypes
        rows=[{"SV_ID":"a","GENE":"A"},{"SV_ID":"a","GENE":"B"},{"SV_ID":"b","GENE":"."}]
        attach_genomiser_genotypes(rows,[{"SV_ID":"a","PROJECTED_GT":"0/1","GT_STATUS":"PROVISIONAL_CALLER_GT"},
                                        {"SV_ID":"b","PROJECTED_GT":"./.","GT_STATUS":"CONFLICTING_CALLER_GT"}])
        self.assertEqual(rows[1]["GENOMISER_INPUT_GT"],"0/1")
        self.assertEqual(rows[2]["GENOMISER_INPUT_GT"],"./.")
        self.assertNotIn("ALLELE_GENOTYPE",rows[0])

    def test_selected_hypothesis_is_not_duplicated_but_alternatives_are_preserved(self):
        import csv
        import tempfile
        from build_results import add_source
        selected = dict(SOURCE="SV",SV_ID="v",GENE="A",ALLELE_ASSESSMENT_VERSION="V2",
                        ALLELE_DISEASE_ID="D:1",ALLELE_DISEASE_MOI="AD",
                        ALLELE_DISEASE_MECHANISM="LOF",ALLELE_EFFECT="POSSIBLE_LOF")
        original = {key:val for key,val in selected.items() if key != "SOURCE"}
        alternative = dict(original, ALLELE_DISEASE_ID="D:2", ALLELE_DISEASE_MOI="AR")
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"hypotheses.tsv"
            with path.open("w") as handle:
                writer=csv.DictWriter(handle,list(original),delimiter="\t")
                writer.writeheader()
                writer.writerows([original,alternative])
            rows=[selected]
            add_source(rows,"SV_DISEASE",str(path))
            self.assertEqual(len(rows),2)
            self.assertEqual(rows[1]["SOURCE"],"SV_DISEASE")
            self.assertEqual(rows[1]["ALLELE_DISEASE_ID"],"D:2")
            self.assertEqual(rows[1]["ALLELE_EFFECT"],"POSSIBLE_LOF")
            self.assertNotIn("SV_RANK",rows[1])

    def test_unknown_sv_id_fails(self):
        with self.assertRaises(ValueError):
            merge_sv([{"SV_ID": "s1", "GENE": "A"}],
                     [{"SV_ID": "s2", "GENE": "A"}])


if __name__ == "__main__":
    unittest.main()
