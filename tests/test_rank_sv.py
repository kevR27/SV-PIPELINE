"""Synthetic checks of event-level native AnnotSV sorting and safe matching."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from rank_sv import rank_events, CLASSIFIED, UNCLASSIFIED


def sv(identifier, kind="DEL", start=100, end=200):
    return {"SV_ID": identifier, "SVTYPE": kind, "CHROM": "chr1",
            "START": str(start), "END": str(end), "CHR2": ".", "POS2": ".",
            "SVLEN": str(end-start)}


def annotation(identifier, mode, gene, score=".", cls=".", start=100,
               end=200, kind="DEL", tx_start=110, tx_end=190, morbid="yes"):
    return {"ID": identifier, "AnnotSV_ID": identifier + "_native",
            "Annotation_mode": mode, "Gene_name": gene, "SV_chrom": "chr1",
            "SV_start": str(start), "SV_end": str(end), "SV_type": kind,
            "Tx_start": str(tx_start), "Tx_end": str(tx_end),
            "Exomiser_gene_pheno_score": score, "ACMG_class": cls,
            "OMIM_morbid": morbid}


class SVReviewTests(unittest.TestCase):
    def test_class_first_and_one_rank_per_multigene_event(self):
        master = [sv("a"), sv("b"), sv("c")]
        raw = [
            annotation("a", "full", "OPA1;OTHER", "0.95", "4"),
            annotation("a", "split", "OPA1", "0.95"),
            annotation("a", "split", "OTHER", "-1.0"),
            annotation("b", "full", "X", "0.10", "5"),
            annotation("b", "split", "X", "0.10"),
            annotation("c", "full", "Y", "0.99", "4"),
            annotation("c", "split", "Y", "0.99"),
        ]
        rows = rank_events(master, raw)
        by_pair = {(r["SV_ID"], r["GENE"]): r for r in rows}
        self.assertEqual(by_pair["b", "X"]["SV_RANK"], 1)
        self.assertEqual(by_pair["c", "Y"]["SV_RANK"], 2)
        self.assertEqual(by_pair["a", "OPA1"]["SV_RANK"], 3)
        self.assertEqual(by_pair["a", "OTHER"]["SV_RANK"], 3)
        self.assertEqual(by_pair["a", "OTHER"]["EXOMISER_HPO_SCORE"], ".")
        self.assertEqual(by_pair["a", "OTHER"]["PRIORITY_GENES"], "OPA1")
        self.assertTrue(all(r["SV_RANK_CATEGORY"] == CLASSIFIED for r in rows))

    def test_inversion_spanning_gene_is_not_direct_disruption(self):
        master = [sv("span", "INV"), sv("direct", "INV"), sv("missing", "INS")]
        raw = [
            annotation("span", "full", "OPA1", "0.99", "5", kind="INV"),
            annotation("span", "split", "OPA1", "0.99", kind="INV",
                       tx_start=120, tx_end=180),
            annotation("direct", "full", "B", "0.40", ".", kind="INV"),
            annotation("direct", "split", "B", "0.40", kind="INV",
                       tx_start=90, tx_end=150),
        ]
        rows = {r["SV_ID"]: r for r in rank_events(master, raw)}
        self.assertEqual(rows["direct"]["SV_RANK"], 1)
        self.assertEqual(rows["span"]["SV_RANK"], 2)
        self.assertEqual(rows["span"]["SV_GENE_RELATIONSHIP"], "INVERSION_SPANS_INTACT_GENE")
        self.assertEqual(rows["span"]["ACMG_CLASS"], ".")
        self.assertEqual(rows["span"]["SV_RANK_CATEGORY"], UNCLASSIFIED)
        self.assertEqual(rows["missing"]["GENE"], ".")
        self.assertEqual(rows["missing"]["ANNOTSV_MATCH"], "NO_MATCH")

    def test_proximity_does_not_override_intact_inversion_span(self):
        raw = [annotation("span","split","A","0.9",kind="INV",tx_start=120,tx_end=180)]
        row = rank_events([sv("span","INV")],raw,10000)[0]
        self.assertEqual(row["SV_GENE_RELATIONSHIP"],"INVERSION_SPANS_INTACT_GENE")

    def test_cross_chromosome_breakend_is_not_an_interval(self):
        import json
        from sv_gene_relationship import classify_gene_relationship
        row = dict(sv("b","BND"),CHR2="chr2",POS2="1000000",
                   gene_rows=json.dumps([annotation("b","split","A",tx_start=100000,tx_end=101000)]))
        rel, _ = classify_gene_relationship(row,"A","gene_rows",10000)
        self.assertEqual(rel,"BREAKPOINT_RELATIONSHIP_UNRESOLVED")
        row["CHR2"] = "."
        row["POS2"] = "100500"
        rel, _ = classify_gene_relationship(row,"A","gene_rows",10000)
        self.assertEqual(rel,"BREAKPOINT_RELATIONSHIP_UNRESOLVED")

    def test_zero_is_valid_and_missing_does_not_inherit_full_score(self):
        raw = [
            annotation("a", "full", "OPA1;B", "0.9", "3"),
            annotation("a", "split", "OPA1", "0.0"),
            annotation("a", "split", "B", "-1.0"),
        ]
        rows = {r["GENE"]: r for r in rank_events([sv("a")], raw)}
        self.assertEqual(rows["OPA1"]["EXOMISER_HPO_SCORE"], 0)
        self.assertEqual(rows["B"]["EXOMISER_HPO_SCORE"], ".")
        self.assertEqual(rows["B"]["PRIORITY_GENES"], "OPA1")

    def test_duplicate_coordinates_do_not_donate_scores(self):
        row = annotation("other", "split", "OPA1", "0.99")
        row["ID"] = "."
        rows = rank_events([sv("a"), sv("b")], [row])
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r["ANNOTSV_MATCH"] == "AMBIGUOUS_COORDINATE"
                            and r["GENE"] == "." for r in rows))
        row["ID"] = "other"
        rows = rank_events([sv("a")], [row])
        self.assertEqual(rows[0]["ANNOTSV_MATCH"], "NO_MATCH")

    def test_conflicting_full_class_and_gene_scores_remain_unknown(self):
        raw = [
            annotation("a", "full", "A", "0.9", "4"),
            annotation("a", "full", "A", "0.9", "5"),
            annotation("a", "split", "A", "0.8"),
            annotation("a", "split", "A", "0.9"),
        ]
        row = rank_events([sv("a")], raw)[0]
        self.assertEqual(row["ACMG_STATUS"], "CONFLICTING_FULL_CLASSES")
        self.assertEqual(row["EXOMISER_HPO_STATUS"], "CONFLICTING_GENE_SCORES")
        self.assertEqual(row["SV_RANK_CATEGORY"], UNCLASSIFIED)

    def test_query_provenance_separates_reference_terms(self):
        import json
        import tempfile
        from rank_sv import phenotype_query_provenance
        with tempfile.TemporaryDirectory() as folder:
            context = Path(folder)/"context.json"
            terms = ["HP:0000648","HP:0007663"]
            context.write_text(json.dumps({"sample_id":"P","hpo_scoring_terms":terms,
                "hpo_present":[terms[0]],"hpo_scoring_term_sources":{
                    terms[0]:"PATIENT_OBSERVED",terms[1]:"SHARED_HON_REFERENCE"}}))
            self.assertEqual(phenotype_query_provenance(terms,"P",context),
                             ({terms[0]},"PATIENT_OBSERVED;SHARED_HON_REFERENCE"))
            with self.assertRaisesRegex(ValueError,"disagree"):
                phenotype_query_provenance(terms[:1],"P",context)
            self.assertEqual(phenotype_query_provenance(terms,"P"),(set(),"QUERY_PROVENANCE_UNAVAILABLE"))

    def test_tied_events_share_rank(self):
        raw = [annotation("a", "full", "A", "0.8", "3"),
               annotation("a", "split", "A", "0.8"),
               annotation("b", "full", "B", "0.8", "3"),
               annotation("b", "split", "B", "0.8")]
        rows = rank_events([sv("a"), sv("b")], raw)
        self.assertEqual([r["SV_RANK"] for r in rows], [1, 1])
        self.assertEqual([r["SV_RANK_TIE_COUNT"] for r in rows], [2, 2])

    def test_equal_ranks_across_categories_are_not_ties(self):
        raw = [annotation("a", "full", "A", "0.8", "3"),
               annotation("a", "split", "A", "0.8"),
               annotation("b", "split", "B", "0.8", kind="INV", tx_start=90, tx_end=150)]
        rows = rank_events([sv("a"), sv("b", "INV")], raw)
        self.assertEqual([r["SV_RANK"] for r in rows], [1, 1])
        self.assertEqual([r["SV_RANK_CATEGORY"] for r in rows], [CLASSIFIED, UNCLASSIFIED])
        self.assertEqual([r["SV_RANK_TIE_COUNT"] for r in rows], [1, 1])


if __name__ == "__main__":
    unittest.main()
