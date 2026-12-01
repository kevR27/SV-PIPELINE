"""Monarch annotation-only regressions: no arbitrary HGNC alias selection."""
import sys
from pathlib import Path
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from monarch_human_gene_phenotypes import (
    annotate_ranked_rows, collect_associations, summarize_associations,
)


class MonarchAnnotationTests(unittest.TestCase):
    def test_exact_symbol_alias_collisions_and_unknown_associations(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            nodes, edges = root / "nodes.tsv", root / "edges.tsv"
            nodes.write_text("id\tname\tsymbol\tsynonym\n"
                             "HGNC:1\tOPA1\tOPA1\tOLD|AMB\n"
                             "HGNC:2\tOTHER\tOTHER\tOPA1|AMB\n"
                             "HGNC:3\tNOEDGE\tNOEDGE\t\n"
                             "HP:0000648\tOptic atrophy\t\t\n"
                             "HP:0001250\tSeizure\t\t\n")
            category = "biolink:GeneToPhenotypicFeatureAssociation"
            edges.write_text("subject\tobject\tcategory\tpredicate\tprimary_knowledge_source\tnegated\n"
                             f"HGNC:1\tHP:0000648\t{category}\tbiolink:has_phenotype\tinfores:hpo\tfalse\n"
                             f"HGNC:1\tHP:0001250\t{category}\tbiolink:has_phenotype\tinfores:hpo\ttrue\n"
                             f"HGNC:2\tHP:0001250\t{category}\tbiolink:has_phenotype\tinfores:hpo\tfalse\n")
            rows = collect_associations(
                ["OPA1", "OLD", "AMB", "NOEDGE", "UNKNOWN"],
                {"HP:0000648": {"role": "CORE_OCULAR_HON"}}, nodes, edges)
            summary = summarize_associations(rows, ["HP:0000648"])
            self.assertEqual(summary["OPA1"]["MONARCH_HGNC_ID"], "HGNC:1")
            self.assertEqual(summary["OPA1"]["MONARCH_GENE_MAPPING_METHOD"], "EXACT_SYMBOL")
            self.assertEqual(summary["OLD"]["MONARCH_GENE_MAPPING_METHOD"], "UNIQUE_SYNONYM")
            self.assertEqual(summary["OPA1"]["MONARCH_HPO_IDS"], "HP:0000648")
            self.assertEqual(summary["OLD"]["MONARCH_CORE_HON_HPO_IDS"], "HP:0000648")
            self.assertEqual(summary["AMB"]["MONARCH_HUMAN_HPO_STATUS"], "AMBIGUOUS_HGNC_MAPPING")
            self.assertEqual(summary["NOEDGE"]["MONARCH_HUMAN_HPO_STATUS"], "NO_HPO_ASSOCIATION")
            self.assertEqual(summary["UNKNOWN"]["MONARCH_OPTIC_ATROPHY_ASSOCIATION"], "NOT_EVALUABLE")
            ranked = [{"GENE": "NOEDGE", "SV_REVIEW_RANK": 1},
                      {"GENE": "OPA1", "SV_REVIEW_RANK": 2},
                      {"GENE": ".", "SV_REVIEW_RANK": 3}]
            annotate_ranked_rows(ranked, summary)
            self.assertEqual([r["SV_REVIEW_RANK"] for r in ranked], [1, 2, 3])
            self.assertEqual(ranked[2]["MONARCH_HUMAN_HPO_STATUS"], "NO_GENE")


if __name__ == "__main__":
    unittest.main()
