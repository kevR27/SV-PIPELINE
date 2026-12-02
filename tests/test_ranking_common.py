#!/usr/bin/env python3
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from sv_biology import inferred_effect_class, mechanism_inheritance_summary, summarize_gencc, population_summary


class TestRankingCommon(unittest.TestCase):
    def test_partial_duplication_is_possible_disruption_not_pure_copy_gain(self):
        self.assertEqual(
            inferred_effect_class("DUP", "PARTIAL_GENE_OVERLAP"),
            "DISRUPTION_OR_LOF",
        )
        self.assertEqual(
            inferred_effect_class("DUP", "BREAKPOINT_WITHIN_TRANSCRIPT"),
            "DISRUPTION_OR_LOF",
        )
        self.assertEqual(
            inferred_effect_class("DUP", "WHOLE_GENE_DOSAGE_CONTEXT"),
            "COPY_GAIN",
        )

    def test_partial_duplication_can_match_dominant_lof_model(self):
        result = mechanism_inheritance_summary(
            {
                "GENE": "TEST",
                "CHROM": "chr1",
                "SVTYPE": "DUP",
                "SV_GENE_RELATIONSHIP": "PARTIAL_GENE_OVERLAP",
                "GENCC_MOI": "Autosomal dominant",
                "OMIM_INHERITANCE": ".",
                "ALLELE_GENOTYPE": "HET",
                "CLINGEN_HI": ".",
                "CLINGEN_TS": ".",
            }
        )
        self.assertEqual(result["effect_class"], "DISRUPTION_OR_LOF")
        self.assertEqual(
            result["category"],
            "SUPPORTED_DISEASE_MECHANISM",
        )

    def test_curated_disease_evidence_is_categorical(self):
        result = summarize_gencc(["Animal Model Only"], False)
        self.assertEqual(result["best"], "ANIMAL MODEL ONLY")
        self.assertNotIn("score", result)
        self.assertEqual(summarize_gencc([], False)["best"], "NO_CURATED_EVIDENCE")
        self.assertEqual(summarize_gencc(["Strong", "Refuted"], False)["conflict"], "YES")

    def test_missing_frequency_is_not_zero(self):
        self.assertEqual(population_summary({})["max_af"], ".")
        self.assertEqual(population_summary({"GNOMAD_SV_AF": "0"})["max_af"], 0)

if __name__ == "__main__":
    unittest.main()
