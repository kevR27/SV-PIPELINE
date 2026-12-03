"""Population evidence must agree between annotation and review."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from sv_biology import population_summary
from sv_review import population_af, population_observations


class TestPopulationGeneEffect(unittest.TestCase):
    def test_measured_zero_is_not_missing(self):
        row = {"NEEDLR_AF": "0", "POPULATION_STATUS": "RARE"}
        self.assertEqual(population_summary(row)["max_af"], 0)
        self.assertEqual(population_af(row, 0.01)[0], 0)

    def test_no_match_is_unknown(self):
        row = {"NEEDLR_AF": "0", "POPULATION_STATUS": "NO_POPULATION_MATCH"}
        self.assertEqual(population_summary(row)["max_af"], ".")
        self.assertEqual(population_af(row, 0.01)[1], "AF_UNKNOWN")

    def test_benign_region_is_not_allele_frequency(self):
        row = {"ANNOTSV_BENIGN_AFMAX": "0.15", "GNOMAD_SV_OVERLAP": "YES"}
        self.assertEqual(population_summary(row)["max_af"], ".")
        self.assertEqual(population_af(row, 0.01)[1], "AF_UNKNOWN")

    def test_exact_gnomad_frequency_contributes(self):
        row = {"GNOMAD_SV_EXACT_MATCH": "YES", "GNOMAD_SV_AF": "0.0005"}
        self.assertEqual(population_summary(row)["max_af"], 0.0005)
        self.assertEqual(population_af(row, 0.01)[0], 0.0005)

    def test_frequency_conflict_is_preserved(self):
        row = {"NEEDLR_AF": "0.2", "GNOMAD_SV_EXACT_MATCH": "YES",
               "GNOMAD_SV_AF": "0.0001"}
        self.assertEqual(population_summary(row)["conflict"], "YES")
        self.assertEqual(population_af(row, 0.01)[1], "MEASURED_ABOVE_CUTOFF")

    def test_invalid_frequency_does_not_contribute(self):
        row = {"NEEDLR_AF": "1.5", "GNOMAD_SV_EXACT_MATCH": "NO",
               "GNOMAD_SV_AF": "0.2"}
        self.assertEqual(population_summary(row)["max_af"], ".")
        self.assertEqual(population_af(row, 0.01)[1], "INVALID_AF_REVIEW")
        self.assertEqual(population_observations(row)[0], [])


if __name__ == "__main__":
    unittest.main()
