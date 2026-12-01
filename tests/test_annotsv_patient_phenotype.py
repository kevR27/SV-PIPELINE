"""Synthetic tests for the native AnnotSV phenotype migration gate."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from annotsv_patient_phenotype import positive_hpo, phenotype_score, validate_annotation


class AnnotSVPhenotypeTests(unittest.TestCase):
    def test_exact_positive_packet_terms(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "p.json"
            path.write_text(json.dumps({"id": "P", "subject": {"id": "P"},
                "phenotypicFeatures": [
                    {"type": {"id": "HP:0000648"}},
                    {"type": {"id": "HP:0000648"}},
                    {"type": {"id": "HP:0001250"}, "excluded": True},
                    {"type": {"id": "HP:0000505"}, "negated": True}]}))
            self.assertEqual(positive_hpo(path, "P"), ["HP:0000648"])
            with self.assertRaisesRegex(ValueError, "different sample"):
                positive_hpo(path, "Q")

    def test_missing_is_not_zero(self):
        for value in ("-1.0", ".", "", "NaN", "inf", "1.1", "garbage"):
            self.assertIsNone(phenotype_score(value))
        self.assertEqual(phenotype_score("0"), 0.0)
        self.assertEqual(phenotype_score("0.8"), 0.8)

    def test_full_row_cannot_validate_gene_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "annot.tsv"
            header = "Annotation_mode\tGene_name\tExomiser_gene_pheno_score\n"
            path.write_text(header + "full\tOPA1;OTHER\t0.99\nsplit\tOPA1\t-1.0\n")
            with self.assertRaisesRegex(ValueError, "missing/invalid"):
                validate_annotation(path)
            path.write_text(header + "split\tOPA1\t0\n")
            with self.assertRaisesRegex(ValueError, "zero"):
                validate_annotation(path)
            path.write_text(header + "full\tOPA1;OTHER\t0.99\nsplit\tOPA1\t0.9\nsplit\tOTHER\t0\nsplit\tX\t-1.0\n")
            self.assertEqual(validate_annotation(path), (3, 2, 1))

    def test_missing_column_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "annot.tsv"
            path.write_text("Annotation_mode\tGene_name\nsplit\tOPA1\n")
            with self.assertRaisesRegex(ValueError, "required columns"):
                validate_annotation(path)


if __name__ == "__main__":
    unittest.main()
