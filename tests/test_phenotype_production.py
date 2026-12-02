import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from annotsv_hpo import validate_annotation

class ProductionPhenotypeTests(unittest.TestCase):
    def test_control_and_patient_are_different(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "scores.tsv"
            p.write_text("Annotation_mode\tGene_name\tExomiser_gene_pheno_score\nsplit\tOPA1\t0\nsplit\tOTHER\t0.8\n")
            self.assertEqual(validate_annotation(p, production=True), (2, 2, 1))
            with self.assertRaisesRegex(ValueError, "positive-control gene"):
                validate_annotation(p, expected_gene="OPA1")
            self.assertEqual(validate_annotation(p, expected_gene="OTHER"), (2, 2, 1))
            p.write_text("Annotation_mode\tGene_name\tExomiser_gene_pheno_score\nsplit\tOPA1\t0\n")
            self.assertEqual(validate_annotation(p, production=True), (1, 1, 0))

if __name__ == "__main__":
    unittest.main()
