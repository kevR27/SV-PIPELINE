"""Check that methylation and XCI select only confirmed female samples."""
import sys
import tempfile
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from female_samples import female_samples, sample_pattern
import re


class FemaleSampleTests(unittest.TestCase):
    def test_private_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "patients.tsv"
            path.write_text("sample_id\tsex\nA\tFEMALE\nB\tMALE\nC\tUNKNOWN_SEX\n")
            config = {"patient_profiles_tsv": str(path)}
            self.assertEqual(female_samples(config, ["A", "B", "C", "D"]), ["A"])
            config["female_samples"] = ["B"]
            with self.assertRaises(ValueError):
                female_samples(config, ["A", "B"])

    def test_manual_confirmation_and_empty_list(self):
        self.assertEqual(female_samples({}, ["A", "B"]), [])
        self.assertEqual(female_samples({"female_samples": ["A"]}, ["A", "B"]), ["A"])
        self.assertIsNone(re.fullmatch(sample_pattern([]), "A"))
        self.assertIsNone(re.fullmatch(sample_pattern(["A"]), "B"))
