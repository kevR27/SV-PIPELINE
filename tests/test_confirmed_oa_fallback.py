"""Confirmed optic-atrophy fallback is opt-in and auditably distinct from observed HPO."""
import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from prepare_patient_profiles import load_profile, make_profile, main


class ConfirmedOaFallbackTests(unittest.TestCase):
    def test_missing_hpo_requires_explicit_opt_in(self):
        with self.assertRaisesRegex(ValueError, "no confirmed HPO terms"):
            make_profile({"hpo_present": "", "hpo_absent": ""}, "P001", {})

    def test_no_row_requires_opt_in(self):
        with tempfile.TemporaryDirectory() as directory:
            table = Path(directory) / "patients.tsv"
            table.write_text("sample_id\thpo_present\thpo_absent\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Expected exactly one clinical row"):
                load_profile(table, "P001")
            self.assertEqual(load_profile(table, "P001", allow_missing=True)["sample_id"], "P001")

    def test_default_is_only_oa_and_provenance_is_not_patient_observed(self):
        packet, context = make_profile(
            {"hpo_present": "", "hpo_absent": ""}, "P001", {},
            hon_seed_terms=["HP:0000648", "HP:0007663"],
            confirmed_oa_fallback=True,
        )
        self.assertEqual([x["type"]["id"] for x in packet["phenotypicFeatures"]], ["HP:0000648"])
        self.assertEqual(context["hpo_present"], [])
        self.assertEqual(context["hpo_scoring_terms"], ["HP:0000648"])
        self.assertTrue(context["hpo_confirmed_oa_fallback_applied"])
        self.assertEqual(
            context["hpo_scoring_term_sources"]["HP:0000648"],
            "CONFIRMED_OA_COHORT_FALLBACK",
        )
        self.assertEqual(context["hpo_hon_reference_added"], [])

    def test_observed_terms_take_precedence(self):
        packet, context = make_profile(
            {"hpo_present": "HP:0001250", "hpo_absent": ""}, "P001", {},
            hon_seed_terms=["HP:0000648", "HP:0007663"],
            confirmed_oa_fallback=True,
        )
        self.assertEqual([x["type"]["id"] for x in packet["phenotypicFeatures"]], ["HP:0001250"])
        self.assertFalse(context["hpo_confirmed_oa_fallback_applied"])

    def test_explicitly_absent_oa_rejects_default(self):
        with self.assertRaisesRegex(ValueError, "explicitly absent"):
            make_profile({"hpo_present": "", "hpo_absent": "HP:0000648"}, "P001", {},
                         confirmed_oa_fallback=True)

    def test_end_to_end_same_terms_for_genomiser_hpo_and_allele_context(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            clinical = root / "patients.tsv"
            seeds = root / "seeds.tsv"
            packet_file = root / "phenopacket.json"
            hpo_file = root / "patient_hpo.tsv"
            context_file = root / "context.json"
            allele_file = root / "allele_context.tsv"
            clinical.write_text("sample_id\thpo_present\thpo_absent\n", encoding="utf-8")
            seeds.write_text(
                "hpo_id\thpo_label\thon_seed_role\n"
                "HP:0000648\tOptic atrophy\tCORE_OCULAR_HON\n"
                "HP:0007663\tReduced visual acuity\tCORE_OCULAR_HON\n",
                encoding="utf-8",
            )
            argv = [
                "prepare_patient_profiles.py",
                "--profiles", str(clinical), "--sample", "P001",
                "--hpo-seeds", str(seeds), "--confirmed-oa-fallback",
                "--include-shared-hon-seeds",
                "--phenopacket", str(packet_file), "--hpo-output", str(hpo_file),
                "--clinical-output", str(context_file),
                "--allele-context-output", str(allele_file),
            ]
            with patch.object(sys, "argv", argv):
                main()
            packet = json.loads(packet_file.read_text(encoding="utf-8"))
            context = json.loads(context_file.read_text(encoding="utf-8"))
            with hpo_file.open() as handle:
                hpo_rows = list(csv.DictReader(handle, delimiter="\t"))
            with allele_file.open() as handle:
                allele_rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([f["type"]["id"] for f in packet["phenotypicFeatures"]], ["HP:0000648"])
            self.assertEqual([f["hpo_id"] for f in hpo_rows], ["HP:0000648"])
            self.assertEqual(allele_rows[0]["hpo_present"], "HP:0000648")
            self.assertEqual(allele_rows[0]["source"], "explicit_confirmed_oa_cohort_fallback")
            self.assertEqual(context["hpo_present"], [])
            self.assertTrue(context["hpo_confirmed_oa_fallback_applied"])

    def test_missing_entire_clinical_table_can_fallback(self):
        missing = "/this/path/does/not/exist/patients.tsv"
        with self.assertRaisesRegex(ValueError, "unavailable"):
            load_profile(missing, "P001")
        row = load_profile(missing, "P001", allow_missing=True)
        packet, context = make_profile(
            row, "P001", {}, confirmed_oa_fallback=True
        )
        self.assertEqual(
            [x["type"]["id"] for x in packet["phenotypicFeatures"]],
            ["HP:0000648"],
        )
        self.assertTrue(context["hpo_confirmed_oa_fallback_applied"])

    def test_missing_profile_path_not_allowed_without_cohort(self):
        with self.assertRaisesRegex(ValueError, "unavailable"):
            load_profile(None, "CONTROL", allow_missing=False)

    def test_scope_and_controls_in_shared_rule(self):
        shared = (ROOT / "snakemake_pipelines/common/patient_profiles.smk").read_text(
            encoding="utf-8"
        )
        self.assertIn("confirmed_optic_atrophy_cohort", shared)
        self.assertIn("HG002", shared)
        self.assertNotIn("confirmed_optic_atrophy_fallback_samples", shared)
        self.assertIn("--confirmed-oa-fallback", shared)


if __name__ == "__main__":
    unittest.main()
