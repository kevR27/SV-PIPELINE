"""Regression tests for the shared HPO seed path configuration."""
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from sv_evidence_common import hon_hpo_seed_path


class HpoSeedPathTests(unittest.TestCase):
    def test_one_explicit_seed_path_and_older_configs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "different_hon_profile.tsv"
            expected = str(path.resolve())
            self.assertEqual(hon_hpo_seed_path({"hon_hpo_seed_terms": str(path)}, ROOT), expected)
            self.assertEqual(hon_hpo_seed_path({"discovery_hpo_file": str(path)}, ROOT), expected)
            self.assertEqual(hon_hpo_seed_path({"hon_hpo_seed_terms": str(path), "discovery_hpo_file": str(path)}, ROOT), expected)
        self.assertEqual(hon_hpo_seed_path({}, ROOT), str(ROOT / "reference/hon_hpo_seed_terms.tsv"))

    def test_conflicting_or_invalid_seed_paths_stop_before_scoring(self):
        with self.assertRaisesRegex(ValueError, "different files"):
            hon_hpo_seed_path({"hon_hpo_seed_terms": "a.tsv", "discovery_hpo_file": "b.tsv"}, ROOT)
        for raw in ["", " ", True, ["a.tsv"]]:
            with self.subTest(raw=raw), self.assertRaisesRegex(ValueError, "nonempty path"):
                hon_hpo_seed_path({"hon_hpo_seed_terms": raw}, ROOT)

