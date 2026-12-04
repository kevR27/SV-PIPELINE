"""Auto-discovery of coordinate-sorted and indexed SRS patient BAMs."""
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from discover_srs_samples import discover_srs_samples


class SrsSampleDiscoveryTests(unittest.TestCase):
    def make_bam(self, base, name, alternate_index=False):
        folder = base / name
        folder.mkdir(parents=True, exist_ok=True)
        bam = folder / f"{name}.bam"
        bam.write_bytes(b"synthetic path only")
        idx = bam.with_suffix(".bai") if alternate_index else Path(str(bam) + ".bai")
        idx.write_bytes(b"synthetic index only")
        return str(bam)

    def test_numeric_sample_folders_resolve_without_per_sample_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            a = self.make_bam(root, "7009")
            b = self.make_bam(root, "7444", alternate_index=True)
            self.make_bam(root, "HG002")
            (root / "RESULTS" / "13048").mkdir(parents=True)
            self.assertEqual(
                discover_srs_samples(root),
                {"7009": a, "7444": b},
            )

    def test_numeric_suffix_samples_are_discovered(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bam = self.make_bam(root, "1000-1")
            self.make_bam(root, "HG002")
            self.make_bam(root, "1000-control")
            self.assertEqual(discover_srs_samples(root), {"1000-1": bam})
            self.assertEqual(discover_srs_samples(root, sample_ids=["1000-1"]), {"1000-1": bam})

    def test_excluded_low_quality_samples_are_not_scheduled(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = self.make_bam(root, "7009")
            self.make_bam(root, "7511")
            self.assertEqual(
                discover_srs_samples(root, ["7511"]), {"7009": first}
            )

    def test_index_required(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = root / "7383"
            folder.mkdir()
            (folder / "7383.bam").write_bytes(b"bam")
            with self.assertRaisesRegex(ValueError, "no index"):
                discover_srs_samples(root)

    def test_missing_root_is_explicit_error(self):
        with self.assertRaisesRegex(ValueError, "does not exist"):
            discover_srs_samples("/definitely/not/real/srs/bams")

    def test_srs_snakefile_uses_shared_discovery(self):
        snakefile = (
            ROOT / "snakemake_pipelines/srs_wgs_pipeline/Snakefile_SRS_WGS"
        ).read_text(encoding="utf-8")
        self.assertIn("discover_srs_samples", snakefile)
        self.assertIn("input_root", snakefile)
        self.assertIn("BAMS = discover_srs_samples", snakefile)


if __name__ == "__main__":
    unittest.main()
