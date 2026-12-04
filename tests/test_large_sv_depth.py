#!/usr/bin/env python3
import sys
import csv
import tempfile
import subprocess
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from summarize_large_sv_depth import choose_plot_bin


class TestLargeSVDepthBins(unittest.TestCase):
    def test_unavailable_depth_is_retained_and_alias_is_recognized(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            (d/"sv.tsv").write_text("SV_ID\tGENE\tCHROM\tSTART\tEND\tSVTYPE\tSVLEN\na\tA\tchr1\t100000\t200000\tDEL\t0\nb\tB\tchr2\t100000\t200000\tDUP\t100000\n")
            (d/"depth.bed").write_text("1\t0\t100000\t20\n1\t100000\t200000\t10\n1\t200000\t300000\t20\n")
            subprocess.run([sys.executable,str(Path(__file__).resolve().parents[1]/"scripts/summarize_large_sv_depth.py"),"--candidates",str(d/"sv.tsv"),"--coverage",str(d/"depth.bed"),"--summary-output",str(d/"summary.tsv"),"--bins-output",str(d/"bins.tsv")],check=True,capture_output=True,text=True)
            with (d/"summary.tsv").open() as f:
                rows={r["SV_ID"]:r for r in csv.DictReader(f,delimiter="\t")}
            self.assertEqual(rows["a"]["DEPTH_PATTERN"],"NOT_EVALUABLE")
            self.assertEqual(rows["a"]["DEPTH_QUALITY"],"INSUFFICIENT_INTERIOR_BINS")
            self.assertEqual(rows["b"]["DEPTH_PATTERN"],"NOT_EVALUABLE")

    def test_supported_loss_requires_interior_and_both_flanks(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "sv.tsv").write_text("SV_ID\tGENE\tCHROM\tSTART\tEND\tSVTYPE\tSVLEN\na\tA\tchr1\t100000\t200000\tDEL\t100000\n")
            bins = [
                f"1\t{start}\t{start+10000}\t{10 if 100000 <= start < 200000 else 20}\n"
                for start in range(0, 300000, 10000)
            ]
            (d / "depth.bed").write_text("".join(bins))
            subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / "scripts/summarize_large_sv_depth.py"),
                            "--candidates", str(d / "sv.tsv"), "--coverage", str(d / "depth.bed"),
                            "--summary-output", str(d / "summary.tsv"), "--bins-output", str(d / "bins.tsv")],
                           check=True, capture_output=True, text=True)
            with (d / "summary.tsv").open() as f:
                row = next(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(row["DEPTH_PATTERN"], "CONSISTENT_WITH_LOSS")
            self.assertEqual(row["DEPTH_QUALITY"], "ENOUGH_VALID_BINS")

    def test_adaptive_plot_bins(self):
        # These intentionally coarse display bins smooth local mosdepth peaks.
        # The underlying coverage calculation still uses the original 10 kb
        # windows, so no read-depth information is discarded from the table.
        self.assertEqual(choose_plot_bin(500_000), 100_000)
        self.assertEqual(choose_plot_bin(2_000_000), 250_000)
        self.assertEqual(choose_plot_bin(20_000_000), 500_000)
        self.assertEqual(choose_plot_bin(80_000_000), 1_000_000)


if __name__ == "__main__":
    unittest.main()
