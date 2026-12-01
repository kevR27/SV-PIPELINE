"""Mitochondrial gene evidence, not a separate rank."""
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from mt_genes import add_mt_genes, mt_relationship


class MtGeneTests(unittest.TestCase):
    def test_remote_breakpoint_chromosome(self):
        row = {"CHROM": "chrM", "START": "100", "CHR2": "chr1",
               "POS2": "3500", "SVTYPE": "BND"}
        self.assertIsNone(mt_relationship(row, 3306, 4262))
        row = {"CHROM": "chr1", "START": "100", "CHR2": "chrM",
               "POS2": "3500", "SVTYPE": "BND"}
        self.assertEqual(mt_relationship(row, 3306, 4262), "BREAKPOINT_WITHIN_TRANSCRIPT")

    def test_missing_gene_added_without_borrowed_score(self):
        with tempfile.TemporaryDirectory() as tmp:
            bed = Path(tmp) / "genes.bed"
            panel = Path(tmp) / "panel.txt"
            bed.write_text("chrM\t3306\t4262\tMT-ND1\nchrM\t4262\t4331\tMT-TI\n")
            panel.write_text("MT-ND1\n")
            rows = [{"SV_ID": "s1", "GENE": "MT-ND1", "CHROM": "chrM",
                     "START": "3307", "END": "4331", "SVTYPE": "DEL",
                     "SV_RANK": "2", "EXOMISER_HPO_SCORE": "0.9",
                     "NEEDLR_AF": "0.001", "CALLER_READ_SUPPORT": "Sniffles2:8",
                     "VEP_CONSEQUENCES": "transcript_ablation"}]
            add_mt_genes(rows, bed, panel)
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[1]["GENE"], "MT-TI")
            self.assertEqual(rows[1]["MTDNA_GENE_CLASS"], "MTDNA_TRNA")
            self.assertEqual(rows[1]["SV_RANK"], "2")
            self.assertNotIn("EXOMISER_HPO_SCORE", rows[1])
            self.assertNotIn("VEP_CONSEQUENCES", rows[1])
            self.assertEqual(rows[1]["NEEDLR_AF"], "0.001")
            self.assertEqual(rows[1]["CALLER_READ_SUPPORT"], "Sniffles2:8")


if __name__ == "__main__":
    unittest.main()
