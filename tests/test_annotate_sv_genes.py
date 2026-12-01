"""The annotation stage must keep evidence and never generate a custom rank."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from annotate_sv_genes import classify_size


class AnnotationTests(unittest.TestCase):
    def test_insertion_length_is_not_reference_span(self):
        category, _ = classify_size("INS", None, "chr1", "chr1", 100, 101)
        self.assertEqual(category, "SIZE_UNKNOWN")

    def test_annotation_keeps_rows_and_removes_old_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "input.tsv"
            result = Path(tmp) / "output.tsv"
            source.write_text(
                "SV_ID\tGENES\tSVTYPE\tCHROM\tSTART\tEND\tSVLEN\t"
                "SV_GENE_RELATIONSHIP\tGENCC_MOI\tEVENT_RANK_GLOBAL\n"
                "s1\tA\tDEL\tchr1\t100\t200\t-100\t"
                "PARTIAL_GENE_OVERLAP\tAutosomal recessive\t1\n"
                "s1\tB\tDEL\tchr1\t100\t200\t-100\t"
                "WHOLE_GENE_DOSAGE_CONTEXT\t.\t2\n"
                "s2\t.\tDEL\tchr1\t300\t400\t-100\t.\t.\t3\n"
            )
            subprocess.run(
                [sys.executable, str(ROOT / "scripts/annotate_sv_genes.py"),
                 "--input", str(source), "--output", str(result), "--compact-output"],
                check=True, capture_output=True, text=True,
            )
            with result.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([(r["SV_ID"], r["GENES"]) for r in rows],
                             [("s1", "A"), ("s1", "B"), ("s2", ".")])
            self.assertEqual(rows[0]["GENE_MOI_SET"], "AR")
            self.assertEqual(rows[0]["SV_GENE_RELATIONSHIP"], "PARTIAL_GENE_OVERLAP")
            self.assertNotIn("EVENT_RANK_GLOBAL", rows[0])
            self.assertNotIn("GENE_RELEVANCE_DISPLAY_SCORE", rows[0])


if __name__ == "__main__":
    unittest.main()
