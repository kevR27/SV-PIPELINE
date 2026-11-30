"""Master interpretation workbook: complete rows, one score, manual-note safety."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from build_master_interpretation import build


class MasterInterpretationTests(unittest.TestCase):
    def make_clinical(self, root, sample="11446"):
        path = root / sample / "gene_discovery" / "final" / f"{sample}_clinical_candidates.ranked.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        headers = [
            "CLINICAL_REVIEW_RANK", "SV_ID", "GENE", "SVTYPE", "CHROM",
            "START", "END", "CLINICAL_CNV_CLASS",
            "GENE_RELEVANCE_DISPLAY_SCORE", "FINAL_GENE_RELEVANCE_DISPLAY_SCORE",
            "GENOMISER_GENE_SCORE", "GENOMISER_GENE_RANK",
            "ACMG_CNV_SCORE", "CLINICAL_REVIEW_FLAGS",
        ]
        rows = [
            ["1", "sv123", "OPA1", "DEL", "chr3", "100", "200", "VUS",
             "0.37", "0.82", "0.56", "3", "0.5", "REVIEW"],
            ["2", "sv123", "GENE2", "DEL", "chr3", "100", "200", "VUS",
             "0.25", "0.53", "0.42", "7", "0.5", "."],
            ["3", "sv987", "GENE3", "INV", "chr1", "1000", "3000",
             "NOT_APPLICABLE_NON_CNV", "0.2", "0.2", "0.71", "13", ".", "."],
        ]
        with path.open("w") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(headers)
            writer.writerows(rows)
        return path

    def test_srs_preserves_all_and_separates_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = self.make_clinical(Path(tmp))
            out = Path(tmp) / "11446/interpretation/11446.master_interpretation.xlsx"
            build(src, "11446", "srs", out)
            wb = load_workbook(out, read_only=True)
            self.assertEqual(wb.sheetnames,
                             ["Review", "Evidence", "Sample_QC", "Sources", "Read_me"])
            reviews = list(wb["Review"].values)
            self.assertEqual(len(reviews), 4)
            self.assertEqual(reviews[1][reviews[0].index("SV_ID")], "sv123")
            self.assertEqual(reviews[2][reviews[0].index("GENE")], "GENE2")
            ev = list(wb["Evidence"].values)
            self.assertEqual(ev[1][ev[0].index("CUSTOM_GENE_SCORE")], 0.82)
            self.assertEqual(ev[1][ev[0].index("GENOMISER_GENE_SCORE")], 0.56)
            self.assertEqual(ev[3][ev[0].index("ANNOTSV_CNV_SCORE")], ".")
            self.assertNotIn("GENE_RELEVANCE_DISPLAY_SCORE", ev[0])
            wb.close()

    def test_notes_preserved_by_key_and_retired_not_deleted(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = self.make_clinical(Path(tmp))
            out = Path(tmp) / "11446/interpretation/11446.master_interpretation.xlsx"
            build(src, "11446", "lrs", out)
            wb = load_workbook(out)
            review = wb["Review"]
            headers = [x.value for x in review[1]]
            review.cell(2, headers.index("REVIEW_DECISION") + 1).value = "Validate"
            review.cell(2, headers.index("NEXT_CHECK") + 1).value = "PCR"
            wb.save(out)
            wb.close()
            build(src, "11446", "lrs", out)
            wb = load_workbook(out, read_only=True)
            data = list(wb["Review"].values)
            self.assertEqual(data[1][data[0].index("REVIEW_DECISION")], "Validate")
            wb.close()
            with src.open() as handle:
                rows = list(csv.reader(handle, delimiter="\t"))
            with src.open("w") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerows([rows[0], *rows[2:]])
            build(src, "11446", "lrs", out)
            wb = load_workbook(out, read_only=True)
            self.assertIn("Archived_reviews", wb.sheetnames)
            old = list(wb["Archived_reviews"].values)
            self.assertEqual(old[1][0:2], ("sv123", "OPA1"))
            self.assertEqual(old[1][old[0].index("NEXT_CHECK")], "PCR")
            wb.close()
            # A second rebuild must not silently erase the archived notes.
            build(src, "11446", "lrs", out)
            wb = load_workbook(out, read_only=True)
            older = list(wb["Archived_reviews"].values)
            self.assertEqual(older[1][older[0].index("NEXT_CHECK")], "PCR")
            wb.close()

    def test_import_existing_manual_review(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = self.make_clinical(Path(tmp))
            old = Path(tmp) / "11446/plots/00_start_here"
            old.mkdir(parents=True)
            (old / "11446_candidate_review.tsv").write_text(
                "SV_ID\tGENE\tREVIEW_DECISION\nsv123\tOPA1\tManual review\n"
            )
            out = Path(tmp) / "11446/interpretation/11446.master_interpretation.xlsx"
            build(src, "11446", "srs", out)
            wb = load_workbook(out, read_only=True)
            data = list(wb["Review"].values)
            self.assertEqual(data[1][data[0].index("REVIEW_DECISION")], "Manual review")
            wb.close()

    def test_duplicate_sv_gene_rejected_without_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = self.make_clinical(Path(tmp))
            out = Path(tmp) / "11446/interpretation/11446.master_interpretation.xlsx"
            build(src, "11446", "lrs", out)
            original = out.read_bytes()
            with src.open() as handle:
                rows = list(csv.reader(handle, delimiter="\t"))
            with src.open("w") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerows([*rows, rows[1]])
            with self.assertRaisesRegex(ValueError, "duplicate"):
                build(src, "11446", "lrs", out)
            self.assertEqual(original, out.read_bytes())


if __name__ == "__main__":
    unittest.main()
