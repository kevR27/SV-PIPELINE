#!/usr/bin/env python3
"""Check the spectrum plot against the actual final candidate-table schema."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "plots"))

from results_views import sv_gene_rows
import plot_results
import plot_gene_sv_spectrum as spectrum


class TestGeneSvSpectrum(unittest.TestCase):
    def render(self, table):
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "events.tsv"
            prefix = Path(folder) / "spectrum"
            table.to_csv(source, sep="\t", index=False)
            save = spectrum.save_figure
            with patch.object(sys, "argv", [
                "plot_gene_sv_spectrum.py", "--input", str(source),
                "--out-prefix", str(prefix), "--top-n", "25",
            ]), patch.object(
                spectrum, "save_figure",
                side_effect=lambda fig, path: save(fig, path, dpi=80),
            ):
                spectrum.main()
            for extension in ["pdf", "svg", "png"]:
                self.assertGreater(prefix.with_suffix("." + extension).stat().st_size, 0)
            return pd.read_csv(str(prefix) + "_summary.tsv", sep="\t")

    def test_results_counts_sizes_and_breakpoints(self):
        rows = []
        for i, (kind, size) in enumerate([("DEL",-99999),("DUP",100000),
                ("INV",1000000),("DEL",-10000000),("BND","."),("INS",".")]):
            rows.append(dict(SOURCE="SV",SV_ID=str(i),GENE="OPA1",
                CHROM="chr3",START="100",END="200",SVTYPE=kind,SVLEN=str(size),
                RANK_GROUP="CLASSIFIED_CNV" if kind in {"DEL","DUP"} else "UNCLASSIFIED_OR_NON_CNV",
                SV_RANK=str(i+1)))
        rows.append(dict(rows[0], GENOMISER_MOI="AD"))
        rows.append(dict(rows[0], SOURCE="GENOMISER_SMALL"))
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)
            source = out / "events.tsv"
            pd.DataFrame(sv_gene_rows(rows)).to_csv(source, sep="\t", index=False)
            save = plot_results.save_figure
            with patch.object(sys,"argv",["plot_results","--input",str(source),"--out-dir",str(out),"--sample","SYNTHETIC"]), patch.object(plot_results,"save_figure",side_effect=lambda fig,path,**kw: save(fig,path,dpi=60)):
                plot_results.main()
            prefix = out / "05_candidate_prioritization/SYNTHETIC_gene_sv_spectrum"
            for suffix in (".pdf",".svg",".png"):
                self.assertGreater(prefix.with_suffix(suffix).stat().st_size,0)
            counts = pd.read_csv(str(prefix)+"_data.tsv",sep="\t",index_col=0)
            self.assertEqual(int(counts.loc["OPA1"].sum()),6)
            self.assertEqual(int(counts.loc["OPA1","Unknown length"]),1)
            self.assertEqual(int(counts.loc["OPA1","Breakend"]),1)

    def test_legacy_table_and_empty_selection(self):
        legacy = pd.DataFrame([
            {"SV_ID": "inv", "GENE": "OPA1", "SVTYPE": "INV",
             "PANEL_STATUS": "PANEL_GENE", "SV_EVENT_SIZE_CLASS": "1MB_10MB"},
            {"SV_ID": "tra", "GENE": "TEST", "SVTYPE": "TRA",
             "PANEL_STATUS": "NONPANEL_GENE",
             "SV_EVENT_SIZE_CLASS": "BREAKEND_INTERCHROM_OR_UNRESOLVED"},
        ])
        summary = self.render(legacy).set_index("gene")
        self.assertEqual(summary.loc["OPA1", "1MB_10MB"], 1)
        self.assertEqual(summary.loc["TEST", "BREAKEND"], 1)
        self.assertEqual(summary["breakpoint_defined_INV_BND"].sum(), 2)
        legacy["GENE"] = "."
        self.assertTrue(self.render(legacy).empty)


if __name__ == "__main__":
    unittest.main()
