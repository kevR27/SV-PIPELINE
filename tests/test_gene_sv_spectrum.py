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


class TestGeneSvSpectrum(unittest.TestCase):
    def test_results_counts_sizes_and_breakpoints(self):
        rows = []
        for i, (kind, size) in enumerate([("DEL",-99999),("DUP",100000),
                ("INV",1000000),("DEL",-10000000),("BND","."),("INS",".")]):
            rows.append(dict(SOURCE="SV",SV_ID=str(i),GENE="OPA1",
                CHROM="chr3",START="100",END="200",SVTYPE=kind,SVLEN=str(size),
                SV_RANK_CATEGORY="ACMG_CLASSIFIED_CNV" if kind in {"DEL","DUP"} else "OTHER_SV",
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
            prefix = out / "13_candidate_genes/SYNTHETIC_gene_sv_spectrum"
            self.assertGreater(prefix.with_suffix(".pdf").stat().st_size,0)
            for suffix in (".svg",".png"):
                self.assertFalse(prefix.with_suffix(suffix).exists())
            counts = pd.read_csv(str(prefix)+"_data.tsv",sep="\t",index_col=0)
            self.assertEqual(int(counts.loc["OPA1"].sum()),6)
            self.assertEqual(int(counts.loc["OPA1","Unknown length"]),1)
            self.assertEqual(int(counts.loc["OPA1","Breakend"]),1)

    def test_empty_results_still_render_valid_figures(self):
        with tempfile.TemporaryDirectory() as folder:
            out=Path(folder)
            source=out/"empty.tsv"
            pd.DataFrame(columns=["SOURCE","SV_ID","GENE","SV_RANK_CATEGORY","SV_RANK","SVTYPE"]).to_csv(source,sep="\t",index=False)
            save=plot_results.save_figure
            with patch.object(sys,"argv",["plot_results","--input",str(source),"--out-dir",str(out),"--sample","EMPTY"]), patch.object(plot_results,"save_figure",side_effect=lambda fig,path,**kw: save(fig,path,dpi=60)):
                plot_results.main()
            self.assertGreater((out/"13_candidate_genes/EMPTY_gene_sv_spectrum.pdf").stat().st_size,0)


if __name__ == "__main__":
    unittest.main()
