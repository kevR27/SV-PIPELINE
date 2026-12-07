"""Exercise real results CLI, native-model benchmark rule and migrated plot output."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/"scripts"),str(ROOT/"plots")]
from rank_sv import rank_events
from results_views import read_results, sv_gene_rows, event_rows
from test_rank_sv import sv, annotation
import plot_results

def write(path, rows, columns=None):
    path.parent.mkdir(parents=True,exist_ok=True)
    fields = columns or list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fields,delimiter="\t",restval=".")
        writer.writeheader()
        writer.writerows(rows)

def fixture(root):
    sample=root/"SYNTHETIC"
    sample.mkdir()
    master=[dict(sv("del"),REF="N",ALT="<DEL>"),
            dict(sv("dup","DUP"),REF="N",ALT="<DUP>"),
            dict(sv("inv","INV"),REF="N",ALT="<INV>"),
            dict(sv("bnd","BND"),REF="N",ALT="N[chr2:200[",CHR2="chr2",POS2="200",SVLEN="."),
            dict(sv("ins","INS"),REF="N",ALT="<INS>",SVLEN=".")]
    anns=[annotation("del","full","A;B",cls="5"),
          annotation("del","split","A","0.8"),
          annotation("del","split","B","0"),
          annotation("dup","full","C",cls="1",kind="DUP"),
          annotation("dup","split","C","0.1",kind="DUP"),
          annotation("inv","full","D",cls="5",kind="INV"),
          annotation("inv","split","D","0.9",kind="INV",tx_start=120,tx_end=180)]
    ranks=rank_events(master,anns,10000)
    write(root/"rank.tsv",ranks)
    evidence=[dict(r,GENES=r["GENE"],CALLER_COUNT="2",ALLELE_GENOTYPE="HET",ALLELE_INHERITANCE_STATUS="UNKNOWN",
                   GNOMAD_SV_EXACT_MATCH="YES" if r["SV_ID"]=="del" else "NO",
                   GNOMAD_SV_AF="0" if r["SV_ID"]=="del" else ".")
              for r in ranks]
    write(root/"evidence.tsv",evidence)
    write(root/"effects.tsv",[],["SV_ID","GENE"])
    write(root/"depth.tsv",[],["SV_ID","DEPTH_PATTERN"])
    write(root/"pairs.tsv",[],["SV_ID","GENE","RECESSIVE_PAIR_STATUS"])
    (root/"genes.bed").write_text("chr1\t100\t200\tA\n")
    (root/"panel.txt").write_text("A\n")
    (root/"difficult_regions.bed").write_text("chr2\t199\t200\n")
    (root/"reference.fai").write_text("chr1\t1000\nchr2\t1000\n")
    (root/"genes.gtf").write_text('chr1\tfixture\texon\t101\t200\t.\t+\t.\tgene_name "A"; transcript_id "A1";\n')
    (root/"small.vcf").write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n")
    reports=sample/"genomiser"
    variants=reports/"SYNTHETIC.genomiser.variants.tsv"
    genes=reports/"SYNTHETIC.genomiser.genes.tsv"
    report=dict(VCF_ID="del",GENE_SYMBOL="A",CONTIG="1",START="100",END="200",REF="N",ALT="<DEL>")
    write(variants,[dict(report,**{"#RANK":"1","MOI":"AD"}),dict(report,**{"#RANK":"2","MOI":"AR"})])
    write(genes,[{"#RANK":"1","GENE_SYMBOL":"A","MOI":"AD"},{"#RANK":"2","GENE_SYMBOL":"A","MOI":"AR"}])
    results=sample/"SYNTHETIC_results.tsv.gz"
    subprocess.run([sys.executable,str(ROOT/"scripts/build_results.py"),
                    "--gene-gtf",str(root/"genes.gtf"),"--small-vcf",str(root/"small.vcf"),
                    "--sample","SYNTHETIC","--rank",str(root/"rank.tsv"),"--evidence",str(root/"evidence.tsv"),
                    "--gene-bed",str(root/"genes.bed"),"--panel",str(root/"panel.txt"),
                    "--blacklist-bed",str(root/"difficult_regions.bed"),"--reference-fai",str(root/"reference.fai"),
                    "--gene-effects",str(root/"effects.tsv"),"--depth",str(root/"depth.tsv"),
                    "--pairs",str(root/"pairs.tsv"),"--genomiser",str(variants),"--genes",str(genes),
                    "--output",str(results)],check=True,capture_output=True,text=True)
    return results

class ResultsIntegration(unittest.TestCase):
    def test_build_and_render_native_results(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            results=fixture(root)
            rows,_=read_results(results)
            pairs=sv_gene_rows(rows)
            events=event_rows(rows)
            self.assertNotIn("SAMPLE_ID", read_results(results)[1])
            self.assertEqual(read_results(results)[1][0], "SV_RANK")
            self.assertTrue(all("CANDIDATE_STATUS" in r for r in rows))
            self.assertEqual(rows[0]["ALLELE_GENOTYPE"],"HET")
            self.assertEqual(len(events),5)
            self.assertEqual(next(row["BLACKLIST_STATUS"] for row in pairs if row["SV_ID"]=="bnd"), "BREAKPOINT_OVERLAP")
            self.assertTrue(all(row["BLACKLIST_STATUS"] == "NO_LISTED_INTERVALS_ON_CONTIG"
                                for row in pairs if row["SV_ID"]=="del"))
            self.assertEqual(len(pairs),6)
            self.assertEqual(sum(r["SOURCE"]=="SV" for r in rows),6)
            self.assertFalse(any(r["SOURCE"]=="SV_GENOMISER_MODEL" for r in rows))
            self.assertEqual(len(rows),6)
            self.assertEqual(len({(r["SV_ID"],r["GENE"]) for r in rows if r["SOURCE"]=="SV"}),6)
            by_pair={(r["SV_ID"],r["GENE"]):r for r in pairs}
            self.assertEqual(by_pair["del","B"]["EXOMISER_HPO_SCORE"],"0.0")
            self.assertEqual(by_pair["del","A"]["POPULATION_AF"],"0.0")
            self.assertEqual(by_pair["dup","C"]["POPULATION_AF"],".")
            self.assertEqual(by_pair["inv","D"]["ACMG_CLASS"],".")
            self.assertEqual(by_pair["inv","D"]["SV_GENE_RELATIONSHIP"],"INVERSION_SPANS_INTACT_GENE")
            self.assertEqual(by_pair["ins","."]["SV_SIZE_BP"],".")
            self.assertEqual(sum(r.get("GENOMISER_MATCH")=="ID_GENE_ALLELE" for r in rows),1)
            matched = next(r for r in rows if r.get("GENOMISER_MATCH")=="ID_GENE_ALLELE")
            self.assertEqual(matched["GENOMISER_MODEL_COUNT"],"2")
            self.assertIn("MOI=AD",matched["GENOMISER_MODEL_SUMMARY"])
            self.assertIn("MOI=AR",matched["GENOMISER_MODEL_SUMMARY"])
            self.assertIn("Variant/model report: Genomiser",matched["EVIDENCE_SOURCES"])
            save=plot_results.save_figure
            out=root/"plots"
            with patch.object(sys,"argv",["plot_results","--input",str(results),"--out-dir",str(out),"--sample","SYNTHETIC"]), patch.object(plot_results,"save_figure",side_effect=lambda fig,path,**kw: save(fig,path,dpi=60)):
                plot_results.main()
            for name in ("candidate_genes","gene_sv_spectrum"):
                self.assertGreater((out/"05_candidate_prioritization"/("SYNTHETIC_"+name+".pdf")).stat().st_size,0)
            for platform in ("srs","lrs"):
                proc=subprocess.run([sys.executable,str(ROOT/"plots/run_thesis_plots.py"),"--root",str(root),
                    "--sample","SYNTHETIC","--platform",platform,"--dry-run",
                    "--out-dir",str(root/("plots_"+platform))],capture_output=True,text=True)
                self.assertEqual(proc.returncode,0,proc.stderr)
                self.assertIn("plot_results.py",proc.stdout)
                self.assertNotIn("plot_candidate_genes.py",proc.stdout)

    @unittest.skipUnless(shutil.which("snakemake"),"Snakemake is not installed")
    def test_actual_benchmark_rule(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            fixture(root)
            truth=root/"truth.tsv"
            write(truth,[{"sample_id":"SYNTHETIC","gene":"A","truth_status":"CONFIRMED",
                          "variant_class":"SV","sv_id":"del","chrom":"chr1","pos":"100","end":"200","svtype":"DEL"}])
            snake=root/"Snakefile"
            # Run the production rule's actual command and dependencies with the
            # test runner's Python environment. Snakemake 8 may query conda even
            # with deployment disabled, so omit only the conda declaration.
            production_rule = (ROOT/"snakemake_pipelines/common/benchmark_genomiser.smk").read_text()
            smoke_rule = root/"benchmark_genomiser.smk"
            smoke_rule.write_text(production_rule.replace('        conda:\n            CONDAENV + "genomiser.yaml"\n', ''))
            snake.write_text("\n".join([
                "PATH = "+repr(str(root)+"/"),
                "SCRIPTS = "+repr(str(ROOT/"scripts")),
                "CONDAENV = "+repr(str(ROOT/"envs")+"/"),
                "GENOMISER_ENABLED = True",
                "config['genomiser_benchmark_truth_tsv'] = "+repr(str(truth)),
                "include: "+repr(str(smoke_rule))])+"\n")
            target=root/"SYNTHETIC/benchmark/SYNTHETIC.genomiser_vs_custom.json"
            proc=subprocess.run(["snakemake","-s",str(snake),"--cores","1",str(target)],
                                cwd=root,text=True,capture_output=True)
            self.assertEqual(proc.returncode,0,proc.stderr)
            result=json.loads(target.read_text())
            self.assertEqual(result["uniquely_matched_sv_count"],1)
            self.assertEqual(result["genomiser_reported_sv_fraction"],1)

if __name__=="__main__":
    unittest.main()
