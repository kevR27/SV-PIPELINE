import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
LRS = ROOT / "snakemake_pipelines" / "lrs"
SRS = ROOT / "snakemake_pipelines" / "srs_wgs_pipeline"


class PipelineParityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lrs = (LRS / "Snakefile_LRS_update").read_text(encoding="utf-8")
        cls.lrs_post = (LRS / "Snakefile_LRS_postprocess").read_text(
            encoding="utf-8"
        )
        cls.srs = (SRS / "Snakefile_SRS_WGS").read_text(encoding="utf-8")

    def test_shared_interpretation_scripts_are_used(self):
        annotation = (LRS.parent / "common" / "sv_annotation.smk").read_text()
        for workflow in (self.lrs, self.srs):
            self.assertIn('include: "../common/sv_annotation.smk"', workflow)
            self.assertIn("build_integrated_sv_gene_tsv.py", workflow)
        for script in ("extract_annotsv_genes.py", "monarch_human_gene_phenotypes.py"):
            self.assertIn(script, annotation)

    def test_scripts_and_environments_are_centralized(self):
        self.assertFalse((SRS / "scripts").exists())
        self.assertFalse((SRS / "envs").exists())
        self.assertFalse((SRS / "environment.yaml").exists())

        srs_helpers = [
            "add_supporting_evidence.py",
            "benchmark_genomiser.py",
            "build_qc_summary.py",
            "combine_sv_cnv_evidence.py",
            "preflight_srs_wgs.py",
            "summarize_mtdna_variants.py",
            "summarize_vep_transcripts.py",
        ]
        srs_environments = [
            "benchmark.yaml",
            "cnvpytor.yaml",
            "gridss.yaml",
            "mutserve.yaml",
            "qc.yaml",
            "srs_vep.yaml",
        ]
        for filename in srs_helpers:
            self.assertTrue((ROOT / "scripts" / filename).exists(), filename)
        for filename in srs_environments:
            self.assertTrue((ROOT / "envs" / filename).exists(), filename)

        self.assertIn('../../envs/', (SRS / "config_srs_wgs.yaml").read_text())
        self.assertIn('ENV_DIR + "/srs_vep.yaml"', self.srs)

    def test_shared_assessment_and_audit_layers_are_included(self):
        self.assertIn("annotsv_phenotype.smk", self.lrs_post)
        self.assertIn("annotsv_phenotype.smk", self.srs)
        for include in ["allele_assessment.smk", "annotsv_evidence_audit.smk"]:
            with self.subTest(include=include):
                self.assertIn(include, self.lrs)
                self.assertIn(include, self.srs)

    def test_platform_specific_layers_remain_separate(self):
        self.assertIn("modkit_pileup", self.lrs)
        self.assertNotIn("modkit_pileup", self.srs)
        self.assertIn("gridss_sv_calling", self.srs)
        self.assertNotIn("gridss_sv_calling", self.lrs)
        self.assertIn("cnvpytor_cnv_calling", self.srs)
        self.assertNotIn("cnvpytor_cnv_calling", self.lrs)
        self.assertIn("needlr_annotation", self.lrs)
        self.assertNotIn("needlr_annotation", self.srs)

    def test_mitochondrial_annotations_without_extra_rank(self):
        lrs_config = (LRS / "config_lrs.yaml").read_text(encoding="utf-8")
        srs_config = (SRS / "config_srs_wgs.yaml").read_text(encoding="utf-8")
        self.assertIn('analysis_primary_focus: "nuclear_mitochondrial_genes"', lrs_config)
        self.assertIn('mtdna_analysis_role: "secondary"', lrs_config)
        self.assertIn("mitocarta_enabled: true", srs_config)
        self.assertNotIn("rank_mitochondrial_genes.py", self.lrs_post)
        self.assertNotIn("rank_mitochondrial_genes.py", self.srs)

    def test_lrs_chrM_summary_states_its_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            vcf = tmp / "mt.vcf.gz"
            output = tmp / "mt.tsv"

            with gzip.open(vcf, "wt", encoding="utf-8") as handle:
                handle.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                    "chrM\t3460\tmt1\tA\tG\t50\tPASS\tDP=30\t"
                    "GT:DP:AF\t0/1:30:0.25\n"
                )

            subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "scripts" / "summarize_secondary_mtdna_vcf.py"),
                    "--vcf", str(vcf),
                    "--source", "Clair3 long-read candidate review",
                    "--output", str(output),
                ],
                check=True,
            )

            result = output.read_text(encoding="utf-8")

        self.assertIn("SECONDARY_MTDNA_REVIEW", result)
        self.assertIn("not a validated heteroplasmy", result)


if __name__ == "__main__":
    unittest.main()
