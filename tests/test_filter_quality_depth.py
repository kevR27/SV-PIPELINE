import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from filter_sv_evidence import assess_quality, sample_autosomal_depth, load_blacklist, blacklist_status
from parse_sv_caller_vcf import parse_format
from build_snv_sv_candidates import genotype_quality, read_phase

class QualityDepthTests(unittest.TestCase):
    def test_required_mask_and_reference_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            bed, fai=d/"mask.bed", d/"ref.fa.fai"
            fai.write_text("chr1\t1000\nchr2\t1000\n")
            bed.write_text("1\t199\t250\nchr1\t240\t260\n")
            intervals=load_blacklist(bed,fai)
            self.assertEqual(intervals, {"chr1":[(199,260)]})
            base=dict(CHROM="chr1",START="100",END="300",SVTYPE="DEL")
            self.assertEqual(blacklist_status(intervals,base),"INTERVAL_OVERLAP_ONLY")
            self.assertEqual(blacklist_status(intervals,dict(base,START="200")),"BREAKPOINT_OVERLAP")
            self.assertEqual(blacklist_status({},base),"NOT_EVALUATED_NO_MASK")
            self.assertEqual(blacklist_status(intervals,dict(base,SVTYPE="BND",ALT="N[chr2:300[")),"NO_OVERLAP")
            for event in (dict(base, CHROM="missing"), dict(base, END="1001"),
                          dict(base, START="10.5"), dict(base, SVTYPE="BND", ALT="N[chr2:1001[")):
                self.assertEqual(blacklist_status(intervals, event), "UNRESOLVED_COORDINATES")
            bed.write_text("chr1\t1000\t1001\n")
            with self.assertRaisesRegex(ValueError,"incompatible"):
                load_blacklist(bed,fai)
            bed.write_text("")
            with self.assertRaisesRegex(ValueError,"no usable intervals"):
                load_blacklist(bed,fai)
            run=subprocess.run([sys.executable,str(ROOT/"scripts/filter_sv_evidence.py"),"--caller-tsv",str(d/"in.tsv"),"--caller","Sniffles2","--require-blacklist","--output-tsv",str(d/"out"),"--output-ids",str(d/"ids")],capture_output=True,text=True)
            self.assertNotEqual(run.returncode,0)
            self.assertIn("Discovery requires",run.stderr)

    def test_depth_source(self):
        self.assertEqual(parse_format("GT:DP:GQ", "0/1:8:25")["CALLER_DP_SOURCE"], "FORMAT_DP")
        self.assertEqual(parse_format("GT:DR:DV", "0/1:4:3")["CALLER_DP_SOURCE"], "REF_ALT_EVIDENCE_COUNT")
        row = dict(CALLER_GT="0/1", CALLER_GQ="19", CALLER_DP="4", CALLER_DP_SOURCE="FORMAT_DP", QUAL="25")
        self.assertEqual(set(assess_quality(row)), {"LOW_GQ", "LOW_DP"})
        self.assertEqual(row["CALLER_QUAL_STATUS"], "AT_OR_BELOW_REVIEW_THRESHOLD")
        row["CALLER_DP_SOURCE"] = "REF_ALT_EVIDENCE_COUNT"
        self.assertIn("LOW_GENOTYPE_EVIDENCE_COUNT", assess_quality(row))
        row = {}
        self.assertEqual(assess_quality(row), [])
        self.assertEqual(row["CALLER_GT_STATUS"], "MISSING_OR_PARTIAL")
        self.assertIn("REFERENCE_ONLY_GT", assess_quality({"CALLER_GT":"0/0"}))

    def test_autosomal_mean_excludes_sex_mito_and_total(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"coverage.tsv"
            p.write_text("chrom\tlength\tbases\tmean\nchr1\t100\t1000\t10\n2\t200\t6000\t30\nchrX\t100\t1000\t10\nchrM\t10\t10000\t1000\ntotal\t410\t18000\t43.9\n")
            self.assertAlmostEqual(sample_autosomal_depth(p), 7000/300)

    def test_support_three_and_soft_flags(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            rows=[dict(SV_ID="two", CALLER_SUPPORT="2", SVTYPE="DEL", SVLEN="-100", FILTER="PASS", ALT="<DEL>", CALLER_GT="0/1", CALLER_GQ="30"),
                  dict(SV_ID="three", CALLER_SUPPORT="3", SVTYPE="DEL", SVLEN="-100", FILTER="PASS", ALT="<DEL>", CALLER_GT="0/1", CALLER_GQ="19"),
                  dict(SV_ID="ref", CALLER_SUPPORT="3", SVTYPE="DEL", SVLEN="-100", FILTER="PASS", ALT="<DEL>", CALLER_GT="0/0", CALLER_GQ="30"),
                  dict(SV_ID="noalt", CALLER_SUPPORT="3", SVTYPE="DEL", SVLEN="-100", FILTER="PASS", ALT=".", CALLER_GT="0/0", CALLER_GQ="30")]
            with (p/"in.tsv").open("w") as f:
                w=csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
                w.writeheader(); w.writerows(rows)
            subprocess.run([sys.executable,str(ROOT/"scripts/filter_sv_evidence.py"),"--caller-tsv",str(p/"in.tsv"),"--caller","Sniffles2","--output-tsv",str(p/"out.tsv"),"--output-ids",str(p/"ids")],check=True,capture_output=True,text=True)
            self.assertEqual((p/"ids").read_text().splitlines(),["three","ref"])
            with (p/"out.tsv").open() as f:
                result={r["SV_ID"]:r for r in csv.DictReader(f,delimiter="\t")}
            self.assertEqual(result["two"]["EVIDENCE_FAIL_REASONS"],"LOW_SUPPORT")
            self.assertIn("LOW_GQ",result["three"]["EVIDENCE_FLAGS"])
            self.assertIn("NO_ALTERNATE_ALLELE",result["noalt"]["EVIDENCE_FAIL_REASONS"])

    def test_small_variant_qc(self):
        self.assertEqual(genotype_quality({"GQ":"20","DP":"10"}),"QC_PASS")
        self.assertEqual(genotype_quality({"GQ":"19","DP":"30"}),"LOW_GQ")
        self.assertEqual(genotype_quality({"GQ":"20"}),"QC_INCOMPLETE")
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"snv.vcf"
            p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\nchr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:PS:GQ:DP\t0|1:10:19:20\n")
            evidence, quality={},{}
            read_phase(str(p), evidence=evidence, quality=quality)
            self.assertEqual(evidence[("1",100,"G")][1],"GENOTYPE_QC_FAILED")
            self.assertEqual(quality[("1",100,"G")][2],"LOW_GQ")

if __name__=="__main__":
    unittest.main()
