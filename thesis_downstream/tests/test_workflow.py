import csv
import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path
import yaml
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import core as C
import run
import enrichment as E

class TestCore(unittest.TestCase):
    def test_intervals(self):
        self.assertEqual(C.intersect([(10,25)],[(0,11),(20,30)]),[(10,11),(20,25)])
        self.assertTrue(C.contains([(10,25)],10));self.assertFalse(C.contains([(10,25)],25))
        self.assertEqual(E.feasible_starts([(0,90)],[(10,100)],10,(30,35),"whole_gene",100),[(24,31)])
    def test_matching(self):
        def event(i,p,q,kind="DEL",size=500):
            return {"dataset_id":"x","SV_ID":i,"SVTYPE":kind,"CHROM":"chr1","START":p,"END":q,"CHR2":None,"POS2":None,"SV_SIZE_BP":size,"geometry_valid":True}
        scope={"chr1":[(0,10000)]}
        a=[event("a",100,600),event("b",4000,4500)]
        b=[event("c",101,601),event("d",4020,4520),event("e",4030,4530)]
        m,s=C.compare_events(a,b,(scope,scope),(None,None),{"breakpoint_distance":500,"reciprocal_overlap":.5,"size_ratio":.7})
        self.assertEqual(len(m),1);self.assertEqual(m[0]["left_id"],"a")
        self.assertEqual([r["status"] for r in s if r["SV_ID"]=="b"],["ambiguous_match"])
        self.assertEqual(m[0]["left_endpoint_scope"],"endpoint_callability_unknown")
        m2,s2=C.compare_events(a,b,(scope,{"chr1":[(0,700)]}),(None,None),{"breakpoint_distance":500,"reciprocal_overlap":.5,"size_ratio":.7})
        self.assertEqual([r["status"] for r in s2 if r["SV_ID"]=="b"],["not_comparable"])
    def test_enrichment(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);mask=root/"mask.bed";mask.write_text("chr1\t0\t10000\n")
            feat=root/"feat.bed";feat.write_text("chr1\t1000\t1010\nchr1\t2000\t2010\n")
            features=root/"features.tsv";features.write_text("feature\tbed\nrepeat\tfeat.bed\n")
            j=root/"junctions.tsv"
            cols=["unit","junction_id","chrom1","pos1","chrom2","pos2","resolved","include_test","eligible1_bed","eligible2_bed","ascertainment","anchor_start","anchor_end","design_note","event_type"]
            with j.open("w") as f:
                w=csv.writer(f,delimiter="\t");w.writerow(cols)
                for i in range(5):w.writerow([f"synthetic{i}","j","chr1",1001+i,"chr1",2001+i,"yes","yes","mask.bed","mask.bed","whole_gene",1500,1600,"synthetic design test","DEL"])
            cfg={"enabled":True,"junctions":str(j),"features":str(features),"permutations":1000,"seed":9,"window_bp":0}
            r=E.run(cfg,{"chr1":10000},root/"out")
            self.assertEqual(r[0]["observed_units"],5)
            self.assertEqual(r[0]["status"],"exploratory_conditional_null")
            self.assertGreater(r[0]["empirical_p_upper"],0);self.assertLessEqual(r[0]["BH_q"],1)
            rows=j.read_text().splitlines();j.write_text("\n".join(rows[:3])+"\n")
            r=E.run(cfg,{"chr1":10000},root/"out")
            self.assertEqual(r[0]["status"],"test_skipped_too_few_independent_units")

class TestIntegration(unittest.TestCase):
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            (root/"ref.fai").write_text("chr1\t10000\t0\t0\t0\nchr3\t10000\t0\t0\t0\n")
            (root/"panel.bed").write_text("chr1\t100\t700\tSSBP1\nchr3\t100\t900\tOPA1\n")
            (root/"target.bed").write_text("chr3\t0\t1000\n")
            cols=["dataset_id","patient_id","group","platform","strategy","sample_name","result_dir","target_bed","cds_thresholds_bed"]
            with (root/"samples.tsv").open("w") as f:
                w=csv.writer(f,delimiter="\t");w.writerow(cols)
                for name,patient,platform,strategy in [("S","P1","srs","wgs"),("L","P1","lrs","wgs"),("T","P2","lrs","adaptive_locus")]:
                    folder=root/name;folder.mkdir();(folder/"coverage").mkdir()
                    w.writerow([name,patient,"unresolved" if name!="T" else "OPA1",platform,strategy,name,str(folder),str(root/"target.bed") if name=="T" else "",str(root/"cds.bed") if name=="S" else ""])
                    delta=1 if name=="L" else 0
                    header=["SOURCE","SV_ID","SVTYPE","CHROM","START","END","GENE","SV_SIZE_BP","POPULATION_AF","AF_STATUS","MAX_CALLER_READS","CALLER_COUNT","CANDIDATE_STATUS"]
                    with gzip.open(folder/f"{name}_results.tsv.gz","wt") as o:
                        v=csv.writer(o,delimiter="\t");v.writerow(header)
                        v.writerow(["SV","e1","DEL","chr1",201+delta,600+delta,"SSBP1",400,.001,"MEASURED",5,2,"PRIORITY_REVIEW"])
                        v.writerow(["SV","e1","DEL","chr1",201+delta,600+delta,"OTHERGENE",400,.001,"MEASURED",5,2,"PRIORITY_REVIEW"])
                        v.writerow(["SV","e2","DEL","chr3",301,800,"OPA1",500,".","MISSING",6,1,"PRIORITY_REVIEW"])
                        v.writerow(["PANEL_SMALL",".","SNV","chr3",455,455,"OPA1",".",".",".",".",".","EVIDENCE_REVIEW"])
                    with (folder/"coverage"/f"{name}.mosdepth.summary.txt").open("w") as o:o.write("chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t10000\t200000\t20\t0\t30\nchr3\t10000\t200000\t20\t0\t30\ntotal\t20000\t400000\t20\t0\t30\n")
                    with gzip.open(folder/"coverage"/f"{name}.regions.bed.gz","wt") as o:o.write("chr1\t0\t10000\t20\nchr3\t0\t10000\t20\n")
                    sdir=folder/("snp_deepvariant" if platform=="srs" else "snp_clair3");sdir.mkdir()
                    with gzip.open(sdir/f"{name}.vcf.gz","wt") as o:
                        o.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\nchr3\t455\t.\tA\tG\t40\tPASS\t.\tGT:DP:GQ:AD:PS\t0|1:20:40:9,11:400\n")
            (root/"cds.bed").write_text("#chrom\tstart\tend\tregion\t1X\t10X\t20X\nchr1\t100\t200\tSSBP1\t100\t100\t50\n")
            cfg={"sample_manifest":"samples.tsv","reference_fai":"ref.fai","panel_bed":"panel.bed","output_dir":"out","selected_genes":["OPA1","SSBP1"],"enrichment":{"enabled":False}}
            path=root/"config.yaml";path.write_text(yaml.safe_dump(cfg))
            run.main(path)
            out=root/"out"
            self.assertTrue((out/"run_manifest.json").is_file())
            ev=list(C.read_table(out/"02_SV_landscape/master_events.tsv"))
            self.assertEqual(len(ev),6)
            self.assertEqual(sum(r["dataset_id"]=="T" and r["within_target_endpoints"]=="False" for r in ev),1)
            m=list(C.read_table(out/"03_SRS_LRS_comparison/paired_coordinate_matches.tsv"))
            self.assertEqual(len(m),2)
            gc=list(C.read_table(out/"01_coverage/HON_gene_body_coverage.tsv"))
            self.assertEqual(next(r for r in gc if r["dataset_id"]=="T" and r["gene"]=="SSBP1")["scope"],"outside_target")
            self.assertEqual(len(list(C.read_table(out/"04_HON_candidate_genes/selected_locus_SNVs.tsv"))),3)
            self.assertTrue((out/"03_SRS_LRS_comparison/paired_comparison.pdf").stat().st_size>1000)
            self.assertEqual(json.loads((out/"run_manifest.json").read_text())["unique_patients"],2)
            self.assertEqual(len(list(C.read_table(out/"01_coverage/CDS_breadth_if_supplied.tsv"))),1)

if __name__=="__main__":unittest.main()
