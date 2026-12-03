import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from project_sv_genotypes import consensus, project
from build_integrated_sv_gene_tsv import read_vcf, load_caller_evidence, caller_matches_for_sv


def row(ident, gts, method="IDLIST"):
    return {"SV_ID":ident,"SVTYPE":"DEL","CHROM":"chr1","START":"500" if ident=="b" else "100",
            "END":"600" if ident=="b" else "200","CALLER_EVIDENCE_MATCH":method,
            "CALLER_EVIDENCE_JSON":json.dumps([{"CALLER_GT":gt,"EVIDENCE_STATUS":"PASS","EVIDENCE_FLAGS":"."} for gt in gts])}


class ProjectionTests(unittest.TestCase):
    def test_only_exact_nonconflicting_alt_genotypes(self):
        self.assertEqual(consensus(row("v",["1|0","0/1"])),("0/1","PROVISIONAL_CALLER_GT"))
        self.assertEqual(consensus(row("v",["0/1","1/1"]))[0],"./.")
        self.assertEqual(consensus(row("v",["0/0"]))[0],"./.")
        self.assertEqual(consensus(row("v",["0/1"],"COORDINATE_FALLBACK"))[0],"./.")
        self.assertEqual(consensus(row("v",["0/1"],"SURVIVOR_FORMAT_ID"))[0],"0/1")
        self.assertEqual(consensus(row("v",["0/2"]))[0],"./.")

    def test_project_site_only_and_multicaller_master(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            evidence=root/"evidence.tsv"
            rows=[row("a",["1/0"]),row("b",["0/1","1/1"])]
            with evidence.open("w") as handle:
                writer=csv.DictWriter(handle,list(rows[0]),delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
            for cols in ("","\tFORMAT\tManta\tDelly"):
                master=root/"master.vcf"
                record_suffix="\tGT\t0/1\t1/1" if cols else ""
                master.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"+cols+"\n"
                    +"chr1\t100\ta\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200"+record_suffix+"\n"
                    +"chr1\t500\tb\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=600"+record_suffix+"\n")
                original=master.read_bytes()
                out=root/"patient.vcf"
                counts=project(master,evidence,out,root/"audit.tsv","S")
                self.assertEqual(counts,{"PROVISIONAL_CALLER_GT":1,"CONFLICTING_CALLER_GT":1})
                data=[line.split("\t") for line in out.read_text().splitlines() if not line.startswith("##")]
                self.assertEqual(data[0][-2:],["FORMAT","S"])
                self.assertEqual(data[1][-2:],["GT","0/1"])
                self.assertEqual(data[2][-2:],["GT","./."])
                self.assertEqual(master.read_bytes(),original)

    def test_same_id_with_wrong_locus_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            evidence=root/"evidence.tsv"
            wrong=dict(row("a",["0/1"]),START="101")
            with evidence.open("w") as handle:
                writer=csv.DictWriter(handle,list(wrong),delimiter="\t")
                writer.writeheader()
                writer.writerow(wrong)
            master=root/"master.vcf"
            master.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                              "chr1\t100\ta\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\n")
            with self.assertRaisesRegex(ValueError,"does not match master coordinates"):
                project(master,evidence,root/"out.vcf",root/"audit.tsv","S")

    def test_survivor_original_ids_are_linked_by_caller_index(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            vcf=root/"merged.vcf"
            vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tManta\tDelly\n"
                "chr1\t100\tv\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200;SVMETHOD=SURVIVOR1.0.7;SUPP_VEC=11\tGT:ID\t0/1:same\t0/1:same\n")
            paths=[]
            for caller in ("Manta","Delly"):
                path=root/(caller+".tsv")
                path.write_text("SV_ID\tCALLER\tSVTYPE\tCHROM\tSTART\tEND\n"
                    f"same\t{caller}\tDEL\tchr1\t100\t200\n")
                paths.append(str(path))
            master,_=read_vcf(str(vcf))
            by_id,index=load_caller_evidence(paths)
            linked,method=caller_matches_for_sv(master[0],by_id,index)
            self.assertEqual(method,"SURVIVOR_FORMAT_ID")
            self.assertEqual([x["CALLER"] for x in linked],["Manta","Delly"])
            master[0]["_SURVIVOR_IDS"]=[(0,"same"),(1,"unknown")]
            self.assertNotEqual(caller_matches_for_sv(master[0],by_id,index)[1],"SURVIVOR_FORMAT_ID")

if __name__=="__main__":
    unittest.main()
