import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SCRIPT=ROOT/"scripts/sanitize_jasmine_vcf.py"
HEADER="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
ROW="chr1\t100\ta\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200;CUSTOM=1\n"

class VcfContractTests(unittest.TestCase):
    def execute(self,root,content):
        source=root/"raw.vcf"
        target=root/"fixed.vcf"
        fai=root/"ref.fai"
        source.write_text(content)
        fai.write_text("chr1\t1000\n")
        result=subprocess.run([sys.executable,str(SCRIPT),"--input",str(source),"--output",str(target),"--reference-fai",str(fai)],capture_output=True,text=True)
        return result,target

    def test_metadata_repair_does_not_change_records(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            other=ROW.replace("\ta\t","\tb\t").replace("CUSTOM=1","CUSTOM=x,y")
            result,target=self.execute(root,HEADER+ROW+other)
            self.assertEqual(result.returncode,0,result.stderr)
            data=target.read_text()
            self.assertIn("##INFO=<ID=CUSTOM,Number=.,Type=String",data)
            self.assertEqual([x for x in data.splitlines() if not x.startswith("#")],(ROW+other).splitlines())

    def test_invalid_or_duplicate_master_identity_fails(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            for raw in (ROW+ROW,ROW.replace("chr1","chr2"),ROW.replace("\t100\t","\t1001\t"),ROW.replace("\ta\t","\t.\t")):
                result,_=self.execute(root,HEADER+raw)
                self.assertNotEqual(result.returncode,0,result.stderr)

if __name__=="__main__":
    unittest.main()
