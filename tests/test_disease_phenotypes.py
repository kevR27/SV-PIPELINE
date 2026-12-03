"""Verify disease-level matching using synthetic KG records, not real patients."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from disease_phenotypes import load_disease_phenotypes, enrich_models, make_ancestor_lookup
from assess_sv_alleles import phenotype_evidence, hypothesis_key
from build_results import add_source, FIRST

OA = "HP:0000648"
OA_SUBTYPE = "HP:9999991"  # synthetic child term, not a real ontology assertion
ATAXIA = "HP:0001251"
CARDIOMYOPATHY = "HP:0001638"
UNRELATED = "HP:0001250"


def write(path, records, fields=None):
    columns = fields or list(dict.fromkeys(key for record in records for key in record))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", restval="")
        writer.writeheader()
        writer.writerows(records)


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def edge(subject, obj, category, predicate, negated=""):
    return {"subject":subject, "object":obj, "category":"biolink:"+category,
            "predicate":"biolink:"+predicate, "primary_knowledge_source":"synthetic_source",
            "negated":negated}


def fixtures(root):
    nodes, edges = root/"nodes.tsv", root/"edges.tsv"
    write(nodes,[{"id":"HGNC:1","name":"A","symbol":"A"},
                 {"id":"HGNC:2","name":"B","symbol":"B"},
                 {"id":"MONDO:1","name":"OA and ataxia"},
                 {"id":"MONDO:2","name":"Cardiomyopathy"},
                 {"id":"MONDO:3","name":"OA only"},
                 {"id":"MONDO:4","name":"Unknown phenotype"},
                 {"id":"MONDO:5","name":"OA excluded"},
                 {"id":"MONDO:6","name":"Unrelated gene"},
                 {"id":"MONDO:7","name":"Negated association"}])
    associations = [edge("HGNC:1",f"MONDO:{i}","CausalGeneToDiseaseAssociation","causes") for i in range(1,6)]
    associations.extend([
        edge("HGNC:1","MONDO:7","GeneToDiseaseAssociation","gene_associated_with_condition","true"),
        edge("HGNC:2","MONDO:6","CausalGeneToDiseaseAssociation","causes"),
        edge(OA_SUBTYPE,OA,"OntologyClass","subclass_of"),
        edge("MONDO:1",OA_SUBTYPE,"DiseaseToPhenotypicFeatureAssociation","has_phenotype"),
        edge("MONDO:1",ATAXIA,"DiseaseToPhenotypicFeatureAssociation","has_phenotype"),
        edge("MONDO:2",CARDIOMYOPATHY,"DiseaseToPhenotypicFeatureAssociation","has_phenotype"),
        edge("MONDO:3",OA,"DiseaseToPhenotypicFeatureAssociation","has_phenotype"),
        edge("MONDO:5",OA,"DiseaseToPhenotypicFeatureAssociation","has_phenotype","true"),
        edge("MONDO:5",ATAXIA,"DiseaseToPhenotypicFeatureAssociation","has_phenotype"),
        edge("MONDO:6",OA,"DiseaseToPhenotypicFeatureAssociation","has_phenotype"),
        edge("HGNC:1",OA,"GeneToPhenotypicFeatureAssociation","has_phenotype"),
        edge("HGNC:1","MONDO:6","Association","related_to"),
    ])
    write(edges,associations)
    return nodes,edges


class DiseasePhenotypeTests(unittest.TestCase):
    def test_same_gene_different_diseases_are_not_combined(self):
        with tempfile.TemporaryDirectory() as tmp:
            nodes, edges = fixtures(Path(tmp))
            links, profiles, names, parents = load_disease_phenotypes({"A"},nodes,edges)
            models = enrich_models([],links,profiles,names)
            self.assertEqual(len(models),5)
            by_id = {m["disease_id"]:m for m in models}
            self.assertNotIn("MONDO:6",by_id)
            self.assertNotIn("MONDO:7",by_id)
            self.assertTrue(all(m["mechanism"]=="UNKNOWN" and m["moi"]=="UNKNOWN" for m in models))
            patient={"hpo_present":OA+";"+ATAXIA,"source":"observed"}
            ancestors=make_ancestor_lookup(parents)
            results={key:phenotype_evidence("A",model,patient,{"A":{OA}},ancestors)
                     for key,model in by_id.items()}
            self.assertEqual(results["MONDO:1"][1]["ALLELE_DISEASE_PHENOTYPE_RELEVANCE"],"OPTIC_ATROPHY_AND_OTHER_HPO")
            self.assertEqual(results["MONDO:1"][1]["ALLELE_DISEASE_MATCHED_PATIENT_HPO"],OA+";"+ATAXIA)
            self.assertEqual(results["MONDO:1"][0][0],"ONTOLOGY_TERM_MATCH")
            self.assertEqual(results["MONDO:2"][1]["ALLELE_DISEASE_OPTIC_ATROPHY_MATCH"],"NO_REPORTED_MATCH")
            self.assertEqual(results["MONDO:2"][1]["ALLELE_DISEASE_MATCHED_PATIENT_HPO"],".")
            self.assertEqual(results["MONDO:3"][1]["ALLELE_DISEASE_PHENOTYPE_RELEVANCE"],"OPTIC_ATROPHY")
            self.assertEqual(results["MONDO:4"][1]["ALLELE_DISEASE_OPTIC_ATROPHY_MATCH"],"UNKNOWN")
            self.assertEqual(results["MONDO:4"][0][0],"UNKNOWN_REFERENCE_PHENOTYPES")
            self.assertEqual(results["MONDO:5"][1]["ALLELE_DISEASE_OPTIC_ATROPHY_MATCH"],"EXPLICITLY_EXCLUDED")
            self.assertEqual(results["MONDO:5"][0][0],"DISEASE_EXCLUDES_PATIENT_TERM_REVIEW")
            ordered = sorted(results, key=lambda key: hypothesis_key({
                **results[key][1],"ALLELE_PHENOTYPE_STATUS":results[key][0][0],
                "ALLELE_DISEASE_ID":key}))
            self.assertEqual(ordered[0],"MONDO:1")
            self.assertEqual(ordered[-1],"MONDO:5")

    def test_fallback_is_not_an_observed_phenotype(self):
        model={"disease_id":"MONDO:1","hpo_terms":OA,"source":"curated"}
        status,fields=phenotype_evidence("A",model,{"hpo_present":OA,
            "source":"explicit_confirmed_oa_cohort_fallback"},{})
        self.assertEqual(status[0],"CONFIRMED_OA_QUERY_MATCH")
        self.assertEqual(fields["ALLELE_DISEASE_MATCHED_PATIENT_HPO"],".")
        self.assertEqual(fields["ALLELE_DISEASE_OPTIC_ATROPHY_MATCH"],"YES")

    def test_missing_disease_cannot_inherit_gene_phenotypes(self):
        status,fields=phenotype_evidence("A",{"disease_id":"MONDO:1"},
                                         {"hpo_present":OA},{"A":{OA}})
        self.assertEqual(status[0],"UNKNOWN_REFERENCE_PHENOTYPES")
        self.assertEqual(fields["ALLELE_DISEASE_OPTIC_ATROPHY_MATCH"],"UNKNOWN")
        self.assertEqual(fields["ALLELE_DISEASE_MATCHED_PATIENT_HPO"],".")
        status,fields=phenotype_evidence("A",{},{"hpo_present":OA},{"A":{OA}})
        self.assertEqual(status[0],"GENE_HPO_MATCH_ONLY")
        self.assertEqual(fields["ALLELE_DISEASE_PHENOTYPE_RELEVANCE"],"UNKNOWN")

    def test_curated_models_preserved_and_absence_is_not_hard_exclusion(self):
        curated={"gene":"A","disease_id":"MONDO:1","moi":"AD","mechanism":"LOF",
                 "validity":"STRONG","source":"reviewed","hpo_terms":OA}
        with tempfile.TemporaryDirectory() as tmp:
            nodes,edges=fixtures(Path(tmp))
            links,profiles,names,parents=load_disease_phenotypes({"A"},nodes,edges)
            models=enrich_models([curated],links,profiles,names)
            same=[m for m in models if m["disease_id"]=="MONDO:1"]
            self.assertEqual(len(same),1)
            self.assertEqual(same[0]["mechanism"],"LOF")
            status,fields=phenotype_evidence("A",same[0],{"hpo_present":OA,"hpo_absent":ATAXIA},
                                             {},make_ancestor_lookup(parents))
            self.assertEqual(status[0],"PATIENT_TERM_CONFLICT_REVIEW")
            self.assertEqual(fields["ALLELE_DISEASE_ABSENT_PATIENT_HPO_REPORTED"],ATAXIA)
            self.assertEqual(fields["ALLELE_DISEASE_PHENOTYPE_RELEVANCE"],"OPTIC_ATROPHY")
            self.assertFalse(hypothesis_key({**fields,"ALLELE_PHENOTYPE_STATUS":status[0]})[0])

    def test_cli_and_final_result_columns_preserve_alternatives_and_master_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            nodes,edges=fixtures(root)
            write(root/"input.tsv",[{"SV_ID":"v","GENES":"A"},{"SV_ID":"intergenic","GENES":"."}])
            write(root/"patient.tsv",[{"sample_id":"P","hpo_present":OA+";"+ATAXIA,
                                      "hpo_absent":".","source":"observed"}])
            output,hyp,manifest=root/"out.tsv",root/"hyp.tsv",root/"manifest.json"
            run=subprocess.run([sys.executable,str(ROOT/"scripts/assess_sv_alleles.py"),
                    "--integrated",str(root/"input.tsv"),"--sample","P","--patient-context",str(root/"patient.tsv"),
                    "--monarch-nodes",str(nodes),"--monarch-edges",str(edges),
                    "--output",str(output),"--hypotheses-output",str(hyp),"--manifest",str(manifest)],
                    capture_output=True,text=True)
            self.assertEqual(run.returncode,0,run.stderr)
            rows=read(output)
            self.assertEqual(len(rows),2)
            self.assertEqual(rows[0]["ALLELE_DISEASE_ID"],"MONDO:1")
            self.assertEqual(rows[0]["ALLELE_DISEASE_HYPOTHESIS_COUNT"],"5")
            self.assertEqual(rows[1]["ALLELE_DISEASE_HYPOTHESIS_COUNT"],"0")
            self.assertEqual(len(read(hyp)),6)
            self.assertIn("monarch_edges",json.loads(manifest.read_text())["input_sha256"])
            final=[{**r,"SOURCE":"SV","GENE":r["GENES"]} for r in rows]
            add_source(final,"SV_DISEASE",str(hyp))
            self.assertEqual(len(final),6)
            self.assertIn("ALLELE_DISEASE_PHENOTYPE_RELEVANCE",FIRST)
            self.assertTrue(any(r.get("ALLELE_DISEASE_ID")=="MONDO:2" and r["SOURCE"]=="SV_DISEASE" for r in final))


if __name__=="__main__":
    unittest.main()
