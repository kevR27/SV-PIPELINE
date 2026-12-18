#!/usr/bin/env python3
"""Read existing result annotations once; preserve source and avoid re-ranking."""
import argparse
from collections import defaultdict
from common import *

FIELDS = """SOURCE GENE GENE_ID PANEL_STATUS ACTION_GROUP SV_ID SVTYPE CHROM START END CHR2 POS2 REF ALT
PANEL_REGION GENE_REGION SV_GENE_RELATIONSHIP VEP_CONSEQUENCES ALLELE_GENOTYPE ALLELE_TECHNICAL_STATUS CALLER_QUALITY_DEPTH READ_DEPTH GENOTYPE_QUALITY REGION_QUALITY SV_RANK_CATEGORY SV_RANK GENOMISER_MODEL_RANK GENOMISER_RANK GENOMISER_SCORE GENOMISER_HPO_SCORE GENOMISER_MOI
GENOMISER_CLINVAR_VARIATION_ID GENOMISER_CLINVAR_PRIMARY_INTERPRETATION GENOMISER_CLINVAR_STAR_RATING
GENOMISER_EXOMISER_ACMG_CLASSIFICATION GENOMISER_EXOMISER_ACMG_EVIDENCE
CLINVAR_PRIMARY_INTERPRETATION CLINVAR_STAR_RATING ACMG_CLASS ACMG_CLASSIFICATION
ALLELE_EFFECT ALLELE_DISRUPTION_STATUS ALLELE_DISEASE_NAME ALLELE_DISEASE_MOI ALLELE_DISEASE_MECHANISM ALLELE_DISEASE_VALIDITY ALLELE_DISEASE_OPTIC_ATROPHY_MATCH ALLELE_DISEASE_MATCHED_PATIENT_HPO ALLELE_DISEASE_PHENOTYPE_RELEVANCE EXOMISER_HPO_SCORE GENOMISER_MATCH GENOMISER_CONTRIBUTING GENOMISER_MAX_FREQ GENOMISER_MAX_PATH GENOMISER_FUNCTIONAL_CLASS
SECOND_HIT_STATUS RECESSIVE_PAIR_STATUS LONGPHASE_GT LONGPHASE_PS
POPULATION_AF AF_STATUS MAX_CALLER_READS CALLERS CALLER_COUNT CALLER_SUPPORT_CLASS
DEPTH_RATIO DEPTH_QUALITY DEPTH_SUPPORT_CLASS BLACKLIST_STATUS MITOCARTA_STATUS MITOCARTA_MITOPATHWAYS MITOCARTA_ENCODING
METHYLATION_5MC_MEAN_PERCENT METHYLATION_CPG_RECORD_COUNT STRAGLR_CONTEXT STRAGLR_COPY_NUMBER TLDR_MATCH TLDR_INSERTIONS""".split()
EVENT_FIELDS="MAX_CALLER_READS DEPTH_RATIO DEPTH_QUALITY DEPTH_SUPPORT_CLASS BLACKLIST_STATUS AF_STATUS POPULATION_AF".split()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",required=True);p.add_argument("--loci",required=True)
    p.add_argument("--sample",required=True);p.add_argument("--out",required=True)
    a=p.parse_args()
    m=load_json(a.manifest); paths=m["samples"][a.sample]; out=Path(a.out)
    genes={g["GENE"] for g in tsv_rows(a.loci)}
    events=defaultdict(lambda:defaultdict(set)); count=defaultdict(int)
    source=paths.get("results") if m["include_integrated_context"] else None
    status=[]; target_events=set()
    def rows():
        if not source: return
        with read_text(source) as handle:
            reader=csv.DictReader(handle, delimiter="\t")
            header=set(reader.fieldnames or [])
            if "GENE" not in header: raise ValueError(f"{source}: GENE column missing")
            status.extend({"INPUT":"integrated","FIELD":f,"STATUS":"PRESENT" if f in header else "NOT_IN_SCHEMA"} for f in FIELDS)
            def distinct():
                seen=set()
                for r in reader:
                    if r.get("SOURCE")=="SV" and known(r.get("SV_ID")):
                        k=r["SV_ID"]
                        for f in EVENT_FIELDS:
                            if known(r.get(f)):events[k][f].add(r[f])
                    selected=genes.intersection(tokens(r.get("GENE","")))
                    for gene in sorted(selected):
                        row=dict(r,GENE=gene)
                        if known(r.get("SV_ID")):target_events.add(r["SV_ID"])
                        fingerprint=tuple(row.get(f,".") for f in FIELDS)
                        if fingerprint in seen:continue
                        seen.add(fingerprint);count[gene]+=1
                        yield dict(zip(FIELDS,fingerprint))
            yield from distinct()
    write_tsv(out/"gene_context.tsv.gz",FIELDS,rows())
    write_tsv(out/"sv_context.tsv",["SV_ID"]+EVENT_FIELDS,({"SV_ID":k,**{f:unique_value(vs.get(f,[])) for f in EVENT_FIELDS}} for k,vs in sorted(events.items())))
    write_tsv(out/"context_counts.tsv",["GENE","INTEGRATED_CONTEXT_ROWS"],({"GENE":g,"INTEGRATED_CONTEXT_ROWS":count[g] if source else "."} for g in sorted(genes)))
    for kind in ("genomiser_genes","phase_pairs","large_sv_depth"):
        path=paths.get(kind)
        if not path:
            status.append({"INPUT":kind,"FIELD":".","STATUS":"NOT_AVAILABLE"});continue
        with read_text(path) as f:
            reader=csv.DictReader(f,delimiter="\t"); fields=reader.fieldnames or []
            gene_fields=[x for x in fields if x.upper().lstrip("#") in {"GENE","GENE_SYMBOL","GENE_NAME","SYMBOL"}]
            event_fields=[x for x in fields if x.upper().lstrip("#") in {"SV_ID","EVENT_ID"}]
            if not gene_fields and not event_fields:
                status.append({"INPUT":kind,"FIELD":".","STATUS":"NO_GENE_COLUMN"});continue
            write_tsv(out/f"{kind}.tsv",fields,(r for r in reader if any(genes & tokens(r.get(x,"")) for x in gene_fields) or any(r.get(x) in target_events for x in event_fields)))
            status.append({"INPUT":kind,"FIELD":";".join(gene_fields+event_fields),"STATUS":"EXTRACTED"})
    if not source:status.append({"INPUT":"integrated","FIELD":".","STATUS":"DISABLED_OR_MISSING"})
    write_tsv(out/"annotation_availability.tsv",["INPUT","FIELD","STATUS"],status)
if __name__=="__main__":main()
