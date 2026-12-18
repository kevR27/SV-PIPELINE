#!/usr/bin/env python3
"""Resolve gene coordinates and transcript-level CDS/exon features from a matching GTF."""
import argparse
from collections import defaultdict
from common import *

GENE_FIELDS=["GENE","GENE_ID","CHROM","STRAND","GENE_START0","GENE_END0","PROMOTER_START0","PROMOTER_END0","LOCUS_START0","LOCUS_END0","BASELINE_START0","BASELINE_END0","PRIMARY_TRANSCRIPT","PRIMARY_REASON","TRANSCRIPT_COUNT"]
FEATURE_FIELDS=["GENE","GENE_ID","CHROM","STRAND","TRANSCRIPT","TRANSCRIPT_TYPE","PRIMARY","MANE_SELECT","FEATURE","START0","END0"]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gtf",required=True);p.add_argument("--fai",required=True)
    p.add_argument("--genes",nargs="+",required=True);p.add_argument("--promoter",type=int,required=True)
    p.add_argument("--flank",type=int,required=True);p.add_argument("--baseline",type=int,required=True)
    p.add_argument("--loci",required=True);p.add_argument("--features",required=True)
    a=p.parse_args()
    if min(a.promoter,a.flank,a.baseline)<0 or not a.baseline: p.error("Nonnegative promoter/flank and positive baseline required")
    requested=list(dict.fromkeys(x.upper() for x in a.genes));lengths=fai_lengths(a.fai)
    groups=defaultdict(dict)
    with read_text(a.gtf) as f:
        for line in f:
            if line.startswith("#"):continue
            v=line.rstrip("\r\n").split("\t")
            if len(v)!=9 or v[2] not in {"gene","transcript","exon","CDS"}:continue
            c=chrom(v[0])
            if c not in lengths:continue
            at=attrs(v[8]);gene=first(at,"gene_name",first(at,"gene")).upper()
            if gene not in requested:continue
            gid=first(at,"gene_id");s,e=int(v[3])-1,int(v[4]);strand=v[6]
            if not (0<=s<e<=lengths[c]) or strand not in {"+","-"}:
                raise ValueError(f"Invalid coordinate for {gene} in GTF/reference")
            g=groups[gene].setdefault((gid,c,strand),{"starts":[],"ends":[],"gene_span":None,"tx":{}})
            g["starts"].append(s);g["ends"].append(e)
            if v[2]=="gene":g["gene_span"]=(s,e)
            else:
                tx=first(at,"transcript_id")
                if not known(tx):continue
                t=g["tx"].setdefault(tx,{"type":first(at,"transcript_type",first(at,"transcript_biotype")),"tags":set(),"features":set()})
                t["tags"].update(at.get("tag",[]))
                if v[2] in {"exon","CDS"}:t["features"].add((v[2],s,e))
    rows=[];features=[]
    for gene in requested:
        choices=groups.get(gene,{})
        if len(choices)!=1:
            raise ValueError(f"{gene}: expected exactly one matching canonical gene locus, found {len(choices)}. Check the symbol and matching GRCh38 GTF.")
        (gid,c,strand),g=next(iter(choices.items()))
        txs={t:x for t,x in g["tx"].items() if x["features"]}
        if not txs:raise ValueError(f"No transcript features for {gene}")
        def tx_order(kv):
            name,x=kv;tags=x["tags"]
            cds=sum(b-a for a,b in union_intervals([(s,e) for f,s,e in x["features"] if f=="CDS"]))
            ex=sum(b-a for a,b in union_intervals([(s,e) for f,s,e in x["features"] if f=="exon"]))
            return (0 if "MANE_Select" in tags else 1 if "Ensembl_canonical" in tags else 2,-cds,-ex,name)
        primary,chosen=sorted(txs.items(),key=tx_order)[0]
        reason="MANE_SELECT" if "MANE_Select" in chosen["tags"] else "ENSEMBL_CANONICAL_FALLBACK" if "Ensembl_canonical" in chosen["tags"] else "LONGEST_CDS_THEN_EXON_FALLBACK"
        s,e=g["gene_span"] or (min(g["starts"]),max(g["ends"]))
        ps,pe=(max(0,s-a.promoter),s) if strand=="+" else (e,min(lengths[c],e+a.promoter))
        ls,le=max(0,min(s,ps)-a.flank),min(lengths[c],max(e,pe)+a.flank)
        rows.append(dict(GENE=gene,GENE_ID=gid,CHROM=c,STRAND=strand,GENE_START0=s,GENE_END0=e,PROMOTER_START0=ps,PROMOTER_END0=pe,LOCUS_START0=ls,LOCUS_END0=le,BASELINE_START0=max(0,ls-a.baseline),BASELINE_END0=min(lengths[c],le+a.baseline),PRIMARY_TRANSCRIPT=primary,PRIMARY_REASON=reason,TRANSCRIPT_COUNT=len(txs)))
        for tx,x in txs.items():
            for kind,b,d in sorted(x["features"]):
                features.append(dict(GENE=gene,GENE_ID=gid,CHROM=c,STRAND=strand,TRANSCRIPT=tx,TRANSCRIPT_TYPE=x["type"],PRIMARY=int(tx==primary),MANE_SELECT=int("MANE_Select" in x["tags"]),FEATURE=kind,START0=b,END0=d))
    write_tsv(a.loci,GENE_FIELDS,rows);write_tsv(a.features,FEATURE_FIELDS,features)

if __name__=="__main__":main()
