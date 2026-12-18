#!/usr/bin/env python3
"""Exploratory gene-level heterozygosity, measured depth and predicted loss-of-function evidence."""
import argparse
from collections import defaultdict, Counter
from statistics import median
from common import *

MARKER_FIELDS="GENE CHROM POS REF ALT GT DP GQ QUAL AF STATE QC REGION".split()
DEPTH_FIELDS="GENE CHROM START0 END0 DEPTH".split()
SV_FIELDS="GENE EVENT_ID SV_ID SVTYPE CHROM POS END CHR2 POS2 GT GT_STATUS FILTER CALLER_COUNT MAX_CALLER_READS DEPTH_RATIO TRANSCRIPT PRIMARY EXON_BP CDS_BP EVIDENCE".split()
LOF_FIELDS="GENE CHROM POS REF ALT GT DP GQ QUAL FILTER QC TRANSCRIPT PRIMARY CONSEQUENCE VEP_LOCATION VEP_ALLELE MATCH_STATUS PHASE_GT PHASE_SET".split()
LOF={"stop_gained","frameshift_variant","splice_acceptor_variant","splice_donor_variant","transcript_ablation","start_lost"}

def qc(a,fmt,cfg):
    gt=gt_alleles(fmt.get("GT"));dp=num(fmt.get("DP"));gq=num(fmt.get("GQ"));q=num(a[5])
    if a[6]!="PASS":return "FILTER_NOT_PASS"
    if not gt or not any(gt):return "NO_NONREF_GT"
    if q is None or q<cfg["min_snp_qual"]:return "LOW_OR_MISSING_QUAL"
    if dp is None or dp<cfg["min_snp_dp"]:return "LOW_OR_MISSING_DP"
    if gq is None or gq<cfg["min_snp_gq"]:return "LOW_OR_MISSING_GQ"
    return "PASS"

def minimal(p,r,a):
    while r and a and r[0]==a[0]:p+=1;r=r[1:];a=a[1:]
    while r and a and r[-1]==a[-1]:r=r[:-1];a=a[:-1]
    return p,p+len(r)-1,a or "-"

def gene_scoped(loci):
    d=defaultdict(list)
    for g in loci:d[g["CHROM"]].append(g)
    return d

def small_variants(paths,sample,alias,cfg,genes):
    markers=[];stats=defaultdict(Counter);variants=defaultdict(list);phase={}
    for a,fmt in read_vcf(paths["small"],sample,alias):
        c,p=chrom(a[0]),int(a[1]);r=a[3];alts=a[4].split(",")
        if c not in genes:continue
        targets=list(select_intersecting(genes,c,p-1,p-1+max(1,len(r)),"BASELINE"))
        if not targets:continue
        gt=gt_alleles(fmt.get("GT"));quality=qc(a,fmt,cfg)
        for g in targets:
            gene=g["GENE"];body=int(g["GENE_START0"])<=p-1<int(g["GENE_END0"]);extended=int(g["LOCUS_START0"])<=p-1<int(g["LOCUS_END0"])
            region="BODY" if body else "EXTENDED" if extended else "BASELINE"
            for ai,alt in enumerate(alts,1):
                if ai not in gt or not re.fullmatch("[ACGTN]+",r+alt,re.I):continue
                if extended or overlap(p-1,p-1+len(r),int(g["LOCUS_START0"]),int(g["LOCUS_END0"])):
                    s,e,allele=minimal(p,r,alt)
                    variants[(gene,c,s,e,allele.upper())].append(dict(GENE=gene,CHROM=c,POS=p,REF=r,ALT=alt,GT=fmt.get("GT","."),DP=fmt.get("DP","."),GQ=fmt.get("GQ","."),QUAL=a[5],FILTER=a[6],QC=quality))
            if len(alts)!=1 or len(r)!=1 or len(alts[0])!=1 or not re.fullmatch("[ACGT]{2}",r+alts[0],re.I):continue
            state="HET" if sorted(gt)==[0,1] else "HOM_ALT" if gt==(1,1) else "OTHER"
            af=None
            try:
                ads=[int(x) for x in fmt.get("AD","").split(",")]
                if len(ads)==2 and min(ads)>=0 and sum(ads)>0:af=ads[1]/sum(ads)
            except ValueError:pass
            if quality=="PASS" and state in {"HET","HOM_ALT"}:
                stats[gene][(region,state)]+=1
            if region!="BASELINE":markers.append(dict(GENE=gene,CHROM=c,POS=p,REF=r,ALT=alts[0],GT=fmt.get("GT","."),DP=fmt.get("DP"),GQ=fmt.get("GQ"),QUAL=a[5],AF=af,STATE=state,QC=quality,REGION=region))
    if paths.get("phased"):
        interesting={key(v["CHROM"],v["POS"],v["REF"],v["ALT"]) for vs in variants.values() for v in vs}
        for a,f in read_vcf(paths["phased"],sample,alias):
            for alt in a[4].split(","):
                k=key(a[0],a[1],a[3],alt)
                if k in interesting:phase[k]=(f.get("GT","."),f.get("PS","."))
    return markers,stats,variants,phase

def get_depth(path,genes):
    bins=[];totals=defaultdict(lambda:[0.,0.,0.,0.]);global_values=[]
    if not path:return bins,totals,None
    last={}
    with read_text(path) as f:
        for line in f:
            if line.startswith("#"):continue
            a=line.split()
            if len(a)<4:continue
            c=chrom(a[0]);s,e=integer(a[1]),integer(a[2]);depth=num(a[3])
            if s is None or e is None or depth is None or s<0 or e<=s or depth<0:continue
            if s<last.get(c,0):raise ValueError(f"{path}: overlapping or unsorted bins on {c}; use nonoverlapping mosdepth bins")
            last[c]=e
            if c in AUTOSOMES:global_values.append((depth,e-s))
            for g in select_intersecting(genes,c,s,e,"BASELINE"):
                gene=g["GENE"];v=totals[gene]
                body=overlap(s,e,int(g["GENE_START0"]),int(g["GENE_END0"]))
                flanks=overlap(s,e,int(g["BASELINE_START0"]),int(g["LOCUS_START0"]))+overlap(s,e,int(g["LOCUS_END0"]),int(g["BASELINE_END0"]))
                v[0]+=body*depth;v[1]+=body;v[2]+=flanks*depth;v[3]+=flanks
                if overlap(s,e,int(g["LOCUS_START0"]),int(g["LOCUS_END0"])):bins.append(dict(GENE=gene,CHROM=c,START0=s,END0=e,DEPTH=depth))
    global_values.sort();half=sum(n for _,n in global_values)/2;running=0;baseline=None
    for d,n in global_values:
        running+=n
        if running>=half:baseline=d;break
    return bins,totals,baseline

def sv_evidence(path,loci,features):
    out=[]
    txs=defaultdict(lambda:defaultdict(lambda:defaultdict(list)));primary={}
    for f in features:
        k=(f["GENE"],f["TRANSCRIPT"]);primary[k]=f["PRIMARY"];txs[f["GENE"]][f["TRANSCRIPT"]][f["FEATURE"]].append((int(f["START0"]),int(f["END0"])))
    for r in tsv_rows(path):
        c=r["CHROM"];s,e=integer(r["START0"]),integer(r["END0"]);t=r["SVTYPE"];p=integer(r["POS"]);p2=integer(r["POS2"])
        for g in loci:
            gene=g["GENE"];gc=g["CHROM"];ls,le=int(g["LOCUS_START0"]),int(g["LOCUS_END0"])
            spans=[];points=[]
            if c==gc and s is not None and e is not None:
                if t in {"DEL","DUP","CNV"} and r["GEOMETRY"]=="INTERVAL":spans.append((s,e))
                elif t=="INV" and r["GEOMETRY"]=="INTERVAL":points.extend([p-1,e-1])
                else:points.append(s)
            if t=="BND" and r["CHR2"]==gc and p2 and r["GEOMETRY"]=="BREAKEND_PAIR":points.append(p2-1)
            if not (any(overlap(s,e,ls,le) for s,e in spans) or any(ls<=p<le for p in points) or (c==gc and s is not None and e is not None and overlap(s,e,ls,le))):continue
            for tx,parts in txs[gene].items():
                ex=sum(overlap_sum(s,e,parts["exon"]) for s,e in spans)
                cds=sum(overlap_sum(s,e,parts["CDS"]) for s,e in spans)
                cds_len=sum(e-s for s,e in union_intervals(parts["CDS"]))
                exon_point=any(s<=p<e for p in points for s,e in parts["exon"])
                cds_point=any(s<=p<e for p in points for s,e in parts["CDS"])
                if t=="DEL" and cds:ev="WHOLE_CDS_DELETION" if cds==cds_len else "PARTIAL_CDS_DELETION"
                elif t=="DEL" and ex:ev="EXON_DELETION_NO_CDS_OVERLAP"
                elif t in {"DUP","CNV"} and (ex or cds):ev="COPY_NUMBER_OVERLAP_NOT_LOF"
                elif cds_point:ev="CDS_BREAKPOINT_POSSIBLE_DISRUPTION"
                elif exon_point:ev="EXON_BREAKPOINT_POSSIBLE_DISRUPTION"
                else:ev="LOCUS_OVERLAP_NO_EXON_EVIDENCE"
                out.append(dict(r,GENE=gene,TRANSCRIPT=tx,PRIMARY=primary[(gene,tx)],EXON_BP=ex,CDS_BP=cds,EVIDENCE=ev))
    return out

def vep_evidence(path,loci,features,variants,phase):
    out=[]
    if not path:return out
    by_id={tid(g["GENE_ID"]):g["GENE"] for g in loci};primary={(f["GENE"],tid(f["TRANSCRIPT"])):f["PRIMARY"] for f in features}
    with read_text(path) as f:
        header=None
        for line in f:
            if line.startswith("##"):continue
            if line.startswith("#Uploaded_variation"):header=line.lstrip("#").rstrip("\r\n").split("\t");break
        if header is None:raise ValueError(f"{path}: expected tabular VEP header #Uploaded_variation")
        for r in csv.DictReader(f,fieldnames=header,delimiter="\t"):
            cons=set(r.get("Consequence","").split(","))
            if not cons&LOF:continue
            extra=dict(x.split("=",1) for x in r.get("Extra","").split(";") if "=" in x)
            gene=by_id.get(tid(r.get("Gene")),r.get("SYMBOL",extra.get("SYMBOL",".")))
            tr=r.get("Feature",".")
            if (gene,tid(tr)) not in primary:continue
            location=r.get("Location","");match=re.fullmatch(r"([^:]+):(\d+)(?:-(\d+))?",location)
            candidates=[]
            if match:
                c=chrom(match[1]);s=int(match[2]);e=int(match[3] or match[2]);alt=r.get("Allele",".").upper()
                candidates=variants.get((gene,c,s,e,alt),[])
                # Some VEP versions print insertion position as a single coordinate.
                if not candidates and e==s:candidates=variants.get((gene,c,s,s-1,alt),[])
            row=dict(GENE=gene,TRANSCRIPT=tr,PRIMARY=primary[(gene,tid(tr))],CONSEQUENCE=";".join(sorted(cons&LOF)),VEP_LOCATION=location,VEP_ALLELE=r.get("Allele"),MATCH_STATUS="MATCHED" if len(candidates)==1 else "AMBIGUOUS" if candidates else "UNMATCHED")
            if len(candidates)==1:
                v=candidates[0];row.update(v);row["PHASE_GT"],row["PHASE_SET"]=phase.get(key(v["CHROM"],v["POS"],v["REF"],v["ALT"]),(".","."))
            out.append(row)
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("manifest","sample","loci","features","sv","context","out"):p.add_argument("--"+x,required=True)
    a=p.parse_args();cfg=load_json(a.manifest);paths=cfg["samples"][a.sample];loci=list(tsv_rows(a.loci));features=list(tsv_rows(a.features));genes=gene_scoped(loci);out=Path(a.out)
    markers,stats,variants,phase=small_variants(paths,a.sample,cfg["vcf_sample_names"].get(a.sample),cfg,genes)
    bins,depth,global_depth=get_depth(paths.get("depth"),genes)
    sv=sv_evidence(a.sv,loci,features);lof=vep_evidence(paths.get("vep"),loci,features,variants,phase)
    context={r["GENE"]:r["INTEGRATED_CONTEXT_ROWS"] for r in tsv_rows(a.context)}
    rows=[]
    for g in loci:
        gene=g["GENE"];s=stats[gene];h=s["BODY","HET"];hom=s["BODY","HOM_ALT"];bh=s["BASELINE","HET"];bho=s["BASELINE","HOM_ALT"]
        fraction=h/(h+hom) if h+hom else None;bf=bh/(bh+bho) if bh+bho else None
        reduction=fraction/bf if fraction is not None and bf else None
        wd,n,bd,bn=depth[gene];body_len=int(g["GENE_END0"])-int(g["GENE_START0"]);flank_len=int(g["LOCUS_START0"])-int(g["BASELINE_START0"])+int(g["BASELINE_END0"])-int(g["LOCUS_END0"])
        coverage=n/body_len;bc=bn/flank_len if flank_len else 0
        mean=wd/n if n else None;flank=bd/bn if bn else None;ratio=mean/flank if mean is not None and flank else None
        if g["CHROM"] not in AUTOSOMES:status="NON_AUTOSOMAL_UNRESOLVED_PLOIDY"
        elif h+hom<cfg["min_locus_snps"] or bh+bho<cfg["min_baseline_snps"] or bf is None or bf<cfg["min_baseline_het_fraction"]:status="INSUFFICIENT_SNP_EVIDENCE"
        elif reduction is None or reduction>cfg["reduced_het_ratio"]:status="NO_REDUCTION_DETECTED"
        elif ratio is None or min(coverage,bc)<cfg["min_depth_covered_fraction"]:status="REDUCED_HETEROZYGOSITY_DEPTH_UNAVAILABLE"
        elif ratio<=cfg["low_depth_ratio"]:status="REDUCED_HETEROZYGOSITY_WITH_LOW_DEPTH"
        elif cfg["near_baseline_depth"][0]<=ratio<=cfg["near_baseline_depth"][1]:status="REDUCED_HETEROZYGOSITY_NEAR_BASELINE_DEPTH"
        else:status="REDUCED_HETEROZYGOSITY_OTHER_DEPTH"
        svs=[r for r in sv if r["GENE"]==gene and r["FILTER"] in {"PASS","."} and r["GT_STATUS"]!="REFERENCE_ONLY_CONFLICT" and (not gt_alleles(r["GT"]) or any(gt_alleles(r["GT"]))) and r["EVIDENCE"] in {"WHOLE_CDS_DELETION","PARTIAL_CDS_DELETION","CDS_BREAKPOINT_POSSIBLE_DISRUPTION","EXON_BREAKPOINT_POSSIBLE_DISRUPTION","EXON_DELETION_NO_CDS_OVERLAP"}]
        small=[r for r in lof if r["GENE"]==gene and r["MATCH_STATUS"]=="MATCHED" and r.get("QC")=="PASS" and set(r["CONSEQUENCE"].split(";"))-{"start_lost"}]
        sv_count=lambda selected:len({r["EVENT_ID"] for r in selected})
        sm_count=lambda selected:len({key(r["CHROM"],r["POS"],r["REF"],r["ALT"]) for r in selected})
        rows.append(dict(SAMPLE=a.sample,GENE=gene,CHROM=g["CHROM"],PRIMARY_TRANSCRIPT=g["PRIMARY_TRANSCRIPT"],BODY_HET=h,BODY_HOM_ALT=hom,BASELINE_HET=bh,BASELINE_HOM_ALT=bho,BODY_HET_FRACTION=fraction,BASELINE_HET_FRACTION=bf,HET_FRACTION_RATIO=reduction,DEPTH_MEAN=mean,FLANK_DEPTH_MEAN=flank,GLOBAL_AUTOSOMAL_MEDIAN_DEPTH=global_depth,DEPTH_RATIO=ratio,DEPTH_BIN_COVERED_FRACTION=coverage if paths.get("depth") else None,FLANK_BIN_COVERED_FRACTION=bc if paths.get("depth") else None,LOH_PATTERN=status,SV_POTENTIAL_DISRUPTION_PRIMARY=sv_count([r for r in svs if r["PRIMARY"]=="1"]),SV_POTENTIAL_DISRUPTION_ANY_TX=sv_count(svs),SMALL_PREDICTED_LOF_PRIMARY=sm_count([r for r in small if r["PRIMARY"]=="1"]) if paths.get("vep") else None,SMALL_PREDICTED_LOF_ANY_TX=sm_count(small) if paths.get("vep") else None,VEP_UNMATCHED_ROWS=sum(r["GENE"]==gene and r["MATCH_STATUS"]!="MATCHED" for r in lof) if paths.get("vep") else None,INTEGRATED_CONTEXT_ROWS=context.get(gene,".")))
    write_tsv(out/"gene_summary.tsv",list(rows[0]),rows)
    write_tsv(out/"snp_markers.tsv.gz",MARKER_FIELDS,markers);write_tsv(out/"depth_bins.tsv",DEPTH_FIELDS,bins);write_tsv(out/"sv_gene_evidence.tsv",SV_FIELDS,sv);write_tsv(out/"small_lof_evidence.tsv",LOF_FIELDS,lof)
if __name__=="__main__":main()
