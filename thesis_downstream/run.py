#!/usr/bin/env python3
"""Thesis-level, non-destructive reporting from existing per-dataset results."""
import argparse
import csv
import json
import os
import re
import hashlib
import tempfile
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations
import yaml
import core as C
import enrichment
import figures

OPTIONAL=["coverage_summary","global_dist","depth_bed","small_vcf","target_bed","callable_bed",
          "cds_thresholds_bed","native_qc","read_n50_summary"]
SAFE_ID=re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
def path_of(x,base):
    if C.missing(x):return None
    p=Path(x).expanduser()
    return str((p if p.is_absolute() else base/p).resolve())
def require_file(p,label):
    if not p or not Path(p).is_file():raise ValueError(f"{label}: file not found: {p}")
    return p
def discover(root,name,explicit,patterns):
    if explicit:return require_file(explicit,name)
    candidates=list(dict.fromkeys(str(root/p) for p in patterns if (root/p).is_file())) if root else []
    if len(candidates)>1:raise ValueError(f"{name}: ambiguous retained files {candidates}; give explicit path")
    return candidates[0] if candidates else None

def load(config):
    config=Path(config).resolve();base=config.parent
    cfg=yaml.safe_load(config.read_text())
    if not isinstance(cfg,dict):raise ValueError("Expected dict YAML config")
    for k in ["sample_manifest","reference_fai","panel_bed"]:
        cfg[k]=require_file(path_of(cfg.get(k),base),k)
    cfg["output_dir"]=path_of(cfg.get("output_dir"),base)
    if not cfg["output_dir"]:raise ValueError("output_dir is required")
    if Path(cfg["output_dir"])==base or Path(cfg["output_dir"])==base.parent:
        raise ValueError("Choose dedicated output directory")
    default={"breakpoint_distance":500,"reciprocal_overlap":.5,"size_ratio":.7}
    default.update(cfg.get("matching",{}));cfg["matching"]=default
    if not 0<=int(default["breakpoint_distance"])<=10000 or not 0<float(default["reciprocal_overlap"])<=1 or not 0<float(default["size_ratio"])<=1:raise ValueError("Invalid matching settings")
    cfg["selected_genes"]=[str(x).upper() for x in cfg.get("selected_genes",["OPA1","SSBP1","ACO2","UCHL1","NDUFAF8"])]
    if not cfg["selected_genes"]:raise ValueError("selected_genes must not be empty")
    mf=Path(cfg["sample_manifest"]);rows=[];ids=set();pairs=set();groups={}
    for r in C.read_table(mf,["dataset_id","patient_id","group","platform","strategy","sample_name","result_dir"]):
        ds=dict(r)
        for k in ["patient_id","dataset_id","sample_name"]:
            if not SAFE_ID.fullmatch(ds[k]):raise ValueError(f"Invalid {k}: {ds[k]}")
        if ds["dataset_id"] in ids:raise ValueError("Duplicate dataset_id")
        ids.add(ds["dataset_id"]);ds["platform"]=ds["platform"].lower();ds["strategy"]=ds["strategy"].lower()
        if ds["platform"] not in {"srs","lrs"} or ds["strategy"] not in {"wgs","adaptive_chr","adaptive_locus"}:raise ValueError("Invalid sequencing platform/strategy; do not enter amplicons")
        if not ds["group"].strip():raise ValueError("Missing study group")
        if ds["patient_id"] in groups and groups[ds["patient_id"]]!=ds["group"]:raise ValueError("Patient assigned to inconsistent study groups")
        groups[ds["patient_id"]]=ds["group"]
        pair=(ds["patient_id"],ds["platform"],ds["strategy"])
        if pair in pairs:raise ValueError(f"Repeated patient/platform/strategy {pair}; use one harmonized dataset")
        pairs.add(pair)
        root=path_of(ds.get("result_dir"),mf.parent);root=Path(root) if root else None
        name=ds["sample_name"];platform=ds["platform"]
        templates={
            "results":[f"{name}_results.tsv.gz",f"{name}_results.tsv"],
            "coverage_summary":[f"coverage/{name}.mosdepth.summary.txt",f"coverage/{name}.summary.txt"],
            "global_dist":[f"coverage/{name}.mosdepth.global.dist.txt"],
            "depth_bed":[f"coverage/binned/{name}.10kb.regions.bed.gz",f"coverage/{name}.regions.bed.gz"],
            "native_qc":[f"qc/{name}.wgs_qc_summary.tsv" if platform=="srs" else f"qc/{name}.dorado_qc.tsv"],
            "read_n50_summary":[f"qc/{name}.n50.tsv"] if platform=="lrs" else [],
            "small_vcf":[f"snp_{'clair3' if platform=='lrs' else 'deepvariant'}/{name}.vcf.gz"],
        }
        for k,pat in templates.items():
            ds[k]=discover(root,k,path_of(ds.get(k),mf.parent),pat)
        require_file(ds["results"],f"{ds['dataset_id']} full results")
        for k in ["target_bed","callable_bed","cds_thresholds_bed"]:
            ds[k]=path_of(ds.get(k),mf.parent)
            if ds[k]:require_file(ds[k],k)
        if ds["strategy"]!="wgs" and not ds["target_bed"]:raise ValueError("Target BED required for adaptive datasets")
        if ds["strategy"]=="wgs" and ds["target_bed"]:raise ValueError("WGS dataset cannot have target BED")
        rows.append(ds)
    if not rows:raise ValueError("No datasets in manifest")
    paths=[str(Path(ds["results"]).resolve()) for ds in rows]
    if len(set(paths))!=len(paths):raise ValueError("Reused full result file across datasets")
    ec=cfg.get("enrichment") or {}
    if ec.get("enabled"):
        for k in ["junctions","features"]:
            ec[k]=require_file(path_of(ec.get(k),base),k)
    cfg["enrichment"]=ec
    # Return explicit dependencies for Snakemake, including masks and tracks.
    deps={str(config),cfg["sample_manifest"],cfg["reference_fai"],cfg["panel_bed"]}
    for ds in rows:
        deps.update(ds[k] for k in ["results"]+OPTIONAL if ds.get(k))
    if ec.get("enabled"):
        deps.update([ec["junctions"],ec["features"]])
        for r in C.read_table(ec["features"],["bed"]):
            deps.add(require_file(path_of(r["bed"],Path(ec["features"]).parent),"feature BED"))
        for r in C.read_table(ec["junctions"],["eligible1_bed","eligible2_bed"]):
            for k in ["eligible1_bed","eligible2_bed"]:
                p=path_of(r[k],Path(ec["junctions"]).parent)
                if p:deps.add(require_file(p,k))
    output=Path(cfg["output_dir"])
    if any(output==Path(p) or output in Path(p).parents for p in deps):
        raise ValueError("Output directory must not contain input files")
    # Also prohibit writing inside a patient result directory, even if an input
    # file was manually specified elsewhere.
    for ds in rows:
        root=path_of(ds.get("result_dir"),mf.parent)
        if root and (output==Path(root) or Path(root) in output.parents):
            raise ValueError("Use a separate thesis output directory outside patient result folders")
    return cfg,rows,sorted(deps)

def set_up_output(path):
    out=Path(path); out.mkdir(parents=True,exist_ok=True)
    marker=out/".thesis_downstream_output"
    if not marker.exists() and any(out.iterdir()):
        raise ValueError(f"Refusing nonempty unowned output directory: {out}")
    marker.write_text("SV-PIPELINE thesis downstream output\n")
    return out

def write(path,rows,fields): C.write_table(path,rows,fields)
def fields(rows,default):return list(rows[0]) if rows else default
def report_cds(ds,lens,scope):
    """Use externally generated mosdepth --thresholds 1,10,20 CDS-union BED."""
    path=ds.get("cds_thresholds_bed")
    if not path:return []
    data=defaultdict(list)
    with C.op(path) as f:
        # Mosdepth threshold BED has four BED columns and one count per threshold.
        h=next(f,"").rstrip("\n").split("\t")
        if len(h)!=7 or h[-3:]!=["1X","10X","20X"]:
            raise ValueError(f"{path}: expected mosdepth thresholds header and 1X,10X,20X")
        for line in f:
            if not line.strip():continue
            p=line.rstrip("\n").split("\t");c=C.chrom(p[0]);a,b=int(p[1]),int(p[2]);g=p[3].upper()
            if c not in lens or not 0<=a<b<=lens[c]:raise ValueError(f"{path}: invalid CDS region")
            counts=list(map(int,p[4:]))
            if len(counts)!=3 or not 0<=counts[2]<=counts[1]<=counts[0]<=b-a:raise ValueError("Invalid mosdepth threshold counts")
            # Cannot allocate threshold counts from an interval spanning targeted
            # and nontargeted regions. Require input CDS intervals clipped in advance.
            if C.span(C.intersect([(a,b)],scope.get(c,[])))!=b-a:raise ValueError("CDS threshold interval not entirely in target")
            data[g,c].append((a,b,counts))
    result=[]
    for (g,c),rows in data.items():
        rows.sort();n=sum(b-a for a,b,counts in rows)
        if C.span(C.merge([(a,b) for a,b,counts in rows]))!=n:raise ValueError(f"Overlapping CDS intervals for {g}; merge before mosdepth")
        result.append({"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"gene":g,"chrom":c,"assessed_cds_bp":n,
                       **{f"fraction_cds_ge_{t}x":sum(counts[i] for a,b,counts in rows)/n for i,t in enumerate((1,10,20))},
                       "measurement":"exact_breadth_of_supplied_CDS_intervals_only"})
    return result

def native_qc(ds):
    # Preserve the different counting definitions of the upstream reports.
    row={"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"platform":ds["platform"]}
    if ds.get("native_qc"):
        records=list(C.read_table(ds["native_qc"]))
        if len(records)!=1:raise ValueError("Expected one native QC summary row")
        r=records[0]
        if ds["platform"]=="srs":
            if r.get("sample") and r["sample"]!=ds["sample_name"]:raise ValueError("QC sample identity mismatch")
            row.update({f"SRS_{k}":r.get(k) for k in ["total_reads","mapped_reads","mapped_percent","qc_status","qc_flags"]})
        else:
            if r.get("SAMPLE") and r["SAMPLE"]!=ds["sample_name"]:raise ValueError("QC sample identity mismatch")
            row.update({f"Dorado_{k}":r.get(k) for k in ["READ_COUNT","TOTAL_BASES","YIELD_GBP","MEAN_READ_LENGTH","MEDIAN_READ_LENGTH","READ_N50","MEAN_QSCORE","MEDIAN_QSCORE","PASSING_READ_PERCENT"]})
    if ds.get("read_n50_summary"):
        for r in C.read_table(ds["read_n50_summary"],["metric","all_primary_reads"]):
            if r["metric"] in {"n_reads","total_bases","mean_read_length","median_read_length","N50"}:
                row["LRS_primary_"+r["metric"]]=r["all_primary_reads"]
    return row

def event_summary(ds,events):
    counts=Counter(e["SVTYPE"] for e in events)
    return [{"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"group":ds["group"],"platform":ds["platform"],"strategy":ds["strategy"],"type":t,"master_SV_ID_count":counts.get(t,0)} for t in C.TYPES]

def size_name(size):
    if size is None:return "unknown"
    if size<50:return "<50"
    for upper,name in [(500,"50-499"),(1000,"500-999"),(10000,"1-9.9kb"),(100000,"10-99.9kb"),(1000000,"100-999.9kb")]:
        if size<upper:return name
    return ">=1Mb"

def main(config):
    cfg,ds_list,deps=load(config);out=set_up_output(cfg["output_dir"])
    # Remove completion marker before rewriting; never delete existing patient data.
    done=out/"run_manifest.json"
    previous_files=[]
    if done.exists():
        previous_files=json.loads(done.read_text()).get("generated_outputs",[])
        done.unlink()
    # Restrict generated output history to known table/PDF paths; any old file
    # not regenerated will be listed rather than silently removed.
    before={str(p.relative_to(out)):p.stat().st_mtime_ns for p in out.rglob("*") if p.is_file()}
    lens=C.lengths(cfg["reference_fai"]);genes=C.read_bed(cfg["panel_bed"],lens,named=True)
    selected=set(cfg["selected_genes"]);panel_names={g for g,c in genes}
    selected_regions={key:ivs for key,ivs in genes.items() if key[0] in selected}
    qc=[];native=[];chrom_cov=[];gene_cov=[];cds=[];candidates=[];all_ev=[];event_counts=[];size_counts=[];chrom_counts=[];support_counts=[];afs=[];assoc_rows=[];availability=[];e_by={};scopes={};masks={};depths={};by_gene_snvs={}
    for ds in ds_list:
        id=ds["dataset_id"];scope=C.dataset_scope(ds,lens);scopes[id]=scope
        masks[id]=C.read_bed(ds["callable_bed"],lens) if ds.get("callable_bed") else None
        depth=C.Depth(ds.get("depth_bed"),lens);depths[id]=depth
        q,cc,gc=C.coverage_rows(ds,lens,scope,depth,genes);qc.append(q);native.append(native_qc(ds));chrom_cov+=cc;gene_cov+=gc;cds+=report_cds(ds,lens,scope)
        ev,can,assoc=C.read_results(ds,lens,selected);e_by[id]=ev;all_ev+=ev;candidates+=can
        evmap={e["SV_ID"]:e for e in ev}
        for e in ev:
            e["within_target_endpoints"]=C.event_in_scope(e,scope)
            e["panel_gene_count"]=len(e["genes"]&panel_names);e["gene_count"]=len(e["genes"])
        for ident,g,s in sorted(assoc):
            assoc_rows.append({"dataset_id":id,"patient_id":ds["patient_id"],"group":ds["group"],"platform":ds["platform"],"strategy":ds["strategy"],
                               "SV_ID":ident,"gene":g,"panel_status":s,"is_panel":g in panel_names,
                               "within_target_endpoints":evmap[ident]["within_target_endpoints"]})
        # Scope-limited calls counted separately from full-WGS calls; targeted
        # records whose endpoints fall outside enrichment are not included.
        eligible=ev if ds["strategy"]=="wgs" else [e for e in ev if e["within_target_endpoints"]]
        event_counts+=event_summary(ds,eligible)
        ccnt=Counter(e["CHROM"] for e in eligible if e["CHROM"] in lens)
        for c in lens:
            chrom_counts.append({"dataset_id":id,"chrom":c,"count":ccnt[c] if ds["strategy"]=="wgs" or scope.get(c) else None})
        for label,n in Counter(("unknown" if C.num(e.get("MAX_CALLER_READS")) is None else ">=5" if C.num(e["MAX_CALLER_READS"])>=5 else "<5",
                                "unknown" if C.num(e.get("CALLER_COUNT")) is None else "multiple" if C.num(e["CALLER_COUNT"])>=2 else "single_or_zero") for e in eligible).items():
            support_counts.append({"dataset_id":id,"support_class":label[0],"caller_count_class":label[1],"count":n})
        for (typ,sz),n in Counter((e["SVTYPE"],size_name(e["SV_SIZE_BP"])) for e in eligible).items():
            size_counts.append({"dataset_id":id,"type":typ,"size_class":sz,"count":n})
        for af,n in Counter(C.af_class(e) for e in eligible).items():afs.append({"dataset_id":id,"AF_category":af,"count":n})
        availability.append({"dataset_id":id,"patient_id":ds["patient_id"],"group":ds["group"],"platform":ds["platform"],"strategy":ds["strategy"],
                             **{k:"available" if ds.get(k) else "missing_or_not_requested" for k in OPTIONAL},
                             "master_total":len(ev),"in_scope_endpoint_count":sum(e["within_target_endpoints"] for e in ev)})
        scoped_regions={(g,c):C.intersect(ivs,scope.get(c,[])) for (g,c),ivs in selected_regions.items()}
        snvs=C.alt_snvs(ds.get("small_vcf"),scoped_regions,lens)
        by_gene_snvs[id]=snvs
        for r in snvs:r.update(dataset_id=id,patient_id=ds["patient_id"])
        print(f"{id}: {len(ev)} distinct master SV IDs; {len(eligible)} in reported landscape; {len(snvs)} selected-locus SNV associations")
    cov=out/"01_coverage";land=out/"02_SV_landscape";pa=out/"03_SRS_LRS_comparison";gene=out/"04_HON_candidate_genes"
    write(cov/"dataset_quality.tsv",qc,fields(qc,[]))
    native_fields=["dataset_id","patient_id","platform"]+sorted({k for r in native for k in r}-{ "dataset_id","patient_id","platform"})
    write(cov/"native_read_QC.tsv",native,native_fields)
    write(cov/"chromosome_coverage.tsv",chrom_cov,fields(chrom_cov,[]))
    write(cov/"HON_gene_body_coverage.tsv",gene_cov,fields(gene_cov,[]))
    write(cov/"CDS_breadth_if_supplied.tsv",cds,fields(cds,["dataset_id","patient_id","gene","chrom","assessed_cds_bp","fraction_cds_ge_1x","fraction_cds_ge_10x","fraction_cds_ge_20x","measurement"]))
    write(out/"input_availability.tsv",availability,fields(availability,[]))
    event_fields=["dataset_id","patient_id","group","platform","strategy"]+C.EVENT_FIELDS+["geometry_valid","within_target_endpoints","gene_count","panel_gene_count"]
    write(land/"master_events.tsv",all_ev,event_fields)
    write(land/"SV_type_counts.tsv",event_counts,fields(event_counts,[]))
    write(land/"SV_size_counts.tsv",size_counts,fields(size_counts,["dataset_id","type","size_class","count"]))
    write(land/"SV_chromosome_counts.tsv",chrom_counts,fields(chrom_counts,[]))
    write(land/"SV_support_counts.tsv",support_counts,fields(support_counts,["dataset_id","support_class","caller_count_class","count"]))
    write(land/"population_AF_counts.tsv",afs,fields(afs,["dataset_id","AF_category","count"]))
    write(land/"SV_gene_associations.tsv",assoc_rows,fields(assoc_rows,["dataset_id","patient_id","group","platform","strategy","SV_ID","gene","panel_status","is_panel","within_target_endpoints"]))
    # Recurrence counts kept within platform + recruitment group, WGS only.
    wgs_groups=defaultdict(list)
    for ds in ds_list:
        if ds["strategy"]=="wgs":wgs_groups[ds["group"],ds["platform"]].append(ds)
    recurrence=[]
    for (group,platform),dss in sorted(wgs_groups.items()):
        ids={d["dataset_id"] for d in dss}
        hits=defaultdict(set)
        for r in assoc_rows:
            if r["dataset_id"] in ids and r["within_target_endpoints"]:hits[r["gene"]].add(r["patient_id"])
        for g,patients in sorted(hits.items()):
            # The denominator is all available WGS patients, not validated
            # gene-callable patients; keep those two concepts separate.
            recurrence.append({"group":group,"platform":platform,"gene":g,"is_panel":g in panel_names,
                               "patients_with_association":len(patients),"available_WGS_patients":len(dss),
                               "patient_ids":";".join(sorted(patients)),"denominator_note":"available_not_gene_callable; overlap_not_disruption"})
    write(land/"recurrently_affected_genes.tsv",recurrence,fields(recurrence,["group","platform","gene","is_panel","patients_with_association","available_WGS_patients","patient_ids","denominator_note"]))
    matches=[];statuses=[];pair_summary=[];cross_patient=[]
    def cmp(a,b):
        x,y=a["dataset_id"],b["dataset_id"]
        return C.compare_events(e_by[x],e_by[y],(scopes[x],scopes[y]),(masks[x],masks[y]),cfg["matching"])
    for a,b in combinations(ds_list,2):
        if a["patient_id"]==b["patient_id"] and a["platform"]!=b["platform"]:
            if a["platform"]=="lrs":a,b=b,a
            x,y=a["dataset_id"],b["dataset_id"]
            m,s=cmp(a,b)
            keys={"patient_id":a["patient_id"],"SRS_dataset":x,"LRS_dataset":y}
            matches.extend({**keys,**r} for r in m)
            statuses.extend({**keys,**r} for r in s)
            for side,dss in [("left",a),("right",b)]:
                subset=[r for r in s if r["side"]==side];counts=Counter(r["status"] for r in subset)
                pair_summary.append({**keys,"platform":dss["platform"],"total_master_IDs":len(subset),
                                     **{k:counts[k] for k in ["unique_coordinate_match","ambiguous_match","no_coordinate_match","not_comparable","representation_unresolved"]},
                                     "endpoint_callability_known":sum(r["assessment_scope"]=="both_endpoint_masks" for r in subset),
                                     "interpretation":"no truth set; absence of match does not imply absence of variant"})
        elif cfg.get("cross_patient_coordinate_comparison",False) and a["patient_id"]!=b["patient_id"] and a["group"]==b["group"] and a["platform"]==b["platform"] and a["strategy"]==b["strategy"]=="wgs":
            m,s=cmp(a,b)
            cross_patient.extend({"group":a["group"],"platform":a["platform"],"left_dataset":a["dataset_id"],"right_dataset":b["dataset_id"],**r} for r in m)
    match_cols=["left_id","right_id","SVTYPE","bp1_delta","bp2_delta","left_reciprocal_overlap","right_reciprocal_overlap","size_similarity","left_endpoint_scope","right_endpoint_scope","interpretation"]
    write(pa/"paired_coordinate_matches.tsv",matches,["patient_id","SRS_dataset","LRS_dataset"]+match_cols)
    write(pa/"paired_event_status.tsv",statuses,["patient_id","SRS_dataset","LRS_dataset","side","dataset_id","SV_ID","SVTYPE","status","assessment_scope","candidate_count","candidate_ids"])
    write(pa/"paired_summary.tsv",pair_summary,fields(pair_summary,["patient_id","SRS_dataset","LRS_dataset","platform","total_master_IDs","unique_coordinate_match","ambiguous_match","no_coordinate_match","not_comparable","representation_unresolved","endpoint_callability_known","interpretation"]))
    write(land/"cross_patient_coordinate_matches.tsv",cross_patient,["group","platform","left_dataset","right_dataset"]+match_cols)
    write(gene/"selected_and_priority_candidates.tsv",candidates,["dataset_id","patient_id","group"]+C.CANDIDATE_COLUMNS)
    gene_snvs=[r for v in by_gene_snvs.values() for r in v]
    write(gene/"selected_locus_SNVs.tsv",gene_snvs,["dataset_id","patient_id","gene","chrom","pos","REF","ALT","GT","DP","GQ","AD_ref","AD_alt","VAF","PS"])
    # Every requested locus gets an explicit status; missing from BED is not negative.
    status=[]
    for ds in ds_list:
        for g in sorted(selected):
            obs=[r for r in gene_cov if r["dataset_id"]==ds["dataset_id"] and r["gene"]==g]
            status.append({"dataset_id":ds["dataset_id"],"gene":g,"coverage_scope":";".join(r["scope"] for r in obs) if obs else "missing_panel_BED",
                           "candidate_rows":sum(r["dataset_id"]==ds["dataset_id"] and r["GENE"].upper()==g for r in candidates),
                           "eligible_SNV_rows":sum(r["gene"]==g for r in by_gene_snvs[ds["dataset_id"]]) if ds.get("small_vcf") else None,
                           "interpretation":"no calls or low coverage is not a negative result"})
    write(gene/"selected_locus_status.tsv",status,fields(status,[]))
    figures.summary(out,ds_list,chrom_cov,gene_cov,selected,event_counts,pair_summary,size_counts,chrom_counts)
    if cfg.get("plot_selected_loci",True):
        for ds in ds_list:
            id=ds["dataset_id"]
            figures.loci(gene,ds,selected_regions,scopes[id],depths[id],by_gene_snvs[id],e_by[id],lens)
    enrich_results=enrichment.run(cfg["enrichment"],lens,out/"05_breakpoint_enrichment")
    figures.enrichment_plot(out/"05_breakpoint_enrichment",enrich_results)
    # No clinical data committed; local manifest records exact input paths and metadata.
    generated=sorted(str(p.relative_to(out)) for p in out.rglob("*") if p.is_file() and p.suffix in {".tsv",".pdf"} and before.get(str(p.relative_to(out))) != p.stat().st_mtime_ns)
    stale=sorted(set(previous_files)-set(generated))
    write(out/"stale_previous_outputs.tsv",[{"path":p,"status":"previous_run_not_regenerated"} for p in stale],["path","status"])
    if stale: print(f"WARNING: {len(stale)} previous outputs not regenerated; see stale_previous_outputs.tsv. Use a new output directory for changed datasets.")
    report={"schema":1,"generated_outputs":generated,"previous_outputs_not_regenerated":stale,"datasets":len(ds_list),"unique_patients":len({d["patient_id"] for d in ds_list}),
            "parameters":cfg,"input_files":[{"path":p,"size":Path(p).stat().st_size,"mtime_ns":Path(p).stat().st_mtime_ns} for p in deps],
            "note":"Synthetic software tests are not clinical validation; counts are distinct master records, not independent diagnoses."}
    with tempfile.NamedTemporaryFile(mode="w",dir=out,delete=False) as f:
        json.dump(report,f,indent=2);tmp=f.name
    os.replace(tmp,done)
    print(f"Finished: {len(ds_list)} datasets, {report['unique_patients']} unique patients -> {out}")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--config",required=True);p.add_argument("--validate",action="store_true")
    args=p.parse_args()
    if args.validate:
        cfg,rows,deps=load(args.config)
        print(f"Validated {len(rows)} dataset entries, {len(deps)} input files; no patient analysis executed.")
        for d in rows:print(d["dataset_id"],d["platform"],d["strategy"],"missing optional:",", ".join(k for k in OPTIONAL if not d.get(k)) or "none")
    else:main(args.config)
