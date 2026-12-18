#!/usr/bin/env python3
"""Optional cross-patient call matching, with pairwise edges and non-transitive groups."""
import argparse,itertools
from collections import defaultdict,Counter
from common import *
from style import *
import numpy as np

def eligible(r,cfg):
    if r["FILTER"] not in {"PASS","."} and not cfg["include_failed"]:return False
    if r["FILTER"]=="." and not cfg["include_unfiltered"]:return False
    return (r["SVTYPE"] in {"DEL","DUP","INV","CNV"} and r["GEOMETRY"]=="INTERVAL") or (r["SVTYPE"]=="INS" and r["GEOMETRY"]=="POINT") or (r["SVTYPE"]=="BND" and r["GEOMETRY"]=="BREAKEND_PAIR")

def coordinates(r):
    if r["SVTYPE"]=="BND":
        a,b=sorted([(r["CHROM"],int(r["POS"])),(r["CHR2"],int(r["POS2"]))])
        return (r["SVTYPE"],a[0],b[0]),a[1],b[1]
    if r["SVTYPE"]=="INS":return (r["SVTYPE"],r["CHROM"],"."),int(r["POS"]),int(r["POS"])
    return (r["SVTYPE"],r["CHROM"],"."),int(r["START0"]),int(r["END0"])

def match(a,b,cfg):
    k,s,e=coordinates(a);k2,t,f=coordinates(b)
    if k!=k2:return None
    d1,d2=abs(s-t),abs(e-f);dist=cfg["breakpoint_distance_bp"];rec=None
    if k[0]=="BND":ok=d1<=dist and d2<=dist;method="BOTH_ENDPOINTS"
    elif k[0]=="INS":
        n,m=num(a["SIZE_BP"]),num(b["SIZE_BP"]);ratio=min(n,m)/max(n,m) if n and m else None
        ok=d1<=dist and (ratio is None or ratio>=cfg["min_insertion_size_ratio"]);method="ANCHOR_AND_SIZE" if ratio is not None else "ANCHOR_SIZE_UNKNOWN"
    else:
        o=overlap(s,e,t,f);rec=min(o/(e-s),o/(f-t));ro=rec>=cfg["reciprocal_overlap"];bp=d1<=dist and d2<=dist
        mode=cfg["interval_match"];ok={"reciprocal":ro,"breakpoint":bp,"either":ro or bp,"both":ro and bp}[mode];method="RECIPROCAL_AND_BREAKPOINT" if ro and bp else "RECIPROCAL" if ro else "BREAKPOINT"
    return dict(METHOD=method,RECIPROCAL_OVERLAP=rec,ENDPOINT1_DISTANCE=d1,ENDPOINT2_DISTANCE=d2) if ok else None

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--manifest",required=True);p.add_argument("--root",required=True);p.add_argument("--out",required=True)
    a=p.parse_args();m=load_json(a.manifest);cfg=m["shared"];samples=list(m["samples"]);out=Path(a.out);out.mkdir(parents=True,exist_ok=True);groups=defaultdict(list);nodes={}
    if not 0<cfg["reciprocal_overlap"]<=1 or not 0<=cfg["min_insertion_size_ratio"]<=1 or cfg["breakpoint_distance_bp"]<0:raise ValueError("Invalid shared-SV thresholds")
    for sample in samples:
        for r in tsv_rows(Path(a.root)/"patients"/sample/"sv"/"sv_overview.tsv"):
            if not eligible(r,cfg):continue
            k,s,e=coordinates(r);node=(sample,r["EVENT_ID"]);nodes[node]=r;groups[k].append((s,e,node))
    edges=[];adj=defaultdict(set)
    for k,items in groups.items():
        active=[]
        for s,e,node in sorted(items):
            active=[(t,f,v) for t,f,v in active if (f if k[0] not in {"INS","BND"} else t)+cfg["breakpoint_distance_bp"]>=s]
            for t,f,v in active:
                if node[0]==v[0]:continue
                rr=match(nodes[node],nodes[v],cfg)
                if rr:
                    adj[node].add(v);adj[v].add(node);edges.append(dict(SAMPLE_A=v[0],EVENT_A=v[1],SAMPLE_B=node[0],EVENT_B=node[1],SVTYPE=k[0],**rr))
            active.append((s,e,node))
    # Deterministic complete-link partition: no transitive chaining or duplicate patients.
    remaining=set(adj);matrix=[];members=[]
    for seed in sorted(adj,key=lambda v:(-len(adj[v]),v)):
        if seed not in remaining:continue
        cluster=[seed];used={seed[0]};candidates=adj[seed]&remaining
        for v in sorted(candidates,key=lambda v:(-len(adj[v]),v)):
            if v[0] not in used and all(v in adj[u] for u in cluster):cluster.append(v);used.add(v[0])
        remaining.difference_update(cluster)
        if len(cluster)<2:continue
        name=f"SHARED_{len(matrix)+1:06d}";r=nodes[seed];matrix.append(dict(CLUSTER=name,SVTYPE=r["SVTYPE"],CHROM=r["CHROM"],REPRESENTATIVE_POS=r["POS"],PATIENT_COUNT=len(used),**{s:int(s in used) for s in samples}))
        for v in cluster:members.append(dict(CLUSTER=name,SAMPLE=v[0],EVENT_ID=v[1],SV_ID=nodes[v]["SV_ID"]))
    write_tsv(out/"pairwise_matches.tsv",["SAMPLE_A","EVENT_A","SAMPLE_B","EVENT_B","SVTYPE","METHOD","RECIPROCAL_OVERLAP","ENDPOINT1_DISTANCE","ENDPOINT2_DISTANCE"],edges)
    write_tsv(out/"presence_absence.tsv",["CLUSTER","SVTYPE","CHROM","REPRESENTATIVE_POS","PATIENT_COUNT"]+samples,matrix)
    write_tsv(out/"cluster_members.tsv",["CLUSTER","SAMPLE","EVENT_ID","SV_ID"],members)
    style();patterns=Counter(tuple(s for s in samples if r[s]) for r in matrix);top=patterns.most_common(20)
    fig,ax=plt.subplots(figsize=(max(8,min(14,len(top)*.6+4)),5),layout="constrained")
    if top:
        x=np.arange(len(top));ax.bar(x,[n for _,n in top],color="#0072B2");ax.set_xticks(x,[" + ".join(p) for p,_ in top],rotation=45,ha="right",fontsize=9);ax.set_ylabel("Shared call groups");grid(ax)
    else:ax.text(.5,.5,"No recurrent groups under the configured matching criteria",transform=ax.transAxes,ha="center");ax.set_xticks([]);ax.set_yticks([])
    ax.set_title("Shared structural variants  |  top 20 patient combinations\n0 = no matched retained call; not confirmed biological absence",fontsize=13)
    save(fig,out/"shared_sv_overlap.pdf")
if __name__=="__main__":main()
