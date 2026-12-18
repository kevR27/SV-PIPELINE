#!/usr/bin/env python3
"""One row per merged VCF record; preserve unsupported and invalid calls visibly."""
import argparse, re
from collections import Counter, defaultdict
from common import *
from style import *
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

FIELDS="""EVENT_ID SV_ID CHROM POS END CHR2 POS2 SVTYPE SIZE_BP START0 END0 GEOMETRY FILTER QUAL GT GT_STATUS CALLERS CALLER_COUNT CALLER_SUPPORT_CLASS SUPPORT_SOURCE MAX_CALLER_READS DEPTH_RATIO DEPTH_QUALITY DEPTH_SUPPORT_CLASS BLACKLIST_STATUS AF_STATUS POPULATION_AF""".split()

def lookup(path):
    out=defaultdict(list)
    if path:
        for r in tsv_rows(path):
            if known(r.get("SV_ID")):out[r["SV_ID"]].append(r)
    return {k:v[0] for k,v in out.items() if len(v)==1}

def records(paths,sample,alias,lengths,order,context):
    counts=Counter(a[2] for a,_ in read_vcf(paths["sv"],sample,alias,strict_single=False)); support=lookup(paths.get("caller_support"))
    projection=lookup(paths.get("genotype_projection")); annotations=lookup(context)
    for i,(a,fmt) in enumerate(read_vcf(paths["sv"],sample,alias,strict_single=False),1):
        c,p,id_,ref,alt,qual,flt,inf= a[:8]; c=chrom(c);p=int(p)
        info=split_info(inf); t=canonical_type(info,alt); end=integer(info.get("END")); size=integer(str(info.get("SVLEN","")).split(",")[0])
        b,d=p-1,p; geometry="POINT";c2=".";p2=None
        if t=="BND":
            match=re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]",alt)
            if match:c2,p2=chrom(match[1]),int(match[2])
            else:c2,p2=chrom(info.get("CHR2",".")),integer(info.get("POS2"))
            size=None;geometry="BREAKEND_PAIR" if known(c2) and p2 and 0<p2<=lengths.get(c2,0) else "UNRESOLVED_BREAKEND"
        elif t in {"DEL","DUP","INV","CNV"}:
            if end is not None and end>p:
                b,d=(p,end) if t=="DEL" and alt.startswith("<") else (p-1,end)
                geometry="INTERVAL"
                if size is None:size=d-b
            else:geometry="INVALID_INTERVAL";b=d=None
        elif t=="INS":
            if size is None and not alt.startswith("<") and "," not in alt:size=max(0,len(alt)-len(ref))
        if b is not None and (c not in lengths or not 0<=b<d<=lengths[c]):
            b=d=None;geometry="INVALID_OR_NONCANONICAL"
        eid=f"{id_ if known(id_) else 'record'}@{i}"
        s=support.get(id_,{}) if counts[id_]==1 else {}; g=projection.get(id_,{}) if counts[id_]==1 else {};ctx=annotations.get(id_,{}) if counts[id_]==1 else {}
        callers=s.get("CALLERS","."); n=integer(s.get("CALLER_COUNT"));source="CALLER_SUMMARY" if s else "."
        vec=info.get("SUPP_VEC","")
        if not s and len(vec)==len(order) and set(vec)<={"0","1"}:
            callers=";".join(x for x,v in zip(order,vec) if v=="1");n=vec.count("1");source="JASMINE_SUPP_VEC"
        if n is None:n=integer(info.get("SUPP"))
        if source=="." and n is not None:source="JASMINE_SUPP"
        gt=g.get("PROJECTED_GT") if g else fmt.get("GT",".")
        gtstatus=g.get("GT_STATUS",".") if g else "MERGED_FORMAT_UNVERIFIED" if gt_alleles(gt) else "NO_USABLE_GT"
        row=dict(EVENT_ID=eid,SV_ID=id_,CHROM=c,POS=p,END=end,CHR2=c2,POS2=p2,SVTYPE=t,SIZE_BP=abs(size) if size not in (None,0) else None,START0=b,END0=d,GEOMETRY=geometry,FILTER=flt,QUAL=qual,GT=gt,GT_STATUS=gtstatus,CALLERS=callers,CALLER_COUNT=n,CALLER_SUPPORT_CLASS=s.get("CALLER_SUPPORT_CLASS","."),SUPPORT_SOURCE=source)
        row.update({k:ctx.get(k,".") for k in FIELDS[-7:]})
        yield row

def plot(rows,lengths,sample,path,minsize):
    style();types=sorted({r["SVTYPE"] for r in rows},key=lambda t:(list(COLORS).index(t) if t in COLORS else 99,t))
    color=lambda t:COLORS.get(t,COLORS["OTHER"])
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout="constrained")
    fig.suptitle(f"{sample}  |  Structural variation",fontsize=17,fontweight="bold")
    counts=Counter(r["SVTYPE"] for r in rows)
    ax[0,0].bar(types,[counts[t] for t in types],color=[color(t) for t in types]);ax[0,0].set(title="A  •  SV calls by class",ylabel="Merged VCF records");grid(ax[0,0])
    sizes=[(r["SVTYPE"],r["SIZE_BP"]) for r in rows if r["SIZE_BP"] and r["GEOMETRY"] in {"INTERVAL","POINT"}]
    if sizes:
        lo=min(0,np.log10(min(s for _,s in sizes)));hi=max(lo+1,np.log10(max(s for _,s in sizes)))
        bins=np.logspace(lo,hi+.001,32)
        for t in types:
            values=[s for tt,s in sizes if tt==t]
            if values:ax[0,1].hist(values,bins=bins,histtype="step",linewidth=2,color=color(t),label=t)
        ax[0,1].set_xscale("log");ax[0,1].legend(ncol=3,fontsize=8)
    ax[0,1].set(title="B  •  SV size distribution",xlabel="Reported length (bp)",ylabel="Records");grid(ax[0,1])
    cs=list(lengths);x=np.arange(len(cs));bottom=np.zeros(len(cs))
    for t in types:
        n=np.array([sum(r["CHROM"]==c and r["SVTYPE"]==t for r in rows) for c in cs])
        ax[1,0].bar(x,n,bottom=bottom,color=color(t),label=t,width=.86);bottom+=n
    ax[1,0].set_xticks(x,[c[3:] for c in cs],fontsize=8);ax[1,0].set(title="C  •  Chromosomal distribution",xlabel="Local chromosome",ylabel="Records");grid(ax[1,0]);ax[1,0].legend(ncol=3,fontsize=8)
    counter=Counter(str(r["CALLER_COUNT"]) if r["CALLER_COUNT"] is not None else "Unknown" for r in rows);labels=sorted(counter,key=lambda s:(s=="Unknown",s))
    ax[1,1].bar(labels,[counter[k] for k in labels],color="#527A96");ax[1,1].set(title="D  •  Caller agreement",xlabel="Supporting callers (not reads)",ylabel="Records");grid(ax[1,1])
    for axis in ax.flat:axis.yaxis.set_major_locator(MaxNLocator(integer=True))
    with PdfPages(path) as pdf:
        pdf.savefig(fig,dpi=600);plt.close(fig)
        fig,ax=plt.subplots(figsize=(10,10),subplot_kw={"projection":"polar"},layout="constrained")
        total=sum(lengths.values());gap=.018;available=2*np.pi-gap*len(cs);offsets={};theta=0
        for c in cs:
            span=available*lengths[c]/total;offsets[c]=(theta,span);ax.bar(theta+span/2,.055,width=span,bottom=.93,color="#587083",edgecolor="white",linewidth=.5)
            ax.text(theta+span/2,1.055,c[3:],ha="center",va="center",fontsize=9);theta+=span+gap
        def angle(c,p):return offsets[c][0]+offsets[c][1]*p/lengths[c]
        seen=set()
        for r in rows:
            c,t=r["CHROM"],r["SVTYPE"];b,e=r["START0"],r["END0"]
            if c not in offsets or b is None:continue
            if t=="BND" and r["GEOMETRY"]=="BREAKEND_PAIR":
                c2,p2=r["CHR2"],r["POS2"];k=tuple(sorted([(c,r["POS"]),(c2,p2)]))
                if k in seen:continue
                seen.add(k);a1,a2=angle(c,b),angle(c2,p2-1);delta=(a2-a1+np.pi)%(2*np.pi)-np.pi
                u=np.linspace(0,1,80);ax.plot(a1+u*delta,.87*(1-.65*np.sin(np.pi*u)),color=color(t),alpha=.28,lw=.6)
            elif r["GEOMETRY"]=="INTERVAL" and (r["SIZE_BP"] or 0)>=minsize:
                a1,a2=angle(c,b),angle(c,e);ax.plot([a1,a2],[.895,.895],color=color(t),lw=2,solid_capstyle="butt")
        ax.set_ylim(0,1.12);ax.set_axis_off();ax.set_theta_direction(-1);ax.set_theta_offset(np.pi/2)
        ax.set_title(f"{sample}  |  Genome-wide SV map\nIntervals ≥ {minsize:,} bp; resolved breakend links",pad=18,fontsize=15)
        ax.legend(handles=[Line2D([0],[0],color=color(t),lw=3,label=t) for t in types],loc="lower center",bbox_to_anchor=(.5,-.05),ncol=5,fontsize=10)
        pdf.savefig(fig,dpi=600);plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--manifest",required=True);p.add_argument("--sample",required=True);p.add_argument("--context",required=True);p.add_argument("--table",required=True);p.add_argument("--plot",required=True)
    a=p.parse_args();m=load_json(a.manifest);lengths=fai_lengths(m["reference_fai"])
    rows=list(records(m["samples"][a.sample],a.sample,m["vcf_sample_names"].get(a.sample),lengths,m["caller_order"],a.context))
    write_tsv(a.table,FIELDS,rows);Path(a.plot).parent.mkdir(parents=True,exist_ok=True);plot(rows,lengths,a.sample,a.plot,m["circos_min_sv_bp"])
if __name__=="__main__":main()
