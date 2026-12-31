"""Vector PDF summaries; no figures for unavailable measurements."""
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from core import TYPES, CHROMS, intersect, span, endpoints

COLORS={"DEL":"#4477AA","DUP":"#EE7733","INS":"#228833","INV":"#AA3377","BND":"#CCBB44","CNV":"#66CCEE","OTHER":"#999999"}
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})

def save(fig,path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,bbox_inches="tight");plt.close(fig)

def heatmap(rows,ids,keys,key,value,path,title,unit):
    if not ids or not keys:return
    vals={(r["dataset_id"],r[key]):r.get(value) for r in rows}
    mat=np.full((len(ids),len(keys)),np.nan)
    for i,x in enumerate(ids):
        for j,y in enumerate(keys):
            v=vals.get((x,y))
            if v is not None:mat[i,j]=v
    if not np.isfinite(mat).any():return
    fig,ax=plt.subplots(figsize=(max(6,len(keys)*.43),max(2.4,len(ids)*.38+1.6)),layout="constrained")
    cm=plt.get_cmap("viridis").copy();cm.set_bad("#d9d9d9")
    im=ax.imshow(np.ma.masked_invalid(mat),aspect="auto",cmap=cm,vmin=0)
    ax.set_xticks(range(len(keys)),keys,rotation=55,ha="right")
    ax.set_yticks(range(len(ids)),ids);ax.set_title(title+"\nGrey = not measured or outside target")
    fig.colorbar(im,ax=ax,label=unit,shrink=.8);save(fig,path)

def summary(out,datasets,chrom_cov,gene_cov,selected,event_counts,pair_summary,size_counts=None,chrom_counts=None):
    ids=[d["dataset_id"] for d in datasets]
    # Do not mix partial target means with full chromosome means in a WGS heatmap.
    full=[r for r in chrom_cov if r["scope"]=="full_target"]
    heatmap(full,ids,[c for c in CHROMS if any(r["chrom"]==c for r in full)],"chrom","mean_depth",out/"01_coverage/chromosome_coverage.pdf","Whole-chromosome coverage (fully targeted chromosomes)","Mean depth (×)")
    gc=[r for r in gene_cov if r["gene"] in selected and r["scope"]=="full_target" and r["gene_bp"]==r["bp_with_depth_bins"]]
    heatmap(gc,ids,sorted(selected),"gene","approx_mean_depth",out/"01_coverage/selected_gene_coverage.pdf","Selected loci: approximate gene-body depth","Mean depth (×), binned")
    by={(r["dataset_id"],r["type"]):r["master_SV_ID_count"] for r in event_counts}
    scopes=[("wgs","WGS master records"),("targeted","Targeted datasets: both endpoints in target")]
    for strat,title in scopes:
        ss=[d["dataset_id"] for d in datasets if (d["strategy"]=="wgs")==(strat=="wgs")]
        if not ss:continue
        fig,ax=plt.subplots(figsize=(max(6,len(ss)*.72),4),layout="constrained")
        bottom=np.zeros(len(ss))
        for t in TYPES:
            v=np.array([by.get((i,t),0) for i in ss]);ax.bar(ss,v,bottom=bottom,color=COLORS[t],label=t);bottom+=v
        ax.set_ylabel("Distinct master SV IDs");ax.set_title(title);ax.tick_params(axis="x",rotation=45)
        ax.legend(ncol=4,frameon=False);save(fig,out/f"02_SV_landscape/{strat}_SV_types.pdf")
    if size_counts:
        ss=[d["dataset_id"] for d in datasets if d["strategy"]=="wgs"]
        sizes=["50-499","500-999","1-9.9kb","10-99.9kb","100-999.9kb",">=1Mb","<50","unknown"]
        if ss:
            vals=defaultdict(int)
            for r in size_counts:vals[r["dataset_id"],r["size_class"]]+=r["count"]
            fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
            for x in ss:ax.plot(sizes,[vals[x,s] for s in sizes],marker="o",label=x)
            ax.set_yscale("symlog",linthresh=1);ax.set(title="WGS SV size classes (unknown lengths retained)",ylabel="Distinct master SV IDs")
            ax.tick_params(axis="x",rotation=35);ax.legend(frameon=False,fontsize=7)
            save(fig,out/"02_SV_landscape/WGS_SV_sizes.pdf")
    if chrom_counts:
        ss=[d["dataset_id"] for d in datasets if d["strategy"]=="wgs"]
        heatmap(chrom_counts,ss,[c for c in CHROMS if any(r["chrom"]==c for r in chrom_counts)],"chrom","count",out/"02_SV_landscape/WGS_SV_chromosomes.pdf","WGS master SV start chromosome","Distinct master SV IDs")
    if pair_summary:
        names=[f"{r['patient_id']} | {r['platform']}\n{r['SRS_dataset']} vs {r['LRS_dataset']}" for r in pair_summary]
        fig,ax=plt.subplots(figsize=(max(7,len(names)*1.6),4.8),layout="constrained")
        bottom=np.zeros(len(names))
        for field,label,color in [("unique_coordinate_match","Unique coordinate candidate","#4477AA"),("ambiguous_match","Ambiguous","#CCBB44"),("no_coordinate_match","No coordinate match","#EE7733"),("not_comparable","Outside common scope / invalid","#BBBBBB"),("representation_unresolved","Unresolved representation","#777777")]:
            v=np.array([r[field] for r in pair_summary]);ax.bar(range(len(names)),v,bottom=bottom,label=label,color=color);bottom+=v
        ax.set_xticks(range(len(names)),names,rotation=25,ha="right");ax.set(title="Within-patient SRS/LRS coordinate agreement (not sensitivity)",ylabel="Master SV IDs");ax.legend(frameon=False,fontsize=8)
        save(fig,out/"03_SRS_LRS_comparison/paired_comparison.pdf")

def loci(out,ds,regions,scope,depth,snvs,events,lens):
    pages=[(g,c,ivs) for (g,c),ivs in regions.items() if intersect(ivs,scope.get(c,[]))]
    if not pages:return
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with PdfPages(out/f"{ds['dataset_id']}_selected_loci.pdf") as pdf:
        for g,c,ivs in pages:
            l=max(0,min(a for a,b in ivs)-10000);r=min(lens[c],max(b for a,b in ivs)+10000)
            fig,axs=plt.subplots(3,1,sharex=True,figsize=(8,5.1),height_ratios=[2,2,1.3],layout="constrained")
            dd=list(depth.bins(c,l,r))
            for a,b,d in dd:
                # Off-target depth is not displayed as on-target evidence.
                for x,y in intersect([(a,b)],scope.get(c,[])):
                    axs[0].hlines(d,x/1e6,y/1e6,color="#4477AA",lw=1.4)
            if not any(intersect([(a,b)],scope.get(c,[])) for a,b,d in dd):
                axs[0].text(.5,.5,"No measured depth bins",transform=axs[0].transAxes,ha="center")
            axs[0].set_ylabel("Binned depth (×)")
            s=[x for x in snvs if x["gene"]==g and x["chrom"]==c]
            if s:axs[1].scatter([x["pos"]/1e6 for x in s],[x["VAF"] for x in s],s=7,color="#228833",alpha=.7,rasterized=True)
            else:axs[1].text(.5,.5,"No eligible called SNVs / input unavailable",transform=axs[1].transAxes,ha="center",fontsize=8)
            axs[1].axhline(.5,ls="--",lw=.6,color="#aaa");axs[1].set(ylim=(-.04,1.04),ylabel="ALT read fraction")
            ymax=1
            for a,b in ivs:axs[2].hlines(0,a/1e6,b/1e6,lw=5,color="#64748b")
            ne=0
            for e in events:
                if not e["geometry_valid"]:continue
                k=e["SVTYPE"];color=COLORS.get(k,"#777")
                if e["CHROM"]==c and k in {"DEL","DUP","CNV","INV"} and e["START"]<=r and e["END"]>=l:
                    ne+=1;axs[2].hlines(ne,max(l,e["START"]-1)/1e6,min(r,e["END"])/1e6,lw=2,color=color)
                elif any(cc==c and l<=p<r for cc,p in endpoints(e)):
                    ne+=1
                    axs[2].scatter([p/1e6 for cc,p in endpoints(e) if cc==c and l<=p<r],[ne]*sum(cc==c and l<=p<r for cc,p in endpoints(e)),marker="|",s=35,color=color)
            axs[2].set(yticks=[],ylabel="Gene / SVs",xlabel=f"{c} position (Mb)",xlim=(l/1e6,r/1e6),ylim=(-.5,max(1,ne)+.5))
            for ax in axs:
                for a,b in ivs:ax.axvspan(a/1e6,b/1e6,color="#64748b",alpha=.07,zorder=-2)
            fig.suptitle(f"{ds['dataset_id']} | {g} — descriptive evidence, not LOH or copy-number diagnosis",fontsize=10)
            pdf.savefig(fig);plt.close(fig)

def enrichment_plot(out,rows):
    valid=[r for r in rows if r.get("status")=="exploratory_conditional_null"]
    if not valid:return
    fig,ax=plt.subplots(figsize=(max(5,len(valid)*1.4),3.7),layout="constrained")
    x=np.arange(len(valid));ax.bar(x-.18,[r["observed_units"] for r in valid],width=.36,label="Observed",color="#4477AA")
    ax.bar(x+.18,[r["expected_units"] for r in valid],width=.36,label="Matched-null expectation",color="#BBBBBB")
    ax.set_xticks(x,[r["feature"] for r in valid],rotation=30,ha="right");ax.set_ylabel("Independent units with breakpoint overlap")
    ax.set_title("Exploratory breakpoint feature overlap");ax.legend(frameon=False);save(fig,Path(out)/"breakpoint_enrichment.pdf")
