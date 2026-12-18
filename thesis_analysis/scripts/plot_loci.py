#!/usr/bin/env python3
"""Publication-style locus PDF, one page per patient, one file per gene."""
import argparse
from common import *
from style import *
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("manifest","loci","features","gene","out","root"):p.add_argument("--"+x,required=True)
    a=p.parse_args();cfg=load_json(a.manifest);g=next(r for r in tsv_rows(a.loci) if r["GENE"]==a.gene)
    features=[r for r in tsv_rows(a.features) if r["GENE"]==a.gene and r["PRIMARY"]=="1"]
    c=g["CHROM"];s,e=int(g["LOCUS_START0"]),int(g["LOCUS_END0"]);gs,ge=int(g["GENE_START0"]),int(g["GENE_END0"]);ps,pe=int(g["PROMOTER_START0"]),int(g["PROMOTER_END0"])
    style();Path(a.out).parent.mkdir(parents=True,exist_ok=True)
    with PdfPages(a.out) as pdf:
        for sample in cfg["samples"]:
            root=Path(a.root)/"patients"/sample;lp=root/"loci"
            row=next(r for r in tsv_rows(lp/"gene_summary.tsv") if r["GENE"]==a.gene)
            markers=[r for r in tsv_rows(lp/"snp_markers.tsv.gz") if r["GENE"]==a.gene]
            depth=[r for r in tsv_rows(lp/"depth_bins.tsv") if r["GENE"]==a.gene]
            lof=[r for r in tsv_rows(lp/"small_lof_evidence.tsv") if r["GENE"]==a.gene and r["MATCH_STATUS"]=="MATCHED" and r["QC"]=="PASS" and set(r["CONSEQUENCE"].split(";"))-{"start_lost"}]
            candidate_ids={r["EVENT_ID"] for r in tsv_rows(lp/"sv_gene_evidence.tsv") if r["GENE"]==a.gene}
            sv=[r for r in tsv_rows(root/"sv"/"sv_overview.tsv") if r["EVENT_ID"] in candidate_ids]
            fig,axs=plt.subplots(4,1,figsize=(12,9),sharex=True,gridspec_kw={"height_ratios":[2.3,1.8,2.1,1.]},layout="constrained")
            fig.suptitle(f"{a.gene}  |  {sample}\n{c}:{gs+1:,}–{ge:,}  •  GRCh38  •  {row['PRIMARY_TRANSCRIPT']}",fontsize=15,fontweight="bold")
            for ax in axs:
                ax.axvspan(gs+1,ge,color="#DFEAF1",alpha=.38,zorder=0)
                ax.set_xlim(s+1,e);ax.grid(axis="x",color="#E8EDF2",linewidth=.6)
            ax=axs[0]
            for state,color in [("HET","#0072B2"),("HOM_ALT","#D55E00")]:
                data=[(int(r["POS"]),num(r["AF"])) for r in markers if r["QC"]=="PASS" and r["STATE"]==state and num(r["AF"]) is not None]
                if data:ax.scatter(*zip(*data),s=16,color=color,alpha=.72,edgecolors="none",label="Heterozygous" if state=="HET" else "Homozygous alternate",rasterized=True)
            ax.axhline(.5,ls="--",lw=.8,color="#9CAAB5");ax.set(ylim=(-.06,1.08),ylabel="Alternate allele fraction",title="A  •  Clair3 SNPs passing quality filters");grid(ax)
            if ax.collections:ax.legend(loc="lower left",ncol=2,fontsize=9)
            else:ax.text(.5,.5,"No qualifying SNPs with allele counts",transform=ax.transAxes,ha="center")
            ax=axs[1]
            for r in depth:ax.hlines(float(r["DEPTH"]),max(s+1,int(r["START0"])+1),min(e,int(r["END0"])),color="#009E73",linewidth=2)
            baseline=num(row["FLANK_DEPTH_MEAN"])
            if baseline is not None:ax.axhline(baseline,ls="--",color="#697887",label="Flanking mean");ax.legend(loc="upper right",fontsize=9)
            if depth:ax.set_ylim(bottom=0)
            else:ax.text(.5,.5,"Measured depth unavailable",transform=ax.transAxes,ha="center")
            ax.set(title="B  •  Existing mosdepth bins",ylabel="Depth (×)");grid(ax)
            ax=axs[2];levels=[];displayed=set()
            for r in sorted(sv,key=lambda r:(integer(r["POS"]) or 0,r["EVENT_ID"])):
                t=r["SVTYPE"];color=COLORS.get(t,COLORS["OTHER"]);start=integer(r["START0"]);end=integer(r["END0"])
                spans=[]
                if r["CHROM"]==c and start is not None and end is not None:
                    if t=="INV" and r["GEOMETRY"]=="INTERVAL":spans.extend([(start+1,start+1),(end,end)])
                    elif r["GEOMETRY"]=="INTERVAL":spans.append((start+1,end))
                    else:spans.append((start+1,start+1))
                if r["CHR2"]==c and integer(r["POS2"]):spans.append((int(r["POS2"]),int(r["POS2"])))
                for b,d in spans:
                    if d<s+1 or b>e:continue
                    b,d=max(s+1,b),min(e,d);pad=max(1,(e-s)*.018)
                    level=next((i for i,v in enumerate(levels) if all(d+pad<x or b-pad>y for x,y in v)),len(levels))
                    if level==len(levels):levels.append([])
                    levels[level].append((b,d));displayed.add(t)
                    if b==d:ax.scatter(b,level+1,marker="D",s=27,color=color,alpha=.85)
                    else:ax.hlines(level+1,b,d,linewidth=4,color=color,alpha=.85)
            positions=sorted({int(r["POS"]) for r in lof})
            if positions:ax.scatter(positions,[0]*len(positions),marker="v",s=38,color="#2B2D42",label="Matched predicted small-variant LoF")
            handles=[Line2D([0],[0],color=COLORS.get(t,COLORS["OTHER"]),lw=3,label=t) for t in sorted(displayed)]
            if positions:handles.append(Line2D([0],[0],marker="v",color="#2B2D42",lw=0,label="Predicted small-variant LoF"))
            if handles:ax.legend(handles=handles,ncol=4,fontsize=8,loc="upper right")
            else:ax.text(.5,.5,"No plotted overlapping calls",transform=ax.transAxes,ha="center")
            ax.set_ylim(-.5,max(2,len(levels)+1.4));ax.set_yticks([]);ax.set(title="C  •  Merged structural variants and predicted small-variant LoF",ylabel="Variant tracks")
            ax=axs[3];ax.hlines(.5,gs+1,ge,color="#526779",lw=1)
            if pe>ps:ax.add_patch(Rectangle((ps+1,.32),max(1,pe-ps),.36,color="#E69F00",alpha=.7,label="Promoter"))
            for f in sorted(features,key=lambda f: f["FEATURE"]=="CDS"):
                b,d=int(f["START0"])+1,int(f["END0"])
                if f["FEATURE"]=="exon":ax.add_patch(Rectangle((b,.32),max(1,d-b+1),.36,color="#8198AA"))
                else:ax.add_patch(Rectangle((b,.20),max(1,d-b+1),.60,color="#263746"))
            ax.set_ylim(0,1.15);ax.set_yticks([]);ax.set_title(f"D  •  Primary transcript ({g['STRAND']} strand; orange promoter, dark CDS)",fontsize=10)
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x/1e6:.3f}"));ax.set_xlabel(f"{c} position (Mb)  |  shaded region: gene body")
            status=row["LOH_PATTERN"].replace("_"," ").lower()
            ax.text(.01,-.65,f"Heterozygosity: {status}  •  Body HET/HOM-alt: {row['BODY_HET']}/{row['BODY_HOM_ALT']}  •  Depth ratio: {float(row['DEPTH_RATIO']):.2f}" if num(row["DEPTH_RATIO"]) is not None else f"Heterozygosity: {status}  •  Body HET/HOM-alt: {row['BODY_HET']}/{row['BODY_HOM_ALT']}  •  Depth ratio unavailable",fontsize=9,transform=ax.transAxes)
            pdf.savefig(fig,dpi=600,bbox_inches="tight");plt.close(fig)

if __name__=="__main__":main()
