#!/usr/bin/env python3
"""Genome-wide small-variant, copy-number evidence and breakpoint plots.

Reads the retained single-sample VCF and mosdepth bins; never infers LOH or
absolute copy number. Allele balance = alternate reads / sum of allele depths.
"""
from __future__ import annotations

import argparse
from array import array
from collections import Counter, defaultdict
from pathlib import Path
import math
import re
import textwrap

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import PatchCollection
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Wedge, PathPatch, Patch
from matplotlib.path import Path as DrawPath
import numpy as np
import pandas as pd
import pysam

from plot_utils import SVTYPE_COLORS, read_tsv, save_figure, set_thesis_style, style_axis
from plot_genome_wide_sv_map import chrom_name, read_lengths, read_bed, interval_index, load_depth, prepare_events

AUTO = {f"chr{i}" for i in range(1,23)}
WINDOW = 1_000_000
DEPTH_BIN = 100_000
MISSING_COLOR = "#C7CDD4"


def finish(fig, path, note):
    fig.text(.025,.018,textwrap.fill(note,145),fontsize=8.5,color="#44515E",va="bottom")
    fig.tight_layout(rect=(0,.08,1,.95))
    save_figure(fig,path)
    plt.close(fig)


def vcf_evidence(path, sample, lengths, min_qual, min_gq, min_dp):
    """Streaming VCF reduction. Only biallelic, non-reference diploid SNVs
    with complete GT/QUAL/GQ/DP and PASS contribute to the genotype windows.
    The AB panel also requires sample FORMAT/AD (never INFO population AF).
    """
    storage = defaultdict(lambda: (array("I"),array("f"),array("B")))
    counts = Counter()
    filters = Counter()
    with pysam.VariantFile(str(path)) as vcf:
        names = list(vcf.header.samples)
        name = sample if sample in names else names[0] if len(names)==1 else None
        if name is None:
            raise ValueError(f"{path}: cannot select the unique patient sample")
        for record in vcf:
            chrom = chrom_name(record.chrom)
            if chrom not in lengths or not 1 <= record.pos <= lengths[chrom]:
                continue
            gt = record.samples[name].get("GT")
            if not gt or any(x is None for x in gt) or not any(x>0 for x in gt):
                filters["Missing or no alternate genotype"] += 1
                continue
            alts = record.alts or ()
            if any(x<0 or x>len(alts) for x in gt):
                filters["Invalid genotype"] += 1
                continue
            passed = "PASS" in record.filter.keys()
            status = "PASS" if passed else "Unfiltered" if not record.filter.keys() else "Non-PASS"
            for index in set(gt)-{0}:
                alt=alts[index-1]
                if not alt or alt.startswith("<") or re.search(r"[\[\]*]",alt):
                    kind="Other / symbolic"
                elif len(alt)==len(record.ref)==1 and alt.upper() in "ACGT" and record.ref.upper() in "ACGT":
                    kind="SNV"
                elif len(alt)!=len(record.ref):
                    kind="Indel"
                else:
                    kind="MNV / other"
                counts[(chrom,kind,status)] += 1
            if len(alts)!=1 or len(record.ref)!=1 or len(alts[0])!=1 or alts[0].upper() not in "ACGT" or record.ref.upper() not in "ACGT" or len(gt)!=2:
                continue
            if not passed:
                filters["Non-PASS / unfiltered biallelic SNV"] += 1
                continue
            call=record.samples[name]
            dp,gq = call.get("DP"),call.get("GQ")
            if record.qual is None or dp is None or gq is None or record.qual<min_qual or gq<min_gq or dp<min_dp:
                filters["Below thresholds or missing QUAL/GQ/DP"] += 1
                continue
            ad=call.get("AD")
            ab=np.nan
            if ad and len(ad)==2 and all(x is not None and x>=0 for x in ad) and sum(ad)>0:
                ab=ad[1]/sum(ad)
            else:
                filters["Eligible GT, missing usable AD"] += 1
            pos,balances,het=storage[chrom]
            pos.append(record.pos-1)
            balances.append(ab)
            het.append(int(gt[0]!=gt[1]))
            filters["Eligible biallelic diploid SNV"] += 1
    data={}
    for chrom,(p,a,h) in storage.items():
        pos=np.asarray(p,dtype=np.int64)
        order=np.argsort(pos,kind="stable")
        data[chrom]=(pos[order],np.asarray(a)[order],np.asarray(h)[order])
    count_frame=pd.DataFrame([(c,k,s,n) for (c,k,s),n in counts.items()],columns=["CHROM","TYPE","FILTER","COUNT"])
    return data,count_frame,filters


def snv_windows(data,lengths):
    rows=[]
    for c,length in lengths.items():
        pos,ab,het=data.get(c,(np.empty(0,dtype=int),np.empty(0),np.empty(0)))
        nb=math.ceil(length/WINDOW)
        bins=pos//WINDOW
        n=np.bincount(bins,minlength=nb)
        nh=np.bincount(bins,weights=het,minlength=nb)
        na=np.bincount(bins,weights=np.isfinite(ab),minlength=nb)
        for i in range(nb):
            start=i*WINDOW; end=min(start+WINDOW,length)
            rows.append((c,start,end,int(n[i]),int(nh[i]),int(na[i]),nh[i]/n[i] if n[i]>=20 else np.nan))
    return pd.DataFrame(rows,columns=["CHROM","START0","END0","N_SNVS","N_HET","N_AB","HET_FRACTION"])


def depth_windows(depth,lengths):
    if depth.empty:
        return pd.DataFrame(columns=["CHROM","START0","END0","RELATIVE_DEPTH","COVERED_BP"])
    d=depth.copy()
    d["WINDOW"]=(d["START0"]//WINDOW)*WINDOW
    d["WEIGHTED"]=d["RELATIVE_DEPTH"]*d["COVERED_BP"]
    d.loc[~np.isfinite(d["RELATIVE_DEPTH"]),"COVERED_BP"]=0
    pooled=d.groupby(["CHROM","WINDOW"],as_index=False)[["WEIGHTED","COVERED_BP"]].sum().rename(columns={"WINDOW":"START0"})
    pooled["END0"]=[min(a+WINDOW,lengths[c]) for c,a in zip(pooled.CHROM,pooled.START0)]
    pooled["RELATIVE_DEPTH"]=(pooled.WEIGHTED/pooled.COVERED_BP.where(pooled.COVERED_BP>0)).where(pooled.COVERED_BP >= .5*(pooled.END0-pooled.START0))
    return pooled.drop(columns="WEIGHTED")


def small_summary(counts,filters,out,sample,lengths):
    out.mkdir(parents=True,exist_ok=True)
    counts.to_csv(out/f"{sample}_small_variant_counts_data.tsv",sep="\t",index=False)
    pd.Series(filters,name="COUNT").to_csv(out/f"{sample}_allele_balance_eligibility.tsv",sep="\t")
    fig,axes=plt.subplots(2,1,figsize=(11,7),gridspec_kw={"height_ratios":[1,1.3]})
    kinds=["SNV","Indel","MNV / other","Other / symbolic"]
    order=["PASS","Non-PASS","Unfiltered"]
    overall=counts.groupby(["TYPE","FILTER"]).COUNT.sum().unstack(fill_value=0).reindex(index=kinds,columns=order,fill_value=0)
    overall.plot.bar(ax=axes[0],stacked=True,color=["#4477AA","#D55E00","#B9C1CA"],width=.65,rot=0)
    axes[0].set(title="Called non-reference alleles",xlabel="",ylabel="Allele records (log scale)")
    axes[0].set_yscale("symlog",linthresh=10)
    chrom=counts[counts.FILTER.eq("PASS")].groupby(["CHROM","TYPE"]).COUNT.sum().unstack(fill_value=0).reindex(index=list(lengths),columns=kinds,fill_value=0)
    chrom.plot.bar(ax=axes[1],stacked=True,color=["#4477AA","#009E73","#E69F00","#B9C1CA"],width=.8,rot=0)
    axes[1].set(title="PASS alleles per reference chromosome",xlabel="Chromosome",ylabel="Allele records")
    axes[1].set_xticklabels([c.removeprefix("chr") for c in chrom.index])
    for ax in axes: style_axis(ax);ax.legend(loc="upper right",fontsize=9)
    fig.suptitle("Genome-wide small-variant discovery",fontweight="bold")
    finish(fig,out/f"{sample}_small_variant_discovery","Counts are called alternate alleles per VCF record, not genes or reported Genomiser variants; one multiallelic record may contribute more than one allele. PASS and unspecified FILTER are distinct.")


def select_events(events,min_len,min_support=3):
    selected=events[events.MAP_STATUS.eq("PLOTTED")].copy()
    kinds=selected.SVTYPE
    size=pd.to_numeric(selected.get("SV_SIZE_BP",selected.get("SVLEN",pd.Series(index=selected.index,dtype=float))),errors="coerce").abs()
    span=selected.END-selected.START+1
    size=size.fillna(span.where(kinds.isin(["DEL","DUP","CNV","INV"])))
    selected["DISPLAY_LENGTH"]=size
    # Master records are not a validated callset; explicitly exclude failed FILTER
    # values only for the simplified Circos display. Unspecified filter is disclosed.
    if "FILTER" in selected:
        selected=selected[selected.FILTER.fillna(".").isin(["PASS",".",""])]
    if "MAX_CALLER_READS" in selected:
        support=pd.to_numeric(selected.MAX_CALLER_READS,errors="coerce")
        selected=selected[support.isna() | support.ge(min_support)]
    return selected[selected.SVTYPE.eq("BND") | selected.DISPLAY_LENGTH.ge(min_len)]


def cnv_summary(events,raw,out,sample):
    out.mkdir(parents=True,exist_ok=True)
    cnv=events[events.SVTYPE.isin(["DEL","DUP","CNV"]) & events.MAP_STATUS.eq("PLOTTED")].copy()
    cnv["LENGTH_BP"]=cnv.END-cnv.START+1
    cnv["GENES"]=cnv.SV_ID.map(raw[raw.GENE.notna() & ~raw.GENE.isin([".","NO_GENE","UNKNOWN"])].groupby("SV_ID").GENE.nunique()).fillna(0)
    if "DEPTH_RATIO" in raw:
        vals=raw.assign(_depth=pd.to_numeric(raw.DEPTH_RATIO,errors="coerce")).groupby("SV_ID")["_depth"].agg(lambda x: x.dropna().iloc[0] if x.dropna().nunique()==1 else np.nan)
        cnv["DEPTH_RATIO"]=cnv.SV_ID.map(vals)
    else:
        cnv["DEPTH_RATIO"]=np.nan
    fig,axs=plt.subplots(1,3,figsize=(14,4.7))
    for kind in ["DEL","DUP","CNV"]:
        subset=cnv[cnv.SVTYPE.eq(kind)]
        if subset.empty:continue
        color=SVTYPE_COLORS[kind]
        axs[0].hist(subset.LENGTH_BP,bins=np.logspace(0,9,37),histtype="step",linewidth=2,color=color,label=f"{kind} (n={len(subset):,})")
        axs[1].scatter(subset.LENGTH_BP,subset.GENES,s=15,color=color,alpha=.55,rasterized=True,edgecolors="none")
        measured=subset.dropna(subset=["DEPTH_RATIO"])
        axs[2].scatter(measured.LENGTH_BP,measured.DEPTH_RATIO,s=16,color=color,alpha=.6,rasterized=True,edgecolors="none")
    axs[0].set(xscale="log",xlabel="Reported interval length (bp)",ylabel="Unique master events",title="CNV size spectrum")
    axs[1].set(xscale="log",xlabel="Reported interval length (bp)",ylabel="Distinct linked genes",title="Gene association burden")
    axs[2].set(xscale="log",xlabel="Reported interval length (bp)",ylabel="Interior / flank depth",title="Available local depth evidence")
    axs[2].axhline(1,color="#657384",linestyle="--",lw=1)
    if not cnv.empty:axs[0].legend(fontsize=9)
    for ax in axs:style_axis(ax)
    fig.suptitle("Copy-number-changing structural variants",fontweight="bold")
    finish(fig,out/f"{sample}_cnv_summary","Unique master DEL, DUP and CNV events with valid intervals. Linked gene counts are associations, not confirmed gene disruption. Depth ratios are only displayed when available; 1 is the local flank baseline, not an absolute copy-number call.")
    cols=["SV_ID","SVTYPE","CHROM","START","END","LENGTH_BP","GENES","DEPTH_RATIO"]
    cnv[cols].to_csv(out/f"{sample}_cnv_summary_data.tsv",sep="\t",index=False)
    return cnv


def sv_clinical_summary(events, raw, cnv, folder, sample):
    folder.mkdir(parents=True,exist_ok=True)
    records=raw[raw.SV_ID.isin(cnv.SV_ID)]
    # Native CNV class can differ across propagated rows; never take an arbitrary first value.
    classes=[]
    for field in ("ANNOTSV_ACMG_CLASS_RAW","ACMG_CNV_CLASS"):
        if field not in records:continue
        def collapse_class(v):
            values=set(v.dropna().astype(str))-{".","","NA","NOT_AVAILABLE","UNAVAILABLE"}
            return next(iter(values)) if len(values)==1 else "Multiple reported values" if values else "Unavailable"
        values=records.groupby("SV_ID")[field].agg(collapse_class).value_counts()
        classes.append((field,values))
    if classes:
        fig,axs=plt.subplots(1,len(classes),figsize=(6*len(classes),4.8),squeeze=False)
        for ax,(field,values) in zip(axs.ravel(),classes):
            values=values.sort_values()
            ax.barh(values.index,values.values,color="#4477AA")
            ax.set(title="AnnotSV native ACMG class" if field.startswith("ANNOTSV") else "CNV evidence classification",xlabel="Unique master CNV events")
            style_axis(ax,"x")
        finish(fig,folder/f"{sample}_cnv_classification","Classifications are counted separately by source. An unavailable or disputed value is not a benign call; research classifications require clinical review.")
        pd.concat(dict(classes),names=["SOURCE","CLASS"]).rename("COUNT").to_csv(folder/f"{sample}_cnv_classification_data.tsv",sep="\t")
    if "MAX_CALLER_READS" in raw:
        support=raw.assign(_support=pd.to_numeric(raw.MAX_CALLER_READS,errors="coerce")).groupby("SV_ID")["_support"].agg(lambda x: x.dropna().iloc[0] if x.dropna().nunique()==1 else np.nan)
        e=events[["SV_ID","SVTYPE"]].copy();e["READS"]=e.SV_ID.map(support)
        if e.READS.notna().any():
            fig,ax=plt.subplots(figsize=(8,4.7))
            for kind,g in e.dropna(subset=["READS"]).groupby("SVTYPE"):
                ax.hist(g.READS,bins=np.logspace(0,max(1,np.log10(max(1,e.READS.max()))),25),histtype="step",linewidth=1.7,color=SVTYPE_COLORS.get(kind,"#657384"),label=kind)
            ax.set(xscale="log",xlabel="Maximum reported caller supporting reads",ylabel="Unique master SV events",title="Supporting-read distribution")
            ax.legend();style_axis(ax)
            finish(fig,folder.parent/"03_structural_variants"/f"{sample}_sv_read_support","Maximum reported caller support is not independent replication or comparable across all caller algorithms. Missing/conflicting evidence is excluded from distribution.")
            e.to_csv(folder.parent/"03_structural_variants"/f"{sample}_sv_read_support_data.tsv",sep="\t",index=False)


def panel_coverage(depth,panel_bed,lengths,out,sample):
    if depth.empty or not panel_bed:return
    genes=read_bed(panel_bed,lengths)
    # Approximate mean from already measured 100kb display bins. Not exon-level
    # coverage; do not infer missing intervals as zero.
    results=[]
    for (chrom,gene),group in genes.groupby(["CHROM","LABEL"]):
        intervals=interval_index(group)[chrom]
        d=depth[depth.CHROM.eq(chrom)]
        total=sum(b-a for a,b in intervals)
        covered=0.;weighted=0.
        for a,b in intervals:
            overlap=(np.minimum(d.END0,b)-np.maximum(d.START0,a)).clip(lower=0)
            valid=d.MEAN_DEPTH.notna()
            # Fraction of source bases measured in each display bin; location
            # within partially masked bins is unknown. Use complete bins only.
            valid &= d.COVERED_BP.ge(d.END0-d.START0)
            covered+=float(overlap[valid].sum())
            weighted+=float((overlap[valid]*d.loc[valid,"MEAN_DEPTH"]).sum())
        results.append((gene,chrom,total,covered,weighted/covered if covered else np.nan))
    frame=pd.DataFrame(results,columns=["GENE","CHROM","GENE_BP","BP_WITH_COMPLETE_DISPLAY_BINS","APPROX_MEAN_DEPTH"])
    if frame.empty:return
    out.mkdir(parents=True,exist_ok=True)
    frame.to_csv(out/f"{sample}_panel_coverage_data.tsv",sep="\t",index=False)
    shown=frame.dropna(subset=["APPROX_MEAN_DEPTH"]).nsmallest(25,"APPROX_MEAN_DEPTH")
    fig,ax=plt.subplots(figsize=(8,max(4,.26*len(shown)+2)))
    ax.barh(np.arange(len(shown)),shown.APPROX_MEAN_DEPTH,color="#4477AA")
    ax.set_yticks(np.arange(len(shown)),shown.GENE)
    ax.invert_yaxis()
    ax.set(xlabel="Approximate mean depth (×)",title="Panel loci with lowest available binned depth")
    style_axis(ax,"x")
    finish(fig,out/f"{sample}_panel_coverage","Length-weighted overlap of panel BED loci with complete measured 100 kb display bins. Coarse locus-level approximation, not exon or per-base callability. Unavailable genes remain in the data table.")


def chromosome_page(pdf,chrom,left,right,data,depth,cnvs,genes,title,note):
    pos,ab,het=data.get(chrom,(np.empty(0,dtype=int),np.empty(0),np.empty(0)))
    take=(pos>=left)&(pos<right)&np.isfinite(ab)
    x=pos[take]/1e6
    hits=genes[genes.CHROM.eq(chrom)&genes.END0.gt(left)&genes.START0.lt(right)].drop_duplicates("LABEL").sort_values("START0") if genes is not None else pd.DataFrame()
    has_genes=not hits.empty
    fig,ax=plt.subplots(4 if has_genes else 3,1,figsize=(12,9.0 if has_genes else 7.5),sharex=True,
                        gridspec_kw={"height_ratios":[2.4,1.5,.85,1.1] if has_genes else [2.4,1.5,.9]})
    marker_size=8 if len(x)<2000 else 2.2
    for state,color,label in [(1,"#4477AA","Heterozygous GT"),(0,"#657384","Homozygous alternate GT")]:
        mask=het[take]==state
        ax[0].scatter(x[mask],ab[take][mask],s=marker_size,alpha=.6 if len(x)<2000 else .42,color=color,label=label,rasterized=True,edgecolors="none")
    ax[0].axhline(.5,linestyle="--",color="#A5AFB9",lw=.8)
    ax[0].set(ylim=(-.04,1.04),ylabel="ALT read fraction",title="Observed allele balance among eligible biallelic SNVs")
    ax[0].legend(loc="upper right",markerscale=3,fontsize=8)
    if not take.any():ax[0].text(.5,.5,"No eligible SNVs with AD",transform=ax[0].transAxes,ha="center")
    d=depth[depth.CHROM.eq(chrom)&depth.END0.gt(left)&depth.START0.lt(right)] if not depth.empty else depth
    if not d.empty:
        ax[1].scatter((d.START0+d.END0)/2e6,d.RELATIVE_DEPTH,s=7,color="#009E73",rasterized=True)
        ax[1].axhline(1,color="#657384",linestyle="--",lw=1)
        if chrom in AUTO:
            ax[1].axhline(.5,color="#A5AFB9",linestyle=":",lw=.8)
            ax[1].axhline(1.5,color="#A5AFB9",linestyle=":",lw=.8)
    else: ax[1].text(.5,.5,"Measured depth unavailable",transform=ax[1].transAxes,ha="center")
    ax[1].set(ylabel="Relative depth",title="Measured binned depth (autosomal mean or chromosome-specific baseline)")
    shown=cnvs[cnvs.CHROM.eq(chrom)&cnvs.END.ge(left)&cnvs.START.le(right)]
    lanes={"DEL":2,"DUP":1,"CNV":0}
    for _,r in shown.iterrows():
        a=max(left,r.START-1)/1e6;b=min(right,r.END)/1e6
        ax[2].plot([a,b],[lanes[r.SVTYPE]]*2,color=SVTYPE_COLORS[r.SVTYPE],lw=3,solid_capstyle="butt")
        for a0 in ax[:2]:
            a0.axvspan(a,b,color=SVTYPE_COLORS[r.SVTYPE],alpha=.075)
    ax[2].set_yticks([0,1,2],["CNV","DUP","DEL"])
    ax[2].set_ylim(-.5,2.7)
    ax[2].set(xlim=(left/1e6,right/1e6),title="Reported master CNV intervals")
    if has_genes:
        # Draw actual panel-gene spans in a dedicated track. Limit text labels
        # on very crowded loci without altering the underlying intervals.
        chosen=hits.assign(_span=(hits.END0-hits.START0)).nlargest(min(10,len(hits)),"_span").index
        for i,(_,g) in enumerate(hits.iterrows()):
            y=(i%3)*.65
            start=max(left,g.START0)/1e6;end=min(right,g.END0)/1e6
            ax[3].plot([start,end],[y,y],color="#64748B",lw=3,solid_capstyle="butt")
            if g.name in chosen:
                ax[3].annotate(g.LABEL,((start+end)/2,y),xytext=(0,4),textcoords="offset points",ha="center",va="bottom",fontsize=8)
        ax[3].set(yticks=[],ylim=(-.25,2.0),title=f"Panel gene intervals ({len(hits)} genes; up to 10 labels)")
    ax[-1].set_xlabel(f"{chrom} position (Mb)")
    for a0 in ax:style_axis(a0)
    fig.suptitle(title,fontsize=15,fontweight="bold",y=.98)
    fig.text(.02,.015,textwrap.fill(note,145),fontsize=8.5,color="#44515E")
    fig.tight_layout(rect=(0,.08,1,.95))
    pdf.savefig(fig,dpi=600)
    plt.close(fig)


def profile_pages(out,sample,lengths,data,depth,cnvs,genes,regions,min_len,thresholds):
    folder=out/"04_small_variants";folder.mkdir(parents=True,exist_ok=True)
    note=f"PASS biallelic diploid non-reference SNVs: {thresholds}. ALT read fraction = ADalt / sum(AD); genotype is from GT. Absence of the heterozygous band may reflect depth, mapping, genotype/filter ascertainment or allelic imbalance; not a diagnosis of LOH. Depth is relative, not copy number."
    if data:
        with PdfPages(folder/f"{sample}_chromosome_allele_balance.pdf") as pdf:
            for c,length in lengths.items():
                if c not in data:continue
                chromosome_page(pdf,c,0,length,data,depth,cnvs,None,f"{sample} | {c} allele balance and coverage",note)
    loci=[]
    for region in regions:
        m=re.fullmatch(r"([^:]+):(\d+)-(\d+)",region.replace(",",""))
        if not m:raise ValueError(f"Invalid region {region}; use chr:start-end (1-based inclusive)")
        c=chrom_name(m[1]);a,b=int(m[2]),int(m[3])
        if c not in lengths or not 1<=a<=b<=lengths[c]:raise ValueError(f"Region outside reference: {region}")
        loci.append((c,a-1,b,"Requested region"))
    for _,r in cnvs[cnvs.LENGTH_BP.ge(min_len)].nlargest(6,"LENGTH_BP").iterrows():
        flank=min(500_000,max(10_000,int(r.LENGTH_BP*.15)))
        loci.append((r.CHROM,max(0,int(r.START)-1-flank),min(lengths[r.CHROM],int(r.END)+flank),f"{r.SVTYPE}: {r.SV_ID}"))
    if loci:
        target=out/"03_structural_variants";target.mkdir(parents=True,exist_ok=True)
        with PdfPages(target/f"{sample}_targeted_cnv_profiles.pdf") as pdf:
            for c,a,b,label in loci:
                chromosome_page(pdf,c,a,b,data,depth,cnvs,genes,f"{sample} | {label} — {c}:{a+1:,}–{b:,}",note)
        pd.DataFrame(loci,columns=["CHROM","START0","END0","LABEL"]).to_csv(target/f"{sample}_targeted_cnv_regions.tsv",sep="\t",index=False)


def circos(events,lengths,snv,depth,out,sample,min_len,min_support=3,centromeres=None):
    out.mkdir(parents=True,exist_ok=True)
    # Nuclear canonical chromosomes; mitochondrial sequence is too small to
    # represent fairly at this scale. No widened or fabricated SV coordinates.
    chromosomes={c:n for c,n in lengths.items() if c!="chrM"}
    if not chromosomes:return
    gap=1.2
    scale=(360-gap*len(chromosomes))/sum(chromosomes.values())
    offsets={}
    angle=90.
    for c,n in chromosomes.items():
        offsets[c]=angle
        angle-=n*scale+gap
    def theta(c,pos):return offsets[c]-pos*scale
    def xy(c,pos,r):
        t=np.deg2rad(theta(c,pos));return r*np.cos(t),r*np.sin(t)
    fig=plt.figure(figsize=(12.2,9))
    ax=fig.add_axes([.02,.08,.72,.84],aspect="equal")
    ax.set_xlim(-1.22,1.22);ax.set_ylim(-1.2,1.2);ax.axis("off")
    for i,(c,n) in enumerate(chromosomes.items()):
        ax.add_patch(Wedge((0,0),1.0,theta(c,n),theta(c,0),width=.055,facecolor="#CBD4DE" if i%2 else "#93A4B5",edgecolor="white",lw=.35))
        x,y=xy(c,n/2,1.075);ax.text(x,y,c.removeprefix("chr"),ha="center",va="center",fontsize=10,fontweight="semibold")
    if centromeres is not None:
        for row in centromeres.itertuples(index=False):
            if row.CHROM in chromosomes:
                ax.add_patch(Wedge((0,0),1.0,theta(row.CHROM,row.END0),theta(row.CHROM,row.START0),width=.055,facecolor="#64748B",edgecolor="none"))
    # Draw actual 1 Mb windows; missing is grey (not zero), including sparse SNP windows.
    def ring(frame,name,r,width,cmap,norm):
        patches=[];colors=[]
        for row in frame.itertuples(index=False):
            c=row.CHROM
            if c not in chromosomes:continue
            val=getattr(row,name)
            patches.append(Wedge((0,0),r,theta(c,row.END0),theta(c,row.START0),width=width))
            colors.append(cmap(norm(val)) if np.isfinite(val) else MISSING_COLOR)
        if patches:ax.add_collection(PatchCollection(patches,facecolors=colors,edgecolor="none"))
    base=snv[["CHROM","START0","END0"]].merge(depth[["CHROM","START0","RELATIVE_DEPTH"]],on=["CHROM","START0"],how="left")
    norm_depth=TwoSlopeNorm(vmin=0,vcenter=1,vmax=2)
    ring(base,"RELATIVE_DEPTH",.925,.083,plt.get_cmap("RdBu"),norm_depth)
    ring(snv,"HET_FRACTION",.825,.083,plt.get_cmap("viridis"),Normalize(0,1))
    density=snv.copy()
    density["LOG_SNVS"]=np.log10(1+density.N_SNVS*WINDOW/(density.END0-density.START0))
    ring(density,"LOG_SNVS",.725,.065,plt.get_cmap("Greys"),Normalize(0,max(1,density.LOG_SNVS.max())))
    selected=select_events(events,min_len,min_support)
    links=set();records=[]
    lanes={"DEL":.635,"DUP":.598,"INV":.561,"CNV":.524,"INS":.487}
    for _,r in selected.iterrows():
        c=r.CHROM
        if c not in chromosomes:continue
        start=int(r.START)-1
        color=SVTYPE_COLORS.get(r.SVTYPE,"#657384")
        if r.SVTYPE=="BND":
            if r.PARTNER_STATUS!="RESOLVED" or r.CHR2 not in chromosomes:
                ax.scatter(*xy(c,start,.47),s=5,color=color)
                records.append((r.SV_ID,r.SVTYPE,c,start+1,None,None,"Unresolved endpoint"))
                continue
            p2=int(r.POS2)-1
            key=tuple(sorted(((c,start),(r.CHR2,p2))))
            if key in links:continue
            links.add(key)
            a,b=xy(c,start,.46),xy(r.CHR2,p2,.46)
            path=DrawPath([a,(a[0]*.15,a[1]*.15),(b[0]*.15,b[1]*.15),b],[DrawPath.MOVETO,DrawPath.CURVE4,DrawPath.CURVE4,DrawPath.CURVE4])
            ax.add_patch(PathPatch(path,fill=False,color=color,lw=.8,alpha=.65))
            for cc,pp in ((c,start),(r.CHR2,p2)):
                x0,y0=xy(cc,pp,.46);x1,y1=xy(cc,pp,.65)
                ax.plot([x0,x1],[y0,y1],color=color,lw=.55,alpha=.6)
            records.append((r.SV_ID,r.SVTYPE,c,start+1,r.CHR2,p2+1,"Endpoint pair (orientation not encoded)"))
        elif r.SVTYPE in lanes:
            rad=lanes[r.SVTYPE]
            if r.SVTYPE=="INS":
                ax.scatter(*xy(c,start,rad),s=6,color=color,zorder=3)
                end=None
            else:
                end=int(r.END)
                ax.add_patch(Wedge((0,0),rad,theta(c,end),theta(c,start),width=.026,facecolor=color,edgecolor="none"))
            records.append((r.SV_ID,r.SVTYPE,c,start+1,c,end,"True interval / insertion point"))
    # separate compact explanatory legend; no crowded radial labels
    legend=fig.add_axes([.76,.11,.235,.78]);legend.axis("off")
    legend.text(0,1,"Genome context",fontsize=13,fontweight="bold",va="top")
    legend.text(0,.94,"Outer to inner tracks",fontsize=10,color="#44515E")
    def gradient(y,cmap,norm,caption,labels):
        legend.text(0,y,caption,fontsize=9.4,fontweight="semibold",va="top")
        a=legend.inset_axes([0,y-.075,.74,.032])
        a.imshow(np.linspace(0,1,100)[None,:],aspect="auto",cmap=cmap,extent=[0,1,0,1]);a.set_yticks([]);a.set_xticks([0,.5,1],labels,fontsize=8)
        for sp in a.spines.values():sp.set_visible(False)
    gradient(.88,"RdBu",norm_depth,"Relative read depth",["0","1","≥2"])
    gradient(.72,"viridis",Normalize(0,1),"Heterozygous-call fraction",["0",".5","1"])
    max_log=max(1,density.LOG_SNVS.max())
    gradient(.56,"Greys",None,"Eligible SNVs / Mb (log scale)",["0",f"{10**(max_log/2)-1:.0f}",f"{10**max_log-1:.0f}"])
    legend.text(0,.43,"Structural events",fontweight="semibold",fontsize=10)
    handles=[Patch(color=SVTYPE_COLORS[k],label=k) for k in ["DEL","DUP","INV","CNV","INS"]]
    handles += [Line2D([0],[0],color=SVTYPE_COLORS["BND"],label="BND / translocation"),Patch(color=MISSING_COLOR,label="Unavailable / sparse")]
    legend.legend(handles=handles,loc="upper left",bbox_to_anchor=(0,.40),frameon=False,borderaxespad=0,fontsize=9)
    legend.text(0,.06,f"{len(records):,} displayed events / links\n≥{min_len/1000:g} kb intervals or insertions;\nBND links have no size cutoff.",fontsize=8.5,va="bottom")
    fig.suptitle(f"{sample} | Genome-wide structural and allele-balance context",fontsize=16,fontweight="bold",y=.965)
    fig.text(.03,.018,f"Canonical nuclear chromosomes from the sample reference FAI. 1 Mb windows; heterozygous fraction requires ≥20 eligible diploid SNVs.\nPASS/unspecified master FILTER; known support ≥{min_support} reads (missing retained). Reciprocal endpoints deduplicated; no LOH or copy-number diagnosis.",fontsize=8.5,color="#44515E")
    save_figure(fig,out/f"{sample}_genome_circos")
    plt.close(fig)
    pd.DataFrame(records,columns=["SV_ID","SVTYPE","CHROM","POS","PARTNER_CHROM","PARTNER_POS","DISPLAY_SCOPE"]).to_csv(out/f"{sample}_circos_events.tsv",sep="\t",index=False)
    snv.merge(depth[["CHROM","START0","RELATIVE_DEPTH","COVERED_BP"]],on=["CHROM","START0"],how="left").to_csv(out/f"{sample}_circos_windows.tsv",sep="\t",index=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sv-table",required=True)
    p.add_argument("--reference-fai",required=True)
    p.add_argument("--vcf")
    p.add_argument("--depth-bed")
    p.add_argument("--exclude-bed")
    p.add_argument("--panel-bed")
    p.add_argument("--centromere-bed")
    p.add_argument("--sample",required=True)
    p.add_argument("--out-dir",required=True,type=Path)
    p.add_argument("--region",action="append",default=[])
    p.add_argument("--min-sv-length",type=int,default=50_000)
    p.add_argument("--min-sv-support",type=int,default=3)
    p.add_argument("--min-qual",type=float,default=5)
    p.add_argument("--min-gq",type=float,default=20)
    p.add_argument("--min-dp",type=int,default=10)
    args=p.parse_args()
    if args.min_sv_length<1 or args.min_dp<1 or args.min_sv_support<0: p.error("Minimum sizes must be positive")
    set_thesis_style()
    lengths=read_lengths(args.reference_fai)
    raw=read_tsv(args.sv_table)
    events=prepare_events(raw,lengths)
    data={};counts=pd.DataFrame();filters={}
    if args.vcf:
        data,counts,filters=vcf_evidence(args.vcf,args.sample,lengths,args.min_qual,args.min_gq,args.min_dp)
        small_summary(counts,filters,args.out_dir/"04_small_variants",args.sample,lengths)
    else:print("[SKIP] retained small-variant VCF unavailable; SNP tracks marked unavailable")
    depth=load_depth(args.depth_bed,lengths,interval_index(read_bed(args.exclude_bed,lengths,allow_contig_only=True)),display_bin=DEPTH_BIN) if args.depth_bed else pd.DataFrame(columns=["CHROM","START0","END0","MEAN_DEPTH","RELATIVE_DEPTH","COVERED_BP"])
    cnvs=cnv_summary(events,raw,args.out_dir/"03_structural_variants",args.sample)
    sv_clinical_summary(events,raw,cnvs,args.out_dir/"06_clinical_classification",args.sample)
    genes=read_bed(args.panel_bed,lengths) if args.panel_bed else None
    panel_coverage(depth,args.panel_bed,lengths,args.out_dir/"08_optic_atrophy_gene_panel",args.sample)
    profile_pages(args.out_dir,args.sample,lengths,data,depth,cnvs,genes,args.region,args.min_sv_length,f"QUAL ≥{args.min_qual:g}, GQ ≥{args.min_gq:g}, DP ≥{args.min_dp}")
    windows=snv_windows(data,lengths)
    if not args.vcf:windows["N_SNVS"]=np.nan
    centromeres=read_bed(args.centromere_bed,lengths) if args.centromere_bed else None
    circos(events,lengths,windows,depth_windows(depth,lengths),args.out_dir/"03_structural_variants",args.sample,args.min_sv_length,args.min_sv_support,centromeres)

if __name__=="__main__":
    main()
