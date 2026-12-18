#!/usr/bin/env python3
"""Panel-level SV and small-variant burden plus relevant care-group evidence."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from plot_utils import read_tsv, save_figure, set_thesis_style, style_axis

MISSING={"",".","NA","UNKNOWN","NAN","NONE","NO_GENE"}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",required=True)
    p.add_argument("--out-dir",required=True,type=Path)
    p.add_argument("--sample",required=True)
    p.add_argument("--top",type=int,default=25)
    a=p.parse_args()
    set_thesis_style()
    f=read_tsv(a.input).fillna(".")
    for col in ["SOURCE","PANEL_STATUS","GENE","SV_ID","SVTYPE","CHROM","START","END","REF","ALT","ACTION_GROUP","ACTION_GENES"]:
        if col not in f:f[col]="."
    p=f[f.PANEL_STATUS.eq("PANEL_GENE") & ~f.GENE.str.upper().isin(MISSING)]
    sv=p[p.SOURCE.eq("SV") & ~p.SV_ID.isin(MISSING)].drop_duplicates(["GENE","SV_ID"])
    small=p[p.SOURCE.isin(["PANEL_SMALL","GENOMISER_SMALL","PANEL_REGION"]) & p.SVTYPE.isin(["SNV","INDEL_OR_OTHER","INDEL","SNP"])]
    small=small[~small[["CHROM","START","REF","ALT"]].isin(MISSING).any(axis=1)]
    keys=["GENE","CHROM","START","REF","ALT"]
    # Do not add variant counts across overlapping models.
    panel_counts=pd.concat({"SV–gene associations":sv.groupby("GENE").size(),
                            "Small allele–gene associations":small.drop_duplicates(keys).groupby("GENE").size(),
                            "Genomiser-reported small alleles":small[small.SOURCE.eq("GENOMISER_SMALL")].drop_duplicates(keys).groupby("GENE").size()},axis=1).fillna(0).astype(int)
    a.out_dir.mkdir(parents=True,exist_ok=True)
    panel_counts.to_csv(a.out_dir/f"{a.sample}_panel_burden_data.tsv",sep="\t")
    # Sort display by number of associations for legibility; not variant priority.
    shown=panel_counts.sort_values(["SV–gene associations","Small allele–gene associations"],ascending=False).head(a.top)
    fig,ax=plt.subplots(1,2,figsize=(11,max(5,.31*len(shown)+2.4)),sharey=True)
    y=np.arange(len(shown))
    ax[0].barh(y,shown.iloc[:,0],color="#0072B2",label="SV–gene")
    ax[1].barh(y,shown.iloc[:,1],color="#B8CCD9",label="All small alleles")
    ax[1].barh(y,shown.iloc[:,2],color="#009E73",height=.45,label="Reported by Genomiser")
    ax[0].set_yticks(y,shown.index)
    ax[0].invert_yaxis()
    for x,label in zip(ax,["Distinct SV–gene associations","Distinct small allele–gene associations"]):
        x.set_xlabel(label);style_axis(x,"x")
    ax[0].set_title("Structural variants");ax[1].set_title("Small variants")
    ax[1].legend(loc="lower right",fontsize=8)
    fig.suptitle("Optic atrophy gene panel: observed candidate burden",fontweight="bold")
    fig.text(.02,.012,"Genes displayed by observed association count, not pathogenicity or native priority.\nGenomiser-reported alleles are an overlapping subset of the plotted small-allele union; different representation can remain separate.",fontsize=8.5,color="#44515E")
    fig.tight_layout(rect=(0,.08,1,.95));save_figure(fig,a.out_dir/f"{a.sample}_panel_variant_burden");plt.close(fig)

    care=f[~f.ACTION_GROUP.str.upper().isin(MISSING) & ~f.ACTION_GENES.str.upper().isin(MISSING)][["ACTION_GROUP","ACTION_GENES"]].drop_duplicates()
    care=care.assign(GENE=care.ACTION_GENES.str.split(r"[;|,]")).explode("GENE")
    care["GENE"]=care.GENE.str.strip()
    care=care[~care.GENE.str.upper().isin(MISSING)].drop_duplicates(["ACTION_GROUP","GENE"])
    if not care.empty:
        c=care.groupby("ACTION_GROUP").GENE.nunique().sort_values()
        fig,ax=plt.subplots(figsize=(9,max(3.2,len(c)*.65+1.6)))
        ax.barh(c.index,c.values,color="#4477AA",height=.6)
        ax.set(xlabel="Distinct annotated genes",title="Relevant management / secondary-findings gene groups")
        for i,n in enumerate(c):ax.annotate(f"{n:,}",(n,i),xytext=(4,0),textcoords="offset points",va="center")
        ax.set_xlim(0,max(c.max(),1)*1.2);style_axis(ax,"x")
        fig.text(.02,.015,"Gene-list membership is not an actionable diagnosis or a confirmed secondary finding.",fontsize=8.5,color="#44515E")
        fig.tight_layout(rect=(0,.08,1,1));save_figure(fig,a.out_dir/f"{a.sample}_care_gene_groups");plt.close(fig)
        care.to_csv(a.out_dir/f"{a.sample}_care_gene_groups_data.tsv",sep="\t",index=False)

if __name__=="__main__":main()
