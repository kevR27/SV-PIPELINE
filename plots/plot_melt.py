#!/usr/bin/env python3
"""MELT mobile-element family and FILTER summaries, counting VCF records."""
import argparse
from collections import Counter
import re
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import pysam
from plot_utils import set_thesis_style, save_figure, style_axis

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",required=True)
    p.add_argument("--out-prefix",required=True,type=Path)
    a=p.parse_args()
    set_thesis_style()
    counts=Counter()
    with pysam.VariantFile(a.input) as vcf:
        for record in vcf:
            text=" ".join(record.alts or ())
            if "MEINFO" in record.info:
                text+=" "+str(record.info["MEINFO"])
            family=next((k for k,pattern in [("ALU",r"ALU"),("LINE1",r"LINE1|\bL1(?:HS)?\b"),("SVA",r"SVA"),("HERVK",r"HERVK|HERV-K")] if re.search(pattern,text,re.I)),"Unknown")
            status="PASS" if "PASS" in record.filter.keys() else "Non-PASS" if record.filter.keys() else "Unfiltered"
            counts[family,status]+=1
    frame=pd.DataFrame([(f,s,n) for (f,s),n in counts.items()],columns=["FAMILY","FILTER","COUNT"])
    a.out_prefix.parent.mkdir(parents=True,exist_ok=True)
    frame.to_csv(str(a.out_prefix)+"_data.tsv",sep="\t",index=False)
    fig,ax=plt.subplots(figsize=(8,4.6))
    if frame.empty:
        ax.text(.5,.5,"No MELT records",transform=ax.transAxes,ha="center")
    else:
        frame.pivot(index="FAMILY",columns="FILTER",values="COUNT").fillna(0).reindex(columns=["PASS","Non-PASS","Unfiltered"],fill_value=0).plot.bar(ax=ax,stacked=True,color=["#4477AA","#D55E00","#B9C1CA"],width=.65,rot=0)
    ax.set(title="MELT mobile-element insertions",xlabel="Insertion family",ylabel="VCF records")
    style_axis(ax)
    fig.text(.02,.02,"Counts describe retained MELT records by FILTER, not independently validated insertion events.",fontsize=8.5,color="#44515E")
    fig.tight_layout(rect=(0,.07,1,1))
    save_figure(fig,a.out_prefix);plt.close(fig)

if __name__=="__main__":main()
