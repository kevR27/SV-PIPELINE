#!/usr/bin/env python3
"""Compact patient-by-gene comparison, without combining evidence into a rank."""
import argparse
from common import *
from style import *
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--table",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    rows=list(tsv_rows(a.table));samples=list(dict.fromkeys(r["SAMPLE"] for r in rows));genes=list(dict.fromkeys(r["GENE"] for r in rows));by={(r["SAMPLE"],r["GENE"]):r for r in rows}
    states={"NO_REDUCTION_DETECTED":(0,"No reduction detected","#D4E5E8"),"REDUCED_HETEROZYGOSITY_WITH_LOW_DEPTH":(1,"Reduced heterozygosity, low depth","#D55E00"),"REDUCED_HETEROZYGOSITY_NEAR_BASELINE_DEPTH":(2,"Reduced heterozygosity, near-baseline depth","#0072B2"),"REDUCED_HETEROZYGOSITY_OTHER_DEPTH":(3,"Reduced heterozygosity, other depth","#E69F00"),"REDUCED_HETEROZYGOSITY_DEPTH_UNAVAILABLE":(4,"Reduced heterozygosity, depth unresolved","#CC79A7")}
    colors=[v[2] for v in states.values()]+["#E5E7EB"]
    style();fig,axs=plt.subplots(1,3,figsize=(max(11,3*len(genes)*.42+4),max(4.5,.4*len(samples)+2.5)),layout="constrained")
    fig.suptitle("Selected optic atrophy loci  |  patient-level evidence",fontsize=15,fontweight="bold")
    for j,(ax,title,field) in enumerate(zip(axs,["A  •  Heterozygosity pattern","B  •  SV disruption candidates","C  •  Predicted small-variant LoF"],["LOH_PATTERN","SV_POTENTIAL_DISRUPTION_ANY_TX","SMALL_PREDICTED_LOF_ANY_TX"])):
        if j==0:
            data=np.array([[states.get(by[s,g][field],(5,))[0] for g in genes] for s in samples]);ax.imshow(data,cmap=ListedColormap(colors),norm=BoundaryNorm(np.arange(-.5,6),6),aspect="auto")
            present=set(data.flatten());handles=[Patch(facecolor=v[2],label=v[1]) for v in states.values() if v[0] in present]
            if 5 in present:handles.append(Patch(facecolor=colors[5],label="Insufficient evidence / ploidy unresolved"))
            ax.legend(handles=handles,loc="upper left",bbox_to_anchor=(0,-.17),fontsize=8)
        else:
            data=np.array([[num(by[s,g][field]) if num(by[s,g][field]) is not None else -1 for g in genes] for s in samples])
            from matplotlib.colors import LinearSegmentedColormap
            cmap=LinearSegmentedColormap.from_list("count",["#F3F6F7","#0072B2"]);cmap.set_under("#E5E7EB")
            ax.imshow(data,cmap=cmap,vmin=0,vmax=max(1,float(data.max())),aspect="auto")
            for i,s in enumerate(samples):
                for k,g in enumerate(genes):
                    v=data[i,k];ax.text(k,i,"NA" if v<0 else str(int(v)),ha="center",va="center",fontsize=10,color="white" if v>max(1,data.max())*.55 else "#263746")
        ax.set_title(title,fontsize=11);ax.set_xticks(range(len(genes)),genes,rotation=35,ha="right");ax.set_yticks(range(len(samples)),samples if j==0 else [""]*len(samples));ax.set_xticks(np.arange(len(genes)+1)-.5,minor=True);ax.set_yticks(np.arange(len(samples)+1)-.5,minor=True);ax.grid(which="minor",color="white",linewidth=1.5);ax.tick_params(which="minor",bottom=False,left=False)
    save(fig,a.out)
if __name__=="__main__":main()
