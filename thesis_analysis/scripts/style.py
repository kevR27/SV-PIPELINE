"""Shared publication PDF style; no additional image formats."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS={"DEL":"#0072B2","DUP":"#009E73","INV":"#CC79A7","INS":"#E69F00","BND":"#D55E00","CNV":"#56B4E9","OTHER":"#697887"}
def style():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.titlesize":12,"axes.titleweight":"semibold","axes.titlelocation":"left","axes.labelcolor":"#263746","text.color":"#263746","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#ACB5BF","xtick.color":"#44515E","ytick.color":"#44515E","legend.frameon":False,"figure.facecolor":"white","axes.facecolor":"white","pdf.fonttype":42,"savefig.facecolor":"white"})
def grid(ax,axis="y"):
    ax.grid(axis=axis,color="#E5EBF0",linewidth=.65);ax.set_axisbelow(True)
def save(fig,path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,format="pdf",dpi=600,bbox_inches="tight",pad_inches=.15)
    plt.close(fig)
