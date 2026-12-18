#!/usr/bin/env python3
"""Native Genomiser figures: keep gene/model, variant and clinical units separate."""
import argparse
from pathlib import Path
import re
import textwrap

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from plot_utils import read_tsv, save_figure, set_thesis_style, style_axis

NA = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL", "NOT_PROVIDED", "NOT_AVAILABLE"}
PALETTE = {"PATHOGENIC": "#D55E00", "LIKELY_PATHOGENIC": "#E69F00",
           "UNCERTAIN_SIGNIFICANCE": "#56B4E9", "LIKELY_BENIGN": "#009E73",
           "BENIGN": "#0072B2", "UNAVAILABLE": "#B9C1CA",
           "MULTIPLE_REPORTED_VALUES": "#CC79A7", "CONFLICTING_PATHOGENICITY_INTERPRETATIONS": "#CC79A7",
           "BENIGN_OR_LIKELY_BENIGN": "#009E73", "PATHOGENIC_OR_LIKELY_PATHOGENIC": "#D55E00"}


def clean(v):
    s = str(v).strip()
    return "UNAVAILABLE" if s.upper() in NA else s.upper()


def field(df, name):
    return df[name].map(clean) if name in df else pd.Series("UNAVAILABLE", index=df.index)


def label(s):
    return textwrap.fill(str(s).replace("_", " ").capitalize(), width=31)


def collapse(values):
    states = set(values) - {"UNAVAILABLE"}
    return next(iter(states)) if len(states) == 1 else "MULTIPLE_REPORTED_VALUES" if states else "UNAVAILABLE"


def bar(ax, counts, title, xlabel, colors=None, limit=14):
    counts = counts.sort_values(ascending=False)
    if len(counts) > limit:
        counts = pd.concat([counts.iloc[:limit-1], pd.Series({"Other reported categories": counts.iloc[limit-1:].sum()})])
    if counts.empty:
        ax.text(.5, .5, "No evaluable records", transform=ax.transAxes, ha="center")
        ax.set_axis_off()
        return
    y = np.arange(len(counts))
    ax.barh(y, counts.values, color=[(colors or {}).get(k, "#4477AA") for k in counts.index], height=min(.64,max(.22,len(counts)*.13)))
    ax.set_yticks(y, [label(k) for k in counts.index])
    ax.invert_yaxis()
    ax.set_xlim(0, max(1, counts.max()) * 1.24)
    for i, n in enumerate(counts):
        ax.annotate(f"{n:,}", (n, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=9)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    style_axis(ax, "x")


def finish(fig, prefix, note):
    fig.text(.02, .014, textwrap.fill(note, width=145), color="#44515E", fontsize=9, va="bottom")
    fig.tight_layout(rect=(0, .075, 1, .95))
    save_figure(fig, prefix)
    plt.close(fig)


def consequence_scope(value):
    # Explicit conservative vocabulary; mixed or unfamiliar consequences remain separate.
    v = value.lower().replace(" ", "_")
    if v == "unavailable":
        return "Unavailable"
    coding = ("missense", "synonymous", "frameshift", "stop_gained", "stop_lost", "start_lost",
              "inframe", "coding_sequence", "protein_altering")
    noncoding = ("intron", "intergenic", "upstream", "downstream", "regulatory", "utr", "non_coding",
                 "noncoding", "tf_binding", "promoter", "non_coding_transcript")
    if "splice" in v:
        return "Splice-related"
    c, n = any(x in v for x in coding), any(x in v for x in noncoding)
    return "Coding" if c and not n else "Non-coding" if n and not c else "Other / mixed"


def model_figures(g, out, sample, top):
    if not {"GENE_SYMBOL", "#RANK", "MOI"}.issubset(g):
        raise ValueError("Native Genomiser gene report requires GENE_SYMBOL, #RANK, MOI")
    g = g.copy()
    g["rank"] = pd.to_numeric(g["#RANK"], errors="coerce")
    g["combined"] = pd.to_numeric(g.get("EXOMISER_GENE_COMBINED_SCORE"), errors="coerce")
    g["phenotype"] = pd.to_numeric(g.get("EXOMISER_GENE_PHENO_SCORE"), errors="coerce")
    g["variant"] = pd.to_numeric(g.get("EXOMISER_GENE_VARIANT_SCORE"), errors="coerce")
    g = g[g["GENE_SYMBOL"].notna() & g["rank"].ge(1)].drop_duplicates()
    model = g.drop_duplicates(["GENE_SYMBOL", "MOI", "rank"])
    best = g.sort_values(["rank", "GENE_SYMBOL", "MOI"], kind="stable").drop_duplicates("GENE_SYMBOL")
    topg = best.head(top)
    fig, axes = plt.subplots(1, 2, figsize=(12.7, max(6, .29 * len(topg) + 2.5)), gridspec_kw={"width_ratios":[1.25, 1]})
    ax = axes[0]
    if not topg.empty:
        y = np.arange(len(topg))
        ax.barh(y, topg["combined"], color="#4477AA", height=.6, label="Combined gene score")
        ax.scatter(topg["phenotype"], y, color="#009E73", label="Phenotype score", zorder=3, s=22)
        ax.set_yticks(y, [f"{r} · {gene}" for r, gene in zip(topg["rank"].astype(int), topg["GENE_SYMBOL"])])
        ax.invert_yaxis()
        ax.set_xlim(0, 1.06)
        ax.set_xlabel("Native score")
        ax.legend(loc="lower right")
    else:
        ax.text(.5,.5,"No ranked genes",transform=ax.transAxes,ha="center")
    style_axis(ax,"x")
    ax.set_title("Highest-ranked unique genes")
    bar(axes[1], model["MOI"].fillna("Unavailable").value_counts(), "Reported inheritance models", "Gene–rank–inheritance records")
    fig.suptitle("Genomiser gene prioritisation", fontweight="bold")
    finish(fig, out / f"{sample}_genomiser_gene_ranking", "One best native rank per gene for display; ties at the display boundary may be truncated. Inheritance counts are model records, not diagnosed inheritance.")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    values = model.dropna(subset=["phenotype","variant"])
    axes[0].scatter(values["phenotype"], values["variant"], s=22, alpha=.55, color="#0072B2", rasterized=True, edgecolors="none")
    axes[0].set(xlabel="Native phenotype score", ylabel="Native gene variant score", title="Phenotype and variant evidence", xlim=(0,1.02), ylim=(0,1.02))
    for _, r in topg.head(5).dropna(subset=["phenotype","variant"]).iterrows():
        axes[0].annotate(r["GENE_SYMBOL"], (r["phenotype"],r["variant"]), xytext=(4,4), textcoords="offset points", fontsize=8)
    axes[1].hist(model["combined"].dropna(), bins=np.linspace(0,1,21), color="#4477AA", edgecolor="white")
    axes[1].set(xlabel="Native combined gene score", ylabel="Gene–rank–inheritance records", title="Combined score distribution")
    for ax in axes: style_axis(ax)
    finish(fig, out / f"{sample}_genomiser_score_distribution", "The scores and rankings are reported by Genomiser, not independent evidence of causality.")
    topg[["GENE_SYMBOL","#RANK","MOI","combined","phenotype","variant"]].to_csv(out/f"{sample}_genomiser_gene_ranking_data.tsv",sep="\t",index=False)


def variant_figures(v, out, clinical, sample):
    keys = ["CONTIG","START","END","REF","ALT"]
    if not set(keys).issubset(v):
        raise ValueError("Genomiser variant report lacks exact allele coordinates")
    v = v.dropna(subset=keys).copy()
    v = v[~v[keys].astype(str).apply(lambda s:s.str.strip().isin(["", "."])).any(axis=1)]
    for name in ["CLINVAR_PRIMARY_INTERPRETATION","CLINVAR_STAR_RATING","EXOMISER_ACMG_CLASSIFICATION",
                 "EXOMISER_ACMG_DISEASE_ID","FUNCTIONAL_CLASS","CONTRIBUTING_VARIANT","GENE_SYMBOL"]:
        v[name] = field(v, name)
    # Native report alleles, including reported SVs; don't infer identity across coordinate representations.
    agg = v.groupby(keys, sort=False, dropna=False).agg(
        CLINVAR=("CLINVAR_PRIMARY_INTERPRETATION", collapse), STARS=("CLINVAR_STAR_RATING", collapse),
        FUNCTION=("FUNCTIONAL_CLASS", collapse),
        CONTRIBUTION=("CONTRIBUTING_VARIANT", lambda x:"At least one contributing model" if set(x)&{"1","TRUE","YES"} else "Noncontributing in all reports" if set(x)<={"0","FALSE","NO"} else "Unresolved")).reset_index()
    agg["SCOPE"] = agg["FUNCTION"].map(consequence_scope)
    # Disease-specific unit; no cross-disease ACMG comparison or forced agreement.
    acmg = v.groupby(keys+["GENE_SYMBOL","EXOMISER_ACMG_DISEASE_ID"], sort=False, dropna=False)["EXOMISER_ACMG_CLASSIFICATION"].agg(collapse)
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.6), gridspec_kw={"width_ratios":[1.35,1,1]})
    bar(axes[0], agg["FUNCTION"].value_counts(), "Functional consequences", "Distinct reported alleles")
    bar(axes[1], agg["SCOPE"].value_counts(), "Genomic scope", "Distinct reported alleles", {"Coding":"#4477AA","Non-coding":"#009E73","Splice-related":"#E69F00","Other / mixed":"#909BA7"})
    bar(axes[2], agg["CONTRIBUTION"].value_counts(), "Model contribution", "Distinct reported alleles")
    fig.suptitle("Genomiser variant reporting",fontweight="bold")
    finish(fig,out/f"{sample}_genomiser_variant_scope","Exact native allele keys; multiple functional annotations may remain mixed. These are reported variants, not the complete sequencing callset.")
    fig, axes = plt.subplots(1, 3, figsize=(15,6.1), gridspec_kw={"width_ratios":[1.2,.8,1.2]})
    bar(axes[0], agg["CLINVAR"].value_counts(), "ClinVar interpretation", "Distinct reported alleles", PALETTE)
    bar(axes[1], agg["STARS"].value_counts(), "ClinVar review stars", "Distinct reported alleles")
    bar(axes[2], acmg.value_counts(), "Exomiser ACMG classification", "Allele–gene–disease records", PALETTE)
    fig.suptitle("Independent clinical annotations",fontweight="bold")
    finish(fig,clinical/f"{sample}_genomiser_clinical_classification","ClinVar submissions and Exomiser disease-specific classification are different evidence sources. Missing and conflicting values are shown separately; absence is not benign.")
    pd.concat({"Functional_class":agg.FUNCTION.value_counts(),"Scope":agg.SCOPE.value_counts(),"Contribution":agg.CONTRIBUTION.value_counts()},names=["Panel","Category"]).rename("Count").to_csv(out/f"{sample}_genomiser_variant_scope_data.tsv",sep="\t")
    pd.concat({"ClinVar":agg.CLINVAR.value_counts(),"ClinVar_stars":agg.STARS.value_counts(),"Exomiser_ACMG":acmg.value_counts()},names=["Panel","Category"]).rename("Count").to_csv(clinical/f"{sample}_genomiser_clinical_classification_data.tsv",sep="\t")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genes",required=True)
    p.add_argument("--variants",required=True)
    p.add_argument("--out-dir",required=True,type=Path)
    p.add_argument("--sample",required=True)
    p.add_argument("--top",type=int,default=25)
    args=p.parse_args()
    set_thesis_style()
    out=args.out_dir/"07_phenotype_and_genomiser"
    clinical=args.out_dir/"06_clinical_classification"
    for folder in (out,clinical): folder.mkdir(parents=True,exist_ok=True)
    model_figures(read_tsv(args.genes),out,args.sample,args.top)
    variant_figures(read_tsv(args.variants),out,clinical,args.sample)

if __name__=="__main__":
    main()
