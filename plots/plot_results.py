#!/usr/bin/env python3
"""Score-free replacement for legacy generic-gene-priority figures.

Selection is by existing event order within each rank group; display counts
are not ranks. All observations are from distinct master SV–gene pairs.
"""
import argparse
from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from plot_utils import save_figure, set_thesis_style, abs_svlen
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from results_views import read_results, sv_gene_rows, event_rows

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}
CHECKS = ["QUALITY_CHECK", "CLASSIFICATION_CHECK", "POPULATION_CHECK", "GENE_DISEASE_CHECK"]

def series(df, col):
    return df[col].fillna(".").astype(str) if col in df else pd.Series(".", index=df.index)

def known(s):
    return ~s.str.upper().isin(MISSING)

def save_table_plot(data, prefix, title, xlabel):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(str(prefix) + "_data.tsv", sep="\t", na_rep=".")
    fig, ax = plt.subplots(figsize=(12, max(4, min(18, .38 * len(data) + 2))))
    if data.empty or not len(data.columns):
        ax.text(.5, .5, "No evaluable observations", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
    else:
        data.iloc[::-1].plot.barh(ax=ax, stacked=True, width=.72)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("")
        ax.legend(loc="best", fontsize=8)
    ax.set_title(title)
    fig.tight_layout()
    save_figure(fig, prefix, dpi=300)
    plt.close(fig)

def counts(frame, row, col):
    if frame.empty:
        return pd.DataFrame()
    return pd.crosstab(frame[row], frame[col])

def native_hpo(frame, prefix):
    source = frame[["SV_RANK_CATEGORY", "SV_RANK", "SV_ID", "GENE"]].copy()
    source["EXOMISER_HPO_SCORE"] = pd.to_numeric(series(frame, "EXOMISER_HPO_SCORE"), errors="coerce")
    source["EXOMISER_HPO_STATUS"] = series(frame, "EXOMISER_HPO_STATUS")
    source["EXOMISER_HPO_QUERY_SCOPE"] = series(frame, "EXOMISER_HPO_QUERY_SCOPE")
    source["MONARCH_HON_HPO"] = series(frame, "MONARCH_HON_HPO")
    source["MONARCH_PATIENT_HPO"] = series(frame, "MONARCH_PATIENT_HPO")
    prefix.parent.mkdir(parents=True, exist_ok=True)
    source.to_csv(str(prefix) + "_data.tsv", sep="\t", index=False, na_rep=".")
    fig, ax = plt.subplots(figsize=(10, max(3, min(20, .35 * len(source) + 2))))
    if source.empty:
        ax.text(.5, .5, "No SV–gene associations", ha="center", transform=ax.transAxes)
        ax.set_axis_off()
    else:
        y = np.arange(len(source))
        values = source["EXOMISER_HPO_SCORE"].where(source["EXOMISER_HPO_STATUS"].eq("EVALUATED"))
        ax.scatter(values, y, label="Native score")
        for i, v in enumerate(values):
            if pd.isna(v):
                ax.text(.01, i, "Unavailable", va="center", fontsize=7)
        ax.set_yticks(y, [f"{r.GENE} | {r.SV_ID} | {r.SV_RANK_CATEGORY}:{r.SV_RANK}" for r in source.itertuples()], fontsize=7)
        ax.invert_yaxis()
        ax.set_xlim(-.02, 1.02)
        ax.set_xlabel("Native AnnotSV / Exomiser phenotype score (not pathogenicity)")
    ax.set_title("Phenotype query evidence by SV–gene association")
    fig.tight_layout()
    save_figure(fig, prefix, dpi=300)
    plt.close(fig)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, help="Authoritative results or deduplicated master SV–gene view")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--top-n", type=int, default=25)
    args = p.parse_args()
    set_thesis_style()
    if args.top_n < 1:
        p.error("--top-n must be positive")
    rows, fields = read_results(args.input)
    raw = pd.DataFrame(sv_gene_rows(rows), columns=[f for f in fields if not f.startswith("GENOMISER_")])
    events = pd.DataFrame(event_rows(rows), columns=["SV_ID","SVTYPE","CHROM","START","END","CHR2","POS2","SVLEN","SV_RANK_CATEGORY","SV_RANK"])
    frame = raw.loc[known(series(raw, "GENE"))].copy()
    out = Path(args.out_dir)
    def prefix(folder, name):
        return out / folder / (args.sample + "_" + name)
    # Select display genes from both existing event groups, preserving order.
    selected_genes = list(dict.fromkeys(g for _, group in frame.groupby("SV_RANK_CATEGORY", sort=False)
                                       for g in group["GENE"].drop_duplicates().head(args.top_n)))
    selected = frame[frame["GENE"].isin(selected_genes)].copy()
    # No gene is assigned a composite score; counts are distinct associations.
    save_table_plot(counts(selected, "GENE", "SVTYPE"), prefix("05_candidate_prioritization", "candidate_genes"),
                    "SV types affecting selected genes", "Distinct SV–gene associations")
    sizes = abs_svlen(selected)
    selected["SIZE_CLASS"] = pd.cut(sizes, [0, 1000, 100000, 1000000, 10000000, np.inf],
                                    labels=["<1 kb", "1–100 kb", "100 kb–1 Mb", "1–10 Mb", "≥10 Mb"],
                                    right=False).astype(object)
    selected["SIZE_CLASS"] = selected["SIZE_CLASS"].fillna("Unknown length")
    selected.loc[selected["SVTYPE"].isin(["BND", "TRA"]), "SIZE_CLASS"] = "Breakend"
    save_table_plot(counts(selected, "GENE", "SIZE_CLASS"), prefix("05_candidate_prioritization", "gene_sv_spectrum"),
                    "SV size spectrum by gene", "Distinct SV–gene associations")
    # Selected associations, not a gene maximum propagated across variants.
    display = pd.concat([g.head(args.top_n) for _, g in selected.groupby("SV_RANK_CATEGORY", sort=False)],
                        ignore_index=True) if not selected.empty else selected
    native_hpo(display, prefix("06_phenotype", "gene_hpo"))
    effects = series(selected, "SV_GENE_RELATIONSHIP")
    selected["RELATIONSHIP"] = effects
    save_table_plot(counts(selected, "GENE", "RELATIONSHIP"), prefix("11_sv_gene_associations", "sv_gene_associations"),
                    "SV–gene geometry: direct, proximal and interval context", "Distinct SV–gene associations")
    # Count reported flags only; no flag is not proof of normal evidence.
    summaries = {}
    for name in CHECKS:
        values = series(selected, name)
        summaries[name] = selected.assign(_available=known(values)).groupby("GENE")["_available"].sum()
    summary = pd.DataFrame(summaries).reindex(selected_genes)
    # Use separate panels rather than adding counts from unrelated checks.
    prefix2 = prefix("10_integrated_evidence", "gene_multimodal_evidence")
    prefix2.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(str(prefix2) + "_data.tsv", sep="\t", na_rep=".")
    fig, ax = plt.subplots(figsize=(10, max(3, min(18, .32 * len(summary) + 2))))
    if summary.empty:
        ax.text(.5, .5, "No SV–gene associations", ha="center", transform=ax.transAxes)
        ax.set_axis_off()
    else:
        im = ax.imshow(summary.to_numpy(dtype=float), aspect="auto", interpolation="nearest", cmap="Blues")
        ax.set_xticks(range(len(CHECKS)), CHECKS, rotation=25, ha="right", fontsize=8)
        ax.set_yticks(range(len(summary)), summary.index, fontsize=8)
        fig.colorbar(im, ax=ax, label="Associations with a review flag")
    ax.set_title("Evidence review flags, not pathogenicity")
    fig.tight_layout()
    save_figure(fig, prefix2, dpi=300)
    plt.close(fig)
    # Large/complex events remain visible even when intergenic.
    large = events.loc[abs_svlen(events).ge(100000) | events["SVTYPE"].isin(["INV", "BND", "TRA"])].copy()
    save_table_plot(counts(large, "SV_RANK_CATEGORY", "SVTYPE"), prefix("03_sv_landscape/very_large_sv", "large_complex_candidates"),
                    "Large and breakpoint-defined master SVs", "Unique SV IDs")

if __name__ == "__main__":
    main()
