#!/usr/bin/env python3
"""Summarize binned read depth around large deletions and duplications."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sv_gene_relationship import normalize_chrom
from sv_review import event_size


def choose_plot_bin(size_bp: int) -> int:
    """Choose a display bin from SV size.

    Coverage calculations still use the original 10 kb mosdepth windows.
    These larger bins are used only for a cleaner plot.
    """
    if size_bp >= 50_000_000:
        return 1_000_000
    if size_bp >= 10_000_000:
        return 500_000
    if size_bp >= 1_000_000:
        return 250_000
    return 100_000


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--coverage", required=True, help="mosdepth regions BED.gz")
    parser.add_argument("--summary-output", required=True)
    parser.add_argument("--bins-output", required=True)
    parser.add_argument("--min-size", type=int, default=100_000)
    parser.add_argument("--max-flank", type=int, default=5_000_000)
    parser.add_argument("--min-interior-bins", type=int, default=3)
    parser.add_argument("--min-flank-bins", type=int, default=2, help="Minimum valid bins on each side")
    args = parser.parse_args()

    if min(args.min_size, args.max_flank, args.min_interior_bins, args.min_flank_bins) < 1:
        parser.error("Size, flank and bin-count minima must be positive")

    candidates = pd.read_csv(args.candidates, sep="\t", dtype=str, low_memory=False)
    coverage = pd.read_csv(
        args.coverage,
        sep="\t",
        header=None,
        names=["CHROM", "START", "END", "DEPTH"],
        compression="infer",
    )
    coverage["CHROM_NORMALIZED"] = coverage["CHROM"].map(normalize_chrom)
    coverage["START"] = pd.to_numeric(coverage["START"], errors="coerce")
    coverage["END"] = pd.to_numeric(coverage["END"], errors="coerce")
    coverage["DEPTH"] = pd.to_numeric(coverage["DEPTH"], errors="coerce")
    # mosdepth emits non-overlapping bins. Reject malformed or overlapping
    # archived coverage instead of counting the same region as multiple bins.
    geometry_valid = (
        coverage["CHROM_NORMALIZED"].notna()
        & np.isfinite(coverage["START"]) & np.isfinite(coverage["END"])
        & (coverage["START"] >= 0) & (coverage["END"] > coverage["START"])
        & (coverage["START"] % 1 == 0) & (coverage["END"] % 1 == 0)
    )
    if not geometry_valid.all():
        raise ValueError("Coverage BED contains invalid bin coordinates")
    coverage = coverage.sort_values(["CHROM_NORMALIZED", "START", "END"])
    previous_end = coverage.groupby("CHROM_NORMALIZED")["END"].shift()
    if (coverage["START"] < previous_end).any():
        raise ValueError("Coverage BED contains duplicate or overlapping bins")
    # Index the sorted non-overlapping bins once. This avoids scanning all
    # genome-wide coverage bins separately for each structural variant.
    coverage_by_chrom = {chrom: group for chrom, group in coverage.groupby("CHROM_NORMALIZED", sort=False)}

    candidates = candidates[candidates["SVTYPE"].isin(["DEL", "DUP"])].copy()
    candidates["START_NUM"] = pd.to_numeric(candidates["START"], errors="coerce")
    candidates["END_NUM"] = pd.to_numeric(candidates["END"], errors="coerce")
    summary_rows = []
    bin_rows = []

    for sv_id, event_rows in candidates.groupby("SV_ID", sort=False):
        event = event_rows.iloc[0]
        size, _ = event_size(event)
        if size is None or size < args.min_size or pd.isna(event["START_NUM"]) or pd.isna(event["END_NUM"]):
            continue
        event_rows = event_rows.copy()
        panel = (
            event_rows.get("PANEL_STATUS", pd.Series("", index=event_rows.index))
            .fillna("")
            .astype(str)
            .eq("PANEL_GENE")
        )
        mito = (
            event_rows.get("MITOCARTA", pd.Series("", index=event_rows.index))
            .fillna("")
            .astype(str)
            .isin(["NUCLEAR_MITOCHONDRIAL_GENE", "MTDNA_ENCODED_GENE"])
        )
        event_rows["_display_priority"] = panel.astype(int) * 100 + mito.astype(int) * 10
        event_rows = event_rows.sort_values(
            ["_display_priority", "GENE"],
            ascending=[False, True],
        )
        sv = event_rows.iloc[0]
        genes = sorted({
            str(x)
            for x in event_rows["GENE"].dropna().astype(str)
            if str(x) not in {"", ".", "nan", "None"}
        })
        panel_genes = sorted(set(event_rows.loc[panel, "GENE"].dropna().astype(str)))
        mito_genes = sorted(set(event_rows.loc[mito, "GENE"].dropna().astype(str)))
        top_genes = event_rows["GENE"].dropna().astype(str).drop_duplicates().head(12).tolist()

        chrom = sv["CHROM"]
        start = int(sv["START_NUM"])
        end = int(sv["END_NUM"])
        if end < start:
            start, end = end, start

        size = end - start
        flank = min(args.max_flank, max(500_000, int(size * 0.25)))
        region_start = max(0, start - flank)
        region_end = end + flank
        plot_bin = choose_plot_bin(size)

        chrom_bins = coverage_by_chrom.get(normalize_chrom(chrom))
        if chrom_bins is None:
            local = coverage.iloc[:0].copy()
        else:
            lo = chrom_bins["END"].searchsorted(region_start, side="right")
            hi = chrom_bins["START"].searchsorted(region_end, side="left")
            local = chrom_bins.iloc[lo:hi].copy()

        # For anchor-based VCF DEL/DUP coordinates, POS is the reference
        # anchor preceding the event, and [POS, END) is the corresponding
        # BED interval. Exclude bins crossing either breakpoint.
        local["REGION"] = np.where((local["END"] <= start) & (local["START"] >= region_start), "LEFT_FLANK",
            np.where((local["START"] >= end) & (local["END"] <= region_end), "RIGHT_FLANK",
                np.where((local["START"] >= start) & (local["END"] <= end), "SV", "BOUNDARY")))
        local["DEPTH"] = local["DEPTH"].where(np.isfinite(local["DEPTH"]) & (local["DEPTH"] >= 0) & (local["END"] > local["START"]))
        interior = local.loc[local["REGION"] == "SV", "DEPTH"].dropna()
        left = local.loc[local["REGION"] == "LEFT_FLANK", "DEPTH"].dropna()
        right = local.loc[local["REGION"] == "RIGHT_FLANK", "DEPTH"].dropna()
        flank_depth = pd.concat([left, right]).median()
        inside_depth = interior.median()
        depth_ratio = inside_depth / flank_depth if pd.notna(flank_depth) and flank_depth > 0 else np.nan
        if len(interior) < args.min_interior_bins:
            depth_quality = "INSUFFICIENT_INTERIOR_BINS"
        elif min(len(left), len(right)) < args.min_flank_bins:
            depth_quality = "INSUFFICIENT_FLANK_BINS"
        elif not (left.median() > 0 and right.median() > 0):
            depth_quality = "UNUSABLE_FLANK_BASELINE"
        else:
            depth_quality = "ENOUGH_VALID_BINS"

        if depth_quality != "ENOUGH_VALID_BINS" or not np.isfinite(depth_ratio):
            pattern = "NOT_EVALUABLE"
        elif sv["SVTYPE"] == "DEL":
            pattern = "CONSISTENT_WITH_LOSS" if depth_ratio < 0.75 else "NOT_CLEAR"
        else:
            pattern = "CONSISTENT_WITH_GAIN" if pd.notna(depth_ratio) and depth_ratio > 1.25 else "NOT_CLEAR"

        summary_rows.append({
            "SV_ID": sv_id,
            "GENE": sv.get("GENE", "."),
            "LEAD_GENE": sv.get("GENE", "."),
            "CANDIDATE_GENE_COUNT": len(genes),
            "CANDIDATE_GENES_IN_SV": ";".join(genes) if genes else ".",
            "PANEL_GENES_IN_SV": ";".join(panel_genes) if panel_genes else ".",
            "MITOCARTA_GENES_IN_SV": ";".join(mito_genes) if mito_genes else ".",
            "TOP_RELEVANT_GENES": ";".join(top_genes) if top_genes else ".",
            "CHROM": chrom,
            "START": start,
            "END": end,
            "SVTYPE": sv["SVTYPE"],
            "SV_SIZE_BP": size,
            "MEDIAN_DEPTH_INSIDE": round(float(inside_depth), 3) if pd.notna(inside_depth) else ".",
            "MEDIAN_DEPTH_FLANKS": round(float(flank_depth), 3) if pd.notna(flank_depth) else ".",
            "DEPTH_RATIO": round(float(depth_ratio), 4) if pd.notna(depth_ratio) else ".",
            "DEPTH_PATTERN": pattern,
            "DEPTH_QUALITY": depth_quality,
            "DEPTH_INTERIOR_BINS": len(interior),
            "DEPTH_LEFT_FLANK_BINS": len(left),
            "DEPTH_RIGHT_FLANK_BINS": len(right),
            "DEPTH_INTERPRETATION_SCOPE": (
                "DESCRIPTIVE_SAME_BAM_LOCAL_DEPTH_NOT_INDEPENDENT_VALIDATION"
            ),
            "PLOT_BIN_BP": plot_bin,
        })

        local["PLOT_START"] = (local["START"] // plot_bin) * plot_bin
        grouped = (
            local.groupby(["CHROM", "PLOT_START"], as_index=False)
            .agg(DEPTH=("DEPTH", "median"))
        )
        grouped["PLOT_END"] = grouped["PLOT_START"] + plot_bin
        grouped["SV_ID"] = sv_id
        grouped["GENE"] = sv.get("GENE", ".")
        grouped["LEAD_GENE"] = sv.get("GENE", ".")
        grouped["SVTYPE"] = sv["SVTYPE"]
        grouped["SV_START"] = start
        grouped["SV_END"] = end
        grouped["NORMALIZED_DEPTH"] = (
            grouped["DEPTH"] / flank_depth
            if pd.notna(flank_depth) and flank_depth > 0
            else np.nan
        )
        bin_rows.extend(grouped.to_dict("records"))

    summary = pd.DataFrame(
        summary_rows,
        columns=[
            "SV_ID", "GENE", "LEAD_GENE", "CANDIDATE_GENE_COUNT", "CANDIDATE_GENES_IN_SV",
            "PANEL_GENES_IN_SV", "MITOCARTA_GENES_IN_SV", "TOP_RELEVANT_GENES",
            "CHROM", "START", "END", "SVTYPE",
            "SV_SIZE_BP", "MEDIAN_DEPTH_INSIDE", "MEDIAN_DEPTH_FLANKS",
            "DEPTH_RATIO", "DEPTH_PATTERN", "DEPTH_QUALITY", "DEPTH_INTERIOR_BINS",
            "DEPTH_LEFT_FLANK_BINS", "DEPTH_RIGHT_FLANK_BINS", "DEPTH_INTERPRETATION_SCOPE",
            "PLOT_BIN_BP",
        ],
    )
    bins = pd.DataFrame(
        bin_rows,
        columns=[
            "CHROM", "PLOT_START", "DEPTH", "PLOT_END", "SV_ID", "GENE", "LEAD_GENE",
            "SVTYPE", "SV_START", "SV_END", "NORMALIZED_DEPTH",
        ],
    )

    summary_path = Path(args.summary_output)
    bins_path = Path(args.bins_output)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    bins_path.parent.mkdir(parents=True, exist_ok=True)

    summary.to_csv(summary_path, sep="\t", index=False)
    bins.to_csv(bins_path, sep="\t", index=False)
    print(f"[OK] large_sv_depth={len(summary)} output={summary_path}")
    print(f"[OK] plotted_bins={len(bins)} output={bins_path}")


if __name__ == "__main__":
    main()
