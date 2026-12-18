#!/usr/bin/env python3
"""Shared utilities for thesis-quality SV pipeline figures."""

from __future__ import annotations

import math
from cycler import cycler
import tempfile
from pathlib import Path
from typing import Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MISSING_VALUES = {"", ".", "NA", "N/A", "nan", "NaN", "NAN", "None", None}

# Okabe-Ito-inspired, color-blind-friendly palette kept consistent across figures.
SVTYPE_COLORS = {
    "DEL": "#0072B2",
    "INS": "#E69F00",
    "DUP": "#009E73",
    "INV": "#CC79A7",
    "BND": "#D55E00",
    "CNV": "#56B4E9",
    "OTHER": "#999999",
}

CALLER_COLORS = {
    "Manta": "#0072B2",
    "GRIDSS": "#CC79A7",
    "Sniffles2": "#0072B2",
    "cuteSV": "#E69F00",
    "Delly": "#009E73",
}

SUPPORT_COLORS = {
    "SINGLE_CALLER": "#BDBDBD",
    "TWO_CALLER": "#56B4E9",
    "MULTICALLER": "#0072B2",
    "UNKNOWN": "#999999",
}


def set_thesis_style() -> None:
    """Apply one reproducible publication/thesis style to all figures."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Liberation Sans"],
            "font.size": 11,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "text.color": "#263746",
            "axes.labelcolor": "#263746",
            "axes.edgecolor": "#ACB5BF",
            "xtick.color": "#44515E",
            "ytick.color": "#44515E",
            "axes.titleweight": "semibold",
            "axes.titlelocation": "left",
            "axes.titlepad": 9,
            "legend.frameon": False,
            "axes.prop_cycle": cycler(color=["#0072B2", "#009E73", "#E69F00", "#CC79A7", "#D55E00", "#56B4E9", "#657384"]),
            "savefig.facecolor": "white",
            "savefig.pad_inches": 0.15,
            "axes.titlesize": 13,
            "axes.labelsize": 11,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.bbox": "tight",
        }
    )


def read_tsv(
    path: str | Path,
    required: Iterable[str] | None = None,
    usecols: Iterable[str] | None = None,
) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    # Use object dtype deliberately. This preserves the historical plotting
    # semantics across pandas versions and avoids routing very large evidence
    # strings through pandas' nullable StringDtype machinery.
    df = pd.read_csv(
        path,
        sep="\t",
        dtype=object,
        low_memory=False,
        usecols=list(usecols) if usecols is not None else None,
    )
    if required:
        missing = [c for c in required if c not in df.columns]
        if missing:
            raise ValueError(
                f"{path} is missing required columns: {', '.join(missing)}. "
                f"Available columns: {', '.join(df.columns)}"
            )
    return df


def first_existing(df: pd.DataFrame, candidates: Iterable[str]) -> str | None:
    lower = {str(c).lower(): c for c in df.columns}
    for name in candidates:
        if name in df.columns:
            return name
        found = lower.get(name.lower())
        if found is not None:
            return found
    return None


def clean_string(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.strip()


def numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series.replace(list(MISSING_VALUES), np.nan), errors="coerce")


def normalize_svtype(series: pd.Series) -> pd.Series:
    raw = clean_string(series).str.upper()
    out = pd.Series("OTHER", index=raw.index, dtype=object)
    for svtype in ["DEL", "INS", "DUP", "INV", "BND", "CNV"]:
        out.loc[raw.str.contains(svtype, regex=False, na=False)] = svtype
    out.loc[raw.isin(["TRA", "CTX", "TRANSLOCATION"])] = "BND"
    return out


def abs_svlen(df: pd.DataFrame) -> pd.Series:
    # Current results already contain the validated event size. Missing sizes
    # are intentional (e.g. unknown insertion length), not zero-length SVs.
    if "SV_SIZE_BP" in df:
        values = numeric(df["SV_SIZE_BP"])
        values = values.where(values.gt(0) & np.isfinite(values))
        type_col = first_existing(df, ["SVTYPE", "SV_type", "Type"])
        if type_col:
            values = values.mask(normalize_svtype(df[type_col]).eq("BND"))
        return values
    col = first_existing(df, ["SVLEN", "SV_Length", "SV_length", "Length"])
    if col is not None:
        values = numeric(df[col]).abs()
    else:
        values = pd.Series(np.nan, index=df.index, dtype=float)

    start_col = first_existing(df, ["START", "POS", "SV_start", "Start"])
    end_col = first_existing(df, ["END", "SV_end", "End"])
    if start_col and end_col:
        fallback = (numeric(df[end_col]) - numeric(df[start_col])).abs()
        type_col = first_existing(df,["SVTYPE","SV_type","Type"])
        if type_col:
            kind = normalize_svtype(df[type_col])
            fallback = fallback.where(kind.isin(["DEL","DUP","INV","CNV"]))
        values = values.fillna(fallback)
    type_col = first_existing(df,["SVTYPE","SV_type","Type"])
    if type_col:
        # A remote BND coordinate is not a length, even if a caller supplied SVLEN.
        values = values.mask(normalize_svtype(df[type_col]).eq("BND"))
    return values


def unique_master_svs(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse integrated one-row-per-(SV,gene) tables to one row per master SV."""
    id_col = first_existing(df, ["SV_ID", "ID", "AnnotSV_ID"])
    if id_col is None:
        raise ValueError("Could not identify an SV ID column for deduplication.")
    return df.drop_duplicates(subset=[id_col], keep="first").copy()


def chromosome_sort_key(value: str):
    x = str(value).replace("chr", "", 1)
    if x.isdigit():
        return (0, int(x))
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return (0, order.get(x.upper(), 1000)) if x.upper() in order else (1, x)


def add_panel_label(ax, label: str) -> None:
    ax.text(
        -0.08,
        1.05,
        label,
        transform=ax.transAxes,
        fontsize=14,
        fontweight="bold",
        va="top",
        ha="right",
    )


def style_axis(ax, grid_axis: str = "y") -> None:
    ax.grid(axis=grid_axis, color="#E6E6E6", linewidth=0.7)
    ax.set_axisbelow(True)
    ax.spines["left"].set_color("#BDBDBD")
    ax.spines["bottom"].set_color("#BDBDBD")


def save_figure(fig, out_prefix: str | Path, dpi: int = 600) -> list[Path]:
    """Save one publication PDF. Vector text/lines; raster layers use >=600 dpi."""
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    path = Path(f"{prefix}.pdf")
    # Render atomically, without buffering a potentially large PDF in RAM.
    with tempfile.NamedTemporaryFile(dir=prefix.parent, suffix=".pdf", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        fig.savefig(temporary, format="pdf", dpi=max(dpi, 600), facecolor="white")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return [path]


def parse_semicolon_numeric(value) -> list[float]:
    if value in MISSING_VALUES:
        return []
    values = []
    for token in str(value).replace(",", ";").split(";"):
        token = token.strip()
        if not token:
            continue
        try:
            x = float(token)
        except ValueError:
            continue
        if math.isfinite(x):
            values.append(x)
    return values

