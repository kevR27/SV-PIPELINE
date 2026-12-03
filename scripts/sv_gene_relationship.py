"""SV–gene geometry and transcript relationships, independent of ranking."""
from __future__ import annotations

import json
import math

import numpy as np
import pandas as pd

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL", "UNKNOWN"}
DIRECT_RELATIONSHIPS = {
    "WHOLE_GENE_DOSAGE_CONTEXT", "PARTIAL_GENE_OVERLAP",
    "INSERTION_WITHIN_TRANSCRIPT", "BREAKPOINT_WITHIN_TRANSCRIPT",
}


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def normalize_chrom(value) -> str | None:
    text = str(value or "").strip()
    if text.upper() in MISSING:
        return None
    return text if text.startswith("chr") else "chr" + text


def transcript_intervals(row, gene: str, json_col: str | None):
    raw = row.get(json_col, ".") if json_col else "."
    try:
        records = (
            json.loads(raw)
            if str(raw).strip().upper() not in MISSING
            else []
        )
    except Exception:
        records = []

    intervals = []
    for record in records:
        if str(record.get("Gene_name", "")).strip().upper() != gene.upper():
            continue

        start = number(record.get("Tx_start"))
        end = number(record.get("Tx_end"))
        chrom = normalize_chrom(
            record.get("SV_chrom", row.get("CHROM", "."))
        )

        if start is None or end is None or chrom is None:
            continue

        if end < start:
            start, end = end, start

        intervals.append((chrom, int(start), int(end)))

    return intervals


def annotsv_gene_record(
    row,
    gene: str,
    json_col: str | None,
) -> dict:
    """Return one gene-specific AnnotSV record before compacting the JSON."""
    if not json_col:
        return {}
    raw = row.get(json_col, ".")
    try:
        records = (
            json.loads(raw)
            if str(raw).strip().upper() not in MISSING
            else []
        )
    except Exception:
        return {}

    for record in records:
        if str(record.get("Gene_name", "")).strip().upper() == gene.upper():
            return record
    return {}


def first_record_value(record: dict, names: list[str]) -> str:
    if not record:
        return "."
    lower = {str(k).lower(): v for k, v in record.items()}
    for name in names:
        value = record.get(name)
        if value is None:
            value = lower.get(name.lower())
        if value is not None and str(value).strip().upper() not in MISSING:
            return str(value).strip()
    return "."


def breakpoint_distance(bp, tx):
    chrom, pos = bp
    tx_chrom, start, end = tx

    if chrom != tx_chrom:
        return None

    if start <= pos <= end:
        return 0

    return min(abs(pos - start), abs(pos - end))


def classify_gene_relationship(
    row,
    gene: str,
    json_col: str | None,
    tolerance: int,
):
    svtype = str(row.get("SVTYPE", "")).upper()
    chrom1 = normalize_chrom(row.get("CHROM", "."))
    chrom2 = normalize_chrom(row.get("CHR2", "."))
    start = number(row.get("START"))
    end = number(row.get("END"))
    pos2 = number(row.get("POS2"))

    if pos2 is None:
        pos2 = end

    txs = transcript_intervals(row, gene, json_col)
    if not txs:
        return "GENE_RELATIONSHIP_UNRESOLVED", np.nan

    breakpoints = []
    if chrom1 and start is not None:
        breakpoints.append((chrom1, int(start)))

    if svtype == "INV" and pos2 is not None and (chrom2 or chrom1):
        breakpoints.append((chrom2 or chrom1, int(pos2)))
    elif svtype in {"BND", "TRA"} and pos2 is not None and chrom2:
        # A breakend without a known remote chromosome is not a local breakpoint.
        breakpoints.append((chrom2, int(pos2)))

    distances = [
        distance
        for bp in breakpoints
        for tx in txs
        if (distance := breakpoint_distance(bp, tx)) is not None
    ]
    min_distance = min(distances) if distances else np.nan

    tx_chrom = txs[0][0]
    gene_start = min(x[1] for x in txs)
    gene_end = max(x[2] for x in txs)

    if svtype in {"INV", "BND", "TRA"}:
        if min_distance == 0:
            return "BREAKPOINT_WITHIN_TRANSCRIPT", 0

        # A same-chromosome inversion spanning an intact gene remains span
        # context, even when a breakpoint is close. Preserve the distance.
        if (svtype == "INV" and chrom1 == tx_chrom and (chrom2 or chrom1) == chrom1
                and start is not None and pos2 is not None):
            lo, hi = sorted((start, pos2))
            if lo <= gene_start and hi >= gene_end:
                return "INVERSION_SPANS_INTACT_GENE", min_distance

        if pd.notna(min_distance) and min_distance <= tolerance:
            return "BREAKPOINT_PROXIMAL_TO_GENE", min_distance

        # BND/TRA endpoints do not define a contiguous genomic interval.
        if (svtype == "INV" and chrom1 == tx_chrom and (chrom2 or chrom1) == chrom1
                and start is not None and pos2 is not None):
            lo, hi = sorted((start, pos2))
            if hi >= gene_start and lo <= gene_end:
                return "INTERVAL_CONTEXT_ONLY", min_distance

        return "BREAKPOINT_RELATIONSHIP_UNRESOLVED", min_distance

    if svtype in {"DEL", "DUP", "CNV"}:
        if start is None or end is None:
            return "DOSAGE_RELATIONSHIP_UNRESOLVED", np.nan

        lo, hi = sorted((start, end))

        if lo <= gene_start and hi >= gene_end:
            return (
                "WHOLE_GENE_DOSAGE_CONTEXT",
                min(abs(lo - gene_start), abs(hi - gene_end)),
            )

        if hi >= gene_start and lo <= gene_end:
            return "PARTIAL_GENE_OVERLAP", 0

        return (
            "GENE_PROXIMAL_INTERVAL",
            min(abs(lo - gene_end), abs(hi - gene_start)),
        )

    if svtype == "INS":
        if min_distance == 0:
            return "INSERTION_WITHIN_TRANSCRIPT", 0

        if pd.notna(min_distance) and min_distance <= tolerance:
            return "INSERTION_PROXIMAL_TO_GENE", min_distance

        return "INSERTION_GENE_RELATIONSHIP_UNRESOLVED", min_distance

    return "OTHER_GENE_RELATIONSHIP", min_distance


