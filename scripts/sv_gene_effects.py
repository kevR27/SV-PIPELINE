#!/usr/bin/env python3
"""Human-readable interpretation of how an SV relates to one gene.

The labels describe genomic geometry. They are not pathogenicity classes.
For inversions and breakends, breakpoint effects are kept separate from genes
that are only located inside a rearranged interval.
"""

from __future__ import annotations

import json
from typing import Any

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}


def number(value: Any) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def chromosome(value: Any) -> str | None:
    text = str(value or "").strip()
    if text.upper() in MISSING:
        return None
    return text if text.startswith("chr") else f"chr{text}"


def annotation_rows(row: dict[str, Any], gene: str) -> list[dict[str, Any]]:
    raw = row.get("ANNOTSV_GENE_ROWS_JSON", "[]")
    try:
        records = json.loads(raw) if str(raw).strip().upper() not in MISSING else []
    except (TypeError, json.JSONDecodeError):
        records = []

    gene_upper = gene.upper()
    return [
        record
        for record in records
        if str(record.get("Gene_name", "")).strip().upper() == gene_upper
    ]


def transcript_bounds(record: dict[str, Any], fallback_chrom: Any):
    start = number(record.get("Tx_start"))
    end = number(record.get("Tx_end"))
    chrom = chromosome(record.get("SV_chrom", fallback_chrom))
    if start is None or end is None or chrom is None:
        return None
    if end < start:
        start, end = end, start
    return chrom, int(start), int(end)


def sv_breakpoints(row: dict[str, Any]) -> list[tuple[str, int]]:
    svtype = str(row.get("SVTYPE", "")).upper()
    chrom1 = chromosome(row.get("CHROM"))
    chrom2 = chromosome(row.get("CHR2"))
    start = number(row.get("START"))
    end = number(row.get("END"))
    pos2 = number(row.get("POS2"))

    points: list[tuple[str, int]] = []
    if chrom1 and start is not None:
        points.append((chrom1, int(start)))

    if svtype in {"INV", "BND", "TRA"}:
        second = pos2 if pos2 is not None else end
        if second is not None:
            points.append((chrom2 or chrom1, int(second)))
    elif svtype == "INS":
        pass
    elif chrom1 and end is not None:
        points.append((chrom1, int(end)))

    return [point for point in points if point[0] is not None]


def distance_to_transcript(
    breakpoint: tuple[str, int],
    bounds: tuple[str, int, int],
) -> int | None:
    bp_chrom, bp = breakpoint
    tx_chrom, tx_start, tx_end = bounds
    if bp_chrom != tx_chrom:
        return None
    if tx_start <= bp <= tx_end:
        return 0
    return min(abs(bp - tx_start), abs(bp - tx_end))


def breakpoint_location(records: list[dict[str, Any]]) -> str:
    """Return only the resolution supported by the current annotation.

    AnnotSV's gene-row Location field describes the SV/gene annotation context;
    it is not a breakpoint-specific exon interval. Once a breakpoint has been
    shown geometrically to fall inside a transcript, exon-versus-intron status
    must remain unresolved unless an exon-coordinate resource is intersected
    explicitly.
    """
    return "TRANSCRIPT"


def get_sv_gene_effect(
    row: dict[str, Any],
    gene: str,
    near_breakpoint_bp: int = 10_000,
) -> tuple[str, int | None]:
    """Return a readable SV-gene relationship and nearest breakpoint distance."""
    svtype = str(row.get("SVTYPE", "")).upper()
    records = annotation_rows(row, gene)
    bounds = [
        item
        for record in records
        if (item := transcript_bounds(record, row.get("CHROM"))) is not None
    ]

    if not bounds:
        return "GENE_EFFECT_UNRESOLVED", None

    breakpoints = sv_breakpoints(row)
    distances = [
        distance
        for bp in breakpoints
        for tx in bounds
        if (distance := distance_to_transcript(bp, tx)) is not None
    ]
    nearest = min(distances) if distances else None

    gene_chrom = bounds[0][0]
    gene_start = min(item[1] for item in bounds)
    gene_end = max(item[2] for item in bounds)
    start = number(row.get("START"))
    end = number(row.get("END"))
    pos2 = number(row.get("POS2"))

    if svtype in {"DEL", "DUP"} and start is not None and end is not None:
        left, right = sorted((start, end))
        whole_gene = left <= gene_start and right >= gene_end
        overlaps_gene = right >= gene_start and left <= gene_end
        word = "DELETION" if svtype == "DEL" else "DUPLICATION"
        if whole_gene:
            return f"WHOLE_GENE_{word}", nearest
        if overlaps_gene:
            return f"PARTIAL_GENE_{word}", nearest
        return f"{word}_NEAR_GENE", nearest

    if svtype == "INS":
        if nearest == 0:
            location = breakpoint_location(records)
            return f"INSERTION_IN_{location}", 0
        if nearest is not None and nearest <= near_breakpoint_bp:
            return "INSERTION_NEAR_GENE", nearest
        return "INSERTION_GENE_EFFECT_UNRESOLVED", nearest

    if svtype in {"INV", "BND", "TRA"}:
        inside_count = sum(
            any(distance_to_transcript(bp, tx) == 0 for tx in bounds)
            for bp in breakpoints
        )
        prefix = "INVERSION" if svtype == "INV" else "BREAKEND"

        if inside_count >= 2:
            return f"{prefix}_TWO_BREAKPOINTS_IN_GENE", 0
        if inside_count == 1:
            location = breakpoint_location(records)
            return f"{prefix}_BREAKPOINT_IN_{location}", 0
        if nearest is not None and nearest <= near_breakpoint_bp:
            return f"{prefix}_BREAKPOINT_NEAR_GENE", nearest

        if svtype == "INV" and start is not None:
            second = pos2 if pos2 is not None else end
            if second is not None:
                left, right = sorted((start, second))
                if left <= gene_start and right >= gene_end:
                    return "GENE_FULLY_SPANNED_BY_INVERSION", nearest

        return f"{prefix}_GENE_EFFECT_UNRESOLVED", nearest

    return "OTHER_SV_GENE_OVERLAP", nearest


def get_functional_context(svtype: str, gene_effect: str) -> str:
    """Translate genomic geometry into a cautious functional hypothesis."""
    svtype = str(svtype or "").upper()
    effect = str(gene_effect or "")

    if svtype == "INV":
        if "BREAKPOINT_IN_" in effect or "TWO_BREAKPOINTS_IN_GENE" in effect:
            return "DIRECT_TRANSCRIPT_DISRUPTION_POSSIBLE"
        if "BREAKPOINT_NEAR_GENE" in effect:
            return "REGULATORY_OR_POSITION_EFFECT_POSSIBLE_NEAR_BREAKPOINT"
        if effect in {"GENE_FULLY_SPANNED_BY_INVERSION", "GENE_INSIDE_INVERSION"}:
            return "GENE_FULLY_SPANNED_COPY_NEUTRAL_REGULATORY_3D_CONTEXT_POSSIBLE"
        return "INVERSION_FUNCTIONAL_EFFECT_UNRESOLVED"

    if svtype in {"BND", "TRA"}:
        if "BREAKPOINT_IN_" in effect or "TWO_BREAKPOINTS_IN_GENE" in effect:
            return "DIRECT_TRANSCRIPT_DISRUPTION_POSSIBLE"
        if "BREAKPOINT_NEAR_GENE" in effect:
            return "REGULATORY_OR_POSITION_EFFECT_POSSIBLE_NEAR_BREAKPOINT"
        return "BREAKEND_FUNCTIONAL_EFFECT_UNRESOLVED"

    if svtype == "DEL":
        return "COPY_LOSS_GEOMETRIC_CONTEXT"
    if svtype == "DUP":
        return "COPY_GAIN_GEOMETRIC_CONTEXT"
    if svtype == "INS":
        return "INSERTION_SITE_CONTEXT"
    return "FUNCTIONAL_EFFECT_UNRESOLVED"


def get_analysis_group(svtype: str, sv_size: float | None, gene_effect: str) -> str:
    svtype = str(svtype or "").upper()
    size = abs(sv_size) if sv_size is not None else None

    if svtype in {"DEL", "DUP"}:
        if size is not None and size >= 10_000_000:
            return "COPY_NUMBER_SV_GE_10MB"
        if size is not None and size >= 1_000_000:
            return "LARGE_COPY_NUMBER_SV"
        return "COPY_NUMBER_SV"

    if svtype == "INS":
        return "INSERTION"

    if svtype in {"INV", "BND", "TRA"}:
        if "BREAKPOINT_IN_" in gene_effect or "TWO_BREAKPOINTS_IN_GENE" in gene_effect:
            return "BREAKPOINT_IN_GENE"
        if "BREAKPOINT_NEAR_GENE" in gene_effect:
            return "BREAKPOINT_NEAR_GENE"
        if gene_effect in {"GENE_FULLY_SPANNED_BY_INVERSION", "GENE_INSIDE_INVERSION"}:
            return "INVERSION_SPANNED_GENE"
        return "BREAKPOINT_SV"

    return "OTHER_SV"

def relationship_to_effect(relationship: str, svtype: str) -> str:
    """Translate a measured SV–gene relationship into a readable effect."""
    relationship = str(relationship or "").upper()
    svtype = str(svtype or "").upper()

    if relationship == "WHOLE_GENE_DOSAGE_CONTEXT":
        if svtype == "DEL":
            return "WHOLE_GENE_DELETION"
        if svtype == "DUP":
            return "WHOLE_GENE_DUPLICATION"
        return "WHOLE_GENE_DOSAGE_CONTEXT"

    if relationship == "PARTIAL_GENE_OVERLAP":
        if svtype == "DEL":
            return "PARTIAL_GENE_DELETION"
        if svtype == "DUP":
            return "PARTIAL_GENE_DUPLICATION"
        return "PARTIAL_GENE_OVERLAP"

    if relationship == "INSERTION_WITHIN_TRANSCRIPT":
        return "INSERTION_IN_TRANSCRIPT"
    if relationship == "INSERTION_PROXIMAL_TO_GENE":
        return "INSERTION_NEAR_GENE"

    if relationship == "BREAKPOINT_WITHIN_TRANSCRIPT":
        prefix = "INVERSION" if svtype == "INV" else "BREAKEND"
        return f"{prefix}_BREAKPOINT_IN_TRANSCRIPT"

    if relationship == "BREAKPOINT_PROXIMAL_TO_GENE":
        prefix = "INVERSION" if svtype == "INV" else "BREAKEND"
        return f"{prefix}_BREAKPOINT_NEAR_GENE"

    if relationship == "INVERSION_SPANS_INTACT_GENE":
        return "GENE_FULLY_SPANNED_BY_INVERSION"

    if relationship == "INTERVAL_CONTEXT_ONLY":
        return (
            "INVERSION_INTERVAL_CONTEXT_ONLY"
            if svtype == "INV"
            else "BREAKEND_INTERVAL_CONTEXT_ONLY"
        )

    if relationship == "GENE_PROXIMAL_INTERVAL":
        if svtype == "DEL":
            return "DELETION_NEAR_GENE"
        if svtype == "DUP":
            return "DUPLICATION_NEAR_GENE"
        return f"{svtype or 'SV'}_NEAR_GENE"

    return relationship if relationship not in MISSING else "GENE_EFFECT_UNRESOLVED"


def evidence_rows(rows, tolerance=10000):
    """Prepare gene effects for depth and second-hit checks, without ranking."""
    from sv_gene_relationship import classify_gene_relationship
    from ranking_common import mechanism_inheritance_summary
    from sv_review import event_size, caller_count, population_af

    result = []
    for row in rows:
        row = dict(row)
        gene = str(row.get("GENE") or row.get("GENES") or ".").strip()
        if gene.upper() in MISSING:
            gene = "."
        row["GENE"] = gene
        kind = str(row.get("SVTYPE", ".")).upper()
        relationship = str(row.get("SV_GENE_RELATIONSHIP", "."))
        if relationship.upper() in MISSING:
            if gene == ".":
                relationship, distance = "NO_RESOLVED_GENE", None
            else:
                relationship, distance = classify_gene_relationship(
                    row, gene, "ANNOTSV_GENE_ROWS_JSON", tolerance)
            row["BREAKPOINT_DISTANCE_TO_GENE_BP"] = distance if distance is not None else "."
        row["SV_GENE_RELATIONSHIP"] = relationship
        row["SV_GENE_EFFECT"] = relationship_to_effect(relationship, kind)
        row["SV_FUNCTIONAL_CONTEXT"] = get_functional_context(kind, row["SV_GENE_EFFECT"])
        size, _ = event_size(row)
        row["SV_SPAN_BP"] = size if size is not None else "."
        row["MITOCARTA"] = row.get("MITOCARTA_ENCODING", row.get("MITOCARTA_STATUS", "."))
        mechanism = mechanism_inheritance_summary(row)
        row.update(GENE_MOI_SET=mechanism["moi_set"],
                   GENE_INHERITANCE_CLASS=mechanism["inheritance_class"],
                   INHERITANCE_MECHANISM_CLASS=mechanism["category"],
                   INHERITANCE_MECHANISM_DETAIL=mechanism["detail"])
        count, _ = caller_count(row)
        row["CALL_SUPPORT"] = ("UNKNOWN" if count is None or count == 0 else
                               "MULTI_CALLER" if count >= 2 else "SINGLE_CALLER")
        _, status, _, _ = population_af(row, 0.01)
        row["POPULATION_STATUS"] = status
        # These are evidence fields only; remove any upstream custom rank.
        keep = ("SV_ID", "GENE", "CHROM", "START", "END", "CHR2", "POS2", "SVTYPE",
                "SVLEN", "SV_SPAN_BP", "SV_GENE_RELATIONSHIP", "SV_GENE_EFFECT",
                "SV_FUNCTIONAL_CONTEXT", "BREAKPOINT_DISTANCE_TO_GENE_BP",
                "PANEL_STATUS", "MITOCARTA", "CALL_SUPPORT", "POPULATION_STATUS",
                "GENE_MOI_SET", "GENE_INHERITANCE_CLASS",
                "INHERITANCE_MECHANISM_CLASS", "INHERITANCE_MECHANISM_DETAIL",
                "LONGPHASE_GT", "LONGPHASE_PS", "LONGPHASE_PHASED")
        result.append({name: row.get(name, ".") for name in keep})
    return result


def main():
    import argparse
    import csv
    import gzip
    from pathlib import Path
    from build_integrated_sv_gene_tsv import read_tsv

    parser = argparse.ArgumentParser(description="Describe SV gene effects without ranking.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--tolerance", type=int, default=10000)
    args = parser.parse_args()
    rows = evidence_rows(read_tsv(args.input), args.tolerance)
    fields = list(rows[0]) if rows else list(evidence_rows([{}], args.tolerance)[0])
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
