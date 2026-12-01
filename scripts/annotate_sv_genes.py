#!/usr/bin/env python3
"""Annotate SV–gene relationships, inheritance, quality and frequency without ranking."""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from sv_gene_relationship import (
    normalize_chrom, annotsv_gene_record, first_record_value,
    classify_gene_relationship,
)
from ranking_common import (
    DIRECT_RELATIONSHIPS, MISSING, PROXIMAL_RELATIONSHIPS,
    first_existing, known, mechanism_inheritance_summary, number,
    population_summary, summarize_gencc, technical_summary,
)
from merge_integrated_annotation_deltas import validate_delta
from sv_evidence_common import clean_evidence


def numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def classify_size(
    svtype: str,
    svlen,
    chrom1,
    chrom2,
    start,
    pos2,
):
    if svtype in {"BND", "TRA"}:
        if (
            chrom1
            and chrom2
            and chrom1 == chrom2
            and start is not None
            and pos2 is not None
        ):
            return "BREAKEND_SAME_CHROM", abs(pos2 - start)

        return "BREAKEND_INTERCHROM_OR_UNRESOLVED", np.nan

    if svtype == "INS" and svlen is None:
        return "SIZE_UNKNOWN", np.nan

    size = (
        abs(svlen)
        if svlen is not None
        else (
            abs(pos2 - start)
            if start is not None and pos2 is not None
            else np.nan
        )
    )

    if pd.isna(size):
        return "SIZE_UNKNOWN", size
    if size < 50:
        return "LT50_BP", size
    if size < 1_000:
        return "50BP_1KB", size
    if size < 10_000:
        return "1KB_10KB", size
    if size < 100_000:
        return "10KB_100KB", size
    if size < 1_000_000:
        return "100KB_1MB", size
    if size < 10_000_000:
        return "1MB_10MB", size
    return "GE_10MB", size


def technical_review_status(row) -> str:
    """Flag caller-evidence concerns without excluding the discovery event."""
    flags = str(row.get("CALLER_EVIDENCE_FLAGS", "") or "").upper()
    match = str(row.get("CALLER_EVIDENCE_MATCH", "") or "").upper()

    review_tokens = (
        "RESCUED_COV_VAR",
        "LOW_GQ",
        "IMPRECISE",
        "BLACKLIST_REGION",
        "CALLER_RECORD_FAILS_CURRENT_FILTER",
    )
    if "AMBIGUOUS" in match:
        return "REVIEW_REQUIRED_AMBIGUOUS_CALLER_LINK"
    if any(token in flags for token in review_tokens):
        return "REVIEW_REQUIRED_CALLER_QC_FLAG"
    return "NO_REVIEW_FLAG_FROM_CALLER_EVIDENCE"


def focality_class(gene_count: int) -> str:
    if gene_count <= 0:
        return "NO_RESOLVED_GENE"
    if gene_count == 1:
        return "SINGLE_GENE"
    if gene_count <= 10:
        return "FEW_GENES_2_10"
    if gene_count <= 100:
        return "MULTIGENE_11_100"
    return "VERY_MULTIGENE_GT100"


def event_bucket(svtype: str, size, relationship: str) -> str:
    large = pd.notna(size) and size >= 1_000_000
    very_large = pd.notna(size) and size >= 10_000_000

    if svtype in {"INV", "BND", "TRA"}:
        if relationship in DIRECT_RELATIONSHIPS | PROXIMAL_RELATIONSHIPS:
            return "BREAKPOINT_GENE_CANDIDATE"

        if relationship == "INVERSION_SPANS_INTACT_GENE":
            return "INVERSION_SPANNED_GENE_CONTEXT"

        if relationship == "INTERVAL_CONTEXT_ONLY":
            return (
                "LARGE_COMPLEX_INTERVAL_CONTEXT"
                if large
                else "COMPLEX_INTERVAL_CONTEXT"
            )

        return "BREAKPOINT_EVENT_UNRESOLVED"

    if svtype in {"DEL", "DUP", "CNV"}:
        if very_large:
            return "VERY_LARGE_CNV_GENE_CONTEXT"
        if large:
            return "LARGE_CNV_GENE_CANDIDATE"
        return "SMALL_MEDIUM_CNV_GENE_CANDIDATE"

    if svtype == "INS":
        return "INSERTION_GENE_CANDIDATE"

    return "OTHER_EVENT"


def interpretation_scope(relationship: str) -> str:
    mapping = {
        "WHOLE_GENE_DOSAGE_CONTEXT": "DOSAGE_CONTEXT_REVIEW",
        "PARTIAL_GENE_OVERLAP": "PARTIAL_GENE_DISRUPTION_OR_DOSAGE_REVIEW",
        "INSERTION_WITHIN_TRANSCRIPT": "INSERTION_SITE_GENE_REVIEW",
        "INSERTION_PROXIMAL_TO_GENE": "INSERTION_PROXIMAL_CONTEXT",
        "BREAKPOINT_WITHIN_TRANSCRIPT": "DIRECT_BREAKPOINT_GENE_REVIEW",
        "BREAKPOINT_PROXIMAL_TO_GENE": "BREAKPOINT_PROXIMAL_GENE_REVIEW",
        "INVERSION_SPANS_INTACT_GENE": (
            "COPY_NEUTRAL_INVERSION_SPANNED_GENE_REGULATORY_3D_CONTEXT_REVIEW"
        ),
        "INTERVAL_CONTEXT_ONLY": "INTERVAL_CONTEXT_ONLY_NOT_DIRECT_DISRUPTION",
    }
    return mapping.get(
        relationship,
        "RELATIONSHIP_UNRESOLVED_REVIEW",
    )


def read_events(args):
    if args.compact_output:
        # Inspect only the header first so very large raw evidence columns are
        # never loaded into memory. Keep AnnotSV transcript JSON temporarily
        # because it is required to classify INV/BND/gene relationships.
        header = pd.read_csv(args.input, sep="\t", nrows=0).columns.tolist()
        keep_info_columns = {
            "INFO_IDLIST",
            "INFO_IDLIST_EXT",
            "INFO_INTRASAMPLE_IDLIST",
        }
        skip_on_read = {
            "ANNOTSV_UNRESOLVED_GENE_ROWS_JSON",
            "VEP_ROWS_JSON",
            "CALLER_EVIDENCE_JSON",
        }
        usecols = [
            column
            for column in header
            if column not in skip_on_read
            and (
                not column.startswith("INFO_")
                or column in keep_info_columns
            )
        ]
        df = pd.read_csv(
            args.input,
            sep="\t",
            dtype=str,
            low_memory=False,
            usecols=usecols,
        )
        print(
            f"[INFO] compact_input loaded_columns={len(usecols)} "
            f"skipped_columns={len(header) - len(usecols)}"
        )
    else:
        df = pd.read_csv(
            args.input,
            sep="\t",
            dtype=str,
            low_memory=False,
        )

    if args.gnomad_delta:
        delta = pd.read_csv(
            args.gnomad_delta,
            sep="\t",
            dtype=str,
            low_memory=False,
        )
        validate_delta(delta, len(df), "gnomAD-SV")
        delta = delta.sort_values(
            "_INTEGRATED_ROW_INDEX", key=lambda s: pd.to_numeric(s)
        ).reset_index(drop=True)
        for column in delta.columns:
            if column == "_INTEGRATED_ROW_INDEX":
                continue
            df[column] = delta[column].values

    df = df.drop(columns=[c for c in df if c in {"ALLELE_RESEARCH_SCORE", "ALLELE_RESEARCH_RANK", "ALLELE_SCORE_MAXIMUM"} or (c.startswith("ALLELE_") and c.endswith("_POINTS"))])
    return df


def annotate_events(df, args):
    id_col = first_existing(df, ["SV_ID", "ID"])
    gene_col = first_existing(
        df,
        ["GENES", "ANNotsv_Gene", "Gene", "GENE"],
    )
    json_col = first_existing(
        df,
        ["ANNOTSV_GENE_ROWS_JSON"],
    )

    if id_col is None or gene_col is None:
        raise ValueError(
            "Input requires SV_ID and overlapping-gene columns."
        )

    resolved_gene = ~(
        df[gene_col]
        .fillna(".")
        .astype(str)
        .str.upper()
        .isin(MISSING)
    )

    gene_count = (
        df.loc[resolved_gene]
        .groupby(id_col)[gene_col]
        .nunique()
        .to_dict()
    )

    out = df.copy()

    relationships = []
    distances = []
    size_classes = []
    spans = []
    buckets = []
    scopes = []

    recover_fields = {
        "CLINGEN_HI": ["HI"],
        "CLINGEN_TS": ["TS"],
        "GNOMAD_PLI": ["pLI", "GnomAD_pLI", "gnomAD_pLI"],
        "GNOMAD_LOEUF": ["LOEUF", "LOEUF_score", "gnomAD_LOEUF"],
        "GNOMAD_LOEUF_BIN": ["LOEUF_bin", "gnomAD_LOEUF_bin"],
        "GENCC_MOI": ["GenCC_moi", "GENCC_moi"],
        "OMIM_INHERITANCE": ["OMIM_inheritance", "OMIM inheritance"],
        "GENCC": [
            "GenCC_classification",
            "GENCC_classification",
            "GenCC",
            "GENCC",
        ],
        "OMIM": ["OMIM_phenotype", "OMIM"],
    }
    recovered_evidence = {
        column: [] for column in recover_fields
    }

    for _, row in out.iterrows():
        gene = str(row.get(gene_col, ".")).strip()

        if gene.upper() in MISSING:
            relationship = "NO_RESOLVED_GENE"
            distance = np.nan
        elif json_col is None and known(row.get("SV_GENE_RELATIONSHIP")):
            relationship = str(row["SV_GENE_RELATIONSHIP"])
            distance = number(row.get("BREAKPOINT_DISTANCE_TO_GENE_BP"))
            if distance is None:
                distance = np.nan
        else:
            relationship, distance = classify_gene_relationship(
                row,
                gene,
                json_col,
                args.breakpoint_gene_tolerance,
            )

        svtype = str(row.get("SVTYPE", ".")).upper()
        svlen = number(row.get("SVLEN"))
        chrom1 = normalize_chrom(row.get("CHROM"))
        chrom2 = normalize_chrom(row.get("CHR2"))
        start = number(row.get("START"))
        pos2 = number(row.get("POS2"))

        if pos2 is None:
            pos2 = number(row.get("END"))

        size_class, span = classify_size(
            svtype,
            svlen,
            chrom1,
            chrom2,
            start,
            pos2,
        )

        relationships.append(relationship)
        distances.append(distance)
        size_classes.append(size_class)
        spans.append(span)
        buckets.append(
            event_bucket(
                svtype,
                span,
                relationship,
            )
        )
        scopes.append(
            interpretation_scope(relationship)
        )

        # Parse AnnotSV gene JSON once for all recoverable gene-specific fields.
        record = annotsv_gene_record(row, gene, json_col)
        for column, aliases in recover_fields.items():
            current = row.get(column, ".")
            if str(current).strip().upper() not in MISSING:
                recovered_evidence[column].append(current)
            else:
                recovered_evidence[column].append(
                    first_record_value(record, aliases)
                )

    out["SV_GENE_RELATIONSHIP"] = relationships
    out["BREAKPOINT_DISTANCE_TO_GENE_BP"] = distances
    out["SV_EVENT_SIZE_CLASS"] = size_classes
    out["SV_EVENT_SPAN_BP"] = spans

    out["SV_GENE_COUNT"] = (
        out[id_col]
        .map(gene_count)
        .fillna(0)
        .astype(int)
    )
    out["SV_FOCALITY_CLASS"] = (
        out["SV_GENE_COUNT"]
        .map(focality_class)
    )

    out["EVENT_REVIEW_BUCKET"] = buckets
    out["EVENT_INTERPRETATION_SCOPE"] = scopes

    for column, values in recovered_evidence.items():
        out[column] = values

    out["BREAKPOINT_DEFINED_EVENT"] = (
        out["SVTYPE"]
        .astype(str)
        .str.upper()
        .isin(["INV", "BND", "TRA"])
        .map({True: "YES", False: "NO"})
    )

    out["VERY_LARGE_GE10MB"] = (
        pd.to_numeric(
            out["SV_EVENT_SPAN_BP"],
            errors="coerce",
        )
        .ge(10_000_000)
        .map({True: "YES", False: "NO"})
    )

    if args.compact_output:
        # The gene-relationship calculation above is the last downstream step
        # that needs the verbose AnnotSV transcript JSON. Allele assessment has
        # already consumed caller/VEP audit JSON upstream, so remove these large
        # payloads before further annotation to reduce both RAM and disk I/O.
        heavy_audit_columns = {
            "ANNOTSV_GENE_ROWS_JSON",
            "ANNOTSV_UNRESOLVED_GENE_ROWS_JSON",
            "VEP_ROWS_JSON",
            "CALLER_EVIDENCE_JSON",
        }
        # Retain only Jasmine provenance IDs used by LongPhase matching.
        keep_info_columns = {
            "INFO_IDLIST",
            "INFO_IDLIST_EXT",
            "INFO_INTRASAMPLE_IDLIST",
        }
        drop_columns = [
            column
            for column in out.columns
            if column in heavy_audit_columns
            or (
                column.startswith("INFO_")
                and column not in keep_info_columns
            )
        ]
        out = out.drop(columns=drop_columns, errors="ignore")
        print(
            f"[INFO] compact_output dropped_columns={len(drop_columns)} "
            f"retained_columns={len(out.columns)}"
        )

    disease_rows = [
        summarize_gencc([str(row.get("GENCC", "."))],
                        has_omim=known(row.get("OMIM")))
        for _, row in out.iterrows()
    ]
    out["GENE_DISEASE_EVIDENCE_LEVEL"] = [x["best"] for x in disease_rows]
    out["GENE_DISEASE_EVIDENCE_CONFLICT"] = [
        "YES" if x["conflict"] == "YES" or str(
            row.get("GENE_DISEASE_EVIDENCE_CONFLICT", "NO")
        ).strip().upper() in {"YES", "TRUE", "1"} else "NO"
        for x, (_, row) in zip(disease_rows, out.iterrows())
    ]

    mechanism_rows = [
        mechanism_inheritance_summary(row)
        for _, row in out.iterrows()
    ]
    out["SV_EFFECT_CLASS"] = [x["effect_class"] for x in mechanism_rows]
    out["GENE_MOI_SET"] = [
        x["moi_set"] if x["moi_set"] != "." else row.get("GENE_MOI_SET", ".")
        for x, (_, row) in zip(mechanism_rows, out.iterrows())
    ]
    out["GENE_INHERITANCE_CLASS"] = [
        x["inheritance_class"]
        if x["inheritance_class"] != "UNKNOWN"
        else row.get("GENE_INHERITANCE_CLASS", "UNKNOWN")
        for x, (_, row) in zip(mechanism_rows, out.iterrows())
    ]
    out["INHERITANCE_MECHANISM_CLASS"] = [
        x["category"] for x in mechanism_rows
    ]
    out["INHERITANCE_MECHANISM_DETAIL"] = [
        x["detail"] for x in mechanism_rows
    ]
    out["INHERITANCE_MECHANISM_PRIORITY"] = [
        x["priority"] for x in mechanism_rows
    ]
    out["CLINGEN_HI_SCORE_PARSED"] = [
        x["clingen_hi_score"] for x in mechanism_rows
    ]
    out["CLINGEN_TS_SCORE_PARSED"] = [
        x["clingen_ts_score"] for x in mechanism_rows
    ]

    technical_rows = [
        technical_summary(row)
        for _, row in out.iterrows()
    ]
    out["EVENT_TECHNICAL_TIER_V2"] = [x["tier"] for x in technical_rows]
    out["EVENT_TECHNICAL_TIER"] = out["EVENT_TECHNICAL_TIER_V2"]
    out["EVENT_MAX_CALLER_READ_SUPPORT"] = [
        x["max_read_support"] for x in technical_rows
    ]
    out["EVENT_TECHNICAL_REVIEW"] = [
        "REVIEW_REQUIRED_CALLER_EVIDENCE"
        if x["review"] == "YES"
        else "NO_REVIEW_FLAG_FROM_CALLER_EVIDENCE"
        for x in technical_rows
    ]

    population_rows = [
        population_summary(
            row,
            rare_af=args.rare_af,
            max_af=args.max_af,
        )
        for _, row in out.iterrows()
    ]
    out["EVENT_POPULATION_TIER_V2"] = [x["tier"] for x in population_rows]
    out["EVENT_POPULATION_TIER"] = out["EVENT_POPULATION_TIER_V2"]
    out["EVENT_MAX_EXPLICIT_AF"] = [x["max_af"] for x in population_rows]
    out["EVENT_MIN_EXPLICIT_AF"] = [x["min_af"] for x in population_rows]
    out["EVENT_POPULATION_AF_SOURCES"] = [
        x["sources"] for x in population_rows
    ]
    out["EVENT_POPULATION_AF_CONFLICT"] = [
        x["conflict"] for x in population_rows
    ]

    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--breakpoint-gene-tolerance",
        type=int,
        default=10_000,
    )
    parser.add_argument(
        "--gnomad-delta",
        default=None,
        help="Optional compact gnomAD-SV annotation delta produced from the same input row order.",
    )
    parser.add_argument(
        "--rare-af",
        type=float,
        default=0.001,
        help="Very-rare frequency threshold for explicit needLR/gnomAD-SV AF.",
    )
    parser.add_argument(
        "--max-af",
        type=float,
        default=0.01,
        help="Maximum AF above which a rare-disease SV receives population review.",
    )
    parser.add_argument(
        "--compact-output",
        action="store_true",
        help=(
            "After using detailed AnnotSV/caller audit fields for event interpretation, "
            "drop bulky JSON and raw INFO columns that are not needed downstream. "
            "Jasmine ID-list INFO fields are retained for LongPhase matching."
        ),
    )
    args = parser.parse_args()

    out = annotate_events(read_events(args), args)
    out = out[list(clean_evidence(dict.fromkeys(out.columns)))]
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output, sep="\t", index=False)
    print(f"[OK] annotated_sv_gene_rows={len(out)} output={output}")


if __name__ == "__main__":
    main()
