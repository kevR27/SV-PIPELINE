#!/usr/bin/env python3
"""Prepare readable SV review tables for SRS and LRS.

The order reflects the biological focus of this project:

1. nuclear genes encoding mitochondrial proteins;
2. other established optic-neuropathy genes;
3. remaining genome-wide candidates;
4. mitochondrial-genome findings, kept as a secondary section.

The optional clinical table combines existing CNV classification with HON
relevance and variant evidence. It retains every row and never creates a
diagnostic probability or changes an ACMG class. LRS uses the same function.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

from ranking_common import (
    known, mechanism_inheritance_summary, number, parse_moi,
    population_summary, summarize_gencc, technical_summary,
)


FOCUS_ORDER = {
    "NUCLEAR_MITOCHONDRIAL_PRIMARY": 1,
    "KNOWN_DISEASE_GENE": 2,
    "GENOMEWIDE_OTHER": 3,
    "MTDNA_SECONDARY": 4,
}

TECHNICAL_ORDER = {
    "MULTI_CALLER_PLUS_READ_DEPTH": 1,
    "MULTI_CALLER_PLUS_GRIDSS": 1,
    "MULTI_CALLER": 2,
    "SINGLE_CALLER_PLUS_SUPPORTING_EVIDENCE": 3,
    "SINGLE_CALLER": 4,
    "READ_DEPTH_ONLY_CNV": 5,
    "CNVPYTOR_DEPTH_ONLY": 5,
    "REVIEW_REQUIRED": 6,
}

# These are transparent review groups, not ACMG categories or learned scores.
CLINICAL_GROUP_ORDER = {
    "P_LP_HON_MECHANISM_SUPPORTED": 1,
    "P_LP_HON_INCOMPLETE_EVIDENCE": 2,
    "HON_RELEVANT_VUS_OR_UNCLASSIFIED": 3,
    "P_LP_OTHER_OR_UNRESOLVED_HON": 4,
    "OTHER_REVIEW": 5,
    "CONFLICT_OR_TECHNICAL_REVIEW": 6,
    "BENIGN_OR_LIKELY_BENIGN": 7,
}
from check_sv_evidence import (CNV_CLASSES, value, cnv_class, class_from_points,
                               clinical_population_summary, clinical_depth_status, clinical_row)


def build_clinical_table(evidence: pd.DataFrame, context: pd.DataFrame | None = None) -> pd.DataFrame:
    """Keep every evidence row; add final LRS phase/HPO/depth context if present."""
    # Large transcript/caller audit payloads stay in the original evidence file.
    # They are not used here; drop them before making per-row dictionaries.
    result = evidence.drop(columns=[c for c in evidence if c.endswith("_JSON") or c in {"ALLELE_RESEARCH_SCORE", "ALLELE_RESEARCH_RANK", "ALLELE_SCORE_MAXIMUM"} or (c.startswith("ALLELE_") and c.endswith("_POINTS"))]).copy()
    gene_column = find_column(result, ["GENE", "GENES", "ANNotsv_Gene"])
    if gene_column is None or "SV_ID" not in result:
        raise ValueError("Clinical evidence requires SV_ID and a gene column")
    result["GENE"] = [value(row, gene_column, "GENE", "GENES", "ANNotsv_Gene") for row in result.to_dict("records")]
    if result.duplicated(["SV_ID", "GENE"]).any():
        raise ValueError("Clinical evidence has duplicate SV–gene keys; resolve them before ranking")
    if context is not None and not context.empty:
        columns = [c for c in context if c.startswith(("HPO_", "FINAL_", "DEPTH_", "RECESSIVE_"))
                   or c in {"SV_GENE_RELATIONSHIP", "SV_GENE_EFFECT", "MEDIAN_DEPTH_INSIDE", "MEDIAN_DEPTH_FLANKS"}]
        context_view = context[["SV_ID", "GENE", *columns]]
        result = result.merge(context_view, on=["SV_ID", "GENE"], how="left", validate="one_to_one", suffixes=("", "_context"))
        for column in columns:
            if column + "_context" in result:
                use_context = result[column + "_context"].map(known)
                result[column] = result[column].astype(object)
                result.loc[use_context, column] = result.loc[use_context, column + "_context"]
                result = result.drop(columns=column + "_context")
    assessments = [clinical_row(row) for row in result.to_dict("records")]
    field_names = list(clinical_row({}))
    for column in field_names:
        result[column] = [assessment[column] for assessment in assessments]
    def sort_key(row):
        # The class is used once. Points/criterion count, panel and MitoCarta
        # membership are not extra bonuses. No candidate is filtered out.
        hon_order = {"STRONG_QUERY_MATCH": 3, "SUPPORTING_QUERY_MATCH": 2, "LIMITED_QUERY_MATCH": 1}
        class_order = {"PATHOGENIC": 3, "LIKELY_PATHOGENIC": 2, "VUS": 1}
        disease_order = {"DEFINITIVE": 3, "STRONG": 2, "MODERATE": 1}
        disease_level = row["CLINICAL_DISEASE_MODEL_VALIDITY"] if known(row.get("ALLELE_DISEASE_ID")) else row["CLINICAL_DISEASE_EVIDENCE_LEVEL"]
        return (CLINICAL_GROUP_ORDER[row["CLINICAL_REVIEW_GROUP"]],
                -hon_order.get(row["CLINICAL_HON_RELEVANCE"], 0),
                -class_order.get(row["CLINICAL_CNV_CLASS"], 0),
                -int(row["CLINICAL_MECHANISM_SUPPORTED"] == "YES"),
                -int(row["CLINICAL_INHERITANCE_STATUS"] == "GENOTYPE_COMPATIBLE_SEGREGATION_NOT_ESTABLISHED"),
                -disease_order.get(disease_level, 0),
                value(row, "SV_ID"), value(row, "GENE"))
    order = sorted(range(len(result)), key=lambda i: sort_key(result.iloc[i]))
    result = result.iloc[order].reset_index(drop=True)
    result.insert(0, "CLINICAL_REVIEW_RANK", range(1, len(result) + 1))
    first = ["CLINICAL_REVIEW_RANK", "SV_ID", "GENE", *field_names]
    return result[first + [c for c in result if c not in first]]


def find_column(table: pd.DataFrame, possible_names: list[str]) -> str | None:
    """Return the first matching column, ignoring capitalization."""
    lower_names = {str(column).lower(): column for column in table.columns}

    for name in possible_names:
        if name in table.columns:
            return name
        if name.lower() in lower_names:
            return lower_names[name.lower()]

    return None


def positive_panel_status(values: pd.Series) -> pd.Series:
    """Recognize the panel labels used by the shared LRS/SRS scripts."""
    normalized = values.fillna("").astype(str).str.upper().str.strip()
    return normalized.isin({"PANEL_GENE", "YES", "TRUE", "1"})


def add_biological_focus(table: pd.DataFrame) -> pd.DataFrame:
    """Label each row according to the study's biological priority."""
    result = table.copy()
    result["DIAGNOSTIC_FOCUS"] = "GENOMEWIDE_OTHER"

    encoding = result.get(
        "MITOCARTA_ENCODING",
        pd.Series(".", index=result.index),
    ).fillna(".")

    panel_values = result.get(
        "PANEL_STATUS",
        result.get("panel_gene", pd.Series(".", index=result.index)),
    )

    is_panel_gene = positive_panel_status(panel_values)
    is_nuclear_mito = encoding.eq("NUCLEAR_MITOCHONDRIAL_GENE")
    is_mtdna = encoding.eq("MTDNA_ENCODED_GENE")

    result.loc[is_panel_gene, "DIAGNOSTIC_FOCUS"] = "KNOWN_DISEASE_GENE"
    result.loc[is_nuclear_mito, "DIAGNOSTIC_FOCUS"] = (
        "NUCLEAR_MITOCHONDRIAL_PRIMARY"
    )
    result.loc[is_mtdna, "DIAGNOSTIC_FOCUS"] = "MTDNA_SECONDARY"

    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--top-n", type=int, default=0, help="0 keeps all rows; a positive value creates a limited review view")
    parser.add_argument("--output", required=True)
    parser.add_argument("--clinical-output", help="Additional ACMG/HON joint review table; always retains every row")
    args = parser.parse_args()
    if args.top_n < 0:
        parser.error("top-n must be zero or positive")

    candidates = pd.read_csv(
        args.input,
        sep="\t",
        dtype=str,
        low_memory=False,
    )

    gene_column = find_column(
        candidates,
        ["GENE", "GENES", "Gene", "gene", "ANNotsv_Gene"],
    )
    if gene_column is None:
        raise ValueError("Candidate input has no recognized gene column.")

    candidates = candidates.drop(columns=[c for c in candidates if c in {"ALLELE_RESEARCH_SCORE", "ALLELE_RESEARCH_RANK", "ALLELE_SCORE_MAXIMUM"} or (c.startswith("ALLELE_") and c.endswith("_POINTS"))])
    candidates = add_biological_focus(candidates)
    if args.clinical_output:
        clinical = build_clinical_table(candidates)
        clinical_path = Path(args.clinical_output)
        clinical_path.parent.mkdir(parents=True, exist_ok=True)
        clinical.to_csv(clinical_path, sep="\t", index=False)
    candidates["_FOCUS_ORDER"] = (
        candidates["DIAGNOSTIC_FOCUS"].map(FOCUS_ORDER).fillna(9)
    )

    score_column = find_column(
        candidates,
        [
            "EVENT_GENE_RELEVANCE_SCORE",
            "INTEGRATED_DISCOVERY_SCORE",
            "PHENOTYPE_SCORE",
        ],
    )
    if score_column:
        candidates["_BIOLOGICAL_SCORE"] = pd.to_numeric(
            candidates[score_column],
            errors="coerce",
        ).fillna(0)
    else:
        candidates["_BIOLOGICAL_SCORE"] = 0

    technical_support = candidates.get(
        "TECHNICAL_SUPPORT",
        pd.Series("REVIEW_REQUIRED", index=candidates.index),
    )
    candidates["_TECHNICAL_ORDER"] = (
        technical_support.map(TECHNICAL_ORDER).fillna(9)
    )

    candidates = candidates.sort_values(
        ["_FOCUS_ORDER", "_BIOLOGICAL_SCORE", "_TECHNICAL_ORDER"],
        ascending=[True, False, True],
        kind="stable",
    )
    if args.top_n:
        candidates = candidates.head(args.top_n)

    candidates = candidates.copy()
    candidates.insert(
        0,
        "DIAGNOSTIC_REVIEW_RANK",
        range(1, len(candidates) + 1),
    )
    candidates["DIAGNOSTIC_USE_NOTE"] = (
        "Research/diagnostic-support candidate; orthogonal validation and "
        "clinical interpretation are required."
    )

    candidates = candidates.drop(
        columns=["_FOCUS_ORDER", "_BIOLOGICAL_SCORE", "_TECHNICAL_ORDER"]
    )

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    candidates.to_csv(output, sep="\t", index=False)

    print(f"[OK] diagnostic_candidates={len(candidates)} output={output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
