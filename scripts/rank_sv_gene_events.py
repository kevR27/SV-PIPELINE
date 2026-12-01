#!/usr/bin/env python3
"""Create mechanism-aware ranking of individual SV-gene events.

This is a research-prioritization layer. Gene relevance, SV mechanism,
population frequency, technical support, event size and focality remain
separate fields. Large and breakpoint-defined events are retained explicitly
instead of being filtered out or treated as equivalent to small intragenic SVs.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from sv_gene_relationship import (
    normalize_chrom, transcript_intervals, annotsv_gene_record,
    first_record_value, breakpoint_distance, classify_gene_relationship,
)

from ranking_common import (
    DIRECT_RELATIONSHIPS,
    MISSING,
    POPULATION_PRIORITY,
    PROXIMAL_RELATIONSHIPS,
    event_sort_tuple,
    first_existing,
    gene_relevance,
    generic_hon_semantic_map,
    known,
    mechanism_inheritance_summary,
    number,
    population_summary,
    summarize_gencc,
    technical_summary,
)


from annotate_sv_genes import (
    numeric, classify_size, technical_review_status, focality_class,
    event_bucket, interpretation_scope, read_events, annotate_events,
)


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
        "--phenotypes",
        default=None,
        help="Existing per-sample human gene-HPO table for generic HON semantic ranking.",
    )
    parser.add_argument(
        "--hpo-seeds",
        default=None,
        help="Core HON HPO seed TSV used for generic semantic ranking.",
    )
    parser.add_argument(
        "--edges",
        default=None,
        help="Monarch edges used for HPO hierarchy/information content.",
    )
    parser.add_argument(
        "--rare-af",
        type=float,
        default=0.001,
        help="Very-rare ranking threshold for explicit needLR/gnomAD-SV AF.",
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

    df = read_events(args)
    hon_semantic_by_gene = {}
    if args.phenotypes and args.hpo_seeds and args.edges:
        hon_semantic_by_gene = generic_hon_semantic_map(
            args.phenotypes,
            args.hpo_seeds,
            args.edges,
        )
        print(
            f"[INFO] generic_HON_semantic_genes={len(hon_semantic_by_gene)}"
        )

    out = annotate_events(df, args)
    gene_col = first_existing(out, ["GENES", "ANNotsv_Gene", "Gene", "GENE"])

    # ------------------------------------------------------------------
    # Shared ranking evidence
    # ------------------------------------------------------------------
    # Recalculate generic HON relevance during postprocess when the existing
    # phenotype/HPO resources are available. This makes the improved ranking
    # usable without rerunning the expensive LRS calling/annotation workflow.
    semantic_values = []
    semantic_core_values = []
    semantic_context_values = []
    disease_rows = []
    relevance_rows = []

    for _, row in out.iterrows():
        gene = str(row.get(gene_col, ".")).strip().upper()

        if gene in hon_semantic_by_gene:
            hon = float(hon_semantic_by_gene[gene])
            phenotype_scope = "GENERIC_HON_CORE_ONLY_RESNIK_POSTPROCESS"
        elif number(row.get("HON_CORE_SEMANTIC_SIMILARITY_NORMALIZED")) is not None:
            hon = number(row.get("HON_CORE_SEMANTIC_SIMILARITY_NORMALIZED"))
            phenotype_scope = "UPSTREAM_HON_CORE_RESNIK"
        elif "HON_SEMANTIC_SIMILARITY_NORMALIZED" in out.columns:
            # Historical combined scores cannot be assumed to be core-only.
            hon = number(row.get("HON_SEMANTIC_SIMILARITY_NORMALIZED")) or 0.0
            phenotype_scope = "LEGACY_HON_COMBINED_SCORE_REBUILD_RECOMMENDED"
        elif "PHENOTYPE_SCORE" in out.columns:
            hon = min(1.0, max(0.0, (number(row.get("PHENOTYPE_SCORE")) or 0.0) / 10.0))
            phenotype_scope = "LEGACY_HON_SCORE_FALLBACK"
        else:
            hon = 0.0
            phenotype_scope = "NO_HON_PHENOTYPE_EVIDENCE"
        hon_core = hon
        hon_context = 0.0

        gencc = summarize_gencc(
            [str(row.get("GENCC", "."))],
            has_omim=known(row.get("OMIM")),
            hon_semantic_normalized=hon,
        )

        # Preserve a previously detected GenCC conflict even when the compact
        # integrated row contains only the best individual classification.
        old_conflict = str(
            row.get("GENE_DISEASE_EVIDENCE_CONFLICT", "NO")
        ).strip().upper()
        if old_conflict in {"YES", "TRUE", "1"} and gencc["conflict"] != "YES":
            gencc = dict(gencc)
            gencc["conflict"] = "YES"
            gencc["conflict_factor"] = 0.5
            gencc["adjusted_score"] = float(gencc["adjusted_score"]) * 0.5

        relevance = gene_relevance(
            hon,
            float(gencc["adjusted_score"]),
        )

        semantic_values.append(hon)
        semantic_core_values.append(hon_core)
        semantic_context_values.append(hon_context)
        disease_rows.append(gencc)
        relevance_rows.append((relevance, phenotype_scope))

    out["HON_CORE_SEMANTIC_SIMILARITY_NORMALIZED"] = [
        round(x, 6) for x in semantic_core_values
    ]
    out["HON_MITO_SYNDROMIC_CONTEXT_SIMILARITY_NORMALIZED"] = [
        round(x, 6) for x in semantic_context_values
    ]
    out["HON_SEMANTIC_SIMILARITY_NORMALIZED"] = [
        round(x, 6) for x in semantic_values
    ]
    out["HON_SEMANTIC_METHOD"] = (
        "ASYMMETRIC_RESNIK_QUERY_COVERAGE_NORMALIZED_TO_QUERY_SELF"
    )
    out["GENE_DISEASE_EVIDENCE_RAW_SCORE"] = [
        round(float(x["raw_score"]), 3) for x in disease_rows
    ]
    out["GENE_DISEASE_EVIDENCE_SCORE"] = [
        round(float(x["adjusted_score"]), 3) for x in disease_rows
    ]
    out["GENE_DISEASE_EVIDENCE_LEVEL"] = [
        x["best"] for x in disease_rows
    ]
    out["GENE_DISEASE_EVIDENCE_CONFLICT"] = [
        x["conflict"] for x in disease_rows
    ]
    out["GENE_DISEASE_HON_CONTEXT_FACTOR"] = [
        x["hon_context_factor"] for x in disease_rows
    ]
    out["GENE_DISEASE_CONTEXT_SCOPE"] = [
        x["scope"] for x in disease_rows
    ]
    out["GENE_RELEVANCE_TIER"] = [
        x[0]["tier"] for x in relevance_rows
    ]
    out["GENE_RELEVANCE_DISPLAY_SCORE"] = [
        x[0]["display_score"] for x in relevance_rows
    ]
    out["GENE_RELEVANCE_PHENOTYPE_SCOPE"] = [
        x[1] for x in relevance_rows
    ]
    out["EVENT_GENE_RELEVANCE_SCORE"] = numeric(
        out["GENE_RELEVANCE_DISPLAY_SCORE"]
    ).fillna(0).round(3)

    # The shared sort key is reused by downstream candidate and mitochondrial
    # rankers. Panel membership is never a score: separate ranks are produced
    # for panel and non-panel candidates instead.
    order = sorted(
        range(len(out)),
        key=lambda i: event_sort_tuple(out.iloc[i]),
    )
    out = out.iloc[order].reset_index(drop=True)
    out["EVENT_RANK_GLOBAL"] = np.arange(1, len(out) + 1)

    panel_group = (
        out["PANEL_STATUS"].fillna("UNSPECIFIED").astype(str)
        if "PANEL_STATUS" in out.columns
        else pd.Series("UNSPECIFIED", index=out.index)
    )
    out["_PANEL_GROUP_FOR_RANK"] = panel_group
    out["EVENT_RANK_WITHIN_PANEL_STATUS"] = (
        out.groupby("_PANEL_GROUP_FOR_RANK").cumcount() + 1
    )

    # Keep bucket-specific ranks because they are useful for diverse Samplot
    # selection, but use the same evidence ordering within every bucket.
    out["EVENT_RANK_WITHIN_BUCKET"] = (
        out.groupby("EVENT_REVIEW_BUCKET").cumcount() + 1
    )
    out["EVENT_RANK_WITHIN_BUCKET_PANEL_STATUS"] = (
        out.groupby(
            ["EVENT_REVIEW_BUCKET", "_PANEL_GROUP_FOR_RANK"]
        ).cumcount()
        + 1
    )
    out = out.drop(columns=["_PANEL_GROUP_FOR_RANK"])

    out["EVENT_RANKING_MODEL"] = (
        "sharedTieredRanking__geneTier_mechanismInheritance_"
        "technical_population_constraint__v6"
    )
    out["EVENT_RANKING_INTERPRETATION"] = (
        "Research prioritization only. Primary order uses broad gene-relevance "
        "tier, inheritance/mechanism compatibility, technical evidence and the "
        "maximum explicit AF across exact gnomAD-SV and provisional needLR. "
        "Panel membership is not a score. A heterozygous/direct SV in an AR "
        "gene remains a second-allele-required candidate unless biallelic or "
        "trans evidence is available. ClinGen HI/TS are mechanism-specific; "
        "dominant inheritance alone does not establish triplosensitivity. "
        "Missing population evidence is neutral, and no-match is not AF zero."
    )

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(
        output,
        sep="\t",
        index=False,
    )

    print(
        f"[OK] ranked_sv_gene_events={len(out)} "
        f"output={output}"
    )
    print(
        out["EVENT_REVIEW_BUCKET"]
        .value_counts()
        .to_string()
    )


if __name__ == "__main__":
    main()
