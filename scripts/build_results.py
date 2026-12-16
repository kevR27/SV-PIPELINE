#!/usr/bin/env python3
"""Combine SV ranks, existing evidence and reported Genomiser variants.

Exactly one primary row per SV–gene pair. Native Genomiser model summaries
are consolidated on that row; full model details remain in the native reports.
Alternative disease hypotheses retain their own linked rows.
The original annotation order is refined only within equal-rank events using
technical evidence. Native Genomiser ranks remain unchanged.
This table is for review, not a new pathogenicity score.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import math
import os
from pathlib import Path
import tempfile

from build_integrated_sv_gene_tsv import read_panel, read_tsv
from filter_sv_evidence import blacklist_status, load_blacklist
from benchmark_genomiser import chromosome, variant_type
from prepare_genomiser_sv_vcf import simple_deletion_representation
from sv_review import add_review_flags, event_size, support_class
from mt_genes import add_mt_genes
from check_sv_evidence import clinical_row
from sv_evidence_common import clean_evidence, number, gene_symbols
from sv_gene_relationship import DIRECT_RELATIONSHIPS
from panel_regions import add_panel_regions
from actionable_genes import add_action_genes, DEFAULT_RESOURCE, COLUMNS as ACTION_COLUMNS

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}

# Primary interpretation first; raw annotation and potentially huge alleles last.
FIRST = [
    # Primary SV event rank (only meaningful within its category).
    "SV_RANK", "SV_RANK_CATEGORY", "SV_RANK_TIE_COUNT",
    "SOURCE", "SV_ID", "GENE", "PANEL_STATUS", "ACTION_GROUP", "ACTION_GENES",
    "CANDIDATE_STATUS", "RESULT_ROW", "SVTYPE", "CHROM", "START", "END", "CHR2", "POS2", "SV_SIZE_BP",
    "PANEL_REGION", "REGION_NOTE", "PANEL_TRANSCRIPTS",
    "READ_DEPTH", "GENOTYPE_QUALITY", "REGION_QUALITY",
    # Technical validity: original caller, genotype, depth and AF evidence.
    "CALLERS", "CALLER_COUNT", "MAX_CALLER_READS", "FILTER", "CALLER_QUALITY_DEPTH",
    "SAMPLE_AUTOSOMAL_MEAN_DEPTH", "BLACKLIST_STATUS",
    "ALLELE_TECHNICAL_STATUS", "ALLELE_GENOTYPE", "DEPTH_EVALUATION", "DEPTH_SUPPORT_CLASS",
    "MEDIAN_DEPTH_INSIDE", "MEDIAN_DEPTH_FLANKS", "DEPTH_RATIO",
    "DEPTH_QUALITY", "DEPTH_INTERIOR_BINS", "DEPTH_LEFT_FLANK_BINS", "DEPTH_RIGHT_FLANK_BINS",
    "INVERSION_SUPPORT", "QUALITY_CHECK", "POPULATION_AF", "AF_STATUS",
    "AF_SOURCE", "POPULATION_CHECK", "ALLELE_POPULATION_STATUS", "ALLELE_POPULATION_AF",
    # Biological validity: predicted disruption, dosage and mechanism.
    "ACMG_CLASS", "ACMG_STATUS", "CLASSIFICATION_CHECK",
    # Keep submitted ClinVar interpretations separate from native ACMG assessments.
    "GENOMISER_CLINVAR_VARIATION_ID", "GENOMISER_CLINVAR_PRIMARY_INTERPRETATION",
    "GENOMISER_CLINVAR_STAR_RATING",
    "GENOMISER_EXOMISER_ACMG_CLASSIFICATION", "GENOMISER_EXOMISER_ACMG_EVIDENCE",
    "GENOMISER_EXOMISER_ACMG_DISEASE_ID", "GENOMISER_EXOMISER_ACMG_DISEASE_NAME",
    "GENE_ANNOTATION_SOURCE", "SV_GENE_RELATIONSHIP", "GENE_REGION", "VEP_CONSEQUENCES",
    "ALLELE_ASSESSMENT_STATUS", "ALLELE_EFFECT", "ALLELE_DISRUPTION_STATUS",
    "ALLELE_DISEASE_MOI", "ALLELE_DISEASE_MECHANISM", "ALLELE_DISEASE_MECHANISM_STATUS",
    "ALLELE_INHERITANCE_STATUS", "SECOND_HIT_STATUS",
    # Phenotypic relevance: disease-specific and native phenotype evidence.
    "PRIORITY_GENES", "ALLELE_DISEASE_NAME", "ALLELE_DISEASE_ID",
    "ALLELE_DISEASE_PHENOTYPE_RELEVANCE", "ALLELE_DISEASE_OPTIC_ATROPHY_MATCH",
    "ALLELE_DISEASE_MATCHED_PATIENT_HPO", "ALLELE_DISEASE_PHENOTYPE_SOURCE",
    "ALLELE_DISEASE_VALIDITY", "ALLELE_DISEASE_HYPOTHESIS_COUNT",
    "ALLELE_PHENOTYPE_STATUS", "GENE_DISEASE_CHECK",
    "EXOMISER_HPO_SCORE", "EXOMISER_HPO_STATUS", "EXOMISER_HPO_QUERY_SCOPE",
    "EVIDENCE_SOURCES",
    # Independent native Genomiser gene/inheritance-model evidence.
    "GENOMISER_MODEL_COUNT", "GENOMISER_MODEL_SUMMARY", "GENOMISER_MODEL_ROLE",
    "GENOMISER_MODEL_RANK", "GENOMISER_MOI", "GENOMISER_SCORE", "GENOMISER_CONTRIBUTING",
    "GENOMISER_FUNCTIONAL_CLASS", "GENOMISER_PHENOTYPE_BASIS",
    "GENOMISER_HPO_SCORE", "GENOMISER_HUMAN_PHENO_SCORE",
    "GENOMISER_MOUSE_PHENO_SCORE", "GENOMISER_FISH_PHENO_SCORE", "GENOMISER_WALKER_SCORE",
    "GENOMISER_GENE_VARIANT_SCORE", "GENOMISER_VARIANT_SCORE", "GENOMISER_MAX_FREQ",
    "GENOMISER_MAX_PATH_SOURCE", "GENOMISER_MAX_PATH", "GENOMISER_MATCH",
    "GENOMISER_INPUT_GT", "GENOMISER_GT_STATUS", "GENOMISER_EVENT_REPORT_STATUS",
    "EVIDENCE_MATCH", "SVLEN",
    # Keep lengthy management notes and references after the variant evidence.
    *[field for field in ACTION_COLUMNS if field not in {"ACTION_GROUP", "ACTION_GENES"}],
]


def value(row, key):
    raw = row.get(key)
    text = str(raw if raw is not None else "").strip()
    return "." if text.upper() in MISSING else text


def panel_status(gene, panel):
    """Panel membership requires one resolved gene symbol."""
    symbols = gene_symbols(gene)
    if len(symbols) != 1 or symbols[0] == "UNKNOWN":
        return "UNRESOLVED"
    return "PANEL_GENE" if symbols[0] in panel else "NONPANEL_GENE"


def pair(row):
    gene = value(row, "GENE")
    if gene == ".":
        gene = value(row, "GENES")
    return value(row, "SV_ID"), gene.upper()


def index_pairs(rows):
    index = {}
    for row in rows:
        key = pair(row)
        if key[0] == "." or key in index:
            raise ValueError("Missing or repeated SV–gene key: " + str(key))
        index[key] = row
    return index


def check_event_fields(master, evidence, fields, source):
    for field in fields:
        expected, observed = value(master, field), value(evidence, field)
        if "." in (expected, observed):
            continue
        if field in {"CHROM", "CHR2"}:
            expected, observed = chromosome(expected), chromosome(observed)
        if expected != observed:
            raise ValueError(f"Different variant coordinates or type for {master['SV_ID']} "
                             f"in {source}: {field} {observed} vs {expected}")


def merge_sv(ranks, evidence):
    """Keep every event and gene, and never join by gene alone."""
    rank_index = index_pairs(ranks)
    evidence_index = index_pairs(evidence)
    event_rank = {}
    event_rows = {}
    for row in ranks:
        event = value(row, "SV_ID")
        current = tuple(value(row, name) for name in
                        ("SV_RANK_CATEGORY", "SV_RANK", "PRIORITY_GENES", "SV_RANK_TIE_COUNT"))
        if event in event_rank and event_rank[event] != current:
            raise ValueError("Different ranks for the same SV: " + event)
        event_rank[event] = current
        event_rows[event] = row
    if {key[0] for key in evidence_index} - set(event_rank):
        raise ValueError("Existing evidence contains SV IDs absent from the master callset")
    result = []
    for key in dict.fromkeys([*rank_index, *evidence_index]):
        old = evidence_index.get(key, {})
        new = rank_index.get(key, {})
        row = clean_evidence(old)
        master = event_rows[key[0]]
        check_event_fields(master, old, ("CHROM", "START", "END", "SVTYPE", "REF", "ALT", "CHR2", "POS2"),
                           "integrated evidence")
        row.update(new)
        if not old and key[1] != ".":
            row["GENE_ANNOTATION_SOURCE"] = "NATIVE_ANNOTSV_ONLY"
        row["ALLELE_ASSESSMENT_STATUS"] = ("AVAILABLE" if value(old,"ALLELE_ASSESSMENT_VERSION") != "."
                                          else "NOT_EVALUATED")
        row["SV_ID"], row["GENE"] = key
        row["SOURCE"] = "SV"
        row["EVIDENCE_MATCH"] = ("BOTH" if old and new else
                                 "RANK_ONLY" if new else "EVIDENCE_ONLY_GENE")
        if not new:
            row["SV_RANK_CATEGORY"], row["SV_RANK"], row["PRIORITY_GENES"], row["SV_RANK_TIE_COUNT"] = event_rank[key[0]]
            row["EXOMISER_HPO_STATUS"] = "NO_MATCHING_GENE"
            event = event_rows[key[0]]
            for field in ("SVTYPE", "CHROM", "START", "END", "CHR2", "POS2", "SVLEN", "REF", "ALT", "ACMG_CLASS", "ACMG_STATUS", "EXOMISER_HPO_QUERY_SCOPE"):
                if field in event:
                    row[field] = value(event, field)
            row.pop("EXOMISER_HPO_SCORE", None)
        # Preserve evidence from the original annotation if the new value is
        # missing. Never replace a missing native phenotype score with another score.
        for column in ("SV_GENE_RELATIONSHIP", "OMIM_MORBID", "FILTER", "QUAL"):
            if value(row, column) == "." and value(old, column) != ".":
                row[column] = old[column]
        result.append(row)
    result.sort(key=lambda row: (row["SV_RANK_CATEGORY"] != "ACMG_CLASSIFIED_CNV",
                                 int(row["SV_RANK"]), row["SV_ID"], row["GENE"]))
    return result



def add_evidence(rows, context, depth, pairs, min_depth_size):
    """Attach gene effects, depth and second-hit evidence without re-ranking."""
    genes = index_pairs(context)
    depth_by_id = {}
    for item in depth:
        sv_id = value(item, "SV_ID")
        if sv_id == "." or sv_id in depth_by_id:
            raise ValueError("Missing or repeated depth SV ID: " + sv_id)
        depth_by_id[sv_id] = item
    pair_status = defaultdict(set)
    for item in pairs:
        status = value(item, "RECESSIVE_PAIR_STATUS")
        if status != ".":
            pair_status[pair(item)].add(status)

    for row in rows:
        key = pair(row)
        gene_info = genes.get(key, {})
        for name in ("SV_GENE_EFFECT", "SV_FUNCTIONAL_CONTEXT", "SV_SPAN_BP",
                     "BREAKPOINT_DISTANCE_TO_GENE_BP",
                     "INHERITANCE_MECHANISM_CLASS", "INHERITANCE_MECHANISM_DETAIL",
                     "GENE_INHERITANCE_CLASS", "GENE_MOI_SET"):
            if (value(row, name) == "." or name in {
                    "INHERITANCE_MECHANISM_CLASS", "INHERITANCE_MECHANISM_DETAIL"
                }) and value(gene_info, name) != ".":
                row[name] = gene_info[name]

        item = depth_by_id.get(key[0], {})
        if item:
            check_event_fields(row, item, ("CHROM", "START", "END", "SVTYPE"), "depth summary")
        for name in ("MEDIAN_DEPTH_INSIDE", "MEDIAN_DEPTH_FLANKS", "DEPTH_RATIO",
                     "DEPTH_PATTERN", "DEPTH_QUALITY", "DEPTH_INTERIOR_BINS",
                     "DEPTH_LEFT_FLANK_BINS", "DEPTH_RIGHT_FLANK_BINS",
                     "DEPTH_INTERPRETATION_SCOPE", "PLOT_BIN_BP"):
            row[name] = value(item, name)
        kind = value(row, "SVTYPE")
        size, _ = event_size(row)
        row["DEPTH_EVALUATION"] = "NOT_APPLICABLE"
        row["DEPTH_SUPPORT_CLASS"] = "NOT_APPLICABLE"
        if kind in {"DEL", "DUP"} and (size is None or size >= min_depth_size):
            support = support_class(row["DEPTH_PATTERN"], kind)
            row["DEPTH_SUPPORT_CLASS"] = support
            if size is None or support in {"NO_DEPTH_RESULT", "REVIEW"}:
                row["DEPTH_EVALUATION"] = "REQUIRED_DEPTH_UNRESOLVED"
            else:
                row["DEPTH_EVALUATION"] = "EVALUATED"

        statuses = pair_status[key]
        row["SECOND_HIT_STATUS"] = ";".join(sorted(statuses)) or "."
        # Keep every observed status; a trans candidate is not confirmed causation.
        if "AR_TRANS_SNV_SV_CANDIDATE" in statuses:
            row["RECESSIVE_PAIR_STATUS"] = "AR_TRANS_SNV_SV_CANDIDATE"
        elif "AR_SECOND_ALLELE_CANDIDATE_PHASE_UNRESOLVED" in statuses:
            row["RECESSIVE_PAIR_STATUS"] = "AR_SECOND_ALLELE_CANDIDATE_PHASE_UNRESOLVED"
        elif len(statuses) == 1:
            row["RECESSIVE_PAIR_STATUS"] = next(iter(statuses))
        else:
            row["RECESSIVE_PAIR_STATUS"] = "MULTIPLE_PAIR_STATUSES_REVIEW" if statuses else "."
        # Reuse evidence checks only. Discard the old clinical review grouping
        # and similarity-based fields; the native SV rank is not changed.
        row.update(clean_evidence(clinical_row(row)))
    return rows


READ_SUPPORTED = {"MULTICALLER_READ_SUPPORTED", "SINGLE_CALLER_READ_SUPPORTED"}
MASK_ASSESSED = {"NO_OVERLAP", "NO_LISTED_INTERVALS_ON_CONTIG", "INTERVAL_OVERLAP_ONLY"}
EXACT_CALLER_LINKS = {"IDLIST", "SURVIVOR_FORMAT_ID"}


def event_evidence_needs_review(row):
    """Check genotype, copy depth and conflicting observations for this event."""
    return (value(row, "ALLELE_GENOTYPE") in {"CONFLICT", "HOM_REF"}
            or value(row, "GENOMISER_GT_STATUS") in {"CONFLICTING_CALLER_GT", "REFERENCE_ONLY_CONFLICT",
                                                     "CONFLICTING_EVENT_EVIDENCE"}
            or value(row, "DEPTH_SUPPORT_CLASS") in {"DOES_NOT_SHOW_EXPECTED_COPY_CHANGE", "NO_DEPTH_RESULT", "REVIEW"}
            or value(row, "DEPTH_EVALUATION") == "REQUIRED_DEPTH_UNRESOLVED"
            or "EVENT_WIDE_EVIDENCE_CONFLICT" in value(row, "QUALITY_CHECK"))


def technical_support_for_order(row):
    """True only for interpretable, exact caller-linked read evidence."""
    return (value(row, "BLACKLIST_STATUS") in MASK_ASSESSED
            and value(row, "ALLELE_TECHNICAL_STATUS") in READ_SUPPORTED
            and value(row, "CALLER_EVIDENCE_MATCH") in EXACT_CALLER_LINKS
            and value(row, "CLINICAL_TECHNICAL_STATUS") == "READ_SUPPORTED_NOT_INDEPENDENT_VALIDATION"
            and not event_evidence_needs_review(row))


def refine_tied_sv_ranks(rows):
    """Refine native annotation ties only, once per master event.

    Unknown and flagged evidence do not break ties with each other. A
    supplementary gene without an assessment cannot override event evidence.
    If assessed rows disagree, do not claim reliable technical support.
    The original annotation rank remains in the upstream rank TSV.
    """
    by_event = defaultdict(list)
    for row in rows:
        by_event[value(row, "SV_ID")].append(row)
    keys = {}
    for ident, event in by_event.items():
        native = {(value(r, "SV_RANK_CATEGORY"), int(r["SV_RANK"])) for r in event}
        if len(native) != 1:
            raise ValueError("Inconsistent original rank for " + ident)
        category, rank = next(iter(native))
        assessed = [r for r in event if value(r, "ALLELE_TECHNICAL_STATUS") != "."]
        supported = bool(assessed) and all(technical_support_for_order(r) for r in assessed)
        # A conflicting genotype or depth result elsewhere in the event
        # must not be hidden by selecting the best gene row.
        if any(event_evidence_needs_review(row) for row in event):
            supported = False
        keys[ident] = (category, rank, not supported)
    ties = Counter(keys.values())
    next_rank, previous = defaultdict(int), {}
    for ident in sorted(keys, key=lambda i: (keys[i][0] != "ACMG_CLASSIFIED_CNV", *keys[i][1:], i)):
        key = keys[ident]
        category = key[0]
        if previous.get(category) != key:
            next_rank[category] += 1
            previous[category] = key
        for row in by_event[ident]:
            row["SV_RANK"] = next_rank[category]
            row["SV_RANK_TIE_COUNT"] = ties[key]
    rows.sort(key=lambda r: (r["SV_RANK_CATEGORY"] != "ACMG_CLASSIFIED_CNV",
                             int(r["SV_RANK"]), r["SV_ID"], r["GENE"]))


def candidate_status(row, af_cutoff):
    """Reversible selection aid, not a pathogenicity or clinical QC label."""
    source = value(row, "SOURCE")
    if source in {"PANEL_SMALL", "PANEL_REGION", "GENOMISER_SMALL"}:
        quality = value(row, "REGION_QUALITY")
        if (quality != "." and not quality.startswith("PASS;")) or value(row, "FILTER") not in {"PASS", "."} or value(row, "STR_MEI_FILTER") not in {"PASS", "."} or value(row, "BLACKLIST_STATUS") in {"BREAKPOINT_OVERLAP", "INTERVAL_OVERLAP_ONLY", "UNRESOLVED_COORDINATES"}:
            return "TECHNICAL_REVIEW"
        if source != "GENOMISER_SMALL":
            return "LOCATION_REVIEW"
    if source == "GENOMISER_SMALL":
        if value(row, "GENOMISER_FILTER") not in {"PASS", "."}:
            return "TECHNICAL_REVIEW"
        contributing = value(row, "GENOMISER_CONTRIBUTING").upper()
        if contributing in {"0", "FALSE", "NO"}:
            return "NONCONTRIBUTING_MODEL"
        if contributing in {"1", "TRUE", "YES"}:
            return "GENOMISER_CONTRIBUTING_REVIEW"
        return "EVIDENCE_REVIEW"
    if source != "SV":
        return "NOT_APPLICABLE"
    if (value(row, "BLACKLIST_STATUS") not in MASK_ASSESSED
            or value(row, "ALLELE_TECHNICAL_STATUS") in {"LOW_READ_SUPPORT", "REVIEW_REQUIRED"}
            or value(row, "CLINICAL_TECHNICAL_STATUS") == "REVIEW_REQUIRED"
            or event_evidence_needs_review(row)):
        return "TECHNICAL_REVIEW"
    af = number(row.get("ALLELE_POPULATION_AF"))
    verified_common = (af is not None and af_cutoff < af <= 1
                       and value(row, "ALLELE_POPULATION_MATCH") in {"EXACT_ALLELE", "SEQUENCE_VALIDATED"}
                       and value(row, "ALLELE_POPULATION_SOURCE") != "."
                       and "CONFLICT" not in value(row, "POPULATION_CHECK"))
    benign = (value(row, "ACMG_CLASS") in {"BENIGN", "LIKELY_BENIGN"}
              and value(row, "CLINICAL_CNV_CLASS_AUDIT") ==
                  "REPORTED_CLASS_POINTS_CONSISTENT_MANUAL_REVIEW_STILL_REQUIRED")
    if verified_common or benign:
        return "LOW_PRIORITY"
    if (value(row,"AF_STATUS") in {"MEASURED_ABOVE_CUTOFF", "INVALID_AF_REVIEW"}
            or "CONFLICT" in value(row,"POPULATION_CHECK")
            or "MISMATCH" in value(row,"ALLELE_DISEASE_MECHANISM_STATUS")
            or "CONFLICT" in value(row,"ALLELE_DISEASE_MECHANISM_STATUS")):
        return "EVIDENCE_REVIEW"
    if (technical_support_for_order(row)
            and value(row,"SV_GENE_RELATIONSHIP") in DIRECT_RELATIONSHIPS
            and value(row,"ALLELE_DISRUPTION_STATUS") not in {".", "UNKNOWN", "PREDICTED_NO_DISRUPTION", "VALIDATED_NO_DISRUPTION"}):
        return "PRIORITY_REVIEW"
    return "EVIDENCE_REVIEW"


def model_fields(row):
    """Native Genomiser model rank and scores; no calculated rank."""
    columns = {
        "#RANK": "GENOMISER_MODEL_RANK",
        "MOI": "GENOMISER_MOI",
        "CONTRIBUTING_VARIANT": "GENOMISER_CONTRIBUTING",
        "EXOMISER_GENE_COMBINED_SCORE": "GENOMISER_SCORE",
        "EXOMISER_GENE_PHENO_SCORE": "GENOMISER_HPO_SCORE",
        "EXOMISER_GENE_VARIANT_SCORE": "GENOMISER_GENE_VARIANT_SCORE",
        "EXOMISER_VARIANT_SCORE": "GENOMISER_VARIANT_SCORE",
    }
    fields = {columns.get(key, "GENOMISER_" + key.lstrip("#")): val
              for key, val in row.items()}
    if all(key in row for key in ("HUMAN_PHENO_SCORE", "MOUSE_PHENO_SCORE", "FISH_PHENO_SCORE", "WALKER_SCORE")):
        fields["GENOMISER_PHENOTYPE_BASIS"] = phenotype_basis(row)
    return fields


def phenotype_basis(row):
    """Describe native reported hiPhive evidence, without recomputing a score."""
    try:
        human, mouse, fish, ppi = (float(row[key]) for key in
            ("HUMAN_PHENO_SCORE", "MOUSE_PHENO_SCORE", "FISH_PHENO_SCORE", "WALKER_SCORE"))
    except (ValueError, KeyError, TypeError):
        return "UNKNOWN"
    if not all(math.isfinite(n) and n >= 0 for n in (human, mouse, fish, ppi)):
        return "UNKNOWN"
    direct = max(human, mouse, fish)
    if direct == 0 and ppi == 0:
        return "NO_POSITIVE_SCORE"
    if direct == 0:
        return "PPI_ONLY"
    if ppi > direct:
        return "PPI_HIGHER"
    if ppi == direct:
        return "DIRECT_AND_PPI_TIED"
    return "DIRECT_PHENOTYPE_HIGHER"


def model_key(row):
    return (value(row, "#RANK"), value(row, "GENE_SYMBOL").upper(), value(row, "MOI"))


def genomiser_match(sv, variant):
    """Match only the same master ID/gene and exact or deterministically prepared allele."""
    if sv is None:
        return "NO_MASTER_ID_GENE_MATCH"
    kind = variant_type(variant, "genomiser")
    if kind == "SMALL" or value(sv, "SVTYPE") != kind:
        return "SV_TYPE_MISMATCH"
    if (value(sv, "CHROM") == "." or value(variant, "CONTIG") == "."
            or chromosome(value(sv, "CHROM")) != chromosome(value(variant, "CONTIG"))
            or value(sv, "START") == "." or value(sv, "START") != value(variant, "START")):
        return "COORDINATE_MISMATCH"
    if all(value(sv, f) != "." and value(sv, f) == value(variant, f)
           for f in ("END", "REF", "ALT")):
        return "ID_GENE_ALLELE"
    prepared = simple_deletion_representation(value(sv,"REF"), value(sv,"ALT"),
                                              value(sv,"START"), value(sv,"SVTYPE"))
    if prepared:
        ref, alt, end, length = prepared
        # The same transformation used by the Genomiser preparation step.
        # If master END/SVLEN disagree, keep the record separate for review.
        if (value(sv,"END") in (".",str(end)) and value(sv,"SVLEN") in (".",str(length))
                and value(variant,"REF").upper() == ref.upper()
                and value(variant,"ALT") == alt and value(variant,"END") == str(end)):
            return "ID_GENE_PREPARED_DELETION"
    return "CHECK_SV_ID_OR_REPRESENTATION"


def attach_genomiser_genotypes(svs, audit):
    """Report input genotype and its provenance separately from clinical GT."""
    by_id = {}
    for row in audit:
        ident = value(row, "SV_ID")
        if ident == "." or ident in by_id:
            raise ValueError("Invalid or duplicate SV genotype audit ID")
        by_id[ident] = (value(row, "PROJECTED_GT"), value(row, "GT_STATUS"))
    if set(by_id) != {value(row,"SV_ID") for row in svs}:
        raise ValueError("Genomiser genotype audit and master results contain different SV IDs")
    for row in svs:
        row["GENOMISER_INPUT_GT"], row["GENOMISER_GT_STATUS"] = by_id[value(row,"SV_ID")]


def distinct_rows(rows):
    """Remove only identical records, including equivalent missing-value spellings."""
    seen = set()
    for row in rows:
        signature = tuple(sorted((key, value(row, key)) for key in row if value(row, key) != "."))
        if signature not in seen:
            seen.add(signature)
            yield row


def native_model_order(fields):
    """Choose the first native rank for display, not a new calculated score."""
    try:
        rank = int(value(fields, "GENOMISER_MODEL_RANK"))
        if rank < 1:
            rank = float("inf")
    except ValueError:
        rank = float("inf")
    # Prefer a contributing variant only when the native rank ties.
    contributing = value(fields, "GENOMISER_CONTRIBUTING").upper() in {"1", "TRUE", "YES"}
    return rank, not contributing, value(fields, "GENOMISER_MOI"), tuple(sorted((k, str(v)) for k, v in fields.items()))


def model_summary(reports):
    """Compact native model evidence; do not combine model-specific scores."""
    summaries = []
    for fields in reports:
        summary = ", ".join(f"{label}={value(fields, key)}" for label, key in (
            ("MOI", "GENOMISER_MOI"), ("rank", "GENOMISER_MODEL_RANK"),
            ("combined", "GENOMISER_SCORE"), ("contributing", "GENOMISER_CONTRIBUTING"),
            ("variant_score", "GENOMISER_VARIANT_SCORE"),
            ("ACMG", "GENOMISER_EXOMISER_ACMG_CLASSIFICATION"),
            ("ACMG_disease", "GENOMISER_EXOMISER_ACMG_DISEASE_ID")))
        summaries.append(summary)
    return " | ".join(dict.fromkeys(summaries)) or "."


def evidence_sources(row):
    """Name sources of available evidence, not a count of independent votes.

    Detailed source-specific fields remain authoritative. A missing or
    rejected observation is not labelled as support from that source.
    """
    sources = []
    if value(row, "CALLERS") != ".":
        sources.append("Calls: " + value(row, "CALLERS"))
    annotations = {
        "ANNOTSV_AND_VEP": "AnnotSV, VEP",
        "BOTH": "AnnotSV, VEP",
        "ANNOTSV_ONLY": "AnnotSV",
        "VEP_ONLY": "VEP",
        "NATIVE_ANNOTSV_ONLY": "AnnotSV",
    }
    annotation = annotations.get(value(row, "GENE_ANNOTATION_SOURCE"))
    if annotation:
        sources.append("Gene annotation: " + annotation)
    if value(row, "ACMG_CLASS") != ".":
        sources.append("CNV class: AnnotSV")
    if value(row, "EXOMISER_HPO_STATUS") == "EVALUATED" and value(row, "EXOMISER_HPO_SCORE") != ".":
        sources.append("Native phenotype score: AnnotSV/Exomiser")
    if value(row, "ALLELE_DISEASE_PHENOTYPE_SOURCE") != ".":
        sources.append("Disease phenotype: " + value(row, "ALLELE_DISEASE_PHENOTYPE_SOURCE"))
    if value(row, "ALLELE_DISEASE_SOURCE") != ".":
        sources.append("Disease model: " + value(row, "ALLELE_DISEASE_SOURCE"))
    if value(row, "POPULATION_AF") != "." and value(row, "AF_SOURCE") != ".":
        sources.append("Population: " + value(row, "AF_SOURCE"))
    if value(row, "ALLELE_POPULATION_AF") != "." and value(row, "ALLELE_POPULATION_SOURCE") != ".":
        sources.append("Allele AF: " + value(row, "ALLELE_POPULATION_SOURCE"))
    if value(row, "GENOMISER_MATCH") in {"ID_GENE_ALLELE", "ID_GENE_PREPARED_DELETION",
                                         "REPORTED_SMALL_VARIANT"}:
        sources.append("Variant/model report: Genomiser")
    return " | ".join(sources) or "."


def add_genomiser(svs, variants, genes=()):
    """Only attach an SV result with matching ID, gene, coordinates and alleles.

    Do not copy gene scores to all SVs in that gene. Representations that do
    not match remain separate Genomiser records for manual review.
    """
    lookup = index_pairs(svs)
    variants = list(distinct_rows(variants))
    genes = list(distinct_rows(genes))
    matches = defaultdict(list)
    reported_ids = {value(variant, "VCF_ID") for variant in variants} - {"."}
    models = defaultdict(list)
    for gene_row in genes:
        models[model_key(gene_row)].append(gene_row)
    used_models = set()
    other = []
    for variant in variants:
        kind = variant_type(variant, "genomiser")
        key = (value(variant, "VCF_ID"), value(variant, "GENE_SYMBOL").upper())
        sv = lookup.get(key)
        match = genomiser_match(sv, variant)
        model = model_key(variant)
        fields = {}
        if "." not in model and len(models[model]) == 1:
            fields.update(model_fields(models[model][0]))
            used_models.add(model)
        fields.update(model_fields(variant))
        if match in {"ID_GENE_ALLELE", "ID_GENE_PREPARED_DELETION"}:
            fields["GENOMISER_MATCH"] = match
            matches[key].append(fields)
        else:
            source = "GENOMISER_SMALL" if kind == "SMALL" else "GENOMISER_UNMATCHED_SV"
            alt, ref = value(variant, "ALT"), value(variant, "REF")
            if kind == "SMALL":
                kind = "SNV" if len(ref) == len(alt) == 1 else "INDEL_OR_OTHER"
            other.append({
                "SOURCE": source, "SVTYPE": kind,
                "GENE": value(variant, "GENE_SYMBOL"),
                "CHROM": value(variant, "CONTIG"),
                "START": value(variant, "START"), "END": value(variant, "END"),
                "REF": ref, "ALT": alt, "FILTER": value(variant, "FILTER"),
                "GENOMISER_MATCH": "REPORTED_SMALL_VARIANT" if source == "GENOMISER_SMALL"
                                   else match,
                **fields,
            })
    result = []
    matched_ids = {key[0] for key in matches}
    for row in svs:
        ident = value(row, "SV_ID")
        if ident in matched_ids:
            status = "REPORTED_MATCHED_SV"
        elif ident in reported_ids:
            status = "REPORTED_ID_CHECK_ALLELE_OR_GENE"
        elif value(row, "SVTYPE") in {"BND", "TRA"}:
            status = "BND_ANNOTATION_UNSUPPORTED_15_1"
        elif value(row, "GENOMISER_INPUT_GT") in {".", "./.", ".|."} and value(row, "GENOMISER_GT_STATUS") != ".":
            status = "NOT_REPORTED_INPUT_GT_MISSING"
        else:
            status = "NOT_REPORTED_REASON_UNRESOLVED"
        reports = sorted(distinct_rows(matches.get(pair(row), ())), key=native_model_order)
        # Multiple native models do not multiply the master SV–gene rows.
        model_keys = {(value(f, "GENOMISER_MODEL_RANK"), value(f, "GENOMISER_MOI")) for f in reports}
        row = {**row, "GENOMISER_EVENT_REPORT_STATUS": status,
               "GENOMISER_MODEL_COUNT": len(model_keys)}
        if not reports:
            result.append({**row, "GENOMISER_MATCH": "NOT_MATCHED"})
            continue
        result.append({**row, **reports[0],
                       "GENOMISER_MODEL_ROLE": "TOP_REPORTED_MODEL",
                       "GENOMISER_MODEL_SUMMARY": model_summary(reports)})
    for key, items in models.items():
        if key not in used_models:
            for gene_row in items:
                other.append({"SOURCE": "GENOMISER_GENE", "GENE": value(gene_row, "GENE_SYMBOL"),
                              **model_fields(gene_row)})
    return result + other


def hypothesis_identity(row):
    return (*pair(row), value(row, "ALLELE_DISEASE_ID"),
            value(row, "ALLELE_DISEASE_MOI"), value(row, "ALLELE_DISEASE_MECHANISM"))


def add_source(rows, name, path):
    """Keep native supplemental records without inventing a rank or gene."""
    selected = ({hypothesis_identity(row) for row in rows if row.get("SOURCE") == "SV"
                 and value(row,"ALLELE_ASSESSMENT_VERSION") != "."} if name == "SV_DISEASE" else set())
    for original in distinct_rows(read_tsv(path)):
        if name == "SV_DISEASE" and hypothesis_identity(original) in selected:
            continue  # This selected hypothesis is already present on its SV–gene row.
        gene = value(original, "GENE")
        if gene == ".":
            gene = value(original, "GENES")
        record = {"SOURCE": name, "GENE": gene,
                  "CHROM": value(original, "CHROM"),
                  "START": value(original, "START"),
                  "END": value(original, "END")}
        if record["START"] == ".":
            record["START"] = value(original, "POS")
        if name in {"MTDNA", "STR_MEI"}:
            # Surface available call fields without losing the native source columns.
            for field in ("REF", "ALT", "FILTER", "QUAL"):
                record[field] = value(original, field)
            record["GENOTYPE"] = value(original, "GT")
            record["READ_DEPTH"] = value(original, "DP")
            record["GENOTYPE_QUALITY"] = value(original, "GQ")
            if name == "STR_MEI" and value(original, "RECORD_CLASS") == "TLDR_ONLY":
                record["SVTYPE"] = "INS"
        if name == "LARGE_SV_GENE":
            # Keep BED context as a separate observation, with actual event
            # coordinates visible rather than an empty START/END.
            record["START"] = value(original, "SV_START")
            record["END"] = value(original, "SV_END")
            record["SVTYPE"] = value(original, "SVTYPE")
        if name == "SV_DISEASE":
            # Disease hypotheses share the same readable allele columns as SV rows.
            # Their original source table retains full repeated annotation context.
            record.update({key: val for key, val in clean_evidence(original).items()
                           if key.startswith("ALLELE_") or key == "SVTYPE"})
            record["ALLELE_ASSESSMENT_STATUS"] = "AVAILABLE"
        else:
            record.update({name + "_" + key: val for key, val in clean_evidence(original).items()})
        if value(original, "SV_ID") != ".":
            record["SV_ID"] = value(original, "SV_ID")
        rows.append(record)


def add_vcf(rows, name, path):
    """Retain native repeat/MEI calls, including genotype and INFO."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#CHROM") and len(line.rstrip("\n").split("\t")) > 10:
                raise ValueError("Supplementary VCF must contain one patient, not multiple samples: " + str(path))
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) not in {8, 10}:
                raise ValueError("Bad VCF row in " + str(path))
            chrom, pos, ident, ref, alt, qual, filt, info = fields[:8]
            tags = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
            sample_fields = dict(zip(fields[8].split(":"), fields[9].split(":"))) if len(fields) == 10 else {}
            rows.append({"SOURCE": name, "CHROM": chrom, "START": pos,
                         "END": tags.get("END", "."), "GENE": tags.get("GENE", "."),
                         "REF": ref, "ALT": alt, "FILTER": filt, "QUAL": qual,
                         "SVTYPE": "INS" if name == "MEI" else tags.get("SVTYPE", "."),
                         "GENOTYPE": sample_fields.get("GT", "."),
                         "READ_DEPTH": sample_fields.get("DP", "."),
                         "GENOTYPE_QUALITY": sample_fields.get("GQ", "."),
                         name + "_ID": ident, name + "_INFO": info,
                         name + "_FORMAT": fields[8] if len(fields) > 8 else ".",
                         name + "_SAMPLE": fields[9] if len(fields) > 9 else "."})


def write_results(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(dict.fromkeys(FIRST + [key for row in rows for key in row if key not in {"REF", "ALT"}] + ["REF", "ALT"]))
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=".results-")
    os.close(fd)
    try:
        with gzip.open(temporary, "wt", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, columns, delimiter="\t", restval=".", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene-gtf", required=True, help="Reference-matched transcript GTF")
    parser.add_argument("--small-vcf", required=True, help="Single-sample calls before Genomiser filtering")
    parser.add_argument("--sample", help="Patient sample ID")
    parser.add_argument("--rank", required=True)
    parser.add_argument("--gene-bed", required=True)
    parser.add_argument("--panel", required=True)
    parser.add_argument("--action-genes", default=DEFAULT_RESOURCE, help="Sourced optic-atrophy care and ACMG gene resource")
    parser.add_argument("--evidence", required=True)
    parser.add_argument("--gene-effects", required=True)
    parser.add_argument("--depth", required=True)
    parser.add_argument("--blacklist-bed", required=True, help="Reference-matched difficult-region BED")
    parser.add_argument("--reference-fai", required=True, help="FASTA index for the study reference")
    parser.add_argument("--pairs", required=True)
    parser.add_argument("--min-depth-size", type=int, default=100000)
    parser.add_argument("--genomiser", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--genomiser-gt-audit", help="Genomiser single-patient genotype projection TSV")
    parser.add_argument("--size-cutoff", type=int, default=1000)
    parser.add_argument("--max-af", type=float, default=0.01)
    parser.add_argument("--inv-min-reads", type=int, default=3)
    parser.add_argument("--inv-strong-reads", type=int, default=5)
    parser.add_argument("--source", nargs=2, action="append", default=[], metavar=("NAME", "TSV"))
    parser.add_argument("--vcf", nargs=2, action="append", default=[], metavar=("NAME", "VCF"))
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if args.min_depth_size < 1:
        parser.error("--min-depth-size must be positive")
    mask = load_blacklist(args.blacklist_bed, args.reference_fai)
    variants = read_tsv(args.genomiser)
    if variants and not {"#RANK", "GENE_SYMBOL", "MOI", "CONTIG", "START", "END", "ALT"}.issubset(variants[0]):
        raise ValueError("Unexpected Genomiser variant table columns")
    ranks = read_tsv(args.rank)
    mask_by_event = {}
    for row in ranks:
        event = row["SV_ID"]
        if event not in mask_by_event:
            mask_by_event[event] = blacklist_status(mask, row)
    svs = merge_sv(ranks, read_tsv(args.evidence))
    add_mt_genes(svs, args.gene_bed, args.panel)
    panel = read_panel(args.panel)
    for row in svs:
        row["BLACKLIST_STATUS"] = mask_by_event[row["SV_ID"]]
    add_evidence(svs, read_tsv(args.gene_effects), read_tsv(args.depth),
                 read_tsv(args.pairs), args.min_depth_size)
    add_review_flags(svs, args.size_cutoff, args.max_af, args.inv_min_reads, args.inv_strong_reads)
    if args.genomiser_gt_audit:
        attach_genomiser_genotypes(svs, read_tsv(args.genomiser_gt_audit))
    refine_tied_sv_ranks(svs)
    rows = add_genomiser(svs, variants, read_tsv(args.genes))
    for name, path in args.source:
        add_source(rows, name, path)
    for name, path in args.vcf:
        add_vcf(rows, name, path)
    add_panel_regions(rows, args.gene_gtf, panel, args.small_vcf, args.panel, args.reference_fai)
    add_action_genes(rows, args.action_genes, args.gene_bed)
    for row in rows:
        if row.get("SOURCE") == "PANEL_SMALL" or value(row, "REGION_QUALITY") != ".":
            row["BLACKLIST_STATUS"] = blacklist_status(mask, row)
        row.pop("SAMPLE_ID", None)
        row["PANEL_STATUS"] = panel_status(value(row, "GENE"), panel)
        row["CANDIDATE_STATUS"] = candidate_status(row, args.max_af)
        if row["SOURCE"] == "SV":
            row["EVIDENCE_SOURCES"] = evidence_sources(row)
    rows = list(distinct_rows(rows))
    # Enforce the primary grain even after all supplemental joins.
    primary = [row for row in rows if row["SOURCE"] == "SV"]
    index_pairs(primary)
    for row_number, row in enumerate(rows, 1):
        row["RESULT_ROW"] = row_number
    write_results(rows, args.output)
    print("Sample:", args.sample or "not supplied")
    print("Candidate statuses:", dict(Counter(row["CANDIDATE_STATUS"] for row in rows)))
    print("Results:", len(rows), "rows;", len(primary), "distinct SV–gene associations;",
          len({row["SV_ID"] for row in primary}), "master SV IDs.")
    print("Results rows by source:", dict(Counter(row["SOURCE"] for row in rows)))
    print("Genomiser row matching:", dict(Counter(value(row,"GENOMISER_MATCH") for row in rows
                                                   if value(row,"GENOMISER_MATCH") != ".")))
    events = {row["SV_ID"]: (value(row, "SVTYPE"), value(row, "GENOMISER_EVENT_REPORT_STATUS"))
              for row in rows if row["SOURCE"] == "SV"}
    coverage = defaultdict(Counter)
    for kind, status in events.values():
        coverage[kind][status] += 1
    for kind, counts in sorted(coverage.items()):
        print(f"Genomiser master SV coverage {kind}: {dict(counts)}")


if __name__ == "__main__":
    main()
