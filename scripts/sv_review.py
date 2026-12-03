#!/usr/bin/env python3
"""Read SV quality, population frequency and gene context. Never discard an SV."""

import json
import math
import re
from collections import defaultdict



MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL", "UNKNOWN", "MISSING", "NOT_AVAILABLE"}
EXONIC_TERMS = {
    "coding_sequence_variant", "exon_loss_variant", "transcript_ablation",
    "frameshift_variant", "stop_gained", "stop_lost", "start_lost",
    "missense_variant", "synonymous_variant", "inframe_deletion",
    "inframe_insertion", "protein_altering_variant",
    "5_prime_utr_variant", "3_prime_utr_variant",
    "non_coding_transcript_exon_variant", "splice_acceptor_variant",
    "splice_donor_variant", "splice_region_variant",
}
CONTEXT_NAMES = ["EXONIC_OR_SPLICE", "INTRONIC", "EXONIC_AND_INTRONIC"]


# 1. Read only explicit values. Missing information stays missing.
def value(row, columns):
    for column in columns:
        item = str(row.get(column, ".")).strip()
        if item.upper() not in MISSING:
            return item
    return "."


def number(item):
    try:
        result = float(item)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def tokens(item):
    return {x.strip().upper() for x in re.split(r"[;,|&]", str(item))
            if x.strip().upper() not in MISSING}


def chromosome(item):
    return str(item).strip().upper().removeprefix("CHR")


def chromosome_scope(row):
    endpoints = [chromosome(value(row, ["CHROM", "chrom"]))]
    partner = value(row, ["CHR2", "INFO_CHR2"])
    if partner != ".":
        endpoints.append(chromosome(partner))
    # A translocation can connect an autosome to Y or MT. Check its ALT too.
    endpoints += [chromosome(c) for c in re.findall(r"[\[\]]([^:\[\]]+):\d+", value(row, ["ALT"]))]
    if "Y" in endpoints:
        return "EXCLUDE_Y"
    if set(endpoints) & {"M", "MT"}:
        return "EXCLUDE_MITOGENOME"
    if endpoints[0] == ".":
        return "CHROMOSOME_UNKNOWN"
    return "NUCLEAR_WITHOUT_Y"


# 2. Measure event size, not gene size. BND/TRA have no single interval length.
def event_size(row):
    kind = value(row, ["SVTYPE"]).upper()
    if kind in {"BND", "TRA"}:
        return None, "NOT_APPLICABLE_BREAKEND"
    reported = number(value(row, ["SVLEN"]))
    if reported is not None and reported.is_integer() and abs(reported) > 0:
        return abs(reported), "SVLEN"
    if kind == "INS":
        # END minus START is NOT insertion length.
        ref, alt = value(row, ["REF"]), value(row, ["ALT"])
        if re.fullmatch(r"[ACGTNacgtn]+", ref) and re.fullmatch(r"[ACGTNacgtn]+", alt) and len(alt) > len(ref):
            return len(alt) - len(ref), "LITERAL_INSERTED_SEQUENCE"
        return None, "INSERTION_LENGTH_UNKNOWN"
    if kind not in {"DEL", "DUP", "INV", "CNV"}:
        return None, "UNSUPPORTED_INTERVAL_TYPE"
    for column in ["SV_SPAN_BP", "SV_EVENT_SPAN_BP"]:
        span = number(row.get(column))
        if span is not None and span.is_integer() and span > 0:
            return span, column
    start = number(value(row, ["START", "POS"]))
    end = number(value(row, ["END"]))
    remote = value(row, ["CHR2"])
    if remote != "." and chromosome(remote) != chromosome(value(row, ["CHROM"])):
        return None, "INTERCHROMOSOMAL_LENGTH_UNKNOWN"
    if start is not None and end is not None and end > start:
        return end - start, "END_MINUS_START"
    return None, "LENGTH_UNKNOWN"


# 3. Keep exon/splice and intron annotations separate from unresolved geometry.
def functional_context(row):
    status = value(row, ["VEP_MATCH_STATUS"]).upper()
    if status != "." and status not in {"GENE_TRANSCRIPT_MATCH", "MATCH", "EXACT"}:
        return "GENIC_UNRESOLVED", "VEP_GENE_MATCH_NOT_ESTABLISHED"
    regions = tokens(value(row, ["VEP_TRANSCRIPT_REGION_CLASS"]))
    consequences = tokens(value(row, ["VEP_CONSEQUENCES", "Consequence"]))
    effects = tokens(value(row, ["VEP_STRUCTURAL_EFFECT"]))
    whole = bool(regions & {"TRANSCRIPT_ABLATION"} or effects & {"WHOLE_TRANSCRIPT_LOSS", "WHOLE_TRANSCRIPT_GAIN"})
    exonic = bool(regions & {"EXONIC", "EXONIC_ONLY", "EXONIC_OR_SPLICE", "EXON_LOSS", "CODING", "UTR", "EXONIC_UTR"})
    exonic = exonic or whole or bool(consequences & {x.upper() for x in EXONIC_TERMS}) or value(row, ["VEP_EXON"]) != "."
    intronic = bool(regions & {"INTRONIC", "INTRONIC_ONLY"}) or "INTRON_VARIANT" in consequences or value(row, ["VEP_INTRON"]) != "."
    if regions & {"MIXED_EXON_INTRON", "EXONIC_AND_INTRONIC"}:
        exonic, intronic = True, True
    scope = "ANNOTATED_FEATURES_NOT_EXACT_BREAKPOINTS"
    if whole:
        scope = "WHOLE_TRANSCRIPT_EFFECT_NOT_BREAKPOINT_LOCATION"
    if exonic and intronic:
        return "EXONIC_AND_INTRONIC", scope
    if exonic:
        return "EXONIC_OR_SPLICE", scope
    if intronic:
        return "INTRONIC", scope
    if regions & {"REGULATORY_PROXIMAL", "INTERGENIC"} or consequences & {"UPSTREAM_GENE_VARIANT", "DOWNSTREAM_GENE_VARIANT", "INTERGENIC_VARIANT"}:
        return "NON_GENIC_CONTEXT", scope
    return "GENIC_UNRESOLVED", "EXON_INTRON_INFORMATION_UNAVAILABLE"


# 4. Use population AF, never sample allele balance. Unknown AF is not zero.
def population_observations(row):
    """Return usable source-specific AF values and audit notes; never use region AFmax."""
    observed, notes = [], []
    for column in ["NEEDLR_AF", "GNOMAD_SV_AF"]:
        raw = value(row, [column])
        if raw == ".":
            continue
        status = value(row, ["NEEDLR_STATUS", "POPULATION_STATUS"]).upper()
        rejected = column == "NEEDLR_AF" and any(x in status for x in ["NO_MATCH", "NO_POPULATION_MATCH", "NOT_EVALUABLE", "NOT_AVAILABLE"])
        gnomad_match = value(row, ["GNOMAD_SV_EXACT_MATCH"]).upper()
        rejected = rejected or (column == "GNOMAD_SV_AF" and gnomad_match not in {".", "YES"})
        if rejected:
            notes.append(column + "_IGNORED_REJECTED_MATCH")
            continue
        if column == "GNOMAD_SV_AF" and value(row, ["GNOMAD_SV_FILTER"]).upper() not in {".", "PASS"}:
            notes.append("INVALID_AF_GNOMAD_RESOURCE_FILTER")
            continue
        for item in re.split(r"[;,|]", raw):
            if item.strip().upper() in MISSING:
                continue
            af = number(item)
            if af is None or not 0 <= af <= 1:
                notes.append(column + "_INVALID_AF")
            else:
                observed.append((column, af))
    return observed, notes


def population_af(row, cutoff):
    observations, notes = population_observations(row)
    observed = [af for _, af in observations]
    sources = [source for source, _ in observations]
    maximum = max(observed) if observed else None
    if maximum is not None and maximum > cutoff:
        status = "MEASURED_ABOVE_CUTOFF"
    elif any("INVALID_AF" in note for note in notes):
        status = "INVALID_AF_REVIEW"
    elif maximum is not None:
        status = "MEASURED_AT_OR_BELOW_CUTOFF"
    else:
        status = "AF_UNKNOWN"
    return maximum, status, ";".join(sorted(set(sources))) or ".", ";".join(notes) or "."


# 5. Count callers separately from reads. Never add the same reads across tools.
def caller_count(row):
    raw_count = value(row, ["CALLER_COUNT", "SUPP"])
    count = number(raw_count)
    callers = tokens(value(row, ["CALLERS"]))
    callers = {"SNIFFLES2" if c == "SNIFFLES" else c for c in callers}
    vector = value(row, ["SUPP_VEC"])
    vector_count = vector.count("1") if re.fullmatch(r"[01]+", vector) else None
    if count is not None and count.is_integer() and count >= 0:
        conflict = (callers and len(callers) != count) or (vector_count is not None and vector_count != count)
        return int(count), "CALLER_COUNT_CONFLICT" if conflict else "."
    if raw_count != ".":
        return None, "INVALID_CALLER_COUNT"
    if callers:
        conflict = vector_count is not None and vector_count != len(callers)
        return len(callers), "CALLER_COUNT_CONFLICT" if conflict else "COUNT_FROM_CALLER_NAMES"
    if vector_count is not None:
        return vector_count, "COUNT_FROM_SUPPORT_VECTOR"
    return None, "CALLER_COUNT_UNKNOWN"


def max_read_support(row):
    for column in ["EVENT_MAX_CALLER_READ_SUPPORT", "CALLER_READ_SUPPORT", "READ_SUPPORT"]:
        raw = value(row, [column])
        if raw == ".":
            continue
        counts = []
        for item in re.split(r"[;,|]", raw):
            read_count = item.rsplit(":", 1)[-1].strip()
            if read_count.upper() in MISSING:
                continue
            count = number(read_count)
            if count is None or not count.is_integer() or count < 0:
                return None, column + "_INVALID_READ_SUPPORT"
            counts.append(count)
        if counts:
            return max(counts), column
    try:
        records = json.loads(value(row, ["CALLER_EVIDENCE_JSON"]))
    except (ValueError, TypeError):
        records = []
    if not isinstance(records, list):
        records = []
    counts = [number(record.get("CALLER_SUPPORT")) for record in records if isinstance(record, dict)]
    counts = [n for n in counts if n is not None and n.is_integer() and n >= 0]
    return (max(counts), "CALLER_EVIDENCE_JSON") if counts else (None, "READ_SUPPORT_UNKNOWN")


def annotate_row(row, sample, source_row, cutoff, af_cutoff, inv_min, inv_strong):
    size, size_source = event_size(row)
    if size is None:
        size_group = "LENGTH_UNRESOLVED"
    elif size > cutoff:
        size_group = "GT_CUTOFF"
    elif size < cutoff:
        size_group = "LT_CUTOFF"
    else:
        size_group = "AT_CUTOFF"
    context, context_scope = functional_context(row)
    af, af_status, af_sources, af_notes = population_af(row, af_cutoff)
    callers, caller_note = caller_count(row)
    reads, read_source = max_read_support(row)
    kind = value(row, ["SVTYPE"]).upper()
    chrom_status = chromosome_scope(row)
    # One AF review group includes low measured AF and unknown AF. Keep
    # af_status separately so missing evidence is never converted to AF=0.
    af_group = "DOES_NOT_PASS_AF_RULE"
    if af_status in {"MEASURED_AT_OR_BELOW_CUTOFF", "AF_UNKNOWN"}:
        af_group = (
            "AF_LE_1_PERCENT_OR_MISSING" if af_cutoff == 0.01
            else "AF_AT_OR_BELOW_CUTOFF_OR_MISSING"
        )
    excluded, review = [], []
    if value(row, ["GENE", "GENES", "Gene", "ANNotsv_Gene"]) == ".":
        review.append("GENE_IDENTITY_UNRESOLVED")
    if chrom_status.startswith("EXCLUDE_"):
        excluded.append(chrom_status)
    elif chrom_status == "CHROMOSOME_UNKNOWN":
        review.append(chrom_status)
    if af_status == "MEASURED_ABOVE_CUTOFF":
        excluded.append("AF_ABOVE_CUTOFF")
    elif af_status == "INVALID_AF_REVIEW":
        review.append("INVALID_POPULATION_AF")
    if context == "NON_GENIC_CONTEXT":
        excluded.append("NO_EXON_OR_INTRON_ANNOTATION")
    elif context == "GENIC_UNRESOLVED":
        review.append("EXON_INTRON_UNRESOLVED")
    if caller_note in {"CALLER_COUNT_CONFLICT", "INVALID_CALLER_COUNT"}:
        review.append(caller_note)
    inv_group = "NOT_APPLICABLE"
    if kind == "INV":
        if reads is None:
            inv_group = "UNKNOWN"
        elif reads < inv_min:
            inv_group = "BELOW_MINIMUM"
        elif reads < inv_strong:
            inv_group = "MINIMUM_TO_STRONG"
        else:
            inv_group = "AT_OR_ABOVE_STRONG"
        if reads is None:
            review.append("INV_READ_SUPPORT_UNKNOWN")
        elif reads < inv_min:
            excluded.append("INV_READ_SUPPORT_BELOW_MINIMUM")
        if callers is None or callers == 0:
            review.append("INV_CALLER_COUNT_UNKNOWN")
        if "AMBIGUOUS" in value(row, ["CALLER_EVIDENCE_MATCH"]).upper():
            review.append("INV_AMBIGUOUS_READ_EVIDENCE_JOIN")
    inv_scope = "NOT_APPLICABLE"
    if kind == "INV":
        relation = value(row, ["SV_GENE_RELATIONSHIP", "SV_GENE_EFFECT"]).upper()
        if "SPANS_INTACT_GENE" in relation or "SPANNED_BY_INVERSION" in relation:
            inv_scope = "INTACT_GENE_SPAN_CONTEXT"
        elif "BREAKPOINT" in relation and any(term in relation for term in ["WITHIN_TRANSCRIPT", "IN_TRANSCRIPT", "IN_GENE"]):
            inv_scope = "BREAKPOINT_TRANSCRIPT_CONTEXT"
        else:
            inv_scope = "INV_MECHANISM_UNRESOLVED"
    if size is None and kind not in {"BND", "TRA"}:
        review.append("NO_SINGLE_USABLE_EVENT_LENGTH")
    return {
        "DOWNSTREAM_SAMPLE": sample, "DOWNSTREAM_SOURCE_ROW": source_row,
        "DOWNSTREAM_SV_ID": value(row, ["SV_ID", "ID"]), "DOWNSTREAM_GENE": value(row, ["GENE", "GENES", "Gene", "ANNotsv_Gene"]),
        "DOWNSTREAM_SVTYPE": kind, "DOWNSTREAM_SIZE_BP": size if size is not None else ".",
        "DOWNSTREAM_SIZE_SOURCE": size_source, "DOWNSTREAM_SIZE_GROUP": size_group,
        "DOWNSTREAM_CHROMOSOME_SCOPE": chrom_status, "DOWNSTREAM_CONTEXT": context,
        "DOWNSTREAM_CONTEXT_SCOPE": context_scope,
        "DOWNSTREAM_MAX_AF": af if af is not None else ".", "DOWNSTREAM_AF_STATUS": af_status,
        "DOWNSTREAM_AF_REVIEW_GROUP": af_group,
        "DOWNSTREAM_AF_SOURCES": af_sources, "DOWNSTREAM_AF_NOTES": af_notes,
        "DOWNSTREAM_CALLER_COUNT": callers if callers is not None else ".", "DOWNSTREAM_CALLER_NOTE": caller_note,
        "DOWNSTREAM_MAX_READ_SUPPORT": reads if reads is not None else ".", "DOWNSTREAM_READ_SUPPORT_SOURCE": read_source,
        "DOWNSTREAM_INV_READ_GROUP": inv_group,
        "DOWNSTREAM_INV_EFFECT_SCOPE": inv_scope,
        "DOWNSTREAM_EXCLUSION_REASONS": ";".join(excluded) or ".",
        "DOWNSTREAM_REVIEW_REASONS": ";".join(review) or ".",
    }




def support_class(pattern, svtype=None):
    """Describe depth support without assigning any score."""
    value = str(pattern or "").strip().upper()
    if value in {"CONSISTENT_WITH_LOSS", "CONSISTENT_WITH_GAIN"}:
        if (svtype == "DEL" and value == "CONSISTENT_WITH_GAIN") or (svtype == "DUP" and value == "CONSISTENT_WITH_LOSS"):
            return "DOES_NOT_SHOW_EXPECTED_COPY_CHANGE"
        return "SUPPORTS_CALLED_COPY_CHANGE"
    if value == "NOT_CLEAR":
        return "DOES_NOT_SHOW_EXPECTED_COPY_CHANGE"
    if value in MISSING or value == "NOT_EVALUABLE":
        return "NO_DEPTH_RESULT"
    return "REVIEW"


def check_column(reason):
    """Keep distinct types of evidence checks in distinct columns."""
    if reason.startswith(("CNV_", "EVENT_CLASSIFICATION", "CONFLICTING_ANNOTSV",
                          "INVALID_ANNOTSV", "ANNOTSV_CLASS", "CLASS_CONFLICT",
                          "DATABASE_REGION", "MIXED_DATABASE")):
        return "CLASSIFICATION_CHECK"
    if reason.startswith(("AF_", "INVALID_POPULATION", "POPULATION_AF",
                          "REVIEWED_POPULATION", "EXTERNAL_AF", "MISSING_AF",
                          "COMMON_OR_PROVISIONAL")):
        return "POPULATION_CHECK"
    if reason.startswith(("CALLER_", "INVALID_CALLER", "INV_READ",
                          "INV_CALLER", "INV_AMBIGUOUS", "EVENT_WIDE",
                          "EVENT_EVIDENCE", "TECHNICAL_", "COPY_CHANGE",
                          "READ_DEPTH", "CNVPYTOR", "QC_GENOTYPE",
                          "CHROMOSOME_", "NO_SINGLE")):
        return "QUALITY_CHECK"
    return "GENE_DISEASE_CHECK"


def add_review_flags(rows, cutoff=1000, af_cutoff=0.01, inv_min=3, inv_strong=5):
    """Add useful review columns to existing rows. No files or filters."""
    if cutoff < 1 or not 0 <= af_cutoff <= 1 or not 1 <= inv_min <= inv_strong:
        raise ValueError("Check SV review thresholds")
    checks = [annotate_row(row, ".", i, cutoff, af_cutoff, inv_min, inv_strong)
              for i, row in enumerate(rows)]
    shared = ("DOWNSTREAM_SVTYPE", "DOWNSTREAM_SIZE_BP", "DOWNSTREAM_CHROMOSOME_SCOPE",
              "DOWNSTREAM_MAX_AF", "DOWNSTREAM_AF_STATUS", "DOWNSTREAM_CALLER_COUNT",
              "DOWNSTREAM_MAX_READ_SUPPORT")
    # Compare observations within each field. A gene row may lack caller or AF evidence.
    observed = defaultdict(dict)
    conflicting_events = set()
    for row, check in zip(rows, checks):
        event = check["DOWNSTREAM_SV_ID"]
        genotype = value(row, ["ALLELE_GENOTYPE"])
        if genotype != ".":
            previous_gt = observed[event].setdefault("ALLELE_GENOTYPE", genotype)
            if genotype in {"CONFLICT", "HOM_REF"} or genotype != previous_gt:
                conflicting_events.add(event)
        for field in shared:
            observation = check[field]
            if observation in {".", "AF_UNKNOWN", "CHROMOSOME_UNKNOWN"}:
                continue
            previous = observed[event].setdefault(field, observation)
            if observation != previous:
                conflicting_events.add(event)
    for row, check in zip(rows, checks):
        reasons = []
        # Retain all checks but separate them by their biological meaning.
        for name in ("EVIDENCE_WARNINGS", "CLINICAL_REVIEW_FLAGS", "CLINICAL_MISSING_OR_CONTEXT_NOTES"):
            warning = row.pop(name, ".")
            if str(warning).strip().upper() not in MISSING:
                reasons.extend(str(warning).split(";"))
        for field in ("DOWNSTREAM_EXCLUSION_REASONS", "DOWNSTREAM_REVIEW_REASONS"):
            if check[field] != ".":
                reasons.extend(check[field].split(";"))
        # Do not mark Y or mitochondrial variants as excluded in a genome-wide report.
        reasons = [reason for reason in reasons if reason not in {"EXCLUDE_Y", "EXCLUDE_MITOGENOME"}]
        if check["DOWNSTREAM_SV_ID"] in conflicting_events:
            reasons.append("EVENT_WIDE_EVIDENCE_CONFLICT")
        groups = {name: set() for name in (
            "QUALITY_CHECK", "CLASSIFICATION_CHECK", "POPULATION_CHECK", "GENE_DISEASE_CHECK")}
        for reason in reasons:
            groups[check_column(reason)].add(reason)
        row.update({name: ";".join(sorted(items)) or "." for name, items in groups.items()})
        row.update(
            SV_SIZE_BP=check["DOWNSTREAM_SIZE_BP"],
            SV_SIZE_GROUP=check["DOWNSTREAM_SIZE_GROUP"],
            GENE_REGION=check["DOWNSTREAM_CONTEXT"],
            REGION_NOTE=check["DOWNSTREAM_CONTEXT_SCOPE"],
            POPULATION_AF=check["DOWNSTREAM_MAX_AF"],
            AF_STATUS=check["DOWNSTREAM_AF_STATUS"],
            AF_SOURCE=check["DOWNSTREAM_AF_SOURCES"],
            MAX_CALLER_READS=check["DOWNSTREAM_MAX_READ_SUPPORT"],
            READ_SOURCE=check["DOWNSTREAM_READ_SUPPORT_SOURCE"],
            INVERSION_SUPPORT=check["DOWNSTREAM_INV_READ_GROUP"],
            INVERSION_EFFECT=check["DOWNSTREAM_INV_EFFECT_SCOPE"],
        )
    return rows
