"""Shared SV biology and independent evidence checks; no gene ranking."""
from __future__ import annotations

import math
import re

import pandas as pd

from sv_review import population_observations


MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL", "UNKNOWN"}

DIRECT_RELATIONSHIPS = {
    "WHOLE_GENE_DOSAGE_CONTEXT",
    "PARTIAL_GENE_OVERLAP",
    "INSERTION_WITHIN_TRANSCRIPT",
    "BREAKPOINT_WITHIN_TRANSCRIPT",
}

PROXIMAL_RELATIONSHIPS = {
    "INSERTION_PROXIMAL_TO_GENE",
    "BREAKPOINT_PROXIMAL_TO_GENE",
    "GENE_PROXIMAL_INTERVAL",
}

CONTEXT_RELATIONSHIPS = {
    "INVERSION_SPANS_INTACT_GENE",
    "INTERVAL_CONTEXT_ONLY",
}

POSITIVE_GENCC = {
    "DEFINITIVE", "STRONG", "MODERATE", "SUPPORTIVE", "LIMITED",
}
CONTRADICTORY_GENCC = {
    "DISPUTED", "REFUTED", "NO KNOWN DISEASE RELATIONSHIP",
}

TECHNICAL_PRIORITY = {
    "STRONG": 3,
    "MODERATE": 2,
    "SUPPORTING": 1,
    "REVIEW": 0,
}

POPULATION_PRIORITY = {
    "VERY_RARE_MAX_AF_LE_0.001": 3,
    "LOW_FREQUENCY_MAX_AF_0.001_TO_0.01": 2,
    "UNKNOWN": 1,
    "TOO_COMMON_MAX_AF_GT_0.01": 0,
    # Compatibility labels retained for tables produced before the population
    # evidence terminology was made more explicit. Missing or non-evaluable
    # evidence remains neutral; it is not treated as evidence of rarity.
    "PROVISIONAL_LOW_AF_LE_0.01": 2,
    "NO_MATCH": 1,
    "UNKNOWN_OR_MISSING": 1,
    "NOT_EVALUABLE_BND": 1,
    "NOT_EVALUABLE_GE10MB": 1,
    "NOT_EVALUABLE_GE_10MB": 1,
    "PROVISIONAL_HIGH_AF_GT_0.01": 0,
}

MECHANISM_PRIORITY = {
    "STRONG_DOSAGE_OR_BIALLELIC_COMPATIBILITY": 5,
    "AR_TRANS_SECOND_ALLELE_SUPPORTED": 5,
    "SUPPORTED_DISEASE_MECHANISM": 4,
    "AD_LOF_GENOTYPE_UNRESOLVED": 3,
    "DIRECT_EFFECT_RECESSIVE_SECOND_ALLELE_REQUIRED": 3,
    "MIXED_AD_AR_DISEASE_MODEL_REVIEW": 3,
    "DIRECT_EFFECT_MOI_UNKNOWN": 3,
    "SEX_LINKED_REVIEW": 3,
    "AD_HOMOZYGOUS_ALT_REVIEW": 2,
    "PROXIMAL_CONTEXT": 2,
    "DIRECT_COPY_GAIN_WITHOUT_TS_SUPPORT": 2,
    "INTERVAL_CONTEXT_ONLY": 1,
    "DOSAGE_MECHANISM_CONFLICT_REVIEW": 0,
    "UNRESOLVED": 0,
    "MTDNA_SPECIALIZED_REVIEW": 0,
}


def known(value) -> bool:
    return value is not None and str(value).strip().upper() not in MISSING


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except Exception:
        return None


def first_existing(df: pd.DataFrame, names: list[str]) -> str | None:
    lower = {str(c).lower(): c for c in df.columns}
    for name in names:
        if name in df.columns:
            return name
        hit = lower.get(name.lower())
        if hit is not None:
            return hit
    return None


def split_values(value) -> list[str]:
    if not known(value):
        return []
    return [
        token.strip()
        for token in re.split(r"[;|,]", str(value))
        if known(token)
    ]


def normalize_gencc_term(value: str) -> str | None:
    text = str(value or "").strip().upper()
    if not text:
        return None
    if "NO KNOWN" in text:
        return "NO KNOWN DISEASE RELATIONSHIP"
    if "ANIMAL" in text:
        return "ANIMAL MODEL ONLY"
    for term in (
        "DEFINITIVE", "STRONG", "MODERATE", "SUPPORTIVE", "LIMITED",
        "DISPUTED", "REFUTED",
    ):
        if term in text:
            return term
    return None


def summarize_gencc(values: list[str], has_omim: bool, hon_semantic_normalized=None) -> dict:
    """Describe reported disease associations; no phenotype weighting or score."""
    terms = {term for raw in values for piece in (split_values(raw) or [raw])
             if (term := normalize_gencc_term(piece))}
    strength = ("DEFINITIVE", "STRONG", "MODERATE", "SUPPORTIVE", "LIMITED")
    positive = [term for term in strength if term in terms]
    if positive:
        best, source = positive[0], "GenCC"
    elif "ANIMAL MODEL ONLY" in terms:
        best, source = "ANIMAL MODEL ONLY", "GenCC"
    elif terms:
        best, source = sorted(terms)[0], "GenCC"
    elif has_omim:
        best, source = "OMIM_DISEASE_EVIDENCE", "OMIM"
    else:
        best, source = "NO_CURATED_EVIDENCE", "NONE"
    return {"best": best, "source": source,
            "conflict": "YES" if positive and terms & CONTRADICTORY_GENCC else "NO",
            "all_terms": ";".join(sorted(terms)) or "."}


def parse_moi(*values) -> set[str]:
    """Normalize GenCC/OMIM inheritance text into broad review categories."""
    text = " ; ".join(str(v) for v in values if known(v)).upper()
    result = set()

    patterns = [
        ("AD", r"AUTOSOMAL\s+DOMINANT|\bAD\b|MONOALLELIC"),
        ("AR", r"AUTOSOMAL\s+RECESSIVE|\bAR\b|BIALLELIC"),
        ("XLD", r"X[- ]LINKED\s+DOMINANT|\bXLD\b"),
        ("XLR", r"X[- ]LINKED\s+RECESSIVE|\bXLR\b"),
        ("MT", r"MITOCHONDRIAL|MATERNAL|\bMT\b"),
    ]
    for label, pattern in patterns:
        if re.search(pattern, text):
            result.add(label)
    return result


def inheritance_class(mois: set[str]) -> str:
    if not mois:
        return "UNKNOWN"
    if mois == {"AD"}:
        return "AUTOSOMAL_DOMINANT"
    if mois == {"AR"}:
        return "AUTOSOMAL_RECESSIVE"
    if mois <= {"XLD", "XLR"}:
        return "X_LINKED"
    if mois == {"MT"}:
        return "MITOCHONDRIAL"
    return "MIXED_OR_MULTIPLE_MOI"


def parse_clingen_dosage(value) -> int | None:
    """Extract ClinGen dosage score while preserving special 30/40 codes."""
    if not known(value):
        return None
    text = str(value).upper()
    # Prefer explicit special codes when present.
    if re.search(r"(^|\D)40(\D|$)", text):
        return 40
    if re.search(r"(^|\D)30(\D|$)", text):
        return 30
    for score in (3, 2, 1, 0):
        if re.search(rf"(^|\D){score}(\D|$)", text):
            return score
    if "SUFFICIENT" in text:
        return 3
    if "EMERGING" in text:
        return 2
    if "LITTLE" in text:
        return 1
    if "UNLIKELY" in text:
        return 40
    return None


def extract_loeuf(row) -> float | None:
    available = set(row.index) if hasattr(row, "index") else set(row)
    for name in (
        "GNOMAD_LOEUF", "LOEUF", "LOEUF_score", "ANNOTSV_LOEUF",
    ):
        if name in available:
            value = number(row.get(name))
            if value is not None:
                return value
    return None


def inferred_effect_class(svtype: str, relationship: str) -> str:
    svtype = str(svtype or "").upper()
    relationship = str(relationship or "").upper()

    if relationship in CONTEXT_RELATIONSHIPS:
        return "INTERVAL_CONTEXT"
    if relationship in PROXIMAL_RELATIONSHIPS:
        return "PROXIMAL_CONTEXT"
    if relationship not in DIRECT_RELATIONSHIPS:
        return "UNRESOLVED"

    if svtype in {"DEL"}:
        return "LOSS_OR_LOF"
    if svtype == "DUP":
        # A whole-gene duplication is primarily a copy-gain event, whereas an
        # intragenic/partial duplication can disrupt transcript structure and
        # may behave as a LoF allele depending on orientation and breakpoint.
        if relationship in {
            "PARTIAL_GENE_OVERLAP",
            "BREAKPOINT_WITHIN_TRANSCRIPT",
        }:
            return "DISRUPTION_OR_LOF"
        return "COPY_GAIN"
    if svtype in {"INS", "INV", "BND", "TRA"}:
        return "DISRUPTION_OR_LOF"
    if svtype == "CNV":
        return "DOSAGE_CHANGE"
    return "DIRECT_OTHER"


def mechanism_inheritance_summary(row) -> dict:
    relationship = str(row.get("SV_GENE_RELATIONSHIP", ".") or ".").upper()
    svtype = str(row.get("SVTYPE", ".") or ".").upper()
    effect = inferred_effect_class(svtype, relationship)

    gene = str(
        row.get("GENES", row.get("GENE", row.get("ANNotsv_Gene", ".")))
    ).upper()
    chrom = str(row.get("CHROM", "") or "").removeprefix("chr").upper()

    mois = parse_moi(row.get("GENCC_MOI"), row.get("OMIM_INHERITANCE"))
    hi = parse_clingen_dosage(row.get("CLINGEN_HI"))
    ts = parse_clingen_dosage(row.get("CLINGEN_TS"))
    if hi == 30:
        mois.add("AR")

    moi_class = inheritance_class(mois)
    gt = str(row.get("ALLELE_GENOTYPE", "UNKNOWN") or "UNKNOWN").upper()

    if chrom in {"M", "MT"} or gene.startswith("MT-") or "MT" in mois:
        category = "MTDNA_SPECIALIZED_REVIEW"
        detail = "mtDNA/mitochondrial inheritance requires heteroplasmy and mtDNA-specific interpretation"
    elif effect == "INTERVAL_CONTEXT":
        category = "INTERVAL_CONTEXT_ONLY"
        detail = "gene is interval/inversion context without a direct transcript breakpoint"
    elif effect == "PROXIMAL_CONTEXT":
        category = "PROXIMAL_CONTEXT"
        detail = "breakpoint/insertion is proximal but not demonstrated to disrupt the transcript"
    elif effect in {"LOSS_OR_LOF", "DISRUPTION_OR_LOF"}:
        if hi == 40:
            category = "DOSAGE_MECHANISM_CONFLICT_REVIEW"
            detail = "ClinGen dosage sensitivity unlikely for haploinsufficiency"
        elif gt == "HOM_ALT" and "AR" in mois:
            category = "STRONG_DOSAGE_OR_BIALLELIC_COMPATIBILITY"
            detail = "biallelic SV genotype is compatible with an AR disease model; segregation still requires review"
        elif hi == 3:
            category = "STRONG_DOSAGE_OR_BIALLELIC_COMPATIBILITY"
            detail = "ClinGen HI=3 supports monoallelic loss sensitivity"
        elif hi == 2:
            category = "SUPPORTED_DISEASE_MECHANISM"
            detail = "ClinGen HI=2 provides emerging haploinsufficiency support"
        elif {"AD", "AR"}.issubset(mois):
            category = "MIXED_AD_AR_DISEASE_MODEL_REVIEW"
            detail = (
                "gene has both dominant and recessive disease models; without a "
                "disease-specific mechanism match this SV is not promoted as a "
                "simple dominant or recessive event"
            )
        elif "AD" in mois:
            if gt == "HET":
                category = "SUPPORTED_DISEASE_MECHANISM"
                detail = (
                    "heterozygous direct loss/disruption is compatible with a "
                    "reported dominant disease model; disease-specific molecular "
                    "mechanism and segregation still require review"
                )
            elif gt == "HOM_ALT":
                category = "AD_HOMOZYGOUS_ALT_REVIEW"
                detail = (
                    "gene has a dominant disease model but the SV genotype is "
                    "homozygous alternate; review disease mechanism, dosage, "
                    "viability and caller genotype before prioritizing"
                )
            else:
                category = "AD_LOF_GENOTYPE_UNRESOLVED"
                detail = (
                    "direct loss/disruption is compatible with a reported dominant "
                    "disease model, but the patient SV genotype is unresolved"
                )
        elif "AR" in mois:
            category = "DIRECT_EFFECT_RECESSIVE_SECOND_ALLELE_REQUIRED"
            detail = (
                "direct SV effect in an AR gene; a second pathogenic allele or "
                "biallelic SV state is required"
            )
        elif mois & {"XLD", "XLR"}:
            category = "SEX_LINKED_REVIEW"
            detail = "X-linked disease model requires sex/ploidy and locus-specific review"
        else:
            category = "DIRECT_EFFECT_MOI_UNKNOWN"
            detail = "direct structural effect but inheritance/mechanism is not established"
    elif effect == "COPY_GAIN":
        if ts == 40:
            category = "DOSAGE_MECHANISM_CONFLICT_REVIEW"
            detail = "ClinGen dosage sensitivity unlikely for triplosensitivity"
        elif ts == 3:
            category = "STRONG_DOSAGE_OR_BIALLELIC_COMPATIBILITY"
            detail = "ClinGen TS=3 supports copy-gain sensitivity"
        elif ts == 2:
            category = "SUPPORTED_DISEASE_MECHANISM"
            detail = "ClinGen TS=2 provides emerging triplosensitivity support"
        else:
            category = "DIRECT_COPY_GAIN_WITHOUT_TS_SUPPORT"
            detail = "direct copy gain; dominance alone does not establish triplosensitivity"
    else:
        category = "UNRESOLVED"
        detail = "SV-gene mechanism could not be resolved"

    return {
        "effect_class": effect,
        "moi_set": ";".join(sorted(mois)) if mois else ".",
        "inheritance_class": moi_class,
        "clingen_hi_score": hi if hi is not None else ".",
        "clingen_ts_score": ts if ts is not None else ".",
        "category": category,
        "priority": MECHANISM_PRIORITY[category],
        "detail": detail,
    }


def parse_read_support(value) -> float | None:
    if not known(value):
        return None
    numbers = []
    for token in re.split(r"[;|]", str(value)):
        if ":" in token:
            token = token.rsplit(":", 1)[-1]
        val = number(token)
        if val is not None:
            numbers.append(val)
    return max(numbers) if numbers else None


def technical_summary(row) -> dict:
    callers = number(row.get("CALLER_COUNT"))
    if callers is None:
        callers = number(row.get("SUPP")) or 0.0
    read_support = parse_read_support(row.get("CALLER_READ_SUPPORT"))
    flags = str(row.get("CALLER_EVIDENCE_FLAGS", "") or "").upper()
    match = str(row.get("CALLER_EVIDENCE_MATCH", "") or "").upper()

    review_tokens = (
        "RESCUED_COV_VAR", "LOW_GQ", "IMPRECISE", "BLACKLIST_REGION",
        "CALLER_RECORD_FAILS_CURRENT_FILTER",
    )
    flagged = "AMBIGUOUS" in match or any(t in flags for t in review_tokens)

    if flagged:
        tier = "REVIEW"
    elif callers >= 2 and read_support is not None and read_support >= 5:
        tier = "STRONG"
    elif callers >= 2 or (read_support is not None and read_support >= 5):
        tier = "MODERATE"
    elif read_support is not None and read_support >= 2:
        tier = "SUPPORTING"
    else:
        tier = "REVIEW"

    return {
        "tier": tier,
        "priority": TECHNICAL_PRIORITY[tier],
        "caller_count": callers,
        "max_read_support": read_support if read_support is not None else ".",
        "review": "YES" if flagged else "NO",
    }


def population_summary(
    row,
    rare_af: float = 0.001,
    max_af: float = 0.01,
) -> dict:
    """Use the maximum explicit AF across needLR and exact gnomAD-SV.

    The maximum is conservative for rare-disease prioritization: one common
    population source is enough to trigger review. AnnotSV benign-region AFmax
    is not mixed into this exact/provisional event AF because it can describe
    an overlapping but non-equivalent allele.
    """
    observations, notes = population_observations(row)
    source_names = {"GNOMAD_SV_AF": "gnomAD-SV_exact",
                    "NEEDLR_AF": "needLR_provisional"}
    values = [(source_names[column], af) for column, af in observations]

    if not values:
        return {
            "tier": "UNKNOWN",
            "priority": POPULATION_PRIORITY["UNKNOWN"],
            "max_af": ".",
            "min_af": ".",
            "sources": ".",
            "conflict": "NO",
        }

    afs = [v for _, v in values]
    maximum = max(afs)
    minimum = min(afs)
    conflict = minimum <= rare_af and maximum > max_af

    if maximum > max_af:
        tier = "TOO_COMMON_MAX_AF_GT_0.01"
    elif maximum <= rare_af:
        tier = "VERY_RARE_MAX_AF_LE_0.001"
    else:
        tier = "LOW_FREQUENCY_MAX_AF_0.001_TO_0.01"

    return {
        "tier": tier,
        "priority": POPULATION_PRIORITY[tier],
        "max_af": maximum,
        "min_af": minimum,
        "sources": ";".join(sorted({source for source, _ in values})),
        "conflict": "YES" if conflict else "NO",
    }


