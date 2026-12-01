"""Shared conservative parsers; no database absence or allele identity inferred."""
import math
import re
from pathlib import Path

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}
# These are genePred CDS completeness labels, not human gene symbols. Do not
# reject UNK: unlike these two labels, UNK is also a real human gene symbol.
INVALID_GENE_LABELS = {"CMPL", "INCMPL"}


def hon_hpo_seed_path(config, repo_root):
    """Use one HON seed file for ranking, the HPO reference and Exomiser.

    hon_hpo_seed_terms is the visible setting in both configs.
    discovery_hpo_file remains an alias for older configs. Conflicting paths
    are rejected so different stages cannot silently use different profiles.
    """
    paths = {}
    for key in ["hon_hpo_seed_terms", "discovery_hpo_file"]:
        raw = config.get(key)
        if raw is None:
            continue
        if not isinstance(raw, str) or not raw.strip():
            raise ValueError(f"{key} must be a nonempty path to an HPO seed TSV.")
        paths[key] = Path(raw).expanduser().resolve()
    if len(set(paths.values())) > 1:
        raise ValueError("hon_hpo_seed_terms and the older discovery_hpo_file point to different files. Keep one setting: hon_hpo_seed_terms.")
    default = Path(repo_root) / "reference" / "hon_hpo_seed_terms.tsv"
    return str(next(iter(paths.values()), default.resolve()))


def gene_symbols(value):
    return sorted({x.strip().upper() for x in re.split(r"[,;/|]", str(value or ""))
                   if x.strip().upper() not in MISSING | INVALID_GENE_LABELS})


def invalid_gene_labels(value):
    return sorted({x.strip().upper() for x in re.split(r"[,;/|]", str(value or ""))
                   if x.strip().upper() in INVALID_GENE_LABELS})


def sv_length(row):
    """Return signed length and its source; a breakend has no interval length.

    Keep a reported SVLEN. If absent, use literal alleles for DEL/INS, then
    END-POS for interval variants. An insertion's END does not give its length.
    """
    kind = str(row.get("SVTYPE", "")).upper()
    if kind in {"BND", "TRA"}:
        return ".", "NOT_APPLICABLE_BREAKEND"
    reported = number(row.get("SVLEN"))
    if reported is not None and reported.is_integer():
        return str(int(reported)), "INFO_SVLEN"
    ref, alt = str(row.get("REF", "")), str(row.get("ALT", ""))
    if kind in {"DEL", "INS"} and re.fullmatch(r"[ACGTNacgtn]+", ref) and re.fullmatch(r"[ACGTNacgtn]+", alt):
        delta = len(alt) - len(ref)
        if (kind == "DEL" and delta < 0) or (kind == "INS" and delta > 0):
            return str(delta), "REF_ALT_LENGTH"
    start, end = number(row.get("START", row.get("POS"))), number(row.get("END"))
    if kind in {"DEL", "DUP", "INV", "CNV"} and start is not None and end is not None and end > start:
        length = int(end - start)
        return str(-length if kind == "DEL" else length), "END_MINUS_POS"
    return ".", "UNKNOWN"
AF_FIELDS = (
    "Allele_Freq_ALL_Control", "Pop_Freq_ALL", "Allele_Freq_ALL",
    "AlleleFreqAll", "AF_ALL", "AF", "MAX_AF", "AF_MAX", "SV_AF",
    "AF_1KGP", "1KGP_AF",
)


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (ValueError, TypeError):
        return None


def population_frequency(row):
    """Return (value, original field, status), with frequency units 0..1.

    A present but invalid higher-priority value is not silently replaced with a
    different population. Missing cells may fall through to a lower-priority field.
    """
    names = {k.lower(): k for k in row}
    for alias in AF_FIELDS:
        key = names.get(alias.lower())
        if key is None or str(row[key]).strip().upper() in MISSING:
            continue
        value = number(row[key])
        if value is None or not 0 <= value <= 1:
            return ".", key, "INVALID_FREQUENCY"
        return str(value), key, "REPORTED"
    return ".", ".", "UNKNOWN"


def breakend(row):
    """Read both endpoints and orientation. Unknown orientation stays unknown.

    Bracket orientation is encoded as local/remote retained-side signs. DELLY
    CT 3to5 corresponds to +-. Only matching representations are accepted.
    """
    chrom = str(row.get("CHROM", "."))
    pos = number(row.get("START", row.get("POS")))
    alt = str(row.get("ALT", "."))
    match = re.search(r"([\[\]])([^\[\]]+):(\d+)[\[\]]", alt)
    if match:
        chrom2, pos2 = match.group(2), int(match.group(3))
        orientation = ("-" if alt.startswith(("[", "]")) else "+") + (
            "+" if match.group(1) == "]" else "-"
        )
    else:
        chrom2 = str(row.get("CHR2", row.get("INFO_CHR2", ".")))
        pos2 = number(row.get("POS2"))
        if pos2 is None:
            pos2 = number(row.get("END"))
        orientation = str(row.get("BND_ORIENTATION", row.get("CALLER_STRANDS", row.get("INFO_CT", "."))))
        orientation = {"3to5": "+-", "5to3": "-+", "3to3": "++", "5to5": "--"}.get(orientation, orientation)
        if orientation not in {"++", "+-", "-+", "--"}:
            orientation = "."
    return chrom, pos, chrom2, pos2, orientation


def same_breakend(a, b, tolerance=500):
    a1, p1, a2, p2, ao = breakend(a)
    b1, q1, b2, q2, bo = breakend(b)
    if None in (p1, p2, q1, q2) or "." in (a2, b2, ao, bo):
        return None
    if a1 == b1 and a2 == b2 and ao == bo:
        distances = abs(p1-q1), abs(p2-q2)
    elif a1 == b2 and a2 == b1 and ao == bo[::-1]:
        distances = abs(p1-q2), abs(p2-q1)
    else:
        return None
    return sum(distances) if max(distances) <= tolerance else None


# Remove custom scores, not native database scores or biological evidence.
OLD_COLUMNS = {
    "CANDIDATE_CLASS", "DIAGNOSTIC_FOCUS", "CLINICAL_REVIEW_GROUP",
    "CLINICAL_HON_RELEVANCE", "CLINICAL_HON_QUERY_SCOPE",
    "CLINICAL_HON_QUERY_SIMILARITY", "CLINICAL_RANKING_METHOD",
    "PHENOTYPE_SCORE", "SV_EVIDENCE_SCORE", "INTEGRATED_DISCOVERY_SCORE",
    "GENE_DISEASE_EVIDENCE_SCORE", "GENE_DISEASE_EVIDENCE_RAW_SCORE",
    "GENE_DISEASE_HON_CONTEXT_FACTOR", "GENE_DISEASE_CONTEXT_SCOPE",
    "ALLELE_RESEARCH_SCORE", "ALLELE_RESEARCH_RANK", "ALLELE_SCORE_MAXIMUM",
    "GENE_RELEVANCE_SCORE", "HON_CONTEXT_SCORE", "INHERITANCE_MECHANISM_PRIORITY",
}
OLD_PREFIXES = (
    "GENE_RELEVANCE_", "FINAL_GENE_RELEVANCE_", "HON_SEMANTIC_",
    "HON_CORE_SEMANTIC_", "HON_MITO_SYNDROMIC_CONTEXT_SIMILARITY_",
    "HPO_QUERY_", "HPO_SEMANTIC_", "EVENT_GENE_RELEVANCE_",
    "EVENT_RANK", "FINAL_EVENT_RANK", "BEST_EVENT_FINAL_RANK",
    "GENE_RANK", "FINAL_GENE_RANK", "MITO_RANK", "MITO_FINAL_RANK",
    "CLINICAL_REVIEW_RANK", "DIAGNOSTIC_REVIEW_RANK", "EVENT_RANKING_",
    "GENOMISER_", "CUSTOM_", "HPO_BMA_", "FINAL_PHENOTYPE_RANKING_",
    "CLINICAL_HON_", "GENE_DISEASE_SCORE", "PHENOTYPE_RELEVANCE_SCORE",
)
def clean_evidence(row):
    return {key: val for key, val in row.items()
            if key not in OLD_COLUMNS and not key.startswith(OLD_PREFIXES)
            and not key.endswith("_JSON")
            and not (key.startswith("ALLELE_") and key.endswith("_POINTS"))}


