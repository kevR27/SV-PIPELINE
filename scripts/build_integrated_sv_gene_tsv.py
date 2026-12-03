#!/usr/bin/env python3
"""Build the final per-patient SV/gene evidence table.

Source-of-truth hierarchy
-------------------------
1. Merged master VCF (Jasmine or SURVIVOR): one row-defining SV universe; no SV is removed because
   another annotation tool cannot evaluate it.
2. AnnotSV: functional/gene annotation of that same master VCF.
3. Merge caller-support summary: exact join by the merged SV_ID.
4. Filtered per-caller evidence: linked through merged IDLIST when available,
   with conservative coordinate/type fallback only for evidence display.
5. needLR: optional supplementary ONT population-frequency evidence. needLR is run on a
   Sniffles2-v2.6.2-compatible query, so its rows are matched back to the master
   SV by SV type and coordinates; they are never joined merely because the same
   gene is present.
   Long-read workflows may provide it; short-read workflows intentionally do
   not.  When no needLR table is supplied, the common output schema is retained
   and NEEDLR_STATUS is set to NOT_APPLICABLE_SRS.
6. Monarch/ranking: gene-level phenotype evidence.

One output row is written per (master SV, overlapping gene).  BNDs and SVs
>=10 Mb remain in the table and are explicitly labelled as not evaluable by
needLR rather than being silently lost.
"""

from __future__ import annotations

import argparse
from filter_sv_evidence import load_blacklist, blacklist_status
import csv
import gzip
import json
import math
import os
import re
import sys
import tempfile
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path
from sv_evidence_common import breakend, same_breakend, population_frequency, gene_symbols, invalid_gene_labels
from audit_annotsv_evidence import DATABASES, FIELDS as SOURCE_FIELDS, evidence_availability, load_audit
from annotsv_reconciliation import read_skip_log, record_evidence

try:
    csv.field_size_limit(sys.maxsize)
except OverflowError:
    csv.field_size_limit(2**31 - 1)

MISSING = "."
NEEDLR_MAX_SIZE = 10_000_000
SPATIAL_BIN_SIZE = 1_000_000


def open_text(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def parse_info(raw: str) -> dict[str, str]:
    info: dict[str, str] = {}
    if not raw or raw == MISSING:
        return info
    for item in raw.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = "True"
    return info


def first(row: dict, names: list[str]) -> str:
    for name in names:
        value = row.get(name, MISSING)
        if value not in ("", MISSING, None):
            return str(value)
    lower = {str(k).lower(): v for k, v in row.items()}
    for name in names:
        value = lower.get(name.lower(), MISSING)
        if value not in ("", MISSING, None):
            return str(value)
    return MISSING


def as_int(value):
    if value in (None, "", MISSING):
        return None
    try:
        return int(float(str(value).replace(",", "")))
    except (TypeError, ValueError):
        return None


def as_float(value):
    if value in (None, "", MISSING):
        return None
    try:
        return float(str(value))
    except (TypeError, ValueError):
        return None


def normalize_svtype(value: str) -> str:
    x = str(value or MISSING).upper()
    if "BND" in x or x == "TRA":
        return "BND"
    for svtype in ("DEL", "DUP", "INS", "INV", "CNV"):
        if svtype in x:
            return svtype
    return x


ACMG_CLASS_LABELS = {
    1: "BENIGN",
    2: "LIKELY_BENIGN",
    3: "VUS",
    4: "LIKELY_PATHOGENIC",
    5: "PATHOGENIC",
}


def acmg_class_label(value) -> str:
    """Normalize AnnotSV ACMG class while retaining the original value separately."""
    if value in (None, "", MISSING):
        return MISSING

    raw = str(value).strip()
    match = re.search(r"(?:class\s*)?([1-5])(?:\.0)?$", raw, re.IGNORECASE)
    if match:
        return ACMG_CLASS_LABELS[int(match.group(1))]

    upper = raw.upper().replace(" ", "_").replace("-", "_")
    aliases = {
        "BENIGN": "BENIGN",
        "LIKELY_BENIGN": "LIKELY_BENIGN",
        "VARIANT_OF_UNKNOWN_SIGNIFICANCE": "VUS",
        "VARIANT_OF_UNCERTAIN_SIGNIFICANCE": "VUS",
        "VUS": "VUS",
        "LIKELY_PATHOGENIC": "LIKELY_PATHOGENIC",
        "PATHOGENIC": "PATHOGENIC",
    }
    return aliases.get(upper, raw)


def dosage_score_label(value) -> str:
    """Translate ClinGen HI/TS score to a readable evidence term."""
    if value in (None, "", MISSING):
        return "NOT_AVAILABLE"

    raw = str(value).strip().split(";")[0].split("|")[0].strip()
    try:
        score = int(float(raw))
    except ValueError:
        return f"UNPARSED_{raw}"

    return {
        3: "SUFFICIENT_EVIDENCE",
        2: "EMERGING_EVIDENCE",
        1: "LITTLE_EVIDENCE",
        0: "NO_EVIDENCE",
        40: "DOSAGE_SENSITIVITY_UNLIKELY",
        30: "AUTOSOMAL_RECESSIVE_GENE",
        -1: "NOT_EVALUATED",
    }.get(score, f"SCORE_{score}")


def dosage_relevance(svtype: str, hi_value, ts_value) -> str:
    """Choose the ClinGen dosage mechanism that matches the SV direction."""
    svtype = normalize_svtype(svtype)
    if svtype == "DEL":
        return "HI_" + dosage_score_label(hi_value)
    if svtype == "DUP":
        return "TS_" + dosage_score_label(ts_value)
    if svtype == "CNV":
        return "NOT_APPLICABLE_CNV_DIRECTION_UNKNOWN"
    return "NOT_APPLICABLE_NON_CNV"


def sv_database_evidence(ann_row: dict, svtype: str) -> dict[str, str]:
    """Expose AnnotSV's SV-oriented benign/pathogenic database overlaps.

    AnnotSV stores separate annotation fields for loss, gain, insertion and
    inversion events. These values can contain evidence from resources such as
    ClinVar/dbVar/ClinGen on the pathogenic side and gnomAD/DGV/1000G/ClinVar
    on the benign/common side, depending on the installed AnnotSV annotation
    release. They are overlap evidence, not exact-equivalence claims.
    """
    svtype = normalize_svtype(svtype)

    if svtype == "DEL":
        key = "loss"
        scope = "LOSS"
    elif svtype == "DUP":
        key = "gain"
        scope = "GAIN"
    elif svtype == "INS":
        key = "ins"
        scope = "INSERTION"
    elif svtype == "INV":
        key = "inv"
        scope = "INVERSION"
    else:
        return {
            "scope": "NO_DEDICATED_ANNOTSV_SV_DATABASE_FIELDS",
            "pathogenic_source": MISSING,
            "pathogenic_coord": MISSING,
            "pathogenic_phenotype": MISSING,
            "pathogenic_hpo": MISSING,
            "benign_source": MISSING,
            "benign_coord": MISSING,
            "benign_afmax": MISSING,
        }

    return {
        "scope": scope,
        "pathogenic_source": first(ann_row, [f"P_{key}_source"]),
        "pathogenic_coord": first(ann_row, [f"P_{key}_coord"]),
        "pathogenic_phenotype": first(ann_row, [f"P_{key}_phen"]),
        "pathogenic_hpo": first(ann_row, [f"P_{key}_hpo"]),
        "benign_source": first(ann_row, [f"B_{key}_source"]),
        "benign_coord": first(ann_row, [f"B_{key}_coord"]),
        "benign_afmax": first(ann_row, [f"B_{key}_AFmax"]),
    }


def source_overlap_flag(
    pathogenic_source: str,
    benign_source: str,
    database: str,
    *,
    scope: str,
) -> str:
    """Report source mentions, without interpreting missing data as a negative.

    YES: database mentioned in at least one source field.
    NOT_REPORTED: source text exists, but this database is not mentioned.
    UNKNOWN: both source fields are missing; absence of overlap and unavailable
        annotations cannot be distinguished from these fields alone.
    NOT_APPLICABLE: this integration has no dedicated mapping for the SV type.
    These flags do not establish database availability or variant pathogenicity.
    """
    if scope == "NO_DEDICATED_ANNOTSV_SV_DATABASE_FIELDS":
        return "NOT_APPLICABLE"
    missing_tokens = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}
    sources = [
        str(value).strip().upper()
        for value in (pathogenic_source, benign_source)
        if value is not None and str(value).strip().upper() not in missing_tokens
    ]
    if not sources:
        return "UNKNOWN"
    combined = ";".join(sources)
    patterns = {
        "CLINVAR": ("CLINVAR", "CLN"),
        "DBVAR": ("DBVAR",),
        "GNOMAD": ("GNOMAD",),
        "DGV": ("DGV",),
        "1000G": ("1000G", "1000 GENOMES", "1000GENOMES"),
        "CLINGEN": ("CLINGEN", "HI3", "TS3", "HI40", "TS40"),
    }
    return "YES" if any(token in combined for token in patterns[database]) else "NOT_REPORTED"


def split_values(value) -> list[str]:
    if value in (None, "", MISSING):
        return []
    return [x.strip() for x in re.split(r"[,;|]", str(value)) if x.strip()]


def split_genes(value) -> list[str]:
    return gene_symbols(value)


def read_tsv(path: str | None) -> list[dict]:
    if not path:
        return []
    with open_text(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_panel(path: str | None) -> set[str]:
    if not path:
        return set()
    with open_text(path) as fh:
        return {
            line.strip().upper()
            for line in fh
            if line.strip() and not line.startswith("#")
        }


def read_vcf(path: str):
    rows: list[dict] = []
    info_keys: OrderedDict[str, None] = OrderedDict()
    with open_text(path) as fh:
        for line_number, line in enumerate(fh, 1):
            if line.startswith("##INFO=<"):
                match = re.search(r"ID=([^,>]+)", line)
                if match:
                    info_keys.setdefault(match.group(1), None)
                continue
            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed VCF record: {line.rstrip()}")
            chrom, pos, sv_id, ref, alt, qual, filt, info_raw = fields[:8]
            info = parse_info(info_raw)
            for key in info:
                info_keys.setdefault(key, None)

            svtype = normalize_svtype(first(info, ["SVTYPE"]))
            if svtype == MISSING:
                if "[" in alt or "]" in alt:
                    svtype = "BND"
                elif alt.startswith("<") and alt.endswith(">"):
                    svtype = normalize_svtype(alt[1:-1])

            end = first(info, ["END"])
            if svtype == "BND":
                # Keep second-breakpoint fields separately; END is not treated
                # as an interval endpoint for BND matching.
                end = first(info, ["POS2", "END"])

            row = OrderedDict(
                [
                    ("SV_ID", sv_id),
                    ("CHROM", chrom),
                    ("START", pos),
                    ("END", end),
                    ("CHR2", first(info, ["CHR2"])),
                    ("POS2", first(info, ["POS2"])),
                    ("SVTYPE", svtype),
                    ("SVLEN", first(info, ["SVLEN"])),
                    ("QUAL", qual),
                    ("FILTER", filt),
                    ("REF", ref),
                    ("ALT", alt),
                    ("INFO_RAW", info_raw),
                ]
            )
            for key, value in info.items():
                clean = re.sub(r"[^A-Za-z0-9_.-]+", "_", key)
                row[f"INFO_{clean}"] = value
            if svtype == "BND":
                _, _, chr2, pos2, orientation = breakend(row)
                row.update(CHR2=chr2, POS2=str(int(pos2)) if pos2 is not None else MISSING,
                           END=str(int(pos2)) if pos2 is not None else MISSING, BND_ORIENTATION=orientation)
            # SURVIVOR writes one FORMAT column per input caller, not one
            # independent patient. Link only supporting caller records by ID.
            if first(info, ["SVMETHOD"]).upper().startswith("SURVIVOR") and len(fields) > 9:
                fmt = fields[8].split(":")
                vector = first(info, ["SUPP_VEC"])
                if "ID" in fmt and re.fullmatch(r"[01]+", vector) and len(vector) == len(fields[9:]):
                    idx = fmt.index("ID")
                    row["_SURVIVOR_IDS"] = [
                        (i, ident) for i, (bit, field) in enumerate(zip(vector, fields[9:]))
                        if bit == "1"
                        for ident in ([field.split(":")[idx]] if len(field.split(":")) > idx else ["."])
                    ]
            row["_VCF_LINE"] = line_number
            rows.append(row)
    ids = [r["SV_ID"] for r in rows]
    if any(x in {"", MISSING} for x in ids) or len(set(ids)) != len(ids):
        raise ValueError("Master VCF requires unique nonmissing SV IDs")
    return rows, info_keys


def coord_tuple_from_annotsv(row: dict):
    chrom = first(row, ["SV_chrom", "CHROM", "Chr", "chrom"])
    start = as_int(first(row, ["SV_start", "START", "Start", "POS"]))
    end = as_int(first(row, ["SV_end", "END", "End"]))
    svtype = normalize_svtype(first(row, ["SV_type", "SVTYPE", "Type"]))
    if chrom == MISSING or start is None:
        return None
    return chrom, start, end, svtype


def master_coordinate(sv):
    return (sv["CHROM"], as_int(sv["START"]), as_int(sv["END"]),
            normalize_svtype(sv["SVTYPE"]))


def build_annotsv_indexes(rows: list[dict]):
    """Index original VCF IDs and only ID-less records by coordinate."""
    by_id, by_coord = defaultdict(list), defaultdict(list)
    for row in rows:
        sv_id = first(row, ["SV_ID", "ID"])
        if sv_id != MISSING:
            by_id[sv_id].append(row)
        else:
            coord = coord_tuple_from_annotsv(row)
            if coord is not None:
                by_coord[coord].append(row)
    return by_id, by_coord


def annotsv_matches_for_sv(sv, by_id, by_coord, coordinate_counts):
    exact = by_id.get(sv["SV_ID"], [])
    if exact:
        return exact, "EXACT_VCF_ID"
    key = master_coordinate(sv)
    if key[3] == "BND":
        return [], "NO_SAFE_BREAKEND_MATCH"
    candidates = by_coord.get(key, [])
    if not candidates:
        return [], "NO_MATCH"
    native_ids = {first(r, ["AnnotSV_ID", "AnnotSV ID"]) for r in candidates}
    if coordinate_counts[key] != 1 or len(native_ids) != 1 or MISSING in native_ids:
        return [], "AMBIGUOUS_COORDINATE"
    return candidates, "UNIQUE_COORDINATE"


def genes_from_annot(row: dict) -> list[str]:
    genes: list[str] = []
    for column in [
        "Gene_name",
        "Gene",
        "GENE",
        "Genes",
        "gene",
        "SYMBOL",
        "AnnotSV_Gene",
    ]:
        genes.extend(split_genes(first(row, [column])))
    return sorted(set(genes))


def load_ranking(rows: list[dict]) -> dict[str, dict]:
    index: dict[str, dict] = {}
    for row in rows:
        gene = first(row, ["gene", "Gene", "GENE", "SYMBOL"])
        if gene != MISSING:
            index[gene.upper()] = row
    return index


def load_vep_summary(rows: list[dict]):
    by_key: dict[tuple[str, str], dict] = {}
    event_ids: set[str] = set()
    for row in rows:
        sv_id = first(row, ["SV_ID", "ID"])
        gene = first(row, ["GENE", "Gene", "SYMBOL"])
        if sv_id == MISSING or gene == MISSING:
            continue
        key = (sv_id, gene.upper())
        if key in by_key:
            raise ValueError(f"Duplicate VEP summary row for {key}")
        by_key[key] = row
        event_ids.add(sv_id)
    return by_key, event_ids


def load_caller_summary(rows: list[dict]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for row in rows:
        sv_id = first(row, ["SV_ID", "ID"])
        if sv_id != MISSING:
            out[sv_id] = row
    return out


def load_caller_evidence(paths: list[str], jasmine_prefixes=False):
    by_id = defaultdict(list)
    rows: list[dict] = []
    for input_index, path in enumerate(paths):
        for row in read_tsv(path):
            rows.append(row)
            sv_id = first(row, ["SV_ID", "ID"])
            if sv_id != MISSING:
                by_id[sv_id].append(row)
                by_id[(input_index, sv_id)].append(row)
                if jasmine_prefixes:
                    by_id[f"{input_index}_{sv_id}"].append(row)
    return by_id, build_spatial_index(rows)


def interval_overlap(a_start, a_end, b_start, b_end):
    if None in (a_start, a_end, b_start, b_end):
        return 0.0
    alo, ahi = sorted((a_start, a_end))
    blo, bhi = sorted((b_start, b_end))
    overlap = max(0, min(ahi, bhi) - max(alo, blo) + 1)
    if overlap <= 0:
        return 0.0
    alen = max(1, ahi - alo + 1)
    blen = max(1, bhi - blo + 1)
    return min(overlap / alen, overlap / blen)


def candidate_coordinates(row: dict):
    start = as_int(first(row, ["START", "Start_Pos", "SV_start", "POS"]))
    end = as_int(first(row, ["END", "End_Pos", "SV_end"]))
    svlen_raw = as_int(first(row, ["SVLEN", "SV_Length", "SV_length"]))
    if start is None:
        return None, None, 0
    span = abs((end - start) if end is not None else 0)
    svlen = abs(svlen_raw) if svlen_raw is not None else span
    return start, end, svlen


def build_spatial_index(rows: list[dict]):
    bins: dict[tuple[str, str], dict[int, list[dict]]] = defaultdict(
        lambda: defaultdict(list)
    )
    max_len: dict[tuple[str, str], int] = defaultdict(int)

    for row in rows:
        chrom = first(row, ["CHROM", "Chr", "chrom", "chromosome"])
        svtype = normalize_svtype(
            first(row, ["SVTYPE", "SV_Type", "SV_type", "Type"])
        )
        start, end, svlen = candidate_coordinates(row)
        if chrom == MISSING or svtype == MISSING or start is None:
            continue

        key = (chrom, svtype)
        max_len[key] = max(max_len[key], svlen)

        if svtype in {"INS", "BND"} or end is None:
            lo = hi = start
        else:
            lo, hi = sorted((start, end))

        first_bin = max(0, lo // SPATIAL_BIN_SIZE)
        last_bin = max(0, hi // SPATIAL_BIN_SIZE)
        for bin_id in range(first_bin, last_bin + 1):
            bins[key][bin_id].append(row)

    return {"bins": bins, "max_len": max_len}


def spatial_candidates_for_sv(sv: dict, spatial_index) -> list[dict]:
    svtype = normalize_svtype(sv["SVTYPE"])
    key = (sv["CHROM"], svtype)
    key_bins = spatial_index["bins"].get(key)
    if not key_bins:
        return []

    start = as_int(sv.get("START"))
    end = as_int(sv.get("END"))
    if start is None:
        return []

    svlen = abs(
        as_int(sv.get("SVLEN"))
        or ((end - start) if end is not None else 0)
    )
    max_candidate_len = spatial_index["max_len"].get(key, 0)

    # evidence_match_score uses 20% of the larger SV length as breakpoint
    # tolerance.  Use the largest candidate length in this chromosome/type
    # bucket so the positional prefilter cannot exclude a valid match.
    padding = max(500, int(0.20 * max(svlen, max_candidate_len, 1)))

    if svtype == "BND":
        padding = 500
    if svtype in {"INS", "BND"} or end is None:
        lo = max(0, start - padding)
        hi = start + padding
    else:
        left, right = sorted((start, end))
        lo = max(0, left - padding)
        hi = right + padding

    seen: set[int] = set()
    candidates: list[dict] = []
    first_bin = lo // SPATIAL_BIN_SIZE
    last_bin = hi // SPATIAL_BIN_SIZE

    for bin_id in range(first_bin, last_bin + 1):
        for row in key_bins.get(bin_id, []):
            row_id = id(row)
            if row_id in seen:
                continue
            seen.add(row_id)
            candidates.append(row)

    return candidates


def evidence_match_score(sv: dict, row: dict):
    start1 = as_int(sv.get("START"))
    end1 = as_int(sv.get("END"))
    start2 = as_int(first(row, ["START", "Start_Pos", "SV_start", "POS"]))
    end2 = as_int(first(row, ["END", "End_Pos", "SV_end"]))
    svtype = normalize_svtype(sv.get("SVTYPE", MISSING))
    if start1 is None or start2 is None:
        return None

    len1 = abs(as_int(sv.get("SVLEN")) or ((end1 - start1) if end1 is not None else 0))
    len2_raw = as_int(first(row, ["SVLEN", "SV_Length", "SV_length"]))
    len2 = abs(len2_raw or ((end2 - start2) if end2 is not None else 0))
    tolerance = max(500, int(0.20 * max(len1, len2, 1)))

    if svtype == "INS":
        dist = abs(start1 - start2)
        if dist > tolerance:
            return None
        if len1 and len2 and min(len1, len2) / max(len1, len2) < 0.5:
            return None
        return float(dist)

    if svtype == "BND":
        return same_breakend(sv, row, tolerance=500)

    if end1 is None or end2 is None:
        dist = abs(start1 - start2)
        return float(dist) if dist <= tolerance else None

    reciprocal = interval_overlap(start1, end1, start2, end2)
    bp_dist = abs(start1 - start2) + abs(end1 - end2)
    if reciprocal >= 0.5 or (
        abs(start1 - start2) <= tolerance and abs(end1 - end2) <= tolerance
    ):
        return float(bp_dist)
    return None


def caller_matches_for_sv(sv, by_id, spatial_index):
    survivor_ids = sv.get("_SURVIVOR_IDS", [])
    if survivor_ids:
        # The SRS Snakefile passes Manta then Delly, the same merge order.
        # Missing or ambiguous source IDs must not donate patient genotype.
        matches = [by_id.get((i, ident), []) for i, ident in survivor_ids]
        if all(len(group) == 1 for group in matches):
            return [group[0] for group in matches], "SURVIVOR_FORMAT_ID"
    ids = split_values(sv.get("INFO_IDLIST", MISSING))
    exact = [r for identifier in ids for r in by_id.get(identifier, [])]
    # Require every listed member to resolve uniquely, not just a subset.
    if exact and all(len(by_id.get(identifier, [])) == 1 for identifier in ids):
        return exact, "IDLIST"
    grouped = defaultdict(list)
    for row in spatial_candidates_for_sv(sv, spatial_index):
        score = evidence_match_score(sv, row)
        if score is not None:
            grouped[first(row, ["CALLER"])].append((score, row))
    matches = []
    ambiguous = False
    for caller, candidates in grouped.items():
        if caller == MISSING:
            continue
        if len(candidates) != 1:
            ambiguous = True
            continue
        matches.append(candidates[0][1])
    method = "AMBIGUOUS_COORDINATE" if ambiguous else ("COORDINATE_FALLBACK" if matches else "NO_MATCH")
    return matches, method


def caller_evidence_for_sv(sv, by_id, spatial_index):
    matches, method = caller_matches_for_sv(sv, by_id, spatial_index)
    details, flags = [], []
    for row in sorted(matches, key=lambda r: first(r, ["CALLER"])):
        caller = first(row, ["CALLER"])
        details.append(f"{caller}:{first(row, ['CALLER_SUPPORT'])}")
        flag = first(row, ["EVIDENCE_FLAGS"])
        if flag != MISSING:
            flags.append(f"{caller}:{flag}")
    return ";".join(details) or MISSING, ";".join(flags) or MISSING, method


def build_needlr_index(rows: list[dict]):
    return build_spatial_index(rows)


def match_needlr(sv: dict, needlr_index):
    svtype = normalize_svtype(sv["SVTYPE"])
    svlen = abs(as_int(sv["SVLEN"]) or 0)
    if svtype == "BND":
        return None, "NOT_EVALUABLE_BND", MISSING
    if svlen >= NEEDLR_MAX_SIZE:
        return None, "NOT_EVALUABLE_GE_10MB", MISSING

    candidates = spatial_candidates_for_sv(sv, needlr_index)
    scored = []
    for row in candidates:
        score = evidence_match_score(sv, row)
        if score is not None:
            scored.append((score, row))
    if not scored:
        return None, "NO_MATCH", MISSING
    if len(scored) > 1:
        return None, "AMBIGUOUS_MATCH", MISSING
    scored.sort(key=lambda x: x[0])
    best_score, best_row = scored[0]
    return best_row, "MATCHED", str(int(best_score))


def prepare_annotsv_gene_views(matches):
    full, specific, keys = [], defaultdict(list), set()
    for row in matches:
        keys.update(row)
        if first(row, ["Annotation_mode"]).lower() == "full":
            full.append(row)
        else:
            genes = genes_from_annot(row)
            if len(genes) == 1:
                specific[genes[0]].append(row)
    return full, specific, keys


def annotsv_row_for_gene(matches: list[dict], gene: str, prepared=None):
    """Only full rows supply event fields; exact single-gene rows supply gene fields.

    Preserve all transcript rows as JSON; a disagreement between transcript rows
    stays missing in the scalar view rather than selecting an arbitrary transcript.
    """
    full, by_gene, keys = prepared if prepared is not None else prepare_annotsv_gene_views(matches)
    specific = by_gene.get(gene, [])
    event_fields = {"ACMG_class", "ACMG class", "AnnotSV_ranking_score", "AnnotSV ranking score",
                    "AnnotSV_ranking_criteria", "AnnotSV ranking criteria"}
    def event(key):
        return key.startswith(("P_", "B_", "po_P_", "po_B_", "SV_")) or key in event_fields
    out = {}
    for key in keys:
        source = full if event(key) and full else specific
        values = sorted({str(r[key]) for r in source if r.get(key) not in (None, "", MISSING)})
        # Source mentions can be unioned within the same event without choosing
        # a gene/transcript or asserting coordinate/allele equivalence.
        out[key] = ";".join(values) if key in SOURCE_FIELDS and values else (values[0] if len(values) == 1 else MISSING)
    out["_GENE_ROWS"] = json.dumps(compact_records(specific, ASSESS_ANNOT_FIELDS), separators=(",", ":"))
    out["_GENE_STATUS"] = "GENE_SPECIFIC" if specific else "NO_GENE_SPECIFIC_ROW"
    # A large CNV's classification belongs to the event, not to every gene.
    # Retain the source and disagreement rather than borrowing a split-row class.
    out["_CLASSIFICATION_SOURCE"] = (
        "FULL_EVENT_ROW" if full else "GENE_ROW_FALLBACK_REVIEW" if specific else "NO_EVENT_CLASSIFICATION_RECORD"
    )
    classification_rows = full if full else specific
    out["_CLASSIFICATION_CONFLICT"] = "YES" if any(
        len({str(r[key]) for r in classification_rows
             if r.get(key) not in (None, "", MISSING)}) > 1
        for key in event_fields
    ) else "NO"
    return out


# Minimal per-gene and per-caller evidence needed by assess_sv_alleles.py.
# Full transcript/caller rows remain in the supplied AnnotSV and caller TSVs.
ASSESS_ANNOT_FIELDS = ("Gene_name", "Tx", "SV_chrom", "Tx_start", "Tx_end", "Overlapped_CDS_percent")
ASSESS_CALLER_FIELDS = (
    "CALLER", "CALLER_SUPPORT", "EVIDENCE_FLAGS", "EVIDENCE_STATUS",
    "EVIDENCE_FAIL_REASONS", "CALLER_GQ", "CALLER_DP", "CALLER_DP_SOURCE", "CALLER_GT",
    "CALLER_QUAL_STATUS", "CALLER_GQ_STATUS", "CALLER_DEPTH_STATUS", "CALLER_GT_STATUS", "CALLER_BLACKLIST_STATUS",
)


def compact_records(rows, fields):
    return [
        {key: row[key] for key in fields if row.get(key) not in (None, "", MISSING)}
        for row in rows
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description="Create integrated SV/gene evidence TSV")
    parser.add_argument("--vcf", required=True, help="Merged master SV VCF")
    parser.add_argument("--annotsv", required=True, help="Genome-wide AnnotSV TSV")
    parser.add_argument("--vep-summary", help="Per-SV/per-gene VEP transcript consequence summary")
    parser.add_argument("--annotsv-audit", help="Automatically generated AnnotSV availability JSON")
    parser.add_argument("--annotsv-unannotated", help="Skip log from the same, unchanged master VCF")
    parser.add_argument("--needlr", help="needLR RESULTS TSV")
    parser.add_argument("--sequencing-type", choices=["LRS", "SRS", "UNKNOWN"], default="UNKNOWN")
    parser.add_argument("--ranking", help="Genome-wide candidate ranking TSV")
    parser.add_argument("--panel", help="Candidate gene panel list")
    parser.add_argument("--caller-summary", help="Summary produced from the same merged VCF")
    parser.add_argument(
        "--caller-tsv",
        action="append",
        default=[],
        help="Filtered per-caller evidence TSV; repeat once per caller",
    )
    parser.add_argument("--jasmine-id-prefixes", action="store_true",
                        help="Resolve zero-based inputIndex_ID using --caller-tsv order, which must match the Jasmine file list")
    parser.add_argument("--output", required=True)
    parser.add_argument("--max-output-gb", type=float, default=10.0,
                        help="Maximum uncompressed integrated TSV size in GiB (default: 10).")
    parser.add_argument("--max-row-mb", type=float, default=8.0,
                        help="Maximum individual row size in MiB (default: 8).")
    parser.add_argument("--blacklist-bed", help="Reference-matched mask for every master event")
    parser.add_argument("--reference-fai", help="FASTA index for mask coordinate checks")
    args = parser.parse_args()
    if args.blacklist_bed and not args.reference_fai:
        parser.error("--blacklist-bed requires --reference-fai")
    mask = load_blacklist(args.blacklist_bed, args.reference_fai)
    if not (math.isfinite(args.max_output_gb) and args.max_output_gb > 0):
        parser.error("--max-output-gb must be positive and finite")
    if not (math.isfinite(args.max_row_mb) and args.max_row_mb > 0):
        parser.error("--max-row-mb must be positive and finite")
    max_output_bytes = int(args.max_output_gb * 1024**3)
    max_row_bytes = int(args.max_row_mb * 1024**2)
    estimated_output_bytes = 0
    seen_pairs = set()

    sv_rows, _ = read_vcf(args.vcf)
    annotsv_rows = read_tsv(args.annotsv)
    vep_summary_rows = read_tsv(args.vep_summary)
    vep_summary, vep_event_ids = load_vep_summary(vep_summary_rows)
    vep_genes_by_event = defaultdict(set)
    for sv_id, gene in vep_summary:
        if gene_symbols(gene) == [gene]:
            vep_genes_by_event[sv_id].add(gene)
    skip_notes = read_skip_log(args.annotsv_unannotated, sv_rows)
    availability_audit = load_audit(args.annotsv_audit, args.annotsv)
    needlr_enabled = bool(args.needlr)
    needlr_rows = read_tsv(args.needlr)
    ranking = load_ranking(read_tsv(args.ranking))
    panel = read_panel(args.panel)
    caller_summary = load_caller_summary(read_tsv(args.caller_summary))
    caller_by_id, caller_spatial_index = load_caller_evidence(args.caller_tsv, args.jasmine_id_prefixes)

    annotsv_by_id, annotsv_by_coord = build_annotsv_indexes(annotsv_rows)
    coordinate_counts = Counter(master_coordinate(sv) for sv in sv_rows)
    needlr_index = build_needlr_index(needlr_rows)

    output_rows: list[dict] = []
    annotsv_match_count = 0
    needlr_match_count = 0
    n_sv = len(sv_rows)

    print(
        f"[INFO] Spatial matching enabled: bin_size={SPATIAL_BIN_SIZE:,} bp, "
        f"master_SVs={n_sv}, needLR_rows={len(needlr_rows)}",
        file=sys.stderr,
    )

    for sv_number, sv in enumerate(sv_rows, start=1):
        if sv_number == 1 or sv_number % 1000 == 0 or sv_number == n_sv:
            print(
                f"[INFO] Processing master SV {sv_number}/{n_sv}",
                file=sys.stderr,
            )
        sv_id = sv["SV_ID"]
        ann_matches, ann_match_method = annotsv_matches_for_sv(
            sv, annotsv_by_id, annotsv_by_coord, coordinate_counts
        )
        if ann_matches:
            annotsv_match_count += 1

        annotsv_genes = {gene for match in ann_matches for gene in genes_from_annot(match)}
        vep_genes = vep_genes_by_event[sv_id]
        genes = sorted(annotsv_genes | vep_genes)
        unresolved_rows = [r for r in ann_matches if invalid_gene_labels(r.get("Gene_name"))
                           and first(r, ["Annotation_mode"]).lower() != "full"]
        invalid_labels = any(invalid_gene_labels(r.get("Gene_name")) for r in ann_matches)
        if invalid_labels:
            genes.append(MISSING)
        if not genes:
            genes = [MISSING]
        prepared_gene_views = prepare_annotsv_gene_views(ann_matches)
        record_info = record_evidence(sv, ann_matches, skip_notes, bool(args.annotsv_unannotated))
        unresolved_count = len(unresolved_rows)

        summary = caller_summary.get(sv_id, {})
        callers = first(summary, ["CALLERS"])
        caller_count = first(summary, ["CALLER_COUNT"])
        supp = first(summary, ["SUPP"])
        supp_vec = first(summary, ["SUPP_VEC"])
        support_class = first(summary, ["CALLER_SUPPORT_CLASS"])

        support_detail, evidence_flags, evidence_match_method = caller_evidence_for_sv(
            sv, caller_by_id, caller_spatial_index
        )
        caller_rows, _ = caller_matches_for_sv(sv, caller_by_id, caller_spatial_index)
        caller_json = json.dumps(compact_records(caller_rows, ASSESS_CALLER_FIELDS), separators=(",", ":"))
        quality_depth = " | ".join(
            f"{first(r, ['CALLER'])}: QUAL={first(r,['QUAL'])} ({first(r,['CALLER_QUAL_STATUS'])}); "
            f"GQ={first(r,['CALLER_GQ'])} ({first(r,['CALLER_GQ_STATUS'])}); "
            f"DP/evidence={first(r,['CALLER_DP'])} ({first(r,['CALLER_DP_SOURCE'])}, {first(r,['CALLER_DEPTH_STATUS'])}); "
            f"GT={first(r,['CALLER_GT'])} ({first(r,['CALLER_GT_STATUS'])}); mask={first(r,['CALLER_BLACKLIST_STATUS'])}"
            for r in caller_rows) or MISSING
        mask_summary = blacklist_status(mask, sv)
        sample_depths = {first(r, ["SAMPLE_AUTOSOMAL_MEAN_DEPTH"]) for r in caller_rows} - {MISSING}
        sample_depth = next(iter(sample_depths)) if len(sample_depths) == 1 else MISSING

        if needlr_enabled:
            needlr_row, needlr_status, needlr_distance = match_needlr(
                sv, needlr_index
            )
            if needlr_row:
                needlr_match_count += 1
            else:
                needlr_row = {}
        else:
            needlr_row = {}
            needlr_status = "NOT_APPLICABLE_SRS" if args.sequencing_type == "SRS" else "NOT_SUPPLIED"
            needlr_distance = MISSING

        for gene in genes:
            ann_row = annotsv_row_for_gene(ann_matches, gene, prepared_gene_views)
            ranking_row = ranking.get(gene, {}) if gene != MISSING else {}
            sv_db = sv_database_evidence(ann_row, sv["SVTYPE"])

            if args.vep_summary:
                vep_row = vep_summary.get((sv_id, gene.upper()), {}) if gene != MISSING else {}
                if vep_row:
                    vep_status = "GENE_TRANSCRIPT_MATCH"
                elif sv_id in vep_event_ids:
                    vep_status = "EVENT_MATCH_OTHER_GENE_OR_NO_SYMBOL"
                else:
                    vep_status = "NO_EVENT_MATCH"
            else:
                vep_row = {}
                vep_status = "NOT_SUPPLIED"

            row = OrderedDict(
                [
                    ("SV_ID", sv["SV_ID"]),
                    ("CHROM", sv["CHROM"]),
                    ("START", sv["START"]),
                    ("END", sv["END"]),
                    ("CHR2", sv["CHR2"]),
                    ("POS2", sv["POS2"]),
                    ("SVTYPE", sv["SVTYPE"]),
                    ("SVLEN", sv["SVLEN"]),
                    ("QUAL", sv["QUAL"]),
                    ("FILTER", sv["FILTER"]),
                    ("CALLERS", callers),
                    ("CALLER_COUNT", caller_count),
                    ("CALLER_SUPPORT_CLASS", support_class),
                    ("SUPP", supp),
                    ("SUPP_VEC", supp_vec),
                    ("CALLER_READ_SUPPORT", support_detail),
                    ("CALLER_EVIDENCE_FLAGS", evidence_flags),
                    ("CALLER_QUALITY_DEPTH", quality_depth),
                    ("BLACKLIST_STATUS", mask_summary),
                    ("SAMPLE_AUTOSOMAL_MEAN_DEPTH", sample_depth),
                    ("CALLER_EVIDENCE_MATCH", evidence_match_method),
                    ("GENES", gene),
                    ("GENE_ANNOTATION_SOURCE", "ANNOTSV_AND_VEP" if gene in annotsv_genes and gene in vep_genes
                     else "ANNOTSV_ONLY" if gene in annotsv_genes else "VEP_ONLY" if gene in vep_genes else "UNRESOLVED"),
                    ("ANNOTSV_MATCH", ann_match_method),
                    ("VEP_MATCH_STATUS", vep_status),
                    ("VEP_MATCH_METHOD", first(vep_row, ["VEP_MATCH_METHOD"])),
                    ("VEP_GENE_IDS", first(vep_row, ["VEP_GENE_IDS"])),
                    ("VEP_TRANSCRIPT_COUNT", first(vep_row, ["VEP_TRANSCRIPT_COUNT"])),
                    ("VEP_TRANSCRIPTS", first(vep_row, ["VEP_TRANSCRIPTS"])),
                    ("VEP_WHOLE_TRANSCRIPT_COUNT", first(vep_row, ["VEP_WHOLE_TRANSCRIPT_COUNT"])),
                    ("VEP_GENE_TRANSCRIPT_SCOPE", first(vep_row, ["VEP_GENE_TRANSCRIPT_SCOPE"])),
                    ("VEP_CONSEQUENCES", first(vep_row, ["VEP_CONSEQUENCES"])),
                    ("VEP_IMPACTS", first(vep_row, ["VEP_IMPACTS"])),
                    ("VEP_BIOTYPES", first(vep_row, ["VEP_BIOTYPES"])),
                    ("VEP_EXON", first(vep_row, ["VEP_EXON"])),
                    ("VEP_INTRON", first(vep_row, ["VEP_INTRON"])),
                    ("VEP_CANONICAL_TRANSCRIPTS", first(vep_row, ["VEP_CANONICAL_TRANSCRIPTS"])),
                    ("VEP_PICK_TRANSCRIPTS", first(vep_row, ["VEP_PICK_TRANSCRIPTS"])),
                    ("VEP_OVERLAP_BP_MAX", first(vep_row, ["VEP_OVERLAP_BP_MAX"])),
                    ("VEP_OVERLAP_PC_MAX", first(vep_row, ["VEP_OVERLAP_PC_MAX"])),
                    ("VEP_TRANSCRIPT_REGION_CLASS", first(vep_row, ["VEP_TRANSCRIPT_REGION_CLASS"])),
                    ("VEP_STRUCTURAL_EFFECT", first(vep_row, ["VEP_STRUCTURAL_EFFECT"])),
                    ("NEEDLR_AF", population_frequency(needlr_row)[0]),
                    ("NEEDLR_AF_SOURCE_FIELD", population_frequency(needlr_row)[1]),
                    ("NEEDLR_AF_VALUE_STATUS", population_frequency(needlr_row)[2]),
                    ("NEEDLR_MATCH_SCOPE", "COORDINATE_ONLY_NOT_ALLELE_VALIDATED" if needlr_row else MISSING),
                    ("NEEDLR_SOURCE_ID", first(needlr_row, ["SV_ID", "ID", "Variant_ID"])),
                    ("NEEDLR_STATUS", needlr_status),
                    ("NEEDLR_MATCH_DISTANCE", needlr_distance),
                    ("NEEDLR_GENES", first(needlr_row, ["Genes", "Gene", "GENE"])),
                    ("NEEDLR_HPO", first(needlr_row, ["HPO", "HPO_terms", "HPO_Terms"])),
                    ("NEEDLR_OMIM", first(needlr_row, ["OMIM", "OMIM_phenotypes"])),
                    ("NEEDLR_GENCC", first(needlr_row, ["GenCC", "GENCC", "GenCC_phenotypes"])),
                    (
                        "OMIM",
                        first(
                            ann_row,
                            [
                                "OMIM_phenotype",
                                "OMIM",
                                "AnnotSV_OMIM",
                                "AnnotSV_OMIM_evidence",
                            ],
                        ),
                    ),
                    (
                        "OMIM_INHERITANCE",
                        first(ann_row, ["OMIM_inheritance", "OMIM inheritance"]),
                    ),
                    (
                        "OMIM_MORBID",
                        first(ann_row, ["OMIM_morbid", "OMIM_morbid_candidate"]),
                    ),
                    (
                        "GENCC",
                        first(
                            ann_row,
                            [
                                "GenCC_classification",
                                "GENCC_classification",
                                "GENCC",
                                "GenCC",
                                "AnnotSV_GENCC",
                                "AnnotSV_GENCC_evidence",
                            ],
                        ),
                    ),
                    (
                        "GENCC_DISEASE",
                        first(ann_row, ["GenCC_disease", "GENCC_disease"]),
                    ),
                    (
                        "GENCC_MOI",
                        first(ann_row, ["GenCC_moi", "GENCC_moi"]),
                    ),
                    (
                        "GENE_DISEASE_EVIDENCE_SCORE",
                        first(
                            ranking_row,
                            [
                                "gene_disease_evidence_score",
                                "GENE_DISEASE_EVIDENCE_SCORE",
                            ],
                        ),
                    ),
                    (
                        "GENE_DISEASE_EVIDENCE_LEVEL",
                        first(
                            ranking_row,
                            [
                                "gene_disease_evidence_level",
                                "GENE_DISEASE_EVIDENCE_LEVEL",
                            ],
                        ),
                    ),
                    (
                        "GENE_DISEASE_EVIDENCE_SOURCE",
                        first(
                            ranking_row,
                            [
                                "gene_disease_evidence_source",
                                "GENE_DISEASE_EVIDENCE_SOURCE",
                            ],
                        ),
                    ),
                    (
                        "GENE_DISEASE_EVIDENCE_CONFLICT",
                        first(
                            ranking_row,
                            [
                                "gene_disease_evidence_conflict",
                                "GENE_DISEASE_EVIDENCE_CONFLICT",
                            ],
                        ),
                    ),
                    ("CLINGEN_HI", first(ann_row, ["HI"])),
                    ("CLINGEN_TS", first(ann_row, ["TS"])),
                    (
                        "GNOMAD_PLI",
                        first(ann_row, ["pLI", "GnomAD_pLI", "gnomAD_pLI"]),
                    ),
                    (
                        "GNOMAD_LOEUF",
                        first(
                            ann_row,
                            ["LOEUF", "LOEUF_score", "gnomAD_LOEUF"],
                        ),
                    ),
                    (
                        "GNOMAD_LOEUF_BIN",
                        first(
                            ann_row,
                            ["LOEUF_bin", "gnomAD_LOEUF_bin"],
                        ),
                    ),
                    (
                        "DOSAGE_RELEVANCE",
                        dosage_relevance(
                            sv["SVTYPE"],
                            first(ann_row, ["HI"]),
                            first(ann_row, ["TS"]),
                        ),
                    ),
                    ("SV_DATABASE_EVIDENCE_SCOPE", sv_db["scope"]),
                    ("SV_PATHOGENIC_DB_SOURCE", sv_db["pathogenic_source"]),
                    ("SV_PATHOGENIC_DB_COORD", sv_db["pathogenic_coord"]),
                    (
                        "SV_PATHOGENIC_DB_PHENOTYPE",
                        sv_db["pathogenic_phenotype"],
                    ),
                    ("SV_PATHOGENIC_DB_HPO", sv_db["pathogenic_hpo"]),
                    ("SV_BENIGN_DB_SOURCE", sv_db["benign_source"]),
                    ("SV_BENIGN_DB_COORD", sv_db["benign_coord"]),
                    ("SV_BENIGN_DB_AFMAX", sv_db["benign_afmax"]),
                    (
                        "SV_DB_CLINVAR_OVERLAP",
                        source_overlap_flag(
                            sv_db["pathogenic_source"],
                            sv_db["benign_source"],
                            "CLINVAR",
                            scope=sv_db["scope"],
                        ),
                    ),
                    (
                        "SV_DB_DBVAR_OVERLAP",
                        source_overlap_flag(
                            sv_db["pathogenic_source"],
                            sv_db["benign_source"],
                            "DBVAR",
                            scope=sv_db["scope"],
                        ),
                    ),
                    (
                        "SV_DB_GNOMAD_OVERLAP",
                        source_overlap_flag(
                            sv_db["pathogenic_source"],
                            sv_db["benign_source"],
                            "GNOMAD",
                            scope=sv_db["scope"],
                        ),
                    ),
                    (
                        "SV_DB_DGV_OVERLAP",
                        source_overlap_flag(
                            sv_db["pathogenic_source"],
                            sv_db["benign_source"],
                            "DGV",
                            scope=sv_db["scope"],
                        ),
                    ),
                    (
                        "SV_DB_1000G_OVERLAP",
                        source_overlap_flag(
                            sv_db["pathogenic_source"],
                            sv_db["benign_source"],
                            "1000G",
                            scope=sv_db["scope"],
                        ),
                    ),
                    (
                        "SV_DB_CLINGEN_OVERLAP",
                        source_overlap_flag(
                            sv_db["pathogenic_source"],
                            sv_db["benign_source"],
                            "CLINGEN",
                            scope=sv_db["scope"],
                        ),
                    ),
                    (
                        "ANNOTSV_RANKING_SCORE",
                        first(
                            ann_row,
                            ["AnnotSV_ranking_score", "AnnotSV ranking score"],
                        ),
                    ),
                    (
                        "ANNOTSV_RANKING_CRITERIA",
                        first(
                            ann_row,
                            ["AnnotSV_ranking_criteria", "AnnotSV ranking criteria"],
                        ),
                    ),
                    (
                        "ANNOTSV_ACMG_CLASS_RAW",
                        first(ann_row, ["ACMG_class", "ACMG class"]),
                    ),
                    ("ANNOTSV_CLASSIFICATION_SOURCE", ann_row.get("_CLASSIFICATION_SOURCE", MISSING)),
                    ("ANNOTSV_CLASSIFICATION_CONFLICT", ann_row.get("_CLASSIFICATION_CONFLICT", MISSING)),
                    (
                        "ACMG_CNV_CLASS",
                        (
                            acmg_class_label(first(ann_row, ["ACMG_class", "ACMG class"]))
                            if normalize_svtype(sv["SVTYPE"]) in {"DEL", "DUP"}
                            else "NOT_APPLICABLE_NON_CNV"
                        ),
                    ),
                    (
                        "ACMG_CNV_SCORE",
                        (
                            first(
                                ann_row,
                                ["AnnotSV_ranking_score", "AnnotSV ranking score"],
                            )
                            if normalize_svtype(sv["SVTYPE"]) in {"DEL", "DUP"}
                            else MISSING
                        ),
                    ),
                    (
                        "ANNotsv_Gene",
                        first(
                            ann_row,
                            ["Gene_name", "Gene", "GENE", "Genes", "gene", "SYMBOL", "AnnotSV_Gene"],
                        ),
                    ),
                    (
                        "ANNotsv_Classification",
                        first(
                            ann_row,
                            [
                                "ACMG_class",
                                "AnnotSV_Classification",
                                "AnnotSV ranking",
                                "AnnotSV_rank",
                                "AnnotSV_ranking_score",
                            ],
                        ),
                    ),
                    (
                        "ANNOTSV_GENERAL_CLASSIFICATION",
                        (
                            acmg_class_label(
                                first(ann_row, ["ACMG_class", "ACMG class"])
                            )
                            if first(ann_row, ["ACMG_class", "ACMG class"]) != MISSING
                            else MISSING
                        ),
                    ),
                    (
                        "ANNOTSV_CLASSIFICATION_SCOPE",
                        (
                            "GAIN_LOSS_CNV_FRAMEWORK"
                            if normalize_svtype(sv["SVTYPE"]) in {"DEL", "DUP"}
                            else "NO_FORMAL_GAIN_LOSS_CLASS_FOR_SVTYPE"
                        ),
                    ),
                    (
                        "PANEL_STATUS",
                        "PANEL_GENE"
                        if gene in panel
                        else ("UNRESOLVED" if gene == MISSING else "NONPANEL_GENE"),
                    ),
                    (
                        "HON_SEMANTIC_SIMILARITY_NORMALIZED",
                        first(
                            ranking_row,
                            [
                                "HON_SEMANTIC_SIMILARITY_NORMALIZED",
                                "hon_semantic_similarity_normalized",
                            ],
                        ),
                    ),
                    ("HON_CORE_SEMANTIC_SIMILARITY_NORMALIZED",
                     first(ranking_row, ["HON_CORE_SEMANTIC_SIMILARITY_NORMALIZED"])),
                    ("HON_MITO_SYNDROMIC_CONTEXT_SIMILARITY_NORMALIZED",
                     first(ranking_row, ["HON_MITO_SYNDROMIC_CONTEXT_SIMILARITY_NORMALIZED"])),
                    ("HON_SEMANTIC_METHOD", first(ranking_row, ["HON_SEMANTIC_METHOD"])),
                    (
                        "GENE_RELEVANCE_TIER",
                        first(ranking_row, ["GENE_RELEVANCE_TIER"]),
                    ),
                    (
                        "GENE_RELEVANCE_TIER_RANK",
                        first(ranking_row, ["GENE_RELEVANCE_TIER_RANK"]),
                    ),
                    (
                        "GENE_RELEVANCE_DISPLAY_SCORE",
                        first(ranking_row, ["GENE_RELEVANCE_DISPLAY_SCORE"]),
                    ),
                    (
                        "GENE_INHERITANCE_CLASS",
                        first(ranking_row, ["GENE_INHERITANCE_CLASS"]),
                    ),
                    (
                        "GENE_MOI_SET",
                        first(ranking_row, ["GENE_MOI_SET"]),
                    ),
                    (
                        "GENE_DISEASE_EVIDENCE_RAW_SCORE",
                        first(
                            ranking_row,
                            ["gene_disease_evidence_raw_score"],
                        ),
                    ),
                    (
                        "GENE_DISEASE_HON_CONTEXT_FACTOR",
                        first(
                            ranking_row,
                            ["GENE_DISEASE_HON_CONTEXT_FACTOR"],
                        ),
                    ),
                    (
                        "GENE_DISEASE_CONTEXT_SCOPE",
                        first(ranking_row, ["GENE_DISEASE_CONTEXT_SCOPE"]),
                    ),
                    (
                        "GENE_RANK_WITHIN_PANEL_STATUS",
                        first(
                            ranking_row,
                            ["GENE_RANK_WITHIN_PANEL_STATUS"],
                        ),
                    ),
                    ("PHENOTYPE_SCORE", first(ranking_row, ["phenotype_score", "PHENOTYPE_SCORE"])),
                    (
                        "SV_EVIDENCE_SCORE",
                        first(ranking_row, ["SV_evidence_score", "SV_EVIDENCE_SCORE"]),
                    ),
                    (
                        "INTEGRATED_DISCOVERY_SCORE",
                        first(
                            ranking_row,
                            [
                                "integrated_discovery_score",
                                "INTEGRATED_DISCOVERY_SCORE",
                            ],
                        ),
                    ),
                    ("CANDIDATE_CLASS", first(ranking_row, ["classification", "CANDIDATE_CLASS"])),
                ]
            )

            row.update(evidence_availability(ann_row, sv["SVTYPE"], availability_audit, bool(ann_matches)))
            row.update(record_info)
            # Detailed VEP transcript records remain in --vep-summary.
            row["ANNOTSV_UNRESOLVED_GENE_ROW_COUNT"] = str(unresolved_count if gene == MISSING else 0)
            row["ANNOTSV_GENE_STATUS"] = ann_row.get("_GENE_STATUS", "NO_GENE_SPECIFIC_ROW")
            row["ANNOTSV_GENE_ROWS_JSON"] = ann_row.get("_GENE_ROWS", "[]")
            row["CALLER_EVIDENCE_JSON"] = caller_json
            row["BND_ORIENTATION"] = sv.get("BND_ORIENTATION", MISSING)
            # Exclude INFO read lists and other large VCF payloads. The merged
            # VCF remains the authoritative source for raw INFO evidence.
            pair = (sv_id, gene.upper())
            if pair in seen_pairs:
                raise ValueError(f"Duplicate SV/gene pair: {pair}")
            seen_pairs.add(pair)
            # JSON evidence can be repeated for every gene of a large SV.
            # Detect abnormal expansion before accumulating huge output rows.
            sizes = [(len(str(value).encode("utf-8")), key)
                     for key, value in row.items()]
            row_bytes = sum(size for size, _ in sizes) + 2 * len(sizes)
            if row_bytes > max_row_bytes:
                largest = sorted(sizes, reverse=True)[:5]
                raise ValueError(
                    f"SV {sv_id} gene {gene}: row estimated at "
                    f"{row_bytes / 1024**2:.1f} MiB, exceeding --max-row-mb "
                    f"{args.max_row_mb:g}. Largest fields: {largest}. "
                    "Inspect repeated JSON annotations before raising the limit."
                )
            estimated_output_bytes += row_bytes
            if estimated_output_bytes > max_output_bytes:
                raise ValueError(
                    f"Output estimate exceeded --max-output-gb {args.max_output_gb:g} "
                    f"at SV {sv_id} gene {gene} after {len(output_rows)} rows; "
                    "inspect annotation multiplicity and repeated JSON payloads."
                )
            output_rows.append(row)

    ann_rate = (annotsv_match_count / n_sv * 100.0) if n_sv else 0.0
    print(
        f"[INFO] AnnotSV master-SV match: {annotsv_match_count}/{n_sv} "
        f"({ann_rate:.1f}%)",
        file=sys.stderr,
    )
    if annotsv_rows and n_sv and ann_rate < 80.0:
        print(
            "[WARN] AnnotSV matching is below 80%. AnnotSV is run directly on "
            "the merged master VCF, so inspect AnnotSV_ID/SV_chrom/SV_start/SV_end "
            "columns before interpreting apparently unannotated calls.",
            file=sys.stderr,
        )

    if needlr_enabled:
        eligible_needlr = sum(
            1
            for sv in sv_rows
            if normalize_svtype(sv["SVTYPE"]) != "BND"
            and abs(as_int(sv["SVLEN"]) or 0) < NEEDLR_MAX_SIZE
        )
        print(
            f"[INFO] needLR matches: {needlr_match_count}/{eligible_needlr} "
            "needLR-eligible master SVs",
            file=sys.stderr,
        )
    else:
        print(
            f"[INFO] needLR not supplied; sequencing type={args.sequencing_type}.",
            file=sys.stderr,
        )

    fixed_columns = [
        "SV_ID",
        "CHROM",
        "START",
        "END",
        "CHR2",
        "POS2",
        "SVTYPE",
        "SVLEN",
        "QUAL",
        "FILTER",
        "CALLERS",
        "CALLER_COUNT",
        "CALLER_SUPPORT_CLASS",
        "SUPP",
        "SUPP_VEC",
        "CALLER_READ_SUPPORT",
        "CALLER_EVIDENCE_FLAGS",
        "CALLER_QUALITY_DEPTH", "BLACKLIST_STATUS", "SAMPLE_AUTOSOMAL_MEAN_DEPTH",
        "CALLER_EVIDENCE_MATCH",
        "GENES",
        "GENE_ANNOTATION_SOURCE",
        "ANNOTSV_MATCH",
        "VEP_MATCH_STATUS",
        "VEP_MATCH_METHOD",
        "VEP_GENE_IDS",
        "VEP_TRANSCRIPT_COUNT",
        "VEP_TRANSCRIPTS",
        "VEP_WHOLE_TRANSCRIPT_COUNT",
        "VEP_GENE_TRANSCRIPT_SCOPE",
        "VEP_CONSEQUENCES",
        "VEP_IMPACTS",
        "VEP_BIOTYPES",
        "VEP_EXON",
        "VEP_INTRON",
        "VEP_CANONICAL_TRANSCRIPTS",
        "VEP_PICK_TRANSCRIPTS",
        "VEP_OVERLAP_BP_MAX",
        "VEP_OVERLAP_PC_MAX",
        "VEP_TRANSCRIPT_REGION_CLASS",
        "VEP_STRUCTURAL_EFFECT",
        "NEEDLR_AF",
        "NEEDLR_STATUS",
        "NEEDLR_MATCH_DISTANCE",
        "NEEDLR_GENES",
        "NEEDLR_HPO",
        "NEEDLR_OMIM",
        "NEEDLR_GENCC",
        "OMIM",
        "OMIM_INHERITANCE",
        "OMIM_MORBID",
        "GENCC",
        "GENCC_DISEASE",
        "GENCC_MOI",
        "GENE_DISEASE_EVIDENCE_SCORE",
        "GENE_DISEASE_EVIDENCE_LEVEL",
        "GENE_DISEASE_EVIDENCE_SOURCE",
        "GENE_DISEASE_EVIDENCE_CONFLICT",
        "CLINGEN_HI",
        "CLINGEN_TS",
        "GNOMAD_PLI",
        "GNOMAD_LOEUF",
        "GNOMAD_LOEUF_BIN",
        "DOSAGE_RELEVANCE",
        "SV_DATABASE_EVIDENCE_SCOPE",
        "SV_PATHOGENIC_DB_SOURCE",
        "SV_PATHOGENIC_DB_COORD",
        "SV_PATHOGENIC_DB_PHENOTYPE",
        "SV_PATHOGENIC_DB_HPO",
        "SV_BENIGN_DB_SOURCE",
        "SV_BENIGN_DB_COORD",
        "SV_BENIGN_DB_AFMAX",
        "SV_DB_CLINVAR_OVERLAP",
        "SV_DB_DBVAR_OVERLAP",
        "SV_DB_GNOMAD_OVERLAP",
        "SV_DB_DGV_OVERLAP",
        "SV_DB_1000G_OVERLAP",
        "SV_DB_CLINGEN_OVERLAP",
        "ANNOTSV_RANKING_SCORE",
        "ANNOTSV_RANKING_CRITERIA",
        "ANNOTSV_ACMG_CLASS_RAW",
        "ANNOTSV_CLASSIFICATION_SOURCE",
        "ANNOTSV_CLASSIFICATION_CONFLICT",
        "ACMG_CNV_CLASS",
        "ACMG_CNV_SCORE",
        "ANNotsv_Gene",
        "ANNotsv_Classification",
        "ANNOTSV_GENERAL_CLASSIFICATION",
        "ANNOTSV_CLASSIFICATION_SCOPE",
        "PANEL_STATUS",
        "HON_SEMANTIC_SIMILARITY_NORMALIZED",
        "HON_CORE_SEMANTIC_SIMILARITY_NORMALIZED",
        "HON_MITO_SYNDROMIC_CONTEXT_SIMILARITY_NORMALIZED",
        "HON_SEMANTIC_METHOD",
        "GENE_RELEVANCE_TIER",
        "GENE_RELEVANCE_TIER_RANK",
        "GENE_RELEVANCE_DISPLAY_SCORE",
        "GENE_INHERITANCE_CLASS",
        "GENE_MOI_SET",
        "GENE_DISEASE_EVIDENCE_RAW_SCORE",
        "GENE_DISEASE_HON_CONTEXT_FACTOR",
        "GENE_DISEASE_CONTEXT_SCOPE",
        "GENE_RANK_WITHIN_PANEL_STATUS",
        "PHENOTYPE_SCORE",
        "SV_EVIDENCE_SCORE",
        "INTEGRATED_DISCOVERY_SCORE",
        "CANDIDATE_CLASS",
    ]
    info_columns = []
    extra_columns = ["NEEDLR_AF_SOURCE_FIELD", "NEEDLR_AF_VALUE_STATUS", "NEEDLR_MATCH_SCOPE",
                     "NEEDLR_SOURCE_ID", "ANNOTSV_GENE_STATUS", "ANNOTSV_GENE_ROWS_JSON",
                     "CALLER_EVIDENCE_JSON", "BND_ORIENTATION"]
    extra_columns += ["SV_PATHOGENIC_DB_STATUS", "SV_BENIGN_DB_STATUS"]
    extra_columns += [f"SV_DB_{db}_AVAILABILITY" for db in DATABASES]
    extra_columns += ["SV_SIZE_SCOPE", "ANNOTSV_RECORD_STATUS", "ANNOTSV_UNANNOTATED_REASON",
                      "ANNOTSV_GENE_MAPPING_STATUS", "ANNOTSV_INVALID_GENE_LABELS",
                      "ANNOTSV_UNRESOLVED_GENE_ROW_COUNT"]
    columns = fixed_columns + extra_columns + info_columns

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    # Write atomically so a failed run cannot leave a valid-looking output.
    temp_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=output_path.parent,
            prefix=f".{output_path.name}.", suffix=".tmp", delete=False,
        ) as fh:
            temp_path = Path(fh.name)
            writer = csv.DictWriter(
                fh, fieldnames=columns, delimiter="\t",
                extrasaction="ignore", lineterminator="\n",
            )
            writer.writeheader()
            for row in output_rows:
                writer.writerow({column: row.get(column, MISSING) for column in columns})
                if fh.tell() > max_output_bytes:
                    raise ValueError(
                        f"Serialized TSV exceeded --max-output-gb {args.max_output_gb:g} GiB."
                    )
        os.replace(temp_path, output_path)
    finally:
        if temp_path is not None:
            temp_path.unlink(missing_ok=True)

    print(f"[OK] integrated_rows={len(output_rows)} output={output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
