#!/usr/bin/env python3
"""Native AnnotSV-based event-level SV review order; no composite score.

The classified CNV group follows the event-level knotAnnotSV ordering:
ACMG class, best split-gene phenotype score, OMIM morbid association.
Unclassified/non-CNV events form a separate group: direct gene relationship
before phenotype score and OMIM. Ranks are comparable only within a group.
All master VCF records remain represented, including unannotated records.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
import os
from pathlib import Path
import tempfile

from annotsv_hpo import phenotype_score, positive_hpo, SCORE
from monarch_human_gene_phenotypes import (
    annotate_ranked_rows, collect_associations, load_anchors,
    summarize_associations, SUMMARY_FIELDS,
)
from build_integrated_sv_gene_tsv import (
    acmg_class_label, as_int, coord_tuple_from_annotsv, first,
    genes_from_annot, normalize_svtype, read_tsv, read_vcf,
)
from sv_gene_relationship import classify_gene_relationship, DIRECT_RELATIONSHIPS

MISSING = "."
CLASS_ORDER = {"PATHOGENIC": 5, "LIKELY_PATHOGENIC": 4, "VUS": 3,
               "LIKELY_BENIGN": 2, "BENIGN": 1}
CLASSIFIED = "CLASSIFIED_CNV"
UNCLASSIFIED = "UNCLASSIFIED_OR_NON_CNV"
GROUP_ORDER = {CLASSIFIED: 0, UNCLASSIFIED: 1}


def master_coordinate(sv):
    return (sv["CHROM"], as_int(sv["START"]), as_int(sv["END"]),
            normalize_svtype(sv["SVTYPE"]))


def index_annotations(annotations):
    """Only original VCF IDs are exact matches; do not borrow another ID's row."""
    by_id, no_id_by_coord = defaultdict(list), defaultdict(list)
    for row in annotations:
        original_id = first(row, ["SV_ID", "ID"])
        if original_id != MISSING:
            by_id[original_id].append(row)
        else:
            coord = coord_tuple_from_annotsv(row)
            if coord is not None:
                no_id_by_coord[coord].append(row)
    return by_id, no_id_by_coord


def match_annotations(sv, indexes, coordinate_counts):
    by_id, by_coord = indexes
    rows = by_id.get(sv["SV_ID"], [])
    if rows:
        return rows, "EXACT_VCF_ID"
    coord = master_coordinate(sv)
    # A primary interval does not uniquely identify a breakend.
    if coord[3] == "BND":
        return [], "NO_SAFE_BREAKEND_MATCH"
    rows = by_coord.get(coord, [])
    if not rows:
        return [], "NO_MATCH"
    native_ids = {first(r, ["AnnotSV_ID", "AnnotSV ID"]) for r in rows}
    if coordinate_counts[coord] != 1 or len(native_ids) != 1 or MISSING in native_ids:
        return [], "AMBIGUOUS_COORDINATE"
    return rows, "UNIQUE_COORDINATE"


def full_class(svtype, full):
    if normalize_svtype(svtype) not in {"DEL", "DUP"}:
        return MISSING, "NOT_APPLICABLE_NON_CNV"
    labels = {acmg_class_label(first(r, ["ACMG_class", "ACMG class"]))
              for r in full}
    labels.discard(MISSING)
    if len(labels) > 1:
        return MISSING, "CONFLICTING_FULL_CLASSES"
    if len(labels) == 1 and next(iter(labels)) in CLASS_ORDER:
        return next(iter(labels)), "REPORTED"
    return MISSING, "NO_APPLICABLE_FULL_CLASS"


def gene_phenotype(split):
    if not split:
        return None, "NO_GENE_SPECIFIC_ANNOTATION"
    values = {phenotype_score(r.get(SCORE)) for r in split}
    values.discard(None)
    if len(values) > 1:
        return None, "CONFLICTING_GENE_SCORES"
    if not values:
        return None, "NOT_EVALUATED_OR_INVALID"
    return next(iter(values)), "EVALUATED"


def unique_value(rows, fields):
    values = {first(r, fields) for r in rows}
    values.discard(MISSING)
    return next(iter(values)) if len(values) == 1 else MISSING


def omim_morbid(split):
    values = set()
    for row in split:
        value = first(row, ["OMIM_morbid"]).strip().lower()
        if value in {"yes", "true", "1"}:
            values.add("YES")
        elif value in {"no", "false", "0"}:
            values.add("NO")
    return next(iter(values)) if len(values) == 1 else MISSING


def gene_key(row, group):
    score = row["_score"]
    # A measured zero is different from an unavailable score. Unknown sorts
    # last for review convenience, not as evidence against causality.
    phenotype = (score is None, -score if score is not None else 0)
    morbid = {"YES": 0, "NO": 1}.get(row["OMIM_MORBID"], 2)
    if group == CLASSIFIED:
        return (*phenotype, morbid)
    return (row["SV_GENE_RELATIONSHIP"] not in DIRECT_RELATIONSHIPS,
            *phenotype, morbid)


def rank_events(master, annotations, breakpoint_tolerance=0):
    if breakpoint_tolerance < 0:
        raise ValueError("Breakpoint tolerance must be nonnegative")
    if len({r["SV_ID"] for r in master}) != len(master):
        raise ValueError("Master SV IDs must be unique")
    coordinates = Counter(master_coordinate(r) for r in master)
    indexes = index_annotations(annotations)
    events = []
    for sv in master:
        matches, match_status = match_annotations(sv, indexes, coordinates)
        full = [r for r in matches if first(r, ["Annotation_mode"]).lower() == "full"]
        split_by_gene = defaultdict(list)
        genes = set()
        for row in matches:
            row_genes = genes_from_annot(row)
            genes.update(row_genes)
            if first(row, ["Annotation_mode"]).lower() == "split" and len(row_genes) == 1:
                split_by_gene[row_genes[0]].append(row)
        cnv_class, class_status = full_class(sv["SVTYPE"], full)
        group = CLASSIFIED if cnv_class in CLASS_ORDER else UNCLASSIFIED
        output_rows = []
        for gene in sorted(genes or {MISSING}):
            split = split_by_gene.get(gene, [])
            score, score_status = gene_phenotype(split)
            if not split or gene == MISSING:
                relationship, distance = "GENE_RELATIONSHIP_UNRESOLVED", None
            else:
                geometry = dict(sv)
                # If the remote chromosome is not known, never presume a
                # translocation's second endpoint is on the primary chromosome.
                if normalize_svtype(sv["SVTYPE"]) == "BND" and first(sv, ["CHR2"]) == MISSING:
                    geometry.update(POS2=MISSING, END=MISSING)
                geometry["_split_rows"] = json.dumps(split)
                relationship, distance = classify_gene_relationship(
                    geometry, gene, "_split_rows", breakpoint_tolerance)
            output_rows.append({
                "RANK_GROUP": group,
                "SV_ID": sv["SV_ID"],
                **{k: sv.get(k, MISSING) for k in
                   ("SVTYPE", "CHROM", "START", "END", "CHR2", "POS2", "SVLEN", "REF", "ALT", "FILTER", "QUAL")},
                "GENE": gene,
                "SV_GENE_RELATIONSHIP": relationship,
                "BREAKPOINT_DISTANCE_TO_GENE_BP": int(distance) if distance is not None and math.isfinite(distance) else MISSING,
                "ACMG_CLASS": cnv_class,
                "ACMG_STATUS": class_status,
                "EXOMISER_HPO_SCORE": score if score is not None else MISSING,
                "EXOMISER_HPO_STATUS": score_status,
                "OMIM_MORBID": omim_morbid(split),
                "LOEUF_BIN": unique_value(split, ["LOEUF_bin", "gnomAD_LOEUF_bin"]),
                "ANNOTSV_MATCH": match_status,
                "_score": score,
                "_split": bool(split),
            })
        eligible = [r for r in output_rows if r["_split"] and r["GENE"] != MISSING]
        fallback = (True, 0, 2) if group == CLASSIFIED else (True, True, 0, 2)
        best = min((gene_key(r, group) for r in eligible), default=fallback)
        priority = sorted(r["GENE"] for r in eligible if gene_key(r, group) == best)
        for row in output_rows:
            row["PRIORITY_GENES"] = ";".join(priority) if priority else MISSING
        key = (-CLASS_ORDER[cnv_class], *best) if group == CLASSIFIED else best
        events.append((group, key, sv["SV_ID"], output_rows))

    # Tied events share a dense rank; the ID is only a deterministic display
    # order, never biological evidence. Multiple genes never inflate rank.
    events.sort(key=lambda event: (GROUP_ORDER[event[0]], event[1], event[2]))
    previous = {}
    ranks = defaultdict(int)
    result = []
    for group, key, sv_id, rows in events:
        if group not in previous or previous[group] != key:
            ranks[group] += 1
            previous[group] = key
        for row in sorted(rows, key=lambda r: (gene_key(r, group), r["GENE"])):
            row["SV_RANK"] = ranks[group]
            row.pop("_score")
            row.pop("_split")
            result.append(row)
    return result


FIELDS = [
    "RANK_GROUP", "SV_RANK", "SV_ID", "SVTYPE", "CHROM", "START",
    "END", "CHR2", "POS2", "SVLEN", "REF", "ALT", "GENE", "PRIORITY_GENES",
    "SV_GENE_RELATIONSHIP", "BREAKPOINT_DISTANCE_TO_GENE_BP", "ACMG_CLASS", "ACMG_STATUS",
    "EXOMISER_HPO_SCORE", "EXOMISER_HPO_STATUS", "EXOMISER_HPO_QUERY_SCOPE",
    "OMIM_MORBID", "LOEUF_BIN", "ANNOTSV_MATCH", "FILTER", "QUAL",
    *SUMMARY_FIELDS,
]


def phenotype_query_provenance(query_terms, sample, context_path=None):
    """Distinguish documented patient HPO from computational query assumptions."""
    if not context_path:
        return set(), "QUERY_PROVENANCE_UNAVAILABLE"
    context = json.loads(Path(context_path).read_text(encoding="utf-8"))
    query = set(query_terms)
    if context.get("sample_id") != sample or set(context.get("hpo_scoring_terms", [])) != query:
        raise ValueError("Clinical context and Phenopacket disagree")
    observed = set(context.get("hpo_present", []))
    sources = context.get("hpo_scoring_term_sources", {})
    allowed = {"PATIENT_OBSERVED", "CONFIRMED_OA_COHORT_FALLBACK", "SHARED_HON_REFERENCE"}
    if set(sources) != query or not set(sources.values()).issubset(allowed):
        raise ValueError("Phenotype query provenance is missing or invalid")
    if observed != {term for term, source in sources.items() if source == "PATIENT_OBSERVED"}:
        raise ValueError("Observed HPO terms disagree with phenotype query provenance")
    return observed, ";".join(sorted(set(sources.values()))) or "QUERY_PROVENANCE_UNAVAILABLE"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--annotsv", required=True)
    parser.add_argument("--breakpoint-tolerance", type=int, default=0)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--phenopacket", required=True)
    parser.add_argument("--clinical-context", help="Patient profile provenance JSON")
    parser.add_argument("--monarch-nodes", required=True)
    parser.add_argument("--monarch-edges", required=True)
    parser.add_argument("--hon-hpo-seeds", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    master, _ = read_vcf(args.vcf)
    result = rank_events(master, read_tsv(args.annotsv), args.breakpoint_tolerance)
    if {r["SV_ID"] for r in result} != {r["SV_ID"] for r in master}:
        raise ValueError("SV ranking lost master events")
    if not any(r["EXOMISER_HPO_STATUS"] == "EVALUATED" for r in result):
        print("WARNING: no master SV–gene pair has an evaluated phenotype score; review native annotation and matching.")
    query_hpo = positive_hpo(args.phenopacket, args.sample)
    patient_hpo, query_scope = phenotype_query_provenance(query_hpo, args.sample, args.clinical_context)
    for row in result:
        row["EXOMISER_HPO_QUERY_SCOPE"] = query_scope
    genes = {r["GENE"] for r in result if r["GENE"] != MISSING}
    associations = collect_associations(genes, load_anchors(args.hon_hpo_seeds),
                                        args.monarch_nodes, args.monarch_edges)
    annotate_ranked_rows(result, summarize_associations(associations, patient_hpo))
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=".sv-review-", dir=output.parent)
    os.close(fd)
    try:
        opener = gzip.open if output.name.endswith(".gz") else open
        with opener(temporary, "wt", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(result)
        os.replace(temporary, output)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    statuses = {r["SV_ID"]: r["ANNOTSV_MATCH"] for r in result}
    print(f"SV review: {len(master)} events, {len(result)} SV–gene rows; annotation matches: {dict(Counter(statuses.values()))}")


if __name__ == "__main__":
    main()
