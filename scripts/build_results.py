#!/usr/bin/env python3
"""Combine SV ranks, existing evidence and reported Genomiser variants.

One row per SV–gene pair, or per reported Genomiser variant and model.
Matched model rows share the original SV rank. Unmatched records are kept.
This table is for review, not a new pathogenicity score.
"""
import argparse
from collections import defaultdict
import csv
import gzip
import os
from pathlib import Path
import tempfile

from build_integrated_sv_gene_tsv import read_tsv
from benchmark_genomiser import chromosome, variant_type
from sv_review import add_review_flags, support_class
from mt_genes import add_mt_genes
from check_sv_evidence import clinical_row

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}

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
FIRST = [
    "SOURCE", "RANK_GROUP", "SV_RANK", "SV_ID", "GENE", "SVTYPE",
    "CHROM", "START", "END", "REF", "ALT", "SVLEN", "PRIORITY_GENES",
    "ACMG_CLASS", "EXOMISER_HPO_SCORE", "MONARCH_HON_HPO",
    "GENOMISER_MODEL_RANK", "GENOMISER_MOI", "GENOMISER_CONTRIBUTING",
    "GENOMISER_SCORE", "GENOMISER_MATCH", "SV_GENE_RELATIONSHIP",
    "EVIDENCE_MATCH", "CALLERS", "CALLER_COUNT", "FILTER",
    "SV_SIZE_BP", "POPULATION_AF", "GENE_REGION", "INVERSION_SUPPORT",
    "MAX_CALLER_READS", "QUALITY_CHECK", "CLASSIFICATION_CHECK",
    "POPULATION_CHECK", "GENE_DISEASE_CHECK",
]


def value(row, key):
    raw = row.get(key)
    text = str(raw if raw is not None else "").strip()
    return "." if text.upper() in MISSING else text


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


def clean_evidence(row):
    return {key: val for key, val in row.items()
            if key not in OLD_COLUMNS and not key.startswith(OLD_PREFIXES)
            and not key.endswith("_JSON")
            and not (key.startswith("ALLELE_") and key.endswith("_POINTS"))}


def merge_sv(ranks, evidence):
    """Keep every event and gene, and never join by gene alone."""
    rank_index = index_pairs(ranks)
    evidence_index = index_pairs(evidence)
    event_rank = {}
    event_rows = {}
    for row in ranks:
        event = value(row, "SV_ID")
        current = tuple(value(row, name) for name in
                        ("RANK_GROUP", "SV_RANK", "PRIORITY_GENES"))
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
        for column in ("CHROM", "START", "END", "SVTYPE", "REF", "ALT"):
            a, b = value(old, column), value(new, column)
            if a != "." and b != ".":
                equal = chromosome(a) == chromosome(b) if column == "CHROM" else a == b
                if not equal:
                    raise ValueError("Different variant coordinates or type for " + str(key))
        row.update(new)
        row["SV_ID"], row["GENE"] = key
        row["SOURCE"] = "SV"
        row["EVIDENCE_MATCH"] = ("BOTH" if old and new else
                                 "RANK_ONLY" if new else "EVIDENCE_ONLY_GENE")
        if not new:
            row["RANK_GROUP"], row["SV_RANK"], row["PRIORITY_GENES"] = event_rank[key[0]]
            row["EXOMISER_HPO_STATUS"] = "NO_MATCHING_GENE"
            event = event_rows[key[0]]
            for field in ("SVTYPE", "CHROM", "START", "END", "CHR2", "POS2", "SVLEN", "REF", "ALT", "ACMG_CLASS", "ACMG_STATUS"):
                if value(row, field) == ".":
                    row[field] = value(event, field)
        # Preserve evidence from the original annotation if the new value is
        # missing. Never replace a missing native phenotype score with another score.
        for column in ("SV_GENE_RELATIONSHIP", "OMIM_MORBID", "FILTER", "QUAL"):
            if value(row, column) == "." and value(old, column) != ".":
                row[column] = old[column]
        result.append(row)
    result.sort(key=lambda row: (row["RANK_GROUP"] != "CLASSIFIED_CNV",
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
            if value(row, name) == "." and value(gene_info, name) != ".":
                row[name] = gene_info[name]

        item = depth_by_id.get(key[0], {})
        for name in ("MEDIAN_DEPTH_INSIDE", "MEDIAN_DEPTH_FLANKS", "DEPTH_RATIO",
                     "DEPTH_PATTERN", "DEPTH_INTERPRETATION_SCOPE", "PLOT_BIN_BP"):
            if value(item, name) != ".":
                row[name] = item[name]
        try:
            size = abs(float(value(row, "SVLEN")))
        except ValueError:
            try:
                size = abs(int(value(row, "END")) - int(value(row, "START")))
            except ValueError:
                size = None
        large_cnv = value(row, "SVTYPE") in {"DEL", "DUP"} and size is not None and size >= min_depth_size
        pattern = value(row, "DEPTH_PATTERN")
        row["DEPTH_EVALUATION"] = ("EVALUATED" if pattern != "." else "NO_DEPTH_SUMMARY") if large_cnv else "NOT_APPLICABLE"
        row["DEPTH_SUPPORT_CLASS"] = support_class(pattern) if large_cnv else "NOT_APPLICABLE"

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
    return {columns.get(key, "GENOMISER_" + key.lstrip("#")): val
            for key, val in row.items()}


def model_key(row):
    return (value(row, "#RANK"), value(row, "GENE_SYMBOL").upper(), value(row, "MOI"))


def add_genomiser(svs, variants, genes=()):
    """Only attach an SV result with matching ID, gene, coordinates and alleles.

    Do not copy gene scores to all SVs in that gene. Representations that do
    not match remain separate Genomiser records for manual review.
    """
    lookup = {pair(row): row for row in svs}
    matches = defaultdict(list)
    models = defaultdict(list)
    for gene_row in genes:
        models[model_key(gene_row)].append(gene_row)
    used_models = set()
    other = []
    for variant in variants:
        kind = variant_type(variant, "genomiser")
        key = (value(variant, "VCF_ID"), value(variant, "GENE_SYMBOL").upper())
        sv = lookup.get(key)
        same = (sv is not None and kind != "SMALL"
                and value(sv, "SVTYPE") == kind
                and chromosome(value(sv, "CHROM")) == chromosome(value(variant, "CONTIG"))
                and value(sv, "START") == value(variant, "START")
                and value(sv, "END") == value(variant, "END")
                and all(value(sv, field) != "." and value(sv, field) == value(variant, field)
                        for field in ("START", "END", "REF", "ALT")))
        model = model_key(variant)
        fields = {}
        if "." not in model and len(models[model]) == 1:
            fields.update(model_fields(models[model][0]))
            used_models.add(model)
        fields.update(model_fields(variant))
        if same:
            fields["GENOMISER_MATCH"] = "ID_GENE_ALLELE"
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
                                   else "CHECK_SV_ID_OR_REPRESENTATION",
                **fields,
            })
    result = []
    for row in svs:
        for fields in matches.get(pair(row), [{"GENOMISER_MATCH": "NOT_MATCHED"}]):
            result.append({**row, **fields})
    for key, items in models.items():
        if key not in used_models:
            for gene_row in items:
                other.append({"SOURCE": "GENOMISER_GENE", "GENE": value(gene_row, "GENE_SYMBOL"),
                              **model_fields(gene_row)})
    return result + other


def add_source(rows, name, path):
    """Keep native supplemental records without inventing a rank or gene."""
    for original in read_tsv(path):
        gene = value(original, "GENE")
        if gene == ".":
            gene = value(original, "GENES")
        record = {"SOURCE": name, "GENE": gene,
                  "CHROM": value(original, "CHROM"),
                  "START": value(original, "START"),
                  "END": value(original, "END")}
        if record["START"] == ".":
            record["START"] = value(original, "POS")
        record.update({name + "_" + key: val for key, val in clean_evidence(original).items()})
        if value(original, "SV_ID") != ".":
            record["SV_ID"] = value(original, "SV_ID")
        rows.append(record)


def add_vcf(rows, name, path):
    """Retain native repeat/MEI calls, including genotype and INFO."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                raise ValueError("Bad VCF row in " + str(path))
            chrom, pos, ident, ref, alt, qual, filt, info = fields[:8]
            tags = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
            rows.append({"SOURCE": name, "CHROM": chrom, "START": pos,
                         "END": tags.get("END", "."), "GENE": tags.get("GENE", "."),
                         "REF": ref, "ALT": alt, "FILTER": filt, "QUAL": qual,
                         name + "_ID": ident, name + "_INFO": info,
                         name + "_FORMAT": fields[8] if len(fields) > 8 else ".",
                         name + "_SAMPLE": fields[9] if len(fields) > 9 else "."})


def write_results(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(dict.fromkeys(FIRST + [key for row in rows for key in row]))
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
    parser.add_argument("--rank", required=True)
    parser.add_argument("--gene-bed", required=True)
    parser.add_argument("--panel", required=True)
    parser.add_argument("--evidence", required=True)
    parser.add_argument("--gene-effects", required=True)
    parser.add_argument("--depth", required=True)
    parser.add_argument("--pairs", required=True)
    parser.add_argument("--min-depth-size", type=int, default=100000)
    parser.add_argument("--genomiser", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--size-cutoff", type=int, default=1000)
    parser.add_argument("--max-af", type=float, default=0.01)
    parser.add_argument("--inv-min-reads", type=int, default=3)
    parser.add_argument("--inv-strong-reads", type=int, default=5)
    parser.add_argument("--source", nargs=2, action="append", default=[], metavar=("NAME", "TSV"))
    parser.add_argument("--vcf", nargs=2, action="append", default=[], metavar=("NAME", "VCF"))
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    variants = read_tsv(args.genomiser)
    if variants and not {"#RANK", "GENE_SYMBOL", "MOI", "CONTIG", "START", "END", "ALT"}.issubset(variants[0]):
        raise ValueError("Unexpected Genomiser variant table columns")
    svs = merge_sv(read_tsv(args.rank), read_tsv(args.evidence))
    add_mt_genes(svs, args.gene_bed, args.panel)
    add_evidence(svs, read_tsv(args.gene_effects), read_tsv(args.depth),
                 read_tsv(args.pairs), args.min_depth_size)
    add_review_flags(svs, args.size_cutoff, args.max_af, args.inv_min_reads, args.inv_strong_reads)
    rows = add_genomiser(svs, variants, read_tsv(args.genes))
    for name, path in args.source:
        add_source(rows, name, path)
    for name, path in args.vcf:
        add_vcf(rows, name, path)
    write_results(rows, args.output)
    print("Results:", len(rows), "rows. SV ranks and Genomiser model ranks are separate.")


if __name__ == "__main__":
    main()
