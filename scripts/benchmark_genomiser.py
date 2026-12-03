#!/usr/bin/env python3
"""Compare native SV review order and Genomiser models against confirmed truth."""
import argparse
import csv
import json
import re
from results_views import read_results, sv_gene_rows, GROUPS
from pathlib import Path

TOP_K = (1, 5, 10, 20, 50)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader), set(reader.fieldnames or [])


def confirmed_benchmark_samples(path, allowed_samples):
    if not path:
        return []
    rows, fields = read_tsv(path)
    if not {"sample_id", "truth_status"}.issubset(fields):
        raise ValueError("Benchmark truth requires sample_id and truth_status")
    confirmed = {get(row, "sample_id") for row in rows if get(row, "truth_status").upper() == "CONFIRMED"}
    return [str(sample) for sample in allowed_samples if str(sample) in confirmed]


def get(row, *names):
    for name in names:
        value = str(row.get(name, "") or "").strip()
        if value and value.upper() not in {".", "NA", "N/A", "NAN", "NONE"}:
            return value
    return ""


def rank_number(row, *fields):
    try:
        number = int(float(get(row, *fields)))
        return number if number > 0 else None
    except (ValueError, TypeError):
        return None


def gene(value):
    return value.strip().upper()


def chromosome(value):
    chrom = value.strip().upper()
    if chrom.startswith("CHR"):
        chrom = chrom[3:]
    return "MT" if chrom in {"MT", "M"} else chrom


def sequential_gene_ranks(data, column):
    """Remove multiple mode-of-inheritance rows for the same gene."""
    positions = {}
    for row in data:
        symbol = gene(get(row, column))
        if symbol and symbol not in positions:
            positions[symbol] = len(positions) + 1
    return positions


def genomiser_global_gene_ranks(data, fields):
    if not {"GENE_SYMBOL", "#RANK"}.issubset(fields):
        raise ValueError("Genomiser genes.tsv must contain GENE_SYMBOL and #RANK")
    return sequential_gene_ranks(
        sorted(data, key=lambda row: rank_number(row, "#RANK") or 10**12),
        "GENE_SYMBOL",
    )


def variant_type(row, method):
    if method == "custom":
        return get(row, "SVTYPE").upper()
    alt = get(row, "ALT")
    if alt.startswith("<") and alt.endswith(">"):
        return alt[1:-1].split(":")[0].upper()
    if "[" in alt or "]" in alt:
        return "BND"
    ref = get(row, "REF")
    # Sequence-resolved indels of SV size are not small variants simply
    # because the ALT is literal rather than symbolic.
    if re.fullmatch(r"[ACGTN]+", ref, re.I) and re.fullmatch(r"[ACGTN]+", alt, re.I):
        delta = len(alt) - len(ref)
        if delta >= 50:
            return "INS"
        if delta <= -50:
            return "DEL"
    return "SMALL"


def sv_matches(row, truth, method, tolerance):
    """Exploratory symbolic-SV matching; inspect confirmed events manually."""
    symbol = "GENE" if method == "custom" else "GENE_SYMBOL"
    contig = "CHROM" if method == "custom" else "CONTIG"
    if gene(get(row, symbol)) != gene(truth["gene"]):
        return False
    if chromosome(get(row, contig)) != chromosome(truth["chrom"]):
        return False
    requested_type = truth["svtype"].upper()
    if requested_type not in {"DEL", "DUP", "INV", "INS"}:
        return False
    if variant_type(row, method) != requested_type:
        return False
    start = rank_number(row, "START")
    end = rank_number(row, "END")
    if start is None or end is None:
        return False
    try:
        reference_start = int(truth["pos"])
        reference_end = int(truth["end"])
    except ValueError:
        return False
    if abs(start - reference_start) > tolerance:
        return False
    return requested_type == "INS" or abs(end - reference_end) <= tolerance


def matched_event(hits):
    """Report exact event identity or an explicitly ambiguous coordinate match."""
    by_id = {}
    for row in hits:
        by_id[row["SV_ID"]] = row
    if len(by_id) != 1:
        return None, "AMBIGUOUS_SV_MATCH" if by_id else "NO_SV_MATCH"
    return next(iter(by_id.values())), "UNIQUE_SV_MATCH_REVIEW_ALLELE"


def compare(rows, truth, genomiser_genes, genomiser_variants, tolerance=500):
    """No global SV rank or custom gene rank; keep native model rank separate."""
    svs = sv_gene_rows(rows)
    details = []
    for confirmed in truth:
        symbol = gene(get(confirmed, "gene"))
        kind = get(confirmed, "variant_class").upper() or "GENE_ONLY"
        if not symbol:
            raise ValueError("Confirmed truth entries must specify a gene")
        model_ranks = [rank_number(row, "#RANK") for row in genomiser_genes
                       if gene(get(row, "GENE_SYMBOL")) == symbol]
        native_rank = min((n for n in model_ranks if n is not None), default=None)
        result = dict(sample_id=confirmed["sample_id"], gene=symbol, variant_class=kind,
                      truth_status="CONFIRMED", sv_id=".", rank_group=".", sv_rank=".",
                      genomiser_gene_model_rank=native_rank if native_rank is not None else ".",
                      genomiser_matching_model_rank=".", genomiser_sv_reported="NOT_EVALUATED",
                      sv_matching_status="NOT_COMPARABLE", truth_sv_type=get(confirmed,"svtype") or ".")
        if kind == "SV":
            exact_id = get(confirmed, "sv_id", "SV_ID")
            coords = all(get(confirmed, name) for name in ("chrom", "pos", "end", "svtype"))
            supported = get(confirmed,"svtype").upper() in {"DEL","DUP","INV","INS"}
            if exact_id:
                hits = [row for row in svs if row["SV_ID"] == exact_id and gene(row["GENE"]) == symbol]
                if coords and supported:
                    hits = [row for row in hits if sv_matches(row, confirmed, "custom", tolerance)]
            elif coords and supported:
                hits = [row for row in svs if sv_matches(row, confirmed, "custom", tolerance)]
            else:
                result["sv_matching_status"] = "SV_TRUTH_NOT_EVALUABLE"
                details.append(result)
                continue
            match, status = matched_event(hits)
            result["sv_matching_status"] = status
            if match:
                result.update(sv_id=match["SV_ID"], rank_group=match["SV_RANK_CATEGORY"],
                              sv_rank=int(match["SV_RANK"]),
                              sv_matching_status="EXACT_MASTER_ID" if exact_id else status)
            if coords and supported:
                reported = [row for row in genomiser_variants if sv_matches(row, confirmed, "genomiser", tolerance)]
                result["genomiser_sv_reported"] = "YES" if reported else "NO"
                ranks = [rank_number(row, "#RANK") for row in reported]
                result["genomiser_matching_model_rank"] = min((n for n in ranks if n is not None), default=".")
        elif kind == "GENE_ONLY":
            result["sv_matching_status"] = "GENE_ONLY_NOT_AN_SV_TRUTH"
        details.append(result)
    return details


def summary(details):
    comparable = [row for row in details if row["variant_class"] == "SV"
                  and row["sv_matching_status"] != "SV_TRUTH_NOT_EVALUABLE"]
    found = [row for row in comparable if isinstance(row["sv_rank"], int)]
    groups = {}
    for group in GROUPS:
        matched = [row for row in found if row["rank_group"] == group]
        groups[group] = {"matched_truth_count": len(matched),
                         "within_group_dense_rank_at_most_k": {str(k):
                             sum(row["sv_rank"] <= k for row in matched) / len(matched) if matched else None
                             for k in TOP_K}}
    evaluated_models = [r for r in comparable if r["genomiser_sv_reported"] in {"YES", "NO"}]
    return {"confirmed_truth_count": len(details), "comparable_sv_truth_count": len(comparable),
            "uniquely_matched_sv_count": len(found),
            "ambiguous_sv_matches": sum(r["sv_matching_status"] == "AMBIGUOUS_SV_MATCH" for r in comparable),
            "sv_recovery_fraction": len(found)/len(comparable) if comparable else None,
            "rank_groups": groups,
            "genomiser_reported_sv_fraction": sum(r["genomiser_sv_reported"] == "YES" for r in evaluated_models)/len(evaluated_models) if evaluated_models else None,
            "genomiser_model_rank_at_most_k": {str(k):
                sum(isinstance(r["genomiser_matching_model_rank"],int) and r["genomiser_matching_model_rank"] <= k
                    for r in evaluated_models)/len(evaluated_models) if evaluated_models else None for k in TOP_K},
            "limitations": "Dense SV rank within separate groups; group-specific statistics are conditional on unique matches. Genomiser ranks gene/MOI models, not SV events. Coordinate matches are provisional; absence from Genomiser can reflect filtering. No causal inference or global gene rank."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--genomiser-genes", required=True)
    parser.add_argument("--genomiser-variants", required=True)
    parser.add_argument("--detail-output", required=True)
    parser.add_argument("--summary-output", required=True)
    parser.add_argument("--sv-tolerance", type=int, default=500)
    args = parser.parse_args()
    if args.sv_tolerance < 0:
        parser.error("SV tolerance must be nonnegative")
    truth, fields = read_tsv(args.truth)
    if not {"sample_id","gene","truth_status"}.issubset(fields):
        raise ValueError("Truth requires sample_id, gene, truth_status")
    truth = [row for row in truth if get(row, "sample_id") == args.sample and
             get(row, "truth_status").upper() == "CONFIRMED"]
    if not truth:
        raise ValueError("No independently confirmed truth entries for " + args.sample)
    rows, _ = read_results(args.results)
    genes, gf = read_tsv(args.genomiser_genes)
    variants, vf = read_tsv(args.genomiser_variants)
    if not {"GENE_SYMBOL", "#RANK"}.issubset(gf) or not {"GENE_SYMBOL", "#RANK", "CONTIG", "START", "END", "ALT"}.issubset(vf):
        raise ValueError("Unexpected Genomiser report schema")
    details = compare(rows, truth, genes, variants, args.sv_tolerance)
    Path(args.detail_output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.detail_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(details[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(details)
    Path(args.summary_output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.summary_output).write_text(json.dumps(summary(details), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
