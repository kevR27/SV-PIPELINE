"""Read the authoritative results without inventing a gene or global event rank."""
import csv
import gzip
import sys
from pathlib import Path

from sv_evidence_common import gene_symbols

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}
GROUPS = {"ACMG_CLASSIFIED_CNV": 0, "OTHER_SV": 1}
RANK_LABELS = {"genomiser": "Genomiser", "ACMG_CLASSIFIED_CNV": "Classified CNV", "OTHER_SV": "Other SV"}
REVIEW_COLUMNS = [
    "SV_RANK", "SV_RANK_CATEGORY", "GENOMISER_MODEL_RANK", "GENE", "PANEL_STATUS",
    "WHY_INCLUDED", "ACTION_GROUP", "ACTION_GENES", "CANDIDATE_STATUS", "SOURCE",
    "RESULT_ROW", "SV_ID", "SVTYPE", "CHROM", "START", "END", "CHR2", "POS2",
    "SV_SIZE_BP", "SV_GENE_RELATIONSHIP", "PANEL_REGION", "GENOMISER_SCORE",
    "GENOMISER_MOI", "ALLELE_DISEASE_NAME", "ACMG_CLASS", "POPULATION_AF",
    "FILTER", "QUALITY_CHECK", "BLACKLIST_STATUS",
    "DEPTH_SUPPORT_CLASS", "REF", "ALT",
]

def read_results(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"SOURCE", "SV_ID", "GENE", "SV_RANK_CATEGORY", "SV_RANK"}
        if not required.issubset(reader.fieldnames or []) or "WHY_INCLUDED" in reader.fieldnames:
            raise ValueError("Expected the authoritative sample results table")
        return list(reader), list(reader.fieldnames)

def event_order(row):
    return GROUPS[row["SV_RANK_CATEGORY"]], int(row["SV_RANK"]), row["SV_ID"], row["GENE"]

def sv_gene_rows(rows):
    """One row per master SV–gene pair; retain the explicit no-gene rows."""
    pairs = {}
    for original in rows:
        if original["SOURCE"] != "SV":
            continue
        row = {k: v for k, v in original.items() if not k.startswith("GENOMISER_")}
        key = row["SV_ID"], row["GENE"]
        if not key[0] or key[0] in MISSING:
            raise ValueError("Master SV has no ID")
        event_order(row)
        if key in pairs and pairs[key] != row:
            raise ValueError("Conflicting evidence for SV–gene pair: " + str(key))
        pairs[key] = row
    return sorted(pairs.values(), key=event_order)

def event_rows(rows):
    """One row per original master ID; select only agreed event-level fields."""
    fields = ("SV_ID", "SVTYPE", "CHROM", "START", "END", "CHR2", "POS2", "SVLEN",
              "REF", "ALT", "SV_RANK_CATEGORY", "SV_RANK", "SV_RANK_TIE_COUNT", "ACMG_CLASS",
              "FILTER", "QUAL", "POPULATION_AF", "AF_STATUS", "CALLER_COUNT",
              "SV_SIZE_BP")
    events = {}
    conflicts = set()
    for row in sv_gene_rows(rows):
        ident = row["SV_ID"]
        event = {field: row.get(field, ".") for field in fields}
        if ident in events:
            for field in fields:
                old, new = events[ident][field], event[field]
                if (ident, field) in conflicts:
                    continue
                if old in MISSING:
                    events[ident][field] = new
                elif new not in MISSING and old != new:
                    if field in {"SV_ID","SVTYPE","CHROM","START","END","CHR2","POS2","SVLEN","REF","ALT","SV_RANK_CATEGORY","SV_RANK","SV_RANK_TIE_COUNT","ACMG_CLASS"}:
                        raise ValueError(f"Conflicting event-level field {field} for {ident}")
                    events[ident][field] = "."
                    conflicts.add((ident, field))
        else:
            events[ident] = event
    return list(events.values())

def write_sv_view(path, output):
    rows, fields = read_results(path)
    pairs = sv_gene_rows(rows)
    # Verify event geometry and order before any plotting.
    event_rows(rows)
    columns = [field for field in fields if not field.startswith("GENOMISER_")]
    if "GENES" in columns:
        for row in pairs:
            row["GENES"] = row["GENE"]
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(output).endswith(".gz") else open
    with opener(output, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(pairs)
    return output


def top_genes(rows, count, rank_source, category=None):
    """Select unique genes by their best existing rank, including cutoff ties."""
    field = "GENOMISER_MODEL_RANK" if rank_source == "genomiser" else "SV_RANK"
    best = {}
    for row in rows:
        if rank_source == "sv" and (row["SOURCE"] != "SV" or row["SV_RANK_CATEGORY"] != category):
            continue
        genes = gene_symbols(row["GENE"])
        # A combined or unresolved label cannot establish one gene's rank.
        if len(genes) != 1 or genes[0] == "UNKNOWN":
            continue
        raw = str(row.get(field, ".")).strip()
        if raw.upper() in MISSING:
            continue
        try:
            rank = int(raw)
        except ValueError:
            raise ValueError(f"Invalid {field} for {genes[0]}: {raw}") from None
        if rank < 1:
            raise ValueError(f"Invalid {field} for {genes[0]}: {raw}")
        best[genes[0]] = min(best.get(genes[0], rank), rank)
    if not best:
        return set(), None
    cutoff = sorted(best.values())[min(count, len(best)) - 1]
    return {gene for gene, rank in best.items() if rank <= cutoff}, cutoff


def review_genes(row):
    # ACTION_GENES also records BED-linked mtDNA genes absent from native GENE.
    return set(gene_symbols(row["GENE"])) | set(gene_symbols(row.get("ACTION_GENES")))


def compact_row(row, row_number, reasons):
    """Keep the original ranks even if a different row qualified this gene."""
    result = {field: row.get(field, ".") for field in REVIEW_COLUMNS}
    result["RESULT_ROW"] = row.get("RESULT_ROW", row_number)
    result["WHY_INCLUDED"] = " | ".join(reasons)
    for field in ("REF", "ALT"):
        if len(result[field]) > 50:
            result[field] = "See full results"
    return result


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Select top genes from results, keeping their existing evidence rows.")
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="Review TSV or TSV.gz; never replaces the full results")
    parser.add_argument("--top-genes", type=int, default=200)
    parser.add_argument("--rank-source", required=True, choices=["genomiser", "sv", "all"], help="all selects each native ranking independently plus both optic-atrophy clinical groups")
    parser.add_argument("--sv-category", choices=list(GROUPS), help="Required with --rank-source sv; ranks are separate by category")
    parser.add_argument("--keep-genes", type=Path, help="Also keep genes from this one-symbol-per-line list, regardless of rank")
    parser.add_argument("--keep-actionable", action="store_true", help="Also keep all annotated optic-atrophy management and relevant ACMG SF genes; not a pathogenicity filter")
    args = parser.parse_args()
    if args.top_genes < 1:
        parser.error("--top-genes must be positive")
    if (args.rank_source == "sv") != bool(args.sv_category):
        parser.error("Use --sv-category only and always with --rank-source sv")
    if args.output.resolve() == args.input.resolve() or args.output.exists():
        parser.error("Choose a new output path; existing files are not overwritten")

    rows, fields = read_results(args.input)
    combined = args.rank_source == "all"
    if combined and "GENOMISER_MODEL_RANK" not in fields:
        parser.error("Expected GENOMISER_MODEL_RANK in the authoritative results")
    rankings = [("genomiser", None), *(("sv", category) for category in GROUPS)] if combined else [(args.rank_source, args.sv_category)]
    selections = {}
    cutoffs = []
    for source, category in rankings:
        genes, cutoff = top_genes(rows, args.top_genes, source, category)
        label = RANK_LABELS[category or source]
        selections[label] = genes
        cutoffs.append(f"{label}: {cutoff if cutoff is not None else 'unavailable'} ({len(genes)} genes)")
    selected = set().union(*selections.values())
    ranked_count = len(selected)
    keep = set()
    if args.keep_actionable or combined:
        if not {"ACTION_GENES", "ACTION_GROUP", "ACTION_LIST_VERSION"}.issubset(fields):
            parser.error("Rebuild results with the action gene annotations before using --keep-actionable")
        selections["Clinical list"] = {gene for row in rows for gene in gene_symbols(row["ACTION_GENES"])}
        keep.update(selections["Clinical list"])
    if args.keep_genes:
        selections["Additional list"] = set()
        with args.keep_genes.open(encoding="utf-8-sig") as handle:
            for line_number, line in enumerate(handle, 1):
                text = line.strip()
                if not text or text.startswith("#"):
                    continue
                if gene_symbols(text) != [text.upper()] or any(c.isspace() for c in text) or text.upper() == "UNKNOWN":
                    raise ValueError(f"Expected one gene symbol on line {line_number} of {args.keep_genes}")
                selections["Additional list"].add(text.upper())
        keep.update(selections["Additional list"])
    present = {gene for row in rows for gene in review_genes(row)}
    added_count = len((keep & present) - selected)
    selected.update(keep)
    if not combined and ranked_count == 0 and not (keep & present):
        parser.error("No genes have usable ranks and no additional review genes are present")
    retained = []
    for row_number, row in enumerate(rows, 1):
        matching = selected.intersection(review_genes(row))
        if not matching:
            continue
        if combined:
            reasons = [f"{gene} ({label})" for gene in sorted(matching)
                       for label, genes in selections.items() if gene in genes]
            row = compact_row(row, row_number, reasons)
        retained.append(row)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(args.output).endswith(".gz") else open
    with opener(args.output, "xt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REVIEW_COLUMNS if combined else fields,
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(retained)
    print(f"Selected {ranked_count} unique ranked genes; native cutoffs including ties: {'; '.join(cutoffs)}; "
          f"added {added_count} additional review genes. "
          f"Wrote {len(retained)} rows to {args.output}.", file=sys.stderr)
    if keep - present:
        print("Keep-list genes absent from results: " + ", ".join(sorted(keep - present)), file=sys.stderr)


if __name__ == "__main__":
    main()
