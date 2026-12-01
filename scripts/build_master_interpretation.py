#!/usr/bin/env python3
"""Single per-patient workbook for SRS/LRS candidate interpretation.

This is a non-destructive presentation layer: it never changes the calls,
ACMG classifications, evidence scores or underlying TSVs. Review notes are
reconciled by the exact (SV_ID, GENE) key, not by row position.
"""
import argparse
import csv
import json
import math
import os
import tempfile
from collections import OrderedDict
from pathlib import Path
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

# A field maps to the existing, authoritative clinical TSV. The later FINAL
# score is chosen over the earlier display score; these are not summed.
REVIEW = OrderedDict([
    ("CLINICAL_RANK", ("CLINICAL_REVIEW_RANK",)),
    ("SV_ID", ("SV_ID",)), ("GENE", ("GENE",)),
    ("SV_TYPE", ("SVTYPE",)), ("CHROM", ("CHROM",)),
    ("START", ("START",)), ("END", ("END",)),
    ("PANEL", ("PANEL_STATUS",)),
    ("CLINICAL_GROUP", ("CLINICAL_REVIEW_GROUP",)),
    ("CNV_CLASS", ("CLINICAL_CNV_CLASS",)),
    ("CUSTOM_GENE_TIER", ("FINAL_GENE_RELEVANCE_TIER", "GENE_RELEVANCE_TIER")),
    ("HPO_MATCH", ("CLINICAL_HON_RELEVANCE",)),
    ("GENOMISER_RANK", ("GENOMISER_GENE_RANK",)),
    ("SV_GENE_EFFECT", ("SV_GENE_EFFECT",)),
    ("MECHANISM", ("CLINICAL_MECHANISM_CLASS",)),
    ("INHERITANCE", ("CLINICAL_INHERITANCE_STATUS",)),
    ("TECHNICAL_STATUS", ("CLINICAL_TECHNICAL_STATUS",)),
    ("DEPTH_STATUS", ("CLINICAL_DEPTH_STATUS",)),
    ("POPULATION_STATUS", ("CLINICAL_POPULATION_STATUS",)),
    ("REVIEW_FLAGS", ("CLINICAL_REVIEW_FLAGS",)),
    ("MISSING_EVIDENCE", ("CLINICAL_MISSING_OR_CONTEXT_NOTES",)),
])
EVIDENCE = OrderedDict([
    ("SV_ID", ("SV_ID",)), ("GENE", ("GENE",)),
    ("CUSTOM_EVENT_RANK", ("FINAL_EVENT_RANK_GLOBAL", "EVENT_RANK_GLOBAL")),
    ("CUSTOM_GENE_SCORE", ("FINAL_GENE_RELEVANCE_DISPLAY_SCORE", "GENE_RELEVANCE_DISPLAY_SCORE")),
    ("PATIENT_HPO_RESNIK", ("HPO_QUERY_RESNIK_NORMALIZED",)),
    ("HPO_SCOPE", ("CLINICAL_HON_QUERY_SCOPE",)),
    ("GENOMISER_GENE_RANK", ("GENOMISER_GENE_RANK",)),
    ("GENOMISER_GENE_SCORE", ("GENOMISER_GENE_SCORE",)),
    ("GENOMISER_HPO_SCORE", ("GENOMISER_GENE_PHENOTYPE_SCORE",)),
    ("GENOMISER_VARIANT_SCORE", ("GENOMISER_GENE_VARIANT_SCORE",)),
    ("GENOMISER_SV_MATCH", ("GENOMISER_SV_MATCH_STATUS",)),
    ("GENOMISER_MODEL_MOI", ("GENOMISER_MODEL_MOI",)),
    ("SV_GENE_RELATIONSHIP", ("SV_GENE_RELATIONSHIP",)),
    ("VEP_CONSEQUENCES", ("VEP_CONSEQUENCES",)),
    ("VEP_STRUCTURAL_EFFECT", ("VEP_STRUCTURAL_EFFECT",)),
    ("VEP_EXON", ("VEP_EXON",)),
    ("VEP_CANONICAL_TRANSCRIPTS", ("VEP_CANONICAL_TRANSCRIPTS",)),
    ("VEP_MATCH_STATUS", ("VEP_MATCH_STATUS",)),
    ("ANNOTSV_CNV_CLASS", ("CLINICAL_CNV_CLASS",)),
    ("ANNOTSV_CNV_SCORE", ("ACMG_CNV_SCORE",)),
    ("ANNOTSV_CRITERIA", ("ANNOTSV_RANKING_CRITERIA",)),
    ("ANNOTSV_CLASS_SOURCE", ("ANNOTSV_CLASSIFICATION_SOURCE",)),
    ("ANNOTSV_CLASS_CONFLICT", ("ANNOTSV_CLASSIFICATION_CONFLICT",)),
    ("ANNOTSV_CLASS_AUDIT", ("CLINICAL_CNV_CLASS_AUDIT",)),
    ("CLINGEN_HI", ("CLINGEN_HI",)),
    ("CLINGEN_TS", ("CLINGEN_TS",)),
    ("GENCC_MOI", ("GENCC_MOI",)),
    ("OMIM_INHERITANCE", ("OMIM_INHERITANCE",)),
    ("ALLELE_DISEASE_MODEL", ("ALLELE_DISEASE_ID",)),
    ("ALLELE_MECHANISM", ("ALLELE_DISEASE_MECHANISM_STATUS",)),
    ("CALLERS", ("CALLERS",)),
    ("CALLER_COUNT", ("CALLER_COUNT",)),
    ("CALLER_READ_SUPPORT", ("CALLER_READ_SUPPORT",)),
    ("CALLER_FLAGS", ("CALLER_EVIDENCE_FLAGS",)),
    ("DEPTH_RATIO", ("DEPTH_RATIO",)),
    ("DEPTH_PATTERN", ("DEPTH_PATTERN",)),
    ("POPULATION_MAX_AF", ("CLINICAL_MAX_REPORTED_AF",)),
    ("POPULATION_SOURCES", ("CLINICAL_POPULATION_SOURCES",)),
    ("SV_PATHOGENIC_DATABASES", ("SV_PATHOGENIC_DB_SOURCE",)),
    ("SV_BENIGN_DATABASES", ("SV_BENIGN_DB_SOURCE",)),
])
MANUAL = ["WHY_GENE_MATTERS_REVIEW", "CONTRADICTORY_EVIDENCE_REVIEW",
          "NEXT_CHECK", "REVIEW_DECISION", "VALIDATION_STATUS",
          "VALIDATION_METHOD", "REVIEW_NOTES", "REVIEWER", "REVIEW_DATE"]
NUMERIC = {"CLINICAL_RANK", "START", "END", "GENOMISER_RANK",
           "CUSTOM_EVENT_RANK", "CUSTOM_GENE_SCORE", "PATIENT_HPO_RESNIK",
           "GENOMISER_GENE_RANK", "GENOMISER_GENE_SCORE",
           "GENOMISER_HPO_SCORE", "GENOMISER_VARIANT_SCORE",
           "ANNOTSV_CNV_SCORE", "CALLER_COUNT", "DEPTH_RATIO", "POPULATION_MAX_AF"}
NAVY, LIGHT = "233A56", "EEF3F8"


def clean(value):
    value = "" if value is None else str(value).strip().replace("\x00", "")
    return "." if value.upper() in {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"} else value


def choose(row, fields):
    for field in fields:
        value = clean(row.get(field))
        if value != ".":
            return value
    return "."


def key(row):
    return clean(row.get("SV_ID")), clean(row.get("GENE"))


def clinical_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as file:
        reader = csv.DictReader(file, delimiter="\t")
        if not {"SV_ID", "GENE"}.issubset(reader.fieldnames or []):
            raise ValueError("Final clinical TSV requires exact SV_ID and GENE columns")
        rows, seen = [], set()
        for lineno, row in enumerate(reader, 2):
            ident = key(row)
            if ident[0] == "." or ident in seen:
                raise ValueError(f"Missing/duplicate exact SV_ID + GENE at line {lineno}: {ident}")
            seen.add(ident)
            rows.append(row)
    return rows


def previous_manual(output, root, sample, platform):
    old = {}
    if output.is_file():
        wb = load_workbook(output, read_only=True, data_only=True)
        try:
            if "Review" not in wb:
                raise ValueError("Existing master workbook lacks Review; refusing to overwrite notes")
            # Archive rows must survive repeated rebuilds and restore their
            # annotations if a previously missing event is called again.
            for sheet_name in ["Review", "Archived_reviews"]:
                if sheet_name not in wb:
                    continue
                records = wb[sheet_name].iter_rows(values_only=True)
                headers = list(next(records, []))
                if not {"SV_ID", "GENE"}.issubset(headers):
                    raise ValueError(f"Existing {sheet_name} has no SV_ID and GENE")
                for values in records:
                    item = dict(zip(headers, values))
                    ident = key(item)
                    if ident[0] == ".":
                        continue
                    if ident in old:
                        raise ValueError(f"Duplicate previous review key: {ident}")
                    old[ident] = {field: str(item.get(field) or "") for field in MANUAL}
        finally:
            wb.close()
        return old
    # Import the old editable reviewer notes exactly once.
    candidates = []
    if platform == "lrs":
        candidates.append(root / "plots_reanalysis" / "00_start_here" / f"{sample}_candidate_review.tsv")
    candidates.append(root / "plots" / "00_start_here" / f"{sample}_candidate_review.tsv")
    for path in candidates:
        if path.is_file():
            with path.open(newline="", encoding="utf-8-sig") as file:
                reader = csv.DictReader(file, delimiter="\t")
                if {"SV_ID", "GENE"}.issubset(reader.fieldnames or []):
                    for row in reader:
                        ident = key(row)
                        if ident in old:
                            raise ValueError(f"Duplicate legacy reviewer key: {ident}")
                        old[ident] = {field: str(row.get(field) or "") for field in MANUAL}
            break
    return old


def make_sheet(wb, name, headers):
    sheet = wb.create_sheet(name)
    sheet.append(list(headers))
    sheet.freeze_panes = "D2"
    sheet.sheet_view.showGridLines = False
    sheet.row_dimensions[1].height = 38
    for cell in sheet[1]:
        cell.font = Font(bold=True, color="FFFFFF", size=10)
        cell.fill = PatternFill("solid", fgColor=NAVY)
        cell.alignment = Alignment(wrap_text=True, vertical="center")
    return sheet


def put(sheet, values):
    headings = [c.value for c in sheet[1]]
    cooked = []
    for field, value in zip(headings, values):
        if field in NUMERIC and clean(value) != ".":
            try:
                number = float(str(value))
                if math.isfinite(number):
                    value = int(number) if number.is_integer() else number
            except (TypeError, ValueError):
                pass
        # Treat variant annotations as literal Excel strings, never formulas.
        if isinstance(value, str) and value.startswith(("=", "+", "-", "@")):
            value = "'" + value
        cooked.append(value)
    sheet.append(cooked)


def finish(sheet, wide=()):
    sheet.auto_filter.ref = sheet.dimensions
    for col, cell in enumerate(sheet[1], 1):
        field = str(cell.value)
        width = 32 if field in wide else (24 if len(field) > 20 else 18)
        sheet.column_dimensions[get_column_letter(col)].width = width
    for row in sheet.iter_rows(min_row=2):
        if row[0].row % 2 == 0:
            for cell in row:
                cell.fill = PatternFill("solid", fgColor=LIGHT)


def build(clinical, sample, platform, output):
    clinical, output = Path(clinical).resolve(), Path(output)
    root = clinical.parents[2]
    items = clinical_rows(clinical)
    old = previous_manual(output, root, sample, platform)
    wb = Workbook()
    wb.remove(wb.active)
    review = make_sheet(wb, "Review", list(REVIEW) + MANUAL)
    evidence = make_sheet(wb, "Evidence", list(EVIDENCE))
    seen = set()
    for item in items:
        ident = key(item)
        seen.add(ident)
        cols = {name: choose(item, source) for name, source in REVIEW.items()}
        cols["SV_ID"], cols["GENE"] = ident
        put(review, [cols[name] for name in REVIEW] +
            [old.get(ident, {}).get(field, "") for field in MANUAL])
        detail = {name: choose(item, source) for name, source in EVIDENCE.items()}
        if cols["SV_TYPE"].upper() not in {"DEL", "DUP"}:
            detail["ANNOTSV_CNV_SCORE"] = "."
        put(evidence, [detail[name] for name in EVIDENCE])
    # Never silently discard earlier manual decisions when ranks/calls change.
    retired = {k: v for k, v in old.items() if k not in seen and any(v.values())}
    if retired:
        archive = make_sheet(wb, "Archived_reviews", ["SV_ID", "GENE", *MANUAL])
        for (sv_id, gene), values in sorted(retired.items()):
            put(archive, [sv_id, gene, *[values.get(f, "") for f in MANUAL]])
        finish(archive)
    finish(review, {"SV_ID", "GENE", "REVIEW_FLAGS", "MISSING_EVIDENCE",
                    "MECHANISM", "INHERITANCE", *MANUAL})
    finish(evidence, {"SV_ID", "VEP_CONSEQUENCES", "ANNOTSV_CRITERIA",
                      "CALLER_READ_SUPPORT", "ANNOTSV_CLASS_AUDIT"})

    info = make_sheet(wb, "Sample_QC", ["ITEM", "VALUE", "SOURCE"])
    context_file = root / "clinical" / f"{sample}.clinical_context.json"
    context = json.loads(context_file.read_text()) if context_file.is_file() else {}
    if not isinstance(context, dict):
        raise ValueError("Clinical context JSON must be a mapping")
    put(info, ["SAMPLE", sample, "Input sample ID"])
    put(info, ["PLATFORM", platform.upper(), "Input platform"])
    put(info, ["HPO_FALLBACK_APPLIED",
               str(context.get("hpo_confirmed_oa_fallback_applied", "NOT_AVAILABLE")),
               str(context_file)])
    terms = context.get("hpo_scoring_terms", [])
    put(info, ["HPO_SCORING_TERMS",
               "; ".join(str(x) for x in terms) if isinstance(terms, list) else "NOT_AVAILABLE",
               str(context_file)])
    term_sources = context.get("hpo_scoring_term_sources", {})
    put(info, ["HPO_TERM_PROVENANCE", json.dumps(term_sources, sort_keys=True),
               str(context_file)])
    qc_files = [
        root / "qc" / f"{sample}.wgs_qc_summary.tsv",
        root / "qc" / f"{sample}.dorado_qc.tsv",
        root / "qc" / f"{sample}.n50.tsv",
        root / "coverage" / f"{sample}.mosdepth.summary.txt",
    ]
    for qc in qc_files:
        if not qc.is_file():
            continue
        if qc.suffix == ".tsv":
            with qc.open(newline="", encoding="utf-8-sig") as fh:
                for index, row in enumerate(csv.DictReader(fh, delimiter="\t")):
                    if index >= 4:
                        break
                    for k, v in row.items():
                        put(info, [k, clean(v), str(qc)])
        else:
            for index, line in enumerate(qc.read_text(errors="replace").splitlines()[:100], 1):
                put(info, [f"{qc.name}: line {index}", line, str(qc)])
    finish(info, {"ITEM", "VALUE", "SOURCE"})

    sources = make_sheet(wb, "Sources", ["SOURCE", "STATUS", "FULL_PATH", "PURPOSE"])
    paths = [
        ("Clinical ranked", clinical, "Authoritative candidate input"),
        ("Clinical context", context_file, "Phenotype and fallback provenance"),
        ("AnnotSV full", root / "sv" / "annotsv" / f"{sample}_merged_SV.annotsv.tsv", "Raw SV/gene and ACMG annotations"),
        ("Caller support", root / "sv" / "merged" / f"{sample}_caller_support_summary.tsv", "Caller agreement and read evidence"),
        ("Allele assessment", root / "gene_discovery" / f"{sample}_allele_assessment.tsv", "Inheritance and mechanism audit"),
        ("Final ranked SV", root / "gene_discovery" / "final" / f"{sample}_sv_gene_candidates.ranked.tsv", "Full custom ranking"),
        ("Genomiser genes", root / "genomiser" / f"{sample}.genomiser.genes.tsv", "Independent gene/model scoring"),
        ("Genomiser variants", root / "genomiser" / f"{sample}.genomiser.variants.tsv", "Variants reported by Genomiser"),
        ("Confirmed-truth benchmark", root / "benchmark" / f"{sample}.genomiser_vs_custom.tsv", "Benchmark using independently curated diagnoses"),
    ]
    if platform == "srs":
        paths.extend([
            ("Integrated SV/gene", root / "gene_discovery" / f"{sample}_integrated_SV_gene_analysis.tsv", "SRS integrated evidence"),
            ("Supporting evidence", root / "gene_discovery" / f"{sample}_integrated_SV_gene_with_supporting_evidence.tsv", "SRS secondary evidence"),
            ("VEP", root / "sv" / "vep" / f"{sample}_SV_VEP.summary.tsv", "Transcript consequences"),
        ])
    else:
        paths.extend([
            ("Integrated SV/gene", root / "gene_discovery" / f"{sample}_integrated_SV_gene_analysis.final.tsv.gz", "LRS compressed multimodal evidence"),
            ("VEP", root / "sv" / "vep" / f"{sample}_SV_VEP.gene_summary.tsv", "Transcript consequences"),
            ("LongPhase SV", root / "phasing_longphase" / f"{sample}.longphase_SV.vcf.gz", "SV phasing evidence"),
        ])
    for label, file, purpose in paths:
        put(sources, [label, "PRESENT" if file.is_file() else "NOT_FOUND", str(file), purpose])
    finish(sources, {"FULL_PATH", "PURPOSE"})

    guide = make_sheet(wb, "Read_me", ["TOPIC", "INTERPRETATION"])
    lines = [
        ("First step", "Review has every SV-gene candidate, including non-panel and uncertain events. No filtering occurs here."),
        ("Row identity", "Each unique SV_ID + GENE is one row. A multi-gene CNV is still one genomic event."),
        ("Score simplification", "CUSTOM_GENE_SCORE chooses the final relevance display score and omits the duplicate earlier-stage score."),
        ("Different models", "GENOMISER_GENE_SCORE is a separate model and cannot be summed or directly compared numerically with the custom score."),
        ("CNV classification", "ANNOTSV_CNV_SCORE is the reported ACMG/ClinGen score for DEL/DUP only; it is not a gene score or a confirmed diagnosis."),
        ("Phenotype", "Sample_QC records the HPO scoring terms and whether HP:0000648 came from a confirmed cohort fallback."),
        ("Evidence", "Evidence shows major retained annotations; Sources locates full raw AnnotSV, caller and integrated tables when necessary."),
        ("Unavailable", "Missing evidence is not negative evidence. NOT_FOUND indicates a source file is absent on this filesystem."),
        ("Manual review", "Edit the review note/decision columns in Review. Reruns preserve them by exact SV_ID+GENE."),
        ("Retired calls", "If a previously annotated candidate disappears, manual notes survive in Archived_reviews."),
        ("Validation", "Caller support, depth changes, gene association and Genomiser ranks do not independently validate an SV."),
    ]
    for topic, desc in lines:
        put(guide, [topic, desc])
    finish(guide, {"INTERPRETATION"})

    output.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=".master_", suffix=".xlsx", dir=output.parent)
    os.close(fd)
    try:
        wb.save(temporary)
        os.replace(temporary, output)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    print(f"[OK] {platform} {sample}: {len(items)} SV-gene rows; master={output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clinical", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--platform", required=True, choices=["srs", "lrs"])
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    build(args.clinical, args.sample, args.platform, args.output)


if __name__ == "__main__":
    main()
