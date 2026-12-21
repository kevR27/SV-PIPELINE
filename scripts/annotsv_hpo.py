#!/usr/bin/env python3
"""Run AnnotSV with the same HPO terms as Genomiser.

This is a migration validation step: existing AnnotSV and interpretation files
are not replaced. It fails on a missing score column or a wholly unevaluable
split-gene result, rather than silently accepting a broken phenotype backend.
"""
import argparse
import csv
from contextlib import contextmanager
import fcntl
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

SCORE = "Exomiser_gene_pheno_score"
MISSING = {"", ".", "NA", "N/A", "NONE", "NULL", "NAN", "-1", "-1.0"}


def positive_hpo(packet_path, sample):
    packet = json.loads(Path(packet_path).read_text(encoding="utf-8"))
    if packet.get("subject", {}).get("id") != sample or packet.get("id") != sample:
        raise ValueError("Phenopacket belongs to a different sample")
    terms = set()
    for feature in packet.get("phenotypicFeatures", []):
        if feature.get("excluded") or feature.get("negated"):
            continue
        term = feature.get("type", {}).get("id", "")
        if not re.fullmatch(r"HP:\d{7}", term):
            raise ValueError(f"Invalid positive HPO identifier: {term!r}")
        terms.add(term)
    if not terms:
        raise ValueError("Phenotype validation requires positive patient HPO terms; do not invent them")
    return sorted(terms)


def phenotype_score(value):
    text = str(value if value is not None else "").strip()
    if text.upper() in MISSING:
        return None
    try:
        score = float(text)
    except ValueError:
        return None
    return score if math.isfinite(score) and 0 <= score <= 1 else None


def validate_annotation(path, *, production=False, expected_gene=None):
    # AnnotSV retains literal SV alleles and potentially long annotation fields.
    # Match the field-size handling of build_integrated_sv_gene_tsv.py.
    try:
        csv.field_size_limit(sys.maxsize)
    except OverflowError:
        csv.field_size_limit(2**31 - 1)
    split_genes = set()
    scored_genes = set()
    positive_genes = set()
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        required = {"Annotation_mode", "Gene_name", SCORE}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Native AnnotSV phenotype output missing required columns: "
                             + ", ".join(sorted(required - set(reader.fieldnames or []))))
        for row in reader:
            if row["Annotation_mode"].strip().lower() != "split":
                continue
            gene = row["Gene_name"].strip().upper()
            if gene in MISSING or any(c in gene for c in ";,|"):
                continue
            split_genes.add(gene)
            score = phenotype_score(row[SCORE])
            if score is not None:
                scored_genes.add(gene)
                if score > 0:
                    positive_genes.add(gene)
    if expected_gene and expected_gene.strip().upper() not in positive_genes:
        raise ValueError("Expected positive-control gene has no valid nonzero split-gene score: " + expected_gene)
    if production and not expected_gene:
        return len(split_genes), len(scored_genes), len(positive_genes)
    if not split_genes:
        raise ValueError("No split-gene rows; use a genic positive-control sample for validation")
    if not scored_genes:
        raise ValueError("All native Exomiser gene phenotype scores are missing/invalid. "
                         "Check AnnotSV phenotype resources and Java/backend configuration.")
    if not positive_genes:
        raise ValueError("All evaluated genes scored zero. Validate the backend using a known phenotype-matched positive control before migration.")
    return len(split_genes), len(scored_genes), len(positive_genes)


@contextmanager
def annotation_lock():
    """Serialize this user's AnnotSV REST jobs across independent workflows."""
    # Do NOT use a sample-specific lock: SRS and LRS use the same local ports.
    lock_dir = Path.home() / ".cache" / "sv-pipeline"
    lock_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
    path = lock_dir / "annotsv-rest.lock"
    with path.open("a") as lock:
        print(f"Waiting for shared AnnotSV REST lock: {path}", flush=True)
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        print("Acquired shared AnnotSV REST lock", flush=True)
        try:
            yield
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


def report_rest_diagnostics(tmp):
    """Report Java's last output before TemporaryDirectory removes it."""
    logs = sorted(Path(tmp).glob("**/*exomiser.tmp"))
    if not logs:
        print("No Exomiser REST diagnostic log was retained by AnnotSV.", file=sys.stderr, flush=True)
    for path in logs:
        try:
            with path.open("rb") as handle:
                handle.seek(max(0, path.stat().st_size - 65536))
                tail = handle.read().decode("utf-8", errors="replace")
            print(f"--- Exomiser REST diagnostics: {path.name} ---", file=sys.stderr)
            print(tail, file=sys.stderr, flush=True)
        except OSError as exc:
            print(f"Could not read REST diagnostic log {path.name}: {exc}", file=sys.stderr, flush=True)


def run(args):
    hpo = positive_hpo(args.phenopacket, args.sample)
    destination = Path(args.output).resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    # Separate temporary working directory prevents overwriting production annotations.
    with annotation_lock(), tempfile.TemporaryDirectory(prefix=".annotsv-phenotype-", dir=destination.parent) as tmp:
        filename = "phenotype.annotsv.tsv"
        cmd = [
            args.annotsv, "-SVinputFile", str(Path(args.vcf).resolve()),
            "-annotationsDir", str(Path(args.annotations_dir).resolve()),
            "-outputDir", tmp, "-outputFile", filename,
            "-genomeBuild", "GRCh38", "-candidateGenesFile", str(Path(args.panel).resolve()),
            "-candidateGenesFiltering", "0", "-annotationMode", "both",
            "-tx", "ENSEMBL", "-REreport", "1",
            "-benignAF", str(args.benign_af), "-hpo", ",".join(hpo),
        ]
        try:
            subprocess.run(cmd, check=True)
            annotated = Path(tmp) / filename
            total, evaluated, positive = validate_annotation(annotated, production=args.production, expected_gene=args.expected_gene)
            os.replace(annotated, destination)
        except BaseException:
            report_rest_diagnostics(tmp)
            raise
    if args.production and not positive:
        print("WARNING: no nonzero split-gene phenotype scores; do not infer phenotype mismatch or backend validation.")
    print(f"Native AnnotSV phenotype assessment: {evaluated}/{total} split genes evaluated; "
          f"{positive} with nonzero scores; {len(hpo)} positive HPO terms.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--phenopacket", required=True)
    parser.add_argument("--annotations-dir", required=True)
    parser.add_argument("--panel", required=True)
    parser.add_argument("--benign-af", type=float, default=0.01)
    parser.add_argument("--annotsv", default="AnnotSV")
    parser.add_argument("--production", action="store_true", help="Allow all-zero, unavailable or intergenic patient scores; never validates backend")
    parser.add_argument("--expected-gene", help="Known positive control: require a nonzero exact split-gene score")
    parser.add_argument("--output", required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
