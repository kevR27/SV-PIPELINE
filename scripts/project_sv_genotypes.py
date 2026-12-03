#!/usr/bin/env python3
"""Make a single-patient Genomiser VCF from a merged multi-caller SV callset.

The original VCF and caller genotypes are unchanged. Only complete, exact
caller-ID links can supply a provisional GT; never infer a heterozygote from
call presence, caller count or depth. Phase is not transferred. Missing and
conflicting genotypes stay missing and are reported for every master event.
"""
import csv
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

from build_integrated_sv_gene_tsv import parse_info, normalize_svtype
from sv_evidence_common import breakend, number
from filter_sv_evidence import assess_quality

MISSING = {"", ".", "NA", "N/A", "NONE", "NULL", "NAN"}
EXACT_LINKS = {"IDLIST", "SURVIVOR_FORMAT_ID"}


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def consensus(row, min_gq=20, min_dp=5):
    if row.get("CALLER_EVIDENCE_MATCH") not in EXACT_LINKS:
        return "./.", "NO_COMPLETE_CALLER_ID_LINK"
    if row.get("CALLER_COUNT") in {"0", 0}:
        return "./.", "NO_CALLER_GENOTYPE"
    try:
        records = json.loads(row.get("CALLER_EVIDENCE_JSON", "[]"))
    except (ValueError, TypeError):
        return "./.", "CALLER_EVIDENCE_UNAVAILABLE"
    if not isinstance(records, list):
        return "./.", "CALLER_EVIDENCE_UNAVAILABLE"
    genotypes = set()
    for record in records:
        if not isinstance(record, dict) or record.get("EVIDENCE_STATUS") != "PASS":
            continue
        flags = {x.strip().upper() for x in re.split(r"[;,|]", str(record.get("EVIDENCE_FLAGS", ".")))} - MISSING - {"PASS"}
        flags.update(assess_quality(record, min_gq, min_dp))
        if row.get("SVTYPE") in {"BND", "TRA"}:
            flags.discard("NO_SVLEN")
        # Reference-only calls are kept as contradictory genotype evidence
        # if no other QC issue applies; never silently prefer an ALT call.
        flags.discard("REFERENCE_ONLY_GT")
        # A reported GT is provisional, not validated clinical zygosity.
        if flags:
            continue
        gt = str(record.get("CALLER_GT", "."))
        if re.fullmatch(r"[01](?:[/|][01])?", gt):
            genotypes.add("/".join(sorted(re.split(r"[/|]", gt))))
    if len(genotypes) > 1:
        return "./.", "CONFLICTING_CALLER_GT"
    if not genotypes:
        return "./.", "NO_USABLE_CALLER_GT"
    gt = next(iter(genotypes))
    if "1" not in gt:
        return "./.", "REFERENCE_ONLY_CONFLICT"
    return gt, "PROVISIONAL_CALLER_GT"


def event_identity(row):
    """Check that saved genotype evidence belongs to the same master event."""
    def chrom(value):
        contig = str(value).removeprefix("chr").upper()
        return "MT" if contig in {"M", "MT"} else contig
    kind = normalize_svtype(row.get("SVTYPE", "."))
    contig, start = chrom(row.get("CHROM", ".")), number(row.get("START"))
    if contig in MISSING or start is None or start < 1:
        raise ValueError("Invalid master event coordinate in genotype evidence")
    alleles = (row.get("REF", "."), row.get("ALT", "."))
    if kind == "BND":
        _, _, partner, partner_pos, orientation = breakend(row)
        return (contig, start, kind, chrom(partner), partner_pos), (*alleles, orientation)
    end = number(row.get("END")) if kind in {"DEL", "DUP", "INV", "CNV"} else None
    length = number(row.get("SVLEN")) if kind == "INS" else None
    return (contig, start, kind, end), (*alleles, length)


def vcf_identity(fields):
    info = parse_info(fields[7])
    alt = fields[4]
    kind = normalize_svtype(info.get("SVTYPE", "."))
    if kind == ".":
        if "[" in alt or "]" in alt:
            kind = "BND"
        elif alt.startswith("<") and alt.endswith(">"):
            kind = normalize_svtype(alt[1:-1])
    return event_identity({"CHROM":fields[0], "START":fields[1], "SVTYPE":kind,
                           "END":info.get("END","."), "REF":fields[3], "ALT":alt,
                           "SVLEN":info.get("SVLEN","."), "INFO_CT":info.get("CT","."),
                           "CHR2":info.get("CHR2","."), "POS2":info.get("POS2",".")})


def load_genotypes(path, min_gq, min_dp):
    # Literal SV alleles and annotation JSON can exceed csv's default limit.
    csv.field_size_limit(sys.maxsize)
    by_id = {}
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"SV_ID", "CHROM", "START", "END", "SVTYPE", "CALLER_EVIDENCE_MATCH", "CALLER_EVIDENCE_JSON"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Integrated evidence lacks original caller ID/genotype evidence; rebuild the upstream evidence table")
        for row in reader:
            ident = row["SV_ID"]
            if ident in MISSING:
                raise ValueError("Integrated evidence has a missing master SV ID")
            identity, result = event_identity(row), consensus(row, min_gq, min_dp)
            if ident in by_id:
                previous_identity, previous_result = by_id[ident]
                if previous_identity != identity:
                    raise ValueError(f"Different event geometry for genotype evidence ID {ident}")
                if previous_result != result:
                    result = ("./.", "CONFLICTING_EVENT_EVIDENCE")
            by_id[ident] = identity, result
    return by_id


def project(source, evidence, output, audit, sample, min_gq=20, min_dp=5):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", sample):
        raise ValueError("Invalid patient sample identifier")
    if Path(source).resolve() == Path(output).resolve():
        raise ValueError("Cannot overwrite the master VCF")
    by_id = load_genotypes(evidence, min_gq, min_dp)
    seen, counts, header = set(), Counter(), False
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    Path(audit).parent.mkdir(parents=True, exist_ok=True)
    with open_text(source) as infile, open(output, "w", encoding="utf-8") as out, open(audit, "w", encoding="utf-8", newline="") as log:
        writer = csv.writer(log, delimiter="\t", lineterminator="\n")
        writer.writerow(["SV_ID", "PROJECTED_GT", "GT_STATUS"])
        for line in infile:
            if line.startswith("##FORMAT="):
                continue  # all caller-specific FORMAT definitions remain in the master
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#CHROM"):
                if header:
                    raise ValueError("Duplicate #CHROM header")
                out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Provisional genotype from linked original caller records">\n')
                out.write("\t".join(line.rstrip("\n").split("\t")[:8] + ["FORMAT", sample]) + "\n")
                header = True
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if not header or len(fields) < 8:
                raise ValueError("Malformed master VCF")
            ident = fields[2]
            if ident in MISSING or ident in seen:
                raise ValueError("Master VCF requires unique nonmissing IDs")
            seen.add(ident)
            if ident not in by_id:
                raise ValueError(f"Missing integrated genotype evidence for master ID {ident}")
            identity, (gt, status) = by_id[ident]
            coordinates, saved_alleles = identity
            master_coordinates, master_alleles = vcf_identity(fields)
            if coordinates != master_coordinates:
                raise ValueError(f"Integrated genotype evidence does not match master coordinates/type: {ident}")
            for saved, master in zip(saved_alleles, master_alleles):
                if saved not in {None, "", "."} and master not in {None, "", "."} and saved != master:
                    raise ValueError(f"Different alleles for master SV {ident} in saved genotype evidence")
            if "," in fields[4]:
                gt, status = "./.", "MULTIALLELIC_GT_UNRESOLVED"
            out.write("\t".join(fields[:8] + ["GT", gt]) + "\n")
            writer.writerow([ident, gt, status])
            counts[status] += 1
    if not header or seen != set(by_id):
        raise ValueError("Master VCF and integrated evidence have different SV ID universes")
    return dict(counts)
