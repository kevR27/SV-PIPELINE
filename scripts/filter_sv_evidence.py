#!/usr/bin/env python3
"""
filter_sv_evidence.py

Applies configurable, transparent pre-merge quality control to a single
caller's SV evidence table (the TSV produced by parse_sv_caller_vcf.py)
before that caller's VCF is handed to Jasmine for merging.

Design principle: hard-filter only on evidence that is cheap, caller-agnostic,
and unlikely to discard a real clinical SV (FILTER, read support, SV size).
Everything softer / more caller-specific (precision flag, low genotype
quality, overlap with a low-mappability/segdup blacklist) is written as an
annotation column rather than used to drop the call, so a human reviewer can
still see and evaluate it in the final integrated table.

Outputs:
  --output-tsv   the input table with EVIDENCE_STATUS, EVIDENCE_FAIL_REASONS,
                 and EVIDENCE_FLAGS appended
  --output-ids   a plain-text list of SV_IDs with EVIDENCE_STATUS=PASS,
                 one per line, suitable for `bcftools view -i 'ID=@file'`
"""
from __future__ import annotations
import argparse
import csv
import gzip
from bisect import bisect_left
import re
import sys
from collections import Counter
from pathlib import Path
from sv_evidence_common import breakend, number, sv_length


def set_csv_field_size_limit() -> None:
    """Raise Python's CSV field-size limit as high as the platform permits."""
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            return
        except OverflowError:
            limit //= 10


set_csv_field_size_limit()

MISSING = "."

CANONICAL_CHROMS = {
    *(f"chr{i}" for i in range(1, 23)),
    "chrX",
    "chrY",
    "chrM",
}


def normalize_chrom(value):
    text = str(value or "").strip()
    if text in {"", MISSING}:
        return None
    if text in {"MT", "M", "chrMT", "chrM"}:
        return "chrM"
    if text.startswith("chr"):
        return text
    return "chr" + text


def to_float(v):
    if v in (None, "", MISSING):
        return None
    try:
        return number(v)
    except ValueError:
        return None


def configured_blacklist(config):
    path = config.get("evidence_blacklist_bed")
    if not isinstance(path, str) or not path.strip():
        raise ValueError("Set evidence_blacklist_bed to the reference-matched difficult-region BED")
    return path


class DifficultRegions(dict):
    """BED intervals by contig, with lengths from the matching FASTA index."""

    def __init__(self, reference_lengths):
        super().__init__()
        self.reference_lengths = reference_lengths


def load_blacklist(bed_path, reference_fai=None):
    """Load and validate a nonempty BED; merge overlaps for fast queries."""
    if bed_path is None:
        return {}
    reference = {}
    if reference_fai is not None:
        with open(reference_fai, encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 2:
                    chrom, length = normalize_chrom(fields[0]), int(fields[1])
                    if chrom in reference and reference[chrom] != length:
                        raise ValueError(f"Conflicting reference aliases: {chrom}")
                    reference[chrom] = length
        if not reference:
            raise ValueError("Empty reference FASTA index")
    intervals = DifficultRegions(reference)
    opener = gzip.open if str(bed_path).endswith(".gz") else open
    with opener(bed_path, "rt", encoding="utf-8") as fh:
        for i, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"Invalid blacklist BED line {i}: expected at least 3 columns")
            chrom, start, end = normalize_chrom(fields[0]), int(fields[1]), int(fields[2])
            if not chrom or start < 0 or end <= start:
                raise ValueError(f"Invalid blacklist interval on line {i}")
            if reference and (chrom not in reference or end > reference[chrom]):
                raise ValueError(f"Blacklist interval incompatible with reference index on line {i}: {chrom}:{start}-{end}")
            intervals.setdefault(chrom, []).append((start, end))
    if not intervals:
        raise ValueError("Blacklist BED contains no usable intervals")
    for chrom, spans in intervals.items():
        merged = []
        for start, end in sorted(set(spans)):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        intervals[chrom] = merged
    return intervals


def overlaps_blacklist(intervals, chrom, pos, end):
    """BED is zero-based half-open; VCF positions are one-based."""
    ivs = intervals.get(normalize_chrom(chrom), [])
    lo, hi = min(int(pos), int(end)) - 1, max(int(pos), int(end))
    i = bisect_left(ivs, (hi,))
    return i > 0 and ivs[i-1][1] > lo


def blacklist_status(intervals, row):
    """Report endpoint and span overlaps separately, never create a BND span."""
    if not intervals:
        return "NOT_EVALUATED_NO_MASK"
    kind = str(row.get("SVTYPE", ".")).upper()
    c1, p1 = normalize_chrom(row.get("CHROM")), to_float(row.get("START"))
    if kind in {"BND", "TRA"}:
        c1, p1, c2, p2, _ = breakend(row)
        points = [(c1, p1), (c2, p2)]
    elif kind == "INS":
        points = [(c1, p1)]
    else:
        points = [(c1, p1), (c1, to_float(row.get("END")))]
    known = []
    reference = getattr(intervals, "reference_lengths", {})
    for chrom, pos in points:
        chrom = normalize_chrom(chrom)
        if not chrom or pos is None or pos < 1 or int(pos) != pos:
            continue
        if reference and (chrom not in reference or pos > reference[chrom]):
            continue
        known.append((chrom, pos))
    if any(overlaps_blacklist(intervals, c, p, p) for c, p in known):
        return "BREAKPOINT_OVERLAP"
    if len(known) != len(points):
        return "UNRESOLVED_COORDINATES"
    if kind not in {"BND", "TRA", "INS"} and overlaps_blacklist(intervals, known[0][0], known[0][1], known[-1][1]):
        return "INTERVAL_OVERLAP_ONLY"
    if all(c not in intervals for c, _ in known):
        return "NO_LISTED_INTERVALS_ON_CONTIG"
    return "NO_OVERLAP"


def sample_autosomal_depth(path):
    """Length-weighted autosomal coverage from the existing mosdepth summary."""
    if not path:
        return None
    bases, lengths = 0.0, 0.0
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if normalize_chrom(row.get("chrom")) not in {f"chr{i}" for i in range(1, 23)}:
                continue
            length, covered = to_float(row.get("length")), to_float(row.get("bases"))
            if length is not None and length > 0 and covered is not None and covered >= 0:
                lengths += length
                bases += covered
    return bases / lengths if lengths else None


def assess_quality(row, min_gq=20, min_dp=5, qual_review=25):
    """Separate variant QUAL, genotype evidence and sample coverage.

    Missing fields are not failed QC; reference/alternate support sums are
    not genomic sequencing depth. QUAL is descriptive only across callers.
    """
    flags = []
    qual = to_float(row.get("QUAL"))
    row["CALLER_QUAL_STATUS"] = ("UNAVAILABLE" if qual is None else
                                 "AT_OR_BELOW_REVIEW_THRESHOLD" if qual <= qual_review else "ABOVE_REVIEW_THRESHOLD")
    gq = to_float(row.get("CALLER_GQ"))
    row["CALLER_GQ_STATUS"] = "UNAVAILABLE" if gq is None else "BELOW_MINIMUM" if gq < min_gq else "AT_OR_ABOVE_MINIMUM"
    if gq is not None and gq < min_gq:
        flags.append("LOW_GQ")
    dp = to_float(row.get("CALLER_DP"))
    source = row.get("CALLER_DP_SOURCE", ".")
    if dp is None:
        row["CALLER_DEPTH_STATUS"] = "UNAVAILABLE"
    elif source == "FORMAT_DP":
        row["CALLER_DEPTH_STATUS"] = "LOW_NATIVE_DP" if dp < min_dp else "NATIVE_DP_AT_OR_ABOVE_MINIMUM"
        if dp < min_dp:
            flags.append("LOW_DP")
    elif source == "REF_ALT_EVIDENCE_COUNT":
        row["CALLER_DEPTH_STATUS"] = "LOW_EVIDENCE_COUNT" if dp < min_dp else "EVIDENCE_COUNT_AT_OR_ABOVE_MINIMUM"
        if dp < min_dp:
            flags.append("LOW_GENOTYPE_EVIDENCE_COUNT")
    else:
        row["CALLER_DEPTH_STATUS"] = "DEPTH_SOURCE_UNRESOLVED"
    gt = str(row.get("CALLER_GT", "."))
    alleles = re.split(r"[/|]", gt)
    if not alleles or any(not x.isdigit() for x in alleles):
        row["CALLER_GT_STATUS"] = "MISSING_OR_PARTIAL"
    elif all(int(x) == 0 for x in alleles):
        row["CALLER_GT_STATUS"] = "REFERENCE_ONLY_CONFLICT"
        flags.append("REFERENCE_ONLY_GT")
    else:
        row["CALLER_GT_STATUS"] = "ALT_REPORTED"
    return flags


def main() -> int:
    ap = argparse.ArgumentParser(description="Pre-merge SV evidence filter.")
    ap.add_argument("--caller-tsv", required=True, help="Output of parse_sv_caller_vcf.py")
    ap.add_argument("--caller", required=True, help="Caller name, for logging only")
    ap.add_argument("--min-support", type=float, default=3,
                     help="Minimum caller-reported supporting evidence to pass (default: 3)")
    ap.add_argument("--min-svlen", type=float, default=50,
                     help="Minimum absolute SV length in bp to pass (default: 50)")
    ap.add_argument("--max-svlen", type=float, default=None,
                     help="Optional maximum absolute SV length in bp. "
                          "Omit this option to apply no upper SV-length filter.")
    ap.add_argument("--require-pass", action="store_true", default=True,
                     help="Require FILTER in {PASS,.} to pass (default: on)")
    ap.add_argument("--allow-any-filter", dest="require_pass", action="store_false",
                     help="Disable the FILTER=PASS/. requirement")
    ap.add_argument(
        "--rescue-cov-var",
        action="store_true",
        help=(
            "For Sniffles2 only, allow FILTER=COV_VAR calls of any SVTYPE "
            "to bypass the FILTER=PASS gate. They must still satisfy the "
            "normal support, size and chromosome filters and remain flagged "
            "RESCUED_COV_VAR for manual review."
        ),
    )
    ap.add_argument("--min-gq", type=float, default=20,
                     help="Optional: flag (not drop) records below this genotype quality")
    ap.add_argument("--min-dp", type=float, default=5,
                     help="Flag low native DP or low reference/alternate evidence count; not genome coverage")
    ap.add_argument("--qual-review", type=float, default=25,
                     help="Describe QUAL at or below this value; no cross-caller QUAL hard filter")
    ap.add_argument("--coverage-summary", help="Sample mosdepth summary, used as context only")
    ap.add_argument("--require-blacklist", action="store_true", help="Require a nonempty mask for discovery")
    ap.add_argument("--reference-fai", help="FASTA index to validate mask coordinates")
    ap.add_argument("--blacklist-bed", default=None,
                     help="Optional BED of low-mappability/segdup regions; overlap is "
                          "flagged, not excluded")
    ap.add_argument(
        "--canonical-only",
        action="store_true",
        help="Keep only chr1-22, chrX, chrY and chrM. For BND/TRA both breakends must be canonical.",
    )
    ap.add_argument("--output-tsv", required=True)
    ap.add_argument("--output-ids", required=True)
    a = ap.parse_args()

    if a.min_support < 1 or a.min_svlen < 1 or a.min_gq < 0 or a.min_dp < 0 or a.qual_review < 0:
        ap.error("Invalid evidence threshold")
    sample_depth = sample_autosomal_depth(a.coverage_summary)
    if a.require_blacklist and (not a.blacklist_bed or not a.reference_fai):
        ap.error("Discovery requires --blacklist-bed and --reference-fai")
    blacklist = load_blacklist(a.blacklist_bed, a.reference_fai)
    out_tsv = Path(a.output_tsv)
    out_ids = Path(a.output_ids)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_ids.parent.mkdir(parents=True, exist_ok=True)

    # Write to temporary files and atomically replace the requested outputs
    # only after the entire input TSV has been processed successfully. This
    # avoids leaving apparently complete partial outputs after an interruption.
    tmp_tsv = Path(str(out_tsv) + ".tmp")
    tmp_ids = Path(str(out_ids) + ".tmp")

    n_total = 0
    n_pass = 0
    n_rescued_cov_var = 0
    failure_counts, flag_counts = Counter(), Counter()

    try:
        with (
            open(a.caller_tsv, "r", encoding="utf-8", errors="replace", newline="") as in_fh,
            tmp_tsv.open("w", encoding="utf-8", newline="") as out_fh,
            tmp_ids.open("w", encoding="utf-8") as ids_fh,
        ):
            reader = csv.DictReader(in_fh, delimiter="\t")
            fieldnames = list(reader.fieldnames or [])
            out_cols = list(dict.fromkeys(fieldnames + ["SVLEN_REPORTED", "SVLEN_SOURCE"])) + [
                "EVIDENCE_STATUS",
                "EVIDENCE_FAIL_REASONS",
                "EVIDENCE_FLAGS", "CALLER_QUAL_STATUS", "CALLER_GQ_STATUS",
                "CALLER_DEPTH_STATUS", "CALLER_GT_STATUS", "SAMPLE_AUTOSOMAL_MEAN_DEPTH",
                "CALLER_BLACKLIST_STATUS",
            ]
            writer = csv.DictWriter(
                out_fh,
                fieldnames=out_cols,
                delimiter="\t",
                extrasaction="ignore",
                lineterminator="\n",
            )
            writer.writeheader()

            for row in reader:
                n_total += 1
                flags = []
                fail_reasons = []

                filt = row.get("FILTER", MISSING)
                support = to_float(row.get("CALLER_SUPPORT"))
                svtype = (row.get("SVTYPE", MISSING) or MISSING).upper()
                row.setdefault("SVLEN_REPORTED", row.get("SVLEN", MISSING))
                length, source = sv_length(row)
                row["SVLEN"] = length
                if row.get("SVLEN_SOURCE", MISSING) in (MISSING, ""):
                    row["SVLEN_SOURCE"] = source
                svlen = to_float(length)
                svlen_abs = abs(svlen) if svlen is not None else None

                rescued_cov_var = (
                    a.rescue_cov_var
                    and a.caller.lower() == "sniffles2"
                    and filt == "COV_VAR"
                )

                if a.require_pass and filt not in ("PASS", MISSING, "."):
                    if rescued_cov_var:
                        flags.append("RESCUED_COV_VAR")
                    else:
                        fail_reasons.append("NON_PASS_FILTER")

                if support is None or support < a.min_support:
                    fail_reasons.append("LOW_SUPPORT")

                if a.canonical_only:
                    chrom1 = normalize_chrom(row.get("CHROM"))
                    if chrom1 not in CANONICAL_CHROMS:
                        fail_reasons.append("NON_CANONICAL_CHROM")
                    if svtype in {"BND", "TRA"}:
                        chrom2 = normalize_chrom(row.get("CHR2"))
                        if chrom2 is None:
                            fail_reasons.append("UNRESOLVED_BREAKEND_CHROM")
                        elif chrom2 not in CANONICAL_CHROMS:
                            fail_reasons.append("NON_CANONICAL_BREAKEND_CHROM")

                if svtype in {"BND", "TRA"}:
                    flags.append("NO_SVLEN")
                elif svlen_abs is None:
                    # BND / TRA and similar records often have no SVLEN; do
                    # not fail them on size, just record the missing length.
                    flags.append("NO_SVLEN")
                elif svlen_abs < a.min_svlen:
                    fail_reasons.append("SIZE_BELOW_MIN")
                elif a.max_svlen is not None and svlen_abs > a.max_svlen:
                    fail_reasons.append("SIZE_ABOVE_MAX")

                imprecise = row.get("CALLER_IMPRECISE", MISSING)
                precise = row.get("CALLER_PRECISE", MISSING)
                if (
                    imprecise not in (MISSING, "", "False")
                    or precise in ("false", "False", "0")
                ):
                    flags.append("IMPRECISE")

                flags.extend(assess_quality(row, a.min_gq, a.min_dp, a.qual_review))
                row["SAMPLE_AUTOSOMAL_MEAN_DEPTH"] = (
                    f"{sample_depth:.3f}" if sample_depth is not None else MISSING)
                # A non-variant record cannot represent an SV. A reference-only
                # GT with an actual alternate allele is a conflict, not proof
                # that another caller's evidence is false.
                if "ALT" in row and row["ALT"] in {"", ".", "<NON_REF>", "<*>"}:
                    fail_reasons.append("NO_ALTERNATE_ALLELE")

                mask_status = blacklist_status(blacklist, row)
                row["CALLER_BLACKLIST_STATUS"] = mask_status
                if mask_status == "BREAKPOINT_OVERLAP":
                    flags.append("BLACKLIST_REGION")
                # Span-only overlap is visible but is not a genotype failure.
                if mask_status == "UNRESOLVED_COORDINATES":
                    flags.append("BLACKLIST_COORDINATES_UNRESOLVED")

                failure_counts.update(set(fail_reasons))
                flag_counts.update(set(flags))
                status = "FAIL" if fail_reasons else "PASS"
                if status == "PASS":
                    n_pass += 1
                    if rescued_cov_var:
                        n_rescued_cov_var += 1

                row["EVIDENCE_STATUS"] = status
                row["EVIDENCE_FAIL_REASONS"] = (
                    ";".join(fail_reasons) if fail_reasons else MISSING
                )
                row["EVIDENCE_FLAGS"] = (
                    ";".join(flags) if flags else MISSING
                )

                writer.writerow(row)

                if status == "PASS":
                    sv_id = row.get("SV_ID", MISSING)
                    if sv_id not in (MISSING, ""):
                        ids_fh.write(sv_id + "\n")

        tmp_tsv.replace(out_tsv)
        tmp_ids.replace(out_ids)
    except Exception:
        tmp_tsv.unlink(missing_ok=True)
        tmp_ids.unlink(missing_ok=True)
        raise

    print(f"[OK] caller={a.caller} total={n_total} pass={n_pass} "
          f"fail={n_total - n_pass} rescued_cov_var={n_rescued_cov_var} "
          f"output_tsv={out_tsv} output_ids={out_ids}",
          file=sys.stderr)
    print(f"sample_autosomal_mean_depth={sample_depth if sample_depth is not None else '.'} "
          f"failure_reasons={dict(sorted(failure_counts.items()))} "
          f"review_flags={dict(sorted(flag_counts.items()))}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
