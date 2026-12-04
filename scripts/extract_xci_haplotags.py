#!/usr/bin/env python3
"""Extract chrX WhatsHap read haplotags for X-inactivation analysis.

The output contains only primary mapped reads with HP=1/2 and a phase-set tag.
These read-level labels are later combined with CpG-island methylation clusters.
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import pandas as pd
import pysam


def eligibility_report(coverage, phase, chrom, counts, clinical_sex, min_coverage, min_hets, min_reads):
    """Eligibility is evidence of suitability, never a clinical sex assignment."""
    from calculate_xci_skew import read_coverage_qc
    x_depth, auto_depth, ratio = read_coverage_qc(coverage, chrom)
    phase_table = pd.read_csv(phase, sep="\t")
    hets = pd.to_numeric(phase_table.get("WHATSHAP_CHRX_HET_SNVS", pd.Series(dtype=float)), errors="coerce")
    het_count = int(hets.iloc[0]) if len(hets) and pd.notna(hets.iloc[0]) else 0
    if clinical_sex == "MALE":
        status = "NOT_SELECTED_KNOWN_MALE"
    elif x_depth is None or x_depth < min_coverage:
        status = "NOT_EVALUABLE_LOW_CHRX_COVERAGE"
    elif ratio is None or not 0.75 <= ratio <= 1.25 or het_count < min_hets:
        status = "NOT_EVALUABLE_XX_COMPATIBILITY"
    elif min(counts.values()) < min_reads:
        status = "NOT_EVALUABLE_INSUFFICIENT_PHASED_MODIFIED_READS"
    else:
        status = "ELIGIBLE_XX_COMPATIBLE"
    return {
        "CLINICAL_SEX": clinical_sex, "XCI_ELIGIBILITY": status,
        "CHRX_MEAN_COVERAGE": x_depth, "AUTOSOME_MEDIAN_MEAN_COVERAGE": auto_depth,
        "CHRX_AUTOSOME_COVERAGE_RATIO": ratio, "WHATSHAP_CHRX_HET_SNVS": het_count,
        "HP1_PS_5MC_TAGGED_READS": counts[1], "HP2_PS_5MC_TAGGED_READS": counts[2],
        "INTERPRETATION": "Screening for XCI suitability; not a clinical sex or karyotype determination",
    }


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "wt")
    return path.open("w", encoding="utf-8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam", required=True)
    p.add_argument("--chrom", default="chrX")
    p.add_argument("--output", required=True)
    p.add_argument("--summary-output", required=True)
    p.add_argument("--eligibility-output")
    p.add_argument("--coverage")
    p.add_argument("--phase-summary")
    p.add_argument("--clinical-sex", choices=["MALE", "FEMALE", "UNKNOWN_SEX"], default="UNKNOWN_SEX")
    p.add_argument("--min-chrx-coverage", type=float, default=15)
    p.add_argument("--min-chrx-het-snvs", type=int, default=50)
    p.add_argument("--min-phased-modified-reads", type=int, default=5)
    args = p.parse_args()
    if args.eligibility_output and not (args.coverage and args.phase_summary):
        p.error("--eligibility-output requires --coverage and --phase-summary")

    bam = pysam.AlignmentFile(args.bam, "rb")
    if args.chrom not in bam.references:
        raise ValueError(
            f"{args.chrom} is not present in BAM reference dictionary."
        )

    records = []
    total_primary = 0
    hp_reads = 0
    ps_reads = 0
    modified = {1: 0, 2: 0}

    for read in bam.fetch(args.chrom):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        total_primary += 1

        if not read.has_tag("HP"):
            continue
        hp = int(read.get_tag("HP"))
        if hp not in (1, 2):
            continue
        hp_reads += 1

        ps = "."
        if read.has_tag("PS"):
            ps = str(read.get_tag("PS"))
            ps_reads += 1
            if args.eligibility_output and (
                    (read.has_tag("MM") and read.has_tag("ML"))
                    or (read.has_tag("Mm") and read.has_tag("Ml"))):
                # Presence of arbitrary modified-base tags is not evidence of 5mC.
                mods = read.modified_bases or {}
                if any(key[0] == "C" and key[2] == "m" and calls
                       for key, calls in mods.items()):
                    modified[hp] += 1

        records.append(
            {
                "read_name": read.query_name,
                "HP": hp,
                "PS": ps,
                "chrom": args.chrom,
                "alignment_start": int(read.reference_start),
                "alignment_end": int(read.reference_end or read.reference_start),
                "mapq": int(read.mapping_quality),
            }
        )

    bam.close()

    out = pd.DataFrame(
        records,
        columns=[
            "read_name",
            "HP",
            "PS",
            "chrom",
            "alignment_start",
            "alignment_end",
            "mapq",
        ],
    )
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output, sep="\t", index=False, compression="infer")

    summary = pd.DataFrame(
        [
            {
                "chrom": args.chrom,
                "primary_mapped_reads": total_primary,
                "HP1_reads": int((out["HP"] == 1).sum()) if not out.empty else 0,
                "HP2_reads": int((out["HP"] == 2).sum()) if not out.empty else 0,
                "haplotagged_reads": hp_reads,
                "reads_with_PS": ps_reads,
                "haplotag_fraction": (
                    round(hp_reads / total_primary, 6)
                    if total_primary
                    else 0.0
                ),
            }
        ]
    )
    summary_path = Path(args.summary_output)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(summary_path, sep="\t", index=False)

    if args.eligibility_output:
        report = eligibility_report(args.coverage, args.phase_summary, args.chrom,
                                    modified, args.clinical_sex, args.min_chrx_coverage,
                                    args.min_chrx_het_snvs, args.min_phased_modified_reads)
        target = Path(args.eligibility_output)
        target.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([report]).to_csv(target, sep="\t", index=False, na_rep=".")
        print(f"[XCI] {report['XCI_ELIGIBILITY']}; clinical sex={args.clinical_sex}")

    print(
        f"[OK] chr={args.chrom} primary={total_primary} "
        f"haplotagged={hp_reads} output={output}"
    )


if __name__ == "__main__":
    main()
