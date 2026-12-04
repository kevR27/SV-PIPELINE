#!/usr/bin/env python3
"""Check an original WGS alignment and reference before expensive analysis."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import pysam


def record_file_check(
    path: str,
    label: str,
    checks: list[dict[str, str]],
) -> Path:
    """Record whether a required file or directory is available."""
    checked_path = Path(path)

    if checked_path.is_dir():
        available = any(checked_path.iterdir())
    elif checked_path.is_file():
        available = checked_path.stat().st_size > 0
    else:
        available = False

    checks.append(
        {
            "check": label,
            "path": str(checked_path),
            "status": "PASS" if available else "FAIL",
        }
    )
    return checked_path


def check_bam_reference(bam_path, index_path, reference_index, checks, *, platform="srs", expected_sm=None):
    """Check actual alignment metadata; existing filenames alone are insufficient."""
    label = "BAM/reference compatibility and alignment type"
    status = "FAIL"
    detail = "BAM, index or reference index is missing"
    if all(Path(path).is_file() for path in [bam_path, index_path, reference_index]):
        try:
            reference_contigs = {
                fields[0]: int(fields[1])
                for line in Path(reference_index).read_text().splitlines()
                if len(fields := line.split("\t")) >= 2
            }
            with pysam.AlignmentFile(bam_path, "rb", index_filename=index_path) as bam:
                mismatches = [
                    f"{name}(BAM={length},FASTA={reference_contigs.get(name, 'ABSENT')})"
                    for name, length in zip(bam.references, bam.lengths)
                    if reference_contigs.get(name) != length
                ]
                same_reference = not mismatches
                sorted_bam = bam.header.to_dict().get("HD", {}).get("SO") == "coordinate"
                indexed = bam.check_index()
                # Callers discover the index beside the BAM; most cannot use
                # the separate index_filename argument used by this check.
                nearby_indexes = [Path(str(bam_path) + ".bai"), Path(bam_path).with_suffix(".bai")]
                visible_index = next((p for p in nearby_indexes if p.is_file()), None)
                tool_visible_index = visible_index is not None and visible_index.resolve() == Path(index_path).resolve()
                observed = paired = 0
                for read in bam.fetch(until_eof=True):
                    if read.is_unmapped or read.is_secondary or read.is_supplementary:
                        continue
                    observed += 1
                    paired += int(read.is_paired)
                    if observed >= 1000:
                        break
                correct_reads = observed > 0 and (paired > 0 if platform == "srs" else paired == 0)
                status = "PASS" if same_reference and sorted_bam and indexed and tool_visible_index and correct_reads else "FAIL"
                detail = f"same_reference={same_reference};coordinate_sorted={sorted_bam};paired_reads={paired}/{observed} checked;tool_visible_index={tool_visible_index}"
                if expected_sm is not None:
                    groups = bam.header.to_dict().get("RG", [])
                    names = {str(rg["SM"]).strip() for rg in groups
                             if rg.get("SM") and str(rg["SM"]).strip()}
                    missing_sm = sum(not str(rg.get("SM") or "").strip() for rg in groups)
                    identity_status = ("FAIL" if names and names != {str(expected_sm)} else
                                       "REVIEW" if not names or missing_sm else "PASS")
                    checks.append({"check": "BAM read-group sample identity",
                                   "path": f"{bam_path};expected_SM={expected_sm};observed_SM={','.join(sorted(names)) or 'UNAVAILABLE'};read_groups_without_SM={missing_sm}",
                                   "status": identity_status})
                if mismatches:
                    detail += f";mismatching_contigs={len(mismatches)};examples=" + ",".join(mismatches[:5])
        except (ValueError, OSError) as error:
            detail = str(error)
    checks.append({"check": label, "path": f"{bam_path};{detail}", "status": status})


def write_results(
    checks: list[dict[str, str]],
    output_tsv: str,
    output_json: str,
) -> list[dict[str, str]]:
    """Write both a readable table and a machine-readable report."""
    failed = [check for check in checks if check["status"] == "FAIL"]

    tsv_path = Path(output_tsv)
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    with tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["check", "path", "status"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(checks)

    report = {
        "status": "FAIL" if failed else "REVIEW" if any(c["status"] == "REVIEW" for c in checks) else "PASS",
        "failed": failed,
        "checks": checks,
    }
    Path(output_json).write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )

    return failed


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", choices=["srs", "lrs"], default="srs")
    parser.add_argument("--sample-id", help="Configured clinical sample ID (one BAM)")
    parser.add_argument("--expected-sm", help="Documented BAM read-group SM alias; defaults to sample ID")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--panel-bed")
    parser.add_argument("--gene-list")
    parser.add_argument("--nuclear-mito-bed")
    parser.add_argument("--gene-bed")
    parser.add_argument("--exclude-bed")
    parser.add_argument("--repeat-catalog")
    parser.add_argument("--hpo-seeds")
    parser.add_argument("--monarch-nodes")
    parser.add_argument("--monarch-edges")
    parser.add_argument("--annotsv-dir")
    parser.add_argument("--vep-cache-dir")
    parser.add_argument("--vep-cache-version", default="116")
    parser.add_argument("--gridss-enabled", choices=["true", "false"])
    parser.add_argument("--mt-enabled", choices=["true", "false"])
    parser.add_argument("--mt-contig", default="chrM")
    parser.add_argument("--mitocarta-enabled", choices=["true", "false"])
    parser.add_argument("--mitocarta")
    parser.add_argument("--pathways-gmx")
    parser.add_argument("--bam", nargs="+", default=[])
    parser.add_argument("--bai", nargs="+", default=[])
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-json", required=True)
    args = parser.parse_args()

    checks: list[dict[str, str]] = []
    reference = record_file_check(args.reference, "reference FASTA", checks)
    reference_index = record_file_check(
        str(reference) + ".fai",
        "reference FASTA index",
        checks,
    )

    required_resources = [
        (args.panel_bed, "panel BED"),
        (args.gene_list, "candidate gene list"),
        (args.nuclear_mito_bed, "nuclear mitochondrial candidate BED"),
        (args.gene_bed, "genome-wide gene BED"),
        (args.exclude_bed, "DELLY exclusion BED"),
        (args.repeat_catalog, "ExpansionHunter catalog"),
        (args.hpo_seeds, "HPO seed file"),
        (args.monarch_nodes, "Monarch nodes"),
        (args.monarch_edges, "Monarch edges"),
        (args.annotsv_dir, "AnnotSV directory"),
        (args.vep_cache_dir, "VEP cache directory"),
    ]
    if args.platform == "srs":
        for path, label in required_resources:
            if not path:
                parser.error(f"SRS preflight requires {label}")
            record_file_check(path, label, checks)

    for bam in args.bam:
        record_file_check(bam, "sample BAM", checks)
    for index in args.bai:
        record_file_check(index, "sample BAM index", checks)
    if not args.bam or len(args.bam) != len(args.bai):
        parser.error("Provide one BAM index per BAM in the same order")
    if (args.sample_id or args.expected_sm) and len(args.bam) != 1:
        parser.error("Sample identity validation requires exactly one BAM")
    for bam, index in zip(args.bam, args.bai):
        check_bam_reference(bam, index, reference_index, checks, platform=args.platform,
                            expected_sm=args.expected_sm or args.sample_id)
    if args.platform == "srs":
        record_file_check(
            str(Path(args.vep_cache_dir) / "homo_sapiens" / f"{args.vep_cache_version}_GRCh38"),
            "matching human GRCh38 VEP cache release", checks,
        )

    if args.gridss_enabled == "true":
        for suffix in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            record_file_check(
                str(reference) + suffix,
                "GRIDSS/BWA reference index",
                checks,
            )

    if args.mitocarta_enabled == "true":
        if args.mitocarta:
            record_file_check(args.mitocarta, "MitoCarta inventory", checks)
        else:
            checks.append(
                {
                    "check": "MitoCarta inventory",
                    "path": ".",
                    "status": "FAIL",
                }
            )

        if args.pathways_gmx:
            record_file_check(args.pathways_gmx, "MitoCarta pathways", checks)

    if args.mt_enabled == "true" and reference_index.exists():
        contigs = {
            line.split("\t", 1)[0]
            for line in reference_index.read_text(encoding="utf-8").splitlines()
            if line
        }
        checks.append(
            {
                "check": "mtDNA contig in reference",
                "path": args.mt_contig,
                "status": "PASS" if args.mt_contig in contigs else "FAIL",
            }
        )

    failed = write_results(checks, args.output_tsv, args.output_json)
    if failed:
        details = "; ".join(
            f"{check['check']}: {check['path']}" for check in failed
        )
        raise SystemExit(f"Preflight failed: {details}")

    for check in checks:
        if check["status"] == "REVIEW":
            print(f"[REVIEW] {check['check']}: {check['path']}")
    print(f"[OK] preflight_checks={len(checks)} output={args.output_tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
