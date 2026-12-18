#!/usr/bin/env python3
"""Run all applicable thesis plots for one completed LRS or SRS sample.

The launcher does not alter biological pipeline outputs. Optional analyses are
skipped when their inputs are absent.
"""

from __future__ import annotations

import argparse
import csv
from contextlib import ExitStack
import tempfile
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RUN_RECORDS = []
RUN_MANIFEST = None


def parse_args():
    p = argparse.ArgumentParser(description="Generate all available thesis plots for one WGS sample.")
    p.add_argument("--root", required=True, help="Pipeline output root from config")
    p.add_argument("--sample", required=True)
    p.add_argument("--platform", choices=["lrs", "srs"], default="lrs")
    p.add_argument("--results", help="Authoritative sample results TSV (default: <root>/<sample>/<sample>_results.tsv.gz)")
    p.add_argument("--top-genes", type=int, default=25, help="Number of top genes/candidate rows shown in thesis figures")
    p.add_argument("--out-dir", default=None, help="Default: <root>/<sample>/plots")
    p.add_argument("--methylation-region", default=None, help="Optional chr:start-end for methylation plot")
    p.add_argument("--methylation-units", choices=["percent", "fraction"], default="percent")
    p.add_argument("--gene-bed", default=None, help="Optional gene BED for candidate-specific locus plots")
    p.add_argument("--gene-gtf", help="Optional matching GRCh38 GTF for real exon tracks")
    p.add_argument("--reference-fai", help="Index of the matching FASTA; needed for the genome map")
    p.add_argument("--panel-bed", help="Panel gene positions (BED)")
    p.add_argument("--exclude-bed", help="DELLY exclusion BED used in this run")
    p.add_argument("--centromere-bed", help="Optional matching assembly centromeres (BED)")
    p.add_argument("--gap-bed", help="Optional matching assembly gaps (BED)")
    p.add_argument("--depth-bed", help="Existing binned mosdepth coverage; otherwise discover completed bins")
    p.add_argument("--repeat-bed", action="append", default=[], metavar="CLASS=PATH")
    p.add_argument("--random-draws", type=int, default=200)
    p.add_argument("--cnv-region", action="append", default=[], help="Additional chr:start-end profile (1-based inclusive)")
    p.add_argument("--circos-min-sv-length", type=int, default=50000)
    p.add_argument("--circos-min-sv-support", type=int, default=3)
    p.add_argument("--snp-min-qual", type=float, default=5)
    p.add_argument("--snp-min-gq", type=float, default=20)
    p.add_argument("--snp-min-dp", type=int, default=10)
    p.add_argument("--assembly-manifest", help="Optional SV_ID/PAF_PATH table for existing candidate assemblies")
    p.add_argument("--review-top-n", type=int, default=5, help="Display associations per native rank category and panel group")
    p.add_argument("--locus-top-n", type=int, default=10, help="Maximum detailed locus figures from the selected associations")
    p.add_argument("--review-only", action="store_true", help="Generate QC and essential review outputs from completed tables only")
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def first_existing_path(candidates: list[Path]) -> Path | None:
    for path in candidates:
        if path.exists():
            return path
    return None


def first_glob(root: Path, patterns: list[str]) -> Path | None:
    for pattern in patterns:
        hits = sorted(root.glob(pattern))
        if hits:
            return hits[0]
    return None


def run(command: list[str], required_paths: list[Path], dry_run: bool, planned_paths=()):
    label = Path(command[1]).name if len(command) > 1 else command[0]
    missing = [p for p in required_paths if not p.exists() and not (dry_run and p in planned_paths)]
    if missing:
        RUN_RECORDS.append({"PLOT_SCRIPT": label, "STATUS": "SKIPPED_MISSING_INPUT", "DETAIL": ";".join(map(str, missing))})
        print("[SKIP] missing:", ", ".join(str(p) for p in missing), flush=True)
        return

    print(f"[RUN] {label}", flush=True)
    print("      " + " ".join(command), flush=True)

    if dry_run:
        RUN_RECORDS.append({"PLOT_SCRIPT": label, "STATUS": "DRY_RUN", "DETAIL": "No plot command executed"})
        return

    try:
        subprocess.run(command, check=True)
        RUN_RECORDS.append({"PLOT_SCRIPT": label, "STATUS": "COMMAND_COMPLETED", "DETAIL": "See source TSV/figure manifests for available data and plot scope"})
    except subprocess.CalledProcessError as exc:
        RUN_RECORDS.append({"PLOT_SCRIPT": label, "STATUS": "FAILED", "DETAIL": str(exc.returncode)})
        print(
            f"[ERROR] plot failed: {label}; exit_code={exc.returncode}",
            file=sys.stderr,
            flush=True,
        )
        raise


def _main(args, stack):
    global RUN_MANIFEST
    if min(args.top_genes, args.review_top_n, args.locus_top_n) < 1:
        raise ValueError("Plot and review counts must be at least 1")
    for name in ["results", "gene_bed", "gene_gtf", "reference_fai", "panel_bed", "exclude_bed", "centromere_bed", "gap_bed", "depth_bed", "assembly_manifest"]:
        value = getattr(args, name)
        if value and not Path(value).expanduser().exists():
            raise FileNotFoundError(f"Requested --{name.replace('_', '-')} does not exist: {value}")
    root = Path(args.root).expanduser().resolve()
    sample_root = root / args.sample
    out = Path(args.out_dir).expanduser().resolve() if args.out_dir else sample_root / "plots"
    # A preview must not create output folders or overwrite a completed run.
    if not args.dry_run:
        out.mkdir(parents=True, exist_ok=True)
        RUN_MANIFEST = out / "plot_run_manifest.tsv"

    folders = {
        "evidence": out / "14_integrated_evidence",
        "qc": out / "01_sequencing_quality",
        "caller": out / "02_variant_discovery",
        "landscape": out / "03_structural_variants",
        "large_sv": out / "03_structural_variants" / "very_large_sv",
        "population": out / "05_population_frequency",
        "candidates": out / "13_candidate_genes",
        "phenotype": out / "07_phenotype_and_genomiser",
        "straglr": out / "11_additional_analyses" / "repeat_expansions",
        "tldr": out / "11_additional_analyses" / "mobile_elements",
        "phasing": out / "09_inheritance_and_phasing",
        "methylation": out / "11_additional_analyses/methylation",
        "associations": out / "13_candidate_genes/sv_gene_associations",
        "loci": out / "12_candidate_loci" / f"top_{args.locus_top_n}",
        "mitochondrial": out / "10_mitochondrial_context",
    }
    if args.platform == "srs":
        for name in ["straglr", "tldr", "methylation"]:
            folders.pop(name)

    py = sys.executable
    s = args.sample

    coverage_summary = first_existing_path(
        [
            sample_root / "coverage" / f"{s}.mosdepth.summary.txt",
            sample_root / "coverage" / f"{s}.summary.txt",
        ]
    )
    coverage_dist = first_existing_path(
        [
            sample_root / "coverage" / f"{s}.mosdepth.global.dist.txt",
            sample_root / "coverage" / f"{s}.global.dist.txt",
        ]
    )

    caller_summary = sample_root / "sv" / "merged" / f"{s}_caller_support_summary.tsv"
    results_path = Path(args.results).resolve() if args.results else sample_root / f"{s}_results.tsv.gz"
    if not results_path.is_file():
        raise FileNotFoundError(f"Missing authoritative results: {results_path}; run the results target first")
    sys.path.insert(0, str(HERE.parent / "scripts"))
    from prepare_plot_views import prepare_views
    from candidate_review import select_events
    from plot_utils import read_tsv
    # Derived plot inputs are scratch, not additional interpretation files.
    # ExitStack removes them even if a plotting subprocess fails.
    workdir = out / ".plot_work_preview" if args.dry_run else Path(
        stack.enter_context(tempfile.TemporaryDirectory(prefix=".plot_work-", dir=out)))
    candidate_source = integrated = workdir / "sv_gene_view.tsv.gz"
    shortlist = workdir / "plot_selection.tsv"
    panel_source = workdir / "panel_view.tsv.gz"
    report_source = workdir / "report_view.tsv.gz"
    if not args.dry_run:
        prepare_views(results_path, candidate_source, panel_source, report_source)
        selected = select_events(read_tsv(candidate_source), args.review_top_n)
        selected.drop(columns=["_source_order"], errors="ignore").to_csv(
            shortlist, sep="\t", index=False)
    planned_paths = {candidate_source, shortlist, panel_source, report_source} if args.dry_run else set()
    needlr = sample_root / "sv" / "needlr" / f"{s}_needLR_RESULTS.tsv"
    straglr = sample_root / "sv" / "straglr" / f"{s}_straglr.annotated.tsv"
    tldr = sample_root / "mei" / "tldr" / f"{s}.tldr.table.txt"

    whatshap_phased = first_glob(
        sample_root,
        [
            "phasing/*phased*.vcf.gz",
            "phasing/**/*phased*.vcf.gz",
        ],
    )
    # Compare like with like: WhatsHap and LongPhase small-variant VCFs.
    # Joint SV phasing remains in candidate locus / allele-pair evidence.
    longphase = first_existing_path([
        sample_root / "phasing_longphase" / f"{s}.longphase.vcf.gz",
        sample_root / "phasing_longphase" / f"{s}.longphase.vcf",
    ])

    methylation = first_glob(
        sample_root,
        [
            "methylation/*.cpg.bedmethyl.gz",
            "methylation/*.bedmethyl.gz",
            "methylation/*.bed.gz",
            "**/*.cpg.bedmethyl.gz",
            "**/*.bedmethyl.gz",
            "methylation/**/*.bed.gz",
        ],
    ) if args.platform == "lrs" else None

    caller_order = "Manta,Delly" if args.platform == "srs" else "Sniffles2,cuteSV,Delly"
    phase_pairs = sample_root / "gene_discovery" / "final" / f"{s}_snv_sv_candidates.tsv"
    depth_bed = Path(args.depth_bed) if args.depth_bed else first_existing_path([
        sample_root / "coverage" / "binned" / f"{s}.10kb.regions.bed.gz",
        sample_root / "coverage" / f"{s}.regions.bed.gz"])

    jobs = []
    # Native reports retain every gene/inheritance model and disease-specific ACMG value.
    native_genes = sample_root / "genomiser" / f"{s}.genomiser.genes.tsv"
    native_variants = sample_root / "genomiser" / f"{s}.genomiser.variants.tsv"
    if not args.review_only:
        jobs.append(([py, str(HERE / "plot_genomiser.py"),
                      "--genes", str(native_genes), "--variants", str(native_variants),
                      "--sample", s, "--out-dir", str(out), "--top", str(args.top_genes)],
                      [native_genes, native_variants]))
        # Retained original small-variant VCF, not the phenotype-selected Genomiser input.
        small_folder = "snp_deepvariant" if args.platform == "srs" else "snp_clair3"
        small_vcf = first_existing_path([sample_root / small_folder / f"{s}.vcf.gz",
                                         sample_root / small_folder / f"{s}.vcf"])
        if args.reference_fai:
            cmd = [py, str(HERE / "plot_genome_profiles.py"), "--sv-table", str(integrated),
                   "--sample", s, "--out-dir", str(out), "--reference-fai", args.reference_fai,
                   "--min-sv-length", str(args.circos_min_sv_length), "--min-sv-support", str(args.circos_min_sv_support), "--min-qual", str(args.snp_min_qual),
                   "--min-gq", str(args.snp_min_gq), "--min-dp", str(args.snp_min_dp)]
            required = [integrated, Path(args.reference_fai)]
            for flag, value in (("vcf",small_vcf),("depth-bed",depth_bed),("exclude-bed",args.exclude_bed),("panel-bed",args.panel_bed),("centromere-bed",args.centromere_bed)):
                if value:
                    cmd += ["--" + flag, str(value)]
                    required.append(Path(value))
            for region in args.cnv_region:
                cmd += ["--region", region]
            jobs.append((cmd, required))
        else:
            RUN_RECORDS.append({"PLOT_SCRIPT":"plot_genome_profiles.py","STATUS":"SKIPPED_MISSING_INPUT","DETAIL":"Reference FAI not provided"})
        if args.platform == "srs":
            melt = sample_root / "mei" / "melt" / f"{s}.MEI.merged.vcf.gz"
            jobs.append(([py, str(HERE / "plot_melt.py"), "--input", str(melt),
                          "--out-prefix", str(out / "11_additional_analyses/mobile_elements" / f"{s}_melt")], [melt]))
    jobs.append(([py, str(HERE / "plot_panel_overview.py"), "--input", str(panel_source),
                  "--out-dir", str(out / "08_optic_atrophy_gene_panel"), "--sample", s,
                  "--top", str(args.top_genes)], [panel_source]))

    if coverage_summary:
        cmd = [
            py, str(HERE / "plot_lrs_qc.py"),
            "--summary", str(coverage_summary),
            "--out-prefix", str(folders["qc"] / f"{s}_coverage_qc"),
        ]
        if args.platform == "srs":
            cmd += ["--title", "Short-read sequencing coverage QC"]
        required = [coverage_summary]
        if coverage_dist:
            cmd += ["--global-dist", str(coverage_dist)]
            required.append(coverage_dist)
        jobs.append((cmd, required))
    else:
        print("[SKIP] no mosdepth summary found")

    # Generate evidence figures without creating a separate review worksheet.
    if not args.dry_run and not candidate_source.exists():
        raise FileNotFoundError(f"No completed SV-gene candidate table found: {candidate_source}")
    jobs.extend([
        ([py, str(HERE / "plot_candidate_evidence_matrix.py"), "--input", str(candidate_source),
          "--platform", args.platform,
          "--out-prefix", str(folders["candidates"] / f"{s}_candidate_evidence"),
          "--top-n", str(args.review_top_n)], [candidate_source]),
        ([py, str(HERE / "plot_event_review_summary.py"), "--input", str(candidate_source),
          "--platform", args.platform, "--sample", s, "--out-dir", str(folders["evidence"])], [candidate_source, shortlist]),
    ])
    counts_cmd = jobs[-1][0]
    counts_cmd += ["--master-table", str(integrated), "--selection-table", str(shortlist)]
    if args.gene_bed:
        counts_cmd += ["--gene-bed",args.gene_bed]
    if caller_summary.exists():
        counts_cmd += ["--caller-summary",str(caller_summary)]
    raw_callers = ({"Manta":sample_root / "sv/manta" / f"{s}_manta.original.vcf.gz", "Delly":sample_root / "sv/delly" / f"{s}_delly.vcf.gz"} if args.platform == "srs" else
                  {"Sniffles2":sample_root / "sv/sniffles2" / f"{s}_sniffles.vcf", "cuteSV":sample_root / "sv/cutesv" / f"{s}_cutesv.vcf", "Delly":sample_root / "sv/delly" / f"{s}_delly.vcf"})
    if all(path.exists() for path in raw_callers.values()):
        for caller,path in raw_callers.items():
            counts_cmd += ["--raw-vcf",f"{caller}={path}"]
    if args.gene_bed:
        gene_bed = Path(args.gene_bed).expanduser().resolve()
        locus_cmd = [py, str(HERE / "plot_candidate_locus.py"), "--input", str(candidate_source),
                     "--platform",args.platform,
                     "--gene-bed", str(gene_bed), "--out-dir", str(folders["loci"]),
                     "--selection-table", str(shortlist),
                     "--top-n", str(args.locus_top_n)]
        locus_cmd += ["--panel-table", str(panel_source)]
        locus_required = [candidate_source, gene_bed, shortlist, panel_source]
        if args.gene_gtf:
            locus_cmd += ["--gene-gtf", str(Path(args.gene_gtf).expanduser().resolve())]
        depth_bins = sample_root / "gene_discovery" / "final" / f"{s}_large_sv_depth_bins.tsv"
        if depth_bins.exists():
            locus_cmd += ["--depth-bins", str(depth_bins)]
        if depth_bed:
            locus_cmd += ["--depth-bed",str(depth_bed)]
        if args.platform == "lrs" and methylation:
            locus_cmd += ["--methylation-bed", str(methylation), "--methylation-units", args.methylation_units]
        if args.platform == "lrs" and phase_pairs.exists():
            locus_cmd += ["--phase-pairs",str(phase_pairs)]
        if args.assembly_manifest:
            locus_cmd += ["--assembly-manifest",args.assembly_manifest]
        jobs.append((locus_cmd, locus_required))
    else:
        print("[SKIP] no gene BED supplied; candidate-specific locus plots skipped")

    # Read the authoritative table for the cross-source summary, including
    # small variants and other independent evidence. Do not rank them as SVs.
    if not args.review_only:
        jobs.append(([py, str(HERE / "plot_results.py"), "--input", str(integrated), "--reporting-input", str(report_source),
                      "--out-dir", str(out), "--sample", s, "--top-n", str(args.top_genes)],
                     [integrated, report_source]))
    jobs.append(([py, str(HERE / "plot_panel_regions.py"), "--input", str(panel_source),
                  "--out-dir", str(out / "08_optic_atrophy_gene_panel"), "--sample", s], [panel_source]))
    if args.dry_run:
        has_sv_rows = any(chunk["SOURCE"].eq("SV").any() for chunk in
                          pd.read_csv(results_path, sep="\t", usecols=["SOURCE"], chunksize=50000))
    else:
        has_sv_rows = not pd.read_csv(integrated, sep="\t", nrows=1).empty
    if args.review_only or not has_sv_rows:
        for command, required in jobs:
            run(command, required, args.dry_run, planned_paths)
        if not has_sv_rows:
            print("[SKIP] no SV rows: saved QC and review summaries; SV overview figures are unavailable")
        print(f"[OK] evidence figures: {folders['evidence']}")
        return

    jobs.extend(
        [
            (
                [
                    py, str(HERE / "plot_caller_concordance.py"),
                    "--input", str(caller_summary),
                    "--caller-order", caller_order,
                    "--out-prefix", str(folders["caller"] / f"{s}_caller_concordance"),
                ],
                [caller_summary],
            ),
            (
                [
                    py, str(HERE / "plot_sv_landscape.py"),
                    "--input", str(integrated),
                    "--candidate-table", str(shortlist),
                    "--out-prefix", str(folders["landscape"] / f"{s}_sv_landscape"),
                ],
                [integrated],
            ),
            (
                [
                    py, str(HERE / "plot_large_sv_overview.py"),
                    "--input", str(integrated),
                    "--out-prefix", str(folders["large_sv"] / f"{s}_very_large_sv"),
                ],
                [integrated],
            ),
        ]
    )

    # Compact figure with the measured depth, annotated gene/exon tracks,
    # master breakpoints and matched caller VCF intervals (if available).
    breakpoint_source = shortlist
    depth_bins_path = first_existing_path([
        sample_root / "coverage" / "binned" / f"{s}.10kb.regions.bed.gz",
        sample_root / "coverage" / f"{s}.regions.bed.gz",
    ])
    breakpoint_cmd = [
        py, str(HERE / "plot_breakpoint_gene_tracks.py"),
        "--sample-dir", str(sample_root),
        "--candidates", str(breakpoint_source),
        "--platform", args.platform,
        "--out-dir", str(out / "12_candidate_loci/breakpoint_tracks"),
        "--top-n", str(args.locus_top_n),
    ]
    if depth_bins_path:
        breakpoint_cmd += ["--depth", str(depth_bins_path)]
    if args.gene_bed:
        breakpoint_cmd += ["--gene-bed", str(args.gene_bed)]
    if args.gene_gtf:
        breakpoint_cmd += ["--gene-gtf", str(args.gene_gtf)]
    jobs.append((breakpoint_cmd, [breakpoint_source]))

    # The complete master universe is used for both the map and AF overlays.
    jobs.append(([py,str(HERE / "plot_needlr_population.py"),"--input",str(integrated),"--integrated",
                  "--candidate-table",str(shortlist),"--out-prefix",str(folders["population"] / f"{s}_population_candidate_overlay")],[integrated]))
    if args.reference_fai:
        genome_cmd = [py,str(HERE / "plot_genome_wide_sv_map.py"),"--input",str(integrated),"--reference-fai",args.reference_fai,
                      "--candidate-table",str(shortlist),"--label-top-n",str(args.locus_top_n),
                      "--out-prefix",str(folders["landscape"] / f"{s}_genome_position_map"),"--random-draws",str(args.random_draws)]
        for name in ["panel_bed","exclude_bed","centromere_bed","gap_bed"]:
            if getattr(args,name):
                genome_cmd += ["--"+name.replace("_","-"),getattr(args,name)]
        if depth_bed:
            genome_cmd += ["--depth-bed",str(depth_bed)]
        for repeat in args.repeat_bed:
            genome_cmd += ["--repeat-bed",repeat]
        jobs.append((genome_cmd,[integrated,Path(args.reference_fai)]))
    else:
        print("[SKIP] genome position map needs --reference-fai (index of the actual reference)")

    # A disabled MitoCarta branch has no mitochondrial annotation columns.
    # Do not interpret its presence in an older result file as a current analysis.
    mito_columns = set(pd.read_csv(results_path, sep="\t", nrows=0).columns)
    if {"MITOCARTA_STATUS", "MITOCARTA_ENCODING"}.issubset(mito_columns):
        jobs.extend([
            ([py, str(HERE / "plot_mitocarta_sv_genes.py"), "--input", str(integrated),
              "--out-prefix", str(folders["mitochondrial"] / f"{s}_mitocarta_sv_genes"),
              "--top-n", str(args.top_genes)], [integrated]),
        ])
    else:
        print("[SKIP] current evidence table has no MitoCarta annotation")

    if args.platform == "lrs":
        jobs.extend(
            [
                (
                    [
                        py, str(HERE / "plot_needlr_population.py"),
                        "--input", str(needlr),
                        "--out-prefix", str(folders["population"] / f"{s}_needlr_population"),
                    ],
                    [needlr],
                ),
                (
                    [
                        py, str(HERE / "plot_straglr.py"),
                        "--input", str(straglr),
                        "--out-prefix", str(folders["straglr"] / f"{s}_straglr"),
                    ],
                    [straglr],
                ),
                (
                    [
                        py, str(HERE / "plot_mei.py"),
                        "--input", str(tldr),
                        "--out-prefix", str(folders["tldr"] / f"{s}_mei"),
                    ],
                    [tldr],
                ),
            ]
        )

    phase_cmd = [
        py,
        str(HERE / "plot_phasing_qc.py"),
        "--out-prefix",
        str(folders["phasing"] / f"{s}_phasing_qc"),
    ]
    phase_required = []
    if whatshap_phased:
        phase_cmd += ["--whatshap-vcf", str(whatshap_phased)]
        phase_required.append(whatshap_phased)
    if args.platform == "lrs" and longphase:
        phase_cmd += ["--longphase-vcf", str(longphase)]
        phase_required.append(longphase)

    if phase_required:
        if args.platform == "srs":
            phase_cmd += ["--title", "Short-read local small-variant phasing"]
        jobs.append((phase_cmd, phase_required))
    else:
        print("[SKIP] no WhatsHap/LongPhase phased VCF found")

    if args.platform == "lrs" and methylation:
        methylation_cmd = [
            py,
            str(HERE / "plot_methylation.py"),
            "--methylation-units", args.methylation_units,
            "--input",
            str(methylation),
            "--out-prefix",
            str(folders["methylation"] / f"{s}_methylation"),
        ]
        if args.methylation_region:
            methylation_cmd += ["--region", args.methylation_region]
        jobs.append((methylation_cmd, [methylation]))
    elif args.platform == "lrs":
        print("[SKIP] no modkit bedMethyl/.bed.gz file found")

    for command, required in jobs:
        run(command, required, args.dry_run, planned_paths)

    print(f"[OK] plot directory: {out}")


def main():
    global RUN_MANIFEST
    RUN_RECORDS.clear()
    RUN_MANIFEST = None
    try:
        with ExitStack() as stack:
            _main(parse_args(), stack)
    finally:
        if RUN_MANIFEST is not None:
            with RUN_MANIFEST.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, ["PLOT_SCRIPT", "STATUS", "DETAIL"], delimiter="\t")
                writer.writeheader()
                writer.writerows(RUN_RECORDS)


if __name__ == "__main__":
    main()


