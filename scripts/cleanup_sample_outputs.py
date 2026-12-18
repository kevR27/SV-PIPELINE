#!/usr/bin/env python3
"""Preview standard or terminal final-archive cleanup for one completed sample."""

import argparse
import csv
import filecmp
import gzip
import json
import os
from pathlib import Path
import shutil
import stat

from audit_saved_lrs_outputs import required_sources


def cleanup_groups(folder, platform, final_archive=False):
    """For each group, list the retained outputs and their disposable working paths."""
    sample = folder.name
    # Presentation-only inventories have no downstream workflow consumers.
    # Require the completed plot run, not just the earlier results table.
    for plot_root in ("plots", "plots_reanalysis"):
        # Retired automatically generated review files and the old persistent
        # plot view are not used by the current launcher. Keep any review with
        # edits (including edits outside the dedicated notes columns).
        review_dir = f"{plot_root}/00_start_here"
        generated = f"{review_dir}/{sample}_candidate_review.generated.tsv"
        editable = f"{review_dir}/{sample}_candidate_review.tsv"
        obsolete = [generated, f"{review_dir}/{sample}_candidate_shortlist.tsv",
                    f"{review_dir}/START_HERE.txt", f"{plot_root}/sv_gene_view.tsv.gz"]
        if retained_file(folder, editable):
            if retained_file(folder, generated) and filecmp.cmp(
                    folder / editable, folder / generated, shallow=False):
                obsolete.insert(0, editable)
            else:
                print(f"Keeping {folder / editable}: may contain researcher edits")
        yield [f"{sample}_results.tsv.gz", f"{plot_root}/plot_run_manifest.tsv"], obsolete
        # The observations TSV contains the actual evidence matrix cells.
        # The old matrix TSV copied all result fields and is not an input.
        prefix = f"{plot_root}/13_candidate_genes/{sample}_candidate_evidence"
        yield [prefix + "_observations.tsv", f"{plot_root}/plot_run_manifest.tsv"], [
            prefix + "_matrix.tsv",
        ]
        for candidate in sorted((folder / plot_root / "12_candidate_loci").glob("top_*/candidate_locus_manifest.tsv")):
            yield [f"{plot_root}/plot_run_manifest.tsv"], [str(candidate.relative_to(folder))]
        # Redundant copies written by older locus plotting versions.
        for locus_dir in sorted((folder / plot_root / "12_candidate_loci").glob("top_*")):
            if not locus_dir.is_dir():
                continue
            yield [f"{plot_root}/plot_run_manifest.tsv", f"{sample}_results.tsv.gz"], [
                str((locus_dir / "candidate_exon_annotations.tsv").relative_to(folder))]
            for depth_copy in locus_dir.glob("*_depth_source.tsv"):
                stem = depth_copy.name.removesuffix("_depth_source.tsv")
                yield [f"{plot_root}/plot_run_manifest.tsv", str((locus_dir / (stem + ".pdf")).relative_to(folder))], [str(depth_copy.relative_to(folder))]
            for source in (locus_dir / "candidate_cards").glob("*_sources.tsv"):
                stem = source.name.removesuffix("_sources.tsv")
                yield [f"{plot_root}/plot_run_manifest.tsv", str((locus_dir / (stem + ".pdf")).relative_to(folder))], [
                    str((source.parent / (stem + suffix)).relative_to(folder))
                    for suffix in (".pdf", ".png", ".svg", "_sources.tsv")]
    # The retired R phenotype plot has a single path shared by both plot modes.
    # Require a current, completed Python replacement in either mode.
    yield [f"{sample}_results.tsv.gz"], [
        f"plots_r/hpo/{sample}_hpo_heatmap{suffix}" for suffix in (".pdf", ".png", ".svg")]
    if platform == "lrs":
        yield [f"xci/{sample}_xci_summary.tsv"], [
            f"plots/15_x_inactivation/{sample}_xci_plot_manifest.tsv",
        ]
    # Retired preflight reports and leftover declared Snakemake temp files.
    # Do not remove the ordinary QC summaries or other run manifests.
    yield [f"{sample}_results.tsv.gz"], [
        f"qc/{platform}_preflight.tsv", f"qc/{platform}_preflight.json",
        f"logs/qc/{platform}_preflight.log",
    ]
    yield [f"{sample}_results.tsv.gz",
           f"gene_discovery/final/{sample}_large_sv_genes.tsv",
           f"gene_discovery/final/{sample}_snv_sv_candidates.tsv"], [
        "sv/annotsv/phenotype.tsv", "interpretation/sv_rank.tsv.gz",
        f"gene_discovery/final/{sample}_gene_effects.tsv.gz",
    ]
    combined = f"genomiser/{sample}.genomiser.input.vcf.gz"
    projected = ["genomiser/small.renamed.vcf.gz", "genomiser/sv.patient.vcf.gz",
                 "genomiser/sv.genomiser.prepared.vcf.gz"]
    yield [combined, combined + ".tbi", "genomiser/sv.genotype_projection.tsv",
           "genomiser/sv.genomiser.large_deletion_changes.tsv"], (
        projected + [path + ".tbi" for path in projected] + [path + ".csi" for path in projected]
        + ["genomiser/sv.patient.vcf", "genomiser/small.sample_name.txt", "genomiser/.sort_tmp/"]
    )

    merged = f"sv/merged/{sample}_merged_SV"
    yield [merged + ".vcf.gz", merged + ".vcf.gz.tbi"], [
        merged + ".raw.vcf", merged + ".sanitized.vcf",
        "sv/merged/.bcftools_sort_tmp/" if platform == "lrs" else "sv/merged/.sorttmp/",
    ]
    delly = f"sv/delly/{sample}_delly"
    if platform == "lrs":
        coverage = f"coverage/{sample}"
        # Full-resolution per-base coverage is not consumed by the current DAG.
        # Keep the original QC statistics and the actual binned coverage.
        yield [coverage + ".mosdepth.summary.txt", coverage + ".mosdepth.global.dist.txt",
               f"coverage/binned/{sample}.10kb.regions.bed.gz"], [
            coverage + ".per-base.bed.gz", coverage + ".per-base.bed.gz.csi",
            coverage + ".per-base.bed.gz.tbi",
        ]
        final_evidence = f"gene_discovery/{sample}_integrated_SV_gene_analysis.final.tsv.gz"
        yield [final_evidence], [
            f"gene_discovery/.postprocess_tmp/{sample}.{suffix}.tsv.gz"
            for suffix in ("sv_evidence", "gnomad.delta", "complementary.delta", "multimodal.delta", "mitocarta.delta")
        ]
        # A previous needLR implementation kept a second copy in its native run.
        # Only remove files that are byte-identical to the canonical results,
        # and are not currently referenced by the cache manifest.
        native_root = folder / "sv/needlr/annotate_out"
        cache_manifest = native_root / ".completed_run.json"
        if cache_manifest.is_file():
            try:
                cache_paths = {Path(row["path"]).resolve() for row in
                               json.loads(cache_manifest.read_text())["outputs"]}
            except (OSError, ValueError, KeyError, TypeError):
                cache_paths = None
        else:
            cache_paths = None
        needlr = f"sv/needlr/{sample}_needLR_RESULTS"
        needlr_outputs = [needlr + ".tsv", needlr + ".vcf.gz"]
        # The snapshot is regenerated before every cache check; the completed
        # run record, not this snapshot, is required for cache reuse.
        yield needlr_outputs + ["sv/needlr/annotate_out/.completed_run.json"], [
            "sv/needlr/annotate_out/.current_inputs.json",
            "sv/needlr/annotate_out/.completed_run.json.tmp",
        ]
        # needLR names the paired VCF by replacing _RESULTS.tsv with .vcf.gz.
        # Compare only these known outputs, never delete an entire native run.
        if cache_paths is not None:
            for tsv in sorted(native_root.glob("run.*/**/*_RESULTS.tsv")):
                vcf = tsv.with_name(tsv.name.removesuffix("_RESULTS.tsv") + ".vcf.gz")
                for candidate, canonical in zip((tsv, vcf), needlr_outputs):
                    if (retained_file(folder, canonical)
                            and candidate.is_file() and not candidate.is_symlink()
                            and candidate.resolve() == candidate
                            and (final_archive or candidate.resolve() not in cache_paths)
                            and filecmp.cmp(candidate, folder / canonical, shallow=False)):
                        yield [canonical], [str(candidate.relative_to(folder))]
        # These are regenerated inside the phased modkit rule; do not remove
        # failed/in-progress scratch unless the completed XCI result is saved.
        yield [f"xci/{sample}_xci_summary.tsv"] + [
            f"xci/methylation/{sample}.chrX.{hap}.5mC.bedmethyl.gz"
            for hap in ("hp1", "hp2", "combined")
        ], [
            "xci/methylation/.current_modkit_inputs.json",
            f"xci/methylation/.{sample}.modkit_phased_tmp/",
        ]
        yield [delly + ".vcf"], [delly + ".bcf"]
        yield [f"sv/cutesv/{sample}_cutesv.vcf"], ["sv/cutesv/tmp/"]
        clair3 = f"snp_clair3/{sample}.vcf.gz"
        # Clair3's separate model-stage calls are not the merged callset.
        # No downstream workflow or plotting rule consumes these outputs.
        yield [clair3, clair3 + ".tbi"], ["snp_clair3/tmp/"] + [
            f"snp_clair3/{stem}.vcf.gz{suffix}"
            for stem in ("pileup", "full_alignment") for suffix in ("", ".tbi", ".csi")
            if sample != stem
        ]
        # The tool also leaves its original output next to the sample-named copy.
        original = folder / "snp_clair3/merge_output.vcf.gz"
        if sample != "merge_output" and original.is_file() and retained_file(folder, clair3):
            if filecmp.cmp(original, folder / clair3, shallow=False):
                yield [clair3, clair3 + ".tbi"], [
                    "snp_clair3/merge_output.vcf.gz", "snp_clair3/merge_output.vcf.gz.tbi",
                ]
            else:
                print(f"Keeping {original} because it differs from {clair3}")
        return

    yield [delly + ".vcf.gz", delly + ".vcf.gz.tbi"], [delly + ".bcf"]
    deepvariant = f"snp_deepvariant/{sample}.vcf.gz"
    yield [deepvariant, deepvariant + ".tbi"], ["snp_deepvariant/intermediate/"]
    manta = f"sv/manta/{sample}_manta"
    yield [manta + ".original.vcf.gz", manta + ".vcf.gz", manta + ".vcf.gz.tbi"], [
        "sv/manta/rundir/workspace/",
    ]
    gridss = f"sv/gridss/{sample}.gridss.vcf.gz"
    yield [gridss, gridss + ".tbi"], [f"sv/gridss/work/{sample}.gridss.vcf"]
    # Only the scratch target BED is disposable; the focused VCF is retained.
    focused = f"snp_deepvariant/{sample}.nuclear_mito_candidates.vcf.gz"
    yield [focused, focused + ".tbi"], [f"snp_deepvariant/{sample}.nuclear_mito_targets.bed"]
    melt_merged = f"mei/melt/{sample}.MEI.merged.vcf.gz"
    yield [melt_merged, melt_merged + ".tbi"], ["mei/melt/.sorttmp/"]
    integrated = f"sv/integrated/{sample}_integrated_SV.vcf"
    yield [integrated + ".gz", integrated + ".gz.tbi"], [integrated]
    for vcf in sorted((folder / "mei/melt/families").glob("*.final_comp.vcf")):
        if vcf.name.startswith(sample + "."):
            family = vcf.name[len(sample) + 1:-len(".final_comp.vcf")]
            if family and family not in {".", ".."}:
                yield [str(vcf.relative_to(folder)), f"mei/melt/{sample}.MEI.merged.vcf.gz"], [
                    f"mei/melt/work/{family}/run/",
                ]


def final_archive_groups(folder, platform):
    """Only these exact metadata outputs are disposable in a terminal archive."""
    sample = folder.name
    for plot_root in ("plots", "plots_reanalysis"):
        for candidate in sorted((folder / plot_root / "12_candidate_loci").glob("top_*/gene_phase/phase_gene_manifest.tsv")):
            yield [f"{plot_root}/plot_run_manifest.tsv",
                   str(candidate.with_name("phase_pairs_source.tsv").relative_to(folder))], [
                str(candidate.relative_to(folder))
            ]
        yield [f"{sample}_results.tsv.gz"], [f"{plot_root}/plot_run_manifest.tsv"]
    yield [f"{sample}_results.tsv.gz",
           f"gene_discovery/{sample}_allele_assessment.tsv",
           f"gene_discovery/{sample}_allele_disease_hypotheses.tsv"], [
        f"gene_discovery/{sample}_allele_assessment.manifest.json",
    ]
    if platform == "lrs":
        yield [f"sv/needlr/{sample}_needLR_RESULTS.tsv",
               f"sv/needlr/{sample}_needLR_RESULTS.vcf.gz"], [
            "sv/needlr/annotate_out/.completed_run.json",
        ]
    # The completion validator uses this manifest. Delete it LAST, only
    # after planning all cleanup and deleting the other selected paths.
    yield [f"{sample}_results.tsv.gz",
           f"genomiser/{sample}.genomiser.genes.tsv",
           f"genomiser/{sample}.genomiser.variants.tsv",
           f"genomiser/{sample}.genomiser.html"], [
        f"genomiser/{sample}.genomiser.manifest.json",
    ]


def cleanup_tool(name):
    if (name.startswith(("plots/12_candidate_loci/", "plots_reanalysis/12_candidate_loci/"))
            and name.endswith("/candidate_locus_manifest.tsv")) or (
            name.startswith("plots/15_x_inactivation/") and name.endswith("_xci_plot_manifest.tsv")):
        return "manifests"
    if name.startswith(("plots/", "plots_reanalysis/", "plots_r/hpo/")):
        return "plots"
    for prefix, tool in (
        ("genomiser/", "genomiser"), ("sv/merged/", "merge"), ("sv/delly/", "delly"),
        ("coverage/", "mosdepth"), ("gene_discovery/.postprocess_tmp/", "postprocess"),
        ("qc/", "preflight"), ("logs/qc/", "preflight"),
        ("sv/annotsv/phenotype.tsv", "postprocess"), ("interpretation/sv_rank.tsv.gz", "postprocess"),
        ("gene_discovery/final/", "postprocess"),
        ("xci/methylation/", "xci"),
        ("sv/needlr/", "needlr"), ("sv/cutesv/", "cutesv"), ("snp_clair3/", "clair3"),
        ("snp_deepvariant/", "deepvariant"), ("sv/manta/", "manta"), ("sv/gridss/", "gridss"),
        ("mei/melt/", "melt"), ("sv/integrated/", "integration"),
    ):
        if name.startswith(prefix):
            return tool
    raise ValueError(f"Unclassified cleanup path: {name}")


def retained_file(folder, name):
    path = folder / name
    # A retained copy linked into a work directory would disappear with that directory.
    return path.resolve() == path and path.is_file() and path.stat().st_size > 0


def checked_columns(path, required):
    """Check the header and read through the gzip trailer, even for empty reviews."""
    with gzip.open(path, "rb") as handle:
        columns = set(handle.readline().rstrip().split(b"\t"))
        if not required.issubset(columns):
            raise ValueError(f"Unexpected table header in {path}")
        while handle.read(1024 * 1024):
            pass
    return columns


def completed_results(folder, platform):
    sample = folder.name
    results = folder / f"{sample}_results.tsv.gz"
    manifest = folder / f"genomiser/{sample}.genomiser.manifest.json"
    if not retained_file(folder, str(manifest.relative_to(folder))):
        raise ValueError("Missing or linked Genomiser manifest: cannot validate cleanup. "
                         "If final archive cleanup was already completed, do not rerun it.")
    with manifest.open() as handle:
        run = json.load(handle)
    master = (f"sv/merged/{sample}_merged_SV.vcf.gz" if platform == "lrs"
              else f"sv/integrated/{sample}_integrated_SV.vcf.gz")
    if run.get("sample_id") != sample or Path(run.get("sv_vcf", "")).name != Path(master).name:
        raise ValueError(f"Genomiser manifest does not match {platform.upper()} sample {sample}")

    required = [results.name, master, f"genomiser/{sample}.genomiser.html",
                f"genomiser/{sample}.genomiser.genes.tsv", f"genomiser/{sample}.genomiser.variants.tsv"]
    if platform == "lrs":
        required.extend(str(Path(path).relative_to(sample)) for path in required_sources(sample).values())
    else:
        required.append(f"snp_deepvariant/{sample}.vcf.gz")
    for name in required:
        if not retained_file(folder, name):
            raise ValueError(f"Expected a saved, nonempty file at {folder / name}")
    completed_at = results.stat().st_mtime_ns
    if manifest.stat().st_mtime_ns > completed_at:
        raise ValueError("The Genomiser run is newer than the final results table")
    newer = [name for name in required if (folder / name).stat().st_mtime_ns > completed_at]
    if newer:
        raise ValueError("Saved analysis inputs are newer than the final results table: " + ", ".join(newer))
    columns = checked_columns(results, {b"SOURCE", b"SV_ID", b"GENE", b"PANEL_STATUS", b"CANDIDATE_STATUS"})
    # Older archives predate the linked review table.
    if b"RESULT_ROW" in columns:
        review = folder / f"{sample}_top200_clinical_review.tsv.gz"
        if not retained_file(folder, review.name) or review.stat().st_mtime_ns < completed_at:
            raise ValueError(f"Build the missing or outdated gene review before cleanup: {review}")
        checked_columns(review, {b"RESULT_ROW", b"WHY_INCLUDED", b"GENE", b"ACTION_GROUP"})
    return completed_at


def path_size(path, completed_at, device):
    """Inspect allocated bytes without following links or crossing filesystems."""
    info = path.lstat()
    if info.st_dev != device or (stat.S_ISDIR(info.st_mode) and path.is_mount()):
        raise ValueError(f"Mounted filesystem at {path}")
    if info.st_mtime_ns > completed_at:
        raise ValueError(f"Work newer than the results table at {path}")
    size = info.st_blocks * 512 if info.st_nlink == 1 else 0
    if stat.S_ISDIR(info.st_mode):
        for child in path.iterdir():
            size += path_size(child, completed_at, device)
    elif not (stat.S_ISREG(info.st_mode) or stat.S_ISLNK(info.st_mode)):
        raise ValueError(f"Unexpected file type at {path}")
    return size


def xci_cutoff(folder):
    sample = folder.name
    name = f"xci/{sample}_xci_summary.tsv"
    if not retained_file(folder, name):
        raise ValueError("Missing XCI summary")
    summary = folder / name
    cutoff = summary.stat().st_mtime_ns
    eligibility = folder / f"xci/{sample}_xci_eligibility.tsv"
    if os.path.lexists(eligibility):
        if not retained_file(folder, str(eligibility.relative_to(folder))):
            raise ValueError("Invalid XCI eligibility report")
        with eligibility.open(newline="") as handle:
            row = next(csv.DictReader(handle, delimiter="\t"), {})
        if row.get("XCI_ELIGIBILITY") != "ELIGIBLE_XX_COMPATIBLE" or eligibility.stat().st_mtime_ns > cutoff:
            raise ValueError("XCI summary is not current for an eligible sample")
    return cutoff


def validate_archive_xci(folder):
    """Do not finalize a sample with a recorded eligible but unfinished XCI run."""
    sample = folder.name
    relative = f"xci/{sample}_xci_eligibility.tsv"
    eligibility = folder / relative
    if not os.path.lexists(eligibility):
        return  # XCI may be disabled or this may be an older completed run.
    if not retained_file(folder, relative):
        raise ValueError("Invalid XCI eligibility report")
    with eligibility.open(newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"), {})
    status = row.get("XCI_ELIGIBILITY")
    if status == "ELIGIBLE_XX_COMPATIBLE":
        cutoff = xci_cutoff(folder)
        required = [f"xci/{sample}_xci_blocks.tsv", f"xci/{sample}_xci_sensitivity.tsv"] + [
            f"xci/methylation/{sample}.chrX.{hap}.5mC.bedmethyl.gz"
            for hap in ("hp1", "hp2", "combined")
        ]
        for name in required:
            if not retained_file(folder, name) or (folder / name).stat().st_mtime_ns > cutoff:
                raise ValueError(f"Eligible XCI analysis is incomplete or stale: {name}")
    elif status not in {
        "NOT_SELECTED_KNOWN_MALE", "NOT_EVALUABLE_LOW_CHRX_COVERAGE",
        "NOT_EVALUABLE_XX_COMPATIBILITY", "NOT_EVALUABLE_INSUFFICIENT_PHASED_MODIFIED_READS",
    }:
        raise ValueError("Unrecognized XCI eligibility status")


def plot_manifest_cutoff(folder, name, completed_at):
    if name.startswith("plots/15_x_inactivation/"):
        marker = folder / "plots/15_x_inactivation/.xci_plots.done"
        newest_source = xci_cutoff(folder)
    else:
        root = folder / name.split("/", 1)[0]
        marker = root / ".thesis_plots.done"
        run = root / "plot_run_manifest.tsv"
        if not retained_file(folder, str(run.relative_to(folder))):
            raise ValueError("Missing or linked plot run manifest")
        with run.open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if any(row.get("STATUS") in {"FAILED", "DRY_RUN"} for row in rows) or not any(
                row.get("STATUS") == "COMMAND_COMPLETED" for row in rows):
            raise ValueError("Plot run was not recorded as completed")
        if name.endswith(("candidate_locus_manifest.tsv", "phase_gene_manifest.tsv")) and not any(
                row.get("PLOT_SCRIPT") == "plot_candidate_locus.py" and
                row.get("STATUS") == "COMMAND_COMPLETED" for row in rows):
            raise ValueError("Candidate-locus plotting was not recorded as completed")
        newest_source = max(completed_at, run.stat().st_mtime_ns)
    if not marker.is_file() or marker.resolve() != marker:
        raise ValueError("Missing or linked plot completion marker")
    cutoff = marker.stat().st_mtime_ns
    if cutoff < newest_source:
        raise ValueError("Plot completion marker predates its inputs")
    return cutoff


def legacy_hpo_cutoff(folder, completed_at):
    """Only retire the old R HPO plot when its Python replacement is current."""
    cutoffs = []
    for root in ("plots", "plots_reanalysis"):
        replacement = f"{root}/07_phenotype_and_genomiser/{folder.name}_gene_hpo.pdf"
        if not (folder / replacement).exists():
            replacement = f"{root}/06_phenotype/{folder.name}_gene_hpo.pdf"
        if not retained_file(folder, replacement):
            continue
        try:
            cutoff = plot_manifest_cutoff(folder, replacement, completed_at)
        except (OSError, ValueError):
            continue
        if (folder / replacement).stat().st_mtime_ns <= cutoff:
            cutoffs.append(cutoff)
    if not cutoffs:
        raise ValueError("No current completed Python HPO replacement plot; keep legacy R plot")
    return max(cutoffs)


def plan_cleanup(folder, groups, completed_at, tools=None, archive=False):
    """Build the complete deletion plan before modifying any files."""
    plan = []
    skipped = False
    seen = set()
    device = folder.stat().st_dev
    for retained, candidates in groups:
        for name in candidates:
            tool = "final-archive" if archive else cleanup_tool(name)
            if tools and tool not in tools:
                continue
            path = folder / name
            if path in seen:
                continue
            # Ignore absent optional products, but never follow a linked parent.
            if not os.path.lexists(path):
                continue
            seen.add(path)
            if path.parent.resolve() != path.parent:
                print(f"Skip {path} (parent is a symbolic link)")
                skipped = True
                continue
            missing = [item for item in retained if not retained_file(folder, item)]
            if missing:
                print(f"Skip {path} (requires saved output {', '.join(missing)})")
                skipped = True
                continue
            try:
                if name.startswith("plots_r/hpo/"):
                    cutoff = legacy_hpo_cutoff(folder, completed_at)
                elif name.startswith(("plots/", "plots_reanalysis/")):
                    cutoff = plot_manifest_cutoff(folder, name, completed_at)
                elif tool == "xci":
                    cutoff = xci_cutoff(folder)
                else:
                    cutoff = completed_at
            except (OSError, ValueError) as error:
                print(f"Skip {path} ({error})")
                skipped = True
                continue
            newer = [item for item in retained if (folder / item).stat().st_mtime_ns > cutoff]
            if newer:
                print(f"Skip {path} (retained outputs newer than completed analysis: {', '.join(newer)})")
                skipped = True
                continue
            directory = name.endswith("/")
            if directory != path.is_dir() or (directory and path.is_symlink()):
                print(f"Skip {path} (unexpected file type)")
                skipped = True
                continue
            try:
                size = path_size(path, cutoff, device)
            except ValueError as error:
                print(f"Skip {path} ({error})")
                skipped = True
                continue
            plan.append((path, directory, size, tool))
    return plan, skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", required=True, choices=["srs", "lrs"])
    parser.add_argument("sample_directory", type=Path, help="Completed output directory for one sample")
    parser.add_argument("--delete", action="store_true", help="Delete listed paths. The default is a preview.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--standard", action="store_true", help="Default: preserve workflow and cache manifests")
    mode.add_argument("--final-archive", action="store_true",
                      help="Terminal cleanup: also remove declared/provenance manifests; reruns may recompute")
    parser.add_argument("--tool", action="append", choices=[
        "genomiser", "merge", "delly", "mosdepth", "postprocess", "needlr",
        "cutesv", "clair3", "deepvariant", "manta", "gridss", "melt", "integration", "preflight", "manifests", "xci", "plots"
    ], help="Limit standard cleanup to selected tools (repeatable)")
    args = parser.parse_args()
    if args.final_archive and args.tool:
        parser.error("--final-archive must include the complete cleanup; do not combine it with --tool")
    folder = args.sample_directory.resolve(strict=True)
    completed_at = completed_results(folder, args.platform)
    if args.final_archive and args.platform == "lrs":
        validate_archive_xci(folder)
    print("Mode: FINAL ARCHIVE (not resumable without regenerating metadata)" if args.final_archive
          else "Mode: STANDARD (preserve workflow and cache metadata)")
    plan, skipped = plan_cleanup(folder, cleanup_groups(folder, args.platform, args.final_archive),
                                 completed_at, args.tool)
    if args.final_archive:
        archive_plan, archive_skipped = plan_cleanup(folder, final_archive_groups(folder, args.platform),
                                                     completed_at, archive=True)
        plan.extend(archive_plan)
        skipped = skipped or archive_skipped
        # Do not destroy completion evidence if any requested existing path
        # could not be verified. No changes are made even to standard files.
        if skipped:
            raise ValueError("Final archive refused: some cleanup paths could not be verified. "
                             "Review the skipped paths above; nothing was deleted.")
    for path, directory, size, tool in plan:
        print(f"[{tool}] {'Removing' if args.delete else 'Would remove'} {path} ({size:,} bytes)", flush=True)
        if args.delete:
            if directory:
                shutil.rmtree(path)
            else:
                path.unlink()
    verb = "Removed" if args.delete else "Selected"
    print(f"{verb} {len(plan)} paths, approximately {sum(item[2] for item in plan):,} bytes.")
    if skipped:
        print("Skipped paths were kept.")
    if args.final_archive:
        print("Final archive removes metadata needed by Snakemake/cache and this cleanup validator. "
              "Keep the archive for interpretation; a future workflow run may regenerate outputs.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, EOFError, ValueError) as error:
        raise SystemExit(str(error))
