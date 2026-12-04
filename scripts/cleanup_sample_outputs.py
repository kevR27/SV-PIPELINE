#!/usr/bin/env python3
"""Preview or remove working files from one completed SRS or LRS sample."""

import argparse
import filecmp
import gzip
import json
import os
from pathlib import Path
import shutil
import stat

from audit_saved_lrs_outputs import required_sources


def cleanup_groups(folder, platform):
    """For each group, list the retained outputs and their disposable working paths."""
    sample = folder.name
    # Presentation-only inventories have no downstream workflow consumers.
    # Require the completed plot run, not just the earlier results table.
    for plot_root in ("plots", "plots_reanalysis"):
        for candidate in sorted((folder / plot_root / "12_candidate_loci").glob("top_*/candidate_locus_manifest.tsv")):
            yield [f"{plot_root}/plot_run_manifest.tsv"], [str(candidate.relative_to(folder))]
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
        for extension, canonical in (("_RESULTS.tsv", needlr + ".tsv"),
                                     ("_RESULTS.vcf.gz", needlr + ".vcf.gz")):
            if cache_paths is None or not retained_file(folder, canonical):
                continue
            for candidate in sorted(native_root.glob("run.*/**/*" + extension)):
                if (candidate.is_file() and not candidate.is_symlink()
                        and candidate.resolve() == candidate
                        and candidate.resolve() not in cache_paths
                        and filecmp.cmp(candidate, folder / canonical, shallow=False)):
                    yield [canonical], [str(candidate.relative_to(folder))]
        yield [delly + ".vcf"], [delly + ".bcf"]
        yield [f"sv/cutesv/{sample}_cutesv.vcf"], ["sv/cutesv/tmp/"]
        clair3 = f"snp_clair3/{sample}.vcf.gz"
        yield [clair3, clair3 + ".tbi"], ["snp_clair3/tmp/"]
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


def cleanup_tool(name):
    if (name.startswith(("plots/12_candidate_loci/", "plots_reanalysis/12_candidate_loci/"))
            and name.endswith("/candidate_locus_manifest.tsv")) or (
            name.startswith("plots/15_x_inactivation/") and name.endswith("_xci_plot_manifest.tsv")):
        return "manifests"
    for prefix, tool in (
        ("genomiser/", "genomiser"), ("sv/merged/", "merge"), ("sv/delly/", "delly"),
        ("coverage/", "mosdepth"), ("gene_discovery/.postprocess_tmp/", "postprocess"),
        ("qc/", "preflight"), ("logs/qc/", "preflight"),
        ("sv/annotsv/phenotype.tsv", "postprocess"), ("interpretation/sv_rank.tsv.gz", "postprocess"),
        ("gene_discovery/final/", "postprocess"),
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


def completed_results(folder, platform):
    sample = folder.name
    results = folder / f"{sample}_results.tsv.gz"
    manifest = folder / f"genomiser/{sample}.genomiser.manifest.json"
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
    with gzip.open(results, "rb") as handle:
        columns = handle.readline().rstrip().split(b"\t")
        if not {b"SOURCE", b"SV_ID", b"GENE", b"PANEL_STATUS", b"CANDIDATE_STATUS"}.issubset(columns):
            raise ValueError(f"Unexpected results header in {results}")
        # Read through the gzip trailer to catch incomplete or damaged results.
        while handle.read(1024 * 1024):
            pass
    return results.stat().st_mtime_ns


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


def plot_manifest_cutoff(folder, name, completed_at):
    if name.startswith("plots/15_x_inactivation/"):
        marker = folder / "plots/15_x_inactivation/.xci_plots.done"
        summary = folder / f"xci/{folder.name}_xci_summary.tsv"
        if not summary.is_file():
            raise ValueError("Missing XCI summary")
        newest_source = summary.stat().st_mtime_ns
    else:
        root = folder / name.split("/", 1)[0]
        marker = root / ".thesis_plots.done"
        run = root / "plot_run_manifest.tsv"
        with run.open(newline="") as handle:
            import csv
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if any(row.get("STATUS") == "FAILED" for row in rows) or not any(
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", required=True, choices=["srs", "lrs"])
    parser.add_argument("sample_directory", type=Path, help="Completed output directory for one sample")
    parser.add_argument("--delete", action="store_true", help="Delete listed paths. The default is a preview.")
    parser.add_argument("--tool", action="append", choices=[
        "genomiser", "merge", "delly", "mosdepth", "postprocess", "needlr",
        "cutesv", "clair3", "deepvariant", "manta", "gridss", "melt", "integration", "preflight", "manifests"
    ], help="Limit cleanup to selected tools (repeatable); default: all supported tools")
    args = parser.parse_args()
    folder = args.sample_directory.resolve(strict=True)
    completed_at = completed_results(folder, args.platform)
    plan = []
    skipped = False
    for retained, candidates in cleanup_groups(folder, args.platform):
        for name in candidates:
            tool = cleanup_tool(name)
            if args.tool and tool not in args.tool:
                continue
            path = folder / name
            if path.parent.resolve() != path.parent:
                print(f"Skip {path} (parent is a symbolic link)")
                skipped = True
                continue
            if not os.path.lexists(path):
                continue
            missing = [item for item in retained if not retained_file(folder, item)]
            if missing:
                print(f"Skip {path} (requires saved output {', '.join(missing)})")
                skipped = True
                continue
            try:
                cutoff = plot_manifest_cutoff(folder, name, completed_at) if tool == "manifests" else completed_at
            except (OSError, ValueError) as error:
                print(f"Skip {path} ({error})")
                skipped = True
                continue
            newer = [item for item in retained if (folder / item).stat().st_mtime_ns > cutoff]
            if newer:
                print(f"Skip {path} (retained outputs newer than the final results: {', '.join(newer)})")
                skipped = True
                continue
            directory = name.endswith("/")
            if directory != path.is_dir() or (directory and path.is_symlink()):
                print(f"Skip {path} (unexpected file type)")
                skipped = True
                continue
            try:
                size = path_size(path, cutoff, folder.stat().st_dev)
            except ValueError as error:
                print(f"Skip {path} ({error})")
                skipped = True
                continue
            plan.append((path, directory, size, tool))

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


if __name__ == "__main__":
    try:
        main()
    except (OSError, EOFError, ValueError) as error:
        raise SystemExit(str(error))
