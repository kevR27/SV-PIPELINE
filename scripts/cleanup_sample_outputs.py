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
    combined = f"genomiser/{sample}.genomiser.input.vcf.gz"
    projected = ["genomiser/small.renamed.vcf.gz", "genomiser/sv.patient.vcf.gz",
                 "genomiser/sv.genomiser.prepared.vcf.gz"]
    yield [combined, combined + ".tbi", "genomiser/sv.genotype_projection.tsv",
           "genomiser/sv.genomiser.large_deletion_changes.tsv"], (
        projected + [path + ".tbi" for path in projected] + ["genomiser/.sort_tmp/"]
    )

    merged = f"sv/merged/{sample}_merged_SV"
    yield [merged + ".vcf.gz", merged + ".vcf.gz.tbi"], [
        merged + ".raw.vcf", merged + ".sanitized.vcf",
        "sv/merged/.bcftools_sort_tmp/" if platform == "lrs" else "sv/merged/.sorttmp/",
    ]
    delly = f"sv/delly/{sample}_delly"
    if platform == "lrs":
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
    integrated = f"sv/integrated/{sample}_integrated_SV.vcf"
    yield [integrated + ".gz", integrated + ".gz.tbi"], [integrated]
    for vcf in sorted((folder / "mei/melt/families").glob("*.final_comp.vcf")):
        if vcf.name.startswith(sample + "."):
            family = vcf.name[len(sample) + 1:-len(".final_comp.vcf")]
            if family and family not in {".", ".."}:
                yield [str(vcf.relative_to(folder)), f"mei/melt/{sample}.MEI.merged.vcf.gz"], [
                    f"mei/melt/work/{family}/run/",
                ]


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
    if manifest.stat().st_mtime_ns > results.stat().st_mtime_ns:
        raise ValueError("The Genomiser run is newer than the final results table")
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", required=True, choices=["srs", "lrs"])
    parser.add_argument("sample_directory", type=Path, help="Completed output directory for one sample")
    parser.add_argument("--delete", action="store_true", help="Delete listed paths. The default is a preview.")
    args = parser.parse_args()
    folder = args.sample_directory.resolve(strict=True)
    completed_at = completed_results(folder, args.platform)
    plan = []
    skipped = False
    for retained, candidates in cleanup_groups(folder, args.platform):
        for name in candidates:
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
            directory = name.endswith("/")
            if directory != path.is_dir() or (directory and path.is_symlink()):
                print(f"Skip {path} (unexpected file type)")
                skipped = True
                continue
            try:
                size = path_size(path, completed_at, folder.stat().st_dev)
            except ValueError as error:
                print(f"Skip {path} ({error})")
                skipped = True
                continue
            plan.append((path, directory, size))

    for path, directory, size in plan:
        print(f"{'Removing' if args.delete else 'Would remove'} {path} ({size:,} bytes)", flush=True)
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
