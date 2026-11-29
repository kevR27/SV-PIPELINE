"""Find Illumina BAM inputs from one directory containing sample folders.

Expected: <input_root>/<sample_id>/<sample_id>.bam and its BAM index.
Only immediate sample directories are scanned. This deliberately does not
look inside downstream RESULTS or guess a sample's clinical phenotype.
"""
from pathlib import Path


def discover_srs_samples(input_root, exclude_samples=()):
    root = Path(input_root).expanduser().resolve()
    if not root.is_dir():
        raise ValueError(f"SRS input_root does not exist: {root}")

    exclude = {str(s) for s in exclude_samples}
    found = {}
    for folder in sorted(root.iterdir()):
        if not folder.is_dir() or folder.name in exclude:
            continue
        name = folder.name
        # Clinical patient directories use numeric IDs. This intentionally
        # excludes HG002 and unrelated test/control directories.
        if not name.isdecimal():
            continue
        # An output/results folder isn't an input sample. Require exact BAM
        # basename to avoid adding intermediate or unrelated alignments.
        candidate = folder / f"{name}.bam"
        if not candidate.is_file():
            continue

        index = candidate.with_name(candidate.name + ".bai")
        alternative = candidate.with_suffix(".bai")
        if not index.is_file() and not alternative.is_file():
            raise ValueError(
                f"Sample {name} has a BAM but no index: expected {index} "
                f"or {alternative}; index the BAM before running"
            )
        found[name] = str(candidate)

    if not found:
        raise ValueError(
            f"No indexed <sample>/<sample>.bam files found under {root}. "
            "Check input_root or use an explicit samples mapping."
        )
    return found
