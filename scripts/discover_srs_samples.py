"""Resolve one original alignment BAM per sample for SRS and LRS."""
from pathlib import Path


def bam_index_path(bam):
    """Return the standard sibling BAI path used by alignment tools."""
    bam = Path(bam)
    usual = bam.with_name(bam.name + ".bai")
    alternative = bam.with_suffix(".bai")
    return str(alternative if not usual.is_file() and alternative.is_file() else usual)


def find_sample_bam(folder, sample, *, allow_empty=False):
    """Find one indexed BAM directly inside a selected input directory."""
    folder = Path(folder).expanduser().resolve()
    if not folder.is_dir():
        raise ValueError(f"Sample {sample}: BAM directory does not exist: {folder}")

    candidates = sorted(path for path in folder.glob("*.bam") if path.is_file())
    if not candidates and allow_empty:
        return None
    if len(candidates) != 1:
        names = ", ".join(path.name for path in candidates) or "none"
        raise ValueError(
            f"Sample {sample}: expected exactly one BAM in {folder}; found {names}. "
            "Select a directory with one original alignment or specify the BAM explicitly."
        )

    candidate = candidates[0]
    index = candidate.with_name(candidate.name + ".bai")
    alternative = candidate.with_suffix(".bai")
    if not index.is_file() and not alternative.is_file():
        raise ValueError(
            f"Sample {sample} has a BAM but no index: expected {index} "
            f"or {alternative}; index the BAM before running"
        )
    return str(candidate)


def resolve_sample_bams(samples):
    """Resolve sample-to-directory mappings; keep explicit BAM paths supported."""
    if not isinstance(samples, dict) or not samples:
        raise ValueError("samples must be a nonempty sample-to-directory or sample-to-BAM mapping")
    found = {}
    for sample, value in samples.items():
        sample = str(sample)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"Sample {sample}: specify a BAM directory or BAM path")
        path = Path(value).expanduser()
        if path.is_dir() or path.suffix != ".bam":
            found[sample] = find_sample_bam(path, sample)
        else:
            # Explicit paths are still checked by the workflow/tool as before.
            found[sample] = str(path)
    return found


def discover_srs_samples(input_root, exclude_samples=()):
    """Scan only immediate numeric patient folders under the SRS input root."""
    root = Path(input_root).expanduser().resolve()
    if not root.is_dir():
        raise ValueError(f"SRS input_root does not exist: {root}")

    exclude = {str(s) for s in exclude_samples}
    found = {}
    for folder in sorted(root.iterdir()):
        if not folder.is_dir() or folder.name in exclude:
            continue
        name = folder.name
        # Exclude non-patient folders, including RESULTS and HG002.
        if not name.isdecimal():
            continue
        candidate = find_sample_bam(folder, name, allow_empty=True)
        if candidate is not None:
            found[name] = candidate

    if not found:
        raise ValueError(
            f"No indexed BAM files found directly in patient folders under {root}. "
            "Check input_root or use an explicit samples mapping."
        )
    return found
