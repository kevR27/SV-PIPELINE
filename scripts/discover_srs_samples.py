"""Resolve one original alignment BAM per sample for SRS and LRS."""
from pathlib import Path
import re


SRS_PATIENT_ID = re.compile(r"[0-9]+(?:-[0-9]+)*\Z")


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


def expected_bam_sm(config, sample):
    aliases = config.get("bam_sample_names") or {}
    if not isinstance(aliases, dict):
        raise ValueError("bam_sample_names must be a mapping of sample IDs to BAM SM aliases")
    value = {str(key): name for key, name in aliases.items()}.get(str(sample), sample)
    if not isinstance(value, (str, int)) or not str(value).strip():
        raise ValueError(f"Sample {sample}: invalid BAM SM alias")
    return str(value)


def unique_bam_paths(found):
    seen = {}
    for sample, bam in found.items():
        path = Path(bam).resolve()
        if path in seen:
            raise ValueError(f"Samples {seen[path]} and {sample} refer to the same BAM: {path}")
        seen[path] = sample
    return found


def resolve_sample_bams(samples):
    """Resolve sample-to-directory mappings; keep explicit BAM paths supported."""
    if not isinstance(samples, dict) or not samples:
        raise ValueError("samples must be a nonempty sample-to-directory or sample-to-BAM mapping")
    found = {}
    for sample, value in samples.items():
        sample = str(sample)
        if sample in found or sample in {"", ".", ".."} or "/" in sample or "\\" in sample:
            raise ValueError(f"Invalid or duplicate sample ID: {sample}")
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"Sample {sample}: specify a BAM directory or BAM path")
        path = Path(value).expanduser()
        if path.is_dir() or path.suffix != ".bam":
            found[sample] = find_sample_bam(path, sample)
        else:
            # Explicit paths are still checked by the workflow/tool as before.
            found[sample] = str(path)
    return unique_bam_paths(found)


def discover_srs_samples(input_root, exclude_samples=(), sample_ids=None):
    """Scan immediate numeric or numeric-hyphenated patient folders."""
    root = Path(input_root).expanduser().resolve()
    if not root.is_dir():
        raise ValueError(f"SRS input_root does not exist: {root}")

    exclude = {str(s) for s in exclude_samples}
    if sample_ids is not None and (not isinstance(sample_ids, list) or not sample_ids):
        raise ValueError("sample_ids must be a nonempty YAML list or null")
    selected = None if sample_ids is None else {str(s) for s in sample_ids}
    if selected is not None and (selected & exclude or any(not SRS_PATIENT_ID.fullmatch(s) for s in selected)):
        raise ValueError("sample_ids must contain non-excluded numeric or numeric-hyphenated patient IDs")
    found = {}
    for folder in sorted(root.iterdir()):
        if not folder.is_dir() or folder.name in exclude:
            continue
        name = folder.name
        # Exclude non-patient folders, including RESULTS and HG002.
        if not SRS_PATIENT_ID.fullmatch(name) or (selected is not None and name not in selected):
            continue
        candidate = find_sample_bam(folder, name, allow_empty=selected is None)
        if candidate is not None:
            found[name] = candidate

    if selected is not None and selected != set(found):
        raise ValueError("Missing selected sample directories: " + ", ".join(sorted(selected - set(found))))
    if not found:
        raise ValueError(
            f"No indexed BAM files found directly in patient folders under {root}. "
            "Check input_root or use an explicit samples mapping."
        )
    return unique_bam_paths(found)
