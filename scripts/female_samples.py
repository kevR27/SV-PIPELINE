"""Choose female samples from the private clinical table or an explicit list."""
import csv
from pathlib import Path
import re


def sample_sexes(config, samples):
    samples = [str(sample) for sample in samples]
    manual = config.get("female_samples") or []
    if not isinstance(manual, list):
        raise ValueError("female_samples must be a list of confirmed female sample IDs")
    female = {str(sample) for sample in manual}
    sex = {}
    path = config.get("patient_profiles_tsv")
    if path and Path(path).is_file():
        with open(path, encoding="utf-8-sig", newline="") as file:
            reader = csv.DictReader(file, delimiter="\t")
            if "sample_id" not in (reader.fieldnames or []):
                raise ValueError("Patient table needs sample_id")
            for row in reader:
                sample = row["sample_id"].strip()
                value = (row.get("sex") or "").strip().upper()
                if value in {"", ".", "NA", "N/A", "NONE", "NULL", "UNKNOWN", "UNKNOWN_SEX", "NAN", "NOT_AVAILABLE"}:
                    value = "UNKNOWN_SEX"
                if value not in {"MALE", "FEMALE", "UNKNOWN_SEX"}:
                    raise ValueError("Invalid sex entry for " + sample)
                if sample not in samples:
                    continue
                if sample in sex and sex[sample] != value:
                    raise ValueError("Conflicting sex entries for " + sample)
                sex[sample] = value
    for sample, value in sex.items():
        if value == "FEMALE":
            female.add(sample)
        elif value == "MALE" and sample in female:
            raise ValueError("female_samples conflicts with patient sex for " + sample)
    return {sample: "FEMALE" if sample in female else sex.get(sample, "UNKNOWN_SEX")
            for sample in samples}


def female_samples(config, samples):
    return [sample for sample, sex in sample_sexes(config, samples).items() if sex == "FEMALE"]


def sample_pattern(samples):
    """Match only selected IDs; an empty selection matches nothing."""
    return "(?:" + "|".join(re.escape(s) for s in samples) + ")" if samples else "(?!)"
