"""Add sourced gene-level clinical management context, never a variant actionability verdict."""
import csv
import re
from collections import defaultdict
from pathlib import Path

from mt_genes import mt_genes, normalize_chrom
from sv_evidence_common import gene_symbols

DEFAULT_RESOURCE = Path(__file__).resolve().parents[1] / "reference" / "actionable_genes.tsv"
GROUPS = {"Optic atrophy management", "ACMG SF (optic atrophy relevant)"}
COLUMNS = ["ACTION_GROUP", "ACTION_GENES", "ACTION_STATUS", "ACTION_DETAILS",
           "ACTION_SOURCE", "ACTION_LIST_VERSION"]


def load_action_genes(path):
    required = {"GENE", "GROUP", "CONDITION", "INHERITANCE", "MANAGEMENT", "LIMIT", "SOURCE", "VERSION"}
    entries = defaultdict(list)
    seen = set()
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Action gene resource is missing required columns: " + str(path))
        for line, row in enumerate(reader, 2):
            if any(not str(row.get(key) or "").strip() for key in required):
                raise ValueError(f"Incomplete action gene resource on line {line}")
            row = {key: row[key].strip() for key in required}
            gene = row["GENE"]
            if gene_symbols(gene) != [gene] or row["GROUP"] not in GROUPS:
                raise ValueError(f"Invalid gene or group in action gene resource on line {line}")
            key = gene, row["GROUP"], row["CONDITION"], row["INHERITANCE"]
            if key in seen:
                raise ValueError(f"Repeated action gene resource entry: {key}")
            seen.add(key)
            entries[gene].append(row)
    if not entries:
        raise ValueError("Action gene resource is empty: " + str(path))
    return entries


def associated_genes(row, mitochondrial_genes):
    """Use the named association, or reference BED overlap for gene-less mtDNA calls."""
    genes = set(gene_symbols(row.get("GENE"))) - {"UNKNOWN"}
    if genes:
        return genes, "Gene association"
    if row.get("SOURCE") != "MTDNA" or normalize_chrom(row.get("CHROM")) != "chrM":
        return set(), "Gene unavailable"
    ref = str(row.get("REF", "."))
    try:
        start = int(row.get("START", ".")) - 1
    except (ValueError, TypeError):
        return set(), "mtDNA coordinates unavailable"
    if start < 0 or not re.fullmatch("[ACGTNacgtn]+", ref):
        return set(), "mtDNA coordinates unavailable"
    # Native mtDNA small-call POS is 1-based; the gene BED is half-open.
    # This is location context only, including the VCF anchor for indels.
    end = start + len(ref)
    genes = {gene for left, right, gene in mitochondrial_genes if start < right and end > left}
    return genes, "mtDNA reference overlap" if genes else "mtDNA gene overlap unavailable"


def add_action_genes(rows, resource, gene_bed):
    entries = load_action_genes(resource)
    mitochondrial_genes = mt_genes(gene_bed)
    versions = "; ".join(sorted({entry["VERSION"] for items in entries.values() for entry in items}))
    for row in rows:
        genes, basis = associated_genes(row, mitochondrial_genes)
        matches = [entry for gene in sorted(genes) for entry in entries.get(gene, [])]
        row.update(dict.fromkeys(COLUMNS, "."))
        row["ACTION_LIST_VERSION"] = versions
        if not matches:
            row["ACTION_GROUP"] = "Not listed" if genes else "Gene unavailable"
            row["ACTION_STATUS"] = "Not listed is not a negative finding" if genes else basis
            continue
        row["ACTION_GROUP"] = "; ".join(sorted({entry["GROUP"] for entry in matches}))
        row["ACTION_GENES"] = "; ".join(sorted({entry["GENE"] for entry in matches}))
        row["ACTION_STATUS"] = basis + "; variant not assessed for actionability"
        row["ACTION_DETAILS"] = " | ".join(
            f"{entry['GENE']} [{entry['GROUP']}]: {entry['CONDITION']} ({entry['INHERITANCE']}); "
            f"{entry['MANAGEMENT']}; {entry['LIMIT']}" for entry in matches)
        row["ACTION_SOURCE"] = " | ".join(dict.fromkeys(
            f"{entry['GENE']} [{entry['GROUP']}]: {entry['SOURCE']}" for entry in matches))
