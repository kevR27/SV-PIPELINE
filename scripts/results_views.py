"""Read the authoritative results without inventing a gene or global event rank."""
import csv
import gzip
import sys
from pathlib import Path

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}
GROUPS = {"ACMG_CLASSIFIED_CNV": 0, "OTHER_SV": 1}

def read_results(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"SOURCE", "SV_ID", "GENE", "SV_RANK_CATEGORY", "SV_RANK"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Expected the authoritative sample results table")
        return list(reader), list(reader.fieldnames)

def event_order(row):
    return GROUPS[row["SV_RANK_CATEGORY"]], int(row["SV_RANK"]), row["SV_ID"], row["GENE"]

def sv_gene_rows(rows):
    """One row per master SV–gene pair; retain the explicit no-gene rows."""
    pairs = {}
    for original in rows:
        if original["SOURCE"] != "SV":
            continue
        row = {k: v for k, v in original.items() if not k.startswith("GENOMISER_")}
        key = row["SV_ID"], row["GENE"]
        if not key[0] or key[0] in MISSING:
            raise ValueError("Master SV has no ID")
        event_order(row)
        if key in pairs and pairs[key] != row:
            raise ValueError("Conflicting evidence for SV–gene pair: " + str(key))
        pairs[key] = row
    return sorted(pairs.values(), key=event_order)

def event_rows(rows):
    """One row per original master ID; select only agreed event-level fields."""
    fields = ("SV_ID", "SVTYPE", "CHROM", "START", "END", "CHR2", "POS2", "SVLEN",
              "REF", "ALT", "SV_RANK_CATEGORY", "SV_RANK", "SV_RANK_TIE_COUNT", "ACMG_CLASS",
              "FILTER", "QUAL", "POPULATION_AF", "AF_STATUS", "CALLER_COUNT",
              "SV_SIZE_BP")
    events = {}
    conflicts = set()
    for row in sv_gene_rows(rows):
        ident = row["SV_ID"]
        event = {field: row.get(field, ".") for field in fields}
        if ident in events:
            for field in fields:
                old, new = events[ident][field], event[field]
                if (ident, field) in conflicts:
                    continue
                if old in MISSING:
                    events[ident][field] = new
                elif new not in MISSING and old != new:
                    if field in {"SV_ID","SVTYPE","CHROM","START","END","CHR2","POS2","SVLEN","REF","ALT","SV_RANK_CATEGORY","SV_RANK","SV_RANK_TIE_COUNT","ACMG_CLASS"}:
                        raise ValueError(f"Conflicting event-level field {field} for {ident}")
                    events[ident][field] = "."
                    conflicts.add((ident, field))
        else:
            events[ident] = event
    return list(events.values())

def write_sv_view(path, output):
    rows, fields = read_results(path)
    pairs = sv_gene_rows(rows)
    # Verify event geometry and order before any plotting.
    event_rows(rows)
    columns = [field for field in fields if not field.startswith("GENOMISER_")]
    if "GENES" in columns:
        for row in pairs:
            row["GENES"] = row["GENE"]
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(output).endswith(".gz") else open
    with opener(output, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(pairs)
    return output
