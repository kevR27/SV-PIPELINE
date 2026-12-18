"""Small reusable, explicit coordinate and table helpers for the read-only thesis workflow."""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
import sys
from pathlib import Path

MISSING = {"", ".", "NA", "N/A", "NONE", "NULL", "NAN", "NOT_AVAILABLE", "NOT_PROVIDED"}
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
CANONICAL = tuple([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"])
csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def known(x):
    return x is not None and str(x).strip().upper() not in MISSING


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def integer(x):
    v = num(x)
    return int(v) if v is not None and v.is_integer() else None


def chrom(x):
    s = str(x).strip()
    if not known(s):
        return "."
    s = re.sub(r"^chr", "", s, flags=re.I)
    return "chr" + ("M" if s.upper() in {"MT", "M"} else s.upper())


def tid(x):
    return str(x).split(".")[0] if known(x) else "."


def read_text(path):
    return gzip.open(path, "rt", encoding="utf-8-sig", newline="") if str(path).endswith(".gz") else open(path, encoding="utf-8-sig", newline="")


def tsv_rows(path):
    with read_text(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def write_tsv(path, fields, rows):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(p).endswith(".gz") else open
    with opener(p, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval=".")
        w.writeheader()
        for row in rows:
            w.writerow({k: "." if v is None or (isinstance(v, float) and not math.isfinite(v)) else v for k,v in row.items()})


def write_json(path, data):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def load_json(path):
    with open(path) as f:
        return json.load(f)


def fai_lengths(path):
    out = {}
    with read_text(path) as f:
        for line in f:
            a = line.split()
            if len(a) < 2:
                continue
            c = chrom(a[0])
            if c in CANONICAL:
                if c in out or int(a[1]) <= 0:
                    raise ValueError(f"Duplicate/invalid reference chromosome {c} in {path}")
                out[c] = int(a[1])
    if not out:
        raise ValueError("Reference FAI has no canonical hg38 chromosomes")
    return {c: out[c] for c in CANONICAL if c in out}


def attrs(s):
    out = {}
    for k,v in re.findall(r'([\w.\-]+)\s+"([^"]*)"', s):
        out.setdefault(k, []).append(v)
    return out


def first(attr, key, fallback="."):
    return attr.get(key, [fallback])[0]


def overlap(a,b,c,d):
    return max(0, min(b,d) - max(a,c))


def union_intervals(items):
    result=[]
    for a,b in sorted(items):
        if b <= a:
            continue
        if result and a <= result[-1][1]:
            result[-1]=(result[-1][0],max(result[-1][1],b))
        else:
            result.append((a,b))
    return result


def overlap_sum(start,end,intervals):
    return sum(overlap(start,end,a,b) for a,b in union_intervals(intervals))


def unique_value(values):
    actual = sorted({str(v) for v in values if known(v)})
    return actual[0] if len(actual)==1 else "MULTIPLE_REPORTED_VALUES" if actual else "."


def split_info(s):
    return dict((x.split("=",1)[0], x.split("=",1)[-1] if "=" in x else "1") for x in s.split(";") if x not in {"","."})


def read_vcf(path, sample=None, sm_alias=None, strict_single=True):
    """Streaming text VCF, preserving literal INFO/END and FORMAT without rewriting input."""
    with read_text(path) as f:
        samples = None
        index = None
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\r\n").split("\t")[9:]
                desired = sm_alias or sample
                if sm_alias:
                    if desired not in samples:
                        raise ValueError(f"Configured VCF sample {desired!r} absent in {path}")
                    index = samples.index(desired)
                elif desired in samples:
                    index = samples.index(desired)
                elif len(samples)==1:
                    index=0
                elif strict_single:
                    raise ValueError(f"Cannot select patient in {path}; set vcf_sample_names")
                continue
            if line.startswith("#") or not line.strip():
                continue
            if samples is None:
                raise ValueError(f"Missing #CHROM header in {path}")
            a = line.rstrip("\r\n").split("\t")
            if len(a)<8:
                raise ValueError(f"Malformed VCF record in {path}")
            fmt = {}
            if index is not None and len(a)>9+index:
                fmt = dict(zip(a[8].split(":"),a[9+index].split(":")))
            yield a, fmt
        if samples is None:
            raise ValueError(f"Missing #CHROM header in {path}")


def gt_alleles(s):
    try:
        values = tuple(int(x) for x in re.split(r"[/|]", str(s)))
        return values if all(x>=0 for x in values) else ()
    except ValueError:
        return ()


def tokens(s):
    return {x.strip() for x in re.split(r"[;,|]", str(s)) if known(x.strip())}


def key(c,p,ref,alt):
    return chrom(c), int(p), str(ref).upper(), str(alt).upper()


def canonical_type(info, alt):
    t = str(info.get("SVTYPE", ".")).upper().split(":")[0]
    if t in {"TRA", "CTX", "BND"} or "[" in alt or "]" in alt:
        return "BND"
    if not known(t) and alt.startswith("<") and alt.endswith(">"):
        t=alt[1:-1].upper().split(":")[0]
    if t in {"DEL","DUP","INV","INS","CNV"}:
        return t
    return t if known(t) else "OTHER"


def select_intersecting(genes, c, a, b, scope="LOCUS"):
    for g in genes.get(c, ()):
        if overlap(a,b,int(g[f"{scope}_START0"]),int(g[f"{scope}_END0"])):
            yield g
