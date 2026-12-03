#!/usr/bin/env python3
"""Report coding/splice small variants in genes that also contain candidate SVs.

This is a secondary recessive-gene review layer. It does not classify variants
or infer inheritance without appropriate evidence.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from pathlib import Path

import pandas as pd


KEEP_IMPACT = {"HIGH", "MODERATE"}
KEEP_CONSEQUENCE = {"splice_acceptor_variant", "splice_donor_variant"}


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r", encoding="utf-8")


def genotype_quality(data, min_gq=20, min_dp=10):
    """Assess reported small-variant genotype metrics; missing is not PASS."""
    values = []
    for field, threshold in (("GQ", min_gq), ("DP", min_dp)):
        raw = data.get(field, ".")
        if raw in ("", ".", None):
            values.append("UNAVAILABLE")
            continue
        try:
            n = float(raw)
        except (ValueError, TypeError):
            return "INVALID_GENOTYPE_QUALITY"
        if not math.isfinite(n) or n < 0:
            return "INVALID_GENOTYPE_QUALITY"
        if n < threshold:
            return "LOW_" + field
        values.append("PASS")
    return "QC_PASS" if all(v == "PASS" for v in values) else "QC_INCOMPLETE"


def read_phase(path: str, requested=None, evidence=None, quality=None, min_gq=20, min_dp=10):
    phase = {}
    by_position = {}
    with open_text(path) as handle:
        sample_index = None
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                fields = line.rstrip().split("\t")
                if len(fields) > 10:
                    raise ValueError("SNV–SV pairing requires a single-patient VCF")
                sample_index = 9 if len(fields) > 9 else None
                continue
            if line.startswith("#") or sample_index is None:
                continue

            fields = line.rstrip().split("\t")
            chrom = fields[0].removeprefix("chr")
            pos = int(fields[1])
            alts = fields[4].split(",")
            fmt = fields[8].split(":")
            values = fields[sample_index].split(":")
            data = dict(zip(fmt, values))
            gt = data.get("GT", ".")
            ps = data.get("PS", ".")
            phased = "YES" if "|" in gt and ps not in {"", "."} else "NO"
            if len(alts) != 1:
                phased = "NO"  # Do not assign the ALT=1 haplotype to every ALT.

            for alt_index, alt in enumerate(alts, start=1):
                if requested is not None and (chrom, pos, alt) not in requested:
                    continue
                key = (chrom, pos, alt)
                phase[key] = (gt, ps, phased)
                if evidence is not None:
                    alleles = re.split(r"[/|]", gt)
                    if fields[6] not in {"PASS", "."}:
                        status = "FAILED_FILTER"
                    elif not alleles or any(a == "." for a in alleles):
                        status = "MISSING_GENOTYPE"
                    elif str(alt_index) not in alleles:
                        status = "ALT_NOT_IN_GENOTYPE"
                    elif fields[6] == ".":
                        status = "FILTER_NOT_REPORTED"
                    else:
                        status = "CALLED_ALT_PASS"
                    qc = genotype_quality(data, min_gq, min_dp)
                    if status == "CALLED_ALT_PASS" and qc not in {"QC_PASS", "QC_INCOMPLETE"}:
                        status = "GENOTYPE_QC_FAILED"
                    evidence[key] = (fields[6], status)
                if quality is not None:
                    quality[key] = (data.get("GQ", "."), data.get("DP", "."), genotype_quality(data, min_gq, min_dp))
            if len(alts) == 1 and (requested is None or (chrom, pos, alts[0]) in requested):
                by_position[(chrom, pos)] = (gt, ps, phased)
    return phase, by_position


def alt_haplotype(gt: str) -> str:
    if "|" not in gt:
        return "."
    alleles = gt.split("|")
    if alleles == ["1", "0"]:
        return "H1"
    if alleles == ["0", "1"]:
        return "H2"
    return "."


def pair_phase_relation(small_var, sv_row):
    """H1/H2 labels can be compared only on the same chromosome and phase set."""
    small_chrom = str(small_var.get("CHROM", ".")).removeprefix("chr")
    sv_chrom = str(sv_row.get("CHROM", ".")).removeprefix("chr")
    small_ps, sv_ps = str(small_var.get("SMALL_PS", ".")), str(sv_row.get("LONGPHASE_PS", "."))
    h_small = alt_haplotype(str(small_var.get("SMALL_GT", ".")))
    h_sv = alt_haplotype(str(sv_row.get("LONGPHASE_GT", ".")))
    if (small_chrom not in {"", ".", "nan"} and small_chrom == sv_chrom
        and small_var.get("SMALL_PHASED") == "YES"
        and str(sv_row.get("LONGPHASE_PHASED", "")).upper() == "YES"
        and small_ps not in {"", ".", "nan"} and small_ps == sv_ps
        and h_small != "." and h_sv != "."):
        return "CIS" if h_small == h_sv else "TRANS"
    return "UNRESOLVED"


def read_vep(path: str, genes=None) -> pd.DataFrame:
    header = None
    rows = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#Uploaded_variation"):
                header = line[1:].rstrip().split("\t")
                continue
            if line.startswith("#") or header is None:
                continue
            row = dict(zip(header, line.rstrip().split("\t")))
            if genes is not None:
                extra = parse_extra(row.get("Extra", ""))
                gene = row.get("SYMBOL") or extra.get("SYMBOL", ".")
                impact = (row.get("IMPACT") or extra.get("IMPACT", ".")).upper()
                if gene not in genes or (impact not in KEEP_IMPACT and not (set(row.get("Consequence", "").split(",")) & KEEP_CONSEQUENCE)):
                    continue
            rows.append(row)
    if header is None:
        raise ValueError("VEP table has no #Uploaded_variation header")
    return pd.DataFrame(rows)


def parse_extra(value: str) -> dict[str, str]:
    result = {}
    for item in str(value or "").split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            result[key] = val
    return result


def parse_uploaded_variant(value: str):
    match = re.match(r"^(?:chr)?([^_]+)_(\d+)_([^/]+)/(.+)$", str(value))
    if not match:
        return None
    chrom, pos, _ref, alt = match.groups()
    return chrom, int(pos), alt


def vep_variant_key(row):
    """Use VEP's allele number to select one ALT from an uploaded VCF record."""
    parsed = parse_uploaded_variant(row.get("Uploaded_variation", "."))
    if parsed is None:
        return None
    chrom, pos, alt = parsed
    if "," in alt:
        extra = parse_extra(row.get("Extra", ""))
        try:
            allele_number = int(row.get("ALLELE_NUM") or extra.get("ALLELE_NUM", "0"))
            if allele_number < 1:
                return None
            alt = alt.split(",")[allele_number - 1]
        except (ValueError, IndexError):
            return None
    return chrom, pos, alt


def parse_location(value: str):
    text = str(value).split("-")[0]
    chrom, pos = text.split(":", 1)
    return chrom.removeprefix("chr"), int(pos)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--vep", required=True)
    parser.add_argument("--phased-vcf", required=True)
    parser.add_argument("--sv-candidates", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-gq", type=float, default=20)
    parser.add_argument("--min-dp", type=float, default=10)
    args = parser.parse_args()

    sv = pd.read_csv(args.sv_candidates, sep="\t", dtype=str, low_memory=False)
    genes = set(sv["GENE"].dropna().astype(str))
    # Stream the full VEP master, storing only this existing focused view.
    # Noncoding variants remain in the source VCF/VEP and the Atlas master.
    vep = read_vep(args.vep, genes)
    requested = set()
    for _, row in vep.iterrows():
        parsed = vep_variant_key(row)
        if parsed:
            requested.add(parsed)
        else:
            try:
                chrom, pos = parse_location(row.get("Location", "."))
                requested.add((chrom, pos, str(row.get("Allele", "."))))
            except (ValueError, TypeError):
                pass
    small_evidence = {}
    small_quality = {}
    phase, _ = read_phase(args.phased_vcf, requested, small_evidence, small_quality, args.min_gq, args.min_dp)

    output_columns = [
        "GENE", "SMALL_VARIANT", "CHROM", "POS", "ALT", "CONSEQUENCE",
        "IMPACT", "CLINVAR_OR_EXISTING_ID", "SMALL_GT", "SMALL_PS",
        "SMALL_FILTER", "SMALL_CALL_STATUS", "SMALL_GQ", "SMALL_DP", "SMALL_QC_STATUS",
        "SMALL_PHASED", "SMALL_ALT_HAPLOTYPE", "SV_ID", "SVTYPE",
        "SV_GENE_EFFECT", "SV_POPULATION_STATUS", "SV_CALL_SUPPORT",
        "GENE_INHERITANCE_CLASS", "GENE_MOI_SET",
        "INHERITANCE_MECHANISM_CLASS",
        "SV_GT", "SV_PS", "SV_ALT_HAPLOTYPE", "PHASE_RELATION",
        "RECESSIVE_PAIR_STATUS", "INTERPRETATION",
    ]

    if vep.empty:
        Path(args.output).parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(columns=output_columns).to_csv(args.output, sep="\t", index=False)
        return

    small_rows = []
    for _, row in vep.iterrows():
        extra = parse_extra(row.get("Extra", ""))
        gene = str(row.get("SYMBOL") or extra.get("SYMBOL", "."))
        if gene not in genes:
            continue

        consequence = str(row.get("Consequence", "."))
        impact = str(row.get("IMPACT") or extra.get("IMPACT", ".")).upper()
        consequences = set(consequence.split(","))
        if impact not in KEEP_IMPACT and not (consequences & KEEP_CONSEQUENCE):
            continue

        uploaded = vep_variant_key(row)
        if uploaded:
            chrom, pos, uploaded_alt = uploaded
            alt = uploaded_alt
        else:
            try:
                chrom, pos = parse_location(row.get("Location", "."))
            except Exception:
                continue
            alt = str(row.get("Allele", "."))
        # Position alone can match a different allele. Leave unmatched alleles
        # unresolved rather than borrowing that allele's phase.
        key = (chrom, pos, alt)
        gt, ps, phased = phase.get(key, (".", ".", "NO"))
        small_filter, call_status = small_evidence.get(key, (".", "NO_EXACT_VCF_MATCH"))
        gq, dp, qc_status = small_quality.get(key, (".", ".", "QC_INCOMPLETE"))
        if call_status != "CALLED_ALT_PASS":
            phased = "NO"  # Failed/unknown calls cannot support a cis/trans claim.
        if gt not in {"0|1", "1|0", "0/1", "1/0", "1|1", "1/1"} or "," in alt:
            phased = "NO"  # allele-specific multiallelic phase needs separate review.
        small_rows.append({
            "GENE": gene,
            "SMALL_VARIANT": row.get("Uploaded_variation", "."),
            "CHROM": chrom,
            "POS": pos,
            "ALT": alt,
            "CONSEQUENCE": consequence,
            "IMPACT": impact,
            "CLINVAR_OR_EXISTING_ID": row.get("Existing_variation", "."),
            "SMALL_GT": gt,
            "SMALL_FILTER": small_filter,
            "SMALL_CALL_STATUS": call_status,
            "SMALL_GQ": gq, "SMALL_DP": dp, "SMALL_QC_STATUS": qc_status,
            "SMALL_PS": ps,
            "SMALL_PHASED": phased,
            "SMALL_ALT_HAPLOTYPE": alt_haplotype(gt) if phased == "YES" else ".",
        })

    small = pd.DataFrame(small_rows)
    if not small.empty:
        impact_rank = {"HIGH": 2, "MODERATE": 1}
        small["_IMPACT_RANK"] = small["IMPACT"].map(impact_rank).fillna(0)

        collapsed = []
        group_cols = ["GENE", "SMALL_VARIANT", "CHROM", "POS", "ALT"]
        for _, group in small.groupby(group_cols, sort=False):
            lead = group.sort_values("_IMPACT_RANK", ascending=False).iloc[0].copy()
            lead["CONSEQUENCE"] = ",".join(
                sorted({
                    consequence
                    for value in group["CONSEQUENCE"].astype(str)
                    for consequence in value.split(",")
                    if consequence and consequence != "."
                })
            ) or "."
            lead["IMPACT"] = group.sort_values("_IMPACT_RANK", ascending=False).iloc[0]["IMPACT"]
            lead["CLINVAR_OR_EXISTING_ID"] = ";".join(
                sorted({
                    item
                    for value in group["CLINVAR_OR_EXISTING_ID"].astype(str)
                    for item in value.split(",")
                    if item not in {"", ".", "-", "nan", "None"}
                })
            ) or "."
            collapsed.append(lead.drop(labels=["_IMPACT_RANK"]))

        small = pd.DataFrame(collapsed)

    output_rows = []

    for _, small_var in small.iterrows():
        for _, sv_row in sv[sv["GENE"].eq(small_var["GENE"])].iterrows():
            sv_gt = str(sv_row.get("LONGPHASE_GT", "."))
            sv_ps = str(sv_row.get("LONGPHASE_PS", "."))
            sv_haplotype = alt_haplotype(sv_gt)

            relation = pair_phase_relation(small_var, sv_row)

            inheritance_class = str(
                sv_row.get("GENE_INHERITANCE_CLASS", "UNKNOWN")
            ).upper()
            moi_set = str(sv_row.get("GENE_MOI_SET", ".")).upper()
            mechanism_class = str(
                sv_row.get("INHERITANCE_MECHANISM_CLASS", "UNRESOLVED")
            )

            is_recessive = (
                inheritance_class == "AUTOSOMAL_RECESSIVE"
                or "AR" in {
                    token.strip()
                    for token in moi_set.split(";")
                    if token.strip()
                }
            )

            if small_var["SMALL_CALL_STATUS"] != "CALLED_ALT_PASS":
                recessive_status = "SMALL_VARIANT_REQUIRES_REVIEW"
            elif is_recessive and relation == "TRANS":
                recessive_status = "AR_TRANS_SNV_SV_CANDIDATE"
            elif is_recessive and relation == "CIS":
                recessive_status = "AR_CIS_NOT_BIALLELIC_BY_PHASE"
            elif is_recessive:
                recessive_status = "AR_SECOND_ALLELE_CANDIDATE_PHASE_UNRESOLVED"
            else:
                recessive_status = "NOT_AR_PAIRING_MODEL"

            output_rows.append({
                **small_var.to_dict(),
                "SV_ID": sv_row["SV_ID"],
                "SVTYPE": sv_row["SVTYPE"],
                "SV_GENE_EFFECT": sv_row["SV_GENE_EFFECT"],
                "SV_POPULATION_STATUS": sv_row["POPULATION_STATUS"],
                "SV_CALL_SUPPORT": sv_row["CALL_SUPPORT"],
                "GENE_INHERITANCE_CLASS": inheritance_class,
                "GENE_MOI_SET": moi_set,
                "INHERITANCE_MECHANISM_CLASS": mechanism_class,
                "SV_GT": sv_gt,
                "SV_PS": sv_ps,
                "SV_ALT_HAPLOTYPE": sv_haplotype,
                "PHASE_RELATION": relation,
                "RECESSIVE_PAIR_STATUS": recessive_status,
                "INTERPRETATION": (
                    "Same-gene small variant and SV; check SMALL_CALL_STATUS. "
                    "A failed, missing or unconfirmed small-variant call cannot "
                    "support a second-hit label. Missing GQ/DP remains provisional; inspect SMALL_QC_STATUS. An AR trans-pair label is "
                    "reported only when both variants are phased in the same "
                    "phase set on opposite haplotypes. Cis is not biallelic; "
                    "unresolved phase does not imply cis or trans."
                ),
            })

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(output_rows, columns=output_columns).to_csv(output, sep="\t", index=False)
    print(f"[OK] snv_sv_pairs={len(output_rows)} output={output}")


if __name__ == "__main__":
    main()
