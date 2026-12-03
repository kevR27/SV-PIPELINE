"""Annotate mtDNA genes without a separate rank."""
MISSING = {"", ".", "NA", "N/A", "NONE", "NAN", "NULL"}

MTDNA_PROTEIN_GENES = {
    "MT-ATP6", "MT-ATP8", "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB",
    "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
}
MTDNA_RRNA_GENES = {"MT-RNR1", "MT-RNR2"}


def normalize_chrom(value) -> str:
    text = str(value or "").strip()
    if text.upper() in MISSING:
        return "."
    if text in {"MT", "M", "chrMT"}:
        return "chrM"
    return text if text.startswith("chr") else "chr" + text


def mt_gene_class(gene: str) -> str:
    gene = gene.upper()
    if gene in MTDNA_PROTEIN_GENES:
        return "MTDNA_PROTEIN_CODING"
    if gene in MTDNA_RRNA_GENES:
        return "MTDNA_RRNA"
    if gene.startswith("MT-T"):
        return "MTDNA_TRNA"
    return "MTDNA_OTHER_GENE"


def mt_gene_function(gene: str) -> str:
    """Broad biological role for genes physically encoded by mtDNA."""
    gene = gene.upper()
    if gene in {"MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6"}:
        return "OXPHOS_COMPLEX_I"
    if gene == "MT-CYB":
        return "OXPHOS_COMPLEX_III"
    if gene in {"MT-CO1", "MT-CO2", "MT-CO3"}:
        return "OXPHOS_COMPLEX_IV"
    if gene in {"MT-ATP6", "MT-ATP8"}:
        return "OXPHOS_COMPLEX_V"
    if gene in MTDNA_RRNA_GENES:
        return "MITOCHONDRIAL_TRANSLATION_RRNA"
    if gene.startswith("MT-T"):
        return "MITOCHONDRIAL_TRANSLATION_TRNA"
    return "MTDNA_OTHER_FUNCTION"



def position(row, key):
    try:
        return int(row.get(key, "."))
    except (ValueError, TypeError):
        return None


def mt_genes(gene_bed):
    """BED coordinates are zero-based, end-exclusive."""
    genes = []
    with open(gene_bed, encoding="utf-8") as file:
        for line in file:
            if line.startswith("#") or not line.strip():
                continue
            chrom, start, end, gene = line.rstrip("\n").split("\t")[:4]
            if normalize_chrom(chrom) == "chrM" and gene.upper().startswith("MT-"):
                genes.append((int(start), int(end), gene.upper()))
    return sorted(set(genes))


def mt_relationship(row, gene_start, gene_end):
    """Conservative linear-coordinate annotation; not a circular-genome caller."""
    chrom = normalize_chrom(row.get("CHROM"))
    remote = normalize_chrom(row.get("CHR2"))
    start = position(row, "START")
    end = position(row, "END")
    pos2 = position(row, "POS2")
    kind = row.get("SVTYPE", "")
    if kind in {"BND", "TRA"}:
        # Never use a remote coordinate on a different chromosome.
        points = []
        if chrom == "chrM" and start is not None:
            points.append(start - 1)
        if remote == "chrM" and pos2 is not None:
            points.append(pos2 - 1)
        if any(gene_start <= p < gene_end for p in points):
            return "BREAKPOINT_WITHIN_TRANSCRIPT"
        return None
    if chrom != "chrM" or start is None:
        return None
    left = start - 1
    if kind == "INS":
        return "INSERTION_WITHIN_TRANSCRIPT" if gene_start <= left < gene_end else None
    if end is None or end < start:
        return None
    if kind == "INV":
        if any(gene_start <= p < gene_end for p in (left, end - 1)):
            return "BREAKPOINT_WITHIN_TRANSCRIPT"
        return "INVERSION_SPANS_INTACT_GENE" if left <= gene_start and end >= gene_end else None
    if kind in {"DEL", "DUP", "CNV"} and left < gene_end and end > gene_start:
        if left <= gene_start and end >= gene_end:
            return "WHOLE_GENE_DOSAGE_CONTEXT"
        return "PARTIAL_GENE_OVERLAP"
    return None


def add_mt_genes(rows, gene_bed, panel):
    """Keep existing rows and supplement missing mtDNA gene overlaps."""
    with open(panel, encoding="utf-8") as file:
        panel_genes = {line.strip().split("\t")[0].split(",")[0].upper()
                       for line in file if line.strip() and not line.startswith("#")}
    genes = mt_genes(gene_bed)
    existing = {(row["SV_ID"], row["GENE"]) for row in rows}
    events = {}
    for row in rows:
        events.setdefault(row["SV_ID"], []).append(row)
        gene = row["GENE"]
        if gene.startswith("MT-") and (
                normalize_chrom(row.get("CHROM")) == "chrM"
                or normalize_chrom(row.get("CHR2")) == "chrM"):
            row["MTDNA_GENE_CLASS"] = mt_gene_class(gene)
            row["MTDNA_FUNCTION"] = mt_gene_function(gene)
            row["MITOCARTA_ENCODING"] = "MTDNA_ENCODED_GENE"
    for sv_id, event_rows in events.items():
        event = event_rows[0]
        # Only copy agreed variant-level evidence. A gene-specific field must
        # never be inherited from a different gene in the same event.
        event_fields = (
            "SOURCE", "SV_ID", "SVTYPE", "CHROM", "START", "END", "CHR2",
            "POS2", "SVLEN", "REF", "ALT", "FILTER", "QUAL", "CALLERS",
            "CALLER_COUNT", "SUPP", "SUPP_VEC", "CALLER_SUPPORT_CLASS",
            "CALLER_READ_SUPPORT", "CALLER_EVIDENCE_FLAGS", "CALLER_EVIDENCE_MATCH",
            "EVENT_MAX_CALLER_READ_SUPPORT", "EVENT_TECHNICAL_REVIEW",
            "NEEDLR_AF", "NEEDLR_STATUS", "NEEDLR_AF_VALUE_STATUS",
            "NEEDLR_AF_SOURCE_FIELD", "NEEDLR_MATCH_SCOPE", "NEEDLR_SOURCE_ID",
            "NEEDLR_MATCH_DISTANCE", "GNOMAD_SV_AF", "GNOMAD_SV_EXACT_MATCH",
            "GNOMAD_SV_FILTER", "SV_RANK_CATEGORY", "SV_RANK", "SV_RANK_TIE_COUNT", "PRIORITY_GENES",
            "ACMG_CLASS", "ACMG_STATUS", "EXOMISER_HPO_QUERY_SCOPE", "ACMG_CNV_CLASS", "ACMG_CNV_SCORE",
            "ANNOTSV_ACMG_CLASS_RAW", "ANNOTSV_RANKING_SCORE", "ANNOTSV_RANKING_CRITERIA",
            "ANNOTSV_CLASSIFICATION_SOURCE", "ANNOTSV_CLASSIFICATION_CONFLICT",
        )
        shared, conflicts = {}, []
        for key in event_fields:
            values = {str(r[key]).strip() for r in event_rows if key in r
                      and str(r[key]).strip().upper() not in MISSING}
            if len(values) == 1:
                shared[key] = next(iter(values))
            elif len(values) > 1:
                conflicts.append(key)
        for start, end, gene in genes:
            if (sv_id, gene) in existing:
                continue
            relationship = mt_relationship(event, start, end)
            if relationship is None:
                continue
            # Copy event identity and rank, never another gene's phenotype,
            # disease association, mechanism or gene-level evidence.
            row = dict(shared)
            if conflicts:
                row["EVIDENCE_WARNINGS"] = "EVENT_EVIDENCE_CONFLICT:" + ",".join(conflicts)
            row.update(GENE=gene, SV_GENE_RELATIONSHIP=relationship,
                       MTDNA_GENE_CLASS=mt_gene_class(gene),
                       MTDNA_FUNCTION=mt_gene_function(gene),
                       MITOCARTA_ENCODING="MTDNA_ENCODED_GENE",
                       PANEL_STATUS="PANEL_GENE" if gene in panel_genes else "NONPANEL_GENE",
                       EVIDENCE_MATCH="MTDNA_BED_OVERLAP",
                       EXOMISER_HPO_STATUS="NOT_EVALUATED_FOR_GENE")
            rows.append(row)
            existing.add((sv_id, gene))
    return rows
