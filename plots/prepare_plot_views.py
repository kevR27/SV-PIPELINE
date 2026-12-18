"""One streaming pass over the authoritative results, retaining only plotted fields.

These internal files are temporary, never clinical results or a new rank. Validate
event geometry and conflicts in retained fields; leave all source annotations intact.
"""
import csv
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from results_views import event_rows, event_order, MISSING
from candidate_review import EVIDENCE_FIELDS

# Explicit schema shared by the existing SV figures; no large database evidence strings.
SV_FIELDS = set(EVIDENCE_FIELDS) | set("""
SOURCE SV_ID GENE GENES SVTYPE CHROM START END CHR2 POS2 SVLEN SV_SIZE_BP
REF ALT FILTER QUAL SV_RANK SV_RANK_CATEGORY SV_RANK_TIE_COUNT PANEL_STATUS
PANEL_REGION ACTION_GROUP ACTION_GENES CANDIDATE_STATUS RESULT_ROW ACMG_CLASS
ANNOTSV_ACMG_CLASS_RAW ACMG_CNV_CLASS ACMG_STATUS CLASSIFICATION_CHECK
SV_GENE_RELATIONSHIP SV_GENE_EFFECT GENE_REGION VEP_CONSEQUENCES
GENE_DISEASE_CHECK BLACKLIST_STATUS ALLELE_GENOTYPE ALLELE_DISEASE_MECHANISM
ALLELE_DISEASE_MECHANISM_STATUS ALLELE_DISEASE_NAME ALLELE_INHERITANCE_STATUS
ALLELE_DISRUPTION_STATUS ALLELE_EFFECT ALLELE_PHENOTYPE_STATUS
EXOMISER_HPO_SCORE EXOMISER_HPO_STATUS EXOMISER_HPO_QUERY_SCOPE
MONARCH_HON_HPO MONARCH_PATIENT_HPO
POPULATION_AF AF_STATUS AF_SOURCE POPULATION_CHECK
MAX_CALLER_READS CALLERS CALLER_COUNT CALLER_READ_SUPPORT CALLER_SUPPORT_CLASS
SUPP SUPP_VEC INFO_IDLIST INFO_IDLIST_EXT INFO_INTRASAMPLE_IDLIST
EVENT_MAX_CALLER_READ_SUPPORT EVENT_POPULATION_AF_CONFLICT
SV_END SV_START SV_EVENT_SPAN_BP SV_SPAN_BP END0 START0 GENES_AFFECTED SV_GENE_COUNT
DEPTH_RATIO DEPTH_PATTERN DEPTH_SUPPORT_CLASS DEPTH_EVALUATION DEPTH_QUALITY
DEPTH_INTERIOR_BINS DEPTH_LEFT_FLANK_BINS DEPTH_RIGHT_FLANK_BINS
MEDIAN_DEPTH_INSIDE MEDIAN_DEPTH_FLANKS SAMPLE_AUTOSOMAL_MEAN_DEPTH
CNVPYTOR_FLAGS CNVPYTOR_LEVEL CNVPYTOR_READ_DEPTH_MATCH CNVPYTOR_STATUS
GRIDSS_SUPPORT MELT_SUPPORT EXPANSIONHUNTER_LOCUS_OVERLAP
METHYLATION_CONTEXT METHYLATION_5HMC_CPG_COUNT METHYLATION_5HMC_MEAN_PERCENT
METHYLATION_5MC_CPG_COUNT METHYLATION_5MC_MEAN_PERCENT METHYLATION_CPG_RECORD_COUNT
METHYLATION_INPUT_UNITS METHYLATION_MEAN_COVERAGE METHYLATION_WINDOW_BP
MITOCARTA_ENCODING MITOCARTA_MITOPATHWAYS MITOCARTA_STATUS
MITOCARTA_SUBCOMPARTMENT MITOCARTA_TOP_LEVEL_PATHWAYS
STRAGLR_CONTEXT_GENES STRAGLR_CONTEXT_LOCI STRAGLR_COPY_NUMBER STRAGLR_GENES
STRAGLR_LOCI STRAGLR_MATCH STRAGLR_SUPPORTING_READS STR_MEI_RECORD_CLASS
TLDR_INSERTIONS TLDR_MATCH TLDR_SPAN_READS TLDR_USED_READS TLDR_UUID
LONGPHASE LONGPHASE_GT LONGPHASE_ID LONGPHASE_MATCH LONGPHASE_MATCH_DISTANCE
LONGPHASE_MATCH_METHOD LONGPHASE_PHASED LONGPHASE_PS WHATSHAP_CONTEXT
WHATSHAP_PHASED_HET_COUNT WHATSHAP_PHASE_SETS WHATSHAP_PHASE_SET_COUNT WHATSHAP_WINDOW_BP
RECESSIVE_PAIR_STATUS SECOND_HIT_STATUS VEP_TRANSCRIPTS VEP_CANONICAL_TRANSCRIPTS
VEP_EXON VEP_TRANSCRIPT_REGION_CLASS GENOTYPE READ_SUPPORT READ_DEPTH
""".split())
PANEL_FIELDS = """SOURCE REGION_SOURCE STR_MEI_RECORD_CLASS GENE CHROM START END PANEL_STATUS
PANEL_REGION SV_ID REF ALT MEI_ID STR_MEI_SOURCE_ID SVTYPE ACTION_GROUP ACTION_GENES""".split()
REPORT_FIELDS = """SOURCE SV_ID SVTYPE CHROM START END REF ALT GENOMISER_EVENT_REPORT_STATUS
GENOMISER_CONTRIBUTING""".split()


def prepare_views(path, sv_path, panel_path, report_path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as src:
        reader = csv.reader(src, delimiter="\t")
        header = next(reader)
        if not {"SOURCE", "SV_ID", "GENE", "SV_RANK_CATEGORY", "SV_RANK"}.issubset(header) or "WHY_INCLUDED" in header:
            raise ValueError("Expected complete authoritative results")
        if len(set(header)) != len(header):
            raise ValueError("Duplicate column names in results")
        sv_cols = [f for f in header if f in SV_FIELDS and not f.startswith("GENOMISER_")]
        panel_cols = [f for f in PANEL_FIELDS if f in header]
        report_cols = [f for f in REPORT_FIELDS if f in header]
        def indices(cols):
            return [header.index(f) for f in cols]
        sv_i, panel_i, report_i = map(indices, (sv_cols, panel_cols, report_cols))
        source_i = header.index("SOURCE")
        panel_status_i = header.index("PANEL_STATUS") if "PANEL_STATUS" in header else None
        panel_region_i = header.index("PANEL_REGION") if "PANEL_REGION" in header else None
        action_i = header.index("ACTION_GENES") if "ACTION_GENES" in header else None
        svs = {}
        with gzip.open(panel_path, "wt", newline="") as panel, gzip.open(report_path, "wt", newline="") as report:
            pw, rw = (csv.writer(f, delimiter="\t", lineterminator="\n") for f in (panel, report))
            pw.writerow(panel_cols)
            rw.writerow(report_cols)
            for n, row in enumerate(reader, 2):
                if len(row) != len(header):
                    raise ValueError(f"Malformed table row {n}: {len(row)} fields, expected {len(header)}")
                source = row[source_i]
                if source == "SV":
                    record = dict(zip(sv_cols, (row[i] for i in sv_i)))
                    key = record["SV_ID"], record["GENE"]
                    if key[0].upper() in MISSING:
                        raise ValueError(f"Missing master SV ID at row {n}")
                    if key in svs and svs[key] != record:
                        raise ValueError(f"Conflicting retained evidence for SV–gene pair: {key}")
                    svs[key] = record
                if source in {"SV", "GENOMISER_SMALL"}:
                    rw.writerow(row[i] for i in report_i)
                if ((panel_status_i is not None and row[panel_status_i] == "PANEL_GENE")
                        or (panel_region_i is not None and row[panel_region_i].upper() not in MISSING)
                        or (action_i is not None and row[action_i].upper() not in MISSING)):
                    pw.writerow(row[i] for i in panel_i)
    pairs = sorted(svs.values(), key=event_order)
    del svs
    event_rows(pairs)
    with gzip.open(sv_path, "wt", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=sv_cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in pairs:
            if "GENES" in row:
                row["GENES"] = row["GENE"]
            writer.writerow(row)
    print(f"[VIEW] {len(pairs):,} distinct SV–gene rows; {len(sv_cols)} of {len(header)} columns retained")
