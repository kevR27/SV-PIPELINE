# Authoritative sample results and SV prioritization

## One authoritative interpretation table

`<results>/<sample>/<sample>_results.tsv.gz` is the primary interpretation
output of SRS, LRS postprocess and BAM-free LRS. LRS update remains the
upstream read-based discovery stage. The original master VCF is never filtered
or replaced by this table.

- `SOURCE=SV`: each original master SV and associated gene (including
  unresolved/intergenic events); exactly one primary row per SV–gene pair.
- Matched Genomiser inheritance models are summarized together on the primary SV–gene row. Full model-specific evidence remains in the original Genomiser gene and variant reports. No additional SV rows are generated for matched MOI models.
- `SV_RANK_CATEGORY=ACMG_CLASSIFIED_CNV`: native AnnotSV CNV class, phenotype evidence
  and OMIM ordering. `OTHER_SV`: separately ordered review
  of other events (including DEL/DUP without an applicable class). `SV_RANK` is dense within its own category only. `SV_RANK_TIE_COUNT` is the number of distinct master SV IDs sharing that category and rank; multiple genes of the same event do not inflate it.
- `EXOMISER_HPO_SCORE` and its status are gene-specific native evidence,
  not pathogenicity probabilities. Missing/unavailable is not zero.
- Direct Monarch patient/HON HPO evidence, MitoCarta, allele effects,
  inheritance, caller support, population AF, depth, and complementary
  findings remain independent. No composite gene score.
- `QUALITY_CHECK`, `CLASSIFICATION_CHECK`, `POPULATION_CHECK` and
  `GENE_DISEASE_CHECK` record separate review flags. A blank flag is not
  proof of normal evidence. Non-SV sources and Genomiser native model ranks
  are retained separately; they do not count as additional master SVs.

## Execution

Run from the existing workflow directory with the usual private configuration
and resource options. For example, use the appropriate command with
`--dry-run` first:

    snakemake -s Snakefile_SRS_WGS --cores 8 --use-conda
    snakemake -s Snakefile_LRS_postprocess --cores 8 --use-conda
    snakemake -s Snakefile --cores 8 --use-conda

The last command is from `snakemake_pipelines/lrs_downstream_reanalysis`.
It reuses the saved VCFs, integrated evidence and read-depth bins, without
rerunning callers, coverage or methylation from reads. The old
`ranked_candidates.tsv` is no longer an input. Run the existing
`audit_saved_lrs_outputs.py --check` before archived reanalysis.

The explicit `results` target requests just the new per-sample interpretation
outputs and their dependencies. `all_thesis_plots` (normal workflows) and
`all_saved_thesis_plots` (archived workflow) are optional; the default run does
not need to generate figures. Original calling, QC and Genomiser targets
remain separate as appropriate.

## Native AnnotSV phenotype backend: independent positive control

The configured AnnotSV 3.5.10 distribution expects Exomiser REST prioritiser
14.1.0 and the 2406 phenotype resources in its native installation
(see https://github.com/lgmgeo/AnnotSV/blob/master/Makefile).
Genomiser 15.1.0 CLI installation alone is not proof of the AnnotSV backend.

In your private workflow configuration, specify a real known-positive control
sample and its independently established phenotype-matched gene:

    annotsv_positive_control_genes:
      "CONTROL_SAMPLE_ID": KNOWN_GENE

Replace the placeholders with verified sample and gene IDs; do not infer them
from the HON panel or a high computational score. The sample must have an SV
affecting the known gene and a documented phenotype. Request the exact path
`<results>/<sample>/sv/annotsv/phenotype_test.tsv` with the applicable
Snakefile and conda options. Check `logs/annotsv/annotsv_hpo_test.log`.
The control fails unless the specified gene has a valid nonzero native
split-gene phenotype score. The production rule uses the same Phenopacket
as Genomiser and accepts biologically valid zero or unavailable scores,
but still checks the native output schema. All-zero/all-missing production
output warrants checking the backend and is not evidence that every gene
is irrelevant.

Synthetic regression tests do not establish that the real backend installation
works. The independently confirmed control must pass on the secured server
before relying on its scores in the thesis.

## Figures and benchmarking

`scripts/results_views.py` derives one SV–gene row per master pair and one
event row per original master ID without counting alternative disease hypothesis or other supplemental rows.
Python and R result-based plots select from the two native event groups.
Technical QC, raw callers, repeats, coverage and available methylation continue
to use their original evidence files. Reusing methylation is not sex-restricted;
XCI has its own separate eligibility rules. For direct plotting use
`plots/run_thesis_plots.py --root ROOT --sample SAMPLE --platform lrs`;
the authoritative results file is required.

Use `reference/benchmark_truth.template.tsv` as the schema (replace the illustrative row with actual independently confirmed truth). Configure `genomiser_benchmark_truth_tsv` with independently confirmed truth
(`sample_id`, `gene`, `truth_status=CONFIRMED`, `variant_class`; for an SV,
an exact `sv_id` or `chrom,pos,end,svtype`). Coordinate matches are provisional
and ambiguous matches are not credited. Native SV rank groups and Genomiser
model ranks are reported separately; gene-only truth is not SV truth.
Do not compare them as one global gene ranking. Existing SRS VCF/confident
region truth comparisons remain optional and separate.

## Regression and migration safety

Run `python -m unittest discover -s tests -v` and Snakemake
`--list-rules` / `--dry-run` for all three entrypoints. GitHub Actions also
parses the R scripts. Old on-disk reports are not deleted by the code
migration; retain them for traceability. The new results file is authoritative.
The legacy scoring modules and rules are removed; the shared independent
biology is in `scripts/sv_biology.py` and `scripts/check_sv_evidence.py`.

## Additional integration checks

The results builder matches Genomiser records by master ID, gene, coordinates and alleles. The only representation-aware exception is the same deterministic left-anchored large-deletion transformation used by the Genomiser input preparation; conflicting END/SVLEN or anchor bases remain unmatched. A matching summary is logged. Master alleles are never replaced. The optional truth benchmark now takes `--results` and reports native rank groups separately. CI executes the benchmark rule on synthetic inputs and renders Python/R results plots, including empty and single-association inputs. The real AnnotSV backend and private data remain separately validated on the analysis server.

`EXOMISER_HPO_QUERY_SCOPE` records the sources of the phenotype query. Native scores can include documented patient HPO, confirmed-cohort fallback, or optional shared HON reference terms. Only documented observations contribute to `MONARCH_PATIENT_HPO`; mixed or assumed queries are never labelled as individually observed patient phenotype evidence. The score remains native and unmodified.

## Genomiser genotype provenance

The results include `GENOMISER_INPUT_GT` and `GENOMISER_GT_STATUS`, recording the projected single-patient input genotype separately from clinical allele assessment. Missing and conflicting caller genotypes are not converted to heterozygotes. See [workflow contracts](WORKFLOW.md).

## Reading the integrated table

Native event rank and the SV identity lead the single-sample table. `ALLELE_ASSESSMENT_STATUS=AVAILABLE` identifies assessed associations, not validated pathogenicity; the six categorical evidence domains retain their own statuses. The main SV row carries the selected disease hypothesis, and additional hypotheses use `SOURCE=SV_DISEASE` and the same allele columns, without repeating the selected model. Zero disease hypotheses means no curated or direct Monarch disease association was available. Native Genomiser model rank, functional class, contributing-variant status, combined, phenotype and individual variant scores stay separate. The genotype projection checks the master event's coordinates and type before transferring exact caller-linked evidence. Genomiser ranks are not recalculated; the SV rank is refined only within equal upstream annotation ranks using exact caller-linked technical evidence.

## Interpretation strategy for hereditary optic neuropathy

Use three complementary views of the same authoritative sample results. They
answer different biological questions; they are not competing global rankings.

| Analysis | Biological question | Primary evidence |
|---|---|---|
| Structural variant prioritization | Which called SVs have plausible functional consequences? | Native SV event rank within its group, AnnotSV ACMG class for CNVs, gene disruption, population frequency, caller/read and depth support |
| Established HON disease hypotheses | Does this specific SV–gene–disease hypothesis explain the patient's phenotype? | Disease-specific optic atrophy association, observed additional HPO terms, curated disease validity, inheritance and mechanism compatibility |
| Novel candidate discovery | Could a credible variant implicate a less characterized HON gene? | Native Genomiser combined/model scores, direct human/model-organism or PPI phenotype evidence, contributing-variant status, functional consequence, rarity and technical support |

### 1. Structural variant prioritization

Start with `SOURCE=SV`, preserving all master SV–gene associations. Interpret
`SV_RANK` within `SV_RANK_CATEGORY` only. Review deletion/duplication class separately
from inversions, insertions and breakends. Require appropriate functional
and technical context; overlap alone does not establish a disruptive allele.
Count distinct SV_ID for master call totals, not table rows. Paired breakends
may still represent one molecular rearrangement.

### 2. Established HON disease hypotheses

Inspect `ALLELE_DISEASE_PHENOTYPE_RELEVANCE`, optic atrophy match, matched
patient HPO terms, disease validity, genotype, inheritance and molecular
mechanism. The primary row shows one selected disease hypothesis; alternatives
are preserved as `SOURCE=SV_DISEASE`. Do not transfer a mechanism from an
unrelated disease of the same gene. Unreported phenotypes, uncharacterized
mechanisms and unavailable family genotypes are not negative evidence.
Do not require every additional symptom to match.

### 3. Novel candidate discovery

Review native Genomiser model evidence, including functional class, individual
variant score, population frequency, contributing status, and direct versus
network phenotype basis. PPI is an indirect hypothesis-generating signal,
not clinical evidence of a disease association. The current hiPhive threshold
is 0.65; calibrate against known-positive samples before claiming sensitivity.
Do not require known HON panel membership or a documented disease association
for every novel candidate. Keep unreported SVs available for independent review.

## Consolidated evidence and independent ranks

The first column is SV_RANK, followed by SV_RANK_CATEGORY and SV_RANK_TIE_COUNT. SAMPLE_ID is omitted from the final single-sample TSV; the sample remains in the filename and workflow provenance. Two independent categories can each have rank 1; equal rank across categories is not a tie. The final results builder refines equal upstream annotation ranks using reliable, exact caller-linked technical evidence only. Supported events precede events without established support within an original tie; unknown and flagged evidence are not ordered relative to each other. Residual ties are retained. The original annotation rank is preserved in the upstream ranking TSV. Event IDs determine display order only. Recalculate once on the complete unfiltered master universe, never on a filtered shortlist. Rebuild previous results to use the renamed schema. Only the native SV rank appears in the main prioritization block. Native
`GENOMISER_MODEL_RANK` is retained in the separate Genomiser evidence block,
not compared, averaged or added to SV_RANK. Genomiser ranks gene–inheritance
models, not master SV events. The scalar Genomiser model fields on a matched
SV row describe the lowest native reported rank; they are not a consensus
across inheritance models. `GENOMISER_MODEL_COUNT` counts distinct native
rank/MOI models and `GENOMISER_MODEL_SUMMARY` records each distinct compact
report's MOI, rank, combined score, contributing status and variant score.
Identical summaries are displayed once. Full native details remain in
`genomiser/<sample>.genomiser.genes.tsv` and
`genomiser/<sample>.genomiser.variants.tsv`. Genomiser-only variants may
still have multiple model-specific rows; these are not additional master SVs.

`EVIDENCE_SOURCES` describes which tools and databases supplied available
evidence by domain. Source-specific match statuses, population sources,
caller support, native predictions and disease provenance remain authoritative.
Multiple tools can share reference data and reads; their agreement is not a
count of independent observations. Distinct disease hypotheses remain separate,
and the displayed Genomiser MOI need not agree with the selected disease MOI.

`GENOMISER_PHENOTYPE_BASIS` describes the four rounded native gene-report scores
(human, mouse, fish and walker/PPI): PPI_ONLY, PPI_HIGHER,
DIRECT_PHENOTYPE_HIGHER, DIRECT_AND_PPI_TIED, NO_POSITIVE_SCORE, or UNKNOWN.
No new score is computed.

## Filtering and reporting

Filtering a saved result or native report by combined score and contributing
status preserves its original ranks. A rerun with changed YAML parameters
can change native ranks. Never renumber a filtered table as if it were the
original ranking. For all inheritance models, use the native variant report;
the scalar combined score and contributing flag on a primary SV row describe
only the displayed model. A high combined model score is not proof of high
individual variant pathogenicity. Do not apply a Genomiser threshold to the
entire SV table, because unreported or unsupported SVs would be lost.

For interpretation and thesis reporting, document the evidence from the three
views, then reconcile candidates by variant and gene identity. Keep discovery,
prioritization and biological validation separate. Record the pipeline commit,
reference releases, query phenotype provenance and filtering configuration.

## Automatic gene review

The default SRS, LRS postprocessing and BAM-free LRS workflows and the
`results` target require both files. To build both for one sample, request
`<sample>_top200_clinical_review.tsv.gz`. Its input is `<sample>_results.tsv.gz`.
Targeting the full file alone runs only the upstream part of this workflow.

Start with the compact review. The script selects the top 200 distinct genes
separately by their best Genomiser model rank, classified CNV rank and other
SV rank. Each cutoff includes ties. Both clinical gene groups are retained
regardless of rank. The review can exceed 200 genes. Every selected evidence
row appears once in its original order, with its own ranks and coordinates.

| Field | How to read it |
| --- | --- |
| `WHY_INCLUDED` | Lists each selected gene and every route by which it qualified. A different variant in that gene may have earned the rank. |
| `ACTION_GROUP`, `ACTION_GENES` | Identify clinical lists and matched genes. Check the full table for the association basis and variant-specific limits. |
| `CANDIDATE_STATUS`, `QUALITY_CHECK` | Show the original review status and quality concerns. Being retained does not override them. |
| `RESULT_ROW` | Match this number in the full table from the same run. Numbering starts at 1 for the first data record and can change on regeneration. |
| `REF`, `ALT` | Values longer than 50 characters display “See full results”. Use the full table for exact alleles. |

For a saved full table that predates `RESULT_ROW`, the review number refers
to the original data record, excluding the header. Keep the original order
when looking it up. Newly built full tables store the number explicitly.
The full table also retains intergenic SVs, other unselected observations,
detailed technical checks, management notes and source links. Plots and
benchmarks continue to use that table. If nothing qualifies the review
contains the header only. Cleanup checks both linked files before deletion.

To generate the same view from a saved, current results table without running
the workflow, first verify ACTION_LIST_VERSION contains `optic atrophy subset v2`
and `HON management v2`. Older results must be rebuilt from the updated resource,
not simply filtered again. The old top200_and_care output is not automatically
deleted; it can be manually removed after the replacement has been validated:

```bash
python scripts/results_views.py \
  --input /path/to/SAMPLE_results.tsv.gz \
  --output /path/to/SAMPLE_top200_clinical_review.tsv.gz \
  --rank-source all --top-genes 200
```

The existing single-ranking manual modes remain available. For a
Genomiser-based gene subset:

```bash
python scripts/results_views.py \
  --input /path/to/SAMPLE_results.tsv.gz \
  --output /path/to/SAMPLE_top200_genes.tsv.gz \
  --rank-source genomiser --top-genes 200
```

This selects up to 200 distinct genes by each gene's best reported
GENOMISER_MODEL_RANK, then includes every gene tied at the cutoff. The result
can therefore contain more than 200 genes. Multiple inheritance models do not
count as multiple genes. Genes without a reported rank cannot be selected by
this route unless retained through --keep-genes or --keep-actionable. It is not a complete SV review.

For genes associated with the highest-ranked SVs in one existing category:

```bash
python scripts/results_views.py \
  --input /path/to/SAMPLE_results.tsv.gz \
  --output /path/to/SAMPLE_top200_CNV_genes.tsv.gz \
  --rank-source sv --sv-category ACMG_CLASSIFIED_CNV --top-genes 200
```

Use OTHER_SV for the other category. This selects 200 distinct genes by their
best associated SV rank within that category, including ties. It does not
create a biological gene score or mean "200 SVs". A large event can associate
many genes with the same rank; this does not establish that each is causal.
Unresolved/intergenic SVs have no named gene and are absent from this gene view.
Keep the complete results for their separate review.

Both modes retain all original rows for selected genes, including other SVs,
small variants and supplementary evidence. The output is not limited to 200
rows or to the rank-bearing source. All columns, row order and existing ranks
are preserved. An output path that already exists is rejected.

Add --keep-genes /path/to/review_genes.txt to either command to also retain
genes from a curated list regardless of rank. Use one exact gene symbol per
line, without a header; blank lines and lines beginning with # are ignored.
This can preserve an HON management list or a versioned secondary-findings
list without combining either with the HON panel or changing ranks. The script
reports requested genes absent from the saved results; it cannot recover calls
removed upstream. List membership does not establish an actionable variant.
Gene-disease relationship, variant effect, pathogenicity and inheritance still
need assessment. The filter does not download clinical resources.

## Clinical management and relevant secondary findings

The full results keep ACTION_GROUP and ACTION_GENES next to GENE and PANEL_STATUS.
The longer descriptions and references follow the evidence columns.

| Column | Meaning |
| --- | --- |
| ACTION_GROUP | Optic atrophy management, ACMG SF (optic atrophy relevant), or both labels |
| ACTION_GENES | The exact genes that matched the reference list |
| ACTION_STATUS | Gene association or mtDNA reference overlap; variant actionability is not assessed |
| ACTION_DETAILS | Gene, group, condition, inheritance, clinical management context and limits |
| ACTION_SOURCE | Source links attached to the relevant gene/group |
| ACTION_LIST_VERSION | Versions and review date of the two reference sets |

Not listed means absent from this resource, not that no management options
exist. Gene unavailable means no usable gene association was available.
Membership is attached to existing rows without multiplying them or changing
SV rank, Genomiser rank, panel membership, quality or candidate status.
Nearby associations and benign/uncertain calls can carry a gene-list label;
check their original evidence before interpreting the condition.

The bundled reference/actionable_genes.tsv contains:

- Four ACMG SF v3.3 genes selected for documented optic nerve involvement in the listed disease: ABCD1 (adrenoleukodystrophy), ATP7B (rare optic neuropathy in Wilson disease), BTD (biotinidase deficiency), and CYP27A1 (cerebrotendinous xanthomatosis). Each retained entry includes phenotype evidence and the ACMG reference. This is a conservative research subset, not the complete ACMG list. GLA is excluded because reported optic atrophy is uncommon and the mechanism unclear, including vascular complications; RPE65 is a retinal disease gene, not a primary optic neuropathy gene. Tumor compression, general visual impairment and unrelated ACMG disease mechanisms are insufficient for inclusion.
- A non-exhaustive, source-reviewed optic-atrophy management set: BTD, CISD2,
  CYP27A1, DNAJC30, MFN2, MT-ND1, MT-ND4, MT-ND6, OPA1, OPA3, SLC19A2,
  SLC52A2, SLC52A3, SPG7 and WFS1. It separates treatment context from
  surveillance and supportive care. It does not imply a drug cure or visual
  recovery for every condition. Other HON genes remain available in full results.

BTD and CYP27A1 occur in both sets: there are 17 unique genes and 19 resource
entries. Each resource row includes its own condition, limits and source.
The resource is a required workflow input; an update triggers results rebuilding.
No network access or live database download is performed during interpretation.

Named result genes are matched exactly, ignoring case. No nearest-gene search
is performed. For native MTDNA rows without GENE, the existing reference-matched
gene BED supplies overlaps using POS and REF length. The resulting ACTION_GENES
and ACTION_STATUS record this limited coordinate-based association; original
GENE and coordinates stay unchanged. These overlaps do not establish an LHON
allele or heteroplasmy measurement. The mtDNA reference sequence must match the
callset, as for all other coordinate annotations.

To retain both clinical groups in a manual Genomiser-only top-200-gene view:

```bash
python scripts/results_views.py \
  --input /path/to/SAMPLE_results.tsv.gz \
  --output /path/to/SAMPLE_genomiser_clinical_review.tsv.gz \
  --rank-source genomiser --top-genes 200 --keep-actionable
```

The same flag works with the SV-category mode. It keeps all rows for the
listed genes present in the results, including genes without a native rank,
and can exceed 200 genes. A dataset without usable native ranks can still
retain these additional genes. Older results lacking ACTION columns must be
rebuilt first. This does not bypass calling/Genomiser filters, restore missing
calls, establish reportability, or provide a complete secondary-findings screen.
Do not treat an AnnotSV event class as proof that every overlapping gene has
a reportable variant. Clinical SF review requires disease-specific pathogenic
or likely pathogenic variants, appropriate mechanism and inheritance; uncertain
variants are not automatically reportable.

### Reference provenance

Original ACMG membership comes from the **ACMG SF v3.3 List** worksheet linked by the
[ClinGen secondary-findings resource](https://search.clinicalgenome.org/kb/genes/acmgsf),
retrieved 2026-12-09. Its 100 gene-condition rows are grouped into 84 gene entries.
The separate ClinGen curation CSV had only 81 genes on retrieval, omitting
SMAD3, TSC1 and TSC2, so it was not used as the membership list.

Source workbook:
https://docs.google.com/spreadsheets/d/1ecSUe0bJ-2gAMXBsrf5U1wMEDOmiIjtR_A5388uj7HY/edit

Downloaded workbook SHA256:
3330893f31518f24c9982f5281000d90e0a889601e35b3d32d9b8861c8fe4ac0

The current resource retains only the four phenotype-relevant ACMG entries above; the complete original membership is preserved in Git history, not used as an automatic retention list. The gene-condition and inheritance fields are factual resource data. Two
"Dliated" spelling errors in source condition names were corrected to
"Dilated". The care/limit text is a brief review aid, not a verbatim copy of
the source guidance. The optic-atrophy entries link to GeneReviews or the
relevant clinical publication; the OPA1 entry describes supportive care and
the DNAJC30 entry explicitly identifies treatment-response evidence as
observational. No gene list is inferred from PPI scores or nearby loci.

## Variant coordinates and gene associations

For SOURCE=SV, CHROM/START/END come from the master VCF, not the gene bounds.
Rows are ordered for review, not chromosome position. A deletion spanning a
gene can have both endpoints outside the gene. An insertion is a site, not a
reference interval equal to its inserted length. For BND/TRA, CHR2/POS2 describe
the second endpoint; the two endpoints do not define a continuous interval.
An inversion spanning a gene does not by itself prove that it disrupts it.

The main gene associations combine exact event-linked AnnotSV and VEP records.
AnnotSV's Gene_name identifies overlapping genes; Closest_left/Closest_right
are separate neighboring-gene fields and are not used to create main GENE rows
by build_integrated_sv_gene_tsv.py. VEP can supply upstream/downstream context.
Panel review additionally uses a strand-aware 2 kb promoter window from the
configured GTF, and labels these associations explicitly. This window is a
research definition, not proof of a functional promoter variant.

Inspect SOURCE, GENE_ANNOTATION_SOURCE, SV_GENE_RELATIONSHIP, VEP_CONSEQUENCES,
PANEL_REGION and PANEL_TRANSCRIPTS before interpreting a gene association.
For the original AnnotSV output, compare SV_start/SV_end with Tx_start/Tx_end
and Intersect_start/Intersect_end. Use the same assembly and transcript release;
the pipeline requests ENSEMBL annotation, while an external browser may show
another transcript or release. Check the source format's coordinate convention
when comparing native BED and VCF records. A one-base convention difference
cannot explain a distant gene association.

AnnotSV also reports genes linked to overlapping regulatory elements in
RE_gene, separately from direct overlap and nearest-gene annotations. Resource
coverage and configured selection affect that field. These associations do
not establish a pathogenic regulatory effect. See the
[AnnotSV manual, sections 3a, 3b and 7c–d](https://www.lbgi.fr/AnnotSV/Documentation/README.AnnotSV_latest.pdf).

## Technical, biological and phenotype evidence blocks

The integrated table orders existing independent fields into three review blocks after SV identity and coordinates. Technical validity: CALLERS, CALLER_COUNT, MAX_CALLER_READS, FILTER, ALLELE_TECHNICAL_STATUS, ALLELE_GENOTYPE, DEPTH_SUPPORT_CLASS, QUALITY_CHECK, POPULATION_AF and AF_STATUS. Biological validity: ACMG_CLASS, SV_GENE_RELATIONSHIP, VEP_CONSEQUENCES, ALLELE_EFFECT, ALLELE_DISRUPTION_STATUS, ALLELE_DISEASE_MECHANISM_STATUS, ALLELE_INHERITANCE_STATUS and SECOND_HIT_STATUS. Phenotypic relevance: ALLELE_DISEASE_PHENOTYPE_RELEVANCE, ALLELE_DISEASE_OPTIC_ATROPHY_MATCH, ALLELE_DISEASE_MATCHED_PATIENT_HPO, ALLELE_DISEASE_VALIDITY, EXOMISER_HPO_SCORE and its query scope. Native Genomiser evidence follows separately. These are review dimensions, not three new scores or automatic clinical classifications.

## Filtering and initial control/patient validation

Use the configured sensitive master discovery filters for the first baseline comparison. Per-caller pre-merge QC uses caller FILTER, minimum support and SV size (default 3 caller-reported supporting observations and 50 bp, with type-specific handling and LRS canonical-contig scope); keep raw caller outputs and QC failure reasons. Technical thresholds must be calibrated for the caller, SV type, coverage and platform. Do not exclude a real allele solely because it is single-caller, small, intronic, intergenic or imprecise. The post-annotation review thresholds are evidence annotations, not a second destructive SV filter. Apply phenotype, mechanism, population AF and disruption criteria after their source annotations are available, preferably as a reversible candidate subset of the full results. Genomiser applies its own filters independently; missing reports are not negative evidence. For an initial control and patient, process both with identical reference and discovery settings, use their actual phenotype context (never assign HON symptoms to an unaffected or technical control), and compare counts, QC, SV-type recovery and known truth where available. Do not subtract shared calls or treat one control as population frequency. Test stricter technical thresholds on copies of the baseline outputs only after checking known-positive retention and call quality.

## Candidate selection without changing the rank universe

CANDIDATE_STATUS is a reversible review aid, not a clinical classification or another score. PRIORITY_REVIEW means technical read support linked to the exact caller event and a predicted disruptive/direct gene relationship without the explicit conflicting checks used by this rule. TECHNICAL_REVIEW marks unresolved, weak or conflicting technical evidence; EVIDENCE_REVIEW marks incomplete, provisional or conflicting biological/population evidence; LOW_PRIORITY marks a source-backed common allele above the configured research AF cutoff or a consistent native benign/likely benign CNV class (not automatic exclusion). GENOMISER_CONTRIBUTING_REVIEW and NONCONTRIBUTING_MODEL describe native small-variant model contribution only, not independent SNV validation. Supplemental hypotheses have NOT_APPLICABLE. Keep all statuses in the authoritative results; use SOURCE=SV and CANDIDATE_STATUS=PRIORITY_REVIEW as a starting shortlist, examine technical/evidence review records and separate Genomiser contributing models. Missing AF remains unknown, and a high rank or a contributing model is never sufficient proof of pathogenicity. Filtering a saved table does not renumber it. Do not equate annotation, computational prioritization and independent validation.

## Filtering I: caller-aware technical QC

The pre-merge threshold is now at least 3 caller-reported supporting observations
(PE/SR and split/paired evidence are not guaranteed unique reads). GQ below 20
and native genotype DP below 5 (or reference/alternate evidence count below 5
when DP is not reported) are review flags, not hard SV exclusions. Genotype QC
in the allele-assessment stage continues to require GQ >=20 and DP/evidence
count >=5 where supported; missing genotypes stay unresolved. The separate
allele technical-support tier still requires 5 supporting observations.
QUAL at or below 25 is a descriptive review status, not a universal hard filter.

The existing mosdepth summary provides length-weighted autosomal mean sample
coverage. FORMAT_DP and REF_ALT_EVIDENCE_COUNT are reported separately because
caller evidence counts are not genome coverage. The sample average is context,
not a substitute for breakpoint-local BAM depth. No fixed 10–56x range or
automatic upper-depth cutoff is imposed, especially for variable 10–30x WGS.
Use local depth, mapping quality, reference gap/segdup evidence and CNV
direction to investigate suspicious calls, not to indiscriminately remove real
duplications. A nonempty reference-matched difficult-region mask is mandatory for new SRS/LRS discovery. The configured example path must be replaced with an installed BED matching the FASTA; coordinate validation cannot prove completeness or assembly identity. Breakpoint overlap is a review flag, span-only overlap is separately recorded, and neither is an automatic exclusion.
Records without an ALT are excluded; reference-only GT with an actual ALT and
support is flagged as a conflict. A single patient's GT does not establish
population monomorphism. Missing/partial GT remains unresolved, not 0/0.

CALLER_QUALITY_DEPTH, BLACKLIST_STATUS and SAMPLE_AUTOSOMAL_MEAN_DEPTH appear in the final table
for linked caller evidence. Exact per-caller raw and filtered records remain
available under parsed/. Logs report failure-reason counts and review flags.
Archived runs must rebuild caller parsing and pre-merge filtering from saved
caller VCFs to apply the new thresholds; BAM-free downstream reanalysis alone
does not retroactively change the master callset.

## Filtering II: single-patient interpretation

No de novo category is inferred or assigned by the allele assessment.
An AD-compatible genotype is not proof of segregation. For AR, distinguish
biallelic genotype, candidate second allele with unresolved phase, cis, and
trans candidates. The SNV–SV pairing step checks the reported small-variant
GQ (20) and DP (10); explicit failure prevents a phase-supported second-hit
label, missing values are marked QC_INCOMPLETE and any retained phase is
provisional. A same-gene pair is not proof of the same disease mechanism,
pathogenicity, or validated trans phase. The existing PANEL_STATUS column
supports an established-HON subset; do not hard-filter the genome-wide master
or Genomiser by panel. Keep candidate selection reversible.

Large DEL/DUP depth assessment is a required workflow dependency. Unusable coverage is reported as NOT_EVALUABLE and REQUIRED_DEPTH_UNRESOLVED, never a negative copy-number result or technical priority. PANEL_STATUS is adjacent to GENE and is computed for each row with a resolved single gene, including standalone Genomiser and supplemental evidence; multiple or missing gene identities are UNRESOLVED. Every new master event is assessed against the same mask, including events with no caller link. When rebuilding the final results from an archive, the pipeline checks every master event against the configured mask again. Original caller-level checks still require the corresponding caller records.
