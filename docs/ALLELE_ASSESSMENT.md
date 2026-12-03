# Allele assessment: configuration, interpretation and migration

For output-only studies and the distinction between gene ranking, AnnotSV CNV
classification and categorical allele assessment, see [Score interpretation](SV_PRIORITIZATION_MIGRATION.md).

The original question, ONT/SRS comparison, genome-wide SV discovery, human-only
phenotype evidence and optic-neuropathy panel remain intact. This addition
assesses an SV–gene hypothesis rather than replacing the master callset or
claiming clinical pathogenicity. It retains all rows, including intergenic events,
BNDs, large SVs and outside-panel genes. VEP retains `--flag_pick`; AnnotSV remains
the genome-wide gene mapper. No additional caller or non-human data is required.

## Outputs

In `<output-root>/<sample>/gene_discovery/`:

- `<sample>_integrated_SV_gene_analysis.tsv`: original integration, with corrected
  joins, source fields and structured caller/transcript evidence.
- `<sample>_allele_assessment.tsv`: same row order/count plus the selected hypothesis,
  six categorical evidence domains, completeness, missing domains and review flags.
- `<sample>_allele_disease_hypotheses.tsv`: one row per SV–gene–curated disease model,
  ordered by categorical evidence. No mixing of disease hypotheses.
  Unknown-disease rows remain if no model exists. The preferred hypothesis is selected
  by conflict status, HON relevance, mechanism, validity, inheritance, phenotype and
  stable disease identifiers. All alternatives remain available for review.
- `<sample>_allele_assessment.manifest.json`: model version, thresholds, input paths
  and SHA256 hashes. Preserve with results and record the repository commit.

LRS postprocessing and SRS complementary-evidence integration consume the new
assessment. Existing gene-discovery scores remain separate. A plot of the old
SV–gene rows, disease-hypothesis rows, and paired BND records are not unique molecular
event counts. Event-level adjudication/deduplication is still required for thesis totals.

## Categorical allele assessment (v2)

The previous summed 0–12 allele score and per-domain points have been retired.
This assessment retains independent statuses, details, review flags and all
disease hypotheses. Evidence completeness reports the number of evaluated domains
out of six, with unknown/provisional or unresolved ploidy domains counted as
unavailable. Completeness is descriptive, not a ranking or pathogenicity metric.
An evaluated incompatible or flagged result does not mean supportive evidence.

| Domain | Assessment |
|---|---|
| Population | Source-backed exact AF, measured zero, provisional coordinate match or unknown. |
| Technical | Per-caller read support and QC; caller concordance is not independent validation. |
| Disruption | Predicted or validated molecular effect, or unresolved. |
| Inheritance | QC-qualified genotype and curated disease-model compatibility; no fabricated reference parents. |
| Patient phenotype | Exact documented HPO overlap or conflict, not imputed reference findings. |
| Disease mechanism | Curated mechanism/validity, possible effect, gene-level dosage support, conflict or unknown. |

The joint clinical table uses the statuses and AnnotSV classification, not an
allele score. The patient profile supplies an observed-only context TSV when no
explicit allele patient-context file is configured. Preserve the original integrated
TSV to regenerate the new assessment from saved data without BAM.

Genotype QC defaults: GQ ≥20, depth ≥5. Missing QC is unknown. Merged Jasmine/SURVIVOR
genotypes are never used as a patient genotype. Coordinate-only caller links do not
transfer genotype. Caller genotypes also require an explicit `EVIDENCE_STATUS=PASS`
and passing caller quality checks. A quality-qualified reference genotype counts when evaluating disagreement between callers. A BND/TRA
`NO_SVLEN` flag is descriptive and does not alone block genotype transfer.
Historical caller records without that QC status must be rebuilt. Conflicting
high-quality passing caller genotypes remain conflict.
Parent absence from a VCF is not a reference genotype. Parent genotypes require exact
master SV IDs, callable reference/alternate genotyping, source and QC.

Sex-linked/PAR/sex-chromosome dosage and mitochondrial inheritance remain review
categories; ordinary diploid rules are not applied automatically. Family identity,
parentage, mosaicism and independent validation must still be assessed. SNV–SV
compound heterozygosity and direct LongPhase phase-block inference are not automated
by this stage. LongPhase/WhatsHap outputs remain complementary context downstream.

## Configuration

The same keys are supported in `config_lrs.yaml` and `config_srs_wgs.yaml`:

```yaml
allele_patient_context: /absolute/path/patient_context.tsv
allele_disease_models: /absolute/path/disease_models.tsv
allele_evidence: null
allele_family_genotypes: null
allele_rare_af: 0.01
allele_min_support: 5
allele_min_gq: 20
allele_min_dp: 5
```

All four input files are optional. For patient context, `null` uses the configured private patient profile when available; other absent evidence remains unknown.
An optional path can instead be a sample-ID mapping, allowing files to be supplied
only for selected samples. Samples not in that mapping have that evidence unavailable.
A configured patient-context file must contain the requested sample. Missing configured
files are errors, not silently converted to missing evidence. Use the header-only TSV
templates under `reference/allele_assessment/`; fill with your actual reviewed data.
Do not put the template paths in config until they contain appropriate patient rows.

### Patient context

Columns: `sample_id`, `hpo_present`, `hpo_absent`, `sex`, `mother_id`, `father_id`, `source`.
Use exact sample identifiers and semicolon-separated HP:NNNNNNN terms. `.` means
unknown/not supplied. Absence must be explicitly assessed; do not mark every unrecorded
phenotype absent. Provide record/source provenance. The same term cannot be both present
and absent. All associations remain human-only.

### Disease models

Columns: `gene`, `disease_id`, `moi`, `mechanism`, `validity`, `hpo_terms`, `source`.
One reviewed gene–disease–MOI–mechanism hypothesis per row. Use an OMIM/MONDO or other
stable disease ID and a versioned/source citation. Allowed values:

- `moi`: AD, AR, XLD, XLR, MT, UNKNOWN.
- `mechanism`: LOF, HAPLOINSUFFICIENCY, TRIPLOSENSITIVITY, GOF, DOMINANT_NEGATIVE, OTHER, UNKNOWN.
- `validity`: DEFINITIVE, STRONG, MODERATE, LIMITED, DISPUTED, REFUTED, UNKNOWN.

Two optional columns in this existing template support the clinical review:
`hon_relevance` (`SUPPORTS_HON`, `OTHER_DISEASE`, `UNKNOWN`) and
`hon_relevance_source`. A non-unknown value requires the latter: cite the
disease-specific evidence that connects, or distinguishes, the condition from
HON. This is a reviewed assertion, not an automatic result of a gene-HPO match.
Existing seven-column disease-model files still work; their HON link stays
unknown. These columns guide categorical disease-hypothesis selection.

HPO terms are optional. A missing disease model is not a negative gene–disease result.
AnnotSV's aggregate GenCC/OMIM strings are retained for review but are not automatically
zipped together into disease-specific assertions: multi-disease lists do not reliably
establish the linkage of disease, MOI and molecular mechanism. Curate/import these rows
from source records that preserve those relationships. This is deliberately a reviewed
input rather than a fabricated automatic mapping.

### Allele evidence

Columns: `sample_id`, `SV_ID`, `gene`, `disease_id`, `effect`, `effect_status`, `gt`,
`gq`, `dp`, `population_af`, `population_match`, `population_source`, `source`.
An exact disease row overrides the same allele/gene row with disease_id `.`; rows are
not merged field-by-field. Duplicate keys are errors. Gene symbols are normalized to
uppercase; SV IDs and sample IDs are exact.

`effect`: LOF, COPY_GAIN, GOF, DOMINANT_NEGATIVE, NO_DISRUPTION, OTHER, UNKNOWN (or `.`).
A specified effect requires `effect_status` PREDICTED or VALIDATED and a real source.
An empty, `.` or `UNKNOWN` source is unavailable provenance, not support.
A validated effect means evidence for that molecular effect, not merely PCR confirmation
that a structural event exists. Optional genotype uses VCF GT notation and GQ/depth.
AF is a number from 0 to 1. An AF contribution requires `population_match` EXACT_ALLELE
or SEQUENCE_VALIDATED and a population source. Record the relevant dataset release,
ancestry/denominator/callability limitations in the source/review record; the script does
not independently verify external assertions or independently query databases.

Verified AF is also exported as `ALLELE_POPULATION_AF`, `ALLELE_POPULATION_MATCH`
and `ALLELE_POPULATION_SOURCE`. The clinical table uses it alongside available
gnomAD-SV and provisional needLR AF. Measured zero remains a measured value;
unknown AF remains unknown. Retain the cited release and allele-matching record.

### What the functional predictions can and cannot supply

The existing script predicts `POSSIBLE_LOF` when a deletion removes annotated
coding sequence and `POSSIBLE_COPY_GAIN` when a duplication encompasses an
annotated transcript. It records AnnotSV transcript/exon context and structural
VEP consequences. A breakpoint in a transcript for INV/BND/INS is recorded as
possible disruption with an unknown molecular effect. These are predictions,
not functional experiments. No disease mechanism is inferred merely because
the SV overlaps a gene or the whole event has a pathogenic AnnotSV class.

To resolve a flagged candidate, first inspect its source transcript rows and
actual breakpoints. Check the relevant transcript, exon/CDS involvement, frame
and splice consequences, regulatory context and duplication orientation/site
where available. Breakpoint confirmation does not by itself validate loss of
function, gain of function or a dominant-negative effect. Use targeted sequence,
RNA/expression or another relevant assay only when the remaining biological
question needs that evidence. Record a source-backed `PREDICTED` or `VALIDATED`
effect in the existing allele-evidence TSV; leave it unknown when unsupported.

Then curate the disease ID, MOI, mechanism, validity and HON link from records
that preserve those relationships. A validated gene-disease association for one
disorder cannot be transferred to every disorder of that gene. Patient HPO
terms refine case relevance when observed; they are not mandatory to run the
shared HON query. Callable patient/family genotypes and an actual second allele
can resolve inheritance questions; the single-patient interpretation no longer assigns a de novo category.
These files are evidence inputs, not requirements to invent missing findings.

### Family genotypes

Columns: `sample_id`, `SV_ID`, `gt`, `gq`, `dp`, `source`.
Supply child/parent genotype records produced by an appropriate joint/targeted genotyping
or reviewed workflow against the same master allele identity. Absence of a record is
unknown. These records take precedence over caller genotype summaries, including when
they fail QC. Do not fill missing genotypes with 0/0.

## Correctness fixes and migration

- Exact panel membership prevents `NONPANEL_GENE` matching `PANEL_GENE`.
- AnnotSV full records supply event-level fields; only exact single-gene records supply
  gene-level fields. All gene transcript records are retained as JSON. Conflicting scalar
  transcript values remain missing; the disruption assessment inspects the full records.
- BND parsing reads ALT partners/orientation; coordinate fallback requires both endpoints
  and orientation. Unknown orientation is not assumed. Ambiguous caller matches are not
  arbitrarily assigned. Source caller JSON includes read support, genotype/QC and IDs. Jasmine prefixed
  IDs are resolved using the explicit caller file-list order; do not reorder the
  `--caller-tsv` arguments relative to Jasmine input files.
- needLR matching remains coordinate/size based. Multiple candidates become ambiguous;
  a unique match is still provisional, particularly for insertion sequence identity.
  The same AF parser is used for integration and plots, with original field provenance.
  Invalid frequencies never become zero. Match failures never imply population absence.
- Duplicate gene–HPO associations no longer inflate the original gene score.
- Gene summaries report database YES, NOT_REPORTED, UNKNOWN and NOT_APPLICABLE counts,
  plus unrecognized legacy values. `NOT_REPORTED` is not an assessed negative search.
- LongPhase declares/indexes both SNP and SV VCFs. SV matching/plots use `_SV.vcf.gz`
  (or the legacy uncompressed `_SV.vcf`), never the SNP output as a fallback.
- modkit bedMethyl units are explicitly `percent` by default, in integration and plots.
  Use `methylation_units: fraction` only for a genuinely converted fractional input.
  BND methylation/nearby-phasing context uses the correct chromosome for each endpoint.
  Repeat/MEI contextual overlaps for BNDs are explicitly first-breakpoint context,
  not a chromosome-spanning interval or whole-rearrangement confirmation.
- needLR executes in a fresh retained run directory whenever its rule is rerun. It no
  longer trusts an arbitrary old native result. Backend files are declared inputs; set
  `needlr_backend_version` to the installed release. The native run/query checksum is
  recorded. Old run directories remain and may consume disk space; clean them manually
  only after reviewing what you need to retain. Backend checksums are not generated;
  retain a versioned backend manifest alongside the configured release.
- Optional LongPhase, methylation, index and WhatsHap files are tracked as workflow inputs.
  The postprocessing workflow uses only files already present at DAG construction time;
  complete the main pipeline before running it.
- `Snakefile_LRS` is now a compatibility include of `Snakefile_LRS_update`, avoiding two
  divergent implementations. The canonical workflow's existing configuration is required.

After updating, rerun the integrated and assessment targets to regenerate affected
results, then postprocessing. If resuming old outputs, force the changed normalization,
integration and ranking rules where necessary; do not assume an old table has the new
schema merely because its filename is unchanged. This may cause needLR to rerun once
because the rule/source changed. Main calling thresholds and discovery scope are unchanged.

Example, from `snakemake_pipelines/lrs/`, using your configured sample/output paths:

```bash
snakemake -s Snakefile_LRS_update --configfile config_lrs.yaml \
  --use-conda --cores 32 /absolute/output-root/SAMPLE/gene_discovery/SAMPLE_allele_assessment.tsv
snakemake -s Snakefile_LRS_postprocess --configfile config_lrs.yaml \
  --use-conda --cores 32 /absolute/output-root/SAMPLE/gene_discovery/final/SAMPLE_results.tsv.gz
```

Use `--dry-run --printshellcmds` first. Existing results do not acquire new
columns until the integrator/assessment and final table are rebuilt. The
[README update instructions](../README.md#apply-the-clinical-update-to-existing-results)
give explicit forced rebuild targets for both platforms. Plotting remains the
separate `all_thesis_plots` target.

The assessment can also run directly using `python scripts/assess_sv_alleles.py --help`.
Use the same reviewed configuration and optional inputs for both platforms. Keep
configuration files with patient paths/data out of public commits.

## Verification and remaining research work

For optional development checks, run `python -m unittest discover -s tests -v`
with numpy/pandas/matplotlib installed. This suite is not part of a patient-analysis
run; the GitHub regression workflow is also manual.
Fixtures cover missingness, ambiguity, multi-gene scope, BND identity, duplicate HPOs,
units, genotype conflicts, inheritance, phenotype and end-to-end output preservation.
The CI also parses both main workflows and postprocessing with Snakemake 8.30.0.
These checks do not validate patient biology, SV calling accuracy, the ranking model,
or a full server run. Benchmark known positives, use matched LRS/SRS cases, and validate
key findings with the study team before drawing diagnostic conclusions.

Primary references: [ACMG/ClinGen CNV standards](https://doi.org/10.1038/s41436-019-0686-8),
[ClinGen dosage framework](https://www.clinicalgenome.org/curation-activities/dosage-sensitivity/),
[AnnotSV documentation](https://lbgi.fr/AnnotSV/),
[LongPhase output source](https://github.com/twolinin/longphase/blob/v1.7.3/ParsingBam.cpp),
[modkit bedMethyl specification](https://github.com/nanoporetech/modkit/blob/master/book/src/intro_pileup.md).

## Disease-specific HON relevance (v3)

The shared workflow now reads the existing local Monarch nodes and edges. Direct human gene–disease associations are linked to the same disease's HPO annotations, including HPOA-derived records in Monarch. Curated models remain authoritative for MOI, mechanism and validity; automatic disease associations carry UNKNOWN for those fields. No gene-level HPO terms are copied into a disease profile. Curated disease IDs and KG disease IDs are joined exactly; differing namespaces are not assumed equivalent. Curated `hpo_terms` supplement exact-ID profiles. HPO subclass edges allow more-specific disease phenotypes to match broader patient terms; if hierarchy edges are absent, matching is exact. Explicitly excluded disease phenotypes are separated from unreported phenotypes. The phenotype source is retained and both KG files are hashed in the manifest.

The results expose `ALLELE_DISEASE_NAME`, `ALLELE_DISEASE_OPTIC_ATROPHY_MATCH`, `ALLELE_DISEASE_MATCHED_PATIENT_HPO`, `ALLELE_DISEASE_PHENOTYPE_RELEVANCE`, and `ALLELE_DISEASE_PHENOTYPE_SOURCE`. Additional columns identify explicitly excluded patient terms and reported disease features that are absent in the patient. The latter is a review observation, not an automatic contradiction because expressivity varies. Confirmed OA cohort fallback contributes to the query but is not reported as individually observed HPO. The primary disease hypothesis is selected using phenotype relevance and existing mechanism/inheritance conflict checks, then the remaining categorical evidence. Other hypotheses are retained in the disease hypotheses TSV and final `SV_DISEASE` rows. The master SV universe and native event ranks are unchanged.

### Single-patient filtering update

The active interpretation does not assign de novo status. Dominant genotype compatibility does not establish segregation. Optional family evidence remains available for explicitly supported trans candidate assessment, but an unrelated control is not a family member. Pre-merge GQ below 20 and low native DP or reference/alternate evidence count are marked for technical review. SNV–SV pairing records GQ, DP and their QC status separately from phase and rejects explicit genotype-QC failures as second-hit support.

Reference templates: `reference/allele_assessment/allele_evidence.tsv`, `reference/allele_assessment/family_genotypes.tsv`, `reference/allele_assessment/disease_models.tsv` and `reference/allele_assessment/patient_context.tsv`. Family genotypes are optional historical/explicit external evidence, not required for the single-patient workflow. No de novo candidate is assigned.
