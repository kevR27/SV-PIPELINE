# Repository-wide audit

## Shared workflow rules

The reference inventory establishes where a utility is used. It also needs a comparison of the rule bodies to identify duplicated workflow code.

SRS and LRS now include three shared files under `snakemake_pipelines/common/`:

- `parse_sv_callers.smk` replaces five copies of the caller parser rule with one rule and a caller-to-VCF mapping in each discovery workflow.
- `sv_annotation.smk` contains the resource check, genome-wide AnnotSV annotation, gene extraction and Monarch gene-phenotype annotation used by both discovery workflows.
- `sv_interpretation.smk` contains large-SV depth assessment, large-SV gene context and small-variant pairing. Each workflow supplies its coverage, VEP and phased VCF inputs.

The duplicated `srs_interpretation.smk` file was removed. The shared depth threshold also supplies the final result assembly. Unused `GENEBED`, `HON_HPO_SEEDS` and `ROOT` assignments were removed from the LRS postprocessing and archive wrappers.

For explicit SRS rule targets, use `summarize_large_sv_depth`, `build_large_sv_gene_context` and `build_snv_sv_candidates`. Caller parsing is requested by its output TSV, such as `<results>/<sample>/parsed/<sample>.delly.caller.tsv`. The usual per-sample results target continues to select all required rules.

This consolidation received static source and dependency review. Existing source-location assertions were updated. Tests and workflows were not executed.

## Scope and reproducibility

The pre-cleanup repository at commit `38cc1fe96d9eff203461e82e5c3fa289ced322f4` contained 243 tracked files, 223 scanned text sources, 94 utilities and 58 reference/configuration/environment resources. The [full CI run](https://github.com/kevR27/SV-PIPELINE/actions/runs/47183161454) passed 343 Python tests, R rendering, SRS/LRS and archived workflow parsing including Genomiser. The repository inventory test traverses all tracked text files, identifies explicit dependency references and reports utility/resource reachability. It is conservative, not proof of semantic correctness, runtime coverage, or the completeness of external reference data.

| Area | Audit outcome |
|---|---|
| scripts/ | All standalone scripts have workflow or documented maintenance dependencies, directly or indirectly. Removed unused legacy ranking input and placeholder score fields inside the active integration script. Renamed the shared merged-VCF validator for both callers' merge systems. |
| plots/ and r_plots/ | Active result, QC and functional plotting retained; obsolete cohort plotting was removed in the December 7 cleanup. Unreferenced standalone Truvari comparison plot removed. |
| envs/ | Removed unused Exomiser-only and RepeatMasker environments; Genomiser environment retained. UCSC converter environment retained and documented for reference repair. |
| PANEL_OA/ | Preserve source workbook and active panel resources; remove unused cuteSV-specific panel BED/config because cuteSV operates genome-wide. |
| reference/ and config/ | Preserve clinical/input templates, benchmark truth schema, HPO/reference data, XCI masks, and the active Genomiser configuration. No patient data or external reference installation modified. |
| snakemake_pipelines/ | Preserve discovery, postprocessing, SRS and archived entry points and their shared includes; ensure difficult-region mask is a tracked DAG input for new discovery. |
| tests/ and .github/ | Preserve regression coverage; repository-wide inventory and explicit mask/depth contracts are tested. |
| docs/ and README | Explain current single-patient interpretation, reference resources, archives, and distinction between clinical evidence and prioritization. |

## Deleted or replaced

- `plots/plot_lrs_vs_srs.py`: no workflow, documentation or test reference; required an external Truvari summary not produced by the current pipeline.
- `envs/exomiser.yaml`: no active reference; Genomiser already supplies Java and required dependencies.
- `envs/repeatmasker.yaml`: no active reference or rule.
- `PANEL_OA/optic_neuropathy_panel_cutesv.bed`: unused targeted caller resource; active panel annotation uses the retained panel files.
- `scripts/sanitize_jasmine_vcf.py`: replaced by `scripts/validate_merged_vcf.py`, with SRS, LRS and regression references migrated; removed unused type-inference helper.
- Legacy `--ranking` option and associated placeholder fields in the integration script: replaced in the active workflow by native annotation ranks and categorical allele/disease evidence. The archived original files remain available through Git history, and existing saved evidence inputs are not overwritten.

- `snakemake_pipelines/srs_wgs_pipeline/validation/candidate_truth.template.tsv`: the final inventory found no references; it uses the retired GENE/SV_ID/CONTROL_ID schema. The shared `reference/benchmark_truth.template.tsv` is the current schema.

## Deliberately retained

Standalone maintenance tools for auditing archived files, VEP gene coverage and AnnotSV resource reconstruction/install are not discovery steps but have documented or indirect dependencies. Both current VEP summary implementations are used by their platform-specific rules; they have different allele-matching input contracts, so are not deleted without a tested migration. Optional cohort recurrence and plot rules remain disabled by default; their implementation is not orphaned. A single control does not provide population AF. Original clinical and benchmark templates are retained for input provenance; do not treat their illustrative data as patient truth.

## Run readiness and limitations

For new discovery set `evidence_blacklist_bed` to an existing nonempty BED of difficult regions matching the configured FASTA. The example config path is not a bundled resource. FASTA-index coordinate validation is required but cannot prove biological completeness or reference-build identity. Both caller and master events are evaluated; overlaps are annotated rather than automatically removed. Large DEL/DUP depth assessment is mandatory in the full results DAG; insufficient depth remains explicit and blocks technical priority. Real samples still require local resource checks, a complete DAG dry run and execution on the analysis server. CI does not contain patient BAMs or installed external annotation databases.

## Final regression checkpoint

The [complete validation of commit `d0c8237`](https://github.com/kevR27/SV-PIPELINE/actions/runs/47185487668) passed 344 Python tests, R rendering, SRS and LRS rule parsing, archived reanalysis and Genomiser-enabled parsing. The inventory found 240 tracked files, 221 scanned text sources, 93 utilities and 56 resources including the last unreferenced retired SRS truth template. That template was removed afterward, with no executable-code changes in the final documentation/template cleanup. The inventory now also verifies the shared SCRIPTS/PLOTS/R_PLOTS/CONDAENV path references in workflow files.

For the required difficult-region BED, a starting resource is the [NIST GIAB stratifications repository](https://github.com/usnistgov/giab-stratifications), which links to versioned GRCh38 BED resources including the difficult-region union, segmental duplications, mappability and other difficult regions. Use the reference-matched release and record the file checksum and scope. These are stratification/review resources, not proof that any overlapping SV is false. Installation on the analysis server is required; the resource has not been downloaded or validated against the patient's FASTA here.

## Follow-up check of the results workflow

At the mask and depth update, the inventory covered 239 tracked files, including 65 files in `scripts/`. Sixty scripts are referenced by the workflows or their dependencies. The other five support archived LRS input checks, saved evidence recovery and VEP comparison, or AnnotSV gene-resource repair and installation. The plot dependency list no longer includes the LRS annotation script, and the archive inventory no longer looks for the retired Samplot manifest.

The final results workflow now requires the configured difficult-region BED and FASTA index, including for archived LRS samples. It checks each master SV once and copies that assessment to each associated gene. Endpoints outside the reference remain unresolved. The depth summary and results table use the same event-size function, including the coordinate fallback when SVLEN is zero or missing. A large deletion or duplication without a current depth result stays in technical review. The evidence recovery utility can still inventory historical inputs without a mask and records that assessment as unavailable.


The subsequent source review consolidated benchmark sample selection in `benchmark_genomiser.py`, bringing the inventory to 238 tracked files and 64 files in `scripts/`. The saved evidence rebuild now passes the phenotype table only when supplied. Its former `--hpo-seeds` and `--monarch-edges` options only recorded file hashes. The native phenotype and ranking workflows still use their configured resources.

## Follow-up static review

LongPhase phase transfer now requires one unambiguous original Sniffles ID and compatible breakpoints. Jasmine input prefixes are interpreted using the fixed Sniffles-first caller order. Coordinate-only matches retain the nearby variant ID and distance, but cannot supply genotype, phase set or cis/trans evidence. Duplicate IDs, ambiguous matches and multi-patient VCFs cannot silently supply phase. The evidence matrix labels a coordinate-only match as "Nearby variant only".

Large-SV gene context retains every distinct BED interval before checking overlap and removes only exact duplicates. This avoids losing later overlapping intervals for a repeated gene name or creating a false span between separate loci with the same name. Genomiser applies the same patient-ID pattern as sample discovery, including numeric suffixes, when rejecting a mismatched patient VCF. Documented BAM sample-name aliases remain supported.

Source inspection parsed all 139 Python files without executing them. Across four workflow entry points, the include/reference scan found no duplicate rule names, unresolved named-rule references or missing literal script/environment paths. Remaining utilities have workflow, import or documented maintenance references. The three panel resources each contain 115 distinct entries. Tests, Snakemake runs and patient analyses were not executed. Runtime and biological validation remain outstanding.

## Biological interpretation and plot source review

After PR #61, the follow-up review corrected these remaining issues:

- Dominant heterozygosity and recessive homozygosity no longer establish a supported loss-of-function mechanism by themselves. The mechanism helper reports review, and final assembly refreshes mechanism labels instead of retaining older cached labels. Reviewed disease-specific models remain available through allele assessment.
- Candidate locus plots keep BNDs on one of their reported endpoints, restrict gene-centred interval windows to overlapping loci and clip the displayed SV segment to the true event boundaries. Long insertions remain insertion sites.
- Phasing QC rejects multi-patient VCFs, excludes incomplete genotypes, counts phased heterozygotes with explicit phase sets and shows the denominator. This deliberately measures explicit-block completeness rather than generic VCF phasing or accuracy.
- The R large-SV depth plot no longer accesses the retired SCORE_NUM column. Facet labels include event IDs and coordinates, preventing different events with identical descriptive labels from sharing a panel. Missing bins are distinguished from no qualifying events, and the gene-label description matches panel/MitoCarta/alphabetical selection.

Source review also traced the required mask and depth inputs, native event classification versus gene evidence, unknown population frequency, patient-HPO provenance and the separation of raw caller records, unique events and gene associations in plots. These are source-level findings, not a claim that every possible input or biological interpretation has been validated. No tests, Snakemake runs, patient analyses or plot rendering were performed.

Interpretation references consulted:

- [ACMG/ClinGen constitutional CNV standards](https://pmc.ncbi.nlm.nih.gov/articles/PMC7313390/), including the distinction between variant classification and patient-specific implications.
- [ClinGen dosage scoring guidance](https://clinicalgenome.org/site/assets/files/6428/dosage_sop-scoring-1.pdf), which distinguishes HI/TS evidence from recessive inheritance and notes that recessive association alone does not establish mechanism.
- [LongPhase documentation](https://github.com/twolinin/longphase), for joint small-variant/SV phasing inputs.
- [VCF specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf), for genotype and phase-set semantics. Explicit PS is a conservative pipeline requirement; phased GT without PS is not inherently an invalid VCF genotype.

## Panel noncoding review — 2026-12-07

The shared results builder now uses the configured transcript GTF to annotate
all panel genes and recover noncoding small-variant calls before Genomiser
filtering. Existing SV/MEI records receive transcript-specific location labels;
additional gene associations remain unranked and do not inherit another gene's
disease evidence. The GTF is required through `candidate_plot_gene_gtf`.
See `PANEL_NONCODING_REVIEW.md` for definitions, retained inputs and limitations.
Locus plots retain the existing palette and add promoter/direction/call markers;
a paginated panel-region overview is included in the existing plotting runner.
Review consisted of source/dependency inspection, Python syntax parsing and
whitespace checks. No tests, patient analysis, workflow or plot rendering ran.


## Consistency and output cleanup — 2026-12-07

Reviewed repository-wide script references and workflow connections, then
inspected panel annotation, result assembly, plotting and cleanup code.
Removed unused `preflight_srs_wgs.py`, cross-patient recurrence and comparison
scripts, their rules/configuration, and the duplicate R phenotype plot.
The Python native phenotype plot remains the single rendering of that score.
Useful standalone reference-repair and saved-output recovery tools remain;
lack of an automatic workflow invocation alone does not make them obsolete.

Locus plots no longer re-embed their own images in candidate cards or export
repeated exon/depth subsets. The existing cleanup command can remove these
older generated copies after confirming retained results/figures. No patient
output directory was available or cleaned during this review. Source VCFs,
measured coverage, independent MEI/STR findings and useful plot summaries remain.

Panel annotation now shares the existing gene-alias list, ignores GTF contigs
not in the reference, reports unavailable panel loci, and reuses repeated small
allele rows. Conflicting repeated quality/genotype records are rejected.
Region quality and difficult-region warnings feed the existing technical-review
status, including matching Genomiser records. Missing-gene plot counts count
unique genes, not result rows.

General methylation context and plots can use existing data for either sex;
XCI retains its separate eligibility rules. Plot dependencies now track the
small-variant LongPhase VCF actually read by the plotting runner.

Checks were limited to source/dependency review, repository-wide Python syntax
parsing and whitespace checks. Existing checks for deleted features were removed
and the saved results fixture was updated for the required GTF/VCF inputs.
No tests, workflow runs, patient analysis or plot rendering were performed.


## Repeated allele and archive GTF correction — 2026-12-08

The previous conflict guard only compared repeated VCF observations when their
destination was a new PANEL_SMALL row. Existing GENOMISER_SMALL rows and linked
PANEL_REGION rows could therefore be updated by conflicting later records.
The panel review now records each relevant raw allele's genotype/FORMAT values,
QUAL, FILTER and ALT order before any result-row update. Identical repetitions
are skipped; conflicts report both source line numbers and abort before writing
the final table. This is a source-independent code correction; no assumption
was made about whether any patient's VCF contains repeats.

The existing BAM-free archive audit now includes a required transcript-GTF
entry. Supply --gene-gtf using the same actual path as candidate_plot_gene_gtf;
--check fails if it is omitted, absent or empty. The audit checks presence, not
reference-build identity. Configuration comments and the archived-run guide
now make the GTF prerequisite explicit. No path was fabricated and no new
output file or test was added. Review was limited to source inspection, Python
syntax parsing and whitespace checks; no workflow or patient analysis ran.

## Repository structure and pasted export review — 2026-12-08

The supplied text export is incomplete: its file-content section stops at the
300,000-character export limit. Its tree also omits five tracked files that are
present on main: the SRS Snakefile, build_integrated_sv_gene_tsv.py, and the
delly_hg38_exclude.bed, gencode.genes.hg38.sorted.bed and
human_GRCh38_no_alt_analysis_set.trf.bed reference files. Review therefore used
the repository itself, including files beyond the pasted export.

The four workflow entry points have distinct roles: LRS discovery, LRS
interpretation, SRS analysis and BAM-free LRS reanalysis. Their literal include
chains contain no duplicate rule names. Static inspection found no missing
literal include/script paths or unresolved named input/output/params/log
references. All 138 Python sources parse; a symbol-table review found no
unresolved module-global names in scripts and plots. These checks do not
validate dynamic paths, installed tools, real inputs or runtime behavior.

Corrections made during this review:

- Removed the README recommendation of the already deleted preflight script.
  Documented entry-point roles and the required GTF in the existing guides.
- Balanced the candidate-locus evidence columns and calculated row spacing so
  later labels remain inside the evidence panel. Changed "Overlapping gene"
  to "Associated gene", which also covers nearby associations.
- Panel-region plotting now rejects older tables without PANEL_REGION instead
  of showing an unsupported "no calls" result.
- Supplementary mtDNA, repeat and MEI rows expose available native call fields
  in the main result columns. Missing values remain missing; read support is
  not substituted for depth. Native source columns are retained.
- Supplementary VCF and mtDNA readers reject multi-patient records instead of
  silently using the first sample. Sites-only VCF records remain supported.

No new output file was introduced. No tests, Snakemake runs, patient analysis
or plot rendering were performed. Both supplied platform configs still need
the user's actual reference-matched candidate_plot_gene_gtf. External resource
paths and existing patient outputs were unavailable for verification. LRS
genome-wide methylation generation still selects confirmed-female samples;
interpretation can reuse existing methylation for either sex, while XCI keeps
its separate eligibility rules.

## Optional gene selection and coordinate review — 2026-12-09

Added an explicit command-line filter to the existing results_views.py rather
than another workflow output or parallel implementation. It selects distinct
genes by their best native Genomiser model rank or associated SV rank in one
specified category, retains cutoff ties and all existing rows for selected
genes, and leaves original ranks unchanged. A supplied keep-list can preserve
additional genes for review without making an actionability assertion.

Traced master coordinates through result assembly and confirmed that
Closest_left/Closest_right are not promoted to main gene associations. Nearby
VEP annotations and GTF promoter-window associations remain distinct from direct
SV/transcript disruption. No patient row was available to verify the reported
coordinate discrepancy. AnnotSV uses ENSEMBL here; comparison needs the same
assembly and transcript definitions.

Reviewed the existing cleanup allowlist. It already covers obsolete review,
shortlist, matrix and locus-copy TSVs plus temporary phenotype/rank/effect
tables. Native annotation, Genomiser, depth and other retained evidence tables
remain inputs or provenance; none was newly declared disposable without a
verified replacement. No sample files were deleted. No tests, workflows,
patient analysis or plot rendering were run.

## Combined care-gene annotation — 2026-12-09

Added one shared, versioned reference for all 84 ACMG SF v3.3 genes and a
source-reviewed, non-exhaustive set of 15 optic-atrophy care genes. Two genes
belong to both sets, giving 97 distinct genes. The complete official worksheet
was used for membership because the separate ClinGen curation CSV omitted
SMAD3, TSC1 and TSC2 at retrieval. Sources, inheritance, condition-specific
limits and care type remain explicit; gene membership is not clinical
actionability or variant reportability.

The shared SRS/LRS/archive results rule now declares the resource and helper
as inputs. Six ACTION columns are added beside the gene/panel fields without
changing ranks or multiplying result rows. Gene-less mtDNA small-call rows
can receive explicitly labelled reference-BED gene overlaps; original gene
and coordinate fields are preserved. No new patient output file is required.

The existing top-gene filter can retain both groups with --keep-actionable,
including unranked genes. It requires the updated result schema and retains
all quality and biological review fields. No variants removed upstream are
recovered. Resource/source consistency, syntax and workflow references were
reviewed statically; no tests, workflow runs or patient analyses were performed.

## Mandatory combined gene review — 2026-12-09

The shared build_gene_review rule derives one additional per-sample compressed
review from the authoritative table. Default SRS, LRS postprocessing and
archived LRS interpretation, and the explicit results target, request it.
The existing results_views.py selects the union of the top 200 distinct genes
from each of the three native rank sources (including cutoff ties) and both
care-gene groups; no rank is combined or recalculated. All original rows for
selected genes remain in their original order without multiplication. Both
cleanup allowlists leave this new output untouched. No patient data or output
files were modified; runtime workflow validation remains necessary.

## HON-focused clinical management and ACMG subset — 2026-12-09

Supersedes the earlier full ACMG membership resource: retain 15 HON clinical
management entries and four selected ACMG entries (BTD, CYP27A1, ABCD1, ATP7B),
17 unique genes and 19 rows. ABCD1 is a syndromic visual-pathway differential
(PMID 3561956); ATP7B has rare case-report evidence (PMID 38365087). This
non-exhaustive scope does not claim that excluded genes cannot cause visual
complications. Unrelated ACMG genes are no longer automatically retained by
membership; full genome-wide analysis, ranks and panel are unchanged.
Rename CARE to MANAGEMENT and the derived output to top200_clinical_review;
existing ACTION_* columns and the keep-actionable flag remain compatible.
Rebuild old results before generating the new review; the obsolete review
is not automatically deleted. Runtime validation remains pending.
