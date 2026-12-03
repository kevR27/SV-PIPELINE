# Authoritative sample results and SV prioritization

## One authoritative interpretation table

`<results>/<sample>/<sample>_results.tsv.gz` is the primary interpretation
output of SRS, LRS postprocess and BAM-free LRS. LRS update remains the
upstream read-based discovery stage. The original master VCF is never filtered
or replaced by this table.

- `SOURCE=SV`: each original master SV and associated gene (including
  unresolved/intergenic events); exactly one primary row per SV–gene pair.
- `SOURCE=SV_GENOMISER_MODEL`: additional native Genomiser model reports linked by SV_ID and GENE. The lowest native model rank is displayed on the main SV row, with the number of matched models. Additional reports do not repeat allele assessment or the SV rank.
- `RANK_GROUP=CLASSIFIED_CNV`: native AnnotSV CNV class, phenotype evidence
  and OMIM ordering. `UNCLASSIFIED_OR_NON_CNV`: separately ordered review
  of other events. `SV_RANK` is dense within its own group only.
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
event row per original master ID without counting additional model or disease hypothesis rows.
Python and R result-based plots select from the two native event groups.
Technical QC, raw callers, repeats, coverage and female-only methylation/XCI
continue to use their original evidence files. For direct plotting use
`plots/run_thesis_plots.py --root ROOT --sample SAMPLE --platform lrs`;
the authoritative results file is required.

Configure `genomiser_benchmark_truth_tsv` with independently confirmed truth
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

`SAMPLE_ID`, native event rank and gene annotation source lead the table. `ALLELE_ASSESSMENT_STATUS=AVAILABLE` identifies assessed associations, not validated pathogenicity; the six categorical evidence domains retain their own statuses. The main SV row carries the selected disease hypothesis, and additional hypotheses use `SOURCE=SV_DISEASE` and the same allele columns, without repeating the selected model. Zero disease hypotheses means no curated or direct Monarch disease association was available. Native Genomiser model rank, functional class, contributing-variant status, combined, phenotype and individual variant scores stay separate. The genotype projection checks the master event's coordinates and type before transferring exact caller-linked evidence. The native ranks are not recalculated by the results builder.

## Reading, filtering and counting

Start with `SOURCE=SV`. The first columns contain identity, original ranks,
coordinates, ACMG class, gene relationship, selected disease, genotype,
population evidence and Genomiser summary. Longer provenance and source-specific
fields follow. A single event may affect multiple genes; count distinct SV_ID
within SOURCE=SV for master-event totals (paired breakends may still represent
one molecular rearrangement).

The main SV row displays the lowest native reported Genomiser model rank.
`GENOMISER_MODEL_COUNT` is the number of distinct matched (rank, MOI) models.
Additional native reports use `SOURCE=SV_GENOMISER_MODEL`, linked by SV_ID and
GENE, without a second copy of allele assessment or the event rank. The selected
disease hypothesis and the displayed Genomiser model are independent and their
MOIs need not agree. Identical source records are deduplicated, not distinct
disease mechanisms or inheritance models. A conflict is not silently resolved.

For Genomiser-only review, filter reported records by GENOMISER_SCORE and,
if relevant, GENOMISER_CONTRIBUTING, retaining native GENOMISER_MODEL_RANK.
This produces a subset with gaps in ranks, not a new ranking. Do not apply a
Genomiser score cutoff to the entire master-SV table: unreported SVs (including
unsupported breakends) must stay available for independent review.

`GENOMISER_PHENOTYPE_BASIS` describes the four rounded native gene-report scores (human, mouse, fish and walker/PPI): PPI_ONLY, PPI_HIGHER, DIRECT_PHENOTYPE_HIGHER, DIRECT_AND_PPI_TIED, NO_POSITIVE_SCORE, or UNKNOWN. This does not assign a new score or establish a disease association. Missing or ambiguous native gene-model matches are not imputed. Use the individual source scores to distinguish network-based prioritization from direct human/model-organism phenotype evidence.
