# Workflow and evidence contracts

The analysis is per patient. Caller identity, event identity, gene association, phenotype evidence and disease mechanism are separate concepts.

| Stage | LRS | SRS | Interpretation contract |
|---|---|---|---|
| Small variants | Clair3 | DeepVariant | Retain original VCF and genotype evidence. |
| Structural variants | Sniffles2, cuteSV, Delly | Manta, Delly | Retain caller records and original IDs. GRIDSS is complementary evidence. |
| Merge | Jasmine | SURVIVOR | Master events are the discovery universe; independent caller support is distinct from clinical validity. |
| Read depth | mosdepth and large-SV depth evidence | CNVpytor and depth evidence | Depth direction must agree with the proposed copy-number change. Depth-only CNVs are not sequence-resolved alleles. |
| Annotation | AnnotSV, VEP, population resources | AnnotSV, VEP, population resources | Native full-event and split-gene evidence have different scopes. |
| Phenotype | Monarch/HPO and native AnnotSV Exomiser backend | Same | Preserve observed versus reference-derived HPO provenance. |
| Complementary evidence | Phasing, STR, MEI, methylation where available | GRIDSS, STR, MEI, mtDNA and other configured evidence | Unavailable evidence stays unavailable; support does not prove causation. |
| Genomiser | Combined small-variant VCF and projected SV VCF | Same | Native gene/model output is not an SV event rank. |
| Results | Shared builder | Shared builder | One authoritative per-patient TSV; one primary row per SV–gene pair, compact matched Genomiser model summary, original native reports retained. |

## Repository structure

| Location | Role |
| --- | --- |
| `snakemake_pipelines/lrs/Snakefile_LRS_update` | BAM-based LRS discovery and upstream evidence |
| `snakemake_pipelines/lrs/Snakefile_LRS_postprocess` | LRS interpretation and final results |
| `snakemake_pipelines/srs_wgs_pipeline/Snakefile_SRS_WGS` | SRS discovery and interpretation |
| `snakemake_pipelines/lrs_downstream_reanalysis/Snakefile` | Reuse archived LRS evidence without BAM jobs |
| `snakemake_pipelines/common/` | Shared annotation, patient, interpretation and results rules |
| `scripts/` | Analysis, result assembly, cleanup and resource-maintenance helpers |
| `plots/`, `r_plots/` | Figure generation; two existing LRS evidence-integration helpers also live in `plots/` |
| `config/`, `PANEL_OA/`, `reference/`, `envs/` | Analysis settings, panel provenance, reference resources and tool environments |

`Snakefile_LRS` only includes `Snakefile_LRS_update` for compatibility; it is
not a second discovery implementation. Reusing shared rules in separate entry
points is intentional. The archive entry point imports the postprocessing
workflow with BAM-dependent producers disabled.

Results require the actual `candidate_plot_gene_gtf` file for panel transcript,
promoter-window, UTR and intron review. The shipped platform settings are null
until the user supplies a reference-matched GTF. The standalone archive audit
must receive that same file via `--gene-gtf`.

## VCF generation, filtering and merging

Validate the reference assembly, contig names, BAM/index and tool environments before discovery. Keep the unfiltered caller VCFs. New discovery requires a nonempty reference-matched difficult-region BED (`evidence_blacklist_bed`), validated against the FASTA index. Supply the actual installed resource before running; the config path is an example, not a bundled mask. Both original caller and merged master events are assessed. The final results builder checks master events again using the configured BED and FASTA index, including for archived samples. Breakpoint overlap or unavailable master-mask assessment prevents technical priority, interval-only overlap is descriptive, and none automatically deletes an SV. Pre-merge filtering is a discovery decision, not a clinical classification. Review caller-specific support and FILTER fields and the configured minimum support and length; a breakend with unknown length is not assigned a fictitious size.

The merge metadata sanitizer validates record identity, sample-column counts and reference coordinates without changing existing alleles. The merged callset remains separate from high-confidence subsets. Caller agreement is evidence, not independent validation. Breakend orientation, paired endpoints, inversion geometry and CNV copy direction must remain explicit.

Large DEL/DUP depth assessment is mandatory in the normal result DAG (default >=100 kb). If no interpretable interior and flank bins exist, the call stays in the master with unresolved required depth and cannot receive technical priority. Saved runs must supply the archived depth bins to reproduce assessment. A missing depth row stays unresolved even when an older table contains a depth result. CNVpytor-only calls have interval-level read-depth evidence, not sequence-confirmed breakpoints or established zygosity. Do not equate coordinate overlap with allelic equivalence.

## Genomiser input

A multi-caller merged VCF may have no genotype columns or one column per caller, rather than one column per patient. The projection step reads exact original caller links from the integrated evidence table, emits a separate single-patient VCF and audits the projected genotype for each master SV. Conflicting or unavailable genotypes stay missing; a caller-supported event is not automatically heterozygous. This projection is provisional and is not clinical genotype validation. Native Genomiser may omit events without usable genotypes. Original VCFs remain unchanged.

## Annotation and interpretation

The annotation and results stages preserve full-event AnnotSV classification, split-gene annotations, transcript effects, population matches and independent evidence. NeedLR uses a compatible query representation and is not an exact-allele identity guarantee. Exact-coordinate gnomAD matches also require compatible variant interpretation. Overlapping benign-region frequency is not exact SV allele frequency.

Use observed HPO terms where available. Confirmed-cohort fallback and shared reference HPO terms have explicit provenance, and must not be reported as observed patient symptoms. Native phenotype scores depend on a working AnnotSV phenotype backend; test a known-positive control independently.

Native CNV event classification, gene-level phenotype matches and other SV event groups retain their respective meanings. Do not sum unrelated evidence or compare Genomiser model ranks directly to SV event ranks. Intervening intact genes in inversions are not automatically disrupted. A predicted second hit is not proof of trans phase.

## Validation boundary

Synthetic regressions and rule parsing verify software contracts, not actual caller accuracy, annotation completeness, resource installation or clinical correctness. For a real patient, dry-run the complete DAG with local paths, check callset counts and exact caller links, inspect genotype projection statuses, verify annotation coverage and phenotype control, and independently inspect representative SVs in the original alignments.

The initial integrated evidence table and native phenotype rank use the same conservative AnnotSV matching rules. VEP-only gene associations from the same master SV ID are retained as evidence-only genes, without copying a native split-gene phenotype score from another gene. The sample is identified by its output path; the final table places event rank, source, gene and panel context first. Genomiser rank and scores appear together in their own evidence section. See the [three-view interpretation strategy](SV_PRIORITIZATION_MIGRATION.md#interpretation-strategy-for-hereditary-optic-neuropathy).
