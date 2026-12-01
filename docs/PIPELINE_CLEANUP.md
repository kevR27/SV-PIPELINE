# Pipeline cleanup

## What the pipeline does

1. Call variants across the whole genome.
2. Annotate SVs with AnnotSV and VEP.
3. Use Exomiser phenotype scores for SV review.
4. Use Genomiser for patient-specific variant prioritization.
5. Keep Monarch human gene–phenotype associations and MitoCarta annotations.
6. Bring all useful evidence into a single patient results table.

## What has been removed

Duplicate ranking comparisons, extra panel-only files, ranking stability,
the second Genomiser+CADD run, the optional AlphaGenome analysis, and extra
SV network, panel and mitochondrial ranking figures. Separate filtering folders, figures and filter JSON reports have also been removed; review flags are now in `<sample>_results.tsv.gz`.

## What is not finished

The new SV ranking is a test target, not the production ranking. Do not
remove the old ranking functions until native AnnotSV HPO scoring, the
SV/gene joins, technical/population evidence and the final table are checked.
The remaining old ranking scripts and duplicate intermediate results still
need replacement. Methylation and XCI are not part of the new genetic rank;
they have not been deleted in this cleanup.

## Test results

See [SV ranking setup](SV_PRIORITIZATION_MIGRATION.md). The new test
table is <results>/<sample>/interpretation/sv_rank_test.tsv.gz.
The final production output will use a short name and one clear rank per
review group. Never turn missing annotation into a zero or a benign label.

## New results table

Run `snakemake results` with the usual configuration and conda options, or request the exact output path for a single patient. The shared test target is now `<results>/<sample>/<sample>_results.tsv.gz`. It joins the new SV rank with the existing complete SV evidence by SV ID and gene, then adds reported Genomiser variants and available repeat, MEI and mtDNA records. Every original SV remains represented. Multiple Genomiser models may share the same SV rank; their native model ranks are not variant ranks. Unmatched SV reports remain separate, not counted as new calls. Small variants not reported by Genomiser remain in their genome-wide VCF and VEP files. The new table is not yet a replacement for the existing default workflow; validate it with real patient data first. Methylation and XCI are retained only for confirmed female patients; see XCI_ANALYSIS.md.

The results table also includes the disease hypotheses, second-hit pairs and large-SV gene context. Genomiser gene-model information is linked only by the original rank, gene and inheritance model; a reported SV is matched only when original ID, gene, both coordinates and REF/ALT agree. Keep the two ranks separate. All source VCFs remain unchanged.

## Temporary files

`phenotype_test.tsv` and `sv_rank_test.tsv.gz` are temporary Snakemake outputs. When `<sample>_results.tsv.gz` finishes successfully, Snakemake can remove them. Request an exact test file as a target if you need to inspect it. Keep the original calls, native annotations, patient profiles and logs. Existing files on the server are never deleted by this repository cleanup.

## Results columns

`SV_SIZE_BP`: variant length in base pairs;
`POPULATION_AF`: largest usable matched population allele frequency (a fraction);
`GENE_REGION`: exon, intron or other annotated region; `INVERSION_SUPPORT`:
reported inversion support group; `MAX_CALLER_READS`: highest read count reported
by one caller, not the sum; four check columns describe possible problems, not exclusions.
Genomiser produces its HTML report as well as both native TSVs.

## Results without the old final rank

The `results` target now reads the evidence before the final custom ranking.
It attaches gene effects, depth and second-hit evidence without assigning a
second clinical rank. The second-hit rule uses the original gene-effect table,
not the custom patient-HPO/depth ranking. The old default and plot targets
still depend on the older gene/event annotations and ranks; these are not yet
removed. Confirm the new table on real patient data before switching defaults.

The sample ID is in the results filename, not a repeated column. The Genomiser gene and variant TSVs are joined in the patient results by gene, rank and inheritance model. Keep the native files for now because existing benchmark and plot rules still consume them. The check columns do not assign pathogenicity.

The separate custom patient-HPO similarity script and its SRS/LRS rules are removed. Native AnnotSV phenotype scoring is the new SV phenotype method. The older generic gene ranking and its supporting functions remain until the old plots and default targets are migrated. The Monarch disease reference is retained for its source and disease-level annotations.

## Mitochondrial genes

The separate mitochondrial rank and both ranking TSVs are removed. MitoCarta
annotations stay in the results. `mt_genes.py` adds missing mtDNA gene overlaps
from the gene BED, distinguishes protein/rRNA/tRNA functions, and checks each
breakpoint chromosome separately. Added gene rows keep the event rank, not
another gene's phenotype score. This is linear-coordinate context only, not a
validated circular-mtDNA SV or heteroplasmy analysis. Native mtDNA calls remain.

The results separate `QUALITY_CHECK`, `CLASSIFICATION_CHECK`, `POPULATION_CHECK` and `GENE_DISEASE_CHECK`. A dot means no issue was recorded, not that a variant was validated. Technical quality, classification consistency, population frequency and disease relevance are different questions. A missing single length for a breakend is normal and is not a quality warning. Newly added mtDNA gene rows inherit only agreed event-level evidence, not transcript effects, inheritance or gene phenotype scores. A measured numeric zero is kept. The shared depth support check now lives in `sv_review.py`, so the new results no longer import the old depth ranking module.

## Gene effects without ranking

`sv_gene_effects.py` describes the affected gene, the SV's geometry, inheritance and phase context. The same function now serves depth, large-SV gene context and SNV–SV pair analysis in both workflows. The temporary `<sample>_gene_effects.tsv.gz` replaces the dependency on old ranked candidate tables in these rules. The old candidate-table and ranking rules still exist for older plots and reports; their removal is not complete.

## MitoCarta without a ranking table

MitoCarta now reads the human Monarch phenotype associations directly. It counts distinct core HON HPO IDs for each gene, rather than reading a custom gene ranking. Duplicate source records do not increase that count. MitoCarta membership and known phenotype associations remain evidence, not proof of variant pathogenicity.

## Separate annotation from the old event ranking

The LRS merged evidence and new results now use `annotate_sv_genes.py`. Gene relationships, ClinGen/GenCC/OMIM fields, inheritance, caller support, and population frequency are preserved without calculating the old HON similarity or event rank. Archived candidate tables and plots still invoke the legacy event rank separately. The temporary gnomAD delta must have exactly one unique row index per input row.
