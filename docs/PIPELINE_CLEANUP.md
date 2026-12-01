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
SV network, panel and mitochondrial ranking figures.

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
