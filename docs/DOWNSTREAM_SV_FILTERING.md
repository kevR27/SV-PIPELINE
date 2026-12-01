# Review flags in results.tsv.gz

The results table keeps all SVs. Use `SOURCE=SV` and filter the columns `SIZE_GROUP`, `AF_STATUS`, `GENE_CONTEXT`, `INV_READ_GROUP` and `REVIEW_FLAGS` to review candidates. The usual size cutoff is 1 kb, population AF cutoff is 1%, and inversion support levels are 3 and 5 reads. Missing AF stays missing, not zero. Read support is the maximum reported by one caller, not the sum of overlapping reads. Uncertain or conflicting evidence is flagged. A gene spanned intact by an inversion is not automatically disrupted. No variant is discarded because of these flags, including noncoding, Y or mitochondrial events. These are review checks, not pathogenicity classes.

The settings in SRS and LRS configuration files still control these checks. Existing folders from older runs are not deleted. The former filtered TSVs, JSON manifest and filtering figures are no longer produced.
