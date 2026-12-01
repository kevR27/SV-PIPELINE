# SV prioritization migration: stage 1

**Keep Monarch human gene–phenotype annotation.** Remove its custom numerical
ranking only after the replacement is validated. The clinical Phenopacket
used by Genomiser is also the source of the positive HPO query for native
AnnotSV phenotype scoring. No new patient phenotype is inferred.

The configured AnnotSV 3.5.10 distribution expects Exomiser REST prioritiser
14.1.0 and the 2406 phenotype resources in its native installation
(see https://github.com/lgmgeo/AnnotSV/blob/master/Makefile).
The separately installed Genomiser 15.1.0 CLI is not proof of a functioning
AnnotSV backend. Consult the matching AnnotSV installer and inspect its
backend/Java configuration; do not substitute incompatible files.

## Validate before replacing the current ranking

From the normal SRS workflow directory or LRS postprocessing directory
(including the archived downstream workflow), request the exact output path
for a completed patient with a known phenotype-matched gene:

    <results>/<sample>/sv/annotsv/phenotype_validation/<sample>.annotsv.tsv

Use the usual Snakefile, configuration and conda options. Start with a
Snakemake dry-run. This uses the existing merged SV VCF and the same
Phenopacket as Genomiser. Archived LRS does not schedule BAM-dependent
calling. The existing production AnnotSV TSV is untouched. Check
the log under logs/annotsv/ and verify a known phenotype-matched gene has
a plausible nonzero native Exomiser score. A positive control is required:
all missing, all invalid, all zero or no split-gene scores cause an explicit
failure of this migration gate. In ordinary production scoring after the
migration, an individual zero or missing score is valid and must be retained.

The validation TSV is a migration-only output, not a second final report.
It will be removed from the workflow after the verified phenotype run
replaces the production AnnotSV annotation.

The next stage uses the published knotAnnotSV ordering for classified CNVs
and a separate, clearly identified review order for unclassified/non-CNV SVs.
Preserve SV IDs, affected genes, gene-specific native phenotype scores,
direct vs proximity evidence, inheritance and caller/AF evidence. Do not copy
an event maximum phenotype score to every affected gene. Unknown is not
zero, and non-CNV SVs do not receive fabricated ACMG CNV classifications.
Retain existing rankings until the replacement preserves all master events
and their gene relationships and passes regression and known-case validation.
