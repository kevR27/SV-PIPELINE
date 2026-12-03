# Genomiser patient workflow

Genomiser uses the configured Exomiser CLI (15.1.0 and compatible 2512 resources in this workflow), GRCh38 genome data, phenotype data and ReMM. Check the actual installed versions before running. This is separate from the AnnotSV native phenotype backend. Configure the analysis file at `config/genomiser/genome_analysis.yml`.

Obtain the GRCh38 ReMM resource and its matching index from the official release, for example [ReMM v0.4 hg38](https://kircherlab.bihealth.org/download/ReMM/ReMM.v0.4.hg38.tsv.gz). Verify the release checksum and index before use. Configure the private patient profiles TSV using `reference/patient_profiles.template.tsv`; keep patient data outside Git.

Use observed HPO terms in the primary patient query. A confirmed optic-atrophy cohort may use `confirmed_optic_atrophy_cohort: true` only if independently confirmed for that patient group. Never apply the fallback to technical controls. Shared HON reference terms are optional reference assumptions, not documented symptoms. Preserve the phenotype provenance in the output.

## Input and execution

The workflow creates a separate single-patient SV VCF from the original merged SV calls and exact linked caller genotype evidence, then combines it with small variants. The genotype projection audit `sv.genotype_projection.tsv` records available, conflicting or missing evidence; the projected genotype is provisional. Uncertain genotypes remain missing, so absence from Genomiser output does not establish a negative result. The master SV VCF is not overwritten.

Run the appropriate patient results target with the corresponding Snakefile and `--use-conda`. First perform a dry run. To repeat Genomiser only and dependent results, request the explicit sample result target with `--forcerun genomiser_genome`; do not force all upstream discovery jobs.

## Interpretation

Native Genomiser gene/model outputs remain separate from native AnnotSV SV classification and phenotype scores. Matching uses the actual master allele or explicitly recorded deterministic deletion normalization. Unmatched models remain available for review. A genotype-dependent model is not independent clinical confirmation.

See [workflow contracts](WORKFLOW.md) and [results guide](SV_PRIORITIZATION_MIGRATION.md).
