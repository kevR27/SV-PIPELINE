# Genomiser patient workflow

Genomiser uses the configured Exomiser CLI (15.1.0 and compatible 2512 resources in this workflow), GRCh38 genome data, phenotype data and ReMM. Check the actual installed versions before running. This is separate from the AnnotSV native phenotype backend. Configure the analysis file at `config/genomiser/genome_analysis.yml`.

Obtain the GRCh38 ReMM resource and its matching index from the official release, for example [ReMM v0.4 hg38](https://kircherlab.bihealth.org/download/ReMM/ReMM.v0.4.hg38.tsv.gz). Verify the release checksum and index before use. Configure the private patient profiles TSV using `reference/patient_profiles.template.tsv`; keep patient data outside Git.

Use observed HPO terms in the primary patient query. A confirmed optic-atrophy cohort may use `confirmed_optic_atrophy_cohort: true` only if independently confirmed for that patient group. Never apply the fallback to technical controls. Shared HON reference terms are optional reference assumptions, not documented symptoms. Preserve the phenotype provenance in the output.

## Input and execution

The workflow creates a separate single-patient SV VCF from the original merged SV calls and exact linked caller genotype evidence, then combines it with small variants. The genotype projection audit `sv.genotype_projection.tsv` records available, conflicting or missing evidence; the projected genotype is provisional. Uncertain genotypes remain missing, so absence from Genomiser output does not establish a negative result. The master SV VCF is not overwritten.

For archived caller records, projection checks the reported genotype quality and caller-specific depth against the current discovery settings. A passing reference-only call is retained as conflicting evidence when another caller reports an alternate genotype. A small-variant VCF labelled with a different numeric patient ID stops the run. For caller-generated sample names, verify the original label in the Genomiser manifest.

Run the appropriate patient results target with the corresponding Snakefile and `--use-conda`. First perform a dry run. To repeat Genomiser only and dependent results, request the explicit sample result target with `--forcerun genomiser_genome`; do not force all upstream discovery jobs.

## Interpretation

Native Genomiser gene/model outputs remain separate from native AnnotSV SV classification and phenotype scores. Matched models are summarized on one primary SV–gene row; all native model records remain in the Genomiser reports. The native model rank is shown only in the Genomiser evidence section, not in the primary SV prioritization block. Matching uses the actual master allele or explicitly recorded deterministic deletion normalization. Unmatched models remain available for review. A genotype-dependent model is not independent clinical confirmation.

See [workflow contracts](WORKFLOW.md) and [results guide](SV_PRIORITIZATION_MIGRATION.md).

## Active HON research analysis

The existing `config/genomiser/genome_analysis.yml` is the single active settings file. Global AF, AR compound heterozygous AF and X-linked recessive compound heterozygous AF are now 1% (previously 2%). Other inheritance thresholds and frequency sources remain unchanged. The hiPhive cutoff is 0.65 (upstream baseline 0.501). This is an uncalibrated research threshold. Compare known-positive recovery and previously retained SVs using the earlier settings in Git history. Do not blanket-exclude intronic or synonymous consequences. PPI remains enabled for discovery. In Exomiser 15.1.0, hiPhive takes the maximum of its direct/model-organism phenotype score and PPI-derived score, so raising the cutoff reduces weak overall matches, not exclusively weak PPI associations; `hiPhivePrioritiser: {runParams: 'human,mouse,fish'}` is an optional sensitivity analysis, not a default. A global `qualityFilter` applies VCF QUAL to all variants, not read depth; mixed caller SV QUAL may be missing or incomparable, so use caller-specific SV QC. `COMBINED` is not a valid PriorityType in 15.1.0; the native combined score can be used to filter reported models for review, not as proof of individual variant pathogenicity.

Exomiser 15.1.0 accepts symbolic SVs and sufficiently large sequence-resolved variants directly. No enable-SV setting is needed. Its [structural variant prioritization documentation](https://exomiser.readthedocs.io/en/stable/sv_prioritisation.html) describes combined SV/small-variant analysis. In the 15.1.0 implementation, missing GQ/DP/AD do not themselves fail the allele-balance filter, so retain that filter for the small-variant stream and independent SV caller QC. Breakend annotation is disabled in this version. Do not relabel BND as DEL/DUP. Structural frequency and pathogenicity data are retrieved through dedicated SV databases, not by treating SVs as SNVs. Noncoding pathogenicity filtering can remove SVs classified as noncoding when relevant scores are unavailable; to investigate a missed known SV, compare a separate joint run with `pathogenicityFilter: {keepNonPathogenic: true}`, retaining the frequency and genotype checks. This broadens small-variant recall as well; do not make it the default without benchmarking.

The results field `GENOMISER_EVENT_REPORT_STATUS` and per-SV-type coverage counts distinguish matched events, reported IDs needing allele/gene reconciliation, unsupported breakends, missing projected genotype, and other nonreported events. These are reporting statuses, not exact filter rejection reasons. Native Genomiser output still includes noncontributing variants for audit; filter `GENOMISER_CONTRIBUTING` in review rather than deleting the master records.
