# SRS whole-genome workflow

Configure `config_srs_wgs.yaml` before execution. Use GRCh38 reference resources compatible with the indexed patient BAMs. The configured input root and sample discovery must resolve the intended patient directories and BAMs. Check the DeepVariant Apptainer image, configured execution environment, annotation databases and private patient phenotype file.

Run from this directory:

```bash
snakemake -s Snakefile_SRS_WGS --configfile config_srs_wgs.yaml -n --cores 32
snakemake -s Snakefile_SRS_WGS --configfile config_srs_wgs.yaml --use-conda --cores 32
```

Use an explicit output target for a single patient when processing a shared results root:

```bash
snakemake -s Snakefile_SRS_WGS --configfile config_srs_wgs.yaml --use-conda --cores 32 /path/to/results/SAMPLE/SAMPLE_results.tsv.gz
```

The workflow uses DeepVariant for small variants, Manta and Delly for primary SV discovery, SURVIVOR for merging, GRIDSS as additional evidence, and CNVpytor for read-depth CNV evidence. Configured complementary analyses may include ExpansionHunter, MELT, Mutserve and MitoCarta. Annotation, phenotype prioritization and result building use shared components. Genomiser receives an explicitly projected single-patient SV input, not a raw multi-caller genotype matrix.

Inspect the original caller VCFs, integrated master VCF, evidence and genotype projection audit when reviewing a candidate. See the [workflow contracts](../../docs/WORKFLOW.md), [Genomiser setup](../../docs/GENOMISER_PATIENT_WORKFLOW.md) and [primary results guide](../../docs/SV_PRIORITIZATION_MIGRATION.md).
