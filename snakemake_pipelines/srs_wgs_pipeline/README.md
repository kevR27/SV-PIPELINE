# SRS whole-genome workflow

Configure `config_srs_wgs.yaml` before execution. Use GRCh38 reference resources compatible with the indexed patient BAMs. In auto mode, the configured input root is scanned for immediate numeric or numeric-hyphenated patient directories, each containing exactly one BAM with a sibling `.bam.bai` or `.bai` index. The BAM name may differ from the patient ID. Empty folders are skipped; multiple BAMs stop discovery. For a selected sample, replace `samples: auto` with a mapping such as `samples: {"11446": "/path/to/input/11446"}`; an explicit BAM path is also supported. Check the DeepVariant Apptainer image, configured execution environment, annotation databases and private patient phenotype file.

Also set `candidate_plot_gene_gtf` to your actual reference-matched GTF. The
results rule requires it for panel-wide noncoding review, even when plots are
not requested. The shipped setting is null until configured.

Run from this directory:

```bash
snakemake -s Snakefile_SRS_WGS --configfile config_srs_wgs.yaml -n --cores 32
snakemake -s Snakefile_SRS_WGS --configfile config_srs_wgs.yaml --use-conda --cores 32
```

For a single patient, target the compact review. Snakemake builds the full
results first and keeps both files in the sample directory.

```bash
snakemake -s Snakefile_SRS_WGS --configfile config_srs_wgs.yaml --use-conda --cores 32 /path/to/results/SAMPLE/SAMPLE_top200_clinical_review.tsv.gz
```

The workflow uses DeepVariant for small variants, Manta and Delly for primary SV discovery, SURVIVOR for merging, GRIDSS as additional evidence, and CNVpytor for read-depth CNV evidence. Configured complementary analyses may include ExpansionHunter, MELT, Mutserve and MitoCarta. Annotation, phenotype prioritization and result building use shared components. Genomiser receives an explicitly projected single-patient SV input, not a raw multi-caller genotype matrix.

Inspect the original caller VCFs, integrated master VCF, evidence and genotype projection audit when reviewing a candidate. See the [workflow contracts](../../docs/WORKFLOW.md), [Genomiser setup](../../docs/GENOMISER_PATIENT_WORKFLOW.md) and [primary results guide](../../docs/SV_PRIORITIZATION_MIGRATION.md).
