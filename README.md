# SV-PIPELINE

Single-patient structural variant discovery and interpretation for short-read (SRS) and long-read (LRS) whole-genome sequencing, with particular relevance to hereditary optic neuropathy (HON).

## Workflow entry points

| Workflow | Directory under snakemake_pipelines | Snakefile |
|---|---|---|
| LRS discovery | lrs | Snakefile_LRS_update |
| LRS interpretation | lrs | Snakefile_LRS_postprocess |
| SRS discovery and interpretation | srs_wgs_pipeline | Snakefile_SRS_WGS |
| Archived LRS interpretation without BAM | lrs_downstream_reanalysis | Snakefile |

Use the configuration in the corresponding directory. Set the sample selection, absolute reference and resource paths, and private phenotype inputs before running. LRS accepts a sample-ID-to-input-directory mapping; SRS accepts the same mapping or discovers numeric patient directories under `input_root` in auto mode. Each selected input directory must contain exactly one BAM with a sibling `.bam.bai` or `.bai` index (BAM filenames need not match sample IDs). Discovery is not recursive. If a folder contains multiple BAMs, specify the original alignment explicitly instead of guessing. Normal LRS postprocessing resolves a sample BAM only when its binned-depth job needs to run. Archived BAM-free reanalysis uses saved coverage and does not discover BAMs. Start with a dry run (`-n`), then execute using the same configuration and `--use-conda`. Run LRS discovery before LRS interpretation when starting with reads. For archived data, follow the archive guide below.

## Primary output

`<results>/<sample>/<sample>_results.tsv.gz`

The results table preserves master SV identities and associated genes, native AnnotSV classifications and phenotype evidence, independent biological and technical checks, and Genomiser findings. Each primary SV–gene association appears once, with matched Genomiser models summarized and original native reports retained. SV event ranks and Genomiser model ranks are distinct and shown in separate evidence sections. Follow the [three-view HON interpretation strategy](docs/SV_PRIORITIZATION_MIGRATION.md#interpretation-strategy-for-hereditary-optic-neuropathy). A missing value is not a negative result. Review candidates in the context of original VCFs, caller support, phenotype provenance and independent clinical evidence; this is a research pipeline, not a validated diagnostic report.

Original callsets and evidence tables remain available. No cross-patient ranking is needed.

## Clean up a completed BAM run

Wait for the requested discovery, interpretation and plot jobs to finish. For LRS this includes the postprocessing workflow that writes `<sample>_results.tsv.gz`. From the repository root, preview the selected paths and estimated space for one sample, then repeat with `--delete` to remove them.

```bash
python scripts/cleanup_sample_outputs.py --platform lrs /path/to/results/11446
python scripts/cleanup_sample_outputs.py --platform lrs /path/to/results/11446 --delete
```

Use `--platform srs` for short reads. Pass the individual sample folder. Each listed work directory is removed with its contents, so keep personal review files outside those directories. Only use the deletion command once all jobs writing to this sample have stopped.

| Selected working files | Retained for interpretation |
|---|---|
| Genomiser staging VCFs and sort files, SV merge scratch and redundant DELLY BCF | Final patient table, original callsets, filtered caller evidence, exact combined Genomiser input, reports and genotype audit |
| LRS Clair3 temporary directory and byte-identical copy of its VCF, cuteSV work directory | Sample-named Clair3 VCF and index, phased BAM and VCFs, depth bins, methylation, repeat evidence and archived interpretation inputs |
| SRS DeepVariant intermediate directory, Manta workspace, completed MELT family work directories, plain copies of the GRIDSS and integrated SV VCFs | Caller VCFs and indexes, Manta results, GRIDSS assemblies, CNVpytor database, population annotations, QC and plots |

The script reads the compressed results through to the end and checks the sample and analysis platform in the Genomiser manifest. It skips work whose expected saved output is absent or whose contents are newer than the results table. Skipped paths appear in the preview. Rerunning a caller can recreate its working files.

## Current guides

- [Workflow stages and evidence contracts](docs/WORKFLOW.md)
- [Results and native SV prioritization](docs/SV_PRIORITIZATION_MIGRATION.md)
- [SRS setup and execution](snakemake_pipelines/srs_wgs_pipeline/README.md)
- [BAM-free LRS execution](snakemake_pipelines/lrs_downstream_reanalysis/README.md)
- [Genomiser resources and patient phenotypes](docs/GENOMISER_PATIENT_WORKFLOW.md)
- [Saved evidence recovery](docs/SAVED_OUTPUT_REANALYSIS.md)
- [Allele assessment](docs/ALLELE_ASSESSMENT.md)
- [AnnotSV availability](docs/ANNOTSV_AVAILABILITY.md) and [gene reference repair](docs/ANNOTSV_GENE_REFERENCE_REPAIR.md)
- [HON reference logic](docs/HPO_REFERENCE_LOGIC.md), [inversion interpretation](docs/INVERSION_INTERPRETATION.md), [XCI analysis](docs/XCI_ANALYSIS.md)
- [Python plots](plots/README.md) and [R plots](r_plots/README.md)

Historical implementations are available in Git history, not in the active workflow.

## Validation

Run `python -m unittest discover -s tests -v` from the repository root. CI covers synthetic integration, Python/R plots and workflow parsing. A real-sample dry run, resource installation checks, a known-positive AnnotSV phenotype control, and execution on the analysis server are required before relying on biological results.

## Repository maintenance

See [repository-wide dependency audit](docs/REPOSITORY_AUDIT.md) for active workflows, retained maintenance utilities, removed artifacts and resource requirements. The original source panel workbook `PANEL_OA/gene_panel.xlsx` is retained for provenance; analysis uses the text/BED panel resources. New discovery requires a real reference-matched difficult-region mask configured in `evidence_blacklist_bed`.
