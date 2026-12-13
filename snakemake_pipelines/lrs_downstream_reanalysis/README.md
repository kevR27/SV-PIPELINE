# Archived LRS interpretation without BAM

Use `config.yaml` to set the existing results root, explicit sample IDs and resource paths. Run only on a patient whose required archive inputs are available. For example, with `sample_ids: ["SAMPLE"]`, the sample directory should contain:

- `snp_clair3/SAMPLE.vcf.gz`
- `sv/merged/SAMPLE_merged_SV.vcf.gz`
- `sv/straglr/SAMPLE_straglr.annotated.tsv`
- `gene_discovery/SAMPLE_integrated_SV_gene_analysis.tsv`
- `gene_discovery/SAMPLE_human_gene_phenotypes.tsv`
- `mei/tldr/SAMPLE.tldr.table.txt`
- `phasing_longphase/SAMPLE.longphase.vcf.gz`
- `coverage/binned/SAMPLE.10kb.regions.bed.gz`

The phased small-variant VCF is required for pairing small variants with SVs. LongPhase SV evidence is optional and can be a plain or compressed VCF. An archived secondary mtDNA table is included when present and enabled.

Set `evidence_blacklist_bed` to the difficult-region BED for the archived reference and supply its FASTA index. The final table checks master breakpoints again, including when the saved table predates mask assessment.

Set `candidate_plot_gene_gtf` to your reference-matched GRCh38 GTF in this
configuration or its inherited `original_lrs_config`. This is required by the
results rule even for BAM-free runs. An earlier successful archive audit did
not check it. The audit now requires a nonempty GTF for `--check`; pass the
**same path** as the workflow setting. File presence does not establish genome
build compatibility.

Retain existing indexes and other saved evidence. Verify the archive, then
target the compact review so Snakemake builds and keeps both results tables.

```bash
python ../../scripts/audit_saved_lrs_outputs.py --root /path/to/results --sample SAMPLE \
  --gene-gtf /actual/path/to/reference_matched_annotation.gtf.gz --check
snakemake -s Snakefile --configfile config.yaml -n --cores 32 /path/to/results/SAMPLE/SAMPLE_top200_clinical_review.tsv.gz
snakemake -s Snakefile --configfile config.yaml --use-conda --cores 32 /path/to/results/SAMPLE/SAMPLE_top200_clinical_review.tsv.gz
```

The Genomiser genotype projection depends on saved caller links and original genotype evidence in the integrated table. If those fields are missing, recover evidence from original caller VCFs and annotations before interpreting missing genotype/model output. Never fabricate reads, genotypes or coverage. See [saved evidence recovery](../../docs/SAVED_OUTPUT_REANALYSIS.md).

Optional plotting target: `all_saved_thesis_plots`. The archive workflow does not recreate read-based discovery or methylation from absent BAMs. See [results guide](../../docs/SV_PRIORITIZATION_MIGRATION.md).
