# Python plots

The plotting launcher reads the authoritative sample results table. From the repository root:

```bash
python plots/run_thesis_plots.py --root /path/to/results --sample SAMPLE --platform lrs
```

Use `--platform srs` for short-read results. The launcher selects applicable figures from existing evidence; missing optional evidence is not fabricated. Use `--help` for available resource and plot options.

`plot_results.py` generates results-based figures. Native HPO evidence, SV size distributions, caller support, population evidence and other observations remain separate. Locus figures and modality-specific summaries require the corresponding saved inputs. Historical ranking-table launcher modes are retired.

The normal launcher keeps SV-specific figures on a deduplicated master SV–gene view and passes the full authoritative results to the independent Genomiser reporting summary. This figure separates master SV reporting statuses from unique reported small alleles; neither is a new rank. Candidate displays use native rank category/rank, validated event length, population and depth status, and HPO query provenance (including assumed optic atrophy). Short-read plots distinguish local mosdepth evidence from CNVpytor depth. LRS small-variant phasing QC compares the WhatsHap and LongPhase small-variant VCFs, not an SV VCF. Dry-run does not generate or overwrite the SV view. The SV-only view and rank/category/panel-based plot selection are generated in a temporary working directory and removed automatically after plotting. The default launcher no longer generates the candidate-review worksheets, START_HERE guide, persistent shortlist or full matrix copy. Only actual figure source data are exported. Evidence summaries live in `10_integrated_evidence/`. The standard cleanup can remove legacy copies; editable review files are removed only if byte-identical to their generated counterpart, otherwise preserved.

## Reading the figures

- Landscape and caller plots count unique master SV IDs. Raw caller record totals are separate because callers can report the same event, including paired breakends.
- Gene plots count distinct SV–gene associations. One event affecting several genes can therefore appear in several associations. Gene overlap and panel membership do not establish pathogenicity.
- Population plots distinguish measured AF, measured zero and unavailable AF. The 1% division is a research selection threshold, not a universal disease-frequency cutoff.
- Large-SV depth is a descriptive local comparison from the same BAM. Inspect depth quality and the interior/flank bin counts. A ratio is not an absolute copy-number call or independent confirmation. R depth facets identify the exact event and chromosome, including events with otherwise identical labels.
- Candidate locus views draw only reported event coordinates inside the window. Breakends use a reported endpoint, and insertions remain points even when the inserted sequence is long.
- Phasing QC reports the fraction of complete called heterozygotes with both a phased GT and an explicit PS, with the denominator displayed. Phase-set sizes count those heterozygotes only. This is a conservative completeness metric, not switch-error accuracy. Cis/trans interpretation still requires the same chromosome and phase set; haplotype labels are not parental labels.
- Dominant or recessive inheritance alone does not establish a loss-of-function disease mechanism. Genotype-only compatibility stays under mechanism review; disease-specific allele assessment and ClinGen dosage evidence retain their separate meanings.

The source review did not execute plotting scripts or render patient figures. Labels, overlaps and readability still need inspection on regenerated figures.

## Output cleanup

The native phenotype score is plotted once by `plot_results.py`; the duplicate
R phenotype figure and cross-patient comparison plots have been removed.
Locus, gene-phase and existing assembly figures remain separate readable files.
Image-based candidate cards and repeated GTF/depth subsets are no longer written.
General methylation plots use available LRS methylation data for either sex;
XCI eligibility remains controlled by its own workflow.

For older completed runs, use `scripts/cleanup_sample_outputs.py --standard`
(first without `--delete`) to list removable generated copies. Original calls
and measured coverage are retained for reanalysis.
