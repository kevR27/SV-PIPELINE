# Python plots

The plotting launcher reads the authoritative sample results table. From the repository root:

```bash
python plots/run_thesis_plots.py --root /path/to/results --sample SAMPLE --platform lrs
```

Use `--platform srs` for short-read results. The launcher selects applicable figures from existing evidence; missing optional evidence is not fabricated. Use `--help` for available resource and plot options.

`plot_results.py` generates results-based figures. Native HPO evidence, SV size distributions, caller support, population evidence and other observations remain separate. Locus figures and modality-specific summaries require the corresponding saved inputs. Historical ranking-table launcher modes are retired.

The normal launcher keeps SV-specific figures on a deduplicated master SV–gene view and passes a compact streamed reporting view to the independent Genomiser reporting summary. This figure separates master SV reporting statuses from unique reported small alleles; neither is a new rank. Candidate displays use native rank category/rank, validated event length, population and depth status, and HPO query provenance (including assumed optic atrophy). Short-read plots distinguish local mosdepth evidence from CNVpytor depth. LRS small-variant phasing QC compares the WhatsHap and LongPhase small-variant VCFs, not an SV VCF. Dry-run does not generate or overwrite the SV view. The SV-only view and rank/category/panel-based plot selection are generated in a temporary working directory and removed automatically after plotting. The default launcher no longer generates the candidate-review worksheets, START_HERE guide, persistent shortlist or full matrix copy. Only actual figure source data are exported. Evidence summaries live in `14_integrated_evidence/`. The standard cleanup can remove legacy copies; editable review files are removed only if byte-identical to their generated counterpart, otherwise preserved.

## Reading the figures

- Landscape and caller plots count unique master SV IDs. Raw caller record totals are separate because callers can report the same event, including paired breakends.
- Gene plots count distinct SV–gene associations. One event affecting several genes can therefore appear in several associations. Gene overlap and panel membership do not establish pathogenicity.
- Population plots distinguish measured AF, measured zero and unavailable AF. The 1% division is a research selection threshold, not a universal disease-frequency cutoff.
- Large-SV depth is a descriptive local comparison from the same BAM. Inspect depth quality and the interior/flank bin counts. A ratio is not an absolute copy-number call or independent confirmation. R depth facets identify the exact event and chromosome, including events with otherwise identical labels.
- Candidate locus views draw only reported event coordinates inside the window. Breakends use a reported endpoint, and insertions remain points even when the inserted sequence is long.
- Phasing QC reports the fraction of complete called heterozygotes with both a phased GT and an explicit PS, with the denominator displayed. Phase-set sizes count those heterozygotes only. This is a conservative completeness metric, not switch-error accuracy. Cis/trans interpretation still requires the same chromosome and phase set; haplotype labels are not parental labels.
- Dominant or recessive inheritance alone does not establish a loss-of-function disease mechanism. Genotype-only compatibility stays under mechanism review; disease-specific allele assessment and ClinGen dosage evidence retain their separate meanings.

The plotting code is separate from discovery and classification. Patient figures must be inspected after generation; the figures do not constitute clinical diagnoses.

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


## Publication figures (PDF only)

All Python and R figure producers now write **one PDF per figure**, with vector text,
lines and bars and high-resolution raster layers for dense scatter plots. Figure
source TSVs and the run manifest are retained, not duplicate images. Previous
PNG/SVG/PDF outputs from old runs are not deleted automatically.

New output categories: `01_sequencing_quality`, `02_variant_discovery`,
`03_structural_variants`, `04_small_variants`, `05_population_frequency`,
`06_clinical_classification`, `07_phenotype_and_genomiser`,
`08_optic_atrophy_gene_panel`, `09_inheritance_and_phasing`,
`10_mitochondrial_context`, `11_additional_analyses`, `12_candidate_loci`,
`13_candidate_genes`, `14_integrated_evidence`, `15_x_inactivation`.
Only applicable folders receive figures. The R coverage/depth and XCI figures
are linked by the Snakemake plotting target; duplicated R review figures are
no longer default outputs.

### CNV, SNV and Circos

`plot_genome_profiles.py` combines the existing merged SV–gene table, reference
FAI, retained Clair3/DeepVariant VCF and mosdepth bins. It generates:
- CNV spectrum, gene-association burden, local depth ratios, native CNV
  classifications and reported caller-read support where available;
- unique called alternate allele records by type/chromosome/FILTER;
- one multipage PDF of chromosome allele balance and measured relative depth,
  and one multipage PDF of the largest six DEL/DUP/CNVs plus configured loci;
- one Circos PDF with proportional reference chromosome sectors, separate
  measured-depth, heterozygous-genotype fraction and eligible SNV density
  tracks, exact SV interval lanes, insertion points and deduplicated
  breakpoint-pair links;
- approximate locus coverage of panel BED genes, based on existing measured
  100 kb display bins (not exon-level callability).

The allele-balance default selection is PASS, biallelic, complete diploid
nonreference SNVs with QUAL ≥5, GQ ≥20, DP ≥10. ALT read fraction is FORMAT/AD
alternate depth divided by sum of both AD values; missing AD is not imputed.
The heterozygous fraction is genotype-based and requires at least 20 eligible
SNVs per 1 Mb window. High homozygous-alternate fraction or missing heterozygous
calls do **not** establish LOH. Variant-only VCFs omit invariant sites; depth,
mapping, filtering, ploidy and allelic imbalance affect these observations.
Autosomal depth is normalised to the unmasked autosomal mean; sex chromosomes
use their own chromosome means. Neither gives integer copy number.

The Circos display defaults to >=50 kb intervals/insertions and size-less
BNDs with PASS or unspecified master FILTER, known supporting reads ≥3
(missing support retained and disclosed). Optional centromere BED intervals
are indicated on the chromosome sectors. Reciprocal exact coordinate pairs
are drawn once, without implying orientation, a validated complex event or
haplotype reconstruction. MT is too small for the circular layout and remains
in small-variant summaries. Unavailable depth and sparse genotype windows are
grey. No SV interval is artificially widened.

Configuration options (optional; do not affect variant calling):
```yaml
circos_min_sv_length: 50000
circos_min_sv_support: 3
plot_snp_min_qual: 5
plot_snp_min_gq: 20
plot_snp_min_dp: 10
plot_cnv_regions:
  "example_sample":
    - "chr3:1000000-2000000"
```

The launcher also accepts `--cnv-region chr:start-end` (1-based inclusive,
repeatable) and `--circos-min-sv-length`. Native Genomiser gene and variants TSVs
supply score, model, functional consequence, ClinVar and disease-specific ACMG
figures independently of the SV ranking. Panel and care-list association
summaries retain the native clinical context but are not diagnosis counts.
SRS MELT plots use the retained merged mobile-element VCF, where available.

A single streaming extraction pass creates compact temporary plotting views
and excludes unused long pathogenic database annotations. It validates retained
SV–gene evidence and coordinates, but does not replace or revalidate the
authoritative results file. The temporary views are automatically deleted.
