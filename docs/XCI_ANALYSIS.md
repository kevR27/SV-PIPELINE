# X-chromosome inactivation (XCI) analysis

This optional LRS module measures X-chromosome inactivation skew from native-DNA Oxford Nanopore sequencing. It is based on the read-level strategy described by Gocuk et al., Genome Research (2024), "Measuring X-Chromosome inactivation skew for X-linked diseases with adaptive nanopore sequencing" (DOI: 10.1101/gr.279396.124), and on the associated SkewX workflow.

Adaptive sampling is not required for the skew calculation. The published method is applicable to long-read genomic data when there is sufficient chrX coverage. In this repository the analysis uses standard GRCh38 WGS data.

## Biological scope

With `xci_samples: auto`, screen known-female and unknown-sex patients for XX-compatible chrX coverage, heterozygosity and both phased haplotypes with native MM/ML tags. Known males are not selected. The checkpoint writes a per-patient eligibility TSV; unsuitable samples do not schedule phased modkit/XCI. A compatible sample with unknown sex receives a research estimate explicitly labelled as sex unconfirmed, not a clinical sex or karyotype assignment. Genome-wide methylation retains its confirmed-female selection. No patient sex is inferred from sample IDs. The BAM must retain ONT modified-base MM/ML tags. XCI skew is tissue dependent, so blood/saliva/buccal results should not automatically be interpreted as the XCI state of another tissue.

The output is a research measurement of XCI skew. It is not a pathogenicity classification and does not by itself establish whether an X-linked variant is causal.

## Data flow

native-DNA ONT BAM with MM/ML tags
  -> Clair3 SNVs -> WhatsHap phase + haplotag -> read HP/PS labels on chrX
  -> LongPhase SNP/SV phasing -> flip-tolerant phase-consistency QC
  -> CpG-island read-level methylation clustering (NanoMethViz)
       low-methylation epiallele = Xa
       high-methylation epiallele = Xi
       XIST promoter reversed when configured
  -> H1/Xa, H1/Xi, H2/Xa, H2/Xi read counts per phase set
  -> block-wise skew -> folded-binomial maximum-likelihood global skew

The primary estimator is read-level CpG-island methylation linked to read-level haplotypes. Genome-wide/chrX bedMethyl averages are not substituted for this estimator.

## WhatsHap and LongPhase roles

WhatsHap is the primary read-haplotype assignment because the haplotagged BAM provides HP and PS tags for the same reads whose methylation is analyzed.

LongPhase is a second phasing algorithm for consistency QC using the same data;
it is not an independent experiment. Haplotype labels are arbitrary between phase blocks and between phasing tools, so agreement is calculated after allowing each overlapping phase-block pair to be either SAME or FLIPPED. A global requirement that H1 from LongPhase equal H1 from WhatsHap would be biologically incorrect.

## Methylation

The XCI branch uses 5mCG for its primary analysis. modkit pileup --phased also generates chrX HP1 and HP2 bedMethyl files from the WhatsHap-haplotagged modBAM. These tracks remain available for external track inspection/QC. The oriented thesis
plot instead uses each methylation read’s HP and PS tags: aggregate HP1/HP2
pileups cannot distinguish independent phase sets.

The read-level estimator uses NanoMethViz clustering over GRCh38 chrX CpG islands. Only islands with exactly two non-noise methylation clusters with distinct, finite means
contribute Xa/Xi labels. HDBSCAN cluster 0 is noise and is never assigned Xa/Xi. The default minimum cluster size is 5 reads, matching the published SkewX implementation.

For ordinary CpG islands: lower-methylation cluster -> Xa; higher-methylation cluster -> Xi.
The XIST promoter has the opposite methylation relationship and is reversed when xci_xist_promoter_bed is configured.

## Folded skew

H1_Xa_skew = (H1_Xa + H2_Xi) / (H1_Xa + H1_Xi + H2_Xa + H2_Xi)

Because H1/H2 orientation is arbitrary between phase blocks, the global estimator folds each block around 0.5 and fits the folded-binomial likelihood.

Interpretation:
P = 0.50 -> balanced XCI
P = 0.20 -> approximately 80:20 major:minor XCI
P = 0.10 -> approximately 90:10 major:minor XCI
P approaches 0 -> increasingly extreme skew

A read is counted once per phase block. Reads assigned opposite epialleles by
different CpG islands are dropped rather than assigned arbitrarily; this consensus
rule is a modification of the published workflow.

The continuous GLOBAL_FOLDED_SKEW_P and XCI_MAJOR_MINOR_RATIO should be reported. Threshold labels in the pipeline are descriptive QC/reporting labels, not clinical decision thresholds.

## Configuration

In snakemake_pipelines/lrs/config_lrs.yaml use xci_samples: auto to screen eligible patients or an explicit list ([] disables XCI), and provide a GRCh38 chrX CpG-island BED. xci_xist_promoter_bed is optional but recommended for correct XIST promoter orientation.

## Reference files: CpG islands and XIST promoter

The XCI workflow requires a GRCh38 chrX CpG-island BED. The recommended source is
the UCSC Genome Browser hg38 `cpgIslandExt` table because the workflow follows
the CpG-island methylation strategy used by SkewX. The SkewX publication/workflow
also uses UCSC CpG-island annotation for the X chromosome.

A reproducible server-side download can be made as follows:

```bash
mkdir -p reference/xci

wget \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz \
  -O reference/xci/hg38.cpgIslandExt.txt.gz

gzip -dc reference/xci/hg38.cpgIslandExt.txt.gz \
  | awk 'BEGIN{OFS="\t"} $2=="chrX" {print $2,$3,$4,$5}' \
  | sort -k1,1 -k2,2n \
  > reference/xci/hg38_chrX_cpg_islands.bed
```

The UCSC database dump contains an initial `bin` column, so the BED coordinates
are taken from columns 2-4: chromosome, chromStart and chromEnd. UCSC coordinates
are already 0-based, half-open and therefore compatible with BED format.

Check the result before using it:

```bash
head reference/xci/hg38_chrX_cpg_islands.bed
wc -l reference/xci/hg38_chrX_cpg_islands.bed
```

Then configure:

```yaml
xci_cpg_islands_bed: "/DATA/casadei7/tools/SV-PIPELINE-main_v3/reference/xci/hg38_chrX_cpg_islands.bed"
```

### XIST promoter BED

The XIST-specific interval is optional for running the workflow, but it is
biologically useful because XIST has the opposite methylation relationship from
ordinary X-linked promoter CpG islands.

For ordinary promoter CpG islands:

```text
lower methylation cluster  -> Xa
higher methylation cluster -> Xi
```

For the XIST P2 differentially methylated CpG island:

```text
lower methylation cluster  -> Xi
higher methylation cluster -> Xa
```

This XIST interval is not present in the standard UCSC `cpgIslandExt` chrX
subset because the published XIST P2 region is an intermediate-density CpG
island defined with more relaxed CpG-island criteria.

Chapman et al. (2014) show the human XIST P2 CpG-island boundaries in hg19 as
approximately chrX:73,070,847-73,071,444 in genomic position coordinates.
Because BED uses a 0-based start, first represent the published hg19 interval as:

```text
chrX    73070846    73071444    XIST_P2_intermediate_CpG_island
```

Do not guess the GRCh38 coordinates manually for production use. Convert this
published hg19 interval with UCSC liftOver:

```bash
mkdir -p reference/xci/liftover
cd reference/xci/liftover

wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver
chmod +x liftOver

wget \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz

printf "chrX\t73070846\t73071444\tXIST_P2_intermediate_CpG_island\n" \
  > XIST_P2.hg19.bed

./liftOver \
  XIST_P2.hg19.bed \
  hg19ToHg38.over.chain.gz \
  XIST_P2.hg38.bed \
  XIST_P2.unmapped.bed

cat XIST_P2.hg38.bed
cat XIST_P2.unmapped.bed
```

The GRCh37 and GRCh38 RefSeq XIST loci differ by an overall +780,165 bp offset
at both annotated ends, so an unchanged local mapping would be expected near
GRCh38 chrX:73,851,012-73,851,609 in 1-based genomic coordinates
(approximately BED chrX:73851011-73851609). The liftOver result is authoritative
and should be used instead of the expected coordinates.

Copy the successful lifted row to:

```text
reference/xci/hg38_XIST_P2_CpG_island.bed
```

The standard UCSC chrX CpG-island input does not contain this intermediate-density
P2 island. Therefore the lifted XIST interval must also be appended to the CpG
clustering input; otherwise `xci_xist_promoter_bed` has nothing to reverse:

```bash
cat \
  reference/xci/hg38_chrX_cpg_islands.bed \
  reference/xci/hg38_XIST_P2_CpG_island.bed \
  | sort -k1,1 -k2,2n -k3,3n \
  | uniq \
  > reference/xci/hg38_chrX_cpg_islands.with_XIST_P2.bed
```

Configure both files:

```yaml
xci_cpg_islands_bed: "/DATA/casadei7/tools/SV-PIPELINE-main_v3/reference/xci/hg38_chrX_cpg_islands.with_XIST_P2.bed"
xci_xist_promoter_bed: "/DATA/casadei7/tools/SV-PIPELINE-main_v3/reference/xci/hg38_XIST_P2_CpG_island.bed"
```

If `xci_xist_promoter_bed` is left null, the global XCI analysis still runs.
The missing file affects only the XIST-specific reversed methylation assignment;
it does not disable haplotagging, methylation clustering at the other chrX CpG
islands, block-wise skew calculation, the folded-binomial global estimate, or
the other XCI QC outputs.

## XCI thesis plots

The XCI plotting branch is implemented in `r_plots/plot_xci.R` and is called
by the `xci_plot_analysis` Snakemake rule. Plots are generated only for
samples listed in `xci_samples`.

All XCI figures are written to:

```text
<sample>/plots/15_x_inactivation/
```

Each figure is saved as PDF, SVG and PNG.

### 1. XCI block-skew distribution

```text
<sample>_xci_block_skew_distribution.pdf
```

This is the main summary plot of the XCI estimate. It shows the distribution of
folded block-level skew, weighted by informative read count. The vertical
dotted line at 0.5 represents balanced XCI and the dashed line is the fitted
global `GLOBAL_FOLDED_SKEW_P`.

Interpretation:

```text
P = 0.50 -> approximately 50:50, balanced
P = 0.40 -> approximately 60:40
P = 0.20 -> approximately 80:20
P = 0.10 -> approximately 90:10
P -> 0    -> increasingly strong skew
```

The continuous estimate and `XCI_MAJOR_MINOR_RATIO` should be reported rather
than relying only on the descriptive threshold label.

### 2. XCI along chromosome X

```text
<sample>_xci_chrX_block_skew.pdf
```

This plot places informative phase blocks along chrX. The x-axis is genomic
position in Mb and the y-axis is `H1_Xa_SKEW`.

```text
H1_Xa_SKEW > 0.5 -> H1 is preferentially assigned as Xa
H1_Xa_SKEW < 0.5 -> H2 is preferentially assigned as Xa
H1_Xa_SKEW = 0.5 -> balanced or unresolved orientation
```

Point size reflects the number of informative reads in the block. H1/H2 labels
are local phase labels and may flip between phase blocks.

### 3. Confidence in Xa/Xi orientation

```text
<sample>_xci_orientation_log_odds.pdf
```

This figure plots `LOG10_ODDS_H1_XA_VS_H2_XA` along chromosome X; point size shows the number of informative
reads per phase block.

```text
 0  -> equal orientation support
+1  -> at least 10:1 support for H1 as preferential Xa
+2  -> at least 100:1 support for H1 as preferential Xa
-1  -> at least 10:1 support for H2 as preferential Xa
-2  -> at least 100:1 support for H2 as preferential Xa
```

These are orientation likelihoods and must not be interpreted as pathogenicity
probabilities.

### 4. Haplotype-specific chrX methylation

```text
<sample>_xci_haplotype_methylation.pdf
```

This plot joins CpG-island methylation to each read's WhatsHap HP/PS tags and
then to the orientation of that exact phase set. The default display uses 5-Mb
bins and weights each read–CpG-island mean equally. It does not weight by the
number of cytosines and is not a percentage of cells.

Blue shows the locally major-active haplotype; orange shows the locally
major-inactive haplotype. These are preferential states in a mixed-cell sample,
not pure Xa and Xi populations. Ordinary CpG islands are used; reversed XIST
promoter islands are omitted from this plot. Only blocks passing phase QC,
orientation support and sample eligibility contribute.

The separate `xci_methylation_delta` figure shows major-inactive minus
major-active methylation in percentage points. A positive value means higher
methylation on the major-inactive haplotype. Both figures use the same data that
helped estimate orientation, so they are descriptive QC, not independent
validation of skew. The associated TSVs include observation/read/island/block
counts so that a smooth-looking line does not hide sparse data.

### 5. WhatsHap versus LongPhase phase concordance

```text
<sample>_xci_phase_concordance.pdf
```

This is a phasing QC plot. It displays the flip-tolerant concordance between
overlapping WhatsHap and LongPhase phase blocks. For a readable WGS figure,
the 30 pairs with most shared SNVs are displayed; the full input TSV is retained
and the subtitle states how many pairs were plotted. H1/H2 labels are arbitrary
between the two phasing methods using the same reads, so phase-block orientation is allowed to
flip before concordance is assessed. Colours follow the configured concordance
and shared-SNV thresholds; a perfect match based on one SNV remains a review
pair. Pair-level QC is not identical to the aggregated per-WhatsHap-block QC
used by the estimator.

### 6. Sensitivity to read and phase-QC thresholds

The separate `xci_sensitivity` figure compares the folded minor-X estimate at
5, 8, 10 and 15 reads per block by default, with and without phase-QC filtering.
A large change means the result depends on these choices and needs review;
it is not evidence that the preferred threshold is the one yielding more skew.

### Recommended thesis use

For the main thesis results, the most informative figures are usually:

```text
xci_block_skew_distribution
xci_chrX_block_skew
xci_haplotype_methylation
```

The orientation-log-odds and WhatsHap/LongPhase concordance plots are useful as
supporting QC figures unless they reveal a biologically important feature.

The XCI result does not by itself identify whether a disease-associated allele
is preferentially active or inactive. For an X-linked candidate SV, the
candidate must first be phased to HP1 or HP2 and then linked to the inferred
Xa/Xi orientation of that haplotype.

## Main outputs

<sample>/xci/
  <sample>_chrX_whatshap_reads.tsv.gz
  <sample>_chrX_whatshap_haplotag_summary.tsv
  <sample>_whatshap_longphase_phase_blocks.tsv
  <sample>_whatshap_longphase_phase_summary.tsv
  <sample>_chrX_clustered_methylation_reads.tsv.gz
  <sample>_chrX_block_skew.raw.tsv.gz
  <sample>_xci_blocks.tsv
  <sample>_xci_summary.tsv
  methylation/<sample>.chrX.hp1.5mC.bedmethyl.gz
  methylation/<sample>.chrX.hp2.5mC.bedmethyl.gz
  methylation/<sample>.chrX.combined.5mC.bedmethyl.gz

Static thesis figures are written under <sample>/plots/15_x_inactivation/ as PDF, SVG and 300-dpi PNG.

## Running

After the upstream LRS update has generated WhatsHap/LongPhase phasing and mosdepth coverage, run:

snakemake --snakefile Snakefile_LRS_postprocess --configfile config_lrs.yaml --use-conda --conda-prefix /home/casadei7/snakemake_envs/envs/ --cores 32 xci_analysis

Add -n -p first for a dry run. The default postprocess target now includes the eligibility report and XCI estimates for suitable samples. all_thesis_plots and xci_analysis include XCI plots for suitable samples.

## QC and limitations

The analysis reports chrX coverage, haplotagged-read counts, informative CpG islands/phase blocks, and flip-tolerant WhatsHap/LongPhase concordance.

A sample can legitimately have no estimate when chrX coverage is low, too few reads are haplotagged, CpG islands do not form two interpretable methylation clusters, or too few islands overlap informative phase blocks.

XCI is tissue specific. A skew measured in blood, saliva, or buccal DNA should not automatically be extrapolated to retina, optic nerve, or another tissue.

The numerical fit includes exact P=0 (complete skew) and P=0.5 (balanced)
boundaries. Blocks containing only one informative read cannot identify P;
they must not produce an arbitrary estimate. Negative, fractional or missing
Xa/Xi counts and repeated phase-set identifiers are rejected.

The reported profile CI and balanced-XCI likelihood-ratio p-value are model-based.
The p-value uses an approximate asymptotic boundary correction. Dependence
between reads/blocks, few informative blocks, methylation-clustering errors,
X-copy-number abnormalities and tissue mixture can invalidate their calibration.
The fit is useful research evidence; patient-specific and orthogonal validation
are still needed. A numeric estimate may be retained when sample QC requires
review, but every plot displays that QC status and such blocks are not used for
the oriented methylation plot.
