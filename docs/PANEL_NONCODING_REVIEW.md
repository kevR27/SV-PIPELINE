# Panel noncoding review

Set `candidate_plot_gene_gtf` in the SRS or LRS YAML to your existing GRCh38
annotation GTF. Plain `.gtf` and compressed `.gtf.gz` files work. The same file
is used for results and plots; no extra promoter download is required for
this exploratory review. It must match the BAM/FASTA assembly and include
`gene_name`, `transcript_id`, exon coordinates and strand. Gene-only annotation
is insufficient. Chromosome prefixes and known panel-gene aliases are normalized. GTF contigs
absent from the reference FASTA index are not treated as assessed loci. Coordinate checks cannot
prove that two resources use the same genome assembly: verify their provenance.
The archived LRS workflow inherits this setting from its original LRS config.

The shared results rule calls `scripts/panel_regions.py` through
`build_results.py`. It examines **every panel gene**, not only OPA1, and all
annotated transcripts. It reads the small-variant VCF before Genomiser filtering,
existing SV rows, MELT calls and independent TLDR records. It does not rerun
callers, add a disease score, or require RNA, family samples or other assays.
SVs rejected before the existing master table are not rescued by this module.
Independent TLDR records retain the upstream caller filtering.

## Results

The existing `sample_results.tsv.gz` remains the results table. Gene-panel
status and the new region fields sit beside the gene name.

| Field or label | Meaning |
| --- | --- |
| `PANEL_REGION` | Location in the GTF, potentially different between transcripts |
| Promoter window | 2,000 bases upstream of each transcript start, using its strand |
| UTR | Overlap with an explicit GTF UTR feature |
| Near exon | Inside an intron, within 50 bases of an exon |
| Deep intron | Entire call inside an intron, more than 50 bases from both flanking exons |
| Coding exon / Exon | Coding overlap, or exon overlap without a more specific feature |
| `PANEL_TRANSCRIPTS` | Region and matching transcript IDs, so alternative transcripts remain clear |
| `REGION_NOTE` | Location only; effect unknown |
| `READ_DEPTH`, `GENOTYPE_QUALITY`, `REGION_QUALITY` | Available VCF depth/quality; missing values stay missing |
| `SOURCE=PANEL_SMALL` | Noncoding small-variant call not already represented for that gene in Genomiser |
| `SOURCE=PANEL_REGION` | Additional panel-gene location linked to an existing event |
| `SOURCE=PANEL_GENE` | Panel gene missing from the GTF; not assessed |

New small-variant records retain non-reference called alleles, including calls
with failed filters or missing quality. They are **not a rare-variant shortlist**:
filter using the visible quality and available population evidence. An absent
population frequency does not mean rare. Quality labels describe PASS, depth
at least 5 and genotype quality at least 20; these are review thresholds, not
proof of accuracy. Existing mandatory difficult-region assessment is applied
to the new small-variant rows. No HPO-score cutoff is applied to this location
review. Missing genotypes are not converted into variant calls.

Repeated identical small alleles are skipped after their first observation.
The check is independent of the destination row: existing Genomiser records,
linked panel records and new panel records receive the same protection.
Conflicting genotype/FORMAT values, QUAL, FILTER or ALT order stop the build
with both VCF line numbers before final results are written. Reference and
missing-genotype records are included in this duplicate check for panel
noncoding alleles; they are not converted into variant calls.
Exact matching alleles and genes receive the new fields on their existing
Genomiser rows. Linked promoter associations never inherit a different gene's
phenotype score or disease mechanism. The primary SV–gene rows and ranks are
unchanged. Separate callers and differently normalized alleles may still
represent the same event; proximity alone is not used to merge them.

Promoter windows are **predicted search regions**, not experimentally validated
promoters. No enhancer-to-gene link, altered expression or pathogenicity is
inferred. The 50-base boundary is a transparent location convention, not a
splice prediction threshold. A call may be intronic in one transcript and
exonic in another. Structural insertions are located at their insertion point;
inversions and translocations are checked at their breakpoints. Breakpoint
uncertainty and distant regulatory effects are not resolved by these labels.

## Plots

Existing candidate SV locus plots now show a translucent orange promoter
window, transcript direction and `(panel)` beside the target gene where panel
membership is available. The displayed transcript is still the representative
transcript selected by the existing plot; the table covers all transcripts.
Small-variant dots and MEI triangles mark other panel calls in the visible
region; these include calls needing quality review. A promoter outside the
displayed window is not shown.

`sample_panel_regions.pdf` summarizes calls per gene using the existing
blue/orange/green/purple palette, with up to 25 genes per page and no top-gene
cutoff. Genes without noncoding calls are omitted. Counts describe locations,
not diagnoses: a call can appear in several region categories, and independent
caller records can describe the same event. This plot does not replace the
existing SV locus figures or BAM inspection.

VCF DP measures depth at a called site. Neither this review nor its plots
establish full promoter/intron callability; a region with no calls is not a
negative diagnostic result. Use existing coverage outputs for coverage review.

## Running

After setting the GTF path, run your usual results and plotting targets.
Regenerating results reads the original small-variant VCF as well as saved SV
and MEI findings. Keep these inputs if you intend to rerun interpretation.
No tests, workflow runs, patient analysis or plot rendering were performed
while implementing this change.

GTF format reference: https://www.gencodegenes.org/pages/data_format.html
