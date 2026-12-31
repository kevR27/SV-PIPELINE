# Thesis downstream reporting

This is a separate, read-only consumer of retained SV-PIPELINE results:
**no variant calling, no changes to per-patient results, no merging between patients,
no deletion of existing files**. It supports the sequencing-quality, genome-wide
SV and selected-HON-locus sections of the thesis. The existing OPA1 experimental
workflow remains responsible for MLPA, PCR, amplicon and complex-junction
characterization; this module optionally consumes its *final resolved* junctions
for a separate exploratory architecture analysis.

## 1. Set up on the analysis server

Use Python with the dependencies in requirements.txt, preferably the existing
SV-PIPELINE plotting environment. No conda activation inside the report is needed.

```bash
cd thesis_downstream
cp config.example.yaml config.local.yaml
cp samples.example.tsv samples.local.tsv
# edit both files; remove the fictional example records
python run.py --config config.local.yaml --validate
python run.py --config config.local.yaml
```

Alternatively, use the separate Snakemake entry point (requires Snakemake
installed in the active environment):

```bash
snakemake -s Snakefile --cores 1 --config settings="$PWD/config.local.yaml" -n
snakemake -s Snakefile --cores 1 --config settings="$PWD/config.local.yaml"
```

Snakemake tracks the actual referenced files and code through run_manifest.json.
It is intentionally a small wrapper around the deterministic reporting command,
not a new discovery DAG. If figures are deleted manually, run the Python command
again. A new output directory is recommended when changing the included cohort.
Re-running in a workflow-owned directory reports obsolete prior outputs in
stale_previous_outputs.tsv; it does not delete them. Do not mix reports from
different runs. The completion manifest is only written at successful completion.
The workflow rejects output paths overlapping input files and patient output
directories. Do not commit local manifests, results or clinical data to GitHub.

## 2. Dataset manifest

One row per **sequencing dataset**, not per library or per caller. Two paired
platforms share the same patient_id but have different dataset_id. Do not
include duplicate representations of the same BAM/callset. Specify the actual
available datasets, not the intended recruitment total; amplicon data do not
belong in this manifest.

Required columns:
- dataset_id: unique pseudonymous label.
- patient_id: same pseudonym for both platforms.
- group: e.g. unresolved or OPA1; consistent for a patient.
- platform: srs or lrs.
- strategy: wgs, adaptive_chr or adaptive_locus.
- sample_name: sample prefix used by the existing workflow.
- result_dir: path to the individual patient result directory (or blank with
  explicit results path).

Optional explicit paths override automatic discovery. Paths in the manifest
are relative to its own directory; paths in YAML are relative to the YAML.
If there are multiple candidate files, the workflow stops rather than guessing.

| Column | Default discovery relative to result_dir |
|---|---|
| results | sample_results.tsv.gz (full table, not top200) |
| coverage_summary | coverage/sample.mosdepth.summary.txt |
| global_dist | coverage/sample.mosdepth.global.dist.txt |
| depth_bed | coverage/binned/sample.10kb.regions.bed.gz or coverage/sample.regions.bed.gz |
| small_vcf | snp_clair3/sample.vcf.gz or snp_deepvariant/sample.vcf.gz |
| target_bed | required explicitly for adaptive strategies; BED0 |
| callable_bed | optional externally assessed endpoint-eligible BED0 |
| native_qc | qc/sample.wgs_qc_summary.tsv (SRS) or qc/sample.dorado_qc.tsv (LRS) |
| read_n50_summary | qc/sample.n50.tsv (LRS primary-read length report) |
| cds_thresholds_bed | optional precomputed exact CDS breadth from mosdepth; see below |

The reference FAI must match the aligned GRCh38 reference and the panel BED
must have gene symbols in column 4. Chromosome prefixes are normalized in
reporting. Verify assembly, transcript release, patient identity and resource
provenance at the source. If a selected gene is absent from the panel BED, the
status table reports missing_panel_BED instead of assuming absence of variants.

## 3. Outputs and scope

| Folder | Main outputs |
|---|---|
| 01_coverage | dataset quality, chromosome depth/breadth, gene-body depth, optional exact CDS-breadth table and coverage heatmaps |
| 02_SV_landscape | distinct master SV IDs, SV types/size/chromosome/support/AF summaries, SV–gene associations, observed WGS gene recurrence, optional same-group/platform pairwise coordinate matches |
| 03_SRS_LRS_comparison | within-patient coordinate matches, ambiguous/unmatched/out-of-scope events, per-pair count summary and PDF |
| 04_HON_candidate_genes | selected-locus and native priority rows (including outside panel), selected-locus SNV AD/GT/PS and VAF, status and per-dataset multitrack locus PDFs |
| 05_breakpoint_enrichment | feature overlaps, background audit, optional permutation analysis and PDF |

Native sequencing statistics remain separated by source in native_read_QC.tsv (SRS flagstat-based counts, Dorado read summary and primary BAM read-length/N50 metrics). Their denominators are not interchangeable.

The input_availability.tsv table lists all selected datasets and missing evidence.
Input paths and run parameters remain in the local run_manifest.json. Only
applicable figures are generated. PDFs use vector text/lines and raster dense
SNV dots; there are no duplicate image versions.

### Coverage

Chromosome means and ≥1×/10×/20× breadth use the original mosdepth summary and
distribution, where present. Adaptive targets must be specified. A partly
targeted chromosome has an approximate depth only over target-overlapping bins,
not a whole-chromosome mean. Off-target regions are not negative results.
Gene body depth is a length-weighted average of overlapping **bin means**, not
exact exonic coverage or SV callability. The selected-gene heatmap displays
only fully targeted genes with complete measured bins. Missing data are NA/grey.
A bin containing zero depth is retained as measured zero.

For exact CDS coverage, optionally prepare nonoverlapping CDS unions per gene
from your reference-matched GTF and run a new local **coverage-only** command.
The helper includes the union of coding regions across transcripts, not all
introns or UTRs. For adaptive data supply the real target BED; the intervals
are clipped to the target, so denominators are assessed CDS bases only.

```bash
python prepare_cds_bed.py --gtf /path/to/annotation.gtf.gz \
  --panel-bed /path/to/panel.bed --reference-fai /path/to/GRCh38.fa.fai \
  --output /private/work/panel_cds.bed
# Optional: add --target-bed /path/to/target.bed to the preceding command.
# With mosdepth available locally, use the same appropriate MAPQ/flag policy
# when comparing datasets; this is a new coverage measurement, not discovery.
mosdepth --no-per-base --mapq 20 --by /private/work/panel_cds.bed \
  --thresholds 1,10,20 /private/work/sample_cds /path/to/aligned.bam
```

Set cds_thresholds_bed to sample_cds.thresholds.bed.gz in the manifest.
The report validates BED coordinates, non-overlapping intervals per gene and
ordered threshold counts. It reports exact breadth only for supplied intervals,
not full CDS breadth if the BED was targeted/incomplete. Match GTF symbols to
the panel (aliases need reconciliation before calling). Without this optional
file the core analysis still runs.

### Structural variation

Counts use distinct SOURCE=SV master SV_ID per dataset, **not SV–gene rows**.
Invalid geometry and unknown sizes are retained in master_events.tsv. WGS
counts describe the available master callset; targeted counts require all
reported endpoints to fall in the target. Raw master BND IDs can include both
records of a junction; they are not counts of independent biological events.
Caller support (>=5 vs <5 vs missing) is descriptive, not silent re-filtering.
AF bins use measured population statuses only, and distinguish unknowns; AF
is not within-patient allele fraction.

Observed gene recurrence counts distinct WGS patients within the same
recruitment group and platform. Available WGS patient count is not a callable
denominator or a population prevalence estimate. Shared gene associations are
not necessarily disrupted genes. Optional cross-patient comparison emits
pairwise coordinate candidates, not transitive clusters or allele frequencies.

### Direct SRS–LRS comparison

Only different-platform datasets with the same patient_id are compared.
Common target scope is respected. Default compatibility requires same reported
SV type, corresponding endpoints within 500 bp, reciprocal interval overlap
of at least 0.5 and, where provided, size ratio of at least 0.7 (INS requires
known size). BND endpoint pairs are coordinate-only; orientation and sequence
identity are not proven. Comparisons are mutually unique; one-to-many or
many-to-many candidate sets are explicitly ambiguous. Missing endpoint masks
are unknown; endpoint masks are not SV-type-specific truth sets. Unmatched
records are not false positives or false negatives. The two platforms can
represent the same biological event differently and therefore yield no
coordinate match. Review discordant phenotype-relevant calls manually.
No sensitivity, specificity, validation rate or platform superiority is inferred.

### Candidate loci

All selected-gene rows and existing PRIORITY_REVIEW/GENOMISER_CONTRIBUTING_REVIEW
rows are extracted from full results, with original SOURCE/RESULT_ROW and
separate ranking/evidence fields, not a new clinical classification.
Long sequence strings are abbreviated only in the reporting table; inspect
the original full results for the allele. VAF uses existing PASS biallelic,
diploid nonreference SNVs with QUAL >=5, GQ >=20, DP >=10 and complete AD in
the selected targeted gene body. VAF=ALT AD/(REF AD+ALT AD); phased GT and
PS are retained, but do not establish SV phase. Gene plots use gene-body
coordinates, coverage bins, observed SNV fractions and reported SVs; they
do not establish LOH, absolute copy number or the absence of a variant.
For genome-wide per-patient Circos and detailed caller plots, reuse existing
plots from the original pipeline rather than duplicate them here.

## 4. Optional breakpoint statistical enrichment

This is not required for the main Results. Because the OPA1 cases are selected
for rearrangements involving OPA1, a test of enrichment of OPA1 or HON genes
across this cohort would be circular. Do not pool SRS WGS and targeted LRS
events as a background and do not infer clinical risk.

The exploratory optional module instead asks: *do resolved deletion junctions
overlap a predefined feature more frequently than expected under a conditional
matched-background model?* It can also report descriptive overlaps from
resolved complex or interchromosomal junctions without testing them.

1. Copy junctions.example.tsv and features.example.tsv to private local files.
2. Enter **final sequence-resolved** junction coordinates (1-based positions)
   from the OPA1 investigation, not broad caller-predicted spans. Include all
   resolved junctions descriptively; unit must identify the independent
   patient/family. Unresolved junctions are audited but excluded.
3. For an inferential test, prespecify at most one simple intrachromosomal
   deletion pair per independent unit. Set include_test=yes only for those
   selected before inspecting feature overlap. Order positions ascending.
   event_type=DEL. Use an anchor interval (anchor_start/anchor_end, 1-based
   inclusive) and ascertainment=whole_gene, overlap, or intragenic to preserve
   the OPA1 selection constraint. For exon-specific selection use more
   restrictive backgrounds appropriate to the ascertainment, or keep
   descriptive only.
4. For each tested pair, supply two independently prepared matched eligible
   endpoint BED0 masks (eligible1_bed / eligible2_bed). They must reflect the
   local callable/assessable genomic domain, mapping quality, comparable GC/
   genomic context and relevant ascertainment; exclude unsuitable regions.
   The software does NOT derive these masks or automatically verify their
   biological suitability. The observed pair must itself be eligible. Do not
   match on the feature being tested. Document mask criteria in design_note.
5. Define each feature in a separate BED (RepeatMasker, segmental duplications,
   tandem repeats or prespecified subclasses), from the same reference.
   Set enrichment.enabled=true in config. Descriptive overlap reports both
   endpoints within ±window_bp. The inference retains the exact chromosome and
   distance between endpoints; draws uniformly from positions where both
   matched masks and the anchor constraint are satisfied. Each independent
   unit contributes one "either endpoint overlaps feature" indicator.
6. It reports observed counts, expected simulated counts, observed/expected,
   one-sided Monte Carlo p=(1+#simulated counts >= observed)/(1+permutations)
   and BH-adjusted q across prespecified feature tracks. A zero expected count
   gives unknown ratio. Defaults: 10,000 draws, fixed seed, at least five
   independent units and 100 feasible starts per unit. These are conservative
   operational minima, not proof of adequate power. If any prespecified unit
   is ineligible or too few are available, the test is skipped with an audit.
   No p-values are generated by default.

The null assumes uniform placement among the eligible translated starts and
independence between the selected units. Ascertainment, finite power,
unmodeled correlation, breakpoint uncertainty and the accuracy of manually
prepared masks limit interpretation. Explore robustness to windows and
matched domains and report the prespecified main analysis. No population
risk, confirmed hotspot or specific formation mechanism follows from this.
Use descriptive breakpoint overlaps if matched controls cannot be justified.

## 5. Verification

```bash
python -m unittest discover -s tests -v
```

Tests use fictional chromosomes and patients only. The report was tested with
synthetic retained files; actual sample loading, reference-match checks,
coverage resources and all scientific interpretations must be verified on
the analysis server. MLPA data remain in the dedicated OPA1 workflow, not in
this public code or the cohort-wide WGS recurrence analysis.
