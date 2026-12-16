# Optional X-chromosome inactivation (XCI) analysis.
#
# This layer is modeled on the read-level logic used by SkewX/Gocuk et al.:
#   native-DNA CpG methylation -> two epiallele clusters (Xa/Xi)
#   + WhatsHap HP/PS read tags -> block-wise skew
#   + folded-binomial maximum-likelihood global skew.
#
# LongPhase supplies phase-consistency QC. Automatic selection screens
# unknown-sex and known-female samples; known males are not scheduled.
# Suitability requires evidence of XX-compatible coverage, heterozygosity,
# both phased haplotypes and native methylation tags.
from female_samples import sample_sexes
import csv

XCI_SEX = sample_sexes(config, SAMPLES)
xci_setting = config.get("xci_samples", "auto")
if xci_setting == "auto":
    XCI_REQUESTED = list(POSTPROCESS_SAMPLES)
elif isinstance(xci_setting, list):
    XCI_REQUESTED = [str(x) for x in xci_setting]
else:
    raise ValueError("xci_samples must be auto or a YAML list (empty disables XCI)")
XCI_SAMPLES = [] if BAM_FREE_DOWNSTREAM else [
    sample for sample in POSTPROCESS_SAMPLES
    if sample in XCI_REQUESTED and XCI_SEX[sample] != "MALE"
]
XCI_UNKNOWN = sorted(set(XCI_REQUESTED) - set(str(x) for x in SAMPLES))
if XCI_UNKNOWN:
    raise ValueError(
        "xci_samples contains sample IDs not present in config samples: "
        + ", ".join(XCI_UNKNOWN)
    )

XCI_CHROM = str(config.get("xci_chrom", "chrX"))
if XCI_SAMPLES and XCI_CHROM != "chrX":
    raise ValueError("The current XCI BED masks and R scripts require GRCh38 chrX naming")
XCI_CPG_ISLANDS_BED = config.get("xci_cpg_islands_bed")
XCI_XIST_PROMOTER_BED = config.get("xci_xist_promoter_bed")
XCI_MIN_CLUSTER_READS = int(config.get("xci_min_cluster_reads", 5))
XCI_MIN_CHRX_COVERAGE = float(config.get("xci_min_chrx_coverage", 15))
XCI_MIN_BLOCK_READS = int(config.get("xci_min_block_reads", 5))
XCI_PHASE_CONCORDANCE_THRESHOLD = float(
    config.get("xci_phase_concordance_threshold", 0.90)
)
XCI_PHASE_MIN_SHARED_SNVS = int(config.get("xci_phase_min_shared_snvs", 3))
XCI_MIN_CHRX_HET_SNVS = int(config.get("xci_min_chrx_het_snvs", 50))
XCI_THRESHOLD_70_30_MINOR = float(
    config.get("xci_threshold_70_30_minor", 0.30)
)
XCI_THRESHOLD_80_20_MINOR = float(
    config.get("xci_threshold_80_20_minor", 0.20)
)
XCI_THRESHOLD_90_10_MINOR = float(
    config.get("xci_threshold_90_10_minor", 0.10)
)
XCI_ORIENTATION_MIN_LOG10_ODDS = float(
    config.get("xci_orientation_min_log10_odds", 1.0)
)
XCI_SENSITIVITY_MIN_READS = ",".join(
    str(x) for x in config.get("xci_sensitivity_min_reads", [5, 8, 10, 15])
)
XCI_METHYLATION_BIN_BP = int(config.get("xci_methylation_bin_bp", 5000000))
XCI_THREADS = int(config.get("xci_threads", min(int(config.get("threads", 8)), 8)))
XCI_MODKIT = config.get("modkitenv", "modkit")
XCI_R_PLOTS = os.path.join(REPO_ROOT, "r_plots")

XCI_CORE_EXCLUDE_BED = config.get(
    "xci_core_exclude_bed",
    os.path.join(REPO_ROOT, "reference", "xci_grch38_core_exclude.bed"),
)
XCI_XIST_EXCLUDE_BED = config.get(
    "xci_xist_exclude_bed",
    os.path.join(REPO_ROOT, "reference", "xci_grch38_xist_exclude.bed"),
)
XCI_ESCAPE_GENES_BED = config.get("xci_escape_genes_bed")

XCI_MODKIT_IO_THREADS = int(config.get("modkit_io_threads", XCI_THREADS))
XCI_MODKIT_SAMPLING_THREADS = int(
    config.get("modkit_sampling_threads", XCI_THREADS)
)
XCI_MODKIT_BGZF_THREADS = int(config.get("modkit_bgzf_threads", XCI_THREADS))

if XCI_SAMPLES and not XCI_CPG_ISLANDS_BED:
    raise ValueError(
        "xci_cpg_islands_bed must be configured when xci_samples is non-empty. "
        "Use a GRCh38 chrX CpG-island BED because the active LRS reference is hg38."
    )

def xci_analysis_targets(wc, include_plots=False):
    """Use a checkpoint so unsuitable samples do not schedule expensive modkit."""
    targets = []
    for sample in XCI_SAMPLES:
        eligibility_file = checkpoints.xci_extract_haplotags.get(sample=sample).output.eligibility
        targets.append(str(eligibility_file))
        with open(str(eligibility_file), newline="") as handle:
            row = next(csv.DictReader(handle, delimiter="\t"))
        if row["XCI_ELIGIBILITY"] == "ELIGIBLE_XX_COMPATIBLE":
            targets.append(PATH + f"{sample}/xci/{sample}_xci_summary.tsv")
            if include_plots:
                targets.append(PATH + f"{sample}/plots/15_x_inactivation/.xci_plots.done")
    return targets


def xci_xist_input(wc):
    return [XCI_XIST_PROMOTER_BED] if XCI_XIST_PROMOTER_BED else []


def xci_xist_arg(wc):
    return (
        shlex.quote(str(XCI_XIST_PROMOTER_BED))
        if XCI_XIST_PROMOTER_BED
        else "NONE"
    )


def xci_exclude_input(wc):
    paths = [XCI_CORE_EXCLUDE_BED]
    # If an explicit XIST-promoter BED is supplied, the clustering script
    # applies the reversed XIST methylation rule. Otherwise mask XIST.
    if not XCI_XIST_PROMOTER_BED:
        paths.append(XCI_XIST_EXCLUDE_BED)
    if XCI_ESCAPE_GENES_BED:
        paths.append(XCI_ESCAPE_GENES_BED)
    return paths


def xci_exclude_arg(wc):
    paths = [str(XCI_CORE_EXCLUDE_BED)]
    if not XCI_XIST_PROMOTER_BED:
        paths.append(str(XCI_XIST_EXCLUDE_BED))
    if XCI_ESCAPE_GENES_BED:
        paths.append(str(XCI_ESCAPE_GENES_BED))
    return shlex.quote(",".join(paths))


checkpoint xci_extract_haplotags:
    wildcard_constraints:
        sample=sample_pattern(XCI_SAMPLES)
    input:
        bam=PATH + "{sample}/phasing/{sample}.phased.bam",
        bai=PATH + "{sample}/phasing/{sample}.phased.bam.bai",
        coverage=PATH + "{sample}/coverage/{sample}.mosdepth.summary.txt",
        phase=PATH + "{sample}/xci/{sample}_whatshap_longphase_phase_summary.tsv",
        script=SCRIPTS + "/extract_xci_haplotags.py",
        qc_script=SCRIPTS + "/calculate_xci_skew.py"
    output:
        reads=PATH + "{sample}/xci/{sample}_chrX_whatshap_reads.tsv.gz",
        summary=PATH + "{sample}/xci/{sample}_chrX_whatshap_haplotag_summary.tsv",
        eligibility=PATH + "{sample}/xci/{sample}_xci_eligibility.tsv"
    params:
        sex=lambda wc: XCI_SEX[wc.sample]
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {PATH}{wildcards.sample}/xci

        python {input.script:q} \
            --bam {input.bam:q} \
            --chrom {XCI_CHROM} \
            --output {output.reads:q} \
            --summary-output {output.summary:q} \
            --coverage {input.coverage:q} --phase-summary {input.phase:q} \
            --clinical-sex {params.sex:q} --min-chrx-coverage {XCI_MIN_CHRX_COVERAGE} \
            --min-chrx-het-snvs {XCI_MIN_CHRX_HET_SNVS} --min-phased-modified-reads {XCI_MIN_BLOCK_READS} \
            --eligibility-output {output.eligibility:q}

        test -s {output.eligibility:q}
        test -s {output.reads:q}
        test -s {output.summary:q}
        """


rule xci_compare_phasing:
    wildcard_constraints:
        sample=sample_pattern(XCI_SAMPLES)
    input:
        whatshap=PATH + "{sample}/phasing/{sample}.phased.vcf.gz",
        whatshap_index=PATH + "{sample}/phasing/{sample}.phased.vcf.gz.tbi",
        longphase=PATH + "{sample}/phasing_longphase/{sample}.longphase.vcf.gz",
        longphase_index=PATH + "{sample}/phasing_longphase/{sample}.longphase.vcf.gz.tbi",
        script=SCRIPTS + "/compare_xci_phasing.py"
    output:
        blocks=PATH + "{sample}/xci/{sample}_whatshap_longphase_phase_blocks.tsv",
        summary=PATH + "{sample}/xci/{sample}_whatshap_longphase_phase_summary.tsv"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {PATH}{wildcards.sample}/xci

        python {input.script:q} \
            --whatshap-vcf {input.whatshap:q} \
            --longphase-vcf {input.longphase:q} \
            --chrom {XCI_CHROM} \
            --blocks-output {output.blocks:q} \
            --summary-output {output.summary:q}

        test -s {output.blocks:q}
        test -s {output.summary:q}
        """


rule xci_modkit_phased_chrX:
    wildcard_constraints:
        sample=sample_pattern(XCI_SAMPLES)
    input:
        bam=PATH + "{sample}/phasing/{sample}.phased.bam",
        bai=PATH + "{sample}/phasing/{sample}.phased.bam.bai",
        ref=REF,
        haplotag_summary=rules.xci_extract_haplotags.output.summary,
        eligibility=rules.xci_extract_haplotags.output.eligibility,
        cache_script=SCRIPTS + "/check_run_cache.py",
        environment=CONDAENV + "modkit.yaml"
    output:
        hp1=PATH + "{sample}/xci/methylation/{sample}.chrX.hp1.5mC.bedmethyl.gz",
        hp2=PATH + "{sample}/xci/methylation/{sample}.chrX.hp2.5mC.bedmethyl.gz",
        combined=PATH + "{sample}/xci/methylation/{sample}.chrX.combined.5mC.bedmethyl.gz"
    log:
        PATH + "{sample}/logs/xci/{sample}.modkit_phased.log"
    threads:
        XCI_THREADS
    conda:
        CONDAENV + "modkit.yaml"
    shell:
        """
        set -euo pipefail

        outdir={PATH}{wildcards.sample}/xci/methylation
        tmpdir="$outdir/.{wildcards.sample}.modkit_phased_tmp"

        mkdir -p "$outdir"
        mkdir -p "$(dirname {log:q})"
        mkdir -p "$tmpdir"

        # Explicit requests for downstream files must not bypass eligibility.
        if ! grep -q 'ELIGIBLE_XX_COMPATIBLE' {input.eligibility:q}; then
            cat {input.eligibility:q} >&2
            exit 1
        fi

        # Check that WhatsHap produced usable chrX haplotags before asking
        # modkit for phased methylation. XCI needs reads from both haplotypes
        # and phase-set information; otherwise hp1/hp2 output will be empty.
        # extract_xci_haplotags.py writes one data row with the fixed columns:
        # chrom, primary_mapped_reads, HP1_reads, HP2_reads,
        # haplotagged_reads, reads_with_PS, haplotag_fraction.
        hp1_reads=$(sed -n '2p' {input.haplotag_summary:q} | cut -f3)
        hp2_reads=$(sed -n '2p' {input.haplotag_summary:q} | cut -f4)
        ps_reads=$(sed -n '2p' {input.haplotag_summary:q} | cut -f6)

        if [[ -z "$hp1_reads" || -z "$hp2_reads" || -z "$ps_reads" ]]; then
            echo "[ERROR] Could not read HP1_reads, HP2_reads or reads_with_PS from {input.haplotag_summary}" >&2
            cat {input.haplotag_summary:q} >&2
            exit 1
        fi

        if (( hp1_reads == 0 || hp2_reads == 0 || ps_reads == 0 )); then
            echo "[ERROR] XCI cannot use {wildcards.sample}: chrX WhatsHap haplotags are insufficient." >&2
            echo "        HP1_reads=$hp1_reads HP2_reads=$hp2_reads reads_with_PS=$ps_reads" >&2
            echo "        Check that the sample is appropriate for XCI and that chrX has enough heterozygous variants for phasing." >&2
            exit 1
        fi

        echo "[XCI] chrX WhatsHap QC: HP1=$hp1_reads HP2=$hp2_reads reads_with_PS=$ps_reads"

        # Reuse a complete temporary phased pileup left by an earlier failed
        # hand-off. This avoids recomputing modkit when only the expected
        # filename suffix caused the previous rule to fail.
        reuse_tmp=0
        tool_binary=$(command -v {XCI_MODKIT:q})
        snapshot="$outdir/.current_modkit_inputs.json"
        manifest="$tmpdir/.completed_run.json"
        python {input.cache_script:q} snapshot --inputs {input.bam:q} {input.bai:q} {input.ref:q} {input.environment:q} "$tool_binary" \
            --content-inputs {input.haplotag_summary:q} \
            --tags-json '{{"chrom":"{XCI_CHROM}","mark":"5mC","cpg":true,"combine_strands":true,"phased":true,"threads":{threads},"io":{XCI_MODKIT_IO_THREADS},"sampling":{XCI_MODKIT_SAMPLING_THREADS},"bgzf_threads":{XCI_MODKIT_BGZF_THREADS}}}' \
            --snapshot "$snapshot"
        if (
            [[ -s "$tmpdir/hp1.bedmethyl.gz" && -s "$tmpdir/hp2.bedmethyl.gz" && -s "$tmpdir/combined.bedmethyl.gz" ]] ||
            [[ -s "$tmpdir/hp1.bed.gz" && -s "$tmpdir/hp2.bed.gz" && -s "$tmpdir/combined.bed.gz" ]]
        ) && python {input.cache_script:q} check --snapshot "$snapshot" --manifest "$manifest"; then
            reuse_tmp=1
            echo "[XCI] Reusing complete phased modkit output already present in $tmpdir"
        fi

        if (( reuse_tmp == 0 )); then
            rm -rf "$tmpdir"
            mkdir -p "$tmpdir"

            # Primary XCI methylation analysis uses 5mCG only, matching the
            # methylation mark used in the published nanopore XCI workflow.
            # --phased partitions the HP-tagged WhatsHap modBAM into HP1/HP2.
            {XCI_MODKIT:q} pileup \
                {input.bam:q} \
                "$tmpdir" \
                --reference {input.ref:q} \
                --region {XCI_CHROM} \
                --cpg \
                --modified-bases 5mC \
                --combine-strands \
                --phased \
                --bgzf \
                --threads {threads} \
                --io-threads {XCI_MODKIT_IO_THREADS} \
                --sampling-threads {XCI_MODKIT_SAMPLING_THREADS} \
                --bgzf-threads {XCI_MODKIT_BGZF_THREADS} \
                --log-filepath {log:q}
        fi

        # modkit versions differ in the compressed phased-output suffix.
        # Some write *.bedmethyl.gz, while modkit 0.6.4 writes *.bed.gz.
        # Both contain bgzip-compressed bedMethyl records, so accept either
        # naming convention and normalize to the pipeline's final filenames.
        if [[ -s "$tmpdir/hp1.bedmethyl.gz" ]]; then
            hp1_src="$tmpdir/hp1.bedmethyl.gz"
        elif [[ -s "$tmpdir/hp1.bed.gz" ]]; then
            hp1_src="$tmpdir/hp1.bed.gz"
        else
            hp1_src=""
        fi

        if [[ -s "$tmpdir/hp2.bedmethyl.gz" ]]; then
            hp2_src="$tmpdir/hp2.bedmethyl.gz"
        elif [[ -s "$tmpdir/hp2.bed.gz" ]]; then
            hp2_src="$tmpdir/hp2.bed.gz"
        else
            hp2_src=""
        fi

        if [[ -s "$tmpdir/combined.bedmethyl.gz" ]]; then
            combined_src="$tmpdir/combined.bedmethyl.gz"
        elif [[ -s "$tmpdir/combined.bed.gz" ]]; then
            combined_src="$tmpdir/combined.bed.gz"
        else
            combined_src=""
        fi

        if [[ -z "$hp1_src" || -z "$hp2_src" || -z "$combined_src" ]]; then
            echo "[ERROR] modkit finished but one or more phased bedMethyl outputs are missing or empty." >&2
            echo "        Accepted names: hp1/hp2/combined.bedmethyl.gz or hp1/hp2/combined.bed.gz" >&2
            ls -lah "$tmpdir" >&2 || true
            echo "        WhatsHap counts before modkit: HP1=$hp1_reads HP2=$hp2_reads PS=$ps_reads" >&2
            exit 1
        fi

        echo "[XCI] modkit phased outputs:"
        echo "      HP1: $hp1_src"
        echo "      HP2: $hp2_src"
        echo "      combined: $combined_src"

        python {input.cache_script:q} complete --snapshot "$snapshot" --manifest "$manifest" \
            --outputs "$hp1_src" "$hp2_src" "$combined_src"

        mv "$hp1_src" {output.hp1:q}
        mv "$hp2_src" {output.hp2:q}
        mv "$combined_src" {output.combined:q}
        rm -rf "$tmpdir"

        test -s {output.hp1:q}
        test -s {output.hp2:q}
        test -s {output.combined:q}
        """


rule xci_cluster_methylation:
    wildcard_constraints:
        sample=sample_pattern(XCI_SAMPLES)
    input:
        bam=PATH + "{sample}/phasing/{sample}.phased.bam",
        cpg=lambda wc: XCI_CPG_ISLANDS_BED,
        haplotags=rules.xci_extract_haplotags.output.reads,
        xist=xci_xist_input,
        exclude=xci_exclude_input,
        script=SCRIPTS + "/xci_cluster_methylation.R"
    output:
        clustered=PATH + "{sample}/xci/{sample}_chrX_clustered_methylation_reads.tsv.gz",
        raw_blocks=PATH + "{sample}/xci/{sample}_chrX_block_skew.raw.tsv.gz"
    params:
        xist=xci_xist_arg,
        exclude=xci_exclude_arg
    threads:
        XCI_THREADS
    conda:
        CONDAENV + "xci.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {PATH}{wildcards.sample}/xci

        Rscript {input.script:q} \
            {wildcards.sample} \
            {input.bam:q} \
            {input.cpg:q} \
            {input.haplotags:q} \
            {output.clustered:q} \
            {output.raw_blocks:q} \
            {XCI_MIN_CLUSTER_READS} \
            {threads} \
            {params.xist} \
            {params.exclude}

        test -s {output.clustered:q}
        test -s {output.raw_blocks:q}
        """


rule xci_calculate_skew:
    wildcard_constraints:
        sample=sample_pattern(XCI_SAMPLES)
    input:
        blocks=rules.xci_cluster_methylation.output.raw_blocks,
        coverage=PATH + "{sample}/coverage/{sample}.mosdepth.summary.txt",
        haplotags=rules.xci_extract_haplotags.output.summary,
        phase=rules.xci_compare_phasing.output.summary,
        phase_blocks=rules.xci_compare_phasing.output.blocks,
        script=SCRIPTS + "/calculate_xci_skew.py"
    output:
        blocks=PATH + "{sample}/xci/{sample}_xci_blocks.tsv",
        summary=PATH + "{sample}/xci/{sample}_xci_summary.tsv",
        sensitivity=PATH + "{sample}/xci/{sample}_xci_sensitivity.tsv"
    params:
        sex=lambda wc: XCI_SEX[wc.sample]
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail

        python {input.script:q} \
            --block-skew {input.blocks:q} \
            --mosdepth-summary {input.coverage:q} \
            --haplotag-summary {input.haplotags:q} --clinical-sex {params.sex:q} \
            --phase-summary {input.phase:q} \
            --phase-blocks {input.phase_blocks:q} \
            --chrom {XCI_CHROM} \
            --min-chrx-coverage {XCI_MIN_CHRX_COVERAGE} \
            --min-block-reads {XCI_MIN_BLOCK_READS} \
            --phase-concordance-threshold {XCI_PHASE_CONCORDANCE_THRESHOLD} \
            --phase-min-shared-snvs {XCI_PHASE_MIN_SHARED_SNVS} \
            --min-chrx-het-snvs {XCI_MIN_CHRX_HET_SNVS} \
            --threshold-70-30-minor {XCI_THRESHOLD_70_30_MINOR} \
            --threshold-80-20-minor {XCI_THRESHOLD_80_20_MINOR} \
            --threshold-90-10-minor {XCI_THRESHOLD_90_10_MINOR} \
            --orientation-min-log10-odds {XCI_ORIENTATION_MIN_LOG10_ODDS} \
            --sensitivity-min-reads "{XCI_SENSITIVITY_MIN_READS}" \
            --blocks-output {output.blocks:q} \
            --summary-output {output.summary:q} \
            --sensitivity-output {output.sensitivity:q}

        test -s {output.blocks:q}
        test -s {output.summary:q}
        test -s {output.sensitivity:q}
        """


rule xci_plot_analysis:
    wildcard_constraints:
        sample=sample_pattern(XCI_SAMPLES)
    input:
        blocks=rules.xci_calculate_skew.output.blocks,
        summary=rules.xci_calculate_skew.output.summary,
        sensitivity=rules.xci_calculate_skew.output.sensitivity,
        phase_blocks=rules.xci_compare_phasing.output.blocks,
        phase_summary=rules.xci_compare_phasing.output.summary,
        hp1=rules.xci_modkit_phased_chrX.output.hp1,
        hp2=rules.xci_modkit_phased_chrX.output.hp2,
        cpg=lambda wc: XCI_CPG_ISLANDS_BED,
        exclude=xci_exclude_input,
        clustered=rules.xci_cluster_methylation.output.clustered,
        haplotags=rules.xci_extract_haplotags.output.reads,
        script=XCI_R_PLOTS + "/plot_xci.R"
    output:
        done=PATH + "{sample}/plots/15_x_inactivation/.xci_plots.done"
    params:
        outdir=lambda wc: (
            PATH + f"{wc.sample}/plots/15_x_inactivation"
        ),
        exclude=xci_exclude_arg
    conda:
        CONDAENV + "r_plot.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir:q}

        Rscript {input.script:q} \
            {input.blocks:q} \
            {input.summary:q} \
            {input.sensitivity:q} \
            {input.phase_blocks:q} \
            {input.phase_summary:q} \
            {input.hp1:q} \
            {input.hp2:q} \
            {input.cpg:q} \
            {params.exclude} \
            {params.outdir:q} \
            {wildcards.sample} \
            {XCI_METHYLATION_BIN_BP} \
            {input.clustered:q} \
            {input.haplotags:q}

        test -s {params.outdir:q}/{wildcards.sample}_xci_block_skew_distribution.pdf
        test -s {params.outdir:q}/{wildcards.sample}_xci_chrX_block_skew.pdf
        test -s {params.outdir:q}/{wildcards.sample}_xci_orientation_log_odds.pdf
        test -s {params.outdir:q}/{wildcards.sample}_xci_haplotype_methylation.pdf
        test -s {params.outdir:q}/{wildcards.sample}_xci_methylation_delta.pdf
        test -s {params.outdir:q}/{wildcards.sample}_xci_sensitivity.pdf
        test -s {params.outdir:q}/{wildcards.sample}_xci_phase_concordance.pdf
        test -s {params.outdir:q}/{wildcards.sample}_xci_plot_manifest.tsv

        touch {output.done:q}
        """


rule xci_analysis:
    input:
        lambda wc: xci_analysis_targets(wc, include_plots=True)
