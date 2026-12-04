# Additional thesis/diagnostic-style analyses.
# This file is included by Snakefile_LRS_postprocess and does not replace
# any existing calling, annotation, ranking, or plotting rule.

DEPTH_BASE_BIN_BP = config.get("depth_base_bin_bp", 10000)
DEPTH_MIN_MAPQ = config.get("depth_min_mapq", 20)
R_TOP_CANDIDATES = config.get("r_plot_top_candidates", 50)
VEP_CACHE_DIR_EXT = config.get("vep_cache_dir")
VEP_ASSEMBLY_EXT = config.get("vep_assembly", "GRCh38")
VEP_CACHE_VERSION_EXT = int(config.get("vep_cache_version", 116))

if not BAM_FREE_DOWNSTREAM:
    lrs_preflight_bam = postprocess_bam
    include: "../common/lrs_bam_preflight.smk"

    rule binned_read_depth:
        input:
            preflight=rules.lrs_bam_preflight.output.tsv,
            bam=postprocess_bam,
            bai=lambda wc: bam_index_path(postprocess_bam(wc))
        output:
            regions=PATH + "{sample}/coverage/binned/{sample}.10kb.regions.bed.gz",
            summary=PATH + "{sample}/coverage/binned/{sample}.10kb.mosdepth.summary.txt"
        params:
            prefix=PATH + "{sample}/coverage/binned/{sample}.10kb",
            bin_bp=DEPTH_BASE_BIN_BP,
            mapq=DEPTH_MIN_MAPQ
        threads:
            8
        conda:
            CONDAENV + "mosdepth.yaml"
        shell:
            """
            set -euo pipefail
            mkdir -p "$(dirname {output.regions:q})"
            mosdepth \
                --threads {threads} \
                --no-per-base \
                --by {params.bin_bp} \
                --mapq {params.mapq} \
                {params.prefix:q} \
                {input.bam:q}
            test -s {output.regions:q}
            test -s {output.summary:q}
            """


rule vep_small_variants:
    input:
        vcf=PATH + "{sample}/phasing_longphase/{sample}.longphase.vcf.gz"
    output:
        txt=PATH + "{sample}/snp_clair3/{sample}.longphase.vep.txt"
    threads:
        4
    conda:
        CONDAENV + "vep.yaml"
    shell:
        """
        set -euo pipefail
        vep \
            --input_file {input.vcf:q} \
            --format vcf \
            --output_file {output.txt:q} \
            --cache \
            --offline \
            --dir_cache {VEP_CACHE_DIR_EXT} \
            --cache_version {VEP_CACHE_VERSION_EXT} \
            --assembly {VEP_ASSEMBLY_EXT} \
            --canonical \
            --flag_pick \
            --symbol \
            --biotype \
            --variant_class \
            --regulatory \
            --allele_number \
            --uploaded_allele \
            --force_overwrite \
            --fork {threads}
        test -s {output.txt:q}
        """


SV_DEPTH_COVERAGE = PATH + "{sample}/coverage/binned/{sample}.10kb.regions.bed.gz"
SMALL_VARIANT_VEP = rules.vep_small_variants.output.txt
PHASED_SMALL_VARIANTS = PATH + "{sample}/phasing_longphase/{sample}.longphase.vcf.gz"
include: "../common/sv_interpretation.smk"


rule r_population_gene_effect:
    input:
        results=PATH + "{sample}/{sample}_results.tsv.gz"
    output:
        pdf=PATH + "{sample}/plots_r/population_gene_effect/{sample}_population_gene_effect.pdf",
        png=PATH + "{sample}/plots_r/population_gene_effect/{sample}_population_gene_effect.png",
        svg=PATH + "{sample}/plots_r/population_gene_effect/{sample}_population_gene_effect.svg"
    params:
        top_n=R_TOP_CANDIDATES,
        mode="population"
    conda:
        CONDAENV + "r_plot.yaml"
    script:
        "../../r_plots/plot_results.R"


rule r_candidate_evidence_heatmap:
    input:
        results=PATH + "{sample}/{sample}_results.tsv.gz"
    output:
        pdf=PATH + "{sample}/plots_r/candidate_evidence/{sample}_candidate_evidence.pdf",
        png=PATH + "{sample}/plots_r/candidate_evidence/{sample}_candidate_evidence.png",
        svg=PATH + "{sample}/plots_r/candidate_evidence/{sample}_candidate_evidence.svg"
    params:
        top_n=R_TOP_CANDIDATES,
        mode="checks"
    conda:
        CONDAENV + "r_plot.yaml"
    script:
        "../../r_plots/plot_results.R"


rule r_hpo_heatmap:
    input:
        results=PATH + "{sample}/{sample}_results.tsv.gz"
    output:
        pdf=PATH + "{sample}/plots_r/hpo/{sample}_hpo_heatmap.pdf",
        png=PATH + "{sample}/plots_r/hpo/{sample}_hpo_heatmap.png",
        svg=PATH + "{sample}/plots_r/hpo/{sample}_hpo_heatmap.svg"
    params:
        top_n=THESIS_TOP_GENES,
        mode="phenotype"
    conda:
        CONDAENV + "r_plot.yaml"
    script:
        "../../r_plots/plot_results.R"


rule r_large_sv_depth:
    input:
        bins=rules.summarize_large_sv_depth.output.bins,
        summary=rules.summarize_large_sv_depth.output.summary,
        genes=rules.build_large_sv_gene_context.output.tsv
    output:
        pdf=PATH + "{sample}/plots_r/large_sv_depth/{sample}_large_sv_depth.pdf",
        png=PATH + "{sample}/plots_r/large_sv_depth/{sample}_large_sv_depth.png",
        svg=PATH + "{sample}/plots_r/large_sv_depth/{sample}_large_sv_depth.svg"
    params:
        top_n=8,
        top_genes=THESIS_TOP_GENES
    conda:
        CONDAENV + "r_plot.yaml"
    script:
        "../../r_plots/plot_large_sv_depth.R"


rule r_sequencing_qc:
    input:
        qc=PATH + "{sample}/qc/{sample}.dorado_qc.tsv",
        n50=PATH + "{sample}/qc/{sample}.n50.tsv"
    output:
        pdf=PATH + "{sample}/plots_r/qc/{sample}_sequencing_qc.pdf",
        png=PATH + "{sample}/plots_r/qc/{sample}_sequencing_qc.png",
        svg=PATH + "{sample}/plots_r/qc/{sample}_sequencing_qc.svg"
    conda:
        CONDAENV + "r_plot.yaml"
    script:
        "../../r_plots/plot_sequencing_qc.R"


def cohort_recurrence_args():
    return " ".join(
        "--sample-input " + shlex.quote(
            sample
            + "="
            + PATH
            + f"{sample}/gene_discovery/{sample}_integrated_SV_gene_analysis.final.tsv.gz"
        )
        for sample in POSTPROCESS_SAMPLES
    )


rule cohort_sv_recurrence:
    input:
        tables=expand(
            PATH + "{sample}/gene_discovery/{sample}_integrated_SV_gene_analysis.final.tsv.gz",
            sample=POSTPROCESS_SAMPLES,
        ),
        script=SCRIPTS + "/build_cohort_sv_recurrence.py"
    output:
        summary=PATH + "cohort_analysis/sv_recurrence.tsv",
        members=PATH + "cohort_analysis/sv_recurrence_members.tsv"
    params:
        sample_args=lambda wc: cohort_recurrence_args()
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {PATH}cohort_analysis
        python {input.script:q} \
            {params.sample_args} \
            --output {output.summary:q} \
            --members-output {output.members:q}
        test -s {output.summary:q}
        test -s {output.members:q}
        """


rule final_thesis_analysis:
    input:
        rules.all_thesis_plots.input,
        expand(PATH + "{sample}/{sample}_results.tsv.gz", sample=POSTPROCESS_SAMPLES),
        GENOMISER_TARGETS
