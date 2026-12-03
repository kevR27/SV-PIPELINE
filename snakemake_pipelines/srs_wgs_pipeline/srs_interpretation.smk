# SRS-specific interpretation after genome-wide calling and annotation.
# Reuses the same research-level interpretation scripts as LRS postprocess.
# No LRS Snakefiles or shared scripts are modified.
#
# The original SRS integrated discovery VCF is never replaced by these tables.
# SV + small-variant pairs from this module are candidate reviews, not
# clinically established compound heterozygosity or SV phasing.

SRS_FINAL_DIR = PATH + "{sample}/gene_discovery/final/"
SRS_LARGE_DEPTH_MIN = int(config.get("srs_large_sv_depth_min_size", 100000))


rule srs_large_sv_depth:
    input:
        sv=rules.sv_gene_effects.output.tsv,
        bins=rules.mosdepth_coverage.output.regions,
        relationship=SCRIPTS + "/sv_gene_relationship.py",
        size_script=SCRIPTS + "/sv_review.py",
        script=SCRIPTS + "/summarize_large_sv_depth.py"
    output:
        summary=SRS_FINAL_DIR + "{sample}_large_sv_depth.tsv",
        bins=SRS_FINAL_DIR + "{sample}_large_sv_depth_bins.tsv"
    params:
        min_size=SRS_LARGE_DEPTH_MIN
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} --candidates {input.sv:q} \
            --coverage {input.bins:q} --min-size {params.min_size} \
            --summary-output {output.summary:q} --bins-output {output.bins:q}
        test -s {output.summary:q}
        test -s {output.bins:q}
        """


rule srs_large_sv_gene_context:
    input:
        sv=rules.sv_gene_effects.output.tsv,
        depth=rules.srs_large_sv_depth.output.summary,
        gene_bed=GENE_BED,
        script=SCRIPTS + "/build_large_sv_gene_context.py"
    output:
        tsv=SRS_FINAL_DIR + "{sample}_large_sv_genes.tsv"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} --candidates {input.sv:q} \
            --depth-summary {input.depth:q} --gene-bed {input.gene_bed:q} \
            --output {output.tsv:q}
        test -s {output.tsv:q}
        """


# A generic HON HPO reference is generated once per SRS results directory.
# Patient-specific HPO remains optional; absence is recorded, not inferred.
rule srs_snv_sv_candidates:
    input:
        vep=rules.vep_small_variants.output.tsv,
        phased=rules.whatshap_phasing.output.phased,
        sv=rules.sv_gene_effects.output.tsv,
        script=SCRIPTS + "/build_snv_sv_candidates.py"
    output:
        tsv=SRS_FINAL_DIR + "{sample}_snv_sv_candidates.tsv"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} --vep {input.vep:q} \
            --phased-vcf {input.phased:q} --sv-candidates {input.sv:q} \
            --output {output.tsv:q}
        test -s {output.tsv:q}
        """

