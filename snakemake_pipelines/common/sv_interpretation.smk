# Shared depth assessment, large-SV gene context and small-variant pairing.
# The workflow selects platform-specific coverage, VEP and phasing inputs.

rule summarize_large_sv_depth:
    input:
        candidates=rules.sv_gene_effects.output.tsv,
        coverage=SV_DEPTH_COVERAGE,
        relationship=SCRIPTS + "/sv_gene_relationship.py",
        size_script=SCRIPTS + "/sv_review.py",
        script=SCRIPTS + "/summarize_large_sv_depth.py"
    output:
        summary=PATH + "{sample}/gene_discovery/final/{sample}_large_sv_depth.tsv",
        bins=PATH + "{sample}/gene_discovery/final/{sample}_large_sv_depth_bins.tsv"
    params:
        min_size=LARGE_SV_DEPTH_MIN_SIZE,
        min_interior_bins=int(config.get("depth_min_interior_bins", 3)),
        min_flank_bins=int(config.get("depth_min_flank_bins", 2))
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} \
            --candidates {input.candidates:q} \
            --coverage {input.coverage:q} \
            --summary-output {output.summary:q} \
            --bins-output {output.bins:q} \
            --min-size {params.min_size} \
            --min-interior-bins {params.min_interior_bins} --min-flank-bins {params.min_flank_bins}
        test -s {output.summary:q}
        test -s {output.bins:q}
        """


rule build_large_sv_gene_context:
    input:
        candidates=rules.sv_gene_effects.output.tsv,
        depth=rules.summarize_large_sv_depth.output.summary,
        gene_bed=GENE_BED,
        script=SCRIPTS + "/build_large_sv_gene_context.py"
    output:
        tsv=PATH + "{sample}/gene_discovery/final/{sample}_large_sv_genes.tsv"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} \
            --candidates {input.candidates:q} \
            --depth-summary {input.depth:q} \
            --gene-bed {input.gene_bed:q} \
            --output {output.tsv:q}
        test -s {output.tsv:q}
        """


rule build_snv_sv_candidates:
    input:
        vep=SMALL_VARIANT_VEP,
        phased=PHASED_SMALL_VARIANTS,
        sv=rules.sv_gene_effects.output.tsv,
        script=SCRIPTS + "/build_snv_sv_candidates.py"
    output:
        tsv=PATH + "{sample}/gene_discovery/final/{sample}_snv_sv_candidates.tsv"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} \
            --vep {input.vep:q} \
            --phased-vcf {input.phased:q} \
            --sv-candidates {input.sv:q} \
            --output {output.tsv:q}
        test -s {output.tsv:q}
        """
