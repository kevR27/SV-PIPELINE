# One human-facing workbook per patient; original TSV/VCF outputs are retained.
# Caller supplies MASTER_REVIEW_SAMPLES and MASTER_REVIEW_PLATFORM ("srs"/"lrs").
MASTER_INTERPRETATION_TARGETS = expand(
    PATH + "{sample}/interpretation/{sample}.master_interpretation.xlsx",
    sample=MASTER_REVIEW_SAMPLES,
)

rule master_interpretation:
    input:
        clinical=PATH + "{sample}/gene_discovery/final/{sample}_clinical_candidates.ranked.tsv",
        script=SCRIPTS + "/build_master_interpretation.py",
    output:
        workbook=PATH + "{sample}/interpretation/{sample}.master_interpretation.xlsx",
    params:
        platform=MASTER_REVIEW_PLATFORM,
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} \
            --clinical {input.clinical:q} \
            --sample {wildcards.sample:q} \
            --platform {params.platform:q} \
            --output {output.workbook:q}
        test -s {output.workbook:q}
        """
