# One human-facing workbook per patient; original TSV/VCF outputs are retained.
# Caller supplies MASTER_REVIEW_SAMPLES and MASTER_REVIEW_PLATFORM ("srs"/"lrs").
MASTER_INTERPRETATION_TARGETS = expand(
    PATH + "{sample}/interpretation/{sample}.master_interpretation.xlsx",
    sample=MASTER_REVIEW_SAMPLES,
)

def master_qc_inputs(wc):
    # SRS has mandatory quality control: wait for it before exporting the
    # patient workbook, or an in-progress run could record missing QC.
    if MASTER_REVIEW_PLATFORM == "srs":
        return [PATH + f"{wc.sample}/qc/{wc.sample}.wgs_qc_summary.tsv"]
    # Archived LRS must never trigger BAM-dependent QC regeneration.
    existing = [
        PATH + f"{wc.sample}/qc/{wc.sample}.dorado_qc.tsv",
        PATH + f"{wc.sample}/qc/{wc.sample}.n50.tsv",
        PATH + f"{wc.sample}/coverage/{wc.sample}.mosdepth.summary.txt",
    ]
    return [file for file in existing if os.path.isfile(file)]


rule master_interpretation:
    input:
        clinical=PATH + "{sample}/gene_discovery/final/{sample}_clinical_candidates.ranked.tsv",
        qc=master_qc_inputs,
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
