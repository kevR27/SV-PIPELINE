# Reuse the alignment validation already used by SRS, without paired-read
# or Illumina-specific resource checks. Included only in BAM-based LRS runs.
rule lrs_bam_preflight:
    input:
        script=SCRIPTS + "/preflight_srs_wgs.py",
        reference=REF,
        reference_index=REF + ".fai",
        bam=lrs_preflight_bam,
        bai=lambda wc: bam_index_path(lrs_preflight_bam(wc))
    output:
        tsv=PATH + "{sample}/qc/lrs_preflight.tsv",
        json=PATH + "{sample}/qc/lrs_preflight.json"
    params:
        expected_sm=lambda wc: expected_bam_sm(config, wc.sample)
    log:
        PATH + "{sample}/logs/qc/lrs_preflight.log"
    conda:
        CONDAENV + "qc.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} --platform lrs --sample-id {wildcards.sample:q} --expected-sm {params.expected_sm:q} --reference {input.reference:q} --bam {input.bam:q} --bai {input.bai:q} --output-tsv {output.tsv:q} --output-json {output.json:q} > {log:q} 2>&1 || {{ cat {log:q} >&2; exit 1; }}
        cat {log:q}
        """
