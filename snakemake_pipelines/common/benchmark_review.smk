# Per-patient benchmarking index. Distinguish confirmed truth
# from descriptive rank agreement; never combine them into one accuracy metric.
rule benchmark_review:
    input:
        comparison=PATH + "{sample}/benchmark/{sample}.ranking_comparison.json",
        truth=lambda wc: (
            [PATH + f"{wc.sample}/benchmark/{wc.sample}.genomiser_vs_custom.json"]
            if wc.sample in GENOMISER_BENCHMARK_SAMPLES else []
        ),
        script=SCRIPTS + "/summarize_benchmarking_review.py"
    output:
        table=PATH + "{sample}/benchmark/{sample}.benchmark_review.tsv",
        manifest=PATH + "{sample}/benchmark/{sample}.benchmark_review.json"
    params:
        truth_arg=lambda wc: (
            "--truth " + shlex.quote(PATH + f"{wc.sample}/benchmark/{wc.sample}.genomiser_vs_custom.json")
            if wc.sample in GENOMISER_BENCHMARK_SAMPLES else ""
        )
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} --sample {wildcards.sample:q} --comparison {input.comparison:q} {params.truth_arg} --output {output.table:q} --manifest {output.manifest:q}
        test -s {output.table:q}
        test -s {output.manifest:q}
        """

rule benchmarking_review_all:
    input:
        expand(PATH + "{sample}/benchmark/{sample}.benchmark_review.tsv",
               sample=BENCHMARK_REVIEW_SAMPLES)
