# Each workflow supplies the caller name and its original VCF path.
rule parse_sv_caller:
    wildcard_constraints:
        caller="|".join(SV_CALLERS)
    input:
        script=SCRIPTS + "/parse_sv_caller_vcf.py",
        common=SCRIPTS + "/sv_evidence_common.py",
        vcf=lambda wc: SV_CALLERS[wc.caller][1].format(sample=wc.sample)
    output:
        tsv=PATH + "{sample}/parsed/{sample}.{caller}.caller.tsv"
    params:
        caller=lambda wc: SV_CALLERS[wc.caller][0]
    conda:
        CONDAENV + "annotsv.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {output.tsv:q})"
        python {input.script:q} --vcf {input.vcf:q} --caller {params.caller:q} --output {output.tsv:q}
        """
