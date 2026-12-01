# Migration gate: validate native phenotype scoring on an existing master VCF.
# Reuses the very same Phenopacket consumed by Genomiser; no new HPO profile.
# Explicit target only until native AnnotSV resources are tested on the server.
rule annotsv_phenotype_validation:
    input:
        vcf=GENOMISER_SV_VCF,
        packet=rules.prepare_patient_profile.output.packet,
        panel=GENE_LIST,
        script=SCRIPTS + "/annotsv_patient_phenotype.py"
    output:
        tsv=PATH + "{sample}/sv/annotsv/phenotype_validation/{sample}.annotsv.tsv"
    params:
        annotations=config["annotsv_annotations_dir"],
        benign_af=config.get("annotsv_benign_af", 0.01)
    log:
        PATH + "{sample}/logs/annotsv/{sample}.phenotype_validation.log"
    conda:
        CONDAENV + "annotsv.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} --sample {wildcards.sample:q} \
          --vcf {input.vcf:q} --phenopacket {input.packet:q} \
          --panel {input.panel:q} --annotations-dir {params.annotations:q} \
          --benign-af {params.benign_af} --output {output.tsv:q} > {log:q} 2>&1
        test -s {output.tsv:q}
        """
