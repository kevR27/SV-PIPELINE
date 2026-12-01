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


# Compact migration review; the old authoritative evidence tables remain intact.
# The same rule is available in SRS, LRS postprocessing and BAM-free LRS.
rule sv_review_validation:
    input:
        vcf=GENOMISER_SV_VCF,
        annotsv=rules.annotsv_phenotype_validation.output.tsv,
        script=SCRIPTS + "/prioritize_structural_variants.py",
        geometry=SCRIPTS + "/sv_gene_relationship.py",
        integration=SCRIPTS + "/build_integrated_sv_gene_tsv.py",
        phenotype=SCRIPTS + "/annotsv_patient_phenotype.py",
        packet=rules.prepare_patient_profile.output.packet,
        monarch=SCRIPTS + "/monarch_human_gene_phenotypes.py",
        nodes=MONARCH_NODES,
        edges=MONARCH_EDGES,
        hon_seeds=hon_hpo_seed_path(config, REPO_ROOT)
    output:
        tsv=PATH + "{sample}/interpretation/{sample}.sv_review.validation.tsv.gz"
    log:
        PATH + "{sample}/logs/annotsv/{sample}.sv_review_validation.log"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} --vcf {input.vcf:q} --annotsv {input.annotsv:q} \
          --sample {wildcards.sample:q} --phenopacket {input.packet:q} \
          --monarch-nodes {input.nodes:q} --monarch-edges {input.edges:q} \
          --hon-hpo-seeds {input.hon_seeds:q} --output {output.tsv:q} > {log:q} 2>&1
        test -s {output.tsv:q}
        """
