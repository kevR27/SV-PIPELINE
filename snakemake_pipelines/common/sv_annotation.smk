# Genome-wide discovery annotation for the configured master SV callset.
from pathlib import Path


rule annotsv_annotations_check:
    input:
        script=SCRIPTS + "/check_annotsv_gene_resource.py",
        common=SCRIPTS + "/sv_evidence_common.py",
        genes=lambda wc: [str(p) for p in (Path(ANNOTSV_ANNOTATIONS_DIR) / "Annotations_Human" / "Genes" / "GRCh38").glob("genes.ENSEMBL.sorted*.bed")]
    output:
        marker=ANNOTSV_CHECK_MARKER
    conda:
        CONDAENV + "annotsv.yaml"
    shell:
        """
        set -euo pipefail
        test -d {ANNOTSV_ANNOTATIONS_DIR:q}/Annotations_Human
        python {input.script:q} --annotations-dir {ANNOTSV_ANNOTATIONS_DIR:q}
        mkdir -p "$(dirname {output.marker:q})"
        touch {output.marker:q}
        """


rule annotsv_annotation:
    input:
        vcf=GENOMISER_SV_VCF,
        annotations=rules.annotsv_annotations_check.output.marker,
        panel=GENE_LIST
    output:
        tsv=PATH + "{sample}/sv/annotsv/{sample}_merged_SV.annotsv.tsv",
        unannotated=PATH + "{sample}/sv/annotsv/{sample}_merged_SV.annotsv.unannotated.tsv"
    params:
        outdir=PATH + "{sample}/sv/annotsv"
    conda:
        CONDAENV + "annotsv.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir:q}

        : > {output.unannotated:q}
        AnnotSV \
            -SVinputFile {input.vcf:q} \
            -annotationsDir {ANNOTSV_ANNOTATIONS_DIR:q} \
            -outputDir {params.outdir:q} \
            -outputFile {wildcards.sample}_merged_SV.annotsv.tsv \
            -genomeBuild GRCh38 \
            -candidateGenesFile {input.panel:q} \
            -candidateGenesFiltering 0 \
            -tx ENSEMBL \
            -REreport 1 \
            -benignAF {ANNOTSV_BENIGN_AF} \
            -hpo ""

        test -s {output.tsv:q}
        """


rule extract_sv_genes:
    input:
        script=SCRIPTS + "/extract_annotsv_genes.py",
        common=SCRIPTS + "/sv_evidence_common.py",
        annotsv=rules.annotsv_annotation.output.tsv
    output:
        genes=PATH + "{sample}/gene_discovery/{sample}_SV_genes.txt"
    conda:
        CONDAENV + "monarch.yaml"
    shell:
        """
        mkdir -p "$(dirname {output.genes:q})"
        python {input.script:q} \
            --annotsv {input.annotsv:q} \
            --output {output.genes:q}
        """


rule human_gene_phenotypes:
    input:
        # Use ALL SV-overlapping genes. Panel membership is an annotation, not
        # an exclusion criterion for phenotype retrieval.
        genes=rules.extract_sv_genes.output.genes,
        hpo=DISCOVERY_HPO_FILE,
        nodes=MONARCH_NODES,
        edges=MONARCH_EDGES,
        script=SCRIPTS + "/monarch_human_gene_phenotypes.py"
    output:
        tsv=PATH + "{sample}/gene_discovery/{sample}_human_gene_phenotypes.tsv"
    conda:
        CONDAENV + "monarch.yaml"
    shell:
        """
        mkdir -p "$(dirname {output.tsv:q})"
        python {input.script:q} \
            --genes {input.genes:q} \
            --hpo-anchors {input.hpo:q} \
            --nodes {input.nodes:q} \
            --edges {input.edges:q} \
            --output {output.tsv:q}
        """
