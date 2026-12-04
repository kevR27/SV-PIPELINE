# Required per-sample genome-wide analysis. Include from each LRS/SRS
# Snakefile after defining GENOMISER_SMALL_VCF and GENOMISER_SV_VCF.
# Missing patient profiles or ReMM resources are errors, never a skip.
rule genomiser_genome:
    input:
        small=GENOMISER_SMALL_VCF,
        sv=GENOMISER_SV_VCF,
        sv_evidence=PATH + "{sample}/gene_discovery/{sample}_integrated_SV_gene_analysis.tsv",
        projection=SCRIPTS + "/project_sv_genotypes.py",
        projection_reader=SCRIPTS + "/build_integrated_sv_gene_tsv.py",
        caller_quality=SCRIPTS + "/filter_sv_evidence.py",
        projection_common=SCRIPTS + "/sv_evidence_common.py",
        packet=rules.prepare_patient_profile.output.packet,
        analysis=config["genomiser_analysis_yaml"],
        jar=config["genomiser_cli_jar"],
        remm=config["genomiser_remm_hg38"],
        remm_index=config["genomiser_remm_hg38"] + ".tbi",
        runner=SCRIPTS + "/run_genomiser.py",
        sample_names=SCRIPTS + "/discover_srs_samples.py",
        sv_normalizer=SCRIPTS + "/prepare_genomiser_sv_vcf.py"
    output:
        genes=PATH + "{sample}/genomiser/{sample}.genomiser.genes.tsv",
        variants=PATH + "{sample}/genomiser/{sample}.genomiser.variants.tsv",
        html=PATH + "{sample}/genomiser/{sample}.genomiser.html",
        manifest=PATH + "{sample}/genomiser/{sample}.genomiser.manifest.json",
        genotypes=PATH + "{sample}/genomiser/sv.genotype_projection.tsv"
    params:
        jar=config["genomiser_cli_jar"],
        expected_sm=lambda wc: expected_bam_sm(config, wc.sample),
        data=config["genomiser_data_dir"],
        remm=config["genomiser_remm_hg38"],
        min_gq=config.get("evidence_min_gq", 20),
        min_dp=config.get("evidence_min_dp", 5),
        genome_version=config.get("genomiser_genome_data_version", "2512"),
        phenotype_version=config.get("genomiser_phenotype_data_version", "2512"),
        java=config.get("genomiser_java", "java"),
        memory=int(config.get("genomiser_memory_gb", 32)),
        outdir=PATH + "{sample}/genomiser"
    threads: 2
    resources:
        mem_mb=lambda wc: (int(config.get("genomiser_memory_gb", 32)) + 8) * 1024
    conda:
        CONDAENV + "genomiser.yaml"
    log:
        PATH + "{sample}/logs/genomiser/{sample}.snakemake.log"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        python {input.runner:q} \
            --sample {wildcards.sample:q} --expected-sm {params.expected_sm:q} --small-vcf {input.small:q} \
            --sv-vcf {input.sv:q} --sv-evidence {input.sv_evidence:q} \
            --min-gq {params.min_gq} --min-dp {params.min_dp} \
            --phenopacket {input.packet:q} --analysis {input.analysis:q} \
            --jar {input.jar:q} --data-dir {params.data:q} --remm {input.remm:q} \
            --genome-version {params.genome_version:q} --phenotype-version {params.phenotype_version:q} \
            --java {params.java:q} --memory-gb {params.memory} \
            --outdir {params.outdir:q} > {log:q} 2>&1
        test -s {output.genes:q}
        test -s {output.variants:q}
        test -s {output.html:q}
        test -s {output.manifest:q}
        test -s {output.genotypes:q}
        """
