LARGE_SV_DEPTH_MIN_SIZE = int(config.get(
    "srs_large_sv_depth_min_size" if MASTER_REVIEW_PLATFORM == "srs" else "large_sv_depth_min_size",
    100000,
))

# Native AnnotSV patient phenotype evidence. Uses the same Phenopacket as Genomiser.
# The separate positive-control target below is intentionally explicit.
rule annotsv_patient_phenotype:
    input:
        vcf=GENOMISER_SV_VCF,
        packet=rules.prepare_patient_profile.output.packet,
        panel=GENE_LIST,
        script=SCRIPTS + "/annotsv_hpo.py"
    output:
        tsv=temp(PATH + "{sample}/sv/annotsv/phenotype.tsv")
    params:
        annotations=config["annotsv_annotations_dir"],
        benign_af=config.get("annotsv_benign_af", 0.01)
    log:
        PATH + "{sample}/logs/annotsv/annotsv_hpo.log"
    conda:
        CONDAENV + "annotsv.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} --sample {wildcards.sample:q} \
          --vcf {input.vcf:q} --phenopacket {input.packet:q} \
          --panel {input.panel:q} --annotations-dir {params.annotations:q} \
          --benign-af {params.benign_af} --production --output {output.tsv:q} > {log:q} 2>&1
        test -s {output.tsv:q}
        """


# Rank distinct master events; retain each event–gene association.
# The same rule is available in SRS, LRS postprocessing and BAM-free LRS.
def interpretation_breakpoint_tolerance():
    key = "srs_event_breakpoint_gene_tolerance" if MASTER_REVIEW_PLATFORM == "srs" else "sv_gene_breakpoint_tolerance"
    return int(config.get(key, 10000))


rule rank_sv_events:
    input:
        vcf=GENOMISER_SV_VCF,
        annotsv=rules.annotsv_patient_phenotype.output.tsv,
        script=SCRIPTS + "/rank_sv.py",
        geometry=SCRIPTS + "/sv_gene_relationship.py",
        integration=SCRIPTS + "/build_integrated_sv_gene_tsv.py",
        phenotype=SCRIPTS + "/annotsv_hpo.py",
        packet=rules.prepare_patient_profile.output.packet,
        clinical_context=rules.prepare_patient_profile.output.context,
        monarch=SCRIPTS + "/monarch_human_gene_phenotypes.py",
        nodes=MONARCH_NODES,
        edges=MONARCH_EDGES,
        hon_seeds=hon_hpo_seed_path(config, REPO_ROOT)
    output:
        tsv=temp(PATH + "{sample}/interpretation/sv_rank.tsv.gz")
    params:
        tolerance=interpretation_breakpoint_tolerance()
    log:
        PATH + "{sample}/logs/annotsv/sv_rank.log"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} --vcf {input.vcf:q} --annotsv {input.annotsv:q} \
          --sample {wildcards.sample:q} --phenopacket {input.packet:q} --clinical-context {input.clinical_context:q} \
          --monarch-nodes {input.nodes:q} --monarch-edges {input.edges:q} \
          --hon-hpo-seeds {input.hon_seeds:q} --breakpoint-tolerance {params.tolerance} --output {output.tsv:q} > {log:q} 2>&1
        test -s {output.tsv:q}
        """


# Assemble the authoritative sample results without custom gene ranks.
def extra_result_files(wc):
    sample = wc.sample
    root = PATH + sample + "/"
    files = [
        ("SV_PAIR", root + f"gene_discovery/final/{sample}_snv_sv_candidates.tsv", "source"),
        ("SV_DISEASE", root + f"gene_discovery/{sample}_allele_disease_hypotheses.tsv", "source"),
        ("LARGE_SV_GENE", root + f"gene_discovery/final/{sample}_large_sv_genes.tsv", "source"),
    ]
    if MASTER_REVIEW_PLATFORM == "lrs":
        files.append(("STR_MEI", root + f"gene_discovery/{sample}_independent_complementary_findings.tsv", "source"))
        mt = root + f"mtDNA/{sample}.clair3.secondary.tsv"
        if config.get("lrs_mtdna_secondary_enabled", True) and (not BAM_FREE_DOWNSTREAM or os.path.isfile(mt)):
            files.append(("MTDNA", mt, "source"))
    else:
        files.append(("STR", root + f"str/expansionhunter/{sample}_EH.vcf", "vcf"))
        if config.get("melt_enabled", False):
            files.append(("MEI", root + f"mei/melt/{sample}.MEI.merged.vcf.gz", "vcf"))
        if config.get("mtdna_enabled", True):
            files.append(("MTDNA", root + f"mtDNA/{sample}.mutserve.tsv", "source"))
    return files


def results_evidence(wc):
    if MASTER_REVIEW_PLATFORM == "srs":
        return diagnostic_source(wc)
    return PATH + f"{wc.sample}/gene_discovery/{wc.sample}_integrated_SV_gene_analysis.final.tsv.gz"


rule sv_gene_effects:
    input:
        evidence=results_evidence,
        script=SCRIPTS + "/sv_gene_effects.py",
        geometry=SCRIPTS + "/sv_gene_relationship.py",
        checks=SCRIPTS + "/sv_review.py",
        disease=SCRIPTS + "/sv_biology.py"
    output:
        tsv=temp(PATH + "{sample}/gene_discovery/final/{sample}_gene_effects.tsv.gz")
    params:
        tolerance=interpretation_breakpoint_tolerance()
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        python {input.script:q} --input {input.evidence:q} --tolerance {params.tolerance} --output {output.tsv:q}
        test -s {output.tsv:q}
        """


def panel_review_gtf(wc):
    path = config.get("candidate_plot_gene_gtf")
    if not path:
        raise ValueError("Set candidate_plot_gene_gtf to your reference-matched GTF for panel review and plots.")
    return path


rule build_results:
    input:
        gene_gtf=panel_review_gtf,
        small_vcf=GENOMISER_SMALL_VCF,
        panel_regions=SCRIPTS + "/panel_regions.py",
        rank=rules.rank_sv_events.output.tsv,
        evidence=results_evidence,
        gene_effects=rules.sv_gene_effects.output.tsv,
        depth=PATH + "{sample}/gene_discovery/final/{sample}_large_sv_depth.tsv",
        pairs=PATH + "{sample}/gene_discovery/final/{sample}_snv_sv_candidates.tsv",
        genomiser=PATH + "{sample}/genomiser/{sample}.genomiser.variants.tsv",
        genes=PATH + "{sample}/genomiser/{sample}.genomiser.genes.tsv",
        gt_audit=PATH + "{sample}/genomiser/sv.genotype_projection.tsv",
        html=PATH + "{sample}/genomiser/{sample}.genomiser.html",
        extra=lambda wc: [path for name, path, kind in extra_result_files(wc)],
        script=SCRIPTS + "/build_results.py",
        action_script=SCRIPTS + "/actionable_genes.py",
        action_genes=os.path.join(REPO_ROOT, "reference", "actionable_genes.tsv"),
        review=SCRIPTS + "/sv_review.py",
        mask_script=SCRIPTS + "/filter_sv_evidence.py",
        blacklist=lambda wc: configured_blacklist(config),
        reference_fai=REF + ".fai",
        mt_genes=SCRIPTS + "/mt_genes.py",
        gene_bed=GENE_BED,
        panel=GENE_LIST,
        clinical_checks=SCRIPTS + "/check_sv_evidence.py",
        biology=SCRIPTS + "/sv_biology.py",
        relationship=SCRIPTS + "/sv_gene_relationship.py",
        evidence_common=SCRIPTS + "/sv_evidence_common.py",
        sv_normalizer=SCRIPTS + "/prepare_genomiser_sv_vcf.py",
        benchmark_helpers=SCRIPTS + "/benchmark_genomiser.py",
        results_reader=SCRIPTS + "/results_views.py",
        integration_helpers=SCRIPTS + "/build_integrated_sv_gene_tsv.py"
    output:
        tsv=PATH + "{sample}/{sample}_results.tsv.gz"
    params:
        depth_min=LARGE_SV_DEPTH_MIN_SIZE,
        size=config.get("downstream_size_cutoff_bp", config.get("downstream_size_cutoff", 1000)),
        af=config.get("downstream_max_population_af", config.get("downstream_max_af", 0.01)),
        inv_min=config.get("downstream_inv_min_reads", 3),
        inv_strong=config.get("downstream_inv_strong_reads", 5),
        extra=lambda wc: " ".join("--" + kind + " " + name + " " + shlex.quote(path)
                                  for name, path, kind in extra_result_files(wc))
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} --sample {wildcards.sample:q} --rank {input.rank:q} --evidence {input.evidence:q} \
            --blacklist-bed {input.blacklist:q} --reference-fai {input.reference_fai:q} \
            --gene-bed {input.gene_bed:q} --panel {input.panel:q} \
            --action-genes {input.action_genes:q} \
            --gene-gtf {input.gene_gtf:q} --small-vcf {input.small_vcf:q} \
            --gene-effects {input.gene_effects:q} --depth {input.depth:q} --pairs {input.pairs:q} \
            --min-depth-size {params.depth_min} --genomiser {input.genomiser:q} --genes {input.genes:q} --genomiser-gt-audit {input.gt_audit:q} \
            --size-cutoff {params.size} --max-af {params.af} --inv-min-reads {params.inv_min} \
            --inv-strong-reads {params.inv_strong} {params.extra} --output {output.tsv:q}
        test -s {output.tsv:q}
        """


# Derived review: preserve the complete authoritative table and native ranks.
rule build_gene_review:
    input:
        results=rules.build_results.output.tsv,
        script=SCRIPTS + "/results_views.py",
        evidence_common=SCRIPTS + "/sv_evidence_common.py"
    output:
        tsv=PATH + "{sample}/{sample}_top200_clinical_review.tsv.gz"
    conda:
        CONDAENV + "plots.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} --input {input.results:q} --output {output.tsv:q} --rank-source all --top-genes 200
        test -s {output.tsv:q}
        """


# Explicit known-positive control, never inferred from the panel or patient data.
rule annotsv_phenotype_validation:
    input:
        vcf=GENOMISER_SV_VCF,
        packet=rules.prepare_patient_profile.output.packet,
        panel=GENE_LIST,
        script=SCRIPTS + "/annotsv_hpo.py"
    output:
        tsv=PATH + "{sample}/sv/annotsv/phenotype_test.tsv"
    params:
        annotations=config["annotsv_annotations_dir"],
        benign_af=config.get("annotsv_benign_af", 0.01),
        gene=lambda wc: config.get("annotsv_positive_control_genes", {}).get(wc.sample) or ""
    log:
        PATH + "{sample}/logs/annotsv/annotsv_hpo_test.log"
    conda:
        CONDAENV + "annotsv.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        test -n {params.gene:q} || (echo 'Configure annotsv_positive_control_genes for this sample' >&2; exit 1)
        python {input.script:q} --sample {wildcards.sample:q} --vcf {input.vcf:q} --phenopacket {input.packet:q} --panel {input.panel:q} --annotations-dir {params.annotations:q} --benign-af {params.benign_af} --expected-gene {params.gene:q} --output {output.tsv:q} > {log:q} 2>&1
        """


rule results:
    input:
        expand(PATH + "{sample}/{sample}_results.tsv.gz", sample=MASTER_REVIEW_SAMPLES),
        expand(PATH + "{sample}/{sample}_top200_clinical_review.tsv.gz", sample=MASTER_REVIEW_SAMPLES)
