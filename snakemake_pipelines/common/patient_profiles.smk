# Shared LRS/SRS patient profile preparation.
# Missing HPO can use an explicitly assumed OA research query, distinct from observations.
import os
import shlex

PATIENT_PROFILE_SOURCE = config.get("patient_profiles_tsv")
PATIENT_PROFILE_DIR = PATH + "{sample}/clinical/"
cohort_value = config.get("confirmed_optic_atrophy_cohort", False)
if isinstance(cohort_value, bool):
    CONFIRMED_OA_COHORT = cohort_value
elif isinstance(cohort_value, str) and cohort_value.strip().lower() in {"true", "false"}:
    # Snakemake --config key=true may pass a string instead of a YAML bool.
    CONFIRMED_OA_COHORT = cohort_value.strip().lower() == "true"
else:
    raise ValueError("confirmed_optic_atrophy_cohort must be true or false")

def available_patient_profiles(wc):
    return [PATIENT_PROFILE_SOURCE] if (
        PATIENT_PROFILE_SOURCE and os.path.isfile(PATIENT_PROFILE_SOURCE)
    ) else []

def profile_cli_argument(wc):
    return ("--profiles " + shlex.quote(str(PATIENT_PROFILE_SOURCE))) if (
        PATIENT_PROFILE_SOURCE and os.path.isfile(PATIENT_PROFILE_SOURCE)
    ) else ""

DEFAULT_OA_QUERY = config.get("default_optic_atrophy_query", False)
if not isinstance(DEFAULT_OA_QUERY, bool):
    raise ValueError("default_optic_atrophy_query must be true or false")
OA_EXCLUDED = config.get("default_oa_exclude_samples") or []
if not isinstance(OA_EXCLUDED, list):
    raise ValueError("default_oa_exclude_samples must be a YAML list")
OA_EXCLUDED = {str(sample).upper() for sample in OA_EXCLUDED} | {"HG002", "HG001", "NA12878"}


def oa_profile_fallback(wc):
    if str(wc.sample).upper() in OA_EXCLUDED:
        return ""
    if CONFIRMED_OA_COHORT:
        return "--confirmed-oa-fallback"
    return "--default-oa-fallback" if DEFAULT_OA_QUERY else ""

rule prepare_patient_profile:
    input:
        profiles=available_patient_profiles,
        hpo_seeds=hon_hpo_seed_path(config, REPO_ROOT),
        script=SCRIPTS + "/prepare_patient_profiles.py"
    output:
        packet=PATIENT_PROFILE_DIR + "{sample}.phenopacket.json",
        hpo=PATIENT_PROFILE_DIR + "{sample}.patient_hpo.tsv",
        context=PATIENT_PROFILE_DIR + "{sample}.clinical_context.json",
        allele_context=PATIENT_PROFILE_DIR + "{sample}.allele_patient_context.tsv"
    params:
        profiles_arg=profile_cli_argument,
        seed_flag="--include-shared-hon-seeds" if config.get("hpo_include_shared_hon_seeds", False) is True else "",
        oa_fallback_flag=oa_profile_fallback
    conda:
        CONDAENV + "monarch.yaml"
    shell:
        """
        set -euo pipefail
        python {input.script:q} {params.profiles_arg} \
            --sample {wildcards.sample:q} \
            --hpo-seeds {input.hpo_seeds:q} \
            --phenopacket {output.packet:q} \
            --hpo-output {output.hpo:q} \
            --clinical-output {output.context:q} --allele-context-output {output.allele_context:q} \
            {params.seed_flag} {params.oa_fallback_flag}
        """
