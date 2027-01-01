# Rule: de_comparison -- compare DE method estimates for one model/effect.
#
# Reads ONLY the active modern_de.manifest.json (strictly; no directory scan)
# and the DE tables it declares: DESeq2 (apeglm-shrunken or explicit MLE
# fallback), limma-voom and limma-trend.  Writes results/models/<slug>/
# de_comparison/: TSV tables, UpSet-style plots, de_comparison.html and
# de_comparison.manifest.json (checked by bin/check_results.py --config).

def de_comparison_inputs(wildcards):
    state = plan_step_state("de_comparison")
    if state is not None and not state.get("enabled"):
        reason = state.get("skip_reason") or {}
        raise WorkflowError(
            "de_comparison is disabled by the analysis plan: "
            f"{reason.get('detail') or 'not enabled'}. Inputs are read only from "
            "the active modern_de.manifest.json; stale modern tables in a reused "
            "results directory are never used."
        )
    slug = wildcards.model
    return {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "modern": os.path.join(RESULTS, "models", slug, "modern", "modern_de.manifest.json"),
        "scripts": script_list("step_de_comparison.R", "de_comparison.R",
                               "common.R", "analysis_plan.py", "report_redaction.R"),
    }


rule de_comparison:
    input:
        unpack(de_comparison_inputs),
    output:
        manifest = os.path.join(
            RESULTS, "models", "{model}", "de_comparison", "de_comparison.manifest.json"
        ),
    params:
        cmd = rscript("step_de_comparison.R"),
        results_dir = RESULTS,
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        thresholds_b64 = lambda wildcards: de_comparison_model_config_b64(wildcards.model),
        model_overrides_b64 = lambda wildcards: model_overrides_manifest_b64(wildcards.model),
        locale = report_locale(),
        redaction_b64 = reporting_redaction_b64(),
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("de_comparison_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "de_comparison.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "de_comparison.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --organism-profile-b64 {params.organism_b64:q} --model {params.model_name:q} --slug {wildcards.model:q} --thresholds-b64 {params.thresholds_b64:q} --model-overrides-b64 {params.model_overrides_b64:q} --locale {params.locale:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
