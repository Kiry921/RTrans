# Rule: gene_lookup -- experiment-wide gene search and offline detail view
# (issue #19).
#
# Reads only active manifest-declared files: each configured model's
# modern/modern_de.manifest.json, optional de_comparison manifests, the
# optional WGCNA manifest, the cached annotation manifest (annotation.tsv is
# read from the same cache directory) and the optional annotation_coverage
# manifest.  Writes results/gene_lookup/: self-contained offline
# gene_lookup.html, structured TSV/JSON tables and gene_lookup.manifest.json.
# Descriptive two-sample results, missing modules/tables and unknown IDs are
# explicit statuses (never zero-filled or silently resolved).

def gene_lookup_inputs(wildcards=None):
    state = plan_step_state("gene_lookup")
    if state is not None and not state.get("enabled"):
        reason = state.get("skip_reason") or {}
        raise WorkflowError(
            "gene_lookup is disabled by the analysis plan: "
            f"{reason.get('detail') or 'not enabled'}. Inputs are read only from "
            "active manifest-declared files."
        )
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "scripts": norm_smk_paths(script_list(
            "step_gene_lookup.py", "gene_lookup.py", "analysis_plan.py",
            "report_redaction.py"
        )),
    }
    for m in MODELS:
        inputs["modern_" + m["slug"]] = norm_smk_path(os.path.join(
            RESULTS, "models", m["slug"], "modern", "modern_de.manifest.json"
        ))
    if enabled_models("de_comparison", True):
        for m in MODELS:
            inputs["de_comparison_" + m["slug"]] = norm_smk_path(os.path.join(
                RESULTS, "models", m["slug"], "de_comparison",
                "de_comparison.manifest.json",
            ))
    if (plan_step_state("annotation_resources") or {}).get("enabled"):
        inputs["annotation_manifest"] = norm_smk_path(ANNOTATION_MANIFEST)
    if (plan_step_state("annotation_coverage") or {}).get("enabled"):
        inputs["annotation_coverage_manifest"] = norm_smk_path(
            ANNOTATION_COVERAGE_MANIFEST
        )
    if (plan_step_state("wgcna") or {}).get("enabled"):
        inputs["wgcna_manifest"] = norm_smk_path(os.path.join(
            RESULTS, "wgcna", "wgcna.manifest.json"
        ))
    if (plan_step_state("gene_families") or {}).get("enabled"):
        inputs["gene_families_manifest"] = norm_smk_path(os.path.join(
            RESULTS, "gene_families", "gene_families.manifest.json"
        ))
    if (plan_step_state("gene_panels") or {}).get("enabled"):
        inputs["gene_panels_manifest"] = norm_smk_path(os.path.join(
            RESULTS, "gene_panels", "gene_panels.manifest.json"
        ))
    return inputs


rule gene_lookup:
    input:
        unpack(gene_lookup_inputs),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "gene_lookup", "gene_lookup.manifest.json")),
        html = norm_smk_path(os.path.join(RESULTS, "gene_lookup", "gene_lookup.html")),
    params:
        script = os.path.join(SCRIPTS_DIR, "step_gene_lookup.py"),
        root = ROOT,
        config = os.path.join(ROOT, "config", "config.yaml"),
        results_dir = RESULTS,
        out_dir = _root_path(os.path.join(RESULTS, "gene_lookup")),
        organism_b64 = ORGANISM_B64,
        models_b64 = gene_lookup_models_b64(),
        locale = report_locale(),
        redaction_b64 = reporting_redaction_b64(),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("gene_lookup_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "gene_lookup.tsv")
    log:
        os.path.join(LOGS, "gene_lookup.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        python3 {params.script:q} --root {params.root:q} --config {params.config:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --organism-b64 {params.organism_b64:q} --models-b64 {params.models_b64:q} --locale {params.locale:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        test -s {output.manifest:q}
        test -s {output.html:q}
        """
