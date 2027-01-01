# Rules: Quarto HTML reports (per-model and cross-model summary).
#
# Reports read ONLY files listed in the step manifests declared as inputs of
# the report rules.  Old files/directories left from other configs are never
# picked up by directory scanning.  Model/manifest parameters are written to
# tracked JSON files (report_params) and passed to Quarto as a short path, so
# large studies do not exceed OS command-line argument limits.

from report_params import write_model_report_params, write_summary_report_params
from analysis_plan import plan_report_summary


def _abs_log(path):
    return path if os.path.isabs(path) else os.path.join(ROOT, path)


def report_params_path(slug):
    return os.path.join(RESULTS, "models", slug, "report", "report_params.json")


def summary_params_path():
    return os.path.join(RESULTS, "reports", "summary_report_params.json")


def model_manifests_map(slug):
    """Manifest paths for every step enabled by the analysis plan for this model."""
    manifests = plan_model_manifests(slug)
    return {key: os.path.join(RESULTS, rel) for key, rel in manifests.items()}


def model_report_input_mode(slug):
    return plan_report_summary(ANALYSIS_PLAN, slug=slug).get("input_mode")


def summary_report_input_mode():
    return plan_report_summary(ANALYSIS_PLAN).get("input_mode")


def report_inputs(wildcards):
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "template": os.path.join(ROOT, "reports", "model_report.qmd"),
        "theme_css": os.path.join(ROOT, "reports", "rtrans-report.css"),
        "theme_js": os.path.join(ROOT, "reports", "rtrans-report.js"),
        "params_file": report_params_path(wildcards.model),
        "scripts": script_list(
            "report_params.py", "analysis_plan.py", "model_overrides.py",
            "report_redaction.py", "large_dataset.py"
        ),
    }
    for i, (key, path) in enumerate(model_manifests_map(wildcards.model).items()):
        inputs[f"manifest_{i}_{key}"] = path
    return inputs


def summary_manifests_map():
    return {m["slug"]: model_manifests_map(m["slug"]) for m in MODELS}


def summary_report_inputs(wildcards=None):
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "template": os.path.join(ROOT, "reports", "summary_report.qmd"),
        "theme_css": os.path.join(ROOT, "reports", "rtrans-report.css"),
        "theme_js": os.path.join(ROOT, "reports", "rtrans-report.js"),
        "params_file": summary_params_path(),
        "scripts": script_list(
            "analysis_plan.py", "model_overrides.py", "report_params.py",
            "report_redaction.py", "large_dataset.py"
        ),
    }
    for m in MODELS:
        for key, path in model_manifests_map(m["slug"]).items():
            inputs[f"dep_{m['slug']}_{key}"] = path
    if (plan_step_state("cross_model") or {}).get("enabled"):
        inputs["cross_model_manifest"] = os.path.join(
            RESULTS, "cross_model", "cross_model.manifest.json"
        )
    if (plan_step_state("gene_lookup") or {}).get("enabled"):
        inputs["gene_lookup_manifest"] = os.path.join(
            RESULTS, "gene_lookup", "gene_lookup.manifest.json"
        )

    if (plan_step_state("de_excel") or {}).get("enabled"):
        inputs["de_excel_manifest"] = os.path.join(
            RESULTS, "de_excel", "de_excel.manifest.json"
        )
    if (plan_step_state("enrichment_summary") or {}).get("enabled"):
        inputs["enrichment_summary_manifest"] = os.path.join(
            RESULTS, "enrichment_summary", "enrichment_summary.manifest.json"
        )
    if (plan_step_state("survival") or {}).get("enabled"):
        inputs["survival_manifest"] = os.path.join(
            RESULTS, "survival", "survival.manifest.json"
        )
    if (plan_step_state("time_course") or {}).get("enabled"):
        inputs["time_course_manifest"] = os.path.join(
            RESULTS, "time_course", "time_course.manifest.json"
        )
    if (plan_step_state("batch_sensitivity") or {}).get("enabled"):
        inputs["batch_sensitivity_manifest"] = os.path.join(
            RESULTS, "batch_sensitivity", "batch_sensitivity.manifest.json"
        )
    if (plan_step_state("advanced_clustering") or {}).get("enabled"):
        inputs["advanced_clustering_manifest"] = os.path.join(
            RESULTS, "advanced_clustering", "advanced_clustering.manifest.json"
        )
    if (plan_step_state("unwanted_variation") or {}).get("enabled"):
        inputs["unwanted_variation_manifest"] = os.path.join(
            RESULTS, "unwanted_variation", "unwanted_variation.manifest.json"
        )
    if (plan_step_state("bias_diagnostics") or {}).get("enabled"):
        inputs["bias_diagnostics_manifest"] = os.path.join(
            RESULTS, "bias_diagnostics", "bias_diagnostics.manifest.json"
        )
    return inputs


rule report_params:
    input:
        config = os.path.join(ROOT, "config", "config.yaml"),
        script = os.path.join(SCRIPTS_DIR, "report_params.py"),
        plan_script = os.path.join(SCRIPTS_DIR, "analysis_plan.py"),
        overrides_script = os.path.join(SCRIPTS_DIR, "model_overrides.py"),
        rule_script = os.path.join(SCRIPTS_DIR, "rule_report_params.py"),
    output:
        params_file = os.path.join(RESULTS, "models", "{model}", "report", "report_params.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        organism_label = "{} ({})".format(ORGANISM.get("name", ORGANISM_KEY), ORGANISM_KEY),
        manifests = lambda wildcards: model_manifests_map(wildcards.model),
        analysis_plan = lambda wildcards: plan_report_summary(ANALYSIS_PLAN, slug=wildcards.model),
        model_overrides = lambda wildcards: model_overrides_report_metadata(wildcards.model),
        input_mode = lambda wildcards: model_report_input_mode(wildcards.model),
        locale = lambda wildcards: report_locale(),
        redaction = reporting_redaction_config(),
    threads: 1
    resources:
        mem_mb = 200,
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "report_params.tsv")
    script:
        os.path.join(SCRIPTS_DIR, "rule_report_params.py")


rule report:
    input:
        unpack(report_inputs),
    output:
        html = os.path.join(RESULTS, "models", "{model}", "report", "model_report.html"),
    params:
        outdir = lambda wildcards: os.path.join(ROOT, RESULTS, "models", wildcards.model, "report"),
        workdir = lambda wildcards: os.path.join(ROOT, RESULTS, "models", wildcards.model, "report", "_render"),
        params_file = lambda wildcards: _abs_log(report_params_path(wildcards.model)),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        qmd = os.path.join(ROOT, "reports", "model_report.qmd"),
        logs = os.path.join(LOGS, "models", "{model}"),
        log_abs = lambda wildcards: _abs_log(os.path.join(LOGS, "models", wildcards.model, "report.log")),
        root = ROOT,
        redaction_b64 = reporting_redaction_b64(),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("report_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "report.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "report.log"),
    shell:
        """
        mkdir -p {params.outdir:q} {params.workdir:q} {params.tmpdir:q} {params.logs:q}
        export QUARTO_SHARE_PATH="$(cd "$(dirname "$(command -v quarto)")/../share/quarto" && pwd)"
        cp {params.qmd:q} {params.workdir:q}/model_report.qmd
        cd {params.workdir:q}
        TMPDIR={params.tmpdir:q} quarto render model_report.qmd -P params_file:{params.params_file:q} --output model_report.html > {params.log_abs:q} 2>&1
        mv -f model_report.html {params.outdir:q}/model_report.html
        python3 {SCRIPTS_DIR}/report_redaction.py apply --input {params.outdir:q}/model_report.html --root {params.root:q} --redaction-b64 {params.redaction_b64:q} >> {params.log_abs:q} 2>&1
        cd {params.root:q} && rm -rf {params.workdir:q}
        test -s {params.outdir:q}/model_report.html
        """


rule summary_report_params:
    input:
        config = os.path.join(ROOT, "config", "config.yaml"),
        script = os.path.join(SCRIPTS_DIR, "report_params.py"),
        plan_script = os.path.join(SCRIPTS_DIR, "analysis_plan.py"),
        overrides_script = os.path.join(SCRIPTS_DIR, "model_overrides.py"),
        rule_script = os.path.join(SCRIPTS_DIR, "rule_summary_report_params.py"),
    output:
        params_file = os.path.join(RESULTS, "reports", "summary_report_params.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        models = MODELS,
        manifests = summary_manifests_map(),
        analysis_plan = plan_report_summary(ANALYSIS_PLAN),
        model_overrides = model_overrides_report_summary(),
        input_mode = summary_report_input_mode(),
        locale = report_locale(),
        redaction = reporting_redaction_config(),
    threads: 1
    resources:
        mem_mb = 200,
    benchmark:
        os.path.join(LOGS, "benchmarks", "summary_report_params.tsv")
    script:
        os.path.join(SCRIPTS_DIR, "rule_summary_report_params.py")


rule summary_report:
    input:
        unpack(summary_report_inputs),
    output:
        html = os.path.join(RESULTS, "reports", "summary_report.html"),
    params:
        outdir = os.path.join(ROOT, RESULTS, "reports"),
        workdir = os.path.join(ROOT, RESULTS, "reports", "_render"),
        params_file = _abs_log(summary_params_path()),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        qmd = os.path.join(ROOT, "reports", "summary_report.qmd"),
        log_abs = _abs_log(os.path.join(LOGS, "summary_report.log")),
        logs = LOGS,
        root = ROOT,
        redaction_b64 = reporting_redaction_b64(),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("report_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "summary_report.tsv")
    log:
        os.path.join(LOGS, "summary_report.log"),
    shell:
        """
        mkdir -p {params.outdir:q} {params.workdir:q} {params.tmpdir:q} {params.logs:q}
        export QUARTO_SHARE_PATH="$(cd "$(dirname "$(command -v quarto)")/../share/quarto" && pwd)"
        cp {params.qmd:q} {params.workdir:q}/summary_report.qmd
        cd {params.workdir:q}
        TMPDIR={params.tmpdir:q} quarto render summary_report.qmd -P params_file:{params.params_file:q} --output summary_report.html > {params.log_abs:q} 2>&1
        mv -f summary_report.html {params.outdir:q}/summary_report.html
        python3 {SCRIPTS_DIR}/report_redaction.py apply --input {params.outdir:q}/summary_report.html --root {params.root:q} --redaction-b64 {params.redaction_b64:q} >> {params.log_abs:q} 2>&1
        cd {params.root:q} && rm -rf {params.workdir:q}
        test -s {params.outdir:q}/summary_report.html
        """
