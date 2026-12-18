# Rules: Quarto HTML reports (per-model and cross-model summary).
#
# Reports read ONLY files listed in the step manifests declared as inputs of
# the report rules.  Old files/directories left from other configs are never
# picked up by directory scanning.  Model/manifest parameters are written to
# tracked JSON files (report_params) and passed to Quarto as a short path, so
# large studies do not exceed OS command-line argument limits.

from report_params import write_model_report_params, write_summary_report_params


def _abs_log(path):
    return path if os.path.isabs(path) else os.path.join(ROOT, path)


def report_params_path(slug):
    return os.path.join(RESULTS, "models", slug, "report", "report_params.json")


def summary_params_path():
    return os.path.join(RESULTS, "reports", "summary_report_params.json")


def _legacy_manifest_map(slug):
    out = {}
    if not LEGACY_ENABLED:
        return out
    if step_enabled("de", True):
        out["de"] = manifest_path(slug, "de")
    for step_key in ("heatmaps", "indetails", "kegg_viz"):
        if step_enabled(step_key, True):
            out[step_key] = manifest_path(slug, step_key)
    for db in ENRICHMENT_DBS:
        for kind in ("classic", "trends"):
            if step_enabled(f"enrichment.{db}_{kind}", False):
                key = f"enrichment_{db}_{kind}"
                out[key] = manifest_path(slug, key)
    if step_enabled("enrichment.topgo", False):
        out["enrichment_topgo"] = manifest_path(slug, "enrichment_topgo")
    for db in PROFILE_DBS:
        if step_enabled(f"expression_profiles.{db}", False):
            key = f"profile_{db}"
            out[key] = manifest_path(slug, key)
    return out


def model_manifests_map(slug):
    """Manifest paths for every step enabled for this model in the current config."""
    out = {}
    modern_enabled = step_enabled("modern_de", True)
    if modern_enabled:
        out["modern"] = os.path.join(RESULTS, "models", slug, "modern", "modern_de.manifest.json")
    if modern_enabled and step_enabled("enrichplot_viz", True):
        out["enrichplot"] = manifest_path(slug, "enrichplot")
    out.update(_legacy_manifest_map(slug))
    return out


def report_inputs(wildcards):
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "template": os.path.join(ROOT, "reports", "model_report.qmd"),
        "params_file": report_params_path(wildcards.model),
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
        "params_file": summary_params_path(),
    }
    for m in MODELS:
        for key, path in model_manifests_map(m["slug"]).items():
            inputs[f"dep_{m['slug']}_{key}"] = path
    return inputs


rule report_params:
    input:
        config = os.path.join(ROOT, "config", "config.yaml"),
        script = os.path.join(SCRIPTS_DIR, "report_params.py"),
    output:
        params_file = os.path.join(RESULTS, "models", "{model}", "report", "report_params.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        organism_label = "{} ({})".format(ORGANISM.get("name", ORGANISM_KEY), ORGANISM_KEY),
        manifests = lambda wildcards: model_manifests_map(wildcards.model),
    threads: 1
    resources:
        mem_mb = 200,
    run:
        write_model_report_params(
            output.params_file,
            root=params.root,
            results_dir=params.results_dir,
            slug=wildcards.model,
            model=params.model_name,
            organism=params.organism_label,
            manifests=params.manifests,
        )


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
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("report_mem_mb", 8000),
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
        cd {params.root:q} && rm -rf {params.workdir:q}
        test -s {params.outdir:q}/model_report.html
        """


rule summary_report_params:
    input:
        config = os.path.join(ROOT, "config", "config.yaml"),
        script = os.path.join(SCRIPTS_DIR, "report_params.py"),
    output:
        params_file = os.path.join(RESULTS, "reports", "summary_report_params.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        models = MODELS,
        manifests = summary_manifests_map(),
    threads: 1
    resources:
        mem_mb = 200,
    run:
        write_summary_report_params(
            output.params_file,
            root=params.root,
            results_dir=params.results_dir,
            models=params.models,
            manifests=params.manifests,
        )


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
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("report_mem_mb", 8000),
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
        cd {params.root:q} && rm -rf {params.workdir:q}
        test -s {params.outdir:q}/summary_report.html
        """
