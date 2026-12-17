# Rules: Quarto HTML reports (per-model and cross-model summary).

def _abs_log(path):
    return path if os.path.isabs(path) else os.path.join(ROOT, path)


def report_inputs(wildcards):
    slug = wildcards.model
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
    }
    if LEGACY_ENABLED and step_enabled("de", True):
        inputs["de"] = manifest_path(slug, "de")
    if step_enabled("modern_de", True):
        inputs["modern"] = os.path.join(RESULTS, "models", slug, "modern", "modern_de.manifest.json")
    if step_enabled("enrichplot_viz", True):
        inputs["enrichplot"] = manifest_path(slug, "enrichplot")
    return inputs


rule report:
    input:
        unpack(report_inputs),
    output:
        html = os.path.join(RESULTS, "models", "{model}", "report", "model_report.html"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        organism_label = "{} ({})".format(ORGANISM.get("name", ORGANISM_KEY), ORGANISM_KEY),
        outdir = lambda wildcards: os.path.join(ROOT, RESULTS, "models", wildcards.model, "report"),
        workdir = lambda wildcards: os.path.join(ROOT, RESULTS, "models", wildcards.model, "report", "_render"),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        qmd = os.path.join(ROOT, "reports", "model_report.qmd"),
        logs = os.path.join(LOGS, "models", "{model}"),
        log_abs = lambda wildcards: _abs_log(os.path.join(LOGS, "models", wildcards.model, "report.log")),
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
        TMPDIR={params.tmpdir:q} quarto render model_report.qmd -P root:{params.root} -P results_dir:{params.results_dir} -P slug:{wildcards.model} -P "model:{params.model_name}" -P "organism:{params.organism_label}" --output model_report.html > {params.log_abs:q} 2>&1
        mv -f model_report.html {params.outdir:q}/model_report.html
        cd {params.root:q} && rm -rf {params.workdir:q}
        test -s {params.outdir:q}/model_report.html
        """


rule summary_report:
    input:
        de = legacy_de_manifests(),
        modern = modern_de_targets(),
        config = os.path.join(ROOT, "config", "config.yaml"),
    output:
        html = os.path.join(RESULTS, "reports", "summary_report.html"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        outdir = os.path.join(ROOT, RESULTS, "reports"),
        workdir = os.path.join(ROOT, RESULTS, "reports", "_render"),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        qmd = os.path.join(ROOT, "reports", "summary_report.qmd"),
        models_b64 = base64.b64encode(json.dumps(MODELS, ensure_ascii=False).encode("utf-8")).decode("ascii"),
        log_abs = _abs_log(os.path.join(LOGS, "summary_report.log")),
        logs = LOGS,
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
        TMPDIR={params.tmpdir:q} quarto render summary_report.qmd -P root:{params.root} -P results_dir:{params.results_dir} -P models_b64:{params.models_b64} --output summary_report.html > {params.log_abs:q} 2>&1
        mv -f summary_report.html {params.outdir:q}/summary_report.html
        cd {params.root:q} && rm -rf {params.workdir:q}
        test -s {params.outdir:q}/summary_report.html
        """
