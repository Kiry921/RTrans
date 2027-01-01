# Rules: de_excel -- modern Excel workbooks for DE results and expression
# profiles (issue #27).  Pure Python + xlsxwriter (no R dependency).
#
# Inputs are read ONLY through the active modern_de.manifest.json files and
# the files they declare (no stale-directory scans).  Legacy organisms may use
# an explicit results/CPMs.tsv fallback (declared in prepare.manifest.json)
# when cpm_matrix.tsv is not declared in the active modern manifest; the
# fallback is recorded in the workbook summary/manifest.
#
# Outputs:
#   per-model: results/models/<slug>/de_excel/de_excel.xlsx
#              results/models/<slug>/de_excel/de_excel.manifest.json
#   joint:     results/de_excel/de_excel.xlsx
#              results/de_excel/de_excel.manifest.json
#
# Missing values stay explicit NA; descriptive two-sample models are marked
# "descriptive; no p-values" and never ranked as significant.  Direction-aware
# log2FC data bars, p/FDR three-color scales, CPM color scales/log2CPM bars,
# frozen headers and autofilters are applied like the legacy Excel reports.

rule de_excel:
    input:
        unpack(de_excel_inputs),
    output:
        workbook = os.path.join(RESULTS, "models", "{model}", "de_excel", "de_excel.xlsx"),
        manifest = os.path.join(RESULTS, "models", "{model}", "de_excel", "de_excel.manifest.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        samples = lambda wildcards: os.path.join(ROOT, config["samples"]),
        slug = lambda wildcards: wildcards.model,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        organism = ORGANISM_CODE or "",
        out_dir = lambda wildcards: os.path.join(RESULTS, "models", wildcards.model, "de_excel"),
        plan = ANALYSIS_PLAN_TARGET,
        de_excel_b64 = lambda wildcards: de_excel_model_config_b64(wildcards.model),
        model_overrides_b64 = lambda wildcards: model_overrides_manifest_b64(wildcards.model),
        mode = "model",
        logs = os.path.join(LOGS, "models", "{model}"),
        log_file = os.path.join(LOGS, "models", "{model}", "de_excel.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("de_excel_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "de_excel.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "de_excel.log"),
    script:
        os.path.join(SCRIPTS_DIR, "rule_de_excel.py")


rule de_excel_joint:
    input:
        unpack(de_excel_joint_inputs),
    output:
        workbook = os.path.join(RESULTS, "de_excel", "de_excel.xlsx"),
        manifest = os.path.join(RESULTS, "de_excel", "de_excel.manifest.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        samples = lambda wildcards: os.path.join(ROOT, config["samples"]),
        models = MODELS,
        organism = ORGANISM_CODE or "",
        out_dir = os.path.join(RESULTS, "de_excel"),
        plan = ANALYSIS_PLAN_TARGET,
        de_excel_b64 = de_excel_config_b64(),
        model_overrides_b64 = model_overrides_joint_b64(),
        mode = "joint",
        logs = LOGS,
        log_file = os.path.join(LOGS, "de_excel_joint.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("de_excel_joint_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "de_excel_joint.tsv")
    log:
        os.path.join(LOGS, "de_excel_joint.log"),
    script:
        os.path.join(SCRIPTS_DIR, "rule_de_excel.py")
