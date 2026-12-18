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
        de_excel_b64 = de_excel_config_b64(),
        logs = os.path.join(LOGS, "models", "{model}"),
        log_file = os.path.join(LOGS, "models", "{model}", "de_excel.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("de_excel_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "de_excel.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "de_excel.log"),
    run:
        import base64 as _base64
        import json as _json
        import os as _os
        from step_de_excel import run_model_step

        _opts = None
        if params.de_excel_b64:
            _opts = _json.loads(_base64.b64decode(params.de_excel_b64).decode("utf-8"))
        _legacy_cpm = getattr(input, "legacy_cpm", None)
        _legacy_prepare = getattr(input, "legacy_prepare_manifest", None)
        result = run_model_step(
            root=params.root,
            results_dir=params.results_dir,
            config_path=params.config,
            samples_path=params.samples,
            slug=params.slug,
            model=params.model_name,
            organism=params.organism,
            manifest_path=str(input.modern),
            out_dir=params.out_dir,
            plan_path=str(input.plan),
            legacy_cpm=_legacy_cpm,
            legacy_prepare_manifest=_legacy_prepare,
            options=_opts,
        )
        _os.makedirs(params.logs, exist_ok=True)
        with open(params.log_file, "w", encoding="utf-8", newline="\n") as _fh:
            m = result["manifest"]
            _fh.write(
                f"step=de_excel scope=model model={m.get('model')} slug={m.get('slug')} "
                f"status={m.get('status')} status_detail={m.get('status_detail')} "
                f"files={len(m.get('files') or [])}\n"
                f"workbook={result['workbook_path']}\n"
                f"manifest={result['manifest_path']}\n"
            )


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
        logs = LOGS,
        log_file = os.path.join(LOGS, "de_excel_joint.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("de_excel_joint_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "de_excel_joint.tsv")
    log:
        os.path.join(LOGS, "de_excel_joint.log"),
    run:
        import base64 as _base64
        import json as _json
        import os as _os
        from step_de_excel import run_joint_step

        _opts = None
        if params.de_excel_b64:
            _opts = _json.loads(_base64.b64decode(params.de_excel_b64).decode("utf-8"))
        _legacy_cpm = getattr(input, "legacy_cpm", None)
        _legacy_prepare = getattr(input, "legacy_prepare_manifest", None)
        result = run_joint_step(
            root=params.root,
            results_dir=params.results_dir,
            config_path=params.config,
            samples_path=params.samples,
            models=params.models,
            organism=params.organism,
            out_dir=params.out_dir,
            plan_path=str(input.plan),
            legacy_cpm=_legacy_cpm,
            legacy_prepare_manifest=_legacy_prepare,
            options=_opts,
        )
        _os.makedirs(params.logs, exist_ok=True)
        with open(params.log_file, "w", encoding="utf-8", newline="\n") as _fh:
            m = result["manifest"]
            _fh.write(
                f"step=de_excel scope=joint status={m.get('status')} "
                f"status_detail={m.get('status_detail')} "
                f"files={len(m.get('files') or [])}\n"
                f"workbook={result['workbook_path']}\n"
                f"manifest={result['manifest_path']}\n"
            )
