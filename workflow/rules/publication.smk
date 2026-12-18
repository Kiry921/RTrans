# Rule: publication -- generate publication Methods/DOCX, software versions,
# BibTeX references and supplementary tables from the actual config/manifests.
#
# Outputs under results/publication/ (validated by publication.manifest.json
# via bin/check_results.py).  Publication runs after enabled analysis steps,
# reports and run_manifest so recorded versions, timings, fallbacks and skipped
# statuses are factual; disabled/skipped steps are never credited.

rule publication:
    input:
        unpack(publication_inputs),
    output:
        manifest = os.path.join(RESULTS, "publication", "publication.manifest.json"),
        methods_md = os.path.join(RESULTS, "publication", "methods.md"),
        methods_docx = os.path.join(RESULTS, "publication", "methods.docx"),
        software = os.path.join(RESULTS, "publication", "software_versions.tsv"),
        references = os.path.join(RESULTS, "publication", "references.bib"),
        samples_tsv = os.path.join(RESULTS, "publication", "supplementary_tables", "samples.tsv"),
        sample_groups = os.path.join(RESULTS, "publication", "supplementary_tables", "sample_groups.tsv"),
        models_design = os.path.join(RESULTS, "publication", "supplementary_tables", "models_design.tsv"),
        de_methods = os.path.join(RESULTS, "publication", "supplementary_tables", "de_methods.tsv"),
        de_comparison = os.path.join(RESULTS, "publication", "supplementary_tables", "de_comparison.tsv"),
        qc_summary = os.path.join(RESULTS, "publication", "supplementary_tables", "qc_summary.tsv"),
        resources_timings = os.path.join(RESULTS, "publication", "supplementary_tables", "resources_timings.tsv"),
        skipped_fallbacks = os.path.join(RESULTS, "publication", "supplementary_tables", "skipped_fallbacks.tsv"),
    params:
        script = os.path.join(SCRIPTS_DIR, "publication.py"),
        config_file = os.path.join(ROOT, "config", "config.yaml"),
        config_b64 = effective_config_b64(),
        results_dir = RESULTS,
        out_dir = lambda wildcards: norm_smk_path(_root_path(os.path.join(RESULTS, "publication"))),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("publication_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "publication.tsv")
    log:
        os.path.join(LOGS, "publication.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        python3 {params.script:q} --root {ROOT:q} --config {params.config_file:q} --config-b64 {params.config_b64:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} > {log:q} 2>&1
        """
