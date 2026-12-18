# Rule: de -- per-model differential expression (legacy Analyze.GLM wrapper)

rule de:
    input:
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        parameters = os.path.join(
            ROOT, config.get("parameters_file") or "config/__parameters_file_missing__.xlsx"
        ),
        samples = os.path.join(ROOT, config["samples"]),
        scripts = script_list("step_de.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        tsv = os.path.join(RESULTS, "models", "{model}", "de", "de_results.tsv"),
        rds = os.path.join(RESULTS, "models", "{model}", "de", "de_results.rds"),
        manifest = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
    params:
        cmd = rscript("step_de.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        excel = "true" if config.get("excel_reports", True) else "false",
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: config.get("resources", {}).get("de_threads", 1)
    resources:
        mem_mb = config.get("resources", {}).get("de_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "de.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "de.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --excel {params.excel} > {log:q} 2>&1
        """
