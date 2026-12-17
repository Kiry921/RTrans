# Rule: de -- per-model differential expression (legacy Analyze.GLM wrapper)

rule de:
    input:
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        parameters = os.path.join(ROOT, config["parameters_file"]),
        samples = os.path.join(ROOT, config["samples"]),
    output:
        tsv = os.path.join(RESULTS, "models", "{model}", "de", "de_results.tsv"),
        rds = os.path.join(RESULTS, "models", "{model}", "de", "de_results.rds"),
        manifest = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        excel = "true" if config.get("excel_reports", True) else "false",
    threads: config.get("resources", {}).get("de_threads", 1)
    resources:
        mem_mb = config.get("resources", {}).get("de_mem_mb", 12000),
    log:
        os.path.join(LOGS, "models", "{model}", "de.log"),
    shell:
        """
        mkdir -p "{LOGS}/models/{wildcards.model}"
        {rscript("step_de.R", '--results-dir "{params.results_dir}" --species "{params.species}" --model "{params.model_name}" --slug "{wildcards.model}" --excel {params.excel}')} > "{log}" 2>&1
        """
