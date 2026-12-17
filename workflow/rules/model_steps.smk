# Per-model legacy steps: heatmaps, inDetails, enrichment, pathway
# visualization, expression profiles.
#
# Every rule wraps workflow/scripts/step_legacy.R which calls the corresponding
# legacy function and writes a manifest under results/models/<slug>/<step_key>/.

rule heatmaps:
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "heatmaps", "heatmaps.manifest.json"),
    params:
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        step = "heatmaps",
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    log:
        os.path.join(LOGS, "models", "{model}", "heatmaps.log"),
    shell:
        """
        mkdir -p "{LOGS}/models/{wildcards.model}"
        {rscript("step_legacy.R", '--results-dir "{params.results_dir}" --species "{params.species}" --model "{params.model_name}" --slug "{wildcards.model}" --step {params.step}')} > "{log}" 2>&1
        """


rule indetails:
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "indetails", "indetails.manifest.json"),
    params:
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        step = "indetails",
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    log:
        os.path.join(LOGS, "models", "{model}", "indetails.log"),
    shell:
        """
        mkdir -p "{LOGS}/models/{wildcards.model}"
        {rscript("step_legacy.R", '--results-dir "{params.results_dir}" --species "{params.species}" --model "{params.model_name}" --slug "{wildcards.model}" --step {params.step}')} > "{log}" 2>&1
        """


rule enrichment:
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "enrichment_{db}_{kind}", "enrichment_{db}_{kind}.manifest.json"),
    params:
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        db = lambda wildcards: wildcards.db,
        kind = lambda wildcards: wildcards.kind,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    log:
        os.path.join(LOGS, "models", "{model}", "enrichment_{db}_{kind}.log"),
    shell:
        """
        mkdir -p "{LOGS}/models/{wildcards.model}"
        {rscript("step_legacy.R", '--results-dir "{params.results_dir}" --species "{params.species}" --model "{params.model_name}" --slug "{wildcards.model}" --step enrichment --db {params.db} --kind {params.kind}')} > "{log}" 2>&1
        """


rule kegg_viz:
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "kegg_viz", "kegg_viz.manifest.json"),
    params:
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        step = "kegg_viz",
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    log:
        os.path.join(LOGS, "models", "{model}", "kegg_viz.log"),
    shell:
        """
        mkdir -p "{LOGS}/models/{wildcards.model}"
        {rscript("step_legacy.R", '--results-dir "{params.results_dir}" --species "{params.species}" --model "{params.model_name}" --slug "{wildcards.model}" --step {params.step}')} > "{log}" 2>&1
        """


rule profile:
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "profile_{db}", "profile_{db}.manifest.json"),
    params:
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        db = lambda wildcards: wildcards.db,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    log:
        os.path.join(LOGS, "models", "{model}", "profile_{db}.log"),
    shell:
        """
        mkdir -p "{LOGS}/models/{wildcards.model}"
        {rscript("step_legacy.R", '--results-dir "{params.results_dir}" --species "{params.species}" --model "{params.model_name}" --slug "{wildcards.model}" --step profile --db {params.db}')} > "{log}" 2>&1
        """


rule summaries:
    input:
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        de = expand(os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
                    model=enabled_models("de", True)),
    output:
        manifest = os.path.join(RESULTS, "summaries.manifest.json"),
    params:
        results_dir = RESULTS,
        species = config["species"],
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    log:
        os.path.join(LOGS, "summaries.log"),
    shell:
        """
        mkdir -p "{LOGS}"
        {rscript("step_summaries.R", '--results-dir "{params.results_dir}" --species "{params.species}"')} > "{log}" 2>&1
        """
