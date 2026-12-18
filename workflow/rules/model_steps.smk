# Per-model legacy steps: heatmaps, inDetails, enrichment, pathway
# visualization, expression profiles.
#
# Every rule wraps workflow/scripts/step_legacy.R which calls the corresponding
# legacy function and writes a manifest under results/models/<slug>/<step_key>/.

rule heatmaps:
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        scripts = script_list("step_legacy.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "heatmaps", "heatmaps.manifest.json"),
    params:
        cmd = rscript("step_legacy.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        step = "heatmaps",
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "heatmaps.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "heatmaps.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --step {params.step} > {log:q} 2>&1
        """


rule indetails:
    retries: 1
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        scripts = script_list("step_legacy.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "indetails", "indetails.manifest.json"),
    params:
        cmd = rscript("step_legacy.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        step = "indetails",
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "indetails.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "indetails.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --step {params.step} > {log:q} 2>&1
        """


rule enrichment:
    retries: 2
    input:
        unpack(enrichment_inputs),
        scripts = script_list("step_legacy.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "enrichment_{db}_{kind}", "enrichment_{db}_{kind}.manifest.json"),
    params:
        cmd = rscript("step_legacy.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        db = lambda wildcards: wildcards.db,
        kind = lambda wildcards: wildcards.kind,
        wp_arg = lambda wildcards: (f'--wikipathways-gmt "{WIKIPATHWAYS_GMT}"' if wildcards.db == "wikipathways" else ""),
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "enrichment_{db}_{kind}.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "enrichment_{db}_{kind}.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --step enrichment --db {params.db} --kind {params.kind} {params.wp_arg} > {log:q} 2>&1
        """


rule topgo_enrichment:
    retries: 1
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        scripts = script_list("step_legacy.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "enrichment_topgo", "enrichment_topgo.manifest.json"),
    params:
        cmd = rscript("step_legacy.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "enrichment_topgo.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "enrichment_topgo.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --step enrichment --db topgo > {log:q} 2>&1
        """


rule kegg_viz:
    retries: 2
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        scripts = script_list("step_legacy.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "kegg_viz", "kegg_viz.manifest.json"),
    params:
        cmd = rscript("step_legacy.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        step = "kegg_viz",
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "kegg_viz.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "kegg_viz.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --step {params.step} > {log:q} 2>&1
        """


rule profile:
    retries: 2
    input:
        de = os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        scripts = script_list("step_legacy.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "profile_{db}", "profile_{db}.manifest.json"),
    params:
        cmd = rscript("step_legacy.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        db = lambda wildcards: wildcards.db,
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "profile_{db}.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "profile_{db}.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --step profile --db {params.db} > {log:q} 2>&1
        """


rule summaries:
    input:
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        de = legacy_de_manifests(),
        legacy_steps = legacy_step_targets(),
        scripts = script_list("step_summaries.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        manifest = os.path.join(RESULTS, "summaries", "summaries.manifest.json"),
    params:
        cmd = rscript("step_summaries.R"),
        results_dir = RESULTS,
        species = config["species"],
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("step_mem_mb", 12000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "summaries.tsv")
    log:
        os.path.join(LOGS, "summaries.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} > {log:q} 2>&1
        """
