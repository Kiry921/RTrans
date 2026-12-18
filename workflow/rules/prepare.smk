# Rule: prepare -- normalizes counts and creates Startup.Data.rds

rule prepare:
    retries: 1
    input:
        parameters = os.path.join(
            ROOT, config.get("parameters_file") or "config/__parameters_file_missing__.xlsx"
        ),
        samples = os.path.join(ROOT, config["samples"]),
        counts = counts_inputs,
        scripts = script_list("step_prepare.R", "common.R", "annotation.R", "plot_utils.R"),
        legacy = legacy_method_scripts(),
    output:
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        cpm = os.path.join(RESULTS, "CPMs.tsv"),
        manifest = os.path.join(RESULTS, "prepare.manifest.json"),
    params:
        cmd = rscript("step_prepare.R"),
        results_dir = RESULTS,
        species = config["species"],
        excel = "true" if config.get("excel_reports", True) else "false",
        logs = LOGS,
        extra = "",
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("prepare_mem_mb", 16000)
    benchmark:
        os.path.join(LOGS, "benchmarks", "prepare.tsv")
    log:
        os.path.join(LOGS, "prepare.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --parameters {input.parameters:q} --results-dir {params.results_dir:q} --species {params.species:q} --excel {params.excel} {params.extra} > {log:q} 2>&1
        """
