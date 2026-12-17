# Rule: prepare -- normalizes counts and creates Startup.Data.rds

rule prepare:
    input:
        parameters = os.path.join(ROOT, config["parameters_file"]),
        samples = os.path.join(ROOT, config["samples"]),
        counts = counts_inputs,
    output:
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        cpm = os.path.join(RESULTS, "CPMs.tsv"),
        manifest = os.path.join(RESULTS, "prepare.manifest.json"),
    params:
        results_dir = RESULTS,
        species = config["species"],
        excel = "true" if config.get("excel_reports", True) else "false",
        extra = "",
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("prepare_mem_mb", 16000)
    log:
        os.path.join(LOGS, "prepare.log"),
    shell:
        """
        mkdir -p "{LOGS}"
        {rscript("step_prepare.R", '--parameters "{input.parameters}" --results-dir "{params.results_dir}" --species "{params.species}" --excel {params.excel} {params.extra}')} > "{log}" 2>&1
        """
