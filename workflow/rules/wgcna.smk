# Rule: wgcna -- co-expression module analysis (modern WGCNA implementation).
# Requires a "WGCNA groups" table (config: wgcna_groups) and steps.wgcna: true.

rule wgcna:
    input:
        cpm = os.path.join(RESULTS, "CPMs.tsv"),
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        groups = lambda wildcards: os.path.join(ROOT, config["wgcna_groups"]),
        scripts = script_list("step_wgcna.R", "common.R", "annotation.R"),
    output:
        manifest = os.path.join(RESULTS, "wgcna", "wgcna.manifest.json"),
    params:
        cmd = rscript("step_wgcna.R"),
        results_dir = RESULTS,
        species = config["species"],
        groups = config.get("wgcna_groups") or "",
        max_genes = config.get("wgcna", {}).get("max_genes", 5000),
        min_module_size = config.get("wgcna", {}).get("min_module_size", 30),
        merge_cut = config.get("wgcna", {}).get("merge_cut_height", 0.25),
        hub_n = config.get("wgcna", {}).get("hub_genes", 10),
        logs = LOGS,
    threads: config.get("resources", {}).get("wgcna_threads", 4)
    resources:
        mem_mb = config.get("resources", {}).get("wgcna_mem_mb", 32000),
    log:
        os.path.join(LOGS, "wgcna.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --groups {params.groups:q} --max-genes {params.max_genes} --min-module-size {params.min_module_size} --merge-cut {params.merge_cut} --hub-n {params.hub_n} --threads {threads} > {log:q} 2>&1
        """
