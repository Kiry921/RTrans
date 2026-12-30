# Rule: wgcna -- co-expression module analysis (modern WGCNA implementation).
# Requires a "WGCNA groups" table (config: wgcna_groups) and steps.wgcna: true.
# Legacy organisms use Prepare() CPMs.tsv; non-legacy organisms compute CPMs
# from validated raw counts and use the modern annotation cache.

def wgcna_inputs(wildcards):
    inputs = {
        "groups": os.path.join(ROOT, config["wgcna_groups"]),
        "scripts": script_list("step_wgcna.R", "common.R", "annotation.R",
                               "count_io.R", "count_cache.R", "analysis_plan.py"),
    }
    deps = ANALYSIS_PLAN.get("dependencies", {}).get("wgcna", [])
    if "prepare" in deps:
        inputs["cpm"] = os.path.join(RESULTS, "CPMs.tsv")
        inputs["startup"] = os.path.join(RESULTS, "Startup.Data.rds")
    else:
        inputs["annotation"] = ANNOTATION_MANIFEST
        inputs["samples"] = os.path.join(ROOT, config["samples"])
        inputs["counts"] = counts_inputs(wildcards)
    return inputs


rule wgcna:
    input:
        unpack(wgcna_inputs),
    output:
        manifest = os.path.join(RESULTS, "wgcna", "wgcna.manifest.json"),
    params:
        cmd = rscript("step_wgcna.R"),
        results_dir = RESULTS,
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        groups = config.get("wgcna_groups") or "",
        samples = config.get("samples", ""),
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        counts_cache = counts_cache_mode(),
        counts_cache_auto_max_bytes = counts_cache_auto_max_bytes(),
        max_genes = config.get("wgcna", {}).get("max_genes", 5000),
        min_module_size = config.get("wgcna", {}).get("min_module_size", 30),
        merge_cut = config.get("wgcna", {}).get("merge_cut_height", 0.25),
        hub_n = config.get("wgcna", {}).get("hub_genes", 10),
        logs = LOGS,
    threads: config.get("resources", {}).get("wgcna_threads", 4)
    resources:
        mem_mb = config.get("resources", {}).get("wgcna_mem_mb", 32000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "wgcna.tsv")
    log:
        os.path.join(LOGS, "wgcna.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --organism-profile-b64 {params.organism_b64:q} --groups {params.groups:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --counts-cache {params.counts_cache:q} --counts-cache-auto-max-bytes {params.counts_cache_auto_max_bytes} --max-genes {params.max_genes} --min-module-size {params.min_module_size} --merge-cut {params.merge_cut} --hub-n {params.hub_n} --threads {threads} > {log:q} 2>&1
        """
