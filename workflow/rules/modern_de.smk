# Rule: modern_de -- modern DE / gene set / plot stack for one model.
# Independent of the legacy directory layout: reads results/CPMs.tsv, the
# configured count files and the sample table; writes everything under
# results/models/<slug>/modern/.

rule modern_de:
    input:
        startup = os.path.join(RESULTS, "Startup.Data.rds"),
        cpm = os.path.join(RESULTS, "CPMs.tsv"),
        samples = os.path.join(ROOT, config["samples"]),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "modern", "modern_de.manifest.json"),
    params:
        cmd = rscript("step_modern_de.R"),
        results_dir = RESULTS,
        species = config["species"],
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        features = ",".join(modern_de_features()),
        gene_sets = ",".join(modern_gene_sets()),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
    threads: config.get("resources", {}).get("modern_de_threads", 1)
    resources:
        mem_mb = config.get("resources", {}).get("modern_de_mem_mb", 16000),
    log:
        os.path.join(LOGS, "models", "{model}", "modern_de.log"),
    shell:
        """
        mkdir -p "{params.tmpdir}" "{LOGS}/models/{wildcards.model}"
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --model {params.model_name:q} --slug {wildcards.model:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --features {params.features:q} --gene-sets {params.gene_sets:q} > {log:q} 2>&1
        """
