# Rule: modern_de -- modern DE / gene set / plot stack for one model.
# Organism-independent: reads CPMs (legacy Prepare for model organisms) or
# computes CPMs from raw counts (plants/fungi/yeast), the configured count
# files, the sample table and the cached organism annotation.

rule modern_de:
    input:
        unpack(modern_de_inputs),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "modern", "modern_de.manifest.json"),
    params:
        cmd = rscript("step_modern_de.R"),
        results_dir = RESULTS,
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        model_spec_b64 = lambda wildcards: model_spec_b64(wildcards.model),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        features = ",".join(modern_de_features()),
        gene_sets = (",".join(modern_gene_sets()) or "none"),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
    threads: config.get("resources", {}).get("modern_de_threads", 1)
    resources:
        mem_mb = config.get("resources", {}).get("modern_de_mem_mb", 16000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "modern_de.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "modern_de.log"),
    shell:
        """
        mkdir -p "{params.tmpdir}" "{LOGS}/models/{wildcards.model}"
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --organism-profile-b64 {params.organism_b64} --model {params.model_name:q} --slug {wildcards.model:q} --model-spec-b64 {params.model_spec_b64:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --features {params.features:q} --gene-sets {params.gene_sets:q} > {log:q} 2>&1
        """
