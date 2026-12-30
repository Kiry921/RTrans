# Rule: cross_model -- study-wide comparison across all configured models.
#
# Reads only the active modern_de.manifest.json files for the configured
# models (declared as rule inputs) and the optional `cross_model:` thresholds
# in config.yaml. Writes results/cross_model/: aligned gene-by-model and
# gene-set-by-model matrices, significant-gene/intersection tables, pairwise
# similarity/cluster tables, base-R PNG plots, a standalone HTML report and
# cross_model.manifest.json. Descriptive two-sample log2FC-only models are
# kept separate from inferential DESeq2/limma models in every matrix, plot,
# cluster and intersection. Comparability fingerprints (design, covariates,
# sample-set membership, tested-gene universe) and pairwise mismatch flags
# are computed from active modern_de manifests (issue #39, warn-and-retain).

rule cross_model:
    input:
        unpack(cross_model_inputs),
    output:
        manifest = os.path.join(RESULTS, "cross_model", "cross_model.manifest.json"),
        html = os.path.join(RESULTS, "cross_model", "cross_model.html"),
    params:
        cmd = rscript("step_cross_model.R"),
        results_dir = RESULTS,
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        models_b64 = cross_model_models_b64(),
        cross_model_b64 = cross_model_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("cross_model_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "cross_model.tsv")
    log:
        os.path.join(LOGS, "cross_model.log"),
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --organism-profile-b64 {params.organism_b64:q} --models-b64 {params.models_b64:q} --cross-model-b64 {params.cross_model_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
