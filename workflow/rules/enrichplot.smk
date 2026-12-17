# Rule: enrichplot_viz -- modern enrichplot visualization layer per model.

def enrichplot_inputs(wildcards):
    slug = wildcards.model
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "annotation": ANNOTATION_MANIFEST,
        "scripts": script_list("step_enrichplot_viz.R", "common.R", "annotation.R", "plot_utils.R"),
    }
    if LEGACY_ENABLED and step_enabled("de", True):
        inputs["de"] = manifest_path(slug, "de")
    if step_enabled("modern_de", True):
        inputs["modern"] = os.path.join(RESULTS, "models", slug, "modern", "modern_de.manifest.json")
    return inputs


rule enrichplot_viz:
    retries: 1
    input:
        unpack(enrichplot_inputs),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "enrichplot", "enrichplot.manifest.json"),
    params:
        cmd = rscript("step_enrichplot_viz.R"),
        results_dir = RESULTS,
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        logs = os.path.join(LOGS, "models", "{model}"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("enrichplot_mem_mb", 12000),
    log:
        os.path.join(LOGS, "models", "{model}", "enrichplot_viz.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --organism-profile-b64 {params.organism_b64} --model {params.model_name:q} --slug {wildcards.model:q} > {log:q} 2>&1
        """
