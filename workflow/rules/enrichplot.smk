# Rule: enrichplot_viz -- modern enrichplot visualization layer per model.
#
# Inputs come exclusively from the active modern_de.manifest.json (checked by
# step_enrichplot_viz.R against the current model/slug/organism).  The rule
# always depends on that manifest and is only targeted when both modern_de and
# enrichplot_viz are enabled in config; old modern/enrichplot files left in a
# reused results directory are never discovered by directory scanning.

def enrichplot_inputs(wildcards):
    if not step_enabled("modern_de", True):
        raise WorkflowError(
            "enrichplot_viz requires steps.modern_de: true (inputs are read only from "
            "the active modern_de.manifest.json; stale modern/enrichplot files in a reused "
            "results directory are never used)."
        )
    slug = wildcards.model
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "annotation": ANNOTATION_MANIFEST,
        "scripts": script_list("step_enrichplot_viz.R", "common.R", "annotation.R",
                               "plot_utils.R", "enrichplot_inputs.R"),
        "modern": os.path.join(RESULTS, "models", slug, "modern", "modern_de.manifest.json"),
    }
    if LEGACY_ENABLED and step_enabled("de", True):
        inputs["de"] = manifest_path(slug, "de")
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
