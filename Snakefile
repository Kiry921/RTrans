# RTrans Snakemake workflow
#
# Run from the project root:
#   snakemake -n                    # dry-run of the default target (all)
#   snakemake prepare --cores 1     # only the prepare step
#   snakemake de_all --cores 4      # DE for all configured models
#   snakemake enrichment_all --cores 8
#   snakemake results/models/<slug>/de/de.manifest.json --cores 1
#
# All configuration lives in config/config.yaml (see
# workflow/schemas/config.schema.yaml).

import os

ROOT = os.path.dirname(os.path.abspath(workflow.snakefile))
configfile: os.path.join(ROOT, "config", "config.yaml")

include: os.path.join(ROOT, "workflow", "rules", "common.smk")
include: os.path.join(ROOT, "workflow", "rules", "resources.smk")
include: os.path.join(ROOT, "workflow", "rules", "prepare.smk")
include: os.path.join(ROOT, "workflow", "rules", "de.smk")
include: os.path.join(ROOT, "workflow", "rules", "model_steps.smk")
include: os.path.join(ROOT, "workflow", "rules", "modern_de.smk")
include: os.path.join(ROOT, "workflow", "rules", "enrichplot.smk")
include: os.path.join(ROOT, "workflow", "rules", "wgcna.smk")
include: os.path.join(ROOT, "workflow", "rules", "reports.smk")


rule de_all:
    input:
        expand(os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
               model=enabled_models("de", True))


rule heatmaps_all:
    input:
        per_model_targets("heatmaps", "heatmaps")


rule indetails_all:
    input:
        per_model_targets("indetails", "indetails")


rule enrichment_all:
    input:
        enrichment_targets()


rule kegg_viz_all:
    input:
        per_model_targets("kegg_viz", "kegg_viz")


rule profiles_all:
    input:
        profile_targets()


rule modern_de_all:
    input:
        modern_de_targets()


rule enrichplot_all:
    input:
        enrichplot_targets()


rule wgcna_all:
    input:
        wgcna_targets()


rule reports_all:
    input:
        report_targets()


rule all:
    default_target: True
    input:
        os.path.join(RESULTS, "prepare.manifest.json"),
        expand(os.path.join(RESULTS, "models", "{model}", "de", "de.manifest.json"),
               model=enabled_models("de", True)),
        per_model_targets("heatmaps", "heatmaps"),
        per_model_targets("indetails", "indetails"),
        enrichment_targets(),
        per_model_targets("kegg_viz", "kegg_viz"),
        profile_targets(),
        [os.path.join(RESULTS, "summaries.manifest.json")] if step_enabled("summaries", True) else [],
        modern_de_targets(),
        enrichplot_targets(),
        wgcna_targets(),
        report_targets(),
