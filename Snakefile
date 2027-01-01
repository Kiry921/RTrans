# RTrans Snakemake workflow
#
# Run from the project root:
#   snakemake -n                    # dry-run of the default target (all)
#   snakemake prepare --cores 1     # only the prepare step (legacy organisms)
#   snakemake annotations_all --cores 1  # download/refresh annotation cache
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
include: os.path.join(ROOT, "workflow", "rules", "annotation_coverage.smk")
include: os.path.join(ROOT, "workflow", "rules", "prepare.smk")
include: os.path.join(ROOT, "workflow", "rules", "de.smk")
include: os.path.join(ROOT, "workflow", "rules", "model_steps.smk")
include: os.path.join(ROOT, "workflow", "rules", "modern_de.smk")
include: os.path.join(ROOT, "workflow", "rules", "de_comparison.smk")
include: os.path.join(ROOT, "workflow", "rules", "de_excel.smk")
include: os.path.join(ROOT, "workflow", "rules", "enrichplot.smk")
include: os.path.join(ROOT, "workflow", "rules", "enrichment_summary.smk")
include: os.path.join(ROOT, "workflow", "rules", "qc.smk")
include: os.path.join(ROOT, "workflow", "rules", "survival.smk")
include: os.path.join(ROOT, "workflow", "rules", "time_course.smk")
include: os.path.join(ROOT, "workflow", "rules", "batch_sensitivity.smk")
include: os.path.join(ROOT, "workflow", "rules", "advanced_clustering.smk")
include: os.path.join(ROOT, "workflow", "rules", "unwanted_variation.smk")


include: os.path.join(ROOT, "workflow", "rules", "bias_diagnostics.smk")
include: os.path.join(ROOT, "workflow", "rules", "cross_model.smk")
include: os.path.join(ROOT, "workflow", "rules", "merged_models.smk")
include: os.path.join(ROOT, "workflow", "rules", "peaks_de.smk")
include: os.path.join(ROOT, "workflow", "rules", "gene_families.smk")
include: os.path.join(ROOT, "workflow", "rules", "gene_lookup.smk")
include: os.path.join(ROOT, "workflow", "rules", "gene_panels.smk")
include: os.path.join(ROOT, "workflow", "rules", "advanced_steps.smk")
include: os.path.join(ROOT, "workflow", "rules", "wgcna.smk")
include: os.path.join(ROOT, "workflow", "rules", "reports.smk")
include: os.path.join(ROOT, "workflow", "rules", "dashboard.smk")
include: os.path.join(ROOT, "workflow", "rules", "overview.smk")
include: os.path.join(ROOT, "workflow", "rules", "run_manifest.smk")
include: os.path.join(ROOT, "workflow", "rules", "publication.smk")
include: os.path.join(ROOT, "workflow", "rules", "benchmarks.smk")


# ANALYSIS_PLAN_TARGET is also defined in common.smk (same path).
ANALYSIS_PLAN_TARGET = os.path.join(RESULTS, "analysis_plan.json")


def analysis_plan_rule_inputs(wildcards=None):
    profile_file = (ANALYSIS_PLAN.get("profile_source") or {}).get("path") or os.path.join(
        "workflow", "organisms.yaml"
    )
    if not os.path.isabs(profile_file):
        profile_file = os.path.join(ROOT, profile_file)
    return {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "organisms": profile_file,
        "script": os.path.join(SCRIPTS_DIR, "analysis_plan.py"),
        "large_dataset": os.path.join(SCRIPTS_DIR, "large_dataset.py"),
        "overrides_script": os.path.join(SCRIPTS_DIR, "model_overrides.py"),
        "input_mode_script": os.path.join(SCRIPTS_DIR, "input_mode.py"),
        "rule_script": os.path.join(SCRIPTS_DIR, "rule_analysis_plan.py"),
    }


rule analysis_plan:
    input:
        unpack(analysis_plan_rule_inputs),
    output:
        plan = ANALYSIS_PLAN_TARGET,
    params:
        root = ROOT,
        plan = ANALYSIS_PLAN,
    threads: 1
    resources:
        mem_mb = 200,
    benchmark:
        os.path.join(LOGS, "benchmarks", "analysis_plan.tsv")
    script:
        os.path.join(SCRIPTS_DIR, "rule_analysis_plan.py")


rule annotations_all:
    input:
        ANNOTATION_MANIFEST


rule annotation_coverage_all:
    input:
        annotation_coverage_targets()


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


rule modern_de_design_all:
    input:
        modern_de_stage_targets("design")


rule modern_de_de_all:
    input:
        modern_de_stage_targets("de")


rule modern_de_genesets_all:
    input:
        modern_de_stage_targets("genesets")


rule modern_de_plots_all:
    input:
        modern_de_stage_targets("plots")


rule de_comparison_all:
    input:
        de_comparison_targets()


rule de_excel_all:
    input:
        de_excel_targets()


rule de_excel_joint_all:
    input:
        de_excel_joint_targets()


rule enrichplot_all:
    input:
        enrichplot_targets()


rule enrichment_summary_all:
    input:
        enrichment_summary_targets()


rule wgcna_all:
    input:
        wgcna_targets()


rule qc_all:
    input:
        qc_targets()


rule survival_all:
    input:
        survival_targets()


rule time_course_all:
    input:
        time_course_targets()


rule batch_sensitivity_all:
    input:
        batch_sensitivity_targets()


rule advanced_clustering_all:
    input:
        advanced_clustering_targets()
rule unwanted_variation_all:
    input:
        unwanted_variation_targets()


rule bias_diagnostics_all:
    input:
        bias_diagnostics_targets()


rule cross_model_all:
    input:
        cross_model_targets()


rule merged_models_all:
    input:
        merged_models_targets()


rule peaks_de_all:
    input:
        peaks_de_targets()


rule gene_families_all:
    input:
        gene_families_targets()


rule gene_lookup_all:
    input:
        gene_lookup_targets()


rule gene_panels_all:
    input:
        gene_panels_targets()


rule advanced_all:
    input:
        advanced_all_targets()


rule de_uncertainty_all:
    input:
        advanced_step_targets("de_uncertainty")


rule enrichment_modules_all:
    input:
        advanced_step_targets("enrichment_modules")


rule pathway_activity_de_all:
    input:
        advanced_step_targets("pathway_activity_de")


rule plant_annotation_all:
    input:
        advanced_step_targets("plant_annotation")


rule regulator_activity_all:
    input:
        advanced_step_targets("regulator_activity")


rule contrast_meta_all:
    input:
        advanced_step_targets("contrast_meta")


rule robustness_all:
    input:
        advanced_step_targets("robustness")


rule isoform_dtu_all:
    input:
        advanced_step_targets("isoform_dtu")


rule external_validation_all:
    input:
        advanced_step_targets("external_validation")


rule reporting_checklist_all:
    input:
        advanced_step_targets("reporting_checklist")


rule reports_all:
    input:
        report_targets()


rule dashboard_all:
    input:
        dashboard_targets()


rule overview_all:
    input:
        overview_targets()


rule run_manifest_all:
    input:
        run_manifest_targets()


rule publication_all:
    input:
        publication_targets()


rule all:
    default_target: True
    input:
        all_targets(),
