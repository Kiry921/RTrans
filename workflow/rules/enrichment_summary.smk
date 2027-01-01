# Rule: enrichment_summary -- opt-in multiple named custom GO/gene-set
# expression profiles and cross-model enrichment summary tables/workbook
# (issue #85).
#
# Reads ONLY the normalized annotation cache collections
# (resources/annotation_cache/<code>/sets/<id>.tsv.gz + annotation.manifest.json)
# and active per-model modern_de.manifest.json files declared through the
# shared analysis plan.  Writes:
#   results/enrichment_summary/enrichment_summary.manifest.json
#   results/enrichment_summary/{enrichment_summary,top_terms,set_status,
#       provenance,profile_index,direction_consistency,cross_model_terms}.tsv
#   results/enrichment_summary/profiles/<slug>/<set>/profile.tsv (+ enrichment.tsv,
#       profile_genes.tsv)
#   optional results/enrichment_summary/enrichment_summary.xlsx
# Disabled by default; enable with `steps.enrichment_summary: true` and an
# explicit `enrichment_summary: {sets: [...]}` block.

rule enrichment_summary:
    input:
        unpack(enrichment_summary_inputs),
    output:
        manifest = norm_smk_path(os.path.join(
            RESULTS, "enrichment_summary", "enrichment_summary.manifest.json"
        )),
    params:
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        plan = norm_smk_path(ANALYSIS_PLAN_TARGET),
        out_dir = _root_path(os.path.join(RESULTS, "enrichment_summary")),
        config_b64 = effective_config_b64(),
        models_b64 = cross_model_models_b64(),
        organism_b64 = ORGANISM_B64,
        log_file = os.path.join(LOGS, "enrichment_summary.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("enrichment_summary_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "enrichment_summary.tsv")
    log:
        os.path.join(LOGS, "enrichment_summary.log"),
    script:
        os.path.join(SCRIPTS_DIR, "rule_enrichment_summary.py")
