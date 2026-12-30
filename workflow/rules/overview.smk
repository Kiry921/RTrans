# Rule: overview -- unified offline entry point results/index.html.
#
# Reads ONLY active manifest-declared outputs (analysis plan, model manifests,
# gene_lookup, gene_families, cross_model, qc, annotation_coverage and existing
# linked reports) and writes:
#   * results/index.html (self-contained offline report),
#   * results/overview/{overview.manifest.json,overview_data.json,findings.tsv,
#     findings.json,family_summary.tsv}.
# Runs before run_manifest so all overview artifacts are covered by provenance.

rule overview:
    input:
        unpack(overview_inputs),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "overview", "overview.manifest.json")),
        html = norm_smk_path(os.path.join(RESULTS, "index.html")),
        data = norm_smk_path(os.path.join(RESULTS, "overview", "overview_data.json")),
        findings_tsv = norm_smk_path(os.path.join(RESULTS, "overview", "findings.tsv")),
        findings_json = norm_smk_path(os.path.join(RESULTS, "overview", "findings.json")),
        family_summary = norm_smk_path(os.path.join(RESULTS, "overview", "family_summary.tsv")),
    params:
        root = ROOT,
        results_dir = RESULTS,
        out_dir = _root_path(os.path.join(RESULTS, "overview")),
        html_path = _root_path(os.path.join(RESULTS, "index.html")),
        config = config,
        plan = ANALYSIS_PLAN,
        locale = report_locale(),
        log_file = os.path.join(LOGS, "overview.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("overview_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "overview.tsv")
    script:
        os.path.join(SCRIPTS_DIR, "rule_overview.py")
