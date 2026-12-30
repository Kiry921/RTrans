# Rule: dashboard -- offline interactive results dashboard.
#
# Reads ONLY declared active outputs referenced by the analysis plan
# (analysis plan inputs in common.smk; generated manifests and the TSV/JSON
# files listed in those manifests), never directory scans.  Generates a
# self-contained HTML page (inline CSS/JS/data, no CDN/network/server),
# a machine-readable dashboard_data.json and dashboard.manifest.json with
# files/file_sizes/status and explicit issues.  Step flag: steps.dashboard
# (default true), target: dashboard_all (included in `all`).

rule dashboard:
    input:
        unpack(dashboard_inputs),
    output:
        manifest = os.path.join(RESULTS, "dashboard", "dashboard.manifest.json"),
        html = os.path.join(RESULTS, "dashboard", "dashboard.html"),
        data = os.path.join(RESULTS, "dashboard", "dashboard_data.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        plan = ANALYSIS_PLAN,
        options = dashboard_config(),
        locale = report_locale(),
        redaction = reporting_redaction_config(),
        log_file = os.path.join(ROOT, LOGS, "dashboard.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("dashboard_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "dashboard.tsv")
    script:
        os.path.join(SCRIPTS_DIR, "rule_dashboard.py")
