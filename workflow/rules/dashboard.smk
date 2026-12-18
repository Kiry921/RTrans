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
        log_file = os.path.join(ROOT, LOGS, "dashboard.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("dashboard_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "dashboard.tsv")
    run:
        from dashboard import write_dashboard

        result = write_dashboard(
            output.manifest,
            html_path=output.html,
            data_path=output.data,
            root=params.root,
            results_dir=params.results_dir,
            plan=params.plan,
            options=params.options,
        )
        import os as _os
        _os.makedirs(_os.path.dirname(params.log_file), exist_ok=True)
        with open(params.log_file, "w", encoding="utf-8", newline="\n") as _fh:
            m = result["manifest"]
            _fh.write(
                f"step=dashboard status={m['status']} models={m['n_models']} "
                f"files={len(m['files'])} issues={len(m['issues'])}\n"
            )
            for issue in m["issues"]:
                _fh.write(
                    f"{issue.get('severity', 'info')}: {issue.get('code', '')} "
                    f"[{issue.get('target', '')}] {issue.get('message', '')}\n"
                )
            for rel in m["files"]:
                _fh.write(f"wrote {rel} ({m['file_sizes'].get(rel)} bytes)\n")
