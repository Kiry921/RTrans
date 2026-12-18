# Rule: run_manifest -- versioned run provenance, checksums and archives.
#
# Runs after all enabled outputs (analysis plan, step manifests, reports, QC,
# annotation coverage, ...) and writes:
#   * results/run_manifest.json (canonical latest run manifest),
#   * results/runs/<run_id>/run_manifest.json (+ resolved_config.json,
#     analysis_plan.json, environment.lock.yaml snapshots),
#   * results/runs/index.json and results/runs/active_run.json.
#
# Previous runs are archived by unique run_id and never overwritten by a new
# run.  A retry of an incomplete/failed active run resumes the same run_id; a
# new invocation after a completed run (or after the experiment fingerprint
# changed) creates a new run_id.  Integrity checks and optional RO-Crate export
# are provided by bin/check_run.py.

rule run_manifest:
    input:
        unpack(run_manifest_inputs),
    output:
        manifest = os.path.join(RESULTS, "run_manifest.json"),
    params:
        root = ROOT,
        results_dir = RESULTS,
        validation_report = VALIDATION_REPORT,
        config_files = CONFIG_SOURCES,
        options = (config.get("run_manifest", {}) if isinstance(config.get("run_manifest"), dict) else {}),
        log_file = os.path.join(LOGS, "run_manifest.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("run_manifest_mem_mb", 500),
    benchmark:
        os.path.join(LOGS, "benchmarks", "run_manifest.tsv")
    run:
        import os as _os
        from run_manifest import write_run_manifest

        result = write_run_manifest(
            root=params.root,
            config=config,
            results_dir=params.results_dir,
            validation_report=params.validation_report,
            config_files=params.config_files,
            mode="auto",
            status="completed",
            output_path=output.manifest,
            options=params.options,
        )
        _os.makedirs(_os.path.dirname(params.log_file), exist_ok=True)
        with open(params.log_file, "w", encoding="utf-8", newline="\n") as _fh:
            m = result["manifest"]
            _fh.write(
                f"run_id={m['run_id']} mode={m['mode']} status={m['status']} "
                f"parent={m.get('parent_run_id')} artifacts={m['artifacts']['count']} "
                f"warnings={m['warning_count']} fallbacks={m['fallback_count']}\n"
                f"archive={result['archive_dir']}\n"
                f"manifest={result['output_path']}\n"
            )
