# Rule: benchmark_summary -- aggregate Snakemake benchmark files.
#
# Raw benchmark TSVs are written by Snakemake next to `benchmark:` directives
# under logs/benchmarks/ (never under results/, so canonical result manifests
# and check_results.py semantics are unchanged).  This opt-in target scans the
# existing benchmark files (standard or --benchmark-extended format), records
# explicit issues for missing/broken/incomplete files, and writes:
#   logs/benchmarks/summary/benchmark_jobs.tsv
#   logs/benchmarks/summary/benchmark_summary.tsv       (rule + model)
#   logs/benchmarks/summary/benchmark_by_rule.tsv       (rule, all models)
#   logs/benchmarks/summary/benchmark_summary.html
#   logs/benchmarks/summary/benchmark_summary.manifest.json
#
# The target is intentionally NOT part of `all`: benchmarking is optional
# execution telemetry and must not change existing default DAG/targets.

import glob as _benchmark_glob


def benchmark_summary_inputs(wildcards=None):
    """Track existing benchmark TSVs so the summary refreshes when they appear/change."""
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "script": os.path.join(SCRIPTS_DIR, "summarize_benchmarks.py"),
    }
    bench_root = _root_path(BENCHMARK_DIR)
    if os.path.isdir(bench_root):
        summary_root = os.path.abspath(_root_path(BENCHMARK_SUMMARY_DIR))
        files = sorted(
            p for p in _benchmark_glob.glob(os.path.join(bench_root, "**", "*.tsv"), recursive=True)
            if not os.path.abspath(p).startswith(summary_root + os.sep)
        )
        for i, path in enumerate(files):
            inputs[f"benchmark_{i}"] = path
    return inputs


rule benchmark_summary:
    input:
        unpack(benchmark_summary_inputs),
    output:
        manifest = os.path.join(BENCHMARK_SUMMARY_DIR, "benchmark_summary.manifest.json"),
        summary = os.path.join(BENCHMARK_SUMMARY_DIR, "benchmark_summary.tsv"),
        by_rule = os.path.join(BENCHMARK_SUMMARY_DIR, "benchmark_by_rule.tsv"),
        jobs = os.path.join(BENCHMARK_SUMMARY_DIR, "benchmark_jobs.tsv"),
        html = os.path.join(BENCHMARK_SUMMARY_DIR, "benchmark_summary.html"),
    params:
        benchmarks_dir = lambda wildcards: _root_path(BENCHMARK_DIR),
        out_dir = lambda wildcards: _root_path(BENCHMARK_SUMMARY_DIR),
        log_file = lambda wildcards: _root_path(os.path.join(LOGS, "benchmark_summary.log")),
    threads: 1
    resources:
        mem_mb = 500,
    log:
        os.path.join(LOGS, "benchmark_summary.log"),
    run:
        import os as _os
        from summarize_benchmarks import write_benchmark_summary

        _os.makedirs(params.out_dir, exist_ok=True)
        _os.makedirs(_os.path.dirname(params.log_file), exist_ok=True)
        result = write_benchmark_summary(
            out_dir=params.out_dir,
            benchmarks_dir=params.benchmarks_dir,
            resources_config=config.get("resources", {}),
        )
        with open(params.log_file, "w", encoding="utf-8", newline="\n") as _fh:
            m = result["manifest"]
            _fh.write(
                "status={} files={} jobs={} issues={} errors={} warnings={}\n"
                "summary={}\n".format(
                    m.get("status"), m.get("scanned_file_count"),
                    m.get("job_count"), m.get("issue_count"),
                    m.get("error_count"), m.get("warning_count"),
                    _os.path.join(params.out_dir, "benchmark_summary.tsv"),
                )
            )


rule benchmarks_all:
    input:
        os.path.join(BENCHMARK_SUMMARY_DIR, "benchmark_summary.manifest.json")
