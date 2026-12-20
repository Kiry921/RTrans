#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``run_manifest`` (issue #33).

Executed through Snakemake's ``script:`` directive in a dedicated subprocess so
``benchmark:`` CPU/memory measurements belong to this job rather than to the
long-lived Snakemake controller process.
"""

import os

from run_manifest import write_run_manifest

params = snakemake.params
result = write_run_manifest(
    root=params.root,
    config=snakemake.config,
    results_dir=params.results_dir,
    validation_report=params.validation_report,
    config_files=params.config_files,
    mode="auto",
    status="completed",
    output_path=snakemake.output.manifest,
    options=params.options,
)
os.makedirs(os.path.dirname(params.log_file), exist_ok=True)
with open(params.log_file, "w", encoding="utf-8", newline="\n") as _fh:
    m = result["manifest"]
    _fh.write(
        f"run_id={m['run_id']} mode={m['mode']} status={m['status']} "
        f"parent={m.get('parent_run_id')} artifacts={m['artifacts']['count']} "
        f"warnings={m['warning_count']} fallbacks={m['fallback_count']}\n"
        f"archive={result['archive_dir']}\n"
        f"manifest={result['output_path']}\n"
    )
