#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``dashboard`` (issue #33).

Executed through Snakemake's ``script:`` directive in a dedicated subprocess so
``benchmark:`` CPU/memory measurements belong to this job rather than to the
long-lived Snakemake controller process.
"""

import os

from dashboard import write_dashboard

params = snakemake.params
result = write_dashboard(
    snakemake.output.manifest,
    html_path=snakemake.output.html,
    data_path=snakemake.output.data,
    root=params.root,
    results_dir=params.results_dir,
    plan=params.plan,
    options=params.options,
    locale=params.locale,
    redaction=getattr(params, "redaction", None),
)
os.makedirs(os.path.dirname(params.log_file), exist_ok=True)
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
