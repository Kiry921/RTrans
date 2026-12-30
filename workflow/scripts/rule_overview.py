#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``overview``."""

import os

from overview import generate_overview

params = snakemake.params
manifest, _payload = generate_overview(
    root=params.root,
    results_dir=params.results_dir,
    out_dir=params.out_dir,
    html_path=params.html_path,
    config=params.config,
    plan=params.plan,
    locale=params.locale,
)
log_file = params.log_file
os.makedirs(os.path.dirname(log_file), exist_ok=True)
with open(log_file, "w", encoding="utf-8", newline="\n") as fh:
    fh.write(
        f"step=overview status={manifest['status']} findings={manifest['n_findings']} "
        f"models={manifest['n_models']} families={manifest['families']['status']} "
        f"files={len(manifest['files'])}\n"
    )
    for warning in manifest.get("warnings") or []:
        fh.write(
            f"warning [{warning.get('code')}] {warning.get('target')}: {warning.get('message')}\n"
        )
    for rel in manifest.get("files") or []:
        fh.write(f"wrote {rel} ({manifest['file_sizes'].get(rel)} bytes)\n")
