#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``enrichment_summary``."""

import base64
import json
import os

from enrichment_summary import run_enrichment_summary

params = snakemake.params
config_obj = None
models = None
organism = None
if getattr(params, "config_b64", None):
    config_obj = json.loads(base64.b64decode(params.config_b64).decode("utf-8"))
if getattr(params, "models_b64", None):
    models = json.loads(base64.b64decode(params.models_b64).decode("utf-8"))
if getattr(params, "organism_b64", None):
    organism = json.loads(base64.b64decode(params.organism_b64).decode("utf-8"))
result = run_enrichment_summary(
    root=params.root,
    results_dir=params.results_dir,
    out_dir=params.out_dir,
    config_obj=config_obj,
    config_path=params.config,
    plan_path=params.plan,
    models=models,
    organism=organism,
)
manifest = result["manifest"]
log_file = params.log_file
os.makedirs(os.path.dirname(log_file), exist_ok=True)
with open(log_file, "w", encoding="utf-8", newline="\n") as fh:
    fh.write(
        f"step=enrichment_summary status={manifest.get('status')} "
        f"sets={len(manifest.get('sets') or [])} "
        f"files={len(manifest.get('files') or [])} "
        f"workbook={manifest.get('workbook', {}).get('status')}\n"
    )
    fh.write(f"out_dir={result['out_dir']}\n")
    fh.write(f"manifest={result['manifest_path']}\n")
    for warning in manifest.get("warnings") or []:
        fh.write(
            f"warning [{warning.get('code')}] {warning.get('collection_id')} "
            f"{warning.get('model')}: {warning.get('message')}\n"
        )
    for rel in manifest.get("files") or []:
        fh.write(f"wrote {rel} ({manifest.get('file_sizes', {}).get(rel)} bytes)\n")
