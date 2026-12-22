#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``gene_panels``."""

import base64
import json
import os

from gene_panels import generate_gene_panels

params = snakemake.params
config_obj = None
if getattr(params, "config_b64", None):
    config_obj = json.loads(base64.b64decode(params.config_b64).decode("utf-8"))
models = None
if getattr(params, "models_b64", None):
    models = json.loads(base64.b64decode(params.models_b64).decode("utf-8"))
manifest, out_dir = generate_gene_panels(
    root=params.root,
    results_dir=params.results_dir,
    out_dir=params.out_dir,
    config=config_obj,
    config_path=params.config,
    models=models,
)
log_file = params.log_file
os.makedirs(os.path.dirname(log_file), exist_ok=True)
with open(log_file, "w", encoding="utf-8", newline="\n") as fh:
    fh.write(
        f"step=gene_panels status={manifest.get('status')} "
        f"panels={manifest.get('n_panels')} models={manifest.get('n_models')} "
        f"files={len(manifest.get('files') or [])} "
        f"warnings={len(manifest.get('warnings') or [])}\n"
    )
    fh.write(f"out_dir={out_dir}\n")
    fh.write(f"manifest={os.path.join(str(out_dir), 'gene_panels.manifest.json')}\n")
    for pid, info in (manifest.get("panels") or {}).items():
        fh.write(
            f"panel={pid} genes={info.get('n_genes')} "
            f"de_significant={info.get('n_de_significant')} "
            f"de_full={info.get('n_de_full')} "
            f"de_full_sheet={info.get('de_full_sheet_included')}\n"
        )
    for warning in manifest.get("warnings") or []:
        fh.write(
            f"warning [{warning.get('code')}] {warning.get('message')}\n"
        )
    for rel in manifest.get("files") or []:
        fh.write(f"wrote {rel} ({manifest.get('file_sizes', {}).get(rel)} bytes)\n")
