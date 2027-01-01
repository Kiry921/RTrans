#!/usr/bin/env python3
"""External Snakemake script entry point for ``de_excel``/``de_excel_joint``.

Executed through Snakemake's ``script:`` directive in a dedicated subprocess so
``benchmark:`` CPU/memory measurements belong to this job rather than to the
long-lived Snakemake controller process (issue #33).  The rule params select
per-model (``mode = "model"``) or joint (``mode = "joint"``) processing.
"""

import base64 as _base64
import json as _json
import os as _os

from step_de_excel import run_joint_step, run_model_step

params = snakemake.params
_opts = None
if params.de_excel_b64:
    _opts = _json.loads(_base64.b64decode(params.de_excel_b64).decode("utf-8"))
_model_overrides = None
_overrides_b64 = getattr(params, "model_overrides_b64", "")
if _overrides_b64:
    _model_overrides = _json.loads(_base64.b64decode(_overrides_b64).decode("utf-8"))
_legacy_cpm = getattr(snakemake.input, "legacy_cpm", None)
_legacy_prepare = getattr(snakemake.input, "legacy_prepare_manifest", None)
if params.mode == "joint":
    result = run_joint_step(
        root=params.root,
        results_dir=params.results_dir,
        config_path=params.config,
        samples_path=params.samples,
        models=params.models,
        organism=params.organism,
        out_dir=params.out_dir,
        plan_path=str(snakemake.input.plan),
        legacy_cpm=_legacy_cpm,
        legacy_prepare_manifest=_legacy_prepare,
        options=_opts,
        model_overrides=_model_overrides,
    )
else:
    result = run_model_step(
        root=params.root,
        results_dir=params.results_dir,
        config_path=params.config,
        samples_path=params.samples,
        slug=params.slug,
        model=params.model_name,
        organism=params.organism,
        manifest_path=str(snakemake.input.modern),
        out_dir=params.out_dir,
        plan_path=str(snakemake.input.plan),
        legacy_cpm=_legacy_cpm,
        legacy_prepare_manifest=_legacy_prepare,
        options=_opts,
        model_overrides=_model_overrides,
    )
_os.makedirs(params.logs, exist_ok=True)
with open(params.log_file, "w", encoding="utf-8", newline="\n") as _fh:
    m = result["manifest"]
    if params.mode == "joint":
        _fh.write(
            f"step=de_excel scope=joint status={m.get('status')} "
            f"status_detail={m.get('status_detail')} "
            f"files={len(m.get('files') or [])}\n"
            f"workbook={result['workbook_path']}\n"
            f"manifest={result['manifest_path']}\n"
        )
    else:
        _fh.write(
            f"step=de_excel scope=model model={m.get('model')} slug={m.get('slug')} "
            f"status={m.get('status')} status_detail={m.get('status_detail')} "
            f"files={len(m.get('files') or [])}\n"
            f"workbook={result['workbook_path']}\n"
            f"manifest={result['manifest_path']}\n"
        )
