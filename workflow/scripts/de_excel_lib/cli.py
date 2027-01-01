"""CLI and step-runner entry points for de_excel."""

from __future__ import annotations

import argparse
import base64
import json
import sys
from pathlib import Path

from .analysis import analyze_model
from .configuration import load_config, normalize_options
from .constants import WORKBOOK_FILENAME
from .helpers import read_json_file
from .workbook import write_joint_workbook, write_model_workbook


def _decode_b64_json(value, label):
    if value is None or str(value).strip() == "":
        return None
    raw = base64.b64decode(str(value).encode("ascii"))
    try:
        return json.loads(raw.decode("utf-8"))
    except Exception as exc:
        raise ValueError(f"invalid base64 JSON in {label}: {exc}") from exc


def _load_optional_plan(path):
    if not path:
        return None
    p = Path(path)
    if not p.exists():
        return None
    return read_json_file(p)


def run_model_step(
    *,
    root,
    results_dir,
    config_path,
    samples_path,
    slug,
    model=None,
    organism=None,
    manifest_path=None,
    out_dir=None,
    plan_path=None,
    legacy_cpm=None,
    legacy_prepare_manifest=None,
    options=None,
    workbook_name=WORKBOOK_FILENAME,
):
    cfg = load_config(config_path) if config_path else {}
    opts = normalize_options(options if options is not None else cfg.get("de_excel", {}))
    root = Path(root) if root else Path.cwd()
    results_dir = Path(results_dir)
    if not results_dir.is_absolute():
        results_dir = root / results_dir
    manifest_path = (
        Path(manifest_path)
        if manifest_path
        else (results_dir / "models" / slug / "modern" / "modern_de.manifest.json")
    )
    if not manifest_path.exists():
        raise ValueError(
            f"Active modern DE manifest not found: {manifest_path}. "
            "de_excel reads only the active modern_de manifest."
        )
    plan = _load_optional_plan(plan_path)
    analysis = analyze_model(
        {"name": model or slug, "slug": slug},
        results_dir,
        opts,
        root=root,
        samples_path=samples_path,
        legacy_cpm=legacy_cpm,
        legacy_prepare_manifest=legacy_prepare_manifest,
        expected_organism=organism,
        strict=True,
        plan=plan,
        config_path=config_path,
        manifest_path=manifest_path,
    )
    # Ensure the manifest used is exactly the declared input path.
    analysis["manifest_path"] = str(manifest_path)
    if out_dir is None:
        out_dir = results_dir / "models" / slug / "de_excel"
    return write_model_workbook(
        analysis,
        opts,
        samples_path,
        out_dir,
        workbook_name=workbook_name,
        config_path=config_path,
        plan_path=plan_path,
        plan=plan,
        root=root,
    )


def run_joint_step(
    *,
    root,
    results_dir,
    config_path,
    samples_path,
    models,
    organism=None,
    out_dir=None,
    plan_path=None,
    legacy_cpm=None,
    legacy_prepare_manifest=None,
    options=None,
    workbook_name=WORKBOOK_FILENAME,
):
    cfg = load_config(config_path) if config_path else {}
    opts = normalize_options(options if options is not None else cfg.get("de_excel", {}))
    root = Path(root) if root else Path.cwd()
    results_dir = Path(results_dir)
    if not results_dir.is_absolute():
        results_dir = root / results_dir
    plan = _load_optional_plan(plan_path)
    if out_dir is None:
        out_dir = results_dir / "de_excel"
    return write_joint_workbook(
        models,
        opts,
        samples_path,
        results_dir,
        out_dir,
        root=root,
        config_path=config_path,
        plan_path=plan_path,
        legacy_cpm=legacy_cpm,
        legacy_prepare_manifest=legacy_prepare_manifest,
        expected_organism=organism,
        workbook_name=workbook_name,
        plan=plan,
    )


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--config", default=None)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--mode", choices=["model", "joint"], default="model")
    ap.add_argument("--slug", default=None)
    ap.add_argument("--model", default=None)
    ap.add_argument("--organism", default=None)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--plan", default=None)
    ap.add_argument("--legacy-cpm", default=None)
    ap.add_argument("--legacy-prepare-manifest", default=None)
    ap.add_argument("--models-b64", default=None)
    ap.add_argument("--de-excel-b64", default=None)
    args = ap.parse_args(argv)
    options = _decode_b64_json(args.de_excel_b64, "--de-excel-b64")
    samples = args.samples
    if samples is None and args.config:
        cfg = load_config(args.config)
        sp = cfg.get("samples")
        if sp:
            samples = Path(sp) if Path(sp).is_absolute() else Path(args.root) / sp
    try:
        if args.mode == "model":
            if not args.slug:
                raise ValueError("--slug is required in --mode model")
            result = run_model_step(
                root=args.root,
                results_dir=args.results_dir,
                config_path=args.config,
                samples_path=samples,
                slug=args.slug,
                model=args.model,
                organism=args.organism,
                manifest_path=args.manifest,
                out_dir=args.out_dir,
                plan_path=args.plan,
                legacy_cpm=args.legacy_cpm,
                legacy_prepare_manifest=args.legacy_prepare_manifest,
                options=options,
            )
        else:
            models = _decode_b64_json(args.models_b64, "--models-b64")
            if models is None:
                cfg = load_config(args.config) if args.config else {}
                models = cfg.get("models", [])
            result = run_joint_step(
                root=args.root,
                results_dir=args.results_dir,
                config_path=args.config,
                samples_path=samples,
                models=models,
                organism=args.organism,
                out_dir=args.out_dir,
                plan_path=args.plan,
                legacy_cpm=args.legacy_cpm,
                legacy_prepare_manifest=args.legacy_prepare_manifest,
                options=options,
            )
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    m = result["manifest"]
    print(
        f"Wrote {result['workbook_path']} "
        f"(step={m.get('step')}, scope={m.get('scope')}, status={m.get('status')}, "
        f"files={len(m.get('files') or [])})"
    )
    return 0
