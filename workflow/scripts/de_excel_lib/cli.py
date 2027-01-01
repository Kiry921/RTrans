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


def _normalize_override_metadata(value):
    if not isinstance(value, dict) or not value.get("configured"):
        return None
    return value


def _resolve_config_model_overrides(cfg, plan, slug=None):
    """Resolve model_overrides from a config file (direct CLI calls).

    Returns ``(metadata, effective_section_or_None)``.  The workflow rules pass
    effective options/metadata directly (computed from the in-memory merged
    config), so this path is used for direct CLI usage and tests.
    """
    if not isinstance(cfg, dict):
        return None, None
    raw = cfg.get("model_overrides")
    if raw is None or raw == {}:
        return None, None
    from model_overrides import (
        effective_model_section,
        model_metadata,
        resolution_summary,
        resolve_model_overrides,
    )

    profile = plan.get("organism") if isinstance(plan, dict) else None
    if not isinstance(profile, dict):
        profile = None
    resolution = resolve_model_overrides(cfg, profile=profile, strict=True)
    if slug is not None:
        meta = model_metadata(resolution, slug)
        section = effective_model_section(cfg, slug, "de_excel", resolution=resolution)
        return meta, section
    return resolution_summary(resolution), None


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
    model_overrides=None,
    workbook_name=WORKBOOK_FILENAME,
):
    cfg = load_config(config_path) if config_path else {}
    plan = _load_optional_plan(plan_path)
    model_overrides = _normalize_override_metadata(model_overrides)
    effective_section = None
    if model_overrides is None or options is None:
        derived_meta, effective_section = _resolve_config_model_overrides(cfg, plan, slug=slug)
        if model_overrides is None:
            model_overrides = derived_meta
    if options is not None:
        opts = normalize_options(options)
    elif effective_section is not None:
        opts = normalize_options(effective_section)
    else:
        opts = normalize_options(cfg.get("de_excel", {}))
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
        model_overrides=model_overrides,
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
    model_overrides=None,
    workbook_name=WORKBOOK_FILENAME,
):
    cfg = load_config(config_path) if config_path else {}
    plan = _load_optional_plan(plan_path)
    model_overrides = _normalize_override_metadata(model_overrides)
    if model_overrides is None:
        derived_summary, _section = _resolve_config_model_overrides(cfg, plan, slug=None)
        model_overrides = derived_summary
    opts = normalize_options(options if options is not None else cfg.get("de_excel", {}))
    model_options = None
    if isinstance(model_overrides, dict) and model_overrides.get("configured"):
        model_options = {}
        for entry in list(models or []):
            if isinstance(entry, str):
                entry_slug = entry
            elif isinstance(entry, dict):
                entry_slug = str(entry.get("slug") or entry.get("name") or "")
            else:
                continue
            if not entry_slug:
                continue
            meta = (model_overrides.get("models") or {}).get(entry_slug)
            if not isinstance(meta, dict):
                continue
            eff = (meta.get("effective_config") or {}).get("de_excel")
            if not isinstance(eff, dict):
                continue
            merged = dict(opts)
            merged.update(eff)
            model_options[entry_slug] = normalize_options(merged)
    root = Path(root) if root else Path.cwd()
    results_dir = Path(results_dir)
    if not results_dir.is_absolute():
        results_dir = root / results_dir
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
        model_options=model_options,
        model_overrides=model_overrides,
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
    ap.add_argument("--model-overrides-b64", default=None)
    args = ap.parse_args(argv)
    options = _decode_b64_json(args.de_excel_b64, "--de-excel-b64")
    overrides_meta = _decode_b64_json(args.model_overrides_b64, "--model-overrides-b64")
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
                model_overrides=overrides_meta,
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
                model_overrides=overrides_meta,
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
