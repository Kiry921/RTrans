"""Validated JSON parameter files for Quarto reports.

Large studies cannot pass model/manifest maps as Base64 command-line
arguments (OS argument length limits).  Snakemake rules write tracked JSON
parameter files with this module and pass only a short path to Quarto.
"""
from __future__ import annotations

import json
import os
import re
from pathlib import Path

SCHEMA_VERSION = 1
SLUG_RE = re.compile(r"^[a-z0-9_]+$")
STEP_RE = re.compile(r"^[A-Za-z0-9_]+$")
_CONTROL_RE = re.compile(r"[\x00-\x1f\x7f]")


def _require_str(obj, key, *, allow_empty=False, path=""):
    if key not in obj:
        raise ValueError(f"Report params {path}: missing required field {key!r}")
    value = obj[key]
    if not isinstance(value, str):
        raise ValueError(f"Report params {path}: field {key!r} must be a string")
    if not allow_empty and not value.strip():
        raise ValueError(f"Report params {path}: field {key!r} must be non-empty")
    if _CONTROL_RE.search(value):
        raise ValueError(f"Report params {path}: field {key!r} contains control characters")
    return value


def _validate_path(value, field):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Report params: {field} must be a non-empty path string")
    if _CONTROL_RE.search(value):
        raise ValueError(f"Report params: {field} contains control characters")
    if os.path.normpath(value) in (".", "") and value not in (".",):
        raise ValueError(f"Report params: invalid path for {field}: {value!r}")
    return value


def _validate_schema_version(obj, path=""):
    version = obj.get("schema_version")
    if isinstance(version, bool) or not isinstance(version, int) or version != SCHEMA_VERSION:
        raise ValueError(
            f"Report params {path}: schema_version must be integer {SCHEMA_VERSION}"
        )


def _validate_manifest_path(value, field):
    _validate_path(value, field)
    if not value.endswith(".manifest.json"):
        raise ValueError(f"Report params: {field} must point to a *.manifest.json file")
    return value


def validate_model_params(obj):
    if not isinstance(obj, dict):
        raise ValueError("Report params: model params must be a JSON object")
    _validate_schema_version(obj, "model")
    required = ["root", "results_dir", "slug", "model", "organism", "manifests"]
    missing = [k for k in required if k not in obj]
    if missing:
        raise ValueError(f"Report params: missing required fields: {', '.join(missing)}")
    _validate_path(_require_str(obj, "root"), "root")
    _validate_path(_require_str(obj, "results_dir"), "results_dir")
    slug = _require_str(obj, "slug")
    if not SLUG_RE.match(slug):
        raise ValueError(f"Report params: invalid model slug {slug!r}")
    _require_str(obj, "model")
    _require_str(obj, "organism", allow_empty=True)
    manifests = obj["manifests"]
    if not isinstance(manifests, dict):
        raise ValueError("Report params: `manifests` must be an object step -> manifest path")
    for step, path in manifests.items():
        if not isinstance(step, str) or not STEP_RE.match(step):
            raise ValueError(f"Report params: invalid manifest step key {step!r}")
        _validate_manifest_path(path, f"manifests.{step}")
    return obj


def validate_summary_params(obj):
    if not isinstance(obj, dict):
        raise ValueError("Report params: summary params must be a JSON object")
    _validate_schema_version(obj, "summary")
    required = ["root", "results_dir", "models", "manifests"]
    missing = [k for k in required if k not in obj]
    if missing:
        raise ValueError(f"Report params: missing required fields: {', '.join(missing)}")
    _validate_path(_require_str(obj, "root"), "root")
    _validate_path(_require_str(obj, "results_dir"), "results_dir")
    models = obj["models"]
    if not isinstance(models, list) or not models:
        raise ValueError("Report params: `models` must be a non-empty list")
    slugs = []
    for i, m in enumerate(models):
        if not isinstance(m, dict):
            raise ValueError(f"Report params: models[{i}] must be an object")
        name = m.get("name")
        slug = m.get("slug")
        if not isinstance(name, str) or not name.strip() or _CONTROL_RE.search(name):
            raise ValueError(f"Report params: models[{i}].name must be a non-empty string")
        if not isinstance(slug, str) or not SLUG_RE.match(str(slug)):
            raise ValueError(f"Report params: models[{i}].slug is invalid: {slug!r}")
        if slug in slugs:
            raise ValueError(f"Report params: duplicate model slug {slug!r}")
        slugs.append(slug)
    manifests = obj["manifests"]
    if not isinstance(manifests, dict):
        raise ValueError("Report params: `manifests` must be an object slug -> {step: path}")
    if set(manifests.keys()) != set(slugs):
        raise ValueError(
            "Report params: `manifests` keys must match the configured model slugs"
        )
    for slug, steps in manifests.items():
        if not isinstance(steps, dict):
            raise ValueError(f"Report params: manifests.{slug} must be an object")
        for step, path in steps.items():
            if not isinstance(step, str) or not STEP_RE.match(step):
                raise ValueError(f"Report params: manifests.{slug}: invalid step key {step!r}")
            _validate_manifest_path(path, f"manifests.{slug}.{step}")
    return obj


def _atomic_write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=2, sort_keys=True)
            fh.write("\n")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()
    return str(path)


def write_model_report_params(path, *, root, results_dir, slug, model, organism, manifests):
    payload = {
        "schema_version": SCHEMA_VERSION,
        "root": str(root),
        "results_dir": str(results_dir),
        "slug": str(slug),
        "model": str(model),
        "organism": str(organism),
        "manifests": {str(k): str(v) for k, v in dict(manifests).items()},
    }
    validate_model_params(payload)
    return _atomic_write_json(path, payload)


def write_summary_report_params(path, *, root, results_dir, models, manifests):
    model_entries = [{"name": str(m["name"]), "slug": str(m["slug"])} for m in models]
    manifest_map = {
        str(slug): {str(k): str(v) for k, v in dict(steps).items()}
        for slug, steps in dict(manifests).items()
    }
    payload = {
        "schema_version": SCHEMA_VERSION,
        "root": str(root),
        "results_dir": str(results_dir),
        "models": model_entries,
        "manifests": manifest_map,
    }
    validate_summary_params(payload)
    return _atomic_write_json(path, payload)


def load_report_params(path, kind="model"):
    with open(path, "r", encoding="utf-8") as fh:
        payload = json.load(fh)
    if kind == "summary":
        return validate_summary_params(payload)
    if kind == "model":
        return validate_model_params(payload)
    raise ValueError(f"Unknown report params kind: {kind!r}")
