"""Validated JSON parameter files for Quarto reports.

Large studies cannot pass model/manifest maps as Base64 command-line
arguments (OS argument length limits).  Snakemake rules write tracked JSON
parameter files with this module and pass only a short path to Quarto.
"""

from __future__ import annotations

import json
import os
import re

from rtrans_core.io import atomic_write_json as _atomic_write_json_core
from i18n import catalog_relpath, catalog_version, normalize_locale
from report_redaction import normalize_redaction_config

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
        raise ValueError(f"Report params {path}: schema_version must be integer {SCHEMA_VERSION}")


def _validate_manifest_path(value, field):
    _validate_path(value, field)
    if not value.endswith(".manifest.json"):
        raise ValueError(f"Report params: {field} must point to a *.manifest.json file")
    return value


def _validate_analysis_plan_summary(obj, kind="model"):
    """Validate optional compact analysis-plan summary embedded for reports."""
    if obj is None:
        return obj
    if not isinstance(obj, dict):
        raise ValueError("Report params: analysis_plan must be an object")
    version = obj.get("schema_version")
    if version is not None:
        if isinstance(version, bool) or not isinstance(version, int) or version != 1:
            raise ValueError("Report params: analysis_plan.schema_version must be integer 1")
    enabled = obj.get("enabled_steps", [])
    skipped = obj.get("skipped_steps", [])
    if not isinstance(enabled, list) or not all(isinstance(x, str) and x for x in enabled):
        raise ValueError("Report params: analysis_plan.enabled_steps must be a list of strings")
    if not isinstance(skipped, list):
        raise ValueError("Report params: analysis_plan.skipped_steps must be a list")
    for i, item in enumerate(skipped):
        if not isinstance(item, dict):
            raise ValueError(f"Report params: analysis_plan.skipped_steps[{i}] must be an object")
        step = item.get("step")
        if not isinstance(step, str) or not step or _CONTROL_RE.search(step):
            raise ValueError(f"Report params: analysis_plan.skipped_steps[{i}].step is invalid")
        for key in ("code", "detail"):
            val = item.get(key)
            if val is not None and (not isinstance(val, str) or _CONTROL_RE.search(val)):
                raise ValueError(
                    f"Report params: analysis_plan.skipped_steps[{i}].{key} is invalid"
                )
    org = obj.get("organism")
    if org is not None:
        if not isinstance(org, dict):
            raise ValueError("Report params: analysis_plan.organism must be an object")
        for key in ("profile_key", "code", "name"):
            val = org.get(key)
            if val is not None and (not isinstance(val, str) or _CONTROL_RE.search(val)):
                raise ValueError(f"Report params: analysis_plan.organism.{key} is invalid")
    paired = obj.get("paired")
    if paired is not None:
        if not isinstance(paired, dict):
            raise ValueError("Report params: analysis_plan.paired must be an object")
        for key in ("subject_column", "condition_column", "design", "subject_effect"):
            val = paired.get(key)
            if val is not None and (not isinstance(val, str) or _CONTROL_RE.search(val)):
                raise ValueError(f"Report params: analysis_plan.paired.{key} is invalid")
        if not isinstance(paired.get("subject_column"), str) or not paired.get("subject_column"):
            raise ValueError("Report params: analysis_plan.paired.subject_column is required")
    if "model_steps" in obj:
        ms = obj.get("model_steps")
        if not isinstance(ms, list) or not all(isinstance(x, str) and x for x in ms):
            raise ValueError("Report params: analysis_plan.model_steps must be a list of strings")
    return obj


def _validate_locale_fields(obj, path=""):
    for key in ("locale", "locale_version", "locale_catalog"):
        if key not in obj:
            continue
        value = obj.get(key)
        if not isinstance(value, str) or not value.strip() or _CONTROL_RE.search(value):
            raise ValueError(f"Report params {path}: {key} must be a non-empty string")
    if "locale" in obj:
        try:
            norm = normalize_locale(obj["locale"])
        except ValueError as exc:
            raise ValueError(f"Report params {path}: {exc}") from exc
        if norm != obj["locale"]:
            raise ValueError(
                f"Report params {path}: locale must be a canonical base code, got {obj['locale']!r}"
            )
    localization = obj.get("localization")
    if localization is not None:
        if not isinstance(localization, dict):
            raise ValueError(f"Report params {path}: localization must be an object")
        _validate_locale_fields(localization, f"{path}.localization")
    return obj


def _redaction_metadata(redaction=None):
    policy = normalize_redaction_config(redaction or {})
    return {
        "status": "enabled" if policy["enabled"] else "disabled",
        "enabled": bool(policy["enabled"]),
        "mode": policy["mode"],
        "mask_value": policy["mask_value"],
        "sensitive_columns": list(policy["sensitive_columns"]),
        "identifier_columns": list(policy["identifier_columns"]),
        "mask_columns": list(policy["mask_columns"]),
        "auto_identifiers": bool(policy["auto_identifiers"]),
        "samples_path": policy.get("samples_path"),
    }


def _validate_redaction_field(obj, path=""):
    if "redaction" not in obj:
        return
    red = obj.get("redaction")
    if red is None:
        return
    if not isinstance(red, dict):
        raise ValueError(f"Report params {path}: redaction must be an object")
    allowed = {
        "status",
        "enabled",
        "mode",
        "mask_value",
        "sensitive_columns",
        "identifier_columns",
        "mask_columns",
        "auto_identifiers",
        "samples_path",
    }
    for key in red:
        if key not in allowed:
            raise ValueError(f"Report params {path}: unknown redaction field {key!r}")
    if "status" in red and red["status"] not in ("enabled", "disabled", "redacted"):
        raise ValueError(f"Report params {path}: redaction.status must be 'enabled' or 'disabled'")
    if "samples_path" in red and red["samples_path"] is not None:
        val = red["samples_path"]
        if not isinstance(val, str) or not val.strip() or _CONTROL_RE.search(val):
            raise ValueError(
                f"Report params {path}: redaction.samples_path must be a valid path string"
            )
    try:
        normalize_redaction_config(red)
    except ValueError as exc:
        raise ValueError(f"Report params {path}: {exc}") from exc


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
    _validate_analysis_plan_summary(obj.get("analysis_plan"), kind="model")
    _validate_locale_fields(obj, "model")
    _validate_redaction_field(obj, "model")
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
        raise ValueError("Report params: `manifests` keys must match the configured model slugs")
    for slug, steps in manifests.items():
        if not isinstance(steps, dict):
            raise ValueError(f"Report params: manifests.{slug} must be an object")
        for step, path in steps.items():
            if not isinstance(step, str) or not STEP_RE.match(step):
                raise ValueError(f"Report params: manifests.{slug}: invalid step key {step!r}")
            _validate_manifest_path(path, f"manifests.{slug}.{step}")
    _validate_analysis_plan_summary(obj.get("analysis_plan"), kind="summary")
    _validate_locale_fields(obj, "summary")
    _validate_redaction_field(obj, "summary")
    return obj


def _atomic_write_json(path, payload):
    return str(
        _atomic_write_json_core(
            path,
            payload,
            indent=2,
            sort_keys=True,
            default=None,
        )
    )


def _locale_metadata(locale):
    loc = normalize_locale(locale)
    return {
        "locale": loc,
        "locale_version": catalog_version(loc),
        "locale_catalog": catalog_relpath(loc),
        "localization": {
            "locale": loc,
            "locale_version": catalog_version(loc),
            "locale_catalog": catalog_relpath(loc),
        },
    }


def write_model_report_params(
    path,
    *,
    root,
    results_dir,
    slug,
    model,
    organism,
    manifests,
    analysis_plan=None,
    locale=None,
    redaction=None,
):
    payload = {
        "schema_version": SCHEMA_VERSION,
        "root": str(root),
        "results_dir": str(results_dir),
        "slug": str(slug),
        "model": str(model),
        "organism": str(organism),
        "manifests": {str(k): str(v) for k, v in dict(manifests).items()},
        "redaction": _redaction_metadata(redaction),
    }
    payload.update(_locale_metadata(locale if locale is not None else "en"))
    if analysis_plan is not None:
        payload["analysis_plan"] = analysis_plan
    validate_model_params(payload)
    return _atomic_write_json(path, payload)


def write_summary_report_params(
    path, *, root, results_dir, models, manifests, analysis_plan=None, locale=None, redaction=None
):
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
        "redaction": _redaction_metadata(redaction),
    }
    payload.update(_locale_metadata(locale if locale is not None else "en"))
    if analysis_plan is not None:
        payload["analysis_plan"] = analysis_plan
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
