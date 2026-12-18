"""Validation and consistency checks for the RTrans Snakemake configuration.

Used by the Snakefile at parse time (workflow/rules/common.smk) and by the
optional CLI bin/check_config.py.  Errors are raised as ValueError with
actionable messages.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

REQUIRED_TOP_LEVEL = ["species", "results_dir", "samples", "counts", "models"]


def file_sha256(path, normalize_newlines: bool = False) -> str:
    """SHA-256 of a file.

    With normalize_newlines=True CRLF/CR line endings are normalized to LF
    before hashing, so generated TSVs produce the same hash on Windows and
    Linux checkouts (hash is over logical text content, not platform EOLs).
    """
    if normalize_newlines:
        data = Path(path).read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
        return hashlib.sha256(data).hexdigest()
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def model_list_signature(models) -> str:
    """Stable hash of the configured model list (name + slug only).

    Optional per-model design fields (formula, coefficient, contrast,
    reference_levels) may be added manually without invalidating the
    Excel-derived model list.
    """
    sig = [
        {"name": str(m.get("name", "")), "slug": str(m.get("slug", ""))}
        for m in models
        if isinstance(m, dict)
    ]
    payload = json.dumps(sig, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _resolve(root, path) -> Path:
    p = Path(str(path))
    return p if p.is_absolute() else Path(root) / p


def _format_jsonschema_errors(errors) -> str:
    msgs = []
    for err in errors[:15]:
        loc = ".".join(str(x) for x in err.absolute_path) or "<root>"
        msgs.append(f"{loc}: {err.message}")
    if len(errors) > 15:
        msgs.append(f"... and {len(errors) - 15} more error(s)")
    return "\n  - ".join(msgs)


def _fallback_schema_check(config, schema):
    """Minimal check used when jsonschema is not installed locally."""
    errors = []
    props = schema.get("properties", {})
    if schema.get("additionalProperties") is False:
        for key in config:
            if key not in props:
                errors.append(f"unknown top-level configuration key: {key!r}")
    for key in schema.get("required", []):
        if key not in config:
            errors.append(f"missing required key: {key!r}")
    for key, spec in props.items():
        if key not in config:
            continue
        val = config[key]
        expected = spec.get("type")
        if expected == "string" and not isinstance(val, str):
            errors.append(f"{key}: must be a string")
        if expected == "object" and not isinstance(val, dict):
            errors.append(f"{key}: must be a mapping")
        if expected == "array" and not isinstance(val, list):
            errors.append(f"{key}: must be a list")
        if expected == "boolean" and not isinstance(val, bool):
            errors.append(f"{key}: must be boolean")
    if isinstance(config.get("models"), list):
        allowed = set(props.get("models", {}).get("items", {}).get("properties", {}).keys())
        for i, m in enumerate(config["models"]):
            if not isinstance(m, dict):
                errors.append(f"models[{i}]: must be a mapping")
                continue
            for key in ("name", "slug"):
                if not isinstance(m.get(key), str) or not m.get(key).strip():
                    errors.append(f"models[{i}]: required non-empty string {key!r}")
            for key in m:
                if allowed and key not in allowed:
                    errors.append(f"models[{i}]: unknown key {key!r}")
    if isinstance(config.get("counts"), dict):
        for key in ("dir", "suffix"):
            if not isinstance(config["counts"].get(key), str):
                errors.append(f"counts.{key}: must be a string")
        fp = config["counts"].get("fractional_policy")
        if fp is not None and fp not in ("reject", "round"):
            errors.append("counts.fractional_policy: must be 'reject' or 'round'")
    if "merge_samples_separator" in config:
        sep = config.get("merge_samples_separator")
        if sep is not None and not isinstance(sep, str):
            errors.append("merge_samples_separator: must be a string or null")
    return errors


def validate_schema(config, root, schema_path=None) -> None:
    schema_path = Path(schema_path) if schema_path else Path(root) / "workflow" / "schemas" / "config.schema.yaml"
    if not schema_path.exists():
        raise ValueError(f"Configuration schema not found: {schema_path}")
    import yaml

    schema = yaml.safe_load(schema_path.read_text(encoding="utf-8")) or {}
    try:
        import jsonschema
    except ImportError:
        errors = _fallback_schema_check(config, schema)
        if errors:
            raise ValueError("Configuration schema validation failed:\n  - " + "\n  - ".join(errors))
        return
    validator = jsonschema.Draft202012Validator(schema)
    errors = sorted(validator.iter_errors(config), key=lambda e: list(e.absolute_path))
    if errors:
        raise ValueError(
            "Configuration schema validation failed:\n  - " + _format_jsonschema_errors(errors)
        )


def _model_predictors(model):
    """Return predictor column names if they can be derived statically.

    Returns None for complex formulas (functions/operators) validated in R.
    """
    formula = model.get("formula")
    if formula is not None:
        f = str(formula).strip()
        if f.startswith("~"):
            f = f[1:].strip()
        if not f:
            raise ValueError("empty `formula`")
        if "~" in f:
            raise ValueError("`formula` must not contain a response variable (use e.g. '~ treatment + age')")
        if "$" in f or "@" in f or "|" in f:
            return None
        tokens = [t.strip() for t in re.split(r"[+*:]+", f) if t.strip()]
        preds = []
        for t in tokens:
            if "(" in t or any(ch in t for ch in "%^"):
                return None
            if re.fullmatch(r"[-+]?\d+(?:\.\d+)?", t):
                continue
            if t.startswith("`") and t.endswith("`") and len(t) >= 2:
                t = t[1:-1]
            if not t:
                continue
            preds.append(t)
        return preds
    name = str(model.get("name", "")).strip()
    if "+" in name:
        return [p.strip() for p in name.split("+") if p.strip()]
    return [name] if name else []


def _validate_models_and_samples(config, root) -> list:
    errors = []
    models = config.get("models")
    if not isinstance(models, list) or not models:
        return ["`models` must be a non-empty list"]
    seen_slugs, seen_names = {}, {}
    slug_re = re.compile(r"^[a-z0-9_]+$")
    for i, m in enumerate(models):
        if not isinstance(m, dict):
            errors.append(f"models[{i}]: must be a mapping")
            continue
        name = str(m.get("name", "")).strip()
        slug = str(m.get("slug", "")).strip()
        where = f"models[{i}] ({slug or name or '?'})"
        if not name:
            errors.append(f"{where}: `name` must be non-empty")
        if not slug:
            errors.append(f"{where}: `slug` must be non-empty")
        elif not slug_re.match(slug):
            errors.append(f"{where}: slug {slug!r} must match ^[a-z0-9_]+$")
        if slug:
            if slug in seen_slugs:
                errors.append(f"{where}: duplicate slug {slug!r} (also models[{seen_slugs[slug]}])")
            seen_slugs[slug] = i
        if name:
            if name in seen_names:
                errors.append(f"{where}: duplicate model name {name!r} (also models[{seen_names[name]}])")
            seen_names[name] = i
        formula = m.get("formula")
        coefficient = m.get("coefficient")
        contrast = m.get("contrast")
        if formula is not None and (not isinstance(formula, str) or not formula.strip()):
            errors.append(f"{where}: `formula` must be a non-empty string")
        if coefficient is not None and (not isinstance(coefficient, str) or not coefficient.strip()):
            errors.append(f"{where}: `coefficient` must be a non-empty string")
        if coefficient is not None and contrast is not None:
            errors.append(f"{where}: specify either `coefficient` or `contrast`, not both")
        if contrast is not None:
            if isinstance(contrast, dict):
                keys = set(contrast.keys())
                if keys != {"factor", "numerator", "denominator"}:
                    errors.append(
                        f"{where}: `contrast` mapping must have exactly keys "
                        "factor, numerator, denominator"
                    )
                elif not all(isinstance(contrast[k], str) and contrast[k].strip() for k in keys):
                    errors.append(f"{where}: `contrast` factor/numerator/denominator must be non-empty strings")
            elif isinstance(contrast, list):
                if len(contrast) != 3 or not all(isinstance(x, str) and x.strip() for x in contrast):
                    errors.append(f"{where}: `contrast` list must contain 3 non-empty strings [factor, numerator, denominator]")
            else:
                errors.append(f"{where}: `contrast` must be a mapping {factor, numerator, denominator} or a 3-item list")
        ref = m.get("reference_levels")
        if ref is not None:
            if not isinstance(ref, dict):
                errors.append(f"{where}: `reference_levels` must be a mapping predictor -> level")
            else:
                for k, v in ref.items():
                    if not isinstance(k, str) or not k.strip() or not isinstance(v, str) or not v.strip():
                        errors.append(f"{where}: `reference_levels` entries must map non-empty predictor names to non-empty level names")
                        break
        try:
            preds = _model_predictors(m)
        except ValueError as exc:
            errors.append(f"{where}: {exc}")
            preds = None
        if preds is not None:
            if isinstance(ref, dict):
                unknown = [k for k in ref if k not in preds]
                if unknown:
                    errors.append(f"{where}: reference_levels refers to predictor(s) not in the model: {unknown}")
            if isinstance(contrast, dict) and contrast.get("factor") not in preds:
                errors.append(f"{where}: contrast factor {contrast.get('factor')!r} is not a model predictor {preds}")

    samples_cfg = config.get("samples")
    if not samples_cfg:
        errors.append("`samples` must be set")
    else:
        samples_path = _resolve(root, samples_cfg)
        if not samples_path.exists():
            errors.append(f"samples file not found: {samples_path}")
        else:
            try:
                with open(samples_path, "r", encoding="utf-8-sig", newline="") as fh:
                    reader = csv.reader(fh, delimiter="\t")
                    rows = list(reader)
            except Exception as exc:
                errors.append(f"cannot read samples file {samples_path}: {exc}")
                rows = []
            if not rows:
                errors.append(f"samples file is empty: {samples_path}")
            else:
                header = [h.strip() for h in rows[0]]
                if "Sample names" not in header:
                    errors.append(f"samples file has no 'Sample names' column: {samples_path}")
                else:
                    si = header.index("Sample names")
                    names = []
                    for ri, row in enumerate(rows[1:], start=2):
                        if si >= len(row):
                            continue
                        val = row[si].strip()
                        if not val:
                            continue
                        names.append(val)
                    dup = sorted({n for n in names if names.count(n) > 1})
                    if dup:
                        errors.append(f"samples file contains duplicate sample names: {dup[:5]}")
                    # Check statically known predictors against sample columns.
                    for m in models:
                        if not isinstance(m, dict):
                            continue
                        try:
                            preds = _model_predictors(m)
                        except ValueError:
                            preds = None
                        if not preds:
                            continue
                        missing = [p for p in preds if p not in header]
                        if missing:
                            errors.append(
                                f"model {m.get('slug') or m.get('name')!r}: predictor column(s) "
                                f"not found in samples table: {missing}"
                            )
    return errors


def check_consistency(config, root) -> list:
    """Verify Excel/YAML/TSV drift using hashes recorded by the converter."""
    errors = []
    cons = config.get("consistency")
    if not cons or not isinstance(cons, dict):
        return errors
    params_file = config.get("parameters_file")
    expected_xlsx = cons.get("parameters_file_sha256")
    if params_file and expected_xlsx:
        xlsx_path = _resolve(root, params_file)
        if not xlsx_path.exists():
            errors.append(
                f"source workbook not found: {xlsx_path} (referenced by config `parameters_file`); "
                "upload the workbook or remove the `consistency` block if the configuration is maintained manually"
            )
        elif file_sha256(xlsx_path) != expected_xlsx:
            errors.append(
                f"source workbook has changed since config generation: {xlsx_path}; "
                "re-run bin/rtrans-params-to-yaml.py to regenerate config/samples/params TSVs"
            )
    files = cons.get("files")
    if isinstance(files, dict):
        cfg_keys = {
            "samples": "samples",
            "annotations": "annotations",
            "analyses_groups": "analyses_groups",
            "wgcna_groups": "wgcna_groups",
        }
        for key, info in files.items():
            if not isinstance(info, dict):
                continue
            recorded_path = info.get("path")
            expected_hash = info.get("sha256")
            if not recorded_path or not expected_hash:
                continue
            if key in cfg_keys:
                cfg_path = config.get(cfg_keys[key])
                if cfg_path != recorded_path:
                    errors.append(
                        f"config `{cfg_keys[key]}` path {cfg_path!r} differs from the path recorded "
                        f"at conversion time {recorded_path!r}; re-run the converter or remove the "
                        "`consistency` block for manual configuration"
                    )
            p = _resolve(root, recorded_path)
            if not p.exists():
                errors.append(f"file recorded in `consistency.files.{key}` not found: {p}")
            elif file_sha256(p, normalize_newlines=True) != expected_hash:
                errors.append(
                    f"file recorded in `consistency.files.{key}` has changed since config generation: {p}; "
                    "re-run bin/rtrans-params-to-yaml.py (manual edits to generated TSVs break the "
                    "single-source consistency between Excel, YAML and TSV)"
                )
    expected_models = cons.get("models_sha256")
    if expected_models:
        actual_models = model_list_signature(config.get("models", []))
        if actual_models != expected_models:
            errors.append(
                "configured model list (name/slug) differs from the Excel-derived model list recorded "
                "at conversion time; re-run bin/rtrans-params-to-yaml.py or remove the `consistency` "
                "block if the experiment is intentionally configured only via YAML/TSV"
            )
    return errors


def validate_workflow_config(config, root, schema_path=None, enforce_consistency: bool = True) -> None:
    """Run schema, structural and consistency checks; raise ValueError on problems.

    enforce_consistency=False is used when Snakemake merged the base
    config/config.yaml with an explicit --configfile override: the base
    converter provenance block then does not describe the overridden experiment.
    """
    validate_schema(config, root, schema_path=schema_path)
    errors = []
    for key in REQUIRED_TOP_LEVEL:
        if key not in config:
            errors.append(f"missing required configuration key: {key!r}")
    if not isinstance(config.get("species"), str) or not str(config.get("species", "")).strip():
        errors.append("`species` must be a non-empty string")
    if not isinstance(config.get("results_dir"), str) or not str(config.get("results_dir", "")).strip():
        errors.append("`results_dir` must be a non-empty string")
    counts = config.get("counts")
    if not isinstance(counts, dict):
        errors.append("`counts` must be a mapping with dir/suffix")
    else:
        for k in ("dir", "suffix"):
            if not isinstance(counts.get(k), str) or not counts.get(k):
                errors.append(f"`counts.{k}` must be a non-empty string")
        fp = counts.get("fractional_policy")
        if fp is not None and fp not in ("reject", "round"):
            errors.append(
                f"`counts.fractional_policy` must be 'reject' (default) or 'round', got {fp!r}"
            )
    sep = config.get("merge_samples_separator", ",")
    if sep is not None and not isinstance(sep, str):
        errors.append("`merge_samples_separator` must be a string or null")
    errors.extend(_validate_models_and_samples(config, root))
    if enforce_consistency:
        errors.extend(check_consistency(config, root))
    if errors:
        raise ValueError("Configuration validation failed:\n  - " + "\n  - ".join(errors))
