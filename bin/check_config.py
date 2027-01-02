#!/usr/bin/env python3
"""Validate RTrans config.yaml: schema, models/samples and Excel/YAML/TSV consistency.

Usage:
  python bin/check_config.py [config/config.yaml]
  python bin/check_config.py [config/config.yaml] --configfile override.yaml [--configfile ...]
  python bin/check_config.py --configfile override.yaml --json

Without --configfile the given YAML file is validated as a standalone effective
configuration (its own consistency block applies).  With --configfile the
overrides are merged over the base config (recursively, as Snakemake does) and
the validation report classifies them as resource-only/execution overrides
(base consistency still enforced) or replacement experiment overrides (base
hashes not applied; override consistency if present, otherwise explicit waiver
with direct validation of effective samples/models/TSVs).

Metadata onboarding (issue #43): run this command on one of the synthetic
templates or on your own config before computation, e.g.
  python bin/check_config.py examples/metadata/paired/config.yaml
  python bin/check_config.py examples/metadata/time_course_irregular/config.yaml
  python bin/check_config.py examples/metadata/survival_right_censored/config.yaml
The report lists resolved metadata columns/units/codes, missing/conflicting
items (fatal, exit code 1) and record-level exclusions (explicit warnings).

Exit code 1 on any validation problem.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from config_validation import (  # noqa: E402
    format_validation_report,
    merge_config_dicts,
    validate_workflow_config,
    yaml_error_details,
)
from rtrans_core.paths import infer_project_root  # noqa: E402


def _emit_json_failure(message, details=None) -> None:
    payload = {
        "valid": False,
        "ok": False,
        "error": str(message),
        "errors": [str(message)],
        "checks": [],
    }
    if details:
        payload["diagnostics"] = [details]
        for key in ("file", "line", "column", "expected", "hint", "offending_line"):
            if details.get(key) is not None:
                payload[key] = details[key]
    print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))


def _fail(message, *, as_json=False, details=None) -> int:
    if as_json:
        _emit_json_failure(message, details=details)
    print(f"error: {message}", file=sys.stderr)
    return 1


def _read_yaml_mapping(path: Path, label: str):
    """Return (mapping, None) or (None, actionable error message)."""
    import yaml

    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except Exception as exc:
        if isinstance(exc, yaml.YAMLError):
            details = yaml_error_details(path, exc)
            return None, details
        message = (
            f"cannot read {label} {path}: {exc} "
            f"[file={path}]; hint: check file permissions/encoding"
        )
        return None, {
            "code": f"{label.replace(' ', '_')}_unreadable",
            "message": message,
            "file": str(path),
            "expected": "readable UTF-8 YAML file",
            "hint": "check file permissions/encoding and that the path is a YAML file",
        }
    if data is None:
        data = {}
    if not isinstance(data, dict):
        message = (
            f"{label} {path} must contain a YAML mapping [file={path}]; "
            f"expected mapping with top-level config keys (got {type(data).__name__}); "
            "hint: use `key: value` pairs at the top level, not a list or scalar"
        )
        return None, {
            "code": f"{label.replace(' ', '_')}_not_mapping",
            "message": message,
            "file": str(path),
            "value": type(data).__name__,
            "expected": "YAML mapping (top-level key: value pairs)",
            "hint": "use `key: value` pairs at the top level, not a list or scalar",
        }
    return data, None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "config",
        nargs="?",
        default=None,
        help="Base/standalone config YAML (default: config/config.yaml)",
    )
    ap.add_argument(
        "--configfile",
        action="append",
        default=[],
        help="Override config YAML merged over the base config (repeatable)",
    )
    ap.add_argument(
        "--root",
        default=None,
        help="Project root for relative config paths (default: inferred from config path)",
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Print the full validation report as JSON",
    )
    args = ap.parse_args()

    cfg_path = Path(args.config) if args.config else ROOT / "config" / "config.yaml"
    cfg_abs = cfg_path if cfg_path.is_absolute() else (Path.cwd() / cfg_path)
    if not cfg_abs.exists():
        message = (
            f"config not found: {cfg_path} [file={cfg_abs}]; hint: pass an existing "
            "config.yaml path or create it with bin/rtrans-params-to-yaml.py"
        )
        return _fail(message, as_json=args.json)
    cfg, cfg_error = _read_yaml_mapping(cfg_abs, "config")
    if cfg_error is not None:
        return _fail(cfg_error["message"], as_json=args.json, details=cfg_error)

    configfiles = None
    base_config_path = None
    if args.configfile:
        configfiles = [str(cfg_abs.resolve())]
        base_config_path = str(cfg_abs.resolve())
        for override_raw in args.configfile:
            override_path = Path(override_raw)
            if not override_path.is_absolute():
                override_path = Path.cwd() / override_path
            if not override_path.exists():
                message = (
                    f"override config not found: {override_path} "
                    f"[file={override_path}]; hint: check the --configfile path"
                )
                return _fail(message, as_json=args.json)
            override_cfg, override_error = _read_yaml_mapping(override_path, "override config")
            if override_error is not None:
                return _fail(
                    override_error["message"], as_json=args.json, details=override_error
                )
            cfg = merge_config_dicts(cfg, override_cfg)
            configfiles.append(str(override_path.resolve()))

    root = (
        Path(args.root).resolve()
        if args.root
        else infer_project_root(cfg_abs, fallback=ROOT)
    )
    schema_path = root / "workflow" / "schemas" / "config.schema.yaml"
    if not schema_path.is_file():
        repo_schema = ROOT / "workflow" / "schemas" / "config.schema.yaml"
        if repo_schema.is_file():
            schema_path = repo_schema

    try:
        report = validate_workflow_config(
            cfg,
            root,
            schema_path=schema_path if schema_path.is_file() else None,
            configfiles=configfiles,
            base_config_path=base_config_path,
        )
    except ValueError as exc:
        report = getattr(exc, "report", None)
        if args.json:
            if report is not None:
                payload = dict(report)
                payload["error"] = str(exc)
                payload["errors"] = list(report.get("errors") or [str(exc)])
                payload["ok"] = False
                payload["valid"] = False
                print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))
            else:
                _emit_json_failure(str(exc))
        print(str(exc), file=sys.stderr)
        return 1

    if args.json:
        print(json.dumps(report, ensure_ascii=False, indent=2, default=str))
    else:
        print(
            f"OK: {cfg_path} is valid ({len(cfg.get('models', []))} models, "
            f"species={cfg.get('species')!r}, organism={cfg.get('organism')!r})"
        )
        print(format_validation_report(report))
    return 0


if __name__ == "__main__":
    sys.exit(main())
