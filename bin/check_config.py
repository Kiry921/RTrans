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
)


def main() -> int:
    import yaml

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
        "--json",
        action="store_true",
        help="Print the full validation report as JSON",
    )
    args = ap.parse_args()

    cfg_path = Path(args.config) if args.config else ROOT / "config" / "config.yaml"
    if not cfg_path.exists():
        print(f"error: config not found: {cfg_path}", file=sys.stderr)
        return 1
    try:
        cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8")) or {}
    except Exception as exc:
        print(f"error: cannot read config {cfg_path}: {exc}", file=sys.stderr)
        return 1
    if not isinstance(cfg, dict):
        print(f"error: config {cfg_path} must contain a YAML mapping", file=sys.stderr)
        return 1

    configfiles = None
    base_config_path = None
    if args.configfile:
        configfiles = [str(cfg_path.resolve())]
        base_config_path = str(cfg_path.resolve())
        for override_raw in args.configfile:
            override_path = Path(override_raw)
            if not override_path.exists():
                print(f"error: override config not found: {override_path}", file=sys.stderr)
                return 1
            try:
                override_cfg = yaml.safe_load(override_path.read_text(encoding="utf-8")) or {}
            except Exception as exc:
                print(f"error: cannot read override config {override_path}: {exc}", file=sys.stderr)
                return 1
            if not isinstance(override_cfg, dict):
                print(
                    f"error: override config {override_path} must contain a YAML mapping",
                    file=sys.stderr,
                )
                return 1
            cfg = merge_config_dicts(cfg, override_cfg)
            configfiles.append(str(override_path.resolve()))

    try:
        report = validate_workflow_config(
            cfg,
            ROOT,
            configfiles=configfiles,
            base_config_path=base_config_path,
        )
    except ValueError as exc:
        if args.json and getattr(exc, "report", None) is not None:
            report = dict(exc.report)
            report["error"] = str(exc)
            print(json.dumps(report, ensure_ascii=False, indent=2, default=str))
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
