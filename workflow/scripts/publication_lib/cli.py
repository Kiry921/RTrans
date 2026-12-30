"""CLI entry point for publication material generation."""

from __future__ import annotations

import argparse
import base64
import json
import sys
from pathlib import Path

from rtrans_core.io import read_json_or_none as _read_json

from .helpers import _read_yaml, _resolve


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Generate publication Methods/DOCX, software versions, "
        "BibTeX references and supplementary tables from manifests"
    )
    ap.add_argument("--root", default=None, help="Project root (default: repository root)")
    ap.add_argument(
        "--config", default=None, help="Config YAML (default: <root>/config/config.yaml)"
    )
    ap.add_argument(
        "--config-b64",
        default=None,
        help="Base64-encoded JSON of the effective merged config (preferred over --config contents)",
    )
    ap.add_argument("--results-dir", default=None, help="Results directory")
    ap.add_argument(
        "--out-dir", default=None, help="Output directory (default: <results_dir>/publication)"
    )
    ap.add_argument("--plan", default=None, help="Optional analysis_plan.json path")
    ap.add_argument(
        "--redact",
        action="store_true",
        help="Enable sensitive-metadata redaction for publication copies",
    )
    ap.add_argument(
        "--share",
        action="store_true",
        help="Alias for --redact (shareable publication mode)",
    )
    args = ap.parse_args(argv)

    root = Path(args.root).resolve() if args.root else Path(__file__).resolve().parents[2]
    config = {}
    config_path = None
    if args.config:
        config_path = _resolve(root, args.config)
        if not config_path or not config_path.exists():
            print(f"error: config not found: {args.config}", file=sys.stderr)
            return 1
    if args.config_b64:
        try:
            decoded = json.loads(base64.b64decode(args.config_b64).decode("utf-8"))
        except Exception as exc:
            print(f"error: cannot parse --config-b64: {exc}", file=sys.stderr)
            return 1
        if not isinstance(decoded, dict):
            print("error: --config-b64 must decode to a JSON object", file=sys.stderr)
            return 1
        config = decoded
    elif args.config:
        data = _read_yaml(config_path)
        if data is None:
            print(f"error: cannot parse config: {config_path}", file=sys.stderr)
            return 1
        config = data
    else:
        default_cfg = root / "config" / "config.yaml"
        if default_cfg.exists():
            config_path = default_cfg
            config = _read_yaml(default_cfg) or {}
    plan = None
    if args.plan:
        plan_path = _resolve(root, args.plan)
        if plan_path and plan_path.exists():
            plan = _read_json(plan_path)
        if plan is None:
            print(f"error: cannot read analysis plan: {args.plan}", file=sys.stderr)
            return 1
    from publication import write_publication_outputs

    try:
        manifest = write_publication_outputs(
            root,
            config=config,
            results_dir=args.results_dir,
            out_dir=args.out_dir,
            plan=plan,
            config_path=config_path,
            redact=args.redact,
            share=args.share,
        )
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    out_abs = (
        _resolve(root, args.out_dir)
        if args.out_dir
        else (
            _resolve(root, args.results_dir or config.get("results_dir", "results")) / "publication"
        )
    )
    print(f"Wrote publication outputs ({len(manifest.get('files') or [])} files) in {out_abs}")
    return 0
