#!/usr/bin/env python3
"""Validate RTrans config.yaml: schema, models/samples and Excel/YAML/TSV consistency.

Usage:
  python bin/check_config.py [config/config.yaml]
Exit code 1 on any validation problem.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from config_validation import validate_workflow_config  # noqa: E402


def main() -> int:
    import yaml

    cfg_path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "config" / "config.yaml"
    if not cfg_path.exists():
        print(f"error: config not found: {cfg_path}", file=sys.stderr)
        return 1
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8")) or {}
    try:
        validate_workflow_config(cfg, ROOT)
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        return 1
    print(f"OK: {cfg_path} is valid ({len(cfg.get('models', []))} models, "
          f"species={cfg.get('species')!r}, organism={cfg.get('organism')!r})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
