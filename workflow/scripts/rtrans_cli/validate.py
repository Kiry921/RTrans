"""``rtrans validate`` command (wraps ``bin/check_config.py``)."""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

from .common import (
    CHECK_CONFIG,
    _ArgumentParser,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_ORGANISM_HELP,
    _emit_error,
    _override_paths_with_organism,
)


def cmd_validate(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans validate",
        description=(
            "Validate a RTrans config.yaml (schema, models/samples/counts alignment, "
            "Excel/YAML/TSV consistency) by wrapping bin/check_config.py. Errors "
            "include file/location, offending value, expected value and a concrete "
            "hint. Recommended preflight sequence: validate -> doctor -> plan -> run --dry-run."
        ),
    )
    ap.add_argument(
        "config",
        nargs="?",
        default=None,
        metavar="CONFIG",
        help="Config YAML to validate (default: repository config/config.yaml)",
    )
    ap.add_argument(
        "--config",
        dest="config_opt",
        default=None,
        metavar="FILE",
        help="Config YAML to validate (synonym for positional CONFIG)",
    )
    ap.add_argument(
        "--configfile", action="append", default=[], metavar="FILE", help=_COMMON_CONFIGFILE_HELP
    )
    ap.add_argument("--organism", default=None, metavar="PROFILE", help=_COMMON_ORGANISM_HELP)
    ap.add_argument(
        "--root",
        default=None,
        metavar="DIR",
        help="Project root for relative paths (default: inferred from config path)",
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Forward to check_config.py --json (single JSON validation report)",
    )
    args = ap.parse_args(argv)
    if args.config and args.config_opt:
        return _emit_error(
            "specify CONFIG either positionally or with --config, not both",
            command="validate",
            as_json=args.json,
        )
    config = args.config_opt or args.config
    try:
        with tempfile.TemporaryDirectory(prefix="rtrans-validate-") as td:
            overrides = _override_paths_with_organism(args.configfile, args.organism, Path(td))
            cmd = [sys.executable, str(CHECK_CONFIG)]
            if config:
                cmd.append(str(config))
            if args.root:
                cmd.extend(["--root", str(args.root)])
            for path in overrides:
                cmd.extend(["--configfile", path])
            if args.json:
                cmd.append("--json")
            # Streams are inherited so check_config output and exit code are preserved.
            return subprocess.run(cmd).returncode
    except Exception as exc:
        return _emit_error(str(exc), command="validate", as_json=args.json)
