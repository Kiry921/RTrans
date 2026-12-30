"""``rtrans plan`` command (wraps ``workflow/scripts/analysis_plan.py``)."""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

from .common import (
    ANALYSIS_PLAN_SCRIPT,
    EXIT_OK,
    PLAN_FILENAME,
    _ArgumentParser,
    _COMMON_CONFIG_HELP,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_ORGANISM_HELP,
    _REPO_ROOT,
    _emit_error,
    _load_merged_config,
    _override_paths_with_organism,
)


def _default_plan_path(root: Path, cfg: dict) -> Path:
    rdir = Path(str(cfg.get("results_dir", "results") or "results"))
    base = rdir if rdir.is_absolute() else Path(root) / rdir
    return base / PLAN_FILENAME


def cmd_plan(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans plan",
        description=(
            "Build/write the organism-aware analysis_plan.json by wrapping "
            "workflow/scripts/analysis_plan.py. By default writes "
            "<results_dir>/analysis_plan.json; use --out or --stdout."
        ),
    )
    ap.add_argument(
        "--root",
        default=None,
        metavar="DIR",
        help="Project root for organism profiles/config resolution (default: repo root)",
    )
    ap.add_argument("--config", default=None, metavar="FILE", help=_COMMON_CONFIG_HELP)
    ap.add_argument(
        "--configfile", action="append", default=[], metavar="FILE", help=_COMMON_CONFIGFILE_HELP
    )
    ap.add_argument("--organism", default=None, metavar="PROFILE", help=_COMMON_ORGANISM_HELP)
    ap.add_argument(
        "--out",
        default=None,
        metavar="PATH",
        help="Output JSON path (default: <root>/<results_dir>/analysis_plan.json; "
        "'-' writes the plan JSON to stdout without writing a file)",
    )
    ap.add_argument(
        "--stdout",
        action="store_true",
        help="Print the plan JSON to stdout without writing a persistent plan file",
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Print the plan JSON to stdout (plan is still written unless --stdout)",
    )
    args = ap.parse_args(argv)

    stdout_mode = bool(args.stdout or args.out == "-")
    if args.stdout and args.out not in (None, "-"):
        return _emit_error(
            "--stdout cannot be combined with --out FILE",
            command="plan",
            as_json=args.json,
        )
    try:
        root = Path(args.root).resolve() if args.root else _REPO_ROOT
        with tempfile.TemporaryDirectory(prefix="rtrans-plan-") as td:
            tmp = Path(td)
            override_paths = _override_paths_with_organism(args.configfile, args.organism, tmp)
            out_path = None
            if stdout_mode:
                out_path = tmp / "analysis_plan.stdout.json"
            elif args.out is not None:
                out = Path(args.out)
                out_path = out if out.is_absolute() else Path.cwd() / out
            elif args.json:
                base_cfg = Path(args.config) if args.config else root / "config" / "config.yaml"
                if args.config and not base_cfg.is_absolute():
                    base_cfg = Path.cwd() / base_cfg
                if not base_cfg.is_file():
                    raise FileNotFoundError(f"config not found: {base_cfg}")
                cfg = _load_merged_config(base_cfg, override_paths)
                out_path = _default_plan_path(root, cfg)

            script_cmd = [sys.executable, str(ANALYSIS_PLAN_SCRIPT), "--root", str(root)]
            if args.config:
                script_cmd.extend(["--config", str(args.config)])
            for path in override_paths:
                script_cmd.extend(["--configfile", path])
            if out_path is not None:
                script_cmd.extend(["--out", str(out_path)])

            capture = bool(args.json or stdout_mode)
            if not capture:
                return subprocess.run(script_cmd).returncode
            proc = subprocess.run(script_cmd, capture_output=True, text=True)
            if proc.returncode != 0:
                detail = (proc.stderr or proc.stdout or "").strip() or "analysis_plan.py failed"
                if args.json:
                    return _emit_error(detail, command="plan", as_json=True)
                if proc.stderr:
                    sys.stderr.write(proc.stderr)
                if proc.stdout:
                    sys.stderr.write(proc.stdout)
                return proc.returncode
            if out_path is None or not out_path.is_file():
                return _emit_error(
                    f"analysis plan was not written: {out_path}",
                    command="plan",
                    as_json=args.json,
                )
            text = out_path.read_text(encoding="utf-8")
            sys.stdout.write(text if text.endswith("\n") else text + "\n")
            if proc.stderr:
                sys.stderr.write(proc.stderr)
            return EXIT_OK
    except Exception as exc:
        return _emit_error(str(exc), command="plan", as_json=args.json)
