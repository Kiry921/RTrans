"""``rtrans plan`` command (wraps ``workflow/scripts/analysis_plan.py``)."""

from __future__ import annotations

import argparse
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
    _load_yaml_mapping,
    _merge_config_dicts,
    _override_paths_with_organism,
    _yaml_module,
)
from .plan_summary import render_plan_summary


def _default_plan_path(root: Path, cfg: dict) -> Path:
    rdir = Path(str(cfg.get("results_dir", "results") or "results"))
    base = rdir if rdir.is_absolute() else Path(root) / rdir
    return base / PLAN_FILENAME


def _display_path_arg(value) -> str:
    return str(value).replace("\\", "/")


def _summary_config_arg(args, root: Path) -> str:
    if args.config:
        return _display_path_arg(args.config)
    candidate = (root / "config" / "config.yaml").resolve()
    try:
        return candidate.relative_to(Path.cwd().resolve()).as_posix()
    except ValueError:
        return candidate.as_posix()


def _summary_context(args, root: Path) -> dict:
    return {
        "config": _summary_config_arg(args, root),
        "configfiles": [_display_path_arg(p) for p in (args.configfile or [])],
        "organism": args.organism,
    }


def _write_output_text(out: str, text: str) -> Path:
    path = Path(out)
    if not path.is_absolute():
        path = Path.cwd() / path
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def cmd_plan(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans plan",
        description=(
            "Build/write the organism-aware analysis_plan.json by wrapping "
            "workflow/scripts/analysis_plan.py. By default writes "
            "<results_dir>/analysis_plan.json; use --out or --stdout. "
            "Use --summary (or --format summary) for a deterministic read-only "
            "human-readable pre-run review; --format yaml renders the plan as YAML."
        ),
        epilog=(
            "Pre-run checklist:\n"
            "  1. rtrans validate --config config/config.yaml\n"
            "  2. rtrans plan --config config/config.yaml --summary\n"
            "  3. rtrans run --dry-run --cores 1 --config config/config.yaml\n"
            "  4. rtrans run --cores N --config config/config.yaml\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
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
        help="Output path (default for JSON: <root>/<results_dir>/analysis_plan.json; "
        "'-' writes to stdout without writing a file). For --summary/--format summary|yaml "
        "the summary/YAML text is also written here when a path is given.",
    )
    ap.add_argument(
        "--stdout",
        action="store_true",
        help="Print the plan JSON to stdout without writing a persistent plan file "
        "(with --summary/--format summary|yaml always read-only)",
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Print the plan JSON to stdout (plan is still written unless --stdout)",
    )
    ap.add_argument(
        "--summary",
        action="store_true",
        help="Print a deterministic human-readable summary of the resolved plan for "
        "pre-run review (read-only; no plan file is written unless --out PATH is given)",
    )
    ap.add_argument(
        "--format",
        choices=("summary", "json", "yaml"),
        default=None,
        metavar="FORMAT",
        help="Output format: summary (human-readable review), json (default plan JSON "
        "contract) or yaml (plan as YAML). summary/yaml are read-only unless --out PATH "
        "is given.",
    )
    args = ap.parse_args(argv)

    stdout_mode = bool(args.stdout or args.out == "-")
    if args.stdout and args.out not in (None, "-"):
        return _emit_error(
            "--stdout cannot be combined with --out FILE",
            command="plan",
            as_json=args.json,
        )

    output_format = args.format
    if args.summary:
        if output_format not in (None, "summary"):
            return _emit_error(
                f"--summary cannot be combined with --format {output_format}",
                command="plan",
                as_json=args.json,
            )
        output_format = "summary"
    if output_format is None:
        output_format = "json"
    if args.json and output_format != "json":
        flag = "--summary" if args.summary else f"--format {output_format}"
        return _emit_error(
            f"--json cannot be combined with {flag}",
            command="plan",
            as_json=True,
        )

    try:
        root = Path(args.root).resolve() if args.root else _REPO_ROOT
        if output_format in ("summary", "yaml"):
            return _plan_render_output(args, output_format=output_format, root=root)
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


def _load_plan_config(args, root: Path) -> dict:
    base = Path(args.config) if args.config else root / "config" / "config.yaml"
    if args.config and not base.is_absolute():
        base = Path.cwd() / base
    if not base.is_file():
        raise FileNotFoundError(f"config not found: {base}")
    cfg = _load_yaml_mapping(base)
    for raw in args.configfile or []:
        op = Path(raw)
        if not op.is_absolute():
            op = Path.cwd() / op
        if not op.is_file():
            raise ValueError(f"override config not found: {raw}")
        cfg = _merge_config_dicts(cfg, _load_yaml_mapping(op))
    if args.organism:
        cfg = _merge_config_dicts(cfg, {"organism": str(args.organism)})
    return cfg


def _plan_render_output(args, *, output_format: str, root: Path) -> int:
    """Render the resolved plan as summary Markdown or YAML (read-only in-process)."""
    from analysis_plan import build_analysis_plan, validate_analysis_plan

    cfg = _load_plan_config(args, root)
    plan = validate_analysis_plan(build_analysis_plan(cfg, root))
    if output_format == "summary":
        text = render_plan_summary(plan, command_context=_summary_context(args, root))
    else:
        yaml = _yaml_module()
        text = yaml.safe_dump(plan, sort_keys=False, allow_unicode=True)
        if not text.endswith("\n"):
            text += "\n"
    if args.out not in (None, "-"):
        _write_output_text(args.out, text)
    sys.stdout.write(text)
    return EXIT_OK
