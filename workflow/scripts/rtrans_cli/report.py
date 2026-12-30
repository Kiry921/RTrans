"""``rtrans report`` command (wraps check_results/check_run)."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from .common import (
    ACTIVE_RUN_FILENAME,
    CHECK_RESULTS,
    CHECK_RUN,
    EXIT_ERROR,
    EXIT_OK,
    RUN_INDEX_FILENAME,
    RUN_MANIFEST_FILENAME,
    RUNS_DIRNAME,
    _ArgumentParser,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_ORGANISM_HELP,
    _REPO_ROOT,
    _emit_error,
    _json_print,
    _load_merged_config,
    _override_paths_with_organism,
    _resolve_results_dir_from_config,
)


def _report_results_command(args, results_dir, config_path, configfiles) -> list[str]:
    cmd = [sys.executable, str(CHECK_RESULTS)]
    if results_dir:
        cmd.extend(["--results", str(results_dir)])
    if config_path:
        cmd.extend(["--config", str(config_path)])
    for override in configfiles:
        cmd.extend(["--configfile", str(override)])
    if args.allow_empty:
        cmd.append("--allow-empty")
    return cmd


def _report_run_command(args, results_dir) -> list[str]:
    cmd = [sys.executable, str(CHECK_RUN)]
    if results_dir:
        cmd.extend(["--results", str(results_dir)])
    if args.run_manifest:
        cmd.extend(["--run-manifest", str(args.run_manifest)])
    if args.run_id:
        cmd.extend(["--run-id", str(args.run_id)])
    if args.check_extras:
        cmd.append("--check-extras")
    if args.list_runs:
        cmd.append("--list-runs")
    if args.export_rocrate:
        cmd.extend(["--export-rocrate", str(args.export_rocrate)])
    if args.rocrate_skip_artifacts:
        cmd.append("--rocrate-skip-artifacts")
    if args.json:
        cmd.append("--json")
    return cmd


def cmd_report(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans report",
        description=(
            "Run canonical verification reports by wrapping bin/check_results.py "
            "(manifests/files/reports) and/or bin/check_run.py (run manifest "
            "artifact integrity; RO-Crate export)."
        ),
        epilog=(
            "TARGET:\n"
            "  results   check canonical result folders/manifests with check_results.py (default)\n"
            "  run       check run_manifest.json integrity with check_run.py\n"
            "  all       run both; run check is explicitly skipped when no run manifest exists\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument(
        "target",
        nargs="?",
        choices=("results", "run", "all"),
        default="results",
        help="Which verification report to run (default: results)",
    )
    ap.add_argument(
        "--results",
        default=None,
        metavar="DIR",
        help="Results directory forwarded to check_results.py / check_run.py",
    )
    ap.add_argument(
        "--config",
        default=None,
        metavar="FILE",
        help="Base config for check_results.py expected manifests/reports",
    )
    ap.add_argument(
        "--configfile",
        action="append",
        default=[],
        metavar="FILE",
        help=_COMMON_CONFIGFILE_HELP + " (requires or defaults --config)",
    )
    ap.add_argument(
        "--organism",
        default=None,
        metavar="PROFILE",
        help=_COMMON_ORGANISM_HELP + " (for check_results.py expected outputs)",
    )
    ap.add_argument(
        "--allow-empty", action="store_true", help="Forward to check_results.py --allow-empty"
    )
    ap.add_argument(
        "--run-manifest",
        default=None,
        metavar="PATH",
        help="Forward to check_run.py --run-manifest",
    )
    ap.add_argument(
        "--run-id", default=None, metavar="RUN_ID", help="Forward to check_run.py --run-id"
    )
    ap.add_argument(
        "--check-extras", action="store_true", help="Forward to check_run.py --check-extras"
    )
    ap.add_argument("--list-runs", action="store_true", help="Forward to check_run.py --list-runs")
    ap.add_argument(
        "--export-rocrate",
        default=None,
        metavar="OUT_DIR",
        help="Forward to check_run.py --export-rocrate OUT_DIR",
    )
    ap.add_argument(
        "--rocrate-skip-artifacts",
        action="store_true",
        help="Forward to check_run.py --rocrate-skip-artifacts",
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Print a machine-readable envelope JSON (check stdout/stderr embedded)",
    )
    args = ap.parse_args(argv)

    try:
        capture = bool(args.json)
        with tempfile.TemporaryDirectory(prefix="rtrans-report-") as td:
            tmp = Path(td)
            base_cfg = None
            configfiles = []
            config_for_check = None
            cfg = None
            if args.config:
                base_cfg = Path(args.config)
                if not base_cfg.is_file():
                    raise FileNotFoundError(f"config not found: {base_cfg}")
                config_for_check = str(base_cfg)
            elif args.configfile or args.organism:
                default_cfg = Path.cwd() / "config" / "config.yaml"
                if not default_cfg.is_file():
                    default_cfg = _REPO_ROOT / "config" / "config.yaml"
                if not default_cfg.is_file():
                    raise FileNotFoundError(f"config not found: {default_cfg}")
                base_cfg = default_cfg
                config_for_check = str(default_cfg)
            if base_cfg is not None:
                configfiles = _override_paths_with_organism(args.configfile, args.organism, tmp)
                cfg = _load_merged_config(base_cfg, configfiles)

            results_dir = None
            if args.results:
                results_dir = str(Path(args.results))
            elif base_cfg is not None and cfg is not None:
                results_dir = str(_resolve_results_dir_from_config(base_cfg, cfg))

            checks: dict[str, dict[str, Any]] = {}
            errors: list[str] = []

            if args.target in ("results", "all"):
                cmd = _report_results_command(args, results_dir, config_for_check, configfiles)
                if not capture and args.target == "all":
                    print("== check_results (canonical results/manifests) ==")
                if capture:
                    proc = subprocess.run(cmd, capture_output=True, text=True)
                    checks["results"] = {
                        "status": "passed" if proc.returncode == 0 else "failed",
                        "returncode": proc.returncode,
                        "stdout": proc.stdout,
                        "stderr": proc.stderr,
                    }
                else:
                    proc_raw = subprocess.run(cmd)
                    checks["results"] = {
                        "status": "passed" if proc_raw.returncode == 0 else "failed",
                        "returncode": proc_raw.returncode,
                    }

            if args.target in ("run", "all"):
                run_skip_reason = None
                if args.target == "all" and not any(
                    (args.run_manifest, args.run_id, args.list_runs)
                ):
                    res_path = Path(results_dir) if results_dir else Path("results")
                    has_run_data = (
                        (res_path / RUN_MANIFEST_FILENAME).is_file()
                        or (res_path / RUNS_DIRNAME / RUN_INDEX_FILENAME).is_file()
                        or (res_path / RUNS_DIRNAME / ACTIVE_RUN_FILENAME).is_file()
                    )
                    if not has_run_data:
                        run_skip_reason = (
                            f"no {RUN_MANIFEST_FILENAME} or archived runs found under "
                            f"{res_path}; run check skipped (steps.run_manifest may be disabled)"
                        )
                if run_skip_reason:
                    checks["run"] = {"status": "skipped", "reason": run_skip_reason}
                    if not capture:
                        print(f"== check_run skipped: {run_skip_reason}")
                else:
                    cmd = _report_run_command(args, results_dir)
                    if not capture and args.target == "all":
                        print("== check_run (run manifest integrity) ==")
                    if capture:
                        proc = subprocess.run(cmd, capture_output=True, text=True)
                        parsed = None
                        if proc.stdout.strip():
                            try:
                                parsed = json.loads(proc.stdout)
                            except Exception:
                                parsed = None
                        checks["run"] = {
                            "status": "passed" if proc.returncode == 0 else "failed",
                            "returncode": proc.returncode,
                            "json": parsed,
                            "stdout": "" if parsed is not None else proc.stdout,
                            "stderr": proc.stderr,
                        }
                    else:
                        proc_raw = subprocess.run(cmd)
                        checks["run"] = {
                            "status": "passed" if proc_raw.returncode == 0 else "failed",
                            "returncode": proc_raw.returncode,
                        }

            for name, record in checks.items():
                if record.get("status") == "failed":
                    detail = ""
                    parsed = record.get("json")
                    if isinstance(parsed, dict) and parsed.get("error"):
                        detail = f": {parsed['error']}"
                    errors.append(
                        f"{name} check failed (exit code {record.get('returncode')}){detail}"
                    )
            ok = not errors
            if args.json:
                _json_print(
                    {
                        "ok": ok,
                        "command": "report",
                        "target": args.target,
                        "results_dir": results_dir,
                        "config": config_for_check,
                        "checks": checks,
                        "errors": errors,
                    }
                )
            return EXIT_OK if ok else EXIT_ERROR
    except Exception as exc:
        return _emit_error(str(exc), command="report", as_json=args.json)
