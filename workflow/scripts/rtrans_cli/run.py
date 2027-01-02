"""``rtrans run`` command: primary run entrypoint (issue #98).

``rtrans run`` is the user-facing way to launch the analysis workflow.  It
builds the Snakemake command as an argument list (never through a shell),
defaults to the safe ``all`` target when no explicit target is given, accepts
project directories as well as config overrides, and prints a concise
resolved context (organism/profile, input mode, steps, targets, cores, output
locations and warnings) before execution.  Snakemake remains the underlying
engine and every explicit Snakemake target/option is still passable through
for advanced use.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from .common import (
    EXIT_ERROR,
    EXIT_NOT_FOUND,
    _REPO_ROOT,
    _ArgumentParser,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_ORGANISM_HELP,
    _emit_error,
    _load_merged_config,
    _merge_config_dicts,
    _write_yaml,
)

DEFAULT_TARGET = "all"
BASE_CONFIG_PATH = _REPO_ROOT / "config" / "config.yaml"


def _split_passthrough(raw: list[str]) -> tuple[list[str], list[str]]:
    if "--" in raw:
        idx = raw.index("--")
        return raw[:idx], raw[idx + 1 :]
    return list(raw), []


def _normalize_snakemake_arg_tokens(tokens: list[str]) -> list[str]:
    """Allow ``--snakemake-arg --flag`` (argparse rejects option-like values)."""
    out = []
    i = 0
    while i < len(tokens):
        token = tokens[i]
        if token == "--snakemake-arg" and i + 1 < len(tokens):
            out.append(f"--snakemake-arg={tokens[i + 1]}")
            i += 2
        else:
            out.append(token)
            i += 1
    return out


def _snakemake_argv(
    executable,
    *,
    config=None,
    configfiles=(),
    organism_file=None,
    profile=None,
    cores=None,
    dry_run=False,
    snakemake_args=(),
    targets=(),
    passthrough=(),
) -> list[str]:
    argv = [str(executable)]
    if config:
        argv.extend(["--configfile", str(config)])
    for cf in configfiles:
        argv.extend(["--configfile", str(cf)])
    if organism_file:
        argv.extend(["--configfile", str(organism_file)])
    if profile:
        argv.extend(["--profile", str(profile)])
    if cores is not None:
        argv.extend(["--cores", str(cores)])
    if dry_run:
        argv.append("--dry-run")
    argv.extend(str(x) for x in snakemake_args)
    selected_targets = list(targets) or [DEFAULT_TARGET]
    argv.extend(str(x) for x in selected_targets)
    argv.extend(str(x) for x in passthrough)
    return argv


def _resolve_snakemake_executable(explicit=None) -> str:
    requested = explicit or os.environ.get("RTRANS_SNAKEMAKE") or "snakemake"
    p = Path(requested)
    has_separator = (
        p.is_absolute()
        or os.sep in requested
        or "/" in requested
        or (os.altsep is not None and os.altsep in requested)
    )
    if has_separator or p.is_file():
        candidate = p if p.is_absolute() else Path.cwd() / p
        if candidate.is_file():
            return str(p if p.is_absolute() else candidate.resolve())
        raise FileNotFoundError(f"snakemake executable not found: {requested}")
    found = shutil.which(requested)
    if found:
        return found
    raise FileNotFoundError(
        f"snakemake executable not found: {requested!r}. Install Snakemake and add it "
        "to PATH, pass --snakemake-executable /path/to/snakemake, or set RTRANS_SNAKEMAKE."
    )


def _abs_from_cwd(raw) -> Path:
    p = Path(str(raw)).expanduser()
    if not p.is_absolute():
        p = Path.cwd() / p
    return p.resolve()


def _resolve_input_path(raw, label: str) -> Path:
    p = Path(str(raw)).expanduser()
    if p.is_absolute():
        if not p.is_file():
            raise ValueError(f"{label} not found: {raw}")
        return p
    absolute = Path.cwd() / p
    if not absolute.is_file():
        raise ValueError(f"{label} not found: {raw}")
    return absolute.resolve()


def _resolve_project_config(project_dir) -> tuple[Path, Path]:
    directory = _abs_from_cwd(project_dir)
    if not directory.exists():
        raise ValueError(f"project directory not found: {project_dir}")
    if not directory.is_dir():
        raise ValueError(f"project path is not a directory: {project_dir}")
    candidates = (
        directory / "config.yaml",
        directory / "config" / "config.yaml",
    )
    for candidate in candidates:
        if candidate.is_file():
            return directory, candidate
    raise ValueError(
        f"project config not found in {project_dir}: expected config.yaml "
        "(rtrans init layout) or config/config.yaml"
    )


def _resolve_profile_arg(raw):
    if raw is None:
        return None
    text = str(raw)
    p = Path(text).expanduser()
    path_like = (
        p.is_absolute()
        or os.sep in text
        or "/" in text
        or (os.altsep is not None and os.altsep in text)
    )
    if not path_like:
        return text
    candidate = _abs_from_cwd(text)
    if not candidate.exists():
        raise ValueError(f"Snakemake profile directory not found: {raw}")
    if not candidate.is_dir():
        raise ValueError(f"Snakemake profile path is not a directory: {raw}")
    return str(candidate)


def _resolve_organism_override(organism):
    if not organism:
        return None
    from analysis_plan import find_profile_key, load_organism_profiles

    profiles = load_organism_profiles(_REPO_ROOT)
    if not find_profile_key(profiles, organism):
        known = ", ".join(sorted(profiles))
        raise ValueError(f"unknown organism profile {organism!r}; known profiles: {known}")
    return str(organism)


def _load_run_plan(*, config_path, configfiles, organism) -> dict:
    override_paths = []
    if config_path is not None:
        override_paths.append(str(config_path))
    override_paths.extend(str(path) for path in configfiles)
    base_config = BASE_CONFIG_PATH if BASE_CONFIG_PATH.is_file() else None
    if base_config is None:
        raise ValueError(f"base config not found: {BASE_CONFIG_PATH}")
    cfg = _load_merged_config(base_config, override_paths)
    if organism:
        cfg = _merge_config_dicts(cfg, {"organism": str(organism)})
    try:
        from analysis_plan import build_analysis_plan, validate_analysis_plan

        return validate_analysis_plan(build_analysis_plan(cfg, _REPO_ROOT))
    except Exception as exc:
        raise ValueError(
            f"cannot resolve analysis plan for run context: {exc}; "
            "run `rtrans validate` / `rtrans doctor` to inspect the configuration"
        ) from exc


def _fmt_value(value) -> str:
    if value is None:
        return "(not set)"
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _mapping(value) -> dict:
    return value if isinstance(value, dict) else {}


def _sequence(value) -> list:
    return value if isinstance(value, list) else []


def _resolve_output_path(value, root: Path = _REPO_ROOT) -> Path:
    raw = value if value not in (None, "") else "results"
    path = Path(str(raw))
    if not path.is_absolute():
        path = Path(root) / path
    return path.resolve()


def _run_manifest_path(plan: dict, results_dir: Path) -> Path:
    eo = _mapping(plan.get("expected_outputs"))
    run_manifest = _mapping(eo.get("run_manifest"))
    rel = run_manifest.get("path")
    if isinstance(rel, str) and rel.strip():
        path = Path(rel)
        if path.is_absolute():
            return path
        return results_dir / path
    return results_dir / "run_manifest.json"


def _step_summary(plan: dict) -> tuple[list[str], int, int]:
    enabled: list[str] = []
    opt_in = 0
    disabled = 0
    steps = _mapping(plan.get("steps"))
    skip_reasons = _mapping(plan.get("skip_reasons"))
    for step_id, raw_step in steps.items():
        step = _mapping(raw_step)
        if step.get("enabled"):
            enabled.append(str(step_id))
            continue
        reason = _mapping(step.get("skip_reason")) or _mapping(skip_reasons.get(step_id))
        code = reason.get("code")
        if code == "not_configured":
            opt_in += 1
        else:
            disabled += 1
    return enabled, disabled, opt_in


def _render_run_context(
    *,
    plan: dict,
    project_dir: Path | None,
    config_path: Path | None,
    configfiles: list[Path],
    organism: str | None,
    targets: list[str],
    default_target: bool,
    cores: int | None,
    profile: str | None,
    dry_run: bool,
) -> str:
    from .plan_summary import _collect_warnings

    lines = ["rtrans run: resolved context"]
    if project_dir is not None:
        lines.append(f"  Project: {project_dir}")
    lines.append(f"  Base config: {BASE_CONFIG_PATH}")
    if config_path is not None:
        label = "Project config" if project_dir is not None else "Config override"
        lines.append(f"  {label}: {config_path}")
    if configfiles:
        lines.append("  Configfiles: " + ", ".join(str(path) for path in configfiles))
    if organism:
        lines.append(f"  Organism override: {organism}")

    org = _mapping(plan.get("organism"))
    lines.append(
        "  Organism: {profile} (code={code}, name={name}, legacy={legacy})".format(
            profile=_fmt_value(org.get("profile_key")),
            code=_fmt_value(org.get("code")),
            name=_fmt_value(org.get("name")),
            legacy=_fmt_value(org.get("legacy")),
        )
    )
    mode = _mapping(plan.get("input_mode"))
    lines.append(
        f"  Input mode: {_fmt_value(mode.get('mode'))} (source={_fmt_value(mode.get('source'))})"
    )
    models = [m for m in _sequence(plan.get("models")) if isinstance(m, dict)]
    model_slugs = ", ".join(str(m.get("slug") or "?") for m in models) or "(none)"
    lines.append(f"  Models: {len(models)} ({model_slugs})")
    enabled, disabled, opt_in = _step_summary(plan)
    lines.append(
        f"  Steps: {len(enabled)} enabled ({', '.join(enabled) or 'none'}), "
        f"{disabled} disabled, {opt_in} opt-in (not configured)"
    )
    large = _mapping(plan.get("large_dataset"))
    if large.get("active"):
        lines.append(
            f"  Large dataset: active ({_fmt_value(large.get('reason_code'))}: "
            f"{_fmt_value(large.get('reason'))})"
        )
    overrides = _mapping(plan.get("model_overrides"))
    if overrides.get("configured"):
        override_models = _mapping(overrides.get("models"))
        lines.append(f"  Model overrides: configured ({len(override_models)} model(s))")
    warnings = _collect_warnings(plan)
    if warnings:
        lines.append(f"  Warnings ({len(warnings)}):")
        for warning in warnings:
            lines.append(f"    - {warning}")
    else:
        lines.append("  Warnings: none")

    target_suffix = " (default)" if default_target else ""
    if len(targets) == 1:
        lines.append(f"  Selected target: {targets[0]}{target_suffix}")
    else:
        lines.append(f"  Selected targets: {', '.join(targets)}{target_suffix}")
    cores_text = str(cores) if cores is not None else "(Snakemake default/profile)"
    lines.append(f"  Cores: {cores_text}")
    if profile:
        lines.append(f"  Snakemake profile: {profile}")
    if dry_run:
        lines.append("  Dry run: yes - dry-run DAG validation only; no jobs executed")
    else:
        lines.append("  Dry run: no")

    results_dir = _resolve_output_path(plan.get("results_dir"))
    log_dir = _resolve_output_path(plan.get("log_dir", "logs"))
    lines.append("  Output locations:")
    lines.append(f"    Results dir: {results_dir}")
    lines.append(f"    Log dir: {log_dir}")
    lines.append(f"    Analysis plan: {results_dir / 'analysis_plan.json'}")
    lines.append(f"    Run manifest: {_run_manifest_path(plan, results_dir)}")
    return "\n".join(lines)


def _quote_arg(value) -> str:
    text = str(value)
    if text and all(ch.isalnum() or ch in "-_./:\\" for ch in text):
        return text
    return '"' + text.replace('"', '\\"') + '"'


def _failure_guidance(
    returncode: int,
    *,
    results_dir: Path,
    log_dir: Path,
    run_manifest: Path,
) -> str:
    status_cmd = f"rtrans status --results {_quote_arg(results_dir)}"
    report_cmd = f"rtrans report all --results {_quote_arg(results_dir)}"
    lines = [
        f"rtrans run: Snakemake failed with exit code {returncode}.",
        (
            f"  Logs: {log_dir} (per-step logs), "
            f"{log_dir / 'benchmarks'} (benchmarks), "
            f"{_REPO_ROOT / '.snakemake' / 'log'} (Snakemake log)"
        ),
        (f"  Manifests: {results_dir / 'analysis_plan.json'}, {run_manifest}"),
        f"  Inspect status: {status_cmd}",
        f"  Verify results: {report_cmd}",
    ]
    return "\n".join(lines) + "\n"


def cmd_run(argv) -> int:
    raw = list(argv)
    before, passthrough = _split_passthrough(raw)
    before = _normalize_snakemake_arg_tokens(before)
    ap = _ArgumentParser(
        prog="rtrans run",
        description=(
            "Primary RTrans run entrypoint. Launches the analysis workflow through "
            "Snakemake with safe (list-based, no shell) option pass-through. Without an "
            "explicit TARGET the safe default target 'all' is used. Use --project DIR for "
            "a project created by 'rtrans init' (config.yaml) or an RTrans project copy "
            "(config/config.yaml). --dry-run/-n validates the DAG without launching jobs. "
            "Known wrapper options are translated; arbitrary Snakemake options can be "
            "passed with --snakemake-arg TOKEN (repeatable) or after '--'. Positional "
            "arguments are explicit Snakemake targets (advanced use)."
        ),
        epilog=(
            "Golden path (run from the RTrans checkout root):\n"
            "  rtrans init my_study --non-interactive\n"
            "  rtrans validate my_study/config.yaml\n"
            "  rtrans doctor my_study/config.yaml\n"
            "  rtrans plan --config my_study/config.yaml --summary\n"
            "  rtrans run --dry-run --project my_study --cores 1\n"
            "  rtrans run --project my_study --cores 4\n"
            "\n"
            "Advanced/custom targets and raw Snakemake options:\n"
            "  rtrans run --dry-run --cores 1\n"
            "  rtrans run --cores 4 --configfile override.yaml all\n"
            "  rtrans run -n --cores 1 -- --keep-going\n"
            "  rtrans run --snakemake-arg=--keep-going --cores 2 modern_de_all\n"
            "\n"
            "rtrans run never prompts interactively; --yes/--no-confirm are accepted "
            "for script/CI explicitness."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument(
        "targets",
        nargs="*",
        metavar="TARGET",
        help="Explicit Snakemake targets/rules passed after wrapper options (default: all)",
    )
    ap.add_argument(
        "--project",
        default=None,
        metavar="DIR",
        help="Project directory created by 'rtrans init' (DIR/config.yaml) or an "
        "RTrans project copy (DIR/config/config.yaml); resolved project config is "
        "passed to Snakemake as the first --configfile override",
    )
    ap.add_argument(
        "--config",
        default=None,
        metavar="FILE",
        help="Additional configfile passed to Snakemake as --configfile "
        "(Snakemake always starts from config/config.yaml; not combinable with --project)",
    )
    ap.add_argument(
        "--configfile", action="append", default=[], metavar="FILE", help=_COMMON_CONFIGFILE_HELP
    )
    ap.add_argument(
        "--organism",
        default=None,
        metavar="PROFILE",
        help=_COMMON_ORGANISM_HELP + " (validated and passed as temporary --configfile, "
        "removed after run)",
    )
    ap.add_argument(
        "--profile",
        default=None,
        metavar="PROFILE",
        help="Snakemake profile directory/name forwarded as --profile",
    )
    ap.add_argument(
        "--cores",
        type=int,
        default=None,
        metavar="N",
        help="Number of cores forwarded as --cores N",
    )
    ap.add_argument(
        "--dry-run",
        "-n",
        action="store_true",
        help="Forward --dry-run: validate the DAG only; no jobs are executed",
    )
    ap.add_argument(
        "--snakemake-arg",
        action="append",
        default=[],
        metavar="ARG",
        help="Pass one raw token to Snakemake (repeatable; value may start with '-')",
    )
    ap.add_argument(
        "--snakemake-executable",
        default=None,
        metavar="PATH",
        help="Snakemake executable (default: RTRANS_SNAKEMAKE env or 'snakemake' on PATH)",
    )
    ap.add_argument(
        "--yes",
        "-y",
        action="store_true",
        help="Non-interactive confirmation bypass (rtrans run never prompts; accepted "
        "for scripts/CI)",
    )
    ap.add_argument(
        "--no-confirm",
        action="store_true",
        help="Do not ask for confirmation before launching (default behavior; accepted "
        "for scripts/CI)",
    )
    args = ap.parse_args(before)

    try:
        if args.project and args.config:
            raise ValueError(
                "specify either --project DIR or --config FILE, not both; --project "
                "resolves DIR/config.yaml or DIR/config/config.yaml"
            )
        project_dir = None
        config_path = None
        if args.project:
            project_dir, project_config = _resolve_project_config(args.project)
            config_path = project_config
        elif args.config:
            config_path = _resolve_input_path(args.config, "config")
        configfiles = [_resolve_input_path(raw_path, "configfile") for raw_path in args.configfile]
        profile = _resolve_profile_arg(args.profile)
        organism = _resolve_organism_override(args.organism)

        try:
            executable = _resolve_snakemake_executable(args.snakemake_executable)
        except FileNotFoundError as exc:
            sys.stderr.write(f"rtrans run: error: {exc}\n")
            return EXIT_NOT_FOUND

        plan = _load_run_plan(
            config_path=config_path,
            configfiles=configfiles,
            organism=organism,
        )
        targets = [str(target) for target in args.targets] or [DEFAULT_TARGET]
        default_target = not args.targets
        context = _render_run_context(
            plan=plan,
            project_dir=project_dir,
            config_path=config_path,
            configfiles=configfiles,
            organism=organism,
            targets=targets,
            default_target=default_target,
            cores=args.cores,
            profile=profile,
            dry_run=args.dry_run,
        )
        sys.stdout.write(context + "\n")
        sys.stdout.flush()

        results_dir = _resolve_output_path(plan.get("results_dir"))
        log_dir = _resolve_output_path(plan.get("log_dir", "logs"))
        run_manifest = _run_manifest_path(plan, results_dir)

        with tempfile.TemporaryDirectory(prefix="rtrans-run-") as td:
            organism_file = None
            if organism:
                organism_file = str(
                    _write_yaml(
                        Path(td) / "organism_override.yaml",
                        {"organism": organism},
                    )
                )
            command = _snakemake_argv(
                executable,
                config=config_path,
                configfiles=configfiles,
                organism_file=organism_file,
                profile=profile,
                cores=args.cores,
                dry_run=args.dry_run,
                snakemake_args=args.snakemake_arg,
                targets=targets,
                passthrough=passthrough,
            )
            try:
                returncode = subprocess.run(command, cwd=str(_REPO_ROOT)).returncode
            except OSError as exc:
                sys.stderr.write(
                    f"rtrans run: error: cannot execute snakemake ({executable}): {exc}\n"
                )
                return EXIT_ERROR
            if returncode != 0:
                sys.stderr.write(
                    _failure_guidance(
                        returncode,
                        results_dir=results_dir,
                        log_dir=log_dir,
                        run_manifest=run_manifest,
                    )
                )
            return returncode
    except Exception as exc:
        return _emit_error(str(exc), command="run")
