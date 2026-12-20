#!/usr/bin/env python3
"""rtrans command line entry point (``bin/rtrans.py`` / ``bin/rtrans``).

Unified CLI for RTrans workflows.  Every subcommand is a thin wrapper around
the existing scripts so direct script/Snakefile usage stays unchanged:

    rtrans validate  -> bin/check_config.py
    rtrans plan      -> workflow/scripts/analysis_plan.py
    rtrans run       -> snakemake (safe argument pass-through)
    rtrans status    -> read-only results/plan/counts/run summary
    rtrans report    -> bin/check_results.py / bin/check_run.py
    rtrans cache     -> read-only resources/cache/counts listing/info
    rtrans compare   -> workflow/scripts/compare_runs.py (issue #20)

``bin/rtrans`` is a POSIX executable launcher (shebang) that runs this file,
so on POSIX systems ``bin/rtrans`` can be placed on PATH; on Windows use
``python bin/rtrans.py ...`` or ``python bin/rtrans ...``.

Global conventions:
  * exit code 0 on success;
  * exit code 1 on CLI/validation/IO/underlying-check failure;
  * exit code 2 for ``compare`` when runs are incompatible (issue #20;
    ``--allow-incompatible`` returns 0);
  * exit code 127 when a required external executable (snakemake) is missing;
  * ``--json`` output (where supported) is a single JSON document on stdout.

Run ``rtrans COMMAND --help`` for command-specific options.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent
_BIN_DIR = _REPO_ROOT / "bin"
_SCRIPTS_DIR = _REPO_ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from compare_runs import _ArgumentParser, compare_command_main  # noqa: E402
from rtrans_core.paths import display_path  # noqa: E402

CHECK_CONFIG = _BIN_DIR / "check_config.py"
CHECK_RESULTS = _BIN_DIR / "check_results.py"
CHECK_RUN = _BIN_DIR / "check_run.py"
ANALYSIS_PLAN_SCRIPT = _SCRIPTS_DIR / "analysis_plan.py"

EXIT_OK = 0
EXIT_ERROR = 1
EXIT_INCOMPATIBLE = 2
EXIT_NOT_FOUND = 127

PLAN_FILENAME = "analysis_plan.json"
RUN_MANIFEST_FILENAME = "run_manifest.json"
RUNS_DIRNAME = "runs"
RUN_INDEX_FILENAME = "index.json"
ACTIVE_RUN_FILENAME = "active_run.json"

CLI_VERSION = (
    "rtrans CLI (issue #51; commands: validate, plan, run, status, report, cache, compare)"
)

_COMMON_CONFIG_HELP = (
    "Base config YAML (default: <root>/config/config.yaml for plan; "
    "repository config/config.yaml for validate)"
)
_COMMON_CONFIGFILE_HELP = "Override config YAML merged over the base config (repeatable)"
_COMMON_ORGANISM_HELP = (
    "Organism profile override (e.g. human, arabidopsis, custom) applied as an "
    "additional config override"
)


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------
def _emit_error(message, *, command=None, as_json=False) -> int:
    msg = str(message)
    if as_json:
        payload = {"ok": False, "error": msg}
        if command:
            payload["command"] = command
        print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))
    else:
        prefix = f"rtrans {command}: error" if command else "rtrans: error"
        sys.stderr.write(f"{prefix}: {msg}\n")
    return EXIT_ERROR


def _yaml_module():
    try:
        import yaml
    except ImportError as exc:  # pragma: no cover - dependency error
        raise RuntimeError("PyYAML is required for YAML config handling") from exc
    return yaml


def _load_yaml_mapping(path) -> dict:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"config not found: {p}")
    yaml = _yaml_module()
    try:
        data = yaml.safe_load(p.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ValueError(f"cannot read YAML {p}: {exc}") from exc
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ValueError(f"{p} must contain a YAML mapping")
    return data


def _write_yaml(path, payload) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    yaml = _yaml_module()
    p.write_text(yaml.safe_dump(payload, sort_keys=False, allow_unicode=True), encoding="utf-8")
    return p


def _merge_config_dicts(base: dict, override: dict) -> dict:
    from config_validation import merge_config_dicts

    return merge_config_dicts(base, override)


def _override_paths_with_organism(configfiles, organism, tmp_dir: Path) -> list[str]:
    """Return configfile override paths, appending a temporary organism override."""
    paths = [str(p) for p in (configfiles or [])]
    if organism:
        override_path = Path(tmp_dir) / "organism_override.yaml"
        _write_yaml(override_path, {"organism": str(organism)})
        paths.append(str(override_path))
    return paths


def _load_merged_config(base_path, override_paths) -> dict:
    cfg = _load_yaml_mapping(base_path)
    for raw in override_paths or []:
        op = Path(raw)
        if not op.is_absolute():
            op = Path.cwd() / op
        if not op.is_file():
            raise ValueError(f"override config not found: {raw}")
        cfg = _merge_config_dicts(cfg, _load_yaml_mapping(op))
    return cfg


def _project_root_for_config(config_path: Path) -> Path:
    """Mirror check_results.py root inference from a config path."""
    cfg_abs = Path(config_path).resolve()
    for candidate in (cfg_abs.parent.parent, cfg_abs.parent):
        if (candidate / "workflow" / "organisms.yaml").is_file() or (
            candidate / "config" / "organisms.yaml"
        ).is_file():
            return candidate
    if cfg_abs.parent.name == "config":
        return cfg_abs.parent.parent
    return cfg_abs.parent


def _resolve_results_dir_from_config(config_path: Path, cfg: dict) -> Path:
    rdir = Path(str(cfg.get("results_dir", "results") or "results"))
    if rdir.is_absolute():
        return rdir
    cfg_abs = Path(config_path).resolve()
    candidates = []
    if cfg_abs.parent.name == "config":
        candidates.append(cfg_abs.parent.parent / rdir)
    candidates.append(cfg_abs.parent / rdir)
    candidates.append(Path.cwd() / rdir)
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def _read_json_dict(path: Path) -> dict:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ValueError(f"cannot read JSON {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a JSON object")
    return data


def _json_print(payload) -> None:
    print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))


# ---------------------------------------------------------------------------
# validate (bin/check_config.py wrapper)
# ---------------------------------------------------------------------------
def cmd_validate(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans validate",
        description=(
            "Validate a RTrans config.yaml (schema, models/samples, Excel/YAML/TSV "
            "consistency) by wrapping bin/check_config.py."
        ),
    )
    ap.add_argument("config", nargs="?", default=None, metavar="CONFIG",
                    help="Config YAML to validate (default: repository config/config.yaml)")
    ap.add_argument("--config", dest="config_opt", default=None, metavar="FILE",
                    help="Config YAML to validate (synonym for positional CONFIG)")
    ap.add_argument("--configfile", action="append", default=[], metavar="FILE",
                    help=_COMMON_CONFIGFILE_HELP)
    ap.add_argument("--organism", default=None, metavar="PROFILE",
                    help=_COMMON_ORGANISM_HELP)
    ap.add_argument("--json", action="store_true",
                    help="Forward to check_config.py --json (JSON validation report)")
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
            overrides = _override_paths_with_organism(
                args.configfile, args.organism, Path(td)
            )
            cmd = [sys.executable, str(CHECK_CONFIG)]
            if config:
                cmd.append(str(config))
            for path in overrides:
                cmd.extend(["--configfile", path])
            if args.json:
                cmd.append("--json")
            # Streams are inherited so check_config output and exit code are preserved.
            return subprocess.run(cmd).returncode
    except Exception as exc:
        return _emit_error(str(exc), command="validate", as_json=args.json)


# ---------------------------------------------------------------------------
# plan (workflow/scripts/analysis_plan.py wrapper)
# ---------------------------------------------------------------------------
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
    ap.add_argument("--root", default=None, metavar="DIR",
                    help="Project root for organism profiles/config resolution (default: repo root)")
    ap.add_argument("--config", default=None, metavar="FILE", help=_COMMON_CONFIG_HELP)
    ap.add_argument("--configfile", action="append", default=[], metavar="FILE",
                    help=_COMMON_CONFIGFILE_HELP)
    ap.add_argument("--organism", default=None, metavar="PROFILE",
                    help=_COMMON_ORGANISM_HELP)
    ap.add_argument("--out", default=None, metavar="PATH",
                    help="Output JSON path (default: <root>/<results_dir>/analysis_plan.json; "
                         "'-' writes the plan JSON to stdout without writing a file)")
    ap.add_argument("--stdout", action="store_true",
                    help="Print the plan JSON to stdout without writing a persistent plan file")
    ap.add_argument("--json", action="store_true",
                    help="Print the plan JSON to stdout (plan is still written unless --stdout)")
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
            override_paths = _override_paths_with_organism(
                args.configfile, args.organism, tmp
            )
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


# ---------------------------------------------------------------------------
# run (snakemake wrapper)
# ---------------------------------------------------------------------------
def _split_passthrough(raw: list[str]) -> tuple[list[str], list[str]]:
    if "--" in raw:
        idx = raw.index("--")
        return raw[:idx], raw[idx + 1:]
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
    argv.extend(str(x) for x in targets)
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
        if p.is_file():
            return str(p)
        raise FileNotFoundError(f"snakemake executable not found: {requested}")
    found = shutil.which(requested)
    if found:
        return found
    raise FileNotFoundError(
        f"snakemake executable not found: {requested!r}. Install Snakemake and add it "
        "to PATH, pass --snakemake-executable /path/to/snakemake, or set RTRANS_SNAKEMAKE."
    )


def cmd_run(argv) -> int:
    raw = list(argv)
    before, passthrough = _split_passthrough(raw)
    before = _normalize_snakemake_arg_tokens(before)
    ap = _ArgumentParser(
        prog="rtrans run",
        description=(
            "Run Snakemake for RTrans with safe (list-based, no shell) option "
            "pass-through. Known wrapper options are translated; use --snakemake-arg "
            "TOKEN (repeatable) or trailing arguments after '--' for arbitrary "
            "Snakemake options. Positional arguments are Snakemake targets (e.g. all)."
        ),
        epilog=(
            "Examples:\n"
            "  rtrans run --dry-run --cores 1\n"
            "  rtrans run --cores 4 --configfile override.yaml all\n"
            "  rtrans run -n --cores 1 -- --keep-going\n"
            "  rtrans run --snakemake-arg=--keep-going --cores 2 modern_de_all\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("targets", nargs="*", metavar="TARGET",
                    help="Snakemake targets/rules passed after wrapper options")
    ap.add_argument("--config", default=None, metavar="FILE",
                    help="Additional configfile passed to Snakemake as --configfile "
                         "(Snakemake always starts from config/config.yaml)")
    ap.add_argument("--configfile", action="append", default=[], metavar="FILE",
                    help=_COMMON_CONFIGFILE_HELP)
    ap.add_argument("--organism", default=None, metavar="PROFILE",
                    help=_COMMON_ORGANISM_HELP + " (temporary --configfile, removed after run)")
    ap.add_argument("--profile", default=None, metavar="PROFILE",
                    help="Snakemake profile directory/name forwarded as --profile")
    ap.add_argument("--cores", type=int, default=None, metavar="N",
                    help="Number of cores forwarded as --cores N")
    ap.add_argument("--dry-run", "-n", action="store_true",
                    help="Forward --dry-run (DAG preview, no jobs executed)")
    ap.add_argument("--snakemake-arg", action="append", default=[], metavar="ARG",
                    help="Pass one raw token to Snakemake (repeatable; value may start with '-')")
    ap.add_argument("--snakemake-executable", default=None, metavar="PATH",
                    help="Snakemake executable (default: RTRANS_SNAKEMAKE env or 'snakemake' on PATH)")
    args = ap.parse_args(before)

    try:
        for label, raw_path in [("config", args.config)] + [
            ("configfile", p) for p in args.configfile
        ]:
            if raw_path is None:
                continue
            path = Path(raw_path)
            if not path.is_absolute():
                path = Path.cwd() / path
            if not path.is_file():
                raise ValueError(f"{label} not found: {raw_path}")
        with tempfile.TemporaryDirectory(prefix="rtrans-run-") as td:
            organism_file = None
            if args.organism:
                organism_file = str(
                    _write_yaml(
                        Path(td) / "organism_override.yaml",
                        {"organism": str(args.organism)},
                    )
                )
            try:
                executable = _resolve_snakemake_executable(args.snakemake_executable)
            except FileNotFoundError as exc:
                sys.stderr.write(f"rtrans run: error: {exc}\n")
                return EXIT_NOT_FOUND
            command = _snakemake_argv(
                executable,
                config=args.config,
                configfiles=args.configfile,
                organism_file=organism_file,
                profile=args.profile,
                cores=args.cores,
                dry_run=args.dry_run,
                snakemake_args=args.snakemake_arg,
                targets=args.targets,
                passthrough=passthrough,
            )
            try:
                return subprocess.run(command).returncode
            except OSError as exc:
                sys.stderr.write(
                    f"rtrans run: error: cannot execute snakemake ({executable}): {exc}\n"
                )
                return EXIT_ERROR
    except Exception as exc:
        return _emit_error(str(exc), command="run")


# ---------------------------------------------------------------------------
# cache (read-only resources/cache/counts inspection; prune is issue #35)
# ---------------------------------------------------------------------------
def _path_bytes(path: Path) -> int:
    try:
        if path.is_file():
            return path.stat().st_size
        if not path.is_dir():
            return 0
        total = 0
        for child in path.rglob("*"):
            if child.is_file():
                try:
                    total += child.stat().st_size
                except OSError:
                    pass
        return total
    except OSError:
        return 0


def _hash_file(path: Path, algorithm: str) -> str:
    import hashlib

    digest = hashlib.new(algorithm)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _counts_cache_dir(root: Path, override=None) -> Path:
    if override:
        return Path(override)
    env_dir = os.environ.get("RTRANS_COUNTS_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(root) / "resources" / "cache" / "counts"


def _cache_manifest_summary(manifest: dict) -> dict:
    fingerprint = manifest.get("fingerprint")
    if not isinstance(fingerprint, dict):
        fingerprint = {}
    counts_config = fingerprint.get("counts_config")
    if not isinstance(counts_config, dict):
        counts_config = None
    samples = manifest.get("samples")
    sample_list = [str(s) for s in samples] if isinstance(samples, list) else None
    return {
        "schema_version": manifest.get("schema_version"),
        "kind": manifest.get("kind"),
        "created": manifest.get("created"),
        "hash_algorithm": manifest.get("hash_algorithm"),
        "reader_version": manifest.get("reader_version"),
        "n_samples": manifest.get("n_samples"),
        "n_genes": manifest.get("n_genes"),
        "samples": sample_list,
        "matrix_file": manifest.get("matrix_file"),
        "matrix_sha256": manifest.get("matrix_sha256"),
        "fractional_policy": manifest.get("fractional_policy"),
        "input_files": manifest.get("input_files"),
        "input_bytes": manifest.get("input_bytes"),
        "counts_config": counts_config,
    }


def _cache_entry_info(entry_path: Path, root: Path, *, verify_checksum: bool = False) -> dict:
    name = entry_path.name
    hidden = name.startswith(".")
    info = {
        "cache_key": name,
        "name": name,
        "path": display_path(entry_path, root) or str(entry_path),
        "hidden": hidden,
        "is_dir": entry_path.is_dir(),
        "bytes": _path_bytes(entry_path),
        "status": "unexpected_file",
        "error": None,
        "manifest": None,
        "matrix": None,
        "checksum_checked": False,
    }
    if not entry_path.is_dir():
        info["error"] = "cache entry is not a directory"
        return info
    if hidden:
        info["status"] = "hidden"
        info["error"] = (
            "hidden entry (temporary/quarantined directory); not treated as a cache hit"
        )
    manifest_path = entry_path / "manifest.json"
    if not manifest_path.is_file():
        if not hidden:
            info["status"] = "incomplete"
            info["error"] = "manifest.json is missing"
        return info
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        if not hidden:
            info["status"] = "invalid"
            info["error"] = f"cannot parse manifest.json: {exc}"
        return info
    if not isinstance(manifest, dict):
        if not hidden:
            info["status"] = "invalid"
            info["error"] = "manifest.json must be a JSON object"
        return info

    info["manifest"] = _cache_manifest_summary(manifest)
    problems = []
    if manifest.get("cache_key") != name:
        problems.append("cache_key does not match directory name")
    if manifest.get("kind") not in (None, "rtrans_counts_cache"):
        problems.append("unexpected manifest kind")
    if manifest.get("schema_version") != 1:
        problems.append("unsupported schema_version")
    if manifest.get("matrix_file") != "matrix.rds":
        problems.append("matrix_file is not matrix.rds")
    matrix_path = entry_path / "matrix.rds"
    matrix_exists = matrix_path.is_file()
    matrix_info = {
        "file": "matrix.rds",
        "exists": matrix_exists,
        "bytes": matrix_path.stat().st_size if matrix_exists else None,
        "algorithm": manifest.get("hash_algorithm"),
        "recorded_checksum": manifest.get("matrix_sha256"),
        "actual_checksum": None,
        "checksum_matches_manifest": None,
    }
    info["matrix"] = matrix_info
    if not matrix_exists:
        problems.append("matrix.rds is missing")
    if verify_checksum and matrix_exists:
        algo = manifest.get("hash_algorithm")
        info["checksum_checked"] = True
        if algo not in ("sha256", "md5"):
            problems.append(f"unsupported hash_algorithm: {algo!r}")
        else:
            actual = _hash_file(matrix_path, algo)
            matches = actual == manifest.get("matrix_sha256")
            matrix_info["actual_checksum"] = actual
            matrix_info["checksum_matches_manifest"] = matches
            if not matches:
                problems.append("matrix checksum does not match manifest")
    if problems:
        if hidden:
            info["error"] = f"{info['error']}; {'; '.join(problems)}"
        else:
            info["status"] = "invalid"
            info["error"] = "; ".join(problems)
    elif not hidden:
        info["status"] = "ok"
    return info


def _scan_cache(cache_dir: Path, root: Path, *, verify_checksum: bool = False) -> dict:
    exists = cache_dir.is_dir()
    entries = []
    error = None
    if exists:
        try:
            children = sorted(cache_dir.iterdir(), key=lambda p: p.name)
        except OSError as exc:
            children = []
            error = f"cannot list cache directory: {exc}"
        entries = [
            _cache_entry_info(child, root, verify_checksum=verify_checksum)
            for child in children
        ]
    totals = {
        "entries": len(entries),
        "valid_entries": sum(1 for e in entries if e["status"] == "ok"),
        "invalid_entries": sum(
            1 for e in entries if e["status"] in ("invalid", "incomplete", "unexpected_file")
        ),
        "hidden_entries": sum(1 for e in entries if e["hidden"]),
        "bytes": sum(int(e.get("bytes") or 0) for e in entries),
    }
    return {
        "cache_dir": str(cache_dir),
        "cache_dir_display": display_path(cache_dir, root) or str(cache_dir),
        "exists": exists,
        "read_only": True,
        "error": error,
        "entries": entries,
        "totals": totals,
    }


def _cache_output_payload(command: str, root: Path, scan: dict) -> dict:
    return {
        "ok": scan.get("error") is None,
        "command": command,
        "root": str(root),
        "cache_dir": scan["cache_dir"],
        "cache_dir_display": scan["cache_dir_display"],
        "exists": scan["exists"],
        "read_only": True,
        "totals": scan["totals"],
        "entries": scan["entries"],
        "error": scan.get("error"),
        "note": (
            "Read-only inspection. Prune/TTL/LRU are intentionally not implemented "
            "here (tracked separately in issue #35)."
        ),
    }


def _print_cache_list(payload: dict) -> None:
    state = "found" if payload["exists"] else "not found"
    print(f"Counts cache: {payload['cache_dir']} ({state})")
    totals = payload["totals"]
    print(
        f"Entries: {totals['entries']} (ok {totals['valid_entries']}, "
        f"invalid/incomplete {totals['invalid_entries']}, hidden {totals['hidden_entries']}); "
        f"bytes={totals['bytes']}"
    )
    if payload.get("error"):
        print(f"error: {payload['error']}", file=sys.stderr)
    entries = payload["entries"]
    if entries:
        width = max([len("cache_key")] + [len(e["cache_key"]) for e in entries])
        print(
            f"{'cache_key':<{width}}  {'status':<13} {'samples':>7} {'genes':>7} "
            f"{'bytes':>10}  created"
        )
        for entry in entries:
            manifest = entry.get("manifest") or {}
            n_samples = manifest.get("n_samples")
            n_genes = manifest.get("n_genes")
            print(
                f"{entry['cache_key']:<{width}}  {entry['status']:<13} "
                f"{str(n_samples if n_samples is not None else '-'):>7} "
                f"{str(n_genes if n_genes is not None else '-'):>7} "
                f"{entry['bytes']:>10}  {manifest.get('created') or '-'}"
            )
    print(
        "Read-only: list shows manifest metadata without hashing matrix.rds; "
        "use 'rtrans cache info CACHE_KEY' to verify matrix checksum. "
        "Prune/TTL/LRU are not implemented (issue #35)."
    )


def _cmd_cache_list(args) -> int:
    root = Path(args.root).resolve() if args.root else _REPO_ROOT
    cache_dir = _counts_cache_dir(root, args.cache_dir)
    scan = _scan_cache(cache_dir, root, verify_checksum=False)
    payload = _cache_output_payload("cache list", root, scan)
    if args.json:
        _json_print(payload)
    else:
        _print_cache_list(payload)
    return EXIT_OK if payload["ok"] else EXIT_ERROR


def _print_cache_info(payload: dict) -> None:
    entry = payload["entry"]
    print(f"Cache key: {entry['cache_key']}")
    print(f"Path: {entry['path']}")
    print(f"Status: {entry['status']}")
    if entry.get("error"):
        print(f"Reason: {entry['error']}")
    print(f"Bytes: {entry['bytes']}")
    manifest = entry.get("manifest")
    if manifest:
        print(f"Schema: v{manifest.get('schema_version')} ({manifest.get('kind')})")
        print(f"Created: {manifest.get('created')}")
        print(f"Hash algorithm: {manifest.get('hash_algorithm')}")
        print(f"Reader version: {manifest.get('reader_version')}")
        print(f"Dimensions: {manifest.get('n_samples')} samples x {manifest.get('n_genes')} genes")
        if manifest.get("counts_config"):
            print(f"Counts config: {manifest['counts_config']}")
        print(f"Fractional policy: {manifest.get('fractional_policy')}")
        print(f"Input files: {manifest.get('input_files')} ({manifest.get('input_bytes')} bytes)")
        samples = manifest.get("samples")
        if samples:
            print(f"Samples: {', '.join(samples)}")
    matrix = entry.get("matrix")
    if matrix:
        print(
            f"Matrix: {matrix['file']} exists={matrix['exists']} bytes={matrix.get('bytes')}"
        )
        if entry.get("checksum_checked"):
            print(
                f"Checksum ({matrix.get('algorithm')}): "
                f"matches_manifest={matrix.get('checksum_matches_manifest')}"
            )
    print("Read-only inspection; prune/TTL/LRU are not implemented (issue #35).")


def _cmd_cache_info(args) -> int:
    root = Path(args.root).resolve() if args.root else _REPO_ROOT
    cache_dir = _counts_cache_dir(root, args.cache_dir)
    key = str(args.key)
    if (
        not key
        or key in (".", "..")
        or "/" in key
        or "\\" in key
        or Path(key).name != key
    ):
        return _emit_error(
            f"invalid cache key (expected a single directory name): {key!r}",
            command="cache info",
            as_json=args.json,
        )
    if not cache_dir.is_dir():
        return _emit_error(
            f"cache directory not found: {cache_dir}",
            command="cache info",
            as_json=args.json,
        )
    entry_path = cache_dir / key
    if not entry_path.exists():
        return _emit_error(
            f"cache entry not found: {key} in {cache_dir}",
            command="cache info",
            as_json=args.json,
        )
    info = _cache_entry_info(entry_path, root, verify_checksum=True)
    payload = {
        "ok": True,
        "command": "cache info",
        "root": str(root),
        "cache_dir": str(cache_dir),
        "entry": info,
        "read_only": True,
        "note": (
            "Read-only inspection. Prune/TTL/LRU are intentionally not implemented "
            "here (tracked separately in issue #35)."
        ),
    }
    if args.json:
        _json_print(payload)
    else:
        _print_cache_info(payload)
    return EXIT_OK


def _add_cache_common_arguments(ap) -> None:
    ap.add_argument("--root", default=None, metavar="DIR",
                    help="Project root for default cache dir "
                         "(default: repository root; cache at resources/cache/counts)")
    ap.add_argument("--cache-dir", default=None, metavar="DIR",
                    help="Explicit counts cache directory (overrides RTRANS_COUNTS_CACHE_DIR)")
    ap.add_argument("--json", action="store_true", help="Print machine-readable JSON")


def _build_cache_parser() -> _ArgumentParser:
    ap = _ArgumentParser(
        prog="rtrans cache",
        description=(
            "Read-only inspection of the validated raw-counts cache "
            "(resources/cache/counts). Actions: list, info. "
            "Prune/TTL/LRU are out of scope here (issue #35)."
        ),
    )
    sub = ap.add_subparsers(dest="action", metavar="ACTION")
    p_list = sub.add_parser(
        "list",
        help="List cache entries with manifest metadata (read-only)",
        description="List cache entries under the counts cache directory (read-only).",
    )
    _add_cache_common_arguments(p_list)
    p_list.set_defaults(handler=_cmd_cache_list)
    p_info = sub.add_parser(
        "info",
        help="Show one cache entry with checksum verification (read-only)",
        description=(
            "Show metadata for one cache entry and verify the recorded matrix "
            "checksum against matrix.rds (read-only)."
        ),
    )
    _add_cache_common_arguments(p_info)
    p_info.add_argument("key", metavar="CACHE_KEY",
                        help="Cache entry key (directory name under the counts cache)")
    p_info.set_defaults(handler=_cmd_cache_info)
    # Extension point: future maintenance actions (e.g. prune in issue #35)
    # register as additional subparsers here; list/info stay read-only.
    return ap


def cmd_cache(argv) -> int:
    parser = _build_cache_parser()
    args = parser.parse_args(argv)
    handler = getattr(args, "handler", None)
    if handler is None:
        parser.print_help(sys.stderr)
        return EXIT_ERROR
    return handler(args)


# ---------------------------------------------------------------------------
# status (read-only results/plan/run/counts summary)
# ---------------------------------------------------------------------------
def _organism_summary(organism) -> dict:
    if not isinstance(organism, dict):
        return {
            "profile_key": None,
            "code": None,
            "name": None,
            "legacy": None,
            "unresolved": False,
        }
    return {
        "profile_key": organism.get("profile_key"),
        "code": organism.get("code"),
        "name": organism.get("name"),
        "legacy": organism.get("legacy"),
        "unresolved": bool(organism.get("unresolved", False)),
    }


def _output_progress(plan: dict, results: Path) -> dict:
    eo = plan.get("expected_outputs")
    if not isinstance(eo, dict):
        eo = {}

    def model_entries():
        mm = eo.get("model_manifests")
        if not isinstance(mm, dict):
            return []
        out = []
        for slug, steps in mm.items():
            if not isinstance(steps, dict):
                continue
            for step, rel in steps.items():
                if isinstance(rel, str):
                    out.append((f"{slug}/{step}", rel))
        return out

    def labeled_entries(key):
        items = eo.get(key)
        if not isinstance(items, list):
            return []
        out = []
        for item in items:
            if isinstance(item, dict) and isinstance(item.get("path"), str):
                label = str(item.get("label") or item.get("step") or item.get("path"))
                out.append((label, item["path"]))
        return out

    def summarize(entries):
        missing = []
        for _label, rel in entries:
            candidate = Path(rel)
            if not candidate.is_absolute():
                candidate = results / rel
            if not candidate.is_file():
                missing.append(rel)
        return {
            "expected": len(entries),
            "present": len(entries) - len(missing),
            "missing": missing,
        }

    return {
        "model_manifests": summarize(model_entries()),
        "top_manifests": summarize(labeled_entries("top_manifests")),
        "reports": summarize(labeled_entries("reports")),
    }


def _counts_summary(plan, cfg, root: Path, cache_dir_override=None) -> dict:
    counts_cfg = {}
    resolved_inputs = []
    if isinstance(plan, dict):
        inputs = plan.get("inputs")
        if isinstance(inputs, dict) and isinstance(inputs.get("counts"), dict):
            counts = inputs["counts"]
            counts_cfg = {
                key: counts.get(key)
                for key in (
                    "dir",
                    "suffix",
                    "table",
                    "fractional_policy",
                    "cache",
                    "merge_samples_separator",
                )
                if key in counts
            }
            resolved = counts.get("resolved_inputs")
            if isinstance(resolved, list):
                resolved_inputs = [str(x) for x in resolved]
    if not counts_cfg and isinstance(cfg, dict) and isinstance(cfg.get("counts"), dict):
        counts = cfg["counts"]
        counts_cfg = {
            key: counts.get(key)
            for key in ("dir", "suffix", "table", "fractional_policy", "cache")
            if key in counts
        }
    if not resolved_inputs and counts_cfg:
        table = counts_cfg.get("table")
        if table:
            resolved_inputs = [str(table)]
        else:
            cdir = str(counts_cfg.get("dir", "counts_data") or "counts_data")
            cdir = cdir.replace("\\", "/").rstrip("/")
            suffix = counts_cfg.get("suffix")
            suffix = ".txt" if suffix is None else str(suffix)
            resolved_inputs = [f"{cdir}/*{suffix}"]

    input_report = []
    found = 0
    for pattern in resolved_inputs:
        p = Path(pattern)
        if not p.is_absolute():
            p = root / p
        text = str(p)
        if any(ch in text for ch in "*?["):
            matches = (
                sorted(q for q in p.parent.glob(p.name) if q.is_file())
                if p.parent.is_dir()
                else []
            )
            input_report.append({"pattern": pattern, "kind": "glob", "found": len(matches)})
            found += len(matches)
        else:
            present = p.is_file()
            input_report.append(
                {"pattern": pattern, "kind": "file", "found": 1 if present else 0}
            )
            found += 1 if present else 0

    cache_dir = _counts_cache_dir(root, cache_dir_override)
    scan = _scan_cache(cache_dir, root, verify_checksum=False)
    cache_summary = {
        "cache_dir": str(cache_dir),
        "cache_dir_display": scan["cache_dir_display"],
        "exists": scan["exists"],
        **scan["totals"],
    }
    return {
        "config": counts_cfg,
        "resolved_inputs": resolved_inputs,
        "inputs": input_report,
        "input_files_found": found,
        "cache": cache_summary,
    }


def _manifest_summary(payload: dict, path: Path) -> dict:
    artifacts = payload.get("artifacts") if isinstance(payload.get("artifacts"), dict) else {}
    files = artifacts.get("files") if isinstance(artifacts.get("files"), list) else []
    git = payload.get("git") if isinstance(payload.get("git"), dict) else {}
    analysis_plan = (
        payload.get("analysis_plan") if isinstance(payload.get("analysis_plan"), dict) else {}
    )
    warning_count = payload.get("warning_count")
    if not isinstance(warning_count, int):
        warnings = payload.get("warnings")
        warning_count = len(warnings) if isinstance(warnings, list) else 0
    fallback_count = payload.get("fallback_count")
    if not isinstance(fallback_count, int):
        fallbacks = payload.get("fallbacks")
        fallback_count = len(fallbacks) if isinstance(fallbacks, list) else 0
    return {
        "path": str(path),
        "run_id": payload.get("run_id"),
        "status": payload.get("status"),
        "mode": payload.get("mode"),
        "initial_mode": payload.get("initial_mode"),
        "parent_run_id": payload.get("parent_run_id"),
        "created_at": payload.get("created_at"),
        "updated_at": payload.get("updated_at"),
        "completed_at": payload.get("completed_at"),
        "artifact_count": len(files) if isinstance(files, list) else artifacts.get("count"),
        "warning_count": warning_count,
        "fallback_count": fallback_count,
        "experiment_fingerprint": payload.get("experiment_fingerprint"),
        "git": {
            "sha": git.get("sha"),
            "branch": git.get("branch"),
            "dirty": git.get("dirty"),
        },
        "analysis_plan": {
            "sha256": analysis_plan.get("sha256"),
            "schema_version": analysis_plan.get("schema_version"),
        },
    }


def _read_run_status(results: Path) -> dict:
    from run_manifest import validate_run_manifest

    warnings = []
    errors = []
    canonical_path = results / RUN_MANIFEST_FILENAME
    canonical = {"present": canonical_path.is_file(), "path": str(canonical_path), "error": None}
    if canonical["present"]:
        try:
            payload = _read_json_dict(canonical_path)
            validate_run_manifest(payload)
            canonical.update(_manifest_summary(payload, canonical_path))
        except Exception as exc:
            canonical["error"] = str(exc)
            errors.append(f"run_manifest.json: {exc}")

    runs_dir = results / RUNS_DIRNAME
    active_path = runs_dir / ACTIVE_RUN_FILENAME
    active = {"present": active_path.is_file(), "path": str(active_path), "error": None}
    if active["present"]:
        try:
            payload = _read_json_dict(active_path)
            for key in (
                "run_id",
                "status",
                "mode",
                "parent_run_id",
                "created_at",
                "updated_at",
                "completed_at",
                "artifact_count",
                "warning_count",
                "fallback_count",
                "manifest",
                "archive_dir",
                "reason",
                "superseded_by",
            ):
                active[key] = payload.get(key)
            run_id = payload.get("run_id")
            active["archived_manifest_present"] = bool(
                isinstance(run_id, str)
                and run_id
                and (runs_dir / run_id / RUN_MANIFEST_FILENAME).is_file()
            )
        except Exception as exc:
            active["error"] = str(exc)
            errors.append(f"active_run.json: {exc}")

    index_path = runs_dir / RUN_INDEX_FILENAME
    archived = {
        "present": index_path.is_file(),
        "path": str(index_path),
        "count": 0,
        "recent": [],
        "error": None,
    }
    if index_path.is_file():
        try:
            payload = _read_json_dict(index_path)
            runs = payload.get("runs")
            if not isinstance(runs, list):
                raise ValueError("`runs` must be a list")
            records = [r for r in runs if isinstance(r, dict)]
            archived["count"] = len(records)
            for record in records[-5:][::-1]:
                archived["recent"].append(
                    {
                        key: record.get(key)
                        for key in (
                            "run_id",
                            "status",
                            "mode",
                            "parent_run_id",
                            "created_at",
                            "completed_at",
                            "artifact_count",
                            "warning_count",
                            "fallback_count",
                            "superseded_by",
                        )
                    }
                )
        except Exception as exc:
            archived["error"] = str(exc)
            errors.append(f"runs/index.json: {exc}")

    return {
        "canonical_manifest": canonical,
        "active_run": active,
        "archived_runs": archived,
        "warnings": warnings,
        "errors": errors,
    }


def _select_status_config(args):
    if args.config:
        return Path(args.config)
    cwd_cfg = Path.cwd() / "config" / "config.yaml"
    if cwd_cfg.is_file():
        return cwd_cfg
    if args.results is None or args.configfile or args.organism:
        repo_cfg = _REPO_ROOT / "config" / "config.yaml"
        if repo_cfg.is_file():
            return repo_cfg
    return None


def _print_status(payload: dict) -> None:
    state = "found" if payload["results_exists"] else "not found"
    print(f"Results: {payload['results_dir']} ({state})")
    if payload["config"]["path"]:
        config_state = "found" if payload["config"]["present"] else "not found"
        print(f"Config: {payload['config']['path']} ({config_state})")
    plan = payload["plan"]
    if plan.get("present"):
        org = plan.get("organism") or {}
        skip_reasons = plan.get("skip_reasons") or {}
        enabled = plan.get("enabled_steps") or []
        print(
            f"Analysis plan: {plan['path']} (schema v{plan.get('schema_version')}, "
            f"{len(enabled)} enabled steps, {len(skip_reasons)} skipped)"
        )
        print(
            f"Organism: {org.get('profile_key')} ({org.get('code')}), "
            f"legacy={org.get('legacy')}"
        )
        slugs = plan.get("model_slugs") or []
        print(f"Models: {', '.join(slugs) if slugs else '(none)'}")
    else:
        message = f"Analysis plan: not found ({plan['path']})"
        if plan.get("error"):
            message += f" [error: {plan['error']}]"
        print(message)

    counts = payload.get("counts") or {}
    counts_cfg = counts.get("config") or {}
    print(
        "Counts: dir={!r}, suffix={!r}, table={!r}, cache={!r}; input files found: {}".format(
            counts_cfg.get("dir"),
            counts_cfg.get("suffix"),
            counts_cfg.get("table"),
            counts_cfg.get("cache"),
            counts.get("input_files_found", 0),
        )
    )
    cache = counts.get("cache") or {}
    print(
        f"Counts cache: {cache.get('cache_dir')} entries={cache.get('entries', 0)} "
        f"(ok {cache.get('valid_entries', 0)}, invalid/incomplete "
        f"{cache.get('invalid_entries', 0)}, hidden {cache.get('hidden_entries', 0)}), "
        f"bytes={cache.get('bytes', 0)}"
    )
    outputs = payload.get("outputs")
    if isinstance(outputs, dict):
        def _fmt(key):
            item = outputs.get(key) or {}
            return f"{item.get('present', 0)}/{item.get('expected', 0)}"

        print(
            "Expected outputs present: model_manifests={}, top_manifests={}, reports={}".format(
                _fmt("model_manifests"), _fmt("top_manifests"), _fmt("reports")
            )
        )

    run = payload.get("run") or {}
    canonical = run.get("canonical_manifest") or {}
    if canonical.get("present") and not canonical.get("error"):
        print(
            f"Run manifest: {canonical.get('run_id')} status={canonical.get('status')} "
            f"mode={canonical.get('mode')} artifacts={canonical.get('artifact_count')} "
            f"warnings={canonical.get('warning_count')} fallbacks={canonical.get('fallback_count')}"
        )
    elif canonical.get("error"):
        print(f"Run manifest: ERROR {canonical['error']}")
    else:
        print(f"Run manifest: not found ({canonical.get('path')})")

    active = run.get("active_run") or {}
    if active.get("present") and not active.get("error"):
        print(
            f"Active run: {active.get('run_id')} status={active.get('status')} "
            f"mode={active.get('mode')} "
            f"archived_manifest={active.get('archived_manifest_present')}"
        )
    elif active.get("error"):
        print(f"Active run: ERROR {active['error']}")

    archived = run.get("archived_runs") or {}
    if archived.get("present") and not archived.get("error"):
        latest = ""
        recent = archived.get("recent") or []
        if recent:
            latest = f" (latest: {recent[0].get('run_id')} {recent[0].get('status')})"
        print(f"Archived runs: {archived.get('count', 0)}{latest}")
    elif archived.get("error"):
        print(f"Archived runs: ERROR {archived['error']}")

    for warning in payload.get("warnings") or []:
        sys.stderr.write(f"warning: {warning}\n")
    for error in payload.get("errors") or []:
        sys.stderr.write(f"error: {error}\n")


def cmd_status(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans status",
        description=(
            "Show a read-only summary of a results directory: analysis_plan.json, "
            "counts inputs + counts cache, run_manifest.json and archived/active runs."
        ),
    )
    ap.add_argument("--results", default=None, metavar="DIR",
                    help="Results directory (default: results_dir from config, else ./results)")
    ap.add_argument("--config", default=None, metavar="FILE",
                    help="Base config YAML used to resolve results_dir/counts when --results is omitted")
    ap.add_argument("--configfile", action="append", default=[], metavar="FILE",
                    help=_COMMON_CONFIGFILE_HELP)
    ap.add_argument("--organism", default=None, metavar="PROFILE",
                    help=_COMMON_ORGANISM_HELP)
    ap.add_argument("--root", default=None, metavar="DIR",
                    help="Project root for relative counts paths (default: inferred from config/results)")
    ap.add_argument("--cache-dir", default=None, metavar="DIR",
                    help="Explicit counts cache directory (overrides RTRANS_COUNTS_CACHE_DIR)")
    ap.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    args = ap.parse_args(argv)
    try:
        config_path = _select_status_config(args)
        cfg = None
        if config_path is not None:
            if not config_path.is_file():
                raise FileNotFoundError(f"config not found: {config_path}")
            with tempfile.TemporaryDirectory(prefix="rtrans-status-") as td:
                override_paths = _override_paths_with_organism(
                    args.configfile, args.organism, Path(td)
                )
                cfg = _load_merged_config(config_path, override_paths)
        elif args.configfile or args.organism:
            raise ValueError("--configfile/--organism require --config")

        if args.results:
            results = Path(args.results)
        elif cfg is not None and config_path is not None:
            results = _resolve_results_dir_from_config(config_path, cfg)
        else:
            results = Path("results")

        if args.root:
            root = Path(args.root).resolve()
        elif config_path is not None:
            root = _project_root_for_config(config_path)
        else:
            root = results.resolve().parent

        warnings = []
        errors = []
        results_exists = results.is_dir()
        if not results_exists:
            warnings.append(f"results directory not found: {results}")

        plan_path = results / PLAN_FILENAME
        plan_summary = {"present": False, "path": str(plan_path), "error": None}
        plan = None
        if plan_path.is_file():
            try:
                from analysis_plan import validate_analysis_plan

                payload = _read_json_dict(plan_path)
                validate_analysis_plan(payload)
                plan = payload
                plan_summary.update(
                    {
                        "present": True,
                        "schema_version": payload.get("schema_version"),
                        "species": payload.get("species"),
                        "results_dir": payload.get("results_dir"),
                        "organism": _organism_summary(payload.get("organism")),
                        "models": payload.get("models") or [],
                        "model_slugs": payload.get("model_slugs") or [],
                        "enabled_steps": payload.get("enabled_steps") or [],
                        "skip_reasons": payload.get("skip_reasons") or {},
                    }
                )
            except Exception as exc:
                plan_summary["error"] = str(exc)
                errors.append(f"analysis_plan.json: {exc}")
        elif results_exists:
            warnings.append(f"analysis plan not found: {plan_path}")

        counts = _counts_summary(plan, cfg, root, args.cache_dir)
        outputs = _output_progress(plan, results) if plan is not None else None
        run = _read_run_status(results)
        errors.extend(run["errors"])
        if (
            results_exists
            and not run["canonical_manifest"]["present"]
            and not run["active_run"]["present"]
            and not run["archived_runs"]["present"]
        ):
            warnings.append(
                "run manifest / archived runs not found "
                "(steps.run_manifest may be disabled or not yet run)"
            )

        payload = {
            "ok": not errors,
            "command": "status",
            "results_dir": str(results),
            "results_exists": results_exists,
            "root": str(root),
            "config": {
                "path": str(config_path) if config_path is not None else None,
                "present": bool(config_path is not None and config_path.is_file()),
            },
            "plan": plan_summary,
            "counts": counts,
            "outputs": outputs,
            "run": run,
            "warnings": warnings,
            "errors": errors,
        }
        if args.json:
            _json_print(payload)
        else:
            _print_status(payload)
        return EXIT_OK if not errors else EXIT_ERROR
    except Exception as exc:
        return _emit_error(str(exc), command="status", as_json=args.json)


# ---------------------------------------------------------------------------
# report (bin/check_results.py + bin/check_run.py wrapper)
# ---------------------------------------------------------------------------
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
    ap.add_argument("target", nargs="?", choices=("results", "run", "all"), default="results",
                    help="Which verification report to run (default: results)")
    ap.add_argument("--results", default=None, metavar="DIR",
                    help="Results directory forwarded to check_results.py / check_run.py")
    ap.add_argument("--config", default=None, metavar="FILE",
                    help="Base config for check_results.py expected manifests/reports")
    ap.add_argument("--configfile", action="append", default=[], metavar="FILE",
                    help=_COMMON_CONFIGFILE_HELP + " (requires or defaults --config)")
    ap.add_argument("--organism", default=None, metavar="PROFILE",
                    help=_COMMON_ORGANISM_HELP + " (for check_results.py expected outputs)")
    ap.add_argument("--allow-empty", action="store_true",
                    help="Forward to check_results.py --allow-empty")
    ap.add_argument("--run-manifest", default=None, metavar="PATH",
                    help="Forward to check_run.py --run-manifest")
    ap.add_argument("--run-id", default=None, metavar="RUN_ID",
                    help="Forward to check_run.py --run-id")
    ap.add_argument("--check-extras", action="store_true",
                    help="Forward to check_run.py --check-extras")
    ap.add_argument("--list-runs", action="store_true",
                    help="Forward to check_run.py --list-runs")
    ap.add_argument("--export-rocrate", default=None, metavar="OUT_DIR",
                    help="Forward to check_run.py --export-rocrate OUT_DIR")
    ap.add_argument("--rocrate-skip-artifacts", action="store_true",
                    help="Forward to check_run.py --rocrate-skip-artifacts")
    ap.add_argument("--json", action="store_true",
                    help="Print a machine-readable envelope JSON (check stdout/stderr embedded)")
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
                configfiles = _override_paths_with_organism(
                    args.configfile, args.organism, tmp
                )
                cfg = _load_merged_config(base_cfg, configfiles)

            results_dir = None
            if args.results:
                results_dir = str(Path(args.results))
            elif base_cfg is not None and cfg is not None:
                results_dir = str(_resolve_results_dir_from_config(base_cfg, cfg))

            checks = {}
            errors = []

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
                    proc = subprocess.run(cmd)
                    checks["results"] = {
                        "status": "passed" if proc.returncode == 0 else "failed",
                        "returncode": proc.returncode,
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
                        proc = subprocess.run(cmd)
                        checks["run"] = {
                            "status": "passed" if proc.returncode == 0 else "failed",
                            "returncode": proc.returncode,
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


# ---------------------------------------------------------------------------
# Top-level dispatch
# ---------------------------------------------------------------------------
def _top_parser() -> _ArgumentParser:
    ap = _ArgumentParser(
        prog="rtrans",
        description=(
            "RTrans command line utilities.\n\n"
            "Commands:\n"
            "  validate    Validate config.yaml (schema/models/samples/consistency) "
            "[bin/check_config.py].\n"
            "  plan        Build/write analysis_plan.json "
            "[workflow/scripts/analysis_plan.py].\n"
            "  run         Run Snakemake with safe pass-through options "
            "(--cores/--dry-run/--configfile/--profile/-- ...).\n"
            "  status      Read-only summary: analysis_plan.json, counts/cache, "
            "run_manifest.json, active/archived runs.\n"
            "  report      Verify results/run integrity "
            "[bin/check_results.py, bin/check_run.py].\n"
            "  cache       Read-only counts cache inspection: list, info "
            "(prune is issue #35).\n"
            "  compare     Compare two runs and explain changes in results (issue #20).\n\n"
            "Run 'rtrans COMMAND --help' for command options.\n"
            "Direct scripts (bin/check_config.py, bin/check_results.py, bin/check_run.py, "
            "workflow/scripts/analysis_plan.py, snakemake) remain unchanged and usable."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--version", action="store_true", help="Print rtrans CLI version")
    return ap


_COMMANDS = {
    "validate": cmd_validate,
    "plan": cmd_plan,
    "run": cmd_run,
    "status": cmd_status,
    "report": cmd_report,
    "cache": cmd_cache,
}


def main(argv=None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    if not raw:
        _top_parser().print_help(sys.stderr)
        return EXIT_ERROR
    if raw[0] in ("-h", "--help"):
        _top_parser().print_help(sys.stdout)
        return EXIT_OK
    if raw[0] == "--version":
        print(CLI_VERSION)
        return EXIT_OK
    if raw[0] == "compare":
        return compare_command_main(raw[1:], prog="rtrans compare")
    handler = _COMMANDS.get(raw[0])
    if handler is not None:
        return handler(raw[1:])
    expected = ", ".join(sorted([*_COMMANDS, "compare"]))
    sys.stderr.write(f"rtrans: error: unknown command {raw[0]!r}; expected one of: {expected}\n")
    _top_parser().print_help(sys.stderr)
    return EXIT_ERROR


if __name__ == "__main__":
    sys.exit(main())
