"""``rtrans run`` command (safe Snakemake pass-through wrapper)."""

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
    _ArgumentParser,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_ORGANISM_HELP,
    _emit_error,
    _write_yaml,
)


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
    ap.add_argument(
        "targets",
        nargs="*",
        metavar="TARGET",
        help="Snakemake targets/rules passed after wrapper options",
    )
    ap.add_argument(
        "--config",
        default=None,
        metavar="FILE",
        help="Additional configfile passed to Snakemake as --configfile "
        "(Snakemake always starts from config/config.yaml)",
    )
    ap.add_argument(
        "--configfile", action="append", default=[], metavar="FILE", help=_COMMON_CONFIGFILE_HELP
    )
    ap.add_argument(
        "--organism",
        default=None,
        metavar="PROFILE",
        help=_COMMON_ORGANISM_HELP + " (temporary --configfile, removed after run)",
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
        help="Forward --dry-run (DAG preview, no jobs executed)",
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
