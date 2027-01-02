"""Top-level ``rtrans`` CLI parser and command dispatch."""

from __future__ import annotations

import argparse
import sys

from compare_runs import compare_command_main

from .cache import cmd_cache
from .common import CLI_VERSION, EXIT_ERROR, EXIT_OK, _ArgumentParser
from .init import cmd_init
from .doctor import cmd_doctor
from .plan import cmd_plan
from .report import cmd_report
from .run import cmd_run
from .status import cmd_status
from .validate import cmd_validate


def _top_parser() -> _ArgumentParser:
    ap = _ArgumentParser(
        prog="rtrans",
        description=(
            "RTrans command line utilities.\n\n"
            "Recommended preflight sequence: validate -> doctor -> plan -> run --dry-run.\n"
            "Golden path: init -> validate -> doctor -> plan --summary -> run --dry-run -> run.\n\n"
            "Commands:\n"
            "  init        Create a minimal RTrans project (config.yaml, samples.tsv, "
            "counts/, README.md) with shared validation.\n"
            "  validate    Validate config.yaml (schema/models/samples/counts/consistency) "
            "with actionable location/value/hint errors [bin/check_config.py].\n"
            "  doctor      Read-only preflight: environment (Python/R/Snakemake/packages), "
            "counts/sample alignment, predictors, annotation/opt-in files, writable results.\n"
            "  plan        Build/write analysis_plan.json "
            "[workflow/scripts/analysis_plan.py]; --summary for a read-only "
            "human-readable pre-run review.\n"
            "  run         Primary run entrypoint: default target 'all', --project DIR, "
            "resolved context preview, dry-run DAG validation, safe Snakemake pass-through "
            "(--cores/--dry-run/--configfile/--profile/--snakemake-arg/-- ...).\n"
            "  status      Read-only summary: analysis_plan.json, counts/cache, "
            "run_manifest.json, active/archived runs.\n"
            "  report      Verify results/run integrity "
            "[bin/check_results.py, bin/check_run.py].\n"
            "  cache       Read-only counts cache inspection: list, info "
            "(prune is issue #35).\n"
            "  compare     Compare two runs and explain changes in results (issue #20).\n\n"
            "Run 'rtrans COMMAND --help' for command options.\n"
            "Direct scripts (bin/check_config.py, bin/check_results.py, bin/check_run.py, "
            "workflow/scripts/analysis_plan.py, snakemake) remain unchanged and usable "
            "for advanced/custom use."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--version", action="store_true", help="Print rtrans CLI version")
    return ap


_COMMANDS = {
    "init": cmd_init,
    "validate": cmd_validate,
    "doctor": cmd_doctor,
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
