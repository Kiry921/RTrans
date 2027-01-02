#!/usr/bin/env python3
"""rtrans command line entry point (``bin/rtrans.py`` / ``bin/rtrans``).

Unified CLI for RTrans workflows.  Every subcommand is a thin wrapper around
the existing scripts so direct script/Snakefile usage stays unchanged:

    rtrans init      -> workflow/scripts/rtrans_cli/init.py (issue #94)
    rtrans validate  -> bin/check_config.py
    rtrans doctor    -> read-only environment/input preflight (issue #96)
    rtrans plan      -> workflow/scripts/analysis_plan.py
    rtrans run       -> primary run entrypoint; snakemake with safe list-based
                        pass-through, default target `all`, --project DIR (issue #98)
    rtrans status    -> read-only results/plan/counts/run summary
    rtrans report    -> bin/check_results.py / bin/check_run.py
    rtrans cache     -> counts cache inspection (list/info, prune)
    rtrans compare   -> workflow/scripts/compare_runs.py (issue #20)

Recommended preflight sequence: validate -> doctor -> plan -> run --dry-run.
Golden path: init -> validate -> doctor -> plan --summary -> run --dry-run -> run.

Global conventions:
  * exit code 0 on success;
  * exit code 1 on CLI/validation/IO/underlying-check failure;
  * exit code 2 for ``compare`` when runs are incompatible (issue #20;
    ``--allow-incompatible`` returns 0) and for invalid cache prune policies;
  * exit code 127 when a required external executable (snakemake) is missing;
  * ``--json`` output (where supported) is a single JSON document on stdout.

Implementation lives in the ``workflow/scripts/rtrans_cli`` package (#57).
This file stays the executable entry point and re-exports the historical
module-level helper names for backward compatibility.
"""

from __future__ import annotations

import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent
_SCRIPTS_DIR = _REPO_ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from compare_runs import compare_command_main  # noqa: E402,F401

from rtrans_cli.cache import (  # noqa: E402,F401
    _add_cache_common_arguments,
    _build_cache_parser,
    _cache_entry_info,
    _cache_manifest_summary,
    _cmd_cache_info,
    _cmd_cache_list,
    _cmd_cache_prune,
    _counts_cache_dir,
    _print_cache_info,
    _print_cache_list,
    _print_cache_prune,
    _scan_cache,
    cmd_cache,
)
from rtrans_cli.common import (  # noqa: E402,F401
    ACTIVE_RUN_FILENAME,
    ANALYSIS_PLAN_SCRIPT,
    CHECK_CONFIG,
    CHECK_RESULTS,
    CHECK_RUN,
    CLI_VERSION,
    EXIT_ERROR,
    EXIT_INCOMPATIBLE,
    EXIT_NOT_FOUND,
    EXIT_OK,
    PLAN_FILENAME,
    RUN_INDEX_FILENAME,
    RUN_MANIFEST_FILENAME,
    RUNS_DIRNAME,
    _BIN_DIR,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_CONFIG_HELP,
    _COMMON_ORGANISM_HELP,
    _ArgumentParser,
    _SCRIPTS_DIR as _COMMON_SCRIPTS_DIR,
    _emit_error,
    _json_print,
    _load_merged_config,
    _load_yaml_mapping,
    _merge_config_dicts,
    _override_paths_with_organism,
    _project_root_for_config,
    _read_json_dict,
    _resolve_results_dir_from_config,
    _write_yaml,
    _yaml_module,
)
from rtrans_cli.dispatch import _COMMANDS, _top_parser, main  # noqa: E402,F401
from rtrans_cli.init import cmd_init  # noqa: E402,F401
from rtrans_cli.doctor import cmd_doctor, run_doctor  # noqa: E402,F401
from rtrans_cli.plan import _default_plan_path, cmd_plan  # noqa: E402,F401
from rtrans_cli.report import (  # noqa: E402,F401
    _report_results_command,
    _report_run_command,
    cmd_report,
)
from rtrans_cli.run import (  # noqa: E402,F401
    _normalize_snakemake_arg_tokens,
    _resolve_snakemake_executable,
    _snakemake_argv,
    _split_passthrough,
    cmd_run,
)
from rtrans_cli.status import (  # noqa: E402,F401
    _counts_summary,
    _manifest_summary,
    _organism_summary,
    _output_progress,
    _print_status,
    _read_run_status,
    _select_status_config,
    cmd_status,
)
from rtrans_cli.validate import cmd_validate  # noqa: E402,F401

__all__ = ["main"]

if __name__ == "__main__":
    sys.exit(main())
