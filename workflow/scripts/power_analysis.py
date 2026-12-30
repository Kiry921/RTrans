#!/usr/bin/env python3
"""Prospective power and sample-size analysis for RNA-Seq designs (issue #44).

Backward-compatible entry point / re-export shim (#57).  Implementation lives
in cohesive submodules of :mod:`power_analysis_lib`; CLI/JSON/TSV/Markdown and
manifest contracts are preserved.  ``bin/rtrans-power.py`` and
``workflow/scripts/power_analysis.py`` remain valid entry points.
"""

from __future__ import annotations

import sys
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from power_analysis_lib.constants import (  # noqa: E402,F401
    ALLOWED_PARAMETER_KEYS,
    ALTERNATIVES,
    DEFAULT_ALPHA,
    DEFAULT_ALTERNATIVE,
    DEFAULT_MAX_N,
    DEFAULT_MIN_N,
    DEFAULT_SEED,
    DEFAULT_SIMULATIONS,
    DESIGNS,
    MIN_SIMULATIONS,
    MODES,
    POWER_MANIFEST_FILENAME,
    POWER_MANIFEST_SCHEMA_VERSION,
    POWER_REPORT_FILENAME,
    POWER_RESULTS_COLUMNS,
    POWER_RESULTS_FILENAME,
    POWER_TOOL_NAME,
    POWER_TOOL_VERSION,
    TEST_DESCRIPTIONS,
)

from power_analysis_lib.models import (  # noqa: E402,F401
    PilotData,
    PowerAnalysisError,
    PowerParameters,
)

from power_analysis_lib.params import (  # noqa: E402,F401
    _as_int,
    _as_nonnegative_number,
    _as_number,
    _as_positive_number,
    _normalize_text,
    _parse_groups,
    _parse_vector,
    _pilot_input_files,
    _read_tsv_or_csv,
    _resolve_groups_and_effect,
    _table_delimiter,
    _validate_dispersion_value,
    _validate_parameter_keys,
    _validate_probability,
    estimate_baseline_mean_from_pilot,
    estimate_dispersion_from_pilot,
    load_pilot_data,
    resolve_parameters,
)

from power_analysis_lib.stats import (  # noqa: E402,F401
    _AD_A0,
    _AD_A1,
    _AD_A2,
    _AD_A3,
    _AD_A4,
    _AD_A5,
    _AD_A6,
    _AD_A7,
    _AD_FACT,
    _ONE_SQRT_2PI,
    _ad_step_f_accept,
    _betacf,
    _draw_gamma_frailty,
    _regularized_incomplete_beta,
    _residual_df,
    _t_pvalue_core,
    _wilson_interval,
    derive_rng_seed,
    draw_nb2_count,
    draw_poisson,
    run_power_analysis,
    simulate_power,
    t_pvalue,
)

from power_analysis_lib.report import (  # noqa: E402,F401
    _evaluation_rows,
    _format_float,
    _md_cell,
    _md_table,
    _paired_implied_correlation,
    _parameter_value_for_report,
    _tsv_cell,
    build_assumptions,
    build_design_details,
    build_limitations,
    build_scope,
    export_power_analysis,
    render_report,
    software_versions,
)

from power_analysis_lib.cli import (  # noqa: E402,F401
    _build_parser,
    _cli_overrides,
    _parse_cli_groups,
    _parse_cli_list_or_json,
    _parse_cli_n_grid,
    _parse_cli_pairs_or_json,
    _print_human_summary,
    _resolve_cli_inputs,
    load_config_file,
    main,
)

from rtrans_core.time import utc_now_iso  # noqa: E402,F401


__all__ = [
    "ALLOWED_PARAMETER_KEYS",
    "DESIGNS",
    "ALTERNATIVES",
    "MODES",
    "POWER_MANIFEST_FILENAME",
    "POWER_MANIFEST_SCHEMA_VERSION",
    "POWER_REPORT_FILENAME",
    "POWER_RESULTS_COLUMNS",
    "POWER_RESULTS_FILENAME",
    "POWER_TOOL_NAME",
    "POWER_TOOL_VERSION",
    "PilotData",
    "PowerAnalysisError",
    "PowerParameters",
    "build_assumptions",
    "build_limitations",
    "build_scope",
    "derive_rng_seed",
    "draw_nb2_count",
    "draw_poisson",
    "estimate_baseline_mean_from_pilot",
    "estimate_dispersion_from_pilot",
    "export_power_analysis",
    "load_config_file",
    "load_pilot_data",
    "main",
    "render_report",
    "resolve_parameters",
    "run_power_analysis",
    "simulate_power",
    "software_versions",
    "t_pvalue",
]


if __name__ == "__main__":
    sys.exit(main())
