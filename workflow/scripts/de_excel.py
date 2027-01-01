#!/usr/bin/env python3
"""Modern Excel workbooks for DE results and expression profiles (issue #27).

Backward-compatible entry point / re-export shim (#57).  Implementation lives
in cohesive submodules of :mod:`de_excel_lib`; CLI/JSON/TSV/XLSX contracts are
preserved and ``step_de_excel.py`` continues to import these names.
"""

from __future__ import annotations

import sys
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from de_excel_lib.constants import (  # noqa: E402,F401
    COLOR_CPM_MAX,
    COLOR_CPM_MID,
    COLOR_CPM_MIN,
    COLOR_DOWN,
    COLOR_LOGCPM_BAR,
    COLOR_P_MAX,
    COLOR_P_MID,
    COLOR_P_MIN,
    COLOR_UP,
    COMPACT_VISUALS_POLICY,
    CPM_SOURCE_POLICY,
    DEFAULT_COMPACT_VISUALS_MAX_COLUMNS,
    DEFAULT_COMPACT_VISUALS_MAX_ROWS,
    DEFAULT_LFC_THRESHOLD,
    DEFAULT_MAX_FORMATTED_CELLS,
    DEFAULT_PADJ_THRESHOLD,
    DEFAULT_TOP_N,
    DESCRIPTIVE_NOTE,
    DIRECTION_POLICY,
    FIXED_WORKBOOK_CREATED,
    GENE_SELECTION_POLICY,
    GROUP_SUMMARY_POLICY,
    LOG2CPM_DEFINITION,
    MANIFEST_FILENAME,
    MISSING_TOKENS,
    RANKING_DEFINITION,
    SCHEMA_VERSION,
    SHEET_NAMES,
    SIGNIFICANCE_DEFINITION,
    TEXT_COLUMNS,
    WORKBOOK_FILENAME,
)

from de_excel_lib.helpers import (  # noqa: E402,F401
    _file_size,
    _is_missing_token,
    _s,
    _scalar,
    _string_list,
    clean_output_dir,
    parse_number,
    read_json_file,
    read_tsv,
    write_json_atomic,
)

from de_excel_lib.configuration import (  # noqa: E402,F401
    declared_file_problem,
    declared_files,
    extract_direction,
    load_config,
    manifest_file_sizes,
    normalize_options,
    validate_modern_manifest,
)

from de_excel_lib.tables import (  # noqa: E402,F401
    TableError,
    _log2cpm_value,
    _method_record,
    _normalize_cell,
    load_de_table,
    parse_cpm_matrix,
    read_samples_table,
    row_has_valid_inferential_stats,
    row_is_significant,
)

from de_excel_lib.selection import (  # noqa: E402,F401
    GeneSelectionError,
    build_selection_report,
    load_gene_selection,
    selection_filter_rows,
    selection_files_provenance,
    selection_select_genes,
    selection_select_items,
)

from de_excel_lib.groups import (  # noqa: E402,F401
    group_summary_manifest,
    resolve_sample_groups,
    summarize_gene_groups,
)

from de_excel_lib.analysis import (  # noqa: E402,F401
    _resolve_deseq2_file,
    _resolve_expression,
    analyze_model,
)

from de_excel_lib.workbook import (  # noqa: E402,F401
    _XLSXWRITER_IMPORT_ERROR,
    _add_cpm_scale,
    _add_logcpm_bar,
    _add_logfc_bars,
    _add_p_scale,
    _add_top_sheet,
    _build_ranking,
    _format_value_for_summary,
    _make_formats,
    _manifest_methods,
    _method_instances,
    _new_workbook,
    _require_xlsxwriter,
    _sheet_name_for_top,
    _write_cell,
    _write_expression_sheets,
    _write_methods_sheet,
    _write_summary_sheet,
    _write_table,
    write_joint_workbook,
    write_model_workbook,
)

from de_excel_lib.cli import (  # noqa: E402,F401
    _decode_b64_json,
    _load_optional_plan,
    main,
    run_joint_step,
    run_model_step,
)


if __name__ == "__main__":
    sys.exit(main())
