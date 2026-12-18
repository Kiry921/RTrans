#!/usr/bin/env python3
"""CLI/rule entry point for modern DE Excel workbooks (issue #27).

Thin wrapper around ``de_excel.py`` (pure Python + xlsxwriter; no R
dependency).  Reads only active ``modern_de.manifest.json`` files and the
files they declare; writes per-model or joint workbooks plus manifests.

Examples:
  python workflow/scripts/step_de_excel.py --root . --results-dir results \
      --config config/config.yaml --samples config/samples.tsv \
      --mode model --slug m1c_vs_m1b --model "M1c vs M1b" --organism hsa
  python workflow/scripts/step_de_excel.py --root . --results-dir results \
      --config config/config.yaml --samples config/samples.tsv --mode joint
"""
from __future__ import annotations

import sys
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from de_excel import (  # noqa: E402,F401
    MANIFEST_FILENAME,
    SCHEMA_VERSION,
    WORKBOOK_FILENAME,
    analyze_model,
    load_config,
    normalize_options,
    run_joint_step,
    run_model_step,
    write_joint_workbook,
    write_model_workbook,
    main,
)

if __name__ == "__main__":
    sys.exit(main())
