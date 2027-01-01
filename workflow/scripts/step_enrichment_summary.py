#!/usr/bin/env python3
"""CLI entry point for multiple named GO/gene-set enrichment summaries (#85).

Thin wrapper around :mod:`enrichment_summary` preserving the same CLI contract
used by the Snakemake rule wrapper.
"""
from __future__ import annotations

import sys
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from enrichment_summary import (  # noqa: E402,F401
    MANIFEST_FILENAME,
    OUTPUT_DIRNAME,
    SCHEMA_VERSION,
    WORKBOOK_FILENAME,
    load_collection,
    main,
    normalize_enrichment_summary_options,
    normalize_options,
    order_profile_rows,
    resolve_model_de,
    run_enrichment_summary,
)

if __name__ == "__main__":
    sys.exit(main())
