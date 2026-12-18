#!/usr/bin/env python3
"""Rule: gene_lookup -- experiment-wide gene lookup and offline detail view.

Usage:
  python3 workflow/scripts/step_gene_lookup.py --root <root> \
      [--config config/config.yaml] [--results-dir results] \
      [--out-dir results/gene_lookup] [--organism-b64 <json>] \
      [--models-b64 <json>] [--max-embedded-expression-values N]

Reads only active manifest-declared files (per-model modern_de.manifest.json,
optional de_comparison / WGCNA / annotation_coverage manifests) and the cached
organism annotation table.  Writes results/gene_lookup/: self-contained offline
gene_lookup.html, structured TSV/JSON tables and gene_lookup.manifest.json.
"""
from __future__ import annotations

import os
import sys

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

from gene_lookup import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
