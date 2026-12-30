"""Stable constants and policy strings for de_excel outputs."""

from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parents[1]
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from de_method_registry import method_keys as _de_method_keys, sheet_name_for as _sheet_name_for  # noqa: E402

SCHEMA_VERSION = 1
WORKBOOK_FILENAME = "de_excel.xlsx"
MANIFEST_FILENAME = "de_excel.manifest.json"

DEFAULT_TOP_N = [5000, 1000, 100, 50]
DEFAULT_PADJ_THRESHOLD = 0.05
DEFAULT_LFC_THRESHOLD = 1.0
DEFAULT_MAX_FORMATTED_CELLS = 35000

SIGNIFICANCE_DEFINITION = (
    "significant = finite padj < padj_threshold AND finite abs(log2FC) >= "
    "lfc_threshold (strictly inferential methods only)"
)
RANKING_DEFINITION = (
    "inferential significance ranking: n_models_significant DESC, "
    "n_methods_significant DESC, min_padj ASC, max_abs_log2FC DESC, "
    "gene_id ASC; genes without a finite inferential padj and log2FC are "
    "excluded and listed explicitly in Excluded_genes"
)
LOG2CPM_DEFINITION = (
    "log2(CPM) for CPM > 0; CPM == 0, negative, missing or NA -> explicit NA "
    "(no pseudocount and no silent zero-fill)"
)
CPM_SOURCE_POLICY = (
    "modern cpm_matrix.tsv declared in active modern_de.manifest.json; "
    "explicit legacy results/CPMs.tsv fallback only when cpm_matrix.tsv is "
    "not declared and prepare.manifest.json declares CPMs.tsv; source recorded "
    "per model, values from different sources are never silently pooled"
)
DIRECTION_POLICY = (
    "every model/method column is labelled with its tested direction and "
    "units (log2FC); directions are never assumed identical across models"
)
DESCRIPTIVE_NOTE = (
    "descriptive; no p-values - descriptive two-sample log2FC only; no "
    "significance ranking (excluded from Top_<N>/Padj/LogFC_inferential sheets)"
)

COLOR_UP = "#E26500"  # orange: positive log2FC / up-regulation
COLOR_DOWN = "#1D88EA"  # blue: negative log2FC / down-regulation
COLOR_P_MIN = "#9ECE49"  # green: low p/FDR (more significant)
COLOR_P_MID = "#FFE08D"  # yellow: intermediate p/FDR
COLOR_P_MAX = "#FFFFFF"  # white: high p/FDR
COLOR_CPM_MIN = "#FFFFFF"
COLOR_CPM_MID = "#FFE08D"
COLOR_CPM_MAX = "#F4B400"
COLOR_LOGCPM_BAR = "#FFB910"

MISSING_TOKENS = {
    "",
    "NA",
    "NAN",
    "N/A",
    "NULL",
    "NONE",
    "INF",
    "-INF",
    "+INF",
}
TEXT_COLUMNS = {
    "gene_id",
    "symbol",
    "biotype",
    "description",
    "name",
    "gene_name",
    "chromosome",
    "strand",
    "entrez",
    "uniprot",
    "refseq",
    "ensembl",
    "pathway",
    "pathway_name",
    "method_status",
    "direction",
    "reason",
    "status",
    "model",
    "slug",
    "model_class",
    "method",
    "method_key",
    "method_label",
    "de_file",
    "effect_column",
    "effect_units",
    "direction_source",
    "significance_status",
    "sheet_name",
    "section",
    "key",
    "value",
    "source",
    "significant_models",
    "significant_methods",
    "significant",
}
FIXED_WORKBOOK_CREATED = datetime(2000, 1, 1, 0, 0, 0)

# Excel sheet names are part of the canonical DE method registry (issue #75).
SHEET_NAMES = {key: _sheet_name_for(key, f"DE_{key}"[:31]) for key in _de_method_keys()}
