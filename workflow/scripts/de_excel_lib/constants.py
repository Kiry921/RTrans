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
DEFAULT_COMPACT_VISUALS_MAX_ROWS = 100
DEFAULT_COMPACT_VISUALS_MAX_COLUMNS = 50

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
GENE_SELECTION_POLICY = (
    "custom gene selection: include_genes/order-file include rows restrict "
    "gene-level sheets to the configured genes; exclude_genes/order-file "
    "exclude rows remove genes; an order file without include rows only "
    "excludes genes. Configured gene order (order-file order/order column, "
    "then include_genes list order) reorders selected rows; genes without an "
    "explicit rank keep their existing order after ranked genes. "
    "Unmatched/excluded/capped IDs are recorded in the manifest; invalid, "
    "duplicate or conflicting gene IDs raise explicit errors"
)
GROUP_SUMMARY_POLICY = (
    "descriptive group summaries only (no p-values, no significance tests, "
    "no invented statistics); group_size = number of samples in the group "
    "present in the CPM matrix; mean/median are computed over non-missing "
    "values only with explicit n_non_missing; all-missing values -> explicit "
    "NA (never zero-filled); log2CPM = log2(CPM) for CPM > 0 and explicit NA "
    "otherwise (missing/zero values omitted from mean/median); samples with "
    "missing group metadata are excluded and reported; uneven group sizes "
    "are not adjusted or weighted"
)
COMPACT_VISUALS_POLICY = (
    "compact visuals are off by default; when compact_visuals=true inline "
    "sparklines and small colour-scale micro-heatmaps are added with "
    "documented scales/legends; rows are capped by compact_visuals_max_rows "
    "and heatmap columns by compact_visuals_max_columns (0 disables the "
    "corresponding visuals); truncation/capped IDs are recorded in the "
    "manifest and warnings; no formulas or external links are embedded"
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
# compact micro-heatmap scales (documented in workbook legend/summary/manifest)
COLOR_LOG2CPM_MIN = "#FFFFFF"
COLOR_LOG2CPM_MID = "#FFE08D"
COLOR_LOG2CPM_MAX = "#F4B400"
COLOR_LFC_MIN = COLOR_DOWN
COLOR_LFC_MID = "#FFFFFF"
COLOR_LFC_MAX = COLOR_UP
MAX_REPORTED_CAPPED_IDS = 1000
# optional extension sheets (only created when the corresponding option is set)
GROUP_CPM_SHEET = "Expression_group_CPM"
GROUP_LOG2CPM_SHEET = "Expression_group_log2CPM"
COMPACT_LOG2CPM_HEATMAP_SHEET = "Compact_log2CPM_heatmap"
COMPACT_LOGFC_HEATMAP_SHEET = "Compact_LogFC_heatmap"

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
