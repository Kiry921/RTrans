"""Stable comparison constants, method specs and schema identifiers."""

from __future__ import annotations

COMPARE_REPORT_SCHEMA_VERSION = 1
COMPARE_REPORT_KIND = "rtrans_run_comparison"
COMPARE_EXPORT_MANIFEST_KIND = "rtrans_run_comparison_export"

DEFAULT_PADJ_CUTOFF = 0.05
DEFAULT_LFC_CUTOFF = 1.0
MIN_CORRELATION_GENES = 3
ESTIMATE_TOLERANCE = 1e-12
DEFAULT_HTML_MAX_ROWS = 200
DEFAULT_HTML_GENE_LIST_ROWS = 100
DEFAULT_HTML_PROBLEM_ROWS = 50

METHOD_SPECS = {
    "deseq2_apeglm": {
        "family": "deseq2",
        "label": "DESeq2 + apeglm",
        "estimate_type": "apeglm-shrunken log2FC",
        "is_shrunken": True,
        "lfc_column": "log2FoldChange",
        "padj_column": "padj",
        "inferential": True,
        "descriptive": False,
        "table_file": "de_deseq2_apeglm.tsv",
    },
    "deseq2_mle": {
        "family": "deseq2",
        "label": "DESeq2 (MLE log2FC; unshrunken)",
        "estimate_type": "MLE log2FC (unshrunken)",
        "is_shrunken": False,
        "lfc_column": "log2FoldChange",
        "padj_column": "padj",
        "inferential": True,
        "descriptive": False,
        "table_file": "de_deseq2_mle.tsv",
    },
    "limma_voom": {
        "family": "limma",
        "label": "limma-voom",
        "estimate_type": "limma-voom logFC (unshrunken)",
        "is_shrunken": False,
        "lfc_column": "logFC",
        "padj_column": "padj",
        "inferential": True,
        "descriptive": False,
        "table_file": "de_limma_voom.tsv",
    },
    "limma_trend": {
        "family": "limma",
        "label": "limma-trend",
        "estimate_type": "limma-trend logFC (unshrunken)",
        "is_shrunken": False,
        "lfc_column": "logFC",
        "padj_column": "padj",
        "inferential": True,
        "descriptive": False,
        "table_file": "de_limma_trend.tsv",
    },
    "two_sample_log2fc_only": {
        "family": "descriptive",
        "label": "descriptive two-sample log2FC",
        "estimate_type": "descriptive log2FC (no p-values)",
        "is_shrunken": False,
        "lfc_column": "log2FoldChange",
        "padj_column": None,
        "inferential": False,
        "descriptive": True,
        "table_file": "de_log2fc_only.tsv",
    },
}

MODEL_FIELDS = [
    "model",
    "slug",
    "organism",
    "organism_name",
    "method",
    "design_formula",
    "design_formula_used",
    "design_columns",
    "formula_source",
    "predictors",
    "predictor_map",
    "reference_levels",
    "coefficient",
    "limma_effect",
    "deseq2_coefficient",
    "deseq2_contrast",
    "contrast",
    "effect_description",
    "features",
    "gene_sets",
    "n_samples_used",
    "samples_used",
    "two_sample_groups",
    "deseq2_output_file",
    "deseq2_shrinkage",
    "counts_validation",
    "counts_cache",
    "legacy_cpm_alignment",
    "n_genes_input",
    "n_genes_tested",
    "files",
]

LEGACY_COMPARE_NOTE = (
    "legacy models/<slug>/de/de.manifest.json results are detected but not "
    "included in matched-effect comparisons (issue #20 compares the modern_de "
    "method tables); they are listed explicitly instead of being ignored"
)
