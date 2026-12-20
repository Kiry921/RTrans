"""Modern Excel workbooks for DE results and expression profiles (issue #27).

Pure-Python / xlsxwriter implementation (no R dependency).  Inputs are read
strictly through the active ``modern_de.manifest.json`` files and the files
declared there (never by scanning stale directories).  Missing values are
written as explicit ``NA``; no silent zero-fill or implicit fallbacks are used.

Workbooks
---------
* per-model: ``results/models/<slug>/de_excel/de_excel.xlsx`` (+ manifest)
  - ``Summary``            design/effect/direction/thresholds/counts/fallbacks
  - ``Methods``            one row per active/missing DE method
  - ``DE_<method>``        one sheet per active DE table (DESeq2 apeglm/MLE,
                           limma-voom, limma-trend, descriptive two-sample)
  - ``Expression_CPM``     CPM matrix (modern cpm_matrix.tsv or explicit legacy
                           CPMs.tsv fallback)
  - ``Expression_log2CPM`` log2(CPM) matrix (CPM <= 0/missing -> NA)
  - ``Sample_metadata``    config/samples metadata with used flags
* joint: ``results/de_excel/de_excel.xlsx`` (+ manifest)
  - ``Summary``, ``Models``, ``Methods``, ``TopN_status``, ``Top_<N>`` sheets
    for each configured N (default 5000/1000/100/50), ``Excluded_genes``,
    ``LogFC_inferential``, ``Padj_inferential``, ``LogFC_descriptive``,
    ``CPM_profiles``, ``log2CPM_profiles``, ``Sample_metadata``.

Significance/ranking definition (explicit, also recorded in manifests):
  significant = finite padj < padj_threshold AND finite |log2FC| >= lfc_threshold
  ranking (inferential only): n_models_significant desc, n_methods_significant
  desc, min_padj asc, max_abs_log2FC desc, gene_id asc.
Descriptive two-sample models (no p-values) are never ranked as significant
and are shown in separate descriptive sheets marked "descriptive; no p-values".
"""
from __future__ import annotations

import argparse
import base64
import csv
import json
import math
import shutil
import sys
from datetime import datetime
from pathlib import Path

try:
    import xlsxwriter
except ImportError as exc:  # pragma: no cover - dependency error path
    xlsxwriter = None
    _XLSXWRITER_IMPORT_ERROR = exc
else:
    _XLSXWRITER_IMPORT_ERROR = None

from rtrans_core.io import atomic_write_json as _atomic_write_json_core
from rtrans_core.text import first_scalar_string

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

COLOR_UP = "#E26500"        # orange: positive log2FC / up-regulation
COLOR_DOWN = "#1D88EA"      # blue: negative log2FC / down-regulation
COLOR_P_MIN = "#9ECE49"     # green: low p/FDR (more significant)
COLOR_P_MID = "#FFE08D"     # yellow: intermediate p/FDR
COLOR_P_MAX = "#FFFFFF"     # white: high p/FDR
COLOR_CPM_MIN = "#FFFFFF"
COLOR_CPM_MID = "#FFE08D"
COLOR_CPM_MAX = "#F4B400"
COLOR_LOGCPM_BAR = "#FFB910"

MISSING_TOKENS = {
    "", "NA", "NAN", "N/A", "NULL", "NONE", "INF", "-INF", "+INF",
}
TEXT_COLUMNS = {
    "gene_id", "symbol", "biotype", "description", "name", "gene_name",
    "chromosome", "strand", "entrez", "uniprot", "refseq", "ensembl",
    "pathway", "pathway_name", "method_status", "direction", "reason",
    "status", "model", "slug", "model_class", "method", "method_key",
    "method_label", "de_file", "effect_column", "effect_units",
    "direction_source", "significance_status", "sheet_name", "section",
    "key", "value", "source", "significant_models", "significant_methods",
    "significant",
}
FIXED_WORKBOOK_CREATED = datetime(2000, 1, 1, 0, 0, 0)

SHEET_NAMES = {
    "deseq2_apeglm": "DE_DESeq2_apeglm",
    "deseq2_mle": "DE_DESeq2_MLE",
    "limma_voom": "DE_limma_voom",
    "limma_trend": "DE_limma_trend",
    "two_sample_log2fc_only": "DE_two_sample_log2FC",
}


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------
def _s(value):
    if value is None:
        return None
    if isinstance(value, str):
        s = value.strip().strip('"')
        return s if s != "" else None
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return str(value).strip()


def _is_missing_token(value):
    if value is None:
        return True
    s = str(value).strip().strip('"')
    return s == "" or s.upper() in MISSING_TOKENS


def parse_number(value, context="value"):
    """Parse a numeric cell; missing/NA/non-finite -> None (explicit NA)."""
    if _is_missing_token(value):
        return None
    s = str(value).strip().strip('"')
    try:
        v = float(s)
    except Exception as exc:
        raise ValueError(f"{context}: non-numeric value {value!r}") from exc
    if not math.isfinite(v):
        return None
    return v


def read_tsv(path):
    """Read a TSV file preserving header order and explicit missing tokens."""
    path = Path(path)
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        rows = [list(r) for r in reader]
    if not rows:
        return [], []
    header = [str(h).strip().strip('"') for h in rows[0]]
    data = []
    for raw in rows[1:]:
        if not raw or all(str(c).strip() == "" for c in raw):
            continue
        row = list(raw)
        if len(row) < len(header):
            row += [""] * (len(header) - len(row))
        data.append(row[:len(header)])
    return header, data


def read_json_file(path):
    path = Path(path)
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def write_json_atomic(path, payload):
    return _atomic_write_json_core(path, payload, indent=2, default=str)


def clean_output_dir(out_dir):
    out_dir = Path(out_dir)
    if out_dir.exists():
        for child in sorted(out_dir.iterdir(), key=lambda p: p.name):
            if child.is_dir():
                shutil.rmtree(child)
            else:
                child.unlink()
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def _file_size(path):
    return Path(path).stat().st_size


def normalize_options(raw):
    """Validate/normalize the optional ``de_excel:`` config section."""
    raw = {} if raw is None else raw
    if not isinstance(raw, dict):
        raise ValueError("`de_excel` configuration must be a mapping")
    allowed = {
        "top_n", "padj_threshold", "lfc_threshold", "max_genes",
        "max_models", "max_formatted_cells",
    }
    unknown = sorted(set(raw) - allowed)
    if unknown:
        raise ValueError(f"unknown `de_excel` configuration key(s): {', '.join(unknown)}")
    top_n = raw.get("top_n", DEFAULT_TOP_N)
    if isinstance(top_n, str):
        top_n = [x.strip() for x in top_n.split(",") if x.strip()]
    if not isinstance(top_n, (list, tuple)) or not top_n:
        raise ValueError("`de_excel.top_n` must be a non-empty list of positive integers")
    norm_top = []
    for value in top_n:
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError("`de_excel.top_n` must contain positive integers")
        norm_top.append(int(value))
    if len(set(norm_top)) != len(norm_top):
        raise ValueError("`de_excel.top_n` must not contain duplicate values")
    padj = raw.get("padj_threshold", DEFAULT_PADJ_THRESHOLD)
    if isinstance(padj, bool) or not isinstance(padj, (int, float)) or not math.isfinite(padj):
        raise ValueError("`de_excel.padj_threshold` must be a finite number")
    if padj < 0 or padj > 1:
        raise ValueError("`de_excel.padj_threshold` must be between 0 and 1")
    lfc = raw.get("lfc_threshold", DEFAULT_LFC_THRESHOLD)
    if isinstance(lfc, bool) or not isinstance(lfc, (int, float)) or not math.isfinite(lfc):
        raise ValueError("`de_excel.lfc_threshold` must be a finite number")
    if lfc < 0:
        raise ValueError("`de_excel.lfc_threshold` must be >= 0")
    max_genes = raw.get("max_genes", None)
    if max_genes is not None:
        if isinstance(max_genes, bool) or not isinstance(max_genes, int) or max_genes < 1:
            raise ValueError("`de_excel.max_genes` must be a positive integer or null")
    max_models = raw.get("max_models", None)
    if max_models is not None:
        if isinstance(max_models, bool) or not isinstance(max_models, int) or max_models < 1:
            raise ValueError("`de_excel.max_models` must be a positive integer or null")
    max_cells = raw.get("max_formatted_cells", DEFAULT_MAX_FORMATTED_CELLS)
    if isinstance(max_cells, bool) or not isinstance(max_cells, int) or max_cells < 0:
        raise ValueError("`de_excel.max_formatted_cells` must be an integer >= 0")
    return {
        "top_n": norm_top,
        "padj_threshold": float(padj),
        "lfc_threshold": float(lfc),
        "max_genes": max_genes,
        "max_models": max_models,
        "max_formatted_cells": int(max_cells),
    }


def load_config(path):
    import yaml
    with open(path, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    if not isinstance(data, dict):
        raise ValueError(f"config file must contain a YAML mapping: {path}")
    return data


# ---------------------------------------------------------------------------
# Manifest / declared-file helpers (active-manifest-only inputs)
# ---------------------------------------------------------------------------
def declared_files(manifest):
    raw = manifest.get("files") if isinstance(manifest, dict) else None
    if isinstance(raw, dict):
        raw = list(raw.values())
    if not isinstance(raw, list):
        return []
    out = []
    for item in raw:
        s = _s(item)
        if s and s not in out:
            out.append(s)
    return out


def manifest_file_sizes(manifest):
    sizes = manifest.get("file_sizes") if isinstance(manifest, dict) else None
    if not isinstance(sizes, dict):
        return {}
    out = {}
    for key, val in sizes.items():
        try:
            out[str(key)] = int(float(val))
        except Exception:
            continue
    return out


def declared_file_problem(manifest, base_dir, rel):
    """Return None if rel is declared and on-disk size matches, else reason."""
    declared = declared_files(manifest)
    if rel not in declared:
        return f"'{rel}' is not declared in active modern_de.manifest.json"
    fp = Path(base_dir) / rel
    if not fp.exists() or fp.is_dir():
        return f"declared file '{rel}' is missing on disk"
    sizes = manifest_file_sizes(manifest)
    if rel in sizes:
        actual = fp.stat().st_size
        if actual != sizes[rel]:
            return (
                f"declared file '{rel}' changed size "
                f"({actual} on disk != {sizes[rel]} recorded in manifest)"
            )
    return None


def _scalar(value):
    return first_scalar_string(value, first_item_only=True)


def _string_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        return [value.strip()] if value.strip() else []
    if isinstance(value, dict):
        value = list(value.values())
    if isinstance(value, (list, tuple)):
        out = []
        for item in value:
            s = _scalar(item)
            if s:
                out.append(s)
        return out
    s = _scalar(value)
    return [s] if s else []


def validate_modern_manifest(manifest, expected_model=None, expected_slug=None,
                             expected_organism=None):
    if not isinstance(manifest, dict):
        raise ValueError("modern_de manifest must be a JSON object")
    step = _scalar(manifest.get("step"))
    if step != "modern_de":
        raise ValueError(
            f"manifest is not a modern_de manifest (step={step or '<missing>'})"
        )
    slug = _scalar(manifest.get("slug"))
    if expected_slug is not None and slug != str(expected_slug):
        raise ValueError(
            f"manifest belongs to slug '{slug or '<missing>'}', expected '{expected_slug}'"
        )
    model = _scalar(manifest.get("model"))
    if expected_model is not None and model is not None and model != str(expected_model):
        raise ValueError(
            f"manifest belongs to model '{model}', expected '{expected_model}'"
        )
    org = _scalar(manifest.get("organism"))
    if expected_organism and org and org.casefold() != str(expected_organism).casefold():
        raise ValueError(
            f"manifest belongs to organism '{org}', expected '{expected_organism}'"
        )
    return True


def extract_direction(manifest):
    """Extract tested effect direction/source from a modern_de manifest."""
    c = manifest.get("contrast") if isinstance(manifest, dict) else None
    if isinstance(c, dict):
        factor = _scalar(c.get("factor"))
        num = _scalar(c.get("numerator"))
        den = _scalar(c.get("denominator"))
        if factor and num and den:
            return {
                "direction": f"{factor}:{num}_vs_{den}",
                "source": "manifest.contrast",
                "verified": True,
            }
    tsg = manifest.get("two_sample_groups") if isinstance(manifest, dict) else None
    if isinstance(tsg, dict):
        num = _scalar(tsg.get("numerator"))
        den = _scalar(tsg.get("denominator"))
        if num and den:
            return {
                "direction": f"two_sample:{num}_vs_{den}",
                "source": "manifest.two_sample_groups",
                "verified": True,
            }
    for key in ("limma_effect", "coefficient", "deseq2_coefficient", "effect_description"):
        val = _scalar(manifest.get(key)) if isinstance(manifest, dict) else None
        if val:
            return {
                "direction": val,
                "source": f"manifest.{key}",
                "verified": True,
            }
    return {"direction": None, "source": None, "verified": False}


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
class TableError(ValueError):
    pass


def _normalize_cell(raw, column):
    if _is_missing_token(raw):
        return None
    s = str(raw).strip().strip('"')
    if column in TEXT_COLUMNS:
        return s
    try:
        v = float(s)
    except Exception:
        return s
    if not math.isfinite(v):
        return None
    return v


def load_de_table(path, method_key, *, descriptive=False):
    """Load one declared DE TSV and normalize/validate required columns."""
    path = Path(path)
    header, data = read_tsv(path)
    if not header:
        raise TableError(f"DE table is empty: {path}")
    if "gene_id" not in header:
        raise TableError(f"DE table has no gene_id column: {path.name}")
    if descriptive or method_key == "two_sample_log2fc_only":
        effect_candidates = ["log2FoldChange", "logFC"]
    elif method_key.startswith("deseq2"):
        effect_candidates = ["log2FoldChange", "logFC"]
    else:
        effect_candidates = ["logFC", "log2FoldChange"]
    effect_col = next((c for c in effect_candidates if c in header), None)
    if effect_col is None:
        raise TableError(
            f"DE table {path.name} has no log2FC column "
            f"(expected one of {effect_candidates}; got {header})"
        )
    pvalue_col = next((c for c in ("pvalue", "p_value", "PValue", "p") if c in header), None)
    padj_col = next((c for c in ("padj", "FDR", "fdr", "qvalue") if c in header), None)
    gi = header.index("gene_id")
    rows = []
    seen = set()
    warnings = []
    non_missing_p_in_descriptive = 0
    for idx, raw in enumerate(data, start=2):
        gid = str(raw[gi]).strip().strip('"')
        if not gid:
            raise TableError(f"{path.name}: empty gene_id at row {idx}")
        if gid in seen:
            raise TableError(f"{path.name}: duplicate gene_id {gid!r} at row {idx}")
        seen.add(gid)
        rec = {"_gene_id": gid, "_row": idx}
        for ci, col in enumerate(header):
            rec[col] = _normalize_cell(raw[ci], col)
        try:
            effect = parse_number(raw[header.index(effect_col)], f"{path.name}:{idx}:{effect_col}")
        except ValueError as exc:
            raise TableError(str(exc)) from exc
        pval = None
        padj = None
        if pvalue_col is not None:
            try:
                pval = parse_number(raw[header.index(pvalue_col)], f"{path.name}:{idx}:{pvalue_col}")
            except ValueError as exc:
                raise TableError(str(exc)) from exc
        if padj_col is not None:
            try:
                padj = parse_number(raw[header.index(padj_col)], f"{path.name}:{idx}:{padj_col}")
            except ValueError as exc:
                raise TableError(str(exc)) from exc
        if descriptive:
            if pval is not None or padj is not None:
                non_missing_p_in_descriptive += 1
            pval = None
            padj = None
            if pvalue_col is not None:
                rec[pvalue_col] = None
            if padj_col is not None:
                rec[padj_col] = None
        rec["_effect"] = effect
        rec["_pvalue"] = pval
        rec["_padj"] = padj
        rows.append(rec)
    if descriptive and non_missing_p_in_descriptive:
        warnings.append(
            f"{path.name}: {non_missing_p_in_descriptive} non-missing p-value/FDR "
            "value(s) ignored because descriptive two-sample mode has no p-values"
        )
    if not descriptive and padj_col is None:
        warnings.append(
            f"{path.name}: no padj/FDR column found; no valid inferential p-values "
            "(genes excluded from significance ranking)"
        )
    if descriptive:
        rows.sort(key=lambda r: (
            0 if r["_effect"] is not None else 1,
            -abs(r["_effect"]) if r["_effect"] is not None else 0.0,
            r["_gene_id"],
        ))
    else:
        rows.sort(key=lambda r: (
            0 if r["_padj"] is not None else 1,
            r["_padj"] if r["_padj"] is not None else 1e9,
            -(abs(r["_effect"]) if r["_effect"] is not None else 0.0),
            r["_gene_id"],
        ))
    return {
        "columns": header,
        "rows": rows,
        "effect_col": effect_col,
        "pvalue_col": pvalue_col,
        "padj_col": padj_col,
        "descriptive": bool(descriptive),
        "n_rows_total": len(rows),
        "warnings": warnings,
    }


def row_is_significant(row, padj_threshold, lfc_threshold):
    padj = row.get("_padj")
    effect = row.get("_effect")
    return (
        padj is not None and effect is not None
        and math.isfinite(padj) and math.isfinite(effect)
        and padj < padj_threshold
        and abs(effect) >= lfc_threshold
    )


def row_has_valid_inferential_stats(row):
    padj = row.get("_padj")
    effect = row.get("_effect")
    return (
        padj is not None and effect is not None
        and math.isfinite(padj) and math.isfinite(effect)
        and 0.0 <= padj <= 1.0
    )


# ---------------------------------------------------------------------------
# Samples / expression
# ---------------------------------------------------------------------------
def read_samples_table(path):
    header, rows = read_tsv(path)
    if not header:
        raise ValueError(f"samples table is empty: {path}")
    if "Sample names" not in header:
        raise ValueError(f"samples table has no 'Sample names' column: {path}")
    si = header.index("Sample names")
    records = []
    seen = set()
    for raw in rows:
        name = str(raw[si]).strip().strip('"')
        if not name:
            continue
        if name in seen:
            raise ValueError(f"samples table contains duplicate sample name {name!r}")
        seen.add(name)
        rec = {}
        for ci, col in enumerate(header):
            rec[col] = _normalize_cell(raw[ci], col)
        records.append(rec)
    return {"path": str(path), "columns": header, "rows": records, "sample_names": [r["Sample names"] for r in records]}


def parse_cpm_matrix(path, *, legacy=False):
    """Read a CPM matrix from modern cpm_matrix.tsv or legacy CPMs.tsv."""
    path = Path(path)
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        all_rows = [list(r) for r in csv.reader(fh, delimiter="\t")]
    if not all_rows:
        raise ValueError(f"CPM matrix is empty: {path}")
    header_raw = [str(h).strip().strip('"') for h in all_rows[0]]
    data_rows = [
        r for r in all_rows[1:]
        if r and not all(str(c).strip() == "" for c in r)
    ]
    if not data_rows:
        raise ValueError(f"CPM matrix has no data rows: {path}")
    # Determine layout (modern: header includes gene_id; legacy may omit the
    # first column header or include it).
    ncols = len(header_raw)
    n_data_cols = max(len(r) for r in data_rows)
    if n_data_cols == ncols:
        sample_names = header_raw[1:]
        gene_index = 0
        value_start = 1
    elif n_data_cols == ncols + 1:
        # Header has sample names only; first data column is the gene id.
        sample_names = header_raw[:]
        gene_index = 0
        value_start = 1
    else:
        raise ValueError(
            f"Unexpected CPM layout in {path.name}: {n_data_cols} data columns "
            f"vs {ncols} header fields"
        )
    sample_names = [str(s).strip().strip('"') for s in sample_names]
    if any(not s for s in sample_names):
        raise ValueError(f"CPM matrix {path.name} contains empty sample names")
    if len(set(sample_names)) != len(sample_names):
        raise ValueError(f"CPM matrix {path.name} contains duplicate sample names")
    genes = []
    matrix = {}
    seen = set()
    for ridx, row in enumerate(data_rows, start=2):
        if len(row) <= value_start:
            raise ValueError(f"CPM matrix {path.name}: row {ridx} has too few columns")
        gene = str(row[gene_index]).strip().strip('"')
        if not gene:
            raise ValueError(f"CPM matrix {path.name}: empty gene_id at row {ridx}")
        if gene in seen:
            raise ValueError(f"CPM matrix {path.name}: duplicate gene_id {gene!r} at row {ridx}")
        seen.add(gene)
        vals = []
        for si, sample in enumerate(sample_names):
            raw = row[value_start + si] if value_start + si < len(row) else ""
            try:
                v = parse_number(raw, f"{path.name}:{ridx}:{sample}")
            except ValueError as exc:
                raise ValueError(str(exc)) from exc
            if v is not None and v < 0:
                raise ValueError(
                    f"CPM matrix {path.name}: negative CPM value {v} for {gene}/{sample}"
                )
            vals.append(v)
        genes.append(gene)
        matrix[gene] = vals
    return {
        "path": str(path),
        "samples": sample_names,
        "genes": genes,
        "cpm": matrix,
        "n_genes": len(genes),
        "n_samples": len(sample_names),
        "legacy": bool(legacy),
    }


def _log2cpm_value(v):
    if v is None or not math.isfinite(v) or v <= 0:
        return None
    return math.log2(v)


# ---------------------------------------------------------------------------
# Model analysis
# ---------------------------------------------------------------------------
def _method_record(key, label, file=None, status="ok", reason=None, *,
                   descriptive=False, fallback=False, expected_files=None):
    return {
        "method_key": key,
        "method_label": label,
        "de_file": file,
        "status": status,
        "reason": reason,
        "descriptive": bool(descriptive),
        "fallback": bool(fallback),
        "expected_files": list(expected_files or ([file] if file else [])),
        "table": None,
        "rows_total": 0,
        "rows_written": 0,
        "truncated": False,
        "n_genes": 0,
        "n_valid_pvalue": 0,
        "n_significant": 0,
        "effect_col": None,
        "pvalue_col": None,
        "padj_col": None,
        "sheet_name": SHEET_NAMES.get(key, f"DE_{key}"[:31]),
        "warnings": [],
    }


def _resolve_deseq2_file(manifest, features):
    declared = declared_files(manifest)
    named = _scalar(manifest.get("deseq2_output_file"))
    if not named:
        shrink = manifest.get("deseq2_shrinkage")
        if isinstance(shrink, dict):
            named = _scalar(shrink.get("output_file"))
    if named:
        return named, "manifest"
    candidates = [f for f in ("de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv") if f in declared]
    if len(candidates) == 1:
        return candidates[0], "declared"
    if len(candidates) == 2:
        shrink = manifest.get("deseq2_shrinkage")
        if isinstance(shrink, dict) and shrink.get("fallback") is True:
            return "de_deseq2_mle.tsv", "declared_fallback"
        if isinstance(shrink, dict) and shrink.get("applied") is True:
            return "de_deseq2_apeglm.tsv", "declared_applied"
        return "de_deseq2_apeglm.tsv", "declared_default"
    return None, None


def _resolve_expression(manifest, modern_dir, results_dir, legacy_cpm,
                        legacy_prepare_manifest, warnings, fallbacks):
    declared = declared_files(manifest)
    result = {
        "status": "not_available",
        "source": None,
        "path": None,
        "reason": None,
        "legacy_fallback": False,
        "samples": [],
        "genes": [],
        "cpm": {},
        "log2cpm": {},
        "n_genes": 0,
        "n_samples": 0,
        "legacy_cpm_alignment": manifest.get("legacy_cpm_alignment"),
        "prepare_manifest": str(legacy_prepare_manifest) if legacy_prepare_manifest else None,
    }
    if "cpm_matrix.tsv" in declared:
        problem = declared_file_problem(manifest, modern_dir, "cpm_matrix.tsv")
        if problem:
            result["reason"] = problem
            warnings.append({
                "code": "cpm_source_unavailable", "severity": "warning",
                "message": f"expression CPM matrix unavailable: {problem}",
            })
            return result
        try:
            mat = parse_cpm_matrix(Path(modern_dir) / "cpm_matrix.tsv", legacy=False)
        except Exception as exc:
            result["reason"] = str(exc)
            warnings.append({
                "code": "cpm_source_invalid", "severity": "warning",
                "message": f"expression CPM matrix invalid: {exc}",
            })
            return result
        result.update({
            "status": "ok",
            "source": "modern cpm_matrix.tsv (declared in active modern_de.manifest.json)",
            "path": str(Path(modern_dir) / "cpm_matrix.tsv"),
            "reason": None,
            "legacy_fallback": False,
            "samples": mat["samples"],
            "genes": mat["genes"],
            "cpm": mat["cpm"],
            "log2cpm": {
                g: [_log2cpm_value(v) for v in vals] for g, vals in mat["cpm"].items()
            },
            "n_genes": mat["n_genes"],
            "n_samples": mat["n_samples"],
        })
        return result

    # Explicit legacy fallback: only when cpm_matrix.tsv is not declared.
    if legacy_cpm is not None:
        legacy_cpm = Path(legacy_cpm)
        prep_problem = None
        if legacy_prepare_manifest is not None:
            prep_path = Path(legacy_prepare_manifest)
            if not prep_path.exists():
                prep_problem = f"legacy prepare manifest missing: {prep_path}"
            else:
                try:
                    prep = read_json_file(prep_path)
                except Exception as exc:
                    prep_problem = f"cannot parse legacy prepare manifest: {exc}"
                else:
                    if isinstance(prep, dict) and "CPMs.tsv" in declared_files(prep):
                        sizes = manifest_file_sizes(prep)
                        if "CPMs.tsv" in sizes and legacy_cpm.exists():
                            if legacy_cpm.stat().st_size != sizes["CPMs.tsv"]:
                                prep_problem = (
                                    "legacy results/CPMs.tsv changed size vs prepare.manifest.json"
                                )
                    else:
                        prep_problem = (
                            "prepare.manifest.json does not declare CPMs.tsv"
                        )
        if not legacy_cpm.exists():
            prep_problem = prep_problem or f"legacy CPMs.tsv missing: {legacy_cpm}"
        if prep_problem:
            result["reason"] = prep_problem
            warnings.append({
                "code": "legacy_cpm_unavailable", "severity": "warning",
                "message": f"legacy CPMs.tsv fallback unavailable: {prep_problem}",
            })
            return result
        if legacy_prepare_manifest is None:
            warnings.append({
                "code": "legacy_cpm_unverified", "severity": "warning",
                "message": "legacy results/CPMs.tsv used without prepare.manifest.json verification",
            })
        try:
            mat = parse_cpm_matrix(legacy_cpm, legacy=True)
        except Exception as exc:
            result["reason"] = str(exc)
            warnings.append({
                "code": "legacy_cpm_invalid", "severity": "warning",
                "message": f"legacy CPMs.tsv invalid: {exc}",
            })
            return result
        if not isinstance(manifest.get("legacy_cpm_alignment"), dict):
            warnings.append({
                "code": "legacy_cpm_alignment_missing", "severity": "warning",
                "message": "legacy CPMs.tsv fallback used but modern manifest has no legacy_cpm_alignment record",
            })
        result.update({
            "status": "ok (legacy fallback)",
            "source": "legacy results/CPMs.tsv (explicit fallback; cpm_matrix.tsv not declared)",
            "path": str(legacy_cpm),
            "reason": None,
            "legacy_fallback": True,
            "samples": mat["samples"],
            "genes": mat["genes"],
            "cpm": mat["cpm"],
            "log2cpm": {
                g: [_log2cpm_value(v) for v in vals] for g, vals in mat["cpm"].items()
            },
            "n_genes": mat["n_genes"],
            "n_samples": mat["n_samples"],
        })
        msg = (
            "legacy results/CPMs.tsv used for expression profiles because "
            "cpm_matrix.tsv is not declared in active modern_de.manifest.json"
        )
        warnings.append({
            "code": "legacy_cpm_fallback", "severity": "info",
            "message": msg,
        })
        fallbacks.append({
            "code": "legacy_cpm_fallback",
            "message": msg,
            "details": {"source": str(legacy_cpm)},
        })
        return result

    result["reason"] = (
        "unavailable: no cpm_matrix.tsv declared in active "
        "modern_de.manifest.json and no legacy results/CPMs.tsv provided"
    )
    warnings.append({
        "code": "cpm_source_unavailable", "severity": "warning",
        "message": f"expression profiles unavailable: {result['reason']}",
    })
    return result


def analyze_model(entry, results_dir, options, *, root=None, samples_path=None,
                  legacy_cpm=None, legacy_prepare_manifest=None,
                  expected_organism=None, strict=False, plan=None,
                  config_path=None, manifest_path=None):
    """Analyse one model from its active modern_de manifest (no dir scans)."""
    if isinstance(entry, str):
        entry = {"name": entry, "slug": entry}
    if not isinstance(entry, dict):
        raise ValueError("model entry must be a mapping with name/slug")
    name = _scalar(entry.get("name")) or _scalar(entry.get("slug"))
    slug = _scalar(entry.get("slug")) or name
    if not name or not slug:
        raise ValueError("model entry must have non-empty name and slug")
    results_dir = Path(results_dir)
    if manifest_path is not None:
        manifest_path = Path(manifest_path)
        if not manifest_path.is_absolute() and root is not None:
            manifest_path = Path(root) / manifest_path
        modern_dir = manifest_path.parent
    else:
        modern_dir = results_dir / "models" / slug / "modern"
        manifest_path = modern_dir / "modern_de.manifest.json"
    analysis = {
        "name": name,
        "slug": slug,
        "status": "ok",
        "status_detail": None,
        "reason": None,
        "model_class": "unavailable",
        "method": None,
        "method_label": None,
        "manifest_path": str(manifest_path),
        "manifest": None,
        "features": [],
        "design": {
            "design_formula": None,
            "design_formula_used": None,
            "formula_source": None,
            "coefficient": None,
            "limma_effect": None,
            "deseq2_coefficient": None,
            "deseq2_contrast": None,
            "contrast": None,
            "contrast_text": "NA",
            "reference_levels": {},
            "reference_levels_text": "NA",
            "effect_description": None,
            "coefficient_sign": None,
            "direction": None,
            "direction_source": None,
            "direction_verified": False,
            "effect_units": "log2FC",
        },
        "counts_validation": None,
        "counts_cache": None,
        "counts_source": None,
        "legacy_cpm_alignment": None,
        "deseq2_shrinkage": None,
        "two_sample_groups": None,
        "n_genes_input": None,
        "n_genes_tested": None,
        "samples_used": [],
        "gene_sets": [],
        "organism": None,
        "methods": [],
        "missing_methods": [],
        "expression": {
            "status": "not_available", "source": None, "path": None,
            "reason": "model unavailable", "legacy_fallback": False,
            "samples": [], "genes": [], "cpm": {}, "log2cpm": {},
            "n_genes": 0, "n_samples": 0,
        },
        "warnings": [],
        "fallbacks": [],
        "samples_table": None,
        "options": options,
        "config_path": str(config_path) if config_path else None,
        "plan_path": None,
        "skipped_steps": [],
        "root": str(root) if root else None,
    }
    if plan and isinstance(plan, dict):
        analysis["plan_path"] = analysis.get("plan_path")
        for sid, reason in sorted((plan.get("skip_reasons") or {}).items()):
            if isinstance(reason, dict):
                analysis["skipped_steps"].append({
                    "step": sid, "code": reason.get("code"),
                    "detail": reason.get("detail"),
                })
            else:
                analysis["skipped_steps"].append({"step": sid, "code": str(reason)})
    if not manifest_path.exists() or not manifest_path.is_file():
        reason = f"active modern_de.manifest.json is missing: {manifest_path}"
        if strict:
            raise ValueError(reason)
        analysis.update({"status": "unavailable", "reason": reason,
                         "model_class": "unavailable", "status_detail": reason})
        analysis["warnings"].append({
            "code": "missing_manifest", "severity": "warning", "message": reason,
            "details": {"model": slug},
        })
        return analysis
    try:
        manifest = read_json_file(manifest_path)
    except Exception as exc:
        reason = f"cannot parse modern_de.manifest.json: {exc}"
        if strict:
            raise ValueError(reason) from exc
        analysis.update({"status": "unavailable", "reason": reason,
                         "model_class": "unavailable", "status_detail": reason})
        analysis["warnings"].append({
            "code": "invalid_manifest", "severity": "warning", "message": reason,
            "details": {"model": slug},
        })
        return analysis
    try:
        validate_modern_manifest(
            manifest, expected_model=name, expected_slug=slug,
            expected_organism=expected_organism,
        )
    except ValueError as exc:
        reason = str(exc)
        if strict:
            raise ValueError(f"{manifest_path}: {reason}") from exc
        analysis.update({"status": "unavailable", "reason": reason,
                         "model_class": "unavailable", "status_detail": reason})
        analysis["warnings"].append({
            "code": "manifest_identity_mismatch", "severity": "warning",
            "message": reason, "details": {"model": slug},
        })
        return analysis
    analysis["manifest"] = manifest
    analysis["organism"] = _scalar(manifest.get("organism"))
    analysis["features"] = _string_list(manifest.get("features"))
    method = _scalar(manifest.get("method"))
    analysis["method"] = method
    if method is None:
        reason = "active modern_de.manifest.json has no method field"
        if strict:
            raise ValueError(f"{manifest_path}: {reason}")
        analysis.update({"status": "unavailable", "reason": reason,
                         "model_class": "unavailable", "status_detail": reason})
        analysis["warnings"].append({
            "code": "invalid_manifest", "severity": "warning", "message": reason,
            "details": {"model": slug},
        })
        return analysis
    direction = extract_direction(manifest)
    shrink = manifest.get("deseq2_shrinkage") if isinstance(manifest.get("deseq2_shrinkage"), dict) else None
    coeff_sign = None
    if shrink is not None:
        coeff_sign = shrink.get("coefficient_sign")
    if coeff_sign is None:
        coeff_sign = manifest.get("coefficient_sign")
    contrast = manifest.get("contrast") if isinstance(manifest.get("contrast"), dict) else None
    contrast_text = "NA"
    if contrast:
        contrast_text = (
            f"{_scalar(contrast.get('factor'))}:{_scalar(contrast.get('numerator'))}"
            f"_vs_{_scalar(contrast.get('denominator'))}"
        )
    ref_levels = manifest.get("reference_levels")
    if not isinstance(ref_levels, dict):
        ref_levels = {}
    ref_text = "; ".join(f"{k}={v}" for k, v in sorted(ref_levels.items())) if ref_levels else "NA"
    analysis["design"] = {
        "design_formula": manifest.get("design_formula"),
        "design_formula_used": manifest.get("design_formula_used"),
        "formula_source": manifest.get("formula_source"),
        "coefficient": manifest.get("coefficient"),
        "limma_effect": manifest.get("limma_effect"),
        "deseq2_coefficient": manifest.get("deseq2_coefficient"),
        "deseq2_contrast": manifest.get("deseq2_contrast"),
        "contrast": contrast,
        "contrast_text": contrast_text,
        "reference_levels": ref_levels,
        "reference_levels_text": ref_text,
        "effect_description": manifest.get("effect_description"),
        "coefficient_sign": coeff_sign,
        "direction": direction["direction"],
        "direction_source": direction["source"],
        "direction_verified": direction["verified"],
        "effect_units": "log2FC",
    }
    for key in ("counts_validation", "counts_cache", "counts_source",
                "legacy_cpm_alignment", "deseq2_shrinkage", "two_sample_groups",
                "n_genes_input", "n_genes_tested"):
        if key in manifest:
            analysis[key] = manifest.get(key)
    analysis["samples_used"] = _string_list(manifest.get("samples_used"))
    analysis["gene_sets"] = _string_list(manifest.get("gene_sets"))
    if not analysis["gene_sets"]:
        analysis["gene_sets"] = _string_list(manifest.get("collections"))

    warnings = analysis["warnings"]
    fallbacks = analysis["fallbacks"]
    options_padj = options["padj_threshold"]
    options_lfc = options["lfc_threshold"]

    def load_method(rec):
        if rec["status"] != "ok" or not rec["de_file"]:
            analysis["methods"].append(rec)
            if rec["status"] in ("missing", "unavailable", "invalid"):
                analysis["missing_methods"].append({
                    "method_key": rec["method_key"],
                    "status": rec["status"],
                    "reason": rec["reason"],
                })
                warnings.append({
                    "code": f"de_method_{rec['status']}",
                    "severity": "warning",
                    "message": f"{rec['method_key']}: {rec['reason']}",
                    "details": {"model": slug, "method": rec["method_key"]},
                })
            return rec
        problem = declared_file_problem(manifest, modern_dir, rec["de_file"])
        if problem:
            rec["status"] = "unavailable"
            rec["reason"] = problem
            analysis["missing_methods"].append({
                "method_key": rec["method_key"],
                "status": rec["status"], "reason": problem,
            })
            warnings.append({
                "code": "de_method_unavailable", "severity": "warning",
                "message": f"{rec['method_key']}: {problem}",
                "details": {"model": slug, "method": rec["method_key"]},
            })
            analysis["methods"].append(rec)
            return rec
        try:
            table = load_de_table(
                Path(modern_dir) / rec["de_file"], rec["method_key"],
                descriptive=rec["descriptive"],
            )
        except Exception as exc:
            rec["status"] = "invalid"
            rec["reason"] = str(exc)
            analysis["missing_methods"].append({
                "method_key": rec["method_key"],
                "status": rec["status"], "reason": rec["reason"],
            })
            warnings.append({
                "code": "de_method_invalid", "severity": "warning",
                "message": f"{rec['method_key']}: {exc}",
                "details": {"model": slug, "method": rec["method_key"]},
            })
            analysis["methods"].append(rec)
            return rec
        rec["table"] = table
        rec["effect_col"] = table["effect_col"]
        rec["pvalue_col"] = table["pvalue_col"]
        rec["padj_col"] = table["padj_col"]
        rec["rows_total"] = table["n_rows_total"]
        rec["n_genes"] = table["n_rows_total"]
        rec["warnings"].extend(table["warnings"])
        for w in table["warnings"]:
            warnings.append({
                "code": "de_table_note", "severity": "info",
                "message": f"{rec['method_key']}: {w}",
                "details": {"model": slug, "method": rec["method_key"]},
            })
        if rec["descriptive"]:
            rec["n_valid_pvalue"] = 0
            rec["n_significant"] = 0
        else:
            rec["n_valid_pvalue"] = sum(
                1 for r in table["rows"] if row_has_valid_inferential_stats(r)
            )
            rec["n_significant"] = sum(
                1 for r in table["rows"]
                if row_is_significant(r, options_padj, options_lfc)
            )
        analysis["methods"].append(rec)
        return rec

    if method == "two_sample_log2fc_only":
        analysis["model_class"] = "descriptive"
        analysis["status_detail"] = DESCRIPTIVE_NOTE
        rec = _method_record(
            "two_sample_log2fc_only",
            "descriptive two-sample log2FC (no p-values)",
            file="de_log2fc_only.tsv",
            descriptive=True,
        )
        load_method(rec)
        for key, label in (("deseq2", "DESeq2"), ("limma_voom", "limma-voom"),
                           ("limma_trend", "limma-trend")):
            analysis["methods"].append(_method_record(
                key, label, file=None, status="not_applicable",
                reason="descriptive two-sample (no p-values); inferential method skipped",
                descriptive=True,
            ))
        analysis["method_label"] = rec["method_label"]
    elif method == "deseq2/limma":
        analysis["model_class"] = "inferential"
        # DESeq2 active output file
        dfile, dsrc = _resolve_deseq2_file(manifest, analysis["features"])
        shrink = analysis["deseq2_shrinkage"] if isinstance(analysis["deseq2_shrinkage"], dict) else None
        if dfile is not None and dfile not in ("de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv"):
            analysis["methods"].append(_method_record(
                "deseq2", "DESeq2", file=dfile, status="invalid",
                reason=f"unsupported DESeq2 output file declared in manifest: {dfile}",
            ))
        elif dfile is not None:
            is_mle = dfile == "de_deseq2_mle.tsv"
            fallback = bool(is_mle or (isinstance(shrink, dict) and shrink.get("fallback") is True))
            if isinstance(shrink, dict) and _scalar(shrink.get("method_label")):
                label = _scalar(shrink.get("method_label"))
            elif is_mle:
                label = "DESeq2 (MLE log2FC; unshrunken)"
            else:
                label = "DESeq2 + apeglm"
            rec = _method_record(
                "deseq2_mle" if is_mle else "deseq2_apeglm",
                label, file=dfile, fallback=fallback,
            )
            load_method(rec)
            if fallback:
                reason = _scalar(shrink.get("reason")) if isinstance(shrink, dict) else None
                msg = (
                    f"DESeq2 LFC shrinkage fallback to MLE for model {slug}"
                    + (f": {reason}" if reason else "")
                )
                warnings.append({
                    "code": "deseq2_shrinkage_mle", "severity": "warning",
                    "message": msg,
                    "details": {"model": slug, "output_file": dfile, "reason": reason},
                })
                fallbacks.append({
                    "code": "deseq2_shrinkage_mle", "message": msg,
                    "details": {"model": slug, "output_file": dfile, "reason": reason},
                })
        else:
            requested = (not analysis["features"]) or ("deseq2" in analysis["features"])
            status = "missing" if requested else "not_requested"
            reason = (
                "feature 'deseq2' requested but no DESeq2 table is declared in "
                "active modern_de.manifest.json"
                if requested else
                "feature 'deseq2' not requested in modern_de.features"
            )
            analysis["methods"].append(_method_record(
                "deseq2", "DESeq2 (apeglm/MLE)", file=None, status=status, reason=reason,
                expected_files=["de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv"],
            ))
            if status == "missing":
                analysis["missing_methods"].append({
                    "method_key": "deseq2", "status": status, "reason": reason,
                })
                warnings.append({
                    "code": "de_method_missing", "severity": "warning",
                    "message": f"deseq2: {reason}",
                    "details": {"model": slug, "method": "deseq2"},
                })
        declared = declared_files(manifest)
        for key, label, fname, feature in (
            ("limma_voom", "limma-voom", "de_limma_voom.tsv", "limma_voom"),
            ("limma_trend", "limma-trend", "de_limma_trend.tsv", "limma_trend"),
        ):
            if fname in declared:
                load_method(_method_record(key, label, file=fname))
            else:
                requested = (not analysis["features"]) or (feature in analysis["features"])
                status = "missing" if requested else "not_requested"
                reason = (
                    f"feature '{feature}' requested but {fname} is not declared in "
                    "active modern_de.manifest.json"
                    if requested else
                    f"feature '{feature}' not requested in modern_de.features"
                )
                analysis["methods"].append(_method_record(
                    key, label, file=None, status=status, reason=reason,
                    expected_files=[fname],
                ))
                if status == "missing":
                    analysis["missing_methods"].append({
                        "method_key": key, "status": status, "reason": reason,
                    })
                    warnings.append({
                        "code": "de_method_missing", "severity": "warning",
                        "message": f"{key}: {reason}",
                        "details": {"model": slug, "method": key},
                    })
        analysis["method_label"] = (
            next((m["method_label"] for m in analysis["methods"]
                  if m["status"] == "ok" and not m["descriptive"]), None)
        )
    else:
        reason = f"unsupported modern_de method '{method}'"
        if strict:
            raise ValueError(f"{manifest_path}: {reason}")
        analysis.update({
            "status": "unavailable", "reason": reason, "model_class": "unavailable",
            "status_detail": reason,
        })
        warnings.append({
            "code": "unsupported_method", "severity": "warning", "message": reason,
            "details": {"model": slug},
        })
        return analysis

    # Expression profiles
    analysis["expression"] = _resolve_expression(
        manifest, modern_dir, results_dir, legacy_cpm, legacy_prepare_manifest,
        warnings, fallbacks,
    )
    # Sample metadata
    if samples_path is not None:
        try:
            samples = read_samples_table(samples_path)
            analysis["samples_table"] = samples
        except Exception as exc:
            warnings.append({
                "code": "samples_metadata_invalid", "severity": "warning",
                "message": f"cannot read sample metadata: {exc}",
            })
            if strict:
                raise
    else:
        warnings.append({
            "code": "samples_metadata_missing", "severity": "warning",
            "message": "samples table path not provided; Sample_metadata sheet will contain NA",
        })
    if analysis["status"] == "ok":
        detail = []
        if analysis["model_class"] == "descriptive":
            detail.append("descriptive; no p-values")
        if any(m["status"] in ("missing", "unavailable", "invalid") for m in analysis["methods"]):
            detail.append("partial: missing/unavailable DE methods")
        if analysis["expression"]["status"] != "ok" and not analysis["expression"]["status"].startswith("ok"):
            detail.append("expression CPM unavailable")
        analysis["status_detail"] = "; ".join(detail) if detail else "ok"
    return analysis


# ---------------------------------------------------------------------------
# Workbook formatting helpers
# ---------------------------------------------------------------------------
def _require_xlsxwriter():
    if xlsxwriter is None:
        raise RuntimeError(
            "xlsxwriter is required for DE Excel workbooks: "
            f"{_XLSXWRITER_IMPORT_ERROR}"
        )


def _new_workbook(path, title, subject=""):
    _require_xlsxwriter()
    wb = xlsxwriter.Workbook(
        str(path),
        {"strings_to_numbers": False, "strings_to_formulas": False,
         "strings_to_urls": False, "nan_inf_to_errors": False},
    )
    wb.set_properties({
        "title": str(title),
        "subject": str(subject),
        "author": "RTrans",
        "comments": "Generated by workflow/scripts/de_excel.py (issue #27)",
        "created": FIXED_WORKBOOK_CREATED,
    })
    return wb


def _make_formats(wb):
    header = wb.add_format({
        "bold": True, "border": 1, "align": "center", "valign": "vcenter",
        "text_wrap": True, "bg_color": "#F2F2F2",
    })
    text = wb.add_format({"valign": "vcenter"})
    text_wrap = wb.add_format({"valign": "vcenter", "text_wrap": True})
    na = wb.add_format({"italic": True, "font_color": "#808080"})
    num2 = wb.add_format({"num_format": "0.00", "valign": "vcenter"})
    num4 = wb.add_format({"num_format": "0.0000", "valign": "vcenter"})
    sci = wb.add_format({"num_format": "0.00E+00", "valign": "vcenter"})
    integer = wb.add_format({"num_format": "0", "valign": "vcenter"})
    title = wb.add_format({"bold": True, "font_size": 12})
    return {
        "header": header, "text": text, "text_wrap": text_wrap, "na": na,
        "num2": num2, "num4": num4, "sci": sci, "integer": integer, "title": title,
    }


def _write_cell(ws, row, col, value, fmt):
    if value is None:
        ws.write_string(row, col, "NA", fmt["na"])
    elif isinstance(value, bool):
        ws.write_boolean(row, col, value, fmt["text"])
    elif isinstance(value, (int, float)):
        if isinstance(value, float) and not math.isfinite(value):
            ws.write_string(row, col, "NA", fmt["na"])
        else:
            ws.write_number(row, col, value, fmt["num2"] if isinstance(value, float) else fmt["integer"])
    elif isinstance(value, str):
        if value.strip() == "" or value.strip().upper() in ("NA", "NAN"):
            ws.write_string(row, col, "NA", fmt["na"])
        else:
            ws.write_string(row, col, value, fmt["text"])
    elif isinstance(value, (list, tuple, dict)):
        ws.write_string(row, col, json.dumps(value, ensure_ascii=False, default=str), fmt["text_wrap"])
    else:
        ws.write_string(row, col, str(value), fmt["text"])


def _write_table(ws, headers, rows, fmt, *, numeric_formats=None,
                 freeze=(1, 0), autofilter=True, max_width=42):
    """Write a simple table with header row 1, freeze and autofilter."""
    numeric_formats = numeric_formats or {}
    for ci, h in enumerate(headers):
        ws.write_string(0, ci, str(h), fmt["header"])
    for ri, row in enumerate(rows, start=1):
        for ci, value in enumerate(row):
            col_name = headers[ci] if ci < len(headers) else ""
            f = dict(fmt)
            if col_name in numeric_formats:
                f["num2"] = numeric_formats[col_name]
            _write_cell(ws, ri, ci, value, f)
    last_row = max(0, len(rows))
    last_col = max(0, len(headers) - 1)
    if freeze is not None:
        ws.freeze_panes(*freeze)
    if autofilter and headers:
        ws.autofilter(0, 0, last_row, last_col)
    # Column widths from header/content (capped).
    for ci, h in enumerate(headers):
        width = max(10, min(max_width, len(str(h)) + 2))
        for row in rows[:200]:
            if ci < len(row) and row[ci] is not None:
                width = max(width, min(max_width, len(str(row[ci])) + 2))
        ws.set_column(ci, ci, width)
    return last_row


def _add_p_scale(ws, col, first_row, last_row):
    if last_row < first_row:
        return
    ws.conditional_format(first_row, col, last_row, col, {
        "type": "3_color_scale",
        "min_type": "num", "min_value": 0,
        "mid_type": "num", "mid_value": 0.05,
        "max_type": "num", "max_value": 1,
        "min_color": COLOR_P_MIN, "mid_color": COLOR_P_MID,
        "max_color": COLOR_P_MAX,
    })


def _add_cpm_scale(ws, col, first_row, last_row):
    if last_row < first_row:
        return
    ws.conditional_format(first_row, col, last_row, col, {
        "type": "3_color_scale",
        "min_type": "num", "min_value": 0,
        "mid_type": "percentile", "mid_value": 50,
        "max_type": "max",
        "min_color": COLOR_CPM_MIN, "mid_color": COLOR_CPM_MID,
        "max_color": COLOR_CPM_MAX,
    })


def _add_logcpm_bar(ws, col, first_row, last_row, max_value=9.0):
    if last_row < first_row:
        return
    ws.conditional_format(first_row, col, last_row, col, {
        "type": "data_bar",
        "bar_color": COLOR_LOGCPM_BAR,
        "min_type": "num", "min_value": 0,
        "max_type": "num", "max_value": max(1.0, float(max_value)),
    })


def _add_logfc_bars(ws, cells, budget, *, max_abs=None):
    """Direction-aware per-cell data bars (orange up / blue down).

    Returns (formatted_count, truncated_bool).  Mirrors legacy
    DE.results.to.Excel.py: orange bars for positive log2FC and blue bars for
    negative log2FC.
    """
    if budget <= 0:
        return 0, bool(cells)
    formatted = 0
    truncated = False
    for row, col, value in cells:
        if value is None or not isinstance(value, (int, float)) or not math.isfinite(value):
            continue
        if formatted >= budget:
            truncated = True
            break
        if value >= 0:
            hi = max(1.0, float(max_abs) if max_abs else 1.0, float(value))
            ws.conditional_format(row, col, row, col, {
                "type": "data_bar", "bar_color": COLOR_UP,
                "min_type": "num", "min_value": 0,
                "max_type": "num", "max_value": hi,
            })
        else:
            lo = min(-1.0, -float(max_abs) if max_abs else -1.0, float(value))
            ws.conditional_format(row, col, row, col, {
                "type": "data_bar", "bar_color": COLOR_DOWN,
                "min_type": "num", "min_value": lo,
                "max_type": "num", "max_value": 0,
            })
        formatted += 1
    return formatted, truncated


def _format_value_for_summary(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (dict, list, tuple)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True, default=str)
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return str(value)
    return value


def _manifest_methods(analysis):
    out = []
    for m in analysis["methods"]:
        out.append({
            "method_key": m["method_key"],
            "method_label": m["method_label"],
            "de_file": m["de_file"],
            "status": m["status"],
            "reason": m["reason"],
            "descriptive": m["descriptive"],
            "fallback": m["fallback"],
            "effect_column": m["effect_col"],
            "effect_units": "log2FC",
            "pvalue_column": m["pvalue_col"],
            "padj_column": m["padj_col"],
            "rows_total": m["rows_total"],
            "rows_written": m["rows_written"],
            "truncated": m["truncated"],
            "n_genes": m["n_genes"],
            "n_valid_pvalue": m["n_valid_pvalue"],
            "n_significant": m["n_significant"],
            "sheet_name": m["sheet_name"] if m["table"] is not None else None,
            "warnings": list(m["warnings"]),
        })
    return out


def _write_summary_sheet(wb, fmt, rows, *, sheet_name="Summary", freeze=(1, 0)):
    ws = wb.add_worksheet(sheet_name)
    headers = ["section", "key", "value", "status", "source"]
    _write_table(ws, headers, rows, fmt, freeze=freeze)
    ws.set_column(0, 0, 22)
    ws.set_column(1, 1, 32)
    ws.set_column(2, 2, 48)
    ws.set_column(3, 3, 24)
    ws.set_column(4, 4, 36)
    return ws


def _write_methods_sheet(wb, fmt, methods, *, sheet_name="Methods"):
    ws = wb.add_worksheet(sheet_name)
    headers = [
        "method_key", "method_label", "de_file", "status", "reason",
        "model_class", "effect_column", "effect_units", "direction",
        "direction_source", "direction_verified", "fallback",
        "rows_total", "rows_written", "truncated", "n_genes",
        "n_valid_pvalue", "n_significant", "sheet_name",
    ]
    rows = []
    for m in methods:
        is_desc = bool(m.get("descriptive")) or m.get("model_class") == "descriptive" or (
            m.get("method_key") == "two_sample_log2fc_only"
        )
        has_table = bool(m.get("sheet_name")) or m.get("status") == "ok"
        rows.append([
            m.get("method_key"), m.get("method_label"), m.get("de_file"),
            m.get("status"), m.get("reason"), m.get("model_class"),
            m.get("effect_column"), m.get("effect_units", "log2FC"),
            m.get("direction"), m.get("direction_source"),
            m.get("direction_verified"), m.get("fallback"),
            m.get("rows_total", 0) if has_table else "NA",
            m.get("rows_written", 0) if has_table else "NA",
            m.get("truncated", False) if has_table else "NA",
            m.get("n_genes", 0) if has_table else "NA",
            ("NA" if (not has_table or is_desc) else m.get("n_valid_pvalue", 0)),
            ("NA" if (not has_table or is_desc) else m.get("n_significant", 0)),
            m.get("sheet_name"),
        ])
    _write_table(ws, headers, rows, fmt)
    return ws


def _write_expression_sheets(wb, fmt, analysis, options, formatted_budget):
    """Write Expression_CPM, Expression_log2CPM and Sample_metadata sheets."""
    expr = analysis["expression"]
    warnings = analysis["warnings"]
    max_genes = options.get("max_genes")
    formatted_total = 0
    formatted_truncated = False
    expr_info = {
        "status": expr["status"],
        "source": expr["source"],
        "path": expr["path"],
        "reason": expr["reason"],
        "legacy_fallback": expr["legacy_fallback"],
        "n_genes": expr.get("n_genes", 0),
        "n_samples": expr.get("n_samples", 0),
        "samples": list(expr.get("samples") or []),
        "rows_written": 0,
        "truncated": False,
        "log2cpm_definition": LOG2CPM_DEFINITION,
    }
    if expr["status"].startswith("ok"):
        genes = sorted(expr["genes"])
        truncated = False
        if max_genes is not None and len(genes) > max_genes:
            genes = genes[:max_genes]
            truncated = True
            msg = (
                f"Expression sheets truncated to max_genes={max_genes} "
                f"of {len(expr['genes'])} genes"
            )
            warnings.append({"code": "max_genes_truncated", "severity": "info",
                             "message": msg, "details": {"sheet": "Expression"}})
        samples = expr["samples"]
        cpm_ws = wb.add_worksheet("Expression_CPM")
        headers = ["gene_id"] + samples
        rows = []
        for gene in genes:
            rows.append([gene] + list(expr["cpm"].get(gene, [None] * len(samples))))
        _write_table(cpm_ws, headers, rows, fmt)
        for ci in range(1, len(headers)):
            _add_cpm_scale(cpm_ws, ci, 1, len(rows))
        log_ws = wb.add_worksheet("Expression_log2CPM")
        log_rows = []
        for gene in genes:
            log_rows.append([gene] + list(expr["log2cpm"].get(gene, [None] * len(samples))))
        _write_table(log_ws, headers, log_rows, fmt)
        max_log = 0.0
        for row in log_rows:
            for v in row[1:]:
                if isinstance(v, (int, float)) and math.isfinite(v):
                    max_log = max(max_log, float(v))
        for ci in range(1, len(headers)):
            _add_logcpm_bar(log_ws, ci, 1, len(log_rows), max_value=max(9.0, max_log))
        expr_info["rows_written"] = len(genes)
        expr_info["truncated"] = truncated
    else:
        reason = expr["reason"] or "CPM source unavailable"
        for sheet_name in ("Expression_CPM", "Expression_log2CPM"):
            ws = wb.add_worksheet(sheet_name)
            _write_table(ws, ["gene_id", "status"], [["NA", f"NA: {reason}"]], fmt)

    # Sample metadata sheet
    ws = wb.add_worksheet("Sample_metadata")
    samples_table = analysis.get("samples_table")
    if isinstance(samples_table, dict) and samples_table.get("columns"):
        base_cols = list(samples_table["columns"])
        used = set(analysis.get("samples_used") or [])
        cpm_samples = set(expr.get("samples") or [])
        headers = base_cols + ["used_in_model", "in_cpm_matrix"]
        rows = []
        for rec in samples_table["rows"]:
            sname = rec.get("Sample names")
            row = [rec.get(c) for c in base_cols]
            if used:
                row.append("yes" if sname in used else "no")
            else:
                row.append("NA")
            if expr["status"].startswith("ok"):
                row.append("yes" if sname in cpm_samples else "no")
            else:
                row.append("NA")
            rows.append(row)
        _write_table(ws, headers, rows, fmt)
    else:
        _write_table(
            ws, ["Sample names", "status"],
            [["NA", "NA: samples metadata unavailable"]], fmt,
        )
    return expr_info, formatted_total, formatted_truncated


# ---------------------------------------------------------------------------
# Per-model workbook
# ---------------------------------------------------------------------------
def write_model_workbook(analysis, options, samples_path, out_dir, *,
                         workbook_name=WORKBOOK_FILENAME, config_path=None,
                         plan_path=None, root=None, plan=None):
    """Write the per-model DE/expression workbook and its manifest."""
    out_dir = clean_output_dir(out_dir)
    options = normalize_options(options)
    analysis["options"] = options
    if plan and isinstance(plan, dict) and not analysis.get("skipped_steps"):
        for sid, reason in sorted((plan.get("skip_reasons") or {}).items()):
            if isinstance(reason, dict):
                analysis["skipped_steps"].append({
                    "step": sid, "code": reason.get("code"),
                    "detail": reason.get("detail"),
                })
            else:
                analysis["skipped_steps"].append({"step": sid, "code": str(reason)})
    warnings = analysis["warnings"]
    fallbacks = analysis["fallbacks"]
    if samples_path is not None and analysis.get("samples_table") is None:
        try:
            analysis["samples_table"] = read_samples_table(samples_path)
        except Exception as exc:
            warnings.append({
                "code": "samples_metadata_invalid", "severity": "warning",
                "message": f"cannot read sample metadata: {exc}",
            })
    wb = _new_workbook(
        out_dir / workbook_name,
        title=f"RTrans DE workbook: {analysis['name']}",
        subject="modern DE and expression profiles (issue #27)",
    )
    fmt = _make_formats(wb)
    formatted_budget = options["max_formatted_cells"]
    formatted_total = 0
    formatted_truncated = False
    methods_for_sheet = []
    direction = analysis["design"]["direction"]
    direction_source = analysis["design"]["direction_source"]
    direction_verified = analysis["design"]["direction_verified"]

    # Summary rows
    summary_rows = []
    def add_summary(section, key, value, status="", source=""):
        summary_rows.append([
            section, key, _format_value_for_summary(value), status, source,
        ])
    add_summary("workbook", "schema_version", SCHEMA_VERSION, "ok", "de_excel.py")
    add_summary("workbook", "step", "de_excel", "ok", "de_excel.py")
    add_summary("model", "model", analysis["name"], analysis["status"], "config")
    add_summary("model", "slug", analysis["slug"], analysis["status"], "config")
    add_summary("model", "organism", analysis.get("organism"), "", "modern_de.manifest.json")
    add_summary("model", "model_class", analysis["model_class"], analysis["status_detail"] or "", "modern_de.manifest.json")
    add_summary("model", "method", analysis.get("method"), "", "modern_de.manifest.json")
    add_summary("model", "method_label", analysis.get("method_label"), "", "modern_de.manifest.json")
    add_summary("design", "design_formula", analysis["design"]["design_formula"], "", "modern_de.manifest.json")
    add_summary("design", "design_formula_used", analysis["design"]["design_formula_used"], "", "modern_de.manifest.json")
    add_summary("design", "formula_source", analysis["design"]["formula_source"], "", "modern_de.manifest.json")
    add_summary("design", "coefficient", analysis["design"]["coefficient"], "", "modern_de.manifest.json")
    add_summary("design", "limma_effect", analysis["design"]["limma_effect"], "", "modern_de.manifest.json")
    add_summary("design", "deseq2_coefficient", analysis["design"]["deseq2_coefficient"], "", "modern_de.manifest.json")
    add_summary("design", "deseq2_contrast", analysis["design"]["deseq2_contrast"], "", "modern_de.manifest.json")
    add_summary("design", "contrast", analysis["design"]["contrast_text"], "", "modern_de.manifest.json")
    add_summary("design", "reference_levels", analysis["design"]["reference_levels_text"], "", "modern_de.manifest.json")
    add_summary("design", "effect_description", analysis["design"]["effect_description"], "", "modern_de.manifest.json")
    add_summary("direction", "direction", direction, "verified" if direction_verified else "NA (not recorded)", direction_source or "")
    add_summary("direction", "direction_source", direction_source, "", "")
    add_summary("direction", "direction_verified", direction_verified, "", "")
    add_summary("direction", "coefficient_sign", analysis["design"]["coefficient_sign"], "", "modern_de.manifest.json")
    add_summary("direction", "effect_units", "log2FC", "", "")
    add_summary("thresholds", "padj_threshold", options["padj_threshold"], "", "config/de_excel")
    add_summary("thresholds", "lfc_threshold", options["lfc_threshold"], "", "config/de_excel")
    add_summary("thresholds", "significance_definition", SIGNIFICANCE_DEFINITION, "", "de_excel.py")
    add_summary("thresholds", "log2cpm_definition", LOG2CPM_DEFINITION, "", "de_excel.py")
    add_summary("options", "top_n", options["top_n"], "", "config/de_excel")
    add_summary("options", "max_genes", options["max_genes"], "", "config/de_excel")
    add_summary("options", "max_models", options["max_models"], "", "config/de_excel")
    add_summary("options", "max_formatted_cells", options["max_formatted_cells"], "", "config/de_excel")
    add_summary("counts", "counts_source", analysis.get("counts_source"), "", "modern_de.manifest.json")
    add_summary("counts", "counts_validation", analysis.get("counts_validation"), "", "modern_de.manifest.json")
    add_summary("counts", "counts_cache", analysis.get("counts_cache"), "", "modern_de.manifest.json")
    add_summary("counts", "legacy_cpm_alignment", analysis.get("legacy_cpm_alignment"), "", "modern_de.manifest.json")
    add_summary("counts", "n_genes_input", analysis.get("n_genes_input"), "", "modern_de.manifest.json")
    add_summary("counts", "n_genes_tested", analysis.get("n_genes_tested"), "", "modern_de.manifest.json")
    add_summary("counts", "samples_used", analysis.get("samples_used"), "", "modern_de.manifest.json")
    add_summary("counts", "features", analysis.get("features"), "", "modern_de.manifest.json")
    add_summary("counts", "gene_sets", analysis.get("gene_sets"), "", "modern_de.manifest.json")
    add_summary("fallbacks", "deseq2_shrinkage", analysis.get("deseq2_shrinkage"), "", "modern_de.manifest.json")
    add_summary("fallbacks", "two_sample_groups", analysis.get("two_sample_groups"), "", "modern_de.manifest.json")
    if analysis["model_class"] == "descriptive":
        add_summary("descriptive", "status", DESCRIPTIVE_NOTE, "descriptive; no p-values", "modern_de.manifest.json")
    expr = analysis["expression"]
    add_summary("expression", "status", expr["status"], "", "")
    add_summary("expression", "source", expr["source"], "", "")
    add_summary("expression", "path", expr["path"], "", "")
    add_summary("expression", "reason", expr["reason"], "", "")
    add_summary("expression", "legacy_cpm_fallback", expr["legacy_fallback"], "", "")
    add_summary("expression", "n_genes", expr.get("n_genes"), "", "")
    add_summary("expression", "n_samples", expr.get("n_samples"), "", "")
    add_summary("expression", "samples", expr.get("samples"), "", "")
    add_summary("expression", "log2cpm_definition", LOG2CPM_DEFINITION, "", "de_excel.py")
    for m in analysis["methods"]:
        add_summary(
            "method", m["method_key"],
            f"{m['status']}: {m['reason']}" if m["reason"] else m["status"],
            m["status"], m["de_file"] or "",
        )
    for sk in analysis.get("skipped_steps") or []:
        add_summary("skipped_step", sk.get("step"), sk.get("detail"), sk.get("code") or "", "analysis_plan")
    for f in fallbacks:
        add_summary("fallback", f.get("code"), f.get("message"), "fallback", "de_excel.py")
    for w in warnings:
        add_summary("warning", w.get("code"), w.get("message"), w.get("severity", "warning"), "de_excel.py")
    add_summary("provenance", "config", config_path, "", "config")
    add_summary("provenance", "samples", samples_path, "", "config/samples")
    add_summary("provenance", "plan", plan_path, "", "analysis_plan")
    add_summary("provenance", "modern_de_manifest", analysis["manifest_path"], "", "modern_de")
    add_summary("provenance", "workbook", out_dir / workbook_name, "", "de_excel")
    add_summary("provenance", "manifest", out_dir / MANIFEST_FILENAME, "", "de_excel")
    add_summary("provenance", "legacy_cpm", expr.get("path") if expr.get("legacy_fallback") else None, "", "legacy prepare")
    _write_summary_sheet(wb, fmt, summary_rows)

    # DE method sheets
    for m in analysis["methods"]:
        if m["table"] is None:
            continue
        table = m["table"]
        columns = list(table["columns"])
        rows_all = list(table["rows"])
        max_genes = options.get("max_genes")
        truncated = False
        if max_genes is not None and len(rows_all) > max_genes:
            rows_all = rows_all[:max_genes]
            truncated = True
            warnings.append({
                "code": "max_genes_truncated", "severity": "info",
                "message": f"{m['method_key']} sheet truncated to max_genes={max_genes} "
                           f"of {table['n_rows_total']} rows",
                "details": {"sheet": m["sheet_name"]},
            })
        m["rows_written"] = len(rows_all)
        m["truncated"] = truncated
        sheet_name = m["sheet_name"]
        ws = wb.add_worksheet(sheet_name)
        if m["descriptive"]:
            method_status = "descriptive; no p-values"
        elif m["fallback"]:
            method_status = f"fallback: {m['method_label']}"
        else:
            method_status = f"inferential: {m['method_label']}"
        headers = ["method_status"] + columns
        if not m["descriptive"]:
            headers = headers + ["significant"]
        for ci, h in enumerate(headers):
            ws.write_string(0, ci, str(h), fmt["header"])
        effect_col = table["effect_col"]
        effect_ci = headers.index(effect_col) if effect_col in headers else None
        p_cols = []
        for c in (table["pvalue_col"], table["padj_col"]):
            if c and c in headers and not m["descriptive"]:
                p_cols.append(headers.index(c))
        effect_cells = []
        col_max_abs = 0.0
        for ri, rec in enumerate(rows_all, start=1):
            ws.write_string(ri, 0, method_status, fmt["text_wrap"])
            for ci, col in enumerate(columns, start=1):
                value = rec.get(col)
                if col in (effect_col,):
                    f = dict(fmt)
                    f["num2"] = fmt["num2"]
                    _write_cell(ws, ri, ci, value, f)
                    if isinstance(value, (int, float)) and math.isfinite(value):
                        effect_cells.append((ri, ci, float(value)))
                        col_max_abs = max(col_max_abs, abs(float(value)))
                elif col in (table["pvalue_col"], table["padj_col"]):
                    _write_cell(ws, ri, ci, value, {"text": fmt["text"], "na": fmt["na"],
                                                    "num2": fmt["sci"], "sci": fmt["sci"],
                                                    "num4": fmt["sci"], "integer": fmt["integer"]})
                else:
                    _write_cell(ws, ri, ci, value, fmt)
            if not m["descriptive"]:
                sig = row_is_significant(rec, options["padj_threshold"], options["lfc_threshold"])
                ws.write_string(ri, len(headers) - 1, "yes" if sig else "no", fmt["text"])
        last_row = len(rows_all)
        ws.freeze_panes(1, 0)
        ws.autofilter(0, 0, last_row, len(headers) - 1)
        for ci, h in enumerate(headers):
            width = max(10, min(42, len(str(h)) + 2))
            if h in ("gene_id",):
                width = 18
            elif h in ("symbol",):
                width = 14
            elif h in ("biotype",):
                width = 16
            elif h in ("method_status",):
                width = 34
            elif h in ("significant",):
                width = 12
            else:
                for rec in rows_all[:100]:
                    v = rec.get(h)
                    if v is not None:
                        width = max(width, min(42, len(str(v)) + 2))
            ws.set_column(ci, ci, width)
        if effect_ci is not None:
            remaining = max(0, formatted_budget - formatted_total)
            used, trunc = _add_logfc_bars(ws, effect_cells, remaining, max_abs=col_max_abs)
            formatted_total += used
            formatted_truncated = formatted_truncated or trunc
        for ci in p_cols:
            _add_p_scale(ws, ci, 1, last_row)
        methods_for_sheet.append({
            "method_key": m["method_key"], "method_label": m["method_label"],
            "de_file": m["de_file"], "status": m["status"], "reason": m["reason"],
            "model_class": analysis["model_class"],
            "effect_column": table["effect_col"], "effect_units": "log2FC",
            "direction": direction, "direction_source": direction_source,
            "direction_verified": direction_verified, "fallback": m["fallback"],
            "rows_total": table["n_rows_total"], "rows_written": m["rows_written"],
            "truncated": m["truncated"], "n_genes": m["n_genes"],
            "n_valid_pvalue": m["n_valid_pvalue"], "n_significant": m["n_significant"],
            "sheet_name": sheet_name,
        })
    # Methods sheet includes all candidate methods (including missing/not requested)
    seen_keys = {x["method_key"] for x in methods_for_sheet}
    for m in analysis["methods"]:
        if m["method_key"] in seen_keys:
            continue
        methods_for_sheet.append({
            "method_key": m["method_key"], "method_label": m["method_label"],
            "de_file": m["de_file"], "status": m["status"], "reason": m["reason"],
            "model_class": analysis["model_class"],
            "effect_column": m["effect_col"], "effect_units": "log2FC",
            "direction": direction, "direction_source": direction_source,
            "direction_verified": direction_verified, "fallback": m["fallback"],
            "rows_total": 0, "rows_written": 0, "truncated": False,
            "n_genes": 0, "n_valid_pvalue": 0, "n_significant": 0,
            "sheet_name": None,
        })
    _write_methods_sheet(wb, fmt, methods_for_sheet)

    expr_info, expr_formatted_total, expr_formatted_truncated = _write_expression_sheets(
        wb, fmt, analysis, options, formatted_budget - formatted_total
    )
    formatted_total += expr_formatted_total
    formatted_truncated = formatted_truncated or expr_formatted_truncated
    if formatted_truncated:
        warnings.append({
            "code": "formatted_cells_truncated", "severity": "info",
            "message": f"direction-aware log2FC data bars capped at "
                       f"max_formatted_cells={formatted_budget}",
        })
    truncated_sheets = [
        m["sheet_name"] for m in analysis["methods"] if m.get("truncated") and m.get("sheet_name")
    ]
    if expr_info.get("truncated"):
        truncated_sheets.extend(["Expression_CPM", "Expression_log2CPM"])
    if formatted_truncated:
        truncated_sheets.append("direction_aware_data_bars")
    limits_info = {
        "max_genes": options.get("max_genes"),
        "max_models": options.get("max_models"),
        "max_formatted_cells": int(formatted_budget),
        "top_n": list(options.get("top_n") or []),
        "applied": {
            "max_genes": any(
                options.get("max_genes") is not None
                and m.get("truncated") for m in analysis["methods"]
            ) or bool(expr_info.get("truncated")),
            "max_models": False,
            "max_formatted_cells": bool(formatted_truncated),
        },
        "truncated": bool(truncated_sheets),
        "truncated_sheets": truncated_sheets,
        "truncated_warning_codes": [
            w.get("code") for w in warnings if "truncated" in str(w.get("code"))
        ],
        "formatted_cells": {
            "limit": int(formatted_budget),
            "formatted": int(formatted_total),
            "truncated": bool(formatted_truncated),
        },
    }
    # Append truncation/warnings that were generated during sheet writing to Summary
    # (re-write Summary? simpler: add warning rows at end of Summary sheet)
    summary_ws = wb.get_worksheet_by_name("Summary")
    if summary_ws is not None:
        next_row = len(summary_rows) + 1
        for w in warnings:
            if w.get("code") in ("max_genes_truncated", "formatted_cells_truncated"):
                vals = ["warning", w.get("code"), w.get("message"), w.get("severity", "warning"), "de_excel.py"]
                for ci, val in enumerate(vals):
                    _write_cell(summary_ws, next_row, ci, val, fmt)
                next_row += 1
        limits_vals = [
            "limits", "truncation_summary",
            f"truncated={limits_info['truncated']}; sheets={','.join(truncated_sheets) or 'none'}; "
            f"max_genes={options.get('max_genes')}; max_models={options.get('max_models')}; "
            f"max_formatted_cells={formatted_budget}; formatted={formatted_total}",
            "truncated" if limits_info["truncated"] else "within_limits",
            "de_excel.py",
        ]
        for ci, val in enumerate(limits_vals):
            _write_cell(summary_ws, next_row, ci, val, fmt)
        next_row += 1
        summary_ws.autofilter(0, 0, next_row - 1, 4)
    wb.close()

    workbook_path = out_dir / workbook_name
    manifest_path = out_dir / MANIFEST_FILENAME
    files = [workbook_name]
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": "de_excel",
        "scope": "model",
        "model": analysis["name"],
        "slug": analysis["slug"],
        "organism": analysis.get("organism"),
        "status": analysis["status"],
        "status_detail": analysis["status_detail"],
        "model_class": analysis["model_class"],
        "method": analysis.get("method"),
        "method_label": analysis.get("method_label"),
        "workbook": workbook_name,
        "files": files,
        "file_sizes": {workbook_name: _file_size(workbook_path)},
        "thresholds": {
            "padj_threshold": options["padj_threshold"],
            "lfc_threshold": options["lfc_threshold"],
            "significance_definition": SIGNIFICANCE_DEFINITION,
        },
        "options": options,
        "design": analysis["design"],
        "direction": direction,
        "direction_source": direction_source,
        "direction_verified": direction_verified,
        "effect_units": "log2FC",
        "descriptive": analysis["model_class"] == "descriptive",
        "descriptive_note": DESCRIPTIVE_NOTE if analysis["model_class"] == "descriptive" else None,
        "methods": _manifest_methods(analysis),
        "missing_methods": analysis["missing_methods"],
        "counts_validation": analysis.get("counts_validation"),
        "counts_cache": analysis.get("counts_cache"),
        "counts_source": analysis.get("counts_source"),
        "legacy_cpm_alignment": analysis.get("legacy_cpm_alignment"),
        "deseq2_shrinkage": analysis.get("deseq2_shrinkage"),
        "two_sample_groups": analysis.get("two_sample_groups"),
        "n_genes_input": analysis.get("n_genes_input"),
        "n_genes_tested": analysis.get("n_genes_tested"),
        "samples_used": analysis.get("samples_used"),
        "features": analysis.get("features"),
        "gene_sets": analysis.get("gene_sets"),
        "expression": expr_info,
        "legacy_cpm_fallback": bool(expr_info.get("legacy_fallback")),
        "skipped_steps": analysis.get("skipped_steps") or [],
        "warnings": warnings,
        "fallbacks": fallbacks,
        "formatted_cells": {
            "max_formatted_cells": formatted_budget,
            "formatted": formatted_total,
            "truncated": formatted_truncated,
        },
        "limits": limits_info,
        "truncation": {
            "truncated_sheets": truncated_sheets,
            "truncated_warning_codes": limits_info["truncated_warning_codes"],
            "formatted_cells_truncated": bool(formatted_truncated),
            "any_truncated": bool(limits_info["truncated"]),
        },
        "provenance": {
            "config": str(config_path) if config_path else None,
            "samples": str(samples_path) if samples_path else None,
            "plan": str(plan_path) if plan_path else None,
            "modern_de_manifest": analysis["manifest_path"],
            "legacy_cpm": expr.get("path") if expr.get("legacy_fallback") else None,
            "legacy_prepare_manifest": expr.get("prepare_manifest"),
            "workbook": str(workbook_path),
            "manifest": str(manifest_path),
            "root": str(root) if root else None,
        },
    }
    write_json_atomic(manifest_path, manifest)
    return {
        "manifest": manifest,
        "manifest_path": str(manifest_path),
        "workbook_path": str(workbook_path),
        "analysis": analysis,
    }


# ---------------------------------------------------------------------------
# Joint workbook
# ---------------------------------------------------------------------------
def _method_instances(model_analyses, options):
    """Return active inferential/descriptive method instances in stable order."""
    inferential = []
    descriptive = []
    for a in model_analyses:
        if a.get("status") != "ok":
            continue
        for m in a.get("methods", []):
            if m.get("table") is None:
                continue
            if m.get("status") != "ok":
                continue
            item = {
                "model": a["name"], "slug": a["slug"],
                "model_class": a["model_class"],
                "method_key": m["method_key"],
                "method_label": m["method_label"],
                "de_file": m["de_file"],
                "fallback": m["fallback"],
                "descriptive": m["descriptive"],
                "direction": a["design"]["direction"],
                "direction_source": a["design"]["direction_source"],
                "direction_verified": a["design"]["direction_verified"],
                "effect_col": m["effect_col"],
                "pvalue_col": m["pvalue_col"],
                "padj_col": m["padj_col"],
                "table": m["table"],
                "n_genes": m["n_genes"],
                "n_valid_pvalue": m["n_valid_pvalue"],
                "n_significant": m["n_significant"],
                "status": m["status"],
                "reason": m["reason"],
            }
            if a["model_class"] == "inferential" and not m["descriptive"]:
                inferential.append(item)
            elif m["descriptive"] or a["model_class"] == "descriptive":
                descriptive.append(item)
    return inferential, descriptive


def _build_ranking(inferential_instances, options):
    """Build deterministic significance ranking and exclusion accounting."""
    padj_thr = options["padj_threshold"]
    lfc_thr = options["lfc_threshold"]
    per_gene = {}
    all_genes = set()
    for inst in inferential_instances:
        key = f"{inst['slug']}:{inst['method_key']}"
        for rec in inst["table"]["rows"]:
            gid = rec["_gene_id"]
            all_genes.add(gid)
            g = per_gene.setdefault(gid, {
                "gene_id": gid,
                "symbol": None,
                "methods_present": set(),
                "methods_valid": set(),
                "significant_models": set(),
                "significant_methods": set(),
                "padj_values": [],
                "abs_effects": [],
                "method_values": {},
            })
            g["methods_present"].add(key)
            sym = rec.get("symbol")
            if g["symbol"] is None and isinstance(sym, str) and sym.strip():
                g["symbol"] = sym.strip()
            effect = rec.get("_effect")
            padj = rec.get("_padj")
            valid = row_has_valid_inferential_stats(rec)
            if valid:
                g["methods_valid"].add(key)
                g["padj_values"].append(float(padj))
                g["abs_effects"].append(abs(float(effect)))
            sig = row_is_significant(rec, padj_thr, lfc_thr)
            if sig:
                g["significant_models"].add(inst["slug"])
                g["significant_methods"].add(key)
            g["method_values"][key] = {
                "log2FC": float(effect) if effect is not None else None,
                "padj": float(padj) if padj is not None else None,
                "valid": valid,
                "significant": sig,
            }
    valid_genes = [gid for gid, g in per_gene.items() if g["methods_valid"]]
    excluded_no_valid = sorted(
        [gid for gid in all_genes if gid not in set(valid_genes)]
    )
    significant_genes = [
        gid for gid in valid_genes
        if per_gene[gid]["significant_methods"]
    ]
    def rank_key(gid):
        g = per_gene[gid]
        min_padj = min(g["padj_values"]) if g["padj_values"] else float("inf")
        max_abs = max(g["abs_effects"]) if g["abs_effects"] else 0.0
        return (
            -len(g["significant_models"]),
            -len(g["significant_methods"]),
            min_padj,
            -max_abs,
            gid,
        )
    significant_genes.sort(key=rank_key)
    ranked = []
    for idx, gid in enumerate(significant_genes, start=1):
        g = per_gene[gid]
        ranked.append({
            "rank": idx,
            "gene_id": gid,
            "symbol": g["symbol"],
            "n_models_significant": len(g["significant_models"]),
            "n_methods_significant": len(g["significant_methods"]),
            "min_padj": min(g["padj_values"]) if g["padj_values"] else None,
            "max_abs_log2FC": max(g["abs_effects"]) if g["abs_effects"] else None,
            "significant_models": ";".join(sorted(g["significant_models"])),
            "significant_methods": ";".join(sorted(g["significant_methods"])),
            "method_values": g["method_values"],
            "valid": g["methods_valid"],
            "present": g["methods_present"],
        })
    return {
        "per_gene": per_gene,
        "all_genes": sorted(all_genes),
        "valid_genes": valid_genes,
        "excluded_no_valid": excluded_no_valid,
        "ranked": ranked,
        "counts": {
            "genes_inferential_seen": len(all_genes),
            "genes_with_valid_inferential_pvalue": len(valid_genes),
            "genes_significant_ranked": len(significant_genes),
            "genes_excluded_no_valid_pvalue": len(excluded_no_valid),
            "genes_valid_not_significant": len(valid_genes) - len(significant_genes),
        },
    }


def _sheet_name_for_top(n):
    return f"Top_{int(n)}"


def _add_top_sheet(wb, fmt, n, ranked, inferential_instances, options,
                   formatted_budget, formatted_total):
    effective_limit = n
    capped_by_max_genes = False
    max_genes = options.get("max_genes")
    if max_genes is not None and effective_limit > max_genes:
        effective_limit = max_genes
        capped_by_max_genes = True
    rows = ranked[:effective_limit]
    ws = wb.add_worksheet(_sheet_name_for_top(n))
    method_keys = [f"{inst['slug']}:{inst['method_key']}" for inst in inferential_instances]
    headers = [
        "rank", "gene_id", "symbol", "n_models_significant",
        "n_methods_significant", "min_padj", "max_abs_log2FC",
        "significant_models", "significant_methods",
    ]
    for key in method_keys:
        headers.append(f"{key}:log2FC")
        headers.append(f"{key}:padj")
    for ci, h in enumerate(headers):
        ws.write_string(0, ci, h, fmt["header"])
    p_cols = [headers.index("min_padj")] if "min_padj" in headers else []
    logfc_cells = []
    col_max_abs = 0.0
    for ri, item in enumerate(rows, start=1):
        ws.write_number(ri, 0, item["rank"], fmt["integer"])
        ws.write_string(ri, 1, item["gene_id"], fmt["text"])
        _write_cell(ws, ri, 2, item["symbol"], fmt)
        ws.write_number(ri, 3, item["n_models_significant"], fmt["integer"])
        ws.write_number(ri, 4, item["n_methods_significant"], fmt["integer"])
        _write_cell(ws, ri, 5, item["min_padj"], {**fmt, "num2": fmt["sci"]})
        _write_cell(ws, ri, 6, item["max_abs_log2FC"], fmt)
        _write_cell(ws, ri, 7, item["significant_models"], fmt)
        _write_cell(ws, ri, 8, item["significant_methods"], fmt)
        ci = 9
        for key in method_keys:
            mv = item["method_values"].get(key, {})
            lfc = mv.get("log2FC")
            padj = mv.get("padj")
            _write_cell(ws, ri, ci, lfc, fmt)
            if isinstance(lfc, (int, float)) and math.isfinite(lfc):
                logfc_cells.append((ri, ci, float(lfc)))
                col_max_abs = max(col_max_abs, abs(float(lfc)))
            ci += 1
            _write_cell(ws, ri, ci, padj, {**fmt, "num2": fmt["sci"]})
            if padj is not None and isinstance(padj, (int, float)):
                p_cols.append(ci)
            ci += 1
    last_row = len(rows)
    ws.freeze_panes(1, 0)
    ws.autofilter(0, 0, last_row, len(headers) - 1)
    for ci, h in enumerate(headers):
        width = max(10, min(44, len(str(h)) + 2))
        if h in ("gene_id",):
            width = 18
        elif h in ("symbol",):
            width = 14
        elif h in ("significant_models", "significant_methods"):
            width = 32
        ws.set_column(ci, ci, width)
    for ci in sorted(set(p_cols)):
        _add_p_scale(ws, ci, 1, last_row)
    remaining = max(0, formatted_budget - formatted_total)
    used, trunc = _add_logfc_bars(ws, logfc_cells, remaining, max_abs=col_max_abs)
    formatted_total += used
    n_passing = len(ranked)
    if n_passing == 0:
        status = "empty: 0 genes pass significance thresholds (descriptive-only models are not ranked)"
    elif len(rows) < effective_limit:
        status = f"fewer genes than requested: wrote {len(rows)} of {n_passing} passing genes"
    elif len(rows) < n:
        status = f"fewer genes than requested: wrote {len(rows)} of {n} (capped by max_genes)"
    elif n_passing > len(rows):
        status = f"truncated: wrote top {len(rows)} of {n_passing} passing genes"
    else:
        status = f"ok: wrote {len(rows)} passing genes"
    return {
        "requested_top_n": n,
        "sheet_name": _sheet_name_for_top(n),
        "effective_limit": effective_limit,
        "capped_by_max_genes": capped_by_max_genes,
        "n_passing": n_passing,
        "rows_written": len(rows),
        "truncated": n_passing > len(rows),
        "status": status,
    }, formatted_total, trunc


def write_joint_workbook(models, options, samples_path, results_dir, out_dir, *,
                         root=None, config_path=None, plan_path=None,
                         legacy_cpm=None, legacy_prepare_manifest=None,
                         expected_organism=None, workbook_name=WORKBOOK_FILENAME,
                         plan=None):
    """Write the joint multi-model workbook and its manifest."""
    options = normalize_options(options)
    out_dir = clean_output_dir(out_dir)
    results_dir = Path(results_dir)
    warnings = []
    fallbacks = []
    raw_models = list(models or [])
    models = []
    for m in raw_models:
        if isinstance(m, str):
            models.append({"name": m, "slug": m})
        elif isinstance(m, dict):
            name = _scalar(m.get("name")) or _scalar(m.get("slug"))
            slug = _scalar(m.get("slug")) or name
            if not name or not slug:
                raise ValueError("model entry must have non-empty name and slug")
            models.append({"name": name, "slug": slug})
        else:
            raise ValueError("model entries must be mappings with name/slug")
    configured_slugs = [str(m["slug"]) for m in models]
    max_models = options.get("max_models")
    included_models = models if max_models is None else models[:max_models]
    excluded_models = [] if max_models is None else models[max_models:]
    if excluded_models:
        excluded_slugs = [str(m["slug"]) for m in excluded_models if isinstance(m, dict)]
        warnings.append({
            "code": "max_models_truncated", "severity": "info",
            "message": f"joint workbook limited to max_models={max_models}; excluded: "
                       + ", ".join(excluded_slugs),
            "details": {"included": [str(m["slug"]) for m in included_models],
                        "excluded": excluded_slugs},
        })
    analyses = []
    for entry in included_models:
        analysis = analyze_model(
            entry, results_dir, options, root=root, samples_path=samples_path,
            legacy_cpm=legacy_cpm, legacy_prepare_manifest=legacy_prepare_manifest,
            expected_organism=expected_organism, strict=False, plan=plan,
            config_path=config_path,
        )
        analyses.append(analysis)
        warnings.extend(analysis.get("warnings") or [])
        fallbacks.extend(analysis.get("fallbacks") or [])
    samples_table = None
    if samples_path is not None:
        try:
            samples_table = read_samples_table(samples_path)
        except Exception as exc:
            warnings.append({
                "code": "samples_metadata_invalid", "severity": "warning",
                "message": f"cannot read sample metadata: {exc}",
            })
    inferential, descriptive = _method_instances(analyses, options)
    ranking = _build_ranking(inferential, options)
    ranked = ranking["ranked"]
    counts = ranking["counts"]

    # Direction comparability warning
    directions = sorted({
        inst["direction"] for inst in inferential if inst.get("direction")
    })
    if len(directions) > 1:
        warnings.append({
            "code": "multiple_directions",
            "severity": "warning",
            "message": "inferential methods test different directions; every "
                       "model/method column is labelled with its own direction: "
                       + "; ".join(directions),
            "details": {"directions": directions},
        })
    if not inferential:
        warnings.append({
            "code": "no_inferential_models",
            "severity": "info",
            "message": "no active inferential DE methods: significance ranking and "
                       "top-N sheets are empty; descriptive two-sample models are "
                       "shown separately with 'descriptive; no p-values'",
        })
    max_genes_opt = options.get("max_genes")
    if max_genes_opt is not None:
        capped_top = [n for n in options["top_n"] if n > max_genes_opt]
        if capped_top:
            warnings.append({
                "code": "max_genes_truncated",
                "severity": "info",
                "message": "Top-N sheets capped by max_genes="
                           f"{max_genes_opt}: " + ", ".join(f"Top_{n}" for n in capped_top),
                "details": {"sheets": [f"Top_{n}" for n in capped_top]},
            })
        profile_cap = min(max(options["top_n"]) if options["top_n"] else 0, max_genes_opt)
        if len(ranked) > profile_cap:
            warnings.append({
                "code": "max_genes_truncated",
                "severity": "info",
                "message": "LogFC_inferential/Padj_inferential/CPM_profiles/log2CPM_profiles "
                           f"truncated to max_genes={max_genes_opt} of {len(ranked)} ranked genes",
                "details": {"sheets": ["LogFC_inferential", "Padj_inferential",
                                        "CPM_profiles", "log2CPM_profiles"]},
            })
        if len(ranking["excluded_no_valid"]) > max_genes_opt:
            warnings.append({
                "code": "max_genes_truncated",
                "severity": "info",
                "message": "Excluded_genes truncated to max_genes="
                           f"{max_genes_opt} of {len(ranking['excluded_no_valid'])} genes",
                "details": {"sheets": ["Excluded_genes"]},
            })

    wb = _new_workbook(
        out_dir / workbook_name,
        title="RTrans joint DE workbook",
        subject="multi-model DE summaries, top-N genes and expression profiles (issue #27)",
    )
    fmt = _make_formats(wb)
    formatted_budget = options["max_formatted_cells"]
    formatted_total = 0
    formatted_truncated = False
    summary_rows = []
    def add_summary(section, key, value, status="", source=""):
        summary_rows.append([section, key, _format_value_for_summary(value), status, source])
    add_summary("workbook", "schema_version", SCHEMA_VERSION, "ok", "de_excel.py")
    add_summary("workbook", "step", "de_excel", "ok", "de_excel.py")
    add_summary("workbook", "scope", "joint", "ok", "de_excel.py")
    add_summary("thresholds", "padj_threshold", options["padj_threshold"], "", "config/de_excel")
    add_summary("thresholds", "lfc_threshold", options["lfc_threshold"], "", "config/de_excel")
    add_summary("thresholds", "significance_definition", SIGNIFICANCE_DEFINITION, "", "de_excel.py")
    add_summary("thresholds", "ranking_definition", RANKING_DEFINITION, "", "de_excel.py")
    add_summary("options", "top_n", options["top_n"], "", "config/de_excel")
    add_summary("options", "max_genes", options["max_genes"], "", "config/de_excel")
    add_summary("options", "max_models", options["max_models"], "", "config/de_excel")
    add_summary("options", "max_formatted_cells", options["max_formatted_cells"], "", "config/de_excel")
    add_summary("policy", "log2cpm_definition", LOG2CPM_DEFINITION, "", "de_excel.py")
    add_summary("policy", "cpm_source_policy", CPM_SOURCE_POLICY, "", "de_excel.py")
    add_summary("policy", "direction_policy", DIRECTION_POLICY, "", "de_excel.py")
    add_summary("policy", "descriptive_policy", DESCRIPTIVE_NOTE, "", "de_excel.py")
    add_summary("models", "configured", configured_slugs, "", "config")
    add_summary("models", "included", [a["slug"] for a in analyses], "", "")
    add_summary("models", "excluded_by_max_models",
                [str(m.get("slug")) for m in excluded_models if isinstance(m, dict)], "", "")
    add_summary("models", "n_inferential",
                sum(1 for a in analyses if a["model_class"] == "inferential"), "", "")
    add_summary("models", "n_descriptive",
                sum(1 for a in analyses if a["model_class"] == "descriptive"), "", "")
    add_summary("models", "n_unavailable",
                sum(1 for a in analyses if a["model_class"] == "unavailable"), "", "")
    add_summary("ranking", "genes_inferential_seen", counts["genes_inferential_seen"], "", "")
    add_summary("ranking", "genes_with_valid_inferential_pvalue",
                counts["genes_with_valid_inferential_pvalue"], "", "")
    add_summary("ranking", "genes_significant_ranked", counts["genes_significant_ranked"], "", "")
    add_summary("ranking", "genes_excluded_no_valid_pvalue",
                counts["genes_excluded_no_valid_pvalue"], "", "Excluded_genes")
    add_summary("ranking", "genes_valid_not_significant",
                counts["genes_valid_not_significant"], "", "")
    for w in warnings:
        add_summary("warning", w.get("code"), w.get("message"), w.get("severity", "warning"), "de_excel.py")
    for f in fallbacks:
        add_summary("fallback", f.get("code"), f.get("message"), "fallback", "de_excel.py")
    add_summary("provenance", "config", config_path, "", "config")
    add_summary("provenance", "samples", samples_path, "", "config/samples")
    add_summary("provenance", "plan", plan_path, "", "analysis_plan")
    add_summary("provenance", "results_dir", results_dir, "", "")
    add_summary("provenance", "workbook", out_dir / workbook_name, "", "de_excel")
    add_summary("provenance", "manifest", out_dir / MANIFEST_FILENAME, "", "de_excel")
    add_summary("provenance", "modern_de_manifests",
                [a["manifest_path"] for a in analyses], "", "modern_de")
    summary_ws = _write_summary_sheet(wb, fmt, summary_rows)

    # Models sheet
    models_ws = wb.add_worksheet("Models")
    model_headers = [
        "model", "slug", "included", "model_class", "method", "method_label",
        "de_file", "effect_column", "effect_units", "direction",
        "direction_source", "direction_verified", "significance_status",
        "n_genes", "n_significant", "cpm_source", "cpm_status",
        "legacy_cpm_fallback", "status", "status_detail", "reason",
        "manifest_path", "de_excel_workbook",
    ]
    model_rows = []
    for a in analyses:
        primary = next((m for m in a["methods"] if m["table"] is not None and m["status"] == "ok"), None)
        if a["model_class"] == "descriptive":
            sig_status = "not applicable (descriptive; no p-values)"
            n_sig = "NA"
        elif a["model_class"] == "inferential":
            sig_status = "ok (padj and |log2FC| thresholds)"
            n_sig = len({
                rec["_gene_id"] for m in a["methods"]
                if m["table"] is not None and m["status"] == "ok" and not m["descriptive"]
                for rec in m["table"]["rows"]
                if row_is_significant(rec, options["padj_threshold"], options["lfc_threshold"])
            })
        else:
            sig_status = "not available (model unavailable)"
            n_sig = "NA"
        model_rows.append([
            a["name"], a["slug"], True, a["model_class"], a.get("method"),
            a.get("method_label"),
            primary["de_file"] if primary else None,
            primary["effect_col"] if primary else None, "log2FC",
            a["design"]["direction"], a["design"]["direction_source"],
            a["design"]["direction_verified"], sig_status,
            len({rec["_gene_id"] for m in a["methods"]
                 if m["table"] is not None and m["status"] == "ok"
                 for rec in m["table"]["rows"]}) if a["status"] == "ok" else "NA",
            n_sig,
            a["expression"].get("source"), a["expression"].get("status"),
            bool(a["expression"].get("legacy_fallback")),
            a["status"], a["status_detail"], a["reason"],
            a["manifest_path"],
            str(results_dir / "models" / a["slug"] / "de_excel" / workbook_name),
        ])
    for entry in excluded_models:
        if not isinstance(entry, dict):
            continue
        model_rows.append([
            entry.get("name"), entry.get("slug"), False, "excluded", None, None,
            None, None, None, None, None, None,
            "not evaluated (excluded by max_models)", "NA", "NA",
            None, "not_read", False, "excluded_by_max_models",
            f"excluded by de_excel.max_models={max_models}", None,
            str(results_dir / "models" / entry.get("slug") / "modern" / "modern_de.manifest.json"),
            None,
        ])
    _write_table(models_ws, model_headers, model_rows, fmt)

    # Methods sheet (all candidate methods for included models)
    method_rows = []
    for a in analyses:
        for m in a["methods"]:
            if a["model_class"] == "descriptive":
                sig_status = "not applicable (descriptive; no p-values)"
            elif m["status"] == "ok" and not m["descriptive"]:
                sig_status = "ok (padj and |log2FC| thresholds)"
            else:
                sig_status = "not available"
            is_desc = a["model_class"] == "descriptive" or m["descriptive"]
            has_table = m["table"] is not None and m["status"] == "ok"
            method_rows.append([
                a["name"], a["slug"], a["model_class"], m["method_key"],
                m["method_label"], m["de_file"], m["status"], m["reason"],
                m["fallback"], m["effect_col"], "log2FC",
                a["design"]["direction"], a["design"]["direction_source"],
                a["design"]["direction_verified"],
                m["n_genes"] if has_table else "NA",
                ("NA" if (not has_table or is_desc) else m["n_valid_pvalue"]),
                ("NA" if (not has_table or is_desc) else m["n_significant"]),
                sig_status,
                m["rows_total"] if has_table else "NA",
                m["truncated"] if has_table else "NA",
            ])
    method_headers = [
        "model", "slug", "model_class", "method_key", "method_label",
        "de_file", "status", "reason", "fallback", "effect_column",
        "effect_units", "direction", "direction_source", "direction_verified",
        "n_genes", "n_valid_pvalue", "n_significant", "significance_status",
        "rows_written", "truncated",
    ]
    methods_ws = wb.add_worksheet("Methods")
    _write_table(methods_ws, method_headers, method_rows, fmt)

    # Top-N sheets
    top_status_rows = []
    top_meta = []
    for n in options["top_n"]:
        meta, formatted_total, trunc = _add_top_sheet(
            wb, fmt, n, ranked, inferential, options,
            formatted_budget, formatted_total,
        )
        top_meta.append(meta)
        formatted_truncated = formatted_truncated or trunc
        top_status_rows.append([
            meta["requested_top_n"], meta["sheet_name"], meta["effective_limit"],
            meta["capped_by_max_genes"], meta["n_passing"],
            meta["rows_written"], meta["truncated"], meta["status"],
        ])
    top_ws = wb.add_worksheet("TopN_status")
    _write_table(
        top_ws,
        ["requested_top_n", "sheet_name", "effective_limit", "capped_by_max_genes",
         "n_passing", "rows_written", "truncated", "status"],
        top_status_rows, fmt,
    )

    # Excluded_genes sheet
    excluded_ws = wb.add_worksheet("Excluded_genes")
    excluded_headers = [
        "gene_id", "symbol", "reason", "n_methods_present",
        "n_methods_valid_pvalue", "min_padj", "max_abs_log2FC",
    ]
    excluded_rows_all = []
    for gid in ranking["excluded_no_valid"]:
        g = ranking["per_gene"][gid]
        max_abs = max(g["abs_effects"]) if g["abs_effects"] else None
        excluded_rows_all.append([
            gid, g["symbol"],
            "no valid inferential p-value (finite padj and log2FC required); "
            "excluded from significance ranking",
            len(g["methods_present"]), len(g["methods_valid"]),
            min(g["padj_values"]) if g["padj_values"] else None, max_abs,
        ])
    excluded_truncated = False
    if options.get("max_genes") is not None and len(excluded_rows_all) > options["max_genes"]:
        excluded_rows_all = excluded_rows_all[:options["max_genes"]]
        excluded_truncated = True
    _write_table(excluded_ws, excluded_headers, excluded_rows_all, fmt)

    # Descriptive sheet (separate from inferential)
    desc_ws = wb.add_worksheet("LogFC_descriptive")
    desc_headers = [
        "model", "slug", "gene_id", "symbol", "log2FC", "abs_log2FC",
        "direction", "method_key", "method_status", "de_file",
    ]
    desc_rows = []
    desc_cells = []
    desc_max_abs = 0.0
    desc_truncated = {}
    for inst in descriptive:
        rows = list(inst["table"]["rows"])
        rows.sort(key=lambda r: (
            0 if r["_effect"] is not None else 1,
            -(abs(r["_effect"]) if r["_effect"] is not None else 0.0),
            r["_gene_id"],
        ))
        total = len(rows)
        if options.get("max_genes") is not None and len(rows) > options["max_genes"]:
            rows = rows[:options["max_genes"]]
            desc_truncated[f"{inst['slug']}:{inst['method_key']}"] = {
                "rows_total": total, "rows_written": len(rows),
            }
            warnings.append({
                "code": "max_genes_truncated", "severity": "info",
                "message": f"LogFC_descriptive truncated for {inst['slug']}:{inst['method_key']} "
                           f"to max_genes={options['max_genes']} of {total} rows",
                "details": {"sheet": "LogFC_descriptive"},
            })
        for rec in rows:
            effect = rec["_effect"]
            abs_eff = abs(effect) if isinstance(effect, (int, float)) and math.isfinite(effect) else None
            desc_rows.append([
                inst["model"], inst["slug"], rec["_gene_id"], rec.get("symbol"),
                effect, abs_eff, inst["direction"], inst["method_key"],
                "descriptive; no p-values", inst["de_file"],
            ])
    for ri, row in enumerate(desc_rows, start=1):
        if isinstance(row[4], (int, float)) and math.isfinite(row[4]):
            desc_cells.append((ri, 4, float(row[4])))
            desc_max_abs = max(desc_max_abs, abs(float(row[4])))
    _write_table(desc_ws, desc_headers, desc_rows, fmt)
    remaining = max(0, formatted_budget - formatted_total)
    used, trunc = _add_logfc_bars(desc_ws, desc_cells, remaining, max_abs=desc_max_abs)
    formatted_total += used
    formatted_truncated = formatted_truncated or trunc

    # Inferential LogFC / Padj matrices
    top_limit = max(options["top_n"]) if options["top_n"] else 0
    profile_limit = top_limit
    if options.get("max_genes") is not None:
        profile_limit = min(profile_limit, options["max_genes"])
    selected_ranked = ranked[:profile_limit] if profile_limit else []
    inferential_instances = inferential

    logfc_ws = wb.add_worksheet("LogFC_inferential")
    logfc_headers = ["gene_id", "symbol"]
    for inst in inferential_instances:
        label = (
            f"{inst['slug']}:{inst['method_key']} "
            f"[log2FC; dir={inst['direction'] or 'NA'}; units=log2FC]"
        )
        logfc_headers.append(label)
    logfc_rows = []
    logfc_cells = []
    logfc_max_abs = 0.0
    for item in selected_ranked:
        row = [item["gene_id"], item["symbol"]]
        for inst in inferential_instances:
            key = f"{inst['slug']}:{inst['method_key']}"
            val = item["method_values"].get(key, {}).get("log2FC")
            row.append(val)
        logfc_rows.append(row)
    for ri, row in enumerate(logfc_rows, start=1):
        for ci, val in enumerate(row[2:], start=2):
            if isinstance(val, (int, float)) and math.isfinite(val):
                logfc_cells.append((ri, ci, float(val)))
                logfc_max_abs = max(logfc_max_abs, abs(float(val)))
    _write_table(logfc_ws, logfc_headers, logfc_rows, fmt)
    remaining = max(0, formatted_budget - formatted_total)
    used, trunc = _add_logfc_bars(logfc_ws, logfc_cells, remaining, max_abs=logfc_max_abs)
    formatted_total += used
    formatted_truncated = formatted_truncated or trunc

    padj_ws = wb.add_worksheet("Padj_inferential")
    padj_headers = ["gene_id", "symbol"] + [
        f"{inst['slug']}:{inst['method_key']} [padj; dir={inst['direction'] or 'NA'}]"
        for inst in inferential_instances
    ]
    padj_rows = []
    for item in selected_ranked:
        row = [item["gene_id"], item["symbol"]]
        for inst in inferential_instances:
            key = f"{inst['slug']}:{inst['method_key']}"
            row.append(item["method_values"].get(key, {}).get("padj"))
        padj_rows.append(row)
    _write_table(padj_ws, padj_headers, padj_rows, fmt)
    for ci in range(2, len(padj_headers)):
        _add_p_scale(padj_ws, ci, 1, len(padj_rows))

    # CPM / log2CPM profiles across models for selected top genes
    profile_source = "significance_ranking"
    selected_profile_genes = [item["gene_id"] for item in selected_ranked]
    if not selected_profile_genes and descriptive:
        # Explicit fallback selection for descriptive-only/no inferential models.
        best = {}
        for inst in descriptive:
            for rec in inst["table"]["rows"]:
                eff = rec["_effect"]
                if not isinstance(eff, (int, float)) or not math.isfinite(eff):
                    continue
                gid = rec["_gene_id"]
                key = (abs(float(eff)), gid)
                if gid not in best or key > best[gid][0]:
                    best[gid] = (key, rec.get("symbol"))
        ordered = sorted(best.items(), key=lambda kv: (-kv[1][0][0], kv[0]))
        selected_profile_genes = [gid for gid, _ in ordered[:profile_limit]]
        profile_source = "descriptive_only_top_abs_log2FC (not significance ranking)"
    expr_models = [a for a in analyses if a["expression"].get("status", "").startswith("ok")]
    profile_headers = ["gene_id", "symbol"]
    cpm_headers = ["gene_id", "symbol"]
    profile_columns = []
    for a in expr_models:
        expr = a["expression"]
        for sample in expr.get("samples", []):
            profile_columns.append((a, sample))
            cpm_headers.append(f"{a['slug']}:{sample}")
            profile_headers.append(f"{a['slug']}:{sample}")
    cpm_rows = []
    log_rows = []
    symbol_lookup = {}
    for item in ranked:
        symbol_lookup[item["gene_id"]] = item["symbol"]
    for inst in descriptive:
        for rec in inst["table"]["rows"]:
            gid = rec["_gene_id"]
            if gid not in symbol_lookup:
                sym = rec.get("symbol")
                if isinstance(sym, str) and sym.strip():
                    symbol_lookup[gid] = sym.strip()
    for gid in selected_profile_genes:
        symbol = symbol_lookup.get(gid)
        cpm_row = [gid, symbol]
        log_row = [gid, symbol]
        for a in expr_models:
            expr = a["expression"]
            samples = expr.get("samples", [])
            cpm_vals = expr["cpm"].get(gid)
            log_vals = expr["log2cpm"].get(gid)
            for si, sample in enumerate(samples):
                cpm_row.append(cpm_vals[si] if cpm_vals is not None else None)
                log_row.append(log_vals[si] if log_vals is not None else None)
        cpm_rows.append(cpm_row)
        log_rows.append(log_row)
    cpm_ws = wb.add_worksheet("CPM_profiles")
    _write_table(cpm_ws, cpm_headers, cpm_rows, fmt)
    for ci in range(2, len(cpm_headers)):
        _add_cpm_scale(cpm_ws, ci, 1, len(cpm_rows))
    logcpm_ws = wb.add_worksheet("log2CPM_profiles")
    _write_table(logcpm_ws, profile_headers, log_rows, fmt)
    max_log = 0.0
    for row in log_rows:
        for v in row[2:]:
            if isinstance(v, (int, float)) and math.isfinite(v):
                max_log = max(max_log, float(v))
    for ci in range(2, len(profile_headers)):
        _add_logcpm_bar(logcpm_ws, ci, 1, len(log_rows), max_value=max(9.0, max_log))

    # Sample metadata
    sample_ws = wb.add_worksheet("Sample_metadata")
    if samples_table:
        base_cols = list(samples_table["columns"])
        used_by = {}
        cpm_by = {}
        for a in analyses:
            used = set(a.get("samples_used") or [])
            cpm_samples = set(a["expression"].get("samples") or [])
            for sname in used:
                used_by.setdefault(sname, []).append(a["slug"])
            for sname in cpm_samples:
                cpm_by.setdefault(sname, []).append(a["slug"])
        sample_headers = base_cols + ["used_in_models", "in_cpm_models"]
        sample_rows = []
        for rec in samples_table["rows"]:
            sname = rec.get("Sample names")
            sample_rows.append(
                [rec.get(c) for c in base_cols]
                + [";".join(sorted(used_by.get(sname, []))) or "NA",
                   ";".join(sorted(cpm_by.get(sname, []))) or "NA"]
            )
        _write_table(sample_ws, sample_headers, sample_rows, fmt)
    else:
        _write_table(sample_ws, ["Sample names", "status"],
                     [["NA", "NA: samples metadata unavailable"]], fmt)

    if formatted_truncated:
        warnings.append({
            "code": "formatted_cells_truncated", "severity": "info",
            "message": f"direction-aware log2FC data bars capped at "
                       f"max_formatted_cells={formatted_budget}",
        })
        vals = ["warning", "formatted_cells_truncated",
                warnings[-1]["message"], "info", "de_excel.py"]
        for ci, val in enumerate(vals):
            _write_cell(summary_ws, len(summary_rows) + 1, ci, val, fmt)
        summary_ws.autofilter(0, 0, len(summary_rows) + 1, 4)

    # Add top-N statuses and warnings after writing (summary sheet rows already
    # written; append top statuses + final warnings explicitly).
    append_row = len(summary_rows) + (2 if formatted_truncated else 1)
    for meta in top_meta:
        vals = [
            "top_n", meta["sheet_name"],
            f"requested={meta['requested_top_n']}; effective_limit={meta['effective_limit']}; "
            f"n_passing={meta['n_passing']}; rows_written={meta['rows_written']}; "
            f"truncated={meta['truncated']}",
            meta["status"], "de_excel.py",
        ]
        for ci, val in enumerate(vals):
            _write_cell(summary_ws, append_row, ci, val, fmt)
        append_row += 1
    truncated_sheets = []
    if options.get("max_genes") is not None:
        truncated_sheets.extend(
            meta["sheet_name"] for meta in top_meta if meta.get("capped_by_max_genes")
        )
        if len(ranked) > profile_limit:
            truncated_sheets.extend(["LogFC_inferential", "Padj_inferential",
                                     "CPM_profiles", "log2CPM_profiles"])
        if desc_truncated:
            truncated_sheets.append("LogFC_descriptive")
        if excluded_truncated:
            truncated_sheets.append("Excluded_genes")
    if excluded_models:
        truncated_sheets.append("Models")
    if formatted_truncated:
        truncated_sheets.append("direction_aware_data_bars")
    limits_info = {
        "max_genes": options.get("max_genes"),
        "max_models": options.get("max_models"),
        "max_formatted_cells": int(formatted_budget),
        "top_n": list(options.get("top_n") or []),
        "applied": {
            "max_genes": any(
                s not in ("Models", "direction_aware_data_bars") for s in truncated_sheets
            ),
            "max_models": bool(excluded_models),
            "max_formatted_cells": bool(formatted_truncated),
        },
        "truncated": bool(truncated_sheets),
        "truncated_sheets": sorted(set(truncated_sheets)),
        "truncated_warning_codes": sorted({
            w.get("code") for w in warnings if "truncated" in str(w.get("code"))
        }),
        "models_excluded_by_max_models": [
            str(m.get("slug")) for m in excluded_models if isinstance(m, dict)
        ],
        "formatted_cells": {
            "limit": int(formatted_budget),
            "formatted": int(formatted_total),
            "truncated": bool(formatted_truncated),
        },
    }
    limits_vals = [
        "limits", "truncation_summary",
        f"truncated={limits_info['truncated']}; sheets={','.join(limits_info['truncated_sheets']) or 'none'}; "
        f"max_genes={options.get('max_genes')}; max_models={options.get('max_models')}; "
        f"max_formatted_cells={formatted_budget}; formatted={formatted_total}",
        "truncated" if limits_info["truncated"] else "within_limits",
        "de_excel.py",
    ]
    for ci, val in enumerate(limits_vals):
        _write_cell(summary_ws, append_row, ci, val, fmt)
    append_row += 1
    summary_ws.autofilter(0, 0, append_row - 1, 4)
    wb.close()

    workbook_path = out_dir / workbook_name
    manifest_path = out_dir / MANIFEST_FILENAME
    status_detail_parts = []
    if not inferential:
        status_detail_parts.append("no inferential models; significance ranking empty")
    if descriptive:
        status_detail_parts.append(
            f"{len(descriptive)} descriptive two-sample method(s) shown separately "
            "with 'descriptive; no p-values'"
        )
    unavailable = [a["slug"] for a in analyses if a["status"] != "ok"]
    if unavailable:
        status_detail_parts.append("unavailable models: " + ", ".join(unavailable))
    if excluded_models:
        status_detail_parts.append("models excluded by max_models")
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": "de_excel",
        "scope": "joint",
        "model": None,
        "status": "ok",
        "status_detail": "; ".join(status_detail_parts) if status_detail_parts else "ok",
        "workbook": workbook_name,
        "files": [workbook_name],
        "file_sizes": {workbook_name: _file_size(workbook_path)},
        "thresholds": {
            "padj_threshold": options["padj_threshold"],
            "lfc_threshold": options["lfc_threshold"],
            "significance_definition": SIGNIFICANCE_DEFINITION,
            "ranking_definition": RANKING_DEFINITION,
            "log2cpm_definition": LOG2CPM_DEFINITION,
            "cpm_source_policy": CPM_SOURCE_POLICY,
            "direction_policy": DIRECTION_POLICY,
        },
        "options": options,
        "top_n": top_meta,
        "ranking_counts": counts,
        "models_configured": configured_slugs,
        "models_included": [a["slug"] for a in analyses],
        "models_excluded_by_max_models": [
            str(m.get("slug")) for m in excluded_models if isinstance(m, dict)
        ],
        "model_summaries": [
            {
                "model": a["name"], "slug": a["slug"], "status": a["status"],
                "status_detail": a["status_detail"], "reason": a["reason"],
                "model_class": a["model_class"], "method": a.get("method"),
                "method_label": a.get("method_label"),
                "direction": a["design"]["direction"],
                "direction_source": a["design"]["direction_source"],
                "direction_verified": a["design"]["direction_verified"],
                "effect_units": "log2FC",
                "manifest_path": a["manifest_path"],
                "expression": {
                    "status": a["expression"].get("status"),
                    "source": a["expression"].get("source"),
                    "path": a["expression"].get("path"),
                    "reason": a["expression"].get("reason"),
                    "legacy_fallback": a["expression"].get("legacy_fallback"),
                    "n_genes": a["expression"].get("n_genes"),
                    "n_samples": a["expression"].get("n_samples"),
                },
                "warnings": a.get("warnings") or [],
                "fallbacks": a.get("fallbacks") or [],
            }
            for a in analyses
        ],
        "methods": [
            dict(zip(method_headers, row)) for row in method_rows
        ],
        "expression_sources": [
            {
                "model": a["name"], "slug": a["slug"],
                "status": a["expression"].get("status"),
                "source": a["expression"].get("source"),
                "path": a["expression"].get("path"),
                "legacy_fallback": a["expression"].get("legacy_fallback"),
                "n_genes": a["expression"].get("n_genes"),
                "n_samples": a["expression"].get("n_samples"),
                "samples": a["expression"].get("samples"),
            }
            for a in analyses
        ],
        "profile_selection": {
            "source": profile_source,
            "genes": selected_profile_genes,
            "limit": profile_limit,
            "n_models_with_cpm": len(expr_models),
            "n_columns": len(profile_headers) - 2,
        },
        "log2cpm_definition": LOG2CPM_DEFINITION,
        "legacy_cpm_fallback_models": [
            a["slug"] for a in analyses if a["expression"].get("legacy_fallback")
        ],
        "descriptive_models": [
            a["slug"] for a in analyses if a["model_class"] == "descriptive"
        ],
        "inferential_models": [
            a["slug"] for a in analyses if a["model_class"] == "inferential"
        ],
        "unavailable_models": unavailable,
        "descriptive_truncated": desc_truncated,
        "excluded_genes_truncated": excluded_truncated,
        "warnings": warnings,
        "fallbacks": fallbacks,
        "formatted_cells": {
            "max_formatted_cells": formatted_budget,
            "formatted": formatted_total,
            "truncated": formatted_truncated,
        },
        "limits": limits_info,
        "truncation": {
            "truncated_sheets": limits_info["truncated_sheets"],
            "truncated_warning_codes": limits_info["truncated_warning_codes"],
            "models_excluded_by_max_models": limits_info["models_excluded_by_max_models"],
            "descriptive_truncated": desc_truncated,
            "excluded_genes_truncated": bool(excluded_truncated),
            "formatted_cells_truncated": bool(formatted_truncated),
            "any_truncated": bool(limits_info["truncated"]),
        },
        "provenance": {
            "config": str(config_path) if config_path else None,
            "samples": str(samples_path) if samples_path else None,
            "plan": str(plan_path) if plan_path else None,
            "results_dir": str(results_dir),
            "legacy_cpm": str(legacy_cpm) if legacy_cpm else None,
            "legacy_prepare_manifest": str(legacy_prepare_manifest) if legacy_prepare_manifest else None,
            "workbook": str(workbook_path),
            "manifest": str(manifest_path),
            "root": str(root) if root else None,
            "modern_de_manifests": [a["manifest_path"] for a in analyses],
            "per_model_workbooks": [
                str(results_dir / "models" / a["slug"] / "de_excel" / workbook_name)
                for a in analyses
            ],
        },
    }
    write_json_atomic(manifest_path, manifest)
    return {
        "manifest": manifest,
        "manifest_path": str(manifest_path),
        "workbook_path": str(workbook_path),
        "analyses": analyses,
        "ranking": ranking,
    }


# ---------------------------------------------------------------------------
# CLI / step wrappers
# ---------------------------------------------------------------------------
def _decode_b64_json(value, label):
    if value is None or str(value).strip() == "":
        return None
    raw = base64.b64decode(str(value).encode("ascii"))
    try:
        return json.loads(raw.decode("utf-8"))
    except Exception as exc:
        raise ValueError(f"invalid base64 JSON in {label}: {exc}") from exc


def _load_optional_plan(path):
    if not path:
        return None
    p = Path(path)
    if not p.exists():
        return None
    return read_json_file(p)


def run_model_step(*, root, results_dir, config_path, samples_path, slug,
                   model=None, organism=None, manifest_path=None, out_dir=None,
                   plan_path=None, legacy_cpm=None, legacy_prepare_manifest=None,
                   options=None, workbook_name=WORKBOOK_FILENAME):
    cfg = load_config(config_path) if config_path else {}
    opts = normalize_options(options if options is not None else cfg.get("de_excel", {}))
    root = Path(root) if root else Path.cwd()
    results_dir = Path(results_dir)
    if not results_dir.is_absolute():
        results_dir = root / results_dir
    manifest_path = Path(manifest_path) if manifest_path else (
        results_dir / "models" / slug / "modern" / "modern_de.manifest.json"
    )
    if not manifest_path.exists():
        raise ValueError(
            f"Active modern DE manifest not found: {manifest_path}. "
            "de_excel reads only the active modern_de manifest."
        )
    plan = _load_optional_plan(plan_path)
    analysis = analyze_model(
        {"name": model or slug, "slug": slug}, results_dir, opts,
        root=root, samples_path=samples_path, legacy_cpm=legacy_cpm,
        legacy_prepare_manifest=legacy_prepare_manifest,
        expected_organism=organism, strict=True, plan=plan,
        config_path=config_path, manifest_path=manifest_path,
    )
    # Ensure the manifest used is exactly the declared input path.
    analysis["manifest_path"] = str(manifest_path)
    if out_dir is None:
        out_dir = results_dir / "models" / slug / "de_excel"
    return write_model_workbook(
        analysis, opts, samples_path, out_dir, workbook_name=workbook_name,
        config_path=config_path, plan_path=plan_path, root=root,
    )


def run_joint_step(*, root, results_dir, config_path, samples_path, models,
                   organism=None, out_dir=None, plan_path=None,
                   legacy_cpm=None, legacy_prepare_manifest=None,
                   options=None, workbook_name=WORKBOOK_FILENAME):
    cfg = load_config(config_path) if config_path else {}
    opts = normalize_options(options if options is not None else cfg.get("de_excel", {}))
    root = Path(root) if root else Path.cwd()
    results_dir = Path(results_dir)
    if not results_dir.is_absolute():
        results_dir = root / results_dir
    plan = _load_optional_plan(plan_path)
    if out_dir is None:
        out_dir = results_dir / "de_excel"
    return write_joint_workbook(
        models, opts, samples_path, results_dir, out_dir, root=root,
        config_path=config_path, plan_path=plan_path, legacy_cpm=legacy_cpm,
        legacy_prepare_manifest=legacy_prepare_manifest,
        expected_organism=organism, workbook_name=workbook_name, plan=plan,
    )


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--config", default=None)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--mode", choices=["model", "joint"], default="model")
    ap.add_argument("--slug", default=None)
    ap.add_argument("--model", default=None)
    ap.add_argument("--organism", default=None)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--plan", default=None)
    ap.add_argument("--legacy-cpm", default=None)
    ap.add_argument("--legacy-prepare-manifest", default=None)
    ap.add_argument("--models-b64", default=None)
    ap.add_argument("--de-excel-b64", default=None)
    args = ap.parse_args(argv)
    options = _decode_b64_json(args.de_excel_b64, "--de-excel-b64")
    samples = args.samples
    if samples is None and args.config:
        cfg = load_config(args.config)
        sp = cfg.get("samples")
        if sp:
            samples = Path(sp) if Path(sp).is_absolute() else Path(args.root) / sp
    try:
        if args.mode == "model":
            if not args.slug:
                raise ValueError("--slug is required in --mode model")
            result = run_model_step(
                root=args.root, results_dir=args.results_dir,
                config_path=args.config, samples_path=samples,
                slug=args.slug, model=args.model, organism=args.organism,
                manifest_path=args.manifest, out_dir=args.out_dir,
                plan_path=args.plan, legacy_cpm=args.legacy_cpm,
                legacy_prepare_manifest=args.legacy_prepare_manifest,
                options=options,
            )
        else:
            models = _decode_b64_json(args.models_b64, "--models-b64")
            if models is None:
                cfg = load_config(args.config) if args.config else {}
                models = cfg.get("models", [])
            result = run_joint_step(
                root=args.root, results_dir=args.results_dir,
                config_path=args.config, samples_path=samples, models=models,
                organism=args.organism, out_dir=args.out_dir,
                plan_path=args.plan, legacy_cpm=args.legacy_cpm,
                legacy_prepare_manifest=args.legacy_prepare_manifest,
                options=options,
            )
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    m = result["manifest"]
    print(
        f"Wrote {result['workbook_path']} "
        f"(step={m.get('step')}, scope={m.get('scope')}, status={m.get('status')}, "
        f"files={len(m.get('files') or [])})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
