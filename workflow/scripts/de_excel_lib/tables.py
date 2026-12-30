"""Strict DE/CPM table parsing and normalization for de_excel."""

from __future__ import annotations

import csv
import math
from pathlib import Path

from .constants import TEXT_COLUMNS

from de_method_registry import (  # noqa: E402
    maybe_get_method as _maybe_get_method,
    sheet_name_for as _sheet_name_for,
)
from .helpers import _is_missing_token, parse_number, read_tsv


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
    reg = _maybe_get_method(method_key) or {}
    effect_candidates = list(reg.get("effect_columns") or [])
    if not effect_candidates:
        if descriptive:
            effect_candidates = ["log2FoldChange", "logFC"]
        elif str(method_key).startswith("deseq2"):
            effect_candidates = ["log2FoldChange", "logFC"]
        else:
            effect_candidates = ["logFC", "log2FoldChange"]
    effect_col = next((c for c in effect_candidates if c in header), None)
    if effect_col is None:
        raise TableError(
            f"DE table {path.name} has no log2FC column "
            f"(expected one of {effect_candidates}; got {header})"
        )
    pvalue_candidates = list(
        dict.fromkeys(
            ([reg.get("pvalue_column")] if reg.get("pvalue_column") else [])
            + ["pvalue", "p_value", "PValue", "p"]
        )
    )
    pvalue_col = next((c for c in pvalue_candidates if c in header), None)
    padj_candidates = list(
        dict.fromkeys(
            ([reg.get("padj_column")] if reg.get("padj_column") else [])
            + list(reg.get("padj_columns") or [])
            + ["padj", "FDR", "fdr", "qvalue"]
        )
    )
    padj_col = next((c for c in padj_candidates if c in header), None)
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
                pval = parse_number(
                    raw[header.index(pvalue_col)], f"{path.name}:{idx}:{pvalue_col}"
                )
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
        rows.sort(
            key=lambda r: (
                0 if r["_effect"] is not None else 1,
                -abs(r["_effect"]) if r["_effect"] is not None else 0.0,
                r["_gene_id"],
            )
        )
    else:
        rows.sort(
            key=lambda r: (
                0 if r["_padj"] is not None else 1,
                r["_padj"] if r["_padj"] is not None else 1e9,
                -(abs(r["_effect"]) if r["_effect"] is not None else 0.0),
                r["_gene_id"],
            )
        )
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
        padj is not None
        and effect is not None
        and math.isfinite(padj)
        and math.isfinite(effect)
        and padj < padj_threshold
        and abs(effect) >= lfc_threshold
    )


def row_has_valid_inferential_stats(row):
    padj = row.get("_padj")
    effect = row.get("_effect")
    return (
        padj is not None
        and effect is not None
        and math.isfinite(padj)
        and math.isfinite(effect)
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
    return {
        "path": str(path),
        "columns": header,
        "rows": records,
        "sample_names": [r["Sample names"] for r in records],
    }


def parse_cpm_matrix(path, *, legacy=False):
    """Read a CPM matrix from modern cpm_matrix.tsv or legacy CPMs.tsv."""
    path = Path(path)
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        all_rows = [list(r) for r in csv.reader(fh, delimiter="\t")]
    if not all_rows:
        raise ValueError(f"CPM matrix is empty: {path}")
    header_raw = [str(h).strip().strip('"') for h in all_rows[0]]
    data_rows = [r for r in all_rows[1:] if r and not all(str(c).strip() == "" for c in r)]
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
def _method_record(
    key,
    label,
    file=None,
    status="ok",
    reason=None,
    *,
    descriptive=False,
    fallback=False,
    expected_files=None,
):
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
        "sheet_name": _sheet_name_for(key, f"DE_{key}"[:31]),
        "warnings": [],
    }
