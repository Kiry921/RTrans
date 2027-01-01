"""Descriptive sample-group expression summaries for de_excel (issue #86)."""

from __future__ import annotations

import math
import statistics

from .constants import GROUP_SUMMARY_POLICY, MISSING_TOKENS
from .helpers import read_tsv


def _group_label(value):
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if not math.isfinite(value):
            return None
        if value.is_integer():
            return str(int(value))
    s = str(value).strip().strip('"')
    if not s or s.upper() in MISSING_TOKENS:
        return None
    return s


def _sample_key(value):
    if value is None:
        return None
    if isinstance(value, float) and math.isfinite(value) and value.is_integer():
        return str(int(value))
    s = str(value).strip().strip('"')
    return s or None


def resolve_sample_groups(samples_table, group_column, expr_samples):
    """Map CPM-matrix samples to metadata groups; validate group_column.

    Raises ``ValueError`` when sample metadata is unavailable, group_column is
    missing from the sample metadata header, or no expression samples have a
    non-missing group label.  Individual samples missing from metadata or with
    missing group labels are excluded and reported as warnings.
    """
    if not isinstance(samples_table, dict) or not samples_table.get("columns"):
        raise ValueError(
            f"`de_excel.group_column` = {group_column!r} requires sample metadata, "
            "but the samples table is unavailable"
        )
    columns = list(samples_table.get("columns") or [])
    if group_column not in columns:
        raise ValueError(
            f"`de_excel.group_column` = {group_column!r} not found in sample metadata "
            f"columns: {', '.join(columns) or '<none>'}"
        )
    metadata = {}
    # Prefer the raw sample table when available so numeric group labels keep
    # their exact raw representation (e.g. "01" is not silently merged with 1).
    path = samples_table.get("path")
    if path:
        try:
            raw_header, raw_rows = read_tsv(path)
        except Exception:
            raw_header, raw_rows = [], []
        if group_column in raw_header and "Sample names" in raw_header:
            si = raw_header.index("Sample names")
            gi = raw_header.index(group_column)
            for raw in raw_rows:
                name = _sample_key(raw[si] if si < len(raw) else None)
                if name is None:
                    continue
                metadata[name] = _group_label(raw[gi] if gi < len(raw) else None)
    if not metadata:
        for rec in samples_table.get("rows") or []:
            name = _sample_key(rec.get("Sample names"))
            if name is None:
                continue
            metadata[name] = _group_label(rec.get(group_column))
    missing_metadata = []
    missing_group = []
    groups = {}
    for raw_sample in expr_samples or []:
        sample = _sample_key(raw_sample)
        if sample is None or sample not in metadata:
            missing_metadata.append(str(raw_sample))
            continue
        label = metadata[sample]
        if label is None:
            missing_group.append(str(raw_sample))
            continue
        groups.setdefault(label, []).append(str(raw_sample))
    warnings = []
    if missing_metadata:
        msg = (
            f"group_column {group_column!r}: CPM-matrix sample(s) missing from sample "
            "metadata were excluded from group summaries: " + ", ".join(missing_metadata)
        )
        warnings.append(
            {
                "code": "group_metadata_sample_missing",
                "severity": "warning",
                "message": msg,
                "details": {"samples": missing_metadata, "group_column": group_column},
            }
        )
    if missing_group:
        msg = (
            f"group_column {group_column!r}: sample(s) with missing/NA group labels were "
            "excluded from group summaries: " + ", ".join(missing_group)
        )
        warnings.append(
            {
                "code": "group_metadata_missing_group",
                "severity": "warning",
                "message": msg,
                "details": {"samples": missing_group, "group_column": group_column},
            }
        )
    if expr_samples and not groups:
        raise ValueError(
            f"`de_excel.group_column` = {group_column!r} yielded no grouped samples for "
            "the CPM matrix (all samples have missing metadata or missing group labels)"
        )
    return {
        "group_column": group_column,
        "groups": groups,
        "group_order": sorted(groups),
        "missing_metadata_samples": missing_metadata,
        "missing_group_samples": missing_group,
        "warnings": warnings,
    }


def _finite_numbers(values):
    out = []
    for v in values:
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            continue
        if math.isfinite(float(v)):
            out.append(float(v))
    return out


def summarize_gene_groups(expr, genes, group_info):
    """Compute per-gene/per-group mean/median CPM and log2CPM rows.

    Missing values are skipped explicitly (reported via ``n_non_missing``);
    groups with no non-missing values get explicit ``None`` (written as ``NA``).
    No imputation, zero-fill or inferential statistics are applied.
    """
    samples = list(expr.get("samples") or [])
    sample_index = {str(s): i for i, s in enumerate(samples)}
    groups = group_info.get("groups") or {}
    group_order = list(group_info.get("group_order") or sorted(groups))
    cpm_rows = []
    log_rows = []
    for gene in genes:
        cpm_vals = expr.get("cpm", {}).get(gene)
        log_vals = expr.get("log2cpm", {}).get(gene)
        if cpm_vals is None:
            cpm_vals = [None] * len(samples)
        if log_vals is None:
            log_vals = [None] * len(samples)
        for group in group_order:
            idx = [sample_index[str(s)] for s in groups[group] if str(s) in sample_index]
            group_size = len(idx)
            cvals = _finite_numbers([cpm_vals[i] for i in idx if i < len(cpm_vals)])
            lvals = _finite_numbers([log_vals[i] for i in idx if i < len(log_vals)])
            mean_c = sum(cvals) / len(cvals) if cvals else None
            median_c = float(statistics.median(cvals)) if cvals else None
            mean_l = sum(lvals) / len(lvals) if lvals else None
            median_l = float(statistics.median(lvals)) if lvals else None
            cpm_rows.append([gene, group, group_size, len(cvals), mean_c, median_c])
            log_rows.append([gene, group, group_size, len(lvals), mean_l, median_l])
    return cpm_rows, log_rows


def group_summary_manifest(
    *,
    configured,
    group_column,
    group_info=None,
    status="disabled",
    reason=None,
    rows_written=None,
    sheets=None,
):
    info = group_info or {}
    groups = info.get("groups") or {}
    return {
        "configured": bool(configured),
        "group_column": group_column,
        "status": status,
        "reason": reason,
        "policy": GROUP_SUMMARY_POLICY,
        "groups": [
            {
                "group": label,
                "group_size": len(groups.get(label) or []),
                "samples": list(groups.get(label) or []),
            }
            for label in info.get("group_order", sorted(groups))
        ],
        "n_grouped_samples": sum(len(v) for v in groups.values()),
        "missing_metadata_samples": list(info.get("missing_metadata_samples") or []),
        "missing_group_samples": list(info.get("missing_group_samples") or []),
        "rows_written": rows_written or {},
        "sheets": list(sheets or []),
        "no_p_values": True,
        "descriptive_note": ("descriptive group summaries only; no p-values or significance tests"),
    }
