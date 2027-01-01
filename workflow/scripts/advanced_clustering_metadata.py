"""Advanced sample clustering configuration validation (issue #84).

Advanced sample clustering is opt-in and strictly configuration driven:

* a ``distance_metric`` (``pearson`` = 1 - Pearson correlation,
  ``spearman`` = 1 - Spearman correlation, ``euclidean``, ``manhattan``,
  ``canberra`` or ``maximum``);
* a ``gene_counts`` grid/list of top-variable genes (variance across samples,
  zero-variance genes excluded explicitly) or a manual ``gene_count`` override;
* one or more hierarchical clustering ``methods`` (``stats::hclust`` methods)
  and a candidate cluster-count range ``k_range`` or manual ``k`` override;
* deterministic bootstrap replicates (``bootstrap_replicates`` with per-
  replicate seeds derived from ``seed``), optional internal ``threads``,
  ``min_cluster_size`` guard and ``min_samples`` guard;
* optional per-model sample ``subsets`` defined explicitly by sample IDs or a
  sample-table column + values.

Validation is structural (bad values raise actionable errors).  Data edge
cases (too few samples, zero-variance genes, constant/all-identical samples,
empty subsets) are detected by the R step and reported as explicit
skipped/warning states in the manifest and summary tables.

The same rules are implemented in ``workflow/scripts/advanced_clustering.R``
for the R step; this Python mirror is used by ``config_validation.py``
(fail-fast config checks and warnings) and by the unit tests.
"""
from __future__ import annotations

import copy
import math
import re

from rtrans_core.metadata import parse_samples_tsv as parse_samples_tsv

AC_DISTANCE_METRICS = (
    "pearson",
    "spearman",
    "euclidean",
    "manhattan",
    "canberra",
    "maximum",
)
AC_METHODS = (
    "ward.D2",
    "ward.D",
    "single",
    "complete",
    "average",
    "mcquitty",
    "median",
    "centroid",
)
AC_ALLOWED_KEYS = {
    "distance_metric",
    "gene_counts",
    "methods",
    "bootstrap_replicates",
    "seed",
    "threads",
    "min_cluster_size",
    "k_range",
    "k",
    "gene_count",
    "override_reason",
    "min_samples",
    "subsets",
}
AC_SUBSET_ALLOWED_KEYS = {
    "name",
    "model",
    "description",
    "samples",
    "column",
    "values",
}
AC_DEFAULTS = {
    "distance_metric": "pearson",
    "gene_counts": [500, 1000, 2000],
    "methods": ["ward.D2", "average", "complete"],
    "bootstrap_replicates": 100,
    "seed": 1,
    "threads": 1,
    "min_cluster_size": 2,
    "k_range": [2, 6],
    "k": None,
    "gene_count": None,
    "override_reason": None,
    "min_samples": 4,
    "subsets": [],
}
_SUBSET_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
_RESERVED_SCOPE_IDS = {"global"}


def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value):
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _resolve_subset(raw, index, errors):
    prefix = f"`advanced_clustering.subsets[{index}]`"
    if not isinstance(raw, dict):
        errors.append(f"{prefix} must be a mapping")
        return None
    for key in raw:
        if key not in AC_SUBSET_ALLOWED_KEYS:
            errors.append(f"{prefix}: unknown configuration key: {key!r}")
    name = raw.get("name")
    out = {
        "name": None,
        "model": None,
        "description": None,
        "samples": None,
        "column": None,
        "values": None,
    }
    if not isinstance(name, str) or not name.strip():
        errors.append(f"{prefix}.name is required and must be a non-empty string")
    else:
        name_val = name.strip()
        if not _SUBSET_NAME_RE.match(name_val):
            errors.append(
                f"{prefix}.name {name_val!r} must match ^[A-Za-z0-9][A-Za-z0-9_.-]*$ "
                "(safe scope directory name)"
            )
        elif name_val.lower() in _RESERVED_SCOPE_IDS:
            errors.append(
                f"{prefix}.name {name_val!r} is reserved (the all-samples scope is 'global')"
            )
        else:
            out["name"] = name_val

    model = raw.get("model")
    if model is not None:
        if not isinstance(model, str) or not model.strip():
            errors.append(f"{prefix}.model must be a non-empty model slug string or null")
        else:
            out["model"] = model.strip()

    description = raw.get("description")
    if description is not None:
        if not isinstance(description, str):
            errors.append(f"{prefix}.description must be a string or null")
        else:
            out["description"] = description.strip()

    has_samples = "samples" in raw and raw.get("samples") is not None
    has_column = "column" in raw and raw.get("column") is not None
    has_values = "values" in raw and raw.get("values") is not None
    if has_samples and (has_column or has_values):
        errors.append(
            f"{prefix} must define either explicit `samples` or `column` + `values`, "
            "not both"
        )
    elif has_samples:
        samples = raw.get("samples")
        if not isinstance(samples, list) or any(
            not isinstance(s, str) or not s.strip() for s in samples
        ):
            errors.append(f"{prefix}.samples must be a list of non-empty sample IDs")
        else:
            cleaned = [s.strip() for s in samples]
            if len(set(cleaned)) != len(cleaned):
                errors.append(f"{prefix}.samples contains duplicate sample IDs")
            out["samples"] = cleaned
    elif has_column or has_values:
        column = raw.get("column")
        values = raw.get("values")
        if not isinstance(column, str) or not column.strip():
            errors.append(
                f"{prefix}.column is required with `values` and must be a non-empty string"
            )
        else:
            out["column"] = column.strip()
        if not isinstance(values, list) or not values:
            errors.append(f"{prefix}.values must be a non-empty list of sample metadata values")
        else:
            cleaned_values = []
            for val in values:
                if isinstance(val, bool) or not isinstance(val, (str, int, float)):
                    errors.append(
                        f"{prefix}.values entries must be strings or numbers "
                        f"(got {val!r})"
                    )
                    continue
                text = str(val).strip()
                if not text:
                    errors.append(f"{prefix}.values entries must be non-empty")
                    continue
                cleaned_values.append(text)
            out["values"] = cleaned_values
    else:
        errors.append(
            f"{prefix} must define either explicit `samples` or `column` + `values`"
        )
    return out


def resolve_advanced_clustering_config(raw):
    """Resolve defaults and structural checks for an ``advanced_clustering:`` block.

    Returns ``(resolved_cfg, errors)``.  ``resolved_cfg`` is present even when
    errors are found (best effort) so callers can still inspect fields.
    """
    errors = []
    cfg = copy.deepcopy(AC_DEFAULTS)
    if not isinstance(raw, dict):
        return cfg, ["`advanced_clustering` must be a mapping"]

    for key in raw:
        if key not in AC_ALLOWED_KEYS:
            errors.append(f"unknown `advanced_clustering` configuration key: {key!r}")

    metric = raw.get("distance_metric", "pearson")
    if metric is None:
        metric = "pearson"
    if not isinstance(metric, str) or metric not in AC_DISTANCE_METRICS:
        errors.append(
            "`advanced_clustering.distance_metric` must be one of "
            f"{list(AC_DISTANCE_METRICS)}, got {metric!r}"
        )
    else:
        cfg["distance_metric"] = metric

    gene_counts = raw.get("gene_counts", AC_DEFAULTS["gene_counts"])
    if not isinstance(gene_counts, list) or not gene_counts:
        errors.append(
            "`advanced_clustering.gene_counts` must be a non-empty list of integers >= 2"
        )
    else:
        cleaned_gc = []
        for val in gene_counts:
            if not _is_int(val) or val < 2:
                errors.append(
                    "`advanced_clustering.gene_counts` entries must be integers >= 2 "
                    f"(got {val!r})"
                )
            else:
                cleaned_gc.append(val)
        if len(set(cleaned_gc)) != len(cleaned_gc):
            errors.append("`advanced_clustering.gene_counts` contains duplicate values")
        cfg["gene_counts"] = cleaned_gc

    methods = raw.get("methods", AC_DEFAULTS["methods"])
    if not isinstance(methods, list) or not methods:
        errors.append(
            "`advanced_clustering.methods` must be a non-empty list of clustering methods"
        )
    else:
        cleaned_methods = []
        for method in methods:
            if not isinstance(method, str) or method not in AC_METHODS:
                errors.append(
                    "`advanced_clustering.methods` entries must be one of "
                    f"{list(AC_METHODS)}, got {method!r}"
                )
            else:
                cleaned_methods.append(method)
        if len(set(cleaned_methods)) != len(cleaned_methods):
            errors.append("`advanced_clustering.methods` contains duplicate methods")
        cfg["methods"] = cleaned_methods

    def _int_option(key, *, minimum, default):
        if key not in raw or raw.get(key) is None:
            return default
        val = raw.get(key)
        if not _is_int(val):
            errors.append(f"`advanced_clustering.{key}` must be an integer")
            return default
        if val < minimum:
            errors.append(f"`advanced_clustering.{key}` must be >= {minimum}")
            return default
        return val

    cfg["bootstrap_replicates"] = _int_option(
        "bootstrap_replicates", minimum=2, default=AC_DEFAULTS["bootstrap_replicates"]
    )
    cfg["seed"] = _int_option("seed", minimum=0, default=AC_DEFAULTS["seed"])
    cfg["threads"] = _int_option("threads", minimum=1, default=AC_DEFAULTS["threads"])
    cfg["min_cluster_size"] = _int_option(
        "min_cluster_size", minimum=1, default=AC_DEFAULTS["min_cluster_size"]
    )
    cfg["min_samples"] = _int_option(
        "min_samples", minimum=3, default=AC_DEFAULTS["min_samples"]
    )

    k_range = raw.get("k_range", AC_DEFAULTS["k_range"])
    if not isinstance(k_range, list) or len(k_range) != 2:
        errors.append(
            "`advanced_clustering.k_range` must be a two-element list [k_min, k_max]"
        )
    elif not all(_is_int(v) for v in k_range):
        errors.append("`advanced_clustering.k_range` entries must be integers")
    elif k_range[0] < 2 or k_range[0] > k_range[1]:
        errors.append(
            "`advanced_clustering.k_range` must satisfy 2 <= k_min <= k_max "
            f"(got {k_range!r})"
        )
    else:
        cfg["k_range"] = list(k_range)

    if "k" in raw and raw.get("k") is not None:
        val = raw.get("k")
        if not _is_int(val) or val < 2:
            errors.append("`advanced_clustering.k` must be an integer >= 2 or null")
        else:
            cfg["k"] = val

    if "gene_count" in raw and raw.get("gene_count") is not None:
        val = raw.get("gene_count")
        if not _is_int(val) or val < 2:
            errors.append(
                "`advanced_clustering.gene_count` must be an integer >= 2 or null"
            )
        else:
            cfg["gene_count"] = val

    if "override_reason" in raw and raw.get("override_reason") is not None:
        reason = raw.get("override_reason")
        if not isinstance(reason, str) or not reason.strip():
            errors.append(
                "`advanced_clustering.override_reason` must be a non-empty string or null"
            )
        else:
            cfg["override_reason"] = reason.strip()

    subsets_raw = raw.get("subsets", [])
    if subsets_raw is None:
        subsets_raw = []
    if not isinstance(subsets_raw, list):
        errors.append("`advanced_clustering.subsets` must be a list of subset mappings")
    else:
        cleaned_subsets = []
        seen_names = set()
        for idx, item in enumerate(subsets_raw):
            sub = _resolve_subset(item, idx, errors)
            if sub is None:
                continue
            name = sub.get("name")
            if name is not None:
                if name in seen_names:
                    errors.append(
                        f"`advanced_clustering.subsets[{idx}].name` {name!r} is duplicated"
                    )
                seen_names.add(name)
            cleaned_subsets.append(sub)
        cfg["subsets"] = cleaned_subsets

    return cfg, errors


def subset_sample_filter(header, rows, subset):
    """Resolve requested sample IDs for one subset from parsed samples rows.

    Returns ``(sample_ids, issues)``.  Explicit sample IDs not present in the
    samples table are reported as issues (never silently dropped).  Column +
    values filters preserve the samples-table row order.  Empty resolutions are
    returned as an empty list with an explicit ``empty_subset`` issue.
    """
    header = [str(h).strip() for h in header]
    if "Sample names" not in header:
        return [], [{"code": "missing_sample_names_column",
                     "detail": "samples table has no 'Sample names' column"}]
    s_idx = header.index("Sample names")
    all_samples = []
    for row in rows:
        val = str(row[s_idx]).strip() if s_idx < len(row) else ""
        if val:
            all_samples.append(val)
    issues = []
    if subset.get("samples") is not None:
        requested = list(subset["samples"])
        known = set(all_samples)
        unknown = [s for s in requested if s not in known]
        if unknown:
            issues.append({
                "code": "unknown_samples",
                "detail": f"sample(s) not found in samples table: {unknown}",
                "samples": unknown,
            })
        resolved = [s for s in requested if s in known]
    else:
        column = subset.get("column")
        values = subset.get("values") or []
        if column not in header:
            issues.append({
                "code": "missing_column",
                "detail": f"samples table has no column {column!r}",
                "column": column,
            })
            return [], issues
        c_idx = header.index(column)
        wanted = {str(v).strip() for v in values}
        resolved = []
        for row in rows:
            sample = str(row[s_idx]).strip() if s_idx < len(row) else ""
            val = str(row[c_idx]).strip() if c_idx < len(row) else ""
            if sample and val in wanted:
                resolved.append(sample)
    if not resolved:
        issues.append({
            "code": "empty_subset",
            "detail": "subset resolves to zero samples (skipped explicitly)",
        })
    return resolved, issues


__all__ = [
    "AC_ALLOWED_KEYS",
    "AC_DEFAULTS",
    "AC_DISTANCE_METRICS",
    "AC_METHODS",
    "AC_SUBSET_ALLOWED_KEYS",
    "parse_samples_tsv",
    "resolve_advanced_clustering_config",
    "subset_sample_filter",
]
