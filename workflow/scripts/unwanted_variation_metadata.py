"""Explicit unwanted-variation factor (UVF) metadata validation (issue #81).

Unwanted-variation correction is strictly opt-in and metadata-driven:

* the factors TSV is mandatory and named explicitly by
  ``unwanted_variation.factors_file``; it contains a sample identifier column
  (``sample_column``, or the first column, or a documented ``sample_id``
  column) plus numeric factor columns and an optional ``weight`` column;
* factor columns, weighting policy, log2 pre-transform, pseudo-count policy,
  rounds/weight decay, maximum correction ratio and the revert-if-worse guard
  are all explicit config options with documented defaults;
* sample identifiers must match the configured samples table exactly
  (missing or extra samples are rejected, never silently dropped), duplicate
  or missing sample identifiers are rejected, factor values must be finite
  numbers (never imputed), and weights must be finite numbers > 0;
* constant factor columns are excluded explicitly and reported, and at least
  one non-constant usable factor must remain;
* conflicting options (e.g. ``pseudo_count`` together with
  ``log2_pre_transform: false``, explicit ``weight_column`` together with
  ``sample_weighting: uniform``, or an enabled corrected DE block without
  contrast columns) are rejected with actionable messages.

The same rules are implemented in ``workflow/scripts/unwanted_variation.R``
for the R step; this Python mirror is used by ``config_validation.py``
(fail-fast config checks and warnings) and by the unit tests.
"""

from __future__ import annotations

import copy
import math

from rtrans_core.metadata import parse_finite_number, parse_samples_tsv

UV_PSEUDO_POLICIES = ("individual", "average")
UV_ASSOCIATION_METRICS = ("spearman", "pearson")
UV_GENE_WEIGHTINGS = ("association", "uniform")
UV_SAMPLE_WEIGHTINGS = ("file", "uniform")
UV_DE_METHODS = ("ols", "limma")
UV_ALLOWED_KEYS = {
    "factors_file",
    "sample_column",
    "factor_columns",
    "weight_column",
    "log2_pre_transform",
    "pseudo_count",
    "association_metric",
    "gene_weighting",
    "sample_weighting",
    "rounds",
    "weight_decay",
    "max_correction_ratio",
    "revert_if_worse",
    "min_samples",
    "min_abs_association",
    "association_saturation",
    "confounding_threshold",
    "corrected_de",
}
UV_REQUIRED_KEYS = ("factors_file",)
UV_CORRECTED_DE_ALLOWED_KEYS = {
    "enabled",
    "method",
    "group_column",
    "numerator",
    "denominator",
    "covariates",
    "padj_threshold",
    "lfc_threshold",
    "label",
}
UV_DEFAULTS = {
    "factors_file": None,
    "sample_column": None,
    "factor_columns": [],
    "weight_column": None,
    "log2_pre_transform": True,
    "pseudo_count": "individual",
    "association_metric": "spearman",
    "gene_weighting": "association",
    "sample_weighting": "file",
    "rounds": 1,
    "weight_decay": 0.5,
    "max_correction_ratio": 2.0,
    "revert_if_worse": True,
    "min_samples": 4,
    "min_abs_association": 0.3,
    "association_saturation": 0.6,
    "confounding_threshold": 0.8,
    "corrected_de": {
        "enabled": False,
        "method": "ols",
        "group_column": None,
        "numerator": None,
        "denominator": None,
        "covariates": [],
        "padj_threshold": 0.05,
        "lfc_threshold": 1.0,
        "label": "uvf_adjusted",
    },
}
_MISSING_TOKENS = {"", "NA", "NAN", "NULL", "N/A"}


def normalize_missing(value):
    """Normalize empty/NA-like metadata tokens to None (never imputed)."""
    if value is None:
        return None
    s = str(value).strip()
    if s.upper() in _MISSING_TOKENS:
        return None
    return s


def _is_number(value):
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _clean_string(value, field, errors, *, required=True):
    if value is None:
        if required:
            errors.append(f"`unwanted_variation.{field}` is required")
        return None
    if not isinstance(value, str) or not value.strip():
        errors.append(f"`unwanted_variation.{field}` must be a non-empty string")
        return None
    return value.strip()


def _clean_optional_string(value, field, errors):
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        errors.append(f"`unwanted_variation.{field}` must be a non-empty string or null")
        return None
    return value.strip()


def _clean_string_list(value, field, errors):
    if value is None:
        return []
    if not isinstance(value, list) or any(not isinstance(v, str) or not v.strip() for v in value):
        errors.append(f"`unwanted_variation.{field}` must be a list of non-empty column names")
        return []
    cleaned = [v.strip() for v in value]
    if len(set(cleaned)) != len(cleaned):
        errors.append(f"`unwanted_variation.{field}` contains duplicate column names")
    return cleaned


def _resolve_corrected_de(raw, errors):
    cfg = copy.deepcopy(UV_DEFAULTS["corrected_de"])
    if raw is None:
        return cfg
    if not isinstance(raw, dict):
        errors.append("`unwanted_variation.corrected_de` must be a mapping")
        return cfg
    for key in raw:
        if key not in UV_CORRECTED_DE_ALLOWED_KEYS:
            errors.append(f"unknown `unwanted_variation.corrected_de` configuration key: {key!r}")
    if "enabled" in raw and raw.get("enabled") is not None:
        if not isinstance(raw.get("enabled"), bool):
            errors.append("`unwanted_variation.corrected_de.enabled` must be a boolean")
        else:
            cfg["enabled"] = bool(raw.get("enabled"))
    method = raw.get("method", cfg["method"])
    if method is None:
        method = UV_DEFAULTS["corrected_de"]["method"]
    if not isinstance(method, str) or method not in UV_DE_METHODS:
        errors.append(
            "`unwanted_variation.corrected_de.method` must be one of "
            f"{list(UV_DE_METHODS)}, got {method!r}"
        )
    else:
        cfg["method"] = method
    for key in ("group_column", "numerator", "denominator"):
        val = raw.get(key)
        if val is not None:
            if not isinstance(val, str) or not val.strip():
                errors.append(
                    f"`unwanted_variation.corrected_de.{key}` must be a non-empty string or null"
                )
            else:
                cfg[key] = val.strip()
    covariates = raw.get("covariates")
    if covariates is None:
        covariates = []
    cfg["covariates"] = _clean_string_list(covariates, "corrected_de.covariates", errors)
    if "padj_threshold" in raw and raw.get("padj_threshold") is not None:
        val = raw.get("padj_threshold")
        if not _is_number(val) or not (0 < float(val) <= 1):
            errors.append("`unwanted_variation.corrected_de.padj_threshold` must be > 0 and <= 1")
        else:
            cfg["padj_threshold"] = float(val)
    if "lfc_threshold" in raw and raw.get("lfc_threshold") is not None:
        val = raw.get("lfc_threshold")
        if not _is_number(val) or float(val) < 0:
            errors.append("`unwanted_variation.corrected_de.lfc_threshold` must be >= 0")
        else:
            cfg["lfc_threshold"] = float(val)
    if "label" in raw and raw.get("label") is not None:
        label = raw.get("label")
        if not isinstance(label, str) or not label.strip():
            errors.append("`unwanted_variation.corrected_de.label` must be a non-empty string")
        else:
            cfg["label"] = label.strip()
    if cfg["enabled"]:
        if not cfg.get("group_column"):
            errors.append(
                "`unwanted_variation.corrected_de.enabled: true` requires "
                "`corrected_de.group_column` in the samples table"
            )
        for key in ("numerator", "denominator"):
            if not cfg.get(key):
                errors.append(
                    f"`unwanted_variation.corrected_de.enabled: true` requires `corrected_de.{key}`"
                )
        if (
            cfg.get("numerator")
            and cfg.get("denominator")
            and (cfg["numerator"] == cfg["denominator"])
        ):
            errors.append(
                "`unwanted_variation.corrected_de.numerator` and "
                "`corrected_de.denominator` must differ"
            )
        if cfg.get("group_column") and cfg["group_column"] in cfg["covariates"]:
            errors.append(
                "`unwanted_variation.corrected_de.covariates` must not include "
                f"the group column {cfg['group_column']!r}"
            )
    return cfg


def resolve_unwanted_variation_config(raw):
    """Resolve defaults and structural checks for an `unwanted_variation:` block.

    Returns ``(resolved_cfg, errors)``.  ``resolved_cfg`` is present even when
    errors are found (best effort) so callers can still inspect fields.
    """
    errors = []
    cfg = copy.deepcopy(UV_DEFAULTS)
    if not isinstance(raw, dict):
        return cfg, ["`unwanted_variation` must be a mapping"]

    for key in raw:
        if key not in UV_ALLOWED_KEYS:
            errors.append(f"unknown `unwanted_variation` configuration key: {key!r}")
    for key in UV_REQUIRED_KEYS:
        if key not in raw or raw.get(key) is None:
            errors.append(f"`unwanted_variation.{key}` is required")

    if "factors_file" in raw:
        cfg["factors_file"] = _clean_string(raw.get("factors_file"), "factors_file", errors)
    if "sample_column" in raw:
        cfg["sample_column"] = _clean_optional_string(
            raw.get("sample_column"), "sample_column", errors
        )
    if "weight_column" in raw:
        cfg["weight_column"] = _clean_optional_string(
            raw.get("weight_column"), "weight_column", errors
        )
    cfg["factor_columns"] = _clean_string_list(raw.get("factor_columns"), "factor_columns", errors)
    if cfg["sample_column"] and cfg["sample_column"] in cfg["factor_columns"]:
        errors.append(
            "`unwanted_variation.factor_columns` must not include the sample ID "
            f"column {cfg['sample_column']!r}"
        )
    if cfg["weight_column"] and cfg["weight_column"] in cfg["factor_columns"]:
        errors.append(
            "`unwanted_variation.factor_columns` must not include the weight "
            f"column {cfg['weight_column']!r}"
        )
    if (
        cfg["sample_column"]
        and cfg["weight_column"]
        and cfg["sample_column"] == cfg["weight_column"]
    ):
        errors.append("`unwanted_variation.sample_column` and `weight_column` must differ")

    if "log2_pre_transform" in raw and raw.get("log2_pre_transform") is not None:
        val = raw.get("log2_pre_transform")
        if not isinstance(val, bool):
            errors.append("`unwanted_variation.log2_pre_transform` must be a boolean")
        else:
            cfg["log2_pre_transform"] = bool(val)

    if "pseudo_count" in raw and raw.get("pseudo_count") is not None:
        val = raw.get("pseudo_count")
        if isinstance(val, bool):
            errors.append(
                "`unwanted_variation.pseudo_count` must be 'individual', 'average' "
                "or a positive finite number"
            )
        elif isinstance(val, str):
            if val not in UV_PSEUDO_POLICIES:
                errors.append(
                    "`unwanted_variation.pseudo_count` must be one of "
                    f"{list(UV_PSEUDO_POLICIES)} or a positive finite number, got {val!r}"
                )
            else:
                cfg["pseudo_count"] = val
        elif _is_number(val) and float(val) > 0:
            cfg["pseudo_count"] = float(val)
        else:
            errors.append(
                "`unwanted_variation.pseudo_count` must be 'individual', 'average' "
                f"or a positive finite number, got {val!r}"
            )
    if cfg["log2_pre_transform"] is False and "pseudo_count" in raw:
        errors.append(
            "`unwanted_variation.pseudo_count` only applies when "
            "`log2_pre_transform: true`; remove it or enable log2 pre-transform "
            "(conflicting options)"
        )

    for key, allowed in (
        ("association_metric", UV_ASSOCIATION_METRICS),
        ("gene_weighting", UV_GENE_WEIGHTINGS),
        ("sample_weighting", UV_SAMPLE_WEIGHTINGS),
    ):
        if key in raw and raw.get(key) is not None:
            val = raw.get(key)
            if not isinstance(val, str) or val not in allowed:
                errors.append(
                    f"`unwanted_variation.{key}` must be one of {list(allowed)}, got {val!r}"
                )
            else:
                cfg[key] = val

    def _number(
        key, *, lower=None, upper=None, exclusive_lower=False, integer=False, exclusive_upper=False
    ):
        if key not in raw or raw.get(key) is None:
            return
        val = raw.get(key)
        if isinstance(val, bool) or not isinstance(val, (int, float)):
            errors.append(f"`unwanted_variation.{key}` must be a finite number")
            return
        if not math.isfinite(float(val)):
            errors.append(f"`unwanted_variation.{key}` must be a finite number")
            return
        if integer and not isinstance(val, int):
            errors.append(f"`unwanted_variation.{key}` must be an integer")
            return
        if lower is not None:
            if exclusive_lower and val <= lower:
                errors.append(f"`unwanted_variation.{key}` must be > {lower}")
                return
            if not exclusive_lower and val < lower:
                errors.append(f"`unwanted_variation.{key}` must be >= {lower}")
                return
        if upper is not None:
            if exclusive_upper and val >= upper:
                errors.append(f"`unwanted_variation.{key}` must be < {upper}")
                return
            if not exclusive_upper and val > upper:
                errors.append(f"`unwanted_variation.{key}` must be <= {upper}")
                return
        cfg[key] = int(val) if integer else float(val)

    _number("rounds", lower=1, upper=50, integer=True)
    _number("weight_decay", lower=0, upper=1, exclusive_lower=True)
    _number("max_correction_ratio", lower=1, exclusive_lower=True)
    _number("min_samples", lower=3, integer=True)
    _number("min_abs_association", lower=0, upper=1, exclusive_upper=True)
    _number("association_saturation", lower=0, upper=1, exclusive_lower=True)
    _number("confounding_threshold", lower=0, upper=1)
    if (
        _is_number(cfg.get("association_saturation"))
        and _is_number(cfg.get("min_abs_association"))
        and cfg["association_saturation"] <= cfg["min_abs_association"]
    ):
        errors.append(
            "`unwanted_variation.association_saturation` "
            f"({cfg['association_saturation']}) must be > "
            f"`min_abs_association` ({cfg['min_abs_association']}); "
            "adjust the weighting thresholds (conflicting options)"
        )

    if "revert_if_worse" in raw and raw.get("revert_if_worse") is not None:
        val = raw.get("revert_if_worse")
        if not isinstance(val, bool):
            errors.append("`unwanted_variation.revert_if_worse` must be a boolean")
        else:
            cfg["revert_if_worse"] = bool(val)

    if cfg["sample_weighting"] == "uniform" and raw.get("weight_column") is not None:
        errors.append(
            "`unwanted_variation.weight_column` conflicts with "
            "`sample_weighting: uniform`; omit weight_column or use "
            "`sample_weighting: file`"
        )

    cfg["corrected_de"] = _resolve_corrected_de(raw.get("corrected_de"), errors)
    return cfg, errors


def _extract_sample_names_from_samples(header, rows):
    """Extract canonical sample IDs from a samples table header/rows."""
    if not header:
        return []
    header = [str(h).strip() for h in header]
    if "Sample names" in header:
        idx = header.index("Sample names")
    else:
        idx = 0
    names = []
    for row in rows:
        cell = str(row[idx]).strip() if idx < len(row) else ""
        names.append(cell)
    return names


def validate_unwanted_variation_rows(
    header, rows, cfg, sample_names=None, samples_header=None, samples_rows=None
):
    """Validate a factors TSV against a resolved UVF config.

    Returns a dict with ``errors``, ``warnings``, ``summary`` and ``records``.
    All validation is strict: misplaced/duplicate/missing samples, non-numeric
    or missing factor values, invalid/negative weights and sample alignment
    mismatches are errors (never imputed or silently dropped).
    """
    errors = []
    warnings = []
    header = [str(h).strip() for h in (header or [])]
    rows = [list(r) for r in (rows or [])]
    if not header:
        errors.append("factors TSV is empty (no header row)")
        return {
            "errors": errors,
            "warnings": warnings,
            "summary": {},
            "records": [],
            "sample_column": None,
            "weight_column": None,
            "factor_columns": [],
            "resolved_factors": [],
        }

    # ---- resolve sample ID column ------------------------------------------
    explicit_sample = cfg.get("sample_column")
    if explicit_sample:
        if explicit_sample not in header:
            errors.append(
                f"`unwanted_variation.sample_column` {explicit_sample!r} is not a "
                f"column in the factors TSV: {header}"
            )
            sample_col = None
            sample_source = "explicit_missing"
        else:
            sample_col = explicit_sample
            sample_source = "sample_column"
    elif "sample_id" in header:
        sample_col = "sample_id"
        sample_source = "sample_id_column"
    else:
        sample_col = header[0]
        sample_source = "first_column"

    # ---- resolve weight column ---------------------------------------------
    explicit_weight = cfg.get("weight_column")
    sample_weighting = cfg.get("sample_weighting", "file")
    if sample_weighting == "uniform":
        weight_col = None
        weight_source = "uniform"
    elif explicit_weight:
        if explicit_weight not in header:
            errors.append(
                f"`unwanted_variation.weight_column` {explicit_weight!r} is not a "
                f"column in the factors TSV: {header}"
            )
            weight_col = None
            weight_source = "explicit_missing"
        elif explicit_weight == sample_col:
            errors.append(
                f"`unwanted_variation.weight_column` cannot be the sample ID column {weight_col!r}"
            )
            weight_col = None
            weight_source = "conflict"
        else:
            weight_col = explicit_weight
            weight_source = "weight_column"
    elif "weight" in header and "weight" not in cfg.get("factor_columns", []):
        weight_col = "weight"
        weight_source = "auto_weight_column"
    else:
        weight_col = None
        weight_source = "none"

    # ---- resolve factor columns --------------------------------------------
    explicit_factors = list(cfg.get("factor_columns") or [])
    if explicit_factors:
        missing = [c for c in explicit_factors if c not in header]
        if missing:
            errors.append(
                "`unwanted_variation.factor_columns` references column(s) not found "
                f"in the factors TSV: {missing}"
            )
        resolved_factors = []
        for c in explicit_factors:
            if c not in header:
                continue
            if c == sample_col:
                errors.append(
                    "`unwanted_variation.factor_columns` must not include the sample "
                    f"ID column {c!r}"
                )
                continue
            if weight_col is not None and c == weight_col:
                errors.append(
                    "`unwanted_variation.factor_columns` must not include the weight "
                    f"column {c!r}; set `weight_column` to null or remove it from "
                    "factor_columns"
                )
                continue
            resolved_factors.append(c)
    else:
        resolved_factors = [
            c for c in header if c != sample_col and (weight_col is None or c != weight_col)
        ]
    if not resolved_factors:
        errors.append(
            "factors TSV has no usable numeric factor columns after excluding the "
            "sample ID and weight columns"
        )

    records = []
    factor_values = {c: [] for c in resolved_factors}
    weights_raw = []
    seen_samples = {}
    for idx, row in enumerate(rows, start=1):

        def cell(column):
            if column is None:
                return ""
            j = header.index(column)
            return str(row[j]).strip() if j < len(row) else ""

        sample = cell(sample_col) if sample_col is not None else ""
        rec = {"row": idx, "sample": sample, "values": {}, "weight": None, "errors": []}
        if not sample:
            msg = f"row {idx}: missing/empty sample identifier"
            errors.append(msg)
            rec["errors"].append(msg)
        elif sample in seen_samples:
            msg = (
                f"duplicate sample in factors TSV: {sample!r} (rows "
                f"{seen_samples[sample]} and {idx})"
            )
            errors.append(msg)
            rec["errors"].append(msg)
        else:
            seen_samples[sample] = idx
        for col in resolved_factors:
            raw_v = cell(col)
            norm = normalize_missing(raw_v)
            val = parse_finite_number(norm) if norm is not None else None
            if norm is None:
                msg = f"row {idx} sample {sample or '?'}: missing factor value in column {col!r}"
                errors.append(msg)
                rec["errors"].append(msg)
                factor_values[col].append(None)
            elif val is None:
                msg = (
                    f"row {idx} sample {sample or '?'}: non-numeric factor value "
                    f"{raw_v!r} in column {col!r}"
                )
                errors.append(msg)
                rec["errors"].append(msg)
                factor_values[col].append(None)
            else:
                rec["values"][col] = float(val)
                factor_values[col].append(float(val))
        if weight_col is not None:
            raw_w = cell(weight_col)
            norm_w = normalize_missing(raw_w)
            val_w = parse_finite_number(norm_w) if norm_w is not None else None
            if norm_w is None:
                msg = (
                    f"row {idx} sample {sample or '?'}: missing weight value in "
                    f"column {weight_col!r}"
                )
                errors.append(msg)
                rec["errors"].append(msg)
            elif val_w is None:
                msg = (
                    f"row {idx} sample {sample or '?'}: non-numeric weight "
                    f"{raw_w!r} in column {weight_col!r}"
                )
                errors.append(msg)
                rec["errors"].append(msg)
            elif float(val_w) <= 0:
                msg = (
                    f"row {idx} sample {sample or '?'}: invalid weight {val_w} in "
                    f"column {weight_col!r} (weights must be finite numbers > 0)"
                )
                errors.append(msg)
                rec["errors"].append(msg)
            else:
                rec["weight"] = float(val_w)
                weights_raw.append(float(val_w))
        else:
            rec["weight"] = 1.0
            weights_raw.append(1.0)
        records.append(rec)

    # ---- sample alignment --------------------------------------------------
    sample_names_list = None
    if sample_names is not None:
        sample_names_list = [str(s).strip() for s in sample_names]
    elif samples_header is not None:
        sample_names_list = _extract_sample_names_from_samples(samples_header, samples_rows or [])
    factor_samples = [r["sample"] for r in records if r["sample"]]
    missing_in_factors = []
    extra_in_factors = []
    order_matches = None
    if sample_names_list is not None:
        if not sample_names_list:
            errors.append("samples table contains no sample rows for alignment")
        if any(not s for s in sample_names_list):
            errors.append("samples table contains empty sample identifiers")
        if len(set(sample_names_list)) != len(sample_names_list):
            errors.append("samples table contains duplicate sample identifiers")
        sample_set = set(sample_names_list)
        factor_set = set(factor_samples)
        missing_in_factors = sorted(sample_set - factor_set)
        extra_in_factors = sorted(factor_set - sample_set)
        if missing_in_factors:
            errors.append(
                "sample alignment mismatch: samples present in samples table but "
                f"missing from factors TSV: {missing_in_factors}"
            )
        if extra_in_factors:
            errors.append(
                "sample alignment mismatch: factors TSV contains sample(s) not "
                f"present in samples table: {extra_in_factors}"
            )
        order_matches = factor_samples == sample_names_list

    # ---- factor column diagnostics -----------------------------------------
    factor_summaries = []
    usable_factors = []
    for col in resolved_factors:
        vals = [v for v in factor_values[col] if v is not None]
        n_present = len(vals)
        n_missing = len(rows) - n_present
        if vals:
            vmin = min(vals)
            vmax = max(vals)
            vmean = sum(vals) / len(vals)
            constant = (vmax - vmin) <= 1e-12 * max(1.0, abs(vmax), abs(vmin))
        else:
            vmin = vmax = vmean = None
            constant = False
        if n_present == 0:
            errors.append(f"factor column {col!r} has no values")
            status = "empty"
        elif n_missing > 0:
            status = "invalid_missing_values"
        elif constant:
            status = "constant"
            warnings.append(
                {
                    "code": "factor_constant",
                    "message": (
                        f"factor column {col!r} is constant across samples and is "
                        "excluded from correction (recorded explicitly)"
                    ),
                    "column": col,
                }
            )
        else:
            status = "usable"
            usable_factors.append(col)
        factor_summaries.append(
            {
                "column": col,
                "n_present": n_present,
                "n_missing": n_missing,
                "min": vmin,
                "max": vmax,
                "mean": vmean,
                "constant": bool(constant),
                "status": status,
            }
        )
    if (
        resolved_factors
        and not usable_factors
        and not any(e.startswith("factors TSV has no usable") for e in errors)
    ):
        errors.append(
            "no usable non-constant numeric factor columns in factors TSV "
            f"(candidate columns: {resolved_factors})"
        )

    # ---- sample count / weight guards --------------------------------------
    min_samples = cfg.get("min_samples", 4)
    if len(rows) < min_samples:
        errors.append(
            f"factors TSV has {len(rows)} sample row(s) but min_samples={min_samples} is required"
        )
    weights_summary = None
    if weight_col is not None:
        if weights_raw:
            weights_summary = {
                "min": min(weights_raw),
                "max": max(weights_raw),
                "mean": sum(weights_raw) / len(weights_raw),
                "sum": sum(weights_raw),
                "n": len(weights_raw),
                "normalized": False,
            }
        if weights_raw and sum(weights_raw) <= 0:
            errors.append("weight column values must have a positive sum")

    summary = {
        "n_rows": len(rows),
        "n_samples_table": len(sample_names_list) if sample_names_list is not None else None,
        "n_matched": len(set(factor_samples) & set(sample_names_list))
        if sample_names_list is not None
        else None,
        "missing_in_factors": missing_in_factors,
        "extra_in_factors": extra_in_factors,
        "order_matches": order_matches,
        "sample_column": sample_col,
        "sample_column_source": sample_source,
        "weight_column": weight_col,
        "weight_column_source": weight_source,
        "factor_columns_requested": explicit_factors,
        "factor_columns_resolved": resolved_factors,
        "factors": factor_summaries,
        "usable_factors": usable_factors,
        "excluded_factors": [f["column"] for f in factor_summaries if f["status"] != "usable"],
        "weights": weights_summary,
        "min_samples": min_samples,
        "association_metric": cfg.get("association_metric"),
        "gene_weighting": cfg.get("gene_weighting"),
        "sample_weighting": sample_weighting,
        "log2_pre_transform": cfg.get("log2_pre_transform"),
        "pseudo_count": cfg.get("pseudo_count"),
        "rounds": cfg.get("rounds"),
        "weight_decay": cfg.get("weight_decay"),
        "max_correction_ratio": cfg.get("max_correction_ratio"),
        "revert_if_worse": cfg.get("revert_if_worse"),
        "min_abs_association": cfg.get("min_abs_association"),
        "association_saturation": cfg.get("association_saturation"),
        "confounding_threshold": cfg.get("confounding_threshold"),
    }
    return {
        "errors": errors,
        "warnings": warnings,
        "summary": summary,
        "records": records,
        "sample_column": sample_col,
        "weight_column": weight_col,
        "factor_columns": resolved_factors,
        "resolved_factors": usable_factors,
    }


def validate_corrected_de_sample_columns(header, rows, cfg):
    """Validate corrected DE group/covariate columns against the samples table.

    Returns ``(errors, warnings, summary)``.
    """
    errors = []
    warnings = []
    de = cfg.get("corrected_de") or {}
    if not de.get("enabled"):
        return errors, warnings, {"status": "skipped", "detail": "corrected_de disabled"}
    header = [str(h).strip() for h in (header or [])]
    rows = rows or []

    def column_values(column):
        if column not in header:
            return None
        j = header.index(column)
        return [str(r[j]).strip() if j < len(r) else "" for r in rows]

    group = de.get("group_column")
    if not group:
        return errors, warnings, {"status": "error", "detail": "group_column missing"}
    vals = column_values(group)
    if vals is None:
        errors.append(
            f"`unwanted_variation.corrected_de.group_column` {group!r} is not a "
            f"column in the samples table: {header}"
        )
        return errors, warnings, {"status": "error", "detail": "group column missing"}
    normalized = [normalize_missing(v) for v in vals]
    if any(v is None for v in normalized):
        errors.append(
            f"`unwanted_variation.corrected_de.group_column` {group!r} contains "
            "missing/empty sample values; corrected DE requires complete groups"
        )
    levels = sorted({v for v in normalized if v is not None})
    if len(levels) < 2:
        errors.append(
            f"`unwanted_variation.corrected_de.group_column` {group!r} must have at "
            f"least two levels, got {levels}"
        )
    for key in ("numerator", "denominator"):
        level = de.get(key)
        if level and level not in levels:
            errors.append(
                f"`unwanted_variation.corrected_de.{key}` {level!r} is not present "
                f"among observed levels of samples column {group!r}: {levels}"
            )
    for cov in de.get("covariates") or []:
        cov_vals = column_values(cov)
        if cov_vals is None:
            errors.append(
                f"`unwanted_variation.corrected_de.covariates` references column "
                f"{cov!r} not found in the samples table: {header}"
            )
            continue
        if cov == group:
            errors.append(
                "`unwanted_variation.corrected_de.covariates` must not include "
                f"the group column {group!r}"
            )
        # covariates may be numeric or categorical; missing values rejected
        if any(normalize_missing(v) is None for v in cov_vals):
            errors.append(
                f"`unwanted_variation.corrected_de.covariates` column {cov!r} "
                "contains missing/empty values"
            )
    summary = {
        "status": "configured" if not errors else "error",
        "group_column": group,
        "numerator": de.get("numerator"),
        "denominator": de.get("denominator"),
        "covariates": list(de.get("covariates") or []),
        "levels": levels,
        "method": de.get("method"),
        "label": de.get("label"),
    }
    return errors, warnings, summary


# Re-exported for callers/tests that parse TSV files directly.
__all__ = [
    "UV_PSEUDO_POLICIES",
    "UV_ASSOCIATION_METRICS",
    "UV_GENE_WEIGHTINGS",
    "UV_SAMPLE_WEIGHTINGS",
    "UV_DE_METHODS",
    "UV_ALLOWED_KEYS",
    "UV_DEFAULTS",
    "normalize_missing",
    "resolve_unwanted_variation_config",
    "validate_unwanted_variation_rows",
    "validate_corrected_de_sample_columns",
    "parse_samples_tsv",
]
