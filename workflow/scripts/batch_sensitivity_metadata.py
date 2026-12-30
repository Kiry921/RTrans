"""Explicit batch-effect sensitivity metadata validation (issue #45).

Batch-effect modelling and sensitivity analysis is opt-in and strictly
metadata-driven:

* the tested ``effect`` (categorical ``factor``, ``numerator`` vs
  ``denominator``) is mandatory and never inferred;
* known batch/technical covariates are declared explicitly via
  ``batch_columns``; surrogate-variable estimation is optional and requires
  ``surrogates.enabled: true`` with explicit guards (method, requested number,
  variance threshold, seed, minimum samples, missingness threshold, residual
  degrees of freedom);
* counts and expression values are never modified or batch-corrected - known
  batch columns and estimated surrogate factors are only added as design
  covariates in adjusted models, and every adjustment is recorded in the
  manifest/report;
* samples with missing effect/batch metadata are excluded explicitly (listed
  in the samples table with reasons, never imputed); a missingness guard
  rejects configurations where the excluded fraction exceeds
  ``max_missing_fraction``;
* confounding between each known batch column and the tested effect is
  quantified (Cramer's V for categorical-categorical, correlation ratio
  eta^2 for numeric batch) and complete confounding is flagged explicitly.

The same rules are implemented in ``workflow/scripts/batch_sensitivity.R`` for
the R step; this Python mirror is used by ``config_validation.py`` (fail-fast
config checks and warnings) and by the unit tests.
"""
from __future__ import annotations

import copy
import math

from rtrans_core.metadata import parse_finite_number, parse_samples_tsv

BS_METHODS = ("residual_svd", "sva")
BS_COUNT_MODELS = ("none", "edgeR_ql")
BS_ALLOWED_KEYS = {
    "effect",
    "batch_columns",
    "reference_levels",
    "surrogates",
    "padj_threshold",
    "lfc_threshold",
    "min_samples",
    "min_residual_df",
    "max_missing_fraction",
    "confounding_threshold",
    "count_model",
}
BS_REQUIRED_KEYS = ("effect",)
BS_SURROGATE_ALLOWED_KEYS = {
    "enabled",
    "method",
    "n_surrogates",
    "max_surrogates",
    "variance_threshold",
    "seed",
}
BS_DEFAULTS = {
    "effect": {"factor": None, "numerator": None, "denominator": None},
    "batch_columns": [],
    "reference_levels": {},
    "surrogates": {
        "enabled": False,
        "method": "residual_svd",
        "n_surrogates": None,
        "max_surrogates": 2,
        "variance_threshold": 0.5,
        "seed": 1,
    },
    "padj_threshold": 0.05,
    "lfc_threshold": 1.0,
    "min_samples": 6,
    "min_residual_df": 3,
    "max_missing_fraction": 0.2,
    "confounding_threshold": 0.8,
    "count_model": "none",
}
_EFFECT_KEYS = ("factor", "numerator", "denominator")
_RESERVED_SAMPLE_COLUMNS = ("Sample names", "File names")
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


def _clean_column(value, field, errors):
    if not isinstance(value, str) or not value.strip():
        errors.append(f"`batch_sensitivity.{field}` must be a non-empty string")
        return None
    val = value.strip()
    if val in _RESERVED_SAMPLE_COLUMNS:
        errors.append(
            f"`batch_sensitivity.{field}` cannot be the reserved column {val!r}; "
            "use a metadata column with explicit values"
        )
        return None
    return val


def resolve_batch_sensitivity_config(raw):
    """Resolve defaults and structural checks for a ``batch_sensitivity:`` block.

    Returns ``(resolved_cfg, errors)``.  ``resolved_cfg`` is present even when
    errors are found (best effort) so callers can still inspect fields.
    """
    errors = []
    cfg = copy.deepcopy(BS_DEFAULTS)
    if not isinstance(raw, dict):
        return cfg, ["`batch_sensitivity` must be a mapping"]

    for key in raw:
        if key not in BS_ALLOWED_KEYS:
            errors.append(f"unknown `batch_sensitivity` configuration key: {key!r}")
    for key in BS_REQUIRED_KEYS:
        if key not in raw or raw.get(key) is None:
            errors.append(f"`batch_sensitivity.{key}` is required")

    # effect mapping
    effect_raw = raw.get("effect")
    if effect_raw is not None:
        if not isinstance(effect_raw, dict):
            errors.append("`batch_sensitivity.effect` must be a mapping with factor/numerator/denominator")
        else:
            for key in effect_raw:
                if key not in _EFFECT_KEYS:
                    errors.append(
                        f"unknown `batch_sensitivity.effect` configuration key: {key!r}"
                    )
            for key in _EFFECT_KEYS:
                if key not in effect_raw or effect_raw.get(key) is None:
                    errors.append(
                        f"`batch_sensitivity.effect.{key}` is required (explicit tested effect)"
                    )
                else:
                    val = effect_raw.get(key)
                    if not isinstance(val, str) or not val.strip():
                        errors.append(
                            f"`batch_sensitivity.effect.{key}` must be a non-empty string"
                        )
                    else:
                        cleaned = val.strip()
                        if key == "factor" and cleaned in _RESERVED_SAMPLE_COLUMNS:
                            errors.append(
                                f"`batch_sensitivity.effect.factor` cannot be the reserved "
                                f"column {cleaned!r}"
                            )
                        else:
                            cfg["effect"][key] = cleaned
            factor = cfg["effect"].get("factor")
            numerator = cfg["effect"].get("numerator")
            denominator = cfg["effect"].get("denominator")
            if numerator and denominator and numerator == denominator:
                errors.append(
                    "`batch_sensitivity.effect.numerator` and "
                    "`batch_sensitivity.effect.denominator` must differ"
                )
            if factor and numerator and denominator:
                for label, val in (("numerator", numerator), ("denominator", denominator)):
                    if val == factor:
                        errors.append(
                            f"`batch_sensitivity.effect.{label}` must differ from "
                            "`batch_sensitivity.effect.factor`"
                        )

    # batch_columns
    batch_cols = raw.get("batch_columns", [])
    if batch_cols is None:
        batch_cols = []
    if not isinstance(batch_cols, list) or any(
        not isinstance(c, str) or not c.strip() for c in batch_cols
    ):
        errors.append(
            "`batch_sensitivity.batch_columns` must be a list of non-empty column names"
        )
        batch_cols = []
    else:
        batch_cols = [c.strip() for c in batch_cols]
        if len(set(batch_cols)) != len(batch_cols):
            errors.append("`batch_sensitivity.batch_columns` contains duplicate column names")
        if any(c in _RESERVED_SAMPLE_COLUMNS for c in batch_cols):
            errors.append(
                "`batch_sensitivity.batch_columns` cannot include reserved sample columns "
                f"{list(_RESERVED_SAMPLE_COLUMNS)}"
            )
        factor = cfg["effect"].get("factor")
        if factor and factor in batch_cols:
            errors.append(
                "`batch_sensitivity.batch_columns` must not include the tested effect "
                f"factor {factor!r}"
            )
    cfg["batch_columns"] = batch_cols

    # surrogates
    surr_raw = raw.get("surrogates")
    surr = copy.deepcopy(BS_DEFAULTS["surrogates"])
    if surr_raw is not None:
        if not isinstance(surr_raw, dict):
            errors.append("`batch_sensitivity.surrogates` must be a mapping")
        else:
            for key in surr_raw:
                if key not in BS_SURROGATE_ALLOWED_KEYS:
                    errors.append(
                        f"unknown `batch_sensitivity.surrogates` configuration key: {key!r}"
                    )
            if "enabled" in surr_raw and surr_raw.get("enabled") is not None:
                if not isinstance(surr_raw.get("enabled"), bool):
                    errors.append("`batch_sensitivity.surrogates.enabled` must be a boolean")
                else:
                    surr["enabled"] = bool(surr_raw.get("enabled"))
            method = surr_raw.get("method", "residual_svd")
            if method is None:
                method = "residual_svd"
            if method not in BS_METHODS:
                errors.append(
                    "`batch_sensitivity.surrogates.method` must be one of "
                    f"{list(BS_METHODS)}, got {method!r}"
                )
            else:
                surr["method"] = method
            if "n_surrogates" in surr_raw:
                val = surr_raw.get("n_surrogates")
                if val is not None:
                    if isinstance(val, bool) or not isinstance(val, int):
                        errors.append(
                            "`batch_sensitivity.surrogates.n_surrogates` must be an integer or null"
                        )
                    elif val < 1:
                        errors.append(
                            "`batch_sensitivity.surrogates.n_surrogates` must be >= 1"
                        )
                    else:
                        surr["n_surrogates"] = val
            if "max_surrogates" in surr_raw:
                val = surr_raw.get("max_surrogates")
                if val is None:
                    val = BS_DEFAULTS["surrogates"]["max_surrogates"]
                if isinstance(val, bool) or not isinstance(val, int):
                    errors.append(
                        "`batch_sensitivity.surrogates.max_surrogates` must be an integer"
                    )
                elif val < 1:
                    errors.append(
                        "`batch_sensitivity.surrogates.max_surrogates` must be >= 1"
                    )
                else:
                    surr["max_surrogates"] = val
            if "variance_threshold" in surr_raw:
                val = surr_raw.get("variance_threshold")
                if val is None:
                    val = BS_DEFAULTS["surrogates"]["variance_threshold"]
                if not _is_number(val):
                    errors.append(
                        "`batch_sensitivity.surrogates.variance_threshold` must be a finite number"
                    )
                elif val <= 0 or val > 1:
                    errors.append(
                        "`batch_sensitivity.surrogates.variance_threshold` must be > 0 and <= 1"
                    )
                else:
                    surr["variance_threshold"] = float(val)
            if "seed" in surr_raw:
                val = surr_raw.get("seed")
                if val is None:
                    val = BS_DEFAULTS["surrogates"]["seed"]
                if isinstance(val, bool) or not isinstance(val, int):
                    errors.append("`batch_sensitivity.surrogates.seed` must be an integer")
                else:
                    surr["seed"] = val
            if (
                surr.get("n_surrogates") is not None
                and surr["n_surrogates"] > surr.get("max_surrogates", 0)
            ):
                errors.append(
                    "`batch_sensitivity.surrogates.n_surrogates` "
                    f"({surr['n_surrogates']}) must be <= "
                    f"`batch_sensitivity.surrogates.max_surrogates` ({surr['max_surrogates']})"
                )
    cfg["surrogates"] = surr

    # reference_levels
    reference_levels = raw.get("reference_levels", {})
    if reference_levels is None:
        reference_levels = {}
    if not isinstance(reference_levels, dict):
        errors.append(
            "`batch_sensitivity.reference_levels` must be a mapping column -> reference level"
        )
        reference_levels = {}
    else:
        clean_ref = {}
        for k, v in reference_levels.items():
            if (
                not isinstance(k, str)
                or not k.strip()
                or not isinstance(v, str)
                or not v.strip()
            ):
                errors.append(
                    "`batch_sensitivity.reference_levels` entries must map non-empty column "
                    "names to non-empty level names"
                )
            else:
                clean_ref[k.strip()] = v.strip()
        reference_levels = clean_ref
        allowed_ref_cols = set(cfg["batch_columns"])
        if cfg["effect"].get("factor"):
            allowed_ref_cols.add(cfg["effect"]["factor"])
        unknown_ref = sorted(k for k in reference_levels if k not in allowed_ref_cols)
        if unknown_ref:
            errors.append(
                "`batch_sensitivity.reference_levels` refers to column(s) not listed in "
                f"`batch_columns` or `effect.factor`: {unknown_ref}"
            )
    cfg["reference_levels"] = reference_levels

    # numeric options
    def _number(key, *, lower=None, upper=None, exclusive_lower=False, integer=False):
        if key not in raw or raw.get(key) is None:
            return
        val = raw.get(key)
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`batch_sensitivity.{key}` must be a finite number")
            return
        if integer and not isinstance(val, int):
            errors.append(f"`batch_sensitivity.{key}` must be an integer")
            return
        if lower is not None:
            if exclusive_lower and val <= lower:
                errors.append(f"`batch_sensitivity.{key}` must be > {lower}")
                return
            if not exclusive_lower and val < lower:
                errors.append(f"`batch_sensitivity.{key}` must be >= {lower}")
                return
        if upper is not None and val > upper:
            errors.append(f"`batch_sensitivity.{key}` must be <= {upper}")
            return
        cfg[key] = val

    _number("padj_threshold", lower=0, upper=1, exclusive_lower=True)
    _number("lfc_threshold", lower=0)
    _number("min_samples", lower=3, integer=True)
    _number("min_residual_df", lower=1, integer=True)
    _number("max_missing_fraction", lower=0, upper=1, exclusive_lower=True)
    if _is_number(cfg.get("max_missing_fraction")) and float(cfg["max_missing_fraction"]) >= 1:
        errors.append("`batch_sensitivity.max_missing_fraction` must be < 1")
    _number("confounding_threshold", lower=0, upper=1)

    count_model = raw.get("count_model", "none")
    if count_model is None:
        count_model = "none"
    if not isinstance(count_model, str) or count_model not in BS_COUNT_MODELS:
        errors.append(
            "`batch_sensitivity.count_model` must be one of "
            f"{list(BS_COUNT_MODELS)}, got {count_model!r}"
        )
    else:
        cfg["count_model"] = count_model

    # at least one explicit adjustment source
    if not cfg["batch_columns"] and not surr.get("enabled"):
        errors.append(
            "`batch_sensitivity` requires at least one adjustment source: non-empty "
            "`batch_columns` or `surrogates.enabled: true` (no automatic adjustment)"
        )

    return cfg, errors


def _cell(row, hindex, column):
    if column is None:
        return ""
    idx = hindex.get(column)
    if idx is None or idx >= len(row):
        return ""
    return str(row[idx]).strip()


def _cramers_v(x, y):
    """Cramer's V and chi-square p-value for two categorical vectors."""
    pairs = [(str(a), str(b)) for a, b in zip(x, y)]
    levels_x = sorted({a for a, _ in pairs})
    levels_y = sorted({b for _, b in pairs})
    if len(levels_x) < 2 or len(levels_y) < 2:
        return None, None, False
    table = {}
    for a, b in pairs:
        table[(a, b)] = table.get((a, b), 0) + 1
    row_sums = {a: sum(1 for xa, _ in pairs if xa == a) for a in levels_x}
    col_sums = {b: sum(1 for _, xb in pairs if xb == b) for b in levels_y}
    n = len(pairs)
    chi2 = 0.0
    for a in levels_x:
        for b in levels_y:
            obs = table.get((a, b), 0)
            exp = row_sums[a] * col_sums[b] / n
            if exp > 0:
                chi2 += (obs - exp) ** 2 / exp
    r = len(levels_x)
    c = len(levels_y)
    v = math.sqrt(max(0.0, chi2 / (n * min(r - 1, c - 1))))
    v = min(1.0, v)
    df = (r - 1) * (c - 1)
    pvalue = _chi2_sf(chi2, df)
    perfect = (all(count <= 1 for count in row_sums.values())
               or all(count <= 1 for count in col_sums.values()))
    return v, pvalue, perfect


def _chi2_sf(x, df):
    """Upper-tail chi-square survival function using the regularized gamma."""
    if df <= 0:
        return float("nan")
    if x <= 0:
        return 1.0
    # Q(k/2, x/2) = gammaincc(k/2, x/2); simple series/continued fraction.
    a = df / 2.0
    z = x / 2.0
    return _gammaincc(a, z)


def _gammaincc(a, x):
    if x < 0 or a <= 0:
        return float("nan")
    if x == 0:
        return 1.0
    if x < a + 1.0:
        # series for P(a,x), then 1 - P
        term = 1.0 / a
        total = term
        n = 1
        while n < 500:
            term *= x / (a + n)
            total += term
            if abs(term) < abs(total) * 1e-14:
                break
            n += 1
        p = total * math.exp(-x + a * math.log(x) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - p))
    # Lentz continued fraction for Q(a,x)
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b if abs(b) > tiny else 1.0 / tiny
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    q = math.exp(-x + a * math.log(x) - math.lgamma(a)) * h
    return max(0.0, min(1.0, q))


def _eta_squared(numeric_values, groups):
    vals = [float(v) for v in numeric_values]
    labels = [str(g) for g in groups]
    if len(set(labels)) < 2 or len(set(vals)) < 2:
        return None, None
    grand = sum(vals) / len(vals)
    ss_total = sum((v - grand) ** 2 for v in vals)
    if ss_total <= 0:
        return None, None
    uniq = sorted(set(labels))
    ss_between = 0.0
    for label in uniq:
        grp = [v for v, g in zip(vals, labels) if g == label]
        ss_between += len(grp) * (sum(grp) / len(grp) - grand) ** 2
    eta2 = max(0.0, min(1.0, ss_between / ss_total))
    k = len(uniq)
    n = len(vals)
    if eta2 >= 0.999:
        pvalue = 0.0
    elif n > k and (ss_total - ss_between) > 0:
        fstat = (ss_between / (k - 1)) / ((ss_total - ss_between) / (n - k))
        # upper tail of F(k-1, n-k) via regularized incomplete beta
        pvalue = _f_sf(fstat, k - 1, n - k)
    else:
        pvalue = float("nan")
    return eta2, pvalue


def _f_sf(fstat, d1, d2):
    if fstat <= 0:
        return 1.0
    if d1 <= 0 or d2 <= 0:
        return float("nan")
    x = d2 / (d2 + d1 * fstat)
    return _betainc(d2 / 2.0, d1 / 2.0, x)


def _betainc(a, b, x):
    """Regularized incomplete beta I_x(a, b)."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(math.log(x) * a + math.log(1.0 - x) * b - lbeta)
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _beta_cf(a, b, x) / a
    return 1.0 - front * _beta_cf(b, a, 1.0 - x) / b


def _beta_cf(a, b, x):
    tiny = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, 500):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return h


def validate_batch_sensitivity_rows(header, rows, cfg):
    """Validate sample-table batch metadata against a resolved config.

    Returns dict with ``records``, ``issues``, ``summary``, ``confounding``
    and ``errors`` (data-level fatal guards).  Samples with missing/invalid
    metadata are excluded explicitly (never imputed) and listed in issues.
    """
    header = [str(h).strip() for h in header]
    hindex = {h: i for i, h in enumerate(header)}
    effect_cfg = cfg.get("effect") or {}
    factor = effect_cfg.get("factor")
    numerator = effect_cfg.get("numerator")
    denominator = effect_cfg.get("denominator")
    batch_columns = list(cfg.get("batch_columns") or [])
    threshold = float(cfg.get("confounding_threshold", 0.8))
    errors = []
    issues = []
    records = []

    sample_col = "Sample names"
    required = [sample_col, factor] + batch_columns
    missing_cols = sorted({c for c in required if c and c not in hindex})
    if missing_cols:
        errors.append(
            "`batch_sensitivity` references column(s) not found in the samples table: "
            f"{missing_cols}"
        )
        summary = {
            "n_rows": len(rows),
            "n_complete": 0,
            "n_excluded": len(rows),
            "excluded_fraction": 1.0 if rows else 0.0,
            "effect_levels": [],
            "numerator": numerator,
            "denominator": denominator,
            "batch_columns": [],
            "n_flagged_confounding": 0,
            "n_complete_confounding": 0,
            "issues_by_code": {},
            "missing_columns": missing_cols,
        }
        return {
            "records": [],
            "issues": [],
            "summary": summary,
            "confounding": [],
            "errors": errors,
        }

    sample_counts = {}
    for row in rows:
        s = _cell(row, hindex, sample_col)
        if s:
            sample_counts[s] = sample_counts.get(s, 0) + 1

    # column type inference across all non-missing values
    col_info = {}
    for col in [factor] + batch_columns:
        vals = [_cell(row, hindex, col) for row in rows]
        present = [normalize_missing(v) for v in vals]
        present = [v for v in present if v is not None]
        if not present:
            col_info[col] = {
                "type": "empty",
                "n_present": 0,
                "n_missing": len(rows),
                "n_unique": 0,
                "constant": False,
                "levels": {},
            }
            continue
        numeric_parsed = [parse_finite_number(v) for v in present]
        is_numeric = col != factor and all(v is not None for v in numeric_parsed)
        levels = {}
        for v in present:
            key = (
                _compact_number(parse_finite_number(v))
                if is_numeric
                else str(v)
            )
            levels[key] = levels.get(key, 0) + 1
        col_info[col] = {
            "type": "numeric" if is_numeric else "categorical",
            "n_present": len(present),
            "n_missing": len(rows) - len(present),
            "n_unique": len(levels),
            "constant": len(present) > 0 and len(levels) < 2,
            "levels": levels,
            "min_level_size": min(levels.values()) if levels else 0,
        }

    factor_info = col_info.get(factor, {})
    effect_levels = sorted(factor_info.get("levels", {}).keys())
    if factor_info.get("type") == "empty":
        errors.append(f"effect factor {factor!r} has no non-missing values in the samples table")
    else:
        for label, level in (("numerator", numerator), ("denominator", denominator)):
            if level is not None and level not in effect_levels:
                errors.append(
                    f"`batch_sensitivity.effect.{label}` {level!r} is not present among "
                    f"observed levels of samples column {factor!r}: {effect_levels}"
                )
        if len(effect_levels) < 2:
            errors.append(
                f"effect factor {factor!r} must have at least two observed levels "
                f"(got {effect_levels})"
            )

    for col, ref_level in (cfg.get("reference_levels") or {}).items():
        if col in col_info:
            if col_info[col].get("type") == "numeric":
                errors.append(
                    f"`batch_sensitivity.reference_levels.{col}` cannot target numeric "
                    f"column {col!r}"
                )
                continue
            levels = col_info[col].get("levels", {})
            if ref_level not in levels:
                errors.append(
                    f"`batch_sensitivity.reference_levels.{col}` reference level "
                    f"{ref_level!r} is not present among values of samples column {col!r}"
                )

    for row_i, row in enumerate(rows, start=1):
        sample = _cell(row, hindex, sample_col)
        codes = []
        details = []
        if not sample:
            codes.append("missing_sample_name")
            details.append("Sample names cell is empty")
        elif sample_counts.get(sample, 0) > 1:
            codes.append("duplicate_sample")
            details.append(f"sample {sample!r} appears {sample_counts[sample]} times")
        effect_value = normalize_missing(_cell(row, hindex, factor))
        if effect_value is None:
            codes.append("missing_effect")
            details.append(f"effect factor column {factor!r} is empty/missing")
        batch_values = {}
        for col in batch_columns:
            val = normalize_missing(_cell(row, hindex, col))
            batch_values[col] = val
            if val is None:
                codes.append("missing_batch")
                details.append(f"batch column {col!r} is empty/missing")
        included = not codes
        records.append({
            "row": row_i,
            "sample": sample,
            "effect_value": effect_value,
            "batch_values": batch_values,
            "included": included,
            "exclusion_codes": sorted(set(codes)),
            "exclusion_detail": "; ".join(details),
        })
        if codes:
            issues.append({
                "row": row_i,
                "sample": sample,
                "field": "metadata",
                "code": codes[0],
                "codes": sorted(set(codes)),
                "severity": "error",
                "detail": "; ".join(details),
            })

    complete = [r for r in records if r["included"]]
    n_total = len(rows)
    n_complete = len(complete)
    n_excluded = n_total - n_complete
    excluded_fraction = (n_excluded / n_total) if n_total else 0.0
    issues_by_code = {}
    for issue in issues:
        for code in issue.get("codes") or [issue["code"]]:
            issues_by_code[code] = issues_by_code.get(code, 0) + 1

    min_samples = int(cfg.get("min_samples", 6))
    max_missing = float(cfg.get("max_missing_fraction", 0.2))
    if excluded_fraction > max_missing + 1e-12:
        errors.append(
            "batch_sensitivity metadata has too many excluded/incomplete samples: "
            f"{n_excluded}/{n_total} ({excluded_fraction:.3f}) > "
            f"max_missing_fraction={max_missing}"
        )
    if n_complete < min_samples:
        errors.append(
            "batch_sensitivity metadata has too few complete samples: "
            f"{n_complete} < min_samples={min_samples}"
        )

    # confounding between each batch column and the tested effect
    confounding = []
    for col in batch_columns:
        info = col_info[col]
        rec_present = [
            (r["effect_value"], r["batch_values"].get(col))
            for r in complete
            if r["effect_value"] is not None and r["batch_values"].get(col) is not None
        ]
        estimate = None
        pvalue = None
        complete_conf = False
        method = "none"
        note = ""
        if info["type"] == "empty":
            note = "empty batch column"
        elif info["constant"]:
            note = "constant batch column (excluded from adjustment design)"
        elif len(rec_present) < 3:
            note = f"insufficient complete pairs ({len(rec_present)} < 3)"
        else:
            eff_vals = [a for a, _ in rec_present]
            b_vals = [b for _, b in rec_present]
            if info["type"] == "numeric":
                method = "correlation_ratio_eta2"
                numeric = [parse_finite_number(v) for v in b_vals]
                estimate, pvalue = _eta_squared(numeric, eff_vals)
                if estimate is not None and estimate >= 0.999:
                    complete_conf = True
                if estimate is None:
                    note = "constant batch or effect variable"
            else:
                method = "cramers_v"
                estimate, pvalue, perfect = _cramers_v(eff_vals, b_vals)
                if estimate is not None:
                    complete_conf = estimate >= 0.999 or perfect
                    if perfect:
                        note = "deterministic/nested mapping between batch and effect levels"
                else:
                    note = "constant batch or effect variable"
        flagged = (
            estimate is not None
            and (complete_conf or estimate >= threshold)
        )
        confounding.append({
            "batch_column": col,
            "effect_factor": factor,
            "batch_type": info["type"],
            "n_samples": len(rec_present),
            "n_batch_levels": info["n_unique"],
            "min_level_size": info["min_level_size"],
            "method": method,
            "estimate": estimate,
            "pvalue": pvalue,
            "threshold": threshold,
            "flagged": bool(flagged),
            "complete_confounding": bool(complete_conf),
            "note": note,
        })

    batch_summary = []
    for col in batch_columns:
        info = col_info[col]
        batch_summary.append({
            "name": col,
            "type": info["type"],
            "n_present": info["n_present"],
            "n_missing": info["n_missing"],
            "n_unique": info["n_unique"],
            "min_level_size": info["min_level_size"],
            "constant": bool(info["constant"]),
        })

    summary = {
        "n_rows": n_total,
        "n_samples": len({r["sample"] for r in records if r["sample"]}),
        "n_complete": n_complete,
        "n_excluded": n_excluded,
        "excluded_fraction": round(excluded_fraction, 6),
        "n_excluded_missing_effect": issues_by_code.get("missing_effect", 0),
        "n_excluded_missing_batch": issues_by_code.get("missing_batch", 0),
        "excluded_samples": [r["sample"] for r in records if not r["included"] and r["sample"]],
        "effect_factor": factor,
        "effect_levels": effect_levels,
        "numerator": numerator,
        "denominator": denominator,
        "batch_columns": batch_summary,
        "n_flagged_confounding": sum(1 for row in confounding if row["flagged"]),
        "n_complete_confounding": sum(1 for row in confounding if row["complete_confounding"]),
        "issues_by_code": issues_by_code,
        "missing_columns": [],
    }

    return {
        "records": records,
        "issues": issues,
        "summary": summary,
        "confounding": confounding,
        "errors": errors,
    }


def _compact_number(value):
    if value is None:
        return ""
    val = float(value)
    if val == int(val) and abs(val) < 1e15:
        return str(int(val))
    return format(val, ".15g")


__all__ = [
    "BS_ALLOWED_KEYS",
    "BS_DEFAULTS",
    "BS_METHODS",
    "BS_SURROGATE_ALLOWED_KEYS",
    "normalize_missing",
    "parse_samples_tsv",
    "resolve_batch_sensitivity_config",
    "validate_batch_sensitivity_rows",
]
