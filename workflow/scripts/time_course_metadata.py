"""Explicit time-course metadata validation and schedule diagnostics (issue #23).

Time-course analysis is opt-in and strictly metadata-driven:

* ``time_column`` and explicit ``time_unit`` (hours/days/weeks/months/years)
  are required; units are never assumed or converted implicitly;
* time values must be finite numbers; an optional explicit ``timepoint_order``
  must be strictly increasing and must cover all observed time values;
* optional subject metadata coordinates repeated observations with the
  paired/repeated-measures design (issue #22): ``time_course.subject_column``
  wins, otherwise ``paired.subject_column`` is used explicitly and the source
  is recorded (never silently inferred);
* record-level problems (missing sample/time/subject/group/covariate,
  non-numeric/non-finite time, duplicate samples, duplicate subject x timepoint
  observations, timepoints outside explicit order) are reported in an explicit
  issue table and excluded - never imputed or silently ordered;
* schedule diagnostics flag requested-but-missing timepoints, sparse
  timepoints and sparse/missing group x timepoint cells without excluding
  records.

The same rules are implemented in ``workflow/scripts/time_course.R`` for the R
step; this Python mirror is used by ``config_validation.py`` (fail-fast config
checks and warnings) and by the unit tests.
"""
from __future__ import annotations

import copy
import csv
import math
import re

TIME_COURSE_TIME_UNITS = ("hours", "days", "weeks", "months", "years")
TIME_COURSE_TREND_MODELS = ("linear", "spline")
TIME_COURSE_PADJ_METHODS = ("BH",)
TIME_COURSE_SUBJECT_EFFECTS = ("fixed",)
TIME_COURSE_HYPOTHESES = (
    "time_effect",
    "group_by_time",
    "within_subject_time_effect",
    "timepoint_contrasts",
)
TIME_COURSE_REQUIRED_KEYS = ("time_column", "time_unit")
TIME_COURSE_ALLOWED_KEYS = set(TIME_COURSE_REQUIRED_KEYS) | {
    "timepoint_order",
    "subject_column",
    "subject_effect",
    "group_column",
    "covariates",
    "reference_levels",
    "hypotheses",
    "trend_model",
    "spline_df",
    "padj_threshold",
    "lfc_threshold",
    "ci_level",
    "padj_method",
    "min_samples",
    "min_samples_per_timepoint",
    "min_replicates",
    "min_timepoints",
    "top_genes",
}
TIME_COURSE_DEFAULTS = {
    "time_column": None,
    "time_unit": None,
    "timepoint_order": None,
    "subject_column": None,
    "subject_effect": "fixed",
    "group_column": None,
    "covariates": [],
    "reference_levels": {},
    "hypotheses": list(TIME_COURSE_HYPOTHESES),
    "trend_model": "linear",
    "spline_df": 3,
    "padj_threshold": 0.05,
    "lfc_threshold": 1.0,
    "ci_level": 0.95,
    "padj_method": "BH",
    "min_samples": 4,
    "min_samples_per_timepoint": 2,
    "min_replicates": 2,
    "min_timepoints": 2,
    "top_genes": 20,
}

_NUMERIC_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
_RESERVED_SAMPLE_COLUMNS = ("Sample names", "File names")


def normalize_time_unit(value):
    """Normalize a time unit label; returns None if unknown."""
    if value is None:
        return None
    s = str(value).strip().lower()
    aliases = {
        "hour": "hours", "hours": "hours", "h": "hours", "hr": "hours", "hrs": "hours",
        "day": "days", "days": "days", "d": "days",
        "week": "weeks", "weeks": "weeks", "wk": "weeks", "wks": "weeks",
        "month": "months", "months": "months", "mo": "months", "mos": "months",
        "year": "years", "years": "years", "yr": "years", "yrs": "years",
    }
    return aliases.get(s)


def parse_finite_number(raw):
    if raw is None:
        return None
    s = str(raw).strip()
    if not s or not _NUMERIC_RE.match(s):
        return None
    try:
        val = float(s)
    except ValueError:
        return None
    return val if math.isfinite(val) else None


def format_time_value(value):
    """Canonical compact string for a finite numeric time value."""
    if value is None or not math.isfinite(float(value)):
        return ""
    val = float(value)
    if val == int(val) and abs(val) < 1e15:
        return str(int(val))
    return format(val, ".15g")


def parse_samples_tsv(path):
    """Read a samples TSV as (header, rows) with raw string cells."""
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        return [], []
    header = [h.strip() for h in rows[0]]
    return header, rows[1:]


def _is_number(value):
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _clean_str(value, field, errors, *, allow_none=True, reserved=False):
    if value is None:
        if allow_none:
            return None
        errors.append(f"`time_course.{field}` is required and must be a non-empty string")
        return None
    if not isinstance(value, str) or not value.strip():
        errors.append(f"`time_course.{field}` must be a non-empty string" + (" or null" if allow_none else ""))
        return None
    val = value.strip()
    if reserved and val in _RESERVED_SAMPLE_COLUMNS:
        errors.append(
            f"`time_course.{field}` cannot be the reserved column {val!r}; "
            "use a metadata column with explicit values"
        )
        return None
    return val


def resolve_time_course_config(raw, paired=None):
    """Resolve defaults and structural checks for a `time_course:` block.

    Returns ``(resolved_cfg, errors)``.  ``resolved_cfg`` is present even when
    errors are found (best effort) so callers can still inspect fields.
    """
    errors = []
    defaults = copy.deepcopy(TIME_COURSE_DEFAULTS)
    if not isinstance(raw, dict):
        return defaults, ["`time_course` must be a mapping"]

    for key in raw:
        if key not in TIME_COURSE_ALLOWED_KEYS:
            errors.append(f"unknown `time_course` configuration key: {key!r}")
    for key in TIME_COURSE_REQUIRED_KEYS:
        if key not in raw or raw.get(key) is None:
            errors.append(
                f"`time_course.{key}` is required (explicit time metadata)"
            )

    cfg = copy.deepcopy(defaults)

    # time_column / time_unit
    if "time_column" in raw:
        cfg["time_column"] = _clean_str(raw.get("time_column"), "time_column", errors,
                                        allow_none=False, reserved=True)
    time_unit = raw.get("time_unit")
    if "time_unit" in raw:
        if not isinstance(time_unit, str) or time_unit not in TIME_COURSE_TIME_UNITS:
            errors.append(
                "`time_course.time_unit` must be one of "
                f"{list(TIME_COURSE_TIME_UNITS)}, got {time_unit!r} "
                "(units are never assumed or converted implicitly)"
            )
        else:
            cfg["time_unit"] = time_unit

    # optional strings
    cfg["group_column"] = _clean_str(raw.get("group_column"), "group_column", errors,
                                     allow_none=True, reserved=True)

    paired = paired if isinstance(paired, dict) else {}
    paired_sc = paired.get("subject_column")
    if isinstance(paired_sc, str):
        paired_sc = paired_sc.strip() or None
    else:
        paired_sc = None

    raw_has_sc = "subject_column" in raw
    raw_sc_val = raw.get("subject_column")
    explicit_sc = None
    if raw_has_sc and raw_sc_val is not None:
        explicit_sc = _clean_str(raw_sc_val, "subject_column", errors,
                                 allow_none=False, reserved=True)
    elif raw_has_sc and raw_sc_val is None:
        # explicit null still allows documented coordination with paired metadata
        explicit_sc = None

    if explicit_sc and paired_sc and explicit_sc != paired_sc:
        errors.append(
            "`time_course.subject_column` "
            f"({explicit_sc!r}) conflicts with `paired.subject_column` "
            f"({paired_sc!r}); repeated observations must use one subject ID column"
        )
    if explicit_sc:
        cfg["subject_column"] = explicit_sc
        cfg["subject_column_source"] = "time_course.subject_column"
    elif raw_has_sc and raw_sc_val is None:
        cfg["subject_column"] = None
        cfg["subject_column_source"] = None
    elif paired_sc:
        cfg["subject_column"] = paired_sc
        cfg["subject_column_source"] = "paired.subject_column"
    else:
        cfg["subject_column"] = None
        cfg["subject_column_source"] = None
    if paired_sc:
        cfg["paired_subject_column"] = paired_sc
    else:
        cfg["paired_subject_column"] = None

    # subject_effect / trend_model / padj_method
    se = raw.get("subject_effect", "fixed")
    if se is None:
        se = "fixed"
    if se not in TIME_COURSE_SUBJECT_EFFECTS:
        errors.append(
            f"`time_course.subject_effect`={se!r} is not supported; only 'fixed' "
            "subject effects are implemented (coordinate with paired.subject_effect; "
            "no random/mixed models)"
        )
    else:
        cfg["subject_effect"] = se

    tm = raw.get("trend_model", "linear")
    if tm is None:
        tm = "linear"
    if tm not in TIME_COURSE_TREND_MODELS:
        errors.append(
            f"`time_course.trend_model` must be one of {list(TIME_COURSE_TREND_MODELS)}"
        )
    else:
        cfg["trend_model"] = tm

    pm = raw.get("padj_method", "BH")
    if pm is None:
        pm = "BH"
    if pm not in TIME_COURSE_PADJ_METHODS:
        errors.append(
            f"`time_course.padj_method` must be one of {list(TIME_COURSE_PADJ_METHODS)}"
        )
    else:
        cfg["padj_method"] = pm

    # covariates / reference_levels
    covariates = raw.get("covariates", [])
    if covariates is None:
        covariates = []
    if not isinstance(covariates, list) or any(
        not isinstance(c, str) or not c.strip() for c in covariates
    ):
        errors.append("`time_course.covariates` must be a list of non-empty column names")
        covariates = []
    else:
        covariates = [c.strip() for c in covariates]
        if len(set(covariates)) != len(covariates):
            errors.append("`time_course.covariates` contains duplicate column names")
    cfg["covariates"] = covariates

    reference_levels = raw.get("reference_levels", {})
    if reference_levels is None:
        reference_levels = {}
    if not isinstance(reference_levels, dict):
        errors.append("`time_course.reference_levels` must be a mapping column -> reference level")
        reference_levels = {}
    else:
        clean_ref = {}
        for k, v in reference_levels.items():
            if not isinstance(k, str) or not k.strip() or not isinstance(v, str) or not v.strip():
                errors.append(
                    "`time_course.reference_levels` entries must map non-empty column "
                    "names to non-empty level names"
                )
            else:
                clean_ref[k.strip()] = v.strip()
        reference_levels = clean_ref
        allowed_ref_cols = set(covariates)
        if cfg.get("group_column"):
            allowed_ref_cols.add(cfg["group_column"])
        unknown_ref = sorted(k for k in reference_levels if k not in allowed_ref_cols)
        if unknown_ref:
            errors.append(
                "`time_course.reference_levels` refers to column(s) not listed in "
                f"`time_course.covariates` or `time_course.group_column`: {unknown_ref}"
            )
    cfg["reference_levels"] = reference_levels

    # hypotheses
    hyp = raw.get("hypotheses")
    hyp_explicit = hyp is not None
    if hyp is None:
        hyp = list(TIME_COURSE_HYPOTHESES)
    if isinstance(hyp, str):
        hyp = [hyp]
    if not isinstance(hyp, list) or not hyp or any(
        not isinstance(h, str) or not h.strip() for h in hyp
    ):
        errors.append("`time_course.hypotheses` must be a non-empty list of supported hypotheses")
        hyp = list(TIME_COURSE_HYPOTHESES)
    else:
        hyp = [h.strip() for h in hyp]
        invalid = [h for h in hyp if h not in TIME_COURSE_HYPOTHESES]
        if invalid:
            errors.append(
                f"`time_course.hypotheses` contains unsupported value(s) {invalid}; "
                f"supported: {list(TIME_COURSE_HYPOTHESES)}"
            )
        if len(set(hyp)) != len(hyp):
            errors.append("`time_course.hypotheses` contains duplicate values")
        hyp = [h for h in TIME_COURSE_HYPOTHESES if h in hyp]
    cfg["hypotheses"] = hyp
    if hyp_explicit:
        if "group_by_time" in hyp and not cfg.get("group_column"):
            errors.append(
                "`time_course.hypotheses` includes group_by_time but "
                "`time_course.group_column` is not set"
            )
        if "within_subject_time_effect" in hyp and not cfg.get("subject_column"):
            errors.append(
                "`time_course.hypotheses` includes within_subject_time_effect but no "
                "subject column is available (`time_course.subject_column` or "
                "`paired.subject_column`)"
            )

    # timepoint_order
    tpo = raw.get("timepoint_order")
    if tpo is not None:
        if not isinstance(tpo, list) or not tpo:
            errors.append("`time_course.timepoint_order` must be a non-empty list of finite numbers or null")
            tpo = None
        else:
            vals = []
            bad = False
            for item in tpo:
                if not _is_number(item):
                    errors.append(
                        "`time_course.timepoint_order` entries must be finite numbers "
                        f"(got {item!r})"
                    )
                    bad = True
                    break
                vals.append(float(item))
            if not bad:
                if len(set(vals)) != len(vals):
                    errors.append("`time_course.timepoint_order` must not contain duplicate values")
                elif any(vals[i] >= vals[i + 1] for i in range(len(vals) - 1)):
                    errors.append("`time_course.timepoint_order` must be strictly increasing")
                else:
                    tpo = vals
            else:
                tpo = None
    cfg["timepoint_order"] = tpo

    # role column collisions
    role_cols = {
        "time_column": cfg.get("time_column"),
        "subject_column": cfg.get("subject_column"),
        "group_column": cfg.get("group_column"),
    }
    seen_roles = {}
    for role, col in role_cols.items():
        if not col:
            continue
        if col in seen_roles:
            errors.append(
                f"`time_course.{role}` column {col!r} duplicates "
                f"`time_course.{seen_roles[col]}`; each role must use a distinct column"
            )
        else:
            seen_roles[col] = role
    for cov in cfg.get("covariates") or []:
        if cov in seen_roles:
            errors.append(
                f"`time_course.covariates` must not include design role column {cov!r} "
                f"(already used as `time_course.{seen_roles[cov]}`)"
            )

    # numeric options
    def _number(key, *, lower=None, upper=None, exclusive_lower=False, integer=False):
        if key not in raw or raw.get(key) is None:
            return
        val = raw.get(key)
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`time_course.{key}` must be a finite number")
            return
        if integer and not isinstance(val, int):
            errors.append(f"`time_course.{key}` must be an integer")
            return
        if lower is not None:
            if exclusive_lower and val <= lower:
                errors.append(f"`time_course.{key}` must be > {lower}")
                return
            if not exclusive_lower and val < lower:
                errors.append(f"`time_course.{key}` must be >= {lower}")
                return
        if upper is not None and val > upper:
            errors.append(f"`time_course.{key}` must be <= {upper}")
            return
        cfg[key] = val

    _number("padj_threshold", lower=0, upper=1, exclusive_lower=True)
    _number("lfc_threshold", lower=0)
    _number("ci_level", lower=0, upper=1, exclusive_lower=True)
    _number("min_samples", lower=2, integer=True)
    _number("min_samples_per_timepoint", lower=1, integer=True)
    _number("min_replicates", lower=1, integer=True)
    _number("min_timepoints", lower=2, integer=True)
    _number("top_genes", lower=1, integer=True)
    _number("spline_df", lower=2, integer=True)

    return cfg, errors


def _same_time(a, b):
    if a is None or b is None:
        return False
    return abs(float(a) - float(b)) <= 1e-9 * max(1.0, abs(float(a)), abs(float(b)))


def _parse_covariate_value(raw, cov, reference_levels, cov_errors):
    """Return (value, error_code). Categorical columns keep raw strings."""
    if raw == "":
        cov_errors.append("missing_covariate")
        return None, "missing_covariate"
    if cov in reference_levels:
        return raw, None
    num = parse_finite_number(raw)
    if num is None:
        cov_errors.append("non_numeric_covariate")
        return None, "non_numeric_covariate"
    return num, None


def summarize_time_course_records(records, issues, cfg):
    """Compute ordered timepoints, sparse/missing diagnostics and summary.

    ``records`` are mutated? No: returns new dict with timepoints/summary.
    Schedule warnings are appended to ``issues``.
    """
    time_unit = cfg.get("time_unit")
    time_col = cfg.get("time_column")
    order = cfg.get("timepoint_order")
    subject_col = cfg.get("subject_column")
    group_col = cfg.get("group_column")
    min_spt = int(cfg.get("min_samples_per_timepoint", 2))
    min_rep = int(cfg.get("min_replicates", 2))

    base_records = [r for r in records if r.get("included_base")]
    observed_times = sorted({
        float(r["time_value"]) for r in base_records if r.get("time_value") is not None
    })

    if order is not None:
        ordered = [float(t) for t in order]
        requested_set = list(ordered)
    else:
        ordered = list(observed_times)
        requested_set = []

    groups = sorted({r["group"] for r in base_records if group_col and r.get("group")} or [])
    issue_rows = list(issues)

    def add_issue(scope, row, sample, subject, timepoint, group, field, code, severity, detail):
        issue_rows.append({
            "scope": scope,
            "row": row,
            "sample": sample,
            "subject": subject,
            "timepoint": timepoint,
            "group": group,
            "field": field,
            "code": code,
            "severity": severity,
            "detail": detail,
        })

    timepoints = []
    for idx, t in enumerate(ordered, start=1):
        tp_label = format_time_value(t)
        recs_t = [
            r for r in base_records
            if r.get("time_value") is not None and _same_time(r["time_value"], t)
        ]
        n = len(recs_t)
        subjects = sorted({r["subject"] for r in recs_t if subject_col and r.get("subject")})
        n_subjects = len(subjects) if subject_col else n
        present_groups = sorted({r["group"] for r in recs_t if group_col and r.get("group")})
        missing = n == 0
        sparse = (not missing) and n < min_spt
        cell_missing = 0
        cell_sparse = 0
        if group_col and groups:
            for g in groups:
                cnt = sum(1 for r in recs_t if r.get("group") == g)
                if cnt == 0:
                    cell_missing += 1
                elif cnt < min_rep:
                    cell_sparse += 1
        row = {
            "timepoint_index": idx,
            "time_value": t,
            "time_unit": time_unit,
            "timepoint": tp_label,
            "requested": len(requested_set) > 0,
            "observed": not missing,
            "n_samples": n,
            "n_subjects": n_subjects,
            "n_groups_present": len(present_groups),
            "min_samples_per_timepoint": min_spt,
            "missing": missing,
            "sparse": sparse,
            "group_cells_missing": cell_missing,
            "group_cells_sparse": cell_sparse,
        }
        timepoints.append(row)
        if missing:
            add_issue(
                "timepoint", "", "", "", tp_label, "", time_col, "missing_timepoint",
                "warning",
                f"requested timepoint {tp_label} {time_unit} has no valid samples",
            )
            continue
        if sparse:
            add_issue(
                "timepoint", "", "", "", tp_label, "", time_col, "sparse_timepoint",
                "warning",
                f"timepoint {tp_label} {time_unit} has {n} valid sample(s) < "
                f"min_samples_per_timepoint={min_spt}",
            )
        if group_col and groups:
            for g in groups:
                cnt = sum(1 for r in recs_t if r.get("group") == g)
                if cnt == 0:
                    add_issue(
                        "group_timepoint", "", "", "", tp_label, g, group_col,
                        "missing_timepoint_group", "warning",
                        f"group '{g}' has no valid samples at timepoint {tp_label} {time_unit}",
                    )
                elif cnt < min_rep:
                    add_issue(
                        "group_timepoint", "", "", "", tp_label, g, group_col,
                        "sparse_timepoint_group", "warning",
                        f"group '{g}' has {cnt} valid sample(s) at timepoint {tp_label} "
                        f"{time_unit} < min_replicates={min_rep}",
                    )

    # repeated-measures diagnostics
    n_repeated_subjects = 0
    if subject_col:
        subj_times = {}
        for r in base_records:
            if r.get("subject") and r.get("time_value") is not None:
                subj_times.setdefault(r["subject"], set()).add(
                    float(r["time_value"])
                )
        n_repeated_subjects = sum(1 for ts in subj_times.values() if len(ts) >= 2)
    model_records = [r for r in records if r.get("included_model")]
    model_times = sorted({
        float(r["time_value"]) for r in model_records if r.get("time_value") is not None
    })
    valid_times = [
        r["time_value"] for r in base_records if r.get("time_value") is not None
    ]
    time_range = (max(valid_times) - min(valid_times)) if len(valid_times) >= 2 else 0.0

    issues_by_code = {}
    errors_count = 0
    warnings_count = 0
    for it in issue_rows:
        issues_by_code[it["code"]] = issues_by_code.get(it["code"], 0) + 1
        if it.get("severity") == "error":
            errors_count += 1
        else:
            warnings_count += 1

    summary = {
        "n_rows": len(records),
        "n_base_valid": len(base_records),
        "n_model_valid": len(model_records),
        "n_issues": len(issue_rows),
        "n_error_issues": errors_count,
        "n_warning_issues": warnings_count,
        "issues_by_code": issues_by_code,
        "n_observed_timepoints": len(observed_times),
        "n_model_timepoints": len(model_times),
        "n_ordered_timepoints": len(ordered),
        "n_missing_timepoints": sum(1 for tp in timepoints if tp["missing"]),
        "n_sparse_timepoints": sum(1 for tp in timepoints if tp["sparse"]),
        "observed_timepoints": observed_times,
        "model_timepoints": model_times,
        "ordered_timepoints": ordered,
        "missing_timepoints": [tp["time_value"] for tp in timepoints if tp["missing"]],
        "sparse_timepoints": [tp["time_value"] for tp in timepoints if tp["sparse"]],
        "n_subjects": len({
            r["subject"] for r in base_records if subject_col and r.get("subject")
        }),
        "n_repeated_subjects": n_repeated_subjects,
        "repeated_measures": n_repeated_subjects > 0,
        "n_groups": len(groups),
        "groups": groups,
        "time_range": time_range,
        "min_time_value": min(valid_times) if valid_times else None,
        "max_time_value": max(valid_times) if valid_times else None,
        "subject_column": subject_col,
        "subject_column_source": cfg.get("subject_column_source"),
    }
    return {
        "records": records,
        "issues": issue_rows,
        "timepoints": timepoints,
        "summary": summary,
    }


def validate_time_course_rows(header, rows, cfg):
    """Validate sample-level time-course metadata against a resolved config.

    Returns dict with ``records``, ``issues``, ``timepoints`` and ``summary``.
    Record problems are ``severity='error'`` and exclude the record; schedule
    problems are ``severity='warning'`` and never exclude records.
    """
    header = [str(h).strip() for h in header]
    hindex = {h: i for i, h in enumerate(header)}
    sample_col = "Sample names"
    time_col = str(cfg.get("time_column"))
    subject_col = cfg.get("subject_column")
    group_col = cfg.get("group_column")
    covariates = [str(c) for c in (cfg.get("covariates") or [])]
    reference_levels = cfg.get("reference_levels") or {}
    timepoint_order = cfg.get("timepoint_order")

    def cell(row, column):
        idx = hindex.get(column)
        if idx is None or idx >= len(row):
            return ""
        return str(row[idx]).strip()

    # pass 1: counts used for duplicate/conflict diagnostics
    sample_counts = {}
    subject_time_counts = {}
    for row in rows:
        sample = cell(row, sample_col)
        if sample:
            sample_counts[sample] = sample_counts.get(sample, 0) + 1
        if subject_col:
            subject = cell(row, subject_col)
            tval = parse_finite_number(cell(row, time_col))
            if subject and tval is not None:
                key = (subject, format_time_value(tval))
                subject_time_counts[key] = subject_time_counts.get(key, 0) + 1

    records = []
    issues = []

    def add_record_issue(row_i, sample, subject, timepoint, group, field, code, detail):
        issues.append({
            "scope": "record",
            "row": row_i,
            "sample": sample or "",
            "subject": subject or "",
            "timepoint": timepoint or "",
            "group": group or "",
            "field": field,
            "code": code,
            "severity": "error",
            "detail": detail,
        })

    for row_i, row in enumerate(rows, start=1):
        sample = cell(row, sample_col)
        subject = cell(row, subject_col) if subject_col else ""
        group = cell(row, group_col) if group_col else ""
        time_raw = cell(row, time_col)
        codes = []

        if not sample:
            add_record_issue(row_i, sample, subject, "", group, sample_col,
                             "missing_sample_name", "Sample names cell is empty")
            codes.append("missing_sample_name")
        elif sample_counts.get(sample, 0) > 1:
            add_record_issue(
                row_i, sample, subject, "", group, sample_col, "duplicate_sample",
                f"sample '{sample}' appears {sample_counts[sample]} times",
            )
            codes.append("duplicate_sample")

        if subject_col:
            if not subject:
                add_record_issue(row_i, sample, subject, "", group, subject_col,
                                 "missing_subject", f"subject column '{subject_col}' is empty")
                codes.append("missing_subject")

        if group_col and not group:
            add_record_issue(row_i, sample, subject, "", group, group_col,
                             "missing_group", f"group column '{group_col}' is empty")
            codes.append("missing_group")

        tval = None
        tp_label = ""
        if not time_raw:
            add_record_issue(row_i, sample, subject, "", group, time_col,
                             "missing_time", f"time column '{time_col}' is empty")
            codes.append("missing_time")
        else:
            tval = parse_finite_number(time_raw)
            if tval is None:
                add_record_issue(
                    row_i, sample, subject, "", group, time_col, "non_numeric_time",
                    f"non-numeric or non-finite time value '{time_raw}'",
                )
                codes.append("non_numeric_time")
            else:
                tp_label = format_time_value(tval)
                if timepoint_order is not None and not any(
                    _same_time(tval, t) for t in timepoint_order
                ):
                    add_record_issue(
                        row_i, sample, subject, tp_label, group, time_col,
                        "timepoint_not_in_order",
                        f"time value '{time_raw}' is not listed in "
                        f"time_course.timepoint_order {timepoint_order}",
                    )
                    codes.append("timepoint_not_in_order")

        if subject_col and subject and tval is not None:
            key = (subject, format_time_value(tval))
            if subject_time_counts.get(key, 0) > 1:
                add_record_issue(
                    row_i, sample, subject, tp_label, group, time_col,
                    "duplicate_subject_timepoint",
                    f"subject '{subject}' has {subject_time_counts[key]} observations at "
                    f"timepoint {tp_label}",
                )
                codes.append("duplicate_subject_timepoint")

        cov_values = {}
        cov_codes = []
        for cov in covariates:
            raw_cov = cell(row, cov)
            val, err = _parse_covariate_value(raw_cov, cov, reference_levels, cov_codes)
            if err:
                add_record_issue(
                    row_i, sample, subject, tp_label, group, cov, err,
                    (f"covariate column '{cov}' is empty" if err == "missing_covariate"
                     else f"non-numeric covariate value '{raw_cov}' for continuous "
                          f"covariate '{cov}' (configure reference_levels to treat it as categorical)"),
                )
            else:
                cov_values[cov] = val

        base_ok = not codes
        model_ok = base_ok and not cov_codes
        records.append({
            "row": row_i,
            "sample": sample,
            "subject": subject if subject_col else "",
            "time_raw": time_raw,
            "time_value": tval,
            "timepoint": tp_label,
            "group": group if group_col else "",
            "covariates": cov_values,
            "included_base": base_ok,
            "included_model": model_ok,
            "exclusion_codes": list(codes) + list(cov_codes),
        })

    return summarize_time_course_records(records, issues, cfg)
