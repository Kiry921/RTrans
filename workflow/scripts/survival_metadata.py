"""Explicit time-to-event metadata validation (issue #24).

Survival analysis is opt-in and strictly metadata-driven:

* time column, time unit, event column, explicit event codes and explicit
  censoring codes are required (no inference from follow-up duration, column
  names or missingness);
* record-level problems (missing/non-numeric/negative/zero times, unknown or
  conflicting event codes, event after follow-up, event time recorded for a
  censored sample, duplicate sample/subject records, incompatible per-record
  time units, missing covariates/group) are reported in an explicit issue
  table and the affected records are excluded - never silently imputed or
  inferred.

The same rules are implemented in ``workflow/scripts/survival.R`` for the R
step; this Python mirror is used by ``config_validation.py`` (fail-fast config
checks and warnings) and by the unit tests.
"""
from __future__ import annotations

import csv
import math
import os
import re

SURVIVAL_TIME_UNITS = ("days", "weeks", "months", "years")
SURVIVAL_TIES_METHODS = ("efron", "breslow")
SURVIVAL_PADJ_METHODS = ("BH",)
SURVIVAL_REQUIRED_KEYS = (
    "time_column", "time_unit", "event_column", "event_codes", "censor_codes",
)
SURVIVAL_ALLOWED_KEYS = set(SURVIVAL_REQUIRED_KEYS) | {
    "event_time_column", "time_unit_column", "subject_column", "group_column",
    "covariates", "reference_levels", "padj_cutoff", "ci_level", "ties",
    "padj_method", "min_samples", "min_events", "top_genes",
}
SURVIVAL_DEFAULTS = {
    "event_time_column": None,
    "time_unit_column": None,
    "subject_column": None,
    "group_column": None,
    "covariates": [],
    "reference_levels": {},
    "padj_cutoff": 0.05,
    "ci_level": 0.95,
    "ties": "efron",
    "padj_method": "BH",
    "min_samples": 10,
    "min_events": 5,
    "top_genes": 20,
}

_NUMERIC_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")


def normalize_time_unit(value):
    """Normalize a per-record time unit label; returns None if unknown."""
    if value is None:
        return None
    s = str(value).strip().lower()
    aliases = {
        "day": "days", "days": "days", "d": "days",
        "week": "weeks", "weeks": "weeks", "wk": "weeks", "wks": "weeks",
        "month": "months", "months": "months", "mo": "months",
        "year": "years", "years": "years", "yr": "years", "yrs": "years",
    }
    return aliases.get(s)


def normalize_code(value):
    """Canonical string for explicit event/censoring codes.

    Whitespace is trimmed; booleans map to TRUE/FALSE; numeric-like values
    are canonicalized (``1.0`` and ``"1"`` both map to ``"1"``); other text is
    preserved (case-sensitive) so no guessing is introduced.
    """
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if value is None:
        return ""
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return str(value)
        if value == int(value):
            return str(int(value))
        return format(value, ".15g")
    s = str(value).strip()
    if s.lower() in ("true", "false"):
        return s.upper()
    if _NUMERIC_RE.match(s):
        try:
            f = float(s)
        except ValueError:
            return s
        if math.isfinite(f) and f == int(f):
            return str(int(f))
        return format(f, ".15g")
    return s


def normalize_code_list(values):
    """Return (codes, error) where codes is a list of canonical strings."""
    if values is None:
        return None, "must be provided explicitly"
    if isinstance(values, (str, int, float, bool)):
        values = [values]
    if not isinstance(values, (list, tuple)):
        return None, "must be a scalar or a non-empty list of scalars"
    if not values:
        return None, "must be a non-empty list of explicit codes"
    out = []
    for v in values:
        if v is None or isinstance(v, (list, dict)):
            return None, "entries must be non-empty scalar values (string/number/boolean)"
        if isinstance(v, str) and not v.strip():
            return None, "entries must be non-empty scalar values (string/number/boolean)"
        if isinstance(v, float) and not math.isfinite(v):
            return None, "entries must be finite scalar values"
        c = normalize_code(v)
        if not c:
            return None, "entries must be non-empty scalar values"
        out.append(c)
    return out, None


def parse_samples_tsv(path):
    """Read a samples TSV as (header, rows) with raw string cells."""
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        return [], []
    header = [h.strip() for h in rows[0]]
    return header, rows[1:]


def _cell(row, header_index, column):
    idx = header_index.get(column)
    if idx is None or idx >= len(row):
        return ""
    return str(row[idx]).strip()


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


_parse_finite = parse_finite_number


def validate_survival_rows(header, rows, cfg):
    """Validate sample-level survival metadata against an explicit config.

    Returns dict with ``records``, ``issues`` and ``summary``.  Event status is
    only ever derived from explicit ``event_codes``/``censor_codes`` values.
    """
    header = [str(h).strip() for h in header]
    hindex = {h: i for i, h in enumerate(header)}
    sample_col = "Sample names"
    time_col = str(cfg.get("time_column"))
    time_unit = str(cfg.get("time_unit"))
    event_col = str(cfg.get("event_column"))
    event_time_col = cfg.get("event_time_column") or None
    time_unit_col = cfg.get("time_unit_column") or None
    subject_col = cfg.get("subject_column") or None
    group_col = cfg.get("group_column") or None
    covariates = [str(c) for c in (cfg.get("covariates") or [])]
    reference_levels = cfg.get("reference_levels") or {}
    event_codes, _ = normalize_code_list(cfg.get("event_codes"))
    censor_codes, _ = normalize_code_list(cfg.get("censor_codes"))
    event_set = set(event_codes or [])
    censor_set = set(censor_codes or [])

    parsed = []
    sample_counts = {}
    subject_counts = {}
    for row_i, row in enumerate(rows, start=1):
        sample = _cell(row, hindex, sample_col)
        subject = _cell(row, hindex, subject_col) if subject_col else ""
        parsed.append((row_i, row, sample, subject))
        if sample:
            sample_counts[sample] = sample_counts.get(sample, 0) + 1
        if subject_col and subject:
            subject_counts[subject] = subject_counts.get(subject, 0) + 1

    records = []
    issues = []

    def add_issue(row_i, sample, subject, field, code, detail):
        issues.append({
            "row": row_i,
            "sample": sample or "",
            "subject": subject or "",
            "field": field,
            "code": code,
            "severity": "error",
            "detail": detail,
        })

    for row_i, row, sample, subject in parsed:
        raw = {
            "time": _cell(row, hindex, time_col),
            "event": _cell(row, hindex, event_col),
            "event_time": _cell(row, hindex, event_time_col) if event_time_col else "",
            "time_unit": _cell(row, hindex, time_unit_col) if time_unit_col else "",
        }
        for cov in covariates:
            raw[f"cov:{cov}"] = _cell(row, hindex, cov)
        if group_col:
            raw["group"] = _cell(row, hindex, group_col)

        base_codes = []
        cov_codes = []
        group_codes = []

        if not sample:
            add_issue(row_i, sample, subject, sample_col, "missing_sample_name",
                      "Sample names cell is empty")
            base_codes.append("missing_sample_name")
        elif sample_counts.get(sample, 0) > 1:
            add_issue(row_i, sample, subject, sample_col, "duplicate_sample",
                      f"sample '{sample}' appears {sample_counts[sample]} times")
            base_codes.append("duplicate_sample")

        if subject_col:
            if not subject:
                add_issue(row_i, sample, subject, subject_col, "missing_subject",
                          f"subject column '{subject_col}' is empty")
                base_codes.append("missing_subject")
            elif subject_counts.get(subject, 0) > 1:
                add_issue(row_i, sample, subject, subject_col, "duplicate_subject",
                          f"subject '{subject}' appears {subject_counts[subject]} times")
                base_codes.append("duplicate_subject")

        # time (observation/follow-up time; analysis time unless event_time_column)
        time_val = None
        t_raw = raw["time"]
        if not t_raw:
            add_issue(row_i, sample, subject, time_col, "missing_time",
                      f"time column '{time_col}' is empty")
            base_codes.append("missing_time")
        else:
            t_parsed = _parse_finite(t_raw)
            if t_parsed is None:
                add_issue(row_i, sample, subject, time_col, "non_numeric_time",
                          f"non-numeric time value '{t_raw}'")
                base_codes.append("non_numeric_time")
            elif t_parsed < 0:
                add_issue(row_i, sample, subject, time_col, "negative_time",
                          f"negative time value '{t_raw}'")
                base_codes.append("negative_time")
            elif t_parsed == 0:
                add_issue(row_i, sample, subject, time_col, "zero_time",
                          f"zero time value '{t_raw}' (must be > 0)")
                base_codes.append("zero_time")
            else:
                time_val = t_parsed

        # optional per-record unit column must agree with configured time_unit
        if time_unit_col:
            u_raw = raw["time_unit"]
            if not u_raw:
                add_issue(row_i, sample, subject, time_unit_col, "missing_time_unit",
                          f"time unit column '{time_unit_col}' is empty")
                base_codes.append("missing_time_unit")
            else:
                u_norm = normalize_time_unit(u_raw)
                if u_norm is None:
                    add_issue(row_i, sample, subject, time_unit_col, "invalid_time_unit",
                              f"unknown time unit '{u_raw}' (expected one of "
                              f"{', '.join(SURVIVAL_TIME_UNITS)})")
                    base_codes.append("invalid_time_unit")
                elif u_norm != time_unit:
                    add_issue(row_i, sample, subject, time_unit_col,
                              "incompatible_time_unit",
                              f"record unit '{u_raw}' ({u_norm}) differs from configured "
                              f"time_unit '{time_unit}'")
                    base_codes.append("incompatible_time_unit")

        # event coding: explicit codes only, never inferred
        status = None
        e_raw = raw["event"]
        if not e_raw:
            add_issue(row_i, sample, subject, event_col, "missing_event",
                      f"event column '{event_col}' is empty")
            base_codes.append("missing_event")
        else:
            e_code = normalize_code(e_raw)
            if e_code in event_set:
                status = 1
            elif e_code in censor_set:
                status = 0
            else:
                add_issue(row_i, sample, subject, event_col, "unknown_event_code",
                          f"event value '{e_raw}' is neither an explicit event code "
                          f"{sorted(event_set)} nor a censoring code "
                          f"{sorted(censor_set)}")
                base_codes.append("unknown_event_code")

        # effective analysis time + consistency with optional event_time_column
        time_used = None
        if event_time_col:
            et_raw = raw["event_time"]
            et_val = None
            if status == 1:
                if not et_raw:
                    add_issue(row_i, sample, subject, event_time_col,
                              "missing_event_time",
                              f"event-coded record has empty '{event_time_col}'")
                    base_codes.append("missing_event_time")
                else:
                    et_val = _parse_finite(et_raw)
                    if et_val is None:
                        add_issue(row_i, sample, subject, event_time_col,
                                  "non_numeric_event_time",
                                  f"non-numeric event time value '{et_raw}'")
                        base_codes.append("non_numeric_event_time")
                    elif et_val <= 0:
                        add_issue(row_i, sample, subject, event_time_col,
                                  "non_positive_event_time",
                                  f"event time value '{et_raw}' must be > 0")
                        base_codes.append("non_positive_event_time")
                    elif time_val is not None and et_val > time_val:
                        add_issue(row_i, sample, subject, event_time_col,
                                  "event_after_followup",
                                  f"event time '{et_raw}' exceeds follow-up time "
                                  f"'{t_raw}' (censoring/follow-up precedes event)")
                        base_codes.append("event_after_followup")
                    elif time_val is not None:
                        time_used = et_val
            elif status == 0:
                if et_raw:
                    add_issue(row_i, sample, subject, event_time_col,
                              "event_time_for_censored",
                              f"censored record has a non-empty event time '{et_raw}' "
                              "(conflicting event/censoring record)")
                    base_codes.append("event_time_for_censored")
                elif time_val is not None:
                    time_used = time_val
        elif status in (0, 1) and time_val is not None:
            time_used = time_val

        cov_values = {}
        for cov in covariates:
            v_raw = raw[f"cov:{cov}"]
            if v_raw == "":
                add_issue(row_i, sample, subject, cov, "missing_covariate",
                          f"covariate column '{cov}' is empty")
                cov_codes.append(f"missing_covariate:{cov}")
            elif cov in reference_levels:
                cov_values[cov] = v_raw
            else:
                v_num = _parse_finite(v_raw)
                if v_num is None:
                    add_issue(row_i, sample, subject, cov, "non_numeric_covariate",
                              f"non-numeric covariate value '{v_raw}' for continuous "
                              f"covariate '{cov}' (configure reference_levels to treat "
                              "it as categorical)")
                    cov_codes.append(f"non_numeric_covariate:{cov}")
                else:
                    cov_values[cov] = v_num

        group_val = ""
        if group_col:
            group_val = raw.get("group", "")
            if not group_val:
                add_issue(row_i, sample, subject, group_col, "missing_group",
                          f"group column '{group_col}' is empty")
                group_codes.append("missing_group")

        included_base = (not base_codes) and status in (0, 1) and time_used is not None
        included_gene = included_base and not cov_codes
        included_group = included_base and bool(group_col) and not group_codes

        records.append({
            "row": row_i,
            "sample": sample,
            "subject": subject if subject_col else sample,
            "time_raw": t_raw,
            "event_raw": e_raw,
            "event_time_raw": raw["event_time"],
            "time_unit_raw": raw["time_unit"],
            "time_used": time_used,
            "status": status,
            "group": group_val,
            "covariates": cov_values,
            "included_base": included_base,
            "included_gene": included_gene,
            "included_group": included_group,
            "exclusion_codes": list(base_codes) + list(cov_codes) + list(group_codes),
        })

    issues_by_code = {}
    for issue in issues:
        issues_by_code[issue["code"]] = issues_by_code.get(issue["code"], 0) + 1
    gene_records = [r for r in records if r["included_gene"]]
    group_records = [r for r in records if r["included_group"]]
    summary = {
        "n_rows": len(records),
        "n_base_valid": sum(1 for r in records if r["included_base"]),
        "n_gene_included": len(gene_records),
        "n_group_included": len(group_records),
        "n_events_gene": sum(1 for r in gene_records if r["status"] == 1),
        "n_censored_gene": sum(1 for r in gene_records if r["status"] == 0),
        "n_events_base": sum(
            1 for r in records if r["included_base"] and r["status"] == 1
        ),
        "n_issues": len(issues),
        "issues_by_code": issues_by_code,
    }
    return {"records": records, "issues": issues, "summary": summary}
