#!/usr/bin/env python3
"""Summarize Snakemake benchmark TSV files (issue #11).

Snakemake writes one benchmark file per executed job when a rule declares a
``benchmark:`` directive.  This module reads the raw TSVs under
``logs/benchmarks/`` (standard or ``--benchmark-extended`` format), normalizes
elapsed/CPU/memory/I/O fields, aggregates by rule + model and by rule, and
writes:

  * ``benchmark_jobs.tsv``       - one normalized row per benchmark job;
  * ``benchmark_summary.tsv``    - per rule + model aggregation;
  * ``benchmark_by_rule.tsv``    - per rule aggregation across models;
  * ``benchmark_summary.html``   - self-contained readable report;
  * ``benchmark_summary.manifest.json`` - files/file_sizes/statuses/issues.

Missing values are never imputed as zero.  They are written as ``NA`` and
counted explicitly (``n_missing_*`` columns / issues list).  Missing,
empty, malformed or unreadable benchmark files are reported explicitly in the
manifest ``issues`` and ``files_detail``; the summary status is one of
``ok``, ``partial``, ``failed`` or ``empty``.

Impossible benchmark attributions (issue #33) are detected per row: when a
row reports ``threads`` and its ``cpu_time`` (or ``mean_load``) is physically
implausible for that thread count and wall time (for example, a long-lived
Snakemake process measured for an in-process ``run:`` block), the row is
marked ``unattributable`` with an explicit error issue and excluded from all
aggregates instead of being silently summed.  ``benchmark_summary.manifest.json``
records ``unattributable_job_count``, ``excluded_job_count`` and the
``unattributable_jobs`` details.

Units follow Snakemake's benchmark file conventions:
  * elapsed time: ``s`` (seconds) and/or ``h:m:s``;
  * ``max_rss``/``max_vms``/``max_uss``/``max_pss``: MB;
  * ``io_in``/``io_out``: bytes;
  * ``cpu_time``: seconds; ``mean_load``: as reported by Snakemake.
Values with an explicit unit suffix (e.g. ``512MB``) are converted.
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA_VERSION = 1
KIND = "rtrans_benchmark_summary"

SUMMARY_TSV = "benchmark_summary.tsv"
BY_RULE_TSV = "benchmark_by_rule.tsv"
JOBS_TSV = "benchmark_jobs.tsv"
HTML_REPORT = "benchmark_summary.html"
MANIFEST_JSON = "benchmark_summary.manifest.json"
ARTIFACT_FILES = (SUMMARY_TSV, BY_RULE_TSV, JOBS_TSV, HTML_REPORT)

JOB_COLUMNS = [
    "file", "row", "rule", "model", "category", "status",
    "elapsed_s", "cpu_time_s", "mean_load",
    "max_rss_mb", "max_vms_mb", "max_uss_mb", "max_pss_mb",
    "io_in_bytes", "io_out_bytes", "threads", "cpu_wall_ratio",
    "missing_columns", "error",
]

# Plausibility limits for benchmark attribution (issue #33).  Snakemake
# ``benchmark:`` measures CPU time of a job's process tree; with declared
# ``threads=T`` the summed CPU time cannot exceed roughly T * wall time.  A
# much larger ratio indicates that a long-lived parent process (e.g. the
# Snakemake controller for ``run:`` blocks) was measured instead of the job,
# or that threads were misdeclared.  Small tolerances cover timer/rounding
# noise for very short jobs.
CPU_WALL_TOLERANCE_FACTOR = 1.25
CPU_WALL_TOLERANCE_SLACK_S = 0.05
MEAN_LOAD_PERCENT_PER_THREAD = 100.0
# Standard-format benchmark TSVs lack the written ``threads`` column.  Ratios
# above this (or mean_load above 100% per thread) are still not plausible for
# RTrans rules (max declared threads is 4); reject them explicitly instead of
# silently summing them into totals.
UNKNOWN_THREADS_MAX_CPU_WALL_RATIO = 32.0
UNKNOWN_THREADS_MAX_MEAN_LOAD_PERCENT = UNKNOWN_THREADS_MAX_CPU_WALL_RATIO * MEAN_LOAD_PERCENT_PER_THREAD

AGGREGATE_COLUMNS = [
    "job_count",
    "elapsed_total_s", "elapsed_mean_s", "elapsed_max_s", "elapsed_share_pct",
    "cpu_total_s", "cpu_mean_s", "cpu_max_s",
    "peak_rss_mb", "peak_vms_mb", "peak_uss_mb", "peak_pss_mb",
    "io_in_total_bytes", "io_out_total_bytes",
    "mean_load_max", "threads_max",
    "n_missing_elapsed", "n_missing_cpu", "n_missing_memory", "n_missing_io",
]
SUMMARY_COLUMNS = ["rule", "category", "model"] + AGGREGATE_COLUMNS
BY_RULE_COLUMNS = ["rule", "category", "model_count"] + AGGREGATE_COLUMNS

COLUMN_ALIASES = {
    "elapsed_s": ("s", "elapsed_s", "wall_s", "wall_time_s"),
    "elapsed_hms": ("h:m:s", "hms", "elapsed_hms"),
    "max_rss_mb": ("max_rss", "max_rss_mb", "rss_mb"),
    "max_vms_mb": ("max_vms", "max_vms_mb", "vms_mb"),
    "max_uss_mb": ("max_uss", "max_uss_mb", "uss_mb"),
    "max_pss_mb": ("max_pss", "max_pss_mb", "pss_mb"),
    "io_in_bytes": ("io_in", "io_in_bytes"),
    "io_out_bytes": ("io_out", "io_out_bytes"),
    "mean_load": ("mean_load", "mean_load_pct"),
    "cpu_time_s": ("cpu_time", "cpu_time_s"),
    "threads": ("threads",),
    "rule": ("rule", "rule_name"),
    "model": ("model",),
    "wildcards": ("wildcards",),
}

REQUIRED_METRIC_LABELS = (
    ("max_rss_mb", "max_rss"),
    ("max_vms_mb", "max_vms"),
    ("max_uss_mb", "max_uss"),
    ("max_pss_mb", "max_pss"),
    ("io_in_bytes", "io_in"),
    ("io_out_bytes", "io_out"),
    ("mean_load", "mean_load"),
    ("cpu_time_s", "cpu_time"),
)

_NA_TOKENS = {"", "na", "n/a", "nan", "none", "null", "-"}
_NUM_UNIT_RE = re.compile(
    r"^\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)\s*([A-Za-z]+)?\s*$"
)

_MEM_UNITS = {
    None: 1.0, "": 1.0, "m": 1.0, "mb": 1.0, "mib": 1.0,
    "b": 1.0 / (1024.0 * 1024.0), "byte": 1.0 / (1024.0 * 1024.0),
    "bytes": 1.0 / (1024.0 * 1024.0),
    "k": 1.0 / 1024.0, "kb": 1.0 / 1024.0, "kib": 1.0 / 1024.0,
    "g": 1024.0, "gb": 1024.0, "gib": 1024.0,
}
_BYTE_UNITS = {
    None: 1.0, "": 1.0, "b": 1.0, "byte": 1.0, "bytes": 1.0,
    "k": 1024.0, "kb": 1024.0, "kib": 1024.0,
    "m": 1024.0 ** 2, "mb": 1024.0 ** 2, "mib": 1024.0 ** 2,
    "g": 1024.0 ** 3, "gb": 1024.0 ** 3, "gib": 1024.0 ** 3,
}
_TIME_UNITS = {
    None: 1.0, "": 1.0, "s": 1.0, "sec": 1.0, "secs": 1.0, "second": 1.0,
    "seconds": 1.0, "ms": 0.001, "m": 60.0, "min": 60.0, "h": 3600.0,
}


def rule_category(rule: str) -> str:
    """Map a rule name to a workload category for aggregation/reporting."""
    r = str(rule or "").strip()
    if r in ("prepare",):
        return "prepare"
    if r in ("de", "modern_de", "de_comparison"):
        return "de"
    if r in ("enrichment", "profile") or r.startswith("enrichment_") or r.startswith("profile_") or r in (
        "topgo_enrichment", "enrichplot_viz",
    ):
        return "enrichment"
    if r in ("annotation_resources", "annotation_coverage", "wikipathways_gmt"):
        return "annotation"
    if r == "qc":
        return "qc"
    if r == "wgcna":
        return "wgcna"
    if r == "cross_model":
        return "cross_model"
    if r in ("report", "summary_report", "report_params", "summary_report_params", "dashboard"):
        return "reports"
    if r == "summaries":
        return "summaries"
    if r in ("heatmaps", "indetails", "kegg_viz"):
        return "legacy_plots"
    if r == "run_manifest":
        return "provenance"
    if r == "analysis_plan":
        return "plan"
    return "other"


def infer_rule_model(rel_path: str):
    """Infer (rule, model) from a path relative to the benchmark root.

    Expected layout: ``models/<slug>/<rule>.tsv`` for per-model rules and
    ``<rule>.tsv`` for global rules.  The model is empty for global rules.
    """
    rel = str(rel_path).replace("\\", "/").lstrip("./")
    parts = [p for p in rel.split("/") if p and p != "."]
    if parts and parts[0] == "benchmarks" and len(parts) > 1:
        parts = parts[1:]
    model = ""
    if len(parts) >= 3 and parts[0] == "models":
        model = parts[1]
    filename = parts[-1] if parts else ""
    rule = Path(filename).stem
    if rule.endswith(".benchmark"):
        rule = rule[: -len(".benchmark")]
    return rule, model


def _extract_wildcard_value(wildcards_text, key="model"):
    if not wildcards_text:
        return ""
    m = re.search(
        r"(?:^|[;,|\s])" + re.escape(key) + r"\s*=\s*['\"]?([^,;|'\s]+)",
        str(wildcards_text),
    )
    return m.group(1) if m else ""


def _parse_number(value, units, default_multiplier=1.0):
    """Parse a metric value; return None for explicit NA tokens.

    Raises ValueError for malformed non-numeric values.
    """
    if value is None:
        return None
    s = str(value).strip()
    if s.lower() in _NA_TOKENS:
        return None
    m = _NUM_UNIT_RE.match(s)
    if not m:
        raise ValueError(f"invalid numeric value {value!r}")
    num = float(m.group(1))
    unit = (m.group(2) or "").lower()
    if unit:
        if unit not in units:
            raise ValueError(f"unknown unit {m.group(2)!r} in value {value!r}")
        factor = units[unit]
    else:
        factor = default_multiplier
    val = num * factor
    if not math.isfinite(val):
        raise ValueError(f"non-finite value {value!r}")
    return val


def _parse_hms(value):
    if value is None:
        return None
    s = str(value).strip()
    if s.lower() in _NA_TOKENS:
        return None
    parts = s.split(":")
    if len(parts) not in (2, 3):
        raise ValueError(f"invalid h:m:s value {value!r}")
    try:
        nums = [float(p) for p in parts]
    except ValueError as exc:
        raise ValueError(f"invalid h:m:s value {value!r}") from exc
    if any(n < 0 for n in nums):
        raise ValueError(f"negative h:m:s value {value!r}")
    if len(nums) == 3:
        return nums[0] * 3600.0 + nums[1] * 60.0 + nums[2]
    return nums[0] * 60.0 + nums[1]


def _header_map(header):
    mapping = {}
    for name in header:
        key = str(name).strip().lower()
        if key and key not in mapping:
            mapping[key] = str(name).strip()
    return mapping


def _find_column(header_map, aliases):
    for alias in aliases:
        if alias in header_map:
            return alias, header_map[alias]
    return None, None


def _default_multiplier_for_column(col_norm, kind):
    if kind == "bytes":
        if col_norm.endswith("_mb"):
            return 1024.0 ** 2
        if col_norm.endswith("_kb"):
            return 1024.0
        if col_norm.endswith("_gb"):
            return 1024.0 ** 3
    if kind == "memory":
        if col_norm.endswith("_gb"):
            return 1024.0
        if col_norm.endswith("_kb"):
            return 1.0 / 1024.0
    if kind == "time":
        if col_norm.endswith("_ms"):
            return 0.001
    return 1.0


def _cpu_wall_ratio(values):
    elapsed = values.get("elapsed_s")
    cpu = values.get("cpu_time_s")
    if elapsed is None or cpu is None:
        return None
    try:
        elapsed = float(elapsed)
        cpu = float(cpu)
    except (TypeError, ValueError):
        return None
    if not (math.isfinite(elapsed) and math.isfinite(cpu)) or elapsed <= 0:
        return None
    return cpu / elapsed


def benchmark_attribution_error(values):
    """Return an explicit reason when a row's CPU/load metrics are impossible.

    Rows with known threads are validated against the per-thread CPU/wall and
    mean_load limits.  Rows without a parsed ``threads`` column cannot be
    judged tightly (multi-core jobs can legitimately have CPU > wall time), so
    only extreme ratios/loads above the unknown-threads limits are rejected.
    Returns ``None`` for plausible rows.  Impossible rows are never folded
    into aggregates.
    """
    elapsed = values.get("elapsed_s")
    cpu = values.get("cpu_time_s")
    mean_load = values.get("mean_load")
    threads = values.get("threads")
    if threads is None:
        if elapsed is not None and elapsed > 0:
            if cpu is not None and cpu > elapsed * UNKNOWN_THREADS_MAX_CPU_WALL_RATIO:
                ratio = cpu / elapsed
                return (
                    f"impossible benchmark attribution (unattributable): cpu_time {cpu:g}s is "
                    f"{ratio:.1f}x elapsed {elapsed:g}s with unknown threads "
                    f"(limit {UNKNOWN_THREADS_MAX_CPU_WALL_RATIO:g}x); refusing "
                    "to sum attributed controller-process CPU"
                )
            if mean_load is not None and math.isfinite(float(mean_load)) and (
                float(mean_load) > UNKNOWN_THREADS_MAX_MEAN_LOAD_PERCENT
            ):
                return (
                    f"impossible benchmark attribution (unattributable): mean_load {float(mean_load):g}% "
                    f"with unknown threads exceeds "
                    f"{UNKNOWN_THREADS_MAX_MEAN_LOAD_PERCENT:g}%"
                )
        return None
    t = max(1, int(threads))
    if elapsed is not None:
        try:
            elapsed = float(elapsed)
        except (TypeError, ValueError):
            return None
        if elapsed <= 0:
            if cpu is not None and float(cpu) > 0:
                return (
                    f"impossible benchmark attribution (unattributable): cpu_time={float(cpu):g}s "
                    f"with non-positive elapsed time ({elapsed:g}s) for threads={t}"
                )
        elif cpu is not None:
            cpu = float(cpu)
            limit = elapsed * t * CPU_WALL_TOLERANCE_FACTOR + CPU_WALL_TOLERANCE_SLACK_S
            if cpu > limit:
                ratio = cpu / elapsed
                return (
                    f"impossible benchmark attribution (unattributable): cpu_time {cpu:g}s is "
                    f"{ratio:.1f}x elapsed {elapsed:g}s with threads={t} "
                    f"(plausible limit {limit:.3g}s); likely measured a long-lived "
                    "parent process (in-process run: rule) or threads are misdeclared"
                )
    if mean_load is not None and elapsed is not None and elapsed > 0:
        try:
            load = float(mean_load)
        except (TypeError, ValueError):
            load = None
        load_limit = (
            t * MEAN_LOAD_PERCENT_PER_THREAD * CPU_WALL_TOLERANCE_FACTOR + 1.0
        )
        if load is not None and math.isfinite(load) and load > load_limit:
            return (
                f"impossible benchmark attribution (unattributable): mean_load {load:g}% exceeds "
                f"plausible limit {load_limit:.3g}% for threads={t}"
            )
    return None


def _parse_row_values(raw_row, header_map, detected):
    values = {}
    errors = []

    def cell(alias_key):
        alias = detected.get(alias_key)
        if alias is None:
            return None
        col_name = header_map[alias]
        return raw_row.get(col_name)

    # elapsed: `s` takes precedence; fall back to `h:m:s`.
    elapsed = None
    try:
        elapsed = _parse_number(
            cell("elapsed_s"), {"s": 1.0, "ms": 0.001, "m": 60.0, "h": 3600.0},
            default_multiplier=1.0,
        )
    except ValueError as exc:
        errors.append(str(exc))
    if elapsed is None and not any("invalid numeric" in e for e in errors):
        try:
            elapsed = _parse_hms(cell("elapsed_hms"))
        except ValueError as exc:
            errors.append(str(exc))
    if elapsed is None and not errors:
        errors.append("missing elapsed time (expected `s` or `h:m:s`)")

    def metric(key, units, kind):
        alias = detected.get(key)
        col_norm = alias or ""
        try:
            return _parse_number(
                cell(key), units, default_multiplier=_default_multiplier_for_column(col_norm, kind)
            )
        except ValueError as exc:
            errors.append(f"{key}: {exc}")
            return None

    values["elapsed_s"] = elapsed
    values["cpu_time_s"] = metric("cpu_time_s", _TIME_UNITS, "time")
    values["mean_load"] = metric("mean_load", {None: 1.0, "": 1.0, "%": 1.0}, "plain")
    values["max_rss_mb"] = metric("max_rss_mb", _MEM_UNITS, "memory")
    values["max_vms_mb"] = metric("max_vms_mb", _MEM_UNITS, "memory")
    values["max_uss_mb"] = metric("max_uss_mb", _MEM_UNITS, "memory")
    values["max_pss_mb"] = metric("max_pss_mb", _MEM_UNITS, "memory")
    values["io_in_bytes"] = metric("io_in_bytes", _BYTE_UNITS, "bytes")
    values["io_out_bytes"] = metric("io_out_bytes", _BYTE_UNITS, "bytes")

    threads_raw = cell("threads")
    threads = None
    if threads_raw is not None and str(threads_raw).strip().lower() not in _NA_TOKENS:
        try:
            tf = float(str(threads_raw).strip())
            if not math.isfinite(tf) or tf < 0:
                raise ValueError
            threads = int(tf)
        except ValueError:
            errors.append(f"invalid threads value {threads_raw!r}")
    values["threads"] = threads
    return values, errors


def parse_benchmark_file(path, rel_path=None):
    """Parse one Snakemake benchmark TSV file.

    Returns ``(jobs, issues, detail)``:
      * jobs   - list of normalized job dicts for valid data rows;
      * issues - list of {severity, file, message};
      * detail - file status record for the manifest.
    """
    path = Path(path)
    rel = rel_path if rel_path is not None else path.name
    path_rule, path_model = infer_rule_model(rel)
    issues = []
    jobs = []
    detail = {
        "file": rel,
        "path_rule": path_rule,
        "path_model": path_model or None,
        "status": "ok",
        "rows_expected": 0,
        "rows_parsed": 0,
        "rows_unattributable": 0,
        "missing_columns": [],
        "error": None,
    }

    try:
        text = path.read_text(encoding="utf-8-sig")
    except Exception as exc:
        msg = f"cannot read benchmark file: {exc}"
        issues.append({"severity": "error", "file": rel, "message": msg})
        detail["status"] = "error"
        detail["error"] = msg
        return jobs, issues, detail

    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        msg = "benchmark file is empty"
        issues.append({"severity": "error", "file": rel, "message": msg})
        detail["status"] = "error"
        detail["error"] = msg
        return jobs, issues, detail

    header_line = lines[0]
    if "\t" in header_line:
        split_line = lambda line: line.split("\t")
    else:
        split_line = lambda line: line.split()
    header = [h.strip() for h in split_line(header_line)]
    header_map = _header_map(header)
    if not header_map:
        msg = "benchmark file has no header columns"
        issues.append({"severity": "error", "file": rel, "message": msg})
        detail["status"] = "error"
        detail["error"] = msg
        return jobs, issues, detail

    detected = {}
    for key, aliases in COLUMN_ALIASES.items():
        norm_alias, _orig = _find_column(header_map, aliases)
        detected[key] = norm_alias

    if detected["elapsed_s"] is None and detected["elapsed_hms"] is None:
        msg = "benchmark file has neither `s` nor `h:m:s` elapsed-time column"
        issues.append({"severity": "error", "file": rel, "message": msg})
        detail["status"] = "error"
        detail["error"] = msg
        return jobs, issues, detail

    missing_columns = [
        label for key, label in REQUIRED_METRIC_LABELS if detected.get(key) is None
    ]
    detail["missing_columns"] = missing_columns
    if missing_columns:
        issues.append({
            "severity": "warning",
            "file": rel,
            "message": "missing optional benchmark column(s): " + ", ".join(missing_columns),
        })

    data_lines = lines[1:]
    detail["rows_expected"] = len(data_lines)
    row_errors = []
    for idx, line in enumerate(data_lines, start=2):
        fields = split_line(line)
        if len(fields) != len(header):
            msg = f"row {idx}: expected {len(header)} fields, got {len(fields)}"
            row_errors.append(msg)
            issues.append({"severity": "error", "file": rel, "message": msg})
            continue
        raw_row = {header[i]: fields[i] for i in range(len(header))}
        values, errors = _parse_row_values(raw_row, header_map, detected)

        def row_text(key):
            alias = detected.get(key)
            if alias is None:
                return ""
            return (raw_row.get(header_map[alias]) or "").strip()

        col_rule = row_text("rule")
        rule = col_rule or path_rule or "unknown"
        col_model = row_text("model")
        wildcard_model = _extract_wildcard_value(row_text("wildcards"))
        model = col_model or path_model or wildcard_model or "(global)"

        attribution_error = None
        if not errors:
            attribution_error = benchmark_attribution_error(values)

        if errors or attribution_error:
            row_problems = list(errors)
            if attribution_error:
                row_problems.append(attribution_error)
            status = "error" if errors else "unattributable"
            if attribution_error and not errors:
                detail["rows_unattributable"] += 1
            msg = f"row {idx}: " + "; ".join(row_problems)
            row_errors.append(msg)
            issues.append({"severity": "error", "file": rel, "message": msg})
            jobs.append({
                "file": rel, "row": idx, "rule": rule, "model": model,
                "category": rule_category(rule), "status": status,
                "elapsed_s": values.get("elapsed_s"),
                "cpu_time_s": values.get("cpu_time_s"),
                "mean_load": values.get("mean_load"),
                "max_rss_mb": values.get("max_rss_mb"),
                "max_vms_mb": values.get("max_vms_mb"),
                "max_uss_mb": values.get("max_uss_mb"),
                "max_pss_mb": values.get("max_pss_mb"),
                "io_in_bytes": values.get("io_in_bytes"),
                "io_out_bytes": values.get("io_out_bytes"),
                "threads": values.get("threads"),
                "cpu_wall_ratio": _cpu_wall_ratio(values),
                "missing_columns": ";".join(missing_columns),
                "error": "; ".join(row_problems),
            })
            continue

        jobs.append({
            "file": rel, "row": idx, "rule": rule, "model": model,
            "category": rule_category(rule), "status": "ok",
            "elapsed_s": values.get("elapsed_s"),
            "cpu_time_s": values.get("cpu_time_s"),
            "mean_load": values.get("mean_load"),
            "max_rss_mb": values.get("max_rss_mb"),
            "max_vms_mb": values.get("max_vms_mb"),
            "max_uss_mb": values.get("max_uss_mb"),
            "max_pss_mb": values.get("max_pss_mb"),
            "io_in_bytes": values.get("io_in_bytes"),
            "io_out_bytes": values.get("io_out_bytes"),
            "threads": values.get("threads"),
            "cpu_wall_ratio": _cpu_wall_ratio(values),
            "missing_columns": ";".join(missing_columns),
            "error": "",
        })
        detail["rows_parsed"] += 1

    if not data_lines:
        msg = "benchmark file contains no data rows"
        issues.append({"severity": "error", "file": rel, "message": msg})
        detail["status"] = "error"
        detail["error"] = msg
    elif row_errors and detail["rows_parsed"] == 0:
        detail["status"] = "error"
        detail["error"] = row_errors[0]
    elif row_errors:
        detail["status"] = "partial"
        detail["error"] = row_errors[0]
    return jobs, issues, detail


def _values(items, key):
    vals = []
    for item in items:
        v = item.get(key)
        if v is None:
            continue
        if isinstance(v, float) and not math.isfinite(v):
            continue
        vals.append(float(v))
    return vals


def _mean(vals):
    return (sum(vals) / len(vals)) if vals else None


def _aggregate(items, grand_total_elapsed):
    elapsed = _values(items, "elapsed_s")
    cpu = _values(items, "cpu_time_s")
    rss = _values(items, "max_rss_mb")
    vms = _values(items, "max_vms_mb")
    uss = _values(items, "max_uss_mb")
    pss = _values(items, "max_pss_mb")
    io_in = _values(items, "io_in_bytes")
    io_out = _values(items, "io_out_bytes")
    mean_load = _values(items, "mean_load")
    threads = _values(items, "threads")
    total_elapsed = sum(elapsed) if elapsed else None
    share = (
        total_elapsed / grand_total_elapsed * 100.0
        if total_elapsed is not None and grand_total_elapsed and grand_total_elapsed > 0
        else None
    )
    return {
        "job_count": len(items),
        "elapsed_total_s": total_elapsed,
        "elapsed_mean_s": _mean(elapsed),
        "elapsed_max_s": max(elapsed) if elapsed else None,
        "elapsed_share_pct": share,
        "cpu_total_s": sum(cpu) if cpu else None,
        "cpu_mean_s": _mean(cpu),
        "cpu_max_s": max(cpu) if cpu else None,
        "peak_rss_mb": max(rss) if rss else None,
        "peak_vms_mb": max(vms) if vms else None,
        "peak_uss_mb": max(uss) if uss else None,
        "peak_pss_mb": max(pss) if pss else None,
        "io_in_total_bytes": sum(io_in) if io_in else None,
        "io_out_total_bytes": sum(io_out) if io_out else None,
        "mean_load_max": max(mean_load) if mean_load else None,
        "threads_max": max(threads) if threads else None,
        "n_missing_elapsed": sum(1 for j in items if j.get("elapsed_s") is None),
        "n_missing_cpu": sum(1 for j in items if j.get("cpu_time_s") is None),
        "n_missing_memory": sum(1 for j in items if j.get("max_rss_mb") is None),
        "n_missing_io": sum(
            1 for j in items
            if j.get("io_in_bytes") is None and j.get("io_out_bytes") is None
        ),
    }


def _sort_key_elapsed(row):
    val = row.get("elapsed_total_s")
    return (0 if val is not None else 1, -(val if val is not None else 0.0),
            str(row.get("rule")), str(row.get("model", "")))


def aggregate_jobs(jobs):
    """Aggregate normalized job rows into per-(rule,model) and per-rule rows."""
    valid_jobs = [j for j in jobs if j.get("status") == "ok" and j.get("elapsed_s") is not None]
    grand_total = sum(float(j["elapsed_s"]) for j in valid_jobs)
    by_rule_model = {}
    for job in valid_jobs:
        key = (job["rule"], job["model"])
        by_rule_model.setdefault(key, []).append(job)
    summary_rows = []
    for (rule, model), items in by_rule_model.items():
        row = {"rule": rule, "category": items[0]["category"], "model": model}
        row.update(_aggregate(items, grand_total))
        summary_rows.append(row)
    summary_rows.sort(key=_sort_key_elapsed)

    by_rule_groups = {}
    for job in valid_jobs:
        by_rule_groups.setdefault(job["rule"], []).append(job)
    rule_rows = []
    for rule, items in by_rule_groups.items():
        row = {
            "rule": rule,
            "category": items[0]["category"],
            "model_count": len({j["model"] for j in items}),
        }
        row.update(_aggregate(items, grand_total))
        rule_rows.append(row)
    rule_rows.sort(key=_sort_key_elapsed)
    return summary_rows, rule_rows


def _tsv_value(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return format(value, ".10g")
    return str(value)


def _write_tsv(path, columns, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_tsv_value(row.get(col)) for col in columns])


def _html_escape(value):
    if value is None:
        return "NA"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return format(value, ".6g")
    return html.escape(str(value))


def _html_table(headers, rows):
    lines = ['<div class="table-wrap"><table>', "<thead><tr>"]
    lines.extend(f"<th>{html.escape(str(h))}</th>" for h in headers)
    lines.append("</tr></thead><tbody>")
    if not rows:
        lines.append(
            f'<tr><td colspan="{len(headers)}" class="empty">No rows</td></tr>'
        )
    for row in rows:
        lines.append("<tr>")
        lines.extend(f"<td>{_html_escape(cell)}</td>" for cell in row)
        lines.append("</tr>")
    lines.append("</tbody></table></div>")
    return "\n".join(lines)


def _format_bytes(value):
    if value is None:
        return "NA"
    try:
        v = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(v):
        return "NA"
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if abs(v) < 1024.0 or unit == "TiB":
            return f"{v:.2f} {unit}" if unit != "B" else f"{int(round(v))} B"
        v /= 1024.0
    return f"{v:.2f} TiB"


def render_html(summary_rows, rule_rows, jobs, issues, resources_config,
                status, generated_at):
    error_count = sum(1 for i in issues if i.get("severity") == "error")
    warning_count = sum(1 for i in issues if i.get("severity") == "warning")
    valid_jobs = [j for j in jobs if j.get("status") == "ok" and j.get("elapsed_s") is not None]
    excluded_jobs = [j for j in jobs if j.get("status") not in ("ok", "error")]
    elapsed_vals = [j["elapsed_s"] for j in valid_jobs if j.get("elapsed_s") is not None]
    total_elapsed = sum(elapsed_vals) if elapsed_vals else None
    cpu_vals = [j["cpu_time_s"] for j in valid_jobs if j.get("cpu_time_s") is not None]
    total_cpu = sum(cpu_vals) if cpu_vals else None
    rss_vals = [j["max_rss_mb"] for j in valid_jobs if j.get("max_rss_mb") is not None]
    peak_rss = max(rss_vals) if rss_vals else None
    io_vals = [
        v for j in valid_jobs for v in (j.get("io_in_bytes"), j.get("io_out_bytes"))
        if v is not None
    ]
    total_io = sum(io_vals) if io_vals else None

    parts = [
        "<!DOCTYPE html>",
        '<html lang="en"><head><meta charset="utf-8">',
        "<title>RTrans benchmark summary</title>",
        "<style>",
        "body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;"
        "margin:2rem auto;max-width:1200px;padding:0 1rem;color:#222;line-height:1.45;}",
        "h1,h2{color:#123;} .meta{color:#555;font-size:.9rem;margin-bottom:1rem;}",
        ".badge{display:inline-block;padding:.15rem .55rem;border-radius:999px;"
        "font-weight:600;background:#e8eef7;}",
        ".badge.ok{background:#e3f6e8;color:#1b5e20;} "
        ".badge.partial{background:#fff3cd;color:#7a5b00;} "
        ".badge.failed{background:#fde2e1;color:#8a1c1c;} "
        ".badge.empty{background:#eee;color:#555;}",
        ".cards{display:flex;flex-wrap:wrap;gap:.75rem;margin:1rem 0;}",
        ".card{border:1px solid #d9e0e8;border-radius:8px;padding:.7rem .9rem;"
        "min-width:170px;background:#fafcff;}",
        ".card .label{color:#556;font-size:.8rem;text-transform:uppercase;}",
        ".card .value{font-size:1.25rem;font-weight:600;}",
        ".table-wrap{overflow-x:auto;margin:1rem 0;}",
        "table{border-collapse:collapse;width:100%;font-size:.86rem;}",
        "th,td{border:1px solid #d9e0e8;padding:.35rem .5rem;text-align:left;}",
        "th{background:#eef3f9;position:sticky;top:0;}",
        "td.empty{text-align:center;color:#777;font-style:italic;}",
        "code{background:#f3f5f8;padding:.05rem .25rem;border-radius:4px;}",
        "pre{background:#f7f9fb;border:1px solid #d9e0e8;padding:.75rem;"
        "overflow:auto;border-radius:6px;}",
        "</style></head><body>",
        "<h1>RTrans benchmark summary</h1>",
        f'<div class="meta">Generated at {html.escape(str(generated_at))} · '
        f'status <span class="badge {html.escape(status)}">{html.escape(status)}</span></div>',
        "<div class=\"cards\">",
        f'<div class="card"><div class="label">Jobs (valid / total)</div>'
        f'<div class="value">{len(valid_jobs)} / {len(jobs)}</div></div>',
        f'<div class="card"><div class="label">Elapsed (wall)</div>'
        f'<div class="value">{_html_escape(total_elapsed)} s</div></div>',
        f'<div class="card"><div class="label">CPU time</div>'
        f'<div class="value">{_html_escape(total_cpu)} s</div></div>',
        f'<div class="card"><div class="label">Peak RSS</div>'
        f'<div class="value">{_html_escape(peak_rss)} MB</div></div>',
        f'<div class="card"><div class="label">I/O total</div>'
        f'<div class="value">{html.escape(_format_bytes(total_io))}</div></div>',
        f'<div class="card"><div class="label">Unattributable rows (excluded)</div>'
        f'<div class="value">{len(excluded_jobs)}</div></div>',
        f'<div class="card"><div class="label">Errors / warnings</div>'
        f'<div class="value">{error_count} / {warning_count}</div></div>',
        "</div>",
        "<p>Units: elapsed/CPU in seconds; memory in MB (Snakemake benchmark "
        "convention); I/O in bytes. Missing values are shown as <code>NA</code> "
        "and counted explicitly; they are never imputed as zero. Shares are "
        "percentages of total elapsed time across valid jobs. Rows whose CPU "
        "time is impossible for their declared threads/wall time are marked "
        "<code>unattributable</code> in <code>benchmark_jobs.tsv</code>, "
        "reported below and excluded from all aggregates.</p>",
    ]
    parts.append("<h2>Top rules by elapsed time (all models)</h2>")
    top_headers = [
        "rule", "category", "models", "jobs", "elapsed total (s)",
        "elapsed share (%)", "CPU total (s)", "peak RSS (MB)",
        "peak USS (MB)", "peak PSS (MB)", "I/O in + out (bytes)",
    ]
    top_rows = [
        [
            r["rule"], r["category"], r["model_count"], r["job_count"],
            r["elapsed_total_s"], r["elapsed_share_pct"], r["cpu_total_s"],
            r["peak_rss_mb"], r["peak_uss_mb"], r["peak_pss_mb"],
            (r["io_in_total_bytes"] + r["io_out_total_bytes"])
            if r["io_in_total_bytes"] is not None and r["io_out_total_bytes"] is not None
            else None,
        ]
        for r in rule_rows[:15]
    ]
    parts.append(_html_table(top_headers, top_rows))

    parts.append("<h2>Per rule + model</h2>")
    summary_headers = [
        "rule", "model", "category", "jobs", "elapsed total (s)",
        "elapsed mean (s)", "elapsed max (s)", "elapsed share (%)",
        "CPU total (s)", "mean load max", "peak RSS (MB)", "peak VMS (MB)",
        "peak USS (MB)", "peak PSS (MB)", "I/O in (bytes)", "I/O out (bytes)",
        "threads max", "missing elapsed/CPU/mem/I/O",
    ]
    summary_table_rows = [
        [
            r["rule"], r["model"], r["category"], r["job_count"],
            r["elapsed_total_s"], r["elapsed_mean_s"], r["elapsed_max_s"],
            r["elapsed_share_pct"], r["cpu_total_s"], r["mean_load_max"],
            r["peak_rss_mb"], r["peak_vms_mb"], r["peak_uss_mb"],
            r["peak_pss_mb"], r["io_in_total_bytes"], r["io_out_total_bytes"],
            r["threads_max"],
            "{}/{}/{}/{}".format(
                r["n_missing_elapsed"], r["n_missing_cpu"],
                r["n_missing_memory"], r["n_missing_io"],
            ),
        ]
        for r in summary_rows
    ]
    parts.append(_html_table(summary_headers, summary_table_rows))

    if resources_config:
        parts.append("<h2>Configured scheduling resources (overrides recorded in config)</h2>")
        res_rows = [[str(k), json.dumps(v, ensure_ascii=False, default=str)]
                    for k, v in sorted(resources_config.items())]
        parts.append(_html_table(["key", "value"], res_rows))

    parts.append("<h2>Issues and missing metrics</h2>")
    issue_rows = [
        [i.get("severity", ""), i.get("file") or "-", i.get("message", "")]
        for i in issues
    ]
    parts.append(_html_table(["severity", "file", "message"], issue_rows))

    if jobs:
        parts.append("<h2>All parsed jobs</h2>")
        job_headers = [
            "file", "row", "rule", "model", "status", "elapsed (s)",
            "CPU (s)", "CPU/wall", "mean load", "max RSS (MB)", "max USS (MB)",
            "max PSS (MB)", "I/O in (bytes)", "I/O out (bytes)", "threads",
            "error",
        ]
        job_rows = [
            [
                j["file"], j["row"], j["rule"], j["model"], j["status"],
                j["elapsed_s"], j["cpu_time_s"], j.get("cpu_wall_ratio"),
                j["mean_load"], j["max_rss_mb"], j["max_uss_mb"],
                j["max_pss_mb"], j["io_in_bytes"], j["io_out_bytes"],
                j["threads"], j.get("error", ""),
            ]
            for j in jobs
        ]
        parts.append(_html_table(job_headers, job_rows))

    parts.append("</body></html>")
    return "\n".join(parts) + "\n"


def write_benchmark_summary(out_dir, benchmarks_dir, resources_config=None,
                            now=None, config_path=None):
    """Scan benchmarks_dir and write TSV/HTML/manifest outputs to out_dir.

    Returns ``{"manifest": {...}, "summary_rows": [...], "rule_rows": [...],
    "jobs": [...], "issues": [...]}``.
    """
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_path = Path(benchmarks_dir)
    resources_config = resources_config if isinstance(resources_config, dict) else {}
    generated_at = now or datetime.now(timezone.utc).isoformat(timespec="seconds")

    issues = []
    details = []
    jobs = []
    scanned_files = []

    if not bench_path.exists():
        issues.append({
            "severity": "warning", "file": None,
            "message": f"benchmark directory not found: {bench_path}",
        })
    elif not bench_path.is_dir():
        issues.append({
            "severity": "error", "file": None,
            "message": f"benchmark path is not a directory: {bench_path}",
        })
    else:
        try:
            bench_resolved = bench_path.resolve()
            out_resolved = out_path.resolve()
        except Exception:
            bench_resolved = bench_path.absolute()
            out_resolved = out_path.absolute()
        for candidate in sorted(bench_path.rglob("*.tsv")):
            if not candidate.is_file():
                continue
            try:
                candidate_resolved = candidate.resolve()
            except Exception:
                candidate_resolved = candidate.absolute()
            skip = False
            try:
                candidate_resolved.relative_to(out_resolved)
                if out_resolved != bench_resolved:
                    skip = True
                else:
                    skip = candidate.name in ARTIFACT_FILES
            except ValueError:
                pass
            if skip:
                continue
            scanned_files.append(candidate)

        for candidate in scanned_files:
            rel = candidate.relative_to(bench_path).as_posix()
            file_jobs, file_issues, detail = parse_benchmark_file(candidate, rel)
            jobs.extend(file_jobs)
            issues.extend(file_issues)
            details.append(detail)

    if not scanned_files and not any(i.get("severity") == "error" for i in issues):
        issues.append({
            "severity": "warning", "file": None,
            "message": f"no benchmark files found under {bench_path}",
        })

    error_count = sum(1 for i in issues if i.get("severity") == "error")
    warning_count = sum(1 for i in issues if i.get("severity") == "warning")
    valid_jobs = [j for j in jobs if j.get("status") == "ok" and j.get("elapsed_s") is not None]
    unattributable_jobs = [j for j in jobs if j.get("status") == "unattributable"]
    excluded_jobs = [j for j in jobs if j.get("status") != "ok"]
    if error_count and valid_jobs:
        status = "partial"
    elif error_count and not valid_jobs:
        status = "failed"
    elif not scanned_files:
        status = "empty"
    else:
        status = "ok"

    summary_rows, rule_rows = aggregate_jobs(jobs)

    _write_tsv(out_path / JOBS_TSV, JOB_COLUMNS, jobs)
    _write_tsv(out_path / SUMMARY_TSV, SUMMARY_COLUMNS, summary_rows)
    _write_tsv(out_path / BY_RULE_TSV, BY_RULE_COLUMNS, rule_rows)
    html_text = render_html(
        summary_rows, rule_rows, jobs, issues, resources_config,
        status, generated_at,
    )
    (out_path / HTML_REPORT).write_text(html_text, encoding="utf-8", newline="\n")

    file_sizes = {
        name: (out_path / name).stat().st_size for name in sorted(ARTIFACT_FILES)
    }
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "kind": KIND,
        "status": status,
        "generated_at": generated_at,
        "benchmarks_dir": str(benchmarks_dir),
        "summary_dir": str(out_dir),
        "config_path": str(config_path) if config_path else None,
        "files": sorted(ARTIFACT_FILES),
        "file_sizes": file_sizes,
        "scanned_file_count": len(scanned_files),
        "valid_file_count": sum(1 for d in details if d.get("status") in ("ok", "partial") and d.get("rows_parsed", 0) > 0),
        "job_count": len(valid_jobs),
        "total_job_rows": len(jobs),
        "excluded_job_count": len(excluded_jobs),
        "unattributable_job_count": len(unattributable_jobs),
        "attribution_policy": {
            "cpu_wall_tolerance_factor": CPU_WALL_TOLERANCE_FACTOR,
            "cpu_wall_tolerance_slack_s": CPU_WALL_TOLERANCE_SLACK_S,
            "mean_load_percent_per_thread": MEAN_LOAD_PERCENT_PER_THREAD,
            "unknown_threads_max_cpu_wall_ratio": UNKNOWN_THREADS_MAX_CPU_WALL_RATIO,
            "unknown_threads_max_mean_load_percent": UNKNOWN_THREADS_MAX_MEAN_LOAD_PERCENT,
            "description": (
                "Rows with known threads whose cpu_time exceeds "
                "elapsed * max(1, threads) * tolerance + slack (or whose "
                "mean_load exceeds 100% * threads * tolerance) are marked "
                "unattributable and excluded from aggregation. Standard-format "
                "rows without a threads column are rejected when cpu/wall "
                "exceeds the unknown-threads ratio limit or mean_load is "
                "physically implausible."
            ),
        },
        "unattributable_jobs": [
            {
                "file": j.get("file"),
                "row": j.get("row"),
                "rule": j.get("rule"),
                "model": j.get("model"),
                "elapsed_s": j.get("elapsed_s"),
                "cpu_time_s": j.get("cpu_time_s"),
                "threads": j.get("threads"),
                "cpu_wall_ratio": j.get("cpu_wall_ratio"),
                "error": j.get("error"),
            }
            for j in unattributable_jobs
        ],
        "issue_count": len(issues),
        "error_count": error_count,
        "warning_count": warning_count,
        "issues": issues,
        "files_detail": details,
        "resources_config": resources_config,
        "summary_rows": len(summary_rows),
        "rule_rows": len(rule_rows),
    }
    (out_path / MANIFEST_JSON).write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8", newline="\n",
    )
    return {
        "manifest": manifest,
        "summary_rows": summary_rows,
        "rule_rows": rule_rows,
        "jobs": jobs,
        "issues": issues,
    }


def _load_resources_config(path):
    if not path:
        return {}, None
    config_path = Path(path)
    try:
        import yaml
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(f"error: PyYAML is required to read --config: {exc}")
    try:
        cfg = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    except Exception as exc:
        raise SystemExit(f"error: cannot read config {config_path}: {exc}")
    if not isinstance(cfg, dict):
        raise SystemExit(f"error: config must be a YAML mapping: {config_path}")
    resources = cfg.get("resources", {})
    return (resources if isinstance(resources, dict) else {}), str(config_path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--benchmarks-dir", default="logs/benchmarks",
        help="Directory containing raw Snakemake benchmark TSV files "
             "(default: logs/benchmarks)",
    )
    parser.add_argument(
        "--out-dir", default="logs/benchmarks/summary",
        help="Output directory for summary TSV/HTML/manifest "
             "(default: logs/benchmarks/summary)",
    )
    parser.add_argument(
        "--config", default=None,
        help="Optional config.yaml: its `resources:` block is recorded in "
             "the manifest and HTML report (does not change scheduling)",
    )
    parser.add_argument(
        "--strict", action="store_true",
        help="Exit with code 2 if the summary status is not `ok` "
             "(empty/partial/failed also fail)",
    )
    parser.add_argument(
        "--json", action="store_true",
        help="Print the manifest JSON to stdout",
    )
    args = parser.parse_args(argv)

    resources_config, config_path = _load_resources_config(args.config)
    result = write_benchmark_summary(
        out_dir=args.out_dir,
        benchmarks_dir=args.benchmarks_dir,
        resources_config=resources_config,
        config_path=config_path,
    )
    manifest = result["manifest"]
    if args.json:
        print(json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True))
    else:
        print(
            "Benchmark summary status={status}: jobs={jobs}, files={files}, "
            "excluded={excluded}, unattributable={unattributable}, "
            "issues={issues} (errors={errors}, warnings={warnings})".format(
                status=manifest["status"], jobs=manifest["job_count"],
                files=manifest["scanned_file_count"],
                excluded=manifest["excluded_job_count"],
                unattributable=manifest["unattributable_job_count"],
                issues=manifest["issue_count"],
                errors=manifest["error_count"], warnings=manifest["warning_count"],
            )
        )
        print(f"outputs: {Path(args.out_dir)}")
    for issue in manifest["issues"]:
        if issue.get("severity") == "error":
            print(
                f"ERROR: {issue.get('file') or '-'}: {issue.get('message')}",
                file=sys.stderr,
            )
    if args.strict and manifest["status"] != "ok":
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
