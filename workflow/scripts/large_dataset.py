"""Explicit large-dataset reporting policy (issue #90).

This module is the single source of truth for the opt-in ``large_dataset:``
configuration block.  Large-dataset mode bounds *reporting artifacts only*
(Excel display sheets, dashboard payloads, overview payloads) and never
changes canonical counts/CPM matrices, DE inference, enrichment statistics or
statistical DE tables.  Every downsampling/truncation/omission is returned as
an explicit, deterministic record (with seed, original/shown sizes, omitted
counts/items and a policy reason code) so manifests and summaries can never
silently drop data.

Activation rules (deterministic)::

    no `large_dataset:` block  -> mode "never" (configured=false, reason not_configured)
    mode: never                -> inactive (reason mode_never)
    mode: always               -> active   (reason mode_always)
    mode: auto                 -> active iff any configured threshold is > 0 and
                                  the corresponding measured metric is >= threshold
                                  (">=" is the activation boundary; threshold 0
                                  disables that dimension; active reason
                                  auto_threshold_reached, otherwise
                                  auto_below_thresholds / auto_no_thresholds)

Measured metrics are collected from the configured inputs without silently
guessing: ``n_samples`` is the number of non-empty data rows in the configured
samples TSV, ``n_genes`` is the number of data rows in the first resolved count
file in sorted order (or the configured count table), and ``n_input_bytes`` is
the sum of sizes of all resolved count input files.  Missing inputs yield
``null`` metrics and can never trigger a threshold.
"""

from __future__ import annotations

import copy
import csv
import hashlib
import math
import random
from pathlib import Path

LARGE_DATASET_POLICY_VERSION = 1
LARGE_DATASET_POLICY_DOC = "docs/large_dataset.md"
LARGE_DATASET_MODES = ("auto", "always", "never")
DEFAULT_SEED = 20260101

DEFAULT_THRESHOLDS = {
    "min_samples": 100,
    "min_genes": 30000,
    "min_input_bytes": 104857600,
}
DEFAULT_CAPS = {
    "max_display_samples": 50,
    "max_table_rows": 500,
    "max_expression_genes": 2000,
    "max_volcano_points": 500,
    "max_heatmap_genes": 20,
    "max_findings": 100,
    "max_families_embedded": 500,
    "max_family_members_embedded": 5000,
}
_ALLOWED_KEYS = {"mode", "seed", "thresholds", "caps"}
_THRESHOLD_KEYS = tuple(DEFAULT_THRESHOLDS)
_CAP_KEYS = tuple(DEFAULT_CAPS)
MAX_RECORDED_OMITTED_IDS = 100

ACTIVATION_RULE = (
    "mode=never disables large-dataset reporting (mode=never when no "
    "`large_dataset:` block is configured); mode=always forces bounded "
    "reporting; mode=auto activates deterministically when any configured "
    "threshold > 0 is reached (measured metric >= threshold; thresholds of 0 "
    "disable that dimension)."
)

# Fixed policy table for affected reporting artifacts.  Every entry documents
# how an artifact may be bounded and explicitly guarantees that canonical
# statistics are untouched.
POLICY_TABLE = (
    {
        "artifact": "de_excel.Expression_CPM",
        "scope": "per-model workbook display sheet",
        "action": "replace_with_group_summary_or_seeded_sample_downsample+gene_cap",
        "cap_keys": ["max_display_samples", "max_expression_genes"],
        "statistics_unchanged": True,
        "detail": (
            "When group_column is configured, descriptive group CPM/log2CPM "
            "mean/median sheets replace per-sample Expression_CPM/log2CPM and "
            "the replacement is recorded. Otherwise per-sample display columns "
            "are limited to a deterministic seeded subset of max_display_samples "
            "and genes to max_expression_genes. DE sheets and statistical values "
            "are unchanged."
        ),
    },
    {
        "artifact": "de_excel.Expression_log2CPM",
        "scope": "per-model workbook display sheet",
        "action": "replace_with_group_summary_or_seeded_sample_downsample+gene_cap",
        "cap_keys": ["max_display_samples", "max_expression_genes"],
        "statistics_unchanged": True,
        "detail": (
            "Same policy as de_excel.Expression_CPM; missing/zero CPM stay "
            "explicit NA and values are never altered except by bounded column "
            "selection."
        ),
    },
    {
        "artifact": "de_excel.Expression_group_CPM",
        "scope": "per-model workbook group summary sheet",
        "action": "group_mean_median_summary",
        "cap_keys": ["max_expression_genes"],
        "statistics_unchanged": True,
        "detail": (
            "Descriptive group-level means/medians (existing group_summary "
            "policy; no p-values) supplement/replace per-sample display sheets."
        ),
    },
    {
        "artifact": "de_excel.Expression_group_log2CPM",
        "scope": "per-model workbook group summary sheet",
        "action": "group_mean_median_summary",
        "cap_keys": ["max_expression_genes"],
        "statistics_unchanged": True,
        "detail": "Descriptive group-level log2CPM means/medians (no p-values).",
    },
    {
        "artifact": "de_excel.CPM_profiles",
        "scope": "joint workbook cross-model CPM display table",
        "action": "seeded_sample_downsample+gene_cap",
        "cap_keys": ["max_display_samples", "max_expression_genes"],
        "statistics_unchanged": True,
        "detail": (
            "Per-model sample columns are limited to a deterministic seeded "
            "subset and rows to max_expression_genes; canonical DE/ranking "
            "sheets remain unchanged."
        ),
    },
    {
        "artifact": "de_excel.log2CPM_profiles",
        "scope": "joint workbook cross-model log2CPM display table",
        "action": "seeded_sample_downsample+gene_cap",
        "cap_keys": ["max_display_samples", "max_expression_genes"],
        "statistics_unchanged": True,
        "detail": "Same bounded display policy as de_excel.CPM_profiles.",
    },
    {
        "artifact": "de_excel.CPM_group_profiles",
        "scope": "joint workbook group summary sheet",
        "action": "group_mean_median_summary+gene_cap",
        "cap_keys": ["max_expression_genes"],
        "statistics_unchanged": True,
        "detail": "Descriptive group means/medians for bounded profile gene list.",
    },
    {
        "artifact": "de_excel.log2CPM_group_profiles",
        "scope": "joint workbook group summary sheet",
        "action": "group_mean_median_summary+gene_cap",
        "cap_keys": ["max_expression_genes"],
        "statistics_unchanged": True,
        "detail": "Descriptive group log2CPM means/medians for bounded genes.",
    },
    {
        "artifact": "de_excel.compact_visuals",
        "scope": "optional compact sparkline/micro-heatmap sheets",
        "action": "truncate_or_omit_when_group_summary_replaces_per_sample",
        "cap_keys": ["max_display_samples", "max_expression_genes"],
        "statistics_unchanged": True,
        "detail": (
            "Compact visuals are off by default; when enabled in active large "
            "mode they use the bounded display rows/columns, and per-sample "
            "compact visuals are omitted when group summaries replace "
            "per-sample sheets (recorded explicitly)."
        ),
    },
    {
        "artifact": "dashboard.tables",
        "scope": "embedded dashboard table rows",
        "action": "row_cap",
        "cap_keys": ["max_table_rows"],
        "statistics_unchanged": True,
        "detail": (
            "Embedded table rows are capped at min(configured max_table_rows, "
            "large_dataset.caps.max_table_rows); full TSV sources remain in "
            "results/ and every truncation is recorded."
        ),
    },
    {
        "artifact": "dashboard.volcano",
        "scope": "volcano plot points",
        "action": "deterministic_point_cap",
        "cap_keys": ["max_volcano_points"],
        "statistics_unchanged": True,
        "detail": (
            "Volcano display points are deterministically strided to the "
            "configured/effective cap; DE statistics and tables are unchanged."
        ),
    },
    {
        "artifact": "dashboard.heatmap",
        "scope": "dashboard heatmaps",
        "action": "gene_cap+seeded_sample_downsample",
        "cap_keys": ["max_heatmap_genes", "max_display_samples"],
        "statistics_unchanged": True,
        "detail": (
            "Heatmap genes are capped and expression matrix sample columns are "
            "limited to a deterministic seeded subset of max_display_samples "
            "with explicit seed/omitted records."
        ),
    },
    {
        "artifact": "dashboard.geneset_tables",
        "scope": "geneset matrix previews",
        "action": "row_cap",
        "cap_keys": ["max_table_rows"],
        "statistics_unchanged": True,
        "detail": (
            "Gene-set matrix preview rows are capped by min(configured "
            "max_geneset_heatmap_rows, large_dataset.caps.max_table_rows)."
        ),
    },
    {
        "artifact": "overview.findings",
        "scope": "overview findings payload/HTML",
        "action": "cap_findings",
        "cap_keys": ["max_findings"],
        "statistics_unchanged": True,
        "detail": (
            "Finding lists (top effects, method disagreement, family candidates, "
            "QC findings) are capped; every cap is recorded in truncation and "
            "large_dataset records."
        ),
    },
    {
        "artifact": "overview.families_embedded",
        "scope": "embedded family payload/HTML",
        "action": "cap_embedded_families",
        "cap_keys": ["max_families_embedded"],
        "statistics_unchanged": True,
        "detail": "Embedded family payloads are capped; TSV tables remain complete.",
    },
    {
        "artifact": "overview.family_members_embedded",
        "scope": "embedded family member lists",
        "action": "cap_embedded_family_members",
        "cap_keys": ["max_family_members_embedded"],
        "statistics_unchanged": True,
        "detail": "Embedded family members are capped; TSV tables remain complete.",
    },
    {
        "artifact": "reports.report_params",
        "scope": "model/summary report parameter files",
        "action": "metadata_only_status",
        "cap_keys": [],
        "statistics_unchanged": True,
        "detail": (
            "Reports receive the resolved large_dataset state/records through "
            "analysis_plan summary metadata; report statistics/content are not "
            "recomputed or altered."
        ),
    },
    {
        "artifact": "run_manifest.summary",
        "scope": "run_manifest.json provenance",
        "action": "metadata_only_status+aggregated_records",
        "cap_keys": [],
        "statistics_unchanged": True,
        "detail": (
            "run_manifest records the resolved policy state and aggregated "
            "reporting records; canonical result files are never modified."
        ),
    },
)


def policy_table():
    """Return a deep copy of the fixed reporting-policy table."""
    return copy.deepcopy(list(POLICY_TABLE))


def default_large_dataset_config():
    """Return the default resolved configuration (mode auto when configured)."""
    return {
        "mode": "auto",
        "seed": DEFAULT_SEED,
        "thresholds": copy.deepcopy(DEFAULT_THRESHOLDS),
        "caps": copy.deepcopy(DEFAULT_CAPS),
    }


def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value):
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def normalize_large_dataset_config(raw):
    """Validate/normalize a ``large_dataset:`` block.

    Returns ``(cfg, errors)`` where ``cfg`` always contains the full resolved
    keys (mode/seed/thresholds/caps).  ``raw is None`` means the block is not
    configured and resolves to mode ``never``.
    """
    errors = []
    if raw is None:
        cfg = default_large_dataset_config()
        cfg["mode"] = "never"
        return cfg, errors
    if not isinstance(raw, dict):
        errors.append("`large_dataset` must be a mapping")
        cfg = default_large_dataset_config()
        cfg["mode"] = "never"
        return cfg, errors
    for key in raw:
        if key not in _ALLOWED_KEYS:
            errors.append(f"unknown `large_dataset` configuration key: {key!r}")
    cfg = default_large_dataset_config()
    mode = raw.get("mode", "auto")
    if not isinstance(mode, str) or mode not in LARGE_DATASET_MODES:
        errors.append(
            f"`large_dataset.mode` must be one of: {', '.join(LARGE_DATASET_MODES)} (got {mode!r})"
        )
        mode = "never"
    cfg["mode"] = mode
    seed = raw.get("seed", DEFAULT_SEED)
    if not _is_int(seed) or seed < 0:
        errors.append(f"`large_dataset.seed` must be a non-negative integer (got {seed!r})")
        seed = DEFAULT_SEED
    cfg["seed"] = int(seed)

    raw_thr = raw.get("thresholds")
    if raw_thr is not None:
        if not isinstance(raw_thr, dict):
            errors.append("`large_dataset.thresholds` must be a mapping")
            raw_thr = {}
        else:
            for key in raw_thr:
                if key not in DEFAULT_THRESHOLDS:
                    errors.append(
                        "unknown `large_dataset.thresholds` configuration key: "
                        f"{key!r} (allowed: {', '.join(_THRESHOLD_KEYS)})"
                    )
        for key in _THRESHOLD_KEYS:
            if key not in raw_thr:
                continue
            val = raw_thr[key]
            if not _is_int(val) or val < 0:
                errors.append(
                    f"`large_dataset.thresholds.{key}` must be a non-negative integer (got {val!r})"
                )
                continue
            cfg["thresholds"][key] = int(val)
    else:
        raw_thr = {}

    raw_caps = raw.get("caps")
    if raw_caps is not None:
        if not isinstance(raw_caps, dict):
            errors.append("`large_dataset.caps` must be a mapping")
            raw_caps = {}
        else:
            for key in raw_caps:
                if key not in DEFAULT_CAPS:
                    errors.append(
                        "unknown `large_dataset.caps` configuration key: "
                        f"{key!r} (allowed: {', '.join(_CAP_KEYS)})"
                    )
        for key in _CAP_KEYS:
            if key not in raw_caps:
                continue
            val = raw_caps[key]
            if not _is_int(val) or val < 1:
                errors.append(
                    f"`large_dataset.caps.{key}` must be a positive integer >= 1 (got {val!r})"
                )
                continue
            cfg["caps"][key] = int(val)
    else:
        raw_caps = {}

    if mode == "auto" and not any(int(cfg["thresholds"][key]) > 0 for key in _THRESHOLD_KEYS):
        errors.append(
            "`large_dataset.mode: auto` requires at least one positive threshold "
            "(thresholds.min_samples, thresholds.min_genes or "
            "thresholds.min_input_bytes; 0 disables a dimension)"
        )
    return cfg, errors


def _rel_display(path, root):
    try:
        return Path(path).resolve().relative_to(Path(root).resolve()).as_posix()
    except Exception:
        return Path(path).as_posix()


def _resolve_config_path(root, value):
    p = Path(str(value))
    if not p.is_absolute():
        p = Path(root) / p
    return p


def collect_dataset_metrics(root, config):
    """Measure dataset dimensions/size for deterministic auto activation.

    All measurements are taken from the configured inputs only (no directory
    scans beyond the configured counts directory/suffix).  Missing inputs yield
    explicit ``None`` metrics and never trigger thresholds.
    """
    root = Path(root) if root is not None else Path(".")
    cfg = config if isinstance(config, dict) else {}
    metrics = {
        "n_samples": None,
        "n_genes": None,
        "n_input_bytes": None,
        "n_count_files": 0,
        "samples_source": None,
        "genes_source": None,
        "input_bytes_source": None,
        "inputs_found": {"samples": False, "counts": False},
        "notes": [
            "n_samples = non-empty data rows in the configured samples TSV",
            "n_genes = data rows in the first resolved count input file "
            "(sorted filename order) or configured count table",
            "n_input_bytes = sum of file sizes of all resolved count input files",
        ],
    }
    samples = cfg.get("samples")
    if isinstance(samples, str) and samples.strip():
        sp = _resolve_config_path(root, samples.strip())
        if sp.is_file():
            try:
                count = 0
                with open(sp, "r", encoding="utf-8-sig", newline="") as fh:
                    reader = csv.reader(fh, delimiter="\t")
                    header_seen = False
                    for row in reader:
                        if not any(str(cell).strip() for cell in row):
                            continue
                        if not header_seen:
                            header_seen = True
                            continue
                        count += 1
                metrics["n_samples"] = count
                metrics["samples_source"] = _rel_display(sp, root)
                metrics["inputs_found"]["samples"] = True
            except OSError:
                pass

    counts = cfg.get("counts") if isinstance(cfg.get("counts"), dict) else {}
    files = []
    table = counts.get("table")
    if isinstance(table, str) and table.strip():
        tp = _resolve_config_path(root, table.strip())
        if tp.is_file():
            files = [tp]
    else:
        cdir = counts.get("dir", "counts_data")
        suffix = str(counts.get("suffix", ".txt") or "")
        if isinstance(cdir, str) and cdir.strip():
            cdirp = _resolve_config_path(root, cdir.strip())
            if cdirp.is_dir():
                files = sorted(
                    p for p in cdirp.iterdir() if p.is_file() and p.name.endswith(suffix)
                )
    if files:
        try:
            metrics["n_input_bytes"] = int(sum(p.stat().st_size for p in files))
        except OSError:
            metrics["n_input_bytes"] = None
        metrics["n_count_files"] = len(files)
        metrics["input_bytes_source"] = (
            f"sum of {len(files)} resolved count input file(s) size in bytes"
        )
        first = files[0]
        try:
            line_count = 0
            with open(first, "r", encoding="utf-8-sig", errors="replace") as fh:
                for line in fh:
                    if line.strip():
                        line_count += 1
            metrics["n_genes"] = max(0, line_count - 1) if line_count else 0
            metrics["genes_source"] = _rel_display(first, root)
        except OSError:
            pass
        metrics["inputs_found"]["counts"] = True
    return metrics


def _normalize_metrics(metrics, n_samples=None, n_genes=None, input_bytes=None):
    if isinstance(metrics, dict):
        out = copy.deepcopy(metrics)
    else:
        out = {
            "n_samples": None,
            "n_genes": None,
            "n_input_bytes": None,
            "n_count_files": 0,
            "samples_source": None,
            "genes_source": None,
            "input_bytes_source": None,
            "inputs_found": {"samples": False, "counts": False},
        }
    out.setdefault("n_samples", None)
    out.setdefault("n_genes", None)
    out.setdefault("n_input_bytes", None)
    if n_samples is not None:
        out["n_samples"] = n_samples
    if n_genes is not None:
        out["n_genes"] = n_genes
    if input_bytes is not None:
        out["n_input_bytes"] = input_bytes
    return out


def resolve_large_dataset_state(
    raw, *, metrics=None, n_samples=None, n_genes=None, input_bytes=None
):
    """Resolve the ``large_dataset:`` policy and deterministic activation state."""
    cfg, errors = normalize_large_dataset_config(raw)
    configured = raw is not None
    metrics = _normalize_metrics(metrics, n_samples, n_genes, input_bytes)
    mode = cfg["mode"] if configured else "never"
    thresholds = copy.deepcopy(cfg["thresholds"])
    caps = copy.deepcopy(cfg["caps"])
    checks = []
    triggered = []
    if errors:
        active = False
        reason_code = "invalid_configuration"
        reason = "large_dataset configuration is invalid: " + "; ".join(errors)
    elif not configured:
        active = False
        reason_code = "not_configured"
        reason = (
            "no `large_dataset:` configuration block (disabled by default; "
            "canonical statistics and default reporting are unchanged)"
        )
    elif mode == "never":
        active = False
        reason_code = "mode_never"
        reason = "large_dataset.mode=never: no reporting bounds are applied"
    elif mode == "always":
        active = True
        reason_code = "mode_always"
        reason = (
            "large_dataset.mode=always: bounded reporting is forced regardless "
            "of dataset size/thresholds"
        )
    else:
        mapping = (
            ("min_samples", "n_samples", "n_samples"),
            ("min_genes", "n_genes", "n_genes"),
            ("min_input_bytes", "n_input_bytes", "input_bytes"),
        )
        any_positive = False
        for threshold_key, metric_key, dimension in mapping:
            threshold = int(thresholds[threshold_key])
            value = metrics.get(metric_key)
            configured_dim = threshold > 0
            any_positive = any_positive or configured_dim
            reached = bool(configured_dim and value is not None and int(value) >= threshold)
            entry = {
                "threshold_key": threshold_key,
                "dimension": dimension,
                "metric_value": value,
                "threshold": threshold,
                "threshold_configured": configured_dim,
                "metric_available": value is not None,
                "reached": reached,
            }
            checks.append(entry)
            if reached:
                triggered.append(entry)
        if triggered:
            active = True
            reason_code = "auto_threshold_reached"
            reason = "large_dataset.mode=auto activated because " + "; ".join(
                f"{e['dimension']}={e['metric_value']} >= {e['threshold_key']}={e['threshold']}"
                for e in triggered
            )
        elif not any_positive:
            active = False
            reason_code = "auto_no_thresholds"
            reason = (
                "large_dataset.mode=auto has no positive thresholds "
                "(all threshold dimensions are 0)"
            )
        else:
            active = False
            reason_code = "auto_below_thresholds"
            parts = []
            for e in checks:
                if not e["threshold_configured"]:
                    continue
                if not e["metric_available"]:
                    parts.append(
                        f"{e['dimension']}=unavailable < {e['threshold_key']}={e['threshold']}"
                    )
                else:
                    parts.append(
                        f"{e['dimension']}={e['metric_value']} < "
                        f"{e['threshold_key']}={e['threshold']}"
                    )
            reason = "large_dataset.mode=auto below thresholds: " + "; ".join(parts)

    state = {
        "schema_version": LARGE_DATASET_POLICY_VERSION,
        "policy_version": LARGE_DATASET_POLICY_VERSION,
        "policy_doc": LARGE_DATASET_POLICY_DOC,
        "activation_rule": ACTIVATION_RULE,
        "configured": bool(configured),
        "mode": mode,
        "active": bool(active),
        "reason_code": reason_code,
        "reason": reason,
        "seed": int(cfg["seed"]),
        "thresholds": thresholds,
        "caps": caps,
        "metrics": metrics,
        "threshold_checks": checks,
        "triggered": [e["dimension"] for e in triggered],
    }
    if errors:
        state["validation_errors"] = errors
    return state


def state_is_configured(state):
    """True when a resolved state came from an explicit config block."""
    if not isinstance(state, dict):
        return False
    if "configured" in state:
        return bool(state.get("configured"))
    return state.get("reason_code") != "not_configured" and bool(state.get("mode"))


def state_is_active(state):
    return isinstance(state, dict) and bool(state.get("active"))


def resolve_state_for_reporting(plan=None, config=None, root=None):
    """Resolve policy state for a report generator.

    An analysis plan with a resolved ``large_dataset`` block is authoritative;
    otherwise the explicit config block (and measured metrics when ``root`` is
    available) is used.  No block resolves to the inactive not_configured state.
    """
    if isinstance(plan, dict) and isinstance(plan.get("large_dataset"), dict):
        return copy.deepcopy(plan["large_dataset"])
    raw = config.get("large_dataset") if isinstance(config, dict) else None
    metrics = None
    if root is not None and isinstance(config, dict):
        metrics = collect_dataset_metrics(root, config)
    return resolve_large_dataset_state(raw, metrics=metrics)


def _bounded_omitted_ids(ids):
    if ids is None:
        return [], 0, False
    rendered = [str(x) for x in ids]
    total = len(rendered)
    if total <= MAX_RECORDED_OMITTED_IDS:
        return rendered, total, False
    return rendered[:MAX_RECORDED_OMITTED_IDS], total, True


def make_record(
    *,
    artifact,
    action,
    reason_code,
    reason,
    cap=None,
    original=None,
    shown=None,
    omitted=None,
    omitted_ids=None,
    seed=None,
    policy=None,
    extra=None,
):
    """Build one explicit bounded-artifact record.

    ``original``/``shown``/``omitted`` are counts; omitted item identifiers are
    bounded to ``MAX_RECORDED_OMITTED_IDS`` with an explicit truncation flag so
    manifests themselves stay bounded.
    """
    ids, ids_total, ids_truncated = _bounded_omitted_ids(omitted_ids)
    if omitted is None and original is not None and shown is not None:
        omitted = max(0, int(original) - int(shown))
    record = {
        "artifact": str(artifact),
        "action": str(action),
        "reason_code": str(reason_code),
        "reason": str(reason),
        "cap": int(cap) if cap is not None else None,
        "seed": int(seed) if seed is not None else None,
        "original": int(original) if original is not None else None,
        "shown": int(shown) if shown is not None else None,
        "omitted": int(omitted) if omitted is not None else 0,
        "omitted_ids": ids,
        "omitted_ids_total": int(ids_total),
        "omitted_ids_truncated": bool(ids_truncated),
    }
    if policy is not None:
        record["policy"] = str(policy)
    if isinstance(extra, dict):
        for key, value in extra.items():
            if key not in record:
                record[key] = copy.deepcopy(value)
    return record


def summarize_records(records):
    """Compact deterministic summary of bounded-artifact records."""
    records = [r for r in (records or []) if isinstance(r, dict)]
    by_action = {}
    by_reason = {}
    for rec in records:
        action = str(rec.get("action") or "unknown")
        reason = str(rec.get("reason_code") or "unknown")
        by_action[action] = by_action.get(action, 0) + 1
        by_reason[reason] = by_reason.get(reason, 0) + 1
    return {
        "n_records": len(records),
        "by_action": {k: by_action[k] for k in sorted(by_action)},
        "by_reason_code": {k: by_reason[k] for k in sorted(by_reason)},
        "total_omitted": int(sum(int(r.get("omitted") or 0) for r in records)),
        "any_modified": bool(records),
        "artifacts": sorted({str(r.get("artifact") or "") for r in records}),
    }


def large_dataset_manifest_block(state, records=None, *, extra=None):
    """Serializable manifest/report status block with state + records."""
    state = state if isinstance(state, dict) else resolve_large_dataset_state(None)
    records = [copy.deepcopy(r) for r in (records or []) if isinstance(r, dict)]
    block = {
        "schema_version": LARGE_DATASET_POLICY_VERSION,
        "policy_version": LARGE_DATASET_POLICY_VERSION,
        "policy_doc": LARGE_DATASET_POLICY_DOC,
        "activation_rule": state.get("activation_rule", ACTIVATION_RULE),
        "configured": bool(state.get("configured")),
        "mode": state.get("mode"),
        "active": bool(state.get("active")),
        "reason_code": state.get("reason_code"),
        "reason": state.get("reason"),
        "seed": state.get("seed"),
        "thresholds": copy.deepcopy(state.get("thresholds") or {}),
        "caps": copy.deepcopy(state.get("caps") or {}),
        "metrics": copy.deepcopy(state.get("metrics") or {}),
        "threshold_checks": copy.deepcopy(state.get("threshold_checks") or []),
        "triggered": list(state.get("triggered") or []),
        "records": records,
        "summary": summarize_records(records),
    }
    if state.get("validation_errors"):
        block["validation_errors"] = list(state["validation_errors"])
    if isinstance(extra, dict):
        for key, value in extra.items():
            if key not in block:
                block[key] = copy.deepcopy(value)
    return block


def _derived_seed(seed, namespace):
    payload = f"{int(seed)}:{namespace}".encode("utf-8")
    return int(hashlib.sha256(payload).hexdigest(), 16)


def downsample_items(
    items,
    cap,
    seed,
    *,
    namespace,
    artifact,
    reason_code="large_dataset_max_display_samples",
    reason=None,
    policy=None,
    extra=None,
):
    """Deterministically select ``cap`` items with a seeded uniform subset.

    Selection is reproducible for a given seed/namespace/input order and
    preserves original input order.  Returns ``{"items", "indices",
    "omitted_indices", "record"}`` where ``record`` is None when no sampling
    was needed.
    """
    items = list(items or [])
    cap = int(cap)
    if cap >= len(items):
        return {
            "items": items,
            "indices": list(range(len(items))),
            "omitted_indices": [],
            "record": None,
        }
    if cap < 0:
        cap = 0
    rng = random.Random(_derived_seed(seed, namespace))
    keep = sorted(rng.sample(range(len(items)), cap)) if cap else []
    keep_set = set(keep)
    omitted = [i for i in range(len(items)) if i not in keep_set]
    record = make_record(
        artifact=artifact,
        action="downsample",
        reason_code=reason_code,
        reason=reason
        or (
            f"deterministic seeded subset capped at {cap} of {len(items)} "
            f"items (seed={seed}, namespace={namespace})"
        ),
        cap=cap,
        original=len(items),
        shown=len(keep),
        omitted=len(omitted),
        omitted_ids=[items[i] for i in omitted],
        seed=int(seed),
        policy=policy,
        extra={
            "namespace": namespace,
            "selection_method": "seeded_uniform_subset_preserving_order",
            **(extra or {}),
        },
    )
    return {
        "items": [items[i] for i in keep],
        "indices": keep,
        "omitted_indices": omitted,
        "record": record,
    }


def truncate_items(
    items,
    cap,
    *,
    artifact,
    reason_code="large_dataset_cap",
    reason=None,
    policy=None,
    extra=None,
):
    """Keep a deterministic leading prefix of ``items`` up to ``cap``."""
    items = list(items or [])
    cap = int(cap)
    if cap >= len(items):
        return {
            "items": items,
            "indices": list(range(len(items))),
            "record": None,
        }
    if cap < 0:
        cap = 0
    kept = items[:cap]
    omitted = items[cap:]
    record = make_record(
        artifact=artifact,
        action="truncate",
        reason_code=reason_code,
        reason=reason or f"table/display rows truncated to cap {cap} of {len(items)} rows",
        cap=cap,
        original=len(items),
        shown=len(kept),
        omitted=len(omitted),
        omitted_ids=omitted,
        policy=policy,
        extra={"selection_method": "leading_prefix", **(extra or {})},
    )
    return {
        "items": kept,
        "indices": list(range(len(kept))),
        "record": record,
    }


def omit_record(
    *,
    artifact,
    reason_code,
    reason,
    original=None,
    omitted_ids=None,
    cap=None,
    seed=None,
    policy=None,
    extra=None,
):
    """Build a record for an explicitly omitted artifact/sheet."""
    shown = 0
    omitted = (
        original
        if original is not None
        else (len(omitted_ids) if omitted_ids is not None else None)
    )
    return make_record(
        artifact=artifact,
        action="omit",
        reason_code=reason_code,
        reason=reason,
        cap=cap,
        original=original,
        shown=shown,
        omitted=omitted,
        omitted_ids=omitted_ids,
        seed=seed,
        policy=policy,
        extra=extra,
    )


def effective_cap(state, key):
    """Return active policy cap for ``key`` or None when inactive."""
    if not state_is_active(state):
        return None
    caps = state.get("caps") if isinstance(state.get("caps"), dict) else {}
    value = caps.get(key)
    return int(value) if isinstance(value, int) and not isinstance(value, bool) else None


def apply_cap(configured_value, state, cap_key):
    """Return min(configured_value, active policy cap) when active."""
    cap = effective_cap(state, cap_key)
    if cap is None:
        return configured_value
    if configured_value is None:
        return cap
    return min(int(configured_value), cap)


__all__ = [
    "ACTIVATION_RULE",
    "DEFAULT_CAPS",
    "DEFAULT_SEED",
    "DEFAULT_THRESHOLDS",
    "LARGE_DATASET_MODES",
    "LARGE_DATASET_POLICY_DOC",
    "LARGE_DATASET_POLICY_VERSION",
    "MAX_RECORDED_OMITTED_IDS",
    "POLICY_TABLE",
    "apply_cap",
    "collect_dataset_metrics",
    "default_large_dataset_config",
    "downsample_items",
    "effective_cap",
    "large_dataset_manifest_block",
    "make_record",
    "normalize_large_dataset_config",
    "omit_record",
    "policy_table",
    "resolve_large_dataset_state",
    "resolve_state_for_reporting",
    "state_is_active",
    "state_is_configured",
    "summarize_records",
    "truncate_items",
]
