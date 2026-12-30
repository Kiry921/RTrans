"""Compare two RTrans runs and explain changes in results (issue #20).

This module backs ``rtrans compare RUN_A RUN_B`` (``bin/rtrans`` /
``bin/rtrans.py``).  It is pure Python and has no third-party dependencies
beyond the ones already used by the run manifest (``pyyaml``).

Scientific rules implemented here:

* Runs are resolved from a results directory / archived run directory
  (``results/runs/<run_id>``) / ``run_manifest.json`` path or from a run_id
  under an explicit results root (``--results``/``--results-a``/``--results-b``).
* Run archives created by issue #12 store provenance snapshots but not the
  result tables.  Tables are read from the results root associated with each
  run (inferred from ``<results>/runs/<run_id>`` or supplied explicitly with
  ``--results-a``/``--results-b``).
* An artifact is only used for comparison when it is listed in the run
  manifest's ``artifacts.files`` and its on-disk size and SHA-256 still match
  the recorded values.  Missing, changed-size, same-size-modified or
  unrecorded files are reported explicitly and never silently replaced by
  whatever happens to be in the results directory.
* Matched effects are compared only for the same model slug + same method key
  (DESeq2 apeglm / MLE, limma-voom, limma-trend, descriptive two-sample
  log2FC).  Changing the tested effect (description/contrast/coefficient/
  coefficient sign), design formula/reference levels, organism, method mode or
  estimator makes the comparison *incompatible*; no correlation or gained/lost
  count is computed for incompatible pairs.
* Descriptive two-sample mode has no p-values.  It is compared on log2FC
  estimates only and its significance fields are explicitly ``null`` with a
  reason; threshold-only |log2FC| counts are labelled as not statistical
  significance.
* Correlations are Pearson and Spearman on shared genes with finite log2FC in
  both runs (at least 3 genes and non-zero variance, otherwise ``null`` with
  an explicit status/reason).  Agreement between runs is not independent
  validation.
* Legacy ``models/<slug>/de/de.manifest.json`` results are detected and
  explicitly listed as not compared instead of being silently ignored.
* Timings are reported as observations and do not by themselves change the
  ``identical``/``changed`` status.

Exit codes of the CLI: 0 = comparison completed and compatible (identical or
changed); 2 = incompatible / unverifiable comparison (or integrity failure);
1 = usage/IO/manifest error.  ``--allow-incompatible`` returns 0 while still
writing the incompatible report.
"""
from __future__ import annotations

import copy
import csv
import io
import json
import math
import re
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from de_method_registry import method_specs as _de_method_specs  # noqa: E402
from run_manifest import (  # noqa: E402
    RUNS_DIRNAME,
    RUN_MANIFEST_FILENAME,
    canonical_json,
    sha256_text,
    validate_run_manifest,
    verify_manifest_integrity,
)

# Backward-compatible re-exports from cohesive compare_runs_lib submodules (#57).
from compare_runs_lib.cli import (  # noqa: E402,F401
    _ArgumentParser,
    _safe_name,
    add_compare_arguments,
    build_compare_parser,
    compare_command_main,
    main,
)
from compare_runs_lib.constants import (  # noqa: E402,F401
    COMPARE_EXPORT_MANIFEST_KIND,
    COMPARE_REPORT_KIND,
    COMPARE_REPORT_SCHEMA_VERSION,
    DEFAULT_HTML_GENE_LIST_ROWS,
    DEFAULT_HTML_MAX_ROWS,
    DEFAULT_HTML_PROBLEM_ROWS,
    DEFAULT_LFC_CUTOFF,
    DEFAULT_PADJ_CUTOFF,
    ESTIMATE_TOLERANCE,
    LEGACY_COMPARE_NOTE,
    METHOD_SPECS,
    MIN_CORRELATION_GENES,
    MODEL_FIELDS,
)
from compare_runs_lib.diff import (  # noqa: E402,F401
    _LIST_ID_KEYS,
    _identity_key,
    deep_diff,
)
from compare_runs_lib.errors import CompareError, TableError  # noqa: E402,F401
from compare_runs_lib.exports import (  # noqa: E402,F401
    EFFECT_COLUMNS,
    GENE_COLUMNS,
    METADATA_COLUMNS,
    _build_effect_rows,
    _build_gene_rows,
    _build_metadata_rows,
    write_comparison_outputs,
)
from compare_runs_lib.html import (  # noqa: E402,F401
    _diff_records_to_rows,
    _diff_table_html,
    _e,
    _h,
    _kv_table_html,
    _render_effect_details,
    render_html,
)
from compare_runs_lib.serialization import (  # noqa: E402,F401
    _as_number,
    _json_equal,
    _now_iso,
    _read_json_file,
    _safe_rel,
    _scalar,
    _tsv_value,
    _write_json_atomic,
    _write_json_stream_atomic,
    _write_text_atomic,
    _write_tsv,
    _write_tsv_stream_atomic,
)
from compare_runs_lib.stats import (  # noqa: E402,F401
    _average_ranks,
    _finite,
    _pearson,
    _sign,
    _spearman,
    _values_equal_tol,
)


def _infer_project_root(results_root: Path | None, manifest: dict):
    if results_root is None:
        return None
    candidate = results_root.parent
    for marker in ("Snakefile", "workflow", "config"):
        if (candidate / marker).exists():
            return candidate
    cfg_raw = manifest.get("resolved_config")
    cfg: dict[str, Any] = cfg_raw if isinstance(cfg_raw, dict) else {}
    for key in ("samples", "annotations", "parameters_file", "analyses_groups"):
        value = cfg.get(key)
        if isinstance(value, str) and value.strip() and not Path(value).is_absolute():
            if (candidate / value).exists():
                return candidate
    return None


def _infer_results_root(manifest_path: Path, run_dir: Path | None) -> Path:
    if run_dir is not None:
        if run_dir.parent.name == RUNS_DIRNAME:
            return run_dir.parent.parent
        return run_dir
    parent = manifest_path.parent
    if parent.parent.name == RUNS_DIRNAME:
        return parent.parent.parent
    if (parent / RUNS_DIRNAME).is_dir():
        return parent
    return parent


def _artifact_status_map(manifest: dict, integrity: dict) -> dict:
    statuses = {}
    for entry in manifest["artifacts"]["files"]:
        statuses[entry["path"]] = {
            "status": "unchanged",
            "recorded_size": entry["size"],
            "recorded_sha256": entry["sha256"],
        }
    for rec in integrity.get("missing", []):
        statuses.setdefault(rec["path"], {}).update({
            "status": "missing", "recorded_size": rec.get("expected_size"),
            "recorded_sha256": rec.get("expected_sha256"),
        })
    for rec in integrity.get("size_changed", []):
        statuses.setdefault(rec["path"], {}).update({
            "status": "size_changed", "recorded_size": rec.get("expected_size"),
            "recorded_sha256": rec.get("expected_sha256"),
            "actual_size": rec.get("actual_size"), "actual_sha256": rec.get("actual_sha256"),
        })
    for rec in integrity.get("same_size_modified", []):
        statuses.setdefault(rec["path"], {}).update({
            "status": "same_size_modified", "recorded_size": rec.get("size"),
            "recorded_sha256": rec.get("expected_sha256"),
            "actual_sha256": rec.get("actual_sha256"),
        })
    return statuses


def resolve_run(spec: str, *, results_hint=None, project_root_hint=None, label: str = "A") -> dict:
    """Resolve a positional RUN argument to manifest, results root and project root."""
    spec_text = str(spec)
    raw = Path(spec_text).expanduser()
    path_candidate = raw if raw.is_absolute() else (Path.cwd() / raw)
    manifest_path = None
    run_dir = None
    results_path = Path(results_hint).expanduser() if results_hint is not None else None
    if results_path is not None and not results_path.is_absolute():
        results_path = Path.cwd() / results_path
    if path_candidate.exists():
        if path_candidate.is_dir():
            mp = path_candidate / RUN_MANIFEST_FILENAME
            if not mp.is_file():
                raise CompareError(
                    f"run {label}: directory {path_candidate} does not contain {RUN_MANIFEST_FILENAME}"
                )
            manifest_path = mp
            run_dir = path_candidate
        elif path_candidate.is_file():
            manifest_path = path_candidate
        else:
            raise CompareError(f"run {label}: not a file or directory: {path_candidate}")
    else:
        # Try as a run_id / alias under an explicit results root.
        lookup_roots = []
        if results_path is not None:
            lookup_roots.append(results_path)
        if not lookup_roots:
            raise CompareError(
                f"run {label}: path not found: {spec_text}; if this is a run_id, "
                "pass --results/--results-a/--results-b"
            )
        root = lookup_roots[0]
        if spec_text in ("active", "active_run"):
            active = root / RUNS_DIRNAME / "active_run.json"
            if not active.is_file():
                raise CompareError(f"run {label}: active run record not found: {active}")
            active_payload = _read_json_file(active, f"active run record for run {label}")
            rid = active_payload.get("run_id") if isinstance(active_payload, dict) else None
            if not rid:
                raise CompareError(f"run {label}: active run record has no run_id: {active}")
            spec_text = str(rid)
        if spec_text == "latest":
            cand = root / RUN_MANIFEST_FILENAME
            if cand.is_file():
                manifest_path = cand
                run_dir = cand.parent
        if manifest_path is None:
            direct = root / str(spec_text)
            if direct.is_dir() and (direct / RUN_MANIFEST_FILENAME).is_file():
                manifest_path = direct / RUN_MANIFEST_FILENAME
                run_dir = direct
            elif direct.is_file():
                manifest_path = direct
            else:
                cand = root / RUNS_DIRNAME / str(spec_text) / RUN_MANIFEST_FILENAME
                if cand.is_file():
                    manifest_path = cand
                    run_dir = cand.parent
        if manifest_path is None:
            raise CompareError(
                f"run {label}: run_id/path not found under {root}: {spec_text!r} "
                f"(checked {root / RUNS_DIRNAME / str(spec_text) / RUN_MANIFEST_FILENAME})"
            )
    manifest_path = manifest_path.resolve()
    if run_dir is not None:
        run_dir = run_dir.resolve()
    payload = _read_json_file(manifest_path, f"run manifest for run {label}")
    try:
        validate_run_manifest(payload)
    except Exception as exc:
        raise CompareError(f"run {label}: invalid run manifest {manifest_path}: {exc}")
    results_root = results_path.resolve() if results_path is not None else _infer_results_root(manifest_path, run_dir)
    if project_root_hint is not None:
        project_root = Path(project_root_hint).expanduser()
        if not project_root.is_absolute():
            project_root = Path.cwd() / project_root
        project_root = project_root.resolve()
    else:
        project_root = _infer_project_root(results_root, payload)
    try:
        integrity = verify_manifest_integrity(payload, results_root)
        integrity_error = None
    except Exception as exc:  # pragma: no cover - defensive
        integrity = {
            "ok": False, "checked": 0, "unchanged": 0, "missing": [],
            "size_changed": [], "same_size_modified": [], "problems": [str(exc)],
        }
        integrity_error = str(exc)
    side = {
        "label": label,
        "spec": str(spec),
        "manifest_path": manifest_path,
        "run_dir": run_dir,
        "results_root": results_root,
        "project_root": project_root,
        "manifest": payload,
        "artifact_integrity": integrity,
        "artifact_integrity_error": integrity_error,
        "artifact_status": _artifact_status_map(payload, integrity),
        "_model_cache": {},
    }
    return side


def _read_verified_artifact(side: dict, rel: str):
    """Return (text, info) for an artifact only if recorded and unchanged on disk."""
    try:
        rel_norm = _safe_rel(rel)
    except CompareError as exc:
        return None, {"status": "unsafe_path", "rel": str(rel), "reason": str(exc)}
    status = side["artifact_status"].get(rel_norm)
    if status is None:
        return None, {
            "status": "not_recorded", "rel": rel_norm,
            "reason": f"artifact {rel_norm} is not listed in run manifest artifacts.files",
        }
    if status["status"] != "unchanged":
        return None, {
            "status": status["status"], "rel": rel_norm,
            "reason": f"artifact {rel_norm} failed on-disk integrity check: {status['status']}",
            "recorded_size": status.get("recorded_size"),
            "recorded_sha256": status.get("recorded_sha256"),
            "actual_size": status.get("actual_size"),
            "actual_sha256": status.get("actual_sha256"),
        }
    path = side["results_root"] / rel_norm
    try:
        text = path.read_text(encoding="utf-8-sig")
    except FileNotFoundError:
        return None, {"status": "missing", "rel": rel_norm,
                      "reason": f"artifact disappeared after integrity check: {path}"}
    except OSError as exc:
        return None, {"status": "read_error", "rel": rel_norm,
                      "reason": f"cannot read artifact {path}: {exc}"}
    return text, {"status": "ok", "rel": rel_norm, "path": str(path)}


def _read_verified_json(side: dict, rel: str):
    text, info = _read_verified_artifact(side, rel)
    if text is None:
        return None, info
    try:
        payload = json.loads(text)
    except json.JSONDecodeError as exc:
        return None, {"status": "unreadable", "rel": info.get("rel"),
                      "reason": f"invalid JSON in {info.get('rel')}: {exc}"}
    return payload, info


# ---------------------------------------------------------------------------
# Input/sample comparison
# ---------------------------------------------------------------------------
def _input_entries(manifest: dict) -> list:
    files = ((manifest.get("inputs") or {}).get("files") or [])
    return [copy.deepcopy(e) for e in files if isinstance(e, dict)]


def _diff_input_entries(entries_a: list, entries_b: list) -> dict:
    def key_of(entry):
        return (str(entry.get("role")), str(entry.get("path")))

    map_a = {key_of(e): e for e in entries_a}
    map_b = {key_of(e): e for e in entries_b}
    added, removed, changed = [], [], []
    for key in sorted(set(map_a) | set(map_b)):
        if key not in map_a:
            added.append(map_b[key])
        elif key not in map_b:
            removed.append(map_a[key])
        else:
            ea, eb = map_a[key], map_b[key]
            fields = []
            # configured_path is the literal CLI/project path (machine-specific); the
            # semantic comparison uses role/path/exists/size/sha256.
            for field in ("exists", "size", "sha256", "source"):
                va, vb = ea.get(field), eb.get(field)
                if not _json_equal(va, vb):
                    fields.append({"field": field, "a": va, "b": vb})
            if fields:
                changed.append({
                    "role": key[0], "path": key[1],
                    "a": {"exists": ea.get("exists"), "size": ea.get("size"),
                          "sha256": ea.get("sha256"), "configured_path": ea.get("configured_path")},
                    "b": {"exists": eb.get("exists"), "size": eb.get("size"),
                          "sha256": eb.get("sha256"), "configured_path": eb.get("configured_path")},
                    "changed_fields": fields,
                })
    return {
        "changed": changed,
        "has_changes": bool(added or removed or changed),
        "added": added,
        "removed": removed,
        "count_a": len(entries_a),
        "count_b": len(entries_b),
    }


def compare_inputs(side_a: dict, side_b: dict) -> dict:
    entries_a = _input_entries(side_a["manifest"])
    entries_b = _input_entries(side_b["manifest"])
    out = _diff_input_entries(entries_a, entries_b)
    out["missing_a"] = copy.deepcopy((side_a["manifest"].get("inputs") or {}).get("missing") or [])
    out["missing_b"] = copy.deepcopy((side_b["manifest"].get("inputs") or {}).get("missing") or [])
    return out


def _read_sample_table(path: Path) -> dict:
    result: dict[str, Any] = {
        "status": "ok", "reason": None, "path": str(path),
        "header": [], "rows": {}, "row_count": 0, "column_count": 0,
        "sample_id_column": None, "duplicate_ids": [],
    }
    try:
        text = path.read_text(encoding="utf-8-sig")
    except FileNotFoundError:
        result.update({"status": "missing", "reason": f"samples file not found: {path}"})
        return result
    except OSError as exc:
        result.update({"status": "unreadable", "reason": f"cannot read samples file {path}: {exc}"})
        return result
    first_line = text.splitlines()[0] if text.splitlines() else ""
    delimiter = ","
    if path.suffix.lower() in (".tsv", ".txt", "") or "\t" in first_line:
        delimiter = "\t"
    reader = csv.reader(io.StringIO(text), delimiter=delimiter)
    try:
        rows = list(reader)
    except csv.Error as exc:
        result.update({"status": "unreadable", "reason": f"cannot parse samples table {path}: {exc}"})
        return result
    rows = [r for r in rows if any(str(c).strip() for c in r)]
    if not rows:
        result.update({"status": "empty", "reason": f"samples file is empty: {path}"})
        return result
    header = [str(h) for h in rows[0]]
    if len(set(header)) != len(header):
        result.update({"status": "error", "reason": f"samples file has duplicate column names: {path}"})
        return result
    lowered = {h.strip().lower(): i for i, h in enumerate(header)}
    id_idx = None
    for candidate in ("sample names", "sample_id", "sample id", "sample", "id"):
        if candidate in lowered:
            id_idx = lowered[candidate]
            break
    if id_idx is None:
        id_idx = 0
    sample_id_column = header[id_idx]
    data = {}
    duplicate_ids = []
    for raw_row in rows[1:]:
        if len(raw_row) < len(header):
            raw_row = list(raw_row) + [""] * (len(header) - len(raw_row))
        row = {header[i]: raw_row[i] for i in range(len(header))}
        sid = str(row.get(sample_id_column, "")).strip()
        if not sid:
            continue
        if sid in data:
            duplicate_ids.append(sid)
            continue
        data[sid] = row
    result.update({
        "header": header,
        "rows": data,
        "row_count": len(data),
        "column_count": len(header) - 1,
        "sample_id_column": sample_id_column,
        "duplicate_ids": sorted(set(duplicate_ids)),
    })
    if duplicate_ids:
        result.update({
            "status": "error",
            "reason": "duplicate sample IDs in samples table: " + ", ".join(sorted(set(duplicate_ids))[:10]),
        })
    return result


def _resolve_sample_source(side: dict):
    manifest = side["manifest"]
    entries = [e for e in _input_entries(manifest) if e.get("role") == "samples"]
    rel = None
    for entry in entries:
        if entry.get("path"):
            rel = str(entry["path"])
            break
    if rel is None:
        cfg = manifest.get("resolved_config") or {}
        val = cfg.get("samples")
        if isinstance(val, str) and val.strip():
            rel = val
    if not rel:
        return None, "samples path is not recorded in inputs or resolved_config"
    path = Path(rel)
    if path.is_absolute():
        return path, None
    if side.get("project_root") is None:
        return None, (
            f"project root could not be inferred to read samples file {rel}; "
            "pass --project-root/--project-root-a/--project-root-b"
        )
    return side["project_root"] / rel, None


def compare_samples(side_a: dict, side_b: dict) -> dict:
    entries_a = [e for e in _input_entries(side_a["manifest"]) if e.get("role") == "samples"]
    entries_b = [e for e in _input_entries(side_b["manifest"]) if e.get("role") == "samples"]
    input_diff = _diff_input_entries(entries_a, entries_b)
    content: dict[str, Any] = {
        "compared": False, "identical": None, "reason": None,
        "source_a": None, "source_b": None,
        "status_a": "unavailable", "reason_a": None,
        "status_b": "unavailable", "reason_b": None,
        "row_count_a": None, "row_count_b": None,
        "column_count_a": None, "column_count_b": None,
        "sample_id_column_a": None, "sample_id_column_b": None,
        "columns": {"added_in_b": [], "removed_from_a": []},
        "rows": {"added_in_b": [], "removed_from_a": [], "common_count": 0},
        "changed_cells": {"count": 0, "cells": []},
    }
    path_a, err_a = _resolve_sample_source(side_a)
    path_b, err_b = _resolve_sample_source(side_b)
    table_a = table_b = None
    if path_a is None:
        content["reason_a"] = err_a
        content["status_a"] = "unavailable"
    else:
        content["source_a"] = str(path_a)
        table_a = _read_sample_table(path_a)
        content["status_a"] = table_a["status"]
        content["reason_a"] = table_a.get("reason")
        content["row_count_a"] = table_a.get("row_count")
        content["column_count_a"] = table_a.get("column_count")
        content["sample_id_column_a"] = table_a.get("sample_id_column")
    if path_b is None:
        content["reason_b"] = err_b
        content["status_b"] = "unavailable"
    else:
        content["source_b"] = str(path_b)
        table_b = _read_sample_table(path_b)
        content["status_b"] = table_b["status"]
        content["reason_b"] = table_b.get("reason")
        content["row_count_b"] = table_b.get("row_count")
        content["column_count_b"] = table_b.get("column_count")
        content["sample_id_column_b"] = table_b.get("sample_id_column")
    if table_a is None or table_b is None:
        content["reason"] = "samples table content could not be compared: " + "; ".join(
            x for x in (
                f"A: {content.get('reason_a')}" if content.get("reason_a") else None,
                f"B: {content.get('reason_b')}" if content.get("reason_b") else None,
            ) if x
        )
    elif table_a["status"] != "ok" or table_b["status"] != "ok":
        content["reason"] = "samples table content could not be compared: " + "; ".join(
            x for x in (
                f"A: {table_a.get('reason')}" if table_a["status"] != "ok" else None,
                f"B: {table_b.get('reason')}" if table_b["status"] != "ok" else None,
            ) if x
        )
    else:
        content["compared"] = True
        cols_a = [h for h in table_a["header"] if h != table_a["sample_id_column"]]
        cols_b = [h for h in table_b["header"] if h != table_b["sample_id_column"]]
        added_cols = [c for c in cols_b if c not in set(cols_a)]
        removed_cols = [c for c in cols_a if c not in set(cols_b)]
        ids_a = set(table_a["rows"])
        ids_b = set(table_b["rows"])
        added_ids = sorted(ids_b - ids_a)
        removed_ids = sorted(ids_a - ids_b)
        shared_ids = sorted(ids_a & ids_b)
        shared_cols = [c for c in cols_b if c in set(cols_a)]
        cells = []
        for sid in shared_ids:
            for col in shared_cols:
                va = table_a["rows"][sid].get(col)
                vb = table_b["rows"][sid].get(col)
                if not _json_equal(va, vb):
                    cells.append({"sample_id": sid, "column": col, "a": va, "b": vb})
        content["columns"] = {"added_in_b": added_cols, "removed_from_a": removed_cols}
        content["rows"] = {
            "added_in_b": added_ids, "removed_from_a": removed_ids,
            "common_count": len(shared_ids),
        }
        content["changed_cells"] = {"count": len(cells), "cells": cells}
        content["identical"] = bool(
            not added_cols and not removed_cols and not added_ids and not removed_ids and not cells
            and table_a["header"] == table_b["header"]
        )
    return {
        "changed": bool(input_diff["changed"] or (content["compared"] and not content["identical"])),
        "input": input_diff,
        "content": content,
    }


# ---------------------------------------------------------------------------
# Design / model manifests / method resolution
# ---------------------------------------------------------------------------
def _model_slugs(manifest: dict) -> list:
    slugs = []
    seen = set()

    def add(value):
        if value is None:
            return
        text = str(value).strip()
        if text and text not in seen:
            seen.add(text)
            slugs.append(text)

    cfg = manifest.get("resolved_config") or {}
    models = cfg.get("models")
    if isinstance(models, list):
        for item in models:
            if isinstance(item, dict):
                add(item.get("slug") or item.get("name"))
            elif isinstance(item, str):
                add(item)
    elif isinstance(models, dict):
        for key, item in models.items():
            if isinstance(item, dict):
                add(item.get("slug") or key)
            else:
                add(key)
    plan_models = ((manifest.get("analysis_plan") or {}).get("model_manifests") or {})
    if isinstance(plan_models, dict):
        for slug in plan_models:
            add(slug)
    return slugs


def _model_manifest_rel(manifest: dict, slug: str) -> str:
    plan_models = ((manifest.get("analysis_plan") or {}).get("model_manifests") or {})
    entry = plan_models.get(slug) if isinstance(plan_models, dict) else None
    rel = None
    if isinstance(entry, dict):
        rel = entry.get("modern") or entry.get("path")
    elif isinstance(entry, str):
        rel = entry
    if not rel:
        rel = f"models/{slug}/modern/modern_de.manifest.json"
    return str(rel).replace("\\", "/")


def _legacy_info(side: dict, slug: str) -> dict:
    rel = f"models/{slug}/de/de.manifest.json"
    status = side["artifact_status"].get(rel)
    exists_on_disk = (side["results_root"] / rel).is_file()
    return {
        "manifest_path": rel,
        "recorded_in_run_manifest": status is not None,
        "on_disk_status": status["status"] if status else "not_recorded",
        "present": bool(status is not None or exists_on_disk),
        "compared": False,
        "reason": LEGACY_COMPARE_NOTE,
    }


def _method_entry(key: str, rel_path: str, *, status: str = "ok", reason=None,
                  descriptive: bool = False) -> dict:
    spec = METHOD_SPECS[key]
    return {
        "key": key,
        "family": spec["family"],
        "label": spec["label"],
        "estimate_type": spec["estimate_type"],
        "is_shrunken": spec["is_shrunken"],
        "inferential": spec["inferential"],
        "descriptive": descriptive,
        "lfc_column": spec["lfc_column"],
        "padj_column": spec["padj_column"],
        "file": rel_path.rsplit("/", 1)[-1],
        "rel_path": rel_path,
        "status": status,
        "reason": reason,
        "reason_code": None,
        "file_verified": False,
    }


def _check_method_artifact(side: dict, entry: dict) -> None:
    if entry["status"] != "ok":
        return
    rel = entry["rel_path"]
    st = side["artifact_status"].get(rel)
    if st is None:
        entry["status"] = "unavailable"
        entry["reason"] = f"table artifact {rel} is not listed in run manifest artifacts.files"
        entry["reason_code"] = "artifact_not_recorded"
    elif st["status"] != "unchanged":
        entry["status"] = "unavailable"
        entry["reason"] = f"table artifact {rel} failed on-disk integrity check: {st['status']}"
        entry["reason_code"] = f"artifact_{st['status']}"
    else:
        entry["file_verified"] = True


def _resolve_methods(side: dict, slug: str, manifest: dict) -> dict:
    out = {}
    declared = []
    for item in manifest.get("files") or []:
        if isinstance(item, str) and item.strip():
            declared.append(item.strip().replace("\\", "/"))
    declared_set = set(declared)
    modern_dir = f"models/{slug}/modern"
    m_method = _scalar(manifest.get("method"))
    specs = _de_method_specs()
    descriptive_spec = next(
        (s for s in specs.values() if s.get("descriptive") and s.get("inferential") is False),
        None,
    )
    descriptive_key = descriptive_spec["key"] if descriptive_spec else "two_sample_log2fc_only"
    descriptive_file = descriptive_spec["output_file"] if descriptive_spec else "de_log2fc_only.tsv"
    deseq_specs = [s for s in specs.values() if s.get("family") == "deseq2"]
    apeglm_spec = next((s for s in deseq_specs if s["key"] == "deseq2_apeglm"), None)
    mle_spec = next((s for s in deseq_specs if s["key"] == "deseq2_mle"), None)
    apeglm_file = apeglm_spec["output_file"] if apeglm_spec else "de_deseq2_apeglm.tsv"
    mle_file = mle_spec["output_file"] if mle_spec else "de_deseq2_mle.tsv"

    if m_method == descriptive_key:
        fn = descriptive_file
        rel = f"{modern_dir}/{fn}"
        if fn not in declared_set:
            out[descriptive_key] = _method_entry(
                descriptive_key, rel, status="missing",
                reason=f"descriptive two-sample mode: {fn} is not declared in modern_de.manifest.json files",
                descriptive=True,
            )
        else:
            entry = _method_entry(descriptive_key, rel, descriptive=True)
            _check_method_artifact(side, entry)
            out[descriptive_key] = entry
        return out

    if m_method not in ("deseq2/limma", None):
        return out

    shrink = manifest.get("deseq2_shrinkage") if isinstance(manifest.get("deseq2_shrinkage"), dict) else None
    named = _scalar(manifest.get("deseq2_output_file"))
    if named is None and shrink is not None:
        named = _scalar(shrink.get("output_file"))
    actual = _scalar(shrink.get("actual")) if shrink else None
    applied = shrink.get("applied") if shrink and isinstance(shrink.get("applied"), bool) else None

    d_file = None
    d_status = None
    d_reason = None
    valid_files = tuple(s["output_file"] for s in deseq_specs)
    if named:
        if named in valid_files:
            d_file = named
        else:
            d_status = "error"
            d_reason = f"unsupported DESeq2 output file declared in modern_de manifest: {named}"
    if d_file is None and d_status is None:
        has_ap = apeglm_file in declared_set
        has_mle = mle_file in declared_set
        if has_ap and has_mle:
            d_status = "error"
            d_reason = (
                f"ambiguous DESeq2 output: both {apeglm_file} and "
                f"{mle_file} are declared in modern_de manifest"
            )
        elif has_ap:
            d_file = apeglm_file
        elif has_mle:
            d_file = mle_file
    is_mle = d_file == mle_file
    if not is_mle and actual is not None and actual.upper() == "MLE":
        is_mle = True
    if not is_mle and applied is False:
        is_mle = True
    if d_status is None and d_file == apeglm_file and is_mle:
        d_status = "error"
        d_reason = (
            f"manifest inconsistency: {apeglm_file} declared but "
            "deseq2_shrinkage reports MLE / shrinkage not applied"
        )
    if d_status is None and d_file == mle_file and (
        applied is True or (actual is not None and actual.upper() == "APEGLM")
    ):
        d_status = "error"
        d_reason = (
            f"manifest inconsistency: {mle_file} declared but "
            "deseq2_shrinkage reports apeglm/shrinkage applied"
        )

    has_deseq2_evidence = bool(
        named or shrink is not None or apeglm_file in declared_set
        or mle_file in declared_set or d_status is not None
    )
    if has_deseq2_evidence:
        key = "deseq2_mle" if is_mle else "deseq2_apeglm"
        fn = d_file or (mle_file if is_mle else apeglm_file)
        rel = f"{modern_dir}/{fn}"
        if d_status is not None:
            entry = _method_entry(key, rel, status=d_status, reason=d_reason)
            entry["reason_code"] = "method_manifest_inconsistent" if d_status == "error" else "method_not_declared"
            out[key] = entry
        elif d_file not in declared_set:
            entry = _method_entry(
                key, rel, status="missing",
                reason=(
                    f"DESeq2 table {d_file} is selected by manifest metadata but is not "
                    "declared in modern_de.manifest.json files"
                ),
            )
            entry["reason_code"] = "method_not_declared"
            out[key] = entry
        else:
            entry = _method_entry(key, rel)
            _check_method_artifact(side, entry)
            out[key] = entry

    for spec in specs.values():
        if not spec.get("inferential") or spec.get("family") == "deseq2":
            continue
        fn = spec["output_file"]
        if fn in declared_set:
            entry = _method_entry(spec["key"], f"{modern_dir}/{fn}")
            _check_method_artifact(side, entry)
            out[spec["key"]] = entry
    return out


def _load_model_info(side: dict, slug: str) -> dict:
    cache = side["_model_cache"]
    if slug in cache:
        return cache[slug]
    rel = _model_manifest_rel(side["manifest"], slug)
    info: dict[str, Any] = {
        "slug": slug,
        "manifest_path": rel,
        "manifest_status": "missing",
        "manifest_reason": None,
        "manifest": None,
        "fields": {},
        "methods": {},
        "usable_methods": [],
        "declared_methods": [],
        "legacy_de": _legacy_info(side, slug),
    }
    payload, read_info = _read_verified_json(side, rel)
    if payload is None:
        info["manifest_status"] = read_info.get("status", "missing")
        info["manifest_reason"] = read_info.get("reason")
        cache[slug] = info
        return info
    if not isinstance(payload, dict):
        info["manifest_status"] = "invalid"
        info["manifest_reason"] = "model manifest is not a JSON object"
        cache[slug] = info
        return info
    step = _scalar(payload.get("step"))
    if step is not None and step != "modern_de":
        info["manifest_status"] = "invalid_step"
        info["manifest_reason"] = f"model manifest step is {step!r}, expected 'modern_de'"
        cache[slug] = info
        return info
    info["manifest"] = payload
    info["manifest_status"] = "ok"
    info["methods"] = _resolve_methods(side, slug, payload)
    fields = {k: copy.deepcopy(payload.get(k)) for k in MODEL_FIELDS if k in payload}
    fields["declared_methods"] = sorted(info["methods"])
    fields["usable_methods"] = sorted(
        k for k, v in info["methods"].items() if v["status"] == "ok" and v["file_verified"]
    )
    info["fields"] = fields
    info["usable_methods"] = fields["usable_methods"]
    info["declared_methods"] = fields["declared_methods"]
    cache[slug] = info
    return info


def compare_design(side_a: dict, side_b: dict) -> dict:
    slugs_a = _model_slugs(side_a["manifest"])
    slugs_b = _model_slugs(side_b["manifest"])
    set_a, set_b = set(slugs_a), set(slugs_b)
    models_only_a = sorted(set_a - set_b)
    models_only_b = sorted(set_b - set_a)
    models = {}
    for slug in sorted(set_a | set_b):
        info_a = _load_model_info(side_a, slug) if slug in set_a else None
        info_b = _load_model_info(side_b, slug) if slug in set_b else None
        if info_a and info_b:
            field_diff = deep_diff(info_a["fields"], info_b["fields"])
            methods_only_a = sorted(set(info_a["methods"]) - set(info_b["methods"]))
            methods_only_b = sorted(set(info_b["methods"]) - set(info_a["methods"]))
            status_equal = info_a["manifest_status"] == info_b["manifest_status"]
            identical = bool(not field_diff and status_equal and info_a["manifest_status"] == "ok")
        else:
            field_diff = []
            methods_only_a = sorted(info_a["methods"]) if info_a else []
            methods_only_b = sorted(info_b["methods"]) if info_b else []
            identical = False
        models[slug] = {
            "present_a": info_a is not None,
            "present_b": info_b is not None,
            "manifest_path_a": info_a["manifest_path"] if info_a else None,
            "manifest_path_b": info_b["manifest_path"] if info_b else None,
            "manifest_status_a": info_a["manifest_status"] if info_a else None,
            "manifest_reason_a": info_a["manifest_reason"] if info_a else None,
            "manifest_status_b": info_b["manifest_status"] if info_b else None,
            "manifest_reason_b": info_b["manifest_reason"] if info_b else None,
            "available_methods_a": info_a["usable_methods"] if info_a else [],
            "available_methods_b": info_b["usable_methods"] if info_b else [],
            "methods_only_a": methods_only_a,
            "methods_only_b": methods_only_b,
            "changed_fields": field_diff,
            "identical": identical,
            "legacy_de_a": info_a["legacy_de"] if info_a else None,
            "legacy_de_b": info_b["legacy_de"] if info_b else None,
        }

    plan_a = side_a["manifest"].get("analysis_plan") or {}
    plan_b = side_b["manifest"].get("analysis_plan") or {}
    steps_a = list(plan_a.get("enabled_steps") or [])
    steps_b = list(plan_b.get("enabled_steps") or [])
    plan_out: dict[str, Any] = {
        "a": {k: copy.deepcopy(plan_a.get(k)) for k in (
            "sha256", "schema_version", "snapshot_path", "enabled_steps",
            "skip_reasons", "model_manifests", "top_manifests", "reports")},
        "b": {k: copy.deepcopy(plan_b.get(k)) for k in (
            "sha256", "schema_version", "snapshot_path", "enabled_steps",
            "skip_reasons", "model_manifests", "top_manifests", "reports")},
        "sha256": {"a": plan_a.get("sha256"), "b": plan_b.get("sha256"),
                   "equal": _json_equal(plan_a.get("sha256"), plan_b.get("sha256"))},
        "schema_version": {"a": plan_a.get("schema_version"), "b": plan_b.get("schema_version"),
                           "equal": _json_equal(plan_a.get("schema_version"), plan_b.get("schema_version"))},
        "enabled_steps": {
            "a": steps_a, "b": steps_b,
            "added_in_b": sorted(set(steps_b) - set(steps_a)),
            "removed_from_a": sorted(set(steps_a) - set(steps_b)),
        },
        "skip_reasons_diff": deep_diff(plan_a.get("skip_reasons") or {}, plan_b.get("skip_reasons") or {},
                                       "analysis_plan.skip_reasons"),
        "model_manifests_diff": deep_diff(plan_a.get("model_manifests") or {}, plan_b.get("model_manifests") or {},
                                          "analysis_plan.model_manifests"),
        "top_manifests_diff": deep_diff(plan_a.get("top_manifests") or [], plan_b.get("top_manifests") or [],
                                        "analysis_plan.top_manifests"),
        "reports_diff": deep_diff(plan_a.get("reports") or [], plan_b.get("reports") or [],
                                  "analysis_plan.reports"),
    }
    plan_changed = bool(
        not plan_out["sha256"]["equal"]
        or not plan_out["schema_version"]["equal"]
        or plan_out["enabled_steps"]["added_in_b"]
        or plan_out["enabled_steps"]["removed_from_a"]
        or plan_out["skip_reasons_diff"]
        or plan_out["model_manifests_diff"]
        or plan_out["top_manifests_diff"]
        or plan_out["reports_diff"]
    )
    plan_out["changed"] = plan_changed
    models_changed = bool(
        models_only_a or models_only_b or any(not m["identical"] for m in models.values())
    )
    return {
        "changed": bool(models_changed or plan_changed),
        "models_only_a": models_only_a,
        "models_only_b": models_only_b,
        "models": models,
        "analysis_plan": plan_out,
    }


# ---------------------------------------------------------------------------
# Effect table parsing and statistics
# ---------------------------------------------------------------------------
def _parse_number(raw):
    if raw is None:
        return None, False
    text = str(raw).strip()
    if not text or text.upper() in ("NA", "NAN", "NULL", "NONE"):
        return None, False
    try:
        value = float(text)
    except ValueError:
        return None, True
    if not math.isfinite(value):
        return None, True
    return value, False


def _load_de_table(side: dict, rel_path: str, method_key: str) -> dict:
    spec = METHOD_SPECS[method_key]
    text, info = _read_verified_artifact(side, rel_path)
    if text is None:
        raise TableError(
            f"{info.get('reason')}", kind="artifact",
            code=info.get("status", "artifact_unavailable"),
        )
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if not reader.fieldnames:
        raise TableError(f"DE table is empty or has no header: {rel_path}")
    raw_header = [str(h).strip() for h in reader.fieldnames]
    if len(set(raw_header)) != len(raw_header):
        raise TableError(f"DE table {rel_path} has duplicate column names")
    header = raw_header
    if "gene_id" not in header:
        raise TableError(f"DE table {rel_path} is missing required column gene_id")
    lfc_col = spec["lfc_column"]
    if lfc_col not in header:
        raise TableError(f"DE table {rel_path} is missing required column {lfc_col}")
    padj_col = spec["padj_column"]
    if padj_col is not None and padj_col not in header:
        raise TableError(f"DE table {rel_path} is missing required column {padj_col}")
    rows = {}
    duplicates = []
    missing_gene_id = 0
    invalid_lfc = 0
    invalid_padj = 0
    n_rows = 0
    for raw in reader:
        n_rows += 1
        gene = str(raw.get("gene_id") or "").strip()
        if not gene:
            missing_gene_id += 1
            continue
        if gene in rows:
            duplicates.append(gene)
            continue
        lfc, bad_lfc = _parse_number(raw.get(lfc_col))
        invalid_lfc += 1 if bad_lfc else 0
        padj = None
        if padj_col is not None:
            padj, bad_padj = _parse_number(raw.get(padj_col))
            invalid_padj += 1 if bad_padj else 0
        rows[gene] = {"gene_id": gene, "lfc": lfc, "padj": padj}
    if duplicates:
        raise TableError(
            f"DE table {rel_path} has duplicate gene_id values "
            f"({len(set(duplicates))} duplicated; e.g. {', '.join(sorted(set(duplicates))[:5])})"
        )
    if not rows:
        raise TableError(f"DE table {rel_path} has no non-empty gene_id values")
    return {
        "rel_path": rel_path,
        "n_rows": n_rows,
        "n_genes": len(rows),
        "n_missing_gene_id": missing_gene_id,
        "invalid_lfc_values": invalid_lfc,
        "invalid_padj_values": invalid_padj if padj_col is not None else None,
        "columns": header,
        "lfc_column": lfc_col,
        "padj_column": padj_col,
        "rows": rows,
        "gene_ids": sorted(rows),
    }


def _compare_tables(table_a: dict, table_b: dict, shared_genes: list,
                    only_a: list, only_b: list, method_key: str, thresholds: dict) -> dict:
    spec = METHOD_SPECS[method_key]
    inferential = spec["inferential"]
    padj_cutoff = thresholds["padj_cutoff"]
    lfc_cutoff = thresholds["lfc_cutoff"]
    rows_a = table_a["rows"]
    rows_b = table_b["rows"]

    pairs_x, pairs_y = [], []
    sign_agreement = 0
    sign_disagreement = 0
    sign_zero = 0
    sign_disagreement_thresholded = 0
    sign_disagreement_genes = []
    n_lfc_changed = 0
    n_padj_changed: int | None = 0 if inferential else None
    abs_diffs = []
    abs_padj_diffs = []
    gained, lost, both_sig, both_sig_opposite = [], [], [], []
    above_gained, above_lost, above_both = [], [], []
    gene_rows = []

    for gene in shared_genes:
        ra, rb = rows_a[gene], rows_b[gene]
        la, lb = ra["lfc"], rb["lfc"]
        sig_a: bool | None = None
        sig_b: bool | None = None
        pa, pb = ra["padj"], rb["padj"]
        a_fin, b_fin = _finite(la), _finite(lb)
        both_fin = a_fin and b_fin
        if both_fin:
            pairs_x.append(float(la))
            pairs_y.append(float(lb))
            diff = float(lb) - float(la)
            abs_diffs.append(abs(diff))
            if not _values_equal_tol(la, lb):
                n_lfc_changed += 1
            sa, sb = _sign(la), _sign(lb)
            opposite = (sa is not None and sb is not None and sa * sb < 0)
            if opposite:
                sign_disagreement += 1
                sign_disagreement_genes.append(gene)
                if max(abs(float(la)), abs(float(lb))) >= lfc_cutoff:
                    sign_disagreement_thresholded += 1
            elif sa == 0 or sb == 0:
                sign_zero += 1
            elif sa == sb:
                sign_agreement += 1
            else:
                sign_zero += 1
        else:
            opposite = False
            if not _values_equal_tol(la, lb):
                n_lfc_changed += 1
        if inferential:
            if not _values_equal_tol(pa, pb):
                n_padj_changed = (n_padj_changed or 0) + 1
            if both_fin and _finite(pa) and _finite(pb):
                abs_padj_diffs.append(abs(float(pb) - float(pa)))
            sig_a = bool(_finite(la) and _finite(pa) and pa < padj_cutoff and abs(la) >= lfc_cutoff)
            sig_b = bool(_finite(lb) and _finite(pb) and pb < padj_cutoff and abs(lb) >= lfc_cutoff)
            if sig_a and sig_b:
                both_sig.append(gene)
                if opposite:
                    both_sig_opposite.append(gene)
            if sig_b and not sig_a:
                gained.append(gene)
            if sig_a and not sig_b:
                lost.append(gene)
            if sig_a and sig_b:
                if opposite:
                    category = "both_significant_opposite_direction"
                else:
                    category = "retained_significant"
            elif sig_b:
                category = "gained_significant"
            elif sig_a:
                category = "lost_significant"
            elif opposite:
                category = ("sign_disagreement_thresholded"
                            if max(abs(float(la)), abs(float(lb))) >= lfc_cutoff
                            else "sign_disagreement")
            elif both_fin and not _values_equal_tol(la, lb):
                category = "estimate_changed"
            elif la is None or lb is None:
                if not _values_equal_tol(la, lb):
                    category = "estimate_changed"
                else:
                    category = "unchanged"
            else:
                category = "unchanged"
            threshold_hit_a = bool(_finite(la) and abs(la) >= lfc_cutoff)
            threshold_hit_b = bool(_finite(lb) and abs(lb) >= lfc_cutoff)
        else:
            sig_a = None
            sig_b = None
            threshold_hit_a = bool(_finite(la) and abs(la) >= lfc_cutoff)
            threshold_hit_b = bool(_finite(lb) and abs(lb) >= lfc_cutoff)
            if threshold_hit_a and threshold_hit_b:
                above_both.append(gene)
            if threshold_hit_b and not threshold_hit_a:
                above_gained.append(gene)
            if threshold_hit_a and not threshold_hit_b:
                above_lost.append(gene)
            if threshold_hit_a and threshold_hit_b:
                category = ("both_above_lfc_opposite_direction" if opposite
                            else "above_lfc_retained")
            elif threshold_hit_b:
                category = "above_lfc_gained"
            elif threshold_hit_a:
                category = "above_lfc_lost"
            elif opposite:
                category = ("sign_disagreement_thresholded"
                            if max(abs(float(la)), abs(float(lb))) >= lfc_cutoff
                            else "sign_disagreement")
            elif both_fin and not _values_equal_tol(la, lb):
                category = "estimate_changed"
            elif not _values_equal_tol(la, lb):
                category = "estimate_changed"
            else:
                category = "unchanged"
        gene_rows.append({
            "model_slug": None,  # filled by caller
            "method_key_a": method_key,
            "method_key_b": method_key,
            "gene_id": gene,
            "presence": "shared",
            "category": category,
            "lfc_a": la, "lfc_b": lb,
            "lfc_diff": (float(lb) - float(la)) if both_fin else None,
            "padj_a": pa, "padj_b": pb,
            "sig_a": sig_a, "sig_b": sig_b,
            "threshold_hit_a": threshold_hit_a, "threshold_hit_b": threshold_hit_b,
            "opposite_sign": bool(opposite),
        })
    only_a_threshold = []
    only_b_threshold = []
    for gene in only_a:
        r = rows_a[gene]
        la, pa = r["lfc"], r["padj"]
        sig_only_a = bool(_finite(la) and abs(la) >= lfc_cutoff)
        if inferential and _finite(pa):
            sig_only_a = bool(sig_only_a and pa < padj_cutoff)
        if sig_only_a:
            only_a_threshold.append(gene)
        gene_rows.append({
            "model_slug": None, "method_key_a": method_key, "method_key_b": method_key,
            "gene_id": gene, "presence": "only_a", "category": "gene_only_in_a",
            "lfc_a": la, "lfc_b": None, "lfc_diff": None, "padj_a": pa, "padj_b": None,
            "sig_a": (bool(_finite(la) and _finite(pa) and pa < padj_cutoff and abs(la) >= lfc_cutoff)
                      if inferential else None),
            "sig_b": None,
            "threshold_hit_a": bool(_finite(la) and abs(la) >= lfc_cutoff),
            "threshold_hit_b": None,
            "opposite_sign": None,
        })
    for gene in only_b:
        r = rows_b[gene]
        lb, pb = r["lfc"], r["padj"]
        sig_only_b = bool(_finite(lb) and abs(lb) >= lfc_cutoff)
        if inferential and _finite(pb):
            sig_only_b = bool(sig_only_b and pb < padj_cutoff)
        if sig_only_b:
            only_b_threshold.append(gene)
        gene_rows.append({
            "model_slug": None, "method_key_a": method_key, "method_key_b": method_key,
            "gene_id": gene, "presence": "only_b", "category": "gene_only_in_b",
            "lfc_a": None, "lfc_b": lb, "lfc_diff": None, "padj_a": None, "padj_b": pb,
            "sig_a": None,
            "sig_b": (bool(_finite(lb) and _finite(pb) and pb < padj_cutoff and abs(lb) >= lfc_cutoff)
                      if inferential else None),
            "threshold_hit_a": None,
            "threshold_hit_b": bool(_finite(lb) and abs(lb) >= lfc_cutoff),
            "opposite_sign": None,
        })
    gene_rows.sort(key=lambda r: (r["gene_id"], r["presence"]))

    pearson, pearson_status, pearson_reason = _pearson(pairs_x, pairs_y)
    spearman, spearman_status, spearman_reason = _spearman(pairs_x, pairs_y)
    n_shared_finite = len(pairs_x)
    sign_total = n_shared_finite
    sign = {
        "agreement": sign_agreement,
        "disagreement": sign_disagreement,
        "zero": sign_zero,
        "agreement_fraction": (round(sign_agreement / sign_total, 12) if sign_total else None),
        "disagreement_thresholded": sign_disagreement_thresholded,
        "disagreement_genes": sign_disagreement_genes,
    }
    estimates = {
        "n_lfc_changed": n_lfc_changed,
        "n_padj_changed": n_padj_changed,
        "max_abs_lfc_diff": (max(abs_diffs) if abs_diffs else None),
        "mean_abs_lfc_diff": (sum(abs_diffs) / len(abs_diffs) if abs_diffs else None),
        "max_abs_padj_diff": (max(abs_padj_diffs) if abs_padj_diffs else None),
        "estimates_identical": bool(
            not only_a and not only_b and n_lfc_changed == 0
            and (not inferential or n_padj_changed == 0)
        ),
    }
    if inferential:
        significance = {
            "available": True,
            "reason": None,
            "padj_cutoff": padj_cutoff,
            "lfc_cutoff": lfc_cutoff,
            "definition": "padj < padj_cutoff AND abs(log2FC) >= lfc_cutoff (both finite)",
            "n_significant_a": len(lost) + len(both_sig),
            "n_significant_b": len(gained) + len(both_sig),
            "n_both_significant": len(both_sig),
            "n_gained_significant": len(gained),
            "n_lost_significant": len(lost),
            "gained_significant_genes": sorted(gained),
            "lost_significant_genes": sorted(lost),
            "both_significant_opposite_direction_genes": sorted(both_sig_opposite),
            "significant_genes_only_in_a": sorted(only_a_threshold),
            "significant_genes_only_in_b": sorted(only_b_threshold),
            "note": (
                "gained/lost and both-significant counts are over matched (shared) gene_id values; "
                "genes present in only one run are reported separately in "
                "significant_genes_only_in_a/significant_genes_only_in_b and are not mixed into "
                "matched gained/lost counts"
            ),
            "descriptive_threshold_only": None,
        }
    else:
        significance = {
            "available": False,
            "reason": (
                "descriptive two-sample log2FC-only mode has no p-values; "
                "statistical significance (padj) cannot be assessed"
            ),
            "padj_cutoff": None,
            "lfc_cutoff": lfc_cutoff,
            "definition": None,
            "n_significant_a": None,
            "n_significant_b": None,
            "n_both_significant": None,
            "n_gained_significant": None,
            "n_lost_significant": None,
            "gained_significant_genes": None,
            "lost_significant_genes": None,
            "both_significant_opposite_direction_genes": None,
            "significant_genes_only_in_a": None,
            "significant_genes_only_in_b": None,
            "note": (
                "descriptive two-sample mode has no statistical significance; "
                "threshold-only genes present in only one run are listed in descriptive_threshold_only"
            ),
            "descriptive_threshold_only": {
                "definition": "abs(log2FC) >= lfc_cutoff (threshold-only, NOT statistical significance; no p-values)",
                "lfc_cutoff": lfc_cutoff,
                "n_above_lfc_a": len(above_lost) + len(above_both),
                "n_above_lfc_b": len(above_gained) + len(above_both),
                "n_gained_above_lfc": len(above_gained),
                "n_lost_above_lfc": len(above_lost),
                "gained_above_lfc_genes": sorted(above_gained),
                "lost_above_lfc_genes": sorted(above_lost),
                "above_lfc_genes_only_in_a": sorted(only_a_threshold),
                "above_lfc_genes_only_in_b": sorted(only_b_threshold),
            },
        }
    tables = {
        "n_rows_a": table_a["n_rows"],
        "n_rows_b": table_b["n_rows"],
        "n_genes_a": table_a["n_genes"],
        "n_genes_b": table_b["n_genes"],
        "n_shared_genes": len(shared_genes),
        "n_genes_only_a": len(only_a),
        "n_genes_only_b": len(only_b),
        "genes_only_a_count": len(only_a),
        "genes_only_b_count": len(only_b),
        "n_shared_finite_log2fc": n_shared_finite,
        "n_missing_gene_id_a": table_a["n_missing_gene_id"],
        "n_missing_gene_id_b": table_b["n_missing_gene_id"],
        "invalid_lfc_values_a": table_a["invalid_lfc_values"],
        "invalid_lfc_values_b": table_b["invalid_lfc_values"],
        "invalid_padj_values_a": table_a["invalid_padj_values"],
        "invalid_padj_values_b": table_b["invalid_padj_values"],
        "lfc_column_a": table_a["lfc_column"],
        "lfc_column_b": table_b["lfc_column"],
        "padj_column_a": table_a["padj_column"],
        "padj_column_b": table_b["padj_column"],
        "inferential": inferential,
        "descriptive_two_sample": not inferential,
        "correlations": {
            "pearson": pearson,
            "pearson_status": pearson_status,
            "pearson_reason": pearson_reason,
            "spearman": spearman,
            "spearman_status": spearman_status,
            "spearman_reason": spearman_reason,
            "min_shared_finite_genes": MIN_CORRELATION_GENES,
        },
        "sign": sign,
        "estimate_changes": estimates,
        "significance": significance,
        "notes": [
            "Agreement between runs is not independent validation: compare estimates and "
            "effects explicitly; independent validation requires new samples/experiments or orthogonal assays."
        ],
    }
    if not inferential:
        tables["notes"].append(
            "Descriptive two-sample mode: only log2FC estimates are compared; p-values/padj are "
            "absent (null/NA), so gained/lost 'significant' counts are null and threshold-only "
            "|log2FC| counts are not statistical significance."
        )
    return {"tables": tables, "gene_rows": gene_rows}


# ---------------------------------------------------------------------------
# Model/effect compatibility
# ---------------------------------------------------------------------------
def _norm_contrast(value):
    if value is None:
        return None
    if isinstance(value, dict):
        f = _scalar(value.get("factor"))
        n = _scalar(value.get("numerator"))
        d = _scalar(value.get("denominator"))
        if f is None or n is None or d is None:
            return "invalid"
        return [f, n, d]
    if isinstance(value, list):
        vals = []
        for item in value:
            if isinstance(item, dict):
                f = _scalar(item.get("factor"))
                n = _scalar(item.get("numerator"))
                d = _scalar(item.get("denominator"))
                if f is None or n is None or d is None:
                    return "invalid"
                vals.extend([f, n, d])
            elif isinstance(item, list):
                vals.extend(item)
            else:
                vals.append(item)
        cleaned = []
        for item in vals:
            s = _scalar(item)
            if s is not None:
                cleaned.append(s)
        if not cleaned:
            return None
        return cleaned if len(cleaned) == 3 else "invalid"
    s = _scalar(value)
    if s is None:
        return None
    return "invalid"


def _make_names_like(text: str) -> str:
    out = re.sub(r"[^A-Za-z0-9._]", ".", text)
    if out and (out[0].isdigit() or out.startswith(".")):
        out = "X" + out
    return out


def _shrink_view(manifest: dict):
    shrink = manifest.get("deseq2_shrinkage") if isinstance(manifest.get("deseq2_shrinkage"), dict) else None
    if not shrink:
        return None
    out = {}
    for key in ("actual", "applied", "fallback", "estimate", "method_label"):
        if key in shrink:
            out[key] = copy.deepcopy(shrink.get(key))
    if "coefficient_sign" in shrink:
        out["coefficient_sign"] = _as_number(shrink.get("coefficient_sign"))
    return out


def _shrink_sign(manifest: dict):
    shrink = manifest.get("deseq2_shrinkage") if isinstance(manifest.get("deseq2_shrinkage"), dict) else None
    if not shrink:
        return None
    return _as_number(shrink.get("coefficient_sign"))


def _effect_compatibility(info_a: dict, info_b: dict, entry_a: dict, entry_b: dict,
                          method_key: str) -> dict:
    ma = info_a["manifest"] or {}
    mb = info_b["manifest"] or {}
    spec = METHOD_SPECS[method_key]
    checks = []
    warnings = []

    def add_check(field, value_a, value_b, *, blocking: bool, reason_code: str,
                  equal=None, detail: str | None = None):
        eq = _json_equal(value_a, value_b) if equal is None else bool(equal)
        rec = {
            "field": field, "a": copy.deepcopy(value_a), "b": copy.deepcopy(value_b),
            "equal": bool(eq), "blocking": bool(blocking),
            "reason_code": reason_code if not eq else None,
            "detail": detail,
        }
        checks.append(rec)
        return rec

    # Organism
    org_a = _scalar(ma.get("organism"))
    org_b = _scalar(mb.get("organism"))
    if org_a is None and org_b is None:
        add_check("organism", org_a, org_b, blocking=False, reason_code="organism_metadata_missing",
                  equal=True, detail="organism metadata is missing on both sides")
        warnings.append({"code": "organism_metadata_missing",
                         "detail": "modern_de manifests do not record organism on either side"})
    elif org_a != org_b:
        if org_a is None or org_b is None:
            add_check("organism", org_a, org_b, blocking=True,
                      reason_code="organism_metadata_incomplete",
                      detail="organism is recorded on only one side")
        else:
            add_check("organism", org_a, org_b, blocking=True, reason_code="organism_changed",
                      detail=f"organism changed from {org_a!r} to {org_b!r}")
    else:
        add_check("organism", org_a, org_b, blocking=True, reason_code="organism_changed")

    # Method mode
    mode_a = _scalar(ma.get("method"))
    mode_b = _scalar(mb.get("method"))
    if mode_a is None or mode_b is None:
        add_check("method_mode", mode_a, mode_b, blocking=True,
                  reason_code="method_metadata_missing",
                  detail="modern_de manifest method field is missing or invalid")
    else:
        add_check("method_mode", mode_a, mode_b, blocking=True, reason_code="method_mode_changed")

    # Effect description
    eff_a = _scalar(ma.get("effect_description"))
    eff_b = _scalar(mb.get("effect_description"))
    if eff_a is None or eff_b is None:
        add_check("effect_description", eff_a, eff_b, blocking=True,
                  reason_code="effect_description_missing",
                  detail="effect_description is required to verify effect direction")
    else:
        add_check("effect_description", eff_a, eff_b, blocking=True,
                  reason_code="effect_description_changed")

    # Contrasts
    cont_a = _norm_contrast(ma.get("contrast"))
    cont_b = _norm_contrast(mb.get("contrast"))
    if cont_a == "invalid" or cont_b == "invalid":
        add_check("contrast", ma.get("contrast"), mb.get("contrast"), blocking=True,
                  reason_code="invalid_contrast_metadata", equal=False,
                  detail="invalid contrast specification in modern_de manifest")
    else:
        add_check("contrast", cont_a, cont_b, blocking=True, reason_code="contrast_changed")

    dcont_a = _norm_contrast(ma.get("deseq2_contrast"))
    dcont_b = _norm_contrast(mb.get("deseq2_contrast"))
    if dcont_a == "invalid" or dcont_b == "invalid":
        add_check("deseq2_contrast", ma.get("deseq2_contrast"), mb.get("deseq2_contrast"),
                  blocking=True, reason_code="invalid_contrast_metadata", equal=False,
                  detail="invalid deseq2_contrast specification in modern_de manifest")
    else:
        add_check("deseq2_contrast", dcont_a, dcont_b, blocking=True,
                  reason_code="deseq2_contrast_changed")

    # Internal contrast / deseq2_contrast consistency per side
    for side_label, cont, dcont in ((("a"), cont_a, dcont_a), (("b"), cont_b, dcont_b)):
        if isinstance(cont, list) and isinstance(dcont, list):
            same_factor = cont[0] == dcont[0] or _make_names_like(cont[0]) == dcont[0]
            same_levels = cont[1:] == dcont[1:]
            add_check(
                f"contrast_deseq2_consistency_{side_label}", cont, dcont,
                blocking=True, reason_code="manifest_contrast_inconsistent",
                equal=bool(same_factor and same_levels),
                detail=(None if same_factor and same_levels else
                        f"contrast {cont} and deseq2_contrast {dcont} disagree in side {side_label.upper()}"),
            )
        elif (isinstance(cont, list)) != (isinstance(dcont, list)):
            add_check(
                f"contrast_deseq2_consistency_{side_label}", cont, dcont,
                blocking=True, reason_code="manifest_contrast_inconsistent", equal=False,
                detail=(f"one of contrast/deseq2_contrast is missing in side {side_label.upper()}"),
            )

    # Coefficient / limma_effect / deseq2 coefficient
    coef_a, coef_b = _scalar(ma.get("coefficient")), _scalar(mb.get("coefficient"))
    add_check("coefficient", coef_a, coef_b, blocking=True, reason_code="coefficient_changed")
    limma_a, limma_b = _scalar(ma.get("limma_effect")), _scalar(mb.get("limma_effect"))
    add_check("limma_effect", limma_a, limma_b, blocking=True, reason_code="limma_effect_changed")
    dcoef_a, dcoef_b = _scalar(ma.get("deseq2_coefficient")), _scalar(mb.get("deseq2_coefficient"))
    add_check("deseq2_coefficient", dcoef_a, dcoef_b, blocking=True,
              reason_code="deseq2_coefficient_changed")

    # limma_effect consistency with contrast when both are present
    for side_label, cont, limma_eff in (("a", cont_a, limma_a), ("b", cont_b, limma_b)):
        if isinstance(cont, list) and limma_eff is not None:
            expected = f"{cont[0]}:{cont[1]}_vs_{cont[2]}"
            add_check(
                f"limma_effect_consistency_{side_label}", limma_eff, expected,
                blocking=True, reason_code="manifest_effect_inconsistent",
                equal=(limma_eff == expected),
                detail=(None if limma_eff == expected else
                        f"limma_effect {limma_eff!r} does not match contrast {expected!r} in side {side_label.upper()}"),
            )

    # Coefficient sign (DESeq2 sign-flip adjustment)
    sign_a, sign_b = _shrink_sign(ma), _shrink_sign(mb)
    if sign_a != sign_b:
        add_check("coefficient_sign", sign_a, sign_b, blocking=True,
                  reason_code="coefficient_sign_changed",
                  detail="DESeq2 coefficient_sign differs between runs")
    else:
        add_check("coefficient_sign", sign_a, sign_b, blocking=True,
                  reason_code="coefficient_sign_changed")

    # DESeq2 shrinkage estimator metadata
    if spec["family"] == "deseq2":
        sv_a, sv_b = _shrink_view(ma), _shrink_view(mb)
        if sv_a is None and sv_b is None:
            add_check("deseq2_shrinkage", sv_a, sv_b, blocking=False,
                      reason_code="shrinkage_metadata_missing", equal=True,
                      detail="deseq2_shrinkage metadata missing on both sides")
            warnings.append({"code": "shrinkage_metadata_missing",
                             "detail": "deseq2_shrinkage metadata is missing on both sides"})
        elif sv_a is None or sv_b is None:
            add_check("deseq2_shrinkage", sv_a, sv_b, blocking=True,
                      reason_code="shrinkage_metadata_incomplete",
                      detail="deseq2_shrinkage metadata is present on only one side")
        else:
            add_check("deseq2_shrinkage", sv_a, sv_b, blocking=True,
                      reason_code="estimator_changed")

    # Design formula / reference levels / design columns
    design_a = _scalar(ma.get("design_formula_used")) or _scalar(ma.get("design_formula"))
    design_b = _scalar(mb.get("design_formula_used")) or _scalar(mb.get("design_formula"))
    if design_a is None and design_b is None:
        add_check("design_formula", design_a, design_b, blocking=False,
                  reason_code="design_formula_missing", equal=True,
                  detail="design formula missing on both sides")
        warnings.append({"code": "design_formula_missing",
                         "detail": "design formula is missing on both sides"})
    else:
        add_check("design_formula", design_a, design_b, blocking=True,
                  reason_code="design_changed")
    ref_a, ref_b = copy.deepcopy(ma.get("reference_levels")), copy.deepcopy(mb.get("reference_levels"))
    add_check("reference_levels", ref_a, ref_b, blocking=True,
              reason_code="reference_levels_changed")
    dcols_a, dcols_b = copy.deepcopy(ma.get("design_columns")), copy.deepcopy(mb.get("design_columns"))
    if dcols_a is None or dcols_b is None:
        if dcols_a != dcols_b:
            add_check("design_columns", dcols_a, dcols_b, blocking=False,
                      reason_code="design_columns_missing", equal=False,
                      detail="design_columns recorded on only one side")
            warnings.append({"code": "design_columns_missing",
                             "detail": "design_columns recorded on only one side"})
        else:
            add_check("design_columns", dcols_a, dcols_b, blocking=True,
                      reason_code="design_columns_changed")
    else:
        add_check("design_columns", dcols_a, dcols_b, blocking=True,
                  reason_code="design_columns_changed")

    # Two-sample descriptive groups
    tsg_a = copy.deepcopy(ma.get("two_sample_groups"))
    tsg_b = copy.deepcopy(mb.get("two_sample_groups"))
    if spec["descriptive"]:
        if tsg_a is None or tsg_b is None:
            add_check("two_sample_groups", tsg_a, tsg_b, blocking=True,
                      reason_code="two_sample_groups_missing",
                      detail="descriptive two-sample groups are required to verify effect direction")
        else:
            add_check("two_sample_groups", tsg_a, tsg_b, blocking=True,
                      reason_code="two_sample_groups_changed")
    else:
        add_check("two_sample_groups", tsg_a, tsg_b, blocking=False,
                  reason_code="two_sample_groups_changed")

    # Table selection and estimator metadata
    add_check("table_selection", entry_a["rel_path"], entry_b["rel_path"], blocking=True,
              reason_code="table_changed")
    add_check("estimate_type", entry_a["estimate_type"], entry_b["estimate_type"], blocking=True,
              reason_code="estimate_type_changed")
    add_check("is_shrunken", entry_a["is_shrunken"], entry_b["is_shrunken"], blocking=True,
              reason_code="estimate_type_changed")
    add_check("unit", "log2FC", "log2FC", blocking=True, reason_code="unit_changed")

    # Informational sample-used differences (not blocking: samples changing is a migration review use case)
    def _samples_list(m):
        raw = m.get("samples_used")
        if isinstance(raw, list):
            return sorted(str(x) for x in raw if x is not None)
        if isinstance(raw, str) and raw.strip() and raw.strip().upper() not in ("NA", "NULL", "NONE"):
            return [raw.strip()]
        return []

    samples_a = _samples_list(ma)
    samples_b = _samples_list(mb)
    if samples_a != samples_b:
        add_check("samples_used", samples_a, samples_b, blocking=False,
                  reason_code="samples_used_changed",
                  detail="sample composition used by the model differs; effect comparison still uses the matched table rows")
        warnings.append({
            "code": "samples_used_changed",
            "detail": f"model samples_used differs: {len(samples_a)} in A vs {len(samples_b)} in B",
        })
    else:
        add_check("samples_used", samples_a, samples_b, blocking=False,
                  reason_code="samples_used_changed")

    blocking_reasons = []
    for chk in checks:
        if chk["blocking"] and not chk["equal"] and chk["reason_code"]:
            if chk["reason_code"] not in blocking_reasons:
                blocking_reasons.append(chk["reason_code"])
    return {
        "checks": checks,
        "blocking_reasons": blocking_reasons,
        "warnings": warnings,
        "samples_used_equal": samples_a == samples_b,
    }


def _empty_record(slug: str, key_a, key_b, info_a, info_b, entry_a, entry_b) -> dict:
    return {
        "comparison_id": "",
        "scope": "model_method" if key_a and key_b else "model",
        "model_slug": slug,
        "model_name": _scalar((info_a["manifest"] or {}).get("model")) if info_a and info_a.get("manifest") else (
            _scalar((info_b["manifest"] or {}).get("model")) if info_b and info_b.get("manifest") else None
        ),
        "method_key_a": key_a,
        "method_key_b": key_b,
        "method_label_a": entry_a["label"] if entry_a else None,
        "method_label_b": entry_b["label"] if entry_b else None,
        "estimate_type_a": entry_a["estimate_type"] if entry_a else None,
        "estimate_type_b": entry_b["estimate_type"] if entry_b else None,
        "is_shrunken_a": entry_a["is_shrunken"] if entry_a else None,
        "is_shrunken_b": entry_b["is_shrunken"] if entry_b else None,
        "inferential": (entry_a or entry_b or {}).get("inferential"),
        "unit": "log2FC",
        "table_a": entry_a["rel_path"] if entry_a else None,
        "table_b": entry_b["rel_path"] if entry_b else None,
        "status": None,
        "compatible": None,
        "incompatibility_reasons": [],
        "unavailable_reasons": [],
        "warnings": [],
        "detail": None,
        "effect_compatibility": None,
        "tables": None,
    }


def _model_record(slug, info_a, info_b, status, *, reasons=None, unavailable=None,
                  detail=None, compatible=None, checks=None):
    rec = _empty_record(slug, None, None, info_a, info_b, None, None)
    rec["comparison_id"] = f"{slug}::model"
    rec["scope"] = "model"
    rec["status"] = status
    rec["compatible"] = compatible
    rec["incompatibility_reasons"] = list(reasons or [])
    rec["unavailable_reasons"] = list(unavailable or [])
    rec["detail"] = detail
    if checks is not None:
        rec["effect_compatibility"] = {"checks": checks, "blocking_reasons": list(reasons or []),
                                       "warnings": [], "samples_used_equal": None}
    return rec


def _compare_shared_method(side_a, side_b, slug, info_a, info_b, key, thresholds) -> tuple:
    entry_a = info_a["methods"].get(key)
    entry_b = info_b["methods"].get(key)
    rec = _empty_record(slug, key, key, info_a, info_b, entry_a, entry_b)
    rec["comparison_id"] = f"{slug}::{key}"
    entry_a = entry_a or {"label": None, "estimate_type": None, "is_shrunken": None,
                          "inferential": True, "rel_path": None, "status": "missing",
                          "reason": "method entry missing", "reason_code": "method_missing",
                          "key": key, "family": METHOD_SPECS[key]["family"]}
    entry_b = entry_b or dict(entry_a)
    compat = _effect_compatibility(info_a, info_b, entry_a, entry_b, key)
    rec["effect_compatibility"] = {
        "checks": compat["checks"],
        "blocking_reasons": compat["blocking_reasons"],
        "warnings": compat["warnings"],
        "samples_used_equal": compat["samples_used_equal"],
    }
    rec["warnings"].extend(compat["warnings"])
    if compat["blocking_reasons"]:
        rec["status"] = "incompatible"
        rec["compatible"] = False
        rec["incompatibility_reasons"] = list(compat["blocking_reasons"])
        bad = [c for c in compat["checks"] if c["blocking"] and not c["equal"]]
        rec["detail"] = "; ".join(
            (c.get("detail") or f"{c['field']} changed ({c['a']!r} -> {c['b']!r})") for c in bad
        )
        return rec, []

    # Artifact / table availability
    problems = []
    for side_label, entry in (("a", entry_a), ("b", entry_b)):
        if entry.get("status") != "ok":
            code = entry.get("reason_code") or f"method_{entry.get('status')}_{side_label}"
            problems.append((side_label, code, entry.get("reason") or f"method table {entry.get('status')}"))
        elif not entry.get("file_verified"):
            problems.append((side_label, "table_not_verified", "table artifact was not verified"))
    if problems:
        statuses = [e.get("status") for e in (entry_a, entry_b)]
        rec["status"] = "error" if any(s in ("error", "missing") for s in statuses) else "unavailable"
        rec["compatible"] = None
        rec["unavailable_reasons"] = [p[1] for p in problems]
        rec["detail"] = "; ".join(f"run {lbl.upper()}: {code} ({msg})" for lbl, code, msg in problems)
        return rec, []

    try:
        table_a = _load_de_table(side_a, entry_a["rel_path"], key)
    except TableError as exc:
        rec["status"] = "unavailable" if exc.kind == "artifact" else "error"
        rec["compatible"] = None
        rec["unavailable_reasons"] = [f"table_a_{exc.code}"]
        rec["detail"] = f"run A table could not be loaded: {exc}"
        return rec, []
    try:
        table_b = _load_de_table(side_b, entry_b["rel_path"], key)
    except TableError as exc:
        rec["status"] = "unavailable" if exc.kind == "artifact" else "error"
        rec["compatible"] = None
        rec["unavailable_reasons"] = [f"table_b_{exc.code}"]
        rec["detail"] = f"run B table could not be loaded: {exc}"
        return rec, []

    genes_a = set(table_a["gene_ids"])
    genes_b = set(table_b["gene_ids"])
    shared = sorted(genes_a & genes_b)
    only_a = sorted(genes_a - genes_b)
    only_b = sorted(genes_b - genes_a)
    if not shared:
        rec["status"] = "incompatible"
        rec["compatible"] = False
        rec["incompatibility_reasons"] = ["no_shared_genes"]
        rec["detail"] = (
            f"no shared gene_id values between run A ({len(genes_a)} genes) and run B "
            f"({len(genes_b)} genes); tables were not compared"
        )
        rec["tables"] = {
            "n_genes_a": len(genes_a), "n_genes_b": len(genes_b),
            "n_shared_genes": 0, "n_genes_only_a": len(only_a), "n_genes_only_b": len(only_b),
        }
        return rec, []
    stats = _compare_tables(table_a, table_b, shared, only_a, only_b, key, thresholds)
    if only_a or only_b:
        rec["warnings"].append({
            "code": "partial_gene_set",
            "detail": (
                f"gene sets differ: {len(only_a)} gene(s) only in A, {len(only_b)} only in B; "
                f"comparison uses {len(shared)} shared genes (full per-gene table in effect_gene_changes.tsv)"
            ),
        })
    rec["status"] = "compared"
    rec["compatible"] = True
    rec["tables"] = stats["tables"]
    rec["detail"] = (
        f"compared {len(shared)} shared genes ({stats['tables']['n_shared_finite_log2fc']} finite log2FC pairs)"
    )
    gene_rows = stats["gene_rows"]
    for row in gene_rows:
        row["model_slug"] = slug
        row["comparison_id"] = rec["comparison_id"]
        row["method_key_a"] = key
        row["method_key_b"] = key
    return rec, gene_rows


def _unmatched_pair_record(slug, info_a, info_b, key_a, key_b, entry_a, entry_b):
    rec = _empty_record(slug, key_a, key_b, info_a, info_b, entry_a, entry_b)
    rec["comparison_id"] = f"{slug}::{key_a}__vs__{key_b}"
    rec["status"] = "incompatible"
    rec["compatible"] = False
    rec["incompatibility_reasons"] = ["method_changed_within_family"]
    rec["detail"] = (
        f"method/estimator changed within family {entry_a['family']!r}: "
        f"{key_a} ({entry_a['estimate_type']}) -> {key_b} ({entry_b['estimate_type']}); "
        "tables were not compared"
    )
    checks = [
        {"field": "method_key", "a": key_a, "b": key_b, "equal": False, "blocking": True,
         "reason_code": "method_changed_within_family",
         "detail": rec["detail"]},
        {"field": "estimate_type", "a": entry_a["estimate_type"], "b": entry_b["estimate_type"],
         "equal": entry_a["estimate_type"] == entry_b["estimate_type"], "blocking": True,
         "reason_code": "estimate_type_changed", "detail": None},
        {"field": "is_shrunken", "a": entry_a["is_shrunken"], "b": entry_b["is_shrunken"],
         "equal": entry_a["is_shrunken"] == entry_b["is_shrunken"], "blocking": True,
         "reason_code": "estimate_type_changed", "detail": None},
    ]
    rec["effect_compatibility"] = {
        "checks": checks,
        "blocking_reasons": ["method_changed_within_family"],
        "warnings": [], "samples_used_equal": None,
    }
    return rec


def compare_effects(side_a: dict, side_b: dict, design: dict, thresholds: dict) -> dict:
    comparisons = []
    gene_rows = []
    model_status = []
    legacy_not_compared = []

    for slug, model in sorted(design["models"].items()):
        info_a = _load_model_info(side_a, slug) if model["present_a"] else None
        info_b = _load_model_info(side_b, slug) if model["present_b"] else None
        if info_a and info_a["legacy_de"]["present"]:
            legacy_not_compared.append({"run": "a", **info_a["legacy_de"], "model_slug": slug})
        if info_b and info_b["legacy_de"]["present"]:
            legacy_not_compared.append({"run": "b", **info_b["legacy_de"], "model_slug": slug})
        if not model["present_a"] or not model["present_b"]:
            model_status.append({
                "model_slug": slug,
                "status": "only_in_a" if model["present_a"] else "only_in_b",
                "comparison_id": f"{slug}::model",
            })
            continue
        assert info_a is not None and info_b is not None
        if info_a["manifest"] is None or info_b["manifest"] is None:
            reasons = []
            if info_a["manifest"] is None:
                reasons.append(f"model_manifest_{info_a['manifest_status']}_a")
            if info_b["manifest"] is None:
                reasons.append(f"model_manifest_{info_b['manifest_status']}_b")
            detail = "; ".join(
                x for x in (
                    f"A: {info_a['manifest_status']} ({info_a['manifest_reason']})"
                    if info_a["manifest"] is None else None,
                    f"B: {info_b['manifest_status']} ({info_b['manifest_reason']})"
                    if info_b["manifest"] is None else None,
                ) if x
            )
            rec = _model_record(slug, info_a, info_b, "unavailable",
                                unavailable=reasons, detail=detail)
            comparisons.append(rec)
            model_status.append({"model_slug": slug, "status": "unavailable",
                                 "comparison_id": rec["comparison_id"]})
            continue

        ma, mb = info_a["manifest"] or {}, info_b["manifest"] or {}
        before_count = len(comparisons)
        mode_a, mode_b = _scalar(ma.get("method")), _scalar(mb.get("method"))
        if mode_a != mode_b:
            rec = _model_record(
                slug, info_a, info_b, "incompatible",
                reasons=["method_mode_changed"], compatible=False,
                detail=f"model method mode changed: {mode_a!r} -> {mode_b!r}; tables were not compared",
                checks=[{"field": "method_mode", "a": mode_a, "b": mode_b,
                         "equal": False, "blocking": True,
                         "reason_code": "method_mode_changed", "detail": None}],
            )
            comparisons.append(rec)
            model_status.append({"model_slug": slug, "status": "incompatible"})
            continue

        methods_a = info_a["methods"]
        methods_b = info_b["methods"]
        keys_a, keys_b = set(methods_a), set(methods_b)
        shared_keys = sorted(keys_a & keys_b)
        only_a = sorted(keys_a - keys_b)
        only_b = sorted(keys_b - keys_a)

        # Pair unmatched methods inside the same family (e.g. apeglm <-> MLE,
        # limma-voom <-> limma-trend) and flag them incompatible instead of
        # silently comparing different estimator/methods.
        paired_a, paired_b = set(), set()
        for family in sorted({methods_a[k]["family"] for k in only_a}
                             | {methods_b[k]["family"] for k in only_b}):
            la = [k for k in only_a if methods_a[k]["family"] == family]
            lb = [k for k in only_b if methods_b[k]["family"] == family]
            for ka, kb in zip(la, lb):
                rec = _unmatched_pair_record(slug, info_a, info_b, ka, kb,
                                             methods_a[ka], methods_b[kb])
                comparisons.append(rec)
                paired_a.add(ka)
                paired_b.add(kb)

        for key in shared_keys:
            rec, rows = _compare_shared_method(side_a, side_b, slug, info_a, info_b, key, thresholds)
            comparisons.append(rec)
            gene_rows.extend(rows)

        for key in only_a:
            if key in paired_a:
                continue
            rec = _empty_record(slug, key, None, info_a, info_b, methods_a[key], None)
            rec["comparison_id"] = f"{slug}::{key}::only_a"
            rec["status"] = "only_in_a"
            rec["compatible"] = None
            rec["detail"] = (
                f"method {key} is present only in run A (table {methods_a[key]['rel_path']}); "
                "no counterpart method in run B"
            )
            rec["table_a"] = methods_a[key]["rel_path"]
            comparisons.append(rec)

        for key in only_b:
            if key in paired_b:
                continue
            rec = _empty_record(slug, None, key, info_a, info_b, None, methods_b[key])
            rec["comparison_id"] = f"{slug}::{key}::only_b"
            rec["status"] = "only_in_b"
            rec["compatible"] = None
            rec["detail"] = (
                f"method {key} is present only in run B (table {methods_b[key]['rel_path']}); "
                "no counterpart method in run A"
            )
            rec["table_b"] = methods_b[key]["rel_path"]
            comparisons.append(rec)

        if not shared_keys and (only_a or only_b) and not (paired_a or paired_b):
            # No matching methods at all: explicit model-level incompatibility.
            reasons = []
            details = []
            org_a, org_b = _scalar(ma.get("organism")), _scalar(mb.get("organism"))
            if org_a is None or org_b is None:
                if org_a != org_b:
                    reasons.append("organism_metadata_incomplete")
                    details.append(f"organism metadata incomplete: {org_a!r} vs {org_b!r}")
            elif org_a != org_b:
                reasons.append("organism_changed")
                details.append(f"organism changed: {org_a!r} -> {org_b!r}")
            eff_a, eff_b = _scalar(ma.get("effect_description")), _scalar(mb.get("effect_description"))
            if eff_a is None or eff_b is None:
                if eff_a != eff_b:
                    reasons.append("effect_description_missing")
                    details.append(f"effect_description missing: {eff_a!r} vs {eff_b!r}")
            elif eff_a != eff_b:
                reasons.append("effect_description_changed")
                details.append(f"effect_description changed: {eff_a!r} -> {eff_b!r}")
            reasons.append("no_matching_methods")
            details.append(f"no shared DE method keys (A: {sorted(keys_a)}, B: {sorted(keys_b)})")
            rec = _model_record(slug, info_a, info_b, "incompatible",
                                reasons=reasons, compatible=False,
                                detail="; ".join(details))
            comparisons.append(rec)
        model_comps = comparisons[before_count:]
        if any(c["status"] == "compared" for c in model_comps):
            model_state = "compared"
        elif any(c["status"] == "incompatible" for c in model_comps):
            model_state = "incompatible"
        elif any(c["status"] in ("unavailable", "error") for c in model_comps):
            model_state = "unavailable"
        elif any(c["status"] in ("only_in_a", "only_in_b") for c in model_comps):
            model_state = "only_in_one_side"
        elif not (keys_a or keys_b):
            model_state = "no_methods"
        else:
            model_state = "no_comparisons"
        model_status.append({"model_slug": slug, "status": model_state})

    # Sort comparisons deterministically: model slug, then comparison id.
    comparisons.sort(key=lambda c: (c["model_slug"], c["comparison_id"]))
    incompatibilities = [
        {
            "comparison_id": c["comparison_id"],
            "model_slug": c["model_slug"],
            "method_key_a": c["method_key_a"],
            "method_key_b": c["method_key_b"],
            "reasons": list(c["incompatibility_reasons"]),
            "detail": c["detail"],
        }
        for c in comparisons if c["status"] == "incompatible"
    ]
    unavailable = [
        {
            "comparison_id": c["comparison_id"],
            "model_slug": c["model_slug"],
            "method_key_a": c["method_key_a"],
            "method_key_b": c["method_key_b"],
            "status": c["status"],
            "reasons": list(c["unavailable_reasons"]),
            "detail": c["detail"],
        }
        for c in comparisons if c["status"] in ("unavailable", "error")
    ]
    only_in = [
        {"comparison_id": c["comparison_id"], "model_slug": c["model_slug"],
         "status": c["status"], "method_key_a": c["method_key_a"],
         "method_key_b": c["method_key_b"], "detail": c["detail"]}
        for c in comparisons if c["status"] in ("only_in_a", "only_in_b")
    ]
    comparisons_with_stats = [c for c in comparisons if c["status"] == "compared"]
    effects_changed = bool(
        design["models_only_a"] or design["models_only_b"]
        or any(c["status"] != "compared" for c in comparisons)
        or any(not c["tables"]["estimate_changes"]["estimates_identical"]
               for c in comparisons_with_stats)
    )
    return {
        "changed": effects_changed,
        "comparisons": comparisons,
        "model_status": model_status,
        "incompatible_comparisons": incompatibilities,
        "unavailable_comparisons": unavailable,
        "only_in_one_side_comparisons": only_in,
        "legacy_not_compared": legacy_not_compared,
        "gene_rows": gene_rows,
        "counts": {
            "total": len(comparisons),
            "compared": len(comparisons_with_stats),
            "incompatible": len(incompatibilities),
            "unavailable_or_error": len(unavailable),
            "only_in_one_side": len(only_in),
        },
    }


# ---------------------------------------------------------------------------
# Software, resources, config, timings, warnings, artifacts
# ---------------------------------------------------------------------------
def compare_config(side_a: dict, side_b: dict) -> dict:
    ma, mb = side_a["manifest"], side_b["manifest"]
    cfg_a = ma.get("resolved_config") if isinstance(ma.get("resolved_config"), dict) else {}
    cfg_b = mb.get("resolved_config") if isinstance(mb.get("resolved_config"), dict) else {}
    diff = deep_diff(cfg_a, cfg_b, "resolved_config")
    sha_a = sha256_text(canonical_json(cfg_a))
    sha_b = sha256_text(canonical_json(cfg_b))
    declared_a = ma.get("resolved_config_sha256")
    declared_b = mb.get("resolved_config_sha256")

    def diff_sources(sa, sb):
        def key_of(entry):
            return str(entry.get("path")) if isinstance(entry, dict) else canonical_json(entry)
        map_a = {key_of(e): e for e in (sa or []) if isinstance(e, dict)}
        map_b = {key_of(e): e for e in (sb or []) if isinstance(e, dict)}
        added = [copy.deepcopy(map_b[k]) for k in sorted(set(map_b) - set(map_a))]
        removed = [copy.deepcopy(map_a[k]) for k in sorted(set(map_a) - set(map_b))]
        changed = []
        for key in sorted(set(map_a) & set(map_b)):
            d = deep_diff(map_a[key], map_b[key], f"config_sources[{key}]")
            if d:
                changed.append({"path": key, "a": map_a[key], "b": map_b[key], "diff": d})
        return {"changed": bool(added or removed or changed),
                "added": added, "removed": removed, "changed_entries": changed}

    sources = diff_sources(ma.get("config_sources"), mb.get("config_sources"))
    integrity_issues = []
    for label, declared, computed in (("a", declared_a, sha_a), ("b", declared_b, sha_b)):
        if declared is not None and not _json_equal(declared, computed):
            integrity_issues.append(
                f"run {label.upper()}: resolved_config_sha256 ({declared}) does not match "
                f"SHA-256 of resolved_config content ({computed})"
            )
    return {
        "changed": bool(
            diff or sources["changed"] or not _json_equal(declared_a, declared_b)
        ),
        "resolved_config_sha256": {
            "a": declared_a, "b": declared_b,
            "equal": _json_equal(declared_a, declared_b),
        },
        "resolved_config_content_sha256": {
            "a": sha_a, "b": sha_b, "equal": sha_a == sha_b,
            "declared_matches_a": (None if declared_a is None else _json_equal(declared_a, sha_a)),
            "declared_matches_b": (None if declared_b is None else _json_equal(declared_b, sha_b)),
        },
        "resolved_config_diff": diff,
        "config_sources": sources,
        "consistency_issues": integrity_issues,
    }


def compare_software(side_a: dict, side_b: dict) -> dict:
    ma, mb = side_a["manifest"], side_b["manifest"]

    def git_view(m):
        g = m.get("git") if isinstance(m.get("git"), dict) else {}
        keys = ["available", "status", "sha", "branch", "dirty", "dirty_file_count",
                "is_worktree", "reason"]
        return {k: copy.deepcopy(g.get(k)) for k in keys if k in g}

    git_a, git_b = git_view(ma), git_view(mb)
    git_diff = deep_diff(git_a, git_b, "git")

    def env_views(m):
        env = m.get("environment") if isinstance(m.get("environment"), dict) else {}
        lock = env.get("lock") if isinstance(env.get("lock"), dict) else {}
        content = lock.get("content")
        lock_view = {
            "path": lock.get("path"), "available": lock.get("available"),
            "status": lock.get("status"), "reason": lock.get("reason"),
            "sha256": lock.get("sha256"), "size": lock.get("size"),
            "dependencies": copy.deepcopy(lock.get("dependencies")),
            # archived_snapshot embeds the run_id; it is run-specific provenance,
            # not part of the environment content compared here.
            "content_sha256": (sha256_text(content) if isinstance(content, str) else None),
        }
        runtime = env.get("runtime") if isinstance(env.get("runtime"), dict) else {}
        py = runtime.get("python") if isinstance(runtime.get("python"), dict) else {}
        r = runtime.get("r") if isinstance(runtime.get("r"), dict) else {}
        runtime_view = {
            "python": {k: copy.deepcopy(py.get(k)) for k in (
                "version", "status", "implementation", "platform", "reason") if k in py},
            "r": {k: copy.deepcopy(r.get(k)) for k in ("version", "status", "reason") if k in r},
        }
        pv = m.get("package_versions") if isinstance(m.get("package_versions"), dict) else {}

        def unwrap_package_map(value):
            if not isinstance(value, dict):
                return {}
            if isinstance(value.get("packages"), dict):
                return value["packages"]
            return value

        py_pkgs = pv.get("python") if isinstance(pv.get("python"), dict) else runtime.get("python_packages")
        r_pkgs = pv.get("r") if isinstance(pv.get("r"), dict) else runtime.get("r_packages")
        def norm_pkg_map(value):
            if not isinstance(value, dict):
                return {}
            out = {}
            for name in sorted(value, key=str):
                entry = value[name]
                if isinstance(entry, dict):
                    out[str(name)] = {k: copy.deepcopy(entry[k]) for k in sorted(entry) if k in (
                        "version", "status", "reason", "available", "error")}
                else:
                    out[str(name)] = copy.deepcopy(entry)
            return out
        packages = {
            "python": norm_pkg_map(unwrap_package_map(py_pkgs)),
            "r": norm_pkg_map(unwrap_package_map(r_pkgs)),
        }
        return lock_view, runtime_view, packages, content

    lock_a, rt_a, pkg_a, content_a = env_views(ma)
    lock_b, rt_b, pkg_b, content_b = env_views(mb)
    lock_diff = deep_diff(lock_a, lock_b, "environment.lock")
    rt_diff = deep_diff(rt_a, rt_b, "environment.runtime")
    pkg_view_a = {"python": pkg_a["python"], "r": pkg_a["r"]}
    pkg_view_b = {"python": pkg_b["python"], "r": pkg_b["r"]}
    pkg_diff = deep_diff(pkg_view_a, pkg_view_b, "package_versions")
    content_equal = None
    if isinstance(content_a, str) and isinstance(content_b, str):
        content_equal = content_a == content_b

    def code_view(m):
        sw = m.get("software") if isinstance(m.get("software"), dict) else {}
        files = sw.get("workflow_code") if isinstance(sw.get("workflow_code"), list) else []
        return {
            "sha256": sw.get("workflow_code_sha256"),
            "count": sw.get("workflow_code_count"),
            "manifest_generator": sw.get("manifest_generator"),
            "files": [f for f in files if isinstance(f, dict)],
        }

    code_a, code_b = code_view(ma), code_view(mb)
    def files_diff(fa, fb):
        map_a = {str(f.get("path")): f for f in fa}
        map_b = {str(f.get("path")): f for f in fb}
        added = [copy.deepcopy(map_b[k]) for k in sorted(set(map_b) - set(map_a))]
        removed = [copy.deepcopy(map_a[k]) for k in sorted(set(map_a) - set(map_b))]
        changed = []
        for key in sorted(set(map_a) & set(map_b)):
            if not _json_equal(map_a[key], map_b[key]):
                changed.append({"path": key, "a": copy.deepcopy(map_a[key]), "b": copy.deepcopy(map_b[key])})
        return added, removed, changed

    wf_added, wf_removed, wf_changed = files_diff(code_a["files"], code_b["files"])
    workflow = {
        "changed": bool(
            not _json_equal(code_a["sha256"], code_b["sha256"])
            or not _json_equal(code_a["count"], code_b["count"])
            or wf_added or wf_removed or wf_changed
        ),
        "sha256": {"a": code_a["sha256"], "b": code_b["sha256"],
                   "equal": _json_equal(code_a["sha256"], code_b["sha256"])},
        "count": {"a": code_a["count"], "b": code_b["count"],
                  "equal": _json_equal(code_a["count"], code_b["count"])},
        "files": {"added_in_b": wf_added, "removed_from_a": wf_removed, "changed": wf_changed},
        "manifest_generator": {"a": code_a["manifest_generator"], "b": code_b["manifest_generator"]},
    }

    ann_a = copy.deepcopy(ma.get("annotation_versions"))
    ann_b = copy.deepcopy(mb.get("annotation_versions"))
    ann_diff = deep_diff(ann_a, ann_b, "annotation_versions")

    fp_a, fp_b = ma.get("experiment_fingerprint"), mb.get("experiment_fingerprint")
    comp_a = ma.get("fingerprint_components")
    comp_b = mb.get("fingerprint_components")
    comp_diff = deep_diff(comp_a, comp_b, "fingerprint_components")
    consistency_issues: list[str] = []
    for label, fp, components in (("a", fp_a, comp_a), ("b", fp_b, comp_b)):
        if isinstance(components, dict) and isinstance(fp, str):
            computed = sha256_text(canonical_json(components))
            if computed != fp:
                consistency_issues.append(
                    f"run {label.upper()}: experiment_fingerprint ({fp}) does not match "
                    f"SHA-256 of fingerprint_components ({computed})"
                )
    env_changed = bool(lock_diff or rt_diff or pkg_diff or (content_equal is False))
    return {
        # The experiment fingerprint bundles inputs_sha256 (which embeds
        # configured_path) and software provenance; it is reported below, but
        # semantic change detection uses the explicit section diffs so that
        # machine-specific absolute paths do not create false "changed" status.
        "changed": bool(git_diff or env_changed or workflow["changed"] or ann_diff
                        or consistency_issues),
        "git": {"changed": bool(git_diff), "a": git_a, "b": git_b, "diff": git_diff},
        "environment": {
            "changed": env_changed,
            "lock": {"a": lock_a, "b": lock_b, "diff": lock_diff, "content_equal": content_equal},
            "runtime": {"a": rt_a, "b": rt_b, "diff": rt_diff},
            "packages": {"a": pkg_view_a, "b": pkg_view_b, "diff": pkg_diff},
        },
        "workflow": workflow,
        "annotation_versions": {"changed": bool(ann_diff), "a": ann_a, "b": ann_b, "diff": ann_diff},
        "experiment_fingerprint": {
            "changed": bool(not _json_equal(fp_a, fp_b) or comp_diff),
            "a": fp_a, "b": fp_b, "equal": _json_equal(fp_a, fp_b),
            "components_diff": comp_diff,
            "note": (
                "experiment_fingerprint bundles inputs_sha256 and configured_path; it is reported "
                "for provenance, while semantic change detection uses explicit section diffs"
            ),
        },
        "consistency_issues": consistency_issues,
    }


def _load_plan_snapshot(side: dict) -> dict:
    manifest = side["manifest"]
    ap = manifest.get("analysis_plan") if isinstance(manifest.get("analysis_plan"), dict) else {}
    declared_sha = ap.get("sha256")
    candidates = []
    if ap.get("snapshot_path"):
        candidates.append(("snapshot_path", str(ap["snapshot_path"]).replace("\\", "/")))
    if side.get("run_dir") is not None:
        candidates.append(("run_dir", "analysis_plan.json"))
    rid = manifest.get("run_id")
    if rid:
        candidates.append(("archive", f"{RUNS_DIRNAME}/{rid}/analysis_plan.json"))
    out: dict[str, Any] = {"status": "missing", "path": None, "sha256_matches": None,
                           "reason": None, "plan": None, "resources": None}
    for source, rel in candidates:
        if source == "run_dir":
            path = Path(side["run_dir"]) / rel
            display = str(path)
        else:
            try:
                rel_norm = _safe_rel(rel)
            except CompareError:
                out["reason"] = f"unsafe analysis plan snapshot path: {rel!r}"
                continue
            path = side["results_root"] / rel_norm
            display = rel_norm
        if not path.is_file():
            continue
        out["path"] = display
        try:
            plan = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            out["status"] = "unreadable"
            out["reason"] = f"cannot read analysis plan snapshot {display}: {exc}"
            return out
        if not isinstance(plan, dict):
            out["status"] = "invalid"
            out["reason"] = f"analysis plan snapshot {display} is not a JSON object"
            return out
        computed = sha256_text(canonical_json(plan))
        if isinstance(declared_sha, str) and computed != declared_sha:
            out["status"] = "sha256_mismatch"
            out["sha256_matches"] = False
            out["reason"] = (
                f"analysis plan snapshot SHA-256 ({computed}) does not match manifest "
                f"analysis_plan.sha256 ({declared_sha})"
            )
            return out
        out["status"] = "loaded"
        out["sha256_matches"] = (None if declared_sha is None else True)
        out["plan"] = plan
        out["resources"] = _normalize_plan_resources(plan)
        return out
    out["reason"] = "analysis_plan.json snapshot not found next to archived manifest or results root"
    return out


def _normalize_plan_resources(plan: dict):
    res = copy.deepcopy((plan or {}).get("resources") or {})
    if isinstance(res, dict):
        ann = res.get("annotation")
        if isinstance(ann, dict) and "manifest" in ann:
            manifest_content = ann.pop("manifest")
            ann["manifest_sha256"] = sha256_text(canonical_json(manifest_content))
            ann["manifest_content_note"] = (
                "full annotation manifest content is compared in software.annotation_versions"
            )
    return res


def compare_resources(side_a: dict, side_b: dict) -> dict:
    ma, mb = side_a["manifest"], side_b["manifest"]
    cfg_a = ma.get("resolved_config") if isinstance(ma.get("resolved_config"), dict) else {}
    cfg_b = mb.get("resolved_config") if isinstance(mb.get("resolved_config"), dict) else {}
    cfg_res_a = copy.deepcopy(cfg_a.get("resources"))
    cfg_res_b = copy.deepcopy(cfg_b.get("resources"))
    cfg_res_diff = deep_diff(cfg_res_a, cfg_res_b, "config.resources")
    sys_keys = ("resources", "threads", "max_threads", "mem_mb", "memory", "system")
    sys_a = {k: copy.deepcopy(cfg_a.get(k)) for k in sys_keys if k in cfg_a and k != "resources"}
    sys_b = {k: copy.deepcopy(cfg_b.get(k)) for k in sys_keys if k in cfg_b and k != "resources"}
    sys_diff = deep_diff(sys_a, sys_b, "config.system_parameters")

    plan_a = _load_plan_snapshot(side_a)
    plan_b = _load_plan_snapshot(side_b)
    plan_resources_diff = []
    plan_compare_status = "compared"
    plan_compare_reason = None
    if plan_a["status"] == "loaded" and plan_b["status"] == "loaded":
        plan_resources_diff = deep_diff(plan_a["resources"], plan_b["resources"],
                                        "analysis_plan.resources")
    else:
        plan_compare_status = "unavailable"
        plan_compare_reason = "; ".join(
            x for x in (
                f"A: {plan_a['status']} ({plan_a.get('reason')})" if plan_a["status"] != "loaded" else None,
                f"B: {plan_b['status']} ({plan_b.get('reason')})" if plan_b["status"] != "loaded" else None,
            ) if x
        )

    ann_a = ma.get("annotation_versions") if isinstance(ma.get("annotation_versions"), dict) else {}
    ann_b = mb.get("annotation_versions") if isinstance(mb.get("annotation_versions"), dict) else {}
    wp_diff = deep_diff(ann_a.get("wikipathways"), ann_b.get("wikipathways"), "resources.wikipathways")
    prof_diff = deep_diff(ann_a.get("profile_sources"), ann_b.get("profile_sources"),
                          "resources.profile_sources")

    def snap_view(p):
        return {
            "status": p["status"], "path": p["path"],
            "sha256_matches": p["sha256_matches"], "reason": p["reason"],
        }

    changed = bool(cfg_res_diff or sys_diff or plan_resources_diff or wp_diff or prof_diff)
    return {
        "changed": changed,
        "config_resources": {"a": cfg_res_a, "b": cfg_res_b, "diff": cfg_res_diff},
        "system_parameters": {"a": sys_a, "b": sys_b, "diff": sys_diff},
        "plan_snapshot": {"a": snap_view(plan_a), "b": snap_view(plan_b)},
        "plan_resources": {
            "a": plan_a["resources"] if plan_a["status"] == "loaded" else None,
            "b": plan_b["resources"] if plan_b["status"] == "loaded" else None,
            "diff": plan_resources_diff,
            "comparison_status": plan_compare_status,
            "reason": plan_compare_reason,
        },
        "wikipathways": {"a": ann_a.get("wikipathways"), "b": ann_b.get("wikipathways"), "diff": wp_diff},
        "profile_sources": {"a": ann_a.get("profile_sources"), "b": ann_b.get("profile_sources"),
                            "diff": prof_diff},
    }


def _parse_iso(value):
    if not isinstance(value, str) or not value.strip():
        return None
    text = value.strip()
    if text.endswith("Z"):
        text = text[:-1] + "+00:00"
    try:
        dt = datetime.fromisoformat(text)
    except ValueError:
        return None
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt


def _timing_delta(a, b):
    if _finite(a) and _finite(b):
        delta = float(b) - float(a)
        ratio = (float(b) / float(a)) if float(a) > 0 else None
        if abs(delta) <= 1e-9:
            direction = "equal"
        else:
            direction = "b" if delta < 0 else "a"  # smaller duration = faster
        return {
            "a": float(a), "b": float(b),
            "delta_seconds": round(delta, 6),
            "ratio_b_over_a": (round(ratio, 12) if ratio is not None else None),
            "faster": direction,
        }
    return {
        "a": a, "b": b, "delta_seconds": None,
        "ratio_b_over_a": None, "faster": "unknown",
    }


def compare_timings(side_a: dict, side_b: dict) -> dict:
    ma, mb = side_a["manifest"], side_b["manifest"]
    ta = ma.get("timings") if isinstance(ma.get("timings"), dict) else {}
    tb = mb.get("timings") if isinstance(mb.get("timings"), dict) else {}

    def timestamps_view(manifest, timings):
        started = timings.get("started_at")
        completed = timings.get("completed_at")
        dt_s, dt_c = _parse_iso(started), _parse_iso(completed)
        elapsed = None
        if dt_s is not None and dt_c is not None:
            elapsed = max(0.0, (dt_c - dt_s).total_seconds())
        return {
            "started_at": started, "completed_at": completed,
            "elapsed_seconds": elapsed,
            "manifest_created_at": manifest.get("created_at"),
            "manifest_completed_at": manifest.get("completed_at"),
        }

    ts_a = timestamps_view(ma, ta)
    ts_b = timestamps_view(mb, tb)
    elapsed = _timing_delta(ts_a["elapsed_seconds"], ts_b["elapsed_seconds"])
    mg_a = ta.get("manifest_generation_seconds")
    mg_b = tb.get("manifest_generation_seconds")
    manifest_gen = _timing_delta(mg_a, mg_b)

    sm_a_raw = ta.get("snakemake")
    sm_b_raw = tb.get("snakemake")
    sm_a: dict[str, Any] = sm_a_raw if isinstance(sm_a_raw, dict) else {}
    sm_b: dict[str, Any] = sm_b_raw if isinstance(sm_b_raw, dict) else {}
    rules_a_raw = sm_a.get("rules")
    rules_b_raw = sm_b.get("rules")
    rules_a: dict[str, Any] = rules_a_raw if isinstance(rules_a_raw, dict) else {}
    rules_b: dict[str, Any] = rules_b_raw if isinstance(rules_b_raw, dict) else {}

    def total_rule_seconds(rules):
        if not rules:
            return None
        total = 0.0
        have = False
        for r in rules.values():
            if isinstance(r, dict) and _finite(r.get("total_seconds")):
                total += float(r["total_seconds"])
                have = True
        return round(total, 6) if have else None

    total_a, total_b = total_rule_seconds(rules_a), total_rule_seconds(rules_b)
    totals = _timing_delta(total_a, total_b)
    rules_out: dict[str, Any] = {}
    for rule in sorted(set(rules_a) | set(rules_b)):
        ra = rules_a.get(rule) if isinstance(rules_a.get(rule), dict) else None
        rb = rules_b.get(rule) if isinstance(rules_b.get(rule), dict) else None
        entry = {
            "rule": rule,
            "job_count_a": ra.get("job_count") if ra else None,
            "job_count_b": rb.get("job_count") if rb else None,
            "job_count_delta": (
                (rb.get("job_count", 0) or 0) - (ra.get("job_count", 0) or 0)
                if ra is not None and rb is not None else None
            ),
            "total_seconds_a": ra.get("total_seconds") if ra else None,
            "total_seconds_b": rb.get("total_seconds") if rb else None,
            "max_seconds_a": ra.get("max_seconds") if ra else None,
            "max_seconds_b": rb.get("max_seconds") if rb else None,
        }
        if ra is None:
            entry.update({"delta_seconds": None, "ratio_b_over_a": None,
                          "faster": "unknown", "direction": "new_in_b"})
        elif rb is None:
            entry.update({"delta_seconds": None, "ratio_b_over_a": None,
                          "faster": "unknown", "direction": "removed_from_a"})
        else:
            d = _timing_delta(ra.get("total_seconds"), rb.get("total_seconds"))
            entry.update(d)
            if d["faster"] == "equal":
                entry["direction"] = "unchanged"
            elif d["faster"] == "b":
                entry["direction"] = "faster_in_b"
            elif d["faster"] == "a":
                entry["direction"] = "slower_in_b"
            else:
                entry["direction"] = "unknown"
        rules_out[rule] = entry
    rules_added = sorted(set(rules_b) - set(rules_a))
    rules_removed = sorted(set(rules_a) - set(rules_b))
    rules_different = sorted(
        r for r in set(rules_a) & set(rules_b)
        if rules_out[r].get("direction") not in ("unchanged",)
        or rules_out[r].get("job_count_delta") not in (0, None)
    )
    snakemake_out = {
        "available_a": bool(sm_a.get("available")),
        "available_b": bool(sm_b.get("available")),
        "reason_a": sm_a.get("reason"),
        "reason_b": sm_b.get("reason"),
        "total_seconds": totals,
        "rules": rules_out,
        "rules_added_in_b": rules_added,
        "rules_removed_from_a": rules_removed,
        "rules_changed": rules_different,
    }
    mtime_a = ta.get("artifact_mtime_latest")
    mtime_b = tb.get("artifact_mtime_latest")
    changed = bool(
        ts_a["started_at"] != ts_b["started_at"] or ts_a["completed_at"] != ts_b["completed_at"]
        or (elapsed["delta_seconds"] not in (0, 0.0, None))
        or (manifest_gen["delta_seconds"] not in (0, 0.0, None))
        or rules_added or rules_removed or rules_different
        or (bool(sm_a.get("available")) != bool(sm_b.get("available")))
    )
    return {
        "changed": changed,
        "timestamps": {
            "a": ts_a, "b": ts_b,
            "elapsed": elapsed,
        },
        "manifest_generation": manifest_gen,
        "snakemake": snakemake_out,
        "artifact_mtime_latest": {
            "a": mtime_a, "b": mtime_b, "equal": _json_equal(mtime_a, mtime_b),
        },
        "note": "Timing differences are observational and do not by themselves change identical/changed status.",
    }


def _multiset_diff(list_a: list, list_b: list) -> dict:
    def key_of(item):
        return canonical_json(item)
    count_a = Counter(key_of(x) for x in list_a)
    count_b = Counter(key_of(x) for x in list_b)
    items = {}
    for lst in (list_a, list_b):
        for item in lst:
            k = key_of(item)
            if k not in items:
                items[k] = item
    added, removed = [], []
    for k in sorted(set(count_a) | set(count_b)):
        ca, cb = count_a.get(k, 0), count_b.get(k, 0)
        if cb > ca:
            added.append({"entry": copy.deepcopy(items[k]), "count": cb - ca})
        if ca > cb:
            removed.append({"entry": copy.deepcopy(items[k]), "count": ca - cb})
    return {"added": added, "removed": removed}


def _count_map_diff(map_a, map_b):
    map_a = map_a if isinstance(map_a, dict) else {}
    map_b = map_b if isinstance(map_b, dict) else {}
    out = []
    for key in sorted(set(map_a) | set(map_b), key=str):
        va, vb = map_a.get(key), map_b.get(key)
        if not _json_equal(va, vb):
            out.append({"key": key, "a": va, "b": vb})
    return out


def compare_warnings(side_a: dict, side_b: dict) -> dict:
    ma, mb = side_a["manifest"], side_b["manifest"]
    warnings_diff = _multiset_diff(ma.get("warnings") or [], mb.get("warnings") or [])
    fallbacks_diff = _multiset_diff(ma.get("fallbacks") or [], mb.get("fallbacks") or [])
    by_code = _count_map_diff(ma.get("warnings_by_code"), mb.get("warnings_by_code"))
    skip_diff = deep_diff(ma.get("skip_reasons") or {}, mb.get("skip_reasons") or {},
                          "skip_reasons")
    val_diff = deep_diff(ma.get("validation"), mb.get("validation"), "validation")
    changed = bool(warnings_diff["added"] or warnings_diff["removed"] or fallbacks_diff["added"]
                   or fallbacks_diff["removed"] or by_code or skip_diff or val_diff)
    return {
        "changed": changed,
        "warnings": {
            **warnings_diff,
            "count_a": len(ma.get("warnings") or []),
            "count_b": len(mb.get("warnings") or []),
        },
        "fallbacks": {
            **fallbacks_diff,
            "count_a": len(ma.get("fallbacks") or []),
            "count_b": len(mb.get("fallbacks") or []),
        },
        "warnings_by_code": {
            "a": copy.deepcopy(ma.get("warnings_by_code")),
            "b": copy.deepcopy(mb.get("warnings_by_code")),
            "diff": by_code,
        },
        "skip_reasons": {
            "a": copy.deepcopy(ma.get("skip_reasons")),
            "b": copy.deepcopy(mb.get("skip_reasons")),
            "diff": skip_diff,
        },
        "validation": {
            "a": copy.deepcopy(ma.get("validation")),
            "b": copy.deepcopy(mb.get("validation")),
            "diff": val_diff,
        },
    }


def compare_artifacts(side_a: dict, side_b: dict) -> dict:
    def recorded(m):
        files = ((m.get("artifacts") or {}).get("files") or [])
        return {str(e.get("path")): e for e in files if isinstance(e, dict) and e.get("path")}

    map_a, map_b = recorded(side_a["manifest"]), recorded(side_b["manifest"])
    added, removed, changed = [], [], []
    for path in sorted(set(map_b) - set(map_a)):
        e = map_b[path]
        added.append({"path": path, "size": e.get("size"), "sha256": e.get("sha256")})
    for path in sorted(set(map_a) - set(map_b)):
        e = map_a[path]
        removed.append({"path": path, "size": e.get("size"), "sha256": e.get("sha256")})
    unchanged = 0
    for path in sorted(set(map_a) & set(map_b)):
        ea, eb = map_a[path], map_b[path]
        if _json_equal(ea.get("size"), eb.get("size")) and _json_equal(ea.get("sha256"), eb.get("sha256")):
            unchanged += 1
            continue
        kind = "size_changed" if not _json_equal(ea.get("size"), eb.get("size")) else "content_changed_same_size"
        changed.append({
            "path": path, "change_kind": kind,
            "a": {"size": ea.get("size"), "sha256": ea.get("sha256")},
            "b": {"size": eb.get("size"), "sha256": eb.get("sha256")},
        })

    def on_disk_view(side, recorded_map):
        integrity = side["artifact_integrity"]
        unverified = []
        for path in sorted(side["artifact_status"]):
            st = side["artifact_status"][path]
            if st.get("status") != "unchanged":
                unverified.append({
                    "path": path, "status": st.get("status"),
                    "recorded_size": st.get("recorded_size"),
                    "recorded_sha256": st.get("recorded_sha256"),
                    "actual_size": st.get("actual_size"),
                    "actual_sha256": st.get("actual_sha256"),
                })
        return {
            "ok": bool(integrity.get("ok")),
            "checked": int(integrity.get("checked", 0)),
            "unchanged": int(integrity.get("unchanged", 0)),
            "missing_count": len(integrity.get("missing") or []),
            "size_changed_count": len(integrity.get("size_changed") or []),
            "same_size_modified_count": len(integrity.get("same_size_modified") or []),
            "problems": list(integrity.get("problems") or []),
            "unverified_paths": unverified,
            "results_root": str(side["results_root"]),
        }

    disk_a = on_disk_view(side_a, map_a)
    disk_b = on_disk_view(side_b, map_b)
    recorded_changed = bool(added or removed or changed)
    return {
        "changed": recorded_changed,
        "recorded": {
            "count_a": len(map_a), "count_b": len(map_b),
            "total_size_a": ((side_a["manifest"].get("artifacts") or {}).get("total_size")),
            "total_size_b": ((side_b["manifest"].get("artifacts") or {}).get("total_size")),
            "added_in_b": added,
            "removed_from_a": removed,
            "changed": changed,
            "unchanged_count": unchanged,
        },
        "on_disk": {"a": disk_a, "b": disk_b},
    }


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------
def _resolve_thresholds(side_a: dict, side_b: dict, padj_cli, lfc_cli) -> dict:
    def cfg_values(side):
        cfg = side["manifest"].get("resolved_config") or {}
        dc = cfg.get("de_comparison") if isinstance(cfg.get("de_comparison"), dict) else {}
        out = {"padj_cutoff": None, "lfc_cutoff": None, "notes": []}
        if "padj_cutoff" in dc:
            v = _as_number(dc.get("padj_cutoff"))
            if v is not None and 0 < v <= 1:
                out["padj_cutoff"] = v
            else:
                out["notes"].append(f"invalid de_comparison.padj_cutoff ignored: {dc.get('padj_cutoff')!r}")
        if "lfc_cutoff" in dc:
            v = _as_number(dc.get("lfc_cutoff"))
            if v is not None and v > 0:
                out["lfc_cutoff"] = v
            else:
                out["notes"].append(f"invalid de_comparison.lfc_cutoff ignored: {dc.get('lfc_cutoff')!r}")
        return out

    if padj_cli is not None and (
        not math.isfinite(padj_cli) or not (0 < padj_cli <= 1)
    ):
        raise CompareError("--padj-cutoff must be a finite number in (0, 1]")
    if lfc_cli is not None and (not math.isfinite(lfc_cli) or not (lfc_cli > 0)):
        raise CompareError("--lfc-cutoff must be a finite number > 0")
    ca, cb = cfg_values(side_a), cfg_values(side_b)
    notes = ca["notes"] + cb["notes"]
    result = {
        "min_shared_finite_genes_for_correlation": MIN_CORRELATION_GENES,
        "correlation_methods": ["pearson", "spearman"],
        "significant_definition": "padj < padj_cutoff AND abs(log2FC) >= lfc_cutoff (both finite)",
        "descriptive_threshold_only_definition": (
            "abs(log2FC) >= lfc_cutoff (threshold-only, NOT statistical significance; "
            "descriptive two-sample mode has no p-values)"
        ),
        "config_thresholds": {"a": {"padj_cutoff": ca["padj_cutoff"], "lfc_cutoff": ca["lfc_cutoff"]},
                              "b": {"padj_cutoff": cb["padj_cutoff"], "lfc_cutoff": cb["lfc_cutoff"]}},
    }
    for key, cli_val, default in (
        ("padj_cutoff", padj_cli, DEFAULT_PADJ_CUTOFF),
        ("lfc_cutoff", lfc_cli, DEFAULT_LFC_CUTOFF),
    ):
        if cli_val is not None:
            result[key] = float(cli_val)
            result[f"{key}_source"] = "cli"
        else:
            va, vb = ca[key], cb[key]
            if va is not None and vb is not None and va == vb:
                result[key] = float(va)
                result[f"{key}_source"] = "config_shared"
            elif va is None and vb is None:
                result[key] = float(default)
                result[f"{key}_source"] = "default"
            else:
                result[key] = float(default)
                result[f"{key}_source"] = "default_config_mismatch"
                notes.append(
                    f"de_comparison.{key} differs or is missing between runs "
                    f"(A={va!r}, B={vb!r}); using default {default} — pass "
                    f"--{key.replace('_', '-')} to override explicitly"
                )
    result["notes"] = notes
    return result


def run_comparison(run_a: str, run_b: str, *, results=None, results_a=None,
                   results_b=None, project_root=None, project_root_a=None,
                   project_root_b=None, padj_cutoff=None, lfc_cutoff=None,
                   generated_at=None) -> dict:
    """Build the comparison report and export rows (without writing files)."""
    ra_hint = results_a if results_a is not None else results
    rb_hint = results_b if results_b is not None else results
    pa_hint = project_root_a if project_root_a is not None else project_root
    pb_hint = project_root_b if project_root_b is not None else project_root
    side_a = resolve_run(run_a, results_hint=ra_hint, project_root_hint=pa_hint, label="A")
    side_b = resolve_run(run_b, results_hint=rb_hint, project_root_hint=pb_hint, label="B")
    thresholds = _resolve_thresholds(side_a, side_b, padj_cutoff, lfc_cutoff)

    config = compare_config(side_a, side_b)
    samples = compare_samples(side_a, side_b)
    inputs = compare_inputs(side_a, side_b)
    design = compare_design(side_a, side_b)
    software = compare_software(side_a, side_b)
    resources = compare_resources(side_a, side_b)
    artifacts = compare_artifacts(side_a, side_b)
    warnings = compare_warnings(side_a, side_b)
    timings = compare_timings(side_a, side_b)
    effects = compare_effects(side_a, side_b, design, thresholds)

    consistency_issues: list[str] = []
    consistency_issues.extend(f"config: {x}" for x in config.get("consistency_issues") or [])
    consistency_issues.extend(f"software: {x}" for x in software.get("consistency_issues") or [])
    # declared config sha mismatch is an explicit manifest consistency issue
    for label, matches in (("a", config["resolved_config_content_sha256"]["declared_matches_a"]),
                           ("b", config["resolved_config_content_sha256"]["declared_matches_b"])):
        if matches is False:
            # Already added by compare_config consistency_issues; avoid duplicate.
            pass

    integrity_ok_a = bool(artifacts["on_disk"]["a"]["ok"])
    integrity_ok_b = bool(artifacts["on_disk"]["b"]["ok"])
    semantic_sections = {
        "config": config["changed"],
        "samples": samples["changed"],
        "inputs": inputs.get("has_changes", bool(inputs["changed"])),
        "design": design["changed"],
        "software": software["changed"],
        "resources": resources["changed"],
        "artifacts": artifacts["changed"],
        "warnings": warnings["changed"],
        "effects": effects["changed"],
    }
    semantic_identical = not any(semantic_sections.values())
    blocking_comparisons = len(effects["incompatible_comparisons"]) + len(effects["unavailable_comparisons"])
    blocking_integrity = (not integrity_ok_a) + (not integrity_ok_b)
    blocking_manifest = len(consistency_issues)
    if blocking_comparisons or blocking_integrity or blocking_manifest:
        status = "incompatible"
    elif semantic_identical:
        status = "identical"
    else:
        status = "changed"

    def run_summary(side):
        m = side["manifest"]
        g = m.get("git") if isinstance(m.get("git"), dict) else {}
        return {
            "run_id": m.get("run_id"),
            "status": m.get("status"),
            "mode": m.get("mode"),
            "initial_mode": m.get("initial_mode"),
            "parent_run_id": m.get("parent_run_id"),
            "resume_count": m.get("resume_count"),
            "created_at": m.get("created_at"),
            "completed_at": m.get("completed_at"),
            "experiment_fingerprint": m.get("experiment_fingerprint"),
            "manifest_path": str(side["manifest_path"]),
            "run_dir": str(side["run_dir"]) if side.get("run_dir") else None,
            "results_root": str(side["results_root"]),
            "project_root": str(side["project_root"]) if side.get("project_root") else None,
            "artifact_integrity_ok": bool(side["artifact_integrity"].get("ok")),
            "git_sha": g.get("sha"),
            "git_branch": g.get("branch"),
            "git_dirty": g.get("dirty"),
        }

    report = {
        "schema_version": COMPARE_REPORT_SCHEMA_VERSION,
        "kind": COMPARE_REPORT_KIND,
        "generated_at": generated_at or _now_iso(),
        "status": status,
        "summary": {
            "identical": status == "identical",
            "semantic_identical": semantic_identical,
            "semantic_sections_changed": semantic_sections,
            "timing_changed": bool(timings["changed"]),
            "blocking": {
                "incompatible_comparisons": len(effects["incompatible_comparisons"]),
                "unavailable_comparisons": len(effects["unavailable_comparisons"]),
                "artifact_integrity_problems_a": len(artifacts["on_disk"]["a"]["unverified_paths"]),
                "artifact_integrity_problems_b": len(artifacts["on_disk"]["b"]["unverified_paths"]),
                "manifest_consistency_issues": len(consistency_issues),
                "total": blocking_comparisons + blocking_integrity + blocking_manifest,
            },
            "effect_comparisons": effects["counts"],
            "models_only_in_a": design["models_only_a"],
            "models_only_in_b": design["models_only_b"],
            "gained_significant_total": sum(
                (c["tables"]["significance"]["n_gained_significant"] or 0)
                for c in effects["comparisons"] if c["status"] == "compared"
                and c["tables"]["significance"]["available"]
            ),
            "lost_significant_total": sum(
                (c["tables"]["significance"]["n_lost_significant"] or 0)
                for c in effects["comparisons"] if c["status"] == "compared"
                and c["tables"]["significance"]["available"]
            ),
            "descriptive_threshold_only_gained_total": sum(
                ((c["tables"]["significance"].get("descriptive_threshold_only") or {}).get(
                    "n_gained_above_lfc") or 0)
                for c in effects["comparisons"] if c["status"] == "compared"
                and not c["tables"]["significance"]["available"]
            ),
            "descriptive_threshold_only_lost_total": sum(
                ((c["tables"]["significance"].get("descriptive_threshold_only") or {}).get(
                    "n_lost_above_lfc") or 0)
                for c in effects["comparisons"] if c["status"] == "compared"
                and not c["tables"]["significance"]["available"]
            ),
        },
        "thresholds": thresholds,
        "runs": {"a": run_summary(side_a), "b": run_summary(side_b)},
        "differences": {
            "config": config,
            "samples": samples,
            "inputs": inputs,
            "design": design,
            "software": software,
            "resources": resources,
            "artifacts": artifacts,
            "warnings": warnings,
            "timings": timings,
        },
        "effects": {
            "changed": effects["changed"],
            "counts": effects["counts"],
            "comparisons": effects["comparisons"],
            "model_status": effects["model_status"],
            "incompatible_comparisons": effects["incompatible_comparisons"],
            "unavailable_comparisons": effects["unavailable_comparisons"],
            "only_in_one_side_comparisons": effects["only_in_one_side_comparisons"],
            "legacy_not_compared": effects["legacy_not_compared"],
            "notes": [
                "Matched effects are compared only when model slug, method key, tested effect direction, "
                "design formula/reference levels, organism and units are compatible.",
                "Agreement/correlation between runs is not independent validation.",
                "Legacy de/ manifests are not included in matched-effect comparisons (listed explicitly).",
                "Descriptive two-sample mode has no p-values: significance fields are null and "
                "threshold-only |log2FC| counts are explicitly not statistical significance.",
            ],
        },
        "incompatibilities": effects["incompatible_comparisons"],
        "unavailable_comparisons": effects["unavailable_comparisons"],
        "manifest_consistency_issues": consistency_issues,
        "files": ["compare_report.json", "metadata_diff.tsv", "effect_comparisons.tsv",
                  "effect_gene_changes.tsv", "compare_report.html", "compare_manifest.json"],
        "limitations": [
            "Archived runs under results/runs/<run_id>/ store provenance snapshots, not result tables; "
            "tables are read from the results root of each run and only used when listed in the run "
            "manifest artifacts and still matching their recorded size and SHA-256.",
            "Timings are observational and excluded from identical/changed status.",
            "Legacy de/ results are detected and listed but not compared.",
            "Descriptive two-sample log2FC-only mode has no p-values; no significance is inferred.",
            "Correlations/overlap between runs are not independent validation.",
            "HTML report tables/lists are capped for browser usability (limits recorded in "
            "compare_manifest.json and shown in the HTML); full details remain in "
            "compare_report.json and TSV exports.",
        ],
        "limits": {
            "html_diff_table_max_rows": DEFAULT_HTML_MAX_ROWS,
            "html_gene_list_max_rows": DEFAULT_HTML_GENE_LIST_ROWS,
            "html_problem_rows": DEFAULT_HTML_PROBLEM_ROWS,
            "effect_gene_rows_total": len(effects["gene_rows"]),
            "effect_gene_rows_limit": None,
            "report_json": "full",
            "tsv_export": "streamed_rows",
        },
    }
    metadata_rows = _build_metadata_rows(report)
    effect_rows = _build_effect_rows(report)
    gene_rows = effects["gene_rows"]
    return {
        "report": report,
        "metadata_rows": metadata_rows,
        "effect_rows": effect_rows,
        "gene_rows": gene_rows,
    }


def compare_runs(*args, **kwargs) -> dict:
    """Convenience wrapper returning only the JSON report dict."""
    return run_comparison(*args, **kwargs)["report"]


if __name__ == "__main__":
    sys.exit(main())
