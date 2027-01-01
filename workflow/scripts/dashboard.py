"""Offline interactive results dashboard generator (issue #18).

Reads ONLY active manifests declared by the analysis plan and the TSV/JSON
files declared inside those manifests (never directory scans), and writes:

  * results/dashboard/dashboard.html       self-contained HTML (inline CSS/JS/data,
                                           no network/CDN/external resources,
                                           works from file://, static fallback)
  * results/dashboard/dashboard_data.json  machine-readable compact dataset
  * results/dashboard/dashboard.manifest.json  files/file_sizes/status/issues

The generator is pure Python (stdlib) and deterministic for a fixed timestamp
(``created``).  Missing/skipped/NA values are preserved explicitly (never
zero-filled); descriptive two-sample models are never mixed with inferential
models.
"""
from __future__ import annotations

import argparse
import base64
import csv  # noqa: F401  (kept for readers; table parsing is line-based)
import gzip
import heapq
import html
import json
import math
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from rtrans_core.io import (  # noqa: E402
    atomic_write_text as _atomic_write_text_core,
    read_json_result as _read_json_core,
)
from rtrans_core.paths import default_project_root, safe_relative_path  # noqa: E402
from i18n import (  # noqa: E402
    DEFAULT_LOCALE,
    R as _R,
    catalog_relpath,
    catalog_version,
    format_datetime,
    format_int,
    locale_context,
    locale_metadata,
    localize_placeholders,
    normalize_locale,
    resolve_locale,
)
from report_redaction import RedactionContext  # noqa: E402
from de_method_registry import dashboard_method_specs  # noqa: E402
from large_dataset import (  # noqa: E402
    downsample_items,
    effective_cap,
    large_dataset_manifest_block,
    make_record,
    resolve_state_for_reporting,
    state_is_active,
    state_is_configured,
)

DASHBOARD_SCHEMA_VERSION = 1
DASHBOARD_DIRNAME = "dashboard"
DASHBOARD_HTML_NAME = "dashboard.html"
DASHBOARD_DATA_NAME = "dashboard_data.json"
DASHBOARD_MANIFEST_NAME = "dashboard.manifest.json"
DASHBOARD_TEMPLATE_NAME = "dashboard_template.html"

DEFAULT_DASHBOARD_OPTIONS = {
    "padj_threshold": 0.05,
    "lfc_threshold": 1.0,
    "max_volcano_points": 1500,
    "max_heatmap_genes": 40,
    "max_geneset_heatmap_rows": 40,
    "max_table_rows": 3000,
}

_NA_TOKENS = {"", "NA", "NAN", "NULL", "NONE"}
_NUM_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
_DRIVE_RE = re.compile(r"^[A-Za-z]:")

# Canonical DE method metadata from de_method_registry.json (issue #75).
_METHOD_SPECS = tuple(dashboard_method_specs())
_METHOD_ORDER = [m["key"] for m in _METHOD_SPECS]
_METHOD_BY_KEY = {m["key"]: m for m in _METHOD_SPECS}
_METHOD_BY_FILE = {m["file"]: m for m in _METHOD_SPECS}
_DESEQ2_METHODS = [k for k in _METHOD_ORDER if _METHOD_BY_KEY[k]["family"] == "deseq2"]
_DESCRIPTIVE_KEY = next(
    (k for k in _METHOD_ORDER if not _METHOD_BY_KEY[k]["inferential"]),
    "two_sample_log2fc_only",
)

def _global_table_groups():
    return {
        "models": f"{_R('seg.s008')}",
        "de": f"{_R('seg.s418')}",
        "genesets": f"{_R('seg.s010')}",
        "de_comparison": f"{_R('seg.s419')}",
        "enrichplot": "Enrichplot",
        "qc": "QC",
        "cross_model": f"{_R('seg.s420')}",
        "annotation_coverage": f"{_R('seg.s421')}",
        "wgcna": "WGCNA",
    }


# ---------------------------------------------------------------------------
# Options / basic helpers
# ---------------------------------------------------------------------------
def normalize_dashboard_options(raw=None):
    """Validate/fill dashboard options; raises ValueError on invalid input."""
    opts = dict(DEFAULT_DASHBOARD_OPTIONS)
    if raw is None:
        return opts
    if not isinstance(raw, dict):
        raise ValueError("`dashboard` options must be a mapping")
    allowed = set(DEFAULT_DASHBOARD_OPTIONS) | {"locale"}
    for key in raw:
        if key not in allowed:
            raise ValueError(f"unknown `dashboard` configuration key: {key!r}")
    for key, val in raw.items():
        if key == "locale":
            normalize_locale(val)
            continue
        if key in ("padj_threshold", "lfc_threshold"):
            if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
                raise ValueError(f"`dashboard.{key}` must be a finite number")
            val = float(val)
            if key == "padj_threshold":
                if not (0 < val <= 1):
                    raise ValueError("`dashboard.padj_threshold` must be > 0 and <= 1")
            else:
                if val < 0:
                    raise ValueError("`dashboard.lfc_threshold` must be >= 0")
            opts[key] = val
        else:
            if isinstance(val, bool) or not isinstance(val, int):
                raise ValueError(f"`dashboard.{key}` must be an integer")
            lower = {
                "max_volcano_points": 10,
                "max_heatmap_genes": 2,
                "max_geneset_heatmap_rows": 1,
                "max_table_rows": 10,
            }[key]
            if val < lower:
                raise ValueError(f"`dashboard.{key}` must be >= {lower}")
            opts[key] = int(val)
    return opts


def _default_root(root=None):
    return default_project_root(root, __file__)


def _as_text(value, limit=None):
    """Return a scalar string from JSON-ish values (R auto_unbox lists)."""
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        if isinstance(value, float) and not math.isfinite(value):
            return None
        return str(value)
    if isinstance(value, (list, tuple)):
        if not value:
            return None
        return _as_text(value[0], limit=limit)
    if isinstance(value, dict):
        return None
    s = str(value)
    if limit and len(s) > limit:
        s = s[:limit] + "..."
    return s


def _as_bool(value, default=None):
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        low = value.strip().lower()
        if low in ("true", "1", "yes"):
            return True
        if low in ("false", "0", "no"):
            return False
    return default


def _as_int(value, default=None):
    if isinstance(value, bool) or value is None:
        return default
    if isinstance(value, int):
        return value
    if isinstance(value, float) and math.isfinite(value) and value == int(value):
        return int(value)
    if isinstance(value, str):
        s = value.strip()
        if re.match(r"^[+-]?\d+$", s):
            try:
                return int(s)
            except ValueError:
                return default
    return default


def _as_str_list(value, limit=None):
    if value is None:
        return []
    if isinstance(value, str):
        items = [value]
    elif isinstance(value, (list, tuple)):
        items = []
        for x in value:
            if isinstance(x, str):
                items.append(x)
            elif x is not None and not isinstance(x, (dict, list, tuple)):
                items.append(str(x))
    else:
        items = [str(value)]
    items = [x for x in items if x is not None and str(x) != ""]
    if limit:
        items = items[:limit]
    return items


def _json_safe(value, depth=0):
    """Copy JSON-ish value, dropping non-finite numbers and deep structures."""
    if depth > 6:
        return None
    if value is None or isinstance(value, (str, bool)):
        return value
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, (list, tuple)):
        return [_json_safe(v, depth + 1) for v in value[:500]]
    if isinstance(value, dict):
        out = {}
        for k, v in list(value.items())[:200]:
            out[str(k)] = _json_safe(v, depth + 1)
        return out
    return str(value)


def _safe_rel(name):
    """Validate a manifest-declared relative path (no traversal/absolute)."""
    if name is None:
        return None
    try:
        return safe_relative_path(name, allow_none=True, reject_dot_parts=True)
    except ValueError:
        return None


def _manifest_file_list(manifest):
    """Declared file names from a manifest (`files`) as safe relative paths."""
    raw = manifest.get("files") if isinstance(manifest, dict) else None
    if isinstance(raw, dict):
        raw_items = list(raw.keys())
    elif isinstance(raw, list):
        raw_items = raw
    elif isinstance(raw, str):
        raw_items = [raw]
    else:
        raw_items = []
    out = []
    seen = set()
    for item in raw_items:
        safe = _safe_rel(item)
        if safe and safe not in seen:
            seen.add(safe)
            out.append(safe)
    return out


def _declared_size_problem(manifest, base_dir, rel):
    if not isinstance(manifest, dict):
        return None
    sizes = manifest.get("file_sizes")
    if not isinstance(sizes, dict):
        return None
    key = rel if rel in sizes else None
    if key is None:
        return None
    try:
        expected = int(float(sizes[key]))
        actual = (Path(base_dir) / rel).stat().st_size
    except Exception:
        return None
    if actual != expected:
        return (
            f"declared file size mismatch for {rel} "
            f"(actual {actual} != manifest {expected})"
        )
    return None


def _read_json(path):
    return _read_json_core(path)


def _atomic_write_text(path, text):
    return _atomic_write_text_core(path, text)


def _atomic_write_json_stream(path, payload):
    """Write JSON atomically without building one giant string in memory."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(payload, fh, ensure_ascii=False, separators=(",", ":"),
                      allow_nan=False)
            fh.write("\n")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return path


def _dashboard_truncation_summary(payload):
    """Compact, explicit record of every cap/truncation applied to the payload."""
    caps = dict(payload.get("data_caps") or {})
    tables = []
    for tid, table in sorted((payload.get("tables") or {}).items()):
        if not isinstance(table, dict) or not table.get("truncated"):
            continue
        total = int(table.get("total_rows") or 0)
        shown = int(table.get("shown_rows") or 0)
        tables.append({
            "table_id": tid,
            "label": table.get("label"),
            "group": table.get("group"),
            "total_rows": total,
            "shown_rows": shown,
            "omitted_rows": max(0, total - shown),
            "selection": table.get("selection"),
            "cap": caps.get("max_table_rows"),
        })
    volcano = []
    heatmaps = []
    for model in payload.get("models") or []:
        if not isinstance(model, dict):
            continue
        slug = model.get("slug")
        hm = model.get("heatmap") if isinstance(model.get("heatmap"), dict) else None
        if hm and hm.get("truncated"):
            total = int(hm.get("total_genes_union") or 0)
            shown = int(hm.get("shown_genes_union") or 0)
            heatmaps.append({
                "scope": "model",
                "model": slug,
                "total_rows": total,
                "shown_rows": shown,
                "omitted_rows": max(0, total - shown),
                "cap": hm.get("max_genes_per_method"),
                "strategy": hm.get("strategy"),
            })
        for method in model.get("methods") or []:
            if not isinstance(method, dict):
                continue
            volc = method.get("volcano") if isinstance(method.get("volcano"), dict) else None
            if not volc:
                continue
            if volc.get("truncated") or volc.get("table_truncated"):
                total = int(volc.get("total_points") or 0)
                shown = int(volc.get("shown_points") or 0)
                volcano.append({
                    "model": slug,
                    "method": method.get("key"),
                    "total_points": total,
                    "shown_points": shown,
                    "omitted_points": (max(0, total - shown) if volc.get("truncated") else 0),
                    "cap": caps.get("max_volcano_points"),
                    "strategy": volc.get("strategy"),
                    "table_truncated": bool(volc.get("table_truncated")),
                    "stats_scope": volc.get("stats_scope"),
                })
    cross = payload.get("cross_model") if isinstance(payload.get("cross_model"), dict) else {}
    for hm_id, hm in sorted((cross.get("heatmaps") or {}).items()):
        if not isinstance(hm, dict) or not hm.get("truncated"):
            continue
        total = int(hm.get("total_rows") or 0)
        shown = int(hm.get("shown_rows") or 0)
        heatmaps.append({
            "scope": "cross_model",
            "id": hm_id,
            "total_rows": total,
            "shown_rows": shown,
            "omitted_rows": max(0, total - shown),
            "cap": None,
            "strategy": hm.get("strategy"),
        })
    return {
        "caps": caps,
        "tables": tables,
        "volcano": volcano,
        "heatmaps": heatmaps,
        "n_truncated_tables": len(tables),
        "n_truncated_volcano": len(volcano),
        "n_truncated_heatmaps": len(heatmaps),
        "any_truncated": bool(tables or volcano or heatmaps),
    }


def _large_dataset_records_from_truncation(trunc, state):
    """Convert dashboard truncation entries into explicit policy records."""
    records = []
    caps = state.get("caps") if isinstance(state, dict) else {}
    for tbl in (trunc or {}).get("tables") or []:
        records.append(
            make_record(
                artifact=f"dashboard.tables:{tbl.get('table_id')}",
                action="truncate",
                reason_code="large_dataset_max_table_rows",
                reason=(
                    f"embedded dashboard table capped at "
                    f"{tbl.get('cap')} of {tbl.get('total_rows')} rows "
                    f"(selection={tbl.get('selection')})"
                ),
                cap=tbl.get("cap"),
                original=tbl.get("total_rows"),
                shown=tbl.get("shown_rows"),
                omitted=tbl.get("omitted_rows"),
                policy="dashboard.tables",
                extra={
                    "table_id": tbl.get("table_id"),
                    "label": tbl.get("label"),
                    "group": tbl.get("group"),
                    "selection": tbl.get("selection"),
                    "full_data_note": "full source TSV remains in results/",
                },
            )
        )
    for volc in (trunc or {}).get("volcano") or []:
        records.append(
            make_record(
                artifact=(
                    f"dashboard.volcano:{volc.get('model')}:{volc.get('method')}"
                ),
                action="truncate",
                reason_code="large_dataset_max_volcano_points",
                reason=(
                    f"volcano display points capped at {volc.get('cap')} of "
                    f"{volc.get('total_points')} points "
                    f"(strategy={volc.get('strategy')})"
                ),
                cap=volc.get("cap"),
                original=volc.get("total_points"),
                shown=volc.get("shown_points"),
                omitted=volc.get("omitted_points"),
                policy="dashboard.volcano",
                extra={
                    "model": volc.get("model"),
                    "method": volc.get("method"),
                    "strategy": volc.get("strategy"),
                    "table_truncated": volc.get("table_truncated"),
                },
            )
        )
    for hm in (trunc or {}).get("heatmaps") or []:
        scope = hm.get("scope") or "model"
        ident = hm.get("model") or hm.get("id") or "unknown"
        cap = hm.get("cap")
        if cap is None:
            cap = caps.get("max_heatmap_genes")
        records.append(
            make_record(
                artifact=f"dashboard.heatmap:{scope}:{ident}",
                action="truncate",
                reason_code="large_dataset_max_heatmap_genes",
                reason=(
                    f"heatmap genes capped at {cap} of "
                    f"{hm.get('total_rows')} rows (strategy={hm.get('strategy')})"
                ),
                cap=cap,
                original=hm.get("total_rows"),
                shown=hm.get("shown_rows"),
                omitted=hm.get("omitted_rows"),
                policy="dashboard.heatmap",
                extra={
                    "scope": scope,
                    "id": ident,
                    "strategy": hm.get("strategy"),
                },
            )
        )
    return records


def _manifest_issue_code(prefix, status):
    short = str(status or "error")
    if short.endswith("_manifest"):
        short = short[: -len("_manifest")]
    return f"{prefix}_manifest_{short}"


def _normalize_cell(token):
    if token is None:
        return None
    s = str(token)
    if s.strip().upper() in _NA_TOKENS:
        return None
    return s


def _parse_float(value):
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        f = float(value)
        return f if math.isfinite(f) else None
    s = str(value).strip()
    if s.upper() in ("NA", "NAN", "NULL", "NONE", ""):
        return None
    if not _NUM_RE.match(s):
        return None
    try:
        f = float(s)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


# ---------------------------------------------------------------------------
# Table readers
# ---------------------------------------------------------------------------
def _empty_table(table_id, label, group, rel=None, status="missing", detail=None):
    return {
        "id": table_id,
        "label": label,
        "group": group,
        "path": rel,
        "status": status,
        "status_detail": detail,
        "columns": [],
        "rows": [],
        "total_rows": 0,
        "shown_rows": 0,
        "truncated": False,
        "selection": None,
        "ragged_rows": 0,
    }


def read_table(path, rel, table_id, label, group, max_rows, gene_observer=None):
    """Read one TSV table with explicit cap metadata; never crashes.

    ``gene_observer`` (optional callable ``(gene_id, symbol)``) receives the
    gene identifier of *every* data row, including rows beyond ``max_rows``.
    This powers the dashboard's global gene search over complete DE tables
    without embedding all rows of those tables.
    """
    path = Path(path)
    if not path.exists() or path.is_dir():
        return _empty_table(table_id, label, group, rel, "missing",
                            "declared table file is missing on disk")
    try:
        header = None
        rows = []
        total = 0
        ragged = 0
        gene_idx = None
        symbol_idx = None
        with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
            for line in fh:
                raw = line.rstrip("\r\n")
                if header is None:
                    if raw == "":
                        continue
                    header = [str(h).strip() for h in raw.split("\t")]
                    if gene_observer is not None:
                        colmap = {name: i for i, name in enumerate(header)}
                        gene_idx = _pick_column(
                            colmap, ("gene_id", "gene", "Gene", "id")
                        )
                        if gene_idx is None and header:
                            # Mirror _prepare_de_volcano's first-column fallback.
                            gene_idx = 0
                        symbol_idx = _pick_column(
                            colmap, ("symbol", "gene_symbol", "SYMBOL")
                        )
                    continue
                if raw == "":
                    continue
                total += 1
                if gene_idx is not None:
                    gfields = raw.split("\t")
                    if gene_idx < len(gfields):
                        gid = _normalize_cell(gfields[gene_idx])
                        gid = gid.strip() if isinstance(gid, str) else gid
                        if gid:
                            sym = None
                            if symbol_idx is not None and symbol_idx < len(gfields):
                                sym = _normalize_cell(gfields[symbol_idx])
                                sym = sym.strip() if isinstance(sym, str) else sym
                            gene_observer(gid, sym or None)
                if len(rows) < max_rows:
                    fields = raw.split("\t")
                    if len(fields) != len(header):
                        ragged += 1
                    vals = []
                    for i in range(len(header)):
                        vals.append(_normalize_cell(fields[i]) if i < len(fields) else None)
                    rows.append(vals)
                else:
                    # Count remaining non-empty rows without storing them.
                    pass
        if header is None:
            return _empty_table(table_id, label, group, rel, "empty",
                                "file is empty (no header)")
    except Exception as exc:
        return _empty_table(table_id, label, group, rel, "unreadable",
                            f"cannot read TSV: {exc}")

    # Note: `total` already includes rows beyond the stored cap because the
    # reader keeps iterating (without parsing/storing) to count all rows.
    status = "empty" if total == 0 else "ok"
    detail = "header only (0 data rows)" if total == 0 else None
    if ragged:
        if detail:
            detail += f"; {ragged} ragged row(s)"
        else:
            detail = f"{ragged} ragged row(s)"
    return {
        "id": table_id,
        "label": label,
        "group": group,
        "path": rel,
        "status": status,
        "status_detail": detail,
        "columns": header,
        "rows": rows,
        "total_rows": total,
        "shown_rows": len(rows),
        "truncated": total > len(rows),
        "selection": "first_rows_in_file_order" if total > len(rows) else "all_rows",
        "ragged_rows": ragged,
    }


def _table_columns_map(table):
    return {name: i for i, name in enumerate(table.get("columns") or [])}


def _pick_column(colmap, candidates):
    for name in candidates:
        if name in colmap:
            return colmap[name]
    return None


def _cell_at(row, idx):
    if idx is None or idx < 0 or idx >= len(row):
        return None
    return row[idx]


# ---------------------------------------------------------------------------
# Data builders
# ---------------------------------------------------------------------------
class DashboardBuilder:
    def __init__(self, root, results_abs, plan, options, created=None,
                 large_dataset_state=None):
        self.root = Path(root)
        self.results_abs = Path(results_abs)
        self.plan = plan or {}
        self.options = options
        self.large_dataset_state = large_dataset_state or {}
        self.large_dataset_downsample_records = []
        self.created = created or datetime.now(timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"
        )
        self.issues = []
        self.tables = {}
        self.table_groups = []
        self._group_ids = {}
        self.inputs_read = []
        self.models = []
        self.section_statuses = {}
        self.gene_index = {}
        self.gene_tables_read = 0

    def _observe_gene(self, slug):
        def observe(gid, symbol):
            rec = self.gene_index.get(gid)
            if rec is None:
                self.gene_index[gid] = {
                    "symbol": symbol,
                    "models": {slug},
                }
            else:
                rec["models"].add(slug)
                if not rec.get("symbol") and symbol:
                    rec["symbol"] = symbol
        return observe

    # ---- issue / table registry ------------------------------------------
    def add_issue(self, code, severity, target, message):
        self.issues.append({
            "code": str(code),
            "severity": str(severity),
            "target": str(target or ""),
            "message": str(message),
        })

    def register_table(self, table, group):
        tid = table["id"]
        self.tables[tid] = table
        if group not in self._group_ids:
            self._group_ids[group] = []
            self.table_groups.append({
                "id": group,
                "label": _global_table_groups().get(group, group),
                "tables": self._group_ids[group],
            })
        if tid not in self._group_ids[group]:
            self._group_ids[group].append(tid)
        return table

    def _read_declared_tsv(self, manifest, base_dir, rel, table_id, label, group,
                           gene_observer=None, max_rows=None):
        """Read a manifest-declared TSV after size-integrity check."""
        path = Path(base_dir) / rel
        size_problem = _declared_size_problem(manifest, base_dir, rel)
        if size_problem:
            self.add_issue("manifest_size_mismatch", "error", table_id.replace(".", ":"),
                           size_problem)
            table = _empty_table(table_id, label, group, rel, "size_mismatch",
                                 size_problem)
            table["columns"] = []
            return self.register_table(table, group)
        row_cap = self.options["max_table_rows"] if max_rows is None else int(max_rows)
        row_cap = max(1, min(int(self.options["max_table_rows"]), row_cap))
        table = read_table(
            path, rel, table_id, label, group, row_cap,
            gene_observer=gene_observer,
        )
        if gene_observer is not None and table.get("status") in ("ok", "empty"):
            self.gene_tables_read += 1
        self.register_table(table, group)
        return table

    # ---- manifest readers -------------------------------------------------
    def _load_manifest(self, rel, expected_steps, target):
        rel_safe = _safe_rel(rel)
        if rel_safe is None:
            self.add_issue("unsafe_manifest_path", "error", target,
                           f"unsafe manifest path {rel!r}")
            return None, None, "invalid_path", f"unsafe manifest path {rel!r}"
        path = self.results_abs / rel_safe
        if not path.exists() or path.is_dir():
            return None, rel_safe, "missing_manifest", "declared manifest is missing on disk"
        obj, err = _read_json(path)
        if err is not None:
            return None, rel_safe, "invalid_manifest", f"cannot parse manifest: {err}"
        if not isinstance(obj, dict):
            return None, rel_safe, "invalid_manifest", "manifest is not a JSON object"
        step = _as_text(obj.get("step"))
        if step is not None:
            allowed = (expected_steps,) if isinstance(expected_steps, str) else tuple(expected_steps)
            if step not in allowed:
                return (None, rel_safe, "invalid_manifest",
                        f"manifest step is {step!r}, expected {list(allowed)}")
        self.inputs_read.append(rel_safe)
        return obj, rel_safe, "ok", None

    def _manifest_dir(self, rel):
        p = self.results_abs / rel
        return p.parent

    # ---- DE method tables / volcano --------------------------------------
    def _build_methods(self, manifest, modern_rel, model):
        slug = model["slug"]
        manifest_dir = self._manifest_dir(modern_rel)
        declared_files = _manifest_file_list(manifest)
        declared_set = set(declared_files)
        features = [f.lower() for f in _as_str_list(manifest.get("features"))]
        manifest_method = _as_text(manifest.get("method")) or ""
        two_sample_mode = manifest_method == _DESCRIPTIVE_KEY
        deseq2_files = {_METHOD_BY_KEY[k]["file"] for k in _DESEQ2_METHODS}
        deseq2_declared_any = bool(deseq2_files & declared_set)
        methods = []

        for spec in _METHOD_SPECS:
            key = spec["key"]
            file_name = spec["file"]
            inferential = bool(spec["inferential"])
            declared = file_name in declared_set
            requested = key in features or (two_sample_mode and key == _DESCRIPTIVE_KEY)
            # DESeq2 outputs are represented by whichever of apeglm/mle exists.
            if key in _DESEQ2_METHODS and "deseq2" in features:
                requested = True
            table_id = f"models.{slug}.de.{key}"
            entry = {
                "key": key,
                "label": spec["label"],
                "family": spec["family"],
                "inferential": inferential,
                "file": None,
                "declared": declared,
                "status": "not_run",
                "status_detail": None,
                "table_id": None,
                "volcano": {
                    "available": False,
                    "reason": None,
                    "points": [],
                    "total_points": 0,
                    "shown_points": 0,
                    "truncated": False,
                    "strategy": "deterministic_even_stride_over_loaded_rows",
                    "table_truncated": False,
                    "stats_scope": "loaded_rows",
                    "missing_lfc": 0,
                    "missing_padj": 0,
                    "counts_at_configured_thresholds": {},
                    "thresholds": {
                        "padj": self.options["padj_threshold"],
                        "lfc": self.options["lfc_threshold"],
                    },
                },
            }

            mode_mismatch = (
                (two_sample_mode and inferential)
                or (not two_sample_mode and key == _DESCRIPTIVE_KEY
                    and manifest_method in ("deseq2/limma", "inferential"))
            )
            if mode_mismatch:
                entry["status"] = "not_applicable"
                entry["status_detail"] = (
                    "descriptive two-sample model: inferential DE method not applicable"
                    if inferential else
                    "inferential model: two-sample log2FC-only mode not applicable"
                )
                methods.append(entry)
                continue

            if declared:
                rel = f"{modern_rel.rsplit('/', 1)[0]}/{file_name}"
                entry["file"] = rel
                table = self._read_declared_tsv(
                    manifest, manifest_dir, file_name, table_id,
                    f"{slug} · {spec['label']}", "de",
                    gene_observer=self._observe_gene(slug),
                )
                entry["table_id"] = table_id
                if table["status"] not in ("ok", "empty"):
                    entry["status"] = table["status"]
                    entry["status_detail"] = table["status_detail"]
                    self.add_issue(
                        f"de_table_{table['status']}", "error",
                        f"{slug}:{key}",
                        f"{rel}: {table['status_detail']}",
                    )
                else:
                    schema, volc_info = self._prepare_de_volcano(
                        table, spec, slug, key
                    )
                    entry["volcano"] = volc_info["volcano"]
                    if schema:
                        entry["status"] = "schema_error"
                        entry["status_detail"] = schema
                        self.add_issue(
                            "de_table_schema", "error", f"{slug}:{key}",
                            f"{rel}: {schema}",
                        )
                    else:
                        entry["status"] = "ok" if table["status"] == "ok" else "empty"
                        entry["status_detail"] = table["status_detail"]
                        if table["status"] == "empty":
                            entry["volcano"]["available"] = False
                            entry["volcano"]["reason"] = "DE table has no data rows"
                        if volc_info.get("issues"):
                            for msg in volc_info["issues"]:
                                self.add_issue("de_table_warning", "warning",
                                               f"{slug}:{key}", msg)
                methods.append(entry)
                continue

            if requested:
                if key in _DESEQ2_METHODS and deseq2_declared_any and not declared:
                    siblings = [k for k in _DESEQ2_METHODS if k != key]
                    other = _METHOD_BY_KEY[siblings[0]]["file"] if siblings else "de_deseq2.tsv"
                    entry["status"] = "not_produced"
                    entry["status_detail"] = (
                        f"{file_name} is not declared; DESeq2 output is supplied by "
                        f"{other} in the active manifest"
                    )
                else:
                    entry["status"] = "not_declared"
                    entry["status_detail"] = (
                        f"requested DE output {file_name} is not declared in the "
                        "active modern_de.manifest.json"
                    )
                    self.add_issue("de_table_not_declared", "warning", f"{slug}:{key}",
                                   entry["status_detail"])
            else:
                entry["status"] = "not_run"
                entry["status_detail"] = "method was not requested in model features"
            methods.append(entry)

        return methods

    def _prepare_de_volcano(self, table, spec, slug, key):
        """Derive compact volcano metadata from a loaded DE table."""
        colmap = _table_columns_map(table)
        gene_idx = _pick_column(colmap, ("gene_id", "gene", "Gene", "id"))
        if gene_idx is None and table["columns"]:
            gene_idx = 0
        lfc_idx = _pick_column(colmap, spec["lfc_candidates"])
        padj_idx = _pick_column(colmap, (spec["padj_col"],)) if spec["padj_col"] else None
        stat_idx = _pick_column(colmap, spec["stat_candidates"])
        sym_idx = _pick_column(colmap, ("symbol", "gene_symbol", "SYMBOL"))
        issues = []
        if gene_idx is None:
            return "no gene identifier column found", {"volcano": {
                "available": False, "reason": "no gene identifier column",
                "points": [], "total_points": 0, "shown_points": 0,
                "truncated": False, "strategy": "deterministic_even_stride_over_loaded_rows",
                "table_truncated": bool(table["truncated"]),
                "stats_scope": "loaded_rows", "missing_lfc": 0, "missing_padj": 0,
                "counts_at_configured_thresholds": {},
                "thresholds": {"padj": self.options["padj_threshold"],
                               "lfc": self.options["lfc_threshold"]},
            }, "issues": issues}
        if lfc_idx is None:
            return (f"required log2FC column missing (expected one of "
                    f"{list(spec['lfc_candidates'])})"), {"volcano": {
                        "available": False,
                        "reason": "log2FC column missing",
                        "points": [], "total_points": 0, "shown_points": 0,
                        "truncated": False,
                        "strategy": "deterministic_even_stride_over_loaded_rows",
                        "table_truncated": bool(table["truncated"]),
                        "stats_scope": "loaded_rows", "missing_lfc": 0,
                        "missing_padj": 0, "counts_at_configured_thresholds": {},
                        "thresholds": {"padj": self.options["padj_threshold"],
                                       "lfc": self.options["lfc_threshold"]},
                    }, "issues": issues}

        points = []
        missing_lfc = 0
        missing_padj = 0
        up = down = nsig = 0
        n_finite_lfc = 0
        n_abs_lfc = 0
        padj_thr = float(self.options["padj_threshold"])
        lfc_thr = float(self.options["lfc_threshold"])
        for row in table["rows"]:
            gene = _as_text(_cell_at(row, gene_idx)) if gene_idx is not None else None
            if gene is None:
                gene = ""
            sym = _as_text(_cell_at(row, sym_idx)) if sym_idx is not None else None
            lfc = _parse_float(_cell_at(row, lfc_idx))
            if spec["inferential"]:
                padj = _parse_float(_cell_at(row, padj_idx)) if padj_idx is not None else None
                stat = _parse_float(_cell_at(row, stat_idx)) if stat_idx is not None else None
            else:
                # Descriptive two-sample model: never fabricate p-values/padj.
                padj = None
                stat = None
            if lfc is None:
                missing_lfc += 1
            else:
                n_finite_lfc += 1
            if spec["inferential"] and padj is None:
                missing_padj += 1
            if lfc is not None:
                if abs(lfc) >= lfc_thr:
                    n_abs_lfc += 1
                if spec["inferential"] and padj is not None:
                    if padj <= padj_thr and abs(lfc) >= lfc_thr:
                        if lfc >= 0:
                            up += 1
                        else:
                            down += 1
                    else:
                        nsig += 1
                if spec["inferential"]:
                    points.append([gene, sym, lfc, padj, stat])
                else:
                    points.append([gene, sym, lfc, None, None])

        if spec["inferential"] and padj_idx is None:
            # Padj column absent: table schema problem for inferential methods.
            return ("required padj column missing for inferential method",
                    {"volcano": {
                        "available": False,
                        "reason": "padj column missing",
                        "points": [], "total_points": 0, "shown_points": 0,
                        "truncated": False,
                        "strategy": "deterministic_even_stride_over_loaded_rows",
                        "table_truncated": bool(table["truncated"]),
                        "stats_scope": "loaded_rows", "missing_lfc": missing_lfc,
                        "missing_padj": missing_padj,
                        "counts_at_configured_thresholds": {},
                        "thresholds": {"padj": padj_thr, "lfc": lfc_thr},
                    }, "issues": issues})

        capped, is_truncated = _cap_points(
            points, int(self.options["max_volcano_points"])
        )
        n_plot_points = sum(
            1 for p in points
            if isinstance(p[2], (int, float)) and math.isfinite(p[2])
            and isinstance(p[3], (int, float)) and math.isfinite(p[3])
        ) if spec["inferential"] else 0
        if not spec["inferential"]:
            reason = (
                "descriptive two-sample log2FC-only: no p-values "
                "(padj is NA/not applicable); volcano plot is not applicable"
            )
            available = False
        else:
            reason = None
            available = n_plot_points > 0
            if not available:
                reason = "no points with finite padj and log2FC (padj=NA not plotted)"
        limits = {"padj": padj_thr, "lfc": lfc_thr}
        if spec["inferential"]:
            counts = {
                "pvalues_available": True,
                "up": up, "down": down, "not_significant": nsig,
                "n_finite_lfc": n_finite_lfc,
                "n_abs_lfc_ge_threshold": n_abs_lfc,
                "missing_lfc": missing_lfc, "missing_padj": missing_padj,
                "scope": "loaded_rows" if table["truncated"] else "all_rows",
            }
        else:
            counts = {
                "pvalues_available": False,
                "up": None, "down": None, "not_significant": None,
                "n_finite_lfc": n_finite_lfc,
                "n_abs_lfc_ge_threshold": n_abs_lfc,
                "missing_lfc": missing_lfc, "missing_padj": None,
                "scope": "loaded_rows" if table["truncated"] else "all_rows",
            }
        if table["truncated"]:
            issues.append(
                f"table embedded first {table['shown_rows']} of {table['total_rows']} "
                "rows (file order); volcano/counts are computed over loaded rows"
            )
        return None, {"volcano": {
            "available": available,
            "reason": reason,
            "points": capped,
            "total_points": len(points),
            "shown_points": len(capped),
            "truncated": bool(is_truncated),
            "strategy": "deterministic_even_stride_over_loaded_rows",
            "table_truncated": bool(table["truncated"]),
            "stats_scope": "loaded_rows" if table["truncated"] else "all_rows",
            "missing_lfc": missing_lfc,
            "missing_padj": missing_padj,
            "counts_at_configured_thresholds": counts,
            "thresholds": limits,
        }, "issues": issues}

    # ---- genesets ---------------------------------------------------------
    def _build_genesets(self, manifest, modern_rel, slug):
        manifest_dir = self._manifest_dir(modern_rel)
        declared_files = _manifest_file_list(manifest)
        collections = manifest.get("collections")
        if not isinstance(collections, list):
            collections = []
        collection_status = {}
        for item in collections:
            if not isinstance(item, dict):
                continue
            analysis = _as_text(item.get("analysis")) or ""
            collection = _as_text(item.get("collection")) or ""
            if analysis and collection:
                collection_status[(analysis, collection)] = {
                    "status": _as_text(item.get("status")) or "",
                    "n_sets": _as_int(item.get("n_sets")),
                    "n_genes": _as_int(item.get("n_genes")),
                    "source": _as_text(item.get("source")),
                }
        entries = []
        seen = set()
        # Declared gene-set tables.
        for rel in declared_files:
            base = rel.rsplit("/", 1)[-1]
            m = re.match(r"^(fgsea|gsva|ssgsea)_(.+)\.tsv$", base)
            if not m:
                continue
            kind, collection_raw = m.group(1), m.group(2)
            collection = collection_raw.replace("_", " ")
            key = f"{kind}_{collection_raw}"
            tid = f"models.{slug}.genesets.{key}"
            label = f"{slug} · {kind} {collection}"
            # Gene-set matrices are genes x samples wide tables; embedding
            # thousands of rows for every model would balloon the dashboard.
            # Keep a bounded preview (same scale as the gene-set heatmap cap);
            # the full matrix remains in the declared source TSV.
            geneset_rows = max(
                10, int(self.options.get("max_geneset_heatmap_rows", 40))
            )
            table = self._read_declared_tsv(
                manifest, manifest_dir, rel, tid, label, "genesets",
                max_rows=geneset_rows,
            )
            status_info = collection_status.get((kind, collection_raw)) or \
                collection_status.get((kind, collection)) or {}
            status = table["status"]
            detail = table["status_detail"]
            if status in ("missing", "unreadable", "size_mismatch"):
                self.add_issue(f"geneset_table_{status}", "error",
                               f"{slug}:{key}", f"{rel}: {detail}")
            entries.append({
                "key": key,
                "kind": kind,
                "collection": collection,
                "collection_raw": collection_raw,
                "label": label,
                "file": f"{modern_rel.rsplit('/', 1)[0]}/{rel}",
                "declared": True,
                "status": status if status == "ok" else (status or "empty"),
                "status_detail": detail,
                "manifest_status": status_info.get("status"),
                "n_sets": status_info.get("n_sets"),
                "n_genes": status_info.get("n_genes"),
                "table_id": tid if table.get("columns") else None,
            })
            seen.add((kind, collection_raw))
        # Collections reported by the manifest as skipped/empty (no table).
        for (analysis, collection_raw), info in sorted(collection_status.items()):
            if (analysis, collection_raw) in seen:
                continue
            if info.get("status", "").lower().startswith("ok"):
                continue
            key = f"{analysis}_{collection_raw}"
            collection = collection_raw.replace("_", " ")
            entries.append({
                "key": key,
                "kind": analysis,
                "collection": collection,
                "collection_raw": collection_raw,
                "label": f"{slug} · {analysis} {collection}",
                "file": None,
                "declared": False,
                "status": "skipped",
                "status_detail": info.get("status") or "skipped",
                "manifest_status": info.get("status"),
                "n_sets": info.get("n_sets"),
                "n_genes": info.get("n_genes"),
                "table_id": None,
            })
        return entries

    # ---- per-model heatmap ------------------------------------------------
    def _build_heatmap(self, manifest, modern_rel, slug, methods, sample_meta):
        manifest_dir = self._manifest_dir(modern_rel)
        declared_files = _manifest_file_list(manifest)
        max_genes = int(self.options["max_heatmap_genes"])
        method_genes = {}
        annotations = {}
        union = []

        for entry in methods:
            key = entry["key"]
            table = self.tables.get(entry.get("table_id")) if entry.get("table_id") else None
            if not table or table.get("status") not in ("ok", "empty") or not table.get("rows"):
                method_genes[key] = []
                continue
            spec = _METHOD_BY_KEY[key]
            colmap = _table_columns_map(table)
            gene_idx = _pick_column(colmap, ("gene_id", "gene", "Gene", "id"))
            if gene_idx is None:
                gene_idx = 0
            lfc_idx = _pick_column(colmap, spec["lfc_candidates"])
            padj_idx = _pick_column(colmap, (spec["padj_col"],)) if spec["padj_col"] else None
            sym_idx = _pick_column(colmap, ("symbol", "gene_symbol", "SYMBOL"))
            ranked = []
            for row in table["rows"]:
                gene = _as_text(_cell_at(row, gene_idx))
                if not gene:
                    continue
                sym = _as_text(_cell_at(row, sym_idx)) if sym_idx is not None else None
                lfc = _parse_float(_cell_at(row, lfc_idx)) if lfc_idx is not None else None
                padj = _parse_float(_cell_at(row, padj_idx)) if padj_idx is not None else None
                if spec["inferential"]:
                    sort_key = (
                        1 if padj is None else 0,
                        padj if padj is not None else 1.0,
                        -abs(lfc) if lfc is not None else 0.0,
                        gene,
                    )
                else:
                    sort_key = (
                        1 if lfc is None else 0,
                        -abs(lfc) if lfc is not None else 0.0,
                        gene,
                    )
                ranked.append((sort_key, gene, sym, lfc, padj))
            ranked.sort(key=lambda x: x[0])
            ordered = []
            seen_gene = set()
            for _sk, gene, sym, lfc, padj in ranked:
                if gene in seen_gene:
                    continue
                seen_gene.add(gene)
                ordered.append(gene)
                ann = annotations.setdefault(gene, {
                    "symbol": sym,
                    "methods": {},
                })
                if sym and not ann.get("symbol"):
                    ann["symbol"] = sym
                ann["methods"][key] = {"log2fc": lfc, "padj": padj}
                if gene not in union:
                    union.append(gene)
                if len(ordered) >= max_genes:
                    break
            method_genes[key] = ordered

        union_cap = max_genes * max(1, len([m for m in methods if m.get("status") == "ok"]))
        truncated_union = len(union) > union_cap
        union_kept = union[:union_cap]
        if truncated_union:
            # Drop annotations for genes not kept so data stays compact.
            annotations = {g: annotations[g] for g in union_kept if g in annotations}

        heatmap = {
            "available": False,
            "reason": None,
            "samples": [],
            "gene_values": {},
            "gene_annotations": annotations,
            "method_genes": method_genes,
            "value_transform": "log2(CPM + 1)",
            "value_source": "cpm_matrix.tsv",
            "max_genes_per_method": max_genes,
            "total_genes_union": len(union),
            "shown_genes_union": len(union_kept),
            "truncated": bool(truncated_union),
            "strategy": (
                "top genes per method by padj/abs(log2FC); union across "
                "available methods; values from declared cpm_matrix.tsv "
                "(log2(CPM+1)); missing genes stay null"
            ),
            "missing_cpm_genes": [],
        }
        cpm_rel = "cpm_matrix.tsv"
        if cpm_rel not in declared_files:
            heatmap["reason"] = (
                "cpm_matrix.tsv is not declared in the active modern_de.manifest.json"
            )
            return heatmap
        cpm_path = manifest_dir / cpm_rel
        if not cpm_path.exists() or cpm_path.is_dir():
            heatmap["reason"] = "declared cpm_matrix.tsv is missing on disk"
            self.add_issue("cpm_matrix_missing", "warning", slug,
                           heatmap["reason"])
            return heatmap
        size_problem = _declared_size_problem(manifest, manifest_dir, cpm_rel)
        if size_problem:
            heatmap["reason"] = size_problem
            self.add_issue("manifest_size_mismatch", "error", slug, size_problem)
            return heatmap
        try:
            header = None
            values = {}
            needed = set(union_kept)
            with open(cpm_path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
                for line in fh:
                    raw = line.rstrip("\r\n")
                    if header is None:
                        if raw == "":
                            continue
                        parts = raw.split("\t")
                        header = [str(h).strip() for h in parts]
                        continue
                    if raw == "" or not needed:
                        continue
                    parts = raw.split("\t")
                    gene = _normalize_cell(parts[0]) if parts else None
                    if gene not in needed:
                        continue
                    sample_vals = []
                    for i in range(1, len(header)):
                        v = _parse_float(parts[i]) if i < len(parts) else None
                        if v is None or v < 0:
                            sample_vals.append(None)
                        else:
                            sample_vals.append(round(math.log2(v + 1.0), 5))
                    values[gene] = sample_vals
                    if len(values) >= len(needed):
                        break
        except Exception as exc:
            heatmap["reason"] = f"cannot read cpm_matrix.tsv: {exc}"
            self.add_issue("cpm_matrix_unreadable", "warning", slug,
                           heatmap["reason"])
            return heatmap
        if not header or len(header) < 2:
            heatmap["reason"] = "cpm_matrix.tsv has no sample columns"
            return heatmap
        samples = header[1:]
        if state_is_active(self.large_dataset_state):
            cap = effective_cap(self.large_dataset_state, "max_display_samples")
            if cap is not None and len(samples) > cap:
                sampled = downsample_items(
                    samples,
                    cap,
                    self.large_dataset_state.get("seed", 0),
                    namespace=f"dashboard:heatmap:{slug}",
                    artifact=f"dashboard.heatmap:{slug}",
                    reason_code="large_dataset_max_display_samples",
                    policy="dashboard.heatmap",
                    extra={"model": slug},
                )
                if sampled.get("record"):
                    self.large_dataset_downsample_records.append(sampled["record"])
                    keep = sampled["indices"]
                    values = {
                        gene: [vals[i] if i < len(vals) else None for i in keep]
                        for gene, vals in values.items()
                    }
                    heatmap["samples_total"] = len(samples)
                    heatmap["samples_shown"] = len(sampled["items"])
                    heatmap["samples_downsampled"] = True
                    heatmap["downsample_seed"] = int(
                        self.large_dataset_state.get("seed", 0)
                    )
                    heatmap["downsample_reason_code"] = (
                        "large_dataset_max_display_samples"
                    )
                    samples = sampled["items"]
        missing = [g for g in union_kept if g not in values]
        heatmap["samples"] = samples
        heatmap["gene_values"] = values
        heatmap["missing_cpm_genes"] = missing
        heatmap["available"] = bool(samples and union_kept and values)
        if not union_kept:
            heatmap["reason"] = "no genes available from DE tables for heatmap"
        elif not values:
            heatmap["reason"] = "none of the selected genes were found in cpm_matrix.tsv"
        if missing:
            self.add_issue(
                "heatmap_missing_cpm_genes", "warning", slug,
                f"{len(missing)} selected gene(s) are absent from cpm_matrix.tsv "
                f"(cells remain NA): {', '.join(missing[:5])}",
            )
        heatmap["sample_annotations"] = {
            s: (sample_meta.get("rows", {}).get(s) if sample_meta else None)
            for s in samples
        } if sample_meta else {}
        return heatmap

    # ---- per-model de_comparison / enrichplot ----------------------------
    def _build_de_comparison(self, model_manifests, slug):
        rel = model_manifests.get("de_comparison")
        if not rel:
            detail = self._step_skip_detail("de_comparison") or \
                "de_comparison is not enabled for this configuration"
            return {
                "declared": False, "path": None, "status": "not_run",
                "status_detail": detail, "manifest_status": None,
                "summary": {}, "issues": [], "tables": [],
            }
        manifest, rel_safe, status, detail = self._load_manifest(
            rel, ("de_comparison",), f"{slug}:de_comparison"
        )
        section = {
            "declared": True,
            "path": rel_safe,
            "status": status,
            "status_detail": detail,
            "manifest_status": None,
            "summary": {},
            "issues": [],
            "tables": [],
        }
        if manifest is None:
            section["issues"].append(detail)
            self.add_issue(_manifest_issue_code("de_comparison", status), "error",
                           f"{slug}:de_comparison", f"{rel_safe}: {detail}")
            return section
        section["manifest_status"] = _as_text(manifest.get("status"))
        summary = {
            "status": _as_text(manifest.get("status")),
            "status_code": _as_text(manifest.get("status_code")),
            "status_reason": _as_text(manifest.get("status_reason")),
            "comparison_performed": _as_bool(manifest.get("comparison_performed")),
            "effect_description": _as_text(manifest.get("effect_description")),
            "usable_methods": _as_str_list(manifest.get("usable_methods")),
            "missing_methods": _as_str_list(manifest.get("missing_methods")),
            "n_methods_candidates": _as_int(manifest.get("n_methods_candidates")),
            "n_methods_usable": _as_int(manifest.get("n_methods_usable")),
            "thresholds": _json_safe(manifest.get("thresholds")),
            "direction_check": _json_safe(manifest.get("direction_check")),
            "upset_plot_status": _as_text(manifest.get("upset_plot_status")),
        }
        section["summary"] = summary
        declared = _manifest_file_list(manifest)
        base_dir = self._manifest_dir(rel_safe)
        for frel in declared:
            if not frel.lower().endswith(".tsv"):
                continue
            stem = re.sub(r"[^A-Za-z0-9_]+", "_", frel.rsplit("/", 1)[-1][:-4])
            tid = f"models.{slug}.de_comparison.{stem}"
            self._read_declared_tsv(
                manifest, base_dir, frel, tid,
                f"{slug} · de_comparison · {frel.rsplit('/', 1)[-1]}",
                "de_comparison",
            )
            section["tables"].append(tid)
        if summary.get("status_code") not in (None, "ok"):
            self.add_issue(
                "de_comparison_status", "warning", f"{slug}:de_comparison",
                f"de_comparison status: {summary.get('status') or summary.get('status_code')}",
            )
        return section

    def _build_enrichplot(self, model_manifests, slug):
        rel = model_manifests.get("enrichplot")
        if not rel:
            detail = self._step_skip_detail("enrichplot_viz") or \
                "enrichplot_viz is not enabled for this configuration"
            return {
                "declared": False, "path": None, "status": "not_run",
                "status_detail": detail, "manifest_status": None,
                "summary": {}, "issues": [], "tables": [],
            }
        manifest, rel_safe, status, detail = self._load_manifest(
            rel, ("enrichplot_viz",), f"{slug}:enrichplot"
        )
        section = {
            "declared": True, "path": rel_safe, "status": status,
            "status_detail": detail, "manifest_status": None,
            "summary": {}, "issues": [], "tables": [],
        }
        if manifest is None:
            section["issues"].append(detail)
            self.add_issue(_manifest_issue_code("enrichplot", status), "error",
                           f"{slug}:enrichplot", f"{rel_safe}: {detail}")
            return section
        section["manifest_status"] = _as_text(manifest.get("status"))
        section["summary"] = {
            "status": _as_text(manifest.get("status")),
            "gsea_status": _as_text(manifest.get("gsea_status")),
            "de_source_rel": _as_text(manifest.get("de_source_rel")),
            "de_method_key": _as_text(manifest.get("de_method_key")),
            "de_method": _as_text(manifest.get("de_method")),
            "de_selection_rule": _as_text(manifest.get("de_selection_rule")),
            "n_significant_strict": _as_int(manifest.get("n_significant_strict")),
            "n_ora_input": _as_int(manifest.get("n_ora_input")),
            "padj_cutoff": _as_text(manifest.get("padj_cutoff")),
            "lfc_cutoff": _as_text(manifest.get("lfc_cutoff")),
            "ora": _json_safe(manifest.get("ora")),
        }
        declared = _manifest_file_list(manifest)
        base_dir = self._manifest_dir(rel_safe)
        for frel in declared:
            if not frel.lower().endswith(".tsv"):
                continue
            stem = re.sub(r"[^A-Za-z0-9_]+", "_", frel.rsplit("/", 1)[-1][:-4])
            tid = f"models.{slug}.enrichplot.{stem}"
            self._read_declared_tsv(
                manifest, base_dir, frel, tid,
                f"{slug} · enrichplot · {frel.rsplit('/', 1)[-1]}",
                "enrichplot",
            )
            section["tables"].append(tid)
        return section

    # ---- model orchestration ---------------------------------------------
    def _step_skip_detail(self, step_id):
        reason = (self.plan.get("skip_reasons") or {}).get(step_id)
        if isinstance(reason, dict):
            return reason.get("detail") or reason.get("code")
        step = (self.plan.get("steps") or {}).get(step_id)
        if isinstance(step, dict) and step.get("skip_reason"):
            sr = step["skip_reason"]
            if isinstance(sr, dict):
                return sr.get("detail") or sr.get("code")
        return None

    def build_model(self, model, model_manifests, sample_meta):
        slug = model["slug"]
        name = model.get("name") or slug
        modern_rel = model_manifests.get("modern")
        entry = {
            "slug": slug,
            "name": name,
            "status": "not_run",
            "status_detail": None,
            "manifest_declared": bool(modern_rel),
            "manifest_path": modern_rel,
            "manifest_status": None,
            "model_class": "not_run",
            "method": None,
            "method_key": None,
            "method_label": None,
            "design_formula": None,
            "coefficient": None,
            "contrast": None,
            "effect_description": None,
            "n_samples_used": None,
            "n_genes_input": None,
            "n_genes_tested": None,
            "features": [],
            "gene_sets": [],
            "deseq2_shrinkage": None,
            "counts_cache_status": None,
            "counts_validation": None,
            "methods": [],
            "primary_method_key": None,
            "genesets": [],
            "heatmap": {
                "available": False,
                "reason": "modern_de manifest not available",
                "samples": [],
                "gene_values": {},
                "gene_annotations": {},
                "method_genes": {},
                "value_transform": "log2(CPM + 1)",
                "value_source": "cpm_matrix.tsv",
                "max_genes_per_method": int(self.options["max_heatmap_genes"]),
                "total_genes_union": 0,
                "shown_genes_union": 0,
                "truncated": False,
                "strategy": None,
                "missing_cpm_genes": [],
            },
            "de_comparison": None,
            "enrichplot": None,
            "issues": [],
            "links": {
                "model_report": f"../models/{slug}/report/model_report.html",
                "de_comparison_html": f"../models/{slug}/de_comparison/de_comparison.html",
                "modern_manifest": (
                    f"../{modern_rel}" if modern_rel else None
                ),
            },
        }
        if not modern_rel:
            detail = self._step_skip_detail("modern_de") or \
                "modern_de is not enabled for this configuration"
            entry["status"] = "not_run"
            entry["status_detail"] = detail
            entry["model_class"] = "not_run"
            entry["de_comparison"] = self._build_de_comparison({}, slug)
            entry["enrichplot"] = self._build_enrichplot({}, slug)
            self.models.append(entry)
            return entry

        manifest, rel_safe, status, detail = self._load_manifest(
            modern_rel, ("modern_de",), slug
        )
        if manifest is None:
            entry["status"] = status
            entry["status_detail"] = detail
            entry["model_class"] = "unavailable"
            entry["issues"].append(detail)
            self.add_issue(_manifest_issue_code("modern", status), "error", slug,
                           f"{rel_safe}: {detail}")
            entry["de_comparison"] = self._build_de_comparison(model_manifests, slug)
            entry["enrichplot"] = self._build_enrichplot(model_manifests, slug)
            self.models.append(entry)
            return entry

        # Basic manifest identity checks (stale manifests are not trusted).
        m_slug = _as_text(manifest.get("slug"))
        m_model = _as_text(manifest.get("model"))
        mismatch = []
        if m_slug is not None and m_slug != slug:
            mismatch.append(f"manifest slug {m_slug!r} != configured slug {slug!r}")
        if m_model is not None and m_model != name:
            mismatch.append(f"manifest model {m_model!r} != configured model {name!r}")
        if mismatch:
            msg = "; ".join(mismatch)
            entry["status"] = "manifest_mismatch"
            entry["status_detail"] = msg
            entry["model_class"] = "unavailable"
            entry["issues"].append(msg)
            self.add_issue("modern_manifest_mismatch", "error", slug, msg)
            entry["de_comparison"] = self._build_de_comparison(model_manifests, slug)
            entry["enrichplot"] = self._build_enrichplot(model_manifests, slug)
            self.models.append(entry)
            return entry

        manifest_status_text = _as_text(manifest.get("status"))
        entry["manifest_status"] = manifest_status_text
        method_field = _as_text(manifest.get("method")) or ""
        features = _as_str_list(manifest.get("features"))
        samples_used = _as_str_list(manifest.get("samples_used"))
        shrinkage = manifest.get("deseq2_shrinkage")
        if isinstance(shrinkage, dict):
            entry["deseq2_shrinkage"] = {
                "applied": _as_bool(shrinkage.get("applied")),
                "actual": _as_text(shrinkage.get("actual")),
                "fallback": _as_bool(shrinkage.get("fallback")),
                "reason": _as_text(shrinkage.get("reason")),
            }
            if entry["deseq2_shrinkage"].get("fallback") is True:
                self.add_issue(
                    "deseq2_shrinkage_fallback", "warning", slug,
                    "DESeq2 LFC shrinkage fallback: "
                    + (entry["deseq2_shrinkage"].get("reason") or "unspecified"),
                )
        counts_cache = manifest.get("counts_cache")
        if isinstance(counts_cache, dict):
            entry["counts_cache_status"] = {
                "status": _as_text(counts_cache.get("status")),
                "mode": _as_text(counts_cache.get("mode")),
                "reason": _as_text(counts_cache.get("reason")),
            }
            if entry["counts_cache_status"].get("status") == "fallback":
                self.add_issue(
                    "counts_cache_fallback", "warning", slug,
                    "validated counts cache fallback: "
                    + (entry["counts_cache_status"].get("reason") or "unspecified"),
                )
        cval = manifest.get("counts_validation")
        if isinstance(cval, dict):
            frac = cval.get("fractional_counts")
            entry["counts_validation"] = {
                "fractional_policy": _as_text(cval.get("fractional_policy")) or
                (_as_text(frac.get("policy")) if isinstance(frac, dict) else None),
                "fractional_affected": (
                    _as_int(frac.get("n_affected")) if isinstance(frac, dict) else None
                ),
                "merge_separator": _as_text(cval.get("merge_separator")),
            }
        entry.update({
            "method": method_field or None,
            "design_formula": _as_text(manifest.get("design_formula") or
                                       manifest.get("design_formula_used")),
            "coefficient": _as_text(manifest.get("coefficient")),
            "contrast": _json_safe(manifest.get("contrast")),
            "effect_description": _as_text(manifest.get("effect_description")),
            "n_samples_used": (
                _as_int(manifest.get("n_samples_used"))
                if manifest.get("n_samples_used") is not None
                else (len(samples_used) if samples_used else None)
            ),
            "n_genes_input": _as_int(manifest.get("n_genes_input")),
            "n_genes_tested": _as_int(manifest.get("n_genes_tested")),
            "features": features,
            "gene_sets": _as_str_list(manifest.get("gene_sets")),
        })

        methods = self._build_methods(manifest, rel_safe, entry)
        entry["methods"] = methods
        entry["genesets"] = self._build_genesets(manifest, rel_safe, slug)
        entry["heatmap"] = self._build_heatmap(manifest, rel_safe, slug, methods, sample_meta)
        entry["de_comparison"] = self._build_de_comparison(model_manifests, slug)
        entry["enrichplot"] = self._build_enrichplot(model_manifests, slug)

        ok_methods = [m for m in methods if m["status"] == "ok"]
        declared_methods = [m for m in methods if m["declared"]]
        declared_or_ok = declared_methods or ok_methods
        if any(m["inferential"] for m in declared_or_ok):
            model_class = "inferential"
        elif any(m["key"] == _DESCRIPTIVE_KEY for m in declared_or_ok):
            model_class = "descriptive"
        else:
            model_class = "unavailable"
        entry["model_class"] = model_class

        # Primary method selection (linked selection default).
        primary = None
        if model_class == "descriptive":
            if any(m["key"] == _DESCRIPTIVE_KEY and m["status"] == "ok" for m in methods):
                primary = _DESCRIPTIVE_KEY
        else:
            ds_out = _as_text(manifest.get("deseq2_output_file"))
            if ds_out:
                spec = _METHOD_BY_FILE.get(ds_out)
                if spec and any(m["key"] == spec["key"] and m["status"] == "ok"
                                for m in methods):
                    primary = spec["key"]
            if primary is None:
                for key in _METHOD_ORDER:
                    if any(m["key"] == key and m["status"] == "ok" for m in methods):
                        primary = key
                        break
        if primary is None and ok_methods:
            primary = ok_methods[0]["key"]
        elif primary is None and not ok_methods:
            for key in _METHOD_ORDER:
                if key in method_field or key.split("_")[0] in features:
                    primary = key
                    break
        entry["primary_method_key"] = primary
        primary_entry = next((m for m in methods if m["key"] == primary), None)
        if primary_entry:
            entry["method_key"] = primary_entry["key"]
            entry["method_label"] = primary_entry["label"]
        elif model_class == "unavailable":
            entry["method_key"] = None
            entry["method_label"] = None

        # Model-level issues for missing/unreadable requested methods.
        for m in methods:
            if m["status"] in ("missing", "unreadable", "size_mismatch", "schema_error", "not_declared"):
                msg = f"{m['label']}: {m['status']} ({m.get('status_detail') or ''})"
                entry["issues"].append(msg)

        status_low = (manifest_status_text or "").lower()
        if status_low.startswith("skipped"):
            entry["status"] = "skipped"
            entry["status_detail"] = manifest_status_text
        elif status_low.startswith("empty"):
            entry["status"] = "empty"
            entry["status_detail"] = manifest_status_text
        elif any(m["status"] in ("missing", "unreadable", "size_mismatch", "schema_error")
                 for m in methods):
            entry["status"] = "partial"
            entry["status_detail"] = "one or more declared DE tables are unavailable/invalid"
        else:
            entry["status"] = "ok"
            entry["status_detail"] = manifest_status_text
        self.models.append(entry)
        return entry

    # ---- global sections --------------------------------------------------
    def _top_manifest_paths(self):
        out = {}
        for item in (self.plan.get("expected_outputs", {}) or {}).get("top_manifests", []) or []:
            if isinstance(item, dict) and item.get("step") and item.get("path"):
                out[str(item["step"])] = str(item["path"])
        return out

    def _build_global_section(self, section_id, expected_steps, top_paths, default_rel, group):
        step = (self.plan.get("steps") or {}).get(section_id)
        enabled = None
        if isinstance(step, dict):
            enabled = bool(step.get("enabled"))
        rel = top_paths.get(section_id) or default_rel
        section = {
            "declared": False,
            "path": rel,
            "status": "not_run",
            "status_detail": None,
            "manifest_status": None,
            "summary": {},
            "issues": [],
            "tables": [],
        }
        if enabled is False:
            section["status_detail"] = self._step_skip_detail(section_id) or \
                f"{section_id} is disabled by configuration"
            self.section_statuses[section_id] = section["status"]
            return section
        section["declared"] = True
        manifest, rel_safe, status, detail = self._load_manifest(
            rel, expected_steps, section_id
        )
        section["path"] = rel_safe
        section["status"] = status
        section["status_detail"] = detail
        if manifest is None:
            section["issues"].append(detail)
            self.add_issue(_manifest_issue_code(section_id, status), "error", section_id,
                           f"{rel_safe}: {detail}")
            self.section_statuses[section_id] = section["status"]
            return section
        section["manifest_status"] = _as_text(manifest.get("status"))
        base_dir = self._manifest_dir(rel_safe)
        declared = _manifest_file_list(manifest)
        if section_id == "summaries":
            # Legacy summary outputs have arbitrary formats; keep manifest
            # status/file count only (no TSV parsing/preview).
            section["tables"] = []
        else:
            for frel in declared:
                if not frel.lower().endswith(".tsv"):
                    continue
                stem = re.sub(r"[^A-Za-z0-9_]+", "_", frel.rsplit("/", 1)[-1][:-4])
                tid = f"{section_id}.{stem}"
                self._read_declared_tsv(
                    manifest, base_dir, frel, tid,
                    f"{section_id} · {frel.rsplit('/', 1)[-1]}", group,
                )
                section["tables"].append(tid)
        self._fill_global_summary(section_id, manifest, section)
        self.section_statuses[section_id] = section["status"]
        return section

    def _fill_global_summary(self, section_id, manifest, section):
        summary = {"status": _as_text(manifest.get("status"))}
        if section_id == "qc":
            summary.update({
                "organism": _as_text(manifest.get("organism")),
                "organism_name": _as_text(manifest.get("organism_name")),
                "species": _as_text(manifest.get("species")),
                "n_samples_total": _as_int(manifest.get("n_samples_total")),
                "n_samples_preserved": _as_int(manifest.get("n_samples_preserved")),
                "n_samples_flagged": _as_int(manifest.get("n_samples_flagged")),
                "samples_flagged": _as_str_list(manifest.get("samples_flagged")),
                "removal_policy": _as_text(manifest.get("removal_policy")),
                "n_genes": _as_int(manifest.get("n_genes")),
                "n_variable_genes": _as_int(manifest.get("n_variable_genes")),
                "n_genes_selected": _as_int(manifest.get("n_genes_selected")),
                "pca_status": _as_text(manifest.get("pca_status")),
                "mds_status": _as_text(manifest.get("mds_status")),
                "clustering_status": _as_text(manifest.get("clustering_status")),
                "warning_count": _as_int(manifest.get("warning_count")),
                "warnings_by_code": _json_safe(manifest.get("warnings_by_code")),
                "thresholds": _json_safe(manifest.get("thresholds")),
                "counts_cache": _json_safe(manifest.get("counts_cache")),
                "design_status": _json_safe(manifest.get("design_status")),
            })
            # Warning rows in warning_summary.tsv surface as non-fatal issues.
            wtab = self.tables.get("qc.warning_summary")
            if wtab and wtab.get("status") == "ok" and wtab.get("rows"):
                cols = _table_columns_map(wtab)
                code_i = _pick_column(cols, ("warning_code", "code"))
                sev_i = _pick_column(cols, ("severity",))
                tgt_i = _pick_column(cols, ("target", "scope"))
                msg_i = _pick_column(cols, ("message",))
                for row in wtab["rows"][:100]:
                    msg = _as_text(_cell_at(row, msg_i)) or "QC warning"
                    sev = (_as_text(_cell_at(row, sev_i)) or "warning").lower()
                    severity = "warning" if sev in ("warning", "error") else "info"
                    section["issues"].append(msg)
                    self.add_issue(
                        _as_text(_cell_at(row, code_i)) or "qc_warning",
                        severity,
                        _as_text(_cell_at(row, tgt_i)) or "qc",
                        msg,
                    )
        elif section_id == "cross_model":
            summary.update({
                "n_models_configured": _as_int(manifest.get("n_models_configured")),
                "n_models_inferential": _as_int(manifest.get("n_models_inferential")),
                "n_models_descriptive": _as_int(manifest.get("n_models_descriptive")),
                "n_models_unavailable": _as_int(manifest.get("n_models_unavailable")),
                "thresholds": _json_safe(manifest.get("thresholds")),
                "model_classes": _json_safe(manifest.get("model_classes")),
                "geneset_status": _as_text(manifest.get("geneset_status")),
                "similarity_status": _json_safe(manifest.get("similarity_status")),
                "cluster_status": _json_safe(manifest.get("cluster_status")),
                "intersection_status": _as_text(manifest.get("intersection_status")),
                "gene_cluster_status": _as_text(manifest.get("gene_cluster_status")),
                "descriptive_separated": _as_bool(manifest.get("descriptive_separated")),
                "n_verified": _as_int(manifest.get("n_verified")),
                "n_unverified": _as_int(manifest.get("n_unverified")),
            })
            warnings = manifest.get("warnings")
            if isinstance(warnings, list):
                for w in warnings[:100]:
                    if not isinstance(w, dict):
                        continue
                    sev_raw = (_as_text(w.get("severity")) or "warning").lower()
                    severity = "error" if sev_raw == "error" else (
                        "warning" if sev_raw == "warning" else "info"
                    )
                    msg = _as_text(w.get("message")) or ""
                    if msg:
                        section["issues"].append(msg)
                        self.add_issue(
                            _as_text(w.get("warning_code")) or "cross_model_warning",
                            severity, _as_text(w.get("target")) or "cross_model", msg,
                        )
        elif section_id == "annotation_coverage":
            for key in (
                "organism", "code", "name", "n_annotation_genes",
                "n_annotation_rows", "input_universe_status", "input_universe_genes",
                "profile_gene_sets", "unavailable_sources",
            ):
                if key in manifest:
                    summary[key] = _json_safe(manifest.get(key))
            unavail = manifest.get("unavailable_sources")
            if isinstance(unavail, list):
                for item in unavail[:100]:
                    section["issues"].append(str(item))
        elif section_id == "wgcna":
            for key in ("status", "n_samples", "n_genes", "soft_threshold",
                        "n_modules", "organism", "groups_source"):
                if key in manifest:
                    summary[key] = _json_safe(manifest.get(key))
        elif section_id == "summaries":
            summary_files = _manifest_file_list(manifest)
            summary["n_files"] = len(summary_files)
            summary["files_preview"] = summary_files[:50]
        section["summary"] = summary

    def _build_cross_model_heatmaps(self, cross_section, top_paths):
        default_heatmaps = {
            "gene_effect_inferential": {
                "id": "gene_effect_inferential",
                "label": f"{_R('seg.s422')}",
                "available": False, "reason": "cross_model manifest not available",
                "rows": [], "cols": [], "values": [],
                "total_rows": 0, "shown_rows": 0, "truncated": False,
                "strategy": "top rows by maximum absolute value across columns",
                "value_label": "log2FC", "col_annotations": [],
            },
            "gene_effect_descriptive": {
                "id": "gene_effect_descriptive",
                "label": f"{_R('seg.s423')}",
                "available": False, "reason": "cross_model manifest not available",
                "rows": [], "cols": [], "values": [],
                "total_rows": 0, "shown_rows": 0, "truncated": False,
                "strategy": "top rows by maximum absolute value across columns",
                "value_label": "log2FC", "col_annotations": [],
            },
            "geneset_nes": {
                "id": "geneset_nes",
                "label": "Gene-set NES (fgsea, inferential)",
                "available": False, "reason": "cross_model manifest not available",
                "rows": [], "cols": [], "values": [],
                "total_rows": 0, "shown_rows": 0, "truncated": False,
                "strategy": "top rows by maximum absolute value across columns",
                "value_label": "NES", "col_annotations": [],
            },
        }
        if not cross_section.get("declared") or cross_section.get("status") != "ok":
            reason = cross_section.get("status_detail") or \
                "cross_model outputs are not available"
            for hm in default_heatmaps.values():
                hm["reason"] = reason
            return default_heatmaps
        rel = cross_section.get("path")
        manifest, rel_safe, status, detail = self._load_manifest(
            rel, ("cross_model",), "cross_model"
        )
        if manifest is None:
            for hm in default_heatmaps.values():
                hm["reason"] = detail or "cross_model manifest not available"
            return default_heatmaps
        base_dir = self._manifest_dir(rel_safe)
        declared = set(_manifest_file_list(manifest))
        # Column annotations from model_summary table / configured models.
        summary_rows = {}
        mtab = self.tables.get("cross_model.model_summary")
        if mtab and mtab.get("columns"):
            cols = _table_columns_map(mtab)
            for row in mtab.get("rows", []):
                name = _as_text(_cell_at(row, cols.get("model")))
                slug = _as_text(_cell_at(row, cols.get("slug")))
                info = {
                    "model_class": _as_text(_cell_at(row, cols.get("model_class"))),
                    "method": _as_text(_cell_at(row, cols.get("method"))),
                    "method_key": _as_text(_cell_at(row, cols.get("method_key"))),
                    "manifest_status": _as_text(_cell_at(row, cols.get("manifest_status"))),
                }
                if name:
                    summary_rows[name] = info
                if slug:
                    summary_rows[slug] = info
        for m in self.models:
            summary_rows.setdefault(m["name"], {
                "model_class": m["model_class"], "method": m["method"],
                "method_key": m["method_key"],
            })
            summary_rows.setdefault(m["slug"], {
                "model_class": m["model_class"], "method": m["method"],
                "method_key": m["method_key"],
            })

        matrix_specs = (
            ("gene_effect_inferential", "gene_effect_matrix_inferential.tsv",
             "log2FC", int(self.options["max_heatmap_genes"])),
            ("gene_effect_descriptive", "gene_effect_matrix_descriptive.tsv",
             "log2FC", int(self.options["max_heatmap_genes"])),
            ("geneset_nes", "geneset_nes_matrix.tsv",
             "NES", int(self.options["max_geneset_heatmap_rows"])),
        )
        for hm_id, filename, value_label, max_rows in matrix_specs:
            hm = default_heatmaps[hm_id]
            if filename not in declared:
                hm["reason"] = f"{filename} is not declared in the active cross_model manifest"
                continue
            fpath = base_dir / filename
            if not fpath.exists() or fpath.is_dir():
                hm["reason"] = f"declared {filename} is missing on disk"
                self.add_issue("cross_model_matrix_missing", "warning",
                               f"cross_model:{hm_id}", hm["reason"])
                continue
            size_problem = _declared_size_problem(manifest, base_dir, filename)
            if size_problem:
                hm["reason"] = size_problem
                self.add_issue("manifest_size_mismatch", "error",
                               f"cross_model:{hm_id}", size_problem)
                continue
            data, reason = _read_matrix_heatmap(fpath, max_rows, value_label)
            hm.update(data)
            if reason:
                hm["reason"] = reason
                continue
            hm["available"] = bool(hm["cols"] and hm["rows"])
            if not hm["available"]:
                hm["reason"] = "matrix has no usable numeric rows"
            else:
                hm["reason"] = None
            col_ann = []
            for col in hm["cols"]:
                info = summary_rows.get(col)
                col_ann.append(info or {})
            hm["col_annotations"] = col_ann
            rel_matrix = f"../cross_model/{filename}"
            hm["path"] = rel_matrix
        return default_heatmaps

    # ---- main assembly ----------------------------------------------------
    def _build_gene_search(self):
        """Compact index over ALL rows of declared DE tables (not capped)."""
        model_slugs = [m["slug"] for m in (self.models or []) if m.get("slug")]
        seen = set(model_slugs)
        for rec in self.gene_index.values():
            for slug in sorted(rec.get("models") or []):
                if slug not in seen:
                    seen.add(slug)
                    model_slugs.append(slug)
        slug_to_idx = {slug: i for i, slug in enumerate(model_slugs)}
        genes = []
        for gid in sorted(self.gene_index):
            rec = self.gene_index[gid]
            mids = sorted(
                {slug_to_idx[s] for s in (rec.get("models") or []) if s in slug_to_idx}
            )
            genes.append([gid, rec.get("symbol"), mids])
        if not genes:
            return {
                "status": "not available",
                "reason": "no declared DE table rows were indexed",
                "source": "declared modern_de DE tables (gene_id/symbol columns)",
                "n_genes": 0,
                "n_de_tables": self.gene_tables_read,
                "models": model_slugs,
                "genes": [],
            }
        return {
            "status": "ok",
            "reason": None,
            "source": "all rows of declared modern_de DE tables (gene_id/symbol columns; not capped by max_table_rows)",
            "n_genes": len(genes),
            "n_de_tables": self.gene_tables_read,
            "models": model_slugs,
            "genes": genes,
        }

    def build(self):
        plan = self.plan
        models = [m for m in (plan.get("models") or []) if isinstance(m, dict)]
        model_manifests = (plan.get("expected_outputs", {}) or {}).get(
            "model_manifests", {}
        ) or {}
        sample_meta = self._read_sample_metadata()
        for m in models:
            slug = m.get("slug")
            self.build_model(m, model_manifests.get(slug) or {}, sample_meta)

        # Models overview table.
        overview_cols = [
            "model", "slug", "model_class", "status", "manifest_status",
            "method_key", "method_label", "effect_description", "design_formula",
            "n_samples_used", "n_genes_tested", "features", "gene_sets",
            "de_methods_ok", "genesets_ok", "status_detail",
        ]
        overview_rows = []
        for m in self.models:
            methods_ok = [x["key"] for x in m["methods"] if x["status"] == "ok"]
            genesets_ok = [x["collection"] for x in m["genesets"] if x["status"] == "ok"]
            overview_rows.append([
                m["name"], m["slug"], m["model_class"], m["status"],
                m["manifest_status"], m["method_key"], m["method_label"],
                m["effect_description"], m["design_formula"],
                (str(m["n_samples_used"]) if m["n_samples_used"] is not None else None),
                (str(m["n_genes_tested"]) if m["n_genes_tested"] is not None else None),
                ", ".join(m["features"]) if m["features"] else None,
                ", ".join(m["gene_sets"]) if m["gene_sets"] else None,
                ", ".join(methods_ok) if methods_ok else None,
                ", ".join(genesets_ok) if genesets_ok else None,
                m["status_detail"],
            ])
        self.register_table({
            "id": "models.overview",
            "label": f"{_R('seg.s424')}",
            "group": "models",
            "path": None,
            "status": "ok" if self.models else "empty",
            "status_detail": None if self.models else "no configured models",
            "columns": overview_cols,
            "rows": overview_rows,
            "total_rows": len(overview_rows),
            "shown_rows": len(overview_rows),
            "truncated": False,
            "selection": "all_rows",
            "ragged_rows": 0,
        }, "models")

        top_paths = self._top_manifest_paths()
        qc = self._build_global_section("qc", ("qc",), top_paths,
                                        "qc/qc.manifest.json", "qc")
        cross_model = self._build_global_section(
            "cross_model", ("cross_model",), top_paths,
            "cross_model/cross_model.manifest.json", "cross_model",
        )
        annotation_coverage = self._build_global_section(
            "annotation_coverage", ("annotation_coverage",), top_paths,
            "annotation_coverage/annotation_coverage.manifest.json",
            "annotation_coverage",
        )
        wgcna = self._build_global_section(
            "wgcna", ("wgcna",), top_paths,
            "wgcna/wgcna.manifest.json", "wgcna",
        )
        summaries = self._build_global_section(
            "summaries", ("summaries",), top_paths,
            "summaries/summaries.manifest.json", "summaries",
        )
        cross_model["heatmaps"] = self._build_cross_model_heatmaps(
            cross_model, top_paths
        )
        cross_model["links"] = {"html": "../cross_model/cross_model.html"}

        # Plan steps overview.
        steps_rows = []
        step_order = list((plan.get("steps") or {}).keys())
        for sid in step_order:
            step = plan["steps"].get(sid) or {}
            if not isinstance(step, dict):
                continue
            skip = step.get("skip_reason") if isinstance(step.get("skip_reason"), dict) else {}
            steps_rows.append([
                sid,
                "true" if step.get("enabled") else "false",
                step.get("kind"),
                step.get("scope"),
                step.get("flag"),
                ", ".join(step.get("depends_on") or []) or None,
                skip.get("code"),
                skip.get("detail"),
            ])

        n_inferential = sum(1 for m in self.models if m["model_class"] == "inferential")
        n_descriptive = sum(1 for m in self.models if m["model_class"] == "descriptive")
        n_unavailable = sum(
            1 for m in self.models
            if m["model_class"] in ("unavailable", "not_run")
        )
        has_errors = any(i["severity"] == "error" for i in self.issues)
        has_any = bool(self.models) or any(
            s.get("declared") for s in (qc, cross_model, annotation_coverage, wgcna, summaries)
        )
        if not has_any:
            overall_status = "empty"
        elif has_errors:
            overall_status = "partial"
        else:
            overall_status = "ok"

        links = {
            "summary_report": "../reports/summary_report.html",
            "cross_model_html": "../cross_model/cross_model.html",
            "qc_html": "../qc/qc_report.html",
            "annotation_coverage_html": "../annotation_coverage/annotation_coverage.html",
            "gene_lookup_html": "../gene_lookup/gene_lookup.html",
            "gene_lookup_data_json": "../gene_lookup/gene_lookup_data.json",
            "data_json": "dashboard_data.json",
            "model_reports": {m["slug"]: m["links"]["model_report"] for m in self.models},
            "de_comparison_html": {
                m["slug"]: m["links"]["de_comparison_html"] for m in self.models
            },
        }

        gene_search = self._build_gene_search()
        input_mode = plan.get("input_mode") if isinstance(plan.get("input_mode"), dict) else {}
        input_mode_labels = input_mode.get("labels") or {}
        is_mirna = input_mode.get("mode") == "mirna"

        payload = {
            "schema_version": DASHBOARD_SCHEMA_VERSION,
            "generated_at": self.created,
            "title": (
                "RTrans results dashboard (gene -> miRNA)"
                if is_mirna else "RTrans results dashboard"
            ),
            "input_mode": input_mode,
            "organism": {
                "profile_key": (plan.get("organism") or {}).get("profile_key"),
                "code": (plan.get("organism") or {}).get("code"),
                "name": (plan.get("organism") or {}).get("name"),
                "legacy": _as_bool((plan.get("organism") or {}).get("legacy")),
            },
            "options": dict(self.options),
            "overview": {
                "status": overall_status,
                "n_models": len(self.models),
                "n_inferential": n_inferential,
                "n_descriptive": n_descriptive,
                "n_unavailable": n_unavailable,
                "steps": [
                    {
                        "id": sid,
                        "enabled": bool((plan["steps"].get(sid) or {}).get("enabled")),
                        "kind": (plan["steps"].get(sid) or {}).get("kind"),
                        "scope": (plan["steps"].get(sid) or {}).get("scope"),
                        "flag": (plan["steps"].get(sid) or {}).get("flag"),
                        "depends_on": list((plan["steps"].get(sid) or {}).get("depends_on") or []),
                        "skip_reason": (plan["steps"].get(sid) or {}).get("skip_reason"),
                    }
                    for sid in step_order if isinstance(plan["steps"].get(sid), dict)
                ],
                "steps_table_columns": [
                    "step", "enabled", "kind", "scope", "flag",
                    "depends_on", "skip_code", "skip_detail",
                ],
                "steps_table_rows": steps_rows,
                "issues": self.issues,
            },
            "models": self.models,
            "gene_search": gene_search,
            "tables": self.tables,
            "table_groups": self.table_groups,
            "qc": qc,
            "cross_model": cross_model,
            "annotation_coverage": annotation_coverage,
            "wgcna": wgcna,
            "summaries": summaries,
            "samples_metadata": sample_meta or {"columns": [], "rows": {}},
            "links": links,
            "inputs_read": sorted(set(self.inputs_read)),
            "caveats": ([
                (
                    "miRNA input mode is active "
                    f"(source: {input_mode.get('source')}; feature label: "
                    f"{input_mode_labels.get('feature_transition') or 'gene -> miRNA'}); "
                    "mRNA annotation/GO/gene-set/orthology resources are explicitly "
                    "skipped/not applicable and direct miRNA GO enrichment is never "
                    "inferred from target genes."
                )
            ] if is_mirna else []) + [
                "Only active manifests declared by analysis_plan.json and the "
                "TSV/JSON files declared inside those manifests are read; "
                "directory scans/stale files are never used.",
                "Missing/skipped/NA values are reported explicitly and never "
                "zero-filled; descriptive two-sample models (two_sample_log2fc_only) "
                "are kept separate from inferential models and have no p-values/volcano.",
                "Embedded tables/volcano points/heatmaps are capped (see data-caps "
                "and truncation metadata per table/method); full source TSVs remain "
                "in results/.",
                "Table search/filter/sort operates on loaded rows only when a table "
                "is capped; DATA.gene_search indexes every row of declared DE tables "
                "(gene_id/symbol) and links genes to gene_lookup.html?gene=<id>.",
                "Gene-set matrices (gsva/ssgsea/fgsea) are wide genes-by-sample tables; "
                "the dashboard embeds a bounded preview (max_geneset_table_rows, "
                "at least 10, scaled from max_geneset_heatmap_rows) and records "
                "total_rows/shown_rows/truncated explicitly; full TSVs remain in results/.",
            ],
            "data_caps": {
                "max_volcano_points": self.options["max_volcano_points"],
                "max_heatmap_genes": self.options["max_heatmap_genes"],
                "max_geneset_heatmap_rows": self.options["max_geneset_heatmap_rows"],
                "max_geneset_table_rows": max(
                    10, int(self.options.get("max_geneset_heatmap_rows", 40))
                ),
                "max_table_rows": self.options["max_table_rows"],
            },
        }
        payload["truncation"] = _dashboard_truncation_summary(payload)
        if state_is_active(self.large_dataset_state):
            ds_records = list(self.large_dataset_downsample_records)
            ds_records.extend(
                _large_dataset_records_from_truncation(
                    payload["truncation"], self.large_dataset_state
                )
            )
            payload["data_caps"]["max_display_samples"] = effective_cap(
                self.large_dataset_state, "max_display_samples"
            )
            caveat = (
                "Large-dataset reporting mode is active ("
                f"{self.large_dataset_state.get('reason_code')}: "
                f"{self.large_dataset_state.get('reason')}): display tables/"
                "plots are bounded/downsampled and every record is listed in "
                "manifest/data large_dataset.records with seed, original vs "
                "shown sizes and omitted counts; DE inference, enrichment "
                "statistics and canonical statistical tables are unchanged."
            )
            payload["caveats"].append(caveat)
            payload["overview"]["issues"].append(
                {
                    "code": "large_dataset_reporting_active",
                    "severity": "info",
                    "target": "large_dataset",
                    "message": caveat,
                }
            )
            payload["large_dataset"] = large_dataset_manifest_block(
                self.large_dataset_state, ds_records
            )
        return payload

    def _read_sample_metadata(self):
        samples_rel = (self.plan.get("inputs") or {}).get("samples")
        if not samples_rel:
            return None
        rel = _safe_rel(samples_rel)
        if rel is None:
            return None
        path = self.root / rel
        if not path.exists() or path.is_dir():
            return None
        try:
            header = None
            rows = []
            with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
                for line in fh:
                    raw = line.rstrip("\r\n")
                    if raw == "":
                        continue
                    parts = raw.split("\t")
                    if header is None:
                        header = [str(h).strip() for h in parts]
                        continue
                    vals = [_normalize_cell(parts[i]) if i < len(parts) else None
                            for i in range(len(header))]
                    rows.append(vals)
        except Exception:
            return None
        if not header:
            return None
        sample_idx = 0
        for i, h in enumerate(header):
            if h.strip().lower() in ("sample names", "sample", "sample_name", "sample_id"):
                sample_idx = i
                break
        other_cols = [h for i, h in enumerate(header) if i != sample_idx]
        out_rows = {}
        for row in rows:
            sample = _as_text(_cell_at(row, sample_idx))
            if not sample:
                continue
            out_rows[sample] = {
                h: _cell_at(row, header.index(h)) for h in other_cols
            }
        self.inputs_read.append(rel)
        return {"columns": other_cols, "rows": out_rows}


# ---------------------------------------------------------------------------
# Numeric data readers for plots
# ---------------------------------------------------------------------------
def _cap_points(points, max_points):
    n = len(points)
    if n <= max_points:
        return points, False
    if max_points <= 1:
        return points[:1], True
    idx = []
    last = -1
    for i in range(max_points):
        k = int(round(i * (n - 1) / (max_points - 1)))
        k = max(0, min(n - 1, k))
        if k == last:
            continue
        idx.append(k)
        last = k
    # Fill any rounding gaps deterministically while preserving order.
    if len(idx) < max_points:
        chosen = set(idx)
        for k in range(n):
            if k not in chosen:
                idx.append(k)
                chosen.add(k)
                if len(idx) >= max_points:
                    break
        idx.sort()
    return [points[k] for k in idx[:max_points]], True


def _read_matrix_heatmap(path, max_rows, value_label):
    """Stream a numeric matrix TSV and keep the top rows by max |value|.

    Returns (heatmap_dict, reason_or_None).  Missing/non-finite cells stay
    null; rows with no finite value are not treated as zero.
    """
    base = {
        "rows": [], "cols": [], "values": [],
        "total_rows": 0, "shown_rows": 0, "truncated": False,
        "strategy": "top rows by maximum absolute value across columns",
        "value_label": value_label,
    }
    try:
        header = None
        heap = []  # (score, -counter stable, counter, label, values)
        counter = 0
        total = 0
        with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
            for line in fh:
                raw = line.rstrip("\r\n")
                if header is None:
                    if raw == "":
                        continue
                    header = [str(h).strip() for h in raw.split("\t")]
                    continue
                if raw == "":
                    continue
                total += 1
                parts = raw.split("\t")
                label = _as_text(_normalize_cell(parts[0])) if parts else ""
                if label is None:
                    label = ""
                vals = []
                score = 0.0
                has_finite = False
                for i in range(1, len(header)):
                    v = _parse_float(parts[i]) if i < len(parts) else None
                    vals.append(v)
                    if v is not None:
                        has_finite = True
                        if abs(v) > score:
                            score = abs(v)
                if not has_finite:
                    score = 0.0
                counter += 1
                item = (score, -counter, label, vals)
                if len(heap) < max_rows:
                    heapq.heappush(heap, item)
                elif heap and score > heap[0][0]:
                    heapq.heapreplace(heap, item)
        if header is None or len(header) < 2:
            return base, "matrix file is empty or has no model columns"
        if total == 0:
            return base, "matrix has no data rows"
        kept = sorted(heap, key=lambda x: (-x[0], -x[1]))
        base["cols"] = header[1:]
        base["rows"] = [x[2] for x in kept]
        base["values"] = [x[3] for x in kept]
        base["total_rows"] = total
        base["shown_rows"] = len(kept)
        base["truncated"] = total > len(kept)
        return base, None
    except Exception as exc:
        return base, f"cannot read matrix TSV: {exc}"


# ---------------------------------------------------------------------------
# Static fallback HTML
# ---------------------------------------------------------------------------
def _html_text(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    return html.escape(str(value), quote=True)


def _static_table(columns, rows, caption, max_rows=None, note=None):
    shown = rows if max_rows is None else rows[:max_rows]
    out = ['<div class="static-table-wrap"><table>']
    if caption:
        out.append(f"<caption>{_html_text(caption)}</caption>")
    out.append("<thead><tr>" + "".join(
        f'<th scope="col">{_html_text(c)}</th>' for c in columns
    ) + "</tr></thead><tbody>")
    for row in shown:
        cells = []
        for v in row:
            cls = ' class="na"' if v is None else ""
            cells.append(f"<td{cls}>{_html_text(v)}</td>")
        out.append("<tr>" + "".join(cells) + "</tr>")
    if not shown:
        out.append(f'<tr><td colspan="{max(1, len(columns))}" class="na">'
                   f"{_R('seg.s425')}")
    out.append("</tbody></table>")
    if note:
        out.append(f'<p class="note">{_html_text(note)}</p>')
    elif max_rows is not None and len(rows) > max_rows:
        out.append(
            f'{_R('seg.s426')}{max_rows}{_R('seg.s096')}{len(rows)}{_R('seg.s427')}'
            f"{_R('seg.s428')}"
        )
    out.append("</div>")
    return "".join(out)


def _render_static_fallback(payload):
    ov = payload["overview"]
    opts = payload["options"]
    parts = ['<div id="static-fallback" class="static-fallback">',
             f"{_R('seg.s429')}"
             f"{_R('seg.s430')}"
             f"{_R('seg.s431')}"]
    parts.append(
        '<p class="note" id="static-locale">'
        + _html_text(_R("report.generated_at"))
        + ": "
        + _html_text(format_datetime(payload.get("generated_at")))
        + " · "
        + _html_text(_R("report.locale"))
        + ": "
        + _html_text(str(payload.get("locale") or ""))
        + " ("
        + _html_text(str(payload.get("locale_version") or ""))
        + ")</p>"
    )
    im = payload.get("input_mode") or {}
    if im:
        im_labels = im.get("labels") or {}
        det = im.get("detection") or {}
        im_text = (
            f"input_mode: {im.get('mode')} (source: {im.get('source')})"
        )
        if im.get("mode") == "mirna":
            im_text += (
                f" · {im_labels.get('feature_transition') or 'gene -> miRNA'}"
                " · miRNA mode: mRNA annotation/GO/orthology resources skipped or "
                "not applicable; target-gene enrichment is not direct miRNA GO enrichment"
            )
        if det.get("reason"):
            im_text += f" · {det.get('reason')}"
        parts.append(
            '<p class="note" id="static-input-mode">' + _html_text(im_text) + "</p>"
        )
    trunc = payload.get("truncation") or {}
    if trunc.get("any_truncated"):
        parts.append(
            '<p class="note" id="static-truncation-note">'
            f"{_R('seg.s432')}"
            + _html_text(trunc.get("n_truncated_tables"))
            + ", volcano — "
            + _html_text(trunc.get("n_truncated_volcano"))
            + ", heatmap — "
            + _html_text(trunc.get("n_truncated_heatmaps"))
            + f"{_R('seg.s433')}"
            f"{_R('seg.s434')}"
            "dashboard.manifest.json → truncation).</p>"
        )
    else:
        parts.append(
            f"{_R('seg.s435')}"
            f"{_R('seg.s436')}"
            f"{_R('seg.s437')}"
        )
    org = payload.get("organism") or {}
    parts.append(
        f"{_R('seg.s438')}"
        + _html_text(org.get("profile_key") or org.get("code") or "?")
        + f"{_R('seg.s439')}"
        + _html_text(ov.get("status"))
        + f"{_R('seg.s440')}"
        + _html_text(format_int(ov.get("n_models")))
        + "</strong> (inferential: "
        + _html_text(format_int(ov.get("n_inferential")))
        + ", descriptive two-sample: "
        + _html_text(format_int(ov.get("n_descriptive")))
        + ", unavailable/not_run: "
        + _html_text(format_int(ov.get("n_unavailable")))
        + f"{_R('seg.s441')}"
        + _html_text(opts.get("padj_threshold"))
        + ", |log2FC| &ge; "
        + _html_text(opts.get("lfc_threshold"))
        + f"{_R('seg.s442')}"
        + _html_text(opts.get("max_volcano_points"))
        + ", heatmap genes "
        + _html_text(opts.get("max_heatmap_genes"))
        + ", table rows "
        + _html_text(opts.get("max_table_rows"))
        + ".</p>"
    )
    parts.append(f"{_R('seg.s443')}"
                 f"{_R('seg.s444')}"
                 f"{_R('seg.s445')}"
                 f"{_R('seg.s446')}"
                 '<a href="#static-global">QC / cross-model</a> '
                 f"{_R('seg.s447')}"
                 f"{_R('seg.s448')}")

    issues = ov.get("issues") or []
    parts.append(f"{_R('seg.s449')}")
    if issues:
        parts.append('<ul class="issues">')
        for it in issues[:100]:
            parts.append(
                '<li class="sev-' + _html_text(it.get("severity")) + '">'
                + '<code>' + _html_text(it.get("code")) + '</code> '
                + '[' + _html_text(it.get("target")) + '] '
                + _html_text(it.get("message")) + '</li>'
            )
        if len(issues) > 100:
            parts.append(f'{_R('seg.s450')}{len(issues) - 100}{_R('seg.s451')}')
        parts.append('</ul>')
    else:
        parts.append(f"{_R('seg.s452')}")
    parts.append('</section>')

    # Models table.
    model_rows = []
    for m in payload.get("models") or []:
        methods_ok = [x["key"] for x in m.get("methods") or [] if x.get("status") == "ok"]
        model_rows.append([
            m.get("name"), m.get("slug"), m.get("model_class"), m.get("status"),
            m.get("method_label"), m.get("effect_description"),
            m.get("design_formula"), m.get("n_samples_used"),
            m.get("n_genes_tested"),
            ", ".join(methods_ok) if methods_ok else None,
            m.get("status_detail"),
        ])
    parts.append(f"{_R('seg.s453')}")
    parts.append(_static_table(
        [f"{_R('seg.s017')}", "slug", f"{_R('seg.s377')}", f"{_R('seg.s117')}", f"{_R('seg.s145')}", f"{_R('seg.s147')}",
         f"{_R('seg.s454')}", f"{_R('seg.s380')}", f"{_R('seg.s455')}", f"{_R('seg.s456')}", f"{_R('seg.s161')}"],
        model_rows, f"{_R('seg.s457')}",
        max_rows=200,
    ))
    parts.append('</section>')

    # Methods statuses.
    method_rows = []
    for m in payload.get("models") or []:
        for me in m.get("methods") or []:
            volc = me.get("volcano") or {}
            method_rows.append([
                m.get("slug"), me.get("key"), me.get("label"),
                "inferential" if me.get("inferential") else "descriptive",
                me.get("status"), me.get("file"), me.get("status_detail"),
                "yes" if volc.get("available") else "no",
                f"{volc.get('shown_points', 0)}/{volc.get('total_points', 0)}",
            ])
    parts.append(f"{_R('seg.s458')}")
    parts.append(_static_table(
        [f"{_R('seg.s017')}", f"{_R('seg.s378')}", f"{_R('seg.s459')}", f"{_R('seg.s377')}", f"{_R('seg.s117')}", f"{_R('seg.s460')}",
         f"{_R('seg.s161')}", "Volcano", f"{_R('seg.s461')}"],
        method_rows, f"{_R('seg.s462')}",
        max_rows=300,
    ))
    parts.append('</section>')

    # DE previews for up to 3 models.
    parts.append(f"{_R('seg.s463')}")
    preview_count = 0
    for m in (payload.get("models") or [])[:3]:
        for me in (m.get("methods") or []):
            if preview_count >= 6:
                break
            tid = me.get("table_id")
            table = (payload.get("tables") or {}).get(tid)
            if not table or table.get("status") != "ok" or not table.get("rows"):
                continue
            caption = (
                f"{m.get('slug')} · {me.get('label')} "
                f"{_R('seg.s464')}{min(10, len(table['rows']))}{_R('seg.s096')}{table.get('total_rows')} "
                f"{_R('seg.s465')}{table.get('shown_rows')}{_R('seg.s096')}{table.get('total_rows')})"
            )
            parts.append(f'<h3>{_html_text(m.get("slug"))} · {_html_text(me.get("label"))}</h3>')
            parts.append(_static_table(
                table.get("columns") or [], table.get("rows") or [],
                caption, max_rows=10,
            ))
            preview_count += 1
        if preview_count >= 6:
            break
    if preview_count == 0:
        parts.append(f"{_R('seg.s466')}")
    parts.append('</section>')

    # Global key tables preview (QC / cross-model / other).
    parts.append(f"{_R('seg.s467')}")
    global_groups = [
        ("qc", "QC"), ("cross_model", "cross_model"),
        ("annotation_coverage", "annotation_coverage"), ("wgcna", "WGCNA"),
    ]
    any_global = False
    for gid, glabel in global_groups:
        group = next((g for g in payload.get("table_groups") or [] if g.get("id") == gid), None)
        if not group:
            continue
        shown_tables = 0
        for tid in group.get("tables") or []:
            table = (payload.get("tables") or {}).get(tid)
            if not table or table.get("status") not in ("ok", "empty"):
                continue
            if shown_tables >= 2:
                break
            any_global = True
            parts.append(f'<h3>{_html_text(glabel)} · {_html_text(table.get("label"))}</h3>')
            parts.append(_static_table(
                table.get("columns") or [], table.get("rows") or [],
                table.get("label"), max_rows=10,
            ))
            shown_tables += 1
        sec = payload.get(gid) or {}
        if sec.get("declared") and sec.get("status") != "ok":
            parts.append(f'<p class="note">{_html_text(glabel)}{_R('seg.s468')}'
                         f'{_html_text(sec.get("status"))} '
                         f'({_html_text(sec.get("status_detail"))}).</p>')
    if not any_global:
        parts.append(f"{_R('seg.s469')}"
                     f"{_R('seg.s470')}")
    parts.append('</section>')

    # Plan steps.
    parts.append(f"{_R('seg.s471')}")
    parts.append(_static_table(
        ov.get("steps_table_columns") or [],
        ov.get("steps_table_rows") or [],
        f"{_R('seg.s472')}",
        max_rows=200,
    ))
    parts.append('</section>')

    # Global gene search summary (JS-only search; data in gene_search).
    links = payload.get("links") or {}
    gs = payload.get("gene_search") or {}
    parts.append(f"{_R('seg.s473')}")
    parts.append(
        f"{_R('seg.s474')}"
        + _html_text(gs.get("n_genes", 0)) + f"{_R('seg.s239')}"
        + _html_text(gs.get("n_de_tables", 0)) + f"{_R('seg.s475')}"
        + _html_text(gs.get("status")) + f"{_R('seg.s476')}"
        f"{_R('seg.s477')}"
        f"{_R('seg.s478')}"
        + _html_text(links.get("gene_lookup_html") or "../gene_lookup/gene_lookup.html")
        + f"{_R('seg.s479')}"
        '<code>gene_lookup/gene_index.tsv</code>.</p>'
    )
    parts.append('</section>')

    # Local links.
    parts.append(f"{_R('seg.s480')}")
    for label, href in (
        (f"{_R('seg.s174')}", links.get("summary_report")),
        ("cross_model HTML", links.get("cross_model_html")),
        ("QC HTML", links.get("qc_html")),
        (f"{_R('seg.s175')}", links.get("annotation_coverage_html")),
        (f"{_R('seg.s176')}", links.get("gene_lookup_html")),
        (f"{_R('seg.s177')}", links.get("gene_lookup_data_json")),
        (f"{_R('seg.s178')}", links.get("data_json")),
    ):
        if href:
            parts.append(f'<li><a href="{_html_text(href)}">{_html_text(label)}</a> '
                         f'(<code>{_html_text(href)}</code>)</li>')
    for slug, href in (links.get("model_reports") or {}).items():
        parts.append(f'<li><a href="{_html_text(href)}{_R('seg.s481')}'
                     f'{_html_text(slug)}</a></li>')
    for slug, href in (links.get("de_comparison_html") or {}).items():
        parts.append(f'<li><a href="{_html_text(href)}{_R('seg.s482')}'
                     f'{_html_text(slug)}</a></li>')
    parts.append(f"{_R('seg.s483')}"
                 f"{_R('seg.s484')}")
    parts.append('</section>')
    parts.append('</div>')
    parts.append('<!-- /static-fallback -->')
    return "".join(parts)


# ---------------------------------------------------------------------------
# HTML assembly / writer
# ---------------------------------------------------------------------------
def _json_for_html_script(payload):
    text = json.dumps(payload, ensure_ascii=False, separators=(",", ":"),
                      allow_nan=False)
    return (
        text.replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


_HTML_TABLE_CHUNK_MIN_CHARS = 20000


def _prepare_dashboard_html_payload(payload, chunk_min_chars=None):
    """Split large table row arrays into lazy gzip+base64 HTML chunks.

    The structured ``dashboard_data.json`` is never changed in default mode;
    only the embedded HTML payload is compacted so the main JSON stays below
    browser string-size limits.  Chunk payloads are decoded on demand in the
    browser.  With ``chunk_min_chars=0`` every non-empty table is chunked.
    """
    threshold = (_HTML_TABLE_CHUNK_MIN_CHARS if chunk_min_chars is None
                 else int(chunk_min_chars))
    html_payload = dict(payload)
    tables = {}
    chunks = []
    for tid, table in (payload.get("tables") or {}).items():
        rows = table.get("rows") if isinstance(table, dict) else None
        if isinstance(rows, list) and rows:
            try:
                row_text = json.dumps(
                    rows, ensure_ascii=False, separators=(",", ":"), allow_nan=False
                )
            except (TypeError, ValueError):
                row_text = ""
            if len(row_text) >= threshold:
                chunk_idx = len(chunks)
                chunk_payload = {
                    "format": "dashboard-table-chunk-v1",
                    "table_id": tid,
                    "rows": rows,
                }
                raw = json.dumps(
                    chunk_payload, ensure_ascii=False, separators=(",", ":"),
                    allow_nan=False,
                ).encode("utf-8")
                chunks.append(
                    base64.b64encode(gzip.compress(raw, compresslevel=6)).decode("ascii")
                )
                tcopy = dict(table)
                tcopy["rows"] = []
                tcopy["_chunk"] = chunk_idx
                tcopy["_rows_loaded"] = False
                tcopy["_rows_count"] = len(rows)
                tables[tid] = tcopy
                continue
        tables[tid] = table
    html_payload["tables"] = tables
    return html_payload, chunks


def _resolve_dashboard_locale(plan, options=None, explicit=None):
    if explicit is not None:
        return normalize_locale(explicit)
    if isinstance(options, dict) and options.get("locale") is not None:
        return normalize_locale(options.get("locale"))
    if isinstance(plan, dict):
        if plan.get("locale") is not None:
            return normalize_locale(plan.get("locale"))
        inputs = plan.get("inputs")
        if isinstance(inputs, dict):
            dash = inputs.get("dashboard")
            if isinstance(dash, dict) and dash.get("locale") is not None:
                return normalize_locale(dash.get("locale"))
    return DEFAULT_LOCALE


def build_dashboard_payload(root, results_dir, plan, options=None, created=None,
                            locale=None, redaction=None, config=None, share=False,
                            redact=False, _redaction_ctx=None):
    root = _default_root(root)
    results_path = Path(str(results_dir))
    results_abs = results_path if results_path.is_absolute() else root / results_path
    if not isinstance(plan, dict) or not plan.get("steps"):
        raise ValueError("dashboard requires a valid analysis plan")
    raw_opts = options
    if raw_opts is None:
        raw_opts = ((plan.get("inputs") or {}).get("dashboard") or {})
    resolved_locale = _resolve_dashboard_locale(plan, raw_opts, locale)
    opts = normalize_dashboard_options(raw_opts)
    large_dataset_state = resolve_state_for_reporting(
        plan=plan, config=config, root=root
    )
    if state_is_active(large_dataset_state):
        caps = large_dataset_state.get("caps") or {}
        if isinstance(caps, dict):
            if isinstance(caps.get("max_table_rows"), int):
                opts["max_table_rows"] = min(
                    int(opts["max_table_rows"]), int(caps["max_table_rows"])
                )
            if isinstance(caps.get("max_volcano_points"), int):
                opts["max_volcano_points"] = min(
                    int(opts["max_volcano_points"]), int(caps["max_volcano_points"])
                )
            if isinstance(caps.get("max_heatmap_genes"), int):
                opts["max_heatmap_genes"] = min(
                    int(opts["max_heatmap_genes"]), int(caps["max_heatmap_genes"])
                )
            if isinstance(caps.get("max_table_rows"), int):
                opts["max_geneset_heatmap_rows"] = min(
                    int(opts["max_geneset_heatmap_rows"]),
                    int(caps["max_table_rows"]),
                )
    ctx = _redaction_ctx
    if ctx is None:
        ctx = RedactionContext.from_config(
            root, config, explicit=redaction, share=share, redact=redact
        )
    with locale_context(resolved_locale):
        builder = DashboardBuilder(
            root, results_abs, plan, opts, created=created,
            large_dataset_state=large_dataset_state,
        )
        payload = builder.build()
        if ctx.enabled:
            payload = ctx.redact_obj(payload)
            payload["redaction"] = ctx.metadata()
        meta = locale_metadata(resolved_locale)
        payload.update(meta)
        payload["localization"] = meta
        return payload


def write_dashboard(
    manifest_path,
    *,
    html_path=None,
    data_path=None,
    root=None,
    results_dir=None,
    plan=None,
    options=None,
    created=None,
    template_path=None,
    split_files=False,
    chunk_min_chars=None,
    locale=None,
    redaction=None,
    config=None,
    share=False,
    redact=False,
):
    """Generate dashboard.html/data.json/manifest atomically.

    Default mode embeds the data and gzip+base64 table chunks into the HTML and
    keeps the complete structured ``dashboard_data.json`` (backward-compatible
    offline file:// contract).  ``split_files=True`` writes table chunks as
    separate ``dashboard_chunks/*.js`` files loaded with classic relative
    ``<script src>`` tags (still file:// compatible) and stages table rows only
    once: ``dashboard_data.json`` references the chunk files instead of
    duplicating every row.
    """
    root = _default_root(root)
    manifest_path = Path(manifest_path)
    out_dir = manifest_path.parent
    html_path = Path(html_path) if html_path is not None else out_dir / DASHBOARD_HTML_NAME
    data_path = Path(data_path) if data_path is not None else out_dir / DASHBOARD_DATA_NAME
    if results_dir is None:
        results_dir = (plan or {}).get("results_dir", "results") or "results"
    results_path = Path(str(results_dir))
    results_abs = results_path if results_path.is_absolute() else root / results_path
    if plan is None:
        plan_file = results_abs / "analysis_plan.json"
        plan_obj, err = _read_json(plan_file)
        if err is not None or not isinstance(plan_obj, dict):
            raise ValueError(f"cannot load analysis plan {plan_file}: {err or 'not an object'}")
        plan = plan_obj
    resolved_locale = _resolve_dashboard_locale(plan, options, locale)
    redaction_ctx = RedactionContext.from_config(
        root, config, explicit=redaction, share=share, redact=redact
    )
    payload = build_dashboard_payload(
        root, results_abs, plan, options=options, created=created,
        locale=resolved_locale, config=config, _redaction_ctx=redaction_ctx,
    )
    template = Path(template_path) if template_path is not None else (
        _SCRIPTS_DIR / DASHBOARD_TEMPLATE_NAME
    )
    with locale_context(resolved_locale):
        template_text = localize_placeholders(
            template.read_text(encoding="utf-8"), resolved_locale
        )
        static_html = _render_static_fallback(payload)

    def _rel_out(p):
        try:
            rel = os.path.relpath(str(Path(p).resolve()), str(out_dir.resolve()))
        except Exception:
            rel = Path(p).name
        rel = rel.replace("\\", "/")
        if rel.startswith("../") or rel == "..":
            rel = Path(p).name
        return rel

    split = bool(split_files)
    html_payload, table_chunks = _prepare_dashboard_html_payload(
        payload, chunk_min_chars=(0 if split else chunk_min_chars)
    )
    chunk_files = []
    chunk_by_idx = {}
    if split and table_chunks:
        chunk_dir = Path(html_path).parent / "dashboard_chunks"
        chunk_dir.mkdir(parents=True, exist_ok=True)
        chunked_tables = [
            (t.get("_chunk"), tid)
            for tid, t in (html_payload.get("tables") or {}).items()
            if isinstance(t, dict) and t.get("_chunk") is not None
        ]
        table_by_idx = {int(idx): tid for idx, tid in chunked_tables}
        for idx, chunk_b64 in enumerate(table_chunks):
            name = f"dashboard_table_{idx:05d}.js"
            cpath = chunk_dir / name
            js_text = (
                "window.__RTRANS_DASHBOARD_TABLE_CHUNKS__ = "
                "window.__RTRANS_DASHBOARD_TABLE_CHUNKS__ || {};\n"
                f"window.__RTRANS_DASHBOARD_TABLE_CHUNKS__[{idx}] = "
                f"\"{chunk_b64}\";\n"
            )
            _atomic_write_text(cpath, js_text)
            rel = _rel_out(cpath)
            chunk_files.append(rel)
            chunk_by_idx[idx] = {
                "file": rel,
                "size": cpath.stat().st_size,
                "table_id": table_by_idx.get(idx),
            }
        table_chunk_scripts = "\n".join(
            f'<script src="{_html_text(chunk_by_idx[idx]["file"])}"></script>\n'
            f'<script type="application/octet-stream" class="dashboard-table-chunk" '
            f'id="dashboard-table-chunk-{idx}" data-table-chunk="{idx}" '
            f'data-encoding="gzip+base64" '
            f'data-external="{_html_text(chunk_by_idx[idx]["file"])}"></script>'
            for idx in range(len(table_chunks))
        )
    else:
        table_chunk_scripts = "\n".join(
            f'<script type="application/octet-stream" class="dashboard-table-chunk" '
            f'id="dashboard-table-chunk-{idx}" data-table-chunk="{idx}" '
            f'data-encoding="gzip+base64">{chunk_b64}</script>'
            for idx, chunk_b64 in enumerate(table_chunks)
        )
    values = {
        "TITLE": html.escape(
            f"{payload.get('title') or 'RTrans results dashboard'}"
            + (f" — {payload['organism'].get('code')}"
               if (payload.get("organism") or {}).get("code") else "")
        ),
        "STATIC_HTML": static_html,
        "DATA_JSON": _json_for_html_script(html_payload),
        "TABLE_CHUNKS": table_chunk_scripts,
    }
    html_text = re.sub(
        r"__(TITLE|STATIC_HTML|DATA_JSON|TABLE_CHUNKS)__",
        lambda m: values[m.group(1)],
        template_text,
    )
    if redaction_ctx.enabled:
        html_text = redaction_ctx.redact_html(html_text)

    if split:
        staged_tables = {}
        for tid, table in (payload.get("tables") or {}).items():
            if not isinstance(table, dict):
                staged_tables[tid] = table
                continue
            chunked = (html_payload.get("tables") or {}).get(tid) or {}
            idx = chunked.get("_chunk") if isinstance(chunked, dict) else None
            if idx is not None and int(idx) in chunk_by_idx:
                tcopy = dict(table)
                tcopy["rows"] = []
                tcopy["_rows_loaded"] = False
                tcopy["_rows_count"] = len(table.get("rows") or [])
                tcopy["_chunk"] = int(idx)
                tcopy["_chunk_file"] = chunk_by_idx[int(idx)]["file"]
                tcopy["_chunk_encoding"] = "gzip+base64"
                staged_tables[tid] = tcopy
            else:
                staged_tables[tid] = table
        data_payload = dict(payload)
        data_payload["tables"] = staged_tables
        data_payload["payload_format"] = "staged-split-v1"
        data_payload["chunk_files"] = [chunk_by_idx[i]["file"] for i in sorted(chunk_by_idx)]
        data_payload["chunk_index"] = {
            str(i): {"table_id": chunk_by_idx[i]["table_id"],
                     "file": chunk_by_idx[i]["file"]}
            for i in sorted(chunk_by_idx)
        }
        data_written = data_payload
    else:
        data_written = payload

    _atomic_write_text(html_path, html_text)
    _atomic_write_json_stream(data_path, data_written)

    ld_manifest_state = resolve_state_for_reporting(
        plan=plan, config=config, root=root
    )
    html_rel = _rel_out(html_path)
    data_rel = _rel_out(data_path)
    files = [html_rel, data_rel] + list(chunk_files)
    file_sizes = {
        html_rel: Path(html_path).stat().st_size,
        data_rel: Path(data_path).stat().st_size,
    }
    for info in chunk_by_idx.values():
        file_sizes[info["file"]] = info["size"]
    html_main_json = _json_for_html_script(html_payload)
    manifest = {
        "step": "dashboard",
        "model": None,
        "schema_version": DASHBOARD_SCHEMA_VERSION,
        "created": payload["generated_at"],
        "input_mode": payload.get("input_mode"),
        "locale": resolved_locale,
        "locale_version": catalog_version(resolved_locale),
        "locale_catalog": catalog_relpath(resolved_locale),
        "localization": locale_metadata(resolved_locale),
        "redaction": redaction_ctx.metadata(),
        "status": payload["overview"]["status"],
        "files": files,
        "file_sizes": file_sizes,
        "n_models": payload["overview"]["n_models"],
        "n_inferential": payload["overview"]["n_inferential"],
        "n_descriptive": payload["overview"]["n_descriptive"],
        "n_unavailable": payload["overview"]["n_unavailable"],
        "n_tables": len(payload.get("tables") or {}),
        "n_gene_search_genes": (payload.get("gene_search") or {}).get("n_genes", 0),
        "gene_search_status": (payload.get("gene_search") or {}).get("status"),
        "options": payload["options"],
        "data_caps": payload["data_caps"],
        "truncation": payload.get("truncation"),
        **(
            {"large_dataset": payload["large_dataset"]}
            if "large_dataset" in payload else {
                **(
                    {
                        "large_dataset": large_dataset_manifest_block(
                            ld_manifest_state, []
                        )
                    }
                    if state_is_configured(ld_manifest_state) else {}
                )
            }
        ),
        "payload": {
            "mode": "split_files" if split else "inline",
            "table_chunk_count": len(table_chunks),
            "table_chunks_external": bool(split and chunk_files),
            "table_chunk_files": list(chunk_files),
            "table_chunk_bytes": sum(info["size"] for info in chunk_by_idx.values()),
            "embedded_main_json_bytes": len(html_main_json.encode("utf-8")),
            "html_bytes": file_sizes[html_rel],
            "data_json_bytes": file_sizes[data_rel],
            "static_fallback_bytes": len(static_html.encode("utf-8")),
            "rows_staged_once": bool(split),
            "data_json_format": "staged-split-v1" if split else "full",
        },
        "model_statuses": {
            m["slug"]: m.get("status") for m in payload.get("models") or []
        },
        "section_statuses": {
            sid: (payload.get(sid) or {}).get("status")
            for sid in ("qc", "cross_model", "annotation_coverage", "wgcna", "summaries")
        },
        "inputs": payload.get("inputs_read") or [],
        "issues": payload["overview"]["issues"],
        "caveats": payload.get("caveats") or [],
    }
    manifest_text = json.dumps(
        manifest, ensure_ascii=False, indent=2, sort_keys=False, allow_nan=False
    ) + "\n"
    _atomic_write_text(manifest_path, manifest_text)
    return {
        "manifest": manifest,
        "payload": payload,
        "data_payload": data_written,
        "manifest_path": str(manifest_path),
        "html_path": str(html_path),
        "data_path": str(data_path),
        "html_text": html_text,
        "data_text": None,
        "chunk_files": list(chunk_files),
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Build the offline interactive RTrans results dashboard"
    )
    ap.add_argument("--root", default=None, help="Project root")
    ap.add_argument("--results-dir", default=None,
                    help="Results directory (default: results_dir from plan/config)")
    ap.add_argument("--config", default=None,
                    help="Config YAML: build analysis plan in memory")
    ap.add_argument("--plan", default=None,
                    help="Existing analysis_plan.json (default: <results>/analysis_plan.json)")
    ap.add_argument("--out-dir", default=None,
                    help="Output directory (default: <results>/dashboard)")
    ap.add_argument("--created", default=None,
                    help="Override generated_at timestamp (reproducible tests)")
    ap.add_argument("--split-files", action="store_true",
                    help="Stage table chunks as separate dashboard_chunks/*.js files "
                         "(file:// compatible; avoids duplicating table rows in "
                         "dashboard_data.json)")
    ap.add_argument("--locale", default=None,
                    help="UI language: en (default) or ru")
    ap.add_argument("--redact", action="store_true",
                    help="Enable sensitive-metadata redaction for report copies")
    ap.add_argument("--share", action="store_true",
                    help="Alias for --redact (shareable report mode)")
    args = ap.parse_args(argv)
    root = Path(args.root).resolve() if args.root else _default_root()
    plan = None
    results_dir = args.results_dir
    locale = normalize_locale(args.locale) if args.locale else None
    cfg = {}
    if args.config:
        try:
            import yaml
            cfg = yaml.safe_load(
                (Path(args.config) if Path(args.config).is_absolute()
                 else Path.cwd() / args.config).read_text(encoding="utf-8")
            ) or {}
            locale = resolve_locale(cfg, args.locale)
            from analysis_plan import build_analysis_plan
            plan = build_analysis_plan(cfg, root)
            results_dir = results_dir or cfg.get("results_dir", "results")
        except Exception as exc:
            print(f"error: cannot build plan from config: {exc}", file=sys.stderr)
            return 1
    else:
        if args.plan:
            plan_path = Path(args.plan)
        else:
            rdir = results_dir or "results"
            rp = Path(rdir)
            base = rp if rp.is_absolute() else root / rp
            plan_path = base / "analysis_plan.json"
        plan, err = _read_json(plan_path)
        if err is not None or not isinstance(plan, dict):
            print(f"error: cannot load analysis plan {plan_path}: {err}", file=sys.stderr)
            return 1
        results_dir = results_dir or plan.get("results_dir", "results")
        cfg = {"samples": (plan.get("inputs") or {}).get("samples")}
    rdir = Path(str(results_dir or "results"))
    results_abs = rdir if rdir.is_absolute() else root / rdir
    out_dir = Path(args.out_dir) if args.out_dir else results_abs / DASHBOARD_DIRNAME
    try:
        result = write_dashboard(
            out_dir / DASHBOARD_MANIFEST_NAME,
            html_path=out_dir / DASHBOARD_HTML_NAME,
            data_path=out_dir / DASHBOARD_DATA_NAME,
            root=root,
            results_dir=results_abs,
            plan=plan,
            created=args.created,
            split_files=args.split_files,
            locale=locale,
            config=cfg,
            redact=args.redact,
            share=args.share,
        )
    except Exception as exc:
        print(f"error: dashboard generation failed: {exc}", file=sys.stderr)
        return 1
    m = result["manifest"]
    print(
        f"Wrote {result['html_path']} ({m['file_sizes'][Path(result['html_path']).name]} bytes), "
        f"{result['data_path']} and {result['manifest_path']} "
        f"(status={m['status']}, models={m['n_models']}, issues={len(m['issues'])})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
