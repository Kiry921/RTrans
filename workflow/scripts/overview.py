"""Offline experiment overview report: findings, gene families and navigation.

Reads ONLY manifest-declared, active files (analysis plan, per-model
``modern_de.manifest.json``, ``gene_lookup``, ``gene_families``, ``qc``,
``cross_model`` and ``annotation_coverage`` manifests and the files those
manifests declare).  Never scans arbitrary directories and never uses the
network.

Outputs (``results/overview/`` by default, plus ``results/index.html``):
  * overview.manifest.json  machine-readable status/sources/limits/truncation
  * overview_data.json      compact payload embedded in HTML
  * findings.tsv            flat findings table
  * findings.json           structured findings + summary counts
  * family_summary.tsv      per-family summary (all family sources)
  * index.html              self-contained offline report (inline CSS/JS,
                            works from file://, <noscript> static tables)

Scientific/contract rules:
  * biology findings are built from inferential DE models only
    (``model_class == "inferential"``); descriptive two-sample models
    (``two_sample_log2fc_only``) are shown in the models table and never
    produce significance/top findings, even if a source row carries numbers;
  * methods inside a model are de-duplicated by priority
    ``deseq2_apeglm > deseq2_mle > limma_voom > limma_trend`` (other keys by
    name); evidence keeps every method;
  * NA/empty values are never zero-filled; missing/disabled sources produce
    explicit statuses/warnings/findings;
  * family candidates are annotation-based counts without new statistical
    tests; family size/composition caveat is always recorded;
  * every cap/truncation is explicit in manifest ``limits``/``truncation``
    and reported as ``truncation_note`` findings.
"""

from __future__ import annotations

import argparse
import base64
import copy
import csv
import hashlib
import html
import json
import math
import os
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from rtrans_core.io import (  # noqa: E402
    atomic_write_json as _atomic_write_json_core,
    atomic_write_text as _atomic_write_text_core,
    read_json_result as _read_json_result,
)
from rtrans_core.paths import safe_relative_path  # noqa: E402
from rtrans_core.text import html_escape as _core_html_escape  # noqa: E402
from i18n import (  # noqa: E402
    R as _R,
    catalog_relpath,
    catalog_version,
    format_datetime,
    format_int,
    locale_context,
    locale_metadata,
    localize_placeholders,
    resolve_locale,
)
from report_redaction import RedactionContext  # noqa: E402
from de_method_registry import (  # noqa: E402
    correlation_method_specs as _de_correlation_method_specs,
    descriptive_keys,
    is_correlation_key as _de_is_correlation_key,
    label_for as _de_method_label,
    priority_map as _de_method_priority_map,
)
from large_dataset import (  # noqa: E402
    large_dataset_manifest_block,
    make_record,
    resolve_state_for_reporting,
    state_is_active,
    state_is_configured,
)

OVERVIEW_SCHEMA_VERSION = 1
OVERVIEW_TEMPLATE_NAME = "overview_template.html"
OVERVIEW_DIRNAME = "overview"
OVERVIEW_HTML_NAME = "index.html"
STATIC_MAX_FINDINGS = 100

DEFAULT_OVERVIEW_OPTIONS = {
    "padj_threshold": 0.05,
    "lfc_threshold": 1.0,
    "min_models": 2,
    "max_gene_findings": 200,
    "max_family_findings": 100,
    "max_qc_findings": 200,
    "max_families_embedded": 2000,
    "max_family_members_embedded": 50000,
}

FINDINGS_TSV_COLUMNS = [
    "finding_id",
    "finding_type",
    "severity",
    "subject_type",
    "subject_id",
    "label",
    "models",
    "evidence_json",
    "caveat",
    "source_kind",
    "source_file",
    "deep_link",
]
FAMILY_SUMMARY_COLUMNS = [
    "family_source",
    "family_id",
    "family_name",
    "family_source_version",
    "n_genes_total",
    "n_genes_measured",
    "n_genes_with_de",
    "n_significant_genes",
    "n_models_with_significant",
    "models_significant",
    "top_genes",
]

_MISSING_TOKENS = {"", "NA", "N/A", "NAN", "NULL", "NONE", "NA_CHARACTER"}
# Method priority and descriptive-method identity come from the canonical
# DE method registry (issue #75).
_METHOD_PRIORITY = _de_method_priority_map()
_DESCRIPTIVE_METHOD_KEYS = descriptive_keys()
_DESCRIPTIVE_METHOD_KEY = (
    _DESCRIPTIVE_METHOD_KEYS[0] if _DESCRIPTIVE_METHOD_KEYS else "two_sample_log2fc_only"
)
_DESCRIPTIVE_METHOD_LABEL = (
    _de_method_label(_DESCRIPTIVE_METHOD_KEY) or "descriptive two-sample log2FC (no p-values)"
)
_SEVERITY_RANK = {"error": 0, "warning": 1, "notable": 2, "info": 3}
_TYPE_ORDER = {
    "shared_hit": 0,
    "robust_hit": 1,
    "method_disagreement": 2,
    "top_effect": 3,
    "family_candidate": 4,
    "design_warning": 5,
    "qc_warning": 6,
    "comparability_issue": 7,
    "annotation_gap": 8,
    "model_unavailable": 9,
    "family_source_unavailable": 10,
    "missing_or_skipped_source": 11,
    "truncation_note": 12,
}


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------
def _clean(value):
    if value is None:
        return None
    s = str(value).strip()
    if s.upper() in _MISSING_TOKENS:
        return None
    return s


def _parse_number(value):
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        f = float(value)
        return f if math.isfinite(f) else None
    s = str(value).strip()
    if s.upper() in _MISSING_TOKENS:
        return None
    try:
        f = float(s)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _num(value):
    return _parse_number(value)


def _opt_int(value):
    f = _parse_number(value)
    if f is None:
        return None
    if not float(f).is_integer():
        return None
    return int(f)


def _parse_bool(value):
    if isinstance(value, bool):
        return value
    if value is None:
        return None
    s = str(value).strip().lower()
    if s in ("true", "1", "yes", "t"):
        return True
    if s in ("false", "0", "no", "f"):
        return False
    return None


def _fmt_num(value, digits=12):
    if value is None or isinstance(value, bool):
        return "NA"
    try:
        f = float(value)
    except Exception:
        return "NA"
    if not math.isfinite(f):
        return "NA"
    return format(f, f".{digits}g")


def _write_tsv(path, columns, rows):
    def _cell(v):
        if v is None:
            return "NA"
        if isinstance(v, bool):
            return "TRUE" if v else "FALSE"
        if isinstance(v, float):
            return _fmt_num(v)
        if isinstance(v, (dict, list, tuple)):
            v = json.dumps(v, ensure_ascii=False, sort_keys=True, default=str)
        return str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")

    lines = ["\t".join(_cell(c) for c in columns)]
    for row in rows:
        vals = [row.get(col) if isinstance(row, dict) else None for col in columns]
        lines.append("\t".join(_cell(v) for v in vals))
    return _atomic_write_text(path, "\n".join(lines) + "\n")


def _atomic_write_text(path, text):
    return _atomic_write_text_core(path, text)


def _atomic_write_json(path, payload, *, compact=True):
    if compact:
        return _atomic_write_json_core(
            path,
            payload,
            indent=None,
            sort_keys=False,
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
        )
    return _atomic_write_json_core(
        path, payload, indent=2, sort_keys=False, ensure_ascii=False, allow_nan=False
    )


def _read_tsv_rows(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return [], []
        fields = [str(f).strip() for f in reader.fieldnames]
        rows = []
        for raw in reader:
            if raw is None:
                continue
            row = {}
            for key, value in raw.items():
                if key is None:
                    continue
                row[str(key).strip()] = value
            rows.append(row)
    return fields, rows


def _read_json_file(path):
    p = Path(path)
    if not p.exists() or not p.is_file():
        return None, "file not found"
    obj, err = _read_json_result(p)
    if err is not None:
        return None, f"cannot parse JSON: {err}"
    if not isinstance(obj, dict):
        return None, "JSON root is not an object"
    return obj, None


def _rel_display(path, root):
    if path is None:
        return None
    p = Path(str(path))
    root = Path(str(root))
    try:
        if not p.is_absolute():
            p = root / p
        return p.resolve().relative_to(root.resolve()).as_posix()
    except Exception:
        try:
            return p.resolve().as_posix()
        except Exception:
            return p.as_posix().replace("\\", "/")


def _rel_url(base_dir, target):
    try:
        rel = os.path.relpath(str(target), str(base_dir))
    except Exception:
        rel = str(target)
    return rel.replace("\\", "/")


def _resolve_path(root, path):
    p = Path(str(path))
    return p if p.is_absolute() else Path(root) / p


def _html_text(value):
    return _core_html_escape(value, na="", quote=True)


def _json_for_html_script(payload):
    text = json.dumps(payload, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    return (
        text.replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _clean_output_dir(out_dir):
    out_dir = Path(out_dir)
    if not out_dir.exists():
        return
    for child in out_dir.iterdir():
        if child.name in (".gitkeep",):
            continue
        if child.is_dir():
            shutil.rmtree(child)
        else:
            child.unlink()


def family_anchor(family_source, family_id):
    """Stable 12-hex anchor shared with gene_lookup family links."""
    key = f"{family_source}\x1f{family_id}".encode("utf-8")
    return hashlib.sha1(key).hexdigest()[:12]


def _finding_id(finding_type, subject_type, subject_id, discriminator=None):
    key_obj = {
        "type": str(finding_type),
        "subject_type": str(subject_type),
        "subject_id": str(subject_id),
        "discriminator": discriminator if isinstance(discriminator, dict) else {},
    }
    raw = json.dumps(
        key_obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"), default=str
    )
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()[:16]


def _map_severity(raw, default="warning"):
    s = str(raw or "").strip().lower()
    if s in ("error", "critical", "fatal", "fail", "failed"):
        return "error"
    if s in ("warning", "warn"):
        return "warning"
    if s in ("info", "information", "note", "ok"):
        return "info"
    if s in ("notable",):
        return "notable"
    return default


def _source_status_ok(status):
    s = str(status or "").strip().lower()
    return s.startswith("ok") or s in ("available", "cached", "success", "measured")


def _method_sort_key(method_key):
    mk = str(method_key or "")
    if mk in _METHOD_PRIORITY:
        return (0, _METHOD_PRIORITY[mk], mk)
    return (1, 999, mk)


def _direction_from_lfc(lfc):
    if lfc is None or isinstance(lfc, bool):
        return None
    try:
        f = float(lfc)
    except Exception:
        return None
    if not math.isfinite(f):
        return None
    if f > 0:
        return "up"
    if f < 0:
        return "down"
    return "zero"


def _direction_info(manifest):
    contrast = manifest.get("contrast")
    if isinstance(contrast, dict):
        f = _clean(contrast.get("factor"))
        num = _clean(contrast.get("numerator"))
        den = _clean(contrast.get("denominator"))
        if f and num and den:
            return f"{f}:{num}_vs_{den}", "manifest.contrast"
    tsg = manifest.get("two_sample_groups")
    if isinstance(tsg, dict):
        num = _clean(tsg.get("numerator"))
        den = _clean(tsg.get("denominator"))
        if num and den:
            return f"two_sample:{num}_vs_{den}", "manifest.two_sample_groups"
    for key in ("limma_effect", "coefficient", "deseq2_coefficient", "effect_description"):
        val = _clean(manifest.get(key))
        if val:
            return val, f"manifest.{key}"
    return "", ""


def normalize_overview_options(raw=None, warnings=None):
    """Validate/normalize ``overview`` options; invalid values fall back to defaults."""
    opts = dict(DEFAULT_OVERVIEW_OPTIONS)
    if raw is None:
        return opts
    if not isinstance(raw, dict):
        if warnings is not None:
            warnings.append(
                {
                    "code": "invalid_overview_options",
                    "target": "overview",
                    "message": "`overview` options must be a mapping; using defaults",
                }
            )
        return opts
    allowed = set(DEFAULT_OVERVIEW_OPTIONS)
    for key in raw:
        if key not in allowed and warnings is not None:
            warnings.append(
                {
                    "code": "unknown_overview_option",
                    "target": f"overview.{key}",
                    "message": f"unknown `overview` option {key!r} ignored (using defaults for known keys)",
                }
            )
    for key in allowed:
        if key not in raw:
            continue
        val = raw.get(key)
        if key in ("padj_threshold", "lfc_threshold"):
            ok = (
                not isinstance(val, bool)
                and isinstance(val, (int, float))
                and math.isfinite(float(val))
            )
            if ok:
                f = float(val)
                if key == "padj_threshold":
                    ok = 0 < f <= 1
                else:
                    ok = f >= 0
            if ok:
                opts[key] = float(val)
            elif warnings is not None:
                warnings.append(
                    {
                        "code": "invalid_overview_option",
                        "target": f"overview.{key}",
                        "message": (
                            f"invalid `overview.{key}` value {val!r}; using default "
                            f"{DEFAULT_OVERVIEW_OPTIONS[key]!r}"
                        ),
                    }
                )
        else:
            ok = not isinstance(val, bool) and isinstance(val, int)
            if ok:
                if key == "min_models":
                    ok = val >= 1
                else:
                    ok = val >= 0
            if ok:
                opts[key] = int(val)
            elif warnings is not None:
                warnings.append(
                    {
                        "code": "invalid_overview_option",
                        "target": f"overview.{key}",
                        "message": (
                            f"invalid `overview.{key}` value {val!r}; using default "
                            f"{DEFAULT_OVERVIEW_OPTIONS[key]!r}"
                        ),
                    }
                )
    return opts


def _blank_model(slug, name, manifest_path_rel=None):
    return {
        "slug": slug,
        "name": name,
        "model_class": "unavailable",
        "model_class_source": "manifest",
        "status": "unavailable",
        "status_detail": None,
        "manifest_path": manifest_path_rel,
        "manifest_status": "missing",
        "method": None,
        "method_key": None,
        "method_label": None,
        "effect_description": None,
        "design_formula": None,
        "direction": None,
        "direction_verified": False,
        "n_samples_used": None,
        "n_genes_tested": None,
        "n_genes_with_de": 0,
        "n_genes_inferential_de": 0,
        "n_significant_genes": 0,
        "n_descriptive_genes": 0,
        "n_correlation_genes": 0,
        "comparability_status": None,
        "cross_model_model_class": None,
        "report_href": None,
        "report_status": None,
        "descriptive_note": None,
        "correlation_note": None,
        "correlation": None,
    }


def _empty_gene_data():
    return {
        "loaded": False,
        "native_loaded": False,
        "fallback_loaded": False,
        "symbols": {},
        "universe": set(),
        "universe_gene_index": set(),
        "universe_de": set(),
        "stats": {},
        "de_genes": set(),
        "model_de_genes": {},
        "model_inferential_genes": {},
        "model_significant_genes": {},
        "descriptive_rows_by_model": {},
        "descriptive_genes_by_model": {},
        "correlation_rows_by_model": {},
        "correlation_genes_by_model": {},
        "agreement_rows": [],
        "agreement_fields": [],
        "consensus": {},
        "consensus_models": {},
        "gene_index_count": 0,
        "annotation_count": 0,
        "skipped_non_ok_rows": 0,
        "duplicate_method_rows": 0,
    }


def _normalize_family_sources(raw):
    out = []
    if not isinstance(raw, list):
        return out
    for item in raw:
        if isinstance(item, dict):
            warns = item.get("warnings")
            if warns is None:
                warns = []
            elif not isinstance(warns, list):
                warns = [warns]
            out.append(
                {
                    "source": _clean(item.get("source")) or "unknown",
                    "status": _clean(item.get("status")) or "unknown",
                    "status_detail": _clean(item.get("status_detail")),
                    "source_version": _clean(item.get("source_version")),
                    "source_url": _clean(item.get("source_url")),
                    "fetched_at": _clean(item.get("fetched_at")),
                    "sha256": _clean(item.get("sha256")),
                    "n_families": _opt_int(item.get("n_families")),
                    "n_memberships": _opt_int(item.get("n_memberships")),
                    "n_genes": _opt_int(item.get("n_genes")),
                    "n_unmapped_members": _opt_int(item.get("n_unmapped_members")),
                    "warnings": warns,
                }
            )
        elif isinstance(item, str) and item.strip():
            out.append(
                {
                    "source": item.strip(),
                    "status": "unknown",
                    "status_detail": None,
                    "source_version": None,
                    "source_url": None,
                    "fetched_at": None,
                    "sha256": None,
                    "n_families": None,
                    "n_memberships": None,
                    "n_genes": None,
                    "n_unmapped_members": None,
                    "warnings": [],
                }
            )
    return out


class OverviewBuilder:
    def __init__(
        self,
        root,
        results_abs,
        out_abs,
        html_abs,
        config,
        plan_arg,
        options_arg,
        created,
        locale=None,
        redaction=None,
        share=False,
        redact=False,
    ):
        self.root = root
        self.results_abs = results_abs
        self.out_abs = out_abs
        self.html_abs = html_abs
        self.config = config if isinstance(config, dict) else {}
        self.locale = resolve_locale(self.config, explicit=locale)
        self.redaction = RedactionContext.from_config(
            root, self.config, explicit=redaction, share=share, redact=redact
        )
        self.plan_arg = plan_arg
        self.options_arg = options_arg
        self.created = created or datetime.now(timezone.utc).replace(microsecond=0).isoformat()
        self.warnings = []
        self.source_files = []
        self.inputs_read = []
        self.degraded = []
        self.options = None
        self.large_dataset_state = {}
        self.plan = {}
        self.plan_status = "unavailable"
        self.plan_status_detail = None
        self.plan_info = {}
        self.organism = {}
        self.input_mode = {}
        self.models = []
        self.models_by_slug = {}
        self.links = []
        self.report_status = []
        self.href_by_id = {}
        self.gene_data = _empty_gene_data()
        self.gene_info = {}
        self.consensus_info = {
            "status": "not_available",
            "source_kind": None,
            "source_file": None,
            "source_manifest": None,
            "n_rows": 0,
            "models": {},
            "caveat": None,
        }
        self.qc_info = {}
        self.qc_rows = []
        self.cross_info = {}
        self.cross_rows = {}
        self.merged_info = {}
        self.merged_summary_rows = []
        self.merged_groups = []
        self.peaks_info = {}
        self.peaks_summary_rows = []
        self.peaks_models = []
        self.ann_info = {}
        self.fam_info = {}
        self.family_summaries = []
        self.family_items = []
        self.families_payload = {}
        self.model_design_warnings = []
        self.truncation = {}
        self.findings = []
        self.findings_summary = {}
        self.caveats = []

    # ------------------------------------------------------------------
    # Input helpers
    # ------------------------------------------------------------------
    def _add_warning(self, code, target, message):
        self.warnings.append(
            {
                "code": str(code),
                "target": str(target) if target is not None else None,
                "message": str(message),
            }
        )

    def _load_manifest_source(self, path, role, *, disabled_reason=None, warning_code=None):
        rel = _rel_display(path, self.root)
        if disabled_reason is not None:
            self.source_files.append(
                {
                    "role": role,
                    "path": rel,
                    "status": "not_available",
                    "reason": disabled_reason,
                }
            )
            return None, "not_available", disabled_reason
        if not path.exists() or not path.is_file():
            reason = "manifest not found"
            self.source_files.append(
                {
                    "role": role,
                    "path": rel,
                    "status": "unavailable",
                    "reason": reason,
                }
            )
            code = warning_code or (re.sub(r"[^0-9A-Za-z]+", "_", role).strip("_") + "_unavailable")
            self._add_warning(code, role, f"{rel}: {reason}")
            return None, "unavailable", reason
        obj, err = _read_json_file(path)
        if err is not None:
            self.source_files.append(
                {
                    "role": role,
                    "path": rel,
                    "status": "error",
                    "reason": err,
                }
            )
            code = warning_code or (re.sub(r"[^0-9A-Za-z]+", "_", role).strip("_") + "_error")
            self._add_warning(code, role, f"{rel}: {err}")
            return None, "error", err
        self.source_files.append(
            {
                "role": role,
                "path": rel,
                "status": "ok",
                "reason": None,
            }
        )
        self.inputs_read.append(rel)
        return obj, "ok", None

    def _load_declared_tsv(
        self, manifest, base_dir, rel, *, role, allow_undeclared=True, warn_if_declared_problem=True
    ):
        rel_norm = str(rel).replace("\\", "/")
        declared = []
        if isinstance(manifest.get("files"), list):
            declared = [str(x).replace("\\", "/") for x in manifest.get("files") or []]
        rel_display = _rel_display(Path(base_dir) / rel_norm, self.root)
        if rel_norm not in declared:
            reason = f"'{rel_norm}' is not declared in the active manifest"
            self.source_files.append(
                {
                    "role": role,
                    "path": rel_display,
                    "status": "not_declared",
                    "reason": reason,
                }
            )
            if not allow_undeclared:
                self._add_warning("declared_file_missing", role, f"{rel_display}: {reason}")
            return None, "not_declared", reason, None
        try:
            safe = safe_relative_path(rel_norm, strip_leading_dot=True)
        except ValueError as exc:
            reason = f"declared file path is unsafe: {exc}"
            self.source_files.append(
                {
                    "role": role,
                    "path": rel_display,
                    "status": "error",
                    "reason": reason,
                }
            )
            self._add_warning("declared_file_unsafe", role, f"{rel_display}: {reason}")
            return None, "error", reason, None
        fp = Path(base_dir) / safe
        if not fp.exists() or not fp.is_file():
            reason = f"declared file '{rel_norm}' is missing on disk"
            self.source_files.append(
                {
                    "role": role,
                    "path": rel_display,
                    "status": "unavailable",
                    "reason": reason,
                }
            )
            if warn_if_declared_problem:
                self._add_warning("declared_file_unavailable", role, f"{rel_display}: {reason}")
            return None, "unavailable", reason, fp
        sizes = manifest.get("file_sizes")
        if isinstance(sizes, dict):
            exp = _num(sizes.get(rel_norm, sizes.get(str(rel))))
            if exp is not None:
                actual = fp.stat().st_size
                if actual != int(exp):
                    reason = (
                        f"declared file '{rel_norm}' changed size "
                        f"({actual} on disk != {int(exp)} recorded in manifest)"
                    )
                    self.source_files.append(
                        {
                            "role": role,
                            "path": rel_display,
                            "status": "error",
                            "reason": reason,
                        }
                    )
                    if warn_if_declared_problem:
                        self._add_warning("declared_file_changed", role, f"{rel_display}: {reason}")
                    return None, "error", reason, fp
        try:
            fields, rows = _read_tsv_rows(fp)
        except Exception as exc:
            reason = f"cannot read {rel_norm}: {exc}"
            self.source_files.append(
                {
                    "role": role,
                    "path": rel_display,
                    "status": "error",
                    "reason": reason,
                }
            )
            if warn_if_declared_problem:
                self._add_warning("declared_file_unreadable", role, f"{rel_display}: {reason}")
            return None, "error", reason, fp
        self.source_files.append(
            {
                "role": role,
                "path": _rel_display(fp, self.root),
                "status": "ok",
                "reason": None,
            }
        )
        self.inputs_read.append(_rel_display(fp, self.root))
        return (fields, rows), "ok", None, fp

    # ------------------------------------------------------------------
    # Plan / options / organism
    # ------------------------------------------------------------------
    def _step_info(self, step_id):
        if not isinstance(self.plan, dict):
            return None
        steps = self.plan.get("steps")
        if not isinstance(steps, dict):
            return None
        st = steps.get(step_id)
        return st if isinstance(st, dict) else None

    def _step_disabled_reason(self, step_id):
        st = self._step_info(step_id)
        if st is None:
            return None
        if st.get("enabled", True) is False:
            sr = st.get("skip_reason")
            if isinstance(sr, dict):
                code = _clean(sr.get("code")) or "disabled"
                detail = _clean(sr.get("detail"))
                return f"step disabled ({code}: {detail})" if detail else f"step disabled ({code})"
            if sr:
                return f"step disabled ({sr})"
            return "step disabled"
        return None

    def _load_plan(self):
        plan = self.plan_arg
        plan_path = self.results_abs / "analysis_plan.json"
        rel_plan = _rel_display(plan_path, self.root)
        if isinstance(plan, dict):
            self.plan = plan
            self.plan_status = "ok"
            self.plan_status_detail = "provided in memory"
            self.source_files.append(
                {
                    "role": "analysis_plan",
                    "path": rel_plan,
                    "status": "ok",
                    "reason": "provided in memory",
                }
            )
        else:
            if plan is not None:
                self._add_warning(
                    "invalid_plan_argument",
                    "analysis_plan",
                    "plan argument is not a JSON object; reading analysis_plan.json",
                )
            if not plan_path.exists() or not plan_path.is_file():
                self.plan = {}
                self.plan_status = "unavailable"
                self.plan_status_detail = f"analysis_plan.json not found: {rel_plan}"
                self.source_files.append(
                    {
                        "role": "analysis_plan",
                        "path": rel_plan,
                        "status": "unavailable",
                        "reason": "analysis_plan.json not found",
                    }
                )
                self._add_warning(
                    "analysis_plan_unavailable", "analysis_plan", self.plan_status_detail
                )
                self.degraded.append(self.plan_status_detail)
            else:
                obj, err = _read_json_file(plan_path)
                if err is not None:
                    self.plan = {}
                    self.plan_status = "error"
                    self.plan_status_detail = f"cannot parse analysis_plan.json: {err}"
                    self.source_files.append(
                        {
                            "role": "analysis_plan",
                            "path": rel_plan,
                            "status": "error",
                            "reason": err,
                        }
                    )
                    self._add_warning(
                        "analysis_plan_error", "analysis_plan", self.plan_status_detail
                    )
                    self.degraded.append(self.plan_status_detail)
                else:
                    self.plan = obj
                    self.plan_status = "ok"
                    self.plan_status_detail = "ok"
                    self.source_files.append(
                        {
                            "role": "analysis_plan",
                            "path": rel_plan,
                            "status": "ok",
                            "reason": None,
                        }
                    )
                    self.inputs_read.append(rel_plan)
        # organism
        org = {}
        if isinstance(self.plan.get("organism"), dict):
            org = dict(self.plan.get("organism"))
        elif isinstance(self.config.get("organism"), dict):
            org = dict(self.config.get("organism"))
        else:
            code = _clean(self.config.get("organism")) or _clean(self.config.get("species"))
            if code:
                org = {"code": code, "profile_key": code}
        self.organism = org
        if isinstance(self.plan.get("input_mode"), dict):
            self.input_mode = copy.deepcopy(self.plan.get("input_mode"))
        # options: explicit argument > config.overview > plan.inputs.overview
        raw_opts = None
        if self.options_arg is not None:
            raw_opts = self.options_arg
        elif "overview" in self.config:
            raw_opts = self.config.get("overview")
        else:
            inputs = self.plan.get("inputs")
            if isinstance(inputs, dict) and "overview" in inputs:
                raw_opts = inputs.get("overview")
        self.options = normalize_overview_options(raw_opts, self.warnings)
        self.large_dataset_state = resolve_state_for_reporting(
            plan=self.plan, config=self.config, root=self.root
        )
        if state_is_active(self.large_dataset_state):
            caps = self.large_dataset_state.get("caps") or {}
            if isinstance(caps, dict):
                if isinstance(caps.get("max_findings"), int):
                    for key in (
                        "max_gene_findings",
                        "max_family_findings",
                        "max_qc_findings",
                    ):
                        self.options[key] = min(
                            int(self.options[key]), int(caps["max_findings"])
                        )
                if isinstance(caps.get("max_families_embedded"), int):
                    self.options["max_families_embedded"] = min(
                        int(self.options["max_families_embedded"]),
                        int(caps["max_families_embedded"]),
                    )
                if isinstance(caps.get("max_family_members_embedded"), int):
                    self.options["max_family_members_embedded"] = min(
                        int(self.options["max_family_members_embedded"]),
                        int(caps["max_family_members_embedded"]),
                    )
        self.plan_info = self._build_plan_info()

    def _build_plan_info(self):
        steps = []
        if isinstance(self.plan.get("steps"), dict):
            for sid, st in self.plan.get("steps").items():
                if not isinstance(st, dict):
                    continue
                sr = st.get("skip_reason")
                skip_code = None
                skip_detail = None
                if isinstance(sr, dict):
                    skip_code = _clean(sr.get("code"))
                    skip_detail = _clean(sr.get("detail"))
                elif sr is not None:
                    skip_code = _clean(sr)
                steps.append(
                    {
                        "id": sid,
                        "enabled": bool(st.get("enabled", True)),
                        "applicable": st.get("applicable", True),
                        "kind": _clean(st.get("kind")),
                        "scope": _clean(st.get("scope")),
                        "skip_reason": sr,
                        "skip_code": skip_code,
                        "skip_detail": skip_detail,
                    }
                )
        enabled = [s["id"] for s in steps if s["enabled"]]
        disabled = [s for s in steps if not s["enabled"]]
        return {
            "status": self.plan_status,
            "status_detail": self.plan_status_detail,
            "source": _rel_display(self.results_abs / "analysis_plan.json", self.root),
            "n_steps": len(steps),
            "enabled_steps": enabled,
            "disabled_steps": disabled,
            "steps": steps,
        }

    # ------------------------------------------------------------------
    # Models
    # ------------------------------------------------------------------
    def _load_models(self):
        raw_models = None
        if isinstance(self.plan.get("models"), list):
            raw_models = self.plan.get("models")
        elif isinstance(self.config.get("models"), list):
            raw_models = self.config.get("models")
        entries = []
        seen = set()
        for m in raw_models or []:
            if isinstance(m, dict):
                name = _clean(m.get("name")) or _clean(m.get("slug")) or "?"
                slug = _clean(m.get("slug")) or name
                cls_hint = (_clean(m.get("model_class")) or "").lower()
            elif isinstance(m, str) and m.strip():
                name = slug = m.strip()
                cls_hint = ""
            else:
                continue
            if slug in seen:
                continue
            seen.add(slug)
            entries.append(
                {
                    "name": name,
                    "slug": slug,
                    "model_class": cls_hint if cls_hint in ("inferential", "descriptive") else None,
                }
            )
        expected = self.plan.get("expected_outputs")
        model_manifests = expected.get("model_manifests") if isinstance(expected, dict) else None
        if not entries and isinstance(model_manifests, dict):
            for slug in model_manifests:
                if isinstance(slug, str) and slug.strip() and slug not in seen:
                    entries.append({"name": slug, "slug": slug})
                    seen.add(slug)
        if not entries and isinstance(self.plan.get("model_slugs"), list):
            for slug in self.plan.get("model_slugs"):
                if isinstance(slug, str) and slug.strip() and slug not in seen:
                    entries.append({"name": slug, "slug": slug})
                    seen.add(slug)
        modern_disabled = self._step_disabled_reason("modern_de")
        for entry in entries:
            slug, name = entry["slug"], entry["name"]
            rel = None
            if isinstance(model_manifests, dict) and isinstance(model_manifests.get(slug), dict):
                rel = _clean(model_manifests[slug].get("modern"))
            if not rel:
                rel = f"models/{slug}/modern/modern_de.manifest.json"
            try:
                rel_safe = safe_relative_path(str(rel).replace("\\", "/"), strip_leading_dot=True)
            except ValueError:
                rel_safe = f"models/{slug}/modern/modern_de.manifest.json"
                self._add_warning(
                    "unsafe_model_manifest_path",
                    slug,
                    f"unsafe model manifest path {rel!r}; using default {rel_safe}",
                )
            path = self.results_abs / rel_safe
            rel_display = _rel_display(path, self.root)
            model = _blank_model(slug, name, manifest_path_rel=rel_display)
            hint_class = entry.get("model_class")
            if hint_class in ("inferential", "descriptive"):
                model["model_class"] = hint_class
                model["model_class_source"] = "plan"
                if hint_class == "descriptive":
                    model["descriptive_note"] = (
                        f"Descriptive two-sample model ({_DESCRIPTIVE_METHOD_KEY}): log2FC only, "
                        "no p-values/significance; excluded from inferential findings."
                    )
            self.models.append(model)
            self.models_by_slug[slug] = model
            if modern_disabled is not None:
                self.source_files.append(
                    {
                        "role": f"model:{slug}:modern",
                        "path": rel_display,
                        "status": "not_available",
                        "reason": modern_disabled,
                    }
                )
                model["manifest_status"] = "not_available"
                model["status"] = "not_available"
                model["status_detail"] = modern_disabled
                continue
            manifest, st, reason = self._load_manifest_source(
                path,
                f"model:{slug}:modern",
            )
            if manifest is None:
                model["manifest_status"] = "missing" if st == "unavailable" else st
                model["status"] = "unavailable" if st != "not_available" else "not_available"
                model["status_detail"] = reason
                if st in ("unavailable", "error"):
                    self.degraded.append(f"model {slug}: modern_de.manifest.json {st}: {reason}")
                continue
            step_val = _clean(manifest.get("step"))
            slug_val = _clean(manifest.get("slug"))
            if (step_val is not None and step_val != "modern_de") or (
                slug_val is not None and slug_val != slug
            ):
                detail = (
                    f"manifest step/slug mismatch (step={step_val!r}, slug={slug_val!r}, "
                    f"expected modern_de/{slug})"
                )
                model["manifest_status"] = "invalid"
                model["status"] = "unavailable"
                model["status_detail"] = detail
                self._add_warning("model_manifest_invalid", slug, detail)
                self.degraded.append(f"model {slug}: {detail}")
                continue
            model["manifest_status"] = "ok"
            model["manifest_path"] = rel_display
            method = _clean(manifest.get("method"))
            model["method"] = method
            model["status"] = _clean(manifest.get("status")) or "ok"
            model["design_formula"] = _clean(manifest.get("design_formula_used")) or _clean(
                manifest.get("design_formula")
            )
            direction, direction_source = _direction_info(manifest)
            model["direction"] = direction or None
            model["direction_verified"] = bool(direction)
            model["effect_description"] = (
                _clean(manifest.get("effect_description"))
                or _clean(manifest.get("limma_effect"))
                or _clean(manifest.get("coefficient"))
            )
            model["n_samples_used"] = _opt_int(manifest.get("n_samples_used"))
            model["n_genes_tested"] = _opt_int(manifest.get("n_genes_tested"))
            if method == _DESCRIPTIVE_METHOD_KEY:
                model["model_class"] = "descriptive"
                model["method_key"] = _DESCRIPTIVE_METHOD_KEY
                model["method_label"] = _DESCRIPTIVE_METHOD_LABEL
                model["descriptive_note"] = (
                    f"Descriptive two-sample model ({_DESCRIPTIVE_METHOD_KEY}): log2FC only, "
                    "no p-values/significance; excluded from inferential findings."
                )
            elif method and _de_is_correlation_key(method):
                corr_spec = _de_correlation_method_specs().get(method, {})
                model["model_class"] = "correlation"
                model["method_key"] = method
                model["method_label"] = (
                    _clean(corr_spec.get("label")) or f"Correlation test ({method})"
                )
                model["correlation"] = (
                    manifest.get("correlation")
                    if isinstance(manifest.get("correlation"), dict) else None
                )
                model["correlation_note"] = (
                    f"Correlation main-test model ({method}): reports corr_r (r), p_value and "
                    "BH padj, not log2FC; excluded from log2FC inferential findings and "
                    "LFC-oriented comparisons."
                )
            elif method == "deseq2/limma":
                model["model_class"] = "inferential"
                model["method_label"] = "DESeq2 / limma"
            else:
                detail = (
                    "modern_de.manifest.json declares no supported method "
                    f"(method={method!r}); model classified as unavailable"
                )
                model["model_class"] = "unavailable"
                model["status"] = "unavailable"
                model["status_detail"] = detail
                self._add_warning("model_method_unavailable", slug, detail)
                self.degraded.append(f"model {slug}: {detail}")
            # model-level design warnings from manifest (explicit fields only)
            self._collect_manifest_design_warnings(slug, manifest)
        # cross-model model_summary enrichment is applied later

    def _collect_manifest_design_warnings(self, slug, manifest):
        raw_warnings = manifest.get("warnings")
        if isinstance(raw_warnings, list):
            for item in raw_warnings:
                if isinstance(item, dict):
                    code = (
                        _clean(item.get("code"))
                        or _clean(item.get("warning_code"))
                        or "model_warning"
                    )
                    msg = _clean(item.get("message")) or _clean(item.get("detail")) or code
                    self.model_design_warnings.append(
                        {
                            "slug": slug,
                            "code": code,
                            "severity": _map_severity(item.get("severity"), "warning"),
                            "message": msg,
                            "evidence": {
                                "manifest_warning": item,
                                "model_slug": slug,
                            },
                        }
                    )
                elif isinstance(item, str) and item.strip():
                    self.model_design_warnings.append(
                        {
                            "slug": slug,
                            "code": "model_warning",
                            "severity": "warning",
                            "message": item.strip(),
                            "evidence": {"manifest_warning": item.strip(), "model_slug": slug},
                        }
                    )
        if manifest.get("effect_estimable") is False:
            self.model_design_warnings.append(
                {
                    "slug": slug,
                    "code": "effect_not_estimable",
                    "severity": "warning",
                    "message": f"model '{slug}' records effect_estimable=false in modern_de.manifest.json",
                    "evidence": {"model_slug": slug, "effect_estimable": False},
                }
            )
        paired = manifest.get("paired")
        if isinstance(paired, dict):
            issues = paired.get("issues")
            issues_text = None
            if isinstance(issues, list):
                issues_text = "; ".join(str(x) for x in issues if x is not None and str(x).strip())
            elif isinstance(issues, str):
                issues_text = issues.strip()
            if issues_text:
                self.model_design_warnings.append(
                    {
                        "slug": slug,
                        "code": "paired_design_issue",
                        "severity": "warning",
                        "message": f"model '{slug}' paired design issue(s): {issues_text}",
                        "evidence": {"model_slug": slug, "paired_issues": issues_text},
                    }
                )

    # ------------------------------------------------------------------
    # Report links
    # ------------------------------------------------------------------
    def _report_candidates(self):
        cand = [
            {
                "id": "dashboard",
                "label": f"{_R('seg.s485')}",
                "description": f"{_R('seg.s486')}",
                "path": "dashboard/dashboard.html",
                "step": "dashboard",
                "kind": "report",
            },
            {
                "id": "gene_lookup",
                "label": f"{_R('seg.s487')}",
                "description": f"{_R('seg.s488')}",
                "path": "gene_lookup/gene_lookup.html",
                "step": "gene_lookup",
                "kind": "report",
            },
            {
                "id": "summary_report",
                "label": f"{_R('seg.s489')}",
                "description": f"{_R('seg.s490')}",
                "path": "reports/summary_report.html",
                "step": "reports",
                "kind": "report",
            },
        ]
        for m in self.models:
            slug, name = m["slug"], m.get("name") or m["slug"]
            cand.append(
                {
                    "id": f"model_report:{slug}",
                    "label": f"{_R('seg.s491')}{name}",
                    "description": f"{_R('seg.s492')}{slug}",
                    "path": f"models/{slug}/report/model_report.html",
                    "step": "reports",
                    "kind": "model_report",
                    "model_slug": slug,
                }
            )
        cand.extend(
            [
                {
                    "id": "qc",
                    "label": f"{_R('seg.s493')}",
                    "description": f"{_R('seg.s494')}",
                    "path": "qc/qc_report.html",
                    "step": "qc",
                    "kind": "report",
                },
                {
                    "id": "cross_model",
                    "label": f"{_R('seg.s495')}",
                    "description": f"{_R('seg.s496')}",
                    "path": "cross_model/cross_model.html",
                    "step": "cross_model",
                    "kind": "report",
                },
                {
                    "id": "annotation_coverage",
                    "label": f"{_R('seg.s421')}",
                    "description": f"{_R('seg.s497')}",
                    "path": "annotation_coverage/annotation_coverage.html",
                    "step": "annotation_coverage",
                    "kind": "report",
                },
            ]
        )
        for m in self.models:
            slug, name = m["slug"], m.get("name") or m["slug"]
            cand.append(
                {
                    "id": f"de_comparison:{slug}",
                    "label": f"{_R('seg.s498')}{name}",
                    "description": f"{_R('seg.s499')}{slug}",
                    "path": f"models/{slug}/de_comparison/de_comparison.html",
                    "step": "de_comparison",
                    "kind": "de_comparison",
                    "model_slug": slug,
                }
            )
        cand.extend(
            [
                {
                    "id": "de_excel",
                    "label": f"{_R('seg.s500')}",
                    "description": f"{_R('seg.s501')}",
                    "path": "de_excel/de_excel.xlsx",
                    "step": "de_excel",
                    "kind": "table",
                },
                {
                    "id": "enrichment_summary",
                    "label": f"{_R('seg.s618')}",
                    "description": f"{_R('seg.s619')}",
                    "path": "enrichment_summary/enrichment_summary.tsv",
                    "step": "enrichment_summary",
                    "kind": "table",
                },
                {
                    "id": "survival",
                    "label": f"{_R('seg.s502')}",
                    "description": f"{_R('seg.s503')}",
                    "path": "survival/survival.html",
                    "step": "survival",
                    "kind": "report",
                },
                {
                    "id": "time_course",
                    "label": f"{_R('seg.s504')}",
                    "description": f"{_R('seg.s505')}",
                    "path": "time_course/time_course.html",
                    "step": "time_course",
                    "kind": "report",
                },
                {
                    "id": "advanced_clustering",
                    "label": f"{_R('seg.s616')}",
                    "description": f"{_R('seg.s617')}",
                    "path": "advanced_clustering/advanced_clustering.html",
                    "step": "advanced_clustering",
                    "kind": "report",
                },
                {
                    "id": "publication_methods",
                    "label": f"{_R('seg.s506')}",
                    "description": f"{_R('seg.s507')}",
                    "path": "publication/methods.md",
                    "step": "publication",
                    "kind": "document",
                },
            ]
        )
        return cand

    def _build_links(self):
        self.links = []
        self.report_status = []
        self.href_by_id = {}
        base_dir = self.html_abs.parent
        for c in self._report_candidates():
            path_rel = c["path"]
            fp = self.results_abs / path_rel
            disabled = self._step_disabled_reason(c["step"]) if c.get("step") else None
            entry = {
                "id": c["id"],
                "label": c["label"],
                "description": c.get("description"),
                "path": path_rel,
                "step": c.get("step"),
                "kind": c.get("kind"),
                "model_slug": c.get("model_slug"),
                "status": "missing",
                "reason": None,
                "href": None,
            }
            if disabled is not None:
                entry["status"] = "not_available"
                entry["reason"] = disabled
            elif fp.exists() and fp.is_file():
                try:
                    size = fp.stat().st_size
                except OSError:
                    size = 0
                if size > 0:
                    href = _rel_url(base_dir, fp)
                    entry["status"] = "ok"
                    entry["href"] = href
                    self.links.append(
                        {
                            "id": c["id"],
                            "label": c["label"],
                            "description": c.get("description"),
                            "href": href,
                            "kind": c.get("kind"),
                            "step": c.get("step"),
                            "model_slug": c.get("model_slug"),
                        }
                    )
                    self.href_by_id[c["id"]] = href
                else:
                    entry["status"] = "empty"
                    entry["reason"] = "file exists but is empty"
            else:
                entry["status"] = "missing"
                entry["reason"] = "file not found"
            self.report_status.append(entry)
        for m in self.models:
            slug = m["slug"]
            href = self.href_by_id.get(f"model_report:{slug}")
            m["report_href"] = href
            st = next((e for e in self.report_status if e["id"] == f"model_report:{slug}"), None)
            m["report_status"] = st["status"] if st else "missing"

    def _gene_link(self, gene_id, model=None):
        base = self.href_by_id.get("gene_lookup")
        if not base:
            return None
        url = f"{base}?gene={quote(str(gene_id), safe='')}"
        if model:
            url += f"&model={quote(str(model), safe='')}"
        return url

    # ------------------------------------------------------------------
    # QC
    # ------------------------------------------------------------------
    def _load_qc(self):
        qc_dir = self.results_abs / "qc"
        manifest_path = qc_dir / "qc.manifest.json"
        disabled = self._step_disabled_reason("qc")
        info = {
            "status": "unavailable",
            "status_detail": None,
            "manifest_path": _rel_display(manifest_path, self.root),
            "manifest_status": None,
            "warning_table_status": None,
            "n_warnings": 0,
        }
        manifest, st, reason = self._load_manifest_source(
            manifest_path,
            "qc",
            disabled_reason=disabled,
            warning_code="qc_manifest_unavailable",
        )
        if manifest is None:
            info["status"] = st
            info["status_detail"] = reason
            if st in ("unavailable", "error"):
                self.degraded.append(f"qc manifest: {st}: {reason}")
            self.qc_info = info
            return
        info["manifest_status"] = _clean(manifest.get("status")) or "ok"
        data, tst, treason, _fp = self._load_declared_tsv(
            manifest,
            qc_dir,
            "warning_summary.tsv",
            role="qc.warning_summary",
            allow_undeclared=False,
        )
        info["warning_table_status"] = tst
        if data is None:
            info["status"] = "partial"
            info["status_detail"] = f"warning_summary.tsv {tst}: {treason}"
            self.degraded.append(f"qc: {info['status_detail']}")
            self.qc_info = info
            return
        fields, rows = data
        required = [
            "warning_code",
            "severity",
            "category",
            "target",
            "metric",
            "value",
            "threshold",
            "message",
            "explanation",
            "action",
        ]
        missing = [c for c in required if c not in fields]
        if not fields:
            info["status"] = "partial"
            info["status_detail"] = "warning_summary.tsv has no header/columns"
            self.degraded.append(f"qc: {info['status_detail']}")
            self._add_warning("qc_table_invalid", "warning_summary.tsv", info["status_detail"])
            self.qc_info = info
            return
        if missing:
            self._add_warning(
                "qc_table_missing_columns",
                "warning_summary.tsv",
                "missing column(s) treated as NA: " + ", ".join(missing),
            )
        self.qc_rows = rows
        info["status"] = "ok"
        info["status_detail"] = f"{len(rows)} warning row(s)"
        if missing:
            info["status_detail"] += "; missing columns: " + ", ".join(missing)
        info["n_warnings"] = len(rows)
        self.qc_info = info

    # ------------------------------------------------------------------
    # Cross-model
    # ------------------------------------------------------------------
    def _load_cross_model(self):
        cm_dir = self.results_abs / "cross_model"
        manifest_path = cm_dir / "cross_model.manifest.json"
        disabled = self._step_disabled_reason("cross_model")
        info = {
            "status": "unavailable",
            "status_detail": None,
            "manifest_path": _rel_display(manifest_path, self.root),
            "manifest_status": None,
            "tables_status": {},
            "significant_loaded": False,
            "pairwise_loaded": False,
            "warnings_loaded": False,
            "model_summary_loaded": False,
            "n_warnings": 0,
            "model_classes": None,
            "comparability_counts": None,
        }
        manifest, st, reason = self._load_manifest_source(
            manifest_path,
            "cross_model",
            disabled_reason=disabled,
            warning_code="cross_model_manifest_unavailable",
        )
        if manifest is None:
            info["status"] = st
            info["status_detail"] = reason
            if st in ("unavailable", "error"):
                self.degraded.append(f"cross_model manifest: {st}: {reason}")
            self.cross_info = info
            return
        info["manifest_status"] = _clean(manifest.get("status")) or "ok"
        info["model_classes"] = manifest.get("model_classes")
        comp = manifest.get("comparability")
        if isinstance(comp, dict) and isinstance(comp.get("counts"), dict):
            info["comparability_counts"] = comp.get("counts")
        parsed = {}
        table_problems = []
        for key, filename in (
            ("warnings", "warnings.tsv"),
            ("model_summary", "model_summary.tsv"),
            ("significant_genes", "significant_genes.tsv"),
            ("pairwise_overlap", "pairwise_overlap.tsv"),
        ):
            data, tst, treason, _fp = self._load_declared_tsv(
                manifest,
                cm_dir,
                filename,
                role=f"cross_model.{key}",
                allow_undeclared=True,
            )
            info["tables_status"][filename] = tst
            if tst == "ok" and data is not None:
                parsed[key] = data
            elif tst not in ("ok", "not_declared"):
                table_problems.append(f"{filename} {tst}: {treason}")
        self.cross_rows = parsed
        info["warnings_loaded"] = "warnings" in parsed
        info["model_summary_loaded"] = "model_summary" in parsed
        info["significant_loaded"] = "significant_genes" in parsed
        info["pairwise_loaded"] = "pairwise_overlap" in parsed
        if info["warnings_loaded"]:
            info["n_warnings"] = len(parsed["warnings"][1])
        if table_problems:
            info["status"] = "partial"
            info["status_detail"] = "; ".join(table_problems)
            self.degraded.append(f"cross_model: {info['status_detail']}")
        else:
            info["status"] = "ok"
            info["status_detail"] = (
                f"manifest status={info['manifest_status']}; "
                f"tables={', '.join(f'{k}:{v}' for k, v in info['tables_status'].items())}"
            )
        self._apply_cross_model_summary()
        self.cross_info = info

    def _apply_cross_model_summary(self):
        data = self.cross_rows.get("model_summary")
        if not data:
            return
        _fields, rows = data
        for row in rows:
            slug = _clean(row.get("slug")) or _clean(row.get("model_slug"))
            if not slug:
                continue
            model = self.models_by_slug.get(slug)
            if model is None:
                name = _clean(row.get("model")) or _clean(row.get("model_name")) or slug
                model = _blank_model(slug, name)
                model["manifest_status"] = _clean(row.get("manifest_status")) or "not_checked"
                model["status"] = "derived from cross_model model_summary.tsv"
                self.models.append(model)
                self.models_by_slug[slug] = model
            model["comparability_status"] = _clean(row.get("comparability_status"))
            model["cross_model_model_class"] = _clean(row.get("model_class"))
            if not model.get("direction"):
                model["direction"] = _clean(row.get("direction")) or None
            if not model.get("effect_description"):
                model["effect_description"] = _clean(row.get("method_label")) or None

    # ------------------------------------------------------------------
    # Merged-model consensus tables (issue #82, opt-in)
    # ------------------------------------------------------------------
    def _load_merged_models(self):
        mm_dir = self.results_abs / "merged_models"
        manifest_path = mm_dir / "merged_models.manifest.json"
        disabled = self._step_disabled_reason("merged_models")
        if disabled is None and not manifest_path.is_file():
            # Opt-in step absent/not enabled in an older analysis plan: do not
            # degrade the overview just because no merged_models output exists.
            steps = self.plan.get("steps") if isinstance(self.plan, dict) else None
            if not isinstance(steps, dict) or "merged_models" not in steps:
                disabled = "not configured (merged_models not enabled in analysis plan)"
        info = {
            "status": "unavailable",
            "status_detail": None,
            "manifest_path": _rel_display(manifest_path, self.root),
            "manifest_status": None,
            "tables_status": {},
            "summary_loaded": False,
            "n_groups": 0,
            "n_groups_ok": 0,
            "n_groups_incompatible": 0,
            "groups": [],
            "caveat": (
                "Conservative exploratory consensus across compatible models; not "
                "independent replication and not a formal p-value combination."
            ),
        }
        manifest, st, reason = self._load_manifest_source(
            manifest_path,
            "merged_models",
            disabled_reason=disabled,
            warning_code="merged_models_manifest_unavailable",
        )
        if manifest is None:
            info["status"] = st
            info["status_detail"] = reason
            if st in ("unavailable", "error"):
                self.degraded.append(f"merged_models manifest: {st}: {reason}")
            self.merged_info = info
            return
        info["manifest_status"] = _clean(manifest.get("status")) or "ok"
        info["n_groups"] = _opt_int(manifest.get("n_groups")) or 0
        info["n_groups_ok"] = _opt_int(manifest.get("n_groups_ok")) or 0
        info["n_groups_incompatible"] = _opt_int(manifest.get("n_groups_incompatible")) or 0
        if _clean(manifest.get("interpretation")):
            info["caveat"] = _clean(manifest.get("interpretation"))
        raw_groups = manifest.get("groups")
        if isinstance(raw_groups, list):
            info["groups"] = [g for g in raw_groups if isinstance(g, dict)]
        data, tst, treason, _fp = self._load_declared_tsv(
            manifest,
            mm_dir,
            "merged_models_summary.tsv",
            role="merged_models.summary",
            allow_undeclared=True,
        )
        info["tables_status"]["merged_models_summary.tsv"] = tst
        if tst == "ok" and data is not None:
            _fields, rows = data
            info["summary_loaded"] = True
            info["summary_rows"] = rows
            info["summary_table"] = "merged_models/merged_models_summary.tsv"
            self.merged_summary_rows = rows
        if info["groups"] and not self.merged_groups:
            self.merged_groups = info["groups"]
        elif self.merged_summary_rows and not info["groups"]:
            self.merged_groups = [
                {
                    "id": row.get("id"),
                    "status": row.get("status"),
                    "status_detail": row.get("status_detail"),
                    "compatibility_status": row.get("compatibility_status"),
                    "n_genes_intersection": row.get("n_genes_intersection"),
                    "merged_de": row.get("merged_de_path"),
                    "manifest": row.get("manifest_path"),
                }
                for row in self.merged_summary_rows
            ]
        if tst not in ("ok", "not_declared"):
            info["status"] = "partial"
            info["status_detail"] = f"merged_models_summary.tsv {tst}: {treason}"
            self.degraded.append(f"merged_models: {info['status_detail']}")
        else:
            info["status"] = "ok"
            info["status_detail"] = (
                f"manifest status={info['manifest_status']}; "
                f"summary={tst}; n_groups={info['n_groups']}"
            )
        self.merged_info = info

    # ------------------------------------------------------------------
    # Peak-level DE / peak-to-gene aggregation (issue #89, opt-in)
    # ------------------------------------------------------------------
    def _load_peaks_de(self):
        pd_dir = self.results_abs / "peaks_de"
        manifest_path = pd_dir / "peaks_de.manifest.json"
        disabled = self._step_disabled_reason("peaks_de")
        if disabled is None and not manifest_path.is_file():
            steps = self.plan.get("steps") if isinstance(self.plan, dict) else None
            if not isinstance(steps, dict) or "peaks_de" not in steps:
                disabled = "not configured (peaks_de not enabled in analysis plan)"
        info = {
            "status": "unavailable",
            "status_detail": None,
            "manifest_path": _rel_display(manifest_path, self.root),
            "manifest_status": None,
            "engine": None,
            "primary_de_method": None,
            "aggregation": None,
            "enrichment_cut": None,
            "n_models": 0,
            "n_models_ok": 0,
            "mapping": {},
            "models": [],
            "summary_loaded": False,
            "tables_status": {},
            "caveat": (
                "Opt-in peak-level DE and peak-to-gene aggregation is exploratory; "
                "aggregation policies are deterministic summaries, not formal gene tests."
            ),
        }
        manifest, st, reason = self._load_manifest_source(
            manifest_path,
            "peaks_de",
            disabled_reason=disabled,
            warning_code="peaks_de_manifest_unavailable",
        )
        if manifest is None:
            info["status"] = st
            info["status_detail"] = reason
            if st in ("unavailable", "error"):
                self.degraded.append(f"peaks_de manifest: {st}: {reason}")
            self.peaks_info = info
            return
        info["manifest_status"] = _clean(manifest.get("status")) or "ok"
        info["engine"] = _clean(manifest.get("engine"))
        info["primary_de_method"] = _clean(manifest.get("primary_de_method"))
        params = manifest.get("parameters") if isinstance(manifest.get("parameters"), dict) else {}
        info["aggregation"] = _clean(params.get("aggregation"))
        info["enrichment_cut"] = _clean(params.get("enrichment_cut"))
        info["n_models"] = _opt_int(manifest.get("n_models")) or 0
        info["n_models_ok"] = _opt_int(manifest.get("n_models_ok")) or 0
        if isinstance(manifest.get("mapping"), dict):
            info["mapping"] = manifest.get("mapping")
        if _clean(manifest.get("interpretation")):
            info["caveat"] = _clean(manifest.get("interpretation"))
        raw_models = manifest.get("models")
        if isinstance(raw_models, list):
            info["models"] = [m for m in raw_models if isinstance(m, dict)]
        data, tst, treason, _fp = self._load_declared_tsv(
            manifest,
            pd_dir,
            "peaks_de_summary.tsv",
            role="peaks_de.summary",
            allow_undeclared=True,
        )
        info["tables_status"]["peaks_de_summary.tsv"] = tst
        if tst == "ok" and data is not None:
            _fields, rows = data
            info["summary_loaded"] = True
            info["summary_rows"] = rows
            info["summary_table"] = "peaks_de/peaks_de_summary.tsv"
            self.peaks_summary_rows = rows
        if info["models"]:
            self.peaks_models = info["models"]
        elif self.peaks_summary_rows:
            self.peaks_models = [
                {
                    "model": row.get("model"),
                    "status": row.get("status"),
                    "status_detail": row.get("status_detail"),
                    "engine": row.get("engine"),
                    "methods_run": row.get("methods_run"),
                    "primary_method": row.get("primary_method"),
                    "n_samples_used": row.get("n_samples_used"),
                    "n_peaks_tested": row.get("n_peaks_tested"),
                    "n_genes_aggregated": row.get("n_genes_aggregated"),
                    "aggregation": row.get("aggregation"),
                    "enrichment_cut": row.get("enrichment_cut"),
                    "enrichment_by_peaks_total": row.get("enrichment_by_peaks_total"),
                    "enrichment_by_genes_total": row.get("enrichment_by_genes_total"),
                    "manifest": row.get("manifest"),
                }
                for row in self.peaks_summary_rows
            ]
        if tst not in ("ok", "not_declared"):
            info["status"] = "partial"
            info["status_detail"] = f"peaks_de_summary.tsv {tst}: {treason}"
            self.degraded.append(f"peaks_de: {info['status_detail']}")
        else:
            info["status"] = "ok"
            info["status_detail"] = (
                f"manifest status={info['manifest_status']}; summary={tst}; "
                f"n_models={info['n_models']}"
            )
        self.peaks_info = info

    # ------------------------------------------------------------------
    # Annotation coverage
    # ------------------------------------------------------------------
    def _load_annotation_coverage(self):
        cov_dir = self.results_abs / "annotation_coverage"
        manifest_path = cov_dir / "annotation_coverage.manifest.json"
        disabled = self._step_disabled_reason("annotation_coverage")
        info = {
            "status": "unavailable",
            "status_detail": None,
            "manifest_path": _rel_display(manifest_path, self.root),
            "manifest_status": None,
            "tables_status": {},
            "input_universe_status": None,
            "n_annotation_genes": None,
            "unavailable_sources": [],
            "coverage_rows": [],
            "identifier_rows": [],
            "coverage_fields": [],
            "identifier_fields": [],
        }
        manifest, st, reason = self._load_manifest_source(
            manifest_path,
            "annotation_coverage",
            disabled_reason=disabled,
            warning_code="annotation_coverage_manifest_unavailable",
        )
        if manifest is None:
            info["status"] = st
            info["status_detail"] = reason
            if st in ("unavailable", "error"):
                self.degraded.append(f"annotation_coverage manifest: {st}: {reason}")
            self.ann_info = info
            return
        info["manifest_status"] = _clean(manifest.get("status"))
        info["input_universe_status"] = _clean(manifest.get("input_universe_status"))
        info["n_annotation_genes"] = _opt_int(manifest.get("n_annotation_genes"))
        raw_unav = manifest.get("unavailable_sources")
        if isinstance(raw_unav, list):
            info["unavailable_sources"] = list(raw_unav)
        elif raw_unav not in (None, "", "NA"):
            info["unavailable_sources"] = [raw_unav]
        table_problems = []
        for key, filename in (
            ("coverage", "annotation_coverage.tsv"),
            ("identifier", "identifier_mapping.tsv"),
        ):
            data, tst, treason, _fp = self._load_declared_tsv(
                manifest,
                cov_dir,
                filename,
                role=f"annotation_coverage.{key}",
                allow_undeclared=True,
            )
            info["tables_status"][filename] = tst
            if tst == "ok" and data is not None:
                fields, rows = data
                if key == "coverage":
                    if "collection" in fields or "source" in fields:
                        info["coverage_fields"] = fields
                        info["coverage_rows"] = rows
                    else:
                        table_problems.append(
                            "annotation_coverage.tsv missing source/collection columns"
                        )
                else:
                    if "identifier" in fields:
                        info["identifier_fields"] = fields
                        info["identifier_rows"] = rows
                    else:
                        table_problems.append("identifier_mapping.tsv missing identifier column")
            elif tst not in ("ok", "not_declared"):
                table_problems.append(f"{filename} {tst}: {treason}")
        if table_problems:
            info["status"] = "partial"
            info["status_detail"] = "; ".join(table_problems)
            self.degraded.append(f"annotation_coverage: {info['status_detail']}")
        else:
            info["status"] = "ok"
            info["status_detail"] = (
                f"manifest status={info['manifest_status'] or 'ok'}; "
                f"input_universe={info['input_universe_status'] or 'unknown'}"
            )
            if info["input_universe_status"] and not _source_status_ok(
                info["input_universe_status"]
            ):
                if (
                    str(info["input_universe_status"])
                    .strip()
                    .lower()
                    .startswith(("error", "fail", "unavailable", "not available"))
                ):
                    self.degraded.append(
                        f"annotation_coverage: input_universe_status="
                        f"{info['input_universe_status']}"
                    )
        self.ann_info = info

    # ------------------------------------------------------------------
    # Gene lookup (and cross_model fallback)
    # ------------------------------------------------------------------
    def _load_gene_lookup(self):
        gl_dir = self.results_abs / "gene_lookup"
        manifest_path = gl_dir / "gene_lookup.manifest.json"
        disabled = self._step_disabled_reason("gene_lookup")
        info = {
            "status": "unavailable",
            "status_detail": None,
            "manifest_path": _rel_display(manifest_path, self.root),
            "manifest_status": None,
            "tables_status": {},
            "gene_de_file": _rel_display(gl_dir / "gene_de.tsv", self.root),
            "agreement_file": _rel_display(gl_dir / "gene_method_agreement.tsv", self.root),
            "n_genes": 0,
            "n_genes_with_de": 0,
            "n_agreement_rows": 0,
            "fallback": {"used": False, "source": None, "reason": None},
        }
        manifest, st, reason = self._load_manifest_source(
            manifest_path,
            "gene_lookup",
            disabled_reason=disabled,
            warning_code="gene_lookup_manifest_unavailable",
        )
        if manifest is None:
            info["status"] = st
            info["status_detail"] = reason
            if st in ("unavailable", "error"):
                self.degraded.append(f"gene_lookup manifest: {st}: {reason}")
            self.gene_info = info
            return
        info["manifest_status"] = _clean(manifest.get("status")) or "ok"
        data_de, st_de, reason_de, _ = self._load_declared_tsv(
            manifest,
            gl_dir,
            "gene_de.tsv",
            role="gene_lookup.gene_de",
            allow_undeclared=False,
        )
        info["tables_status"]["gene_de.tsv"] = st_de
        data_index, st_index, reason_index, _ = self._load_declared_tsv(
            manifest,
            gl_dir,
            "gene_index.tsv",
            role="gene_lookup.gene_index",
            allow_undeclared=True,
        )
        info["tables_status"]["gene_index.tsv"] = st_index
        data_ann, st_ann, reason_ann, _ = self._load_declared_tsv(
            manifest,
            gl_dir,
            "gene_annotations.tsv",
            role="gene_lookup.gene_annotations",
            allow_undeclared=True,
        )
        info["tables_status"]["gene_annotations.tsv"] = st_ann
        data_agr, st_agr, reason_agr, _ = self._load_declared_tsv(
            manifest,
            gl_dir,
            "gene_method_agreement.tsv",
            role="gene_lookup.gene_method_agreement",
            allow_undeclared=True,
        )
        info["tables_status"]["gene_method_agreement.tsv"] = st_agr
        table_problems = []
        for fname, tst, treason in (
            ("gene_index.tsv", st_index, reason_index),
            ("gene_annotations.tsv", st_ann, reason_ann),
            ("gene_method_agreement.tsv", st_agr, reason_agr),
        ):
            if tst not in ("ok", "not_declared"):
                table_problems.append(f"{fname} {tst}: {treason}")
        if data_de is None:
            info["status"] = "unavailable" if st_de in ("unavailable", "not_declared") else "error"
            info["status_detail"] = f"gene_de.tsv {st_de}: {reason_de}"
            self.degraded.append(f"gene_lookup: {info['status_detail']}")
            self.gene_info = info
            return
        fields_de, rows_de = data_de
        required = ["gene_id", "model_slug", "log2fc", "padj"]
        missing = [c for c in required if c not in fields_de]
        if missing:
            info["status"] = "error"
            info["status_detail"] = "gene_de.tsv missing required column(s): " + ", ".join(missing)
            self._add_warning("gene_de_invalid", "gene_de.tsv", info["status_detail"])
            self.degraded.append(f"gene_lookup: {info['status_detail']}")
            self.gene_info = info
            return
        # Gene symbols / annotation / gene_index universe
        gd = self.gene_data
        if data_index is not None:
            fields_idx, rows_idx = data_index
            if "gene_id" in fields_idx:
                for row in rows_idx:
                    gid = _clean(row.get("gene_id"))
                    if not gid:
                        continue
                    gd["universe_gene_index"].add(gid)
                    sym = _clean(row.get("symbol"))
                    if sym and gid not in gd["symbols"]:
                        gd["symbols"][gid] = sym
                gd["gene_index_count"] = len(gd["universe_gene_index"])
            else:
                info["tables_status"]["gene_index.tsv"] = "invalid"
                table_problems.append("gene_index.tsv missing gene_id column")
                self._add_warning("gene_index_invalid", "gene_index.tsv", "missing gene_id column")
        if data_ann is not None:
            fields_ann, rows_ann = data_ann
            if "gene_id" in fields_ann:
                count = 0
                for row in rows_ann:
                    gid = _clean(row.get("gene_id"))
                    if not gid:
                        continue
                    count += 1
                    sym = _clean(row.get("symbol"))
                    if sym and gid not in gd["symbols"]:
                        gd["symbols"][gid] = sym
                gd["annotation_count"] = count
            else:
                info["tables_status"]["gene_annotations.tsv"] = "invalid"
                table_problems.append("gene_annotations.tsv missing gene_id column")
                self._add_warning(
                    "gene_annotations_invalid", "gene_annotations.tsv", "missing gene_id column"
                )
        if data_agr is not None:
            fields_agr, rows_agr = data_agr
            if "gene_id" in fields_agr and "model_slug" in fields_agr:
                gd["agreement_fields"] = fields_agr
                gd["agreement_rows"] = rows_agr
                info["n_agreement_rows"] = len(rows_agr)
            else:
                info["tables_status"]["gene_method_agreement.tsv"] = "invalid"
                table_problems.append("gene_method_agreement.tsv missing gene_id/model_slug column")
                self._add_warning(
                    "gene_method_agreement_invalid",
                    "gene_method_agreement.tsv",
                    "missing gene_id/model_slug column",
                )
        # Parse gene_de rows
        raw_methods = {}
        model_row_names = {}
        status_ok_rows = 0
        for row in rows_de:
            status_raw = _clean(row.get("status"))
            if status_raw is None and "status" not in fields_de:
                status_raw = "ok"
            if str(status_raw or "").strip().lower() != "ok":
                gd["skipped_non_ok_rows"] += 1
                continue
            gid = _clean(row.get("gene_id"))
            slug = _clean(row.get("model_slug"))
            if not gid or not slug:
                gd["skipped_non_ok_rows"] += 1
                continue
            status_ok_rows += 1
            model = self.models_by_slug.get(slug)
            meta_class = model.get("model_class") if model else "unknown"
            row_class = (_clean(row.get("model_class")) or "").lower()
            if row_class == "correlation" or meta_class == "correlation":
                cls = "correlation"
            elif row_class == "descriptive" or meta_class == "descriptive":
                cls = "descriptive"
            elif row_class == "inferential" or meta_class == "inferential":
                cls = "inferential"
            else:
                cls = row_class or meta_class or "unknown"
            lfc = _num(row.get("log2fc"))
            padj = _num(row.get("padj"))
            direction = (_clean(row.get("direction")) or "").lower()
            if direction not in ("up", "down", "zero"):
                direction = _direction_from_lfc(lfc)
            elif direction not in ("up", "down", "zero"):
                direction = None
            method_key = _clean(row.get("method_key")) or "unknown_method"
            method_label = _clean(row.get("method_label")) or method_key
            model_name = _clean(row.get("model_name")) or (model.get("name") if model else slug)
            if slug not in model_row_names and model_name:
                model_row_names[slug] = model_name
            sym = _clean(row.get("symbol"))
            if sym and gid not in gd["symbols"]:
                gd["symbols"][gid] = sym
            sig_status = _clean(row.get("significance_status"))
            if cls == "descriptive" and not sig_status:
                sig_status = "not applicable (descriptive two-sample; no p-values)"
            if cls == "correlation":
                sig_status = sig_status or "not applicable (correlation r is not log2FC)"
            padj_thr = self.options["padj_threshold"]
            lfc_thr = self.options["lfc_threshold"]
            significant = bool(
                cls == "inferential"
                and lfc is not None
                and padj is not None
                and 0 <= padj <= padj_thr
                and abs(lfc) >= lfc_thr
            )
            rec = {
                "gene_id": gid,
                "symbol": sym,
                "model_slug": slug,
                "model_name": model_name,
                "model_class": cls,
                "method_key": method_key,
                "method_label": method_label,
                "log2fc": lfc,
                "padj": padj,
                "direction": direction,
                "significance_status": sig_status,
                "status": "ok",
                "significant": significant,
                "source_file": _clean(row.get("source_file")),
                "effect_column": _clean(row.get("effect_column")),
                "reason": _clean(row.get("reason")),
                "correlation_r": _num(row.get("correlation_r")),
                "correlation_p_value": _num(row.get("correlation_p_value")),
                "correlation_padj": _num(row.get("correlation_padj")),
                "correlation_n": _num(row.get("correlation_n")),
                "correlation_method": _clean(row.get("correlation_method")),
            }
            gd["de_genes"].add(gid)
            gd["universe_de"].add(gid)
            gd["model_de_genes"].setdefault(slug, set()).add(gid)
            if cls == "correlation":
                gd["correlation_rows_by_model"][slug] = (
                    gd["correlation_rows_by_model"].get(slug, 0) + 1
                )
                gd["correlation_genes_by_model"].setdefault(slug, set()).add(gid)
            elif cls == "inferential":
                gd["model_inferential_genes"].setdefault(slug, set()).add(gid)
                bucket = raw_methods.setdefault(gid, {}).setdefault(slug, {})
                if method_key in bucket:
                    gd["duplicate_method_rows"] += 1
                    self._add_warning(
                        "duplicate_gene_de_row",
                        f"{slug}:{gid}:{method_key}",
                        "duplicate gene_de.tsv row for same gene/model/method ignored (first kept)",
                    )
                else:
                    bucket[method_key] = rec
            else:
                gd["descriptive_rows_by_model"][slug] = (
                    gd["descriptive_rows_by_model"].get(slug, 0) + 1
                )
                gd["descriptive_genes_by_model"].setdefault(slug, set()).add(gid)
        if gd["skipped_non_ok_rows"]:
            self._add_warning(
                "gene_de_rows_skipped",
                "gene_de.tsv",
                f"{gd['skipped_non_ok_rows']} gene_de.tsv row(s) with non-ok status or empty IDs skipped",
            )
        # Build inferential per-gene/model stats with method de-duplication
        self._build_gene_stats(raw_methods)
        for slug, model in self.models_by_slug.items():
            if (
                slug in model_row_names
                and model.get("manifest_status") in ("missing", "error", "not_available", "invalid")
                and model.get("model_class") == "unavailable"
            ):
                # rows are inferential/descriptive; keep explicit class source note
                classes = set()
                for gid_entry in gd["stats"].values():
                    me = gid_entry["models"].get(slug)
                    if me:
                        classes.add(me.get("model_class"))
                if len(classes) == 1:
                    only = next(iter(classes))
                    if only in ("inferential", "descriptive"):
                        model["model_class"] = only
                        model["model_class_source"] = "gene_lookup.gene_de.tsv"
                        if only == "descriptive":
                            model["descriptive_note"] = (
                                f"Descriptive two-sample model ({_DESCRIPTIVE_METHOD_KEY}): "
                                "log2FC only, no p-values/significance; excluded from "
                                "inferential findings."
                            )
                        note = (
                            "model class from gene_lookup.gene_de.tsv (model manifest unavailable)"
                        )
                        model["status_detail"] = (
                            f"{model['status_detail']}; {note}"
                            if model.get("status_detail")
                            else note
                        )
        gd["universe"] = set(gd["universe_gene_index"]) | set(gd["universe_de"])
        gd["native_loaded"] = True
        gd["loaded"] = True
        self._finalize_model_gene_counts()
        info["n_genes"] = len(gd["universe"])
        info["n_genes_with_de"] = len(gd["de_genes"])
        if table_problems:
            info["status"] = "partial"
            info["status_detail"] = "; ".join(table_problems)
            self.degraded.append(f"gene_lookup: {info['status_detail']}")
        else:
            info["status"] = "ok" if status_ok_rows else "empty"
            info["status_detail"] = (
                f"manifest status={info['manifest_status']}; gene_de rows(status=ok)={status_ok_rows}; "
                f"genes={len(gd['universe'])}"
            )
        self.gene_info = info

    def _consensus_record_from_row(self, row, default_slug=None):
        gid = _clean(row.get("gene_id"))
        slug = _clean(row.get("model_slug")) or _clean(default_slug)
        if not gid or not slug:
            return None, None
        rec = {
            "gene_id": gid,
            "model_slug": slug,
            "consensus_status": _clean(row.get("consensus_status")),
            "consensus_direction": _clean(row.get("consensus_direction")),
            "n_methods_available": _opt_int(row.get("n_methods_available")),
            "n_methods_significant": _opt_int(row.get("n_methods_significant")),
            "n_methods_significant_up": _opt_int(row.get("n_methods_significant_up")),
            "n_methods_significant_down": _opt_int(row.get("n_methods_significant_down")),
            "n_methods_agreeing": _opt_int(row.get("n_methods_agreeing")),
            "min_padj": _num(row.get("min_padj")),
            "max_abs_log2fc": _num(row.get("max_abs_log2fc")),
            "consensus_score": _num(row.get("consensus_score")),
            "consensus_rank": _opt_int(row.get("consensus_rank")),
            "significant_methods": _clean(row.get("significant_methods")),
            "significant_up_methods": _clean(row.get("significant_up_methods")),
            "significant_down_methods": _clean(row.get("significant_down_methods")),
            "missing_methods": _clean(row.get("missing_methods")),
        }
        return (gid, slug), rec

    def _ingest_consensus_rows(self, rows, *, source_row_default_slug=None):
        gd = self.gene_data
        count = 0
        for row in rows:
            key, rec = self._consensus_record_from_row(row, default_slug=source_row_default_slug)
            if key is None:
                continue
            gd["consensus"][key] = rec
            count += 1
        return count

    def _load_consensus(self):
        info = {
            "status": "not_available",
            "source_kind": None,
            "source_file": None,
            "source_manifest": None,
            "n_rows": 0,
            "models": {},
            "caveat": None,
        }
        loaded = False
        # 1) Preferred: declared gene_lookup/gene_consensus.tsv
        gl_dir = self.results_abs / "gene_lookup"
        gl_manifest_path = gl_dir / "gene_lookup.manifest.json"
        if gl_manifest_path.is_file():
            gl_manifest, err = _read_json_file(gl_manifest_path)
            if err is None and isinstance(gl_manifest, dict):
                data, st, reason, fp = self._load_declared_tsv(
                    gl_manifest,
                    gl_dir,
                    "gene_consensus.tsv",
                    role="gene_lookup.gene_consensus",
                    allow_undeclared=True,
                )
                if data is not None:
                    fields, rows = data
                    n = self._ingest_consensus_rows(rows)
                    info.update(
                        {
                            "status": "ok" if n else "declared_empty",
                            "source_kind": "gene_lookup",
                            "source_file": _rel_display(fp, self.root),
                            "source_manifest": _rel_display(gl_manifest_path, self.root),
                            "n_rows": n,
                        }
                    )
                    gl_cons = (
                        gl_manifest.get("consensus")
                        if isinstance(gl_manifest.get("consensus"), dict)
                        else {}
                    )
                    for item in gl_cons.get("models") or []:
                        if not isinstance(item, dict):
                            continue
                        slug = _clean(item.get("model_slug"))
                        if not slug:
                            continue
                        info["models"][slug] = {
                            "model_slug": slug,
                            "model_name": _clean(item.get("model_name")),
                            "model_class": _clean(item.get("model_class")),
                            "status": _clean(item.get("status")),
                            "reason": _clean(item.get("reason")),
                            "enabled": item.get("enabled"),
                            "rule": _clean(item.get("rule")),
                            "thresholds": item.get("thresholds"),
                            "counts": item.get("counts"),
                            "n_genes": _opt_int(item.get("n_genes")),
                            "source_file": _clean(item.get("genes_file")),
                            "summary_file": _clean(item.get("summary_file")),
                        }
                    loaded = True
                elif st in ("error", "unavailable"):
                    info["status"] = st
                    info["reason"] = reason
        # 2) Fallback: manifest-declared de_comparison/de_consensus.tsv per model
        if not loaded:
            for slug in sorted(self.models_by_slug):
                comp_dir = self.results_abs / "models" / slug / "de_comparison"
                manifest_path = comp_dir / "de_comparison.manifest.json"
                if not manifest_path.is_file():
                    continue
                manifest, err = _read_json_file(manifest_path)
                if err is not None or not isinstance(manifest, dict):
                    continue
                if manifest.get("step") not in (None, "de_comparison"):
                    continue
                if manifest.get("slug") not in (None, slug):
                    continue
                cblock = (
                    manifest.get("consensus")
                    if isinstance(manifest.get("consensus"), dict)
                    else None
                )
                if cblock is None:
                    continue
                data, st, reason, fp = self._load_declared_tsv(
                    manifest,
                    comp_dir,
                    "de_consensus.tsv",
                    role=f"de_comparison.{slug}.de_consensus",
                    allow_undeclared=True,
                )
                if data is None:
                    if st in ("error", "unavailable"):
                        info["status"] = "partial"
                        info["reason"] = reason
                    continue
                _, rows = data
                n = self._ingest_consensus_rows(rows, source_row_default_slug=slug)
                info["models"][slug] = {
                    "model_slug": slug,
                    "model_name": (self.models_by_slug.get(slug) or {}).get("name"),
                    "model_class": (self.models_by_slug.get(slug) or {}).get("model_class"),
                    "status": _clean(cblock.get("status")),
                    "reason": _clean(cblock.get("status_reason")),
                    "enabled": cblock.get("enabled"),
                    "rule": _clean(cblock.get("rule")),
                    "thresholds": cblock.get("thresholds"),
                    "counts": cblock.get("counts"),
                    "n_genes": _opt_int(cblock.get("n_genes")),
                    "source_file": _rel_display(comp_dir / "de_consensus.tsv", self.root),
                    "summary_file": _rel_display(comp_dir / "de_consensus_summary.tsv", self.root),
                }
                info["n_rows"] += n
                info["status"] = "ok" if info["n_rows"] else "declared_empty"
                info["source_kind"] = "de_comparison"
                info["source_file"] = _rel_display(fp, self.root)
                info["source_manifest"] = _rel_display(manifest_path, self.root)
                loaded = True
        if loaded:
            info["caveat"] = _R("seg.s614")
            for slug, minfo in info["models"].items():
                model = self.models_by_slug.get(slug)
                if model is None:
                    continue
                model["consensus_status"] = minfo.get("status")
                model["consensus_reason"] = minfo.get("reason")
                model["consensus_min_methods"] = (
                    (minfo.get("thresholds") or {}).get("min_methods")
                    if isinstance(minfo.get("thresholds"), dict)
                    else None
                )
            self.gene_data["consensus_models"] = info["models"]
        if "gene_lookup" in self.gene_info or self.gene_info:
            self.gene_info["consensus_file"] = info.get("source_file")
            self.gene_info["consensus_status"] = info.get("status")
            self.gene_info["n_consensus_rows"] = info.get("n_rows", 0)
        self.consensus_info = info

    def _build_gene_stats(self, raw_methods):
        gd = self.gene_data
        stats = {}
        for gid in sorted(raw_methods):
            for slug in sorted(raw_methods[gid]):
                bucket = raw_methods[gid][slug]
                records = [bucket[k] for k in sorted(bucket, key=_method_sort_key)]
                if not records:
                    continue
                methods_out = []
                for rec in records:
                    methods_out.append(
                        {
                            "method_key": rec["method_key"],
                            "method_label": rec["method_label"],
                            "log2fc": rec["log2fc"],
                            "padj": rec["padj"],
                            "direction": rec["direction"],
                            "significance_status": rec["significance_status"],
                            "significant": rec["significant"],
                            "source_file": rec.get("source_file"),
                        }
                    )
                primary = records[0]
                entry = {
                    "gene_id": gid,
                    "model_slug": slug,
                    "model_name": primary.get("model_name"),
                    "model_class": primary.get("model_class"),
                    "method_key": primary["method_key"],
                    "method_label": primary["method_label"],
                    "log2fc": primary["log2fc"],
                    "padj": primary["padj"],
                    "direction": primary["direction"],
                    "significance_status": primary["significance_status"],
                    "significant": bool(primary["significant"]),
                    "methods": methods_out,
                }
                stats.setdefault(
                    gid,
                    {
                        "gene_id": gid,
                        "symbol": gd["symbols"].get(gid),
                        "models": {},
                    },
                )["models"][slug] = entry
                if entry["significant"]:
                    gd["model_significant_genes"].setdefault(slug, set()).add(gid)
                self._ensure_model_from_row(
                    slug,
                    primary.get("model_name"),
                    primary.get("model_class"),
                    primary.get("method_key"),
                    primary.get("method_label"),
                )
        gd["stats"] = stats
        for gid, entry in stats.items():
            if not entry.get("symbol"):
                entry["symbol"] = gd["symbols"].get(gid)

    def _ensure_model_from_row(self, slug, name, cls, method_key=None, method_label=None):
        if slug in self.models_by_slug:
            model = self.models_by_slug[slug]
            if model.get("model_class") in ("unavailable", "unknown") and cls in (
                "inferential",
                "descriptive",
                "correlation",
            ):
                model["model_class"] = cls
                model["model_class_source"] = "gene_lookup.gene_de.tsv"
                if cls == "descriptive":
                    model["method_key"] = _DESCRIPTIVE_METHOD_KEY
                    model["method_label"] = _DESCRIPTIVE_METHOD_LABEL
                    model["descriptive_note"] = (
                        f"Descriptive two-sample model ({_DESCRIPTIVE_METHOD_KEY}): log2FC only, "
                        "no p-values/significance; excluded from inferential findings."
                    )
                if cls == "correlation":
                    model["method_key"] = method_key
                    model["method_label"] = method_label or method_key
                    model["correlation_note"] = (
                        f"Correlation main-test model ({method_key or 'correlation'}): reports r "
                        "(corr_r), p_value and BH padj, not log2FC; excluded from log2FC "
                        "inferential findings and LFC-oriented comparisons."
                    )
            return
        model = _blank_model(slug, name or slug)
        model["model_class"] = (
            cls if cls in ("inferential", "descriptive", "correlation") else "unavailable"
        )
        model["model_class_source"] = "gene_lookup.gene_de.tsv"
        model["manifest_status"] = "not_checked"
        model["status"] = "derived"
        model["status_detail"] = "model metadata derived from gene_lookup gene_de.tsv rows"
        if method_key:
            model["method_key"] = method_key
        if method_label:
            model["method_label"] = method_label
        if model["model_class"] == "descriptive":
            model["descriptive_note"] = (
                f"Descriptive two-sample model ({_DESCRIPTIVE_METHOD_KEY}): log2FC only, "
                "no p-values/significance; excluded from inferential findings."
            )
        if model["model_class"] == "correlation":
            model["correlation_note"] = (
                f"Correlation main-test model ({method_key or 'correlation'}): reports r "
                "(corr_r), p_value and BH padj, not log2FC; excluded from log2FC "
                "inferential findings and LFC-oriented comparisons."
            )
        self.models.append(model)
        self.models_by_slug[slug] = model
        self._add_warning(
            "model_not_in_plan",
            slug,
            f"model '{slug}' found in gene_lookup gene_de.tsv but not in plan/config models",
        )

    def _finalize_model_gene_counts(self):
        gd = self.gene_data
        for model in self.models:
            slug = model["slug"]
            model["n_genes_with_de"] = len(gd["model_de_genes"].get(slug, set()))
            model["n_genes_inferential_de"] = len(gd["model_inferential_genes"].get(slug, set()))
            model["n_significant_genes"] = len(gd["model_significant_genes"].get(slug, set()))
            model["n_descriptive_genes"] = len(gd["descriptive_genes_by_model"].get(slug, set()))
            model["n_correlation_genes"] = len(
                gd["correlation_genes_by_model"].get(slug, set())
            )

    def _maybe_fallback_genes(self):
        gd = self.gene_data
        info = self.gene_info
        if gd.get("loaded"):
            return
        fallback = {
            "used": False,
            "source": _rel_display(
                self.results_abs / "cross_model" / "significant_genes.tsv", self.root
            ),
            "reason": None,
            "n_rows": 0,
            "n_genes": 0,
            "limitations": None,
        }
        if self.cross_rows.get("significant_genes"):
            fields, rows = self.cross_rows["significant_genes"]
            raw_methods = {}
            status_ok_rows = 0
            skipped_threshold = 0
            skipped_invalid = 0
            for row in rows:
                slug = _clean(row.get("model_slug")) or _clean(row.get("slug"))
                gid = _clean(row.get("gene_id"))
                if not slug or not gid:
                    skipped_invalid += 1
                    continue
                model = self.models_by_slug.get(slug)
                meta_class = model.get("model_class") if model else "unknown"
                row_class = (_clean(row.get("model_class")) or "").lower()
                if row_class == "descriptive" or meta_class == "descriptive":
                    continue
                if row_class and row_class != "inferential" and meta_class != "inferential":
                    continue
                lfc = _num(
                    row.get("effect_log2fc")
                    if row.get("effect_log2fc") is not None
                    else row.get("log2fc", row.get("log2FC"))
                )
                padj = _num(row.get("padj"))
                if lfc is None or padj is None:
                    skipped_invalid += 1
                    continue
                if not (
                    0 <= padj <= self.options["padj_threshold"]
                    and abs(lfc) >= self.options["lfc_threshold"]
                ):
                    skipped_threshold += 1
                    continue
                direction = (_clean(row.get("direction")) or "").lower()
                if direction not in ("up", "down", "zero"):
                    direction = _direction_from_lfc(lfc)
                sym = _clean(row.get("symbol"))
                if sym and gid not in gd["symbols"]:
                    gd["symbols"][gid] = sym
                name = _clean(row.get("model_name")) or (model.get("name") if model else slug)
                status_ok_rows += 1
                rec = {
                    "gene_id": gid,
                    "symbol": sym,
                    "model_slug": slug,
                    "model_name": name,
                    "model_class": "inferential",
                    "method_key": "cross_model_significant_genes",
                    "method_label": "cross_model significant_genes.tsv (declared fallback)",
                    "log2fc": lfc,
                    "padj": padj,
                    "direction": direction,
                    "significance_status": "inferential (cross_model significant_genes.tsv)",
                    "status": "ok",
                    "significant": True,
                    "source_file": "significant_genes.tsv",
                    "effect_column": "effect_log2fc",
                    "reason": None,
                }
                gd["de_genes"].add(gid)
                gd["universe_de"].add(gid)
                gd["model_de_genes"].setdefault(slug, set()).add(gid)
                gd["model_inferential_genes"].setdefault(slug, set()).add(gid)
                raw_methods.setdefault(gid, {}).setdefault(slug, {})[
                    "cross_model_significant_genes"
                ] = rec
            if skipped_invalid or skipped_threshold:
                self._add_warning(
                    "cross_model_fallback_rows_filtered",
                    "cross_model.significant_genes",
                    f"{skipped_invalid} invalid/NA row(s) and {skipped_threshold} row(s) outside "
                    "overview thresholds were skipped in the fallback",
                )
            self._build_gene_stats(raw_methods)
            gd["universe"] = set(gd["universe_gene_index"]) | set(gd["universe_de"])
            gd["fallback_loaded"] = True
            gd["loaded"] = True
            fallback.update(
                {
                    "used": True,
                    "n_rows": len(rows),
                    "n_genes": len(gd["stats"]),
                    "status": "ok",
                    "limitations": (
                        "Fallback uses only declared cross_model/significant_genes.tsv rows; "
                        "full tested-gene universe, gene_index/annotations, top_effect ranking "
                        "across all tested genes (ranking is limited to declared significant rows) "
                        "and method agreement are unavailable."
                    ),
                }
            )
            info["fallback"] = fallback
            self._add_warning(
                "gene_lookup_fallback_cross_model",
                "gene_lookup",
                "gene_lookup unavailable/disabled; biology fallback uses declared "
                "cross_model/significant_genes.tsv (limited)",
            )
            self.caveats.append(f"{_R('seg.s508')}{_R('seg.s509')}{_R('seg.s510')}")
            if info.get("status") != "not_available":
                self.degraded.append(
                    "gene_lookup unavailable/disabled: fallback to cross_model/significant_genes.tsv"
                )
            self._finalize_model_gene_counts()
            return
        fallback["reason"] = (
            "gene_lookup unavailable/disabled and declared cross_model/significant_genes.tsv "
            "is not available"
        )
        info["fallback"] = fallback
        if info.get("status") != "not_available":
            self.degraded.append("gene_lookup unavailable and no fallback biology source")
        self.caveats.append(f"{_R('seg.s511')}cross_model/significant_genes.tsv.")

    # ------------------------------------------------------------------
    # Gene families
    # ------------------------------------------------------------------
    def _load_gene_families(self):
        fam_dir = self.results_abs / "gene_families"
        manifest_path = fam_dir / "gene_families.manifest.json"
        disabled = self._step_disabled_reason("gene_families")
        info = {
            "status": "unavailable",
            "status_detail": None,
            "manifest_path": _rel_display(manifest_path, self.root),
            "manifest_status": None,
            "manifest_sources": [],
            "default_source": None,
            "families_table": _rel_display(fam_dir / "gene_families.tsv", self.root),
            "families_raw": {},
            "tables_status": {},
            "manifest_counts": {"n_families": None, "n_memberships": None, "n_genes": None},
            "manifest_warnings": [],
            "index_mismatches": 0,
        }
        manifest, st, reason = self._load_manifest_source(
            manifest_path,
            "gene_families",
            disabled_reason=disabled,
            warning_code="gene_families_manifest_unavailable",
        )
        if manifest is None:
            info["status"] = st
            info["status_detail"] = reason
            if st in ("unavailable", "error"):
                self.degraded.append(f"gene_families manifest: {st}: {reason}")
            self.fam_info = info
            return
        info["manifest_status"] = _clean(manifest.get("status"))
        info["manifest_sources"] = _normalize_family_sources(manifest.get("sources"))
        for src in info["manifest_sources"]:
            for w in src.get("warnings") or []:
                self._add_warning(
                    "family_source_warning",
                    src.get("source") or "unknown",
                    str(w),
                )
        info["default_source"] = _clean(manifest.get("default_source"))
        info["manifest_counts"] = {
            "n_families": _opt_int(manifest.get("n_families")),
            "n_memberships": _opt_int(manifest.get("n_memberships")),
            "n_genes": _opt_int(manifest.get("n_genes")),
        }
        raw_warnings = manifest.get("warnings")
        if isinstance(raw_warnings, list):
            info["manifest_warnings"] = list(raw_warnings)
        elif raw_warnings not in (None, "", "NA"):
            info["manifest_warnings"] = [raw_warnings]
        for item in info["manifest_warnings"]:
            if isinstance(item, dict):
                code = (
                    _clean(item.get("code")) or _clean(item.get("warning_code")) or "family_warning"
                )
                target = _clean(item.get("target")) or "gene_families"
                msg = _clean(item.get("message")) or _clean(item.get("detail")) or str(item)
            else:
                code, target, msg = "family_warning", "gene_families", str(item)
            self._add_warning(code, target, msg)
        manifest_status = (info["manifest_status"] or "").strip().lower()
        if (
            manifest_status
            and not _source_status_ok(info["manifest_status"])
            and manifest_status.startswith(("error", "fail", "unavailable"))
        ):
            info["status"] = "error"
            info["status_detail"] = f"gene_families manifest status={info['manifest_status']}"
            self.degraded.append(f"gene_families: {info['status_detail']}")
            self.fam_info = info
            return
        data, tst, treason, _fp = self._load_declared_tsv(
            manifest,
            fam_dir,
            "gene_families.tsv",
            role="gene_families.families",
            allow_undeclared=False,
        )
        info["tables_status"]["gene_families.tsv"] = tst
        if data is None:
            info["status"] = "unavailable" if tst in ("unavailable", "not_declared") else "error"
            info["status_detail"] = f"gene_families.tsv {tst}: {treason}"
            self.degraded.append(f"gene_families: {info['status_detail']}")
            self.fam_info = info
            return
        fields, rows = data
        required = ["family_id", "family_source", "gene_id"]
        missing = [c for c in required if c not in fields]
        if missing:
            info["status"] = "error"
            info["status_detail"] = "gene_families.tsv missing required column(s): " + ", ".join(
                missing
            )
            self._add_warning(
                "gene_families_table_invalid", "gene_families.tsv", info["status_detail"]
            )
            self.degraded.append(f"gene_families: {info['status_detail']}")
            self.fam_info = info
            return
        sources_by_name = {}
        for s in info["manifest_sources"]:
            sources_by_name.setdefault(s["source"], s)
        families_raw = {}
        skipped_rows = 0
        duplicate_members = 0
        for row in rows:
            family_id = _clean(row.get("family_id"))
            family_source = _clean(row.get("family_source"))
            gene_id = _clean(row.get("gene_id"))
            if not family_id or not family_source or not gene_id:
                skipped_rows += 1
                continue
            key = (family_source, family_id)
            fam = families_raw.get(key)
            if fam is None:
                src_meta = sources_by_name.get(family_source) or {}
                fam = {
                    "family_source": family_source,
                    "family_id": family_id,
                    "family_name": _clean(row.get("family_name")) or family_id,
                    "family_source_version": (
                        _clean(row.get("family_source_version")) or src_meta.get("source_version")
                    ),
                    "members": [],
                    "member_symbols": {},
                    "index_n_genes": None,
                }
                families_raw[key] = fam
            else:
                if not fam.get("family_name") or fam["family_name"] == family_id:
                    nm = _clean(row.get("family_name"))
                    if nm:
                        fam["family_name"] = nm
                if not fam.get("family_source_version"):
                    fam["family_source_version"] = _clean(row.get("family_source_version")) or (
                        sources_by_name.get(family_source) or {}
                    ).get("source_version")
            if gene_id in fam["member_symbols"]:
                pass
            # unique membership per (source, family, gene)
            if gene_id in fam["members"]:
                duplicate_members += 1
            else:
                fam["members"].append(gene_id)
            sym = _clean(row.get("gene_symbol"))
            if sym:
                fam["member_symbols"].setdefault(gene_id, sym)
                if gene_id not in self.gene_data["symbols"]:
                    self.gene_data["symbols"][gene_id] = sym
        if skipped_rows:
            self._add_warning(
                "gene_families_rows_skipped",
                "gene_families.tsv",
                f"{skipped_rows} row(s) with empty family_source/family_id/gene_id skipped",
            )
        if duplicate_members:
            self._add_warning(
                "duplicate_family_member_rows",
                "gene_families.tsv",
                f"{duplicate_members} duplicate (family_source, family_id, gene_id) row(s) collapsed",
            )
        data_idx, st_idx, reason_idx, _ = self._load_declared_tsv(
            manifest,
            fam_dir,
            "family_index.tsv",
            role="gene_families.family_index",
            allow_undeclared=True,
        )
        info["tables_status"]["family_index.tsv"] = st_idx
        index_problem = None
        if st_idx not in ("ok", "not_declared"):
            index_problem = f"family_index.tsv {st_idx}: {reason_idx}"
        index_used = False
        if data_idx is not None:
            fields_idx, rows_idx = data_idx
            if "family_source" in fields_idx and "family_id" in fields_idx:
                index_used = True
                for row in rows_idx:
                    family_source = _clean(row.get("family_source"))
                    family_id = _clean(row.get("family_id"))
                    if not family_source or not family_id:
                        continue
                    key = (family_source, family_id)
                    fam = families_raw.get(key)
                    if fam is None:
                        fam = {
                            "family_source": family_source,
                            "family_id": family_id,
                            "family_name": _clean(row.get("family_name")) or family_id,
                            "family_source_version": (
                                _clean(row.get("family_source_version"))
                                or (sources_by_name.get(family_source) or {}).get("source_version")
                            ),
                            "members": [],
                            "member_symbols": {},
                            "index_n_genes": None,
                        }
                        families_raw[key] = fam
                        self._add_warning(
                            "family_index_only_entry",
                            f"{family_source}:{family_id}",
                            "family listed in family_index.tsv has no rows in gene_families.tsv",
                        )
                    else:
                        if row.get("family_name") and (
                            not fam.get("family_name") or fam["family_name"] == family_id
                        ):
                            fam["family_name"] = (
                                _clean(row.get("family_name")) or fam["family_name"]
                            )
                        if row.get("family_source_version") and not fam.get(
                            "family_source_version"
                        ):
                            fam["family_source_version"] = _clean(row.get("family_source_version"))
                    n_decl = _opt_int(row.get("n_genes"))
                    if n_decl is not None:
                        fam["index_n_genes"] = n_decl
                # validate index counts against actual long-format membership
                for key, fam in sorted(families_raw.items()):
                    n_decl = fam.get("index_n_genes")
                    actual = len(fam["members"])
                    if n_decl is not None and n_decl != actual:
                        info["index_mismatches"] += 1
                        self._add_warning(
                            "family_index_size_mismatch",
                            f"{key[0]}:{key[1]}",
                            f"family_index.tsv n_genes={n_decl} != gene_families.tsv unique members={actual}",
                        )
            else:
                info["tables_status"]["family_index.tsv"] = "invalid"
                self._add_warning(
                    "family_index_invalid",
                    "family_index.tsv",
                    "family_index.tsv missing family_source/family_id column",
                )
        info["families_raw"] = families_raw
        info["index_used"] = index_used
        info["status"] = "ok" if families_raw else "empty"
        info["status_detail"] = (
            f"families={len(families_raw)}; manifest status={info['manifest_status'] or 'ok'}; "
            f"family_index={'used' if index_used else 'aggregated from gene_families.tsv'}"
        )
        if info["index_mismatches"]:
            info["status_detail"] += f"; index mismatches={info['index_mismatches']}"
        if index_problem:
            info["status_detail"] += f"; {index_problem}"
            self.degraded.append(f"gene_families: {index_problem}")
        self.fam_info = info
        self._build_family_summaries_and_items()

    def _symbol_for(self, gid):
        return self.gene_data["symbols"].get(gid)

    def _inferential_slugs(self):
        return [m["slug"] for m in self.models if m.get("model_class") == "inferential"]

    def _build_family_summaries_and_items(self):
        info = self.fam_info
        families_raw = info.get("families_raw") or {}
        if info.get("status") not in ("ok", "empty"):
            self.family_summaries = []
            self.family_items = []
            self._finalize_family_payload()
            return
        gd = self.gene_data
        universe = gd.get("universe") or set()
        de_genes = gd.get("de_genes") or set()
        stats = gd.get("stats") or {}
        inferential = self._inferential_slugs()
        model_order = {slug: i for i, slug in enumerate(inferential)}
        symbols = gd.get("symbols") or {}
        summaries = []
        for key in sorted(families_raw):
            fam = families_raw[key]
            members = list(fam["members"])
            n_total = len(members)
            measured = [g for g in members if g in universe]
            de_members = [g for g in measured if g in de_genes]
            per_model_counts = {slug: 0 for slug in inferential}
            directions = {"up": 0, "down": 0, "opposite_genes": 0}
            top_entries = []
            for g in measured:
                entry = stats.get(g)
                if not entry:
                    continue
                sig_slugs = []
                dirs = []
                min_padj = None
                max_abs = 0.0
                for slug in inferential:
                    me = entry["models"].get(slug)
                    if not me:
                        continue
                    lfc = me.get("log2fc")
                    padj = me.get("padj")
                    if lfc is not None and math.isfinite(lfc):
                        max_abs = max(max_abs, abs(lfc))
                    if padj is not None and math.isfinite(padj):
                        if min_padj is None or padj < min_padj:
                            min_padj = padj
                    if me.get("significant"):
                        sig_slugs.append(slug)
                        d = me.get("direction")
                        if d in ("up", "down"):
                            dirs.append(d)
                            directions[d] += 1
                if sig_slugs:
                    for slug in sig_slugs:
                        per_model_counts[slug] = per_model_counts.get(slug, 0) + 1
                    opposite = "up" in dirs and "down" in dirs
                    if opposite:
                        directions["opposite_genes"] += 1
                    if opposite:
                        gene_dir = "opposite"
                    elif "up" in dirs:
                        gene_dir = "up"
                    elif "down" in dirs:
                        gene_dir = "down"
                    else:
                        gene_dir = None
                    top_entries.append(
                        {
                            "gene_id": g,
                            "symbol": symbols.get(g),
                            "n_significant_models": len(sig_slugs),
                            "models": sig_slugs,
                            "best_padj": min_padj,
                            "max_abs_log2fc": max_abs,
                            "direction": gene_dir,
                        }
                    )
            top_entries.sort(
                key=lambda x: (
                    -x["n_significant_models"],
                    x["best_padj"] if x["best_padj"] is not None else float("inf"),
                    -x["max_abs_log2fc"],
                    x["gene_id"],
                )
            )
            n_sig = len(top_entries)
            fraction = (n_sig / len(measured)) if measured else None
            models_sig = [
                {
                    "model_slug": slug,
                    "model_name": self.models_by_slug.get(slug, {}).get("name") or slug,
                    "n_significant_genes": per_model_counts.get(slug, 0),
                }
                for slug in inferential
                if per_model_counts.get(slug, 0) > 0
            ]
            models_sig_text = ";".join(
                f"{x['model_slug']}:{x['n_significant_genes']}" for x in models_sig
            )
            top_genes = top_entries[:10]
            top_genes_text = ";".join(f"{t['gene_id']}|{t.get('symbol') or ''}" for t in top_genes)
            source = fam["family_source"]
            fid = fam["family_id"]
            anchor = family_anchor(source, fid)
            finding_id = None
            if n_sig > 0:
                finding_id = _finding_id(
                    "family_candidate",
                    "family",
                    f"{source}:{fid}",
                    {"family_source": source, "family_id": fid},
                )
            summary = {
                "family_source": source,
                "family_id": fid,
                "family_name": fam.get("family_name") or fid,
                "family_source_version": fam.get("family_source_version"),
                "anchor": anchor,
                "n_genes_total": n_total,
                "n_genes_measured": len(measured),
                "n_genes_in_universe": len(measured),
                "n_genes_with_de": len(de_members),
                "n_significant_genes": n_sig,
                "n_models_with_significant": len(models_sig),
                "n_significant_by_model": per_model_counts,
                "models_significant": models_sig,
                "models_significant_text": models_sig_text,
                "fraction_significant": fraction,
                "fraction_denominator": "n_genes_measured",
                "directions": directions,
                "top_genes": top_genes,
                "top_genes_text": top_genes_text,
                "finding_id": finding_id,
            }
            summaries.append(summary)
        self.family_summaries = sorted(
            summaries,
            key=lambda s: (
                s["family_source"],
                -s["n_significant_genes"],
                0 if s["fraction_significant"] is not None else 1,
                -(s["fraction_significant"] or 0.0),
                s["family_id"],
            ),
        )
        # Embed families (global ranking by significance) within caps
        opts = self.options
        cap_f = int(opts["max_families_embedded"])
        cap_m = int(opts["max_family_members_embedded"])
        ranked = sorted(
            self.family_summaries,
            key=lambda s: (
                -s["n_significant_genes"],
                0 if s["fraction_significant"] is not None else 1,
                -(s["fraction_significant"] or 0.0),
                -s["n_genes_measured"],
                s["family_source"],
                s["family_id"],
            ),
        )
        remaining = cap_m
        total_members_all = sum(s["n_genes_total"] for s in self.family_summaries)
        embedded_members_total = 0
        items = []
        embedded_keys = set()
        for summary in ranked[:cap_f]:
            key = (summary["family_source"], summary["family_id"])
            fam = families_raw[key]
            members = fam["members"]
            records = self._member_records(members, inferential, model_order)
            take = records[:remaining] if remaining > 0 else []
            remaining -= len(take)
            embedded_members_total += len(take)
            item = dict(summary)
            item["members"] = take
            item["members_total"] = len(members)
            item["members_embedded"] = len(take)
            item["members_omitted"] = len(members) - len(take)
            item["members_truncated"] = len(take) < len(members)
            items.append(item)
            embedded_keys.add(key)
        self.family_items = items
        self._embedded_family_keys = embedded_keys
        total_families = len(self.family_summaries)
        self.truncation["families_embedded"] = {
            "cap": cap_f,
            "total": total_families,
            "shown": len(items),
            "omitted": max(0, total_families - len(items)),
            "truncated": total_families > len(items),
            "full_data_file": "family_summary.tsv",
        }
        self.truncation["family_members_embedded"] = {
            "cap": cap_m,
            "total": total_members_all,
            "shown": embedded_members_total,
            "omitted": max(0, total_members_all - embedded_members_total),
            "truncated": total_members_all > embedded_members_total,
            "full_data_file": "family_summary.tsv",
        }
        self._finalize_family_payload()

    def _member_records(self, members, inferential, model_order):
        gd = self.gene_data
        symbols = gd.get("symbols") or {}
        universe = gd.get("universe") or set()
        de_genes = gd.get("de_genes") or set()
        stats = gd.get("stats") or {}
        records = []
        for gid in set(members):
            entry = stats.get(gid) or {}
            per_model = {}
            sig_slugs = []
            min_padj = None
            max_abs = 0.0
            for slug in inferential:
                me = (entry.get("models") or {}).get(slug)
                if not me:
                    continue
                per_model[slug] = {
                    "model_class": me.get("model_class"),
                    "method_key": me.get("method_key"),
                    "method_label": me.get("method_label"),
                    "log2fc": me.get("log2fc"),
                    "padj": me.get("padj"),
                    "direction": me.get("direction"),
                    "significant": bool(me.get("significant")),
                    "significance_status": me.get("significance_status"),
                }
                lfc = me.get("log2fc")
                padj = me.get("padj")
                if lfc is not None and math.isfinite(lfc):
                    max_abs = max(max_abs, abs(lfc))
                if padj is not None and math.isfinite(padj):
                    if min_padj is None or padj < min_padj:
                        min_padj = padj
                if me.get("significant"):
                    sig_slugs.append(slug)
            records.append(
                {
                    "gene_id": gid,
                    "symbol": symbols.get(gid) or entry.get("symbol"),
                    "in_universe": gid in universe,
                    "has_de": gid in de_genes,
                    "significant_models": sig_slugs,
                    "n_significant_models": len(sig_slugs),
                    "best_padj": min_padj,
                    "max_abs_log2fc": max_abs,
                    "per_model": per_model,
                }
            )
        records.sort(
            key=lambda r: (
                -r["n_significant_models"],
                r["best_padj"] if r["best_padj"] is not None else float("inf"),
                -r["max_abs_log2fc"],
                r["gene_id"],
            )
        )
        return records

    def _finalize_family_payload(self):
        info = self.fam_info
        status = info.get("status") or "unavailable"
        status_detail = info.get("status_detail")
        sources = info.get("manifest_sources") or []
        total_families = len(self.family_summaries)
        total_members = sum(s["n_genes_total"] for s in self.family_summaries)
        # available sources for UI selector (only embedded items shown)
        embedded_counts = {}
        for item in self.family_items:
            embedded_counts[item["family_source"]] = (
                embedded_counts.get(item["family_source"], 0) + 1
            )
        total_by_source = {}
        for s in self.family_summaries:
            total_by_source[s["family_source"]] = total_by_source.get(s["family_source"], 0) + 1
        source_order = []
        for s in sources:
            name = s.get("source")
            if name and name not in source_order:
                source_order.append(name)
        if info.get("default_source") and info["default_source"] not in source_order:
            source_order.insert(0, info["default_source"])
        for name in sorted(total_by_source):
            if name not in source_order:
                source_order.append(name)
        available_sources = []
        for name in source_order:
            if name in total_by_source:
                available_sources.append(
                    {
                        "source": name,
                        "n_families_embedded": embedded_counts.get(name, 0),
                        "n_families_total": total_by_source.get(name, 0),
                    }
                )
        default_source = info.get("default_source")
        if default_source not in [s["source"] for s in available_sources]:
            for s in available_sources:
                if s["n_families_embedded"] > 0:
                    default_source = s["source"]
                    break
            else:
                default_source = available_sources[0]["source"] if available_sources else None
        trunc = {
            "families_embedded": self.truncation.get("families_embedded"),
            "family_members_embedded": self.truncation.get("family_members_embedded"),
        }
        self.families_payload = {
            "status": status,
            "status_detail": status_detail,
            "manifest_status": info.get("manifest_status"),
            "default_source": default_source,
            "sources": sources,
            "available_sources": available_sources,
            "n_families_total": total_families,
            "n_memberships_total": total_members,
            "manifest_counts": info.get("manifest_counts"),
            "families_embedded": len(self.family_items),
            "families_omitted": max(0, total_families - len(self.family_items)),
            "members_embedded": (
                self.truncation.get("family_members_embedded", {}).get("shown", 0)
            ),
            "members_omitted": (
                self.truncation.get("family_members_embedded", {}).get("omitted", 0)
            ),
            "truncation": trunc,
            "items": self.family_items,
            "index_used": bool(info.get("index_used")),
            "manifest_warnings": info.get("manifest_warnings") or [],
        }

    # ------------------------------------------------------------------
    # Findings
    # ------------------------------------------------------------------
    def _make_finding(
        self,
        finding_type,
        severity,
        subject_type,
        subject_id,
        label,
        models,
        evidence,
        caveat,
        source_kind,
        source_file,
        source_manifest,
        deep_link,
        discriminator=None,
    ):
        fid = _finding_id(finding_type, subject_type, subject_id, discriminator)
        return {
            "finding_id": fid,
            "type": finding_type,
            "severity": severity,
            "subject_type": subject_type,
            "subject_id": str(subject_id) if subject_id is not None else "",
            "label": label,
            "models": list(models or []),
            "evidence": evidence if isinstance(evidence, dict) else {},
            "caveat": caveat,
            "source": {
                "kind": source_kind,
                "manifest": source_manifest,
                "file": source_file,
            },
            "source_kind": source_kind,
            "source_file": source_file,
            "source_manifest": source_manifest,
            "deep_link": deep_link,
        }

    def _gene_source(self, file_key="gene_de"):
        if self.gene_data.get("fallback_loaded") and not self.gene_data.get("native_loaded"):
            fallback_source = _rel_display(
                self.results_abs / "cross_model" / "significant_genes.tsv", self.root
            )
            manifest = _rel_display(
                self.results_abs / "cross_model" / "cross_model.manifest.json", self.root
            )
            return "cross_model", fallback_source, manifest
        manifest = _rel_display(
            self.results_abs / "gene_lookup" / "gene_lookup.manifest.json", self.root
        )
        if file_key == "agreement":
            source = self.gene_info.get("agreement_file") or _rel_display(
                self.results_abs / "gene_lookup" / "gene_method_agreement.tsv", self.root
            )
        else:
            source = self.gene_info.get("gene_de_file") or _rel_display(
                self.results_abs / "gene_lookup" / "gene_de.tsv", self.root
            )
        return "gene_lookup", source, manifest

    def _consensus_source(self, slug):
        info = self.consensus_info or {}
        if info.get("source_kind") == "gene_lookup" and info.get("source_file"):
            return (
                "gene_lookup",
                info.get("source_file"),
                info.get("source_manifest"),
            )
        rel = _rel_display(
            self.results_abs / "models" / slug / "de_comparison" / "de_consensus.tsv",
            self.root,
        )
        manifest = _rel_display(
            self.results_abs / "models" / slug / "de_comparison" / "de_comparison.manifest.json",
            self.root,
        )
        return "de_comparison", rel, manifest

    def _significant(self, lfc, padj):
        if lfc is None or padj is None:
            return False
        if not (math.isfinite(lfc) and math.isfinite(padj)):
            return False
        return (
            0 <= padj <= self.options["padj_threshold"]
            and abs(lfc) >= self.options["lfc_threshold"]
        )

    def _build_biology_findings(self):
        cats = {
            "shared": [],
            "top_effect": [],
            "method_disagreement": [],
            "family_candidate": [],
        }
        if not self.gene_data.get("loaded"):
            return cats
        gd = self.gene_data
        stats = gd.get("stats") or {}
        symbols = gd.get("symbols") or {}
        inferential = self._inferential_slugs()
        n_inf = len(inferential)
        min_models = int(self.options["min_models"])
        required = min_models if n_inf >= min_models else n_inf
        padj_thr = self.options["padj_threshold"]
        lfc_thr = self.options["lfc_threshold"]
        consensus_by_key = gd.get("consensus") or {}
        src_kind, src_file, src_manifest = self._gene_source("gene_de")
        # ---- shared / robust hits ------------------------------------------
        if n_inf > 0 and required >= 1:
            for gid in sorted(stats):
                entry = stats[gid]
                sig_slugs = []
                model_ev = {}
                cons_by_model = {}
                best_padj = None
                max_abs = 0.0
                directions = {}
                for slug in inferential:
                    me = entry["models"].get(slug)
                    if not me:
                        continue
                    c_rec = consensus_by_key.get((gid, slug))
                    if c_rec:
                        cons_by_model[slug] = {
                            "consensus_status": c_rec.get("consensus_status"),
                            "consensus_direction": c_rec.get("consensus_direction"),
                            "n_methods_available": c_rec.get("n_methods_available"),
                            "n_methods_significant": c_rec.get("n_methods_significant"),
                            "n_methods_significant_up": c_rec.get("n_methods_significant_up"),
                            "n_methods_significant_down": c_rec.get("n_methods_significant_down"),
                            "n_methods_agreeing": c_rec.get("n_methods_agreeing"),
                            "min_padj": c_rec.get("min_padj"),
                            "max_abs_log2fc": c_rec.get("max_abs_log2fc"),
                            "consensus_rank": c_rec.get("consensus_rank"),
                            "significant_methods": c_rec.get("significant_methods"),
                            "missing_methods": c_rec.get("missing_methods"),
                        }
                    lfc = me.get("log2fc")
                    padj = me.get("padj")
                    if lfc is not None and math.isfinite(lfc):
                        max_abs = max(max_abs, abs(lfc))
                    if padj is not None and math.isfinite(padj):
                        if best_padj is None or padj < best_padj:
                            best_padj = padj
                    if me.get("significant"):
                        sig_slugs.append(slug)
                        d = me.get("direction")
                        if d in ("up", "down"):
                            directions[str(d)] = directions.get(str(d), 0) + 1
                    model_ev[slug] = {
                        "model_name": me.get("model_name")
                        or self.models_by_slug.get(slug, {}).get("name"),
                        "model_class": me.get("model_class"),
                        "method_key": me.get("method_key"),
                        "method_label": me.get("method_label"),
                        "log2fc": lfc,
                        "padj": padj,
                        "direction": me.get("direction"),
                        "significant": bool(me.get("significant")),
                        "significance_status": me.get("significance_status"),
                        "methods": me.get("methods") or [],
                    }
                if len(sig_slugs) < required:
                    continue
                ftype = "robust_hit" if len(sig_slugs) == n_inf else "shared_hit"
                has_up = any(entry["models"].get(s, {}).get("direction") == "up" for s in sig_slugs)
                has_down = any(
                    entry["models"].get(s, {}).get("direction") == "down" for s in sig_slugs
                )
                opposite = bool(has_up and has_down)
                concordance = "opposite" if opposite else "concordant"
                severity = "warning" if opposite else "notable"
                sym = symbols.get(gid) or entry.get("symbol")
                label = f"{sym} ({gid})" if sym else gid
                evidence = {
                    "gene_id": gid,
                    "symbol": sym,
                    "thresholds": {
                        "padj_threshold": padj_thr,
                        "lfc_threshold": lfc_thr,
                        "min_models": min_models,
                        "required_models": required,
                        "n_inferential_models": n_inf,
                    },
                    "n_significant_models": len(sig_slugs),
                    "n_inferential_models": n_inf,
                    "models_significant": sig_slugs,
                    "directions": directions,
                    "direction_concordance": concordance,
                    "opposite_direction": opposite,
                    "models": model_ev,
                }
                consensus_present = bool(cons_by_model)
                consensus_qualified = None
                if consensus_present:
                    cons_robust_models = [
                        s
                        for s in sig_slugs
                        if (cons_by_model.get(s) or {}).get("consensus_status")
                        == "robust_consensus"
                    ]
                    cons_mismatch_models = [
                        s
                        for s in sig_slugs
                        if (cons_by_model.get(s) or {}).get("consensus_status")
                        in ("direction_conflict", "method_disagreement")
                    ]
                    consensus_qualified = bool(
                        all(s in cons_by_model for s in sig_slugs)
                        and len(cons_robust_models) == len(sig_slugs)
                        and not cons_mismatch_models
                    )
                    evidence.update(
                        {
                            "consensus_qualified": consensus_qualified,
                            "consensus_by_model": cons_by_model,
                            "consensus_robust_models": cons_robust_models,
                            "consensus_mismatch_models": cons_mismatch_models,
                        }
                    )
                if opposite:
                    caveat = f"{_R('seg.s512')}{_R('seg.s513')}"
                else:
                    caveat = f"{_R('seg.s514')}{_R('seg.s515')}"
                if consensus_present:
                    caveat = f"{caveat} {_R('seg.s614')}"
                cats["shared"].append(
                    self._make_finding(
                        ftype,
                        severity,
                        "gene",
                        gid,
                        label,
                        sig_slugs,
                        evidence,
                        caveat,
                        src_kind,
                        src_file,
                        src_manifest,
                        self._gene_link(gid, model=sig_slugs[0] if len(sig_slugs) == 1 else None),
                        discriminator={},
                    )
                )
        # ---- top_effect per inferential model ------------------------------
        top_per_model = {}
        top_total_candidates = 0
        top_total_shown = 0
        top_cap = int(self.options["max_gene_findings"])
        for slug in inferential:
            candidates = []
            for gid in sorted(stats):
                me = stats[gid]["models"].get(slug)
                if not me or not me.get("significant"):
                    continue
                lfc = me.get("log2fc")
                padj = me.get("padj")
                candidates.append((gid, me))
            candidates.sort(
                key=lambda item: (
                    item[1]["padj"] if item[1]["padj"] is not None else float("inf"),
                    -(abs(item[1]["log2fc"]) if item[1]["log2fc"] is not None else 0.0),
                    item[0],
                )
            )
            total = len(candidates)
            top_total_candidates += total
            shown = candidates[:top_cap] if top_cap >= 0 else candidates
            top_total_shown += len(shown)
            top_per_model[slug] = {
                "cap": top_cap,
                "total": total,
                "shown": len(shown),
                "omitted": max(0, total - len(shown)),
                "truncated": total > len(shown),
            }
            for rank, (gid, me) in enumerate(shown, start=1):
                sym = symbols.get(gid) or stats[gid].get("symbol")
                label = f"{sym} ({gid})" if sym else gid
                evidence = {
                    "gene_id": gid,
                    "symbol": sym,
                    "model_slug": slug,
                    "model_name": me.get("model_name")
                    or self.models_by_slug.get(slug, {}).get("name"),
                    "model_class": "inferential",
                    "rank": rank,
                    "method_key": me.get("method_key"),
                    "method_label": me.get("method_label"),
                    "log2fc": me.get("log2fc"),
                    "padj": me.get("padj"),
                    "direction": me.get("direction"),
                    "significant": True,
                    "significance_status": me.get("significance_status"),
                    "methods": me.get("methods") or [],
                    "thresholds": {
                        "padj_threshold": padj_thr,
                        "lfc_threshold": lfc_thr,
                    },
                    "ranking": "padj asc, |log2fc| desc, gene_id",
                }
                caveat = f"{_R('seg.s516')}{_R('seg.s517')}"
                cats["top_effect"].append(
                    self._make_finding(
                        "top_effect",
                        "info",
                        "gene",
                        gid,
                        label,
                        [slug],
                        evidence,
                        caveat,
                        src_kind,
                        src_file,
                        src_manifest,
                        self._gene_link(gid, model=slug),
                        discriminator={"model_slug": slug, "dataset": "top_effect"},
                    )
                )
        # ---- method disagreement -------------------------------------------
        agr_src_kind, agr_src_file, agr_src_manifest = self._gene_source("agreement")
        if self.gene_data.get("fallback_loaded") and not self.gene_data.get("native_loaded"):
            agr_src_kind, agr_src_file, agr_src_manifest = (
                "gene_lookup",
                _rel_display(
                    self.results_abs / "gene_lookup" / "gene_method_agreement.tsv", self.root
                ),
                _rel_display(
                    self.results_abs / "gene_lookup" / "gene_lookup.manifest.json", self.root
                ),
            )
        seen_pairs = set()
        existing_disagreement_keys = set()
        for row in gd.get("agreement_rows") or []:
            gid = _clean(row.get("gene_id"))
            slug = _clean(row.get("model_slug"))
            if not gid or not slug:
                continue
            model = self.models_by_slug.get(slug)
            if model is not None and model.get("model_class") == "descriptive":
                continue
            ka = _clean(row.get("method_key_a")) or "method_a"
            kb = _clean(row.get("method_key_b")) or "method_b"
            pair_key = (gid, slug, tuple(sorted((ka, kb))))
            if pair_key in seen_pairs:
                continue
            seen_pairs.add(pair_key)
            la = _num(row.get("log2fc_a"))
            lb = _num(row.get("log2fc_b"))
            pa = _num(row.get("padj_a"))
            pb = _num(row.get("padj_b"))
            sig_a = self._significant(la, pa)
            sig_b = self._significant(lb, pb)
            raw_sign = (_clean(row.get("sign_agreement")) or "").lower()
            lfc_sign_opposite = bool(
                la is not None and lb is not None and la != 0 and lb != 0 and ((la > 0) != (lb > 0))
            )
            sign_disagree = raw_sign in ("disagree", "false", "0", "no") or lfc_sign_opposite
            both_sig_opposite = bool(sig_a and sig_b and lfc_sign_opposite)
            threshold_disagreement = bool(sig_a != sig_b and not both_sig_opposite)
            if not (sign_disagree or both_sig_opposite or threshold_disagreement):
                continue
            if both_sig_opposite or (sign_disagree and (sig_a or sig_b)):
                severity = "warning"
            elif threshold_disagreement:
                severity = "notable"
            else:
                severity = "notable"
            sym = gd["symbols"].get(gid)
            label = f"{sym} ({gid}{_R('seg.s518')}" if sym else f"{gid}{_R('seg.s519')}"
            ml_a = _clean(row.get("method_label_a")) or ka
            ml_b = _clean(row.get("method_label_b")) or kb
            evidence = {
                "gene_id": gid,
                "symbol": sym,
                "model_slug": slug,
                "model_name": model.get("name") if model else _clean(row.get("model_name")),
                "method_key_a": ka,
                "method_label_a": ml_a,
                "method_key_b": kb,
                "method_label_b": ml_b,
                "log2fc_a": la,
                "log2fc_b": lb,
                "padj_a": pa,
                "padj_b": pb,
                "significant_a": sig_a,
                "significant_b": sig_b,
                "sign_agreement_raw": _clean(row.get("sign_agreement")),
                "sign_disagreement": sign_disagree,
                "both_significant_opposite_direction": both_sig_opposite,
                "threshold_disagreement": threshold_disagreement,
                "pair_spearman_log2fc": _num(row.get("pair_spearman_log2fc")),
                "pair_pearson_log2fc": _num(row.get("pair_pearson_log2fc")),
                "pair_kendall_log2fc": _num(row.get("pair_kendall_log2fc")),
                "pair_n_sign_disagreements": _opt_int(row.get("pair_n_sign_disagreements")),
                "pair_n_both_significant_opposite_direction": _opt_int(
                    row.get("pair_n_both_significant_opposite_direction")
                ),
                "pair_status": _clean(row.get("pair_status")),
                "thresholds": {
                    "padj_threshold": padj_thr,
                    "lfc_threshold": lfc_thr,
                },
            }
            caveat = f"{_R('seg.s520')}{_R('seg.s521')}"
            cats["method_disagreement"].append(
                self._make_finding(
                    "method_disagreement",
                    severity,
                    "gene",
                    gid,
                    label,
                    [slug],
                    evidence,
                    caveat,
                    agr_src_kind,
                    agr_src_file,
                    agr_src_manifest,
                    self._gene_link(gid, model=slug),
                    discriminator={
                        "model_slug": slug,
                        "method_key_a": ka,
                        "method_key_b": kb,
                        "pair": [min(ka, kb), max(ka, kb)],
                    },
                )
            )
            existing_disagreement_keys.add((gid, slug))
        # ---- consensus-derived method disagreement (deduplicated) ----------
        for (gid, slug), c_rec in sorted(consensus_by_key.items()):
            status = _clean(c_rec.get("consensus_status")) or ""
            if status not in ("direction_conflict", "method_disagreement"):
                continue
            if (gid, slug) in existing_disagreement_keys:
                continue
            model = self.models_by_slug.get(slug)
            if model is not None and model.get("model_class") == "descriptive":
                continue
            sym = gd["symbols"].get(gid)
            label = (
                f"{sym} ({gid}{_R('seg.s613')}{status})"
                if sym
                else f"{gid}{_R('seg.s613')}{status}"
            )
            severity = "warning" if status == "direction_conflict" else "notable"
            evidence = {
                "gene_id": gid,
                "symbol": sym,
                "model_slug": slug,
                "model_name": model.get("name") if model else None,
                "consensus_status": status,
                "consensus_direction": c_rec.get("consensus_direction"),
                "n_methods_available": c_rec.get("n_methods_available"),
                "n_methods_significant": c_rec.get("n_methods_significant"),
                "n_methods_significant_up": c_rec.get("n_methods_significant_up"),
                "n_methods_significant_down": c_rec.get("n_methods_significant_down"),
                "n_methods_agreeing": c_rec.get("n_methods_agreeing"),
                "min_padj": c_rec.get("min_padj"),
                "max_abs_log2fc": c_rec.get("max_abs_log2fc"),
                "significant_methods": c_rec.get("significant_methods"),
                "significant_up_methods": c_rec.get("significant_up_methods"),
                "significant_down_methods": c_rec.get("significant_down_methods"),
                "missing_methods": c_rec.get("missing_methods"),
                "source": "consensus",
                "thresholds": {
                    "padj_threshold": padj_thr,
                    "lfc_threshold": lfc_thr,
                },
            }
            caveat = f"{_R('seg.s520')}{_R('seg.s521')} {_R('seg.s614')}"
            c_kind, c_file, c_manifest = self._consensus_source(slug)
            cats["method_disagreement"].append(
                self._make_finding(
                    "method_disagreement",
                    severity,
                    "gene",
                    gid,
                    label,
                    [slug],
                    evidence,
                    caveat,
                    c_kind,
                    c_file,
                    c_manifest,
                    self._gene_link(gid, model=slug),
                    discriminator={
                        "model_slug": slug,
                        "consensus_status": status,
                        "source": "consensus",
                    },
                )
            )
        # ---- family candidates ---------------------------------------------
        embedded = getattr(self, "_embedded_family_keys", set())
        fam_manifest = _rel_display(
            self.results_abs / "gene_families" / "gene_families.manifest.json", self.root
        )
        fam_file = _rel_display(self.results_abs / "gene_families" / "gene_families.tsv", self.root)
        for summary in self.family_summaries:
            if summary["n_significant_genes"] < 1:
                continue
            key = (summary["family_source"], summary["family_id"])
            models_list = [x["model_slug"] for x in summary["models_significant"]]
            evidence = {
                "family_source": summary["family_source"],
                "family_id": summary["family_id"],
                "family_name": summary["family_name"],
                "family_source_version": summary["family_source_version"],
                "n_genes_total": summary["n_genes_total"],
                "n_genes_measured": summary["n_genes_measured"],
                "n_genes_in_universe": summary["n_genes_in_universe"],
                "n_genes_with_de": summary["n_genes_with_de"],
                "n_significant_genes": summary["n_significant_genes"],
                "n_models_with_significant": summary["n_models_with_significant"],
                "n_significant_by_model": summary["n_significant_by_model"],
                "models_significant": summary["models_significant"],
                "fraction_significant": summary["fraction_significant"],
                "fraction_denominator": summary["fraction_denominator"],
                "directions": summary["directions"],
                "top_genes": summary["top_genes"],
                "anchor": summary["anchor"],
            }
            caveat = f"{_R('seg.s522')}{_R('seg.s523')}{_R('seg.s524')}"
            deep_link = f"#family-{summary['anchor']}" if key in embedded else None
            cats["family_candidate"].append(
                self._make_finding(
                    "family_candidate",
                    "notable",
                    "family",
                    f"{summary['family_source']}:{summary['family_id']}",
                    summary["family_name"] or summary["family_id"],
                    models_list,
                    evidence,
                    caveat,
                    "gene_families",
                    fam_file,
                    fam_manifest,
                    deep_link,
                    discriminator={
                        "family_source": summary["family_source"],
                        "family_id": summary["family_id"],
                    },
                )
            )
        self._top_effect_trunc = {
            "cap_per_model": top_cap,
            "total": top_total_candidates,
            "shown": top_total_shown,
            "omitted": max(0, top_total_candidates - top_total_shown),
            "truncated": top_total_candidates > top_total_shown,
            "per_model": top_per_model,
            "full_data_file": "findings.tsv",
        }
        return cats

    def _cap_and_store(self, key, items, cap, sort_key, *, extra=None):
        total = len(items)
        ordered = sorted(items, key=sort_key)
        shown = ordered[:cap] if cap >= 0 else ordered
        rec = {
            "cap": cap,
            "total": total,
            "shown": len(shown),
            "omitted": max(0, total - len(shown)),
            "truncated": total > len(shown),
            "full_data_file": "findings.tsv",
        }
        if extra:
            rec.update(extra)
        self.truncation[key] = rec
        return shown

    def _collect_findings(self):
        cats = self._build_biology_findings()
        all_findings = []
        # shared/robust cap max_gene_findings
        cap_gene = int(self.options["max_gene_findings"])

        def shared_sort(f):
            ev = f["evidence"]
            best = float("inf")
            max_abs = 0.0
            for me in (ev.get("models") or {}).values():
                padj = me.get("padj")
                lfc = me.get("log2fc")
                if padj is not None and padj < best:
                    best = padj
                if lfc is not None:
                    max_abs = max(max_abs, abs(lfc))
            return (
                -ev.get("n_significant_models", 0),
                best,
                -max_abs,
                f["subject_id"],
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "shared_hits",
                cats["shared"],
                cap_gene,
                shared_sort,
            )
        )
        # method disagreement cap max_gene_findings
        model_order = {m["slug"]: i for i, m in enumerate(self.models)}

        def disagree_sort(f):
            ev = f["evidence"]
            return (
                _SEVERITY_RANK.get(f["severity"], 9),
                model_order.get(ev.get("model_slug"), 999),
                f["subject_id"],
                ev.get("method_key_a") or "",
                ev.get("method_key_b") or "",
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "method_disagreement",
                cats["method_disagreement"],
                cap_gene,
                disagree_sort,
            )
        )
        # top_effect findings are already capped per model; record truncation
        top_rec = getattr(self, "_top_effect_trunc", None)
        if top_rec is not None:
            self.truncation["top_effect"] = top_rec
        all_findings.extend(
            sorted(
                cats["top_effect"],
                key=lambda f: (
                    model_order.get(f["evidence"].get("model_slug"), 999),
                    f["evidence"].get("rank", 0),
                    f["subject_id"],
                    f["finding_id"],
                ),
            )
        )
        # family candidates cap max_family_findings
        cap_fam = int(self.options["max_family_findings"])

        def fam_sort(f):
            ev = f["evidence"]
            frac = ev.get("fraction_significant")
            return (
                -ev.get("n_significant_genes", 0),
                0 if frac is not None else 1,
                -(frac or 0.0),
                ev.get("family_source") or "",
                ev.get("family_id") or "",
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "family_candidates",
                cats["family_candidate"],
                cap_fam,
                fam_sort,
            )
        )
        # ---- QC / design warnings ------------------------------------------
        cap_qc = int(self.options["max_qc_findings"])
        qc_quality = []
        qc_manifest_rel = self.qc_info.get("manifest_path")
        qc_warning_file = _rel_display(self.results_abs / "qc" / "warning_summary.tsv", self.root)
        qc_link = self.href_by_id.get("qc")
        for row in self.qc_rows:
            code = _clean(row.get("warning_code")) or "qc_warning"
            raw_sev = _clean(row.get("severity"))
            severity = _map_severity(raw_sev, "warning")
            category = _clean(row.get("category")) or ""
            target = _clean(row.get("target")) or ""
            metric = _clean(row.get("metric"))
            value = _clean(row.get("value"))
            threshold = _clean(row.get("threshold"))
            message = _clean(row.get("message")) or code
            explanation = _clean(row.get("explanation"))
            action = _clean(row.get("action"))
            cat_low = category.lower()
            code_low = code.lower()
            is_design = (
                cat_low in ("design", "confounding")
                or code_low.startswith("design")
                or "confound" in code_low
            )
            ftype = "design_warning" if is_design else "qc_warning"
            if cat_low in ("sample", "metadata"):
                subject_type = "sample"
            elif cat_low == "pairing":
                subject_type = "pair"
            else:
                subject_type = "step"
            subject_id = target or code
            models = [target] if target in self.models_by_slug else []
            evidence = {
                "warning_code": code,
                "severity_raw": raw_sev,
                "category": category,
                "target": target,
                "metric": metric,
                "value": value,
                "threshold": threshold,
                "message": message,
                "explanation": explanation,
                "action": action,
            }
            caveat = (
                action
                or explanation
                or ("QC diagnostics are advisory; no automatic changes are applied.")
            )
            qc_quality.append(
                self._make_finding(
                    ftype,
                    severity,
                    subject_type,
                    subject_id,
                    message or code,
                    models,
                    evidence,
                    caveat,
                    "qc",
                    qc_warning_file,
                    qc_manifest_rel,
                    qc_link,
                    discriminator={
                        "warning_code": code,
                        "category": category,
                        "target": target,
                        "metric": metric,
                        "value": value,
                        "threshold": threshold,
                    },
                )
            )
        # model-level design warnings from modern manifests
        for item in self.model_design_warnings:
            slug = item["slug"]
            model = self.models_by_slug.get(slug)
            manifest_rel = model.get("manifest_path") if model else None
            evidence = dict(item.get("evidence") or {})
            evidence.update(
                {
                    "model_slug": slug,
                    "code": item["code"],
                    "message": item["message"],
                }
            )
            qc_quality.append(
                self._make_finding(
                    "design_warning",
                    item.get("severity") or "warning",
                    "step",
                    slug,
                    item["message"],
                    [slug],
                    evidence,
                    f"{_R('seg.s525')}",
                    "model_manifest",
                    manifest_rel,
                    manifest_rel,
                    self.href_by_id.get(f"model_report:{slug}"),
                    discriminator={"model_slug": slug, "code": item["code"]},
                )
            )

        def qc_sort(f):
            ev = f["evidence"]
            return (
                _SEVERITY_RANK.get(f["severity"], 9),
                ev.get("warning_code") or "",
                ev.get("target") or "",
                ev.get("metric") or "",
                ev.get("value") or "",
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "qc_warnings",
                qc_quality,
                cap_qc,
                qc_sort,
            )
        )
        # ---- cross-model comparability issues ------------------------------
        comp_findings = []
        cm_manifest_rel = self.cross_info.get("manifest_path")
        cm_warnings_file = _rel_display(
            self.results_abs / "cross_model" / "warnings.tsv", self.root
        )
        cm_pairwise_file = _rel_display(
            self.results_abs / "cross_model" / "pairwise_overlap.tsv", self.root
        )
        cm_summary_file = _rel_display(
            self.results_abs / "cross_model" / "model_summary.tsv", self.root
        )
        cm_link = self.href_by_id.get("cross_model")
        if self.cross_rows.get("warnings"):
            _fields, rows = self.cross_rows["warnings"]
            for row in rows:
                code = _clean(row.get("warning_code")) or "cross_model_warning"
                raw_sev = _clean(row.get("severity"))
                severity = _map_severity(raw_sev, "warning")
                target = _clean(row.get("target")) or ""
                message = _clean(row.get("message")) or code
                models = [x for x in re.split(r"[;,|]", target) if x.strip() in self.models_by_slug]
                target_parts = [x.strip() for x in re.split(r"[;,|]", target) if x.strip()]
                if len(target_parts) == 2 and all(p in self.models_by_slug for p in target_parts):
                    subject_type, subject_id = "pair", f"{target_parts[0]};{target_parts[1]}"
                else:
                    subject_type = "source" if target else "source"
                    subject_id = target or "cross_model"
                evidence = {
                    "kind": "warning",
                    "warning_code": code,
                    "severity_raw": raw_sev,
                    "target": target,
                    "message": message,
                }
                comp_findings.append(
                    self._make_finding(
                        "comparability_issue",
                        severity,
                        subject_type,
                        subject_id,
                        message or code,
                        models,
                        evidence,
                        f"{_R('seg.s526')}{_R('seg.s527')}",
                        "cross_model",
                        cm_warnings_file,
                        cm_manifest_rel,
                        cm_link,
                        discriminator={"warning_code": code, "target": target, "message": message},
                    )
                )
        if self.cross_rows.get("pairwise_overlap"):
            _fields, rows = self.cross_rows["pairwise_overlap"]
            for row in rows:
                a = _clean(row.get("model_a_slug")) or _clean(row.get("model_a")) or ""
                b = _clean(row.get("model_b_slug")) or _clean(row.get("model_b")) or ""
                if not a or not b:
                    continue
                comparable = _parse_bool(row.get("comparable"))
                status_val = (_clean(row.get("comparability_status")) or "").lower()
                if comparable is True and status_val not in ("incomparable", "unknown"):
                    continue
                if comparable is None and status_val in ("", "comparable"):
                    continue
                if comparable is not False and status_val not in ("incomparable", "unknown"):
                    continue
                severity = (
                    "warning"
                    if (comparable is False or status_val == "incomparable")
                    else "notable"
                )
                details = _clean(row.get("comparability_details"))
                evidence = {
                    "kind": "pairwise_overlap",
                    "model_a_slug": a,
                    "model_b_slug": b,
                    "comparable": comparable,
                    "comparability_status": _clean(row.get("comparability_status")),
                    "comparability_details": details,
                    "samples_match": _parse_bool(row.get("samples_match")),
                    "design_match": _parse_bool(row.get("design_match")),
                    "covariates_match": _parse_bool(row.get("covariates_match")),
                    "universe_match": _parse_bool(row.get("universe_match")),
                    "n_sig_a": _opt_int(row.get("n_sig_a")),
                    "n_sig_b": _opt_int(row.get("n_sig_b")),
                    "overlap": _opt_int(row.get("overlap")),
                    "union": _opt_int(row.get("union")),
                    "jaccard": _num(row.get("jaccard")),
                }
                label = f"{_R('seg.s528')}{a}{_R('seg.s529')}{b}: {_clean(row.get('comparability_status')) or 'incomparable'}"
                models = [x for x in (a, b) if x in self.models_by_slug] or [a, b]
                comp_findings.append(
                    self._make_finding(
                        "comparability_issue",
                        severity,
                        "pair",
                        f"{a};{b}",
                        label,
                        models,
                        evidence,
                        f"{_R('seg.s530')}",
                        "cross_model",
                        cm_pairwise_file,
                        cm_manifest_rel,
                        cm_link,
                        discriminator={
                            "kind": "pairwise_overlap",
                            "a": a,
                            "b": b,
                            "status": status_val,
                        },
                    )
                )
        if self.cross_rows.get("model_summary"):
            _fields, rows = self.cross_rows["model_summary"]
            for row in rows:
                slug = _clean(row.get("slug")) or _clean(row.get("model_slug"))
                if not slug:
                    continue
                cstatus = _clean(row.get("comparability_status"))
                if not cstatus:
                    continue
                low = cstatus.lower()
                if not (
                    low.startswith("excluded")
                    or "unverified" in low
                    or low in ("incomparable", "unknown")
                ):
                    continue
                severity = "warning" if low.startswith("excluded") else "notable"
                evidence = {
                    "kind": "model_summary",
                    "model_slug": slug,
                    "model": _clean(row.get("model")),
                    "model_class": _clean(row.get("model_class")),
                    "manifest_status": _clean(row.get("manifest_status")),
                    "comparability_status": cstatus,
                    "reason": _clean(row.get("reason")),
                    "direction_verified": _parse_bool(row.get("direction_verified")),
                }
                comp_findings.append(
                    self._make_finding(
                        "comparability_issue",
                        severity,
                        "source",
                        slug,
                        f"{_R('seg.s165')}{slug}: {cstatus}",
                        [slug] if slug in self.models_by_slug else [],
                        evidence,
                        f"{_R('seg.s531')}",
                        "cross_model",
                        cm_summary_file,
                        cm_manifest_rel,
                        cm_link,
                        discriminator={
                            "kind": "model_summary",
                            "model_slug": slug,
                            "comparability_status": cstatus,
                        },
                    )
                )

        def comp_sort(f):
            return (
                _SEVERITY_RANK.get(f["severity"], 9),
                f["subject_type"],
                f["subject_id"],
                f["evidence"].get("warning_code") or "",
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "comparability_issues",
                comp_findings,
                cap_qc,
                comp_sort,
            )
        )
        # ---- merged-model consensus groups (issue #82) ----------------------
        merged_findings = []
        mm_info = self.merged_info or {}
        mm_manifest_rel = mm_info.get("manifest_path")
        mm_summary_file = _rel_display(
            self.results_abs / "merged_models" / "merged_models_summary.tsv",
            self.root,
        )
        groups = self.merged_groups or mm_info.get("groups") or []
        for group in groups:
            if not isinstance(group, dict):
                continue
            gid = _clean(group.get("id"))
            if not gid:
                continue
            gstatus = _clean(group.get("status")) or "unknown"
            comp_status = _clean(group.get("compatibility_status"))
            n_genes = _opt_int(group.get("n_genes_intersection"))
            n_same = _opt_int(group.get("n_same_sign"))
            n_disagree = _opt_int(group.get("n_sign_disagreement"))
            n_zero = _opt_int(group.get("n_zero_lfc"))
            n_missing = _opt_int(group.get("n_missing_value"))
            if gstatus == "ok":
                severity = "notable"
            elif gstatus == "empty":
                severity = "notable"
            elif gstatus in ("incompatible", "error"):
                severity = "warning"
            else:
                severity = "warning"
            members = []
            for m in group.get("members") or []:
                if isinstance(m, dict):
                    slug = _clean(m.get("model"))
                    if slug and slug in self.models_by_slug and slug not in members:
                        members.append(slug)
            if not members and isinstance(group.get("members"), str):
                for part in str(group.get("members")).split(";"):
                    slug = part.split("=", 1)[-1].split(":", 1)[0].strip()
                    if slug in self.models_by_slug and slug not in members:
                        members.append(slug)
            evidence = {
                "kind": "merged_models_group",
                "group_id": gid,
                "status": gstatus,
                "status_detail": _clean(group.get("status_detail")),
                "compatibility_status": comp_status,
                "n_genes_intersection": n_genes,
                "n_same_sign": n_same,
                "n_sign_disagreement": n_disagree,
                "n_zero_lfc": n_zero,
                "n_missing_value": n_missing,
                "merged_de": _clean(group.get("merged_de")),
                "manifest": _clean(group.get("manifest")),
                "caveat": mm_info.get("caveat"),
            }
            label = f"merged_models group {gid}: {gstatus}"
            if n_genes is not None:
                label += (
                    f" ({n_genes} shared genes; same_sign={n_same}, "
                    f"sign_disagreement={n_disagree}, zero_lfc={n_zero}, "
                    f"missing_value={n_missing})"
                )
            if comp_status:
                label += f"; compatibility={comp_status}"
            merged_findings.append(
                self._make_finding(
                    "merged_models_group",
                    severity,
                    "group",
                    gid,
                    label,
                    members,
                    evidence,
                    mm_info.get("caveat"),
                    "merged_models",
                    _clean(group.get("merged_de")) or mm_summary_file,
                    mm_manifest_rel,
                    self.href_by_id.get("merged_models"),
                    discriminator={
                        "kind": "merged_models_group",
                        "group_id": gid,
                        "status": gstatus,
                    },
                )
            )

        def merged_sort(f):
            ev = f["evidence"]
            return (
                _SEVERITY_RANK.get(f["severity"], 9),
                ev.get("group_id") or "",
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "merged_models_groups",
                merged_findings,
                cap_qc,
                merged_sort,
            )
        )
        # ---- peak-level DE / peak-to-gene aggregation (issue #89) -----------
        peaks_findings = []
        pd_info = self.peaks_info or {}
        pd_manifest_rel = pd_info.get("manifest_path")
        pd_summary_file = _rel_display(
            self.results_abs / "peaks_de" / "peaks_de_summary.tsv", self.root
        )
        pd_models = self.peaks_models or pd_info.get("models") or []
        mapping = pd_info.get("mapping") if isinstance(pd_info.get("mapping"), dict) else {}
        if pd_info.get("status") == "ok" and mapping:
            n_peaks = _opt_int(mapping.get("n_peaks"))
            n_mapped = _opt_int(mapping.get("n_peaks_mapped"))
            n_unmapped = _opt_int(mapping.get("n_peaks_unmapped"))
            n_multi = _opt_int(mapping.get("n_multi_gene_peaks"))
            n_overlap = _opt_int(mapping.get("n_overlapping_peak_pairs"))
            n_antisense = _opt_int(mapping.get("n_antisense_pairs"))
            label = (
                f"peaks_de mapping: {n_mapped or 0} of {n_peaks or 0} peaks mapped to genes"
                f"; unmapped={n_unmapped or 0}, multi_gene={n_multi or 0},"
                f" overlapping_peak_pairs={n_overlap or 0}, antisense_pairs={n_antisense or 0}"
            )
            peaks_findings.append(
                self._make_finding(
                    "peaks_de_mapping",
                    "notable" if (n_mapped or 0) > 0 else "warning",
                    "global",
                    "peaks_de_mapping",
                    label,
                    [],
                    {
                        "kind": "peaks_de_mapping",
                        "n_peaks": n_peaks,
                        "n_peaks_mapped": n_mapped,
                        "n_peaks_unmapped": n_unmapped,
                        "n_multi_gene_peaks": n_multi,
                        "n_overlapping_peak_pairs": n_overlap,
                        "n_antisense_pairs": n_antisense,
                        "caveat": pd_info.get("caveat"),
                    },
                    pd_info.get("caveat"),
                    "peaks_de",
                    pd_summary_file,
                    pd_manifest_rel,
                    self.href_by_id.get("peaks_de"),
                    discriminator={"kind": "peaks_de_mapping"},
                )
            )
        for pm in pd_models:
            if not isinstance(pm, dict):
                continue
            slug = _clean(pm.get("model"))
            if not slug:
                continue
            mstatus = _clean(pm.get("status")) or "unknown"
            severity = "notable" if mstatus == "ok" else "warning"
            n_peaks = _opt_int(pm.get("n_peaks_tested"))
            n_genes = _opt_int(pm.get("n_genes_aggregated"))
            label = f"peaks_de model {slug}: {mstatus}"
            if n_peaks is not None or n_genes is not None:
                label += (
                    f" ({n_peaks or 0} peaks tested, {n_genes or 0} genes aggregated,"
                    f" aggregation={pm.get('aggregation') or '?'},"
                    f" enrichment_cut={pm.get('enrichment_cut') or '?'})"
                )
            members = [slug] if slug in self.models_by_slug else []
            peaks_findings.append(
                self._make_finding(
                    "peaks_de_model",
                    severity,
                    "model",
                    slug,
                    label,
                    members,
                    {
                        "kind": "peaks_de_model",
                        "model": slug,
                        "status": mstatus,
                        "status_detail": _clean(pm.get("status_detail")),
                        "engine": _clean(pm.get("engine")),
                        "methods_run": _clean(pm.get("methods_run")),
                        "primary_method": _clean(pm.get("primary_method")),
                        "n_samples_used": _opt_int(pm.get("n_samples_used")),
                        "n_peaks_tested": n_peaks,
                        "n_genes_aggregated": n_genes,
                        "aggregation": _clean(pm.get("aggregation")),
                        "enrichment_cut": _clean(pm.get("enrichment_cut")),
                        "enrichment_by_peaks_total": _opt_int(pm.get("enrichment_by_peaks_total")),
                        "enrichment_by_genes_total": _opt_int(pm.get("enrichment_by_genes_total")),
                        "manifest": _clean(pm.get("manifest")),
                        "caveat": pd_info.get("caveat"),
                    },
                    pd_info.get("caveat"),
                    "peaks_de",
                    _clean(pm.get("manifest")) or pd_summary_file,
                    pd_manifest_rel,
                    self.href_by_id.get("peaks_de"),
                    discriminator={"kind": "peaks_de_model", "model": slug},
                )
            )

        def peaks_sort(f):
            ev = f["evidence"]
            return (
                _SEVERITY_RANK.get(f["severity"], 9),
                ev.get("model") or "",
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "peaks_de",
                peaks_findings,
                cap_qc,
                peaks_sort,
            )
        )
        # ---- annotation gaps ------------------------------------------------
        ann_gaps = []
        ann = self.ann_info
        ann_manifest_rel = ann.get("manifest_path")
        ann_cov_file = _rel_display(
            self.results_abs / "annotation_coverage" / "annotation_coverage.tsv", self.root
        )
        ann_id_file = _rel_display(
            self.results_abs / "annotation_coverage" / "identifier_mapping.tsv", self.root
        )
        ann_link = self.href_by_id.get("annotation_coverage")
        if ann.get("status") in ("ok", "partial"):
            for item in ann.get("unavailable_sources") or []:
                if isinstance(item, dict):
                    coll = (
                        _clean(item.get("collection"))
                        or _clean(item.get("source"))
                        or "unavailable"
                    )
                    st_detail = _clean(item.get("status")) or _clean(item.get("status_reason"))
                    ev_extra = item
                else:
                    coll = _clean(item) or "unavailable"
                    st_detail = None
                    ev_extra = {"unavailable_source": item}
                evidence = {"source": coll, "status": st_detail, "entry": ev_extra}
                ann_gaps.append(
                    self._make_finding(
                        "annotation_gap",
                        "warning",
                        "source",
                        f"annotation:{coll}",
                        f"{_R('seg.s532')}{coll}",
                        [],
                        evidence,
                        f"{_R('seg.s533')}",
                        "annotation_coverage",
                        ann_manifest_rel,
                        ann_manifest_rel,
                        ann_link,
                        discriminator={
                            "kind": "unavailable_source",
                            "collection": coll,
                            "status": st_detail,
                        },
                    )
                )
            ius = ann.get("input_universe_status")
            if ius and not _source_status_ok(ius):
                sev = (
                    "warning"
                    if str(ius)
                    .lower()
                    .startswith(("error", "fail", "unavailable", "not available", "missing"))
                    else "notable"
                )
                ann_gaps.append(
                    self._make_finding(
                        "annotation_gap",
                        sev,
                        "source",
                        "input_universe",
                        f"{_R('seg.s534')}{ius}",
                        [],
                        {"input_universe_status": ius, "manifest": ann_manifest_rel},
                        f"{_R('seg.s535')}",
                        "annotation_coverage",
                        ann_manifest_rel,
                        ann_manifest_rel,
                        ann_link,
                        discriminator={"kind": "input_universe", "status": ius},
                    )
                )
            mstatus = ann.get("manifest_status")
            if mstatus and not _source_status_ok(mstatus):
                sev = (
                    "warning"
                    if mstatus.lower().startswith(("error", "fail", "unavailable"))
                    else "notable"
                )
                ann_gaps.append(
                    self._make_finding(
                        "annotation_gap",
                        sev,
                        "source",
                        "annotation_coverage",
                        f"{_R('seg.s536')}{mstatus}",
                        [],
                        {"manifest_status": mstatus, "manifest": ann_manifest_rel},
                        f"{_R('seg.s537')}",
                        "annotation_coverage",
                        ann_manifest_rel,
                        ann_manifest_rel,
                        ann_link,
                        discriminator={"kind": "manifest_status", "status": mstatus},
                    )
                )
            for row in ann.get("coverage_rows") or []:
                source = _clean(row.get("source")) or "unknown"
                coll = _clean(row.get("collection")) or "unknown"
                st = _clean(row.get("status"))
                reason = _clean(row.get("status_reason"))
                missing_n = _opt_int(row.get("genes_in_collection_missing_annotation"))
                if st is None:
                    continue
                low = st.lower()
                if not low.startswith("ok"):
                    sev = "warning"
                    kind = "coverage_status"
                elif "partial" in low or (missing_n is not None and missing_n > 0):
                    sev = "notable"
                    kind = "coverage_partial"
                else:
                    continue
                evidence = {
                    "source": source,
                    "collection": coll,
                    "status": st,
                    "status_reason": reason,
                    "genes_in_collection_missing_annotation": missing_n,
                    "annotation_universe_genes": _opt_int(row.get("annotation_universe_genes")),
                    "collection_mapping_fraction": _num(row.get("collection_mapping_fraction")),
                    "coverage_annotation_universe": _num(row.get("coverage_annotation_universe")),
                }
                ann_gaps.append(
                    self._make_finding(
                        "annotation_gap",
                        sev,
                        "source",
                        f"{source}:{coll}",
                        f"{coll}: {st}",
                        [],
                        evidence,
                        reason or f"{_R('seg.s538')}",
                        "annotation_coverage",
                        ann_cov_file,
                        ann_manifest_rel,
                        ann_link,
                        discriminator={
                            "kind": kind,
                            "source": source,
                            "collection": coll,
                            "status": st,
                        },
                    )
                )
            for row in ann.get("identifier_rows") or []:
                scope = _clean(row.get("scope")) or ""
                identifier = _clean(row.get("identifier")) or ""
                st = _clean(row.get("status")) or ""
                missing = _opt_int(row.get("missing")) or 0
                ambiguous = _opt_int(row.get("ambiguous")) or 0
                unmatched = _opt_int(row.get("unmatched")) or 0
                total = _opt_int(row.get("total"))
                fraction = _num(row.get("fraction"))
                details = _clean(row.get("details"))
                if scope == "input_universe":
                    if _source_status_ok(st) and missing == 0 and unmatched == 0:
                        continue
                    sev = "warning" if not _source_status_ok(st) else "notable"
                    kind = "input_universe_identifier"
                elif scope == "annotation" and identifier in (
                    "symbol",
                    "entrez",
                    "description",
                    "biotype",
                ):
                    if missing == 0 and ambiguous == 0 and unmatched == 0:
                        continue
                    sev = "notable"
                    kind = "annotation_identifier"
                else:
                    continue
                evidence = {
                    "scope": scope,
                    "identifier": identifier,
                    "status": st,
                    "total": total,
                    "missing": missing,
                    "ambiguous": ambiguous,
                    "unmatched": unmatched,
                    "fraction": fraction,
                    "details": details,
                }
                ann_gaps.append(
                    self._make_finding(
                        "annotation_gap",
                        sev,
                        "source",
                        f"{scope}:{identifier}",
                        f"{_R('seg.s539')}{scope}/{identifier}",
                        [],
                        evidence,
                        details or f"{_R('seg.s540')}",
                        "annotation_coverage",
                        ann_id_file,
                        ann_manifest_rel,
                        ann_link,
                        discriminator={
                            "kind": kind,
                            "scope": scope,
                            "identifier": identifier,
                            "status": st,
                        },
                    )
                )

        def gap_sort(f):
            return (
                _SEVERITY_RANK.get(f["severity"], 9),
                f["subject_id"],
                str(f["evidence"].get("kind") or ""),
                f["finding_id"],
            )

        all_findings.extend(
            self._cap_and_store(
                "annotation_gaps",
                ann_gaps,
                cap_qc,
                gap_sort,
            )
        )
        # ---- missing / skipped sources -------------------------------------
        missing_findings = []
        plan_rel = self.plan_info.get("source")
        if self.plan_status != "ok":
            missing_findings.append(
                self._make_finding(
                    "missing_or_skipped_source",
                    "warning",
                    "source",
                    "analysis_plan",
                    f"{_R('seg.s541')}",
                    [],
                    {
                        "status": self.plan_status,
                        "detail": self.plan_status_detail,
                        "path": plan_rel,
                    },
                    f"{_R('seg.s542')}",
                    "analysis_plan",
                    plan_rel,
                    plan_rel,
                    None,
                    discriminator={"kind": "analysis_plan", "status": self.plan_status},
                )
            )
        for step in self.plan_info.get("disabled_steps") or []:
            sid = step["id"]
            missing_findings.append(
                self._make_finding(
                    "missing_or_skipped_source",
                    "info",
                    "step",
                    sid,
                    f"{_R('seg.s543')}{sid}",
                    [],
                    {
                        "step": sid,
                        "enabled": False,
                        "applicable": step.get("applicable"),
                        "skip_reason": step.get("skip_reason"),
                        "skip_code": step.get("skip_code"),
                        "skip_detail": step.get("skip_detail"),
                    },
                    f"{_R('seg.s544')}",
                    "analysis_plan",
                    plan_rel,
                    plan_rel,
                    None,
                    discriminator={
                        "kind": "disabled_step",
                        "step": sid,
                        "skip_code": step.get("skip_code"),
                    },
                )
            )
        # unavailable key source manifests (not disabled steps)
        for name, info, path_key in (
            ("gene_lookup", self.gene_info, "manifest_path"),
            ("gene_families", self.fam_info, "manifest_path"),
            ("qc", self.qc_info, "manifest_path"),
            ("cross_model", self.cross_info, "manifest_path"),
            ("annotation_coverage", self.ann_info, "manifest_path"),
        ):
            st = info.get("status")
            if st in ("unavailable", "error"):
                manifest_rel = info.get(path_key)
                missing_findings.append(
                    self._make_finding(
                        "missing_or_skipped_source",
                        "warning",
                        "source",
                        name,
                        f"{_R('seg.s545')}{name}",
                        [],
                        {
                            "status": st,
                            "detail": info.get("status_detail"),
                            "manifest": manifest_rel,
                        },
                        f"{_R('seg.s546')}",
                        name,
                        manifest_rel,
                        manifest_rel,
                        None,
                        discriminator={"kind": "missing_manifest", "source": name, "status": st},
                    )
                )
        # ---- family source unavailable -------------------------------------
        fam_status = self.fam_info.get("status") or "unavailable"
        if fam_status in ("unavailable", "error", "not_available"):
            sev = "info" if fam_status == "not_available" else "warning"
            manifest_rel = self.fam_info.get("manifest_path")
            missing_findings.append(
                self._make_finding(
                    "family_source_unavailable",
                    sev,
                    "source",
                    "gene_families",
                    f"{_R('seg.s547')}{fam_status}",
                    [],
                    {
                        "status": fam_status,
                        "detail": self.fam_info.get("status_detail"),
                        "manifest": manifest_rel,
                    },
                    f"{_R('seg.s548')}",
                    "gene_families",
                    manifest_rel,
                    manifest_rel,
                    None,
                    discriminator={"kind": "families_unavailable", "status": fam_status},
                )
            )
        for src in self.fam_info.get("manifest_sources") or []:
            if not _source_status_ok(src.get("status")):
                manifest_rel = self.fam_info.get("manifest_path")
                missing_findings.append(
                    self._make_finding(
                        "family_source_unavailable",
                        "warning",
                        "source",
                        src.get("source") or "unknown",
                        f"{_R('seg.s549')}{src.get('source') or 'unknown'}",
                        [],
                        dict(src),
                        f"{_R('seg.s550')}",
                        "gene_families",
                        manifest_rel,
                        manifest_rel,
                        None,
                        discriminator={
                            "kind": "family_source",
                            "source": src.get("source"),
                            "status": src.get("status"),
                        },
                    )
                )
        mstatus = self.fam_info.get("manifest_status")
        if (
            mstatus
            and not _source_status_ok(mstatus)
            and str(mstatus).lower().startswith(("error", "fail", "unavailable"))
        ):
            manifest_rel = self.fam_info.get("manifest_path")
            missing_findings.append(
                self._make_finding(
                    "family_source_unavailable",
                    "warning",
                    "source",
                    "gene_families",
                    f"{_R('seg.s551')}{mstatus}",
                    [],
                    {"manifest_status": mstatus, "manifest": manifest_rel},
                    f"{_R('seg.s552')}",
                    "gene_families",
                    manifest_rel,
                    manifest_rel,
                    None,
                    discriminator={"kind": "families_manifest_status", "status": mstatus},
                )
            )
        # ---- model unavailable ---------------------------------------------
        for model in self.models:
            if model.get("model_class") != "unavailable" and model.get("manifest_status") not in (
                "missing",
                "error",
                "invalid",
            ):
                continue
            slug = model["slug"]
            manifest_rel = model.get("manifest_path")
            missing_findings.append(
                self._make_finding(
                    "model_unavailable",
                    "warning",
                    "source",
                    slug,
                    f"{_R('seg.s553')}{model.get('name') or slug} ({slug})",
                    [slug],
                    {
                        "model_slug": slug,
                        "model_name": model.get("name"),
                        "model_class": model.get("model_class"),
                        "manifest_status": model.get("manifest_status"),
                        "status": model.get("status"),
                        "status_detail": model.get("status_detail"),
                        "manifest_path": manifest_rel,
                    },
                    f"{_R('seg.s554')}",
                    "model_manifest",
                    manifest_rel,
                    manifest_rel,
                    model.get("report_href"),
                    discriminator={
                        "kind": "model_unavailable",
                        "slug": slug,
                        "manifest_status": model.get("manifest_status"),
                    },
                )
            )
        all_findings.extend(missing_findings)
        # ---- truncation notes ----------------------------------------------
        # truncation notes for all truncated categories (including family caps)
        for key in sorted(self.truncation):
            rec = self.truncation.get(key)
            if not isinstance(rec, dict) or not rec.get("truncated"):
                continue
            shown = rec.get("shown", rec.get("embedded"))
            total = rec.get("total")
            cap = rec.get("cap", rec.get("cap_per_model"))
            evidence = {
                "category": key,
                "cap": cap,
                "total": total,
                "shown": shown,
                "omitted": rec.get("omitted"),
                "full_data_file": rec.get("full_data_file"),
            }
            if key == "top_effect" and rec.get("per_model"):
                evidence["per_model"] = rec.get("per_model")
            note = self._make_finding(
                "truncation_note",
                "info",
                "source",
                f"truncation:{key}",
                f"{_R('seg.s555')}{key}{_R('seg.s556')}{shown}{_R('seg.s096')}{total})",
                [],
                evidence,
                f"{_R('seg.s557')}{_R('seg.s558')}",
                "overview",
                None,
                None,
                None,
                discriminator={"truncation": key},
            )
            # source file = generated manifest path (relative root)
            note["source_file"] = _rel_display(self.out_abs / "overview.manifest.json", self.root)
            note["source"] = {
                "kind": "overview",
                "manifest": _rel_display(self.out_abs / "overview.manifest.json", self.root),
                "file": _rel_display(self.out_abs / "overview.manifest.json", self.root),
            }
            note["source_manifest"] = note["source_file"]
            all_findings.append(note)

        # static HTML table cap (presentation) recorded in truncation if needed
        # (populated in _finalize_findings after actual len known)
        # ---- sort/dedupe ----------------------------------------------------
        def f_sort(f):
            t = f["type"]
            sev = _SEVERITY_RANK.get(f["severity"], 9)
            ev = f["evidence"] if isinstance(f.get("evidence"), dict) else {}
            if t in ("shared_hit", "robust_hit"):
                best = float("inf")
                max_abs = 0.0
                for me in (ev.get("models") or {}).values():
                    padj = me.get("padj")
                    lfc = me.get("log2fc")
                    if padj is not None and padj < best:
                        best = padj
                    if lfc is not None:
                        max_abs = max(max_abs, abs(lfc))
                sub = (-ev.get("n_significant_models", 0), best, -max_abs, str(f["subject_id"]))
            elif t == "family_candidate":
                frac = ev.get("fraction_significant")
                sub = (
                    -ev.get("n_significant_genes", 0),
                    0 if frac is not None else 1,
                    -(frac or 0.0),
                    str(ev.get("family_source") or ""),
                    str(ev.get("family_id") or ""),
                    str(f["subject_id"]),
                )
            elif t == "top_effect":
                sub = (
                    model_order.get(ev.get("model_slug"), 999),
                    ev.get("rank", 0),
                    str(f["subject_id"]),
                )
            elif t == "method_disagreement":
                sub = (
                    model_order.get(ev.get("model_slug"), 999),
                    str(f["subject_id"]),
                    str(ev.get("method_key_a") or ""),
                    str(ev.get("method_key_b") or ""),
                )
            elif t in ("qc_warning", "design_warning"):
                sub = (
                    sev,
                    str(ev.get("warning_code") or ""),
                    str(ev.get("category") or ""),
                    str(ev.get("target") or ""),
                    str(f["subject_id"]),
                )
            elif t == "comparability_issue":
                sub = (
                    sev,
                    str(f["subject_type"]),
                    str(f["subject_id"]),
                    str(ev.get("warning_code") or ""),
                    str(ev.get("kind") or ""),
                )
            elif t == "annotation_gap":
                sub = (
                    sev,
                    str(f["subject_id"]),
                    str(ev.get("kind") or ""),
                )
            elif t == "truncation_note":
                sub = (str(f["subject_id"]),)
            else:
                sub = (sev, str(f["subject_type"]), str(f["subject_id"]))
            return (_TYPE_ORDER.get(t, 99),) + sub + (f["finding_id"],)

        all_findings.sort(key=f_sort)
        deduped = []
        seen_ids = set()
        for f in all_findings:
            if f["finding_id"] in seen_ids:
                continue
            seen_ids.add(f["finding_id"])
            deduped.append(f)
        self.findings = deduped
        # static table truncation record
        static_shown = min(len(self.findings), STATIC_MAX_FINDINGS)
        self.truncation["static_findings_table"] = {
            "cap": STATIC_MAX_FINDINGS,
            "total": len(self.findings),
            "shown": static_shown,
            "omitted": max(0, len(self.findings) - static_shown),
            "truncated": len(self.findings) > static_shown,
            "full_data_file": "findings.tsv",
            "note": "Static <noscript> table only; interactive HTML/JSON contain all reported findings.",
        }
        by_type = {}
        for f in self.findings:
            by_type[f["type"]] = by_type.get(f["type"], 0) + 1
        by_sev = {}
        for sev in ("error", "warning", "notable", "info"):
            n = sum(1 for f in self.findings if f["severity"] == sev)
            if n:
                by_sev[sev] = n
        self.findings_summary = {
            "total": len(self.findings),
            "by_type": {k: by_type[k] for k in sorted(by_type)},
            "by_severity": by_sev,
        }
        # any_truncated includes data/family caps (static fallback table is
        # presentation-only and recorded separately)
        any_truncated = any(
            key != "static_findings_table" and isinstance(rec, dict) and rec.get("truncated")
            for key, rec in self.truncation.items()
        )
        self.truncation["any_truncated"] = bool(any_truncated)

    # ------------------------------------------------------------------
    # Payload / manifest
    # ------------------------------------------------------------------
    def _add_caveats(self):
        caveats = []
        caveats.append(f"{_R('seg.s559')}{_R('seg.s560')}")
        caveats.append(
            f"{_R('seg.s561')}{self.options['padj_threshold']}{_R('seg.s562')}"
            f"{self.options['lfc_threshold']}{_R('seg.s563')}"
            f"min(min_models={self.options['min_models']}{_R('seg.s564')}"
        )
        desc_models = [m["slug"] for m in self.models if m.get("model_class") == "descriptive"]
        if desc_models:
            caveats.append(
                f"{_R('seg.s565')}" + ", ".join(desc_models) + f"{_R('seg.s566')}{_R('seg.s567')}"
            )
        if self.family_summaries:
            caveats.append(f"{_R('seg.s568')}{_R('seg.s569')}{_R('seg.s570')}")
        if self.gene_data.get("fallback_loaded"):
            caveats.append(f"{_R('seg.s571')}{_R('seg.s572')}{_R('seg.s573')}")
        if (self.consensus_info or {}).get("status") == "ok":
            caveats.append(f"{_R('seg.s614')}")
        if (self.merged_info or {}).get("status") == "ok":
            caveats.append(
                "Conservative merged-model consensus (merged_models) is an exploratory "
                "sensitivity summary across compatible model specifications; it is not "
                "independent replication and not a formal p-value combination/meta-analysis."
            )
        if (self.peaks_info or {}).get("status") == "ok":
            caveats.append(
                "Peak-level DE and peak-to-gene aggregation (peaks_de) is an opt-in "
                "exploratory analysis: coordinate/annotation assumptions, deterministic "
                "aggregation policies and reported multi-mapping/antisense/nested peaks "
                "must be reviewed before biological interpretation."
            )
        if self.truncation.get("any_truncated"):
            caveats.append(f"{_R('seg.s574')}{_R('seg.s575')}")
        if self.plan_status != "ok":
            caveats.append(f"{_R('seg.s576')}{_R('seg.s577')}")
        if state_is_active(self.large_dataset_state):
            caveats.append(
                "Large-dataset reporting mode is active ("
                f"{self.large_dataset_state.get('reason_code')}: "
                f"{self.large_dataset_state.get('reason')}): findings/family "
                "payloads are bounded and every downsample/truncation/omission "
                "is recorded in large_dataset.records and truncation; "
                "canonical DE/enrichment statistics and statistical tables "
                "are unchanged."
            )
        caveats.append(f"{_R('seg.s578')}{_R('seg.s579')}")
        # preserve earlier fallback caveat? avoid exact duplicates
        for c in self.caveats:
            if c not in caveats:
                caveats.append(c)
        # dedupe preserving order
        seen = set()
        out = []
        for c in caveats:
            if c not in seen:
                seen.add(c)
                out.append(c)
        self.caveats = out

    def _build_status(self):
        if not self.degraded:
            return "ok", "ok"
        any_read = bool(self.inputs_read) or self.plan_status == "ok"
        status = "partial" if any_read else "empty"
        # unique reasons preserving order
        reasons = []
        seen = set()
        for r in self.degraded:
            if r and r not in seen:
                seen.add(r)
                reasons.append(r)
        return status, "; ".join(reasons)

    def _build_models_payload(self):
        out = []
        for m in self.models:
            entry = {k: v for k, v in m.items() if not k.startswith("_")}
            entry["n_genes_inferential_de"] = m.get("n_genes_inferential_de", 0)
            out.append(entry)
        return out

    def _build_family_summary_rows(self):
        rows = []
        for s in self.family_summaries:
            rows.append(
                {
                    "family_source": s["family_source"],
                    "family_id": s["family_id"],
                    "family_name": s["family_name"],
                    "family_source_version": s["family_source_version"],
                    "n_genes_total": s["n_genes_total"],
                    "n_genes_measured": s["n_genes_measured"],
                    "n_genes_with_de": s["n_genes_with_de"],
                    "n_significant_genes": s["n_significant_genes"],
                    "n_models_with_significant": s["n_models_with_significant"],
                    "models_significant": s["models_significant_text"],
                    "top_genes": s["top_genes_text"],
                }
            )
        return rows

    def _build_finding_rows(self):
        rows = []
        for f in self.findings:
            evidence_json = json.dumps(
                f.get("evidence") or {},
                ensure_ascii=False,
                sort_keys=True,
                separators=(",", ":"),
                allow_nan=False,
            )
            rows.append(
                {
                    "finding_id": f["finding_id"],
                    "finding_type": f["type"],
                    "severity": f["severity"],
                    "subject_type": f["subject_type"],
                    "subject_id": f["subject_id"],
                    "label": f["label"],
                    "models": ";".join(f.get("models") or []) if f.get("models") else None,
                    "evidence_json": evidence_json,
                    "caveat": f.get("caveat"),
                    "source_kind": f.get("source_kind"),
                    "source_file": f.get("source_file"),
                    "deep_link": f.get("deep_link"),
                }
            )
        return rows

    def _large_dataset_records(self):
        """Map overview truncation entries to explicit large_dataset records."""
        if not state_is_active(self.large_dataset_state):
            return []
        records = []
        for key in sorted(self.truncation):
            if key in ("static_findings_table", "any_truncated"):
                continue
            rec = self.truncation.get(key)
            if not isinstance(rec, dict) or not rec.get("truncated"):
                continue
            if key == "families_embedded":
                artifact = "overview.families_embedded"
                policy = artifact
            elif key == "family_members_embedded":
                artifact = "overview.family_members_embedded"
                policy = artifact
            else:
                artifact = f"overview.findings.{key}"
                policy = "overview.findings"
            total = rec.get("total")
            shown = rec.get("shown", rec.get("embedded"))
            cap = rec.get("cap", rec.get("cap_per_model"))
            records.append(
                make_record(
                    artifact=artifact,
                    action="truncate",
                    reason_code=f"large_dataset_cap_{key}",
                    reason=(
                        f"overview {key} capped at {cap} of {total} "
                        f"(large_dataset reason={self.large_dataset_state.get('reason_code')})"
                    ),
                    cap=cap,
                    original=total,
                    shown=shown,
                    omitted=rec.get("omitted"),
                    policy=policy,
                    extra={
                        "category": key,
                        "full_data_file": rec.get("full_data_file"),
                        "per_model": rec.get("per_model"),
                    },
                )
            )
        return records

    def _build_payload(self, status, status_detail):
        gd = self.gene_data
        stats = gd.get("stats") or {}
        n_genes_with_inferential_de = len(stats)
        n_sig_genes = 0
        if stats:
            for entry in stats.values():
                if any(
                    me.get("significant")
                    for me in (entry.get("models") or {}).values()
                    if me.get("model_class") == "inferential"
                ):
                    n_sig_genes += 1
        n_inferential = sum(1 for m in self.models if m.get("model_class") == "inferential")
        n_descriptive = sum(1 for m in self.models if m.get("model_class") == "descriptive")
        n_unavailable = sum(1 for m in self.models if m.get("model_class") == "unavailable")
        n_qc_warnings = sum(
            1 for f in self.findings if f["type"] in ("qc_warning", "design_warning")
        )
        families_status = self.fam_info.get("status") or "unavailable"
        options = dict(self.options)
        limits = dict(options)
        limits["static_findings_table_rows"] = STATIC_MAX_FINDINGS
        large_dataset_block = None
        if state_is_active(self.large_dataset_state):
            large_dataset_block = large_dataset_manifest_block(
                self.large_dataset_state, self._large_dataset_records()
            )
            limits["large_dataset_mode"] = self.large_dataset_state.get("mode")
            limits["large_dataset_active"] = bool(
                self.large_dataset_state.get("active")
            )
            limits["large_dataset_seed"] = self.large_dataset_state.get("seed")
            limits["large_dataset_reason_code"] = self.large_dataset_state.get(
                "reason_code"
            )
        organism_payload = {
            "profile_key": self.organism.get("profile_key"),
            "code": self.organism.get("code"),
            "name": self.organism.get("name"),
            "kingdom": self.organism.get("kingdom"),
            "taxid": self.organism.get("taxid"),
            "legacy": self.organism.get("legacy"),
        }
        overview = {
            "status": status,
            "status_detail": status_detail,
            "generated_at": self.created,
            "organism": organism_payload,
            "input_mode": copy.deepcopy(self.input_mode),
            "n_models": len(self.models),
            "n_inferential_models": n_inferential,
            "n_descriptive_models": n_descriptive,
            "n_unavailable_models": n_unavailable,
            "n_genes": len(gd.get("universe") or set()),
            "n_genes_with_any_de": len(gd.get("de_genes") or set()),
            "n_genes_with_inferential_de": n_genes_with_inferential_de,
            "n_significant_genes": n_sig_genes,
            "n_findings": len(self.findings),
            "findings_by_type": dict(self.findings_summary.get("by_type") or {}),
            "findings_by_severity": dict(self.findings_summary.get("by_severity") or {}),
            "n_warnings": len(self.warnings),
            "n_qc_findings": n_qc_warnings,
            "n_families_total": len(self.family_summaries),
            "families_status": families_status,
            "families_status_detail": self.fam_info.get("status_detail"),
            "consensus_status": (self.consensus_info or {}).get("status"),
            "n_consensus_rows": (self.consensus_info or {}).get("n_rows", 0),
            "merged_models_status": (self.merged_info or {}).get("status"),
            "n_merged_models_groups": (self.merged_info or {}).get("n_groups", 0),
            "n_merged_models_groups_ok": (self.merged_info or {}).get("n_groups_ok", 0),
            "n_merged_models_groups_incompatible": (self.merged_info or {}).get(
                "n_groups_incompatible", 0
            ),
            "peaks_de_status": (self.peaks_info or {}).get("status"),
            "n_peaks_de_models": (self.peaks_info or {}).get("n_models", 0),
            "n_peaks_de_models_ok": (self.peaks_info or {}).get("n_models_ok", 0),
            "peaks_de_mapped_peaks": ((self.peaks_info or {}).get("mapping") or {}).get(
                "n_peaks_mapped", 0
            ),
            "peaks_de_unmapped_peaks": ((self.peaks_info or {}).get("mapping") or {}).get(
                "n_peaks_unmapped", 0
            ),
            "plan_status": self.plan_status,
            "plan_status_detail": self.plan_status_detail,
            "thresholds": {
                "padj_threshold": self.options["padj_threshold"],
                "lfc_threshold": self.options["lfc_threshold"],
                "min_models": self.options["min_models"],
            },
            "caveats": list(self.caveats),
            "n_links": len(self.links),
        }
        quality = {
            "sources": self.source_files,
            "warnings": self.warnings,
            "caveats": list(self.caveats),
            "limits": limits,
            "truncation": self.truncation,
            "plan": self.plan_info,
            "gene_lookup": dict(self.gene_info),
            "consensus": dict(self.consensus_info or {}),
            "qc": self.qc_info,
            "cross_model": self.cross_info,
            "merged_models": dict(self.merged_info or {}),
            "peaks_de": dict(self.peaks_info or {}),
            "annotation_coverage": {
                k: v
                for k, v in self.ann_info.items()
                if k
                not in ("coverage_rows", "identifier_rows", "coverage_fields", "identifier_fields")
            },
            "families": {
                "status": families_status,
                "status_detail": self.fam_info.get("status_detail"),
                "manifest_status": self.fam_info.get("manifest_status"),
            },
        }
        payload = {
            "schema_version": OVERVIEW_SCHEMA_VERSION,
            "generated_at": self.created,
            "title": f"{_R('seg.s580')}",
            "organism": organism_payload,
            "input_mode": copy.deepcopy(self.input_mode),
            "overview": overview,
            "options": options,
            "limits": limits,
            "truncation": self.truncation,
            "caveats": list(self.caveats),
            "findings": self.findings,
            "findings_summary": self.findings_summary,
            "families": self.families_payload,
            "models": self._build_models_payload(),
            "links": self.links,
            "report_status": self.report_status,
            "plan": self.plan_info,
            "gene_lookup": quality["gene_lookup"],
            "consensus": quality["consensus"],
            "qc": quality["qc"],
            "cross_model": quality["cross_model"],
            "merged_models": quality["merged_models"],
            "peaks_de": quality["peaks_de"],
            "annotation_coverage": quality["annotation_coverage"],
            "quality": quality,
            "inputs_read": sorted(set(self.inputs_read)),
        }
        if large_dataset_block is not None:
            payload["large_dataset"] = large_dataset_block
            overview["large_dataset_status"] = {
                "configured": True,
                "mode": large_dataset_block.get("mode"),
                "active": large_dataset_block.get("active"),
                "reason_code": large_dataset_block.get("reason_code"),
                "reason": large_dataset_block.get("reason"),
                "seed": large_dataset_block.get("seed"),
                "n_records": (large_dataset_block.get("summary") or {}).get(
                    "n_records", 0
                ),
            }
            quality["large_dataset"] = large_dataset_block
        return payload, limits

    # ------------------------------------------------------------------
    # HTML
    # ------------------------------------------------------------------
    def _render_static_fallback(self, payload):
        ov = payload["overview"]
        parts = [
            '<div id="noscript-fallback" class="static-fallback">',
            f"{_R('seg.s581')}{_R('seg.s582')}{_R('seg.s583')}",
        ]
        org = payload.get("organism") or {}
        im = payload.get("input_mode") or ov.get("input_mode") or {}
        im_labels = im.get("labels") or {}
        im_det = im.get("detection") or {}
        im_line = ""
        if im:
            im_line = (
                f"input_mode: {_html_text(str(im.get('mode')))} "
                f"(source: {_html_text(str(im.get('source')))})"
            )
            if im.get("mode") == "mirna":
                im_line += (
                    f"; {_html_text(str(im_labels.get('feature_transition') or 'gene -> miRNA'))}"
                    "; miRNA mode: mRNA annotation/GO/orthology resources skipped or "
                    "not applicable; target-gene enrichment is not direct miRNA GO enrichment"
                )
            if im_det.get("reason"):
                im_line += f"; {_html_text(str(im_det.get('reason')))}"
            im_line = '<p class="note" id="overview-input-mode">' + im_line + "</p>"
        parts.append(
            im_line
            + f"{_R('seg.s438')}{_html_text(org.get('profile_key') or org.get('code') or '?')}</code>; "
            f"{_R('seg.s584')}{_html_text(ov.get('status'))}</strong>; "
            f"{_R('seg.s585')}{_html_text(format_int(ov.get('n_models')))}</strong> "
            f"(inferential: {_html_text(format_int(ov.get('n_inferential_models')))}, "
            f"descriptive two-sample: {_html_text(format_int(ov.get('n_descriptive_models')))}, "
            f"{_R('seg.s586')}{_html_text(format_int(ov.get('n_unavailable_models')))}); "
            f"{_R('seg.s587')}{_html_text(format_int(ov.get('n_genes')))}</strong>; "
            f"{_R('seg.s588')}{_html_text(format_int(ov.get('n_findings')))}</strong>; "
            f"{_R('seg.s589')}{_html_text(format_int(ov.get('n_families_total')))}</strong>; "
            f"{_R('seg.s590')}{_html_text(format_int(ov.get('n_warnings')))}</strong>.</p>"
        )
        if ov.get("status_detail") and ov.get("status_detail") != "ok":
            parts.append(f"{_R('seg.s591')}{_html_text(ov.get('status_detail'))}</p>")
        parts.append(
            f"{_R('seg.s592')}{_html_text(ov['thresholds'].get('padj_threshold'))}, "
            f"|log2FC| ≥ {_html_text(ov['thresholds'].get('lfc_threshold'))}, "
            f"min_models = {_html_text(ov['thresholds'].get('min_models'))}.</p>"
        )
        parts.append(
            f"{_R('seg.s593')}"
            + _html_text(format_datetime(payload.get("generated_at")))
            + "</code> · "
            + _html_text(_R("report.locale"))
            + ": "
            + _html_text(str(payload.get("locale") or self.locale))
            + " ("
            + _html_text(str(payload.get("locale_version") or catalog_version(self.locale)))
            + ")</p>"
        )

        # Key findings static table (capped)
        parts.append(f"{_R('seg.s594')}")
        shown = self.findings[:STATIC_MAX_FINDINGS]
        th = "".join(
            f'<th scope="col">{_html_text(c)}</th>'
            for c in ("severity", "type", "subject", "label", "models", "caveat")
        )
        rows_html = []
        for f in shown:
            link = ""
            if f.get("deep_link"):
                if str(f["deep_link"]).startswith("#"):
                    link = f' <a href="{_html_text(f["deep_link"])}{_R("seg.s595")}'
                else:
                    link = f' <a href="{_html_text(f["deep_link"])}{_R("seg.s595")}'
            models = ";".join(f.get("models") or [])
            rows_html.append(
                "<tr>"
                f"<td>{_html_text(f.get('severity'))}</td>"
                f"<td>{_html_text(f.get('type'))}</td>"
                f"<td>{_html_text(f.get('subject_type'))}:{_html_text(f.get('subject_id'))}</td>"
                f"<td>{_html_text(f.get('label'))}{link}</td>"
                f"<td>{_html_text(models)}</td>"
                f"<td>{_html_text(f.get('caveat'))}</td>"
                "</tr>"
            )
        if not rows_html:
            rows_html.append(f"{_R('seg.s596')}")
        parts.append(
            '<div class="static-table-wrap"><table class="static-table">'
            f"<thead><tr>{th}</tr></thead><tbody>{''.join(rows_html)}</tbody></table></div>"
        )
        if len(self.findings) > len(shown):
            parts.append(
                f"{_R('seg.s597')}{len(shown)}{_R('seg.s096')}{len(self.findings)}{_R('seg.s598')}"
                f"{_R('seg.s599')}"
            )
        parts.append("</section>")

        # Models static table
        parts.append(f"{_R('seg.s453')}")
        th = "".join(
            f'<th scope="col">{_html_text(c)}</th>'
            for c in (
                f"{_R('seg.s017')}",
                "slug",
                f"{_R('seg.s377')}",
                f"{_R('seg.s117')}",
                f"{_R('seg.s378')}",
                f"{_R('seg.s379')}",
                f"{_R('seg.s382')}",
                f"{_R('seg.s350')}",
                f"{_R('seg.s383')}",
            )
        )
        rows_html = []
        for m in payload.get("models") or []:
            rows_html.append(
                "<tr>"
                f"<td>{_html_text(m.get('name'))}</td>"
                f"<td><code>{_html_text(m.get('slug'))}</code></td>"
                f"<td>{_html_text(m.get('model_class'))}</td>"
                f"<td>{_html_text(m.get('status'))}</td>"
                f"<td>{_html_text(m.get('method_label') or m.get('method'))}</td>"
                f"<td>{_html_text(m.get('direction'))}</td>"
                f"<td>{_html_text(m.get('n_genes_with_de'))}</td>"
                f"<td>{_html_text(m.get('n_significant_genes'))}</td>"
                f"<td>{_html_text(m.get('comparability_status'))}</td>"
                "</tr>"
            )
        if not rows_html:
            rows_html.append(f"{_R('seg.s600')}")
        parts.append(
            '<div class="static-table-wrap"><table class="static-table">'
            f"<thead><tr>{th}</tr></thead><tbody>{''.join(rows_html)}</tbody></table></div>"
        )
        parts.append("</section>")

        # Families static table with anchors (id=family-<anchor>)
        fams = payload.get("families") or {}
        parts.append(f"{_R('seg.s601')}")
        fstatus = fams.get("status")
        if fstatus not in ("ok", "empty") or not fams.get("items"):
            detail = fams.get("status_detail") or fams.get("manifest_status") or ""
            parts.append(
                f"{_R('seg.s602')}{_html_text(fstatus)}"
                + (f"; {_html_text(detail)}" if detail else "")
                + ").</p>"
            )
        else:
            th = "".join(
                f'<th scope="col">{_html_text(c)}</th>'
                for c in (
                    f"{_R('seg.s270')}",
                    "ID",
                    f"{_R('seg.s603')}",
                    f"{_R('seg.s604')}",
                    f"{_R('seg.s349')}",
                    f"{_R('seg.s350')}",
                    f"{_R('seg.s008')}",
                    f"{_R('seg.s353')}",
                )
            )
            rows_html = []
            for item in fams.get("items") or []:
                anchor = item.get("anchor")
                rows_html.append(
                    f'<tr id="family-{_html_text(anchor)}">'
                    f"<td>{_html_text(item.get('family_name'))}</td>"
                    f"<td><code>{_html_text(item.get('family_id'))}</code></td>"
                    f"<td>{_html_text(item.get('family_source'))}</td>"
                    f"<td>{_html_text(item.get('n_genes_total'))} / {_html_text(item.get('n_genes_measured'))}</td>"
                    f"<td>{_html_text(item.get('n_genes_with_de'))}</td>"
                    f"<td>{_html_text(item.get('n_significant_genes'))}</td>"
                    f"<td>{_html_text(item.get('models_significant_text'))}</td>"
                    f"<td>{_html_text(item.get('top_genes_text'))}</td>"
                    "</tr>"
                )
            parts.append(
                '<div class="static-table-wrap"><table class="static-table">'
                f"<thead><tr>{th}</tr></thead><tbody>{''.join(rows_html)}</tbody></table></div>"
            )
            if fams.get("families_omitted", 0) > 0:
                parts.append(
                    f"{_R('seg.s605')}{fams.get('families_embedded')}{_R('seg.s096')}{fams.get('n_families_total')} "
                    f"{_R('seg.s606')}"
                    "<code>overview/family_summary.tsv</code>.</p>"
                )
        parts.append("</section>")

        # Merged-model consensus static table (additive, opt-in)
        mm = self.merged_info or {}
        parts.append(
            '<section id="merged-models"><h2>Merged-model consensus tables (merged_models)</h2>'
        )
        mm_status = _clean(mm.get("status"))
        if mm_status not in ("ok", "partial"):
            detail = _clean(mm.get("status_detail"))
            parts.append(
                f"<p>merged_models status: <strong>{_html_text(mm_status or 'unavailable')}</strong>"
                + (f"; {_html_text(detail)}" if detail else "")
                + ".</p>"
            )
        else:
            parts.append(
                "<p>Conservative exploratory consensus across compatible models; not "
                "independent replication and not a formal p-value combination.</p>"
            )
            rows = self.merged_summary_rows or []
            if rows:
                th = "".join(
                    f'<th scope="col">{_html_text(c)}</th>'
                    for c in (
                        "id",
                        "status",
                        "compatibility_status",
                        "n_genes_intersection",
                        "n_same_sign",
                        "n_sign_disagreement",
                        "n_zero_lfc",
                        "n_missing_value",
                        "merged_de_path",
                    )
                )
                rows_html = []
                for r in rows:
                    rows_html.append(
                        "<tr>"
                        f"<td><code>{_html_text(r.get('id'))}</code></td>"
                        f"<td>{_html_text(r.get('status'))}</td>"
                        f"<td>{_html_text(r.get('compatibility_status'))}</td>"
                        f"<td>{_html_text(r.get('n_genes_intersection'))}</td>"
                        f"<td>{_html_text(r.get('n_same_sign'))}</td>"
                        f"<td>{_html_text(r.get('n_sign_disagreement'))}</td>"
                        f"<td>{_html_text(r.get('n_zero_lfc'))}</td>"
                        f"<td>{_html_text(r.get('n_missing_value'))}</td>"
                        f"<td>{_html_text(r.get('merged_de_path'))}</td>"
                        "</tr>"
                    )
                parts.append(
                    '<div class="static-table-wrap"><table class="static-table">'
                    f"<thead><tr>{th}</tr></thead><tbody>{''.join(rows_html)}</tbody></table></div>"
                )
            else:
                parts.append(
                    "<p>No merged_models summary rows were loaded from the declared "
                    "<code>merged_models_summary.tsv</code>.</p>"
                )
        parts.append("</section>")

        # Peak-level DE / peak-to-gene aggregation static table (additive, opt-in)
        pd = self.peaks_info or {}
        parts.append(
            '<section id="peaks-de"><h2>Peak-level DE and peak-to-gene aggregation (peaks_de)</h2>'
        )
        pd_status = _clean(pd.get("status"))
        if pd_status not in ("ok", "partial"):
            pd_detail = _clean(pd.get("status_detail"))
            parts.append(
                f"<p>peaks_de status: <strong>{_html_text(pd_status or 'unavailable')}</strong>"
                + (f"; {_html_text(pd_detail)}" if pd_detail else "")
                + ".</p>"
            )
        else:
            parts.append(
                "<p>Opt-in exploratory peak-level DE with deterministic peak-to-gene "
                "aggregation; multi-mapping/unmapped/antisense/nested peaks are reported "
                "in the declared mapping tables.</p>"
            )
            mapping = pd.get("mapping") if isinstance(pd.get("mapping"), dict) else {}
            if mapping:
                parts.append(
                    "<p>Mapping: "
                    f"{_html_text(mapping.get('n_peaks_mapped'))} of "
                    f"{_html_text(mapping.get('n_peaks'))} peaks mapped; "
                    f"unmapped={_html_text(mapping.get('n_peaks_unmapped'))}, "
                    f"multi_gene={_html_text(mapping.get('n_multi_gene_peaks'))}, "
                    f"overlapping_peak_pairs={_html_text(mapping.get('n_overlapping_peak_pairs'))}, "
                    f"antisense_pairs={_html_text(mapping.get('n_antisense_pairs'))}.</p>"
                )
            rows = self.peaks_summary_rows or []
            if rows:
                th = "".join(
                    f'<th scope="col">{_html_text(c)}</th>'
                    for c in (
                        "model",
                        "status",
                        "engine",
                        "methods_run",
                        "primary_method",
                        "n_samples_used",
                        "n_peaks_tested",
                        "n_genes_aggregated",
                        "aggregation",
                        "enrichment_cut",
                        "enrichment_by_peaks_total",
                        "enrichment_by_peaks_up",
                        "enrichment_by_peaks_down",
                        "enrichment_by_genes_total",
                        "enrichment_by_genes_up",
                        "enrichment_by_genes_down",
                        "enrichment_direction_conflicts",
                        "manifest",
                    )
                )
                rows_html = []
                for r in rows:
                    rows_html.append(
                        "<tr>"
                        f"<td>{_html_text(r.get('model'))}</td>"
                        f"<td>{_html_text(r.get('status'))}</td>"
                        f"<td>{_html_text(r.get('engine'))}</td>"
                        f"<td>{_html_text(r.get('methods_run'))}</td>"
                        f"<td>{_html_text(r.get('primary_method'))}</td>"
                        f"<td>{_html_text(r.get('n_samples_used'))}</td>"
                        f"<td>{_html_text(r.get('n_peaks_tested'))}</td>"
                        f"<td>{_html_text(r.get('n_genes_aggregated'))}</td>"
                        f"<td>{_html_text(r.get('aggregation'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_cut'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_by_peaks_total'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_by_peaks_up'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_by_peaks_down'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_by_genes_total'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_by_genes_up'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_by_genes_down'))}</td>"
                        f"<td>{_html_text(r.get('enrichment_direction_conflicts'))}</td>"
                        f"<td>{_html_text(r.get('manifest'))}</td>"
                        "</tr>"
                    )
                parts.append(
                    '<div class="static-table-wrap"><table class="static-table">'
                    f"<thead><tr>{th}</tr></thead><tbody>{''.join(rows_html)}</tbody></table></div>"
                )
            else:
                parts.append(
                    "<p>No peaks_de summary rows were loaded from the declared "
                    "<code>peaks_de_summary.tsv</code>.</p>"
                )
        parts.append("</section>")

        # Reports static links
        parts.append(f"{_R('seg.s607')}")
        links = payload.get("links") or []
        if links:
            parts.append("<ul>")
            for link in links:
                parts.append(
                    f'<li><a href="{_html_text(link.get("href"))}">'
                    f"{_html_text(link.get('label'))}</a> "
                    f"(<code>{_html_text(link.get('href'))}</code>)</li>"
                )
            parts.append("</ul>")
        else:
            parts.append(f"{_R('seg.s608')}")
        parts.append("</section>")

        # Limits / caveats static
        parts.append(f"{_R('seg.s609')}")
        trunc = payload.get("truncation") or {}
        parts.append(
            f"{_R('seg.s610')}{f'{_R("seg.s158")}' if trunc.get('any_truncated') else f'{_R("seg.s159")}'}. "
            f"{_R('seg.s611')}{_html_text(json.dumps(payload.get('limits') or {}, ensure_ascii=False, sort_keys=True))}</p>"
        )
        caveats = payload.get("caveats") or []
        if caveats:
            parts.append("<ul>")
            for c in caveats:
                parts.append(f"<li>{_html_text(c)}</li>")
            parts.append("</ul>")
        warnings = (payload.get("quality") or {}).get("warnings") or []
        if warnings:
            parts.append(f"{_R('seg.s612')}")
            for w in warnings[:100]:
                parts.append(
                    f"<li><code>{_html_text(w.get('code'))}</code> "
                    f"[{_html_text(w.get('target'))}] {_html_text(w.get('message'))}</li>"
                )
            parts.append("</ul>")
        parts.append("</section>")
        parts.append("</div>")
        return "".join(parts)

    def _render_html(self, payload):
        template_path = _SCRIPTS_DIR / OVERVIEW_TEMPLATE_NAME
        template_text = localize_placeholders(
            template_path.read_text(encoding="utf-8"), self.locale
        )
        title = f"{_R('seg.s580')}"
        org = self.organism
        org_code = org.get("code") or org.get("profile_key")
        if org_code:
            title += f" ({org_code})"
        if (self.input_mode or {}).get("mode") == "mirna":
            title += " — gene -> miRNA"
        static_html = self._render_static_fallback(payload)
        values = {
            "TITLE": html.escape(title, quote=True),
            "STATIC_HTML": static_html,
            "DATA_JSON": _json_for_html_script(payload),
        }
        return re.sub(
            r"__(TITLE|STATIC_HTML|DATA_JSON)__",
            lambda m: values[m.group(1)],
            template_text,
        )

    # ------------------------------------------------------------------
    # Build / write
    # ------------------------------------------------------------------
    def build(self):
        self._load_plan()
        self._load_models()
        self._build_links()
        self._load_qc()
        self._load_cross_model()
        self._load_merged_models()
        self._load_peaks_de()
        self._load_annotation_coverage()
        self._load_gene_lookup()
        self._load_consensus()
        self._maybe_fallback_genes()
        self._load_gene_families()
        if not self.families_payload:
            self._finalize_family_payload()
        self._collect_findings()
        self._add_caveats()
        status, status_detail = self._build_status()
        payload, limits = self._build_payload(status, status_detail)
        self._finalize_static_truncation()
        payload, limits = self._build_payload(status, status_detail)
        meta = locale_metadata(self.locale)
        payload.update(meta)
        payload["localization"] = meta
        if self.redaction.enabled:
            payload = self.redaction.redact_obj(payload)
            self.findings = payload.get("findings") or []
            payload["redaction"] = self.redaction.metadata()
        html_text = self._render_html(payload)
        if self.redaction.enabled:
            html_text = self.redaction.redact_html(html_text)

        self.out_abs.mkdir(parents=True, exist_ok=True)
        _clean_output_dir(self.out_abs)
        self.out_abs.mkdir(parents=True, exist_ok=True)
        self.html_abs.parent.mkdir(parents=True, exist_ok=True)

        _atomic_write_json(self.out_abs / "overview_data.json", payload, compact=True)
        findings_payload = {
            "schema_version": OVERVIEW_SCHEMA_VERSION,
            "generated_at": self.created,
            "n_findings": len(self.findings),
            "summary": self.findings_summary,
            "counts": self.findings_summary,
            "findings": self.findings,
        }
        if self.redaction.enabled:
            findings_payload = self.redaction.redact_obj(findings_payload)
        _atomic_write_json(
            self.out_abs / "findings.json",
            findings_payload,
            compact=True,
        )
        finding_rows = self._build_finding_rows()
        if self.redaction.enabled:
            finding_rows = self.redaction.redact_obj(finding_rows)
        _write_tsv(self.out_abs / "findings.tsv", FINDINGS_TSV_COLUMNS, finding_rows)
        family_rows = self._build_family_summary_rows()
        if self.redaction.enabled:
            family_rows = self.redaction.redact_obj(family_rows)
        _write_tsv(
            self.out_abs / "family_summary.tsv",
            FAMILY_SUMMARY_COLUMNS,
            family_rows,
        )
        _atomic_write_text(self.html_abs, html_text)

        # relative paths from out_dir (same convention as dashboard/gene_lookup)
        out_file_paths = [
            ("overview_data.json", self.out_abs / "overview_data.json"),
            ("findings.tsv", self.out_abs / "findings.tsv"),
            ("findings.json", self.out_abs / "findings.json"),
            ("family_summary.tsv", self.out_abs / "family_summary.tsv"),
        ]
        files = []
        file_sizes = {}
        for rel, path in out_file_paths:
            files.append(rel)
            file_sizes[rel] = path.stat().st_size
        html_rel = _rel_url(self.out_abs, self.html_abs)
        if html_rel not in files:
            files.append(html_rel)
        file_sizes[html_rel] = self.html_abs.stat().st_size

        organism_code = self.organism.get("code") or self.organism.get("profile_key")
        families_status = self.fam_info.get("status") or "unavailable"
        findings_counts = {
            "total": len(self.findings),
            "by_type": dict(self.findings_summary.get("by_type") or {}),
            "by_severity": dict(self.findings_summary.get("by_severity") or {}),
        }
        manifest = {
            "step": "overview",
            "schema_version": OVERVIEW_SCHEMA_VERSION,
            "status": status,
            "status_detail": status_detail,
            "created": self.created,
            "locale": self.locale,
            "locale_version": catalog_version(self.locale),
            "locale_catalog": catalog_relpath(self.locale),
            "localization": locale_metadata(self.locale),
            "redaction": self.redaction.metadata(),
            "organism": organism_code,
            "organism_name": self.organism.get("name"),
            "organism_profile_key": self.organism.get("profile_key"),
            "input_mode": copy.deepcopy(self.input_mode),
            "results_dir": _rel_display(self.results_abs, self.root),
            "out_dir": _rel_display(self.out_abs, self.root),
            "html_path": _rel_display(self.html_abs, self.root),
            "manifest_file": "overview.manifest.json",
            "n_models": len(self.models),
            "n_inferential_models": sum(
                1 for m in self.models if m.get("model_class") == "inferential"
            ),
            "n_descriptive_models": sum(
                1 for m in self.models if m.get("model_class") == "descriptive"
            ),
            "n_unavailable_models": sum(
                1 for m in self.models if m.get("model_class") == "unavailable"
            ),
            "n_findings": len(self.findings),
            "findings": findings_counts,
            "consensus": dict(self.consensus_info or {}),
            "merged_models": dict(self.merged_info or {}),
            "peaks_de": dict(self.peaks_info or {}),
            "families": {
                "status": families_status,
                "status_detail": self.fam_info.get("status_detail"),
                "manifest_status": self.fam_info.get("manifest_status"),
                "default_source": self.family_payload_default_source(),
                "n_families_total": len(self.family_summaries),
                "n_families_embedded": len(self.family_items),
                "n_memberships_total": sum(s["n_genes_total"] for s in self.family_summaries),
                "n_sources": len(self.fam_info.get("manifest_sources") or []),
            },
            "family_status": families_status,
            "families_status": families_status,
            "sources": list(self.source_files),
            "source_files": list(self.source_files),
            "warnings": list(self.warnings),
            "caveats": list(self.caveats),
            "files": files,
            "file_sizes": file_sizes,
            "inputs_read": sorted(set(self.inputs_read)),
            "limits": limits,
            "options": dict(self.options),
            "truncation": self.truncation,
            **(
                {"large_dataset": payload["large_dataset"]}
                if "large_dataset" in payload else (
                    {
                        "large_dataset": large_dataset_manifest_block(
                            self.large_dataset_state, []
                        )
                    }
                    if state_is_configured(self.large_dataset_state) else {}
                )
            ),
            "links": [link["href"] for link in self.links],
            "plan": {
                "status": self.plan_status,
                "status_detail": self.plan_status_detail,
                "n_steps": self.plan_info.get("n_steps"),
                "n_enabled_steps": len(self.plan_info.get("enabled_steps") or []),
                "n_disabled_steps": len(self.plan_info.get("disabled_steps") or []),
            },
        }
        _atomic_write_json(self.out_abs / "overview.manifest.json", manifest, compact=False)
        return manifest, payload

    def family_payload_default_source(self):
        return self.families_payload.get("default_source")

    def _finalize_static_truncation(self):
        # Update static table truncation record based on final findings list
        # (inside _collect_findings it already exists; keep in sync).
        total = len(self.findings)
        shown = min(total, STATIC_MAX_FINDINGS)
        self.truncation["static_findings_table"] = {
            "cap": STATIC_MAX_FINDINGS,
            "total": total,
            "shown": shown,
            "omitted": max(0, total - shown),
            "truncated": total > shown,
            "full_data_file": "findings.tsv",
            "note": "Static <noscript> table only; interactive HTML/JSON contain all reported findings.",
        }
        self.truncation["any_truncated"] = any(
            key != "static_findings_table" and isinstance(rec, dict) and rec.get("truncated")
            for key, rec in self.truncation.items()
        )


# ---------------------------------------------------------------------------
# Public API / CLI
# ---------------------------------------------------------------------------
def generate_overview(
    root,
    results_dir="results",
    out_dir="results/overview",
    html_path="results/index.html",
    config=None,
    plan=None,
    options=None,
    created=None,
    locale=None,
    redaction=None,
    share=False,
    redact=False,
):
    """Generate the offline overview report and return ``(manifest, payload)``."""
    root = Path(root).resolve()
    results_abs = _resolve_path(root, results_dir if results_dir is not None else "results")
    out_abs = _resolve_path(root, out_dir if out_dir is not None else "results/overview")
    if html_path is None:
        html_abs = results_abs / OVERVIEW_HTML_NAME
    else:
        html_abs = _resolve_path(root, html_path)
    # normalize absolute / relative forms without requiring existence
    results_abs = Path(os.path.abspath(str(results_abs)))
    out_abs = Path(os.path.abspath(str(out_abs)))
    html_abs = Path(os.path.abspath(str(html_abs)))
    builder = OverviewBuilder(
        root=root,
        results_abs=results_abs,
        out_abs=out_abs,
        html_abs=html_abs,
        config=config,
        plan_arg=plan,
        options_arg=options,
        created=created,
        locale=locale,
        redaction=redaction,
        share=share,
        redact=redact,
    )
    with locale_context(builder.locale):
        return builder.build()


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Build the offline RTrans overview report (findings, families, navigation)"
    )
    parser.add_argument("--root", required=True, help="Project root")
    parser.add_argument(
        "--results-dir",
        default=None,
        help="Results directory (default: results or config results_dir)",
    )
    parser.add_argument(
        "--out-dir", default=None, help="Output directory (default: <results>/overview)"
    )
    parser.add_argument(
        "--html-path", default=None, help="Overview HTML path (default: <results>/index.html)"
    )
    parser.add_argument(
        "--config-b64",
        default=None,
        help="Base64-encoded JSON config (optional; enables config.overview options)",
    )
    parser.add_argument(
        "--created", default=None, help="Override created timestamp (reproducible tests)"
    )
    parser.add_argument("--locale", default=None, help="UI/report language: en (default) or ru")
    parser.add_argument(
        "--redact",
        action="store_true",
        help="Enable sensitive-metadata redaction for report copies",
    )
    parser.add_argument(
        "--share",
        action="store_true",
        help="Alias for --redact (shareable report mode)",
    )
    args = parser.parse_args(argv)
    root = Path(args.root).resolve()
    config = None
    if args.config_b64:
        try:
            decoded = json.loads(base64.b64decode(args.config_b64.encode("ascii")).decode("utf-8"))
        except Exception as exc:
            print(f"error: cannot decode --config-b64: {exc}", file=sys.stderr)
            return 1
        if isinstance(decoded, dict):
            config = decoded
        else:
            print("error: --config-b64 must decode to a JSON object", file=sys.stderr)
            return 1
    locale = resolve_locale(config, args.locale)
    results_dir = args.results_dir
    if not results_dir and isinstance(config, dict):
        results_dir = _clean(config.get("results_dir"))
    results_dir = results_dir or "results"
    results_abs = _resolve_path(root, results_dir)
    out_dir = args.out_dir or str(results_abs / OVERVIEW_DIRNAME)
    html_path = args.html_path or str(results_abs / OVERVIEW_HTML_NAME)
    try:
        manifest, _payload = generate_overview(
            root=root,
            results_dir=results_dir,
            out_dir=out_dir,
            html_path=html_path,
            config=config,
            created=args.created,
            locale=locale,
            redact=args.redact,
            share=args.share,
        )
    except Exception as exc:
        print(f"error: overview generation failed: {exc}", file=sys.stderr)
        return 1
    print(
        f"Overview: status={manifest['status']}; findings={manifest['n_findings']}; "
        f"models={manifest['n_models']}; families={manifest['families']['status']}; "
        f"files={len(manifest['files'])}"
    )
    for w in manifest.get("warnings") or []:
        print(f"warning [{w.get('code')}] {w.get('target')}: {w.get('message')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
