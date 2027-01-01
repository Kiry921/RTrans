"""Sensitive-metadata redaction for shareable offline reports (issue #52).

RTrans keeps raw machine-readable analysis results under ``results/`` (DE
tables, CPM matrices, QC tables, manifests) untouched.  Report generators read
those files and produce self-contained HTML/JSON/TSV report copies.  This
module implements an explicit, opt-in redaction mode used only at report
generation time (configured via ``reporting.redaction`` or explicit
``--redact`` / ``--share`` CLI flags) so local default behaviour is preserved.

Design:
  * ``mode: local`` (default, disabled) produces unchanged local reports and
    records ``redaction.status = disabled`` plus ``contains_sensitive_metadata``
    when potentially sensitive sample metadata fields are present.
  * ``mode: share`` enables redaction with safe defaults:
      - sample identifiers (from the configured samples table / sample columns
        and CPM sample lists) are consistently replaced by stable pseudonyms
        (``REDACTED_SAMPLE_001`` ...);
      - identifier-like and clinical/phenotype columns in sample metadata
        (subject/patient/donor/individual/participant/clinical/phenotype/
        diagnosis/disease/medical/health/sex/gender/age/bmi/race/ethnicity
        and columns ending in ``_id``) are masked; analysis fields such as
        ``Condition``/``Batch``/``gene_id``/``model``/``method`` are kept;
      - explicit ``sensitive_columns`` (alias ``mask_columns``) are fully
        masked with ``[REDACTED]``;
      - explicit ``identifier_columns`` are replaced with stable per-column
        pseudonyms.
  * values are redacted recursively in tables (column-aware), nested JSON
    payloads, free-form strings, HTML text/attributes/links, HTML tables and
    gzip+base64 embedded chunks (redaction happens before serialization).
  * raster PNG/PDF plots are not pixel-redacted; share mode expects plot data
    labels to be redacted before rendering where applicable (dashboard plots
    are generated in-browser from redacted JSON).  This limitation is
    documented and recorded in the redaction metadata (see
    ``docs/report_redaction.md``).  Redaction is not access control.
"""

from __future__ import annotations

import argparse
import base64
import csv
import gzip
import html as _html
import json
import os
import re
import sys
from pathlib import Path
from urllib.parse import quote as _url_quote

MASK_VALUE = "[REDACTED]"
PSEUDONYM_PREFIX = "REDACTED_"
SAMPLE_PREFIX = "REDACTED_SAMPLE_"
DEFAULT_MODE = "local"
SUPPORTED_MODES = ("local", "share")

# Columns that are always treated as sample identifiers in report copies.
SAMPLE_NAME_COLUMNS = (
    "sample names",
    "sample name",
    "sample_id",
    "sample id",
    "samplename",
    "sample",
)

# Safe default identifier/clinical sensitivity patterns for sample metadata.
# Deliberately excludes analysis design fields (Condition, Batch, Treatment,
# Group, Time, Event, ...) and genomic identifiers (gene_id, model, method).
_AUTO_SENSITIVE_TOKENS = (
    "subject",
    "patient",
    "donor",
    "individual",
    "participant",
    "clinical",
    "phenotype",
    "diagnosis",
    "disease",
    "medical",
    "health",
    "sex",
    "gender",
    "age",
    "bmi",
    "race",
    "ethnicity",
)
_AUTO_SENSITIVE_SUFFIXES = {
    "id",
    "ids",
    "name",
    "names",
    "status",
    "group",
    "type",
    "category",
    "value",
    "code",
    "stage",
    "score",
    "label",
    "number",
    "date",
}
# Genomic/analysis identifiers and design fields that must never be masked by
# the automatic *_id heuristic.
_SAFE_ID_PREFIXES = {
    "gene",
    "transcript",
    "protein",
    "model",
    "method",
    "step",
    "file",
    "path",
    "source",
    "feature",
    "ensembl",
    "entrez",
    "uniprot",
    "contrast",
    "coefficient",
    "analysis",
    "task",
    "job",
    "run",
    "config",
    "condition",
    "batch",
    "replicate",
    "pair",
    "block",
    "time",
    "event",
    "pathway",
    "collection",
    "family",
    "module",
}
_UNSAFE_HEADER_RE = re.compile(r"[^a-z0-9]+")
_CAMEL_RE = re.compile(r"([a-z0-9])([A-Z])")


def is_sample_name_column(name) -> bool:
    if name is None:
        return False
    norm = " ".join(str(name).strip().lower().split())
    return norm in SAMPLE_NAME_COLUMNS


def _semantic_tokens(name):
    text = _CAMEL_RE.sub(r"\1_\2", str(name).strip())
    text = re.sub(r"[^A-Za-z0-9]+", "_", text)
    return [t.lower() for t in text.split("_") if t]


def is_auto_sensitive_column(name, *, sample_metadata=False) -> bool:
    """Return True for safe default sensitive metadata columns (share mode).

    ``sample_metadata=True`` additionally treats identifier-like ``*_id`` /
    joined ``patientid`` style sample metadata columns as sensitive, with a
    safe exclusion list for genomic/analysis identifiers such as ``gene_id``.
    """
    if name is None:
        return False
    text = str(name).strip()
    if not text:
        return False
    if is_sample_name_column(text):
        return True
    tokens = _semantic_tokens(text)
    if not tokens:
        return False
    for token in tokens:
        if token in _AUTO_SENSITIVE_TOKENS:
            return True
        for auto in _AUTO_SENSITIVE_TOKENS:
            if token.startswith(auto) and token[len(auto) :] in _AUTO_SENSITIVE_SUFFIXES:
                return True
    if sample_metadata:
        if len(tokens) >= 2 and tokens[-1] in ("id", "ids"):
            prefix = tokens[:-1]
            if not any(t in _SAFE_ID_PREFIXES for t in prefix):
                return True
        if len(tokens) == 1 and tokens[0].endswith("id") and len(tokens[0]) > 2:
            stem = tokens[0][:-2]
            if stem not in _SAFE_ID_PREFIXES:
                for auto in _AUTO_SENSITIVE_TOKENS:
                    if stem == auto or stem.startswith(auto):
                        return True
    return False


def _as_str_list(value, field):
    if value is None:
        return []
    if isinstance(value, str):
        items = [value]
    elif isinstance(value, (list, tuple)):
        items = list(value)
    else:
        raise ValueError(f"`{field}` must be a list of non-empty column names")
    out = []
    seen = set()
    for item in items:
        if not isinstance(item, str) or not item.strip():
            raise ValueError(f"`{field}` must be a list of non-empty column names")
        name = item.strip()
        if name.casefold() not in seen:
            seen.add(name.casefold())
            out.append(name)
    return out


def _merge_lists(*lists):
    out = []
    seen = set()
    for items in lists:
        for item in items or []:
            if item.casefold() not in seen:
                seen.add(item.casefold())
                out.append(item)
    return out


def normalize_redaction_config(raw=None, *, share=False, redact=False) -> dict:
    """Resolve/normalize redaction configuration.

    Accepts a full config mapping (with ``reporting.redaction`` and/or flat
    ``reporting.*`` aliases), a ``reporting`` block, a ``redaction`` block, or
    a previously-normalized policy.  Raises ValueError on invalid input.
    """
    base = {}
    samples = None
    if isinstance(raw, dict):
        # Full config or reporting wrapper (including reporting: null/absent).
        if "reporting" in raw:
            rep = raw.get("reporting") if isinstance(raw.get("reporting"), dict) else {}
            base = (
                dict(rep.get("redaction") or {}) if isinstance(rep.get("redaction"), dict) else {}
            )
            # Flat aliases under reporting: share_mode / sensitive_columns /
            # identifier_columns / mask_columns.
            for key in (
                "share_mode",
                "enabled",
                "mode",
                "sensitive_columns",
                "identifier_columns",
                "mask_columns",
                "auto_identifiers",
            ):
                if key in rep and key != "redaction":
                    if key in base and key in (
                        "sensitive_columns",
                        "identifier_columns",
                        "mask_columns",
                    ):
                        # Merge list aliases rather than dropping nested values.
                        if isinstance(base[key], list) and isinstance(rep[key], list):
                            base[key] = list(base[key]) + list(rep[key])
                        continue
                    base[key] = rep[key]
            if "samples" in raw:
                samples = raw.get("samples")
            elif "samples" in rep:
                samples = rep.get("samples")
        elif "redaction" in raw and isinstance(raw.get("redaction"), dict):
            base = dict(raw.get("redaction") or {})
            samples = raw.get("samples")
        else:
            policy_keys = {
                "enabled",
                "mode",
                "share_mode",
                "sensitive_columns",
                "identifier_columns",
                "mask_columns",
                "auto_identifiers",
                "mask_value",
                "samples_path",
                "status",
                "redaction_status",
                "masked_columns",
                "identifier_columns_observed",
                "n_values_redacted",
                "n_tables_redacted",
                "warnings",
                "configured_sensitive_columns",
                "configured_identifier_columns",
                "contains_sensitive_metadata",
                "sample_ids_redacted",
                "auto_sensitive_columns",
                "pseudonym_prefix",
                "limitations",
                "samples",
            }
            config_indicator = {
                "ui",
                "reports",
                "locale",
                "overview",
                "dashboard",
                "publication",
                "samples",
                "models",
                "species",
                "results_dir",
                "steps",
                "counts",
                "organism",
                "parameters_file",
                "run_manifest",
                "qc",
                "survival",
                "time_course",
                "batch_sensitivity",
                "unwanted_variation",
                "bias_diagnostics",
                "large_dataset",
                "log_dir",
                "preset",
            }
            key_set = set(raw.keys())
            if key_set & config_indicator and not key_set <= policy_keys:
                # Full config mapping without a reporting section: local/no redaction.
                base = {}
                samples = raw.get("samples")
            else:
                base = dict(raw)
                samples = raw.get("samples_path", raw.get("samples"))
    elif raw is not None:
        raise ValueError("redaction configuration must be a mapping")

    allowed = {
        "enabled",
        "mode",
        "share_mode",
        "sensitive_columns",
        "identifier_columns",
        "mask_columns",
        "auto_identifiers",
        "mask_value",
        "samples_path",
        # normalized metadata fields tolerated for round-tripping
        "status",
        "redaction_status",
        "masked_columns",
        "n_values_redacted",
        "n_tables_redacted",
        "warnings",
        "configured_sensitive_columns",
        "configured_identifier_columns",
        "contains_sensitive_metadata",
        "sample_ids_redacted",
        "auto_sensitive_columns",
        "identifier_columns_observed",
        "pseudonym_prefix",
        "limitations",
        "samples",
    }
    unknown = sorted(k for k in base if k not in allowed)
    if unknown:
        raise ValueError(f"unknown reporting.redaction key(s): {', '.join(unknown)}")

    enabled_raw = base.get("enabled")
    if enabled_raw is not None and not isinstance(enabled_raw, bool):
        raise ValueError("`reporting.redaction.enabled` must be true or false")
    share_mode_raw = base.get("share_mode")
    if share_mode_raw is not None and not isinstance(share_mode_raw, bool):
        raise ValueError("`reporting.redaction.share_mode` must be true or false")

    mode = base.get("mode", DEFAULT_MODE)
    if mode is None:
        mode = DEFAULT_MODE
    if not isinstance(mode, str):
        raise ValueError("`reporting.redaction.mode` must be 'local' or 'share'")
    mode = mode.strip().lower()
    if mode not in SUPPORTED_MODES:
        raise ValueError(
            f"unsupported `reporting.redaction.mode` {mode!r}; supported: local, share"
        )
    if share_mode_raw is True:
        mode = "share"
    if mode == "share" and enabled_raw is False:
        raise ValueError("`reporting.redaction.enabled=false` conflicts with mode='share'")
    enabled = (
        bool(enabled_raw) or mode == "share" or bool(share_mode_raw) or bool(share) or bool(redact)
    )
    if (share or redact) and enabled_raw is False:
        # CLI override explicitly requests redaction even if config disables it.
        enabled = True
    if enabled and mode == "local":
        # Explicit enabled with default local mode selects share/redaction mode.
        mode = "share"

    sensitive = _as_str_list(base.get("sensitive_columns"), "reporting.redaction.sensitive_columns")
    mask = _as_str_list(base.get("mask_columns"), "reporting.redaction.mask_columns")
    identifiers = _as_str_list(
        base.get("identifier_columns"), "reporting.redaction.identifier_columns"
    )
    sensitive = _merge_lists(sensitive, mask)

    auto_raw = base.get("auto_identifiers", True)
    if not isinstance(auto_raw, bool):
        raise ValueError("`reporting.redaction.auto_identifiers` must be true or false")

    mask_value = base.get("mask_value", MASK_VALUE)
    if not isinstance(mask_value, str) or not mask_value.strip():
        raise ValueError("`reporting.redaction.mask_value` must be a non-empty string")
    mask_value = mask_value.strip()

    samples_path = base.get("samples_path", samples)
    if samples_path is not None and not isinstance(samples_path, str):
        raise ValueError("`reporting.redaction.samples_path` must be a string or null")

    policy = {
        "enabled": bool(enabled),
        "mode": "share" if (mode == "share" or enabled) else "local",
        "sensitive_columns": sensitive,
        "identifier_columns": identifiers,
        "mask_columns": mask,
        "auto_identifiers": bool(auto_raw),
        "mask_value": mask_value,
        "samples_path": samples_path,
    }
    return policy


class RedactionContext:
    """Stateful redaction context: policy, sample metadata maps and counters."""

    def __init__(self, policy, root=None, samples_rows=None):
        self.policy = normalize_redaction_config(policy)
        self.enabled = bool(self.policy["enabled"])
        self.mode = self.policy["mode"]
        self.root = Path(root).resolve() if root is not None else None
        self.sensitive_columns = {c.casefold() for c in self.policy["sensitive_columns"]}
        self.identifier_columns = {c.casefold() for c in self.policy["identifier_columns"]}
        self.auto_identifiers = bool(self.policy["auto_identifiers"]) and self.enabled
        self.mask_value = self.policy["mask_value"]
        self.column_masks = {}  # lower header -> "sensitive" | "identifier"
        self.column_value_maps = {}  # lower header -> {raw: replacement}
        self.value_map = {}  # distinctive raw value -> replacement
        self.sample_map = {}  # sample id -> pseudonym
        self.masked_columns_observed = []
        self.identifier_columns_observed = []
        self.auto_sensitive_columns = []
        self.n_values_redacted = 0
        self.n_tables_redacted = 0
        self.warnings = []
        self.samples_available = False
        self._pseudonym_counters = {}
        self._load_samples(samples_rows)

    # ------------------------------------------------------------------
    # Construction helpers
    # ------------------------------------------------------------------
    @classmethod
    def from_config(cls, root, config=None, *, explicit=None, share=False, redact=False):
        """Build a context from a config mapping and optional explicit policy."""
        cfg = config if isinstance(config, dict) else {}
        if explicit is not None:
            # explicit may be a full policy wrapper or normalized policy
            policy = normalize_redaction_config(explicit, share=share, redact=redact)
            # retain samples path from config if explicit lacks one
            if not policy.get("samples_path"):
                policy["samples_path"] = _extract_samples_path(cfg)
        else:
            policy = normalize_redaction_config(cfg, share=share, redact=redact)
        return cls(policy, root=root)

    def _samples_file(self):
        sp = self.policy.get("samples_path")
        if not sp:
            return None
        p = Path(str(sp))
        if p.is_absolute():
            return p
        if self.root is not None:
            return self.root / p
        return p

    def _load_samples(self, samples_rows=None):
        rows = samples_rows
        if rows is None:
            path = self._samples_file()
            if path is not None and path.exists() and path.is_file():
                try:
                    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
                        reader = csv.reader(fh, delimiter="\t")
                        data = [r for r in reader if r and any(str(c).strip() for c in r)]
                except Exception as exc:  # pragma: no cover - defensive
                    self.warnings.append(f"cannot read samples table for redaction: {exc}")
                    data = []
                if data:
                    header = [str(h).strip() for h in data[0]]
                    rows = data[1:]
                    self._ingest_sample_table(header, rows)
                    return
        if rows:
            # Accept list of dicts or list of lists with header
            if isinstance(rows, dict) and "columns" in rows:
                self._ingest_sample_table(list(rows.get("columns") or []), rows.get("rows") or [])
            elif isinstance(rows, list) and rows and isinstance(rows[0], dict):
                header = list(rows[0].keys())
                table = [[r.get(h) for h in header] for r in rows]
                self._ingest_sample_table(header, table)

    def _ingest_sample_table(self, header, data_rows):
        if not header:
            return
        header = [str(h).strip() for h in header]
        self.samples_available = True
        sample_idx = None
        for i, name in enumerate(header):
            if is_sample_name_column(name):
                sample_idx = i
                break
        if sample_idx is None and header:
            sample_idx = 0  # RTrans samples table convention: first column
        sample_ids = []
        for row in data_rows:
            if isinstance(row, dict):
                if sample_idx is not None and sample_idx < len(header):
                    val = row.get(header[sample_idx])
                else:
                    val = row.get(header[0]) if header else None
            else:
                val = row[sample_idx] if sample_idx is not None and sample_idx < len(row) else None
            val = _clean_cell(val)
            if val is not None and str(val) not in sample_ids:
                sample_ids.append(str(val))

        # Sample identifiers: always pseudonymized in share mode.
        if self.enabled:
            col_lower = header[sample_idx].casefold() if sample_idx is not None else "sample"
            self.column_masks[col_lower] = "identifier"
            self._record_observed(
                self.identifier_columns_observed,
                header[sample_idx] if sample_idx is not None else "sample",
            )
            for idx, raw in enumerate(sorted(sample_ids)):
                if not raw:
                    continue
                repl = f"{SAMPLE_PREFIX}{idx + 1:03d}"
                self.sample_map[raw] = repl
                self._register_value_map(raw, repl)
            # Also map any explicit sample column header variants
            for name in SAMPLE_NAME_COLUMNS:
                self.column_masks.setdefault(name.casefold(), "identifier")

        for col_i, col in enumerate(header):
            if sample_idx is not None and col_i == sample_idx:
                continue
            lower = col.casefold()
            mode = None
            if lower in self.sensitive_columns:
                mode = "sensitive"
            elif lower in self.identifier_columns:
                mode = "identifier"
            elif self.auto_identifiers and is_auto_sensitive_column(col, sample_metadata=True):
                if col not in self.auto_sensitive_columns:
                    self.auto_sensitive_columns.append(col)
                if self.enabled:
                    mode = "sensitive"
            if mode is None:
                continue
            self.column_masks[lower] = mode
            values = []
            for row in data_rows:
                if isinstance(row, dict):
                    val = row.get(col)
                else:
                    val = row[col_i] if col_i < len(row) else None
                val = _clean_cell(val)
                if val is not None and str(val) not in values:
                    values.append(str(val))
            if mode == "sensitive":
                for raw in values:
                    self.column_value_maps.setdefault(lower, {})[raw] = self.mask_value
                    self._register_value_map(raw, self.mask_value)
            else:
                for idx, raw in enumerate(sorted(values)):
                    repl = self._make_pseudonym(col, idx + 1)
                    self.column_value_maps.setdefault(lower, {})[raw] = repl
                    self._register_value_map(raw, repl)
            if self.enabled:
                if mode == "sensitive":
                    self._record_observed(self.masked_columns_observed, col)
                else:
                    self._record_observed(self.identifier_columns_observed, col)

    def _register_value_map(self, raw, replacement):
        if raw is None:
            return
        s = str(raw).strip()
        if not s:
            return
        # Only inject into free-text replacement when the token is distinctive
        # enough to avoid corrupting unrelated prose/numbers.
        if len(s) < 3 and s.isdigit():
            return
        self.value_map.setdefault(s, replacement)

    def _make_pseudonym(self, column, number):
        token = _UNSAFE_HEADER_RE.sub("_", str(column or "VALUE").strip().lower()).strip("_")
        token = token.upper() or "VALUE"
        return f"{PSEUDONYM_PREFIX}{token}_{int(number):03d}"

    @staticmethod
    def _record_observed(target, column):
        if column not in target:
            target.append(column)

    # ------------------------------------------------------------------
    # Column classification
    # ------------------------------------------------------------------
    def column_mode(self, column):
        if column is None:
            return None
        lower = str(column).strip().casefold()
        if lower in self.sensitive_columns:
            return "sensitive"
        if lower in self.identifier_columns:
            return "identifier"
        if lower in self.column_masks:
            return self.column_masks[lower]
        if is_sample_name_column(column):
            return "identifier"
        if self.enabled and self.auto_identifiers and is_auto_sensitive_column(column):
            return "sensitive"
        return None

    def _is_known_identifier_value(self, value):
        return isinstance(value, str) and value.strip() in self.value_map

    # ------------------------------------------------------------------
    # Scalar/value redaction
    # ------------------------------------------------------------------
    def redact_column_value(self, value, column):
        """Redact one cell value using explicit column semantics."""
        if value is None or not self.enabled:
            return value
        mode = self.column_mode(column)
        if mode is None:
            return self.redact_free_text_scalar(value)
        lower = str(column).strip().casefold()
        if mode == "sensitive":
            if isinstance(value, str) and not value.strip():
                return value
            self.n_values_redacted += 1
            self._record_observed(self.masked_columns_observed, str(column))
            return self.mask_value
        # identifier
        if isinstance(value, str) and not value.strip():
            return value
        raw = str(value).strip()
        # Idempotence: already-masked/pseudonymized values are never re-mapped.
        if (
            raw == self.mask_value
            or raw.startswith(SAMPLE_PREFIX)
            or raw.startswith(PSEUDONYM_PREFIX)
        ):
            self._record_observed(self.identifier_columns_observed, str(column))
            return raw
        if raw in self.sample_map:
            self.n_values_redacted += 1
            self._record_observed(self.identifier_columns_observed, str(column))
            return self.sample_map[raw]
        cmap = self.column_value_maps.setdefault(lower, {})
        if raw in cmap:
            self.n_values_redacted += 1
            self._record_observed(self.identifier_columns_observed, str(column))
            return cmap[raw]
        counter = self._pseudonym_counters.get(lower, 0) + 1
        self._pseudonym_counters[lower] = counter
        repl = self._make_pseudonym(column, counter)
        cmap[raw] = repl
        self._register_value_map(raw, repl)
        self.n_values_redacted += 1
        self._record_observed(self.identifier_columns_observed, str(column))
        return repl

    def redact_free_text_scalar(self, value):
        if not self.enabled or not isinstance(value, str) or not value:
            return value
        out = value
        for raw in sorted(self.value_map, key=len, reverse=True):
            repl = self.value_map[raw]
            if raw and raw in out:
                out = out.replace(raw, repl)
                self.n_values_redacted += 1
        return out

    def redact_string(self, value, column=None):
        if not self.enabled or not isinstance(value, str) or not value:
            return value
        if column is not None and self.column_mode(column) is not None:
            return self.redact_column_value(value, column)
        return self.redact_free_text_scalar(value)

    # ------------------------------------------------------------------
    # Structured payload redaction
    # ------------------------------------------------------------------
    def redact_table(self, table):
        """Redact RTrans table dict ``{columns: [...], rows: [[...]]}``."""
        if not isinstance(table, dict) or not self.enabled:
            return table
        columns = table.get("columns")
        rows = table.get("rows")
        if not isinstance(columns, list) or not isinstance(rows, list):
            return self.redact_obj(table)
        modes = [self.column_mode(c) for c in columns]
        if not any(modes):
            # still redact free-text values in cells defensively
            table["rows"] = [
                [self.redact_free_text_scalar(v) if isinstance(v, str) else v for v in row]
                for row in rows
            ]
            return table
        new_rows = []
        for row in rows:
            if not isinstance(row, list):
                new_rows.append(self.redact_obj(row))
                continue
            out_row = list(row)
            for i, col in enumerate(columns):
                if i >= len(out_row):
                    continue
                if modes[i] is not None:
                    out_row[i] = self.redact_column_value(out_row[i], col)
                elif isinstance(out_row[i], str):
                    out_row[i] = self.redact_free_text_scalar(out_row[i])
            new_rows.append(out_row)
        table["rows"] = new_rows
        self.n_tables_redacted += 1
        return table

    def redact_row_dict(self, row):
        if not isinstance(row, dict) or not self.enabled:
            return row
        out = {}
        for key, value in row.items():
            mode = self.column_mode(key)
            if mode is not None:
                if isinstance(value, (list, tuple)):
                    out[key] = [self.redact_column_value(v, key) for v in value]
                else:
                    out[key] = self.redact_column_value(value, key)
            else:
                out[key] = self.redact_obj(value)
        return out

    def redact_obj(self, obj, column=None):
        """Recursively redact nested JSON-ish payloads (mutates a copy)."""
        if not self.enabled:
            return obj
        if isinstance(obj, str):
            return self.redact_string(obj, column=column)
        if obj is None or isinstance(obj, (bool, int, float)):
            return obj
        if isinstance(obj, dict):
            # Special RTrans samples_metadata structure: columns + rows keyed by sample id
            if (
                isinstance(obj.get("columns"), list)
                and isinstance(obj.get("rows"), dict)
                and "columns" in obj
            ):
                columns = obj.get("columns") or []
                rows = obj.get("rows") or {}
                new_rows = {}
                for sample_key, vals in rows.items():
                    new_key = self.redact_string(str(sample_key))
                    if isinstance(vals, dict):
                        new_vals = {}
                        for col in columns:
                            if col in vals:
                                new_vals[col] = self.redact_column_value(vals[col], col)
                        for k, v in vals.items():
                            if k not in new_vals:
                                new_vals[k] = self.redact_obj(v, column=k)
                        new_rows[new_key] = new_vals
                    else:
                        new_rows[new_key] = self.redact_obj(vals)
                obj = dict(obj)
                obj["rows"] = new_rows
                return obj
            # Table-like dicts: columns + rows list of lists
            if (
                isinstance(obj.get("columns"), list)
                and isinstance(obj.get("rows"), list)
                and obj.get("rows")
                and isinstance(obj["rows"][0], list)
            ):
                return self.redact_table(obj)
            out = {}
            for key, value in obj.items():
                new_key_raw = str(key)
                if self._is_known_identifier_value(new_key_raw):
                    new_key = self.value_map[new_key_raw.strip()]
                    self.n_values_redacted += 1
                else:
                    new_key = new_key_raw
                mode = self.column_mode(key)
                if mode is not None:
                    if isinstance(value, list):
                        out[new_key] = [self.redact_column_value(v, key) for v in value]
                    elif isinstance(value, dict):
                        out[new_key] = {
                            k: self.redact_column_value(v, key) for k, v in value.items()
                        }
                    else:
                        out[new_key] = self.redact_column_value(value, key)
                else:
                    out[new_key] = self.redact_obj(value, column=new_key_raw)
            return out
        if isinstance(obj, (list, tuple)):
            return [self.redact_obj(v, column=column) for v in obj]
        return self.redact_free_text_scalar(str(obj))

    # ------------------------------------------------------------------
    # HTML redaction
    # ------------------------------------------------------------------
    def redact_html(self, html_text):
        if not self.enabled or not isinstance(html_text, str):
            return html_text
        text = _redact_html_tables(html_text, self)
        text = _replace_values_in_html(text, self)
        return text

    # ------------------------------------------------------------------
    # Metadata
    # ------------------------------------------------------------------
    def metadata(self):
        warnings = list(self.warnings)
        contains_sensitive = bool(
            self.sensitive_columns
            or self.identifier_columns
            or self.auto_sensitive_columns
            or self.samples_available
            or self.sample_map
        )
        if not self.enabled and contains_sensitive:
            cols = sorted(
                set(self.auto_sensitive_columns)
                | set(self.policy["sensitive_columns"])
                | set(self.policy["identifier_columns"])
            )
            warnings.append(
                "potentially sensitive sample metadata/identifiers detected"
                + (f" ({', '.join(cols[:20])})" if cols else "")
                + "; report is unredacted (local mode). Enable "
                "reporting.redaction.mode=share or pass --redact/--share for "
                "shareable copies."
            )
        status = "redacted" if self.enabled else "disabled"
        return {
            "status": status,
            "redaction_status": "applied" if self.enabled else "disabled",
            "enabled": bool(self.enabled),
            "mode": self.mode,
            "mask_value": self.mask_value,
            "auto_identifiers": bool(self.auto_identifiers),
            "configured_sensitive_columns": list(self.policy["sensitive_columns"]),
            "configured_identifier_columns": list(self.policy["identifier_columns"]),
            "auto_sensitive_columns": list(self.auto_sensitive_columns),
            "masked_columns": list(self.masked_columns_observed),
            "identifier_columns": list(self.identifier_columns_observed),
            "n_values_redacted": int(self.n_values_redacted),
            "n_tables_redacted": int(self.n_tables_redacted),
            "sample_ids_redacted": len(self.sample_map),
            "contains_sensitive_metadata": bool(contains_sensitive or self.sample_map),
            "pseudonym_prefix": SAMPLE_PREFIX if self.sample_map else PSEUDONYM_PREFIX,
            "warnings": warnings,
            "limitations": [
                "Redaction applies only to generated report copies; raw machine-readable "
                "results remain unmodified locally.",
                "Redaction is not access control: anyone with access to local results, "
                "raw plots or source data can still see original metadata.",
                "Raster plots/images (PNG/PDF/base64) are not pixel-redacted; sample labels "
                "in existing raster figures should be regenerated or reviewed before sharing.",
            ],
        }


def _clean_cell(value):
    if value is None:
        return None
    s = str(value).strip()
    if s == "" or s.upper() in ("NA", "NAN", "NULL", "NONE"):
        return None
    return s


def _extract_samples_path(config):
    if not isinstance(config, dict):
        return None
    if config.get("samples"):
        return config.get("samples")
    rep = config.get("reporting")
    if isinstance(rep, dict) and rep.get("samples"):
        return rep.get("samples")
    return None


# ---------------------------------------------------------------------------
# HTML helpers (stdlib regex-based; reports are trusted generated HTML)
# ---------------------------------------------------------------------------
_TABLE_RE = re.compile(r"<table\b[^>]*>.*?</table>", re.IGNORECASE | re.DOTALL)
_TR_RE = re.compile(r"<tr\b[^>]*>.*?</tr>", re.IGNORECASE | re.DOTALL)
_TH_RE = re.compile(r"<th\b[^>]*>(.*?)</th>", re.IGNORECASE | re.DOTALL)
_TD_RE = re.compile(r"<td\b([^>]*)>(.*?)</td>", re.IGNORECASE | re.DOTALL)
_TAG_RE = re.compile(r"<[^>]+>")
_PROTECTED_HTML_RE = re.compile(
    r'(<script\b[^>]*(?:data-encoding="gzip\+base64"|type="application/octet-stream")'
    r"[^>]*>.*?</script>)"
    r"|(data:image/[^;\"'\s]+;base64,[A-Za-z0-9+/=\s]+)",
    re.IGNORECASE | re.DOTALL,
)


def _strip_tags(fragment):
    return _html.unescape(_TAG_RE.sub("", fragment or "")).strip()


def _redact_html_tables(html_text, ctx):
    def process_table(match):
        table_html = match.group(0)
        header_cells = [_strip_tags(x) for x in _TH_RE.findall(table_html)]
        if not header_cells:
            return table_html
        modes = [ctx.column_mode(h) for h in header_cells]
        if not any(modes):
            return table_html
        touched = False

        def process_row(tr_match):
            nonlocal touched
            row_html = tr_match.group(0)
            if _TH_RE.search(row_html):
                return row_html
            cells = list(_TD_RE.finditer(row_html))
            if not cells:
                return row_html
            parts = []
            last = 0
            for idx, cell in enumerate(cells):
                parts.append(row_html[last : cell.start()])
                attrs, inner = cell.group(1), cell.group(2)
                mode = modes[idx] if idx < len(modes) else None
                if mode is not None:
                    raw = _strip_tags(inner)
                    if mode == "sensitive":
                        if raw != "" and raw.upper() != "NA":
                            repl = ctx.mask_value
                        else:
                            repl = inner
                        touched = True
                    else:
                        repl = ctx.redact_column_value(raw, header_cells[idx])
                        touched = True
                    parts.append(f"<td{attrs}>{_html.escape(str(repl), quote=True)}</td>")
                else:
                    parts.append(cell.group(0))
                last = cell.end()
            parts.append(row_html[last:])
            return "".join(parts)

        new_table = _TR_RE.sub(process_row, table_html)
        if touched:
            ctx.n_tables_redacted += 1
        return new_table

    return _TABLE_RE.sub(process_table, html_text)


def _replace_values_in_html(html_text, ctx):
    if not ctx.value_map:
        return html_text
    replacements = []
    for raw in sorted(ctx.value_map, key=len, reverse=True):
        repl = ctx.value_map[raw]
        if not raw or raw == repl:
            continue
        variants = {
            raw,
            _html.escape(raw, quote=True),
            _html.escape(raw, quote=False),
            _url_quote(raw, safe=""),
            _url_quote(raw, safe="/:,"),
            raw.replace(" ", "+"),
        }
        extra = []
        for v in list(variants):
            if " " in v:
                extra.append(v.replace(" ", "%20"))
        variants.update(extra)
        for variant in sorted(variants, key=len, reverse=True):
            if variant and variant != repl:
                replacements.append((variant, repl))

    def apply(segment):
        out = segment
        for variant, repl in replacements:
            if variant in out:
                out = out.replace(variant, repl)
        return out

    # Never rewrite compressed/base64 embedded payloads or image data URLs;
    # payloads are redacted before serialization and base64 bytes are opaque.
    parts = []
    last = 0
    for m in _PROTECTED_HTML_RE.finditer(html_text):
        parts.append(apply(html_text[last : m.start()]))
        parts.append(m.group(0))
        last = m.end()
    parts.append(apply(html_text[last:]))
    return "".join(parts)


# ---------------------------------------------------------------------------
# Convenience helpers for report generators
# ---------------------------------------------------------------------------
def redact_payload(payload, ctx=None):
    if ctx is None or not ctx.enabled:
        return payload
    return ctx.redact_obj(payload)


def redact_columns(headers, rows, ctx):
    """Redact list-of-lists rows given header list; returns redacted copy."""
    if ctx is None or not ctx.enabled:
        return rows
    out = []
    for row in rows:
        new_row = []
        for i, val in enumerate(row):
            col = headers[i] if i < len(headers) else None
            if col is not None and ctx.column_mode(col) is not None:
                new_row.append(ctx.redact_column_value(val, col))
            elif isinstance(val, str):
                new_row.append(ctx.redact_free_text_scalar(val))
            else:
                new_row.append(val)
        out.append(new_row)
    ctx.n_tables_redacted += 1
    return out


def redact_dict_rows(headers, rows, ctx):
    """Redact list-of-dict rows given header list; returns redacted copy."""
    if ctx is None or not ctx.enabled:
        return rows
    out = []
    for row in rows:
        if not isinstance(row, dict):
            out.append(row)
            continue
        new_row = {}
        for col in headers:
            if col in row:
                mode = ctx.column_mode(col)
                if mode is not None:
                    new_row[col] = ctx.redact_column_value(row.get(col), col)
                else:
                    new_row[col] = ctx.redact_obj(row.get(col))
            else:
                new_row[col] = row.get(col)
        for k, v in row.items():
            if k not in new_row:
                mode = ctx.column_mode(k)
                if mode is not None:
                    new_row[k] = ctx.redact_column_value(v, k)
                else:
                    new_row[k] = ctx.redact_obj(v)
        out.append(new_row)
    ctx.n_tables_redacted += 1
    return out


def redact_json_text(text, ctx):
    if ctx is None or not ctx.enabled:
        return text
    if ctx.value_map:
        return _replace_values_in_html(text, ctx)
    return text


def gzip_b64_redaction_check(blob, ctx):
    """Utility for tests: decode a gzip+base64 chunk and redact if needed."""
    if ctx is None or not ctx.enabled or not blob:
        return blob
    try:
        raw = gzip.decompress(base64.b64decode(blob))
        payload = json.loads(raw.decode("utf-8"))
    except Exception:
        return blob
    redacted = ctx.redact_obj(payload)
    data = json.dumps(redacted, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return base64.b64encode(gzip.compress(data, compresslevel=6)).decode("ascii")


# ---------------------------------------------------------------------------
# CLI: apply redaction to already-rendered report files (e.g. Quarto HTML)
# ---------------------------------------------------------------------------
def _decode_payload_arg(value):
    if not value:
        return None
    try:
        data = json.loads(base64.b64decode(value.encode("ascii")).decode("utf-8"))
    except Exception as exc:
        raise ValueError(f"cannot decode --redaction-b64: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError("--redaction-b64 must decode to a JSON object")
    return data


def _atomic_write_text(path, text):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f"{p.name}.tmp.{os.getpid()}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp, p)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return p


def apply_to_file(path, ctx):
    p = Path(path)
    if ctx is None or not ctx.enabled or not p.exists():
        return False
    suffix = p.suffix.lower()
    raw = p.read_text(encoding="utf-8")
    if suffix in (".html", ".htm"):
        new = ctx.redact_html(raw)
    elif suffix == ".json":
        try:
            obj = json.loads(raw)
            new = json.dumps(ctx.redact_obj(obj), ensure_ascii=False, indent=2) + "\n"
        except Exception:
            new = redact_json_text(raw, ctx)
    else:
        new = ctx.redact_free_text_scalar(raw)
    if new != raw:
        _atomic_write_text(p, new)
    return True


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="command", required=True)
    p_apply = sub.add_parser("apply", help="Apply redaction to an already-rendered report file")
    p_apply.add_argument("--input", required=True, help="Report file to redact in place")
    p_apply.add_argument("--root", default=".", help="Project root")
    p_apply.add_argument(
        "--redaction-b64", default=None, help="Base64 JSON redaction config wrapper"
    )
    p_apply.add_argument("--config", default=None, help="Config YAML (optional)")
    p_apply.add_argument("--redact", action="store_true", help="Force redaction mode")
    p_apply.add_argument("--share", action="store_true", help="Force share redaction mode")
    args = ap.parse_args(argv)
    if args.command == "apply":
        wrapper = None
        if args.redaction_b64:
            wrapper = _decode_payload_arg(args.redaction_b64)
            cfg = wrapper
        elif args.config:
            import yaml

            cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8")) or {}
        else:
            cfg = {}
        ctx = RedactionContext.from_config(
            Path(args.root).resolve(),
            cfg,
            share=bool(args.share),
            redact=bool(args.redact),
        )
        if ctx.enabled:
            apply_to_file(args.input, ctx)
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
