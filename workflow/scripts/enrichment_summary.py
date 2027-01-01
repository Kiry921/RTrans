#!/usr/bin/env python3
"""Multiple named custom GO/gene-set enrichment profiles and cross-model summaries (#85).

This opt-in step consumes normalized TERM2GENE/TERM2NAME caches written by
``annotation_resources`` (``sets/<id>.tsv.gz``, also read by the R helper
``load_gene_set_collection()``) and active ``modern_de.manifest.json`` files.
No raw GMT/GO annotation format is parsed here and result directories are never
scanned.

For every configured named collection/set and selected model it computes an
explicit over-representation summary and an expression profile:

* one-sided hypergeometric ORA p-values with per-model x per-set BH FDR;
* direction counts/consistency and overlap fractions (never NA-to-zero);
* p-value weighted mean log2FC profile values (documented formula);
* deterministic ``sorted`` or ``clustered`` (Jaccard membership) term order;
* explicit empty/unmatched/unavailable/skipped statuses.

All per-set profile artifacts live under ``results/enrichment_summary/`` with a
predictable ``profiles/<model_slug>/<set_id>/`` layout and are linked from
``profile_index.tsv`` and the manifest.  Cross-model TSV tables and an optional
Excel workbook are assembled from the same per-model records; models/methods
are always carried as columns and descriptive two-sample models are reported
as explicitly skipped (no p-values are fabricated).
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from de_excel_lib.configuration import (  # noqa: E402
    declared_file_problem,
    declared_files,
    extract_direction,
    validate_modern_manifest,
)
from de_excel_lib.helpers import clean_output_dir, read_json_file, write_json_atomic  # noqa: E402
from de_excel_lib.workbook import (  # noqa: E402
    _add_p_scale,
    _make_formats,
    _new_workbook,
    _write_table,
)
from de_method_registry import (  # noqa: E402
    descriptive_keys as _descriptive_keys,
    method_by_file as _method_by_file,
    method_specs as _method_specs,
)
from rtrans_core.io import atomic_write_text  # noqa: E402
from rtrans_core.text import first_scalar_string  # noqa: E402

SCHEMA_VERSION = 1
STEP_ID = "enrichment_summary"
OUTPUT_DIRNAME = "enrichment_summary"
MANIFEST_FILENAME = "enrichment_summary.manifest.json"
WORKBOOK_FILENAME = "enrichment_summary.xlsx"
PROFILES_DIRNAME = "profiles"

SET_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")

DEFAULT_OPTIONS: dict[str, Any] = {
    "padj_threshold": 0.05,
    "lfc_threshold": 1.0,
    "min_ora_genes": 150,
    "ora_top_n": 300,
    "min_set_size": 5,
    "max_set_size": 500,
    "top_terms": 20,
    "excel": True,
}
DEFAULT_PROFILE_OPTIONS: dict[str, Any] = {
    "ordering": "sorted",
    "pvalue_weighting": "neg_log10_padj",
    "pvalue_floor": 1e-300,
    "cluster_jaccard_threshold": 0.25,
}
TOP_ALLOWED_KEYS = {
    "sets", "padj_threshold", "lfc_threshold", "min_ora_genes", "ora_top_n",
    "min_set_size", "max_set_size", "top_terms", "profile", "excel",
}
SET_ALLOWED_KEYS = {
    "id", "label", "models", "min_set_size", "max_set_size", "top_terms", "profile",
}
PROFILE_ALLOWED_KEYS = {
    "ordering", "pvalue_weighting", "pvalue_floor", "cluster_jaccard_threshold",
}
ORDERINGS = ("sorted", "clustered")
PVALUE_WEIGHTINGS = ("neg_log10_padj", "none")

SUMMARY_TSV_COLUMNS = [
    "collection_id", "collection_label", "collection_source", "collection_file",
    "collection_sha256", "source_sha256", "id_mapping_id", "id_mapping_status",
    "id_mapping_sha256", "set_order", "model", "slug", "model_class", "method",
    "method_key", "de_table", "direction_effect", "term_id", "term_name",
    "namespace", "n_genes_in_set", "n_genes_weighted", "overlap",
    "overlap_fraction", "de_up", "de_down", "direction",
    "direction_consistency", "direction_conflict", "pvalue", "padj",
    "pvalue_up", "padj_up", "pvalue_down", "padj_down", "weighted_logfc",
    "pvalue_weighting", "profile_ordering", "cluster_id", "cluster_n_terms",
    "profile_rank", "top_rank", "status", "reason",
]
PROFILE_TSV_COLUMNS = SUMMARY_TSV_COLUMNS + ["pvalue_floor", "de_gene_selection"]
ENRICHMENT_TSV_COLUMNS = [
    "collection_id", "collection_label", "collection_source", "collection_file",
    "collection_sha256", "source_sha256", "id_mapping_id", "id_mapping_status",
    "id_mapping_sha256", "model", "slug", "model_class", "method", "method_key",
    "ID", "Description", "term_id", "term_name", "namespace", "GeneRatio",
    "BgRatio", "pvalue", "p.adjust", "qvalue", "geneID", "Count", "direction",
    "direction_consistency", "direction_conflict", "overlap_fraction",
    "weighted_logfc", "profile_rank", "top_rank", "status", "reason",
]
PROFILE_GENE_COLUMNS = [
    "collection_id", "model", "slug", "term_id", "term_name", "namespace",
    "profile_rank", "top_rank", "gene_id", "log2FC", "padj", "pvalue_weight",
    "direction", "is_selected_de",
]
SET_STATUS_COLUMNS = [
    "set_order", "collection_id", "collection_label", "collection_source",
    "collection_file", "collection_sha256", "source_sha256", "id_mapping_id",
    "id_mapping_status", "id_mapping_sha256", "collection_status",
    "collection_reason", "model", "slug", "model_class", "method", "method_key",
    "de_table", "selected_for_set", "model_status", "status", "reason",
    "n_terms_total", "n_terms_kept", "n_terms_below_min", "n_terms_above_max",
    "n_terms_unmatched", "n_terms_no_selected_de", "n_collection_genes",
    "n_genes_in_universe", "n_genes_unmatched", "n_universe_genes",
    "n_de_selected", "pvalue_weighting", "profile_ordering",
    "cluster_jaccard_threshold", "pvalue_floor", "top_terms",
]
PROVENANCE_COLUMNS = [
    "set_order", "collection_id", "collection_label", "collection_kind",
    "collection_source", "collection_file", "collection_sha256",
    "recorded_collection_sha256", "collection_hash_status", "source_sha256",
    "source_url", "release", "source_manifest", "annotation_manifest_status",
    "manifest_collection_status", "n_terms_manifest", "n_genes_manifest",
    "n_pairs_manifest", "id_mapping_id", "id_mapping_status", "id_mapping_file",
    "id_mapping_sha256", "mapping_fraction", "n_source_genes",
    "n_mapped_source_genes", "n_unmapped_source_genes", "id_space",
    "id_space_status", "id_space_evidence", "provenance_status", "notes",
]
PROFILE_INDEX_COLUMNS = [
    "set_order", "collection_id", "collection_label", "model", "slug",
    "model_class", "method", "method_key", "status", "reason", "profile_file",
    "enrichment_file", "profile_genes_file", "profile_sha256",
    "enrichment_sha256", "profile_genes_sha256", "n_terms_total",
    "n_terms_kept", "pvalue_weighting", "profile_ordering", "top_terms",
]
DIRECTION_SUMMARY_COLUMNS = [
    "set_order", "collection_id", "collection_label", "model", "slug",
    "model_class", "method", "method_key", "status", "reason", "n_terms_kept",
    "n_terms_with_overlap", "n_up_terms", "n_down_terms", "n_mixed_terms",
    "n_no_direction_terms", "n_direction_conflicts", "direction_consistency_mean",
    "direction_consistency_median", "overlap_fraction_mean", "weighted_logfc_mean",
    "top_up_term", "top_down_term", "n_de_selected", "n_universe_genes",
]
TOP_TERMS_COLUMNS = ["top_rank"] + SUMMARY_TSV_COLUMNS
CROSS_MODEL_COLUMNS = [
    "collection_id", "collection_label", "collection_file", "collection_sha256",
    "source_sha256", "id_mapping_id", "id_mapping_status", "id_mapping_sha256",
    "term_id", "term_name", "namespace", "n_models", "models", "model_classes",
    "methods", "method_keys", "directions", "direction_up_models",
    "direction_down_models", "direction_mixed_models", "direction_na_models",
    "direction_consensus", "direction_conflict", "consistent", "n_models_with_overlap",
    "min_padj", "mean_weighted_logfc", "top_rank_min", "status", "reason",
]


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------
def _s(value: Any) -> str | None:
    if value is None:
        return None
    text = first_scalar_string(value, first_item_only=True)
    if text is None:
        return None
    text = str(text).strip()
    return text or None


def _scalar(value: Any) -> str | None:
    if value is None:
        return None
    if isinstance(value, (list, tuple)) and value:
        value = value[0]
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, tuple):
        return list(value)
    if isinstance(value, dict):
        return list(value.values())
    return [value]


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _is_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _int_error(value: Any, label: str, errors: list[str], *, minimum: int = 1) -> int | None:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        errors.append(f"{label} must be an integer >= {minimum}")
        return None
    return int(value)


def _float_error(
    value: Any,
    label: str,
    errors: list[str],
    *,
    minimum: float | None = None,
    maximum: float | None = None,
    exclusive_minimum: float | None = None,
    minimum_inclusive: bool = True,
) -> float | None:
    if not _is_number(value):
        errors.append(f"{label} must be a finite number")
        return None
    val = float(value)
    if minimum is not None:
        if minimum_inclusive and val < minimum:
            errors.append(f"{label} must be >= {minimum}")
            return None
        if not minimum_inclusive and val <= minimum:
            errors.append(f"{label} must be > {minimum}")
            return None
    if exclusive_minimum is not None and val <= exclusive_minimum:
        errors.append(f"{label} must be > {exclusive_minimum}")
        return None
    if maximum is not None and val > maximum:
        errors.append(f"{label} must be <= {maximum}")
        return None
    return val


# ---------------------------------------------------------------------------
# Config normalization / validation
# ---------------------------------------------------------------------------
def _model_lookup(models: Any):
    """Return (slug_order, name_to_slug, slug_set) from configured models."""
    order: list[str] = []
    names: dict[str, str] = {}
    slugs: set[str] = set()
    for entry in _as_list(models):
        if isinstance(entry, str):
            name = slug = entry.strip()
        else:
            if not isinstance(entry, dict):
                continue
            name = _s(entry.get("name")) or _s(entry.get("slug")) or ""
            slug = _s(entry.get("slug")) or name
        if not slug:
            continue
        if slug not in slugs:
            slugs.add(slug)
            order.append(slug)
        if name:
            names[name] = slug
        names[slug] = slug
    return order, names, slugs


def _normalize_profile_options(
    raw: Any,
    base: dict[str, Any],
    label: str,
    errors: list[str],
) -> dict[str, Any]:
    out = dict(base)
    if raw is None:
        return out
    if not isinstance(raw, dict):
        errors.append(f"`{label}` must be a mapping")
        return out
    for key in sorted(set(raw) - PROFILE_ALLOWED_KEYS):
        errors.append(f"unknown `{label}` configuration key: {key!r}")
    if "ordering" in raw:
        val = raw.get("ordering")
        if not isinstance(val, str) or val not in ORDERINGS:
            errors.append(f"`{label}.ordering` must be one of {list(ORDERINGS)}")
        else:
            out["ordering"] = val
    if "pvalue_weighting" in raw:
        val = raw.get("pvalue_weighting")
        if not isinstance(val, str) or val not in PVALUE_WEIGHTINGS:
            errors.append(
                f"`{label}.pvalue_weighting` must be one of {list(PVALUE_WEIGHTINGS)}"
            )
        else:
            out["pvalue_weighting"] = val
    if "pvalue_floor" in raw:
        val = _float_error(
            raw.get("pvalue_floor"),
            f"`{label}.pvalue_floor`",
            errors,
            exclusive_minimum=0.0,
            maximum=1.0,
        )
        if val is not None:
            out["pvalue_floor"] = val
    if "cluster_jaccard_threshold" in raw:
        val = _float_error(
            raw.get("cluster_jaccard_threshold"),
            f"`{label}.cluster_jaccard_threshold`",
            errors,
            minimum=0.0,
            maximum=1.0,
        )
        if val is not None:
            out["cluster_jaccard_threshold"] = val
    return out


def normalize_options(
    raw: Any,
    *,
    models: Any = None,
    known_collection_ids: set[str] | None = None,
    custom_collection_ids: set[str] | None = None,
) -> tuple[dict[str, Any] | None, list[str]]:
    """Validate and normalize the ``enrichment_summary`` config block.

    Returns ``(normalized, errors)``; normalized is ``None`` when the raw block
    is absent or not a mapping.  All value errors are accumulated explicitly.
    """
    errors: list[str] = []
    if raw is None:
        return None, ["`enrichment_summary` configuration block is required"]
    if not isinstance(raw, dict):
        return None, ["`enrichment_summary` must be a mapping"]
    for key in sorted(set(raw) - TOP_ALLOWED_KEYS):
        errors.append(f"unknown `enrichment_summary` configuration key: {key!r}")

    out: dict[str, Any] = dict(DEFAULT_OPTIONS)
    if "padj_threshold" in raw:
        val = _float_error(
            raw.get("padj_threshold"),
            "`enrichment_summary.padj_threshold`",
            errors,
            exclusive_minimum=0.0,
            maximum=1.0,
        )
        if val is not None:
            out["padj_threshold"] = val
    if "lfc_threshold" in raw:
        val = _float_error(
            raw.get("lfc_threshold"),
            "`enrichment_summary.lfc_threshold`",
            errors,
            minimum=0.0,
        )
        if val is not None:
            out["lfc_threshold"] = val
    for key in ("min_ora_genes", "ora_top_n", "min_set_size", "max_set_size", "top_terms"):
        if key in raw:
            val = _int_error(
                raw.get(key), f"`enrichment_summary.{key}`", errors, minimum=1
            )
            if val is not None:
                out[key] = val
    if out["min_set_size"] > out["max_set_size"]:
        errors.append(
            "`enrichment_summary.min_set_size` must be <= `enrichment_summary.max_set_size`"
        )
    if "excel" in raw:
        if not isinstance(raw.get("excel"), bool):
            errors.append("`enrichment_summary.excel` must be a boolean")
        else:
            out["excel"] = raw["excel"]
    out["profile"] = _normalize_profile_options(
        raw.get("profile"), DEFAULT_PROFILE_OPTIONS, "enrichment_summary.profile", errors
    )


    raw_sets = raw.get("sets")
    normalized_sets: list[dict[str, Any]] = []
    if raw_sets is None:
        errors.append("`enrichment_summary.sets` is required and must be a non-empty list")
        raw_sets = []
    elif not isinstance(raw_sets, list):
        errors.append("`enrichment_summary.sets` must be a non-empty list")
        raw_sets = []
    elif not raw_sets:
        errors.append("`enrichment_summary.sets` must be a non-empty list")

    slug_order, name_to_slug, known_slugs = _model_lookup(models)
    seen_ids: set[str] = set()
    for idx, raw_entry in enumerate(raw_sets):
        label = f"enrichment_summary.sets[{idx}]"
        if isinstance(raw_entry, str):
            entry: dict[str, Any] = {"id": raw_entry}
        elif isinstance(raw_entry, dict):
            entry = dict(raw_entry)
        else:
            errors.append(f"`{label}` must be a collection id string or a mapping")
            continue
        for key in sorted(set(entry) - SET_ALLOWED_KEYS):
            errors.append(f"unknown `{label}` configuration key: {key!r}")
        sid = entry.get("id")
        if not isinstance(sid, str) or not sid.strip():
            errors.append(f"`{label}.id` must be a non-empty string")
            continue
        sid = sid.strip()
        if not SET_ID_RE.match(sid):
            errors.append(
                f"`{label}.id` must be a safe identifier (letters, digits, _.-); got {sid!r}"
            )
        if sid in seen_ids:
            errors.append(f"`{label}.id`: duplicate set/collection id {sid!r}")
        seen_ids.add(sid)
        if known_collection_ids is not None and sid not in known_collection_ids:
            errors.append(
                f"`{label}.id`: unknown collection id {sid!r} "
                "(expected a built-in organism collection or a declared custom_gene_sets id)"
            )
        set_label = entry.get("label")
        if set_label is None:
            set_label = sid
        elif not isinstance(set_label, str) or not set_label.strip():
            errors.append(f"`{label}.label` must be a non-empty string or null")
            set_label = sid
        else:
            set_label = set_label.strip()

        min_size = out["min_set_size"]
        max_size = out["max_set_size"]
        top_terms = out["top_terms"]
        if "min_set_size" in entry:
            val = _int_error(
                entry.get("min_set_size"), f"`{label}.min_set_size`", errors, minimum=1
            )
            if val is not None:
                min_size = val
        if "max_set_size" in entry:
            val = _int_error(
                entry.get("max_set_size"), f"`{label}.max_set_size`", errors, minimum=1
            )
            if val is not None:
                max_size = val
        if min_size > max_size:
            errors.append(
                f"`{label}`: min_set_size ({min_size}) must be <= max_set_size ({max_size})"
            )
        if "top_terms" in entry:
            val = _int_error(entry.get("top_terms"), f"`{label}.top_terms`", errors, minimum=1)
            if val is not None:
                top_terms = val
        profile = _normalize_profile_options(
            entry.get("profile"), out["profile"], f"{label}.profile", errors
        )

        models_raw = entry.get("models")
        selector = "all"
        effective_models: list[str] | None = list(slug_order) if slug_order else None
        if models_raw is not None:
            selector = "subset"
            if not isinstance(models_raw, list):
                errors.append(
                    f"`{label}.models` must be a non-empty list of model names/slugs"
                )
                effective_models = []
            elif not models_raw:
                errors.append(
                    f"`{label}.models` must be a non-empty list of model names/slugs"
                )
                effective_models = []
            else:
                selected: set[str] = set()
                for token in models_raw:
                    if not isinstance(token, str) or not token.strip():
                        errors.append(f"`{label}.models` entries must be non-empty strings")
                        continue
                    tok = token.strip()
                    if name_to_slug:
                        mapped = name_to_slug.get(tok)
                        if mapped is None:
                            errors.append(
                                f"`{label}.models`: unknown model {tok!r} "
                                "(expected a configured model name or slug)"
                            )
                            continue
                        selected.add(mapped)
                    else:
                        selected.add(tok)
                if slug_order:
                    effective_models = [slug for slug in slug_order if slug in selected]
                else:
                    effective_models = sorted(selected)
                if not effective_models and not errors:
                    errors.append(
                        f"`{label}.models` must select at least one configured model"
                    )
                if known_slugs and any(m not in known_slugs for m in effective_models or []):
                    # Defensive: mappings already check known_slugs above.
                    errors.append(f"`{label}.models` references unknown model(s)")

        normalized_sets.append(
            {
                "order": idx + 1,
                "id": sid,
                "label": set_label,
                "models": effective_models,
                "models_selector": selector,
                "min_set_size": min_size,
                "max_set_size": max_size,
                "top_terms": top_terms,
                "profile": profile,
                "collection_kind": (
                    "custom"
                    if custom_collection_ids is not None and sid in custom_collection_ids
                    else "built-in"
                ),
            }
        )
    out["sets"] = normalized_sets
    return out, errors


def normalize_enrichment_summary_options(
    raw: Any,
    *,
    models: Any = None,
    known_collection_ids: set[str] | None = None,
    custom_collection_ids: set[str] | None = None,
) -> dict[str, Any]:
    normalized, errors = normalize_options(
        raw,
        models=models,
        known_collection_ids=known_collection_ids,
        custom_collection_ids=custom_collection_ids,
    )
    if errors:
        raise ValueError("invalid `enrichment_summary` configuration: " + "; ".join(errors))
    assert normalized is not None
    return normalized


# ---------------------------------------------------------------------------
# Deterministic statistical / ordering helpers
# ---------------------------------------------------------------------------
def _clean_float(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, bool):
        return None
    if isinstance(value, str):
        s = value.strip().strip('"')
        if not s or s.upper() in ("NA", "NAN", "NULL", "N/A", "NONE"):
            return None
        try:
            val = float(s)
        except ValueError:
            return None
    elif isinstance(value, (int, float)):
        val = float(value)
    else:
        return None
    return val if math.isfinite(val) else None


def hypergeom_sf(k: int, N: int, K: int, n: int) -> float | None:
    """One-sided hypergeometric survival P(X >= k) without external deps.

    Uses the exact integer combinatorics of the standard ORA null
    (N universe genes, K term genes in universe, n selected genes, k overlap).
    Returns None for an invalid parameter set instead of substituting zero.
    """
    if any(isinstance(v, bool) or not isinstance(v, int) for v in (k, N, K, n)):
        return None
    if N <= 0 or K <= 0 or n <= 0 or k < 0:
        return None
    if k > K or k > n or K > N or n > N:
        return None
    upper = min(K, n)
    lower = max(k, 1)
    denom = math.comb(N, n)
    if denom == 0:
        return None
    num = 0
    for i in range(lower, upper + 1):
        if n - i < 0 or n - i > N - K:
            continue
        num += math.comb(K, i) * math.comb(N - K, n - i)
    val = num / denom
    return max(0.0, min(1.0, float(val)))


def bh_adjust(pvalues: list[float | None]) -> list[float | None]:
    """Benjamini-Hochberg adjustment over finite p-values, preserving None/NA."""
    indexed = [
        (idx, float(p))
        for idx, p in enumerate(pvalues)
        if p is not None and math.isfinite(float(p))
    ]
    out: list[float | None] = [None] * len(pvalues)
    m = len(indexed)
    if not m:
        return out
    ranked = sorted(indexed, key=lambda item: (item[1], item[0]))
    prev = 1.0
    for rank_pos in range(m, 0, -1):
        idx, p = ranked[rank_pos - 1]
        val = min(prev, p * m / rank_pos)
        val = max(0.0, min(1.0, val))
        out[idx] = val
        prev = val
    return out


def pvalue_weight(padj: float | None, mode: str, floor: float) -> float | None:
    """P-value weight used in p-value weighted expression profiles."""
    if mode == "none":
        return 1.0
    if padj is None or not math.isfinite(padj):
        return None
    clamped = min(1.0, max(float(floor), float(padj)))
    return -math.log10(clamped)


def weighted_logfc(
    genes: list[str],
    gene_rows: dict[str, dict[str, float | None]],
    mode: str,
    floor: float,
) -> tuple[float | None, int]:
    """Return (weighted mean log2FC, number of genes with finite contribution)."""
    num = 0.0
    den = 0.0
    n_used = 0
    for gid in genes:
        rec = gene_rows.get(gid)
        if not rec:
            continue
        lfc = rec.get("log2FC")
        if lfc is None or not math.isfinite(lfc):
            continue
        w = pvalue_weight(rec.get("padj"), mode, floor)
        if w is None or not math.isfinite(w) or w <= 0:
            continue
        num += w * lfc
        den += w
        n_used += 1
    if den <= 0 or n_used == 0:
        return None, 0
    return num / den, n_used


def gene_direction(log2fc: float | None) -> str:
    if log2fc is None or not math.isfinite(log2fc):
        return "NA"
    if log2fc > 0:
        return "Up"
    if log2fc < 0:
        return "Down"
    return "None"


def term_direction(up: int, down: int) -> tuple[str, float | None, bool]:
    total = up + down
    if total <= 0:
        return "NA", None, False
    consistency = (up - down) / total
    conflict = bool(up > 0 and down > 0)
    if conflict:
        return "Mixed", consistency, True
    if up > 0:
        return "Up", consistency, False
    return "Down", consistency, False


def _term_sort_key(row: dict[str, Any]) -> tuple[Any, ...]:
    padj = row.get("padj")
    pval = row.get("pvalue")
    return (
        1 if padj is None else 0,
        padj if padj is not None else float("inf"),
        1 if pval is None else 0,
        pval if pval is not None else float("inf"),
        str(row.get("term_id") or ""),
    )


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def order_profile_rows(
    rows: list[dict[str, Any]],
    *,
    ordering: str,
    jaccard_threshold: float,
) -> list[dict[str, Any]]:
    """Assign top_rank and deterministic sorted/clustered profile ordering."""
    if not rows:
        return rows
    for idx, row in enumerate(sorted(rows, key=_term_sort_key), start=1):
        row["top_rank"] = idx
    if ordering == "clustered":
        terms = sorted(rows, key=lambda r: str(r.get("term_id") or ""))
        parent = {str(r["term_id"]): str(r["term_id"]) for r in terms}
        by_id = {str(r["term_id"]): r for r in terms}

        def find(x: str) -> str:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a: str, b: str) -> None:
            ra, rb = find(a), find(b)
            if ra == rb:
                return
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

        for i, ri in enumerate(terms):
            gi = set(by_id[str(ri["term_id"])].get("_genes_in_universe") or set())
            for rj in terms[i + 1:]:
                gj = set(by_id[str(rj["term_id"])].get("_genes_in_universe") or set())
                if _jaccard(gi, gj) >= float(jaccard_threshold):
                    union(str(ri["term_id"]), str(rj["term_id"]))
        groups: dict[str, list[dict[str, Any]]] = {}
        for row in terms:
            groups.setdefault(find(str(row["term_id"])), []).append(row)
        ordered_groups = sorted(
            groups.values(),
            key=lambda grp: (
                min(_term_sort_key(r) for r in grp),
                min(str(r["term_id"]) for r in grp),
            ),
        )
        ordered: list[dict[str, Any]] = []
        for cluster_idx, grp in enumerate(ordered_groups, start=1):
            grp_sorted = sorted(grp, key=_term_sort_key)
            for row in grp_sorted:
                row["cluster_id"] = cluster_idx
                row["cluster_n_terms"] = len(grp_sorted)
                ordered.append(row)
        for rank, row in enumerate(ordered, start=1):
            row["profile_rank"] = rank
        return ordered
    ordered = sorted(rows, key=_term_sort_key)
    for rank, row in enumerate(ordered, start=1):
        row["cluster_id"] = None
        row["cluster_n_terms"] = None
        row["profile_rank"] = rank
    return ordered


# ---------------------------------------------------------------------------
# Collection cache + provenance reading (normalized load_gene_set_collection layout)
# ---------------------------------------------------------------------------
def _resolve_under(base: Path, rel: str) -> Path | None:
    text = str(rel or "").replace("\\", "/")
    if not text or text.startswith("/") or (len(text) > 1 and text[1] == ":"):
        return None
    parts = [p for p in text.split("/") if p]
    if any(p in ("..", ".") for p in parts):
        return None
    return base.joinpath(*parts)


def _provenance_sources(entry: dict[str, Any]) -> list[dict[str, Any]]:
    prov = entry.get("provenance") if isinstance(entry.get("provenance"), dict) else {}
    srcs = prov.get("sources")
    if isinstance(srcs, list):
        return [x for x in srcs if isinstance(x, dict)]
    if isinstance(srcs, dict):
        return [x for x in srcs.values() if isinstance(x, dict)]
    return []


def _source_display(entry: dict[str, Any]) -> str:
    prov = entry.get("provenance") if isinstance(entry.get("provenance"), dict) else {}
    srcs = _provenance_sources(entry)
    for key in ("source_url", "source_file"):
        val = _scalar(entry.get(key)) or _scalar(prov.get(key))
        if val:
            return val
    for src in srcs:
        for key in ("source_url", "source_file"):
            val = _scalar(src.get(key))
            if val:
                return val
    return _scalar(prov.get("collection_file")) or ""


def _id_mapping_provenance(
    collection_id: str,
    entry: dict[str, Any],
    annotation_manifest: dict[str, Any] | None,
) -> dict[str, Any]:
    srcs = _provenance_sources(entry)
    projection = next(
        (s for s in srcs if _scalar(s.get("role")) == "id_mapping_projection"), None
    )
    map_id = _scalar(entry.get("id_map"))
    if not map_id and projection:
        map_id = _scalar(projection.get("mapping_id"))
    maps = (annotation_manifest or {}).get("id_mappings")
    map_meta = maps.get(map_id) if isinstance(maps, dict) and map_id else None
    if not isinstance(map_meta, dict):
        map_meta = {}
    map_file = (
        (_scalar(projection.get("mapping_file")) if projection else None)
        or _scalar(map_meta.get("file"))
    )
    map_sha = (
        _scalar(projection.get("sha256")) if projection else None
    ) or _scalar(map_meta.get("mapping_sha256")) or _scalar(map_meta.get("file_sha256"))
    map_status = (
        _scalar(projection.get("mapping_status")) if projection else None
    ) or _scalar(map_meta.get("status"))
    if not map_id:
        return {
            "id": None,
            "status": "not_applicable (identity/annotation gene_id space)",
            "file": None,
            "sha256": None,
            "mapping_fraction": _clean_float(entry.get("mapping_fraction")),
            "n_source_genes": entry.get("n_source_genes"),
            "n_mapped_source_genes": entry.get("n_mapped_source_genes"),
            "n_unmapped_source_genes": entry.get("n_unmapped_source_genes"),
            "provenance_status": "not_applicable_identity",
        }
    return {
        "id": map_id,
        "status": map_status or "unknown (mapping recorded without status)",
        "file": map_file,
        "sha256": map_sha,
        "mapping_fraction": _clean_float(entry.get("mapping_fraction")),
        "n_source_genes": entry.get("n_source_genes"),
        "n_mapped_source_genes": entry.get("n_mapped_source_genes"),
        "n_unmapped_source_genes": entry.get("n_unmapped_source_genes"),
        "provenance_status": "recorded" if (projection or map_meta) else "missing_mapping_provenance",
    }


def load_collection(
    root: Path,
    organism_code: str | None,
    collection_id: str,
    annotation_manifest: dict[str, Any] | None,
    *,
    label: str | None = None,
    set_order: int = 0,
    collection_kind: str = "built-in",
) -> dict[str, Any]:
    """Load one normalized collection cache plus explicit provenance/status."""
    root = Path(root)
    code = str(organism_code or "").strip()
    cache_rel = f"resources/annotation_cache/{code}" if code else ""
    cache_dir = root / cache_rel if cache_rel else root / "resources" / "annotation_cache"
    manifest_rel = f"{cache_rel}/annotation.manifest.json" if cache_rel else ""
    collections = (
        annotation_manifest.get("collections")
        if isinstance(annotation_manifest, dict)
        else None
    )
    entry = collections.get(collection_id) if isinstance(collections, dict) else None
    if not isinstance(entry, dict):
        entry = {}
    entry_status = _scalar(entry.get("status"))
    prov = entry.get("provenance") if isinstance(entry.get("provenance"), dict) else {}

    result: dict[str, Any] = {
        "id": collection_id,
        "label": label or _scalar(entry.get("label")) or collection_id,
        "order": set_order,
        "kind": collection_kind,
        "status": "unavailable",
        "reason": "",
        "terms": {},
        "term_names": {},
        "namespaces": {},
        "n_terms_loaded": 0,
        "n_pairs_loaded": 0,
        "manifest_collection_status": entry_status,
        "manifest_collection_entry_present": bool(entry),
    }

    def make_prov(
        *,
        collection_file: str | None,
        collection_sha: str | None,
        recorded_sha: str | None,
        hash_status: str,
        source_sha: list[str],
        source_url: str | None,
        release: str | None,
        id_mapping: dict[str, Any],
        notes: list[str],
    ) -> dict[str, Any]:
        has_source_hash = bool(source_sha)
        has_coll_hash = bool(collection_sha)
        if annotation_manifest is None:
            p_status = "missing_annotation_manifest"
        elif not entry:
            p_status = "missing_manifest_entry"
        elif hash_status == "mismatch":
            p_status = "checksum_mismatch"
        elif has_coll_hash and has_source_hash and id_mapping["provenance_status"] in (
            "recorded", "not_applicable_identity"
        ):
            p_status = "complete"
        else:
            p_status = "partial"
        return {
            "collection_id": collection_id,
            "collection_label": result["label"],
            "collection_kind": collection_kind,
            "set_order": set_order,
            "source": _source_display(entry) if entry else (collection_file or ""),
            "source_url": source_url,
            "release": release,
            "source_sha256": source_sha,
            "collection_file": collection_file,
            "collection_sha256": collection_sha,
            "recorded_collection_sha256": recorded_sha,
            "collection_hash_status": hash_status,
            "source_manifest": manifest_rel,
            "annotation_manifest_status": (
                "missing" if annotation_manifest is None else "ok"
            ),
            "manifest_collection_status": entry_status,
            "n_terms_manifest": entry.get("n_terms"),
            "n_genes_manifest": entry.get("n_genes"),
            "n_pairs_manifest": entry.get("n_pairs"),
            "id_mapping": id_mapping,
            "id_space": "annotation.gene_id (normalized TERM2GENE cache; model DE gene_id)",
            "id_space_status": "not_evaluated",
            "id_space_evidence": "",
            "provenance_status": p_status,
            "notes": notes,
        }

    id_mapping = _id_mapping_provenance(collection_id, entry, annotation_manifest)
    notes: list[str] = []
    source_url = _scalar(entry.get("source_url")) or _scalar(prov.get("source_url"))
    release = _scalar(entry.get("release")) or _scalar(entry.get("source_release")) or _scalar(prov.get("release"))
    source_shas: list[str] = []
    for candidate in (
        _scalar(entry.get("source_sha256")),
        _scalar(prov.get("sha256")),
    ):
        if candidate and candidate not in source_shas:
            source_shas.append(candidate)
    for val in _as_list(prov.get("source_sha256")):
        sval = _scalar(val)
        if sval and sval not in source_shas:
            source_shas.append(sval)
    for src in _provenance_sources(entry):
        if _scalar(src.get("role")) == "id_mapping_projection":
            continue
        sval = _scalar(src.get("sha256"))
        if sval and sval not in source_shas:
            source_shas.append(sval)
        if not source_url:
            source_url = _scalar(src.get("source_url"))
        if not release:
            release = _scalar(src.get("release"))

    if entry_status and (
        entry_status.lower().startswith("failed") or entry_status.lower().startswith("skipped")
    ):
        result["status"] = "empty_collection" if entry_status.lower().startswith("skipped") else "unavailable"
        result["reason"] = f"annotation manifest collection status: {entry_status}"
        result["provenance"] = make_prov(
            collection_file=_scalar(prov.get("collection_file")),
            collection_sha=None,
            recorded_sha=_scalar(prov.get("collection_sha256")),
            hash_status="unchecked",
            source_sha=source_shas,
            source_url=source_url,
            release=release,
            id_mapping=id_mapping,
            notes=notes,
        )
        return result

    rel_file = _scalar(prov.get("collection_file")) or f"sets/{collection_id}.tsv.gz"
    coll_path = _resolve_under(cache_dir, rel_file)
    if coll_path is None:
        result["status"] = "unavailable"
        result["reason"] = f"unsafe collection cache path in manifest: {rel_file!r}"
        result["provenance"] = make_prov(
            collection_file=rel_file, collection_sha=None, recorded_sha=None,
            hash_status="unchecked", source_sha=source_shas, source_url=source_url,
            release=release, id_mapping=id_mapping, notes=notes,
        )
        return result
    collection_file_root = (
        f"{cache_rel}/{rel_file}" if cache_rel else f"resources/annotation_cache/{rel_file}"
    )
    recorded_sha = _scalar(prov.get("collection_sha256")) or _scalar(entry.get("collection_sha256"))
    if not coll_path.exists() or coll_path.is_dir():
        result["status"] = "unavailable"
        result["reason"] = f"normalized collection cache not found: {collection_file_root}"
        result["provenance"] = make_prov(
            collection_file=collection_file_root, collection_sha=None,
            recorded_sha=recorded_sha, hash_status="missing",
            source_sha=source_shas, source_url=source_url, release=release,
            id_mapping=id_mapping, notes=notes,
        )
        return result
    actual_sha = _sha256_file(coll_path)
    if recorded_sha:
        hash_status = "match" if actual_sha == recorded_sha else "mismatch"
    else:
        hash_status = "unrecorded"
        notes.append("collection file SHA-256 was computed but not recorded in annotation.manifest.json")
    if not source_shas:
        notes.append("source SHA-256 was not recorded in annotation.manifest.json")
    if annotation_manifest is None:
        notes.append("annotation.manifest.json was not available; collection provenance is incomplete")
    if hash_status == "mismatch":
        result["status"] = "checksum_mismatch"
        result["reason"] = (
            "normalized collection cache SHA-256 does not match annotation.manifest.json "
            f"({actual_sha} != {recorded_sha})"
        )
        result["provenance"] = make_prov(
            collection_file=collection_file_root, collection_sha=actual_sha,
            recorded_sha=recorded_sha, hash_status=hash_status,
            source_sha=source_shas, source_url=source_url, release=release,
            id_mapping=id_mapping, notes=notes,
        )
        return result

    terms: dict[str, list[str]] = {}
    term_names: dict[str, str] = {}
    namespaces: dict[str, str] = {}
    n_pairs = 0
    try:
        with gzip.open(coll_path, "rt", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = reader.fieldnames or []
            if "term_id" not in fields or "gene_id" not in fields:
                raise ValueError(
                    "normalized collection cache must contain term_id and gene_id columns "
                    f"(got: {fields})"
                )
            for row in reader:
                term_id = _s(row.get("term_id"))
                gene_id = _s(row.get("gene_id"))
                if not term_id or not gene_id:
                    continue
                terms.setdefault(term_id, [])
                if gene_id not in terms[term_id]:
                    terms[term_id].append(gene_id)
                term_name = _s(row.get("term_name")) or term_id
                if term_id not in term_names or not term_names.get(term_id):
                    term_names[term_id] = term_name
                ns = _s(row.get("namespace")) or ""
                namespaces.setdefault(term_id, ns)
                n_pairs += 1
    except Exception as exc:
        result["status"] = "unavailable"
        result["reason"] = f"cannot read normalized collection cache: {exc}"
        result["provenance"] = make_prov(
            collection_file=collection_file_root, collection_sha=actual_sha,
            recorded_sha=recorded_sha, hash_status=hash_status,
            source_sha=source_shas, source_url=source_url, release=release,
            id_mapping=id_mapping, notes=notes,
        )
        return result

    result["provenance"] = make_prov(
        collection_file=collection_file_root, collection_sha=actual_sha,
        recorded_sha=recorded_sha, hash_status=hash_status, source_sha=source_shas,
        source_url=source_url, release=release, id_mapping=id_mapping, notes=notes,
    )
    if not terms:
        result["status"] = "empty_collection"
        result["reason"] = "normalized collection contains no term-gene rows"
        return result
    result["terms"] = {tid: sorted(set(genes)) for tid, genes in sorted(terms.items())}
    result["term_names"] = {tid: term_names.get(tid, tid) for tid in result["terms"]}
    result["namespaces"] = {tid: namespaces.get(tid, "") for tid in result["terms"]}
    result["n_terms_loaded"] = len(result["terms"])
    result["n_pairs_loaded"] = n_pairs
    result["status"] = "ok"
    result["reason"] = ""
    return result


# ---------------------------------------------------------------------------
# Model DE input resolution
# ---------------------------------------------------------------------------
def resolve_model_de(
    entry: dict[str, Any],
    results_dir: Path,
    organism_code: str | None,
    options: dict[str, Any],
) -> dict[str, Any]:
    """Resolve one configured model's active modern DE table (declared only)."""
    name = _s(entry.get("name")) or _s(entry.get("slug")) or "?"
    slug = _s(entry.get("slug")) or name
    modern_dir = Path(results_dir) / "models" / slug / "modern"
    manifest_path = modern_dir / "modern_de.manifest.json"
    out: dict[str, Any] = {
        "name": name,
        "slug": slug,
        "status": "unavailable",
        "reason": "",
        "model_class": "unavailable",
        "method": None,
        "method_key": None,
        "method_label": None,
        "de_table": None,
        "de_table_path": None,
        "de_table_sha256": None,
        "direction_effect": None,
        "direction_source": None,
        "manifest_path": manifest_path,
        "manifest_sha256": None,
        "rows": {},
        "universe": set(),
        "selected_de": set(),
        "selected_up": set(),
        "selected_down": set(),
        "selection_rule": "",
        "n_genes": 0,
        "n_selected_de": 0,
        "warnings": [],
    }
    if not manifest_path.is_file():
        out["reason"] = f"active modern_de.manifest.json not found: {modern_dir}"
        return out
    try:
        manifest = read_json_file(manifest_path)
    except Exception as exc:
        out["reason"] = f"cannot parse active modern_de.manifest.json: {exc}"
        return out
    if not isinstance(manifest, dict):
        out["reason"] = "active modern_de.manifest.json is not a JSON object"
        return out
    try:
        validate_modern_manifest(
            manifest,
            expected_model=name,
            expected_slug=slug,
            expected_organism=organism_code,
        )
    except Exception as exc:
        out["reason"] = str(exc)
        return out
    out["manifest_sha256"] = _sha256_file(manifest_path)
    method = _s(manifest.get("method"))
    out["method"] = method
    if not method:
        out["reason"] = "active modern_de.manifest.json has no method field"
        return out
    desc_keys = set(_descriptive_keys())
    if method in desc_keys:
        out["model_class"] = "descriptive"
        out["method_key"] = method
        desc_specs = [s for k, s in _method_specs().items() if k == method]
        out["method_label"] = desc_specs[0].get("label") if desc_specs else method
        out["reason"] = (
            "descriptive two-sample log2FC-only model has no inferential p-values; "
            "enrichment summary skipped explicitly"
        )
        return out
    if method != "deseq2/limma":
        out["reason"] = f"unsupported modern_de manifest method: {method!r}"
        return out
    direction = extract_direction(manifest)
    out["direction_effect"] = direction.get("direction")
    out["direction_source"] = direction.get("source")
    declared = declared_files(manifest)
    specs = _method_specs()
    preferred_file = _scalar(manifest.get("deseq2_output_file"))
    shrink = manifest.get("deseq2_shrinkage")
    if not preferred_file and isinstance(shrink, dict):
        preferred_file = _scalar(shrink.get("output_file"))
    candidates: list[tuple[str, dict[str, Any]]] = []
    if preferred_file:
        spec = _method_by_file(preferred_file)
        if spec is not None and str(spec.get("output_file")) in declared:
            key = next((k for k, v in specs.items() if v is spec), None)
            if key:
                candidates.append((key, spec))
    for key, spec in specs.items():
        if not bool(spec.get("inferential")):
            continue
        if not bool(spec.get("primary_candidate")):
            continue
        if spec.get("output_file") in declared and all(key != c[0] for c in candidates):
            candidates.append((key, spec))
    if not candidates:
        out["reason"] = (
            "active modern_de.manifest.json declares no supported inferential DE table "
            f"(declared: {declared})"
        )
        return out
    chosen = None
    last_reason = ""
    for key, spec in candidates:
        rel = str(spec.get("output_file"))
        problem = declared_file_problem(manifest, modern_dir, rel)
        if problem:
            last_reason = f"{key}: {problem}"
            continue
        try:
            table = load_de_table_safe(modern_dir / rel, key)
        except Exception as exc:
            last_reason = f"{key}: {exc}"
            continue
        chosen = (key, spec, rel, table)
        break
    if chosen is None:
        out["reason"] = last_reason or "no usable declared inferential DE table"
        return out
    key, spec, rel, table = chosen
    out["model_class"] = "inferential"
    out["method_key"] = key
    out["method_label"] = spec.get("label") or key
    out["de_table"] = rel
    out["de_table_path"] = modern_dir / rel
    out["de_table_sha256"] = _sha256_file(modern_dir / rel)
    rows: dict[str, dict[str, float | None]] = {}
    universe: set[str] = set()
    for rec in table["rows"]:
        gid = str(rec.get("_gene_id") or "").strip()
        if not gid or gid in rows:
            continue
        lfc = _clean_float(rec.get("_effect"))
        padj = _clean_float(rec.get("_padj"))
        pval = _clean_float(rec.get("_pvalue"))
        stat_val = _clean_float(rec.get("_stat"))
        rows[gid] = {
            "log2FC": lfc,
            "padj": padj,
            "pvalue": pval,
            "stat": stat_val,
            "effect_col": table.get("effect_col"),
            "padj_col": table.get("padj_col"),
        }
        universe.add(gid)
    if not rows:
        out["reason"] = f"declared DE table {rel} contains no gene rows"
        return out
    out["rows"] = rows
    out["universe"] = universe
    out["n_genes"] = len(rows)
    padj_thr = float(options["padj_threshold"])
    lfc_thr = float(options["lfc_threshold"])
    min_ora = int(options["min_ora_genes"])
    ora_top_n = int(options["ora_top_n"])
    strict = sorted(
        gid
        for gid, rec in rows.items()
        if rec.get("padj") is not None
        and rec.get("log2FC") is not None
        and math.isfinite(rec["padj"])
        and math.isfinite(rec["log2FC"])
        and rec["padj"] < padj_thr
        and abs(rec["log2FC"]) >= lfc_thr
    )
    if len(strict) < min_ora:
        ranked = sorted(
            (gid for gid, rec in rows.items() if rec.get("padj") is not None),
            key=lambda gid: (
                rows[gid]["padj"],
                -(abs(rows[gid]["log2FC"]) if rows[gid].get("log2FC") is not None else 0.0),
                gid,
            ),
        )[:ora_top_n]
        selected = set(ranked)
        rule = (
            f"top {len(ranked)} genes by padj (strict FDR<{padj_thr} & |LFC|>={lfc_thr} "
            f"yielded {len(strict)} < min_ora_genes={min_ora})"
        )
    else:
        selected = set(strict)
        rule = f"strict FDR<{padj_thr} & |log2FC|>={lfc_thr}"
    out["selected_de"] = selected
    out["selected_up"] = {
        gid for gid in selected if (rows[gid].get("log2FC") or 0.0) > 0
    }
    out["selected_down"] = {
        gid for gid in selected if (rows[gid].get("log2FC") or 0.0) < 0
    }
    out["selection_rule"] = rule
    out["n_selected_de"] = len(selected)
    out["status"] = "ok"
    out["reason"] = ""
    return out


def load_de_table_safe(path: Path, method_key: str) -> dict[str, Any]:
    """Read a declared DE TSV into normalized rows without external deps."""
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if "gene_id" not in fields:
            raise ValueError(f"DE table has no gene_id column: {path.name}")
        spec = _method_specs().get(method_key, {})
        effect_candidates = list(spec.get("effect_columns") or []) + [
            spec.get("effect_column"), "log2FoldChange", "logFC"
        ]
        effect_col = next((c for c in effect_candidates if c and c in fields), None)
        if effect_col is None:
            raise ValueError(f"DE table {path.name} has no log2FC column")
        padj_candidates = list(spec.get("padj_columns") or []) + [
            spec.get("padj_column"), "padj", "FDR", "fdr", "qvalue"
        ]
        padj_col = next((c for c in padj_candidates if c and c in fields), None)
        pval_candidates = [spec.get("pvalue_column"), "pvalue", "p_value", "PValue", "p"]
        pvalue_col = next((c for c in pval_candidates if c and c in fields), None)
        stat_candidates = list(spec.get("stat_columns") or []) + [
            spec.get("stat_column"), "stat", "t", "F", "z"
        ]
        stat_col = next((c for c in stat_candidates if c and c in fields), None)
        rows = []
        seen: set[str] = set()
        for lineno, row in enumerate(reader, start=2):
            gid = _s(row.get("gene_id"))
            if not gid:
                raise ValueError(f"{path.name}: empty gene_id at row {lineno}")
            if gid in seen:
                raise ValueError(f"{path.name}: duplicate gene_id {gid!r} at row {lineno}")
            seen.add(gid)
            rec = {
                "_gene_id": gid,
                "_effect": _clean_float(row.get(effect_col)) if effect_col else None,
                "_padj": _clean_float(row.get(padj_col)) if padj_col else None,
                "_pvalue": _clean_float(row.get(pvalue_col)) if pvalue_col else None,
                "_stat": _clean_float(row.get(stat_col)) if stat_col else None,
            }
            rows.append(rec)
    return {
        "columns": fields,
        "rows": rows,
        "effect_col": effect_col,
        "padj_col": padj_col,
        "pvalue_col": pvalue_col,
        "stat_col": stat_col,
    }


# ---------------------------------------------------------------------------
# Profile computation per model x set
# ---------------------------------------------------------------------------
def compute_set_model_profile(
    set_cfg: dict[str, Any],
    collection: dict[str, Any],
    model: dict[str, Any],
    options: dict[str, Any],
) -> dict[str, Any]:
    """Compute status, term rows and profile-gene rows for one set x model."""
    prov = collection.get("provenance") or {}
    id_map = prov.get("id_mapping") if isinstance(prov.get("id_mapping"), dict) else {}
    base = {
        "set_order": set_cfg["order"],
        "collection_id": set_cfg["id"],
        "collection_label": set_cfg["label"],
        "collection_source": prov.get("source") or prov.get("collection_file") or "",
        "collection_file": prov.get("collection_file") or "",
        "collection_sha256": prov.get("collection_sha256") or "",
        "source_sha256": ";".join(prov.get("source_sha256") or []),
        "id_mapping_id": id_map.get("id") or "",
        "id_mapping_status": id_map.get("status") or "",
        "id_mapping_sha256": id_map.get("sha256") or "",
        "model": model["name"],
        "slug": model["slug"],
        "model_class": model.get("model_class") or "unavailable",
        "method": model.get("method_label") or model.get("method") or "",
        "method_key": model.get("method_key") or "",
        "de_table": model.get("de_table") or "",
        "direction_effect": model.get("direction_effect") or "",
    }
    status_info: dict[str, Any] = {
        **base,
        "selected_for_set": True,
        "collection_status": collection.get("status"),
        "collection_reason": collection.get("reason") or "",
        "model_status": model.get("status"),
        "status": "ok",
        "reason": "",
        "n_terms_total": collection.get("n_terms_loaded") or 0,
        "n_terms_kept": 0,
        "n_terms_below_min": 0,
        "n_terms_above_max": 0,
        "n_terms_unmatched": 0,
        "n_terms_no_selected_de": 0,
        "n_collection_genes": len({g for gs in (collection.get("terms") or {}).values() for g in gs}),
        "n_genes_in_universe": 0,
        "n_genes_unmatched": 0,
        "n_universe_genes": len(model.get("universe") or []),
        "n_de_selected": len(model.get("selected_de") or []),
        "pvalue_weighting": set_cfg["profile"]["pvalue_weighting"],
        "profile_ordering": set_cfg["profile"]["ordering"],
        "cluster_jaccard_threshold": set_cfg["profile"]["cluster_jaccard_threshold"],
        "pvalue_floor": set_cfg["profile"]["pvalue_floor"],
        "top_terms": set_cfg["top_terms"],
    }
    profile_opts = set_cfg["profile"]

    def empty_result(reason: str, status: str) -> dict[str, Any]:
        status_info["status"] = status
        status_info["reason"] = reason
        return {
            "status_row": status_info,
            "rows": [],
            "gene_rows": [],
            "profile_ordering": profile_opts["ordering"],
            "profile_sha256": None,
            "enrichment_sha256": None,
            "profile_genes_sha256": None,
        }

    if collection.get("status") != "ok":
        return empty_result(collection.get("reason") or "collection not available", collection.get("status") or "unavailable")
    if model.get("status") != "ok":
        reason = model.get("reason") or "model DE unavailable"
        status = "descriptive_no_pvalues" if model.get("model_class") == "descriptive" else "unavailable"
        return empty_result(reason, status)
    if not collection.get("terms"):
        return empty_result("normalized collection contains no terms", "empty_collection")
    if not model.get("selected_de"):
        return empty_result("no selected DE genes in model", "no_de_genes")

    terms = collection.get("terms") or {}
    term_names = collection.get("term_names") or {}
    namespaces = collection.get("namespaces") or {}
    rows_by_gene = model.get("rows") or {}
    universe = set(model.get("universe") or [])
    selected = set(model.get("selected_de") or [])
    selected_up = set(model.get("selected_up") or [])
    selected_down = set(model.get("selected_down") or [])
    min_size = int(set_cfg["min_set_size"])
    max_size = int(set_cfg["max_set_size"])
    mode = profile_opts["pvalue_weighting"]
    floor = float(profile_opts["pvalue_floor"])

    kept: list[dict[str, Any]] = []
    n_below = n_above = n_unmatched = n_mapped_terms = 0
    n_genes_in_universe = 0
    for term_id in sorted(terms):
        genes_raw = sorted(set(terms.get(term_id) or []))
        genes_in_univ = [g for g in genes_raw if g in universe]
        mapped = len(genes_in_univ)
        if mapped == 0:
            n_unmatched += 1
            continue
        n_mapped_terms += 1
        n_genes_in_universe += mapped
        if mapped < min_size:
            n_below += 1
            continue
        if mapped > max_size:
            n_above += 1
            continue
        up = len([g for g in genes_in_univ if g in selected_up])
        down = len([g for g in genes_in_univ if g in selected_down])
        overlap_genes = sorted(g for g in genes_in_univ if g in selected)
        overlap = len(overlap_genes)
        direction, consistency, conflict = term_direction(up, down)
        weighted, n_weighted = weighted_logfc(genes_in_univ, rows_by_gene, mode, floor)
        kept.append(
            {
                "term_id": term_id,
                "term_name": term_names.get(term_id, term_id),
                "namespace": namespaces.get(term_id, ""),
                "n_genes_in_set": mapped,
                "n_genes_weighted": n_weighted,
                "overlap": overlap,
                "overlap_fraction": (overlap / mapped) if mapped else None,
                "de_up": up,
                "de_down": down,
                "direction": direction,
                "direction_consistency": consistency,
                "direction_conflict": conflict,
                "weighted_logfc": weighted,
                "_genes_in_universe": genes_in_univ,
                "_genes_raw": genes_raw,
                "_overlap_genes": overlap_genes,
                "pvalue": None,
                "padj": None,
                "pvalue_up": None,
                "padj_up": None,
                "pvalue_down": None,
                "padj_down": None,
                "status": "ok",
                "reason": "",
            }
        )
    if not kept:
        status_info.update(
            {
                "n_terms_below_min": n_below,
                "n_terms_above_max": n_above,
                "n_terms_unmatched": n_unmatched,
                "n_genes_in_universe": n_genes_in_universe,
                "n_genes_unmatched": status_info["n_collection_genes"],
            }
        )
        if n_mapped_terms == 0:
            return empty_result(
                "no collection genes matched the model DE gene universe (unmatched ID space)",
                "unmatched",
            )
        return empty_result(
            f"all {n_mapped_terms} mapped term(s) were outside size bounds "
            f"[{min_size}, {max_size}]",
            "empty_after_filter",
        )

    n_univ = len(universe)
    n_selected = len(selected)
    n_up_all = len(selected_up)
    n_down_all = len(selected_down)
    for row in kept:
        K = row["n_genes_in_set"]
        k = row["overlap"]
        row["pvalue"] = hypergeom_sf(k, n_univ, K, n_selected)
        if n_up_all > 0:
            k_up = sum(1 for g in row["_genes_in_universe"] if g in selected_up)
            row["pvalue_up"] = hypergeom_sf(k_up, n_univ, K, n_up_all)
        if n_down_all > 0:
            k_down = sum(1 for g in row["_genes_in_universe"] if g in selected_down)
            row["pvalue_down"] = hypergeom_sf(k_down, n_univ, K, n_down_all)
    padj_all = bh_adjust([r["pvalue"] for r in kept])
    padj_up = bh_adjust([r["pvalue_up"] for r in kept])
    padj_down = bh_adjust([r["pvalue_down"] for r in kept])
    for row, pa, pu, pd in zip(kept, padj_all, padj_up, padj_down):
        row["padj"] = pa
        row["padj_up"] = pu
        row["padj_down"] = pd

    ordered = order_profile_rows(
        kept,
        ordering=profile_opts["ordering"],
        jaccard_threshold=float(profile_opts["cluster_jaccard_threshold"]),
    )
    rows_out: list[dict[str, Any]] = []
    gene_rows_out: list[dict[str, Any]] = []
    for row in ordered:
        full = {
            **base,
            "term_id": row["term_id"],
            "term_name": row["term_name"],
            "namespace": row["namespace"],
            "n_genes_in_set": row["n_genes_in_set"],
            "n_genes_weighted": row["n_genes_weighted"],
            "overlap": row["overlap"],
            "overlap_fraction": row["overlap_fraction"],
            "de_up": row["de_up"],
            "de_down": row["de_down"],
            "direction": row["direction"],
            "direction_consistency": row["direction_consistency"],
            "direction_conflict": row["direction_conflict"],
            "pvalue": row["pvalue"],
            "padj": row["padj"],
            "pvalue_up": row["pvalue_up"],
            "padj_up": row["padj_up"],
            "pvalue_down": row["pvalue_down"],
            "padj_down": row["padj_down"],
            "weighted_logfc": row["weighted_logfc"],
            "pvalue_weighting": mode,
            "pvalue_floor": floor,
            "profile_ordering": profile_opts["ordering"],
            "cluster_id": row["cluster_id"],
            "cluster_n_terms": row["cluster_n_terms"],
            "profile_rank": row["profile_rank"],
            "top_rank": row["top_rank"],
            "de_gene_selection": model.get("selection_rule") or "",
            "status": "ok",
            "reason": "",
        }
        rows_out.append(full)
        term_genes = sorted(
            row["_genes_in_universe"],
            key=lambda g: (
                0 if rows_by_gene.get(g, {}).get("log2FC") is not None else 1,
                -(
                    rows_by_gene.get(g, {}).get("log2FC")
                    if rows_by_gene.get(g, {}).get("log2FC") is not None
                    else 0.0
                ),
                g,
            ),
        )
        for gid in term_genes:
            rec = rows_by_gene.get(gid) or {}
            gene_rows_out.append(
                {
                    "collection_id": set_cfg["id"],
                    "model": model["name"],
                    "slug": model["slug"],
                    "term_id": row["term_id"],
                    "term_name": row["term_name"],
                    "namespace": row["namespace"],
                    "profile_rank": row["profile_rank"],
                    "top_rank": row["top_rank"],
                    "gene_id": gid,
                    "log2FC": rec.get("log2FC"),
                    "padj": rec.get("padj"),
                    "pvalue_weight": pvalue_weight(rec.get("padj"), mode, floor),
                    "direction": gene_direction(rec.get("log2FC")),
                    "is_selected_de": gid in selected,
                }
            )
    status_info.update(
        {
            "n_terms_total": len(terms),
            "n_terms_kept": len(rows_out),
            "n_terms_below_min": n_below,
            "n_terms_above_max": n_above,
            "n_terms_unmatched": n_unmatched,
            "n_terms_no_selected_de": sum(1 for r in rows_out if r["overlap"] == 0),
            "n_genes_in_universe": n_genes_in_universe,
            "n_genes_unmatched": max(0, status_info["n_collection_genes"] - n_genes_in_universe),
            "status": "ok",
            "reason": "",
        }
    )
    return {
        "status_row": status_info,
        "rows": rows_out,
        "gene_rows": gene_rows_out,
        "profile_ordering": profile_opts["ordering"],
        "profile_sha256": None,
        "enrichment_sha256": None,
        "profile_genes_sha256": None,
    }


# ---------------------------------------------------------------------------
# IO helpers
# ---------------------------------------------------------------------------
def _fmt_cell(value: Any) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return repr(value)
    if isinstance(value, (list, tuple)):
        return ";".join(str(v) for v in value)
    if isinstance(value, dict):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    return str(value)


def write_tsv_table(path: Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(_fmt_cell(row.get(col)) for col in columns))
    atomic_write_text(path, "\n".join(lines) + "\n")


def _summary_row(row: dict[str, Any]) -> dict[str, Any]:
    return {col: row.get(col) for col in SUMMARY_TSV_COLUMNS}


def _write_workbook(
    path: Path,
    summary_rows: list[dict[str, Any]],
    top_rows: list[dict[str, Any]],
    status_rows: list[dict[str, Any]],
    provenance_rows: list[dict[str, Any]],
    direction_rows: list[dict[str, Any]],
    cross_rows: list[dict[str, Any]],
    profile_index_rows: list[dict[str, Any]],
    options: dict[str, Any],
) -> None:
    wb = _new_workbook(
        path,
        "RTrans enrichment summary (issue #85)",
        "Cross-model named gene-set enrichment profiles and provenance",
    )
    fmt = _make_formats(wb)
    try:
        sheets = [
            ("Summary", SUMMARY_TSV_COLUMNS, summary_rows),
            ("Top_Terms", TOP_TERMS_COLUMNS, top_rows),
            ("Set_Status", SET_STATUS_COLUMNS, status_rows),
            ("Provenance", PROVENANCE_COLUMNS, provenance_rows),
            ("Direction_Consistency", DIRECTION_SUMMARY_COLUMNS, direction_rows),
            ("Cross_Model_Terms", CROSS_MODEL_COLUMNS, cross_rows),
            ("Profile_Index", PROFILE_INDEX_COLUMNS, profile_index_rows),
        ]
        for name, columns, rows in sheets:
            ws = wb.add_worksheet(name[:31])
            values = [[row.get(col) for col in columns] for row in rows]
            _write_table(ws, columns, values, fmt)
            if name in ("Summary", "Top_Terms") and "pvalue" in columns and rows:
                pc = columns.index("pvalue")
                _add_p_scale(ws, pc, 1, len(rows))
                if "padj" in columns:
                    _add_p_scale(ws, columns.index("padj"), 1, len(rows))
        # A compact parameters sheet documents formulas/thresholds explicitly.
        ws = wb.add_worksheet("Parameters")
        params_rows = []
        for key in (
            "padj_threshold", "lfc_threshold", "min_ora_genes", "ora_top_n",
            "min_set_size", "max_set_size", "top_terms", "excel",
        ):
            params_rows.append([key, options.get(key)])
        params_rows.extend(
            [
                ["pvalue_weighting_definition",
                 "-log10(max(padj, pvalue_floor)); pvalue_weighting=none uses weight 1"],
                ["weighted_logfc_definition",
                 "sum(weight * log2FC) / sum(weight) over term genes with finite log2FC/weight"],
                ["profile_ordering_sorted",
                 "terms sorted by (padj, pvalue, term_id); NA last"],
                ["profile_ordering_clustered",
                 "connected components of term-gene Jaccard >= cluster_jaccard_threshold; "
                 "clusters ordered by best (padj, pvalue, term_id), terms inside cluster sorted"],
                ["ora_pvalue",
                 "one-sided hypergeometric survival P(X >= overlap); BH per model x set"],
                ["scope",
                 "descriptive two-sample models are skipped explicitly (no p-values); "
                 "models are never pooled in Summary rows"],
                ["id_space",
                 "normalized collection cache gene_id / model DE gene_id; no substitution "
                 "of incompatible ID spaces"],
            ]
        )
        _write_table(
            ws, ["parameter", "value"], params_rows, fmt, autofilter=False, freeze=(1, 0)
        )
    finally:
        wb.close()


# ---------------------------------------------------------------------------
# Main run
# ---------------------------------------------------------------------------
def _load_manifest_if_exists(path: Path | None) -> tuple[dict[str, Any] | None, str | None]:
    if path is None or not path.is_file():
        return None, None
    try:
        data = read_json_file(path)
    except Exception:
        return None, None
    if not isinstance(data, dict):
        return None, None
    return data, _sha256_file(path)


def _dir_hash_files(root: Path, rels: list[str]) -> dict[str, str]:
    out = {}
    for rel in rels:
        fp = root / rel
        if fp.is_file():
            out[rel] = _sha256_file(fp)
    return out


def run_enrichment_summary(
    *,
    root: str | Path,
    results_dir: str | Path = "results",
    out_dir: str | Path | None = None,
    config_obj: dict[str, Any] | None = None,
    config_path: str | Path | None = None,
    plan_path: str | Path | None = None,
    options_raw: Any = None,
    models: Any = None,
    organism: dict[str, Any] | None = None,
    collection_ids: set[str] | None = None,
    custom_collection_ids: set[str] | None = None,
    known_collection_ids: set[str] | None = None,
) -> dict[str, Any]:
    root_path = Path(root).resolve()
    results_path = Path(results_dir)
    if not results_path.is_absolute():
        results_path = root_path / results_path
    out_path = (
        Path(out_dir)
        if out_dir is not None
        else results_path / OUTPUT_DIRNAME
    )
    if not out_path.is_absolute():
        out_path = root_path / out_path
    out_path.mkdir(parents=True, exist_ok=True)
    clean_output_dir(out_path)

    plan: dict[str, Any] | None = None
    if plan_path:
        plan_file = Path(plan_path)
        if not plan_file.is_absolute():
            plan_file = root_path / plan_file
        if plan_file.is_file():
            try:
                loaded = read_json_file(plan_file)
                if isinstance(loaded, dict):
                    plan = loaded
            except Exception:
                plan = None
    if config_obj is None and config_path:
        cp = Path(config_path)
        if not cp.is_absolute():
            cp = root_path / cp
        if cp.is_file():
            import yaml
            try:
                loaded = yaml.safe_load(cp.read_text(encoding="utf-8")) or {}
                if isinstance(loaded, dict):
                    config_obj = loaded
            except Exception:
                config_obj = None
    if models is None and isinstance(config_obj, dict):
        models = config_obj.get("models")
    if models is None and isinstance(plan, dict):
        models = plan.get("models")
    if organism is None and isinstance(plan, dict):
        organism = plan.get("organism")
    if options_raw is None and isinstance(config_obj, dict):
        options_raw = config_obj.get("enrichment_summary")
    if options_raw is None and isinstance(plan, dict):
        # Plan stores normalized options; only used when no raw config is available.
        raw_from_plan = (plan.get("inputs") or {}).get("enrichment_summary")
        if isinstance(raw_from_plan, dict) and raw_from_plan.get("sets"):
            options_raw = {
                k: v for k, v in raw_from_plan.items() if k != "sets"
            }
            options_raw["sets"] = [
                {k: v for k, v in entry.items() if k in SET_ALLOWED_KEYS}
                for entry in raw_from_plan.get("sets", [])
                if isinstance(entry, dict)
            ]
    if known_collection_ids is None:
        known_collection_ids = collection_ids
    normalized = normalize_enrichment_summary_options(
        options_raw,
        models=models,
        known_collection_ids=known_collection_ids,
        custom_collection_ids=custom_collection_ids,
    )
    model_entries = []
    for entry in _as_list(models):
        if isinstance(entry, str):
            model_entries.append({"name": entry, "slug": entry})
        elif isinstance(entry, dict):
            name = _s(entry.get("name")) or _s(entry.get("slug")) or "?"
            slug = _s(entry.get("slug")) or name
            model_entries.append({"name": name, "slug": slug})
    if not model_entries:
        model_entries = [{"name": "model", "slug": "model"}]
    configured_slugs = [m["slug"] for m in model_entries]

    org_code = None
    if isinstance(organism, dict):
        org_code = _s(organism.get("code"))
    cache_rel = f"resources/annotation_cache/{org_code}" if org_code else ""
    annotation_manifest_path = (
        root_path / cache_rel / "annotation.manifest.json" if org_code else None
    )
    annotation_manifest, annotation_manifest_sha = _load_manifest_if_exists(
        annotation_manifest_path
    )

    # Resolve each model once.
    resolved_models = {
        m["slug"]: resolve_model_de(m, results_path, org_code, normalized)
        for m in model_entries
    }

    # Load each collection once with provenance and explicit status.
    collections: dict[str, dict[str, Any]] = {}
    for set_cfg in normalized["sets"]:
        coll = load_collection(
            root_path,
            org_code,
            set_cfg["id"],
            annotation_manifest,
            label=set_cfg["label"],
            set_order=set_cfg["order"],
            collection_kind=set_cfg.get("collection_kind") or "built-in",
        )
        coll["provenance"]["collection_label"] = set_cfg["label"]
        coll["provenance"]["collection_kind"] = set_cfg.get("collection_kind") or "built-in"
        collections[set_cfg["id"]] = coll

    profile_dir_root = out_path / PROFILES_DIRNAME
    used_dirs: set[str] = set()
    set_dir_map: dict[str, str] = {}
    for set_cfg in normalized["sets"]:
        raw_id = set_cfg["id"]
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_id) or "set"
        candidate = safe
        counter = 2
        while candidate.lower() in used_dirs:
            candidate = f"{safe}_{counter}"
            counter += 1
        used_dirs.add(candidate.lower())
        set_dir_map[raw_id] = candidate

    generated_files: list[str] = []

    def write_tsv(name: str, columns: list[str], rows: list[dict[str, Any]]) -> Path:
        path = out_path / name
        write_tsv_table(path, columns, rows)
        generated_files.append(name.replace("\\", "/"))
        return path

    all_summary_rows: list[dict[str, Any]] = []
    all_top_rows: list[dict[str, Any]] = []
    all_set_status_rows: list[dict[str, Any]] = []
    all_direction_rows: list[dict[str, Any]] = []
    profile_index_rows: list[dict[str, Any]] = []
    profile_rows_by_set_model: dict[tuple[str, str], list[dict[str, Any]]] = {}
    model_order_index = {slug: idx for idx, slug in enumerate(configured_slugs)}
    warnings: list[dict[str, Any]] = []

    for set_cfg in normalized["sets"]:
        coll = collections[set_cfg["id"]]
        prov = coll["provenance"]
        id_map = prov.get("id_mapping") if isinstance(prov.get("id_mapping"), dict) else {}
        effective_models = set_cfg.get("models")
        if not effective_models:
            effective_models = configured_slugs
        model_overlap_summary: list[str] = []
        any_model_overlap = False
        for model_entry in model_entries:
            slug = model_entry["slug"]
            model = resolved_models[slug]
            selected_for_set = slug in effective_models
            if not selected_for_set:
                row = {
                    "set_order": set_cfg["order"],
                    "collection_id": set_cfg["id"],
                    "collection_label": set_cfg["label"],
                    "collection_source": prov.get("source") or prov.get("collection_file") or "",
                    "collection_file": prov.get("collection_file") or "",
                    "collection_sha256": prov.get("collection_sha256") or "",
                    "source_sha256": ";".join(prov.get("source_sha256") or []),
                    "id_mapping_id": id_map.get("id") or "",
                    "id_mapping_status": id_map.get("status") or "",
                    "id_mapping_sha256": id_map.get("sha256") or "",
                    "collection_status": coll.get("status"),
                    "collection_reason": coll.get("reason") or "",
                    "model": model["name"],
                    "slug": slug,
                    "model_class": model.get("model_class") or "unavailable",
                    "method": model.get("method_label") or model.get("method") or "",
                    "method_key": model.get("method_key") or "",
                    "de_table": model.get("de_table") or "",
                    "selected_for_set": False,
                    "model_status": model.get("status"),
                    "status": "skipped_model_not_selected",
                    "reason": f"model {slug!r} is not in the configured subset for set {set_cfg['id']!r}",
                    "n_terms_total": coll.get("n_terms_loaded") or 0,
                    "n_terms_kept": 0,
                    "n_terms_below_min": 0,
                    "n_terms_above_max": 0,
                    "n_terms_unmatched": 0,
                    "n_terms_no_selected_de": 0,
                    "n_collection_genes": len(
                        {g for gs in (coll.get("terms") or {}).values() for g in gs}
                    ),
                    "n_genes_in_universe": 0,
                    "n_genes_unmatched": 0,
                    "n_universe_genes": len(model.get("universe") or []),
                    "n_de_selected": len(model.get("selected_de") or []),
                    "pvalue_weighting": set_cfg["profile"]["pvalue_weighting"],
                    "profile_ordering": set_cfg["profile"]["ordering"],
                    "cluster_jaccard_threshold": set_cfg["profile"]["cluster_jaccard_threshold"],
                    "pvalue_floor": set_cfg["profile"]["pvalue_floor"],
                    "top_terms": set_cfg["top_terms"],
                }
                profile_index_rows.append(
                    {
                        "set_order": set_cfg["order"],
                        "collection_id": set_cfg["id"],
                        "collection_label": set_cfg["label"],
                        "model": model["name"],
                        "slug": slug,
                        "model_class": model.get("model_class") or "unavailable",
                        "method": model.get("method_label") or model.get("method") or "",
                        "method_key": model.get("method_key") or "",
                        "status": row["status"],
                        "reason": row["reason"],
                        "profile_file": None,
                        "enrichment_file": None,
                        "profile_genes_file": None,
                        "profile_sha256": None,
                        "enrichment_sha256": None,
                        "profile_genes_sha256": None,
                        "n_terms_total": coll.get("n_terms_loaded") or 0,
                        "n_terms_kept": 0,
                        "pvalue_weighting": set_cfg["profile"]["pvalue_weighting"],
                        "profile_ordering": set_cfg["profile"]["ordering"],
                        "top_terms": set_cfg["top_terms"],
                    }
                )
                all_direction_rows.append(
                    {
                        "set_order": set_cfg["order"],
                        "collection_id": set_cfg["id"],
                        "collection_label": set_cfg["label"],
                        "model": model["name"],
                        "slug": slug,
                        "model_class": model.get("model_class") or "unavailable",
                        "method": model.get("method_label") or model.get("method") or "",
                        "method_key": model.get("method_key") or "",
                        "status": row["status"],
                        "reason": row["reason"],
                        "n_terms_kept": 0,
                        "n_terms_with_overlap": 0,
                        "n_up_terms": 0,
                        "n_down_terms": 0,
                        "n_mixed_terms": 0,
                        "n_no_direction_terms": 0,
                        "n_direction_conflicts": 0,
                        "direction_consistency_mean": None,
                        "direction_consistency_median": None,
                        "overlap_fraction_mean": None,
                        "weighted_logfc_mean": None,
                        "top_up_term": None,
                        "top_down_term": None,
                        "n_de_selected": len(model.get("selected_de") or []),
                        "n_universe_genes": len(model.get("universe") or []),
                    }
                )
                all_set_status_rows.append(row)
                continue

            result = compute_set_model_profile(set_cfg, coll, model, normalized)
            status_row = result["status_row"]
            all_set_status_rows.append(status_row)
            rows = result["rows"]
            profile_rows_by_set_model[(set_cfg["id"], slug)] = rows
            if rows:
                any_model_overlap = True
                model_overlap_summary.append(
                    f"{slug}:{status_row.get('n_genes_in_universe', 0)}/"
                    f"{status_row.get('n_collection_genes', 0)}"
                )
            else:
                model_overlap_summary.append(
                    f"{slug}:{status_row.get('n_genes_in_universe', 0)}/"
                    f"{status_row.get('n_collection_genes', 0)}"
                )
            set_dir = profile_dir_root / slug / set_dir_map[set_cfg["id"]]
            if status_row["status"] == "ok" and rows:
                set_dir.mkdir(parents=True, exist_ok=True)
                profile_rel = f"{PROFILES_DIRNAME}/{slug}/{set_dir_map[set_cfg['id']]}/profile.tsv"
                enrichment_rel = (
                    f"{PROFILES_DIRNAME}/{slug}/{set_dir_map[set_cfg['id']]}/enrichment.tsv"
                )
                genes_rel = (
                    f"{PROFILES_DIRNAME}/{slug}/{set_dir_map[set_cfg['id']]}/profile_genes.tsv"
                )
                profile_rows_out = [
                    {**r, "pvalue_floor": set_cfg["profile"]["pvalue_floor"],
                     "de_gene_selection": model.get("selection_rule") or ""}
                    for r in rows
                ]
                write_tsv_table(out_path / profile_rel, PROFILE_TSV_COLUMNS, profile_rows_out)
                generated_files.append(profile_rel)
                enrichment_rows = []
                for r in rows:
                    n_sel = len(model.get("selected_de") or [])
                    n_univ = len(model.get("universe") or [])
                    term_genes = set(coll.get("terms", {}).get(r["term_id"], []))
                    sel_genes = set(model.get("selected_de") or [])
                    overlap_genes = sorted(g for g in term_genes if g in sel_genes)
                    enrichment_rows.append(
                        {
                            **{k: r.get(k) for k in ENRICHMENT_TSV_COLUMNS if k in r},
                            "ID": r["term_id"],
                            "Description": r["term_name"],
                            "GeneRatio": f"{r['overlap']}/{n_sel}" if n_sel else "NA/0",
                            "BgRatio": f"{r['n_genes_in_set']}/{n_univ}" if n_univ else "NA/0",
                            "p.adjust": r["padj"],
                            "qvalue": None,
                            "geneID": ";".join(overlap_genes),
                            "Count": r["overlap"],
                        }
                    )
                write_tsv_table(out_path / enrichment_rel, ENRICHMENT_TSV_COLUMNS, enrichment_rows)
                generated_files.append(enrichment_rel)
                if result["gene_rows"]:
                    write_tsv_table(out_path / genes_rel, PROFILE_GENE_COLUMNS, result["gene_rows"])
                    generated_files.append(genes_rel)
                profile_index_rows.append(
                    {
                        "set_order": set_cfg["order"],
                        "collection_id": set_cfg["id"],
                        "collection_label": set_cfg["label"],
                        "model": model["name"],
                        "slug": slug,
                        "model_class": model.get("model_class") or "unavailable",
                        "method": model.get("method_label") or model.get("method") or "",
                        "method_key": model.get("method_key") or "",
                        "status": "ok",
                        "reason": "",
                        "profile_file": profile_rel,
                        "enrichment_file": enrichment_rel,
                        "profile_genes_file": genes_rel if result["gene_rows"] else None,
                        "profile_sha256": _sha256_file(out_path / profile_rel),
                        "enrichment_sha256": _sha256_file(out_path / enrichment_rel),
                        "profile_genes_sha256": (
                            _sha256_file(out_path / genes_rel) if result["gene_rows"] else None
                        ),
                        "n_terms_total": status_row.get("n_terms_total"),
                        "n_terms_kept": status_row.get("n_terms_kept"),
                        "pvalue_weighting": set_cfg["profile"]["pvalue_weighting"],
                        "profile_ordering": set_cfg["profile"]["ordering"],
                        "top_terms": set_cfg["top_terms"],
                    }
                )
            else:
                if status_row["status"] not in (
                    "skipped_model_not_selected",
                ):
                    warnings.append(
                        {
                            "code": "set_empty_or_unmatched",
                            "set": set_cfg["id"],
                            "collection_id": set_cfg["id"],
                            "model": slug,
                            "status": status_row["status"],
                            "message": status_row.get("reason") or status_row["status"],
                        }
                    )
                profile_index_rows.append(
                    {
                        "set_order": set_cfg["order"],
                        "collection_id": set_cfg["id"],
                        "collection_label": set_cfg["label"],
                        "model": model["name"],
                        "slug": slug,
                        "model_class": model.get("model_class") or "unavailable",
                        "method": model.get("method_label") or model.get("method") or "",
                        "method_key": model.get("method_key") or "",
                        "status": status_row["status"],
                        "reason": status_row.get("reason") or "",
                        "profile_file": None,
                        "enrichment_file": None,
                        "profile_genes_file": None,
                        "profile_sha256": None,
                        "enrichment_sha256": None,
                        "profile_genes_sha256": None,
                        "n_terms_total": status_row.get("n_terms_total"),
                        "n_terms_kept": status_row.get("n_terms_kept"),
                        "pvalue_weighting": set_cfg["profile"]["pvalue_weighting"],
                        "profile_ordering": set_cfg["profile"]["ordering"],
                        "top_terms": set_cfg["top_terms"],
                    }
                )

            if rows:
                # Main summary rows are ordered by significance; profile.tsv carries
                # the requested sorted/clustered profile order.
                ordered_by_top = sorted(rows, key=lambda r: (r["top_rank"], r["term_id"]))
                all_summary_rows.extend(_summary_row(r) for r in ordered_by_top)
                all_top_rows.extend(
                    {"top_rank": r["top_rank"], **_summary_row(r)}
                    for r in ordered_by_top
                    if r["top_rank"] <= int(set_cfg["top_terms"])
                )

            statuses = rows
            overlaps = [r["direction_consistency"] for r in statuses if r.get("direction_consistency") is not None]
            overlaps = sorted(float(x) for x in overlaps)
            wpairs = [r["weighted_logfc"] for r in statuses if r.get("weighted_logfc") is not None]
            ov_fracs = [r["overlap_fraction"] for r in statuses if r.get("overlap_fraction") is not None]
            up_terms = [r for r in statuses if r.get("direction") == "Up"]
            down_terms = [r for r in statuses if r.get("direction") == "Down"]
            up_terms.sort(key=lambda r: (r["top_rank"], r["term_id"]))
            down_terms.sort(key=lambda r: (r["top_rank"], r["term_id"]))
            all_direction_rows.append(
                {
                    "set_order": set_cfg["order"],
                    "collection_id": set_cfg["id"],
                    "collection_label": set_cfg["label"],
                    "model": model["name"],
                    "slug": slug,
                    "model_class": model.get("model_class") or "unavailable",
                    "method": model.get("method_label") or model.get("method") or "",
                    "method_key": model.get("method_key") or "",
                    "status": status_row["status"],
                    "reason": status_row.get("reason") or "",
                    "n_terms_kept": len(statuses),
                    "n_terms_with_overlap": sum(1 for r in statuses if r.get("overlap", 0) > 0),
                    "n_up_terms": len(up_terms),
                    "n_down_terms": len(down_terms),
                    "n_mixed_terms": sum(1 for r in statuses if r.get("direction") == "Mixed"),
                    "n_no_direction_terms": sum(1 for r in statuses if r.get("direction") in (None, "NA")),
                    "n_direction_conflicts": sum(1 for r in statuses if r.get("direction_conflict")),
                    "direction_consistency_mean": (
                        sum(overlaps) / len(overlaps) if overlaps else None
                    ),
                    "direction_consistency_median": (
                        (
                            overlaps[len(overlaps) // 2]
                            if len(overlaps) % 2 == 1
                            else (overlaps[len(overlaps) // 2 - 1] + overlaps[len(overlaps) // 2]) / 2
                        )
                        if overlaps
                        else None
                    ),
                    "overlap_fraction_mean": (
                        sum(ov_fracs) / len(ov_fracs) if ov_fracs else None
                    ),
                    "weighted_logfc_mean": sum(wpairs) / len(wpairs) if wpairs else None,
                    "top_up_term": up_terms[0]["term_id"] if up_terms else None,
                    "top_down_term": down_terms[0]["term_id"] if down_terms else None,
                    "n_de_selected": len(model.get("selected_de") or []),
                    "n_universe_genes": len(model.get("universe") or []),
                }
            )
        prov["id_space_status"] = (
            "compatible" if any_model_overlap else "unmatched_no_genes_in_model_universe"
        )
        prov["id_space_evidence"] = "; ".join(model_overlap_summary)
        if not any_model_overlap and coll.get("status") == "ok":
            prov["notes"] = list(prov.get("notes") or []) + [
                "no collection genes matched any selected model DE gene universe"
            ]

    # Cross-model term summary (per collection x term; models/methods explicit).
    cross_rows: list[dict[str, Any]] = []
    for set_cfg in normalized["sets"]:
        sid = set_cfg["id"]
        effective = set_cfg.get("models") or configured_slugs
        selected_models = [m for m in model_entries if m["slug"] in effective]
        terms_map: dict[str, list[tuple[dict[str, Any], dict[str, Any]]]] = {}
        for model_entry in selected_models:
            slug = model_entry["slug"]
            for row in profile_rows_by_set_model.get((sid, slug), []):
                terms_map.setdefault(row["term_id"], []).append((model_entry, row))
        if not terms_map:
            continue
        coll = collections[sid]
        prov = coll["provenance"]
        id_map = prov.get("id_mapping") if isinstance(prov.get("id_mapping"), dict) else {}
        ordered_terms = sorted(
            terms_map.items(),
            key=lambda item: (
                min(int(r["top_rank"]) for _, r in item[1]),
                item[0],
            ),
        )
        for term_id, entries in ordered_terms:
            entries_sorted = sorted(entries, key=lambda e: model_order_index.get(e[0]["slug"], 999))
            term_name = entries_sorted[0][1]["term_name"]
            namespace = entries_sorted[0][1]["namespace"]
            models_list = [e[0]["slug"] for e in entries_sorted]
            model_classes = [e[1]["model_class"] for e in entries_sorted]
            methods = [e[1]["method"] for e in entries_sorted]
            method_keys = [e[1]["method_key"] for e in entries_sorted]
            dirs = [e[1]["direction"] for e in entries_sorted]
            up_models = [e[0]["slug"] for e in entries_sorted if e[1]["direction"] == "Up"]
            down_models = [e[0]["slug"] for e in entries_sorted if e[1]["direction"] == "Down"]
            mixed_models = [e[0]["slug"] for e in entries_sorted if e[1]["direction"] == "Mixed"]
            na_models = [
                e[0]["slug"] for e in entries_sorted if e[1]["direction"] in (None, "NA")
            ]
            conflict = bool(up_models and down_models) or bool(mixed_models)
            if conflict:
                consensus = "conflict"
            elif len(entries_sorted) == 1:
                consensus = "single_model" if na_models == [] else "na"
            elif up_models and not down_models and not na_models:
                consensus = "consistent_up"
            elif down_models and not up_models and not na_models:
                consensus = "consistent_down"
            elif na_models:
                consensus = "partial_missing_direction"
            else:
                consensus = "conflict"
            padjs = [e[1]["padj"] for e in entries_sorted if e[1].get("padj") is not None]
            wl = [e[1]["weighted_logfc"] for e in entries_sorted if e[1].get("weighted_logfc") is not None]
            cross_rows.append(
                {
                    "collection_id": sid,
                    "collection_label": set_cfg["label"],
                    "collection_file": prov.get("collection_file"),
                    "collection_sha256": prov.get("collection_sha256"),
                    "source_sha256": ";".join(prov.get("source_sha256") or []),
                    "id_mapping_id": id_map.get("id") or "",
                    "id_mapping_status": id_map.get("status") or "",
                    "id_mapping_sha256": id_map.get("sha256") or "",
                    "term_id": term_id,
                    "term_name": term_name,
                    "namespace": namespace,
                    "n_models": len(entries_sorted),
                    "models": ";".join(models_list),
                    "model_classes": ";".join(model_classes),
                    "methods": ";".join(methods),
                    "method_keys": ";".join(method_keys),
                    "directions": ";".join(f"{m}:{d}" for m, d in zip(models_list, dirs)),
                    "direction_up_models": ";".join(up_models),
                    "direction_down_models": ";".join(down_models),
                    "direction_mixed_models": ";".join(mixed_models),
                    "direction_na_models": ";".join(na_models),
                    "direction_consensus": consensus,
                    "direction_conflict": conflict,
                    "consistent": (not conflict) and consensus in (
                        "consistent_up", "consistent_down", "single_model"
                    ),
                    "n_models_with_overlap": sum(1 for _, r in entries_sorted if r["overlap"] > 0),
                    "min_padj": min(padjs) if padjs else None,
                    "mean_weighted_logfc": (sum(wl) / len(wl)) if wl else None,
                    "top_rank_min": min(int(r["top_rank"]) for _, r in entries_sorted),
                    "status": "ok",
                    "reason": "",
                }
            )

    provenance_rows = []
    for set_cfg in normalized["sets"]:
        prov = collections[set_cfg["id"]]["provenance"]
        id_map = prov.get("id_mapping") if isinstance(prov.get("id_mapping"), dict) else {}
        provenance_rows.append(
            {
                "set_order": set_cfg["order"],
                "collection_id": set_cfg["id"],
                "collection_label": set_cfg["label"],
                "collection_kind": set_cfg.get("collection_kind") or prov.get("collection_kind") or "",
                "collection_source": prov.get("source") or "",
                "collection_file": prov.get("collection_file") or "",
                "collection_sha256": prov.get("collection_sha256") or "",
                "recorded_collection_sha256": prov.get("recorded_collection_sha256") or "",
                "collection_hash_status": prov.get("collection_hash_status") or "",
                "source_sha256": ";".join(prov.get("source_sha256") or []),
                "source_url": prov.get("source_url") or "",
                "release": prov.get("release") or "",
                "source_manifest": prov.get("source_manifest") or "",
                "annotation_manifest_status": prov.get("annotation_manifest_status") or "",
                "manifest_collection_status": prov.get("manifest_collection_status") or "",
                "n_terms_manifest": prov.get("n_terms_manifest"),
                "n_genes_manifest": prov.get("n_genes_manifest"),
                "n_pairs_manifest": prov.get("n_pairs_manifest"),
                "id_mapping_id": id_map.get("id") or "",
                "id_mapping_status": id_map.get("status") or "",
                "id_mapping_file": id_map.get("file") or "",
                "id_mapping_sha256": id_map.get("sha256") or "",
                "mapping_fraction": id_map.get("mapping_fraction"),
                "n_source_genes": id_map.get("n_source_genes"),
                "n_mapped_source_genes": id_map.get("n_mapped_source_genes"),
                "n_unmapped_source_genes": id_map.get("n_unmapped_source_genes"),
                "id_space": prov.get("id_space") or "",
                "id_space_status": prov.get("id_space_status") or "",
                "id_space_evidence": prov.get("id_space_evidence") or "",
                "provenance_status": prov.get("provenance_status") or "",
                "notes": "; ".join(prov.get("notes") or []),
            }
        )

    # Deterministic row ordering for cross-model and profile index.
    all_set_status_rows.sort(
        key=lambda r: (
            int(r.get("set_order") or 0),
            model_order_index.get(r.get("slug"), 999),
        )
    )
    profile_index_rows.sort(
        key=lambda r: (
            int(r.get("set_order") or 0),
            model_order_index.get(r.get("slug"), 999),
        )
    )
    all_direction_rows.sort(
        key=lambda r: (
            int(r.get("set_order") or 0),
            model_order_index.get(r.get("slug"), 999),
        )
    )
    all_summary_rows.sort(
        key=lambda r: (
            int(r.get("set_order") or 0),
            model_order_index.get(r.get("slug"), 999),
            int(r.get("top_rank") or 999999),
            str(r.get("term_id") or ""),
        )
    )
    all_top_rows.sort(
        key=lambda r: (
            int(r.get("set_order") or 0),
            model_order_index.get(r.get("slug"), 999),
            int(r.get("top_rank") or 999999),
            str(r.get("term_id") or ""),
        )
    )

    write_tsv("enrichment_summary.tsv", SUMMARY_TSV_COLUMNS, all_summary_rows)
    write_tsv("top_terms.tsv", TOP_TERMS_COLUMNS, all_top_rows)
    write_tsv("set_status.tsv", SET_STATUS_COLUMNS, all_set_status_rows)
    write_tsv("provenance.tsv", PROVENANCE_COLUMNS, provenance_rows)
    write_tsv("profile_index.tsv", PROFILE_INDEX_COLUMNS, profile_index_rows)
    write_tsv("direction_consistency.tsv", DIRECTION_SUMMARY_COLUMNS, all_direction_rows)
    write_tsv("cross_model_terms.tsv", CROSS_MODEL_COLUMNS, cross_rows)

    workbook_status = "disabled_by_config"
    workbook_rel = None
    if normalized.get("excel", True):
        workbook_rel = WORKBOOK_FILENAME
        _write_workbook(
            out_path / workbook_rel,
            all_summary_rows,
            all_top_rows,
            all_set_status_rows,
            provenance_rows,
            all_direction_rows,
            cross_rows,
            profile_index_rows,
            normalized,
        )
        generated_files.append(workbook_rel)
        workbook_status = "ok"

    # Overall status: ok / partial / empty; never silently claim ok with skipped sets.
    selected_statuses = [
        r["status"]
        for r in all_set_status_rows
        if r.get("status") != "skipped_model_not_selected"
    ]
    if all_summary_rows and all(s == "ok" for s in selected_statuses):
        overall_status = "ok"
        status_detail = f"{len(all_summary_rows)} term row(s) across {len(normalized['sets'])} set(s)"
    elif all_summary_rows:
        overall_status = "partial"
        bad = sorted({s for s in selected_statuses if s != "ok"})
        status_detail = (
            f"{len(all_summary_rows)} term row(s); explicit non-ok statuses: {', '.join(bad)}"
        )
    else:
        overall_status = "empty"
        status_detail = "no term rows produced (see set_status.tsv for explicit reasons)"

    model_parameters = {}
    for slug, model in resolved_models.items():
        model_parameters[slug] = {
            "name": model["name"],
            "slug": slug,
            "status": model["status"],
            "reason": model["reason"],
            "model_class": model["model_class"],
            "method": model["method"],
            "method_key": model["method_key"],
            "method_label": model["method_label"],
            "de_table": model["de_table"],
            "de_table_sha256": model["de_table_sha256"],
            "direction_effect": model["direction_effect"],
            "direction_source": model["direction_source"],
            "manifest_path": str(model["manifest_path"]),
            "manifest_sha256": model["manifest_sha256"],
            "n_genes": model["n_genes"],
            "n_selected_de": model["n_selected_de"],
            "selection_rule": model["selection_rule"],
        }

    # File hashes/sizes for generated files (manifest itself excluded).
    file_sizes = {}
    generated_files = list(dict.fromkeys(generated_files))
    for rel in generated_files:
        fp = out_path / rel
        if fp.is_file():
            file_sizes[rel] = fp.stat().st_size
    file_hashes = _dir_hash_files(out_path, generated_files)

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": STEP_ID,
        "status": overall_status,
        "status_detail": status_detail,
        "organism": org_code,
        "options": normalized,
        "parameters": {
            "padj_threshold": normalized["padj_threshold"],
            "lfc_threshold": normalized["lfc_threshold"],
            "min_ora_genes": normalized["min_ora_genes"],
            "ora_top_n": normalized["ora_top_n"],
            "min_set_size": normalized["min_set_size"],
            "max_set_size": normalized["max_set_size"],
            "top_terms": normalized["top_terms"],
            "excel": normalized["excel"],
            "profile": normalized["profile"],
            "ora_test": "one-sided hypergeometric survival P(X >= overlap)",
            "fdr_scope": "per model x per set (Benjamini-Hochberg over finite p-values)",
            "pvalue_weighting_definition": (
                "-log10(max(padj, pvalue_floor)); mode 'none' uses weight 1"
            ),
            "weighted_logfc_definition": (
                "sum(weight * log2FC) / sum(weight) over term genes in model universe "
                "with finite log2FC and finite weight"
            ),
            "profile_ordering_definition": {
                "sorted": "terms ordered by (padj, pvalue, term_id); NA values last",
                "clustered": (
                    "connected components of terms linked when pairwise Jaccard "
                    "gene-set overlap >= cluster_jaccard_threshold; clusters ordered by "
                    "best (padj, pvalue, term_id), terms within cluster sorted by the same key"
                ),
            },
            "direction_consistency_definition": "(de_up - de_down) / (de_up + de_down)",
            "descriptive_models": (
                "two_sample_log2fc_only models are explicitly skipped: no ORA p-values "
                "or profiles are fabricated"
            ),
        },
        "models": model_parameters,
        "sets": [
            {
                "order": set_cfg["order"],
                "id": set_cfg["id"],
                "label": set_cfg["label"],
                "models": set_cfg.get("models"),
                "models_selector": set_cfg.get("models_selector"),
                "min_set_size": set_cfg["min_set_size"],
                "max_set_size": set_cfg["max_set_size"],
                "top_terms": set_cfg["top_terms"],
                "profile": set_cfg["profile"],
                "provenance": collections[set_cfg["id"]]["provenance"],
                "statuses": [
                    {
                        "model": r.get("model"),
                        "slug": r.get("slug"),
                        "status": r.get("status"),
                        "reason": r.get("reason"),
                    }
                    for r in all_set_status_rows
                    if r.get("collection_id") == set_cfg["id"]
                ],
            }
            for set_cfg in normalized["sets"]
        ],
        "collections": {
            coll_id: coll["provenance"] for coll_id, coll in collections.items()
        },
        "inputs": {
            "annotation_manifest": {
                "path": (
                    f"{cache_rel}/annotation.manifest.json" if cache_rel else None
                ),
                "sha256": annotation_manifest_sha,
            },
            "collections": {
                coll_id: {
                    "file": coll["provenance"].get("collection_file"),
                    "sha256": coll["provenance"].get("collection_sha256"),
                    "hash_status": coll["provenance"].get("collection_hash_status"),
                    "source_sha256": coll["provenance"].get("source_sha256"),
                    "id_mapping": coll["provenance"].get("id_mapping"),
                    "provenance_status": coll["provenance"].get("provenance_status"),
                }
                for coll_id, coll in collections.items()
            },
            "modern_manifests": {
                slug: {
                    "path": str(model["manifest_path"]),
                    "sha256": model["manifest_sha256"],
                    "status": model["status"],
                    "reason": model["reason"],
                }
                for slug, model in resolved_models.items()
            },
        },
        "workbook": (
            {"file": workbook_rel, "status": workbook_status, "sha256": file_hashes.get(workbook_rel)}
            if workbook_rel
            else {"file": None, "status": workbook_status}
        ),
        "warnings": warnings,
        "files": generated_files,
        "file_sizes": file_sizes,
        "file_sha256": file_hashes,
    }
    write_json_atomic(out_path / MANIFEST_FILENAME, manifest)
    return {
        "manifest": manifest,
        "manifest_path": str(out_path / MANIFEST_FILENAME),
        "out_dir": str(out_path),
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _decode_b64_json(value: Any) -> Any:
    if value is None or str(value).strip() == "":
        return None
    raw = base64.b64decode(str(value).encode("ascii"))
    return json.loads(raw.decode("utf-8"))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True)
    ap.add_argument("--results-dir", default="results")
    ap.add_argument("--config", default=None)
    ap.add_argument("--plan", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--config-b64", default=None)
    ap.add_argument("--models-b64", default=None)
    ap.add_argument("--organism-b64", default=None)
    args = ap.parse_args(argv)
    try:
        config_obj = _decode_b64_json(args.config_b64)
        models = _decode_b64_json(args.models_b64)
        organism = _decode_b64_json(args.organism_b64)
        result = run_enrichment_summary(
            root=args.root,
            results_dir=args.results_dir,
            out_dir=args.out_dir,
            config_obj=config_obj,
            config_path=args.config,
            plan_path=args.plan,
            models=models,
            organism=organism,
        )
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    manifest = result["manifest"]
    print(
        f"Wrote {result['manifest_path']} (step={manifest['step']}, "
        f"status={manifest['status']}, files={len(manifest['files'])})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
