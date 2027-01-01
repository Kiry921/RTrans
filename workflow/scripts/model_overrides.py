"""Validated per-model configuration overrides with effective-config provenance.

Issue #92: ``model_overrides:`` is a declarative mapping keyed by configured
model slug (``models[].slug``).  Each model override is restricted to an
explicit whitelist of safe, model-scoped analysis/report keys.  Unknown model
slugs, unknown or non-overridable keys, wrong types/values and conflicting
combinations are rejected with actionable messages rather than silently
ignored.  Global inputs, samples/counts/resources/run-wide settings, step
flags, model design fields and cross-model settings are intentionally not
overridable.

Precedence (implemented explicitly and never mutating the caller's config):

    base config (top-level section) -> profile/registry defaults
        -> model_overrides[<slug>]

``resolve_model_overrides`` returns, for every configured model, the effective
whitelisted configuration, the diff against the base/profile-derived effective
configuration, applied overrides, canonical SHA-256 hashes, whitelist/version
metadata and validation warnings.  The same module is consumed by
``config_validation.py``, ``analysis_plan.py``, Snakemake rules
(``workflow/rules/common.smk``), the R/Python per-model steps and report
parameter writers so provenance is recorded consistently.

See ``docs/model_overrides.md`` for the whitelist, syntax examples, precedence,
non-overridable keys and provenance/hash semantics.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math

from step_registry import (
    MODERN_FEATURES,
    MODERN_FEATURES_DEFAULT,
)

WHITELIST_VERSION = 1

# Canonical defaults for whitelisted leaves.  They mirror the existing global
# consumers (step_registry/analysis_plan for modern_de, de_comparison.R for
# de_comparison, de_excel_lib.constants for de_excel) and are checked by tests.
DEFAULT_DE_COMPARISON_PADJ = 0.05
DEFAULT_DE_COMPARISON_LFC = 1.0
DEFAULT_DE_COMPARISON_MAX_UPSET = 20
DEFAULT_DE_COMPARISON_CONSENSUS_ENABLED = True
DEFAULT_DE_COMPARISON_CONSENSUS_MIN_METHODS = 2

DEFAULT_DE_EXCEL_TOP_N = [5000, 1000, 100, 50]
DEFAULT_DE_EXCEL_PADJ = 0.05
DEFAULT_DE_EXCEL_LFC = 1.0
DEFAULT_DE_EXCEL_MAX_FORMATTED_CELLS = 35000
DEFAULT_DE_EXCEL_COMPACT_VISUALS = False
DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_ROWS = 100
DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_COLUMNS = 50

FEATURES_ENUM = tuple(MODERN_FEATURES)

# Ordered whitelist of overridable dotted keys.  Each spec documents the exact
# type/range constraints enforced by the JSON schema and by this module.
WHITELIST = {
    "modern_de.features": {
        "type": "features",
        "default": list(MODERN_FEATURES_DEFAULT),
        "consumer": "modern_de DE/genesets/plots/manifest rules",
        "description": (
            "Enabled modern_de feature list for this model (list of unique "
            f"feature names from {', '.join(FEATURES_ENUM)})"
        ),
    },
    "modern_de.gene_sets": {
        "type": "gene_sets",
        "default": ["H"],
        "consumer": "modern_de gene-set stage/manifest",
        "description": (
            "Gene-set collections for this model: non-empty string "
            "(comma-separated) or non-empty list of unique collection names"
        ),
    },
    "de_comparison.padj_cutoff": {
        "type": "number",
        "exclusive_minimum": 0,
        "maximum": 1,
        "default": DEFAULT_DE_COMPARISON_PADJ,
        "consumer": "de_comparison step thresholds/manifest",
        "description": "de_comparison significance FDR threshold (> 0 and <= 1)",
    },
    "de_comparison.lfc_cutoff": {
        "type": "number",
        "exclusive_minimum": 0,
        "default": DEFAULT_DE_COMPARISON_LFC,
        "consumer": "de_comparison step thresholds/manifest",
        "description": "de_comparison |log2FC| threshold (> 0)",
    },
    "de_comparison.max_upset_intersections": {
        "type": "integer",
        "minimum": 1,
        "default": DEFAULT_DE_COMPARISON_MAX_UPSET,
        "consumer": "de_comparison UpSet plot/manifest",
        "description": "Maximum UpSet intersections plotted (integer >= 1)",
    },
    "de_comparison.consensus.enabled": {
        "type": "boolean",
        "default": DEFAULT_DE_COMPARISON_CONSENSUS_ENABLED,
        "consumer": "de_comparison consensus tables/manifest",
        "description": "Enable multi-method consensus evidence for this model",
    },
    "de_comparison.consensus.min_methods": {
        "type": "integer",
        "minimum": 1,
        "default": DEFAULT_DE_COMPARISON_CONSENSUS_MIN_METHODS,
        "consumer": "de_comparison consensus tables/manifest",
        "description": "Required same-direction significant methods k (integer >= 1)",
    },
    "de_comparison.consensus.padj_cutoff": {
        "type": "number",
        "exclusive_minimum": 0,
        "maximum": 1,
        "default": DEFAULT_DE_COMPARISON_PADJ,
        "consumer": "de_comparison consensus tables/manifest",
        "description": (
            "Consensus FDR threshold (> 0 and <= 1); defaults to "
            "de_comparison.padj_cutoff"
        ),
    },
    "de_comparison.consensus.lfc_cutoff": {
        "type": "number",
        "exclusive_minimum": 0,
        "default": DEFAULT_DE_COMPARISON_LFC,
        "consumer": "de_comparison consensus tables/manifest",
        "description": (
            "Consensus |log2FC| threshold (> 0); defaults to "
            "de_comparison.lfc_cutoff"
        ),
    },
    "de_excel.top_n": {
        "type": "integer_list",
        "default": list(DEFAULT_DE_EXCEL_TOP_N),
        "consumer": "de_excel workbook/manifest",
        "description": (
            "Requested Top-N sheets: non-empty list of unique positive integers"
        ),
    },
    "de_excel.padj_threshold": {
        "type": "number",
        "minimum": 0,
        "maximum": 1,
        "default": DEFAULT_DE_EXCEL_PADJ,
        "consumer": "de_excel workbook/manifest",
        "description": "Significance FDR threshold (finite number between 0 and 1)",
    },
    "de_excel.lfc_threshold": {
        "type": "number",
        "minimum": 0,
        "default": DEFAULT_DE_EXCEL_LFC,
        "consumer": "de_excel workbook/manifest",
        "description": "Significance |log2FC| threshold (finite number >= 0)",
    },
    "de_excel.max_genes": {
        "type": "nullable_integer",
        "minimum": 1,
        "default": None,
        "consumer": "de_excel workbook/manifest",
        "description": "Optional per-sheet row cap (positive integer or null)",
    },
    "de_excel.max_formatted_cells": {
        "type": "integer",
        "minimum": 0,
        "default": DEFAULT_DE_EXCEL_MAX_FORMATTED_CELLS,
        "consumer": "de_excel workbook/manifest",
        "description": "Cap on formatted cells (integer >= 0)",
    },
    "de_excel.compact_visuals": {
        "type": "boolean",
        "default": DEFAULT_DE_EXCEL_COMPACT_VISUALS,
        "consumer": "de_excel workbook/manifest",
        "description": "Enable compact sparkline/micro-heatmap visuals",
    },
    "de_excel.compact_visuals_max_rows": {
        "type": "integer",
        "minimum": 0,
        "default": DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_ROWS,
        "consumer": "de_excel workbook/manifest",
        "description": "Compact visual row safeguard (integer >= 0)",
    },
    "de_excel.compact_visuals_max_columns": {
        "type": "integer",
        "minimum": 0,
        "default": DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_COLUMNS,
        "consumer": "de_excel workbook/manifest",
        "description": "Compact heatmap column safeguard (integer >= 0)",
    },
}

OVERRIDE_SECTIONS = ("modern_de", "de_comparison", "de_excel")

# Explicit reasons for keys that must never be overridden per model.  These are
# rejected with a dedicated message (instead of a generic 'unknown key') so
# users know why the key is intentionally protected.
NON_OVERRIDABLE_REASONS = {
    # model design belongs in models[] and changes analysis semantics globally
    "formula": "model design key; edit models[].formula directly (not per-model overrides)",
    "coefficient": "model design key; edit models[].coefficient directly",
    "contrast": "model design key; edit models[].contrast directly",
    "reference_levels": "model design key; edit models[].reference_levels directly",
    "paired": "study/model design key; edit models[].paired or top-level paired directly",
    # global experiment/input/run-wide settings
    "species": "organism/global experiment setting",
    "organism": "organism/global experiment setting",
    "results_dir": "run-wide results path",
    "log_dir": "run-wide logs path",
    "parameters_file": "global legacy input workbook",
    "samples": "global sample table path",
    "annotations": "global annotation input",
    "analyses_groups": "global analysis-group input",
    "wgcna_groups": "global WGCNA-group input",
    "merge_samples_separator": "run-wide sample-name parsing setting",
    "counts": "global counts input/cache setting",
    "models": "model list/design definition",
    "steps": "run-wide step enable flags",
    "resources": "run-wide resource limits/threads",
    "preset": "run-wide step preset",
    "consistency": "global input consistency hashes",
    "locale": "run-wide report locale",
    "ui": "run-wide UI locale",
    "reports": "run-wide report presentation options (incl. locale)",
    "reporting": "run-wide reporting/redaction policy",
    "wikipathways": "global WikiPathways resource path",
    "cross_model": "cross-model study-wide settings",
    "merged_models": "cross-model merged-model settings",
    "dashboard": "study-wide dashboard options",
    "overview": "study-wide overview options",
    "publication": "study-wide publication materials",
    "run_manifest": "run-wide provenance manifest settings",
    "qc": "experiment-wide QC settings",
    "survival": "experiment-wide survival analysis configuration",
    "time_course": "experiment-wide time-course analysis configuration",
    "batch_sensitivity": "experiment-wide batch-sensitivity configuration",
    "advanced_clustering": "experiment-wide clustering configuration",
    "unwanted_variation": "experiment-wide UVF configuration",
    "gene_families": "study-wide gene-family settings",
    "gene_lookup": "study-wide gene lookup settings",
    "gene_panels": "study-wide gene-panel settings",
    "de_uncertainty": "study-wide advanced-step configuration",
    "enrichment_modules": "study-wide advanced-step configuration",
    "pathway_activity_de": "study-wide advanced-step configuration",
    "plant_annotation": "study-wide advanced-step configuration",
    "regulator_activity": "study-wide advanced-step configuration",
    "contrast_meta": "study-wide advanced-step configuration",
    "robustness": "study-wide advanced-step configuration",
    "isoform_dtu": "study-wide advanced-step configuration",
    "external_validation": "study-wide advanced-step configuration",
    "reporting_checklist": "study-wide advanced-step configuration",
    "wgcna": "study-wide WGCNA configuration",
    "excel_reports": "run-wide legacy Excel report toggle",
    "model_overrides": "override definitions themselves",
    # non-whitelisted nested keys with explicit model/cross-model semantics
    "de_excel.max_models": (
        "joint multi-model workbook limit (cross-model semantics); configure "
        "top-level de_excel.max_models instead"
    ),
    "de_excel.include_genes": (
        "gene selection affects joint and per-model workbooks consistently; "
        "configure top-level de_excel.include_genes instead"
    ),
    "de_excel.exclude_genes": (
        "gene exclusion affects joint and per-model workbooks consistently; "
        "configure top-level de_excel.exclude_genes instead"
    ),
    "de_excel.gene_order_file": (
        "file-path input protected from per-model overrides; configure "
        "top-level de_excel.gene_order_file instead"
    ),
    "de_excel.group_column": (
        "sample-metadata column protected from per-model overrides; configure "
        "top-level de_excel.group_column instead"
    ),
    "modern_de": None,  # section itself (only whitelisted keys inside)
    "de_comparison": None,
    "de_excel": None,
}

# Top-level categories documented as intentionally non-overridable.
PROTECTED_TOP_LEVEL_KEYS = tuple(
    sorted(
        k
        for k, reason in NON_OVERRIDABLE_REASONS.items()
        if "." not in k and reason and k not in OVERRIDE_SECTIONS
    )
)


def _canonical_json(obj) -> str:
    return json.dumps(
        obj,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        default=str,
    )


def sha256_json(obj) -> str:
    """Canonical SHA-256 of a JSON-serializable object."""
    return hashlib.sha256(_canonical_json(obj).encode("utf-8")).hexdigest()


WHITELIST_SHA256 = sha256_json(
    {
        "whitelist_version": WHITELIST_VERSION,
        "keys": {
            key: {
                "type": spec["type"],
                "exclusive_minimum": spec.get("exclusive_minimum"),
                "minimum": spec.get("minimum"),
                "maximum": spec.get("maximum"),
                "default": spec.get("default"),
            }
            for key, spec in WHITELIST.items()
        },
    }
)


class ModelOverridesError(ValueError):
    """Raised when model_overrides validation fails in strict mode."""


def _is_number(value) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _is_integer(value) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _value_kind(value) -> str:
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "boolean"
    if isinstance(value, int):
        return "integer"
    if isinstance(value, float):
        return "number"
    if isinstance(value, str):
        return "string"
    if isinstance(value, list):
        return "list"
    if isinstance(value, dict):
        return "mapping"
    return type(value).__name__


def _parse_gene_sets(raw):
    if isinstance(raw, str):
        raw = [x.strip() for x in raw.split(",")]
    if not isinstance(raw, list):
        return None
    out = []
    for item in raw:
        if not isinstance(item, str) or not item.strip():
            return None
        val = item.strip()
        if val in out:
            return None
        out.append(val)
    return out


def _validate_feature_list(value):
    if not isinstance(value, list):
        return None, (
            f"must be a list of feature names (one of: {', '.join(FEATURES_ENUM)}); "
            f"got {_value_kind(value)}"
        )
    if not value:
        return None, "must contain at least one feature name"
    seen = set()
    for item in value:
        if not isinstance(item, str) or not item.strip():
            return None, "entries must be non-empty feature-name strings"
        name = item.strip()
        if name not in FEATURES_ENUM:
            return None, (
                f"unknown feature {name!r}; allowed features: {', '.join(FEATURES_ENUM)}"
            )
        if name in seen:
            return None, f"duplicate feature {name!r}"
        seen.add(name)
    # Canonical registry order (same order as analysis_plan.resolve_modern_features).
    return [f for f in FEATURES_ENUM if f in seen], None


def _validate_leaf(key, spec, value):
    """Return ``(normalized_value, error_message)`` for one whitelisted leaf."""
    kind = spec["type"]
    if kind == "features":
        return _validate_feature_list(value)
    if kind == "gene_sets":
        parsed = _parse_gene_sets(value)
        if parsed is None or not parsed:
            return None, (
                "must be a non-empty string (comma-separated collection names) or "
                "a non-empty list of unique non-empty collection names"
            )
        return parsed, None
    if kind == "boolean":
        if not isinstance(value, bool):
            return None, f"must be a boolean; got {_value_kind(value)}"
        return value, None
    if kind == "integer":
        if not _is_integer(value):
            return None, f"must be an integer; got {_value_kind(value)}"
        minimum = spec.get("minimum")
        if minimum is not None and value < minimum:
            return None, f"must be >= {minimum}; got {value}"
        maximum = spec.get("maximum")
        if maximum is not None and value > maximum:
            return None, f"must be <= {maximum}; got {value}"
        return int(value), None
    if kind == "nullable_integer":
        if value is None:
            return None, None
        if not _is_integer(value):
            return None, f"must be an integer or null; got {_value_kind(value)}"
        minimum = spec.get("minimum")
        if minimum is not None and value < minimum:
            return None, f"must be >= {minimum} or null; got {value}"
        return int(value), None
    if kind == "number":
        if not _is_number(value):
            return None, f"must be a finite number; got {_value_kind(value)}"
        val = float(value)
        ex_min = spec.get("exclusive_minimum")
        if ex_min is not None and val <= ex_min:
            return None, f"must be > {ex_min}; got {value}"
        minimum = spec.get("minimum")
        if minimum is not None and val < minimum:
            return None, f"must be >= {minimum}; got {value}"
        maximum = spec.get("maximum")
        if maximum is not None and val > maximum:
            return None, f"must be <= {maximum}; got {value}"
        return val, None
    if kind == "integer_list":
        if not isinstance(value, list):
            return None, f"must be a non-empty list of positive integers; got {_value_kind(value)}"
        if not value:
            return None, "must be a non-empty list of positive integers"
        out = []
        seen = set()
        for item in value:
            if not _is_integer(item) or item < 1:
                return None, "entries must be positive integers (>= 1)"
            if item in seen:
                return None, f"duplicate value {item}"
            seen.add(item)
            out.append(int(item))
        return out, None
    return None, f"internal error: unsupported whitelist type {kind!r}"


def _validate_override_tree(slug, mapping, prefix, errors, normalized):
    """Validate one model override mapping recursively against the whitelist."""
    if not isinstance(mapping, dict):
        errors.append(
            f"model_overrides.{slug}.{prefix or '<root>'}: must be a mapping of "
            f"whitelisted keys; got {_value_kind(mapping)}"
        )
        return
    for key, value in mapping.items():
        if not isinstance(key, str) or not key.strip():
            errors.append(
                f"model_overrides.{slug}.{prefix or '<root>'}: keys must be non-empty strings"
            )
            continue
        dotted = f"{prefix}.{key}" if prefix else key
        if dotted in WHITELIST:
            norm, err = _validate_leaf(dotted, WHITELIST[dotted], value)
            if err:
                errors.append(f"model_overrides.{slug}.{dotted}: {err}")
            else:
                _set_nested(normalized, dotted, norm)
            continue
        # A nested object is allowed when at least one whitelisted leaf lives
        # below it (e.g. de_comparison.consensus).
        has_children = any(k.startswith(dotted + ".") for k in WHITELIST)
        if has_children:
            if not isinstance(value, dict):
                allowed = ", ".join(
                    sorted(k[len(dotted) + 1 :] for k in WHITELIST if k.startswith(dotted + "."))
                )
                errors.append(
                    f"model_overrides.{slug}.{dotted}: must be a mapping with whitelisted "
                    f"key(s): {allowed}; got {_value_kind(value)}"
                )
            else:
                _validate_override_tree(slug, value, dotted, errors, normalized)
            continue
        reason = NON_OVERRIDABLE_REASONS.get(dotted)
        if reason is None and "." not in dotted:
            reason = NON_OVERRIDABLE_REASONS.get(key)
        if reason:
            errors.append(
                f"model_overrides.{slug}.{dotted}: key is intentionally not overridable "
                f"({reason}); see docs/model_overrides.md"
            )
        else:
            if "." not in dotted:
                allowed = ", ".join(OVERRIDE_SECTIONS)
                errors.append(
                    f"model_overrides.{slug}.{dotted}: unknown override section/key; "
                    f"allowed sections: {allowed} (see docs/model_overrides.md)"
                )
            else:
                section = dotted.split(".", 1)[0]
                prefix_keys = sorted(k for k in WHITELIST if k.startswith(section + "."))
                allowed = ", ".join(k[len(section) + 1 :] for k in prefix_keys)
                errors.append(
                    f"model_overrides.{slug}.{dotted}: key is not in the model_overrides "
                    f"whitelist; allowed keys in `{section}`: {allowed}"
                )


def _set_nested(mapping, dotted, value):
    parts = dotted.split(".")
    node = mapping
    for part in parts[:-1]:
        node = node.setdefault(part, {})
    node[parts[-1]] = copy.deepcopy(value)


def _get_nested(mapping, dotted, default=None):
    node = mapping
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            return default
        node = node[part]
    return node


def _flatten(mapping, prefix=""):
    out = {}
    if not isinstance(mapping, dict):
        return out
    for key in sorted(mapping):
        value = mapping[key]
        dotted = f"{prefix}.{key}" if prefix else key
        if dotted in WHITELIST:
            out[dotted] = copy.deepcopy(value)
        elif isinstance(value, dict):
            if not value:
                out[dotted] = {}
            else:
                out.update(_flatten(value, dotted))
        else:
            out[dotted] = copy.deepcopy(value)
    return out


def _normalized_override_model(mapping):
    """Return a deterministically ordered copy of a normalized override mapping."""
    if not isinstance(mapping, dict):
        return {}
    out = {}
    for key in sorted(mapping):
        value = mapping[key]
        if isinstance(value, dict):
            child = _normalized_override_model(value)
            if child:
                out[key] = child
        else:
            out[key] = copy.deepcopy(value)
    return out


def _base_modern_features(cfg):
    md = cfg.get("modern_de") if isinstance(cfg, dict) else {}
    if not isinstance(md, dict):
        md = {}
    raw = md.get("features", list(MODERN_FEATURES_DEFAULT))
    if isinstance(raw, str):
        raw = [f.strip() for f in raw.split(",") if f.strip()]
    if raw is None:
        raw = list(MODERN_FEATURES_DEFAULT)
    if not isinstance(raw, list):
        raw = []
    names = {str(f).strip() for f in raw if isinstance(f, str) and f.strip()}
    return [f for f in MODERN_FEATURES if f in names]


def _base_modern_gene_sets(cfg, profile=None):
    md = cfg.get("modern_de") if isinstance(cfg, dict) else {}
    if not isinstance(md, dict):
        md = {}
    raw = md.get("gene_sets", ["H"])
    if isinstance(raw, str):
        raw = [g.strip() for g in raw.split(",") if g.strip()]
    if raw is None:
        raw = []
    gs = [str(g) for g in raw] if isinstance(raw, list) else []
    if isinstance(profile, dict) and not bool(profile.get("msigdb", False)):
        if gs and not set(gs).issubset({"H"}):
            return gs
        prof_gs = profile.get("gene_sets", []) or []
        return [str(g) for g in prof_gs]
    return gs


def _base_de_comparison(cfg):
    raw = cfg.get("de_comparison") if isinstance(cfg, dict) else {}
    if not isinstance(raw, dict):
        raw = {}
    padj_raw = raw.get("padj_cutoff", DEFAULT_DE_COMPARISON_PADJ)
    padj = DEFAULT_DE_COMPARISON_PADJ if padj_raw is None else float(padj_raw)
    lfc_raw = raw.get("lfc_cutoff", DEFAULT_DE_COMPARISON_LFC)
    lfc = DEFAULT_DE_COMPARISON_LFC if lfc_raw is None else float(lfc_raw)
    mx_raw = raw.get("max_upset_intersections", DEFAULT_DE_COMPARISON_MAX_UPSET)
    mx = DEFAULT_DE_COMPARISON_MAX_UPSET if mx_raw is None else int(mx_raw)
    cons = raw.get("consensus") if isinstance(raw.get("consensus"), dict) else {}
    enabled_raw = cons.get("enabled", DEFAULT_DE_COMPARISON_CONSENSUS_ENABLED)
    enabled = DEFAULT_DE_COMPARISON_CONSENSUS_ENABLED if enabled_raw is None else bool(enabled_raw)
    min_raw = cons.get("min_methods", DEFAULT_DE_COMPARISON_CONSENSUS_MIN_METHODS)
    min_methods = (
        DEFAULT_DE_COMPARISON_CONSENSUS_MIN_METHODS if min_raw is None else int(min_raw)
    )
    cpadj_raw = cons.get("padj_cutoff", padj)
    cpadj = padj if cpadj_raw is None else float(cpadj_raw)
    clfc_raw = cons.get("lfc_cutoff", lfc)
    clfc = lfc if clfc_raw is None else float(clfc_raw)
    return {
        "padj_cutoff": padj,
        "lfc_cutoff": lfc,
        "max_upset_intersections": mx,
        "consensus": {
            "enabled": enabled,
            "min_methods": min_methods,
            "padj_cutoff": cpadj,
            "lfc_cutoff": clfc,
        },
    }


def _base_de_excel(cfg):
    raw = cfg.get("de_excel") if isinstance(cfg, dict) else {}
    if not isinstance(raw, dict):
        raw = {}
    top_raw = raw.get("top_n", list(DEFAULT_DE_EXCEL_TOP_N))
    if isinstance(top_raw, str):
        top_raw = [x.strip() for x in top_raw.split(",") if x.strip()]
        try:
            top_raw = [int(x) for x in top_raw]
        except Exception:
            top_raw = list(DEFAULT_DE_EXCEL_TOP_N)
    if not isinstance(top_raw, list):
        top_raw = list(DEFAULT_DE_EXCEL_TOP_N)
    top_n = [int(x) for x in top_raw]
    padj_raw = raw.get("padj_threshold", DEFAULT_DE_EXCEL_PADJ)
    padj = DEFAULT_DE_EXCEL_PADJ if padj_raw is None else float(padj_raw)
    lfc_raw = raw.get("lfc_threshold", DEFAULT_DE_EXCEL_LFC)
    lfc = DEFAULT_DE_EXCEL_LFC if lfc_raw is None else float(lfc_raw)
    max_genes_raw = raw.get("max_genes")
    max_genes = None if max_genes_raw is None else int(max_genes_raw)
    max_cells_raw = raw.get("max_formatted_cells", DEFAULT_DE_EXCEL_MAX_FORMATTED_CELLS)
    max_cells = (
        DEFAULT_DE_EXCEL_MAX_FORMATTED_CELLS if max_cells_raw is None else int(max_cells_raw)
    )
    compact_raw = raw.get("compact_visuals", DEFAULT_DE_EXCEL_COMPACT_VISUALS)
    compact = DEFAULT_DE_EXCEL_COMPACT_VISUALS if compact_raw is None else bool(compact_raw)
    rows_raw = raw.get(
        "compact_visuals_max_rows", DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_ROWS
    )
    rows = (
        DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_ROWS if rows_raw is None else int(rows_raw)
    )
    cols_raw = raw.get(
        "compact_visuals_max_columns", DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_COLUMNS
    )
    cols = (
        DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_COLUMNS if cols_raw is None else int(cols_raw)
    )
    return {
        "top_n": top_n,
        "padj_threshold": padj,
        "lfc_threshold": lfc,
        "max_genes": max_genes,
        "max_formatted_cells": max_cells,
        "compact_visuals": compact,
        "compact_visuals_max_rows": rows,
        "compact_visuals_max_columns": cols,
    }


def base_effective_config(cfg, *, profile=None):
    """Base/profile/registry-derived effective whitelisted configuration."""
    return {
        "modern_de": {
            "features": _base_modern_features(cfg),
            "gene_sets": _base_modern_gene_sets(cfg, profile),
        },
        "de_comparison": _base_de_comparison(cfg),
        "de_excel": _base_de_excel(cfg),
    }


def _apply_flat(base, applied):
    out = copy.deepcopy(base)
    for dotted, value in sorted(applied.items()):
        _set_nested(out, dotted, copy.deepcopy(value))
    return out


def _diff_effective(base, effective):
    diff = {}
    base_flat = _flatten(base)
    eff_flat = _flatten(effective)
    for key in sorted(WHITELIST):
        base_val = _get_nested(base, key, base_flat.get(key))
        eff_val = _get_nested(effective, key, eff_flat.get(key))
        if base_val != eff_val:
            diff[key] = {
                "base": copy.deepcopy(base_val),
                "effective": copy.deepcopy(eff_val),
            }
    return diff


def _config_model_slugs(config):
    models = config.get("models") if isinstance(config, dict) else None
    if not isinstance(models, list):
        return []
    slugs = []
    for m in models:
        if isinstance(m, dict):
            slug = m.get("slug")
            if isinstance(slug, str) and slug.strip():
                slugs.append(slug.strip())
    return slugs


def validate_model_overrides(config, *, models=None):
    """Validate ``config['model_overrides']`` against the whitelist.

    Returns ``(normalized_overrides, errors, warnings, configured)`` where
    ``normalized_overrides`` maps model slug -> nested normalized override
    mapping (only for models with entries).  ``configured`` is False when the
    key is absent, null or an empty mapping (explicit no-op).
    """
    errors = []
    warnings = []
    if not isinstance(config, dict):
        return {}, errors, warnings, False
    if "model_overrides" not in config:
        return {}, errors, warnings, False
    raw = config.get("model_overrides")
    if raw is None:
        return {}, errors, warnings, False
    if not isinstance(raw, dict):
        errors.append(
            "`model_overrides` must be a mapping keyed by configured model slug "
            f"(slug -> whitelisted keys); got {_value_kind(raw)}"
        )
        return {}, errors, warnings, False
    if not raw:
        return {}, errors, warnings, False

    if models is None:
        models = config.get("models") if isinstance(config.get("models"), list) else []
    model_entries = [m for m in models if isinstance(m, dict)]
    known_slugs = _config_model_slugs({"models": model_entries})
    slug_to_name = {
        str(m.get("slug")).strip(): str(m.get("name", "")).strip()
        for m in model_entries
        if isinstance(m.get("slug"), str) and str(m.get("slug")).strip()
    }
    name_to_slug = {
        name: slug for slug, name in slug_to_name.items() if name
    }

    normalized_models = {}
    for slug, model_map in raw.items():
        if not isinstance(slug, str) or not slug.strip():
            errors.append(
                "`model_overrides` keys must be non-empty model slugs matching `models[].slug`"
            )
            continue
        slug = slug.strip()
        if slug not in known_slugs:
            if slug in name_to_slug:
                errors.append(
                    f"model_overrides.{slug}: model_overrides keys must be model slugs, "
                    f"not model names; use {name_to_slug[slug]!r} for model {slug!r}"
                )
            else:
                known = ", ".join(known_slugs) if known_slugs else "<none configured>"
                errors.append(
                    f"model_overrides.{slug}: unknown model slug {slug!r}; "
                    f"configured model slugs: {known}"
                )
            continue
        if not isinstance(model_map, dict):
            errors.append(
                f"model_overrides.{slug}: must be a mapping of whitelisted sections/keys; "
                f"got {_value_kind(model_map)}"
            )
            continue
        if not model_map:
            warnings.append(
                {
                    "code": "empty_model_override",
                    "component": "model_overrides",
                    "model": slug,
                    "message": (
                        f"model_overrides.{slug} is an empty mapping; it has no effect "
                        "(base configuration applies unchanged)"
                    ),
                }
            )
        normalized = {}
        _validate_override_tree(slug, model_map, "", errors, normalized)
        if normalized:
            normalized_models[slug] = _normalized_override_model(normalized)
        elif not model_map:
            normalized_models[slug] = {}

    # Range/conflict checks that depend on effective values.
    if not errors:
        base = base_effective_config(config)
        for slug, overrides in normalized_models.items():
            applied = _flatten(overrides)
            if not applied:
                continue
            effective = _apply_flat(base, applied)
            de_comp = effective.get("de_comparison") or {}
            consensus = de_comp.get("consensus") or {}
            consent_override_keys = [
                k
                for k in applied
                if k.startswith("de_comparison.consensus.")
                and k != "de_comparison.consensus.enabled"
            ]
            if consensus.get("enabled") is False and consent_override_keys:
                warnings.append(
                    {
                        "code": "consensus_disabled_threshold_override",
                        "component": "model_overrides",
                        "model": slug,
                        "keys": sorted(consent_override_keys),
                        "message": (
                            f"model_overrides.{slug}: de_comparison.consensus.enabled "
                            "is false, so consensus threshold override(s) "
                            f"{', '.join(sorted(consent_override_keys))} are recorded "
                            "but have no effect"
                        ),
                    }
                )
            de_excel = effective.get("de_excel") or {}
            max_genes = de_excel.get("max_genes")
            top_n = de_excel.get("top_n") or []
            if (
                ("de_excel.max_genes" in applied or "de_excel.top_n" in applied)
                and max_genes is not None
            ):
                capped = [n for n in top_n if n > max_genes]
                if capped:
                    warnings.append(
                        {
                            "code": "top_n_capped_by_max_genes",
                            "component": "model_overrides",
                            "model": slug,
                            "message": (
                                f"model_overrides.{slug}: de_excel.top_n values "
                                f"{capped} exceed max_genes={max_genes} and will be "
                                "capped in the workbook (recorded in manifest)"
                            ),
                        }
                    )
            if "de_excel.padj_threshold" in applied and (
                de_excel.get("padj_threshold") == 0
            ):
                warnings.append(
                    {
                        "code": "padj_threshold_zero",
                        "component": "model_overrides",
                        "model": slug,
                        "message": (
                            f"model_overrides.{slug}: de_excel.padj_threshold=0 is "
                            "valid but no finite padj < 0 can pass significance; "
                            "the model workbook will report no significant genes"
                        ),
                    }
                )
    return normalized_models, errors, warnings, bool(raw)


def resolve_model_overrides(config, *, profile=None, strict=True):
    """Resolve effective per-model configuration and provenance.

    Never mutates ``config``.  Returns a resolution dictionary::

        {
          "configured": bool,
          "whitelist_version": int,
          "whitelist_sha256": str,
          "whitelist_keys": [...],
          "models": {
            slug: {
              "configured": True,
              "model": slug,
              "whitelist_version": int,
              "whitelist_sha256": str,
              "overrides": {...},           # normalized nested overrides
              "applied_overrides": {...},   # flat dotted key -> value
              "effective_config": {...},    # full whitelisted effective config
              "base_config": {...},
              "diff": {key: {base, effective}},
              "changed_keys": [...],
              "effective_config_sha256": str,
              "base_config_sha256": str,
              "override_sha256": str | None,
              "provenance_sha256": str,
              "warnings": [...],
            },
          },
          "errors": [...],
          "warnings": [...],
        }
    """
    normalized, errors, warnings, configured = validate_model_overrides(config)
    if errors and strict:
        raise ModelOverridesError(
            "Invalid model_overrides configuration:\n  - " + "\n  - ".join(errors)
        )
    resolution = {
        "configured": configured,
        "whitelist_version": WHITELIST_VERSION,
        "whitelist_sha256": WHITELIST_SHA256,
        "whitelist_keys": sorted(WHITELIST),
        "models": {},
        "errors": list(errors),
        "warnings": list(warnings),
    }
    if not configured or errors:
        return resolution

    base = base_effective_config(config, profile=profile)
    base_sha = sha256_json(base)
    slugs = _config_model_slugs(config)
    # Include every configured model (empty diff for models without overrides)
    # so per-model provenance is complete and auditable.
    for slug in slugs:
        overrides = copy.deepcopy(normalized.get(slug, {}))
        applied = _flatten(overrides)
        effective = _apply_flat(base, applied)
        diff = _diff_effective(base, effective)
        model_warnings = [
            copy.deepcopy(w)
            for w in warnings
            if not isinstance(w, dict) or w.get("model") in (None, slug)
        ]
        meta = {
            "configured": True,
            "model": slug,
            "whitelist_version": WHITELIST_VERSION,
            "whitelist_sha256": WHITELIST_SHA256,
            "overrides": overrides,
            "applied_overrides": applied,
            "effective_config": effective,
            "base_config": base,
            "diff": diff,
            "changed_keys": sorted(diff),
            "effective_config_sha256": sha256_json(effective),
            "base_config_sha256": base_sha,
            "override_sha256": sha256_json(overrides) if overrides else None,
            "provenance_sha256": sha256_json(
                {
                    "whitelist_version": WHITELIST_VERSION,
                    "effective_config": effective,
                    "applied_overrides": applied,
                }
            ),
            "warnings": model_warnings,
        }
        resolution["models"][slug] = meta
    return resolution


def resolution_summary(resolution, *, include_whitelist=False):
    """Compact resolution metadata for plan/report/joint manifests."""
    if not isinstance(resolution, dict) or not resolution.get("configured"):
        return None
    models = {}
    for slug, meta in sorted((resolution.get("models") or {}).items()):
        models[slug] = {
            k: copy.deepcopy(v)
            for k, v in meta.items()
            if k not in ("base_config",)
        }
    out = {
        "configured": True,
        "whitelist_version": resolution.get("whitelist_version", WHITELIST_VERSION),
        "whitelist_sha256": resolution.get("whitelist_sha256", WHITELIST_SHA256),
        "models": models,
        "warnings": copy.deepcopy(resolution.get("warnings") or []),
    }
    if include_whitelist:
        out["whitelist"] = list(sorted(WHITELIST))
    return out


def model_metadata(resolution, slug):
    """Compact per-model provenance metadata (None when not configured)."""
    if not isinstance(resolution, dict) or not resolution.get("configured"):
        return None
    meta = (resolution.get("models") or {}).get(str(slug))
    if not isinstance(meta, dict):
        return None
    return {
        k: copy.deepcopy(v)
        for k, v in meta.items()
        if k not in ("base_config",)
    }


def _validation_or_raise(config):
    resolution = resolve_model_overrides(config, strict=False)
    if resolution.get("errors"):
        raise ModelOverridesError(
            "Invalid model_overrides configuration:\n  - "
            + "\n  - ".join(resolution["errors"])
        )
    return resolution


def effective_model_section(config, slug, section, *, profile=None, resolution=None):
    """Deep-copied effective raw section (``base`` deep-merged with overrides).

    Only whitelisted keys are overridden; the caller's ``config`` is never
    mutated.  For ``modern_de`` use :func:`effective_modern_de_settings` to get
    profile/registry-resolved features/gene_sets.
    """
    if section not in OVERRIDE_SECTIONS:
        raise ValueError(f"unsupported model override section: {section!r}")
    if resolution is None:
        resolution = _validation_or_raise(config)
    base_raw = config.get(section) if isinstance(config, dict) else {}
    base_raw = copy.deepcopy(base_raw) if isinstance(base_raw, dict) else {}
    if resolution.get("configured"):
        raw_overrides, _errors, _warnings, _configured = validate_model_overrides(config)
        model_overrides_map = raw_overrides.get(str(slug), {})
        if isinstance(model_overrides_map, dict) and isinstance(
            model_overrides_map.get(section), dict
        ):
            base_raw = _deep_merge(base_raw, copy.deepcopy(model_overrides_map[section]))
    return base_raw


def _deep_merge(base, override):
    if not isinstance(base, dict) or not isinstance(override, dict):
        return copy.deepcopy(override)
    out = copy.deepcopy(base)
    for key, value in override.items():
        if key in out and isinstance(out[key], dict) and isinstance(value, dict):
            out[key] = _deep_merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def effective_modern_de_settings(config, slug, *, profile=None, resolution=None):
    """Return effective ``modern_de`` features/gene_sets for one model."""
    if resolution is None:
        resolution = _validation_or_raise(config)
    if resolution.get("configured"):
        meta = (resolution.get("models") or {}).get(str(slug))
        if isinstance(meta, dict):
            md = (meta.get("effective_config") or {}).get("modern_de") or {}
            return {
                "features": list(md.get("features") or []),
                "gene_sets": list(md.get("gene_sets") or []),
            }
    return {
        "features": _base_modern_features(config),
        "gene_sets": _base_modern_gene_sets(config, profile),
    }


__all__ = [
    "DEFAULT_DE_COMPARISON_CONSENSUS_ENABLED",
    "DEFAULT_DE_COMPARISON_CONSENSUS_MIN_METHODS",
    "DEFAULT_DE_COMPARISON_LFC",
    "DEFAULT_DE_COMPARISON_MAX_UPSET",
    "DEFAULT_DE_COMPARISON_PADJ",
    "DEFAULT_DE_EXCEL_COMPACT_VISUALS",
    "DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_COLUMNS",
    "DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_ROWS",
    "DEFAULT_DE_EXCEL_LFC",
    "DEFAULT_DE_EXCEL_MAX_FORMATTED_CELLS",
    "DEFAULT_DE_EXCEL_PADJ",
    "DEFAULT_DE_EXCEL_TOP_N",
    "FEATURES_ENUM",
    "NON_OVERRIDABLE_REASONS",
    "OVERRIDE_SECTIONS",
    "PROTECTED_TOP_LEVEL_KEYS",
    "WHITELIST",
    "WHITELIST_SHA256",
    "WHITELIST_VERSION",
    "ModelOverridesError",
    "base_effective_config",
    "effective_model_section",
    "effective_modern_de_settings",
    "model_metadata",
    "resolution_summary",
    "resolve_model_overrides",
    "sha256_json",
    "validate_model_overrides",
]
