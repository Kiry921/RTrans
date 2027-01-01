"""Canonical DE method registry accessor for Python consumers (issue #75).

The single source of truth is ``de_method_registry.json`` next to this module.
Python modules must derive DE method keys, output files, labels, priority order
and column policy from this accessor instead of keeping local hard-coded lists.
R consumers use the sibling accessor ``de_method_registry.R`` which reads the
same JSON file; neither language keeps an independently maintained list.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

REGISTRY_FILENAME = "de_method_registry.json"
REGISTRY_PATH = Path(__file__).resolve().parent / REGISTRY_FILENAME

_CACHE: dict[str, Any] | None = None


def registry_path() -> Path:
    return REGISTRY_PATH


def load_registry(*, refresh: bool = False) -> dict[str, Any]:
    """Load and validate the canonical DE method registry JSON."""
    global _CACHE
    if _CACHE is not None and not refresh:
        return _CACHE
    payload = json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"DE method registry {REGISTRY_PATH} is not a JSON object")
    methods = payload.get("methods")
    if not isinstance(methods, dict) or not methods:
        raise ValueError(f"DE method registry {REGISTRY_PATH} has no methods mapping")
    for key, spec in methods.items():
        if not isinstance(spec, dict):
            raise ValueError(f"DE method registry entry {key!r} is not an object")
        if spec.get("key") != key:
            raise ValueError(
                f"DE method registry entry key mismatch: mapping key {key!r}, key field {spec.get('key')!r}"
            )
    _CACHE = payload
    return payload


def refresh_registry() -> dict[str, Any]:
    """Reload the registry from disk (used by tests after temp edits)."""
    return load_registry(refresh=True)


def method_specs() -> dict[str, dict[str, Any]]:
    """Return method specifications in canonical registry/priority order."""
    reg = load_registry()
    items = list(reg["methods"].items())
    items.sort(key=_registry_sort_key)
    return {key: spec for key, spec in items}


def _registry_sort_key(item: tuple[str, dict[str, Any]]) -> tuple[int, int, str]:
    key, spec = item
    priority = spec.get("priority")
    if isinstance(priority, (int, float)) and not isinstance(priority, bool):
        return (0, int(priority), key)
    return (1, 0, key)


def method_keys(*, inferential: bool | None = None, include_descriptive: bool = True) -> list[str]:
    out: list[str] = []
    for key, spec in method_specs().items():
        is_inf = bool(spec.get("inferential"))
        if is_inf is not None and inferential is not None and is_inf != inferential:
            continue
        if not include_descriptive and spec.get("descriptive"):
            continue
        out.append(key)
    return out


def inferential_keys(*, primary_only: bool = False) -> list[str]:
    out: list[str] = []
    for key in method_keys(inferential=True):
        spec = method_specs()[key]
        if primary_only and not spec.get("primary_candidate"):
            continue
        out.append(key)
    return out


def descriptive_keys() -> list[str]:
    return method_keys(inferential=False, include_descriptive=True)


def get_method(key: str) -> dict[str, Any]:
    spec = method_specs().get(key)
    if spec is None:
        raise KeyError(f"Unknown DE method key {key!r} (see {REGISTRY_FILENAME})")
    return spec


def maybe_get_method(key: str) -> dict[str, Any] | None:
    return method_specs().get(key)


def method_by_file(output_file: str) -> dict[str, Any] | None:
    normalized = str(output_file or "").replace("\\", "/").rsplit("/", 1)[-1]
    for spec in method_specs().values():
        if spec.get("output_file") == normalized:
            return spec
    return None


def label_for(key: str, default: str | None = None) -> str | None:
    spec = method_specs().get(key)
    if spec is None:
        return default
    return str(spec.get("label"))


def output_file_for(key: str, default: str | None = None) -> str | None:
    spec = method_specs().get(key)
    if spec is None:
        return default
    return str(spec.get("output_file"))


def priority_for(key: str) -> int:
    spec = method_specs().get(key)
    if spec is None:
        return 999
    priority = spec.get("priority")
    if isinstance(priority, (int, float)) and not isinstance(priority, bool):
        return int(priority)
    return 999


def priority_map() -> dict[str, int]:
    out: dict[str, int] = {}
    for key, spec in method_specs().items():
        priority = spec.get("priority")
        if isinstance(priority, (int, float)) and not isinstance(priority, bool):
            out[key] = int(priority)
    return out


def feature_for(key: str) -> str | None:
    spec = method_specs().get(key)
    if spec is None:
        return None
    return spec.get("feature")


def primary_keys() -> list[str]:
    return inferential_keys(primary_only=True)


def correlation_file_table() -> dict[str, str]:
    return {
        str(spec.get("output_file")): key
        for key, spec in correlation_method_specs().items()
        if spec.get("output_file")
    }


def consumer_method_keys(consumer: str) -> list[str]:
    """Return the registry-defined method subset for a consumer/output contract."""
    reg = load_registry()
    subsets = reg.get("consumer_method_keys") or {}
    keys = subsets.get(consumer)
    if not isinstance(keys, list) or not keys:
        raise KeyError(f"DE method registry has no consumer subset {consumer!r}")
    known = method_specs()
    missing = [k for k in keys if k not in known]
    if missing:
        raise KeyError(
            f"DE method registry consumer subset {consumer!r} references unknown method(s): {missing}"
        )
    return [str(k) for k in keys]


def correlation_method_specs() -> dict[str, dict[str, Any]]:
    """Return correlation-test method metadata keyed by canonical method key.

    Correlation methods are kept in a dedicated registry section because their
    effect is a correlation coefficient r (``corr_r``), not a log2 fold change;
    they must never be mixed into the log2FC-oriented ``methods`` list.
    """
    reg = load_registry()
    methods = reg.get("correlation_methods")
    if not isinstance(methods, dict):
        return {}
    for key, spec in methods.items():
        if not isinstance(spec, dict):
            raise ValueError(f"DE method registry correlation entry {key!r} is not an object")
        if spec.get("key") != key:
            raise ValueError(
                "DE method registry correlation entry key mismatch: "
                f"mapping key {key!r}, key field {spec.get('key')!r}"
            )
    return methods


def correlation_method_keys() -> list[str]:
    return list(correlation_method_specs().keys())


def correlation_key_for_variant(variant: str) -> str:
    variant = str(variant or "").strip().lower()
    for key, spec in correlation_method_specs().items():
        if str(spec.get("variant") or "").lower() == variant:
            return key
    raise KeyError(f"Unknown correlation method variant {variant!r} (see {REGISTRY_FILENAME})")


def correlation_variant_for_key(key: str) -> str | None:
    spec = correlation_method_specs().get(str(key or ""))
    if not spec:
        return None
    variant = spec.get("variant")
    return str(variant) if variant is not None else None


def is_correlation_key(key: str) -> bool:
    return str(key or "") in correlation_method_specs()


def get_correlation_method(key: str) -> dict[str, Any]:
    spec = correlation_method_specs().get(str(key or ""))
    if spec is None:
        raise KeyError(f"Unknown correlation method key {key!r} (see {REGISTRY_FILENAME})")
    return spec


def method_for_run_token(token: str) -> dict[str, Any] | None:
    """Find the highest-priority method for a manifest de_methods_run token."""
    token = str(token or "").strip().lower()
    if not token:
        return None
    for spec in method_specs().values():
        if str(spec.get("run_token") or "").lower() == token:
            return spec
    for spec in method_specs().values():
        if str(spec.get("feature") or "").lower() == token:
            return spec
    return None


def methods_running_token(token: str) -> list[dict[str, Any]]:
    """All methods whose feature/run_token matches a manifest run token."""
    token = str(token or "").strip().lower()
    if not token:
        return []
    return [
        spec
        for spec in method_specs().values()
        if str(spec.get("run_token") or "").lower() == token
        or str(spec.get("feature") or "").lower() == token
    ]


def sheet_name_for(key: str, default: str | None = None) -> str:
    spec = method_specs().get(key)
    if spec is None or not spec.get("sheet_name"):
        return default if default is not None else f"DE_{key}"[:31]
    return str(spec["sheet_name"])


def _flatten(spec: dict[str, Any]) -> dict[str, Any]:
    """Flatten registry entry into legacy boundary-key names used by consumers."""
    flat = dict(spec)
    flat["file"] = spec.get("output_file")
    flat["table_file"] = spec.get("output_file")
    flat["lfc_column"] = spec.get("effect_column")
    flat["padj_column"] = spec.get("padj_column")
    flat["threshold_lfc_column"] = spec.get("threshold_effect_column") or spec.get("effect_column")
    flat["stat_column"] = spec.get("stat_column")
    return flat


def legacy_method_specs() -> dict[str, dict[str, Any]]:
    """Mapping compatible with compare_runs.METHOD_SPECS / dashboard specs."""
    out: dict[str, dict[str, Any]] = {}
    for key, spec in method_specs().items():
        flat = _flatten(spec)
        flat["inferential"] = bool(spec.get("inferential"))
        flat["descriptive"] = bool(spec.get("descriptive"))
        out[key] = flat
    return out


def dashboard_method_specs() -> list[dict[str, Any]]:
    """Ordered dashboard method specs derived from the registry."""
    out: list[dict[str, Any]] = []
    for spec in method_specs().values():
        out.append(
            {
                "key": spec["key"],
                "file": spec["output_file"],
                "label": spec["label"],
                "family": spec["family"],
                "feature": spec["feature"],
                "inferential": bool(spec["inferential"]),
                "lfc_candidates": tuple(spec.get("effect_columns") or [spec["effect_column"]]),
                "padj_col": spec.get("padj_column"),
                "stat_candidates": tuple(spec.get("stat_columns") or []),
                "descriptive": bool(spec.get("descriptive")),
            }
        )
    return out


def file_table() -> dict[str, str]:
    return {spec["output_file"]: key for key, spec in method_specs().items()}


def registry_snapshot() -> dict[str, Any]:
    """Compact deterministic snapshot used by drift tests and manifests."""
    reg = load_registry()
    return {
        "schema_version": reg.get("schema_version"),
        "registry_kind": reg.get("registry_kind"),
        "priority_policy": reg.get("priority_policy"),
        "correlation_methods": {
            key: {
                "key": spec.get("key"),
                "variant": spec.get("variant"),
                "output_file": spec.get("output_file"),
                "label": spec.get("label"),
                "effect_column": spec.get("effect_column"),
                "pvalue_column": spec.get("pvalue_column"),
                "padj_column": spec.get("padj_column"),
                "n_column": spec.get("n_column"),
                "method_column": spec.get("method_column"),
                "provenance": spec.get("provenance"),
            }
            for key, spec in correlation_method_specs().items()
        },
        "methods": {
            key: {
                "key": spec.get("key"),
                "feature": spec.get("feature"),
                "output_file": spec.get("output_file"),
                "label": spec.get("label"),
                "priority": spec.get("priority"),
                "primary_candidate": spec.get("primary_candidate"),
                "inferential": spec.get("inferential"),
                "descriptive": spec.get("descriptive"),
                "implemented": spec.get("implemented"),
                "effect_column": spec.get("effect_column"),
                "threshold_effect_column": spec.get("threshold_effect_column"),
                "padj_column": spec.get("padj_column"),
                "stat_column": spec.get("stat_column"),
                "is_shrunken": spec.get("is_shrunken"),
                "provenance": spec.get("provenance"),
            }
            for key, spec in method_specs().items()
        },
    }


if __name__ == "__main__":
    json.dump(registry_snapshot(), sys.stdout, indent=2, ensure_ascii=False)
    sys.stdout.write("\n")
