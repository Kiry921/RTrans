"""Correlation main-test mode configuration helpers (issue #88).

The correlation mode is opt-in and separate from log2 fold-change DE methods.
It supports Spearman, Pearson and log-Pearson tests against a validated numeric
predictor (or ingestion of a precomputed correlation table with an explicit
schema).  This module is the single Python/Python-side validation helper used
by config validation, the planner and Snakemake helpers; the R stage performs
the same validation again at runtime so direct CLI calls cannot bypass it.
"""

from __future__ import annotations

import csv
import hashlib
import math
import re
from pathlib import Path
from typing import Any

from de_method_registry import (
    correlation_key_for_variant,
    correlation_method_specs,
    correlation_variant_for_key,
)

CORRELATION_METHODS = ("spearman", "pearson", "log_pearson")
CORRELATION_DEFAULT_MISSING_POLICY = "listwise"
CORRELATION_DEFAULT_MIN_N = 3
CORRELATION_DEFAULT_PADJ_METHOD = "BH"
CORRELATION_OUTPUT_FILE = "de_correlation.tsv"
CORRELATION_OUTPUT_COLUMNS = (
    "gene_id",
    "corr_r",
    "p_value",
    "padj",
    "n",
    "method",
    "status",
    "symbol",
    "biotype",
)
CORRELATION_ALLOWED_KEYS = (
    "enabled",
    "method",
    "predictor",
    "missing_policy",
    "min_n",
    "padj_method",
    "log_pearson",
    "precomputed",
)
LOG_PEARSON_DEFAULTS = {
    "pseudo_count": 1.0,
    "main_component_additive": 0.0,
    "main_component_ratio": 1.0,
}
LOG_PEARSON_ALLOWED_KEYS = tuple(LOG_PEARSON_DEFAULTS)
PRECOMPUTED_ALLOWED_KEYS = ("path", "sha256")
PRECOMPUTED_REQUIRED_COLUMNS = ("gene_id", "r", "p")
PRECOMPUTED_OPTIONAL_COLUMNS = ("n", "method")
PRECOMPUTED_ALLOWED_COLUMNS = PRECOMPUTED_REQUIRED_COLUMNS + PRECOMPUTED_OPTIONAL_COLUMNS
_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def deep_merge_dicts(base: Any, override: Any) -> Any:
    if not isinstance(base, dict) or not isinstance(override, dict):
        return override
    out = dict(base)
    for key, val in override.items():
        if key in out and isinstance(out[key], dict) and isinstance(val, dict):
            out[key] = deep_merge_dicts(out[key], val)
        else:
            out[key] = val
    return out


def effective_correlation_raw(config: Any, model_entry: Any = None) -> Any:
    """Return merged global `modern_de.correlation` + per-model `correlation`."""
    cfg = config if isinstance(config, dict) else {}
    md = cfg.get("modern_de") if isinstance(cfg.get("modern_de"), dict) else {}
    global_raw = md.get("correlation") if isinstance(md, dict) else None
    model_raw = (
        model_entry.get("correlation") if isinstance(model_entry, dict) else None
    )
    if global_raw is None and model_raw is None:
        return None
    if not isinstance(global_raw, dict) and global_raw is not None:
        return global_raw
    if not isinstance(model_raw, dict) and model_raw is not None:
        return model_raw
    if global_raw is None:
        return model_raw
    if model_raw is None:
        return global_raw
    return deep_merge_dicts(global_raw, model_raw)


def _validate_raw_structure(raw: Any, where: str, errors: list[str]) -> None:
    if not isinstance(raw, dict):
        errors.append(f"{where}: correlation configuration must be a mapping")
        return
    unknown = sorted(set(raw) - set(CORRELATION_ALLOWED_KEYS))
    if unknown:
        errors.append(f"{where}: unknown correlation configuration key(s): {', '.join(unknown)}")
    if "enabled" in raw and not isinstance(raw["enabled"], bool):
        errors.append(f"{where}.enabled: must be a boolean")
    if "method" in raw and raw["method"] is not None:
        if not isinstance(raw["method"], str) or raw["method"].strip().lower() not in CORRELATION_METHODS:
            errors.append(
                f"{where}.method: must be one of {', '.join(CORRELATION_METHODS)}"
            )
    if "predictor" in raw and raw["predictor"] is not None:
        if not isinstance(raw["predictor"], str) or not raw["predictor"].strip():
            errors.append(f"{where}.predictor: must be a non-empty string")
    if "missing_policy" in raw and raw["missing_policy"] != CORRELATION_DEFAULT_MISSING_POLICY:
        errors.append(
            f"{where}.missing_policy: must be {CORRELATION_DEFAULT_MISSING_POLICY!r} "
            "(missing values are handled listwise per gene; no imputation)"
        )
    if "min_n" in raw:
        val = raw["min_n"]
        if isinstance(val, bool) or not isinstance(val, int) or val < 3:
            errors.append(f"{where}.min_n: must be an integer >= 3")
    if "padj_method" in raw and raw["padj_method"] != CORRELATION_DEFAULT_PADJ_METHOD:
        errors.append(
            f"{where}.padj_method: only {CORRELATION_DEFAULT_PADJ_METHOD!r} (BH FDR) is supported"
        )
    if "log_pearson" in raw and raw["log_pearson"] is not None:
        lp = raw["log_pearson"]
        if not isinstance(lp, dict):
            errors.append(f"{where}.log_pearson: must be a mapping")
        else:
            unknown_lp = sorted(set(lp) - set(LOG_PEARSON_ALLOWED_KEYS))
            if unknown_lp:
                errors.append(
                    f"{where}.log_pearson: unknown key(s): {', '.join(unknown_lp)}"
                )
            for key in LOG_PEARSON_ALLOWED_KEYS:
                if key not in lp:
                    continue
                if not _is_number(lp[key]):
                    errors.append(f"{where}.log_pearson.{key}: must be a finite number")
                elif key == "pseudo_count" and float(lp[key]) <= 0:
                    errors.append(
                        f"{where}.log_pearson.pseudo_count: must be > 0 "
                        "(log2(CPM + pseudo_count) must be defined)"
                    )
                elif key == "main_component_ratio" and float(lp[key]) <= 0:
                    errors.append(
                        f"{where}.log_pearson.main_component_ratio: must be > 0"
                    )
    if "precomputed" in raw and raw["precomputed"] is not None:
        pc = raw["precomputed"]
        if not isinstance(pc, dict):
            errors.append(f"{where}.precomputed: must be a mapping")
        else:
            unknown_pc = sorted(set(pc) - set(PRECOMPUTED_ALLOWED_KEYS))
            if unknown_pc:
                errors.append(
                    f"{where}.precomputed: unknown key(s): {', '.join(unknown_pc)}"
                )
            path = pc.get("path")
            if not isinstance(path, str) or not path.strip():
                errors.append(f"{where}.precomputed.path: must be a non-empty string")
            sha = pc.get("sha256")
            if sha is not None:
                if not isinstance(sha, str) or not _SHA256_RE.match(sha.strip()):
                    errors.append(
                        f"{where}.precomputed.sha256: must be a 64-character hex SHA-256"
                    )


def normalize_correlation_config(raw: Any, model: str | None = None) -> dict[str, Any] | None:
    """Validate and normalize one effective correlation config.

    Returns ``None`` when no correlation block is configured, or a dict with
    ``enabled: False`` when the block exists but is disabled.  Raises
    ``ValueError`` on the first validation problem.
    """
    where = f"model {model!r}" if model else "correlation"
    if raw is None:
        return None
    errors: list[str] = []
    _validate_raw_structure(raw, where, errors)
    if errors:
        raise ValueError("; ".join(errors))
    if not raw.get("enabled", False):
        return {"enabled": False}
    method = str(raw.get("method") or "").strip().lower()
    if not method:
        raise ValueError(f"{where}.method is required when correlation mode is enabled")
    precomputed = raw.get("precomputed")
    if precomputed is not None and not isinstance(precomputed, dict):
        raise ValueError(f"{where}.precomputed must be a mapping or null")
    predictor = raw.get("predictor")
    predictor_val = str(predictor).strip() if predictor is not None else None
    if not predictor_val and precomputed is None:
        raise ValueError(
            f"{where}.predictor is required when correlation mode is enabled without precomputed table"
        )
    lp_raw = raw.get("log_pearson") if isinstance(raw.get("log_pearson"), dict) else {}
    lp = {
        "pseudo_count": float(lp_raw.get("pseudo_count", LOG_PEARSON_DEFAULTS["pseudo_count"])),
        "main_component_additive": float(
            lp_raw.get(
                "main_component_additive",
                LOG_PEARSON_DEFAULTS["main_component_additive"],
            )
        ),
        "main_component_ratio": float(
            lp_raw.get("main_component_ratio", LOG_PEARSON_DEFAULTS["main_component_ratio"])
        ),
        "expression_transform": "log2(CPM + pseudo_count)",
        "predictor_transform": (
            "log2(predictor * main_component_ratio + main_component_additive)"
        ),
    }
    key = correlation_key_for_variant(method)
    spec = correlation_method_specs()[key]
    precomputed_norm = None
    if precomputed is not None:
        precomputed_norm = {
            "path": str(precomputed.get("path")).strip(),
            "sha256": (
                str(precomputed.get("sha256")).strip()
                if precomputed.get("sha256") is not None
                else None
            ),
        }
    return {
        "enabled": True,
        "method": method,
        "method_key": key,
        "method_label": spec.get("label"),
        "predictor": predictor_val,
        "predictor_used": precomputed is None and bool(predictor_val),
        "missing_policy": raw.get("missing_policy", CORRELATION_DEFAULT_MISSING_POLICY),
        "min_n": int(raw.get("min_n", CORRELATION_DEFAULT_MIN_N)),
        "padj_method": raw.get("padj_method", CORRELATION_DEFAULT_PADJ_METHOD),
        "log_pearson": lp,
        "log_pearson_options_applied": bool(precomputed is None and method == "log_pearson"),
        "precomputed": precomputed_norm,
        "source_type": "precomputed" if precomputed_norm is not None else "computed",
        "output_file": CORRELATION_OUTPUT_FILE,
        "output_columns": list(CORRELATION_OUTPUT_COLUMNS),
        "effect_column": "corr_r",
        "pvalue_column": "p_value",
        "padj_column": "padj",
        "n_column": "n",
        "method_column": "method",
        "effect_units": "correlation_r",
        "method_metadata": {
            "key": key,
            "variant": method,
            "method_class": spec.get("method_class"),
            "family": spec.get("family"),
            "effect_units": spec.get("effect_units"),
            "effect_column": spec.get("effect_column"),
            "pvalue_column": spec.get("pvalue_column"),
            "padj_column": spec.get("padj_column"),
            "n_column": spec.get("n_column"),
            "label": spec.get("label"),
            "estimator_semantics": spec.get("estimator_semantics"),
        },
    }


def _resolve_path(root: str | Path, value: str) -> Path:
    p = Path(str(value))
    return p if p.is_absolute() else Path(root) / p


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_precomputed_correlation_table(
    path: str | Path,
    method: str | None = None,
    sha256_pin: str | None = None,
) -> tuple[dict[str, Any], list[str]]:
    """Validate a precomputed correlation TSV without guessing column semantics.

    Required schema: required `gene_id`, `r`, `p`; optional `n`, `method`.
    Any other column, duplicate gene_id, non-numeric/out-of-range value or
    method mismatch is an explicit error.
    """
    errors: list[str] = []
    info: dict[str, Any] = {
        "path": str(path),
        "exists": False,
        "sha256": None,
        "sha256_algorithm": "sha256",
        "pin_verified": None,
        "columns": [],
        "missing_required_columns": [],
        "unknown_columns": [],
        "n_rows": 0,
        "n_genes": 0,
        "has_n": False,
        "has_method": False,
        "methods": [],
        "status": "invalid",
    }
    p = Path(path)
    if not p.is_file():
        errors.append(f"precomputed correlation table not found: {path}")
        return info, errors
    info["exists"] = True
    try:
        info["sha256"] = file_sha256(p)
    except OSError as exc:
        errors.append(f"cannot hash precomputed correlation table {path}: {exc}")
    if sha256_pin:
        pin = str(sha256_pin).strip().lower()
        actual = (info.get("sha256") or "").lower()
        if actual != pin:
            errors.append(
                f"precomputed correlation table sha256 mismatch: declared {pin}, actual {actual}"
            )
        info["pin_verified"] = actual == pin
    try:
        with open(p, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    except UnicodeDecodeError:
        try:
            with open(p, "r", encoding="latin-1", newline="") as fh:
                rows = list(csv.reader(fh, delimiter="\t"))
        except OSError as exc:
            errors.append(f"cannot read precomputed correlation table {path}: {exc}")
            return info, errors
    except OSError as exc:
        errors.append(f"cannot read precomputed correlation table {path}: {exc}")
        return info, errors
    if not rows:
        errors.append(f"precomputed correlation table is empty: {path}")
        return info, errors
    header = [h.strip() for h in rows[0]]
    info["columns"] = header
    missing = [c for c in PRECOMPUTED_REQUIRED_COLUMNS if c not in header]
    unknown = [c for c in header if c not in PRECOMPUTED_ALLOWED_COLUMNS]
    info["missing_required_columns"] = missing
    info["unknown_columns"] = unknown
    if len(set(header)) != len(header):
        dups = sorted({h for h in header if header.count(h) > 1})
        errors.append(f"precomputed correlation table has duplicate column(s): {', '.join(dups)}")
    if missing:
        errors.append(
            "precomputed correlation table is missing required column(s): "
            + ", ".join(missing)
            + f" (required: {', '.join(PRECOMPUTED_REQUIRED_COLUMNS)}; "
            + f"optional: {', '.join(PRECOMPUTED_OPTIONAL_COLUMNS)})"
        )
    if unknown:
        errors.append(
            "precomputed correlation table has unknown column(s): "
            + ", ".join(unknown)
            + f" (allowed: {', '.join(PRECOMPUTED_ALLOWED_COLUMNS)}); "
            "column semantics are never guessed"
        )
    if missing or unknown:
        return info, errors
    idx = {c: i for i, c in enumerate(header)}
    seen: set[str] = set()
    methods: set[str] = set()
    n_rows = 0
    row_errors = 0
    for line_no, row in enumerate(rows[1:], start=2):
        if not row or all(not str(v).strip() for v in row):
            continue
        n_rows += 1
        padded = list(row) + [""] * max(0, len(header) - len(row))
        gid = str(padded[idx["gene_id"]]).strip()
        if not gid:
            row_errors += 1
            errors.append(f"precomputed correlation table row {line_no}: empty gene_id")
            continue
        if gid in seen:
            row_errors += 1
            errors.append(f"precomputed correlation table row {line_no}: duplicate gene_id {gid!r}")
            continue
        seen.add(gid)
        for col, lo, hi in (("r", -1.0, 1.0), ("p", 0.0, 1.0)):
            raw = str(padded[idx[col]]).strip()
            try:
                val = float(raw)
            except ValueError:
                row_errors += 1
                errors.append(
                    f"precomputed correlation table row {line_no}: {col} value {raw!r} is not numeric"
                )
                continue
            if not math.isfinite(val) or val < lo or val > hi:
                row_errors += 1
                errors.append(
                    f"precomputed correlation table row {line_no}: {col} value {raw!r} must be finite in [{lo:g}, {hi:g}]"
                )
        if "n" in idx:
            raw_n = str(padded[idx["n"]]).strip()
            if raw_n:
                try:
                    n_val = float(raw_n)
                except ValueError:
                    row_errors += 1
                    errors.append(
                        f"precomputed correlation table row {line_no}: n value {raw_n!r} is not numeric"
                    )
                else:
                    if not math.isfinite(n_val) or n_val < 3 or n_val != int(n_val):
                        row_errors += 1
                        errors.append(
                            f"precomputed correlation table row {line_no}: n value {raw_n!r} must be an integer >= 3"
                        )
        if "method" in idx:
            raw_m = str(padded[idx["method"]]).strip()
            if not raw_m:
                row_errors += 1
                errors.append(
                    f"precomputed correlation table row {line_no}: method column value is empty"
                )
            else:
                methods.add(raw_m.lower())
        if row_errors >= 25:
            errors.append("precomputed correlation table validation stopped after 25 row errors")
            break
    info["n_rows"] = n_rows
    info["n_genes"] = len(seen)
    info["has_n"] = "n" in idx
    info["has_method"] = "method" in idx
    info["methods"] = sorted(methods)
    if n_rows == 0:
        errors.append("precomputed correlation table has no data rows")
    if methods:
        if len(methods) > 1:
            errors.append(
                "precomputed correlation table method column must contain a single method; found: "
                + ", ".join(sorted(methods))
            )
        if method and len(methods) == 1 and next(iter(methods)) != str(method).lower():
            errors.append(
                f"precomputed correlation table method {next(iter(methods))!r} does not match configured method {method!r}"
            )
    if not errors and sha256_pin is not None and info.get("pin_verified") is False:
        pass
    if not errors:
        info["status"] = "ok"
    return info, errors


def validate_predictor_against_samples(
    samples_path: str | Path,
    predictor: str,
    method: str,
    log_options: dict[str, Any] | None,
    min_n: int = CORRELATION_DEFAULT_MIN_N,
) -> tuple[dict[str, Any], list[str]]:
    """Validate that `predictor` exists in samples TSV and is numeric/non-constant."""
    errors: list[str] = []
    info: dict[str, Any] = {
        "path": str(samples_path),
        "predictor": predictor,
        "n_rows": 0,
        "n_present": 0,
        "n_missing": 0,
        "n_numeric": 0,
        "n_finite": 0,
        "n_complete": 0,
        "min": None,
        "max": None,
        "status": "invalid",
    }
    p = Path(samples_path)
    if not p.is_file():
        errors.append(f"samples file not found for correlation predictor validation: {samples_path}")
        return info, errors
    try:
        with open(p, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    except Exception as exc:
        errors.append(f"cannot read samples file {samples_path}: {exc}")
        return info, errors
    if not rows:
        errors.append(f"samples file is empty: {samples_path}")
        return info, errors
    header = [h.strip() for h in rows[0]]
    if "Sample names" not in header:
        errors.append(f"samples file has no 'Sample names' column: {samples_path}")
        return info, errors
    if predictor not in header:
        errors.append(
            f"correlation predictor {predictor!r} not found in samples table columns: "
            + ", ".join(h for h in header if h)
        )
        return info, errors
    si = header.index("Sample names")
    pi = header.index(predictor)
    vals: list[float] = []
    if method == "log_pearson":
        lp = log_options or {}
        ratio = float(lp.get("main_component_ratio", LOG_PEARSON_DEFAULTS["main_component_ratio"]))
        additive = float(lp.get("main_component_additive", LOG_PEARSON_DEFAULTS["main_component_additive"]))
    else:
        ratio = 1.0
        additive = 0.0
    for row in rows[1:]:
        if not row or (si < len(row) and not row[si].strip()):
            continue
        info["n_rows"] += 1
        raw = row[pi].strip() if pi < len(row) else ""
        if raw.upper() in {"", "NA", "NAN", "NULL", "N/A", "NA_CHARACTER"}:
            info["n_missing"] += 1
            continue
        info["n_present"] += 1
        try:
            val = float(raw)
        except ValueError:
            errors.append(
                f"correlation predictor {predictor!r} contains non-numeric value {raw!r} "
                "(a validated numeric predictor is required; categorical predictors are rejected)"
            )
            continue
        if not math.isfinite(val):
            errors.append(
                f"correlation predictor {predictor!r} contains non-finite value {raw!r}"
            )
            continue
        info["n_numeric"] += 1
        if method == "log_pearson":
            arg = val * ratio + additive
            if not (math.isfinite(arg) and arg > 0):
                errors.append(
                    f"correlation predictor {predictor!r}: log_pearson main-component argument "
                    f"predictor * main_component_ratio + main_component_additive = {arg:g} "
                    "must be > 0 for every observed value (adjust main_component_additive/ratio)"
                )
                continue
        vals.append(val)
    info["n_finite"] = len(vals)
    info["n_complete"] = len(vals)
    if vals:
        info["min"] = min(vals)
        info["max"] = max(vals)
    if info["n_missing"] > 0 and info["n_missing"] >= info["n_rows"]:
        errors.append(
            f"correlation predictor {predictor!r} has no non-missing values "
            "(missing policy is listwise; no imputation)"
        )
    unique_vals = sorted(set(vals))
    if len(unique_vals) < 2:
        errors.append(
            f"correlation predictor {predictor!r} is constant among complete values "
            f"({unique_vals[0] if unique_vals else 'none'}); correlation is not estimable"
        )
    if len(vals) < int(min_n):
        errors.append(
            f"correlation predictor {predictor!r} has only {len(vals)} complete numeric sample(s); "
            f"min_n={int(min_n)} required"
        )
    if not errors:
        info["status"] = "ok"
    return info, errors


def validate_correlation_config(
    config: Any, root: str | Path
) -> tuple[list[str], list[dict[str, Any]]]:
    """Validate global/per-model correlation blocks and referenced inputs."""
    errors: list[str] = []
    summaries: list[dict[str, Any]] = []
    if not isinstance(config, dict):
        return errors, summaries
    md = config.get("modern_de")
    if md is not None and not isinstance(md, dict):
        errors.append("`modern_de` must be a mapping")
        return errors, summaries
    if isinstance(md, dict) and "correlation" in md and md["correlation"] is not None:
        _validate_raw_structure(md["correlation"], "modern_de.correlation", errors)
    models = config.get("models") or []
    samples_cfg = config.get("samples")
    samples_path = None
    if samples_cfg:
        sp = _resolve_path(root, str(samples_cfg))
        samples_path = sp
    seen_precomputed: dict[tuple[str, str | None, str | None], tuple[dict[str, Any], list[str]]] = {}
    for i, model_entry in enumerate(models):
        if not isinstance(model_entry, dict):
            continue
        label = str(model_entry.get("slug") or model_entry.get("name") or f"models[{i}]")
        model_corr = model_entry.get("correlation")
        if model_corr is not None and not isinstance(model_corr, dict):
            errors.append(f"model {label!r}: `correlation` must be a mapping")
            continue
        if model_corr is not None:
            _validate_raw_structure(model_corr, f"model {label!r} correlation", errors)
        raw = effective_correlation_raw(config, model_entry)
        if raw is None:
            continue
        before = len(errors)
        try:
            norm = normalize_correlation_config(raw, model=label)
        except ValueError as exc:
            errors.append(f"model {label!r}: {exc}")
            continue
        if norm is None or not norm.get("enabled"):
            summaries.append({"model": label, "enabled": False})
            continue
        precomputed = norm.get("precomputed")
        if precomputed is not None:
            pc_path = _resolve_path(root, precomputed["path"])
            cache_key = (
                str(pc_path),
                norm["method"],
                precomputed.get("sha256"),
            )
            if cache_key not in seen_precomputed:
                seen_precomputed[cache_key] = validate_precomputed_correlation_table(
                    pc_path,
                    method=norm["method"],
                    sha256_pin=precomputed.get("sha256"),
                )
            pc_info, pc_errors = seen_precomputed[cache_key]
            for err in pc_errors:
                errors.append(f"model {label!r}: {err}")
            summaries.append(
                {
                    "model": label,
                    "enabled": True,
                    "method": norm["method"],
                    "method_key": norm["method_key"],
                    "source_type": "precomputed",
                    "precomputed_path": str(pc_path),
                    "precomputed_sha256": pc_info.get("sha256"),
                    "n_genes": pc_info.get("n_genes"),
                }
            )
            continue
        predictor = norm.get("predictor")
        if not predictor:
            errors.append(f"model {label!r}: correlation predictor is required")
            continue
        if samples_path is None:
            errors.append(
                f"model {label!r}: `samples` is required to validate correlation predictor"
            )
            continue
        pred_info, pred_errors = validate_predictor_against_samples(
            samples_path,
            predictor,
            norm["method"],
            norm.get("log_pearson"),
            min_n=norm["min_n"],
        )
        for err in pred_errors:
            errors.append(f"model {label!r}: {err}")
        if len(errors) == before:
            summaries.append(
                {
                    "model": label,
                    "enabled": True,
                    "method": norm["method"],
                    "method_key": norm["method_key"],
                    "source_type": "computed",
                    "predictor": predictor,
                    "n_complete": pred_info.get("n_complete"),
                    "min": pred_info.get("min"),
                    "max": pred_info.get("max"),
                }
            )
    return errors, summaries


def correlation_precomputed_paths(config: Any, root: str | Path) -> list[str]:
    """Resolved precomputed correlation table paths declared by enabled models."""
    out: list[str] = []
    if not isinstance(config, dict):
        return out
    for model_entry in config.get("models") or []:
        if not isinstance(model_entry, dict):
            continue
        raw = effective_correlation_raw(config, model_entry)
        if not isinstance(raw, dict) or not raw.get("enabled", False):
            continue
        pc = raw.get("precomputed")
        if isinstance(pc, dict) and isinstance(pc.get("path"), str) and pc["path"].strip():
            p = _resolve_path(root, pc["path"].strip())
            rel = str(p)
            if rel not in out:
                out.append(rel)
    return out


def correlation_variant_from_key(key: str | None) -> str | None:
    return correlation_variant_for_key(key) if key else None


__all__ = [
    "CORRELATION_ALLOWED_KEYS",
    "CORRELATION_DEFAULT_MIN_N",
    "CORRELATION_DEFAULT_MISSING_POLICY",
    "CORRELATION_DEFAULT_PADJ_METHOD",
    "CORRELATION_METHODS",
    "CORRELATION_OUTPUT_COLUMNS",
    "CORRELATION_OUTPUT_FILE",
    "LOG_PEARSON_DEFAULTS",
    "correlation_precomputed_paths",
    "correlation_variant_from_key",
    "deep_merge_dicts",
    "effective_correlation_raw",
    "file_sha256",
    "normalize_correlation_config",
    "validate_correlation_config",
    "validate_precomputed_correlation_table",
    "validate_predictor_against_samples",
]
