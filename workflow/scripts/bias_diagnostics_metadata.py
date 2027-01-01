"""Configuration and input validation for the opt-in bias diagnostics step.

Issue #87: transcript-length and expression-level bias diagnostics plus an
optional, clearly exploratory transcript-length LogFC adjustment branch.
This module is intentionally dependency-light (standard library + PyYAML
elsewhere) and shared by:

* ``workflow/scripts/config_validation.py`` (pre-flight validation),
* ``workflow/scripts/analysis_plan.py`` (declared inputs/outputs),
* ``workflow/rules/common.smk`` (Snakemake rule inputs/params), and
* the Python unit tests.

The R step mirrors the same structural rules in
``workflow/scripts/bias_diagnostics.R``; keep both in sync.
"""

from __future__ import annotations

import bisect
import gzip
import math
from pathlib import Path

BIAS_DIAGNOSTICS_SOURCES = ("user_tsv", "organism_annotation")
BIAS_DIAGNOSTICS_BIN_METHODS = ("quantile", "equal_width")
BIAS_DIAGNOSTICS_ADJUSTMENT_MODES = ("fit", "force")
BIAS_DIAGNOSTICS_BAD_FIT_POLICIES = ("ignore", "error")

BIAS_ALLOWED_KEYS = {
    "transcript_lengths",
    "expression_level",
    "binning",
    "diagnostics",
    "logfc_adjustment",
}
BIAS_TRANSCRIPT_KEYS = {
    "source",
    "path",
    "annotation_table",
    "gene_column",
    "length_column",
}
BIAS_EXPRESSION_KEYS = {"pseudocount"}
BIAS_BINNING_KEYS = {"n_bins", "method", "min_genes_per_bin"}
BIAS_DIAGNOSTICS_KEYS = {
    "min_genes",
    "min_bins",
    "min_genes_per_bin",
    "confounding_alpha",
    "confounding_threshold",
    "padj_threshold",
    "lfc_threshold",
    "plots",
}
BIAS_ADJUSTMENT_KEYS = {
    "enabled",
    "strength",
    "mode",
    "forced_slope",
    "forced_intercept",
    "bad_fit_policy",
    "min_fit_genes",
    "min_fit_r2",
    "max_fit_pvalue",
}

BIAS_DEFAULTS = {
    "transcript_lengths": {
        "source": "user_tsv",
        "path": None,
        "annotation_table": None,
        "gene_column": "gene_id",
        "length_column": "transcript_length",
    },
    "expression_level": {"pseudocount": 1.0},
    "binning": {
        "n_bins": 10,
        "method": "quantile",
        "min_genes_per_bin": 3,
    },
    "diagnostics": {
        "min_genes": 50,
        "min_bins": 3,
        "min_genes_per_bin": 3,
        "confounding_alpha": 0.05,
        "confounding_threshold": 0.3,
        "padj_threshold": 0.05,
        "lfc_threshold": 1.0,
        "plots": True,
    },
    "logfc_adjustment": {
        "enabled": False,
        "strength": 1.0,
        "mode": "fit",
        "forced_slope": None,
        "forced_intercept": None,
        "bad_fit_policy": "ignore",
        "min_fit_genes": 20,
        "min_fit_r2": 0.01,
        "max_fit_pvalue": 0.05,
    },
}

_MISSING_TOKENS = {"", "na", "nan", "null", "n/a"}


def _is_number(value) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _is_int(value) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _int_value(raw, default, errors, label, minimum=None, maximum=None):
    value = default if raw is None else raw
    if not _is_int(value):
        errors.append(f"`{label}` must be an integer, got {raw!r}")
        return default
    if minimum is not None and value < minimum:
        errors.append(f"`{label}` must be >= {minimum}, got {value}")
    if maximum is not None and value > maximum:
        errors.append(f"`{label}` must be <= {maximum}, got {value}")
    return value


def _number_value(raw, default, errors, label, minimum=None, maximum=None,
                  exclusive_minimum=None, exclusive_maximum=None):
    value = default if raw is None else raw
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        errors.append(f"`{label}` must be a finite number, got {raw!r}")
        return default
    value = float(value)
    if not math.isfinite(value):
        errors.append(f"`{label}` must be finite, got {raw!r}")
        return default
    if minimum is not None and value < minimum - 1e-12:
        errors.append(f"`{label}` must be >= {minimum}, got {value}")
    if maximum is not None and value > maximum + 1e-12:
        errors.append(f"`{label}` must be <= {maximum}, got {value}")
    if exclusive_minimum is not None and value <= exclusive_minimum + 1e-12:
        errors.append(f"`{label}` must be > {exclusive_minimum}, got {value}")
    if exclusive_maximum is not None and value >= exclusive_maximum - 1e-12:
        errors.append(f"`{label}` must be < {exclusive_maximum}, got {value}")
    return value


def _bool_value(raw, default, errors, label):
    value = default if raw is None else raw
    if not isinstance(value, bool):
        errors.append(f"`{label}` must be true or false, got {raw!r}")
        return default
    return value


def resolve_bias_diagnostics_config(raw):
    """Resolve defaults and validate the `bias_diagnostics:` config block.

    Returns ``(resolved, errors)``; structural problems are fatal and use
    actionable messages (unknown keys, invalid strengths, conflicting
    forced-fit options, too few bins/genes settings).
    """
    errors: list[str] = []
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        return None, ["`bias_diagnostics` must be a mapping"]

    for key in raw:
        if key not in BIAS_ALLOWED_KEYS:
            errors.append(
                f"unknown `bias_diagnostics` key: {key!r} "
                f"(allowed: {', '.join(sorted(BIAS_ALLOWED_KEYS))})"
            )

    tl_raw = raw.get("transcript_lengths")
    if tl_raw is None:
        errors.append(
            "`bias_diagnostics.transcript_lengths` is required: configure a "
            "gene-level transcript-length table (`source: user_tsv` + `path`, or "
            "`source: organism_annotation` with an explicit `annotation_table` "
            "or cached gene-length table)"
        )
        tl_raw = {}
    elif not isinstance(tl_raw, dict):
        errors.append("`bias_diagnostics.transcript_lengths` must be a mapping")
        tl_raw = {}

    for key in tl_raw:
        if key not in BIAS_TRANSCRIPT_KEYS:
            errors.append(
                f"unknown `bias_diagnostics.transcript_lengths` key: {key!r}"
            )
    source = tl_raw.get("source")
    if source not in BIAS_DIAGNOSTICS_SOURCES:
        errors.append(
            "`bias_diagnostics.transcript_lengths.source` must be one of: "
            + ", ".join(BIAS_DIAGNOSTICS_SOURCES)
            + f" (got {source!r})"
        )
        source = "user_tsv"
    path = tl_raw.get("path")
    if path is not None and (not isinstance(path, str) or not path.strip()):
        errors.append("`bias_diagnostics.transcript_lengths.path` must be a non-empty string or null")
        path = None
    if isinstance(path, str):
        path = path.strip()
    annotation_table = tl_raw.get("annotation_table")
    if annotation_table is not None and (
        not isinstance(annotation_table, str) or not annotation_table.strip()
    ):
        errors.append(
            "`bias_diagnostics.transcript_lengths.annotation_table` must be a "
            "non-empty string or null"
        )
        annotation_table = None
    if isinstance(annotation_table, str):
        annotation_table = annotation_table.strip()
    if source == "user_tsv":
        if not path:
            errors.append(
                "`bias_diagnostics.transcript_lengths.path` is required when "
                "source='user_tsv' (path to a gene-level TSV with gene IDs and "
                "positive transcript lengths)"
            )
        if annotation_table:
            errors.append(
                "`bias_diagnostics.transcript_lengths.annotation_table` is only "
                "valid with source='organism_annotation'; use `path` for user_tsv"
            )
    else:
        if path:
            errors.append(
                "`bias_diagnostics.transcript_lengths.path` is only valid with "
                "source='user_tsv'; use `annotation_table` or the organism "
                "annotation cache for source='organism_annotation'"
            )
    gene_column = tl_raw.get("gene_column", "gene_id")
    length_column = tl_raw.get("length_column", "transcript_length")
    for field, value in (("gene_column", gene_column), ("length_column", length_column)):
        if not isinstance(value, str) or not value.strip():
            errors.append(
                f"`bias_diagnostics.transcript_lengths.{field}` must be a non-empty string"
            )

    expr_raw = raw.get("expression_level") or {}
    if not isinstance(expr_raw, dict):
        errors.append("`bias_diagnostics.expression_level` must be a mapping")
        expr_raw = {}
    for key in expr_raw:
        if key not in BIAS_EXPRESSION_KEYS:
            errors.append(f"unknown `bias_diagnostics.expression_level` key: {key!r}")
    pseudocount = _number_value(
        expr_raw.get("pseudocount"),
        BIAS_DEFAULTS["expression_level"]["pseudocount"],
        errors,
        "bias_diagnostics.expression_level.pseudocount",
        minimum=0.0,
    )

    bin_raw = raw.get("binning") or {}
    if not isinstance(bin_raw, dict):
        errors.append("`bias_diagnostics.binning` must be a mapping")
        bin_raw = {}
    for key in bin_raw:
        if key not in BIAS_BINNING_KEYS:
            errors.append(f"unknown `bias_diagnostics.binning` key: {key!r}")
    n_bins = _int_value(
        bin_raw.get("n_bins"), BIAS_DEFAULTS["binning"]["n_bins"], errors,
        "bias_diagnostics.binning.n_bins", minimum=2, maximum=100,
    )
    method = bin_raw.get("method", BIAS_DEFAULTS["binning"]["method"])
    if method not in BIAS_DIAGNOSTICS_BIN_METHODS:
        errors.append(
            "`bias_diagnostics.binning.method` must be one of: "
            + ", ".join(BIAS_DIAGNOSTICS_BIN_METHODS)
            + f" (got {method!r})"
        )
        method = BIAS_DEFAULTS["binning"]["method"]
    min_genes_per_bin = _int_value(
        bin_raw.get("min_genes_per_bin"),
        BIAS_DEFAULTS["binning"]["min_genes_per_bin"], errors,
        "bias_diagnostics.binning.min_genes_per_bin", minimum=1,
    )

    diag_raw = raw.get("diagnostics") or {}
    if not isinstance(diag_raw, dict):
        errors.append("`bias_diagnostics.diagnostics` must be a mapping")
        diag_raw = {}
    for key in diag_raw:
        if key not in BIAS_DIAGNOSTICS_KEYS:
            errors.append(f"unknown `bias_diagnostics.diagnostics` key: {key!r}")
    min_genes = _int_value(
        diag_raw.get("min_genes"), BIAS_DEFAULTS["diagnostics"]["min_genes"], errors,
        "bias_diagnostics.diagnostics.min_genes", minimum=4,
    )
    min_bins = _int_value(
        diag_raw.get("min_bins"), BIAS_DEFAULTS["diagnostics"]["min_bins"], errors,
        "bias_diagnostics.diagnostics.min_bins", minimum=2,
    )
    diag_min_per_bin = _int_value(
        diag_raw.get("min_genes_per_bin"),
        min_genes_per_bin,
        errors,
        "bias_diagnostics.diagnostics.min_genes_per_bin", minimum=1,
    )
    if _is_int(n_bins) and _is_int(min_bins) and min_bins > n_bins:
        errors.append(
            f"`bias_diagnostics.diagnostics.min_bins` ({min_bins}) cannot exceed "
            f"`bias_diagnostics.binning.n_bins` ({n_bins})"
        )
    if _is_int(n_bins) and _is_int(min_genes) and _is_int(diag_min_per_bin):
        if min_genes < n_bins * diag_min_per_bin:
            errors.append(
                f"`bias_diagnostics.diagnostics.min_genes` ({min_genes}) is too "
                f"small for n_bins={n_bins} * min_genes_per_bin={diag_min_per_bin} "
                f"(need at least {n_bins * diag_min_per_bin})"
            )
    confounding_alpha = _number_value(
        diag_raw.get("confounding_alpha"),
        BIAS_DEFAULTS["diagnostics"]["confounding_alpha"], errors,
        "bias_diagnostics.diagnostics.confounding_alpha",
        exclusive_minimum=0.0, maximum=1.0,
    )
    confounding_threshold = _number_value(
        diag_raw.get("confounding_threshold"),
        BIAS_DEFAULTS["diagnostics"]["confounding_threshold"], errors,
        "bias_diagnostics.diagnostics.confounding_threshold", minimum=0.0, maximum=1.0,
    )
    padj_threshold = _number_value(
        diag_raw.get("padj_threshold"),
        BIAS_DEFAULTS["diagnostics"]["padj_threshold"], errors,
        "bias_diagnostics.diagnostics.padj_threshold",
        exclusive_minimum=0.0, maximum=1.0,
    )
    lfc_threshold = _number_value(
        diag_raw.get("lfc_threshold"),
        BIAS_DEFAULTS["diagnostics"]["lfc_threshold"], errors,
        "bias_diagnostics.diagnostics.lfc_threshold", minimum=0.0,
    )
    plots = _bool_value(
        diag_raw.get("plots"), BIAS_DEFAULTS["diagnostics"]["plots"], errors,
        "bias_diagnostics.diagnostics.plots",
    )

    adj_raw = raw.get("logfc_adjustment") or {}
    if not isinstance(adj_raw, dict):
        errors.append("`bias_diagnostics.logfc_adjustment` must be a mapping")
        adj_raw = {}
    for key in adj_raw:
        if key not in BIAS_ADJUSTMENT_KEYS:
            errors.append(f"unknown `bias_diagnostics.logfc_adjustment` key: {key!r}")
    enabled = _bool_value(
        adj_raw.get("enabled"), BIAS_DEFAULTS["logfc_adjustment"]["enabled"], errors,
        "bias_diagnostics.logfc_adjustment.enabled",
    )
    strength = _number_value(
        adj_raw.get("strength"), BIAS_DEFAULTS["logfc_adjustment"]["strength"], errors,
        "bias_diagnostics.logfc_adjustment.strength", minimum=0.0, maximum=1.0,
    )
    mode = adj_raw.get("mode", BIAS_DEFAULTS["logfc_adjustment"]["mode"])
    if mode not in BIAS_DIAGNOSTICS_ADJUSTMENT_MODES:
        errors.append(
            "`bias_diagnostics.logfc_adjustment.mode` must be one of: "
            + ", ".join(BIAS_DIAGNOSTICS_ADJUSTMENT_MODES)
            + f" (got {mode!r})"
        )
        mode = "fit"
    forced_slope_raw = adj_raw.get("forced_slope")
    forced_intercept_raw = adj_raw.get("forced_intercept")
    forced_slope = None
    forced_intercept = None
    if forced_slope_raw is not None:
        if not _is_number(forced_slope_raw):
            errors.append(
                "`bias_diagnostics.logfc_adjustment.forced_slope` must be a finite "
                f"number or null, got {forced_slope_raw!r}"
            )
        else:
            forced_slope = float(forced_slope_raw)
    if forced_intercept_raw is not None:
        if not _is_number(forced_intercept_raw):
            errors.append(
                "`bias_diagnostics.logfc_adjustment.forced_intercept` must be a "
                f"finite number or null, got {forced_intercept_raw!r}"
            )
        else:
            forced_intercept = float(forced_intercept_raw)
    if mode == "fit":
        if forced_slope_raw is not None or forced_intercept_raw is not None:
            errors.append(
                "conflicting forced-fit options: `forced_slope`/`forced_intercept` "
                "are incompatible with `mode: fit`; set `mode: force` to use "
                "explicit forced values or remove the forced options"
            )
    else:
        if forced_slope is None:
            errors.append(
                "`bias_diagnostics.logfc_adjustment.forced_slope` is required when "
                "mode='force'"
            )
        if forced_intercept is None:
            errors.append(
                "`bias_diagnostics.logfc_adjustment.forced_intercept` is required "
                "when mode='force'"
            )
    bad_fit_policy = adj_raw.get(
        "bad_fit_policy", BIAS_DEFAULTS["logfc_adjustment"]["bad_fit_policy"]
    )
    if bad_fit_policy not in BIAS_DIAGNOSTICS_BAD_FIT_POLICIES:
        errors.append(
            "`bias_diagnostics.logfc_adjustment.bad_fit_policy` must be one of: "
            + ", ".join(BIAS_DIAGNOSTICS_BAD_FIT_POLICIES)
            + f" (got {bad_fit_policy!r})"
        )
        bad_fit_policy = "ignore"
    min_fit_genes = _int_value(
        adj_raw.get("min_fit_genes"), BIAS_DEFAULTS["logfc_adjustment"]["min_fit_genes"],
        errors, "bias_diagnostics.logfc_adjustment.min_fit_genes", minimum=4,
    )
    min_fit_r2 = _number_value(
        adj_raw.get("min_fit_r2"), BIAS_DEFAULTS["logfc_adjustment"]["min_fit_r2"],
        errors, "bias_diagnostics.logfc_adjustment.min_fit_r2",
        minimum=0.0, maximum=1.0,
    )
    max_fit_pvalue = _number_value(
        adj_raw.get("max_fit_pvalue"),
        BIAS_DEFAULTS["logfc_adjustment"]["max_fit_pvalue"], errors,
        "bias_diagnostics.logfc_adjustment.max_fit_pvalue",
        exclusive_minimum=0.0, maximum=1.0,
    )

    resolved = {
        "transcript_lengths": {
            "source": source,
            "path": path,
            "annotation_table": annotation_table,
            "gene_column": gene_column,
            "length_column": length_column,
        },
        "expression_level": {"pseudocount": pseudocount},
        "binning": {
            "n_bins": n_bins,
            "method": method,
            "min_genes_per_bin": min_genes_per_bin,
        },
        "diagnostics": {
            "min_genes": min_genes,
            "min_bins": min_bins,
            "min_genes_per_bin": diag_min_per_bin,
            "confounding_alpha": confounding_alpha,
            "confounding_threshold": confounding_threshold,
            "padj_threshold": padj_threshold,
            "lfc_threshold": lfc_threshold,
            "plots": plots,
        },
        "logfc_adjustment": {
            "enabled": enabled,
            "strength": strength,
            "mode": mode,
            "forced_slope": forced_slope,
            "forced_intercept": forced_intercept,
            "bad_fit_policy": bad_fit_policy,
            "min_fit_genes": min_fit_genes,
            "min_fit_r2": min_fit_r2,
            "max_fit_pvalue": max_fit_pvalue,
        },
    }
    return resolved, errors


def _normalize_gene(value) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    if text.lower() in _MISSING_TOKENS:
        return None
    return text


def _open_text(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return open(path, "r", encoding="utf-8-sig", newline="")


def read_tsv_rows(path, errors=None):
    """Read a (possibly gzipped) TSV header + row dicts with clear errors."""
    path = Path(path)
    if not path.is_file():
        msg = f"transcript length table file not found: {path}"
        if errors is not None:
            errors.append(msg)
            return None, []
        raise ValueError(msg)
    try:
        with _open_text(path) as fh:
            first = fh.readline()
            if not first:
                msg = f"transcript length table is empty: {path}"
                if errors is not None:
                    errors.append(msg)
                    return None, []
                raise ValueError(msg)
            delimiter = "\t" if "\t" in first else None
            if delimiter is None:
                msg = (
                    f"transcript length table must be tab-delimited TSV: {path} "
                    "(no tab found in header)"
                )
                if errors is not None:
                    errors.append(msg)
                    return None, []
                raise ValueError(msg)
            header = [h.strip() for h in first.rstrip("\r\n").split("\t")]
            if len(set(header)) != len(header):
                msg = f"transcript length table has duplicate column names: {header}"
                if errors is not None:
                    errors.append(msg)
                    return None, []
                raise ValueError(msg)
            rows = []
            for line in fh:
                line = line.rstrip("\r\n")
                if not line.strip():
                    continue
                parts = line.split("\t")
                if len(parts) < len(header):
                    parts.extend([""] * (len(header) - len(parts)))
                if len(parts) > len(header):
                    msg = (
                        f"transcript length table row has {len(parts)} fields but "
                        f"header has {len(header)}: {path} (line {len(rows) + 2})"
                    )
                    if errors is not None:
                        errors.append(msg)
                        return header, rows
                    raise ValueError(msg)
                rows.append(dict(zip(header, parts)))
            return header, rows
    except OSError as exc:
        msg = f"cannot read transcript length table {path}: {exc}"
        if errors is not None:
            errors.append(msg)
            return None, []
        raise ValueError(msg) from exc


def quantile_type7(sorted_values, p):
    """Linear-interpolation quantile matching R ``quantile(type = 7)``."""
    n = len(sorted_values)
    if n == 0:
        raise ValueError("empty values for quantile")
    if n == 1:
        return float(sorted_values[0])
    h = (n - 1) * float(p)
    lo = int(math.floor(h))
    hi = int(math.ceil(h))
    if lo == hi:
        return float(sorted_values[lo])
    return float(sorted_values[lo] + (h - lo) * (sorted_values[hi] - sorted_values[lo]))


def _unique_sorted(values):
    out = []
    for value in sorted(values):
        if not out or abs(value - out[-1]) > 1e-12:
            out.append(float(value))
    return out


def assign_bins(
    log2_values,
    n_bins=10,
    method="quantile",
    *,
    min_bins=2,
    min_genes_per_bin=1,
):
    """Deterministically assign log2 value bins (mirrors R binning).

    Returns ``{"breaks": [...], "bins": [1-based ints], "counts": {...},
    "errors": [...]}``.  Quantile breaks use R type-7 quantiles on sorted
    log2 values; equal_width uses evenly spaced log2 breaks.  Duplicate
    breakpoints are collapsed; fewer than ``min_bins`` remaining bins or a bin
    with fewer than ``min_genes_per_bin`` genes is an explicit error.
    """
    values = [float(v) for v in log2_values]
    if not values:
        return {"breaks": [], "bins": [], "counts": {}, "errors": ["no finite values for binning"]}
    if any(not math.isfinite(v) for v in values):
        return {"breaks": [], "bins": [], "counts": {}, "errors": ["non-finite values for binning"]}
    s = sorted(values)
    if method == "quantile":
        probs = [i / float(n_bins) for i in range(n_bins + 1)]
        raw_breaks = [quantile_type7(s, p) for p in probs]
        breaks = _unique_sorted(raw_breaks)
    elif method == "equal_width":
        lo, hi = s[0], s[-1]
        if hi <= lo:
            breaks = [lo]
        else:
            breaks = _unique_sorted(lo + (hi - lo) * (i / float(n_bins)) for i in range(n_bins + 1))
    else:
        return {
            "breaks": [],
            "bins": [],
            "counts": {},
            "errors": [f"unknown binning method {method!r}"],
        }
    errors = []
    n_actual = max(0, len(breaks) - 1)
    if n_actual < min_bins:
        errors.append(
            f"too few bins: requested n_bins={n_bins} with method={method!r} "
            f"produced {n_actual} unique bins (< min_bins={min_bins}); "
            "provide more distinct transcript lengths or lower min_bins/n_bins"
        )
    bins = []
    counts = {i: 0 for i in range(1, n_actual + 1)}
    if n_actual > 0:
        for value in values:
            if value <= breaks[0]:
                idx = 1
            elif value >= breaks[-1]:
                idx = n_actual
            else:
                idx = bisect.bisect_right(breaks, value)
                if idx < 1:
                    idx = 1
                if idx > n_actual:
                    idx = n_actual
            bins.append(int(idx))
            counts[int(idx)] += 1
        too_small = [
            f"bin {i} has {counts[i]} gene(s)" for i in range(1, n_actual + 1)
            if counts[i] < min_genes_per_bin
        ]
        if too_small:
            errors.append(
                "too few genes in bin(s) (< min_genes_per_bin="
                f"{min_genes_per_bin}): " + "; ".join(too_small)
            )
    else:
        bins = [0] * len(values)
    return {
        "breaks": breaks,
        "bins": bins,
        "counts": counts,
        "errors": errors,
    }


def validate_transcript_lengths_table(
    path,
    gene_column="gene_id",
    length_column="transcript_length",
    *,
    n_bins=10,
    method="quantile",
    min_genes=50,
    min_bins=3,
    min_genes_per_bin=3,
):
    """Validate gene-level transcript lengths: IDs, duplicates, positivity, bins."""
    errors: list[str] = []
    path = Path(path)
    header, rows = read_tsv_rows(path, errors=errors)
    if header is None:
        return {"ok": False, "errors": errors, "summary": None, "rows": []}
    if gene_column not in header:
        errors.append(
            f"transcript length table missing gene column {gene_column!r} "
            f"(columns found: {header})"
        )
    if length_column not in header:
        errors.append(
            f"transcript length table missing length column {length_column!r} "
            f"(columns found: {header})"
        )
    if errors:
        return {"ok": False, "errors": errors, "summary": None, "rows": []}

    missing_genes = []
    duplicate_genes = {}
    invalid_lengths = []
    nonpositive_lengths = []
    valid: list[dict] = []
    seen: set[str] = set()
    for idx, row in enumerate(rows, start=2):
        gene = _normalize_gene(row.get(gene_column))
        raw_len = row.get(length_column)
        if gene is None:
            missing_genes.append(idx)
            continue
        if gene in seen:
            duplicate_genes[gene] = duplicate_genes.get(gene, 1) + 1
            continue
        seen.add(gene)
        text = "" if raw_len is None else str(raw_len).strip()
        if text.lower() in _MISSING_TOKENS:
            invalid_lengths.append(f"{gene}={raw_len!r}")
            continue
        try:
            length = float(text)
        except ValueError:
            invalid_lengths.append(f"{gene}={raw_len!r}")
            continue
        if not math.isfinite(length):
            invalid_lengths.append(f"{gene}={raw_len!r}")
            continue
        if length <= 0:
            nonpositive_lengths.append(f"{gene}={length:g}")
            continue
        valid.append({"gene_id": gene, "transcript_length": length, "row": idx})

    if missing_genes:
        errors.append(
            f"transcript length table has {len(missing_genes)} row(s) with "
            f"missing/empty gene ID (rows: {missing_genes[:5]})"
        )
    if duplicate_genes:
        examples = ", ".join(
            f"{g} (x{n})" for g, n in sorted(duplicate_genes.items())[:5]
        )
        errors.append(
            f"transcript length table has {len(duplicate_genes)} duplicate gene "
            f"ID(s): {examples}"
        )
    if invalid_lengths:
        errors.append(
            f"transcript length table has {len(invalid_lengths)} missing/non-numeric "
            f"length value(s): {', '.join(invalid_lengths[:5])}"
        )
    if nonpositive_lengths:
        errors.append(
            f"transcript length table has {len(nonpositive_lengths)} non-positive "
            f"transcript length value(s) (lengths must be > 0): "
            f"{', '.join(nonpositive_lengths[:5])}"
        )
    if len(valid) < min_genes:
        errors.append(
            f"too few valid genes in transcript length table: {len(valid)} < "
            f"bias_diagnostics.diagnostics.min_genes={min_genes}"
        )

    summary = {
        "path": path.as_posix(),
        "n_rows": len(rows),
        "n_valid_genes": len(valid),
        "n_duplicate_genes": len(duplicate_genes),
        "n_missing_gene_ids": len(missing_genes),
        "n_invalid_lengths": len(invalid_lengths),
        "n_nonpositive_lengths": len(nonpositive_lengths),
        "n_unique_lengths": len({round(v["transcript_length"], 12) for v in valid}),
    }
    if not errors and valid:
        log2_values = [math.log2(v["transcript_length"]) for v in valid]
        bin_info = assign_bins(
            log2_values,
            n_bins=n_bins,
            method=method,
            min_bins=min_bins,
            min_genes_per_bin=min_genes_per_bin,
        )
        errors.extend(bin_info["errors"])
        summary.update({
            "bin_method": method,
            "n_bins_requested": int(n_bins),
            "n_bins_observed": max(0, len(bin_info["breaks"]) - 1),
            "min_bins": int(min_bins),
            "min_genes_per_bin": int(min_genes_per_bin),
            "breaks_log2_length": bin_info["breaks"],
            "bin_counts": {str(k): v for k, v in bin_info["counts"].items()},
        })
    return {
        "ok": not errors,
        "errors": errors,
        "summary": summary,
        "rows": valid,
    }


def resolve_transcript_lengths_path(config, root):
    """Resolve the configured transcript-length table path.

    Returns ``(Path | None, error | None, source_info)``.  For
    ``organism_annotation`` the explicit ``annotation_table`` is used first;
    otherwise the cached organism annotation directory is searched for an
    explicit gene-length table (``transcript_lengths.tsv`` /
    ``gene_lengths.tsv``) or an ``annotation.tsv`` containing the configured
    length column.  No length values are invented from another proxy.
    """
    root = Path(root)
    cfg = config.get("bias_diagnostics") if isinstance(config, dict) else None
    if not isinstance(cfg, dict):
        return None, "`bias_diagnostics` configuration block is missing", {}
    tl = cfg.get("transcript_lengths") or {}
    if not isinstance(tl, dict):
        return None, "`bias_diagnostics.transcript_lengths` must be a mapping", {}
    source = tl.get("source")
    length_col = tl.get("length_column") or "transcript_length"

    def resolve(raw_path):
        p = Path(str(raw_path).strip())
        if not p.is_absolute():
            p = root / p
        return p.resolve() if p.exists() else p

    if source == "user_tsv":
        raw_path = tl.get("path")
        if not isinstance(raw_path, str) or not raw_path.strip():
            return None, (
                "`bias_diagnostics.transcript_lengths.path` is required when "
                "source='user_tsv'"
            ), {}
        p = resolve(raw_path)
        info = {
            "source": "user_tsv",
            "configured_path": raw_path.strip(),
            "resolved_path": p.as_posix(),
        }
        if not p.is_file():
            return None, (
                f"transcript_lengths.path not found: {p} "
                "(expected a gene-level TSV with positive transcript lengths)"
            ), info
        return p, None, info

    if source == "organism_annotation":
        annotation_table = tl.get("annotation_table")
        if isinstance(annotation_table, str) and annotation_table.strip():
            p = resolve(annotation_table)
            info = {
                "source": "organism_annotation",
                "configured_path": annotation_table.strip(),
                "resolved_path": p.as_posix(),
            }
            if not p.is_file():
                return None, (
                    f"transcript_lengths.annotation_table not found: {p}"
                ), info
            return p, None, info
        code = None
        try:
            from analysis_plan import resolve_organism_profile

            profile = resolve_organism_profile(config, root, allow_unresolved=True)
            code = profile.get("code")
        except Exception:
            code = None
        if not code:
            return None, (
                "cannot resolve organism profile code for "
                "transcript_lengths.source='organism_annotation'; set "
                "`organism`/`species` or provide an explicit "
                "`transcript_lengths.annotation_table`"
            ), {"source": "organism_annotation"}
        cache_dir = root / "resources" / "annotation_cache" / str(code)
        candidates = [
            cache_dir / "transcript_lengths.tsv",
            cache_dir / "gene_lengths.tsv",
        ]
        for candidate in candidates:
            info = {
                "source": "organism_annotation",
                "resolved_path": candidate.as_posix(),
                "candidate": candidate.name,
            }
            if candidate.is_file():
                return candidate, None, info
        annotation_tsv = cache_dir / "annotation.tsv"
        if annotation_tsv.is_file():
            try:
                header, _ = read_tsv_rows(annotation_tsv)
            except Exception:
                header = None
            if header and length_col in header:
                return annotation_tsv, None, {
                    "source": "organism_annotation",
                    "resolved_path": annotation_tsv.as_posix(),
                    "candidate": annotation_tsv.name,
                }
        searched = ", ".join(str(c) for c in candidates + [annotation_tsv])
        return None, (
            f"organism annotation cache for {code!r} has no transcript-length "
            f"table (searched: {searched}); provide an explicit "
            "`bias_diagnostics.transcript_lengths.annotation_table` or switch "
            "to `source: user_tsv` with a TSV containing gene IDs and positive "
            "transcript lengths"
        ), {"source": "organism_annotation", "organism_code": str(code)}

    return None, (
        "`bias_diagnostics.transcript_lengths.source` must be one of: "
        + ", ".join(BIAS_DIAGNOSTICS_SOURCES)
        + f" (got {source!r})"
    ), {}


def adjustment_enabled(config) -> bool:
    """Best-effort check whether the transcript-length adjustment branch is enabled."""
    if not isinstance(config, dict):
        return False
    bd = config.get("bias_diagnostics")
    if not isinstance(bd, dict):
        return False
    adj = bd.get("logfc_adjustment")
    return isinstance(adj, dict) and adj.get("enabled") is True
