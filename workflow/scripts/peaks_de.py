#!/usr/bin/env python3
"""Opt-in peak-level differential expression with peak-to-gene aggregation (#89).

Standalone extension for ATAC/ChIP-like peak abundance tables.  It never
modifies default RNA-seq inputs or outputs and only runs when a `peaks_de:`
block is configured and `steps.peaks_de`/`peaks_de.enabled` is enabled.

The module is deliberately split into deterministic, unit-testable pieces:

* peak table parsing (TSV/CSV; coordinate columns or peak IDs carrying
  coordinates, documented in docs/peaks_de.md);
* GTF parsing (selected feature type, gene_id/gene_name attributes);
* chromosome normalization and mismatch reporting;
* peak-to-gene overlap mapping (promoter/gene-body windows, strand rules,
  multi-gene peaks, antisense/nested/overlapping peak flags);
* peak-level DE via the R/Bioconductor engine (limma-voom, edgeR QL, optional
  DESeq2 on integer counts) or an explicitly configured deterministic local
  two-group Welch t-test engine (`de_engine: local_welch`, documented as a
  local/test engine, never selected silently);
* deterministic aggregation policies (`most_significant`, `max_abs_logfc`,
  `average_logfc`) with explicit tie-breakers and up/down summaries;
* enrichment input tables for `by_peaks` and `by_genes` cuts with count and
  direction consistency recorded in manifests.

No silent fallbacks: an unavailable Rscript, failed DE method or unsupported
design is recorded as an explicit status/error in the manifest and logs.
"""

from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

STEP_NAME = "peaks_de"
SCHEMA_VERSION = 1
MANIFEST_FILENAME = "peaks_de.manifest.json"
SUMMARY_FILENAME = "peaks_de_summary.tsv"
MAPPING_FILENAME = "peak_gene_mapping.tsv"
UNMAPPED_FILENAME = "unmapped_peaks.tsv"
MULTI_FILENAME = "multi_mapping_peaks.tsv"
OVERLAPPING_FILENAME = "overlapping_peaks.tsv"

SUPPORTED_PEAK_FORMATS = ("auto", "id_coordinates", "coordinate_columns")
SUPPORTED_COORDINATE_SYSTEMS = ("one_based", "bed")
SUPPORTED_OVERLAP_MODES = ("promoter", "gene_body", "promoter_or_gene_body")
SUPPORTED_STRAND_RULES = ("ignore", "match", "opposite")
SUPPORTED_MULTI_GENE = ("assign_all", "exclude")
SUPPORTED_CHROMOSOME_MODES = ("normalize", "strict")
SUPPORTED_AGGREGATIONS = ("most_significant", "max_abs_logfc", "average_logfc")
SUPPORTED_ENRICHMENT_CUTS = ("by_peaks", "by_genes")
SUPPORTED_DE_ENGINES = ("r_bioc", "local_welch")
SUPPORTED_DE_METHODS = ("limma_voom", "edger_ql", "deseq2")
DEFAULT_DE_METHODS = ("limma_voom", "edger_ql")
LOCAL_ENGINE_METHOD = "local_welch"

DEFAULT_PARAMS = {
    "peak_table": None,
    "gtf": None,
    "peak_format": "auto",
    "coordinate_system": "one_based",
    "gtf_feature": "gene",
    "promoter_upstream": 2000,
    "promoter_downstream": 500,
    "overlap_mode": "promoter_or_gene_body",
    "strand_rule": "ignore",
    "multi_gene_peak": "assign_all",
    "chromosome_mode": "normalize",
    "aggregation": "most_significant",
    "enrichment_cut": "by_genes",
    "enrichment_padj_threshold": 0.05,
    "enrichment_lfc_threshold": 1.0,
    "de_engine": "r_bioc",
    "de_methods": list(DEFAULT_DE_METHODS),
    "primary_de_method": None,
    "sample_columns": None,
    "models": None,
    "rscript": None,
    "enabled": None,
}

CONFIG_KEYS = frozenset(DEFAULT_PARAMS)
MODEL_KEYS = ("name", "slug", "formula", "coefficient", "contrast", "reference_levels", "paired")

INTERPRETATION_CAVEAT = (
    "Peak-level differential expression and peak-to-gene aggregation are "
    "exploratory comparative analyses: overlapping, nested, antisense and "
    "multi-mapping peaks are reported explicitly and aggregation policies are "
    "deterministic summaries, not formal gene-level tests.  Coordinates and "
    "annotation conventions must match the GTF used for mapping."
)

COORDINATE_COLUMN_ALIASES = {
    "peak_id": ("peak_id", "peak", "id", "name", "region", "peakid"),
    "chrom": ("chr", "chrom", "chromosome", "seqname", "contig", "seqid"),
    "start": ("start", "peak_start", "chromstart", "chrom_start"),
    "end": ("end", "peak_end", "chromend", "chrom_end"),
    "strand": ("strand", "peak_strand"),
}

_PEAK_ID_COLON_RE = re.compile(
    r"^(?P<chrom>[^:\s]+):(?P<start>\d+)(?:-|\.\.)(?P<end>\d+)(?:(?::(?P<strand1>[+-]))|(?:\((?P<strand2>[+-])\))|(?P<strand3>[+-]))?$"
)
_PEAK_ID_UNDERSCORE_RE = re.compile(
    r"^(?P<chrom>.+?)[_](?P<start>\d+)[_](?P<end>\d+)(?:[_](?P<strand>[+-]))?$"
)


def _now_iso():
    from datetime import datetime, timezone

    return datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _as_bool(value):
    return bool(value)


def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value):
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _warn(code, message, severity="warning", **details):
    entry = {"code": code, "severity": severity, "message": message}
    if details:
        entry["details"] = details
    return entry


# ---------------------------------------------------------------------------
# Config validation / normalization
# ---------------------------------------------------------------------------
def validate_peaks_de_config(config):
    """Return a list of actionable validation errors for `peaks_de` config."""
    errors = []
    if not isinstance(config, dict):
        return ["configuration must be a mapping"]
    steps = config.get("steps")
    if isinstance(steps, dict) and "peaks_de" in steps and not isinstance(steps["peaks_de"], bool):
        errors.append("`steps.peaks_de` must be a boolean")
    raw = config.get("peaks_de")
    steps_on = isinstance(steps, dict) and steps.get("peaks_de") is True
    if raw is None:
        if steps_on:
            errors.append(
                "`steps.peaks_de=true` requires a `peaks_de:` configuration block "
                "with `peak_table` and `gtf`"
            )
        return errors
    if not isinstance(raw, dict):
        errors.append("`peaks_de` must be a mapping")
        return errors
    for key in raw:
        if key not in CONFIG_KEYS:
            errors.append(f"unknown `peaks_de` configuration key: {key!r}")
    if "enabled" in raw and raw["enabled"] is not None and not isinstance(raw["enabled"], bool):
        errors.append("`peaks_de.enabled` must be a boolean or null")

    def _enum(key, allowed):
        if key in raw and raw[key] is not None:
            val = raw[key]
            if not isinstance(val, str) or val not in allowed:
                errors.append(
                    f"`peaks_de.{key}` must be one of: {', '.join(allowed)}; got {val!r}"
                )

    _enum("peak_format", SUPPORTED_PEAK_FORMATS)
    _enum("coordinate_system", SUPPORTED_COORDINATE_SYSTEMS)
    _enum("overlap_mode", SUPPORTED_OVERLAP_MODES)
    _enum("strand_rule", SUPPORTED_STRAND_RULES)
    _enum("multi_gene_peak", SUPPORTED_MULTI_GENE)
    _enum("chromosome_mode", SUPPORTED_CHROMOSOME_MODES)
    _enum("aggregation", SUPPORTED_AGGREGATIONS)
    _enum("enrichment_cut", SUPPORTED_ENRICHMENT_CUTS)
    _enum("de_engine", SUPPORTED_DE_ENGINES)

    for key in ("peak_table", "gtf"):
        val = raw.get(key)
        if not isinstance(val, str) or not val.strip():
            errors.append(
                f"`peaks_de.{key}` is required when `peaks_de` is configured "
                "(non-empty path to the peak table / genome GTF)"
            )
    if "gtf_feature" in raw and raw["gtf_feature"] is not None:
        if not isinstance(raw["gtf_feature"], str) or not raw["gtf_feature"].strip():
            errors.append("`peaks_de.gtf_feature` must be a non-empty string")
    if "rscript" in raw and raw["rscript"] is not None:
        if not isinstance(raw["rscript"], str) or not raw["rscript"].strip():
            errors.append("`peaks_de.rscript` must be a non-empty string or null")

    for key in ("promoter_upstream", "promoter_downstream"):
        if key in raw and raw[key] is not None:
            val = raw[key]
            if not _is_int(val) or val < 0:
                errors.append(f"`peaks_de.{key}` must be a non-negative integer")
    if "enrichment_padj_threshold" in raw and raw["enrichment_padj_threshold"] is not None:
        val = raw["enrichment_padj_threshold"]
        if not _is_number(val) or val < 0 or val > 1:
            errors.append("`peaks_de.enrichment_padj_threshold` must be a number between 0 and 1")
    if "enrichment_lfc_threshold" in raw and raw["enrichment_lfc_threshold"] is not None:
        val = raw["enrichment_lfc_threshold"]
        if not _is_number(val) or val < 0:
            errors.append("`peaks_de.enrichment_lfc_threshold` must be a non-negative number")

    de_engine = raw.get("de_engine", "r_bioc")
    if de_engine not in SUPPORTED_DE_ENGINES:
        de_engine = "r_bioc"
    methods = raw.get("de_methods", DEFAULT_DE_METHODS)
    if de_engine == "local_welch":
        if "de_methods" in raw and raw["de_methods"] not in (None, []):
            errors.append(
                "`peaks_de.de_methods` is not used with `de_engine: local_welch`; "
                "omit it or use `de_engine: r_bioc`"
            )
    else:
        if not isinstance(methods, (list, tuple)) or not methods:
            errors.append("`peaks_de.de_methods` must be a non-empty list of supported methods")
        else:
            seen = set()
            for method in methods:
                if method not in SUPPORTED_DE_METHODS:
                    errors.append(
                        f"`peaks_de.de_methods` contains unsupported method {method!r}; "
                        f"supported: {', '.join(SUPPORTED_DE_METHODS)}"
                    )
                elif method in seen:
                    errors.append(f"`peaks_de.de_methods` contains duplicate method {method!r}")
                seen.add(method)
    primary = raw.get("primary_de_method")
    if primary is not None:
        allowed_primary = (
            [LOCAL_ENGINE_METHOD]
            if de_engine == "local_welch"
            else list(methods if isinstance(methods, list) else DEFAULT_DE_METHODS)
        )
        if primary not in allowed_primary:
            errors.append(
                f"`peaks_de.primary_de_method` must be one of: {', '.join(allowed_primary)}; "
                f"got {primary!r}"
            )

    sample_columns = raw.get("sample_columns")
    if sample_columns is not None:
        if not isinstance(sample_columns, list) or not sample_columns:
            errors.append("`peaks_de.sample_columns` must be a non-empty list of sample names or null")
        else:
            seen_cols = set()
            for col in sample_columns:
                if not isinstance(col, str) or not col.strip():
                    errors.append("`peaks_de.sample_columns` entries must be non-empty strings")
                    continue
                if col in seen_cols:
                    errors.append(f"`peaks_de.sample_columns` contains duplicate entry {col!r}")
                seen_cols.add(col)

    models_raw = raw.get("models")
    if models_raw is not None:
        if not isinstance(models_raw, list) or not models_raw:
            errors.append("`peaks_de.models` must be a non-empty list of model entries/strings or null")
        else:
            top_models = config.get("models") if isinstance(config.get("models"), list) else []
            refs = {}
            for m in top_models:
                if isinstance(m, dict):
                    if isinstance(m.get("slug"), str):
                        refs[m["slug"]] = m
                    if isinstance(m.get("name"), str):
                        refs[m["name"]] = m
            seen_slugs = set()
            for idx, item in enumerate(models_raw):
                prefix = f"peaks_de.models[{idx}]"
                if isinstance(item, str):
                    if not item.strip():
                        errors.append(f"{prefix} must be a non-empty model slug/name reference")
                    elif item not in refs:
                        errors.append(
                            f"{prefix} references unknown model {item!r}; configured models: "
                            + ", ".join(sorted(refs)) if refs else f"{prefix} has no configured models to reference"
                        )
                    else:
                        slug = str(refs[item].get("slug") or item)
                        if slug in seen_slugs:
                            errors.append(f"duplicate peaks_de model slug: {slug!r}")
                        seen_slugs.add(slug)
                elif isinstance(item, dict):
                    for key in item:
                        if key not in MODEL_KEYS:
                            errors.append(f"unknown model key {key!r} at {prefix}")
                    name = item.get("name")
                    slug = item.get("slug")
                    if not isinstance(name, str) or not name.strip():
                        errors.append(f"{prefix}.name is required and must be a non-empty string")
                    if not isinstance(slug, str) or not slug.strip():
                        errors.append(f"{prefix}.slug is required and must be a non-empty string")
                    elif not re.match(r"^[a-z0-9_]+$", slug):
                        errors.append(f"{prefix}.slug must match ^[a-z0-9_]+$")
                    elif slug in seen_slugs:
                        errors.append(f"duplicate peaks_de model slug: {slug!r}")
                    else:
                        seen_slugs.add(slug)
                else:
                    errors.append(f"{prefix} must be a model reference string or mapping")
    return errors


def normalize_peaks_de_config(config):
    """Return effective normalized `peaks_de` parameters merged with defaults."""
    raw = config.get("peaks_de") if isinstance(config, dict) else None
    raw = raw if isinstance(raw, dict) else {}
    params = dict(DEFAULT_PARAMS)
    for key in CONFIG_KEYS:
        if key in raw and raw[key] is not None:
            params[key] = raw[key]
    engine = params.get("de_engine") or "r_bioc"
    params["de_engine"] = engine
    if engine == "local_welch":
        params["de_methods"] = [LOCAL_ENGINE_METHOD]
        params["primary_de_method"] = LOCAL_ENGINE_METHOD
    else:
        methods = params.get("de_methods") or list(DEFAULT_DE_METHODS)
        params["de_methods"] = list(methods)
        params["primary_de_method"] = params.get("primary_de_method") or list(methods)[0]
    params["models"] = resolve_peak_models(config, raw)
    return params


def resolve_peak_models(config, raw=None):
    """Resolve peak model specs from `peaks_de.models` or top-level `models`."""
    if raw is None:
        raw = config.get("peaks_de") if isinstance(config, dict) else None
    raw = raw if isinstance(raw, dict) else {}
    top = []
    for m in (config.get("models") if isinstance(config, dict) else None) or []:
        if isinstance(m, dict) and m.get("name") is not None and m.get("slug") is not None:
            entry = {"name": str(m.get("name")), "slug": str(m.get("slug"))}
            for key in MODEL_KEYS[2:]:
                if key in m and m[key] is not None:
                    entry[key] = m[key]
            top.append(entry)
    models_raw = raw.get("models")
    if models_raw is None:
        return top
    by_ref = {}
    for m in top:
        by_ref[m["slug"]] = m
        by_ref[m["name"]] = m
    out = []
    for item in models_raw:
        if isinstance(item, str):
            src = by_ref.get(item)
            if src is not None:
                out.append({k: src[k] for k in src})
        elif isinstance(item, dict):
            entry = {"name": str(item.get("name")), "slug": str(item.get("slug"))}
            for key in MODEL_KEYS[2:]:
                if key in item and item[key] is not None:
                    entry[key] = item[key]
            out.append(entry)
    return out


# ---------------------------------------------------------------------------
# Chromosome handling / peak coordinate parsing
# ---------------------------------------------------------------------------
def normalize_chromosome(name):
    """Normalize a contig name for tolerant matching (documented policy).

    Strips a leading `chr` (case-insensitive), uppercases, drops leading zeros
    from purely numeric contigs, and unifies M/MT to `MT`.  Exact matches are
    always preferred before normalized matching.
    """
    text = str(name or "").strip()
    if not text:
        return ""
    text = re.sub(r"^chr", "", text, flags=re.IGNORECASE)
    text = text.strip().upper()
    if re.fullmatch(r"0+\d+", text):
        text = text.lstrip("0") or "0"
    if text == "M":
        text = "MT"
    return text


def parse_peak_id(peak_id, coordinate_system="one_based"):
    """Parse a peak ID carrying coordinates.

    Supported formats (documented in docs/peaks_de.md):
      * `chrom:start-end` with optional trailing `:strand`, `(+/-)` or `+/-`
      * `chrom_start_end` with optional trailing `_strand` (contig may contain
        underscores; the final numeric/gene-strand tokens are coordinates).

    `coordinate_system` is `one_based` (1-based closed) or `bed` (0-based
    half-open converted to internal 1-based closed coordinates).
    Returns `(record, error)`.
    """
    text = str(peak_id or "").strip()
    if not text:
        return None, "empty peak ID"
    match = _PEAK_ID_COLON_RE.match(text)
    if match is None:
        match = _PEAK_ID_UNDERSCORE_RE.match(text)
    if match is None:
        return None, (
            f"unsupported peak ID format {peak_id!r}; expected 'chrom:start-end[:strand]' "
            "or 'chrom_start_end[_strand]' or explicit chromosome/start/end columns"
        )
    groups = match.groupdict()
    chrom = groups.get("chrom") or ""
    if not chrom.strip():
        return None, f"peak ID {peak_id!r} has an empty chromosome"
    strand = groups.get("strand") or groups.get("strand1") or groups.get("strand2") or groups.get("strand3")
    strand = strand or "."
    if strand not in ("+", "-", "."):
        return None, f"peak ID {peak_id!r} has invalid strand {strand!r}"
    try:
        start = int(groups["start"])
        end = int(groups["end"])
    except Exception:
        return None, f"peak ID {peak_id!r} has non-integer coordinates"
    return normalize_coordinates(chrom, start, end, strand, coordinate_system, peak_id=text)


def normalize_coordinates(chrom, start, end, strand, coordinate_system, peak_id=None):
    """Validate and convert coordinates to internal 1-based inclusive."""
    if coordinate_system not in SUPPORTED_COORDINATE_SYSTEMS:
        return None, f"unsupported coordinate_system {coordinate_system!r}"
    if strand not in ("+", "-", "."):
        return None, f"invalid strand {strand!r} for peak {peak_id or ''}".strip()
    if coordinate_system == "bed":
        if start < 0:
            return None, f"BED start must be >= 0 for peak {peak_id or f'{chrom}:{start}-{end}'}"
        if end <= start:
            return None, (
                f"BED end must be greater than start for peak {peak_id or f'{chrom}:{start}-{end}'}"
            )
        start_1 = start + 1
        end_1 = end
    else:
        if start < 1:
            return None, (
                f"1-based start must be >= 1 for peak {peak_id or f'{chrom}:{start}-{end}'}"
            )
        if end < start:
            return None, (
                f"end must be >= start for peak {peak_id or f'{chrom}:{start}-{end}'}"
            )
        start_1 = start
        end_1 = end
    return {
        "chrom": str(chrom).strip(),
        "primitive_start": int(start),
        "primitive_end": int(end),
        "start": int(start_1),
        "end": int(end_1),
        "strand": strand,
        "coordinate_system": coordinate_system,
    }, None


def _find_header_column(header, aliases):
    lower = {str(h).strip().lower(): i for i, h in enumerate(header)}
    for alias in aliases:
        idx = lower.get(alias)
        if idx is not None:
            return idx
    return None


def _detect_delimiter(path):
    suffix = Path(path).suffix.lower()
    if suffix == ".csv":
        return ","
    if suffix in (".tsv", ".tab", ".txt"):
        return "\t"
    with open(path, encoding="utf-8-sig", newline="") as fh:
        first = fh.readline()
    if "\t" in first:
        return "\t"
    if "," in first:
        return ","
    return "\t"


def parse_peaks_table(
    path,
    *,
    peak_format="auto",
    coordinate_system="one_based",
    sample_columns=None,
    known_samples=None,
    fractional_policy="record",
):
    """Parse and validate a peak abundance table.

    Returns `(result, errors, warnings)` where result has `peaks` (ordered
    list), `sample_ids`, `matrix` (peak_id -> list[str] raw values), and
    recorded `n_*` diagnostics.
    """
    errors = []
    warnings = []
    p = Path(path)
    if not p.is_file():
        return None, [f"peak abundance table not found: {path}"], warnings
    delimiter = _detect_delimiter(p)
    try:
        with open(p, encoding="utf-8-sig", newline="") as fh:
            reader = csv.reader(fh, delimiter=delimiter)
            rows = [row for row in reader]
    except Exception as exc:
        return None, [f"cannot read peak abundance table {path}: {exc}"], warnings
    rows = [r for r in rows if any(str(c).strip() for c in r)]
    if not rows:
        return None, [f"peak abundance table is empty: {path}"], warnings
    header = [str(c).strip() for c in rows[0]]
    data_rows = rows[1:]
    if not data_rows:
        return None, [f"peak abundance table has no data rows: {path}"], warnings
    if any(not h for h in header):
        errors.append(f"peak abundance table has an empty header column: {path}")
    if len(set(header)) != len(header):
        errors.append("peak abundance table has duplicate column names")

    idx_id = _find_header_column(header, COORDINATE_COLUMN_ALIASES["peak_id"])
    idx_chrom = _find_header_column(header, COORDINATE_COLUMN_ALIASES["chrom"])
    idx_start = _find_header_column(header, COORDINATE_COLUMN_ALIASES["start"])
    idx_end = _find_header_column(header, COORDINATE_COLUMN_ALIASES["end"])
    idx_strand = _find_header_column(header, COORDINATE_COLUMN_ALIASES["strand"])
    has_coord_columns = idx_chrom is not None and idx_start is not None and idx_end is not None
    metadata_indices = {
        i
        for i in (idx_id, idx_chrom, idx_start, idx_end, idx_strand)
        if i is not None
    }

    if peak_format == "coordinate_columns":
        if not has_coord_columns:
            errors.append(
                "peak_format=coordinate_columns requires chromosome, start and end columns "
                "(accepted aliases: chr/chrom/chromosome/seqname, start/peak_start, end/peak_end)"
            )
            return None, errors, warnings
        mode = "coordinate_columns"
    elif peak_format == "id_coordinates":
        if idx_id is None:
            errors.append(
                "peak_format=id_coordinates requires a peak ID column "
                "(peak_id/peak/id/name/region)"
            )
            return None, errors, warnings
        mode = "id_coordinates"
    else:
        if has_coord_columns:
            mode = "coordinate_columns"
        elif idx_id is not None:
            mode = "id_coordinates"
        else:
            errors.append(
                "cannot determine peak coordinates: provide peak IDs with coordinates "
                "(e.g. chr1:1000-2000) or chromosome/start/end columns"
            )
            return None, errors, warnings

    if idx_id is None and mode == "coordinate_columns":
        # Coordinates and generated IDs.
        pass
    sample_indices = [i for i in range(len(header)) if i not in metadata_indices]
    if sample_columns is not None:
        missing_cols = [c for c in sample_columns if c not in header]
        if missing_cols:
            errors.append(
                "declared `peaks_de.sample_columns` not found in peak table: "
                + ", ".join(missing_cols)
            )
            return None, errors, warnings
        idx_by_name = {h: i for i, h in enumerate(header)}
        sample_indices = [idx_by_name[c] for c in sample_columns]
    if not sample_indices:
        errors.append(
            "peak abundance table has no sample columns (columns other than peak metadata)"
        )
        return None, errors, warnings
    sample_ids = [header[i] for i in sample_indices]
    if len(set(sample_ids)) != len(sample_ids):
        errors.append("peak abundance table has duplicate sample column names")
    if known_samples is not None:
        known = {str(s).strip() for s in known_samples if str(s).strip()}
        unknown = [s for s in sample_ids if s not in known]
        if unknown:
            warnings.append(
                _warn(
                    "sample_columns_not_in_sample_sheet",
                    f"{len(unknown)} peak abundance sample column(s) are not in the configured "
                    f"sample sheet: {', '.join(unknown[:5])}",
                    samples=unknown[:20],
                )
            )
    if mode == "coordinate_columns":
        # Any extra non-coordinate column is treated as a sample column and must be numeric.
        pass

    peaks = []
    matrix = {}
    seen_ids = set()
    coordinate_errors = []
    numeric_errors = []
    non_integer_values = 0
    n_values = 0
    for row_no, row in enumerate(data_rows, start=2):
        if len(row) < len(header):
            row = list(row) + [""] * (len(header) - len(row))
        raw_id = str(row[idx_id]).strip() if idx_id is not None else ""
        chrom = str(row[idx_chrom]).strip() if idx_chrom is not None else ""
        start_raw = str(row[idx_start]).strip() if idx_start is not None else ""
        end_raw = str(row[idx_end]).strip() if idx_end is not None else ""
        strand = str(row[idx_strand]).strip() if idx_strand is not None else ""
        if strand in ("", "NA", "na", "None", "null", "."):
            strand = "."
        if mode == "coordinate_columns":
            try:
                if not chrom:
                    raise ValueError("empty chromosome")
                start_val = int(start_raw)
                end_val = int(end_raw)
            except Exception:
                coordinate_errors.append(
                    f"row {row_no}: invalid coordinate columns chr={chrom!r}, "
                    f"start={start_raw!r}, end={end_raw!r}"
                )
                continue
            if not raw_id:
                raw_id = f"{chrom}:{start_raw}-{end_raw}" + (f":{strand}" if strand != "." else "")
            rec, err = normalize_coordinates(
                chrom, start_val, end_val, strand, coordinate_system, peak_id=raw_id
            )
            if err:
                coordinate_errors.append(f"row {row_no}: {err}")
                continue
        else:
            rec, err = parse_peak_id(raw_id, coordinate_system)
            if err:
                coordinate_errors.append(f"row {row_no}: {err}")
                continue
            raw_id = str(raw_id).strip()
        if raw_id in seen_ids:
            coordinate_errors.append(f"row {row_no}: duplicate peak ID {raw_id!r}")
            continue
        seen_ids.add(raw_id)
        peak = {"peak_id": raw_id, **rec}
        vals = []
        for idx in sample_indices:
            token = str(row[idx]).strip() if idx < len(row) else ""
            if token == "" or token.lower() in ("na", "nan", "null", "none"):
                numeric_errors.append(
                    f"row {row_no} ({raw_id}), sample {header[idx]!r}: missing/non-numeric value {token!r}"
                )
                vals.append(None)
                continue
            try:
                val = float(token)
            except Exception:
                numeric_errors.append(
                    f"row {row_no} ({raw_id}), sample {header[idx]!r}: non-numeric value {token!r}"
                )
                vals.append(None)
                continue
            if not math.isfinite(val):
                numeric_errors.append(
                    f"row {row_no} ({raw_id}), sample {header[idx]!r}: non-finite value {token!r}"
                )
                vals.append(None)
                continue
            if val < 0:
                numeric_errors.append(
                    f"row {row_no} ({raw_id}), sample {header[idx]!r}: negative abundance {token!r}"
                )
                vals.append(None)
                continue
            n_values += 1
            if abs(val - round(val)) > 1e-9:
                non_integer_values += 1
            vals.append(val)
        peaks.append(peak)
        matrix[raw_id] = vals

    if coordinate_errors:
        errors.extend(coordinate_errors[:20])
        if len(coordinate_errors) > 20:
            errors.append(f"... and {len(coordinate_errors) - 20} more coordinate/ID error(s)")
    if numeric_errors:
        errors.extend(numeric_errors[:20])
        if len(numeric_errors) > 20:
            errors.append(f"... and {len(numeric_errors) - 20} more invalid numeric value(s)")
    if errors:
        return None, errors, warnings
    if not peaks:
        return None, ["peak abundance table contains no valid peak rows"], warnings
    if non_integer_values:
        if fractional_policy == "reject":
            errors.append(
                f"peak abundance table contains {non_integer_values} non-integer value(s); "
                "fractional_policy=reject"
            )
        else:
            warnings.append(
                _warn(
                    "peaks_non_integer_values",
                    f"peak abundance table contains {non_integer_values} non-integer numeric "
                    "value(s) (accepted as abundance; DESeq2 requires integer counts)",
                    severity="warning",
                    n_non_integer=non_integer_values,
                )
            )
    result = {
        "peaks": peaks,
        "sample_ids": sample_ids,
        "matrix": matrix,
        "peak_format_detected": mode,
        "coordinate_system": coordinate_system,
        "n_peaks": len(peaks),
        "n_values": n_values,
        "n_non_integer_values": non_integer_values,
        "delimiter": "comma" if delimiter == "," else "tab",
    }
    return result, [], warnings


# ---------------------------------------------------------------------------
# GTF parsing
# ---------------------------------------------------------------------------
_ATTR_RE = re.compile(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"')
_ATTR_BARE_RE = re.compile(r"([A-Za-z0-9_.:-]+)=([^;\s]+)")


def parse_gtf(path, feature="gene", gene_id_attr="gene_id", gene_name_attr="gene_name"):
    """Parse a GTF and return merged gene intervals plus diagnostics."""
    errors = []
    warnings = []
    p = Path(path)
    if not p.is_file():
        return None, [f"GTF file not found: {path}"], warnings
    records = []
    invalid_rows = []
    missing_gene_id = 0
    total_rows = 0
    feature_counts = {}
    try:
        with open(p, encoding="utf-8-sig") as fh:
            for lineno, line in enumerate(fh, start=1):
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                parts = line.rstrip("\n\r").split("\t")
                if len(parts) < 9:
                    invalid_rows.append(f"line {lineno}: fewer than 9 tab-separated columns")
                    continue
                total_rows += 1
                feat = parts[2].strip()
                feature_counts[feat] = feature_counts.get(feat, 0) + 1
                if feature and feat != feature:
                    continue
                try:
                    start = int(parts[3])
                    end = int(parts[4])
                except Exception:
                    invalid_rows.append(f"line {lineno}: non-integer start/end")
                    continue
                if start < 1 or end < start:
                    invalid_rows.append(f"line {lineno}: invalid interval {start}-{end}")
                    continue
                strand = parts[6].strip() if len(parts) > 6 else "."
                if strand not in ("+", "-", "."):
                    strand = "."
                attrs = parts[8]
                attr_map = {}
                for key, val in _ATTR_RE.findall(attrs):
                    attr_map.setdefault(key, val)
                for key, val in _ATTR_BARE_RE.findall(attrs):
                    attr_map.setdefault(key, val.strip('"'))
                gene_id = (attr_map.get(gene_id_attr) or "").strip()
                if not gene_id:
                    missing_gene_id += 1
                    continue
                gene_name = (attr_map.get(gene_name_attr) or "").strip() or gene_id
                chrom = parts[0].strip()
                if not chrom:
                    invalid_rows.append(f"line {lineno}: empty chromosome")
                    continue
                records.append(
                    {
                        "chrom_raw": chrom,
                        "chrom": normalize_chromosome(chrom),
                        "gene_id": gene_id,
                        "gene_name": gene_name,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "feature": feat,
                        "line": lineno,
                    }
                )
    except Exception as exc:
        return None, [f"cannot read GTF {path}: {exc}"], warnings
    if invalid_rows:
        warnings.append(
            _warn(
                "gtf_invalid_rows",
                f"{len(invalid_rows)} malformed GTF row(s) skipped (first: {invalid_rows[0]})",
                n_invalid=len(invalid_rows),
            )
        )
    if missing_gene_id:
        warnings.append(
            _warn(
                "gtf_missing_gene_id",
                f"{missing_gene_id} GTF row(s) of feature {feature!r} lack `{gene_id_attr}` "
                "and were skipped",
                n_rows=missing_gene_id,
            )
        )
    if not records:
        available = ", ".join(
            f"{k} ({v})" for k, v in sorted(feature_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:8]
        )
        errors.append(
            f"no usable `{feature}` features with `{gene_id_attr}` found in GTF {path}"
            + (f"; observed feature types: {available}" if available else "")
        )
        return None, errors, warnings
    # Merge multiple feature rows per gene (e.g. transcript/exon feature types).
    merged = {}
    for rec in records:
        key = (rec["gene_id"], rec["chrom_raw"], rec["strand"])
        cur = merged.get(key)
        if cur is None:
            merged[key] = {
                "gene_id": rec["gene_id"],
                "gene_name": rec["gene_name"],
                "chrom_raw": rec["chrom_raw"],
                "chrom": rec["chrom"],
                "start": rec["start"],
                "end": rec["end"],
                "strand": rec["strand"],
                "n_features": 1,
            }
        else:
            cur["start"] = min(cur["start"], rec["start"])
            cur["end"] = max(cur["end"], rec["end"])
            cur["n_features"] += 1
    genes = sorted(
        merged.values(),
        key=lambda g: (g["chrom"], g["start"], g["end"], g["gene_id"], g["strand"]),
    )
    unstranded = sum(1 for g in genes if g["strand"] == ".")
    if unstranded:
        warnings.append(
            _warn(
                "gtf_unstranded_genes",
                f"{unstranded} gene feature(s) have no strand '.'; promoter windows use the "
                "gene start as TSS (documented unstranded convention)",
                severity="info",
                n_unstranded=unstranded,
            )
        )
    result = {
        "genes": genes,
        "feature": feature,
        "feature_counts": feature_counts,
        "n_genes": len({g["gene_id"] for g in genes}),
        "n_gene_intervals": len(genes),
        "n_rows_total": total_rows,
        "n_invalid_rows": len(invalid_rows),
        "n_missing_gene_id": missing_gene_id,
        "n_unstranded": unstranded,
    }
    return result, [], warnings


# ---------------------------------------------------------------------------
# Peak-to-gene mapping
# ---------------------------------------------------------------------------
def _interval_overlap(a_start, a_end, b_start, b_end):
    start = max(a_start, b_start)
    end = min(a_end, b_end)
    if start <= end:
        return start, end, end - start + 1
    return None, None, 0


def promoter_window(gene, upstream, downstream):
    if gene["strand"] == "-":
        tss = gene["end"]
        start = tss - downstream
        end = tss + upstream
    else:
        tss = gene["start"]
        start = tss - upstream
        end = tss + downstream
    if start < 1:
        start = 1
    if end < start:
        end = start
    return start, end


def find_overlapping_peaks(peaks):
    """Return deterministic pairwise overlapping peak intervals."""
    ordered = sorted(
        peaks, key=lambda p: (p["chrom"], p["start"], p["end"], p["peak_id"])
    )
    pairs = []
    by_chrom = {}
    for peak in ordered:
        by_chrom.setdefault(peak["chrom"], []).append(peak)
    for chrom in sorted(by_chrom):
        items = by_chrom[chrom]
        active = []
        for peak in items:
            active = [a for a in active if a["end"] >= peak["start"]]
            for other in active:
                o_start, o_end, bp = _interval_overlap(
                    other["start"], other["end"], peak["start"], peak["end"]
                )
                if bp <= 0:
                    continue
                if (
                    other["start"] == peak["start"]
                    and other["end"] == peak["end"]
                ):
                    relation = "identical"
                elif (
                    other["start"] <= peak["start"]
                    and other["end"] >= peak["end"]
                ) or (
                    peak["start"] <= other["start"]
                    and peak["end"] >= other["end"]
                ):
                    relation = "nested"
                else:
                    relation = "partial"
                if other["peak_id"] <= peak["peak_id"]:
                    a, b = other["peak_id"], peak["peak_id"]
                else:
                    a, b = peak["peak_id"], other["peak_id"]
                pairs.append(
                    {
                        "peak_id_1": a,
                        "peak_id_2": b,
                        "chrom": chrom,
                        "overlap_bp": bp,
                        "relation": relation,
                    }
                )
            active.append(peak)
    pairs.sort(
        key=lambda p: (
            p["chrom"],
            p["peak_id_1"],
            p["peak_id_2"],
            p["overlap_bp"],
        )
    )
    return pairs


def map_peaks_to_genes(peaks, gtf, params, warnings=None):
    """Map peaks to genes using documented promoter/gene-body/strand rules."""
    warnings = warnings if warnings is not None else []
    genes = gtf["genes"]
    feature_mode = params["overlap_mode"]
    strand_rule = params["strand_rule"]
    upstream = int(params["promoter_upstream"])
    downstream = int(params["promoter_downstream"])
    chrom_mode = params["chromosome_mode"]
    multi_policy = params["multi_gene_peak"]

    # Build chromosome lookup tables.  Exact raw contig names are always
    # preferred; normalized matching is allowed only when unique.
    raw_to_genes = {}
    norm_to_raws = {}
    for gene in genes:
        raw_to_genes.setdefault(gene["chrom_raw"], []).append(gene)
        norm_to_raws.setdefault(normalize_chromosome(gene["chrom_raw"]), set()).add(
            gene["chrom_raw"]
        )
    ambiguous_norm = {k for k, v in norm_to_raws.items() if len(v) > 1}
    if ambiguous_norm:
        warnings.append(
            _warn(
                "gtf_ambiguous_normalized_chromosomes",
                f"{len(ambiguous_norm)} normalized chromosome name(s) map to multiple GTF "
                f"contigs and are only matched exactly: {', '.join(sorted(ambiguous_norm)[:5])}",
                chromosomes=sorted(ambiguous_norm)[:20],
            )
        )

    stats = {
        "n_peaks": len(peaks),
        "n_peaks_mapped": 0,
        "n_peaks_unmapped": 0,
        "n_peak_gene_pairs": 0,
        "n_multi_gene_peaks": 0,
        "n_multi_gene_peaks_excluded": 0,
        "n_genes_with_peaks": 0,
        "n_antisense_pairs": 0,
        "n_nested_peak_in_gene": 0,
        "n_nested_gene_in_peak": 0,
        "n_partial_overlap": 0,
        "n_overlapping_peak_pairs": 0,
        "chromosome_exact_matches": 0,
        "chromosome_normalized_matches": 0,
        "chromosome_not_in_gtf": 0,
        "chromosome_mismatch": 0,
        "chromosome_ambiguous": 0,
        "chromosome_normalization_map": {},
        "unmapped_reasons": {},
        "strand_excluded": 0,
    }

    def _bump(reason):
        stats["unmapped_reasons"][reason] = stats["unmapped_reasons"].get(reason, 0) + 1

    overlap_pairs = find_overlapping_peaks(peaks)
    overlap_ids = {}
    for pair in overlap_pairs:
        overlap_ids.setdefault(pair["peak_id_1"], []).append(pair["peak_id_2"])
        overlap_ids.setdefault(pair["peak_id_2"], []).append(pair["peak_id_1"])
    stats["n_overlapping_peak_pairs"] = len(overlap_pairs)
    if overlap_pairs:
        warnings.append(
            _warn(
                "peaks_overlapping",
                f"{len(overlap_pairs)} overlapping/nested peak pair(s) detected; reported in "
                f"{OVERLAPPING_FILENAME}",
                n_pairs=len(overlap_pairs),
            )
        )

    mapping_rows = []
    unmapped_rows = []
    multi_rows = []
    mapped_genewise = {}

    for peak in sorted(peaks, key=lambda p: (p["chrom"], p["start"], p["end"], p["peak_id"])):
        pid = peak["peak_id"]
        raw_chrom = peak["chrom"]
        chrom_genes = []
        resolved_raw = None
        resolution = None
        if chrom_mode == "strict":
            if raw_chrom in raw_to_genes:
                resolved_raw = raw_chrom
                resolution = "exact"
            else:
                # Distinguish near-mismatch (would match after normalization).
                norm = normalize_chromosome(raw_chrom)
                if norm in norm_to_raws:
                    resolution = "mismatch"
                else:
                    resolution = "not_in_gtf"
        else:
            if raw_chrom in raw_to_genes:
                resolved_raw = raw_chrom
                resolution = "exact"
            else:
                norm = normalize_chromosome(raw_chrom)
                raws = norm_to_raws.get(norm)
                if raws and len(raws) == 1:
                    resolved_raw = next(iter(raws))
                    resolution = "normalized"
                elif raws and len(raws) > 1:
                    resolution = "ambiguous"
                elif norm in norm_to_raws and norm_to_raws[norm]:
                    resolved_raw = next(iter(norm_to_raws[norm]))
                    resolution = "normalized"
                else:
                    resolution = "not_in_gtf"
        candidates = []
        excluded_by_strand = False
        if resolution == "exact" or resolution == "normalized":
            if resolution == "exact":
                stats["chromosome_exact_matches"] += 1
            else:
                stats["chromosome_normalized_matches"] += 1
                stats["chromosome_normalization_map"][raw_chrom] = resolved_raw
            chrom_genes = raw_to_genes.get(resolved_raw, [])
            for gene in chrom_genes:
                if gene["strand"] == ".":
                    p_start, p_end = promoter_window(gene, upstream, downstream)
                else:
                    p_start, p_end = promoter_window(gene, upstream, downstream)
                body_o_start, body_o_end, body_bp = _interval_overlap(
                    peak["start"], peak["end"], gene["start"], gene["end"]
                )
                prom_o_start, prom_o_end, prom_bp = _interval_overlap(
                    peak["start"], peak["end"], p_start, p_end
                )
                if body_bp <= 0 and prom_bp <= 0:
                    continue
                if feature_mode == "promoter" and prom_bp <= 0:
                    continue
                if feature_mode == "gene_body" and body_bp <= 0:
                    continue
                # Overlap type for the selected window(s).
                if prom_bp > 0 and body_bp > 0:
                    overlap_type = "promoter_and_gene_body"
                elif prom_bp > 0:
                    overlap_type = "promoter"
                else:
                    overlap_type = "gene_body"
                overlap_bp = max(prom_bp, body_bp)
                peak_len = peak["end"] - peak["start"] + 1
                nested_peak_in_gene = bool(
                    peak["start"] >= gene["start"] and peak["end"] <= gene["end"]
                )
                nested_gene_in_peak = bool(
                    gene["start"] >= peak["start"] and gene["end"] <= peak["end"]
                )
                partial = bool(
                    not nested_peak_in_gene and not nested_gene_in_peak
                )
                antisense = bool(
                    peak["strand"] in ("+", "-")
                    and gene["strand"] in ("+", "-")
                    and peak["strand"] != gene["strand"]
                )
                strand_ok = True
                if strand_rule == "match":
                    if peak["strand"] not in ("+", "-"):
                        strand_ok = False
                    elif gene["strand"] not in ("+", "-"):
                        strand_ok = False
                    elif peak["strand"] != gene["strand"]:
                        strand_ok = False
                elif strand_rule == "opposite":
                    if peak["strand"] not in ("+", "-"):
                        strand_ok = False
                    elif gene["strand"] not in ("+", "-"):
                        strand_ok = False
                    elif peak["strand"] == gene["strand"]:
                        strand_ok = False
                if not strand_ok:
                    stats["strand_excluded"] += 1
                    excluded_by_strand = True
                    continue
                candidates.append(
                    {
                        "peak": peak,
                        "gene": gene,
                        "overlap_type": overlap_type,
                        "overlap_bp": overlap_bp,
                        "peak_overlap_fraction": round(overlap_bp / max(peak_len, 1), 6),
                        "promoter_start": p_start,
                        "promoter_end": p_end,
                        "promoter_overlap_bp": prom_bp,
                        "body_overlap_bp": body_bp,
                        "nested_peak_in_gene": nested_peak_in_gene,
                        "nested_gene_in_peak": nested_gene_in_peak,
                        "partial_overlap": partial,
                        "antisense": antisense,
                    }
                )
        n_overlaps = len(overlap_ids.get(pid, []))
        if not candidates:
            if resolution == "mismatch":
                reason = "chromosome_mismatch"
                stats["chromosome_mismatch"] += 1
            elif resolution == "not_in_gtf":
                reason = "chromosome_not_in_gtf"
                stats["chromosome_not_in_gtf"] += 1
            elif resolution == "ambiguous":
                reason = "chromosome_ambiguous"
                stats["chromosome_ambiguous"] += 1
            elif excluded_by_strand:
                reason = "strand_excluded"
            else:
                reason = "no_overlap"
            stats["n_peaks_unmapped"] += 1
            _bump(reason)
            row = _mapping_row(peak, None, None, mapped=False, reason=reason, n_overlaps=n_overlaps)
            mapping_rows.append(row)
            unmapped_rows.append(
                {
                    "peak_id": pid,
                    "chromosome": raw_chrom,
                    "start": peak["start"],
                    "end": peak["end"],
                    "strand": peak["strand"],
                    "mapping_reason": reason,
                    "n_overlapping_genes": 0,
                    "overlaps_other_peaks": n_overlaps,
                    "detail": (
                        f"GTF contig resolution={resolution}, strand_rule={strand_rule}, "
                        f"overlap_mode={feature_mode}"
                    ),
                }
            )
            continue

        # Multiple candidate genes: report all candidates; assign or exclude.
        n_genes = len(candidates)
        multi_gene = n_genes > 1
        if multi_gene:
            stats["n_multi_gene_peaks"] += 1
            for cand in candidates:
                multi_rows.append(
                    {
                        "peak_id": pid,
                        "chromosome": raw_chrom,
                        "start": peak["start"],
                        "end": peak["end"],
                        "strand": peak["strand"],
                        "gene_id": cand["gene"]["gene_id"],
                        "gene_name": cand["gene"]["gene_name"],
                        "overlap_type": cand["overlap_type"],
                        "overlap_bp": cand["overlap_bp"],
                        "antisense": int(cand["antisense"]),
                        "assigned": 0 if multi_policy == "exclude" else 1,
                    }
                )
        if multi_gene and multi_policy == "exclude":
            stats["n_multi_gene_peaks_excluded"] += 1
            stats["n_peaks_unmapped"] += 1
            _bump("multi_gene_excluded")
            row = _mapping_row(
                peak, None, None, mapped=False, reason="multi_gene_excluded",
                n_overlaps=n_overlaps, multi_gene=True,
            )
            mapping_rows.append(row)
            unmapped_rows.append(
                {
                    "peak_id": pid,
                    "chromosome": raw_chrom,
                    "start": peak["start"],
                    "end": peak["end"],
                    "strand": peak["strand"],
                    "mapping_reason": "multi_gene_excluded",
                    "n_overlapping_genes": n_genes,
                    "overlaps_other_peaks": n_overlaps,
                    "detail": "multi_gene_peak=exclude; candidate genes: "
                    + ", ".join(sorted(c["gene"]["gene_id"] for c in candidates)),
                }
            )
            continue
        stats["n_peaks_mapped"] += 1
        for cand in candidates:
            gene = cand["gene"]
            stats["n_peak_gene_pairs"] += 1
            mapped_genewise.setdefault(gene["gene_id"], set()).add(pid)
            if cand["antisense"]:
                stats["n_antisense_pairs"] += 1
            if cand["nested_peak_in_gene"]:
                stats["n_nested_peak_in_gene"] += 1
            if cand["nested_gene_in_peak"]:
                stats["n_nested_gene_in_peak"] += 1
            if cand["partial_overlap"]:
                stats["n_partial_overlap"] += 1
            mapping_rows.append(
                _mapping_row(
                    peak,
                    gene,
                    cand,
                    mapped=True,
                    reason="",
                    n_overlaps=n_overlaps,
                    multi_gene=multi_gene,
                )
            )
    stats["n_genes_with_peaks"] = len(mapped_genewise)
    # Deterministic ordering.
    mapping_rows.sort(
        key=lambda r: (
            r["chromosome"],
            int(r["start"]),
            int(r["end"]),
            r["peak_id"],
            0 if r["mapped"] else 1,
            r.get("gene_id") or "",
        )
    )
    unmapped_rows.sort(key=lambda r: (r["chromosome"], int(r["start"]), int(r["end"]), r["peak_id"]))
    multi_rows.sort(key=lambda r: (r["chromosome"], int(r["start"]), int(r["end"]), r["peak_id"], r["gene_id"]))

    if stats["n_peaks_unmapped"]:
        warnings.append(
            _warn(
                "peaks_unmapped",
                f"{stats['n_peaks_unmapped']} of {stats['n_peaks']} peak(s) were not mapped to "
                f"genes; see {UNMAPPED_FILENAME}",
                unmapped_reasons=dict(sorted(stats["unmapped_reasons"].items())),
            )
        )
    if stats["chromosome_not_in_gtf"] or stats["chromosome_mismatch"]:
        warnings.append(
            _warn(
                "chromosome_mismatch",
                f"{stats['chromosome_not_in_gtf']} peak(s) reference chromosomes absent from the "
                f"GTF and {stats['chromosome_mismatch']} mismatch under chromosome_mode=strict",
                not_in_gtf=stats["chromosome_not_in_gtf"],
                strict_mismatch=stats["chromosome_mismatch"],
            )
        )
    if stats["chromosome_normalized_matches"]:
        warnings.append(
            _warn(
                "chromosome_normalized",
                f"{stats['chromosome_normalized_matches']} peak(s) required chromosome name "
                "normalization (e.g. chr prefix/case) to match GTF contigs",
                severity="info",
                normalization_map=dict(sorted(stats["chromosome_normalization_map"].items())),
            )
        )
    if stats["n_multi_gene_peaks"]:
        warnings.append(
            _warn(
                "peaks_multi_gene",
                f"{stats['n_multi_gene_peaks']} peak(s) overlap multiple genes/candidates "
                f"(multi_gene_peak={multi_policy}); see {MULTI_FILENAME}",
                n_multi_gene_peaks=stats["n_multi_gene_peaks"],
                multi_gene_peak=multi_policy,
            )
        )
    if stats["n_antisense_pairs"]:
        warnings.append(
            _warn(
                "peaks_antisense",
                f"{stats['n_antisense_pairs']} mapped peak-gene pair(s) are antisense "
                "(peak and gene have opposite known strands); flagged in mapping table",
                n_antisense_pairs=stats["n_antisense_pairs"],
            )
        )
    if stats["n_nested_peak_in_gene"] or stats["n_nested_gene_in_peak"]:
        warnings.append(
            _warn(
                "peaks_nested",
                f"nested overlaps detected: peak_in_gene={stats['n_nested_peak_in_gene']}, "
                f"gene_in_peak={stats['n_nested_gene_in_peak']}",
                severity="info",
                n_nested_peak_in_gene=stats["n_nested_peak_in_gene"],
                n_nested_gene_in_peak=stats["n_nested_gene_in_peak"],
            )
        )
    return mapping_rows, unmapped_rows, multi_rows, overlap_pairs, mapped_genewise, stats


def _mapping_row(peak, gene, cand, *, mapped, reason, n_overlaps=0, multi_gene=False):
    row = {
        "peak_id": peak["peak_id"],
        "chromosome": peak["chrom"],
        "start": peak["start"],
        "end": peak["end"],
        "strand": peak["strand"],
        "mapped": 1 if mapped else 0,
        "mapping_reason": reason,
        "gene_id": gene["gene_id"] if gene else "",
        "gene_name": gene["gene_name"] if gene else "",
        "gene_chromosome": gene["chrom_raw"] if gene else "",
        "gene_start": gene["start"] if gene else "",
        "gene_end": gene["end"] if gene else "",
        "gene_strand": gene["strand"] if gene else "",
        "overlap_type": cand["overlap_type"] if cand else "",
        "promoter_window_start": cand["promoter_start"] if cand else "",
        "promoter_window_end": cand["promoter_end"] if cand else "",
        "overlap_bp": cand["overlap_bp"] if cand else 0,
        "overlap_fraction_peak": cand["peak_overlap_fraction"] if cand else 0,
        "nested_peak_in_gene": int(cand["nested_peak_in_gene"]) if cand else 0,
        "nested_gene_in_peak": int(cand["nested_gene_in_peak"]) if cand else 0,
        "partial_overlap": int(cand["partial_overlap"]) if cand else 0,
        "antisense": int(cand["antisense"]) if cand else 0,
        "multi_gene_peak": int(bool(multi_gene)) if mapped else 0,
        "overlaps_other_peaks": n_overlaps,
    }
    return row


# ---------------------------------------------------------------------------
# Peak-level differential expression
# ---------------------------------------------------------------------------
def _normal_cdf(value):
    return 0.5 * (1.0 + math.erf(value / math.sqrt(2.0)))


def _betacf(a, b, x):
    max_iter = 200
    eps = 3e-14
    fpmin = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _regularized_beta(x, a, b):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def student_t_two_sided_pvalue(t_stat, df):
    if t_stat is None or df is None or df <= 0 or not math.isfinite(t_stat):
        return None
    x = df / (df + t_stat * t_stat)
    if x <= 0.0:
        return 0.0
    return max(0.0, min(1.0, _regularized_beta(x, df / 2.0, 0.5)))


def bh_adjust(pvalues):
    """Benjamini-Hochberg adjustment preserving NA positions."""
    indexed = [(i, p) for i, p in enumerate(pvalues) if p is not None and math.isfinite(p)]
    m = len(indexed)
    out = [None] * len(pvalues)
    if m == 0:
        return out
    indexed.sort(key=lambda item: (item[1], item[0]))
    running = 1.0
    for rank in range(m, 0, -1):
        idx, p = indexed[rank - 1]
        val = min(running, p * m / rank)
        running = val
        out[idx] = max(0.0, min(1.0, val))
    return out


def _limma_regression_placeholder():
    return None


def run_local_welch_engine(peak_data, model, samples_table, sample_path):
    """Deterministic local two-group Welch t-test engine (documented for tests).

    Operates on log2(CPM+1) computed from the peak table columns used by the
    model.  Only single-factor two-group comparisons are supported; anything
    else is rejected with an explicit status/error (never silently replaced by
    another method).  Result tables are returned in memory and later written
    to `peak_de_<method>.tsv` by the caller.
    """
    info = {
        "engine": "local_welch",
        "status": "error",
        "status_detail": None,
        "warnings": [],
        "methods": {},
        "design": {},
        "samples_used": [],
    }
    spec = model
    name = str(spec.get("name") or "").strip()
    sample_ids = [str(s) for s in samples_table["sample_ids"]]
    sample_rows = samples_table["rows"]
    formula = spec.get("formula")
    contrast = spec.get("contrast")
    predictor = None
    if isinstance(formula, str) and formula.strip():
        ftext = formula.strip()
        if "+" in ftext or "*" in ftext or ":" in ftext or "(" in ftext:
            info["status_detail"] = (
                "local_welch engine supports only a single predictor (~ factor); "
                f"model {name!r} uses formula {formula!r}. Use de_engine: r_bioc."
            )
            return info, {}
        match = re.match(r"^~?\s*`?([^`\s]+)`?\s*$", ftext)
        if not match:
            info["status_detail"] = f"cannot parse single-predictor formula {formula!r}"
            return info, {}
        predictor = match.group(1)
    else:
        if "+" in name:
            info["status_detail"] = (
                "local_welch engine supports only two-group models (model name must not contain '+'); "
                "use de_engine: r_bioc for multi-predictor designs."
            )
            return info, {}
        predictor = name
    if not predictor or predictor not in samples_table["columns"]:
        info["status_detail"] = (
            f"predictor {predictor!r} for model {name!r} not found in sample sheet columns: "
            + ", ".join(samples_table["columns"])
        )
        return info, {}
    num_pat = None
    den_pat = None
    if isinstance(contrast, dict):
        c_factor = str(contrast.get("factor") or "").strip()
        if c_factor and c_factor != predictor:
            info["status_detail"] = (
                f"contrast factor {c_factor!r} does not match the single predictor {predictor!r}"
            )
            return info, {}
        num_pat = str(contrast.get("numerator"))
        den_pat = str(contrast.get("denominator"))
    elif isinstance(contrast, (list, tuple)) and len(contrast) == 3:
        if str(contrast[0]) != predictor:
            info["status_detail"] = (
                f"contrast factor {contrast[0]!r} does not match predictor {predictor!r}"
            )
            return info, {}
        num_pat = str(contrast[1])
        den_pat = str(contrast[2])
    elif contrast is not None:
        info["status_detail"] = "invalid contrast specification for local_welch engine"
        return info, {}
    want = [s for s in sample_ids if s in sample_rows]
    if len(want) != len(sample_ids):
        missing = [s for s in sample_ids if s not in sample_rows]
        info["status_detail"] = "sample(s) in peak table not found in sample sheet: " + ", ".join(missing[:10])
        return info, {}
    values = []
    for sid in sample_ids:
        raw = sample_rows[sid].get(predictor)
        text = "" if raw is None else str(raw).strip()
        if text == "" or text.lower() in ("na", "nan", "null", "none"):
            continue
        values.append((sid, text))
    if not values:
        info["status_detail"] = f"no samples with non-missing values for predictor {predictor!r}"
        return info, {}
    unique_vals = sorted({v for _sid, v in values})
    if len(unique_vals) != 2:
        info["status_detail"] = (
            f"local_welch requires exactly two groups for predictor {predictor!r}; "
            f"observed {len(unique_vals)} distinct value(s): {', '.join(unique_vals[:5])}"
        )
        return info, {}
    if num_pat is None and den_pat is None:
        den_val, num_val = unique_vals[0], unique_vals[1]
    else:
        num_val, den_val = str(num_pat), str(den_pat)
        if num_val == den_val:
            info["status_detail"] = "contrast numerator and denominator must differ"
            return info, {}
        if num_val not in unique_vals or den_val not in unique_vals:
            info["status_detail"] = (
                f"contrast levels {num_val!r}/{den_val!r} not found among observed values: "
                + ", ".join(unique_vals)
            )
            return info, {}
    num_samples = [sid for sid, val in values if val == num_val]
    den_samples = [sid for sid, val in values if val == den_val]
    if len(num_samples) < 2 or len(den_samples) < 2:
        info["status_detail"] = (
            "local_welch requires at least 2 samples per group; got "
            f"numerator={len(num_samples)}, denominator={len(den_samples)}"
        )
        return info, {}
    samples_used = [sid for sid in sample_ids if sid in set(num_samples) | set(den_samples)]
    info["samples_used"] = samples_used
    info["design"] = {
        "engine": "local_welch",
        "predictor": predictor,
        "group_numerator": num_val,
        "group_denominator": den_val,
        "formula": f"~ {predictor}",
        "samples_numerator": num_samples,
        "samples_denominator": den_samples,
    }
    col_index = {sid: i for i, sid in enumerate(peak_data["sample_ids"])}
    use_cols = [col_index[sid] for sid in samples_used]
    # Library size normalization across all peaks for the model samples.
    lib_sizes = []
    for col in use_cols:
        total = 0.0
        for peak in peak_data["peaks"]:
            total += float(peak_data["matrix"][peak["peak_id"]][col])
        lib_sizes.append(total)
    zero_lib = [samples_used[i] for i, total in enumerate(lib_sizes) if total <= 0]
    if zero_lib:
        info["status_detail"] = "zero total peak abundance for sample(s): " + ", ".join(zero_lib)
        return info, {}
    num_idx = [samples_used.index(sid) for sid in num_samples]
    den_idx = [samples_used.index(sid) for sid in den_samples]
    rows = []
    pvals = []
    for peak in peak_data["peaks"]:
        pid = peak["peak_id"]
        raw_vals = peak_data["matrix"][pid]
        logcpm = []
        for i, col in enumerate(use_cols):
            cpm = float(raw_vals[col]) / lib_sizes[i] * 1e6
            logcpm.append(math.log2(cpm + 1.0))
        a = [logcpm[i] for i in num_idx]
        b = [logcpm[i] for i in den_idx]
        mean_a = sum(a) / len(a)
        mean_b = sum(b) / len(b)
        var_a = sum((x - mean_a) ** 2 for x in a) / (len(a) - 1)
        var_b = sum((x - mean_b) ** 2 for x in b) / (len(b) - 1)
        se2_a = var_a / len(a)
        se2_b = var_b / len(b)
        se = math.sqrt(se2_a + se2_b)
        diff = mean_a - mean_b
        if se > 0:
            t_stat = diff / se
            df_den = (se2_a + se2_b) ** 2
            df_num = (se2_a ** 2) / (len(a) - 1) + (se2_b ** 2) / (len(b) - 1)
            df = df_den / df_num if df_num > 0 else None
            pval = student_t_two_sided_pvalue(t_stat, df) if df is not None else None
        else:
            t_stat = None
            df = None
            pval = None
        rows.append(
            {
                "peak_id": pid,
                "chromosome": peak["chrom"],
                "start": peak["start"],
                "end": peak["end"],
                "strand": peak["strand"],
                "baseMean": (mean_a + mean_b) / 2.0,
                "log2FoldChange": diff,
                "lfcSE": se if se > 0 else None,
                "stat": t_stat,
                "pvalue": pval,
                "padj": None,
                "df": df,
                "method": LOCAL_ENGINE_METHOD,
                "method_label": "local_welch two-group Welch t-test on log2(CPM+1) (BH)",
                "method_version": "rtrans-peaks-de-local_welch-1",
            }
        )
        pvals.append(pval)
    adjusted = bh_adjust(pvals)
    for row, adj in zip(rows, adjusted):
        row["padj"] = adj
    rows.sort(key=lambda r: (r["chromosome"], r["start"], r["end"], r["peak_id"]))
    info["status"] = "ok"
    info["status_detail"] = None
    info["methods"] = {
        LOCAL_ENGINE_METHOD: {
            "status": "ok",
            "status_detail": None,
            "version": "rtrans-peaks-de-local_welch-1",
            "label": "local_welch two-group Welch t-test on log2(CPM+1) (BH)",
            "n_peaks": len(rows),
        }
    }
    return info, {LOCAL_ENGINE_METHOD: rows}


# ---------------------------------------------------------------------------
# R/Bioconductor peak DE engine invocation
# ---------------------------------------------------------------------------
def _resolve_rscript(params):
    candidate = params.get("rscript")
    if isinstance(candidate, str) and candidate.strip():
        candidate = candidate.strip()
        if os.path.isabs(candidate) or os.sep in candidate or "/" in candidate:
            return candidate if Path(candidate).is_file() else None
        return shutil.which(candidate)
    env_rscript = os.environ.get("RSCRIPT")
    if env_rscript:
        return env_rscript if os.path.isabs(env_rscript) and Path(env_rscript).is_file() else shutil.which(env_rscript)
    return shutil.which("Rscript")


def run_r_bioc_engine(
    root, peak_data, samples_path, models, methods, params, out_root
):
    """Invoke the bundled R/Bioconductor peak DE script.

    Returns `(run_info, results_by_model, error_message)`.  `results_by_model`
    maps slug -> {method -> rows}; the R script writes the canonical tables
    directly under each model directory and a `peak_de_run_info.json` summary.
    """
    rscript = _resolve_rscript(params)
    script = Path(root) / "workflow" / "scripts" / "step_peaks_de_de.R"
    if not script.is_file():
        return None, {}, f"peak DE R script not found: {script}"
    if not rscript:
        return (
            None,
            {},
            "Rscript is not available (set `peaks_de.rscript`, $RSCRIPT, or install R); "
            "no silent fallback was applied. Use `de_engine: local_welch` explicitly for the "
            "documented local test engine.",
        )
    tasks = {
        "models": [],
        "methods": list(methods),
        "paired": params.get("_paired") or {},
    }
    for model in models:
        slug = model["slug"]
        model_dir = Path(out_root) / "models" / slug
        model_dir.mkdir(parents=True, exist_ok=True)
        tasks["models"].append(
            {
                "name": model.get("name"),
                "slug": slug,
                "formula": model.get("formula"),
                "coefficient": model.get("coefficient"),
                "contrast": model.get("contrast"),
                "reference_levels": model.get("reference_levels"),
                "paired": model.get("paired"),
                "out_dir": str(model_dir),
            }
        )
    with tempfile.TemporaryDirectory(prefix="rtrans_peaks_de_") as td:
        td_path = Path(td)
        counts_path = td_path / "peak_counts.tsv"
        with open(counts_path, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(["peak_id"] + list(peak_data["sample_ids"]))
            for peak in peak_data["peaks"]:
                vals = peak_data["matrix"][peak["peak_id"]]
                writer.writerow([peak["peak_id"]] + [repr(float(v)) for v in vals])
        tasks_path = td_path / "tasks.json"
        tasks_path.write_text(json.dumps(tasks, ensure_ascii=False, indent=2), encoding="utf-8")
        cmd = [
            rscript,
            str(script),
            "--root",
            str(root),
            "--peak-counts",
            str(counts_path),
            "--samples",
            str(samples_path),
            "--tasks",
            str(tasks_path),
        ]
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(root),
                capture_output=True,
                text=True,
                timeout=3600,
            )
        except Exception as exc:
            return None, {}, f"failed to execute Rscript peak DE engine: {exc}"
        if proc.returncode != 0:
            tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-12:]
            return (
                None,
                {},
                "R/Bioconductor peak DE engine failed (exit "
                f"{proc.returncode}): " + " | ".join(tail),
            )
    results = {}
    run_info = {"models": {}}
    for model in models:
        slug = model["slug"]
        model_dir = Path(out_root) / "models" / slug
        info_path = model_dir / "peak_de_run_info.json"
        if not info_path.is_file():
            return None, {}, f"R peak DE engine did not produce {info_path}"
        try:
            info = json.loads(info_path.read_text(encoding="utf-8"))
        except Exception as exc:
            return None, {}, f"cannot parse {info_path}: {exc}"
        run_info["models"][slug] = info
        model_results = {}
        for method in methods:
            table_path = model_dir / f"peak_de_{method}.tsv"
            if table_path.is_file():
                rows = _read_peak_de_table(table_path)
                if rows is not None:
                    model_results[method] = rows
        results[slug] = model_results
    return run_info, results, None


def _read_peak_de_table(path):
    with open(path, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames or "peak_id" not in reader.fieldnames:
            return None
        rows = []
        for raw in reader:
            row = dict(raw)
            for key in ("start", "end"):
                try:
                    row[key] = int(float(row.get(key)))
                except Exception:
                    row[key] = None
            for key in ("baseMean", "logCPM", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
                if key in row:
                    token = str(row.get(key, "")).strip()
                    if token == "" or token.upper() in ("NA", "NAN", "NULL"):
                        row[key] = None
                    else:
                        try:
                            val = float(token)
                            row[key] = val if math.isfinite(val) else None
                        except Exception:
                            row[key] = None
            rows.append(row)
        return rows


# ---------------------------------------------------------------------------
# Aggregation/enrichment
# ---------------------------------------------------------------------------
def _finite(value):
    return value is not None and isinstance(value, (int, float)) and math.isfinite(float(value))


def _peak_sort_key_most_significant(row):
    padj = row.get("padj")
    pvalue = row.get("pvalue")
    lfc = row.get("log2FoldChange")
    return (
        1 if not _finite(padj) else 0,
        float(padj) if _finite(padj) else float("inf"),
        1 if not _finite(pvalue) else 0,
        float(pvalue) if _finite(pvalue) else float("inf"),
        -(abs(float(lfc)) if _finite(lfc) else 0.0),
        str(row.get("peak_id")),
    )


def _peak_sort_key_max_abs_logfc(row):
    padj = row.get("padj")
    pvalue = row.get("pvalue")
    lfc = row.get("log2FoldChange")
    return (
        1 if not _finite(lfc) else 0,
        -(abs(float(lfc)) if _finite(lfc) else 0.0),
        1 if not _finite(padj) else 0,
        float(padj) if _finite(padj) else float("inf"),
        1 if not _finite(pvalue) else 0,
        float(pvalue) if _finite(pvalue) else float("inf"),
        str(row.get("peak_id")),
    )


AGGR_TIE_RULES = {
    "most_significant": (
        "smallest padj (NA last), then smallest pvalue, then largest |log2FoldChange|, "
        "then lexicographically smallest peak_id"
    ),
    "max_abs_logfc": (
        "largest |log2FoldChange| (NA last), then smallest padj, then smallest pvalue, "
        "then lexicographically smallest peak_id"
    ),
    "average_logfc": (
        "unweighted arithmetic mean of finite peak log2FoldChange values; no gene-level "
        "p-value/statistic is invented (pvalue/padj/stat = NA); finite peaks averaged, "
        "non-finite peaks counted explicitly"
    ),
}


def aggregate_gene_peaks(gene_ids, peak_de_rows, mapped_genewise, policy, method):
    """Deterministically aggregate multiple peaks per gene to gene-level rows."""
    by_peak = {str(r["peak_id"]): r for r in peak_de_rows}
    rows = []
    for gene_id in sorted(gene_ids):
        peak_ids = sorted(mapped_genewise.get(gene_id, set()))
        peak_rows = [by_peak[pid] for pid in peak_ids if pid in by_peak]
        n_peaks = len(peak_ids)
        n_peaks_with_de = len(peak_rows)
        lfcs = [r.get("log2FoldChange") for r in peak_rows if _finite(r.get("log2FoldChange"))]
        n_up = sum(1 for x in lfcs if x > 0)
        n_down = sum(1 for x in lfcs if x < 0)
        n_zero = sum(1 for x in lfcs if x == 0)
        n_nonfinite = n_peaks_with_de - len(lfcs)
        up_down_conflict = bool(n_up > 0 and n_down > 0)
        selected = None
        selected_peak_id = ""
        out_lfc = None
        out_p = None
        out_padj = None
        out_stat = None
        out_base = None
        selected_lfc = None
        if policy == "most_significant":
            if peak_rows:
                selected = sorted(peak_rows, key=_peak_sort_key_most_significant)[0]
        elif policy == "max_abs_logfc":
            if peak_rows:
                selected = sorted(peak_rows, key=_peak_sort_key_max_abs_logfc)[0]
        elif policy == "average_logfc":
            if lfcs:
                out_lfc = sum(float(x) for x in lfcs) / len(lfcs)
            if peak_rows:
                bases = [r.get("baseMean") for r in peak_rows if _finite(r.get("baseMean"))]
                if bases:
                    out_base = sum(float(x) for x in bases) / len(bases)
            selected_peak_id = ""
        else:
            raise ValueError(f"unsupported aggregation policy: {policy}")
        if selected is not None:
            selected_peak_id = str(selected.get("peak_id") or "")
            out_lfc = selected.get("log2FoldChange")
            out_p = selected.get("pvalue")
            out_padj = selected.get("padj")
            out_stat = selected.get("stat")
            out_base = selected.get("baseMean")
            if out_base is None:
                out_base = selected.get("logCPM")
            selected_lfc = out_lfc
        if out_lfc is None:
            direction = "na"
        elif out_lfc > 0:
            direction = "up"
        elif out_lfc < 0:
            direction = "down"
        else:
            direction = "neutral"
        rows.append(
            {
                "gene_id": gene_id,
                "n_peaks": n_peaks,
                "n_peaks_with_de": n_peaks_with_de,
                "n_peaks_up": n_up,
                "n_peaks_down": n_down,
                "n_peaks_zero": n_zero,
                "n_peaks_nonfinite": n_nonfinite,
                "up_down_conflict": int(up_down_conflict),
                "selected_peak_id": selected_peak_id,
                "log2FoldChange": out_lfc,
                "pvalue": out_p,
                "padj": out_padj,
                "stat": out_stat,
                "baseMean": out_base,
                "direction": direction,
                "aggregation": policy,
                "aggregation_tie_rule": AGGR_TIE_RULES[policy],
                "method": method,
                "selected_peak_log2FoldChange": selected_lfc,
            }
        )
    return rows


GENE_TABLE_COLUMNS = (
    "gene_id",
    "n_peaks",
    "n_peaks_with_de",
    "n_peaks_up",
    "n_peaks_down",
    "n_peaks_zero",
    "n_peaks_nonfinite",
    "up_down_conflict",
    "selected_peak_id",
    "log2FoldChange",
    "pvalue",
    "padj",
    "stat",
    "baseMean",
    "direction",
    "aggregation",
    "aggregation_tie_rule",
    "method",
    "selected_peak_log2FoldChange",
)

PEAK_DE_COLUMNS = (
    "peak_id",
    "chromosome",
    "start",
    "end",
    "strand",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
    "method",
    "method_label",
    "method_version",
)


def aggregation_summary_row(model_slug, method, policy, gene_rows):
    return {
        "model": model_slug,
        "method": method,
        "aggregation": policy,
        "n_genes": len(gene_rows),
        "n_genes_up": sum(1 for r in gene_rows if r["direction"] == "up"),
        "n_genes_down": sum(1 for r in gene_rows if r["direction"] == "down"),
        "n_genes_neutral": sum(1 for r in gene_rows if r["direction"] == "neutral"),
        "n_genes_na": sum(1 for r in gene_rows if r["direction"] == "na"),
        "n_genes_up_down_conflict": sum(1 for r in gene_rows if r["up_down_conflict"]),
        "n_genes_multi_peak": sum(1 for r in gene_rows if r["n_peaks"] > 1),
        "n_peaks_represented": sum(r["n_peaks"] for r in gene_rows),
    }


def build_enrichment_inputs(
    model_slug,
    method,
    peak_de_rows,
    gene_rows,
    mapped_genewise,
    params,
):
    """Build by_peaks/by_genes enrichment cuts with count/direction consistency."""
    padj_thr = float(params["enrichment_padj_threshold"])
    lfc_thr = float(params["enrichment_lfc_threshold"])
    policy = params["aggregation"]
    by_peak = {str(r["peak_id"]): r for r in peak_de_rows}
    peak_to_genes = {gid: set(pids) for gid, pids in mapped_genewise.items()}
    gene_to_peaks = {}
    for gid, pids in peak_to_genes.items():
        for pid in pids:
            gene_to_peaks.setdefault(pid, set()).add(gid)

    by_peak_rows = []
    for pid in sorted(by_peak):
        row = by_peak[pid]
        lfc = row.get("log2FoldChange")
        padj = row.get("padj")
        if not _finite(lfc) or not _finite(padj):
            continue
        if padj > padj_thr or abs(float(lfc)) < lfc_thr:
            continue
        if lfc >= lfc_thr:
            direction = "up"
        elif lfc <= -lfc_thr:
            direction = "down"
        else:
            continue
        genes = sorted(gene_to_peaks.get(pid, set()))
        by_peak_rows.append(
            {
                "feature_id": pid,
                "feature_type": "peak",
                "direction": direction,
                "log2FoldChange": lfc,
                "padj": padj,
                "mapped_gene_ids": ";".join(genes),
                "n_mapped_genes": len(genes),
                "n_source_peaks": 1,
                "source_peak_ids": pid,
            }
        )
    by_gene_rows = []
    for grow in sorted(gene_rows, key=lambda r: r["gene_id"]):
        lfc = grow.get("log2FoldChange")
        padj = grow.get("padj")
        if not _finite(lfc) or not _finite(padj):
            continue
        if padj > padj_thr or abs(float(lfc)) < lfc_thr:
            continue
        if lfc >= lfc_thr:
            direction = "up"
        elif lfc <= -lfc_thr:
            direction = "down"
        else:
            continue
        by_gene_rows.append(
            {
                "feature_id": grow["gene_id"],
                "feature_type": "gene",
                "direction": direction,
                "log2FoldChange": lfc,
                "padj": padj,
                "mapped_gene_ids": grow["gene_id"],
                "n_mapped_genes": 1,
                "n_source_peaks": grow.get("n_peaks", 0),
                "source_peak_ids": grow.get("selected_peak_id") or "",
            }
        )
    # Direction consistency between selected peak hits and gene-level directions.
    gene_dir = {g["gene_id"]: g.get("direction") for g in gene_rows}
    agree = 0
    conflict = 0
    missing = 0
    for row in by_peak_rows:
        genes = [g for g in row["mapped_gene_ids"].split(";") if g]
        if not genes:
            continue
        for gid in genes:
            gdir = gene_dir.get(gid)
            if gdir not in ("up", "down"):
                missing += 1
            elif gdir == row["direction"]:
                agree += 1
            else:
                conflict += 1
    counts = {
        "by_peaks_total": len(by_peak_rows),
        "by_peaks_up": sum(1 for r in by_peak_rows if r["direction"] == "up"),
        "by_peaks_down": sum(1 for r in by_peak_rows if r["direction"] == "down"),
        "by_genes_total": len(by_gene_rows),
        "by_genes_up": sum(1 for r in by_gene_rows if r["direction"] == "up"),
        "by_genes_down": sum(1 for r in by_gene_rows if r["direction"] == "down"),
        "selected_peaks_unmapped_to_gene": sum(
            1 for r in by_peak_rows if r["n_mapped_genes"] == 0
        ),
    }
    consistency = {
        **counts,
        "thresholds": {"padj": padj_thr, "lfc": lfc_thr},
        "aggregation": policy,
        "peak_gene_direction_agree": agree,
        "peak_gene_direction_conflict": conflict,
        "peak_gene_direction_missing_or_na": missing,
        "note": (
            "by_peaks selects significant peak-level DE rows; by_genes selects significant "
            "aggregated gene rows.  Consistency counts compare each selected mapped peak with "
            "all mapped genes using the aggregated gene-level direction; they are diagnostic "
            "counts, not a claim that both cuts select the same feature space."
        ),
    }
    return {
        "by_peaks": by_peak_rows,
        "by_genes": by_gene_rows,
        "counts": counts,
        "consistency": consistency,
    }


ENRICHMENT_COLUMNS = (
    "feature_id",
    "feature_type",
    "direction",
    "log2FoldChange",
    "padj",
    "mapped_gene_ids",
    "n_mapped_genes",
    "n_source_peaks",
    "source_peak_ids",
)


# ---------------------------------------------------------------------------
# Table writers / manifest helpers
# ---------------------------------------------------------------------------
def _format_value(value):
    if value is None:
        return ""
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return repr(value)
    return str(value)


def write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(list(columns))
        for row in rows:
            if isinstance(row, dict):
                writer.writerow([_format_value(row.get(col)) for col in columns])
            else:
                writer.writerow([_format_value(val) for val in row])
    return path


def _write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    return path


def _read_samples_table(samples_path):
    p = Path(samples_path)
    if not p.is_file():
        return None, f"sample sheet not found: {samples_path}"
    with open(p, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return None, f"sample sheet has no header: {samples_path}"
        fields = [str(f).strip() for f in reader.fieldnames]
        if "Sample names" not in fields:
            return None, f"sample sheet has no 'Sample names' column: {samples_path}"
        rows = {}
        order = []
        for raw in reader:
            sid = str(raw.get("Sample names") or "").strip()
            if not sid:
                continue
            if sid in rows:
                return None, f"duplicate sample name in sample sheet: {sid!r}"
            cleaned = {}
            for key in fields:
                val = raw.get(key)
                if isinstance(val, str):
                    val = val.strip()
                cleaned[key] = val
            rows[sid] = cleaned
            order.append(sid)
    return {"sample_ids": order, "columns": fields, "rows": rows}, None


def _resolve_path(root, value):
    p = Path(str(value))
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _file_entry(path, base_dir):
    try:
        rel = Path(path).relative_to(base_dir).as_posix()
    except ValueError:
        rel = Path(path).as_posix()
    return {
        "path": rel,
        "size": Path(path).stat().st_size if Path(path).is_file() else None,
        "sha256": _sha256_file(path) if Path(path).is_file() else None,
    }


def _derive_status(model_statuses, config_errors):
    if config_errors:
        return "error", "invalid peaks_de configuration: " + "; ".join(config_errors)
    if not model_statuses:
        return "error", "no peak models configured"
    ok = [s for s in model_statuses if s == "ok"]
    err = [s for s in model_statuses if s in ("error", "unavailable")]
    if len(ok) == len(model_statuses):
        return "ok", "all configured peak models completed"
    if ok:
        return "partial", (
            f"{len(ok)} of {len(model_statuses)} peak model(s) completed; "
            f"{len(err)} failed/unavailable"
        )
    if all(s == "unavailable" for s in model_statuses):
        return "unavailable", "all peak models lack usable inputs"
    return "error", "all peak models failed"


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------
def generate_peaks_de(
    root,
    results_dir="results",
    config=None,
    config_path=None,
    out_dir=None,
    rscript_override=None,
    samples_override=None,
):
    """Run peak mapping + peak DE + aggregation and write outputs/manifests."""
    root = Path(root).resolve()
    if config is None:
        if config_path:
            import yaml

            config = yaml.safe_load(Path(config_path).read_text(encoding="utf-8")) or {}
        else:
            config = {}
    config = config if isinstance(config, dict) else {}
    results_path = Path(str(results_dir))
    if not results_path.is_absolute():
        results_path = root / results_path
    out = Path(str(out_dir)) if out_dir else results_path / STEP_NAME
    if not out.is_absolute():
        out = root / out
    out.mkdir(parents=True, exist_ok=True)

    errors = validate_peaks_de_config(config)
    raw = config.get("peaks_de") if isinstance(config.get("peaks_de"), dict) else {}
    if raw and rscript_override:
        config = json.loads(json.dumps(config))
        config["peaks_de"]["rscript"] = rscript_override
        raw = config.get("peaks_de")
    if errors:
        manifest = _write_error_manifest(out, "invalid peaks_de configuration: " + "; ".join(errors), errors)
        return manifest, out

    params = normalize_peaks_de_config(config)
    params["_paired"] = config.get("paired") if isinstance(config.get("paired"), dict) else {}
    warnings = []
    files = []

    def register(path):
        path = Path(path)
        try:
            rel = path.relative_to(out).as_posix()
        except ValueError:
            rel = path.as_posix()
        files.append(rel)
        return rel

    # ---- inputs ----
    peak_path = _resolve_path(root, params["peak_table"])
    gtf_path = _resolve_path(root, params["gtf"])
    samples_rel = config.get("samples", "config/samples.tsv")
    samples_path = _resolve_path(root, samples_rel)
    samples_table, sample_err = _read_samples_table(samples_path)
    if sample_err:
        manifest = _write_error_manifest(out, sample_err, [sample_err])
        return manifest, out
    peak_data, peak_errors, peak_warnings = parse_peaks_table(
        peak_path,
        peak_format=params["peak_format"],
        coordinate_system=params["coordinate_system"],
        sample_columns=params["sample_columns"],
        known_samples=samples_table["sample_ids"],
    )
    warnings.extend(peak_warnings)
    if peak_errors:
        manifest = _write_error_manifest(
            out,
            "invalid peak abundance table: " + "; ".join(peak_errors[:5]),
            peak_errors,
            extra={"warnings": warnings},
        )
        return manifest, out
    gtf_data, gtf_errors, gtf_warnings = parse_gtf(gtf_path, feature=params["gtf_feature"])
    warnings.extend(gtf_warnings)
    if gtf_errors:
        manifest = _write_error_manifest(
            out,
            "invalid GTF annotation: " + "; ".join(gtf_errors[:5]),
            gtf_errors,
            extra={"warnings": warnings},
        )
        return manifest, out

    # ---- mapping ----
    mapping_rows, unmapped_rows, multi_rows, overlap_pairs, mapped_genewise, map_stats = (
        map_peaks_to_genes(peak_data["peaks"], gtf_data, params, warnings)
    )
    mapping_cols = (
        "peak_id", "chromosome", "start", "end", "strand", "mapped",
        "mapping_reason", "gene_id", "gene_name", "gene_chromosome", "gene_start",
        "gene_end", "gene_strand", "overlap_type", "promoter_window_start",
        "promoter_window_end", "overlap_bp", "overlap_fraction_peak",
        "nested_peak_in_gene", "nested_gene_in_peak", "partial_overlap",
        "antisense", "multi_gene_peak", "overlaps_other_peaks",
    )
    register(write_tsv(out / MAPPING_FILENAME, mapping_cols, mapping_rows))
    register(
        write_tsv(
            out / UNMAPPED_FILENAME,
            (
                "peak_id", "chromosome", "start", "end", "strand", "mapping_reason",
                "n_overlapping_genes", "overlaps_other_peaks", "detail",
            ),
            unmapped_rows,
        )
    )
    register(
        write_tsv(
            out / MULTI_FILENAME,
            (
                "peak_id", "chromosome", "start", "end", "strand", "gene_id",
                "gene_name", "overlap_type", "overlap_bp", "antisense", "assigned",
            ),
            multi_rows,
        )
    )
    register(
        write_tsv(
            out / OVERLAPPING_FILENAME,
            ("peak_id_1", "peak_id_2", "chromosome", "overlap_bp", "relation"),
            overlap_pairs,
        )
    )

    # ---- model DE ----
    models = params.get("models") or []
    if not models:
        errors = ["no peak models configured (configure `models:` or `peaks_de.models`)"]
        manifest = _write_error_manifest(
            out,
            "no peak models configured",
            errors,
            extra={"warnings": warnings, "mapping": map_stats},
        )
        return manifest, out

    methods = list(params["de_methods"])
    engine = params["de_engine"]
    model_summaries = []
    model_manifests = []
    de_results_by_model = {}
    r_run_info = None
    engine_error = None

    if engine == "r_bioc":
        r_run_info, de_results_by_model, engine_error = run_r_bioc_engine(
            root, peak_data, samples_path, models, methods, params, out
        )
    else:
        # Write a temporary peak counts table for consistency with the R path API.
        for model in models:
            slug = model["slug"]
            info, rows_by_method = run_local_welch_engine(
                peak_data, model, samples_table, samples_path
            )
            de_results_by_model[slug] = rows_by_method
            model_dir = out / "models" / slug
            model_dir.mkdir(parents=True, exist_ok=True)
            _write_json(model_dir / "peak_de_run_info.json", _local_engine_info(info, slug))

    model_methods_status = {}
    peak_by_id = {p["peak_id"]: p for p in peak_data["peaks"]}
    for model in models:
        slug = str(model["slug"])
        model_name = str(model.get("name") or slug)
        model_dir = out / "models" / slug
        model_warnings = []
        if engine == "r_bioc" and engine_error:
            model_info = {
                "status": "error",
                "status_detail": engine_error,
                "engine": "r_bioc",
                "methods": {},
                "design": {},
                "samples_used": [],
                "warnings": [],
            }
        elif engine == "r_bioc":
            model_info = (r_run_info or {}).get("models", {}).get(slug) or {
                "status": "error",
                "status_detail": "missing R engine run info",
                "engine": "r_bioc",
                "methods": {},
                "design": {},
                "samples_used": [],
                "warnings": [],
            }
        else:
            info_path = model_dir / "peak_de_run_info.json"
            try:
                model_info = json.loads(info_path.read_text(encoding="utf-8"))
            except Exception as exc:
                model_info = {
                    "status": "error",
                    "status_detail": f"missing local_welch run info: {exc}",
                    "engine": "local_welch",
                    "methods": {},
                    "design": {},
                    "samples_used": [],
                    "warnings": [],
                }
        model_info = dict(model_info)
        results = de_results_by_model.get(slug, {})
        status = str(model_info.get("status") or "error")
        status_detail = model_info.get("status_detail")
        if engine_error and engine == "r_bioc":
            status = "error"
            status_detail = engine_error
        model_files = []
        file_entries = {}
        peak_tables = {}
        gene_tables = {}
        aggregation_summaries = []
        enrichment_info = {}
        method_statuses = dict(model_info.get("methods") or {})
        primary_method = params["primary_de_method"]
        for method in methods:
            m_status = method_statuses.get(method, {})
            if not isinstance(m_status, dict):
                m_status = {"status": str(m_status)}
            rows = results.get(method)
            if rows is None:
                if method not in method_statuses:
                    method_statuses[method] = {
                        "status": "error",
                        "status_detail": (
                            engine_error or "no DE table produced by the configured engine"
                        ),
                    }
                continue
            # Normalize/harmonize columns for output.
            out_rows = []
            for row in rows:
                item = {k: row.get(k) for k in PEAK_DE_COLUMNS}
                pid = str(row.get("peak_id"))
                peak_meta = peak_by_id.get(pid) or {}
                if item.get("chromosome") in (None, ""):
                    item["chromosome"] = peak_meta.get("chrom", row.get("chromosome") or "")
                if item.get("start") in (None, ""):
                    item["start"] = peak_meta.get("start", row.get("start"))
                if item.get("end") in (None, ""):
                    item["end"] = peak_meta.get("end", row.get("end"))
                if item.get("strand") in (None, ""):
                    item["strand"] = peak_meta.get("strand", row.get("strand") or ".")
                item["method"] = method
                if not item.get("method_label"):
                    item["method_label"] = row.get("method_label") or method
                out_rows.append(item)
            peak_path_out = model_dir / f"peak_de_{method}.tsv"
            write_tsv(peak_path_out, PEAK_DE_COLUMNS, out_rows)
            register(peak_path_out)
            rel = peak_path_out.relative_to(model_dir).as_posix()
            model_files.append(rel)
            file_entries[rel] = {
                "size": peak_path_out.stat().st_size,
                "sha256": _sha256_file(peak_path_out),
                "rows": len(out_rows),
            }
            peak_tables[method] = {
                "path": f"models/{slug}/{rel}",
                "sha256": file_entries[rel]["sha256"],
                "rows": len(out_rows),
            }
            # Aggregate gene-level table(s).
            if not mapped_genewise:
                gene_rows = []
            else:
                gene_rows = aggregate_gene_peaks(
                    mapped_genewise.keys(), out_rows, mapped_genewise,
                    params["aggregation"], method,
                )
            gene_path = model_dir / f"gene_aggregated_{method}.tsv"
            write_tsv(gene_path, GENE_TABLE_COLUMNS, gene_rows)
            register(gene_path)
            rel_gene = gene_path.relative_to(model_dir).as_posix()
            model_files.append(rel_gene)
            file_entries[rel_gene] = {
                "size": gene_path.stat().st_size,
                "sha256": _sha256_file(gene_path),
                "rows": len(gene_rows),
            }
            gene_tables[method] = {
                "path": f"models/{slug}/{rel_gene}",
                "sha256": file_entries[rel_gene]["sha256"],
                "rows": len(gene_rows),
            }
            up_rows = [r for r in gene_rows if r["direction"] == "up"]
            down_rows = [r for r in gene_rows if r["direction"] == "down"]
            for suffix, subset in (("up", up_rows), ("down", down_rows)):
                sub_path = model_dir / f"gene_aggregated_{method}_{suffix}.tsv"
                write_tsv(sub_path, GENE_TABLE_COLUMNS, subset)
                register(sub_path)
                rel_sub = sub_path.relative_to(model_dir).as_posix()
                model_files.append(rel_sub)
                file_entries[rel_sub] = {
                    "size": sub_path.stat().st_size,
                    "sha256": _sha256_file(sub_path),
                    "rows": len(subset),
                }
            summary_row = aggregation_summary_row(
                slug, method, params["aggregation"], gene_rows
            )
            aggregation_summaries.append(summary_row)
            if method == primary_method:
                enrichment = build_enrichment_inputs(
                    slug, method, out_rows, gene_rows, mapped_genewise, params
                )
                enrich_dir = model_dir
                inputs_by_cut = {
                    "by_peaks": enrichment["by_peaks"],
                    "by_genes": enrichment["by_genes"],
                }
                enrich_files = {}
                for cut, cut_rows in inputs_by_cut.items():
                    cut_path = enrich_dir / f"enrichment_input_{cut}.tsv"
                    write_tsv(cut_path, ENRICHMENT_COLUMNS, cut_rows)
                    register(cut_path)
                    rel_cut = cut_path.relative_to(model_dir).as_posix()
                    model_files.append(rel_cut)
                    file_entries[rel_cut] = {
                        "size": cut_path.stat().st_size,
                        "sha256": _sha256_file(cut_path),
                        "rows": len(cut_rows),
                    }
                    enrich_files[cut] = {
                        "path": f"models/{slug}/{rel_cut}",
                        "sha256": file_entries[rel_cut]["sha256"],
                        "rows": len(cut_rows),
                        "counts": {
                            "total": len(cut_rows),
                            "up": sum(1 for r in cut_rows if r["direction"] == "up"),
                            "down": sum(1 for r in cut_rows if r["direction"] == "down"),
                        },
                    }
                selected_cut = params["enrichment_cut"]
                selected_rows = inputs_by_cut.get(selected_cut, [])
                selected_path = enrich_dir / "enrichment_input.tsv"
                write_tsv(selected_path, ENRICHMENT_COLUMNS, selected_rows)
                register(selected_path)
                rel_sel = selected_path.relative_to(model_dir).as_posix()
                model_files.append(rel_sel)
                file_entries[rel_sel] = {
                    "size": selected_path.stat().st_size,
                    "sha256": _sha256_file(selected_path),
                    "rows": len(selected_rows),
                }
                for direction in ("up", "down"):
                    subset = [r for r in selected_rows if r["direction"] == direction]
                    dir_path = enrich_dir / f"enrichment_input_{direction}.tsv"
                    write_tsv(dir_path, ENRICHMENT_COLUMNS, subset)
                    register(dir_path)
                    rel_dir = dir_path.relative_to(model_dir).as_posix()
                    model_files.append(rel_dir)
                    file_entries[rel_dir] = {
                        "size": dir_path.stat().st_size,
                        "sha256": _sha256_file(dir_path),
                        "rows": len(subset),
                    }
                enrichment_info = {
                    "cut_mode": selected_cut,
                    "thresholds": {
                        "padj": params["enrichment_padj_threshold"],
                        "lfc": params["enrichment_lfc_threshold"],
                    },
                    "primary_method": primary_method,
                    "aggregation": params["aggregation"],
                    "selected_input": {
                        "path": f"models/{slug}/{rel_sel}",
                        "sha256": file_entries[rel_sel]["sha256"],
                        "rows": len(selected_rows),
                    },
                    "by_peaks": enrich_files["by_peaks"],
                    "by_genes": enrich_files["by_genes"],
                    "counts": enrichment["counts"],
                    "consistency": enrichment["consistency"],
                }
        if primary_method not in (results or {}):
            model_warnings.append(
                _warn(
                    "primary_method_unavailable",
                    f"primary_de_method {primary_method!r} has no peak DE table for model {slug!r}; "
                    "enrichment inputs were not generated",
                    severity="warning",
                )
            )
        if params["aggregation"] == "average_logfc" and status == "ok":
            model_warnings.append(
                _warn(
                    "aggregation_average_no_pvalues",
                    "aggregation=average_logfc computes a descriptive mean log2FoldChange and "
                    "does not define gene-level pvalue/padj/stat (recorded as NA); by_genes "
                    "enrichment cut therefore selects no genes unless p-values exist",
                    severity="info",
                )
            )
        if result_has_error(method_statuses):
            if status == "ok":
                status = "partial"
            if not status_detail:
                status_detail = "one or more DE methods failed; see method statuses"
        model_manifest = {
            "schema_version": SCHEMA_VERSION,
            "step": STEP_NAME,
            "model": slug,
            "model_name": model_name,
            "status": status,
            "status_detail": status_detail,
            "engine": engine,
            "methods_requested": methods,
            "methods_run": sorted((results or {}).keys()),
            "method_statuses": method_statuses,
            "primary_method": primary_method,
            "design": model_info.get("design") or {},
            "samples_used": model_info.get("samples_used") or [],
            "n_samples_used": len(model_info.get("samples_used") or []),
            "n_peaks_tested": len(next(iter(results.values()))) if results else 0,
            "aggregation": params["aggregation"],
            "aggregation_tie_rule": AGGR_TIE_RULES[params["aggregation"]],
            "aggregation_summaries": aggregation_summaries,
            "peak_tables": peak_tables,
            "gene_tables": gene_tables,
            "enrichment": enrichment_info,
            "files": sorted(dict.fromkeys(model_files)),
            "file_sizes": {k: v["size"] for k, v in file_entries.items()},
            "file_sha256": {k: v["sha256"] for k, v in file_entries.items()},
            "warnings": list(model_info.get("warnings") or []) + model_warnings,
            "interpretation": INTERPRETATION_CAVEAT,
        }
        # Persist R/local run info without adding an unregistered intermediate file.
        manifest_name = "peaks_de_model.manifest.json"
        model_manifest_path = model_dir / manifest_name
        _write_json(model_manifest_path, model_manifest)
        # Remove the internal engine run-info handoff file once its contents
        # are recorded in the model manifest (keeps output dirs manifest-clean).
        run_info_path = model_dir / "peak_de_run_info.json"
        if run_info_path.is_file():
            try:
                run_info_path.unlink()
            except OSError:
                pass
        register(model_manifest_path)
        model_manifests.append(model_manifest_path)
        model_summaries.append(
            {
                "model": slug,
                "model_name": model_name,
                "status": status,
                "status_detail": status_detail or "",
                "engine": engine,
                "methods_run": ",".join(sorted((results or {}).keys())),
                "primary_method": primary_method,
                "n_samples_used": len(model_info.get("samples_used") or []),
                "n_peaks_tested": len(next(iter(results.values()))) if results else 0,
                "n_genes_aggregated": (
                    gene_tables.get(primary_method, {}).get("rows", 0)
                    if primary_method in gene_tables
                    else (max((v.get("rows", 0) for v in gene_tables.values()), default=0))
                ),
                "aggregation": params["aggregation"],
                "enrichment_cut": params["enrichment_cut"],
                "enrichment_by_peaks_total": (
                    enrichment_info.get("counts", {}).get("by_peaks_total", 0)
                    if enrichment_info else 0
                ),
                "enrichment_by_peaks_up": (
                    enrichment_info.get("counts", {}).get("by_peaks_up", 0)
                    if enrichment_info else 0
                ),
                "enrichment_by_peaks_down": (
                    enrichment_info.get("counts", {}).get("by_peaks_down", 0)
                    if enrichment_info else 0
                ),
                "enrichment_by_genes_total": (
                    enrichment_info.get("counts", {}).get("by_genes_total", 0)
                    if enrichment_info else 0
                ),
                "enrichment_by_genes_up": (
                    enrichment_info.get("counts", {}).get("by_genes_up", 0)
                    if enrichment_info else 0
                ),
                "enrichment_by_genes_down": (
                    enrichment_info.get("counts", {}).get("by_genes_down", 0)
                    if enrichment_info else 0
                ),
                "enrichment_direction_conflicts": (
                    enrichment_info.get("consistency", {}).get(
                        "peak_gene_direction_conflict", 0
                    )
                    if enrichment_info else 0
                ),
                "manifest": f"models/{slug}/{manifest_name}",
                "enrichment": enrichment_info or None,
            }
        )
        model_methods_status[slug] = status

    summary_path = out / SUMMARY_FILENAME
    summary_columns = (
        "model", "model_name", "status", "status_detail", "engine", "methods_run",
        "primary_method", "n_samples_used", "n_peaks_tested", "n_genes_aggregated",
        "aggregation", "enrichment_cut", "enrichment_by_peaks_total",
        "enrichment_by_peaks_up", "enrichment_by_peaks_down",
        "enrichment_by_genes_total", "enrichment_by_genes_up",
        "enrichment_by_genes_down", "enrichment_direction_conflicts", "manifest",
    )
    write_tsv(summary_path, summary_columns, model_summaries)
    register(summary_path)

    status, status_detail = _derive_status(list(model_methods_status.values()), [])
    if engine_error and engine == "r_bioc":
        status_detail = engine_error
        if status == "ok":
            status = "error"
        warnings.append(_warn("r_engine_failed", engine_error, severity="error"))
    for msum in model_summaries:
        if msum["status"] != "ok":
            warnings.append(
                _warn(
                    "model_status",
                    f"model {msum['model']}: {msum['status']} ({msum['status_detail']})",
                    severity="warning" if msum["status"] == "partial" else "error",
                    model=msum["model"],
                )
            )
    unique_files = sorted(dict.fromkeys(files))
    file_sizes = {}
    file_sha256 = {}
    for rel in unique_files:
        fp = out / rel
        if fp.is_file():
            file_sizes[rel] = fp.stat().st_size
            file_sha256[rel] = _sha256_file(fp)

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": STEP_NAME,
        "status": status,
        "status_detail": status_detail,
        "created": _now_iso(),
        "engine": engine,
        "de_methods": methods,
        "primary_de_method": params["primary_de_method"],
        "parameters": {
            key: params[key]
            for key in (
                "peak_format", "coordinate_system", "gtf_feature", "promoter_upstream",
                "promoter_downstream", "overlap_mode", "strand_rule", "multi_gene_peak",
                "chromosome_mode", "aggregation", "enrichment_cut",
                "enrichment_padj_threshold", "enrichment_lfc_threshold",
                "de_engine", "de_methods", "primary_de_method", "sample_columns",
                "models",
            )
        },
        "aggregation_rules": dict(AGGR_TIE_RULES),
        "inputs": {
            "peak_table": {
                "path": _display_path(peak_path, root),
                "sha256": _sha256_file(peak_path),
                "size": peak_path.stat().st_size,
                "n_peaks": peak_data["n_peaks"],
                "n_sample_columns": len(peak_data["sample_ids"]),
                "sample_columns": peak_data["sample_ids"],
                "peak_format_detected": peak_data["peak_format_detected"],
                "coordinate_system": peak_data["coordinate_system"],
                "delimiter": peak_data["delimiter"],
                "n_non_integer_values": peak_data["n_non_integer_values"],
            },
            "gtf": {
                "path": _display_path(gtf_path, root),
                "sha256": _sha256_file(gtf_path),
                "size": gtf_path.stat().st_size,
                "feature": gtf_data["feature"],
                "n_genes": gtf_data["n_genes"],
                "n_gene_intervals": gtf_data["n_gene_intervals"],
                "n_rows_total": gtf_data["n_rows_total"],
                "n_invalid_rows": gtf_data["n_invalid_rows"],
                "n_missing_gene_id": gtf_data["n_missing_gene_id"],
                "n_unstranded_genes": gtf_data["n_unstranded"],
            },
            "samples": {
                "path": _display_path(samples_path, root),
                "sha256": _sha256_file(samples_path),
                "n_samples": len(samples_table["sample_ids"]),
            },
        },
        "mapping": map_stats,
        "models": model_summaries,
        "n_models": len(model_summaries),
        "n_models_ok": sum(1 for s in model_summaries if s["status"] == "ok"),
        "files": unique_files,
        "file_sizes": file_sizes,
        "file_sha256": file_sha256,
        "warnings": warnings,
        "fallbacks": [],
        "interpretation": INTERPRETATION_CAVEAT,
    }
    _write_json(out / MANIFEST_FILENAME, manifest)
    return manifest, out


def _local_engine_info(info, slug):
    return {
        "model": slug,
        "engine": "local_welch",
        "status": info.get("status"),
        "status_detail": info.get("status_detail"),
        "methods": info.get("methods") or {},
        "design": info.get("design") or {},
        "samples_used": info.get("samples_used") or [],
        "warnings": info.get("warnings") or [],
        "package_versions": {"local_welch": "rtrans-peaks-de-local_welch-1"},
    }


def result_has_error(method_statuses):
    for status in method_statuses.values():
        if isinstance(status, dict):
            if str(status.get("status") or "ok") != "ok":
                return True
        elif str(status) != "ok":
            return True
    return False


def _display_path(path, root):
    try:
        return Path(path).resolve().relative_to(Path(root).resolve()).as_posix()
    except Exception:
        return Path(path).as_posix()


def _write_error_manifest(out, message, errors, extra=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": SCHEMA_VERSION,
        "step": STEP_NAME,
        "status": "error",
        "status_detail": message,
        "created": _now_iso(),
        "errors": list(errors or [message]),
        "files": [],
        "file_sizes": {},
        "warnings": [],
        "fallbacks": [],
        "models": [],
        "interpretation": INTERPRETATION_CAVEAT,
    }
    if extra:
        payload.update(extra)
    _write_json(out / MANIFEST_FILENAME, payload)
    return payload


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Peak-level DE and peak-to-gene aggregation (opt-in, issue #89)."
    )
    ap.add_argument("--root", required=True)
    ap.add_argument("--results-dir", default="results")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--config", default=None)
    ap.add_argument("--config-b64", default=None)
    ap.add_argument("--rscript", default=None)
    ap.add_argument("--samples", default=None)
    args = ap.parse_args(argv)
    cfg = None
    if args.config_b64:
        cfg = json.loads(base64.b64decode(args.config_b64).decode("utf-8"))
    elif args.config:
        import yaml

        cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8")) or {}
    try:
        manifest, out = generate_peaks_de(
            root=args.root,
            results_dir=args.results_dir,
            config=cfg,
            config_path=args.config,
            out_dir=args.out_dir,
            rscript_override=args.rscript,
            samples_override=args.samples,
        )
    except Exception as exc:
        root = Path(args.root).resolve()
        results = Path(args.results_dir)
        if not results.is_absolute():
            results = root / results
        out = Path(args.out_dir) if args.out_dir else results / STEP_NAME
        if not out.is_absolute():
            out = root / out
        manifest = _write_error_manifest(
            out, f"{exc.__class__.__name__}: {exc}", [str(exc)]
        )
        print(f"error: peaks_de failed: {exc}", file=sys.stderr)
        return 2
    print(
        json.dumps(
            {
                "step": STEP_NAME,
                "status": manifest.get("status"),
                "status_detail": manifest.get("status_detail"),
                "n_models": manifest.get("n_models"),
                "n_models_ok": manifest.get("n_models_ok"),
                "out_dir": str(out),
            },
            ensure_ascii=False,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
