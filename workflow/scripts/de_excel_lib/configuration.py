"""Config, manifest contracts and modern_de manifest validation."""

from __future__ import annotations

import math
from pathlib import Path

from .constants import (
    DEFAULT_COMPACT_VISUALS_MAX_COLUMNS,
    DEFAULT_COMPACT_VISUALS_MAX_ROWS,
    DEFAULT_LFC_THRESHOLD,
    DEFAULT_MAX_FORMATTED_CELLS,
    DEFAULT_PADJ_THRESHOLD,
    DEFAULT_TOP_N,
)
from .helpers import _s, _scalar


def _normalize_gene_id_list(raw, key):
    """Validate an explicit gene-ID list (strings, trimmed, no duplicates)."""
    if raw is None:
        return []
    if isinstance(raw, str):
        raw = [x.strip() for x in raw.split(",") if x.strip()]
    if not isinstance(raw, (list, tuple)):
        raise ValueError(f"`de_excel.{key}` must be a list of non-empty gene ID strings")
    out = []
    seen = set()
    for item in raw:
        if not isinstance(item, str):
            raise ValueError(f"`de_excel.{key}` entries must be gene ID strings, got {item!r}")
        gid = item.strip()
        if not gid:
            raise ValueError(f"`de_excel.{key}` must not contain empty gene IDs")
        if gid in seen:
            raise ValueError(f"`de_excel.{key}` contains duplicate gene ID {gid!r}")
        seen.add(gid)
        out.append(gid)
    return out


def normalize_options(raw):
    """Validate/normalize the optional ``de_excel:`` config section."""
    raw = {} if raw is None else raw
    if not isinstance(raw, dict):
        raise ValueError("`de_excel` configuration must be a mapping")
    allowed = {
        "top_n",
        "padj_threshold",
        "lfc_threshold",
        "max_genes",
        "max_models",
        "max_formatted_cells",
        "include_genes",
        "exclude_genes",
        "gene_order_file",
        "group_column",
        "compact_visuals",
        "compact_visuals_max_rows",
        "compact_visuals_max_columns",
    }
    unknown = sorted(set(raw) - allowed)
    if unknown:
        raise ValueError(f"unknown `de_excel` configuration key(s): {', '.join(unknown)}")
    top_n = raw.get("top_n", DEFAULT_TOP_N)
    if isinstance(top_n, str):
        top_n = [x.strip() for x in top_n.split(",") if x.strip()]
    if not isinstance(top_n, (list, tuple)) or not top_n:
        raise ValueError("`de_excel.top_n` must be a non-empty list of positive integers")
    norm_top = []
    for value in top_n:
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError("`de_excel.top_n` must contain positive integers")
        norm_top.append(int(value))
    if len(set(norm_top)) != len(norm_top):
        raise ValueError("`de_excel.top_n` must not contain duplicate values")
    padj = raw.get("padj_threshold", DEFAULT_PADJ_THRESHOLD)
    if isinstance(padj, bool) or not isinstance(padj, (int, float)) or not math.isfinite(padj):
        raise ValueError("`de_excel.padj_threshold` must be a finite number")
    if padj < 0 or padj > 1:
        raise ValueError("`de_excel.padj_threshold` must be between 0 and 1")
    lfc = raw.get("lfc_threshold", DEFAULT_LFC_THRESHOLD)
    if isinstance(lfc, bool) or not isinstance(lfc, (int, float)) or not math.isfinite(lfc):
        raise ValueError("`de_excel.lfc_threshold` must be a finite number")
    if lfc < 0:
        raise ValueError("`de_excel.lfc_threshold` must be >= 0")
    max_genes = raw.get("max_genes", None)
    if max_genes is not None:
        if isinstance(max_genes, bool) or not isinstance(max_genes, int) or max_genes < 1:
            raise ValueError("`de_excel.max_genes` must be a positive integer or null")
    max_models = raw.get("max_models", None)
    if max_models is not None:
        if isinstance(max_models, bool) or not isinstance(max_models, int) or max_models < 1:
            raise ValueError("`de_excel.max_models` must be a positive integer or null")
    max_cells = raw.get("max_formatted_cells", DEFAULT_MAX_FORMATTED_CELLS)
    if isinstance(max_cells, bool) or not isinstance(max_cells, int) or max_cells < 0:
        raise ValueError("`de_excel.max_formatted_cells` must be an integer >= 0")
    include_genes = _normalize_gene_id_list(raw.get("include_genes"), "include_genes")
    exclude_genes = _normalize_gene_id_list(raw.get("exclude_genes"), "exclude_genes")
    overlap = sorted(set(include_genes) & set(exclude_genes))
    if overlap:
        raise ValueError(
            "`de_excel.include_genes` and `de_excel.exclude_genes` conflict for "
            f"gene ID(s): {', '.join(overlap)}"
        )
    gene_order_file = raw.get("gene_order_file", None)
    if gene_order_file is not None:
        if not isinstance(gene_order_file, str) or not gene_order_file.strip():
            raise ValueError("`de_excel.gene_order_file` must be a non-empty string or null")
        gene_order_file = gene_order_file.strip()
    group_column = raw.get("group_column", None)
    if group_column is not None:
        if not isinstance(group_column, str) or not group_column.strip():
            raise ValueError("`de_excel.group_column` must be a non-empty string or null")
        group_column = group_column.strip()
    compact_visuals = raw.get("compact_visuals", False)
    if not isinstance(compact_visuals, bool):
        raise ValueError("`de_excel.compact_visuals` must be a boolean")
    cv_rows = raw.get("compact_visuals_max_rows", DEFAULT_COMPACT_VISUALS_MAX_ROWS)
    if isinstance(cv_rows, bool) or not isinstance(cv_rows, int) or cv_rows < 0:
        raise ValueError("`de_excel.compact_visuals_max_rows` must be an integer >= 0")
    cv_cols = raw.get("compact_visuals_max_columns", DEFAULT_COMPACT_VISUALS_MAX_COLUMNS)
    if isinstance(cv_cols, bool) or not isinstance(cv_cols, int) or cv_cols < 0:
        raise ValueError("`de_excel.compact_visuals_max_columns` must be an integer >= 0")
    return {
        "top_n": norm_top,
        "padj_threshold": float(padj),
        "lfc_threshold": float(lfc),
        "max_genes": max_genes,
        "max_models": max_models,
        "max_formatted_cells": int(max_cells),
        "include_genes": include_genes,
        "exclude_genes": exclude_genes,
        "gene_order_file": gene_order_file,
        "group_column": group_column,
        "compact_visuals": compact_visuals,
        "compact_visuals_max_rows": int(cv_rows),
        "compact_visuals_max_columns": int(cv_cols),
    }


def load_config(path):
    import yaml

    with open(path, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    if not isinstance(data, dict):
        raise ValueError(f"config file must contain a YAML mapping: {path}")
    return data


# ---------------------------------------------------------------------------
# Manifest / declared-file helpers (active-manifest-only inputs)
# ---------------------------------------------------------------------------
def declared_files(manifest):
    raw = manifest.get("files") if isinstance(manifest, dict) else None
    if isinstance(raw, dict):
        raw = list(raw.values())
    if not isinstance(raw, list):
        return []
    out = []
    for item in raw:
        s = _s(item)
        if s and s not in out:
            out.append(s)
    return out


def manifest_file_sizes(manifest):
    sizes = manifest.get("file_sizes") if isinstance(manifest, dict) else None
    if not isinstance(sizes, dict):
        return {}
    out = {}
    for key, val in sizes.items():
        try:
            out[str(key)] = int(float(val))
        except Exception:
            continue
    return out


def declared_file_problem(manifest, base_dir, rel):
    """Return None if rel is declared and on-disk size matches, else reason."""
    declared = declared_files(manifest)
    if rel not in declared:
        return f"'{rel}' is not declared in active modern_de.manifest.json"
    fp = Path(base_dir) / rel
    if not fp.exists() or fp.is_dir():
        return f"declared file '{rel}' is missing on disk"
    sizes = manifest_file_sizes(manifest)
    if rel in sizes:
        actual = fp.stat().st_size
        if actual != sizes[rel]:
            return (
                f"declared file '{rel}' changed size "
                f"({actual} on disk != {sizes[rel]} recorded in manifest)"
            )
    return None


def validate_modern_manifest(
    manifest, expected_model=None, expected_slug=None, expected_organism=None
):
    if not isinstance(manifest, dict):
        raise ValueError("modern_de manifest must be a JSON object")
    step = _scalar(manifest.get("step"))
    if step != "modern_de":
        raise ValueError(f"manifest is not a modern_de manifest (step={step or '<missing>'})")
    slug = _scalar(manifest.get("slug"))
    if expected_slug is not None and slug != str(expected_slug):
        raise ValueError(
            f"manifest belongs to slug '{slug or '<missing>'}', expected '{expected_slug}'"
        )
    model = _scalar(manifest.get("model"))
    if expected_model is not None and model is not None and model != str(expected_model):
        raise ValueError(f"manifest belongs to model '{model}', expected '{expected_model}'")
    org = _scalar(manifest.get("organism"))
    if expected_organism and org and org.casefold() != str(expected_organism).casefold():
        raise ValueError(f"manifest belongs to organism '{org}', expected '{expected_organism}'")
    return True


def extract_direction(manifest):
    """Extract tested effect direction/source from a modern_de manifest."""
    c = manifest.get("contrast") if isinstance(manifest, dict) else None
    if isinstance(c, dict):
        factor = _scalar(c.get("factor"))
        num = _scalar(c.get("numerator"))
        den = _scalar(c.get("denominator"))
        if factor and num and den:
            return {
                "direction": f"{factor}:{num}_vs_{den}",
                "source": "manifest.contrast",
                "verified": True,
            }
    tsg = manifest.get("two_sample_groups") if isinstance(manifest, dict) else None
    if isinstance(tsg, dict):
        num = _scalar(tsg.get("numerator"))
        den = _scalar(tsg.get("denominator"))
        if num and den:
            return {
                "direction": f"two_sample:{num}_vs_{den}",
                "source": "manifest.two_sample_groups",
                "verified": True,
            }
    for key in ("limma_effect", "coefficient", "deseq2_coefficient", "effect_description"):
        val = _scalar(manifest.get(key)) if isinstance(manifest, dict) else None
        if val:
            return {
                "direction": val,
                "source": f"manifest.{key}",
                "verified": True,
            }
    return {"direction": None, "source": None, "verified": False}
