"""Advanced opt-in RNA-seq interpretation steps for RTrans.

Implements lightweight, manifest-declared steps that build on the existing
modern_de / enrichplot / gene_families / gene_panels outputs:

* de_uncertainty      -- LFC confidence intervals, method consensus and
                         threshold sensitivity;
* enrichment_modules  -- leading-edge overlap modules of enriched terms;
* plant_annotation    -- exploratory rule-based TF family / CAZy / functional
                         classes (heuristic candidates) with optional
                         external mapping tables;
* regulator_activity  -- exploratory TF activity heuristic from a TF-target
                         prior (external GMT/TSV, PlantRegMap orthology or
                         explicit co-expression fallback); not validated
                         ULM/AUCell;
* contrast_meta       -- direction-aware consistency across contrast groups;
* external_validation -- ortholog evidence from the shared family database
                         and optional external DE replication tables;
* reporting_checklist -- automatic reporting/reproducibility checklist.

R-based steps (pathway_activity_de, robustness, isoform_dtu) live in their
own scripts and use the same manifest/output conventions.

Manifest status schema (shared with the R scripts, documented in
docs/advanced_steps.md): ``ok`` (non-empty results, only optional info
warnings), ``partial`` (results present but warning-level warnings or partial
model/method coverage), ``empty`` (inputs present but 0 result rows),
``unavailable`` (essential inputs missing/unusable), ``error`` (exception
while running) and ``skipped`` (step/analysis not applicable). Precedence:
error > skipped > unavailable > empty > partial > ok.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from rtrans_core.io import atomic_write_json
from rtrans_core.paths import display_path

from de_method_registry import (
    consumer_method_keys,
    get_method as _get_de_method,
    inferential_keys as _inferential_de_keys,
    maybe_get_method as _maybe_get_de_method,
)
from gene_panels import (
    _clean_str,
    _collection_from_filename,
    _find_declared,
    _manifest_files,
    _parse_float,
    _parse_leading_edge,
    _read_json,
    _tsv_cell,
    _unique_ordered,
    _write_tsv,
    find_annotation_path,
    load_annotations,
    resolve_models,
)

SCHEMA_VERSION = 1
STEP_NAMES = (
    "de_uncertainty",
    "enrichment_modules",
    "pathway_activity_de",
    "plant_annotation",
    "regulator_activity",
    "contrast_meta",
    "robustness",
    "isoform_dtu",
    "external_validation",
    "reporting_checklist",
)

# Shared manifest status schema for Python and R advanced steps (issue #69).
MANIFEST_STATUSES = ("ok", "partial", "empty", "unavailable", "error", "skipped")
EXPLORATORY_METHOD_CLASS = "exploratory"


def _now_iso():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _load_cfg(config=None, config_path=None):
    if isinstance(config, dict):
        return dict(config)
    if config_path:
        from gene_panels import load_config_yaml
        return load_config_yaml(config_path)
    return {}


def _results_abs(root, results_dir):
    p = Path(results_dir)
    if not p.is_absolute():
        p = Path(root) / p
    return p.resolve()


def _clean_dir(out_dir):
    out_dir = Path(out_dir)
    if out_dir.exists():
        for child in sorted(out_dir.iterdir(), key=lambda x: x.name):
            if child.is_dir():
                shutil.rmtree(child)
            else:
                child.unlink()
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def _write_manifest(out_dir, manifest):
    atomic_write_json(Path(out_dir) / f"{manifest['step']}.manifest.json", manifest)
    return Path(out_dir) / f"{manifest['step']}.manifest.json"


def _warning_severity(entry):
    if isinstance(entry, dict):
        return str(entry.get("severity") or "warning").lower()
    return "warning"


def _warning_level_codes(warnings):
    """Return de-duplicated codes for warning-severity (non-info) entries."""
    codes = []
    for entry in warnings or []:
        if isinstance(entry, dict):
            if _warning_severity(entry) in ("info", "debug"):
                continue
            codes.append(str(entry.get("code") or "warning"))
        elif str(entry or "").strip():
            codes.append("warning")
    return list(dict.fromkeys(codes))


def _derive_status(warnings=None, *, n_results=None, error_detail=None,
                   skipped_detail=None, unavailable_detail=None,
                   empty_detail=None, partial_detail=None):
    """Derive manifest status/status_detail using the shared RTrans schema.

    Precedence: error > skipped > unavailable > empty > partial > ok.

    * ``error``       -- exception/fatal error while running the step;
    * ``skipped``     -- analysis not applicable/disabled (e.g. no models);
    * ``unavailable`` -- essential inputs are missing/unusable;
    * ``empty``       -- inputs present and step ran, but produced 0 result rows;
    * ``partial``     -- results produced, but warning-severity warnings or
                         partial model/method coverage occurred;
    * ``ok``          -- essential inputs present, non-empty results and only
                         optional info-severity warnings.
    """
    if error_detail:
        return "error", str(error_detail)
    if skipped_detail:
        return "skipped", str(skipped_detail)
    if unavailable_detail:
        return "unavailable", str(unavailable_detail)
    if n_results is not None and int(n_results) <= 0:
        return "empty", str(empty_detail or "0 result rows")
    codes = _warning_level_codes(warnings)
    if partial_detail or codes:
        parts = []
        if partial_detail:
            parts.append(str(partial_detail))
        if codes:
            parts.append("warnings: " + ", ".join(codes))
        return "partial", "; ".join(parts)
    return "ok", "ok"


def _finish_manifest(step, out_dir, files, payload, warnings=None,
                     status=None, status_detail=None, n_results=None):
    files = sorted(set(files))
    sizes = {}
    for rel in files:
        p = Path(out_dir) / rel
        if p.is_file():
            sizes[rel] = p.stat().st_size
    if status is None:
        if n_results is None:
            n_results = payload.get("n_results")
        if n_results is None:
            n_results = payload.get("n_rows")
        derived_status, derived_detail = _derive_status(warnings, n_results=n_results)
        status = derived_status
        if status_detail is None:
            status_detail = derived_detail
    if status not in MANIFEST_STATUSES:
        raise ValueError(f"unknown manifest status: {status!r}")
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": step,
        "status": status,
        "status_detail": status_detail or status,
        "created": _now_iso(),
        "files": files,
        "file_sizes": sizes,
        "warnings": warnings or [],
        "fallbacks": [],
    }
    manifest.update(payload)
    _write_manifest(out_dir, manifest)
    return manifest


def _warn(code, message, severity="warning", details=None):
    entry = {"code": code, "severity": severity, "message": message}
    if details:
        entry["details"] = details
    return entry


def _write_error_manifest(step, out_dir, error):
    """Write an explicit ``status=error`` manifest for an unexpected exception."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    message = str(error) or error.__class__.__name__
    return _finish_manifest(
        step,
        out_dir,
        [],
        {"notes": [f"Step raised an exception: {error.__class__.__name__}: {message}"]},
        warnings=[_warn("exception", message, severity="error")],
        status="error",
        status_detail=message,
    )


# ---------------------------------------------------------------------------
# Shared DE helpers
# ---------------------------------------------------------------------------
_DE_UNCERTAINTY_METHOD_KEYS = tuple(consumer_method_keys("de_uncertainty"))
_DE_UNCERTAINTY_PRIMARY_KEY = _DE_UNCERTAINTY_METHOD_KEYS[0]
_SHRUNKEN_METHOD_KEY = next(
    (k for k in _inferential_de_keys() if _get_de_method(k).get("is_shrunken")),
    "deseq2_apeglm",
)


def _read_de_full(path, method_key):
    """Read all rows of a declared DE table with effect/padj/uncertainty."""
    path = Path(path)
    out = {}
    reg = _maybe_get_de_method(method_key) or {}
    if not path.is_file():
        return out, [f"declared DE table missing: {path}"]
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        if "gene_id" not in header:
            return out, [f"DE table has no gene_id column: {path.name}"]
        eff_candidates = tuple(
            reg.get("effect_columns") or ("log2FoldChange", "logFC", "log2FC")
        )
        padj_candidates = tuple(
            dict.fromkeys(list(reg.get("padj_columns") or []) + ["padj", "FDR", "fdr", "qvalue"])
        )
        stat_candidates = tuple(
            dict.fromkeys(list(reg.get("stat_columns") or []) + ["stat", "t", "z"])
        )
        eff_col = next((c for c in eff_candidates if c in header), None)
        if not eff_col:
            return out, [f"DE table {path.name} has no log2FC column"]
        padj_col = next((c for c in padj_candidates if c in header), None)
        stat_col = next((c for c in stat_candidates if c in header), None)
        for row in reader:
            gid = _clean_str(row.get("gene_id"))
            if not gid:
                continue
            rec = {
                "log2FC": _parse_float(row.get(eff_col)),
                "padj": _parse_float(row.get(padj_col)) if padj_col else None,
                "pvalue": _parse_float(row.get("pvalue") or row.get("p_value") or row.get("PValue")),
                "lfcSE": _parse_float(row.get("lfcSE") or row.get("SE") or row.get("se")),
                "stat": _parse_float(row.get(stat_col)) if stat_col else None,
                "t": _parse_float(row.get("t")),
                "logCPM": _parse_float(row.get("logCPM")),
                "symbol": _clean_str(row.get("symbol")) or gid,
            }
            out[gid] = rec
    return out, []


def _de_paths(manifest, modern_dir):
    paths = {}
    for key in _DE_UNCERTAINTY_METHOD_KEYS:
        spec = _get_de_method(key)
        candidates = []
        if spec.get("family") == "deseq2":
            out = _clean_str(manifest.get("deseq2_output_file"))
            if out:
                candidates.append(out)
        candidates.append(spec["output_file"])
        rel = _find_declared(manifest, candidates)
        if rel:
            paths[key] = Path(modern_dir) / rel
    return paths


def _read_model_consensus(results, slug):
    """Read manifest-declared de_comparison consensus outputs for one model.

    Returns (records_by_gene, summary_dict, status, warnings). Missing/legacy
    de_comparison manifests yield status 'not_available' without warnings.
    Declared but missing/changed files are reported as explicit warnings.
    """
    comp_dir = Path(results) / "models" / slug / "de_comparison"
    manifest_path = comp_dir / "de_comparison.manifest.json"
    warnings = []
    if not manifest_path.is_file():
        return {}, None, "not_available", warnings
    try:
        manifest = _read_json(manifest_path)
    except Exception as exc:
        warnings.append(_warn(
            "consensus_manifest_unreadable", f"{slug}: cannot read de_comparison manifest: {exc}",
            severity="info",
        ))
        return {}, None, "unavailable", warnings
    if not isinstance(manifest, dict):
        warnings.append(_warn(
            "consensus_manifest_invalid", f"{slug}: de_comparison manifest is not an object",
            severity="info",
        ))
        return {}, None, "unavailable", warnings
    if manifest.get("step") not in (None, "de_comparison") or manifest.get("slug") not in (None, slug):
        warnings.append(_warn(
            "consensus_manifest_stale", f"{slug}: de_comparison manifest does not match model/slug",
            severity="info",
        ))
        return {}, None, "unavailable", warnings
    cblock = manifest.get("consensus") if isinstance(manifest.get("consensus"), dict) else None
    declared = _manifest_files(manifest)
    if cblock is None and not any(
        Path(rel).name in ("de_consensus.tsv", "de_consensus_summary.tsv") for rel in declared
    ):
        return {}, None, "not_declared", warnings
    declared_names = {Path(rel).name: rel for rel in declared}
    sizes = manifest.get("file_sizes") if isinstance(manifest.get("file_sizes"), dict) else {}

    def check_declared(name):
        rel = declared_names.get(name)
        if not rel:
            return None, f"'{name}' is not declared in de_comparison.manifest.json"
        fp = comp_dir / rel
        if not fp.is_file():
            return None, f"declared consensus file '{rel}' is missing on disk"
        exp = _parse_float(sizes.get(rel, sizes.get(name)))
        if exp is not None and int(fp.stat().st_size) != int(exp):
            return None, (
                f"declared consensus file '{rel}' changed size "
                f"({fp.stat().st_size} != {int(exp)})"
            )
        return fp, None

    summary = {}
    summary_rel = declared_names.get("de_consensus_summary.tsv")
    if summary_rel:
        sp, problem = check_declared("de_consensus_summary.tsv")
        if problem:
            warnings.append(_warn("consensus_file_problem", f"{slug}: {problem}", severity="info"))
            return {}, None, "error", warnings
        try:
            with open(sp, "r", encoding="utf-8-sig", newline="") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            if rows:
                sr = rows[0]
                summary = {
                    "status": _clean_str(sr.get("status")),
                    "status_reason": _clean_str(sr.get("status_reason")),
                    "enabled": _clean_str(sr.get("enabled")),
                    "min_methods": _parse_float(sr.get("min_methods")),
                    "padj_cutoff": _parse_float(sr.get("padj_cutoff")),
                    "lfc_cutoff": _parse_float(sr.get("lfc_cutoff")),
                    "n_methods_usable": _parse_float(sr.get("n_methods_usable")),
                    "rule": _clean_str(sr.get("rule")),
                    "n_genes": _parse_float(sr.get("n_genes")),
                    "n_robust_consensus": _parse_float(sr.get("n_robust_consensus")),
                    "n_direction_conflict": _parse_float(sr.get("n_direction_conflict")),
                    "n_method_disagreement": _parse_float(sr.get("n_method_disagreement")),
                }
        except Exception as exc:
            warnings.append(_warn(
                "consensus_summary_unreadable", f"{slug}: cannot read de_consensus_summary.tsv: {exc}",
                severity="info",
            ))
            return {}, None, "error", warnings
    gp, problem = check_declared("de_consensus.tsv")
    status = (
        _clean_str((cblock or {}).get("status"))
        or summary.get("status")
        or ("ok" if gp else "not_available")
    )
    if problem:
        warnings.append(_warn("consensus_file_problem", f"{slug}: {problem}", severity="info"))
        return {}, summary or None, "error", warnings
    records = {}
    try:
        with open(gp, "r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                gid = _clean_str(row.get("gene_id"))
                if not gid:
                    continue
                records[gid] = {
                    "consensus_status": _clean_str(row.get("consensus_status")),
                    "consensus_direction": _clean_str(row.get("consensus_direction")),
                    "n_methods_available": _parse_float(row.get("n_methods_available")),
                    "n_methods_significant": _parse_float(row.get("n_methods_significant")),
                    "n_methods_significant_up": _parse_float(row.get("n_methods_significant_up")),
                    "n_methods_significant_down": _parse_float(row.get("n_methods_significant_down")),
                    "n_methods_agreeing": _parse_float(row.get("n_methods_agreeing")),
                    "min_padj": _parse_float(row.get("min_padj")),
                    "max_abs_log2fc": _parse_float(row.get("max_abs_log2fc")),
                    "consensus_score": _parse_float(row.get("consensus_score")),
                    "consensus_rank": _parse_float(row.get("consensus_rank")),
                    "missing_methods": _clean_str(row.get("missing_methods")),
                    "significant_methods": _clean_str(row.get("significant_methods")),
                }
    except Exception as exc:
        warnings.append(_warn(
            "consensus_table_unreadable", f"{slug}: cannot read de_consensus.tsv: {exc}",
            severity="info",
        ))
        return {}, summary or None, "error", warnings
    return records, summary or None, status, warnings


_T_CRIT_95 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447,
    7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179,
    13: 2.160, 14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101,
    19: 2.093, 20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064,
    25: 2.060, 26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
}


def _tcrit95(df):
    df = int(max(1, min(1000, round(df))))
    if df <= 30:
        return _T_CRIT_95[df]
    if df >= 120:
        return 1.960
    # smooth interpolation between table values
    lo = 30
    hi = 120
    frac = (df - lo) / (hi - lo)
    return 2.042 * (1 - frac) + 1.960 * frac


def _ci_for(method_key, rec, df):
    """Return (ci_low, ci_high, se_or_half_width_input) for a DE method.

    Definitions are method-specific and never invented:
    * DESeq2 (Wald): log2FoldChange +/- 1.959964*lfcSE (MLE SE with shrunken
      LFC when apeglm is used; approximate);
    * limma (moderated t): logFC +/- t(0.975, residual df)*SE with
      SE=abs(logFC/t);
    * edgeR QL F-test: no per-gene SE or df.total is part of the committed
      ``de_edger_ql.tsv`` contract (logFC, logCPM, F, pvalue, padj), so a CI
      cannot be derived and is returned as NA (explicitly documented in the
      manifest; F/logCPM/pvalue are reported instead).
    """
    lfc = rec.get("log2FC")
    spec = _maybe_get_de_method(method_key) or {}
    family = str(spec.get("family") or "").lower()
    stat_col = spec.get("stat_column")
    if family == "edger" or str(stat_col) in ("F", "LR"):
        return None, None, None
    if lfc is None:
        return None, None, None
    if family == "deseq2" or stat_col == "stat":
        se = rec.get("lfcSE")
        if se is None and rec.get("stat") not in (None, 0):
            se = abs(lfc / rec["stat"])
        if se is None:
            return None, None, None
        half = 1.959964 * se
        return lfc - half, lfc + half, se
    tval = rec.get("t") if rec.get("t") is not None else rec.get("stat")
    if tval in (None, 0):
        return None, None, None
    se = abs(lfc / tval)
    half = _tcrit95(df) * se
    return lfc - half, lfc + half, se


def _consensus_label(n_sig, n_available):
    """Deterministic consensus label for an arbitrary number of methods.

    Preserves the historical three-method categories: ``all3`` (3/3),
    ``majority2`` (2/3), ``any`` (1/3) and ``none`` (0). For other available
    method counts the categories are generic: ``all<N>`` (all available),
    ``majority<K>`` (strict majority K of N when K > 1 and K < N),
    ``split<K>`` (K of N without a strict majority), ``any`` (1) and ``none``.
    """
    n_sig = int(n_sig)
    n_available = int(n_available)
    if n_available <= 0 or n_sig <= 0:
        return "none"
    if n_available == 1:
        return "all1"
    if n_sig >= n_available:
        return f"all{n_available}"
    if n_sig == 1:
        return "any"
    if n_sig * 2 > n_available:
        return f"majority{n_sig}"
    return f"split{n_sig}"


def _consensus_summary_rules(n_available):
    """Return ordered (label, min_significant) rules for threshold summaries.

    For three available methods the historical cumulative rules
    (any>=1, majority2>=2, all3>=3) are preserved. Other N uses explicit
    cumulative thresholds (any>=1, atleast<K>/majority<K>/all<N>), so counts
    remain interpretable without pretending all3 for four methods.
    """
    n_available = int(n_available)
    if n_available <= 0:
        return []
    if n_available == 3:
        return [("any", 1), ("majority2", 2), ("all3", 3)]
    rules = [("any", 1)]
    for k in range(2, n_available + 1):
        if k == n_available:
            rules.append((f"all{n_available}", k))
        elif k * 2 > n_available:
            rules.append((f"majority{k}", k))
        else:
            rules.append((f"atleast{k}", k))
    return rules


def _bh_padj(pvals):
    """Benjamini-Hochberg FDR for a list of floats/None."""
    idx = [(i, p) for i, p in enumerate(pvals) if p is not None and math.isfinite(p)]
    idx.sort(key=lambda x: x[1])
    n = len(idx)
    out = [None] * len(pvals)
    prev = 1.0
    for rank in range(n, 0, -1):
        i, p = idx[rank - 1]
        val = min(prev, p * n / rank)
        val = min(1.0, max(0.0, val))
        out[i] = val
        prev = val
    return out


def _norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


# ---------------------------------------------------------------------------
# 1. de_uncertainty
# ---------------------------------------------------------------------------
def _de_method_expected(manifest, key):
    """Return True when the modern_de manifest declares that a method ran."""
    spec = _get_de_method(key)
    tokens = {
        str(t).strip().lower()
        for t in (key, spec.get("feature"), spec.get("run_token"))
        if str(t or "").strip()
    }
    values = []
    for field in ("de_methods_run", "features"):
        raw = manifest.get(field) if isinstance(manifest, dict) else None
        if isinstance(raw, list):
            values.extend(raw)
        elif isinstance(raw, str):
            values.append(raw)
    declared = {str(v).strip().lower() for v in values if str(v or "").strip()}
    if tokens & declared:
        return True
    files = _manifest_files(manifest)
    return spec.get("output_file") in files


def _uncertainty_method_definition(key):
    spec = _get_de_method(key)
    family = str(spec.get("family") or "").lower()
    label = str(spec.get("label") or key)
    if family == "deseq2":
        return {
            "key": key, "label": label, "output_file": spec.get("output_file"),
            "ci": "log2FoldChange +/- 1.959964*lfcSE (Wald normal approximation; MLE SE, shrunken LFC when apeglm is applied)",
            "ci_computed": True,
        }
    if family == "edger":
        return {
            "key": key, "label": label, "output_file": spec.get("output_file"),
            "ci": ("not computed (NA): per-gene SE/df.total are not present in the committed "
                   "de_edger_ql.tsv contract (logFC, logCPM, F, pvalue, padj); F/pvalue/logCPM "
                   "are reported instead and no CI is invented"),
            "ci_computed": False,
        }
    return {
        "key": key, "label": label, "output_file": spec.get("output_file"),
        "ci": ("logFC +/- t(0.975, residual df)*SE with SE=abs(logFC/t); residual df = "
               "n_samples_used - length(design_columns)"),
        "ci_computed": True,
    }


def generate_de_uncertainty(root, results_dir, config=None, config_path=None,
                            models=None, out_dir=None):
    root = Path(root).resolve()
    results = _results_abs(root, results_dir)
    cfg = _load_cfg(config, config_path)
    opts = cfg.get("de_uncertainty") if isinstance(cfg.get("de_uncertainty"), dict) else {}
    padj_main = float(opts.get("padj_threshold", 0.05))
    lfc_main = float(opts.get("lfc_threshold", 1.0))
    padj_grid = opts.get("padj_thresholds") or [0.01, 0.05, 0.1]
    lfc_grid = opts.get("lfc_thresholds") or [0.0, 0.5, 1.0, 1.5]
    padj_grid = sorted({float(x) for x in padj_grid})
    lfc_grid = sorted({float(x) for x in lfc_grid})
    out = Path(out_dir) if out_dir else results / "de_uncertainty"
    if not out.is_absolute():
        out = root / out
    out = _clean_dir(out)
    model_list = resolve_models(results, cfg, models)
    warnings = []
    summary_rows = []
    methods_by_model = []
    detail_path = out / "de_uncertainty.tsv.gz"
    n_detail = 0
    models_with_manifest = 0
    de_tables_found = 0
    loose_padj = max(padj_grid) if padj_grid else padj_main
    loose_lfc = min(lfc_grid) if lfc_grid else lfc_main
    detail_cols = [
        "model_slug", "model_name", "group", "gene_id", "symbol",
        "direction_primary", "consensus", "direction", "n_methods_sig",
        "n_methods_available", "methods_available",
    ]
    for mk in _DE_UNCERTAINTY_METHOD_KEYS:
        spec = _get_de_method(mk)
        detail_cols.append(f"log2FC_{mk}")
        if spec.get("family") == "deseq2":
            detail_cols.append(f"lfcSE_{mk}")
        detail_cols.extend([
            f"ci_low_{mk}", f"ci_high_{mk}", f"padj_{mk}", f"sig_{mk}",
            f"pvalue_{mk}", f"stat_{mk}",
        ])
        if str(spec.get("stat_column") or "") == "F":
            detail_cols.append(f"F_{mk}")
        if str(spec.get("family") or "").lower() == "edger":
            detail_cols.append(f"logCPM_{mk}")
    detail_cols.extend(["ci_primary_low", "ci_primary_high", "ci_primary_method"])
    with gzip.open(detail_path, "wt", encoding="utf-8", newline="\n") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(detail_cols)
        for model in model_list:
            slug = model["slug"]
            manifest = model.get("manifest")
            if not isinstance(manifest, dict):
                warnings.append(_warn("missing_manifest", f"{slug}: modern_de.manifest.json missing"))
                continue
            models_with_manifest += 1
            modern_dir = results / "models" / slug / "modern"
            paths = _de_paths(manifest, modern_dir)
            tables = {}
            available_keys = []
            missing_info = []
            for mk in _DE_UNCERTAINTY_METHOD_KEYS:
                p = paths.get(mk)
                if not p:
                    expected = _de_method_expected(manifest, mk)
                    reason = "declared in manifest but output file not found" if expected else "not declared in manifest"
                    if expected:
                        warnings.append(_warn("missing_method", f"{slug}: method {mk} not declared"))
                    else:
                        warnings.append(_warn(
                            "method_not_declared",
                            f"{slug}: optional method {mk} not declared in manifest",
                            severity="info",
                        ))
                    tables[mk] = {}
                    missing_info.append({"method": mk, "status": "not_declared" if not expected else "missing_file",
                                         "reason": reason})
                    continue
                p = Path(p)
                if not p.is_file():
                    # _read_de_full reports "declared DE table missing" as warning.
                    data, w = _read_de_full(p, mk)
                    for msg in w:
                        warnings.append(_warn("de_read", f"{slug}: {msg}"))
                    tables[mk] = {}
                    missing_info.append({"method": mk, "status": "missing_file",
                                         "reason": "declared table missing on disk"})
                    continue
                de_tables_found += 1
                data, w = _read_de_full(p, mk)
                read_error = any(
                    ("missing" in msg or "no gene_id" in msg or "no log2FC" in msg)
                    for msg in w
                )
                for msg in w:
                    warnings.append(_warn("de_read", f"{slug}: {msg}"))
                tables[mk] = data
                if read_error:
                    missing_info.append({"method": mk, "status": "unreadable",
                                         "reason": "; ".join(w)})
                else:
                    available_keys.append(mk)
            n_available = len(available_keys)
            methods_by_model.append({
                "model_slug": slug,
                "available": available_keys,
                "n_available": n_available,
                "missing_or_skipped": missing_info,
            })
            n_samples = int(_parse_float(manifest.get("n_samples_used")) or 0)
            design_cols = manifest.get("design_columns") or []
            df = max(1, n_samples - len(design_cols)) if n_samples and design_cols else max(1, n_samples - 2)
            all_genes = set()
            for mk in available_keys:
                all_genes.update(tables[mk])
            # threshold summary counters: (method/label, pthr, lthr) -> [n, up, down]
            counters = defaultdict(lambda: [0, 0, 0])
            summary_method_keys = list(available_keys)
            consensus_rules = _consensus_summary_rules(n_available)
            for mk in summary_method_keys:
                for pthr in padj_grid:
                    for lthr in lfc_grid:
                        counters[(mk, pthr, lthr)]  # ensure deterministic row exists
            for label, _need in consensus_rules:
                for pthr in padj_grid:
                    for lthr in lfc_grid:
                        counters[(label, pthr, lthr)]
            for gid in all_genes:
                recs = {mk: tables.get(mk, {}).get(gid, {}) for mk in available_keys}
                # main significance
                sig_flags = {}
                sig_lfcs = {}
                for mk in available_keys:
                    rec = recs.get(mk, {})
                    lfc = rec.get("log2FC")
                    padj = rec.get("padj")
                    sig = (lfc is not None and padj is not None and
                           padj < padj_main and abs(lfc) >= lfc_main)
                    sig_flags[mk] = sig
                    if sig:
                        sig_lfcs[mk] = lfc
                n_sig = sum(1 for v in sig_flags.values() if v)
                consensus = _consensus_label(n_sig, n_available)
                if n_sig:
                    up = sum(1 for val in sig_lfcs.values() if val > 0)
                    down = sum(1 for val in sig_lfcs.values() if val < 0)
                    direction = "up" if up > down else ("down" if down > up else "mixed")
                else:
                    direction = "none"
                # primary direction (registry priority order among available methods)
                prim = None
                for mk in available_keys:
                    prim = recs.get(mk, {}).get("log2FC")
                    if prim is not None:
                        break
                direction_primary = "up" if (prim or 0) > 0 else ("down" if (prim or 0) < 0 else "none")
                # threshold grid per method
                for mk in available_keys:
                    rec = recs.get(mk, {})
                    lfc = rec.get("log2FC")
                    padj = rec.get("padj")
                    if lfc is None or padj is None:
                        continue
                    for pthr in padj_grid:
                        for lthr in lfc_grid:
                            if padj < pthr and abs(lfc) >= lthr:
                                c = counters[(mk, pthr, lthr)]
                                c[0] += 1
                                if lfc > 0:
                                    c[1] += 1
                                elif lfc < 0:
                                    c[2] += 1
                # consensus counters at grid over available methods
                for pthr in padj_grid:
                    for lthr in lfc_grid:
                        flags = []
                        for mk in available_keys:
                            rec = recs.get(mk, {})
                            lfc = rec.get("log2FC")
                            padj = rec.get("padj")
                            flags.append(lfc is not None and padj is not None and padj < pthr and abs(lfc) >= lthr)
                        n_sig_grid = sum(flags)
                        for label, need in consensus_rules:
                            if n_sig_grid >= need:
                                c = counters[(label, pthr, lthr)]
                                c[0] += 1
                                if prim is not None:
                                    if prim > 0:
                                        c[1] += 1
                                    elif prim < 0:
                                        c[2] += 1
                # detail row if at least one method passes loose threshold
                loose_any = any(
                    (rec.get("log2FC") is not None and rec.get("padj") is not None and
                     rec["padj"] < loose_padj and abs(rec["log2FC"]) >= loose_lfc)
                    for rec in recs.values()
                )
                if not loose_any:
                    continue
                primary_symbol = None
                for mk in available_keys:
                    primary_symbol = recs.get(mk, {}).get("symbol")
                    if primary_symbol:
                        break
                row = {
                    "model_slug": slug,
                    "model_name": model["name"],
                    "group": model.get("group") or "",
                    "gene_id": gid,
                    "symbol": primary_symbol or gid,
                    "direction_primary": direction_primary,
                    "consensus": consensus,
                    "direction": direction,
                    "n_methods_sig": n_sig,
                    "n_methods_available": n_available,
                    "methods_available": ";".join(available_keys),
                }
                for mk in _DE_UNCERTAINTY_METHOD_KEYS:
                    rec = recs.get(mk, {})
                    spec = _get_de_method(mk)
                    lfc = rec.get("log2FC")
                    padj = rec.get("padj")
                    lo, hi, se = _ci_for(mk, rec, df)
                    row[f"log2FC_{mk}"] = lfc
                    if spec.get("family") == "deseq2":
                        row[f"lfcSE_{mk}"] = se
                    row[f"ci_low_{mk}"] = lo
                    row[f"ci_high_{mk}"] = hi
                    row[f"padj_{mk}"] = padj
                    row[f"sig_{mk}"] = bool(sig_flags.get(mk))
                    row[f"pvalue_{mk}"] = rec.get("pvalue")
                    row[f"stat_{mk}"] = rec.get("stat")
                    if str(spec.get("stat_column") or "") == "F":
                        row[f"F_{mk}"] = rec.get("stat")
                    if str(spec.get("family") or "").lower() == "edger":
                        row[f"logCPM_{mk}"] = rec.get("logCPM")
                # primary CI: registry priority order among methods with a CI
                primary_ci_method = None
                for mk in _DE_UNCERTAINTY_METHOD_KEYS:
                    if row.get(f"ci_low_{mk}") is not None:
                        row["ci_primary_low"] = row.get(f"ci_low_{mk}")
                        row["ci_primary_high"] = row.get(f"ci_high_{mk}")
                        primary_ci_method = mk
                        break
                row["ci_primary_method"] = primary_ci_method
                writer.writerow([_tsv_cell(row.get(c)) for c in detail_cols])
                n_detail += 1
            for (label, pthr, lthr), (n, up, down) in sorted(counters.items()):
                summary_rows.append({
                    "model_slug": slug,
                    "model_name": model["name"],
                    "method": label,
                    "padj_threshold": pthr,
                    "lfc_threshold": lthr,
                    "n_significant": n,
                    "n_up": up,
                    "n_down": down,
                })
    summary_cols = [
        "model_slug", "model_name", "method", "padj_threshold",
        "lfc_threshold", "n_significant", "n_up", "n_down",
    ]
    summary_path = out / "de_uncertainty_summary.tsv"
    _write_tsv(summary_path, summary_cols, summary_rows)
    status, status_detail = _derive_status(
        warnings,
        skipped_detail=None if model_list else "no models configured",
        unavailable_detail=(
            "no model modern_de.manifest.json found" if model_list and models_with_manifest == 0
            else ("no declared DE tables found for configured models"
                  if model_list and de_tables_found == 0 else None)
        ),
        n_results=n_detail if model_list and de_tables_found else None,
        empty_detail="no gene passed the uncertainty threshold grid",
    )
    method_defs = {mk: _uncertainty_method_definition(mk) for mk in _DE_UNCERTAINTY_METHOD_KEYS}
    manifest = _finish_manifest(
        "de_uncertainty", out,
        [detail_path.name, summary_path.name],
        {
            "thresholds": {"padj_threshold": padj_main, "lfc_threshold": lfc_main,
                           "padj_thresholds": padj_grid, "lfc_thresholds": lfc_grid},
            "n_models": len(model_list),
            "n_detail_rows": n_detail,
            "n_summary_rows": len(summary_rows),
            "method_keys": list(_DE_UNCERTAINTY_METHOD_KEYS),
            "method_labels": {mk: _get_de_method(mk).get("label", mk)
                              for mk in _DE_UNCERTAINTY_METHOD_KEYS},
            "method_uncertainty": method_defs,
            "methods_by_model": methods_by_model,
            "consensus": {
                "definition": (
                    "Consensus is computed deterministically over the methods available "
                    "for each model (n_methods_available recorded per row): all<N> = all "
                    "available methods significant, majority<K> = strict majority K>N/2, "
                    "split<K> = K significant without strict majority, any = exactly 1, "
                    "none = 0. Historical three-method labels all3/majority2/any/none are "
                    "preserved when exactly three methods are available."
                ),
                "threshold_grid_rules": "three available methods: any>=1, majority2>=2, all3>=3; other N: cumulative any>=1, atleast<K>, majority<K>, all<N>",
            },
            "notes": [
                "DESeq2 CI uses log2FoldChange +/- 1.959964*lfcSE (MLE SE with shrunken LFC; approximate).",
                "limma CI uses logFC +/- t(0.975, residual df)*SE with SE=abs(logFC/t); residual df = n_samples_used - length(design_columns).",
                "edgeR QL CI is not computed (NA): the committed de_edger_ql.tsv contract provides logFC, logCPM, F, pvalue and padj but no per-gene SE/df.total; no CI is invented. F, pvalue and logCPM are reported instead.",
                "Method keys, output files and stat columns are derived from workflow/scripts/de_method_registry.json; missing optional methods are recorded per model and consensus uses the available method count.",
            ],
        },
        warnings,
        status=status,
        status_detail=status_detail,
        n_results=n_detail,
    )
    return manifest, out


# ---------------------------------------------------------------------------
# 2. enrichment_modules
# ---------------------------------------------------------------------------
def _load_model_enrichment_terms(model, results):
    slug = model["slug"]
    manifest = model.get("manifest")
    if not isinstance(manifest, dict):
        return []
    modern_dir = results / "models" / slug / "modern"
    rows = []
    for rel in _manifest_files(manifest):
        if not Path(rel).name.startswith("fgsea_") or not rel.endswith(".tsv"):
            continue
        p = modern_dir / rel
        if not p.is_file():
            continue
        coll = _collection_from_filename(rel, "fgsea")
        with open(p, "r", encoding="utf-8-sig", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                tid = _clean_str(r.get("pathway"))
                if not tid:
                    continue
                rows.append({
                    "enrichment_type": "FGSEA",
                    "collection": coll,
                    "term_id": tid,
                    "term_name": _clean_str(r.get("pathway_name")) or tid,
                    "padj": _parse_float(r.get("padj")),
                    "NES": _parse_float(r.get("NES")),
                    "direction": "up" if (_parse_float(r.get("NES")) or 0) > 0 else (
                        "down" if (_parse_float(r.get("NES")) or 0) < 0 else "NA"
                    ),
                    "leading_edge": _parse_leading_edge(r.get("leadingEdge")),
                })
    ep_path = results / "models" / slug / "enrichplot" / "enrichplot.manifest.json"
    if ep_path.is_file():
        try:
            ep = _read_json(ep_path)
        except Exception:
            ep = None
        if isinstance(ep, dict):
            for rel in _manifest_files(ep):
                if not Path(rel).name.startswith("ora_") or not rel.endswith(".tsv"):
                    continue
                p = ep_path.parent / rel
                if not p.is_file():
                    continue
                coll = _collection_from_filename(rel, "ora")
                with open(p, "r", encoding="utf-8-sig", newline="") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        tid = _clean_str(r.get("ID") or r.get("term_id"))
                        if not tid:
                            continue
                        rows.append({
                            "enrichment_type": "ORA",
                            "collection": coll,
                            "term_id": tid,
                            "term_name": _clean_str(r.get("Description") or r.get("term_name")) or tid,
                            "padj": _parse_float(r.get("p.adjust")),
                            "NES": None,
                            "direction": "both",
                            "leading_edge": _parse_leading_edge(r.get("geneID") or r.get("leadingEdge")),
                        })
    return rows


def _cluster_terms(terms, jaccard_threshold):
    """Greedy/Jaccard clustering of term rows with leading-edge gene sets."""
    n = len(terms)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    gene_sets = [set(t["leading_edge"]) for t in terms]
    # inverted index to avoid all-pairs set intersections
    gene_to_terms = defaultdict(list)
    for i, gs in enumerate(gene_sets):
        for g in gs:
            gene_to_terms[g].append(i)
    seen_pairs = set()
    for idxs in gene_to_terms.values():
        if len(idxs) < 2:
            continue
        for a_i in range(len(idxs)):
            for b_i in range(a_i + 1, len(idxs)):
                a, b = idxs[a_i], idxs[b_i]
                if a > b:
                    a, b = b, a
                pair = (a, b)
                if pair in seen_pairs:
                    continue
                seen_pairs.add(pair)
                sa, sb = gene_sets[a], gene_sets[b]
                if not sa or not sb:
                    continue
                inter = len(sa & sb)
                if inter == 0:
                    continue
                jac = inter / len(sa | sb)
                if jac >= jaccard_threshold:
                    union(a, b)
    groups = defaultdict(list)
    for i in range(n):
        groups[find(i)].append(i)
    modules = []
    for members in groups.values():
        mrows = [terms[i] for i in members]
        mrows.sort(key=lambda r: (
            0 if r.get("padj") is not None else 1,
            r.get("padj") if r.get("padj") is not None else 1e9,
            -(abs(r.get("NES") or 0.0)),
            r.get("term_id") or "",
        ))
        rep = mrows[0]
        le = set()
        for r in mrows:
            le.update(r["leading_edge"])
        modules.append({
            "representative": rep,
            "terms": mrows,
            "leading_edge": sorted(le),
        })
    modules.sort(key=lambda m: (
        0 if m["representative"].get("padj") is not None else 1,
        m["representative"].get("padj") if m["representative"].get("padj") is not None else 1e9,
        -(abs(m["representative"].get("NES") or 0.0)),
        m["representative"].get("term_id") or "",
    ))
    return modules


def generate_enrichment_modules(root, results_dir, config=None, config_path=None,
                                models=None, out_dir=None):
    root = Path(root).resolve()
    results = _results_abs(root, results_dir)
    cfg = _load_cfg(config, config_path)
    opts = cfg.get("enrichment_modules") if isinstance(cfg.get("enrichment_modules"), dict) else {}
    padj_cut = float(opts.get("padj_threshold", 0.1))
    jac_thr = float(opts.get("jaccard_threshold", 0.25))
    max_terms = int(opts.get("max_terms", 250))
    min_le = int(opts.get("min_leading_edge", 1))
    out = Path(out_dir) if out_dir else results / "enrichment_modules"
    if not out.is_absolute():
        out = root / out
    out = _clean_dir(out)
    model_list = resolve_models(results, cfg, models)
    warnings = []
    term_rows = []
    module_rows = []
    raw_term_count = 0
    for model in model_list:
        slug = model["slug"]
        rows = _load_model_enrichment_terms(model, results)
        raw_term_count += len(rows)
        if not rows:
            continue
        # Keep relevant significant rows; if none pass threshold, keep top 50.
        filtered = [
            r for r in rows
            if r.get("padj") is not None and r["padj"] <= padj_cut
            and len(r["leading_edge"]) >= min_le
        ]
        if not filtered:
            filtered = sorted(
                [r for r in rows if r.get("padj") is not None],
                key=lambda r: (r["padj"], -(abs(r.get("NES") or 0.0))),
            )[:50]
        # deduplicate by (collection, term_id), keep best
        best = {}
        for r in filtered:
            key = (r["collection"], r["term_id"])
            if key not in best or (r.get("padj") or 1e9) < (best[key].get("padj") or 1e9):
                best[key] = r
        rows = list(best.values())
        rows.sort(key=lambda r: (
            r.get("padj") if r.get("padj") is not None else 1e9,
            -(abs(r.get("NES") or 0.0)),
            r.get("term_id") or "",
        ))
        rows = rows[:max_terms]
        modules = _cluster_terms(rows, jac_thr)
        for m_idx, mod in enumerate(modules, start=1):
            mid = f"M{m_idx:03d}"
            rep = mod["representative"]
            for t in mod["terms"]:
                term_rows.append({
                    "model_slug": slug,
                    "model_name": model["name"],
                    "collection": t["collection"],
                    "enrichment_type": t["enrichment_type"],
                    "module_id": mid,
                    "is_representative": t is rep,
                    "term_id": t["term_id"],
                    "term_name": t["term_name"],
                    "direction": t["direction"],
                    "padj": t["padj"],
                    "NES": t["NES"],
                    "n_leading_edge": len(t["leading_edge"]),
                    "leading_edge": ";".join(t["leading_edge"]),
                })
            module_rows.append({
                "model_slug": slug,
                "model_name": model["name"],
                "module_id": mid,
                "n_terms": len(mod["terms"]),
                "n_collections": len({t["collection"] for t in mod["terms"]}),
                "representative_term_id": rep["term_id"],
                "representative_term_name": rep["term_name"],
                "representative_collection": rep["collection"],
                "direction": rep["direction"],
                "best_padj": rep["padj"],
                "best_NES": rep["NES"],
                "n_leading_edge_genes": len(mod["leading_edge"]),
                "terms": ";".join(f"{t['term_id']}:{t['term_name']}" for t in mod["terms"]),
                "leading_edge_genes": ";".join(mod["leading_edge"][:200]),
            })
    term_cols = [
        "model_slug", "model_name", "collection", "enrichment_type",
        "module_id", "is_representative", "term_id", "term_name",
        "direction", "padj", "NES", "n_leading_edge", "leading_edge",
    ]
    module_cols = [
        "model_slug", "model_name", "module_id", "n_terms", "n_collections",
        "representative_term_id", "representative_term_name",
        "representative_collection", "direction", "best_padj", "best_NES",
        "n_leading_edge_genes", "terms", "leading_edge_genes",
    ]
    terms_path = out / "enrichment_modules_terms.tsv"
    modules_path = out / "enrichment_modules.tsv"
    _write_tsv(terms_path, term_cols, term_rows)
    _write_tsv(modules_path, module_cols, module_rows)
    status, status_detail = _derive_status(
        warnings,
        skipped_detail=None if model_list else "no models configured",
        unavailable_detail=(
            "no FGSEA/ORA enrichment term tables found for configured models"
            if model_list and raw_term_count == 0 else None
        ),
        n_results=len(module_rows) if raw_term_count else None,
        empty_detail="no enrichment terms passed filters",
    )
    manifest = _finish_manifest(
        "enrichment_modules", out, [terms_path.name, modules_path.name],
        {
            "options": {"padj_threshold": padj_cut, "jaccard_threshold": jac_thr,
                        "max_terms": max_terms, "min_leading_edge": min_le},
            "n_models": len(model_list),
            "n_modules": len(module_rows),
            "n_term_rows": len(term_rows),
            "notes": [
                "Terms are clustered by Jaccard overlap of leading-edge genes within each model.",
                "Module representative is the term with smallest padj (then largest |NES|).",
            ],
        },
        warnings,
        status=status,
        status_detail=status_detail,
        n_results=len(module_rows),
    )
    return manifest, out


# ---------------------------------------------------------------------------
# 3. plant_annotation
# ---------------------------------------------------------------------------
TF_RULES = [
    ("MYB", r"\bMYB\b|myb[\s_-]*(?:transcription factor|family|domain)|MYB-related|MYB-like"),
    ("NAC", r"\bNAC\b|NAC[\s_-]*(?:transcription factor|domain)|NAM domain"),
    ("WRKY", r"\bWRKY\b|WRKY[\s_-]*transcription factor"),
    ("bHLH", r"\bbHLH\b|basic helix-loop-helix"),
    ("AP2/ERF", r"\bAP2\b|\bERF\b|ethylene-responsive transcription factor|AP2/ERF|AP2-like"),
    ("bZIP", r"\bbZIP\b|basic leucine zipper"),
    ("C2H2", r"\bC2H2\b|zinc finger protein.{0,40}(?:C2H2|ZFP)|C2H2-type"),
    ("C3H", r"\bC3H\b|CCCH"),
    ("MADS", r"\bMADS\b|MADS-box"),
    ("GRAS", r"\bGRAS\b|GRAS domain"),
    ("HD-ZIP", r"homeobox|homeodomain|HD-ZIP"),
    ("ARF", r"auxin response factor|\bARF\b"),
    ("SBP", r"\bSBP\b|\bSPL\b|SQUAMOSA promoter"),
    ("TCP", r"\bTCP\b|TCP transcription factor"),
    ("HSF", r"heat shock transcription factor|\bHSF\b"),
    ("Dof", r"\bDof\b|Dof zinc finger"),
    ("B3", r"\bB3\b|B3 domain"),
    ("GATA", r"\bGATA\b|GATA transcription factor"),
    ("NF-Y", r"\bNF-Y\b|nuclear factor Y"),
    ("TALE", r"\bTALE\b|three-amino-acid-loop-extension|KNOX|BELL"),
    ("Trihelix", r"trihelix"),
    ("WOX", r"\bWOX\b|WUSCHEL"),
    ("YABBY", r"\bYABBY\b|YABBY domain"),
    ("LSD", r"\bLSD\b|LESION SIMULATING DISEASE"),
    ("E2F/DP", r"E2F|DP transcription factor"),
    ("BES1/BZR1", r"BES1|BZR1|brassinosteroid.{0,30}transcription"),
    ("S1Fa-like", r"S1Fa"),
    ("Nin-like", r"Nin-like|NIN-like"),
]
TF_FALLBACK = r"transcription factor|transcriptional regulator|DNA-binding protein"
CAZY_GH = re.compile(r"glycoside hydrolase(?:\s+superfamily)?(?:,\s*family|\s+family)\s*(\d+)", re.I)
CAZY_GT = re.compile(r"glycosyltransferase(?:\s+family|\s+family\s+)?\s*(\d+)", re.I)
CAZY_PL = re.compile(r"(?:polysaccharide lyase|pectate lyase|pectin lyase)(?:,\s*family|\s+family)?\s*(\d+)", re.I)
CAZY_CE = re.compile(r"(?:carbohydrate esterase|pectinesterase|acetylxylan esterase)(?:,\s*family|\s+family)?\s*(\d+)", re.I)


def _classify_tf(description):
    text = description or ""
    families = []
    for fam, pat in TF_RULES:
        if re.search(pat, text, re.I):
            families.append(fam)
    if not families and re.search(TF_FALLBACK, text, re.I):
        families = ["other_TF"]
    return _unique_ordered(families)


def _classify_cazy(description):
    text = description or ""
    fams = []
    for rx, prefix in ((CAZY_GH, "GH"), (CAZY_GT, "GT"), (CAZY_PL, "PL"), (CAZY_CE, "CE")):
        for m in rx.finditer(text):
            fams.append(f"{prefix}{m.group(1)}")
    # conservative named cell-wall enzyme classes when no numeric family
    if not fams:
        if re.search(r"pectinesterase|pectin methylesterase", text, re.I) and not re.search(r"inhibitor", text, re.I):
            fams.append("CE8")
        elif re.search(r"polygalacturonase", text, re.I):
            fams.append("GH28")
        elif re.search(r"pectate lyase|pectin lyase", text, re.I):
            fams.append("PL1/PL9/PL10")
        elif re.search(r"xyloglucan endotransglucosylase|beta-glucanase", text, re.I):
            fams.append("GH16")
        elif re.search(r"cellulose synthase", text, re.I):
            fams.append("GT2")
        elif re.search(r"glycosyltransferase 61", text, re.I):
            fams.append("GT61")
    return _unique_ordered(fams)


def _classify_functional(description, tf_fams, cazy_fams):
    text = description or ""
    classes = []
    if re.search(r"lignin|cinnamyl|cinnamate|4-coumarate|laccase|dirigent|DESIGUAL|phenylcoumaran", text, re.I):
        classes.append("lignin_phenylpropanoid")
    if re.search(r"cell wall|cellulose|hemicellulose|xyloglucan|xylan|pectin|pectate|polygalacturon|expansin|arabinogalactan|extensin|fasciclin|callose|glucan synthase|glucanase|chitinase", text, re.I):
        classes.append("cell_wall")
    if tf_fams:
        classes.append("transcription_factor")
    if cazy_fams:
        classes.append("carbohydrate_active_enzyme")
    if re.search(r"peroxidase|glutathione S-transferase|cytochrome P450|UDP-glycosyltransferase|flavonoid|chalcone|anthocyan|isoflavone|terpene synthase", text, re.I):
        classes.append("secondary_metabolism_defense")
    if re.search(r"kinase|phosphatase|receptor-like|calcium|G-protein|auxin|abscisic acid|ethylene|jasmon|salicyl", text, re.I):
        classes.append("signaling_hormone")
    if re.search(r"transporter|channel|permease|ABC transporter|MFS|sugar transporter|aquaporin", text, re.I):
        classes.append("transport")
    if re.search(r"photosynth|chlorophyll|rubisco|photosystem|electron transport", text, re.I):
        classes.append("photosynthesis_energy")
    if re.search(r"ribosom|translation|elongation factor|proteasome|ubiquitin|chaperone|heat shock protein", text, re.I):
        classes.append("protein_metabolism_folding")
    if re.search(r"DNA replication|DNA repair|histone|chromatin|cell cycle|mitosis|meiosis", text, re.I):
        classes.append("DNA_chromatin_cell_cycle")
    if re.search(r"transcription factor|RNA polymerase|splicing|RNA processing|ribonuclease", text, re.I) and "transcription_factor" not in classes:
        classes.append("RNA_processing_transcription")
    return _unique_ordered(classes)


def _resolve_shared_db_path(root, results, cfg):
    """Resolve the shared OrthoFinder DB directory from config or manifest."""
    db_path = None
    gf_cfg = cfg.get("gene_families") if isinstance(cfg.get("gene_families"), dict) else {}
    shared = gf_cfg.get("shared_db")
    if isinstance(shared, dict):
        db_path = shared.get("path")
    elif isinstance(shared, str):
        db_path = shared
    if not db_path:
        mf = results / "gene_families" / "gene_families.manifest.json"
        if mf.is_file():
            try:
                man = _read_json(mf)
                for src in man.get("sources") or []:
                    if isinstance(src, dict) and src.get("db_path"):
                        db_path = src["db_path"]
                        break
            except Exception:
                pass
    if not isinstance(db_path, str) or not db_path.strip():
        return None
    dp = Path(db_path)
    if not dp.is_absolute():
        dp = root / dp
    return dp


def _load_planttfdb_orthology_mapping(root, results, cfg, ext_db_dir):
    """Map PlantTFDB TF families onto organism genes via shared OrthoFinder DB."""
    tf_dir = Path(ext_db_dir) / "planttfdb"
    if not tf_dir.is_dir():
        return {}, None
    species_map = {
        "Ath": "arabidopsis", "Mtr": "medicago",
        "Lus": "linum", "Ahy": "amaranthus",
    }
    ref_tf = defaultdict(lambda: defaultdict(set))
    for code, pk in species_map.items():
        p = tf_dir / f"{code}_TF_list.txt.gz"
        if not p.is_file():
            p = tf_dir / f"{code}_TF_list.txt"
        if not p.is_file():
            continue
        try:
            opener = gzip.open if str(p).endswith(".gz") else open
            with opener(p, "rt", encoding="utf-8-sig", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                for row in reader:
                    gid = _clean_str(row.get("Gene_ID"))
                    fam = _clean_str(row.get("Family"))
                    if gid and fam:
                        ref_tf[pk][gid].add(fam)
        except Exception:
            continue
    if not ref_tf:
        return {}, None
    # shared DB members
    dp = _resolve_shared_db_path(root, results, cfg)
    if dp is None:
        return {}, None
    members_file = dp / "members.tsv"
    if not members_file.is_file():
        return {}, None
    family_tf = defaultdict(set)
    try:
        with open(members_file, "r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                pk = _clean_str(row.get("profile_key"))
                if pk not in ref_tf:
                    continue
                gid = _clean_str(row.get("gene_id"))
                fam = _clean_str(row.get("family_id"))
                if gid and fam and gid in ref_tf[pk]:
                    family_tf[fam].update(ref_tf[pk][gid])
    except Exception:
        return {}, None
    if not family_tf:
        return {}, None
    # Kuban/organism gene -> family from gene_families output
    gene_family = {}
    gf_manifest = results / "gene_families" / "gene_families.manifest.json"
    if gf_manifest.is_file():
        try:
            gf = _read_json(gf_manifest)
            rel = _find_declared(gf, ["gene_families.tsv"])
            if rel:
                p = gf_manifest.parent / rel
                if p.is_file():
                    with open(p, "r", encoding="utf-8-sig", newline="") as fh:
                        for row in csv.DictReader(fh, delimiter="\t"):
                            gid = _clean_str(row.get("gene_id"))
                            fid = _clean_str(row.get("family_id"))
                            src = _clean_str(row.get("family_source"))
                            if gid and fid and src != "diamond_self_clusters":
                                gene_family[gid] = fid
        except Exception:
            pass
    mapping = {}
    for gid, fam in gene_family.items():
        fams = family_tf.get(fam)
        if fams:
            mapping[gid] = set(fams)
    return mapping, tf_dir


def generate_plant_annotation(root, results_dir, config=None, config_path=None,
                              models=None, out_dir=None):
    root = Path(root).resolve()
    results = _results_abs(root, results_dir)
    cfg = _load_cfg(config, config_path)
    opts = cfg.get("plant_annotation") if isinstance(cfg.get("plant_annotation"), dict) else {}
    ext_db_cfg = opts.get("external_db_dir") or "resources/functional_db"
    ext_db_dir = Path(ext_db_cfg)
    if not ext_db_dir.is_absolute():
        ext_db_dir = root / ext_db_dir
    tfdb_mapping, tfdb_dir = _load_planttfdb_orthology_mapping(root, results, cfg, ext_db_dir)
    out = Path(out_dir) if out_dir else results / "plant_annotation"
    if not out.is_absolute():
        out = root / out
    out = _clean_dir(out)
    ann_path = find_annotation_path(root, results, cfg)
    annotations, ann_warn = load_annotations(ann_path)
    warnings = [_warn("annotation_warning", m) for m in ann_warn]
    if not annotations:
        warnings.append(_warn("annotation_unavailable", "annotation table not found"))
    # optional external mapping tables
    ext = {}
    for key, cfg_key in (("tf", "tf_mapping"), ("cazy", "cazy_mapping"), ("mapman", "mapman_mapping")):
        p = opts.get(cfg_key)
        if isinstance(p, str) and p.strip():
            pp = Path(p)
            if not pp.is_absolute():
                pp = root / pp
            if pp.is_file():
                ext[key] = pp
            else:
                warnings.append(_warn("missing_external_mapping", f"{cfg_key} not found: {pp}"))
    ext_maps = {k: defaultdict(set) for k in ext}
    for key, pp in ext.items():
        try:
            with open(pp, "r", encoding="utf-8-sig", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                for row in reader:
                    gid = _clean_str(row.get("gene_id"))
                    val = _clean_str(row.get("value") or row.get("family") or row.get("bin") or row.get("mapman_bin"))
                    if gid and val:
                        ext_maps[key][gid].add(val)
        except Exception as exc:
            warnings.append(_warn("external_mapping_error", f"{pp}: {exc}"))
    rows = []
    summary = Counter()
    for gid in sorted(annotations):
        rec = annotations[gid]
        desc = rec.get("description") or ""
        tf = _classify_tf(desc)
        cazy = _classify_cazy(desc)
        func = _classify_functional(desc, tf, cazy)
        mapman = []
        if "tf" in ext_maps:
            tf = _unique_ordered(list(ext_maps["tf"].get(gid, ())) + tf)
        tfdb_fams = sorted(tfdb_mapping.get(gid, ()))
        if tfdb_fams:
            tf = _unique_ordered(tfdb_fams + tf)
        if "cazy" in ext_maps:
            cazy = _unique_ordered(list(ext_maps["cazy"].get(gid, ())) + cazy)
        if "mapman" in ext_maps:
            mapman = sorted(ext_maps["mapman"].get(gid, ()))
        evidence_parts = ["rule_based"]
        if ext_maps:
            evidence_parts.append("external_mapping")
        if tfdb_fams:
            evidence_parts.append("planttfdb_orthology")
        rows.append({
            "gene_id": gid,
            "symbol": rec.get("symbol") or gid,
            "description": desc,
            "tf_family": ";".join(tf),
            "cazy_family": ";".join(cazy),
            "functional_class": ";".join(func),
            "mapman_bin": ";".join(mapman) if mapman else None,
            "evidence_source": "+".join(evidence_parts),
            "external_mapping_used": bool(ext_maps or tfdb_fams),
            "evidence_level": EXPLORATORY_METHOD_CLASS,
        })
        for fam in tf:
            summary[f"tf_family:{fam}"] += 1
        for fam in cazy:
            summary[f"cazy_family:{fam}"] += 1
        for cl in func:
            summary[f"functional_class:{cl}"] += 1
        if not tf and not cazy and not func:
            summary["unclassified"] += 1
    cols = [
        "gene_id", "symbol", "description", "tf_family", "cazy_family",
        "functional_class", "mapman_bin", "evidence_source",
        "external_mapping_used", "evidence_level",
    ]
    ann_out = out / "functional_annotations.tsv"
    _write_tsv(ann_out, cols, rows)
    sum_rows = [{"category": k, "count": v} for k, v in sorted(summary.items())]
    sum_out = out / "functional_annotation_summary.tsv"
    _write_tsv(sum_out, ["category", "count"], sum_rows)
    status, status_detail = _derive_status(
        warnings,
        unavailable_detail=(
            "annotation table not found or empty" if not annotations else None
        ),
        n_results=len(rows) if annotations else None,
        empty_detail="annotation table produced 0 rows",
    )
    manifest = _finish_manifest(
        "plant_annotation", out, [ann_out.name, sum_out.name],
        {
            "evidence_level": EXPLORATORY_METHOD_CLASS,
            "method_class": EXPLORATORY_METHOD_CLASS,
            "method_label": "Rule-based heuristic TF/CAZy/functional candidate annotation",
            "caveats": [
                "TF family, CAZy family and functional_class calls are heuristic keyword rules over annotation descriptions (optionally supplemented by external mapping tables or PlantTFDB/orthology mapping); verify before publication.",
                "Rule-based CAZy calls without protein accession evidence are candidate labels only; they are not validated enzyme assignments.",
            ],
            "n_genes": len(rows),
            "n_tf_genes": sum(1 for r in rows if r["tf_family"]),
            "n_cazy_genes": sum(1 for r in rows if r["cazy_family"]),
            "n_unclassified": summary.get("unclassified", 0),
            "external_mappings": {k: display_path(v, root) for k, v in ext.items()},
            "planttfdb": {
                "dir": display_path(tfdb_dir, root) if tfdb_dir else None,
                "genes_with_orthology_tf_family": len(tfdb_mapping),
                "n_families": len({f for fams in tfdb_mapping.values() for f in fams}),
            },
            "notes": [
                "TF family and CAZy/functional classes are rule-based candidates derived from annotation descriptions; verify before publication.",
                "External mapping tables (tf_mapping/cazy_mapping/mapman_mapping) and cached PlantTFDB TF lists (via shared OrthoFinder orthology) are used when available.",
                "All rows carry evidence_level=exploratory; method_class=exploratory labels this step as heuristic candidate annotation.",
            ],
        },
        warnings,
        status=status,
        status_detail=status_detail,
        n_results=len(rows),
    )
    return manifest, out


# ---------------------------------------------------------------------------
# 4. regulator_activity
# ---------------------------------------------------------------------------
def _read_tf_targets_file(path, root):
    p = Path(path)
    if not p.is_absolute():
        p = root / p
    targets = defaultdict(set)
    if not p.is_file():
        return targets, f"TF-target file not found: {p}"
    with open(p, "r", encoding="utf-8-sig", newline="") as fh:
        first = fh.readline()
        if not first:
            return targets, "TF-target file is empty"
        fh.seek(0)
        if first.startswith("#") or "\t" not in first:
            # GMT
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                tf = _clean_str(parts[0])
                for g in parts[2:]:
                    gid = _clean_str(g)
                    if tf and gid:
                        targets[tf].add(gid)
        else:
            reader = csv.DictReader(fh, delimiter="\t")
            header = reader.fieldnames or []
            tf_col = next((c for c in ("tf_id", "tf", "regulator", "source") if c in header), None)
            tg_col = next((c for c in ("target_id", "target", "gene_id") if c in header), None)
            if not tf_col or not tg_col:
                return targets, "TF-target TSV needs tf_id/regulator and target_id/gene_id columns"
            for row in reader:
                tf = _clean_str(row.get(tf_col))
                tg = _clean_str(row.get(tg_col))
                if tf and tg:
                    targets[tf].add(tg)
    return targets, None


def _normalize_evidence_filter(value):
    if value is None:
        return None
    if isinstance(value, str):
        items = [x.strip() for x in value.split(",") if x.strip()]
    elif isinstance(value, (list, tuple, set)):
        items = [str(x).strip() for x in value if str(x).strip()]
    else:
        return None
    if not items or any(x.lower() == "all" for x in items):
        return None
    return {x.lower() for x in items}


def _evidence_base_tokens(text):
    tokens = set()
    for part in str(text or "").split(","):
        part = part.strip()
        if not part:
            continue
        tokens.add(part.split(" (")[0].strip().lower())
    return tokens


def _build_plantregmap_orthology_prior(root, results, cfg, opts, tf_genes,
                                       max_targets_per_tf):
    """Project PlantRegMap TF-target edges onto organism genes via orthogroups."""
    info = {"configured": False}
    raw = opts.get("plantregmap_file")
    if not isinstance(raw, str) or not raw.strip():
        return {}, info, None
    info["configured"] = True
    p = Path(raw.strip())
    if not p.is_absolute():
        p = root / p
    info["path"] = display_path(p, root)
    if not p.is_file():
        return {}, info, f"PlantRegMap table not found: {p}"
    source_profile = _clean_str(opts.get("plantregmap_profile")) or "arabidopsis"
    info["source_profile"] = source_profile
    evidence_filter = _normalize_evidence_filter(opts.get("plantregmap_evidence"))
    info["evidence_filter"] = sorted(evidence_filter) if evidence_filter else "all"
    info["max_targets_per_tf"] = int(max_targets_per_tf)

    dp = _resolve_shared_db_path(root, results, cfg)
    if dp is None:
        return {}, info, "shared OrthoFinder DB path not configured/found"
    members_file = dp / "members.tsv"
    if not members_file.is_file():
        return {}, info, f"shared DB members.tsv not found: {members_file}"
    source_gene_to_family = {}
    try:
        with open(members_file, "r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                pk = _clean_str(row.get("profile_key"))
                if pk != source_profile:
                    continue
                gid = _clean_str(row.get("gene_id"))
                fam = _clean_str(row.get("family_id"))
                if not gid or not fam:
                    continue
                if source_profile == "arabidopsis":
                    gid = gid.upper()
                source_gene_to_family[gid] = fam
    except Exception as exc:
        return {}, info, f"failed to read shared DB members: {exc}"
    if not source_gene_to_family:
        return {}, info, f"no genes for source profile '{source_profile}' in shared DB"
    info["n_source_genes"] = len(source_gene_to_family)

    gene_family_path = None
    gf_manifest = results / "gene_families" / "gene_families.manifest.json"
    if gf_manifest.is_file():
        try:
            gf = _read_json(gf_manifest)
            rel = _find_declared(gf, ["gene_families.tsv"])
            if rel:
                cand = gf_manifest.parent / rel
                if cand.is_file():
                    gene_family_path = cand
        except Exception:
            pass
    if gene_family_path is None:
        cand = results / "gene_families" / "gene_families.tsv"
        if cand.is_file():
            gene_family_path = cand
    if gene_family_path is None:
        return {}, info, "gene_families.tsv not found (run gene_families first)"
    gene_family = {}
    try:
        with open(gene_family_path, "r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gid = _clean_str(row.get("gene_id"))
                fam = _clean_str(row.get("family_id"))
                src = _clean_str(row.get("family_source"))
                if gid and fam and src != "diamond_self_clusters":
                    gene_family[gid] = fam
    except Exception as exc:
        return {}, info, f"failed to read gene_families.tsv: {exc}"
    if not gene_family:
        return {}, info, "no shared-orthology gene-family mappings available"

    tf_set = set(tf_genes or ())
    family_to_targets = defaultdict(set)
    family_to_tfs = defaultdict(set)
    for gid, fam in gene_family.items():
        family_to_targets[fam].add(gid)
        if gid in tf_set:
            family_to_tfs[fam].add(gid)
    if not family_to_tfs:
        return {}, info, "no annotated TF genes map to shared orthogroups"

    pair_support = defaultdict(int)
    n_source_edges = 0
    n_accepted = 0
    n_mapped = 0
    try:
        with open(p, "r", encoding="utf-8-sig", newline="") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                if parts[0].lower() in {"tf_id", "tf", "regulator"}:
                    continue
                n_source_edges += 1
                if evidence_filter is not None:
                    ev_tokens = _evidence_base_tokens(",".join(parts[3:]))
                    if not (ev_tokens & evidence_filter):
                        continue
                n_accepted += 1
                tf_gid = _clean_str(parts[0])
                tg_gid = _clean_str(parts[2])
                if source_profile == "arabidopsis":
                    tf_gid = tf_gid.upper()
                    tg_gid = tg_gid.upper()
                tf_fam = source_gene_to_family.get(tf_gid)
                tg_fam = source_gene_to_family.get(tg_gid)
                if not tf_fam or not tg_fam:
                    continue
                if tf_fam not in family_to_tfs or tg_fam not in family_to_targets:
                    continue
                pair_support[(tf_fam, tg_fam)] += 1
                n_mapped += 1
    except Exception as exc:
        return {}, info, f"failed to read PlantRegMap table: {exc}"
    info["n_source_edges"] = n_source_edges
    info["n_accepted_edges"] = n_accepted
    info["n_mapped_edges"] = n_mapped
    info["n_family_pairs"] = len(pair_support)
    if not pair_support:
        return {}, info, "no PlantRegMap edges mapped to shared orthogroups"

    ft_to_fg_support = defaultdict(dict)
    for (ft, fg), support in pair_support.items():
        ft_to_fg_support[ft][fg] = support
    cap = int(max_targets_per_tf) if max_targets_per_tf else 0
    targets = {}
    n_edges = 0
    for ft, fg_support in ft_to_fg_support.items():
        ktfs = family_to_tfs.get(ft)
        if not ktfs:
            continue
        candidates = []
        for fg, support in fg_support.items():
            ktgs = family_to_targets.get(fg)
            if not ktgs:
                continue
            fsize = len(ktgs)
            for gid in ktgs:
                candidates.append((support, fsize, gid))
        if not candidates:
            continue
        candidates.sort(key=lambda x: (-x[0], x[1], x[2]))
        ranked = []
        seen = set()
        for _support, _fsize, gid in candidates:
            if gid in seen:
                continue
            seen.add(gid)
            ranked.append(gid)
            if cap > 0 and len(ranked) >= cap:
                break
        for ktf in ktfs:
            tgs = [gid for gid in ranked if gid != ktf]
            if tgs:
                targets[ktf] = set(tgs)
                n_edges += len(tgs)
    info["n_tfs_with_prior"] = len(targets)
    info["n_edges"] = n_edges
    if not targets:
        return {}, info, "PlantRegMap orthology projection yielded no TF-target edges"
    return targets, info, None


def _build_coexpression_prior(cfg, root, results, tf_genes, top_targets, min_corr):
    """Build explicit co-expression TF-target proxy from log2 CPM."""
    import numpy as np
    # Try counts table from config; fallback to first available cpm_matrix.
    counts_cfg = cfg.get("counts") if isinstance(cfg.get("counts"), dict) else {}
    counts_path = counts_cfg.get("table")
    samples_path = cfg.get("samples")
    sample_names = None
    if isinstance(samples_path, str) and samples_path.strip():
        sp = Path(samples_path)
        if not sp.is_absolute():
            sp = root / sp
        if sp.is_file():
            try:
                with open(sp, "r", encoding="utf-8-sig", newline="") as fh:
                    reader = csv.DictReader(fh, delimiter="\t")
                    if reader.fieldnames and "Sample names" in reader.fieldnames:
                        sample_names = [r["Sample names"].strip() for r in reader if r.get("Sample names", "").strip()]
            except Exception:
                sample_names = None
    matrix = None
    genes = []
    if isinstance(counts_path, str) and counts_path.strip():
        cp = Path(counts_path)
        if not cp.is_absolute():
            cp = root / cp
        if cp.is_file():
            with open(cp, "r", encoding="utf-8-sig", newline="") as fh:
                reader = csv.reader(fh, delimiter="\t")
                header = next(reader)
                # identify gene column and sample columns
                sample_set = set(sample_names or [])
                if sample_set:
                    cols = [i for i, h in enumerate(header) if h in sample_set]
                else:
                    cols = list(range(1, len(header)))
                gi = 0
                data_rows = []
                for row in reader:
                    if len(row) <= gi:
                        continue
                    gid = _clean_str(row[gi])
                    if not gid:
                        continue
                    try:
                        vals = [float(row[i]) for i in cols]
                    except Exception:
                        continue
                    data_rows.append((gid, vals))
                if data_rows:
                    genes = [x[0] for x in data_rows]
                    matrix = np.array([x[1] for x in data_rows], dtype=np.float64)
    if matrix is None:
        # fallback to cpm_matrix.tsv from first model manifest
        for m in resolve_models(results, cfg, None):
            p = results / "models" / m["slug"] / "modern" / "cpm_matrix.tsv"
            if p.is_file():
                with open(p, "r", encoding="utf-8-sig", newline="") as fh:
                    reader = csv.reader(fh, delimiter="\t")
                    header = next(reader)
                    cols = list(range(1, len(header)))
                    rows = []
                    for row in reader:
                        gid = _clean_str(row[0])
                        if not gid:
                            continue
                        try:
                            vals = [float(row[i]) for i in cols]
                        except Exception:
                            continue
                        rows.append((gid, vals))
                    if rows:
                        genes = [x[0] for x in rows]
                        matrix = np.array([x[1] for x in rows], dtype=np.float64)
                break
    if matrix is None or matrix.size == 0:
        return {}, "no count/CPM matrix available for co-expression prior"
    # CPM if raw counts; log2(x+1)
    col_sums = matrix.sum(axis=0)
    cpm = matrix / np.where(col_sums > 0, col_sums, 1.0) * 1e6
    logm = np.log2(cpm + 1.0)
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    # filter to genes with variance > 0
    var = logm.var(axis=1)
    keep = np.where(var > 0)[0]
    if len(keep) == 0:
        return {}, "all genes have zero variance in count/CPM matrix"
    sub = logm[keep, :]
    sub = (sub - sub.mean(axis=1, keepdims=True)) / sub.std(axis=1, keepdims=True)
    tf_idx = [(tf, gene_to_idx[tf]) for tf in tf_genes if tf in gene_to_idx and var[gene_to_idx[tf]] > 0]
    if not tf_idx:
        return {}, "no annotated TF genes present in count/CPM matrix"
    tf_mat = logm[[i for _, i in tf_idx], :]
    tf_mat = (tf_mat - tf_mat.mean(axis=1, keepdims=True)) / tf_mat.std(axis=1, keepdims=True)
    corr = tf_mat @ sub.T / logm.shape[1]
    # map keep positions back to gene names
    keep_genes = [genes[i] for i in keep]
    targets = {}
    for r_i, (tf, tf_gene_idx) in enumerate(tf_idx):
        order = np.argsort(-corr[r_i])
        chosen = []
        for j in order:
            g = keep_genes[j]
            if g == tf:
                continue
            if corr[r_i, j] < min_corr:
                break
            chosen.append(g)
            if len(chosen) >= top_targets:
                break
        if len(chosen) >= 5:
            targets[tf] = set(chosen)
    return targets, None


def generate_regulator_activity(root, results_dir, config=None, config_path=None,
                                models=None, out_dir=None):
    root = Path(root).resolve()
    results = _results_abs(root, results_dir)
    cfg = _load_cfg(config, config_path)
    opts = cfg.get("regulator_activity") if isinstance(cfg.get("regulator_activity"), dict) else {}
    out = Path(out_dir) if out_dir else results / "regulator_activity"
    if not out.is_absolute():
        out = root / out
    out = _clean_dir(out)
    warnings = []
    model_list = resolve_models(results, cfg, models)
    min_targets = int(opts.get("min_targets", 5))
    top_targets = int(opts.get("top_targets", 50))
    min_corr = float(opts.get("min_correlation", 0.5))
    max_targets_per_tf = int(opts.get("max_targets_per_tf", 500))
    # TF annotations from plant_annotation output or rule-based on annotation.
    ann_path = find_annotation_path(root, results, cfg)
    annotations, _ = load_annotations(ann_path)
    tf_family = {}
    for gid, rec in annotations.items():
        fams = _classify_tf(rec.get("description") or "")
        if fams:
            tf_family[gid] = ";".join(fams)
    pa_manifest = results / "plant_annotation" / "plant_annotation.manifest.json"
    if pa_manifest.is_file():
        pa_file = results / "plant_annotation" / "functional_annotations.tsv"
        if pa_file.is_file():
            try:
                with open(pa_file, "r", encoding="utf-8-sig", newline="") as fh:
                    for row in csv.DictReader(fh, delimiter="\t"):
                        gid = _clean_str(row.get("gene_id"))
                        fam = _clean_str(row.get("tf_family"))
                        if gid and fam:
                            tf_family[gid] = fam
            except Exception as exc:
                warnings.append(_warn("plant_annotation_read", str(exc)))
    tf_genes = sorted(tf_family)
    # Prior source: external file, PlantRegMap orthology projection, or co-expression fallback
    prior_source = "coexpression_prior"
    prior_info = {}
    targets = {}
    tf_targets_cfg = opts.get("tf_targets")
    if isinstance(tf_targets_cfg, str) and tf_targets_cfg.strip():
        targets, err = _read_tf_targets_file(tf_targets_cfg, root)
        if err:
            warnings.append(_warn("tf_targets_unavailable", err))
        elif targets:
            prior_source = "external_tf_targets"
            tf_path = Path(tf_targets_cfg)
            if not tf_path.is_absolute():
                tf_path = root / tf_path
            prior_info = {
                "configured": True,
                "path": display_path(tf_path, root),
                "n_tfs_with_prior": len(targets),
            }
    if not targets:
        targets, prior_info, err = _build_plantregmap_orthology_prior(
            root, results, cfg, opts, tf_genes, max_targets_per_tf,
        )
        if err:
            warnings.append(_warn("plantregmap_prior_unavailable", err))
        elif targets:
            prior_source = "plantregmap_orthology"
    if not targets:
        targets, err = _build_coexpression_prior(cfg, root, results, tf_genes, top_targets, min_corr)
        if err:
            warnings.append(_warn("prior_unavailable", err))
        else:
            prior_source = "coexpression_prior"
            prior_info = {
                "method": "coexpression_proxy",
                "top_targets": top_targets,
                "min_correlation": min_corr,
                "n_tfs_with_prior": len(targets),
            }
            msg = (
                "External plant TF-target prior was not configured or yielded no usable edges; "
                "regulator activity uses an explicit co-expression TF-target proxy (top correlated genes). "
                "Interpret as TF-module activity, not validated direct targets."
            )
            warnings.append(_warn("coexpression_prior_fallback", msg, severity="info"))
    prior_provenance = {
        "prior_source": prior_source,
        "prior_info": prior_info,
    }
    n_tfs_before_min = len(targets)
    targets = {tf: set(tgs) for tf, tgs in targets.items() if len(tgs) >= min_targets}
    prior_path = out / "tf_targets_used.tsv.gz"
    with gzip.open(prior_path, "wt", encoding="utf-8", newline="\n") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["tf_id", "tf_family", "target_id", "prior_source"])
        for tf in sorted(targets):
            for tg in sorted(targets[tf]):
                writer.writerow([tf, tf_family.get(tf, ""), tg, prior_source])
    rows = []
    summary = []
    n_models_with_stats = 0
    detail_cols = [
        "model_slug", "model_name", "group", "tf_id", "tf_symbol", "tf_family",
        "prior_source", "n_targets", "n_targets_in_model",
        "ulm_score", "ulm_pvalue", "ulm_padj", "aucell_score",
        "tf_log2FC", "tf_padj", "tf_direction",
        "heuristic_score", "heuristic_pvalue", "heuristic_padj",
        "heuristic_aucell_proxy", "method_class", "evidence_level",
    ]
    for model in model_list:
        slug = model["slug"]
        manifest = model.get("manifest")
        if not isinstance(manifest, dict):
            warnings.append(_warn("missing_manifest", f"{slug}: modern_de.manifest.json missing"))
            continue
        modern_dir = results / "models" / slug / "modern"
        paths = _de_paths(manifest, modern_dir)
        primary_key = _DE_UNCERTAINTY_PRIMARY_KEY
        p = paths.get(primary_key)
        de, w = _read_de_full(p, primary_key) if p else ({}, ["missing DE table"])
        for msg in w:
            warnings.append(_warn("de_read", f"{slug}: {msg}"))
        if not de:
            continue
        # statistic vector: DESeq2 stat, fallback signed -log10(padj)
        stats = {}
        for gid, rec in de.items():
            val = rec.get("stat")
            if val is None:
                lfc, padj = rec.get("log2FC"), rec.get("padj")
                if lfc is not None and padj is not None and padj > 0:
                    val = (1 if lfc > 0 else -1) * (-math.log10(max(padj, 1e-300)))
            if val is not None and math.isfinite(val):
                stats[gid] = val
        if not stats:
            continue
        n_models_with_stats += 1
        vals = list(stats.values())
        mean = sum(vals) / len(vals)
        var = sum((v - mean) ** 2 for v in vals) / max(1, len(vals) - 1)
        sd = math.sqrt(var) if var > 0 else 1.0
        zmap = {g: (v - mean) / sd for g, v in stats.items()}
        # rank map for AUCell-like score (0..1)
        ranked = sorted(stats, key=lambda g: stats[g])
        n_all = max(1, len(ranked))
        rankmap = {g: i / n_all for i, g in enumerate(ranked)}
        tf_rows = []
        for tf in sorted(targets):
            tgs = [g for g in targets[tf] if g in zmap]
            if len(tgs) < min_targets:
                continue
            mean_z = sum(zmap[g] for g in tgs) / len(tgs)
            ulm = mean_z * math.sqrt(len(tgs))
            pval = 2.0 * (1.0 - _norm_cdf(abs(ulm)))
            auc = sum(rankmap[g] for g in tgs) / len(tgs)
            tf_de = de.get(tf, {})
            tf_lfc = tf_de.get("log2FC")
            tf_padj = tf_de.get("padj")
            tf_dir = "up" if (tf_lfc or 0) > 0 else ("down" if (tf_lfc or 0) < 0 else "none")
            tf_rows.append({
                "model_slug": slug, "model_name": model["name"],
                "group": model.get("group") or "",
                "tf_id": tf, "tf_symbol": tf_de.get("symbol") or tf,
                "tf_family": tf_family.get(tf, ""), "prior_source": prior_source,
                "n_targets": len(targets[tf]), "n_targets_in_model": len(tgs),
                "ulm_score": ulm, "ulm_pvalue": pval, "ulm_padj": None,
                "aucell_score": auc, "tf_log2FC": tf_lfc, "tf_padj": tf_padj,
                "tf_direction": tf_dir,
                "heuristic_score": ulm, "heuristic_pvalue": pval,
                "heuristic_padj": None, "heuristic_aucell_proxy": auc,
                "method_class": EXPLORATORY_METHOD_CLASS,
                "evidence_level": EXPLORATORY_METHOD_CLASS,
            })
        padjs = _bh_padj([r["ulm_pvalue"] for r in tf_rows])
        for r, padj in zip(tf_rows, padjs):
            r["ulm_padj"] = padj
            r["heuristic_padj"] = padj
        tf_rows.sort(key=lambda r: (
            r["ulm_padj"] if r["ulm_padj"] is not None else 1e9,
            -(abs(r["ulm_score"] or 0.0)),
        ))
        rows.extend(tf_rows)
        if tf_rows:
            top = tf_rows[0]
            summary.append({
                "model_slug": slug, "model_name": model["name"],
                "n_tfs": len(tf_rows),
                "n_tfs_padj_lt_0.05": sum(1 for r in tf_rows if r["ulm_padj"] is not None and r["ulm_padj"] < 0.05),
                "top_tf_id": top["tf_id"], "top_tf_family": top["tf_family"],
                "top_tf_ulm_score": top["ulm_score"],
                "top_tf_ulm_padj": top["ulm_padj"],
            })
    detail_path = out / "regulator_activity.tsv.gz"
    with gzip.open(detail_path, "wt", encoding="utf-8", newline="\n") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(detail_cols)
        for row in rows:
            writer.writerow([_tsv_cell(row.get(c)) for c in detail_cols])
    summary_cols = [
        "model_slug", "model_name", "n_tfs", "n_tfs_padj_lt_0.05",
        "top_tf_id", "top_tf_family", "top_tf_ulm_score", "top_tf_ulm_padj",
    ]
    sum_path = out / "regulator_activity_summary.tsv"
    _write_tsv(sum_path, summary_cols, summary)
    if not model_list:
        status, status_detail = _derive_status(
            warnings, skipped_detail="no models configured",
        )
    elif n_tfs_before_min == 0:
        status, status_detail = _derive_status(
            warnings,
            unavailable_detail="no TF-target prior available (external, PlantRegMap orthology or coexpression)",
        )
    elif not targets:
        status, status_detail = _derive_status(
            warnings,
            empty_detail=f"no TF had >= min_targets ({min_targets}) prior targets",
        )
    elif n_models_with_stats == 0:
        status, status_detail = _derive_status(
            warnings,
            unavailable_detail="no model DE statistics available for regulator activity",
        )
    else:
        status, status_detail = _derive_status(
            warnings,
            n_results=len(rows),
            empty_detail=f"no TF passed min_targets={min_targets} in any model",
        )
    caveats = [
        "Scores are heuristic proxies, not validated ULM (decoupleR) or AUCell: ulm_score = mean standardised DE statistic over targets * sqrt(n_targets) with a normal-approximation p-value and BH FDR; correlations between targets and overlapping target sets are ignored, so p-values are anti-conservative.",
        "aucell_score is a mean rank-quantile heuristic, not the AUCell algorithm; heuristic_* columns mirror ulm_*/aucell_score for clarity.",
        "Only DESeq2 statistics (shrunken log2FC/stat, or signed -log10 padj fallback) are used; limma/voom results are not integrated.",
        "PlantRegMap orthology projection (prior_source=plantregmap_orthology) copies TF-target edges from source-species orthogroups onto every organism TF/target in the same orthogroup; this coarse many-to-many projection is a candidate prior, not direct TF-target validation.",
    ]
    if prior_source == "coexpression_prior":
        caveats.append(
            "prior_source=coexpression_prior uses top co-expressed genes as a TF-target proxy (TF-module activity), not experimentally validated direct targets."
        )
    manifest = _finish_manifest(
        "regulator_activity", out,
        [detail_path.name, sum_path.name, prior_path.name],
        {
            "evidence_level": EXPLORATORY_METHOD_CLASS,
            "method_class": EXPLORATORY_METHOD_CLASS,
            "method_label": "Exploratory TF activity heuristic (mean-z/mean-rank proxy; not validated ULM/AUCell)",
            "caveats": caveats,
            "prior_source": prior_source,
            "prior_info": prior_info,
            "prior_provenance": prior_provenance,
            "n_tf_genes": len(tf_genes),
            "n_tfs_with_prior_before_min_filter": n_tfs_before_min,
            "n_tfs_with_prior": len(targets),
            "n_models": len(model_list),
            "n_rows": len(rows),
            "options": {"min_targets": min_targets, "top_targets": top_targets,
                        "min_correlation": min_corr,
                        "max_targets_per_tf": max_targets_per_tf},
            "notes": [
                "Backwards-compatible columns ulm_score, ulm_pvalue, ulm_padj, aucell_score are exploratory heuristic proxies and are mirrored in heuristic_score, heuristic_pvalue, heuristic_padj, heuristic_aucell_proxy (method_class=exploratory).",
                "Heuristic score = mean standardized gene statistic over targets * sqrt(n_targets); p-value from normal approximation; BH FDR across TFs per model. This is not a validated ULM implementation.",
                "Heuristic AUCell-like score = mean rank quantile of targets in the model statistic ranking; this is not validated AUCell.",
                "If prior_source=plantregmap_orthology, PlantRegMap TF-target edges are projected via shared OrthoFinder orthogroups onto organism genes, capped per TF by orthogroup support and size (see prior_provenance).",
                "If prior_source=coexpression_prior, TF-target links are a co-expression proxy, not experimentally validated direct targets.",
                "Overlapping target sets between TFs are allowed; activity scores are not independent.",
            ],
        },
        warnings,
        status=status,
        status_detail=status_detail,
        n_results=len(rows),
    )
    return manifest, out


# ---------------------------------------------------------------------------
# 5. contrast_meta
# ---------------------------------------------------------------------------
def generate_contrast_meta(root, results_dir, config=None, config_path=None,
                           models=None, out_dir=None):
    root = Path(root).resolve()
    results = _results_abs(root, results_dir)
    cfg = _load_cfg(config, config_path)
    opts = cfg.get("contrast_meta") if isinstance(cfg.get("contrast_meta"), dict) else {}
    padj_cut = float(opts.get("padj_threshold", 0.05))
    lfc_cut = float(opts.get("lfc_threshold", 1.0))
    out = Path(out_dir) if out_dir else results / "contrast_meta"
    if not out.is_absolute():
        out = root / out
    out = _clean_dir(out)
    model_list = resolve_models(results, cfg, models)
    warnings = []
    # group mapping
    configured_groups = opts.get("contrast_groups") or {}
    groups = OrderedDict()
    if isinstance(configured_groups, dict) and configured_groups:
        for g, slugs in configured_groups.items():
            if isinstance(slugs, str):
                slugs = [slugs]
            groups[str(g)] = [str(s) for s in (slugs or [])]
    else:
        for m in model_list:
            groups.setdefault(m.get("group") or "all", []).append(m["slug"])
    slug_to_group = {}
    for g, slugs in groups.items():
        for s in slugs:
            slug_to_group[s] = g
    model_by_slug = {m["slug"]: m for m in model_list}
    # accumulate per group/gene
    accum = defaultdict(lambda: {
        "n_models": 0, "n_finite": 0, "sum_lfc": 0.0, "sum_score": 0.0,
        "n_sig": 0, "n_up": 0, "n_down": 0, "min_padj": None,
        "best_abs_lfc": None, "symbol": None,
        "n_models_with_consensus": 0,
        "n_models_robust_consensus": 0,
        "n_models_consensus_up": 0, "n_models_consensus_down": 0,
        "n_models_direction_conflict": 0,
        "n_models_method_disagreement": 0,
        "n_models_not_significant": 0,
        "n_models_insufficient_methods": 0,
        "n_consensus_agreeing": 0, "sum_consensus_agreeing": 0.0,
        "max_consensus_agreeing": None,
    })
    group_models = defaultdict(list)
    consensus_status_by_model = {}
    consensus_summary_by_model = {}
    for slug in sorted(slug_to_group):
        g = slug_to_group[slug]
        model = model_by_slug.get(slug)
        if not model or not isinstance(model.get("manifest"), dict):
            warnings.append(_warn("missing_model", f"{slug}: not configured or manifest missing"))
            continue
        manifest = model["manifest"]
        modern_dir = results / "models" / slug / "modern"
        paths = _de_paths(manifest, modern_dir)
        primary_key = next((k for k in _DE_UNCERTAINTY_METHOD_KEYS if paths.get(k)), None)
        p = paths.get(primary_key) if primary_key else None
        if not p:
            warnings.append(_warn("missing_de", f"{slug}: no declared DE table"))
            continue
        de, w = _read_de_full(p, primary_key)
        for msg in w:
            warnings.append(_warn("de_read", f"{slug}: {msg}"))
        cons_records, cons_summary, cons_status, cons_warnings = _read_model_consensus(
            results, slug
        )
        warnings.extend(cons_warnings)
        consensus_status_by_model[slug] = cons_status
        consensus_summary_by_model[slug] = cons_summary
        if not de:
            continue
        group_models[g].append(slug)
        for gid, rec in de.items():
            lfc, padj = rec.get("log2FC"), rec.get("padj")
            a = accum[(g, gid)]
            a["n_models"] += 1
            a["symbol"] = a["symbol"] or rec.get("symbol") or gid
            if lfc is not None and padj is not None and padj > 0:
                a["n_finite"] += 1
                a["sum_lfc"] += lfc
                score = (1 if lfc > 0 else (-1 if lfc < 0 else 0)) * (-math.log10(max(padj, 1e-300)))
                a["sum_score"] += score
                if a["min_padj"] is None or padj < a["min_padj"]:
                    a["min_padj"] = padj
                if a["best_abs_lfc"] is None or abs(lfc) > a["best_abs_lfc"]:
                    a["best_abs_lfc"] = abs(lfc)
                if padj < padj_cut and abs(lfc) >= lfc_cut:
                    a["n_sig"] += 1
                    if lfc > 0:
                        a["n_up"] += 1
                    elif lfc < 0:
                        a["n_down"] += 1
            c = cons_records.get(gid) if isinstance(cons_records, dict) else None
            if c:
                a["n_models_with_consensus"] += 1
                cstatus = c.get("consensus_status") or ""
                if cstatus == "robust_consensus":
                    a["n_models_robust_consensus"] += 1
                    if c.get("consensus_direction") == "up":
                        a["n_models_consensus_up"] += 1
                    elif c.get("consensus_direction") == "down":
                        a["n_models_consensus_down"] += 1
                elif cstatus == "direction_conflict":
                    a["n_models_direction_conflict"] += 1
                elif cstatus == "method_disagreement":
                    a["n_models_method_disagreement"] += 1
                elif cstatus == "not_significant":
                    a["n_models_not_significant"] += 1
                elif cstatus == "insufficient_methods":
                    a["n_models_insufficient_methods"] += 1
                agree = c.get("n_methods_agreeing")
                if agree is not None:
                    a["n_consensus_agreeing"] += 1
                    a["sum_consensus_agreeing"] += agree
                    if (
                        a["max_consensus_agreeing"] is None
                        or agree > a["max_consensus_agreeing"]
                    ):
                        a["max_consensus_agreeing"] = agree
    rows = []
    for (g, gid), a in accum.items():
        nf = a["n_finite"]
        mean_lfc = a["sum_lfc"] / nf if nf else None
        meta_score = a["sum_score"] / nf if nf else None
        if a["n_up"] + a["n_down"] == 0:
            direction = "none"
        elif a["n_up"] > a["n_down"]:
            direction = "up"
        elif a["n_down"] > a["n_up"]:
            direction = "down"
        else:
            direction = "mixed"
        consistency = (
            max(a["n_up"], a["n_down"]) / (a["n_up"] + a["n_down"])
            if (a["n_up"] + a["n_down"]) else None
        )
        n_cons = a["n_models_with_consensus"]
        n_robust = a["n_models_robust_consensus"]
        n_cons_up = a["n_models_consensus_up"]
        n_cons_down = a["n_models_consensus_down"]
        if n_cons == 0:
            consensus_status_g = "not_available"
            consensus_direction_g = "none"
        elif (
            a["n_models_direction_conflict"] > 0
            or (n_cons_up > 0 and n_cons_down > 0)
        ):
            consensus_status_g = "direction_conflict"
            consensus_direction_g = "mixed"
        elif n_robust > 0 and n_robust == n_cons:
            consensus_status_g = "robust_consensus"
            consensus_direction_g = (
                "up" if n_cons_up >= n_cons_down else "down"
            )
        elif n_robust > 0:
            consensus_status_g = "partial_robust_consensus"
            consensus_direction_g = (
                "up" if n_cons_up > n_cons_down
                else ("down" if n_cons_down > n_cons_up else "mixed")
            )
        elif a["n_models_method_disagreement"] > 0:
            consensus_status_g = "method_disagreement"
            consensus_direction_g = "none"
        elif a["n_models_not_significant"] > 0:
            consensus_status_g = "not_significant"
            consensus_direction_g = "none"
        elif a["n_models_insufficient_methods"] > 0:
            consensus_status_g = "insufficient_methods"
            consensus_direction_g = "none"
        else:
            consensus_status_g = "mixed"
            consensus_direction_g = "none"
        mean_agreeing = (
            a["sum_consensus_agreeing"] / a["n_consensus_agreeing"]
            if a["n_consensus_agreeing"] else None
        )
        rows.append({
            "group": g, "gene_id": gid, "symbol": a["symbol"] or gid,
            "n_models": a["n_models"], "n_models_finite": nf,
            "n_models_significant": a["n_sig"], "n_up": a["n_up"],
            "n_down": a["n_down"], "direction": direction,
            "consistency": consistency, "mean_log2fc": mean_lfc,
            "meta_score": meta_score, "min_padj": a["min_padj"],
            "max_abs_log2fc": a["best_abs_lfc"],
            "consensus_status": consensus_status_g,
            "consensus_direction": consensus_direction_g,
            "n_models_with_consensus": n_cons,
            "n_models_robust_consensus": n_robust,
            "n_models_consensus_up": n_cons_up,
            "n_models_consensus_down": n_cons_down,
            "n_models_direction_conflict": a["n_models_direction_conflict"],
            "n_models_method_disagreement": a["n_models_method_disagreement"],
            "n_models_not_significant": a["n_models_not_significant"],
            "n_models_insufficient_methods": a["n_models_insufficient_methods"],
            "mean_methods_agreeing": mean_agreeing,
            "max_methods_agreeing": a["max_consensus_agreeing"],
            "rank": None,
        })
    # ranks per group
    by_group = defaultdict(list)
    for r in rows:
        by_group[r["group"]].append(r)
    for g, grs in by_group.items():
        grs.sort(key=lambda r: (
            -r["n_models_significant"],
            -(abs(r["meta_score"]) if r["meta_score"] is not None else 0.0),
            r["gene_id"],
        ))
        for i, r in enumerate(grs, start=1):
            r["rank"] = i
    rows.sort(key=lambda r: (r["group"], r["rank"]))
    cols = [
        "group", "rank", "gene_id", "symbol", "n_models", "n_models_finite",
        "n_models_significant", "n_up", "n_down", "direction",
        "consistency", "mean_log2fc", "meta_score", "min_padj",
        "max_abs_log2fc",
        "consensus_status", "consensus_direction",
        "n_models_with_consensus", "n_models_robust_consensus",
        "n_models_consensus_up", "n_models_consensus_down",
        "n_models_direction_conflict", "n_models_method_disagreement",
        "n_models_not_significant", "n_models_insufficient_methods",
        "mean_methods_agreeing", "max_methods_agreeing",
    ]
    genes_path = out / "contrast_meta_genes.tsv"
    _write_tsv(genes_path, cols, rows)
    summary_rows = []
    for g, slugs in groups.items():
        present = group_models.get(g, [])
        group_rows = by_group.get(g, [])
        summary_rows.append({
            "group": g,
            "n_configured_models": len(slugs),
            "n_models_with_de": len(present),
            "models": ";".join(present),
            "n_genes": len(group_rows),
            "n_genes_significant_any": sum(1 for r in group_rows if r["n_models_significant"] > 0),
            "n_models_with_consensus": len([
                s for s in present
                if consensus_summary_by_model.get(s) is not None
                and consensus_status_by_model.get(s) == "ok"
            ]),
            "consensus_model_statuses": ";".join(
                f"{s}:{consensus_status_by_model.get(s) or 'not_available'}"
                for s in present
            ),
            "n_genes_robust_consensus": sum(
                1 for r in group_rows if r["consensus_status"] == "robust_consensus"
            ),
            "n_genes_direction_conflict": sum(
                1 for r in group_rows if r["consensus_status"] == "direction_conflict"
            ),
            "n_genes_method_disagreement": sum(
                1 for r in group_rows
                if r["consensus_status"] in ("method_disagreement", "partial_robust_consensus")
            ),
        })
    sum_path = out / "contrast_meta_summary.tsv"
    _write_tsv(
        sum_path,
        [
            "group", "n_configured_models", "n_models_with_de", "models",
            "n_genes", "n_genes_significant_any",
            "n_models_with_consensus", "consensus_model_statuses",
            "n_genes_robust_consensus", "n_genes_direction_conflict",
            "n_genes_method_disagreement",
        ],
        summary_rows,
    )
    n_models_with_de = sum(len(v) for v in group_models.values())
    if not groups and not model_list:
        status, status_detail = _derive_status(
            warnings, skipped_detail="no contrast groups or models configured",
        )
    elif n_models_with_de == 0:
        status, status_detail = _derive_status(
            warnings,
            unavailable_detail="no model DE table available for configured contrast groups",
        )
    else:
        status, status_detail = _derive_status(
            warnings,
            n_results=len(rows),
            empty_detail="no genes with finite DE statistics",
        )
    manifest = _finish_manifest(
        "contrast_meta", out, [genes_path.name, sum_path.name],
        {
            "options": {"padj_threshold": padj_cut, "lfc_threshold": lfc_cut,
                        "contrast_groups": {g: s for g, s in groups.items()}},
            "n_groups": len(groups),
            "n_rows": len(rows),
            "consensus_by_model": {
                slug: {
                    "status": consensus_status_by_model.get(slug),
                    "summary": consensus_summary_by_model.get(slug),
                }
                for slug in sorted(consensus_status_by_model)
            },
            "notes": [
                "Contrast groups combine related models; samples are reused across models, so meta_score/rank are consistency summaries, not independent meta-analysis p-values.",
                "meta_score = mean over models of sign(log2FC) * -log10(padj).",
                "consensus_* columns aggregate manifest-declared de_comparison/de_consensus.tsv evidence per model/gene: robust_consensus, direction_conflict, method_disagreement, not_significant, insufficient_methods; missing/legacy consensus is reported as not_available. Consensus across methods on the same samples measures estimator sensitivity, not independent validation.",
                "primary-method meta_score/rank behavior is unchanged; consensus columns are additive evidence.",
            ],
        },
        warnings,
        status=status,
        status_detail=status_detail,
        n_results=len(rows),
    )
    return manifest, out


# ---------------------------------------------------------------------------
# 6. external_validation
# ---------------------------------------------------------------------------
def generate_external_validation(root, results_dir, config=None, config_path=None,
                                 models=None, out_dir=None):
    root = Path(root).resolve()
    results = _results_abs(root, results_dir)
    cfg = _load_cfg(config, config_path)
    opts = cfg.get("external_validation") if isinstance(cfg.get("external_validation"), dict) else {}
    out = Path(out_dir) if out_dir else results / "external_validation"
    if not out.is_absolute():
        out = root / out
    out = _clean_dir(out)
    warnings = []
    # gene -> family from gene_families output
    fam_manifest_path = results / "gene_families" / "gene_families.manifest.json"
    gene_family = {}
    if fam_manifest_path.is_file():
        try:
            gf = _read_json(fam_manifest_path)
            rel = _find_declared(gf, ["gene_families.tsv"])
            if rel:
                p = fam_manifest_path.parent / rel
                if p.is_file():
                    with open(p, "r", encoding="utf-8-sig", newline="") as fh:
                        for row in csv.DictReader(fh, delimiter="\t"):
                            gid = _clean_str(row.get("gene_id"))
                            fid = _clean_str(row.get("family_id"))
                            src = _clean_str(row.get("family_source"))
                            if gid and fid and src != "diamond_self_clusters":
                                gene_family[gid] = fid
        except Exception as exc:
            warnings.append(_warn("gene_families_read", str(exc)))
    # shared DB members
    db_path = opts.get("shared_db")
    if not isinstance(db_path, str) or not db_path.strip():
        gf_cfg = cfg.get("gene_families") if isinstance(cfg.get("gene_families"), dict) else {}
        shared = gf_cfg.get("shared_db")
        if isinstance(shared, dict):
            db_path = shared.get("path")
        elif isinstance(shared, str):
            db_path = shared
    reference_species = opts.get("reference_species") or ["medicago", "arabidopsis", "linum", "amaranthus"]
    members_by_family = defaultdict(list)
    db_members_loaded = False
    if isinstance(db_path, str) and db_path.strip():
        dp = Path(db_path)
        if not dp.is_absolute():
            dp = root / dp
        members_file = dp / "members.tsv"
        if members_file.is_file():
            try:
                with open(members_file, "r", encoding="utf-8-sig", newline="") as fh:
                    for row in csv.DictReader(fh, delimiter="\t"):
                        fam = _clean_str(row.get("family_id"))
                        pk = _clean_str(row.get("profile_key"))
                        if fam and pk in reference_species:
                            members_by_family[fam].append({
                                "family_id": fam,
                                "reference_species": pk,
                                "reference_code": _clean_str(row.get("code")) or "",
                                "reference_gene_id": _clean_str(row.get("gene_id")) or "",
                                "reference_protein_id": _clean_str(row.get("protein_id")) or "",
                            })
                db_members_loaded = True
            except Exception as exc:
                warnings.append(_warn("shared_db_read", str(exc)))
        else:
            warnings.append(_warn("shared_db_members_missing", f"members.tsv not found in {dp}"))
    else:
        warnings.append(_warn("shared_db_not_configured", "gene_families.shared_db path not configured"))
    ortholog_rows = []
    for gid, fam in sorted(gene_family.items()):
        for m in members_by_family.get(fam, []):
            ortholog_rows.append({
                "gene_id": gid,
                "family_id": fam,
                "reference_species": m["reference_species"],
                "reference_code": m["reference_code"],
                "reference_gene_id": m["reference_gene_id"],
                "reference_protein_id": m["reference_protein_id"],
            })
    orth_cols = [
        "gene_id", "family_id", "reference_species", "reference_code",
        "reference_gene_id", "reference_protein_id",
    ]
    orth_path = out / "external_validation_orthologs.tsv.gz"
    with gzip.open(orth_path, "wt", encoding="utf-8", newline="\n") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(orth_cols)
        for row in ortholog_rows:
            writer.writerow([_tsv_cell(row.get(c)) for c in orth_cols])
    # optional replication tables
    rep_cfg = opts.get("replication_tables") or {}
    rep_rows = []
    if isinstance(rep_cfg, dict):
        for name, path in rep_cfg.items():
            pp = Path(path)
            if not pp.is_absolute():
                pp = root / pp
            if not pp.is_file():
                warnings.append(_warn("replication_missing", f"{name}: {pp} not found"))
                continue
            try:
                with open(pp, "r", encoding="utf-8-sig", newline="") as fh:
                    reader = csv.DictReader(fh, delimiter="\t")
                    header = reader.fieldnames or []
                    eff_col = next((c for c in ("log2FC", "log2FoldChange", "logFC") if c in header), None)
                    padj_col = next((c for c in ("padj", "p.adjust", "FDR") if c in header), None)
                    if "gene_id" not in header or not eff_col:
                        warnings.append(_warn("replication_format", f"{name}: need gene_id and log2FC/logFC"))
                        continue
                    for row in reader:
                        gid = _clean_str(row.get("gene_id"))
                        lfc = _parse_float(row.get(eff_col))
                        padj = _parse_float(row.get(padj_col)) if padj_col else None
                        if gid and lfc is not None:
                            rep_rows.append({
                                "source": name, "gene_id": gid,
                                "external_log2FC": lfc, "external_padj": padj,
                            })
            except Exception as exc:
                warnings.append(_warn("replication_read", f"{name}: {exc}"))
    rep_path = out / "external_validation_replication.tsv"
    _write_tsv(rep_path, ["source", "gene_id", "external_log2FC", "external_padj"], rep_rows)
    summary_rows = [
        {"metric": "genes_with_family", "value": len(gene_family)},
        {"metric": "ortholog_rows", "value": len(ortholog_rows)},
        {"metric": "families_with_reference_members", "value": len(members_by_family)},
        {"metric": "replication_rows", "value": len(rep_rows)},
    ]
    sum_path = out / "external_validation_summary.tsv"
    _write_tsv(sum_path, ["metric", "value"], summary_rows)
    total_rows = len(ortholog_rows) + len(rep_rows)
    if total_rows > 0:
        status, status_detail = _derive_status(warnings, n_results=total_rows)
    else:
        unavailable_detail = None
        if not gene_family and not rep_cfg:
            unavailable_detail = "gene_families.tsv missing and no replication_tables configured"
        elif not db_members_loaded and not rep_cfg:
            unavailable_detail = (
                "shared_db not configured or members.tsv missing; no replication_tables configured"
            )
        elif not db_members_loaded and not rep_rows:
            unavailable_detail = (
                "shared_db members unavailable and configured replication tables produced no rows"
            )
        elif not gene_family:
            unavailable_detail = "gene_families.tsv missing and replication produced no rows"
        status, status_detail = _derive_status(
            warnings,
            unavailable_detail=unavailable_detail,
            n_results=0,
            empty_detail="no ortholog or replication rows produced",
        )
    manifest = _finish_manifest(
        "external_validation", out,
        [orth_path.name, rep_path.name, sum_path.name],
        {
            "n_genes_with_family": len(gene_family),
            "n_ortholog_rows": len(ortholog_rows),
            "n_replication_rows": len(rep_rows),
            "reference_species": reference_species,
            "shared_db": display_path(db_path, root) if isinstance(db_path, str) else None,
            "notes": [
                "Orthologs are reference members of the same shared OrthoFinder family; orthology is homology context, not functional proof.",
                "Replication concordance requires user-provided external DE tables; none are inferred automatically.",
            ],
        },
        warnings,
        status=status,
        status_detail=status_detail,
        n_results=total_rows,
    )
    return manifest, out


# ---------------------------------------------------------------------------
# 7. reporting_checklist
# ---------------------------------------------------------------------------
def generate_reporting_checklist(root, results_dir, config=None, config_path=None,
                                 models=None, out_dir=None):
    root = Path(root).resolve()
    results = _results_abs(root, results_dir)
    cfg = _load_cfg(config, config_path)
    out = Path(out_dir) if out_dir else results / "reporting_checklist"
    if not out.is_absolute():
        out = root / out
    out = _clean_dir(out)
    rows = []

    def add(item, status, value, evidence, note=""):
        rows.append({"item": item, "status": status, "value": value,
                     "evidence": evidence, "note": note})

    model_list = resolve_models(results, cfg, models)
    add("organism", "ok" if cfg.get("organism") or cfg.get("species") else "warning",
        str(cfg.get("organism") or cfg.get("species") or ""), "config")
    # samples count
    samples_n = 0
    sp = cfg.get("samples")
    if isinstance(sp, str):
        p = Path(sp)
        if not p.is_absolute():
            p = root / p
        if p.is_file():
            with open(p, "r", encoding="utf-8-sig", newline="") as fh:
                reader = csv.reader(fh, delimiter="\t")
                next(reader, [])
                samples_n = sum(1 for row in reader if row and row[0].strip())
            add("samples_table", "ok" if samples_n else "warning", f"{samples_n} rows",
                display_path(p, root), "first column sample names")
        else:
            add("samples_table", "missing", "not found", str(p))
    else:
        add("samples_table", "missing", "not configured", "config.samples")
    add("models", "ok" if model_list else "missing", f"{len(model_list)} models", "config.models")
    # DE methods declared
    method_counts = Counter()
    for m in model_list:
        man = m.get("manifest")
        if not isinstance(man, dict):
            continue
        modern_dir = results / "models" / m["slug"] / "modern"
        for mk in _de_paths(man, modern_dir):
            method_counts[mk] += 1
    add("de_methods", "ok" if method_counts else "missing",
        "; ".join(f"{k}={v}" for k, v in sorted(method_counts.items())),
        "modern_de.manifest.json")
    add("multiple_testing", "ok", "BH FDR (padj) in DE tables; fgsea/ORA adjusted p-values",
        "modern_de manifests", "verify thresholds in methods")
    shrink_label = _get_de_method(_SHRUNKEN_METHOD_KEY)["label"]
    add("effect_shrinkage", "ok" if method_counts.get(_SHRUNKEN_METHOD_KEY) else "warning",
        shrink_label if method_counts.get(_SHRUNKEN_METHOD_KEY) else "not declared",
        "modern_de.manifest.json")
    # optional advanced steps: reflect manifest status/status_detail and
    # exploratory labels instead of treating manifest presence as "ok".
    checklist_status_for = {
        "ok": "ok",
        "partial": "warning",
        "empty": "warning",
        "unavailable": "warning",
        "error": "error",
        "skipped": "skipped",
    }
    for sid in STEP_NAMES:
        if sid == "reporting_checklist":
            continue
        st = results / sid / f"{sid}.manifest.json"
        enabled = bool((cfg.get("steps") or {}).get(sid))
        if st.is_file():
            try:
                step_manifest = _read_json(st)
            except Exception as exc:
                add(f"step:{sid}", "warning", "manifest unreadable",
                    display_path(st, root), str(exc))
                continue
            if not isinstance(step_manifest, dict):
                add(f"step:{sid}", "warning", "manifest is not a JSON object",
                    display_path(st, root))
                continue
            mstatus = _clean_str(step_manifest.get("status")) or "missing"
            mdetail = _clean_str(step_manifest.get("status_detail"))
            checklist_status = checklist_status_for.get(mstatus, "warning")
            note_parts = []
            if mdetail:
                note_parts.append(f"status_detail={mdetail}")
            evidence_level = _clean_str(step_manifest.get("evidence_level"))
            method_class = _clean_str(step_manifest.get("method_class"))
            method_label = _clean_str(step_manifest.get("method_label"))
            if evidence_level:
                note_parts.append(f"evidence_level={evidence_level}")
            if method_class:
                note_parts.append(f"method_class={method_class}")
            if method_label:
                note_parts.append(method_label)
            if not enabled:
                note_parts.append("manifest present but step not enabled in config.steps")
            add(f"step:{sid}", checklist_status, f"manifest status={mstatus}",
                display_path(st, root), "; ".join(note_parts))
        elif enabled:
            add(f"step:{sid}", "warning", "enabled but manifest missing", display_path(st, root))
        else:
            add(f"step:{sid}", "not_configured", "not enabled", "config.steps")
    # provenance
    rm = results / "run_manifest.json"
    if rm.is_file():
        try:
            m = _read_json(rm)
            add("run_manifest", "ok", f"run_id={m.get('run_id')}; status={m.get('status')}",
                display_path(rm, root), f"git_sha={m.get('git',{}).get('sha')}")
        except Exception as exc:
            add("run_manifest", "warning", f"unreadable: {exc}", display_path(rm, root))
    else:
        add("run_manifest", "not_configured", "missing", display_path(rm, root))
    # data/code availability
    add("data_availability", "manual", "document raw data accession/repository", "publication methods",
        "RTrans cannot infer external repository accessions from local config")
    add("code_availability", "manual", "RTrans git SHA + analysis_plan.json + manifests", "run_manifest.json",
        "include commit and environment lock in publication")
    add("limitations", "manual",
        "same samples reused across DE/enrichment methods; plant_annotation TF/CAZy classes, regulator_activity heuristic TF scores and isoform_dtu limma transcript/usage are exploratory candidates, not validated annotations/ULM/AUCell/DTU",
        "methods_and_limitations.md")
    cols = ["item", "status", "value", "evidence", "note"]
    out_path = out / "reporting_checklist.tsv"
    _write_tsv(out_path, cols, rows)
    status = "ok" if rows else "empty"
    manifest = _finish_manifest(
        "reporting_checklist", out, [out_path.name],
        {
            "n_items": len(rows),
            "n_ok": sum(1 for r in rows if r["status"] == "ok"),
            "n_warning": sum(1 for r in rows if r["status"] == "warning"),
            "n_manual": sum(1 for r in rows if r["status"] == "manual"),
            "n_error": sum(1 for r in rows if r["status"] == "error"),
            "n_skipped": sum(1 for r in rows if r["status"] == "skipped"),
            "manifest_status_mapping": checklist_status_for,
            "notes": [
                "Step checklist status is derived from each advanced-step manifest status (ok->ok; partial/empty/unavailable->warning; error->error; skipped->skipped); disabled steps without manifests are not_configured.",
            ],
        },
        [],
        status=status,
        status_detail="ok" if rows else "0 checklist items",
        n_results=len(rows),
    )
    return manifest, out


# ---------------------------------------------------------------------------
# R-step dispatch
# ---------------------------------------------------------------------------
R_STEP_SCRIPTS = {
    "pathway_activity_de": "step_pathway_activity_de.R",
    "robustness": "step_robustness.R",
    "isoform_dtu": "step_isoform_dtu.R",
}


def run_r_step(step, root, results_dir, out_dir, config, config_path=None, models=None):
    root = Path(root).resolve()
    script = root / "workflow" / "scripts" / R_STEP_SCRIPTS[step]
    if not script.is_file():
        raise FileNotFoundError(f"R script not found: {script}")
    rscript = os.environ.get("RSCRIPT") or shutil.which("Rscript")
    if not rscript:
        raise RuntimeError("Rscript executable not found in PATH")
    cfg = _load_cfg(config, config_path)
    import yaml
    tmp_cfg = None
    try:
        with tempfile.NamedTemporaryFile(
            "w", suffix=".yaml", delete=False, encoding="utf-8", newline="\n"
        ) as fh:
            yaml.safe_dump(cfg, fh, sort_keys=False, allow_unicode=True)
            tmp_cfg = fh.name
        cmd = [
            rscript, str(script),
            "--root", str(root),
            "--results-dir", str(results_dir),
            "--config", tmp_cfg,
            "--out-dir", str(out_dir),
        ]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.stdout:
            print(r.stdout.rstrip())
        if r.stderr:
            print(r.stderr.rstrip(), file=sys.stderr)
        if r.returncode != 0:
            raise RuntimeError(
                f"R step {step} failed with exit code {r.returncode}: {r.stderr[-1000:]}"
            )
        manifest_path = Path(out_dir) / f"{step}.manifest.json"
        if not manifest_path.is_file():
            raise RuntimeError(f"R step {step} did not write manifest: {manifest_path}")
        return json.loads(manifest_path.read_text(encoding="utf-8")), Path(out_dir)
    finally:
        if tmp_cfg and os.path.exists(tmp_cfg):
            try:
                os.unlink(tmp_cfg)
            except OSError:
                pass


# ---------------------------------------------------------------------------
# CLI dispatch
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description="Run an advanced RTrans interpretation step.")
    ap.add_argument("--step", required=True, choices=STEP_NAMES)
    ap.add_argument("--root", required=True)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--config", default=None)
    ap.add_argument("--config-b64", default=None)
    ap.add_argument("--models-b64", default=None)
    args = ap.parse_args(argv)
    import base64
    cfg = None
    if args.config_b64:
        cfg = json.loads(base64.b64decode(args.config_b64).decode("utf-8"))
    elif args.config:
        from gene_panels import load_config_yaml
        cfg = load_config_yaml(args.config)
    models = None
    if args.models_b64:
        models = json.loads(base64.b64decode(args.models_b64).decode("utf-8"))
    funcs = {
        "de_uncertainty": generate_de_uncertainty,
        "enrichment_modules": generate_enrichment_modules,
        "plant_annotation": generate_plant_annotation,
        "regulator_activity": generate_regulator_activity,
        "contrast_meta": generate_contrast_meta,
        "external_validation": generate_external_validation,
        "reporting_checklist": generate_reporting_checklist,
    }
    fn = funcs.get(args.step)
    if fn is None:
        if args.step not in R_STEP_SCRIPTS:
            print(f"error: unknown advanced step: {args.step}", file=sys.stderr)
            return 2
        try:
            manifest, out_dir = run_r_step(
                args.step,
                root=args.root,
                results_dir=args.results_dir,
                out_dir=args.out_dir or str(Path(args.results_dir) / args.step),
                config=cfg,
                config_path=args.config,
                models=models,
            )
        except Exception as exc:
            root_p = Path(args.root).resolve()
            results_p = _results_abs(root_p, args.results_dir)
            out_path = Path(args.out_dir) if args.out_dir else results_p / args.step
            if not out_path.is_absolute():
                out_path = root_p / out_path
            manifest_path = out_path / f"{args.step}.manifest.json"
            existing = None
            if manifest_path.is_file():
                try:
                    existing = _read_json(manifest_path)
                except Exception:
                    existing = None
            if not (isinstance(existing, dict) and existing.get("status") == "error"):
                try:
                    _write_error_manifest(args.step, out_path, exc)
                except Exception:
                    pass
            raise
    else:
        try:
            manifest, out_dir = fn(
                root=args.root,
                results_dir=args.results_dir,
                config=cfg,
                config_path=args.config,
                models=models,
                out_dir=args.out_dir,
            )
        except Exception as exc:
            root_p = Path(args.root).resolve()
            results_p = _results_abs(root_p, args.results_dir)
            out_path = Path(args.out_dir) if args.out_dir else results_p / args.step
            if not out_path.is_absolute():
                out_path = root_p / out_path
            try:
                _write_error_manifest(args.step, out_path, exc)
            except Exception:
                pass
            raise
    print(json.dumps({
        "step": manifest.get("step"),
        "status": manifest.get("status"),
        "manifest": str(Path(out_dir) / f"{manifest['step']}.manifest.json"),
        "files": manifest.get("files"),
        "warnings": len(manifest.get("warnings") or []),
    }, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
