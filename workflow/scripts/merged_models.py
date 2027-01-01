#!/usr/bin/env python3
"""Conservative merged-model consensus result tables (issue #82).

Builds user-declared consensus tables across compatible DE models while
preserving every member's estimate.  This is an *opt-in* step configured with
``merged_models:`` entries:

    merged_models:
      - id: drought_consensus
        merging_method: min
        members:
          - model: drought_all_adj
            method: deseq2_apeglm
          - model: drought_atlant_paired
            method: deseq2_apeglm

Only ``merging_method: min`` is supported.  Compatibility guards are applied
before any merge: member models must exist, member methods must be registry
inferential methods with manifest-declared readable tables, gene identifier
spaces must match, and effect/contrast orientation must be verified and
comparable.  Opposite or ambiguous contrasts are refused explicitly (no
merged table is written for that group).

Merge rule (deterministic, documented in docs/merged_models.md):
  * genes are intersected across member tables (duplicates/invalid rows
    dropped and recorded);
  * any member missing/non-finite logFC/pvalue/padj -> selected values NA
    (never coerced to 0/1);
  * any member logFC == 0 -> selected_logFC=0, selected_pvalue=1,
    selected_padj=1;
  * opposite member logFC signs -> selected_logFC=0, selected_pvalue=1,
    selected_padj=1;
  * same non-zero sign -> selected_logFC = signed minimum |logFC|,
    selected_pvalue = maximum pvalue, selected_padj = maximum padj.
  * ties are resolved deterministically by configured member order and the
    selected member keys are recorded.

Interpretation caveat: this is a conservative exploratory consensus across
models/specifications, NOT independent replication and NOT a formal p-value
combination or meta-analysis.
"""
from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import math
import re
import shutil
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from de_method_registry import (  # noqa: E402
    get_method,
    maybe_get_method,
    method_by_file,
)
from gene_panels import (  # noqa: E402
    _clean_str,
    _find_declared,
    _parse_float,
    _write_tsv,
    load_config_yaml,
)
from rtrans_core.io import atomic_write_json  # noqa: E402

SCHEMA_VERSION = 1
STEP_NAME = "merged_models"
MANIFEST_FILENAME = "merged_models.manifest.json"
SUMMARY_FILENAME = "merged_models_summary.tsv"
PER_GROUP_MANIFEST_FILENAME = "merged_de.manifest.json"
PER_GROUP_TABLE_FILENAME = "merged_de.tsv"
SUPPORTED_MERGING_METHODS = ("min",)
MANIFEST_STATUSES = ("ok", "partial", "empty", "unavailable", "error", "skipped")
GROUP_STATUSES = ("ok", "empty", "incompatible", "unavailable", "error")

INTERPRETATION_CAVEAT = (
    "Conservative exploratory consensus across compatible model specifications: "
    "not independent replication and not a formal p-value combination/meta-analysis. "
    "Members reuse overlapping samples/designs and their p-values/FDRs are combined "
    "only by the conservative sign/min-|logFC|/max-p rule documented here."
)

MERGE_RULES = {
    "merging_method": "min",
    "supported_merging_methods": list(SUPPORTED_MERGING_METHODS),
    "gene_universe": (
        "intersection of usable gene_id values across all members after dropping "
        "duplicate-gene rows and invalid rows (both recorded in the manifest)"
    ),
    "member_columns": (
        "per member <member>: logFC_<member> (registry effect column), "
        "pvalue_<member>, padj_<member>; member metadata recorded in the manifest"
    ),
    "same_sign": (
        "all member logFC values finite and same non-zero sign: selected_logFC is "
        "the signed smallest |logFC|; selected_pvalue is the largest member pvalue; "
        "selected_padj is the largest member padj (most conservative evidence)"
    ),
    "sign_disagreement": (
        "member logFC values have opposite signs: selected_logFC = 0, "
        "selected_pvalue = 1, selected_padj = 1; merge_status=sign_disagreement"
    ),
    "zero_lfc": (
        "any member logFC == 0: selected_logFC = 0, selected_pvalue = 1, "
        "selected_padj = 1; merge_status=zero_lfc"
    ),
    "missing_value": (
        "any member logFC/pvalue/padj is missing or non-finite: selected_logFC, "
        "selected_pvalue and selected_padj are explicit NA; nothing is coerced "
        "to 0/1; merge_status=missing_value"
    ),
    "ties": (
        "selected_logFC/pvalue/padj values are deterministic; exact ties are "
        "recorded using the first member in configured order "
        "(selected_logFC_member/selected_pvalue_member/selected_padj_member)"
    ),
    "effect_column_policy": (
        "member effect column is the registry effect_column/effect_columns; pvalue "
        "from the registry pvalue_column; padj from registry padj_columns"
    ),
    "interpretation": INTERPRETATION_CAVEAT,
}

MERGE_STATUS_SAME_SIGN = "same_sign"
MERGE_STATUS_SIGN_DISAGREEMENT = "sign_disagreement"
MERGE_STATUS_ZERO = "zero_lfc"
MERGE_STATUS_MISSING = "missing_value"


def _now_iso():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _warn(code, message, severity="warning", details=None):
    entry = {"code": str(code), "severity": severity, "message": str(message)}
    if details:
        entry["details"] = details
    return entry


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


def _sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _hash_ids(ids, algorithm="sha256"):
    unique = sorted({str(x) for x in ids if str(x).strip()})
    text = "\n".join(unique).encode("utf-8")
    if algorithm == "md5":
        return hashlib.md5(text).hexdigest()
    return hashlib.sha256(text).hexdigest()


def _canonical_json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def _sha256_json(value):
    return _sha256_bytes(_canonical_json(value).encode("utf-8"))


# ---------------------------------------------------------------------------
# Configuration normalization and static validation
# ---------------------------------------------------------------------------
def _configured_models(models):
    index = {}
    ordered = []
    if not isinstance(models, list):
        return ordered, index
    for item in models:
        if not isinstance(item, dict):
            continue
        slug = _clean_str(item.get("slug"))
        name = _clean_str(item.get("name"))
        if not slug:
            continue
        entry = {"slug": slug, "name": name or slug}
        ordered.append(entry)
        index.setdefault(slug, entry)
        if name:
            index.setdefault(name, entry)
    return ordered, index


def normalize_merged_models_config(raw, models=None, *, strict_models=False):
    """Validate and normalize ``merged_models`` entries.

    Returns ``(groups, errors)``.  Pure/static: checks ids, merging method,
    member model references (when a model list is available or
    ``strict_models=True``), method registry membership/inferential status and
    duplicate entries.  Runtime manifest compatibility is checked separately.
    """
    errors = []
    groups = []
    if raw is None:
        return groups, errors
    if not isinstance(raw, list):
        return groups, ["`merged_models` must be a list of group entries"]
    if not raw:
        errors.append("`merged_models` must contain at least one group entry")
    _ordered_models, model_index = _configured_models(models)
    seen_ids = set()
    for idx, item in enumerate(raw):
        prefix = f"merged_models[{idx}]"
        if not isinstance(item, dict):
            errors.append(f"{prefix} must be a mapping with id/members")
            continue
        allowed = {"id", "merging_method", "members", "description"}
        unknown = sorted(set(item) - allowed)
        if unknown:
            errors.append(f"unknown `merged_models` entry key(s) at {prefix}: {', '.join(unknown)}")
        group_id = item.get("id")
        if not isinstance(group_id, str) or not group_id.strip():
            errors.append(f"{prefix}.id is required and must be a non-empty string")
            group_id = ""
        else:
            group_id = group_id.strip()
            if not re.match(r"^[a-z0-9_]+$", group_id):
                errors.append(
                    f"{prefix}.id must match ^[a-z0-9_]+$ (lowercase letters, digits, underscore); "
                    f"got {group_id!r}"
                )
            if group_id in seen_ids:
                errors.append(f"duplicate merged_models id: {group_id!r}")
            seen_ids.add(group_id)
        merging_method = item.get("merging_method", "min")
        if merging_method is None:
            merging_method = "min"
        if not isinstance(merging_method, str):
            errors.append(f"{prefix}.merging_method must be a string ('min')")
            merging_method = "min"
        else:
            merging_method = merging_method.strip().lower()
            if merging_method not in SUPPORTED_MERGING_METHODS:
                errors.append(
                    f"{prefix}.merging_method={merging_method!r} is not supported; "
                    f"supported methods: {', '.join(SUPPORTED_MERGING_METHODS)}"
                )
        description = item.get("description")
        if description is not None and not isinstance(description, str):
            errors.append(f"{prefix}.description must be a string or null")
        raw_members = item.get("members")
        members = []
        if not isinstance(raw_members, list) or not raw_members:
            errors.append(f"{prefix}.members must be a non-empty list of {{model, method}} entries")
            raw_members = []
        seen_pairs = set()
        for j, member in enumerate(raw_members):
            mprefix = f"{prefix}.members[{j}]"
            if not isinstance(member, dict):
                errors.append(f"{mprefix} must be a mapping with model and method")
                continue
            unknown_m = sorted(set(member) - {"model", "method"})
            if unknown_m:
                errors.append(f"unknown member key(s) at {mprefix}: {', '.join(unknown_m)}")
            model_ref = member.get("model")
            if not isinstance(model_ref, str) or not model_ref.strip():
                errors.append(f"{mprefix}.model is required and must be a non-empty string")
                continue
            model_ref = model_ref.strip()
            method_key = member.get("method")
            if not isinstance(method_key, str) or not method_key.strip():
                errors.append(f"{mprefix}.method is required and must be a non-empty string")
                continue
            method_key = method_key.strip()
            resolved_slug = None
            resolved_name = None
            if model_index:
                hit = model_index.get(model_ref)
                if hit is None:
                    known = ", ".join(sorted({m["slug"] for m in _ordered_models}))
                    errors.append(
                        f"{mprefix}.model {model_ref!r} is not a configured model "
                        f"(known: {known})"
                    )
                    resolved_slug = model_ref
                    resolved_name = model_ref
                else:
                    resolved_slug = hit["slug"]
                    resolved_name = hit["name"]
            elif strict_models:
                errors.append(
                    f"{mprefix}.model {model_ref!r} cannot be validated: configuration "
                    "declares no models"
                )
                resolved_slug = model_ref
                resolved_name = model_ref
            else:
                resolved_slug = model_ref
                resolved_name = model_ref
            spec = maybe_get_method(method_key)
            if spec is None:
                errors.append(
                    f"{mprefix}.method {method_key!r} is not a registered DE method "
                    "(see workflow/scripts/de_method_registry.json)"
                )
                continue
            if spec.get("descriptive") or not spec.get("inferential"):
                errors.append(
                    f"{mprefix}.method {method_key!r} is descriptive/non-inferential "
                    f"({spec.get('label')}); descriptive two-sample models/methods cannot "
                    "be merged"
                )
                continue
            if not spec.get("implemented"):
                errors.append(f"{mprefix}.method {method_key!r} is not implemented in this workflow")
                continue
            effect_units = str(spec.get("effect_units") or "").strip()
            if effect_units and effect_units.lower() != "log2fc":
                errors.append(
                    f"{mprefix}.method {method_key!r} has unsupported effect units "
                    f"{effect_units!r}; merged models require comparable log2FC effects"
                )
                continue
            pair = (resolved_slug, method_key)
            if pair in seen_pairs:
                errors.append(
                    f"duplicate merged_models member at {mprefix}: model={resolved_slug!r}, "
                    f"method={method_key!r}"
                )
            seen_pairs.add(pair)
            members.append(
                {
                    "model_ref": model_ref,
                    "model_slug": resolved_slug,
                    "model_name": resolved_name,
                    "method": method_key,
                    "method_spec": spec,
                }
            )
        if members:
            model_counts = Counter(m["model_slug"] for m in members)
            for member in members:
                if model_counts[member["model_slug"]] == 1:
                    member["member_key"] = member["model_slug"]
                else:
                    member["member_key"] = f"{member['model_slug']}__{member['method']}"
        groups.append(
            {
                "id": group_id,
                "merging_method": merging_method,
                "description": description or "",
                "members": members,
            }
        )
    return groups, errors


def validate_merged_models_config(config):
    """Return a list of validation errors for a full config mapping."""
    if not isinstance(config, dict):
        return ["configuration must be a mapping"]
    raw = config.get("merged_models")
    if raw is None:
        return []
    _groups, errors = normalize_merged_models_config(
        raw, config.get("models"), strict_models=True
    )
    return errors


# ---------------------------------------------------------------------------
# Manifest / table readers and compatibility checks
# ---------------------------------------------------------------------------
def _manifest_scalar(manifest, key):
    if not isinstance(manifest, dict):
        return None
    return _scalar(manifest.get(key))


def _scalar(value):
    if value is None:
        return None
    if isinstance(value, dict):
        for v in value.values():
            out = _scalar(v)
            if out is not None:
                return out
        return None
    if isinstance(value, (list, tuple)):
        for item in value:
            if isinstance(item, (list, tuple, dict)):
                out = _scalar(item)
            else:
                out = _clean_str(item)
            if out is not None:
                return out
        return None
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return _clean_str(value)


def _manifest_str_list(manifest, key):
    if not isinstance(manifest, dict):
        return []
    raw = manifest.get(key)
    if raw is None:
        return []
    if isinstance(raw, str):
        vals = [raw]
    elif isinstance(raw, (list, tuple)):
        vals = list(raw)
    elif isinstance(raw, dict):
        vals = list(raw.values())
    else:
        return []
    out = []
    for item in vals:
        s = _scalar(item)
        if s is not None and s not in out:
            out.append(s)
    return out


def _norm_contrast(value):
    """Mirror de_comparison.R dc_norm_contrast(): (factor, numerator, denominator)."""
    if value is None:
        return None
    if isinstance(value, dict):
        keys = set(value)
        if keys & {"factor", "numerator", "denominator"}:
            f = _scalar(value.get("factor"))
            n = _scalar(value.get("numerator"))
            d = _scalar(value.get("denominator"))
            if f is None or n is None or d is None:
                return "invalid"
            return (f, n, d)
        return "invalid"
    if isinstance(value, (list, tuple)):
        vals = []
        for item in value:
            s = _scalar(item)
            if s is not None:
                vals.append(s)
        if not vals:
            return None
        if len(vals) != 3:
            return "invalid"
        return (vals[0], vals[1], vals[2])
    # Scalar strings are not a contrast specification; follow de_comparison.
    s = _scalar(value)
    if s is None:
        return None
    return "invalid"


def _make_names(value):
    # Minimal R make.names compatibility for predictor names.
    s = re.sub(r"[^A-Za-z0-9._]", ".", str(value))
    if not s or not re.match(r"^[A-Za-z.]", s):
        s = "X" + s
    return s


def _direction_info(manifest):
    """Verify effect/contrast direction metadata (mirrors de_comparison.R)."""
    if not isinstance(manifest, dict):
        manifest = {}
    method = _scalar(manifest.get("method"))
    info = {
        "status": "unknown",
        "reason": None,
        "method": method,
        "effect_description": None,
        "contrast": None,
        "contrast_key": None,
        "contrast_source": None,
        "deseq2_contrast": None,
        "limma_effect": None,
        "coefficient": None,
        "deseq2_coefficient": None,
        "deseq2_coefficient_sign": None,
        "mode": None,
        "orientation_key": None,
        "notes": [],
    }
    if method == "two_sample_log2fc_only":
        info["status"] = "descriptive"
        info["reason"] = (
            "descriptive two-sample log2FC-only model/method; no inferential p-values"
        )
        return info
    if method is not None and method != "deseq2/limma":
        info["status"] = "unsupported"
        info["reason"] = f"unsupported modern_de manifest method {method!r}"
        return info
    effect_description = _scalar(manifest.get("effect_description"))
    if effect_description is None:
        info["reason"] = (
            "modern_de manifest does not declare effect_description; effect direction "
            "cannot be verified"
        )
        return info
    info["effect_description"] = effect_description
    c_manifest = _norm_contrast(manifest.get("contrast"))
    c_deseq = _norm_contrast(manifest.get("deseq2_contrast"))
    coeff = _scalar(manifest.get("coefficient"))
    limma_eff = _scalar(manifest.get("limma_effect"))
    deseq_coeff = _scalar(manifest.get("deseq2_coefficient"))
    info["coefficient"] = coeff
    info["limma_effect"] = limma_eff
    info["deseq2_coefficient"] = deseq_coeff
    shrink = manifest.get("deseq2_shrinkage")
    csign = None
    if isinstance(shrink, dict) and shrink.get("coefficient_sign") is not None:
        raw_csign = _scalar(shrink.get("coefficient_sign"))
        try:
            csign = float(raw_csign) if raw_csign is not None else None
        except (TypeError, ValueError):
            csign = None
    if csign is not None:
        if not math.isfinite(csign) or csign not in (1.0, -1.0):
            info["status"] = "invalid"
            info["reason"] = f"invalid deseq2_shrinkage.coefficient_sign: {csign!r}"
            return info
        info["deseq2_coefficient_sign"] = int(csign)
    if c_manifest == "invalid" or c_deseq == "invalid":
        info["reason"] = "invalid contrast specification in modern_de manifest"
        return info
    if c_manifest is not None and c_deseq is not None:
        same_factor = (c_manifest[0] == c_deseq[0]) or (
            _make_names(c_manifest[0]) == c_deseq[0]
        )
        same_levels = c_manifest[1:] == c_deseq[1:]
        if not same_factor or not same_levels:
            info["status"] = "mismatch"
            info["reason"] = (
                "contrast metadata is inconsistent: contrast="
                f"{':'.join(c_manifest)} vs deseq2_contrast={':'.join(c_deseq)}"
            )
            return info
    if c_manifest is not None:
        info["contrast"] = list(c_manifest)
        info["contrast_key"] = ":".join(c_manifest)
        info["contrast_source"] = "manifest.contrast"
        expected_limma = f"{c_manifest[0]}:{c_manifest[1]}_vs_{c_manifest[2]}"
        if limma_eff is not None and limma_eff != expected_limma:
            info["status"] = "mismatch"
            info["reason"] = f"limma_effect {limma_eff!r} does not match contrast {expected_limma!r}"
            return info
        info["mode"] = "contrast"
        info["orientation_key"] = (
            f"contrast:{c_manifest[1]} vs {c_manifest[2]}"
        )
    elif c_deseq is not None:
        # One-sided legacy metadata: accept the declared deseq2_contrast but
        # explicitly record that `contrast` was absent.
        info["contrast"] = list(c_deseq)
        info["contrast_key"] = ":".join(c_deseq)
        info["contrast_source"] = "manifest.deseq2_contrast"
        info["notes"].append(
            "manifest.contrast absent; using manifest.deseq2_contrast for orientation"
        )
        if limma_eff is not None:
            expected_limma = f"{c_deseq[0]}:{c_deseq[1]}_vs_{c_deseq[2]}"
            if limma_eff != expected_limma:
                info["status"] = "mismatch"
                info["reason"] = (
                    f"limma_effect {limma_eff!r} does not match deseq2_contrast "
                    f"{expected_limma!r}"
                )
                return info
        info["mode"] = "contrast"
        info["orientation_key"] = f"contrast:{c_deseq[1]} vs {c_deseq[2]}"
    else:
        # Coefficient-based models: de_comparison accepts coefficient when no
        # contrast is declared, requiring limma_effect consistency.
        if coeff is None and limma_eff is None:
            info["reason"] = (
                "manifest declares neither contrast nor coefficient; effect direction "
                "cannot be verified"
            )
            return info
        if coeff is not None and limma_eff is not None and limma_eff != coeff:
            info["status"] = "mismatch"
            info["reason"] = f"limma_effect {limma_eff!r} does not match coefficient {coeff!r}"
            return info
        effect_key = limma_eff or coeff
        info["mode"] = "coefficient"
        info["orientation_key"] = f"coefficient:{effect_key}"
        info["notes"].append(
            "no contrast metadata; orientation verified from coefficient/limma_effect"
        )
    info["deseq2_contrast"] = (
        list(c_deseq) if isinstance(c_deseq, tuple) else None
    )
    if c_manifest is not None and c_deseq is None:
        info["notes"].append("manifest.deseq2_contrast absent; contrast direction used")
    if isinstance(shrink, dict) and info["deseq2_coefficient_sign"] == -1:
        info["notes"].append(
            "DESeq2 shrunken log2FC was sign-flipped (coefficient_sign=-1) to match "
            "the requested effect direction"
        )
    info["status"] = "ok"
    return info


def _namespace_info(ids):
    """Classify gene identifier namespace for identifier-space compatibility."""
    values = [str(x) for x in ids if str(x).strip()]
    if not values:
        return {"class": "empty", "prefix": None, "consistent": False}
    ens_re = re.compile(r"^(ENS[A-Z]*G)\d+(?:\.\d+)?$")
    ens = [ens_re.match(s) for s in values]
    if all(ens):
        prefixes = sorted({m.group(1) for m in ens if m})
        return {
            "class": "ensembl",
            "prefix": prefixes[0] if len(prefixes) == 1 else ";".join(prefixes),
            "consistent": len(prefixes) == 1,
        }
    numeric = [re.match(r"^\d+$", s) for s in values]
    if all(numeric):
        return {"class": "numeric", "prefix": None, "consistent": True}
    tair = [re.match(r"^(AT[1-5CM]G)\d+(?:\.\d+)?$", s, re.I) for s in values]
    if all(tair):
        prefixes = sorted({m.group(1).upper() for m in tair if m})
        return {
            "class": "tair",
            "prefix": prefixes[0] if len(prefixes) == 1 else ";".join(prefixes),
            "consistent": len(prefixes) == 1,
        }
    special = [m for m in ens if m] or [m for m in tair if m]
    if special:
        return {
            "class": "mixed",
            "prefix": None,
            "consistent": False,
            "detail": "mixed specialized and non-specialized gene identifiers",
        }
    return {"class": "generic", "prefix": None, "consistent": True}


def _design_fingerprint(manifest):
    if not isinstance(manifest, dict):
        manifest = {}
    formula = _manifest_scalar(manifest, "design_formula_used") or _manifest_scalar(
        manifest, "design_formula"
    )
    canonical_formula = re.sub(r"\s+", "", formula) if formula else None
    design_cols = sorted({s for s in _manifest_str_list(manifest, "design_columns")})
    predictors = sorted({s for s in _manifest_str_list(manifest, "predictors")})
    ref_raw = manifest.get("reference_levels")
    ref_levels = {}
    if isinstance(ref_raw, dict):
        for key in sorted(ref_raw):
            val = _scalar(ref_raw.get(key))
            if val is not None:
                ref_levels[str(key)] = val
    elif isinstance(ref_raw, list):
        for item in ref_raw:
            if isinstance(item, dict):
                for key in sorted(item):
                    val = _scalar(item.get(key))
                    if val is not None:
                        ref_levels[str(key)] = val
    payload = {
        "design_formula": canonical_formula,
        "design_columns": design_cols,
        "predictors": predictors,
        "reference_levels": ref_levels,
    }
    missing = []
    if not canonical_formula:
        missing.append("design_formula")
    if not design_cols:
        missing.append("design_columns")
    if not predictors:
        missing.append("predictors")
    return {
        "status": "ok" if not missing else "partial",
        "missing": missing,
        "design_formula": canonical_formula,
        "design_columns": design_cols,
        "predictors": predictors,
        "reference_levels": ref_levels,
        "fingerprint": _sha256_json(payload),
    }


def _sample_fingerprint(manifest):
    if not isinstance(manifest, dict):
        manifest = {}
    raw = manifest.get("samples_used")
    samples = []
    if isinstance(raw, str):
        samples = [raw]
    elif isinstance(raw, (list, tuple)):
        samples = [s for s in (_scalar(x) for x in raw) if s is not None]
    elif isinstance(raw, dict):
        samples = [s for s in (_scalar(x) for x in raw.values()) if s is not None]
    duplicates = len(samples) != len(set(samples))
    has_na = any(not s.strip() for s in samples) or any(
        str(s).upper() in ("NA", "NULL", "NONE") for s in samples
    )
    n_manifest = _parse_float(manifest.get("n_samples_used"))
    count_mismatch = (
        n_manifest is not None
        and math.isfinite(n_manifest)
        and int(n_manifest) != len(samples)
    )
    status = "ok" if samples and not duplicates and not has_na else (
        "missing" if not samples else "invalid"
    )
    if status == "ok" and count_mismatch:
        status = "invalid"
    return {
        "status": status,
        "n_samples": len(samples),
        "n_samples_unique": len(set(samples)),
        "duplicate_ids": duplicates,
        "n_samples_used_manifest": int(n_manifest) if n_manifest is not None and math.isfinite(n_manifest) else None,
        "count_mismatch": count_mismatch,
        "fingerprint": _hash_ids(samples) if samples else None,
    }


def _method_comparability(member_specs):
    methods = [m["method"] for m in member_specs]
    labels = [str((m.get("method_spec") or {}).get("label") or m["method"]) for m in member_specs]
    units = []
    families = []
    shrinkage = []
    for m in member_specs:
        spec = m.get("method_spec") or {}
        u = str(spec.get("effect_units") or "").strip()
        if u:
            units.append(u)
        fam = str(spec.get("family") or "").strip()
        if fam:
            families.append(fam)
        shrinkage.append(bool(spec.get("is_shrunken")))
    same_method = len(set(methods)) == 1
    same_family = len(set(families)) <= 1
    shrinkage_mixed = len(set(shrinkage)) > 1
    uniq_units = sorted(set(units))
    failed_reasons = []
    if len(uniq_units) > 1:
        failed_reasons.append(f"mixed effect units: {uniq_units}")
    for m in member_specs:
        spec = m.get("method_spec") or {}
        if spec.get("descriptive") or not spec.get("inferential"):
            failed_reasons.append(f"method {m['method']!r} is descriptive/non-inferential")
        if spec.get("implemented") is False:
            failed_reasons.append(f"method {m['method']!r} is not implemented")
    if failed_reasons:
        return {
            "status": "failed",
            "same_method": same_method,
            "same_family": same_family,
            "shrinkage_mixed": shrinkage_mixed,
            "methods": methods,
            "labels": labels,
            "effect_units": uniq_units,
            "families": sorted(set(families)),
            "reasons": failed_reasons,
            "note": "; ".join(failed_reasons),
        }
    if same_method:
        return {
            "status": "passed",
            "same_method": True,
            "same_family": True,
            "shrinkage_mixed": False,
            "methods": methods,
            "labels": labels,
            "effect_units": uniq_units,
            "families": sorted(set(families)),
            "reasons": [],
            "note": "all members use the same inferential method and log2FC effect units",
        }
    parts = [
        "members use different inferential methods with comparable log2FC effect units"
    ]
    if shrinkage_mixed:
        parts.append("mixed shrunken/unshrunken effect estimates")
    if not same_family:
        parts.append("mixed estimator families")
    return {
        "status": "caveat",
        "same_method": False,
        "same_family": same_family,
        "shrinkage_mixed": shrinkage_mixed,
        "methods": methods,
        "labels": labels,
        "effect_units": uniq_units,
        "families": sorted(set(families)),
        "reasons": [],
        "note": "; ".join(parts) + "; interpreted as documented method-comparability caveat",
    }


def _contrast_compatibility(direction_infos):
    """Compare member direction metadata; return (status, reason, details)."""
    infos = list(direction_infos)
    if any(d.get("status") != "ok" for d in infos):
        failed = [
            {
                "member": d.get("member_key"),
                "status": d.get("status"),
                "reason": d.get("reason"),
            }
            for d in infos
            if d.get("status") != "ok"
        ]
        return (
            "failed",
            "effect direction could not be verified for all members",
            {"members": failed},
        )
    modes = {d.get("mode") for d in infos}
    if len(modes) > 1:
        return (
            "failed",
            "ambiguous contrast orientation: mixed contrast-based and coefficient-based "
            "member manifests",
            {"modes": sorted(str(x) for x in modes)},
        )
    mode = next(iter(modes))
    if mode == "contrast":
        keys = []
        for d in infos:
            contrast = d.get("contrast") or []
            if len(contrast) == 3:
                keys.append(
                    {
                        "member": d.get("member_key"),
                        "factor": contrast[0],
                        "numerator": contrast[1],
                        "denominator": contrast[2],
                        "orientation_key": d.get("orientation_key"),
                    }
                )
        if not keys:
            return "failed", "ambiguous contrast orientation: no contrast metadata", {}
        base = keys[0]
        reversed_pairs = []
        different = []
        factor_names = set()
        for item in keys:
            factor_names.add(item["factor"])
            same = (
                item["numerator"] == base["numerator"]
                and item["denominator"] == base["denominator"]
            )
            reversed_dir = (
                item["numerator"] == base["denominator"]
                and item["denominator"] == base["numerator"]
                and base["numerator"] != base["denominator"]
            )
            if reversed_dir and not same:
                reversed_pairs.append(
                    f"{base['member']} ({base['numerator']} vs {base['denominator']}) vs "
                    f"{item['member']} ({item['numerator']} vs {item['denominator']})"
                )
            elif not same:
                different.append(
                    f"{item['member']} ({item['numerator']} vs {item['denominator']})"
                )
        if reversed_pairs:
            return (
                "failed",
                "opposite contrast orientation between members: "
                + "; ".join(reversed_pairs),
                {"opposite_direction": reversed_pairs, "members": keys},
            )
        if different:
            return (
                "failed",
                "ambiguous/incomparable contrasts: members test different numerator/denominator "
                "levels: " + "; ".join(
                    [
                        f"{base['member']} ({base['numerator']} vs {base['denominator']})"
                    ]
                    + different
                ),
                {"different_contrasts": different, "members": keys},
            )
        return (
            "passed",
            "all members share the same contrast numerator/denominator orientation"
            + (
                "; factor names differ across models (subgroup/covariate specifications): "
                + ", ".join(sorted(factor_names))
                if len(factor_names) > 1
                else ""
            ),
            {"members": keys, "factor_names": sorted(factor_names)},
        )
    # coefficient mode
    signatures = []
    for d in infos:
        signatures.append(
            {
                "member": d.get("member_key"),
                "effect_description": d.get("effect_description"),
                "orientation_key": d.get("orientation_key"),
            }
        )
    ref = signatures[0]
    differing = [
        s
        for s in signatures[1:]
        if s["orientation_key"] != ref["orientation_key"]
        or s["effect_description"] != ref["effect_description"]
    ]
    if differing:
        return (
            "failed",
            "ambiguous/incomparable coefficient-based effect definitions across members",
            {"members": signatures},
        )
    return (
        "passed",
        "all members share the same coefficient-based effect definition",
        {"members": signatures},
    )


def _identifier_space_compatibility(member_records):
    organisms = {}
    namespaces = {}
    for rec in member_records:
        mkey = rec["member_key"]
        org = rec.get("organism")
        organisms[mkey] = org
        namespaces[mkey] = rec.get("identifier_space") or {}
    org_values = {str(v).strip().lower() for v in organisms.values() if v}
    if len(org_values) > 1:
        return (
            "failed",
            "gene identifier space mismatch: member manifests declare different organism "
            f"codes: {sorted(org_values)}",
            {"organisms": organisms, "namespaces": namespaces},
        )
    ns_classes = {}
    for mkey, ns in namespaces.items():
        ns_classes[mkey] = (ns.get("class"), ns.get("prefix"), ns.get("consistent"))
    classes = {v[0] for v in ns_classes.values() if v[0] not in (None, "empty")}
    if len(classes) > 1:
        return (
            "failed",
            "gene identifier space mismatch: member gene IDs use different identifier "
            f"classes: {sorted(str(c) for c in classes)}",
            {"organisms": organisms, "namespaces": namespaces},
        )
    for mkey, (cls, prefix, consistent) in ns_classes.items():
        if cls in ("ensembl", "tair") and (not consistent or prefix is None or ";" in str(prefix)):
            return (
                "failed",
                f"gene identifier space mismatch: member {mkey} mixes identifier prefixes "
                f"({prefix!r})",
                {"organisms": organisms, "namespaces": namespaces},
            )
    if len(classes) == 1:
        cls = next(iter(classes))
        prefixes = {v[1] for v in ns_classes.values() if v[0] == cls}
        if len(prefixes) > 1:
            return (
                "failed",
                "gene identifier space mismatch: member gene ID prefixes differ: "
                f"{sorted(str(p) for p in prefixes)}",
                {"organisms": organisms, "namespaces": namespaces},
            )
    detail = (
        "same gene identifier space verified"
        + (f" (organism={next(iter(org_values))})" if org_values else " (organism not declared)")
        + (f" identifier_class={next(iter(classes))}" if classes else "")
    )
    return "passed", detail, {"organisms": organisms, "namespaces": namespaces}


def _manifest_status_ok(manifest):
    status = _manifest_scalar(manifest, "status")
    if status is None:
        return True
    return status.strip().lower().startswith("ok")


def _safe_relative(rel):
    norm = str(rel or "").replace("\\", "/")
    if not norm or norm.startswith("/") or (len(norm) > 1 and norm[1] == ":"):
        return None
    parts = norm.split("/")
    if any(part in ("", ".", "..") for part in parts):
        return None
    return "/".join(parts)


def _read_member_table(path, method_key):
    spec = get_method(method_key)
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = [str(c).strip() for c in (reader.fieldnames or [])]
        rows = list(reader)
    result = {
        "status": "error",
        "reason": None,
        "header": header,
        "effect_column": None,
        "pvalue_column": None,
        "padj_column": None,
        "rows": [],
        "n_rows": len(rows),
        "n_invalid_rows": 0,
        "n_duplicate_rows": 0,
        "n_unique_genes": 0,
        "n_usable_genes": 0,
        "n_missing_values": 0,
        "n_nonfinite_values": 0,
        "duplicate_gene_ids": [],
        "invalid_row_indices": [],
        "gene_ids": [],
        "duplicate_gene_ids_dropped": [],
    }
    if "gene_id" not in header:
        result["reason"] = "DE table has no gene_id column"
        return result
    effect_candidates = list(spec.get("effect_columns") or [])
    if spec.get("effect_column") and spec["effect_column"] not in effect_candidates:
        effect_candidates.insert(0, spec["effect_column"])
    effect_col = next((c for c in effect_candidates if c in header), None)
    pvalue_candidates = []
    for cand in (spec.get("pvalue_column"), "pvalue", "p_value", "PValue"):
        if cand and cand not in pvalue_candidates:
            pvalue_candidates.append(cand)
    pvalue_col = next((c for c in pvalue_candidates if c in header), None)
    padj_candidates = []
    for cand in list(spec.get("padj_columns") or []) + [
        spec.get("padj_column"), "padj", "FDR", "fdr", "qvalue"
    ]:
        if cand and cand not in padj_candidates:
            padj_candidates.append(cand)
    padj_col = next((c for c in padj_candidates if c in header), None)
    missing_cols = []
    if not effect_col:
        missing_cols.append("log2FC effect column (" + ", ".join(effect_candidates) + ")")
    if not pvalue_col:
        missing_cols.append("pvalue column (" + ", ".join(pvalue_candidates) + ")")
    if not padj_col:
        missing_cols.append("padj/FDR column (" + ", ".join(str(c) for c in padj_candidates) + ")")
    if missing_cols:
        result["reason"] = "DE table missing required column(s): " + "; ".join(missing_cols)
        return result
    result["effect_column"] = effect_col
    result["pvalue_column"] = pvalue_col
    result["padj_column"] = padj_col
    seen_counts = Counter()
    parsed_rows = {}
    row_gids = []
    missing_tokens = {"", "NA", "NAN", "NULL", "NONE"}
    for row_idx, row in enumerate(rows, start=1):
        gid = _clean_str(row.get("gene_id"))
        if not gid:
            result["n_invalid_rows"] += 1
            if len(result["invalid_row_indices"]) < 1000:
                result["invalid_row_indices"].append(row_idx)
            continue
        row_gids.append(gid)
        seen_counts[gid] += 1
        if seen_counts[gid] > 1:
            continue
        raw_effect = row.get(effect_col)
        raw_pvalue = row.get(pvalue_col)
        raw_padj = row.get(padj_col)
        lfc = _parse_float(raw_effect)
        pval = _parse_float(raw_pvalue)
        padj = _parse_float(raw_padj)
        missing_fields = []
        for field, raw_val, parsed in (
            ("logFC", raw_effect, lfc),
            ("pvalue", raw_pvalue, pval),
            ("padj", raw_padj, padj),
        ):
            if parsed is None:
                result["n_missing_values"] += 1
                if raw_val is not None and str(raw_val).strip().upper() not in missing_tokens:
                    result["n_nonfinite_values"] += 1
                missing_fields.append(field)
        parsed_rows[gid] = {
            "gene_id": gid,
            "logFC": lfc,
            "pvalue": pval,
            "padj": padj,
            "missing_fields": missing_fields,
        }
    duplicate_ids = sorted(g for g, count in seen_counts.items() if count > 1)
    result["duplicate_gene_ids"] = duplicate_ids
    result["n_duplicate_rows"] = sum(
        count - 1 for count in seen_counts.values() if count > 1
    )
    result["n_unique_genes"] = len(seen_counts)
    usable = {gid: rec for gid, rec in parsed_rows.items() if gid not in set(duplicate_ids)}
    result["duplicate_gene_ids_dropped"] = duplicate_ids
    result["n_usable_genes"] = len(usable)
    result["rows"] = usable
    result["gene_ids"] = sorted(usable)
    result["all_gene_ids"] = sorted(seen_counts)
    result["status"] = "ok"
    return result


def _process_member(
    root,
    results,
    group_member,
    configured_models_present,
    *,
    warnings,
    checks,
):
    slug = group_member["model_slug"]
    method_key = group_member["method"]
    member_key = group_member["member_key"]
    spec = group_member.get("method_spec") or get_method(method_key)
    modern_rel = f"models/{slug}/modern/modern_de.manifest.json"
    modern_dir = results / "models" / slug / "modern"
    manifest_path = results / modern_rel
    rec = {
        "member_key": member_key,
        "model": slug,
        "model_name": group_member.get("model_name") or slug,
        "method": method_key,
        "method_label": str(spec.get("label") or method_key),
        "method_family": spec.get("family"),
        "inferential": bool(spec.get("inferential")),
        "descriptive": bool(spec.get("descriptive")),
        "effect_units": spec.get("effect_units"),
        "is_shrunken": bool(spec.get("is_shrunken")),
        "manifest_path": modern_rel,
        "manifest_sha256": None,
        "manifest_status": None,
        "table_path": None,
        "table_sha256": None,
        "table_size": None,
        "declared_table": None,
        "effect_column": None,
        "pvalue_column": None,
        "padj_column": None,
        "n_rows": 0,
        "n_invalid_rows": 0,
        "n_duplicate_rows": 0,
        "n_unique_genes": 0,
        "n_usable_genes": 0,
        "n_missing_values": 0,
        "n_nonfinite_values": 0,
        "duplicate_gene_ids": [],
        "status": "ok",
        "reason": None,
        "manifest": None,
        "table": None,
        "engine": {},
        "direction": None,
        "organism": None,
        "identifier_space": None,
        "gene_universe": None,
        "fingerprints": None,
    }
    if configured_models_present and not group_member.get("model_slug"):
        rec["status"] = "unavailable"
        rec["reason"] = "member model is not configured"
        return rec
    if not manifest_path.is_file():
        rec["status"] = "unavailable"
        rec["reason"] = f"modern_de.manifest.json not found for model {slug!r}: {modern_rel}"
        return rec
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    except Exception as exc:
        rec["status"] = "error"
        rec["reason"] = f"cannot parse {modern_rel}: {exc}"
        return rec
    if not isinstance(manifest, dict):
        rec["status"] = "error"
        rec["reason"] = f"{modern_rel} is not a JSON object"
        return rec
    rec["manifest"] = manifest
    rec["manifest_sha256"] = _sha256_file(manifest_path)
    rec["manifest_status"] = _manifest_scalar(manifest, "status")
    rec["organism"] = _manifest_scalar(manifest, "organism") or _manifest_scalar(
        manifest, "species"
    )
    manifest_method = _manifest_scalar(manifest, "method")
    if manifest_method == "two_sample_log2fc_only" or spec.get("descriptive") or not spec.get("inferential"):
        rec["status"] = "incompatible"
        rec["reason"] = (
            "descriptive two-sample log2FC-only model/method is not inferential and "
            "cannot be merged"
        )
        return rec
    if not _manifest_status_ok(manifest):
        rec["status"] = "unavailable"
        rec["reason"] = (
            f"modern_de manifest status is {rec['manifest_status']!r} (not ok) for model {slug!r}"
        )
        return rec
    candidate_files = [str(spec.get("output_file") or "")]
    for field in ("deseq2_output_file", "edger_ql_output_file"):
        val = _manifest_scalar(manifest, field)
        if val:
            mapped = method_by_file(Path(val).name)
            if mapped and mapped.get("key") == method_key:
                candidate_files.append(val)
    candidate_files = [c for c in candidate_files if c]
    rel = _find_declared(manifest, candidate_files)
    if not rel:
        rec["status"] = "unavailable"
        rec["reason"] = (
            f"method table for {method_key!r} is not declared in {modern_rel} "
            f"(candidates: {candidate_files})"
        )
        return rec
    rec["declared_table"] = rel
    safe_rel = _safe_relative(rel)
    if safe_rel is None:
        rec["status"] = "error"
        rec["reason"] = f"declared table path is unsafe: {rel!r}"
        return rec
    table_abs = modern_dir / safe_rel
    if not table_abs.is_file():
        rec["status"] = "unavailable"
        rec["reason"] = f"declared method table missing on disk: {safe_rel}"
        return rec
    rec["table_path"] = f"models/{slug}/modern/{safe_rel}"
    rec["table_size"] = table_abs.stat().st_size
    sizes = manifest.get("file_sizes")
    if isinstance(sizes, dict):
        expected = sizes.get(rel, sizes.get(safe_rel))
        exp_num = _parse_float(expected)
        if exp_num is not None and int(exp_num) != int(rec["table_size"]):
            rec["status"] = "error"
            rec["reason"] = (
                f"declared table {safe_rel} changed size "
                f"({rec['table_size']} on disk != {int(exp_num)} in manifest)"
            )
            return rec
    rec["table_sha256"] = _sha256_file(table_abs)
    table = _read_member_table(table_abs, method_key)
    rec["table"] = table
    rec["effect_column"] = table.get("effect_column")
    rec["pvalue_column"] = table.get("pvalue_column")
    rec["padj_column"] = table.get("padj_column")
    for key in (
        "n_rows", "n_invalid_rows", "n_duplicate_rows", "n_unique_genes",
        "n_usable_genes", "n_missing_values", "n_nonfinite_values",
        "duplicate_gene_ids",
    ):
        rec[key] = table.get(key)
    if table.get("status") != "ok":
        rec["status"] = "error"
        rec["reason"] = table.get("reason") or "cannot read member table"
        return rec
    # Manifest-declared gene universe integrity (issue #39 contract).
    all_ids = list(table.get("all_gene_ids") or [])
    manifest_hash = _manifest_scalar(manifest, "gene_universe_hash")
    manifest_algo = _manifest_scalar(manifest, "gene_universe_hash_algorithm")
    computed_sha256 = _hash_ids(all_ids, "sha256")
    universe_status = "derived_manifest_hash_absent"
    verified = True
    universe_reason = None
    if manifest_hash:
        if manifest_algo not in ("sha256", "md5"):
            verified = False
            universe_status = "invalid_algorithm"
            universe_reason = (
                f"manifest declares gene_universe_hash without supported algorithm "
                f"(algorithm={manifest_algo!r})"
            )
        else:
            expected_hash = _hash_ids(all_ids, manifest_algo)
            if expected_hash.lower() != manifest_hash.lower():
                verified = False
                universe_status = "mismatch"
                universe_reason = (
                    f"manifest gene_universe_hash does not match table gene_ids "
                    f"(expected {expected_hash}, manifest {manifest_hash})"
                )
            else:
                universe_status = "verified_manifest_hash"
    manifest_size = _parse_float(manifest.get("gene_universe_size"))
    if (
        verified
        and manifest_size is not None
        and int(manifest_size) != len(set(all_ids))
    ):
        verified = False
        universe_status = "size_mismatch"
        universe_reason = (
            f"manifest gene_universe_size={int(manifest_size)} differs from table "
            f"unique gene count {len(set(all_ids))}"
        )
    rec["gene_universe"] = {
        "status": universe_status,
        "verified": verified,
        "reason": universe_reason,
        "manifest_hash": manifest_hash,
        "manifest_hash_algorithm": manifest_algo,
        "manifest_size": int(manifest_size) if manifest_size is not None and math.isfinite(manifest_size) else None,
        "n_unique_genes": len(set(all_ids)),
        "computed_sha256": computed_sha256,
        "computed_md5": _hash_ids(all_ids, "md5"),
    }
    if not verified:
        rec["status"] = "error"
        rec["reason"] = universe_reason
        return rec
    rec["identifier_space"] = _namespace_info(all_ids)
    rec["direction"] = _direction_info(manifest)
    rec["fingerprints"] = {
        "manifest_sha256": rec["manifest_sha256"],
        "table_sha256": rec["table_sha256"],
        "design": _design_fingerprint(manifest),
        "samples": _sample_fingerprint(manifest),
        "gene_universe": rec["gene_universe"],
        "contrast": rec["direction"],
    }
    rec["engine"] = {
        "effect_units": spec.get("effect_units"),
        "is_shrunken": spec.get("is_shrunken"),
        "estimator_semantics": spec.get("estimator_semantics"),
        "effect_estimator": spec.get("effect_estimator"),
        "shrinkage": spec.get("shrinkage"),
    }
    rec["status"] = "ok"
    return rec


def _append_check(checks, name, status, detail, **extra):
    item = {"check": name, "status": status, "detail": detail}
    item.update(extra)
    checks.append(item)
    return item


def _pair_fingerprint_rows(member_records):
    rows = []
    for i in range(len(member_records)):
        for j in range(i + 1, len(member_records)):
            a = member_records[i]
            b = member_records[j]
            fa = (a.get("fingerprints") or {})
            fb = (b.get("fingerprints") or {})
            da = (fa.get("design") or {}).get("fingerprint")
            db = (fb.get("design") or {}).get("fingerprint")
            sa = (fa.get("samples") or {}).get("fingerprint")
            sb = (fb.get("samples") or {}).get("fingerprint")
            ua = a.get("gene_universe") or {}
            ub = b.get("gene_universe") or {}
            rows.append(
                {
                    "member_a": a["member_key"],
                    "member_b": b["member_key"],
                    "design_match": bool(da is not None and da == db),
                    "samples_match": bool(sa is not None and sa == sb),
                    "gene_universe_match": bool(
                        ua.get("computed_sha256") is not None
                        and ua.get("computed_sha256") == ub.get("computed_sha256")
                    ),
                    "contrast_orientation_match": bool(
                        (a.get("direction") or {}).get("orientation_key")
                        and (a.get("direction") or {}).get("orientation_key")
                        == (b.get("direction") or {}).get("orientation_key")
                    ),
                    "design_fingerprint_a": da,
                    "design_fingerprint_b": db,
                }
            )
    return rows


def _merge_genes(member_records):
    usable_maps = []
    for rec in member_records:
        rows = (rec.get("table") or {}).get("rows") or {}
        usable_maps.append(rows)
    gene_sets = [set(rows) for rows in usable_maps]
    if not gene_sets:
        return [], {
            "n_genes_union": 0,
            "n_genes_intersection": 0,
            "n_genes_dropped_intersection": 0,
            "dropped_gene_ids": [],
            "dropped_gene_ids_truncated": False,
            "union_gene_ids": [],
            "intersection_gene_ids": [],
        }
    union = set().union(*gene_sets)
    intersection = set(gene_sets[0])
    for gs in gene_sets[1:]:
        intersection &= gs
    dropped = sorted(union - intersection)
    # Full lists are included for small tests/configs; cap very large outputs
    # with an explicit truncation flag (never silently).
    max_list = 5000
    dropped_list = dropped[:max_list]
    dropped_truncated = len(dropped) > max_list
    sorted_intersection = sorted(intersection)
    sorted_union = sorted(union)
    member_counts = {}
    member_dropped = {}
    for rec, gs in zip(member_records, gene_sets):
        member_counts[rec["member_key"]] = len(gs)
        member_dropped[rec["member_key"]] = len(gs - intersection)
    return sorted_intersection, {
        "n_genes_union": len(union),
        "n_genes_intersection": len(intersection),
        "n_genes_dropped_intersection": len(dropped),
        "dropped_gene_ids": dropped_list,
        "dropped_gene_ids_truncated": dropped_truncated,
        "union_gene_ids": sorted_union[:max_list],
        "union_gene_ids_truncated": len(sorted_union) > max_list,
        "intersection_gene_ids": sorted_intersection,
        "member_gene_counts": member_counts,
        "member_dropped_at_intersection": member_dropped,
    }


def _merge_row(gene_id, member_records):
    member_values = {}
    missing = False
    missing_details = []
    zero_lfc = False
    signs = set()
    for rec in member_records:
        mkey = rec["member_key"]
        row = ((rec.get("table") or {}).get("rows") or {}).get(gene_id) or {}
        lfc = row.get("logFC")
        pval = row.get("pvalue")
        padj = row.get("padj")
        member_values[mkey] = {"logFC": lfc, "pvalue": pval, "padj": padj}
        if lfc is None or pval is None or padj is None:
            missing = True
            fields = []
            if lfc is None:
                fields.append("logFC")
            if pval is None:
                fields.append("pvalue")
            if padj is None:
                fields.append("padj")
            missing_details.append(f"{mkey}:" + "+".join(fields))
            continue
        if lfc == 0.0:
            zero_lfc = True
        else:
            signs.add(1 if lfc > 0 else -1)
    out = {
        "gene_id": gene_id,
        "selected_logFC": None,
        "selected_pvalue": None,
        "selected_padj": None,
        "merge_status": MERGE_STATUS_MISSING,
        "selected_logFC_member": None,
        "selected_pvalue_member": None,
        "selected_padj_member": None,
        "member_values": member_values,
    }
    if missing:
        out["merge_status"] = MERGE_STATUS_MISSING
        out["missing_detail"] = "; ".join(missing_details)
        return out
    if zero_lfc:
        out["selected_logFC"] = 0.0
        out["selected_pvalue"] = 1.0
        out["selected_padj"] = 1.0
        out["merge_status"] = MERGE_STATUS_ZERO
        return out
    if len(signs) > 1:
        out["selected_logFC"] = 0.0
        out["selected_pvalue"] = 1.0
        out["selected_padj"] = 1.0
        out["merge_status"] = MERGE_STATUS_SIGN_DISAGREEMENT
        return out
    # Same non-zero sign: conservative min |logFC| and max p/padj.
    first = member_records[0]
    sign = 1 if (member_values[first["member_key"]]["logFC"] or 0.0) > 0 else -1
    best_lfc = None
    best_lfc_member = None
    best_lfc_abs = None
    best_p = None
    best_p_member = None
    best_padj = None
    best_padj_member = None
    for rec in member_records:
        mkey = rec["member_key"]
        vals = member_values[mkey]
        lfc = vals["logFC"]
        pval = vals["pvalue"]
        padj = vals["padj"]
        abs_lfc = abs(lfc)
        if best_lfc_abs is None or abs_lfc < best_lfc_abs:
            best_lfc_abs = abs_lfc
            best_lfc = lfc
            best_lfc_member = mkey
        if best_p is None or pval > best_p:
            best_p = pval
            best_p_member = mkey
        if best_padj is None or padj > best_padj:
            best_padj = padj
            best_padj_member = mkey
    out["selected_logFC"] = sign * best_lfc_abs if best_lfc is not None else None
    out["selected_pvalue"] = best_p
    out["selected_padj"] = best_padj
    out["selected_logFC_member"] = best_lfc_member
    out["selected_pvalue_member"] = best_p_member
    out["selected_padj_member"] = best_padj_member
    out["merge_status"] = MERGE_STATUS_SAME_SIGN
    return out


def _member_table_columns(member_records):
    cols = [
        "gene_id",
        "selected_logFC",
        "selected_pvalue",
        "selected_padj",
        "merge_status",
        "selected_logFC_member",
        "selected_pvalue_member",
        "selected_padj_member",
    ]
    for rec in member_records:
        mkey = rec["member_key"]
        cols.extend(
            [f"logFC_{mkey}", f"pvalue_{mkey}", f"padj_{mkey}"]
        )
    return cols


def _build_table_rows(shared_genes, member_records):
    cols = _member_table_columns(member_records)
    rows = []
    counts = {
        "n_rows_output": 0,
        MERGE_STATUS_SAME_SIGN: 0,
        MERGE_STATUS_SIGN_DISAGREEMENT: 0,
        MERGE_STATUS_ZERO: 0,
        MERGE_STATUS_MISSING: 0,
        "n_selected_up": 0,
        "n_selected_down": 0,
        "n_selected_zero": 0,
        "n_selected_missing": 0,
    }
    for gene_id in shared_genes:
        merged = _merge_row(gene_id, member_records)
        row = {
            "gene_id": gene_id,
            "selected_logFC": merged["selected_logFC"],
            "selected_pvalue": merged["selected_pvalue"],
            "selected_padj": merged["selected_padj"],
            "merge_status": merged["merge_status"],
            "selected_logFC_member": merged["selected_logFC_member"],
            "selected_pvalue_member": merged["selected_pvalue_member"],
            "selected_padj_member": merged["selected_padj_member"],
        }
        for rec in member_records:
            mkey = rec["member_key"]
            vals = merged["member_values"].get(mkey) or {}
            row[f"logFC_{mkey}"] = vals.get("logFC")
            row[f"pvalue_{mkey}"] = vals.get("pvalue")
            row[f"padj_{mkey}"] = vals.get("padj")
        rows.append(row)
        counts["n_rows_output"] += 1
        counts[merged["merge_status"]] += 1
        selected = merged["selected_logFC"]
        if merged["merge_status"] == MERGE_STATUS_MISSING or selected is None:
            counts["n_selected_missing"] += 1
        elif selected > 0:
            counts["n_selected_up"] += 1
        elif selected < 0:
            counts["n_selected_down"] += 1
        else:
            counts["n_selected_zero"] += 1
    return cols, rows, counts


def _write_json(path, payload):
    atomic_write_json(Path(path), payload)


def _summary_columns():
    return [
        "id",
        "status",
        "status_detail",
        "merging_method",
        "n_members",
        "members",
        "n_genes_union",
        "n_genes_intersection",
        "n_genes_dropped_intersection",
        "n_same_sign",
        "n_sign_disagreement",
        "n_zero_lfc",
        "n_missing_value",
        "n_selected_up",
        "n_selected_down",
        "n_selected_zero",
        "n_selected_missing",
        "compatibility_status",
        "compatibility_issues",
        "n_duplicate_rows",
        "n_invalid_rows",
        "n_missing_values",
        "n_nonfinite_values",
        "merged_de_path",
        "manifest_path",
    ]


def _summary_row(group_id, manifest, results_rel_prefix="merged_models"):
    counts = manifest.get("counts") or {}
    members = manifest.get("members") or []
    comp = manifest.get("compatibility") or {}
    issues = comp.get("issues") or []
    issue_text = "; ".join(
        str(x.get("detail") if isinstance(x, dict) else x) for x in issues
    )
    merged_rel = None
    if manifest.get("files") and PER_GROUP_TABLE_FILENAME in manifest.get("files"):
        merged_rel = f"{results_rel_prefix}/{group_id}/{PER_GROUP_TABLE_FILENAME}"
    manifest_rel = f"{results_rel_prefix}/{group_id}/{PER_GROUP_MANIFEST_FILENAME}"
    return {
        "id": group_id,
        "status": manifest.get("status"),
        "status_detail": manifest.get("status_detail"),
        "merging_method": manifest.get("merging_method"),
        "n_members": len(members),
        "members": ";".join(
            f"{m.get('member_key')}={m.get('model')}:{m.get('method')}" for m in members
        ),
        "n_genes_union": (manifest.get("intersection") or {}).get("n_genes_union"),
        "n_genes_intersection": (manifest.get("intersection") or {}).get("n_genes_intersection"),
        "n_genes_dropped_intersection": (manifest.get("intersection") or {}).get("n_genes_dropped_intersection"),
        "n_same_sign": counts.get(MERGE_STATUS_SAME_SIGN),
        "n_sign_disagreement": counts.get(MERGE_STATUS_SIGN_DISAGREEMENT),
        "n_zero_lfc": counts.get(MERGE_STATUS_ZERO),
        "n_missing_value": counts.get(MERGE_STATUS_MISSING),
        "n_selected_up": counts.get("n_selected_up"),
        "n_selected_down": counts.get("n_selected_down"),
        "n_selected_zero": counts.get("n_selected_zero"),
        "n_selected_missing": counts.get("n_selected_missing"),
        "compatibility_status": comp.get("status"),
        "compatibility_issues": issue_text,
        "n_duplicate_rows": manifest.get("table_issue_counts", {}).get("n_duplicate_rows"),
        "n_invalid_rows": manifest.get("table_issue_counts", {}).get("n_invalid_rows"),
        "n_missing_values": manifest.get("table_issue_counts", {}).get("n_missing_values"),
        "n_nonfinite_values": manifest.get("table_issue_counts", {}).get("n_nonfinite_values"),
        "merged_de_path": merged_rel,
        "manifest_path": manifest_rel,
    }


def _finish_group_manifest(
    out_dir,
    group,
    members_public,
    compatibility,
    table_cols,
    table_rows,
    counts,
    intersection,
    warnings,
    *,
    status,
    status_detail,
    table_written,
    extra=None,
):
    group_dir = out_dir / group["id"]
    group_dir.mkdir(parents=True, exist_ok=True)
    files = []
    file_sizes = {}
    output_table_sha256 = None
    output_table_size = None
    if table_written:
        table_path = group_dir / PER_GROUP_TABLE_FILENAME
        _write_tsv(table_path, table_cols, table_rows)
        files.append(PER_GROUP_TABLE_FILENAME)
        output_table_size = table_path.stat().st_size
        output_table_sha256 = _sha256_file(table_path)
        file_sizes[PER_GROUP_TABLE_FILENAME] = output_table_size
    table_issue_counts = {
        "n_duplicate_rows": sum(int(m.get("n_duplicate_rows") or 0) for m in members_public),
        "n_invalid_rows": sum(int(m.get("n_invalid_rows") or 0) for m in members_public),
        "n_missing_values": sum(int(m.get("n_missing_values") or 0) for m in members_public),
        "n_nonfinite_values": sum(int(m.get("n_nonfinite_values") or 0) for m in members_public),
    }
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": STEP_NAME,
        "id": group["id"],
        "group_id": group["id"],
        "status": status,
        "status_detail": status_detail,
        "created": _now_iso(),
        "merging_method": group["merging_method"],
        "description": group.get("description") or "",
        "files": files,
        "file_sizes": file_sizes,
        "output_table": PER_GROUP_TABLE_FILENAME if table_written else None,
        "output_table_sha256": output_table_sha256,
        "output_table_size": output_table_size,
        "warnings": warnings,
        "fallbacks": [],
        "members": members_public,
        "compatibility": compatibility,
        "compatibility_checks": compatibility.get("checks", []),
        "merge_rules": dict(MERGE_RULES),
        "merge_status_legend": {
            MERGE_STATUS_SAME_SIGN: "same non-zero sign; conservative min |logFC| and max p/FDR",
            MERGE_STATUS_SIGN_DISAGREEMENT: "opposite logFC signs; selected_logFC=0, selected_pvalue=1, selected_padj=1",
            MERGE_STATUS_ZERO: "any member logFC=0; selected_logFC=0, selected_pvalue=1, selected_padj=1",
            MERGE_STATUS_MISSING: "missing/non-finite member value; selected values explicit NA",
        },
        "intersection": intersection,
        "counts": counts,
        "table_issue_counts": table_issue_counts,
        "inputs": [
            {
                "member_key": m.get("member_key"),
                "model": m.get("model"),
                "method": m.get("method"),
                "manifest_path": m.get("manifest_path"),
                "manifest_sha256": m.get("manifest_sha256"),
                "table_path": m.get("table_path"),
                "table_sha256": m.get("table_sha256"),
                "table_size": m.get("table_size"),
            }
            for m in members_public
        ],
        "compatibility_fingerprints": {
            m.get("member_key"): m.get("fingerprints") for m in members_public
        },
        "interpretation": INTERPRETATION_CAVEAT,
        "notes": [
            INTERPRETATION_CAVEAT,
            "Per-member values are preserved verbatim (mapping to NA for missing/non-finite tokens).",
            "No formal p-value combination, meta-analysis or independent replication is performed.",
        ],
    }
    if extra:
        manifest.update(extra)
    manifest_path = group_dir / PER_GROUP_MANIFEST_FILENAME
    _write_json(manifest_path, manifest)
    return manifest, manifest_path


def _public_member(rec):
    return {
        k: v
        for k, v in rec.items()
        if k not in ("manifest", "table")
    }


def _process_group(
    root,
    results,
    out_dir,
    group,
    configured_models_present,
    all_warnings,
):
    group_warnings = []
    checks = []
    member_records = []
    group_errors = False
    for member in group["members"]:
        try:
            rec = _process_member(
                root,
                results,
                member,
                configured_models_present,
                warnings=group_warnings,
                checks=checks,
            )
        except Exception as exc:
            rec = {
                "member_key": member.get("member_key"),
                "model": member.get("model_slug"),
                "model_name": member.get("model_name"),
                "method": member.get("method"),
                "method_label": str((member.get("method_spec") or {}).get("label") or member.get("method")),
                "manifest_path": f"models/{member.get('model_slug')}/modern/modern_de.manifest.json",
                "manifest_sha256": None,
                "table_path": None,
                "table_sha256": None,
                "table_size": None,
                "status": "error",
                "reason": f"exception processing member: {exc}",
                "table": None,
                "manifest": None,
                "direction": None,
                "organism": None,
                "identifier_space": None,
                "gene_universe": None,
                "fingerprints": None,
                "n_rows": 0,
                "n_invalid_rows": 0,
                "n_duplicate_rows": 0,
                "n_unique_genes": 0,
                "n_usable_genes": 0,
                "n_missing_values": 0,
                "n_nonfinite_values": 0,
                "duplicate_gene_ids": [],
            }
        member_records.append(rec)
        if rec["status"] != "ok":
            group_errors = True
            group_warnings.append(
                _warn(
                    f"member_{rec['status']}",
                    f"member {rec['member_key']} ({rec['model']}:{rec['method']}): {rec['reason']}",
                    severity="error" if rec["status"] == "error" else "warning",
                    details={"member_key": rec["member_key"], "model": rec["model"], "method": rec["method"]},
                )
            )

    # --- method / model / table declaration checks ------------------------
    method_comp = _method_comparability(group["members"])
    _append_check(
        checks,
        "member_methods_inferential",
        "passed" if method_comp["status"] != "failed" else "failed",
        method_comp.get("note") or "",
        methods=method_comp.get("methods"),
        effect_units=method_comp.get("effect_units"),
    )
    member_failures = [
        {"member": r["member_key"], "status": r["status"], "reason": r["reason"]}
        for r in member_records
        if r["status"] != "ok"
    ]
    _append_check(
        checks,
        "member_models_exist",
        "passed" if not any(r["status"] == "unavailable" and "not found" in str(r.get("reason")) for r in member_records) else "failed",
        "configured models resolved" if not any(
            r["status"] == "unavailable" and "not found" in str(r.get("reason"))
            for r in member_records
        ) else "one or more member models/manifests are unavailable",
    )
    _append_check(
        checks,
        "member_tables_declared_and_readable",
        "passed" if all(r["status"] == "ok" for r in member_records) else "failed",
        "all member method tables are manifest-declared, readable and integrity-checked"
        if all(r["status"] == "ok" for r in member_records)
        else "member input failure(s): "
        + "; ".join(f"{f['member']}: {f['reason']}" for f in member_failures),
        failures=member_failures,
    )

    # --- direction / contrast compatibility -------------------------------
    directions = []
    for rec in member_records:
        d = dict(rec.get("direction") or _direction_info(rec.get("manifest") or {}))
        d["member_key"] = rec["member_key"]
        directions.append(d)
    direction_ok = all(d.get("status") == "ok" for d in directions)
    _append_check(
        checks,
        "effect_direction_verified",
        "passed" if direction_ok else "failed",
        "all member effect directions verified from manifest contrast/coefficient metadata"
        if direction_ok
        else "; ".join(
            f"{d.get('member_key')}: {d.get('status')} ({d.get('reason')})"
            for d in directions
            if d.get("status") != "ok"
        )
        or "effect direction not verified",
        members=[
            {
                "member": d.get("member_key"),
                "status": d.get("status"),
                "reason": d.get("reason"),
                "effect_description": d.get("effect_description"),
                "contrast": d.get("contrast"),
                "coefficient": d.get("coefficient"),
                "limma_effect": d.get("limma_effect"),
            }
            for d in directions
        ],
    )
    contrast_status, contrast_detail, contrast_details = _contrast_compatibility(directions)
    _append_check(
        checks,
        "contrast_orientation_compatible",
        contrast_status,
        contrast_detail,
        details=contrast_details,
    )

    # --- identifier space --------------------------------------------------
    id_status, id_detail, id_details = _identifier_space_compatibility(member_records)
    _append_check(
        checks,
        "gene_identifier_space",
        id_status,
        id_detail,
        details=id_details,
    )

    # --- method comparability ---------------------------------------------
    _append_check(
        checks,
        "method_comparability",
        method_comp["status"],
        method_comp.get("note") or "",
        details=method_comp,
    )
    if method_comp["status"] == "caveat":
        group_warnings.append(
            _warn(
                "method_comparability_caveat",
                method_comp.get("note") or "mixed member methods",
                severity="info",
                details={"methods": method_comp.get("methods"), "labels": method_comp.get("labels")},
            )
        )

    # --- manifest / universe integrity ------------------------------------
    integrity_failures = []
    for rec in member_records:
        gu = rec.get("gene_universe") or {}
        if gu.get("verified") is False:
            integrity_failures.append(
                {"member": rec["member_key"], "reason": gu.get("reason")}
            )
    _append_check(
        checks,
        "manifest_table_integrity",
        "passed" if not integrity_failures else "failed",
        "manifest table sizes and declared gene_universe_hash verified"
        if not integrity_failures
        else "; ".join(f"{x['member']}: {x['reason']}" for x in integrity_failures),
        failures=integrity_failures,
    )

    # --- design/sample fingerprints (recorded, not a refusal gate) --------
    pair_rows = _pair_fingerprint_rows(member_records)
    design_diffs = [p for p in pair_rows if not p["design_match"]]
    sample_diffs = [p for p in pair_rows if not p["samples_match"]]
    universe_diffs = [p for p in pair_rows if not p["gene_universe_match"]]
    _append_check(
        checks,
        "design_and_sample_fingerprints_recorded",
        "passed",
        "member design/sample/gene-universe fingerprints recorded"
        + (
            f"; {len(design_diffs)} pair(s) differ in design fingerprint"
            if design_diffs else "; all pair design fingerprints match"
        )
        + (
            f"; {len(sample_diffs)} pair(s) differ in sample-set membership"
            if sample_diffs else "; all pair sample fingerprints match"
        )
        + (
            f"; {len(universe_diffs)} pair(s) differ in tested-gene universe"
            if universe_diffs else "; all pair gene-universe hashes match"
        ),
        pairs=pair_rows,
    )
    if sample_diffs:
        group_warnings.append(
            _warn(
                "sample_sets_differ",
                "member sample sets differ; model comparison is a specification/subgroup "
                "sensitivity summary, not independent replication",
                severity="info",
                details={"n_pairs_differing": len(sample_diffs)},
            )
        )
    if design_diffs:
        group_warnings.append(
            _warn(
                "design_fingerprints_differ",
                "member model designs/covariates differ (recorded fingerprints); "
                "merged output summarizes sensitivity across these specifications",
                severity="info",
                details={"n_pairs_differing": len(design_diffs)},
            )
        )

    # --- compatibility summary --------------------------------------------
    failed_checks = [c for c in checks if c["status"] == "failed"]
    compatible = not failed_checks
    compatibility_status = "compatible" if compatible else "incompatible"
    compatibility_issues = [
        {"check": c["check"], "detail": c["detail"]} for c in failed_checks
    ]
    compatibility = {
        "status": compatibility_status,
        "required_checks": [
            "member_models_exist",
            "member_methods_inferential",
            "member_tables_declared_and_readable",
            "effect_direction_verified",
            "contrast_orientation_compatible",
            "gene_identifier_space",
            "method_comparability",
            "manifest_table_integrity",
        ],
        "recorded_checks": ["design_and_sample_fingerprints_recorded"],
        "checks": checks,
        "issues": compatibility_issues,
        "method_comparability": method_comp,
        "contrast_orientation": {
            "status": contrast_status,
            "detail": contrast_detail,
            "details": contrast_details,
        },
        "gene_identifier_space": {
            "status": id_status,
            "detail": id_detail,
            "details": id_details,
        },
        "member_fingerprints": {
            r["member_key"]: r.get("fingerprints") for r in member_records
        },
        "pair_fingerprints": pair_rows,
        "fingerprint_algorithm": "sha256",
        "fingerprint_policy": (
            "Design formula/columns/predictors/reference levels, sample-set membership, "
            "tested-gene universe, contrast/effect metadata and manifest/table SHA-256 "
            "are recorded per member; design/sample differences are expected for "
            "covariate/subgroup sensitivity and are not hidden. Contrast orientation, "
            "gene identifier space, inferential manifest-declared tables and method "
            "comparability are required gates."
        ),
    }
    members_public = [_public_member(r) for r in member_records]
    table_issue_counts = {
        "n_duplicate_rows": sum(int(m.get("n_duplicate_rows") or 0) for m in members_public),
        "n_invalid_rows": sum(int(m.get("n_invalid_rows") or 0) for m in members_public),
        "n_missing_values": sum(int(m.get("n_missing_values") or 0) for m in members_public),
        "n_nonfinite_values": sum(int(m.get("n_nonfinite_values") or 0) for m in members_public),
    }
    empty_intersection = {
        "n_genes_union": None,
        "n_genes_intersection": None,
        "n_genes_dropped_intersection": None,
        "dropped_gene_ids": [],
        "dropped_gene_ids_truncated": False,
    }
    counts_empty = {
        "n_rows_output": 0,
        MERGE_STATUS_SAME_SIGN: 0,
        MERGE_STATUS_SIGN_DISAGREEMENT: 0,
        MERGE_STATUS_ZERO: 0,
        MERGE_STATUS_MISSING: 0,
        "n_selected_up": 0,
        "n_selected_down": 0,
        "n_selected_zero": 0,
        "n_selected_missing": 0,
    }

    if group_errors:
        if any(r["status"] == "error" for r in member_records):
            status = "error"
            detail = "member table/manifest integrity or readability error; merge refused"
        else:
            status = "unavailable"
            detail = "one or more member models/methods/tables unavailable; merge refused"
        # Incompatible (descriptive) member is a refusal, not missing input.
        if any(r["status"] == "incompatible" for r in member_records):
            status = "incompatible"
            detail = "member model/method is descriptive/non-inferential; merge refused"
        manifest, manifest_path = _finish_group_manifest(
            out_dir,
            group,
            members_public,
            compatibility,
            [],
            [],
            counts_empty,
            empty_intersection,
            group_warnings,
            status=status,
            status_detail=detail,
            table_written=False,
            extra={
                "table_issue_counts": table_issue_counts,
                "compatibility": compatibility,
            },
        )
        if status == "incompatible":
            group_warnings.append(
                _warn(
                    "compatibility_failed",
                    detail,
                    severity="warning",
                )
            )
        else:
            group_warnings.append(_warn(f"group_{status}", detail, severity="warning"))
        # Rewrite once so appended warning is included in the manifest.
        _write_json(manifest_path, manifest)
        all_warnings.extend(
            {"group": group["id"], **w} for w in manifest.get("warnings") or []
        )
        return manifest, manifest_path

    if not compatible:
        status = "incompatible"
        detail = "compatibility checks failed; merge refused: " + "; ".join(
            f"{c['check']}: {c['detail']}" for c in failed_checks
        )
        group_warnings.append(
            _warn(
                "compatibility_failed",
                detail,
                severity="warning",
                details={"checks": [c["check"] for c in failed_checks]},
            )
        )
        for c in failed_checks:
            group_warnings.append(
                _warn(
                    f"compat_{c['check']}",
                    c["detail"],
                    severity="warning",
                    details={"check": c["check"]},
                )
            )
        manifest, manifest_path = _finish_group_manifest(
            out_dir,
            group,
            members_public,
            compatibility,
            [],
            [],
            counts_empty,
            empty_intersection,
            group_warnings,
            status=status,
            status_detail=detail,
            table_written=False,
        )
        all_warnings.extend(
            {"group": group["id"], **w} for w in manifest.get("warnings") or []
        )
        return manifest, manifest_path

    # --- deterministic merge ----------------------------------------------
    shared_genes, intersection = _merge_genes(member_records)
    cols, rows, counts = _build_table_rows(shared_genes, member_records)
    if not shared_genes:
        status = "empty"
        detail = "no shared genes across all member tables after duplicate/invalid-row handling"
        group_warnings.append(_warn("empty_intersection", detail, severity="info"))
        manifest, manifest_path = _finish_group_manifest(
            out_dir,
            group,
            members_public,
            compatibility,
            cols,
            [],
            counts,
            intersection,
            group_warnings,
            status=status,
            status_detail=detail,
            table_written=True,
            extra={"table_issue_counts": table_issue_counts},
        )
        all_warnings.extend(
            {"group": group["id"], **w} for w in manifest.get("warnings") or []
        )
        return manifest, manifest_path
    status = "ok"
    detail = (
        f"merged {len(shared_genes)} shared genes; "
        f"same_sign={counts[MERGE_STATUS_SAME_SIGN]}, "
        f"sign_disagreement={counts[MERGE_STATUS_SIGN_DISAGREEMENT]}, "
        f"zero_lfc={counts[MERGE_STATUS_ZERO]}, "
        f"missing_value={counts[MERGE_STATUS_MISSING]}"
    )
    manifest, manifest_path = _finish_group_manifest(
        out_dir,
        group,
        members_public,
        compatibility,
        cols,
        rows,
        counts,
        intersection,
        group_warnings,
        status=status,
        status_detail=detail,
        table_written=True,
        extra={"table_issue_counts": table_issue_counts},
    )
    all_warnings.extend(
        {"group": group["id"], **w} for w in manifest.get("warnings") or []
    )
    return manifest, manifest_path


def _aggregate_status(group_manifests):
    statuses = [str(m.get("status")) for m in group_manifests]
    if not statuses:
        return "skipped", "no merged_models groups configured"
    if any(s == "error" for s in statuses):
        return "error", "one or more merged_models groups failed with errors"
    if any(s == "incompatible" for s in statuses):
        if all(s == "incompatible" for s in statuses):
            return "error", "all configured merged_models groups are incompatible"
        return "partial", "some merged_models groups are incompatible and were refused"
    if all(s == "unavailable" for s in statuses):
        return "unavailable", "all configured merged_models groups lack usable member inputs"
    if any(s == "ok" for s in statuses):
        if all(s == "ok" for s in statuses):
            return "ok", "all merged_models groups merged successfully"
        return "partial", "some merged_models groups merged; others empty/unavailable"
    if all(s == "empty" for s in statuses):
        return "empty", "all merged_models groups have no shared genes"
    if any(s == "empty" for s in statuses):
        return "empty", "merged_models groups produced no shared genes"
    return "unavailable", "no usable merged_models group inputs"


def _write_error_aggregate_manifest(out_dir, message, warnings=None):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": STEP_NAME,
        "status": "error",
        "status_detail": str(message),
        "created": _now_iso(),
        "files": [],
        "file_sizes": {},
        "warnings": warnings or [_warn("error", str(message), severity="error")],
        "fallbacks": [],
        "merge_rules": dict(MERGE_RULES),
        "groups": [],
        "n_groups": 0,
        "interpretation": INTERPRETATION_CAVEAT,
    }
    _write_json(out_dir / MANIFEST_FILENAME, manifest)
    return manifest


def generate_merged_models(
    root,
    results_dir="results",
    config=None,
    config_path=None,
    models=None,
    out_dir=None,
):
    """Generate merged-model consensus tables/manifests for configured groups.

    Returns ``(aggregate_manifest, out_dir)``.
    """
    root = Path(root).resolve()
    results = Path(results_dir)
    if not results.is_absolute():
        results = root / results
    results = results.resolve()
    cfg = dict(config) if isinstance(config, dict) else (
        load_config_yaml(config_path) if config_path else {}
    )
    out = Path(out_dir) if out_dir else results / STEP_NAME
    if not out.is_absolute():
        out = root / out
    out = out.resolve()
    _clean_dir(out)

    raw_groups = cfg.get("merged_models")
    if raw_groups is None or raw_groups == []:
        manifest = {
            "schema_version": SCHEMA_VERSION,
            "step": STEP_NAME,
            "status": "skipped",
            "status_detail": (
                "no `merged_models:` configuration entries; step is opt-in"
            ),
            "created": _now_iso(),
            "files": [],
            "file_sizes": {},
            "warnings": [],
            "fallbacks": [],
            "merge_rules": dict(MERGE_RULES),
            "groups": [],
            "n_groups": 0,
            "interpretation": INTERPRETATION_CAVEAT,
        }
        _write_json(out / MANIFEST_FILENAME, manifest)
        return manifest, out

    model_list = models
    if model_list is None:
        model_list = cfg.get("models") if isinstance(cfg.get("models"), list) else None
    configured_models_present = bool(model_list)
    groups, errors = normalize_merged_models_config(
        raw_groups,
        model_list if model_list is not None else cfg.get("models"),
        strict_models=False,
    )
    if errors:
        message = "invalid merged_models configuration: " + "; ".join(errors)
        return _write_error_aggregate_manifest(
            out,
            message,
            warnings=[_warn("invalid_config", message, severity="error")],
        ), out

    all_warnings = []
    group_manifests = []
    group_files = []
    file_sizes = {}
    group_summaries = []
    for group in groups:
        try:
            manifest, manifest_path = _process_group(
                root,
                results,
                out,
                group,
                configured_models_present,
                all_warnings,
            )
        except Exception as exc:
            message = f"group {group.get('id')!r} failed: {exc}"
            warnings = [_warn("exception", message, severity="error")]
            manifest = {
                "schema_version": SCHEMA_VERSION,
                "step": STEP_NAME,
                "id": group.get("id"),
                "status": "error",
                "status_detail": message,
                "created": _now_iso(),
                "files": [],
                "file_sizes": {},
                "warnings": warnings,
                "fallbacks": [],
                "merge_rules": dict(MERGE_RULES),
                "members": [],
                "compatibility": {"status": "incompatible", "checks": [], "issues": []},
                "compatibility_checks": [],
                "interpretation": INTERPRETATION_CAVEAT,
            }
            group_dir = out / str(group.get("id") or "unknown")
            group_dir.mkdir(parents=True, exist_ok=True)
            manifest_path = group_dir / PER_GROUP_MANIFEST_FILENAME
            _write_json(manifest_path, manifest)
            all_warnings.extend(
                {"group": group.get("id"), **w} for w in warnings
            )
        group_manifests.append(manifest)
        group_summaries.append(_summary_row(group["id"], manifest))
        # Register all files relative to the aggregate output dir.
        for rel in manifest.get("files") or []:
            group_rel = f"{group['id']}/{rel}"
            group_files.append(group_rel)
            group_path = out / group_rel
            if group_path.is_file():
                file_sizes[group_rel] = group_path.stat().st_size
        manifest_rel = f"{group['id']}/{PER_GROUP_MANIFEST_FILENAME}"
        group_files.append(manifest_rel)
        if manifest_path.is_file():
            file_sizes[manifest_rel] = manifest_path.stat().st_size

    summary_path = out / SUMMARY_FILENAME
    _write_tsv(summary_path, _summary_columns(), group_summaries)
    group_files.append(SUMMARY_FILENAME)
    file_sizes[SUMMARY_FILENAME] = summary_path.stat().st_size

    status, status_detail = _aggregate_status(group_manifests)
    aggregate = {
        "schema_version": SCHEMA_VERSION,
        "step": STEP_NAME,
        "status": status,
        "status_detail": status_detail,
        "created": _now_iso(),
        "files": sorted(dict.fromkeys(group_files)),
        "file_sizes": file_sizes,
        "warnings": all_warnings,
        "fallbacks": [],
        "merging_methods_supported": list(SUPPORTED_MERGING_METHODS),
        "merge_rules": dict(MERGE_RULES),
        "interpretation": INTERPRETATION_CAVEAT,
        "n_groups": len(group_manifests),
        "n_groups_ok": sum(1 for m in group_manifests if m.get("status") == "ok"),
        "n_groups_incompatible": sum(
            1 for m in group_manifests if m.get("status") == "incompatible"
        ),
        "n_groups_empty": sum(1 for m in group_manifests if m.get("status") == "empty"),
        "groups": [
            {
                "id": m.get("id"),
                "status": m.get("status"),
                "status_detail": m.get("status_detail"),
                "merging_method": m.get("merging_method"),
                "n_members": len(m.get("members") or []),
                "members": [
                    {
                        "member_key": x.get("member_key"),
                        "model": x.get("model"),
                        "method": x.get("method"),
                    }
                    for x in (m.get("members") or [])
                ],
                "compatibility_status": (m.get("compatibility") or {}).get("status"),
                "n_genes_intersection": (m.get("intersection") or {}).get("n_genes_intersection"),
                "n_same_sign": (m.get("counts") or {}).get(MERGE_STATUS_SAME_SIGN),
                "n_sign_disagreement": (m.get("counts") or {}).get(MERGE_STATUS_SIGN_DISAGREEMENT),
                "n_zero_lfc": (m.get("counts") or {}).get(MERGE_STATUS_ZERO),
                "n_missing_value": (m.get("counts") or {}).get(MERGE_STATUS_MISSING),
                "merged_de": (
                    f"{STEP_NAME}/{m.get('id')}/{PER_GROUP_TABLE_FILENAME}"
                    if m.get("files")
                    and PER_GROUP_TABLE_FILENAME in (m.get("files") or [])
                    else None
                ),
                "manifest": f"{STEP_NAME}/{m.get('id')}/{PER_GROUP_MANIFEST_FILENAME}",
                "manifest_sha256": _sha256_file(
                    out / str(m.get("id")) / PER_GROUP_MANIFEST_FILENAME
                ) if (out / str(m.get("id")) / PER_GROUP_MANIFEST_FILENAME).is_file() else None,
                "merged_de_sha256": _sha256_file(
                    out / str(m.get("id")) / PER_GROUP_TABLE_FILENAME
                ) if (out / str(m.get("id")) / PER_GROUP_TABLE_FILENAME).is_file() else None,
            }
            for m in group_manifests
        ],
        "summary_table": f"{STEP_NAME}/{SUMMARY_FILENAME}",
        "summary_rows": group_summaries,
        "config_groups": [
            {
                "id": g["id"],
                "merging_method": g["merging_method"],
                "members": [
                    {
                        "member_key": m["member_key"],
                        "model": m["model_slug"],
                        "model_name": m["model_name"],
                        "method": m["method"],
                    }
                    for m in g["members"]
                ],
            }
            for g in groups
        ],
    }
    _write_json(out / MANIFEST_FILENAME, aggregate)
    return aggregate, out


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Build conservative merged-model consensus DE tables."
    )
    ap.add_argument("--root", required=True)
    ap.add_argument("--results-dir", default="results")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--config", default=None)
    ap.add_argument("--config-b64", default=None)
    ap.add_argument("--models-b64", default=None)
    args = ap.parse_args(argv)
    cfg = None
    if args.config_b64:
        cfg = json.loads(base64.b64decode(args.config_b64).decode("utf-8"))
    elif args.config:
        cfg = load_config_yaml(args.config)
    models = None
    if args.models_b64:
        models = json.loads(base64.b64decode(args.models_b64).decode("utf-8"))
    try:
        manifest, out = generate_merged_models(
            root=args.root,
            results_dir=args.results_dir,
            config=cfg,
            config_path=args.config,
            models=models,
            out_dir=args.out_dir,
        )
    except Exception as exc:
        root = Path(args.root).resolve()
        results = Path(args.results_dir)
        if not results.is_absolute():
            results = root / results
        out = Path(args.out_dir) if args.out_dir else results / STEP_NAME
        if not out.is_absolute():
            out = root / out
        _write_error_aggregate_manifest(
            out, f"{exc.__class__.__name__}: {exc}",
            warnings=[_warn("exception", str(exc), severity="error")],
        )
        print(f"error: merged_models failed: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({
        "step": STEP_NAME,
        "status": manifest.get("status"),
        "status_detail": manifest.get("status_detail"),
        "n_groups": manifest.get("n_groups"),
        "out_dir": str(out),
    }, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
