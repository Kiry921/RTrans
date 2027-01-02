"""One organism-aware analysis plan shared by Snakemake, reports and checks.

The plan resolves the effective organism profile, models, enabled/skipped
steps, step dependencies, inputs, resource versions and expected outputs for
an effective configuration.  It is intentionally independent of Snakemake so
the same logic is used by:

* ``workflow/rules/common.smk`` (DAG construction and target rules),
* ``workflow/rules/reports.smk`` / ``workflow/scripts/report_params.py``,
* ``bin/check_results.py --config`` (expected manifests/reports),
* ``bin/rtrans-params-to-yaml.py`` (configuration conversion), and
* the standalone CLI exported by this module.

Runtime export: rule ``analysis_plan`` writes the canonical
``<results_dir>/analysis_plan.json`` (schema_version: 1).  The converter also
writes an informational conversion snapshot ``<out_dir>/analysis_plan.json``
next to ``config.yaml``; the repository no longer tracks a generated
``config/analysis_plan.json`` (a drift-check fixture lives under
``tests/reference/repo_analysis_plan.json``).  All paths inside
``expected_outputs`` are relative to ``results_dir``; step ``inputs``/``outputs``
are root-relative when possible (absolute if configured outside the project
root).  Hashes of plan text inputs (organism profiles, annotation manifest,
WikiPathways GMT) normalize CRLF/CR line endings to LF so snapshots are
identical on Windows and Linux checkouts.

Skip reason codes:
  * ``not_applicable_for_organism`` - legacy step for ``legacy: false`` profile;
  * ``disabled_by_config``          - explicit/default step flag is false;
  * ``missing_prerequisite``        - enabled flag requires another step/input;
  * ``not_configured``              - opt-in step has no explicit config block
                                      (survival/time_course/batch_sensitivity/
                                      advanced_clustering);
  * ``missing_legacy_parameters``   - legacy Excel-based step skipped because
                                      optional `parameters_file` is not set
                                      (minimal modern-only contract, issue #93);
  * ``not_required``                - resource rule not needed by enabled steps.
"""
from __future__ import annotations

import argparse
import copy
import json
import os
import re
import sys
from pathlib import Path

import yaml

from rtrans_core.hashing import (
    normalized_file_sha256,
    normalized_sha256 as normalized_sha256,
    sha256_file,
)
from rtrans_core.paths import default_project_root, display_path
from correlation_config import (
    correlation_precomputed_paths,
    effective_correlation_raw,
)
from enrichment_summary import normalize_options as _normalize_enrichment_summary_options
from gene_panels import configured_panel_output_files
from bias_diagnostics_metadata import (
    adjustment_enabled as bias_adjustment_enabled,
    resolve_transcript_lengths_path as resolve_bias_transcript_path,
)
from large_dataset import (
    collect_dataset_metrics,
    policy_table as large_dataset_policy_table,
    resolve_large_dataset_state,
)
from model_overrides import (
    resolution_summary as _model_overrides_summary,
    resolve_model_overrides as _resolve_model_overrides,
)
from input_mode import (
    input_mode_metadata,
    mirna_annotation_local_inputs,
    resolve_input_mode,
)
from i18n import resolve_locale as _resolve_input_locale
from step_registry import (
    ENRICHMENT_DBS,
    LEGACY_GLOBAL_STEPS,
    LEGACY_MODEL_STEPS,
    MODERN_DE_STAGE_IDS,
    MODERN_FEATURES,
    MODERN_FEATURES_DEFAULT,
    MIRNA_SKIPPED_ADVANCED_STEP_IDS,
    MIRNA_SKIPPED_MODERN_FEATURES,
    PRESETS,
    PROFILE_DBS,
    PUBLICATION_STEP_OUTPUTS,
    STEP_ORDER,
    config_preset,
    migration_report,
    model_manifest_entries,
    report_entries,
    resolve_step_flags,
    top_manifest_entries,
)

PLAN_SCHEMA_VERSION = 1
PLAN_FILENAME = "analysis_plan.json"

_SKIP_NOT_APPLICABLE = "not_applicable_for_organism"
_SKIP_NOT_APPLICABLE_MODE = "not_applicable_for_input_mode"
_SKIP_ANNOTATION_UNAVAILABLE = "annotation_unavailable_in_mirna_mode"
_SKIP_DISABLED = "disabled_by_config"
_SKIP_PREREQ = "missing_prerequisite"
_SKIP_NOT_CONFIGURED = "not_configured"
_SKIP_MISSING_LEGACY_PARAMETERS = "missing_legacy_parameters"
_SKIP_NOT_REQUIRED = "not_required"
_MIRNA_SKIPPED_MODERN_FEATURES = MIRNA_SKIPPED_MODERN_FEATURES
_MIRNA_SKIPPED_ADVANCED_STEPS = MIRNA_SKIPPED_ADVANCED_STEP_IDS


# ---------------------------------------------------------------------------
# Basic helpers
# ---------------------------------------------------------------------------
def _default_root(root=None):
    return default_project_root(root, __file__)


def deep_merge(base, override):
    """Recursively merge two mappings (override wins)."""
    if override is None:
        return base
    if base is None:
        return override
    if isinstance(base, dict) and isinstance(override, dict):
        out = dict(base)
        for key, value in override.items():
            out[key] = deep_merge(base.get(key), value) if key in base else value
        return out
    return override


def _display_path(path, root):
    """Display an input/output path relative to root when possible."""
    return display_path(path, root)


def _join_posix(base, rel):
    if base is None:
        return rel
    base = str(base).replace("\\", "/").rstrip("/")
    rel = str(rel).replace("\\", "/").lstrip("/")
    if not base:
        return rel
    if base == ".":
        return rel
    return f"{base}/{rel}"


def _file_sha256(path, normalize_newlines=True):
    """SHA-256 of file contents, normalizing text line endings to LF.

    Plan metadata (organism profiles YAML, annotation manifest JSON,
    WikiPathways GMT) must hash identically on Windows/Linux checkouts where
    git's autocrlf yields CRLF or LF working-tree files.  Pass
    ``normalize_newlines=False`` only for binary payloads.
    """
    if not normalize_newlines:
        return sha256_file(path)
    return normalized_file_sha256(path)


# ---------------------------------------------------------------------------
# Organism profiles
# ---------------------------------------------------------------------------
def organism_profiles_path(root):
    """Return the active profile file (config/organisms.yaml wins if present)."""
    root = Path(root)
    custom = root / "config" / "organisms.yaml"
    if custom.exists():
        return custom
    return root / "workflow" / "organisms.yaml"


def load_organism_profiles(root):
    """Load the profiles mapping from the active organisms YAML file."""
    path = organism_profiles_path(root)
    if not path.exists():
        raise ValueError(
            f"Organism profiles file not found: {path} "
            "(expected workflow/organisms.yaml or config/organisms.yaml)"
        )
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    if not isinstance(data, dict):
        raise ValueError(f"Organism profiles file {path} must contain a YAML mapping")
    profiles = data.get("profiles", data)
    if not isinstance(profiles, dict):
        raise ValueError(f"Organism profiles in {path} must be a mapping")
    return profiles


def find_profile_key(profiles, key):
    """Resolve profile key by direct name, alias or organism code."""
    if not key:
        return None
    k = str(key).strip().lower()
    if k in profiles:
        return k
    for name, prof in profiles.items():
        if not isinstance(prof, dict):
            continue
        aliases = [name] + [str(a) for a in (prof.get("aliases") or [])]
        if k in [a.strip().lower() for a in aliases]:
            return name
    for name, prof in profiles.items():
        if isinstance(prof, dict) and str(prof.get("code", "")).strip().lower() == k:
            return name
    return None


def resolve_organism_profile(cfg, root, allow_unresolved=False):
    """Resolve the effective organism profile for cfg.

    Explicit organism profiles/aliases/codes must exist; no silent fallback to
    species.  With allow_unresolved=True (used only by standalone checks on
    partial configs without organism/species) a clear unresolved placeholder
    profile is returned instead of raising.
    """
    cfg = cfg if isinstance(cfg, dict) else {}
    profiles = load_organism_profiles(root)
    known = ", ".join(sorted(profiles))
    org_cfg = cfg.get("organism")
    key = None
    override = {}
    if isinstance(org_cfg, str):
        key = org_cfg.strip() or None
    elif isinstance(org_cfg, dict):
        override = dict(org_cfg)
        raw_key = override.get("profile") or override.get("extends") or override.get("code")
        key = str(raw_key).strip() if raw_key is not None else None
        if not key:
            raise ValueError(
                "`organism` mapping must define `profile` (or `extends`); got keys: {}".format(
                    ", ".join(sorted(override))
                )
            )
    elif org_cfg is not None:
        raise ValueError("`organism` must be a profile name or a mapping with `profile`")

    if key:
        matched = find_profile_key(profiles, key)
        if not matched:
            raise ValueError(
                f"Explicit organism profile {key!r} is not defined in "
                f"workflow/organisms.yaml. Known profiles: {known}."
            )
    else:
        species = cfg.get("species")
        species_key = str(species).strip() if species is not None else ""
        if not species_key:
            if allow_unresolved:
                return {
                    "profile_key": None,
                    "code": None,
                    "name": "",
                    "kingdom": None,
                    "legacy": True,
                    "unresolved": True,
                }
            raise ValueError(
                "Cannot resolve organism profile: neither `organism` nor `species` is set. "
                f"Known profiles: {known}."
            )
        matched = find_profile_key(profiles, species_key)
        if not matched:
            raise ValueError(
                f"Cannot resolve organism profile for species={species!r}. "
                f"Known profiles: {known}. Set `organism:` in config/config.yaml or add a "
                "profile to workflow/organisms.yaml."
            )

    prof = copy.deepcopy(profiles.get(matched) or {})
    if override:
        prof = deep_merge(
            prof,
            {k: v for k, v in override.items() if k not in ("profile", "extends")},
        )
    prof["profile_key"] = matched
    if not prof.get("code"):
        prof["code"] = matched
    prof["code"] = str(prof["code"]).lower()
    return prof


def resolve_modern_features(cfg, input_mode="mrna"):
    md = cfg.get("modern_de", {}) if isinstance(cfg.get("modern_de"), dict) else {}
    feats = md.get("features", MODERN_FEATURES_DEFAULT)
    if isinstance(feats, str):
        feats = [f.strip() for f in feats.split(",") if f.strip()]
    feats = list(feats or [])
    resolved = [f for f in MODERN_FEATURES if f in feats]
    if str(input_mode).lower() == "mirna":
        resolved = [f for f in resolved if f not in _MIRNA_SKIPPED_MODERN_FEATURES]
    return resolved


def resolve_modern_gene_sets(cfg, profile, input_mode="mrna"):
    """Effective gene set collections for modern DE (organism-aware).

    miRNA mode returns no mRNA-specific gene-set collections (GO/KEGG/MSigDB
    gene sets are explicitly skipped/not applicable; see plan input_mode and
    modern_de skipped_features).
    """
    if str(input_mode).lower() == "mirna":
        return []
    md = cfg.get("modern_de", {}) if isinstance(cfg.get("modern_de"), dict) else {}
    gs = md.get("gene_sets", ["H"])
    if isinstance(gs, str):
        gs = [g.strip() for g in gs.split(",") if g.strip()]
    gs = list(gs or [])
    if not bool(profile.get("msigdb", False)):
        # MSigDB is only applicable to animal model organisms; plants/fungi/
        # yeast/custom use the profile's cached collections.
        if gs and not set(gs).issubset({"H"}):
            return [str(g) for g in gs]
        prof_gs = profile.get("gene_sets", []) or []
        return [str(g) for g in prof_gs]
    return [str(g) for g in gs]


def resolve_models(cfg):
    models = []
    for m in cfg.get("models", []) or []:
        if not isinstance(m, dict):
            continue
        entry = {"name": str(m.get("name", "")), "slug": str(m.get("slug", ""))}
        for key in ("formula", "coefficient", "contrast", "reference_levels", "paired"):
            if key in m and m[key] is not None:
                entry[key] = copy.deepcopy(m[key])
        corr = effective_correlation_raw(cfg, m)
        if corr is not None:
            entry["correlation"] = copy.deepcopy(corr)
        models.append(entry)
    return models


# ---------------------------------------------------------------------------
# Step flags
# ---------------------------------------------------------------------------
def _flag_mapping(cfg):
    """Resolve all step flags from the shared registry (explicit > preset > default)."""
    return resolve_step_flags(cfg)


def _profile_source_info(root, resolved):
    path = organism_profiles_path(root)
    info = {
        "path": _display_path(path, root),
        "sha256": _file_sha256(path) if path.exists() else None,
        "resolved": bool(resolved),
    }
    return info


def custom_annotation_local_inputs(profile, root):
    """Local files declared by custom gene sets / id mappings (issue #28).

    Includes go_annotation annotation/descriptions files (issue #83). URLs are
    resolved/cached by the R step, but local paths must be real declared
    Snakemake inputs so editing them triggers regeneration.  Returns absolute
    Path objects in declaration order (deduplicated).
    """
    out = []
    seen = set()
    root = Path(root)

    def _entries(value):
        if isinstance(value, list):
            return [x for x in value if isinstance(x, dict)]
        if isinstance(value, dict):
            return [value]
        return []

    def _add(value):
        if not isinstance(value, str):
            return
        s = value.strip()
        if not s or re.match(r"^https?://", s, re.I):
            return
        p = Path(s)
        if not p.is_absolute():
            p = root / p
        key = str(p)
        if key not in seen:
            seen.add(key)
            out.append(p)

    def _add_ref(value):
        """Add a local path from a string path/URL or {path|url} mapping."""
        if isinstance(value, dict):
            _add(value.get("path"))
        else:
            _add(value)

    if not isinstance(profile, dict):
        return out
    for ent in _entries(profile.get("custom_gene_sets")):
        _add(ent.get("path"))
        _add_ref(ent.get("annotation"))
        _add_ref(ent.get("descriptions"))
        _add_ref(ent.get("description"))
    for ent in _entries(profile.get("id_mappings") or profile.get("id_mapping")):
        _add(ent.get("path"))
        if str(ent.get("method") or "").strip().lower() == "diamond":
            _add(ent.get("query_fasta"))
            _add(ent.get("subject_fasta"))
    return out


def annotation_pin_local_inputs(profile, root):
    """Local files referenced by profile pins/local annotation sources (#37).

    Includes ensembl.local_path and a local annotation_tsv (string or mapping)
    so editing them triggers annotation_resources regeneration. URLs are skipped.
    """
    out = []
    seen = set()
    root = Path(root)

    def _add(value):
        if not isinstance(value, str):
            return
        s = value.strip()
        if not s or re.match(r"^https?://", s, re.I):
            return
        p = Path(s)
        if not p.is_absolute():
            p = root / p
        key = str(p)
        if key not in seen:
            seen.add(key)
            out.append(p)

    if not isinstance(profile, dict):
        return out
    ens = profile.get("ensembl")
    if isinstance(ens, dict):
        _add(ens.get("local_path"))
    ann_tsv = profile.get("annotation_tsv")
    if isinstance(ann_tsv, dict):
        _add(ann_tsv.get("path"))
        _add(ann_tsv.get("url"))
    else:
        _add(ann_tsv)
    return out


def _annotation_resource_info(cfg, root, profile):
    code = profile.get("code")
    rel = _join_posix("resources/annotation_cache", f"{code}/annotation.manifest.json") if code else None
    path = Path(root) / rel if rel else None
    info = {
        "step": "annotation_resources",
        "path": rel,
        "exists": bool(path and path.exists()),
        "sha256": None,
        "manifest": None,
    }
    if path and path.exists():
        try:
            info["sha256"] = _file_sha256(path)
            info["manifest"] = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            info["sha256"] = None
    source_fields = [
        "ensembl", "orgdb", "go_gaf", "go_tsv", "ko_tsv", "kegg",
        "plant_reactome", "plaza", "functional_source", "wikipathways",
        "gene_sets", "special_sets", "msigdb", "msigdb_species",
        "taxid", "go_quickgo_taxid", "custom_gene_sets", "id_mappings",
        "id_mapping", "pins", "annotation_tsv", "annotation_tsv_sha256",
        "go_quickgo_sha256", "mirna_annotation",
    ]
    info["expected_profile_sources"] = {
        k: copy.deepcopy(profile[k]) for k in source_fields if k in profile
    }
    return info


def _wikipathways_gmt_path(cfg, root):
    wp = cfg.get("wikipathways", {}) if isinstance(cfg.get("wikipathways"), dict) else {}
    gmt = wp.get("gmt_file", "resources/wikipathways/wikipathways-current.gmt")
    p = Path(str(gmt))
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _wikipathways_resource_info(cfg, root):
    gmt = _wikipathways_gmt_path(cfg, root)
    meta = Path(str(gmt) + ".meta.json")
    info = {
        "gmt_file": _display_path(gmt, root),
        "exists": gmt.exists(),
        "sha256": _file_sha256(gmt) if gmt.exists() and gmt.is_file() else None,
        "meta_file": _display_path(meta, root),
        "meta_exists": meta.exists(),
        "meta": None,
    }
    if meta.exists():
        try:
            info["meta"] = json.loads(meta.read_text(encoding="utf-8"))
        except Exception:
            info["meta"] = None
    return info


def _consistency_info(cfg):
    cons = cfg.get("consistency")
    if not isinstance(cons, dict):
        return {"source": "config.consistency", "present": False}
    out = copy.deepcopy(cons)
    out["source"] = "config.consistency"
    out["present"] = True
    return out


# ---------------------------------------------------------------------------
# Plan construction
# ---------------------------------------------------------------------------
def _skip(code, detail):
    return {"code": code, "detail": detail}


def build_analysis_plan(cfg, root=None, profile=None, allow_unresolved_organism=False):
    """Build the shared organism-aware analysis plan for an effective config."""
    root = _default_root(root)
    cfg = cfg if isinstance(cfg, dict) else {}
    if profile is None:
        profile = resolve_organism_profile(
            cfg, root, allow_unresolved=allow_unresolved_organism
        )
    else:
        profile = copy.deepcopy(profile)

    legacy_profile = bool(profile.get("legacy", True))
    try:
        input_locale = _resolve_input_locale(cfg)
    except Exception:
        input_locale = "en"
    input_resolution = resolve_input_mode(
        cfg, root, profile=profile, locale=input_locale
    )
    if input_resolution.get("errors"):
        raise ValueError(
            "Invalid input mode configuration: "
            + "; ".join(str(e) for e in input_resolution["errors"])
        )
    input_mode = input_resolution.get("mode") or "mrna"
    input_mode_meta = input_mode_metadata(input_resolution, compact=False)
    mirna_mode = input_mode == "mirna"
    annotation_cfg = input_resolution.get("annotation") or {}
    mirna_annotation_available = bool(
        annotation_cfg.get("configured")
        and annotation_cfg.get("status") != "invalid"
    ) or bool(profile.get("annotation_tsv"))
    legacy_applicable = legacy_profile and not mirna_mode
    legacy_parameters_configured = (
        isinstance(cfg.get("parameters_file"), str)
        and bool(str(cfg.get("parameters_file")).strip())
    )
    profile_key = profile.get("profile_key")
    profile_label = profile_key or profile.get("code") or "?"
    models = resolve_models(cfg)
    slugs = [m["slug"] for m in models]
    model_overrides_resolution = _resolve_model_overrides(
        cfg, profile=profile, strict=True
    )
    model_overrides_meta = _model_overrides_summary(
        model_overrides_resolution, include_whitelist=True
    )
    results_dir = str(cfg.get("results_dir", "results") or "results")
    log_dir = str(cfg.get("log_dir", "logs") or "logs")

    preset_name = config_preset(cfg)
    migration = migration_report(cfg)
    flags = _flag_mapping(cfg)
    for _sid in MODERN_DE_STAGE_IDS:
        flags[_sid] = flags["modern_de"]
    enabled = {}
    skip_reasons = {}

    legacy_step_ids = list(LEGACY_GLOBAL_STEPS) + list(LEGACY_MODEL_STEPS)
    for db in ENRICHMENT_DBS:
        for kind in ("classic", "trends"):
            legacy_step_ids.append(f"enrichment_{db}_{kind}")
    legacy_step_ids.append("enrichment_topgo")
    for db in PROFILE_DBS:
        legacy_step_ids.append(f"profile_{db}")

    for sid in legacy_step_ids:
        flag_path, flag_val, flag_src = flags[sid]
        if mirna_mode:
            enabled[sid] = False
            detail = (
                "miRNA mode: legacy gene-centric study pipeline (Excel parameters/"
                "biomaRt annotation/legacy DE/enrichment/profiles) is not applicable; "
                f"input_mode={input_mode} ({input_resolution.get('source')})"
            )
            if flag_src == "config" and flag_val:
                detail += f"; explicit {flag_path}=true is ignored"
            skip_reasons[sid] = _skip(_SKIP_NOT_APPLICABLE_MODE, detail)
        elif not legacy_applicable:
            enabled[sid] = False
            detail = (
                f"not applicable for organism '{profile_label}' "
                f"(code={profile.get('code')!r}, legacy=false)"
            )
            if flag_src == "config" and flag_val:
                detail += f"; explicit {flag_path}=true is ignored"
            skip_reasons[sid] = _skip(_SKIP_NOT_APPLICABLE, detail)
        elif not flag_val:
            enabled[sid] = False
            skip_reasons[sid] = _skip(
                _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
            )
        elif not legacy_parameters_configured:
            enabled[sid] = False
            detail = (
                "legacy Excel-based step is skipped because optional "
                "`parameters_file` is not configured; modern_de computes CPMs "
                "from raw counts and does not require the legacy workbook"
            )
            if flag_src == "config" and flag_val:
                detail += f"; explicit {flag_path}=true is ignored"
            skip_reasons[sid] = _skip(_SKIP_MISSING_LEGACY_PARAMETERS, detail)
        else:
            enabled[sid] = True

    # Steps that read the legacy DE manifest require an enabled `de` step.
    for sid in legacy_step_ids:
        if sid in ("prepare", "de"):
            continue
        if enabled.get(sid) and not enabled.get("de"):
            enabled[sid] = False
            skip_reasons[sid] = _skip(
                _SKIP_PREREQ, "requires enabled step `de` (steps.de=false)"
            )

    # modern_de
    flag_path, flag_val, flag_src = flags["modern_de"]
    if flag_val:
        enabled["modern_de"] = True
    else:
        enabled["modern_de"] = False
        skip_reasons["modern_de"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    # modern_de stages share the modern_de enable flag and are only disabled
    # when modern_de itself is disabled by config.
    for _sid in MODERN_DE_STAGE_IDS:
        if enabled["modern_de"]:
            enabled[_sid] = True
        else:
            enabled[_sid] = False
            skip_reasons[_sid] = _skip(
                _SKIP_DISABLED, skip_reasons["modern_de"]["detail"]
            )

    # de_comparison depends on modern_de (reads declared DE tables only)
    flag_path, flag_val, flag_src = flags["de_comparison"]
    if not flag_val:
        enabled["de_comparison"] = False
        skip_reasons["de_comparison"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif not enabled["modern_de"]:
        enabled["de_comparison"] = False
        skip_reasons["de_comparison"] = _skip(
            _SKIP_PREREQ,
            "requires enabled step `modern_de` (steps.modern_de=false)",
        )
    else:
        enabled["de_comparison"] = True

    # de_excel depends on modern_de (active-manifest-only Python/xlsxwriter
    # workbooks; no R dependency). steps.de_excel controls both the per-model
    # and joint workbooks.
    flag_path, flag_val, flag_src = flags["de_excel"]
    if not flag_val:
        enabled["de_excel"] = False
        skip_reasons["de_excel"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif not enabled["modern_de"]:
        enabled["de_excel"] = False
        skip_reasons["de_excel"] = _skip(
            _SKIP_PREREQ,
            "requires enabled step `modern_de` (steps.modern_de=false)",
        )
    else:
        enabled["de_excel"] = True

    # enrichplot_viz depends on modern_de (inputs come from its manifest only)
    flag_path, flag_val, flag_src = flags["enrichplot_viz"]
    if mirna_mode:
        enabled["enrichplot_viz"] = False
        skip_reasons["enrichplot_viz"] = _skip(
            _SKIP_NOT_APPLICABLE_MODE,
            "miRNA mode: gene-set enrichment visualisations are not applicable "
            "(mRNA GO/KEGG/MSigDB gene sets are skipped; direct miRNA GO "
            "enrichment is not assumed)",
        )
    elif not flag_val:
        enabled["enrichplot_viz"] = False
        skip_reasons["enrichplot_viz"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif not enabled["modern_de"]:
        enabled["enrichplot_viz"] = False
        skip_reasons["enrichplot_viz"] = _skip(
            _SKIP_PREREQ,
            "requires enabled step `modern_de` (steps.modern_de=false)",
        )
    else:
        enabled["enrichplot_viz"] = True

    # enrichment_summary (opt-in multiple named custom GO/gene-set profiles and
    # cross-model summary tables; issue #85). Requires an explicit
    # `enrichment_summary:` block with a non-empty named sets list.
    es_raw = cfg.get("enrichment_summary")
    has_es_cfg = isinstance(es_raw, dict) and bool(es_raw)
    es_normalized = None
    es_norm_errors: list[str] = []
    if has_es_cfg:
        es_normalized, es_norm_errors = _normalize_enrichment_summary_options(
            es_raw, models=resolve_models(cfg)
        )
    flag_path, flag_val, flag_src = flags["enrichment_summary"]
    if flag_src == "config" and not flag_val:
        enabled["enrichment_summary"] = False
        skip_reasons["enrichment_summary"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_es_cfg:
        if es_normalized is not None and es_normalized.get("sets") and not es_norm_errors:
            if not enabled["modern_de"]:
                enabled["enrichment_summary"] = False
                skip_reasons["enrichment_summary"] = _skip(
                    _SKIP_PREREQ,
                    "requires enabled step `modern_de` (steps.modern_de=false)",
                )
            else:
                enabled["enrichment_summary"] = True
        else:
            enabled["enrichment_summary"] = False
            detail = "; ".join(es_norm_errors) or "block has no configured sets"
            skip_reasons["enrichment_summary"] = _skip(
                _SKIP_NOT_CONFIGURED,
                f"invalid `enrichment_summary` configuration: {detail}",
            )
    else:
        enabled["enrichment_summary"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.enrichment_summary=true requires an explicit "
                "`enrichment_summary:` configuration block with a non-empty `sets` list"
            )
        else:
            detail = (
                "no `enrichment_summary:` configuration block; multiple named "
                "gene-set profiles/summary tables are opt-in"
            )
        skip_reasons["enrichment_summary"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # cross_model (global study-wide comparison across all configured models;
    # reads only the active modern_de manifests declared by the plan)
    flag_path, flag_val, flag_src = flags["cross_model"]
    if not flag_val:
        enabled["cross_model"] = False
        skip_reasons["cross_model"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif not enabled["modern_de"]:
        enabled["cross_model"] = False
        skip_reasons["cross_model"] = _skip(
            _SKIP_PREREQ,
            "requires enabled step `modern_de` (steps.modern_de=false)",
        )
    else:
        enabled["cross_model"] = True

    # merged_models (opt-in declarative conservative consensus across
    # compatible DE models; issue #82).  Requires an explicit `merged_models:`
    # list and enabled modern_de; never inferred/enabled implicitly.
    flag_path, flag_val, flag_src = flags["merged_models"]
    merged_cfg = cfg.get("merged_models")
    has_merged_cfg = isinstance(merged_cfg, list) and bool(merged_cfg)
    if flag_src == "config" and not flag_val:
        enabled["merged_models"] = False
        skip_reasons["merged_models"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_merged_cfg and not enabled["modern_de"]:
        enabled["merged_models"] = False
        skip_reasons["merged_models"] = _skip(
            _SKIP_PREREQ,
            "requires enabled step `modern_de` (steps.modern_de=false)",
        )
    elif has_merged_cfg:
        enabled["merged_models"] = True
    else:
        enabled["merged_models"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.merged_models=true requires an explicit `merged_models:` "
                "configuration list (id + members with model and method)"
            )
        else:
            detail = (
                "no `merged_models:` configuration list; conservative merged-model "
                "consensus is opt-in and never inferred automatically"
            )
        skip_reasons["merged_models"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # peaks_de (issue #89: standalone opt-in peak-level DE with peak-to-gene
    # aggregation).  Requires an explicit `peaks_de:` block with peak_table and
    # gtf; never inferred/enabled implicitly and independent of RNA-seq steps.
    flag_path, flag_val, flag_src = flags["peaks_de"]
    peaks_cfg = cfg.get("peaks_de") if isinstance(cfg.get("peaks_de"), dict) else None
    peaks_block_enabled = (
        peaks_cfg.get("enabled") if isinstance(peaks_cfg, dict) else None
    )
    has_peaks_cfg = bool(
        isinstance(peaks_cfg, dict)
        and isinstance(peaks_cfg.get("peak_table"), str)
        and peaks_cfg.get("peak_table").strip()
        and isinstance(peaks_cfg.get("gtf"), str)
        and peaks_cfg.get("gtf").strip()
    )
    if flag_src == "config" and not flag_val:
        enabled["peaks_de"] = False
        skip_reasons["peaks_de"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif (
        flag_src != "config"
        and isinstance(peaks_block_enabled, bool)
        and not peaks_block_enabled
    ):
        enabled["peaks_de"] = False
        skip_reasons["peaks_de"] = _skip(
            _SKIP_DISABLED,
            f"peaks_de.enabled=false ({flag_src})",
        )
    elif has_peaks_cfg:
        enabled["peaks_de"] = True
    else:
        enabled["peaks_de"] = False
        if (flag_src == "config" and flag_val) or peaks_block_enabled is True:
            detail = (
                "steps.peaks_de=true requires an explicit `peaks_de:` configuration "
                "block with `peak_table` and `gtf`"
            )
        else:
            detail = (
                "no `peaks_de:` configuration (peak_table and gtf); peak-level DE is "
                "opt-in and never inferred automatically"
            )
        skip_reasons["peaks_de"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # gene_families (external gene-family sources + normalized membership
    # tables; reads cached external sources/annotation cache; independent of
    # modern_de but requires the annotation cache)
    flag_path, flag_val, flag_src = flags["gene_families"]
    if mirna_mode:
        enabled["gene_families"] = False
        skip_reasons["gene_families"] = _skip(
            _SKIP_NOT_APPLICABLE_MODE,
            "miRNA mode: protein-family/orthology gene-family resources are "
            "mRNA-specific and not applicable to small-RNA feature IDs",
        )
    elif not flag_val:
        enabled["gene_families"] = False
        skip_reasons["gene_families"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    else:
        enabled["gene_families"] = True

    # gene_lookup (global experiment-wide gene lookup/detail view; reads only
    # active modern_de manifests + optional de_comparison/WGCNA/annotation data)
    flag_path, flag_val, flag_src = flags["gene_lookup"]
    if not flag_val:
        enabled["gene_lookup"] = False
        skip_reasons["gene_lookup"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif not enabled["modern_de"]:
        enabled["gene_lookup"] = False
        skip_reasons["gene_lookup"] = _skip(
            _SKIP_PREREQ,
            "requires enabled step `modern_de` (steps.modern_de=false)",
        )
    else:
        enabled["gene_lookup"] = True

    # gene_panels (opt-in thematic Excel panels; reads manifest-declared
    # modern_de/enrichplot/gene_families outputs + annotation cache)
    flag_path, flag_val, flag_src = flags["gene_panels"]
    gp_cfg_obj = cfg.get("gene_panels") if isinstance(cfg.get("gene_panels"), dict) else {}
    gp_cfg_enabled = gp_cfg_obj.get("enabled")
    if flag_src != "config" and isinstance(gp_cfg_enabled, bool):
        gp_flag_val = gp_cfg_enabled
        gp_flag_src = "gene_panels.enabled"
    else:
        gp_flag_val = flag_val
        gp_flag_src = flag_src
    if mirna_mode:
        enabled["gene_panels"] = False
        skip_reasons["gene_panels"] = _skip(
            _SKIP_NOT_APPLICABLE_MODE,
            "miRNA mode: mRNA-specific gene-family/panel exports are not applicable",
        )
    elif not gp_flag_val:
        enabled["gene_panels"] = False
        skip_reasons["gene_panels"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({gp_flag_src})"
        )
    elif not enabled["modern_de"]:
        enabled["gene_panels"] = False
        skip_reasons["gene_panels"] = _skip(
            _SKIP_PREREQ,
            "requires enabled step `modern_de` (steps.modern_de=false)",
        )
    else:
        enabled["gene_panels"] = True

    # Advanced opt-in interpretation steps (all require modern_de; annotation/
    # family dependencies are added below when enabled).
    advanced_step_ids = (
        "de_uncertainty", "enrichment_modules", "pathway_activity_de",
        "plant_annotation", "regulator_activity", "contrast_meta",
        "robustness", "isoform_dtu", "external_validation",
        "reporting_checklist",
    )
    for sid in advanced_step_ids:
        flag_path, flag_val, flag_src = flags[sid]
        if mirna_mode and sid in _MIRNA_SKIPPED_ADVANCED_STEPS:
            enabled[sid] = False
            skip_reasons[sid] = _skip(
                _SKIP_NOT_APPLICABLE_MODE,
                f"miRNA mode: {sid} relies on mRNA gene annotation/pathways/"
                "orthology/gene sets and is not applicable to small-RNA features",
            )
        elif not flag_val:
            enabled[sid] = False
            skip_reasons[sid] = _skip(
                _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
            )
        elif not enabled["modern_de"]:
            enabled[sid] = False
            skip_reasons[sid] = _skip(
                _SKIP_PREREQ,
                "requires enabled step `modern_de` (steps.modern_de=false)",
            )
        else:
            enabled[sid] = True

    # overview (unified offline entry point results/index.html + findings and
    # family views; reads only active manifest-declared outputs)
    flag_path, flag_val, flag_src = flags["overview"]
    if flag_val:
        enabled["overview"] = True
    else:
        enabled["overview"] = False
        skip_reasons["overview"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )

    # reports
    flag_path, flag_val, flag_src = flags["reports"]
    if flag_val:
        enabled["reports"] = True
    else:
        enabled["reports"] = False
        skip_reasons["reports"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )

    # dashboard (offline interactive HTML dashboard over declared active
    # outputs; independent of Quarto/reports and of modern_de being enabled)
    flag_path, flag_val, flag_src = flags["dashboard"]
    if flag_val:
        enabled["dashboard"] = True
    else:
        enabled["dashboard"] = False
        skip_reasons["dashboard"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )

    # annotation_coverage (organism-independent annotation/mapping quality report)
    flag_path, flag_val, flag_src = flags["annotation_coverage"]
    if mirna_mode:
        enabled["annotation_coverage"] = False
        skip_reasons["annotation_coverage"] = _skip(
            _SKIP_NOT_APPLICABLE_MODE,
            "miRNA mode: mRNA annotation coverage/identifier-mapping report "
            "(biomaRt/Ensembl/OrgDb/GO/gene sets) is not applicable; miRNA "
            "annotation source/provenance is recorded in analysis_plan.json and "
            "annotation.manifest.json",
        )
    elif flag_val:
        enabled["annotation_coverage"] = True
    else:
        enabled["annotation_coverage"] = False
        skip_reasons["annotation_coverage"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )

    # qc (experiment QC and model design diagnostics)
    flag_path, flag_val, flag_src = flags["qc"]
    if flag_val:
        enabled["qc"] = True
    else:
        enabled["qc"] = False
        skip_reasons["qc"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )

    # survival (opt-in explicit time-to-event module; issue #24).  Requires an
    # explicit `survival:` block; never inferred from follow-up columns.
    flag_path, flag_val, flag_src = flags["survival"]
    survival_cfg = cfg.get("survival")
    has_survival_cfg = isinstance(survival_cfg, dict) and bool(survival_cfg)
    if flag_src == "config" and not flag_val:
        enabled["survival"] = False
        skip_reasons["survival"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_survival_cfg:
        enabled["survival"] = True
    else:
        enabled["survival"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.survival=true requires an explicit `survival:` "
                "configuration block (time_column, time_unit, event_column, "
                "event_codes, censor_codes)"
            )
        else:
            detail = (
                "no `survival:` configuration block; time-to-event analysis is "
                "opt-in and never inferred from follow-up columns"
            )
        skip_reasons["survival"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # time_course (opt-in explicit longitudinal/time-course module; issue #23).
    # Requires an explicit `time_course:` block; never inferred from a column
    # named "time" or from paired metadata alone.
    flag_path, flag_val, flag_src = flags["time_course"]
    time_course_cfg = cfg.get("time_course")
    has_time_course_cfg = isinstance(time_course_cfg, dict) and bool(time_course_cfg)
    if flag_src == "config" and not flag_val:
        enabled["time_course"] = False
        skip_reasons["time_course"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_time_course_cfg:
        enabled["time_course"] = True
    else:
        enabled["time_course"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.time_course=true requires an explicit `time_course:` "
                "configuration block (time_column, time_unit, ...)"
            )
        else:
            detail = (
                "no `time_course:` configuration block; longitudinal analysis is "
                "opt-in and never inferred from sample columns or paired metadata"
            )
        skip_reasons["time_course"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # batch_sensitivity (opt-in explicit batch-effect modelling and sensitivity
    # workflow; issue #45).  Requires an explicit `batch_sensitivity:` block;
    # known batch columns/surrogates are never inferred or applied automatically.
    flag_path, flag_val, flag_src = flags["batch_sensitivity"]
    batch_cfg = cfg.get("batch_sensitivity")
    has_batch_cfg = isinstance(batch_cfg, dict) and bool(batch_cfg)
    if flag_src == "config" and not flag_val:
        enabled["batch_sensitivity"] = False
        skip_reasons["batch_sensitivity"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_batch_cfg:
        enabled["batch_sensitivity"] = True
    else:
        enabled["batch_sensitivity"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.batch_sensitivity=true requires an explicit `batch_sensitivity:` "
                "configuration block (effect, batch_columns and/or guarded surrogates)"
            )
        else:
            detail = (
                "no `batch_sensitivity:` configuration block; batch-effect modelling "
                "and sensitivity analysis is opt-in and never inferred automatically"
            )
        skip_reasons["batch_sensitivity"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # advanced_clustering (opt-in advanced sample clustering with bootstrap
    # branch support and deterministic automatic parameter selection; #84).
    # Requires an explicit `advanced_clustering:` configuration block.
    flag_path, flag_val, flag_src = flags["advanced_clustering"]
    ac_cfg = cfg.get("advanced_clustering")
    has_ac_cfg = isinstance(ac_cfg, dict)
    if flag_src == "config" and not flag_val:
        enabled["advanced_clustering"] = False
        skip_reasons["advanced_clustering"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_ac_cfg:
        enabled["advanced_clustering"] = True
    else:
        enabled["advanced_clustering"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.advanced_clustering=true requires an explicit "
                "`advanced_clustering:` configuration block"
            )
        else:
            detail = (
                "no `advanced_clustering:` configuration block; advanced sample "
                "clustering is opt-in and default QC/DE inference is unchanged"
            )
        skip_reasons["advanced_clustering"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # unwanted_variation (opt-in explicit unwanted-variation factor correction
    # and diagnostics workflow; issue #81).  Requires an explicit
    # `unwanted_variation:` block with a factors TSV; factors are never
    # inferred and canonical counts/default DE are never modified.
    flag_path, flag_val, flag_src = flags["unwanted_variation"]
    uv_cfg = cfg.get("unwanted_variation")
    has_uv_cfg = isinstance(uv_cfg, dict) and bool(uv_cfg)
    if flag_src == "config" and not flag_val:
        enabled["unwanted_variation"] = False
        skip_reasons["unwanted_variation"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_uv_cfg:
        enabled["unwanted_variation"] = True
    else:
        enabled["unwanted_variation"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.unwanted_variation=true requires an explicit "
                "`unwanted_variation:` configuration block (factors_file and "
                "correction options)"
            )
        else:
            detail = (
                "no `unwanted_variation:` configuration block; unwanted-variation "
                "factor correction is opt-in and never inferred automatically"
            )
        skip_reasons["unwanted_variation"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # bias_diagnostics (opt-in transcript-length/expression-level bias
    # diagnostics and optional isolated LogFC adjustment; issue #87).
    flag_path, flag_val, flag_src = flags["bias_diagnostics"]
    bias_cfg = cfg.get("bias_diagnostics")
    has_bias_cfg = isinstance(bias_cfg, dict) and bool(bias_cfg)
    if flag_src == "config" and not flag_val:
        enabled["bias_diagnostics"] = False
        skip_reasons["bias_diagnostics"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif has_bias_cfg:
        enabled["bias_diagnostics"] = True
    else:
        enabled["bias_diagnostics"] = False
        if flag_src == "config" and flag_val:
            detail = (
                "steps.bias_diagnostics=true requires an explicit `bias_diagnostics:` "
                "configuration block (transcript_lengths table and diagnostics)"
            )
        else:
            detail = (
                "no `bias_diagnostics:` configuration block; transcript-length/"
                "expression-level bias diagnostics are opt-in and never inferred "
                "automatically"
            )
        skip_reasons["bias_diagnostics"] = _skip(_SKIP_NOT_CONFIGURED, detail)

    # run_manifest (versioned run provenance; organism-independent)
    flag_path, flag_val, flag_src = flags["run_manifest"]
    if flag_val:
        enabled["run_manifest"] = True
    else:
        enabled["run_manifest"] = False
        skip_reasons["run_manifest"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )

    # wgcna (organism-independent; requires wgcna_groups)
    flag_path, flag_val, flag_src = flags["wgcna"]
    wgcna_groups_cfg = cfg.get("wgcna_groups")
    has_wgcna_groups = isinstance(wgcna_groups_cfg, str) and bool(wgcna_groups_cfg.strip())
    if not flag_val:
        enabled["wgcna"] = False
        skip_reasons["wgcna"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )
    elif not has_wgcna_groups:
        enabled["wgcna"] = False
        skip_reasons["wgcna"] = _skip(
            _SKIP_PREREQ,
            "steps.wgcna=true requires a non-empty `wgcna_groups` table",
        )
    else:
        enabled["wgcna"] = True

    # resource steps
    if mirna_mode:
        annotation_needed = bool(mirna_annotation_available)
    else:
        annotation_needed = bool(
            enabled["modern_de"]
            or enabled["enrichplot_viz"]
            or enabled.get("enrichment_summary")
            or enabled["annotation_coverage"]
            or enabled["gene_families"]
            or enabled["gene_panels"]
            or enabled.get("plant_annotation")
            or enabled.get("regulator_activity")
            or (
                enabled["wgcna"]
                and not (legacy_applicable and enabled.get("prepare"))
            )
        )
    enabled["annotation_resources"] = annotation_needed
    if not annotation_needed:
        if mirna_mode:
            skip_reasons["annotation_resources"] = _skip(
                _SKIP_ANNOTATION_UNAVAILABLE,
                "miRNA mode: mRNA annotation resources (biomaRt/Ensembl/OrgDb/GO/"
                "gene sets) are bypassed and no miRNA annotation table is "
                "configured (`mirna_annotation.table` or organism.annotation_tsv); "
                "miRNA-specific annotation is explicitly unavailable, not fabricated",
            )
        else:
            skip_reasons["annotation_resources"] = _skip(
                _SKIP_NOT_REQUIRED, "no enabled step requires the annotation cache"
            )
    gene_sets_profile = [str(g) for g in (profile.get("gene_sets", []) or [])]
    legacy_wp = any(
        enabled.get(f"enrichment_wikipathways_{kind}", False)
        for kind in ("classic", "trends")
    )
    wp_needed = bool(
        (not mirna_mode)
        and (
            legacy_wp
            or (annotation_needed and "wikipathways" in gene_sets_profile)
        )
    )
    enabled["wikipathways_gmt"] = wp_needed
    if not wp_needed:
        if mirna_mode:
            skip_reasons["wikipathways_gmt"] = _skip(
                _SKIP_NOT_APPLICABLE_MODE,
                "miRNA mode: WikiPathways gene sets are mRNA-specific and not applicable",
            )
        else:
            skip_reasons["wikipathways_gmt"] = _skip(
                _SKIP_NOT_REQUIRED, "no enabled step requires the WikiPathways GMT"
            )

    # ---- path helpers ----------------------------------------------------
    def cfg_input(path):
        if path is None:
            return None
        p = Path(str(path))
        if not p.is_absolute():
            p = root / p
        return _display_path(p, root)

    def result_root(rel):
        p = Path(str(results_dir)) / str(rel)
        if not p.is_absolute():
            p = root / p
        return _display_path(p, root)

    samples_in = cfg_input(cfg.get("samples"))
    params_in = cfg_input(cfg.get("parameters_file"))
    wgcna_groups_in = cfg_input(wgcna_groups_cfg) if has_wgcna_groups else None
    uv_cfg_obj = cfg.get("unwanted_variation")
    uv_factors_in = (
        cfg_input(uv_cfg_obj.get("factors_file"))
        if isinstance(uv_cfg_obj, dict) and uv_cfg_obj.get("factors_file")
        else None
    )
    counts = cfg.get("counts") if isinstance(cfg.get("counts"), dict) else {}

    def counts_inputs_list():
        if counts.get("table"):
            return [cfg_input(counts.get("table"))]
        cdir = cfg_input(counts.get("dir", "counts_data")) or "counts_data"
        suffix = str(counts.get("suffix", ".txt"))
        return [f"{str(cdir).rstrip('/')}/*{suffix}"]

    counts_inputs = counts_inputs_list()
    annotation_manifest_path = (
        _join_posix("resources/annotation_cache", f"{profile.get('code')}/annotation.manifest.json")
        if profile.get("code") else None
    )
    annotation_manifest_in = annotation_manifest_path
    wp_gmt = _wikipathways_gmt_path(cfg, root)
    wp_gmt_in = _display_path(wp_gmt, root)
    wp_meta_in = _display_path(Path(str(wp_gmt) + ".meta.json"), root)
    profile_file_path = _display_path(organism_profiles_path(root), root)

    # ---- per-step definitions -------------------------------------------
    step_defs = {}

    def add_step(
        sid,
        *,
        kind,
        scope,
        applicable,
        flag=None,
        depends_on=(),
        inputs=(),
        outputs_results_rel=(),
        outputs_root=(),
        manifest_key=None,
    ):
        is_enabled = bool(enabled.get(sid, False))
        flag_val = flags[sid][1] if sid in flags else None
        flag_src = flags[sid][2] if sid in flags else None
        flag_path = flags[sid][0] if sid in flags else None
        if not is_enabled:
            outputs_results_rel = ()
            outputs_root = ()
        step_defs[sid] = {
            "id": sid,
            "kind": kind,
            "scope": scope,
            "applicable": bool(applicable),
            "enabled": is_enabled,
            "flag": flag_path or flag,
            "flag_value": flag_val,
            "flag_source": flag_src,
            "manifest_key": manifest_key,
            "depends_on": list(depends_on),
            "inputs": [p for p in inputs if p],
            "outputs": [p for p in outputs_root if p],
            "results_outputs": [p for p in outputs_results_rel if p],
            "skip_reason": skip_reasons.get(sid) if not is_enabled else None,
        }

    # prepare
    add_step(
        "prepare",
        kind="legacy",
        scope="global",
        applicable=legacy_applicable,
        inputs=[params_in, samples_in, *counts_inputs],
        outputs_results_rel=["Startup.Data.rds", "CPMs.tsv", "prepare.manifest.json"],
        outputs_root=[
            result_root("Startup.Data.rds"),
            result_root("CPMs.tsv"),
            result_root("prepare.manifest.json"),
        ],
    )
    # per-model legacy core steps
    for sid, extra_rels in (
        ("de", ("de_results.tsv", "de_results.rds")),
        ("heatmaps", ()),
        ("indetails", ()),
        ("kegg_viz", ()),
    ):
        rels = []
        outs = []
        for slug in slugs:
            for fn in list(extra_rels) + [f"{sid}.manifest.json"]:
                rel = f"models/{slug}/{sid}/{fn}"
                rels.append(rel)
                outs.append(result_root(rel))
        deps = ["prepare"] if sid == "de" else ["de", "prepare"]
        inputs = (
            [result_root("Startup.Data.rds"), params_in, samples_in]
            if sid == "de"
            else [
                result_root(f"models/{slug}/de/de.manifest.json") for slug in slugs
            ] + [result_root("Startup.Data.rds")]
        )
        add_step(
            sid,
            kind="legacy",
            scope="per_model",
            applicable=legacy_applicable,
            depends_on=deps,
            inputs=inputs,
            outputs_results_rel=rels,
            outputs_root=outs,
            manifest_key=sid,
        )

    # legacy enrichment
    for db in ENRICHMENT_DBS:
        for kind in ("classic", "trends"):
            sid = f"enrichment_{db}_{kind}"
            rels = [f"models/{slug}/{sid}/{sid}.manifest.json" for slug in slugs]
            outs = [result_root(r) for r in rels]
            inputs = [
                result_root(f"models/{slug}/de/de.manifest.json") for slug in slugs
            ] + [result_root("Startup.Data.rds")]
            if db == "wikipathways":
                inputs.append(wp_gmt_in)
            add_step(
                sid,
                kind="legacy",
                scope="per_model",
                applicable=legacy_applicable,
                depends_on=["de", "prepare"] + (["wikipathways_gmt"] if db == "wikipathways" else []),
                inputs=inputs,
                outputs_results_rel=rels,
                outputs_root=outs,
                manifest_key=sid,
            )
    # legacy topgo
    rels = [
        f"models/{slug}/enrichment_topgo/enrichment_topgo.manifest.json"
        for slug in slugs
    ]
    add_step(
        "enrichment_topgo",
        kind="legacy",
        scope="per_model",
        applicable=legacy_applicable,
        depends_on=["de", "prepare"],
        inputs=[result_root(f"models/{slug}/de/de.manifest.json") for slug in slugs]
        + [result_root("Startup.Data.rds")],
        outputs_results_rel=rels,
        outputs_root=[result_root(r) for r in rels],
        manifest_key="enrichment_topgo",
    )
    # legacy expression profiles
    for db in PROFILE_DBS:
        sid = f"profile_{db}"
        rels = [f"models/{slug}/{sid}/{sid}.manifest.json" for slug in slugs]
        add_step(
            sid,
            kind="legacy",
            scope="per_model",
            applicable=legacy_applicable,
            depends_on=["de", "prepare"],
            inputs=[result_root(f"models/{slug}/de/de.manifest.json") for slug in slugs]
            + [result_root("Startup.Data.rds")],
            outputs_results_rel=rels,
            outputs_root=[result_root(r) for r in rels],
            manifest_key=sid,
        )

    # summaries
    summaries_inputs = [result_root("Startup.Data.rds")]
    for sid in legacy_step_ids:
        if sid in ("prepare", "summaries"):
            continue
        if enabled.get(sid):
            if sid in ("de", "heatmaps", "indetails", "kegg_viz"):
                for slug in slugs:
                    summaries_inputs.append(
                        result_root(f"models/{slug}/{sid}/{sid}.manifest.json")
                    )
            elif sid.startswith("enrichment_") or sid.startswith("profile_"):
                for slug in slugs:
                    summaries_inputs.append(
                        result_root(f"models/{slug}/{sid}/{sid}.manifest.json")
                    )
    summaries_deps = ["prepare"] + [
        sid for sid in legacy_step_ids
        if sid not in ("prepare", "summaries") and enabled.get(sid)
    ]
    add_step(
        "summaries",
        kind="legacy",
        scope="global",
        applicable=legacy_applicable,
        depends_on=summaries_deps,
        inputs=summaries_inputs,
        outputs_results_rel=["summaries/summaries.manifest.json"],
        outputs_root=[result_root("summaries/summaries.manifest.json")],
    )

    # annotation_resources
    ann_inputs = [profile_file_path, "config/config.yaml"]
    if "wikipathways" in gene_sets_profile:
        ann_inputs.append(wp_gmt_in)
    for p in custom_annotation_local_inputs(profile, root):
        dp = _display_path(p, root)
        if dp not in ann_inputs:
            ann_inputs.append(dp)
    for p in annotation_pin_local_inputs(profile, root):
        dp = _display_path(p, root)
        if dp not in ann_inputs:
            ann_inputs.append(dp)
    for p in mirna_annotation_local_inputs(cfg, root):
        dp = _display_path(p, root)
        if dp not in ann_inputs:
            ann_inputs.append(dp)
    add_step(
        "annotation_resources",
        kind="resource",
        scope="global",
        applicable=True,
        inputs=ann_inputs,
        outputs_root=[annotation_manifest_in] if enabled["annotation_resources"] else [],
    )

    # wikipathways_gmt
    add_step(
        "wikipathways_gmt",
        kind="resource",
        scope="global",
        applicable=True,
        inputs=[profile_file_path, "config/config.yaml"],
        outputs_root=[wp_gmt_in, wp_meta_in] if enabled["wikipathways_gmt"] else [],
    )

    # qc (experiment QC + design diagnostics)
    qc_rels = [
        "qc/qc.manifest.json",
        "qc/qc_report.html",
    ]
    qc_inputs = [samples_in, "config/config.yaml", *counts_inputs]
    add_step(
        "qc",
        kind="resource",
        scope="global",
        applicable=True,
        depends_on=[],
        inputs=qc_inputs,
        outputs_results_rel=qc_rels,
        outputs_root=[result_root(r) for r in qc_rels],
    )

    # annotation_coverage
    ann_cov_rels = [
        "annotation_coverage/annotation_coverage.manifest.json",
        "annotation_coverage/annotation_coverage.tsv",
        "annotation_coverage/identifier_mapping.tsv",
        "annotation_coverage/resource_versions.tsv",
        "annotation_coverage/annotation_coverage.html",
    ]
    ann_cov_inputs = [
        profile_file_path, "config/config.yaml", annotation_manifest_in,
        samples_in, *counts_inputs,
    ]
    add_step(
        "annotation_coverage",
        kind="resource",
        scope="global",
        applicable=True,
        depends_on=["annotation_resources"],
        inputs=ann_cov_inputs,
        outputs_results_rel=ann_cov_rels,
        outputs_root=[result_root(r) for r in ann_cov_rels],
    )

    # survival (issue #24: explicit time-to-event module; opt-in via `survival:`)
    survival_rels = [
        "survival/survival.manifest.json",
        "survival/survival.html",
        "survival/survival_samples.tsv",
        "survival/survival_issues.tsv",
        "survival/survival_methods.tsv",
        "survival/survival_covariates.tsv",
        "survival/survival_gene_associations.tsv",
        "survival/survival_top_genes.tsv",
        "survival/survival_ph_diagnostics.tsv",
        "survival/survival_group_summary.tsv",
        "survival/survival_group_tests.tsv",
    ]
    survival_inputs = [samples_in, "config/config.yaml", *counts_inputs]
    add_step(
        "survival",
        kind="analysis",
        scope="global",
        applicable=True,
        depends_on=[],
        inputs=survival_inputs,
        outputs_results_rel=survival_rels,
        outputs_root=[result_root(r) for r in survival_rels],
    )

    # time_course (issue #23: explicit longitudinal/time-course module; opt-in)
    time_course_rels = [
        "time_course/time_course.manifest.json",
        "time_course/time_course.html",
        "time_course/time_course_trajectories.html",
        "time_course/time_course_trajectories.tsv",
        "time_course/time_course_genes.tsv",
        "time_course/time_course_timepoints.tsv",
        "time_course/time_course_design.tsv",
        "time_course/time_course_issues.tsv",
        "time_course/time_course_sensitivity.tsv",
        "time_course/time_course_methods.tsv",
    ]
    time_course_inputs = [samples_in, "config/config.yaml", *counts_inputs]
    add_step(
        "time_course",
        kind="analysis",
        scope="global",
        applicable=True,
        depends_on=[],
        inputs=time_course_inputs,
        outputs_results_rel=time_course_rels,
        outputs_root=[result_root(r) for r in time_course_rels],
    )

    # batch_sensitivity (issue #45: explicit batch-effect modelling and
    # side-by-side sensitivity workflow; opt-in via `batch_sensitivity:`)
    batch_sensitivity_rels = [
        "batch_sensitivity/batch_sensitivity.manifest.json",
        "batch_sensitivity/batch_sensitivity.html",
        "batch_sensitivity/batch_sensitivity_samples.tsv",
        "batch_sensitivity/batch_sensitivity_issues.tsv",
        "batch_sensitivity/batch_sensitivity_diagnostics.tsv",
        "batch_sensitivity/batch_sensitivity_confounding.tsv",
        "batch_sensitivity/batch_sensitivity_design.tsv",
        "batch_sensitivity/batch_sensitivity_surrogate_components.tsv",
        "batch_sensitivity/batch_sensitivity_surrogates.tsv",
        "batch_sensitivity/batch_sensitivity_genes.tsv",
        "batch_sensitivity/batch_sensitivity_summary.tsv",
        "batch_sensitivity/batch_sensitivity_methods.tsv",
    ]
    batch_sensitivity_inputs = [samples_in, "config/config.yaml", *counts_inputs]
    add_step(
        "batch_sensitivity",
        kind="analysis",
        scope="global",
        applicable=True,
        depends_on=[],
        inputs=batch_sensitivity_inputs,
        outputs_results_rel=batch_sensitivity_rels,
        outputs_root=[result_root(r) for r in batch_sensitivity_rels],
    )

    # advanced_clustering (issue #84: opt-in advanced sample clustering with
    # bootstrap branch support, deterministic parameter selection, manual
    # k/gene_count overrides and optional per-model sample subsets).
    advanced_clustering_rels = [
        "advanced_clustering/advanced_clustering.manifest.json",
        "advanced_clustering/advanced_clustering.html",
        "advanced_clustering/advanced_clustering_summary.tsv",
        "advanced_clustering/advanced_clustering_methods.tsv",
        "advanced_clustering/advanced_clustering_diagnostics.tsv",
    ]
    advanced_clustering_inputs = [samples_in, "config/config.yaml", *counts_inputs]
    add_step(
        "advanced_clustering",
        kind="analysis",
        scope="global",
        applicable=True,
        depends_on=[],
        inputs=advanced_clustering_inputs,
        outputs_results_rel=advanced_clustering_rels,
        outputs_root=[result_root(r) for r in advanced_clustering_rels],
    )

    # unwanted_variation (issue #81: opt-in unwanted-variation factor
    # correction with before/after diagnostics; isolated corrected branch)
    unwanted_variation_rels = [
        "unwanted_variation/unwanted_variation.manifest.json",
        "unwanted_variation/unwanted_variation.html",
        "unwanted_variation/unwanted_variation_samples.tsv",
        "unwanted_variation/unwanted_variation_factors.tsv",
        "unwanted_variation/unwanted_variation_sample_associations.tsv",
        "unwanted_variation/unwanted_variation_associations.tsv",
        "unwanted_variation/unwanted_variation_gene_statistics.tsv",
        "unwanted_variation/unwanted_variation_corrected_log_cpm.tsv",
        "unwanted_variation/unwanted_variation_corrected_cpm.tsv",
        "unwanted_variation/unwanted_variation_pca.tsv",
        "unwanted_variation/unwanted_variation_pca_samples.tsv",
        "unwanted_variation/unwanted_variation_mds.tsv",
        "unwanted_variation/unwanted_variation_dimension_summary.tsv",
        "unwanted_variation/unwanted_variation_methods.tsv",
    ]
    unwanted_variation_inputs = [samples_in, "config/config.yaml", *counts_inputs]
    if uv_factors_in:
        unwanted_variation_inputs.append(uv_factors_in)
    add_step(
        "unwanted_variation",
        kind="analysis",
        scope="global",
        applicable=True,
        depends_on=[],
        inputs=unwanted_variation_inputs,
        outputs_results_rel=unwanted_variation_rels,
        outputs_root=[result_root(r) for r in unwanted_variation_rels],
    )

    # bias_diagnostics (issue #87: opt-in transcript-length/expression-level
    # bias diagnostics and isolated exploratory LogFC adjustment branch)
    bias_diagnostics_rels = [
        "bias_diagnostics/bias_diagnostics.manifest.json",
        "bias_diagnostics/bias_diagnostics.html",
        "bias_diagnostics/bias_diagnostics_gene_lengths.tsv",
        "bias_diagnostics/bias_diagnostics_expression.tsv",
        "bias_diagnostics/bias_diagnostics_bins.tsv",
        "bias_diagnostics/bias_diagnostics_associations.tsv",
        "bias_diagnostics/bias_diagnostics_group_confounding.tsv",
        "bias_diagnostics/bias_diagnostics_group_bins.tsv",
        "bias_diagnostics/bias_diagnostics_models.tsv",
        "bias_diagnostics/bias_diagnostics_diagnostics.tsv",
        "bias_diagnostics/bias_diagnostics_methods.tsv",
    ]
    if bias_adjustment_enabled(cfg):
        bias_diagnostics_rels.extend([
            "bias_diagnostics/bias_diagnostics_adjustment_summary.tsv",
            "bias_diagnostics/transcript_length_adjusted/branch_manifest.json",
        ])
    bias_diagnostics_inputs = [samples_in, "config/config.yaml", *counts_inputs]
    try:
        _bias_path, _bias_err, _bias_info = resolve_bias_transcript_path(cfg, root)
        if _bias_path is not None:
            _shown = _display_path(_bias_path, root)
            if _shown and _shown not in bias_diagnostics_inputs:
                bias_diagnostics_inputs.append(_shown)
        elif _bias_info.get("configured_path"):
            _shown = cfg_input(_bias_info["configured_path"])
            if _shown and _shown not in bias_diagnostics_inputs:
                bias_diagnostics_inputs.append(_shown)
    except Exception:
        pass
    if enabled.get("annotation_resources") and annotation_manifest_in:
        bias_diagnostics_inputs.append(annotation_manifest_in)
    if enabled.get("modern_de"):
        for slug in slugs:
            bias_diagnostics_inputs.append(
                result_root(f"models/{slug}/modern/modern_de.manifest.json")
            )
    bias_diagnostics_deps = []
    if enabled.get("modern_de"):
        bias_diagnostics_deps.append("modern_de")
    if enabled.get("annotation_resources"):
        bias_diagnostics_deps.append("annotation_resources")
    add_step(
        "bias_diagnostics",
        kind="analysis",
        scope="global",
        applicable=True,
        depends_on=bias_diagnostics_deps,
        inputs=bias_diagnostics_inputs,
        outputs_results_rel=bias_diagnostics_rels,
        outputs_root=[result_root(r) for r in bias_diagnostics_rels],
    )

    # modern_de stages (issue #9): independently rerunnable design -> DE ->
    # gene sets / plots -> final manifest aggregation.
    def _stage_rels(stage):
        rels = []
        outs = []
        for slug in slugs:
            for rel in (
                f"models/{slug}/modern/stages/modern_de_{stage}.manifest.json",
                f".modern_de_stages/{slug}/{stage}.rds",
            ):
                rels.append(rel)
                outs.append(result_root(rel))
        return rels, outs

    design_inputs = [samples_in, *counts_inputs]
    if enabled.get("annotation_resources") and annotation_manifest_in:
        design_inputs.append(annotation_manifest_in)
    legacy_prepare_enabled = bool(legacy_applicable and enabled.get("prepare"))
    if legacy_prepare_enabled:
        design_inputs += [
            result_root("Startup.Data.rds"),
            result_root("CPMs.tsv"),
        ]
    for p in correlation_precomputed_paths(cfg, root):
        shown = _display_path(p, root)
        if shown and shown not in design_inputs:
            design_inputs.append(shown)
    design_deps = []
    if enabled.get("annotation_resources"):
        design_deps.append("annotation_resources")
    if legacy_prepare_enabled:
        design_deps.append("prepare")
    rels, outs = _stage_rels("design")
    add_step(
        "modern_de_design",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=design_deps,
        inputs=design_inputs,
        outputs_results_rel=rels,
        outputs_root=outs,
    )

    rels, outs = _stage_rels("de")
    de_inputs = []
    for slug in slugs:
        de_inputs.extend([
            result_root(f"models/{slug}/modern/stages/modern_de_design.manifest.json"),
            result_root(f".modern_de_stages/{slug}/design.rds"),
        ])
    for p in correlation_precomputed_paths(cfg, root):
        shown = _display_path(p, root)
        if shown and shown not in de_inputs:
            de_inputs.append(shown)
    add_step(
        "modern_de_de",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=["modern_de_design"],
        inputs=de_inputs,
        outputs_results_rel=rels,
        outputs_root=outs,
    )

    rels, outs = _stage_rels("genesets")
    genesets_inputs = []
    for slug in slugs:
        genesets_inputs.extend([
            result_root(f"models/{slug}/modern/stages/modern_de_design.manifest.json"),
            result_root(f".modern_de_stages/{slug}/design.rds"),
            result_root(f"models/{slug}/modern/stages/modern_de_de.manifest.json"),
            result_root(f".modern_de_stages/{slug}/de.rds"),
        ])
    if enabled.get("annotation_resources") and annotation_manifest_in:
        genesets_inputs.append(annotation_manifest_in)
    add_step(
        "modern_de_genesets",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=["modern_de_design", "modern_de_de"],
        inputs=genesets_inputs,
        outputs_results_rel=rels,
        outputs_root=outs,
    )

    rels, outs = _stage_rels("plots")
    plots_inputs = []
    for slug in slugs:
        plots_inputs.extend([
            result_root(f"models/{slug}/modern/stages/modern_de_design.manifest.json"),
            result_root(f".modern_de_stages/{slug}/design.rds"),
            result_root(f"models/{slug}/modern/stages/modern_de_de.manifest.json"),
            result_root(f".modern_de_stages/{slug}/de.rds"),
        ])
    add_step(
        "modern_de_plots",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=["modern_de_design", "modern_de_de"],
        inputs=plots_inputs,
        outputs_results_rel=rels,
        outputs_root=outs,
    )

    # modern_de (final manifest / comparison aggregation; backward-compatible
    # results/models/<slug>/modern/modern_de.manifest.json contract)
    rels = [
        f"models/{slug}/modern/modern_de.manifest.json" for slug in slugs
    ]
    modern_inputs = [samples_in, *counts_inputs]
    if enabled.get("annotation_resources") and annotation_manifest_in:
        modern_inputs.append(annotation_manifest_in)
    if legacy_prepare_enabled:
        modern_inputs += [
            result_root("Startup.Data.rds"),
            result_root("CPMs.tsv"),
        ]
    for slug in slugs:
        for stage in ("design", "de", "genesets", "plots"):
            modern_inputs.extend([
                result_root(f"models/{slug}/modern/stages/modern_de_{stage}.manifest.json"),
                result_root(f".modern_de_stages/{slug}/{stage}.rds"),
            ])
    add_step(
        "modern_de",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=list(MODERN_DE_STAGE_IDS),
        inputs=modern_inputs,
        outputs_results_rel=rels,
        outputs_root=[result_root(r) for r in rels],
        manifest_key="modern",
    )

    # de_comparison (per-model DE method comparison)
    rels = [
        f"models/{slug}/de_comparison/de_comparison.manifest.json" for slug in slugs
    ]
    comparison_inputs = ["config/config.yaml"] + [
        result_root(f"models/{slug}/modern/modern_de.manifest.json") for slug in slugs
    ]
    add_step(
        "de_comparison",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=["modern_de"],
        inputs=comparison_inputs,
        outputs_results_rel=rels,
        outputs_root=[result_root(r) for r in rels],
        manifest_key="de_comparison",
    )

    # de_excel (issue #27): per-model + joint Excel workbooks (Python/xlsxwriter,
    # no R dependency, active-manifest-only inputs)
    de_excel_rels = []
    for slug in slugs:
        de_excel_rels.extend([
            f"models/{slug}/de_excel/de_excel.xlsx",
            f"models/{slug}/de_excel/de_excel.manifest.json",
        ])
    de_excel_rels.extend([
        "de_excel/de_excel.xlsx",
        "de_excel/de_excel.manifest.json",
    ])
    de_excel_inputs = ["config/config.yaml", samples_in]
    de_excel_cfg = cfg.get("de_excel") if isinstance(cfg.get("de_excel"), dict) else {}
    order_file_val = de_excel_cfg.get("gene_order_file")
    if isinstance(order_file_val, str) and order_file_val.strip():
        order_in = cfg_input(order_file_val.strip())
        if order_in and order_in not in de_excel_inputs:
            de_excel_inputs.append(order_in)
    for slug in slugs:
        de_excel_inputs.append(
            result_root(f"models/{slug}/modern/modern_de.manifest.json")
        )
    if legacy_prepare_enabled:
        de_excel_inputs += [
            result_root("CPMs.tsv"),
            result_root("prepare.manifest.json"),
        ]
    add_step(
        "de_excel",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=["modern_de"],
        inputs=de_excel_inputs,
        outputs_results_rel=de_excel_rels,
        outputs_root=[result_root(r) for r in de_excel_rels],
        manifest_key="de_excel",
    )

    # enrichplot_viz
    rels = [
        f"models/{slug}/enrichplot/enrichplot.manifest.json" for slug in slugs
    ]
    enrichplot_inputs = []
    for slug in slugs:
        enrichplot_inputs.append(
            result_root(f"models/{slug}/modern/modern_de.manifest.json")
        )
    if enabled.get("annotation_resources") and annotation_manifest_in:
        enrichplot_inputs.append(annotation_manifest_in)
    if legacy_applicable and enabled.get("de"):
        for slug in slugs:
            enrichplot_inputs.append(
                result_root(f"models/{slug}/de/de.manifest.json")
            )
    enrichplot_deps = ["modern_de"]
    if enabled.get("annotation_resources"):
        enrichplot_deps.append("annotation_resources")
    if legacy_applicable and enabled.get("de"):
        enrichplot_deps.append("de")
    add_step(
        "enrichplot_viz",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=enrichplot_deps,
        inputs=enrichplot_inputs,
        outputs_results_rel=rels,
        outputs_root=[result_root(r) for r in rels],
        manifest_key="enrichplot",
    )

    # enrichment_summary (issue #85): per-set profiles + cross-model summary
    # tables/workbook read normalized annotation caches and active modern DE
    # manifests only.
    es_rels = [
        "enrichment_summary/enrichment_summary.manifest.json",
        "enrichment_summary/enrichment_summary.tsv",
        "enrichment_summary/top_terms.tsv",
        "enrichment_summary/set_status.tsv",
        "enrichment_summary/provenance.tsv",
        "enrichment_summary/profile_index.tsv",
        "enrichment_summary/direction_consistency.tsv",
        "enrichment_summary/cross_model_terms.tsv",
    ]
    if es_normalized is None or es_normalized.get("excel", True):
        es_rels.append("enrichment_summary/enrichment_summary.xlsx")
    es_inputs = ["config/config.yaml", profile_file_path]
    if annotation_manifest_in:
        es_inputs.append(annotation_manifest_in)
    for slug in slugs:
        es_inputs.append(
            result_root(f"models/{slug}/modern/modern_de.manifest.json")
        )
    for local_input in custom_annotation_local_inputs(profile, root):
        shown = _display_path(local_input, root)
        if shown and shown not in es_inputs:
            es_inputs.append(shown)
    add_step(
        "enrichment_summary",
        kind="modern",
        scope="global",
        applicable=True,
        depends_on=["modern_de", "annotation_resources"],
        inputs=es_inputs,
        outputs_results_rel=es_rels,
        outputs_root=[result_root(r) for r in es_rels],
    )

    # cross_model
    cross_rels = [
        "cross_model/cross_model.manifest.json",
        "cross_model/cross_model.html",
    ]
    cross_inputs = [
        result_root(f"models/{slug}/modern/modern_de.manifest.json")
        for slug in slugs
    ]
    if "config/config.yaml" not in cross_inputs:
        cross_inputs.append("config/config.yaml")
    add_step(
        "cross_model",
        kind="modern",
        scope="global",
        applicable=True,
        depends_on=["modern_de"],
        inputs=cross_inputs,
        outputs_results_rel=cross_rels,
        outputs_root=[result_root(r) for r in cross_rels],
    )

    # merged_models (issue #82: opt-in conservative consensus across compatible
    # DE models; output paths derived from configured group ids)
    merged_group_ids = []
    if isinstance(merged_cfg, list):
        for item in merged_cfg:
            if isinstance(item, dict):
                gid = item.get("id")
                if isinstance(gid, str) and gid.strip() and gid.strip() not in merged_group_ids:
                    merged_group_ids.append(gid.strip())
    merged_rels = [
        "merged_models/merged_models.manifest.json",
        "merged_models/merged_models_summary.tsv",
    ]
    for gid in merged_group_ids:
        merged_rels.extend(
            [
                f"merged_models/{gid}/merged_de.tsv",
                f"merged_models/{gid}/merged_de.manifest.json",
            ]
        )
    merged_inputs = [
        "config/config.yaml",
        "workflow/scripts/merged_models.py",
        "workflow/scripts/gene_panels.py",
        "workflow/scripts/de_method_registry.py",
        "workflow/scripts/de_method_registry.json",
        "workflow/rules/merged_models.smk",
    ]
    merged_refs = set()
    if isinstance(merged_cfg, list):
        for item in merged_cfg:
            if not isinstance(item, dict):
                continue
            for member in item.get("members") or []:
                if isinstance(member, dict):
                    ref = member.get("model")
                    if isinstance(ref, str) and ref.strip():
                        merged_refs.add(ref.strip())
    merged_slugs = []
    for m in models:
        if m.get("slug") in merged_refs or m.get("name") in merged_refs:
            merged_slugs.append(m["slug"])
    if not merged_slugs and not merged_refs:
        merged_slugs = list(slugs)
    for slug in merged_slugs:
        rel = result_root(f"models/{slug}/modern/modern_de.manifest.json")
        if rel and rel not in merged_inputs:
            merged_inputs.append(rel)
    add_step(
        "merged_models",
        kind="modern",
        scope="global",
        applicable=True,
        depends_on=["modern_de"],
        inputs=merged_inputs,
        outputs_results_rel=merged_rels,
        outputs_root=[result_root(r) for r in merged_rels],
    )

    # peaks_de (issue #89: opt-in peak-level DE and peak-to-gene aggregation)
    peaks_rels = [
        "peaks_de/peaks_de.manifest.json",
        "peaks_de/peaks_de_summary.tsv",
        "peaks_de/peak_gene_mapping.tsv",
        "peaks_de/unmapped_peaks.tsv",
        "peaks_de/multi_mapping_peaks.tsv",
        "peaks_de/overlapping_peaks.tsv",
    ]
    peaks_inputs = [
        "config/config.yaml",
        "workflow/scripts/peaks_de.py",
        "workflow/scripts/step_peaks_de_de.R",
        "workflow/rules/peaks_de.smk",
    ]
    if samples_in:
        peaks_inputs.append(samples_in)
    if isinstance(peaks_cfg, dict):
        for key in ("peak_table", "gtf"):
            val = peaks_cfg.get(key)
            if isinstance(val, str) and val.strip():
                shown = cfg_input(val.strip())
                if shown and shown not in peaks_inputs:
                    peaks_inputs.append(shown)
    peaks_model_slugs = []
    try:
        from peaks_de import normalize_peaks_de_config as _peaks_params

        _pd_params = _peaks_params(cfg)
        peaks_model_slugs = [m.get("slug") for m in (_pd_params.get("models") or []) if m.get("slug")]
        _pd_methods = list(_pd_params.get("de_methods") or [])
        _pd_primary = _pd_params.get("primary_de_method")
    except Exception:
        _pd_methods = []
        _pd_primary = None
    # Fallback to top-level configured models when the helper import is
    # unavailable (keeps plan output stable for malformed optional configs).
    if not peaks_model_slugs:
        peaks_model_slugs = list(slugs)
    for slug in peaks_model_slugs:
        base = f"peaks_de/models/{slug}"
        peaks_rels.append(f"{base}/peaks_de_model.manifest.json")
        for method in _pd_methods:
            peaks_rels.append(f"{base}/peak_de_{method}.tsv")
            peaks_rels.append(f"{base}/gene_aggregated_{method}.tsv")
            peaks_rels.append(f"{base}/gene_aggregated_{method}_up.tsv")
            peaks_rels.append(f"{base}/gene_aggregated_{method}_down.tsv")
        if _pd_primary:
            peaks_rels.extend(
                [
                    f"{base}/enrichment_input.tsv",
                    f"{base}/enrichment_input_by_peaks.tsv",
                    f"{base}/enrichment_input_by_genes.tsv",
                    f"{base}/enrichment_input_up.tsv",
                    f"{base}/enrichment_input_down.tsv",
                ]
            )
    add_step(
        "peaks_de",
        kind="analysis",
        scope="global",
        applicable=True,
        depends_on=[],
        inputs=peaks_inputs,
        outputs_results_rel=peaks_rels,
        outputs_root=[result_root(r) for r in peaks_rels],
    )

    # gene_families (external gene-family sources + normalized membership)
    gene_families_rels = [
        "gene_families/gene_families.manifest.json",
        "gene_families/gene_families.tsv",
        "gene_families/family_index.tsv",
    ]
    gene_families_inputs = [
        "config/config.yaml",
        profile_file_path,
        "workflow/scripts/gene_families.py",
        "workflow/scripts/gene_family_db.py",
        "workflow/scripts/rule_gene_families.py",
    ]
    if enabled.get("annotation_resources") and annotation_manifest_in:
        gene_families_inputs.append(annotation_manifest_in)
    gf_cfg = cfg.get("gene_families") if isinstance(cfg.get("gene_families"), dict) else {}
    for key in ("custom_table", "import_orthogroups"):
        val = gf_cfg.get(key)
        if isinstance(val, str) and val.strip() and not val.strip().lower().startswith(("http://", "https://")):
            gf_input = cfg_input(val.strip())
            if gf_input and gf_input not in gene_families_inputs:
                gene_families_inputs.append(gf_input)
    shared_cfg = gf_cfg.get("shared_db")
    shared_path = shared_cfg if isinstance(shared_cfg, str) else (
        shared_cfg.get("path") if isinstance(shared_cfg, dict) else None
    )
    if isinstance(shared_path, str) and shared_path.strip() and not shared_path.strip().lower().startswith(("http://", "https://")):
        shared_base = cfg_input(shared_path.strip())
        if shared_base:
            for rel in (
                "manifest.json", "species_registry.tsv", "families.tsv",
                "members.tsv", "protein_family.tsv", "reference_proteins.faa",
            ):
                p_in = _join_posix(shared_base, rel)
                if p_in not in gene_families_inputs:
                    gene_families_inputs.append(p_in)
    query_fasta = gf_cfg.get("query_fasta") or profile.get("proteins_fasta") or profile.get("proteome_fasta")
    if isinstance(query_fasta, str) and query_fasta.strip() and not query_fasta.strip().lower().startswith(("http://", "https://")):
        q_in = cfg_input(query_fasta.strip())
        if q_in and q_in not in gene_families_inputs:
            gene_families_inputs.append(q_in)
    add_step(
        "gene_families",
        kind="modern",
        scope="global",
        applicable=True,
        depends_on=["annotation_resources"] if enabled.get("annotation_resources") else [],
        inputs=gene_families_inputs,
        outputs_results_rel=gene_families_rels,
        outputs_root=[result_root(r) for r in gene_families_rels],
    )

    # gene_lookup (global experiment-wide gene search/detail view)
    gene_lookup_rels = [
        "gene_lookup/gene_lookup.manifest.json",
        "gene_lookup/gene_lookup.html",
    ]
    gene_lookup_inputs = [
        result_root(f"models/{slug}/modern/modern_de.manifest.json")
        for slug in slugs
    ]
    if enabled.get("de_comparison"):
        gene_lookup_inputs.extend(
            result_root(f"models/{slug}/de_comparison/de_comparison.manifest.json")
            for slug in slugs
        )
    if enabled.get("annotation_resources") and annotation_manifest_in:
        gene_lookup_inputs.append(annotation_manifest_in)
    if enabled.get("annotation_coverage"):
        gene_lookup_inputs.append(
            result_root("annotation_coverage/annotation_coverage.manifest.json")
        )
    if enabled.get("wgcna"):
        gene_lookup_inputs.append(result_root("wgcna/wgcna.manifest.json"))
    if enabled.get("gene_families"):
        gene_lookup_inputs.append(result_root("gene_families/gene_families.manifest.json"))
    if enabled.get("gene_panels"):
        gene_lookup_inputs.append(result_root("gene_panels/gene_panels.manifest.json"))
    gene_lookup_inputs.append("config/config.yaml")
    gene_lookup_deps = ["modern_de"] + [
        sid for sid in ("annotation_resources", "annotation_coverage",
                        "de_comparison", "wgcna", "gene_families", "gene_panels")
        if enabled.get(sid)
    ]
    add_step(
        "gene_lookup",
        kind="modern",
        scope="global",
        applicable=True,
        depends_on=gene_lookup_deps,
        inputs=gene_lookup_inputs,
        outputs_results_rel=gene_lookup_rels,
        outputs_root=[result_root(r) for r in gene_lookup_rels],
    )

    # gene_panels (opt-in thematic Excel/TSV exports; active-manifest-only
    # modern DE/FGSEA, optional enrichplot ORA and gene_families, annotation)
    gp_output_files = configured_panel_output_files(cfg)
    if not gp_output_files:
        gp_output_files = ["gene_panels.manifest.json", "README.txt"]
    gene_panels_rels = [f"gene_panels/{rel}" for rel in gp_output_files]
    gene_panels_inputs = [
        "config/config.yaml",
        "workflow/scripts/gene_panels.py",
        "workflow/scripts/rule_gene_panels.py",
        "workflow/rules/gene_panels.smk",
    ]
    for slug in slugs:
        gene_panels_inputs.append(
            result_root(f"models/{slug}/modern/modern_de.manifest.json")
        )
        if enabled.get("enrichplot_viz"):
            gene_panels_inputs.append(
                result_root(f"models/{slug}/enrichplot/enrichplot.manifest.json")
            )
    if enabled.get("annotation_resources") and annotation_manifest_in:
        gene_panels_inputs.append(annotation_manifest_in)
    if enabled.get("gene_families"):
        gene_panels_inputs.append(
            result_root("gene_families/gene_families.manifest.json")
        )
    for local_input in custom_annotation_local_inputs(profile, root):
        shown = _display_path(local_input, root)
        if shown and shown not in gene_panels_inputs:
            gene_panels_inputs.append(shown)
    gene_panels_deps = ["modern_de"] + [
        sid for sid in ("annotation_resources", "enrichplot_viz", "gene_families")
        if enabled.get(sid)
    ]
    add_step(
        "gene_panels",
        kind="modern",
        scope="global",
        applicable=True,
        depends_on=gene_panels_deps,
        inputs=gene_panels_inputs,
        outputs_results_rel=gene_panels_rels,
        outputs_root=[result_root(r) for r in gene_panels_rels],
    )

    # Advanced opt-in interpretation steps.  Outputs are manifest-declared;
    # the plan lists the deterministic primary outputs for provenance.
    advanced_outputs = {
        "de_uncertainty": [
            "de_uncertainty/de_uncertainty.manifest.json",
            "de_uncertainty/de_uncertainty.tsv.gz",
            "de_uncertainty/de_uncertainty_summary.tsv",
        ],
        "enrichment_modules": [
            "enrichment_modules/enrichment_modules.manifest.json",
            "enrichment_modules/enrichment_modules.tsv",
            "enrichment_modules/enrichment_modules_terms.tsv",
        ],
        "pathway_activity_de": [
            "pathway_activity_de/pathway_activity_de.manifest.json",
            "pathway_activity_de/pathway_activity_de.tsv.gz",
            "pathway_activity_de/pathway_activity_de_summary.tsv",
        ],
        "plant_annotation": [
            "plant_annotation/plant_annotation.manifest.json",
            "plant_annotation/functional_annotations.tsv",
            "plant_annotation/functional_annotation_summary.tsv",
        ],
        "regulator_activity": [
            "regulator_activity/regulator_activity.manifest.json",
            "regulator_activity/regulator_activity.tsv.gz",
            "regulator_activity/regulator_activity_summary.tsv",
            "regulator_activity/tf_targets_used.tsv.gz",
        ],
        "contrast_meta": [
            "contrast_meta/contrast_meta.manifest.json",
            "contrast_meta/contrast_meta_genes.tsv",
            "contrast_meta/contrast_meta_summary.tsv",
        ],
        "robustness": [
            "robustness/robustness.manifest.json",
            "robustness/robustness_genes.tsv.gz",
            "robustness/robustness_summary.tsv",
        ],
        "isoform_dtu": [
            "isoform_dtu/isoform_dtu.manifest.json",
        ],
        "external_validation": [
            "external_validation/external_validation.manifest.json",
            "external_validation/external_validation_orthologs.tsv.gz",
            "external_validation/external_validation_replication.tsv",
            "external_validation/external_validation_summary.tsv",
        ],
        "reporting_checklist": [
            "reporting_checklist/reporting_checklist.manifest.json",
            "reporting_checklist/reporting_checklist.tsv",
        ],
    }
    for sid in advanced_step_ids:
        outputs = advanced_outputs[sid]
        step_inputs = [
            "config/config.yaml",
            "workflow/scripts/advanced_steps.py",
            "workflow/scripts/step_pathway_activity_de.R",
            "workflow/scripts/step_robustness.R",
            "workflow/scripts/step_isoform_dtu.R",
            "workflow/rules/advanced_steps.smk",
        ]
        for slug in slugs:
            step_inputs.append(
                result_root(f"models/{slug}/modern/modern_de.manifest.json")
            )
        if enabled.get("annotation_resources") and annotation_manifest_in:
            step_inputs.append(annotation_manifest_in)
        if enabled.get("gene_families"):
            step_inputs.append(
                result_root("gene_families/gene_families.manifest.json")
            )
        for local_input in custom_annotation_local_inputs(profile, root):
            shown = _display_path(local_input, root)
            if shown and shown not in step_inputs:
                step_inputs.append(shown)
        if sid in ("plant_annotation", "regulator_activity"):
            func_manifest = root / "resources" / "functional_db" / "functional_resources.manifest.json"
            if func_manifest.is_file():
                shown = _display_path(func_manifest, root)
                if shown and shown not in step_inputs:
                    step_inputs.append(shown)
        if sid == "regulator_activity":
            reg_cfg = cfg.get("regulator_activity") if isinstance(cfg.get("regulator_activity"), dict) else {}
            prm = reg_cfg.get("plantregmap_file")
            if isinstance(prm, str) and prm.strip():
                prm_path = Path(prm.strip())
                if not prm_path.is_absolute():
                    prm_path = root / prm_path
                shown = _display_path(prm_path, root)
                if shown and shown not in step_inputs:
                    step_inputs.append(shown)
        iso_cfg = cfg.get("isoform_dtu") if isinstance(cfg.get("isoform_dtu"), dict) else {}
        tc = iso_cfg.get("transcript_counts")
        if isinstance(tc, str) and tc.strip():
            tc_path = Path(tc.strip())
            if not tc_path.is_absolute():
                tc_path = root / tc_path
            shown = _display_path(tc_path, root)
            if shown and shown not in step_inputs:
                step_inputs.append(shown)
        step_deps = ["modern_de"]
        if sid in ("plant_annotation", "regulator_activity", "external_validation"):
            if enabled.get("annotation_resources"):
                step_deps.append("annotation_resources")
        if sid in ("external_validation", "plant_annotation", "regulator_activity") and enabled.get("gene_families"):
            step_deps.append("gene_families")
        if sid == "regulator_activity" and enabled.get("plant_annotation"):
            step_deps.append("plant_annotation")
        add_step(
            sid,
            kind="modern",
            scope="global",
            applicable=True,
            depends_on=step_deps,
            inputs=step_inputs,
            outputs_results_rel=outputs,
            outputs_root=[result_root(r) for r in outputs],
        )

    # wgcna
    wgcna_inputs = [wgcna_groups_in]
    if legacy_prepare_enabled:
        wgcna_inputs += [
            result_root("CPMs.tsv"),
            result_root("Startup.Data.rds"),
        ]
        wgcna_deps = ["prepare"]
    else:
        wgcna_inputs += [samples_in, *counts_inputs]
        if enabled.get("annotation_resources") and annotation_manifest_in:
            wgcna_inputs.append(annotation_manifest_in)
            wgcna_deps = ["annotation_resources"]
        else:
            wgcna_deps = []
    add_step(
        "wgcna",
        kind="wgcna",
        scope="global",
        applicable=True,
        depends_on=wgcna_deps,
        inputs=wgcna_inputs,
        outputs_results_rel=["wgcna/wgcna.manifest.json"],
        outputs_root=[result_root("wgcna/wgcna.manifest.json")],
    )

    # reports
    reports_inputs = [
        "config/config.yaml",
        "reports/model_report.qmd",
        "reports/summary_report.qmd",
    ]
    for sid in (
        "modern_de",
        "de",
        "heatmaps",
        "indetails",
        "kegg_viz",
    ):
        if enabled.get(sid):
            reports_inputs.extend(
                p for p in step_defs.get(sid, {}).get("inputs", [])
                if p and p.endswith(".manifest.json")
            )
    if (enabled.get("modern_de") or enabled.get("enrichplot_viz")) and enabled.get("annotation_resources"):
        reports_inputs.append(annotation_manifest_in)
    if enabled.get("de_comparison"):
        reports_inputs.extend(
            result_root(f"models/{slug}/de_comparison/de_comparison.manifest.json")
            for slug in slugs
        )
    if enabled.get("de_excel"):
        reports_inputs.extend(
            result_root(f"models/{slug}/de_excel/de_excel.manifest.json")
            for slug in slugs
        )
        reports_inputs.append(result_root("de_excel/de_excel.manifest.json"))
    if enabled.get("enrichment_summary"):
        reports_inputs.append(
            result_root("enrichment_summary/enrichment_summary.manifest.json")
        )
    if enabled.get("cross_model"):
        reports_inputs.append(result_root("cross_model/cross_model.manifest.json"))
    if enabled.get("merged_models"):
        reports_inputs.append(result_root("merged_models/merged_models.manifest.json"))
    if enabled.get("peaks_de"):
        reports_inputs.append(result_root("peaks_de/peaks_de.manifest.json"))
    if enabled.get("gene_lookup"):
        reports_inputs.append(result_root("gene_lookup/gene_lookup.manifest.json"))
    if enabled.get("survival"):
        reports_inputs.append(result_root("survival/survival.manifest.json"))
    if enabled.get("time_course"):
        reports_inputs.append(result_root("time_course/time_course.manifest.json"))
    if enabled.get("batch_sensitivity"):
        reports_inputs.append(result_root("batch_sensitivity/batch_sensitivity.manifest.json"))
    if enabled.get("advanced_clustering"):
        reports_inputs.append(
            result_root("advanced_clustering/advanced_clustering.manifest.json")
        )
    if enabled.get("unwanted_variation"):
        reports_inputs.append(result_root("unwanted_variation/unwanted_variation.manifest.json"))
    if enabled.get("bias_diagnostics"):
        reports_inputs.append(result_root("bias_diagnostics/bias_diagnostics.manifest.json"))
    report_ids = []
    for sid in legacy_step_ids:
        sd = step_defs.get(sid)
        if sd and sd["manifest_key"] and enabled.get(sid):
            report_ids.append(sid)
    if enabled.get("modern_de"):
        report_ids.append("modern_de")
    if enabled.get("de_comparison"):
        report_ids.append("de_comparison")
    if enabled.get("de_excel"):
        report_ids.append("de_excel")
    if enabled.get("enrichplot_viz"):
        report_ids.append("enrichplot_viz")
    if enabled.get("enrichment_summary"):
        report_ids.append("enrichment_summary")
    if enabled.get("cross_model"):
        report_ids.append("cross_model")
    if enabled.get("merged_models"):
        report_ids.append("merged_models")
    if enabled.get("peaks_de"):
        report_ids.append("peaks_de")
    if enabled.get("gene_lookup"):
        report_ids.append("gene_lookup")
    if enabled.get("survival"):
        report_ids.append("survival")
    if enabled.get("time_course"):
        report_ids.append("time_course")
    if enabled.get("batch_sensitivity"):
        report_ids.append("batch_sensitivity")
    if enabled.get("advanced_clustering"):
        report_ids.append("advanced_clustering")
    if enabled.get("unwanted_variation"):
        report_ids.append("unwanted_variation")
    if enabled.get("bias_diagnostics"):
        report_ids.append("bias_diagnostics")
    model_report_rels = [
        f"models/{slug}/report/model_report.html" for slug in slugs
    ]
    report_rels = model_report_rels + ["reports/summary_report.html"]
    report_outs = [result_root(r) for r in report_rels]
    add_step(
        "reports",
        kind="reports",
        scope="global",
        applicable=True,
        depends_on=report_ids,
        inputs=reports_inputs,
        outputs_results_rel=report_rels,
        outputs_root=report_outs,
    )

    # publication (global publication materials generated from manifests/config;
    # runs after run_manifest when that provenance step is enabled so recorded
    # versions/fallbacks/timings are available).
    flag_path, flag_val, flag_src = flags["publication"]
    if flag_val:
        enabled["publication"] = True
    else:
        enabled["publication"] = False
        skip_reasons["publication"] = _skip(
            _SKIP_DISABLED, f"{flag_path}=false ({flag_src})"
        )

    pub_inputs = ["config/config.yaml", profile_file_path]
    if samples_in:
        pub_inputs.append(samples_in)
    rm_opts_pub = cfg.get("run_manifest") if isinstance(cfg.get("run_manifest"), dict) else {}
    pub_env_file = str(rm_opts_pub.get("env_file", "workflow/envs/rtrans.yaml"))
    pub_env_abs = Path(pub_env_file)
    if not pub_env_abs.is_absolute():
        pub_env_abs = root / pub_env_abs
    pub_env_display = _display_path(pub_env_abs, root)
    if pub_env_display:
        pub_inputs.append(pub_env_display)
    pub_depends = []
    for sid, sd in step_defs.items():
        if sid == "publication" or not enabled.get(sid):
            continue
        manifest_outs = [
            o for o in (sd.get("outputs") or [])
            if str(o).endswith(".manifest.json")
        ]
        if sid == "wikipathways_gmt":
            manifest_outs = list(sd.get("outputs") or [])
        if manifest_outs:
            pub_inputs.extend(manifest_outs)
            pub_depends.append(sid)
    if enabled.get("reports"):
        for slug in slugs:
            report_rel = result_root(f"models/{slug}/report/model_report.html")
            if report_rel:
                pub_inputs.append(report_rel)
        summary_rep = result_root("reports/summary_report.html")
        if summary_rep:
            pub_inputs.append(summary_rep)
        pub_depends.append("reports")
    if enabled.get("run_manifest"):
        pub_inputs.append(result_root("run_manifest.json"))
        pub_depends.append("run_manifest")
    # Stable unique dependency/input ordering.
    pub_depends = list(dict.fromkeys(pub_depends))
    pub_inputs = list(dict.fromkeys([p for p in pub_inputs if p]))
    pub_results = list(PUBLICATION_STEP_OUTPUTS)
    add_step(
        "publication",
        kind="publication",
        scope="global",
        applicable=True,
        depends_on=pub_depends,
        inputs=pub_inputs,
        outputs_results_rel=pub_results,
        outputs_root=[result_root(r) for r in pub_results],
    )

    # dashboard (offline interactive HTML dashboard; reads only declared
    # active outputs/manifests from enabled steps; no Quarto/R server needed)
    dashboard_deps = [
        sid for sid in (
            "modern_de", "de_comparison", "enrichplot_viz", "qc",
            "cross_model", "annotation_coverage", "wgcna", "summaries",
        )
        if enabled.get(sid)
    ]
    dashboard_inputs = [
        "config/config.yaml",
        "workflow/scripts/dashboard.py",
        "workflow/scripts/dashboard_template.html",
    ]
    if samples_in:
        dashboard_inputs.append(samples_in)
    for slug in slugs:
        if enabled.get("modern_de"):
            dashboard_inputs.append(
                result_root(f"models/{slug}/modern/modern_de.manifest.json")
            )
        if enabled.get("de_comparison"):
            dashboard_inputs.append(
                result_root(f"models/{slug}/de_comparison/de_comparison.manifest.json")
            )
        if enabled.get("enrichplot_viz"):
            dashboard_inputs.append(
                result_root(f"models/{slug}/enrichplot/enrichplot.manifest.json")
            )
    for sid, rel in (
        ("summaries", "summaries/summaries.manifest.json"),
        ("wgcna", "wgcna/wgcna.manifest.json"),
        ("annotation_coverage", "annotation_coverage/annotation_coverage.manifest.json"),
        ("qc", "qc/qc.manifest.json"),
        ("cross_model", "cross_model/cross_model.manifest.json"),
    ):
        if enabled.get(sid):
            dashboard_inputs.append(result_root(rel))
    dashboard_rels = [
        "dashboard/dashboard.manifest.json",
        "dashboard/dashboard.html",
        "dashboard/dashboard_data.json",
    ]
    add_step(
        "dashboard",
        kind="reports",
        scope="global",
        applicable=True,
        depends_on=dashboard_deps,
        inputs=dashboard_inputs,
        outputs_results_rel=dashboard_rels,
        outputs_root=[result_root(r) for r in dashboard_rels],
    )

    # overview (unified offline entry point results/index.html with findings
    # and gene-family browser; reads only declared active manifests/outputs)
    overview_deps = [
        sid for sid in (
            "modern_de", "de_comparison", "gene_families", "gene_lookup",
            "cross_model", "merged_models", "peaks_de", "qc", "annotation_coverage", "wgcna",
            "survival", "time_course", "batch_sensitivity", "advanced_clustering", "enrichment_summary", "dashboard",
        )
        if enabled.get(sid)
    ]
    overview_inputs = [
        "config/config.yaml",
        result_root("analysis_plan.json"),
        "workflow/scripts/overview.py",
        "workflow/scripts/overview_template.html",
        "workflow/scripts/rule_overview.py",
    ]
    for slug in slugs:
        if enabled.get("modern_de"):
            overview_inputs.append(
                result_root(f"models/{slug}/modern/modern_de.manifest.json")
            )
    for sid, rel in (
        ("gene_families", "gene_families/gene_families.manifest.json"),
        ("gene_lookup", "gene_lookup/gene_lookup.manifest.json"),
        ("cross_model", "cross_model/cross_model.manifest.json"),
        ("merged_models", "merged_models/merged_models.manifest.json"),
        ("peaks_de", "peaks_de/peaks_de.manifest.json"),
        ("qc", "qc/qc.manifest.json"),
        ("annotation_coverage", "annotation_coverage/annotation_coverage.manifest.json"),
        ("wgcna", "wgcna/wgcna.manifest.json"),
        (
            "advanced_clustering",
            "advanced_clustering/advanced_clustering.manifest.json",
        ),
        ("enrichment_summary", "enrichment_summary/enrichment_summary.manifest.json"),
    ):
        if enabled.get(sid):
            overview_inputs.append(result_root(rel))
    for slug in slugs:
        if enabled.get("de_comparison"):
            overview_inputs.append(
                result_root(f"models/{slug}/de_comparison/de_comparison.manifest.json")
            )
    overview_rels = [
        "index.html",
        "overview/overview.manifest.json",
        "overview/overview_data.json",
        "overview/findings.tsv",
        "overview/findings.json",
        "overview/family_summary.tsv",
    ]
    add_step(
        "overview",
        kind="reports",
        scope="global",
        applicable=True,
        depends_on=overview_deps,
        inputs=overview_inputs,
        outputs_results_rel=overview_rels,
        outputs_root=[result_root(r) for r in overview_rels],
    )

    # run_manifest (provenance of the whole run: config/plan/git/env/checksums)
    run_manifest_step_ids = (
        ["prepare", "de", "heatmaps", "indetails", "kegg_viz"]
        + [
            f"enrichment_{db}_{kind}"
            for db in ENRICHMENT_DBS for kind in ("classic", "trends")
        ]
        + ["enrichment_topgo"]
        + [f"profile_{db}" for db in PROFILE_DBS]
        + [
            "summaries", "annotation_resources", "wikipathways_gmt", "qc",
            "annotation_coverage",
            "modern_de_design", "modern_de_de", "modern_de_genesets",
            "modern_de_plots", "modern_de", "de_comparison", "de_excel",
            "enrichplot_viz", "enrichment_summary", "cross_model", "merged_models", "peaks_de", "gene_families", "gene_lookup",
            "gene_panels", "de_uncertainty", "enrichment_modules",
            "pathway_activity_de", "plant_annotation", "regulator_activity",
            "contrast_meta", "robustness", "isoform_dtu",
            "external_validation", "reporting_checklist", "wgcna",
            "survival", "time_course", "batch_sensitivity",
            "advanced_clustering", "unwanted_variation", "bias_diagnostics", "reports", "dashboard", "overview",
        ]
    )
    run_manifest_deps = [
        sid for sid in run_manifest_step_ids if enabled.get(sid)
    ]
    add_step(
        "run_manifest",
        kind="provenance",
        scope="global",
        applicable=True,
        depends_on=run_manifest_deps,
        inputs=["config/config.yaml", profile_file_path, annotation_manifest_in],
        outputs_results_rel=["run_manifest.json"],
        outputs_root=[result_root("run_manifest.json")],
    )

    step_order = list(STEP_ORDER)
    steps = {sid: step_defs[sid] for sid in step_order if sid in step_defs}

    # ---- expected outputs (same ordering as historical check_results) ----
    model_manifests = {
        slug: model_manifest_entries(slug, enabled) for slug in slugs
    }
    top_manifests = top_manifest_entries(enabled)
    expected_reports = report_entries(slugs, enabled)

    resource_outputs = []
    if enabled.get("annotation_resources") and annotation_manifest_in:
        resource_outputs.append({
            "step": "annotation_resources",
            "path": annotation_manifest_in,
        })
    if enabled.get("wikipathways_gmt"):
        resource_outputs.append({
            "step": "wikipathways_gmt",
            "path": wp_gmt_in,
        })

    # ---- top-level plan --------------------------------------------------
    profile_meta = _profile_source_info(root, profile.get("profile_key") is not None)
    profile_meta["warning"] = (
        "organism/species missing: profile unresolved, legacy defaults assumed"
        if profile.get("unresolved") else None
    )
    # Explicit large-dataset reporting policy (issue #90): deterministic
    # activation state/reason/thresholds are recorded in the plan and visible
    # to every report generator/check; canonical statistics are never changed.
    large_dataset_metrics = collect_dataset_metrics(root, cfg)
    large_dataset_state = resolve_large_dataset_state(
        cfg.get("large_dataset") if "large_dataset" in cfg else None,
        metrics=large_dataset_metrics,
    )
    large_dataset_state["policy_table"] = large_dataset_policy_table()
    plan = {
        "schema_version": PLAN_SCHEMA_VERSION,
        "species": cfg.get("species"),
        "results_dir": results_dir,
        "log_dir": log_dir,
        "organism": copy.deepcopy(profile),
        "input_mode": input_mode_meta,
        "profile_source": profile_meta,
        "models": models,
        "model_slugs": slugs,
        "steps": steps,
        "enabled_steps": [sid for sid in step_order if enabled.get(sid)],
        "dependencies": {
            sid: list(steps[sid]["depends_on"]) for sid in step_order if sid in steps
        },
        "skip_reasons": {
            sid: skip_reasons[sid] for sid in step_order if sid in skip_reasons
        },
        "large_dataset": large_dataset_state,
        "inputs": {
            "samples": samples_in,
            "parameters_file": params_in,
            "annotations": cfg_input(cfg.get("annotations")),
            "analyses_groups": cfg_input(cfg.get("analyses_groups")),
            "wgcna_groups": wgcna_groups_in,
            "counts": {
                "dir": counts.get("dir", "counts_data"),
                "suffix": counts.get("suffix", ".txt"),
                "table": counts.get("table"),
                "fractional_policy": counts.get("fractional_policy", "reject"),
                "cache": counts.get("cache", "auto"),
                "merge_samples_separator": cfg.get("merge_samples_separator", ","),
                "resolved_inputs": counts_inputs,
            },
            "modern_de": {
                "features": resolve_modern_features(cfg, input_mode=input_mode),
                "gene_sets": resolve_modern_gene_sets(
                    cfg, profile, input_mode=input_mode
                ),
                "skipped_features": (
                    [
                        {
                            "feature": f,
                            "status": "not_applicable_for_input_mode",
                            "reason": (
                                "miRNA mode: mRNA gene-set/pathway enrichment features "
                                "are skipped (direct miRNA GO enrichment is not assumed)"
                            ),
                        }
                        for f in _MIRNA_SKIPPED_MODERN_FEATURES
                        if f in (cfg.get("modern_de") or {}).get(
                            "features", MODERN_FEATURES_DEFAULT
                        ) or f in MODERN_FEATURES_DEFAULT
                    ]
                    if mirna_mode
                    else []
                ),
            },
            "mirna_annotation": copy.deepcopy(cfg.get("mirna_annotation") or {}),
            "input_mode": {
                "input_type": cfg.get("input_type"),
                "mirna_mode": cfg.get("mirna_mode"),
                "mirna_detection": copy.deepcopy(cfg.get("mirna_detection") or {}),
            },
            "paired": copy.deepcopy(cfg.get("paired") or {}),
            "cross_model": copy.deepcopy(cfg.get("cross_model") or {}),
            "merged_models": copy.deepcopy(cfg.get("merged_models") or []),
            "peaks_de": copy.deepcopy(cfg.get("peaks_de") or {}),
            "dashboard": copy.deepcopy(cfg.get("dashboard") or {}),
            "gene_families": copy.deepcopy(cfg.get("gene_families") or {}),
            "gene_panels": copy.deepcopy(cfg.get("gene_panels") or {}),
            "de_uncertainty": copy.deepcopy(cfg.get("de_uncertainty") or {}),
            "enrichment_modules": copy.deepcopy(cfg.get("enrichment_modules") or {}),
            "pathway_activity_de": copy.deepcopy(cfg.get("pathway_activity_de") or {}),
            "plant_annotation": copy.deepcopy(cfg.get("plant_annotation") or {}),
            "regulator_activity": copy.deepcopy(cfg.get("regulator_activity") or {}),
            "contrast_meta": copy.deepcopy(cfg.get("contrast_meta") or {}),
            "robustness": copy.deepcopy(cfg.get("robustness") or {}),
            "isoform_dtu": copy.deepcopy(cfg.get("isoform_dtu") or {}),
            "external_validation": copy.deepcopy(cfg.get("external_validation") or {}),
            "reporting_checklist": copy.deepcopy(cfg.get("reporting_checklist") or {}),
            "overview": copy.deepcopy(cfg.get("overview") or {}),
            "de_excel": copy.deepcopy(cfg.get("de_excel") or {}),
            "enrichment_summary": copy.deepcopy(es_normalized or {}),
            "survival": copy.deepcopy(cfg.get("survival") or {}),
            "time_course": copy.deepcopy(cfg.get("time_course") or {}),
            "batch_sensitivity": copy.deepcopy(cfg.get("batch_sensitivity") or {}),
            "advanced_clustering": copy.deepcopy(cfg.get("advanced_clustering") or {}),
            "unwanted_variation": copy.deepcopy(cfg.get("unwanted_variation") or {}),
            "bias_diagnostics": copy.deepcopy(cfg.get("bias_diagnostics") or {}),
            "large_dataset": copy.deepcopy(cfg.get("large_dataset") or {}),
        },
        "expected_outputs": {
            "model_manifests": model_manifests,
            "top_manifests": top_manifests,
            "run_manifest": (
                {"path": "run_manifest.json", "runs_dir": "runs"}
                if enabled.get("run_manifest") else None
            ),
            "reports": expected_reports,
            "resources": resource_outputs,
            "all_results_outputs": [
                rel
                for sid in step_order
                if sid in steps
                for rel in steps[sid].get("results_outputs", [])
            ],
        },
        "resources": {
            "organism_profiles": {
                "file": profile_meta["path"],
                "sha256": profile_meta["sha256"],
                "profile_key": profile.get("profile_key"),
                "code": profile.get("code"),
                "name": profile.get("name"),
                "kingdom": profile.get("kingdom"),
                "legacy": legacy_profile,
                "input_mode": input_mode,
            },
            "annotation": _annotation_resource_info(cfg, root, profile),
            "mirna_annotation": copy.deepcopy(input_resolution.get("annotation") or {}),
            "skipped_mrna_only_resources": (
                [
                    {
                        "step": sid,
                        "status": "not_applicable_for_input_mode",
                        "reason": (skip_reasons.get(sid) or {}).get("detail"),
                    }
                    for sid in sorted(skip_reasons)
                    if (skip_reasons.get(sid) or {}).get("code")
                    in (
                        _SKIP_NOT_APPLICABLE_MODE,
                        _SKIP_ANNOTATION_UNAVAILABLE,
                    )
                ]
                if mirna_mode
                else []
            ),
            "wikipathways": _wikipathways_resource_info(cfg, root),
            "consistency": _consistency_info(cfg),
        },
    }
    # Optional preset/migration metadata is emitted only when relevant so the
    # historical default plan for explicit configs remains byte-identical.
    if preset_name is not None:
        preset_spec = PRESETS[preset_name]
        plan["preset"] = {
            "name": preset_spec.name,
            "description": preset_spec.description,
            "steps": list(preset_spec.steps),
        }
    if migration["migration_needed"]:
        plan["migration"] = migration
    if model_overrides_meta is not None:
        plan["model_overrides"] = model_overrides_meta
    return plan


def validate_analysis_plan(plan):
    """Minimal structural validation of an exported analysis plan."""
    if not isinstance(plan, dict):
        raise ValueError("Analysis plan must be a JSON object")
    version = plan.get("schema_version")
    if isinstance(version, bool) or not isinstance(version, int) or version != PLAN_SCHEMA_VERSION:
        raise ValueError(f"Analysis plan schema_version must be integer {PLAN_SCHEMA_VERSION}")
    for key in (
        "organism", "input_mode", "models", "steps", "enabled_steps", "dependencies",
        "inputs", "expected_outputs", "resources", "skip_reasons",
    ):
        if key not in plan:
            raise ValueError(f"Analysis plan is missing required field {key!r}")
    mode_meta = plan.get("input_mode")
    if not isinstance(mode_meta, dict):
        raise ValueError("Analysis plan `input_mode` must be an object")
    if mode_meta.get("mode") not in ("mrna", "mirna"):
        raise ValueError(
            f"Analysis plan input_mode.mode must be 'mrna' or 'mirna', got {mode_meta.get('mode')!r}"
        )
    if mode_meta.get("source") not in ("explicit", "auto"):
        raise ValueError(
            "Analysis plan input_mode.source must be 'explicit' or 'auto', "
            f"got {mode_meta.get('source')!r}"
        )
    if not isinstance(plan["steps"], dict):
        raise ValueError("Analysis plan `steps` must be an object")
    mo = plan.get("model_overrides")
    if mo is not None:
        if not isinstance(mo, dict):
            raise ValueError("Analysis plan `model_overrides` must be an object")
        if not isinstance(mo.get("whitelist_version"), int) or isinstance(
            mo.get("whitelist_version"), bool
        ):
            raise ValueError(
                "Analysis plan model_overrides.whitelist_version must be an integer"
            )
        if not isinstance(mo.get("models"), dict):
            raise ValueError("Analysis plan model_overrides.models must be an object")
    return plan


def plan_report_summary(plan, slug=None):
    """Compact plan summary embedded into Quarto report parameter files."""
    plan = validate_analysis_plan(plan)
    enabled = []
    skipped = []
    for sid, step in plan["steps"].items():
        if step.get("enabled"):
            enabled.append(sid)
        else:
            reason = step.get("skip_reason") or {}
            skipped.append({
                "step": sid,
                "code": reason.get("code"),
                "detail": reason.get("detail"),
            })
    organism = plan.get("organism", {}) or {}
    mode_meta = plan.get("input_mode", {}) or {}
    detection = mode_meta.get("detection") or {}
    annotation = mode_meta.get("annotation") or {}
    out = {
        "schema_version": plan.get("schema_version"),
        "organism": {
            "profile_key": organism.get("profile_key"),
            "code": organism.get("code"),
            "name": organism.get("name"),
            "legacy": bool(organism.get("legacy", True)),
        },
        "input_mode": {
            "mode": mode_meta.get("mode", "mrna"),
            "source": mode_meta.get("source", "auto"),
            "labels": mode_meta.get("labels")
            or {"feature": "gene", "feature_transition": "gene"},
            "detection": {
                "status": detection.get("status"),
                "threshold": detection.get("threshold"),
                "ambiguous_min_fraction": detection.get("ambiguous_min_fraction"),
                "minimum_features": detection.get("minimum_features"),
                "n_features": detection.get("n_features"),
                "n_mirna_features": detection.get("n_mirna_features"),
                "mirna_fraction": detection.get("mirna_fraction"),
                "identifier_classes": detection.get("identifier_classes") or {},
                "feature_source": detection.get("feature_source"),
                "unsupported_organism": bool(detection.get("unsupported_organism")),
                "ambiguous": bool(detection.get("ambiguous")),
                "reason": detection.get("reason"),
            },
            "annotation": {
                "configured": bool(annotation.get("configured")),
                "status": annotation.get("status"),
                "table_path": (annotation.get("table") or {}).get("path"),
                "table_url": (annotation.get("table") or {}).get("url"),
                "target_genes_configured": bool(
                    (annotation.get("target_genes") or {}).get("configured")
                ),
                "direct_annotation_configured": bool(
                    (annotation.get("direct_annotation") or {}).get("configured")
                ),
                "enrichment_policy": annotation.get("enrichment_policy") or {},
            },
        },
        "enabled_steps": enabled,
        "skipped_steps": skipped,
    }
    paired = (plan.get("inputs", {}) or {}).get("paired")
    if isinstance(paired, dict) and paired.get("subject_column"):
        out["paired"] = {
            "subject_column": str(paired.get("subject_column")),
            "condition_column": (
                str(paired["condition_column"])
                if paired.get("condition_column") else None
            ),
            "design": str(paired.get("design") or "auto"),
            "subject_effect": str(paired.get("subject_effect") or "fixed"),
        }
    large_dataset = plan.get("large_dataset")
    if isinstance(large_dataset, dict) and large_dataset:
        out["large_dataset"] = {
            key: copy.deepcopy(large_dataset.get(key))
            for key in (
                "policy_version", "policy_doc", "activation_rule", "configured",
                "mode", "active", "reason_code", "reason", "seed", "thresholds",
                "caps", "metrics", "threshold_checks", "triggered",
            )
            if key in large_dataset
        }
    if slug is not None:
        out["model_steps"] = list(
            (plan.get("expected_outputs", {}).get("model_manifests", {}) or {}).get(slug, {}).keys()
        )
    mo = plan.get("model_overrides")
    if isinstance(mo, dict):
        if slug is not None:
            meta = (mo.get("models") or {}).get(slug)
            if isinstance(meta, dict):
                out["model_overrides"] = copy.deepcopy(meta)
        else:
            out["model_overrides"] = copy.deepcopy(mo)
    return out


def write_analysis_plan(path, plan):
    """Atomically write analysis_plan.json."""
    validate_analysis_plan(plan)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(plan, fh, ensure_ascii=False, indent=2, sort_keys=False, default=str)
            fh.write("\n")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()
    return str(path)


def default_plan_path(cfg, root=None):
    root = _default_root(root)
    results_dir = Path(str(cfg.get("results_dir", "results") or "results"))
    base = results_dir if results_dir.is_absolute() else root / results_dir
    return base / PLAN_FILENAME


def export_analysis_plan(cfg, root=None, out_path=None, **kwargs):
    """Build and write the analysis plan; returns (plan, written_path)."""
    root = _default_root(root)
    plan = build_analysis_plan(cfg, root, **kwargs)
    out = Path(out_path) if out_path is not None else default_plan_path(cfg, root)
    write_analysis_plan(out, plan)
    return plan, out


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Build/export the shared organism-aware analysis_plan.json"
    )
    ap.add_argument("--root", default=None, help="Project root (default: repository root)")
    ap.add_argument("--config", default=None, help="Config YAML (default: <root>/config/config.yaml)")
    ap.add_argument("--configfile", action="append", default=[],
                    help="Override YAML merged over --config (repeatable)")
    ap.add_argument("--out", default=None,
                    help="Output JSON path (default: <root>/<results_dir>/analysis_plan.json)")
    args = ap.parse_args(argv)

    root = Path(args.root).resolve() if args.root else _default_root()
    config_path = Path(args.config) if args.config else root / "config" / "config.yaml"
    if not config_path.is_absolute():
        config_path = Path.cwd() / config_path
    if not config_path.exists():
        print(f"error: config not found: {config_path}", file=sys.stderr)
        return 1
    try:
        cfg = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
        if not isinstance(cfg, dict):
            raise ValueError("config file must contain a YAML mapping")
        if args.configfile:
            scripts_dir = root / "workflow" / "scripts"
            if str(scripts_dir) not in sys.path:
                sys.path.insert(0, str(scripts_dir))
            from config_validation import merge_config_dicts
            for raw in args.configfile:
                op = Path(raw)
                if not op.is_absolute():
                    op = Path.cwd() / op
                if not op.exists():
                    raise ValueError(f"override config not found: {op}")
                override = yaml.safe_load(op.read_text(encoding="utf-8")) or {}
                if not isinstance(override, dict):
                    raise ValueError(f"override config {op} must contain a YAML mapping")
                cfg = merge_config_dicts(cfg, override)
        plan = build_analysis_plan(cfg, root)
        out = Path(args.out) if args.out else default_plan_path(cfg, root)
        write_analysis_plan(out, plan)
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(f"Wrote {out} (analysis_plan schema v{PLAN_SCHEMA_VERSION}, "
          f"{len(plan['enabled_steps'])} enabled steps, "
          f"{len(plan['skip_reasons'])} skipped)")
    if plan.get("preset"):
        print(f"Preset: {plan['preset']['name']}")
    migration = plan.get("migration") or {}
    if migration.get("migration_needed"):
        print(f"warning: {migration.get('message')}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
