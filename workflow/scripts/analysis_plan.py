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
  * ``not_configured``              - opt-in step has no `survival:` block;
  * ``not_required``                - resource rule not needed by enabled steps.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import re
import sys
from pathlib import Path

import yaml

PLAN_SCHEMA_VERSION = 1
PLAN_FILENAME = "analysis_plan.json"

ENRICHMENT_DBS = [
    "go", "kegg", "reactome", "disease_ontology", "wikipathways",
    "disgenet", "ncg",
]
PROFILE_DBS = ["go", "kegg", "reactome", "topgo", "topgo_enriched"]
MODERN_FEATURES = [
    "deseq2", "limma_voom", "limma_trend", "fgsea", "gsva", "ssgsea", "plots",
]
MODERN_DE_STAGE_IDS = (
    "modern_de_design", "modern_de_de", "modern_de_genesets", "modern_de_plots",
)

# Canonical publication outputs (results-relative) produced by the global
# `publication` step.  Keep this list in sync with
# workflow/scripts/publication.py:PUBLICATION_OUTPUTS.
PUBLICATION_STEP_OUTPUTS = (
    "publication/publication.manifest.json",
    "publication/methods.md",
    "publication/methods.docx",
    "publication/software_versions.tsv",
    "publication/references.bib",
    "publication/supplementary_tables/samples.tsv",
    "publication/supplementary_tables/sample_groups.tsv",
    "publication/supplementary_tables/models_design.tsv",
    "publication/supplementary_tables/de_methods.tsv",
    "publication/supplementary_tables/de_comparison.tsv",
    "publication/supplementary_tables/qc_summary.tsv",
    "publication/supplementary_tables/resources_timings.tsv",
    "publication/supplementary_tables/skipped_fallbacks.tsv",
)

LEGACY_MODEL_STEPS = ("de", "heatmaps", "indetails", "kegg_viz")
LEGACY_GLOBAL_STEPS = ("prepare", "summaries")

_SKIP_NOT_APPLICABLE = "not_applicable_for_organism"
_SKIP_DISABLED = "disabled_by_config"
_SKIP_PREREQ = "missing_prerequisite"
_SKIP_NOT_CONFIGURED = "not_configured"
_SKIP_NOT_REQUIRED = "not_required"


# ---------------------------------------------------------------------------
# Basic helpers
# ---------------------------------------------------------------------------
def _default_root(root=None):
    if root is None:
        return Path(__file__).resolve().parents[2]
    return Path(root)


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
    if path is None:
        return None
    p = Path(str(path))
    root = Path(root)
    try:
        if not p.is_absolute():
            p = root / p
        rel = p.resolve().relative_to(root.resolve())
        return rel.as_posix()
    except Exception:
        try:
            return p.resolve().as_posix()
        except Exception:
            return p.as_posix().replace("\\", "/")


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


def normalized_sha256(data):
    """SHA-256 of bytes/str with CRLF/CR line endings normalized to LF.

    Used for plan/snapshot drift checks so the same logical content hashes
    identically on Windows and Linux checkouts.
    """
    if isinstance(data, str):
        data = data.encode("utf-8")
    data = bytes(data).replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(data).hexdigest()


def _file_sha256(path, normalize_newlines=True):
    """SHA-256 of file contents, normalizing text line endings to LF.

    Plan metadata (organism profiles YAML, annotation manifest JSON,
    WikiPathways GMT) must hash identically on Windows/Linux checkouts where
    git's autocrlf yields CRLF or LF working-tree files.  Pass
    ``normalize_newlines=False`` only for binary payloads.
    """
    if not normalize_newlines:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest()
    h = hashlib.sha256()
    pending_cr = False
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            if pending_cr:
                chunk = b"\r" + chunk
                pending_cr = False
            if chunk.endswith(b"\r"):
                chunk = chunk[:-1]
                pending_cr = True
            chunk = chunk.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
            h.update(chunk)
    if pending_cr:
        h.update(b"\n")
    return h.hexdigest()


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


def resolve_modern_features(cfg):
    md = cfg.get("modern_de", {}) if isinstance(cfg.get("modern_de"), dict) else {}
    feats = md.get("features", MODERN_FEATURES)
    if isinstance(feats, str):
        feats = [f.strip() for f in feats.split(",") if f.strip()]
    feats = list(feats or [])
    return [f for f in MODERN_FEATURES if f in feats]


def resolve_modern_gene_sets(cfg, profile):
    """Effective gene set collections for modern DE (organism-aware)."""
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
        models.append(entry)
    return models


# ---------------------------------------------------------------------------
# Step flags
# ---------------------------------------------------------------------------
def _lookup_step_flag(cfg, path, default):
    node = cfg.get("steps", {}) or {}
    for key in str(path).split("."):
        if not isinstance(node, dict) or key not in node:
            return bool(default), "default"
        node = node[key]
    if node is None:
        return bool(default), "default"
    return bool(node), "config"


def _flag_mapping(cfg):
    flags = {}
    for sid, flag, default in [
        ("prepare", "prepare", True),
        ("de", "de", True),
        ("heatmaps", "heatmaps", True),
        ("indetails", "indetails", True),
        ("kegg_viz", "kegg_viz", True),
        ("summaries", "summaries", True),
        ("modern_de", "modern_de", True),
        ("de_comparison", "de_comparison", True),
        ("de_excel", "de_excel", True),
        ("enrichplot_viz", "enrichplot_viz", True),
        ("cross_model", "cross_model", True),
        ("gene_lookup", "gene_lookup", True),
        ("reports", "reports", True),
        ("dashboard", "dashboard", True),
        ("wgcna", "wgcna", False),
        ("annotation_coverage", "annotation_coverage", True),
        ("qc", "qc", True),
        ("survival", "survival", False),
        ("time_course", "time_course", False),
        ("run_manifest", "run_manifest", True),
        ("publication", "publication", True),
    ]:
        flags[sid] = (flag, *_lookup_step_flag(cfg, flag, default))
    for db in ENRICHMENT_DBS:
        for kind in ("classic", "trends"):
            sid = f"enrichment_{db}_{kind}"
            flag = f"enrichment.{db}_{kind}"
            flags[sid] = (flag, *_lookup_step_flag(cfg, flag, False))
    flags["enrichment_topgo"] = (
        "enrichment.topgo", *_lookup_step_flag(cfg, "enrichment.topgo", False)
    )
    for db in PROFILE_DBS:
        sid = f"profile_{db}"
        flag = f"expression_profiles.{db}"
        flags[sid] = (flag, *_lookup_step_flag(cfg, flag, False))
    return flags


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

    URLs are resolved/cached by the R step, but local paths must be real
    declared Snakemake inputs so editing them triggers regeneration.  Returns
    absolute Path objects in declaration order (deduplicated).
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

    if not isinstance(profile, dict):
        return out
    for ent in _entries(profile.get("custom_gene_sets")):
        _add(ent.get("path"))
    for ent in _entries(profile.get("id_mappings") or profile.get("id_mapping")):
        _add(ent.get("path"))
        if str(ent.get("method") or "").strip().lower() == "diamond":
            _add(ent.get("query_fasta"))
            _add(ent.get("subject_fasta"))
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
        "id_mapping",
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

    legacy_applicable = bool(profile.get("legacy", True))
    profile_key = profile.get("profile_key")
    profile_label = profile_key or profile.get("code") or "?"
    models = resolve_models(cfg)
    slugs = [m["slug"] for m in models]
    results_dir = str(cfg.get("results_dir", "results") or "results")
    log_dir = str(cfg.get("log_dir", "logs") or "logs")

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
        if not legacy_applicable:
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
    if not flag_val:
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
    if flag_val:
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
    annotation_needed = bool(
        enabled["modern_de"]
        or enabled["enrichplot_viz"]
        or enabled["annotation_coverage"]
        or (enabled["wgcna"] and not legacy_applicable)
    )
    enabled["annotation_resources"] = annotation_needed
    if not annotation_needed:
        skip_reasons["annotation_resources"] = _skip(
            _SKIP_NOT_REQUIRED, "no enabled step requires the annotation cache"
        )
    gene_sets_profile = [str(g) for g in (profile.get("gene_sets", []) or [])]
    legacy_wp = any(
        enabled.get(f"enrichment_wikipathways_{kind}", False)
        for kind in ("classic", "trends")
    )
    wp_needed = bool(
        legacy_wp
        or (annotation_needed and "wikipathways" in gene_sets_profile)
    )
    enabled["wikipathways_gmt"] = wp_needed
    if not wp_needed:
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

    design_inputs = [samples_in, *counts_inputs, annotation_manifest_in]
    if legacy_applicable:
        design_inputs += [
            result_root("Startup.Data.rds"),
            result_root("CPMs.tsv"),
        ]
    rels, outs = _stage_rels("design")
    add_step(
        "modern_de_design",
        kind="modern",
        scope="per_model",
        applicable=True,
        depends_on=["annotation_resources"] + (["prepare"] if legacy_applicable else []),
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
    modern_inputs = [samples_in, *counts_inputs, annotation_manifest_in]
    if legacy_applicable:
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
    for slug in slugs:
        de_excel_inputs.append(
            result_root(f"models/{slug}/modern/modern_de.manifest.json")
        )
    if legacy_applicable:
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
    enrichplot_inputs.append(annotation_manifest_in)
    if legacy_applicable and enabled.get("de"):
        for slug in slugs:
            enrichplot_inputs.append(
                result_root(f"models/{slug}/de/de.manifest.json")
            )
    enrichplot_deps = ["modern_de", "annotation_resources"]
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
    gene_lookup_inputs.append("config/config.yaml")
    gene_lookup_deps = ["modern_de"] + [
        sid for sid in ("annotation_resources", "annotation_coverage",
                        "de_comparison", "wgcna")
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

    # wgcna
    wgcna_inputs = [wgcna_groups_in]
    if legacy_applicable:
        wgcna_inputs += [
            result_root("CPMs.tsv"),
            result_root("Startup.Data.rds"),
        ]
    else:
        wgcna_inputs += [annotation_manifest_in, samples_in, *counts_inputs]
    add_step(
        "wgcna",
        kind="wgcna",
        scope="global",
        applicable=True,
        depends_on=["prepare"] if legacy_applicable else ["annotation_resources"],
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
    if enabled.get("modern_de") or enabled.get("enrichplot_viz"):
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
    if enabled.get("cross_model"):
        reports_inputs.append(result_root("cross_model/cross_model.manifest.json"))
    if enabled.get("gene_lookup"):
        reports_inputs.append(result_root("gene_lookup/gene_lookup.manifest.json"))
    if enabled.get("survival"):
        reports_inputs.append(result_root("survival/survival.manifest.json"))
    if enabled.get("time_course"):
        reports_inputs.append(result_root("time_course/time_course.manifest.json"))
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
    if enabled.get("cross_model"):
        report_ids.append("cross_model")
    if enabled.get("gene_lookup"):
        report_ids.append("gene_lookup")
    if enabled.get("survival"):
        report_ids.append("survival")
    if enabled.get("time_course"):
        report_ids.append("time_course")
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
            "enrichplot_viz", "cross_model", "gene_lookup", "wgcna", "survival",
            "time_course", "reports", "dashboard",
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

    step_order = [
        "prepare", "de", "heatmaps", "indetails", "kegg_viz",
    ]
    step_order += [
        f"enrichment_{db}_{kind}"
        for db in ENRICHMENT_DBS for kind in ("classic", "trends")
    ]
    step_order += ["enrichment_topgo"]
    step_order += [f"profile_{db}" for db in PROFILE_DBS]
    step_order += [
        "summaries", "annotation_resources", "wikipathways_gmt",
        "qc", "annotation_coverage",
        "modern_de_design", "modern_de_de", "modern_de_genesets",
        "modern_de_plots", "modern_de", "de_comparison", "de_excel",
        "enrichplot_viz", "cross_model", "gene_lookup", "wgcna", "survival",
        "time_course", "reports", "dashboard", "run_manifest", "publication",
    ]
    steps = {sid: step_defs[sid] for sid in step_order if sid in step_defs}

    # ---- expected outputs (same ordering as historical check_results) ----
    model_manifests = {slug: {} for slug in slugs}
    for slug in slugs:
        mp = model_manifests[slug]
        if enabled.get("modern_de"):
            mp["modern"] = f"models/{slug}/modern/modern_de.manifest.json"
        if enabled.get("de_comparison"):
            mp["de_comparison"] = f"models/{slug}/de_comparison/de_comparison.manifest.json"
        if enabled.get("de_excel"):
            mp["de_excel"] = f"models/{slug}/de_excel/de_excel.manifest.json"
        if enabled.get("enrichplot_viz"):
            mp["enrichplot"] = f"models/{slug}/enrichplot/enrichplot.manifest.json"
        if enabled.get("de"):
            mp["de"] = f"models/{slug}/de/de.manifest.json"
        for key in ("heatmaps", "indetails", "kegg_viz"):
            if enabled.get(key):
                mp[key] = f"models/{slug}/{key}/{key}.manifest.json"
        for db in ENRICHMENT_DBS:
            for kind in ("classic", "trends"):
                sid = f"enrichment_{db}_{kind}"
                if enabled.get(sid):
                    mp[sid] = f"models/{slug}/{sid}/{sid}.manifest.json"
        if enabled.get("enrichment_topgo"):
            mp["enrichment_topgo"] = (
                f"models/{slug}/enrichment_topgo/enrichment_topgo.manifest.json"
            )
        for db in PROFILE_DBS:
            sid = f"profile_{db}"
            if enabled.get(sid):
                mp[sid] = f"models/{slug}/{sid}/{sid}.manifest.json"

    top_manifests = []
    if enabled.get("prepare"):
        top_manifests.append({
            "label": "(prepare)", "step": "prepare",
            "path": "prepare.manifest.json",
        })
    if enabled.get("summaries"):
        top_manifests.append({
            "label": "(summaries)", "step": "summaries",
            "path": "summaries/summaries.manifest.json",
        })
    if enabled.get("wgcna"):
        top_manifests.append({
            "label": "(wgcna)", "step": "wgcna",
            "path": "wgcna/wgcna.manifest.json",
        })
    if enabled.get("annotation_coverage"):
        top_manifests.append({
            "label": "(annotation_coverage)", "step": "annotation_coverage",
            "path": "annotation_coverage/annotation_coverage.manifest.json",
        })
    if enabled.get("qc"):
        top_manifests.append({
            "label": "(qc)", "step": "qc",
            "path": "qc/qc.manifest.json",
        })
    if enabled.get("de_excel"):
        top_manifests.append({
            "label": "(de_excel)", "step": "de_excel",
            "path": "de_excel/de_excel.manifest.json",
        })
    if enabled.get("survival"):
        top_manifests.append({
            "label": "(survival)", "step": "survival",
            "path": "survival/survival.manifest.json",
        })
    if enabled.get("time_course"):
        top_manifests.append({
            "label": "(time_course)", "step": "time_course",
            "path": "time_course/time_course.manifest.json",
        })
    if enabled.get("cross_model"):
        top_manifests.append({
            "label": "(cross_model)", "step": "cross_model",
            "path": "cross_model/cross_model.manifest.json",
        })
    if enabled.get("gene_lookup"):
        top_manifests.append({
            "label": "(gene_lookup)", "step": "gene_lookup",
            "path": "gene_lookup/gene_lookup.manifest.json",
        })

    if enabled.get("dashboard"):
        top_manifests.append({
            "label": "(dashboard)", "step": "dashboard",
            "path": "dashboard/dashboard.manifest.json",
        })
    if enabled.get("run_manifest"):
        top_manifests.append({
            "label": "(run_manifest)", "step": "run_manifest",
            "path": "run_manifest.json",
        })
    if enabled.get("publication"):
        top_manifests.append({
            "label": "(publication)", "step": "publication",
            "path": "publication/publication.manifest.json",
        })

    expected_reports = []
    if enabled.get("reports"):
        for slug in slugs:
            expected_reports.append({
                "label": slug, "step": "reports", "slug": slug,
                "path": f"models/{slug}/report/model_report.html",
            })
        expected_reports.append({
            "label": "(summary)", "step": "reports", "slug": None,
            "path": "reports/summary_report.html",
        })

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
    plan = {
        "schema_version": PLAN_SCHEMA_VERSION,
        "species": cfg.get("species"),
        "results_dir": results_dir,
        "log_dir": log_dir,
        "organism": copy.deepcopy(profile),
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
                "features": resolve_modern_features(cfg),
                "gene_sets": resolve_modern_gene_sets(cfg, profile),
            },
            "paired": copy.deepcopy(cfg.get("paired") or {}),
            "cross_model": copy.deepcopy(cfg.get("cross_model") or {}),
            "dashboard": copy.deepcopy(cfg.get("dashboard") or {}),
            "de_excel": copy.deepcopy(cfg.get("de_excel") or {}),
            "survival": copy.deepcopy(cfg.get("survival") or {}),
            "time_course": copy.deepcopy(cfg.get("time_course") or {}),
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
                "legacy": legacy_applicable,
            },
            "annotation": _annotation_resource_info(cfg, root, profile),
            "wikipathways": _wikipathways_resource_info(cfg, root),
            "consistency": _consistency_info(cfg),
        },
    }
    return plan


def validate_analysis_plan(plan):
    """Minimal structural validation of an exported analysis plan."""
    if not isinstance(plan, dict):
        raise ValueError("Analysis plan must be a JSON object")
    version = plan.get("schema_version")
    if isinstance(version, bool) or not isinstance(version, int) or version != PLAN_SCHEMA_VERSION:
        raise ValueError(f"Analysis plan schema_version must be integer {PLAN_SCHEMA_VERSION}")
    for key in (
        "organism", "models", "steps", "enabled_steps", "dependencies",
        "inputs", "expected_outputs", "resources", "skip_reasons",
    ):
        if key not in plan:
            raise ValueError(f"Analysis plan is missing required field {key!r}")
    if not isinstance(plan["steps"], dict):
        raise ValueError("Analysis plan `steps` must be an object")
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
    out = {
        "schema_version": plan.get("schema_version"),
        "organism": {
            "profile_key": organism.get("profile_key"),
            "code": organism.get("code"),
            "name": organism.get("name"),
            "legacy": bool(organism.get("legacy", True)),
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
    if slug is not None:
        out["model_steps"] = list(
            (plan.get("expected_outputs", {}).get("model_manifests", {}) or {}).get(slug, {}).keys()
        )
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
    return 0


if __name__ == "__main__":
    sys.exit(main())
