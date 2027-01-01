# Shared variables and helper functions for all rules.

import os
import re
import sys
import json
import glob
import base64
import yaml

import pandas as pd

WORKFLOW_DIR = os.path.join(ROOT, "workflow")
SCRIPTS_DIR = os.path.join(WORKFLOW_DIR, "scripts")

if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)
from config_validation import format_validation_report, validate_workflow_config
from analysis_plan import (
    ENRICHMENT_DBS as PLAN_ENRICHMENT_DBS,
    MODERN_FEATURES as PLAN_MODERN_FEATURES,
    PROFILE_DBS as PLAN_PROFILE_DBS,
    PUBLICATION_STEP_OUTPUTS,
    annotation_pin_local_inputs,
    build_analysis_plan,
    custom_annotation_local_inputs,
    resolve_modern_features as _plan_modern_features,
    resolve_modern_gene_sets as _plan_modern_gene_sets,
)
from correlation_config import effective_correlation_raw
from input_mode import (
    mirna_annotation_local_inputs as _plan_mirna_annotation_local_inputs,
)
from step_registry import MIRNA_SKIPPED_MODERN_FEATURES, effective_flag_value
from i18n import resolve_locale as _resolve_locale
from model_overrides import (
    effective_model_section as _effective_model_section,
    effective_modern_de_settings as _effective_modern_de_settings,
    model_metadata as _model_overrides_model_metadata,
    resolution_summary as _model_overrides_resolution_summary,
    resolve_model_overrides as _resolve_model_overrides,
)


def report_locale():
    """Effective UI/report locale from config (`ui.locale`/`reports.locale`/`locale`)."""
    return _resolve_locale(config)


def reporting_redaction_config():
    """Effective reporting/redaction policy wrapper (issue #52).

    Includes the configured samples path so report generators can resolve
    sample identifiers/sensitive metadata columns without scanning inputs.
    """
    reporting = config.get("reporting")
    if not isinstance(reporting, dict):
        reporting = {}
    return {"reporting": reporting, "samples": config.get("samples")}


def reporting_redaction_b64():
    """Base64 JSON wrapper for R report scripts (`--redaction-b64`)."""
    return base64.b64encode(
        json.dumps(
            reporting_redaction_config(), ensure_ascii=False, default=str
        ).encode("utf-8")
    ).decode("ascii")

try:
    from snakemake.exceptions import WorkflowError
except Exception:  # pragma: no cover - standalone parsing
    WorkflowError = ValueError

# Fail fast on schema violations, unknown config keys, duplicate/invalid
# models, missing predictors and drift between Excel / YAML / TSV.  When
# Snakemake merges --configfile overrides over config/config.yaml, the
# effective experiment is classified: resource-only/execution overrides still
# enforce the base consistency hashes, while replacement experiment overrides
# never apply base hashes (they use their own consistency block if present,
# otherwise the check is explicitly waived and recorded in the report).
try:
    _loaded_cfgfiles = [
        os.path.abspath(str(p)) for p in list(getattr(workflow, "configfiles", []) or [])
    ]
except Exception:
    _loaded_cfgfiles = []
try:
    VALIDATION_REPORT = validate_workflow_config(
        config,
        ROOT,
        configfiles=_loaded_cfgfiles,
        base_config_path=os.path.join(ROOT, "config", "config.yaml"),
    )
except ValueError as exc:
    raise WorkflowError(str(exc))
print(format_validation_report(VALIDATION_REPORT), file=sys.stderr)

RESULTS = config.get("results_dir", "results").rstrip("/")
LOGS = config.get("log_dir", "logs")
ANALYSIS_PLAN_TARGET = os.path.join(RESULTS, "analysis_plan.json")


def _root_path(path):
    """Resolve a configured path relative to the project root."""
    p = str(path)
    return p if os.path.isabs(p) else os.path.join(ROOT, p)


# Raw Snakemake benchmark files live under logs/ (not results/) so they never
# alter canonical result manifests or check_results.py expectations.
BENCHMARK_DIR = os.path.join(LOGS, "benchmarks")
BENCHMARK_SUMMARY_DIR = os.path.join(BENCHMARK_DIR, "summary")
CONFIG_SOURCES = list(dict.fromkeys(
    [os.path.abspath(os.path.join(ROOT, "config", "config.yaml"))]
    + [os.path.abspath(str(p)) for p in _loaded_cfgfiles]
))

MODELS = config.get("models", [])
MODEL_NAMES = [m["name"] for m in MODELS]
SLUG_TO_MODEL = {m["slug"]: m["name"] for m in MODELS}
MODEL_TO_SLUG = {m["name"]: m["slug"] for m in MODELS}
MODEL_BY_SLUG = {m["slug"]: m for m in MODELS}

# Snakemake writes benchmark files after the job process exits; ensure their
# directories exist even on older/edge Snakemake versions or run-only rules.
try:
    os.makedirs(_root_path(BENCHMARK_DIR), exist_ok=True)
    for _bench_model in MODELS:
        os.makedirs(
            _root_path(os.path.join(BENCHMARK_DIR, "models", _bench_model["slug"])),
            exist_ok=True,
        )
except OSError:
    pass


def model_spec_b64(slug):
    """Pass the per-model design specification (formula/coefficient/contrast/
    reference_levels/paired/correlation) from config to the R scripts."""
    m = MODEL_BY_SLUG.get(slug, {"name": SLUG_TO_MODEL.get(slug, slug), "slug": slug})
    spec = {k: m[k] for k in ("name", "slug", "formula", "coefficient", "contrast",
                              "reference_levels", "paired")
            if k in m and m[k] is not None}
    corr = effective_correlation_raw(config, m)
    if corr is not None:
        spec["correlation"] = corr
    return base64.b64encode(json.dumps(spec, ensure_ascii=False, default=str).encode("utf-8")).decode("ascii")


def model_correlation_precomputed_inputs(slug):
    """Declared precomputed correlation table input(s) for a model, if any."""
    m = MODEL_BY_SLUG.get(slug, {"name": SLUG_TO_MODEL.get(slug, slug), "slug": slug})
    raw = effective_correlation_raw(config, m)
    if not isinstance(raw, dict) or not raw.get("enabled", False):
        return []
    pc = raw.get("precomputed")
    if not isinstance(pc, dict):
        return []
    path = pc.get("path")
    if not isinstance(path, str) or not path.strip():
        return []
    p = path.strip()
    if not os.path.isabs(p):
        p = os.path.join(ROOT, p)
    return [norm_smk_path(p)]


def norm_smk_path(path):
    """Normalise generated input paths to forward slashes (Snakemake-safe)."""
    return str(path).replace("\\", "/")


def script_list(*names):
    """Workflow scripts tracked as rule inputs so code changes trigger reruns."""
    return [os.path.join(SCRIPTS_DIR, n) for n in names]


def norm_smk_paths(paths):
    return [norm_smk_path(p) for p in paths]


def _deep_merge(base, override):
    """Compatibility wrapper around the shared analysis_plan.deep_merge."""
    from analysis_plan import deep_merge as _shared_deep_merge
    return _shared_deep_merge(base, override)


def _find_profile_key(profiles, key):
    """Compatibility wrapper around the shared analysis_plan resolver."""
    from analysis_plan import find_profile_key as _shared_find_profile_key
    return _shared_find_profile_key(profiles, key)


def resolve_organism_profile(cfg, root):
    """Resolve profile via shared analysis_plan logic (single source of truth)."""
    import sys as _sys
    scripts_dir = os.path.join(root, "workflow", "scripts")
    if scripts_dir not in _sys.path:
        _sys.path.insert(0, scripts_dir)
    from analysis_plan import resolve_organism_profile as _shared_resolve
    return _shared_resolve(cfg, root)


ORGANISM = resolve_organism_profile(config, ROOT)
ORGANISM_KEY = ORGANISM.get("profile_key", ORGANISM.get("code"))
ORGANISM_CODE = ORGANISM.get("code")
LEGACY_ENABLED = bool(ORGANISM.get("legacy", True))
ANALYSIS_PLAN = build_analysis_plan(config, ROOT, profile=ORGANISM)
MODEL_OVERRIDES = _resolve_model_overrides(config, profile=ORGANISM, strict=True)
ORGANISM_B64 = base64.b64encode(
    json.dumps(ORGANISM, ensure_ascii=False, default=str).encode("utf-8")
).decode("ascii")
INPUT_MODE = (ANALYSIS_PLAN.get("input_mode") or {}).get("mode", "mrna")


def input_mode_b64():
    """Base64 compact input-mode metadata (mode/source/detection/labels)."""
    return base64.b64encode(
        json.dumps(ANALYSIS_PLAN.get("input_mode") or {}, ensure_ascii=False,
                   default=str).encode("utf-8")
    ).decode("ascii")


def mirna_annotation_config_b64():
    """Base64 configured `mirna_annotation` block for R annotation builder."""
    return base64.b64encode(
        json.dumps(config.get("mirna_annotation") or {}, ensure_ascii=False,
                   default=str).encode("utf-8")
    ).decode("ascii")


def model_overrides_manifest_b64(slug):
    """Base64 JSON provenance metadata for one model ('' when not configured)."""
    meta = _model_overrides_model_metadata(MODEL_OVERRIDES, slug)
    if meta is None:
        return ""
    return base64.b64encode(
        json.dumps(meta, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def model_overrides_joint_b64():
    """Base64 JSON resolution summary for multi-model (joint) consumers."""
    summary = _model_overrides_resolution_summary(MODEL_OVERRIDES)
    if summary is None:
        return ""
    return base64.b64encode(
        json.dumps(summary, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def model_overrides_report_metadata(slug):
    """Per-model override provenance embedded into model report params."""
    return _model_overrides_model_metadata(MODEL_OVERRIDES, slug)


def model_overrides_report_summary():
    """All-model override provenance embedded into summary report params."""
    return _model_overrides_resolution_summary(MODEL_OVERRIDES)

ANNOTATION_CDIR = os.path.join(ROOT, "resources", "annotation_cache", ORGANISM_CODE)
ANNOTATION_MANIFEST = os.path.join(ANNOTATION_CDIR, "annotation.manifest.json")
ANNOTATION_COVERAGE_DIR = os.path.join(RESULTS, "annotation_coverage")
ANNOTATION_COVERAGE_MANIFEST = os.path.join(ANNOTATION_COVERAGE_DIR, "annotation_coverage.manifest.json")

wildcard_constraints:
    model = "|".join(re.escape(m["slug"]) for m in MODELS) if MODELS else r"[A-Za-z0-9_]+",
    database = r"[a-z0-9_]+",
    db = r"(go|kegg|reactome|disease_ontology|wikipathways|disgenet|ncg|topgo|topgo_enriched)",
    kind = r"(classic|trends)"


def model_dir(wildcards):
    """Directory with canonical per-model results."""
    return os.path.join(RESULTS, "models", wildcards.model)


def step_enabled(path, default=None):
    """Look up a nested boolean flag in config['steps'].

    Resolution order is explicit config flag > named ``preset`` > canonical
    registry default (shared with analysis_plan/config_validation).
    """
    return effective_flag_value(config, path, default)


def manifest_path(slug, step_key):
    return os.path.join(RESULTS, "models", slug, step_key, f"{step_key}.manifest.json")


def plan_step_state(step_id):
    """Resolved plan entry for a step (shared by DAG/reports/checks)."""
    return ANALYSIS_PLAN["steps"].get(step_id)


def plan_model_manifests(slug):
    """Enabled per-model manifest paths (results-relative) for one slug."""
    return ANALYSIS_PLAN["expected_outputs"]["model_manifests"].get(slug, {})


def _plan_manifest_targets(manifest_key):
    targets = []
    for m in MODELS:
        rel = plan_model_manifests(m["slug"]).get(manifest_key)
        if rel:
            targets.append(os.path.join(RESULTS, rel))
    return targets


def enabled_models(step_path, default=True):
    """Model slugs for a plan-enabled per-model step (legacy/modern)."""
    state = plan_step_state(step_path)
    if state is not None:
        if not state.get("enabled"):
            return []
        return [m["slug"] for m in MODELS]
    if not LEGACY_ENABLED or not step_enabled(step_path, default):
        return []
    return [m["slug"] for m in MODELS]


ENRICHMENT_DBS = PLAN_ENRICHMENT_DBS
PROFILE_DBS = PLAN_PROFILE_DBS


def enrichment_targets(include_topgo=True):
    targets = []
    for m in MODELS:
        mp = plan_model_manifests(m["slug"])
        for db in ENRICHMENT_DBS:
            for kind in ("classic", "trends"):
                key = f"enrichment_{db}_{kind}"
                if key in mp:
                    targets.append(os.path.join(RESULTS, mp[key]))
        if include_topgo and "enrichment_topgo" in mp:
            targets.append(os.path.join(RESULTS, mp["enrichment_topgo"]))
    return targets


def profile_targets():
    targets = []
    for m in MODELS:
        mp = plan_model_manifests(m["slug"])
        for db in PROFILE_DBS:
            key = f"profile_{db}"
            if key in mp:
                targets.append(os.path.join(RESULTS, mp[key]))
    return targets


def per_model_targets(step_key, flag_path=None):
    state = plan_step_state(step_key)
    if state is not None and not state.get("enabled"):
        return []
    targets = []
    for m in MODELS:
        rel = plan_model_manifests(m["slug"]).get(step_key)
        if rel:
            targets.append(os.path.join(RESULTS, rel))
    return targets


def legacy_de_manifests():
    return _plan_manifest_targets("de")


def legacy_prepare_targets():
    state = plan_step_state("prepare")
    if state is not None and state.get("enabled"):
        return [os.path.join(RESULTS, "prepare.manifest.json")]
    return []


def legacy_step_targets():
    """All enabled per-model legacy step manifests (used by summaries rule)."""
    targets = []
    for m in MODELS:
        for key, rel in plan_model_manifests(m["slug"]).items():
            if key in ("modern", "enrichplot", "de_comparison", "de_excel"):
                continue
            targets.append(os.path.join(RESULTS, rel))
    return targets


MODERN_FEATURES = PLAN_MODERN_FEATURES


def modern_de_features(slug=None):
    if slug is None:
        return _plan_modern_features(config, input_mode=INPUT_MODE)
    feats = list(
        _effective_modern_de_settings(
            config, slug, profile=ORGANISM, resolution=MODEL_OVERRIDES
        )["features"]
    )
    if str(INPUT_MODE).lower() == "mirna":
        feats = [f for f in feats if f not in MIRNA_SKIPPED_MODERN_FEATURES]
    return feats


def modern_de_targets():
    return _plan_manifest_targets("modern")


def qc_models_b64():
    """Pass configured model specs (design fields included) to the QC step."""
    return base64.b64encode(
        json.dumps(MODELS, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def qc_config_b64():
    """Pass optional `qc:` thresholds/pairing overrides to the QC step."""
    return base64.b64encode(
        json.dumps(config.get("qc", {}) or {}, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def paired_config_b64():
    """Pass optional `paired:` study-design metadata to QC and modern_de design."""
    return base64.b64encode(
        json.dumps(config.get("paired", {}) or {}, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def de_comparison_config_b64():
    """Pass optional `de_comparison:` thresholds to the comparison step."""
    return base64.b64encode(
        json.dumps(config.get("de_comparison", {}) or {}, ensure_ascii=False,
                   default=str).encode("utf-8")
    ).decode("ascii")


def de_comparison_model_config_b64(slug):
    """Pass effective `de_comparison:` thresholds for one model (issue #92)."""
    effective = _effective_model_section(
        config, slug, "de_comparison", resolution=MODEL_OVERRIDES
    )
    return base64.b64encode(
        json.dumps(effective or {}, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def de_comparison_targets():
    """Per-model manifests of the enabled de_comparison step."""
    return _plan_manifest_targets("de_comparison")


def effective_config_b64():
    """Pass the effective (merged) Snakemake config to Python steps.

    Rules that invoke helper scripts via ``--config <base yaml>`` would
    otherwise ignore experiment overrides supplied with ``--configfile``
    (e.g. replacement experiments); this helper serialises the effective
    in-memory config so scripts see exactly what Snakemake resolved.
    """
    return base64.b64encode(
        json.dumps(config, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def de_excel_config_b64():
    """Pass optional `de_excel:` options (top_n/thresholds/limits) to the step."""
    return base64.b64encode(
        json.dumps(config.get("de_excel", {}) or {}, ensure_ascii=False,
                   default=str).encode("utf-8")
    ).decode("ascii")


def de_excel_model_config_b64(slug):
    """Pass effective `de_excel:` options for one model (issue #92)."""
    effective = _effective_model_section(
        config, slug, "de_excel", resolution=MODEL_OVERRIDES
    )
    return base64.b64encode(
        json.dumps(effective or {}, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def de_excel_model_targets():
    """Per-model de_excel manifests of the enabled de_excel step."""
    return _plan_manifest_targets("de_excel")


def de_excel_joint_targets():
    """Joint multi-model de_excel manifest target (results/de_excel/)."""
    state = plan_step_state("de_excel")
    if state is not None and not state.get("enabled"):
        return []
    if state is None and not step_enabled("de_excel"):
        return []
    return [os.path.join(RESULTS, "de_excel", "de_excel.manifest.json")]


def de_excel_targets():
    """All enabled de_excel targets (per-model + joint workbooks)."""
    return de_excel_model_targets() + de_excel_joint_targets()


def de_excel_legacy_inputs():
    """Explicit legacy CPMs.tsv/prepare manifest inputs (only for legacy organisms)."""
    if not LEGACY_ENABLED:
        return {}
    prep = plan_step_state("prepare")
    if prep is not None and not prep.get("enabled"):
        return {}
    return {
        "legacy_cpm": norm_smk_path(os.path.join(RESULTS, "CPMs.tsv")),
        "legacy_prepare_manifest": norm_smk_path(os.path.join(RESULTS, "prepare.manifest.json")),
    }


def de_excel_selection_inputs():
    """Optional de_excel gene_order_file input (issue #86) so edits rerun the step."""
    cfg = config.get("de_excel", {}) if isinstance(config.get("de_excel"), dict) else {}
    val = cfg.get("gene_order_file")
    if isinstance(val, str) and val.strip():
        return {"gene_order_file": norm_smk_path(_root_path(val.strip()))}
    return {}


def de_excel_inputs(wildcards):
    """Per-model de_excel inputs: active modern manifest + config/samples/plan."""
    slug = wildcards.model
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "samples": norm_smk_path(os.path.join(ROOT, config["samples"])),
        "plan": norm_smk_path(ANALYSIS_PLAN_TARGET),
        "modern": norm_smk_path(os.path.join(
            RESULTS, "models", slug, "modern", "modern_de.manifest.json"
        )),
        "scripts": norm_smk_paths(script_list(
            "step_de_excel.py", "de_excel.py", "rule_de_excel.py",
            "large_dataset.py", "model_overrides.py"
        )),
    }
    inputs.update(de_excel_selection_inputs())
    inputs.update(de_excel_legacy_inputs())
    return inputs


def de_excel_joint_inputs(wildcards=None):
    """Joint de_excel inputs: every active modern manifest + config/samples/plan."""
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "samples": norm_smk_path(os.path.join(ROOT, config["samples"])),
        "plan": norm_smk_path(ANALYSIS_PLAN_TARGET),
        "scripts": norm_smk_paths(script_list(
            "step_de_excel.py", "de_excel.py", "rule_de_excel.py",
            "large_dataset.py", "model_overrides.py"
        )),
    }
    for m in MODELS:
        inputs["modern_" + m["slug"]] = norm_smk_path(os.path.join(
            RESULTS, "models", m["slug"], "modern", "modern_de.manifest.json"
        ))
    inputs.update(de_excel_selection_inputs())
    inputs.update(de_excel_legacy_inputs())
    return inputs


def qc_inputs(wildcards=None):
    return {
        "samples": os.path.join(ROOT, config["samples"]),
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "scripts": script_list(
            "step_qc.R", "common.R", "count_io.R", "count_cache.R",
            "report_redaction.R"
        ),
    }


def qc_targets():
    if not step_enabled("qc"):
        return []
    return [os.path.join(RESULTS, "qc", "qc.manifest.json")]


def cross_model_models_b64():
    """Pass configured model names/slugs to the cross-model step."""
    return base64.b64encode(
        json.dumps(MODELS, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def cross_model_config_b64():
    """Pass optional `cross_model:` thresholds/options to the cross-model step."""
    return base64.b64encode(
        json.dumps(config.get("cross_model", {}) or {}, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def cross_model_targets():
    state = plan_step_state("cross_model")
    if state is not None and not state.get("enabled"):
        return []
    if state is None and not step_enabled("cross_model"):
        return []
    return [os.path.join(RESULTS, "cross_model", "cross_model.manifest.json")]


def cross_model_inputs(wildcards=None):
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "scripts": script_list("step_cross_model.R", "cross_model.R", "common.R",
                               "analysis_plan.py", "report_redaction.R"),
    }
    for m in MODELS:
        inputs["modern_" + m["slug"]] = os.path.join(
            RESULTS, "models", m["slug"], "modern", "modern_de.manifest.json"
        )
    return inputs


def merged_models_targets():
    """Opt-in conservative merged-model consensus step target (issue #82)."""
    state = plan_step_state("merged_models")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(
                RESULTS, "merged_models", "merged_models.manifest.json"
            ))]
        return []
    raw = config.get("merged_models")
    if step_enabled("merged_models", False) and isinstance(raw, list) and raw:
        return [norm_smk_path(os.path.join(
            RESULTS, "merged_models", "merged_models.manifest.json"
        ))]
    return []


def merged_models_inputs(wildcards=None):
    """Declared inputs of the merged_models rule (referenced member manifests)."""
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "plan": norm_smk_path(ANALYSIS_PLAN_TARGET),
        "scripts": norm_smk_paths(script_list(
            "merged_models.py", "gene_panels.py", "de_method_registry.py",
            "de_method_registry.json", "analysis_plan.py",
        )),
    }
    for i, cfg_file in enumerate(CONFIG_SOURCES):
        inputs[f"config_source_{i}"] = norm_smk_path(cfg_file)
    refs = set()
    raw = config.get("merged_models")
    if isinstance(raw, list):
        for item in raw:
            if not isinstance(item, dict):
                continue
            for member in item.get("members") or []:
                if isinstance(member, dict):
                    ref = member.get("model")
                    if isinstance(ref, str) and ref.strip():
                        refs.add(ref.strip())
    for m in MODELS:
        if not refs or m.get("slug") in refs or m.get("name") in refs:
            inputs[f"modern_{m['slug']}"] = norm_smk_path(os.path.join(
                RESULTS, "models", m["slug"], "modern", "modern_de.manifest.json"
            ))
    return inputs


def peaks_de_targets():
    """Opt-in peak-level DE and peak-to-gene aggregation target (issue #89)."""
    state = plan_step_state("peaks_de")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(
                RESULTS, "peaks_de", "peaks_de.manifest.json"
            ))]
        return []
    raw = config.get("peaks_de")
    cfg_ok = (
        isinstance(raw, dict)
        and bool(str(raw.get("peak_table") or "").strip())
        and bool(str(raw.get("gtf") or "").strip())
    )
    if step_enabled("peaks_de", False) and cfg_ok:
        return [norm_smk_path(os.path.join(
            RESULTS, "peaks_de", "peaks_de.manifest.json"
        ))]
    return []


def peaks_de_inputs(wildcards=None):
    """Declared inputs of the peaks_de rule (config, scripts, peak table, GTF)."""
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "plan": norm_smk_path(ANALYSIS_PLAN_TARGET),
        "scripts": norm_smk_paths(script_list(
            "peaks_de.py", "step_peaks_de_de.R", "analysis_plan.py",
        )),
    }
    for i, cfg_file in enumerate(CONFIG_SOURCES):
        inputs[f"config_source_{i}"] = norm_smk_path(cfg_file)
    raw = config.get("peaks_de") if isinstance(config.get("peaks_de"), dict) else {}
    for key, label in (("peak_table", "peak_table"), ("gtf", "gtf")):
        val = raw.get(key) if isinstance(raw, dict) else None
        if isinstance(val, str) and val.strip():
            candidate = _root_path(val.strip())
            if os.path.exists(candidate):
                inputs[label] = norm_smk_path(candidate)
    samples = config.get("samples")
    if isinstance(samples, str) and samples.strip():
        candidate = _root_path(samples.strip())
        if os.path.exists(candidate):
            inputs["samples"] = norm_smk_path(candidate)
    return inputs


def gene_families_config():
    """Optional `gene_families:` options mapping passed to the families step."""
    raw = config.get("gene_families", {})
    return raw if isinstance(raw, dict) else {}


def gene_families_threads():
    """Threads requested for DIAMOND projection / de novo fallback."""
    raw = gene_families_config()
    shared = raw.get("shared_db") if isinstance(raw.get("shared_db"), dict) else {}
    diamond = shared.get("diamond") if isinstance(shared.get("diamond"), dict) else {}
    fallback = shared.get("fallback_de_novo") if isinstance(shared.get("fallback_de_novo"), dict) else {}
    for value in (
        diamond.get("threads"),
        fallback.get("threads"),
    ):
        try:
            if value is not None and int(value) >= 1:
                return int(value)
        except (TypeError, ValueError):
            pass
    return 1


def gene_families_mem_mb():
    raw = gene_families_config()
    default = 8000 if raw.get("shared_db") else 2000
    try:
        return int(config.get("resources", {}).get("gene_families_mem_mb", default))
    except (TypeError, ValueError, AttributeError):
        return default


def gene_families_targets():
    state = plan_step_state("gene_families")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(RESULTS, "gene_families", "gene_families.manifest.json"))]
        return []
    if not step_enabled("gene_families"):
        return []
    return [norm_smk_path(os.path.join(RESULTS, "gene_families", "gene_families.manifest.json"))]


def gene_families_inputs(wildcards=None):
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "organisms": norm_smk_path(
            _root_path(
                (ANALYSIS_PLAN.get("profile_source") or {}).get("path")
                or os.path.join("workflow", "organisms.yaml")
            )
        ),
        "scripts": norm_smk_paths(script_list(
            "rule_gene_families.py", "gene_families.py", "gene_family_db.py", "analysis_plan.py"
        )),
    }
    if (plan_step_state("annotation_resources") or {}).get("enabled"):
        inputs["annotation_manifest"] = norm_smk_path(ANNOTATION_MANIFEST)
    gf_cfg = gene_families_config()
    for key in ("custom_table", "import_orthogroups"):
        val = gf_cfg.get(key)
        if isinstance(val, str) and val.strip() and not val.strip().lower().startswith(
            ("http://", "https://")
        ):
            inputs[key] = norm_smk_path(_root_path(val.strip()))
    shared_cfg = gf_cfg.get("shared_db")
    shared_path = shared_cfg if isinstance(shared_cfg, str) else (
        shared_cfg.get("path") if isinstance(shared_cfg, dict) else None
    )
    if isinstance(shared_path, str) and shared_path.strip() and not shared_path.strip().lower().startswith(
        ("http://", "https://")
    ):
        shared_base = _root_path(shared_path.strip())
        for i, rel in enumerate((
            "manifest.json", "species_registry.tsv", "families.tsv",
            "members.tsv", "protein_family.tsv", "reference_proteins.faa",
        )):
            inputs[f"shared_db_{i}"] = norm_smk_path(os.path.join(shared_base, rel))
    query_fasta = gf_cfg.get("query_fasta") or ORGANISM.get("proteins_fasta") or ORGANISM.get("proteome_fasta")
    if isinstance(query_fasta, str) and query_fasta.strip() and not query_fasta.strip().lower().startswith(
        ("http://", "https://")
    ):
        inputs["query_fasta"] = norm_smk_path(_root_path(query_fasta.strip()))
    return inputs


def gene_lookup_models_b64():
    """Pass configured model names/slugs to the gene_lookup step."""
    return base64.b64encode(
        json.dumps(MODELS, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def gene_lookup_targets():
    state = plan_step_state("gene_lookup")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(RESULTS, "gene_lookup", "gene_lookup.manifest.json"))]
        return []
    if not step_enabled("gene_lookup"):
        return []
    return [norm_smk_path(os.path.join(RESULTS, "gene_lookup", "gene_lookup.manifest.json"))]


def gene_panels_config():
    """Optional `gene_panels:` options mapping passed to the panels step."""
    raw = config.get("gene_panels", {})
    return raw if isinstance(raw, dict) else {}


def gene_panels_config_b64():
    """Pass optional `gene_panels:` options to the step (effective config)."""
    return base64.b64encode(
        json.dumps(gene_panels_config(), ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def gene_panels_models_b64():
    """Pass configured model names/slugs/contrasts to the gene_panels step."""
    return base64.b64encode(
        json.dumps(MODELS, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def gene_panels_targets():
    state = plan_step_state("gene_panels")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(RESULTS, "gene_panels", "gene_panels.manifest.json"))]
        return []
    if step_enabled("gene_panels", False):
        return [norm_smk_path(os.path.join(RESULTS, "gene_panels", "gene_panels.manifest.json"))]
    if gene_panels_config().get("enabled") is True:
        return [norm_smk_path(os.path.join(RESULTS, "gene_panels", "gene_panels.manifest.json"))]
    return []


def gene_panels_inputs(wildcards=None):
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "plan": norm_smk_path(ANALYSIS_PLAN_TARGET),
        "scripts": norm_smk_paths(script_list(
            "rule_gene_panels.py", "gene_panels.py", "analysis_plan.py"
        )),
    }
    for i, cfg_file in enumerate(CONFIG_SOURCES):
        inputs[f"config_source_{i}"] = norm_smk_path(cfg_file)
    for m in MODELS:
        mp = plan_model_manifests(m["slug"])
        modern_rel = mp.get("modern") or f"models/{m['slug']}/modern/modern_de.manifest.json"
        inputs[f"modern_{m['slug']}"] = _plan_result_path(modern_rel)
        if (plan_step_state("enrichplot_viz") or {}).get("enabled"):
            rel = mp.get("enrichplot")
            if rel:
                inputs[f"enrichplot_{m['slug']}"] = _plan_result_path(rel)
    if (plan_step_state("annotation_resources") or {}).get("enabled"):
        inputs["annotation_manifest"] = norm_smk_path(ANNOTATION_MANIFEST)
    if (plan_step_state("gene_families") or {}).get("enabled"):
        inputs["gene_families_manifest"] = norm_smk_path(os.path.join(
            RESULTS, "gene_families", "gene_families.manifest.json"
        ))
    for i, p in enumerate(custom_annotation_local_inputs(ORGANISM, ROOT)):
        inputs[f"custom_input_{i}"] = norm_smk_path(p)
    return inputs


ADVANCED_STEP_NAMES = (
    "de_uncertainty", "enrichment_modules", "pathway_activity_de",
    "plant_annotation", "regulator_activity", "contrast_meta",
    "robustness", "isoform_dtu", "external_validation",
    "reporting_checklist",
)


def advanced_step_targets(step):
    state = plan_step_state(step)
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(RESULTS, step, f"{step}.manifest.json"))]
        return []
    if not step_enabled(step, False):
        return []
    return [norm_smk_path(os.path.join(RESULTS, step, f"{step}.manifest.json"))]


def advanced_all_targets():
    out = []
    for step in ADVANCED_STEP_NAMES:
        out.extend(advanced_step_targets(step))
    return out


def advanced_step_inputs_for(step):
    """Return a zero/wildcard-arg input callable for Snakemake unpack()."""
    def _inputs(wildcards=None):
        return advanced_step_inputs(step)
    return _inputs


def advanced_step_inputs(step):
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "plan": norm_smk_path(ANALYSIS_PLAN_TARGET),
        "scripts": norm_smk_paths(script_list(
            "advanced_steps.py", "step_pathway_activity_de.R",
            "step_robustness.R", "step_isoform_dtu.R", "gene_panels.py",
            "analysis_plan.py",
        )),
    }
    for i, cfg_file in enumerate(CONFIG_SOURCES):
        inputs[f"config_source_{i}"] = norm_smk_path(cfg_file)
    for m in MODELS:
        mp = plan_model_manifests(m["slug"])
        modern_rel = mp.get("modern") or f"models/{m['slug']}/modern/modern_de.manifest.json"
        inputs[f"modern_{m['slug']}"] = _plan_result_path(modern_rel)
    if (plan_step_state("annotation_resources") or {}).get("enabled"):
        inputs["annotation_manifest"] = norm_smk_path(ANNOTATION_MANIFEST)
    if (plan_step_state("gene_families") or {}).get("enabled"):
        inputs["gene_families_manifest"] = norm_smk_path(os.path.join(
            RESULTS, "gene_families", "gene_families.manifest.json"
        ))
    for i, p in enumerate(custom_annotation_local_inputs(ORGANISM, ROOT)):
        inputs[f"custom_input_{i}"] = norm_smk_path(p)
    if step == "isoform_dtu":
        iso_cfg = config.get("isoform_dtu") or {}
        tc = iso_cfg.get("transcript_counts") if isinstance(iso_cfg, dict) else None
        if isinstance(tc, str) and tc.strip():
            inputs["transcript_counts"] = norm_smk_path(_root_path(tc.strip()))
    if step == "regulator_activity":
        reg_cfg = config.get("regulator_activity") or {}
        prm = reg_cfg.get("plantregmap_file") if isinstance(reg_cfg, dict) else None
        if isinstance(prm, str) and prm.strip():
            inputs["plantregmap_file"] = norm_smk_path(_root_path(prm.strip()))
    return inputs


def wgcna_targets():
    state = plan_step_state("wgcna")
    if state is not None and state.get("enabled"):
        return [os.path.join(RESULTS, "wgcna", "wgcna.manifest.json")]
    return []


def dashboard_config():
    """Optional `dashboard:` options mapping passed to the dashboard step."""
    raw = config.get("dashboard", {})
    return raw if isinstance(raw, dict) else {}


def _plan_result_path(rel):
    """Join a plan results-relative POSIX path (Snakemake-safe slashes)."""
    parts = [p for p in str(rel).replace("\\", "/").split("/") if p]
    return norm_smk_path(os.path.join(RESULTS, *parts))


def _plan_result_path(rel):
    """Join a plan results-relative POSIX path (Snakemake-safe slashes)."""
    parts = [p for p in str(rel).replace("\\", "/").split("/") if p]
    return norm_smk_path(os.path.join(RESULTS, *parts))


def overview_config():
    """Optional `overview:` thresholds/caps passed to the overview step."""
    raw = config.get("overview", {})
    return raw if isinstance(raw, dict) else {}


def overview_targets():
    state = plan_step_state("overview")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(RESULTS, "overview", "overview.manifest.json"))]
        return []
    if not step_enabled("overview"):
        return []
    return [norm_smk_path(os.path.join(RESULTS, "overview", "overview.manifest.json"))]


def overview_inputs(wildcards=None):
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "plan": norm_smk_path(os.path.join(RESULTS, "analysis_plan.json")),
        "scripts": norm_smk_paths(script_list(
            "rule_overview.py", "overview.py", "overview_template.html",
            "analysis_plan.py", "report_redaction.py", "large_dataset.py"
        )),
    }
    for m in MODELS:
        mp = plan_model_manifests(m["slug"])
        for key in ("modern",):
            rel = mp.get(key)
            if rel:
                inputs[f"model_{m['slug']}_{key}"] = _plan_result_path(rel)
    for item in (ANALYSIS_PLAN.get("expected_outputs", {}) or {}).get(
        "top_manifests", []
    ) or []:
        step = item.get("step")
        rel = item.get("path")
        if rel and step in (
            "gene_families", "gene_lookup", "cross_model", "qc",
            "annotation_coverage", "wgcna", "dashboard",
        ):
            inputs[f"global_{step}"] = _plan_result_path(rel)
    return inputs


def dashboard_targets():
    state = plan_step_state("dashboard")
    if state is not None:
        if state.get("enabled"):
            return [os.path.join(RESULTS, "dashboard", "dashboard.manifest.json")]
        return []
    if step_enabled("dashboard"):
        return [os.path.join(RESULTS, "dashboard", "dashboard.manifest.json")]
    return []


def dashboard_inputs(wildcards=None):
    """Declared inputs of the offline dashboard rule.

    Only active manifests from the analysis plan are referenced (no directory
    scans): modern/de_comparison/enrichplot per-model manifests and the
    enabled global manifests consumed by the dashboard generator.
    """
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "scripts": script_list(
            "dashboard.py", "dashboard_template.html", "analysis_plan.py",
            "rule_dashboard.py", "report_redaction.py", "large_dataset.py"
        ),
    }
    samples = config.get("samples")
    if samples:
        sp = str(samples)
        ap = sp if os.path.isabs(sp) else os.path.join(ROOT, sp)
        if os.path.exists(ap):
            inputs["samples"] = ap
    for m in MODELS:
        mp = plan_model_manifests(m["slug"])
        for key in ("modern", "de_comparison", "enrichplot"):
            rel = mp.get(key)
            if rel:
                inputs[f"model_{m['slug']}_{key}"] = _plan_result_path(rel)
    for item in (ANALYSIS_PLAN.get("expected_outputs", {}) or {}).get(
        "top_manifests", []
    ) or []:
        step = item.get("step")
        rel = item.get("path")
        if rel and step in (
            "summaries", "wgcna", "annotation_coverage", "qc", "cross_model"
        ):
            inputs[f"global_{step}"] = _plan_result_path(rel)
    return inputs

def survival_config_b64():
    """Pass the explicit `survival:` configuration to the survival step."""
    return base64.b64encode(
        json.dumps(config.get("survival", {}) or {}, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def survival_targets():
    state = plan_step_state("survival")
    if state is not None:
        if state.get("enabled"):
            return [os.path.join(RESULTS, "survival", "survival.manifest.json")]
        return []
    if not step_enabled("survival"):
        return []
    if not isinstance(config.get("survival"), dict) or not config.get("survival"):
        return []
    return [os.path.join(RESULTS, "survival", "survival.manifest.json")]


def survival_inputs(wildcards=None):
    return {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "samples": os.path.join(ROOT, config["samples"]),
        "scripts": script_list(
            "step_survival.R", "survival.R", "survival_metadata.py", "common.R",
            "count_io.R", "report_redaction.R"
        ),
    }


def time_course_config_b64():
    """Pass explicit `time_course:` + `paired:` metadata to the time_course step.

    `paired` is included so the R step coordinates repeated observations with
    issue #22 exactly as config_validation.py/analysis_plan do (explicit
    subject_column or paired.subject_column fallback recorded as source).
    """
    payload = {
        "time_course": config.get("time_course", {}) or {},
        "paired": config.get("paired", {}) or {},
    }
    return base64.b64encode(
        json.dumps(payload, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def time_course_targets():
    state = plan_step_state("time_course")
    if state is not None:
        if state.get("enabled"):
            return [os.path.join(RESULTS, "time_course", "time_course.manifest.json")]
        return []
    if not step_enabled("time_course"):
        return []
    if not isinstance(config.get("time_course"), dict) or not config.get("time_course"):
        return []
    return [os.path.join(RESULTS, "time_course", "time_course.manifest.json")]


def time_course_inputs(wildcards=None):
    return {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "samples": os.path.join(ROOT, config["samples"]),
        "scripts": script_list(
            "step_time_course.R", "time_course.R", "time_course_metadata.py",
            "common.R", "count_io.R", "report_redaction.R"
        ),
    }


def batch_sensitivity_config_b64():
    """Pass the explicit `batch_sensitivity:` configuration to the step."""
    return base64.b64encode(
        json.dumps(config.get("batch_sensitivity", {}) or {}, ensure_ascii=False,
                   default=str).encode("utf-8")
    ).decode("ascii")


def batch_sensitivity_targets():
    state = plan_step_state("batch_sensitivity")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(
                RESULTS, "batch_sensitivity", "batch_sensitivity.manifest.json"
            ))]
        return []
    if not step_enabled("batch_sensitivity"):
        return []
    if not isinstance(config.get("batch_sensitivity"), dict) or not config.get("batch_sensitivity"):
        return []
    return [norm_smk_path(os.path.join(
        RESULTS, "batch_sensitivity", "batch_sensitivity.manifest.json"
    ))]


def batch_sensitivity_inputs(wildcards=None):
    return {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "samples": norm_smk_path(os.path.join(ROOT, config["samples"])),
        "scripts": norm_smk_paths(script_list(
            "step_batch_sensitivity.R", "batch_sensitivity.R",
            "batch_sensitivity_metadata.py", "common.R", "count_io.R",
            "report_redaction.R",
        )),
    }


def advanced_clustering_config_b64():
    """Pass the explicit `advanced_clustering:` configuration to the step."""
    return base64.b64encode(
        json.dumps(config.get("advanced_clustering", {}) or {}, ensure_ascii=False,
                   default=str).encode("utf-8")
    ).decode("ascii")


def unwanted_variation_config_b64():
    """Pass the explicit `unwanted_variation:` configuration to the step."""
    return base64.b64encode(
        json.dumps(config.get("unwanted_variation", {}) or {}, ensure_ascii=False,
                   default=str).encode("utf-8")
    ).decode("ascii")


def advanced_clustering_targets():
    state = plan_step_state("advanced_clustering")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(
                RESULTS, "advanced_clustering", "advanced_clustering.manifest.json"
            ))]
        return []
    if not step_enabled("advanced_clustering"):
        return []
    if not isinstance(config.get("advanced_clustering"), dict):
        return []
    return [norm_smk_path(os.path.join(
        RESULTS, "advanced_clustering", "advanced_clustering.manifest.json"
    ))]


def advanced_clustering_inputs(wildcards=None):
    return {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "samples": norm_smk_path(os.path.join(ROOT, config["samples"])),
        "scripts": norm_smk_paths(script_list(
            "step_advanced_clustering.R", "advanced_clustering.R",
            "advanced_clustering_metadata.py", "common.R", "count_io.R",
            "report_redaction.R",
        )),
    }


def unwanted_variation_factors_path():
    """Resolved configured factors TSV path (declared Snakemake input)."""
    uv = config.get("unwanted_variation")
    if not isinstance(uv, dict):
        return None
    factors = uv.get("factors_file")
    if not isinstance(factors, str) or not factors.strip():
        return None
    p = factors.strip()
    if not os.path.isabs(p):
        p = os.path.join(ROOT, p)
    return norm_smk_path(p)


def unwanted_variation_targets():
    state = plan_step_state("unwanted_variation")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(
                RESULTS, "unwanted_variation", "unwanted_variation.manifest.json"
            ))]
        return []
    if not step_enabled("unwanted_variation"):
        return []
    if not isinstance(config.get("unwanted_variation"), dict) or not config.get("unwanted_variation"):
        return []
    return [norm_smk_path(os.path.join(
        RESULTS, "unwanted_variation", "unwanted_variation.manifest.json"
    ))]


def unwanted_variation_inputs(wildcards=None):
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "samples": norm_smk_path(os.path.join(ROOT, config["samples"])),
        "scripts": norm_smk_paths(script_list(
            "step_unwanted_variation.R", "unwanted_variation.R",
            "unwanted_variation_metadata.py", "common.R", "count_io.R",
            "report_redaction.R",
        )),
    }
    factors = unwanted_variation_factors_path()
    if factors:
        inputs["factors_file"] = factors
    return inputs


def bias_diagnostics_config_b64():
    """Pass the explicit `bias_diagnostics:` block plus configured models."""
    payload = {
        "bias_diagnostics": config.get("bias_diagnostics", {}) or {},
        "models": config.get("models", []) or [],
    }
    return base64.b64encode(
        json.dumps(payload, ensure_ascii=False, default=str).encode("utf-8")
    ).decode("ascii")


def bias_diagnostics_targets():
    state = plan_step_state("bias_diagnostics")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(
                RESULTS, "bias_diagnostics", "bias_diagnostics.manifest.json"
            ))]
        return []
    if not step_enabled("bias_diagnostics"):
        return []
    if not isinstance(config.get("bias_diagnostics"), dict) or not config.get("bias_diagnostics"):
        return []
    return [norm_smk_path(os.path.join(
        RESULTS, "bias_diagnostics", "bias_diagnostics.manifest.json"
    ))]


def bias_diagnostics_inputs(wildcards=None):
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "samples": norm_smk_path(os.path.join(ROOT, config["samples"])),
        "scripts": norm_smk_paths(script_list(
            "step_bias_diagnostics.R", "bias_diagnostics.R",
            "bias_diagnostics_metadata.py", "common.R", "count_io.R",
            "plot_utils.R", "report_redaction.R",
        )),
    }
    try:
        from bias_diagnostics_metadata import resolve_transcript_lengths_path
        _p, _err, _info = resolve_transcript_lengths_path(config, ROOT)
        if _p is not None and os.path.exists(str(_p)):
            inputs["transcript_lengths"] = norm_smk_path(str(_p))
        elif _info.get("configured_path"):
            _raw = str(_info["configured_path"])
            _abs = _raw if os.path.isabs(_raw) else os.path.join(ROOT, _raw)
            if os.path.exists(_abs):
                inputs["transcript_lengths"] = norm_smk_path(_abs)
    except Exception:
        pass
    _modern_state = plan_step_state("modern_de")
    _modern_on = (_modern_state.get("enabled") if isinstance(_modern_state, dict)
                  else step_enabled("modern_de"))
    if _modern_on:
        for _m in MODELS:
            _rel = plan_model_manifests(_m["slug"]).get("modern")
            if _rel:
                inputs[f"modern_{_m['slug']}"] = norm_smk_path(os.path.join(RESULTS, _rel))
            else:
                inputs[f"modern_{_m['slug']}"] = norm_smk_path(os.path.join(
                    RESULTS, "models", _m["slug"], "modern", "modern_de.manifest.json"
                ))
    _ann_state = plan_step_state("annotation_resources")
    if isinstance(_ann_state, dict) and _ann_state.get("enabled"):
        inputs["annotation_manifest"] = norm_smk_path(ANNOTATION_MANIFEST)
    return inputs


def report_targets():
    state = plan_step_state("reports")
    if state is None or not state.get("enabled"):
        return []
    return [
        os.path.join(RESULTS, item["path"])
        for item in ANALYSIS_PLAN["expected_outputs"].get("reports", [])
    ]


def enrichplot_targets():
    return _plan_manifest_targets("enrichplot")


def enrichment_summary_targets():
    """Opt-in named gene-set profiles/cross-model summary manifest target."""
    state = plan_step_state("enrichment_summary")
    if state is not None:
        if state.get("enabled"):
            return [norm_smk_path(os.path.join(
                RESULTS, "enrichment_summary", "enrichment_summary.manifest.json"
            ))]
        return []
    if not step_enabled("enrichment_summary", False):
        return []
    if not isinstance(config.get("enrichment_summary"), dict) or not config.get("enrichment_summary"):
        return []
    return [norm_smk_path(os.path.join(
        RESULTS, "enrichment_summary", "enrichment_summary.manifest.json"
    ))]


def enrichment_summary_inputs(wildcards=None):
    """Declared inputs of the enrichment_summary rule (active manifests only)."""
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "plan": norm_smk_path(ANALYSIS_PLAN_TARGET),
        "scripts": norm_smk_paths(script_list(
            "enrichment_summary.py", "step_enrichment_summary.py",
            "rule_enrichment_summary.py", "analysis_plan.py"
        )),
    }
    for i, cfg_file in enumerate(CONFIG_SOURCES):
        inputs[f"config_source_{i}"] = norm_smk_path(cfg_file)
    for m in MODELS:
        inputs["modern_" + m["slug"]] = norm_smk_path(os.path.join(
            RESULTS, "models", m["slug"], "modern", "modern_de.manifest.json"
        ))
    if (plan_step_state("annotation_resources") or {}).get("enabled"):
        inputs["annotation_manifest"] = norm_smk_path(ANNOTATION_MANIFEST)
    for i, p in enumerate(custom_annotation_local_inputs(ORGANISM, ROOT)):
        inputs[f"custom_input_{i}"] = norm_smk_path(p)
    return inputs


def modern_gene_sets(slug=None):
    if str(INPUT_MODE).lower() == "mirna":
        return []
    if slug is None:
        return _plan_modern_gene_sets(config, ORGANISM, input_mode=INPUT_MODE)
    return list(
        _effective_modern_de_settings(
            config, slug, profile=ORGANISM, resolution=MODEL_OVERRIDES
        )["gene_sets"]
    )


def annotation_rule_inputs(wildcards=None):
    profile_file = (ANALYSIS_PLAN.get("profile_source") or {}).get("path") or os.path.join(
        "workflow", "organisms.yaml"
    )
    if not os.path.isabs(profile_file):
        profile_file = os.path.join(ROOT, profile_file)
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "organisms": profile_file,
        "scripts": script_list("step_annotation.R", "annotation.R", "annotation_resources.R",
                               "common.R", "analysis_plan.py"),
    }
    for i, cfg_file in enumerate(CONFIG_SOURCES):
        inputs[f"config_source_{i}"] = norm_smk_path(cfg_file)
    gs = [str(g) for g in (ORGANISM.get("gene_sets", []) or [])]
    if "wikipathways" in gs:
        inputs["wp_gmt"] = WIKIPATHWAYS_GMT
    for i, p in enumerate(custom_annotation_local_inputs(ORGANISM, ROOT)):
        inputs[f"custom_input_{i}"] = norm_smk_path(p)
    for i, p in enumerate(annotation_pin_local_inputs(ORGANISM, ROOT)):
        inputs[f"pin_input_{i}"] = norm_smk_path(p)
    for i, p in enumerate(_plan_mirna_annotation_local_inputs(config, ROOT)):
        inputs[f"mirna_input_{i}"] = norm_smk_path(p)
    return inputs


def annotation_coverage_targets():
    state = plan_step_state("annotation_coverage")
    if state is not None:
        return [ANNOTATION_COVERAGE_MANIFEST] if state.get("enabled") else []
    if not step_enabled("annotation_coverage"):
        return []
    return [ANNOTATION_COVERAGE_MANIFEST]


def annotation_coverage_inputs(wildcards=None):
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "organisms": os.path.join(ROOT, "workflow", "organisms.yaml"),
        "manifest": ANNOTATION_MANIFEST,
        "scripts": script_list(
            "step_annotation_coverage.R", "annotation_coverage.R", "common.R",
            "report_redaction.R"
        ),
    }
    try:
        samples = config.get("samples")
        if samples:
            sp = str(samples)
            ap = sp if os.path.isabs(sp) else os.path.join(ROOT, sp)
            if os.path.exists(ap):
                inputs["samples"] = ap
    except Exception:
        pass
    for i, cfg_file in enumerate(CONFIG_SOURCES):
        inputs[f"config_source_{i}"] = norm_smk_path(cfg_file)
    for i, p in enumerate(counts_inputs()):
        inputs[f"counts_{i}"] = p
    return inputs


def pipeline_output_targets():
    """All configured step/report outputs (everything `all` builds, except
    run_manifest/publication ordering is handled by dependency edges)."""
    summaries = []
    if (plan_step_state("summaries") or {}).get("enabled"):
        summaries = [os.path.join(RESULTS, "summaries", "summaries.manifest.json")]
    return (
        legacy_prepare_targets()
        + legacy_de_manifests()
        + per_model_targets("heatmaps", "heatmaps")
        + per_model_targets("indetails", "indetails")
        + enrichment_targets()
        + per_model_targets("kegg_viz", "kegg_viz")
        + profile_targets()
        + annotation_coverage_targets()
        + summaries
        + modern_de_targets()
        + de_comparison_targets()
        + de_excel_targets()
        + enrichplot_targets()
        + enrichment_summary_targets()
        + cross_model_targets()
        + merged_models_targets()
        + peaks_de_targets()
        + gene_families_targets()
        + gene_lookup_targets()
        + gene_panels_targets()
        + advanced_all_targets()
        + wgcna_targets()
        + qc_targets()
        + survival_targets()
        + time_course_targets()
        + batch_sensitivity_targets()
        + advanced_clustering_targets()
        + unwanted_variation_targets()
        + bias_diagnostics_targets()
        + report_targets()
        + publication_targets()
        + dashboard_targets()
        + overview_targets()
    )


def publication_targets():
    """Canonical outputs of the global publication materials step."""
    state = plan_step_state("publication")
    if state is not None and not state.get("enabled"):
        return []
    if state is None and not step_enabled("publication"):
        return []
    return [os.path.join(RESULTS, rel) for rel in PUBLICATION_STEP_OUTPUTS]


def publication_inputs(wildcards=None):
    """Inputs of the publication rule: config/profile/samples + enabled step
    manifests (+ fresh run_manifest/reports outputs when enabled)."""
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "scripts": norm_smk_paths(script_list(
            "publication.py", "publication_docx.py", "analysis_plan.py",
            "report_redaction.py"
        )),
    }
    profile_file = (ANALYSIS_PLAN.get("profile_source") or {}).get("path") or os.path.join(
        "workflow", "organisms.yaml"
    )
    profile_abs = _root_path(profile_file)
    if os.path.exists(profile_abs):
        inputs["organisms"] = norm_smk_path(profile_abs)
    try:
        samples = config.get("samples")
        if samples:
            sp = _root_path(str(samples))
            if os.path.exists(sp):
                inputs["samples"] = norm_smk_path(sp)
    except Exception:
        pass
    rm_opts = config.get("run_manifest", {}) if isinstance(config.get("run_manifest"), dict) else {}
    env_file = rm_opts.get("env_file", "workflow/envs/rtrans.yaml")
    env_abs = _root_path(str(env_file))
    if os.path.exists(env_abs):
        inputs["env_lock"] = norm_smk_path(env_abs)
    if (plan_step_state("run_manifest") or {}).get("enabled"):
        inputs["run_manifest"] = norm_smk_path(os.path.join(RESULTS, "run_manifest.json"))
    # Declare every enabled step manifest plus generated report HTMLs so the
    # DAG enforces ordering and never uses stale artifacts from disabled steps.
    idx = 0
    seen = set()
    for sid, sd in (ANALYSIS_PLAN.get("steps") or {}).items():
        if sid in ("publication", "run_manifest") or not isinstance(sd, dict):
            continue
        if not sd.get("enabled"):
            continue
        for rel in sd.get("outputs") or []:
            if not str(rel).endswith(".manifest.json") and sid != "wikipathways_gmt":
                continue
            raw_rel = str(rel)
            # Resource rules (annotation_resources, wikipathways_gmt) declare
            # absolute outputs under ROOT; resolve root-relative plan paths the
            # same way so the DAG links to the producing rule. Results paths
            # stay relative to match the other rule outputs.
            if raw_rel.replace("\\", "/").startswith("resources/"):
                ap = os.path.normpath(_root_path(raw_rel))
            else:
                ap = norm_smk_path(raw_rel)
            if ap in seen:
                continue
            seen.add(ap)
            inputs[f"manifest_{idx}"] = ap
            idx += 1
    for rep in report_targets():
        rp = norm_smk_path(str(rep))
        if rp in seen:
            continue
        seen.add(rp)
        inputs[f"report_{idx}"] = rp
        idx += 1
    return inputs


def run_manifest_targets():
    state = plan_step_state("run_manifest")
    if state is not None:
        if state.get("enabled"):
            return [os.path.join(RESULTS, "run_manifest.json")]
        return []
    if step_enabled("run_manifest"):
        return [os.path.join(RESULTS, "run_manifest.json")]
    return []


def all_targets():
    """Targets built by the default `all` rule (pipeline + run manifest)."""
    return [ANALYSIS_PLAN_TARGET] + pipeline_output_targets() + run_manifest_targets()


def run_manifest_inputs(wildcards=None):
    """Inputs of the run_manifest rule: plan/config/code + all enabled outputs."""
    inputs = {
        "plan": ANALYSIS_PLAN_TARGET,
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "scripts": script_list(
            "run_manifest.py", "analysis_plan.py", "config_validation.py",
            "model_overrides.py", "rule_run_manifest.py", "large_dataset.py"
        ),
    }
    base_config = os.path.abspath(os.path.join(ROOT, "config", "config.yaml"))
    for i, p in enumerate(CONFIG_SOURCES):
        ap = os.path.abspath(str(p))
        if os.path.exists(ap) and ap != base_config:
            inputs[f"config_source_{i}"] = ap
    profile_file = (ANALYSIS_PLAN.get("profile_source") or {}).get("path") or os.path.join(
        "workflow", "organisms.yaml"
    )
    if not os.path.isabs(profile_file):
        profile_file = os.path.join(ROOT, profile_file)
    if os.path.exists(profile_file):
        inputs["organisms"] = profile_file
    rm_opts = config.get("run_manifest", {}) if isinstance(config.get("run_manifest"), dict) else {}
    env_rel = rm_opts.get("env_file", "workflow/envs/rtrans.yaml")
    env_path = env_rel if os.path.isabs(str(env_rel)) else os.path.join(ROOT, str(env_rel))
    if os.path.exists(env_path):
        inputs["env_lock"] = env_path
    try:
        pub_targets = set(publication_targets())
    except NameError:
        pub_targets = set()
    run_manifest_outputs = [
        target for target in pipeline_output_targets()
        if target not in pub_targets
    ]
    for i, target in enumerate(run_manifest_outputs):
        inputs[f"output_{i}"] = target
    return inputs


def modern_de_inputs(wildcards):
    """Design-stage inputs (shared by rule modern_de_design)."""
    inputs = {
        "samples": norm_smk_path(os.path.join(ROOT, config["samples"])),
        "scripts": norm_smk_paths(script_list(
            "step_modern_de_design.R", "de_method_registry.R", "modern_de_shared.R",
            "modern_de_design_impl.R", "common.R", "annotation.R",
            "count_io.R", "count_cache.R",
        )),
    }
    corr_pre = model_correlation_precomputed_inputs(wildcards.model)
    if corr_pre:
        inputs["correlation_precomputed"] = corr_pre
    if (plan_step_state("annotation_resources") or {}).get("enabled"):
        inputs["annotation"] = norm_smk_path(ANNOTATION_MANIFEST)
    deps = ANALYSIS_PLAN.get("dependencies", {}).get("modern_de_design")
    if deps is None:
        deps = ANALYSIS_PLAN.get("dependencies", {}).get("modern_de", [])
    if "prepare" in deps:
        inputs["startup"] = norm_smk_path(os.path.join(RESULTS, "Startup.Data.rds"))
        inputs["cpm"] = norm_smk_path(os.path.join(RESULTS, "CPMs.tsv"))
    for i, p in enumerate(counts_inputs(wildcards)):
        inputs[f"counts_{i}"] = norm_smk_path(p)
    # annotation.R can fall back to legacy RefSeq description tables; declare
    # the species file when it exists (real dependency, not a directory scan).
    code = str(ORGANISM.get("code") or "")
    if code:
        legacy_info = os.path.join(
            ROOT, "legacy", "RTrans_main_scripts",
            f"{code}.Ensembl.Genes.Info.txt",
        )
        if os.path.exists(legacy_info):
            inputs["legacy_annotation"] = norm_smk_path(legacy_info)
    return inputs


def modern_de_stage_state(slug, stage):
    """Hidden per-model stage handoff state (results/.modern_de_stages/<slug>/)."""
    return norm_smk_path(os.path.join(RESULTS, ".modern_de_stages", slug, f"{stage}.rds"))


def modern_de_stage_manifest(slug, stage):
    """Visible per-model stage manifest under modern/stages/."""
    return norm_smk_path(os.path.join(
        RESULTS, "models", slug, "modern", "stages",
        f"modern_de_{stage}.manifest.json",
    ))


def modern_de_stage_targets(stage):
    """Enabled per-model stage manifest targets for `modern_de_<stage>_all`."""
    state = plan_step_state(f"modern_de_{stage}")
    if state is not None and not state.get("enabled"):
        return []
    return [modern_de_stage_manifest(m["slug"], stage) for m in MODELS]


def legacy_method_scripts():
    """Legacy RTrans methods sourced by load_legacy() (prepare/de/model steps)."""
    return sorted(glob.glob(os.path.join(
        ROOT, "legacy", "RTrans_main_scripts", "RTrans.methods*.R"
    )))


def wikipathways_species():
    wp = ORGANISM.get("wikipathways")
    if wp:
        return str(wp)
    return config.get("species", "")


def sample_names():
    samples_file = config["samples"]
    samples = pd.read_csv(os.path.join(ROOT, samples_file), sep="\t", dtype=str)
    col = "Sample names"
    names = [str(x).strip() for x in samples[col].dropna().tolist()]
    return [n for n in names if n]


def merge_samples_separator():
    """Configured merged-sample separator (default ','; '' / null disables splitting)."""
    if "merge_samples_separator" not in config:
        return ","
    val = config.get("merge_samples_separator")
    if val is None:
        return ""
    return str(val)


def counts_cache_mode():
    """Configured shared validated-counts cache mode (auto/on/off; default auto)."""
    counts = config.get("counts", {})
    if not isinstance(counts, dict):
        return "auto"
    val = counts.get("cache", "auto")
    if val is None or str(val).strip() == "":
        return "auto"
    if isinstance(val, bool):
        # YAML 1.1 loads unquoted on/off as booleans; keep the explicit mode.
        return "on" if val else "off"
    return str(val).strip().lower()


def counts_cache_auto_max_bytes():
    """Adaptive auto threshold in bytes (issue #59; default 1048576 = 1 MiB)."""
    counts = config.get("counts", {})
    if not isinstance(counts, dict):
        return 1048576
    val = counts.get("cache_auto_max_bytes", 1048576)
    if val is None or str(val).strip() == "":
        return 1048576
    if isinstance(val, bool):
        raise ValueError("counts.cache_auto_max_bytes must be a non-negative integer")
    try:
        ivalue = int(val)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"counts.cache_auto_max_bytes must be a non-negative integer, got {val!r}"
        ) from exc
    if ivalue < 0:
        raise ValueError(
            f"counts.cache_auto_max_bytes must be a non-negative integer, got {val!r}"
        )
    return ivalue


def split_merged_sample(sample, separator):
    """Split a composite sample name; empty/disabled separator keeps it intact."""
    sample = str(sample)
    if not separator or separator not in sample:
        return [sample]
    return [p.strip() for p in sample.split(separator)]


def sample_count_files(sample, counts_dir=None, counts_suffix=None):
    """Count files required for one sample (DAG), matching count_io.R precedence.

    An existing direct file `<sample><suffix>` wins over merged parts split by
    `merge_samples_separator`.  If no direct file exists and the sample name
    contains the separator, the part files are required (missing parts fail
    the DAG); a disabled separator ('' / null) always requires the direct file.
    """
    counts = config.get("counts", {})
    cdir = counts_dir if counts_dir is not None else counts.get("dir", "counts_data")
    suffix = counts_suffix if counts_suffix is not None else counts.get("suffix", ".txt")
    sep = merge_samples_separator()
    direct = os.path.join(ROOT, cdir, str(sample) + suffix)
    if sep and sep in str(sample):
        parts = split_merged_sample(sample, sep)
        if any(not p for p in parts):
            return [direct]
        if os.path.exists(direct):
            return [direct]
        return [os.path.join(ROOT, cdir, p + suffix) for p in parts]
    return [direct]


def counts_inputs(wildcards=None):
    """All count files referenced by the Sample setup table."""
    counts = config.get("counts", {})
    table = counts.get("table")
    if table:
        return [os.path.join(ROOT, table)]
    files = []
    for sample in sample_names():
        files.extend(sample_count_files(sample))
    return sorted(set(files))


def rscript(script, extra_args=""):
    """Shell snippet prefix to run one of the workflow R scripts."""
    return f'Rscript "{os.path.join(SCRIPTS_DIR, script)}" --root "{ROOT}" {extra_args}'


_wp_cfg = config.get("wikipathways", {}) or {}
WIKIPATHWAYS_GMT = _wp_cfg.get("gmt_file", "resources/wikipathways/wikipathways-current.gmt")
if not os.path.isabs(WIKIPATHWAYS_GMT):
    WIKIPATHWAYS_GMT = os.path.join(ROOT, WIKIPATHWAYS_GMT)


def enrichment_inputs(wildcards):
    """Inputs for rule enrichment; WikiPathways additionally needs the fresh GMT."""
    inputs = {
        "de": os.path.join(RESULTS, "models", wildcards.model, "de", "de.manifest.json"),
        "startup": os.path.join(RESULTS, "Startup.Data.rds"),
    }
    if wildcards.db == "wikipathways":
        inputs["wikipathways_gmt"] = WIKIPATHWAYS_GMT
    return inputs
