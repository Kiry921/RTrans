"""Canonical registry of RTrans steps, flags, defaults and expected outputs (#30).

Single source of truth shared by ``analysis_plan.py`` (plan/DAG/expected
outputs), ``config_validation.py``, ``workflow/rules/common.smk``,
``bin/check_results.py`` and ``publication.py``.  Keeping step IDs, flag
paths, default values and output templates here prevents the historical drift
between schema, validation, plan builder and Snakemake helpers.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from de_method_registry import method_specs as _de_method_specs  # noqa: E402
from de_method_registry import correlation_method_specs as _de_corr_method_specs  # noqa: E402

__all__ = [
    "ENRICHMENT_DBS",
    "ENRICHMENT_KINDS",
    "PROFILE_DBS",
    "MODERN_FEATURES",
    "MODERN_OPT_IN_FEATURES",
    "MODERN_FEATURES_DEFAULT",
    "MODERN_CORRELATION_METHODS",
    "MIRNA_SKIPPED_MODERN_FEATURES",
    "MIRNA_SKIPPED_ADVANCED_STEP_IDS",
    "MODERN_DE_STAGE_IDS",
    "LEGACY_MODEL_STEPS",
    "LEGACY_GLOBAL_STEPS",
    "PUBLICATION_STEP_OUTPUTS",
    "LARGE_DATASET_AFFECTED_STEPS",
    "StepFlagSpec",
    "PresetSpec",
    "TOP_LEVEL_FLAG_SPECS",
    "FLAG_SPECS",
    "FLAG_DEFAULTS",
    "STEP_DEFAULTS",
    "FLAG_PATH_TO_STEP_ID",
    "FLAG_KINDS",
    "STEP_ORDER",
    "PRESET_SPECS",
    "PRESETS",
    "PRESET_NAMES",
    "default_for_flag",
    "config_preset",
    "preset_flag_values",
    "resolve_step_flags",
    "effective_flag_value",
    "migration_report",
    "top_manifest_path",
    "TOP_MANIFEST_SPECS",
    "TOP_MANIFEST_PATHS",
    "MODEL_MANIFEST_SPECS",
    "model_manifest_entries",
    "top_manifest_entries",
    "report_entries",
]

ENRICHMENT_DBS = (
    "go",
    "kegg",
    "reactome",
    "disease_ontology",
    "wikipathways",
    "disgenet",
    "ncg",
)
ENRICHMENT_KINDS = ("classic", "trends")
PROFILE_DBS = ("go", "kegg", "reactome", "topgo", "topgo_enriched")
_NON_DE_MODERN_FEATURES = (
    "fgsea",
    "gsva",
    "ssgsea",
    "camera",
    "fry",
    "roast",
    "kegga",
    "goana",
    "plots",
)


def _registry_de_features() -> tuple[str, ...]:
    """Implemented inferential DE feature keys in registry priority order."""
    out: list[str] = []
    for spec in _de_method_specs().values():
        if not spec.get("implemented") or not spec.get("inferential"):
            continue
        feature = spec.get("feature")
        if feature and feature not in out:
            out.append(str(feature))
    return tuple(out)


MODERN_FEATURES = _registry_de_features() + _NON_DE_MODERN_FEATURES
# Correlation main-test variants (issue #88) are configured via
# `modern_de.correlation`/`models[].correlation`, not `modern_de.features`;
# values are derived from the shared registry correlation_methods section.
MODERN_CORRELATION_METHODS = tuple(
    str(spec.get("variant")) for spec in _de_corr_method_specs().values() if spec.get("variant")
)
# Opt-in gene-set features (issue #77) and newer DE features (edgeR QL, #73)
# are accepted by the schema/registry but never enabled implicitly when
# modern_de.features is omitted (historical default feature list is retained).
MODERN_OPT_IN_FEATURES = ("camera", "fry", "roast", "kegga", "goana")
MODERN_FEATURES_DEFAULT = tuple(
    f for f in MODERN_FEATURES if f not in MODERN_OPT_IN_FEATURES and f != "edger_ql"
)
# Input-mode (miRNA) policy shared by plan/validation/docs (issue #91): these
# mRNA-specific features/steps are explicitly skipped in miRNA mode rather than
# approximated or allowed to crash on incompatible annotation assumptions.
MIRNA_SKIPPED_MODERN_FEATURES = (
    "fgsea",
    "gsva",
    "ssgsea",
    "camera",
    "fry",
    "roast",
    "kegga",
    "goana",
)
MIRNA_SKIPPED_ADVANCED_STEP_IDS = (
    "enrichment_modules",
    "pathway_activity_de",
    "plant_annotation",
    "regulator_activity",
    "external_validation",
    "isoform_dtu",
)
MODERN_DE_STAGE_IDS = (
    "modern_de_design",
    "modern_de_de",
    "modern_de_genesets",
    "modern_de_plots",
)
LEGACY_MODEL_STEPS = ("de", "heatmaps", "indetails", "kegg_viz")
LEGACY_GLOBAL_STEPS = ("prepare", "summaries")

# Reporting steps whose display/report artifacts can be bounded by the
# large_dataset policy (issue #90). Canonical statistical outputs (modern DE,
# enrichment, counts/CPM matrices, de_excel statistical sheets) are never
# bounded by this policy. Shared with analysis_plan/check_results/run_manifest.
LARGE_DATASET_AFFECTED_STEPS = (
    "de_excel",
    "dashboard",
    "overview",
    "reports",
    "publication",
)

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


@dataclass(frozen=True)
class StepFlagSpec:
    id: str
    flag: str
    default: bool
    kind: str = "global"


@dataclass(frozen=True)
class PresetSpec:
    name: str
    description: str
    steps: tuple[str, ...]


# Order is part of the historical contract (flag mapping and skip diagnostics).
TOP_LEVEL_FLAG_SPECS = (
    StepFlagSpec("prepare", "prepare", True, "legacy"),
    StepFlagSpec("de", "de", True, "legacy"),
    StepFlagSpec("heatmaps", "heatmaps", True, "legacy"),
    StepFlagSpec("indetails", "indetails", True, "legacy"),
    StepFlagSpec("kegg_viz", "kegg_viz", True, "legacy"),
    StepFlagSpec("summaries", "summaries", True, "legacy"),
    StepFlagSpec("modern_de", "modern_de", True, "modern"),
    StepFlagSpec("de_comparison", "de_comparison", True, "modern"),
    StepFlagSpec("de_excel", "de_excel", True, "modern"),
    StepFlagSpec("enrichplot_viz", "enrichplot_viz", True, "modern"),
    StepFlagSpec("enrichment_summary", "enrichment_summary", False, "optin"),
    StepFlagSpec("cross_model", "cross_model", True, "modern"),
    StepFlagSpec("merged_models", "merged_models", False, "optin"),
    StepFlagSpec("peaks_de", "peaks_de", False, "optin"),
    StepFlagSpec("gene_families", "gene_families", True, "modern"),
    StepFlagSpec("gene_lookup", "gene_lookup", True, "modern"),
    StepFlagSpec("gene_panels", "gene_panels", False, "optin"),
    StepFlagSpec("de_uncertainty", "de_uncertainty", False, "optin"),
    StepFlagSpec("enrichment_modules", "enrichment_modules", False, "optin"),
    StepFlagSpec("pathway_activity_de", "pathway_activity_de", False, "optin"),
    StepFlagSpec("plant_annotation", "plant_annotation", False, "optin"),
    StepFlagSpec("regulator_activity", "regulator_activity", False, "optin"),
    StepFlagSpec("contrast_meta", "contrast_meta", False, "optin"),
    StepFlagSpec("robustness", "robustness", False, "optin"),
    StepFlagSpec("isoform_dtu", "isoform_dtu", False, "optin"),
    StepFlagSpec("external_validation", "external_validation", False, "optin"),
    StepFlagSpec("reporting_checklist", "reporting_checklist", False, "optin"),
    StepFlagSpec("reports", "reports", True, "report"),
    StepFlagSpec("dashboard", "dashboard", True, "report"),
    StepFlagSpec("overview", "overview", True, "report"),
    StepFlagSpec("wgcna", "wgcna", False, "optin"),
    StepFlagSpec("annotation_coverage", "annotation_coverage", True, "global"),
    StepFlagSpec("qc", "qc", True, "global"),
    StepFlagSpec("survival", "survival", False, "optin"),
    StepFlagSpec("time_course", "time_course", False, "optin"),
    StepFlagSpec("batch_sensitivity", "batch_sensitivity", False, "optin"),
    StepFlagSpec("advanced_clustering", "advanced_clustering", False, "optin"),
    StepFlagSpec("unwanted_variation", "unwanted_variation", False, "optin"),
    StepFlagSpec("bias_diagnostics", "bias_diagnostics", False, "optin"),
    StepFlagSpec("run_manifest", "run_manifest", True, "global"),
    StepFlagSpec("publication", "publication", True, "global"),
)


def iter_flag_specs():
    """Yield all step flag specs in the canonical legacy order."""
    yield from TOP_LEVEL_FLAG_SPECS
    for db in ENRICHMENT_DBS:
        for kind in ENRICHMENT_KINDS:
            yield StepFlagSpec(
                f"enrichment_{db}_{kind}",
                f"enrichment.{db}_{kind}",
                False,
                "legacy_enrichment",
            )
    yield StepFlagSpec("enrichment_topgo", "enrichment.topgo", False, "legacy_enrichment")
    for db in PROFILE_DBS:
        yield StepFlagSpec(
            f"profile_{db}",
            f"expression_profiles.{db}",
            False,
            "legacy_profile",
        )


FLAG_SPECS = tuple(iter_flag_specs())
FLAG_DEFAULTS = {spec.flag: spec.default for spec in FLAG_SPECS}
STEP_DEFAULTS = {spec.id: spec.default for spec in FLAG_SPECS}
FLAG_PATH_TO_STEP_ID = {spec.flag: spec.id for spec in FLAG_SPECS}
FLAG_KINDS = {spec.id: spec.kind for spec in FLAG_SPECS}


def default_for_flag(flag_path: str, fallback: bool = True) -> bool:
    """Return the canonical default for a steps.* flag path."""
    return FLAG_DEFAULTS.get(str(flag_path), bool(fallback))


def _validate_preset_steps(name: str, step_ids: tuple[str, ...]) -> tuple[str, ...]:
    seen: set[str] = set()
    validated: list[str] = []
    for sid in step_ids:
        if sid not in STEP_DEFAULTS:
            raise ValueError(f"preset {name!r} references unknown step id {sid!r}")
        if FLAG_KINDS.get(sid) == "optin":
            raise ValueError(f"preset {name!r} must not enable opt-in step {sid!r}")
        if sid in seen:
            raise ValueError(f"preset {name!r} lists step {sid!r} more than once")
        seen.add(sid)
        validated.append(sid)
    return tuple(validated)


_MINIMAL_PRESET_STEPS = ("prepare", "de", "modern_de")
_CORE_PRESET_STEPS = (
    "prepare",
    "de",
    "heatmaps",
    "indetails",
    "kegg_viz",
    "summaries",
    "modern_de",
    "de_comparison",
    "enrichplot_viz",
    "reports",
    "annotation_coverage",
    "qc",
    "run_manifest",
)
# Full enables every non-opt-in registered step (including all legacy
# enrichment/expression-profile flags). Opt-in modules (wgcna, survival,
# time_course) require explicit flags/config blocks and stay disabled.
_FULL_PRESET_STEPS = tuple(spec.id for spec in FLAG_SPECS if spec.kind != "optin")

PRESET_SPECS = (
    PresetSpec(
        "minimal",
        "Core analysis only: legacy prepare/de (when applicable) and modern_de; "
        "all optional reports, views, exports, QC and provenance steps are disabled.",
        _validate_preset_steps("minimal", _MINIMAL_PRESET_STEPS),
    ),
    PresetSpec(
        "core",
        "Standard analysis: minimal plus legacy heatmaps/indetails/kegg_viz/summaries, "
        "de_comparison, enrichplot_viz, qc, annotation_coverage, reports and run_manifest.",
        _validate_preset_steps("core", _CORE_PRESET_STEPS),
    ),
    PresetSpec(
        "full",
        "All non-opt-in steps: core plus de_excel, cross_model, gene_families, "
        "gene_lookup, dashboard, overview, publication and every legacy "
        "enrichment/expression-profile flag. Opt-in wgcna/survival/time_course/"
        "batch_sensitivity/advanced_clustering steps are never enabled by a preset.",
        _validate_preset_steps("full", _FULL_PRESET_STEPS),
    ),
)
PRESETS = {spec.name: spec for spec in PRESET_SPECS}
PRESET_NAMES = tuple(spec.name for spec in PRESET_SPECS)


def config_preset(cfg) -> str | None:
    """Return the validated top-level `preset` name from cfg (None if unset)."""
    if not isinstance(cfg, dict):
        return None
    value = cfg.get("preset")
    if value is None:
        return None
    if not isinstance(value, str) or value not in PRESETS:
        known = ", ".join(PRESET_NAMES)
        raise ValueError(f"unknown configuration preset {value!r}; known presets: {known}")
    return value


def preset_flag_values(name: str) -> dict[str, bool]:
    """Expand a named preset into every registered steps.* flag path value.

    Flags not listed as enabled by the preset are explicitly disabled by the
    preset; explicit steps.* values in a config still take precedence.
    """
    spec = PRESETS.get(name)
    if spec is None:
        known = ", ".join(PRESET_NAMES)
        raise ValueError(f"unknown configuration preset {name!r}; known presets: {known}")
    enabled = set(spec.steps)
    return {flag_spec.flag: (flag_spec.id in enabled) for flag_spec in FLAG_SPECS}


def _explicit_flag_value(cfg, flag_path: str) -> bool | None:
    steps = cfg.get("steps") if isinstance(cfg, dict) else None
    if not isinstance(steps, dict):
        return None
    node = steps
    for key in flag_path.split("."):
        if not isinstance(node, dict) or key not in node:
            return None
        node = node[key]
    if node is None:
        return None
    return bool(node)


def resolve_step_flags(cfg) -> dict[str, tuple[str, bool, str]]:
    """Resolve every registry step flag: explicit config > preset > default.

    Returns ``{step_id: (flag_path, value, source)}`` where source is
    ``"config"``, ``"preset"`` or ``"default"``.
    """
    preset = config_preset(cfg)
    preset_values = preset_flag_values(preset) if preset is not None else {}
    resolved: dict[str, tuple[str, bool, str]] = {}
    for spec in FLAG_SPECS:
        explicit = _explicit_flag_value(cfg, spec.flag)
        if explicit is not None:
            resolved[spec.id] = (spec.flag, explicit, "config")
        elif preset is not None:
            resolved[spec.id] = (spec.flag, bool(preset_values[spec.flag]), "preset")
        else:
            resolved[spec.id] = (spec.flag, spec.default, "default")
    return resolved


def effective_flag_value(cfg, flag_path: str, default: bool | None = None) -> bool:
    """Resolve one steps.* flag path using explicit > preset > default."""
    path = str(flag_path)
    explicit = _explicit_flag_value(cfg, path)
    if explicit is not None:
        return explicit
    preset = config_preset(cfg)
    if preset is not None:
        preset_values = preset_flag_values(preset)
        if path in preset_values:
            return preset_values[path]
    if default is None:
        return default_for_flag(path, True)
    return bool(default)


def migration_report(cfg) -> dict:
    """Report implicitly default-enabled steps for upgrading pre-preset configs.

    Configs without ``preset`` keep the historical registry defaults for
    backward compatibility; the returned report lists every flag enabled by
    those defaults without an explicit ``steps.*`` value so upgrades that
    silently add steps/outputs stay visible.  Explicit flags and presets are
    authoritative and never reported as implicit.
    """
    preset = config_preset(cfg)
    resolved = resolve_step_flags(cfg)
    entries: list[dict[str, str]] = []
    if preset is None:
        for spec in FLAG_SPECS:
            _flag_path, value, source = resolved[spec.id]
            if source == "default" and value:
                entries.append(
                    {
                        "step": spec.id,
                        "flag": spec.flag,
                        "kind": spec.kind,
                    }
                )
    step_ids = [entry["step"] for entry in entries]
    message: str | None = None
    if entries:
        listed = ", ".join(f"steps.{entry['flag']} ({entry['kind']})" for entry in entries)
        message = (
            f"no preset selected and {len(entries)} step flag(s) are enabled by legacy "
            f"defaults without explicit configuration: {listed}. Set `preset: "
            "minimal|core|full` or explicit `steps.*` flags to make these choices explicit."
        )
    return {
        "preset": preset,
        "config_has_steps_block": (
            isinstance(cfg.get("steps"), dict) if isinstance(cfg, dict) else False
        ),
        "default_enabled_steps": entries,
        "default_enabled_step_ids": step_ids,
        "migration_needed": bool(entries),
        "message": message,
    }


def top_manifest_path(step_id: str) -> str | None:
    return TOP_MANIFEST_PATHS.get(step_id)


TOP_MANIFEST_SPECS = (
    ("prepare", "(prepare)", "prepare.manifest.json"),
    ("summaries", "(summaries)", "summaries/summaries.manifest.json"),
    ("wgcna", "(wgcna)", "wgcna/wgcna.manifest.json"),
    (
        "annotation_coverage",
        "(annotation_coverage)",
        "annotation_coverage/annotation_coverage.manifest.json",
    ),
    ("qc", "(qc)", "qc/qc.manifest.json"),
    ("de_excel", "(de_excel)", "de_excel/de_excel.manifest.json"),
    (
        "enrichment_summary",
        "(enrichment_summary)",
        "enrichment_summary/enrichment_summary.manifest.json",
    ),
    ("survival", "(survival)", "survival/survival.manifest.json"),
    ("time_course", "(time_course)", "time_course/time_course.manifest.json"),
    (
        "batch_sensitivity",
        "(batch_sensitivity)",
        "batch_sensitivity/batch_sensitivity.manifest.json",
    ),
    (
        "advanced_clustering",
        "(advanced_clustering)",
        "advanced_clustering/advanced_clustering.manifest.json",
    ),
    (
        "unwanted_variation",
        "(unwanted_variation)",
        "unwanted_variation/unwanted_variation.manifest.json",
    ),
    (
        "bias_diagnostics",
        "(bias_diagnostics)",
        "bias_diagnostics/bias_diagnostics.manifest.json",
    ),
    ("cross_model", "(cross_model)", "cross_model/cross_model.manifest.json"),
    ("merged_models", "(merged_models)", "merged_models/merged_models.manifest.json"),
    ("peaks_de", "(peaks_de)", "peaks_de/peaks_de.manifest.json"),
    ("gene_families", "(gene_families)", "gene_families/gene_families.manifest.json"),
    ("gene_lookup", "(gene_lookup)", "gene_lookup/gene_lookup.manifest.json"),
    ("gene_panels", "(gene_panels)", "gene_panels/gene_panels.manifest.json"),
    ("de_uncertainty", "(de_uncertainty)", "de_uncertainty/de_uncertainty.manifest.json"),
    (
        "enrichment_modules",
        "(enrichment_modules)",
        "enrichment_modules/enrichment_modules.manifest.json",
    ),
    (
        "pathway_activity_de",
        "(pathway_activity_de)",
        "pathway_activity_de/pathway_activity_de.manifest.json",
    ),
    ("plant_annotation", "(plant_annotation)", "plant_annotation/plant_annotation.manifest.json"),
    (
        "regulator_activity",
        "(regulator_activity)",
        "regulator_activity/regulator_activity.manifest.json",
    ),
    ("contrast_meta", "(contrast_meta)", "contrast_meta/contrast_meta.manifest.json"),
    ("robustness", "(robustness)", "robustness/robustness.manifest.json"),
    ("isoform_dtu", "(isoform_dtu)", "isoform_dtu/isoform_dtu.manifest.json"),
    (
        "external_validation",
        "(external_validation)",
        "external_validation/external_validation.manifest.json",
    ),
    (
        "reporting_checklist",
        "(reporting_checklist)",
        "reporting_checklist/reporting_checklist.manifest.json",
    ),
    ("dashboard", "(dashboard)", "dashboard/dashboard.manifest.json"),
    ("overview", "(overview)", "overview/overview.manifest.json"),
    ("run_manifest", "(run_manifest)", "run_manifest.json"),
    ("publication", "(publication)", "publication/publication.manifest.json"),
)
TOP_MANIFEST_PATHS = {step: path for step, _label, path in TOP_MANIFEST_SPECS}

# Model-level manifest templates: (step_id, manifest key, relative path
# template).  Legacy enrichment/profile manifests are generated from step IDs.
MODEL_MANIFEST_SPECS = (
    ("modern_de", "modern", "models/{slug}/modern/modern_de.manifest.json"),
    ("de_comparison", "de_comparison", "models/{slug}/de_comparison/de_comparison.manifest.json"),
    ("de_excel", "de_excel", "models/{slug}/de_excel/de_excel.manifest.json"),
    ("enrichplot_viz", "enrichplot", "models/{slug}/enrichplot/enrichplot.manifest.json"),
    ("de", "de", "models/{slug}/de/de.manifest.json"),
    ("heatmaps", "heatmaps", "models/{slug}/heatmaps/heatmaps.manifest.json"),
    ("indetails", "indetails", "models/{slug}/indetails/indetails.manifest.json"),
    ("kegg_viz", "kegg_viz", "models/{slug}/kegg_viz/kegg_viz.manifest.json"),
)

# Full plan step order (including resource/model-stage pseudo-steps whose
# enabled state is derived from top-level flags rather than a new flag).
STEP_ORDER = (
    ("prepare", "de", "heatmaps", "indetails", "kegg_viz")
    + tuple(f"enrichment_{db}_{kind}" for db in ENRICHMENT_DBS for kind in ENRICHMENT_KINDS)
    + ("enrichment_topgo",)
    + tuple(f"profile_{db}" for db in PROFILE_DBS)
    + (
        "summaries",
        "annotation_resources",
        "wikipathways_gmt",
        "qc",
        "annotation_coverage",
        *MODERN_DE_STAGE_IDS,
        "modern_de",
        "de_comparison",
        "de_excel",
        "enrichplot_viz",
        "enrichment_summary",
        "cross_model",
        "merged_models",
        "peaks_de",
        "gene_families",
        "gene_lookup",
        "gene_panels",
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
        "wgcna",
        "survival",
        "time_course",
        "batch_sensitivity",
        "advanced_clustering",
        "unwanted_variation",
        "bias_diagnostics",
        "reports",
        "dashboard",
        "overview",
        "run_manifest",
        "publication",
    )
)


def model_manifest_entries(slug: str, enabled: dict) -> dict:
    """Return enabled model-step manifest paths for one model slug."""
    out = {}
    for step_id, key, template in MODEL_MANIFEST_SPECS:
        if enabled.get(step_id):
            out[key] = template.format(slug=slug)
    for db in ENRICHMENT_DBS:
        for kind in ENRICHMENT_KINDS:
            sid = f"enrichment_{db}_{kind}"
            if enabled.get(sid):
                out[sid] = f"models/{slug}/{sid}/{sid}.manifest.json"
    if enabled.get("enrichment_topgo"):
        out["enrichment_topgo"] = f"models/{slug}/enrichment_topgo/enrichment_topgo.manifest.json"
    for db in PROFILE_DBS:
        sid = f"profile_{db}"
        if enabled.get(sid):
            out[sid] = f"models/{slug}/{sid}/{sid}.manifest.json"
    return out


def top_manifest_entries(enabled: dict) -> list:
    """Return enabled top-level manifest entries in canonical historical order."""
    return [
        {"label": label, "step": step, "path": path}
        for step, label, path in TOP_MANIFEST_SPECS
        if enabled.get(step)
    ]


def report_entries(slugs: list, enabled: dict) -> list:
    """Return expected report HTML entries (per-model + summary)."""
    if not enabled.get("reports"):
        return []
    entries = [
        {
            "label": slug,
            "step": "reports",
            "slug": slug,
            "path": f"models/{slug}/report/model_report.html",
        }
        for slug in slugs
    ]
    entries.append(
        {
            "label": "(summary)",
            "step": "reports",
            "slug": None,
            "path": "reports/summary_report.html",
        }
    )
    return entries
