"""Canonical registry of RTrans steps, flags, defaults and expected outputs (#30).

Single source of truth shared by ``analysis_plan.py`` (plan/DAG/expected
outputs), ``config_validation.py``, ``workflow/rules/common.smk``,
``bin/check_results.py`` and ``publication.py``.  Keeping step IDs, flag
paths, default values and output templates here prevents the historical drift
between schema, validation, plan builder and Snakemake helpers.
"""

from __future__ import annotations

from dataclasses import dataclass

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
MODERN_FEATURES = (
    "deseq2",
    "limma_voom",
    "limma_trend",
    "fgsea",
    "gsva",
    "ssgsea",
    "plots",
)
MODERN_DE_STAGE_IDS = (
    "modern_de_design",
    "modern_de_de",
    "modern_de_genesets",
    "modern_de_plots",
)
LEGACY_MODEL_STEPS = ("de", "heatmaps", "indetails", "kegg_viz")
LEGACY_GLOBAL_STEPS = ("prepare", "summaries")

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
    StepFlagSpec("cross_model", "cross_model", True, "modern"),
    StepFlagSpec("gene_lookup", "gene_lookup", True, "modern"),
    StepFlagSpec("reports", "reports", True, "report"),
    StepFlagSpec("dashboard", "dashboard", True, "report"),
    StepFlagSpec("wgcna", "wgcna", False, "optin"),
    StepFlagSpec("annotation_coverage", "annotation_coverage", True, "global"),
    StepFlagSpec("qc", "qc", True, "global"),
    StepFlagSpec("survival", "survival", False, "optin"),
    StepFlagSpec("time_course", "time_course", False, "optin"),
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


def default_for_flag(flag_path: str, fallback: bool = True) -> bool:
    """Return the canonical default for a steps.* flag path."""
    return FLAG_DEFAULTS.get(str(flag_path), bool(fallback))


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
    ("survival", "(survival)", "survival/survival.manifest.json"),
    ("time_course", "(time_course)", "time_course/time_course.manifest.json"),
    ("cross_model", "(cross_model)", "cross_model/cross_model.manifest.json"),
    ("gene_lookup", "(gene_lookup)", "gene_lookup/gene_lookup.manifest.json"),
    ("dashboard", "(dashboard)", "dashboard/dashboard.manifest.json"),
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
        "cross_model",
        "gene_lookup",
        "wgcna",
        "survival",
        "time_course",
        "reports",
        "dashboard",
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
