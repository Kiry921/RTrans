"""Canonical minimal RTrans project contract and optional-section hints (issue #93).

The schema has many optional sections (legacy Excel parameters, annotation
pins, reports, enrichment/gene-set settings and all opt-in step blocks).  This
module is the single source of truth for the canonical minimal contract used
by validation errors, validation reports and documentation:

* required keys: ``species``, ``results_dir``, ``samples``, ``counts``,
  ``models``;
* ``counts`` is valid either as a directory (``counts.dir`` + ``counts.suffix``)
  or as a single count matrix (``counts.table``);
* every other top-level section is optional and has safe defaults;
* legacy Excel parameters (``parameters_file``) are never required by the
  minimal contract.  Legacy ``prepare``/``de`` steps are skipped with an
  explicit reason code when no workbook is configured.
"""

from __future__ import annotations

MINIMAL_REQUIRED_KEYS = ("species", "results_dir", "samples", "counts", "models")

MINIMAL_REQUIRED_SUMMARY = (
    "Minimal required contract: `species` (organism name/KEGG code; optional "
    "`organism` profile resolves from it), `results_dir`, `samples` "
    "(sample metadata TSV with a `Sample names` column), `counts` (directory "
    "`counts.dir` + `counts.suffix`, or a single count matrix `counts.table`), "
    "and `models` (non-empty list; each item requires `name` and `slug` and "
    "may declare explicit `formula`, `coefficient`, `contrast` and "
    "`reference_levels`)."
)

MINIMAL_EXAMPLE_PATH = "examples/minimal_project"
MINIMAL_EXAMPLE_CONFIG = f"{MINIMAL_EXAMPLE_PATH}/config.yaml"

OPTIONAL_TOP_LEVEL_SECTIONS = (
    "organism",
    "input_type",
    "mirna_mode",
    "mirna_detection",
    "mirna_annotation",
    "log_dir",
    "preset",
    "parameters_file",
    "annotations",
    "wgcna_groups",
    "analyses_groups",
    "excel_reports",
    "locale",
    "ui",
    "reports",
    "reporting",
    "merge_samples_separator",
    "paired",
    "model_overrides",
    "steps",
    "modern_de",
    "wikipathways",
    "resources",
    "wgcna",
    "cross_model",
    "merged_models",
    "peaks_de",
    "qc",
    "de_comparison",
    "dashboard",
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
    "gene_families",
    "overview",
    "large_dataset",
    "de_excel",
    "enrichment_summary",
    "survival",
    "time_course",
    "batch_sensitivity",
    "advanced_clustering",
    "unwanted_variation",
    "bias_diagnostics",
    "run_manifest",
    "consistency",
)

OPTIONAL_SECTION_GROUPS = {
    "inputs_and_modes": (
        "organism",
        "input_type",
        "mirna_mode",
        "mirna_detection",
        "mirna_annotation",
        "merge_samples_separator",
        "paired",
        "parameters_file",
        "annotations",
        "analyses_groups",
        "wgcna_groups",
    ),
    "legacy_and_consistency": ("excel_reports", "consistency"),
    "selection_and_resources": (
        "preset",
        "steps",
        "resources",
        "log_dir",
        "locale",
        "ui",
    ),
    "analysis_and_report_settings": (
        "modern_de",
        "wikipathways",
        "cross_model",
        "de_comparison",
        "qc",
        "de_excel",
        "gene_families",
        "gene_panels",
        "overview",
        "dashboard",
        "reports",
        "reporting",
        "large_dataset",
        "run_manifest",
    ),
    "opt_in_blocks": (
        "wgcna",
        "survival",
        "time_course",
        "batch_sensitivity",
        "advanced_clustering",
        "unwanted_variation",
        "bias_diagnostics",
        "merged_models",
        "peaks_de",
        "enrichment_summary",
        "model_overrides",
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
    ),
}

OPTIONAL_SECTIONS_NOTE = (
    "Optional sections (safe defaults; omit freely): `parameters_file` "
    "(legacy Excel workbook, not required by the minimal contract), annotation "
    "pins (`organism.pins` / `annotation_tsv_sha256`), `annotations`, "
    "`analyses_groups`, `wgcna_groups`, enrichment/gene-set settings "
    "(`modern_de`, `wikipathways`, `enrichment_summary`, `gene_families`, "
    "`gene_panels`, `overview`), reports/views (`reports`, `reporting`, "
    "`dashboard`, `publication`, `de_excel`, `run_manifest`, `large_dataset`), "
    "`preset`/`steps` and all opt-in blocks (`wgcna`, `survival`, "
    "`time_course`, `batch_sensitivity`, `advanced_clustering`, "
    "`unwanted_variation`, `bias_diagnostics`, `merged_models`, `peaks_de`, "
    "`paired`, `model_overrides`). Opt-in steps stay disabled with explicit "
    "skip-reason codes unless explicitly configured; legacy Excel steps are "
    "skipped with `missing_legacy_parameters` when `parameters_file` is absent."
)


def minimal_contract_dict() -> dict:
    """Machine-readable description of the minimal contract (JSON-safe)."""
    return {
        "required_keys": list(MINIMAL_REQUIRED_KEYS),
        "counts": ("directory (`counts.dir` + `counts.suffix`) or single matrix (`counts.table`)"),
        "models": (
            "non-empty list; each item requires `name` and `slug`; explicit "
            "`formula`, `coefficient`, `contrast` and `reference_levels` are "
            "supported for non-trivial designs"
        ),
        "organism": (
            "`species` is required; optional `organism` profile/alias is "
            "resolved from it or overrides it"
        ),
        "optional_sections": list(OPTIONAL_TOP_LEVEL_SECTIONS),
        "optional_groups": {key: list(values) for key, values in OPTIONAL_SECTION_GROUPS.items()},
        "example": MINIMAL_EXAMPLE_PATH,
    }


def minimal_contract_hint(
    *,
    missing=(),
    unknown=(),
    include_example: bool = True,
) -> str:
    """Actionable contract hint appended to validation/schema errors."""
    lines = [MINIMAL_REQUIRED_SUMMARY]
    if missing:
        lines.append(
            "Missing required top-level key(s): "
            + ", ".join(f"`{name}`" for name in sorted(str(x) for x in missing))
            + "."
        )
    if unknown:
        lines.append(
            "Unknown top-level key(s): "
            + ", ".join(f"`{name}`" for name in sorted(str(x) for x in unknown))
            + " - unknown keys are rejected to catch typos."
        )
    lines.append(OPTIONAL_SECTIONS_NOTE)
    if include_example:
        lines.append(
            f"Minimal example: {MINIMAL_EXAMPLE_CONFIG} "
            f"(validate: python bin/rtrans.py validate {MINIMAL_EXAMPLE_CONFIG}; "
            f"plan: python bin/rtrans.py plan --config {MINIMAL_EXAMPLE_CONFIG} "
            "--stdout)."
        )
    return "\n".join(lines)


def schema_contract_hint(config, schema) -> str:
    """Build a contract hint for a schema failure from config and schema."""
    props = schema.get("properties") if isinstance(schema, dict) else None
    props = props if isinstance(props, dict) else {}
    required = schema.get("required") if isinstance(schema, dict) else None
    required = [str(k) for k in required] if isinstance(required, list) else []
    config_dict = config if isinstance(config, dict) else {}
    missing = [k for k in required if k not in config_dict]
    unknown = [str(k) for k in config_dict if k not in props]
    return minimal_contract_hint(missing=missing, unknown=unknown)


__all__ = [
    "MINIMAL_REQUIRED_KEYS",
    "MINIMAL_REQUIRED_SUMMARY",
    "MINIMAL_EXAMPLE_PATH",
    "MINIMAL_EXAMPLE_CONFIG",
    "OPTIONAL_TOP_LEVEL_SECTIONS",
    "OPTIONAL_SECTION_GROUPS",
    "OPTIONAL_SECTIONS_NOTE",
    "minimal_contract_dict",
    "minimal_contract_hint",
    "schema_contract_hint",
]
