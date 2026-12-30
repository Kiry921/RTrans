"""Supplementary tables generated from collected publication facts."""

from __future__ import annotations

from .helpers import _first_str, _fmt


def _supplementary_tables(facts):
    tables = {}
    samples = facts["samples"]
    if samples.get("available"):
        headers = ["sample_id"] + list(samples.get("metadata_columns") or [])
        rows = []
        for r in samples["rows"]:
            rows.append([r.get("sample_id")] + [r.get(c, "") for c in samples["metadata_columns"]])
        tables["supplementary_tables/samples.tsv"] = (headers, rows)
    else:
        tables["supplementary_tables/samples.tsv"] = (
            ["sample_id", "status", "detail"],
            [["", "not_available", samples.get("reason") or "samples table unavailable"]],
        )

    tables["supplementary_tables/sample_groups.tsv"] = (
        [
            "model",
            "slug",
            "predictor",
            "level",
            "n_samples",
            "n_missing",
            "configured_reference_level",
            "is_reference",
            "contrast_numerator",
            "contrast_denominator",
            "status",
            "detail",
        ],
        [
            [
                r.get("model"),
                r.get("slug"),
                r.get("predictor"),
                r.get("level"),
                r.get("n_samples"),
                r.get("n_missing"),
                r.get("configured_reference_level"),
                r.get("is_reference"),
                r.get("contrast_numerator"),
                r.get("contrast_denominator"),
                r.get("status"),
                r.get("detail"),
            ]
            for r in facts.get("sample_groups") or []
        ],
    )

    model_rows = []
    for m in facts["models"]:
        cfg = m.get("config") or {}
        if m.get("descriptive"):
            status = "descriptive_two_sample"
        elif m.get("performed"):
            status = "inferential_de_performed"
        elif m.get("modern_status") == "missing_manifest":
            status = "not_available"
        elif m.get("modern_status") == "skipped":
            reason = (facts["plan"].get("skip_reasons") or {}).get("modern_de") or {}
            status = f"skipped:{_first_str(reason.get('code'), 'skipped')}"
        else:
            status = _first_str(m.get("modern_status"), "not_performed")
        model_rows.append(
            [
                m["name"],
                m["slug"],
                status,
                _first_str((m.get("modern") or {}).get("path"), "NA"),
                _first_str(cfg.get("formula"), "not configured"),
                _first_str(m.get("design_formula_display"), "not recorded"),
                _first_str(m.get("design_formula_used"), "not recorded"),
                _first_str(m.get("coefficient") or cfg.get("coefficient"), "not configured"),
                _fmt(m.get("contrast") or cfg.get("contrast"), "not configured"),
                _fmt(m.get("reference_levels") or cfg.get("reference_levels"), "not configured"),
                m.get("n_samples_used") if m.get("n_samples_used") is not None else "NA",
                _first_str(m.get("effect_description"), "NA"),
            ]
        )
    tables["supplementary_tables/models_design.tsv"] = (
        [
            "model",
            "slug",
            "status",
            "manifest",
            "configured_formula",
            "manifest_design_formula",
            "design_formula_used",
            "coefficient",
            "contrast",
            "reference_levels",
            "n_samples_used",
            "effect_description",
        ],
        model_rows,
    )

    de_rows = []
    for meth in facts.get("methods") or []:
        de_rows.append(
            [
                meth.get("model"),
                meth.get("slug"),
                meth.get("method_key"),
                meth.get("method_label"),
                meth.get("role"),
                meth.get("status"),
                meth.get("shrinkage_applied"),
                meth.get("fallback"),
                meth.get("output_file"),
                meth.get("effect_description"),
                meth.get("detail"),
            ]
        )
    # Explicit not-run rows for models without any credited methods so missing
    # data is never represented as zeros.
    models_with_methods = {r[1] for r in de_rows}
    for m in facts["models"]:
        if m["slug"] in models_with_methods:
            continue
        status = (
            "descriptive_two_sample"
            if m.get("descriptive")
            else (
                "not_available"
                if m.get("modern_status") == "missing_manifest"
                else "skipped_or_not_performed"
            )
        )
        de_rows.append(
            [
                m["name"],
                m["slug"],
                "not_performed",
                "not applicable / not performed",
                "none",
                status,
                "false",
                "false",
                "NA",
                "NA",
                "no DE method output tables were recorded for this model",
            ]
        )
    tables["supplementary_tables/de_methods.tsv"] = (
        [
            "model",
            "slug",
            "method_key",
            "method",
            "role",
            "status",
            "shrinkage_applied",
            "fallback",
            "output_file",
            "effect_description",
            "detail",
        ],
        de_rows,
    )

    dc_rows = []
    for e in facts.get("de_comparison") or []:
        dc_rows.append(
            [
                e.get("model"),
                e.get("slug"),
                e.get("status"),
                e.get("status_code"),
                e.get("comparison_performed"),
                e.get("usable_methods"),
                e.get("missing_methods"),
                e.get("n_methods_usable"),
                e.get("n_methods_candidates"),
                _fmt(e.get("thresholds")),
                e.get("effect_description"),
                e.get("detail"),
                e.get("path"),
            ]
        )
    if not dc_rows:
        reason = (facts["plan"].get("skip_reasons") or {}).get("de_comparison") or {}
        dc_rows.append(
            [
                "NA",
                "NA",
                "not_available",
                "not_performed",
                "false",
                "NA",
                "NA",
                "NA",
                "NA",
                "NA",
                "NA",
                _first_str(reason.get("detail"), "de_comparison manifest/results not available"),
                "NA",
            ]
        )
    tables["supplementary_tables/de_comparison.tsv"] = (
        [
            "model",
            "slug",
            "status",
            "status_code",
            "comparison_performed",
            "usable_methods",
            "missing_methods",
            "n_methods_usable",
            "n_methods_candidates",
            "thresholds",
            "effect_description",
            "detail",
            "manifest",
        ],
        dc_rows,
    )

    qc = facts.get("qc") or {}
    qm = qc.get("manifest") if isinstance(qc.get("manifest"), dict) else {}
    if qc.get("performed") and qm:
        tables["supplementary_tables/qc_summary.tsv"] = (
            [
                "status",
                "n_samples_total",
                "n_samples_preserved",
                "n_samples_flagged",
                "n_genes",
                "n_variable_genes",
                "n_genes_selected",
                "design_models",
                "warning_count",
                "warnings_by_code",
                "thresholds",
                "pca_status",
                "mds_status",
                "correlation_status",
                "clustering_status",
                "design_status",
                "counts_cache_status",
                "source",
            ],
            [
                [
                    _first_str(qm.get("status"), "ok"),
                    qm.get("n_samples_total"),
                    qm.get("n_samples_preserved"),
                    qm.get("n_samples_flagged"),
                    qm.get("n_genes"),
                    qm.get("n_variable_genes"),
                    qm.get("n_genes_selected"),
                    qm.get("design_models"),
                    qm.get("warning_count"),
                    _fmt(qm.get("warnings_by_code")),
                    _fmt(qm.get("thresholds")),
                    qm.get("pca_status"),
                    qm.get("mds_status"),
                    qm.get("correlation_status"),
                    qm.get("clustering_status"),
                    _fmt(qm.get("design_status")),
                    _fmt(
                        (qm.get("counts_cache") or {}).get("status")
                        if isinstance(qm.get("counts_cache"), dict)
                        else None
                    ),
                    qc.get("path"),
                ]
            ],
        )
    else:
        tables["supplementary_tables/qc_summary.tsv"] = (
            [
                "status",
                "n_samples_total",
                "n_samples_preserved",
                "n_samples_flagged",
                "n_genes",
                "n_variable_genes",
                "n_genes_selected",
                "design_models",
                "warning_count",
                "warnings_by_code",
                "thresholds",
                "pca_status",
                "mds_status",
                "correlation_status",
                "clustering_status",
                "design_status",
                "counts_cache_status",
                "source",
            ],
            [
                [
                    "not_available",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    _first_str(qc.get("reason"), "QC results not recorded"),
                ]
            ],
        )

    # Resources / timings table
    rows = []
    for key, val in sorted((facts.get("resources") or {}).items()):
        rows.append(["configured_resource", key, _fmt(val), "ok", "config.resources"])
    cfg_thresholds = facts.get("thresholds") or {}
    for key, val in sorted(cfg_thresholds.items()):
        rows.append(["threshold", key, _fmt(val), "recorded", f"config/manifest:{key}"])
    for comp in facts.get("software") or []:
        rows.append(
            [
                "software",
                comp.get("component"),
                comp.get("version"),
                comp.get("status"),
                comp.get("source"),
            ]
        )
    rm = (facts.get("run_manifest") or {}).get("data") or {}
    timings = rm.get("timings") if isinstance(rm, dict) else None
    if isinstance(timings, dict):
        for key, val in sorted(timings.items()):
            if isinstance(val, (dict, list)):
                val_txt = _fmt(val)
            else:
                val_txt = _fmt(val)
            rows.append(
                [
                    "timing",
                    key,
                    val_txt,
                    "recorded",
                    f"run_manifest.json:{facts['run_manifest'].get('path')}",
                ]
            )
    if not isinstance(timings, dict) or not timings:
        rows.append(
            [
                "timing",
                "run_timings",
                "not available",
                "not_recorded",
                _first_str(facts["run_manifest"].get("reason"), "timings not recorded"),
            ]
        )
    env_runtime = (
        ((rm.get("environment") or {}).get("runtime") or {}) if isinstance(rm, dict) else {}
    )
    for key in ("python", "r"):
        info = env_runtime.get(key) if isinstance(env_runtime, dict) else None
        if isinstance(info, dict):
            rows.append(
                [
                    "runtime",
                    key,
                    _fmt(info.get("version")),
                    _first_str(info.get("status"), "recorded"),
                    "run_manifest.json:environment.runtime",
                ]
            )
    if facts.get("env_lock", {}).get("available"):
        rows.append(
            [
                "environment_lock",
                "dependencies",
                f"{len(facts['env_lock'].get('dependencies') or [])} entries",
                "available",
                facts["env_lock"].get("path"),
            ]
        )
    tables["supplementary_tables/resources_timings.tsv"] = (
        ["category", "key", "value", "status", "source"],
        rows,
    )

    # Skipped / descriptive / fallback / warning table
    rows = []
    for entry in (
        (facts.get("skipped") or [])
        + (facts.get("fallbacks") or [])
        + (facts.get("warnings") or [])
    ):
        rows.append(
            [
                entry.get("category"),
                entry.get("scope"),
                entry.get("model"),
                entry.get("step"),
                entry.get("code"),
                entry.get("status"),
                entry.get("detail"),
                entry.get("source"),
            ]
        )
    tables["supplementary_tables/skipped_fallbacks.tsv"] = (
        ["category", "scope", "model", "step", "code", "status", "detail", "source"],
        rows,
    )
    return tables
