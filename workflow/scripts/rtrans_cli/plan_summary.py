"""Deterministic human-readable rendering of the resolved analysis plan (#97).

This module is a pure view over the already resolved ``analysis_plan.json``
structure produced by ``workflow/scripts/analysis_plan.py``.  It intentionally
contains no planning logic: organism/model/step resolution, input mode,
large-dataset policy, model overrides, expected outputs and skip reasons are
all read from the plan object.  Rendering is deterministic (no timestamps, no
machine-specific paths except user-supplied CLI arguments echoed in suggested
commands) and performs no I/O.
"""

from __future__ import annotations

import json
from typing import Any

_SKIP_NOT_CONFIGURED = "not_configured"


def _mapping(value: Any) -> dict[str, Any]:
    return value if isinstance(value, dict) else {}


def _sequence(value: Any) -> list[Any]:
    return value if isinstance(value, list) else []


def _fmt_scalar(value: Any) -> str:
    if value is None:
        return "(not set)"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    if isinstance(value, str):
        return value if value != "" else '""'
    return json.dumps(value, ensure_ascii=False, sort_keys=True)


def _fmt_metric(value: Any) -> str:
    if value is None:
        return "(unavailable)"
    return _fmt_scalar(value)


def _fmt_compact_mapping(mapping: Any) -> str:
    data = _mapping(mapping)
    if not data:
        return "(none)"
    return ", ".join(f"{key}={_fmt_scalar(data[key])}" for key in sorted(data, key=str))


def _fmt_list(values: Any) -> str:
    if not values:
        return "(none)"
    if isinstance(values, (str, bytes)):
        return _fmt_scalar(values)
    if isinstance(values, dict):
        return _fmt_compact_mapping(values)
    return ", ".join(_fmt_scalar(v) for v in values)


def _md_cell(value: Any) -> str:
    text = value if isinstance(value, str) else _fmt_scalar(value)
    text = text.replace("\r\n", " ").replace("\n", " ").replace("\r", " ")
    text = text.replace("|", "\\|")
    text = text.strip()
    return text if text else "-"


def _sha_short(value: Any) -> str:
    if not isinstance(value, str) or not value:
        return "(not set)"
    return value[:12] + ("..." if len(value) > 12 else "")


def _fmt_warning(value: Any) -> str:
    if isinstance(value, dict):
        return _fmt_compact_mapping(value)
    return str(value)


def _format_contrast(value: Any) -> str:
    if isinstance(value, dict):
        if {"factor", "numerator", "denominator"} <= set(value):
            return (
                f"{_fmt_scalar(value.get('factor'))}: "
                f"{_fmt_scalar(value.get('numerator'))} vs "
                f"{_fmt_scalar(value.get('denominator'))}"
            )
        return _fmt_compact_mapping(value)
    if isinstance(value, list):
        if not value:
            return "(none)"
        return "; ".join(_format_contrast(v) for v in value)
    return _fmt_scalar(value)


def _format_model(model: dict[str, Any]) -> str:
    slug = str(model.get("slug") or "?")
    parts = [f"name={_fmt_scalar(model.get('name'))}"]
    if model.get("formula") is not None:
        parts.append(f"formula={_fmt_scalar(model.get('formula'))}")
    if model.get("coefficient") is not None:
        parts.append(f"coefficient={_fmt_scalar(model.get('coefficient'))}")
    if model.get("contrast") is not None:
        parts.append(f"contrast={_format_contrast(model.get('contrast'))}")
    reference_levels = model.get("reference_levels")
    if reference_levels is not None:
        if isinstance(reference_levels, dict):
            parts.append(f"reference_levels={_fmt_compact_mapping(reference_levels)}")
        else:
            parts.append(f"reference_levels={_fmt_scalar(reference_levels)}")
    if model.get("paired") is not None:
        paired = model.get("paired")
        if isinstance(paired, dict):
            parts.append(f"paired={_fmt_compact_mapping(paired)}")
        else:
            parts.append(f"paired={_fmt_scalar(paired)}")
    if model.get("correlation") is not None:
        corr = model.get("correlation")
        if isinstance(corr, dict):
            parts.append(f"correlation={_fmt_compact_mapping(corr)}")
        else:
            parts.append(f"correlation={_fmt_scalar(corr)}")
    return f"- {slug}: " + "; ".join(parts)


def _step_skip_reason(plan: dict[str, Any], step_id: str, step: Any = None) -> dict[str, Any]:
    step_data = _mapping(step)
    reason = step_data.get("skip_reason")
    if isinstance(reason, dict) and reason:
        return reason
    reasons = _mapping(plan.get("skip_reasons"))
    fallback = reasons.get(step_id)
    return fallback if isinstance(fallback, dict) else {}


def _step_hint(plan: dict[str, Any], step_id: str) -> str:
    steps = _mapping(plan.get("steps"))
    step = _mapping(steps.get(step_id))
    if step.get("enabled"):
        return "enabled"
    reason = _step_skip_reason(plan, step_id, step)
    code = reason.get("code") or "unspecified"
    detail = reason.get("detail")
    return f"{step_id}: {code} - {detail}" if detail else f"{step_id}: {code}"


def _flag_cell(step: dict[str, Any]) -> str:
    flag = step.get("flag")
    if not flag:
        return "-"
    value = step.get("flag_value")
    source = step.get("flag_source")
    if value is None:
        return f"{flag} ({source})" if source else str(flag)
    if source:
        return f"{flag}={_fmt_scalar(value)} ({source})"
    return f"{flag}={_fmt_scalar(value)}"


def _collect_warnings(plan: dict[str, Any]) -> list[str]:
    warnings: list[str] = []
    profile = _mapping(plan.get("profile_source"))
    if profile.get("warning"):
        warnings.append(f"profile: {profile['warning']}")
    mode = _mapping(plan.get("input_mode"))
    for item in _sequence(mode.get("warnings")):
        warnings.append(f"input_mode: {_fmt_warning(item)}")
    detection = _mapping(mode.get("detection"))
    for item in _sequence(detection.get("warnings")):
        warnings.append(f"input_mode detection: {_fmt_warning(item)}")
    for item in _sequence(detection.get("errors")):
        warnings.append(f"input_mode detection error: {_fmt_warning(item)}")
    migration = _mapping(plan.get("migration"))
    if migration.get("migration_needed"):
        message = migration.get("message") or migration.get("reason") or "migration review needed"
        warnings.append(f"migration: {message}")
    large = _mapping(plan.get("large_dataset"))
    if large.get("active"):
        warnings.append(
            "large_dataset: bounded reporting is active "
            f"({large.get('reason_code')}): {large.get('reason')}"
        )
    for item in _sequence(large.get("validation_errors")):
        warnings.append(f"large_dataset configuration: {_fmt_warning(item)}")
    overrides = _mapping(plan.get("model_overrides"))
    for item in _sequence(overrides.get("warnings")):
        warnings.append(f"model_overrides: {_fmt_warning(item)}")
    models = _mapping(overrides.get("models"))
    for slug in sorted(models, key=str):
        meta = _mapping(models.get(slug))
        for item in _sequence(meta.get("warnings")):
            warnings.append(f"model_overrides[{slug}]: {_fmt_warning(item)}")
    return warnings


def _quote_token(token: str) -> str:
    if token == "" or any(ch.isspace() for ch in token):
        return '"' + token.replace('"', '\\"') + '"'
    return token


def _command_suffix(context: Any) -> str:
    ctx = _mapping(context)
    config = ctx.get("config")
    if not config:
        config = "config/config.yaml"
    parts = ["--config", _quote_token(str(config))]
    for path in _sequence(ctx.get("configfiles")):
        parts.extend(["--configfile", _quote_token(str(path))])
    organism = ctx.get("organism")
    if organism:
        parts.extend(["--organism", _quote_token(str(organism))])
    return " ".join(parts)


def _render_overview(plan: dict[str, Any], lines: list[str]) -> None:
    lines.append("# RTrans analysis plan summary")
    lines.append("")
    organism = _mapping(plan.get("organism"))
    lines.append(f"- Schema version: {_fmt_scalar(plan.get('schema_version'))}")
    preset = plan.get("preset")
    if isinstance(preset, dict):
        description = preset.get("description")
        suffix = f" - {description}" if description else ""
        lines.append(f"- Preset: {_fmt_scalar(preset.get('name'))}{suffix}")
    lines.append(
        "- Organism: {label} (profile={profile}, code={code}, name={name}, "
        "kingdom={kingdom}, legacy={legacy})".format(
            label=_fmt_scalar(organism.get("profile_key") or organism.get("code")),
            profile=_fmt_scalar(organism.get("profile_key")),
            code=_fmt_scalar(organism.get("code")),
            name=_fmt_scalar(organism.get("name")),
            kingdom=_fmt_scalar(organism.get("kingdom")),
            legacy=_fmt_scalar(organism.get("legacy")),
        )
    )
    profile_source = _mapping(plan.get("profile_source"))
    lines.append(
        "- Profile source: {path} (sha256={sha}, resolved={resolved})".format(
            path=_fmt_scalar(profile_source.get("path")),
            sha=_fmt_scalar(profile_source.get("sha256")),
            resolved=_fmt_scalar(profile_source.get("resolved")),
        )
    )
    lines.append(f"- Species: {_fmt_scalar(plan.get('species'))}")
    mode = _mapping(plan.get("input_mode"))
    lines.append(
        "- Input mode: {mode} (source={source})".format(
            mode=_fmt_scalar(mode.get("mode")),
            source=_fmt_scalar(mode.get("source")),
        )
    )
    lines.append(f"- Results dir: {_fmt_scalar(plan.get('results_dir'))}")
    lines.append(f"- Log dir: {_fmt_scalar(plan.get('log_dir'))}")


def _render_models(plan: dict[str, Any], lines: list[str]) -> None:
    models = [m for m in _sequence(plan.get("models")) if isinstance(m, dict)]
    lines.append("")
    lines.append(f"## Models ({len(models)})")
    if not models:
        lines.append("- none configured")
        return
    for model in models:
        lines.append(_format_model(model))


def _render_inputs(plan: dict[str, Any], lines: list[str]) -> None:
    inputs = _mapping(plan.get("inputs"))
    lines.append("")
    lines.append("## Inputs")
    lines.append(f"- Samples table: {_fmt_scalar(inputs.get('samples'))}")
    lines.append(f"- Parameters file: {_fmt_scalar(inputs.get('parameters_file'))}")
    lines.append(f"- Annotations: {_fmt_scalar(inputs.get('annotations'))}")
    lines.append(f"- Analyses groups: {_fmt_scalar(inputs.get('analyses_groups'))}")
    lines.append(f"- WGCNA groups: {_fmt_scalar(inputs.get('wgcna_groups'))}")
    counts = _mapping(inputs.get("counts"))
    lines.append(
        "- Counts: table={table}, dir={directory}, suffix={suffix}, "
        "fractional_policy={fractional}, cache={cache}, "
        "merge_samples_separator={sep}".format(
            table=_fmt_scalar(counts.get("table")),
            directory=_fmt_scalar(counts.get("dir")),
            suffix=_fmt_scalar(counts.get("suffix")),
            fractional=_fmt_scalar(counts.get("fractional_policy")),
            cache=_fmt_scalar(counts.get("cache")),
            sep=_fmt_scalar(counts.get("merge_samples_separator")),
        )
    )
    lines.append(f"- Resolved count inputs: {_fmt_list(counts.get('resolved_inputs'))}")


def _render_dataset(plan: dict[str, Any], lines: list[str]) -> None:
    large = _mapping(plan.get("large_dataset"))
    metrics = _mapping(large.get("metrics"))
    lines.append("")
    lines.append("## Dataset")
    lines.append(f"- Samples: {_fmt_metric(metrics.get('n_samples'))}")
    lines.append(f"- Genes (first count input): {_fmt_metric(metrics.get('n_genes'))}")
    lines.append(f"- Count input files: {_fmt_metric(metrics.get('n_count_files'))}")
    lines.append(f"- Count input bytes: {_fmt_metric(metrics.get('n_input_bytes'))}")
    if metrics.get("samples_source") is not None:
        lines.append(f"- Samples source: {_fmt_scalar(metrics.get('samples_source'))}")
    if metrics.get("genes_source") is not None:
        lines.append(f"- Genes source: {_fmt_scalar(metrics.get('genes_source'))}")
    found = _mapping(metrics.get("inputs_found"))
    if found:
        lines.append(f"- Inputs found: {_fmt_compact_mapping(found)}")


def _render_input_mode(plan: dict[str, Any], lines: list[str]) -> None:
    mode = _mapping(plan.get("input_mode"))
    labels = _mapping(mode.get("labels"))
    detection = _mapping(mode.get("detection"))
    annotation = _mapping(mode.get("annotation"))
    table = _mapping(annotation.get("table"))
    lines.append("")
    lines.append("## Input mode")
    lines.append(f"- Mode: {_fmt_scalar(mode.get('mode'))}")
    lines.append(f"- Source: {_fmt_scalar(mode.get('source'))}")
    lines.append(
        "- Labels: feature={feature}, feature_transition={transition}".format(
            feature=_fmt_scalar(labels.get("feature")),
            transition=_fmt_scalar(labels.get("feature_transition")),
        )
    )
    lines.append(
        "- Detection: status={status}, method={method}, threshold={threshold}, "
        "n_features={n_features}, n_mirna_features={n_mirna}, "
        "mirna_fraction={fraction}, ambiguous={ambiguous}, "
        "unsupported_organism={unsupported}".format(
            status=_fmt_scalar(detection.get("status")),
            method=_fmt_scalar(detection.get("method")),
            threshold=_fmt_scalar(detection.get("threshold")),
            n_features=_fmt_scalar(detection.get("n_features")),
            n_mirna=_fmt_scalar(detection.get("n_mirna_features")),
            fraction=_fmt_scalar(detection.get("mirna_fraction")),
            ambiguous=_fmt_scalar(detection.get("ambiguous")),
            unsupported=_fmt_scalar(detection.get("unsupported_organism")),
        )
    )
    if detection.get("reason") is not None:
        lines.append(f"- Detection reason: {_fmt_scalar(detection.get('reason'))}")
    if detection.get("identifier_classes"):
        lines.append(
            "- Identifier classes: " + _fmt_compact_mapping(detection.get("identifier_classes"))
        )
    lines.append(
        "- Annotation: configured={configured}, status={status}, table_path={path}, "
        "table_url={url}, enrichment_policy={policy}".format(
            configured=_fmt_scalar(annotation.get("configured")),
            status=_fmt_scalar(annotation.get("status")),
            path=_fmt_scalar(table.get("path")),
            url=_fmt_scalar(table.get("url")),
            policy=_fmt_compact_mapping(annotation.get("enrichment_policy")),
        )
    )


def _render_modern_de(plan: dict[str, Any], lines: list[str]) -> None:
    inputs = _mapping(plan.get("inputs"))
    modern = _mapping(inputs.get("modern_de"))
    skipped = _sequence(modern.get("skipped_features"))
    lines.append("")
    lines.append("## Modern DE")
    lines.append(f"- Features: {_fmt_list(modern.get('features'))}")
    lines.append(f"- Gene sets: {_fmt_list(modern.get('gene_sets'))}")
    if skipped:
        lines.append(f"- Skipped features ({len(skipped)}):")
        for entry in skipped:
            if isinstance(entry, dict):
                lines.append(
                    "  - {feature}: {status} - {reason}".format(
                        feature=_fmt_scalar(entry.get("feature")),
                        status=_fmt_scalar(entry.get("status")),
                        reason=_fmt_scalar(entry.get("reason")),
                    )
                )
            else:
                lines.append(f"  - {_fmt_scalar(entry)}")
    else:
        lines.append("- Skipped features: none")


def _render_large_dataset(plan: dict[str, Any], lines: list[str]) -> None:
    large = _mapping(plan.get("large_dataset"))
    thresholds = _mapping(large.get("thresholds"))
    caps = _mapping(large.get("caps"))
    lines.append("")
    lines.append("## Large dataset policy")
    lines.append(f"- Configured: {_fmt_scalar(large.get('configured'))}")
    lines.append(f"- Mode: {_fmt_scalar(large.get('mode'))}")
    lines.append(f"- Active: {_fmt_scalar(large.get('active'))}")
    lines.append(f"- Reason code: {_fmt_scalar(large.get('reason_code'))}")
    lines.append(f"- Reason: {_fmt_scalar(large.get('reason'))}")
    lines.append(f"- Thresholds: {_fmt_compact_mapping(thresholds)}")
    triggered = _sequence(large.get("triggered"))
    lines.append(f"- Triggered thresholds: {_fmt_list(triggered)}")
    lines.append(f"- Caps: {_fmt_compact_mapping(caps)}")
    for item in _sequence(large.get("validation_errors")):
        lines.append(f"- Configuration error: {_fmt_warning(item)}")


def _nested_lookup(mapping: dict[str, Any], dotted: str) -> Any:
    current: Any = mapping
    for part in str(dotted).split("."):
        if not isinstance(current, dict) or part not in current:
            return None
        current = current[part]
    return current


def _render_model_overrides(plan: dict[str, Any], lines: list[str]) -> None:
    overrides = _mapping(plan.get("model_overrides"))
    lines.append("")
    lines.append("## Model overrides")
    if not overrides:
        lines.append("- Configured: false")
        return
    lines.append(f"- Configured: {_fmt_scalar(overrides.get('configured'))}")
    lines.append(
        "- Whitelist: version={version}, sha256={sha}".format(
            version=_fmt_scalar(overrides.get("whitelist_version")),
            sha=_sha_short(overrides.get("whitelist_sha256")),
        )
    )
    top_warnings = _sequence(overrides.get("warnings"))
    if top_warnings:
        lines.append(f"- Warnings ({len(top_warnings)}):")
        for item in top_warnings:
            lines.append(f"  - {_fmt_warning(item)}")
    else:
        lines.append("- Warnings: none")
    models = _mapping(overrides.get("models"))
    if not models:
        lines.append("- Models: none")
        return
    lines.append(f"- Models ({len(models)}):")
    for slug in sorted(models, key=str):
        meta = _mapping(models.get(slug))
        changed = [str(k) for k in _sequence(meta.get("changed_keys"))]
        effective = _mapping(meta.get("effective_config"))
        parts = []
        if changed:
            effective_parts = [
                f"{key}={_fmt_scalar(_nested_lookup(effective, key))}" for key in changed
            ]
            parts.append(
                "changed_keys=" + ", ".join(changed) + " [" + "; ".join(effective_parts) + "]"
            )
        else:
            parts.append("changed_keys=(none)")
        parts.append(f"override_sha256={_sha_short(meta.get('override_sha256'))}")
        parts.append(f"provenance_sha256={_sha_short(meta.get('provenance_sha256'))}")
        model_warnings = _sequence(meta.get("warnings"))
        if model_warnings:
            parts.append("warnings=" + "; ".join(_fmt_warning(w) for w in model_warnings))
        lines.append(f"  - {slug}: " + "; ".join(parts))


def _render_steps(plan: dict[str, Any], lines: list[str]) -> None:
    steps = _mapping(plan.get("steps"))
    enabled_n = 0
    optin_n = 0
    disabled_n = 0
    rows: list[str] = []
    for sid, raw_step in steps.items():
        step = _mapping(raw_step)
        if step.get("enabled"):
            enabled_n += 1
            status = "enabled"
            reason_code = "-"
            detail = "-"
        else:
            reason = _step_skip_reason(plan, str(sid), step)
            code = str(reason.get("code") or "unspecified")
            reason_code = code
            detail = str(reason.get("detail") or "-")
            if code == _SKIP_NOT_CONFIGURED:
                status = "opt-in (not configured)"
                optin_n += 1
            else:
                status = "disabled"
                disabled_n += 1
        rows.append(
            "| {step} | {status} | {flag} | {code} | {detail} |".format(
                step=_md_cell(str(sid)),
                status=_md_cell(status),
                flag=_md_cell(_flag_cell(step)),
                code=_md_cell(reason_code),
                detail=_md_cell(detail),
            )
        )
    lines.append("")
    lines.append(
        f"## Steps ({enabled_n} enabled, {disabled_n} disabled, "
        f"{optin_n} opt-in not configured; {len(steps)} total)"
    )
    lines.append("")
    lines.append("| Step | Status | Flag | Reason code | Details |")
    lines.append("|---|---|---|---|---|")
    lines.extend(rows)


def _render_expected_outputs(plan: dict[str, Any], lines: list[str]) -> None:
    eo = _mapping(plan.get("expected_outputs"))
    lines.append("")
    lines.append("## Expected outputs")
    lines.append(
        f"- Results dir: {_fmt_scalar(plan.get('results_dir'))} "
        "(paths below are relative to the results dir)"
    )
    reports = [e for e in _sequence(eo.get("reports")) if isinstance(e, dict)]
    if reports:
        lines.append(f"- Reports ({len(reports)}):")
        for entry in reports:
            label = entry.get("label") or entry.get("slug") or "?"
            lines.append(f"  - {label}: {_fmt_scalar(entry.get('path'))}")
    else:
        lines.append(f"- Reports: none ({_step_hint(plan, 'reports')})")

    all_outputs = [p for p in _sequence(eo.get("all_results_outputs")) if isinstance(p, str)]
    report_paths = {str(e.get("path")) for e in reports if e.get("path")}
    html_outputs = [p for p in all_outputs if p.lower().endswith(".html")]
    other_html = [p for p in html_outputs if p not in report_paths]
    if other_html:
        lines.append(f"- Index and HTML entry points ({len(other_html)}):")
        for path in other_html:
            lines.append(f"  - {path}")
    else:
        lines.append("- Index and HTML entry points: none")

    workbooks = [p for p in all_outputs if p.lower().endswith(".xlsx")]
    if workbooks:
        lines.append(f"- Workbooks ({len(workbooks)}):")
        for path in workbooks:
            lines.append(f"  - {path}")
    else:
        lines.append(f"- Workbooks: none ({_step_hint(plan, 'de_excel')})")

    top_manifests = [e for e in _sequence(eo.get("top_manifests")) if isinstance(e, dict)]
    if top_manifests:
        lines.append(f"- Top-level manifests ({len(top_manifests)}):")
        for entry in top_manifests:
            step = entry.get("step") or entry.get("label") or "?"
            lines.append(f"  - {step}: {_fmt_scalar(entry.get('path'))}")
    else:
        lines.append("- Top-level manifests: none")

    model_manifests = _mapping(eo.get("model_manifests"))
    if model_manifests:
        lines.append("- Model manifests:")
        for slug, raw_entries in model_manifests.items():
            entries = _mapping(raw_entries)
            if not entries:
                lines.append(f"  - {slug} (0): none")
                continue
            rendered = ", ".join(f"{key}={_fmt_scalar(entries[key])}" for key in entries)
            lines.append(f"  - {slug} ({len(entries)}): {rendered}")
    else:
        lines.append("- Model manifests: none")

    run_manifest = _mapping(eo.get("run_manifest"))
    if run_manifest.get("path"):
        lines.append(
            "- Run manifest: {path} (archived runs dir: {runs})".format(
                path=_fmt_scalar(run_manifest.get("path")),
                runs=_fmt_scalar(run_manifest.get("runs_dir")),
            )
        )
    else:
        lines.append(f"- Run manifest: none ({_step_hint(plan, 'run_manifest')})")

    resources = [e for e in _sequence(eo.get("resources")) if isinstance(e, dict)]
    if resources:
        lines.append("- Resources:")
        for entry in resources:
            step = entry.get("step") or "?"
            lines.append(f"  - {step}: {_fmt_scalar(entry.get('path'))}")
    else:
        lines.append("- Resources: none")


def _render_next_commands(lines: list[str], context: Any) -> None:
    suffix = _command_suffix(context)
    lines.append("")
    lines.append("## Suggested next commands")
    lines.append(f"- Validate the configuration: `rtrans validate {suffix}`")
    lines.append(
        "- Preview the Snakemake DAG without running jobs: "
        f"`rtrans run --dry-run --cores 1 {suffix}`"
    )
    lines.append(f"- Run the analysis after review: `rtrans run --cores <N> {suffix}`")
    lines.append(f"- Print the full machine-readable plan: `rtrans plan {suffix} --stdout`")


def render_plan_summary(
    plan: dict[str, Any], *, command_context: dict[str, Any] | None = None
) -> str:
    """Render a deterministic Markdown summary for a resolved analysis plan."""
    if not isinstance(plan, dict):
        raise ValueError("analysis plan must be a JSON object")
    lines: list[str] = []
    _render_overview(plan, lines)
    _render_models(plan, lines)
    _render_inputs(plan, lines)
    _render_dataset(plan, lines)
    _render_input_mode(plan, lines)
    _render_modern_de(plan, lines)
    _render_large_dataset(plan, lines)
    _render_model_overrides(plan, lines)

    lines.append("")
    lines.append("## Warnings")
    warnings = _collect_warnings(plan)
    if warnings:
        for item in warnings:
            lines.append(f"- {item}")
    else:
        lines.append("- none")

    _render_steps(plan, lines)
    _render_expected_outputs(plan, lines)
    _render_next_commands(lines, command_context)
    return "\n".join(lines).rstrip() + "\n"


__all__ = ["render_plan_summary"]
