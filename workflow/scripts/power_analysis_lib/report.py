"""Assumptions, design details, Markdown/TSV report and manifest export."""

from __future__ import annotations

import json
import math
import platform
from pathlib import Path
from typing import Any, Mapping, Sequence

from rtrans_core.hashing import sha256_file
from rtrans_core.io import atomic_write_json, atomic_write_text, write_tsv
from rtrans_core.time import utc_now_iso

from .constants import (
    ALTERNATIVES,
    DESIGNS,
    MODES,
    POWER_MANIFEST_FILENAME,
    POWER_MANIFEST_SCHEMA_VERSION,
    POWER_REPORT_FILENAME,
    POWER_RESULTS_COLUMNS,
    POWER_RESULTS_FILENAME,
    POWER_TOOL_NAME,
    POWER_TOOL_VERSION,
    TEST_DESCRIPTIONS,
)
from .models import PowerAnalysisError, PowerParameters


# ---------------------------------------------------------------------------
# Assumptions / limitations / software metadata
# ---------------------------------------------------------------------------


def build_assumptions(params: PowerParameters) -> list[str]:
    assumptions = [
        (
            "Counts are simulated for one representative gene per sample from a "
            "gamma-Poisson (NB2) model: if dispersion phi > 0, frailty "
            "G ~ Gamma(shape=1/phi, scale=phi) (mean 1, variance phi) and "
            "X | G ~ Poisson(mu * G); if phi = 0, X ~ Poisson(mu). Marginals have "
            "mean mu and variance mu + phi * mu^2."
        ),
        (
            "Dispersion phi is the NB2 dispersion (Var = mu + phi*mu^2; equivalently "
            "the DESeq2/edgeR NB2 dispersion) and bcv = sqrt(phi)."
        ),
        (
            "Library sizes are assumed equal; simulated counts are used directly on "
            "the log2(count + 1) scale (no per-sample library-size, composition or "
            "CPM normalization is simulated) with a pseudocount of 1 count."
        ),
        (
            "Designs are balanced: n_per_group independent samples per group for "
            "two_group/multi_group; n_per_group paired subjects with both reference "
            "and treatment conditions for paired."
        ),
        (
            "two_group and multi_group inference: one-way OLS on y = log2(count + 1) "
            "with group means and pooled residual variance; theta_hat = sum_g c_g * "
            "mean_g(y), t = theta_hat / sqrt(s2 * sum_g(c_g^2)/n_per_group), "
            "df = G*n_per_group - G. two_group uses contrast reference=-1, "
            "treatment=+1 (treatment - reference)."
        ),
        (
            "paired inference: paired Student t-test on within-subject differences "
            "d_s = log2(count_treat,s + 1) - log2(count_ref,s + 1), df = n_per_group - 1."
        ),
        (
            "Paired counts for a subject share one gamma frailty G_s. This implies "
            "within-subject correlation corr = phi*mu_ref*mu_treat / "
            "sqrt((mu_ref + phi*mu_ref^2) * (mu_treat + phi*mu_treat^2)); correlation "
            "is therefore tied to dispersion and means and is not a separate parameter."
        ),
        (
            "Effect sizes: log2fc sets treatment mean = reference mean * 2^log2fc; "
            "group_means set simulated count means directly; multi_group contrast "
            "coefficients define the linear contrast of mean log2(count + 1) across "
            "groups. The tested log-scale contrast need not equal log2(treatment/"
            "reference) at low counts because of the pseudocount and Jensen's inequality."
        ),
        (
            "alpha is the per-test significance threshold (no multiple-testing "
            "correction across genes/contrasts); alternative is two_sided (default), "
            "greater (positive contrast or treatment-reference difference) or less; "
            "a replicate rejects when p <= alpha."
        ),
        (
            "Monte Carlo power is rejections / simulations. Degenerate replicates "
            "with zero residual variance (undefined t statistic, e.g. all-zero counts) "
            "or a non-finite statistic are counted as non-rejections and reported in "
            "degenerate_simulations. The 95% interval is a Wilson score interval."
        ),
        (
            "Simulation is deterministic for resolved parameters, base seed and "
            "n_per_group: rng_seed = int.from_bytes(sha256("
            "'rtrans-power:<tool_version>:<seed>:<n_per_group>').digest()[:8], 'big'). "
            "The same n_per_group yields the same stream in power and sample_size modes."
        ),
    ]
    if params.pilot_estimation is not None:
        assumptions.append(
            "Pilot summary estimation is explicit: dispersion uses the weighted "
            "method of moments over genes and replicated groups (n_g >= 2) unless "
            "supplied explicitly; baseline mean uses the arithmetic mean of "
            "reference-group counts across genes and samples; effect size is never "
            "estimated from pilot data and must be supplied explicitly."
        )
    return assumptions


def build_limitations(params: PowerParameters) -> list[str]:
    return [
        (
            "Single representative gene/contrast: power is per-test and not "
            "transcriptome-wide, not FDR-adjusted, and ignores gene-gene correlation."
        ),
        (
            "No unequal group sizes, covariates, batches, normalization factors, "
            "mean-dispersion trends or gene-specific dispersion; dispersion is one "
            "common NB2 value and multi_group tests one user-specified contrast at a time."
        ),
        (
            "Equal library sizes and log2(count + 1) pseudocount are assumed; low-count "
            "results depend on the pseudocount and may include degenerate zero-variance "
            "simulations (reported explicitly)."
        ),
        (
            "two_group uses a pooled-variance Student contrast on log2(count + 1) "
            "rather than Welch; unequal residual variance between groups on the test "
            "scale is not separately modeled."
        ),
        (
            "Paired within-subject correlation is induced by the shared gamma frailty "
            "and cannot be set independently of dispersion/means; pilot paired covariance "
            "is not separately estimated."
        ),
        (
            "Simulation-based power and sample-size estimates have Monte Carlo error "
            "(reported as MC SE and 95% Wilson CI); bisection and grid crossing assume "
            "true power increases with n and noise can shift the selected n. Increase "
            "simulations or supply an explicit n_grid for stability."
        ),
        (
            "Extremely large dispersion produces heavy-tailed gamma frailty draws and "
            "high Monte Carlo variability; no silent approximation or clipping is applied."
        ),
    ]


def software_versions() -> dict[str, Any]:
    yaml_version: str | None
    try:
        import yaml

        yaml_version = str(getattr(yaml, "__version__", "unknown"))
    except Exception:
        yaml_version = None
    return {
        "tool": {
            "name": POWER_TOOL_NAME,
            "version": POWER_TOOL_VERSION,
            "entrypoint": "bin/rtrans-power.py",
            "module": "workflow/scripts/power_analysis.py",
        },
        "python": {
            "version": platform.python_version(),
            "implementation": platform.python_implementation(),
        },
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
        },
        "random": {
            "generator": "Python random.Random (Mersenne Twister)",
            "seed_derivation": (
                "int.from_bytes(sha256('rtrans-power:' + version + ':' + str(seed) + "
                "':' + str(n_per_group)').digest()[:8], 'big')"
            ),
        },
        "optional": {
            "pyyaml": yaml_version if yaml_version is not None else "not_installed",
            "runtime_dependency_policy": "Python standard library only (PyYAML optional for YAML config)",
        },
    }


def _paired_implied_correlation(params: PowerParameters) -> float | None:
    if params.design != "paired":
        return None
    mu0 = params.group_means[params.groups[0]]
    mu1 = params.group_means[params.groups[1]]
    phi = params.dispersion
    cov = phi * mu0 * mu1
    var0 = mu0 + phi * mu0 * mu0
    var1 = mu1 + phi * mu1 * mu1
    denom = math.sqrt(var0 * var1)
    if denom <= 0.0:
        return None
    return cov / denom


def build_scope() -> dict[str, Any]:
    """Machine-readable supported scope (also documented in docs/power_analysis.md)."""
    return {
        "supported_designs": list(DESIGNS),
        "supported_alternatives": list(ALTERNATIVES),
        "modes": list(MODES),
        "test_scale": "log2(count + 1)",
        "count_model": "NB2 gamma-Poisson (mean mu, variance mu + phi*mu^2)",
        "dispersion_parameterizations": ["dispersion", "bcv", "pilot_mom"],
        "effect_size_specifications": [
            "log2fc (two_group/paired, with baseline_mean)",
            "group_means (two_group: [reference, treatment] or mapping with groups; paired: two conditions; multi_group: >=2 groups with explicit contrast)",
        ],
        "pilot_estimation": [
            "dispersion: weighted method of moments over genes and replicated groups (n_g >= 2)",
            "baseline_mean: arithmetic mean of reference-group counts across genes and samples",
            "effect size: never estimated from pilot data (must be explicit)",
        ],
        "multiple_testing_correction": False,
        "designs_balanced": True,
        "normalization": "equal library sizes assumed; no CPM/library-size normalization simulated",
    }


def build_design_details(params: PowerParameters) -> dict[str, Any]:
    details: dict[str, Any] = {
        "test": TEST_DESCRIPTIONS[params.design],
        "groups": list(params.groups),
        "group_means": dict(params.group_means),
        "contrast": dict(params.contrast),
        "residual_df_formula": (
            "n_per_group - 1" if params.design == "paired" else "G*n_per_group - G"
        ),
    }
    if params.design == "paired":
        details["implied_within_subject_correlation"] = _paired_implied_correlation(params)
    return details


# ---------------------------------------------------------------------------
# Export: report, TSV table and manifest
# ---------------------------------------------------------------------------


def _format_float(value: float, digits: int = 6) -> str:
    if not math.isfinite(value):
        return "NA"
    return f"{value:.{digits}f}"


def _tsv_cell(value: Any) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, float):
        return _format_float(value, 6)
    return str(value)


def _md_cell(value: Any) -> str:
    if value is None:
        return "not applicable"
    if isinstance(value, bool):
        text = "TRUE" if value else "FALSE"
    elif isinstance(value, float):
        text = _format_float(value, 6)
    elif isinstance(value, (dict, list, tuple)):
        text = json.dumps(value, ensure_ascii=False, sort_keys=True)
    else:
        text = str(value)
    return text.replace("|", "\\|").replace("\n", " ")


def _md_table(header: Sequence[str], rows: Sequence[Sequence[Any]]) -> list[str]:
    lines = ["| " + " | ".join(_md_cell(c) for c in header) + " |"]
    lines.append("| " + " | ".join("---" for _ in header) + " |")
    for row in rows:
        lines.append("| " + " | ".join(_md_cell(c) for c in row) + " |")
    return lines


def _parameter_value_for_report(value: Any) -> str:
    if value is None:
        return "not applicable"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return f"{value:.10g}"
    if isinstance(value, (list, tuple)):
        return json.dumps(list(value), ensure_ascii=False)
    if isinstance(value, Mapping):
        return json.dumps(dict(value), ensure_ascii=False, sort_keys=True)
    return str(value)


def _evaluation_rows(
    params: PowerParameters, result: dict[str, Any]
) -> tuple[list[str], list[list[Any]]]:
    header = list(POWER_RESULTS_COLUMNS)
    rows: list[list[Any]] = []
    target = params.target_power
    for ev in result["evaluations"]:
        meets = None if target is None else ev["power"] >= target
        rows.append(
            [
                result["analysis_mode"],
                params.design,
                ev["n_per_group"],
                ev["simulations"],
                ev["alpha"],
                ev["alternative"],
                ev["residual_df"],
                ev["rejections"],
                ev["power"],
                ev["monte_carlo_se"],
                ev["power_ci95_low"],
                ev["power_ci95_high"],
                ev["degenerate_simulations"],
                ev["rng_seed"],
                target,
                meets,
            ]
        )
    return header, rows


def render_report(
    params: PowerParameters,
    result: dict[str, Any],
    *,
    inputs: Sequence[Mapping[str, Any]] = (),
) -> str:
    """Render a deterministic Markdown report (no timestamps/paths by run time)."""
    lines: list[str] = [
        "# RTrans prospective power / sample-size report",
        "",
        f"Tool: `{POWER_TOOL_NAME}` version `{POWER_TOOL_VERSION}` (issue #44).  ",
        "This report is deterministic for the resolved parameters, tool version, base "
        "seed and simulation count; timestamps and software versions are recorded in "
        "`power_manifest.json`.",
        "",
        "## Summary",
        "",
        f"- Analysis mode: `{result['analysis_mode']}`",
        f"- Design: `{params.design}`",
        f"- Groups: {', '.join(f'`{g}`' for g in params.groups)}",
        f"- Dispersion (NB2 phi): {_format_float(params.dispersion, 6)} "
        f"(BCV = {_format_float(params.bcv, 6)}; source: `{params.parameter_sources['dispersion']}`)",
        f"- Alpha: {_format_float(params.alpha, 6)}; alternative: `{params.alternative}`; "
        f"simulations: {params.simulations}; base seed: {params.seed}",
    ]
    if result["analysis_mode"] == "power":
        ev = result["power_at_n"]
        lines.append(
            f"- Power at n_per_group = {ev['n_per_group']}: {_format_float(ev['power'], 6)} "
            f"(95% Wilson CI {_format_float(ev['power_ci95_low'], 6)}-"
            f"{_format_float(ev['power_ci95_high'], 6)}; MC SE "
            f"{_format_float(ev['monte_carlo_se'], 6)}; rejections "
            f"{ev['rejections']}/{ev['simulations']}; degenerate "
            f"{ev['degenerate_simulations']})"
        )
        if params.target_power is not None:
            lines.append(
                f"- Reference target power: {_format_float(params.target_power, 6)}; "
                f"meets_target: {_md_cell(result['meets_target'])}"
            )
    else:
        ss = result["sample_size"]
        lines.append(f"- Target power: {_format_float(ss['target_power'], 6)}")
        lines.append(f"- Sample-size status: `{ss['status']}`")
        if ss["minimal_n_per_group"] is not None:
            lines.append(f"- Minimal n per group within bounds: {ss['minimal_n_per_group']}")
        else:
            lines.append("- Minimal n per group within bounds: not reached")
        bounds = ss["bounds"]
        if bounds["kind"] == "explicit_n_grid":
            lines.append(f"- Explicit n_grid: {bounds['n_grid']}")
        else:
            lines.append(
                f"- Bounds: min_n={bounds['min_n']}, max_n={bounds['max_n']} ({bounds['method']})"
            )
        lines.append(f"- Evaluated candidate n values: {ss['n_evaluations']}")

    lines += ["", "## Results", ""]
    header, rows = _evaluation_rows(params, result)
    lines += _md_table(header, rows)

    lines += [
        "",
        "## Resolved parameters",
        "",
        "| Parameter | Value | Source |",
        "| --- | --- | --- |",
    ]
    resolved = params.to_resolved_dict()
    for key, value in resolved.items():
        lines.append(
            "| "
            + " | ".join(
                [
                    _md_cell(key),
                    _md_cell(_parameter_value_for_report(value)),
                    _md_cell(params.parameter_sources.get(key, "derived")),
                ]
            )
            + " |"
        )

    lines += ["", "## Statistical method", "", f"- {TEST_DESCRIPTIONS[params.design]}"]
    design_details = build_design_details(params)
    if params.design == "paired":
        lines.append(
            "- Implied within-subject correlation from the shared gamma frailty: "
            f"{_format_float(design_details['implied_within_subject_correlation'] or 0.0, 6)}"
        )
    lines.append(
        "- Log2(count + 1) test scale with equal-library-size assumption; NB2 gamma-Poisson "
        "count generator; see Assumptions below."
    )

    lines += ["", "## Supported scope", ""]
    lines.append("- Designs: two_group, paired, multi_group (one explicit zero-sum contrast).")
    lines.append(
        "- Modes: power at fixed balanced n_per_group; sample_size target-power "
        "search over an explicit n_grid or min_n/max_n bisection bounds."
    )
    lines.append(
        "- Effect specifications: log2fc + baseline_mean, or explicit group_means "
        "(multi_group also requires groups and contrast)."
    )
    lines.append(
        "- Dispersion: explicit NB2 phi, explicit BCV sqrt(phi), or pilot-data "
        "weighted method-of-moments estimate; effect size is never estimated from pilot data."
    )
    lines.append("- Inference: per-test single representative gene/contrast; no FDR correction.")

    lines += ["", "## Assumptions", ""]
    for item in build_assumptions(params):
        lines.append(f"- {item}")

    lines += ["", "## Scope and limitations", ""]
    for item in build_limitations(params):
        lines.append(f"- {item}")

    if params.pilot_estimation is not None:
        lines += ["", "## Pilot data estimation", "", "```json"]
        lines.append(
            json.dumps(params.pilot_estimation, ensure_ascii=False, indent=2, sort_keys=True)
        )
        lines += ["```"]

    lines += ["", "## Inputs", ""]
    if inputs:
        lines += _md_table(
            ["role", "path", "source", "size", "sha256"],
            [
                [
                    entry.get("role"),
                    entry.get("path"),
                    entry.get("source"),
                    entry.get("size"),
                    entry.get("sha256"),
                ]
                for entry in inputs
            ],
        )
    else:
        lines.append("No external input files were used (all parameters supplied directly).")

    lines += ["", "## Software versions", ""]
    sw = software_versions()
    lines += [
        f"- {POWER_TOOL_NAME}: {sw['tool']['version']} "
        f"({sw['tool']['module']}; entrypoint {sw['tool']['entrypoint']})",
        f"- Python: {sw['python']['version']} ({sw['python']['implementation']})",
        f"- Platform: {sw['platform']['system']} {sw['platform']['release']} "
        f"({sw['platform']['machine']})",
        f"- Random generator: {sw['random']['generator']}",
        f"- Seed derivation: `{sw['random']['seed_derivation']}`",
    ]
    lines += ["", "## Warnings", ""]
    if params.warnings:
        for warning in params.warnings:
            lines.append(f"- {warning}")
    else:
        lines.append("None.")
    lines.append("")
    return "\n".join(lines)


def export_power_analysis(
    params: PowerParameters,
    result: dict[str, Any],
    out_dir: Path | str,
    *,
    extra_inputs: Sequence[Mapping[str, Any]] = (),
) -> dict[str, Any]:
    """Write report, TSV results table and JSON manifest to ``out_dir``."""
    out = Path(out_dir)
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise PowerAnalysisError(f"cannot create output directory {out}: {exc}") from exc
    if not out.is_dir():
        raise PowerAnalysisError(f"output path is not a directory: {out}")

    all_inputs: list[Mapping[str, Any]] = [*extra_inputs, *params.input_files]
    report_path = out / POWER_REPORT_FILENAME
    results_path = out / POWER_RESULTS_FILENAME
    manifest_path = out / POWER_MANIFEST_FILENAME

    report_text = render_report(params, result, inputs=all_inputs)
    atomic_write_text(report_path, report_text)

    header, rows = _evaluation_rows(params, result)
    write_tsv(results_path, header, rows, cell=_tsv_cell, atomic=True)

    outputs: dict[str, dict[str, Any]] = {}
    for filename in (POWER_REPORT_FILENAME, POWER_RESULTS_FILENAME):
        path = out / filename
        outputs[filename] = {
            "size": path.stat().st_size,
            "sha256": sha256_file(path),
        }

    manifest: dict[str, Any] = {
        "schema_version": POWER_MANIFEST_SCHEMA_VERSION,
        "kind": "rtrans_power_manifest",
        "tool": {
            "name": POWER_TOOL_NAME,
            "version": POWER_TOOL_VERSION,
            "entrypoint": "bin/rtrans-power.py",
            "module": "workflow/scripts/power_analysis.py",
        },
        "created_at": utc_now_iso(),
        "status": "ok",
        "analysis_mode": result["analysis_mode"],
        "parameters": {
            "resolved": params.to_resolved_dict(),
            "sources": dict(params.parameter_sources),
        },
        "scope": build_scope(),
        "design_details": build_design_details(params),
        "assumptions": build_assumptions(params),
        "limitations": build_limitations(params),
        "pilot_estimation": params.pilot_estimation,
        "seed_derivation": {
            "formula": (
                "int.from_bytes(sha256('rtrans-power:<tool_version>:<seed>:<n_per_group>')"
                ".digest()[:8], 'big')"
            ),
            "tool_version": POWER_TOOL_VERSION,
        },
        "results": {
            "analysis_mode": result["analysis_mode"],
            "evaluations": result["evaluations"],
            "power_at_n": result["power_at_n"],
            "sample_size": result["sample_size"],
            "meets_target": result["meets_target"],
            "monte_carlo": {
                "power_estimator": "rejections / simulations",
                "interval": "Wilson score 95%",
                "degenerate_policy": "counted as non-rejections and reported explicitly",
            },
        },
        "warnings": list(params.warnings),
        "software": software_versions(),
        "inputs": all_inputs,
        "outputs": {
            "files": [POWER_REPORT_FILENAME, POWER_RESULTS_FILENAME],
            "file_sizes": {name: meta["size"] for name, meta in outputs.items()},
            "sha256": {name: meta["sha256"] for name, meta in outputs.items()},
        },
    }
    atomic_write_json(manifest_path, manifest)
    return manifest
