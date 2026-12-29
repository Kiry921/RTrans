#!/usr/bin/env python3
"""Independent reference validation for rtrans-power (issue #58).

Compares the deterministic ``rtrans-power`` Monte-Carlo power estimates against
an independent analytic delta-method reference on ``log2(count + 1)`` for the
scenarios in ``tests/fixtures/validation/power/scenarios.json``.  Discrepancies
are recorded explicitly; low-count scenarios are marked as approximating limits
rather than forced into a tolerance.

An independent R Monte-Carlo + edgeR/DESeq2-style count-GLM reference lives in
``benchmarks/power_reference_benchmark.R`` and is run on the ``eimb2`` server;
the server results are stored separately under ``docs/validation/`` and are not
fabricated here.

Usage::

    python benchmarks/power_reference_validation.py \
        --scenarios tests/fixtures/validation/power/scenarios.json \
        --out-dir docs/validation
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import power_analysis as pa  # noqa: E402

Z_TWO_SIDED = 1.959963984540054


def _normal_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _z_for(alpha: float, alternative: str) -> float:
    if alternative != "two_sided":
        # One-sided normal quantile via bisection on the normal CDF.
        lo, hi = -8.0, 8.0
        target = 1.0 - alpha
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if _normal_cdf(mid) < target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    return Z_TWO_SIDED


def _approx_power_normal(theta: float, se: float, alpha: float, alternative: str) -> float:
    if not (math.isfinite(theta) and math.isfinite(se)) or se <= 0.0:
        return float("nan")
    z_alpha = _z_for(alpha, alternative)
    ratio = theta / se
    if alternative == "two_sided":
        return _normal_cdf(abs(ratio) - z_alpha) - _normal_cdf(-abs(ratio) - z_alpha)
    if alternative == "greater":
        return _normal_cdf(ratio - z_alpha)
    return _normal_cdf(-ratio - z_alpha)


def analytic_delta_reference(params: pa.PowerParameters, n_per_group: int) -> dict[str, Any]:
    """Independent large-count delta-method normal approximation.

    On the ``log2(X)`` scale with ``X ~ NB2(mu, phi)`` the delta method gives
    ``Var(log2 X) ~ (1/mu + phi) / (ln 2)^2``.  The pseudocount ``+1`` and
    low-count skew are not modelled, so scenarios with small ``baseline_mean``
    are flagged as outside the approximation's reliable range.
    """
    groups = params.groups
    ln2_sq = math.log(2.0) ** 2
    if params.design == "paired":
        if len(groups) != 2:
            return {"power": float("nan"), "se": float("nan"), "applicable": False}
        mu_ref = params.group_means[groups[0]]
        mu_treat = params.group_means[groups[1]]
        var_ref = (1.0 / mu_ref + params.dispersion) / ln2_sq
        var_treat = (1.0 / mu_treat + params.dispersion) / ln2_sq
        # Log-gamma frailty variance is approximately phi for moderate/large shape.
        cov = params.dispersion / ln2_sq
        var_diff = var_ref + var_treat - 2.0 * cov
        theta = math.log2(mu_treat) - math.log2(mu_ref)
        if var_diff <= 0.0 or not math.isfinite(var_diff):
            return {"power": float("nan"), "se": float("nan"), "applicable": False}
        se = math.sqrt(var_diff / n_per_group)
        applicable = min(mu_ref, mu_treat) >= 30.0 and params.dispersion <= 0.5
        return {
            "power": _approx_power_normal(theta, se, params.alpha, params.alternative),
            "se": se,
            "applicable": applicable,
            "note": "paired delta approximation uses cov(log2 X) ~ phi/(ln2)^2",
        }
    theta = 0.0
    var_sum = 0.0
    for group in groups:
        mu = params.group_means[group]
        c = params.contrast[group]
        theta += c * math.log2(mu)
        var_sum += (c * c) * (1.0 / mu + params.dispersion) / ln2_sq
    se = math.sqrt(var_sum / n_per_group)
    min_mu = min(params.group_means[g] for g in groups)
    applicable = min_mu >= 30.0 and params.dispersion <= 0.5
    return {
        "power": _approx_power_normal(theta, se, params.alpha, params.alternative),
        "se": se,
        "applicable": applicable,
        "note": "delta method on log2(count) scale; pseudocount +1 ignored",
    }


def _scenario_summary(entry: dict[str, Any]) -> dict[str, Any]:
    if entry["design"] == "multi_group":
        effect = "contrast " + ",".join(f"{g}={entry['contrast'][g]:g}" for g in entry["groups"])
    else:
        effect = f"log2fc={entry['log2fc']:g}"
    return (
        f"{entry['design']}; baseline={entry.get('baseline_mean', 'group_means')}; "
        f"dispersion={entry['dispersion']:g}; {effect}; n={entry['n_per_group']}"
    )


def evaluate_scenarios(
    scenarios: list[dict[str, Any]], *, simulations_override: int | None = None
) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    for entry in scenarios:
        raw = {k: v for k, v in entry.items() if k in pa.ALLOWED_PARAMETER_KEYS}
        raw["simulations"] = (
            simulations_override if simulations_override is not None else entry["simulations"]
        )
        params = pa.resolve_parameters(raw)
        assert params.n_per_group is not None
        ev = pa.simulate_power(params, params.n_per_group)
        analytic = analytic_delta_reference(params, params.n_per_group)
        sim_power = float(ev["power"])
        mc_se = float(ev["monte_carlo_se"])
        analytic_power = float(analytic["power"])
        discrepancy = sim_power - analytic_power if math.isfinite(analytic_power) else float("nan")
        tolerance = max(0.04, 3.0 * mc_se)
        within = (
            bool(math.isfinite(discrepancy) and abs(discrepancy) <= tolerance)
            if analytic.get("applicable")
            else None
        )
        results.append(
            {
                "scenario_id": entry["id"],
                "design": params.design,
                "groups": list(params.groups),
                "baseline_mean": params.baseline_mean,
                "group_means": dict(params.group_means),
                "contrast": dict(params.contrast),
                "dispersion": params.dispersion,
                "log2fc": params.log2fc,
                "n_per_group": params.n_per_group,
                "alpha": params.alpha,
                "alternative": params.alternative,
                "simulations": params.simulations,
                "seed": params.seed,
                "rtrans_power": sim_power,
                "rejections": ev["rejections"],
                "degenerate_simulations": ev["degenerate_simulations"],
                "monte_carlo_se": mc_se,
                "power_ci95_low": ev["power_ci95_low"],
                "power_ci95_high": ev["power_ci95_high"],
                "rng_seed": ev["rng_seed"],
                "residual_df": ev["residual_df"],
                "analytic_delta_power": analytic_power,
                "analytic_delta_se": analytic.get("se"),
                "analytic_reference_applicable": bool(analytic.get("applicable")),
                "analytic_note": analytic.get("note", ""),
                "discrepancy_sim_minus_analytic": discrepancy,
                "acceptance_tolerance": tolerance,
                "within_acceptance": within,
                "scenario_description": _scenario_summary(entry),
            }
        )
    return results


RESULT_COLUMNS = (
    "scenario_id",
    "design",
    "dispersion",
    "log2fc",
    "n_per_group",
    "simulations",
    "rtrans_power",
    "monte_carlo_se",
    "power_ci95_low",
    "power_ci95_high",
    "analytic_delta_power",
    "analytic_reference_applicable",
    "discrepancy_sim_minus_analytic",
    "acceptance_tolerance",
    "within_acceptance",
    "scenario_description",
    "analytic_note",
)


def _format(value: Any) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return f"{value:.6f}"
    return str(value)


def _render_markdown(payload: dict[str, Any]) -> str:
    rows = payload["results"]
    lines = [
        "# Prospective power validation against independent reference (issue #58)",
        "",
        "- Status: **experimental validation** (issue #58); `rtrans-power` remains an",
        "  opt-in standalone calculator, not a production-validated design tool.",
        f"- Generated (UTC): {payload['generated_at']}",
        (
            "- Software: Python {}; rtrans-power {}; scenarios: {} file".format(
                payload["software"]["python"],
                payload["software"]["rtrans_power"],
                payload["scenarios_file"],
            )
        ),
        "",
        "## Method",
        "",
        "- rtrans-power: deterministic gamma-Poisson NB2 simulation (`rtrans_power`",
        "  column), pooled OLS contrast t-test on `log2(count + 1)` (or paired",
        "  t-test on within-subject differences) with `p <= alpha`.",
        "- Independent analytic reference: large-count delta-method normal",
        "  approximation on the log2 scale, `Var(log2 X) ~ (1/mu + phi)/(ln 2)^2`",
        "  (paired design approximates `cov(log2 X) ~ phi/(ln 2)^2`).",
        "- Discrepancies are `rtrans_power - analytic_delta_power`. Acceptance",
        "  tolerance is `max(0.04, 3 * MC SE)`; low-count scenarios",
        "  (`baseline_mean < 30`) are recorded but flagged as outside the analytic",
        "  approximation's reliable range (`within_acceptance = NA`).",
        "",
        "## Results",
        "",
        "| scenario | design | disp | log2fc | n | rtrans | MC SE | analytic | discrepancy | tol | within | applicable |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for row in rows:
        lines.append(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |".format(
                row["scenario_id"],
                row["design"],
                _format(row["dispersion"]),
                _format(row["log2fc"]),
                row["n_per_group"],
                _format(row["rtrans_power"]),
                _format(row["monte_carlo_se"]),
                _format(row["analytic_delta_power"]),
                _format(row["discrepancy_sim_minus_analytic"]),
                _format(row["acceptance_tolerance"]),
                _format(row["within_acceptance"]),
                _format(row["analytic_reference_applicable"]),
            )
        )
    summary = payload["summary"]
    lines.extend(
        [
            "",
            "## Summary and recorded discrepancies",
            "",
            f"- Scenarios evaluated: {summary['n_scenarios']}.",
            "- Applicable analytic comparisons: {applicable}; within tolerance: {within};".format(
                applicable=summary["n_analytic_applicable"],
                within=summary["n_within_acceptance"],
            ),
            f"  outside tolerance: {summary['n_outside_acceptance']}.",
            (
                "- Maximum absolute discrepancy among applicable comparisons: {}.".format(
                    _format(summary["max_abs_discrepancy_applicable"])
                )
            ),
            (
                "- Non-applicable low-count scenarios (expected approximation gap, "
                "recorded not hidden): {}.".format(
                    ", ".join(summary["non_applicable_scenarios"]) or "none"
                )
            ),
            "",
            "## Limits",
            "",
            "- The analytic reference ignores the `+1` pseudocount, Jensen bias and",
            "  finite-sample t/F distribution; it is a normal approximation on the",
            "  log2 scale, not an edgeR/DESeq2 count-GLM model.",
            "- Independent R Monte-Carlo and edgeR count-GLM cross-checks are run",
            "  separately on `eimb2` (`benchmarks/power_reference_benchmark.R`) and",
            "  stored as `docs/validation/power_server_reference.*`; see",
            "  `docs/power_validation.md` for the combined interpretation.",
            "- rtrans-power remains per-test (no FDR, common dispersion, balanced",
            "  groups, equal library sizes) and is not claimed to replace count-aware",
            "  GLM power tools.",
            "",
        ]
    )
    return "\n".join(lines)


def write_outputs(
    results: list[dict[str, Any]],
    *,
    out_dir: Path,
    scenarios_file: str,
    simulations_override: int | None,
) -> dict[str, Any]:
    applicable = [r for r in results if r["analytic_reference_applicable"]]
    within = [r for r in applicable if r["within_acceptance"] is True]
    outside = [r for r in applicable if r["within_acceptance"] is False]
    discrepancies = [
        abs(r["discrepancy_sim_minus_analytic"])
        for r in applicable
        if math.isfinite(r["discrepancy_sim_minus_analytic"])
    ]
    payload: dict[str, Any] = {
        "schema_version": 1,
        "kind": "rtrans_power_reference_validation",
        "status": "experimental_validation",
        "generated_at": pa.utc_now_iso(),
        "software": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "rtrans_power": pa.POWER_TOOL_VERSION,
        },
        "scenarios_file": scenarios_file,
        "simulations_override": simulations_override,
        "method": {
            "rtrans": "rtrans-power deterministic NB2 gamma-Poisson simulation; pooled OLS/paired t on log2(count+1)",
            "reference": "independent delta-method normal approximation on log2 scale",
            "discrepancy": "rtrans_power - analytic_delta_power",
            "acceptance": "abs(discrepancy) <= max(0.04, 3 * monte_carlo_se) for applicable scenarios (baseline_mean >= 30, dispersion <= 0.5)",
        },
        "summary": {
            "n_scenarios": len(results),
            "n_analytic_applicable": len(applicable),
            "n_within_acceptance": len(within),
            "n_outside_acceptance": len(outside),
            "outside_acceptance_scenarios": [r["scenario_id"] for r in outside],
            "max_abs_discrepancy_applicable": max(discrepancies) if discrepancies else None,
            "non_applicable_scenarios": [
                r["scenario_id"] for r in results if not r["analytic_reference_applicable"]
            ],
        },
        "results": results,
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_lines = ["\t".join(RESULT_COLUMNS)]
    for row in results:
        tsv_lines.append("\t".join(_format(row.get(col)) for col in RESULT_COLUMNS))
    (out_dir / "power_validation_results.tsv").write_text(
        "\n".join(tsv_lines) + "\n", encoding="utf-8", newline="\n"
    )
    (out_dir / "power_validation_summary.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    (out_dir / "power_validation_report.md").write_text(
        _render_markdown(payload), encoding="utf-8", newline="\n"
    )
    return payload


def load_scenarios(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("kind") != "rtrans_power_validation_scenarios":
        raise ValueError(f"unexpected scenario fixture kind in {path.as_posix()}")
    scenarios = payload.get("scenarios")
    if not isinstance(scenarios, list) or not scenarios:
        raise ValueError("scenario fixture must contain a non-empty scenarios list")
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scenarios",
        type=Path,
        default=ROOT / "tests" / "fixtures" / "validation" / "power" / "scenarios.json",
    )
    parser.add_argument("--out-dir", type=Path, default=ROOT / "docs" / "validation")
    parser.add_argument(
        "--simulations",
        type=int,
        default=None,
        help="Override scenario simulations (for quick smoke runs/tests).",
    )
    args = parser.parse_args(argv)
    scenarios_path = args.scenarios if args.scenarios.is_absolute() else Path.cwd() / args.scenarios
    out_dir = args.out_dir if args.out_dir.is_absolute() else Path.cwd() / args.out_dir
    payload = load_scenarios(scenarios_path.resolve())
    try:
        scenarios_rel = scenarios_path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        scenarios_rel = scenarios_path.as_posix()
    results = evaluate_scenarios(payload["scenarios"], simulations_override=args.simulations)
    summary = write_outputs(
        results,
        out_dir=out_dir.resolve(),
        scenarios_file=scenarios_rel,
        simulations_override=args.simulations,
    )
    print(json.dumps(summary["summary"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
