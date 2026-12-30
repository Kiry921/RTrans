"""CLI parser, config merge and ``rtrans-power`` main entry point."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Sequence

from rtrans_core.hashing import sha256_file

from .constants import (
    ALTERNATIVES,
    DESIGNS,
    MODES,
    POWER_MANIFEST_FILENAME,
    POWER_REPORT_FILENAME,
    POWER_RESULTS_FILENAME,
    POWER_TOOL_NAME,
    POWER_TOOL_VERSION,
)
from .models import PowerAnalysisError, PowerParameters
from .params import resolve_parameters
from .report import (
    build_assumptions,
    build_design_details,
    build_limitations,
    build_scope,
    export_power_analysis,
    software_versions,
)
from .stats import run_power_analysis


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _parse_cli_list_or_json(spec: str, name: str) -> Any:
    text = spec.strip()
    if not text:
        raise PowerAnalysisError(f"{name} must not be empty")
    if text.startswith("[") or text.startswith("{"):
        try:
            return json.loads(text)
        except json.JSONDecodeError as exc:
            raise PowerAnalysisError(f"cannot parse {name} as JSON: {exc}") from exc
    return None


def _parse_cli_groups(spec: str) -> list[str]:
    parsed = _parse_cli_list_or_json(spec, "--groups")
    if parsed is not None:
        if not isinstance(parsed, list):
            raise PowerAnalysisError("--groups JSON value must be a list of group names")
        return parsed
    names = [part.strip() for part in spec.split(",")]
    if any(not name for name in names):
        raise PowerAnalysisError("--groups must be a comma-separated list of non-empty names")
    return names


def _parse_cli_pairs_or_json(spec: str, name: str) -> Any:
    parsed = _parse_cli_list_or_json(spec, name)
    if parsed is not None:
        return parsed
    result: dict[str, float] = {}
    for part in spec.split(","):
        if "=" not in part:
            raise PowerAnalysisError(
                f"{name} must be JSON or comma-separated name=value pairs, got {spec!r}"
            )
        key_part, value_part = part.split("=", 1)
        key = key_part.strip()
        if not key:
            raise PowerAnalysisError(f"{name} has an empty name in {spec!r}")
        if key in result:
            raise PowerAnalysisError(f"{name} contains duplicate entry for {key!r}")
        try:
            value = float(value_part.strip())
        except ValueError as exc:
            raise PowerAnalysisError(
                f"{name} value for {key!r} is not numeric: {value_part!r}"
            ) from exc
        result[key] = value
    return result


def _parse_cli_n_grid(spec: str) -> list[int]:
    parsed = _parse_cli_list_or_json(spec, "--n-grid")
    if parsed is not None:
        if not isinstance(parsed, list):
            raise PowerAnalysisError("--n-grid JSON value must be a list of integers")
        return parsed
    values: list[int] = []
    for part in spec.split(","):
        text = part.strip()
        if not text:
            raise PowerAnalysisError("--n-grid contains an empty entry")
        try:
            values.append(int(text))
        except ValueError as exc:
            raise PowerAnalysisError(f"--n-grid entry is not an integer: {text!r}") from exc
    return values


def load_config_file(path: Path) -> dict[str, Any]:
    """Load a JSON or YAML configuration mapping."""
    if not path.exists() or not path.is_file():
        raise PowerAnalysisError(f"config file not found: {path}")
    suffix = path.suffix.lower()
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise PowerAnalysisError(f"cannot read config file {path}: {exc}") from exc
    if suffix == ".json":
        try:
            data = json.loads(text)
        except json.JSONDecodeError as exc:
            raise PowerAnalysisError(f"cannot parse JSON config {path}: {exc}") from exc
    elif suffix in (".yaml", ".yml"):
        try:
            import yaml
        except Exception as exc:
            raise PowerAnalysisError(
                "PyYAML is required to read YAML config files; install PyYAML or use JSON"
            ) from exc
        try:
            data = yaml.safe_load(text)
        except Exception as exc:
            raise PowerAnalysisError(f"cannot parse YAML config {path}: {exc}") from exc
    else:
        raise PowerAnalysisError(
            f"unsupported config extension {suffix!r} for {path}; use .json, .yaml or .yml"
        )
    if data is None:
        data = {}
    if not isinstance(data, dict):
        raise PowerAnalysisError(
            f"config {path} must contain a mapping of parameter names to values"
        )
    for key in data:
        if not isinstance(key, str):
            raise PowerAnalysisError(f"config {path} has a non-string parameter name: {key!r}")
    return data


def _cli_overrides(args: argparse.Namespace) -> dict[str, Any]:
    cli: dict[str, Any] = {}
    if args.design is not None:
        cli["design"] = args.design
    if args.dispersion is not None:
        cli["dispersion"] = args.dispersion
    if args.bcv is not None:
        cli["bcv"] = args.bcv
    if args.baseline_mean is not None:
        cli["baseline_mean"] = args.baseline_mean
    if args.log2fc is not None:
        cli["log2fc"] = args.log2fc
    if args.group_means is not None:
        cli["group_means"] = _parse_cli_pairs_or_json(args.group_means, "--group-means")
    if args.groups is not None:
        cli["groups"] = _parse_cli_groups(args.groups)
    if args.contrast is not None:
        cli["contrast"] = _parse_cli_pairs_or_json(args.contrast, "--contrast")
    if args.alpha is not None:
        cli["alpha"] = args.alpha
    if args.alternative is not None:
        cli["alternative"] = args.alternative
    if args.simulations is not None:
        cli["simulations"] = args.simulations
    if args.seed is not None:
        cli["seed"] = args.seed
    if args.mode is not None:
        cli["mode"] = args.mode
    if args.n_per_group is not None:
        cli["n_per_group"] = args.n_per_group
    if args.target_power is not None:
        cli["target_power"] = args.target_power
    if args.min_n is not None:
        cli["min_n"] = args.min_n
    if args.max_n is not None:
        cli["max_n"] = args.max_n
    if args.n_grid is not None:
        cli["n_grid"] = _parse_cli_n_grid(args.n_grid)
    if args.pilot_counts is not None:
        cli["pilot_counts"] = args.pilot_counts
    if args.pilot_samples is not None:
        cli["pilot_samples"] = args.pilot_samples
    if args.reference_group is not None:
        cli["reference_group"] = args.reference_group
    return cli


def _build_parser() -> argparse.ArgumentParser:
    epilog = """\
Requires explicit dispersion (or bcv or pilot data) and an explicit effect size
(log2fc + baseline_mean, or group_means); missing values are errors, never guessed.

Examples:
  # two-group power at fixed n
  python bin/rtrans-power.py --design two_group --baseline-mean 50 \\
      --dispersion 0.1 --log2fc 1 --n-per-group 10 --simulations 2000 --seed 1 \\
      --out-dir power_out

  # sample-size search for multi-group with explicit contrast
  python bin/rtrans-power.py --design multi_group --groups control,mid,treated \\
      --group-means control=50,mid=75,treated=150 \\
      --contrast control=-1,mid=0,treated=1 --dispersion 0.05 \\
      --target-power 0.8 --min-n 3 --max-n 60 --seed 7 --out-dir power_out

  # pilot-data dispersion/baseline with explicit effect size
  python bin/rtrans-power.py --config examples/power_analysis/example_config.yaml \\
      --out-dir power_out --json

Exit codes: 0 success (including explicit target_unreachable_within_bounds result),
1 validation/input/output error, 2 command-line usage error.
"""
    parser = argparse.ArgumentParser(
        prog="rtrans-power",
        description=(
            "Prospective power and sample-size analysis for RNA-Seq designs using "
            "deterministic gamma-Poisson (NB2) simulations and explicit assumptions."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=epilog,
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {POWER_TOOL_VERSION}")
    parser.add_argument(
        "--config", metavar="PATH", help="JSON or YAML parameter file; CLI options override it"
    )
    parser.add_argument(
        "--out-dir",
        metavar="DIR",
        help="Write power_report.md, power_results.tsv and power_manifest.json to DIR",
    )
    parser.add_argument(
        "--json", action="store_true", help="Print a machine-readable JSON summary to stdout"
    )
    parser.add_argument(
        "--design", choices=DESIGNS, help="Design: two_group, paired or multi_group"
    )
    parser.add_argument(
        "--dispersion", type=float, help="NB2 dispersion phi (Var = mu + phi*mu^2); >= 0"
    )
    parser.add_argument(
        "--bcv",
        type=float,
        help="Biological coefficient of variation = sqrt(phi); alternative to --dispersion",
    )
    parser.add_argument(
        "--baseline-mean",
        type=float,
        help="Reference-group mean count (required with --log2fc unless from pilot)",
    )
    parser.add_argument(
        "--log2fc", type=float, help="log2 fold change treatment vs reference (two_group/paired)"
    )
    parser.add_argument(
        "--group-means",
        metavar="SPEC",
        help="Group means: JSON list/mapping or comma-separated name=value pairs",
    )
    parser.add_argument(
        "--groups",
        metavar="SPEC",
        help="Comma-separated names (JSON list also accepted); order is reference,treatment for two_group/paired",
    )
    parser.add_argument(
        "--contrast",
        metavar="SPEC",
        help="multi_group contrast: JSON list/mapping or comma-separated name=coefficient pairs; must sum to 0",
    )
    parser.add_argument(
        "--alpha", type=float, help="Significance threshold 0<alpha<1 (default: 0.05)"
    )
    parser.add_argument(
        "--alternative", choices=ALTERNATIVES, help="Alternative hypothesis (default: two_sided)"
    )
    parser.add_argument(
        "--simulations", type=int, help="Number of simulated datasets >= 10 (default: 1000)"
    )
    parser.add_argument("--seed", type=int, help="Non-negative base RNG seed (default: 1)")
    parser.add_argument(
        "--mode", choices=MODES, help="Analysis mode: power (fixed n) or sample_size (target power)"
    )
    parser.add_argument(
        "--n-per-group", type=int, help="Balanced samples per group (power mode) or pairs (paired)"
    )
    parser.add_argument(
        "--target-power",
        type=float,
        help="Target power 0<p<1 (required in sample_size mode; reference in power mode)",
    )
    parser.add_argument(
        "--min-n", type=int, help="Minimum n_per_group for sample_size bisection (default: 2)"
    )
    parser.add_argument(
        "--max-n", type=int, help="Maximum n_per_group for sample_size bisection (default: 100)"
    )
    parser.add_argument(
        "--n-grid",
        metavar="SPEC",
        help="Explicit sample-size candidates: comma-separated integers or JSON list (instead of min/max)",
    )
    parser.add_argument(
        "--pilot-counts", metavar="PATH", help="Pilot counts table (genes x samples TSV/CSV)"
    )
    parser.add_argument(
        "--pilot-samples",
        metavar="PATH",
        help="Pilot sample sheet TSV/CSV with sample,group columns",
    )
    parser.add_argument(
        "--reference-group",
        metavar="NAME",
        help="Pilot reference group for baseline_mean estimation",
    )
    return parser


def _resolve_cli_inputs(
    args: argparse.Namespace,
) -> tuple[dict[str, Any], dict[str, str], list[dict[str, Any]]]:
    cli = _cli_overrides(args)
    config_data: dict[str, Any] = {}
    config_path: Path | None = None
    config_input: list[dict[str, Any]] = []
    if args.config is not None:
        config_path = Path(args.config).resolve()
        config_data = load_config_file(config_path)
        try:
            config_input.append(
                {
                    "role": "config",
                    "path": str(config_path),
                    "source": "cli",
                    "size": config_path.stat().st_size,
                    "sha256": sha256_file(config_path),
                }
            )
        except OSError as exc:
            raise PowerAnalysisError(f"cannot stat config file {config_path}: {exc}") from exc

    merged: dict[str, Any] = {}
    sources: dict[str, str] = {}
    for key, value in config_data.items():
        if value is not None:
            merged[key] = value
            sources[key] = "config"
    for key, value in cli.items():
        merged[key] = value
        sources[key] = "cli"

    # Resolve pilot paths: CLI relative to cwd, config relative to config dir.
    for key in ("pilot_counts", "pilot_samples"):
        if key not in merged:
            continue
        raw_path = merged[key]
        if not isinstance(raw_path, (str, Path)) or not str(raw_path).strip():
            raise PowerAnalysisError(f"{key} must be a non-empty path")
        path = Path(raw_path)
        if not path.is_absolute():
            if sources.get(key) == "config" and config_path is not None:
                path = config_path.parent / path
            else:
                path = Path.cwd() / path
        merged[key] = str(path.resolve())
    return merged, sources, config_input


def _print_human_summary(
    params: PowerParameters,
    result: dict[str, Any],
    output_paths: Sequence[Path],
) -> None:
    print(
        f"{POWER_TOOL_NAME} {POWER_TOOL_VERSION}: design={params.design}, "
        f"mode={result['analysis_mode']}, dispersion={params.dispersion:.6g}, "
        f"bcv={params.bcv:.6g}, alpha={params.alpha}, alternative={params.alternative}, "
        f"simulations={params.simulations}, seed={params.seed}"
    )
    if result["analysis_mode"] == "power":
        ev = result["power_at_n"]
        print(
            f"Power at n_per_group={ev['n_per_group']}: {ev['power']:.6f} "
            f"(95% CI {ev['power_ci95_low']:.6f}-{ev['power_ci95_high']:.6f}, "
            f"MC SE {ev['monte_carlo_se']:.6f}, rejections {ev['rejections']}/{ev['simulations']}, "
            f"degenerate {ev['degenerate_simulations']}, rng_seed {ev['rng_seed']})"
        )
        if result["meets_target"] is not None:
            print(
                f"Target power {params.target_power:.6f}: meets_target="
                f"{'TRUE' if result['meets_target'] else 'FALSE'}"
            )
    else:
        ss = result["sample_size"]
        print(
            f"Sample-size search: target={ss['target_power']:.6f}, status={ss['status']}, "
            f"minimal_n_per_group={ss['minimal_n_per_group']}, evaluations={ss['n_evaluations']}"
        )
        for ev in result["evaluations"]:
            print(
                f"  n={ev['n_per_group']}: power={ev['power']:.6f} "
                f"(CI {ev['power_ci95_low']:.6f}-{ev['power_ci95_high']:.6f}, "
                f"rejections {ev['rejections']}/{ev['simulations']}, "
                f"degenerate {ev['degenerate_simulations']}, rng_seed {ev['rng_seed']})"
            )
    for warning in params.warnings:
        print(f"warning: {warning}")
    if output_paths:
        print("Wrote:")
        for path in output_paths:
            print(f"  {path}")
    else:
        print("No output directory requested (use --out-dir DIR to export report/table/manifest).")


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    try:
        merged, sources, config_input = _resolve_cli_inputs(args)
        params = resolve_parameters(merged, sources=sources, base_dir=Path.cwd())
        result = run_power_analysis(params)
        output_paths: list[Path] = []
        manifest: dict[str, Any] | None = None
        if args.out_dir is not None:
            out_dir = Path(args.out_dir)
            manifest = export_power_analysis(params, result, out_dir, extra_inputs=config_input)
            output_paths = [
                out_dir / POWER_REPORT_FILENAME,
                out_dir / POWER_RESULTS_FILENAME,
                out_dir / POWER_MANIFEST_FILENAME,
            ]
    except PowerAnalysisError as exc:
        sys.stderr.write(f"error: {exc}\n")
        return 1
    except OSError as exc:
        sys.stderr.write(f"error: {exc}\n")
        return 1

    if args.json:
        all_inputs = list(config_input) + list(params.input_files)
        payload: dict[str, Any] = {
            "status": "ok",
            "tool": {"name": POWER_TOOL_NAME, "version": POWER_TOOL_VERSION},
            "analysis_mode": result["analysis_mode"],
            "parameters": params.to_resolved_dict(),
            "parameter_sources": dict(params.parameter_sources),
            "scope": build_scope(),
            "design_details": build_design_details(params),
            "pilot_estimation": params.pilot_estimation,
            "warnings": list(params.warnings),
            "assumptions": build_assumptions(params),
            "limitations": build_limitations(params),
            "results": {
                "analysis_mode": result["analysis_mode"],
                "evaluations": result["evaluations"],
                "power_at_n": result["power_at_n"],
                "sample_size": result["sample_size"],
                "meets_target": result["meets_target"],
            },
            "inputs": all_inputs,
            "software": software_versions(),
            "outputs": (
                {
                    "out_dir": str(Path(args.out_dir).resolve()),
                    "files": [str(p.resolve()) for p in output_paths],
                    "manifest": str((Path(args.out_dir) / POWER_MANIFEST_FILENAME).resolve()),
                    "manifest_created_at": manifest.get("created_at") if manifest else None,
                }
                if output_paths
                else None
            ),
        }
        print(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True))
    else:
        _print_human_summary(params, result, output_paths)
    return 0
