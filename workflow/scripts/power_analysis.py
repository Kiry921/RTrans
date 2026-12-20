"""Prospective power and sample-size analysis for RNA-Seq designs (issue #44).

Opt-in, standalone Python tool (standard library only; PyYAML is imported
lazily only when a YAML configuration file is used).  It simulates count data
from an explicit negative-binomial (NB2) gamma-Poisson model and estimates
statistical power or searches for the smallest balanced per-group sample size
meeting a target power.

Supported designs
-----------------
* ``two_group``   - two independent groups (reference vs treatment); pooled
                    OLS contrast t-test on ``log2(count + 1)``.
* ``paired``      - paired subjects/conditions; shared gamma frailty per
                    subject and paired t-test on within-subject differences of
                    ``log2(count + 1)``.
* ``multi_group`` - two or more independent groups with an explicit contrast
                    vector (coefficients must sum to zero); OLS contrast
                    t-test on ``log2(count + 1)`` with pooled residual
                    variance.

Scientific contract
-------------------
* No dispersion, baseline mean or effect size is silently guessed.  Missing
  dispersion/effect/baseline inputs raise ``PowerAnalysisError`` unless they
  are supplied explicitly, derived from explicitly supplied pilot data, or
  (baseline mean only with ``log2fc``) estimated from pilot data with an
  explicit ``reference_group``.
* Dispersion is the NB2 parameter ``phi`` with ``Var(X) = mu + phi * mu^2``;
  ``bcv = sqrt(phi)`` is accepted as an alternative parameterization.
* Pilot-data dispersion is estimated by a documented weighted method of
  moments (see ``estimate_dispersion_from_pilot``); pilot baseline mean is the
  arithmetic mean of reference-group counts across genes and samples.
* Simulations are deterministic for a given resolved parameter set, tool
  version, base seed and ``n_per_group`` (seed derivation is recorded).
* Monte Carlo power is ``rejections / simulations``; degenerate replicates
  with zero residual variance (undefined t statistic) are counted as
  non-rejections and reported explicitly.
* Outputs: deterministic Markdown report and TSV table plus a JSON manifest
  with resolved parameters, parameter sources, assumptions, limitations,
  input hashes, software versions and output hashes.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import random
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

from rtrans_core.hashing import sha256_file
from rtrans_core.io import atomic_write_json, atomic_write_text, write_tsv
from rtrans_core.time import utc_now_iso

POWER_TOOL_NAME = "rtrans-power"
POWER_TOOL_VERSION = "1.0.0"
POWER_MANIFEST_SCHEMA_VERSION = 1

DEFAULT_ALPHA = 0.05
DEFAULT_ALTERNATIVE = "two_sided"
DEFAULT_SIMULATIONS = 1000
DEFAULT_SEED = 1
DEFAULT_MIN_N = 2
DEFAULT_MAX_N = 100
MIN_SIMULATIONS = 10

DESIGNS = ("two_group", "paired", "multi_group")
ALTERNATIVES = ("two_sided", "greater", "less")
MODES = ("power", "sample_size")

POWER_REPORT_FILENAME = "power_report.md"
POWER_RESULTS_FILENAME = "power_results.tsv"
POWER_MANIFEST_FILENAME = "power_manifest.json"

ALLOWED_PARAMETER_KEYS = (
    "design",
    "baseline_mean",
    "dispersion",
    "bcv",
    "log2fc",
    "group_means",
    "groups",
    "contrast",
    "alpha",
    "alternative",
    "simulations",
    "seed",
    "mode",
    "n_per_group",
    "target_power",
    "min_n",
    "max_n",
    "n_grid",
    "reference_group",
    "pilot_counts",
    "pilot_samples",
)

POWER_RESULTS_COLUMNS = [
    "analysis_mode",
    "design",
    "n_per_group",
    "simulations",
    "alpha",
    "alternative",
    "residual_df",
    "rejections",
    "power",
    "monte_carlo_se",
    "power_ci95_low",
    "power_ci95_high",
    "degenerate_simulations",
    "rng_seed",
    "target_power",
    "meets_target",
]

TEST_DESCRIPTIONS = {
    "two_group": (
        "One-way OLS on y=log2(count+1) with pooled residual variance and "
        "contrast (treatment - reference): t = theta_hat / sqrt(s2 * sum(c_g^2)/n), "
        "df = 2*n - 2."
    ),
    "multi_group": (
        "One-way OLS on y=log2(count+1) with pooled residual variance and the "
        "user contrast c (sum(c)=0): theta_hat = sum(c_g * mean_g(y)), "
        "t = theta_hat / sqrt(s2 * sum(c_g^2)/n), df = G*n - G."
    ),
    "paired": (
        "Paired Student t-test on within-subject differences "
        "d = log2(count_treat+1) - log2(count_ref+1): "
        "t = mean(d) / (sd(d)/sqrt(n)), df = n - 1."
    ),
}


class PowerAnalysisError(ValueError):
    """Explicit input/validation/runtime error for the power-analysis tool."""


@dataclass
class PilotData:
    """Validated pilot counts (genes x samples) and sample-to-group mapping."""

    counts_path: Path
    samples_path: Path
    counts_sha256: str
    samples_sha256: str
    counts_size: int
    samples_size: int
    sample_ids: tuple[str, ...]
    sample_groups: dict[str, str]
    genes: tuple[str, ...]
    counts: dict[str, tuple[int, ...]]
    sample_sheet_columns: tuple[str, ...]


@dataclass
class PowerParameters:
    """Resolved and validated parameters for a power or sample-size analysis."""

    design: str
    groups: tuple[str, ...]
    group_means: dict[str, float]
    contrast: dict[str, float]
    dispersion: float
    bcv: float
    dispersion_parameterization: str
    log2fc: float | None
    baseline_mean: float | None
    alpha: float
    alternative: str
    simulations: int
    seed: int
    mode: str
    n_per_group: int | None
    target_power: float | None
    min_n: int | None
    max_n: int | None
    n_grid: tuple[int, ...] | None
    reference_group: str | None
    parameter_sources: dict[str, str]
    pilot_estimation: dict[str, Any] | None
    warnings: tuple[str, ...]
    input_files: tuple[dict[str, Any], ...]

    def to_resolved_dict(self) -> dict[str, Any]:
        return {
            "design": self.design,
            "groups": list(self.groups),
            "group_means": dict(self.group_means),
            "contrast": dict(self.contrast),
            "dispersion": self.dispersion,
            "bcv": self.bcv,
            "dispersion_parameterization": self.dispersion_parameterization,
            "log2fc": self.log2fc,
            "baseline_mean": self.baseline_mean,
            "alpha": self.alpha,
            "alternative": self.alternative,
            "simulations": self.simulations,
            "seed": self.seed,
            "mode": self.mode,
            "n_per_group": self.n_per_group,
            "target_power": self.target_power,
            "min_n": self.min_n,
            "max_n": self.max_n,
            "n_grid": list(self.n_grid) if self.n_grid is not None else None,
            "reference_group": self.reference_group,
        }


# ---------------------------------------------------------------------------
# Numeric validation helpers
# ---------------------------------------------------------------------------


def _as_number(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise PowerAnalysisError(f"{name} must be a finite number, got {value!r}")
    number = float(value)
    if not math.isfinite(number):
        raise PowerAnalysisError(f"{name} must be a finite number, got {value!r}")
    return number


def _as_positive_number(value: Any, name: str) -> float:
    number = _as_number(value, name)
    if number <= 0.0:
        raise PowerAnalysisError(f"{name} must be > 0, got {value!r}")
    return number


def _as_nonnegative_number(value: Any, name: str) -> float:
    number = _as_number(value, name)
    if number < 0.0:
        raise PowerAnalysisError(f"{name} must be >= 0, got {value!r}")
    return number


def _as_int(value: Any, name: str, *, minimum: int | None = None) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise PowerAnalysisError(f"{name} must be an integer, got {value!r}")
    if minimum is not None and value < minimum:
        raise PowerAnalysisError(f"{name} must be >= {minimum}, got {value!r}")
    return value


def _normalize_text(value: Any, name: str) -> str:
    if not isinstance(value, str):
        raise PowerAnalysisError(f"{name} must be a string, got {value!r}")
    text = value.strip()
    if not text:
        raise PowerAnalysisError(f"{name} must be a non-empty string")
    return text


def _validate_probability(value: Any, name: str) -> float:
    number = _as_number(value, name)
    if not 0.0 < number < 1.0:
        raise PowerAnalysisError(f"{name} must satisfy 0 < {name} < 1, got {value!r}")
    return number


def _validate_dispersion_value(phi: float, parameter_name: str) -> float:
    if not math.isfinite(phi) or phi < 0.0:
        raise PowerAnalysisError(f"{parameter_name} must be a finite value >= 0, got {phi!r}")
    if phi > 0.0:
        shape = 1.0 / phi
        if not math.isfinite(shape) or shape <= 0.0:
            raise PowerAnalysisError(
                f"{parameter_name}={phi!r} is outside the numerically supported "
                "gamma-Poisson dispersion range (1/dispersion must be finite and > 0)"
            )
    return phi


def _parse_groups(value: Any, *, name: str = "groups", minimum: int = 2) -> tuple[str, ...]:
    if isinstance(value, str):
        raise PowerAnalysisError(f"{name} must be a list of group names, not a string")
    if not isinstance(value, (list, tuple)):
        raise PowerAnalysisError(f"{name} must be a list of group names")
    if len(value) < minimum:
        raise PowerAnalysisError(f"{name} must contain at least {minimum} group names")
    groups: list[str] = []
    for item in value:
        groups.append(_normalize_text(item, f"{name} entry"))
    if len(set(groups)) != len(groups):
        raise PowerAnalysisError(f"{name} contains duplicate group names: {groups!r}")
    return tuple(groups)


def _parse_vector(
    value: Any,
    groups: tuple[str, ...],
    name: str,
    *,
    positive: bool,
) -> dict[str, float]:
    validator = _as_positive_number if positive else _as_number
    if isinstance(value, Mapping):
        keys = set(value.keys())
        expected = set(groups)
        if keys != expected:
            missing = sorted(expected - keys)
            extra = sorted(str(k) for k in (keys - expected))
            raise PowerAnalysisError(
                f"{name} keys must match groups exactly; missing={missing!r}, extra={extra!r}"
            )
        return {g: validator(value[g], f"{name}[{g!r}]") for g in groups}
    if isinstance(value, (list, tuple)):
        if len(value) != len(groups):
            raise PowerAnalysisError(
                f"{name} list length {len(value)} does not match {len(groups)} groups {list(groups)!r}"
            )
        return {g: validator(value[i], f"{name}[{i}]") for i, g in enumerate(groups)}
    raise PowerAnalysisError(f"{name} must be a mapping group->value or a list aligned with groups")


def _table_delimiter(path: Path) -> str:
    return "," if path.suffix.lower() == ".csv" else "\t"


def _read_tsv_or_csv(path: Path, role: str) -> list[list[str]]:
    if not path.exists():
        raise PowerAnalysisError(f"{role} file not found: {path}")
    if not path.is_file():
        raise PowerAnalysisError(f"{role} path is not a file: {path}")
    try:
        with open(path, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter=_table_delimiter(path)))
    except OSError as exc:
        raise PowerAnalysisError(f"cannot read {role} file {path}: {exc}") from exc
    except csv.Error as exc:
        raise PowerAnalysisError(f"cannot parse {role} file {path}: {exc}") from exc
    if not rows:
        raise PowerAnalysisError(f"{role} file is empty: {path}")
    width = len(rows[0])
    if width == 0:
        raise PowerAnalysisError(f"{role} file has an empty header: {path}")
    cleaned: list[list[str]] = []
    for line_no, row in enumerate(rows, start=1):
        cells = [cell.strip() for cell in row]
        if all(cell == "" for cell in cells):
            raise PowerAnalysisError(f"{role} file {path}: line {line_no} is blank")
        if len(cells) != width:
            raise PowerAnalysisError(
                f"{role} file {path}: line {line_no} has {len(cells)} fields, expected {width}"
            )
        cleaned.append(cells)
    return cleaned


def load_pilot_data(counts_path: Path | str, samples_path: Path | str) -> PilotData:
    """Validate and load pilot count and sample tables.

    Tables are tab-separated (or comma-separated when the file extension is
    ``.csv``).  The sample sheet requires unique ``sample`` and ``group``
    columns (extra columns are allowed).  The counts table has a gene
    identifier in the first column and one column per sample; all sample IDs
    must match the sample sheet exactly.  Counts must be non-negative
    integers.
    """
    counts_p = Path(counts_path)
    samples_p = Path(samples_path)
    sample_rows = _read_tsv_or_csv(samples_p, "pilot_samples")
    sample_header = sample_rows[0]
    if len(set(sample_header)) != len(sample_header):
        raise PowerAnalysisError(
            f"pilot_samples file {samples_p} has duplicate header columns: {sample_header!r}"
        )
    if "sample" not in sample_header or "group" not in sample_header:
        raise PowerAnalysisError(
            f"pilot_samples file {samples_p} must contain 'sample' and 'group' columns; "
            f"found {sample_header!r}"
        )
    sample_idx = sample_header.index("sample")
    group_idx = sample_header.index("group")
    sample_groups: dict[str, str] = {}
    for line_no, row in enumerate(sample_rows[1:], start=2):
        sample_id = row[sample_idx]
        group = row[group_idx]
        if not sample_id:
            raise PowerAnalysisError(
                f"pilot_samples file {samples_p}: line {line_no} has an empty sample ID"
            )
        if not group:
            raise PowerAnalysisError(
                f"pilot_samples file {samples_p}: sample {sample_id!r} has an empty group"
            )
        if sample_id in sample_groups:
            raise PowerAnalysisError(
                f"pilot_samples file {samples_p}: duplicate sample ID {sample_id!r}"
            )
        sample_groups[sample_id] = group
    if not sample_groups:
        raise PowerAnalysisError(f"pilot_samples file {samples_p} has no data rows")

    count_rows = _read_tsv_or_csv(counts_p, "pilot_counts")
    count_header = count_rows[0]
    if not count_header[0]:
        raise PowerAnalysisError(
            f"pilot_counts file {counts_p}: first header cell must name the gene ID column"
        )
    sample_ids = tuple(count_header[1:])
    if not sample_ids:
        raise PowerAnalysisError(
            f"pilot_counts file {counts_p} must contain at least one sample column"
        )
    if any(not s for s in sample_ids):
        raise PowerAnalysisError(
            f"pilot_counts file {counts_p}: empty sample column name in header"
        )
    if len(set(sample_ids)) != len(sample_ids):
        raise PowerAnalysisError(
            f"pilot_counts file {counts_p}: duplicate sample columns in header"
        )
    counts_samples = set(sample_ids)
    sheet_samples = set(sample_groups)
    if counts_samples != sheet_samples:
        missing_in_counts = sorted(sheet_samples - counts_samples)
        missing_in_sheet = sorted(counts_samples - sheet_samples)
        raise PowerAnalysisError(
            "pilot_counts sample columns and pilot_samples sample IDs must match exactly; "
            f"missing_in_counts={missing_in_counts!r}, missing_in_sheet={missing_in_sheet!r}"
        )

    genes: list[str] = []
    counts: dict[str, tuple[int, ...]] = {}
    for line_no, row in enumerate(count_rows[1:], start=2):
        gene = row[0]
        if not gene:
            raise PowerAnalysisError(
                f"pilot_counts file {counts_p}: line {line_no} has an empty gene ID"
            )
        if gene in counts:
            raise PowerAnalysisError(f"pilot_counts file {counts_p}: duplicate gene ID {gene!r}")
        values: list[int] = []
        for j, raw in enumerate(row[1:]):
            if not raw or not raw.isdigit():
                raise PowerAnalysisError(
                    f"pilot_counts file {counts_p}: line {line_no}, gene {gene!r}, "
                    f"sample {sample_ids[j]!r}: count {raw!r} is not a non-negative integer"
                )
            values.append(int(raw))
        genes.append(gene)
        counts[gene] = tuple(values)
    if not genes:
        raise PowerAnalysisError(f"pilot_counts file {counts_p} has no gene rows")

    counts_size = counts_p.stat().st_size
    samples_size = samples_p.stat().st_size
    return PilotData(
        counts_path=counts_p,
        samples_path=samples_p,
        counts_sha256=sha256_file(counts_p),
        samples_sha256=sha256_file(samples_p),
        counts_size=counts_size,
        samples_size=samples_size,
        sample_ids=sample_ids,
        sample_groups=sample_groups,
        genes=tuple(genes),
        counts=counts,
        sample_sheet_columns=tuple(sample_header),
    )


def _pilot_input_files(pilot: PilotData, sources: Mapping[str, str]) -> list[dict[str, Any]]:
    return [
        {
            "role": "pilot_counts",
            "path": str(pilot.counts_path.resolve()),
            "source": sources.get("pilot_counts", "explicit"),
            "size": pilot.counts_size,
            "sha256": pilot.counts_sha256,
        },
        {
            "role": "pilot_samples",
            "path": str(pilot.samples_path.resolve()),
            "source": sources.get("pilot_samples", "explicit"),
            "size": pilot.samples_size,
            "sha256": pilot.samples_sha256,
        },
    ]


def estimate_dispersion_from_pilot(pilot: PilotData) -> tuple[float, dict[str, Any]]:
    """Estimate a common NB2 dispersion from pilot counts by weighted MoM.

    For each gene ``i`` and each replicated group ``g`` (``n_g >= 2``)::

        m_ig = mean_j x_ijg
        SS_ig = sum_j (x_ijg - m_ig)^2
        df_g = n_g - 1

    The common dispersion estimate is::

        phi_raw = sum_{i,g} (SS_ig - df_g * m_ig)
                  / sum_{i,g} (df_g * m_ig^2)

    Because ``E[SS_ig] = df_g * (mu_ig + phi * mu_ig^2)``, the estimator is a
    weighted method of moments across genes and replicated groups.  Negative
    raw estimates are set to the Poisson boundary ``phi = 0`` and recorded via
    ``floored_at_zero`` (never silently clipped).  Groups with a single sample
    contribute no within-group variance information and are excluded.
    """
    group_indices: dict[str, list[int]] = {}
    for j, sample_id in enumerate(pilot.sample_ids):
        group = pilot.sample_groups[sample_id]
        group_indices.setdefault(group, []).append(j)
    usable = {g: idx for g, idx in group_indices.items() if len(idx) >= 2}
    if not usable:
        raise PowerAnalysisError(
            "cannot estimate dispersion from pilot data: no group has at least 2 "
            "replicate samples; supply dispersion or bcv explicitly"
        )

    numerator = 0.0
    denominator = 0.0
    df_per_gene = 0
    for gene in pilot.genes:
        row = pilot.counts[gene]
        for idxs in usable.values():
            df = len(idxs) - 1
            values = [row[j] for j in idxs]
            mean = sum(values) / len(values)
            ss = sum((v - mean) ** 2 for v in values)
            numerator += ss - df * mean
            denominator += df * mean * mean
            df_per_gene += df
    if denominator <= 0.0 or not math.isfinite(denominator):
        raise PowerAnalysisError(
            "cannot estimate dispersion from pilot data: zero denominator "
            "(all within-group means in replicated groups are zero); supply "
            "dispersion or bcv explicitly"
        )
    raw = numerator / denominator
    if not math.isfinite(raw):
        raise PowerAnalysisError(
            f"pilot method-of-moments dispersion is not finite ({raw!r}); supply dispersion explicitly"
        )
    floored = raw < 0.0
    phi = 0.0 if floored else raw
    _validate_dispersion_value(phi, "pilot dispersion estimate")
    details: dict[str, Any] = {
        "method": "weighted_method_of_moments_NB2_within_group",
        "formula": (
            "phi_raw = sum_{genes i, replicated groups g}(SS_ig - df_g * mean_ig) / "
            "sum_{genes i, replicated groups g}(df_g * mean_ig^2); "
            "phi = max(0, phi_raw)"
        ),
        "n_genes": len(pilot.genes),
        "groups": {
            g: {"n_samples": len(idxs), "used_for_mom": len(idxs) >= 2}
            for g, idxs in sorted(group_indices.items())
        },
        "replicated_groups": sorted(usable.keys()),
        "within_group_df_per_gene": df_per_gene,
        "total_within_group_df": df_per_gene * len(pilot.genes),
        "numerator": numerator,
        "denominator": denominator,
        "estimate_raw": raw,
        "estimate": phi,
        "floored_at_zero": floored,
    }
    return phi, details


def estimate_baseline_mean_from_pilot(
    pilot: PilotData, reference_group: str
) -> tuple[float, dict[str, Any]]:
    """Estimate baseline mean count from a pilot reference group.

    The estimate is the arithmetic mean of all counts in the reference group
    across all genes and reference samples::

        baseline_mean = sum_{i,j in reference} x_ij / (n_genes * n_ref_samples)
    """
    ref = _normalize_text(reference_group, "reference_group")
    group_members = [s for s in pilot.sample_ids if pilot.sample_groups[s] == ref]
    if not group_members:
        available = sorted(set(pilot.sample_groups.values()))
        raise PowerAnalysisError(
            f"reference_group {ref!r} is not present in pilot_samples groups {available!r}"
        )
    sample_positions = [pilot.sample_ids.index(s) for s in group_members]
    total = 0
    for gene in pilot.genes:
        row = pilot.counts[gene]
        total += sum(row[j] for j in sample_positions)
    n_values = len(pilot.genes) * len(sample_positions)
    mean = total / n_values
    if mean <= 0.0:
        raise PowerAnalysisError(
            f"pilot reference group {ref!r} has zero mean count; cannot derive "
            "baseline_mean from pilot data (supply baseline_mean explicitly)"
        )
    details: dict[str, Any] = {
        "method": "arithmetic_mean_reference_group_counts",
        "formula": (
            "baseline_mean = sum_{genes i, reference samples j} x_ij / "
            "(n_genes * n_reference_samples)"
        ),
        "reference_group": ref,
        "n_genes": len(pilot.genes),
        "n_reference_samples": len(sample_positions),
        "reference_samples": group_members,
        "sum_counts": total,
        "n_values": n_values,
        "estimate": mean,
    }
    return mean, details


# ---------------------------------------------------------------------------
# Parameter resolution
# ---------------------------------------------------------------------------


def _validate_parameter_keys(raw: Mapping[str, Any]) -> None:
    if not isinstance(raw, Mapping):
        raise PowerAnalysisError("parameters must be a mapping of parameter names to values")
    for key in raw:
        if not isinstance(key, str):
            raise PowerAnalysisError(f"parameter names must be strings, got {key!r}")
    unknown = sorted(set(raw.keys()) - set(ALLOWED_PARAMETER_KEYS))
    if unknown:
        raise PowerAnalysisError(
            f"unknown parameter(s): {', '.join(unknown)}; allowed keys: "
            f"{', '.join(ALLOWED_PARAMETER_KEYS)}"
        )


def _resolve_groups_and_effect(
    raw: Mapping[str, Any],
    design: str,
    *,
    pilot: PilotData | None,
    reference_group_raw: Any,
) -> tuple[
    tuple[str, ...],
    dict[str, float],
    dict[str, float],
    float | None,
    float | None,
    str | None,
    dict[str, str],
]:
    groups_raw = raw.get("groups")
    baseline_raw = raw.get("baseline_mean")
    log2fc_raw = raw.get("log2fc")
    group_means_raw = raw.get("group_means")
    contrast_raw = raw.get("contrast")

    has_log2fc = log2fc_raw is not None
    has_group_means = group_means_raw is not None
    if has_log2fc and has_group_means:
        raise PowerAnalysisError("specify only one of 'log2fc' or 'group_means'")
    if contrast_raw is not None and design != "multi_group":
        raise PowerAnalysisError(
            "contrast is only configurable for multi_group; two_group and paired use "
            "treatment - reference (contrast reference=-1, treatment=+1)"
        )

    if design in ("two_group", "paired"):
        if not has_log2fc and not has_group_means:
            raise PowerAnalysisError(
                "missing effect size: supply 'log2fc' (with 'baseline_mean') or "
                "'group_means' for two_group/paired"
            )
        if has_log2fc:
            log2fc = _as_number(log2fc_raw, "log2fc")
            groups = (
                _parse_groups(groups_raw, name="groups", minimum=2)
                if groups_raw is not None
                else ("reference", "treatment")
            )
            if len(groups) != 2:
                raise PowerAnalysisError(
                    f"groups for {design} must contain exactly 2 names, got {list(groups)!r}"
                )
            sources: dict[str, str] = {"contrast": "derived"}
            if baseline_raw is not None:
                baseline = _as_positive_number(baseline_raw, "baseline_mean")
                sources["baseline_mean"] = "explicit"
            elif pilot is not None:
                if reference_group_raw is None:
                    raise PowerAnalysisError(
                        "missing reference_group: reference_group is required to "
                        "estimate baseline_mean from pilot data"
                    )
                ref = _normalize_text(reference_group_raw, "reference_group")
                baseline, _details = estimate_baseline_mean_from_pilot(pilot, ref)
                sources["baseline_mean"] = "pilot_mom"
            else:
                raise PowerAnalysisError(
                    "missing baseline_mean: baseline_mean is required with log2fc "
                    "unless pilot_counts/pilot_samples and reference_group are supplied"
                )
            try:
                treatment_mean = baseline * (2.0**log2fc)
            except OverflowError as exc:
                raise PowerAnalysisError(
                    f"log2fc={log2fc!r} overflows the implied group mean"
                ) from exc
            if not math.isfinite(treatment_mean) or treatment_mean <= 0.0:
                raise PowerAnalysisError(
                    f"log2fc={log2fc!r} produces a non-finite or non-positive treatment mean"
                )
            group_means = {groups[0]: baseline, groups[1]: treatment_mean}
            contrast = {groups[0]: -1.0, groups[1]: 1.0}
            ref_value = None
            if reference_group_raw is not None:
                ref_value = _normalize_text(reference_group_raw, "reference_group")
            return groups, group_means, contrast, log2fc, baseline, ref_value, sources

        # explicit group_means for two_group / paired
        if baseline_raw is not None:
            raise PowerAnalysisError(
                "baseline_mean cannot be combined with group_means (group means already "
                "specify reference and treatment means)"
            )
        if group_means_raw is None:
            raise PowerAnalysisError("missing group_means")
        if isinstance(group_means_raw, Mapping):
            if groups_raw is None:
                raise PowerAnalysisError(
                    "group_means mapping requires an explicit groups list "
                    "[reference, treatment] to assign roles"
                )
            groups = _parse_groups(groups_raw, name="groups", minimum=2)
            if len(groups) != 2:
                raise PowerAnalysisError(
                    f"groups for {design} must contain exactly 2 names, got {list(groups)!r}"
                )
            group_means = _parse_vector(group_means_raw, groups, "group_means", positive=True)
        elif isinstance(group_means_raw, (list, tuple)):
            groups = (
                _parse_groups(groups_raw, name="groups", minimum=2)
                if groups_raw is not None
                else ("reference", "treatment")
            )
            if len(groups) != 2:
                raise PowerAnalysisError(
                    f"groups for {design} must contain exactly 2 names, got {list(groups)!r}"
                )
            group_means = _parse_vector(group_means_raw, groups, "group_means", positive=True)
        else:
            raise PowerAnalysisError(
                "group_means must be a two-element list [reference_mean, treatment_mean] "
                "or a mapping with explicit groups [reference, treatment]"
            )
        contrast = {groups[0]: -1.0, groups[1]: 1.0}
        ref_value = None
        if reference_group_raw is not None:
            ref_value = _normalize_text(reference_group_raw, "reference_group")
        return groups, group_means, contrast, None, None, ref_value, {"contrast": "derived"}

    # multi_group
    if has_log2fc:
        raise PowerAnalysisError(
            "log2fc is not supported for multi_group; supply groups, group_means and contrast"
        )
    if baseline_raw is not None:
        raise PowerAnalysisError(
            "baseline_mean is not used for multi_group; group_means defines all group means"
        )
    if not has_group_means:
        raise PowerAnalysisError(
            "missing effect size: multi_group requires 'groups', 'group_means' and 'contrast'"
        )
    if groups_raw is None:
        raise PowerAnalysisError("multi_group requires an explicit 'groups' list of >= 2 names")
    groups = _parse_groups(groups_raw, name="groups", minimum=2)
    group_means = _parse_vector(group_means_raw, groups, "group_means", positive=True)
    if contrast_raw is None:
        raise PowerAnalysisError(
            "multi_group requires an explicit 'contrast' mapping/list with coefficients "
            "summing to zero"
        )
    contrast = _parse_vector(contrast_raw, groups, "contrast", positive=False)
    scale = max(1.0, max(abs(v) for v in contrast.values()))
    total = sum(contrast.values())
    if abs(total) > 1e-9 * scale:
        raise PowerAnalysisError(
            f"contrast coefficients must sum to zero (within 1e-9 tolerance), got {total!r}"
        )
    if max(abs(v) for v in contrast.values()) == 0.0:
        raise PowerAnalysisError("contrast coefficients must not all be zero")
    ref_value = None
    if reference_group_raw is not None:
        ref_value = _normalize_text(reference_group_raw, "reference_group")
    return groups, group_means, contrast, None, None, ref_value, {}


def resolve_parameters(
    raw: Mapping[str, Any],
    *,
    sources: Mapping[str, str] | None = None,
    base_dir: Path | str | None = None,
) -> PowerParameters:
    """Validate raw parameters and resolve defaults/pilot estimates."""
    _validate_parameter_keys(raw)
    source_map = dict(sources or {})
    unknown_source_keys = sorted(set(source_map.keys()) - set(ALLOWED_PARAMETER_KEYS))
    if unknown_source_keys:
        raise PowerAnalysisError(
            f"unknown parameter source key(s): {', '.join(unknown_source_keys)}"
        )
    base = Path(base_dir) if base_dir is not None else Path.cwd()
    resolved_sources: dict[str, str] = {}

    def src(key: str, *, default: str | None = None) -> str:
        if source_map.get(key):
            return source_map[key]
        if key in raw and raw[key] is not None:
            return "explicit"
        return default or "not_applicable"

    design_raw = raw.get("design")
    if design_raw is None:
        raise PowerAnalysisError(f"missing design: supply one of {', '.join(DESIGNS)}")
    design = _normalize_text(design_raw, "design")
    if design not in DESIGNS:
        raise PowerAnalysisError(
            f"unsupported design {design!r}; expected one of {', '.join(DESIGNS)}"
        )
    resolved_sources["design"] = src("design")

    alpha = _validate_probability(
        raw["alpha"] if raw.get("alpha") is not None else DEFAULT_ALPHA, "alpha"
    )
    resolved_sources["alpha"] = src("alpha", default="default")

    alternative_raw = (
        raw["alternative"] if raw.get("alternative") is not None else DEFAULT_ALTERNATIVE
    )
    alternative = _normalize_text(alternative_raw, "alternative")
    if alternative not in ALTERNATIVES:
        raise PowerAnalysisError(
            f"unsupported alternative {alternative!r}; expected one of {', '.join(ALTERNATIVES)}"
        )
    resolved_sources["alternative"] = src("alternative", default="default")

    simulations = _as_int(
        raw["simulations"] if raw.get("simulations") is not None else DEFAULT_SIMULATIONS,
        "simulations",
        minimum=MIN_SIMULATIONS,
    )
    resolved_sources["simulations"] = src("simulations", default="default")

    seed = _as_int(
        raw["seed"] if raw.get("seed") is not None else DEFAULT_SEED,
        "seed",
        minimum=0,
    )
    resolved_sources["seed"] = src("seed", default="default")

    warnings: list[str] = []
    input_files: list[dict[str, Any]] = []

    pilot: PilotData | None = None
    counts_raw = raw.get("pilot_counts")
    samples_raw = raw.get("pilot_samples")
    if (counts_raw is None) != (samples_raw is None):
        raise PowerAnalysisError(
            "pilot counts and pilot samples must be supplied together "
            "(pilot_counts and pilot_samples)"
        )
    if counts_raw is not None and samples_raw is not None:
        if not isinstance(counts_raw, (str, Path)) or not str(counts_raw).strip():
            raise PowerAnalysisError("pilot_counts must be a non-empty path")
        if not isinstance(samples_raw, (str, Path)) or not str(samples_raw).strip():
            raise PowerAnalysisError("pilot_samples must be a non-empty path")
        counts_path = Path(counts_raw)
        samples_path = Path(samples_raw)
        if not counts_path.is_absolute():
            counts_path = base / counts_path
        if not samples_path.is_absolute():
            samples_path = base / samples_path
        pilot = load_pilot_data(counts_path, samples_path)
        input_files.extend(_pilot_input_files(pilot, source_map))

    reference_group_raw = raw.get("reference_group")
    if reference_group_raw is not None:
        reference_group_raw = _normalize_text(reference_group_raw, "reference_group")

    # --- dispersion / BCV ---
    dispersion_raw = raw.get("dispersion")
    bcv_raw = raw.get("bcv")
    pilot_dispersion_details: dict[str, Any] | None = None
    pilot_used_for: list[str] = []
    if dispersion_raw is not None and bcv_raw is not None:
        raise PowerAnalysisError("specify only one of 'dispersion' or 'bcv'")
    if dispersion_raw is not None:
        dispersion = _validate_dispersion_value(
            _as_number(dispersion_raw, "dispersion"), "dispersion"
        )
        dispersion_src = src("dispersion")
        dispersion_parameterization = "dispersion"
    elif bcv_raw is not None:
        bcv_input = _as_nonnegative_number(bcv_raw, "bcv")
        dispersion = _validate_dispersion_value(bcv_input * bcv_input, "bcv^2")
        dispersion_src = src("bcv")
        dispersion_parameterization = "bcv"
    else:
        if pilot is None:
            raise PowerAnalysisError(
                "missing dispersion: supply 'dispersion', 'bcv', or pilot data "
                "(pilot_counts + pilot_samples with replicated groups)"
            )
        dispersion, pilot_dispersion_details = estimate_dispersion_from_pilot(pilot)
        dispersion_src = "pilot_mom"
        dispersion_parameterization = "pilot_mom"
        pilot_used_for.append("dispersion")
        if pilot_dispersion_details["floored_at_zero"]:
            warnings.append(
                "pilot method-of-moments dispersion was negative "
                f"(raw={pilot_dispersion_details['estimate_raw']!r}); dispersion was set "
                "to the Poisson boundary 0.0 (see pilot_estimation.dispersion)"
            )
    bcv = math.sqrt(dispersion)
    resolved_sources["dispersion"] = dispersion_src
    resolved_sources["bcv"] = src("bcv") if dispersion_parameterization == "bcv" else "derived"
    resolved_sources["dispersion_parameterization"] = dispersion_src

    # --- groups, means, contrast, effect ---
    (
        groups,
        group_means,
        contrast,
        log2fc,
        baseline_mean,
        reference_group,
        effect_sources,
    ) = _resolve_groups_and_effect(
        raw,
        design,
        pilot=pilot,
        reference_group_raw=reference_group_raw,
    )
    # Resolve the baseline mean a second time only for provenance/details when
    # it came from pilot data with an explicit log2fc.
    pilot_baseline_details: dict[str, Any] | None = None
    if (
        pilot is not None
        and design in ("two_group", "paired")
        and raw.get("log2fc") is not None
        and raw.get("baseline_mean") is None
    ):
        assert reference_group is not None
        _, pilot_baseline_details = estimate_baseline_mean_from_pilot(pilot, reference_group)
        pilot_used_for.append("baseline_mean")

    resolved_sources["groups"] = src(
        "groups", default="derived" if raw.get("groups") is None else "explicit"
    )
    resolved_sources["group_means"] = (
        src("group_means") if raw.get("group_means") is not None else "derived"
    )
    resolved_sources["contrast"] = effect_sources.get("contrast", src("contrast"))
    resolved_sources["log2fc"] = src("log2fc") if log2fc is not None else "not_applicable"
    if baseline_mean is None:
        resolved_sources["baseline_mean"] = "not_applicable"
    elif raw.get("baseline_mean") is not None:
        resolved_sources["baseline_mean"] = src("baseline_mean")
    else:
        resolved_sources["baseline_mean"] = "pilot_mom"
    resolved_sources["reference_group"] = (
        src("reference_group") if reference_group is not None else "not_applicable"
    )

    if pilot is not None and not pilot_used_for:
        warnings.append(
            "pilot_counts/pilot_samples were validated but not used to estimate any "
            "parameter because dispersion and baseline_mean/group_means were supplied explicitly"
        )
    pilot_estimation: dict[str, Any] | None = None
    if pilot is not None:
        pilot_estimation = {
            "used_for": sorted(set(pilot_used_for)),
            "dispersion": pilot_dispersion_details,
            "baseline_mean": pilot_baseline_details,
            "note": (
                None
                if pilot_used_for
                else "pilot files were validated but all required parameters were explicit"
            ),
        }

    # --- mode / sample-size fields ---
    mode_raw = raw.get("mode")
    n_raw = raw.get("n_per_group")
    target_raw = raw.get("target_power")
    min_n_raw = raw.get("min_n")
    max_n_raw = raw.get("max_n")
    grid_raw = raw.get("n_grid")

    n_per_group = None
    if n_raw is not None:
        n_per_group = _as_int(n_raw, "n_per_group", minimum=2)
    target_power = None
    if target_raw is not None:
        target_power = _validate_probability(target_raw, "target_power")

    if mode_raw is not None:
        mode = _normalize_text(mode_raw, "mode")
        if mode not in MODES:
            raise PowerAnalysisError(
                f"unsupported mode {mode!r}; expected one of {', '.join(MODES)}"
            )
        resolved_sources["mode"] = src("mode")
    else:
        if n_per_group is not None and target_power is None:
            mode = "power"
        elif target_power is not None and n_per_group is None:
            mode = "sample_size"
        elif n_per_group is not None and target_power is not None:
            raise PowerAnalysisError(
                "ambiguous analysis mode: both n_per_group and target_power were supplied; "
                "set mode ('power' or 'sample_size') explicitly"
            )
        else:
            raise PowerAnalysisError(
                "specify n_per_group (power mode) or target_power (sample-size mode)"
            )
        resolved_sources["mode"] = "derived"

    min_n: int | None = None
    max_n: int | None = None
    n_grid: tuple[int, ...] | None = None
    if mode == "power":
        if min_n_raw is not None or max_n_raw is not None or grid_raw is not None:
            raise PowerAnalysisError("min_n, max_n and n_grid are only valid in sample_size mode")
        if n_per_group is None:
            raise PowerAnalysisError("power mode requires n_per_group")
        resolved_sources["n_per_group"] = src("n_per_group")
        resolved_sources["target_power"] = (
            src("target_power") if target_power is not None else "not_applicable"
        )
        resolved_sources["min_n"] = "not_applicable"
        resolved_sources["max_n"] = "not_applicable"
        resolved_sources["n_grid"] = "not_applicable"
    else:
        if n_raw is not None:
            raise PowerAnalysisError("n_per_group is not valid in sample_size mode")
        if target_power is None:
            raise PowerAnalysisError("sample_size mode requires target_power")
        resolved_sources["n_per_group"] = "not_applicable"
        resolved_sources["target_power"] = src("target_power")
        if grid_raw is not None:
            if min_n_raw is not None or max_n_raw is not None:
                raise PowerAnalysisError("supply either n_grid or min_n/max_n, not both")
            if not isinstance(grid_raw, (list, tuple)) or not grid_raw:
                raise PowerAnalysisError("n_grid must be a non-empty list of integers >= 2")
            grid_values = [_as_int(v, "n_grid entry", minimum=2) for v in grid_raw]
            if len(set(grid_values)) != len(grid_values):
                raise PowerAnalysisError(f"n_grid contains duplicate values: {grid_values!r}")
            n_grid = tuple(sorted(grid_values))
            resolved_sources["n_grid"] = src("n_grid")
            resolved_sources["min_n"] = "not_applicable"
            resolved_sources["max_n"] = "not_applicable"
        else:
            min_n = _as_int(
                min_n_raw if min_n_raw is not None else DEFAULT_MIN_N,
                "min_n",
                minimum=2,
            )
            max_n = _as_int(
                max_n_raw if max_n_raw is not None else DEFAULT_MAX_N,
                "max_n",
                minimum=2,
            )
            if max_n < min_n:
                raise PowerAnalysisError(f"max_n ({max_n}) must be >= min_n ({min_n})")
            resolved_sources["min_n"] = src("min_n", default="default")
            resolved_sources["max_n"] = src("max_n", default="default")
            resolved_sources["n_grid"] = "not_applicable"

    # Source map needs entries for all resolved parameter keys.
    ordered_sources = {
        key: resolved_sources.get(key, "derived")
        for key in (
            "design",
            "groups",
            "group_means",
            "contrast",
            "dispersion",
            "bcv",
            "dispersion_parameterization",
            "log2fc",
            "baseline_mean",
            "alpha",
            "alternative",
            "simulations",
            "seed",
            "mode",
            "n_per_group",
            "target_power",
            "min_n",
            "max_n",
            "n_grid",
            "reference_group",
        )
    }

    return PowerParameters(
        design=design,
        groups=groups,
        group_means=group_means,
        contrast=contrast,
        dispersion=dispersion,
        bcv=bcv,
        dispersion_parameterization=dispersion_parameterization,
        log2fc=log2fc,
        baseline_mean=baseline_mean,
        alpha=alpha,
        alternative=alternative,
        simulations=simulations,
        seed=seed,
        mode=mode,
        n_per_group=n_per_group,
        target_power=target_power,
        min_n=min_n,
        max_n=max_n,
        n_grid=n_grid,
        reference_group=reference_group,
        parameter_sources=ordered_sources,
        pilot_estimation=pilot_estimation,
        warnings=tuple(warnings),
        input_files=tuple(input_files),
    )


# ---------------------------------------------------------------------------
# Numerical primitives
# ---------------------------------------------------------------------------


def derive_rng_seed(seed: int, n_per_group: int) -> int:
    """Derive a deterministic per-n RNG seed from the base seed.

    Formula (stable for ``POWER_TOOL_VERSION``)::

        int.from_bytes(sha256(
            f"rtrans-power:{POWER_TOOL_VERSION}:{seed}:{n_per_group}".encode()
        ).digest()[:8], "big")
    """
    payload = f"{POWER_TOOL_NAME}:{POWER_TOOL_VERSION}:{seed}:{n_per_group}".encode("utf-8")
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


_AD_A0 = -0.5
_AD_A1 = 0.3333333
_AD_A2 = -0.2500068
_AD_A3 = 0.2000118
_AD_A4 = -0.1661269
_AD_A5 = 0.1421878
_AD_A6 = -0.1384794
_AD_A7 = 0.1250060
_AD_FACT = (1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0, 40320.0, 362880.0)
_ONE_SQRT_2PI = 0.3989422804014327


def _ad_step_f_accept(
    pois: int,
    mu: float,
    s: float,
    omega: float,
    c: float,
    c0: float,
    c1: float,
    c2: float,
    c3: float,
    *,
    kflag: int,
    u: float,
    e_value: float,
) -> bool:
    """Acceptance step F/Q/H of the Ahrens-Dieter (1982) algorithm."""
    fk = float(pois)
    difmuk = mu - fk
    if pois < 10:
        px = -mu
        py = (mu**pois) / _AD_FACT[pois]
    else:
        delta = (1.0 / 12.0) / fk
        delta = delta * (1.0 - 4.8 * delta * delta)
        v = difmuk / fk
        if abs(v) <= 0.25:
            poly = 0.0
            for coefficient in (
                _AD_A7,
                _AD_A6,
                _AD_A5,
                _AD_A4,
                _AD_A3,
                _AD_A2,
                _AD_A1,
                _AD_A0,
            ):
                poly = poly * v + coefficient
            px = fk * v * v * poly - delta
        else:
            px = fk * math.log(1.0 + v) - difmuk - delta
        py = _ONE_SQRT_2PI / math.sqrt(fk)
    x = (0.5 - difmuk) / s
    x *= x
    fx = -0.5 * x
    fy = omega * (((c3 * x + c2) * x + c1) * x + c0)
    if kflag > 0:
        base = py * math.exp(px) - fy * math.exp(fx)
        if base <= 0.0:
            return False
        lhs = c * abs(u)
        if lhs <= 0.0:
            return True
        return math.log(lhs) <= e_value + math.log(base)
    # Step Q (quotient acceptance): fy*(1-u) <= py*exp(px-fx)
    lhs_q = fy * (1.0 - u)
    if lhs_q <= 0.0:
        return True
    return math.log(lhs_q) <= math.log(py) + px - fx


def draw_poisson(rng: random.Random, lam: float) -> int:
    """Draw an exact Poisson(lam) variate using only standard-library RNG.

    Knuth's multiplication/inversion method is used for ``lam < 10``.  For
    ``lam >= 10`` the exact modified-normal rejection algorithm of Ahrens and
    Dieter (1982, ACM TOMS 8:163-179) is used: normal proposal with immediate
    acceptance/squeeze (steps N/I/S) followed by majorizing hat/quotient
    acceptance (steps P/Q/H).
    """
    if not math.isfinite(lam) or lam < 0.0:
        raise PowerAnalysisError(f"Poisson intensity must be finite and >= 0, got {lam!r}")
    if lam == 0.0:
        return 0
    if lam < 10.0:
        limit = math.exp(-lam)
        k = 0
        p = 1.0
        while p > limit:
            k += 1
            p *= rng.random()
        return k - 1

    mu = lam
    s = math.sqrt(mu)
    d = 6.0 * mu * mu
    big_l = math.floor(mu - 1.1484)
    omega = _ONE_SQRT_2PI / s
    b1 = (1.0 / 24.0) / mu
    b2 = 0.3 * b1 * b1
    c3 = (1.0 / 7.0) * b1 * b2
    c2 = b2 - 15.0 * c3
    c1 = b1 - 6.0 * b2 + 45.0 * c3
    c0 = 1.0 - b1 + 3.0 * b2 - 15.0 * c3
    c = 0.1069 / mu

    g = mu + s * rng.gauss(0.0, 1.0)
    if g >= 0.0:
        pois = int(math.floor(g))
        if pois >= big_l:
            return pois
        difmuk = mu - pois
        u = rng.random()
        if d * u >= difmuk * difmuk * difmuk:
            return pois
        if _ad_step_f_accept(
            pois,
            mu,
            s,
            omega,
            c,
            c0,
            c1,
            c2,
            c3,
            kflag=0,
            u=u,
            e_value=0.0,
        ):
            return pois

    while True:
        e_value = -math.log(1.0 - rng.random())
        u = 2.0 * rng.random() - 1.0
        t = 1.8 + (e_value if u >= 0.0 else -e_value)
        if t <= -0.6744:
            continue
        pois = int(math.floor(mu + s * t))
        if _ad_step_f_accept(
            pois,
            mu,
            s,
            omega,
            c,
            c0,
            c1,
            c2,
            c3,
            kflag=1,
            u=u,
            e_value=e_value,
        ):
            return pois


def _draw_gamma_frailty(rng: random.Random, dispersion: float) -> float:
    if dispersion == 0.0:
        return 1.0
    shape = 1.0 / dispersion
    value = rng.gammavariate(shape, dispersion)
    if not math.isfinite(value) or value < 0.0:
        raise PowerAnalysisError(f"non-finite gamma frailty drawn for dispersion={dispersion!r}")
    return value


def draw_nb2_count(rng: random.Random, mean: float, dispersion: float) -> int:
    """Draw one NB2 count: Poisson(mean * G), G ~ Gamma(1/phi, scale=phi).

    For ``dispersion == 0`` the count is Poisson(mean).
    """
    if not math.isfinite(mean) or mean < 0.0:
        raise PowerAnalysisError(f"NB2 mean must be finite and >= 0, got {mean!r}")
    if not math.isfinite(dispersion) or dispersion < 0.0:
        raise PowerAnalysisError(f"NB2 dispersion must be finite and >= 0, got {dispersion!r}")
    frailty = _draw_gamma_frailty(rng, dispersion)
    lam = mean * frailty
    if not math.isfinite(lam):
        raise PowerAnalysisError(
            f"non-finite Poisson intensity ({mean!r} * frailty {frailty!r}) during NB2 simulation"
        )
    return draw_poisson(rng, lam)


def _betacf(a: float, b: float, x: float) -> float:
    max_iter = 300
    eps = 3.0e-14
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x)
    )
    bt = math.exp(log_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _t_pvalue_core(t: float, df: float, alternative: str) -> float:
    if t == 0.0:
        return 1.0 if alternative == "two_sided" else 0.5
    t2 = t * t
    if math.isinf(t2):
        ib = 0.0
    else:
        x = df / (df + t2)
        ib = _regularized_incomplete_beta(df / 2.0, 0.5, x)
    if alternative == "two_sided":
        p = ib
    elif alternative == "greater":
        p = 0.5 * ib if t > 0.0 else 1.0 - 0.5 * ib
    else:  # less
        p = 1.0 - 0.5 * ib if t > 0.0 else 0.5 * ib
    if p < 0.0:
        return 0.0
    if p > 1.0:
        return 1.0
    return p


def t_pvalue(t: float, df: float, alternative: str = "two_sided") -> float:
    """Student t p-value for a statistic ``t`` with ``df`` degrees of freedom.

    ``alternative`` is ``two_sided`` (default), ``greater`` (P[T >= t]) or
    ``less`` (P[T <= t]).  Uses the regularized incomplete beta function.
    """
    if isinstance(df, bool) or not isinstance(df, (int, float)) or not math.isfinite(df) or df <= 0:
        raise PowerAnalysisError(f"df must be a finite number > 0, got {df!r}")
    if isinstance(t, bool) or not isinstance(t, (int, float)) or not math.isfinite(t):
        raise PowerAnalysisError(f"t statistic must be finite, got {t!r}")
    if alternative not in ALTERNATIVES:
        raise PowerAnalysisError(
            f"unsupported alternative {alternative!r}; expected one of {', '.join(ALTERNATIVES)}"
        )
    return _t_pvalue_core(float(t), float(df), alternative)


def _wilson_interval(successes: int, trials: int) -> tuple[float, float]:
    z = 1.959963984540054
    p = successes / trials
    denom = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * trials)) / trials) / denom
    lower = max(0.0, center - half)
    upper = min(1.0, center + half)
    if successes == 0:
        lower = 0.0
    if successes == trials:
        upper = 1.0
    return lower, upper


# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------


def _residual_df(design: str, n_groups: int, n_per_group: int) -> int:
    if design == "paired":
        return n_per_group - 1
    return n_groups * n_per_group - n_groups


def simulate_power(
    params: PowerParameters,
    n_per_group: int,
    *,
    simulations: int | None = None,
) -> dict[str, Any]:
    """Estimate power for one fixed per-group sample size by simulation."""
    n = _as_int(n_per_group, "n_per_group", minimum=2)
    sims = _as_int(
        simulations if simulations is not None else params.simulations,
        "simulations",
        minimum=MIN_SIMULATIONS,
    )
    groups = params.groups
    if params.design == "paired" and len(groups) != 2:
        raise PowerAnalysisError("paired design requires exactly two groups/conditions")
    mus = [params.group_means[g] for g in groups]
    cs = [params.contrast[g] for g in groups]
    phi = params.dispersion
    df = _residual_df(params.design, len(groups), n)
    if df <= 0:
        raise PowerAnalysisError(
            f"residual degrees of freedom must be > 0 for n_per_group={n} (design={params.design})"
        )
    seed = derive_rng_seed(params.seed, n)
    rng = random.Random(seed)
    rejections = 0
    degenerate = 0
    alpha = params.alpha
    alternative = params.alternative

    if params.design == "paired":
        mu_ref = params.group_means[groups[0]]
        mu_treat = params.group_means[groups[1]]
        for _ in range(sims):
            diffs: list[float] = []
            for _subject in range(n):
                frailty = _draw_gamma_frailty(rng, phi)
                lam_ref = mu_ref * frailty
                lam_treat = mu_treat * frailty
                if not (math.isfinite(lam_ref) and math.isfinite(lam_treat)):
                    raise PowerAnalysisError(
                        "non-finite Poisson intensity during paired simulation"
                    )
                x_ref = draw_poisson(rng, lam_ref)
                x_treat = draw_poisson(rng, lam_treat)
                diffs.append(math.log2(x_treat + 1.0) - math.log2(x_ref + 1.0))
            mean_d = sum(diffs) / n
            if max(diffs) == min(diffs):
                ss = 0.0
            else:
                ss = sum((d - mean_d) ** 2 for d in diffs)
            s2 = ss / df
            if s2 <= 0.0:
                degenerate += 1
                continue
            se = math.sqrt(s2 / n)
            if se <= 0.0:
                degenerate += 1
                continue
            t_stat = mean_d / se
            if not math.isfinite(t_stat):
                degenerate += 1
                continue
            if _t_pvalue_core(t_stat, float(df), alternative) <= alpha:
                rejections += 1
    else:
        sum_c2_over_n = sum(c * c for c in cs) / n
        for _ in range(sims):
            theta = 0.0
            ss_total = 0.0
            for g_idx, mu in enumerate(mus):
                ys: list[float] = []
                for _sample in range(n):
                    frailty = _draw_gamma_frailty(rng, phi)
                    lam = mu * frailty
                    if not math.isfinite(lam):
                        raise PowerAnalysisError("non-finite Poisson intensity during simulation")
                    x = draw_poisson(rng, lam)
                    ys.append(math.log2(x + 1.0))
                group_mean = sum(ys) / n
                if max(ys) == min(ys):
                    ss_g = 0.0
                else:
                    ss_g = sum((y - group_mean) ** 2 for y in ys)
                theta += cs[g_idx] * group_mean
                ss_total += ss_g
            s2 = ss_total / df
            if s2 <= 0.0:
                degenerate += 1
                continue
            se = math.sqrt(s2 * sum_c2_over_n)
            if se <= 0.0:
                degenerate += 1
                continue
            t_stat = theta / se
            if not math.isfinite(t_stat):
                degenerate += 1
                continue
            if _t_pvalue_core(t_stat, float(df), alternative) <= alpha:
                rejections += 1

    power = rejections / sims
    mc_se = math.sqrt(power * (1.0 - power) / sims)
    ci_low, ci_high = _wilson_interval(rejections, sims)
    return {
        "n_per_group": n,
        "simulations": sims,
        "alpha": alpha,
        "alternative": alternative,
        "residual_df": df,
        "rejections": rejections,
        "power": power,
        "monte_carlo_se": mc_se,
        "power_ci95_low": ci_low,
        "power_ci95_high": ci_high,
        "degenerate_simulations": degenerate,
        "rng_seed": seed,
        "test": (
            "paired_t_log2_count_plus1"
            if params.design == "paired"
            else "ols_contrast_t_log2_count_plus1"
        ),
    }


def run_power_analysis(params: PowerParameters) -> dict[str, Any]:
    """Run the resolved power calculation or sample-size search."""
    if params.mode == "power":
        assert params.n_per_group is not None
        ev = simulate_power(params, params.n_per_group)
        meets_target = None
        if params.target_power is not None:
            meets_target = ev["power"] >= params.target_power
        return {
            "analysis_mode": "power",
            "evaluations": [ev],
            "power_at_n": ev,
            "sample_size": None,
            "meets_target": meets_target,
        }

    if params.target_power is None:
        raise PowerAnalysisError("sample_size mode requires target_power")
    target = params.target_power
    cache: dict[int, dict[str, Any]] = {}
    trace: list[int] = []

    def evaluate(n: int) -> dict[str, Any]:
        if n not in cache:
            cache[n] = simulate_power(params, n)
            trace.append(n)
        return cache[n]

    if params.n_grid is not None:
        grid = list(params.n_grid)
        for candidate in grid:
            evaluate(candidate)
        minimal: int | None = None
        for candidate in grid:
            if cache[candidate]["power"] >= target:
                minimal = candidate
                break
        status = "target_met" if minimal is not None else "target_unreachable_within_bounds"
        bounds: dict[str, Any] = {"kind": "explicit_n_grid", "n_grid": grid}
    else:
        assert params.min_n is not None and params.max_n is not None
        min_n = params.min_n
        max_n = params.max_n
        max_eval = evaluate(max_n)
        if max_eval["power"] < target:
            minimal = None
            status = "target_unreachable_within_bounds"
        else:
            min_eval = evaluate(min_n)
            if min_eval["power"] >= target:
                minimal = min_n
                status = "target_met"
            else:
                lo = min_n
                hi = max_n
                while lo + 1 < hi:
                    mid = (lo + hi) // 2
                    mid_eval = evaluate(mid)
                    if mid_eval["power"] >= target:
                        hi = mid
                    else:
                        lo = mid
                minimal = hi
                status = "target_met"
        bounds = {
            "kind": "integer_bounds",
            "min_n": min_n,
            "max_n": max_n,
            "method": "integer_bisection",
        }

    evaluations = [cache[n] for n in sorted(cache)]
    sample_size = {
        "target_power": target,
        "status": status,
        "minimal_n_per_group": minimal,
        "bounds": bounds,
        "n_evaluations": len(evaluations),
        "evaluation_order": trace,
    }
    return {
        "analysis_mode": "sample_size",
        "evaluations": evaluations,
        "power_at_n": None,
        "sample_size": sample_size,
        "meets_target": None,
    }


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
        import yaml  # type: ignore[import-not-found]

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

    all_inputs: list[dict[str, Any]] = list(extra_inputs) + list(params.input_files)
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
            import yaml  # type: ignore[import-not-found]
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


__all__ = [
    "ALLOWED_PARAMETER_KEYS",
    "DESIGNS",
    "ALTERNATIVES",
    "MODES",
    "POWER_MANIFEST_FILENAME",
    "POWER_MANIFEST_SCHEMA_VERSION",
    "POWER_REPORT_FILENAME",
    "POWER_RESULTS_COLUMNS",
    "POWER_RESULTS_FILENAME",
    "POWER_TOOL_NAME",
    "POWER_TOOL_VERSION",
    "PilotData",
    "PowerAnalysisError",
    "PowerParameters",
    "build_assumptions",
    "build_limitations",
    "build_scope",
    "derive_rng_seed",
    "draw_nb2_count",
    "draw_poisson",
    "estimate_baseline_mean_from_pilot",
    "estimate_dispersion_from_pilot",
    "export_power_analysis",
    "load_config_file",
    "load_pilot_data",
    "main",
    "render_report",
    "resolve_parameters",
    "run_power_analysis",
    "simulate_power",
    "software_versions",
    "t_pvalue",
]
