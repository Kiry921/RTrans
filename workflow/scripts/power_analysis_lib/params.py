"""Parameter validation, pilot loading and parameter resolution."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Mapping

from rtrans_core.hashing import sha256_file

from .constants import (
    ALLOWED_PARAMETER_KEYS,
    ALTERNATIVES,
    DEFAULT_ALPHA,
    DEFAULT_ALTERNATIVE,
    DEFAULT_MAX_N,
    DEFAULT_MIN_N,
    DEFAULT_SEED,
    DEFAULT_SIMULATIONS,
    DESIGNS,
    MIN_SIMULATIONS,
    MODES,
)
from .models import PilotData, PowerAnalysisError, PowerParameters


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
