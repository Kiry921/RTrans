"""Data containers and the explicit power-analysis error type."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any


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
