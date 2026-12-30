"""Power-analysis constants, supported values and report metadata."""

from __future__ import annotations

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
