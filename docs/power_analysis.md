# Prospective power and sample-size analysis (issue #44)

`rtrans-power` is an **opt-in, standalone** prospective power and sample-size
calculator for RNA-Seq experimental designs. It does not modify the default
Snakemake DAG, config schema, manifests or completed-experiment analysis
outputs: it is a separate CLI (`bin/rtrans-power.py`, implementation
`workflow/scripts/power_analysis.py`) backed by deterministic simulation.

- Uses only the Python standard library (`math`, `random`, `statistics`,
  `json`, `csv`, `argparse`, `hashlib`, ...); PyYAML is optional and needed
  only to read YAML configuration files.
- Requires explicit dispersion (or BCV, or validated pilot data) and an
  explicit effect size. Missing dispersion, effect size, baseline mean (when
  required) or pilot reference group produce an error; nothing is silently
  guessed or imputed.
- Writes a deterministic report and table plus a JSON manifest with resolved
  parameters, parameter sources, assumptions, limitations, input SHA-256
  hashes and software versions.

## Supported designs and scope

All designs assume **balanced** sampling and a single common NB2 dispersion
`phi` for one representative gene/contrast. `n_per_group` means samples per
group for `two_group` / `multi_group`, and number of paired subjects (each
contributing both reference and treatment measurements) for `paired`.

| Design | Effect size specification | Simulated counts | Statistical test (on `y = log2(count + 1)`) | Residual df |
| --- | --- | --- | --- | --- |
| `two_group` | `baseline_mean` + `log2fc` (treatment mean = baseline × 2^log2fc), or `group_means` `[reference, treatment]` / mapping with `groups` | Independent gamma-Poisson per sample | One-way OLS contrast `treatment - reference` with pooled residual variance: `theta_hat = mean_treat(y) - mean_ref(y)`, `t = theta_hat / sqrt(s2 * (c_ref^2 + c_treat^2)/n)` | `2*n - 2` |
| `paired` | Same effect specifications as `two_group` (reference/treatment conditions) | Each paired subject shares one gamma frailty `G_s` between its two conditions | Paired Student t-test on differences `d_s = y_treat,s - y_ref,s`: `t = mean(d) / (sd(d)/sqrt(n))` | `n - 1` |
| `multi_group` | Explicit `groups` (>=2), `group_means`, and `contrast` coefficients summing to zero | Independent gamma-Poisson per sample with group-specific means | One-way OLS on `y` with pooled residual variance and user contrast `c`: `theta_hat = sum_g c_g * mean_g(y)`, `t = theta_hat / sqrt(s2 * sum_g(c_g^2)/n)` | `G*n - G` |

`two_group` is internally the same OLS contrast test as `multi_group` with
contrast `reference = -1`, `treatment = +1` (verified by tests). For
`paired`, the same numeric contrast (`treatment - reference`) describes the
expected direction of the paired difference.

### Supported modes

- `power`: fixed balanced `n_per_group` (plus optional reference
  `target_power`, which is compared and reported as `meets_target`).
- `sample_size`: target power search using either:
  - an explicit `n_grid` (all candidates are evaluated and the smallest grid
    value whose simulated power is >= `target_power` is reported), or
  - integer bisection within `[min_n, max_n]` (defaults `2` and `100`).
    Power is assumed monotone in `n`; all evaluated candidates are reported.
  - If the target is not reached, the result status is
    `target_unreachable_within_bounds` and `minimal_n_per_group` is `null`
    (CLI exit code remains 0 because the analysis completed and the outcome is
    explicit; input/validation errors exit 1).

## Simulation model and assumptions

Counts are generated from a gamma-Poisson (NB2) model:

- If `phi > 0`: `G ~ Gamma(shape = 1/phi, scale = phi)` (mean 1, variance
  `phi`), then `X | G ~ Poisson(mu * G)`.
- If `phi = 0`: `X ~ Poisson(mu)`.
- Marginals: `E[X] = mu`, `Var[X] = mu + phi * mu^2`.
- `bcv = sqrt(phi)`; `dispersion` and `bcv` are mutually exclusive input
  forms. `phi` is the NB2 dispersion (same `Var = mu + phi*mu^2` convention as
  DESeq2 dispersion / edgeR NB dispersion).
- Poisson variates use exact standard-library samplers: Knuth inversion for
  intensity `< 10`, and the exact modified-normal rejection algorithm of
  Ahrens & Dieter (1982, ACM TOMS 8:163-179) for intensity `>= 10`.
- Gamma frailty draws use `random.Random.gammavariate`. No approximation or
  clipping is applied; extremely large dispersion yields heavy-tailed
  frailty draws and high Monte Carlo variability (increase `simulations`).

### Paired design model

For subject `s` in a paired simulation one shared frailty `G_s` multiplies
both condition means, then counts are drawn independently given `G_s`:

`X_ref,s | G_s ~ Poisson(mu_ref * G_s)`,
`X_treat,s | G_s ~ Poisson(mu_treat * G_s)`.

This induces within-subject correlation

`corr = phi * mu_ref * mu_treat / sqrt((mu_ref + phi*mu_ref^2) * (mu_treat + phi*mu_treat^2))`.

The correlation is therefore tied to dispersion and means and is **not** an
independent parameter. Pairing removes the shared frailty from log-scale
differences, so paired power can be much higher than unpaired power at high
counts; pilot paired covariance is not separately estimated.

### Test scale, alpha and alternatives

- Tests operate on `y = log2(count + 1)` with a pseudocount of 1 count.
  The tested contrast is on the expected `y` scale and need not equal
  `log2(treatment/reference)` exactly at low counts (pseudocount and Jensen's
  inequality affect the observed log scale; simulation captures this).
- Equal library sizes are assumed; no per-sample library-size/CPM
  normalization or composition simulation is performed. Baseline/group means
  are expected counts at the chosen effective library size.
- `alpha` is the per-test threshold (`0 < alpha < 1`, default `0.05`);
  no multiple-testing/FDR correction across genes or contrasts is applied.
- `alternative`: `two_sided` (default), `greater` (positive contrast or
  treatment-minus-reference difference) or `less`. Rejection is `p <= alpha`.
  Student t p-values are computed via the regularized incomplete beta
  function; `t_pvalue` is tested against reference critical values.
- Monte Carlo power is `rejections / simulations`. Replicates with zero
  residual variance (undefined t statistic, e.g. all-zero counts) or a
  non-finite statistic are counted as non-rejections and reported in
  `degenerate_simulations`. The report/manifest also include the Monte Carlo
  standard error `sqrt(p*(1-p)/simulations)` and a 95% Wilson score interval.

### Reproducibility and seed derivation

Simulation is deterministic for the resolved parameter set, tool version,
base `seed` and `n_per_group`. Each candidate `n_per_group` gets:

```text
rng_seed = int.from_bytes(
    sha256(f"rtrans-power:{POWER_TOOL_VERSION}:{seed}:{n_per_group}").digest()[:8],
    "big",
)
rng = random.Random(rng_seed)
```

The same `n_per_group` yields the same stream in `power` and `sample_size`
modes (so a grid/bisection evaluation matches a direct power run at that `n`).
The manifest records the tool version, Python implementation/version,
platform and RNG/seed rule. Python's `random.Random` (Mersenne Twister) and
`gammavariate` determinism is tied to the recorded runtime version; exact
numeric results are expected to reproduce with the same tool and Python
versions.

## Inputs and configuration

Inputs can be given as CLI flags, a JSON or YAML configuration file
(`--config PATH`), or both; CLI flags override config keys. Unknown keys are
errors. Configuration paths for pilot files are resolved relative to the
config file directory (CLI pilot paths relative to the current directory).
Defaults for `alpha`, `alternative`, `simulations`, `seed`, `min_n`, `max_n`
are recorded in `manifest.parameters.sources` as `"default"`; dispersion,
effect size and baseline mean never have silent defaults.

| Key / CLI flag | Type | Default | Meaning |
| --- | --- | --- | --- |
| `design` / `--design` | `two_group`, `paired`, `multi_group` | required | Design family |
| `dispersion` / `--dispersion` | number >= 0 | required unless `bcv`/pilot | NB2 dispersion `phi` |
| `bcv` / `--bcv` | number >= 0 | mutually exclusive with `dispersion` | `sqrt(phi)` |
| `baseline_mean` / `--baseline-mean` | number > 0 | required with `log2fc` unless from pilot | Reference-group mean count |
| `log2fc` / `--log2fc` | number | required unless `group_means` | log2 fold change treatment vs reference (`two_group`/`paired`) |
| `groups` / `--groups` | list of names | derived `[reference, treatment]` for `log2fc`; required for `multi_group`; required with mapping `group_means` | Group order/names; first two are reference, treatment for `two_group`/`paired` |
| `group_means` / `--group-means` | list aligned with `groups` or mapping | required unless `log2fc` | Mean counts per group (>0); for `two_group`/`paired` list order is `[reference, treatment]` |
| `contrast` / `--contrast` | list aligned with `groups` or mapping | required for `multi_group`; forbidden for others | Contrast coefficients; must sum to zero (within 1e-9) and not all zero |
| `alpha` / `--alpha` | `0 < alpha < 1` | `0.05` | Per-test significance threshold |
| `alternative` / `--alternative` | `two_sided`, `greater`, `less` | `two_sided` | Alternative hypothesis |
| `simulations` / `--simulations` | integer >= 10 | `1000` | Simulated datasets per candidate `n` |
| `seed` / `--seed` | integer >= 0 | `1` | Base seed (per-n derivation above) |
| `mode` / `--mode` | `power`, `sample_size` | inferred when unambiguous | Analysis mode |
| `n_per_group` / `--n-per-group` | integer >= 2 | required in `power`; forbidden in `sample_size` | Balanced samples per group or pairs |
| `target_power` / `--target-power` | `0 < target < 1` | required in `sample_size`; optional reference in `power` | Target power |
| `min_n` / `--min-n`, `max_n` / `--max-n` | integers >= 2 | `2`, `100` | Bisection bounds in `sample_size` (not with `n_grid`) |
| `n_grid` / `--n-grid` | list of unique integers >= 2 | — | Explicit sample-size candidates (alternative to min/max) |
| `pilot_counts` / `--pilot-counts` | path | — | Pilot counts table (genes × samples), requires pilot samples |
| `pilot_samples` / `--pilot-samples` | path | — | Pilot sample sheet with `sample` and `group` columns |
| `reference_group` / `--reference-group` | group name | required for pilot baseline estimation | Pilot reference group whose count mean estimates `baseline_mean` |

Mode inference: only `n_per_group` -> `power`; only `target_power` ->
`sample_size`; both or neither without explicit `mode` is an error.

CLI list/mapping specs accept JSON (for example `--group-means '[50, 100]'`,
`--contrast '{"control": -1, "treated": 1}'`) or comma-separated pairs
(`--group-means control=50,treated=100`,
`--contrast control=-1,treated=1`). Prefer `name=value` pairs for negative
coefficients (otherwise use `--contrast='[-1, 1]'` so argparse does not treat
a leading `-1,...` token as an option). `--groups` takes comma-separated names
or a JSON list.

### Pilot data format and estimation

Pilot counts are a TSV (or CSV when the file suffix is `.csv`) with a gene
identifier in the first column and one column per sample. The pilot sample
sheet requires `sample` and `group` columns (extra columns such as `subject`
or `batch` are ignored); sample IDs must be unique and match the counts
columns exactly. Counts must be non-negative integers (decimals, negatives,
`NA`, blank lines, duplicates and mismatched sample sets are explicit errors).
Rows/columns are trimmed only of surrounding whitespace.

Pilot estimation is explicit and only fills a parameter that was not supplied
explicitly:

- **Dispersion** (when `dispersion`/`bcv` absent): weighted method of moments
  over all genes `i` and groups `g` with at least 2 replicate samples
  (`n_g >= 2`, `df_g = n_g - 1`):

  ```text
  m_ig  = mean_j x_ijg
  SS_ig = sum_j (x_ijg - m_ig)^2
  phi_raw = sum_{i,g}(SS_ig - df_g * m_ig) / sum_{i,g}(df_g * m_ig^2)
  phi = max(0, phi_raw)
  ```

  Groups with one sample contribute no within-group variance information and
  are excluded. If there are no replicated groups, the denominator is zero
  (e.g. all-zero counts), or the estimate is non-finite, the tool raises an
  error rather than assuming Poisson. A negative `phi_raw` is explicitly set
  to the Poisson boundary `0` with `floored_at_zero: true` in
  `pilot_estimation` and a warning in report/manifest.
- **Baseline mean** (when `baseline_mean` absent with `log2fc`): arithmetic
  mean of all counts in the explicit `reference_group` across all genes and
  reference samples:

  ```text
  baseline_mean = sum_{genes i, reference samples j} x_ij / (n_genes * n_ref_samples)
  ```

  A missing/unknown `reference_group` or a zero reference mean is an error.
- **Effect size is never estimated from pilot data.** `log2fc` or
  `group_means` must be supplied explicitly; this avoids silently using a
  noisy pilot fold change as the design alternative.
- If pilot files are supplied but all needed parameters were explicit, they
  are still validated and hashed, and the manifest records that they were not
  used.

## CLI examples

Power at fixed `n` (two-group):

```bash
python bin/rtrans-power.py \
  --design two_group --baseline-mean 50 --dispersion 0.1 --log2fc 0.9 \
  --n-per-group 10 --simulations 2000 --seed 1 \
  --out-dir power_out
```

Paired design:

```bash
python bin/rtrans-power.py \
  --design paired --baseline-mean 200 --bcv 0.25 --log2fc 0.5 \
  --n-per-group 8 --simulations 1000 --seed 2 --json
```

Multi-group sample-size search with an explicit contrast and grid:

```bash
python bin/rtrans-power.py \
  --design multi_group --groups control,mid,treated \
  --group-means control=50,mid=75,treated=150 \
  --contrast control=-1,mid=0,treated=1 \
  --dispersion 0.05 --target-power 0.8 --n-grid 4,6,8,10,12,16 \
  --simulations 1000 --seed 7 --out-dir power_out --json
```

Bisection bounds instead of `n_grid`:

```bash
python bin/rtrans-power.py \
  --design two_group --baseline-mean 50 --dispersion 0.1 --log2fc 0.8 \
  --target-power 0.8 --min-n 3 --max-n 60 --simulations 1000 --seed 3 \
  --out-dir power_out
```

Pilot-data configuration (`examples/power_analysis/example_config.yaml` is a
self-contained summary example; a pilot example config is below):

```yaml
design: two_group
log2fc: 1.0
pilot_counts: pilot_counts.tsv      # relative to this YAML file
pilot_samples: pilot_samples.tsv    # sample + group columns
reference_group: control
n_per_group: 6
simulations: 2000
seed: 5
```

```json
{
  "design": "two_group",
  "baseline_mean": 50,
  "dispersion": 0.1,
  "log2fc": 0.8,
  "n_per_group": 8,
  "simulations": 1000,
  "seed": 5
}
```

Run from a config file (CLI overrides config values):

```bash
python bin/rtrans-power.py --config examples/power_analysis/example_config.yaml \
  --out-dir power_out --json
```

Exit codes: `0` analysis completed (including an explicit
`target_unreachable_within_bounds` result), `1` validation/input/output error
(message on stderr, no output files written for validation failures), `2`
argparse usage error.

## Outputs

With `--out-dir DIR` the tool writes:

- `power_report.md` — deterministic Markdown report: summary, results table,
  resolved parameters and sources, statistical method, supported scope,
  assumptions, limitations, pilot estimation details (if any), inputs with
  sizes/SHA-256, software versions and warnings. It contains no timestamps so
  identical inputs produce identical report bytes.
- `power_results.tsv` — deterministic evaluation table with columns:
  `analysis_mode`, `design`, `n_per_group`, `simulations`, `alpha`,
  `alternative`, `residual_df`, `rejections`, `power`, `monte_carlo_se`,
  `power_ci95_low`, `power_ci95_high`, `degenerate_simulations`, `rng_seed`,
  `target_power`, `meets_target`.
- `power_manifest.json` — machine-readable manifest
  (`schema_version: 1`, `kind: "rtrans_power_manifest"`) with resolved
  parameters and per-parameter sources, scope, design/test details,
  assumptions/limitations, pilot estimation formulas/details, seed derivation,
  full results/evaluations, warnings, input file paths/sizes/SHA-256,
  output file sizes/SHA-256, software versions (tool, Python, platform,
  optional PyYAML, RNG) and a UTC `created_at` timestamp.

`--json` prints a machine-readable summary (same resolved parameters, sources,
assumptions, results, software and output paths) to stdout and nothing else.
Output writes use temporary files plus atomic replace.

## Tests and numerical references

`tests/test_power_analysis.py` (pure Python, no R/NumPy/SciPy dependency)
checks:

- Student t p-values against published critical values for two-sided,
  greater and less alternatives (`df` 1, 10, 30; `t=0`).
- Exact Poisson sampler moments against analytic mean/variance for
  intensities below and above the `10` threshold (`0.5` to `500`), and NB2
  gamma-Poisson generator moments against `mu` and `mu + phi*mu^2`.
- Exact pilot method-of-moments dispersion/baseline reference calculation
  (`260/5800`), negative-estimate floor/warning, replicated-group requirement,
  zero denominator, malformed table errors, CSV input and unused/partial pilot
  provenance.
- Determinism (same seed/params => identical results and derived `rng_seed`),
  seed-to-seed stability, power monotonicity in `n` and effect size, decrease
  with dispersion, type-I calibration near `alpha` at zero effect, paired vs
  unpaired gain, alternative direction ordering, contrast scaling/order
  invariance, `two_group` vs `multi_group` equivalence, and explicit
  degenerate-simulation reporting.
- Independent large-count delta-method normal-approximation power reference
  compared to simulated power within a stated tolerance, plus pinned
  deterministic fixtures for all three designs.
- Sample-size grid/bisection/unreachable statuses and equality of search
  evaluations with direct `simulate_power` at the same `n`.
- Report/TSV/manifest output contract, hashes, software versions, input
  provenance, deterministic bytes, CLI JSON/out-dir/config overrides, YAML
  relative pilot paths, exit codes and explicit error messages.

## Limitations

- Single representative gene/contrast: power is per-test, not
  transcriptome-wide, not FDR-adjusted, and does not model gene-gene
  correlation or mean-dispersion trends.
- Common dispersion constant across groups/conditions; no gene-specific
  dispersion, covariates, batch effects, normalization factors, unequal group
  sizes or multiple contrasts at once.
- Equal library sizes and `log2(count + 1)` pseudocount assumptions; results
  for very low counts depend on the pseudocount and may include reported
  degenerate zero-variance replicates.
- `two_group` uses a pooled-variance Student contrast on `log2(count + 1)`
  (equal to `multi_group` with two groups), not Welch; unequal residual
  variance between groups on the test scale is not separately modeled.
- Paired correlation is induced by the shared gamma frailty and cannot be set
  independently; pilot paired covariance is not separately estimated.
- Simulation estimates carry Monte Carlo error (reported as MC SE and 95%
  Wilson CI). Bisection/grid selection assumes true power increases with `n`;
  noise can shift the selected `n` near the target. Increase `simulations` or
  use an explicit `n_grid` for stability.
- Extremely large dispersion causes heavy-tailed frailty draws; no silent
  approximation/clipping is applied. R/Python version differences may affect
  exact pseudo-random sequences; the manifest records runtime versions and
  the seed derivation rule.

## Validation status (issue #58)

**Experimental validation, pending review.** Independent reference checks on
realistic dispersion/effect/sample-size scenarios are documented in
[power_validation.md](power_validation.md): an offline analytic delta-method
reference, an independent R Monte-Carlo reference, and an edgeR count-GLM
reference run on `eimb2` are compared with recorded discrepancies. This
validates implementation behaviour on those scenarios; it does not change the
opt-in standalone scope or the limitations above.
