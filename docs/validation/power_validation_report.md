# Prospective power validation against independent reference (issue #58)

- Status: **experimental validation** (issue #58); `rtrans-power` remains an
  opt-in standalone calculator, not a production-validated design tool.
- Generated (UTC): 2026-12-29T23:42:23Z
- Software: Python 3.12.10; rtrans-power 1.0.0; scenarios: tests/fixtures/validation/power/scenarios.json file

## Method

- rtrans-power: deterministic gamma-Poisson NB2 simulation (`rtrans_power`
  column), pooled OLS contrast t-test on `log2(count + 1)` (or paired
  t-test on within-subject differences) with `p <= alpha`.
- Independent analytic reference: large-count delta-method normal
  approximation on the log2 scale, `Var(log2 X) ~ (1/mu + phi)/(ln 2)^2`
  (paired design approximates `cov(log2 X) ~ phi/(ln 2)^2`).
- Discrepancies are `rtrans_power - analytic_delta_power`. Acceptance
  tolerance is `max(0.04, 3 * MC SE)`; low-count scenarios
  (`baseline_mean < 30`) are recorded but flagged as outside the analytic
  approximation's reliable range (`within_acceptance = NA`).

## Results

| scenario | design | disp | log2fc | n | rtrans | MC SE | analytic | discrepancy | tol | within | applicable |
|---|---|---|---|---|---|---|---|---|---|---|---|
| two_group_lowdisp_smallfc_n8 | two_group | 0.020000 | 0.500000 | 8 | 0.963750 | 0.002955 | 0.983957 | -0.020207 | 0.040000 | true | true |
| two_group_moddisp_largefc_n8 | two_group | 0.100000 | 1.000000 | 8 | 0.956750 | 0.003216 | 0.983331 | -0.026581 | 0.040000 | true | true |
| two_group_highdisp_modfc_n16 | two_group | 0.300000 | 1.000000 | 16 | 0.885750 | 0.005030 | 0.944897 | -0.059147 | 0.040000 | false | true |
| two_group_lowcount_pseudocount_n12 | two_group | 0.100000 | 0.800000 | 12 | 0.837750 | 0.005829 | 0.894899 | -0.057149 | 0.040000 | NA | false |
| two_group_large_n_subtlefc_n30 | two_group | 0.050000 | 0.350000 | 30 | 0.964250 | 0.002936 | 0.971985 | -0.007735 | 0.040000 | true | true |
| paired_moddisp_lfc0.6_n6 | paired | 0.100000 | 0.600000 | 6 | 0.999250 | 0.000433 | 1.000000 | -0.000750 | 0.040000 | true | true |
| paired_highdisp_lfc0.8_n10 | paired | 0.200000 | 0.800000 | 10 | 0.999750 | 0.000250 | 1.000000 | -0.000250 | 0.040000 | true | true |
| multi_group_contrast_disp0.08_n8 | multi_group | 0.080000 | NA | 8 | 0.999500 | 0.000353 | 0.999910 | -0.000410 | 0.040000 | true | true |

## Summary and recorded discrepancies

- Scenarios evaluated: 8.
- Applicable analytic comparisons: 7; within tolerance: 6;
  outside tolerance: 1.
- Maximum absolute discrepancy among applicable comparisons: 0.059147.
- Non-applicable low-count scenarios (expected approximation gap, recorded not hidden): two_group_lowcount_pseudocount_n12.

## Limits

- The analytic reference ignores the `+1` pseudocount, Jensen bias and
  finite-sample t/F distribution; it is a normal approximation on the
  log2 scale, not an edgeR/DESeq2 count-GLM model.
- Independent R Monte-Carlo and edgeR count-GLM cross-checks are run
  separately on `eimb2` (`benchmarks/power_reference_benchmark.R`) and
  stored as `docs/validation/power_server_reference.*`; see
  `docs/power_validation.md` for the combined interpretation.
- rtrans-power remains per-test (no FDR, common dispersion, balanced
  groups, equal library sizes) and is not claimed to replace count-aware
  GLM power tools.
