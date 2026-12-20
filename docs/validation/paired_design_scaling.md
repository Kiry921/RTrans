# Paired fixed-subject-effect design scaling benchmark (issue #41)

- Generated (UTC): 2026-12-20T18:28:50Z
- R: R version 4.5.3 (2026-03-11)
- limma: 3.68.5
- Synthetic expression genes per scenario: 120
- Design: `~ Subject + Condition` (two conditions) or `~ Subject + Condition` with 3 condition levels; each subject contributes one sample per condition.
- Documented practical warning threshold: >= 64 subjects / >= 65 coefficients (or >= 16384 matrix cells); emits `design_large_paired_fixed_effects` in QC and a log warning in modern_de (not a hard failure).

## Design growth and runtime

| scenario | subjects | conditions | samples | columns | residual df | matrix KB | QR sec | lm.fit sec (genes x samples) | peak RSS MB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| paired_2cond | 8 | 2 | 16 | 9 | 7 | 1.1 | 0.0000 | 0.0000 | 93.1 |
| paired_2cond | 16 | 2 | 32 | 17 | 15 | 4.2 | 0.0000 | 0.0010 | 93.2 |
| paired_2cond | 32 | 2 | 64 | 33 | 31 | 16.5 | 0.0000 | 0.0010 | 93.1 |
| paired_2cond | 64 | 2 | 128 | 65 | 63 | 65.0 | 0.0010 | 0.0020 | 93.2 |
| paired_2cond | 128 | 2 | 256 | 129 | 127 | 258.0 | 0.0010 | 0.0030 | 94.5 |
| paired_2cond | 256 | 2 | 512 | 257 | 255 | 1028.0 | 0.0050 | 0.0130 | 101.7 |
| repeated_3cond | 8 | 3 | 24 | 10 | 14 | 1.9 | 0.0010 | 0.0010 | 93.2 |
| repeated_3cond | 16 | 3 | 48 | 18 | 30 | 6.8 | 0.0000 | 0.0010 | 93.1 |
| repeated_3cond | 32 | 3 | 96 | 34 | 62 | 25.5 | 0.0010 | 0.0010 | 93.1 |
| repeated_3cond | 64 | 3 | 192 | 66 | 126 | 99.0 | 0.0010 | 0.0010 | 93.1 |
| repeated_3cond | 128 | 3 | 384 | 130 | 254 | 390.0 | 0.0010 | 0.0050 | 96.5 |

All scenarios are full rank and the Condition contrast is estimable; subject fixed effects cancel from the within-subject contrast vector. Design columns and matrix bytes grow linearly as `1 + (subjects - 1) + (conditions - 1)`. Elapsed QR/lm.fit time and peak RSS increase with design size but remain small for 120 synthetic genes up to 256 subjects; the >=64-subject threshold is a practical guardrail for parameterization growth, interpretability and reviewing random/correlated-block alternatives rather than a hard performance cliff.

## limma::duplicateCorrelation assessment

| subjects | samples | genes | consensus.correlation | duplicateCorrelation sec | lmFit+eBayes sec |
|---:|---:|---:|---:|---:|---:|
| 8 | 16 | 300 | 0.7940 | 0.1420 | 0.0060 |
| 16 | 32 | 300 | 0.6536 | 0.1470 | 0.0020 |
| 32 | 64 | 300 | 0.8079 | 0.1980 | 0.0020 |
| 64 | 128 | 300 | 0.7893 | 0.8710 | 0.0030 |

The correlated-block workflow is feasible in the limma path (single exchangeable within-subject correlation estimated across genes), but it assumes random subject effects and population-level inference, differs from per-subject fixed-effect blocking, and can be unstable with few subjects/unbalanced blocks. It is therefore documented as an assessed alternative and not enabled as a supported option in this issue; fixed subject effects remain the default.

## Inference scope and limitations

- Fixed subject effects control arbitrary subject-level baselines without assuming exchangeability; contrasts must be within-subject and target condition/time predictors.
- Fixed-effect estimates are conditional on the observed subjects; they are not population-level random-effects estimates.
- Practical guidance: <= 63 subjects is the default recommendation; at >= 64 subjects (>= 65 coefficients) QC emits `design_large_paired_fixed_effects` and users should review the correlated-block/random-effects assessment before scaling to large cohorts.

