# Fixed subject effects vs random/correlated-block alternatives (issue #41)

## Decision

RTrans keeps **fixed subject effects** (categorical subject blocking dummies) as
the supported primary paired/repeated-measures design in `qc`, `modern_de` and
`time_course`; `paired.subject_effect` validation still rejects anything other
than `fixed`, and no default/primary model is silently changed.

Issue #80 adds a narrow **opt-in sensitivity path only** in
`robustness.correlated_subject_sensitivity` (default `false`): for paired models
(`paired_info$paired_model`) `step_robustness.R` fits
`limma::duplicateCorrelation` + `lmFit(block = subject, correlation = consensus)`
on the reduced (non-subject-dummy) design alongside the existing fixed-subject
limma baseline and records consensus correlation, side-by-side effects, sign
agreement and estimand differences. This is an explicitly labelled sensitivity
diagnostic, not a replacement for the fixed-effect primary analysis; see
"Opt-in correlated-block sensitivity path" below.

## Opt-in correlated-block sensitivity path (issue #80)

- **Configuration:** `robustness.correlated_subject_sensitivity: true` (default
  `false`), optional `robustness.paired_correlated_min_subjects` (default 3).
- **Estimand difference:** fixed subject effects estimate within-subject
  contrasts conditional on the observed subjects; the correlated-block model
  treats subjects as exchangeable random blocks (one consensus correlation
  across genes) and targets population-level inference. Results are reported
  side-by-side with sign agreement and are never used to replace the fixed
  primary model silently.
- **Guards / explicit statuses:** not-paired (`not_applicable_unpaired`),
  missing subject metadata (`guarded_missing_subject`), single subject
  (`guarded_single_subject`), too few subjects
  (`guarded_insufficient_subjects`), duplicate subject x condition cells
  (`guarded_duplicate_subject_condition`), no within-subject contrast
  (`guarded_no_within_subject_contrast`), singular reduced design
  (`guarded_singular_reduced_design`), incorrect contrast
  (`guarded_invalid_reduced_contrast`), insufficient residual df, and
  `duplicateCorrelation`/fit errors. Guards produce explicit statuses/warnings
  and NA columns, never invent numbers. Single-observation subjects and
  near +/-1 consensus correlations are recorded explicitly.
- **Outputs:** manifest `sensitivity_paths[[model]]$paired_correlated_sensitivity`
  and `robustness_summary.tsv` columns (`paired_correlated_status`,
  `paired_n_subjects`, `paired_n_incomplete_subjects`,
  `paired_consensus_correlation`, `paired_correlated_n_significant`,
  `paired_correlated_sign_agreement`), and per-gene columns
  `paired_correlated_logFC`, `paired_correlated_padj`,
  `paired_correlated_significant`, `paired_correlated_sign_agree`.
- **Validation:** `tests/test_advanced_steps.R` (`test_robustness_sensitivity_paths`)
  runs a 3-subject x 2-condition paired synthetic fixture on the server
  environment (limma 3.68.5 / edgeR 4.10.7) and checks the fitted correlated
  path and the missing-subject guard; CI r-tests without edgeR still exercise
  the limma duplicateCorrelation path and guarded skips.

## Scaling measurements

Reproduce with:

```bash
Rscript benchmarks/paired_design_scaling.R \
  --root . --out-dir /tmp/rtrans_issue41_validation --genes 120
```

The benchmark (R 4.5.3, limma 3.68.5, 120 synthetic genes per scenario) measured
`~ Subject + Condition` designs for 8–256 paired subjects (2 conditions) and
8–128 subjects (3 repeated conditions). Full results are in
`paired_design_scaling.tsv` / `paired_design_scaling.json` / `paired_design_scaling.md`.

- Design columns grow linearly: `1 + (subjects - 1) + (conditions - 1)`
  (e.g. 64 subjects × 2 conditions = 128 samples × 65 columns, ~65 KB; 256
  subjects × 2 conditions = 512 × 257, ~1 MB). All scenarios were full rank and
  the within-subject Condition contrast was estimable with subject coefficients
  cancelling exactly.
- Elapsed QR/lm.fit time and peak RSS grow with design size; for 120 genes and
  up to 256 subjects they stay small (well under a second, RSS ~94–102 MB), so
  the threshold is a **practical guardrail for parameterization growth,
  interpretability and review of alternatives**, not a hard performance cliff.
- Practical warning threshold: **>= 64 subjects or >= 65 coefficients** (or
  >= 16384 design-matrix cells). QC emits the warning
  `design_large_paired_fixed_effects`; `modern_de` logs the same warning and
  records `paired.large_fixed_effect_design`, design dimensions and the warning
  text in its design manifest. The model remains valid and is not blocked.
- Regression coverage: `tests/test_design_spec.R` checks threshold boundaries
  (63 vs 64 subjects); `tests/test_paired_designs.R` runs QC and `modern_de` on
  a 64-subject × 2-condition (128-sample) fixture and verifies full rank,
  contrast estimability, manifest fields and the QC warning.

## limma::duplicateCorrelation assessment

`benchmarks/paired_design_scaling.R --limma-assessment` (included in the full
benchmark) ran `limma::duplicateCorrelation` + `lmFit(block = Subject,
correlation = consensus)` on synthetic paired log-expression data (300 genes,
subject random effect SD 0.8, residual SD 0.4):

| subjects | samples | consensus correlation | duplicateCorrelation (s) | lmFit+eBayes (s) |
|---:|---:|---:|---:|---:|
| 8 | 16 | 0.794 | 0.142 | 0.006 |
| 16 | 32 | 0.654 | 0.147 | 0.002 |
| 32 | 64 | 0.808 | 0.198 | 0.002 |
| 64 | 128 | 0.789 | 0.871 | 0.003 |

It is technically feasible on the limma path and estimates a positive
within-subject correlation close to the simulated value. However:

- `duplicateCorrelation` assumes exchangeable random subject effects (one
  consensus correlation estimated across genes) and targets **population-level**
  inference; fixed subject dummies target **conditional within-subject** effects
  for the observed subjects and make no exchangeability assumption.
- The estimate and its stability depend on the number of subjects/blocks and on
  balanced pairs; unbalanced/missing pairs, duplicate subj×condition cells or
  subject×condition confounding require explicit guards. Small subject counts
  give high uncertainty in the consensus correlation.
- The correlated-block workflow applies only to the limma modelling path
  (`limma-voom` / `limma-trend`). The DESeq2 NB GLM path and the base-R OLS
  time-course path do not support random subject effects without a mixed-model
  engine, which is not part of the default environment; adding one would expand
  the dependency contract.
- Contrast estimability, missing-pair diagnostics and manifest/report semantics
  would need a separate opt-in mode (recording `subject_effect = "random"`,
  consensus correlation, block structure, and sensitivity to its estimate) and
  validation against the fixed-effect results before becoming supported.

Therefore this issue publishes the assessment/decision note and keeps fixed
effects as the only supported primary option; `paired.subject_effect`
validation still rejects anything other than `fixed` explicitly. The opt-in
`robustness.correlated_subject_sensitivity` sensitivity path from issue #80
uses `limma::duplicateCorrelation` + correlated-block `lmFit` only as a
side-by-side diagnostic with explicit estimand documentation and guards.

## Inference scope

- Fixed subject effects control arbitrary subject-level baselines and estimate
  within-subject contrasts (e.g. treatment vs control, time trends) conditional
  on the observed subjects; they do not estimate between-subject/population
  variance or support out-of-sample subject prediction.
- Between-subject covariates constant within a subject are confounded with
  subject dummies and are reported as rank-deficient.
- Results remain associational; random-effects/correlated-block inference is a
  separate estimand and requires its own assumptions and validation. The
  opt-in correlated-block sensitivity output carries those assumptions
  explicitly and does not change the fixed-effect primary inference.
