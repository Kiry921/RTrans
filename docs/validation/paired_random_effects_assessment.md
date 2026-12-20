# Fixed subject effects vs random/correlated-block alternatives (issue #41)

## Decision

RTrans keeps **fixed subject effects** (categorical subject blocking dummies) as
the supported paired/repeated-measures design in `qc`, `modern_de` and
`time_course`. Random/mixed subject effects remain **not implemented**; this
document records the feasibility assessment and the conditions under which a
future opt-in option should be considered.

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
effects as the only supported option; `paired.subject_effect` validation still
rejects anything other than `fixed` explicitly.

## Inference scope

- Fixed subject effects control arbitrary subject-level baselines and estimate
  within-subject contrasts (e.g. treatment vs control, time trends) conditional
  on the observed subjects; they do not estimate between-subject/population
  variance or support out-of-sample subject prediction.
- Between-subject covariates constant within a subject are confounded with
  subject dummies and are reported as rank-deficient.
- Results remain associational; random-effects/correlated-block inference is a
  separate estimand and requires its own assumptions and validation.
