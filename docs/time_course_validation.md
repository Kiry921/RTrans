# Time-course inference: global FDR, sensitivity diagnostics and limma validation (issue #40)

This document describes the time-course (`time_course`) validation work added
for issue #40. The step remains opt-in and metadata-driven; existing default
behaviour is preserved (`padj_scope: per_hypothesis`).

## Multiple-testing strategy

`time_course.padj_scope` selects the BH FDR family and is recorded in the
manifest (`config.padj_scope`, `thresholds.padj_scope`, `multiplicity`), the
methods TSV (`padj_scope`, `multiplicity_scope`), the HTML report and the gene
table (via the applied `padj` column):

| value | behaviour |
|---|---|
| `per_hypothesis` (default) | BH separately within each hypothesis family across tested gene × contrast rows (backwards compatible, issue #23 behaviour) |
| `global` | BH pooled across **all** tested gene × hypothesis/contrast rows |

Example:

```yaml
time_course:
  time_column: time_days
  time_unit: days
  padj_scope: global
```

Both scopes are deterministic; skipped/constant/non-estimable rows keep `NA`
p-values/padj and are never padded or imputed. Invalid values fail validation
and the R config merge explicitly.

## Sensitivity diagnostics for small/sparse designs

`tc_sensitivity_diagnostics()` writes `time_course_sensitivity.tsv` (also
embedded in HTML and summarised in the manifest under `sensitivity`) with columns
`code, severity, scope, metric, value, threshold, detail, recommendation`.
Rows cover:

- `low_residual_df` — minimum residual df across estimable models (< 3 warns);
- `minimal_timepoint_coverage` — model-valid timepoints <= `min_timepoints`;
- `sparse_or_missing_timepoints` — sparse/missing requested timepoints;
- `sparse_or_missing_group_cells` — sparse/missing group × timepoint cells;
- `small_timepoint_sample_size` — minimum observed samples per timepoint (< 3);
- `small_sample_size` — model-valid samples < max(`min_samples`, 6);
- `few_tested_genes` — no gene contributed an estimable test;
- `inferential_interpretation` — overall recommendation: warning rows mark the
  analysis as exploratory decision support (`inferential_support =
  exploratory_only` in the manifest); no warning rows record
  `standard_caution` and still note that OLS results are associational.

Warning rows are also added to `warnings` (codes
`time_course_sensitivity_<code>`) and flip status to `ok_with_warnings`. The
clean reference fixture passes all checks with no warnings.

## Concordance against limma-trend

Benchmark script: `benchmarks/time_course_limma_concordance.R` (production R
4.5.3, limma 3.68.5). It compares RTrans base-R OLS against
`limma::lmFit + limma::eBayes(trend = TRUE)` on the same design matrix and
log2(CPM+1) expression scale for linear single-coefficient hypotheses; BH FDR
is applied within each hypothesis family for both methods. Reports are stored
in `docs/validation/concordance_{report.md,metrics.tsv,summary.json}`.

Results from the 2026-12-20 `eimb2` run (seed 20261220):

- Fixture `tests/fixtures/time_course/` reference set (6 genes × 12 samples, 4
  hypotheses, 9 contrast/pooled rows): effect Pearson r = 1.0 (all rows),
  t-statistic r >= 0.99999, direction agreement 1.0; signature Jaccard
  0.667–1.0 (tiny 4-gene comparisons).
- Synthetic realistic dataset (1500 genes × 36 samples = 2 groups × 6 subjects
  × timepoints 0/2/7; 7500 limma rows vs 7375 OLS tested rows): effect Pearson
  r = 1.0, t-statistic r = 0.9972–0.9989, direction agreement 1.0, signature
  Jaccard 0.855–0.947 across time_effect, group_by_time,
  within_subject_time_effect and timepoint_contrasts.

Differences are expected and are the point of the comparison: coefficient
estimates are identical (same OLS design), while limma-trend moderates
residual variance across genes (empirical Bayes) and therefore produces more
stable p-values/FDR in small samples. RTrans OLS is not claimed to replace a
count-aware/empirical-Bayes framework; the validation documents where results
agree and where inference should be treated cautiously (see sensitivity
diagnostics).

Reproduce:

```bash
Rscript benchmarks/time_course_limma_concordance.R \
  --root . --out-dir docs/validation --genes 1500 --seed 20261220
```

Limitations: linear-trend single-coefficient hypotheses are covered; spline
block F-tests, nonlinear trajectories, random/mixed subject effects and
count-aware GLM/limma-voom models are outside this benchmark. Fixed subject
effects estimate within-subject effects conditional on observed subjects.
