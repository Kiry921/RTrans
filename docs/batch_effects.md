# Batch-effect modelling and sensitivity analysis (`batch_sensitivity`)

Status: **opt-in** implemented workflow (issue #45). The step is controlled by
`steps.batch_sensitivity` (default `false`) and requires an explicit
`batch_sensitivity:` configuration block. Without that block the step is
skipped with plan skip reason `not_configured` and the default DAG/behaviour is
unchanged. The full config schema lives in `workflow/schemas/config.schema.yaml`
(see the generated reference in `docs/configuration_reference.md`).

## When to use it

- A known technical batch/plate/run/library-preparation covariate is present
  in the sample table and may be associated with the tested condition/effect.
- You want to compare, side by side, the tested effect **without** and
  **with** batch adjustment (known batch columns and/or guarded surrogate
  variables) on the same complete samples.
- You need explicit diagnostics of confounding between batch and the tested
  effect and an explicit list of every sample excluded for missing metadata.
- You suspect unmeasured technical variation and want deterministic residual
  SVD or optional `sva::svaseq` surrogate factors with explicit guards.

Do **not** use this step for:

- routine DE inference — final DESeq2/limma/limma-voom models live in
  `modern_de`; include known batch columns directly in their model formulas
  (and check `qc` design-rank/confounding diagnostics);
- automatic batch correction of counts or expression — this workflow never
  modifies counts, normalized expression or the sample table;
- multiple testing/clinical claims from an exploratory OLS sensitivity screen.

## Configuration

Minimal known-batch example:

```yaml
steps:
  batch_sensitivity: true
batch_sensitivity:
  effect:
    factor: Condition
    numerator: treatment
    denominator: control
  batch_columns: [Batch, Plate]
  reference_levels:
    Batch: B1
  padj_threshold: 0.05
  lfc_threshold: 1.0
  min_samples: 6
  min_residual_df: 3
  max_missing_fraction: 0.2
  confounding_threshold: 0.8
```

Optional guarded surrogate-variable estimation (opt-in, never automatic):

```yaml
batch_sensitivity:
  effect:
    factor: Condition
    numerator: treatment
    denominator: control
  batch_columns: [Batch]
  surrogates:
    enabled: true
    method: residual_svd   # or sva
    n_surrogates: null     # null = select by variance_threshold up to max_surrogates
    max_surrogates: 2
    variance_threshold: 0.5
    seed: 1
```

Optional count/QL sensitivity model (opt-in, separate outputs; issue #80):

```yaml
batch_sensitivity:
  effect:
    factor: Condition
    numerator: treatment
    denominator: control
  batch_columns: [Batch]
  count_model: edgeR_ql   # none (default) or edgeR_ql
```

`count_model: edgeR_ql` fits the same `unadjusted`, `known_batch`,
`surrogate` and `batch_surrogate` designs on the validated raw counts with
`edgeR::DGEList` -> TMM `normLibSizes` (recorded `calcNormFactors` fallback) ->
`estimateDisp(robust=TRUE)` -> `glmQLFit(robust=TRUE, legacy=FALSE)` ->
`glmQLFTest` for the tested contrast (BH FDR; `log2FC`, `logCPM`, `F`, `pvalue`,
`padj`). It is exploratory and written to separate outputs
(`batch_sensitivity_count_genes.tsv`, `batch_sensitivity_count_summary.tsv`,
`batch_sensitivity_count_design.tsv`) so the OLS outputs/columns stay exactly
unchanged. Residual df must be >= `min_residual_df`. If edgeR is unavailable,
or a design is rank-deficient/non-estimable/too-low residual df, the count
model records an explicit `unavailable_package`/`rank_deficient`/
`insufficient_residual_df`/`fit_error` status, diagnostic and warning; it never
silently falls back to OLS or another model. Default `count_model: none`
preserves the OLS-only outputs.

At least one adjustment source is required: a non-empty `batch_columns` list or
`surrogates.enabled: true`. Missing keys, unknown keys, invalid thresholds,
`n_surrogates > max_surrogates`, `batch_columns` containing the tested effect
factor or reserved sample columns, and unknown `reference_levels` columns are
rejected by `bin/check_config.py` and at Snakemake parse time.

## Supported workflows and model comparisons

All fitted models use the **same** complete samples and per-gene OLS on
`log2(CPM + 1)` computed from validated raw counts (`count_io.R`, same
fractional policy and merge rules as other steps). Counts and expression
values are never modified; known batch columns and estimated surrogate factors
are added as design covariates only.

1. `unadjusted` — baseline `~ effect` (contrast `numerator - denominator`),
   always reported as the reference.
2. `known_batch` — `~ effect + batch_columns` (categorical batch columns use
   `reference_levels` or an alphabetical reference; numeric batch columns are
   continuous per unit). Constant/empty batch columns are excluded explicitly
   and recorded.
3. `surrogate` — `~ effect + SV1..SVk` (only when surrogate estimation is
   enabled and guards pass).
4. `batch_surrogate` — `~ effect + batch_columns + SV1..SVk` (when both are
   available).

Each fitted model reports nominal two-sided t-test p-values and Benjamini-
Hochberg adjusted q-values within the model (over genes with finite p-values),
with `significant = padj <= padj_threshold and |log2FC| >= lfc_threshold`.
Rank-deficient or non-estimable designs are recorded with explicit status and
no p-values — there is no silent fallback to another adjustment.

## Diagnostics and explicit guards

- **Confounding with the tested effect** (`batch_sensitivity_confounding.tsv`):
  Cramer's V (categorical batch) or correlation ratio eta^2 (numeric batch)
  between each batch column and the tested effect. Associations at or above
  `confounding_threshold` are flagged; complete confounding (`>= 0.999` or
  deterministic/nested level mapping) is flagged separately. Complete
  confounding makes `~ effect + batch` rank-deficient/non-estimable; the
  workflow reports it and does not hide or "fix" it.
- **Design diagnostics** (`batch_sensitivity_design.tsv`): formula, design
  rank/columns, residual df, aliasing, effect estimability and status per
  model.
- **Surrogate guards** (`batch_sensitivity_diagnostics.tsv` and manifest):
  minimum complete samples, maximum excluded/missing fraction
  (`max_missing_fraction`), confounded effect-batch design (surrogates are
  not estimated when the tested effect is confounded with known batch),
  full-rank reduced/full designs, available residual rank/df, requested
  `n_surrogates` versus available rank, variance threshold, final adjusted
  residual df (`min_residual_df`) and `sva` package availability. Any failed
  guard yields an explicit status (`guarded`, `failed`,
  `no_surrogates_selected`, `unavailable_package`) and no surrogate model.
- **Surrogate methods**:
  - `residual_svd` (default) — deterministic base-R SVD of residuals from the
    reduced design (intercept + known batch columns, excluding the tested
    effect); components selected by variance threshold or explicit
    `n_surrogates`, capped by `max_surrogates`; deterministic sign convention.
  - `sva` (optional) — `sva::svaseq` on the same complete samples with an
    explicit seed recorded in the manifest; reports the `sva` package version;
    no silent fallback to `residual_svd` when `sva` is unavailable.
- **Missing metadata**: samples with missing effect/batch values are excluded
  explicitly from modeling (listed with reasons in
  `batch_sensitivity_samples.tsv` and `batch_sensitivity_issues.tsv`); never
  imputed. Exceeding `max_missing_fraction` or having fewer than
  `min_samples` complete samples is a fatal data guard.
- **Zero library size**: complete samples with non-positive library size are
  excluded explicitly and recorded.
- **Never modify counts**: every manifest records `counts_modified: false`,
  `adjustment_policy`, counts validation provenance and the exact list of
  adjustments/estimated factors/guards/limitations.

## Side-by-side sensitivity summary

`batch_sensitivity_summary.tsv` reports each model against the `unadjusted`
baseline on the same genes: tested gene counts, significant counts,
shared/gained/lost significant genes, Jaccard, LFC Pearson/Spearman
correlation, sign agreement, median/max absolute LFC difference, design
status and a descriptive interpretation string. Large changes in estimates,
signs or significant-gene sets are labelled sensitivity-dependent; the
summary never selects a preferred adjustment. The standalone offline report
`results/batch_sensitivity/batch_sensitivity.html` embeds the same tables and
warnings without external assets; `batch_sensitivity.manifest.json` records
all machine-readable adjustments, surrogates, guards, warnings and
limitations for `run_manifest`/publication provenance.

## Avoiding over-correction

- More adjustment is not automatically better: surrogate factors can absorb
  biological signal and consume residual degrees of freedom, and adjusting for
  a batch confounded with the tested effect removes part of the effect (or
  makes it non-estimable).
- Run the unadjusted baseline and adjusted models side by side; report both
  whenever they differ materially and do not present adjusted estimates as a
  single corrected truth.
- Prefer known batch covariates over surrogates when batch is recorded; use
  `surrogates.enabled: true` only with explicit guards and a documented
  rationale.
- For final DE inference, put known batch columns into the `modern_de` model
  formula and inspect `qc` design diagnostics; this step is a sensitivity
  screen, not a replacement for the primary negative-binomial/limma models.

## Outputs

All outputs live under `results/batch_sensitivity/`:

- `batch_sensitivity_samples.tsv` — all samples, included flag, effect/batch
  values and explicit exclusion codes/reasons.
- `batch_sensitivity_issues.tsv` — per-sample metadata exclusion issues.
- `batch_sensitivity_diagnostics.tsv` — explicit diagnostics, guards,
  confounding and policy rows.
- `batch_sensitivity_confounding.tsv` — batch-vs-effect association table.
- `batch_sensitivity_design.tsv` — per-model design diagnostics/status.
- `batch_sensitivity_surrogate_components.tsv` — SVD/sva components and
  selection flags.
- `batch_sensitivity_surrogates.tsv` — sample loadings used as covariates.
- `batch_sensitivity_genes.tsv` — per-model, per-gene effect estimates,
  p-values, BH q-values and statuses.
- `batch_sensitivity_summary.tsv` — side-by-side sensitivity summary.
- `batch_sensitivity_methods.tsv` — methods, thresholds and limitations.
- Opt-in `count_model: edgeR_ql` only:
  `batch_sensitivity_count_genes.tsv` (per-model/gene `log2FC`, `logCPM`, `F`,
  `pvalue`, `padj`, `significant`, `status`, `note`),
  `batch_sensitivity_count_summary.tsv` (comparison of count models against the
  count `unadjusted` baseline) and `batch_sensitivity_count_design.tsv`
  (per-model design/status/normalization/package version). The manifest records
  `count_model` status, files, per-model rows and warnings.
- `batch_sensitivity.html` — self-contained offline report.
- `batch_sensitivity.manifest.json` — full manifest/provenance.

## Running and validation

```bash
python bin/check_config.py config/config.yaml
snakemake batch_sensitivity_all --cores 2
python bin/check_results.py --results results --config config/config.yaml
```

Tests: Python metadata/validation/plan/check-results/wiring tests live in
`tests/test_batch_sensitivity.py`; the synthetic confounded/unconfounded R
integration tests (known batch, deterministic `residual_svd`, optional `sva`,
guards, counts-never-modified assertions, and the opt-in `count_model:
edgeR_ql` outputs/guards when edgeR is available) live in
`tests/test_batch_sensitivity.R`.
