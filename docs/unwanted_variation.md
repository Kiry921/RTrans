# Unwanted-variation factor correction (`unwanted_variation`)

Status: **opt-in** implemented workflow (issue #81). The step is controlled by
`steps.unwanted_variation` (default `false`) and requires an explicit
`unwanted_variation:` configuration block with a factors TSV. Without that
block the step is skipped with plan skip reason `not_configured`; the default
DAG, canonical raw counts, normalized expression and default DE outputs are
unchanged. The generated configuration reference is in
[docs/configuration_reference.md](configuration_reference.md).

## Assumptions and intended use

- Samples have explicit sample-level technical factors (for example GC bias,
  RIN, sequencing batch score, library complexity or other continuous
  technical covariates) recorded in a TSV with a sample identifier column,
  numeric factor columns and an optional positive weight column.
- The correction model is **additive on log2(CPM + pseudo_count)** (default)
  or on linear CPM (`log2_pre_transform: false`): per gene and per factor a
  weighted least-squares factor effect is estimated and subtracted from the
  samples, gated by the factor-gene association magnitude and bounded by an
  explicit correction ratio.
- Canonical raw counts, normalized expression and canonical DE results are
  never modified. Corrected values exist only as an isolated exploratory
  branch under `results/unwanted_variation/` and optional corrected DE
  outputs are marked `variant: uvf` and labelled exploratory/adjusted.
- Factors are expected to represent technical unwanted variation. This step
  cannot distinguish a technical factor from a biological covariate that
  happens to vary across samples: factor-vs-sample-metadata and factor-factor
  associations are reported as explicit warnings, but the decision to use the
  corrected branch remains the analyst's responsibility.

## Configuration

Minimal example:

```yaml
steps:
  unwanted_variation: true
unwanted_variation:
  factors_file: config/uvf_factors.tsv
  factor_columns: [TechFactor, GC]
  weight_column: weight          # optional; auto-detected `weight` column in file mode
  log2_pre_transform: true
  pseudo_count: individual       # individual | average | positive number
  association_metric: spearman   # spearman | pearson
  gene_weighting: association    # association | uniform
  sample_weighting: file         # file | uniform
  rounds: 1
  weight_decay: 0.5
  max_correction_ratio: 2.0
  revert_if_worse: true
  min_samples: 4
  min_abs_association: 0.3
  association_saturation: 0.6
  confounding_threshold: 0.8
```

The factors TSV must contain a sample identifier column. Resolution order:

1. explicit `sample_column`;
2. a column literally named `sample_id`;
3. the first column of the TSV.

All columns other than the sample identifier and resolved weight column are
numeric factor columns unless `factor_columns` explicitly lists them. Values
must be finite numbers; missing values, duplicate/missing sample identifiers,
unknown/extra samples and sample alignment mismatches with the configured
samples table are fatal errors (never silently dropped or imputed). Constant
factor columns are excluded explicitly with a warning; at least one
non-constant factor must remain. Weights must be finite numbers `> 0`;
`weight` is auto-detected only when `weight_column` is null and
`sample_weighting: file`. Conflicting options are rejected: `pseudo_count`
together with `log2_pre_transform: false`, an explicit `weight_column`
together with `sample_weighting: uniform`, `association_saturation <=
min_abs_association`, or an enabled corrected DE block missing required
contrast options.

Optional isolated corrected DE branch (never canonical DE):

```yaml
unwanted_variation:
  factors_file: config/uvf_factors.tsv
  corrected_de:
    enabled: true
    method: ols                  # ols (base R) | limma (explicit unavailable_package if missing)
    group_column: Condition
    numerator: treatment
    denominator: control
    covariates: [Age]
    padj_threshold: 0.05
    lfc_threshold: 1.0
    label: uvf_adjusted
```

## Method

1. Validated raw counts are read through `workflow/scripts/count_io.R` using
   the same fractional-count and merge rules as other steps; counts are never
   modified. CPM is computed per sample from library size.
2. When `log2_pre_transform: true`, working expression is
   `log2(CPM + pseudo_count)`. Pseudo-count policy:
   - `individual`: per-gene minimum positive CPM (an all-zero gene uses the
     global minimum positive CPM, recorded explicitly);
   - `average`: mean of per-gene minimum positive CPMs applied to all genes;
   - explicit positive number: applied uniformly.
   When `log2_pre_transform: false`, correction is applied directly to linear
   CPM (pseudo-count must be omitted).
3. Associations between each gene and each factor use the configured
   `association_metric` (`spearman` or `pearson`) with sample weights
   (weighted correlation; zero-variance gives explicit `NA`, never a strong
   association shortcut).
4. Per-gene weights under `gene_weighting: association` are a soft
   association-gated weight:
   `clamp((|r| - min_abs_association) / (association_saturation - min_abs_association), 0, 1)`.
   Genes below `min_abs_association` are left uncorrected; genes above
   `association_saturation` receive full weight. `gene_weighting: uniform`
   uses weight 1 for all non-degenerate genes.
5. Weighted sequential correction loops over configured `rounds` and factor
   columns in declared order. In round `r` corrections are multiplied by
   `weight_decay^(r - 1)`. For each factor and gene, weighted least squares
   estimates the factor effect and the correction is applied only up to the
   configured `max_correction_ratio` (log2 scale caps total correction at
   `log2(max_correction_ratio)`; linear CPM clamps corrected CPM to
   `[original / ratio, original * ratio]` and `>= 0`). Every clipped entry and
   clipped gene is counted.
6. `revert_if_worse` (default true) restores a gene to its uncorrected values
   when correction increases total variance across samples or increases the
   maximum absolute factor association (configured metric). Reverted genes
   and reasons are recorded per gene.
7. Zero-count, zero-variance and non-finite (`NA`) genes are left uncorrected
   with explicit statuses and warnings; values are never imputed.
8. Before/after diagnostics are written as TSV summaries: per-gene/per-factor
   associations, factor summary diagnostics, sample factor-factor and
   factor-metadata associations, PCA variance/sample coordinates and classical
   MDS coordinates/summary. No binary plot files are written; the TSV
   summaries are the canonical dimension diagnostics.
9. Optional corrected DE fits base-R OLS (default) or limma on corrected
   log-CPM only and writes `unwanted_variation_de_genes.tsv` and
   `unwanted_variation_de_summary.tsv` with `variant: uvf`, exploratory and
   adjusted labels. If `method: limma` is requested without limma installed,
   an explicit `unavailable_package` status is recorded (no silent fallback
   to OLS). Canonical model DE outputs are never touched.

## Confounding and over-correction risks

- A technical factor correlated with the biological design removes real
  biological signal when projected out. The step reports factor-vs-sample-
  metadata and factor-factor associations at or above `confounding_threshold`
  as warnings, but cannot decide whether a factor is truly technical.
- More rounds or uniform gene weighting removes more variance, including
  stable biological components and measurement noise structure; prefer
  association weighting, inspect before/after diagnostics and the reverted
  gene list, and keep `max_correction_ratio` conservative.
- `batch_sensitivity` ([docs/batch_effects.md](batch_effects.md)) diagnoses
  and compares known-batch/surrogate designs without modifying counts or
  expression. Use `batch_sensitivity` for design sensitivity and include
  known technical covariates in `modern_de` model formulas for canonical DE;
  use `unwanted_variation` only as an explicit isolated exploratory branch.
- Corrected DE outputs are exploratory/adjusted and must not be presented as
  validated primary results or used to overwrite canonical DE.

## Outputs and statuses

All outputs live under `results/unwanted_variation/`:

- `unwanted_variation.manifest.json` — full manifest: step status and
  `status_detail`, algorithm name/version, deterministic flag and seed
  (`null`), resolved parameters, factors file path and SHA-256 (or explicit
  `factors_file_sha256_status`), sample alignment details, per-factor summary,
  correction counts (clipped entries/genes, reverts, non-corrected genes),
  input/output provenance, `counts_modified: false`,
  `canonical_de_modified: false`, corrected branch metadata (`variant: uvf`,
  exploratory/adjusted/isolated) and warnings.
- `unwanted_variation.html` — self-contained offline report (no external
  assets, scripts or network links).
- `unwanted_variation_samples.tsv` — sample alignment, factor values,
  weights and explicit exclusion reasons.
- `unwanted_variation_factors.tsv` — factor column summary (range, constant
  status, inclusion, before/after association summaries).
- `unwanted_variation_sample_associations.tsv` — factor-factor and
  factor-sample-metadata associations with flagged confounding/collinearity.
- `unwanted_variation_associations.tsv` — per-gene/per-factor associations
  before and after correction plus initial per-gene weights.
- `unwanted_variation_gene_statistics.tsv` — per-gene status, mean/variance
  before and after, association summaries, max/L2 correction, clipped count,
  reverted flag/reason, below-threshold flag and warning.
- `unwanted_variation_corrected_log_cpm.tsv` — corrected log2-CPM matrix
  (isolated branch; canonical inputs untouched).
- `unwanted_variation_corrected_cpm.tsv` — corrected CPM matrix derived by
  explicit back-transform/clamp documented in the manifest.
- `unwanted_variation_pca.tsv`, `unwanted_variation_pca_samples.tsv`,
  `unwanted_variation_mds.tsv`, `unwanted_variation_dimension_summary.tsv` —
  before/after PCA and classical MDS summaries.
- `unwanted_variation_methods.tsv` — assumptions, thresholds, limitations
  and cross-reference to `batch_sensitivity`.
- Optional when `corrected_de.enabled: true`:
  `unwanted_variation_de_genes.tsv` and `unwanted_variation_de_summary.tsv`
  (all rows carry `variant: uvf`, explanatory adjusted label and exploratory
  flag; summary records `canonical_de_modified: false`).

Statuses are explicit. The step manifest uses `ok` (completed correction),
`empty` (no usable non-constant factors/genes after alignment so the corrected
matrix equals the working matrix), while component statuses record `skipped`
(corrected DE disabled or step disabled at plan level), `unavailable_package`
(requested limma unavailable), `error`/`fit_error`/`rank_deficient`/
`insufficient_residual_df` (corrected DE failure) and `not_configured`
(plan skip when the block is absent). Validation failures stop before writing
outputs; no partial manifest is produced.

## Running and validation

```bash
python bin/check_config.py config/config.yaml
snakemake unwanted_variation_all --cores 2
python bin/check_results.py --results results --config config/config.yaml
Rscript tests/test_unwanted_variation.R
python -m unittest discover -s tests -p "test_unwanted_variation.py" -v
```

Python metadata/config/planner/check-results/wiring tests live in
`tests/test_unwanted_variation.py`; deterministic R unit/integration tests
(weighted sequential correction, pseudo-count policies, maximum correction
ratio, revert-if-worse, zero/NA genes, planted factor recovery, unrelated
factor null behaviour, canonical-isolation and optional corrected DE) live in
`tests/test_unwanted_variation.R`.
