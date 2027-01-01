# Correlation main-test mode and log-Pearson diagnostics (issue #88)

`modern_de` supports an opt-in correlation-based main test for continuous or
ranked phenotypes.  It is configured by `modern_de.correlation` (optionally
overridden per model with `models[].correlation`) and emits a dedicated
correlation result table instead of mislabeling a correlation coefficient as a
log2 fold change.  When the block is omitted or disabled, all default DE
outputs and manifests are unchanged.

## Supported methods

- `spearman` — Spearman rank correlation (`stats::cor.test(method = "spearman")`);
  ties use average ranks.  The exact AS 89 p-value is used when available
  (no ties and n < 1290), otherwise the asymptotic t approximation; ties are
  not broken or jittered.  Tied observations are therefore handled
  transparently by R's standard implementation.
- `pearson` — Pearson product-moment correlation
  (`stats::cor.test(method = "pearson")`) between normalized expression (CPM)
  and the numeric predictor.
- `log_pearson` — Pearson correlation between
  `log2(CPM + pseudo_count)` and
  `log2(predictor * main_component_ratio + main_component_additive)`.
  The options mirror George's log-Pearson controls and are all recorded in the
  manifest:
  - `log_pearson.pseudo_count` (> 0, default `1.0`) — pseudo-count added to
    CPM before the log2 transform;
  - `log_pearson.main_component_ratio` (> 0, default `1.0`) — positive
    multiplier applied to the main-component predictor before the additive
    term;
  - `log_pearson.main_component_additive` (finite, default `0.0`) — additive
    term making the predictor log argument positive.  A non-positive
    transformed predictor is rejected explicitly; it is never silently
    shifted.

## Configuration

```yaml
modern_de:
  correlation:
    enabled: true
    method: log_pearson          # spearman | pearson | log_pearson
    predictor: time_hours         # validated numeric sample-table column
    missing_policy: listwise      # explicit; no imputation
    min_n: 3                      # minimum complete pairs per gene
    padj_method: BH               # Benjamini-Hochberg FDR across genes
    log_pearson:
      pseudo_count: 1.0
      main_component_additive: 0.0
      main_component_ratio: 1.0

models:
  - name: time_hours
    slug: time_hours
    formula: "~ time_hours"
    coefficient: "time_hours"
    correlation:
      enabled: true
      method: spearman
      predictor: time_hours
```

A per-model `correlation` block deep-merges over `modern_de.correlation`
(for example, to override `method` or disable a model with `enabled: false`).
The predictor is validated as a numeric, finite, non-constant sample-table
column; categorical or non-numeric predictors, constant predictors and too few
complete samples are rejected.  `missing_policy: listwise` means that, per
gene, samples with non-finite expression or predictor values are dropped and
the used `n` is recorded (no zero-fill or imputation); genes below `min_n`,
with constant expression or constant predictor values, receive explicit
`status` codes and `NA` r/p/padj.  BH FDR is computed over genes with finite
p-values.

### Precomputed correlation tables

Set `modern_de.correlation.precomputed` to ingest an externally computed table
as the main result:

```yaml
modern_de:
  correlation:
    enabled: true
    method: spearman
    precomputed:
      path: results/external/correlation.tsv
      sha256: "<optional 64-hex SHA-256 pin>"
```

The table schema is validated strictly, with no guessed column semantics:
required `gene_id`, `r`, `p`; optional `n`, `method`; any other column or
duplicate/empty gene ID is an error.  `r` must be finite in `[-1, 1]`, `p` in
`[0, 1]`, `n` an integer >= 3 when present, and `method` must match the
configured `method` when present.  The SHA-256 hash and method are recorded in
the manifest (`correlation.precomputed.source_hash`,
`source_hash_algorithm`, `path_declared`), and BH `padj` is recomputed from the
`p` column.  Missing `n` stays `NA` (never invented).

## Outputs and manifest

When enabled, the DE stage writes `de_correlation.tsv` with columns
`gene_id`, `corr_r`, `p_value`, `padj`, `n`, `method`, `status`, `symbol`,
`biotype` (the required core contract is `corr_r`, `p_value`, `padj`, `n`,
`method`).  The final `modern_de.manifest.json` records `method` as the
registry correlation key (`correlation_spearman`, `correlation_pearson` or
`correlation_log_pearson`), `analysis_mode: "correlation"`,
`correlation_output_file: "de_correlation.tsv"` and a `correlation` block with
method/method metadata, predictor validation, missing policy, min_n, BH FDR
policy, all log-Pearson options, precomputed source path/hash/method, sample
counts, table summary and interpretation limits.  Standard count-based DE
features remain available when explicitly requested, but the model's declared
main method is the correlation key.  With the block absent/disabled, default
DE outputs/manifests are byte-for-byte unchanged in structure.

## Registry and downstream behavior

`workflow/scripts/de_method_registry.json` has a dedicated
`correlation_methods` section (separate from the log2FC `methods` list) with
keys, labels, `corr_r`/`p_value`/`padj`/`n`/`method` columns, effect units
`correlation_r`, and provenance.  Accessors are available in Python
(`correlation_method_specs`, `correlation_method_keys`, `is_correlation_key`)
and R (`de_registry_correlation_methods`, `de_registry_correlation_keys`,
`de_registry_is_correlation_key`, `de_registry_correlation_spec`).

Downstream consumers explicitly mark correlation models instead of treating r
as log2FC:

- `gene_lookup` reads correlation records into correlation-specific fields
  (`correlation_r`, `correlation_p_value`, `correlation_padj`,
  `correlation_n`, `correlation_method`), leaves `log2fc` empty/NA and
  excludes them from log2FC method-agreement metrics.
- `de_comparison` resolves correlation models to a single explicit
  `skipped`/not-applicable overview row with the reason that r is not log2FC;
  no pairwise log2FC correlations, sign disagreements or consensus are
  computed.
- `cross_model` excludes correlation models from log2FC similarity matrices
  with an explicit reason; `enrichplot_inputs` returns a skipped status.
- `overview` classifies the model as `correlation`, shows the correlation
  method label/note, and never counts it as an inferential log2FC finding.
- Quarto reports display the correlation table summary with an explicit note
  that r is not log2FC; standard DE reports remain unchanged.

## Interpretation limits

- **Correlation is not causation.**  A significant `corr_r`/`padj` means a
  statistical association between expression and the predictor; it can be
  driven by confounding, batch, composition, cell-type mixture or reverse
  causality.  No causal or mechanistic claim is made.
- **Continuous predictor assumptions.**  The predictor must be numeric and
  finite with variation; `pearson`/`log_pearson` assume approximately linear
  relationships (on the chosen scale) and are sensitive to outliers;
  `spearman` measures monotone rank association only.  With `log_pearson`, the
  pseudo-count and main-component additive/ratio choices materially change the
  result and must be pre-specified/interpreted using the recorded manifest
  values.
- **Ties and missing data.**  Spearman ties use average ranks and may switch
  from the exact to asymptotic p-value approximation; Pearson/log-Pearson
  ignore ties.  Missing values are handled listwise per gene (no imputation),
  so `n` can differ between genes and low-`n` genes are unstable even when a
  p-value is numerically available.  `min_n` guards only the minimum
  required sample pairs.
- **Multiple testing and design limits.**  BH FDR is computed across tested
  genes within the model; p-values are not adjusted for multiple models,
  predictors or exploratory choices.  Correlation tests assume independent
  observations; paired/repeated-measures or batch structure requires a
  dedicated design/analysis (not silently ignored).  `corr_r` is never a
  fold change and must not be compared to log2FC thresholds.
