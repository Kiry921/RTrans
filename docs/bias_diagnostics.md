# Transcript-length / expression-level bias diagnostics (`bias_diagnostics`)

Status: **opt-in** implemented diagnostics step (issue #87). Controlled by
`steps.bias_diagnostics` (default `false`) and requires an explicit
`bias_diagnostics:` configuration block. Without that block the step is skipped
with plan skip reason `not_configured` and the default DAG/outputs are
unchanged. The full schema lives in `workflow/schemas/config.schema.yaml`
(generated reference: `docs/configuration_reference.md`).

## Diagnostic evidence vs correction

The step has two deliberately separated parts:

1. **Diagnostics (read-only evidence).** Gene-level transcript lengths and
   expression levels are described and compared with model DE tables:
   deterministic log2-length/expression bins, Spearman/Pearson correlations,
   OLS regressions (`logFC`/DE `stat` vs transcript length or expression level),
   bin-level association tables, plots, and explicit warnings when transcript
   length or expression level is associated with logFC/DE significance or when
   the length/expression relationship differs between biological groups.
   Diagnostics never modify canonical DE tables, raw counts, normalized
   expression or sample tables.
2. **Optional exploratory LogFC adjustment (`logfc_adjustment`).** Disabled by
   default. When explicitly enabled, it subtracts a strength-scaled
   transcript-length trend from logFC and writes the result **only** under
   `results/bias_diagnostics/transcript_length_adjusted/` (marked
   `variant: transcript_length_adjusted`, `exploratory: true`,
   `not_for_inference: true`). P-values/padj are **not** recomputed; the
   adjusted branch is exploratory and must never be treated as a replacement
   for canonical inferential DE results.

Correction by regression adjustment is not a substitute for experimental
design (randomization, blocking, replication, balanced library preparation,
GC/length-matched protocols or experimental controls). A significant
length-logFC association can reflect real biology (long genes in specific
pathways/compartment/organelle), and removing it can also remove true signal.
Confounding with biological groups is reported explicitly rather than "fixed".
Use diagnostics to decide whether design-level mitigation or sensitivity
analysis is needed; never cite the adjusted branch as primary evidence.

## Configuration

Minimal user-TSV example:

```yaml
steps:
  bias_diagnostics: true
bias_diagnostics:
  transcript_lengths:
    source: user_tsv
    path: metadata/gene_transcript_lengths.tsv
    gene_column: gene_id
    length_column: transcript_length
  expression_level:
    pseudocount: 1.0
  binning:
    n_bins: 10
    method: quantile        # or equal_width
    min_genes_per_bin: 3
  diagnostics:
    min_genes: 50
    min_bins: 3
    confounding_alpha: 0.05
    confounding_threshold: 0.3
    padj_threshold: 0.05
    lfc_threshold: 1.0
    plots: true
  logfc_adjustment:
    enabled: false          # opt-in exploratory branch
    strength: 1.0           # 0..1; 0 = unchanged
    mode: fit               # fit or force
    bad_fit_policy: ignore  # ignore or error
    min_fit_genes: 20
    min_fit_r2: 0.01
    max_fit_pvalue: 0.05
```

Organism annotation source:

```yaml
bias_diagnostics:
  transcript_lengths:
    source: organism_annotation
    annotation_table: resources/annotation_cache/hsa/transcript_lengths.tsv
    gene_column: gene_id
    length_column: transcript_length
```

With `source: organism_annotation` and no explicit `annotation_table`, the step
looks for a gene-length table in
`resources/annotation_cache/<organism_code>/transcript_lengths.tsv`, then
`gene_lengths.tsv`, then `annotation.tsv` **only if** it contains the
configured `length_column`. No proxy length (for example gene span or arbitrary
defaults) is invented; a missing table is an actionable error.

### Transcript-length input contract

The TSV (optionally `.gz`, tab-delimited) must contain unique non-empty gene
IDs and positive finite transcript lengths. Missing gene IDs/values, duplicate
genes, non-positive or non-numeric lengths, too few valid genes
(`diagnostics.min_genes`), too few distinct length bins (`min_bins`/`n_bins`)
and bins below `min_genes_per_bin` are rejected by `bin/check_config.py` and at
Snakemake parse time with explicit messages. `transcript_lengths.source`
`user_tsv` requires `path`; `organism_annotation` accepts `annotation_table`
and rejects `path`; forced-fit options are incompatible with `mode: fit`.

### Forced slope/intercept (`mode: force`)

To use explicit coefficients instead of a fitted trend:

```yaml
  logfc_adjustment:
    enabled: true
    strength: 0.5
    mode: force
    forced_slope: 0.4
    forced_intercept: 0.1
```

In `mode: force` both `forced_slope` and `forced_intercept` are required finite
numbers; in `mode: fit` both must be absent/null (conflicting forced-fit
options are rejected). The adjustment formula is:

```text
adjusted_logFC = original_logFC - strength * (intercept + slope * log2(transcript_length / 1000))
```

`strength` is restricted to `[0, 1]`; `strength: 0` is an explicit no-change
guard (every gene keeps its original logFC, branch status
`skipped_strength_zero`). In `mode: fit`, a poor fit (fewer than
`min_fit_genes`, `R^2 < min_fit_r2` or slope p-value `> max_fit_pvalue`)
follows `bad_fit_policy`: `ignore` skips adjustment, leaves logFC unchanged and
records `bad_fit:<reasons>` per gene/model; `error` stops the step before
writing canonical outputs. Genes without a transcript length (not in the
length table) are never adjusted and are recorded with
`skip_reason=missing_transcript_length`.

## Outputs (`results/bias_diagnostics/`)

- `bias_diagnostics_gene_lengths.tsv` — gene-level transcript lengths, log2
  lengths, assigned bins, mean expression and expression bin.
- `bias_diagnostics_expression.tsv` — gene-level expression levels
  (`log2(CPM + pseudocount)` mean across used samples) with length/expression
  bins.
- `bias_diagnostics_bins.tsv` — bin-level summaries of logFC/stat/significance
  for transcript length and expression bins per model/method.
- `bias_diagnostics_associations.tsv` — correlation/regression diagnostics
  (`spearman_rho/p`, `pearson_r/p`, OLS slope/intercept/R2/p) for transcript
  length and expression level vs logFC and DE stat.
- `bias_diagnostics_group_confounding.tsv`,
  `bias_diagnostics_group_slopes.tsv`, `bias_diagnostics_group_bins.tsv` —
  biological-group x transcript-length/expression diagnostics and warnings when
  the length/expression relationship differs between groups.
- `bias_diagnostics_models.tsv`, `bias_diagnostics_diagnostics.tsv`,
  `bias_diagnostics_methods.tsv` — model/DE input status, warnings/skips and
  method/formula/threshold documentation.
- `plots/*.png` / `plots/*.pdf` — ggplot2 scatter/fit plots
  (`length_vs_logfc`, `expression_vs_logfc`, `length_vs_expression`).
- `bias_diagnostics.html` — self-contained offline HTML report.
- `bias_diagnostics.manifest.json` — status, provenance, input annotation
  SHA-256 (`input_annotation_hash` and `input_annotation`), binning rules and
  breaks, sample/gene counts, parameters, warnings, diagnostics, model summary
  and `adjusted_branch` metadata (enabled/variant/exploratory/files/status).
- Optional exploratory branch:
  `transcript_length_adjusted/branch_manifest.json`
  (`variant: transcript_length_adjusted`, `exploratory: true`,
  `pvalues_recomputed: false`) and
  `transcript_length_adjusted/models/<slug>/<method>_logfc_adjusted.tsv`
  containing `original_logFC`, `adjusted_logFC`, `adjustment_delta`,
  `adjustment_applied`, per-gene `skip_reason`, transcript length/predicted
  bias values and per-model fit statistics; plus
  `bias_diagnostics_adjustment_summary.tsv` in the main step directory.

The main manifest always records `default_de_modified: false` and
`counts_modified: false`; `run_manifest.json` ingests bias diagnostics warnings,
flags accidental modification flags and links the branch metadata. Default DE
tables and counts are never written by this step.

## Warnings and statuses

Diagnostic warnings are recorded in `bias_diagnostics_diagnostics.tsv` and the
manifest `warnings` list (and ingested by `run_manifest.json`):

- `bias_length_logfc_association_detected` — length vs logFC association above
  `confounding_threshold` with p < `confounding_alpha`.
- `bias_expression_logfc_association_detected` — expression level vs logFC
  association.
- `bias_de_significance_confounded_with_length` — significant DE genes differ
  in transcript-length distribution from non-significant genes.
- `bias_expression_confounded_with_group` — group x length interaction (group-
  specific expression-length slopes differ; confounded with biological groups).
- `de_too_few_genes`, `de_manifest_missing`, `de_file_missing`,
  `no_de_tables_found`, `expression_bins_too_few`,
  `plots_skipped_package_unavailable` — explicit skips/degraded statuses with
  reasons; no silent fallbacks.

Adjusted-branch statuses: `disabled` (default), `ok`, `partial`,
`skipped_strength_zero`, `skipped_bad_fit`, `skipped_no_de_tables`.

## Limitations

- Diagnostics are associative, not causal; gene length can correlate with
  real biological programs and expression level. Significant associations do
  not imply that subtracting a linear trend is scientifically valid.
- The exploratory adjusted branch preserves p-values/padj unchanged and is not
  a validated inferential procedure; do not report adjusted logFC as
  canonical DE results.
- Bins are computed deterministically from the full transcript-length table
  (quantile type-7 or equal-width breaks on log2 length); small/discrete
  datasets may fail the explicit too-few-bin/genes guards.
- Group-confounding tests use categorical sample-table columns referenced by
  the active model design; continuous covariates and unrecorded/unmeasured
  confounders are not tested.
- Expression level is derived from validated raw counts as
  `log2(CPM + pseudocount)`; `pseudocount: 0` is rejected when zero CPM values
  would yield `-Inf`.
- Model DE tables are consumed only when declared in the active
  `modern_de.manifest.json`; descriptive `two_sample_log2fc_only` tables have
  no p-values/stat and therefore no significance-confounding test.
