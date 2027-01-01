# Canonical DE method registry (issue #75)

The single source of truth for differential-expression (DE) method metadata is
`workflow/scripts/de_method_registry.json`. Python consumers read it through
`workflow/scripts/de_method_registry.py`; R consumers read the same JSON file
through `workflow/scripts/de_method_registry.R` (using `jsonlite`). Do not keep
another independently maintained method/file/label list in a consumer module.

## What the registry defines

Each entry in `methods` declares:

- `key` — canonical stable method key (for example `deseq2_apeglm`, `edger_ql`);
- `feature` — `modern_de.features` key (for example `deseq2`, `limma_voom`, `edger_ql`);
- `family` — package/estimator family (`deseq2`, `limma`, `edger`, `descriptive`);
- `output_file` — declared modern DE table (`de_deseq2_apeglm.tsv`, `de_edger_ql.tsv`, ...);
- `label` — canonical user-facing method label;
- `inferential` / `descriptive` / `implemented` — role and availability flags;
  `implemented: false` marks a prepared definition not yet exposed as an
  active `modern_de` feature (all current registry methods, including
  `edger_ql` from issue #73, are implemented);
- `priority` and `primary_candidate` — deterministic primary/representative
  method selection policy (`priority` lower is preferred; descriptive methods
  have `priority: null` and never participate in inferential selection);
- `is_shrunken` and `shrinkage` — estimator/shrinkage semantics and policy;
- `effect_column`, `effect_columns`, `threshold_effect_column`,
  `threshold_effect_fallback` — effect LFC column and threshold-LFC policy
  (DESeq2+apeglm thresholds use unshrunken `log2FoldChange_MLE` when present
  with an explicit warning/fallback to `log2FoldChange` when absent);
- `padj_column`, `padj_columns`, `stat_column`, `stat_label`, `stat_columns`,
  `pvalue_column`, `se_column`, `logcpm_column` — inference column contract;
- `ci_supported`, `ci_method`, `ci_formula`, `ci_reason` — documented 95% CI
  policy consumed by `gene_lookup` gene cards (DESeq2 approximate Wald CI from
  `lfcSE`, limma moderated-t CI from manifest residual df, edgeR QL explicit
  CI unavailable, descriptive `not_applicable`; issue #78);
- `estimate_type`, `estimate_display`, `effect_estimator`,
  `estimator_semantics` — estimator text used by comparison/report consumers;
- `sheet_name` — Excel sheet name for `de_excel`;
- `provenance` — package/companion packages, implementation entry point,
  manifest fields, citation keys and methods documentation pointer.

Top-level `priority_policy` documents selection rules. Top-level
`consumer_method_keys` holds registry-defined method subsets where a consumer
has an explicit fixed contract: `gene_panels` and `de_uncertainty` include all
active inferential methods (`deseq2_apeglm`, `limma_voom`, `limma_trend`,
`edger_ql`; issues #76/#80) when the declared table is present for a model.
Multi-method consensus uses all usable inferential methods resolved from the
active `modern_de.manifest.json` (see [consensus_de.md](consensus_de.md)).

### Correlation test methods (issue #88)

Correlation tests live in a separate top-level `correlation_methods` mapping
(`correlation_spearman`, `correlation_pearson`, `correlation_log_pearson`)
because their effect is a correlation coefficient `corr_r` (units
`correlation_r`), not a log2 fold change; they are deliberately excluded from
`methods`, `inferential_keys()` and `descriptive_keys()`.  Each entry records
`output_file: de_correlation.tsv`, `effect_column: corr_r`,
`pvalue_column: p_value`, `padj_column: padj`, `n_column: n`,
`method_column: method`, `ci_method: not_applicable` (no LFC interval) and
provenance.  Python accessors: `correlation_method_specs()`,
`correlation_method_keys()`, `correlation_key_for_variant()`,
`is_correlation_key()`, `get_correlation_method()`.  R accessors:
`de_registry_correlation_methods()`, `de_registry_correlation_keys()`,
`de_registry_is_correlation_key()`,
`de_registry_correlation_key_for_variant()`,
`de_registry_correlation_spec()`.  Consumers detect correlation models by
manifest `method`/registry key and show correlation-specific fields or an
explicit not-applicable state (see [correlation_test_mode.md](correlation_test_mode.md)).

`edger_ql` (implemented by issue #73): output `de_edger_ql.tsv`, effect `logFC`
(log2), `padj`, statistic `F` (label `F`), label `edgeR QL F-test`, edgeR
quasi-likelihood GLM F-test on TMM-normalized counts with empirical Bayes
moderated quasi-dispersion and no LFC shrinkage. The committed table contract
has `logFC`, `logCPM`, `F`, `pvalue`, `padj` but no per-gene SE/df.total;
`de_uncertainty` therefore reports CI as explicit `NA` for `edger_ql` instead
of inventing an interval (issue #80).

## Consumers

The registry drives method keys, files, labels, priority order and column
policy in `de_comparison.R`, `cross_model.R`/`step_cross_model.R`,
`enrichplot_inputs.R`, `gene_lookup.py`, `gene_panels.py`, `overview.py`,
`advanced_steps.py`, `de_excel_lib/*`, `dashboard.py`,
`publication_lib/facts.py`, `publication.py`, `compare_runs.py` +
`compare_runs_lib/constants.py`, `step_registry.py` (`MODERN_FEATURES`) and the
Quarto reports `reports/model_report.qmd` and `reports/summary_report.qmd`.
Consumers read a zipped `de_edger_ql.tsv` from an active manifest when it is
declared; otherwise they report it as an explicit missing/not-requested status
(or exclude it from a fixed consumer subset) — never silently as zero/fabricated
results.

Useful accessors:

- Python: `method_specs()`, `inferential_keys()`, `descriptive_keys()`,
  `get_method(key)`, `consumer_method_keys(name)`, `dashboard_method_specs()`,
  `sheet_name_for(key)`.
- R: `de_registry_methods()`, `de_registry_inferential_keys()`,
  `de_registry_descriptive_key()`, `de_registry_spec(key)`,
  `de_registry_get(key)`, `de_registry_label(key)`,
  `de_registry_output_file(key)`, `de_registry_key_for_file(file)`,
  `de_registry_consumer_keys(name)`.

## Adding a future DE method in one place

1. Add one entry to `workflow/scripts/de_method_registry.json` with every field
   above (key, feature, output file, label, columns, estimator/shrinkage
   semantics, priority/primary policy, provenance). Set
   `implemented: false` until the producer exists if you need to land the
   contract first.
2. Implement the producer in the appropriate stage (for a modern DE method:
   `workflow/scripts/modern_de_de_impl.R`, shared state/manifest fields in
   `modern_de_de_impl.R` / `modern_de_manifest_impl.R`, stage ownership and
   package checks in `step_modern_de_de.R` / `modern_de_shared.R`) and flip
   `implemented` to `true` when it is wired end-to-end. Add the feature key to
   `workflow/schemas/config.schema.yaml` only then (`MODERN_FEATURES` is derived
   from the registry) and regenerate `docs/configuration_reference.md` with
   `python bin/gen_config_reference.py`.
3. Add or update registry tests that validate the new definition and drift
   across Python and R consumers: `tests/test_de_method_registry.py`,
   `tests/test_de_method_registry.R`, plus method-specific integration/fixture
   tests and docs (`docs/methods_and_limitations.md`, user guide/publication
   statements where applicable).
4. Only add a key to top-level `consumer_method_keys` when a consumer has a
   fixed contract that must not include every registry method; otherwise
   consumers derive the full list/priority automatically.

The drift tests fail if a registry method is missing from a Python/R consumer
or if two modules disagree on labels, output files, priority or column policy.
