# Multi-method consensus / robust DE evidence (issue #76)

`de_comparison` (and downstream consumers `gene_lookup`, `gene_panels`,
`overview`, `contrast_meta`) combine the active inferential DE methods declared
by the canonical DE method registry (`workflow/scripts/de_method_registry.json`:
DESeq2 + apeglm / explicit DESeq2 MLE fallback, limma-voom, limma-trend and
edgeR QL F-test) for the same model/effect into deterministic per-gene
consensus evidence.

> **Interpretation caveat:** consensus across methods on the same samples
> measures estimator / variance-model sensitivity, **NOT independent
> validation**. All methods reuse the same raw counts, samples, design and
> tested effect and differ only in normalization/variance/estimator. Use
> consensus to flag fragile calls; independent validation requires new
> samples/experiments or orthogonal assays.

## Configuration

Optional mapping `de_comparison.consensus` (schema and
`_validate_de_comparison_config`; defaults are recorded in outputs/manifests):

```yaml
de_comparison:
  padj_cutoff: 0.05          # also inherited by consensus unless overridden
  lfc_cutoff: 1.0            # also inherited by consensus unless overridden
  consensus:
    enabled: true            # default true; false writes explicit disabled status
    min_methods: 2           # integer k >= 1 (default 2)
    padj_cutoff: 0.05        # optional (0, 1]; default inherits de_comparison.padj_cutoff
    lfc_cutoff: 1.0          # optional > 0; default inherits de_comparison.lfc_cutoff
```

Unknown keys and invalid values are rejected by both the YAML schema and
`config_validation.py` / R (`dc_normalize_consensus`).

## Exact deterministic rule

For a model, let `N` be the number of **usable inferential methods** resolved
from the active `modern_de.manifest.json` (methods with status `ok` and a
readable, valid DE table). Methods that are missing from the manifest, missing
on disk, skipped or errored are **excluded from N**, never counted as
agreement, and listed in `missing_methods` plus per-method evidence columns.
Inactive/descriptive (`two_sample_log2fc_only`) entries are not inferential
methods and never enter consensus.

For each gene and each usable method, significance is:

```
finite padj < consensus.padj_cutoff
AND finite |threshold_lfc_column| >= consensus.lfc_cutoff
```

`threshold_lfc_column` follows the `de_method_registry.json` policy shared with
`de_comparison`: unshrunken `log2FoldChange_MLE` for DESeq2+apeglm when present
(explicit warning + fallback to shrunken `log2FoldChange` when absent),
`log2FoldChange` for explicit `de_deseq2_mle.tsv`, `logFC` for limma/edgeR.
`effect_lfc_column` (e.g. shrunken DESeq2+apeglm `log2FoldChange`) is recorded
separately and never used for significance. Non-finite values are not
significant and are marked with an explicit evidence status/reason.

A significant method's direction is `up` when threshold LFC > 0 and `down` when
threshold LFC < 0. Let:

- `n_sig = n_up + n_down` (significant methods),
- `n_agreeing = max(n_up, n_down)` (largest same-direction group; 0 if none),
- `k = consensus.min_methods`.

Status precedence (first match wins):

| Status | Definition |
|---|---|
| `disabled` | `de_comparison.consensus.enabled: false` (outputs header-only, counts NA) |
| `insufficient_methods` | `N < k` (fewer usable inferential methods than k) |
| `direction_conflict` | at least one significant `up` method AND at least one significant `down` method |
| `robust_consensus` | at least `k` significant methods in the same direction and no significant opposite-direction method |
| `not_significant` | no usable method is significant |
| `method_disagreement` | one or more same-direction significant methods, but fewer than `k` (significance threshold disagreement) |

Model-level consensus status in `de_consensus_summary.tsv` and
`de_comparison.manifest.json` is `ok` (gene-level consensus computed; note
`insufficient_methods` may still be the per-gene status when `N < k`),
`disabled`, `skipped` (effect direction not verified or no usable methods), or
`not_applicable` (descriptive two-sample log2FC-only mode: no inferential
p-values, no gene rows, NA counts — values are never invented).

`consensus_direction` is `up`/`down` for `robust_consensus`, `mixed` for
`direction_conflict`, and `none` otherwise. `consensus_score = n_agreeing / N`
(fraction of usable methods in the largest same-direction group; 0 when none).

## Deterministic ranking

Within each model, genes are sorted by `consensus_rank`:

1. `n_methods_agreeing` descending,
2. `min_padj` ascending (NA last),
3. `max_abs_log2fc` descending (NA last),
4. `gene_id` ascending.

`min_padj` is the minimum finite `padj` across usable methods where the gene is
present; `max_abs_log2fc` is the maximum `|threshold_lfc_column|` across usable
methods where the gene is present.

## Outputs and columns

`results/models/<slug>/de_comparison/de_consensus.tsv` (one row per gene in the
union of usable method tables; `de_comparison.manifest.json`/`--config` checked):

- `model_slug`, `model_name`, `gene_id`
- `consensus_status`, `consensus_direction`, `consensus_rank`
- `n_methods_available` (= N), `n_methods_significant`,
  `n_methods_significant_up`, `n_methods_significant_down`,
  `n_methods_agreeing`
- `min_padj`, `max_abs_log2fc`, `consensus_score`
- `significant_methods`, `significant_up_methods`,
  `significant_down_methods` (semicolon-separated method keys)
- `missing_methods` (candidate methods excluded from N, semicolon-separated)
- per candidate method `<key>` (resolved methods in registry priority order):
  - `m_threshold_lfc_<key>`, `m_effect_lfc_<key>`, `m_padj_<key>`
  - `m_significant_<key>` (logical; FALSE for unavailable/gene-absent/non-finite)
  - `m_direction_<key>` (`up`/`down`/`none`, NA when no finite evidence)
  - `m_evidence_status_<key>`: `ok`, `gene_absent`, `non_finite`,
    `method_missing`, `method_skipped`, `method_error`
  - `m_evidence_reason_<key>`: explicit reason for non-`ok` statuses

`de_consensus_summary.tsv` (one row per model): `model_slug`, `model_name`,
`status`, `status_reason`, `enabled`, `min_methods`, `padj_cutoff`,
`lfc_cutoff`, `rule`, `n_methods_candidates`, `n_methods_usable`,
`n_methods_missing`, `usable_methods`, `missing_methods`, `n_genes`,
`n_robust_consensus`, `n_robust_consensus_up`, `n_robust_consensus_down`,
`n_direction_conflict`, `n_method_disagreement`,
`n_method_disagreement_up`, `n_method_disagreement_down`,
`n_not_significant`, `n_insufficient_methods`. For non-`ok` model statuses,
per-gene counts are explicit `NA`.

`de_comparison.manifest.json` records the effective policy under
`consensus` (`enabled`, `status`, `status_reason`, `policy` with exact rule,
status definitions, missing-method treatment and rank definition, `thresholds`,
live method counts/lists, summary row and per-status counts). The HTML report
and `de_comparison_thresholds.tsv` document the same policy and caveat.

## Downstream integration

- **gene_lookup**: reads manifest-declared `de_consensus.tsv` /
  `de_consensus_summary.tsv` strictly (size-checked; legacy manifests without
  consensus are explicitly `not_declared`), attaches consensus records to gene
  cards/model data, and writes `gene_consensus.tsv` (per gene × model, with
  compact `method_evidence`) plus manifest status/counts and HTML consensus
  display.
- **gene_panels**: includes all active inferential registry methods
  (`consumer_method_keys.gene_panels` = DESeq2+apeglm/MLE, limma-voom,
  limma-trend, edgeR QL) in DE columns. Legacy `consensus` labels remain
  `all3`/`majority2`/`any`/`none` for 3-method fixtures (and
  `all_available`/`majority` for >3); general `consensus_status` /
  `consensus_direction` / `n_methods_agreeing` / `is_robust_consensus` /
  `is_all_available` use `de_comparison.consensus.enabled` and `min_methods`
  with `gene_panels.padj_threshold`/`lfc_threshold` as authoritative thresholds
  (explicit differing `de_comparison.consensus` thresholds yield an info warning
  and are recorded, not merged silently).
- **overview**: reads `gene_lookup/gene_consensus.tsv` when declared (fallback:
  per-model manifest-declared `de_comparison/de_consensus.tsv`), annotates
  robust/shared hits with `consensus_qualified` and per-model consensus
  evidence, and emits a `method_disagreement` finding for model-level
  `direction_conflict`/`method_disagreement` when no per-pair disagreement
  finding already exists for that gene/model. Findings expose consensus in
  evidence/deep links; manifest records consensus source/status and caveat.
- **contrast_meta**: reads manifest-declared per-model `de_consensus.tsv`,
  keeps primary-method `meta_score`/`rank` unchanged and adds additive
  consensus columns/counts (`consensus_status`, `consensus_direction`,
  `n_models_*` counts, `max_methods_agreeing`, `mean_methods_agreeing`) and
  summary consensus counters.

All consumer tables use explicit statuses/NA for unavailable/legacy consensus;
missing/skipped methods are never treated as agreement or zero, and
descriptive two-sample models never produce inferential consensus.
