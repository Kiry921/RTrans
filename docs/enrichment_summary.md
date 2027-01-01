# Multiple named GO/gene-set profiles and cross-model enrichment summaries (issue #85)

**Status:** opt-in (`steps.enrichment_summary`, default false; target
`enrichment_summary_all`).  The step consumes the normalized gene-set
collections written by `annotation_resources` (`sets/<id>.tsv.gz`, the same
cache read by `load_gene_set_collection()`) and active per-model
`modern_de.manifest.json` files.  It never parses raw GMT/GO annotation formats
itself and never scans result directories.

## Configuration

Declare a named, ordered list of collections/sets under
`enrichment_summary.sets`.  Built-in organism collections (`go_bp`, `go_cc`,
`go_mf`, `kegg`, `plant_reactome`, `mapman`, `wikipathways`, ...) and declared
`organism.custom_gene_sets` ids (including `GO.custom` from
`format: go_annotation`, issue #83) are accepted.  Duplicate ids, unknown ids,
empty `sets` lists and unknown models are rejected by
`enrichment_summary_config`; declaration order is preserved deterministically.

```yaml
steps:
  enrichment_summary: true      # opt-in; never enabled by presets

enrichment_summary:
  sets:
    - id: GO.custom             # declared custom_gene_sets / go_annotation id
      label: Curated GO
      models: [condition_a, condition_b]   # optional per-model subset
      top_terms: 30
      profile:
        ordering: clustered     # sorted | clustered
        pvalue_weighting: neg_log10_padj   # neg_log10_padj | none
        pvalue_floor: 1.0e-300
        cluster_jaccard_threshold: 0.25
    - id: kegg
      profile:
        ordering: sorted
  padj_threshold: 0.05
  lfc_threshold: 1.0
  min_ora_genes: 150
  ora_top_n: 300
  min_set_size: 5
  max_set_size: 500
  top_terms: 20
  excel: true
```

- `steps.enrichment_summary` is opt-in and defaults to false; presets never
  enable it.  Supplying the `enrichment_summary:` block enables the step, while
  an explicit `steps.enrichment_summary: false` disables it.
- Per-set `min_set_size`, `max_set_size`, `top_terms`, `label`, `models` and
  `profile` override the global defaults; the effective values are recorded in
  `analysis_plan.json` and the step manifest.
- `models` accepts configured model names or slugs; models outside the subset
  are listed explicitly as `skipped_model_not_selected` in `set_status.tsv`.

## How to add custom sets

Custom collections are declared once under `organism.custom_gene_sets` and
normalized by `annotation_resources` (see
[annotation_reproducibility.md](annotation_reproducibility.md) for `format:
gmt`, `format: term2gene` and `format: go_annotation` / `GO.custom`).  Then
reference their collection id in `enrichment_summary.sets`:

```yaml
organism:
  profile: custom
  code: myplant
  gene_sets: [GO.custom, kegg]
  custom_gene_sets:
    - id: GO.custom
      format: go_annotation
      annotation: inputs/myplant.go_annotation.tsv
      descriptions: inputs/myplant.go_descriptions.tsv
      release: "2026-01"

enrichment_summary:
  sets:
    - id: GO.custom
      label: Curated GO annotation
    - id: kegg
```

No separate parser is needed: the normalized cache (`term_id`, `term_name`,
`namespace`, `gene_id`) is shared with `modern_de` and `enrichplot_viz`.

## Statistical contract and profile definitions

- **DE input selection.**  For each configured model the step reads only the
  active `modern_de.manifest.json` and the inferential DE table it declares
  (registry priority order).  Descriptive two-sample
  `two_sample_log2fc_only` models have no inferential p-values and are
  reported explicitly as `descriptive_no_pvalues` (never assigned p-values).
  Strict significant genes are `padj < padj_threshold` and
  `|log2FC| >= lfc_threshold`; if fewer than `min_ora_genes` pass, the top
  `ora_top_n` genes by padj are used and that rule is recorded in the profile
  (`de_gene_selection`) and manifest.
- **Over-representation.**  One-sided hypergeometric survival
  `P(X >= overlap)` with `N` = model DE gene universe, `K` = mapped set size,
  `n` = selected DE genes, `k` = overlap.  BH FDR is computed within each
  model x set over finite p-values (never pooled across models or sets);
  `pvalue_up`/`pvalue_down` use the same background for directional subsets.
- **Counts, direction and consistency.**  `overlap = de_up + de_down` (all
  selected DE genes in the term); `overlap_fraction = overlap /
  n_genes_in_set`; term `direction` is `Up`, `Down`, `Mixed` (both signs) or
  explicit `NA`; `direction_conflict = TRUE` when both signs occur;
  `direction_consistency = (de_up - de_down) / (de_up + de_down)` (NA when no
  selected DE gene overlaps).  NA/missing values stay explicit `NA`.
- **P-value weighting (`weighted_logfc`).**  Genes in the mapped term with
  finite log2FC contribute `weight * log2FC` where
  `weight = -log10(max(padj, pvalue_floor))` for `pvalue_weighting:
  neg_log10_padj`, or `weight = 1` for `pvalue_weighting: none`;
  `weighted_logfc = sum(weight * log2FC) / sum(weight)`.  The formula, floor
  and mode are recorded per set and per row.
- **Profile ordering.**  `sorted` orders terms by `(padj, pvalue, term_id)`
  with NA last.  `clustered` builds deterministic connected components of
  terms linked when pairwise term-gene Jaccard similarity
  `|A ∩ B| / |A ∪ B| >= cluster_jaccard_threshold`; clusters are ordered by
  their best `(padj, pvalue, term_id)` term and terms inside a cluster use the
  same sort.  `profile_rank` reflects the requested order; `top_rank` always
  reflects significance order and drives `top_terms.tsv` (top `top_terms` per
  model x set).
- **Cross-model table.**  `cross_model_terms.tsv` carries `models`,
  `model_classes`, `methods`, `method_keys`, per-model directions and explicit
  `direction_consensus` (`consistent_up`, `consistent_down`, `single_model`,
  `conflict`, `partial_missing_direction`, `na`).  Models and methods are never
  collapsed silently: every row lists them, and a term whose direction differs
  across models (or is internally `Mixed`) is `conflict` with
  `direction_conflict=TRUE`.

## Outputs

All files live under `results/enrichment_summary/` and are listed with sizes
and SHA-256 in `enrichment_summary.manifest.json`:

- `enrichment_summary.tsv`: cross-model per term rows with collection
  id/label/source/file/SHA-256, source SHA-256, ID-mapping provenance,
  model/slug/model class/method, counts, overlap, direction/consistency,
  p/FDR, weighted log2FC, cluster/rank fields, status and reason.
- `top_terms.tsv`: top terms per model x set by significance order.
- `set_status.tsv`: one row per configured set x configured model, including
  explicit empty/unmatched/unavailable/descriptive/skipped statuses, size
  filter counts and collection/model statuses.
- `provenance.tsv`: collection id/kind/source/URL/release, normalized cache
  file and SHA-256 vs recorded SHA-256, source SHA-256, annotation manifest
  collection status, ID-mapping id/status/file/SHA-256, mapping fraction,
  source-gene mapped/unmapped counts, ID-space compatibility evidence and
  provenance status (`complete`, `partial`, `missing_manifest_entry`,
  `missing_annotation_manifest`, `checksum_mismatch`).
- `profile_index.tsv`: links each model x set to its separate profile
  artifacts and SHA-256.
- `direction_consistency.tsv`: per model x set aggregate direction/overlap
  summary with explicit top up/down terms.
- `cross_model_terms.tsv`: cross-model term consistency/conflict table.
- `profiles/<model_slug>/<set_id>/profile.tsv`: per-set expression profile in
  the requested sorted/clustered order (same schema as summary rows plus
  `pvalue_floor` and `de_gene_selection`).
- `profiles/<model_slug>/<set_id>/enrichment.tsv`: enrichplot-compatible
  columns (`ID`, `Description`, `GeneRatio`, `BgRatio`, `pvalue`, `p.adjust`,
  `qvalue`, `geneID`, `Count`) plus provenance/model/direction/rank columns;
  `qvalue` is explicit `NA` (not silently replaced by `p.adjust`).
- `profiles/<model_slug>/<set_id>/profile_genes.tsv`: per-term gene rows
  (log2FC, padj, weight, direction, selected-DE flag) in profile order.
- `enrichment_summary.xlsx` (unless `excel: false`): sheets `Summary`,
  `Top_Terms`, `Set_Status`, `Provenance`, `Direction_Consistency`,
  `Cross_Model_Terms`, `Profile_Index` and `Parameters` written with the
  shared `de_excel`/xlsxwriter helpers.
- `enrichment_summary.manifest.json`: status (`ok`/`partial`/`empty`),
  parameters/formulas, model DE inputs (method, table, SHA-256, selection
  rule), per-set collection hashes/statuses, warnings, files/file sizes/SHA-256
  and workbook status.

## Empty, unmatched and provenance rules

- A collection with no normalized cache file or a failed/skipped annotation
  manifest status is `unavailable`; a cache with zero term-gene rows is
  `empty_collection`; a cache whose genes do not intersect any selected model
  DE gene universe is `unmatched`; a set with no terms left after size bounds
  is `empty_after_filter`.  These are always recorded in `set_status.tsv`,
  `provenance.tsv` and the manifest; no rows or empty terms are substituted.
- Collection cache SHA-256 is recomputed and compared with
  `annotation.manifest.json`; a mismatch is recorded explicitly
  (`checksum_mismatch`) and the collection is not used.  Missing source hashes
  or manifest entries are explicit `partial`/`missing_*` provenance.
- ID spaces are not mixed: only the normalized cache `gene_id` space matched
  against model DE `gene_id` is used.  Zero overlap is reported as
  `unmatched`/`id_space_status=unmatched_no_genes_in_model_universe`, never
  treated as empty success.  ID-mapping projection provenance (mapping id,
  file, status, SHA-256, source/mapped fractions) is copied from
  `annotation.manifest.json` (`id_mapping_projection` source records and
  `id_mappings` metadata).

## Descriptive limits

Enrichment/profiles here are **descriptive summaries**, not independent
validation.  ORA p-values depend on the chosen DE threshold/selection rule,
the model's tested gene universe, annotation completeness and the explicit
collection; they are not causal statements and do not propagate GO hierarchy
(parent terms are not tested unless annotated explicitly).  BH adjustment is
per model x set and does not account for testing many sets/models jointly.
P-value weighted profiles and Jaccard clusters are deterministic descriptive
orderings, not statistical clustering or pathway activity estimates.  Custom
annotations/mappings remain experimental (see
[methods_and_limitations.md](methods_and_limitations.md)); validate them
before production use.  R/CI integration uses the same normalized cache and
clusterProfiler `enricher` equivalence checks on the server/CI where
available.
