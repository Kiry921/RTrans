# Conservative merged-model consensus tables (issue #82)

`merged_models` is an opt-in step that produces a deterministic, conservative
consensus DE table for a user-declared group of compatible inferential DE
models while preserving every member's estimate. It is modelled on George
RTrans 1.70 `Analyze.merged.models` / `Merged models` (`merging_method: min`),
implemented as a pure-Python workflow step (`workflow/scripts/merged_models.py`,
rule `merged_models`, target `merged_models_all`).

> **Interpretation caveat:** this is a conservative exploratory consensus
> across model specifications (covariates, subgroups, method choices), **NOT
> independent replication and NOT a formal p-value combination or
> meta-analysis**. Member models reuse the same samples/counts/contrast in many
> cases; agreement measures specification sensitivity, not external validity.
> Independent validation requires new samples/experiments or orthogonal assays.

## Configuration

`merged_models:` is a list of group entries. The step is opt-in: it is enabled
when a non-empty `merged_models:` list is configured (or `steps.merged_models:
true` together with the list). An explicit `steps.merged_models: false`
disables it even when the list is present. Without the list the plan reports a
clear `not_configured` skip reason; with `modern_de` disabled it reports
`missing_prerequisite`.

```yaml
merged_models:
  - id: drought_consensus
    merging_method: min       # default and only supported value in v1
    description: optional free-text note recorded in the manifest
    members:
      - model: drought_all_adj          # configured model slug (or exact name)
        method: deseq2_apeglm           # registry method key
      - model: drought_atlant_paired
        method: deseq2_apeglm
      - model: drought_levit_1_paired
        method: limma_voom

steps:
  merged_models: true         # optional; config block already enables it
```

Rules validated by the JSON schema, `config_validation.py`, and
`workflow/scripts/merged_models.py` (`normalize_merged_models_config`):

- Every entry requires a unique `id` matching `^[a-z0-9_]+$` and a non-empty
  `members` list; each member requires explicit non-empty `model` and `method`.
  Unknown keys, missing fields, duplicate ids and duplicate member
  `(model, method)` pairs are rejected.
- `merging_method` supports **only** `min`; any other value is rejected
  explicitly.
- `model` must resolve to a configured model (slug or exact name).
- `method` must exist in the canonical DE method registry
  (`workflow/scripts/de_method_registry.json`), be implemented and inferential
  with log2FC effect units. Supported methods include `deseq2_apeglm`,
  `deseq2_mle`, `limma_voom`, `limma_trend` and `edger_ql`; descriptive
  `two_sample_log2fc_only` is rejected explicitly.
- A group may contain members from the same model with different methods; member
  column keys are the model slug when each model appears once, or
  `<model_slug>__<method>` when the same model appears with multiple methods.

## Compatibility guards (before any merge)

Compatibility is computed from the active
`results/models/<slug>/modern/modern_de.manifest.json` files and declared DE
tables; member outputs are never modified. A group with failed required checks
is explicitly `incompatible` (or `unavailable` for missing inputs) and **no
`merged_de.tsv` is written**; the refusal and exact reasons are recorded in the
per-group manifest, aggregate manifest, summary row and warnings.

Required checks:

1. **Member model/manifest exists** and has an active `modern_de.manifest.json`
   with status `ok`.
2. **Inferential method/table declared and readable**: the requested registry
   table (e.g. `de_deseq2_apeglm.tsv`, `de_limma_voom.tsv`,
   `de_limma_trend.tsv`, `de_edger_ql.tsv`, or `de_deseq2_mle.tsv`) must be
   listed in manifest `files`, exist on disk with matching `file_sizes`, and
   contain the registry effect/pvalue/padj columns. Descriptive two-sample
   models are rejected explicitly.
3. **Manifest/table integrity:** if the manifest declares
   `gene_universe_hash`/`gene_universe_size`, they are recomputed from the
   table's unique `gene_id` values (`sha256`/`md5`, sorted unique IDs joined by
   `\n`) and must match; mismatches or changed table sizes are errors.
4. **Effect direction verified** from manifest metadata following
   `de_comparison.R` (`dc_direction_info`): `method` must not be descriptive;
   `effect_description` must be present; `contrast`/`deseq2_contrast` must be
   valid, mutually consistent (factor name or `make.names` equivalent plus
   identical numerator/denominator), `limma_effect` must match the contrast (or
   coefficient), and `deseq2_shrinkage.coefficient_sign` must be `1` or `-1`.
   Coefficient-only models are accepted only when `limma_effect` is consistent
   with `coefficient` and the identical effect definition is shared by all
   members.
5. **Contrast orientation compatible:** members must share the same contrast
   numerator/denominator orientation. Opposite orientation (e.g.
   `treatment vs control` vs `control vs treatment`) is refused explicitly
   (`opposite contrast orientation`). Different numerator/denominator levels,
   mixed contrast/coefficient metadata, or differing coefficient-based effect
   definitions are refused as ambiguous/incomparable contrasts. Factor names
   may differ across subgroup/covariate models when numerator/denominator match
   (recorded in the manifest).
6. **Same gene identifier space:** member manifests' declared `organism` codes
   (when present) must agree, and gene identifiers in member tables must use the
   same identifier class/prefix (Ensembl prefix such as `ENSG` vs `ENSMUSG`,
   TAIR `AT*G`, numeric, or compatible generic IDs). Mixed specialized/generic
   classes and differing Ensembl/TAIR prefixes are refused.
7. **Documented method comparability:** all members are registry inferential
   log2FC methods. Identical methods are `passed`; differing methods/families or
   mixed shrunken/unshrunken estimators are `caveat` (accepted with an explicit
   info warning, recorded `method_comparability` details and caveat note in the
   manifest). Mixed effect units or non-inferential/unsupported methods fail.

Recorded (non-gating) checks: design formula/columns/predictors/reference
levels, sample-set membership, tested-gene universe and manifest/table SHA-256
fingerprints are recorded per member and per pair. Design/sample differences are
expected for covariate/subgroup sensitivity and are reported explicitly rather
than hidden.

## Exact deterministic merge rule (`merging_method: min`)

For a compatible group:

1. **Gene set:** usable genes are unique, non-empty `gene_id` rows per member
   after dropping duplicate-gene rows (all rows for a duplicated gene ID are
   dropped and recorded) and invalid rows (empty `gene_id`, recorded count).
   The output gene set is the **intersection** of usable genes across all
   members. Union/intersection/dropped gene counts and dropped gene IDs (up to
   5000 with explicit truncation flag) are recorded in the manifest.
2. **Per-member values:** for each member `<member>`, columns
   `logFC_<member>` (registry `effect_column`, e.g. shrunken
   `log2FoldChange` for `deseq2_apeglm`, `logFC` for limma/edgeR),
   `pvalue_<member>` and `padj_<member>` are preserved verbatim (missing or
   non-finite tokens become explicit `NA`).
3. **Missing/non-finite member values:** if any member's `logFC`, `pvalue` or
   `padj` is missing/non-finite for a shared gene, `selected_logFC`,
   `selected_pvalue` and `selected_padj` are explicit `NA` and
   `merge_status = missing_value`. Missing values are **never** coerced to
   0/1 or silently ignored.
4. **Zero or conflicting sign:** if all member values are finite and any member
   `logFC == 0`, `selected_logFC = 0`, `selected_pvalue = 1`,
   `selected_padj = 1`, `merge_status = zero_lfc`. If member `logFC` signs
   disagree (at least one positive and one negative), `selected_logFC = 0`,
   `selected_pvalue = 1`, `selected_padj = 1`,
   `merge_status = sign_disagreement`.
5. **Same non-zero sign:** `selected_logFC` is the signed **smallest**
   `|logFC|`; `selected_pvalue` is the **largest** member `pvalue`;
   `selected_padj` is the **largest** member `padj`; `merge_status = same_sign`.
   The values are conservative (smallest effect magnitude and largest p/FDR)
   and may come from different members; the contributing members are recorded
   in `selected_logFC_member`, `selected_pvalue_member` and
   `selected_padj_member`.
6. **Ties and ordering:** values are computed deterministically; exact ties
   select the first member in configured member order (recorded in the
   `selected_*_member` columns). Output rows are sorted by `gene_id`; member
   columns follow configured member order.

## Outputs

- `results/merged_models/<id>/merged_de.tsv` — per-group merged table with
  columns: `gene_id`, `selected_logFC`, `selected_pvalue`, `selected_padj`,
  `merge_status`, `selected_logFC_member`, `selected_pvalue_member`,
  `selected_padj_member`, then `logFC_<member>`, `pvalue_<member>`,
  `padj_<member>` for each configured member. A group with incompatible
  compatibility checks does not write this file; an empty gene intersection
  writes a header-only table with status `empty`.
- `results/merged_models/<id>/merged_de.manifest.json` — per-group manifest with
  `status` (`ok`/`empty`/`incompatible`/`unavailable`/`error`),
  `merging_method`, `merge_rules`, `merge_status_legend`, `members` (including
  table/manifest paths, SHA-256, rows/usable genes, duplicate/invalid counts,
  method metadata), `compatibility` (overall status, every check,
  `method_comparability`, `contrast_orientation`, `gene_identifier_space`,
  member fingerprints, pair fingerprint comparisons), `compatibility_checks`,
  `compatibility_fingerprints`, `intersection` (union/intersection/dropped
  counts and IDs), `table_issue_counts`, `counts` (per-status and
  selected up/down/zero/missing counts), `inputs`/hashes, warnings and the
  interpretation caveat.
- `results/merged_models/merged_models_summary.tsv` — one row per configured
  group: `id`, `status`, `status_detail`, `merging_method`, `n_members`,
  `members`, intersection/dropped counts, per-status gene counts,
  `compatibility_status`, `compatibility_issues`, duplicate/invalid/missing
  value totals, `merged_de_path`, `manifest_path`.
- `results/merged_models/merged_models.manifest.json` — aggregate step manifest
  listing every generated file with sizes, group summaries/hashes, counts,
  `merge_rules`, caveat and warnings. It is a normal plan/check_results
  top-level manifest entry `(merged_models)`; warnings (compatibility refusals,
  unavailable members, method caveats, empty intersections) are ingested into
  `run_manifest.json` with the `merged_models_` prefix; the run manifest also
  includes a compact top-level `merged_models` summary (status, groups,
  merge rules and hashes) when the aggregate manifest exists.

## Discovery and CLI

- Snakemake: rule `merged_models` (`workflow/rules/merged_models.smk`), target
  `merged_models_all`, `steps.merged_models` flag. It depends on `modern_de`;
  `overview`/`reports`/`run_manifest` include it as an additive dependency when
  enabled. Member model outputs are never modified.
- CLI: `python workflow/scripts/merged_models.py --root . --results-dir results
  --config config/config.yaml --out-dir results/merged_models` (Snakemake also
  passes `--config-b64`/`--models-b64` for effective merged configs).
- Overview: when enabled, `overview_data.json` / `overview.manifest.json`
  include a `merged_models` block (status, manifest/summary source statuses,
  groups, caveat), a summary table in the static-fallback HTML, and
  `merged_models_group` findings per group with status/compatibility/counts.
  Member denominators and existing findings are unchanged; the caveat is added
  to overview caveats.
- `bin/check_results.py`: plan/`--config` mode expects and validates
  `merged_models/merged_models.manifest.json` (and all files declared by it,
  with stale-file detection); scan mode checks an existing `merged_models/`
  directory.

## Tests

`tests/test_merged_models.py` covers same-sign conservative merging, sign
disagreement, zero/negative values, missing/non-finite explicit handling,
identical models, tie handling, member intersection counts, duplicate/invalid
rows, supported registry methods, method-comparability caveats, config/schema
validation errors, compatibility refusals (identifier mismatch, unavailable
method table, opposite/ambiguous/unverified contrast, descriptive model),
planner/check_results/run_manifest/overview integration and CLI execution.
Existing static/docs/config-reference/analysis-plan drift tests are kept in
sync.
