# Large-dataset reporting mode (`large_dataset:`)

**Status:** implemented (issue #90). Opt-in reporting policy for large
studies. Bounds **reporting/display artifacts only** (Excel display sheets,
dashboard payloads, overview payloads, report status metadata) while canonical
counts/CPM matrices, DE inference, enrichment statistics and statistical DE
tables remain unchanged.

Implementation lives in `workflow/scripts/large_dataset.py` and is wired into
`analysis_plan.py`, `config_validation.py`, `step_registry.py`,
`de_excel_lib/workbook.py`, `dashboard.py`, `overview.py`, `run_manifest.py`
and `bin/check_results.py`.

## Configuration block

```yaml
large_dataset:
  mode: auto                # auto | always | never
  seed: 20260101            # deterministic downsampling seed
  thresholds:               # used only by mode: auto (non-negative integers; 0 disables)
    min_samples: 100
    min_genes: 30000
    min_input_bytes: 104857600   # 100 MiB
  caps:                     # applied only when the policy is active (>= 1)
    max_display_samples: 50
    max_table_rows: 500
    max_expression_genes: 2000
    max_volcano_points: 500
    max_heatmap_genes: 20
    max_findings: 100
    max_families_embedded: 500
    max_family_members_embedded: 5000
```

Omit the entire `large_dataset:` block for legacy behavior. Omit `mode` only
when the block is present: the default is `auto` with the safe defaults above.
`seed` must be a non-negative integer; thresholds must be non-negative
integers; caps must be positive integers (`>= 1`); unknown keys, wrong types
and `mode: auto` with all thresholds equal to `0` are rejected by schema and
`validate_workflow_config` (`large_dataset_config` check) with actionable
messages.

## Activation rules (deterministic)

| Configuration | Resolved state |
| --- | --- |
| no `large_dataset:` block | `configured=false`, `mode="never"`, `active=false`, `reason_code="not_configured"` |
| `mode: never` | `active=false`, `reason_code="mode_never"` |
| `mode: always` | `active=true`, `reason_code="mode_always"` (metrics/thresholds ignored) |
| `mode: auto` | `active=true` iff any configured threshold `> 0` is reached |

For `mode: auto` the activation boundary is **inclusive**:

* `n_samples >= thresholds.min_samples`
* `n_genes >= thresholds.min_genes`
* `n_input_bytes >= thresholds.min_input_bytes`

If one or more dimensions reach their threshold, `active=true` and
`reason_code="auto_threshold_reached"` with `triggered` listing every reached
dimension. Otherwise `active=false` with `reason_code="auto_below_thresholds"`
(or `auto_no_thresholds` when every threshold is `0`). A threshold of `0`
disables that dimension. Missing/unreadable inputs produce `null` metrics and
never trigger a threshold.

Measured metrics are recorded in the analysis plan (`large_dataset.metrics`)
and are defined exactly as follows:

* `n_samples`: number of non-empty data rows in the configured `samples` TSV
  (header excluded).
* `n_genes`: number of non-empty data rows (header excluded) in the first
  resolved count input file in sorted filename order; when `counts.table` is
  configured, that file is used.
* `n_input_bytes`: sum of file sizes of all resolved count input files
  (`counts.table` or every file in `counts.dir` ending with `counts.suffix`,
  sorted filename order).

These rules are deterministic for a fixed project tree and configuration; no
directory scans outside the configured count inputs are performed.

## Fixed reporting policy table

Every affected artifact is listed below. `statistics_unchanged = true` means
the artifact is a display/report rendering only; canonical counts, CPM
matrices, DE inference, enrichment statistics and DE statistical tables are
never modified. Each applied bound produces an explicit record with seed (for
downsampling), original vs shown sizes, omitted counts/items and a reason code.

| Artifact | Action when active | Caps used | Notes |
| --- | --- | --- | --- |
| `de_excel.Expression_CPM` | replace per-sample sheet with group summary when `group_column` is set; otherwise seeded sample downsampling + gene cap | `max_display_samples`, `max_expression_genes` | Per-sample omission is recorded explicitly; `Expression_group_CPM` carries descriptive group means/medians (no p-values) |
| `de_excel.Expression_log2CPM` | same as `Expression_CPM` | `max_display_samples`, `max_expression_genes` | NA/zero values stay explicit NA; no value is altered except column/row selection |
| `de_excel.Expression_group_CPM` | group mean/median descriptive summary | `max_expression_genes` | Supplement/replacement when `group_column` is configured |
| `de_excel.Expression_group_log2CPM` | group mean/median descriptive summary | `max_expression_genes` | No p-values or significance tests |
| `de_excel.CPM_profiles` | seeded per-model sample downsampling + gene cap | `max_display_samples`, `max_expression_genes` | Joint workbook display only; statistical sheets (`Top_*`, `LogFC_inferential`, `Padj_inferential`, `LogFC_descriptive`) are unchanged |
| `de_excel.log2CPM_profiles` | same as `CPM_profiles` | `max_display_samples`, `max_expression_genes` | Same bounded columns/genes |
| `de_excel.CPM_group_profiles` | group summary + gene cap | `max_expression_genes` | Descriptive group summary |
| `de_excel.log2CPM_group_profiles` | group summary + gene cap | `max_expression_genes` | Descriptive group summary |
| `de_excel.compact_visuals` | bounded rows/columns; omitted when group summaries replace per-sample sheets | `max_display_samples`, `max_expression_genes` | Off by default; omissions recorded explicitly |
| `dashboard.tables` | row truncation | `max_table_rows` | Effective cap is `min(configured max_table_rows, large_dataset cap)`; full TSV sources remain in `results/` |
| `dashboard.volcano` | deterministic even-stride point cap | `max_volcano_points` | DE statistics and loaded rows are unchanged |
| `dashboard.heatmap` | gene cap + seeded sample downsampling | `max_heatmap_genes`, `max_display_samples` | Heatmap matrix columns are limited with explicit seed/omitted sample IDs |
| `dashboard.geneset_tables` | row cap | `max_table_rows` | Preview rows capped by `min(configured max_geneset_heatmap_rows, cap)` |
| `overview.findings` | cap finding lists | `max_findings` | Top effects, method disagreement, family candidates and QC findings use `min(configured cap, max_findings)` |
| `overview.families_embedded` | cap embedded families | `max_families_embedded` | `family_summary.tsv` remains complete |
| `overview.family_members_embedded` | cap embedded members | `max_family_members_embedded` | `family_summary.tsv` remains complete |
| `reports.report_params` | metadata-only status | none | `analysis_plan` summary embedded in report params carries the resolved large-dataset state; report content is not recomputed |
| `run_manifest.summary` | metadata-only status + aggregated reporting records | none | `run_manifest.json` records the resolved state, per-manifest pointers and total record counts |

The mode-to-artifact mapping is exposed programmatically as `POLICY_TABLE` /
`policy_table()` in `workflow/scripts/large_dataset.py`; tests assert that every
artifact and cap key is covered.

## Guarantees: canonical statistics are unchanged

Large-dataset mode never changes:

* raw/canonical counts, normalized counts or CPM matrices in `results/`;
* DE inference (`modern_de`, legacy `de`), enrichment/gene-set statistics or
  statistical DE tables (including per-model/joint `Top_*`, `LogFC_*`,
  `Padj_*` sheets and all DE rows/columns/p-values);
* `de_excel` DE method sheets, `Methods`/`Models` metadata and manifest
  `methods`/`thresholds`/`ranking_counts`;
* full source TSV/HTML/JSON artifacts outside the bounded display payloads.

Only display/rendering artifacts listed in the policy table are bounded,
downsampled, truncated or omitted. When mode is `never` or `auto` is below
thresholds, workbook/display content is unchanged (for a configured but
inactive policy only the status metadata in manifests/plan/run_manifest is
added; without a `large_dataset:` block reporting outputs remain identical).

## Manifest and report visibility (never silent)

Resolved state (`configured`, `mode`, `active`, `reason_code`, `reason`,
`seed`, `thresholds`, `caps`, `metrics`, `threshold_checks`, `triggered`,
`policy_version`, `policy_doc`, `activation_rule`) is recorded in:

* `results/analysis_plan.json -> large_dataset` (plus `policy_table`);
* `results/run_manifest.json -> large_dataset` (with
  `reporting_manifests`, `reporting_records_total`, `reporting_summary`) and an
  info warning when a block is configured;
* per-model/joint `de_excel.manifest.json`, `dashboard.manifest.json` and
  `overview.manifest.json` when the policy is configured (`large_dataset`
  block; active mode adds records/effective caps);
* Excel `Summary` sheet (`large_dataset` status and one row per record when
  active);
* dashboard payload/HTML issues+caveats and overview payload/HTML caveats,
  limits and truncation notes when active;
* report parameter files via `analysis_plan` summary metadata.

Every bounded-artifact record has the shape:

```json
{
  "artifact": "de_excel.Expression_CPM",
  "action": "downsample | truncate | omit",
  "reason_code": "large_dataset_max_display_samples",
  "reason": "deterministic seeded subset capped at 50 of 200 items ...",
  "policy": "de_excel.Expression_CPM",
  "cap": 50,
  "seed": 20260101,
  "original": 200,
  "shown": 50,
  "omitted": 150,
  "omitted_ids": ["S151", "..."],
  "omitted_ids_total": 150,
  "omitted_ids_truncated": true
}
```

`omitted_ids` are capped at 100 identifiers per record with
`omitted_ids_total` and `omitted_ids_truncated` recording the full count so
manifests stay bounded; omitted counts are always exact. Downsampling derives
an independent deterministic RNG seed from `sha256("<seed>:<namespace>")`,
selects a uniform subset without replacement, and preserves the original
item order; the namespace identifies the artifact/model so every artifact has
a reproducible subset. `de_excel`/`dashboard`/`overview` record full item IDs
where available and source-file pointers (`full TSV remains in results/`) for
truncated display tables.

`bin/check_results.py` validates that, when the policy is configured, expected
reporting manifests (`de_excel`, `dashboard`, `overview`) and
`run_manifest.json` carry a `large_dataset` block whose `active`/`mode`/
`reason_code` match the analysis plan and that every record has
`artifact`/`action`/`reason_code`/`reason`/`original`/`shown`/`omitted` (plus
`seed` for downsampling and consistent omitted counts).

## Trade-offs and tuning

* **Auto thresholds:** defaults (100 samples, 30,000 genes, 100 MiB count
  input) are intentionally conservative and opt-in via the presence of the
  `large_dataset:` block. Lower thresholds for earlier bounding or raise them
  to keep full displays; setting a threshold to `0` disables that dimension.
* **Caps:** lower `max_display_samples`/`max_table_rows` for smaller
  workbooks/HTML; raising `max_expression_genes`/`max_findings` preserves more
  display rows at the cost of size. Caps should be tuned to the reporting
  medium (email/portal/workbook) rather than scientific thresholds.
* **Group summaries:** configuring `de_excel.group_column` gives a compact
  descriptive replacement for per-sample expression sheets; without a group
  column, per-sample sheets are shown for the seeded subset only.
* **Determinism:** changing `seed` changes which samples/genes appear in
  bounded display artifacts only. Use `mode: never` for full provenance or
  `mode: always` when a known-large study must always be bounded even before
  metrics are available (e.g. streaming inputs).
* **No silent fallbacks:** if a cap or omission record is present in a manifest,
  it is intentional and reproducible; full statistics remain in canonical
  result files. Unknown/malformed large-dataset config is a hard validation
  error, never ignored.

## Implementation and tests

* Module: `workflow/scripts/large_dataset.py`
  (`normalize_large_dataset_config`, `resolve_large_dataset_state`,
  `collect_dataset_metrics`, `downsample_items`, `truncate_items`,
  `make_record`, `large_dataset_manifest_block`, `POLICY_TABLE`).
* Wiring: `workflow/schemas/config.schema.yaml`, `config_validation.py`,
  `analysis_plan.py`, `step_registry.py`, `de_excel_lib/workbook.py`,
  `dashboard.py`, `overview.py`, `run_manifest.py`, `bin/check_results.py`.
* Tests: `tests/test_large_dataset.py` covers activation boundaries
  (below/at/above thresholds, auto/always/never), deterministic seeded
  downsampling, caps/truncation/omission records in manifests and visible
  summaries, unchanged DE statistics with large mode on vs off, default/never
  behavior, validation errors, policy-table coverage and `check_results`
  integration.
