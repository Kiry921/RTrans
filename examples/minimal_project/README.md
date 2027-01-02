# Minimal project example (issue #93)

Committed, offline, synthetic minimal project that validates and produces an
analysis plan without a legacy Excel workbook, optional configuration blocks or
network downloads.

## Files

| File | Purpose |
| --- | --- |
| `config.yaml` | minimal configuration: `species`, `results_dir`, `samples`, `counts`, `models` (+ optional `preset: minimal`) |
| `samples.tsv` | sample metadata (`Sample names`, `Condition`) |
| `counts.tsv` | tiny synthetic raw-count matrix (`gene_id` + four sample columns) |

All sample/gene identifiers and counts are synthetic placeholders (`SYN-`/
`SYN_`) and are not biological data.

## Minimal required contract

Required keys:

- `species` — organism name/KEGG code (`human`, `hsa`, `mouse`, ...); optional
  `organism` profile/alias overrides/resolves it.
- `results_dir` — output directory for results and `analysis_plan.json`.
- `samples` — sample metadata TSV with a `Sample names` column.
- `counts` — either a directory (`counts.dir` + `counts.suffix`) or a single
  matrix table (`counts.table`, shown here).
- `models` — non-empty list; each model requires `name` and `slug` and may
  declare explicit `formula`, `coefficient`, `contrast` and
  `reference_levels`.

Optional sections have safe defaults and may be omitted: `parameters_file`
(legacy Excel workbook), annotation pins (`organism.pins`), `annotations`,
`analyses_groups`, `wgcna_groups`, enrichment/gene-set settings, reports
(`reports`, `reporting`, `dashboard`, `overview`, `publication`, `de_excel`,
`run_manifest`), `steps`/`preset`, and all opt-in blocks (`wgcna`, `survival`,
`time_course`, `batch_sensitivity`, `advanced_clustering`,
`unwanted_variation`, `bias_diagnostics`, `merged_models`, `peaks_de`,
`paired`, `model_overrides`, ...).

Opt-in steps remain disabled (`disabled_by_config` / `not_configured` skip
reasons). Without `parameters_file`, legacy Excel-based steps (`prepare`, `de`,
legacy enrichment/profiles) are skipped with the explicit
`missing_legacy_parameters` reason instead of silently requiring the legacy
workbook; `modern_de` computes CPMs from raw counts.

## Validate and plan from the repository root

Paths in the committed example are relative to the repository root:

```bash
python bin/rtrans.py validate examples/minimal_project/config.yaml
python bin/rtrans.py validate examples/minimal_project/config.yaml --json
python bin/rtrans.py plan --config examples/minimal_project/config.yaml --stdout
```

The plan is deterministic and offline: `modern_de` and its stages are enabled
(plus the annotation resource when required), legacy Excel steps and opt-in
blocks are skipped with explicit reason codes, and no download is performed by
`validate`/`plan`.

To use this layout for your own study, copy `config.yaml`, `samples.tsv` and
`counts.tsv` into your project (for example `config/config.yaml`,
`config/samples.tsv`, `counts/counts.tsv`), adjust paths relative to the
project root and replace the synthetic data. `parameters_file` is only needed
if you explicitly want the legacy Excel-based `prepare`/`de` steps.

See [README.md](../../README.md), [docs/user_guide.md](../../docs/user_guide.md),
[docs/ru/user_guide.md](../../docs/ru/user_guide.md) and the generated
[configuration reference](../../docs/configuration_reference.md).
