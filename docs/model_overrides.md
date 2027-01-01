# Per-model configuration overrides (`model_overrides`, issue #92)

`model_overrides:` adds a controlled, validated way to set a small whitelist of
model-scoped analysis/report options differently for individual models. It is
intended for heterogeneous experiments whose models need different thresholds,
feature lists, gene-set collections or workbook options while sharing the same
inputs, samples, counts, resources and run-wide settings.

The mechanism is strictly opt-in and declarative: unknown model slugs, unknown
keys, non-overridable keys, wrong types/values and conflicting combinations are
rejected with actionable errors. Overrides never mutate the global config or
other models, and the effective per-model configuration plus canonical hashes,
diffs and applied overrides are recorded for auditability.

## Configuration syntax

```yaml
models:
  - name: M1c vs M1b
    slug: m1c_vs_m1b
  - name: Bone vs LN
    slug: bone_vs_ln

# Optional top-level sections use the normal global defaults (or profile
# defaults) unless overridden for a specific model:
modern_de:
  features: [deseq2, limma_voom, limma_trend, plots]
  gene_sets: [H]
de_comparison:
  padj_cutoff: 0.05
  lfc_cutoff: 1.0
de_excel:
  padj_threshold: 0.05
  lfc_threshold: 1.0
  top_n: [5000, 1000, 100, 50]

model_overrides:
  m1c_vs_m1b:
    modern_de:
      features: [deseq2, plots]
      gene_sets: H,go_bp
    de_comparison:
      padj_cutoff: 0.01
      lfc_cutoff: 0.5
      max_upset_intersections: 15
      consensus:
        enabled: true
        min_methods: 3
        padj_cutoff: 0.02
        lfc_cutoff: 0.25
    de_excel:
      top_n: [1000, 100]
      padj_threshold: 0.01
      lfc_threshold: 0.5
      max_genes: 2000
      max_formatted_cells: 20000
      compact_visuals: true
      compact_visuals_max_rows: 50
      compact_visuals_max_columns: 20
  bone_vs_ln:
    de_excel:
      padj_threshold: 0.1
      top_n: [500, 50]
```

Keys are model **slugs** (`models[].slug`), not model names. A model name used
as a key is rejected with a message pointing to the matching slug. A model
without an entry inherits the base/profile-derived effective configuration
unchanged while the run has `model_overrides:` configured (its provenance is
still recorded in the plan/manifests/reports).

## Whitelist (version 1)

Only the keys below can be overridden. The exact constraints are enforced both
by `workflow/schemas/config.schema.yaml` (`$defs.model_override`) and by
`workflow/scripts/model_overrides.py`; every leaf is validated with explicit
type/range/list checks.

| Key | Type / constraints | Consumer |
| --- | --- | --- |
| `modern_de.features` | non-empty list of unique feature names from the `modern_de` registry enum (`deseq2`, `limma_voom`, `limma_trend`, `edger_ql`, `fgsea`, `gsva`, `ssgsea`, `camera`, `fry`, `roast`, `kegga`, `goana`, `plots`) | `modern_de` DE/gene-set/plot rules and manifest |
| `modern_de.gene_sets` | non-empty comma-separated string or non-empty list of unique non-empty collection names | `modern_de` gene-set stage and manifest |
| `de_comparison.padj_cutoff` | finite number `> 0` and `<= 1` | `de_comparison` thresholds, HTML and manifest |
| `de_comparison.lfc_cutoff` | finite number `> 0` | `de_comparison` thresholds, HTML and manifest |
| `de_comparison.max_upset_intersections` | integer `>= 1` | `de_comparison` UpSet plot and manifest |
| `de_comparison.consensus.enabled` | boolean | `de_comparison` consensus tables and manifest |
| `de_comparison.consensus.min_methods` | integer `>= 1` | `de_comparison` consensus tables and manifest |
| `de_comparison.consensus.padj_cutoff` | finite number `> 0` and `<= 1` (defaults to effective `de_comparison.padj_cutoff`) | `de_comparison` consensus tables and manifest |
| `de_comparison.consensus.lfc_cutoff` | finite number `> 0` (defaults to effective `de_comparison.lfc_cutoff`) | `de_comparison` consensus tables and manifest |
| `de_excel.top_n` | non-empty list of unique positive integers (`>= 1`) | `de_excel` per-model workbook/manifest and joint workbook per-model options |
| `de_excel.padj_threshold` | finite number between `0` and `1` | `de_excel` per-model workbook/manifest and joint workbook per-model options |
| `de_excel.lfc_threshold` | finite number `>= 0` | `de_excel` per-model workbook/manifest and joint workbook per-model options |
| `de_excel.max_genes` | positive integer `>= 1` or `null` | `de_excel` per-model workbook/manifest and joint workbook per-model options |
| `de_excel.max_formatted_cells` | integer `>= 0` | `de_excel` per-model workbook/manifest and joint workbook per-model options |
| `de_excel.compact_visuals` | boolean | `de_excel` per-model workbook/manifest and joint workbook per-model options |
| `de_excel.compact_visuals_max_rows` | integer `>= 0` | `de_excel` per-model workbook/manifest and joint workbook per-model options |
| `de_excel.compact_visuals_max_columns` | integer `>= 0` | `de_excel` per-model workbook/manifest and joint workbook per-model options |

The whitelist version (`1`) and canonical whitelist SHA-256 are recorded in
the analysis plan, run manifest, model manifests and report parameters. Any
future whitelist/semantics change increments the version and changes the hash.

## Precedence

Resolution is explicit and deterministic:

1. **Base config** top-level section (`modern_de`, `de_comparison`,
   `de_excel`).
2. **Profile/registry defaults** for keys not set in the base config:
   - `modern_de.features` defaults to the historical registry default feature
     list; `modern_de.gene_sets` follows the organism profile rule in
     `analysis_plan.resolve_modern_gene_sets` (for non-MSigDB profiles the
     profile collections are used unless explicit non-`H` collections are set).
   - `de_comparison` defaults match `de_comparison.R`: `padj_cutoff=0.05`,
     `lfc_cutoff=1.0`, `max_upset_intersections=20`, consensus enabled,
     `consensus.min_methods=2`, consensus thresholds inherit the parent
     thresholds.
   - `de_excel` defaults match `de_excel_lib.constants`: `top_n=[5000, 1000,
     100, 50]`, `padj_threshold=0.05`, `lfc_threshold=1.0`, `max_genes=null`,
     `max_formatted_cells=35000`, `compact_visuals=false`,
     `compact_visuals_max_rows=100`, `compact_visuals_max_columns=50`.
3. **`model_overrides[<slug>]`** for the current model only.

The base config and other models are never modified; resolution works on deep
copies. Effective per-model values are passed to real consumers:
`modern_de` rules use per-model `features`/`gene_sets`; `de_comparison` receives
the effective per-model thresholds JSON and writes them to its outputs and
manifest; `de_excel` per-model and joint workbooks use effective per-model
options (joint ranking uses each method's model effective thresholds, while
joint Top-N sheets/top-level limits use the global `de_excel` options and the
joint manifest records both provenance and effective per-model options).

## Intentionally non-overridable keys

Everything outside the whitelist is rejected. In particular the following
categories are intentionally protected (dedicated error messages state the
reason):

- **Inputs / sample and count paths**: `species`, `organism`, `parameters_file`,
  `samples`, `annotations`, `analyses_groups`, `wgcna_groups`, `counts`,
  `merge_samples_separator`, `wikipathways`.
- **Run-wide execution / resources**: `resources`, `log_dir`, `results_dir`,
  `steps`, `preset`.
- **Model design**: `models`; model `formula`, `coefficient`, `contrast`,
  `reference_levels`, `paired` (edit `models[]`/top-level `paired` directly).
- **Cross-model and experiment-wide steps**: `cross_model`, `merged_models`,
  `qc`, `survival`, `time_course`, `batch_sensitivity`, `advanced_clustering`,
  `unwanted_variation`, `gene_families`, `gene_lookup`, `gene_panels`,
  `dashboard`, `overview`, `publication`, `run_manifest`, advanced-step blocks.
- **Global report/provenance settings**: `locale`, `ui`, `reports`,
  `reporting` (including redaction policy), `consistency`, `excel_reports`.
- **Non-whitelisted nested options** such as `de_excel.max_models` (joint
  multi-model limit), `de_excel.include_genes`, `de_excel.exclude_genes`,
  `de_excel.gene_order_file` and `de_excel.group_column` (gene selection/order
  and sample metadata affect per-model and joint workbooks consistently and/or
  reference protected file/sample inputs; configure them globally instead).

Global `de_excel.include_genes`/`exclude_genes`/`gene_order_file`/`group_column`
remain supported as top-level options and are not affected by per-model
overrides.

## Validation errors and warnings

Validation runs in `config_validation.py` before the generic JSON schema pass so
failures carry explicit paths/messages, while the schema independently rejects
the same unknown keys/types/ranges for direct schema callers
(`bin/check_static.py`). Examples of rejected inputs:

- `model_overrides` not a mapping, unknown model slug, or model name used
  instead of slug;
- unknown section/key or non-whitelisted nested key (the error lists allowed
  keys for that section);
- protected global/model-design/file/sample key (dedicated non-overridable
  reason);
- wrong types or ranges (string where list expected, duplicate/empty list,
  non-finite/out-of-range numbers, boolean where integer/number expected,
  unknown feature name, `consensus` not a mapping);
- list items that are empty/non-string/duplicated.

Non-fatal **warnings** are recorded in the validation report, analysis plan,
model manifests and report parameters (never silently dropped):

- `consensus_disabled_threshold_override`: `de_comparison.consensus.enabled`
  is false while consensus thresholds are overridden (recorded, no effect);
- `top_n_capped_by_max_genes`: effective `de_excel.top_n` entries exceed
  effective `max_genes` and will be capped (also recorded by the workbook);
- `padj_threshold_zero`: valid `de_excel.padj_threshold: 0` cannot be passed
  by any finite padj (`padj < 0` is impossible);
- `empty_model_override`: an explicit empty model override mapping has no
  effect.

Missing `model_overrides`, `null`, and an explicit empty mapping `{}` are all
valid **no-ops**: no metadata is added, the analysis plan/manifests/report
params remain byte-compatible with previous behaviour, and validation reports
the explicit empty/null state.

## Effective-config provenance and hash semantics

`workflow/scripts/model_overrides.py` resolves every configured model and
returns:

- `effective_config`: the full effective whitelisted configuration
  (`modern_de`, `de_comparison`, `de_excel` leaves resolved with
  base/profile/registry defaults plus overrides);
- `diff`: only whitelisted keys whose effective value differs from the
  base/profile-derived value, with `base` and `effective` values;
- `applied_overrides`: flat dotted whitelist keys explicitly declared for that
  model (recorded even when the value equals the base value);
- `changed_keys`: sorted `diff` keys;
- `effective_config_sha256`: SHA-256 of canonical JSON of `effective_config`
  (sorted keys, compact separators, UTF-8);
- `base_config_sha256`: SHA-256 of canonical JSON of the base/profile-derived
  effective config;
- `override_sha256`: SHA-256 of canonical normalized overrides (`null` when the
  model has no override entry);
- `provenance_sha256`: SHA-256 of canonical JSON
  `{whitelist_version, effective_config, applied_overrides}`.

Hashes are deterministic across mapping key order, override section/list
ordering where semantically irrelevant (features are normalized to registry
order; model list ordering does not affect per-model hashes) and
Windows/Linux checkouts. Changing an effective override value changes
`effective_config_sha256` and `provenance_sha256`; changing only a declaration
that equals the base value keeps `effective_config_sha256` but changes
`override_sha256`/`provenance_sha256`.

Where provenance is recorded (only when `model_overrides` is configured):

- **Analysis plan / `rtrans plan`**: top-level `model_overrides` with
  `whitelist_version`, `whitelist_sha256`, full `whitelist` key list and
  `models[<slug>]` entries containing the fields above. `plan_report_summary`
  embeds per-model metadata for model reports and the full model mapping for
  the summary report.
- **Per-model manifests**: `modern_de.manifest.json`,
  `de_comparison.manifest.json`, `de_excel.manifest.json` (per-model) contain
  `model_overrides`; `de_excel` joint manifest records the all-model summary and
  `effective_model_options` plus a `model_overrides_applied` info warning.
- **`run_manifest.json`**: top-level `model_overrides` summary and
  `analysis_plan.model_overrides`; the experiment fingerprint includes
  `model_overrides_sha256` when configured (in addition to the resolved config
  and plan hashes).
- **Report params**: model `report_params.json` records per-model
  `model_overrides`; `summary_report_params.json` records the all-model
  summary. Matching `workflow/scripts/report_params.py` validation accepts only
  structurally valid provenance objects (whitelisted keys, 64-hex hashes,
  version 1, consistent slugs) and omits the field when not configured.

Snakemake reruns are invalidated when overrides change because the rules' params
(`features`, `gene_sets`, effective thresholds/options JSON, override
provenance base64) change, and the config/plan hashes used by the run manifest
and report params change. `model_overrides.py` is declared as a script input
for the Python/plan/report/manifest rules so resolver changes also trigger
reruns.

## Limitations

- The whitelist is deliberately small in v1. Options that change global inputs,
  sample/count resources, step enablement, model design, cross-model semantics,
  locale/redaction or joint-workbook gene selection are not overridable per
  model.
- `de_comparison`/`modern_de` R scripts consume the effective values passed by
  the Snakemake rules (`--thresholds-b64`, `--features`, `--gene-sets`,
  `--model-overrides-b64`). Direct R CLI callers that omit the new optional
  arguments keep the previous defaults and produce manifests without the
  `model_overrides` field.
- Per-model overrides of `de_excel` thresholds affect per-model workbooks and
  each model's significance in joint workbook ranking; joint Top-N sheets,
  `max_genes`, `max_formatted_cells`, `max_models` and gene selection remain
  global by design and are recorded explicitly in the joint manifest/summary.
