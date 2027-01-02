# RTrans user guide

Language: English · Русский: [руководство пользователя](ru/user_guide.md)

Related documents: [README](../README.md) ·
[Configuration reference](configuration_reference.md) ·
[Methods and limitations](methods_and_limitations.md) ·
[Developer architecture](developer_architecture.md) ·
[Feasibility notes](feasibility/README.md) ·
[Metadata templates](../examples/metadata/README.md)

This guide is the practical English reference for configuring and running
RTrans. It covers requirements, inputs and metadata, configuration workflow,
targets, outputs, validation and troubleshooting. The generated
[configuration reference](configuration_reference.md) lists every schema key
with types, defaults and descriptions; the
[methods and limitations](methods_and_limitations.md) page documents scientific
assumptions and capability statuses. The Russian
[user guide](ru/user_guide.md) contains additional detailed Russian notes on
every step.

## 1. Requirements and installation

RTrans runs on Linux (Snakemake is not natively supported on Windows). Use
[micromamba](https://mamba.readthedocs.io/) or conda/mamba.

| Environment | Purpose | File |
| --- | --- | --- |
| Production | R 4.5 / edgeR 4.10.7 + limma 3.68.5 / Snakemake 9 workflow | `workflow/envs/rtrans.yaml` with explicit linux-64 lockfile `workflow/envs/rtrans.lock.linux-64.txt` |
| Bioconductor CI | pinned integration tests, DESeq2/apeglm, WGCNA, Quarto | `workflow/envs/rtrans-bioc-ci.yaml` |
| Offline e2e CI | minimal pinned environment for the offline `ci_smoke` fixture | `workflow/envs/rtrans-e2e-ci.yaml` |

```bash
# Reproducible environment from the explicit lockfile
micromamba create -y -p "$HOME/envs/rtrans" -f workflow/envs/rtrans.lock.linux-64.txt
python bin/check_env_lock.py
bash bin/postinstall-quarto-fix.sh "$HOME/envs/rtrans"
export PATH="$HOME/envs/rtrans/bin:$PATH"
```

`bin/check_env_lock.py` verifies that the environment specification and the
lockfile agree; CI also runs a lockfile-based offline e2e job. If access to
`bioconductor.org` is slow, create the environment from the specification with
`BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co` and rebuild the lockfile
only after an intentional dependency change. The supported edgeR/limma pair,
clean lockfile rebuild and baseline-refresh procedure are documented in
[docs/environment_upgrade.md](environment_upgrade.md) (#74). Python utilities require Python
3.12 with `pyyaml`, `openpyxl`, `pandas`, `jsonschema`, `xlsxwriter` (plus
`ruff`, `mypy`, `coverage` for local checks).

## 2. Configuration workflow

`config/config.yaml` is the single control point for the Snakemake DAG. The
repository ships an example already converted from
`examples/RTrans.parameters.xlsx` into `config/config.yaml` plus generated TSV
tables (`config/samples.tsv`, `config/params.tsv`, `config/annotations.tsv`,
`config/analyses_groups.tsv`).

### Golden path with `rtrans` commands (`init` -> `validate` -> `doctor` -> `plan --summary` -> `run`)

For a new minimal project, scaffold the layout and use the `rtrans` commands as
the primary path (issues #94/#96/#97/#98):

```bash
rtrans init my_study --non-interactive       # interactive prompts on a TTY without this flag
rtrans validate my_study/config.yaml
rtrans doctor my_study/config.yaml
rtrans plan --config my_study/config.yaml --summary
rtrans run --dry-run --project my_study --cores 1   # DAG validation only; no jobs
rtrans run --project my_study --cores 4             # default target `all`
```

`rtrans init <project-dir>` writes `config.yaml`, `samples.tsv`, placeholder
`counts/` files (or references existing inputs), and a short `README.md` with
the printed next commands. The generated config is minimal and human-readable:
it selects the organism profile, one model with an explicit
`formula`/`contrast` (or `coefficient`), `preset: minimal`, and explicit
`steps.*` flags enabling only `modern_de`; optional/legacy config blocks are
not emitted. The project is validated through the shared validator
(`config_validation.validate_workflow_config` / `analysis_plan.py`), not a
separate schema.

Interactive mode asks for organism, counts path/format, samples source or
template (`two_group` default, `paired`), and comparison/contrast prompts; use
`--non-interactive`/`--yes` for scripts and tests. Non-interactive flags
include `--organism`/`--species`, `--counts-dir`/`--counts-table` (and
`--counts-suffix`), `--samples`/`--sample-template`/`--template`,
`--model-name`/`--model-slug`, `--formula`, `--coefficient`, and
`--contrast FACTOR:NUMERATOR:DENOMINATOR` (or the
`--contrast-factor`/`--contrast-numerator`/`--contrast-denominator` flags).
Paths in the generated `config.yaml` are absolute so validate/plan/run work
from the RTrans checkout and from any working directory; run the commands from
the RTrans checkout root (or use `python bin/rtrans.py`).
Existing non-empty files are never overwritten without `--force` or an
interactive confirmation; existing directories with unrelated files are
handled without touching those files. Invalid organism profiles, bad
counts/sample paths, mismatched sample names/counts columns and conflicting
flags fail with actionable errors and exit code 1. Optional Excel template and
import (issue #95) are described below. Placeholder counts are explicitly
synthetic (not biological data) and must be
replaced before a real run. Everyday use goes through `rtrans`; Snakemake is
only needed for advanced/custom target selection or overrides.

`rtrans run` is the primary user-facing run entrypoint (issue #98). Without an
explicit target it runs the safe default `all`; `--project DIR` accepts an
`rtrans init` project (`DIR/config.yaml`) or an RTrans project copy
(`DIR/config/config.yaml`), equivalent to passing that config via
`--configfile`. Before execution it prints a concise resolved context
(organism/profile, input mode, models/steps summary, warnings, selected
target, cores and output locations); `--dry-run`/`-n` validates the DAG only
and clearly states that no jobs were executed. It never prompts interactively
(CI-safe; `--yes`/`--no-confirm` are accepted for scripts), and on failure it
points to logs/manifests and suggests `rtrans status`/`rtrans report`.
`--cores`, `--configfile`, `--profile`, `--organism`, raw Snakemake options
(`--snakemake-arg TOKEN` or after `--`) and explicit targets remain supported
for advanced/custom use; see `rtrans run --help` and [CLI reference](cli.md).
Snakemake is only the underlying engine for advanced/custom targets or direct
overrides.

### Optional Excel template and importer (issue #95)

Excel is recommended for manual entry when convenient, but it is only an
optional front-end: canonical `config.yaml` and `samples.tsv` remain the
reproducible source of truth for `rtrans validate`/`plan`/`run`, CI and
provenance. After import, edits to the workbook require re-import; Excel is
never a mandatory runtime input.

```bash
rtrans init --excel-template my_template.xlsx      # write a fresh template
rtrans init my_study --from-excel my_template.xlsx --json
rtrans validate my_study/config.yaml
```

The committed template `examples/templates/rtrans_project_template.xlsx`
contains `Experiment` (organism/species/results_dir/counts dir/table/suffix,
default formula/contrast, options, optional paired design rows), `Samples`
(sample columns/groups), `Models` (name, slug, formula, coefficient, contrast,
reference_levels, paired, correlation, safe model_overrides), optional
`Options` (allowed labels per Samples column) and a `README` instructions sheet.
It includes dropdown/data validation and stable headers; no macros, external
links or network access are used. The importer compiles the workbook into the
same canonical files and runs the shared validator/planner. Blocking problems
are reported at cell/row/column granularity (for example
`Samples!C14: missing sample name`) with exit code 1; `--json` emits structured
`diagnostics`. Merged cells, missing/duplicate/blank headers, missing sheets,
duplicate sample IDs or model names/slugs, unknown predictors/groups/columns,
empty required cells, invalid contrast/formula/boolean/options, formulas without
cached values and macros are rejected; external links are ignored with a
warning. Existing non-empty project files still require `--force` to overwrite.
`openpyxl` is an optional dependency imported lazily only for
`--excel-template`/`--from-excel`; install it separately when using Excel, and
note that non-Excel commands keep working without it.

Regenerate `config/` from an Excel parameter workbook:

```bash
python bin/rtrans-params-to-yaml.py examples/RTrans.parameters.xlsx --out-dir config
# Optionally choose an organism profile explicitly (default: resolved from species)
python bin/rtrans-params-to-yaml.py params.xlsx --out-dir config --species arabidopsis --organism arabidopsis
python bin/check_config.py config/config.yaml
```

Useful workbook features supported by the converter:

- **`Sample setup` auto-selection:** when `Models to Test` is `{auto}` or empty
  and predictor columns containing `_vs_` exist, only those columns are used
  as models; metadata columns are excluded. Without `_vs_` columns all
  predictor columns are selected as before. Explicit model lists are kept as
  given. The selection mode and lists are recorded in `consistency.model_selection`.
- **`Organism` sheet:** optional key–value overrides (`profile`, `code`,
  `ensembl.*`, `annotation_tsv`, `gene_sets`, ...) merged deeply into the
  selected profile from `workflow/organisms.yaml`. The template workbook is
  `examples/RTrans.parameters.organisms.xlsx`.
- **`Model design` sheet:** optional explicit model design columns `model`,
  `formula`, `coefficient`, `contrast` (or `contrast_factor`/`contrast_numerator`/
  `contrast_denominator`), `reference_levels`; comment rows start with `#`.
  Missing model names, duplicates, incomplete contrasts and simultaneous
  `coefficient` + `contrast` stop the converter with an explicit error.

The converter writes a `consistency` block into `config/config.yaml` with
SHA-256 hashes of the source workbook and generated TSV files (line endings
normalized) and a model `name+slug` signature. Snakefile startup and
`bin/check_config.py` fail on drift between the workbook, generated tables and
YAML, with instructions to re-run the converter. Model design fields
(`formula`, `coefficient`, `contrast`, `reference_levels`) may be edited in YAML
without breaking the model-list signature.

### Minimal project contract (issue #93)

A canonical minimal RTrans project needs only five top-level keys:

- `species` — organism name/KEGG code (e.g. `human`, `hsa`, `mouse`); optional
  `organism` profile/alias resolves from it or overrides it;
- `results_dir` — output directory for results and `analysis_plan.json`;
- `samples` — sample metadata TSV with a first `Sample names` column;
- `counts` — either a directory (`counts.dir` + `counts.suffix`) **or** a single
  count matrix (`counts.table`, first column `gene_id`); the two forms are
  alternatives;
- `models` — non-empty list; each item requires `name` and `slug` and may
  declare explicit `formula`, `coefficient`, `contrast` and
  `reference_levels` (recommended for non-trivial designs).

Every other section is optional with safe defaults: `parameters_file` (legacy
Excel parameter workbook), annotation pins (`organism.pins`,
`annotation_tsv_sha256`), `annotations`, `analyses_groups`, `wgcna_groups`,
enrichment/gene-set settings (`modern_de`, `wikipathways`,
`enrichment_summary`, `gene_families`, `gene_panels`, ...), reports
(`reports`, `reporting`, `dashboard`, `overview`, `publication`, `de_excel`,
`run_manifest`), `steps`/`preset` and all opt-in blocks (`wgcna`, `survival`,
`time_course`, `batch_sensitivity`, `advanced_clustering`,
`unwanted_variation`, `bias_diagnostics`, `merged_models`, `peaks_de`,
`paired`, `model_overrides`, ...). Opt-in steps remain disabled with explicit
skip-reason codes unless configured. When `parameters_file` is omitted, legacy
Excel-based steps (`prepare`, `de`, legacy enrichment/profiles/summaries) are
skipped with the explicit `missing_legacy_parameters` code rather than
silently requiring the workbook; `modern_de` computes CPMs from raw counts.

The committed synthetic example
[examples/minimal_project/config.yaml](../examples/minimal_project/config.yaml)
has no Excel workbook, no optional step blocks and needs no network access:

```bash
python bin/rtrans.py validate examples/minimal_project/config.yaml
python bin/rtrans.py validate examples/minimal_project/config.yaml --json
python bin/rtrans.py plan --config examples/minimal_project/config.yaml --stdout
```

Missing-field and unknown-key schema/validation errors list the minimal
required keys and optional sections directly; `--json` reports include a
machine-readable `minimal_contract` block. To start your own project copy the
example files, replace the synthetic data and adjust paths relative to the
project root (see
[examples/minimal_project/README.md](../examples/minimal_project/README.md)).
Full keys and defaults are in the
[configuration reference](configuration_reference.md).

### Overrides with `--configfile`

Snakemake recursively merges `--configfile` overrides with the base
`config/config.yaml`. RTrans classifies the effective configuration:

- **resource-only / execution override** (`results_dir`, `log_dir`, `resources`,
  `steps`, `reports`, ...): base `consistency` hashes are still enforced for
  the effective config.
- **replacement experiment override** (`species`, `organism`, `parameters_file`,
  `samples`, `models`, `annotations`, `analyses_groups`, `wgcna_groups`,
  `counts`, `merge_samples_separator`): base hashes are not inherited; if the
  override provides `consistency`, it is verified, otherwise hash checks are
  explicitly marked `waived` in the validation report and effective
  `samples`/models/TSV references are validated directly.

Check before running:

```bash
python bin/check_config.py config/config.yaml --configfile override.yaml
python bin/check_config.py config/config.yaml --configfile override.yaml --json
```

An intentional manual waiver requires
`consistency: {waived: true, reason: "..."}`; waiving without a reason is an
error. `workflow/schemas/config.schema.yaml` is strict: unknown keys at the top
level and in models/steps are rejected, and an explicitly named organism
profile must exist (there is no silent fallback to `species`).

### Per-model overrides (`model_overrides`, issue #92)

A top-level `model_overrides:` mapping keyed by model slug (`models[].slug`)
can override a small explicit whitelist of model-scoped analysis/report keys
for individual models without changing global inputs, samples, counts,
resources, step flags, model design or other models. Precedence is base config
-> profile/registry defaults -> `model_overrides[<slug>]`.

```yaml
model_overrides:
  m1c_vs_m1b:
    modern_de:
      features: [deseq2, plots]
      gene_sets: H,go_bp
    de_comparison:
      padj_cutoff: 0.01
      lfc_cutoff: 0.5
      consensus:
        enabled: true
        min_methods: 3
    de_excel:
      top_n: [1000, 100]
      padj_threshold: 0.05
      lfc_threshold: 0.5
      compact_visuals: true
  bone_vs_ln:
    de_excel:
      padj_threshold: 0.1
```

Unknown model slugs/keys, protected global/file/sample keys, wrong types or
out-of-range values and conflicting settings are rejected by
`config_validation.py`/the JSON schema with actionable messages. Missing,
`null` or `{}` `model_overrides` is an explicit no-op with unchanged defaults.
Effective per-model config, diff vs base/profile defaults, applied overrides,
canonical SHA-256 and whitelist version metadata are recorded in
`analysis_plan.json`/`rtrans plan`, per-model manifests (`modern_de`,
`de_comparison`, `de_excel`), `run_manifest.json` and report parameters; see
[model_overrides.md](model_overrides.md) for the exact whitelist, non-overridable
keys, conflict warnings and hash semantics.

### Configuration presets

Instead of listing every `steps.*` flag, `config/config.yaml` may select a named
`preset` (issue #48, expanded from `workflow/scripts/step_registry.py`):

- `minimal` — core analysis only: `modern_de` and its stages (plus legacy
  `prepare`/`de` where applicable and when optional `parameters_file` is
  configured; without it those legacy steps are skipped with
  `missing_legacy_parameters`); reporting, QC, exports and provenance are off.
- `core` — `minimal` plus legacy heatmaps/inDetails/KEGG visualization and
  summaries, `de_comparison`, `enrichplot_viz`, `qc`, `annotation_coverage`,
  `reports` and `run_manifest`.
- `full` — all non-opt-in steps: `core` plus `de_excel`, `cross_model`,
  `gene_lookup`, `dashboard`, `publication` and all legacy enrichment /
  expression-profile flags.

Resolution priority is explicit `steps.*` in the config, then `preset`, then
historical registry defaults: explicit flags always override the preset, and
opt-in modules (`wgcna`, `survival`, `time_course`, `batch_sensitivity`,
`advanced_clustering`) are never enabled by a
preset. `preset` may be `minimal`, `core`, `full` or omitted/`null`; configs
without a preset keep the previous defaults. For such configs the validation
report (`python bin/check_config.py config/config.yaml --json` or
`rtrans validate --json`) and `analysis_plan.json` include a migration report
(`migration` / `migration_report`) that lists implicitly default-enabled steps
(`default_enabled_steps`, `default_enabled_step_ids`) so they can be reviewed
before pinning a preset; the converter accepts
`python bin/rtrans-params-to-yaml.py --preset <name>` to write `preset:` plus
only explicit overrides. See the
[configuration reference](configuration_reference.md) for the `preset` and
`steps.*` keys.

### Unified analysis plan

`workflow/scripts/analysis_plan.py` builds an organism-aware plan
(`analysis_plan.json`, `schema_version: 1`) covering the resolved organism
profile, models, enabled/disabled steps, dependencies, inputs, resource
versions, expected outputs and skip reasons. The canonical runtime file is
`results/analysis_plan.json` written by the `analysis_plan` rule; the
converter also writes an informational snapshot `<out-dir>/analysis_plan.json`
next to `config.yaml` (not tracked in VCS, issue #38). Skip reason codes are
`not_applicable_for_organism`, `disabled_by_config`, `missing_prerequisite`,
`not_configured` (opt-in steps without their config block),
`missing_legacy_parameters` (legacy Excel steps without optional
`parameters_file`) and `not_required`.
The plan is used by Snakemake targets, `bin/check_results.py --config`,
Quarto report parameters and `workflow/scripts/run_manifest.py`. For pre-run
review use `rtrans plan --summary` (read-only Markdown view of the same plan;
see the CLI section below and [CLI reference](cli.md)).

### Unified `rtrans` CLI

The same configuration validation, planning, Snakemake launch, status/report
checks, cache inspection and run comparison are also available through one
wrapper, `python bin/rtrans.py <command>` (POSIX launcher: `bin/rtrans
<command>`). It delegates to the existing scripts/Snakemake and keeps the
quick-start commands above working unchanged.

Recommended golden path: `init -> validate -> doctor -> plan --summary ->
run --dry-run -> run`.

```bash
python bin/rtrans.py init my_study --non-interactive
python bin/rtrans.py validate my_study/config.yaml
python bin/rtrans.py doctor my_study/config.yaml --json
python bin/rtrans.py plan --config my_study/config.yaml --summary
python bin/rtrans.py run --dry-run --project my_study --cores 1
python bin/rtrans.py run --project my_study --cores 4
python bin/rtrans.py validate config/config.yaml
python bin/rtrans.py plan --config config/config.yaml --summary
python bin/rtrans.py doctor --config config/config.yaml --json
python bin/rtrans.py plan --config config/config.yaml --stdout
python bin/rtrans.py run --dry-run --cores 1
python bin/rtrans.py status --results results --json
python bin/rtrans.py report all --results results --config config/config.yaml
python bin/rtrans.py cache list --json
python bin/rtrans.py compare RUN_A RUN_B --out-dir compare_out
```

Commands are `init`, `validate`, `doctor`, `plan`, `run`, `status`, `report`,
`cache` and `compare`; `--json` prints one JSON document, exit codes are `0`
success, `1` validation/check failure, `2` incompatible runs in `compare` and
`127` missing Snakemake. `rtrans run` is the primary run entrypoint: default
target `all`, `--project DIR` for initialized/project configs, pre-run resolved
context (organism/input mode/steps/target/cores/outputs/warnings), dry-run DAG
validation only, non-interactive by default (`--yes`/`--no-confirm` accepted),
and failure hints to logs/manifests plus `rtrans status`/`rtrans report`; raw
Snakemake args and explicit targets remain available for advanced use.
`validate` diagnostics include file/location, offending
value, expected type/allowed values and a concrete hint; `doctor` is a
read-only preflight with blocking errors vs warnings (`--strict` makes warnings
fail) and never downloads, mutates files or launches Snakemake. Full options
and JSON contracts are documented in [CLI reference](cli.md); cache lifecycle
`list`/`info`/`prune` remains in `python bin/rtrans-cache.py` (see [cache
management](cache_management.md)).

#### Human-readable pre-run summary (`rtrans plan --summary`, issue #97)

`python bin/rtrans.py plan --config config/config.yaml --summary` (alias
`--format summary`) renders a deterministic, read-only Markdown overview of the
same resolved analysis plan for terminal review or pasting into an issue/run
log. It is a pure view over the `analysis_plan.py` output — no planning logic is
duplicated and no plan/results file is written unless `--out PATH` is given
explicitly (`--summary --out review.md` saves the exact stdout text). `--format
json` keeps the default full `analysis_plan.json` contract (file + stdout),
`--format yaml` prints/saves the plan as YAML without writing the default JSON
file; `--stdout`/`--out`/`--json` semantics remain unchanged for JSON.

The summary includes: resolved organism/profile and input mode (including
detected feature classes/annotation status), input paths and counts config,
dataset/sample counts, models with name/formula/coefficient/contrast/reference
levels/correlation, active `modern_de` features/methods and gene sets, the
large-dataset policy state/triggered thresholds/caps, `model_overrides`
provenance/effective changes/warnings, a full step table (`enabled`,
`disabled`, `opt-in (not configured)`) with flag source and explicit reason
code/details (skipped steps are never omitted), warnings (profile, migration,
input mode, large dataset, overrides), expected reports/HTML entry points,
workbooks, top-level/model manifests, resources and run manifest, and suggested
next commands.

Recommended pre-run checklist:

```bash
python bin/rtrans.py init my_study --non-interactive
python bin/rtrans.py validate my_study/config.yaml
python bin/rtrans.py doctor my_study/config.yaml
python bin/rtrans.py plan --config my_study/config.yaml --summary
python bin/rtrans.py run --dry-run --project my_study --cores 1
python bin/rtrans.py run --project my_study --cores N
```

For a project checked out as `config/config.yaml`, use `--config
config/config.yaml` instead of `--project my_study` / `--config
my_study/config.yaml`.

Review the summary and dry-run DAG before launching production runs; for
opt-in steps without a config block the summary shows `not_configured` with the
required config keys, and disabled steps show `disabled_by_config` with the
exact flag/source.

## 3. Inputs and metadata

### Sample table and counts

- `samples` points to a TSV table derived from `Sample setup` whose first
  column is `Sample names`; sample IDs must match counts columns and the
  literal column names referenced by model formulas/design fields.
- `counts.dir` + `counts.suffix` declare per-sample count files, or
  `counts.table` declares a single TSV (`gene_id` first column, then sample
  columns). The two forms are alternatives in the minimal contract (a
  non-empty `counts.table` makes `dir`/`suffix` optional).
- Strict validation rejects NA/NaN/Inf/negative/non-numeric counts, duplicate
  or empty `gene_id`, mismatched gene sets across per-sample files, and
  duplicate sample columns. NA values are never replaced by zero.
- `counts.fractional_policy` is `reject` by default (error listing affected
  values); `round` rounds explicitly and logs the policy, affected count and
  examples in manifests and logs.
- `merge_samples_separator` (default `,`; `""` or `null` disables splitting)
  defines compound sample names. A direct `<sample><suffix>` file takes
  precedence over merged parts consistently in the DAG, `modern_de`, QC and
  WGCNA.
- `counts.cache` (`auto` default, `"on"`, `"off"`) controls the shared validated
  raw-counts cache under `resources/cache/counts/`: `auto` is adaptive since
  issue #59 — inputs below `counts.cache_auto_max_bytes` (default 1 MiB =
  `1048576`; set `0` to disable the bypass) perform a direct validated read
  with `status="bypassed"` without fingerprinting/publication, while larger
  inputs read/publish the cache and fall back to direct validation with an
  explicit warning/status on a bad cache; `"on"` ignores the threshold and
  requires a valid cache (error instead of fallback); `"off"` performs direct
  validation only. YAML 1.1 parses unquoted `on`/`off` as booleans, so quote
  these values. Lifecycle commands
  (`python bin/rtrans-cache.py list|info|prune`, dry-run by default, TTL/size/
  entry LRU policies, atomic deletion, in-use lock protection) and
  `run_manifest.json` `cache_summary` footprint/hit-miss/`bypassed` counters
  are documented in `docs/cache_management.md`; use `"off"` for one-off
  single-consumer/disjoint workloads, `"on"` to force caching on small inputs,
  and keep `"auto"` for multi-model/QC/WGCNA runs and cross-run reuse.

### Organisms, annotations and gene sets

Organism profiles live in `workflow/organisms.yaml` (animals,
`arabidopsis`, `medicago`, `linum`, `amaranthus`, fungi, `yeast`, `custom`).
`organism` in `config.yaml` may be a profile key/alias or a mapping with
`profile:` plus overrides (e.g. custom `ensembl.url`, `kegg.code`, `gene_sets`).
Unknown explicit profiles are errors.

`annotations_all` builds `resources/annotation_cache/<code>/`:
`annotation.tsv` (gene IDs, symbol, description, biotype, Entrez),
`sets/<collection>.tsv.gz` TERM2GENE/TERM2NAME collections,
`organism_profile.json` and `annotation.manifest.json`. Sources include
Ensembl/Plants/Fungi or local/custom GTF, OrgDb, QuickGO, KEGG REST, Plant
Reactome, MapMan, WikiPathways and organism-specific resources; raw downloads
are cached in `_raw/`. Slow or unavailable sources get explicit
`skipped (...)`/`failed (...)` statuses, never silent zeros.

`annotation_coverage_all` creates `results/annotation_coverage/` with
collection coverage, identifier mapping counts, resource versions, an HTML
report and `annotation_coverage.manifest.json`. Unavailable sources keep
explicit statuses and `NA` metrics; an empty collection is reported as
`empty collection (0 pairs)`.

For custom gene sets and orthology mapping (experimental, issue #28), use
`organism.custom_gene_sets` (GMT or TERM2GENE TSV/CSV with column selection,
filters and optional `id_map`) and `organism.id_mappings` (`method: table` or
`method: diamond` with `query_fasta`/`subject_fasta`, `evalue`, `max_targets`,
`threads`, `mode`). Collections are written to
`resources/annotation_cache/<code>/sets/<id>.tsv.gz` and used by fgsea,
GSVA/ssGSEA and ORA. Validate external mappings and DIAMOND availability before
production use; missing mappings are reported explicitly.

Gene-to-GO annotation tables in the George RTrans format
(`gene<TAB>GO:0000001,GO:0000002` plus optional
`GO:0000001<TAB>description`) are supported through a `go_annotation` entry
(alias `gene_go`), normalized into the same TERM2GENE/TERM2NAME collection
cache (issue #83):

```yaml
organism:
  profile: custom
  code: myplant
  gene_sets: [GO.custom]
  custom_gene_sets:
    - id: GO.custom
      format: go_annotation
      annotation: inputs/myplant.go_annotation.tsv   # local path or URL
      descriptions: inputs/myplant.go_descriptions.tsv  # optional
      annotation_sha256: "<64 hex chars>"           # optional pins
      descriptions_sha256: "<64 hex chars>"
      namespace: GO                                 # default GO
      release: "2026-01"
      id_map: ref_to_target                         # optional projection
```

GO identifiers are validated (`GO:[0-9]{7}`), terms are trimmed/deduplicated,
malformed rows/empty genes/invalid IDs produce row-level warnings and explicit
counts, and missing descriptions fall back to the GO term ID. Local annotation
and description files are declared Snakemake inputs; source SHA-256 checksums,
mtimes, release, term/gene counts and mapped/unmapped gene counts are recorded
in `annotation.manifest.json`. See
[annotation reproducibility](annotation_reproducibility.md) for the full
contract, URL pins (`pins.urls.<id>` / `pins.urls."<id>:descriptions"`), ID
mapping behavior and ORA/background limitations (no GO ancestor propagation;
p-values depend on the custom annotation universe).

### Multiple named GO/gene-set profiles and cross-model enrichment summaries (issue #85)

For several named collections (built-in organism collections or declared
`custom_gene_sets`/`GO.custom` ids) across selected models, enable the opt-in
`enrichment_summary` step (default off) with an explicit ordered `sets` list:

```yaml
steps:
  enrichment_summary: true

enrichment_summary:
  sets:
    - id: GO.custom
      label: Curated GO
      models: [condition_a, condition_b]   # optional per-model subset
      profile:
        ordering: clustered                # sorted | clustered
        pvalue_weighting: neg_log10_padj   # neg_log10_padj | none
        pvalue_floor: 1.0e-300
        cluster_jaccard_threshold: 0.25
    - id: kegg
  padj_threshold: 0.05
  lfc_threshold: 1.0
  min_ora_genes: 150
  ora_top_n: 300
  min_set_size: 5
  max_set_size: 500
  top_terms: 20
  excel: true
```

Run `snakemake enrichment_summary_all --cores 1` (it is never enabled by
presets).  Duplicate/unknown collection ids, unknown models and empty `sets`
lists are rejected by config validation.  Outputs live under
`results/enrichment_summary/`: `enrichment_summary.tsv`, `top_terms.tsv`,
`set_status.tsv`, `provenance.tsv`, `profile_index.tsv`,
`direction_consistency.tsv`, `cross_model_terms.tsv`,
`profiles/<slug>/<set>/profile.tsv` (+ `enrichment.tsv`, `profile_genes.tsv`),
optional `enrichment_summary.xlsx` and `enrichment_summary.manifest.json`.
Every collection carries source/cache SHA-256 and ID-mapping provenance;
empty/unmatched sets, descriptive two-sample models and cross-model direction
conflicts are explicit.  Profiles are descriptive (ORA p-values depend on the
selected DE genes/universe/annotation; GO hierarchy is not propagated; Jaccard
clusters and p-value weights are descriptive orderings, not independent
validation or pathway activity estimates).  See
[enrichment_summary.md](enrichment_summary.md) for the full contract, formulas
and how to add custom sets.

Gene-family assignments are separate from functional gene sets: configure the
`gene_families:` block (`sources: auto` by default) to resolve external
family resources, or import your own table/GMT (`custom_table`) or
OrthoFinder/long/eggNOG-mapper orthogroup table (`import_orthogroups`).
`auto` selects HGNC Gene Groups for human (Ensembl paralogues can be added
explicitly via `sources`), Ensembl BioMart paralogue groups for other Ensembl
organisms, eggNOG/PFAM/MapMan for
Amaranthus, and no automatic source for custom/linum profiles (explicit import
is required). Raw downloads are cached under
`resources/annotation_cache/<code>/families/` with URL/release/date/SHA-256
provenance in `results/gene_families/gene_families.manifest.json`; the
normalized tables feed `gene_lookup` family cards and the unified overview.
See [overview and gene families](overview_and_gene_families.md) for sources,
config keys and limitations.

### Models and effects

`models` is a non-empty list of `{name, slug}` plus optional design fields:
`formula`, `coefficient`, `contrast`, `reference_levels`, `paired`. Slug values
must match `^[a-z0-9_]+$` and be unique. Simple single-predictor models may
derive the effect; models with multiple non-intercept coefficients (multi-term
formulas, 3+ level factors, interactions) require an explicit `coefficient` or
`contrast`. Contrasts are `{factor, numerator, denominator}` or a 3-item list,
with optional `reference_levels` mapping predictor to reference level.
Snakefile startup validates predictors against `samples`, constant predictors,
reference levels, full-rank design matrix and effect estimability; actual
design/effect metadata and the gene-universe hash are recorded in
`modern_de.manifest.json`.

DESeq2 applies `apeglm` shrinkage when the verified effect maps to a named
DESeq2 coefficient (`de_deseq2_apeglm.tsv`). Contrasts without an equivalent
single coefficient fall back to MLE log2 fold change (`de_deseq2_mle.tsv`),
recorded explicitly in `deseq2_shrinkage`; reports show the actual method, not
a false `apeglm` label.

## 4. Opt-in designs and metadata templates

Opt-in modules are active only with explicit metadata/config; without their
configuration block the plan reports `not_configured` and the step is not part
of `all`. Synthetic, self-contained onboarding examples live under
`examples/metadata/`:

| Design | Template | Required explicit metadata |
| --- | --- | --- |
| Paired / repeated measures | [`examples/metadata/paired/`](../examples/metadata/paired/) | `paired.subject_column` + non-empty subject IDs; model formula includes subject fixed effect |
| Irregular time-course | [`examples/metadata/time_course_irregular/`](../examples/metadata/time_course_irregular/) | `time_course.time_column` + `time_course.time_unit`; optional `timepoint_order` |
| Right-censored survival | [`examples/metadata/survival_right_censored/`](../examples/metadata/survival_right_censored/) | `survival.time_column`, `time_unit`, `event_column`, `event_codes`, `censor_codes` |

All IDs/groups/counts in the templates are synthetic (`SYN-...`) placeholders;
replace them with study data. Validate any template or custom config before
computing:

```bash
python bin/check_config.py examples/metadata/paired/config.yaml
python bin/check_config.py examples/metadata/time_course_irregular/config.yaml
python bin/check_config.py examples/metadata/survival_right_censored/config.yaml
python -m snakemake -n --configfile examples/metadata/paired/config.yaml --cores 1
```

### Correlation main-test mode (`modern_de.correlation`, opt-in)

For continuous/ranked phenotypes, `modern_de.correlation` enables an opt-in
`spearman`, `pearson` or `log_pearson` main test against a validated numeric
sample-table predictor with explicit `missing_policy: listwise`, `min_n`, BH
FDR and optional `log_pearson` pseudo-count/main-component additive/ratio
options.  Precomputed correlation TSVs require the strict `gene_id`, `r`, `p`
(+ optional `n`, `method`) schema; source hash/method are recorded.  Results
are written to `de_correlation.tsv` (`corr_r`, `p_value`, `padj`, `n`,
`method`) and never treated as log2FC.  See
[docs/correlation_test_mode.md](correlation_test_mode.md) for the full config
example, manifest fields, downstream behavior and interpretation limits
(correlation is not causation; continuous-predictor/linearity assumptions;
ties/missing data).

### Paired and repeated-measures (`paired:`)

```yaml
paired:
  subject_column: Subject       # required, non-empty IDs for all samples
  condition_column: Condition   # optional, for pair diagnostics
  design: auto                  # auto | paired | repeated_measures
  subject_effect: fixed         # only fixed is implemented
models:
- name: Condition
  slug: condition
  formula: "~ Subject + Condition"
  contrast: {factor: Condition, numerator: treatment, denominator: control}
  reference_levels: {Condition: control}
  paired: true
```

Subjects are categorical **fixed effects** (blocking) in the primary models;
random/mixed effects are not part of `modern_de` and `subject_effect` other than
`fixed` is rejected. An opt-in `robustness.correlated_subject_sensitivity: true`
path provides an explicitly labelled limma `duplicateCorrelation` +
correlated-block sensitivity diagnostic alongside fixed effects (with guards and
a documented different, population-level estimand). Paired contrasts estimate
within-subject effects; subject terms cannot be the tested coefficient/contrast. Unbalanced/missing
pairs are handled on complete predictor rows, duplicates in a subject ×
condition cell are preserved and flagged, and rank-deficient/non-estimable
designs fail explicitly. `paired: true` requires the subject column in the
formula; `paired: false` explicitly opts out. QC adds paired diagnostics
(`paired_design.tsv`, `paired_subjects.tsv`, `paired_confounding.tsv` and
warning codes); `modern_de` manifests record the paired block. Samples are
never silently dropped or aggregated; the inference is conditional on observed
subjects (not a population-level random-effects claim).

### Survival (`survival:`)

```yaml
survival:
  time_column: time_days
  time_unit: days                # days | weeks | months | years (no implicit conversion)
  event_column: event_status
  event_codes: [1]               # explicit event codes
  censor_codes: [0]              # explicit censor codes, disjoint from event_codes
  subject_column: Subject        # optional duplicate check
  group_column: Group            # optional pre-specified KM/log-rank group
  covariates: [Age]              # categorical covariates need reference_levels
  padj_cutoff: 0.05
  min_samples: 10
  min_events: 5
```

Event status is never inferred from follow-up duration or column names.
Invalid/conflicting records are listed in `survival_issues.tsv` and excluded
without imputation; too few valid samples/events is an explicit error. The
step fits per-gene right-censored Cox PH models on `log2(CPM + 1)` (CPM from
validated raw counts, prior count 1), reports HR/CI/Wald p/BH FDR, optional
pre-specified group Kaplan-Meier/log-rank tests, and PH diagnostics for top
genes. Continuous expression is not dichotomized. Assumptions and limits
(independent censoring, no competing risks/left truncation/time-varying
covariates, PH assumed, linear log-hazard, complete-case) are recorded in
`survival_methods.tsv`, HTML and manifest; see
[methods and limitations](methods_and_limitations.md#survival-analysis).
Outputs live in `results/survival/`.

### Time-course (`time_course:`)

```yaml
time_course:
  time_column: time_days
  time_unit: days                # hours | days | weeks | months | years
  timepoint_order: [0, 2, 11]    # optional strict order covering observed values
  subject_column: Subject        # optional; falls back explicitly to paired.subject_column
  subject_effect: fixed          # only fixed
  group_column: Group
  covariates: [Age, Batch]
  reference_levels: {Batch: B1, Group: control}
  hypotheses: [time_effect, group_by_time, within_subject_time_effect, timepoint_contrasts]
  trend_model: linear            # linear | spline
  spline_df: 3
```

Time values are finite numbers with an explicit unit (never inferred or
converted). Supported hypotheses: overall `time_effect`, `group_by_time`
differences vs a reference group, `within_subject_time_effect` with fixed
subject effects, and `timepoint_contrasts` vs the first ordered timepoint.
Models use OLS with partial t/F tests and BH FDR within each hypothesis family;
sparse/missing timepoints are flagged but not imputed, and invalid records are
excluded into `time_course_issues.tsv`. Outputs (tables, `time_course.html`
with inline SVG trajectories, manifest) live in `results/time_course/`.
Fixed subject effects do not replace random/mixed models; see
[methods and limitations](methods_and_limitations.md#time-course-analysis).

### Advanced sample clustering (`advanced_clustering:`)

Opt-in step controlled by `steps.advanced_clustering` (default `false`) and
an explicit `advanced_clustering:` block (issue #84). It reads the same
validated raw counts (`log2(CPM+1)`) and sample table read-only; default
QC/DE inference is unchanged.

```yaml
steps:
  advanced_clustering: true
advanced_clustering:
  distance_metric: pearson          # pearson | spearman | euclidean | manhattan | canberra | maximum
  gene_counts: [500, 1000, 2000]    # top-variable genes grid
  methods: [ward.D2, average, complete]
  bootstrap_replicates: 100
  seed: 1
  threads: 1
  min_cluster_size: 2
  k_range: [2, 6]
  k: null                           # manual override (integer >= 2) or null
  gene_count: null                  # manual override or null
  override_reason: null             # rationale recorded with manual overrides
  min_samples: 4
  subsets:
    - name: m1_control
      model: m1
      column: Condition
      values: [control]
```

Automatic selection evaluates the gene-count x method x k grid and maximizes
mean silhouette width with documented deterministic tie-breaks (silhouette
descending, smaller k, smaller effective gene count, smaller requested gene
count, configured method order). Manual `k`/`gene_count` overrides restrict
the grid, are recorded with `override_reason`, and stay explicit even when
`min_cluster_size` is violated. Bootstrap branch support (BP) is the fraction
of valid bootstrap dendrograms (genes resampled with replacement) containing
the original clade: it measures **cluster stability, not a p-value**.
Replicate `b` uses `set.seed(seed + (b - 1))`; results are deterministic across
reruns and `threads` values. Edge cases (too few samples, zero-variance genes,
constant/all-identical samples, singular distances, empty subsets) produce
explicit skipped/warning states in
`results/advanced_clustering/advanced_clustering_summary.tsv`,
`advanced_clustering_diagnostics.tsv` and
`advanced_clustering.manifest.json` instead of fabricated output. Outputs
include per-scope distance matrices, dendrograms (RDS/Newick/TSV branches),
bootstrap support, cluster assignments, MDS coordinates/plots, candidate
tables, methods, standalone HTML and manifest; no new R dependencies are
required. See [advanced_clustering.md](advanced_clustering.md) and
[methods and limitations](methods_and_limitations.md#advanced-sample-clustering-advanced_clustering).

### Bias diagnostics (`bias_diagnostics:`)

```yaml
steps:
  bias_diagnostics: true
bias_diagnostics:
  transcript_lengths:
    source: user_tsv          # or organism_annotation
    path: metadata/gene_transcript_lengths.tsv
    gene_column: gene_id
    length_column: transcript_length
  binning:
    n_bins: 10
    method: quantile
  logfc_adjustment:
    enabled: false            # opt-in exploratory branch
    strength: 1.0
    mode: fit                 # fit | force (forced_slope/forced_intercept)
    bad_fit_policy: ignore    # ignore | error
```

Requires an explicit gene-level transcript-length table (user TSV or organism
annotation cache table with unique genes and positive lengths). The step writes
`results/bias_diagnostics/` TSV tables, plots, `bias_diagnostics.html` and
`bias_diagnostics.manifest.json` (input annotation hash, binning rules,
sample/gene counts, warnings). Diagnostics are read-only and flag length/
expression associations and biological-group confounding. Optional
`logfc_adjustment` is exploratory, never recomputes p-values and writes ONLY
under `results/bias_diagnostics/transcript_length_adjusted/` with
`variant: transcript_length_adjusted`; default DE tables/counts are untouched.
See [docs/bias_diagnostics.md](bias_diagnostics.md).

### miRNA / small-RNA input mode (`input_type`, `mirna_mode`)

Small-RNA count matrices can be analysed with the organism-independent modern
DE stack by setting an explicit mode or relying on deterministic auto
detection (issue #91):

```yaml
input_type: mirna        # mrna | mirna (explicit); omit for auto detection
mirna_mode: auto         # auto | true | false (George-compatible alias)
mirna_detection:
  threshold: 0.7         # fraction >= threshold resolves miRNA
  ambiguous_min_fraction: 0.1
  minimum_features: 1
mirna_annotation:
  table:
    path: resources/mirna/mirbase_mature_precursor.tsv
  id_column: mirna_id
  type_column: mirna_type
  target_genes:           # optional target gene -> miRNA (label: gene -> miRNA)
    path: resources/mirna/targets.tsv
    direction: gene_to_mirna
```

- Resolved mode, source (`explicit`/`auto`), detection reason/thresholds and
  skipped mRNA-only resources are recorded in `analysis_plan.json`,
  `run_manifest.json`, report params, Excel manifests and overview/dashboard
  payloads.
- Auto detection inspects count feature IDs only (mature `hsa-miR-21-5p`/
  `mmu-miR-29b-3p`/`hsa-let-7a-5p`, pre-miRNA `hsa-mir-21`, pri-miRNA
  `hsa-pri-mir-21`) and never switches to miRNA merely because biomaRt/OrgDB/
  annotation resources are missing. For `species: other` an ambiguous fraction
  fails validation and requires an explicit mode; clear majorities warn.
- miRNA mode explicitly skips mRNA annotation/GO/pathway/gene-set/orthology/
  gene-family/panel/annotation-coverage resources (`not_applicable_for_input_mode`
  or `annotation_unavailable_in_mirna_mode`), leaves `gene_id` data columns
  unchanged, accepts miRBase-style/custom `mirna_annotation` tables (with
  SHA-256/release pins) and preserves mature/pre-miRNA/pri-miRNA IDs separately.
- Reports, Excel summaries, overview and dashboard use locale-aware
  `gene -> miRNA` labels and keep target-gene mappings (`gene -> miRNA`)
  distinct from direct miRNA annotation; target prediction/enrichment is out of
  scope. See [mirna_mode.md](mirna_mode.md).

## 5. Running the workflow

### Targets

Each step is a Snakemake rule with explicit inputs/outputs under `results/`.
Common targets:

| Target | What it runs |
| --- | --- |
| `all` | all enabled steps for the configured organism and flags |
| `prepare`, `de_all`, `enrichment_all`, `heatmaps_all`, `indetails_all`, `kegg_viz_all`, `profiles_all`, `summaries` | legacy steps (skipped for `legacy: false` organisms) |
| `annotations_all`, `annotation_coverage_all` | annotation cache/sets and coverage report |
| `modern_de_all`, `modern_de_design_all`, `modern_de_de_all`, `modern_de_genesets_all`, `modern_de_plots_all` | modern DE and independently restartable stages |
| `enrichplot_all` | modern ORA and enrichplot GSEA visualizations |
| `qc_all` | experimental QC and design diagnostics |
| `de_comparison_all`, `de_excel_all`, `de_excel_joint_all` | DE method comparison and Excel workbooks |
| `cross_model_all`, `gene_families_all`, `gene_lookup_all`, `dashboard_all`, `overview_all` | study-wide cross-model analysis, external gene-family sources, gene search/card, offline dashboard, unified `results/index.html` overview with findings |
| `merged_models_all` | opt-in conservative merged-model consensus tables for configured `merged_models:` groups (`results/merged_models/`; see [merged_models.md](merged_models.md)) |
| `peaks_de_all` | opt-in standalone peak-level DE and peak-to-gene aggregation for a configured `peaks_de:` block (`results/peaks_de/`; see [peaks_de.md](peaks_de.md)) |
| `reports_all`, `publication_all`, `run_manifest_all`, `analysis_plan` | Quarto reports, publication package, provenance/archive, analysis plan |
| `wgcna_all`, `survival_all`, `time_course_all`, `batch_sensitivity_all`, `advanced_clustering_all`, `bias_diagnostics_all` | optional/opt-in modules when configured |
| `benchmark_summary`, `benchmarks_all` | experimental benchmark aggregation (not part of `all`) |

Primary commands go through `rtrans run` (issue #98):

```bash
rtrans run --dry-run --cores 1                 # DAG validation only; no jobs
rtrans run --cores 8                           # default target `all`
rtrans run --project my_study --dry-run --cores 1
rtrans run --project my_study --cores 4
rtrans run --cores 4 modern_de_all             # explicit target (advanced/custom)
```

`rtrans run` prints the resolved context before launching (organism/profile,
input mode, models/steps summary, warnings, selected target, cores and output
locations), never prompts interactively (`--yes`/`--no-confirm` accepted for
scripts), forwards `--cores`, `--configfile`, `--profile`, `--organism` and raw
Snakemake options (`--snakemake-arg TOKEN` or after `--`), preserves Snakemake
exit codes, and on failure points to logs/manifests and suggests `rtrans
status`/`rtrans report`. `--project DIR` resolves `DIR/config.yaml` (rtrans
init layout) or `DIR/config/config.yaml` (project copy). See `rtrans run --help`
and the [CLI reference](cli.md).

Snakemake remains the underlying engine for advanced/custom use; the same
targets can be invoked directly when needed:

```bash
snakemake -n --cores 1                         # dry-run DAG
snakemake all --cores 8                        # everything enabled in config.yaml
snakemake modern_de_all --cores 4              # one target
snakemake gene_families_all --cores 1          # external gene-family cache + tables
snakemake overview_all --cores 1               # results/index.html + findings/family summary
snakemake all --until reports_all --cores 8    # everything up to reports
snakemake results/models/m1c_vs_m1b/de/de.manifest.json --cores 1
snakemake de_all --cores 4 --forcerun de
snakemake enrichment_all --cores 8 --rerun-triggers params
```

`--forcerun` restarts a specific rule; `--rerun-triggers params` reacts to
parameter changes; `--configfile` supplies overrides (see above). Rule threads
are an upper limit; actual parallelism is controlled by `--cores`. Override
resources via `--configfile` (nested `resources:` cannot be set with
`--config key=value` at the top level) and verify with
`python bin/check_config.py config/config.yaml --configfile override.yaml`.

### `modern_de` stages

`modern_de` is split into restartable stages that preserve the canonical
`results/models/<slug>/modern/modern_de.manifest.json` contract:

| Stage | Rule | Inputs | Canonical outputs |
| --- | --- | --- | --- |
| design/data | `modern_de_design` | samples, counts, annotation, legacy `CPMs.tsv`/`Startup.Data.rds` | design validation, `cpm_matrix.tsv`, `stages/modern_de_design.manifest.json`, hidden `.modern_de_stages/<slug>/design.rds` |
| DE methods | `modern_de_de` | design state | `de_deseq2_{apeglm,mle}.tsv`, `de_limma_voom.tsv`, `de_limma_trend.tsv`, `de_edger_ql.tsv`, `de_log2fc_only.tsv`, stage manifest |
| gene sets | `modern_de_genesets` | design + DE state, annotation | `fgsea_*.tsv`, `gsva_*.tsv`, `ssgsea_*.tsv`, stage manifest; opt-in `camera_*.tsv`, `fry_*.tsv`, `roast_*.tsv`, `kegga_*.tsv`, `goana_*.tsv` (#77; [correlation_aware_genesets.md](correlation_aware_genesets.md)) |
| plots | `modern_de_plots` | design + DE state | `plots/volcano_*`, `plots/ma_*`, `plots/log2fc_only.*`, stage manifest |
| manifest | `modern_de` | stage states/manifests | `modern_de.manifest.json` (with `stages`) |

Editing plot scripts reruns only plots + final manifest; editing DE scripts
reruns DE and downstream without recomputing design/CPM. The monolithic
`workflow/scripts/step_modern_de.R` remains a compatible CLI entry point using
the same stage functions.

### Reports parameters and reruns

Quarto report parameters are passed via tracked JSON files
(`results/models/<slug>/report/report_params.json` and
`results/reports/summary_report_params.json`, `schema_version: 1`), not long
base64 arguments. They contain root/results/model/organism and a map of step
manifests; Python (`workflow/scripts/report_params.py`) and the R Quarto
templates validate schema, slug, step keys and manifest paths. Only a short
`-P params_file:<path>` is passed to Quarto.

### Benchmarks (experimental, optional)

Expensive rules have Snakemake `benchmark:` files under `logs/benchmarks/` (not
`results/`). Summarize them with the optional target or script (not part of
`all`):

```bash
snakemake benchmark_summary --cores 1
python workflow/scripts/summarize_benchmarks.py \
  --benchmarks-dir logs/benchmarks \
  --out-dir logs/benchmarks/summary \
  --config config/config.yaml
```

The summary writes normalized/aggregated TSVs, a self-contained HTML report and
`benchmark_summary.manifest.json` with explicit `ok`/`partial`/`failed`/`empty`
statuses and `unattributable` job accounting. Reproducible fixture profiles (`descriptive`, `replicated`, `many_model`,
`representative`, plus `ci_smoke`) live in `benchmarks/`; see
`benchmarks/README.md`. Requested resource defaults, the issue #34
representative-workload calibration and measured baselines are documented there,
in `docs/validation/representative_workload_summary.md` and in the developer
architecture guide; measured values are observations, not default guarantees.
The legacy global `resources.mem_mb` key is deprecated and unused (removed from
generated configs; accepted for backward compatibility with a validation
warning); use per-step `resources.<step>_mem_mb` keys.

## 6. Outputs and step notes

All steps write canonical outputs under `results/` with manifests containing
`files` and `file_sizes`; `bin/check_results.py` verifies existence, sizes,
stale/foreign files and expected outputs from the analysis plan. Reports read
only manifest-declared files and show warnings for missing/changed artifacts.

```
results/
  index.html                                            # unified offline overview entry point
  analysis_plan.json
  Startup.Data.rds, CPMs.tsv, prepare.manifest.json     # legacy prepare
  models/<slug>/de/de_results.{tsv,rds}, de.manifest.json
  models/<slug>/modern/... (DE, fgsea, GSVA, plots, cpm_matrix.tsv)
  models/<slug>/modern/stages/modern_de_*.manifest.json
  models/<slug>/enrichplot/..., de_comparison/..., de_excel/de_excel.xlsx
  models/<slug>/report/model_report.html
  reports/summary_report.html
  de_excel/de_excel.xlsx, de_excel.manifest.json
  qc/... (qc_report.html, qc.manifest.json)
  annotation_coverage/... (annotation_coverage.html, *.manifest.json)
  cross_model/... (cross_model.html, cross_model.manifest.json)
  gene_families/... (gene_families.tsv, family_index.tsv, gene_families.manifest.json)
  gene_lookup/gene_lookup.html, gene_lookup.manifest.json, index TSV/JSON, gene_families.tsv
  dashboard/dashboard.html, dashboard_data.json, dashboard.manifest.json
  overview/... (overview.manifest.json, overview_data.json, findings.tsv/json, family_summary.tsv)
  publication/... (methods.md, methods.docx, references.bib, manifest)
  survival/..., time_course/..., batch_sensitivity/...
  bias_diagnostics/... (bias_diagnostics.manifest.json, bias_diagnostics.html,
    TSVs, plots/; optional transcript_length_adjusted/ branch)
  run_manifest.json, runs/<run_id>/..., runs/index.json
  wgcna/..., summaries/..., .modern_de_stages/
resources/
  annotation_cache/<code>/families/... (cached raw family sources + meta),
  annotation_cache/<code>/..., cache/counts/..., wikipathways/...
```

Key steps at a glance:

- **`qc` (`qc_all`, `steps.qc` default true):** advisory QC without removing or
  imputing samples. Outputs include library sizes, detected genes, PCA/MDS,
  sample correlations/clustering, metadata gaps, pairing/confounding
  diagnostics, design rank/estimability, unified `warning_summary.tsv`,
  `qc_thresholds.tsv`, plots, self-contained `qc_report.html` and manifest.
- **`bias_diagnostics` (issue #87, opt-in):** transcript-length and
  expression-level diagnostic tables, correlation/regression/bin summaries,
  plots, biological-group confounding warnings and manifest provenance; the
  optional exploratory transcript-length LogFC adjustment branch is isolated
  under `results/bias_diagnostics/transcript_length_adjusted/` and never
  modifies default DE tables or counts ([bias_diagnostics.md](bias_diagnostics.md)).
- **`de_comparison` (issue #16):** compares DESeq2 (apeglm or explicit MLE
  fallback), limma-voom and limma-trend on the same active manifest-declared
  effect. Outputs include method overview, pairwise correlations/disagreements,
  significant intersections/UpSet data, `de_comparison.html` and manifest.
  Agreement is **not independent validation** (RU: «согласие методов не
  является независимой валидацией»): all methods reuse the same counts,
  samples and design.
- **`de_excel` (issues #27/#86):** pure Python/xlsxwriter workbooks per model
  and jointly across models (`de_excel_all`, `de_excel_joint_all`). Per-model
  sheets include Summary, Methods, DE tables, Expression_CPM/log2CPM and
  Sample_metadata; the joint workbook includes Top-N sheets (configured by
  `de_excel.top_n`, default 5000/1000/100/50), Excluded_genes, separate
  `LogFC_inferential`/`Padj_inferential` and `LogFC_descriptive` sheets,
  expression profiles and metadata. Significance uses
  `padj < padj_threshold` and `|log2FC| >= lfc_threshold` for inferential
  methods only; two-sample descriptive models are explicitly
  `descriptive; no p-values` and never ranked. Missing values are explicit
  `NA`; limits/truncations and provenance are written to Summary/manifests.
  Optional `include_genes`/`exclude_genes`/`gene_order_file` custom selection
  and ordering, `group_column` descriptive group mean/median CPM/log2CPM sheets
  (no p-values, explicit NA policy) and off-by-default `compact_visuals`
  sparklines/micro-heatmaps with documented scales and safeguards are described
  in [docs/de_excel.md](de_excel.md).
- **`cross_model` (issue #17):** study-wide summary over active
  `modern_de.manifest.json` models. Inferential and descriptive models are
  kept separate; outputs include effect/geneset matrices, significant gene
  intersections, pairwise similarities/clusters, plots, warnings,
  `cross_model.html` and manifest. Comparability fingerprints (issue #39) for
  design, covariates, sample set and gene universe use a warn-and-retain policy:
  incomparable pairs are flagged and kept unless you filter `comparable == TRUE`.
- **`gene_lookup` (issue #19, expanded by #78/#79):** offline search/gene card
  across all active models. `results/gene_lookup/gene_lookup.html` plus
  `gene_lookup_data.json`, `gene_index.tsv`, `gene_aliases.tsv`, gene
  DE/expression/WGCNA/external-link tables and `gene_lookup.manifest.json`.
  Ambiguous symbols return candidate lists; unknown IDs give explicit
  `not found`; non-inferencial two-sample results stay marked descriptive (no
  fake p-values). Issue #79 adds documented structured/faceted queries
  (`model:`, `method:`, `padj<0.05`, `|log2FC|>=1`, `direction:`,
  `family:`, `family_source:`, `orthogroup:`, `panel:`, `consensus:` with
  quoted values, escapes, AND default and uppercase `OR`), bulk pasted/uploaded
  gene lists with mapped/unmapped/ambiguous/duplicate table and
  `gene_lookup_bulk_results.tsv`, explicit result/bulk/selection caps shown in
  the UI and `gene_lookup.manifest.json`, deep links
  (`?gene=`, `?q=`, `?query=`, `?panel=`, `?family=`, `?orthogroup=`,
  `?model=`, ...), row checkboxes with selected-gene TSV/ID exports and a
  reproducible `bin/rtrans-gene-panel --genes-file` command. When
  `gene_families` ran, gene cards also show a **Gene families** section with
  membership per source and links to the family anchors in `../index.html`,
  and `gene_families.tsv` is exported. See
  [gene search](gene_search.md) for the exact grammar, semantics, caps and URL
  contract.
- **`merged_models` (issue #82, opt-in via `merged_models:` config or
  `steps.merged_models`):** builds conservative consensus tables across a
  declarative group of compatible inferential models/methods while preserving
  every member's estimate. Each entry declares a unique `id`, optional
  `merging_method: min` (only supported value), and explicit member `model` +
  `method` sources (configured model slug/name; registry inferential method such
  as `deseq2_apeglm`, `deseq2_mle`, `limma_voom`, `limma_trend`, `edger_ql`;
  descriptive `two_sample_log2fc_only` is refused). Compatibility is checked
  before merging (manifest-declared readable tables, manifest/table integrity,
  verified effect direction, same contrast numerator/denominator orientation,
  same gene identifier space, documented method comparability); opposite or
  ambiguous contrasts and identifier mismatches are refused explicitly and no
  merged table is written for that group. For shared genes: same non-zero sign
  selects the signed smallest `|logFC|` and largest p-value/FDR; opposite signs
  or zero give `selected_logFC = 0` and p/FDR = 1; missing/non-finite values stay
  explicit `NA` (never coerced). Outputs are
  `results/merged_models/<id>/merged_de.tsv`, per-group
  `merged_de.manifest.json`, `results/merged_models/merged_models_summary.tsv`
  and `results/merged_models/merged_models.manifest.json`; the overview adds a
  summary table/findings and `run_manifest` ingests warnings. **This is a
  conservative exploratory consensus, not independent replication and not a
  formal p-value combination/meta-analysis**; see
  [merged_models.md](merged_models.md).
- **`peaks_de` (issue #89, opt-in via `peaks_de:` config or
  `steps.peaks_de`):** standalone ATAC/ChIP-like peak level analysis accepting
  a validated peak abundance table (explicit coordinate columns or peak IDs
  carrying coordinates; `coordinate_system` one_based/bed) and a genome GTF.
  Peaks are mapped with strand-aware promoter/gene-body overlap rules
  (`overlap_mode`, `promoter_upstream`/`promoter_downstream`, `strand_rule`,
  `multi_gene_peak`, chromosome normalization/strict mismatch reporting);
  unmapped, multi-gene, overlapping/nested, antisense and nested peak-gene
  cases are reported in mapping tables/manifests, never silently dropped.
  Peak-level DE uses configured samples/models (`de_engine: r_bioc` with
  limma-voom/edgeR QL/optional DESeq2 on integer counts, recorded versions, or
  the explicitly selected local two-group Welch engine `de_engine:
  local_welch`). Multiple peaks per gene are aggregated deterministically
  (`most_significant`, `max_abs_logfc`, `average_logfc`; exact tie rules and
  up/down counts/subsets recorded). Both `by_peaks` and `by_genes` enrichment
  input tables are written with count/direction consistency recorded; outputs
  are isolated under `results/peaks_de/`. See [peaks_de.md](peaks_de.md).
- **`gene_families` (issue #60, `steps.gene_families` default true):** resolves
  external gene-family resources with caching and provenance (HGNC Gene Groups
  for human, Ensembl BioMart paralogues for Ensembl organisms, eggNOG/PFAM/
  MapMan for Amaranthus, optional custom family TSV/GMT and orthogroup import)
  into `results/gene_families/`; reports consume only the normalized tables.
- **`overview` (issue #61, `steps.overview` default true, target
  `overview_all`):** generates the unified offline entry point
  `results/index.html` plus `results/overview/` (`overview_data.json`,
  `findings.tsv/json`, `family_summary.tsv`, `overview.manifest.json`). It
  aggregates biological findings (shared/robust hits, top effects, method
  disagreements, family candidates; inferential models only) and QC/data
  findings, provides a gene-family browser (source switcher, family cards,
  links to gene cards and a filtered `gene_lookup.html?query=family_source:...
  family:...` view; model-specific findings link with `gene` + `model`) and
  links to every existing detailed report. Thresholds and caps live under
  `overview:`; all truncation is recorded in the manifest. See [overview and
  gene families](overview_and_gene_families.md).
- **`dashboard` (issue #18):** self-contained offline HTML/JS with searchable
  tables, linked model/method selection, volcano/heatmap controls, static
  `<noscript>` fallback and explicit caps/truncation recorded in
  `dashboard_data.json` and manifest.
- **`run_manifest` (issue #12):** writes `results/run_manifest.json` and an
  archive `results/runs/<run_id>/` (`run_manifest.json`,
  `resolved_config.json`, `analysis_plan.json`, environment lock snapshot),
  `runs/index.json`, `runs/active_run.json`. Tracks config/plan/inputs/code/env
  fingerprint, git state, runtime/package versions, annotation versions,
  artifact SHA-256 and sizes, timings, warnings/fallbacks and validation report.
  Resume/new modes are explicit; unavailable git/R info is recorded as
  `unavailable`, never invented.
- **`rtrans compare` (issue #20):** `bin/rtrans.py compare RUN_A RUN_B`
  (or `python bin/rtrans.py compare ...`; POSIX launcher `bin/rtrans`)
  compares two runs by config, samples, inputs, design, software, resources,
  artifacts, warnings, timings and effects. It writes `compare_report.json`,
  TSV exports, self-contained HTML and manifest. Exit codes: `0` compatible,
  `2` incompatible (`--allow-incompatible` returns 0 while report stays
  `incompatible`), `1` usage/IO/validation error. Run archives do not contain
  result tables; supply result snapshots via `--results-a`/`--results-b`.
- **`publication` (issue #21):** generates editable `methods.md`/`methods.docx`,
  `software_versions.tsv`, `references.bib` (only for actually used tools) and
  supplementary tables from manifests/run facts. Skipped/failed/fallback
  analyses are listed explicitly and never described as performed.
- **`wgcna`:** enabled by `steps.wgcna` and a `wgcna_groups` feature table;
  works for legacy organisms (`CPMs.tsv`) and non-legacy organisms (validated
  raw counts/cache + annotation).

## 7. Validation and troubleshooting

Always validate configuration, results and provenance. Recommended preflight
sequence before a long run: `init -> validate -> doctor -> plan --summary ->
run --dry-run -> run`.

```bash
# 1-4. Actionable config validation + read-only environment/input doctor
python bin/rtrans.py validate config/config.yaml --json
python bin/rtrans.py doctor --config config/config.yaml --json
python bin/rtrans.py doctor --config config/config.yaml --strict  # warnings fail
python bin/rtrans.py plan --config config/config.yaml --summary
python bin/rtrans.py plan --config config/config.yaml --stdout
python bin/rtrans.py run --dry-run --cores 1

# Or for an initialized project directory:
python bin/rtrans.py validate my_study/config.yaml
python bin/rtrans.py doctor my_study/config.yaml
python bin/rtrans.py plan --config my_study/config.yaml --summary
python bin/rtrans.py run --dry-run --project my_study --cores 1
python bin/rtrans.py run --project my_study --cores 4

python bin/check_results.py --results results --config config/config.yaml
python bin/check_run.py --results results
python bin/check_run.py --results results --list-runs
python bin/check_run.py --results results --check-extras --json
```

Validation errors report the file/table location (row/column/cell where
applicable), offending value, expected type/allowed values and a suggested
fix. `rtrans doctor` checks environment (Python/R/Snakemake executables and
required packages), counts inputs and sample-column alignment, samples/metadata
files, model predictor columns (missing/constant/NA predictors), duplicate IDs,
annotation/opt-in input files and results-directory writability. Its `--json`
report has stable fields `ok`, `command`, `strict`, `read_only`, `checks`
(with `category`/`status`/`detail`/`hint`), `errors`, `warnings`,
`error_count`/`warning_count` and `summary`; blocking errors return exit code
`1`, warnings-only returns `0` (or `1` with `--strict`). Doctor never
downloads, modifies project files or launches Snakemake. When `rtrans run`
fails it preserves the Snakemake exit code, points to the step logs,
`.snakemake/log`, `analysis_plan.json` and `run_manifest.json`, and suggests
`rtrans status --results <dir>` / `rtrans report all --results <dir>`.

For a single run archive and optional RO-Crate 1.1 export:

```bash
python bin/check_run.py --results results --run-id <run_id>
python bin/check_run.py --results results --export-rocrate ro-crate
```

Common problems and explicit contracts:

- **Config drift:** if the Excel workbook or generated TSV changes after
  conversion, re-run `bin/rtrans-params-to-yaml.py`; or use an explicit
  replacement-experiment override with its own `consistency` block. Use
  `consistency.waived: true` + `reason` only intentionally.
- **Missing prerequisite:** steps such as `gene_lookup`, `cross_model`,
  `de_comparison`, `de_excel`, `enrichplot_viz` require `modern_de`; without it
  they are skipped with `missing_prerequisite`.
- **Gene-family sources unavailable:** `gene_families` with no automatic
  external source for the organism (for example `linum`/`custom`) or a network
  failure records an explicit `unavailable`/`error` source status and warning;
  it never aborts the run or fabricates families. Provide
  `gene_families.custom_table` (TSV/GMT) or `gene_families.import_orthogroups`
  (OrthoFinder/long/eggNOG-mapper TSV) to add families for such organisms.
- **Ambiguous effect / rank deficiency:** for multi-coefficient models specify
  `coefficient` or `contrast` and `reference_levels`; check
  `results/qc/design_rank.tsv` / `warning_summary.tsv` for aliasing or
  non-estimable effects.
- **Counts errors:** fix non-numeric/negative/NA/duplicate/mismatched gene
  values or choose `counts.fractional_policy: round` explicitly; never rely on
  silent zero-fill.
- **Descriptive two-sample models:** have log2FC only, no p-values; they are
  excluded from inferential ranking/volcano and marked `descriptive`.
- **Cache warnings/lifecycle:** `counts.cache: auto` bypasses the cache for
  inputs below `counts.cache_auto_max_bytes` (default 1 MiB, reported as
  `status="bypassed"` + `auto_policy`) and otherwise falls back with explicit
  `counts_cache` status/warning; use `"off"` for one-off/disjoint runs (or
  larger disjoint workloads), `"on"` to force caching and fail hard on cache
  problems, or `cache_auto_max_bytes: 0` to restore always-use-cache in
  `auto`.
- **Metadata errors (opt-in):** missing required columns/codes, conflicting
  event-time/censoring codes, unknown time units, duplicate subject ×
  timepoint/condition cells or missing reference levels are explicit errors or
  warnings; review `*_issues.tsv` and warnings before interpretation.
- **Network/resource issues:** annotation downloads use retries/cache;
  unavailable sources are recorded as `skipped (...)` not zeros. Check
  `benchmarks/README.md` for resource overrides and slow-mirror notes.
- **Quarto:** run `bash bin/postinstall-quarto-fix.sh <env-prefix>` if Quarto
  utilities are mis-laid out after environment creation.

## 8. Tests, CI and development

Local checks used by CI:

```bash
python -m unittest discover -s tests -p "test_*.py" -v
python -m ruff check .
python -m mypy
python bin/check_static.py
python bin/gen_config_reference.py --check
python bin/check_docs.py
```

R integration tests (`tests/test_*.R`) require R/Rscript and, for full
Bioconductor/Quarto integration, the pinned `workflow/envs/rtrans-bioc-ci.yaml`
environment; commands and CI job details are in
[developer architecture](developer_architecture.md). The offline e2e fixture
uses `workflow/envs/rtrans-e2e-ci.yaml` and the `ci_smoke` profile.

## 9. Feasibility-only modules (issues #25 and #26)

Issues #25 (alternative splicing) and #26 (multi-omics integration/sample
alignment) are **feasibility-only** scoping modules, **not pipeline steps**:
they add no Snakemake rules, no `steps.*` flags, no configuration schema keys
and no R implementation. They provide scoping notes, contracts, synthetic
fixtures and standalone Python validators:

- [Alternative splicing feasibility note (issue #25)](feasibility/alternative_splicing.md)
  — fixture `tests/fixtures/splicing/`, validator
  `workflow/scripts/splicing_feasibility.py`.
- [Multi-omics feasibility note (issue #26)](feasibility/multi_omics.md)
  — fixture `tests/fixtures/multi_omics/`, validator
  `workflow/scripts/multi_omics_feasibility.py`.

See the [feasibility index](feasibility/README.md) and
[methods and limitations](methods_and_limitations.md#feasibility-only-modules)
for the NO-GO/conditional-GO decisions and limitations.

## 10. Opt-in unwanted-variation factor correction (`unwanted_variation`)

`steps.unwanted_variation` (default `false`) requires an explicit
`unwanted_variation:` configuration block with a `factors_file` TSV
(sample identifier column, numeric factor columns, optional positive `weight`
column). Validation rejects missing/duplicate samples, non-numeric factors,
invalid/negative weights, sample alignment mismatches and conflicting options
(for example `pseudo_count` with `log2_pre_transform: false`). The factors file
is a declared rule input when the step is enabled; without the block the plan
reports `not_configured` and nothing runs.

Correction is a deterministic weighted sequential procedure on validated
counts-derived log2(CPM + pseudo_count) (or linear CPM), with explicit
pseudo-count policy (`individual`/`average`/number), association metric and
gene/sample weighting, rounds/weight decay, maximum correction ratio and
revert-if-worse guard. All outputs are isolated under
`results/unwanted_variation/` (corrected log-CPM/CPM, factor associations,
per-gene statistics/warnings/reverts, before/after PCA/MDS summaries,
self-contained HTML and manifest with factors file SHA-256, parameters and
status). Canonical raw counts, normalized expression and default DE are never
modified; optional corrected DE outputs live only in that folder and are
marked `variant: uvf` (exploratory/adjusted). See
[unwanted_variation.md](unwanted_variation.md) for assumptions, confounding
and over-correction risks and its relationship to `batch_sensitivity`.

## 11. Opt-in large-dataset reporting mode (`large_dataset`)

Add an explicit `large_dataset:` block to bound report display artifacts for
large studies without changing inference. `mode: auto` activates
deterministically when measured `n_samples`, `n_genes` or count input bytes
reach configured thresholds (`>=` boundary; threshold `0` disables a
dimension); `mode: always` forces bounded reporting; `mode: never` (or
omitting the block) leaves existing reporting unchanged. Resolved state
(`mode`, `active`, `reason_code`, `reason`, `seed`, `thresholds`, `caps`,
`metrics`) is recorded in `analysis_plan.json`, per-step manifests,
`run_manifest.json` and reporting status metadata; no block silently disables
anything.

When active, the policy only bounds display/rendering artifacts: per-sample
Excel expression sheets are replaced by descriptive group mean/median sheets
(`de_excel.group_column`) or a deterministic seeded CPM sample/gene display
subset; dashboard tables/volcano points/heatmaps/gene-set previews and overview
findings/family payloads are capped. Seeded downsampling and every
truncation/omission record include the seed, original vs shown sizes, omitted
counts/IDs (list bounded with exact total) and policy reason code in manifests
and visible summaries (Excel `Summary`, dashboard/overview payload/HTML,
`run_manifest.json`). Canonical counts/CPM matrices, DE inference, enrichment
statistics and statistical DE tables are guaranteed unchanged. See
[large_dataset.md](large_dataset.md) for the exact activation boundary, fixed
policy table per artifact, tuning trade-offs and manifest fields.
