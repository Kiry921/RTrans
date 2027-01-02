# RTrans developer architecture and migration journal

Related documents: [README](../README.md) · [User guide](user_guide.md) ·
[Configuration reference](configuration_reference.md) ·
[Methods and limitations](methods_and_limitations.md) ·
[DE method registry](de_method_registry.md) —
[Detailed Russian migration journal](architecture.md) ·
[Feasibility notes](feasibility/README.md)
· Русский: [полное руководство](ru/user_guide.md),
[журнал архитектуры](architecture.md)

This page is the English developer overview: repository architecture, runtime
contracts, the migration journal summary, testing/CI and documentation
maintenance. The detailed Russian journal [docs/architecture.md](architecture.md)
contains the full audit, per-issue evidence, server measurements and test
diaries (sections 1–37). When this summary and the detailed journal differ in
detail, the journal and the code/tests are authoritative.

## Architecture overview

RTrans is a Snakemake workflow that wraps/forked legacy RTrans steps while
providing modern organism-aware steps. The original RTrans code stays in
`legacy/` as a reference; the Snakemake entry point is `Snakefile`, which loads
`config/config.yaml` and includes rules from `workflow/rules/*.smk`.

```
Snakefile                         entry point; configfile + include workflow rules
workflow/rules/*.smk              Snakemake rules and target aliases (all, *_all)
workflow/scripts/                 step CLIs, R helpers, Python modules, rtrans_core/
workflow/scripts/rtrans_core/     reusable Python core: hashing/IO/paths/tables/
                                  metadata/numbers/text/time/lock_parse/env_lock/cache
                                  + cache_adapter (shared cache CLI view) + annotation_bundle (#30/#37/#57)
workflow/scripts/rtrans_cli/      decomposed rtrans CLI commands (init/validate/doctor/plan/run/status/report/cache) (#57/#94/#96/#98);
                                  plan_summary.py renders read-only pre-run Markdown (#97);
                                  run.py is the primary run entrypoint (default target
                                  all, --project DIR, resolved context, failure hints)
workflow/scripts/*_lib/           decomposed library packages for compare_runs/publication/
                                  de_excel/power_analysis with compatibility shims (#57)
workflow/scripts/step_registry.py single source of truth for steps, flags, defaults,
                                  expected manifests/reports/publication outputs (#30)
workflow/scripts/de_method_registry.json  canonical DE method metadata (keys, files,
                                  labels, columns, priority, estimator/shrinkage
                                  semantics, provenance; issue #75) read by
                                  de_method_registry.py (Python) and
                                  de_method_registry.R (R); see docs/de_method_registry.md
workflow/scripts/design_spec.R    canonical R design/formula/contrast/estimability (#30)
workflow/scripts/i18n.py, i18n.R, locales/{en,ru}.json  locale catalogs + safe formatting (#50)
workflow/scripts/report_redaction.py, report_redaction.R  opt-in shareable-report redaction (#52)
workflow/scripts/annotation_resources.R pin/provenance layer (#37)
workflow/scripts/batch_sensitivity.R, batch_sensitivity_metadata.py  opt-in batch sensitivity (#45)
workflow/scripts/advanced_clustering.R, step_advanced_clustering.R,
workflow/scripts/advanced_clustering_metadata.py  opt-in advanced sample clustering (#84)
workflow/scripts/unwanted_variation.R, unwanted_variation_metadata.py  opt-in UVF correction (#81)
workflow/scripts/bias_diagnostics.R, bias_diagnostics_metadata.py, step_bias_diagnostics.R  opt-in bias diagnostics + isolated exploratory LogFC branch (#87)
workflow/scripts/large_dataset.py, dashboard.py, overview.py, de_excel_lib/ large-dataset reporting policy (#90): deterministic activation, seeded display downsampling/truncation records, run_manifest/check_results status
workflow/scripts/analysis_plan.py unified organism-aware plan (analysis_plan.json)
workflow/scripts/gene_families.py external gene-family providers + cache/normalized tables (#60)
workflow/scripts/overview.py, overview_template.html unified results/index.html overview + findings (#61)
workflow/scripts/config_validation.py strict config + metadata validation
workflow/scripts/minimal_contract.py canonical minimal required keys, optional
                                  sections and validation error hints (#93)
workflow/schemas/config.schema.yaml JSON Schema for config.yaml
workflow/organisms.yaml           organism profiles, annotation sources + validated QC markers
workflow/envs/                    production pinned yaml+explicit lock; CI envs
bin/                              CLI utilities/checks, Excel->YAML converter, rtrans,
                                  rtrans-annotation-bundle.py, check_release_readiness.py
benchmarks/                       fixture profiles (ci_smoke/ci_inferential), runner,
                                  resource defaults/baselines/validation scripts
reports/model_report.qmd, summary_report.qmd  Quarto report templates
tests/                            Python unittest suites, R integration tests, fixtures,
                                  reference baselines (real_atlant, bioc, repo plan)
docs/                             user/configuration/methods/developer docs, validation + journal
```

### Execution model and invariants

- **Config is the single control point.** `config/config.yaml` is validated at
  Snakemake startup and by `bin/check_config.py` against
  `workflow/schemas/config.schema.yaml` (unknown keys rejected) plus semantic
  checks (unique slugs, predictors present, formulas/contrasts/reference
  levels, consistency hashes, `--configfile` override classification, explicit
  organism profile resolution without silent fallback).
- **Primary run entrypoint (issue #98).** `rtrans run` (`workflow/scripts/rtrans_cli/run.py`)
  is the user-facing workflow launcher: default target `all` when no explicit
  target is passed, `--project DIR` resolving `DIR/config.yaml` or
  `DIR/config/config.yaml` as the first `--configfile` override, pre-run
  resolved context rendered from `build_analysis_plan`/`plan_summary` helpers
  (organism/profile, input mode, models/steps, warnings, selected target,
  cores, output locations), `--dry-run`/`-n` DAG validation only, no
  interactive prompts (`--yes`/`--no-confirm` accepted), list-based non-shell
  Snakemake argument construction, preserved Snakemake exit codes (127 when
  executable is missing), and failure hints to logs/manifests plus
  `rtrans status`/`rtrans report`. Explicit targets and raw Snakemake args
  remain supported for advanced/custom use; Snakemake stays the underlying
  engine.
- **Analysis plan.** `workflow/scripts/analysis_plan.py` resolves organism,
  models, enabled/applicable steps, dependencies, inputs, resource versions and
  expected outputs (`results/analysis_plan.json`). Rules, targets,
  `bin/check_results.py --config`, report parameters and `run_manifest` all use
  the plan. Opt-in steps without config are `not_configured`; legacy-inapplicable
  steps are `not_applicable_for_organism`.
- **Minimal input contract and safe defaults (issue #93).**
  `workflow/scripts/minimal_contract.py` is the source of truth for the
  required keys (`species`, `results_dir`, `samples`, `counts` as either
  `counts.dir`+`counts.suffix` or `counts.table`, `models` with `name`/`slug`
  and optional explicit `formula`/`coefficient`/`contrast`) and the optional
  top-level sections. JSON-schema and validation failures for missing/unknown
  keys include the contract hint, and `rtrans validate --json` reports carry a
  `minimal_contract` block. Opt-in steps stay disabled; legacy Excel steps are
  skipped with `missing_legacy_parameters` when optional `parameters_file` is
  absent, and `modern_de` computes CPMs from raw counts without a `prepare`
  dependency in that case. The committed fixture `examples/minimal_project/`
  validates and plans offline; `tests/test_minimal_contract.py` covers the
  contract and `bin/check_static.py` validates its config against the schema.
  Existing full/legacy configs with `parameters_file` remain unchanged.
- **Per-model overrides (`model_overrides`, issue #92).**
  `workflow/scripts/model_overrides.py` owns the versioned whitelist, strict
  validation and deterministic resolution of `model_overrides[<slug>]`
  (precedence base config -> profile/registry defaults -> override, never
  mutating global config). `config_validation.py` validates before the generic
  schema pass, `analysis_plan.py` exports the effective config/diff/applied
  overrides/canonical SHA-256, Snakemake helpers in `common.smk` pass effective
  per-model features/gene-sets/thresholds/options to `modern_de`,
  `de_comparison` and `de_excel` (per-model and joint), and the same provenance
  is recorded in per-model manifests, `run_manifest.json` and report
  parameters. Default/missing/empty `model_overrides` leaves previous behaviour
  and plan/manifest contracts unchanged; see [model_overrides.md](model_overrides.md).
- **Step registry.** `workflow/scripts/step_registry.py` owns step order, flag
  specs/defaults, per-model/top-level manifest templates, expected reports and
  publication outputs; `analysis_plan.py`, `common.smk`, `publication.py` and
  consistency tests consume it.
- **DE method registry (issue #75).** `workflow/scripts/de_method_registry.json`
  is the single source for DE method keys, output files, labels, priority /
  primary-method policy, effect/threshold/padj/stat columns, estimator and
  shrinkage semantics, Excel sheet names and provenance. Python
  (`de_method_registry.py`) and R (`de_method_registry.R`) accessors read the
  same JSON; comparison, cross-model, enrichplot, gene lookup/panels, overview,
  advanced steps, de_excel, dashboard, publication, compare_runs, step_registry
  `MODERN_FEATURES` and Quarto reports derive their method lists/columns from
  it. `edger_ql` is implemented (#73) and included in the `gene_panels`
  consumer subset (#76); add future methods in one place per
  [docs/de_method_registry.md](de_method_registry.md) and keep drift tests
  `tests/test_de_method_registry.py` / `.R` passing.
- **Four-method consensus / robust DE evidence (issue #76).**
  `de_comparison.R` computes deterministic per-gene consensus across usable
  inferential methods declared by the registry (`dc_compute_consensus`,
  `dc_normalize_consensus`): `robust_consensus`, `direction_conflict`,
  `method_disagreement`, `not_significant`, `insufficient_methods` with
  `de_comparison.consensus` config (`enabled`, `min_methods`,
  `padj_cutoff`/`lfc_cutoff` inherited or overridden), per-method evidence
  columns/intermediate statuses, deterministic `consensus_rank` and explicit
  skipped/not_applicable handling for descriptive two-sample models.
  `step_de_comparison.R` writes `de_consensus.tsv` / `de_consensus_summary.tsv`
  transactionally and records full policy/status/counts in
  `de_comparison.manifest.json` and the HTML report. `gene_lookup.py` reads
  manifest-declared consensus files strictly and writes `gene_consensus.tsv`
  plus gene-card consensus evidence; `gene_panels.py` includes edgeR QL and
  adds general `consensus_status` columns while preserving legacy
  `all3`/`majority2` labels; `overview.py` annotates `robust_hit` with
  `consensus_qualified` and emits deduplicated consensus-derived
  `method_disagreement` findings; `contrast_meta` adds consensus status/count
  columns. Full rule/columns/caveat: [consensus_de.md](consensus_de.md).
- **Gene card multi-method evidence, CI and panels (issue #78).**
  `gene_lookup.py` reads every active inferential method from the registry
  (incl. `edger_ql`), appends `pvalue`/`statistic`/`statistic_label`/`logcpm`/
  CI fields to `gene_de.tsv`, JSON model data and compact chunks, and lists
  missing/skipped method statuses/reasons (descriptive models explicit
  no-p-values). CI definitions are registry-driven and never invented (DESeq2
  approximate Wald from `lfcSE`; limma moderated t only with manifest
  `n_samples_used`/`design_columns` residual df; edgeR QL explicit CI
  unavailable). The offline card renders a compact heatmap + inline SVG forest
  plot with escaped accessible tables. Manifest-declared `gene_panels`
  `<panel>_genes.tsv` tables are validated/read strictly into
  `gene_panel_membership.tsv` + gene card/JSON (no scanning); provenance records
  package versions, method tables, consensus/panel/family manifests and CI
  definitions. Tests: `tests/test_gene_lookup_evidence.py` plus existing
  lookup/family/redaction/i18n suites; contract docs:
  [overview_and_gene_families.md](overview_and_gene_families.md).
- **Gene search structured/bulk/deep-link/selection (issue #79).**
  `gene_lookup.py` adds `parse_search_query`/`evaluate_search_query`/
  `search_genes_structured` (model/method/direction/padj/pvalue/log2FC/stat/
  family/orthogroup/family_source/panel/consensus facets and comparisons,
  quoted/escaped values, AND default, uppercase OR, explicit
  `ambiguous`/`invalid_query` candidates), precomputed search indexes, bulk
  list lookup (`bulk_search_genes`, `format_bulk_results_tsv`), selection TSV/
  ID/command helpers and explicit caps/truncation recorded in
  `gene_lookup.manifest.json` (`search`/`limits`). The offline HTML embeds a
  compact per-gene `_sf` search facet index, mirrors the same grammar/
  semantics in JS, adds bulk textarea/FileReader upload + TSV export,
  row-selection checkboxes/select-all/selection limit and custom-panel command
  snippet, and applies deep links (`?query=`, `?q=`, `?gene=`, `?panel=`,
  `?family=`/`?orthogroup=`, `?model=`, ...). `overview.py`/template link
  findings with `gene`+`model` and add family-filtered gene-lookup links;
  `gene_panels.py` adds per-panel `gene_lookup_url` in manifest/README and
  `--genes-file` (`load_genes_file`) with selection-file provenance. All new
  labels are localized en/ru and escaped; share-mode redaction applies before
  embedding/exports. Docs: [gene_search.md](gene_search.md); tests:
  `tests/test_gene_search.py`.
- **Named custom GO/gene-set profiles and cross-model enrichment summary (issue
  #85).** Opt-in `steps.enrichment_summary` (default false) with an explicit
  `enrichment_summary.sets` list of built-in/declared collections (e.g.
  `GO.custom`) in deterministic order; schema/config validation rejects
  duplicates, unknown ids/models, empty lists and invalid profile options.
  `workflow/scripts/enrichment_summary.py` (CLI wrapper
  `workflow/scripts/step_enrichment_summary.py`, rule wrapper
  `workflow/scripts/rule_enrichment_summary.py`,
  `workflow/rules/enrichment_summary.smk`)
  reads only the normalized `load_gene_set_collection()` cache
  (`sets/<id>.tsv.gz` + `annotation.manifest.json`) and active
  `modern_de.manifest.json` DE tables; writes `results/enrichment_summary/`
  TSVs (`enrichment_summary.tsv`, `top_terms.tsv`, `set_status.tsv`,
  `provenance.tsv`, `profile_index.tsv`, `direction_consistency.tsv`,
  `cross_model_terms.tsv`), per-set profiles under
  `profiles/<slug>/<set>/profile.tsv` (+ `enrichment.tsv`,
  `profile_genes.tsv`), optional `enrichment_summary.xlsx` via
  `de_excel`/xlsxwriter helpers and a manifest with collection/source/ID-map
  hashes, parameters and generated files.  ORA is one-sided hypergeometric
  with BH per model x set; `weighted_logfc` uses documented
  `-log10(max(padj, pvalue_floor))` weights (or `none`); ordering is
  deterministic `sorted` or Jaccard connected-component `clustered`;
  `direction_consistency=(de_up-de_down)/(de_up+de_down)`.  Empty/unmatched/
  unavailable sets, descriptive models (no p-values) and cross-model direction
  conflicts are explicit; no ID-space substitution.  Plan/registry/check_results/
  run_manifest/reports/overview discovery and docs are wired; see
  [enrichment_summary.md](enrichment_summary.md) and
  `tests/test_enrichment_summary.py` / `tests/test_enrichment_summary.R`.
- **Canonical outputs and manifests.** Every step writes explicit outputs under
  `results/` and a manifest containing `files`/`file_sizes`, statuses and
  provenance. Reports and downstream steps read only active manifest-declared
  files (no directory scanning/stale pickup). `bin/check_results.py` verifies
  expected outputs, manifest presence, sizes and stale/foreign files.
- **Transactional R stage reruns (issue #63).** Output-producing R steps
  (`qc`, `de_comparison`, `modern_de` design/DE/gene-sets/plots and monolithic
  `step_modern_de.R`) write into a sibling staging directory (and staging state
  directory for `modern_de`) and commit to canonical paths only after the whole
  stage succeeds. Stale cleanup happens only at commit: full-directory swap for
  complete output sets (`qc`, `de_comparison`, `modern_de_design`, monolithic)
  and owned-file/owned-directory merge for `modern_de` DE/gene-sets/plots so
  sibling stage outputs stay intact. A failed rerun (validation, missing input
  or model error) therefore preserves the previous valid outputs, stage/final
  manifests and RDS state, and staging directories are removed on failure;
  manifests are replaced atomically via sibling temp files.
- **Annotation pins and bundles (issue #37).** `annotation_resources.R`
  validates explicit release/URL/checksum pins from organism profiles/custom
  sources (fatal `rtrans_pin_error` on mismatch/conflict, backward-compatible
  unpinned profiles), records URL/API, release/version, fetch date, SHA-256 and
  tool versions per collection in `annotation.manifest.json`, and supports
  checksummed offline export/import via `bin/rtrans-annotation-bundle.py` and
  `rtrans_core.annotation_bundle` (`rtrans.annotation_bundle/v1`). Pin drift
  policy: `docs/annotation_reproducibility.md`.
- **Adaptive counts cache (issue #59).** `counts.cache: auto` measures input
  file bytes before fingerprinting; inputs below `counts.cache_auto_max_bytes`
  (default 1 MiB, configurable) use direct validated read with
  `status="bypassed"`, `auto_policy` and no cache publication/directory
  creation; at/above threshold the cached path with fingerprint/integrity/
  fallback is used. Explicit `on`/`off` semantics, in-use locks and
  `cache_summary`/`bypassed` fields are preserved; `bin/rtrans.py cache` and
  `bin/rtrans-cache.py` share the `rtrans_core.cache` adapter (#57).
- **Reporting localization and redaction (issues #50/#52).** Shared catalogs
  `workflow/scripts/locales/{en,ru}.json` with `i18n.py`/`i18n.R` provide
  English default labels and selectable Russian translations, locale-safe
  number/date display formatting and `locale`/`locale_version`/`locale_catalog`
  metadata in report manifests/params. `reporting.redaction` (default off)
  redacts configured/auto-detected sensitive identifiers and phenotype fields
  in report copies/HTML/embedded JSON/chunks/tooltips/links while keeping local
  raw `results/` intact; manifests/report_params record `redaction` status and
  columns and `check_results.py` validates consistency. Raster plots are not
  re-rendered; redaction is not access control (`docs/report_redaction.md`).
- **Validation, baselines and CI fixtures (issues #55/#56/#58).**
  `lockfile-e2e` runs both `ci_smoke` and the offline inferential
  `ci_inferential` profile (8 samples, 100 genes, 2 contrasts, 3 gene sets;
  DESeq2/apeglm + limma-voom/trend + fgsea/GSVA + plots) and verifies manifests,
  effect directions, reports and explicit skipped/fallback labels.
  `tests/reference/real_atlant_2026/baseline.json` stores the refreshed
  real-data Atlant baseline with `baseline_policy`, refresh helper
  `tests/reference/refresh_real_atlant_baseline.py` and pre-release staleness
  check `bin/check_release_readiness.py --require-fresh`. Realistic offline
  validation artifacts for time-course/power/featureCounts live under
  `docs/validation/` and `benchmarks/*_validation*` (experimental/pending
  review).
- **No silent substitution.** Missing/failed values are explicit `NA`/`skipped`/
  `failed`/`unavailable`; NA-to-zero, silent rounding, silent gene dropping,
  implicit effect selection, silent organism fallback and hidden cache fallback
  are prohibited and covered by tests.
- **Run provenance.** `workflow/scripts/run_manifest.py` writes
  `results/run_manifest.json` and `results/runs/<run_id>/` archives
  (`run_manifest.json`, `resolved_config.json`, `analysis_plan.json`,
  environment lock snapshot), tracking experiment fingerprint, config/plan,
  inputs, code/git, environment/package versions, annotation versions, artifact
  SHA-256/sizes, timings, warnings/fallbacks and validation. `bin/check_run.py`
  verifies integrity (including same-size content changes) and exports
  optional RO-Crate 1.1.
- **Config/report parameter handoff.** Quarto reports receive parameters via
  validated JSON files (`results/models/<slug>/report/report_params.json`,
  `results/reports/summary_report_params.json`) and a short `-P params_file:`
  path, avoiding OS argument-length limits.
- **Shared Python core and R design spec.** `rtrans_core` holds typed helpers
  for atomic IO, hashing (CRC/newline-normalized), paths, strict TSV reading,
  metadata/time/lock parsing; legacy modules remain thin wrappers preserving
  CLI/JSON/TSV contracts. `design_spec.R` centralizes formula/contrast/paired
  normalization, design-matrix rank/aliasing, contrast vectors and estimability
  for QC, `modern_de` design and `time_course`, with old names kept as aliases.

### Capability status in the architecture

The authoritative status table is in [README](../README.md). Key boundaries for
developers:

- **implemented:** core legacy/modern DE, annotation cache/coverage, enrichplot,
  QC, de_comparison, de_excel, cross_model, gene_families, gene_lookup,
  dashboard, overview, reports, WGCNA (configured), counts cache,
  run_manifest/compare, publication, metadata templates. Each has Python wiring
  tests plus R integration tests where applicable, and expected-output wiring in
  `analysis_plan`/`check_results`.
- **opt-in:** `paired` (fixed subject effects as primary model; random/correlated
  blocking only as an explicitly labelled opt-in `robustness` sensitivity
  diagnostic, #80), `survival` (mandatory explicit time/unit/event/censor
  metadata), `time_course` (mandatory explicit time/unit metadata),
  `batch_sensitivity` (explicit `batch_sensitivity:` config; side-by-side
  unadjusted/known-batch/surrogate sensitivity with guards, counts never
  modified; #45), `merged_models` (explicit declarative `merged_models:`
  groups with member model+method sources and `merging_method: min`;
  compatibility guards and conservative consensus tables, #82),
  `advanced_clustering` (explicit `advanced_clustering:` config; distance
  metrics, top-variable gene grid, hclust methods, deterministic
  mean-silhouette selection, bootstrap branch support BP measuring cluster
  stability not a p-value, manual k/gene_count overrides, per-model subsets and
  explicit skipped/warning states; base R only, no new dependencies; #84), and
  `unwanted_variation` (explicit `unwanted_variation:` config and factors TSV;
  deterministic weighted sequential log-CPM/CPM correction, max correction
  ratio/revert-if-worse guards, before/after diagnostics, isolated exploratory
  `variant: uvf` corrected branch; canonical counts/DE never modified; #81), and
  `enrichment_summary` (explicit named `sets` list with per-set
  profiles, cross-model TSVs/workbook and provenance; #85), and
  `peaks_de` (standalone opt-in peak abundance table + genome GTF mapping,
  deterministic peak-to-gene aggregation, peak-level DE via R/Bioconductor
  or explicit local two-group engine and by_peaks/by_genes enrichment inputs,
  #89), and
  `bias_diagnostics` (explicit `bias_diagnostics:` config with
  gene-length TSV/organism annotation table; read-only length/expression
  diagnostics, group-confounding warnings, and optional exploratory
  transcript-length LogFC adjustment isolated under
  `transcript_length_adjusted/` with strength/forced-fit/bad-fit policies;
  #87). All
  have schema blocks, validators, plan wiring, synthetic fixtures and tests;
  without their config blocks they are `not_configured`. Optional QC
  diagnostics (`qc.sex_check`, `qc.sample_identity`; #46) are off by default
  and report explicit `not_applicable` where markers/metadata are unavailable.
- **opt-in advanced interpretation:** `advanced_steps` (issues #69/#70) uses a
  shared manifest status schema (`ok`/`partial`/`empty`/`unavailable`/`error`/
  `skipped`) derived from actual inputs/results across Python and R steps;
  `reporting_checklist` reads status/detail and `run_manifest` ingests non-`ok`
  manifests. `plant_annotation`, `regulator_activity` (heuristic, not validated
  ULM/AUCell) and `isoform_dtu` (exploratory limma, not DRIMSeq/DEXSeq DTU)
  carry `method_class`/`evidence_level=exploratory`, labels and caveats. See
  `docs/advanced_steps.md`.
- **experimental:** custom gene sets/ID orthology mapping (`custom_gene_sets`,
  `id_mappings`, #28), the George-compatible gene-to-GO annotation adapter
  (`format: go_annotation` / `GO.custom`, #83) and benchmark tooling
  (#11/#33). Implemented/tested, but outside the default `all` DAG or requiring
  validation of external mappings/annotations; interfaces/validated envelope
  may evolve.
- **feasibility-only:** issues #25 (alternative splicing) and #26 (multi-omics
  integration/sample alignment). These are **not pipeline steps**: no Snakemake
  rules, `steps.*` flags, schema blocks or R code. They consist of scoping
  notes, standalone Python validators and deterministic fixtures under
  `docs/feasibility/`, `tests/fixtures/splicing/`, `tests/fixtures/multi_omics/`.

## Step and data-flow map

| Layer | Components | Notes |
| --- | --- | --- |
| Configuration | `bin/rtrans-params-to-yaml.py`, `workflow/scripts/analysis_plan.py`, `config_validation.py`, `workflow/schemas/config.schema.yaml`, `workflow/organisms.yaml`, `workflow/scripts/rtrans_cli/excel_project.py` | legacy Excel→YAML converter; optional modern Excel project template/importer with cell-level diagnostics (issue #95; canonical YAML/TSV source of truth, lazy optional `openpyxl`); consistency hashes; plan; strict schema |
| Plan review (#97) | `workflow/scripts/rtrans_cli/plan.py`, `workflow/scripts/rtrans_cli/plan_summary.py`, `analysis_plan.py` | `rtrans plan --summary` / `--format summary|json|yaml`: deterministic read-only Markdown/YAML views over the resolved analysis plan (organism, models, inputs, step table with skip codes/details, DE features/gene sets, large-dataset/model-override warnings, expected outputs, next commands); default JSON contract unchanged; no plan file written unless `--out` is explicit |
| Run entrypoint (#98) | `workflow/scripts/rtrans_cli/run.py` | primary `rtrans run`: default `all` target, `--project DIR` for init/project configs, pre-run resolved context from the analysis plan, `--dry-run`/`-n` DAG-only, non-interactive (`--yes`/`--no-confirm` accepted), safe list-based Snakemake pass-through with explicit/raw targets, preserved exit codes, failure log/manifest hints + `rtrans status`/`rtrans report` suggestions |
| Annotation | `annotation_resources` rules/scripts, `workflow/scripts/annotation_coverage.R`, custom sets/ID mappings, gene-to-GO adapter (`go_annotation`/`GO.custom`, #83), `bin/rtrans-annotation-bundle.py` | cache under `resources/annotation_cache/<code>/`; explicit release/URL/checksum pins + per-collection provenance; checksummed offline bundle export/import (#37) |
| Legacy steps | `prepare`, `de`, `enrichment`, `heatmaps`, `indetails`, `kegg_viz`, `profile`, `summaries` | only legacy organisms; scratch under hidden `results/.legacy/`, canonical links/copies |
| Modern DE | `modern_de_design` → `modern_de_de` → `modern_de_genesets`/`modern_de_plots` → `modern_de`; monolithic `step_modern_de.R` kept compatible | DESeq2+apeglm/MLE, limma-voom/trend, edgeR QL F-test (`edger_ql`, #73), fgsea/GSVA/ssGSEA, plots; opt-in correlation-aware `camera`/`fry`/`roast` and ORA-like `kegga`/`goana` (#77, one shared TMM DGEList, separate tables/settings, explicit size/applicability/singular-design skips); per-stage manifests/state; transactional staging commits (#63); MSigDB species resolver/cache keys (#65) |
| Counting | `workflow/scripts/count_io.R`, `count_cache.R`, `rtrans_core/cache.py`, `rtrans_core/cache_adapter.py` | strict validated raw counts; adaptive shared cache `auto`/`"on"`/`"off"` with `bypassed`/`auto_policy` below `counts.cache_auto_max_bytes` (#59); shared `rtrans_core.cache` CLI view (#57) |
| Advanced (opt-in) | `advanced_steps.py`, `step_pathway_activity_de.R`, `step_isoform_dtu.R`, `batch_sensitivity.R`, `step_batch_sensitivity.R`, `step_robustness.R`, `merged_models.py`, `bias_diagnostics.R`, `bias_diagnostics_metadata.py`, `step_bias_diagnostics.R`, `unwanted_variation.R`, `step_unwanted_variation.R`, `peaks_de.py`, `step_peaks_de_de.R`, `run_manifest.py` | explicit manifest status schema (#69), exploratory labels/caveats and declared-sample/NA policy for `isoform_dtu` (#70); batch-effect sensitivity workflow with counts untouched and surrogate guards (#45); edgeR/limma robustness and sensitivity extension (#80): registry-driven `de_uncertainty` incl. `edger_ql` with explicit NA CI and dynamic consensus, opt-in edgeR QL LOO/voom sample-weight/correlated-block paired sensitivity in `robustness`, opt-in separate `count_model: edgeR_ql` batch outputs; conservative `merged_models` consensus groups with compatibility guards, per-group/aggregate manifests and overview/run_manifest discovery (#82); unwanted-variation factor correction with isolated `variant: uvf` corrected branch and canonical counts/DE untouched (#81); transcript-length/expression-level bias diagnostics with group-confounding warnings and isolated exploratory LogFC adjustment branch (#87); standalone `peaks_de` peak-level DE and peak-to-gene aggregation with mapping/enrichment manifests and overview/run_manifest discovery (#89); `docs/advanced_steps.md`, `docs/batch_effects.md`, `docs/merged_models.md`, `docs/unwanted_variation.md`, `docs/peaks_de.md`, `docs/bias_diagnostics.md` |
| Downstream modern | `de_comparison`, `de_excel`, `enrichplot_viz`, `enrichment_summary`, `cross_model`, `gene_families`, `gene_lookup`, `qc`, `dashboard`, `overview`, `publication` | manifest-declared inputs only; explicit statuses/caveats; `gene_families` caches external providers with provenance; `enrichment_summary` profiles named collections and cross-model TSVs/workbook with provenance (#85); `overview` writes `results/index.html` and must run before `run_manifest`; `de_excel` (#27/#86) adds optional custom gene selection/order (`include_genes`/`exclude_genes`/`gene_order_file` with hash provenance and unmatched/excluded/capped ID accounting), descriptive `group_column` mean/median CPM/log2CPM sheets (no p-values/explicit NA policy) and off-by-default compact sparklines/micro-heatmaps with documented scales and row/column safeguards (see [docs/de_excel.md](de_excel.md)) |
| Reports | `report_params`, `summary_report_params`, Quarto `reports/*.qmd`, `i18n.py`/`i18n.R`, `report_redaction.py`/`.R` | HTML per model and summary; English-default/Russian-selectable locale catalogs + locale metadata (#50); opt-in shareable-report redaction with manifest metadata (#52); `input_mode` metadata/labels (`gene -> miRNA`) in report params (#91) |
| Input mode (miRNA/mRNA, #91) | `workflow/scripts/input_mode.py`, `analysis_plan.py`, `config_validation.py`, `step_annotation.R`/`annotation_resources.R` (`build_mirna_annotation_resources`), `modern_de_*`, `step_qc.R`, `de_excel_lib`, `dashboard.py`, `overview.py`, `run_manifest.py` | canonical `input_type`/`mirna_mode` resolution with deterministic pattern/threshold auto detection (never triggered by missing biomaRt/annotation), explicit skipped mRNA resources, preserved mature/pre-miRNA/pri-miRNA classes, miRBase/custom annotation cache, `gene -> miRNA` labels and mode/source/reason/annotation provenance in plan/manifests/reports; see [docs/mirna_mode.md](mirna_mode.md) |
| Verification/CI | `benchmarks/profiles/ci_inferential.yaml`, `bin/check_e2e_fixture.py`, `tests/reference/real_atlant_2026/`, `bin/check_release_readiness.py`, `benchmarks/*_validation*` | offline inferential e2e fixture in pinned lock job (#55); refreshed Atlant baseline + freshness policy (#56); realistic validation artifacts for time-course/power/featureCounts (#58) |
| Provenance | `run_manifest`, `check_run.py`, `rtrans compare` (`bin/rtrans.py`), `publication` | archives, integrity, comparison and editable publication package |
| Opt-in | `paired` (design layer + QC/manifests), `survival`, `time_course`, `batch_sensitivity`, `advanced_clustering` | explicit metadata/config; fixed effects only; records excluded with issues tables; advanced clustering reports skipped scopes explicitly and BP support as stability (not p-value) |
| Benchmarks | `benchmarks.smk`, `summarize_benchmarks.py`, `benchmarks/` | optional targets; requested defaults vs measured baselines |

## Migration journal summary

The full chronological record with evidence, measurements and server logs is in
[docs/architecture.md](architecture.md) (Russian; sections 1–54). A concise map
of issues and outcomes:

| Issue | Outcome | Details in journal |
| --- | --- | --- |
| — | Audit of original RTrans, Snakemake migration architecture, environment pinning, organism profiles and annotation cache | sections 1–6 |
| P0/P1 | Strict counts/design/effect validation, stale-file protection, config validation and Excel/YAML/TSV consistency; enrichplot reads only active DE manifests (#5); analysis plan (#6) | sections 7–11 |
| #14, #15, #16 | QC/design diagnostics; annotation coverage/ID mapping; DE method comparison with explicit "not independent validation" caveat | sections 12–14 |
| #12, #17, #8, #11, #9, #10 | Versioned run manifest/provenance/integrity; cross-model analysis; Bioconductor integration/numerical regression CI; benchmarks/resource profiles; restartable modern_de stages; shared validated raw-counts cache | sections 15–20 |
| #19, #20, #21, #18, #27 | gene_lookup; `rtrans compare`; publication package; offline dashboard; DE/expression Excel workbooks | sections 21–25 |
| #22, #24, #23 | Opt-in paired/repeated-measures (fixed effects only), survival (explicit event/censoring metadata), time-course (explicit time metadata) | sections 26–27, 30 |
| #25, #26 | Feasibility-only scoping notes for alternative splicing and multi-omics; standalone validators/fixtures only, **not pipeline steps** | sections 28–29 |
| #28 | Custom gene sets and ID/orthology mapping layer (experimental) | section 31 |
| #38, #32 | Analysis plan snapshot moved to test fixture + drift check; offline end-to-end Snakemake CI fixture (`ci_smoke`) | sections 32–33 |
| #36, #31 | Explicit production lockfile + lockfile CI; static analysis (ruff/mypy/check_static), coverage gates and R coverage ratchet | sections 34–35 |
| #42 | Real-data Atlant reference run archived in `tests/reference/real_atlant_2026/`; R runtime version collection fix | section 36 |
| #30 | Shared `rtrans_core` Python modules, single `step_registry`, canonical R `design_spec.R`, characterization tests | section 37 |
| #39 | Cross-model comparability fingerprints (design, covariates, sample set, gene universe; warn-and-retain) | section 16 (issue #17) and cross-model tests |
| #43 | Synthetic metadata templates for opt-in designs and `check_config.py` onboarding validation | `examples/metadata/README.md` and tests |
| #49 | Documentation split/localization: concise English README, user/config/methods/developer pages, generated configuration reference, link/stale-example checks | this page, `bin/check_docs.py`, `bin/gen_config_reference.py` |
| #60, #61, #62 | External gene-family sources/cache (`gene_families`), unified offline overview (`results/index.html`, findings + family browser) and gene-card family membership | `docs/overview_and_gene_families.md`, sections 46–47 of `docs/architecture.md` |
| #63, #64, #65, #69, #70 | Transactional R stage commits preserving outputs/state on failed reruns; DE comparison MLE threshold vs shrunken effect LFC columns/fallback; MSigDB species resolver/cache keys without silent human fallback; advanced-step manifest status schema; exploratory labels/caveats and isoform declared-sample/NA policy | this page, `docs/advanced_steps.md`, `docs/methods_and_limitations.md`, R/Python tests |
| #66, #67, #68 | Shared-database `auto` mode explicit DIAMOND fallback on SHA mismatch/zero mapped rows with manifest fallback metadata/warnings (explicit `sources` and unrelated errors do not fallback); `import_orthogroups` accepts real eggNOG `#query` headers and single-species OrthoFinder wide TSV; shared DB import normalizes Orthogroups gene IDs like the collapsed proteome and rejects empty membership exports/DBs | `docs/gene_family_db.md`, `docs/overview_and_gene_families.md`, `tests/test_audit_p1_regressions.py` |
| #76 | Four-method consensus/robust DE evidence across DESeq2/edgeR QL/limma-voom/limma-trend with configurable k/thresholds, explicit statuses/missing-method treatment, deterministic ranking, `de_consensus.tsv`/`de_consensus_summary.tsv` outputs, gene_lookup/gene_panels/overview/contrast_meta integration and consensus caveat (estimator sensitivity, not independent validation) | `docs/consensus_de.md`, `tests/test_de_comparison.R`, `tests/test_de_method_registry.*`, Python consumer tests |
| #78 | Enriched gene card: all active DE methods/statistics/p-values/FDR/CI policy (DESeq2 approx Wald; limma moderated t with manifest df; edgeR QL explicit CI unavailable), compact heatmap + inline SVG forest plot, manifest-declared gene_panels membership, provenance/CI definitions, descriptive no-p-values and missing/skipped method reasons | `docs/overview_and_gene_families.md`, `docs/methods_and_limitations.md`, `tests/test_gene_lookup_evidence.py`, `tests/test_de_method_registry.py` |
| #79 | Structured/faceted gene search (model/method/threshold/direction/family/orthogroup/panel/consensus), bulk pasted/uploaded gene lists with TSV export, explicit result/bulk/selection caps, deep links from overview/families/panels, selected-gene custom panel export and `bin/rtrans-gene-panel --genes-file` provenance | `docs/gene_search.md`, `tests/test_gene_search.py` |
| #37 | Annotation release/URL/checksum pins (`rtrans_pin_error` on mismatch), per-collection provenance in `annotation.manifest.json`, checksummed offline bundle CLI/module and drift-policy docs | `docs/annotation_reproducibility.md`, `tests/test_annotation_pins.*`, `tests/test_annotation_bundle.py` |
| #45 | Opt-in `batch_sensitivity` step: known-batch/surrogate side-by-side sensitivity summaries, confounding diagnostics, explicit guards, counts never modified | `docs/batch_effects.md`, `tests/test_batch_sensitivity.*` |
| #87 | Opt-in `bias_diagnostics` step: gene-length TSV/organism-annotation input validation, deterministic bin/correlation/regression tables, plots, group-confounding warnings, manifest provenance; optional exploratory transcript-length LogFC adjustment (`strength`, force-vs-fit with forced slope/intercept, bad-fit ignore/error, per-gene skip reasons) written only under `transcript_length_adjusted/` with `variant: transcript_length_adjusted`; default DE/counts never modified | `docs/bias_diagnostics.md`, `tests/test_bias_diagnostics.*` |
| #80 | EdgeR/limma robustness & sensitivity extension: `edger_ql` in `de_uncertainty` (explicit NA CI, dynamic consensus), opt-in edgeR QL LOO/voom sample weights/correlated-block paired sensitivity, opt-in batch `count_model: edgeR_ql` separate outputs | `docs/advanced_steps.md`, `docs/batch_effects.md`, `docs/validation/paired_random_effects_assessment.md`, `tests/test_advanced_steps.*`, `tests/test_batch_sensitivity.*` |
| #84 | Opt-in `advanced_clustering` step: distance metrics, top-variable gene grid, hclust methods, deterministic mean-silhouette parameter selection, bootstrap branch support BP (stability, not a p-value; deterministic seeds/threads), manual k/gene_count overrides with rationale, optional per-model subsets and MDS views, explicit skipped/warning edge states; base R only (no new dependencies) | `docs/advanced_clustering.md`, `tests/test_advanced_clustering.py`, `tests/test_advanced_clustering.R` |
| #81 | Opt-in `unwanted_variation` UVF correction: explicit factors TSV/config validation and declared input, deterministic weighted sequential log-CPM/CPM correction (pseudo-count, association weighting, rounds/decay, max ratio, revert-if-worse), before/after PCA/MDS diagnostics, isolated `variant: uvf` corrected branch (canonical counts/DE untouched), manifest provenance/statuses and optional corrected DE | `docs/unwanted_variation.md`, `tests/test_unwanted_variation.*` |
| #46 | Opt-in `qc.sex_check` (validated human/mouse markers, explicit not_applicable elsewhere) and `qc.sample_identity` duplicate-expression diagnostics; no sample removal/default change | `docs/qc_sex_swap.md`, `tests/test_qc_sex_swap.R` |
| #50 | Locale/catalog mechanism (English default, Russian selectable), localized dashboard/overview/gene-lookup/coverage/de_comparison/Quarto/CLI metadata and locale-safe formatting | `docs/localization.md`, `tests/test_i18n.py`, `tests/test_localization.R` |
| #52 | Opt-in `reporting.redaction` share mode masking sensitive identifiers/phenotype fields in report copies/HTML/embedded data while preserving local raw results; manifest redaction metadata | `docs/report_redaction.md`, `tests/test_report_redaction.*` |
| #55 | Offline deterministic `ci_inferential` e2e fixture through real Snakemake rules (DESeq2/apeglm, limma-voom/trend, fgsea/GSVA, plots, reports) in pinned lockfile CI | `docs/validation/inferential_e2e_fixture.md`, `tests/test_inferential_e2e.py` |
| #56 | Refreshed real-data Atlant baseline, refresh/comparison helper and pre-release freshness policy/check | `tests/reference/real_atlant_2026/README.md`, `bin/check_release_readiness.py` |
| #57 | Shared `rtrans_core.cache` adapter for `bin/rtrans.py cache`, decomposition into `rtrans_cli/` + `*_lib/` packages with shims, expanded mypy/coverage/format ratchets | `docs/architecture_refactor.md`, `tests/test_cache_parity.py` |
| #96 | Actionable validation diagnostics (file/location, row/column/cell, offending value, expected/allowed values, hint; stable JSON `errors`/`diagnostics`) plus read-only `rtrans doctor` preflight (environment/packages, counts/sample alignment, predictors, duplicate IDs, annotation/opt-in inputs, writable results; `--json`/`--strict`; never downloads/mutates/launches Snakemake); recommended sequence `validate -> doctor -> plan -> run --dry-run` | `workflow/scripts/rtrans_cli/doctor.py`, `tests/test_doctor.py`, `docs/cli.md` |
| #58 | Realistic/offline validation artifacts for time-course vs limma-trend, power vs independent references, and featureCounts adapter edge cases (experimental/pending review) | `docs/power_validation.md`, `docs/featurecounts_validation.md`, `docs/validation/` |
| #59 | Adaptive `counts.cache: auto` policy (below `counts.cache_auto_max_bytes` direct validated read with `bypassed`/`auto_policy`), benchmarks and migration guidance preserving explicit `on`/`off`/locks/integrity | `docs/cache_management.md`, `benchmarks/baselines/counts_cache_auto_policy.yaml` |
| #73 | First-class opt-in `modern_de` feature `edger_ql`: edgeR quasi-likelihood GLM F-test (`de_edger_ql.tsv`, TMM + `estimateDisp(robust=TRUE)` + `glmQLFit(robust=TRUE, legacy=FALSE)` + `glmQLFTest` + BH `topTags`), harmonized contract columns, manifests/stage state provenance, volcano/MA plots, Bioc fixture + ci_inferential coverage | `docs/methods_and_limitations.md`, `workflow/scripts/modern_de_de_impl.R`, `tests/test_bioc_integration.R`, `bin/check_e2e_fixture.py` |
| #74 | Synchronized edgeR 4.10.7 / limma 3.68.5 pins across production spec, clean explicit lockfile and Bioc CI; `normLibSizes()` with guarded `calcNormFactors()` fallback; recorded package/normalization provenance in manifests | `docs/environment_upgrade.md`, `tests/test_bioc_ci.py`, `tests/test_bioc_integration.R` |
| #77 | Opt-in correlation-aware gene-set tests (`camera`, `fry`, `roast`) and ORA-like `kegga`/`goana` with shared TMM DGEList, harmonized separate tables, size/applicability/singular-design statuses, `geneset_settings` provenance and explicit no-human-fallback rules | `docs/correlation_aware_genesets.md`, `tests/test_correlation_genesets*` |
| #82 | Opt-in conservative merged-model consensus tables (`merged_models:` groups, `merging_method: min`) across compatible inferential models/methods: compatibility guards (inferential manifest-declared tables, effect/contrast orientation, gene identifier space, method comparability, universe/table integrity), deterministic merge (`selected_logFC`/`selected_pvalue`/`selected_padj`, sign/zero/missing/ties), per-group + aggregate manifests/hashes, summary table, overview summary/findings/table and run_manifest warnings | `docs/merged_models.md`, `workflow/scripts/merged_models.py`, `workflow/rules/merged_models.smk`, `tests/test_merged_models.py` |
| #86 | `de_excel` extensions: custom gene selection/order (`include_genes`/`exclude_genes`/`gene_order_file` with SHA-256 provenance and unmatched/excluded/capped ID accounting), descriptive sample-group mean/median CPM/log2CPM sheets (`group_column`, no p-values, explicit NA policy), off-by-default compact sparklines/micro-heatmaps with documented scales and row/column safeguards; defaults preserve existing sheets/columns | `docs/de_excel.md`, `tests/test_de_excel.py`, `tests/test_de_excel_wiring.py` |
| #83 | George-compatible gene-to-GO annotation/term-description adapter (`format: go_annotation` / `GO.custom`) normalized to cached TERM2GENE/TERM2NAME with source hashes, row-level parser counts and declared inputs | `docs/annotation_reproducibility.md`, `tests/test_go_custom.py`, `tests/test_go_custom.R` |
| #85 | Opt-in multiple named custom GO/gene-set profiles + cross-model enrichment summary TSVs/workbook; deterministic p-value weighted sorted/clustered profiles, explicit empty/unmatched/descriptive/direction-conflict statuses and collection/source/ID-mapping provenance | `docs/enrichment_summary.md`, `tests/test_enrichment_summary.py`, `tests/test_enrichment_summary.R` |
| #89 | Opt-in standalone peak-level DE mode (`peaks_de:` config + `steps.peaks_de`, default disabled): peak abundance table/ID/coordinate parsing and GTF mapping (promoter/gene-body/strand rules, chromosome normalization/mismatch reporting, nested/antisense/overlap/multi-mapping/unmapped reporting), peak-level DE via R/Bioconductor (limma-voom, edgeR QL, optional DESeq2 on integer counts) or explicit local two-group Welch engine, deterministic multiple-peaks-per-gene aggregation (`most_significant`, `max_abs_logfc`, `average_logfc`) with up/down summaries, `by_peaks`/`by_genes` enrichment input tables with count/direction consistency, isolated `results/peaks_de/` manifests/hashes and plan/overview/run_manifest/check_results integration | `docs/peaks_de.md`, `workflow/scripts/peaks_de.py`, `workflow/scripts/step_peaks_de_de.R`, `workflow/rules/peaks_de.smk`, `tests/test_peaks_de.py`, `tests/test_peaks_de.R` |
| #97 | `rtrans plan --summary` (and `--format summary|json|yaml`): deterministic read-only human-readable pre-run review rendered from the resolved analysis plan (organism/profile, input mode, inputs/dataset metrics, models/contrasts, modern_de features/gene sets, large-dataset policy, model_overrides provenance/warnings, full step table with skip codes/details, expected reports/workbooks/index/manifests, suggested verify/dry-run/run commands); default JSON plan contract unchanged; read-only unless `--out` is explicit | `docs/cli.md`, `docs/user_guide.md`, `docs/ru/user_guide.md`, `workflow/scripts/rtrans_cli/plan_summary.py`, `tests/test_plan_summary.py` |
| #93 | Minimal input contract (`species`, `results_dir`, `samples`, `counts` directory/table, `models`), explicit optional sections, actionable missing/unknown-key schema hints + `minimal_contract` JSON block, safe defaults (legacy Excel skipped with `missing_legacy_parameters` without `parameters_file`), committed `examples/minimal_project/` fixture, README/EN/RU/configuration-reference/methods/architecture docs, `tests/test_minimal_contract.py` | `workflow/scripts/minimal_contract.py`, `workflow/schemas/config.schema.yaml`, `examples/minimal_project/README.md` |
| #90 | Opt-in `large_dataset:` reporting policy: deterministic `auto/always/never` activation from measured samples/genes/input bytes, fixed policy table, seeded CPM/sample display downsampling, bounded de_excel/dashboard/overview/profile artifacts, explicit manifest/run_manifest/overview/Excel records with seed/original/shown/omitted/reason, unchanged canonical DE/enrichment/statistical tables, check_results manifest validation | `docs/large_dataset.md`, `workflow/scripts/large_dataset.py`, `tests/test_large_dataset.py` |
| #94 | `rtrans init <project-dir>` minimal project scaffolding: `config.yaml` (organism/model/modern_de-only `preset: minimal` + explicit step flags), `samples.tsv` templates, placeholder or referenced counts, short `README.md`, interactive/non-interactive modes, overwrite protection/`--force`, shared validator/plan validation, `--json` | `workflow/scripts/rtrans_cli/init.py`, `docs/cli.md`, `tests/test_rtrans_init.py` |
| #95 | Optional modern Excel project template/importer: clean `Experiment`/`Samples`/`Models`/optional `Options`/`README` workbook with stable headers + openpyxl DataValidation (committed `examples/templates/rtrans_project_template.xlsx` and `rtrans init --excel-template`), `rtrans init <dir> --from-excel <xlsx>` compiling to canonical `config.yaml`/`samples.tsv` through shared validator/planner, cell-level blocking diagnostics + JSON `diagnostics` (merged cells, missing/duplicate sheets/headers/columns, duplicate sample/model IDs, unknown predictors/columns, empty required cells, invalid contrast/formula/boolean/options, formulas without cached values, macros rejected; external links ignored with warning), lazy optional `openpyxl` (no network/auto-install; non-Excel commands unaffected), canonical YAML/TSV source of truth with re-import policy | `workflow/scripts/rtrans_cli/excel_project.py`, `workflow/scripts/rtrans_cli/init.py`, `examples/templates/rtrans_project_template.xlsx`, `docs/cli.md`, `tests/test_rtrans_excel_import.py` |
| #98 | `rtrans run` as primary user-facing entrypoint: default target `all`, `--project DIR` (init `config.yaml` or project `config/config.yaml`), pre-run resolved context (organism/profile, input mode, models/steps, warnings, target, cores, output locations), dry-run DAG validation only, non-interactive by default (`--yes`/`--no-confirm` accepted), failure log/manifest hints + `rtrans status`/`rtrans report` suggestions, safe list-based pass-through with explicit/raw targets preserved, exit code pass-through/127, golden path in README/EN/RU guides | `workflow/scripts/rtrans_cli/run.py`, `tests/test_rtrans_run_cli.py`, `docs/cli.md`, `README.md`, `docs/user_guide.md`, `docs/ru/user_guide.md` |

Where a journal entry is not present in `docs/architecture.md`, the issue
implementation and tests in the repository are authoritative; the journal is
the detailed migration record rather than a substitute for code/tests.

## Development workflow

### Setup

Use the pinned production environment or a conda environment with the Python
dependencies (`pyyaml`, `openpyxl`, `pandas`, `jsonschema`, `xlsxwriter`,
`coverage`, `ruff`, `mypy`) and R packages as in CI for R tests. R/Rscript is
not available on all developer machines; R integration tests must be run on
the server/CI (do not report them as passed locally when R is absent).

### Local checks

```bash
python -m unittest discover -s tests -p "test_*.py" -v
python -m ruff check .
python -m ruff format --check workflow/scripts/env_lock.py workflow/scripts/step_registry.py \
  workflow/scripts/rtrans_core workflow/scripts/rule_*.py bin/check_env_lock.py \
  bin/check_static.py tests/test_core_refactor.py tests/test_env_lock.py \
  tests/test_static_analysis.py
python -m mypy
python bin/check_static.py
python bin/check_env_lock.py
python bin/gen_config_reference.py --check
python bin/check_docs.py
python bin/check_config.py config/config.yaml
```

R syntax/covr and integration tests (server/CI):

```bash
Rscript bin/check_r_syntax.R
Rscript bin/check_r_coverage.R
Rscript tests/test_design_spec.R
Rscript tests/test_count_io.R
Rscript tests/test_count_cache.R
Rscript tests/test_modern_de.R
Rscript tests/test_modern_de_stages.R
Rscript tests/test_annotation_coverage.R
Rscript tests/test_annotation_pins.R
Rscript tests/test_qc.R
Rscript tests/test_qc_sex_swap.R
Rscript tests/test_de_comparison.R
Rscript tests/test_de_method_registry.R
Rscript tests/test_localization.R
Rscript tests/test_report_redaction.R
Rscript tests/test_advanced_steps.R
Rscript tests/test_batch_sensitivity.R
Rscript tests/test_advanced_clustering.R
Rscript tests/test_unwanted_variation.R
Rscript tests/test_bias_diagnostics.R
Rscript tests/test_cross_model.R
Rscript tests/test_paired_designs.R
Rscript tests/test_survival.R
Rscript tests/test_time_course.R
Rscript tests/test_custom_annotation.R
Rscript tests/test_enrichment_summary.R
```

Pre-release additionally run `python bin/check_release_readiness.py --require-fresh`
(real-data reference baseline freshness) and the real-data baseline refresh
recipe in `tests/reference/real_atlant_2026/README.md` when workflow/reporting
code changed. Result/report changes such as `reporting.redaction` can be
checked with `docs/report_redaction.md`; annotation pins/bundles with
`docs/annotation_reproducibility.md`.

The canonical R test list is maintained in `.github/workflows/ci.yml`.

Bioconductor/Quarto numerical integration uses the pinned
`workflow/envs/rtrans-bioc-ci.yaml` environment:

```bash
Rscript tests/test_bioc_integration.R
Rscript tests/bioc/update_baselines.R   # only after intentional baseline review
```

### CI jobs (`.github/workflows/ci.yml`)

- **`python-tests`:** validates config and runs all Python tests with
  branch-coverage over core modules (`env_lock`, `analysis_plan`,
  `config_validation`, `run_manifest`, `dashboard`, `gene_lookup`,
  `step_registry`, `rtrans_core`) with a ratchet threshold (currently ≥70%,
  actually ~77%).
- **`static-analysis`:** `ruff check .`, `ruff format --check` for guarded
  modules, `mypy` allow-list, `bin/check_static.py` (YAML duplicate-key and
  JSON-schema validation for `config.yaml` and metadata templates).
- **`snakemake-dry-run`:** Snakemake DAG dry-run on the example config.
- **`r-tests`:** R syntax check, covr coverage ratchet for core R modules
  (`common.R` + `annotation_coverage.R` ≥30%, `design_spec.R` ≥60%), and R
  integration tests.
- **`lockfile-check` / `lockfile-e2e`:** verify lock/spec consistency and run
  offline e2e from the explicit lockfile.
- **`bioc-integration`:** pinned R/Bioconductor/Quarto environment, fixture
  `tests/fixtures/bioc/`, reviewed baseline `tests/reference/bioc/baseline.json`,
  `tests/test_bioc_integration.R`; diagnostics and artifacts uploaded even on
  failure; baseline updates via `tests/bioc/update_baselines.R` (see
  `tests/bioc/README.md`).
- **`e2e-fixture`:** minimal pinned `workflow/envs/rtrans-e2e-ci.yaml`; generates
  `ci_smoke` offline project with `benchmarks/run_fixture.py`, runs
  `snakemake all --cores 2`, then `bin/check_results.py --config`,
  `bin/check_run.py`, `bin/check_e2e_fixture.py`; uploads artifacts.

### Static policy and conventions

- Lint rules: `E4/E7/E9/F` repo-wide; only `workflow/scripts/rule_*.py` ignores
  `F821` (`snakemake` is injected at runtime). Suppressions require targeted
  `# noqa: <code>` with a reason or `per-file-ignores`; no global disables.
- Mypy allow-list lives in `pyproject.toml`; new typed modules should be added
  there.
- `ruff format --check` guards newly added/small modules; large legacy modules
  remain advisory.
- R tests/scripts: keep explicit status codes, never silently coerce NA/zero or
  infer metadata; declarations go into manifests and reports.
- Manifest/report changes require tests and docs updates; configuration schema
  changes require regenerating `docs/configuration_reference.md` and running
  docs checks.

### Adding or changing a step

1. Update `workflow/scripts/step_registry.py` (flag/default/order/manifest
   template/expected outputs) and, if needed, `workflow/schemas/config.schema.yaml`.
2. Implement rules/scripts using the shared R helpers (`common.R`,
   `design_spec.R`, `count_io.R`) or Python `rtrans_core` helpers; make all
   inputs explicit in rule `input` and write canonical manifest with
   `files`/`file_sizes`.
3. Wire `analysis_plan.py`, `common.smk`/rules targets, `check_results.py`,
   `run_manifest.py` and reports as applicable.
4. Add Python wiring tests and R integration tests; update
   `benchmarks/resource_defaults.yaml` if resources changed.
5. Regenerate configuration reference (`python bin/gen_config_reference.py`),
   update user/config/methods docs (EN + RU links where relevant), and run
   `python bin/check_docs.py` plus the full test suite.

### Documentation maintenance

- `README.md` is intentionally concise (quick start, status table, docs map).
  Detailed user workflows belong in `docs/user_guide.md` and
  `docs/ru/user_guide.md`; scientific assumptions/statuses in
  `docs/methods_and_limitations.md`; development details here or in
  `docs/architecture.md`.
- `docs/configuration_reference.md` is generated only; never edit by hand.
  `bin/check_docs.py` verifies it is in sync with the schema, checks relative
  Markdown links/anchors in README/docs/examples metadata README, checks
  documented example paths/commands and Snakemake targets, verifies status
  labels and that issues #25/#26 are explicitly feasibility-only and not
  pipeline steps.
- `tests/test_docs_structure.py` runs these checks and generator tests as part
  of the Python suite.

## Known gaps and links

- `survival` and `time_course` are opt-in and were not exercised in the
  archived real-data reference run (no explicit event/time metadata); they are
  covered by synthetic fixtures/templates and unit/integration tests.
- Paired models use fixed subject effects; random-effects/mixed models remain
  future work.
- Alternative splicing (#25) and multi-omics (#26) remain feasibility-only;
  see [feasibility/README.md](feasibility/README.md).
- Detailed server evidence, measured benchmarks and the historical audit are in
  [docs/architecture.md](architecture.md), [benchmarks/README.md](../benchmarks/README.md)
  and `tests/reference/real_atlant_2026/README.md`.
