# RTrans scientific methods and limitations

Related documents: [README](../README.md) ·
[User guide](user_guide.md) · [Configuration reference](configuration_reference.md) ·
[Developer architecture](developer_architecture.md) ·
[Feasibility notes](feasibility/README.md)
· Русский: [руководство пользователя](ru/user_guide.md)

This page summarizes what each RTrans capability computes, the assumptions it
relies on, and the limits that must be respected when interpreting results.
It also states the capability status explicitly:

- **implemented** — in the pipeline and covered by automated tests;
- **opt-in** — implemented, but requires explicit metadata/configuration and
  is never activated by guessing;
- **experimental** — implemented/tested for exploratory or optional use, with
  a smaller validation envelope and potentially changing interfaces;
- **feasibility-only** — scoping notes, standalone validators/fixtures and
  contracts only; **not pipeline steps** (no Snakemake rules, `steps.*` flags,
  config schema blocks or R implementation).

## Evidence discipline

Across the workflow, missing or failed values are never silently replaced:

- Counts are validated strictly: no NA-to-zero substitution, no silent gene
  loss, no implicit fractional-count rounding (`counts.fractional_policy:
  reject` by default; `round` must be explicit and is logged).
- Effects must be verified: ambiguous multi-coefficient designs require an
  explicit `coefficient` or `contrast`; design rank, alias/constant predictors
  and contrast estimability are checked; failures are explicit errors.
- Steps read only active manifest-declared files (`files`/`file_sizes`);
  stale/foreign files are rejected or reported. Unavailable sources/metrics are
  explicit `NA`/`skipped (...)`/`failed (...)`/`unavailable` statuses, not zeros.
- Fallbacks (DESeq2 `apeglm`→MLE, counts-cache fallback, annotation fallback,
  `consistency` waivers, etc.) are recorded in manifests, reports and
  `run_manifest.json` warnings/fallbacks.
- Reports and HTML outputs are self-contained where documented; they are not
  a substitute for inspecting `*_issues.tsv`, warnings and manifests.

## Differential expression (`modern_de` and legacy `de`)

**Status:** implemented (legacy `de` for legacy organisms; `modern_de` for any
organism).

- **Inputs and expression scale:** raw counts are validated by `count_io.R`
  (gene × sample per-sample files or `counts.table`, optional merged samples
  with `merge_samples_separator`). For legacy organisms `modern_de` can read
  `CPMs.tsv`/`Startup.Data.rds`; for non-legacy organisms CPM is computed from
  validated raw counts with `edgeR::filterByExpr` filtering and written to
  `cpm_matrix.tsv`. Counts/CPM alignment is checked explicitly; genes present
  only in one source are logged or cause an error as specified.
- **Models and effects:** design formulas/coefficients/contrasts/reference
  levels are resolved consistently for DESeq2 and limma. The verified design
  and effect (including `effect_description`, contrast/coefficient and the
  gene-universe hash) are written to `modern_de.manifest.json`.
- **DESeq2:** when the tested effect maps to a named DESeq2 coefficient,
  `apeglm` shrinkage is applied (`de_deseq2_apeglm.tsv`). A contrast without a
  single equivalent coefficient cannot use `apeglm`; the pipeline writes MLE
  log2FC (`de_deseq2_mle.tsv`) and records the requested method, actual
  estimate and reason in `deseq2_shrinkage`. p-values/padj come from the
  DESeq2 MLE test; shrinkage is not independent validation.
- **limma:** `limma-voom` and `limma-trend` model the same design matrix and
  effect. When the effect has multiple non-intercept coefficients it must be
  explicitly declared, and limma/Trend apply the same contrast mapping as
  DESeq2; non-estimable effects fail explicitly.
- **Two-sample descriptive mode:** when only two samples/one comparison are
  available, RTrans may produce an explicitly descriptive
  `two_sample_log2fc_only` table (`de_log2fc_only.tsv`) without p-values.
  Enrichment/volcano/ranking paths skip or separate such models; p-values are
  never fabricated.
- **Gene sets and enrichment:** `fgsea`, `GSVA`, `ssGSEA` use TERM2GENE sets
  from the annotation cache (MSigDB Hallmark for `msigdb: true` animals or
  organism-profile collections). Set-size filters and collection statuses
  (`ok`, `skipped (...)/failed (...)`) are recorded. ORA/enrichplot consumes
  only the active DE manifest and declared tables; it never scans directories.
  Empty/unavailable collections are not reported as zero enrichment.
- **MSigDB species (issue #65):** the MSigDB species is resolved from
  `org$msigdb_species` through a shared alias/scientific-name resolver (with a
  recognizable profile-code fallback; no silent fallback to human). Supported
  examples include human/mouse/rat/fly/zebrafish/worm and other msigdbr
  species; `fly`/`worm` map to the scientific names accepted by `msigdbr`.
  Unsupported or missing species fails explicitly before writing stage outputs
  or cache keys. The cache key includes database mode and canonical species
  (`resources/cache/msigdb/msigdb_msigdbr_<species>_<collection>.rds`), and the
  requested/resolved species, `msigdbr` query argument and database mode are
  recorded in the gene-set state, stage manifest and final `modern_de` manifest.
  `enrichplot_viz` uses the same resolver.
- **Limitations:** statistical results are associations under the assumed
  model (negative binomial for DESeq2, limma variance models); they are not
  causal claims. Design/confounding limitations are diagnosed in QC but not
  automatically corrected. The legacy `de` path (edgeR QLF) remains tied to
  legacy organisms; the two stacks are not interchangeable validation.

## QC and design diagnostics (`qc`)

**Status:** implemented (default `steps.qc: true`; advisory).

`qc` computes library sizes/detected genes, PCA/MDS, sample correlations and
hierarchical clustering, metadata gaps, pairing/confounding diagnostics,
design rank/estimability and paired-design diagnostics (when configured).
Flags are advisory: samples are preserved (no deletion or imputation), and
thresholds overrides/definitions are written to `qc_thresholds.tsv`,
`warning_summary.tsv`, `qc_report.html` and `qc.manifest.json`. Confounding
metrics (Spearman, Cramér's V, correlation ratio η²) and z-score outlier flags
are screening heuristics, not formal causal or hypothesis tests. Repeated
metadata profiles/pairing candidates are informational.

## Method comparison (`de_comparison`)

**Status:** implemented (issue #16; `steps.de_comparison`, requires
`modern_de`).

- Compares DESeq2 (apeglm or explicit MLE), limma-voom and limma-trend on the
  same active manifest-declared effect; genes are matched exactly by `gene_id`,
  and effect direction is verified from the manifest before comparison.
- Metrics include Pearson/Spearman/Kendall correlations, sign disagreements,
  significant-set intersection/Jaccard and UpSet-style intersections at
  explicit thresholds (`padj < padj_cutoff`, `|log2FC| >= lfc_cutoff`;
  defaults 0.05 and 1.0).
- **LFC column policy (issue #64):** significance, overlap/Jaccard, UpSet
  intersections and sign-disagreement metrics use `threshold_lfc_column`:
  unshrunken `log2FoldChange_MLE` for DESeq2+apeglm when present, the
  `log2FoldChange` column for explicit `de_deseq2_mle.tsv`, and `logFC` for
  limma. Correlations/effect-size summaries use `effect_lfc_column` (shrunken
  `log2FoldChange` for apeglm). Older apeglm tables without
  `log2FoldChange_MLE` fall back to shrunken `log2FoldChange` only with an
  explicit warning and `threshold_lfc_fallback=TRUE`/note. The actually used
  columns and policy are recorded in `de_method_overview.tsv`,
  `de_method_pairs.tsv`, `de_sign_disagreements.tsv`,
  `de_comparison_thresholds.tsv`, `de_comparison.html` and
  `de_comparison.manifest.json`. p-values still come from the DESeq2 MLE test.
- **Critical limitation:** agreement among methods on the same samples is
  **not independent validation** (RU: «согласие методов не является
  независимой валидацией»). All methods reuse the same counts, samples,
  design and target effect and differ only in estimator/variance model.
  Independent validation requires new samples/experiments or orthogonal
  measurements. This caveat is repeated in the HTML, manifest, Quarto reports
  and documentation.
- Missing methods/genes are shown as explicit statuses/`NA`, not zero-filled.

## Excel workbooks (`de_excel`)

**Status:** implemented (issue #27; `steps.de_excel`, requires `modern_de`).

- Pure Python/xlsxwriter per-model and joint workbooks read only active
  manifest-declared inputs; missing values are explicit `NA`. Legacy-only
  models without an active `modern_de` manifest are marked `unavailable`; an
  explicit legacy `CPMs.tsv` fallback is recorded when used.
- Joint Top-N ranking uses only inferential methods with
  `padj < padj_threshold` and `|log2FC| >= lfc_threshold`, ranked by
  `n_models_significant`, `n_methods_significant`, `min_padj`,
  `max_abs_log2FC`, `gene_id`. Excluded genes and truncation/limits
  (`max_models`, `max_genes`, `max_formatted_cells`) are reported explicitly.
- Two-sample descriptive models have `descriptive; no p-values`, are kept
  separate (`LogFC_descriptive`) and are never presented as significant.
  Directions and units are labelled per column; mixed directions trigger an
  explicit warning (`multiple_directions`).
- **Limitations:** Excel workbooks are descriptive/reporting products, not
  independent statistical tests; formatting caps do not change underlying TSV
  results, which remain the primary machine-readable outputs.

## Cross-model analysis (`cross_model`)

**Status:** implemented (issue #17; comparability fingerprints issue #39).

- Summarizes active `modern_de.manifest.json` models only; inferential and
  descriptive two-sample models are never mixed in matrices, correlations,
  clustering or significant-gene intersections. Missing genes/values stay `NA`.
- Comparability fingerprints hash normalized design formula/columns/covariates,
  sample set and gene universe; pairwise comparisons are marked
  `comparable`/`comparability_status` with a **warn-and-retain** policy
  (`incomparable_model_pair`, `comparability_unknown_pairs`). Pairs are flagged,
  not silently removed; filter `comparable == TRUE` for direct comparisons.
- **Limitations:** a matching fingerprint confirms only that recorded design,
  covariates, sample membership and gene universe match. It does **not**
  guarantee the same effect direction (checked separately), estimator/shrinkage
  equivalence, power, significance or absence of unrecorded confounders. Cross-
  model correlations and intersections are exploratory summaries, not causal
  or independent-validation evidence.

## Annotation coverage and identifier mapping (`annotation_coverage`)

**Status:** implemented (issue #15; default included in `all`).

- Reports per-collection/source status, term/gene/pair counts, duplicates,
  ambiguous `term_id`, coverage of `annotation.tsv` and input gene universe,
  mapping fractions, set-size distributions/filtered counts, and resource/R
  package versions.
- Missing/unavailable sources keep explicit statuses and `NA` metrics (never
  zero); empty collections (file exists, no pairs) are reported as
  `empty collection (0 pairs)` with real zero counts. Low enrichment may reflect
  incomplete annotation (e.g. a custom genome with only InterPro); coverage
  helps separate that from biological signal.
- **Limitations:** coverage measures annotation completeness/mapping quality;
  it does not validate gene-level identifiers against external databases beyond
  declared sources and does not correct annotation bias in enrichment tests.

## Gene search and gene card (`gene_lookup`)

**Status:** implemented (issue #19; `steps.gene_lookup`, requires `modern_de`).

- Builds an offline index/card from active `modern_de` manifests and declared
  files, optional `de_comparison`, `wgcna`, `annotation_coverage` and
  annotation cache. Search matches stable `gene_id` (exact/normalized
  casefold+trim, including unversioned Ensembl ID), symbol, aliases/synonyms
  and Entrez; ambiguous matches return candidate lists and unknown IDs return
  explicit `not found`.
- Expression summaries use CPM/`log2(CPM+1)`; DE results preserve method
  direction/status and mark descriptive two-sample results as no-p-values.
  Sample-level expression embedding has an explicit budget with a recorded
  `sample_level_embedded=false` reason when exceeded. External links are
  deterministic and marked `unavailable` when the required ID/profile is
  missing.
- **Limitations:** alias/symbol matching can be ambiguous; always verify the
  candidate's `gene_id`, biotype and description. External links depend on
  organism profile/ID availability and are not fetched live. Optional family
  membership comes only from the manifest-declared `gene_families` tables and
  is explicitly `not available` when that step is disabled or invalid.

## External gene-family sources (`gene_families`)

**Status:** implemented (issue #60; `steps.gene_families` default true).

- Resolves external family assignments and writes normalized manifest-declared
  tables (`results/gene_families/gene_families.tsv`, `family_index.tsv`,
  `gene_families.manifest.json`). Built-in sources: HGNC Gene Groups (human
  default; Ensembl paralogues for human are explicit due to slow full-genome
  BioMart queries), Ensembl BioMart within-species paralogue connected
  components (other Ensembl main/plants/fungi/metazoa datasets), AmaranthusGDB
  eggNOG-mapper
  `eggNOG_OGs`/`PFAMs` and MapMan bins from the annotation cache, plus
  `custom_table` (TSV/GMT) and `import_orthogroups` (OrthoFinder wide
  including single-species 2-column files, long, or eggNOG-mapper TSV with a
  real `#query` header) for any organism. Shared-database builds normalize
  Orthogroups gene IDs with the same rules as the collapsed proteome, warn on
  unmapped references and reject zero-membership imports/empty databases; in
  `auto` mode a proteome SHA-256 mismatch or zero-mapped direct lookup falls
  back explicitly to DIAMOND (recorded in `fallbacks`/warnings), while explicit
  `sources` lists remain authoritative and unrelated provider errors are not
  masked as fallbacks.
- Raw downloads are cached under `resources/annotation_cache/<code>/families/`
  with URL/archive, release, fetch date, SHA-256, tool version and
  mapped/unmapped/ambiguous counts. Ensembl release pins can be checked
  explicitly; missing annotation cache or unavailable sources produce explicit
  statuses, never fabricated memberships. The report steps read only the
  normalized result files (no network at report time).
- **Limitations:** source coverage depends on organism and external service
  availability; Ensembl paralogue groups are connected components with
  generated labels (smallest member gene_id), not curated family names; custom
  and linum organisms need explicit user imports; multi-source membership is
  kept separate by `family_source` and never merged across sources; no
  evolutionary orthology inference is performed beyond the declared source.

## Unified overview and findings (`overview`)

**Status:** implemented (issue #61; `steps.overview` default true).

- Generates the offline entry point `results/index.html` plus
  `results/overview/` (`overview_data.json`, `findings.tsv/json`,
  `family_summary.tsv`, `overview.manifest.json`) only from active
  manifest-declared outputs and cached/declared family tables. Findings
  combine biological candidates (`shared_hit`/`robust_hit`, `top_effect`,
  `method_disagreement`, `family_candidate`) and QC/data/method items
  (`qc_warning`, `design_warning`, `comparability_issue`, `annotation_gap`,
  `missing_or_skipped_source`, `family_source_unavailable`, `truncation_note`).
- Descriptive two-sample models never generate significance/top findings;
  inferential gene findings use the documented method priority per model and
  preserve all method evidence. Thresholds/caps are read from `overview:` and
  all truncation is recorded in the manifest.
- **Limitations:** findings are deterministic aggregations of existing
  statistical results, not a new hypothesis test or independent validation;
  shared hits across models/methods on the same samples are not independent
  replication; `family_candidate` counts are descriptive and size-biased
  (denominators are shown, no enrichment p-value); the overview links to
  detailed reports rather than replacing them; browser interaction is verified
  with automated offline contract tests plus manual checking.

## Offline dashboard (`dashboard`)

**Status:** implemented (issue #18; `steps.dashboard` default true).

- Generates a self-contained offline HTML/JS dashboard plus
  `dashboard_data.json` and manifest from active manifest-declared inputs.
  Missing/broken manifests, undeclared tables, unsupported/not-run methods and
  descriptive two-sample models get explicit statuses; `NA`/`NaN` stay
  `null`/`NA`. Data caps/truncation (`max_volcano_points`, `max_heatmap_genes`,
  `max_geneset_heatmap_rows`, `max_table_rows`) are recorded with
  `total_rows`/`shown_rows`/`truncated`/`strategy`; no silent truncation.
- **Limitations:** dashboard is a client-side viewer over capped/precomputed
  data, not a statistical reanalysis engine; browser interaction/accessibility
  is verified manually/server-side in addition to automated contract tests.

## WGCNA

**Status:** implemented (enabled by `steps.wgcna: true` and `wgcna_groups`).

- Uses `CPMs.tsv` for legacy organisms and validated raw counts (cached or
  direct) plus modern annotation for other organisms. Module assignments and
  manifest sizes are checked by `check_results`.
- **Limitations:** WGCNA is exploratory co-expression analysis; module
  detection depends on feature selection, soft-threshold choice and sample
  size. Module–trait correlations are associations, not causal effects or
  validation of differential expression.

## Paired and repeated-measures designs (`paired`)

**Status:** opt-in (issue #22). Requires `paired.subject_column` with non-empty
subject IDs in all samples; never inferred from random metadata columns.

- Subjects are modelled as categorical **fixed effects** (subject blocking) in
  the design matrix (`~ Subject + Condition`, `~ Subject + Time`, ...).
  Paired contrasts estimate within-subject condition/time effects; subject
  terms are nuisance/blocking terms and cannot be the tested effect.
- Supported designs: complete paired, unbalanced/missing pairs (complete
  predictor rows; rank-deficient/non-estimable effects fail explicitly),
  repeated measures (>2 observations/levels), and duplicate subject × condition
  cells (preserved as observations, flagged in QC/manifests). Missing pairs are
  not imputed; repeated observations do not receive a special within-subject
  covariance structure beyond fixed subject effects.
- **Limitations:** random effects and correlated blocking (e.g. limma
  `duplicateCorrelation`, mixed models) are **not implemented**; only
  `subject_effect: fixed` is accepted. Inference is conditional on observed
  subjects and does not generalize to new subjects. Observations are assumed
  independent conditional on subject fixed effects and covariates; between-
  subject covariates constant within subjects are non-estimable with subject
  fixed effects (flagged as confounding). Two-sample descriptive mode is
  disabled for paired models. Large subject counts increase design-matrix size
  proportionally; QC emits `design_large_paired_fixed_effects` at >= 64
  subjects / >= 65 coefficients (or >= 16384 matrix cells) and `modern_de`
  logs/records the same practical threshold (not a hard failure). Scaling
  benchmark results and the `limma::duplicateCorrelation` feasibility/decision
  note are in `docs/validation/paired_design_scaling.md` and
  `docs/validation/paired_random_effects_assessment.md`.

## Survival analysis

**Status:** opt-in (issue #24). Without a `survival:` block the step is skipped
with `not_configured` and does not affect `all` or existing configs.

- **Mandatory metadata (no guessing):** `time_column`, `time_unit`
  (days/weeks/months/years, never converted), `event_column`, `event_codes`
  and `censor_codes` (disjoint). Optional `event_time_column` (follow-up time
  plus event time; conflicts excluded), `time_unit_column`, `subject_column`,
  `group_column`, `covariates`/`reference_levels`. Invalid/conflicting records
  (bad/negative/zero times, unknown codes, event after follow-up, non-empty
  event time for censored records, duplicate subject/sample, missing
  covariates) are listed in `survival_issues.tsv` and excluded without
  imputation; too few valid samples/events triggers an explicit error.
- **Model:** separate right-censored Cox proportional hazards model per gene
  (`survival::coxph`, ties `efron`/`breslow`) for continuous `log2(CPM + 1)`
  expression (CPM from validated raw counts, prior count 1), optionally with
  covariates. Reports coefficient, hazard ratio per 1 unit log2(CPM+1), SE, z,
  two-sided Wald p, Wald CI (`ci_level`), BH FDR across all tested genes,
  explicit statuses (`ok`, `skipped_constant_expression`, `error`,
  `not_estimable`). Significance uses only `padj <= padj_cutoff`.
- **Diagnostics:** events per variable (`low_epv` < 10 heuristic), convergence
  warnings/statuses, heuristic separation flag, and `cox.zph(transform="km")`
  for top genes (`survival_ph_diagnostics.tsv`). Optional group analysis uses
  only a pre-specified `group_column`: Kaplan-Meier medians and log-rank test
  (or explicit `not_testable` with too few groups/events). Continuous
  expression is **not** dichotomized.
- **Assumptions/limitations:** right censoring assumed independent
  (non-informative); competing risks and left truncation/delayed entry are not
  modelled; time-varying covariates are unsupported; time units are not
  converted; proportional hazards is assumed for each gene model (diagnostics
  do not prove absence of violation); continuous expression enters linearly in
  log-hazard; missing values are complete-case without imputation; results are
  associations, not causal effects.

## Time-course analysis

**Status:** opt-in (issue #23). Without a `time_course:` block the plan reports
`not_configured`; `steps.time_course: true` without the block is a validation
error. Time metadata is never inferred from column names or `paired:`.

- **Metadata:** finite numeric `time_column`, explicit `time_unit`
  (hours/days/weeks/months/years, no conversion). Optional strictly increasing
  `timepoint_order` must cover observed values; listed-but-absent values are
  flagged `missing_timepoint`. `subject_column` (falls back explicitly to
  `paired.subject_column`, conflicts are errors), fixed `subject_effect`,
  optional `group_column`, `covariates`/`reference_levels`. Records with
  missing/invalid metadata or duplicate subject × timepoint are excluded into
  `time_course_issues.tsv` (never imputed); sparse timepoints/cells are warnings
  (`sparse_timepoint`, `sparse_timepoint_group`).
- **Hypotheses and models:** `time_effect` (linear on actual numeric time
  values or natural cubic spline `ns(time, df=spline_df)`), `group_by_time`
  (group-specific trends vs an explicit reference group), `within_subject_time_effect`
  (fixed subject effects; explicit `not_applicable` without repeated subjects),
  and `timepoint_contrasts` (later timepoints vs the first ordered observed
  timepoint). Expression is `log2(CPM + 1)`; gene-wise OLS models use explicit
  design matrices, partial t/F tests and BH FDR with selectable scope
  (`time_course.padj_scope: per_hypothesis` default, or `global` pooled across
  all tested gene × hypothesis/contrast rows; recorded in manifest/methods/HTML).
  Constant genes are `skipped_constant_expression`; rank-deficient designs get
  explicit `not_estimable_*` statuses and `NA` p-values. Sensitivity
  diagnostics (`time_course_sensitivity.tsv`, manifest/HTML) flag small/sparse/
  unbalanced designs and mark inference as exploratory (`inferential_support:
  exploratory_only`) when warning rows are present.
- **Validation:** concordance against limma-trend on the reference fixture and
  a deterministic 1500-gene × 36-sample synthetic dataset is reported in
  `docs/time_course_validation.md` and `docs/validation/concordance_report.md`
  (effects agree r=1.0; t-statistics r≈0.997–0.999; significant-set Jaccard
  0.855–0.947; p/FDR differences reflect limma empirical-Bayes moderation).
- **Limitations:** small/unbalanced samples, sparse and missing points are
  flagged, not imputed; fixed subject effects do not replace random/mixed
  models; between-subject covariates constant within subjects are collinear
  with subject fixed effects (`not_estimable_rank_deficient`); models assume
  independent errors (no repeated-measures covariance); BH FDR scope is either
  within each hypothesis or global only when explicitly selected; linear/spline
  OLS on log2(CPM+1) is not a count-aware empirical-Bayes method and flagged
  small/sparse designs should be interpreted as exploratory; irregular/extreme
  schedules require cautious interpretation; results are associations, not
  causality.

## Advanced interpretation steps (`advanced_steps`, opt-in)

**Status:** opt-in; exploratory where explicitly labelled. Detailed inputs,
configuration, outputs and caveats are in
[docs/advanced_steps.md](advanced_steps.md).

- **Manifest status schema (issue #69):** advanced-step manifests use explicit
  `status`/`status_detail` values `ok`, `partial`, `empty`, `unavailable`,
  `error` and `skipped`, derived from actual essential inputs and result rows
  (not hard-coded `ok`). Missing essential inputs are `unavailable`, zero
  result rows are `empty`, warning-severity warnings with non-empty results are
  `partial` (info warnings such as ignored metadata columns do not downgrade
  `ok`), and exceptions write an `error` manifest. `reporting_checklist` reads
  the manifest status/detail and exposes non-`ok` states as warnings/errors;
  `run_manifest` ingests non-`ok` advanced manifests into warnings/fallbacks.
- **`plant_annotation` (rule-based TF/CAZy):** heuristic rule-based functional
  annotation (with optional PlantTFDB/CAZy/MapMan mapping or orthology priors);
  manifests/tables carry `method_class`/`evidence_level=exploratory` and
  `caveats`. TF and CAZy calls are heuristic evidence, not validated
  enzymatic/regulatory assignments.
- **`regulator_activity`:** TF activity uses a mean-z/mean-rank heuristic with
  normal-approximation p-values that ignores correlation among target genes and
  is not validated ULM/AUCell. Legacy columns (`ulm_score`, `aucell_score`, etc.)
  are kept for backward compatibility but are heuristic proxies; tables also
  carry `heuristic_*` columns plus `method_class`/`evidence_level=exploratory`.
  Manifests record `prior_provenance`/`prior_source` (e.g.
  `plantregmap_orthology` is a coarse many-to-many orthology prior copied
  across TFs in an orthogroup; co-expression prior is an unvalidated proxy)
  and explicit caveats.
- **`isoform_dtu`:** exploratory limma transcript-level DE and transcript-usage
  sensitivity analysis, **not** a formal DTU test (DRIMSeq/DEXSeq/stageR are not
  implemented). When transcript counts are generated from BAMs,
  `GenomicAlignments::summarizeOverlaps` uses `mode="Union"`,
  `ignore.strand=TRUE`, `singleEnd=FALSE`, `inter.feature=FALSE` (overlapping/
  antisense transcripts are not resolved and no fragment-length/paired-end
  model is applied). Transcript-table sample columns are restricted to declared
  sample IDs (samples table / `modern_de` `samples_used`); arbitrary metadata
  columns are ignored and recorded. NA/non-finite transcript counts are not
  zero-imputed: rows are excluded (`na_policy=exclude_rows`) and counted in the
  manifest. Outputs/manifests carry exploratory labels and caveats.
- **UI scope:** `overview`, gene cards and `dashboard` currently do not display
  `plant_annotation`, `regulator_activity` or `isoform_dtu` results; their
  exploratory labels/caveats live in the advanced manifests/tables and
  `reporting_checklist` (a future UI consumer must propagate them).

## Run provenance, comparison and publication

**Status:** implemented (issues #12, #20, #21).

- `run_manifest` records resolved config/plan, environment lock/runtime and
  package versions, annotation versions, input/artifact SHA-256 and sizes,
  git state, timings, warnings/fallbacks and validation; unavailable
  git/R/metadata/timings are explicit `unavailable`, never invented. Run
  archives store manifests/config/plan/lock snapshots, not result tables.
- `rtrans compare` compares two runs with explicit compatibility checks
  (organism, method mode, effect/contrast/direction, design, two-sample groups,
  units, artifact integrity). Incompatible or integrity-problem cases return
  status `incompatible` (exit 2) rather than quietly correlating mismatched
  effects; descriptive two-sample comparisons have no significance claims.
  Correlations/overlap comparisons are not independent validation.
- `publication` generates Methods/software/BibTeX/supplementary tables from
  actual run facts; disabled/skipped/failed steps are listed separately and
  never described as performed; versions are taken from `run_manifest`/lock
  files or marked `not_recorded`/`not_available`.

## Experimental capabilities

- **Custom gene sets and ID/orthology mapping (issue #28):** declarative
  `custom_gene_sets`/`id_mappings` are implemented and tested, but remain
  experimental: external mappings (especially DIAMOND orthology projection)
  must be validated for the organism/annotation release; missing mappings or
  DIAMOND executable are reported explicitly (`skipped (...)`), never silently
  substituted. Set lineage/provenance is recorded in
  `annotation.manifest.json`/`annotation_coverage`.
- **Benchmark tooling (issues #11/#33):** fixture profiles, `benchmark_summary`
  and counts-cache benchmarks are optional/exploratory and outside `all`.
  Measured baselines are observations on a specific server/date/environment;
  requested resource defaults are not guaranteed runtimes. Unattributable
  timings are excluded from aggregates with explicit issues.

## Feasibility-only modules

**Status:** feasibility-only scoping modules for issues #25 and #26; **not
pipeline steps**. They do not alter the default DAG, `all`, `modern_de_all`,
the config schema or R code.

- **Issue #25 — alternative splicing (feasibility-only):** scoping note
  [feasibility/alternative_splicing.md](feasibility/alternative_splicing.md),
  fixture `tests/fixtures/splicing/`, standalone validator
  `workflow/scripts/splicing_feasibility.py`. Decision: **NO-GO for the core**
  (`all`/`modern_de_all`); conditional **GO** only for a future separate
  optional `splicing` module after extending exon/transcript annotation,
  separate environment, explicit input-type diagnostics (exon/transcript/
  junction counts or BAM/FASTQ; gene-level counts are not a valid fallback),
  ID/version alignment without silent version stripping, replicate/block
  design and server validation. The validator checks PSI from junction counts
  and emits explicit diagnostics (e.g. `SPLICING_NO_SPLICE_INPUTS`,
  `SPLICING_ID_VERSION_MISMATCH`, `SPLICING_INSUFFICIENT_REPLICATES`).
- **Issue #26 — multi-omics integration and sample alignment
  (feasibility-only):** scoping note
  [feasibility/multi_omics.md](feasibility/multi_omics.md), fixture
  `tests/fixtures/multi_omics/`, standalone validator
  `workflow/scripts/multi_omics_feasibility.py`. Decision: **NO-GO for the
  single-assay core**; conditional **GO** only for a future separate optional
  `multi_omics` prototype after a canonical sample registry, explicit
  matched/unmatched/alias rules, assay metadata, feature mapping with
  versions/ambiguity, missing-data masks (no silent zero-fill/imputation),
  provenance/checksum contracts and a limited integration method. The
  validator checks sample/feature alignment, missing masks and provenance
  checksums and emits explicit diagnostics.
- Both notes document resource estimates, validation criteria, open questions
  and proposed contracts; see [feasibility/README.md](feasibility/README.md).
