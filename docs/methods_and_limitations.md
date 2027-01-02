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
- **Display vs analysis (issue #50):** localization changes only UI labels and
  display formatting (English default; Russian selectable). Analytical values,
  row ordering, NA semantics and machine-readable TSV/JSON stay unchanged;
  Russian display grouping/decimal/date formats are presentation-only, while
  machine outputs keep ISO/raw values.
- **Shareable report copies (issue #52):** `reporting.redaction` is opt-in for
  report copies/HTML; local raw `results/` tables stay untouched by default.
  Redaction masks configured/auto-detected identifiers and phenotype fields in
  tables, embedded JSON/chunks, tooltips/links and manifests, but is not a
  substitute for access control and does not re-render raster plots (see
  [report_redaction.md](report_redaction.md)).

## Minimal input contract and safe defaults (issue #93)

**Status:** implemented.

The canonical minimal project requires only `species` (+ optional `organism`
profile), `results_dir`, `samples`, `counts` (either directory `counts.dir` +
`counts.suffix` or a single matrix `counts.table`) and `models` (non-empty list
with `name`/`slug`, explicit `formula`/`coefficient`/`contrast` where needed).
All other sections are optional with safe defaults: legacy `parameters_file`,
annotation pins, `annotations`/`analyses_groups`/`wgcna_groups`,
enrichment/gene-set settings, reports and all opt-in blocks. Opt-in steps stay
disabled with explicit skip reason codes unless configured. Without
`parameters_file`, legacy Excel-based steps (`prepare`, `de`, legacy
enrichment/profiles/summaries) are skipped with the explicit
`missing_legacy_parameters` code; `modern_de` computes CPMs from raw counts
instead of silently requiring the legacy workbook. Missing-field and
unknown-key validation errors list the required contract and optional sections,
and `--json` reports include a machine-readable `minimal_contract` block. The
committed example `examples/minimal_project/` validates and plans offline
without downloads or optional blocks; existing full/legacy configurations with
`parameters_file` and explicit step flags remain valid. See
[user_guide.md](user_guide.md) and
[configuration_reference.md](configuration_reference.md).

## Per-model configuration overrides (issue #92)

**Status:** implemented.

`model_overrides:` is an explicit, opt-in mapping keyed by model slug that can
set a whitelisted subset of model-scoped analysis/report options:
`modern_de.features`, `modern_de.gene_sets`, `de_comparison` thresholds and
consensus settings, and `de_excel` thresholds, `top_n`, limits and compact
visual options. Precedence is base config -> profile/registry defaults ->
`model_overrides`; overrides never mutate global config or other models.
Unknown models/keys, non-whitelisted/global keys (inputs, samples, counts,
resources, steps, model design, cross-model/report settings, joint-workbook
gene selection), wrong types/values and conflicts are rejected with actionable
errors; range/conflict warnings (e.g. consensus thresholds while disabled,
Top-N capped by `max_genes`, `padj_threshold: 0`) are recorded rather than
silently dropped.

Effective per-model configuration, diff vs base/profile-derived config, applied
overrides, canonical SHA-256 hashes and whitelist version are recorded in the
analysis plan/`rtrans plan`, per-model manifests (`modern_de`, `de_comparison`,
`de_excel`), `run_manifest.json` and report parameters so reruns are auditable
and invalidated when overrides change. Missing/`null`/empty `model_overrides`
is an explicit no-op with unchanged previous behaviour. Per-model overrides
change analytical/report thresholds and options for the named model only; they
are not a substitute for documenting model-specific decisions in the analysis
report, and joint `de_excel` Top-N sheets/global limits remain study-wide (the
joint manifest records effective per-model options and an explicit
`model_overrides_applied` warning). See [model_overrides.md](model_overrides.md)
for the exact whitelist and non-overridable keys.

## Differential expression (`modern_de` and legacy `de`)

**Status:** implemented (legacy `de` for legacy organisms; `modern_de` for any
organism).

- **Inputs and expression scale:** raw counts are validated by `count_io.R`
  (gene × sample per-sample files or `counts.table`, optional merged samples
  with `merge_samples_separator`). For legacy organisms `modern_de` can read
  `CPMs.tsv`/`Startup.Data.rds` when the legacy prepare step is enabled and
  `parameters_file` is configured; otherwise (and always for non-legacy
  organisms) CPM is computed from
  validated raw counts with `edgeR::filterByExpr` filtering and written to
  `cpm_matrix.tsv`. Counts/CPM alignment is checked explicitly; genes present
  only in one source are logged or cause an error as specified.
- **Models and effects:** design formulas/coefficients/contrasts/reference
  levels are resolved consistently for DESeq2, limma and edgeR QL. The verified
  design and effect (including `effect_description`, contrast/coefficient and
  the gene-universe hash) are written to `modern_de.manifest.json`; ambiguous
  multi-coefficient designs require an explicit `coefficient`/`contrast`, and
  non-estimable effects fail explicitly.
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
- **edgeR QL (issue #73):** `modern_de.features: [edger_ql]` (opt-in) runs the
  edgeR quasi-likelihood GLM F-test (`de_edger_ql.tsv`): the shared validated
  counts are wrapped in `DGEList`, TMM-normalized (`normLibSizes`, with an
  explicit recorded `calcNormFactors` compatibility fallback only when an older
  edgeR lacks `normLibSizes`), then `estimateDisp(..., robust=TRUE)`,
  `glmQLFit(..., robust=TRUE, legacy=FALSE)` and `glmQLFTest` for the resolved
  coefficient or contrast (forward/reverse contrasts and interaction
  coefficients use the same effect resolution as limma). `topTags(...,
  n=Inf, adjust.method="BH", sort.by="none")` is written with harmonized
  columns `gene_id, logFC, logCPM, F, pvalue, padj, symbol, biotype` (edgeR
  `logFC` is log2; `FDR` maps to `padj`; rows ordered by `padj` with NA last).
  Package version/provenance, TMM normalization, robust/legacy/dispersion/test
  settings, effect/coefficient/contrast and output file are recorded in the DE
  state, DE stage manifest and final `modern_de.manifest.json`. edgeR/QL
  failures are explicit errors; there is no silent fallback to limma/DESeq2.
  Agreement with DESeq2/limma on the same counts/design reflects estimator and
  variance-model sensitivity, **not independent validation**.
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
- **Correlation-aware gene-set tests (opt-in, issue #77):** `camera`, `fry` and
  `roast` share one TMM-normalized `edgeR` `DGEList` built from `counts_nz` and
  the active design samples (`normLibSizes` with guarded `calcNormFactors`
  fallback, `estimateDisp`), and use the same active design/contrast/coefficient
  (including interactions) as DE. `camera` estimates per-set inter-gene
  correlation (`inter.gene.cor = NA`, `use.ranks = FALSE`,
  `allow.neg.cor = FALSE`), `fry` records seed 42, and `roast` records seed 42
  and `nrot = 1999` (self-contained rotation caveats: resolution bounded by
  `nrot`, not equivalent to gene-sampling GSEA). Collections are filtered to
  5–500 genes (15–500 for MSigDB/GO), with excluded small/large/empty sets and
  missing genes recorded. Singular/rank-deficient designs, missing active
  samples and non-estimable effects are skipped explicitly; two-sample
  descriptive models skip all five opt-in features. `kegga`/`goana` are
  ORA-like thresholded hypergeometric tests (DE table chosen deterministically
  edgeR QL > DESeq2 > limma-voom > limma-trend, FDR < 0.05), not equivalent to
  GSEA/`camera`/`fry`: `kegga` requires an organism KEGG mapping (cached
  TERM2GENE or KEGG REST with configured species code and Entrez IDs), and
  `goana` requires a supported `org.*.eg.db` + `GO.db` + Entrez IDs; otherwise
  they are explicitly `skipped (not applicable: ...)` and never fall back to
  human. Outputs `camera_*`, `fry_*`, `roast_*`, `kegga_*`, `goana_*` are
  separated from fgsea/GSVA/ssGSEA; harmonized columns, thresholds/API
  settings, sources/versions and package versions are recorded in
  `geneset_settings` and collection status rows. Details:
  [correlation_aware_genesets.md](correlation_aware_genesets.md).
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
  model (negative binomial for DESeq2, quasi-likelihood negative binomial for
  edgeR QL, limma variance models); they are not causal claims.
  Design/confounding limitations are diagnosed in QC but not automatically
  corrected. Agreement between DESeq2, limma and edgeR QL on the same counts,
  samples, design and target effect is estimator/variance-model sensitivity,
  not independent validation. The legacy `de` path (edgeR QLF) remains tied to
  legacy organisms and is not interchangeable validation of `modern_de`.

### Correlation main-test mode (`modern_de.correlation`, issue #88, opt-in)

`modern_de` can run a correlation-based main test for a validated numeric
predictor: `spearman`, `pearson` or `log_pearson`
(`log2(CPM + pseudo_count)` vs
`log2(predictor * main_component_ratio + main_component_additive)`).  Missing
values are handled listwise per gene with the used `n` recorded (no
imputation); constant/insufficient genes get explicit status/NA; BH FDR is
computed across finite p-values.  Precomputed correlation tables are accepted
only with the strict schema `gene_id`, `r`, `p` plus optional `n`, `method`;
their SHA-256 and method are recorded and padj is recomputed by BH.
`de_correlation.tsv` reports `corr_r`, `p_value`, `padj`, `n`, `method` and
correlation-specific metadata; `r` is **never** labeled or compared as
log2FC (de_comparison/cross_model/enrichplot/gene_lookup/overview show
correlation fields or explicit not-applicable states).  Interpretation limits:
correlation is not causation, continuous predictor/linearity/outlier
assumptions apply to Pearson/log-Pearson, Spearman ties use average ranks,
missing data reduce per-gene n, and multiple testing covers tested genes only
(see [correlation_test_mode.md](correlation_test_mode.md)).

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
- **Optional sex-check and sample-identity diagnostics (issue #46):**
  `qc.sex_check` is opt-in and uses validated X/Y marker panels only for
  profiles that declare them (`human`, `mouse`); other organisms or missing
  marker genes get explicit `not_applicable` status, never guessed markers or
  silent human fallback. Biological sex metadata accepts only explicit
  `male/m`/`female/f` tokens (`metadata_unavailable`/`metadata_ambiguous`
  otherwise), reports `concordant`/`mismatched`/ambiguous states and never
  removes or renames samples. `qc.sample_identity` is opt-in and flags
  unexpected high-similarity/duplicate-expression pairs above configured
  thresholds while excluding self-pairs and marking expected pairs (shared
  metadata profile or paired subject) separately. Limitations: marker panels
  depend on species/assembly/gene-ID symbols and are tissue/developmental-stage/
  hormonal-status sensitive; sex-chromosome anomalies are not diagnosed;
  identity checks use top-variable genes and cannot catch all swaps between
  very similar samples/replicates/clones. Details: [qc_sex_swap.md](qc_sex_swap.md).

## Method comparison (`de_comparison`)

**Status:** implemented (issue #16; `steps.de_comparison`, requires
`modern_de`).

- Compares DESeq2 (apeglm or explicit MLE), limma-voom, limma-trend and edgeR
  QL (issue #73/#76) on the same active manifest-declared effect; genes are
  matched exactly by `gene_id`, and effect direction is verified from the
  manifest before comparison.
- **Four-method consensus evidence (issue #76):** writes `de_consensus.tsv`
  and `de_consensus_summary.tsv` with deterministic per-gene statuses
  (`robust_consensus`, `direction_conflict`, `method_disagreement`,
  `not_significant`, `insufficient_methods`; `disabled`/`skipped`/
  `not_applicable` at model level), configurable via
  `de_comparison.consensus` (`enabled`, `min_methods`, inherited or overridden
  `padj_cutoff`/`lfc_cutoff`). Let N be usable inferential methods and k =
  `min_methods`; a method is significant when finite
  `padj < consensus.padj_cutoff` and finite
  `|threshold_lfc_column| >= consensus.lfc_cutoff`; `robust_consensus` requires
  >= k same-direction significant methods and no significant opposite-direction
  method, `direction_conflict` any significant up and down methods,
  `insufficient_methods` N < k, `not_significant` no significant method, else
  `method_disagreement`. Missing/skipped/errored methods are excluded from N
  and never counted as agreement; gene-absent/non-finite evidence is explicit
  in per-method `m_*` status/reason columns. Deterministic `consensus_rank` uses
  `n_methods_agreeing` desc, `min_padj` asc, `max_abs_log2fc` desc, `gene_id`
  asc. Descriptive two-sample models produce explicit `not_applicable` status
  and no gene consensus values. Exact rule/columns/config/caveat:
  [consensus_de.md](consensus_de.md). Consumers (`gene_lookup` gene_consensus.tsv
  and gene cards, `gene_panels` general consensus columns, overview
  `robust_hit` annotation and deduplicated `method_disagreement` findings, and
  `contrast_meta` consensus columns) use these manifest-declared outputs
  additively; legacy/manifest-missing consensus is explicit `not_declared`/
  `not_available`.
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
- **Critical limitation:** agreement/consensus among methods on the same
  samples measures estimator/variance-model sensitivity and is **not
  independent validation** (RU: «согласие методов не является
  независимой валидацией»). All methods reuse the same counts, samples,
  design and target effect and differ only in estimator/variance model.
  Independent validation requires new samples/experiments or orthogonal
  measurements. This caveat is repeated in the HTML, manifest, consensus
  outputs, Quarto reports and documentation.
- Missing methods/genes are shown as explicit statuses/`NA`, not zero-filled.
- **Offline inferential CI fixture (issue #55):** `benchmarks/profiles/ci_inferential.yaml`
  (8 samples, 100 genes, 2 contrasts, 3 gene sets) exercises DESeq2/apeglm,
  limma-voom/trend, edgeR QL F-test (issue #73), fgsea/GSVA, stage manifests,
  direction checks and reports through real Snakemake rules in the pinned
  lockfile job; it is a synthetic contract fixture, not biological validation,
  and production/CI package patch versions can differ.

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

## Large-dataset reporting policy (`large_dataset:`, opt-in)

**Status:** implemented (issue #90). An explicit `large_dataset:` block adds
deterministic reporting-only bounds for large studies: `mode: auto` activates
when measured `n_samples`, `n_genes` or count input bytes reach configured
thresholds (`>=` boundary; 0 disables a dimension), `mode: always` forces
bounded reporting and `mode: never` (or omitting the block) leaves reporting
unchanged. The policy only bounds display artifacts: per-sample expression
sheets are replaced by descriptive group mean/median sheets or a seeded CPM
sample/gene display subset, and dashboard/overview tables, volcano points,
heatmaps and findings/family payloads are capped. Seeded downsampling and
every truncation/omission are recorded with seed, original/shown/omitted
counts, omitted item IDs (bounded list with exact total) and reason codes in
manifests, `run_manifest.json` and report/Excel summaries; canonical counts,
CPM matrices, DE inference, enrichment statistics and statistical DE tables
are guaranteed unchanged. See [large_dataset.md](large_dataset.md).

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
- **Pins, provenance and checksummed bundles (issue #37):** organism profiles
  may pin Ensembl release/URL/SHA-256, custom source URLs/checksums, GTF/
  annotation TSV checksums, GO/KEGG/Plant Reactome/PLAZA/custom gene-set and
  ID-mapping checksums; conflicting pins or mismatches are fatal
  (`rtrans_pin_error`), while unpinned profiles remain compatible.
  `annotation.manifest.json` records source URL/API, release/version, fetch
  date, SHA-256 and tool versions for every generated collection plus
  `provenance_policy`/`pins`. `bin/rtrans-annotation-bundle.py
  export|import|verify` creates/restores checksummed offline bundles
  (`rtrans.annotation_bundle/v1`) that reproduce a clean annotation cache
  without network; pin drift policy and deliberate update steps are documented
  in [annotation_reproducibility.md](annotation_reproducibility.md).
- **Limitations:** coverage measures annotation completeness/mapping quality;
  it does not validate gene-level identifiers against external databases beyond
  declared sources and does not correct annotation bias in enrichment tests.
  Provenance/checksums attest source identity and drift visibility, not
  biological correctness; unpinned live sources may drift (recorded in the
  manifest), and Ensembl release pins require a verifiable release token in
  the resolved URL/filename.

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
- **Multi-method evidence + uncertainty (issue #78):** all active inferential
  methods per model (including `edger_ql`) expose `pvalue`, `statistic` +
  `statistic_label` (`F`/`t`/`stat`), `logcpm` (edgeR QL) and method-specific
  95% CI fields (`lfc_ci_low`/`lfc_ci_high`/`ci_method`/`ci_status`).
  Missing/skipped methods are listed with explicit statuses/reasons in
  `de_method_status.tsv` and the card. DESeq2 CI is the approximate
  `log2FoldChange +/- 1.959964*lfcSE` (requires `lfcSE`); limma CI is
  `logFC +/- t(0.975, residual df)*abs(logFC/t)` only when residual df is
  derivable from manifest `n_samples_used`/`design_columns` (otherwise exact
  available metrics only); edgeR QL has no per-gene SE/`df.total` in the
  committed table, so no CI is invented and exact logFC/logCPM/F/pvalue/padj
  are shown. Descriptive two-sample models never show inferential p-values/CI.
- **Gene panels + provenance (issue #78):** optional manifest-declared
  `gene_panels` membership is read strictly (declared/size-validated
  `<panel>_genes.tsv` only), written additively to
  `gene_panel_membership.tsv` and the card/JSON; missing/invalid manifests are
  explicit statuses, no directory scanning. Provenance records method package
  versions/manifest metadata, source tables/manifests, consensus paths and CI
  definitions. The offline card adds an inline escaped heatmap + SVG forest
  plot with the evidence table as accessible alternative.
- **Limitations:** alias/symbol matching can be ambiguous; always verify the
  candidate's `gene_id`, biotype and description. External links depend on
  organism profile/ID availability and are not fetched live. Optional family
  membership comes only from the manifest-declared `gene_families` tables and
  is explicitly `not available` when that step is disabled or invalid; gene
  panel membership is a thematic candidate filter, not functional proof.
  DESeq2 CI is approximate; limma CI depends on manifest residual df; edgeR QL
  CI is intentionally unavailable; consensus/method agreement on the same
  samples is estimator sensitivity, not independent validation.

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

## Reporting localization, redaction and verification tooling

- **Localization (issue #50):** shared catalogs
  `workflow/scripts/locales/{en,ru}.json` (`i18n.py`/`i18n.R`) provide English
  default labels and selectable Russian translations for dashboard, overview,
  gene lookup, annotation coverage/de_comparison HTML, Quarto reports, gene
  panel README and CLI metadata. Reports record `locale`/`locale_version`/
  `locale_catalog`; legacy configs remain English default. English-only
  reports without Russian source strings (e.g. QC/cross-model/survival/time-
  course) keep analytical/English labels; some gene-lookup JS runtime messages
  remain English. See [localization.md](localization.md).
- **Redaction (issue #52):** `reporting.redaction` (`enabled`, `mode:
  local|share`, `sensitive_columns`, `identifier_columns`, `mask_columns`,
  `auto_identifiers`, `mask_value`) redacts shareable copies of dashboard,
  overview, gene lookup, publication, compare-runs, QC, annotation coverage,
  de_comparison, cross-model, time-course, survival, batch-sensitivity and
  Quarto reports; local raw results are untouched. Manifests/report_params
  record the `redaction` policy/status/columns. Limitations: redaction is not
  access control, raster PNG/PDF plots are not re-rendered, and arbitrary
  free-text fields outside auto-detected/configured columns are not guaranteed
  to be masked.
- **Shared counts cache (issues #10/#35/#59):** `counts.cache: auto` now uses
  an adaptive threshold (`counts.cache_auto_max_bytes`, default 1 MiB): below
  it, validated counts are read directly (`status="bypassed"`, no fingerprint/
  publication/cache-directory creation); at/above it the normal cache with
  integrity checks/fallback is used. Explicit `on` forces cache read/publish
  (fail loudly), `off` bypasses cache; `cache_summary`/manifests record
  `bypassed`/`auto_policy` decisions. Large disjoint/single-consumer workloads
  may still be slower with cache and are documented as candidates for `off`;
  see [cache_management.md](cache_management.md) and measured baseline
  `benchmarks/baselines/counts_cache_auto_policy.yaml`.
- **Real-data reference baseline (issues #42/#56):**
  `tests/reference/real_atlant_2026/baseline.json` stores the verified Atlant
  184-library/13-model reference metrics with refresh policy; raw data is not
  committed. `tests/reference/refresh_real_atlant_baseline.py` rebuilds it and
  compares against the previous baseline; `bin/check_release_readiness.py
  --require-fresh` exposes stale baselines pre-release. Coverage limits remain:
  no survival/time-course (metadata absent), fixed subject effects, and
  annotation-cache origin recorded in the manifest.

## Batch-effect sensitivity analysis (`batch_sensitivity`, opt-in)

**Status:** opt-in; requires explicit `batch_sensitivity:` config; does not
change the default DAG or auto-correct counts.

- **Workflows (issue #45):** side-by-side per-gene OLS sensitivity on
  `log2(CPM+1)` for `unadjusted`, `known_batch` (known batch columns as design
  covariates), optional `surrogate` (`residual_svd` deterministic base-R SVD or
  `sva::svaseq` with fixed seed/recorded version) and `batch_surrogate`
  models on the same complete samples. Confounding of known batch with the
  tested effect is reported via Cramér's V / eta²; full confounding makes the
  adjusted model rank-deficient/non-estimable explicitly.
- **Guards:** surrogate estimation checks min samples, missingness fraction,
  confounded/rank-deficient designs, residual degrees of freedom, requested
  vs available rank, variance threshold, `max_surrogates` and package
  availability; failed guards produce explicit statuses and no surrogate model.
- **No silent adjustments:** counts are never modified (`counts_modified=false`
  in manifest); batch/surrogate terms are design covariates only. Samples with
  missing metadata/zero library are excluded explicitly in issue/sample tables,
  never imputed. Outputs include side-by-side sensitivity summary, per-gene
  effects, design/confounding/diagnostics tables, offline HTML and manifest.
- **Count/QL sensitivity model (issue #80):** opt-in `count_model: edgeR_ql`
  (default `none`) fits the same four designs on validated raw counts with
  edgeR QL (`DGEList` -> TMM `normLibSizes` with recorded `calcNormFactors`
  fallback -> `estimateDisp(robust=TRUE)` -> `glmQLFit(robust=TRUE,
  legacy=FALSE)` -> `glmQLFTest`, BH FDR, `log2FC/logCPM/F/pvalue/padj`) and
  writes separate exploratory `batch_sensitivity_count_genes.tsv` /
  `_count_summary.tsv` / `_count_design.tsv` outputs, preserving OLS tables
  exactly. Counts are never modified. Designs with residual df below
  `min_residual_df` or rank-deficient/non-estimable designs are recorded
  explicitly; missing edgeR or fit failures yield explicit
  `unavailable_package`/`fit_error` statuses and diagnostics with no silent
  fallback.
- **Limitations:** this is a sensitivity screen, not a replacement for
  DESeq2/limma/edgeR inference; it does not select a "correct" adjustment
  automatically, does not over-correct, and should be used with known batch in
  `modern_de` model formulas when design is known in advance. The opt-in count
  model is exploratory and uses the same (possibly confounded) adjustment
  designs; it is not a substitute for a pre-specified primary count model. See
  [batch_effects.md](batch_effects.md).

## Conservative merged-model consensus (`merged_models`, opt-in)

**Status:** opt-in (issue #82); requires explicit `merged_models:` config
entries (or `steps.merged_models: true` with the list) and does not alter member
model outputs or the default DAG.

- **Purpose:** conservative exploratory consensus table across a user-declared
  group of compatible inferential DE models/methods (e.g. covariate
  specifications, subgroups, or method choices for the same biological
  contrast), preserving every member estimate. Only `merging_method: min` is
  supported; `merging_method` is per group and unsupported values are rejected.
- **Compatibility guards (refuse before merging):** configured models exist;
  member methods are implemented registry inferential log2FC methods
  (`deseq2_apeglm`, `deseq2_mle`, `limma_voom`, `limma_trend`, `edger_ql`;
  descriptive `two_sample_log2fc_only` rejected explicitly); requested method
  table is declared in the active `modern_de.manifest.json`, exists with
  matching size and required registry columns; manifest/table gene-universe
  hashes agree when declared; effect/contrast direction is verified from
  manifest metadata following `de_comparison` (`effect_description`,
  contrast/deseq2_contrast consistency, limma_effect/coefficient consistency,
  coefficient sign); contrast numerator/denominator orientation matches across
  members (opposite or different/ambiguous contrasts and mixed
  contrast/coefficient metadata are refused); gene identifier space matches
  (organism code and ID class/prefix); methods are comparable log2FC
  inferential methods (identical methods pass; mixed methods/families or mixed
  shrunken/unshrunken estimators are accepted with an explicit recorded caveat
  and info warning). Design/sample-set/tested-universe fingerprints are
  recorded (not hidden) and may differ for covariate/subgroup sensitivity.
- **Exact merge rule:** usable gene IDs are intersected across members after
  dropping duplicate-gene rows and invalid rows (counts/IDs recorded). For each
  shared gene, per-member values are preserved as `logFC_<member>`,
  `pvalue_<member>`, `padj_<member>`. Missing/non-finite member
  logFC/pvalue/padj -> `selected_*` are explicit `NA`
  (`merge_status=missing_value`, never coerced to 0/1). Any member
  `logFC == 0` -> `selected_logFC=0`, p/FDR=1 (`zero_lfc`). Opposite signs ->
  `selected_logFC=0`, p/FDR=1 (`sign_disagreement`). Same non-zero sign ->
  signed smallest `|logFC|`, largest p-value and largest FDR (`same_sign`);
  exact ties use the first configured member and the contributing
  `selected_*_member` columns are recorded.
- **Limitations:** this is a conservative exploratory consensus summary, **not
  independent replication and not a formal p-value combination/meta-analysis**.
  Member models may reuse the same samples/counts/contrast; consensus reflects
  specification/estimator sensitivity, not external validity. P-values/FDRs are
  combined only by the max rule above; no multiplicity re-adjustment is applied
  beyond member raw p/FDR values. Compatibility is limited to manifest metadata
  and declared tables; legacy manifests without contrast/effect metadata are
  refused as unverified directions. See [merged_models.md](merged_models.md).

## Advanced sample clustering (advanced_clustering)

**Status:** opt-in (issue #84). Without an `advanced_clustering:` block the
plan reports `not_configured`; `steps.advanced_clustering: false` reports
`disabled_by_config`; `steps.advanced_clustering: true` without the block is a
validation error. Default `qc` and DE inference are unchanged and counts,
expression and the sample table are read-only.

- **Inputs and gene selection:** validated raw counts (`count_io.R`) converted
  to `log2(CPM+1)`; verified raw counts are identical-by-construction across
  steps and never modified. Genes are ranked by sample variance (descending,
  `gene_id` tie-break) per analyzed scope; zero-variance and non-finite
  variance genes are excluded explicitly (`zero_variance_genes_excluded`);
  requested gene counts above available variable genes are capped explicitly
  (`gene_count_capped`).
- **Distances and clustering:** `pearson` (`1 - Pearson correlation`,
  default), `spearman` (`1 - Spearman correlation`), `euclidean`, `manhattan`,
  `canberra`, `maximum`; hierarchical clustering via `stats::hclust` methods
  (`ward.D2`, `ward.D`, `single`, `complete`, `average`, `mcquitty`, `median`,
  `centroid`). Zero-variance sample profiles make correlation distance
  undefined and are reported explicitly (`constant_sample_profile`).
- **Automatic parameter selection:** candidates over `gene_counts` x
  `methods` x `k_range` (or manual `k`/`gene_count`) are scored by mean
  silhouette width on the same distance matrix. Deterministic tie-breaks:
  higher mean silhouette (rounded to 12 decimals), smaller `k`, smaller
  effective gene count, smaller requested gene count, earlier configured
  method. `min_cluster_size` filters automatic candidates; if none satisfies
  it, the fallback to the best silhouette candidate is explicit
  (`selection_fallback` + `min_cluster_size_relaxed` warning). Manual
  overrides are recorded with `selection_mode`, `manual_k`,
  `manual_gene_count`, `override_reason` (validation warning if rationale is
  omitted) and kept even when `min_cluster_size` is violated (explicit
  warning).
- **Bootstrap branch support (BP):** genes are resampled with replacement
  (`bootstrap_replicates`); each replicate recomputes the selected distance
  and clustering and clade presence is counted. `support_bp` is the fraction
  of **valid** bootstrap dendrograms containing the exact clade; invalid
  replicates are excluded from the denominator and counted explicitly (`NA`
  support if zero valid). **BP measures cluster/branch stability under gene
  resampling, not a p-value or statistical significance**; no AU/multiscale
  p-values are computed and no hypothesis test is performed.
- **Determinism:** replicate `b` uses `set.seed(seed + (b - 1))` and results
  are aggregated in replicate index order; `threads > 1` uses
  `parallel::mclapply` on Unix, serial fallback is recorded, and outputs are
  identical across fixed-seed reruns and thread counts.
- **Subsets and MDS:** optional explicit sample subsets (sample IDs or
  column+values filter, optional configured model slug) are analyzed beside
  the global scope; classical 2D MDS (`stats::cmdscale`) coordinates and a
  base-R PNG plot are produced per analyzed scope. Degenerate/failed MDS and
  plot-device failures are explicit warnings without fabricated coordinates or
  images.
- **Explicit edge-state policy:** too few samples, zero-variance genes,
  constant/all-identical samples, singular/non-finite distances, empty
  subsets, invalid manual `k` and no valid automatic candidates yield
  explicit `skipped` rows in the summary/diagnostics/manifest with no
  fabricated dendrogram/cluster/MDS output.
- **Dependencies and cost:** base R (`stats`, `grDevices`, `parallel`) plus
  existing IO packages; `pvclust`/`dendextend`/`ggplot2` are not required or
  used and their availability/version is recorded explicitly (no silent
  fallback). Cost is `O(Σ gene_counts x n_methods x n_k x n_samples^2)` for
  selection plus `O(bootstrap_replicates x gene_count x n_samples^2)` per
  scope; see [advanced_clustering.md](advanced_clustering.md).
- **Limitations:** exploratory only; results depend on chosen metric, gene
  selection and clustering method; silhouette favours compact separated
  clusters and is not a significance test; bootstrap over genes is not a
  resampling of biological replicates; subsets inherit the same limitations
  and small subsets may legitimately be skipped; clustering does not alter or
  validate DE results.

## Unwanted-variation factor correction (`unwanted_variation`, opt-in)

**Status:** opt-in (issue #81); requires an explicit `unwanted_variation:`
configuration block and factors TSV; does not change the default DAG and never
modifies canonical raw counts, normalized expression or default DE.

- **Method:** validated counts-derived CPM -> `log2(CPM + pseudo_count)` (or
  linear CPM when `log2_pre_transform: false`); deterministic weighted
  sequential factor correction in declared factor order with explicit
  pseudo-count policy (`individual`/`average`/number), association metric
  (`spearman`/`pearson`) and soft association-gated per-gene weights
  (`min_abs_association`, `association_saturation`), optional per-sample weight
  column or uniform weights, rounds/weight decay, maximum correction ratio
  guard and revert-if-worse guard (total variance or maximum absolute factor
  association worsened). No random seed is used.
- **Diagnostics and guards:** strict factors TSV validation and exact sample
  alignment (missing/extra/duplicate samples, non-numeric/missing factors,
  invalid/non-positive weights and conflicting options are fatal errors);
  constant factors excluded explicitly; per-gene/per-factor associations
  before/after; sample factor-factor and factor-metadata confounding warnings;
  zero-count/zero-variance/NA genes left uncorrected with explicit statuses;
  clipped/reverted genes counted and listed; before/after PCA/MDS TSV
  summaries; manifest records factors SHA-256, algorithm/version, parameters,
  status/status_detail, warning/revert counts and provenance.
- **Isolation:** corrected log-CPM/CPM and optional corrected DE
  (`variant: uvf`, exploratory/adjusted, OLS or limma on corrected log-CPM,
  explicit `unavailable_package` if limma is missing) live only under
  `results/unwanted_variation/`; canonical counts and `models/<slug>/modern_de`
  outputs are never overwritten. Disabled/absent config skip reason is
  `not_configured`; manifest/component statuses include `ok`, `empty`,
  `skipped`, `unavailable_package` and explicit error statuses.
- **Limitations:** factors correlated with the biological design can remove
  real biological signal; over-correction is possible with uniform weighting,
  many rounds or loose thresholds/ratio; this is an exploratory adjusted
  branch, not a validated replacement for canonical DE. Use
  `batch_sensitivity` for design sensitivity without modifying data and include
  known technical covariates in `modern_de` formulas when appropriate. See
  [unwanted_variation.md](unwanted_variation.md) and
  [batch_effects.md](batch_effects.md).

## Peak-level differential expression and peak-to-gene aggregation (`peaks_de`, opt-in)

**Status:** opt-in (issue #89); requires an explicit `peaks_de:` config block
with `peak_table` and `gtf` (or `steps.peaks_de: true` plus that block). With
absent/disabled config the default RNA-seq workflow, DAG and outputs are
unchanged; all generated files are isolated under `results/peaks_de/`.

- **Inputs and mapping:** TSV/CSV numeric non-negative peak abundance table
  (explicit chromosome/start/end columns or parseable peak IDs such as
  `chr1:1000-2000`/`chr1_1000_2000`; `coordinate_system` one_based or bed) and
  a genome GTF (`gtf_feature`, default gene; gene_id/gene_name attributes).
  Chromosome names tolerate chr-prefix/case/M/MT differences in `normalize`
  mode when the normalized match is unique, and report mismatch/unmapped
  counts in `strict` mode. Unmapped peaks, multi-gene peaks, overlapping/nested
  peak pairs, antisense pairs and nested peak-gene overlaps are reported in
  mapping tables/manifests and never silently dropped.
- **Overlap rules:** strand-aware promoter windows (`promoter_upstream` 2000 /
  `promoter_downstream` 500 by default; unstranded genes use the `+` TSS
  convention with warning), gene-body overlap, `overlap_mode`
  `promoter`/`gene_body`/`promoter_or_gene_body`, `strand_rule`
  `ignore`/`match`/`opposite`, and `multi_gene_peak` `assign_all`/`exclude`;
  flags include `antisense`, `nested_peak_in_gene`, `nested_gene_in_peak`,
  `partial_overlap`, `overlap_bp` and `overlaps_other_peaks`.
- **Peak-level DE:** `de_engine: r_bioc` (default) runs limma-voom, edgeR QL
  and/or DESeq2 (MLE, unshrunken; integer counts only) on peak counts with the
  configured samples/design/contrast and records package/method versions.
  `de_engine: local_welch` is an explicitly selected deterministic local/test
  engine limited to single-factor two-group Welch t-tests on log2(CPM+1) with
  BH adjustment. Missing Rscript/packages or failed methods are recorded as
  explicit statuses/errors; no silent fallback occurs.
- **Aggregation:** deterministic `most_significant` (padj, pvalue, |logFC|,
  peak_id tie order), `max_abs_logfc` (|logFC|, padj, pvalue, peak_id) or
  `average_logfc` (unweighted finite mean logFC; no gene-level p-values
  invented). Per-gene up/down peak counts and conflict flags plus separate
  `*_up`/`*_down` tables and model-level summaries are written.
- **Enrichment inputs:** both `by_peaks` and `by_genes` cuts are written using
  configured padj/LFC thresholds; `enrichment_input.tsv` plus up/down subsets
  follow `enrichment_cut`. Manifest consistency counts compare mapped selected
  peaks with aggregated gene directions; `average_logfc` yields no significant
  `by_genes` rows because gene-level p-values are NA.
- **Limitations:** peaks are not called/merged/re-quantified here; comparative
  peak analyses require compatible peak sets, coordinate conventions and GTF.
  Overlapping/multi-mapping peaks may represent shared signal and are reported
  rather than resolved; aggregation is a deterministic summary, not a formal
  gene-level test. See [peaks_de.md](peaks_de.md).

## Transcript-length / expression-level bias diagnostics (`bias_diagnostics`, opt-in)

**Status:** opt-in (issue #87); requires explicit `bias_diagnostics:` config
and a gene-level transcript-length table (user TSV or annotated organism
cache table). Without the block the step is skipped with reason
`not_configured` and default outputs are unchanged.

**Diagnostic evidence (read-only):** validates unique non-empty genes and
positive finite transcript lengths plus sufficient genes/bins; computes
gene-level length and expression (`log2(CPM + pseudocount)`) tables,
deterministic quantile/equal-width bins on log2 length/expression, bin-level
logFC/stat summaries, Spearman/Pearson correlations and OLS regressions
(`logFC`/stat vs `log2(transcript_length/1000)` and expression level), plots
and an offline HTML report. The manifest records input annotation SHA-256
(`input_annotation_hash`), binning rules/breaks, sample/gene counts,
parameters, warnings and provenance; `counts_modified` and
`default_de_modified` are always `false`. Warnings flag length/expression
associations with logFC, DE-significance confounding with length and
group-specific length/expression slopes (`bias_expression_confounded_with_group`).
These are associative diagnostics, not causal evidence, and cannot replace
experimental design/randomization/blocking.

**Optional exploratory LogFC adjustment:** opt-in `logfc_adjustment` supports
explicit `strength` in `[0,1]`, `mode: fit` or `mode: force` (forced finite
slope/intercept, incompatible with fit mode), and `bad_fit_policy: ignore` or
`error` with recorded skip reasons. Formula:
`adjusted_logFC = original_logFC - strength * (intercept + slope * log2(transcript_length / 1000))`.
`strength: 0` is an explicit no-change guard; poor fits under `ignore` leave
logFC unchanged with `bad_fit:<reasons>` per gene; missing lengths are skipped
with `missing_transcript_length`. Adjusted tables are written ONLY under
`results/bias_diagnostics/transcript_length_adjusted/` with
`variant: transcript_length_adjusted`, `exploratory: true` and
`pvalues_recomputed: false`; p-values/padj are not recomputed and canonical DE
tables/counts are never modified. The branch is exploratory and must not
replace canonical inferential DE results. See
[bias_diagnostics.md](bias_diagnostics.md).

## miRNA / small-RNA input mode (`input_type`, `mirna_mode`)

**Status:** implemented (issue #91). Generic input mode; default mRNA behaviour
and historical outputs for gene/transcript feature IDs are unchanged.

- **Mode resolution:** canonical explicit keys `input_type: mrna|mirna` and
  `mirna_mode: auto|true|false` (alias); conflicting explicit values are fatal.
  With both omitted, deterministic auto detection classifies count-matrix
  feature IDs against configurable regex patterns (mature `hsa-miR-21-5p`/
  `mmu-miR-29b-3p`/`hsa-let-7a-5p`, pre-miRNA `hsa-mir-21`/`pre-miR-21`,
  pri-miRNA `hsa-pri-mir-21`) with default fraction threshold `0.70` (boundary
  `>=` resolves miRNA), `minimum_features: 1` and `ambiguous_min_fraction:
  0.1`. Detection inspects feature IDs only; it never switches to miRNA mode
  because biomaRt/OrgDB/annotation resources are unavailable. For the custom/
  unresolved `species: other` profile an ambiguous fraction
  `[ambiguous_min_fraction, threshold)` fails validation requiring an explicit
  mode; clear majorities warn and are recorded.
- **miRNA semantics:** mature, pre-miRNA and pri-miRNA IDs are preserved
  verbatim as separate identifier classes (never collapsed or relabelled).
  mRNA-only steps/resources (legacy pipeline, GO/KEGG/Reactome/WikiPathways/
  MSigDB gene sets, enrichment, gene families/orthology, gene panels,
  annotation coverage) are explicitly skipped with
  `not_applicable_for_input_mode`/`annotation_unavailable_in_mirna_mode`;
  modern DE inference still runs on the miRNA features. Configured
  miRBase-style/custom `mirna_annotation` tables (with column validation and
  optional SHA-256/release pins; `organism.annotation_tsv` also accepted) build
  the annotation cache with class biotypes and explicit skipped collection
  statuses; missing annotation stays explicit/unavailable.
- **Enrichment interpretation:** `target_genes` maps target gene -> miRNA
  (`gene -> miRNA` label) and is never treated as direct miRNA GO enrichment;
  `direct_annotation` is a separate optional direct miRNA annotation table.
  Direct miRNA GO enrichment is `unavailable_no_direct_mirna_annotation` unless
  configured; target-gene enrichment/target prediction is out of scope
  (`not_computed_out_of_scope*`). Reports/Excel/overview/dashboard use
  locale-aware `gene -> miRNA` labels and record mode/source/reason/thresholds
  in plans, manifests, report params and run manifest.
- **Limitations:** no target prediction (miRanda/TargetScan) or target network
  inference; no automatic ID conversion between mature/precursor/primary;
  machine output columns remain gene-centric (`gene_id` etc.); auto detection
  does not use read length/sequence/genome context; full Bioconductor DE and
  Quarto rendering on miRNA datasets require server validation. See
  [mirna_mode.md](mirna_mode.md).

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
- **Limitations:** `modern_de`/`qc` support only `subject_effect: fixed`
  (random/mixed effects are not part of the primary DE path). As an **opt-in
  sensitivity diagnostic**, issue #80 adds a correlated-block path in
  `robustness.correlated_subject_sensitivity`: `limma::duplicateCorrelation` +
  `lmFit(block=subject, correlation=consensus)` on the reduced non-subject
  design, with explicit guards (missing subject metadata, single/too few
  subjects, duplicate subject x condition cells, missing pairs, singular
  design, fit errors) and recorded consensus correlation/sign agreement. This
  changes the estimand from conditional fixed-subject contrasts to
  population-level exchangeable subject random effects and never replaces the
  fixed-subject primary model; see
  [validation/paired_random_effects_assessment.md](validation/paired_random_effects_assessment.md).
  Fixed-effects inference remains conditional on observed subjects and does not
  generalize to new subjects. Observations are assumed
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
- **`de_uncertainty` (issue #80):** method keys/columns come from the canonical
  DE method registry, including opt-in `edger_ql` when `de_edger_ql.tsv` is
  declared. DESeq2/limma CIs retain their documented approximations; edgeR QL
  CI is explicitly `NA` (the committed table has `logFC/logCPM/F/pvalue/padj`
  but no per-gene SE/df.total, so no interval is invented; `F/pvalue/logCPM`
  are reported instead). Consensus adapts deterministically to the available
  method count (historical `all3/majority2/any/none` preserved for three
  methods; generic `all<N>/majority<K>/split<K>/any/none` and cumulative
  threshold summary rules for other N), with availability/missing reasons
  recorded in the manifest.
- **`robustness` opt-in sensitivity paths (issue #80):** `edger_ql_loo`
  (edgeR QL full fit + guarded leave-one-sample-out sign stability on raw
  counts), `voom_sample_weights` (`edgeR::voomLmFit(sample.weights=TRUE)` or
  explicitly recorded `limma::voomWithQualityWeights`; default modern_de
  limma-voom unchanged) and `correlated_subject_sensitivity` (paired
  correlated-block sensitivity, see paired section). All are off by default,
  record status/guards/warnings in summary and manifest, and never silently
  substitute values for unavailable packages/inputs/designs.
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

## Multiple named custom GO/gene-set profiles and enrichment summaries (issue #85)

**Status:** opt-in (`steps.enrichment_summary`, default false).  The step runs
several named collections (built-in organism collections and declared
`custom_gene_sets`/`GO.custom` ids) across selected models, writing per-set
`profiles/<slug>/<set>/profile.tsv` (+ `enrichment.tsv`, `profile_genes.tsv`)
and `results/enrichment_summary/` cross-model TSVs plus an optional
`enrichment_summary.xlsx`.  Each row carries collection id/source/SHA-256 and
ID-mapping provenance from `annotation.manifest.json`; empty, unmatched,
unavailable and descriptive (two-sample log2FC-only, no p-values)
sets/models are reported explicitly and never substituted.  ORA uses a
one-sided hypergeometric test with BH FDR per model x set; profile
`weighted_logfc` uses `-log10(max(padj, pvalue_floor))` weights (or weight 1
when `pvalue_weighting: none`), and ordering is deterministic `sorted`
(`padj`, `pvalue`, `term_id`) or `clustered` (connected components of term-gene
Jaccard `>= cluster_jaccard_threshold`).  Direction consistency is
`(de_up - de_down)/(de_up + de_down)` and cross-model conflicts are explicit in
`cross_model_terms.tsv`.  **Limits:** these are descriptive summaries, not
independent validation; ORA p-values depend on the selected DE gene list,
tested universe, annotation completeness and explicit collection; GO hierarchy
is not propagated; FDR is not pooled across sets/models; Jaccard clusters and
p-value weighted profiles are descriptive orderings, not pathway activity
estimates; custom annotations/mappings remain experimental.  Full contract and
layout: [enrichment_summary.md](enrichment_summary.md).

## Experimental capabilities

- **Custom gene sets and ID/orthology mapping (issue #28):** declarative
  `custom_gene_sets`/`id_mappings` are implemented and tested, but remain
  experimental: external mappings (especially DIAMOND orthology projection)
  must be validated for the organism/annotation release; missing mappings or
  DIAMOND executable are reported explicitly (`skipped (...)`), never silently
  substituted. Set lineage/provenance is recorded in
  `annotation.manifest.json`/`annotation_coverage`.
- **Gene-to-GO annotation adapter (`GO.custom`, issue #83):** George-style
  `gene<TAB>GO:...` annotation and optional term-description tables are
  normalized into the cached TERM2GENE/TERM2NAME collections with row-level
  warnings/counts and source hashes in the manifest. Over-representation does
  not propagate GO hierarchy (only explicitly annotated terms are tested), and
  p-values depend on the supplied annotation and gene universe; custom
  annotations remain experimental until validated for the organism.
- **Benchmark tooling (issues #11/#33/#59):** fixture profiles,
  `benchmark_summary` and counts-cache benchmarks are optional/exploratory and
  outside `all`. Measured baselines are observations on a specific
  server/date/environment; requested resource defaults are not guaranteed
  runtimes. Unattributable timings are excluded from aggregates with explicit
  issues.
- **Realistic validation of experimental tools (issue #58):** time-course
  concordance vs limma-trend on a deterministic realistic longitudinal
  synthetic fixture (`docs/validation/time_course_realistic_*`), power analysis
  benchmarks vs independent analytic Monte-Carlo/edgeR references
  (`docs/power_validation.md`, `docs/validation/power_*`), and featureCounts
  adapter validation on realistic matrix/per-sample/annotation-version edge
  cases (`docs/featurecounts_validation.md`) are reproducible offline
  validation artifacts. They remain **experimental / pending review**, based on
  synthetic realistic fixtures (not external biological datasets), and
  explicitly report discrepancies/limits rather than promoting tools to
  production.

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
