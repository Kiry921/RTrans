# RTrans — Snakemake edition

RTrans is a reproducible RNA-Seq analysis workflow (differential expression,
gene-set enrichment, visualization, WGCNA, QC, provenance and reporting) built
with Snakemake and a modern R/Bioconductor stack. It is a fork of
[Kiry921/RTrans](https://github.com/Kiry921/RTrans) with an incremental
migration from the original [gskrasnov/RTrans](https://github.com/gskrasnov/RTrans)
pipeline (kept in `legacy/` as a reference implementation).

**Languages:** English (this page, user guide) · Русский:
[руководство пользователя](docs/ru/user_guide.md),
[подробный журнал архитектуры](docs/architecture.md).

## Documentation map

| Document | Audience | What it covers |
| --- | --- | --- |
| [README.md](README.md) | everyone | concise quick start, capability status, documentation index |
| [docs/user_guide.md](docs/user_guide.md) | users | installation, input metadata, configuration workflow, targets, outputs, troubleshooting (English) |
| [docs/ru/user_guide.md](docs/ru/user_guide.md) | users (RU) | full Russian user guide: detailed options, outputs and metadata contracts |
| [docs/configuration_reference.md](docs/configuration_reference.md) | users | generated reference for every `config.yaml` key from the JSON Schema (`workflow/schemas/config.schema.yaml`) |
| [docs/methods_and_limitations.md](docs/methods_and_limitations.md) | users/reviewers | scientific methods, assumptions, limits and capability statuses |
| [docs/de_method_registry.md](docs/de_method_registry.md) | developers | canonical DE method registry shared by Python and R consumers, and how to add a future DE method in one place (#75) |
| [docs/correlation_aware_genesets.md](docs/correlation_aware_genesets.md) | users/reviewers | opt-in correlation-aware gene-set tests (`camera`, `fry`, `roast`) and ORA-like `kegga`/`goana` (#77) |
| [docs/correlation_test_mode.md](docs/correlation_test_mode.md) | users/developers | opt-in correlation main-test mode (`spearman`, `pearson`, `log_pearson`), precomputed table ingest, `corr_r`/`p_value`/`padj`/`n`/method output and interpretation limits (#88) |
| [docs/consensus_de.md](docs/consensus_de.md) | users/reviewers | four-method consensus/robust DE evidence: exact rule, statuses, columns, missing-method treatment, config defaults and interpretation caveat (#76) |
| [docs/merged_models.md](docs/merged_models.md) | users/reviewers | opt-in conservative merged-model consensus tables across compatible DE models (`merged_models`, #82): exact min rule, compatibility guards, outputs/manifests, overview/run_manifest integration and caveat (exploratory consensus, not replication or formal p-value combination) |
| [docs/peaks_de.md](docs/peaks_de.md) | users/reviewers | opt-in peak-level DE and peak-to-gene aggregation (`peaks_de`, #89): accepted peak table/ID/coordinate/GTF conventions, chromosome normalization, promoter/gene-body/strand overlap and multi-mapping rules, deterministic aggregation policies, enrichment cut consistency, manifests and limitations for comparative peak analyses |
| [docs/model_overrides.md](docs/model_overrides.md) | users/reviewers | validated per-model overrides (`model_overrides`, #92): whitelist, syntax examples, precedence base -> profile/defaults -> override, non-overridable keys, provenance/hash in plan/manifests/report params |
| [docs/overview_and_gene_families.md](docs/overview_and_gene_families.md) | users | unified `results/index.html` overview, findings feed and external gene-family sources (`gene_families`, `overview`) |
| [docs/gene_search.md](docs/gene_search.md) | users/developers | structured/faceted gene query syntax, bulk gene lists, caps/truncation, deep-link URL contract, selected-gene custom panel export and `bin/rtrans-gene-panel --genes-file` (#79) |
| [docs/gene_panels.md](docs/gene_panels.md) | users | opt-in thematic gene-panel Excel/TSV exports (`gene_panels`, `bin/rtrans-gene-panel`) |
| [docs/advanced_steps.md](docs/advanced_steps.md) | users | opt-in advanced interpretation steps (`de_uncertainty` incl. registry-driven `edger_ql` consensus/CI-NA policy, `enrichment_modules`, `pathway_activity_de`, `plant_annotation`, `regulator_activity`, `contrast_meta`, `robustness` incl. opt-in edgeR QL LOO/voom sample weights/correlated-block paired sensitivity, `isoform_dtu`, `external_validation`, `reporting_checklist`) |
| [docs/annotation_reproducibility.md](docs/annotation_reproducibility.md) | users/reviewers | annotation release/URL/checksum pins, provenance and checksummed offline bundles (`bin/rtrans-annotation-bundle.py`, #37) |
| [docs/enrichment_summary.md](docs/enrichment_summary.md) | users/developers | opt-in multiple named custom GO/gene-set profiles and cross-model enrichment summary tables/workbook (`enrichment_summary`, #85) |
| [docs/localization.md](docs/localization.md) | users/developers | English-default locale catalog, Russian translations and locale-safe report formatting (#50) |
| [docs/report_redaction.md](docs/report_redaction.md) | users/reviewers | opt-in redaction of sensitive metadata in shareable HTML/report copies (#52) |
| [docs/batch_effects.md](docs/batch_effects.md) | users | opt-in batch-effect/surrogate sensitivity workflow (`batch_sensitivity`, #45; opt-in separate `count_model: edgeR_ql` count/QL sensitivity outputs, #80) |
| [docs/advanced_clustering.md](docs/advanced_clustering.md) | users | opt-in advanced sample clustering with bootstrap branch support (stability, not a p-value), deterministic gene-count/method/k selection by mean silhouette, manual overrides and per-model subsets (`advanced_clustering`, #84) |
| [docs/unwanted_variation.md](docs/unwanted_variation.md) | users | opt-in unwanted-variation factor (UVF) correction with before/after diagnostics, isolated `variant: uvf` corrected branch and optional corrected DE (#81) |
| [docs/bias_diagnostics.md](docs/bias_diagnostics.md) | users | opt-in transcript-length/expression-level bias diagnostics and isolated exploratory LogFC adjustment branch (`bias_diagnostics`, #87) |
| [docs/large_dataset.md](docs/large_dataset.md) | users | opt-in large-dataset reporting policy (`large_dataset:`): deterministic auto/always/never activation, bounded/sampled display artifacts, explicit manifests and unchanged canonical statistics (#90) |
| [docs/mirna_mode.md](docs/mirna_mode.md) | users/reviewers | explicit mRNA/miRNA input mode (`input_type`/`mirna_mode`), deterministic configurable auto-detection, mature/pre-miRNA/pri-miRNA identifier conventions, miRNA annotation inputs and safe skipped mRNA-only resources (#91) |
| [docs/qc_sex_swap.md](docs/qc_sex_swap.md) | users | opt-in sex-marker and sample-identity/duplicate-expression QC diagnostics (#46) |
| [docs/architecture_refactor.md](docs/architecture_refactor.md) | developers | package decomposition, shared cache adapter parity and ratchet policy (#57) |
| [docs/power_validation.md](docs/power_validation.md), [docs/featurecounts_validation.md](docs/featurecounts_validation.md) | reviewers | realistic/offline validation for power analysis and featureCounts import (#58); see also `docs/validation/` |
| [docs/environment_upgrade.md](docs/environment_upgrade.md) | developers | pinned edgeR 4.10.7 / limma 3.68.5 pair, clean lockfile rebuild and baseline refresh procedure (#74) |
| [docs/developer_architecture.md](docs/developer_architecture.md) | developers | architecture, contracts, testing/CI and migration summary (English) |
| [docs/architecture.md](docs/architecture.md) | developers (RU) | detailed Russian migration journal, audits and implementation evidence |
| [docs/feasibility/README.md](docs/feasibility/README.md) | reviewers | feasibility-only scoping notes for alternative splicing (#25) and multi-omics (#26) |
| [examples/metadata/README.md](examples/metadata/README.md) | users | synthetic metadata templates and onboarding checks for opt-in designs |
| [examples/minimal_project/README.md](examples/minimal_project/README.md) | users | committed minimal project fixture: required input contract, synthetic counts/samples/model, validation and plan commands (#93) |

The detailed Russian migration journal is [docs/architecture.md](docs/architecture.md);
its English architectural summary is [docs/developer_architecture.md](docs/developer_architecture.md).
The configuration reference is generated from `workflow/schemas/config.schema.yaml`
by `bin/gen_config_reference.py`; do not edit it manually.

## Capability status

Every capability is explicitly labelled with one of these statuses:

- **implemented** — implemented in the pipeline, covered by automated tests and
  documented with its manifests/outputs;
- **opt-in** — implemented, but only active when the corresponding explicit
  configuration block/metadata is provided (never inferred silently);
- **experimental** — implemented and tested, but kept outside the default
  `all` DAG or intended for exploratory use; interfaces/validation may change;
- **feasibility-only** — scoping notes plus standalone validators/fixtures
  only; **not pipeline steps** (no Snakemake rules, no `steps.*` flags, no
  config-schema block, no R implementation).

| Capability | Status | Entry points / notes |
| --- | --- | --- |
| Core legacy steps: `prepare`, `de`, heatmaps, inDetails, legacy enrichment/profiles, KEGG visualization, summaries | implemented | legacy organisms only (`legacy: false` organisms skip them with `not_applicable_for_organism`) |
| Organism-aware annotation cache and coverage (`annotations_all`, `annotation_coverage_all`) | implemented | Ensembl/Plants/Fungi/custom GTF, OrgDb, QuickGO, KEGG, Plant Reactome, MapMan, WikiPathways; coverage report; explicit release/URL/checksum pins, full per-collection provenance and checksummed offline annotation bundles (`bin/rtrans-annotation-bundle.py`, issue #37; see [docs/annotation_reproducibility.md](docs/annotation_reproducibility.md)) |
| Modern DE: DESeq2 + apeglm, limma-voom/trend, edgeR QL F-test (`edger_ql`, opt-in), fgsea, GSVA, ssGSEA, plots, optional two-sample descriptive log2FC (no p-values) | implemented | `modern_de_all` and restartable stages `modern_de_design_all`, `modern_de_de_all`, `modern_de_genesets_all`, `modern_de_plots_all`; method metadata centralized in [docs/de_method_registry.md](docs/de_method_registry.md) (#75) |
| Correlation-aware gene-set tests (`camera`, `fry`, `roast`) and ORA-like `kegga`/`goana` | opt-in | explicit `modern_de.features`; one shared TMM `DGEList`; separate `camera_*`/`fry_*`/`roast_*`/`kegga_*`/`goana_*` tables; explicit size filters, design/singularity skips and organism applicability (never silent human fallback); see [docs/correlation_aware_genesets.md](docs/correlation_aware_genesets.md) |
| Modern ORA/GSEA visualization (`enrichplot_viz`, `enrichplot_all`) | implemented | reads only manifest-declared `modern_de` inputs |
| Experiment QC and design diagnostics (`qc_all`, `steps.qc` default true) | implemented | `results/qc/*`, `qc_report.html`, `qc.manifest.json`; advisory flags, samples are preserved; optional opt-in sex-marker (`qc.sex_check`) and sample-identity/duplicate-expression (`qc.sample_identity`) diagnostics with explicit `not_applicable` elsewhere (issue #46; [docs/qc_sex_swap.md](docs/qc_sex_swap.md)) |
| Method comparison and consensus (`de_comparison`, `steps.de_comparison`) | implemented | issues #16/#64/#76; compares DESeq2/limma/edgeR QL estimates on the same effect and writes four-method consensus evidence (`de_consensus.tsv`, `de_consensus_summary.tsv`; statuses `robust_consensus`/`direction_conflict`/`method_disagreement`/`not_significant`/`insufficient_methods`; `de_comparison.consensus` config; descriptive two-sample models explicit `not_applicable`; see [docs/consensus_de.md](docs/consensus_de.md)). Consensus/agreement on same samples is not independent validation (RU: «согласие методов не является независимой валидацией»); p-values come from MLE tests; significance/overlap/UpSet/sign-disagreement/consensus thresholds use unshrunken `log2FoldChange_MLE` for DESeq2+apeglm when present (explicit fallback warning otherwise), correlations use shrunken effect LFC; columns/policy recorded in outputs/manifest |
| DE and expression Excel workbooks (`de_excel`, targets `de_excel_all`, `de_excel_joint_all`) | implemented | issue #27 and issue #86; `steps.de_excel`; pure Python/xlsxwriter; descriptive two-sample models are never ranked as significant; optional custom gene selection/order lists and TSV/CSV order files with manifest provenance (hashes, unmatched/excluded/capped IDs), opt-in descriptive sample-group mean/median CPM/log2CPM sheets (`group_column`, explicit NA policy, no p-values), and off-by-default compact sparklines/micro-heatmaps with documented scales and row/column safeguards; see [docs/de_excel.md](docs/de_excel.md) |
| Multiple named custom GO/gene-set profiles and cross-model enrichment summaries (`enrichment_summary_all`, `steps.enrichment_summary`) | opt-in | issue #85; explicit `enrichment_summary.sets` list of built-in/declared custom collections (e.g. `GO.custom`), per-set p-value weighted/sorted-or-clustered profiles, cross-model TSVs and optional workbook with collection source/SHA-256 and ID-mapping provenance; empty/unmatched sets and descriptive models explicit; see [docs/enrichment_summary.md](docs/enrichment_summary.md) |
| Large-dataset reporting policy (`large_dataset:`) | opt-in | issue #90; explicit `mode: auto\|always\|never`, thresholds/caps/seed, deterministic activation state recorded in analysis plan/manifests/run_manifest/reports; bounds only report display artifacts (group summaries or seeded CPM downsampling, table/plot caps, explicit omission records) while canonical counts/CPM, DE inference/enrichment statistics and statistical tables stay unchanged; see [docs/large_dataset.md](docs/large_dataset.md) |
| Cross-model overview (`cross_model_all`, `steps.cross_model`) | implemented | issue #17; explicit inferential/descriptive separation; comparability fingerprints (issue #39) with warn-and-retain policy |
| Conservative merged-model consensus tables (`merged_models_all`, `steps.merged_models`) | opt-in | issue #82; declarative `merged_models:` groups with explicit member `model` + `method` (`merging_method: min` only); manifest-declared inferential tables incl. `deseq2_apeglm`/`deseq2_mle`/`limma_voom`/`limma_trend`/`edger_ql`; compatibility guards (effect/contrast orientation, gene identifier space, method comparability, table/universe integrity) refuse ambiguous/opposite contrasts and descriptive models; outputs `results/merged_models/<id>/merged_de.tsv` + per-group/aggregate manifests + `merged_models_summary.tsv`, additive overview summary/findings and `run_manifest` ingestion; **conservative exploratory consensus, not independent replication or a formal p-value combination**; see [docs/merged_models.md](docs/merged_models.md) |
| Peak-level DE and peak-to-gene aggregation (`peaks_de_all`, `steps.peaks_de`) | opt-in | issue #89; standalone `peaks_de:` config with peak abundance table + genome GTF; coordinate/ID formats and chromosome normalization; promoter/gene-body/strand overlap rules with explicit antisense/nested/overlap/multi-mapping/unmapped reporting; peak-level DE via limma-voom/edgeR QL/DESeq2 (`de_engine: r_bioc`, recorded versions) or explicit local two-group Welch engine (`de_engine: local_welch`); deterministic aggregation policies (`most_significant`/`max_abs_logfc`/`average_logfc`) with up/down summaries; `by_peaks`/`by_genes` enrichment input tables with count/direction consistency; isolated `results/peaks_de/` manifest/hashes, plan/overview/run_manifest/check_results integration; see [docs/peaks_de.md](docs/peaks_de.md) |
| Validated per-model overrides (`model_overrides:`) | implemented | issue #92; strict whitelist keyed by model slug (`modern_de.features`/`gene_sets`, `de_comparison` thresholds/consensus, `de_excel` thresholds/top_n/limits/compact visuals); unknown models/keys/types/ranges and global/protected keys rejected with actionable errors; precedence base -> profile/defaults -> override without mutating global config; effective config, diff, applied overrides and canonical SHA-256 recorded in `analysis_plan.json`, per-model manifests, `run_manifest.json` and report params; default/empty no-op unchanged; see [docs/model_overrides.md](docs/model_overrides.md) |
| Gene search and gene card (`gene_lookup_all`, `steps.gene_lookup`) | implemented | issue #19 (enriched by issue #78): offline `results/gene_lookup/gene_lookup.html`, `gene_lookup.manifest.json` and TSV/JSON index; all active inferential methods incl. `edger_ql` with p-value/statistic/logCPM, documented 95% CI (DESeq2 approx Wald, limma moderated t when manifest residual df available, edgeR QL explicit CI-unavailable), compact heatmap + inline SVG forest plot, explicit descriptive no-p-values labels; optional gene-family membership (`gene_families`, #62), manifest-declared consensus evidence (`gene_consensus.tsv`, #76) and gene_panels membership (`gene_panel_membership.tsv`); structured/faceted search (`model:`/`method:`/`padj<`/`|log2FC|>=`/`direction:`/`family:`/`panel:`/`consensus:`), bulk pasted/uploaded lists with TSV export, explicit result/selection caps, deep links and selected-gene custom panel export (#79; [docs/gene_search.md](docs/gene_search.md)); provenance/CI definitions/package versions in manifest/JSON; see [docs/overview_and_gene_families.md](docs/overview_and_gene_families.md) |
| External gene-family sources (`gene_families_all`, `steps.gene_families`) | implemented | issues #60/#66/#67/#68; HGNC Gene Groups, Ensembl BioMart paralogue groups, AmaranthusGDB eggNOG/PFAM, MapMan bins, custom family/orthogroup imports (OrthoFinder wide/long, real `#query` eggNOG-mapper), shared OrthoFinder database with explicit `auto` DIAMOND fallback on SHA mismatch/zero mapped rows and optional de novo MCL fallback (`bin/rtrans-gene-family-db`; rejects empty membership imports/DBs); cached provenance under `resources/annotation_cache/<code>/families/`, normalized `results/gene_families/*`; see [docs/gene_family_db.md](docs/gene_family_db.md) |
| Unified offline overview and findings (`overview_all`, `steps.overview`) | implemented | issue #61; `results/index.html` with biological + QC findings (consensus evidence annotates robust hits and adds deduplicated model-level method disagreement, #76), gene-family browser, links to existing detailed reports; `results/overview/*` JSON/TSV/manifest; see [docs/overview_and_gene_families.md](docs/overview_and_gene_families.md) |
| Thematic gene-panel Excel/TSV exports (`gene_panels_all`, `steps.gene_panels`, `bin/rtrans-gene-panel`) | opt-in | candidate panels `cell_wall`/`lignin`/`phenylpropanoid` + custom panels (incl. `--genes-file` from gene_lookup selection TSV/first-column/one-per-line list with provenance); filterable workbooks with DE (including edgeR QL and general consensus status), enrichment, cross-model and family sheets; per-panel `gene_lookup_url` deep links in manifest/README; `results/gene_panels/*`; see [docs/gene_panels.md](docs/gene_panels.md) and [docs/gene_search.md](docs/gene_search.md) |
| Advanced interpretation steps (`advanced_all`, individual `*_all` targets, `steps.<step>`) | opt-in | `de_uncertainty`, `enrichment_modules`, `pathway_activity_de`, `plant_annotation`, `regulator_activity`, `contrast_meta`, `robustness`, `isoform_dtu`, `external_validation`, `reporting_checklist`; explicit manifest statuses (`ok`/`partial`/`empty`/`unavailable`/`error`/`skipped`), exploratory labels/caveats for `plant_annotation`, `regulator_activity` (heuristic, not validated ULM/AUCell) and `isoform_dtu` (exploratory limma, not DRIMSeq/DEXSeq DTU); `de_uncertainty` includes registry-driven `edger_ql` columns/consensus with explicit NA CI, and `robustness` adds opt-in edgeR QL LOO, voom sample-weight and paired correlated-block sensitivity paths (issue #80); `bin/rtrans-fetch-functional-db` downloads PlantTFDB/CAZy/MapMan resources in 64 KiB chunks with SHA-256 provenance; see [docs/advanced_steps.md](docs/advanced_steps.md) |
| Offline interactive dashboard (`dashboard_all`, `steps.dashboard`) | implemented | issue #18; self-contained HTML with static fallback, explicit data caps |
| Quarto reports (`reports_all`) | implemented | per-model HTML reports and summary report; English UI default with selectable Russian locale/catalog, locale metadata and locale-safe display formatting (issue #50; [docs/localization.md](docs/localization.md)); opt-in `reporting.redaction` share mode masks sensitive identifiers/phenotype fields in report copies while leaving local raw results intact (issue #52; [docs/report_redaction.md](docs/report_redaction.md)) |
| WGCNA (`wgcna_all`, `steps.wgcna` + `wgcna_groups`) | implemented | any organism; enabled explicitly by config |
| Shared validated raw-counts cache (`counts.cache`: `auto`/`"on"`/`"off"`, `bin/rtrans-cache.py`, `bin/rtrans.py cache`) | implemented | issues #10/#35/#59; adaptive `auto` bypasses cache for inputs below `counts.cache_auto_max_bytes` (default 1 MiB) with explicit `status="bypassed"`/`auto_policy` and no publication overhead, otherwise uses cache with explicit warning/fallback (`"on"` forces cache/fails loudly, `"off"` direct read); prune dry-run/apply with TTL/size/LRU + in-use locks; `run_manifest` `cache_summary` footprint/hit-miss/bypassed savings |
| Run provenance and artifact integrity (`run_manifest_all`, `bin/check_run.py`) | implemented | issue #12; `run_manifest.json`, `results/runs/<run_id>/` archives, optional RO-Crate export |
| Run comparison CLI (`bin/rtrans.py compare`, `bin/rtrans compare`) | implemented | issue #20; semantic config/input/design/software/resource/artifact/effect comparison |
| Publication package (`publication_all`, `steps.publication`) | implemented | issue #21; `methods.md`/`methods.docx`, BibTeX, software versions and supplementary tables from actual run facts |
| Metadata templates for opt-in designs | implemented | synthetic onboarding examples under `examples/metadata/`: `examples/metadata/paired/`, `examples/metadata/time_course_irregular/`, `examples/metadata/survival_right_censored/` |
| Paired / repeated-measures designs (`paired:`) | opt-in | issue #22; categorical **fixed** subject effects as the only primary model; QC/manifests record missing pairs, duplicates and confounding; issue #80 adds opt-in `robustness.correlated_subject_sensitivity` (`duplicateCorrelation` + `lmFit(block=subject)`) as an explicitly labelled sensitivity diagnostic with a documented different estimand |
| Survival analysis (`survival_all`, `steps.survival`) | opt-in | issue #24; mandatory explicit time/units/event/censor metadata; Cox PH per gene, no event inference, no hidden dichotomization |
| Longitudinal / time-course analysis (`time_course_all`, `steps.time_course`) | opt-in | issue #23; mandatory explicit time/units; linear/spline trends, fixed subject effects only, explicit warnings for sparse/missing timepoints |
| Batch-effect sensitivity analysis (`batch_sensitivity_all`, `steps.batch_sensitivity`) | opt-in | issue #45; explicit `batch_sensitivity:` config; unadjusted vs known-batch/surrogate (`residual_svd`/`sva`) side-by-side OLS sensitivity summaries, confounding diagnostics and guards; counts are never modified; opt-in `count_model: edgeR_ql` separate exploratory edgeR QL outputs with explicit skipped/error statuses (issue #80); see [docs/batch_effects.md](docs/batch_effects.md) |
| Advanced sample clustering (`advanced_clustering_all`, `steps.advanced_clustering`) | opt-in | issue #84; explicit `advanced_clustering:` config; distance metrics (Pearson/Spearman 1-cor, Euclidean, Manhattan, Canberra, maximum), top-variable gene grid, hclust methods, deterministic mean-silhouette selection, bootstrap branch support BP (cluster stability, not a p-value), manual k/gene_count overrides with rationale, per-model sample subsets, MDS views and explicit skipped/warning states; base R only (no new dependencies); see [docs/advanced_clustering.md](docs/advanced_clustering.md) |
| Unwanted-variation factor correction (`unwanted_variation_all`, `steps.unwanted_variation`) | opt-in | issue #81; explicit `unwanted_variation:` config and factors TSV (`factors_file` declared input); deterministic weighted sequential factor correction of log-CPM/CPM with pseudo-count policy, association weighting, rounds/decay, max correction ratio, revert-if-worse guard, before/after PCA/MDS and per-gene diagnostics under `results/unwanted_variation/`; canonical counts/DE never modified; optional isolated corrected DE branch marked `variant: uvf` (exploratory/adjusted); see [docs/unwanted_variation.md](docs/unwanted_variation.md) |
| Transcript-length / expression-level bias diagnostics (`bias_diagnostics_all`, `steps.bias_diagnostics`) | opt-in | issue #87; explicit `bias_diagnostics:` config with gene-length TSV or organism annotation table; deterministic bin/correlation/regression diagnostics, plots, group-confounding warnings and manifest provenance; optional exploratory transcript-length LogFC adjustment written only under `results/bias_diagnostics/transcript_length_adjusted/` (`variant: transcript_length_adjusted`, strength/forced-fit/bad-fit policies, skipped-gene reasons); default DE tables and counts are never modified; exploratory branch is not a substitute for experimental design; see [docs/bias_diagnostics.md](docs/bias_diagnostics.md) |
| miRNA / small-RNA input mode (`input_type`, `mirna_mode`) | implemented | issue #91; explicit `input_type: mrna|mirna` or `mirna_mode: auto|true|false` with deterministic feature-ID auto-detection (configurable patterns/thresholds, ambiguous `species: other` requires explicit choice); miRNA mode skips mRNA annotation/GO/gene-set/orthology resources explicitly, accepts miRBase-style/custom `mirna_annotation` and optional `gene -> miRNA` target tables, preserves mature/pre-miRNA/pri-miRNA IDs, records resolved mode/source/reason/annotation provenance in `analysis_plan.json`/`run_manifest.json`/reports and uses locale-aware `gene -> miRNA` labels; target prediction/enrichment is out of scope; see [docs/mirna_mode.md](docs/mirna_mode.md) |
| Custom gene sets and ID/orthology mapping (`custom_gene_sets`, `id_mappings`) | experimental | issue #28/#83; declarative GMT/TERM2GENE collections and table/DIAMOND mappings; George-compatible gene-to-GO annotation/term-description adapter (`format: go_annotation`, e.g. `GO.custom`); validate external mappings/annotations before production use; see [docs/annotation_reproducibility.md](docs/annotation_reproducibility.md) |
| Prospective power/sample-size analysis (`bin/rtrans-power.py`) | experimental | issue #44; standalone stdlib NB2 simulation for two-group, paired and multi-group designs with explicit contrasts/effect sizes; not part of `all`/config schema; see `docs/power_analysis.md` |
| Optional featureCounts counts import (`bin/rtrans-import-counts.py`) | experimental | issue #47; standalone featureCounts matrix/tables adapter with sample/ID/annotation validation and provenance; not part of `all`/default environment; see `docs/import_counts.md` |
| Benchmark tooling (`benchmark_summary`, `benchmarks_all`, fixture profiles, counts-cache benchmark) | experimental | issues #11/#33/#59; optional targets outside `all`; resource defaults are requested values, measured baselines are recorded separately (including `benchmarks/baselines/counts_cache_auto_policy.yaml`) |
| Real-data reference baseline (`tests/reference/real_atlant_2026/`) | implemented | issue #42/#56; compact Atlant 184-library/13-model baseline with refresh script, previous-baseline comparison and pre-release freshness check (`bin/check_release_readiness.py --require-fresh`); raw data not committed |
| Alternative splicing module | feasibility-only | issue #25; scoping notes only, **not pipeline steps**: [docs/feasibility/alternative_splicing.md](docs/feasibility/alternative_splicing.md), standalone validator + fixture |
| Multi-omics integration and sample alignment | feasibility-only | issue #26; scoping notes only, **not pipeline steps**: [docs/feasibility/multi_omics.md](docs/feasibility/multi_omics.md), standalone validator + fixture |

### Feasibility-only notes (issues #25 and #26) are not pipeline steps

Issues #25 (alternative splicing) and #26 (multi-omics integration) are
feasibility-only scoping modules: they document options, contracts and
limitations and ship standalone Python validators and synthetic fixtures, but
they do **not** add Snakemake rules, `steps.*` flags, config-schema blocks or
R code. Issue #25 is feasibility-only with a conditional GO only for a future
separate optional module; issue #26 is feasibility-only with a conditional GO
only for a future separate optional prototype. See
[docs/feasibility/README.md](docs/feasibility/README.md),
[docs/feasibility/alternative_splicing.md](docs/feasibility/alternative_splicing.md)
and [docs/feasibility/multi_omics.md](docs/feasibility/multi_omics.md).

## Requirements

- Linux (Snakemake is not natively supported on Windows).
- [micromamba](https://mamba.readthedocs.io/) or conda/mamba.
- Production environment: `workflow/envs/rtrans.yaml` with exact linux-64
  builds pinned in `workflow/envs/rtrans.lock.linux-64.txt` (checked by
  `python bin/check_env_lock.py`).
- Separate CI environments: `workflow/envs/rtrans-bioc-ci.yaml` for
  Bioconductor/Quarto integration and `workflow/envs/rtrans-e2e-ci.yaml` for
  the offline end-to-end Snakemake fixture.
- Python 3.12 (workflow utilities use `pyyaml`, `openpyxl`, `pandas`,
  `jsonschema`, `xlsxwriter`).

## Quick start

### Golden path: `rtrans` commands (`init` -> `validate` -> `doctor` -> `plan --summary` -> `run`)

After setting up the environment (pinned recipe in the next subsection), the
primary user path uses only `rtrans` commands (issues #94/#96/#97/#98):

```bash
rtrans init my_study --non-interactive               # or interactive on a TTY
rtrans validate my_study/config.yaml
rtrans doctor my_study/config.yaml
rtrans plan --config my_study/config.yaml --summary
rtrans run --dry-run --project my_study --cores 1    # DAG validation only; no jobs
rtrans run --project my_study --cores 4              # default target `all`
```

Replace `rtrans` with `python bin/rtrans.py` when `bin/` is not on `PATH`
and run the commands from the RTrans checkout root.

`rtrans init <project-dir>` creates a minimal `config.yaml` (organism, one
model, `preset: minimal` with only `modern_de` enabled), `samples.tsv`,
placeholder `counts/` or references to your own `--counts-dir`/`--counts-table`
and `--samples`, plus a short `README.md` with the exact next commands. It
validates the generated project through the same configuration validator and
prints created files and commands. Interactive mode asks for organism, counts
path/format, samples source/template and comparison/contrast; use
`--non-interactive`/`--yes` with flags (`--organism`, `--counts-dir`,
`--counts-table`, `--samples`, `--sample-template`, `--model-name`,
`--formula`, `--contrast`, `--coefficient`, `--force`) for deterministic
non-interactive generation. Existing non-empty files are never overwritten
without `--force` or an interactive confirmation.

`rtrans doctor` is a read-only preflight (environment/packages, counts/sample
alignment, predictors, annotation/opt-in inputs, writable results) and
`rtrans plan --summary` prints a deterministic read-only review of the
resolved plan. `rtrans run` is the primary run entrypoint (issue #98): without
an explicit target it runs the safe default `all`; `--project DIR` accepts an
`rtrans init` project (`DIR/config.yaml`) or an RTrans project copy
(`DIR/config/config.yaml`), equivalent to passing that config with
`--configfile`. Before execution it prints a concise resolved context
(organism/profile, input mode, model/step summary, warnings, selected target,
cores and output locations); `--dry-run`/`-n` validates the DAG without
executing jobs. It never prompts interactively (CI-safe; `--yes`/
`--no-confirm` are accepted for scripts) and on failure points to
logs/manifests and suggests `rtrans status`/`rtrans report`. `--cores`,
`--configfile`, `--profile`, `--organism`, raw Snakemake options
(`--snakemake-arg TOKEN` or arguments after `--`) and explicit targets remain
supported; see `rtrans run --help` and [docs/cli.md](docs/cli.md).
Snakemake is only the underlying engine for advanced/custom use.

### Optional Excel project template and importer (issue #95)

Excel is an optional front-end for manual entry when convenient; the canonical
`config.yaml` + `samples.tsv` remain the reproducible source of truth and are
the only files used by `validate`/`plan`/`run`. After import, edits to the
workbook require re-import (the workbook is never a runtime input):

```bash
rtrans init --excel-template my_template.xlsx
rtrans init my_study --from-excel my_template.xlsx --json
```

A clean modern template workbook is committed at
`examples/templates/rtrans_project_template.xlsx` with sheets `Experiment`,
`Samples`, `Models`, optional `Options` and a `README` instructions sheet,
dropdown/data validation and stable headers. The importer maps those sheets to
canonical `config.yaml`/`samples.tsv` through the shared validator/planner and
reports blocking problems at cell granularity (for example
`Samples!C14: missing sample name`); `--json` returns structured diagnostics.
Merged cells, missing/duplicate sheets or headers, unknown predictors/columns,
duplicate sample/model identifiers, empty required cells, invalid
contrast/formula/boolean/options, formulas without cached values and macros are
rejected (external links are ignored with a warning); no network access is
used. `openpyxl` is optional and imported lazily only by
`--excel-template`/`--from-excel`; default non-Excel commands do not require
it. Install it separately to use the Excel front-end.

### Bundled example (full config) and advanced/custom Snakemake use

```bash
git clone https://github.com/Kiry921/RTrans.git
cd RTrans
git checkout snakemake

# 1. Create the pinned environment (linux-64) and check lock/spec consistency
micromamba create -y -p "$HOME/envs/rtrans" -f workflow/envs/rtrans.lock.linux-64.txt
python bin/check_env_lock.py
bash bin/postinstall-quarto-fix.sh "$HOME/envs/rtrans"
export PATH="$HOME/envs/rtrans/bin:$PATH"

# 2. Configuration: the example is already converted in config/config.yaml;
#    regenerate from the Excel parameter workbook if needed
python bin/rtrans-params-to-yaml.py examples/RTrans.parameters.xlsx --out-dir config
python bin/rtrans.py validate config/config.yaml
python bin/rtrans.py doctor --config config/config.yaml
python bin/rtrans.py plan --config config/config.yaml --summary

# 3. Preview and run the full example through the primary rtrans entrypoint
python bin/rtrans.py run --dry-run --cores 1
python bin/rtrans.py run --cores 8

# 4. Open results/index.html and validate results/provenance
python bin/rtrans.py report all --results results --config config/config.yaml
```

Snakemake remains the underlying workflow engine and the advanced/custom
interface for individual targets or raw options (see
[docs/cli.md](docs/cli.md), `rtrans run --help` and the
[user guide](docs/user_guide.md)). The same individual targets can still be
run directly with Snakemake when needed:

```bash
snakemake -n --cores 1
snakemake annotations_all --cores 1
snakemake modern_de_all --cores 4
snakemake de_excel_all --cores 1
snakemake de_excel_joint_all --cores 1
snakemake enrichment_summary_all --cores 1  # only when enrichment_summary is configured
snakemake gene_families_all --cores 1
snakemake gene_lookup_all --cores 1
snakemake gene_panels_all --cores 1   # only when steps.gene_panels/gene_panels.enabled is enabled
snakemake advanced_all --cores 4      # only for explicitly enabled advanced steps
snakemake merged_models_all --cores 1 # opt-in merged_models config groups (#82)
snakemake peaks_de_all --cores 1     # opt-in peaks_de config block (#89)
snakemake all --cores 8
```

The unified offline entry point is `results/index.html`: it summarises the
run, shows a findings feed (biological hits and QC/method caveats), groups
genes by external family sources, and links to the detailed reports. Gene
families are resolved from external resources by `gene_families` (human:
HGNC Gene Groups, with Ensembl paralogues available via an explicit `sources`
list; other Ensembl organisms: BioMart paralogues, Amaranthus:
eggNOG/PFAM/MapMan, or custom/orthogroup imports) with cached
SHA-256 provenance; see
[docs/overview_and_gene_families.md](docs/overview_and_gene_families.md).

The example pipeline runs on `config/config.yaml` and `counts_data/` (human
example). For plants, fungi, yeast or unpublished genomes see organism profiles
in `workflow/organisms.yaml`, `custom_gene_sets`/`id_mappings`, and the
[user guide](docs/user_guide.md). Full configuration keys, defaults and
descriptions are in the generated
[configuration reference](docs/configuration_reference.md).

## Minimal input contract (issue #93)

A new project needs only:

- `species` — organism name/KEGG code (optional `organism` profile resolves
  from it);
- `results_dir` — output directory;
- `samples` — TSV with a `Sample names` column;
- `counts` — directory (`counts.dir` + `counts.suffix`) **or** one matrix
  table (`counts.table`);
- `models` — non-empty list of `{name, slug}` entries, with optional explicit
  `formula`, `coefficient`, `contrast` and `reference_levels`.

Everything else is optional with safe defaults: `parameters_file` (legacy
Excel workbook), annotation pins, `annotations`/`analyses_groups`/`wgcna_groups`,
enrichment/gene-set settings, reports, `steps`/`preset` and every opt-in block
(`wgcna`, `survival`, `time_course`, `batch_sensitivity`, `advanced_clustering`,
`unwanted_variation`, `bias_diagnostics`, `merged_models`, `peaks_de`,
`paired`, `model_overrides`, ...). Opt-in steps stay disabled with explicit
skip reasons, and without `parameters_file` legacy Excel-based steps are
skipped with `missing_legacy_parameters` instead of silently requiring the
workbook (the modern stack computes CPMs from raw counts).

The committed offline example `examples/minimal_project/config.yaml` contains
minimal config + synthetic samples/counts/model (no Excel, no optional step
blocks, no network):

```bash
python bin/rtrans.py validate examples/minimal_project/config.yaml
python bin/rtrans.py plan --config examples/minimal_project/config.yaml --stdout
```

Missing-field and unknown-key schema errors list the required contract and
optional sections directly, and `--json` emits a machine-readable report with
the `minimal_contract` block. See
[docs/user_guide.md](docs/user_guide.md),
[docs/ru/user_guide.md](docs/ru/user_guide.md),
[docs/configuration_reference.md](docs/configuration_reference.md) and
[examples/minimal_project/README.md](examples/minimal_project/README.md).

## Input and design essentials

- `config/config.yaml` is the single control point for the DAG; it is validated
  against `workflow/schemas/config.schema.yaml` at every Snakemake start and by
  `python bin/check_config.py config/config.yaml`.
- `samples` points to a TSV table whose first column is `Sample names`;
  `counts.dir` + `counts.suffix` or `counts.table` declare raw counts. Counts
  are validated strictly: no NA-to-zero substitution, identical gene sets
  across samples, non-negative finite values, explicit
  `counts.fractional_policy` (`reject` by default, or explicit `round` logged
  in manifests).
- Multi-coefficient models require an explicit `coefficient` or `contrast`
  (with optional `reference_levels`); the effect is verified for estimability
  and recorded in `modern_de.manifest.json` and reports.
- When `counts.table` or merged sample names are used, `merge_samples_separator`
  controls splitting; a direct sample file always takes precedence over merged
  parts.
- `parameters_file` is optional legacy Excel input for the legacy `prepare`/`de`
  steps only; manual/minimal configs do not need it.
- Opt-in designs require explicit metadata: see `paired:` (fixed subject
  effects), `survival:` (time, unit, event/censor codes), `time_course:`
  (time column/unit), `advanced_clustering:` (distance metric, gene-count grid,
  methods, bootstrap replicates, manual overrides/subsets; #84) and the synthetic
  templates in `examples/metadata/`.
  Scientific assumptions and restrictions are documented in
  [docs/methods_and_limitations.md](docs/methods_and_limitations.md).

## Configuration presets

Configs may select a named preset (`preset: minimal|core|full` in
`config/config.yaml`) instead of listing every `steps.*` flag: `minimal` runs
the core analysis, `core` adds standard QC/reporting, and `full` enables all
non-opt-in steps. Explicit `steps.*` flags always override the preset; opt-in
modules (`wgcna`, `survival`, `time_course`, `batch_sensitivity`,
`advanced_clustering`) are never enabled by a preset.
Old configs without a preset keep previous defaults, and validation/plan
reports list default-enabled additions for migration review. See
[docs/configuration_reference.md](docs/configuration_reference.md),
[docs/user_guide.md](docs/user_guide.md) and the
[architecture journal](docs/architecture.md).

## Unified `rtrans` CLI

The same validation, planning, run-comparison, status/report checks and cache
inspection are available through `python bin/rtrans.py <command>` (on POSIX:
`bin/rtrans <command>`): `init`, `validate`, `doctor`, `plan`, `run`, `status`,
`report`, `cache`, `compare`. Wrappers invoke the existing scripts/Snakemake
rather than duplicating logic and support `--json`, config/profile overrides
and safe Snakemake pass-through; exit codes are 0 success, 1 validation/check
failure, 2 incompatible runs in `compare`, 127 missing Snakemake. `rtrans
validate` diagnostics include file/location, offending value, expected
value/type and a concrete hint; `rtrans doctor` is a read-only preflight
(environment, counts/sample alignment, predictors, annotation/opt-in inputs,
writable results; `--strict` turns warnings into failure). `rtrans plan
--summary` prints a deterministic read-only pre-run review of the resolved
plan (organism, models, inputs, step table with skip reasons, DE
features/gene sets, large dataset/model-override warnings, expected outputs
and next commands) without writing the plan file; `--format
summary|json|yaml` selects the output format (default JSON contract
unchanged). Recommended golden path: `rtrans init` -> `rtrans validate` ->
`rtrans doctor` -> `rtrans plan --summary` -> `rtrans run --dry-run` ->
`rtrans run`. `rtrans run` is the primary entrypoint: default target `all`,
`--project DIR` for initialized/project configs, pre-run resolved context
(organism/input mode/steps/target/cores/outputs/warnings), dry-run DAG
validation only, failure hints to logs/manifests plus `rtrans status`/
`rtrans report`, and safe list-based Snakemake pass-through for advanced use;
see `rtrans run --help`. See
[docs/cli.md](docs/cli.md) for commands and JSON contracts; cache lifecycle
pruning (`list`/`info`/`prune`) is provided by
`python bin/rtrans-cache.py` (see [docs/cache_management.md](docs/cache_management.md)).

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

## Scaling large offline reports

Offline HTML/JSON reports record explicit limits and truncation in both the UI
and manifests (`dashboard`, `gene_lookup`, `compare`, `de_excel`). Very large
studies can use the optional split-file mode (`--split-files` on
`dashboard.py` / `gene_lookup.py`, or `split_files=True`) to stage table
chunks into external JavaScript files loadable from `file://` and avoid
duplicated embedded payloads, while the default Snakemake outputs remain
self-contained inline pages. Reproducible benchmarks and recommended limits:
`python benchmarks/offline_reports_benchmark.py run --profile smoke --split-files --out-dir /tmp/rtrans_offline_bench`
(see `benchmarks/README.md`).

## Prospective power and sample size

The opt-in standalone tool `python bin/rtrans-power.py` (stdlib only, plus
PyYAML for YAML configs; `workflow/scripts/power_analysis.py`) performs
deterministic negative-binomial (NB2) power and sample-size calculations for
`two_group`, `paired` and `multi_group` designs with explicit contrasts,
dispersion/BCV or pilot-count method-of-moments estimates, and mandatory
explicit effect sizes (never guessed). It writes a reproducible Markdown
report, TSV results and a manifest with parameters/assumptions/software
versions/SHA-256 inputs; it is not part of the default DAG or config schema.
See [docs/power_analysis.md](docs/power_analysis.md) and
`examples/power_analysis/example_config.yaml`.

## Optional upstream counts import

RTrans starts from validated raw counts (it does not process FASTQ/BAM by
itself). For the common featureCounts route, an optional standalone adapter
(`bin/rtrans-import-counts.py`, not part of `snakemake all` or the default
environment) maps sample columns and gene IDs, validates annotation
consistency and emits the validated counts contract plus provenance. See
[docs/import_counts.md](docs/import_counts.md) for usage and limitations
(Salmon/kallisto/tximport are not implemented).

## Validation, tests and CI

Local checks used by CI (Python dependencies: `pyyaml openpyxl pandas
jsonschema xlsxwriter coverage`, plus `ruff` and `mypy`):

```bash
# Configuration, results and run provenance
python bin/check_config.py config/config.yaml
python bin/check_results.py --results results --config config/config.yaml
python bin/check_run.py --results results

# Test suite, static analysis and documentation
python -m unittest discover -s tests -p "test_*.py" -v
python -m ruff check .
python -m mypy
python bin/check_static.py
python bin/gen_config_reference.py --check
python bin/check_docs.py
```

R integration tests live in `tests/test_*.R` (see the
[developer architecture guide](docs/developer_architecture.md) for the full
command list; R/Rscript is required on the server/CI). CI jobs include
`python-tests`, `static-analysis`, `snakemake-dry-run`, `r-tests`,
`lockfile-e2e`, `bioc-integration` and `e2e-fixture`.

- `bioc-integration` uses the pinned `workflow/envs/rtrans-bioc-ci.yaml`
  environment, the deterministic fixture `tests/fixtures/bioc/`, the reviewed
  baseline `tests/reference/bioc/baseline.json`,
  `tests/test_bioc_integration.R`, `tests/test_correlation_genesets_bioc.R`,
  `tests/bioc/update_baselines.R` and is documented in `tests/bioc/README.md`.
- `e2e-fixture` uses the minimal pinned `workflow/envs/rtrans-e2e-ci.yaml`
  environment and generates an offline project with
  `python benchmarks/run_fixture.py generate --profile ci_smoke --out-dir /tmp/rtrans_e2e_ci --link-mode copy`,
  runs `snakemake all --cores 2`, then verifies results with
  `bin/check_results.py --config`, `bin/check_run.py` and
  `bin/check_e2e_fixture.py`.
- Documentation checks (`python bin/check_docs.py` and
  `tests/test_docs_structure.py`) verify relative links/anchors, documented
  example paths/commands, Snakemake targets, status labels, feasibility-only
  #25/#26 notes, balanced Markdown code fences, non-empty required sections
  and that the generated configuration reference is up to date.

## Documentation maintenance

- Change the configuration schema in `workflow/schemas/config.schema.yaml`, then
  regenerate `docs/configuration_reference.md` with
  `python bin/gen_config_reference.py` and verify with `--check`.
- Update the English [user guide](docs/user_guide.md) and/or Russian
  [user guide](docs/ru/user_guide.md), [methods and limitations](docs/methods_and_limitations.md),
  and [developer architecture](docs/developer_architecture.md) as appropriate;
  keep the detailed migration evidence in [docs/architecture.md](docs/architecture.md).
- Run `python bin/check_docs.py` and `python -m unittest tests.test_docs_structure -v`
  before committing documentation changes.

## License

The original RTrans repository did not include a license file; this fork keeps
that state until it is agreed with the original author.

