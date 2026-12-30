# Расширенная интерпретация RNA-seq (`advanced_steps`, opt-in)

Набор опциональных шагов RTrans для интерпретации и проверки устойчивости
дифференциальной экспрессии. Все шаги выключены по умолчанию, включаются
явно в `steps:` и требуют включённого `modern_de` (кроме отдельных
зависимостей, перечисленных ниже). Результаты пишутся в
`results/<step>/<step>.manifest.json` и проверяются
`bin/check_results.py` / `run_manifest`.

## Шаги

| Шаг | Что делает | Основные выходы |
|---|---|---|
| `de_uncertainty` | Приближённые 95% CI для log2FC (DESeq2 по `lfcSE`, limma по `logFC/t` и остаточной df; для edgeR QL CI явно `NA` — см. ограничения), консенсус методов из реестра (включая `edger_ql`, если таблица объявлена), чувствительность к сетке порогов `padj` × `|LFC|` | `de_uncertainty.tsv.gz`, `de_uncertainty_summary.tsv` |
| `enrichment_modules` | Кластеризация избыточных FGSEA/ORA-терминов по Jaccard перекрытию leading-edge генов; representative term, состав темы, направление | `enrichment_modules.tsv`, `enrichment_modules_terms.tsv` |
| `pathway_activity_de` | limma по GSVA/ssGSEA-матрицам с дизайном/контрастом модели | `pathway_activity_de.tsv.gz`, `pathway_activity_de_summary.tsv` |
| `plant_annotation` | Exploratory rule-based (эвристические) TF-семейства, CAZy-семейства, функциональные классы; PlantTFDB TF-семейства через общую OrthoFinder-ортологию; опционально внешние mapping-таблицы. В манифесте и таблице помечается `evidence_level=exploratory`, `method_class=exploratory` | `functional_annotations.tsv`, `functional_annotation_summary.tsv` |
| `regulator_activity` | Exploratory эвристика активности TF (`method_class=exploratory`, `evidence_level=exploratory`) по внешнему TF-target prior, PlantRegMap через общую OrthoFinder-ортологию (`plantregmap_orthology`) или явному co-expression proxy; это не валидированные ULM/AUCell | `regulator_activity.tsv.gz`, `regulator_activity_summary.tsv`, `tf_targets_used.tsv.gz` |
| `contrast_meta` | Direction-aware consistency across contrast groups (`contrast_groups` or models in the same group): n models, up/down, consistency, meta-score, rank; additive consensus status counts from manifest-declared `de_consensus.tsv` | `contrast_meta_genes.tsv`, `contrast_meta_summary.tsv` |
| `robustness` | Leave-one-sample-out sensitivity (exact OLS updates) and PCA surrogate sensitivity on `log2(CPM+1)`; optional paths: edgeR QL full fit + LOO sign stability, voom sample/quality weights, and paired correlated-block (`duplicateCorrelation`) sensitivity | `robustness_genes.tsv.gz`, `robustness_summary.tsv` |
| `isoform_dtu` | Exploratory limma transcript-level DE и transcript-usage из декларированной матрицы транскриптов; sample-колонки ограничены declared sample IDs; NA-строки исключаются (не заменяются нулём); не DTU-тест (DRIMSeq/DEXSeq/stageR не реализованы); при отсутствии матрицы — явный `unavailable` | `isoform_dtu.tsv.gz`, `isoform_dtu_summary.tsv` или `isoform_dtu_status.tsv` |
| `external_validation` | Ортологи из общей семейной БД (medicago/arabidopsis/linum/amaranthus) и опциональные внешние replication-таблицы | `external_validation_orthologs.tsv.gz`, `external_validation_replication.tsv`, `external_validation_summary.tsv` |
| `reporting_checklist` | Автоаудит отчётности: образцы, модели, методы DE, shrinkage, FDR, статусы манифестов advanced-шагов (`status`/`status_detail`), provenance, ручные пункты | `reporting_checklist.tsv` |

## Пример конфигурации

Все перечисленные шаги включаются явно; параметры ниже опциональны и имеют значения по умолчанию.

```yaml
steps:
  modern_de: true
  de_uncertainty: true
  enrichment_modules: true
  pathway_activity_de: true
  plant_annotation: true
  regulator_activity: true
  contrast_meta: true
  robustness: true
  isoform_dtu: true
  external_validation: true
  reporting_checklist: true

de_uncertainty:
  padj_thresholds: [0.01, 0.05, 0.1]
  lfc_thresholds: [0.0, 0.5, 1.0, 1.5]

enrichment_modules:
  padj_threshold: 0.1
  jaccard_threshold: 0.25
  max_terms: 250

plant_annotation:
  external_db_dir: resources/functional_db

regulator_activity:
  plantregmap_file: resources/functional_db/plantregmap/regulation_merged_Ath.txt
  plantregmap_profile: arabidopsis
  plantregmap_evidence: [FunTFBS, literature, ChIP-seq]
  max_targets_per_tf: 500
  min_targets: 5

contrast_meta:
  contrast_groups:
    organ_F: [org_f_s3_vs_s1, org_f_f3_vs_f1]
    stress_ld: [stress_ld_f1_a_vs_c, stress_ld_f1_d_vs_c]

robustness:
  models: all          # или список slug-ов
  surrogate_pcs: 2
  # opt-in sensitivity paths (по умолчанию false; основные OLS/PCA пути не меняются)
  edger_ql_loo: false              # edgeR QL full fit + leave-one-sample-out sign stability
  edger_ql_max_loo_samples: 24     # guard: при большем n оставить full fit, LOO пропустить явно
  voom_sample_weights: false       # edgeR::voomLmFit(sample.weights=TRUE) / limma quality weights
  correlated_subject_sensitivity: false  # paired: duplicateCorrelation + lmFit(block=subject)
  paired_correlated_min_subjects: 3

isoform_dtu:
  transcript_counts: null   # путь к TSV/GZ: transcript_id, gene_id + declared sample columns
  models: [org_f_s3_vs_s1]

external_validation:
  reference_species: [medicago, arabidopsis, linum, amaranthus]
  replication_tables: {}
```

## Загрузка внешних баз

Публичные базы скачиваются чанками (по умолчанию 64 КБ, `Range`/resume,
retry, SHA-256) в `resources/functional_db/`:

```bash
python bin/rtrans-fetch-functional-db --root . --chunk-size 65536
```

В `resources/functional_db/` кэшируются PlantTFDB TF-списки (Arabidopsis,
Medicago truncatula, Linum, Amaranthus), CAZy data archive, MapMan X9.0
diagrams и PlantRegMap TF-target таблицы (Arabidopsis и Medicago truncatula;
merged и FunTFBS). PlantRegMap файлы лежат на публичном FTP-зеркале CBI
(`ftp://ftp.cbi.pku.edu.cn/pub/database/PlantRegMap/08-download/`); при
недоступности или медленном FTP их можно заранее скачать и положить в
`resources/functional_db/plantregmap/` с сохранением имён файлов — загрузчик
отметит их как `cached` и включит SHA-256 в манифест.

`plant_annotation` автоматически использует PlantTFDB TF-семейства,
перенесённые через общую OrthoFinder-базу (`planttfdb_orthology`), а также
локальные `tf_mapping`/`cazy_mapping`/`mapman_mapping`, если они заданы.
`regulator_activity` при `plantregmap_file` проецирует рёбра TF→мишень из
PlantRegMap на гены организма через общие ортогруппы
(`prior_source=plantregmap_orthology`): учитываются только выбранные
категории доказательств (`plantregmap_evidence`, например `FunTFBS`,
`literature`, `ChIP-seq`), мишени ранжируются по поддержке и размеру
ортогруппы и ограничиваются `max_targets_per_tf`. Файл CAZy
`cazy_data.zip` содержит таблицу соответствий белковых accession → CAZy family
без последовательностей, поэтому для генов без accession классификация CAZy
остаётся rule-based.

## Статусы манифестов

Все Python- и R-шаги `advanced_steps` пишут в `<step>.manifest.json` поля
`status` и `status_detail` по единой схеме:

| Статус | Значение |
|---|---|
| `ok` | essential inputs присутствуют, результаты непустые; допускаются только `severity=info` предупреждения |
| `partial` | результаты непустые, но есть warning-уровневые предупреждения или часть моделей/методов не обработана |
| `empty` | входные данные обработаны, но результат содержит 0 строк/0 результатов |
| `unavailable` | essential inputs отсутствуют или непригодны (нет матрицы, prior, дизайна, DE-таблиц и т.п.) |
| `error` | шаг завершился исключением/ошибкой (пишется manifest со статусом `error` и кодом `exception`) |
| `skipped` | анализ/шаг неприменим или не включён (например, нет моделей) |

Приоритет статусов: `error` > `skipped` > `unavailable` > `empty` >
`partial` > `ok`. Предупреждения с `severity=info` (например,
`coexpression_prior_fallback`) не понижают `ok` до `partial`.

`reporting_checklist` читает `status`/`status_detail` каждого манифеста, а не
только факт его наличия, и отражает статус в колонках `status`/`value`/`note`:
`ok` → `ok`; `partial`/`empty`/`unavailable` → `warning`; `error` → `error`;
`skipped` → `skipped`; отсутствие манифеста у выключенного шага →
`not_configured`. Для exploratory-шагов в `note` также попадают
`evidence_level`/`method_class`/`method_label` из манифеста.

## Ограничения

- `de_uncertainty`: методы, столбцы и приоритет берутся из
  `workflow/scripts/de_method_registry.json`; для DESeq2 CI приближённый (MLE
  `lfcSE` при shrunken LFC); для limma используется остаточная df из
  `design_columns`. Для `edger_ql` CI **не вычисляется** (`ci_low_edger_ql`/
  `ci_high_edger_ql` = `NA`): в согласованном контракте `de_edger_ql.tsv`
  (`logFC`, `logCPM`, `F`, `pvalue`, `padj`) нет per-gene SE/df.total, поэтому
  интервал не придумывается; публикуются `F`, `pvalue`, `logCPM`, `padj`,
  `sig`. Консенсус считается детерминированно по доступным методам модели:
  для трёх методов сохранены `all3`/`majority2`/`any`/`none`, для четырёх —
  `all4`/`majority3`/`split2`/`any`/`none` (и обобщение на N доступных методов);
  `n_methods_available`, `methods_available` и `methods_by_model` в манифесте
  записывают, какие методы присутствовали/отсутствовали и почему. Отсутствие
  необъявленного опционального метода фиксируется info-предупреждением и не
  понижает статус `ok`; объявленный, но отсутствующий файл — warning.
- `enrichment_modules`: кластеризация по перекрытию leading edge, не
  семантическая онтологическая близость.
- `pathway_activity_de`: pathway scores — сводка тех же данных, не независимая
  валидация.
- `plant_annotation`: rule-based кандидаты (эвристические ключевые правила по
  описанию), помечены `evidence_level=exploratory` и
  `method_class=exploratory`; внешние mapping-таблицы подключаются через
  `tf_mapping`, `cazy_mapping`, `mapman_mapping`, PlantTFDB TF-семейства —
  через общую OrthoFinder-ортологию. Это кандидаты для проверки, а не
  валидированная аннотация ферментов/семейств.
- `regulator_activity`: **exploratory** эвристика, не валидированные ULM/AUCell.
  `ulm_score`/`ulm_pvalue`/`ulm_padj` и `aucell_score` сохранены для обратной
  совместимости, но помечены как heuristic proxies и продублированы колонками
  `heuristic_score`/`heuristic_pvalue`/`heuristic_padj`/`heuristic_aucell_proxy`;
  в таблице и манифесте выставлены `method_class=exploratory` и
  `evidence_level=exploratory`. Статистика — mean-z по DESeq2-статистикам,
  умноженный на `sqrt(n_targets)`, с p-value по нормальному приближению и BH
  FDR; корреляции между мишенями и пересечение target-наборов не учитываются,
  p-value антиконсервативны. AUCell-подобный score — mean rank quantile, не
  алгоритм AUCell. При отсутствии внешнего prior используется явный
  co-expression proxy (`prior_source=coexpression_prior`) — не доказанные
  прямые мишени. При `plantregmap_orthology` рёбра PlantRegMap переносятся
  по общим ортогруппам на все TF/гены организма в той же ортогруппе
  (coarse many-to-many, шум motif-предсказаний, ограничение
  `max_targets_per_tf`); provenance (`prior_source`, `prior_info`,
  `prior_provenance`) записывается в манифест. Это prior для ранжирования и
  интерпретации, а не доказательство прямой регуляции.
- `contrast_meta`: образцы переиспользуются между контрастами; `meta_score` —
  сводка согласованности, а не независимый мета-анализ. Дополнительно читает
  manifest-declared `de_comparison/de_consensus.tsv` по моделям и добавляет
  аддитивные колонки консенсуса (`consensus_status`, `consensus_direction`,
  `n_models_with_consensus`, `n_models_robust_consensus`,
  `n_models_consensus_up/down`, `n_models_direction_conflict`,
  `n_models_method_disagreement`, `max_methods_agreeing`,
  `mean_methods_agreeing`) и счётчики в `contrast_meta_summary.tsv`;
  поведение `meta_score`/`rank` по primary-методу сохранено. Отсутствующий/
  legacy-консенсус явно `not_available`; согласие методов на одних и тех же
  образцах измеряет чувствительность к оценщику, а не независимую валидацию
  (см. [consensus_de.md](consensus_de.md)).
- `robustness`: LOO-эффекты считаются по OLS на `log2(CPM+1)`, p-value
  приближённые; PCA surrogate — чувствительность, не RUVSeq/SVA. Opt-in пути
  (по умолчанию выключены) пишут статусы в `robustness_summary.tsv` и
  `sensitivity_paths` манифеста, не меняя основной модель:
  - `edger_ql_loo`: edgeR QL (`DGEList` -> TMM `normLibSizes` с записанным
    `calcNormFactors` fallback -> `estimateDisp(robust=TRUE)` ->
    `glmQLFit(robust=TRUE, legacy=FALSE)` -> `glmQLFTest` для того же
    дизайна/контраста) на raw counts из `design.rds` (`counts_nz`/`counts_mat`);
    LOO sign stability и max |logFC change| пересчитывают edgeR QL без каждого
    образца. При `n_samples > edger_ql_max_loo_samples` full fit сохраняется,
    LOO пропускается с явным info-предупреждением. При отсутствии edgeR, counts
    или при ошибке — явный `unavailable_package`/`skipped_no_counts`/`fit_error`
    warning, без подмены чисел и без CI (SE/df QL F-теста не определены).
  - `voom_sample_weights`: `edgeR::voomLmFit(sample.weights=TRUE)` (или явно
    записанный `limma::voomWithQualityWeights`, если edgeR API недоступен) на
    том же дизайне/контрасте; колонки `voom_weights_logFC`/`padj`/
    `significant`/`sign_agree`, диапазон sample weights и sign agreement в
    summary. Default `limma-voom` в `modern_de` не меняется.
  - `correlated_subject_sensitivity`: для paired/repeated моделей
    (`paired_info$paired_model`) — `limma::duplicateCorrelation` +
    `lmFit(block=subject, correlation=consensus)` на сокращённом дизайне без
    subject dummy-колонок; колонки `paired_correlated_logFC`/`padj`/
    `significant`/`sign_agree`, consensus correlation, n_subjects и
    sign agreement в summary. Guards: отсутствие subject-метаданных, <2
    субъектов (single-subject), < `paired_correlated_min_subjects`, дубли
    subject × condition, отсутствие within-subject контраста, вырожденный
    сокращённый дизайн, ошибка `duplicateCorrelation`/fit — явный guarded
    статус/warning. **Различие estimand:** fixed subject effects оценивают
    условный within-subject контраст для наблюдённых субъектов; correlated
    block — exchangeable population-level random subject effects; основной
    `modern_de` остаётся fixed-subject, молчаливой замены нет. Валидация и
    обоснование: `docs/validation/paired_random_effects_assessment.md`.
- `isoform_dtu`: exploratory limma transcript-level DE и transcript-usage
  (доля транскрипта внутри гена), не DTU-тест: DRIMSeq/DEXSeq/stageR
  не реализованы, нужны transcript-level quantification и формальная модель
  isoform ratios. При генерации счётчиков из BAM используется
  `GenomicAlignments::summarizeOverlaps(mode="Union", ignore.strand=TRUE,
  singleEnd=FALSE, inter.feature=FALSE)` — перекрывающиеся/антисмысловые
  транскрипты не разрешаются, fragment-length/paired-end модель не
  применяется. Sample-колонки transcript-таблицы ограничены declared sample
  IDs из `config.samples` и/или `modern_de` манифестов (`samples_used`);
  прочие колонки-метаданные игнорируются и перечисляются в
  `options.excluded_columns`. Строки с NA/non-finite счётчиками исключаются
  (`na_policy=exclude_rows`, запись `n_na_cells`/`n_rows_dropped_na`), а не
  заменяются нулём. В манифесте и выходных таблицах выставлены
  `method_class=exploratory`, `evidence_level=exploratory`.
- `external_validation`: ортология — контекст гомологии, не доказательство
  функции; replication-таблицы должны быть предоставлены пользователем.

## Запуск

Цель `advanced_all` собирает только явно включённые шаги; можно запускать и отдельные цели.

```bash
snakemake advanced_all --cores 4
# или отдельный шаг:
snakemake de_uncertainty_all --cores 1
snakemake pathway_activity_de_all --cores 1
snakemake robustness_all --cores 1
```
