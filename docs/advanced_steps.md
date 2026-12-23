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
| `de_uncertainty` | Приближённые 95% CI для log2FC (DESeq2 по `lfcSE`, limma по `logFC/t` и остаточной df), консенсус методов, чувствительность к сетке порогов `padj` × `|LFC|` | `de_uncertainty.tsv.gz`, `de_uncertainty_summary.tsv` |
| `enrichment_modules` | Кластеризация избыточных FGSEA/ORA-терминов по Jaccard перекрытию leading-edge генов; representative term, состав темы, направление | `enrichment_modules.tsv`, `enrichment_modules_terms.tsv` |
| `pathway_activity_de` | limma по GSVA/ssGSEA-матрицам с дизайном/контрастом модели | `pathway_activity_de.tsv.gz`, `pathway_activity_de_summary.tsv` |
| `plant_annotation` | Rule-based TF-семейства, CAZy-семейства, функциональные классы; PlantTFDB TF-семейства через общую OrthoFinder-ортологию; опционально внешние mapping-таблицы | `functional_annotations.tsv`, `functional_annotation_summary.tsv` |
| `regulator_activity` | ULM/AUCell-подобная активность TF по внешнему TF-target prior, PlantRegMap через общую OrthoFinder-ортологию (`plantregmap_orthology`) или явному co-expression proxy | `regulator_activity.tsv.gz`, `regulator_activity_summary.tsv`, `tf_targets_used.tsv.gz` |
| `contrast_meta` | Direction-aware сводка по группам контрастов (`contrast_groups` или авто по префиксу): n моделей, up/down, consistency, meta-score, rank | `contrast_meta_genes.tsv`, `contrast_meta_summary.tsv` |
| `robustness` | Leave-one-sample-out чувствительность (быстрые OLS-обновления) и PCA surrogate-чувствительность на `log2(CPM+1)` | `robustness_genes.tsv.gz`, `robustness_summary.tsv` |
| `isoform_dtu` | Exploratory limma transcript-level DE и transcript-usage из декларированной матрицы транскриптов; при отсутствии матрицы — явный `unavailable` | `isoform_dtu.tsv.gz`, `isoform_dtu_summary.tsv` или `isoform_dtu_status.tsv` |
| `external_validation` | Ортологи из общей семейной БД (medicago/arabidopsis/linum/amaranthus) и опциональные внешние replication-таблицы | `external_validation_orthologs.tsv.gz`, `external_validation_replication.tsv`, `external_validation_summary.tsv` |
| `reporting_checklist` | Автоаудит отчётности: образцы, модели, методы DE, shrinkage, FDR, наличие манифестов, provenance, ручные пункты | `reporting_checklist.tsv` |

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

isoform_dtu:
  transcript_counts: null   # путь к TSV/GZ: transcript_id, gene_id, sample columns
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

## Ограничения

- `de_uncertainty`: для DESeq2 CI приближённый (MLE `lfcSE` при shrunken LFC);
  для limma используется остаточная df из `design_columns`.
- `enrichment_modules`: кластеризация по перекрытию leading edge, не
  семантическая онтологическая близость.
- `pathway_activity_de`: pathway scores — сводка тех же данных, не независимая
  валидация.
- `plant_annotation`: rule-based кандидаты; внешние mapping-таблицы
  подключаются через `tf_mapping`, `cazy_mapping`, `mapman_mapping`.
- `regulator_activity`: при отсутствии внешнего TF-target prior используется
  явный co-expression proxy (`prior_source=coexpression_prior`), это не
  доказанные прямые мишени TF. При `plantregmap_orthology` рёбра переносятся
  по ортогруппам (возможны many-to-many отношения, шум motif-предсказаний и
  ограничение `max_targets_per_tf`); это prior для интерпретации, а не
  доказательство прямой регуляции в организме.
- `contrast_meta`: образцы переиспользуются между контрастами; `meta_score` —
  сводка согласованности, а не независимый мета-анализ.
- `robustness`: LOO-эффекты считаются по OLS на `log2(CPM+1)`, p-value
  приближённые; PCA surrogate — чувствительность, не RUVSeq/SVA.
- `isoform_dtu`: exploratory limma-режим; для полноценного DTU нужны
  DRIMSeq/DEXSeq/stageR и transcript-level quantification.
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
