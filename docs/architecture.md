# Архитектура RTrans и план миграции

Документ фиксирует результаты аудита исходного пайплайна (коммит `e7371e6`,
ветка `snakemake` форка `Kiry921/RTrans`) и целевую архитектуру на Snakemake.

## 1. Что было в оригинале

```
RTrans.R                         CLI-обёртка (380 строк, argparser)
RTrans.parameters.xlsx           Excel-книга параметров (14 листов)
RTrans_main_scripts/
  RTrans.methods 1.55.R          монолит: 16 700 строк, 156 функций, S4-классы
  kegg.clusterProfiler.R         отдельный KEGG-хелпер
  Run.CL.multithread.py          самописный параллельный раннер по моделям
  *.py (9 шт.)                   сборка Excel-отчётов через xlsxwriter
  pathview_mod/                  локальный форк pathview (CPM-aware раскраска KEGG)
  KEGG.cache/                    1300+ заранее скачанных PNG/XML KEGG (удалён в ветке)
  Organisms.info.xlsx, hsa/mmu/ptr.Ensembl.Genes.Info.txt,
  Gene Ontology terms names and descriptions.tsv,
  wikipathways-20190910-gmt-*.gmt
counts_data/                     84 примера count-файлов (DTB-*, человек)
```

### Поток выполнения (оригинал)

1. `RTrans.R`: `source(RTrans.methods)` → `Prepare()` → `RTrans..pipeline()`.
2. `Prepare()`:
   - `Read.Parameters(xlsx)`: `Get.Default.Parameters()` (246 параметров) +
     `Process.Parameters.table()` (листы «Basic parameters» и «Advanced parameters»),
     плюс листы «Sample setup», «Heatmaps annotation», «WGCNA groups»,
     «Individual parameters», «Analyses groups».
   - `Read.Organisms.Info(Organisms.info.xlsx)`; маппинг генов через `biomaRt`
     (или `disable.biomaRt`), GO-аннотации из `GO.db`/OrgDb, кастомные наборы из
     листов «inDetails», «GO terms (DE profiles)», «Reactome (DE profiles)»,
     «KEGG (DE profiles)»/«KEGG (visualization)», «Omit KEGG pathways».
   - Фильтрация по CPM/raw counts, `edgeR::calcNormFactors` (TMM и др.),
     опциональное объединение образцов, bias-факторы (длина транскриптов,
     уровень экспрессии), MDS-координаты как предикторы.
   - Сохраняет `Startup.Data.rds` (S4 `RTransStartupData`) и `CPMs.tsv`/`CPMs.rds`
     в `results.dir`.
3. Для каждой модели из `Models.to.Test` (лист Sample setup / Analyses groups):
   - `Analyze.GLM()` — DE-анализ (edgeR: exact/QLF/LRT/paired; DESeq2; корреляции;
     непараметрические тесты; randomization test, deltaFreq и пр.).
     Рабочая папка: `<results.dir>/~ <Analysis.name>, results/`.
     Артефакты: `DE.results.rds`, `analysis data.rds`, `<name>_<pkg>_combined.txt`,
     Excel-отчёты, графики.
   - `Create.Heatmaps()`, `inDetails()`, `KEGG.Pathways.Visualization()`.
   - Обогащение (`classic` и `trends`) по базам: GO (clusterProfiler), KEGG,
     Reactome, Disease Ontology, WikiPathways, DisGeNET, NCG; отдельно `topGO`.
   - Expression profiles: KEGG/Reactome/GO/topGO-centric таблицы и графики.
4. `Summarize.results.by.Analyses.groups()` — сводные отчёты по группам анализов.
5. WGCNA (`Perform.WGCNA`) — при наличии листа «WGCNA groups».

### Проблемы оригинала

- R ≥ 3.6 / Bioconductor ~3.10 (2020); пакеты ставятся в рантайме
  (`install.packages`, `BiocManager::install`), часть строк завязана на RStudio API.
- Linux-only вызовы (`awk /proc/meminfo`, `export ALLOW_WGCNA_THREADS`), `system()`
  для Python-скриптов, ручной параллелизм через `Run.CL.multithread.py`.
- Устаревшие/недоступные источники: `reactome.db` (пересобран в Bioc 3.22,
  но занимает ~1.4 ГБ), `biomaRt` без зеркал, статичные WikiPathways GMT 2019,
  старые таблицы Ensembl, локальный форк `pathview_mod` под старый KEGG API,
  DisGeNET/NCG без обновляемого источника.
- Глобальное состояние (`<<-`, `setwd`, `Startup.Data` в globalenv), файловая
  «память» шагов (`Completed.steps.list`), отсутствие явного DAG и целей.

## 2. Целевая архитектура

```
Snakefile                         точка входа; configfile + include правил
config/
  config.yaml                     основная конфигурация (создаётся конвертером)
  params.tsv                      плоский дамп Basic+Advanced parameters
  samples.tsv, annotations.tsv    листы Sample setup / Heatmaps annotation
  analyses_groups.tsv             лист Analyses groups (long format)
  wgcna_groups.tsv                лист WGCNA groups (если есть)
workflow/
  rules/*.smk                     правила по шагам
  scripts/common.R                общие R-хелперы (CLI, legacy loader, манифесты)
  scripts/step_*.R                CLI-обёртки шагов
  envs/rtrans.yaml                закреплённое conda-окружение (R 4.5/Bioc 3.22)
  schemas/config.schema.yaml      JSON-схема config.yaml
bin/rtrans-params-to-yaml.py      Excel → config/ (однократная миграция)
legacy/                           исходный код (справочник для сверки)
examples/RTrans.parameters.xlsx   пример книги параметров
counts_data/                      пример данных
docs/                             эта документация
```

### Принципы

- **Гибридная инкрементальная миграция.** На первом этапе шаги оборачивают
  существующие функции legacy (`step_prepare.R`, `step_de.R`, `step_legacy.R`)
  с явными входами/выходами и манифестами. Затем каждый шаг переписывается на
  современный стек (edgeR/DESeq2/limma, clusterProfiler 4.x + enrichplot, fgsea,
  GSVA, msigdbr, WGCNA, Quarto) с сохранением сверяемых результатов.
- **Канонические выходы.** `results/Startup.Data.rds`, `results/CPMs.tsv`,
  `results/models/<slug>/<step_key>/…` (`de_results.tsv`, манифесты).
  Устаревшие каталоги `results/~ <Model>, results/` остаются рабочим форматом
  legacy-шагов до их замены.
- **Пошаговый запуск.** Отдельные target-правила (`prepare`, `de_all`,
  `enrichment_all`, …), запуск одной цели по пути к манифесту, `--forcerun`,
  `--rerun-triggers params`, `--until`, `--keep-going`.
- **Окружение.** Зависимости фиксируются в `workflow/envs/rtrans.yaml`;
  рантайм-установка пакетов удаляется по мере миграции (в legacy-коде уже убраны
  `install.packages` для `readxl`/`rstudioapi`/`magrittr`).

## 3. Правила и цели (Snakemake)

| Шаг | Правило | Выход (канонический) | Legacy-функция |
|---|---|---|---|
| Подготовка | `prepare` | `results/Startup.Data.rds`, `CPMs.tsv`, `prepare.manifest.json` | `Prepare()` |
| DE на модель | `de` | `results/models/<slug>/de/de_results.{tsv,rds}`, `de.manifest.json` | `Analyze.GLM()` |
| Тепловые карты | `heatmaps` | `results/models/<slug>/heatmaps/heatmaps.manifest.json` | `Create.Heatmaps()` |
| inDetails | `indetails` | `results/models/<slug>/indetails/indetails.manifest.json` | `inDetails()` |
| Обогащение | `enrichment` | `results/models/<slug>/enrichment_<db>_<kind>/…manifest.json` | `<DB>.<kind>.Enrichment()` |
| KEGG-визуализация | `kegg_viz` | `results/models/<slug>/kegg_viz/kegg_viz.manifest.json` | `KEGG.Pathways.Visualization()` |
| Expression profiles | `profile` | `results/models/<slug>/profile_<db>/…manifest.json` | `*Expression.Profiles.*()` |
| Сводные отчёты | `summaries` | `results/summaries.manifest.json` | `Summarize.results.by.Analyses.groups()` |
| WGCNA | `wgcna` (позже) | — | `Perform.WGCNA()` |

Целевые правила: `all`, `prepare`, `de_all`, `heatmaps_all`, `indetails_all`,
`enrichment_all`, `kegg_viz_all`, `profiles_all`.

## 4. Новые возможности (независимо от legacy-кода)

### 4.1 `modern_de` (правило `modern_de`, цель `modern_de_all`)

Скрипт `workflow/scripts/step_modern_de.R` читает `results/CPMs.tsv`, таблицу
образцов и исходные counts; строит дизайн по модели (`~` / `+` поддерживаются,
непрерывные предикторы масштабируются на диапазон, как в legacy). Выходы в
`results/models/<slug>/modern/`:

- `de_deseq2_apeglm.tsv` — DESeq2 (Wald) + `apeglm` shrinkage;
- `de_limma_voom.tsv` — limma-voom (robust eBayes);
- `de_limma_trend.tsv` — limma-trend по log2-CPM;
- `fgsea_<collection>.tsv` — fgsea по MSigDB (по умолчанию `H` — Hallmark,
  2026.1), ранжирование по t-статистике limma-voom (или DESeq2 stat);
- `ssgsea_<collection>.tsv`, `gsva_<collection>.tsv` — оценки GSVA 2.x
  (`ssgseaParam`, `gsvaParam`) по MSigDB;
- `plots/volcano_<method>.{png,pdf}`, `plots/ma_<method>.{png,pdf}`;
- `modern_de.manifest.json`.

Включение/набор анализов — в `config.yaml`:

```yaml
modern_de:
  features: [deseq2, limma_voom, limma_trend, fgsea, ssgsea, gsva, plots]
  gene_sets: [H]
```

### 4.2 WGCNA (правило `wgcna`, цель `wgcna_all`)

Скрипт `workflow/scripts/step_wgcna.R` — современная реализация WGCNA:
выбор soft-threshold power, `blockwiseModules`, модули, eigengenes,
корреляции модуль–признак, hub-гены, графики. Выходы в `results/wgcna/`:
`soft_threshold.tsv`, `module_assignments.tsv`, `module_eigengenes.tsv`,
`module_trait_correlations.tsv`, `hub_genes.tsv`, `*.png/pdf`,
`wgcna.manifest.json`. Включается флагом `steps.wgcna: true` при наличии
таблицы `wgcna_groups` (лист «WGCNA groups»: первый столбец — имена образцов,
остальные — числовые признаки или бинарные 0/1). Параметры — секция `wgcna:`
в config (`max_genes`, `min_module_size`, `merge_cut_height`, `hub_genes`).

### 4.3 Отчёты Quarto (правила `report`, `summary_report`, цель `reports_all`)

- `reports/model_report.qmd` → `results/models/<slug>/report/model_report.html`:
  сводка DE (DESeq2/limma/legacy), volcano/MA, fgsea (таблица + барплот),
  GSVA/ssGSEA, legacy-обогащение и графики.
- `reports/summary_report.qmd` → `results/reports/summary_report.html`:
  таблица по моделям и методам, UpSet-диаграмма пересечения значимых генов
  (`ggupset`), теплокарта NES fgsea (Hallmark) по моделям.

### 4.4 Особенности окружения

- `biomaRt` не используется: аннотация генов строится офлайн из Ensembl GTF
  (ftp.ensembl.org, current release) + OrgDb + локальные RefSeq-описания и
  кэшируется в `resources/annotation_cache/maRt.<species>.tsv`
  (`workflow/scripts/annotation.R`).
- Устаревший `kegg.clusterProfiler.R` отключён; используются современные
  `clusterProfiler`/`KEGGREST` (шим `prepare_KEGG` в `common.R`).
- Убран рантайм-`install.packages` (`Load.RTrans.packages__internal` заменён).
- Форк `pathview_mod` несовместим с современным стеком — пока используется
  штатный `pathview` (`Pathway.Visualization___CPM.aware = FALSE`).
- Conda-пакет `quarto` требует пост-фикса раскладки утилит:
  `bash bin/postinstall-quarto-fix.sh /local/klimovKA/envs/rtrans`
  (симлинки `deno`, `pandoc`, `esbuild`, `dart-sass/sass` в
  `$PREFIX/bin/tools/x86_64/`); правила отчётов дополнительно выставляют
  `QUARTO_SHARE_PATH`.

## 5. Журнал миграции / статус

- [x] Этап 0. Форк `Kiry921/RTrans`, ветка `snakemake`, legacy перенесён в `legacy/`,
      удалены `.Rhistory` и `KEGG.cache`.
- [x] Этап 1. Аудит кода, конвертер Excel → YAML, окружение `rtrans`
      (R 4.5.3, Bioconductor 3.22, Snakemake 9.27.2) в
      `/local/klimovKA/envs/rtrans`, клон на сервере `/local/klimovKA/RTrans`.
- [x] Этап 2. `prepare`, `de` (все 4 модели), `heatmaps`, `modern_de` (все 4 модели),
      `reports_all` (4 отчёта + сводный), WGCNA (тестовый прогон на 2000 генах,
      3 признака) — успешно на примере `counts_data`.
- [x] Этап 3 (частично). Проверены на модели `M1c vs M1b`:
      classic-обогащения GO (BP/CC/MF), KEGG, Reactome, WikiPathways,
      Disease Ontology, DisGeNET, NCG, topGO; GO trends (276 файлов, после
      патча `pairwise_termsim`/tryCatch для emapplot/ridgeplot); expression
      profiles KEGG/Reactome/topGO; `kegg_viz` (332 файла, штатный pathview);
      `summaries` (88 файлов). Исправлены несовместимости:
      `read.gmt` (`term`→`ont`) для WikiPathways, опечатка с именем столбца
      в `inDetails`, отключён устаревший `kegg.clusterProfiler.R`.
      `inDetails`: исправлена опечатка (`CPMs.spacer.insertion.colname`),
      полный прогон очень долгий (много heatmap-проходов) — проверяется.
      Не проверены: trends по KEGG/Reactome/DO/DisGeNET/NCG, WGCNA через
      правило Snakemake, `profile_go`/`profile_topgo_enriched`.
- [x] Этап 4 (частично). Реализованы `modern_de` (DESeq2+apeglm, limma-voom/trend,
      fgsea + msigdbr 2026.1, GSVA/ssGSEA, volcano/MA), WGCNA-модуль и
      Quarto-отчёты с UpSet и fgsea-теплокартой. Осталось: современные
      ORA-визуализации enrichplot как отдельный слой, обновление/замена
      источников DisGeNET/NCG и WikiPathways GMT-2019 на автоматическую загрузку
      актуальных, эталонная сверка со старым окружением.
