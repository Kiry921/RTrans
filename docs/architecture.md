# Архитектура RTrans и план миграции

> **Статус документа:** подробный русскоязычный журнал аудита, миграции и
> реализации issues #5–#43 (исторические evidence/тестовые дневники).
> Англоязычный обзор архитектуры и контрактов:
> [developer_architecture.md](developer_architecture.md).
> Пользовательские документы: [README](../README.md),
> [user_guide.md](user_guide.md), [configuration_reference.md](configuration_reference.md),
> [methods_and_limitations.md](methods_and_limitations.md);
> русскоязычное руководство: [ru/user_guide.md](ru/user_guide.md).
> Справочник конфигурации генерируется из JSON-схемы (`python bin/gen_config_reference.py`).
>
> Feasibility-заметки issues #25/#26 — только scoping-материалы, **не шаги
> пайплайна**; индекс: [feasibility/README.md](feasibility/README.md).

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
  точные linux-64 сборки — в explicit lockfile
  `workflow/envs/rtrans.lock.linux-64.txt` (SHA-256 и путь записываются в
  `run_manifest.json` → `environment.pinned_lock`, архив
  `runs/<run_id>/environment.pinned.lock.txt`; CI сверяет спецификацию с
  lockfile в `lockfile-check` и прогоняет офлайн e2e из lockfile в
  `lockfile-e2e`);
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
| QC эксперимента | `qc` | `results/qc/{library_sizes,pca_coordinates,pca_variance,mds_coordinates,sample_correlations,sample_correlation_summary,sample_clustering,metadata_gaps,sample_metadata_gaps,pairing_summary,pairing_groups,paired_design,paired_subjects,paired_confounding,confounding_associations,design_rank,warning_summary,qc_thresholds}.tsv`, `results/qc/plots/*.png`, `results/qc/qc_report.html`, `results/qc/qc.manifest.json` | — (новый modern-шаг) |
| WGCNA | `wgcna` (позже) | — | `Perform.WGCNA()` |

Целевые правила: `all`, `prepare`, `de_all`, `heatmaps_all`, `indetails_all`,
`enrichment_all`, `kegg_viz_all`, `profiles_all`.

## 4. Новые возможности (независимо от legacy-кода)

### 4.1 `modern_de` (правила `modern_de_*`, цели `modern_de*_all`; стадии issue #9)

Скрипт `workflow/scripts/step_modern_de.R` (совместимый монолитный CLI-вход)
и набор стадий `modern_de_design` → `modern_de_de` →
`modern_de_genesets` / `modern_de_plots` → `modern_de` (подробности —
раздел 18) читают `results/CPMs.tsv`, таблицу образцов и исходные counts;
строят дизайн по модели (`~` / `+` поддерживаются,
непрерывные предикторы масштабируются на диапазон, как в legacy). Выходы в
`results/models/<slug>/modern/`:

- `de_deseq2_apeglm.tsv` — DESeq2 (Wald) + `apeglm` shrinkage (когда эффект
  отображается на именованный коэффициент); при явном контрасте без
  эквивалентного коэффициента фактическая MLE-оценка без shrinkage пишется в
  `de_deseq2_mle.tsv`, а запрошенный/фактический метод и причина fallback —
  в `modern_de.manifest.json` (`deseq2_shrinkage`, `deseq2_output_file`);
- `de_limma_voom.tsv` — limma-voom (robust eBayes);
- `de_limma_trend.tsv` — limma-trend по log2-CPM;
- `fgsea_<collection>.tsv` — fgsea по MSigDB (по умолчанию `H` — Hallmark,
  2026.1), ранжирование по t-статистике limma-voom (или DESeq2 stat);
- `ssgsea_<collection>.tsv`, `gsva_<collection>.tsv` — оценки GSVA 2.x
  (`ssgseaParam`, `gsvaParam`) по MSigDB;
- `de_correlation.tsv` — opt-in correlation main test (`corr_r`, `p_value`,
  `padj`, `n`, `method`; issue #88), только при `modern_de.correlation` /
  `models[].correlation`; `r` никогда не маркируется как log2FC. Downstream
  (`de_comparison`, `gene_lookup`, `overview`, `cross_model`, `enrichplot`)
  показывает correlation-поля или явный not-applicable статус; детали —
  [correlation_test_mode.md](correlation_test_mode.md);
- `plots/volcano_<method>.{png,pdf}`, `plots/ma_<method>.{png,pdf}`;
- `modern_de.manifest.json` (correlation-режим добавляет `analysis_mode`,
  `correlation_output_file` и блок `correlation` с параметрами/provenance).

Включение/набор анализов — в `config.yaml`:

```yaml
modern_de:
  features: [deseq2, limma_voom, limma_trend, fgsea, ssgsea, gsva, plots]
  gene_sets: [H]
  # correlation:            # opt-in correlation main test (issue #88)
  #   enabled: true
  #   method: spearman      # spearman | pearson | log_pearson
  #   predictor: time_hours # validated numeric predictor
  #   missing_policy: listwise
  #   min_n: 3
  #   padj_method: BH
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

### 4.3a `enrichplot_viz` — современный слой визуализации обогащения

Правило `enrichplot_viz` (скрипт `workflow/scripts/step_enrichplot_viz.R`, цель
`enrichplot_all`, флаг `steps.enrichplot_viz`) работает независимо от legacy.
Входы читаются **исключительно** из активного
`results/models/<slug>/modern/modern_de.manifest.json` (хелпер
`workflow/scripts/enrichplot_inputs.R`); сканирование каталога `modern/` по
маскам `de_*.tsv`/`fgsea_*.tsv` не выполняется:

- манифест обязателен и проверяется на соответствие текущим `model`, `slug` и
  организму, а также на `step = modern_de` и наличие поля `method`; отсутствие
  манифеста (например, `steps.modern_de: false`) или несовпадение — ошибка без
  подхвата старых файлов;
- поддерживаемые методы DE выбираются только среди файлов, перечисленных в
  `files` манифеста: `deseq2_apeglm` (`de_deseq2_apeglm.tsv`,
  `log2FoldChange/stat`), `limma_voom` (`de_limma_voom.tsv`, `logFC/t`),
  `limma_trend` (`de_limma_trend.tsv`, `logFC/t`). Порядок приоритета
  `deseq2_apeglm > limma_voom > limma_trend` (или явный `--de-method`);
  выбранный метод, кандидаты и правило выбора пишутся в
  `enrichplot.manifest.json` (`de_method_key`, `de_candidates`,
  `de_selection_rule`, `de_lfc_column`, `de_stat_column`);
- отсутствие объявленного файла DE или несовпадение его размера с
  `file_sizes` — ошибка; если манифест не объявляет ни одной поддерживаемой
  DE-таблицы, ошибка объясняет несовместимую конфигурацию
  (`modern_de.features`);
- `method = two_sample_log2fc_only` (descriptive comparison) даёт явный
  `skipped (descriptive comparison (two-sample log2FC only; no inferential
  p-values); ORA and GSEA are not applicable)` с записью причины в
  `enrichplot.manifest.json`; ORA/GSEA не запускаются;
- fgsea-таблицы для GSEA-графиков берутся только из `files` активного
  манифеста (`fgsea_*.tsv`); ранжирование для running-ES строится по
  выбранной активной DE-таблице (колонка `stat` или `t`), а не по повторному
  чтению файлов из каталога. Отсутствующие/изменённые объявленные fgsea-файлы
  фиксируются в манифесте (`fgsea_missing`, `fgsea_changed`) и не заменяются
  посторонними файлами;
- правило `enrichplot_viz` всегда зависит от `modern_de.manifest.json` и не
  включается в цели/reports/`check_results --config`, если `steps.modern_de`
  отключён (несовместимая конфигурация explainable skip на уровне DAG).

Для малых контрастов строгий список (FDR<0.05 и |log2FC|≥1, по умолчанию <150
генов) расширяется топ-300 генами по `padj`, чтобы ORA-панели оставались
информативными; фактические числа записываются в `ora_summary.tsv` и манифест.
Для DESeq2 учитывается фактический файл из манифеста: `de_deseq2_apeglm.tsv`
при успешном apeglm или `de_deseq2_mle.tsv` при явном MLE-fallback
(`deseq2_output_file` / `deseq2_shrinkage`, method key `deseq2_mle` и честная
метка вместо apeglm).

Анализы выполняются на актуальных данных:
- GO BP — `clusterProfiler::enrichGO` + `org.*.eg.db`;
- KEGG — `enrichKEGG` (KEGG REST в реальном времени);
- Reactome — `ReactomePA::enrichPathway` + `reactome.db` 1.95 (Bioc 3.22);
- DisGeNET / NCG / Disease Ontology — поддерживаемые функции современного DOSE
  4.4 `enrichDGN`, `enrichNCG`, `enrichDO` (замена удалённых `enrichDisGeNET` и
  устаревших обёрток);
- MSigDB Hallmark — `msigdbr` 26.1.1 + `enricher`.

Выходы в `results/models/<slug>/enrichplot/`: `ora_<db>.tsv` (go_bp, kegg,
reactome, dgn, ncg, do, hallmark), `ora_summary.tsv`, `plots/<db>_dotplot`,
`<db>_cnetplot`, `<db>_emapplot`, `<db>_heatplot` (PNG+PDF), а также
`plots/gsea_<pathway>.{png,pdf}` — собственные running-ES графики по топ-3
наборам fgsea (штатный `enrichplot::gseaplot2` несовместим с результатом
`fgsea` 1.36 в виде `data.table`). Модельные Quarto-отчёты включают эти
панели и `ora_summary.tsv`.

### 4.3b Актуальные источники вместо локальных данных 2019

- **WikiPathways:** правило `wikipathways_gmt` (`workflow/rules/resources.smk`,
  скрипт `workflow/scripts/fetch_wikipathways.py`) автоматически находит и
  скачивает текущий GMT (`wikipathways-YYYYMMDD-gmt-<Species>.gmt`,
  `https://data.wikipathways.org/current/gmt/`) в
  `resources/wikipathways/wikipathways-current.gmt` + `.meta.json` (URL, дата
  релиза, число путей, md5). Правило `enrichment` для `db=wikipathways`
  зависит от этого файла и передаёт его в legacy-шаг через
  `--wikipathways-gmt`, полностью заменяя GMT от 2019-09-10. Пример:
  релиз 20261211, 991 путь.
- **KEGG/Reactome/GO/DisGeNET/NCG/DO** уже используют актуальные источники:
  KEGG REST через `clusterProfiler` (`prepare_KEGG`/`enrichKEGG`), ReactomePA +
  `reactome.db` 1.95, `GO.db`/`org.*.eg.db` 3.22, DOSE 4.4. Локальные таблицы
  2019 года в `legacy/` (KEGG-имена, RefSeq-описания) остаются только как
  справочные подписи и не участвуют в расчёте геновых наборов.
- **MSigDB:** `msigdbr` 26.1.1 (MSigDB 2026.1), коллекция `H` по умолчанию.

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
- [x] Этап 3. Проверены на модели `M1c vs M1b` все legacy-шаги:
      classic-обогащения GO (BP/CC/MF), KEGG, Reactome, WikiPathways (свежий
      GMT 20261211, 991 путь), Disease Ontology, DisGeNET, NCG, topGO;
      trends: GO (276 файлов), KEGG (65), Reactome (146), DO (88),
      DisGeNET (143), NCG (11); expression profiles KEGG/Reactome/topGO/
      go/topgo_enriched; `inDetails` (314 файлов, ~5.5 мин); `heatmaps` (30);
      `kegg_viz` (332 файла, штатный pathview); `summaries` (88 файлов).
      Исправлены несовместимости: `read.gmt` (`term`→`ont`) для WikiPathways,
      `pairwise_termsim`/tryCatch/print для emapplot/ridgeplot, опечатка с
      именем столбца в `inDetails`, отключён устаревший
      `kegg.clusterProfiler.R`, аргумент `--wikipathways-gmt` в `enrichment`.
- [x] Этап 4. Реализованы и проверены:
      `modern_de_all` (DESeq2+apeglm, limma-voom/trend, fgsea + msigdbr
      2026.1, GSVA/ssGSEA, volcano/MA) для всех 4 моделей;
      `enrichplot_viz` (ORA на актуальных GO/KEGG/Reactome/DOSE(DGN,NCG,DO)/
      MSigDB Hallmark + dotplot/cnetplot/emapplot/heatplot и running-ES
      GSEA-графики; панели встроены в Quarto-отчёты);
      автоматическая загрузка текущего WikiPathways GMT (`wikipathways_gmt`);
      WGCNA-модуль (проверен и скриптом, и правилом Snakemake `wgcna_all` на
      тестовой таблице признаков: 13 модулей, 13 файлов);
      Quarto-отчёты `reports_all` (4 модельных + сводный с UpSet и fgsea).
- [x] Полный прогон `all` для всех 4 моделей примера завершён (81 задача,
      ~20 мин на 10 ядрах). Единственный сбой — транзиентный таймаут KEGG REST
      в `enrichment_kegg_classic` для `bone_vs_ln` — успешно перезапущен
      (48 с); для сетевых правил добавлены `retries` (enrichment — 2,
      kegg_viz — 2, profile — 2, indetails/topgo/enrichplot/prepare — 1).
      Итог: по 23–25 манифестов на модель (14 манифестов обогащения у каждой),
      `enrichplot` — 44/44/52/26 графиков (PNG+PDF) для `m1c_vs_m1b`,
      `days_to_last_follow_up`, `days_to_recurrence`, `bone_vs_ln`
      соответственно; ORA-термы (go_bp/kegg/reactome/dgn/ncg/do/hallmark):
      11/7/3/92/0/1/0, 115/11/162/0/1/0/3, 34/4/9/43/0/17/2, 0/2/34/0/0/1/0.
      Quarto-отчёты пересобраны с явным base64-встраиванием enrichplot-панелей
      (14/14/15/9 изображений в модельных отчётах).
- [ ] Этап 5 (после новых тестовых данных): полный прогон `all` на новых данных,
      эталонная сверка со старой версией R/Bioc (солвер старого окружения не
      собрался; проверки — функциональные на современном стеке).
- [x] Issue #14 (P1): QC эксперимента и диагностика дизайна (`qc`, `qc_all`,
      `steps.qc` по умолчанию true, `results/qc/*`, `qc_report.html`),
      `tests/test_qc.R` + Python-тесты; R-прогон на сервере/CI (локально R
      недоступен).

## 6. Трек A (визуал/отчёты/раскладка) и Трек B (организмы)

### 6.1. Визуальные исправления
- Новый `workflow/scripts/plot_utils.R`: `wrap_labels`/`truncate_labels`
  (перенос длинных `Description` в 2–3 строки с `...`), `plot_size()` —
  динамические размеры холста от числа терминов, `wrap_enrich_descriptions()`
  для S4-объектов `enrichResult`/`gseaResult`/`compareClusterResult`,
  `polish_enrich_plot()`, `save_plot_pair()` (PNG+PDF).
- `step_enrichplot_viz.R`: dotplot top-20 с переносом, cnetplot top-4
  (`node_label_size=2.5`), emapplot top-12 (метки уменьшены; `pairwise_termsim`
  пересчитывается после переноса `Description`, иначе ошибка индексации),
  heatplot top-12, running-ES GSEA-графики с переносом заголовка; пустые
  коллекции (`No gene sets have size...`) дают статус `ok (0 terms; ...)`, а не
  `failed`.
- `common.R`: `install_legacy_plot_wrappers()` перехватывает legacy-вызовы
  `barplot/dotplot/cnetplot/emapplot/heatplot/ridgeplot` (обёртка описаний,
  ограничение `showCategory`, уменьшение шрифтов/подписей) и `png.mod`
  (увеличенные холсты для `[barplot]/[dotplot]/[cneplot]/[heatplot]/
  [ridgeplot]/[enrichMap]/[MS dotplot]`).

### 6.2. Quarto-отчёты
- `reports/model_report.qmd`: таблицы выводятся как HTML (`knitr::kable
  format="html"`) в контейнере с `overflow-x:auto`; p-value/padj — научная
  нотация `formatC(..., "e", digits=2)`; вместо широкой GSVA/ssGSEA-таблицы —
  сводка топ-15 наборов по range + z-score heatmap (ggplot2) + ссылка на
  полный TSV; legacy-секция читает канонические манифесты; enrichplot-панели
  показываются динамически по доступным PNG (dotplot + `<details>` с
  дополнительными), base64-встроены; списки файлов свёрнуты в `<details>`.
- `reports/summary_report.qmd`: HTML-таблицы, `formatC` для padj, обёрнутые
  подписи строк pheatmap, корректные размеры UpSet, organism-aware список
  шагов и реальных файлов; список моделей передаётся из Snakemake (base64
  JSON), чтобы отчёты работали и с `--configfile`.

### 6.3. Раскладка результатов (legacy)
- `read_startup()` перенаправляет `Pars$results.dir` в скрытый
  `results/.legacy/`; туда же перенесены старые каталоги `~ <Model>, results`.
- `step_legacy.R`: per-model directory-lock (с проверкой PID владельца —
  зависшие блокировки после kill снимаются), после шага все новые/изменённые
  файлы и подпапки хардлинкуются/копируются в
  `results/models/<slug>/<step_key>/`; манифест содержит относительные пути,
  `n_files`, `status`, `legacy_dir_rel`.
- `step_summaries.R`: результаты раскладываются в `results/summaries/`
  (`summaries.manifest.json`), правило `summaries` зависит от всех включённых
  legacy-шагов (нет гонки с их записью в scratch).
- `bin/check_results.py` проверяет наличие реальных файлов (не только
  `*.manifest.json`) и существование всех записей манифеста.

### 6.4. Профили организмов и аннотации
- `workflow/organisms.yaml`: профили animal (`human`, `mouse`, `rat`, `fly`,
  `chimp`, `zebrafish`, `worm`, `legacy: true`) и plant/fungi/yeast
  (`arabidopsis`, `medicago`, `linum`, `amaranthus`, `aspergillus`,
  `neurospora`, `candida`, `yeast`, `legacy: false`); `organism` в
  конфиге — строка или mapping `{profile: ..., ...overrides}` с глубоким
  слиянием. Резолвер есть в `common.smk` (Python) и `common.R`; Snakemake
  передаёт разрешённый профиль в R как base64-JSON (`--organism-profile-b64`).
- `step_annotation.R` + `annotation_resources.R` строят
  `resources/annotation_cache/<code>/`:
  `annotation.tsv` (`gene_id, symbol, description, biotype, entrez`) и
  `sets/<collection>.tsv.gz` (`term_id, term_name, namespace, gene_id`).
  Скачивание — системным `curl -4` с retry/таймаутами, лимитом 20 ГБ и
  probe-проверкой скорости для больших файлов (Plant Reactome); кэш `_raw/`.
- Источники: Ensembl/Plants/Fungi GTF (плюс custom/lenient GTF и архивы),
  OrgDb (`org.At.tair.db`, `org.Sc.sgd.db` установлены через
  `bioconductor.posit.co`; env yaml обновлён), EBI QuickGO
  `downloadSearch?taxonId=...&format=gaf` (быстрый GAF по taxid),
  Zenodo 4872894 (Linum YY5: GTF, GO, KO→pathway), AmaranthGDB v3
  (GTF + readable CSV GO + eggNOG KEGG + Mercator4 MapMan), PLAZA 5.0
  MapMan, Plant Reactome `Ensembl2PlantReactome.txt`, KEGG REST
  (`link/pathway/<code>`, `list/pathway/<code>`), WikiPathways GMT
  (расширенная карта видов; пустой GMT + `not_available` для видов без файла).
- `modern_de`: для legacy-организмов читает `CPMs.tsv`/`Startup.Data.rds`;
  для остальных считает CPM по raw counts (`edgeR::filterByExpr`, пишет
  `modern/cpm_matrix.tsv`); fgsea/GSVA/ssGSEA берут коллекции из кэша
  (MSigDB только при `msigdb: true`); размер наборов: 15–500 для GO/MSigDB,
  5–500 для pathway-коллекций; статусы коллекций пишутся в манифест.
- `enrichplot_viz`: `enricher()` по коллекциям профиля; ReactomePA/DOSE/
  MSigDB Hallmark — только если включены в `special_sets` профиля; иначе
  строки `skipped (not applicable for organism)`; GSEA-графики строятся по
  топ-3 путям только из `fgsea_*.tsv`, объявленных в активном
  `modern_de.manifest.json`, с ранжированием по выбранной DE-таблице.
- Проверка: на сервере в `/local/klimovKA/rtrans_tests/<organism>/` созданы
  синтетические наборы (6 образцов, 1300 генов, up/down-термины из реальных
  коллекций) и конфиги; полный `all` прошёл для Arabidopsis, Medicago, Linum,
  Amaranthus, Aspergillus fumigatus и S. cerevisiae, отчёты отрендерены.
- Ограничения: Ensembl Plants Medicago release 63 использует ID `geneNNNNN`,
  поэтому QuickGO/PLAZA MapMan/KEGG `mtr` по таким ID почти не маппятся;
  Medicago работает через Plant Reactome (236 путей/1428 генов). Amaranthus
  профиль привязан к AmaranthGDB v3 (`AHq...`); для Phytozome AHYPO ID нужно
  переопределить `ensembl`/`functional_source` в конфиге. Сервер медленно
  отдаёт `plantreactome.gramene.org` и `current.geneontology.org` — файл
  Plant Reactome закэширован в `_raw/`, GO для растений/грибов/дрожжей идёт
  через QuickGO/OrgDb/PLAZA/Zenodo/AmaranthGDB.

## 7. Исправления по аудиту (P0: корректность и воспроизводимость)

- **Counts (`step_modern_de.R`)**: строгая валидация per-sample файлов и
  `counts.table` — уникальные непустые `gene_id`, числовые конечные
  неотрицательные значения (NA/NaN/Inf/отрицательные — ошибка с указанием
  файла/строки/гена), обязательное совпадение наборов генов между образцами
  (при отличии — ошибка с missing/extra по образцам). Убрана замена
  `NA -> 0` и потеря генов, зависящая от порядка образцов.
- **Дизайн и коэффициент (`step_modern_de.R`)**: неявный `tail(coef)` заменён
  явным разрешением эффекта. Одиночный коэффициент однозначен; для
  многокоэффициентных моделей обязательны `coefficient` или `contrast` в
  `config$models[]`. Поддержаны `formula`, `reference_levels`,
  `contrast {factor, numerator, denominator}`; проверяются константные
  предикторы, ранк матрицы дизайна, уровни, коэффициент; одинаковый эффект
  применяется в DESeq2 и limma. Имена предикторов с пробелами маппятся в
  безопасные для модели имена (как в прежнем коде). Дизайн/эффект пишутся в
  `modern_de.manifest.json` и таблицу отчёта «Дизайн модели и проверяемый
  эффект».
- **Устаревшие результаты**: `step_modern_de.R`, `step_enrichplot_viz.R`,
  `step_legacy.R`, `step_de.R`, `step_summaries.R`, `step_wgcna.R` очищают
  каноническую папку шага перед записью; манифесты содержат `file_sizes`;
  отчёты читают только файлы из манифестов шагов текущей конфигурации
  (`manifests_b64` из `reports.smk`) и показывают предупреждение о
  отсутствующих/изменённых файлах; `bin/check_results.py` проверяет размеры,
  stale-файлы, ожидаемые манифесты/отчёты по `--config`.
- **Зависимости правил**: R-скрипты и общие хелперы (`common.R`,
  `annotation.R`, `plot_utils.R`), `config_validation.py`, шаблоны Quarto
  (`reports/*.qmd`), `fetch_wikipathways.py` добавлены во `input` правил;
  изменение кода/шаблонов вызывает пересчёт/пересборку.
- **Валидация конфигурации**: `workflow/schemas/config.schema.yaml` ужесточена
  (`additionalProperties: false` для верхнего уровня, моделей, шагов;
  типизированы поля дизайна/models/consistency); `common.smk` вызывает
  `validate_workflow_config` при старте (схема, уникальность slug/имён,
  наличие предикторов в `samples`, форматы полей, consistency). Явно заданный
  профиль организма при ошибке больше не откатывается молча на `species`.
- **Excel/YAML/TSV**: конвертер пишет `consistency` (SHA-256 книги и
  сгенерированных TSV с нормализацией переводов строк + сигнатура списка
  моделей name/slug + `model_selection` с режимом `auto_vs`/`auto_all`/
  `explicit` и выбранными/исключёнными предикторами); Snakefile/
  `bin/check_config.py` обнаруживают дрейф. При merged `--configfile`
  эффективная конфигурация классифицируется: resource-only/execution override
  (`results_dir`, `log_dir`, `resources`, `steps`, ...) сохраняет base-hash
  проверки, поэтому редактирование Excel/TSV не скрывается; replacement
  experiment override (`species`, `organism`, `parameters_file`, `samples`,
  `models`, `annotations`, `analyses_groups`, `wgcna_groups`, `counts`, ...)
  не наследует чужие base-хэши — используется собственный `consistency`
  override, если он задан, иначе проверки явно `waived` с причиной в
  возвращаемом validation report (и печатаются `common.smk`/`check_config.py`),
  а эффективные `samples`/модели/TSV валидируются напрямую. Отчёт содержит
  эффективный дизайн, статусы всех проверок (`passed`/`failed`/`missing`/
  `waived`) и выбранные/исключённые предикторы при активной `_vs_`
  авто-селекции. `bin/check_config.py` поддерживает `--configfile` и `--json`;
  одиночный конфиг (`trial/config.yaml`) проверяется как самостоятельная
  конфигурация. Явный ручной waiver — только `consistency.waived: true` +
  `reason`.
- **Проверено на сервере**: юнит-сценарии R для counts (mismatch/NA/дубликаты),
  дизайна (простая модель, contrast, multi-predictor без эффекта — ошибка,
  explicit coefficient, numeric предиктор, имена с пробелами, two-sample
  log2FC-only), очистки stale-файлов и `check_results.py` (scan + `--config` +
  stale-обнаружение); полный `all` на `config_smoke.yaml` (2 модели Atlant:
  replicated DESeq2/limma + paired two-sample log2FC-only) за 1 мин: 9 задач,
  modern/enrichplot/manifest/отчёты, `check_results.py --config` — OK;
  Quarto-отчёты с новыми манифестами отрендерены и проверены.
- **Проверка merged-ветки (#5 + #7 + #13 + P0) на сервере**:
  `tests/test_count_io.R`, `tests/test_modern_de.R`,
  `tests/test_enrichplot_inputs.R`, `tests/test_deseq2_shrinkage.R` (реальные
  DESeq2+apeglm) — все OK; Python `unittest` — 35/35 OK; `check_config.py`
  на сервере с `jsonschema` — OK; merged smoke `all` — 12 шагов, 59 с,
  `check_results.py --config` — OK; WGCNA non-legacy (Arabidopsis) — 13
  модулей и 13 файлов, `counts_validation` в манифесте; в
  `enrichplot_inputs.R` поддержан динамический DESeq2 output
  (`de_deseq2_apeglm.tsv`/`de_deseq2_mle.tsv`, method key `deseq2_mle` и
  фактическая метка при MLE-fallback), проверено R-тестом.

## 8. Доработки после аудита (Model design, WGCNA, тесты/CI, Atlant retest)

- **`Model design` в Excel**: конвертер читает одноимённый лист
  (`model`, `formula`, `coefficient`, `contrast` или
  `contrast_factor/numerator/denominator`, `reference_levels` в формате
  `Predictor=level; ...` либо YAML); строки `#` — комментарии; ошибки
  (неизвестная модель, дубликат, конфликт coefficient/contrast, неполный
  контраст) останавливают конвертацию. Поля попадают в `models[]`
  `config.yaml` и переживают повторную конвертацию; шаблон
  `examples/RTrans.parameters.organisms.xlsx` содержит лист с примерами.
  Сигнатура `consistency.models_sha256` по-прежнему считается только по
  `name+slug`, поэтому ручные и Excel-поля дизайна её не ломают.
- **Modern WGCNA для не-legacy**: валидация/чтение counts вынесены в общий
  `workflow/scripts/count_io.R` (используется `step_modern_de.R` и
  `step_wgcna.R`, включая поддержку merged sample names через разделитель);
  `step_wgcna.R` использует `CPMs.tsv` для legacy и считает CPM из
  валидированных raw counts по `samples`/`counts` для растений/грибов/дрожжей;
  аннотация — через `load_modern_annotation()`; манифест фиксирует
  `organism`, `cpm_source`, `file_sizes`. Правило `wgcna` доступно при
  `LEGACY_ENABLED=false`, `wgcna_targets()` больше не зависит от legacy;
  `check_results.py --config` ожидает `wgcna/wgcna.manifest.json` при
  включённом шаге. Проверено на Arabidopsis: 13 модулей, 13 файлов,
  `check_results` OK.
- **Тесты и CI**: добавлены `tests/test_config_validation.py`,
  `tests/test_converter.py`, `tests/test_config_merge.py` (merged
  resource-only/replacement overrides, edited TSV/Excel, явный waiver,
  `_vs_` auto-selection, check_config CLI), `tests/test_report_params.py`,
  `tests/test_check_results.py`, `tests/test_counts_inputs.py` (unittest:
  приоритет direct-file vs merged parts, default/custom/disabled separator,
  counts_inputs), `tests/test_modern_de.R` (интеграционные сценарии
  `step_modern_de.R` без Bioconductor: дизайн/контраст/ошибки/counts/
  fractional/reordered/merged samples/legacy CPM/two-sample/очистка stale),
  `tests/test_count_io.R` (unit-тесты count_io.R и CPM-выравнивания),
  `tests/test_enrichplot_inputs.R` и `tests/test_deseq2_shrinkage.R`
  (реальные DESeq2+apeglm: именованный коэффициент → apeglm; контраст без
  коэффициента → MLE с причиной fallback; запускать в окружении rtrans на
  сервере).
  `.github/workflows/ci.yml` запускает Python-тесты + `check_config.py`,
  Snakemake dry-run и R-тесты (CRAN-пакеты data.table, ggplot2, ggrepel,
  jsonlite, yaml, base64enc; `test_count_io.R` и `test_modern_de.R`).
- **Полный прогон Atlant**: `/local/klimovKA/rtrans_trials/drought_atlant/retest`
  (конфиг из `drought_atlant.sample.setup.paired_slices.adapted.xlsx`, 88
  моделей без метаданных/QC, `gene_sets: [interpro]`): `snakemake all` —
  267 шагов, 2:07 на 32 ядрах; 24 модели DESeq2+limma (replicated), 64 —
  two-sample log2FC-only с пропуском enrichplot (статус skipped); 88
  модельных + сводный отчёт; `check_results.py --config` — все 268 строк OK;
  старые результаты в `drought_atlant/results` не затронуты.
  Логи: `retest/logs/`, основной лог: `retest/run.log`.
- **Issue #13 — Quarto params через JSON** (`workflow/scripts/report_params.py`,
  `workflow/rules/reports.smk`, `reports/*.qmd`): добавлены правила
  `report_params` / `summary_report_params`, пишущие атомарно
  `report_params.json` (`results/models/<slug>/report/`) и
  `summary_report_params.json` (`results/reports/`) со схемой
  `schema_version: 1`; Python и R валидируют обязательные поля, slug,
  ключи шагов, пути `*.manifest.json`, отсутствие управляющих символов.
  В Quarto передаётся только `-P params_file:<короткий путь>`; старые
  Base64-параметры оставлены только как fallback для ручного рендера.
  Тесты: `tests/test_report_params.py` (300 моделей, длинные пути,
  пробелы/Unicode, некорректные схемы/пути/дубликаты); на сервере
  `snakemake reports_all` на smoke-результатах — 12 шагов, 59 с, оба
  `report_params.json` и оба отчёта пересобраны успешно.

## 9. P1 issue #5: enrichplot читает входы только из активного DE-манифеста

- Добавлен `workflow/scripts/enrichplot_inputs.R`: чтение/валидация активного
  `modern_de.manifest.json` (`step`, `model`, `slug`, `organism`, `method`),
  выбор поддерживаемого DE-источника только среди объявленных `files`
  (`deseq2_apeglm`, `limma_voom`, `limma_trend`; явный `--de-method`),
  проверка наличия и `file_sizes` объявленных артефактов, descriptive-skip
  для `two_sample_log2fc_only`; fgsea-файлы ограничены объявленными
  `fgsea_*.tsv` (порядок: `fgsea_H.tsv` первым).
- `step_enrichplot_viz.R` больше не сканирует `modern/` и не выбирает
  `de_*.tsv` по `file.exists()`; GSEA-статистика берётся из выбранной
  активной DE-таблицы. В `enrichplot.manifest.json` пишутся
  `de_manifest`, `de_manifest_method`, `de_source_rel`, `de_method_key`,
  `de_candidates`, `de_selection_rule`, `fgsea_declared/used/missing/changed`,
  `gsea_status`, `skip_reason` (для descriptive skip).
- DAG/отчёты/проверка: `enrichplot.smk` всегда зависит от
  `modern_de.manifest.json`; `enrichplot_targets()`, `model_manifests_map()` и
  `bin/check_results.py --config` не планируют/не ожидают enrichplot при
  выключенном `modern_de` (несовместимая конфигурация не подхватывает старые
  результаты из переиспользованного `results/`).
- Тесты: `tests/test_enrichplot_inputs.R` (повторно используемый каталог,
  отключённый DE/нет манифеста, устаревший/невалидный манифест,
  limma-trend-only, отсутствующие/изменённые артефакты, descriptive
  two-sample, неподдерживаемые конфигурации, явный выбор метода) и
  `tests/test_check_results.py` (ожидания enrichplot при выключенном
  `modern_de`).

## 10. P0: counts/CPM alignment, merge separator, DESeq2 shrinkage labels

- **Legacy CPM alignment (`count_io.R`, `step_modern_de.R`)**: до выравнивания
  валидируются уникальные непустые gene/sample IDs и конечные неотрицательные
  значения `CPMs.tsv`; дубликаты/неоднозначные совпадения и CPM-гены,
  отсутствующие в raw counts, останавливают расчёт с перечнем ID (без
  zero-fill). Лишние raw-гены явно фильтруются и фиксируются в логе и
  `modern_de.manifest.json` (`legacy_cpm_alignment`).
- **Дробные counts (`count_io.R`, config)**: политика `counts.fractional_policy`
  — `reject` по умолчанию (ошибка с числом/примерами значений) или `round`
  (явное округление с записью политики, числа затронутых значений и примеров
  в `counts_validation.fractional_counts` манифеста и в лог).
- **Единый separator (`common.smk`, `modern_de.smk`, `wgcna.smk`,
  `step_modern_de.R`, `step_wgcna.R`)**: `merge_samples_separator` (default
  `,`; `""`/`null` отключает разбиение) передаётся в modern DE и WGCNA;
  приоритет «существующий прямой файл `<sample><suffix>` важнее суммы частей»
  одинаков для `counts_inputs` (DAG), `modern_de`, WGCNA и `count_io.R`.
- **DESeq2 shrinkage (`step_modern_de.R`, reports, `step_enrichplot_viz.R`)**:
  явный контраст, эквивалентный именованному коэффициенту, использует
  `apeglm`; контраст без эквивалентного коэффициента не вызывает заведомо
  невалидный `lfcShrink(contrast=..., type="apeglm")`, а пишет MLE-оценку в
  `de_deseq2_mle.tsv` и фиксирует в манифесте `deseq2_shrinkage` (requested,
  actual, estimate, reason, method_label, output_file). Quarto-отчёты,
  `summary_report` и `enrichplot_viz` используют фактический файл и метку из
  манифеста. Проверено на сервере: `tests/test_count_io.R`,
  `tests/test_modern_de.R`, `tests/test_enrichplot_inputs.R`,
  `tests/test_deseq2_shrinkage.R` — OK; merged smoke `all` (2 модели) — 12
  шагов, 59 с; манифесты содержат `counts_validation`, `deseq2_shrinkage`,
  `legacy_cpm_alignment` (где применимо).

## 11. P1 issue #6: единый organism-aware план анализа и `analysis_plan.json`

- Добавлен `workflow/scripts/analysis_plan.py` — единый источник логики для
  разрешения профиля организма (`workflow/organisms.yaml` /
  `config/organisms.yaml`, aliases/code, overrides с `profile`/`extends`),
  списка моделей, флагов шагов, зависимостей, входов, версий/источников
  ресурсов, ожидаемых выходов и причин пропуска. Модуль не зависит от
  Snakemake; CLI:
  `python workflow/scripts/analysis_plan.py [--root .] [--config ...] [--configfile ...] [--out ...]`.
- Контракт плана (`schema_version: 1`): `organism`, `profile_source`
  (файл+SHA-256), `models`, `steps` (флаги с `flag_source`
  `config`/`default`, `depends_on`, `inputs`, `outputs`/`results_outputs`,
  `skip_reason`), `enabled_steps`, `dependencies`, `skip_reasons`, `inputs`
  (включая эффективные `modern_de.features`/`gene_sets`), `expected_outputs`
  (`model_manifests`, `top_manifests`, `reports`, `resources`,
  `all_results_outputs`; пути относительно `results_dir`), `resources`
  (`organism_profiles`, `annotation` с `annotation.manifest.json` и
  SHA-256/ожидаемыми источниками профиля, `wikipathways` с meta GMT,
  `consistency`). Коды пропуска: `not_applicable_for_organism`,
  `disabled_by_config`, `missing_prerequisite`, `not_required`.
- Экспорт: канонический runtime `<results_dir>/analysis_plan.json` пишет
  правило `analysis_plan` (включено в `all`, использует эффективную
  конфигурацию, включая merged `--configfile`); конвертер пишет
  информационный снимок `<out-dir>/analysis_plan.json` рядом с `config.yaml`.
  Сгенерированный `config/analysis_plan.json` не хранится в VCS (issue #38):
  drift-проверка использует фикстуру `tests/reference/repo_analysis_plan.json`
  (см. `tests/reference/README.md`). SHA-256 текстовых входов плана
  (`profile_source`, `resources.organism_profiles`, annotation manifest,
  WikiPathways GMT) нормализует CRLF/CR→LF, поэтому одинаков на
  Windows/Linux; тест дрейфа сравнивает regenerated-план с фикстурой через
  line-ending-normalized SHA-256.
- Исправлен баг issue #6: для `organism: arabidopsis` (и любого профиля с
  `legacy: false`, включая `custom`) при опущенных legacy-флагах
  `prepare`/`de`/`heatmaps`/`indetails`/`kegg_viz`/`summaries`/legacy
  enrichment/profile больше не запрашиваются ни DAG, ни отчётами, ни
  `check_results.py --config`; явные `true` для legacy-шагов у такого профиля
  также игнорируются с причиной `not_applicable_for_organism` (как и раньше в
  `common.smk`), но явные `false`/`true` для применимых шагов учитываются.
  `enrichplot_viz` без `modern_de` и legacy-шаги без `de` получают
  `missing_prerequisite`; WGCNA работает для любого организма при
  `steps.wgcna: true` + `wgcna_groups` (конвертер теперь включает WGCNA по
  листу «WGCNA groups» и для не-legacy организмов).
- Интеграция: `workflow/rules/common.smk` (резолвер — тонкая обёртка с
  сохранением исходного API/теста; `ANALYSIS_PLAN`, цели `*_all`, `all`,
  `enabled_models`, `modern_gene_sets`, входы `modern_de`/`annotation`),
  `enrichplot.smk`, `wgcna.smk`, `Snakefile` (правило `analysis_plan`),
  `reports.smk` (карты манифестов из `expected_outputs`, компактный
  `analysis_plan` в `report_params.json`/`summary_report_params.json`),
  `reports/model_report.qmd` и `reports/summary_report.qmd` (секция плана и
  таблица skip reasons), `bin/check_results.py` (`expected_from_config`
  использует `expected_outputs` плана), `bin/rtrans-params-to-yaml.py`
  (профиль, gene sets, план-снимок).
- Тесты: `tests/test_analysis_plan.py` — default/overridden флаги для human,
  Arabidopsis, custom (`organism` mapping с override `code`, `legacy: true`);
  `legacy: false` + опущенные/явные флаги; `enrichplot_viz`/`modern_de`/
  `de`-зависимости; WGCNA с группами и без; `config/organisms.yaml`;
  экспорт/CLI; `check_results.py --config` для Arabidopsis и custom+WGCNA;
  конвертер (снимок плана, WGCNA для Arabidopsis); опциональный
  `analysis_plan` в JSON-параметрах отчётов. Существующие 35 Python-тестов
  сохранены и проходят; на сервере нужно дополнительно выполнить
  `snakemake -n --cores 1` и smoke-прогон `analysis_plan`/`all`.
## 12. P1 issue #15: покрытие аннотаций и качество маппинга идентификаторов

- Добавлены `workflow/scripts/annotation_coverage.R` (чистые функции без сети
  и Bioconductor), `workflow/scripts/step_annotation_coverage.R`,
  `workflow/rules/annotation_coverage.smk`; правило `annotation_coverage`
  включено в `all` и отдельную цель `annotation_coverage_all`
  (`steps.annotation_coverage`, по умолчанию `true`; добавлено в схему
  конфигурации и генератор `bin/rtrans-params-to-yaml.py`). Входы правила:
  `annotation.manifest.json` (через `annotation_resources`), `config.yaml`,
  `workflow/organisms.yaml`, `samples`/counts-файлы из `counts_inputs()`.
- Выходы в `results/annotation_coverage/`:
  - `annotation_coverage.tsv` — строки по коллекциям/источникам (GO BP/CC/MF,
    KEGG, InterPro, коллекции профиля и обнаруженные `sets/*.tsv.gz`):
    `status`/`status_reason`, `n_terms`, `n_genes`, `n_pairs`,
    `valid_pairs`, `duplicate_pairs`, `invalid_pairs`, `ambiguous_terms`,
    `annotation_universe_genes`/`annotation_universe_covered_genes`/
    `coverage_annotation_universe`, `genes_in_collection_*`/
    `collection_mapping_fraction`, `input_universe_*`/`input_genes_*`/
    `coverage_input_universe`, `set_size_min/median/max`, `size_filter_min/max`,
    `n_sets_before_filter/in_size_range/below_min/above_max`,
    `source_url`, `resource_version`;
  - `identifier_mapping.tsv` — total/unique/present/missing/duplicate/
    ambiguous/matched/unmatched/denominator/fraction для `gene_id`, `symbol`,
    `description`, `biotype`, `entrez`, входного universe (exact + normalized
    ambiguous matches) и коллекций;
  - `resource_versions.tsv` — organism profile/annotation table/set files/raw
    downloads (`_raw` mtime/size/md5 для файлов <=50 МБ) и версии R-пакетов
    `GO.db`, `AnnotationDbi`, `data.table` (отсутствующий пакет — явный статус
    `not available (package not installed)`, не пустая версия);
  - `annotation_coverage.html` — самостоятельный HTML (inline CSS) с
    пояснениями, долями вида `xx.x% (числитель / знаменатель)`, списком
    недоступных источников, таблицами идентификаторов и версий;
  - `annotation_coverage.manifest.json` (через `write_manifest`,
    `file_sizes`), проверяется `bin/check_results.py` в scan/config режимах
    (`--config` ожидает верхнеуровневый манифест при включённом шаге).
- Научные правила: недоступный/пропущенный/упавший источник сохраняет статус
  из `annotation.manifest.json` (`skipped (...)`/`failed (...)`) либо
  получает явный `not available (...)`; его числовые метрики — `NA`, не 0;
  знаменатели (`annotation.tsv` universe, входной counts universe, уникальные
  гены коллекции) пишутся отдельными колонками и в HTML; частичный маппинг
  отражается статусом `ok (partial mapping)` и `missing`-метриками; пустая
  коллекция (файл с 0 строк/пар) — статус `empty collection (0 pairs)`, нули
  при положительном знаменателе и `NA` для долей при знаменателе 0; для
  custom genome (например, InterPro-only) GO/KEGG строки показывают
  недоступность/`NA`, а не ложный ноль.
- Входной universe берётся из `counts.table` или первого образца counts
  (`counts.dir`/`counts.suffix`, приоритет прямого файла над merged-частями по
  `merge_samples_separator`); ошибки/отсутствие counts фиксируются как
  `not available (...)` без подмены universe аннотации.
- Тесты: `tests/test_annotation_coverage.R` (partial mappings, дубликаты и
  неоднозначные symbol/entrez/term mappings, пустая коллекция, skipped/failed
  и missing-file статусы с `NA`, InterPro-only custom genome, входной
  universe/знаменатели, размеры наборов/фильтр, версии, TSV/HTML/манифест,
  чтение counts universe из конфигурации) добавлены в CI (`r-tests`);
  обновлены `tests/test_check_results.py` (ожидание/валидация
  `annotation_coverage` манифеста и stale/HTML-ошибок) и
  `tests/test_converter.py`. Документация: README (раздел про
  `annotation_coverage`), этот раздел.
- Локальная проверка (Windows, без R): Python `unittest` и `check_config.py`
  пройдены; R-тест `tests/test_annotation_coverage.R` и Snakemake dry-run
  нужно выполнить на сервере с R (`Rscript tests/test_annotation_coverage.R`,
  `snakemake -n --cores 1`).
## 13. P1 issue #14: QC эксперимента и диагностика дизайна

- **Правило/шаг**: `workflow/rules/qc.smk` + `workflow/scripts/step_qc.R`,
  цель `qc_all`; `steps.qc` добавлен в схему (`steps`) и по умолчанию `true`
  (конвертер пишет `steps.qc: true` для legacy и не-legacy; отключается
  `steps.qc: false`). `qc_targets()`/`all` включают `results/qc/qc.manifest.json`
  (и `qc_report.html`); `bin/check_results.py --config` ожидает
  `qc/qc.manifest.json` при включённом флаге. `common.smk` передаёт в R
  `--models-b64` (полные поля дизайна моделей) и `--qc-b64` (пороги из
  необязательной секции `qc:`); `config_validation.py` проверяет `steps.qc` и
  `qc.*` независимо от наличия `jsonschema`.
- **Входы/контракты**: counts читаются через общий `count_io.R`
  (`read_counts_validated`) с теми же правилами, что `modern_de`/WGCNA: без
  NA/zero-fill, `counts.fractional_policy` (reject/round, число/примеры
  округлённых значений в `qc.manifest.json`), `merge_samples_separator` и
  приоритет direct-file над merged parts; для legacy и non-legacy используется
  валидированная raw-матрица по `samples`/`counts`.
- **Метрики и TSV** (`results/qc/`):
  - `library_sizes.tsv` (library_size, detected_genes count>0, pct,
    log10_library_size) + флаги `library_size_outlier` (zero/<0.25×/>4× медианы)
    и `detected_genes_outlier` (<0.25× медианы/zero); пороги `qc.*`
    переопределяемы;
  - `pca_coordinates.tsv`/`pca_variance.tsv` (prcomp на top-variable
    log2(CPM+1), до `qc.max_genes=500`) и `mds_coordinates.tsv` (классический
    PCoA `cmdscale` по евклидовым расстояниям); корректные `skipped`/`NA` и
    флаги `low_sample_count`, `insufficient_samples_for_expression_qc`,
    `insufficient_variable_genes`, `few_variable_genes`; `pca_outlier` по
    робастному z расстояния до центроида;
  - `sample_correlations.tsv` (Pearson, NA для нулевой дисперсии не
    подменяются), `sample_correlation_summary.tsv`, `sample_clustering.tsv`
    (average-linkage по `1 - Pearson`, разрез `1 - clustering_correlation_threshold`,
    порядок дендрограммы, ближайший сосед); флаги `low_sample_correlation`,
    `correlation_undefined`, `singleton_cluster`; PNG в `plots/`;
  - `metadata_gaps.tsv`/`sample_metadata_gaps.tsv` — пропуски по колонкам и
    образцам без импутации/удаления; флаги `metadata_missing`,
    `empty_metadata_column`, `constant_metadata_column`, `incomplete_metadata`;
  - `pairing_summary.tsv`/`pairing_groups.tsv` — правило: ID-подобное имя
    (`id/subject/patient/donor/individual/animal/mouse/plant/pair/block/replicate`)
    или `qc.pairing_columns` + повторяющиеся значения; также повторяющиеся
    полные профили метаданных; info-флаги `pairing_detected`,
    `repeated_metadata_profile`;
  - `confounding_associations.tsv` — все пары метаданных: Spearman
    (numeric-numeric), Cramer's V (categorical-categorical), correlation ratio
    eta^2 (mixed); флаги `confounding_strong` (>= `confounding_threshold=0.8`) и
    `confounding_complete` (>=0.999 или детерминированное/вложенное отображение
    уровней);
  - `design_rank.tsv` — по `config$models[]`: formula/derived name,
    coefficient/contrast/reference_levels, complete predictor rows,
    `design_rank`/`design_columns`/`residual_df`, `aliased_columns`,
    `constant_predictors`, `effect_status`; флаги `design_rank_deficient`,
    `design_constant_predictor`, `design_ambiguous_effect`,
    `design_predictor_missing`, `design_contrast_invalid`,
    `design_coefficient_missing`, `design_formula_invalid`,
    `design_reference_level_missing`, `design_spec_invalid` и info
    `design_incomplete_cases`; современный валидатор `modern_de` не изменён;
  - `warning_summary.tsv` — единая таблица (`warning_code`, `severity`,
    `category`, `target`, `metric`, `value`, `threshold`, `message`,
    `explanation`, `action`) с явными причинами/порогами и действием «sample
    preserved for review»; `qc_thresholds.tsv` — все пороги/правила;
    `qc_report.html` — самодостаточный HTML (все таблицы, base64 PNG,
    предупреждения, политика сохранения образцов); `qc.manifest.json` —
    `files`/`file_sizes`, `samples_preserved: true`, `n_samples_preserved`,
    `samples_flagged`, `counts_validation`, пороги, статусы, `warnings_by_code`.
- **Тесты**: `tests/test_qc.R` (R-интеграция: неполные метаданные, выбросы
  библиотеки/корреляций, парность, полный конфаундинг, ранг/алиасинг/
  константный/неоднозначный/отсутствующий предиктор, сохранение образцов,
  HTML/TSV/manifest, очистка stale, низкое число образцов, нулевая дисперсия/
  мало генов, 1 образец, reject/round fractional counts);
  `tests/test_qc_wiring.py`, `tests/test_check_results.py` (ожидание
  `qc/qc.manifest.json` по умолчанию и при `steps.qc: false`),
  `tests/test_config_validation.py` (валидация `steps.qc`/`qc.*`),
  `tests/test_converter.py` (`steps.qc: true`); CI добавлен запуск
  `Rscript tests/test_qc.R`; локально R отсутствует — R-тесты нужно выполнить
  на сервере/CI (Python-тесты, `py_compile`, `check_config` выполнены локально).

## 14. P1 issue #16: сравнение оценок DE между методами

- **Правило/шаг**: per-model шаг `de_comparison` (`workflow/rules/de_comparison.smk`,
  `workflow/scripts/step_de_comparison.R`, чистые хелперы
  `workflow/scripts/de_comparison.R`), цель `de_comparison_all` и включение в
  `all`. Флаг `steps.de_comparison` (по умолчанию `true`) добавлен в
  `analysis_plan.py`, схему `config.schema.yaml`, `config_validation.py`
  (проверка `steps.de_comparison` и секции `de_comparison.*` независимо от
  `jsonschema`) и конвертер. Шаг требует `modern_de`: при
  `steps.modern_de: false` получает `missing_prerequisite`; отключается
  `steps.de_comparison: false`. `bin/check_results.py --config` ожидает
  `models/<slug>/de_comparison/de_comparison.manifest.json` через
  `expected_outputs.model_manifests`; `reports` зависит от `de_comparison`, а
  `report_params`/`model_report.qmd` показывают сводку и предупреждение.
- **Выравнивание и направление эффекта**: гены сопоставляются точно по
  `gene_id` (пустые ID отбрасываются с подсчётом; дубликаты — явная ошибка
  метода, не молчаливое усреднение). Таблицы читаются только из активного
  `modern/modern_de.manifest.json` (объявленные `files`, проверка
  model/slug/organism; устаревшие файлы не используются). Направление эффекта
  проверяется по `effect_description`, `contrast`/`coefficient`,
  `limma_effect`, `deseq2_contrast` и знаку
  `deseq2_shrinkage.coefficient_sign` (для `-1` фиксируется, что знак уже
  выровнен в `step_modern_de.R`). При отсутствии/противоречии метаданных
  сравнение пропускается с явным статусом
  `skipped (effect direction not verified ...)`, а не выполняется молча.
- **MLE vs shrunken**: DESeq2 разрешается в `deseq2_apeglm` (shrunken,
  `is_shrunken=TRUE`) либо `deseq2_mle` (явный unshrunken fallback,
  `is_shrunken=FALSE`) по `deseq2_output_file`/`deseq2_shrinkage`; конфликт
  файла и метаданных — явная ошибка метода. limma-voom/limma-trend помечаются
  как unshrunken moderated log2FC. Во всех таблицах и HTML указано, что
  shrinkage не является независимым подтверждением, а p-values/padj DESeq2
  основаны на MLE-тесте.
- **Пороги и метрики**: явные `padj_cutoff` (0.05), `lfc_cutoff` (1.0),
  `max_upset_intersections` (20), корреляции при >= 3 общих генах с конечным
  log2FC; переопределяются секцией `de_comparison:`; все определения/значения
  пишутся в `de_comparison_thresholds.tsv`, HTML и манифест. Выходы в
  `results/models/<slug>/de_comparison/`:
  - `de_method_overview.tsv` — статусы методов (missing/skipped => `NA`, не 0),
    `estimate_type`, `is_shrunken`, число значимых up/down;
  - `de_method_pairs.tsv` — по парам: Pearson/Spearman/Kendall корреляции
    log2FC на общих генах, sign disagreements (все и при
    `max(|log2FC_a|,|log2FC_b|) >= lfc_cutoff`), cross-method «both strong»,
    пересечения значимых наборов (Jaccard, only/both, same/opposite direction);
  - `de_sign_disagreements.tsv` — гены с противоположными знаками log2FC;
  - `de_upset_intersections.tsv` — полная таблица комбинаций значимых методов
    (членство 0/1, число генов, согласованность направления) и
    `plots/upset_significant.{png,pdf}` — UpSet-стиль график (ggplot2/grid, до
    `max_upset_intersections` пересечений; если ggplot2 нет — статус skipped);
  - `de_comparison.html` — самодостаточный HTML (таблицы, пороги, встроенный
    PNG, явные caveat про MLE/shrinkage и независимую валидацию);
  - `de_comparison.manifest.json` — `files`/`file_sizes`, статус/причина,
    `direction_check`, `thresholds`, `methods`/`missing_methods`,
    `agreement_is_not_independent_validation: true`, `caveat`,
    `shrinkage_note`.
- **Missing methods / 1 метод**: отсутствующие/не объявленные таблицы и
  `two_sample_log2fc_only` дают явные статусы (`missing`, `skipped`), счётчики
  `NA`; сравнение выполняется только при >= 2 пригодных методах, иначе статус
  `insufficient_methods`/`no_usable_methods`, пустые пары/пересечения, UpSet
  skipped, отчёт и манифест всё равно формируются.
- **Независимая валидация**: во всех выходах (HTML, манифест, `model_report.qmd`,
  README, этот раздел) явно сказано, что согласие методов на одних и тех же
  образцах не является независимой валидацией — методы используют одни counts,
  образцы, дизайн и эффект и различаются только оценщиком/моделью дисперсии.
- **Тесты**: `tests/test_de_comparison.R` (R: разрешение методов, MLE/apeglm,
  проверка направления/конфликты, дубликаты/пустые ID, корреляции/ранги, sign
  disagreements, пересечения/UpSet данные, missing methods/1 метод, HTML/пороги,
  интеграционный запуск `step_de_comparison.R`), Python
  `tests/test_de_comparison_wiring.py` (правило/цели/план/схема/отчёты/доки),
  `tests/test_analysis_plan.py`, `tests/test_check_results.py`,
  `tests/test_config_validation.py` (ожидание манифеста, stale/HTML, валидация
  `steps.de_comparison`/`de_comparison.*`). Локально R отсутствует — R-тест
  нужно выполнить на сервере/CI (`Rscript tests/test_de_comparison.R`,
  `snakemake -n --cores 1`); Python-тесты, `py_compile` и `check_config`
  выполнены локально.

## 15. P1 issue #12: версионируемые запуски, провенанс и целостность артефактов

- **Run manifest (`workflow/scripts/run_manifest.py`, правило
  `workflow/rules/run_manifest.smk`, цель `run_manifest_all`, флаг
  `steps.run_manifest` по умолчанию `true`, входит в `all`)**:
  - `results/run_manifest.json` (`schema_version: 1`,
    `kind: rtrans_run_manifest`) — `run_id`, `mode`/`initial_mode`,
    `parent_run_id`, `resume_count`, `status`, `reason`, временные метки;
    `experiment_fingerprint` + компоненты (SHA-256 `resolved_config`,
    `analysis_plan`, входов, environment lock/рантайма, кода workflow, Git
    SHA); полный `resolved_config` (+ SHA-256, `config_sources`);
    `analysis_plan` (SHA-256, `schema_version`, `enabled_steps`,
    `skip_reasons`, `model_manifests`/`top_manifests`/`reports`, путь к
    архивному снимку); `git` (SHA, ветка, dirty state/список файлов,
    `is_worktree`; при недоступности git/не-репозитории — явный
    `available: false`/`status: "unavailable"`/`reason`, без фиктивного SHA);
    `environment` (lock `workflow/envs/rtrans.yaml`: путь, SHA-256, размер,
    зависимости, содержимое, архивный снимок; runtime — Python, R через
    `Rscript`, `packageVersion()` для ключевых R-пакетов и
    `importlib.metadata` для Python; отсутствие R/пакета — явные
    `unavailable`/`not_installed` с причиной, не `NA`); `package_versions`;
    `annotation_versions` (профиль, `annotation.manifest.json` с SHA-256 и
    статусами коллекций, источники профиля, WikiPathways); `inputs`
    (SHA-256/размеры config/samples/parameters/counts/аннотаций и список
    отсутствующих); `artifacts` (SHA-256/размеры всех файлов `results/` кроме
    `run_manifest.json` и `runs/**`); `timings` (время генерации, mtime
    последнего артефакта и длительности шагов из `.snakemake/metadata`, при
    отсутствии — явный `available: false`/`reason`); `warnings`/
    `fallbacks`/`warnings_by_code` (skip_reasons плана, validation
    waivers/failed/missing и replacement override, статусы аннотаций,
    `annotation_coverage`, QC `warning_summary.tsv`/manifest, округление
    дробных counts, DESeq2 shrinkage fallback); `validation` (полный отчёт
    `validate_workflow_config`); `archive`.
  - Архив запуска: `results/runs/<run_id>/run_manifest.json`,
    `resolved_config.json`, `analysis_plan.json`, `environment.lock.yaml`;
    история в `results/runs/index.json`, активный запуск в
    `results/runs/active_run.json`. Новый запуск никогда не перезаписывает
    архив прошлого запуска.
  - **Resume vs new run**: в `auto`-режиме активный незавершённый/упавший запуск
    с тем же fingerprint продолжается с тем же `run_id` (`mode: "resume"`,
    `resume_count++`, причина `resume_incomplete`); после `completed` или при
    изменившемся fingerprint создаётся новый `run_id` с `parent_run_id`
    (`previous_run_completed`/`experiment_changed`); прежний незавершённый
    получает `superseded_by` в индексе без изменения архива. CLI
    `python workflow/scripts/run_manifest.py --mode auto|new|resume
    [--run-id ID]`; resume при несовпадении fingerprint отклоняется.
  - **Проверка целостности**: `bin/check_run.py` загружает канонический или
    архивный манифест (`--run-id`/`--run-manifest`), проверяет отсутствующие
    файлы, изменение размера и изменение содержимого при том же размере
    (сравнение SHA-256, не только размера), опционально лишние файлы
    (`--check-extras`), выводит `--json` и историю `--list-runs`.
    `bin/check_results.py --config` дополнительно ожидает
    `run_manifest.json` при включённом шаге (как top-манифест плана) и
    проверяет его структуру и SHA-256 артефактов в scan/config режимах; при
    `steps.run_manifest: false` не ожидает.
  - **Опциональный RO-Crate export**: `bin/check_run.py --export-rocrate OUT`
    (`--rocrate`, `--rocrate-skip-artifacts`) без внешних зависимостей пишет
    `ro-crate-metadata.json` (контекст RO-Crate 1.1, `Dataset` с `hasPart`,
    `File` с `contentSize`/`sha256`) и payload (`run_manifest.json`,
    `resolved_config.json`, `analysis_plan.json`, `environment.lock.yaml`,
    артефакты в `artifacts/<путь>`; отсутствующие перечисляются явно).
  - **Интеграция**: `analysis_plan.py` (шаг `run_manifest` kind `provenance`,
    зависимости, `expected_outputs.run_manifest`, top-манифест
    `(run_manifest)`), `common.smk` (`pipeline_output_targets`,
    `run_manifest_targets`, `run_manifest_inputs`, `all_targets`,
    `CONFIG_SOURCES`), `Snakefile` (include правила, `run_manifest_all`,
    `all`), схема/валидатор (`steps.run_manifest`, секция `run_manifest`:
    `collect_r_packages`, `rscript_timeout_seconds`, `env_file`), конвертер
    (`steps.run_manifest: true`), `config/config.yaml`.
  - **Тесты**: `tests/test_run_manifest.py` (поля провенанса, явные
    unavailable-статусы git/R/lock, timings из `.snakemake/metadata`,
    resume vs new run, сохранение прошлых запусков, missing/same-size
    modified/unchanged/extras, `check_run.py` CLI, RO-Crate, интеграция
    `check_results.py --config`), `tests/test_run_manifest_wiring.py`
    (Snakefile/common.smk/схема/конвертер), обновлены
    `tests/test_analysis_plan.py`, `tests/test_check_results.py`,
    `tests/test_config_validation.py`, `tests/test_converter.py`.
  - **Локальная проверка**: Python-тесты, `py_compile`, `check_config.py`
    выполнены; Snakemake/R на локальной машине отсутствуют — dry-run
    `snakemake -n --cores 1`, полный `all` и серверные R-тесты нужно
    выполнить на сервере/CI.


## 16. P1 issue #17: межмодельный анализ (`cross_model`)

- **Правило/шаг**: `workflow/rules/cross_model.smk`, `workflow/scripts/step_cross_model.R`
  (CLI) и `workflow/scripts/cross_model.R` (логика без Bioconductor-зависимостей);
  цель `cross_model_all` включена в `all`; `steps.cross_model` добавлен в схему
  (`workflow/schemas/config.schema.yaml`) и по умолчанию `true`; конвертер пишет
  `steps.cross_model: true` и значения `cross_model:` по умолчанию. План анализа
  (`workflow/scripts/analysis_plan.py`): шаг `cross_model` (kind `modern`,
  scope `global`, `depends_on: [modern_de]`, входы — активные
  `modern_de.manifest.json` всех моделей, выходы
  `cross_model/cross_model.manifest.json` и `cross_model/cross_model.html`,
  top manifest `(cross_model)`); при `modern_de: false` —
  `missing_prerequisite`, при `steps.cross_model: false` — `disabled_by_config`.
  `common.smk`: `cross_model_models_b64()`, `cross_model_config_b64()`,
  `cross_model_targets()`, `cross_model_inputs()`. `reports.smk`/`summary_report.qmd`
  показывают статус/предупреждения `cross_model`, если манифест есть;
  `bin/check_results.py --config` ожидает манифест по плану, scan-режим
  проверяет `results/cross_model/` (stale-файлы/размеры/HTML).
- **Сопоставимость и разделение**: поддерживаются инференциальные DESeq2
  (apeglm/MLE по фактическому файлу манифеста), limma-voom, limma-trend
  (приоритет DESeq2 > limma-voom > limma-trend; единицы `log2FC`) и
  описательный two-sample `two_sample_log2fc_only` (без p-values).
  `model_summary.tsv` фиксирует для каждой модели класс
  (`inferential`/`descriptive`/`unavailable`), метод/файл/колонку эффекта,
  единицы/оценщик, направление контраста и его источник
  (`contrast`/`two_sample_groups`/`limma_effect`/`coefficient`/
  `effect_description`), `direction_verified`, `contrast_reversed_of`
  (предупреждение `opposite_contrast_direction`), `comparability_status`,
  `significance_status`, `geneset_status`, причину недоступности. Неизвестный
  метод, необъявленный/отсутствующий/изменённый по размеру файл,
  нечисловые/дублирующиеся значения дают явный статус `unavailable` и
  предупреждение, а не тихое смешение. Descriptive-модели всегда отделены от
  инференциальных: раздельные матрицы/heatmaps/similarity/кластеры, нет
  пересечений «значимых» генов; в `gene_effect_long.tsv` есть колонка
  `model_class`; `descriptive_separated: true` в манифесте.
- **Фингерпринт сопоставимости (issue #39)**: активный
  `modern_de.manifest.json` дополнен детерминированным хешем проверяемой
  генной вселенной (`gene_universe_hash`, `gene_universe_hash_algorithm`,
  `gene_universe_size`, `gene_universe_definition`; SHA-256 через `digest`,
  явный MD5-fallback с записью алгоритма). `cross_model` извлекает из
  манифеста формулу/коэффициенты дизайна (`design_formula`,
  `design_formula_used`, `design_columns`), ковариаты/множество предикторов
  (`predictors`), членство образцов (`samples_used`, `n_samples_used`) и
  проверяемую вселенную генов; хеши считаются по отсортированным UTF-8 ID
  (C/radix-порядок, разделитель `\n` без завершающего перевода строки).
  `model_summary.tsv` дополнена колонками `design_formula*`,
  `design_coefficients`, `covariates`, `samples_used`, `n_samples_used`,
  `sample_set_hash`, `gene_universe_size/hash/source/status`,
  `design_status`, `sample_set_status`, `comparability_fingerprint`,
  `fingerprint_algorithm`, `fingerprint_status`, `fingerprint_missing`.
  Отпечаток (`rtrans_cross_model_comparability_v1`) — хеш канонического JSON
  из нормализованной формулы (`design_formula_used`, иначе
  `design_formula`, без пробелов), отсортированных `design_columns`,
  отсортированных предикторов, хеша множества образцов и хеша вселенной
  генов. При наличии `gene_universe_hash` в манифесте он сверяется с
  `gene_id` объявленной DE-таблицы; несовпадение размеров/хеша даёт явный
  `invalid`-статус, предупреждение `manifest_gene_universe_hash_mismatch`
  (или `manifest_gene_universe_mismatch`) и `NA`-отпечаток без подмены.
  Legacy/неполные манифесты без дизайна/образцов оставляют отпечаток `NA` и
  `fingerprint_status = incomplete (...)`; вселенная может быть выведена из
  объявленной DE-таблицы с явным `gene_universe_source` (не «выдуманный»
  fingerprint). Политика пар — **warn-and-retain**: пары с различающимися
  образцами, дизайном/коэффициентами, ковариатами (adjustment set) или
  вселенной генов, а также пары с неполными отпечатками помечаются в
  `similarity_{inferential,descriptive}.tsv` и `pairwise_overlap.tsv`
  (`comparable`, `comparability_status`, `comparability_details`,
  `samples_match`, `design_match`, `covariates_match`, `universe_match`) и
  предупреждениями `incomparable_model_pair`/`comparability_unknown_pairs`;
  ни одна пара не исключается молча из матриц, корреляций, кластеров или
  пересечений (для прямых сравнений можно фильтровать `comparable == TRUE`).
  `warnings.tsv`, `cross_model.html` (отдельный раздел с отпечатками,
  флагами пар, политикой и ограничениями интерпретации) и
  `cross_model.manifest.json` (`comparability.fingerprint_schema`,
  `fingerprint_algorithm`, `pair_policy = warn_and_retain`, `counts`,
  `models`, `interpretation_limits`) фиксируют контракт. Интерпретация:
  совпадение отпечатка подтверждает только совпадение записанных
  дизайна/коэффициентов, ковариат, состава образцов и проверяемой вселенной
  генов, но не направление эффекта (проверяется отдельно), метод/оценщик/
  shrinkage, мощность/значимость или отсутствие незаписанных конфаундеров.
- **Выходы (`results/cross_model/`)**: `model_summary.tsv`,
  `gene_effect_long.tsv`, `gene_effect_matrix_inferential.tsv`,
  `gene_effect_matrix_descriptive.tsv`, `geneset_nes_matrix.tsv`,
  `geneset_padj_matrix.tsv`, `significant_genes.tsv`,
  `intersection_summary.tsv` (паттерн, число моделей/генов, полный список
  генов), `pairwise_overlap.tsv` (overlap/Jaccard),
  `similarity_{inferential,descriptive}.tsv` (парные корреляции,
  `n_common_genes`, статус пары; порог `min_common_genes`),
  `similarity_matrix_*.tsv`, `cluster_models_*.tsv` (average-linkage по
  `1 - correlation`, порог `cluster_correlation_threshold`),
  `cluster_genes_inferential.tsv` (top полных по всем инференциальным моделям
  генов, `gene_cluster_k`), `warnings.tsv`, base-R PNG в `plots/` (heatmaps
  генов/генсетов, similarity, дендрограммы, barplot пересечений),
  самодостаточный `cross_model.html` (inline CSS, base64 PNG) и
  `cross_model.manifest.json` (`files`/`file_sizes`, статус, пороги, размеры
  матриц, классы, проверки направлений, предупреждения).
- **Пропуски и устойчивость**: отсутствующие манифесты/DE-таблицы/fgsea,
  `NA` в эффектах/padj, гены, отсутствующие в части моделей (остаются `NA`,
  без zero-fill), одна модель (similarity/cluster `skipped`), пустой набор
  моделей (`empty (no models configured)`), 30+ моделей (тест на 30 моделях:
  435 пар, 30 кластеров, кластеризация генов) — без падений, с явными
  статусами в манифесте/HTML/логе. При отсутствии генсетов пишутся пустые
  матрицы с заголовком и предупреждения `geneset_unavailable`/
  `geneset_matrix_empty`.
- **Пороги (`cross_model.*`)**: `padj_threshold` (0.05), `lfc_threshold` (1.0),
  `top_genes` (50), `max_intersections` (20), `min_common_genes` (10),
  `similarity_method` (`spearman`/`pearson`), `cluster_correlation_threshold`
  (0.5), `gene_cluster_k` (4); валидируются схемой и
  `config_validation.py::_validate_cross_model_config` (включая
  `steps.cross_model`).
- **Тесты**: `tests/test_cross_model.R` (R-интеграция: смешанные модели
  DESeq2/limma-voom/limma-trend + two-sample + missing manifest/DE + без fgsea,
  `NA`/отсутствующие гены, раздельные матрицы/пересечения, обратное
  направление, одна модель, пустой набор, 30 моделей; синтетические
  comparable/incomparable модели #39: одинаковые/различающиеся дизайн,
  ковариаты, образцы, генная вселенная, legacy/неполный и несогласованный
  манифесты, `NA`-отпечатки, детерминизм, флаги пар и предупреждения);
  `tests/test_cross_model_wiring.py` (Snakefile/цель/правило/помощники/план/
  контракт скрипта); обновлены `tests/test_analysis_plan.py`,
  `tests/test_check_results.py` (ожидание и scan-режим cross_model, stale/HTML),
  `tests/test_config_validation.py`, `tests/test_converter.py`; CI добавлен
  запуск `Rscript tests/test_cross_model.R`. Локально R отсутствует — R-тест и
  Snakemake dry-run нужно выполнить на сервере/CI; Python-тесты, `py_compile`,
  `check_config` выполнены локально.


## 17. P1 issue #8: Bioconductor-интеграция и численная регрессия в CI

- **Отдельный pinned Linux job**: в `.github/workflows/ci.yml` добавлен job
  `bioc-integration` (`ubuntu-24.04`, `timeout-minutes: 90`) рядом с лёгкими
  `python-tests`, `snakemake-dry-run` и `r-tests`; лёгкий R-suite не изменён.
  Job использует `mamba-org/setup-micromamba@v2` с закреплённой версией
  micromamba `2.10.0-0`, окружение `workflow/envs/rtrans-bioc-ci.yaml`
  (каналы `conda-forge`/`bioconda`/`nodefaults`, `r-base=4.5.3`,
  `bioconductor-deseq2=1.50.2`, `bioconductor-apeglm=1.32.0`,
  `bioconductor-limma=3.66.0`, `bioconductor-edger=4.8.2`, `r-wgcna=1.74`,
  `quarto=1.11.9`, `dart-sass=1.101.0`, `deno=2.9.8`, `pandoc=3.10`,
  `esbuild=0.28.1`, `r-r.utils`, `r-knitr=1.52`, `r-rmarkdown=2.32`,
  Python 3.12 и CRAN-хелперы), кэширует окружение/загрузки, чинит раскладку Quarto через
  `bin/postinstall-quarto-fix.sh "${CONDA_PREFIX}"`, печатает версии
  R/Bioc-пакетов и Quarto, запускает `tests/test_bioc_ci.py`,
  `tests/test_deseq2_shrinkage.R` (apeglm/fallback) и
  `tests/test_bioc_integration.R`. Каталог `bioc-integration-artifacts/`
  публикуется `actions/upload-artifact@v4` с `if: always()`
  (`bioc-integration-diagnostics-<run_attempt>`, retention 14 дней), поэтому
  при падении сохраняются логи, результаты, `observed_metrics.json`,
  `session_info.txt`, `baseline.json` и `failure_diagnostics.txt` с
  observed-vs-expected diff.
- **Воспроизводимый фикстур** (`tests/fixtures/bioc/`): 80 генов × 8 образцов
  (4 control / 4 treatment), детерминированный генератор
  `generate_fixture.py` (seed `20261218`); 10 генов up 4x (`G001..G010`),
  10 down 0.25x (`G011..G020`), три ко-экспрессионных блока по 20 генов для
  WGCNA, `samples.tsv`, `wgcna_groups.tsv` (Condition, Batch) и
  legacy-совместимый `legacy/CPMs.tsv`. Python-тест
  `tests/test_bioc_ci.py` проверяет целостность/воспроизводимость фикстура,
  pinned-окружение, проводку CI, baseline, helper'ы и документацию.
- **Интеграционный прогон** (`tests/test_bioc_integration.R`):
  - DESeq2 + apeglm (`step_modern_de.R`, `features: deseq2,limma_voom,limma_trend,plots`):
    прямой контраст `Condition: treatment vs control` даёт `method_label =
    "DESeq2 + apeglm"`, `requested/actual = apeglm`, `applied = true`,
    `output_file = de_deseq2_apeglm.tsv`; apeglm действительно меняет log2FC
    относительно MLE; обратный контраст `control vs treatment` использует
    тот же именованный коэффициент с `coefficient_sign = -1` и меняет знак
    эффекта. Проверяются направление (доля генов с ожидаемым знаком),
    медианы up/down log2FC, значимые гены (FDR<0.05) и подписи
    `limma_effect`/`deseq2_coefficient` для limma-voom и limma-trend.
  - limma-voom/limma-trend: колонки `logFC/padj`, эффект
    `Condition:treatment_vs_control`, численные допуски против baseline,
    согласие направлений и медиан с DESeq2 (`cross_method_abs`).
  - WGCNA (`step_wgcna.R`, `--groups wgcna_groups.tsv --counts-table counts.tsv
    --min-module-size 8`): soft power, число модулей, выбранные гены,
    eigengenes, module-trait корреляции (Condition/Batch), назначения генов,
    hub-гены, манифест и file_sizes проверяются в пределах reviewed
    threshold'ов; повторный запуск детерминирован в пределах
    `repeated_run_abs`.
  - **Чистый/повторный запуск**: перед повтором создаются stale-файл и
    stale-plot, после повтора они удалены, TSV совпадают в пределах
    `repeated_run_abs`, `check_results.py --results` проходит; отдельный
    прогон с подмножеством `features: limma_voom` удаляет DESeq2/limma-trend
    артефакты и stale-графики, манифест содержит только запрошенные features
    и `deseq2_shrinkage = null` (явный skipped-шаг, без тихой подмены).
  - **Отсутствующие входы/артефакты**: отсутствующий counts table и
    отсутствующий WGCNA groups завершаются явной ошибкой без манифеста;
    удалённый из манифеста артефакт приводит к ненулевому exit code
    `check_results.py` с сообщением о missing/changed size.
  - **Legacy parity**: тот же фикстур прогоняется modern_de по обычному пути
    и по legacy-пути с `results/CPMs.tsv` (синтетический legacy-профиль);
    проверяются `legacy_cpm_alignment` (`n_cpm_genes=80`,
    `n_missing_cpm_genes=0`, `n_extra_raw_genes_filtered=0`) и совпадение
    `de_deseq2_apeglm.tsv`/`de_limma_voom.tsv`/`de_limma_trend.tsv` в
    пределах `legacy_parity_abs`.
  - **Quarto**: `tests/bioc/write_report_params.py` пишет валидированные
    `model_report_params.json`/`summary_report_params.json` через
    `workflow/scripts/report_params.py` (включая `analysis_plan` со
    skipped-шагами `enrichplot_viz`/`legacy_de`), затем рендерятся
    `reports/model_report.qmd` и `reports/summary_report.qmd`; HTML проверяется
    на method labels (`DESeq2 + apeglm`, `limma-voom`, `limma-trend`),
    направление контраста (`Condition: treatment vs control`) и таблицу
    пропущенных шагов (`disabled_by_config`, `not_applicable_for_organism`).
- **Эталоны и обновление baseline**: `tests/reference/bioc/baseline.json`
  хранит reviewed `expected` медианы эффектов (согласованы с дизайном
  4x/0.25x), `tolerances` (`log2fc_abs=0.85`, `cross_method_abs=0.85`,
  `legacy_parity_abs=1e-6`, `repeated_run_abs=1e-8`), `thresholds` и
  `labels`. Обновление — только осознанно после ревью:
  `Rscript tests/bioc/update_baselines.R` (запускает тест с
  `--update-baselines`, переписывает observed-значения в `expected`,
  сохраняя tolerances/thresholds, обновляет `reviewed.date`); процедура,
  провенанс фикстура и разбор диагностики описаны в `tests/bioc/README.md`.
- **Локальная проверка (Windows, без R/Quarto)**: Python-тесты, `py_compile`,
  `check_config.py`, проверка YAML CI/окружения и статическая проверка
  R-скриптов выполнены; фактический прогон
  `Rscript tests/test_bioc_integration.R` и Quarto-рендеринг нужно выполнить
  на сервере/в CI (job `bioc-integration`).

## 18. P1 issue #11: бенчмарки стадий и профили ресурсов

Задача: собрать измерения перед изменением дефолтных запросов памяти/потоков
(по умолчанию `modern_de` запрашивает 16 GB независимо от нагрузки),
суммаризировать время/CPU/память/I/O/число job'ов и сравнить профили
`descriptive`, `replicated`, `many-model`. Дефолты ресурсов в этом разделе
**не изменялись** до фактических замеров на сервере.

- **Snakemake `benchmark:`**: добавлены директивы для дорогих и
  инфраструктурных правил: `analysis_plan`, `prepare`, `de`, `heatmaps`,
  `indetails`, `enrichment_{db}_{kind}`, `enrichment_topgo`, `kegg_viz`,
  `profile_{db}`, `summaries`, `annotation_resources`, `wikipathways_gmt`,
  `annotation_coverage`, `qc`, `modern_de`, `de_comparison`, `enrichplot_viz`,
  `cross_model`, `wgcna`, `report_params`, `report`, `summary_report_params`,
  `summary_report`, `run_manifest`. Сырые файлы пишутся в
  `logs/benchmarks/models/<slug>/<rule>.tsv` (per-model) и
  `logs/benchmarks/<rule>.tsv` (глобальные). `logs/` в `.gitignore` и не
  входит в `results/`, поэтому `check_results.py`, канонические манифесты и
  `results/run_manifest.json` не затрагиваются; файл перезаписывается при
  каждом запуске правила. Поддерживаются стандартные колонки Snakemake
  (`s`, `h:m:s`, `max_rss`, `max_vms`, `max_uss`, `max_pss`, `io_in`,
  `io_out`, `mean_load`, `cpu_time`) и `--benchmark-extended`
  (`job`, `rule`, `wildcards`, `threads`, ...).
- **Атрибуция CPU (issue #33)**: benchmarking `run:`-блоков в Snakemake
  измеряет долгоживущий процесс контроллера, поэтому все правила с
  `benchmark:` выполняются только во внешних процессах (`shell:`/`script:`).
  Бывшие in-process правила `analysis_plan`, `report_params`,
  `summary_report_params`, `run_manifest`, `dashboard`, `de_excel`,
  `de_excel_joint` перенесены в отдельные `workflow/scripts/rule_*.py`
  (`script:`), входы правил включают эти wrapper-скрипты; `tests/
  test_benchmarks_wiring.py` запрещает сочетание `benchmark:` и `run:`.
- **Суммаризация**: `workflow/scripts/summarize_benchmarks.py` (stdlib) читает
  `logs/benchmarks/**/*.tsv`, определяет правило/модель по пути
  (`models/<slug>/<rule>.tsv`) или extended-колонкам `rule`/`wildcards`,
  нормализует единицы (память Snakemake — MB, I/O — bytes, время — s;
  значения с суффиксом единиц конвертируются), не подменяет пропуски нулём
  (`NA` + счётчики `n_missing_*`), явно фиксирует пустые/битые/частичные
  файлы и отсутствующие колонки в `issues`/`files_detail`. Результаты в
  `logs/benchmarks/summary/`: `benchmark_jobs.tsv`, `benchmark_summary.tsv`
  (rule + model: elapsed total/mean/max/share, CPU total/mean/max, peak
  RSS/VMS/USS/PSS, I/O, mean_load, threads, job_count, n_missing_*),
  `benchmark_by_rule.tsv` (агрегация по правилу через модели, сортировка по
  elapsed — top-стадии), `benchmark_summary.html` (самодостаточный отчёт с
  карточками, таблицами, issues и действующим `resources:` из конфига) и
  `benchmark_summary.manifest.json` (`schema_version`, `kind`,
  `status` = `ok|partial|failed|empty`, `files`, `file_sizes`, `issues`,
  `files_detail`, счётчики, `resources_config`). Невозможная/неатрибутируемая
  строка (issue #33) детектируется по `threads` из extended-формата:
  `cpu_time <= elapsed * max(1, threads) * 1.25 + 0.05 s` и
  `mean_load <= threads * 100% * 1.25`; нарушение помечается
  `status=unattributable` с явной ошибкой в `issues`, исключается из
  `benchmark_summary.tsv`/`benchmark_by_rule.tsv`/HTML-итогов, а манифест
  содержит `unattributable_job_count`, `excluded_job_count`,
  `unattributable_jobs` и `attribution_policy` (статус `partial`, либо
  `failed` без валидных строк). Строки без `threads` не судятся по строгому
  лимиту потоков (многоядерный CPU > wall допустим), но экстремальные
  отношения (`cpu/wall > 32x` или `mean_load > 3200%`) также отклоняются;
  короткие job'ы, успевшие завершиться до замера Snakemake, остаются явными
  `NA`. CLI:
  `python workflow/scripts/summarize_benchmarks.py [--benchmarks-dir ...]
  [--out-dir ...] [--config ...] [--strict] [--json]`; `--strict` возвращает
  код 2 при статусе не `ok`. Правило Snakemake `benchmark_summary`
  (`workflow/rules/benchmarks.smk`, алиас `benchmarks_all`) — опциональная
  цель, **не входит в `all`** и не меняет `analysis_plan.json`/существующие
  цели, чтобы не ломать контракты #2–#8/#12–#17. Входные benchmark-файлы
  подключаются динамически (только существующие, без summary-подкаталога),
  поэтому сводка пересчитывается при появлении/изменении файлов.
- **Фикстуры и сравнение**: `benchmarks/profiles/{descriptive,replicated,many_model}.yaml`
  задают детерминированные (seed `20261218`) нагрузки:
  - `descriptive` — 2 образца (1 vs 1), 2 описательные модели
    (`Condition`, `Contrast2`), 120 генов, two-sample log2FC-only;
  - `replicated` — 8 образцов (4 control / 4 treatment), 2 инференциальные
    модели (`Condition`, сбалансированный `Batch`), 300 генов, DESeq2 +
    limma-voom/limma-trend + fgsea/GSVA/ssGSEA;
  - `many_model` — те же 8 образцов, 9 сбалансированных моделей
    (`Condition` + `Response2..Response9`), 300 генов — масштабирование по
    числу моделей.
  `benchmarks/run_fixture.py` (`generate`/`run`) создаёт временный проект
  (линкует или копирует реальные `Snakefile`, `workflow/`, `reports/`,
  пишет samples, headerless two-column counts, синтетический офлайн-кэш
  `resources/annotation_cache/bench/` с `annotation.tsv`,
  `sets/bench_sets.tsv.gz` и `annotation.manifest.json`, а также
  `config/config.yaml` с настройками custom-профиля `legacy: false`,
  `msigdb: false`, `gene_sets: [bench_sets]`, отключёнными legacy-шагами и
  `annotation_coverage`; legacy-шаги не требуют Excel и сеть не используется).
  Манифест аннотации пишется последним, чтобы `annotation_resources` считался
  актуальным; `--forceall` для фикстур не используется. `run` вызывает
  `snakemake --benchmark-extended --cores N` из каталога проекта и затем
  суммаризатор. `benchmarks/compare_fixtures.py` собирает
  `profiles_summary.tsv`, `comparison.tsv` и `comparison.md` с явными `NA` и
  статусами `missing_summary`/`missing_manifest` (отсутствующие данные не
  считаются нулём). Команды серверного прогона — в `benchmarks/README.md`,
  README и ниже.
- **Методика измерений**: запускать на `eimb2-internal` в закреплённом
  окружении `workflow/envs/rtrans.yaml` (Snakemake 9.27.2, R 4.5.3/Bioc 3.22,
  Quarto после `bin/postinstall-quarto-fix.sh`), фиксировать `--cores`,
  версии, хост, seed/профиль; для сравнения профилей использовать одинаковый
  `--cores` (например 4), отдельно проверять `--cores 1` для thread-scaling;
  каждый профиль запускать в чистом каталоге `/tmp/rtrans_bench/<profile>`,
  при необходимости повторять 3 раза и брать медиану; фиксировать холодный
  (первый) и тёплый прогоны отдельно; Synthetic-фикстуры показывают
  относительное масштабирование, а не абсолютные требования реальных данных
  (для реального проекта запускать обычный workflow с `--benchmark-extended`
  и затем `snakemake benchmarks_all --cores 1`). Единицы: elapsed/CPU — s,
  память — MB, I/O — bytes; доля (`elapsed_share_pct`) считается от суммы
  elapsed всех валидных job'ов.
- **Измеренные значения (сервер `eimb2-internal`, 2026-12-20, `--cores 4`,
  issue #33)**: снимок сохранён в `benchmarks/baselines/measured_baseline.yaml`
  (`status: measured`; Snakemake 9.27.2, R 4.5.3, Python 3.12.16,
  Quarto 1.11.9, окружение `workflow/envs/rtrans.yaml` +
  `bin/postinstall-quarto-fix.sh`); сырые артефакты, сводки и сравнение —
  `/local/klimovKA/rtrans_trials/benchmark_issue33/`
  (`comparison/profiles_summary.tsv`, `comparison/comparison.{tsv,md}`,
  `<profile>/logs/benchmarks/summary/`). Все три профиля завершились со
  статусом `ok` (0 issues, `unattributable_job_count=0`). Таблица ниже —
  фактические наблюдения (`I/O` = in/out из benchmark TSV; `Peak USS/PSS` — MB;
  `NA` — явно не измерено из-за короткого job'а):

  | Профиль | Правило (job'ов) | Elapsed (s) | CPU (s) | Peak RSS (MB) | Peak USS/PSS (MB) | I/O (in/out) | Статус |
  |---|---|---|---|---|---|---|---|
  | descriptive (всего) | 20 правил, 30 jobs | 45.35 | 32.30 | 718.40 | — | — | ok |
  | descriptive | modern_de_genesets (2) | 16.43 | 15.05 | 718.40 | 684.11 / 695.99 | 5.36 / 0 | ok |
  | descriptive | report Quarto (2) | 8.52 | 8.75 | 519.54 | 452.45 / 471.44 | 10.84 / 9.12 | ok |
  | descriptive | summary_report (1) | 3.79 | 4.18 | 388.76 | 252.71 / 284.86 | 0 / 0 | ok |
  | descriptive | analysis_plan / report_params / summary_report_params / run_manifest | 0.53 / 0.68 / 0.08 / 0.36 | NA / NA / 0.05 / 0.06 | NA / NA / 27.87 / 32.96 | — | — | ok |
  | replicated (всего) | 20 правил, 30 jobs | 82.99 | 69.62 | 866.76 | — | — | ok |
  | replicated | modern_de_genesets (2) | 22.39 | 21.26 | 866.76 | 819.90 / 838.16 | 0.05 / 0 | ok |
  | replicated | modern_de_de (2) | 14.66 | 13.65 | 795.44 | 767.80 / 777.21 | 0 / 0 | ok |
  | replicated | report Quarto (2) | 13.75 | 13.17 | 533.45 | 425.61 / 454.61 | 0.02 / 0.12 | ok |
  | replicated | enrichplot_viz (2) | 11.30 | 10.03 | 687.36 | 643.31 / 660.18 | 0 / 0 | ok |
  | many_model (всего) | 20 правил, 100 jobs | 338.93 | 293.65 | 866.70 | — | — | ok |
  | many_model | modern_de_genesets (9; ~11.2 с и ~10.5 CPU с на модель) | 100.64 | 94.61 | 866.70 | 849.84 / 853.92 | 0 / 0 | ok |
  | many_model | modern_de_de (9) / report Quarto (9) / enrichplot_viz (9) | 65.87 / 60.73 / 50.51 | 59.65 / 58.58 / 46.47 | 805.59 / 519.70 / 687.72 | — | — | ok |

  Вывод: после исправления атрибуции CPU-итоги существенно ниже прежних
  (ранее контроллерный процесс Snakemake добавлял ~74.8 с в `descriptive`:
  `run_manifest` 15.05 с CPU при 0.31 с wall, `report_params` 29.80/0.16,
  `analysis_plan` 14.92/0.07, `summary_report_params` 15.04/0.07); значения
  2026-12-18 для этих правил недействительны и заменены. На синтетических
  фикстурах доминируют стадии `modern_de_genesets` (36%/27%/30% elapsed),
  `modern_de_de` (2%/18%/19%), Quarto `report` (19%/17%/18%) и
  `enrichplot_viz` (3%/14%/15%); пиковый RSS всех профилей ≤0.87 ГБ, что
  ниже запрошенных fallback `modern_de_mem_mb=16000`/`enrichplot_mem_mb=12000`,
  однако фикстуры синтетические (120–300 генов) и не заменяют замеры на
  реальных данных. Явные `null`/`NA` CPU/памяти у коротких job'ов сохранены
  как пропуски (не ноль). Дефолты `resources:` не изменялись до реальных
  измерений и ревью. Шаблон для будущих прогонов:
  `benchmarks/baselines/measured_baseline.template.yaml`
  (`status: unmeasured`, все профили `null`).

  Команды серверного прогона (Linux, `eimb2-internal`):

  ```bash
  export PATH=/local/klimovKA/envs/rtrans/bin:$PATH
  for p in descriptive replicated many_model; do
    python benchmarks/run_fixture.py generate --profile "$p" --out-dir "/tmp/rtrans_bench/$p" --force
    python benchmarks/run_fixture.py run --profile "$p" --out-dir "/tmp/rtrans_bench/$p" --cores 4 --target all
    # опционально вручную:
    python workflow/scripts/summarize_benchmarks.py \
      --benchmarks-dir "/tmp/rtrans_bench/$p/logs/benchmarks" \
      --out-dir "/tmp/rtrans_bench/$p/logs/benchmarks/summary" \
      --config "/tmp/rtrans_bench/$p/config/config.yaml"
  done
  python benchmarks/compare_fixtures.py \
    --project descriptive=/tmp/rtrans_bench/descriptive \
    --project replicated=/tmp/rtrans_bench/replicated \
    --project many_model=/tmp/rtrans_bench/many_model \
    --out-dir /tmp/rtrans_bench/comparison
  ```
- **Дефолты ресурсов (запрошенные значения, не измерения)**:
  снимок и тест соответствия правилам — `benchmarks/resource_defaults.yaml`,
  `tests/test_benchmarks_wiring.py`; таблица продублирована в README и
  `benchmarks/README.md`. Текущие fallback'и: `de_threads=1`,
  `de_mem_mb=12000`, `modern_de_threads=1`, `modern_de_mem_mb=16000`,
  `enrichplot_mem_mb=12000`, `de_comparison_mem_mb=4000`,
  `annotation_mem_mb=16000`, `annotation_coverage_mem_mb=4000`,
  `qc_mem_mb=4000`, `cross_model_mem_mb=8000`, `wgcna_threads=4`,
  `wgcna_mem_mb=32000`, `report_mem_mb=8000`, `step_mem_mb=12000`,
  `prepare_mem_mb=16000`, `run_manifest_mem_mb=500`; литералы
  `wikipathways_gmt=2000`, `report_params`/`summary_report_params=200`,
  `analysis_plan=200`, `benchmark_summary=500`. `resources.mem_mb` из
  примера конфига не читается правилами (оставлен для совместимости; не
  использовать как лимит). Пороговые предупреждения о превышении лимитов
  намеренно не добавлены до появления измеренных baseline'ов; после
  серверных замеров можно ввести опциональные thresholds/пресеты отдельным
  issue, не меняя текущую схему.
- **Потоки и overrides**: `threads:` правила — верхний предел на job;
  фактический параллелизм — `--cores N` (и `--jobs`/cluster limits), поэтому
  `wgcna_threads: 4` действует только при `--cores >= 4`. Пользовательские
  переопределения: YAML-override через `--configfile`/`--configfiles`
  (ресурсный override сохраняет consistency-проверки базы; пример
  `config/local/resources-*.yaml`, каталог `config/local/` в `.gitignore`)
  через `--configfile`/`--configfiles` (Snakemake сливает override поверх
  базы; ресурсный override сохраняет consistency-проверки; `--config
  key=value` — только для скалярных ключей верхнего уровня, поэтому для
  вложенного `resources:` используйте YAML-override); перед запуском —
  `python bin/check_config.py config/config.yaml --configfile <override.yaml>`.
  Готовые пресеты по профилям в репозиторий не добавлялись до измерений;
  после них их можно оформить в `config/presets/` и привязать к
  задокументированным measured baseline.
- **Тесты и проверки**: `tests/test_benchmarks_wiring.py` (наличие
  `benchmark:` у всех целевых правил, пути только под `logs/benchmarks`, цель
  `benchmark_summary`/`benchmarks_all` вне `all`, snapshot дефолтов совпадает
  с fallback'ами правил, дефолты не изменены), `tests/test_summarize_benchmarks.py`
  (нормальные/alt/extended/minimal колонки, много job'ов/моделей, missing
  значения как `NA`, пустой/отсутствующий каталог, битые/частичные файлы,
  HTML-экранирование, manifest files/file_sizes/status, CLI `--config/--json/--strict`),
  `tests/test_benchmark_fixtures.py` (валидность и воспроизводимость трёх
  профилей, генерация проекта и валидация `config.yaml`/`analysis_plan`,
  headerless counts, офлайн-кэш аннотаций, аргументы Snakemake, сравнение
  профилей с явными `missing_summary`/`NA` и `unattributable_job_count`,
  шаблон baseline остаётся `unmeasured`). Для issue #33 добавлены проверки:
  запрет `run:` у правил с `benchmark:` (`test_benchmarks_wiring.py`),
  детекция невозможной атрибуции CPU/mean_load по `threads`, исключение
  таких строк из агрегатов и явные поля манифеста/HTML/CLI
  (`test_summarize_benchmarks.py`); baseline перегенерирован реальным
  серверным прогоном 2026-12-20 (`status: ok`, `unattributable_job_count=0`).
  R-код не менялся, новые R-тесты не требуются. Локально (Windows, без
  R/Snakemake) выполнены `python -m unittest discover -s tests -p "test_*.py"
  -v`, `python -m py_compile ...`, `python bin/check_config.py
  config/config.yaml`; серверные benchmark-прогоны выполнены в
  `/tmp/rtrans_issue33_bench` (копия ветки в `/tmp/rtrans_issue33_code`,
  артефакты — `/local/klimovKA/rtrans_trials/benchmark_issue33/`).

## 19. P1 issue #9: стадии `modern_de` с независимым перезапуском

- **Границы стадий и файлы.** Монолитный `step_modern_de.R` разбит на
  переиспользуемые функции/скрипты:
  - `modern_de_design` (`step_modern_de_design.R` +
    `modern_de_design_impl.R`): samples/модельный дизайн/эффект, строгая
    валидация counts, CPM (`cpm_matrix.tsv` или legacy `CPMs.tsv` alignment),
    кэш аннотации; состояние `.modern_de_stages/<slug>/design.rds`,
    манифест `modern/stages/modern_de_design.manifest.json`.
  - `modern_de_de` (`step_modern_de_de.R` + `modern_de_de_impl.R`): DESeq2 +
    apeglm/MLE, limma-voom, limma-trend и two-sample descriptive
    `de_log2fc_only.tsv`; читает только design state; состояние `de.rds` +
    `stages/modern_de_de.manifest.json`.
  - `modern_de_genesets` (`step_modern_de_genesets.R` +
    `modern_de_genesets_impl.R`): fgsea, GSVA, ssGSEA по design + DE state
    (ранжирование по каноническим DE-таблицам); состояние `genesets.rds` +
    `stages/modern_de_genesets.manifest.json` (включая `collections` и
    явные `skipped (...)` для two-sample/недоступных коллекций).
  - `modern_de_plots` (`step_modern_de_plots.R` + `modern_de_plots_impl.R`):
    volcano/MA и two-sample log2fc графики; читает только design + DE state
    (не gene sets); очищает только `modern/plots/`; состояние `plots.rds` +
    `stages/modern_de_plots.manifest.json`.
  - `modern_de` (`step_modern_de_manifest.R` + `modern_de_manifest_impl.R`):
    проверяет наличие/согласованность stage-состояний и stage-манифестов и
    пишет обратно совместимый `modern/modern_de.manifest.json` (прежние
    поля/эффекты/метки/`skipped`-статусы/`files` + блок `stages`).
  - `modern_de_shared.R` — общая stage-инфраструктура (CLI-контекст,
    state/manifest-пути/запись, проверка пакетов, очистка owned-файлов),
    `source`-ится всеми стадиями; stage-специфичные алгоритмы вынесены в
    отдельные `*_impl.R`, поэтому правка plot-кода не входит во входы
    design/DE/gene-set правил.
  - `step_modern_de.R` сохранён как монолитный backward-compatible CLI
    (исходные `--features`, `--counts-table`, `--model-spec-b64`,
    `--samples`, `--organism-profile-b64`, ...): очищает `modern/` и
    вызывает те же stage-функции in-process, выдавая те же файлы/манифест;
    это сохраняет `tests/test_modern_de.R`, `tests/test_bioc_integration.R`,
    `tests/test_deseq2_shrinkage.R` и численные baseline.
- **Snakemake DAG и зависимости.** `workflow/rules/modern_de.smk` содержит
  правила `modern_de_design`, `modern_de_de`, `modern_de_genesets`,
  `modern_de_plots`, `modern_de`; `Snakefile` — цели `modern_de_all` и
  `modern_de_design_all`/`modern_de_de_all`/`modern_de_genesets_all`/
  `modern_de_plots_all`. Каждое правило объявляет точный `script_list`
  реально `source`-имых R-хелперов/impl-файлов и upstream stage-состояния:
  design зависит от samples/counts/annotation/Prepare (для legacy), DE — от
  design state/manifest, gene sets — от design+DE+annotation, plots — от
  design+DE (без gene sets), финальный `modern_de` — от всех stage-состояний/
  манифестов и config. `modern_de_design` не зависит от фича-параметров
  `features`/`gene_sets`, поэтому смена DE-метода/plot-кода не пересчитывает
  дизайн/CPM.
- **Хелперы, legacy-код и шаблоны.** R-хелперы (`common.R`, `annotation.R`,
  `count_io.R`, `modern_de_shared.R`, stage impl) объявлены в `input`
  соответствующих правил; legacy RTrans methods
  (`legacy/RTrans_main_scripts/RTrans.methods*.R`, `legacy_method_scripts()`)
  объявлены зависимостями legacy-правил `prepare`/`de`/`model_steps`/
  `summaries`; читаемый `annotation.R` legacy RefSeq
  `<code>.Ensembl.Genes.Info.txt` (если существует) — вход design-стадии;
  `reports/model_report.qmd`/`summary_report.qmd` и хелперы
  `report_params.py`/`analysis_plan.py` объявлены во входах report-правил и
  `report_params`/`summary_report_params`.
- **План и проверка результатов.** `analysis_plan.py` регистрирует шаги
  `modern_de_design`, `modern_de_de`, `modern_de_genesets`,
  `modern_de_plots`, `modern_de` с зависимостями и результатами
  (`modern/stages/*.manifest.json`, `.modern_de_stages/<slug>/*.rds`);
  `expected_outputs.model_manifests`/`top_manifests`/`reports` не изменены
  (совместимость отчётов/`check_results --config`). `bin/check_results.py`
  при наличии `modern/stages/` проверяет все 4 stage-манифеста (step/stage/
  model/slug/status, наличие и размеры перечисленных файлов, подмножество
  финального `files`, совпадение с блоком `stages` финального манифеста) и
  остаётся совместимым со старыми манифестами без `stages/`.
- **Тесты и документация.** Python: `tests/test_modern_de_stages.py` (план,
  DAG/скрипты/шаблоны/legacy-зависимости, stage-манифесты в `check_results`),
  добавлена проверка в `tests/test_bioc_ci.py`; R:
  `tests/test_modern_de_stages.R` (паритет staged vs monolithic, two-sample,
  skipped/missing, неизменность design/DE при перезапуске plots), запуск
  добавлен в CI `r-tests`. Фикстура плана
  `tests/reference/repo_analysis_plan.json` (ранее `config/analysis_plan.json`)
  перегенерирована; README обновлён (раздел «Стадии modern_de (issue #9)»).
  Локально (Windows, без R/Snakemake) выполнены Python-тесты, `py_compile`,
  `check_config.py` и статическая проверка R; `Rscript tests/test_modern_de*.R`,
  `snakemake -n` и smoke на сервере/в CI остаются обязательными.

## 20. P1 issue #10: общий кэш валидированных raw counts (modern_de, QC, WGCNA)

- **Проблема.** Перекрывающиеся модели, QC и WGCNA повторно парсили и
  валидировали одни и те же count-файлы (при большом числе моделей это
  заметная доля времени `modern_de_design`/`qc`). Кэшируется только
  валидированная сырая матрица (гены × образцы, точные значения/порядок,
  включая результат `counts.fractional_policy: round`) и отчёт
  `counts_validation`; дизайн-зависимая фильтрация генов, CPM/нормализация,
  legacy CPM-выравнивание и аннотация остаются локальными для каждой
  модели/шага и не разделяются между моделями.
- **Ключ/фингерпринт (`workflow/scripts/count_cache.R`).** Канонический JSON
  фингерпринта хешируется SHA-256 (пакет `digest`; при его отсутствии —
  явный MD5-fallback, алгоритм входит в ключ и манифест). Компоненты:
  - `cache_schema_version`, `reader_version` (`COUNTS_CACHE_READER_VERSION`,
    `COUNT_IO_READER_VERSION`) и SHA-256 самих `count_io.R`/`count_cache.R`
    (при наличии файлов под `root`);
  - фингерпринты фактически использованных файлов для каждого образца:
    нормализованный путь, размер, mtime, content hash — с тем же разрешением
    direct-file/merged parts, что и `read_per_sample_counts_validated`
    (вынесено в общий `resolve_per_sample_sources()` в `count_io.R`);
  - упорядоченное отображение образцов (sample → direct/merged части/колонка
    `counts.table`, порядок частей и файлов), т.е. смена набора/порядка
    образцов или порядка merged-компонентов меняет ключ;
  - merge-политика (`separator`, `direct_file_over_merged_parts`),
    `fractional_policy`, counts config (`dir`/`suffix`/`table`, effective
    dir/suffix).
  Любое изменение содержимого/размера/mtime файла, sample mapping, разделителя,
  политики округления, counts config или версии/кода читателя инвалидирует
  ключ (content hash ловит даже изменение с тем же размером/mtime).
- **Хранилище и атомарность.** `resources/cache/counts/<cache_key>/` (в
  `.gitignore` через `resources/cache/`; не в canonical `results/`, поэтому
  `check_results.py`/`run_manifest` артефакты не меняются). В записи
  `matrix.rds` (несжатый RDS со списком `matrix`, `counts_validation`,
  `cache_key`, `samples`, `genes_sha256`) и `manifest.json` (полный
  `fingerprint`/`fingerprint_json`, `reader_version`, `count_io_sha256`,
  `count_cache_sha256`, `hash_algorithm`, `matrix_sha256`, `samples`,
  `n_genes`/`n_samples`, `genes_sha256`, `fractional_policy`,
  `counts_validation`, `input_files`/`input_bytes`, `created`, `tool`).
  Публикация: скрытый `.tmp-<key>-*` в том же хранилище → запись обоих файлов
  → `file.rename()` каталога в финальный `<key>`; при гонке побеждает один
  писатель, проигравший удаляет временный каталог и переиспользует готовую
  запись; `.tmp-*`/`.invalid-*` никогда не читаются как кэш.
- **Проверка и поведение при повреждении.** При загрузке проверяются ключ,
  схема, точное совпадение `fingerprint_json`, `reader_version` и hashes
  читателя, алгоритм, checksum `matrix.rds` (`matrix_sha256`), размеры,
  точный порядок/имена образцов, checksum порядка генов (`genes_sha256`) и
  наличие `counts_validation`. Режимы (`counts.cache` в схеме/валидаторе/
  конвертере и `--counts-cache`/`--no-counts-cache` в CLI):
  - `auto` (по умолчанию) — при отсутствии записи прямое чтение + публикация
    (`status: miss`); при повреждённой/неполной записи или ошибке записи —
    явный `warning()`, статус `fallback` с причиной, прямое валидированное
    чтение и попытка карантина/перепубликации (повторный вызов снова `hit`);
  - `"on"` — строгий режим: повреждённая запись или ошибка публикации
    останавливают шаг явной ошибкой (без молчаливого fallback);
  - `"off"` — прямое чтение `read_counts_validated` без чтения/записи кэша
    (`status: disabled`).
  Значения `"on"`/`"off"` в YAML рекомендуется заключать в кавычки (YAML 1.1
  трактует unquoted `on`/`off` как boolean; `common.smk`/R-нормализатор
  обрабатывают и boolean, но схема ожидает строку).
- **Интеграция.** `modern_de_design` (и монолитный `step_modern_de.R`), `qc`,
  `wgcna` вызывают `read_counts_validated_cached()`; `count_cache.R` добавлен
  в `script_list`/DAG-входы этих правил (`common.smk`, `qc.smk`,
  `modern_de.smk`, `wgcna.smk`) и в `source` stage-скриптов; правила передают
  `--counts-cache <mode>`. В манифестах (`stages/modern_de_design.manifest.json`,
  `modern_de.manifest.json`, `qc.manifest.json`, `wgcna.manifest.json`)
  добавлен блок `counts_cache` (статус `hit`/`miss`/`fallback`/`disabled`/
  `not_used`, mode, key, путь записи, reader/hash info, `published`,
  `input_files`/`input_bytes`/`cache_bytes`, размеры, `reason`), в логах —
  строка `Counts cache: ...`, в `qc_report.html` — статус кэша; legacy WGCNA
  (`CPMs.tsv`) пишет `status: not_used`. `counts_validation` и все прежние
  контракты/CPM-legacy alignment сохранены; `run_manifest.py` отражает
  fallback кэша в `fallbacks` (`counts_cache_fallback`) для modern/QC/WGCNA.
- **Прямой путь и когда он предпочтительнее.** `counts.cache: "off"` /
  `--counts-cache off` оставляет прямое валидированное чтение для
  одноразового запуска, единственного потребителя или непересекающихся
  (disjoint) моделей с уникальными samples/файлами, где fingerprint-хеширование
  и запись кэша не окупаются; общий кэш выгоден для overlapping моделей/QC/
  WGCNA с одинаковым sample mapping. При хите count-файлы повторно не
  парсятся/не валидируются (читаются только для fingerprint-хешей; для
  sha256 требуется прочитать содержимое, что дешевле fread+валидации).
- **Бенчмарк overlapping vs disjoint (issue #10).**
  `benchmarks/counts_cache_benchmark.py` генерирует детерминированные фикстуры
  (`overlapping`: все потребители делят samples/counts; `disjoint`: у каждого
  свои samples/файлы), запускает `benchmarks/counts_cache_benchmark.R` в
  отдельных R-процессах для режимов `cache` (`auto`) и `direct` (`off`) и
  измеряет wall/CPU (proc.time), I/O (`/proc/self/io`: rchar/wchar/read_bytes/
  write_bytes, на не-Linux `NA`), память (VmHWM peak RSS на Linux, иначе `NA`)
  плюс подпись матрицы для проверки идентичности значений/порядка между
  режимами. Результаты: `counts_cache_benchmark.tsv`/`counts_cache_summary.tsv`/
  `counts_cache_comparison.tsv`/`counts_cache_summary.md`/
  `counts_cache_benchmark.manifest.json` (`status` ok/partial/failed/empty,
  явные issues и `n_missing_*`; пропуски не заменяются нулём). Локально без R
  тестируются генерация/суммаризация (`tests/test_counts_cache_benchmark.py`);
  реальные R-измерения не выдумываются и запускаются на сервере/CI:
  `python benchmarks/counts_cache_benchmark.py run --out-dir /tmp/rtrans_counts_bench --consumers 9 --samples 8 --genes 300 --disjoint-samples 2`.
  Дефолты `resources:` не менялись (измерений недостаточно).
  **Серверные измерения (2026-12-18, `eimb2-internal`, R 4.5.3,
  9 потребителей × 8 образцов × 300 генов, 2 disjoint-образца):**
  `overlapping` — 8 hits / 1 miss, cache vs direct: elapsed 1.408 с vs
  1.188 с (ratio 1.19), прочитано 4.92 МБ vs 6.90 МБ (`rchar`, −28.7%),
  peak RSS 93.51 vs 93.25 МБ; `disjoint` — 0 hits / 9 misses, cache vs direct:
  elapsed 2.344 с vs 1.163 с (ratio 2.02), прочитано 9.45 МБ vs 6.68 МБ
  (ratio 1.41), peak RSS 93.52 vs 93.27 МБ; `all_matrices_equal=true` в обоих
  сценариях. Вывод: на маленьких файлах кэш снижает I/O для overlapping, но
  проигрывает по времени; для disjoint прямой путь (`counts.cache: "off"`)
  предпочтительнее. Снимок измерений —
  `benchmarks/baselines/counts_cache_measured.yaml`;
  сырые артефакты — `/local/klimovKA/rtrans_trials/counts_cache_bench/`.
- **Тесты/CI/документация.** R: `tests/test_count_cache.R` (хит/мисс,
  идентичность значений/порядка/валидации для per-sample/merged/table,
  инвалидация по содержимому/образцам/разделителю/fractional/reader/counts
  config, direct-file precedence, атомарная публикация/гонка/скрытые tmp,
  повреждённый кэш в auto/on, publish failure, bypass off); в
  `tests/test_modern_de.R`, `tests/test_modern_de_stages.R`, `tests/test_qc.R`,
  `tests/test_bioc_integration.R` добавлены проверки `counts_cache` в
  манифестах design/QC/WGCNA и изоляция кэша через `RTRANS_COUNTS_CACHE_DIR`.
  Python: `tests/test_counts_cache_wiring.py` (схема/валидация/план/правила/
  скрипты/CI/.gitignore/run_manifest/R-syntax), `tests/test_counts_cache_benchmark.py`
  (фикстуры/суммаризация/`NA`/статусы/CLI generate без R), обновлены
  `tests/test_modern_de_stages.py`, `tests/test_config_validation.py`,
  `tests/test_counts_inputs.py`. CI `r-tests` добавляет `any::digest` и
  `Rscript tests/test_count_cache.R`; в `workflow/envs/rtrans-bioc-ci.yaml`
  добавлен `r-digest`. Фикстура плана `tests/reference/repo_analysis_plan.json`
  (ранее `config/analysis_plan.json`) обновлена (`inputs.counts.cache`),
  `config/config.yaml`/схема/валидатор/конвертер — `counts.cache: auto`.
  Документация: README (раздел «Кэш валидированных raw counts (issue #10)»),
  `benchmarks/README.md`. Локально без R выполнены Python-тесты, `py_compile`,
  `check_config.py`, `snakemake -n`; R-тесты и R-бенчмарк требуют сервера/CI.

## 21. P1 issue #19: сквозной поиск по генам и карточка гена (`gene_lookup`)

- **Шаг/цель/флаг:** новый глобальный шаг `gene_lookup`
  (`workflow/rules/gene_lookup.smk`, `workflow/scripts/step_gene_lookup.py`,
  `workflow/scripts/gene_lookup.py`), цель `gene_lookup_all` включена в `all`;
  флаг `steps.gene_lookup` (по умолчанию `true`) добавлен в схему
  `workflow/schemas/config.schema.yaml`, `config_validation.py`
  (`_validate_gene_lookup_config`), конвертер `bin/rtrans-params-to-yaml.py`,
  `config/config.yaml` и фикстура плана `tests/reference/repo_analysis_plan.json`
  (ранее `config/analysis_plan.json`). План
  (`workflow/scripts/analysis_plan.py`): шаг `kind=modern`, `scope=global`,
  зависит от `modern_de` (иначе `missing_prerequisite`) и опционально от
  `annotation_resources`, `annotation_coverage`, `de_comparison`, `wgcna`;
  выходы `gene_lookup/gene_lookup.manifest.json` и
  `gene_lookup/gene_lookup.html`, top-manifest `(gene_lookup)`; `reports` и
  `run_manifest` зависят от `gene_lookup`, если он включён. При
  `steps.gene_lookup: false` — `disabled_by_config`.
- **Входы (строго manifest-declared):** активные
  `models/<slug>/modern/modern_de.manifest.json` и объявленные в них
  DE-таблицы (`de_deseq2_apeglm.tsv`/`de_deseq2_mle.tsv`,
  `de_limma_voom.tsv`, `de_limma_trend.tsv`, `de_log2fc_only.tsv`) и
  `cpm_matrix.tsv` (для legacy-организмов при отсутствии объявленного
  `cpm_matrix.tsv` допускается `results/CPMs.tsv` с явной записью источника);
  опционально `de_comparison` (`de_method_overview.tsv`,
  `de_method_pairs.tsv`, `de_sign_disagreements.tsv`), WGCNA
  (`wgcna/module_assignments.tsv`), `annotation_coverage`
  (`identifier_mapping.tsv`) и кэш
  `resources/annotation_cache/<code>/annotation.tsv`. Проверяются
  `files`/`file_sizes` активных манифестов; необъявленные/устаревшие файлы не
  читаются; отсутствие файла/таблицы/модуля — явный статус
  (`missing`/`not available`/`not in WGCNA selected genes`), без zero-fill.
  Опциональные колонки `annotation.tsv`: `aliases`/`synonyms` (разделители
  `| ; ,`) и `uniprot`; при отсутствии колонок алиасов поиск использует
  документированную нормализацию casefold/trim + компактный alphanumeric-key
  fallback.
- **Поиск/дизамбигуация:** `gene_lookup.search_genes` (Python) и
  `searchGenes` (inline JS) ищут по стабильному `gene_id` (точное/нормализованное
  сравнение, включая снятие версии Ensembl), символу, алиасам и Entrez.
  Точное совпадение `gene_id` имеет приоритет; version-suffix fallback
  (`strip_version_suffix_safe`/`stripVersionSafe`) применяется только когда
  база до `.digits` содержит цифру (например, `ENSG00000141510.9`,
  `AT1G01010.1`), поэтому кастомные числовые ID вида `Atlant.gene.10` не
  схлопываются к общему стему `Atlant.gene` и `Atlant.gene.10.1` не путается с
  `Atlant.gene.101`; compact `normalize_key` для `gene_id` не используется.
  Неоднозначные символы/алиасы
  возвращают всех кандидатов (`gene_id`, `symbol`, `biotype`, `description`,
  `match_field`, `matched_fields`) со статусом `ambiguous` и не выбирают один
  молча; неизвестный запрос — явный `not_found` (not found) с сообщением
  «No record was synthesized» (никаких выдуманных записей). Экспорт: `gene_aliases.tsv`
  (`ambiguity_count`, `is_ambiguous`). Поддерживается deep-link
  `gene_lookup.html?gene=<id>`/`?q=<query>`: запрос подставляется в поиск и
  карточка открывается сразу после декодирования данных.
- **Карточка гена (HTML + JSON + TSV):** объединяет нормализованную
  экспрессию (CPM и описательный `log2(CPM+1)` по образцам/моделям, summary
  `gene_expression_summary.tsv`, `NA` при пропусках), DE-оценки по моделям и
  методам (`gene_de.tsv`: `log2FC`, `padj`, метод, направление эффекта; для
  `two_sample_log2fc_only` — `model_class=descriptive`, `padj` явно
  `not applicable (descriptive two-sample; no p-values)`, не inferential),
  согласие методов (`gene_method_agreement.tsv` per-gene sign agreement +
  `de_comparison` pair-метрики/`de_sign_disagreements`,
  `method_agreement_overview.tsv`), WGCNA membership (`gene_wgcna.tsv`:
  `module`, `module_label`, `own_kME`; grey/absent — явно), аннотацию
  (`gene_annotations.tsv`: symbol/biotype/description/entrez/aliases) и
  `annotation_coverage`, детерминированные внешние ссылки
  (`gene_external_links.tsv`): Ensembl (по `ensembl.source/dir` профиля и
  `gene_id`), NCBI Gene (числовой Entrez), UniProt (accession или явный
  search по символу+taxid), InterPro (только при наличии UniProt accession);
  при отсутствии ID/профиля — `unavailable` с причиной. Ссылки обратно к
  моделям: относительные `models/<slug>/report/model_report.html` (если есть,
  иначе явный статус + манифест), `modern_de.manifest.json`, DE-таблицы,
  `de_comparison.html`; переходы previous/next gene и между кандидатами.
- **HTML/доступность/offline:** `gene_lookup.html` —
  самодостаточный offline-документ: inline CSS/JS, без CDN/внешних
  скриптов/стилей; ARIA (`role="combobox"`, `role="listbox"`,
  `aria-autocomplete`, `aria-expanded`, `aria-controls`,
  `aria-activedescendant`, `aria-live`), клавиатурная навигация
  ArrowUp/ArrowDown/Enter/Escape, фильтры по модели/наличию DE, экспорт
  кандидатов TSV и гена JSON (Blob), `<noscript>` + предрендеренная
  `static-gene-table` (первые N генов с явной пометкой об усечении, полный
  список — `gene_index.tsv`). Sample-level CPM/log2CPM встраивается в HTML/JSON
  в пределах бюджета `DEFAULT_MAX_EMBEDDED_EXPRESSION_VALUES = 500000`
  значений; при превышении — summary-статистика остаётся, а sample-level
  значения доступны в исходной CPM-матрице с явной пометкой
  `sample_level_embedded=false` и причиной в манифесте/JSON/HTML. Sample-level
  таблица в карточке интерактивная: сортировка по `sample`/`CPM`/`log2(CPM+1)`
  (числовые колонки, NA последними), фильтр по образцу/значению и сброс.
- **Компактность данных и offline-embedding:** встроенный JSON в
  `gene_lookup.html` кодируется как `gzip+base64` в
  `<script type="application/octet-stream" id="gene-lookup-data"
  data-encoding="gzip+base64">` и асинхронно распаковывается через
  `DecompressionStream("gzip")` (при отсутствии API — явное сообщение об
  ошибке, не молчаливый сбой); `gene_lookup_data.json` пишется компактным
  JSON (`separators=(",",":")`). Повторяющиеся метаданные не дублируются в
  каждой gene-model записи: `samples`/`source_file`/`source_url`/`source_type`
  остаются в `models[].expression`, а `method_label`/`estimate`/`source_file`/
  `source_url`/`effect_column`/`padj_column` — в `models[].de_methods`;
  `models[].comparison.disagreements` не дублирует per-gene данные.
  На реальном прогоне 37176 генов/13 моделей это уменьшило `gene_lookup.html`
  с ~1.21 ГБ до ~51 МБ, а `gene_lookup_data.json` с ~2.05 ГБ до ~366 МБ.
- **Выходы (`results/gene_lookup/`):** `gene_lookup.html`,
  `gene_lookup.manifest.json` (`files`/`file_sizes`/`status`/`source_files`/
  `warnings`/`model_status`/`expression_embedding`), `gene_lookup_data.json`,
  `gene_index.tsv`, `gene_aliases.tsv`, `gene_annotations.tsv`,
  `gene_de.tsv`, `gene_method_agreement.tsv`,
  `method_agreement_overview.tsv`, `gene_model_status.tsv`,
  `de_method_status.tsv`, `gene_expression_summary.tsv`, `gene_wgcna.tsv`,
  `gene_external_links.tsv`. `bin/check_results.py` проверяет manifest/HTML в
  `--config` и scan-режиме (stale/размеры); сводный отчёт
  `reports/summary_report.qmd` ссылается на `../gene_lookup/gene_lookup.html`;
  `workflow/rules/benchmarks.smk`-конвенция: benchmark-файл
  `logs/benchmarks/gene_lookup.tsv` (таблица в `benchmarks/README.md`).
- **Тесты:** Python `tests/test_gene_lookup.py` — синтетический
  мультимодельный фикстур (inferential с тремя методами + `de_comparison`,
  descriptive two-sample, missing DE table, missing manifest, duplicate
  symbol/алиасы, missing/present WGCNA, optional annotations/uniprot) и
  проверки нормализации/поиска (ID, symbol, alias, Entrez, version,
  ambiguous/disambiguation, not_found/empty), объединения данных, внешних
  ссылок (available/unavailable/кастомный организм), ссылок на модели,
  явных статусов descriptive/NA/missing, HTML (offline без `<script src>`/
  `<link>`, ARIA, keyboard-обработчики, `<noscript>`/static fallback,
  встроенный JSON), `gene_lookup.manifest.json` (`files`/`file_sizes`),
  `bin/check_results.py` (`--config`/scan/stale/changed size), бюджета
  встраивания экспрессии и производительности (300 генов × 3 модели);
  `tests/test_gene_lookup_wiring.py` — Snakefile/цель/общие хелперы/план/
  зависимости/skip-reasons/снимок плана/схема/валидация/конвертер/отчёты/
  check_results/документация. Обновлены `tests/test_analysis_plan.py`,
  `tests/test_check_results.py`, `tests/test_benchmarks_wiring.py`.
  Локально R/Quarto не требуются; на сервере/CI проверить открытие
  `gene_lookup.html` из `file://`, реальные Ensembl/NCBI/UniProt/InterPro
  ссылки на реальных данных и many-model прогон.

## 22. P1 issue #20: сравнение запусков (`rtrans compare`)

- **CLI (`bin/rtrans`, `bin/rtrans.py`, `workflow/scripts/compare_runs.py`).**
  `rtrans compare RUN_A RUN_B` (также `python bin/rtrans.py compare ...` /
  `python bin/rtrans compare ...`) сравнивает два запуска #12 и объясняет
  изменения результатов при миграции ПО/входов/аннотаций/дизайна.
  `bin/rtrans` — исполняемый POSIX-лаунчер с shebang (режим `100755` в git),
  загружающий `bin/rtrans.py`; на Windows используется `python bin/rtrans.py`.
  Запуски задаются как архивы `results/runs/<run_id>/`, results-каталоги с
  `run_manifest.json`, путь к `run_manifest.json` или `run_id` под
  `--results`/`--results-a`/`--results-b` (`active`/`latest`). Results-root
  по умолчанию выводится из структуры пути (`<results>/runs/<id>` /
  `<results>/run_manifest.json`) или задаётся явно. `--project-root(-a/-b)`
  задаёт корень проекта для чтения относительной таблицы `samples` (по
  умолчанию `results_root.parent` при наличии маркеров
  `Snakefile`/`workflow`/`config` или файла samples).
- **Строгая проверка артефактов.** Архивы #12 не содержат таблиц
  результатов; таблицы читаются из results-root каждого запуска и только если
  файл перечислен в `artifacts.files` манифеста и его размер/SHA-256 на диске
  совпадают с записанными. Иначе фиксируется явный статус (`missing`,
  `size_changed`, `same_size_modified`, `not_recorded`, `read_error`) и
  соответствующее сравнение эффектов становится `unavailable`/`error` (общий
  статус `incompatible`); никакого молчаливого чтения изменённых/посторонних
  файлов. On-disk целостность каждого запуска (`ok`, `checked`, `unchanged`,
  `missing_count`, `size_changed_count`, `same_size_modified_count`,
  `problems`, `unverified_paths`) и сравнение записанных артефактов
  (`added_in_b`/`removed_from_a`/`changed` с различением `size_changed` и
  `content_changed_same_size`) входят в отчёт.
- **Сравнение метаданных.** `config`: deep diff `resolved_config` (пути/
  added/removed/changed), SHA-256 и пересчёт содержимого, `config_sources`;
  `samples`: input snapshot (`role`/`path`/`exists`/`size`/`sha256`) и состав
  таблицы образцов (колонки/строки sample ID/изменённые ячейки, дубликаты и
  недоступность — явно); `inputs`: все `inputs.files` (машинно-зависимый
  `configured_path` не считается семантическим изменением); `design`: модели
  по `slug` added/removed, поля активного `modern_de.manifest.json`
  (formula/reference_levels/design_columns/contrast/coefficient/limma_effect/
  effect_description/method/features/samples_used/...), доступные методы,
  `analysis_plan` (sha256/enabled_steps/skip_reasons/model_manifests/
  top_manifests/reports); `software`: git (SHA/ветка/dirty/worktree/
  unavailable), environment lock (путь/sha/размер/content hash; run-specific
  `archived_snapshot` исключён), runtime Python/R, пакеты Python/R, workflow
  code (sha/файлы), `annotation_versions` (deep diff), `experiment_fingerprint`
  и компоненты (справочно; семантический статус определяется явными
  секциями, т.к. fingerprint включает `configured_path` через
  `inputs_sha256`); `resources`: `resolved_config.resources`, системные
  параметры, `analysis_plan.resources` из архивного снимка (SHA-256 снимка
  сверяется с `analysis_plan.sha256`, иначе явно `unavailable`), WikiPathways/
  profile sources; `warnings`: warnings/fallbacks multiset,
  `warnings_by_code`, `skip_reasons`, `validation`; `timings`: elapsed по
  `started_at`/`completed_at`, `manifest_generation_seconds`, правила
  Snakemake из `.snakemake/metadata` (delta/ratio, faster/slower/new/removed,
  job counts; `available=false` с причиной). Тайминги — наблюдения и сами по
  себе не меняют статус `identical`/`changed`.
- **Сопоставление эффектов и несовместимости.** Сравниваются только пары с
  одинаковым `slug` модели и одинаковым `method_key` (`deseq2_apeglm`,
  `deseq2_mle`, `limma_voom`, `limma_trend`, `two_sample_log2fc_only`);
  отсутствие модели/метода в одном запуске — `models_only_*`/`only_in_a`/
  `only_in_b` (изменение, не блокирующая несовместимость). Смена estimator
  внутри семейства (`apeglm`↔`MLE`, `limma-voom`↔`limma-trend`) —
  `method_changed_within_family`; смена режима — `method_mode_changed`. Перед
  сравнением проверяются organism, method mode, `effect_description`,
  contrast/`deseq2_contrast` (нормализация и внутренняя согласованность
  contrast↔deseq2_contrast↔limma_effect), coefficient/`deseq2_coefficient`,
  `coefficient_sign`, `deseq2_shrinkage` (actual/applied/fallback), design
  formula/`reference_levels`/`design_columns`, `two_sample_groups`, выбор
  таблицы/estimate_type/is_shrunken/unit (log2FC). Расхождение =>
  `status: incompatible`, явные `incompatibility_reasons`, `tables: null`
  (корреляции и gained/lost не считаются). Различие `samples_used` —
  неблокирующее предупреждение `samples_used_changed`. Для совместимых пар:
  точное выравнивание по `gene_id` (дубликаты/пустые ID — явная ошибка
  таблицы), Pearson/Spearman по shared finite log2FC (>=3 гена и ненулевая
  дисперсия/ранговая дисперсия, иначе `null` + статус/причина), знаки
  (agreement/disagreement/zero/thresholded), изменения оценок
  (`n_lfc_changed`, `n_padj_changed`, max/mean abs diff,
  `estimates_identical`), gained/lost/retained significant по явным порогам
  (`padj < padj_cutoff AND |log2FC| >= lfc_cutoff`),
  `both_significant_opposite_direction`; гены только в одном запуске
  перечисляются отдельно (`genes_only_*`, `significant_genes_only_in_*`) и не
  смешиваются с matched gained/lost; частичное несовпадение набора генов —
  `partial_gene_set`, нулевое пересечение — `no_shared_genes` incompatible.
  Пороги: `--padj-cutoff`/`--lfc-cutoff`, иначе одинаковые значения
  `de_comparison` обоих запусков, иначе дефолты `0.05`/`1.0` с явной
  пометкой `default_config_mismatch`/notes. Descriptive two-sample
  (`two_sample_log2fc_only`, `de_log2fc_only.tsv`): только оценки log2FC,
  `significance.available=false`, significance counts/гены = `null` с
  причиной, пороговые counts — `descriptive_threshold_only` (не
  статистическая значимость). Legacy `models/<slug>/de/de.manifest.json`
  обнаруживаются и перечисляются в `effects.legacy_not_compared` с
  `compared: false` (не сравниваются молча).
- **Экспорт.** В `--out-dir` (по умолчанию `compare_<runA>_vs_<runB>/`;
  `--overwrite` для непустого каталога) пишутся `compare_report.json`
  (`schema_version: 1`, `kind: rtrans_run_comparison`, status/summary/
  thresholds/runs/differences/effects/incompatibilities/
  unavailable_comparisons/limitations), `metadata_diff.tsv`,
  `effect_comparisons.tsv`, `effect_gene_changes.tsv` (per-gene
  presence/category/lfc/padj/significance/porog, `NA` для отсутствующих
  значений), самодостаточный offline `compare_report.html` (inline CSS, без
  CDN/скриптов/внешних URL; секции summary/config/samples/inputs/design/
  software/resources/timings/artifacts/warnings/effects/incompatibilities/
  limitations; большие таблицы явно ограничены с указанием полного файла) и
  `compare_manifest.json` (`kind: rtrans_run_comparison_export`, `status`,
  `runs`, `thresholds`, `files`, `file_sizes`, `file_sha256`, `summary`).
  Статусы: `identical` (нет семантических различий; тайминги могут отличаться
  и отражаются в `timing_changed`), `changed`, `incompatible` (несовместимые/
  недоступные/ошибочные сравнения, проблемы целостности артефактов или
  несогласованность манифеста). Коды возврата: `0` — совместимо/
  `identical`/`changed`; `2` — `incompatible` (`--allow-incompatible` даёт
  `0`, статус в отчёте остаётся `incompatible`); `1` — ошибка использования/
  IO/валидации манифеста. `--json` печатает машиночитаемую сводку.
- **Тесты и проверки.** `tests/test_compare_runs.py`: unit (deep diff,
  Pearson/Spearman и краевые случаи, пороги/источники/несовместимость
  конфигов), synthetic-запуски через `write_run_manifest` (identical;
  changed с config/samples/inputs/design/software/resources/artifacts/
  warnings/timings/эффектами; descriptive two-sample без p-values; добавленные
  модели/методы; несовместимые contrast/estimator/organism/mode; нарушение
  целостности same-size modification + missing; legacy), CLI subprocess
  (`bin/rtrans.py` и `bin/rtrans`, `--results-a/b`/run_id, `--json`,
  `--overwrite`, коды 0/1/2, экспорт/манифест/TSV/HTML offline, ошибки
  манифеста/пути/аргументов) и `check_config.py`. Python-only, R/Quarto не
  требуются; локально выполняются `python -m unittest ...`, `py_compile`,
  `python bin/check_config.py config/config.yaml`, `git diff --check`.

## 23. P1 issue #21: публикационные материалы из манифестов (`publication`)

- **Шаг и цель.** Добавлен глобальный organism-independent шаг `publication`
  (`steps.publication`, default `true`; цель `publication_all`, включён в
  `all`/`analysis_plan.json`/`check_results`). Правило
  `workflow/rules/publication.smk` вызывает
  `workflow/scripts/publication.py`; скрипт `workflow/scripts/publication_docx.py`
  пишет DOCX на stdlib. Публикация зависит от включённых манифестов стадий,
  отчётов и (если включён) `run_manifest.json`, поэтому использует свежие
  версии/тайминги/fallback-и; `results/publication/` — производный пакет после
  провенанса, исключён из artifacts `run_manifest` и проверяется собственным
  `publication.manifest.json` через `check_results.py` (включая scan-режим и
  stale-файлы).
- **Выходы (`results/publication/`).** `methods.md` (редактируемый Methods:
  организм/профиль, выборка/группы, модели/дизайн/референс-уровни, реально
  выполненные DE/geneset/QC/annotation/WGCNA/cross-model/de_comparison/
  enrichplot, пороги, ресурсы, версии, отдельные разделы fallback-ов и
  «Skipped or not performed analyses»), `methods.docx` (то же содержание:
  заголовки/параграфы/списки/таблицы, валидный OOXML-zip),
  `software_versions.tsv` (`component/role/version/source/status/detail`,
  значения только из `run_manifest`/environment lock, отсутствие — явный
  `not_recorded`/`not_available`), `references.bib` (BibTeX только реально
  использованных методов/инструментов), `supplementary_tables/` (`samples.tsv`,
  `sample_groups.tsv`, `models_design.tsv`, `de_methods.tsv`,
  `de_comparison.tsv`, `qc_summary.tsv`, `resources_timings.tsv`,
  `skipped_fallbacks.tsv`; пропуски — явные статусы/`NA`, не нули) и
  `publication.manifest.json` (`files`/`file_sizes`/`status`/`inputs` SHA-256/
  `facts`).
- **Точность.** Манифесты отключённых/пропущенных шагов не читаются (stale не
  кредитуется); методы определяются по фактическим файлам/полям манифеста, а не
  по списку `features`; two-sample log2FC-only режим явно описательный (без
  p-values, без кредита DESeq2/limma/fgsea/GSVA); DESeq2 MLE-fallback не
  кредитует `apeglm` в references/software; неиспользованные методы/пакеты не
  попадают в `references.bib`/`software_versions.tsv` и не описываются как
  выполненные (только отдельный skipped-раздел). Annotation/counts-cache
  fallback-и, skipped-коллекции, ORA-статусы и пропущенные манифесты пишутся
  явно.
- **Интеграция и тесты.** Обновлены `analysis_plan.py` (`PUBLICATION_STEP_OUTPUTS`,
  флаг/зависимости/top_manifests), `common.smk` (`publication_targets/inputs`,
  фильтр publication из входов `run_manifest`), `Snakefile`
  (`publication.smk`/`publication_all`), схема `config.schema.yaml`,
  `config_validation.py` (`steps.publication`), конвертер, `config/config.yaml`,
  фикстура плана `tests/reference/repo_analysis_plan.json` (ранее
  `config/analysis_plan.json`), `bin/check_results.py`,
  `benchmarks/resource_defaults.yaml`. Тесты `tests/test_publication.py`:
  полный стек с fallback/descriptive/skipped, проверка DOCX/BibTeX/TSV/manifest
  и `check_results`; сценарии disabled/missing/partial без кредита
  неиспользованных методов; описательная two-sample модель; схема/валидатор/
  конвертер/план/CLI. Локально (Windows, без R/Quarto) пройдены все Python-тесты,
  `py_compile`, `check_config.py`, `snakemake -n modern_de_all`; полный `-n`
  на Windows упирается в существующее смешение `/`/`\` путей в legacy/DAG
  (не связано с publication; проверяется на Linux/CI).

## 24. P1 issue #18: офлайн-интерактивный дашборд результатов (`dashboard`)

- **Проблема/цель.** Большие отчёты RTrans нужно делать доступными для поиска и
  исследования без запущенного R/Quarto-сервера (и без сети/CDN): таблицы с
  поиском/фильтрацией/сортировкой/экспортом, связанный выбор модели и DE-метода,
  интерактивные volcano-графики и zoomable heatmap с аннотациями, при этом
  сохраняются строгие контракты манифестов, разделение descriptive two-sample и
  inferential моделей, явное отображение `NA`/missing/skipped и fallback'и без JS.
- **Правило/шаг.** `workflow/rules/dashboard.smk` (Python через внешний
  `script:`-wrapper `workflow/scripts/rule_dashboard.py`, без R/Quarto,
  `threads: 1`, `resources.dashboard_mem_mb` = 2000, benchmark
  `logs/benchmarks/dashboard.tsv`, log `logs/dashboard.log`);
  `workflow/scripts/dashboard.py` — генератор, `workflow/scripts/dashboard_template.html`
  — self-contained HTML/CSS/JS-шаблон. Цель `dashboard_all` добавлена в `all`,
  `steps.dashboard` (default `true`) — в схему
  (`workflow/schemas/config.schema.yaml`), `config_validation.py`
  (`_validate_dashboard_config`, `dashboard_config` check), конвертер
  (`bin/rtrans-params-to-yaml.py` пишет `steps.dashboard: true` и дефолты
  `dashboard:`) и `config/config.yaml`. Секция `dashboard:` (все поля
  необязательны, значения по умолчанию): `padj_threshold` 0.05,
  `lfc_threshold` 1.0, `max_volcano_points` 1500, `max_heatmap_genes` 40,
  `max_geneset_heatmap_rows` 40, `max_table_rows` 3000; валидируются
  положительность/диапазоны/целочисленность.
- **План и DAG.** `analysis_plan.py`: шаг `dashboard` (kind `reports`, scope
  `global`) зависит от включённых шагов, чьи объявленные выходы читает
  (`modern_de`, `de_comparison`, `enrichplot_viz`, `qc`, `cross_model`,
  `annotation_coverage`, `wgcna`, `summaries`); входы — `config/config.yaml`,
  samples, `dashboard.py`/`dashboard_template.html` и активные манифесты
  (`models/<slug>/{modern,de_comparison,enrichplot}` + глобальные). `modern_de`
  не является обязательным: при отключённых шагах дашборд всё равно строится и
  показывает явные статусы. `steps.dashboard: false` → `disabled_by_config`,
  пустые outputs. Выходы в `expected_outputs`: `dashboard/dashboard.{manifest.json,html,data.json}`,
  top manifest `(dashboard)`; `run_manifest` зависит от `dashboard` и включает его
  артефакты; `common.smk`: `dashboard_targets()`, `dashboard_inputs()`,
  `dashboard_config()`, `pipeline_output_targets()` включает
  `dashboard_targets()`. Фикстура плана
  `tests/reference/repo_analysis_plan.json` (ранее `config/analysis_plan.json`)
  перегенерирована.
- **Контракт входов (только declared/active).** Генератор не сканирует каталоги:
  читает манифесты по путям из плана, проверяет `step`/`slug`/`model` (stale/чужой
  манифест отклоняется с issue) и `files`/`file_sizes` (небезопасные пути и
  несовпадение размера — явная ошибка, файл не читается). Из манифестов читаются
  только объявленные TSV: DE-таблицы (`de_deseq2_apeglm.tsv`, `de_deseq2_mle.tsv`,
  `de_limma_voom.tsv`, `de_limma_trend.tsv`, `de_log2fc_only.tsv`), `cpm_matrix.tsv`,
  генсеты (`fgsea_*.tsv`/`gsva_*.tsv`/`ssgsea_*.tsv` + статусы `collections`),
  `de_comparison`/`enrichplot` таблицы, глобальные `qc`, `cross_model`,
  `annotation_coverage`, `wgcna` (для legacy `summaries` — только статус/счётчик
  файлов). `NA`/`NaN`/пустые значения → `null` (никогда не 0); отсутствующие,
  пропущенные манифесты/таблицы, `not_run`/`not_declared`/`not_produced`/
  `not_applicable`/`skipped`/`schema_error`/`size_mismatch` фиксируются в
  `models[].methods[]`, `overview.issues`, `dashboard.manifest.json` и логе.
  Descriptive two-sample (`method=two_sample_log2fc_only` или
  `de_log2fc_only.tsv`) помечается классом `descriptive`: inferential-методы
  `not_applicable`, `padj` остаётся `null`, `volcano.available=false` с явной
  причиной; inferential не смешивается с descriptive и в data, и в heatmap.
  DESeq2-пара apeglm/MLE трактуется как один вывод (второй файл — `not_produced`,
  без ложного warning). Fallback'и DESeq2 shrinkage/counts cache и QC/cross_model
  warnings отражаются как предупреждения.
- **Выходы (`results/dashboard/`).** `dashboard.html` — самодостаточная страница
  (inline CSS/JS/JSON; нет `http(s)`, CDN, внешних шрифтов/скриптов/картинок,
  работает из `file://`): поиск/фильтр по колонке/сортировка/пагинация/экспорт
  CSV/TSV (client-side `Blob`+`download` только отфильтрованных строк) для таблиц
  моделей, DE, генсетов, de_comparison, QC, cross_model, annotation_coverage,
  WGCNA; select модели/метода связан с DE-таблицей, volcano и heatmap; canvas
  volcano с порогами padj/|log2FC|, подписями, hover-тултипом, zoom/pan
  (колесо/перетаскивание/кнопки/клавиатура: стрелки, `+`/`-`/`0`/`Home`, `Escape`)
  и явным отсутствием для descriptive; zoomable canvas heatmap выбранной
  модели/метода (log2(CPM+1) из объявленного `cpm_matrix.tsv`, топ-гены метода,
  аннотации log2FC/padj и метаданных образцов, NA-клетки серые, выбор клетки
  стрелками, Shift+стрелки — пан, `+`/`-`/`0`, `Escape`, доступная таблица
  значений и `<details>`) и отдельные zoomable heatmap-матрицы `cross_model`
  (`gene_effect_matrix_inferential.tsv`, `gene_effect_matrix_descriptive.tsv`,
  `geneset_nes_matrix.tsv`) с аннотациями класса/метода модели из
  `model_summary.tsv`; относительные ссылки на Quarto/HTML-отчёты. Доступность:
  skip-link, нативные контролы, `tabindex="0"`, `role="img"`, `aria-label`/
  `aria-describedby`, `aria-live`/`role="status"`, `aria-sort`, focus-visible,
  обработчики `keydown`. Статический fallback: предрендеренный
  `#static-fallback` (ограниченные таблицы моделей/статусов методов/превью
  DE/QC/cross-model/шаги/ссылки) остаётся видимым без JS; `<noscript>` скрывает
  `.interactive-only`; при успешной инициализации JS скрывает fallback.
- **Ограничение размера.** `data_caps` и явные метаданные: таблицы —
  `total_rows`/`shown_rows`/`truncated`/`selection` (`first_rows_in_file_order`
  при усечении); `TableView` при усечении явно сообщает, что поиск/фильтр/
  сортировка применяются только к загруженным строкам, и направляет в
  «Глобальный поиск генов»; при поиске приоритет у точных совпадений, затем
  префиксов и подстрок (с безопасным version-suffix сопоставлением), при
  явной сортировке — сортировка по выбранной колонке. Volcano — детерминированный равномерный шаг по загруженным
  строкам (`strategy: deterministic_even_stride_over_loaded_rows`,
  `total_points`/`shown_points`/`truncated`, счётчики помечают scope
  `loaded_rows` при усечённой таблице); per-model heatmap — топ-
  `max_heatmap_genes` генов на метод (объединение по методам), отсутствующие в
  `cpm_matrix.tsv` гены остаются `null` и попадают в `missing_cpm_genes`;
  cross_model heatmap — топ-строки по max |value| (`max_heatmap_genes`/
  `max_geneset_heatmap_rows`), `total_rows`/`shown_rows`/`truncated`.
  `data.gene_search` — компактный индекс `[gene_id, symbol, [model_indices]]`
  по **всем** строкам объявленных DE-таблиц (собирается при чтении файлов даже
  за пределами `max_table_rows`), с явным статусом/числом таблиц; глобальный
  поиск в HTML показывает точные совпадения первыми, а при их отсутствии
  предлагает проверить запрос в `gene_lookup.html?gene=...`. Таблица значений
  heatmap (`row`, `col`, `log2(CPM + 1)`) использует тот же `TableView`
  (поиск, фильтр по колонке, сортировка по числовому значению, пагинация,
  экспорт CSV/TSV) через `setExternalTable` и не сбрасывает состояние при
  zoom/выборе клетки.
  `dashboard_data.json` — компактный JSON (одни и те же данные, что встроены в
  HTML); `dashboard.manifest.json` — `step`, `created`, `status`
  (`ok`/`partial`/`empty`), `files`/`file_sizes` (реальные байты после записи),
  `options`, `data_caps`, `n_models`/классы, `model_statuses`,
  `section_statuses`, `inputs`, `issues`, `caveats`.
- **Интеграция проверок/отчётов.** `bin/check_results.py`: `--config` ожидает
  `dashboard/dashboard.manifest.json` по плану (top manifest `(dashboard)`),
  проверяет объявленные файлы/размеры, отсутствие stale-файлов и непустой
  `dashboard.html`; scan-режим проверяет `results/dashboard/`. `reports/summary_report.qmd`
  содержит относительные ссылки `../dashboard/dashboard.html` и
  `dashboard_data.json` (с оговоркой про `steps.dashboard: false`). В
  `benchmarks/resource_defaults.yaml`, `benchmarks/README.md` и
  `summarize_benchmarks.rule_category` (`dashboard` → `reports`) добавлен
  dashboard.
- **Тесты и проверки.** `tests/test_dashboard.py`: план/снимок/проводка
  Snakefile–common–rules–summary, схема/валидация/конвертер, `check_results`
  (config/scan/stale/changed size/missing manifest/`steps.dashboard:false`),
  смешанный фикстур (inferential + descriptive + skipped + missing), явные
  статусы/`NA`/без zero-fill, DESeq2 sibling, volcano counts/points, heatmap
  log2(CPM+1) и missing genes, genesets/de_comparison/QC/cross_model таблицы и
  heatmap-матрицы с аннотациями, offline-инварианты (нет `http(s)`/внешних
  ресурсов), контролы поиска/фильтра/сортировки/экспорта, связанный выбор,
  keyboard/ARIA, `<noscript>`/статические таблицы, равенство встроенного JSON и
  `dashboard_data.json`, `node --check` JS при наличии node, исполняемая
  node-проверка exact-first/version-safe поиска и сортировки `TableView`,
  глобальный gene-index за пределами cap таблицы, heatmap values view,
  явные caps/truncation, фикстур 50 моделей (время генерации < 20 с и ограниченные размеры
  HTML/JSON). В `tests/test_gene_lookup.py` дополнительно проверяются
  числовые кастомные ID (`Atlant.gene.1/.10/.101`), version-safe
  сопоставление, компактный JSON без дублирования метаданных, gzip+base64
  распаковка встроенных данных, deep-link `?gene=` и sortable/filterable
  sample-expression таблица. Обновлены `tests/test_analysis_plan.py`,
  `tests/test_check_results.py`, `tests/test_run_manifest.py`,
  `tests/test_benchmarks_wiring.py`, `tests/test_summarize_benchmarks.py`.
  Локально выполнены Python-тесты (165), `py_compile`, `check_config.py`,
  Snakemake dry-run; открытие `file://` в браузере, keyboard/zoom-проверка и
  визуальная приёмка требуют браузера/сервера, R/Quarto для дашборда не нужны.
  Локальный dry-run `modern_de_all` проходит; `dashboard_all`/полный `-n` на
  Windows останавливается на существующих правилах из-за разделителей путей
  Snakemake 9 (не связано с dashboard; проверяется в Linux CI `snakemake-dry-run`).

## 25. P1 issue #27: Excel-книги DE и профилей экспрессии (`de_excel`)

- **Правило/шаг**: `workflow/rules/de_excel.smk` (правила `de_excel` и
  `de_excel_joint`), `workflow/scripts/step_de_excel.py` (CLI/rule-точка входа)
  и `workflow/scripts/de_excel.py` (логика на чистом Python + xlsxwriter, без
  R-зависимости). Цели `de_excel_all`/`de_excel_joint_all` включены в `all`;
  `steps.de_excel` (по умолчанию `true`) добавлен в схему
  `workflow/schemas/config.schema.yaml`, `config_validation.py`
  (`_validate_de_excel_config`, независимо от jsonschema),
  `bin/rtrans-params-to-yaml.py` и `config/config.yaml`. Секция `de_excel:`
  задаёт `top_n` (по умолчанию `[5000, 1000, 100, 50]`), `padj_threshold`
  (0.05), `lfc_threshold` (1.0), `max_genes`, `max_models` и
  `max_formatted_cells` (35000); неизвестные ключи/неверные типы отклоняются.
- **План и DAG**: `workflow/scripts/analysis_plan.py` регистрирует шаг
  `de_excel` (kind `modern`, scope `per_model`, `depends_on: ["modern_de"]`),
  outputs `models/<slug>/de_excel/de_excel.xlsx|de_excel.manifest.json` и
  `de_excel/de_excel.xlsx|de_excel.manifest.json`, per-model manifest
  `de_excel`, top manifest `(de_excel)` и `inputs.de_excel`; при
  `steps.modern_de: false` — `missing_prerequisite`, при
  `steps.de_excel: false` — `disabled_by_config`. `common.smk`:
  `de_excel_config_b64()`, `de_excel_targets()`, `de_excel_joint_targets()`,
  `de_excel_inputs()`, `de_excel_joint_inputs()` (активные
  `modern_de.manifest.json` всех моделей, config/samples/plan; для legacy
  организмов — явные `CPMs.tsv`/`prepare.manifest.json`). `pipeline_output_targets`
  и `run_manifest` включают `de_excel`; `reports` зависит от `de_excel` и
  получает per-model/joint манифесты. Фикстура плана
  `tests/reference/repo_analysis_plan.json` (ранее `config/analysis_plan.json`)
  обновлена.
- **Активные входы и научная корректность**: читаются только активные
  `modern/modern_de.manifest.json` и объявленные в них файлы (с проверкой
  `files`/`file_sizes`, без сканирования устаревших каталогов). Явные `NA`
  вместо нулей; `log2CPM = log2(CPM)` при `CPM > 0`, иначе явный `NA` (без
  pseudocount/zero-fill). Per-model книга: `Summary` (дизайн/формула,
  коэффициент/контраст, референсные уровни, направление/знак коэффициента,
  пороги, `counts_validation`, `counts_cache`, skipped/fallbacks, provenance),
  `Methods`, отдельные листы `DE_DESeq2_apeglm`/`DE_DESeq2_MLE`/`DE_limma_voom`/
  `DE_limma_trend`/`DE_two_sample_log2FC`, `Expression_CPM`,
  `Expression_log2CPM`, `Sample_metadata`. Two-sample descriptive явно помечен
  `descriptive; no p-values`, p-value/FDR — `NA`, без p/FDR шкал; DESeq2 MLE
  fallback помечен как fallback. CPM берётся из объявленного `cpm_matrix.tsv`
  либо (только если он не объявлен) из явного legacy `results/CPMs.tsv`,
  проверенного по `prepare.manifest.json`; источник/fallback пишутся в
  Summary/манифест. Совместная книга `results/de_excel/de_excel.xlsx`:
  `Summary`, `Models`, `Methods`, `TopN_status`, `Top_<N>` для каждого N из
  `top_n`, `Excluded_genes`, `LogFC_inferential`, `Padj_inferential`,
  `LogFC_descriptive`, `CPM_profiles`, `log2CPM_profiles`, `Sample_metadata`.
- **Значимость/ранжирование/разделение**: significance = finite
  `padj < padj_threshold` и `|log2FC| >= lfc_threshold` только для
  инференциальных методов; ranking = `n_models_significant` desc,
  `n_methods_significant` desc, `min_padj` asc, `max_abs_log2FC` desc,
  `gene_id` asc. Гены без валидных инференциальных p-value перечислены в
  `Excluded_genes` (не в Top-N молча). Если значимых генов меньше N, лист
  содержит все прошедшие гены, статус/счётчики — в `TopN_status`, `Summary` и
  манифесте. Descriptive two-sample модели не ранжируются, показываются в
  `Models`/`Summary` с `descriptive; no p-values` и отдельном
  `LogFC_descriptive`; при отсутствии инференциальных моделей Top-N листы пустые
  с явным статусом. Направления/единицы подписаны в каждой колонке
  модель/метод; при разных направлениях — предупреждение
  `multiple_directions`. `max_models` исключает модели явно
  (`excluded_by_max_models`), `max_genes` ограничивает data-листы и эффективный
  Top-N; обрезки пишутся в манифест/Summary. CPM/log2CPM профили строятся для
  выбранных топ-генов/моделей; для descriptive-only выбор генов явно помечен.
- **Форматирование**: закреплённые заголовки, автофильтры, читаемые ширины,
  direction-aware оранжевые/синие data bars log2FC (`#E26500`/`#1D88EA`),
  трёхцветные шкалы p/FDR (`#9ECE49`/`#FFE08D`/`#FFFFFF`), цветовые шкалы CPM
  и data bars `#FFB910` для log2CPM; per-cell data bars ограничены
  `max_formatted_cells` с явной записью обрезки. Генерация детерминирована
  (фиксированные свойства книги, без wall-clock timestamp).
- **Манифесты/проверки/провенанс**: `de_excel.manifest.json` содержит
  `files`/`file_sizes`, статусы, пороги/ранжирование, методы, лимиты,
  `warnings`/`fallbacks`, provenance-пути; `bin/check_results.py` проверяет
  per-model и top-level `results/de_excel/` (включая scan-режим и stale/
  размеры), `run_manifest.py` подхватывает артефакты и warnings/fallbacks
  `de_excel`, Quarto-отчёты (`reports/model_report.qmd`,
  `reports/summary_report.qmd`) показывают статус книг.
- **Тесты**: `tests/test_de_excel.py` (openpyxl: листы/колонки/форматирование,
  direction-aware data bars, p/FDR и CPM шкалы, descriptive separation,
  Top-N ранжирование/tie-break/малое число генов/descriptive-only, `NA`/missing
  методы, DESeq2 MLE fallback, legacy CPM fallback, joint vs per-model
  consistency, `max_genes`/`max_models`, манифесты `files`/`file_sizes`,
  CLI/determinism) и `tests/test_de_excel_wiring.py` (план/схема/валидация/
  конвертер/Snakefile/check_results/run_manifest/docs/CI/legacy-входы).
  Обновлены существующие ожидания плана/check_results/benchmarks и
  `benchmarks/resource_defaults.yaml` (`de_excel`, `de_excel_joint`); в CI
  `python-tests` и `snakemake-dry-run` добавлен `xlsxwriter`. Локально (Windows,
  Python 3.12, без R) выполнены Python-тесты, `py_compile`, `check_config.py`,
  `snakemake -n`; серверный smoke (Atlant/human, размеры книг и Top-N листов)
  остаётся для CI/сервера.

## 26. P1 issue #22: paired и repeated-measures дизайны

- **Конфигурация/контракт:** необязательная секция `paired:` в `config.yaml`
  (`subject_column` обязательно — колонка `samples.tsv` с непустыми subject ID;
  `condition_column` — необязательная колонка условия/времени;
  `design: auto|paired|repeated_measures`; `subject_effect: fixed` — только
  fixed поддерживается). У модели необязательный флаг `paired: true|false`.
  Схема `config.schema.yaml`, `config_validation.py` (`_validate_paired_config`,
  `_effective_model_predictors`, проверка выборки subject ID и колонок,
  `EXPERIMENT_KEYS` включает `paired`), `analysis_plan.py`
  (`models[].paired`, `inputs.paired`, компактный `paired` в
  `plan_report_summary`), `report_params.py` (валидация `analysis_plan.paired`),
  `common.smk` (`paired_config_b64`, `model_spec_b64` передаёт `paired`),
  `bin/rtrans-params-to-yaml.py` (ключи `Basic parameters` `paired subject
  column`/`paired condition column`/`paired design`/`paired subject effect` и
  колонка `paired` листа `Model design`) поддерживают настройку. Без `paired:`
  поведение прежнее (обратная совместимость). Явные ошибки: отсутствующая/
  пустая колонка subject ID, отсутствующая колонка condition, неизвестные
  ключи, `paired: true` без `paired.subject_column` или без subject в
  формуле, `paired: false` с subject в формуле, contrast factor = subject_column,
  неподдерживаемый `subject_effect`.
- **Модель и поддерживаемые эффекты:** subject — категориальный fixed effect (blocking).
  Поддерживаются `~ Subject + Condition`, `~ Subject + Time` и т. п.;
  производная формула (без явной `formula`) при активном `paired` и
  `paired != false` получает subject первым предиктором
  (`formula_source = "derived_paired"`); явная формула без subject при
  `paired` null/false трактуется как непарная с явным логированием и
  `paired.subject_omitted = true` (для `paired: false` — без предупреждения).
  Контраст условия/времени строится через `model.matrix`-разность и сокращает
  subject-термы (within-subject effect); subject-коэффициенты — nuisance,
  запрещены как выбранный `coefficient` или фактор `contrast`. Проверяется
  estimability (`paired_effect_estimable`: вектор эффекта в row space design
  matrix; иначе явная ошибка/статус `non_estimable`), rank deficiency
  (включая subject × condition/group confounding) — явная ошибка стадии
  design. `step_modern_de.R` и `modern_de_design_impl.R` строят/валидируют
  design, contrast/coefficient, manifest/state (`paired`-блок, `effect_estimable`,
  `predictor_info` role=`subject_fixed_effect`); два образца/two-sample
  descriptive режим для paired-моделей запрещён. Random/blocked эффекты
  (limma `duplicateCorrelation`, mixed models) не реализованы и отклоняются
  явно; DESeq2 и limma-voom/limma-trend используют одну fixed-effect design
  matrix.
- **Диагностика QC (`step_qc.R` + хелперы `common.R`):** при активном `paired`
  пишутся `paired_design.tsv` (сводка: observed/requested design, счётчики
  субъектов/условий, min/max observations, singleton, missing pairs,
  duplicate cells/samples, complete_paired/balanced/repeated_measures,
  subject_condition_confounded/status, design_matches_requested, status,
  issues), `paired_subjects.tsv` (по субъектам, статусы complete/missing_pair/
  duplicate_observation/singleton, пропущенные/дублирующиеся условия и
  образцы) и `paired_confounding.tsv` (subject × каждая колонка метаданных:
  доля субъектов с единственным уровнем переменной и доля уровней,
  привязанных к одному субъекту; status none/partial/complete). Условие для
  диагностики берётся из `paired.condition_column`, иначе выводится из
  контраста/единственного не-subject предиктора модели (флаг
  `condition_column_inferred`). `pairing_summary.tsv` получает колонку
  `configured_pairing`; `design_rank.tsv` — `paired`, `subject_column`,
  `n_subjects`, `subject_effect`, `paired_status`, а проверка эффекта —
  estimability (`design_effect_not_estimable`). Флаги `warning_summary.tsv`
  (category `pairing`/`design`): `paired_missing_pair` (порог: у субъекта
  меньше уровней условия, чем глобально), `paired_unbalanced`,
  `paired_duplicate_observation` (>1 образца в ячейке subject × condition),
  `paired_subject_missing`, `paired_condition_missing`,
  `paired_subject_condition_confounded` (complete: доля субъектов с
  единственным уровнем = 1), `paired_partial_confounding` (0 < доля < 1),
  `paired_subject_variable_nested` (complete для прочих метаданных),
  `paired_design_mismatch`, `design_paired_spec_invalid`,
  `paired_subject_omitted`, `design_effect_not_estimable`. Правила/пороги
  пишутся в `qc_thresholds.tsv`, сводка — в `qc_report.html` (раздел «Paired
  and repeated-measures design diagnostics») и `qc.manifest.json` (`paired`
  блок: конфигурация, статусы, счётчики, `warning_codes`). Образцы не
  удаляются/не импутируются/не агрегируются.
- **Допущения:** fixed subject effects, inference условно на наблюдаемых
  субъектах; независимость наблюдений условно на subject и ковариатах;
  repeated measures используют subject fixed effect + фактор условия/времени
  без специальной ковариационной структуры; missing pairs не
  восстанавливаются (complete predictor rows, оценимость только при
  достаточном within-subject варьировании); between-subject ковариаты,
  постоянные внутри субъекта, неоцениваемы совместно с subject fixed effects;
  DESeq2/limma ограничены fixed effects (без random/duplicateCorrelation);
  размер design matrix растёт с числом субъектов.
- **Отчёты:** `reports/model_report.qmd` выводит paired-сводку из
  `modern_de.manifest.json` (`paired`-блок, diagnostics notes) в таблице
  дизайна; `reports/summary_report.qmd` — paired-конфигурацию из
  `analysis_plan.paired`.
- **Синтетические фикстуры и независимый reference:** `tests/test_paired_designs.R`
  (лёгкие CRAN-пакеты, добавлен в CI `r-tests`): complete paired (4×2),
  unbalanced/missing pair (Subj4 без treatment), duplicate observation
  (subject×condition), subject×condition complete confounding и repeated
  measures (3×3); проверяются QC-таблицы/флаги/HTML/манифест, `modern_de`
  design state/manifest, design matrix и contrast vector против независимого
  base R reference (`stats::model.matrix`, ручная within-subject разность,
  `lm(y ~ Subject + Condition)` vs `lm(y ~ Condition)`), включая отличие
  paired-оценки от непарной при пропущенной паре (2 vs -20.5) и явный отказ
  для confounded/rank-deficient дизайна, missing subject ID, `paired:
  true/false` конфликтов, contrast по subject_column и derived paired formula.
  Python `tests/test_paired_designs.py`: схема/валидатор/`effective_design`,
  `analysis_plan`/`report_params`, конвертер Excel, Snakemake/R-проводка.
  Локально R отсутствует — R-тесты нужно запустить на CI/сервере
  (`Rscript tests/test_paired_designs.R`, `test_qc.R`, `test_modern_de.R`,
  `test_modern_de_stages.R`).

## 27. P1 issue #24: анализ выживаемости с явными метаданными событий и цензурирования (`survival`)

- **Проблема и границы:** длительность follow-up не задаёт событие; ordinary
  модели «экспрессия ~ числовой предиктор» (в т.ч. примеры `days to last
  follow up`/`days to recurrence` в `config/config.yaml`) не являются
  time-to-event анализом. Добавлен отдельный opt-in шаг `survival`
  (`workflow/rules/survival.smk`, `workflow/scripts/step_survival.R`,
  `workflow/scripts/survival.R`, Python-зеркало валидации
  `workflow/scripts/survival_metadata.py`), цель `survival_all`, флаг
  `steps.survival` (по умолчанию `false`/отсутствует). Без блока `survival:`
  план даёт `skip_reasons.survival.code = not_configured` с пояснением, что
  time-to-event анализ не выводится из follow-up колонок; существующие
  `all`/конфиги не меняются. `steps.survival: false` → `disabled_by_config`;
  `steps.survival: true` без блока `survival:` — ошибка валидации.
- **Конфигурация (`survival:` в `config.schema.yaml` и
  `config_validation._validate_survival_config`):** обязательны
  `time_column`, `time_unit` (`days|weeks|months|years`, без неявной
  конвертации), `event_column`, `event_codes`, `censor_codes`
  (непустые, непересекающиеся после канонизации номерных/boolean кодов).
  Опционально: `event_time_column` (тогда `time_column` — follow-up; для
  события требуется положительный event_time ≤ follow-up и эффективное время =
  event_time; для цензурированной записи event_time должен быть пуст, иначе
  конфликт), `time_unit_column` (построчная единица обязана совпадать с
  `time_unit`), `subject_column`, `group_column`, `covariates`,
  `reference_levels` (обязательный baseline для категориальных ковариатов;
  числовые — непрерывные на 1 единицу), `padj_cutoff` (0.05), `ci_level`
  (0.95), `ties` (`efron` по умолчанию / `breslow`), `padj_method` (`BH`),
  `min_samples` (10), `min_events` (5), `top_genes` (20). Схема + независимая
  проверка (не только jsonschema) отклоняют неизвестные ключи, неверные типы/
  диапазоны, отсутствующие колонки, нечисловые ковариаты без
  `reference_levels`, отсутствующий reference level, коллизии ролей колонок
  (time/event/covariate).
- **Валидация записей без вывода событий:** `survival_metadata.py` (и
  зеркально `survival.R`) проверяет: пустые/нечисловые/отрицательные/нулевые
  времена; неизвестные коды события; конфликты `event_after_followup` и
  `event_time_for_censored`; `missing_event_time`; дубликаты sample/subject;
  несовместимые/неизвестные единицы; пропущенные ковариаты (исключают только
  генный анализ) и группы (исключают только групповой анализ); отсутствующие
  counts и нулевой library size (исключают только генный анализ). Каждая
  проблема попадает в `survival_issues.tsv` (row/sample/field/code/severity/
  detail) и в warnings отчёта/манифеста; записи исключаются (complete-case,
  без импутации/NA→0), событие берётся **только** из явных
  `event_codes`/`censor_codes`. Если после исключений валидных образцов/событий
  меньше `min_samples`/`min_events` или событий нет — явная ошибка (в
  `check_config.py` и в R-шаге). При наличии `survival:` колонки
  `time_column`/`event_column`/`event_time_column`, используемые как
  предикторы в `models`, дают предупреждение
  `survival_column_used_as_model_predictor`.
- **Модели и научные допущения:** генные Cox PH модели (`survival::coxph`,
  right-censored, `ties` явно) для непрерывной экспрессии `log2(CPM + 1)`
  (CPM = count/library_size×1e6, library_size = сумма валидированных raw counts
  образца, prior count = 1; расчёт детерминированный, без скрытого выбора
  edgeR/fallback), опционально с ковариатами; HR/SE/Wald p/CI на 1 единицу
  log2(CPM+1); BH FDR по всем генам с оценённой моделью и явный `padj_cutoff`;
  константные гены — `skipped_constant_expression` (NA, не тестируются);
  ошибки/коллинеарность/неоценимость — явные статусы `error`/`not_estimable`,
  без фиктивных оценок. `events_per_variable` и флаг `low_epv` (<10,
  эвристика), перехват convergence warnings, эвристический флаг
  `separation_suspected` (|β|>15, SE>10 или separation-warning);
  `cox.zph(transform="km")` для top-генов (`survival_ph_diagnostics.tsv`,
  alpha 0.05). Опциональный предзаданный `group_column`: Kaplan-Meier медианы
  и log-rank (`rho=0`) в `survival_group_summary.tsv`/`survival_group_tests.tsv`;
  при <2 группах/<2 событиях — `not_testable`. Непрерывная экспрессия не
  дихотомизируется. Допущения (независимое неинформативное цензурирование,
  отсутствие конкурирующих рисков/левого усечения/time-varying ковариатов,
  пропорциональные риски, линейность log-hazard, единицы не конвертируются,
  ассоциации не причинность) записаны в `survival_methods.tsv`,
  `survival.html` и манифесте.
- **Выходы/проводка:** `results/survival/{survival.manifest.json,
  survival.html, survival_samples.tsv, survival_issues.tsv,
  survival_methods.tsv, survival_covariates.tsv,
  survival_gene_associations.tsv, survival_top_genes.tsv,
  survival_ph_diagnostics.tsv, survival_group_summary.tsv,
  survival_group_tests.tsv}`; manifest (`files`/`file_sizes`/`status`/
  thresholds/summaries/warnings/counts_validation) проверяется
  `bin/check_results.py` (`--config` через `analysis_plan` top-manifest
  `(survival)` и scan-режим, stale/размеры). Интеграция: `analysis_plan.py`
  (шаг `kind=analysis`, `scope=global`, inputs samples/config/counts,
  зависимость `reports`/`run_manifest`), `common.smk` (`survival_targets`,
  `survival_inputs`, `survival_config_b64`, `pipeline_output_targets`),
  `Snakefile` (`rule survival_all`), `reports.smk`/`summary_report.qmd`
  (секция со ссылкой на `survival.html` и предупреждениями), `run_manifest.py`
  (validation/survival warnings), фикстура плана
  `tests/reference/repo_analysis_plan.json` (ранее `config/analysis_plan.json`;
  генерируется CLI; в репозитории `survival` пропущен `not_configured`).
  Конвертер Excel не создаёт `survival:` (opt-in ручная конфигурация; иначе
  новый конфиг не мог бы включить шаг); его снимок плана также содержит
  `not_configured`.
- **Окружение/CI/тесты:** `r-survival` добавлен в `workflow/envs/rtrans.yaml`
  и `rtrans-bioc-ci.yaml`, `any::survival` и `Rscript tests/test_survival.R` —
  в `.github/workflows/ci.yml` (`r-tests`). Новый fixture
  `tests/fixtures/survival/`: `reference_samples.tsv` + `reference_counts.tsv`
  (12 образцов, 8 событий/4 цензурировано, 3 вариабельных гена + 2 константных)
  и `validation_samples.tsv` (21 запись со всеми классами проблем). R-тест
  сверяет Cox HR/SE/p/CI/BH, age-adjusted HR, категориальный ковариат,
  log-rank p, KM медианы, PH-диагностику, валидацию конфликтов (без вывода
  событий) и CLI-контракт с независимо рассчитанными эталонами (допуск 1e-4);
  Python `tests/test_survival_wiring.py` — нормализацию кодов, валидацию
  записей/конфига, warning/ошибки, plan skip-reasons/зависимости, конвертер,
  check_results и env/CI. Локально без R выполнены Python-тесты, `py_compile`,
  `check_config.py`, `snakemake -n`; R-тесты (`Rscript tests/test_survival.R`)
  и реальный прогон шага требуют R/CI/сервера.

## 28. P3 issue #25: feasibility-оценка альтернативного сплайсинга (опциональный модуль)

- **Статус/решение**: scoping-этап; production-пайплайн сплайсинга не
  реализован, основной DAG/`all`/`modern_de_all`/схема конфига/R-код не
  менялись. Записка: `docs/feasibility/alternative_splicing.md` (индекс
  `docs/feasibility/README.md`). Решение: **NO-GO для ядра**; **GO
  (условный) для отдельного опционального модуля `splicing`** за флагом
  `steps.splicing: false` после расширения annotation cache до
  exon/transcript-уровня (единый GTF-релиз + checksums, явный отказ для
  `ensembl.source: none`), отдельного conda-окружения, выбора одного
  inferential-метода под доступный тип counts и серверной валидации
  (человек + растение/гриб).
- **Содержание записки**: сравнение текущих ограничений gene-level стека
  (`count_io.R`, `annotation_resources.R` исключает `exon`/`CDS`-строки,
  `annotation.tsv`/organism profiles без транскриптома) с требованиями
  exon/transcript/junction counts, BAM/FASTQ; идентификаторы
  транскриптов/экзонов/junction (ориентация 5'→3', version suffix `.N` —
  только явное выравнивание, не молчаливое снятие); совместимость с
  organism profiles (human/animal, plants/fungi, custom GTF, `source: none`);
  сравнение методов rMATS-turbo, SUPPA2, DEXSeq, DRIMSeq, edgeR
  `diffSplice`, leafcutter, MAJIQ/Whippet (входы, аннотация, статистика,
  реплики/дизайн, ориентировочные ресурсы, ограничения); proposed
  outputs/манифест (`splicing.manifest.json`, `diagnostics.json`,
  `psi/`, `qc/`, `models/<slug>/splicing/`, `report/`), контракт PSI
  (`inclusion / (inclusion + skipping)`, нулевой знаменатель → явный
  `null` + `SPLICING_ZERO_DENOMINATOR`), каталог диагностик
  (`SPLICING_NO_SPLICE_INPUTS`, `SPLICING_MISSING_ANNOTATION`,
  `SPLICING_MISSING_JUNCTION_COUNTS`, `SPLICING_ID_MISMATCH`,
  `SPLICING_ID_VERSION_MISMATCH`, `SPLICING_INSUFFICIENT_REPLICATES`,
  `SPLICING_INVALID_COUNTS`, `SPLICING_NON_INTEGER_COUNTS`,
  `SPLICING_ANNOTATION_INCONSISTENT`, `SPLICING_INVALID_JUNCTION`,
  `SPLICING_AMBIGUOUS_EVENT`, `SPLICING_UNSUPPORTED_EVENT_TYPE` и
  зарезервированные `SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE`,
  `SPLICING_NO_TRANSCRIPTOME`, `SPLICING_UNSUPPORTED_METHOD`), ограничения
  (isoform ambiguity, мощность/реплики, annotation version drift, multiple
  testing) и источники.
- **Фикстура/валидатор/тесты**: `tests/fixtures/splicing/` — детерминированные
  синтетические данные (6 образцов = 2 условия × 3 реплики, 2 гена на
  разных цепях, 2 cassette-exon события, exon/transcript/junction counts,
  `annotation_exons.tsv`, `junctions.tsv`, `events.tsv`, README с PSI-
  определением). `workflow/scripts/splicing_feasibility.py` (stdlib, standalone)
  валидирует контракт/структуру/ID/версии/образцы/целые counts/реплики,
  считает PSI/средние по условиям/`delta_psi` (фикстура: `status=ok`,
  `EV1 delta_psi≈-0.667`, `EV2≈+0.702`), пишет JSON (`--report`) и TSV
  (`--psi-tsv`), печатает каталог диагностик (`--list-diagnostics`), при
  error возвращает код 1. `tests/test_feasibility_splicing.py` проверяет
  фикстуру, PSI, нулевой знаменатель (явный `NA`), CLI и мутации
  неподдерживаемых входов (нет counts/аннотации/junction counts/events,
  ID/version mismatch, дробные/NA/отрицательные counts, mismatch образцов,
  мало реплик/условий, несовместимая аннотация/junction/event, дубли
  образцов, битые таблицы), а также ссылки в README/architecture/docs.

## 29. P3 issue #26: feasibility-оценка multi-omics интеграции и выравнивания образцов

- **Статус/решение**: scoping-этап; полноценный интегратор не реализован,
  single-assay workflow/конфиг/DAG/R-код не менялись. Записка:
  `docs/feasibility/multi_omics.md`. Решение: **NO-GO для ядра**; **GO
  (условный) для отдельного опционального прототипа `multi_omics`** после
  утверждения канонического реестра образцов, контракта провенанса и
  одного ограниченного метода интеграции (рекомендуется начать с
  sample-level concordance/association) с валидацией на фикстуре и
  серверных данных.
- **Содержание записки**: sample identity (канонический реестр
  `sample_id/subject_id/timepoint/condition/batch/aliases`, явный
  `rna_sample_id` для assay, alias resolution с записью, matched/unmatched,
  repeated measures, запрет неявного матчинга по subject/timepoint, ошибки
  при дублях/коллизиях alias/конфликтах метаданных/двойном отображении);
  assay metadata (`assay_id/assay_type/platform/feature_type/units/
  processing/batch_variable/matrix_file/sample_sheet/mapping_file`);
  feature mappings (версия mapping, `mapped/ambiguous/unmapped`, кандидаты
  для ambiguous, target absent, extra rows, запрет молчаливого выбора);
  missing-data handling (пропущенный assay/unmatched sample/признак/ячейка,
  только явный `NA`, маски и overlap-сводки, `imputation=none`,
  `zero_fill=none`, warning о condition×batch confounding); provenance
  (`provenance.json`: `rna_run.run_id`, per-assay source_run_id/software/
  parameters, checksums SHA-256 с нормализацией CRLF→LF, связь с
  `run_manifest.json`, будущий манифест интеграции); candidate approaches
  (concordance/ассоциации, CCA/regularized CCA, sPLS/DIABLO/mixOmics,
  MOFA/MOFA+, ассоциативные/pathway-подходы, network/regression) без
  выдуманных benchmark-результатов; ограничения (малое n, batch
  confounding, нормализация, missingness/MNAR, multiple testing,
  псевдорепликация, causality); критерии валидации (identity, mapping,
  missing masks, provenance, permutation/negative control, вложенная CV,
  регресс single-assay); matched/unmatched пример; рекомендация и
  следующие шаги.
- **Фикстура/валидатор/тесты**: `tests/fixtures/multi_omics/` —
  детерминированный синтетический пример: 5 канонических RNA-образцов
  (`RNA_S1..RNA_S5`), протеомный assay (`P01..P04`, `P_EXT`),
  `samples.tsv`, `assay_metadata.tsv`, `assay_rna_seq.tsv`,
  `assay_proteomics.samples.tsv`, `assay_proteomics.tsv`,
  `feature_mapping_proteomics.tsv` (map-v1.0: 3 mapped, `PROT4` ambiguous
  `G4|G9`, `PROT5` unmapped), `provenance.json` (6 checksums) и README.
  Ожидаемо: matched=4 (`P02` через alias `RNA-S2→RNA_S2`), RNA-only=`RNA_S5`
  (`missing_assay_masks={"RNA_S5":["proteomics"]}`), proteomics-only=`P_EXT`
  (`rna_sample_id: NA`), linked=3, 2 явных `NA` (`G4/RNA_S5`,
  `PROT3/P04`) сохранены без импутации/zero-fill, `status=warnings`,
  0 errors. `workflow/scripts/multi_omics_feasibility.py` (stdlib,
  standalone) проверяет реестр/алиасы/конфликты, assay metadata, sample
  sheets/матрицы (колонки, типы, явные `NA`), feature mappings (покрытие,
  дубли, статусы, версия, target type/absent), batch-confounding,
  провенанс (наличие/полнота/обязательные checksums/файлы/несовпадение
  checksum; EOL-независимый SHA-256), формирует alignment/missing-data/
  feature-отчёт, поддерживает `--report`, `--no-checksum-verify`,
  `--list-diagnostics`; exit code 1 при error. `tests/test_feasibility_multi_omics.py`
  проверяет фикстуру, CRLF-независимость checksum, CLI, документацию и
  мутации (дубли sample_id/assay sample/feature mapping, коллизии alias,
  отсутствие метаданных, неизвестный ID, пустой `rna_sample_id` vs явный
  `NA`, конфликты subject/condition, дублирующее отображение, нет matched,
  batch confounding, mismatch колонок, невалидные ячейки, дубли/отсутствие/
  невалидность mapping, ambiguous/unmapped/target absent/extra/пустой linked
  set, отсутствующий/битый/неполный провенанс, отсутствующий checksum/файл,
  mismatch checksum, один assay, невалидные метаданные assay).

## 30. P1 issue #23: временные ряды / time-course и траектории с явными метаданными времени (`time_course`)

- **Проблема и границы:** продольные исследования требуют явных метаданных
  времени, единиц и гипотез (включая group × time), а повторные наблюдения
  должны координироваться с paired/repeated-measures дизайном issue #22.
  Добавлен отдельный opt-in шаг `time_course`
  (`workflow/rules/time_course.smk`, `workflow/scripts/step_time_course.R`,
  `workflow/scripts/time_course.R`, Python-зеркало
  `workflow/scripts/time_course_metadata.py`), цель `time_course_all`, флаг
  `steps.time_course` (по умолчанию отсутствует/false). Без блока
  `time_course:` план даёт `skip_reasons.time_course.code = not_configured`
  (время не выводится из имён колонок или paired-блока); `steps.time_course:
  false` → `disabled_by_config`; `steps.time_course: true` без блока — ошибка
  валидации. Существующие `all`/конфиги/legacy-шаги не меняются.
- **Конфигурация (`time_course:` в `config.schema.yaml`,
  `config_validation._validate_time_course_config`,
  `time_course_metadata.resolve_time_course_config`):** обязательны
  `time_column` (конечные числа) и `time_unit` (`hours|days|weeks|months|years`,
  без неявной конвертации). Опционально: `timepoint_order` (строго
  возрастающие уникальные конечные числа, покрывающие все наблюдаемые времена;
  перечисленные-но-отсутствующие → `missing_timepoint`), `subject_column`
  (при отсутствии явно используется `paired.subject_column`; источник
  `subject_column_source` фиксируется; явный конфликт — ошибка),
  `subject_effect: fixed` (random/mixed отклоняются), `group_column`,
  `covariates` (числовые continuous; категориальные требуют
  `reference_levels`), `reference_levels` (для ковариат и/или group_column),
  `hypotheses` (подмножество поддерживаемых; явный запрос group_by_time без
  группы или within_subject_time_effect без subject-колонки — ошибка),
  `trend_model` (`linear` по фактическим значениям времени или `spline`),
  `spline_df` (>=2), `padj_threshold`, `lfc_threshold`, `ci_level`,
  `padj_method: BH`, `min_samples`, `min_samples_per_timepoint`,
  `min_replicates`, `min_timepoints`, `top_genes`. Схема + независимая
  проверка отклоняют неизвестные ключи/типы/диапазоны, отсутствующие колонки,
  коллизии ролей (time/subject/group/covariate), нечисловые continuous-
  ковариаты, отсутствующие reference levels, дубликаты/не возрастающий
  `timepoint_order`.
- **Гипотезы и модели:** выражение `log2(CPM + 1)` (CPM =
  count/library_size×1e6, library_size = сумма валидированных raw counts,
  prior count = 1). Генные OLS-модели с явными design matrix (без скрытых
  fallback): `time_effect` — общий тренд (linear или natural cubic spline
  `splines::ns(time, df=spline_df)`), опционально с ковариатами;
  `group_by_time` — взаимодействие time × group, контрасты каждой группы
  против явной reference-группы; `within_subject_time_effect` — тренд с
  subject fixed effects (subject dummies; только fixed, согласовано с #22;
  без повторных наблюдений — `not_applicable`); `timepoint_contrasts` —
  факторная модель, каждая последующая точка против первой упорядоченной
  наблюдаемой. Partial t-тест (1 df) / partial F-тест (>1 df) по фактическим
  числовым временам (нерегулярные расписания не считаются равномерными);
  effect_log2 для линейных трендов = coefficient × наблюдаемый time_range;
  BH FDR внутри семейства каждой гипотезы (включая gene × contrast пары),
  явные `padj_threshold`/`lfc_threshold`/`significant`/`lfc_significant`.
  Константные гены — `skipped_constant_expression`; rank-deficient дизайн
  (например, between-subject ковариата постоянная внутри субъекта при
  subject fixed effects) — `not_estimable_rank_deficient`; недостаток
  residual df/точек/нулевой residual/нечисловая экспрессия — явные статусы с
  NA p-value; строки для всех генов и применимых гипотез не пропадают молча.
  Описание траекторий (mean/median/n) не содержит p-value.
- **Валидация записей и разреженных/пропущенных точек:** Python
  `time_course_metadata.py` и R-зеркало проверяют и явно перечисляют в
  `time_course_issues.tsv` (scope/row/sample/subject/timepoint/group/field/
  code/severity/detail): `missing_sample_name`, `duplicate_sample`,
  `missing_subject`, `missing_group`, `missing_time`, `non_numeric_time`,
  `timepoint_not_in_order`, `duplicate_subject_timepoint`,
  `missing_covariate`, `non_numeric_covariate`, `missing_counts`,
  `zero_library_size` (ошибки → запись исключается complete-case, без
  импутации/NA→0), а также предупреждения расписания: `missing_timepoint`
  (запрошенная точка без валидных образцов), `sparse_timepoint`
  (< `min_samples_per_timepoint`), `missing_timepoint_group`,
  `sparse_timepoint_group` (< `min_replicates`) — записи не исключаются.
  Слишком мало валидных для моделей образцов/точек (< `min_samples`/
  `min_timepoints`) или невозможность spline (`spline_df` >= числа точек) —
  ошибка с диагностикой; <2 групп или отсутствие повторных субъектов —
  явные предупреждения/`not_applicable`. При наличии `time_course:` ролевые
  колонки, используемые как предикторы обычных `models`, дают
  `time_course_column_used_as_model_predictor`. Все коды дублируются в
  warnings валидации/манифеста и `run_manifest.py`.
- **Траектории и неопределённость:** `time_course_trajectories.tsv` — полная
  таблица gene × timepoint × group (`n`, `n_subjects`, `mean`, `median`, `se`,
  `ci_level`, `ci_low`, `ci_high` по t-распределению с df=n−1 при n>=2,
  `missing`, `sparse`, `sparse_timepoint`, `missing_timepoint`). Пропущенные
  запрошенные точки и пустые/разреженные ячейки group × timepoint
  показываются с n=0/NA и явными флагами (без интерполяции). HTML-отчёт
  `time_course_trajectories.html` (канонический алиас `time_course.html`) —
  полностью офлайн (inline CSS + inline SVG, без скриптов/CDN/сетевых
  ресурсов): top-гены по минимальному BH padj (или первые траектории, если
  тестов нет), средние по группам, полосы/погрешности CI, полые маркеры
  sparse, пунктирные вертикали missing с подписями; все текстовые поля
  экранируются (`tc_html_escape`).
- **Выходы/проводка:** `results/time_course/{time_course.manifest.json,
  time_course.html, time_course_trajectories.html,
  time_course_trajectories.tsv, time_course_genes.tsv,
  time_course_timepoints.tsv, time_course_design.tsv, time_course_issues.tsv,
  time_course_methods.tsv}`; manifest (`step/status/files/file_sizes`,
  `config`, `thresholds`, `metadata_summary`, `hypothesis_summary`, `issues`,
  `warnings`, `counts_validation`, `provenance`) проверяется
  `bin/check_results.py` (`--config` через top-manifest `(time_course)` и
  scan-режим, stale/размеры/HTML). Интеграция: `analysis_plan.py`
  (`kind=analysis`, `scope=global`, inputs samples/config/counts, зависимости
  reports/run_manifest), `common.smk` (`time_course_config_b64` с явной
  парой time_course+paired, `time_course_targets`, `time_course_inputs`,
  `pipeline_output_targets`), `Snakefile` (`rule time_course_all`),
  `reports.smk`/`summary_report.qmd` (секция со ссылкой на
  `time_course/time_course.html`/`time_course_trajectories.html` и
  fallback-текстом), `run_manifest.py` (warnings/missing/sparse),
  `benchmarks/resource_defaults.yaml` (`resources.time_course_mem_mb=8000`),
  фикстура плана `tests/reference/repo_analysis_plan.json` (ранее
  `config/analysis_plan.json`; `not_configured` без блока).
  Конвертер Excel не создаёт `time_course:` (opt-in ручная конфигурация), его
  снимок плана также содержит `not_configured`.
- **Окружение/CI/тесты:** новых R-пакетов не требуется (base R + `splines`,
  `jsonlite`, `yaml`, `base64enc` уже в лёгком `r-tests`); в
  `.github/workflows/ci.yml` (`r-tests`) добавлен
  `Rscript tests/test_time_course.R`. Фикстуры
  `tests/fixtures/time_course/`: `reference_samples.tsv` +
  `reference_counts.tsv` (12 образцов, 2 группы, 4 повторно наблюдаемых
  субъекта, 3 точки 0/6/12 дней, library size=1000, 4 вариабельных + 2
  константных гена), `irregular_samples.tsv` (те же counts, фактические
  неравномерные времена 0/2/11), `sparse_samples.tsv`/`sparse_counts.tsv`
  (9 образцов: sparse T6/T12, отсутствующая группа B в T12, явный
  `timepoint_order` с отсутствующей T24), `validation_samples.tsv` (17
  записей со всеми классами конфликтов/пропусков). `tests/test_time_course.R`
  проверяет контракт конфигурации/paired-координации, метаданные/исключения/
  sparse-флаги, траектории/CI, независимые base R `lm`/`model.matrix`
  эталоны для time_effect, group×time, within_subject fixed effects,
  timepoint contrasts, spline partial F, нерегулярное расписание против
  независимого reference (и отличие от равномерного предположения),
  rank deficiency, not_applicable/not_requested статусы, offline HTML/
  escaping и end-to-end CLI (чистый и sparse/missing прогоны, manifest/
  file_sizes). `tests/test_time_course_wiring.py` проверяет схему/валидатор/
  предупреждения/ошибки, plan skip/enabled/зависимости/top-manifest,
  check_results config/scan/stale/размеры, конвертер/снимок, проводку
  rule/Snakefile/common/reports/run_manifest/resource_defaults/CI и
  статическую offline/escaping проверку R-скриптов. Локально без R выполнены
  Python-тесты, `py_compile`, `check_config.py`, `analysis_plan` CLI,
  `snakemake -n`; R-тест и реальный прогон требуют CI/сервера.

## 31. P1 issue #28: декларативные кастомные наборы генов и ID/ортология (`custom_gene_sets`, `id_mappings`, DIAMOND)

- **Проблема/цель.** Для `custom`-геномов (например, Linum usitatissimum cv.
  Atlant с ID `Atlant.gene.*`) обогащение строилось только встроенными
  источниками (`interpro` из `annotation_tsv`, GO/KEGG/…); кэш `linum`/`lus`
  (YY5, Zenodo 4872894, ID `jg*`) не мог быть использован из-за другого
  пространства ID. Нужны общий декларативный слой произвольных GMT/TERM2GENE
  коллекций, слой сопоставления ID/ортологии (таблица + DIAMOND) и корректная
  проводка входов/провенанса.
- **Контракт конфигурации (override профиля `organism`):**
  - `custom_gene_sets` — список `{id, label?, format: gmt|term2gene (tsv),
    path|url, filename?, namespace?, id_map?, timeout?, sep?, header?,
    gene_id_column?, term_id_column?, term_name_column?, namespace_column?,
    filter_column?, filter_values?, filter_mode: include|exclude?,
    use_description_as_name?}`. Зарезервированные встроенные id
    (`go_bp/go_cc/go_mf/go/kegg/interpro/mapman/wikipathways/plant_reactome`)
    запрещены; id уникальны и безопасны как имя файла.
  - `id_mappings` (алиас `id_mapping`) — список `{id, method: table|diamond,
    label?, timeout?, ...}`:
    - `table`: `path|url`, `filename?`, `sep?`, `from_column` (default
      `from_id`), `to_column` (`to_id`), `score_column?`, `evalue_column?`,
      `score_direction: max|min`, `max_targets` (default 1), `max_evalue?`;
    - `diamond`: `query_fasta` (протеом источника ID коллекций), `subject_fasta`
      (протеом целевого организма), `query_filename?`, `subject_filename?`,
      `executable` (default `diamond`), `evalue` (1e-5), `max_targets` (1),
      `threads` (1), `mode` (`fast` по умолчанию; `mid-sensitive`, `sensitive`,
      `more-sensitive`, `very-sensitive`), `query_id_strip?`,
      `subject_id_strip?` (regex обрезки ID транскриптов), `extra_args?`
      (список строк). Канонический маппинг: `from_id` = query/source gene →
      `to_id` = subject/target gene.
  - Локальные `path`, `query_fasta`, `subject_fasta` и файлы `custom_gene_sets`
    валидируются (`_validate_custom_annotation_config`, check
    `custom_annotation_config`), попадают в `analysis_plan.steps.annotation_resources.inputs`,
    `resources.annotation.expected_profile_sources` и
    `annotation_rule_inputs` (`custom_input_i`, а также `config_source_i` для
    merged configfile), поэтому изменение файла/конфига перезапускает шаг.
- **R-реализация (`workflow/scripts/annotation_resources.R`):**
  - `cust_parse_gmt_rows` / `cust_parse_term2gene_rows` (gzip, выбор колонок,
    фильтр include/exclude, namespace, явные ошибки/счётчики);
  - `cust_build_id_mappings` → `id_mappings/<id>.tsv` (канонические
    `from_id,to_id`) + `meta` (`status`, `source_sha256`, counts, tool_version,
    params, signature/cache_hit); table-режим выбирает лучший hit по
    evalue/score или первый по порядку с учётом `max_targets`; diamond-режим
    запускает `diamond makedb` + `diamond blastp` в `_raw/diamond_<id>/`,
    кэширует по SHA-256 query/subject/executable + параметрам, при отсутствии
    executable даёт явный `skipped (diamond executable not found: ...)`,
    ошибки/парсинг FASTA/hits не оставляют stale-файлов;
  - `cust_build_custom_gene_sets` применяет `id_map` (many-to-many допустим при
    `max_targets > 1`), затем `lookup_ids` к `annotation.tsv`, пишет
    `sets/<id>.tsv.gz` через `write_sets_tsv()`, фиксирует
    `source_file/source_sha256/source_type`, `n_source_genes`,
    `n_mapped_source_genes`, `n_unmapped_source_genes`, `unmapped_examples`,
    `mapping_fraction`, `n_terms/n_genes/n_pairs`; ошибки/пустые/0%-mapping
    дают явные `failed (...)`/`skipped (...)` и удаляют старый set-файл;
  - `annotation.manifest.json` получает `id_mappings` и статусы кастомных
    коллекций; `load_gene_set_collection()` уже читает их для fgsea/GSVA/
    ssGSEA/ORA/enrichplot; `annotation_coverage.R`
    (`resource_versions.tsv`/collection specs) учитывает их;
  - `annotation_coverage` теперь получает эффективный merged config через
    `--config-b64` (`effective_config_b64()` в `annotation_coverage.smk`,
    декодирование в `step_annotation_coverage.R`), поэтому counts override
    (как у custom-прогонов) даёт правильный input universe.
- **DIAMOND/окружение/доки:** `diamond` добавлен в
  `workflow/envs/rtrans.yaml`; контракт и пример YAML описаны в
  `workflow/organisms.yaml`, `docs/configuration_reference.md`,
  `docs/user_guide.md` и `docs/architecture.md`.
- **Тесты:** `tests/test_custom_annotation.R` (без сети/реального DIAMOND):
  GMT/term2gene+gzip/фильтр/ошибки колонок, table mapping (best hit,
  max_targets=2, max_evalue, несматчившиеся source, malformed table),
  DIAMOND через mock-executable (makedb/blastp/version, обрезка ID, cache
  reuse без повторного вызова, missing executable status), сборка коллекций
  через table mapping (mapped/unmapped counts/fraction, canonical set file),
  reserved id/duplicate/stale cleanup, полная интеграция
  `build_annotation_resources` → `annotation.manifest.json`. Python
  `tests/test_custom_annotation_wiring.py`: валидатор (валидные/невалидные
  структуры), `resolve_organism_profile`, `build_analysis_plan`
  (inputs/expected_profile_sources/helper), проводка `common.smk`/
  `annotation_coverage.smk`/`step_annotation_coverage.R`, env/CI/доки.
  CI `r-tests` запускает `Rscript tests/test_custom_annotation.R`.

## 32. P1 issue #38: удаление/синхронизация отслеживаемого `config/analysis_plan.json`

- **Проблема.** `config/analysis_plan.json` был сгенерированным снимком плана,
  не обновлявшимся при изменении `workflow/organisms.yaml`; кроме того,
  `profile_source.sha256` хешировал сырые байты файла, поэтому Windows
  (CRLF из-за `core.autocrlf`) и Linux (LF) давали разные хеши, а CI не
  проверял дрейф.
- **Изменения.** Сгенерированный `config/analysis_plan.json` удалён из VCS и
  перенесён в явно названную тестовую фикстуру
  `tests/reference/repo_analysis_plan.json` (назначение описано в
  `tests/reference/README.md`); тесты, читавшие снимок, используют
  `tests/helpers.py:load_repo_plan_fixture()`. Канонический runtime-выход —
  `<results_dir>/analysis_plan.json` (правило `analysis_plan`); конвертер
  по-прежнему пишет информационный `<out-dir>/analysis_plan.json` рядом с
  `config.yaml` (обратная совместимость).
- **Детерминизм/дрейф.** В `workflow/scripts/analysis_plan.py` добавлен
  `normalized_sha256()` и line-ending-normalized `_file_sha256()` (CRLF/CR→LF)
  для текстовых входов плана; `write_analysis_plan()` пишет LF. Новый тест
  `tests/test_analysis_plan.py:AnalysisPlanRepositorySnapshotTests` заново
  строит план из `config/config.yaml` + `workflow/organisms.yaml` в чистом
  staged-root (без локальных `resources/` кэшей), пишет план и сравнивает с
  фикстурой по line-ending-normalized SHA-256 и JSON. Дрейф конфигурации или
  профилей теперь падает в CI с инструкцией перегенерации фикстуры.
- **Документация.** `docs/user_guide.md` (и `README.md`/`docs/ru/user_guide.md`)
  и `docs/architecture.md` уточняют, что канонический путь —
  `results/analysis_plan.json`, а `config/analysis_plan.json` больше не
  отслеживается; ссылки на прежний снимок обновлены на фикстуру.

## 33. Issue #32: офлайн end-to-end Snakemake CI на маленькой фикстуре

- **Проблема:** прежний CI проверял только `snakemake -n --cores 1` (dry-run),
  а Bioconductor job запускал R-скрипты и Quarto напрямую, не через реальный
  DAG; большинство wiring-тестов проверяли только исходные строки. Ошибки
  проводки правил/манифестов/отчётов в исполнении могли не проявиться до
  серверного запуска.
- **Новый job `e2e-fixture`** (`.github/workflows/ci.yml`, `ubuntu-24.04`,
  `timeout-minutes: 30`, сеть в самом прогоне не используется):
  - генерирует фикстуру `benchmarks/run_fixture.py generate --profile ci_smoke
    --out-dir e2e-fixture-work --link-mode copy`;
  - выполняет реальный DAG `snakemake all --cores 2`;
  - проверяет результаты тремя командами:
    `bin/check_results.py --config` (полный список манифестов/отчётов и
    размеры файлов), `bin/check_run.py` (SHA-256 целостность run manifest) и
    `bin/check_e2e_fixture.py` (семантические ожидания фикстуры);
  - архивирует `e2e-fixture-work/{snakemake.log,benchmark_fixture.json,config,logs,results}`
    через `actions/upload-artifact` с `if: always()`.
- **Фикстура `ci_smoke`** (`benchmarks/profiles/ci_smoke.yaml`): 2 образца
  (1 vs 1), 2 описательные модели (`Condition`, `Batch`), 80 синтетических
  генов, `features: [plots]`, синтетический кэш аннотаций/генных наборов
  (`resources/annotation_cache/bench`, без сети), `organism.profile: custom`,
  `legacy: false`. `modern_de` остаётся в явном
  `two_sample_log2fc_only`-режиме; inferential-шаги не симулируются.
- **Legacy-disabled путь**: `analysis_plan.json` фиксирует шаги `prepare`,
  `de`, `heatmaps`, `indetails`, `kegg_viz`, `enrichment_*`, `profile_*`,
  `summaries` как `not_applicable_for_organism` (`legacy=false`), а
  `bin/check_e2e_fixture.py` дополнительно проверяет отсутствие legacy
  артефактов (`results/prepare.manifest.json`, `CPMs.tsv`,
  `results/models/*/de/de.manifest.json` и т. п.).
- **Проверка Python script-правил:** verifier требует наличия валидных
  результатов правил, реализованных через внешние `script:`-обёртки (бывшие
  in-process `run:`-правила, переведённые в issue #33 для корректной
  benchmark-атрибуции):
  `analysis_plan` (`results/analysis_plan.json`), `report_params`
  (`report_params.json`), `summary_report_params`
  (`summary_report_params.json`), `dashboard` (`dashboard.manifest.json` +
  `logs/dashboard.log`) и `run_manifest` (`results/run_manifest.json` +
  `logs/run_manifest.log`). Также проверяются ключевые манифесты/HTML/Excel
  (`modern_de` и stage-манифесты, `de_comparison`/`enrichplot` со статусом
  `skipped (descriptive ...)`, `de_excel`, QC, `cross_model`, `gene_lookup`,
  `publication`, модельные и сводный Quarto-отчёты).
- **Окружение:** отдельное минимальное pinned окружение
  `workflow/envs/rtrans-e2e-ci.yaml` (Snakemake 9.27.2, Quarto 1.11.9 +
  dart-sass 1.101.0/Deno 2.9.8/Pandoc 3.10/esbuild 0.28.1, R 4.5.3,
  `data.table`/`ggplot2`/`ggrepel`/`jsonlite`/`yaml`/`base64enc`/`digest`/
  `knitr`/`rmarkdown`, Python-утилиты; без Bioconductor inference-пакетов,
  которые остаются в `rtrans-bioc-ci.yaml`). Micromamba-окружение кэшируется
  (`cache-environment`, `cache-downloads`), Quarto-раскладка чинится
  `bin/postinstall-quarto-fix.sh`.
- **Локальный запуск:** тот же набор команд описан в `README.md`,
  `docs/user_guide.md` и `benchmarks/README.md`:
  `python benchmarks/run_fixture.py generate --profile ci_smoke ...` →
  `(cd ... && snakemake all --cores 2)` →
  `python bin/check_results.py --results ... --config ...` →
  `python bin/check_run.py --results ...` →
  `python bin/check_e2e_fixture.py --project ... --profile ci_smoke`.
- **Тесты проводки:** `tests/test_e2e_ci.py` проверяет job/окружение/шаги/
  артефакты CI, профиль `ci_smoke` (генерация, legacy-disabled план,
  валидность конфигурации), наличие внешних `script:`-wrapper'ов у проверяемых
  правил, документацию и fail-fast verifier; `tests/test_benchmark_fixtures.py`
  продолжает покрывать три измерительных профиля.

## 34. P1 issue #36: explicit lockfile производственного окружения и CI-проверка

- **Проблема/цель.** `workflow/envs/rtrans.yaml` задавал версии частично
  (`python=3.12`, `r-base>=4.5`, большинство пакетов без версии/сборки), а
  `run_manifest` фиксировал только YAML-спецификацию; воспроизвести точный
  набор пакетов на другой машине было нельзя. Кроме того, в спецификации
  числился несуществующий пакет `bioconductor-wgcna` — исправлено на `r-wgcna`
  (как в `rtrans-bioc-ci.yaml`), а `bioconductor-sva` без версии решался в
  старую сборку 3.18.0 (битую под R 4.5) — закреплён `bioconductor-sva=3.58.*`.
- **Lockfile.** Добавлен `workflow/envs/rtrans.lock.linux-64.txt` — полный
  explicit-lock (`@EXPLICIT`, точные URL conda-пакетов linux-64/noarch,
  включая `diamond`, версии Python/R/Bioc/Quarto/сборки). Создан из чистого
  окружения по `rtrans.yaml` (`conda list --explicit`).
- **Валидация.** `workflow/scripts/env_lock.py` + `bin/check_env_lock.py`
  проверяют формат `@EXPLICIT`, платформу `linux-64`, допустимые subdir
  (`linux-64`/`noarch`) и каналы, отсутствие дублей, наличие и совместимость
  версий всех зависимостей из `rtrans.yaml` (с учётом `=`, `==`, `>=`, `<=`,
  `>`, `<`, `!=`, wildcard `.*`), печатают SHA-256 lockfile; `--json` — для
  машинного использования. Exit code 1 при любом расхождении.
- **CI.** Новые джобы `.github/workflows/ci.yml`: `lockfile-check` (быстрая
  сверка YAML/lockfile) и `lockfile-e2e` (создаёт окружение из explicit
  lockfile, проверяет `check_env_lock.py`, версии Python/R/Snakemake/DIAMOND и
  ключевые R/Python-пакеты, затем реально прогоняет офлайн
  `ci_smoke`-фикстуру: `snakemake all --cores 2`, `check_results`,
  `check_run`, `check_e2e_fixture`; артефакты сохраняются `if: always()`).
  `tests/test_env_lock.py` покрывает парсер, валидацию, CLI и проводку CI.
- **Провенанс.** `run_manifest.py` (`collect_environment`) записывает в
  `environment.pinned_lock` путь, доступность, формат, платформу, число
  пакетов/каналов/subdir, SHA-256, размер, ошибки и содержимое; `pinned_lock`
  входит в `experiment_fingerprint` (через `environment_sha256`) и в
  `software.workflow_code` (glob `workflow/envs/*.txt`). Полный lockfile
  архивируется в `runs/<run_id>/environment.pinned.lock.txt`, экспортируется
  в RO-Crate (`export_rocrate`) и отражается в `archive.pinned_lock`.
- **Обновление.** После намеренного изменения `workflow/envs/rtrans.yaml`
  пересоздать окружение в чистом Linux-окружении и экспортировать explicit
  lock (`micromamba list -p <env> --explicit > workflow/envs/rtrans.lock.linux-64.txt`),
  затем запустить `python bin/check_env_lock.py` и закоммитить оба файла;
  менять lock вручную не следует.

## 35. P2 issue #31: статический анализ, типизация и покрытие

- **Python lint.** `pyproject.toml` настраивает Ruff (`target-version = py312`,
  `select = ["E4", "E7", "E9", "F"]`, полный репозиторий): синтаксические
  ошибки, неопределённые имена, неиспользуемые импорты/переменные, дубли
  ключей словаря, `lambda`-assignment и т.п. Для Snakemake `script:`-обёрток
  `workflow/scripts/rule_*.py` точечно игнорируется только `F821` для
  инъектируемого объекта `snakemake`. Все 81 исходное замечание исправлены
  (включая реальные баги: `NameError` в сообщении `config_validation.py`,
  `NameError` `declared` в `dashboard._fill_global_summary` для `summaries`,
  дублирующийся ключ `changed` в `compare_runs._diff_input_entries`, ставший
  `changed` (список) + `has_changes` (bool), неиспользуемые импорты/переменные).
  Политика подавлений: только точные `# noqa: <код>`/`per-file-ignores` с
  причиной; глобальные отключения запрещены.
- **Формат.** `ruff format --check` применяется к новым/небольшим
  guarded-модулям (`workflow/scripts/env_lock.py`, `rule_*.py`,
  `bin/check_env_lock.py`, `bin/check_static.py`, `tests/test_env_lock.py`,
  `tests/test_static_analysis.py`); большие legacy-модули остаются в
  advisory-режиме до рефакторинга #30. Список расширяется при изменении
  модулей.
- **Инкрементальная типизация.** `mypy` (`ignore_missing_imports`,
  `follow_imports = "silent"`, `warn_unused_ignores`) проверяет явный
  allow-list в `pyproject.toml`: `workflow/scripts/env_lock.py`,
  `bin/check_env_lock.py`; новые аннотированные модули добавляются в список
  (ratchet).
- **YAML/schema.** `bin/check_static.py` парсит все YAML-файлы workflow,
  config, examples, схемы и `.github/workflows` с загрузчиком, запрещающим
  дубли ключей, проверяет метасхему `workflow/schemas/config.schema.yaml`,
  валидирует `config/config.yaml` и `examples/metadata/*/config.yaml` по
  реальной схеме; `--json` даёт машинный отчёт.
- **R syntax/lint + coverage.** `Rscript bin/check_r_syntax.R` парсит все
  `workflow/scripts`, `tests`, `reports` `*.R` (шаг `r-tests`); при наличии
  `covr` (CI r-tests) `Rscript bin/check_r_coverage.R` измеряет line coverage
  core-модулей `common.R` + `annotation_coverage.R` с порогом 30%
  (ratchet; без `covr` — явный SKIP). В CI-джобе `r-tests` также
  устанавливается `any::covr`.
- **Python coverage.** `python-tests` запускает
  `coverage run -m unittest discover ...` и `coverage report --include=...`
  по core-модулям (`env_lock.py`, `analysis_plan.py`,
  `config_validation.py`, `run_manifest.py`, `dashboard.py`,
  `gene_lookup.py`) с branch-coverage и порогом `--fail-under=70` (фактический
  уровень ~76%; порог повышается по мере роста покрытия и не снижается без
  обоснования).
- **CI.** Отдельный быстрый джоб `static-analysis` устанавливает ruff, mypy,
  pyyaml, jsonschema и выполняет lint/format/mypy/`check_static.py`. Джобы
  `python-tests`/`r-tests` дополнены coverage и R syntax/coverage шагами;
  проводка и политика проверяются `tests/test_static_analysis.py`.

## 36. P1 issue #42: реальный end-to-end reference-прогон расширенного workflow

- **Датасет.** Linum usitatissimum cv. Atlant: 184 RNA-Seq библиотеки
  (4 генотипа × 2 условия × 4 стадии × 7 органов; 92 полные matched-пары
  `PairBlock`), 13 моделей: общая drought-модель с поправками, 5 paired
  моделей `~ PairBlock + Condition_*` (fixed subject effects), 6
  genotype-контрастов и 2 tolerance-контраста. Происхождение/пути сырых
  данных описаны в `tests/reference/real_atlant_2026/README.md`; сырые
  counts/GTF/аннотации не коммитятся.
- **Окружение и прогон.** Чистое окружение создано по
  `workflow/envs/rtrans.yaml`/explicit lockfile (588 пакетов, R 4.5.3,
  Python 3.12.16, Snakemake 9.27.2), Quarto-раскладка исправлена
  `bin/postinstall-quarto-fix.sh`; запущено
  `snakemake --configfile ... --cores 16 --rerun-incomplete` (первый проход
  остановился на `report` из-за symlink `resources/tmp` для Quarto SQLite;
  после замены `resources` на реальный каталог с symlink-подкаталогами и
  реальным `tmp` повторный проход 60/60 шагов успешно, всего 1337
  артефактов).
  `bin/check_config.py`, `bin/check_results.py --config` и
  `bin/check_run.py` завершились с кодом 0 (1337/1337 artifacts unchanged).
- **Baseline.** `tests/reference/real_atlant_2026/baseline.json` (compact,
  ~127 KB) записывает provenance (commit `1997732…`, SHA-256 конфига и
  lockfile, версии Python/R), run-manifest fingerprint/счётчики, проверки,
  сводки шагов (`qc`: 184 образца, 37184 гена, paired complete_paired=true;
  `annotation_coverage`: universe 37184; `cross_model`: 13 inferential,
  политика `warn_and_retain`; `de_excel`: 13 моделей, 29001 ген с валидным
  p-value, 2327 значимых в ранжировании; `dashboard`/`gene_lookup` —
  13 моделей; `publication` — 12 файлов), per-model дизайн/размеры/счётчики
  significant (`padj<0.05`, `|log2FC|>=1`) по DEC одному файлу на метод и
  SHA-256/size 115 активных манифестов/индексов. Контракт проверяется
  `tests/test_real_reference_run.py` (8 тестов, без перезапуска пайплайна).
- **Ограничения.** `survival`/`time_course` не запускались (в metadata нет
  явных event/censoring/числового времени; контракты покрыты шаблонами
  `examples/metadata/` и synthetic-тестами; режимы opt-in остаются
  выключенными, без вывода событий). Paired-модели используют fixed subject
  effects (без random effects; #41). Annotation cache переиспользован с
  сервера (pinning/bundle — #37). QC фиксирует 434 info/warning-флага (в т.ч.
  ожидаемые nested/partial-confounding для fixed subject effects; samples не
  удалялись).
- **Попутный фикс.** В `run_manifest.py::_collect_r_versions` исправлена
  лишняя закрывающая `}` в генерируемом R-коде (раньше `Rscript` падал с
  синтаксической ошибкой, и `environment.runtime.r`/R-пакеты записывались
  как `unavailable`); добавлен регрессионный тест в
  `tests/test_run_manifest.py`, reference manifest теперь фиксирует R 4.5.3
  и версии пакетов, а `publication`/`software_versions.tsv` получают
  фактические версии.

## 37. P1 issue #30: переиспользуемое ядро, единый реестр шагов и канонический design-spec

- **Проблема.** После расширения пайплайна (#29) одинаковые хелперы (атомарная
  запись, SHA-256, безопасные относительные пути, TSV/JSON writers, парсинг
  metadata и lock-файлов) дублировались в крупных CLI-модулях, а список шагов,
  флагов, дефолтов и ожидаемых выходов был продублирован между
  `analysis_plan.py`, `config_validation.py`, `common.smk`, `check_results.py`
  и `publication.py`. В R логика formula/contrast/paired-разбора, design-matrix
  rank и estimability независимо повторялась в `step_qc.R`,
  `modern_de_design_impl.R` и `time_course.R`.
- **Python-ядро (`workflow/scripts/rtrans_core/`).** Выделены небольшие
  типизированные модули: `hashing.py` (SHA-256, normalized newline-hash),
  `io.py` (атомарные text/JSON, `read_json_*`, общий `write_tsv` с
  callback-форматированием ячеек), `paths.py` (`default_project_root`,
  `display_path`, `resolve_config_path`, `safe_relative_path`), `tables.py`
  (`read_strict_tsv`, `require_table_columns`), `metadata.py`
  (`normalize_time_unit`, `parse_samples_tsv`), `numbers.py`, `text.py`,
  `time.py`, `lock_parse.py` и `env_lock.py`. Исторические модули
  (`env_lock.py`, `run_manifest.py`, `compare_runs.py`, `dashboard.py`,
  `gene_lookup.py`, `publication.py`, `de_excel.py`, `report_params.py`,
  `summarize_benchmarks.py`, `config_validation.py`, `analysis_plan.py`,
  `survival_metadata.py`, `time_course_metadata.py`,
  `multi_omics_feasibility.py`, `splicing_feasibility.py`) сохранили прежние
  публичные/private имена как тонкие обёртки или алиасы; дублирующие тела
  удалены. CLI-команды, JSON/TSV/HTML-контракты и сообщения об ошибках не
  менялись.
- **Единый реестр шагов (`workflow/scripts/step_registry.py`).** Содержит
  канонический порядок шагов (`STEP_ORDER`, включая pseudo-стадии
  `modern_de_*`), спецификации флагов `steps.*` с дефолтами и путями
  (`FLAG_SPECS`/`FLAG_DEFAULTS`/`STEP_DEFAULTS`, включая legacy enrichment и
  expression profiles), шаблоны per-model/top-level манифестов, ожидаемые
  отчёты и `PUBLICATION_STEP_OUTPUTS`. `analysis_plan.py` строит
  `_flag_mapping` и `expected_outputs` только из реестра, `common.smk`
  использует `default_for_flag` в `step_enabled`, `publication.py` — общий
  список выходов. Для соответствия реестру в `config.schema.yaml` добавлен
  отсутствовавший флаг `steps.enrichment.wikipathways_trends`; drift-снимок
  `tests/reference/repo_analysis_plan.json` не изменился.
- **R design-spec (`workflow/scripts/design_spec.R`).** Новый base-R модуль:
  `design_spec_text`/`design_backtick`/`design_formula_display`,
  `design_rewrite_formula_expr`, `design_normalize_contrast` (named list,
  3-item list/vector, пустые/неполные/одинаковые уровни),
  `design_parse_formula` (ошибки синтаксиса/response/`.` явно кодируются),
  `design_derived_predictors`, `design_resolve_paired` (явная/выведенная
  формула, `paired: true/false/null`, subject omitted/конфликты),
  `design_matrix_info` (rank, residual df, aliased columns, zero-column
  design), `design_effect_estimable`, `design_contrast_vector` и
  `design_coefficient_vector`. `common.R` подключает модуль (по `root` или
  относительно cwd) и оставляет `paired_effect_estimable` алиасом;
  `step_qc.R`, `modern_de_design_impl.R` и `time_course.R` используют общие
  функции, сохраняя прежние warning-коды, статусы и сообщения. Старые R-имена
  (`model_text`, `rewrite_formula_expr`, `modern_de_*`) сохранены обёртками.
- **Characterization/тесты.** До/вместе с переносом поведения добавлены
  `tests/test_core_refactor.py` (18 тестов: core-хелперы, совместимые алиасы,
  реестр шагов, сверка флагов с JSON-схемой, проводка R-модуля и CI) и
  `tests/test_design_spec.R` (разбор formula/contrast/paired, rank/aliasing,
  contrast-векторы, estimability, алиас `paired_effect_estimable`). Обновлена
  wiring-проверка `tests/test_paired_designs.py` под канонические имена.
  R-наборы (`test_paired_designs.R`, `test_qc.R`, `test_modern_de*.R`,
  `test_time_course.R`, `test_survival.R`, `test_de_comparison.R`,
  `test_cross_model.R`, `test_enrichplot_inputs.R`, `test_count_*.R`,
  `test_annotation_coverage.R`, `test_custom_annotation.R`) и полный Python
  suite (417 тестов) пройдены; R-прогон выполнялся на `eimb2` во временной
  копии без изменения серверного репозитория.
- **Гейты/CI.** В CI `r-tests` добавлен шаг `Rscript tests/test_design_spec.R`;
  `bin/check_r_coverage.R` измеряет `design_spec.R` с порогом 60% (ratchet).
  `rtrans_core/*.py`, `step_registry.py` и `test_core_refactor.py` добавлены в
  `ruff format --check`-guard (CI и `tests/test_static_analysis.py`), mypy
  allow-list и Python coverage (`--fail-under=70`, фактически ~77%).
  `tests/test_static_analysis.py`/`tests/test_core_refactor.py` проверяют
  проводку политики.

## 38. P2 issue #40: валидация time-course против limma-trend и глобальный FDR

- **Мультипликация.** Добавлен параметр `time_course.padj_scope`
  (`per_hypothesis` по умолчанию — прежнее поведение #23, `global` — BH по
  всем протестированным строкам gene × hypothesis/contrast). Валидация
  зеркалирована в `time_course.R`/`time_course_metadata.py`, JSON-схема,
  выбранный scope записывается в manifest (`config.padj_scope`,
  `thresholds.padj_scope`, `multiplicity.{method,scope,threshold,lfc_threshold}`),
  methods TSV (`padj_scope`, `multiplicity_scope`), HTML и учитывается при
  расчёте `padj`. Невалидные значения отклоняются явно.
- **Sensitivity diagnostics.** `tc_sensitivity_diagnostics()` формирует
  `time_course_sensitivity.tsv` (code/severity/scope/metric/value/threshold/
  detail/recommendation): residual df, покрытие временных точек, sparse/
  missing timepoints и group-cells, минимальный размер ячейки/выборки,
  число протестированных генов и итоговая `inferential_interpretation`.
  Warning-строки добавляются в `warnings` (`time_course_sensitivity_<code>`),
  переводят status в `ok_with_warnings` и в manifest помечают
  `sensitivity.inferential_support = "exploratory_only"`; чистый reference
  фикстур проходит без предупреждений (`standard_caution`). Таблица включена
  в план (`analysis_plan.py`) и manifest (file_sizes/check_results).
- **Валидация против limma-trend.** `benchmarks/time_course_limma_concordance.R`
  сравнивает base-R OLS и `limma::lmFit + eBayes(trend=TRUE)` на одной
  design matrix и шкале `log2(CPM+1)` (линейные single-coefficient гипотезы,
  BH внутри family) на fixture (6 генов × 12 образцов) и детерминированном
  synthetic realistic наборе (1500 генов × 36 образцов, 2 группы × 6 субъектов
  × 3 времени; seed 20261220). Отчёт/метрики/JSON сохранены в
  `docs/validation/concordance_{report.md,metrics.tsv,summary.json}`, сводка —
  в `docs/time_course_validation.md`. Результат: effect Pearson r=1.0;
  t-statistic r=0.997–0.999; direction agreement 1.0; significant Jaccard
  0.855–0.947; отличия p/FDR ожидаемы из-за empirical-Bayes moderation в
  limma. Ограничения (spline F-tests, random effects, limma-voom) описаны.
- **Тесты.** `tests/test_time_course.R` покрывает default/global scope,
  равенство pooled BH, отличия от per-family, sensitivity diagnostics для
  чистого/sparse дизайна, CLI manifest/methods/HTML/файлы; Python
  `tests/test_time_course_wiring.py` — валидацию scope, schema, plan outputs,
  наличие benchmark/validation отчётов. R-тесты и benchmark выполнены на
  `eimb2` в production env (R 4.5.3, limma 3.68.5).

## 39. P2 issue #41: масштабирование fixed subject effects и оценка random-effects

- **Scaling diagnostics.** В `design_spec.R` добавлены
  `PAIRED_FIXED_EFFECT_WARN_SUBJECTS=64`,
  `PAIRED_FIXED_EFFECT_WARN_COLUMNS=65`, `PAIRED_FIXED_EFFECT_WARN_CELLS=16384`
  и `paired_design_scaling(design, n_subjects)` (размеры матрицы/байты,
  коэффициент-порог, warning message). QC добавляет предупреждение
  `design_large_paired_fixed_effects` (metric n_subjects, threshold, пояснение
  про conditional within-subject inference и альтернативы) и записывает
  пороги в manifest thresholds; `modern_de` логирует warning и сохраняет
  `paired.large_fixed_effect_design`, `design_columns`,
  `design_matrix_bytes`, `design_scaling_warning` + `design_scaling` в
  design state/manifest. Порог не блокирует расчёт.
- **Benchmark и оценка альтернатив.** `benchmarks/paired_design_scaling.R`
  измеряет в изолированных R-процессах (peak RSS через `/proc/self/status`
  VmHWM) рост design matrix, QR и `lm.fit` для 8–256 paired subjects (2
  условия) и 8–128 repeated subjects (3 условия), проверяет full rank и
  estimability контраста; при наличии limma выполняет assessment
  `limma::duplicateCorrelation` + `lmFit(block=Subject, correlation=...)`
  (subjects 8–64, 300 генов). Результаты: `docs/validation/
  paired_design_scaling.{md,tsv,json}`. Решение и обоснование — в
  `docs/validation/paired_random_effects_assessment.md`: fixed subject effects
  остаются единственным поддерживаемым вариантом (`paired.subject_effect:
  fixed`), random/mixed не реализованы; duplicateCorrelation технически
  возможен в limma-пути, но меняет estimand на population-level random
  effects, требует guards для малых/несбалансированных выборок и отдельного
  opt-in режима/валидации; DESeq2/time_course не имеют random-effects движка
  в default environment.
- **Inference scope.** Документировано: fixed effects дают within-subject
  (conditional) оценки для наблюдаемых субъектов, не population-level
  variance/out-of-sample prediction; between-subject covariates, постоянные
  внутри subject, rank-deficient и отражаются как прежде.
- **Тесты.** `tests/test_design_spec.R` — границы порога (63 vs 64 субъекта);
  `tests/test_paired_designs.R` — QC и modern_de на 64 субъектах × 2 условия
  (128 образцов): full rank (65 колонок), estimable contrast, manifest/state и
  warning; `tests/test_paired_designs.py` — wiring/наличие benchmark и
  validation docs. R-тесты и benchmark выполнены на `eimb2`.

## 40. P2 issue #34: репрезентативные бенчмарки и калибровка ресурсов

- **Профиль.** Добавлен `benchmarks/profiles/representative.yaml`: 24 образца
  (12 control vs 12 treatment), 3 сбалансированные модели (`Condition`,
  `Batch`, `Group`), 2000 синтетических генов, 50 наборов по 20 генов,
  features `deseq2`, `limma_voom`, `limma_trend`, `plots`; `run_fixture.py`
  поддерживает его без изменений кода (docstring/README обновлены).
- **Серверный замер.** На `eimb2-internal` (production env, Snakemake 9.27.2,
  R 4.5.3, Python 3.12.16, `--cores 4`) прогон `representative` завершил
  41/41 шагов за 30.6 с; summary status `ok`, 40 benchmark jobs, 0 issues,
  0 unattributable/excluded; максимальный per-rule peak RSS 908.04 МБ
  (`modern_de_de`), по каждому правилу с настраиваемым `mem_mb` запас
  >=15x относительно запрошенного значения. Сырые сводки скопированы в
  `docs/validation/representative_workload/` (`benchmark_by_rule.tsv`,
  `benchmark_summary.tsv`, `benchmark_summary.manifest.json`,
  `benchmark_jobs.tsv`, `benchmark_summary.html`), снимок —
  `benchmarks/baselines/representative_measured_2026-12-20.yaml`, отчёт с
  калибровочной таблицей и ограничениями —
  `docs/validation/representative_workload_summary.md`.
- **Калибровка/дефолты.** `benchmarks/resource_defaults.yaml` переведён в
  `status: measured_conservative` с блоком `calibration` (baseline/report/
  raw_summary, measured peak, min headroom, политика
  `retained_conservative_requests`, `recommended_changes: none`). Дефолты не
  снижались: реальные исследования могут иметь больше генов/образцов/моделей
  и большие объёмы аннотаций; значения остаются консервативными запросами,
  пересматриваются только по новым измерениям. `measured_baseline.yaml`/шаблон
  дополнены ссылкой на representative (отдельный датированный baseline).
- **Deprecate `resources.mem_mb`.** Ключ не читался ни одним правилом:
  удалён из converter output (`bin/rtrans-params-to-yaml.py`) и
  `config/config.yaml`; в JSON-схеме остаётся с `deprecated: true` и
  пояснением для обратной совместимости; `config_validation.py` при наличии
  ключа добавляет warning `resources_mem_mb_deprecated` (exit code не
  меняется). `docs/configuration_reference.md` перегенерирован.
- **Тесты/доки.** `tests/test_benchmark_calibration.py` проверяет
  согласованность calibration/baseline/сырых метрик, профиль representative
  (24 образца/3 модели/2000 генов), deprecated-схему и warning для старого
  конфига, отсутствие `mem_mb` в новом config/converter; обновлены
  `tests/test_benchmarks_wiring.py` (status/calibration), 
  `tests/test_benchmark_fixtures.py` (representative), `benchmarks/README.md`,
  `docs/user_guide.md`, `docs/ru/user_guide.md`, `docs/validation/README.md`;
  `bin/check_docs.py` и `bin/gen_config_reference.py --check` проходят.

## 41. P2 issue #35: жизненный цикл кэша counts и адаптивная политика auto

- **CLI (`bin/rtrans-cache.py`, `workflow/scripts/rtrans_core/cache.py`).**
  `list` показывает записи/статусы/размеры/скрытые staging-каталоги; `info KEY`
  выводит manifest и проверяет SHA-256 `matrix.rds` (`--no-verify` отключает);
  `prune` поддерживает `--ttl-days`, `--max-bytes`/`--max-mb`,
  `--max-entries`, удаление invalid/incomplete (`--remove-invalid`) и старых
  `.tmp-*`/`.invalid-*`/`.prune-*` (`--clean-orphans`, `--min-age-seconds`);
  `--json` и `--cache-dir`/`--root`. `prune` по умолчанию dry-run; `--apply`
  удаляет атомарно: запись переименовывается в скрытый `.prune-<key>-...`,
  затем рекурсивно удаляется (при ошибке — rollback переименования). Без
  TTL/размерной/entry-политики prune отклоняется (exit 2). Порядок политик:
  invalid, TTL, max_entries, max_bytes; LRU по mtime файлов записи.
- **In-use safety / кэш-читатели.** `count_cache.R::counts_cache_load()`
  создаёт короткоживущий `.in-use-<pid>-<token>` маркер на время чтения и
  удаляет его на выходе (on.exit); `prune` пропускает записи с живым pid или
  свежим маркером (`lock-stale-seconds`), учитывает их в footprint и сообщает
  `skipped_in_use`/`target_met=false`. В `counts_cache_status_info` добавлен
  `auto_policy_hint` для маленьких входов (<64 КБ) с рекомендацией
  `counts.cache: "off"` для single-consumer/disjoint; поведение `auto`
  (остаётся дефолтом, fallback/repair) и политика задокументированы в
  `docs/cache_management.md`, `docs/user_guide.md`, `docs/ru/user_guide.md`,
  `docs/configuration_reference.md` (обновлённое описание `counts.cache`).
- **Run summary.** `run_manifest.py` собирает `counts_cache` из активных
  modern_de/QC/WGCNA манифестов и добавляет в `run_manifest.json` блок
  `cache_summary` (`reads`, `hits`, `misses`, `fallbacks`, `disabled`,
  `published_entries`, `input_bytes_total`, `input_bytes_avoided_by_hits`,
  `cache_bytes_reported`, `footprint` из `scan_cache`: entries/valid/invalid/
  in_use/total/orphan bytes).
- **Тесты.** `tests/test_cache_admin.py` покрывает scan/list/info (включая
  checksum mismatch), dry-run/apply TTL, max_entries, max_bytes LRU,
  in-use lock protection, очистку orphan, валидацию политик, `summarize_cache_usage`,
  CLI JSON/exit codes; `tests/test_run_manifest.py` — интеграцию `cache_summary`;
  `tests/test_count_cache.R` — маркер блокировки и `auto_policy_hint` (прогон
  на `eimb2`). `rtrans_core/cache.py` добавлен в mypy/format/coverage guard,
  `bin/rtrans-cache.py` — в format guard.

## 45. P3 issue #44: перспективный анализ мощности и размера выборки

- **Standalone-инструмент.** `bin/rtrans-power.py` + `workflow/scripts/power_analysis.py`
  (чистый Python stdlib, PyYAML только для YAML-конфигов; не входит в default
  DAG/схему/окружение). Детерминированная NB2 gamma-Poisson simulation с
  точными Poisson/t p-value и seed, производным от
  `sha256("rtrans-power:<version>:<seed>:<n>")`, для дизайнов `two_group`
  (pooled OLS contrast на log2(count+1)), `paired` (общий gamma frailty
  субъекта, paired t-тест разностей) и `multi_group` (group_means + zero-sum
  contrast, OLS contrast t).
- **Параметры/экспорт.** Явные dispersion/BCV или pilot counts (method-of-moments
  оценка с фиксацией отрицательного raw-значения как `phi=0` + warning;
  effect size из pilot не угадывается), baseline mean/group means, effect
  (log2FC/contrast), alpha, alternative, simulations, seed, n_per_group или
  sample_size поиск (n_grid/бисекция в bounds, явный статус
  `target_unreachable_within_bounds`). `--out-dir` пишет детерминированные
  `power_report.md`/`power_results.tsv` и `power_manifest.json` (resolved
  parameters + источники, assumptions/limitations, версии, SHA-256 входов/
  выходов, UTC timestamp); `--json` — сводка в stdout. Ошибки отсутствующих
  effect/dispersion/baseline — exit 1/2 с явными сообщениями.
- **Документация/тесты.** `docs/power_analysis.md`, пример
  `examples/power_analysis/example_config.yaml`; `tests/test_power_analysis.py`
  (35 тестов: критические значения t/p, моменты Poisson/NB2, pilot MoM,
  normal-approximation power reference, golden fixtures, детерминизм,
  монотонность, type-I калибровка, paired vs unpaired, alt ordering, contrast
  scaling/order, degenerate, grid/bisection/unreachable, export/manifest/hash/
  CLI/YAML/JSON/ошибки). R-код не менялся.

## 42. P3 issue #47: опциональный импорт featureCounts counts (вне DAG)

- **Граница пайплайна.** RTrans стартует с raw counts и не обрабатывает
  FASTQ/BAM. Для маршрута featureCounts добавлен опциональный standalone-адаптер
  `bin/rtrans-import-counts.py` + `workflow/scripts/counts_import.py`
  (Python stdlib + `rtrans_core`, без новых зависимостей); в Snakefile,
  `snakemake all` и окружение он не входит.
- **Входы/выходы.** `--format featurecounts-matrix` (объединённый вывод
  featureCounts) или `featurecounts-tables` (каталог per-sample таблиц),
  samples mapping TSV (`Sample names` + `count_column`/`File names` +
  метаданные) и gene annotation TSV (`gene_id`). Выход: канонический
  `counts/<sample><suffix>` (2 колонки без заголовка), `samples.tsv`
  (`Sample names` + метаданные), `import_manifest.json` (провенанс, SHA-256
  входов/выходов, параметры, версия/команда featureCounts из header-комментария,
  checks/warnings), опциональные `unmapped_annotation_genes.tsv` и HTML-отчёт.
- **Валидации.** Уникальность/непустота sample names и их взаимно-однозначное
  соответствие колонкам/файлам, обязательные колонки и формат featureCounts,
  уникальные gene ID и одинаковый порядок генов между таблицами, аннотация
  (неизвестные count ID — ошибка; annotation-only гены — явный список+warning
  или ошибка с `--require-all-annotation-genes`), NA/Inf/нечисловые/отрицательные
  значения отклоняются, дробные — `reject` по умолчанию или явный
  `round` с записью в манифест (как в `count_io.R`); непустой `--out-dir`
  не перезаписывается, ID не версионируются/не ремапятся молча.
- **Ограничения/тесты.** Только gene-level featureCounts (без Salmon/kallisto/
  tximport и без lengthScaledTPM); документация — `docs/import_counts.md`,
  синтетическая фикстура — `tests/fixtures/counts_import/`, тесты —
  `tests/test_counts_import.py` (включая проверку совместимости с
  `validate_workflow_config` и `counts_inputs` без R).

## 43. P2 issue #48: пресеты конфигурации и явная миграция default-enabled шагов

- **Пресеты (`preset: minimal|core|full`).** Определены в
  `workflow/scripts/step_registry.py` (`PRESET_SPECS`/`PRESET_NAMES`,
  `preset_flag_values`, `resolve_step_flags`, `effective_flag_value`,
  `migration_report`) как единственном источнике истины и раскрываются в
  канонические `steps.*` флаги без перечисления всех флагов в конфиге:
  - `minimal` — только базовый анализ: legacy `prepare`/`de` (если применимы
    к организму) и `modern_de` со стадиями; остальные отчёты/экспорт/QC/
    провенанс выключены;
  - `core` — `minimal` + legacy `heatmaps`/`indetails`/`kegg_viz`/`summaries`,
    `de_comparison`, `enrichplot_viz`, `qc`, `annotation_coverage`, `reports`,
    `run_manifest`;
  - `full` — все не-opt-in шаги: `core` + `de_excel`, `cross_model`,
    `gene_lookup`, `dashboard`, `publication` и все legacy-флаги
    `steps.enrichment.*` / `steps.expression_profiles.*`.
  Opt-in модули `wgcna`, `survival`, `time_course` пресетом никогда не
  включаются (нужны явный флаг и/или соответствующий блок/таблица); для
  `legacy: false` организмов legacy-шаги по-прежнему `not_applicable_for_organism`.
- **Приоритет и обратная совместимость.** Порядок разрешения флага:
  явный `steps.*` в конфиге > `preset` > исторический дефолт реестра. Явные
  флаги авторитетны и одинаково отражаются в `analysis_plan.json`
  (`flag_value`/`flag_source`: `config`/`preset`/`default`), DAG
  (`common.smk::step_enabled` использует `effective_flag_value`),
  `bin/check_results.py` (через `expected_from_config`/план) и конвертере.
  Конфиг без `preset` продолжает работать с прежними дефолтами; drift-снимок
  `tests/reference/repo_analysis_plan.json` не изменился.
- **Миграционный отчёт.** Для конфига без `preset` `migration_report`
  перечисляет все флаги, включённые дефолтом без явного значения
  (`default_enabled_steps`, `default_enabled_step_ids`, `message`):
  - в `analysis_plan.json` добавляется необязательный блок `migration`
    (и `preset` при выбранном пресете) только когда он применим; CLI
    `analysis_plan.py` печатает предупреждение в stderr, не меняя exit code;
  - `config_validation.validate_workflow_config` добавляет проверку
    `preset_config` и блоки `preset`/`migration` в validation report
    (`migration.default_enabled_steps`/`default_enabled_step_ids`/`message`,
    без изменения списка record-level `warnings`); `common.smk` и
    `bin/check_config.py` печатают секцию `migration`/`default_enabled_steps`
    (включая `--json`);
  - JSON-схема `workflow/schemas/config.schema.yaml` валидирует
    `preset: minimal|core|full|null`, fallback-валидация повторяет enum;
  - конвертер `bin/rtrans-params-to-yaml.py --preset <name>` пишет
    `preset:` и только явные переопределения из листа Advanced parameters /
    `WGCNA groups` (явные флаги остаются авторитетными над пресетом);
    без `--preset` вывод конвертера прежний (явные флаги без `preset`).
- **Тесты.** Новый `tests/test_config_presets.py`: раскрытие
  `minimal`/`core`/`full` (включая `legacy: false`), приоритет явных флагов
  над пресетом, комбинации отключения и `missing_prerequisite`, старый конфиг
  без пресета и миграционный отчёт (plan/validation/CLI/JSON `check_config`),
  согласованность схемы/валидации/плана/`check_results`/конвертера и
  `common.smk::step_enabled`.

## 44. P2 issue #53: масштабирование офлайн-отчётов без дублирования payload

- **Единый источник лимитов/усечений.** `dashboard.py` формирует
  `_dashboard_truncation_summary(payload)` (таблицы/volcano/heatmap:
  `total`/`shown`/`omitted`/`cap`/`strategy`, `n_truncated_*`, `any_truncated`)
  и кладёт блок в `payload.truncation`, `dashboard_data.json`,
  `dashboard.manifest.json`; UI показывает `#overview-truncation` и
  `#static-truncation-note` (статические таблицы/модели/методы/шаги также
  ограничены). `gene_lookup.py` пишет `payload`/`limits`/`truncation` в
  `gene_lookup.manifest.json` и `#payload-limits` в HTML. `compare_runs.py`
  пишет `limits` в `report`, а `limits`/`truncation` — в
  `compare_manifest.json`/HTML `#html-limits`; `--max-gene-rows` и
  `--html-max-rows` опционально ограничивают экспорт, `effect_gene_changes.tsv`
  и JSON пишутся потоково без `deepcopy`, HTML-таблицы/списки генов/проблем
  фиксируют усечение в `truncation.html`. `de_excel.py` пишет `limits` и
  `truncation` в per-model/joint манифесты и добавляет в `Summary` строки
  `limits`/`truncation_summary` (включая `formatted_cells` и `max_models`).
- **Staging/split-file режим (opt-in, file://).** `dashboard.py`:
  `write_dashboard(..., split_files=True)` (CLI `--split-files`) кладёт
  табличные чанки в `dashboard_chunks/dashboard_table_*.js` (JS-реестр
  `window.__RTRANS_DASHBOARD_TABLE_CHUNKS__`) и подключает их относительными
  `<script src>`; inline-маркер остаётся пустым, JS `decodeTableChunk` читает
  реестр. `dashboard_data.json` получает `payload_format: staged-split-v1`,
  `chunk_files`/`chunk_index`, у чанкованных таблиц `rows: []` и
  `_chunk_file/_rows_loaded/_chunk_encoding` — строки не дублируются. Все
  чанки входят в `manifest.files/file_sizes`, `manifest.payload` фиксирует
  режим/размеры/`rows_staged_once`. `gene_lookup.py`:
  `generate_gene_lookup(..., split_files=True)`/`--split-files` выносит main и
  чанки в `gene_lookup_embedded.js` + `gene_lookup_chunks/gene_chunk_*.js`
  (реестры `__RTRANS_GENE_LOOKUP_MAIN__`/`__RTRANS_GENE_LOOKUP_CHUNKS__`);
  `gene_lookup_data.json`/TSV остаются точным полным источником. Дефолтный
  inline-режим и контракты `files == [dashboard.html, dashboard_data.json]`
  сохранены.
- **Бенчмарк и регрессии.** `benchmarks/offline_reports_benchmark.py`
  (`generate_study`, `run_benchmark`, `simulate_browser_load_python/node`)
  гоняет детерминированное синтетическое исследование (модели × гены ×
  образцы) для dashboard/gene_lookup inline+split, compare export и de_excel;
  измеряет elapsed/tracemalloc peak/RSS (или явный `None`), размеры файлов,
  truncation и декодирование payload в Python и Node (если `node` нет —
  `status: unavailable`, без выдуманных чисел). Выходы:
  `offline_reports_benchmark.{tsv,json,manifest.json}`; smoke-тест
  `tests/test_offline_reports_benchmark.py` (<5 c). Split/truncation
  round-trip тесты добавлены в `tests/test_dashboard.py`,
  `tests/test_gene_lookup.py`, `tests/test_compare_runs.py`,
  `tests/test_de_excel.py`. Рекомендуемые лимиты и команды описаны в README
  (раздел «Масштабирование офлайн-отчётов») и `benchmarks/README.md`.

## 46. Issue #60: внешние источники генных семейств и шаг `gene_families`

- **Шаг и провайдеры.** Добавлены `steps.gene_families` (по умолчанию `true`,
  цель `gene_families_all`, правило `workflow/rules/gene_families.smk`,
  pure-Python `workflow/scripts/gene_families.py` и внешний wrapper
  `rule_gene_families.py`): провайдеры `hgnc_gene_groups` (HGNC complete set,
  multi-membership по `gene_group`/`gene_group_id`),
  `ensembl_paralogues` (Ensembl BioMart within-species paralogues для
  main/plants/fungi/metazoa датасетов, связные компоненты → семейства),
  `eggnog_og`/`pfam` (разбор `eggNOG_OGs`/`PFAMs` из уже кэшированного
  архива AmaranthusGDB без новой сети), `mapman_bin` (из кэша аннотаций),
  `custom_table` (TSV/GMT) и `import_orthogroups` (OrthoFinder wide, long
  `family_id`/`gene_id`, eggNOG-mapper TSV).
- **Кэш и провенанс.** Сырые загрузки/локальные копии лежат в
  `resources/annotation_cache/<code>/families/` с `.meta.json` (URL/архив,
  release, fetched_at, SHA-256, tool_version, fingerprint); повторный запуск
  переиспользует кэш без сети. `gene_families.ensembl_release` проверяет
  релиз BioMart и даёт явную ошибку при несовпадении. Несмаппленные и
  неоднозначные ID считаются в манифесте; при отсутствующем кэше аннотаций
  источники помечаются `unavailable`.
- **Выходы и интеграция.** `results/gene_families/{gene_families.tsv,
  family_index.tsv,gene_families.manifest.json}` (колонки
  `family_id, family_name, family_source, family_source_version, gene_id,
  gene_symbol`), конфиг-блок `gene_families:` в JSON Schema и
  `config_validation.py` (`sources`, `custom_table`, `import_orthogroups`,
  `ensembl_release`, `refresh`, `timeout`, `min_family_size`), проводка в
  `step_registry`, `analysis_plan`, `common.smk`, `check_results`,
  `run_manifest` (warnings источников), `rtrans-params-to-yaml.py` и
  `config/config.yaml`. Тесты: `tests/test_gene_families.py` (mock-провайдеры
  без сети, кэш/провенанс, release mismatch, Amaranthus tar-архив, MapMan,
  custom TSV/GMT, OrthoFinder wide/long, plan/config/validation).
- **Валидация.** Реальный парсер HGNC проверен на полном `hgnc_complete_set.txt`
  (17 077 322 байт, 60-генная подвыборка аннотации: 27 семейств, 78 членств);
  реальный Ensembl BioMart-провайдер проверен на S. cerevisiae (`fungi_mart`,
  `scerevisiae_eg_gene`, release 63: 20 367 строк паралогов, 16 332 ребра,
  1 семейство в 2-генной тестовой аннотации). На `eimb2-internal` полный
  e2e-прогон `ci_smoke` (33 шага, включая `gene_families`, `overview`,
  `check_results`, `check_run`, `check_e2e_fixture`) прошёл успешно. При этом
  выяснилось, что полногеномный human BioMart-запрос паралогов может долго не
  отвечать, поэтому `auto` для человека использует только HGNC, а Ensembl
  paralogues для человека добавляются явным `sources`; для остальных
  организмов/Amaranthus сетевые проверки доступны на сервере/CI, юнит-тесты
  используют локальные фикстуры.

## 47. Issues #61/#62: единый overview (`results/index.html`) и семейства в `gene_lookup`

- **Overview.** `steps.overview` (по умолчанию `true`, цель `overview_all`,
  правило `workflow/rules/overview.smk`, `workflow/scripts/overview.py` +
  `overview_template.html`) строит `results/index.html` и
  `results/overview/{overview.manifest.json,overview_data.json,findings.tsv,
  findings.json,family_summary.tsv}` только из активных manifest-declared
  выходов (план, модели, `gene_lookup`, `gene_families`, `cross_model`, `qc`,
  `annotation_coverage`, ссылки на существующие отчёты). Отчёт
  самодостаточный/offline (`<noscript>` fallback, без CDN), содержит обзор,
  находки (биология только inferential + QC/design/comparability/annotation/
  skip/truncation), браузер семейств с переключателем источника и карточками,
  сводку моделей и навигацию по отчётам. Находки имеют стабильный
  `finding_id`, severity, evidence, caveat, источник и deep-link; пороги/лимиты
  (`overview:` в схеме/валидации/конвертере) и все усечения записываются в
  манифест. `overview` выполняется до `run_manifest`, поэтому его артефакты
  входят в провенанс; `check_results` проверяет `overview` и `index.html`.
- **Gene lookup.** `gene_lookup.py` читает только объявленные в
  `gene_families.manifest.json` файлы, добавляет `families` в
  `gene_lookup_data.json`/манифест, пишет `gene_lookup/gene_families.tsv` и
  показывает в карточке гена секцию «Gene families» с якорем
  `family-<sha1(source\x1fid)[:12]>` и ссылкой `../index.html#<anchor>`;
  отсутствие/невалидность шага — явный статус/warning без синтеза членства.
  Существующие контракты `gene_lookup` (10 тестов + wiring) сохранены.
- **Тесты и документация.** `tests/test_overview.py`,
  `tests/test_gene_lookup_families.py`, `tests/test_gene_families.py`
  (интеграция форматов), обновлены план/снапшот, `check_results`, пресеты,
  документация: `docs/overview_and_gene_families.md`, README, user guides
  (EN/RU), `methods_and_limitations.md`, `developer_architecture.md`,
  сгенерированный `docs/configuration_reference.md`, отчёт валидации
  `docs/validation/family_sources_2026-12-21.md`. Полный Python suite:
  562 теста OK; CI проверяет Linux-прогон, включая e2e fixture.

## 48. Issue #83: gene-to-GO annotation tables and term descriptions (`GO.custom`)

- **Contract.** `organism.custom_gene_sets` accepts `format: go_annotation`
  (alias `gene_go`): `annotation` (local path/URL or
  `{path|url, filename?, sha256?}`) and optional
  `descriptions`/`description` in the George-compatible format
  `gene<TAB>GO:0000001,GO:0000002` and `term<TAB>description`; optional
  `namespace` (default `GO`), `sep`, `term_sep`, `header`/`descriptions_header`,
  `gene_id_column`/`term_id_column`, `descriptions_sep`,
  `annotation_sha256`/`descriptions_sha256`, `sha256`, `release`, `id_map`.
  URL pins use `pins.urls.<id>`/`pins.urls."<id>:annotation"` and
  `pins.urls."<id>:descriptions"`; SHA-256 pins use `<id>` and
  `<id>:descriptions`/`<id>:description`.
- **R implementation (`workflow/scripts/annotation_resources.R`).**
  `cust_parse_go_annotation_rows` and `cust_parse_go_descriptions` handle
  CRLF/LF, whitespace, UTF-8 BOM, `#` comments and optional headers;
  configurable separators/columns; `go:` prefix normalization and
  `^GO:[0-9]{7}$` validation; term trimming/deduplication. Malformed rows,
  empty genes, empty term lists and invalid GO identifiers are skipped with
  row-level warnings (line numbers) and counts (`n_invalid_rows`,
  `n_empty_genes`, `n_empty_terms`, `n_invalid_go_ids`, `n_duplicate_terms`).
  Missing descriptions fall back to the GO term ID
  (`n_terms_missing_description`, `missing_description_examples`).
  `cust_build_custom_gene_sets` applies the existing `id_map`/`lookup_ids`
  projection, writes `sets/<id>.tsv.gz` (`term_id, term_name, namespace,
  gene_id`), and records in `annotation.manifest.json`: both source SHA-256
  hashes/mtimes, release, `n_source_genes`/`n_mapped_source_genes`/
  `n_unmapped_source_genes`, `mapping_fraction`, `unmapped_examples`,
  `n_terms`/`n_genes`/`n_pairs`, and provenance roles
  (`go_annotation_source`, `go_descriptions_source`,
  `id_mapping_projection`). Local files are declared Snakemake inputs
  (`custom_annotation_local_inputs` in annotation rule, analysis plan,
  gene_panels, run_manifest) and included in the profile fingerprint
  (`custom_annotation_source_fingerprint` in `step_annotation.R`); URL
  downloads use the existing `_raw` cache/`.meta.json`/SHA-256 pin machinery.
- **Consumption.** `load_gene_set_collection()` consumes `GO.custom`
  transparently; modern DE and enrichplot ORA recognise `GO*` collection ids
  case-insensitively for GO minimum set sizes (`modern_de_genesets_impl.R`,
  `step_enrichplot_viz.R`).
- **Documentation and tests.** `docs/annotation_reproducibility.md`,
  `docs/user_guide.md`, `docs/configuration_reference.md`,
  `workflow/schemas/config.schema.yaml`; `tests/test_go_custom.R` (parser,
  pins, projection, manifest, clusterProfiler/enrichplot integration when
  available) and `tests/test_go_custom.py` (config/schema/pins/inputs/manifest
  bundle). Limitations: ORA does not propagate GO hierarchy; p-values depend
  on the supplied custom annotation and gene universe.

## 49. Issue #86: кастомный отбор/порядок генов, групповые сводки и компактные визуалы в `de_excel`

- **Опции/валидация/схема.** В `de_excel:` добавлены `include_genes`,
  `exclude_genes`, `gene_order_file` (TSV/CSV с явным `gene_id` и опциональными
  `action`/`order`), `group_column`, `compact_visuals` (по умолчанию `false`),
  `compact_visuals_max_rows` (100) и `compact_visuals_max_columns` (50).
  Схема `workflow/schemas/config.schema.yaml`, `config_validation.py`
  (`_validate_de_excel_config`) и `de_excel_lib/configuration.py` отклоняют
  неизвестные ключи, неверные типы, пустые/дублирующиеся/конфликтующие
  gene ID; сгенерирован `docs/configuration_reference.md`.
- **Отбор/порядок генов.** Новый модуль `de_excel_lib/selection.py`:
  include/order-file include строки ограничивают gene-level листы (per-model
  DE/Expression/группы; joint Top-N/Excluded_genes/LogFC/Padj/descriptive/
  профили/группы/heatmap), exclude/order-file exclude удаляют гены.
  Настраиваемый порядок применяется к строкам и отображаемому ранжированию
  Top-N/LogFC/Padj (статистика значимости не подменяется). Ошибки: дубликаты
  ID/строк/order, конфликт include/exclude, пустой/невалидный action/order,
  отсутствующий файл/колонка `gene_id`. Манифест содержит `gene_selection`
  (unmatched/excluded/capped ID, counts, capped_by_sheet, truncation flag) и
  `provenance.selection_files` с SHA-256/размером/числом строк; unmatched/
  excluded/capped также пишутся в Summary и warnings. `gene_order_file`
  добавлен во входы правила (`analysis_plan.py`/`common.smk`).
- **Групповые сводки.** Новый модуль `de_excel_lib/groups.py`: при заданном
  `group_column` строятся `Expression_group_CPM`/`Expression_group_log2CPM`
  (per-model) и `CPM_group_profiles`/`log2CPM_group_profiles` (joint) с
  `group_size`, `n_non_missing`, mean/median CPM и log2CPM. Только
  дескриптивная статистика без p-value/тестов; NA-политика явная (пропуски
  исключаются с `n_non_missing`, все пропуски → `NA`, log2CPM(CPM<=0) → NA,
  без zero-fill/pseudocount); неравные группы не взвешиваются; выборки с
  отсутствующими метаданными/группой исключаются с warning; отсутствующая
  таблица/колонка/группы — явная ошибка. Политика и состав групп фиксируются в
  Summary/манифесте `group_summary`.
- **Компактные визуалы (opt-in).** При `compact_visuals: true` добавляются
  inline sparklines (per-model `Expression_CPM`/`Expression_log2CPM` по
  выборкам; joint `LogFC_inferential` по моделям/методам) и микро-heatmap
  листы `Compact_log2CPM_heatmap` (per-model/joint) и
  `Compact_LogFC_heatmap` (joint, симметричная шкала вокруг 0) с документированными
  шкалами/легендами/NA-политикой. Ограничения `compact_visuals_max_rows`/
  `_max_columns` (0 отключает соответствующий визуал), усечение и capped ID
  пишутся в Summary/манифест (`compact_visuals`) и warning
  `compact_visuals_truncated`. При `false` листы/колонки/размер не меняются.
- **Тесты/документация.** `tests/test_de_excel.py` (openpyxl + проверка XML
  sparkline: custom selection/order/исключения, unmatched/excluded/capped,
  group mean/median/NA/неравные группы/descriptive-only, sparkline/heatmap
  presence/absence и safeguards, default без изменений, manifest provenance,
  ошибки конфига/ID/файла) и `tests/test_de_excel_wiring.py`
  (schema/validation/plan/doc anchors); новая страница `docs/de_excel.md`,
  обновлены README, `docs/user_guide.md`, `docs/developer_architecture.md`,
  `docs/architecture.md`.

## 50. Issue #85: несколько именованных custom GO-наборов и сводные таблицы обогащения по моделям

- **Конфигурация.** Опциональный шаг `steps.enrichment_summary` (default
  false, пресеты не включают) с явным блоком `enrichment_summary.sets`:
  упорядоченный список встроенных коллекций и объявленных
  `custom_gene_sets`/`GO.custom` id с опциями `label`, `models` (подмножество
  моделей), `min_set_size`, `max_set_size`, `top_terms` и `profile`
  (`ordering: sorted|clustered`, `pvalue_weighting: neg_log10_padj|none`,
  `pvalue_floor`, `cluster_jaccard_threshold`). Валидация
  `enrichment_summary_config` отклоняет дубликаты, неизвестные id
  коллекций/моделей, пустые списки и некорректные опции; порядок объявления
  сохраняется.
- **Реализация.** `workflow/scripts/enrichment_summary.py` (+
  `rule_enrichment_summary.py`, `workflow/rules/enrichment_summary.smk`,
  `enrichment_summary_all`, запись в `step_registry`/`analysis_plan`/
  `common.smk`/`check_results`/`run_manifest`/reports/overview). Читает только
  нормализованный кэш `sets/<id>.tsv.gz` (`term_id/term_name/namespace/gene_id`,
  общий с `load_gene_set_collection()`) и активные
  `modern_de.manifest.json`; сырые GMT/GO-форматы не парсит.
- **Расчёты.** Односторонний гипергеометрический ORA `P(X >= overlap)` с BH
  FDR внутри модель×набор; `direction_consistency=(de_up-de_down)/(de_up+de_down)`;
  `weighted_logfc = sum(weight*log2FC)/sum(weight)` с
  `weight=-log10(max(padj,pvalue_floor))` (или 1 при `none`); порядок
  `sorted` по `(padj,pvalue,term_id)` или `clustered` по связным компонентам
  Jaccard `>= cluster_jaccard_threshold`. Описательные two-sample модели
  явно `descriptive_no_pvalues`; пустые/несопоставленные наборы —
  `empty_collection`/`unmatched`/`empty_after_filter`; конфликты направлений
  по моделям — `direction_consensus=conflict`/`direction_conflict=TRUE`.
- **Артефакты.** `results/enrichment_summary/`:
  `enrichment_summary.tsv`, `top_terms.tsv`, `set_status.tsv`,
  `provenance.tsv`, `profile_index.tsv`, `direction_consistency.tsv`,
  `cross_model_terms.tsv`, `profiles/<slug>/<set>/profile.tsv`
  (+ `enrichment.tsv`, `profile_genes.tsv`), опциональная
  `enrichment_summary.xlsx` (через `de_excel_lib`/xlsxwriter) и
  `enrichment_summary.manifest.json` с хэшами коллекций/источников,
  provenance ID-маппинга, параметрами и списком файлов.
- **Документация и тесты.** `docs/enrichment_summary.md`,
  `docs/user_guide.md`, `docs/ru/user_guide.md`,
  `docs/methods_and_limitations.md`, `docs/developer_architecture.md`,
  `docs/configuration_reference.md`, `workflow/schemas/config.schema.yaml`;
  `tests/test_enrichment_summary.py` (валидация/план, два набора в одном
  фикстуре, counts/overlap/p-value/consistency/top-term ordering, empty/
  unmatched/descriptive/subset, provenance, workbook openpyxl) и
  `tests/test_enrichment_summary.R` (R-кэш/clusterProfiler на сервере, если
  доступен). Ограничения: описательные профили, ORA зависит от DE-списка/
  universe/аннотации, иерархия GO не распространяется, FDR не пулится между
  моделями/наборами; кастомные аннотации остаются experimental.

## 51. P2 issue #97: читаемая сводка плана (`rtrans plan --summary`)

- **Контракт CLI.** `rtrans plan --summary` (и `--format summary|json|yaml`)
  добавлен в `workflow/scripts/rtrans_cli/plan.py`; рендер вынесен в
  `workflow/scripts/rtrans_cli/plan_summary.py`. Это pure read-only view над
  готовым `analysis_plan.json` из `workflow/scripts/analysis_plan.py` — логика
  планирования не дублируется, `build_analysis_plan`/план используются как
  есть. `--summary` сам по себе не пишет `analysis_plan.json`/другие файлы;
  `--summary --out PATH` сохраняет тот же текст (как и `--format yaml --out`).
  Прежний контракт JSON (`--json`, `--stdout`, `--out`, путь по умолчанию)
  не изменён; `--format json` эквивалентен поведению по умолчанию; `--format
  yaml` печатает/сохраняет YAML без записи JSON-файла. Недопустимый формат —
  ошибка CLI (код `1`); `--json` несовместим с summary/yaml.
- **Содержимое сводки.** Детерминированный Markdown (без времени/случайных
  путей, кроме переданных пользователем аргументов в подсказках команд):
  организм/профиль и `profile_source`, `input_mode` (mode/source, feature-
  классы, статус аннотации), входные пути и counts-настройки, метрики датасета
  (число образцов/генов/файлов/байт из плана), модели (name/formula/
  coefficient/contrast/reference_levels/paired/correlation), активные
  `modern_de` features/методы и gene sets, политика `large_dataset`
  (configured/mode/active/reason_code/reason/пороги/триггеры/caps),
  `model_overrides` (changed_keys с effective-значениями, override/provenance
  sha256, предупреждения), предупреждения (профиль, migration, input mode,
  large dataset, overrides), полная таблица шагов со статусами `enabled`/
  `disabled`/`opt-in (not configured)`, флагом/источником и явными кодами/
  деталями причин пропуска (пропущенные шаги не опускаются), ожидаемые
  отчёты/HTML-точки входа/книги Excel/top-level и модельные манифесты/
  ресурсы/run manifest, а также рекомендуемые команды (`rtrans validate`,
  `rtrans run --dry-run`, `rtrans run`, полный JSON-план).
- **Тесты/документация.** `tests/test_plan_summary.py` (minimal/default/opt-in
  конфигурации с блоками peaks/UVF/clustering/survival/time_course/batch/
  merged, отключённые шаги, `model_overrides`/input mode/`large_dataset`,
  детерминизм и repeatability, read-only/no plan file changes, `--out`,
  `--format summary|json|yaml`, `--help`, ошибки формата/конфликтов,
  неизменность JSON-контракта); обновлены `README.md`, `docs/cli.md`,
  `docs/user_guide.md`, `docs/ru/user_guide.md`,
  `docs/developer_architecture.md`; `plan_summary.py` добавлен в mypy и
  ruff-format allowlist/CI.

## 52. Issue #94: `rtrans init` — минимальный каркас проекта

- **CLI.** `workflow/scripts/rtrans_cli/init.py` (`cmd_init`) подключён в
  `workflow/scripts/rtrans_cli/dispatch.py`, `bin/rtrans.py` и
  `python bin/rtrans.py --help`/`--version`. `rtrans init <project-dir>`
  создаёт `config.yaml`, `samples.tsv`, `counts/` (заглушки или ссылки на
  `--counts-dir`/`--counts-table`) и короткий `README.md`, печатает
  созданные файлы и следующие команды (`rtrans validate`, `rtrans plan`,
  `rtrans run --dry-run`, `rtrans run`); `--json` даёт машинный отчёт.
- **Конфигурация.** Минимальный `config.yaml`: `species`/`organism`,
  абсолютные пути (`results_dir`, `samples`, `counts`), одна модель с
  явными `formula`/`contrast` или `coefficient`, `preset: minimal` и явные
  `steps.*` (включён только `modern_de`; опциональные/legacy-шаги и блоки не
  добавляются). Явные флаги шагов также нейтрализуют флаги базового
  `config/config.yaml` при использовании сгенерированного файла как
  `--configfile` для `rtrans run`.
- **Интерактивность и защита.** Вопросы organism, counts path/format, samples
  source/template (`two_group`/`paired`) и comparison/contrast при TTY или
  `--interactive`; `--non-interactive`/`--yes` — детерминированные
  флаги/умолчания; `input_fn`/потоки инъектируются в `_run_init` для тестов
  без TTY. Непустые существующие файлы не перезаписываются без `--force` или
  явного подтверждения; существующие каталоги с посторонними файлами
  поддерживаются. Неверный organism, плохие пути counts/samples,
  несовпадение образцов и counts-файлов/колонок, конфликтующие флаги дают
  код `1` и понятную ошибку. `--from-excel` и `--excel-template` реализованы
  в §53 (issue #95).
- **Валидация.** Сгенерированный конфиг проверяется общим
  `config_validation.validate_workflow_config` и
  `analysis_plan.build_analysis_plan` (не второй схемой); при ошибке
  записанные файлы откатываются.
- **Документация и тесты.** `README.md`, `docs/user_guide.md`,
  `docs/ru/user_guide.md`, `docs/cli.md`, этот документ,
  `docs/developer_architecture.md`, `docs/architecture_refactor.md`;
  `tests/test_rtrans_init.py` (генерация/детерминизм, validate/plan/mock
  dry-run, paired, overwrite/`--force`/существующий каталог, organism/пути/
  counts/samples ошибки, интерактив через piped stdin/инъекцию, JSON,
  `--from-excel`).

## 53. Issue #93: минимальный входной контракт и безопасная раскладка проекта

- **Контракт.** Зафиксирован в `workflow/scripts/minimal_contract.py`: обязательные ключи `species`, `results_dir`, `samples`, `counts` (допускается `counts.dir` + `counts.suffix` или `counts.table`) и `models` (обязательные `name`/`slug`, опциональные явные `formula`/`coefficient`/`contrast`/`reference_levels`). Все остальные top-level секции описаны как необязательные с безопасными дефолтами: `parameters_file` (допускает `null`), пины аннотаций, `annotations`, `analyses_groups`, `wgcna_groups`, настройки обогащения/генных наборов, отчёты и все opt-in блоки. Схема `workflow/schemas/config.schema.yaml` и `workflow/scripts/config_validation.py` поддерживают counts каталог/таблицу.
- **Ошибки и подсказки.** Ошибки отсутствующих/неизвестных ключей дополняются описанием минимального контракта, списком обязательных/необязательных секций и ссылкой на пример; `rtrans validate --json`/`check_config.py --json` возвращают машиночитаемый отчёт с `minimal_contract`, сохраняя прежние exit code и текст; validation report успешного запуска также содержит `minimal_contract`.
- **Безопасные дефолты.** Opt-in шаги выключены по умолчанию с явными кодами (`disabled_by_config`/`not_configured`/`missing_prerequisite`). Без `parameters_file` legacy Excel-шаги (`prepare`, `de`, legacy enrichment/profiles/summaries) пропускаются с явным кодом `missing_legacy_parameters`; `modern_de_design`/`modern_de` не зависят от `prepare` и считают CPM из raw counts (`analysis_plan.py`, inputs/dependencies). Legacy/full конфигурации с `parameters_file` работают как раньше; reference snapshot плана репозитория не изменился.
- **Пример и тесты.** Добавлен минимальный пример `examples/minimal_project/` (`config.yaml`, `samples.tsv`, `counts.tsv`, `README.md`) с синтетическими данными; он проходит `rtrans validate` и `rtrans plan --stdout` офлайн без Excel/optional-блоков и проверяется в `bin/check_static.py`. `tests/test_minimal_contract.py` покрывает схему/контракт, отсутствующие и неизвестные ключи (включая `--json`), табличную/каталоговую формы counts, детерминизм плана примера, отсутствие скрытых legacy-требований, выключенные opt-in шаги и совместимость full/legacy. Обновлены `README.md`, `docs/user_guide.md`, `docs/ru/user_guide.md`, `docs/methods_and_limitations.md`, `docs/configuration_reference.md`.

  counts/samples ошибки, интерактив через piped stdin/инъекцию, JSON).

## 54. Issue #95: необязательный Excel-шаблон и импорт с диагностикой по ячейкам

- **Контракт.** Excel — только необязательный front-end для ручного ввода;
  канонические `config.yaml` + `samples.tsv` остаются воспроизводимым
  источником истины, а validate/plan/run книгу не читают. После импорта
  правки книги требуют повторного импорта.
- **Шаблон.** Команда `rtrans init --excel-template <path>` (без
  `PROJECT_DIR`, `--force` для перезаписи) и закоммиченный
  `examples/templates/rtrans_project_template.xlsx` создают чистую
  современную книгу (не legacy 14-листовой workbook): листы `Experiment`
  (organism/species/results_dir/counts_dir/counts_table/counts_suffix/
  formula/contrast/options, опциональные paired-поля), `Samples` (колонки,
  обязательна `Sample names`), `Models` (name, slug, formula, coefficient,
  contrast, reference_levels, paired, correlation, безопасные
  `model_overrides`), опциональный `Options` (допустимые метки для колонок
  Samples) и лист инструкций `README`. Стабильные заголовки, выпадающие
  списки/data validation (`openpyxl.DataValidation`), без макросов, внешних
  ссылок, формул и сетевых требований.
- **Импорт.** `rtrans init <dir> --from-excel <file>` реализован в
  `workflow/scripts/rtrans_cli/excel_project.py` и `init.py`: отображает
  листы в канонические `config.yaml`, `samples.tsv`, models/
  `model_overrides`/`paired`/`correlation` и заглушки/ссылки counts, затем
  использует общий `config_validation.validate_workflow_config` и
  `analysis_plan.build_analysis_plan` (без второй схемы). `--from-excel`
  несовместим с проектными флагами и `--interactive`; `--force` сохраняет
  защиту перезаписи; `--json` возвращает структурированные `diagnostics`.
- **Диагностика.** Ошибки имеют адрес ячейки/строки/колонки, например
  `Samples!C14: missing sample name`: отклоняются merged cells,
  отсутствующие/дублирующиеся/пустые заголовки и листы, отсутствующие
  колонки, неизвестные поля/колонки/предикторы/группы, дубли sample ID и
  имён/slug моделей, пустые обязательные ячейки, некорректные contrast/
  formula/boolean/options/correlation/model_overrides, формулы без
  кэшированного значения (openpyxl `data_only`: значение `None` — явная
  ошибка), макросы (.xlsm/VBA). Внешние ссылки не вычисляются и не
  загружаются (предупреждение, без сети).
- **Необязательная зависимость.** `openpyxl` импортируется лениво только в
  `--excel-template`/`--from-excel`; при отсутствии даётся явная ошибка без
  автоустановки/сети, а обычный `rtrans init` и остальные команды работают
  без `openpyxl`.
- **Документация и тесты.** `README.md`, `docs/user_guide.md`,
  `docs/ru/user_guide.md`, `docs/cli.md`, этот документ,
  `docs/developer_architecture.md`, `docs/architecture_refactor.md`;
  `tests/test_rtrans_excel_import.py` (структура шаблона/data validation,
  self-import, validate/plan/mock dry-run, множественные модели/paired/
  options/overrides/correlation, missing/duplicate sheets/headers/columns,
  duplicate sample/model IDs, unknown predictor/column, empty cells, merged
  cells, формула без cached value, bad organism/contrast/formula/boolean/
  options, overwrite/`--force`, JSON diagnostics, макросы/внешние ссылки,
  mocked отсутствие `openpyxl`).

## 55. P2 issue #98: `rtrans run` как основной entrypoint и скрытие Snakemake-целей

- **CLI.** `workflow/scripts/rtrans_cli/run.py` (`cmd_run`) делает `rtrans run`
  основным пользовательским entrypoint: без явной цели используется
  безопасная цель по умолчанию `all`; явные позиционные `TARGET` и сырые
  аргументы/цели Snakemake сохранены для advanced/custom использования.
  Добавлен `--project DIR`, который принимает проект `rtrans init`
  (`DIR/config.yaml`) или копию проекта RTrans (`DIR/config/config.yaml`) и
  передаёт найденный конфиг первым `--configfile` поверх базового
  `config/config.yaml` (взаимоисключающе с `--config`). Относительные пути
  конфигов/профиля разрешаются от каталога вызова и передаются абсолютными,
  Snakemake запускается из корня RTrans (команда собирается списком, без
  `shell=True`); сохранены `--cores`, `--configfile`, `--profile`,
  `--organism`, `--snakemake-arg`, аргументы после `--` и порядок
  configfile -> organism -> profile -> cores -> dry-run -> raw args ->
  target -> passthrough.
- **Контекст и dry-run.** Перед запуском печатается краткий resolved-контекст
  из `analysis_plan.build_analysis_plan`/`plan_summary` (организм/профиль,
  input mode, модели, число enabled/disabled/opt-in шагов, предупреждения
  profile/input_mode/large_dataset/model_overrides, выбранная цель, cores,
  Snakemake profile и каталоги результатов/логов/плана/run manifest);
  `--dry-run`/`-n` передаёт Snakemake `--dry-run` и явно сообщает, что задания
  не запускались. Планирование не дублируется.
- **Ошибки и коды возврата.** Отсутствующие `--project`/`--config`/
  `--configfile`, path-like `--profile`, неизвестный `--organism` и ошибки
  разрешения плана дают код `1` и понятную ошибку до запуска. Интерактивных
  подтверждений нет (CI-safe; `--yes`/`-y`/`--no-confirm` принимаются для
  скриптов). Код возврата Snakemake пробрасывается как есть; отсутствующий
  executable — код `127`. При ненулевом коде печатаются пути логов шагов,
  `.snakemake/log`, `analysis_plan.json`/`run_manifest.json` и подсказки
  `rtrans status --results <dir>` / `rtrans report all --results <dir>`.
- **Документация и тесты.** `README.md`, `docs/user_guide.md`,
  `docs/ru/user_guide.md` переписаны на golden path `rtrans init -> validate
  -> doctor -> plan --summary -> run --dry-run -> run` со ссылками на
  advanced/custom Snakemake-цели (`docs/cli.md` и тематические руководства);
  обновлены `docs/cli.md`, `docs/developer_architecture.md`,
  `docs/architecture_refactor.md`, `bin/rtrans.py`, `dispatch.py`,
  `common.py` (`--version`). `tests/test_rtrans_run_cli.py` покрывает цель по
  умолчанию `all`, порядок argv и passthrough, `--project` (оба layout),
  контекст/dry-run, ошибки config/project/configfile/profile/organism, коды
  возврата/127, подсказки логов/манифестов и `rtrans status`/`report`,
  `--yes`/`--no-confirm`/`--help`, отсутствие shell-инъекций; существующие
  `tests/test_rtrans_cli.py`, `test_rtrans_init.py`, `test_doctor.py`,
  `test_plan_summary.py` остаются зелёными.
