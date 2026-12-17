# RTrans — Snakemake edition

RTrans — пайплайн анализа данных RNA-Seq (дифференциальная экспрессия,
обогащение геновыми наборами, визуализация, WGCNA). Оригинал:
[gskrasnov/RTrans](https://github.com/gskrasnov/RTrans) (Г. С. Краснов и др.,
ИМБ РАН). Этот репозиторий — форк
[Kiry921/RTrans](https://github.com/Kiry921/RTrans) с пошаговой миграцией на
Snakemake и современный стек R/Bioconductor.

- Исходный код RTrans сохранён в `legacy/` и используется как справочник и как
  рабочая реализация шагов на время гибридной миграции.
- Описание архитектуры, журнал миграции и статус — в
  [`docs/architecture.md`](docs/architecture.md).

## Требования

- Linux (разработка и запуск — на сервере `eimb2`; Snakemake под Windows нативно
  не работает).
- [micromamba](https://mamba.readthedocs.io/) или conda/mamba для окружения из
  `workflow/envs/rtrans.yaml` (R 4.5, Bioconductor 3.22, Snakemake 9).

## Быстрый старт

```bash
git clone https://github.com/Kiry921/RTrans.git
cd RTrans
git checkout snakemake

# 1. Окружение (один раз)
micromamba create -y -p /local/klimovKA/envs/rtrans -f workflow/envs/rtrans.yaml
# При медленном доступе к bioconductor.org:
#   BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co micromamba create ...
# Пост-фикс раскладки утилит для conda-пакета quarto (отчёты):
bash bin/postinstall-quarto-fix.sh /local/klimovKA/envs/rtrans

# 2. Конфигурация из Excel-книги параметров (пример уже сконвертирован в config/)
python bin/rtrans-params-to-yaml.py examples/RTrans.parameters.xlsx --out-dir config

# 3. Проверка DAG
export PATH=/local/klimovKA/envs/rtrans/bin:$PATH
snakemake -n --cores 1

# 4. Шаги по отдельности
snakemake prepare --cores 1                 # Prepare(): Startup.Data.rds, CPMs.tsv
snakemake de_all --cores 4                  # legacy DE (edgeR/DESeq2) для всех моделей
snakemake modern_de_all --cores 4           # DESeq2+apeglm, limma-voom/trend, fgsea, GSVA/ssGSEA, графики
snakemake enrichplot_all --cores 4          # современный слой ORA + enrichplot (dotplot/cnetplot/emapplot/heatplot, GSEA-графики)
snakemake enrichment_all --cores 8          # legacy-обогащение (все БД и виды classic/trends; WikiPathways GMT скачивается автоматически)
snakemake all --cores 8 --until reports_all               # всё до отчётов включительно
snakemake reports_all --cores 4             # Quarto HTML-отчёты по моделям и сводный (UpSet, fgsea)
snakemake all --cores 8                     # всё, что включено в config.yaml
```

Актуальный WikiPathways GMT (вместо файлов 2019 года) загружается правилом
`wikipathways_gmt` в `resources/wikipathways/wikipathways-current.gmt` с
метаданными релиза; правило `enrichment` для WikiPathways автоматически зависит
от него.

## Конфигурация

`config/config.yaml` — единственная точка управления DAG:

- `species` — организм (`human`/`hsa`, `mouse`/`mmu`, ...);
- `counts.dir` + `counts.suffix` или `counts.table` — матрица counts;
- `samples` — таблица образцов (из листа «Sample setup»);
- `models` — список моделей `{name, slug}` для правил `de`/`enrichment`/…;
- `steps` — какие шаги включать (DE, heatmaps, inDetails, обогащение по БД и
  видам classic/trends, expression profiles, KEGG-визуализация, сводные отчёты,
  WGCNA, modern_de, reports);
- `modern_de` — набор современных анализов (`features`: `deseq2`, `limma_voom`,
  `limma_trend`, `fgsea`, `ssgsea`, `gsva`, `plots`) и коллекции MSigDB
  (`gene_sets: [H]`);
- `wikipathways.gmt_file` — путь для автоматически скачиваемого текущего GMT
  WikiPathways (`resources/wikipathways/wikipathways-current.gmt`);
- `steps.enrichplot_viz` — отдельный слой современных ORA-визуализаций
  (GO BP, KEGG, Reactome, DisGeNET/NCG/DO через DOSE, MSigDB Hallmark;
  dotplot/cnetplot/emapplot/heatplot + running-ES GSEA-графики);
- `wgcna_groups` + `wgcna` — таблица признаков и параметры WGCNA (при наличии
  листа «WGCNA groups» в книге параметров включается конвертером);
- `parameters_file` — Excel-книга исходного формата: на время гибридной
  миграции `Prepare()` читает из неё расширенные и кастомные листы;
- `resources` — потоки/память по умолчанию.

Пересоздать `config/` из другой книги параметров:

```bash
python bin/rtrans-params-to-yaml.py path/to/RTrans.parameters.xlsx --out-dir config
```

## Пошаговые запуски и повторные прогоны

Каждый шаг — отдельное правило с явными входами/выходами в
`results/`:

```
results/
  Startup.Data.rds, CPMs.tsv, prepare.manifest.json     # prepare
  models/<slug>/de/de_results.tsv, de_results.rds, ...   # de
  models/<slug>/heatmaps/...                             # heatmaps
  models/<slug>/indetails/...                            # indetails
  models/<slug>/enrichment_<db>_<kind>/...               # enrichment
  models/<slug>/kegg_viz/...                             # kegg_viz
  models/<slug>/profile_<db>/...                         # profile
  models/<slug>/modern/...                               # modern_de (DE, fgsea, GSVA, plots)
  models/<slug>/enrichplot/ora_*.tsv, plots/...          # enrichplot_viz (ORA + графики)
  models/<slug>/report/model_report.html                 # Quarto-отчёт по модели
  reports/summary_report.html                            # сводный отчёт (UpSet, fgsea)
  wgcna/...                                              # WGCNA (если включена)
  summaries.manifest.json                                # summaries
  ~ <Model>, results/                                    # рабочие каталоги legacy-шагов
resources/
  wikipathways/wikipathways-current.gmt (+ .meta.json)   # актуальный WikiPathways GMT
  annotation_cache/                                      # Ensembl/OrgDb аннотация и кэш
```

Типовые сценарии:

```bash
# только один шаг для одной модели
snakemake results/models/m1c_vs_m1b/de/de.manifest.json --cores 1

# перезапустить конкретное правило принудительно
snakemake results/models/m1c_vs_m1b/de/de.manifest.json --cores 1 --forcerun de

# пересчитать обогащение после правки параметров в config.yaml
snakemake enrichment_all --cores 8 --rerun-triggers params

# выполнить всё до нужного шага
snakemake all --until enrichment_all --cores 8
```

Цели (target-правила): `all`, `prepare`, `de_all`, `heatmaps_all`,
`indetails_all`, `enrichment_all`, `kegg_viz_all`, `profiles_all`,
`modern_de_all`, `enrichplot_all`, `wgcna_all`, `reports_all`.

## Структура репозитория

```
Snakefile                      точка входа Snakemake
workflow/rules/                правила (*.smk)
workflow/scripts/              CLI-скрипты шагов и общие R-хелперы
workflow/envs/rtrans.yaml      закреплённое окружение
workflow/schemas/              JSON-схема config.yaml
config/                        сконвертированная конфигурация примера
bin/rtrans-params-to-yaml.py   конвертер Excel → config/
legacy/                        оригинальный код RTrans (справочник)
examples/                      пример книги параметров
counts_data/                   пример данных (84 образца, человек)
docs/architecture.md           аудит, архитектура, журнал миграции
```

## Что уже работает (проверено на `counts_data`, сервер `eimb2`)

- [x] `prepare` — полный прогон `Prepare()` (R 4.5.3 / Bioconductor 3.22);
      офлайн-аннотация генов (Ensembl GTF 116 + OrgDb) вместо `biomaRt`.
- [x] `de` — `Analyze.GLM()` (edgeR QLF) для всех 4 моделей примера, канонические
      `de_results.tsv`/`de_results.rds` + legacy Excel-отчёты.
- [x] `heatmaps`, `indetails` (314 файлов), `kegg_viz` (332 файла, штатный
      pathview), `summaries` (88 файлов), `profile_kegg`, `profile_reactome`,
      `profile_topgo`, `profile_go`, `profile_topgo_enriched` — проверено на
      `M1c vs M1b`.
- [x] `enrichment` — все classic- и trends-варианты для `M1c vs M1b`:
      GO (BP/CC/MF), KEGG, Reactome, WikiPathways (свежий GMT 20261211,
      991 путь), Disease Ontology, DisGeNET, NCG, topGO.
- [x] `modern_de_all` — DESeq2 + apeglm, limma-voom, limma-trend, fgsea (MSigDB
      Hallmark 2026.1), GSVA, ssGSEA, volcano/MA — все 4 модели.
- [x] `enrichplot_viz` — современный слой ORA (GO BP, KEGG, Reactome,
      DisGeNET/NCG/DO через актуальный DOSE, MSigDB Hallmark) и графики
      enrichplot: dotplot, cnetplot, emapplot, heatplot, running-ES GSEA-графики
      по топ-3 fgsea-наборам; панели встроены в Quarto-отчёты.
- [x] Автоматическая загрузка текущего WikiPathways GMT (`wikipathways_gmt`);
      KEGG/Reactome/GO/DOSE используют актуальные REST/Bioconductor-источники.
- [x] WGCNA-модуль — проверен скриптом и правилом Snakemake `wgcna_all` на
      тестовой таблице признаков (2000 генов, 3 признака, 13 модулей, 13 файлов).
- [x] `reports_all` — Quarto-отчёты по моделям (включая enrichplot-панели,
      встроенные как base64-PNG: 14/14/15/9 изображений) и сводный отчёт с
      UpSet и теплокартой NES fgsea.
- [x] Полный прогон `all` для всех 4 моделей примера (81 задача, ~20 мин на
      10 ядрах; 1 транзиентный таймаут KEGG успешно перезапущен; для сетевых
      правил добавлены `retries`). Итог: 23–25 манифестов на модель,
      enrichplot — 44/44/52/26 графиков.
- [ ] Сверка с эталонным прогоном старой версии (R 3.6 / Bioc ~3.10): solve
      старого окружения не собрался; проверки — функциональные на современном
      стеке.
- [ ] Полный прогон `all` на новых тестовых данных (следующий этап).

## Лицензия

Оригинальный RTrans не содержал файла лицензии; форк сохраняет это состояние до
согласования с автором.
