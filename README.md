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

# 2. Конфигурация из Excel-книги параметров (пример уже сконвертирован в config/)
python bin/rtrans-params-to-yaml.py examples/RTrans.parameters.xlsx --out-dir config

# 3. Проверка DAG
export PATH=/local/klimovKA/envs/rtrans/bin:$PATH
snakemake -n --cores 1

# 4. Шаги по отдельности
snakemake prepare --cores 1                 # Prepare(): Startup.Data.rds, CPMs.tsv
snakemake de_all --cores 4                  # DE для всех моделей из config.yaml
snakemake enrichment_all --cores 8          # обогащение (все БД и виды анализа)
snakemake all --cores 8                     # всё, что включено в config.yaml
```

## Конфигурация

`config/config.yaml` — единственная точка управления DAG:

- `species` — организм (`human`/`hsa`, `mouse`/`mmu`, ...);
- `counts.dir` + `counts.suffix` или `counts.table` — матрица counts;
- `samples` — таблица образцов (из листа «Sample setup»);
- `models` — список моделей `{name, slug}` для правил `de`/`enrichment`/…;
- `steps` — какие шаги включать (DE, heatmaps, inDetails, обогащение по БД и
  видам classic/trends, expression profiles, KEGG-визуализация, сводные отчёты,
  WGCNA);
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
  summaries.manifest.json                                # summaries
  ~ <Model>, results/                                    # рабочие каталоги legacy-шагов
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
`indetails_all`, `enrichment_all`, `kegg_viz_all`, `profiles_all`.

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

## Что уже работает

- [x] `prepare` — полный прогон `Prepare()` на примере `counts_data`
      (R 4.5.3 / Bioconductor 3.22).
- [x] `de` — `Analyze.GLM()` (edgeR QLF и др.) для модели, канонические
      `de_results.tsv`/`de_results.rds`.
- [x] Каркас правил для `heatmaps`, `indetails`, `enrichment` (classic/trends по
      7 базам), `kegg_viz`, `profile*`, `summaries` — обёртки над legacy-кодом.
- [ ] Сверка с эталонным прогоном старой версии, исправление несовместимостей
      legacy-шагов с современными пакетами.
- [ ] Новые возможности: DESeq2/apeglm, limma-voom, fgsea, GSVA, Quarto-отчёты,
      enrichplot, UpSet, msigdbr, актуальные базы обогащения, полный WGCNA.

## Лицензия

Оригинальный RTrans не содержал файла лицензии; форк сохраняет это состояние до
согласования с автором.
