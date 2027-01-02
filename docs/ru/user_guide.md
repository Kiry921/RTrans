# RTrans — руководство пользователя (RU)

> Полное русскоязычное руководство пользователя. Англоязычные документы:
> [README](../../README.md) (краткий quick start), [user guide](../user_guide.md),
> [configuration reference](../configuration_reference.md) (генерируется из
> JSON-схемы), [methods & limitations](../methods_and_limitations.md) и
> [developer architecture](../developer_architecture.md).
> Подробный русскоязычный журнал миграции и архитектурных решений —
> [docs/architecture.md](../architecture.md). Индекс feasibility-заметок —
> [docs/feasibility/README.md](../feasibility/README.md).

RTrans — пайплайн анализа данных RNA-Seq (дифференциальная экспрессия,
обогащение геновыми наборами, визуализация, WGCNA). Оригинал:
[gskrasnov/RTrans](https://github.com/gskrasnov/RTrans) (Г. С. Краснов и др.,
ИМБ РАН). Этот репозиторий — форк
[Kiry921/RTrans](https://github.com/Kiry921/RTrans) с пошаговой миграцией на
Snakemake и современный стек R/Bioconductor.

- Исходный код RTrans сохранён в `legacy/` и используется как справочник и как
  рабочая реализация шагов на время гибридной миграции.
- Описание архитектуры, журнал миграции и статус — в
  [`docs/architecture.md`](../architecture.md).
- Статусы возможностей (`implemented` / `opt-in` / `experimental` /
  `feasibility-only`) и ссылки на актуальные разделы — в
  [README](../../README.md) и [methods & limitations](../methods_and_limitations.md).

## Требования

- Linux (разработка и запуск — на сервере `eimb2`; Snakemake под Windows нативно
  не работает).
- [micromamba](https://mamba.readthedocs.io/) или conda/mamba для окружения из
  `workflow/envs/rtrans.yaml` (R 4.5, edgeR 4.10.7 + limma 3.68.5, Snakemake 9);
  точные linux-64 сборки закреплены explicit-lockfile
  `workflow/envs/rtrans.lock.linux-64.txt` (проверяется
  `python bin/check_env_lock.py`, используется в CI-джобе `lockfile-e2e` и
  фиксируется в `run_manifest.json` → `environment.pinned_lock` + архив
  `runs/<run_id>/environment.pinned.lock.txt`);
  для Bioconductor-интеграции/Quarto-тестов CI использует отдельное pinned
  окружение `workflow/envs/rtrans-bioc-ci.yaml`, а для офлайн
  end-to-end Snakemake-прогона — минимальное pinned окружение
  `workflow/envs/rtrans-e2e-ci.yaml`.

## Быстрый старт

```bash
git clone https://github.com/Kiry921/RTrans.git
cd RTrans
git checkout snakemake

# 1. Окружение (один раз)
# Воспроизводимо по точным сборкам (explicit lockfile, linux-64):
micromamba create -y -p /local/klimovKA/envs/rtrans -f workflow/envs/rtrans.lock.linux-64.txt
# или из спецификации:
#   BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co micromamba create -y -p /local/klimovKA/envs/rtrans -f workflow/envs/rtrans.yaml
# Проверка соответствия спецификации и lockfile (выполняется и в CI):
python bin/check_env_lock.py
# Обновление lockfile после намеренного изменения workflow/envs/rtrans.yaml:
#   micromamba create -y -p /tmp/rtrans-lock -f workflow/envs/rtrans.yaml
#   { printf '# platform: linux-64\n@EXPLICIT\n'; micromamba list -p /tmp/rtrans-lock --explicit | grep '^https://'; } > workflow/envs/rtrans.lock.linux-64.txt
#   python bin/check_env_lock.py
# При медленном доступе к bioconductor.org:
#   BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co micromamba create ...
# Пост-фикс раскладки утилит для conda-пакета quarto (отчёты):
bash bin/postinstall-quarto-fix.sh /local/klimovKA/envs/rtrans

# 2. Конфигурация из Excel-книги параметров (пример уже сконвертирован в config/)
python bin/rtrans-params-to-yaml.py examples/RTrans.parameters.xlsx --out-dir config

# 3. Golden path через rtrans: validate -> doctor -> plan --summary -> run --dry-run -> run
export PATH=/local/klimovKA/envs/rtrans/bin:$PATH
python bin/rtrans.py validate config/config.yaml
python bin/rtrans.py doctor --config config/config.yaml
python bin/rtrans.py plan --config config/config.yaml --summary
python bin/rtrans.py run --dry-run --cores 1
python bin/rtrans.py run --cores 8

# 4. Проверка результатов и provenance
python bin/rtrans.py report all --results results --config config/config.yaml
python bin/rtrans.py report run --results results
python bin/check_run.py --results results --export-rocrate ro-crate   # optional RO-Crate 1.1 export
```

Повседневный путь — команды `rtrans` (см. также [cli.md](../cli.md) и
раздел «Конфигурация» ниже). Snakemake остаётся базовым движком и
используется напрямую только для advanced/custom целей или отдельных
опций; эквивалентные прямые цели по-прежнему доступны:

```bash
snakemake -n --cores 1                      # проверка DAG
snakemake annotations_all --cores 1         # скачать/обновить кэш аннотаций и TERM2GENE-наборов для организма
snakemake prepare --cores 1                 # legacy Prepare(): Startup.Data.rds, CPMs.tsv (только legacy-организмы)
snakemake qc_all --cores 1                  # QC и диагностика дизайна: results/qc/*.tsv, qc_report.html, qc.manifest.json
snakemake de_all --cores 4                  # legacy DE (edgeR/DESeq2) для всех моделей
snakemake modern_de_all --cores 4           # DESeq2+apeglm, limma-voom/trend, fgsea, GSVA/ssGSEA, графики (любой организм)
snakemake modern_de_design_all --cores 1    # стадия design/data: дизайн, counts, CPM, кэш аннотации
snakemake modern_de_de_all --cores 4        # стадия DE: DESeq2/limma/two-sample таблицы
snakemake modern_de_genesets_all --cores 4  # стадия gene sets: fgsea/GSVA/ssGSEA
snakemake modern_de_plots_all --cores 1     # стадия графиков (volcano/MA/log2fc)
snakemake de_excel_all --cores 1            # Excel-книги DE/CPM: per-model + совместная (Python/xlsxwriter, issue #27)
snakemake de_excel_joint_all --cores 1      # только совместная книга results/de_excel/ (Top-N, CPM/log2CPM, LogFC)
snakemake enrichplot_all --cores 4          # современный слой ORA + enrichplot (dotplot/cnetplot/emapplot/heatplot, GSEA-графики)
snakemake enrichment_all --cores 8          # legacy-обогащение (все БД и виды classic/trends; WikiPathways GMT скачивается автоматически)
snakemake all --cores 8 --until reports_all               # всё до отчётов включительно
snakemake reports_all --cores 4             # Quarto HTML-отчёты по моделям и сводный (UpSet, fgsea)
snakemake gene_families_all --cores 1       # внешние источники генных семейств: results/gene_families/
snakemake gene_lookup_all --cores 1         # offline-поиск/карточка гена по всем моделям: results/gene_lookup/
snakemake overview_all --cores 1            # единый offline-отчёт results/index.html + находки/семейства
snakemake all --cores 8                     # всё, что включено в config.yaml
```

Для не-модельных организмов (растения, грибы, дрожжи) legacy-шаги (`prepare`,
`de`, `enrichment`, `heatmaps`, `kegg_viz`, `profile`, `summaries`) не
запускаются: профиль организма имеет `legacy: false`, а `snakemake all`
собирает только modern-стек (`annotations → modern_de → enrichplot_viz →
reports`).

Актуальный WikiPathways GMT (вместо файлов 2019 года) загружается правилом
`wikipathways_gmt` в `resources/wikipathways/wikipathways-current.gmt` с
метаданными релиза; правило `enrichment` для WikiPathways автоматически зависит
от него.

## Конфигурация

### Golden path с `rtrans`: `init` -> `validate` -> `doctor` -> `plan --summary` -> `run --dry-run` -> `run`

Для нового минимального проекта каркас и основной путь выполняются командами
`rtrans` (issues #94/#96/#97/#98):

```bash
rtrans init my_study --non-interactive       # без флага — интерактивные вопросы на TTY
rtrans validate my_study/config.yaml
rtrans doctor my_study/config.yaml
rtrans plan --config my_study/config.yaml --summary
rtrans run --dry-run --project my_study --cores 1   # проверка DAG, задания не запускаются
rtrans run --project my_study --cores 4             # цель по умолчанию `all`
```

`rtrans init <project-dir>` создаёт `config.yaml`, `samples.tsv`, заглушки
counts в `counts/` (или ссылки на существующие входы `--counts-dir`/
`--counts-table` и `--samples`) и короткий `README.md` с точными следующими
командами. Сгенерированный `config.yaml` минимален и читаем: профиль
организма, одна модель с явными `formula`/`contrast` (или `coefficient`),
`preset: minimal` и явные флаги `steps.*` (включён только `modern_de`);
опциональные/legacy-блоки не добавляются. Проверка идёт через общий валидатор
(`config_validation.validate_workflow_config` / `analysis_plan.py`), без
отдельной схемы.

Интерактивный режим спрашивает organism, counts path/format, источник/шаблон
samples (`two_group` по умолчанию, `paired`), а также comparison/contrast;
для скриптов и тестов используйте `--non-interactive`/`--yes`. Флаги:
`--organism`/`--species`, `--counts-dir`/`--counts-table` (и
`--counts-suffix`), `--samples`/`--sample-template`/`--template`,
`--model-name`/`--model-slug`, `--formula`, `--coefficient`,
`--contrast FACTOR:NUMERATOR:DENOMINATOR` (или
`--contrast-factor`/`--contrast-numerator`/`--contrast-denominator`). Пути в
сгенерированном `config.yaml` абсолютные, поэтому validate/plan/run работают
из каталога RTrans и из любого рабочего каталога; печатаемые команды
запускайте из корня RTrans (или используйте `python bin/rtrans.py`).
Существующие непустые файлы не перезаписываются без `--force` или явного
интерактивного подтверждения (`y`); существующий каталог с посторонними
файлами обрабатывается аккуратно, посторонние файлы не трогаются. Неверный
organism, плохие пути counts/samples, несовпадение имён образцов и
counts-колонок/файлов и конфликтующие флаги дают понятную ошибку и код `1`.
Необязательный Excel-шаблон и импорт (issue #95) описаны ниже. Заглушки
counts — синтетические (не биологические данные), их
нужно заменить перед реальным запуском. Повседневные команды — через
`rtrans`; Snakemake нужен только для advanced/custom выбора целей или
переопределений. Подробности — в `rtrans init --help` и [cli.md](../cli.md).

`rtrans run` — основной пользовательский entrypoint (issue #98): без явной
цели запускает безопасную цель по умолчанию `all`; `--project DIR` принимает
проект `rtrans init` (`DIR/config.yaml`) или копию проекта RTrans
(`DIR/config/config.yaml`) и эквивалентен передаче конфига через
`--configfile`. Перед запуском печатается краткий resolved-контекст (организм/
профиль, input mode, модели/шаги, предупреждения, выбранная цель, cores и
каталоги результатов/логов), `--dry-run`/`-n` проверяет только DAG и явно
сообщает, что задания не запускались. Интерактивных подтверждений нет
(CI-safe; `--yes`/`--no-confirm` принимаются для скриптов); при ошибке
указываются логи/манифесты и предлагаются `rtrans status`/`rtrans report`.
`--cores`, `--configfile`, `--profile`, `--organism`, сырые опции Snakemake
(`--snakemake-arg TOKEN` или после `--`) и явные цели сохранены для
advanced/custom использования; см. `rtrans run --help` и [cli.md](../cli.md).
Snakemake — только базовый движок для advanced/custom целей и переопределений.

### Необязательный Excel-шаблон и импорт (issue #95)

Excel рекомендуется для удобного ручного ввода, когда это удобно, но он
является только необязательным front-end: канонические `config.yaml` и
`samples.tsv` остаются воспроизводимым источником истины для
`rtrans validate`/`plan`/`run`, CI и provenance. После импорта правки книги
требуют повторного импорта; Excel никогда не является обязательным runtime-
входом.

```bash
rtrans init --excel-template my_template.xlsx      # создать новый шаблон
rtrans init my_study --from-excel my_template.xlsx --json
rtrans validate my_study/config.yaml
```

Готовый шаблон `examples/templates/rtrans_project_template.xlsx` содержит
листы `Experiment` (organism/species/results_dir/counts dir/table/suffix,
формула/контраст по умолчанию, options, опциональные строки paired-дизайна),
`Samples` (колонки образцов/группы), `Models` (name, slug, formula,
coefficient, contrast, reference_levels, paired, correlation, безопасные
model_overrides), необязательный `Options` (допустимые метки для колонок
Samples) и лист инструкций `README`. В шаблоне есть выпадающие списки/data
validation и стабильные заголовки; макросы, внешние ссылки и сеть не
используются. Импорт компилирует книгу в те же канонические файлы и
прогоняет общий валидатор/планировщик. Блокирующие ошибки сообщаются с
точностью до ячейки/строки/колонки (например
`Samples!C14: missing sample name`) с кодом возврата 1; `--json` возвращает
структурированные `diagnostics`. Объединённые ячейки, отсутствующие/
дублирующиеся/пустые заголовки, отсутствующие листы, дубли sample ID или
имён/slug моделей, неизвестные предикторы/группы/колонки, пустые обязательные
ячейки, некорректные contrast/formula/boolean/options, формулы без
кэшированного значения и макросы отклоняются; внешние ссылки игнорируются с
предупреждением. Существующие непустые файлы проекта по-прежнему
перезаписываются только с `--force`. `openpyxl` — необязательная
зависимость, импортируемая лениво только для `--excel-template`/`--from-excel`;
установите её отдельно для работы с Excel, обычные команды без Excel
продолжают работать без неё.

`config/config.yaml` — единственная точка управления DAG:

- `species` — организм (`human`/`hsa`, `mouse`/`mmu`, `arabidopsis`/`ath`,
  `medicago`/`mtr`, `linum`/`lus`, `amaranthus`/`amahy`, `aspergillus`/`afm`,
  `neurospora`/`ncr`, `candida`/`cal`, `yeast`/`sce`);
- `organism` — профиль организма из `workflow/organisms.yaml`: строка
  (ключ/алиас) или mapping с `profile: <key>` и переопределениями
  (например, свой `ensembl.url`, `kegg.code`, `gene_sets`). Если не задан —
  определяется по `species`;
- `counts.dir` + `counts.suffix` или `counts.table` — матрица counts
  (`counts.table` — TSV с заголовком: первый столбец gene_id, остальные —
  имена образцов из `samples`); `counts.fractional_policy` — политика для
  нецелых counts: `reject` (по умолчанию: ошибка с перечнем значений) или
  `round` (явное округление, число/примеры затронутых значений пишутся в
  манифест и лог). `merge_samples_separator` (по умолчанию `,`; `""` или
  `null` отключает разбиение) задаёт разделитель составных имён образцов:
  существующий прямой файл `<sample><suffix>` имеет приоритет над суммой
  частей, и это правило одинаково для Snakemake DAG (`counts_inputs`),
  `modern_de` и WGCNA. `counts.cache` (`auto` по умолчанию, `"on"`, `"off"`)
  управляет общим кэшем валидированных raw counts между `modern_de_design`,
  QC и WGCNA: `auto` адаптивный (issue #59) — входы меньше
  `counts.cache_auto_max_bytes` (по умолчанию 1 MiB = `1048576`; `0`
  отключает bypass) читаются напрямую с `status="bypassed"` без
  fingerprint/публикации, а входы не меньше порога читают/публикуют кэш и при
  повреждённом/недоступном кэше явно предупреждают и переходят на прямое
  чтение; `"on"` игнорирует порог и требует корректный кэш (ошибка вместо
  fallback), `"off"` — только прямое чтение (значения `"on"`/`"off"` в YAML
  лучше брать в кавычки, т.к. YAML 1.1 трактует unquoted `on`/`off` как
  boolean). Для разовых/несвязанных (disjoint) нагрузок используйте `"off"`,
  для принудительного кэширования малых входов — `"on"`, иначе оставляйте
  `"auto"`; подробности — в разделе «Кэш валидированных raw counts
  (issue #10/#59)» и `docs/cache_management.md`;
- `samples` — таблица образцов (из листа «Sample setup»);
- `models` — список моделей `{name, slug}` для правил `de`/`enrichment`/…;
  у элемента модели можно явно задать дизайн `formula`, `coefficient` или
  `contrast`, `reference_levels` (см. раздел «Корректность расчётов»);
- `model_overrides` — валидируемые переопределения параметров по моделям
  (issue #92): mapping по slug модели (`models[].slug`), ограниченный явным
  whitelist безопасных ключей (`modern_de.features`/`gene_sets`,
  `de_comparison.*` пороги/consensus, `de_excel.*` пороги/`top_n`/лимиты/
  compact visuals). Приоритет: базовая конфигурация → значения профиля/
  умолчаний → `model_overrides`; глобальные входы/образцы/counts/ресурсы/шаги/
  дизайн моделей и другие модели не изменяются. Неизвестные модели/ключи,
  защищённые глобальные ключи, неверные типы/диапазоны и конфликты отклоняются
  с явными ошибками; пустой/`null` блок — явный no-op без изменения поведения.
  Эффективная конфигурация модели, diff, применённые overrides, SHA-256 и
  версия whitelist записываются в `analysis_plan.json`/`rtrans plan`,
  per-model манифесты, `run_manifest.json` и параметры отчётов; примеры,
  whitelist и непереопределяемые ключи — в
  [docs/model_overrides.md](../model_overrides.md);
- `consistency` — контрольные суммы Excel-книги и сгенерированных TSV (их
  пишет конвертер; при расхождении Snakefile/`check_config.py` останавливаются
  с просьбой перегенерировать `config/`);
- `steps` — какие шаги включать (DE, heatmaps, inDetails, обогащение по БД и
  видам classic/trends, expression profiles, KEGG-визуализация, сводные отчёты,
  WGCNA, modern_de, cross_model, gene_lookup, qc, run_manifest, reports).
  `steps.qc` по умолчанию `true`
  (QC доступен для всех организмов; отключается `steps.qc: false`);
  `steps.run_manifest` по умолчанию `true` (версионируемый `run_manifest.json`
  и архив `results/runs/`; отключается `steps.run_manifest: false`);
  `steps.gene_lookup` по умолчанию `true` (offline-поиск и карточка гена по
  всем моделям, `results/gene_lookup/`; требует `modern_de`, иначе
  `missing_prerequisite`; отключается `steps.gene_lookup: false`);
- `run_manifest` — необязательные опции шага провенанса: `collect_r_packages`
  (по умолчанию `true`), `rscript_timeout_seconds` (60), `env_file`
  (`workflow/envs/rtrans.yaml`); неизвестные ключи отклоняются схемой и
  `config_validation.py`;
- `de_excel` — необязательные опции современных Excel-книг DE/экспрессии
  (issue #27; `steps.de_excel` по умолчанию `true`, требует `modern_de`):
  `top_n` (по умолчанию `[5000, 1000, 100, 50]` — отдельные листы `Top_5000`,
  `Top_1000`, `Top_100`, `Top_50` в совместной книге), `padj_threshold` (0.05),
  `lfc_threshold` (1.0), `max_genes`/`max_models` (необязательные лимиты для
  контроля размера файла, `null` = без лимита), `max_formatted_cells` (35000 —
  лимит per-cell data bars). Фактические значения, ранжирование, обрезки и
  provenance пишутся в `Summary` и `de_excel.manifest.json`; с issue #86 также
  доступны `include_genes`/`exclude_genes`/`gene_order_file` (кастомный
  отбор/порядок генов с SHA-256 provenance и отчётом unmatched/excluded/capped
  ID), `group_column` (дескриптивные групповые mean/median CPM/log2CPM без
  p-value, явная NA-политика) и выключенные по умолчанию `compact_visuals`
  (sparklines/микро-heatmap с документированными шкалами и лимитами
  `compact_visuals_max_rows`/`compact_visuals_max_columns`; см.
  [docs/de_excel.md](../de_excel.md));
- `cross_model` — необязательные пороги/опции межмодельного шага:
  `padj_threshold` (0.05), `lfc_threshold` (1.0), `top_genes` (50),
  `max_intersections` (20), `min_common_genes` (10), `similarity_method`
  (`spearman`/`pearson`), `cluster_correlation_threshold` (0.5),
  `gene_cluster_k` (4); фактические значения пишутся в
  `results/cross_model/cross_model.manifest.json` и HTML-отчёт;
  `steps.cross_model` по умолчанию `true` (требует `modern_de`; иначе
  `missing_prerequisite`; отключается `steps.cross_model: false`);
- `qc` — необязательные пороги и переопределения QC (см. «QC эксперимента и
  диагностика дизайна»): `max_genes` (по умолчанию 500), `low_library_factor`
  (0.25), `high_library_factor` (4), `low_detected_factor` (0.25),
  `correlation_threshold` (0.5), `clustering_correlation_threshold` (0.5),
  `confounding_threshold` (0.8), `outlier_z` (3.5), `min_samples` (3),
  `pairing_columns` (список колонок-идентификаторов пар/блоков); фактические
  значения и правила пишутся в `results/qc/qc_thresholds.tsv` и отчёт;
- `paired` — необязательная декларация paired / repeated-measures дизайна
  (issue #22): `subject_column` (обязательная колонка `samples.tsv` с
  непустыми subject ID), `condition_column` (необязательная колонка
  условия/времени для диагностики пар), `design` (`auto`/`paired`/
  `repeated_measures`) и `subject_effect` (поддерживается только `fixed`).
  Модель может задать `paired: true|false`; по умолчанию производная формула
  получает subject как fixed effect (`~ Subject + Condition`), а явная формула
  должна включать `subject_column` при `paired: true`. Подробности, допущения
  и диагностика — в разделе «Paired и repeated-measures дизайны (issue #22)»;
- `modern_de` — набор современных анализов (`features`: `deseq2`, `limma_voom`,
  `limma_trend`, `fgsea`, `ssgsea`, `gsva`, `plots`) и коллекции генных
  наборов (`gene_sets`). Для животных с `msigdb: true` используется MSigDB
  (`[H]`); для растений/грибов/дрожжей значение `[H]` автоматически заменяется
  на коллекции из профиля организма (GO BP/CC/MF, KEGG, Plant Reactome,
  MapMan, WikiPathways и т. п.), либо можно указать свой поднабор коллекций.
  Расчёт разбит на независимо перезапускаемые стадии (`modern_de_design` →
  `modern_de_de` → `modern_de_genesets` / `modern_de_plots` → `modern_de`),
  см. раздел «Стадии modern_de (issue #9)»;
- `wikipathways.gmt_file` — путь для автоматически скачиваемого текущего GMT
  WikiPathways (`resources/wikipathways/wikipathways-current.gmt`);
- `steps.enrichplot_viz` — отдельный слой современных ORA-визуализаций
  (TERM2GENE-коллекции профиля через `enricher()`, а для животных — также
  ReactomePA/DOSE/MSigDB Hallmark; dotplot/cnetplot/emapplot/heatplot +
  running-ES GSEA-графики); неприменимые для организма базы попадают в
  `ora_summary.tsv` со статусом `skipped (not applicable for organism)`.
  Входы читаются только из активного `modern/modern_de.manifest.json`
  (поддерживаемые методы `deseq2_apeglm`, `limma_voom`, `limma_trend` и
  только объявленные `fgsea_*.tsv`); для two-sample descriptive-сравнений
  (`two_sample_log2fc_only`) enrichplot явно пропускается со статусом
  `skipped (descriptive comparison ...)`, а при выключенном `steps.modern_de`
  шаг не планируется и старые файлы из переиспользованного `results/` не
  подхватываются. Требует включённого `modern_de`;
- `wgcna_groups` + `wgcna` — таблица признаков и параметры WGCNA (при наличии
  листа «WGCNA groups» в книге параметров включается конвертером). WGCNA
  работает для любых организмов: legacy-организмы берут `results/CPMs.tsv`,
  не-legacy (растения/грибы/дрожжи/custom) — валидированные raw counts по
  таблице образцов (общий кэш counts или `counts.cache: "off"`, см. issue #10;
  с современным кэшем аннотаций); правило `wgcna_all`
  включено в `all` при `steps.wgcna: true` и заданном `wgcna_groups`;
- `parameters_file` — необязательная Excel-книга исходного формата (legacy):
  на время гибридной миграции `Prepare()` читает из неё расширенные и
  кастомные листы; для минимального контракта не требуется;
- `resources` — потоки/память по умолчанию.

### Минимальный контракт проекта (issue #93)

Канонический минимальный проект требует только пять ключей верхнего уровня:

- `species` — организм (`human`/`hsa`, `mouse`/`mmu`, ...); необязательный
  `organism` (профиль/алиас) разрешается из него или переопределяет его;
- `results_dir` — каталог результатов и `analysis_plan.json`;
- `samples` — таблица образцов TSV с первым столбцом `Sample names`;
- `counts` — каталог (`counts.dir` + `counts.suffix`) **или** одна матрица
  (`counts.table`, первый столбец `gene_id`); это альтернативные формы;
- `models` — непустой список; у элемента обязательны `name` и `slug`, можно
  явно задать `formula`, `coefficient`, `contrast` и `reference_levels`.

Все остальные секции необязательны и имеют безопасные значения по умолчанию:
`parameters_file` (legacy Excel), пины аннотаций (`organism.pins`,
`annotation_tsv_sha256`), `annotations`, `analyses_groups`, `wgcna_groups`,
настройки обогащения/генных наборов (`modern_de`, `wikipathways`,
`enrichment_summary`, `gene_families`, `gene_panels`, ...), отчёты (`reports`,
`reporting`, `dashboard`, `overview`, `publication`, `de_excel`,
`run_manifest`), `steps`/`preset` и все opt-in блоки (`wgcna`, `survival`,
`time_course`, `batch_sensitivity`, `advanced_clustering`,
`unwanted_variation`, `bias_diagnostics`, `merged_models`, `peaks_de`,
`paired`, `model_overrides`, ...). Opt-in шаги остаются выключенными с явными
кодами причин пропуска. Без `parameters_file` legacy Excel-шаги (`prepare`,
`de`, legacy enrichment/profiles/summaries) пропускаются с явным кодом
`missing_legacy_parameters`, а `modern_de` считает CPM из raw counts и не
требует книгу Excel.

В репозитории есть самостоятельный синтетический пример
[examples/minimal_project/config.yaml](../../examples/minimal_project/config.yaml)
без Excel-книги, opt-in блоков и сетевых загрузок:

```bash
python bin/rtrans.py validate examples/minimal_project/config.yaml
python bin/rtrans.py validate examples/minimal_project/config.yaml --json
python bin/rtrans.py plan --config examples/minimal_project/config.yaml --stdout
```

Ошибки отсутствующих/неизвестных ключей схемы и валидации перечисляют
минимальный контракт и необязательные секции; `--json` содержит
машиночитаемый блок `minimal_contract`. Для своего проекта скопируйте пример,
замените синтетические данные и поправьте пути относительно корня проекта
(см. [examples/minimal_project/README.md](../../examples/minimal_project/README.md)).

### Пресеты конфигурации (`preset: minimal|core|full`) и единый CLI

Вместо перечисления всех флагов `steps.*` в `config/config.yaml` можно задать
`preset: minimal`, `preset: core` или `preset: full` (issue #48): `minimal` —
базовый анализ (`modern_de`; применимые legacy `prepare`/`de` только при
заданном `parameters_file`, иначе пропуск с `missing_legacy_parameters`), `core` —
`minimal` + legacy heatmaps/inDetails/kegg_viz/summaries, `de_comparison`,
`enrichplot_viz`, `qc`, `annotation_coverage`, `reports`, `run_manifest`,
`full` — все не-opt-in шаги (включая `de_excel`, `cross_model`,
`gene_lookup`, `dashboard`, `publication` и legacy enrichment/expression
profiles). Приоритет: явный `steps.*` > `preset` > исторические дефолты
реестра; opt-in модули (`wgcna`, `survival`, `time_course`) пресетом не
включаются. Конфиги без `preset` работают как прежде, но в validation/plan
отчётах появляется миграционный отчёт (`migration`) со списком неявно
включённых по умолчанию шагов; конвертер поддерживает
`python bin/rtrans-params-to-yaml.py --preset <name>`. Полный список ключей —
в [configuration_reference.md](../configuration_reference.md).

Рекомендуемый golden path:
`init -> validate -> doctor -> plan --summary -> run --dry-run -> run`.

Единая обёртка `python bin/rtrans.py <command>` (или `bin/rtrans <command>`)
поддерживает `init`, `validate`, `doctor`, `plan`, `run`, `status`, `report`, `cache`,
`compare`:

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
python bin/rtrans.py compare RUN_A RUN_B --out-dir compare_out
```

Диагностика `validate` содержит файл/расположение (строка/колонка/ячейка, где
применимо), проблемное значение, ожидаемый тип/допустимые значения и конкретную
подсказку; JSON-режим (`--json`) остаётся машиночитаемым и стабильным.
`doctor` — read-only preflight: окружение (Python/R/Snakemake и обязательные
пакеты), counts и выравнивание колонок образцов, samples/метаданные, предикторы
моделей (отсутствующие/константные/NA), дубликаты ID, файлы аннотаций и
настроенных opt-in входов, записываемость каталога результатов. Он различает
блокирующие ошибки и предупреждения: ошибки дают код возврата `1`, только
предупреждения — `0` (или `1` при `--strict`), и никогда не скачивает данные,
не изменяет файлы и не запускает Snakemake. JSON содержит `ok`, `command`,
`strict`, `read_only`, `checks` (`category`/`status`/`detail`/`hint`),
`errors`, `warnings`, `error_count`/`warning_count`, `summary`.

`rtrans run` — основной пользовательский entrypoint (issue #98): цель по
умолчанию `all`, `--project DIR` для проекта `rtrans init` или копии проекта
RTrans, вывод resolved-контекста перед запуском (организм/профиль, input mode,
модели/шаги, предупреждения, цель, cores, каталоги результатов/логов),
`--dry-run`/`-n` только проверяет DAG (задания не запускаются), интерактивных
подтверждений нет (`--yes`/`--no-confirm` для скриптов), при ошибке
указываются логи/манифесты и предлагаются `rtrans status`/`rtrans report`;
сырые опции Snakemake и явные цели сохранены для advanced/custom
использования. Подробности опций и JSON-контрактов — в [cli.md](../cli.md);
прежние прямые команды (`bin/check_config.py`, `snakemake`,
`bin/check_results.py` и т. д.) остаются рабочими (Snakemake — базовый движок
для advanced/custom целей).

#### Читаемая сводка плана перед запуском (`rtrans plan --summary`, issue #97)

`python bin/rtrans.py plan --config config/config.yaml --summary` (синоним
`--format summary`) выводит детерминированный read-only Markdown-обзор того же
разрешённого плана анализа для проверки в терминале или вставки в issue/лог
запуска. Это чистое представление результата `analysis_plan.py` — логика
планирования не дублируется; файл `analysis_plan.json` и другие файлы не
пишутся, если явно не задан `--out PATH` (`--summary --out review.md`
сохраняет ровно тот же текст, что выводится в stdout). `--format json`
сохраняет прежний контракт полного JSON-плана (файл + stdout), `--format yaml`
печатает/сохраняет план в YAML без записи JSON-файла по умолчанию; семантика
`--stdout`/`--out`/`--json` для JSON не меняется.

Сводка включает: разрешённый организм/профиль и input mode (классы
feature ID, статус аннотации), пути входов и настройки counts, число образцов
и генов, модели (имя/формула/коэффициент/контраст/reference levels/корреляция),
активные `modern_de` features/методы и gene sets, состояние политики
`large_dataset` (пороги/срабатывания/ограничения), provenance/изменения/
предупреждения `model_overrides`, полную таблицу шагов (`enabled`,
`disabled`, `opt-in (not configured)`) с источником флага и явными кодами/
деталями причин пропуска (пропущенные шаги не скрываются), предупреждения
(профиль, migration, input mode, large dataset, overrides), ожидаемые отчёты/
HTML-точки входа, книги Excel, top-level/модельные манифесты, ресурсы и
run manifest, а также рекомендуемые следующие команды.

Рекомендуемая последовательность перед запуском:

```bash
python bin/rtrans.py init my_study --non-interactive
python bin/rtrans.py validate my_study/config.yaml
python bin/rtrans.py doctor my_study/config.yaml
python bin/rtrans.py plan --config my_study/config.yaml --summary
python bin/rtrans.py run --dry-run --project my_study --cores 1
python bin/rtrans.py run --project my_study --cores N
```

Для проекта с `config/config.yaml` используйте `--project .` (или
`--config config/config.yaml`).

Проверьте сводку и dry-run DAG перед производственным запуском; для opt-in
шагов без конфигурационного блока сводка показывает `not_configured` с
требуемыми ключами, а отключённые шаги — `disabled_by_config` с точным
флагом/источником.

### Единый organism-aware план анализа (`analysis_plan.json`)

Резолвинг профиля организма, моделей, включённых шагов, зависимостей между
ними, входов, версий/источников ресурсов, ожидаемых выходов и причин пропуска
вынесен в общий модуль `workflow/scripts/analysis_plan.py`
(`build_analysis_plan`, `write_analysis_plan`, CLI). Один и тот же план
используется:

- конвертером `bin/rtrans-params-to-yaml.py` (профиль, `modern_de.gene_sets`,
  шаги и проверка плана; рядом с `config.yaml` пишется информационный снимок
  `<out-dir>/analysis_plan.json`, не канонический runtime-выход);
- Snakemake DAG (`workflow/rules/common.smk`, `reports.smk`, `enrichplot.smk`,
  `wgcna.smk`, `Snakefile`): цели `*_all`, `all`, карты манифестов отчётов и
  входы правил строятся по плану; правило `analysis_plan` включено в `all`;
- отчётами Quarto: `report_params.json` / `summary_report_params.json`
  содержат необязательный компактный блок `analysis_plan` (включённые шаги,
  пропущенные шаги с причинами), который выводится в HTML-отчётах;
- `bin/check_results.py --config`: ожидаемые манифесты/отчёты берутся из
  `expected_outputs` плана.

Контракт и пути:

- **Версия схемы:** `schema_version: 1`.
- **Runtime-файл (канонический):** `<results_dir>/analysis_plan.json` — его
  пишет правило `analysis_plan` (цель `snakemake analysis_plan`) из
  эффективной конфигурации, включая merged `--configfile` override.
- **Снимок конвертера (не канонический):** `<out-dir>/analysis_plan.json` рядом
  с `config.yaml` (для справки; при ручной правке конфигурации актуален
  runtime-файл). Сгенерированный `config/analysis_plan.json` не хранится в
  VCS (issue #38); для проверки дрейфа плана из `config/config.yaml` +
  `workflow/organisms.yaml` используется фикстура
  `tests/reference/repo_analysis_plan.json` (см. `tests/reference/README.md`).
- **Детерминизм/хеши:** SHA-256 текстовых входов плана (`profile_source`,
  `resources.organism_profiles`, `annotation.manifest.json`, WikiPathways GMT)
  нормализует CRLF/CR → LF, поэтому одинаков на Windows/Linux; тест дрейфа
  сравнивает regenerated-план с фикстурой через line-ending-normalized SHA-256
  и JSON-сравнение.
- **CLI:**
  `python workflow/scripts/analysis_plan.py [--root .] [--config config/config.yaml] [--configfile override.yaml ...] [--out path]`
  (по умолчанию пишет `<root>/<results_dir>/analysis_plan.json`).

Основные поля плана: `organism` (разрешённый профиль: `profile_key`, `code`,
`name`, `legacy`, ...) и `profile_source` (файл
`workflow/organisms.yaml`/`config/organisms.yaml` + SHA-256), `models`,
`steps` (для каждого шага: `enabled`, `applicable`, `flag`,
`flag_value`/`flag_source`, `depends_on`, `inputs`, `outputs`,
`results_outputs`, `skip_reason`), `enabled_steps`, `dependencies`,
`skip_reasons`, `inputs` (эффективные `modern_de.features`/`gene_sets`,
таблицы/счётчики), `expected_outputs` (`model_manifests`, `top_manifests`,
`reports`, `resources`, `all_results_outputs`; пути относительно
`results_dir`), `resources` (`organism_profiles`, `annotation` с версией/
содержимым `annotation.manifest.json` и ожидаемыми источниками профиля,
`wikipathways` с метаданными GMT, `consistency` из конфигурации).

Для проверки перед запуском используйте `rtrans plan --summary` (read-only
Markdown-обзор того же плана; см. раздел CLI выше и [cli.md](../cli.md)).

Правила разрешения шагов:

- для профиля `legacy: false` (Arabidopsis и другие растения/грибы/дрожжи/
  `custom`) legacy-шаги (`prepare`, `de`, `heatmaps`, `indetails`, `kegg_viz`,
  `summaries`, `enrichment_*`, `profile_*`) не включаются даже при
  отсутствующих или явно `true` флагах `steps` — причина
  `not_applicable_for_organism`;
- явные `false`/`true` в `steps` учитываются для применимых шагов
  (`disabled_by_config`); `enrichplot_viz` требует `modern_de`, шаги,
  читающие legacy DE, требуют `de`, WGCNA требует `steps.wgcna: true` и
  непустой `wgcna_groups` (`missing_prerequisite`);
- WGCNA доступна для любого организма (включая `legacy: false` и `custom`):
  входы legacy-организмов — `CPMs.tsv`/`Startup.Data.rds`, остальных —
  аннотация + raw counts по `samples`;
- коды причин пропуска: `not_applicable_for_organism`, `disabled_by_config`,
  `missing_prerequisite`, `not_configured` (opt-in без своего блока),
  `missing_legacy_parameters` (legacy Excel-шаг без `parameters_file`),
  `not_required` (ресурсные правила, не нужные включённым шагам).

Пересоздать `config/` из другой книги параметров:

```bash
python bin/rtrans-params-to-yaml.py path/to/RTrans.parameters.xlsx --out-dir config
# необязательно: явно выбрать профиль организма (по умолчанию — species)
python bin/rtrans-params-to-yaml.py params.xlsx --out-dir config --species arabidopsis --organism arabidopsis
```

Правила авто-выбора моделей в `Sample setup` (`Models to Test = {auto}` или пусто):

- если среди столбцов-предикторов есть столбцы с `_vs_` (новые таблицы для
  растений/грибов/дрожжей, например `Atl_vs_Lev_control__root`,
  `Atl_drought_vs_control__stage1_root`), моделями считаются **только они**;
  метаданные/QC (`Название сорта`, `Условие`, `Орган/ткань`, `total_sequences`,
  `STAR_mapped_pct`, `pctGC` и т. п.) автоматически исключаются;
- если столбцов с `_vs_` нет (старые human/mouse-книги вроде
  `examples/RTrans.parameters.xlsx`), сохраняется прежнее поведение — все
  столбцы-предикторы становятся моделями;
- явный список `Models to Test` используется как задан.

Результат авто-выбора фиксируется конвертером в `consistency.model_selection`
(`mode`: `auto_vs`/`auto_all`/`explicit`, `selected`, `excluded`). Отчёт
валидации (`validate_workflow_config`, вывод `common.smk` при `snakemake -n` и
`bin/check_config.py`) показывает выбранные и исключённые предикторы, в том
числе при merged `--configfile`.

Для новых организмов в книгу можно добавить необязательный лист **`Organism`**
(ключ–значение, вложенные ключи через точку), например:

```text
parameter              value
profile                custom
code                   atlant
ensembl.source         custom
ensembl.local_path     /mnt/raid/.../atlant_chromosomes_published.gtf
annotation_tsv         /mnt/raid/.../Atlant.annotation.biomaRt.table.tsv
gene_sets              [interpro]
```

Конвертер объединит эти переопределения с профилем из
`workflow/organisms.yaml`; для профилей с `legacy: false` legacy-шаги в
`config.yaml` автоматически отключаются, а `modern_de.gene_sets` заполняется
коллекциями профиля. Готовый шаблон книги с листом `Organism` —
`examples/RTrans.parameters.organisms.xlsx`.

#### Лист `Model design` (дизайн моделей в Excel)

Необязательный лист **`Model design`** позволяет задать явный дизайн
моделей прямо в книге параметров (конвертер переносит поля в `models[]`
`config.yaml`, поэтому они не теряются при повторной конвертации).
Строки, начинающиеся с `#`, — комментарии. Заголовки нечувствительны к
регистру, пробелам и подчёркиваниям:

| Колонка | Назначение |
|---|---|
| `model` | имя модели из `Sample setup` (или её `slug`) |
| `formula` | R-формула без отклика, например `~ Condition + Age` |
| `coefficient` | явный коэффициент дизайна (например `Conditiontreatment`) |
| `contrast` | контраст в YAML/JSON: `{factor: Condition, numerator: treatment, denominator: control}` или список из 3 строк |
| `contrast_factor`, `contrast_numerator`, `contrast_denominator` | альтернатива `contrast` по отдельным колонкам (заполняются вместе) |
| `reference_levels` | референсные уровни: `Condition=control; Age=young` или YAML-мэппинг `{Condition: control}` |

Пример строки (коэффициент и контраст взаимно исключают друг друга):

```text
model       formula             coefficient        contrast_factor  contrast_numerator  contrast_denominator  reference_levels
Condition   ~ Condition + Age   Conditiontreatment  (пусто)          (пусто)             (пусто)               Condition=control
```

Неизвестное имя модели, дубликаты строк, неполный контраст или одновременное
задание `coefficient` и `contrast` останавливают конвертер с понятной ошибкой.
Готовый лист-шаблон с закомментированными примерами добавлен в
`examples/RTrans.parameters.organisms.xlsx`.

### Корректность расчётов и контроль целостности (P0)

По результатам аудита проекта устранены критические риски:

**1. Строгая проверка counts и объединение генов (`step_modern_de.R`).**
- Для per-sample файлов проверяются непустые уникальные `gene_id`
  (дубликаты — ошибка с перечнем), числовые конечные неотрицательные значения
  (NA/NaN/Inf/отрицательные/нечисловые токены — ошибка с номером строки и геном).
- Наборы генов во всех файлах должны совпадать; при отличии выводится
  сообщение, в каком образце сколько генов не хватает/лишних и примеры ID.
  Гены больше не теряются молча и не зависят от порядка образцов; NA никогда
  не заменяются нулём (`out[is.na(out)] <- 0` удалён).
- Для `counts.table` проверяются уникальность `gene_id` и столбцов образцов,
  отсутствие дубликатов/NA/отрицательных значений.
- Нецелые counts по умолчанию **отклоняются** (`counts.fractional_policy:
  reject`) с сообщением, в котором указаны число и примеры затронутых
  значений; молчаливое округление удалено. При явной настройке `round`
  значения округляются, а политика, число затронутых значений и примеры
  (ген/образец/исходное значение/округлённое) записываются в манифест
  (`counts_validation.fractional_counts`) и лог.
- Legacy-ветка `CPMs.tsv` валидирует уникальные непустые gene/sample IDs и
  числовые значения до выравнивания с raw counts: лишние raw-гены (которых
  нет в `CPMs.tsv`) явно отфильтровываются и их число/примеры пишутся в лог и
  `modern_de.manifest.json` (`legacy_cpm_alignment`), а CPM-гены, пропавшие из
  raw counts, и дубликаты/неоднозначные совпадения останавливают расчёт — они
  больше не превращаются в нулевые строки молча.
- Разделитель `merge_samples_separator` передаётся в `modern_de` и WGCNA
  так же, как в `counts_inputs`; приоритет «прямой файл образца важнее
  составных частей» единый для DAG и чтения counts.

**2. Явный дизайн модели и проверяемый эффект.**
- Для простой модели с одним коэффициентом (одна бинарная/числовая переменная)
  эффект однозначен. Если в формуле несколько коэффициентов (например,
  `~ Condition + Age`, фактор с 3+ уровнями, взаимодействия), расчёт
  останавливается с требованием явно указать `coefficient` или `contrast` —
  неявный выбор «последнего коэффициента» исключён.
- Поля модели в `config.yaml`:
  ```yaml
  models:
    - name: "Condition + Age"
      slug: condition_age
      formula: "~ Condition + Age"
      coefficient: "Conditiontreatment"   # или contrast вместо coefficient
      reference_levels: {Condition: control}
    - name: "Condition (treatment vs control)"
      slug: condition_treatment_vs_control
      formula: "~ Condition"
      contrast: {factor: Condition, numerator: treatment, denominator: control}
      reference_levels: {Condition: control}
  ```
  `reference_levels` задаёт референсный уровень факторов; `contrast` —
  числитель/знаменатель сравнения (поддерживается для моделей без
  взаимодействий). Для `DESeq2` и `limma-voom/limma-trend` один и тот же
  эффект автоматически отображается в их коэффициенты/контрасты.
- Перед расчётом проверяются: наличие предикторов в `samples`, константные
  предикторы, допустимость уровней/референсов/коэффициентов, наличие
  intercept, полный ранг матрицы дизайна (алиасинг/коллинеарность).
- Фактический дизайн (`design_formula`, `design_columns`, `effect_description`,
  `coefficient`, `deseq2_coefficient`, `contrast`, `reference_levels`,
  `predictor_info`, `samples_used`) и хеш проверяемой генной вселенной
  (`gene_universe_hash`, `gene_universe_hash_algorithm`,
  `gene_universe_size`, `gene_universe_definition`; issue #39) записываются в
  `modern_de.manifest.json` и выводятся в отчёте модели (таблица «Дизайн
  модели и проверяемый эффект»).
- DESeq2 LFC shrinkage: если проверяемый эффект (включая явный `contrast`)
  отображается на именованный коэффициент DESeq2, применяется `apeglm`
  (`de_deseq2_apeglm.tsv`). Если у контраста нет эквивалентного одиночного
  коэффициента, `lfcShrink(type="apeglm")` невозможен (ему нужен `coef=`),
  поэтому используется MLE log2FC без shrinkage, результат пишется в
  `de_deseq2_mle.tsv`, а в `modern_de.manifest.json` (`deseq2_shrinkage`)
  фиксируются запрошенный метод (`apeglm`), фактическая оценка (`MLE`),
  причина fallback и метка метода; отчёты Quarto и `enrichplot_viz` читают
  фактический файл/метку из манифеста, а не показывают ложный `apeglm`.

**3. Защита от смешения результатов разных запусков.**
- Перед записью новых результатов `modern_de`, `enrichplot_viz`, legacy-шаги
  (`step_legacy.R`, `step_de.R`, `step_summaries.R`) и WGCNA очищают свою
  каноническую папку от старых файлов.
- Манифесты содержат `file_sizes`; `bin/check_results.py` проверяет наличие
  каждого файла из манифеста, совпадение размера и отсутствие в папке файлов,
  не перечисленных в манифесте (stale/foreign).
- Отчёты `model_report.qmd` и `summary_report.qmd` больше не сканируют каталоги
  (`list.files()`/`list.dirs()`): они читают только файлы из манифестов шагов,
  включённых в текущей конфигурации; отсутствующие/изменённые файлы
  показываются отдельным предупреждением и не попадают в таблицы.
- `bin/check_results.py --config config/config.yaml` дополнительно строит
  полный список ожидаемых манифестов и HTML-отчётов по моделям и флагам шагов
  (отсутствующие каталоги/манифесты/отчёты — ошибка).
- `enrichplot_viz` не сканирует `modern/`: активный `modern_de.manifest.json`
  обязателен, проверяется на соответствие `model`/`slug`/организму, DE-источник
  выбирается только среди объявленных `files` (limma-trend-only поддержан),
  fgsea-графики используют только объявленные `fgsea_*.tsv` и статистику
  выбранной DE-таблицы; отсутствующие/изменённые артефакты и описательные
  сравнения фиксируются в `enrichplot.manifest.json` (ошибка или явный
  `skipped` с причиной). При `steps.modern_de: false` enrichplot не входит в
  цели/отчёты/ожидания `check_results`.

**4. Зависимости Snakemake и валидация конфигурации.**
- R-скрипты, общие хелперы (`common.R`, `annotation.R`, `plot_utils.R`),
  `config_validation.py` и шаблоны Quarto включены в `input` правил — их
  изменение вызывает пересчёт/пересборку.
- В `Snakefile` (через `common.smk`) при старте выполняется проверка
  `config.yaml` по `workflow/schemas/config.schema.yaml` (строгая: неизвестные
  ключи верхнего уровня/моделей/шагов запрещены), проверка уникальности
  `slug`/имён, наличия предикторов в `samples`, форматов `formula`/`contrast`/
  `reference_levels`. Ошибки выводятся списком с указанием пути/модели.
- Явно указанный профиль организма (`organism: ...` или `organism.profile`)
  должен существовать в `workflow/organisms.yaml`; молчаливый fallback на
  `species` при опечатке исключён (одинаково в `common.smk`, `common.R` и
  конвертере).

**5. Согласованность Excel / YAML / TSV.**
- Конвертер пишет в `config.yaml` блок `consistency`: SHA-256 исходной книги,
  сгенерированных `samples.tsv`/`params.tsv`/`annotations.tsv`/
  `analyses_groups.tsv`/`wgcna_groups.tsv` (с нормализацией переводов строк для
  кроссплатформенности) и сигнатуру списка моделей `name+slug`.
- При старте Snakefile и `bin/check_config.py` сверяют эти хэши и пути: правка
  Excel или сгенерированных TSV после конвертации, либо ручное изменение списка
  моделей без перегенерации даёт понятную ошибку с инструкцией перезапустить
  `bin/rtrans-params-to-yaml.py`. Поля дизайна моделей (`formula`,
  `coefficient`, `contrast`, `reference_levels`) можно добавлять в YAML
  вручную — сигнатура списка моделей от этого не меняется.
- При запуске с `--configfile` (Snakemake рекурсивно объединяет override с
  базовым `config/config.yaml`) эффективная конфигурация классифицируется:
  - **resource-only/execution override** (`results_dir`, `log_dir`,
    `resources`, `steps`, `reports`, ... — без изменения входов/моделей/
    организма/образцов): base-хэши `consistency` продолжают проверяться для
    эффективной конфигурации, поэтому правка Excel/TSV или списка моделей
    по-прежнему даёт ошибку;
  - **replacement experiment override** (изменены `species`, `organism`,
    `parameters_file`, `samples`, `models`, `annotations`, `analyses_groups`,
    `wgcna_groups`, `counts`, `merge_samples_separator`): чужие base-хэши не
    применяются. Если override сам задаёт `consistency` (например, файл,
    сгенерированный конвертером), проверяется он; иначе хэш-проверки явно
    помечаются как `waived` с причиной в отчёте, а эффективные `samples`/
    модели/ссылки на TSV валидируются напрямую.
- Отчёт валидации (`validate_workflow_config` возвращает dict; печатается
  `common.smk` в stderr при старте/dry-run Snakemake и `bin/check_config.py`)
  фиксирует режим override, эффективный дизайн (организм, counts, таблицы,
  модели с полями дизайна), выбранные/исключённые предикторы и статус каждой
  проверки (`passed`/`failed`/`missing`/`waived`). Осознанно отключить
  hash-проверки можно только явно: `consistency: {waived: true, reason: "..."}`
  (без причины — ошибка). `bin/check_config.py` поддерживает `--configfile`
  (повторяемый, с тем же рекурсивным merge) и `--json` для полного отчёта;
  одиночный `check_config.py path/to/config.yaml` (например,
  `trial/config.yaml`) валидируется как самостоятельная эффективная
  конфигурация.

Новые служебные команды/файлы: `bin/check_config.py`,
`workflow/scripts/config_validation.py`; проверка выполняется и автоматически
при каждом запуске Snakemake.

### Поддержка организмов (растения, грибы, дрожжи)

Профили организмов описаны в `workflow/organisms.yaml`:

| Профиль | Код кэша | Kingdom | Legacy | Источники аннотаций (modern) |
|---|---|---|---|---|
| `human`, `mouse`, `rat`, `fly`, `chimp`, `zebrafish`, `worm` | `hsa`, `mmu`, ... | animal | да | Ensembl GTF + OrgDb (GO), KEGG REST, ReactomePA/DOSE/MSigDB |
| `arabidopsis` | `ath` | plant | нет | Ensembl Plants GTF, org.At.tair.db, QuickGO (taxid 3702), KEGG REST (`ath`), Plant Reactome, PLAZA MapMan, WikiPathways |
| `medicago` | `mtr` | plant | нет | Ensembl Plants GTF, QuickGO (3880), Plant Reactome (Medicago), PLAZA MapMan, KEGG REST (`mtr` — при совпадении ID) |
| `linum` (YY5) | `lus` | plant | нет | Zenodo 4872894: GTF `lus.final.gtf.gz` (lenient-парсер), `GOannotation.gene.tsv` (GO BP/CC/MF), `KOannotation.gene.tsv` (KO→KEGG pathways) |
| `amaranthus` (v3) | `amahy` | plant | нет | AmaranthGDB v3: GTF, readable CSV (GO), eggNOG-mapper (KEGG pathways), Mercator4 (MapMan) |
| `aspergillus`, `neurospora`, `candida` | `afm`, `ncr`, `cal` | fungus | нет | Ensembl Fungi GTF, QuickGO по taxid, KEGG REST |
| `yeast` | `sce` | fungus | нет | Ensembl GTF, org.Sc.sgd.db, QuickGO (559292), KEGG REST (`sce`), WikiPathways |

Что делает правило `annotation_resources` (артефакт
`resources/annotation_cache/<code>/annotation.manifest.json`):

- строит `annotation.tsv` (`gene_id, symbol, description, biotype, entrez`) из
  GTF и OrgDb/функциональных таблиц;
- скачивает публичные источники в кэш `_raw/` (с retry, IPv4, защитой от
  скачивания >20 ГБ и быстрым пропуском заведомо медленных зеркал);
- собирает `sets/<collection>.tsv.gz` (`term_id, term_name, namespace, gene_id`)
  — готовые TERM2GENE/TERM2NAME коллекции для `enricher()`, `GSEA()`, fgsea,
  GSVA/ssGSEA;
- пишет статус каждой коллекции (`ok`, `skipped (...)`).

Правило `annotation_coverage` (цель `annotation_coverage_all`, по умолчанию
включено в `all`; отключается `steps.annotation_coverage: false`) измеряет
покрытие аннотаций и качество маппинга идентификаторов:

- `results/annotation_coverage/annotation_coverage.tsv` — по каждой
  коллекции/источнику (GO BP/CC/MF, KEGG, InterPro и коллекции профиля):
  статус и причина, число терминов/генов/пар, дубликаты пар, неоднозначные
  `term_id`, покрытие universe `annotation.tsv` и входного universe (ID из
  `counts.table` или первого образца counts с учётом `merge_samples_separator`),
  доля маппинга генов коллекции в `annotation.tsv`, размеры наборов
  (min/median/max) и число наборов после фильтра размеров (по умолчанию
  15–500), версия/источник;
- `identifier_mapping.tsv` — total/matched/missing/duplicate/ambiguous
  идентификаторы (`gene_id`, `symbol`, `description`, `biotype`, `entrez`,
  входной universe и коллекции) со знаменателями;
- `resource_versions.tsv` — версии/источники из `annotation.manifest.json`,
  `organism_profile.json`, кэша `_raw/` и версии R-пакетов (`GO.db`,
  `AnnotationDbi`, `data.table`);
- `annotation_coverage.html` — самостоятельный HTML-отчёт с пояснениями,
  знаменателями вида `(числитель / знаменатель)` и списком недоступных
  источников; `annotation_coverage.manifest.json` проверяется
  `bin/check_results.py --config`;
- недоступный источник **не считается нулём**: его статус сохраняется из
  манифеста (`skipped (...)`/`failed (...)`) или формируется явно
  (`not available (not configured in organism profile gene_sets)`), а
  числовые метрики остаются `NA`; пустая коллекция (файл есть, пар нет)
  получает статус `empty collection (0 pairs)` и реальные нули без деления на
  ноль. Это помогает отличить низкое обогащение из-за неполной аннотации
  (например, custom genome с одним InterPro) от отсутствия биологического
  сигнала.

Не-модельные организмы используют современный стек без legacy-шагов:
`modern_de` сам считает CPM по raw counts (`filterByExpr`), запускает
DESeq2/limma/fgsea/GSVA/ssGSEA по коллекциям профиля, `enrichplot_viz` строит
ORA-термы и графики по этим же наборам, а отчёты Quarto — organism-aware.

Если ваш набор counts использует другую сборку/пространство ID, переопределите
источник в `config/config.yaml`, например:

```yaml
organism:
  profile: medicago
  ensembl:
    source: custom
    url: "https://example.org/my_species.gtf.gz"
    filename: my_species.gtf.gz
    strip_version: true
    lenient_gtf: true
  gene_sets: [go_bp, go_cc, go_mf]
```

Для собственных/неопубликованных геномов предусмотрен профиль `custom`
(алиасы `other`, `unknown`): в `organism` можно указать `profile: custom`,
локальный GTF (`ensembl.local_path`) и таблицу аннотации в формате biomaRt
(`annotation_tsv`); `gene_sets` можно оставить пустым — тогда modern-стек
выполнит DE/графики/отчёты, а обогащение будет помечено `skipped`.

### Кастомные наборы генов и сопоставление ID/ортология (issue #28)

Помимо встроенных источников (`go_bp`/`kegg`/`interpro`/…), для любого
организма можно декларативно подключить свои коллекции обогащения (GMT или
TERM2GENE TSV/CSV) и сопоставление ID/ортологию (таблица или DIAMOND):

```yaml
organism:
  profile: custom
  code: atlant
  gene_sets: [interpro, lus_go_bp, lus_kegg, my_gmt]
  id_mappings:
    - id: lus_to_atlant
      method: diamond            # table | diamond
      query_fasta: /path/lus_proteins.faa       # источник ID коллекций (lus)
      subject_fasta: /path/atlant_proteins.faa  # целевой организм (Atlant)
      query_id_strip: "\\.[tp][0-9]+$"
      evalue: 1e-5
      max_targets: 1
      threads: 4
      mode: fast
    - id: curated_map
      method: table
      path: /path/lus_to_atlant.tsv
      from_column: from_id
      to_column: to_id
      score_column: bitscore
      score_direction: max
      max_targets: 1
  custom_gene_sets:
    - id: lus_go_bp
      label: "GO BP projected from Linum YY5"
      namespace: GO
      path: /path/GOannotation.gene.tsv
      format: term2gene
      gene_id_column: gene
      term_id_column: GO
      term_name_column: Description
      filter_column: level
      filter_values: [biological_process]
      id_map: lus_to_atlant
    - id: lus_kegg
      path: /path/KOannotation.gene.tsv
      format: term2gene
      gene_id_column: gene
      term_id_column: pathway
      term_name_column: description
      namespace: kegg
      id_map: lus_to_atlant
    - id: my_gmt
      path: /path/my_sets.gmt
      format: gmt
```

- `custom_gene_sets` пишут `resources/annotation_cache/<code>/sets/<id>.tsv.gz`
  (`term_id, term_name, namespace, gene_id`), которые автоматически
  используются fgsea/GSVA/ssGSEA и ORA (enrichplot). Поддерживаются локальные
  пути и URL, gzip, выбор колонок, namespace, фильтр по колонке; локальные
  файлы объявлены входами `annotation_resources`/плана.
- `id_mappings` задают `from_id` (ID исходной коллекции) → `to_id` (ID
  целевого организма). Для `method: diamond` `query_fasta` — протеом
  источника (например, lus), `subject_fasta` — протеом целевого организма
  (например, Atlant); запускаются `diamond makedb` + `diamond blastp --fast`
  (настраиваются `evalue`, `max_targets`, `threads`, `mode`, regex-обрезка
  ID транскриптов); результат кэшируется по SHA-256 входов/параметров/бинаря.
  Если `diamond` не установлен, статус явно `skipped (diamond executable not
  found: ...)`; при отсутствии/ошибке маппинга коллекция не подменяется
  старыми данными.
- `annotation.manifest.json` фиксирует `id_mappings` и расширенные статусы
  кастомных коллекций (`source_file/sha256`, `n_terms/n_genes/n_pairs`,
  `n_source_genes/n_mapped_source_genes/n_unmapped_source_genes`,
  `unmapped_examples`, `mapping_fraction`); `annotation_coverage` получает
  эффективный merged config (включая counts override) для корректного input
  universe. Если в `modern_de.gene_sets` задан явный список, добавьте туда
  кастомные id (или уберите его, чтобы использовался список профиля).

### Несколько именованных GO/генных наборов и сводные таблицы обогащения по моделям (issue #85)

Опциональный шаг `steps.enrichment_summary` (по умолчанию выключен, пресеты
его не включают) позволяет задать упорядоченный список коллекций — встроенных
(`go_bp`, `kegg`, ...) и объявленных `custom_gene_sets`/`GO.custom` — и
построить отдельные профили и сводные таблицы по выбранным моделям:

```yaml
steps:
  enrichment_summary: true

enrichment_summary:
  sets:
    - id: GO.custom
      label: Curated GO
      models: [condition_a, condition_b]   # необязательное подмножество моделей
      profile:
        ordering: clustered                # sorted | clustered
        pvalue_weighting: neg_log10_padj   # neg_log10_padj | none
        pvalue_floor: 1.0e-300
        cluster_jaccard_threshold: 0.25
    - id: kegg
  padj_threshold: 0.05
  lfc_threshold: 1.0
  min_ora_genes: 150
  ora_top_n: 300
  min_set_size: 5
  max_set_size: 500
  top_terms: 20
  excel: true
```

Запуск: `snakemake enrichment_summary_all --cores 1`. Дубликаты/неизвестные id
коллекций и моделей, пустой список `sets` отклоняются валидацией. Результаты
лежат в `results/enrichment_summary/`: `enrichment_summary.tsv`,
`top_terms.tsv`, `set_status.tsv`, `provenance.tsv`, `profile_index.tsv`,
`direction_consistency.tsv`, `cross_model_terms.tsv`,
`profiles/<slug>/<set>/profile.tsv` (+ `enrichment.tsv`, `profile_genes.tsv`),
опциональная `enrichment_summary.xlsx` и `enrichment_summary.manifest.json`.
Для каждой коллекции записываются источник, SHA-256 кэша/исходника и
provenance ID-маппинга; пустые/несопоставленные наборы, описательные
two-sample модели (без p-value) и конфликты направлений между моделями
показываются явно. Профили описательные: ORA p-value зависят от выбранных DE
генов, universe и аннотации, иерархия GO не распространяется, а
p-value-взвешенные значения и Jaccard-кластеры — детерминированные
описательные порядки, а не независимая валидация. Полный контракт:
[enrichment_summary.md](../enrichment_summary.md).

Медленные зеркала: при недоступности/низкой скорости источник пропускается со
статусом `skipped (...)`; файл можно положить вручную в
`resources/annotation_cache/_raw/` (например, `Ensembl2PlantReactome.txt`,
`quickgo_<taxid>.gaf`) или увеличить лимит в профиле
(`plant_reactome.max_seconds`). OrgDb-пакеты `org.At.tair.db` и
`org.Sc.sgd.db` включены в `workflow/envs/rtrans.yaml`; при медленном
bioconductor.org помогает `BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co`.

## Пошаговые запуски и повторные прогоны

Каждый шаг — отдельное правило с явными входами/выходами в
`results/`:

```
results/
  Startup.Data.rds, CPMs.tsv, prepare.manifest.json     # prepare (legacy-организмы)
  models/<slug>/de/de_results.tsv, de_results.rds, ...   # de
  models/<slug>/heatmaps/...                             # heatmaps (реальные файлы шага)
  models/<slug>/indetails/...                            # indetails
  models/<slug>/enrichment_<db>_<kind>/...               # enrichment
  models/<slug>/kegg_viz/...                             # kegg_viz
  models/<slug>/profile_<db>/...                         # profile
  models/<slug>/modern/...                               # modern_de (DE, fgsea, GSVA, plots, cpm_matrix.tsv)
  models/<slug>/modern/stages/modern_de_*.manifest.json  # stage-манифесты (design/de/genesets/plots)
  .modern_de_stages/<slug>/{design,de,genesets,plots}.rds # скрытые stage-состояния (issue #9)
  models/<slug>/de_comparison/...                        # de_comparison (сравнение методов DE, HTML/UpSet)
  models/<slug>/de_excel/de_excel.xlsx, de_excel.manifest.json  # Excel-книга модели (#27)
  de_excel/de_excel.xlsx, de_excel.manifest.json         # совместная Excel-книга по моделям (#27)
  models/<slug>/enrichplot/ora_*.tsv, plots/...          # enrichplot_viz (ORA + графики)
  models/<slug>/report/model_report.html                 # Quarto-отчёт по модели
  reports/summary_report.html                            # сводный отчёт (UpSet, fgsea, cross_model)
  cross_model/model_summary.tsv, gene_effect_long.tsv,  # межмодельный анализ (#17)
  cross_model/gene_effect_matrix_{inferential,descriptive}.tsv,
  cross_model/geneset_{nes,padj}_matrix.tsv,
  cross_model/significant_genes.tsv, intersection_summary.tsv, pairwise_overlap.tsv,
  cross_model/similarity_{inferential,descriptive}.tsv,
  cross_model/similarity_matrix_{inferential,descriptive}.tsv,
  cross_model/cluster_models_{inferential,descriptive}.tsv,
  cross_model/cluster_genes_inferential.tsv, warnings.tsv,
  cross_model/plots/*.png, cross_model.html, cross_model.manifest.json
  gene_lookup/gene_lookup.html, gene_lookup.manifest.json,  # поиск/карточка гена (#19)
  gene_lookup/gene_lookup_data.json, gene_index.tsv, gene_aliases.tsv,
  gene_lookup/gene_annotations.tsv, gene_de.tsv, gene_method_agreement.tsv,
  gene_lookup/method_agreement_overview.tsv, gene_model_status.tsv,
  gene_lookup/de_method_status.tsv, gene_expression_summary.tsv,
  gene_lookup/gene_wgcna.tsv, gene_external_links.tsv
  reports/... (для не-модельных тестов — в results_dir)
  summaries/summaries.manifest.json, ...                 # legacy summaries (Essential results и т. п.)
  qc/library_sizes.tsv, pca_*.tsv, mds_coordinates.tsv,
  qc/sample_correlations.tsv, sample_clustering.tsv,
  qc/metadata_gaps.tsv, pairing_*.tsv, confounding_associations.tsv,
  qc/design_rank.tsv, warning_summary.tsv, qc_thresholds.tsv,
  qc/plots/*.png, qc_report.html, qc.manifest.json       # QC (steps.qc)
  wgcna/...                                              # WGCNA (если включена)
  run_manifest.json                                      # run_manifest (steps.run_manifest)
  runs/index.json, runs/active_run.json                  # история/активный запуск
  runs/<run_id>/run_manifest.json, resolved_config.json,
  runs/<run_id>/analysis_plan.json, environment.lock.yaml  # архив запуска
  .legacy/~ <Model>, results/                            # скрытый scratch legacy-шагов
  .legacy/.locks/                                        # блокировки сериализации legacy-шагов
resources/
  wikipathways/wikipathways-current.gmt (+ .meta.json)   # актуальный WikiPathways GMT
  annotation_cache/<code>/annotation.tsv, sets/*.tsv.gz, annotation.manifest.json
  annotation_cache/_raw/                                 # кэш скачанных источников
```

Legacy-шаги пишут в скрытый `results/.legacy/` (там же остаются промежуточные
`analysis data.rds`, `DE.results.rds` и т. п. для downstream-шагов), а все
реальные файлы шага (включая подпапки) жёстко линкуются/копируются в
каноническую папку `results/models/<slug>/<step_key>/`. В манифестах теперь
относительные пути от канонической папки шага; `bin/check_results.py` проверяет,
что в каждой папке есть реальные файлы и все записи манифеста существуют.

### Стадии modern_de (issue #9)

`modern_de` разделён на независимо перезапускаемые Snakemake-стадии с
переиспользуемыми границами; цель `modern_de_all` и контракт
`results/models/<slug>/modern/modern_de.manifest.json` сохранены:

| Стадия | Правило / скрипт | Входы | Выходы (канонические) |
|---|---|---|---|
| design/data | `modern_de_design`, `step_modern_de_design.R` + `modern_de_design_impl.R` | samples, counts, аннотация, Prepare (`CPMs.tsv`/`Startup.Data.rds`) для legacy | дизайн/валидация, `cpm_matrix.tsv`, `stages/modern_de_design.manifest.json`, `.modern_de_stages/<slug>/design.rds` |
| DE methods | `modern_de_de`, `step_modern_de_de.R` + `modern_de_de_impl.R` | только design state | `de_deseq2_{apeglm,mle}.tsv`, `de_limma_voom.tsv`, `de_limma_trend.tsv`, `de_log2fc_only.tsv`, `stages/modern_de_de.manifest.json` |
| gene sets | `modern_de_genesets`, `step_modern_de_genesets.R` + `modern_de_genesets_impl.R` | design + DE state, annotation | `fgsea_*.tsv`, `gsva_*.tsv`, `ssgsea_*.tsv`, `stages/modern_de_genesets.manifest.json`; opt-in `camera_*.tsv`, `fry_*.tsv`, `roast_*.tsv`, `kegga_*.tsv`, `goana_*.tsv` (#77) |
| plots | `modern_de_plots`, `step_modern_de_plots.R` + `modern_de_plots_impl.R` | design + DE state (без gene-set стадии) | `plots/volcano_*`, `plots/ma_*`, `plots/log2fc_only.*`, `stages/modern_de_plots.manifest.json` |
| comparison/manifest | `modern_de`, `step_modern_de_manifest.R` + `modern_de_manifest_impl.R` | stage-состояния/манифесты | `modern_de.manifest.json` (совместимые поля + `stages`) |

- Общие хелперы стадий — `workflow/scripts/modern_de_shared.R` (CLI/state/
  manifest-инфраструктура); каждый stage-скрипт объявляет в `input` ровно те
  R-файлы, которые `source`-ит, поэтому правка `step_modern_de_plots.R`/
  `modern_de_plots_impl.R` перезапускает только plots + финальный манифест,
  правка DE-скрипта — DE и downstream (gene sets/plots/manifest), без
  пересчёта CPM/дизайна, а правка gene-set скрипта — только gene sets +
  manifest. Legacy RTrans methods (`legacy/RTrans_main_scripts/RTrans.methods*.R`)
  объявлены зависимостями legacy-правил, читаемые annotation.R legacy RefSeq
  таблицы — входом design-стадии (если файл есть); шаблоны `reports/*.qmd` и
  хелперы `report_params.py`/`analysis_plan.py` объявлены во входах
  report-правил.
- `step_modern_de.R` сохранён как обратно совместимая монолитная CLI-точка
  входа: очищает `modern/` и вызывает те же stage-функции in-process, выдавая
  те же канонические файлы и манифест (и те же stage-манифесты).
- `modern_de.manifest.json` по-прежнему содержит прежние ключи/эффекты/метки/
  `skipped`-статусы и список `files`; дополнительно добавлен блок `stages`
  (пути/статусы/файлы stage-манифестов). `bin/check_results.py` проверяет
  согласованность `modern/stages/*.manifest.json` с финальным манифестом
  (и обратно совместим со старыми манифестами без `stages/`).
- Цели стадий: `modern_de_design_all`, `modern_de_de_all`,
  `modern_de_genesets_all`, `modern_de_plots_all`; `modern_de_all` запускает
  всю цепочку до финального манифеста. Тесты:
  `tests/test_modern_de_stages.R` (R-паритет стадий/монолита, two-sample,
  skipped/missing, неизменность design/DE при перезапуске plots) и
  `tests/test_modern_de_stages.py` (план, DAG-контракты, check_results,
  reports-зависимости).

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
`modern_de_all`, `modern_de_design_all`, `modern_de_de_all`,
`modern_de_genesets_all`, `modern_de_plots_all`, `enrichplot_all`,
`annotation_coverage_all`, `wgcna_all`, `qc_all`, `cross_model_all`,
`gene_lookup_all`, `reports_all`, `run_manifest_all`, `analysis_plan`. Отчёт по
покрытию аннотаций можно пересобрать отдельно: `snakemake annotation_coverage_all
--cores 1` (выходы в `results/annotation_coverage/`).

Параметры Quarto-отчётов передаются не через длинные Base64-аргументы, а через
отслеживаемые JSON-файлы (правила `report_params` и
`summary_report_params`):
`results/models/<slug>/report/report_params.json` и
`results/reports/summary_report_params.json`. В JSON (`schema_version: 1`)
записаны `root`, `results_dir`, модель/организм и карта манифестов; Python
(`workflow/scripts/report_params.py`) и R-шаблоны проверяют схему, slug,
ключи шагов и пути (`*.manifest.json`, без управляющих символов). В Quarto
передаётся только короткий путь `-P params_file:<путь>`, поэтому сотни
моделей и длинные пути/Unicode не упираются в лимит длины аргументов ОС.
При изменении только манифеста пересобирается отчёт без пересоздания
JSON-параметров; при ручном рендере без Snakemake сохранён fallback на
старые параметры.

### Кэш валидированных raw counts (issue #10/#59)

Перекрывающиеся модели, QC и WGCNA многократно читают и валидируют одни и те же
count-файлы. `workflow/scripts/count_cache.R` (`read_counts_validated_cached`,
`counts_cache_build_fingerprint`, `counts_cache_load`, `counts_cache_publish`)
кэширует **только валидированную сырую матрицу** (гены × образцы, точные
значения/порядок, включая результат `counts.fractional_policy: round`) и отчёт
`counts_validation`; дизайн-зависимая фильтрация генов, CPM/нормализация и
аннотация остаются локальными для каждой модели/шага (design, QC, WGCNA).

- **Ключ кэша** (`cache_key`, SHA-256 от канонического JSON-фингерпринта;
  SHA-256 через `digest`, при его отсутствии — явный MD5-fallback с записью
  алгоритма в ключ/манифест): версия схемы кэша + версия читателя
  (`COUNT_IO_READER_VERSION`, `COUNTS_CACHE_READER_VERSION`) + SHA-256
  `count_io.R`/`count_cache.R`; фингерпринты фактически использованных
  count-файлов (нормализованный путь, размер, mtime, content hash) с учётом
  приоритета direct-file над merged-частями и `merge_samples_separator`;
  упорядоченное отображение образцов (sample → direct/merged части/колонка
  `counts.table`, порядок частей и файлов); merge-политика, `fractional_policy`
  и counts config (`dir`/`suffix`/`table`). Любое изменение файла/образцов/
  разделителя/политики/читателя инвалидирует ключ.
- **Хранилище:** `resources/cache/counts/<cache_key>/` (игнорируется git через
  `resources/cache/`; не попадает в канонический `results/`), файлы
  `matrix.rds` + `manifest.json` (ключ, полный fingerprint, reader
  version/hashes, `samples`, `n_genes`/`n_samples`, `genes_sha256`,
  `matrix_sha256`, `counts_validation`, `fractional_policy`, `created`,
  `input_files`/`input_bytes`). Запись идёт во временный скрытый каталог в том
  же хранилище и публикуется атомарным переименованием (`matrix.rds` +
  `manifest.json` появляются только вместе); при гонке двух процессов
  проигравший удаляет свой `.tmp-*` и использует готовую запись, а скрытые
  `.tmp-*`/`.invalid-*` никогда не считаются попаданием.
- **Проверка при чтении:** ключ/схема/fingerprint/reader hashes, checksum
  `matrix.rds`, размеры, точный порядок образцов и checksum порядка генов,
  наличие `counts_validation`. Повреждённый/неполный/нечитаемый кэш:
  - `counts.cache: auto` (по умолчанию) — явное предупреждение, статус
    `fallback` с причиной в `counts_cache`-блоке манифеста и лог-строке
    `Counts cache: ...`, прямое валидированное чтение и попытка
    карантина/перепубликации;
  - `counts.cache: "on"` — явная ошибка (без fallback);
  - `counts.cache: "off"` / `--no-counts-cache` — прямое чтение без обращений к
    кэшу (`status: disabled`).
- **Интеграция:** `modern_de_design` (и монолитный `step_modern_de.R`), `qc`,
  `wgcna` используют `read_counts_validated_cached()`; правило/CLI передают
  `--counts-cache <mode>`, а `count_cache.R` входит в DAG-входы
  (`script_list`) этих шагов. В манифестах `stages/modern_de_design.manifest.json`,
  `modern_de.manifest.json`, `qc.manifest.json`, `wgcna.manifest.json` пишется
  блок `counts_cache` (`status`: `hit`/`miss`/`fallback`/`bypassed`/`disabled`/
  `not_used`, `mode`, `cache_key`, `cache_entry`, `reader_version`, hashes,
  `hash_algorithm`, `published`, `input_files`/`input_bytes`/`cache_bytes`,
  `n_genes`/`n_samples`, `auto_policy`/`auto_policy_hint`, `reason`), а
  `counts_validation`, CPM/legacy-выравнивание и прочие контракты сохранены. Fallback кэша отражается в
  `run_manifest.json` (`fallbacks`, код `counts_cache_fallback`). При
  кэш-хите count-файлы не парсятся/не валидируются повторно (вычисляются
  только fingerprint'ы); кэш не является обязательным артефактом DAG и не
  добавляет stale-файлов в `results/`.
- **Адаптивный `auto` и прямой путь (issue #59):** `counts.cache: auto` для
  входов меньше `counts.cache_auto_max_bytes` (по умолчанию 1 MiB =
  `1048576`; `0` отключает bypass) выполняет прямое валидированное чтение без
  fingerprint/публикации (`status: bypassed`, структурированный `auto_policy`
  с порогом/размером/решением; каталог кэша не создаётся), а для входов не
  меньше порога использует обычный путь кэша с проверкой целостности и
  fallback. Явный `counts.cache: "on"` игнорирует порог и всегда требует
  корректный кэш; `"off"` (`--counts-cache off`) — только прямое чтение
  (`status: disabled`) и рекомендуется для одноразовых, single-consumer и
  крупных disjoint-нагрузок, где запись/фингерпринтинг не окупаются. Порог
  настраивается `counts.cache_auto_max_bytes` / `--counts-cache-auto-max-bytes`.
  `cache_summary` в `run_manifest.json` добавляет счётчик `bypassed` (не hit и
  не экономия); обоснование и пороги приёмки — в `docs/cache_management.md` и
  `benchmarks/baselines/counts_cache_auto_policy.yaml`.
  Воспроизводимый бенчмарк overlapping vs disjoint (время, I/O, память):
  `benchmarks/counts_cache_benchmark.py` + `benchmarks/counts_cache_benchmark.R`
  (см. `benchmarks/README.md`; требует R на сервере/CI, локально без R можно
  генерировать фикстуры и проверять суммаризацию Python-тестами).
- **Жизненный цикл кэша (issue #35):** `python bin/rtrans-cache.py list|info|prune`
  (`--json`, `--cache-dir`/`--root`; `info KEY` проверяет SHA-256 `matrix.rds`;
  `prune` по умолчанию dry-run, `--apply` — атомарное удаление через скрытое
  `.prune-*` переименование; политики `--ttl-days`, `--max-bytes`/`--max-mb`,
  `--max-entries`, удаление invalid/incomplete и старых скрытых staging
  каталогов). Читатели (`count_cache.R::counts_cache_load`) создают
  краткоживущие `.in-use-<pid>-*` маркеры, которые `prune` учитывает и
  пропускает занятые записи (`skipped_in_use`, `target_met=false` при
  недостижимой цели). `run_manifest.json` агрегирует `counts_cache` из
  активных манифестов в `cache_summary` (reads/hits/misses/fallbacks/disabled,
  `input_bytes_avoided_by_hits`, размер кэша и footprint). Подробности и
  политика auto/off — `docs/cache_management.md`; тесты —
  `tests/test_cache_admin.py` и `tests/test_run_manifest.py`.
- **Тесты:** `tests/test_count_cache.R` (хит/мисс, идентичность значений/
  порядка для per-sample/merged/table, инвалидация по содержимому/порядку
  образцов/разделителю/политике/читателю, direct-file precedence, атомарная
  публикация, повреждённый кэш/fallback/строгий режим, bypass),
  `tests/test_counts_cache_wiring.py` (схема/конфиг/план/правила/скрипты/CI/
  .gitignore/R-syntax), `tests/test_counts_cache_benchmark.py`; в существующих
  R-тестах design/QC/WGCNA добавлены проверки `counts_cache`, а кэш-каталог
  изолируется через `RTRANS_COUNTS_CACHE_DIR`.

### QC эксперимента и диагностика дизайна (`qc`, цель `qc_all`, `steps.qc`)

Шаг `workflow/scripts/step_qc.R` (правило `workflow/rules/qc.smk`, по
умолчанию включён в `all`, отключается `steps.qc: false`) даёт обозримую
сводку до интерпретации результатов и сохраняет все образцы для ревью (ничего
не удаляется и не импутируется молча; флаги носят рекомендательный характер):

- **counts**: читаются через общий `count_io.R` (`read_counts_validated_cached`
  / `read_counts_validated`: без NA/zero-fill, политика
  `counts.fractional_policy`, `merge_samples_separator`, приоритет direct-file;
  общий кэш валидированных counts с блоком `counts_cache` в манифесте — см.
  «Кэш валидированных raw counts (issue #10)») по `samples`/`counts` для любых
  организмов;
- **библиотеки/гены**: `library_sizes.tsv` — размер библиотеки, число
  детектируемых генов (`count > 0`), доля генов, `log10`; флаги
  `library_size_outlier` (0 или < `low_library_factor` / > `high_library_factor`
  медианы) и `detected_genes_outlier` (0 или < `low_detected_factor` медианы);
- **PCA/MDS**: `pca_coordinates.tsv`/`pca_variance.tsv` (prcomp на top-
  variable log2(CPM+1) генах, до `qc.max_genes`, по умолчанию 500) и
  `mds_coordinates.tsv` (классический MDS/PCoA `cmdscale` по евклидовым
  расстояниям); при <2 образцах, <2 вариабельных генах или нулевой дисперсии
  шаг не падает, пишет `skipped`/`NA` и предупреждения `low_sample_count`,
  `insufficient_variable_genes`, `few_variable_genes`; флаг `pca_outlier` —
  робастное z-отклонение расстояния до центроида в PC-пространстве;
- **корреляции/кластеризация**: `sample_correlations.tsv` (Pearson по
  выбранным генам, NA для нулевой дисперсии сохраняются),
  `sample_correlation_summary.tsv` (средняя/медианная/мин/макс, ближайший
  образец), флаг `low_sample_correlation` (< `correlation_threshold`);
  `sample_clustering.tsv` — average-linkage иерархическая кластеризация по
  `1 - Pearson`, разрез на высоте `1 - clustering_correlation_threshold`,
  `dendrogram_order`, ближайший сосед; флаг `singleton_cluster` для
  одиночного кластера при `n >= 4`; PNG-графики в `qc/plots/`;
- **пропуски метаданных**: `metadata_gaps.tsv` (по колонкам: число пропусков,
  уникальных, тип, константность) и `sample_metadata_gaps.tsv` (по образцам);
  флаги `metadata_missing`, `empty_metadata_column`,
  `constant_metadata_column`, `incomplete_metadata`; образцы и метаданные
  сохраняются как есть;
- **парность**: правило — кандидатом является колонка с ID-подобным именем
  (`id|subject|patient|donor|individual|animal|mouse|plant|pair|block|replicate`)
  или явно указанная в `qc.pairing_columns`, если в ней есть повторяющиеся
  непустые значения; также сообщаются группы образцов с полностью идентичным
  профилем метаданных; `pairing_summary.tsv`/`pairing_groups.tsv`, флаги
  `pairing_detected`/`repeated_metadata_profile` (severity `info`);
- **конфаундинг**: `confounding_associations.tsv` для всех пар метаданных:
  Spearman для numeric-numeric, Cramer's V для categorical-categorical,
  correlation ratio eta^2 для mixed; флаги `confounding_strong` (>= порога
  `confounding_threshold`, по умолчанию 0.8) и `confounding_complete`
  (>= 0.999 или детерминированное/вложенное отображение уровней);
- **ранг дизайна**: `design_rank.tsv` по `config$models[]` (formula / derived
  name, coefficient, contrast, reference_levels): `model.matrix` на полных
  строках предикторов, `design_rank`/`design_columns`/`residual_df`,
  `aliased_columns`, `constant_predictors`, `effect_status`; флаги
  `design_rank_deficient`, `design_constant_predictor`,
  `design_ambiguous_effect`, `design_predictor_missing`,
  `design_contrast_invalid`/`design_coefficient_missing`/`design_formula_invalid`
  и info `design_incomplete_cases` (в QC все образцы остаются, но дизайн-
  диагностика, как и модели, считает полные строки);
- **единая сводка**: `warning_summary.tsv` (`warning_code`, `severity`,
  `category`, `target`, `metric`, `value`, `threshold`, `message`,
  `explanation`, `action`) + `qc_thresholds.tsv` и самодостаточный
  `qc_report.html` (таблицы, встроенные base64 PNG, объяснение каждого флага и
  правило «preserve samples for review»); `qc.manifest.json` перечисляет все
  файлы/размеры, `samples_preserved: true`, пороги и статусы. `qc_all` входит
  в `all`; `bin/check_results.py --config` ожидает `qc/qc.manifest.json`
  (при `steps.qc: false` не ожидает).

Пороги переопределяются секцией `qc:` в `config.yaml` (схема и
`config_validation.py` проверяют типы/диапазоны и неизвестные ключи).

### Paired и repeated-measures дизайны (issue #22)

**Задание subject ID и пар.** В `samples.tsv` должна быть явная колонка с
subject ID (например `Subject`), продублированная (или нет — для оценки
конфаундинга) для каждого образца; в `config.yaml` задаётся:

```yaml
paired:
  subject_column: Subject          # обязательно; непустые ID для всех образцов
  condition_column: Condition      # необязательно; условие/время внутри субъекта
  design: auto                     # auto | paired | repeated_measures
  subject_effect: fixed            # поддерживается только fixed
models:
- name: Condition
  slug: condition
  formula: "~ Subject + Condition"
  contrast: {factor: Condition, numerator: treatment, denominator: control}
  reference_levels: {Condition: control}
  # paired: true|false             # необязательно (см. ниже)
```

Для legacy Excel-книги конвертер понимает ключи `Basic parameters`
`paired subject column`, `paired condition column`, `paired design`,
`paired subject effect` и необязательную колонку `paired` на листе
`Model design`. Валидатор (`config_validation.py`) и схема отклоняют
отсутствующую/пустую колонку subject ID, неизвестные ключи и
неподдерживаемые значения; `modern_de` дополнительно падает явно на
пропущенных subject ID (без молчаливого удаления образцов).

**Поддерживаемые дизайны и эффекты.** Субъект моделируется как
категориальный **фиксированный эффект** (subject blocking) в формуле:
`~ Subject + Condition`, `~ Subject + Time` и т. п. Парные контрасты
(`contrast` по условию/времени) оценивают within-subject эффект; subject-
коэффициенты являются blocking/nuisance-термами и не могут быть выбранным
эффектом (`coefficient`) или фактором контраста. Поддерживаются:

- complete paired (по 2 наблюдения на субъекта, 2 уровня условия);
- unbalanced/missing pairs (неполные пары; модель считается на полных
  строках предикторов, неоценимый/rank-deficient эффект отклоняется явно);
- repeated measures (>2 наблюдений/уровней времени на субъекта);
- duplicate observations в ячейке subject × condition (образцы сохраняются
  как отдельные наблюдения, диагностика флагируется и пишется в манифест).

Явно **не поддерживаются** случайные эффекты и коррелированные блоки
(limma `duplicateCorrelation`, mixed models): `subject_effect` допускает
только `fixed`; другие значения отклоняются. DESeq2/limma-voom/limma-trend
получают одну и ту же design matrix с fixed subject effects; two-sample
descriptive log2FC-режим (2 образца) для paired-моделей запрещён.
Если `paired` настроен, а явная формула модели не содержит `subject_column`,
модель считается непарной, это явно логируется и пишется в манифест
(`paired.subject_omitted`); `paired: false` подтверждает выбор без
предупреждения. `paired: true` требует наличия `subject_column` в формуле.

**Диагностика QC (`results/qc/`).** При заданном `paired.subject_column`
добавляются (существующие `pairing_*`/`design_rank.tsv` колонки не удаляются,
новые колонки дописываются в конец):

- `paired_design.tsv` — сводка: `subject_column`, `condition_column`
  (может быть выведена из контраста/единственного не-subject предиктора),
  `requested_design`, `observed_design`, число субъектов/условий,
  `min/max_observations_per_subject`, `n_singleton_subjects`,
  `n_subjects_missing_pair`, `n_missing_pair_cells`, `n_duplicate_cells`,
  `n_duplicate_samples`, `complete_paired`, `balanced`, `repeated_measures`,
  `complete_repeated_measures`, `subject_condition_confounded`,
  `subject_condition_confounding_status`, `design_matches_requested`,
  `status`, `issues`, `notes`;
- `paired_subjects.tsv` — по субъектам: наблюдения, условия, пропущенные
  уровни, дублирующиеся ячейки/образцы, статус
  (`complete`/`missing_pair`/`duplicate_observation`/`singleton`/...);
- `paired_confounding.tsv` — для subject × каждая колонка метаданных:
  доля субъектов с единственным уровнем переменной и доля уровней,
  привязанных к одному субъекту; `status` = `none`/`partial`/`complete`
  (complete: все субъекты имеют один уровень переменной, т. е. переменная
  между-субъектная и алиасится с subject fixed effects при совместном
  включении; partial: 0 < доля < 1);
- флаги в `warning_summary.tsv` (category `pairing`): `paired_missing_pair`
  (по субъекту; порог — есть пропущенные уровни условия),
  `paired_unbalanced` (сводный), `paired_duplicate_observation`
  (>1 образца в ячейке subject × condition), `paired_subject_missing`,
  `paired_condition_missing`, `paired_subject_condition_confounded`
  (complete: доля = 1), `paired_partial_confounding`
  (0 < доля < 1, info), `paired_subject_variable_nested` (complete для
  прочих метаданных, info), `paired_design_mismatch`
  (`requested_design != observed_design`); в `design_rank.tsv` добавлены
  `paired`, `subject_column`, `n_subjects`, `subject_effect`,
  `paired_status`, а для контрастов/коэффициентов проверяется
  **оценимость (estimability)** (`design_effect_not_estimable`, `effect_status =
  non_estimable`, если вектор эффекта не лежит в row space design matrix) и
  `design_paired_spec_invalid`/`paired_subject_omitted`;
- `qc_thresholds.tsv`, `qc_report.html` и `qc.manifest.json` (`paired`:
  конфигурация, статус, счётчики, `warning_codes`) фиксируют правила и
  фактические значения. Диагностика advisory: образцы не удаляются, не
  импутируются и не агрегируются.

**Манифесты modern_de.** В `stages/modern_de_design.manifest.json` и итоговом
`modern_de.manifest.json` добавлен блок `paired` (`configured`,
`subject_column`, `condition_column`, `requested_design`, `observed_design`,
`subject_effect`, `supported_designs`, `subject_effect_supported`,
`paired_model`, `subject_included`, `subject_omitted`, `effect_estimable`,
`two_sample_supported: false`, `status`, счётчики missing/duplicate/
confounding, `issues`, `notes`, `diagnostic_warnings`) и
`effect_estimable`; `predictor_info` помечает subject как
`subject_fixed_effect`. Rank-deficient (в т. ч. из-за subject × condition/
group конфаундинга), неоценимый контраст/коэффициент, отсутствующий subject
ID и конфликт `paired: true/false` с формулой — явная ошибка стадии design
без записи финального манифеста.

**Допущения/интерпретация.** Субъект — fixed blocking factor; inference
условно на наблюдаемых субъектах и не обобщается на новые субъекты (для
популяционного вывода нужны random effects, не реализованные здесь).
Наблюдения предполагаются независимыми условно на subject fixed effect и
ковариатах; repeated measures с >2 наблюдениями на субъекта используют
subject fixed effect + фактор условия/времени, без специальной ковариационной
структуры внутри субъекта. Парный контраст условия/времени оценивается как
within-subject разность (subject terms сокращаются в contrast vector);
между-субъектные ковариаты, постоянные внутри субъекта, неоцениваемы
совместно с subject fixed effects (флагируются как `complete` confounding).
Пропущенные пары не восстанавливаются: модель использует полные строки
предикторов, unbalanced-дизайн сохраняет оценимость только при достаточном
within-subject варьировании; иначе rank deficiency/неоценимость — явная
ошибка. Ограничения DESeq2/limma: обе платформы получают fixed subject
effects; limma `duplicateCorrelation`/blocking и DESeq2 random effects не
реализованы; при большом числе субъектов design matrix растёт
пропорционально числу субъектов.

**Синтетические фикстуры и независимый reference.** `tests/test_paired_designs.R`
проверяет complete paired, unbalanced/missing pair, duplicate observations,
subject × condition confounding и repeated measures: диагностику QC,
`modern_de` manifests/design state, а design matrix, contrast vector и
оценки — против независимого base R reference (`stats::model.matrix`,
ручная within-subject разность, `lm(y ~ Subject + Condition)` и непарная
`lm(y ~ Condition)`), включая случай, где paired-оценка отличается от
непарной при несбалансированном пропуске пары, и явный отказ для
confounded/rank-deficient дизайна. Python-тесты
(`tests/test_paired_designs.py`) покрывают схему/валидатор, `paired:` в
`analysis_plan`/`report_params`, конвертер Excel и Snakemake/R-проводку;
R-тест добавлен в CI job `r-tests`.

### Сравнение DE-методов (`de_comparison`, цель `de_comparison_all`, `steps.de_comparison`)

Шаг `de_comparison` (`workflow/scripts/step_de_comparison.R` +
`workflow/scripts/de_comparison.R`, правило `workflow/rules/de_comparison.smk`,
per-model) сравнивает оценки дифференциальной экспрессии для одного эффекта:
DESeq2 (apeglm-shrunken или явный MLE-fallback), limma-voom и limma-trend.
Входы читаются строго из активного `modern/modern_de.manifest.json` и только
из объявленных в нём таблиц (устаревшие файлы в переиспользованном `results/`
не подхватываются). Шаг включён по умолчанию при включённом `modern_de`;
отключается `steps.de_comparison: false` (или автоматически пропускается с
`missing_prerequisite`, если `steps.modern_de: false`), цель `de_comparison_all`
входит в `all`, `bin/check_results.py --config` ожидает
`models/<slug>/de_comparison/de_comparison.manifest.json`.

- **Выравнивание и направление эффекта.** Гены сопоставляются точно по
  `gene_id`; пустые/дублирующиеся ID — явная ошибка метода (не усредняются
  молча). Направление эффекта проверяется по `modern_de.manifest.json`
  (`effect_description`, `contrast`/`coefficient`, `limma_effect`,
  `deseq2_contrast`; учитывается знак `deseq2_shrinkage.coefficient_sign`).
  Если направление не объявлено/противоречиво — сравнение не выполняется и
  пишется явный статус `skipped (effect direction not verified ...)`.
- **MLE vs shrunken.** DESeq2 различается как `deseq2_apeglm` (shrunken,
  `is_shrunken=TRUE`, `estimate_type="apeglm-shrunken log2FC"`) или
  `deseq2_mle` (явный unshrunken fallback, `is_shrunken=FALSE`); limma logFC
  unshrunken (эмпирический Bayes модерирует дисперсии). Shrinkage не считается
  независимым подтверждением, p-values/padj DESeq2 берутся из MLE-теста.
- **Метрики и пороги.** Явные пороги по умолчанию: `padj_cutoff = 0.05`
  (`padj < 0.05`), `lfc_cutoff = 1.0` (`|log2FC| >= 1`), корреляции только при
  >= 3 общих генах с конечным log2FC; переопределяются секцией
  `de_comparison:` в `config.yaml` (`padj_cutoff`, `lfc_cutoff`,
  `max_upset_intersections`). Все пороги/определения пишутся в
  `de_comparison_thresholds.tsv`, HTML и манифест. Выходы в
  `results/models/<slug>/de_comparison/`:
  - `de_method_overview.tsv` — статусы методов (missing/skipped => `NA`, не 0),
    `estimate_type`, `is_shrunken`, число значимых up/down;
  - `de_method_pairs.tsv` — по парам методов: Pearson/Spearman/Kendall
    корреляции log2FC на общих генах, sign disagreements (все и с порогом
    `max(|log2FC_a|,|log2FC_b|) >= lfc_cutoff`), пересечения значимых наборов
    (Jaccard, both/only, same/opposite direction);
  - `de_sign_disagreements.tsv` — гены с противоположными знаками log2FC;
  - `de_upset_intersections.tsv` — комбинации значимых методов (полная таблица
    для UpSet, без усечения) и `plots/upset_significant.{png,pdf}` — UpSet-стиль
    график (до `max_upset_intersections` пересечений);
  - `de_comparison.html` — самодостаточный HTML-отчёт; манифест
    `de_comparison.manifest.json` (`files`/`file_sizes`, статусы, пороги,
    предупреждение о валидации).
- **Ограничение интерпретации.** Согласие DESeq2/limma-voom/limma-trend на
  одних и тех же образцах **не является независимой валидацией**: все методы
  используют одни и те же counts, образцы, дизайн и проверяемый эффект и
  различаются только оценщиком/моделью дисперсии. Независимая валидация требует
  новых образцов/экспериментов или ортогональных измерений. Это явно указано в
  HTML-отчёте, `de_comparison.manifest.json`, модели отчёта Quarto и разделе
  документации.
### Excel-книги DE и профилей экспрессии (`de_excel`, цели `de_excel_all`/`de_excel_joint_all`, `steps.de_excel`)

Шаг `de_excel` (issue #27; `workflow/scripts/step_de_excel.py` +
`workflow/scripts/de_excel.py`, правило `workflow/rules/de_excel.smk`) строит
современные Excel-книги на чистом Python/xlsxwriter (без R-зависимости) для
всех организмов. Входы читаются только из активного
`modern/modern_de.manifest.json` и объявленных в нём файлов (без сканирования
устаревших каталогов); legacy-only модели без активного modern-манифеста не
смешиваются с modern-результатами и явно помечаются `unavailable` в совместной
книге (legacy Excel-отчёты `Analyze.GLM` не изменяются; для legacy-организмов
поддержан явный fallback `results/CPMs.tsv`). Отсутствующие значения пишутся
явным `NA`, без молчаливой подмены нулями. `steps.de_excel` включён по
умолчанию, требует `modern_de` (иначе `missing_prerequisite`) и отключается
`steps.de_excel: false`.

- **Per-model книга** `results/models/<slug>/de_excel/de_excel.xlsx`:
  - `Summary` — формула/дизайн, коэффициент/контраст, референсные уровни,
    направление и знак коэффициента, пороги значимости, `counts_validation`,
    `counts_cache`, `skipped_steps` из плана, fallback'и, provenance-пути,
    статусы методов и выражения;
  - `Methods` — все активные/отсутствующие/not_requested DE-методы с явным
    статусом (DESeq2 apeglm или MLE fallback, limma-voom, limma-trend,
    two-sample descriptive);
  - `DE_<method>` — отдельный лист на активную таблицу (`DE_DESeq2_apeglm`,
    `DE_DESeq2_MLE`, `DE_limma_voom`, `DE_limma_trend`,
    `DE_two_sample_log2FC`); two-sample помечен `descriptive; no p-values`,
    p-value/FDR-колонки у него явные `NA` и не форматируются как значимые;
  - `Expression_CPM`/`Expression_log2CPM` — CPM и `log2(CPM)` по образцам
    (CPM <= 0 или missing -> `NA`, без pseudocount/zero-fill); источник —
    объявленный `cpm_matrix.tsv`, либо явный legacy-fallback
    `results/CPMs.tsv` (только если `cpm_matrix.tsv` не объявлен и
    `prepare.manifest.json` объявляет `CPMs.tsv`; fallback пишется в Summary и
    манифест); при отсутствии источника листы содержат явный статус `NA: ...`;
  - `Sample_metadata` — метаданные из `config/samples` с флагами
    `used_in_model`/`in_cpm_matrix`.
- **Совместная книга** `results/de_excel/de_excel.xlsx`: `Summary`, `Models`,
  `Methods`, `TopN_status`, листы `Top_<N>` для каждого N из `de_excel.top_n`
  (по умолчанию `Top_5000`, `Top_1000`, `Top_100`, `Top_50`), `Excluded_genes`,
  `LogFC_inferential`, `Padj_inferential`, `LogFC_descriptive`,
  `CPM_profiles`, `log2CPM_profiles`, `Sample_metadata`.
  - **Значимость и ранжирование** определены явно:
    `padj < padj_threshold` и `|log2FC| >= lfc_threshold` (только finite,
    только инференциальные методы); ранжирование —
    `n_models_significant` desc, `n_methods_significant` desc, `min_padj` asc,
    `max_abs_log2FC` desc, `gene_id` asc (детерминированный tie-break). Гены
    без валидных инференциальных p-value не попадают в Top-N молча — они
    перечислены в `Excluded_genes` с причиной и счётчиками. Если значимых
    генов меньше N, лист содержит все прошедшие гены, а статус/счётчик
    (`n_passing`, `rows_written`, `truncated`, текст статуса) пишется в
    `TopN_status`, `Summary` и манифест.
  - **Описательные two-sample модели** не ранжируются как значимые; они явно
    отмечены `descriptive; no p-values` в `Models`/`Summary` и вынесены в
    отдельный лист `LogFC_descriptive` (без p-value/FDR и без смешивания с
    `LogFC_inferential`/`Padj_inferential`). При отсутствии инференциальных
    моделей Top-N листы остаются с заголовком и явным пустым статусом, а
    `LogFC_descriptive`/CPM-профили заполняются по описательным генам.
  - **Направления и единицы:** каждая колонка модель/метод подписана своим
    направлением и единицами `log2FC`; при разных направлениях пишется
    предупреждение `multiple_directions` в Summary/манифест.
  - **Лимиты:** `max_models` ограничивает число моделей в совместной книге
    (исключённые перечислены в `Models`/`Summary`/манифесте с
    `excluded_by_max_models`), `max_genes` ограничивает строки data-листов и
    эффективный размер Top-N; все обрезки пишутся в манифест/Summary.
  - **CPM/log2CPM профили** строятся для выбранных топ-генов и моделей с
    цветовой визуализацией; для описательных-only моделей выбор генов явно
    помечается как `descriptive_only_top_abs_log2FC (not significance ranking)`.
- **Форматирование как в legacy-отчётах:** закреплённые заголовки
  (`freeze_panes`), автофильтры, direction-aware оранжевые/синие data bars для
  log2FC (положительный — `#E26500`, отрицательный — `#1D88EA`), трёхцветные
  шкалы для p/FDR (`#9ECE49`/`#FFE08D`/`#FFFFFF`), цветовые шкалы CPM и
  data bars `#FFB910` для log2CPM, читаемые ширины колонок, явные статусы
  `NA`/fallback/descriptive.
- **Манифесты и проверки:** `de_excel.manifest.json` (`files`/`file_sizes`,
  статусы, пороги, методы, fallbacks/warnings, provenance, лимиты) для каждой
  модели и совместной книги; `bin/check_results.py --config` ожидает
  `models/<slug>/de_excel/de_excel.manifest.json` и
  `de_excel/de_excel.manifest.json` (плюс scan-режим проверяет
  `results/de_excel/`), `run_manifest.py` подхватывает артефакты и
  warnings/fallbacks `de_excel`, Quarto-отчёты показывают статус книг.
- **Тесты:** `tests/test_de_excel.py` (openpyxl: листы/колонки, freeze/autofilter,
  conditional formatting, direction-aware log2FC, descriptive separation,
  Top-N ранжирование/tie-break/малое число генов/descriptive-only, `NA`/missing
  methods, legacy CPM fallback, joint vs per-model consistency, лимиты,
  манифесты, CLI/determinism) и `tests/test_de_excel_wiring.py`
  (план/схема/валидация/конвертер/Snakefile/check_results/run_manifest/docs/CI).
  Локально: `python -m unittest discover -s tests -p "test_*.py" -v`; на
  сервере/CI — smoke на Atlant/human и проверка размеров книг/листов Top-N
  (`xlsxwriter` добавлен в `python-tests` и `snakemake-dry-run` CI).

### Версионируемые запуски: `run_manifest`, провенанс и целостность артефактов

Шаг `run_manifest` (правило `workflow/rules/run_manifest.smk`, цель
`run_manifest_all`, флаг `steps.run_manifest: true` по умолчанию, для любого
организма) входит в `all` и выполняется после всех включённых выходов. Он
пишет `results/run_manifest.json` и сохраняет архив текущего запуска в
`results/runs/<run_id>/` (`run_manifest.json`, `resolved_config.json`,
`analysis_plan.json`, `environment.lock.yaml`), общий индекс
`results/runs/index.json` и указатель `results/runs/active_run.json`.

Run manifest (`schema_version: 1`, `kind: rtrans_run_manifest`) содержит:

- `run_id` (уникальный), `mode` (`new`/`resume`), `initial_mode`,
  `parent_run_id` (предыдущий запуск), `resume_count`, `status`
  (`completed`/`in_progress`/`failed`), `reason`, временные метки;
- `experiment_fingerprint` и его компоненты (SHA-256 эффективного конфига,
  `analysis_plan.json`, входных файлов, environment lock/рантайма, кода
  workflow и Git SHA);
- `resolved_config` (полный эффективный конфиг, включая merged
  `--configfile`) + `resolved_config_sha256` и `config_sources`;
- `analysis_plan` — ссылка/`sha256` плана, снимок
  `runs/<run_id>/analysis_plan.json`, `enabled_steps`, `skip_reasons`,
  `model_manifests`/`top_manifests`/`reports`;
- `git` — SHA, ветка, dirty state и список изменённых файлов (в git-worktree
  определяется `is_worktree`); если git недоступен или каталог не является
  репозиторием — явный `available: false`, `status: "unavailable"` и причина
  (без выдуманного SHA);
- `environment` — lock-файл (`workflow/envs/rtrans.yaml` или
  `run_manifest.env_file`): путь, `sha256`, размер, зависимости, полное
  содержимое и архивный снимок; `runtime` — версии Python/R (R запрашивается
  через `Rscript`, при отсутствии — явный `unavailable` с причиной) и версии
  пакетов (`packageVersion()`/`importlib.metadata`, отсутствующие пакеты —
  `not_installed`, не `NA`); `package_versions` дублирует пакеты отдельно;
- `annotation_versions` — профиль организма, `annotation.manifest.json`
  (путь/`sha256`/содержимое), статусы коллекций, версии источников профиля,
  WikiPathways GMT/meta из плана;
- `inputs` — SHA-256/размеры входных файлов (config, samples, parameters_file,
  counts, annotation manifest, WikiPathways) и список отсутствующих;
- `artifacts` — SHA-256 и размеры всех файлов `results/` (кроме самого
  `run_manifest.json` и `runs/**`);
- `timings` — время генерации манифеста, mtime последнего артефакта и
  длительности шагов из `.snakemake/metadata` (если каталог доступен; иначе
  явный `available: false` и причина);
- `warnings`/`warnings_by_code`/`warning_count` и
  `fallbacks`/`fallback_count`: причины пропуска шагов плана (`step_skipped`),
  waivers/failed/missing проверки валидации конфигурации и fallback
  `replacement_experiment`, статусы коллекций аннотаций, недоступные источники
  и статусы `annotation_coverage`, предупреждения QC (`warning_summary.tsv` /
  `qc.manifest.json`, флаги образцов), округление дробных counts, DESeq2
  shrinkage-fallback (`deseq2_shrinkage_mle` из `modern_de.manifest.json`);
- `validation` — отчёт `validate_workflow_config` (override/waivers/checks);
- `archive` — пути снимков в `runs/<run_id>/`.

Новый запуск или продолжение (`resume`): в режиме `auto` активный
незавершённый/упавший запуск с тем же `experiment_fingerprint` продолжается с
тем же `run_id` (`mode: "resume"`, `resume_count` увеличивается); после
успешного завершения или при изменившемся fingerprint создаётся новый
`run_id` с `parent_run_id`, а архив предыдущего запуска не изменяется. Явные
режимы: `python workflow/scripts/run_manifest.py --mode new|resume [--run-id ID]`
(при несовпадении fingerprint resume отклоняется, чтобы не смешивать
эксперименты). Прежние запуски доступны через `results/runs/<run_id>/` и
`python bin/check_run.py --results results --list-runs`.

Проверка целостности (`bin/check_run.py`, также встроена в
`bin/check_results.py --config` для текущего манифеста):

```bash
python bin/check_run.py --results results
# архив конкретного запуска / проверка на лишние файлы / JSON
python bin/check_run.py --results results --run-id <run_id>
python bin/check_run.py --results results --check-extras --json
```

Проверяются отсутствующие артефакты, изменение размера и **изменение
содержимого при том же размере** (сравнение SHA-256, а не только размера);
опционально — файлы, не перечисленные в манифесте. Ненулевой код возврата при
любой проблеме.

Опциональный экспорт RO-Crate 1.1 (без внешних зависимостей):

```bash
python bin/check_run.py --results results --export-rocrate ro-crate
python bin/check_run.py --results results --export-rocrate ro-crate --rocrate-skip-artifacts
```

В каталоге экспорта создаются `ro-crate-metadata.json` (контекст RO-Crate
1.1, корневой `Dataset` с `hasPart`, файловые сущности с `contentSize` и
`sha256`) и payload: `run_manifest.json`, `resolved_config.json`,
`analysis_plan.json`, `environment.lock.yaml`, а также артефакты в
`artifacts/<путь>` (если не указан `--rocrate-skip-artifacts`; отсутствующие
файлы перечисляются в `missing_artifacts` и не подменяются).

### Сравнение запусков (`rtrans compare`, issue #20)

`rtrans compare RUN_A RUN_B` (исполняемый POSIX-лаунчер `bin/rtrans` с
shebang, CLI `bin/rtrans.py`, логика в `workflow/scripts/compare_runs.py`)
сравнивает два запуска из #12 и объясняет изменения результатов при миграции
ПО, входов, аннотаций/ресурсов или дизайна. Запуск также доступен как
`python bin/rtrans.py compare ...` / `python bin/rtrans compare ...`; на POSIX
`bin/rtrans` можно положить на PATH (в git режим `100755`; при необходимости
`chmod +x bin/rtrans`), на Windows используйте `python bin/rtrans.py ...`.

Как задаются запуски и артефакты:

- `RUN_A`/`RUN_B`: путь к архиву `results/runs/<run_id>/` (с
  `run_manifest.json`), путь к results-каталогу с каноническим
  `run_manifest.json`, путь к файлу `run_manifest.json`, либо `run_id` под
  `--results`/`--results-a`/`--results-b` (также `active`/`latest`).
  `--results-a`/`--results-b` (или общий `--results`) задают results-root для
  разрешения `run_id` и чтения артефактов; без них корень выводится из
  `<results>/runs/<run_id>/` или `<results>/run_manifest.json`.
- Архив #12 хранит `run_manifest.json`, `resolved_config.json`,
  `analysis_plan.json`, `environment.lock.yaml`, но **не** таблицы
  результатов. Таблицы читаются из results-root соответствующего запуска;
  для сравнения старых запусков укажите снимки их результатов через
  `--results-a`/`--results-b`. Артефакт используется **только** если он
  перечислен в `artifacts.files` манифеста и его размер/SHA-256 на диске
  совпадают с записанными; иначе фиксируется явный статус (`missing`,
  `size_changed`, `same_size_modified`, `not_recorded`, `read_error`),
  соответствующие сравнения эффектов получают `unavailable`/`error`, а общий
  статус — `incompatible` (никакого молчаливого чтения посторонних или
  изменённых файлов).
- `--project-root(-a/-b)` — корень проекта для чтения относительного файла
  `samples` при сравнении состава таблицы образцов; по умолчанию выводится из
  `results_root.parent`, если там есть маркеры (`Snakefile`/`workflow`/
  `config`) или сам файл samples. Если корень не выведен/не задан, состав
  таблицы не сравнивается и это явно указано (`content.compared=false`,
  причина), а хэш/размер из `inputs` всё равно сравниваются.
- `--out-dir` (по умолчанию `compare_<runA>_vs_<runB>/` в текущем каталоге;
  для непустого каталога нужен `--overwrite`), `--padj-cutoff`,
  `--lfc-cutoff`, `--allow-incompatible`, `--json`.

Что сравнивается (`differences` в JSON и секции HTML/TSV):

- **config**: deep diff `resolved_config` (явные `path`/`change`/`a`/`b`),
  SHA-256 `resolved_config` и пересчитанная проверка содержимого,
  `config_sources` (added/removed/changed);
- **samples**: снимок входа `samples` (`role`/`path`/`exists`/`size`/`sha256`)
  и состав таблицы образцов: добавленные/удалённые колонки и строки
  (sample ID), изменённые ячейки, дубликаты/ошибки чтения — явно;
- **inputs**: все входные файлы `inputs.files` (added/removed/changed по
  `role`/`path`/`exists`/`size`/`sha256`; машинно-зависимый
  `configured_path` не считается семантическим изменением);
- **design**: модели по `slug` (added/removed), поля активного
  `models/<slug>/modern/modern_de.manifest.json` (formula/reference_levels/
  design_columns/contrast/coefficient/limma_effect/effect_description/method/
  features/samples_used/...), доступные методы/таблицы, `analysis_plan`
  (`sha256`, `enabled_steps`, `skip_reasons`, `model_manifests`,
  `top_manifests`, `reports`); legacy `models/<slug>/de/de.manifest.json`
  перечисляются в `effects.legacy_not_compared` с `compared: false` и явной
  причиной (не сравниваются молча);
- **software**: git (SHA/ветка/dirty/worktree/unavailable), environment lock
  (путь/sha256/размер/content hash; run-specific `archived_snapshot` исключён
  из diff), runtime Python/R (явные статусы), пакеты Python/R, workflow code
  (sha256/список файлов), `annotation_versions` (полный deep diff),
  `experiment_fingerprint` и `fingerprint_components` (справочно; семантический
  статус определяется явными секциями, т.к. fingerprint включает
  машинно-зависимый `configured_path` через `inputs_sha256`);
- **resources**: `resolved_config.resources`, системные параметры конфигурации,
  `analysis_plan.resources` из архивного снимка (снимок проверяется по SHA-256
  против `analysis_plan.sha256`; при отсутствии/несовпадении — явно
  `unavailable`, без догадок), WikiPathways и profile sources;
- **artifacts**: сопоставление записанных артефактов (added/removed/changed с
  различением изменения размера и same-size content change) и on-disk
  целостность каждого запуска (`missing`/`size_changed`/`same_size_modified`/
  `unchanged`, `problems`); проблемы целостности блокируют общий статус;
- **warnings**: `warnings`/`fallbacks` как multiset (added/removed с
  количеством), `warnings_by_code`, `skip_reasons`, `validation`;
- **timings**: elapsed по `started_at`/`completed_at`,
  `manifest_generation_seconds`, правила Snakemake из `.snakemake/metadata`
  (delta/ratio, `faster_in_b`/`slower_in_b`/`new_in_b`/`removed_from_a`,
  изменение `job_count`, при `available=false` — явная причина). Тайминги —
  наблюдения и сами по себе не меняют статус `identical`/`changed`
  (`summary.timing_changed`);
- **effects**: см. ниже.

Сопоставление эффектов, корреляции и несовместимости:

- Сравниваются только пары с одинаковым `slug` модели и одинаковым
  `method_key` (`deseq2_apeglm`, `deseq2_mle`, `limma_voom`, `limma_trend`,
  `two_sample_log2fc_only`). Модель/метод, присутствующие только в одном
  запуске, — `models_only_*`/`only_in_a`/`only_in_b` (изменение, не
  блокирующая несовместимость). Смена estimator внутри семейства
  (`apeglm`↔`MLE`, `limma-voom`↔`limma-trend`) —
  `method_changed_within_family`, смена режима
  (`deseq2/limma`↔`two_sample_log2fc_only`) — `method_mode_changed`; это
  `incompatible`, таблицы не сравниваются.
- Перед сравнением проверяется совместимость: organism, method mode,
  `effect_description`, contrast/`deseq2_contrast` (нормализация
  factor/numerator/denominator и внутренняя согласованность
  contrast↔deseq2_contrast↔limma_effect), `coefficient`/`deseq2_coefficient`,
  `coefficient_sign` из `deseq2_shrinkage`, `deseq2_shrinkage`
  (actual/applied/fallback), design formula/`reference_levels`/
  `design_columns`, `two_sample_groups`, выбор таблицы/estimate_type/
  is_shrunken/unit (log2FC). Любое расхождение => `status: "incompatible"`,
  явные `incompatibility_reasons` и `tables: null` (без корреляций и
  gained/lost). Различие `samples_used` — неблокирующее предупреждение
  `samples_used_changed`.
- Для совместимых пар: точное выравнивание по `gene_id` (дубликаты/пустые ID —
  явная ошибка таблицы, не сворачиваются); matched genes = shared `gene_id`.
  Считаются Pearson и Spearman по shared finite log2FC (минимум 3 гена и
  ненулевая дисперсия/ранговая дисперсия, иначе `null` +
  `*_status`/`*_reason`), знаки (`agreement`/`disagreement`/`zero`,
  `disagreement_thresholded`), изменения оценок (`n_lfc_changed`,
  `n_padj_changed`, `max/mean_abs_*_diff`, `estimates_identical`),
  gained/lost/retained significant по явным порогам
  (`padj < padj_cutoff AND |log2FC| >= lfc_cutoff`),
  `both_significant_opposite_direction`, sign disagreements. Гены только в
  одном запуске перечисляются отдельно (`genes_only_a/b`,
  `significant_genes_only_in_a/b` или per-gene TSV) и не смешиваются с
  matched gained/lost; частичное несовпадение набора генов — предупреждение
  `partial_gene_set`, нулевое пересечение — несовместимость
  `no_shared_genes`.
- Пороги: явные `--padj-cutoff`/`--lfc-cutoff`; иначе одинаковые значения
  `de_comparison` из конфигов обоих запусков; иначе дефолты `0.05`/`1.0` с
  явной пометкой `default_config_mismatch` и `notes` (порог одного запуска
  никогда не выбирается молча).
- Descriptive two-sample (`two_sample_log2fc_only`, `de_log2fc_only.tsv`):
  сравниваются только оценки log2FC; `significance.available: false`,
  `n_significant_*`/`gained_significant`/`lost_significant` = `null` с
  причиной (p-values отсутствуют); пороговые counts по `|log2FC| >= lfc_cutoff`
  помечены как `descriptive_threshold_only` (не статистическая значимость).
- Legacy `de/` в matched-effect сравнение не входит (см. design).

Экспорт, статусы и коды возврата:

- В `--out-dir` пишутся: `compare_report.json` (`schema_version: 1`,
  `kind: rtrans_run_comparison`: status/summary/thresholds/runs/differences/
  effects/incompatibilities/unavailable_comparisons/limitations),
  `metadata_diff.tsv` (`section`, `path`, `change`, `value_a`, `value_b`,
  `note`), `effect_comparisons.tsv` (все сравнения: статус, совместимость,
  причины, корреляции, gained/lost, descriptive counts), `effect_gene_changes.tsv`
  (per-gene `presence`/`category`/lfc/padj/сигнификантность/пороговые флаги;
  отсутствующие значения — `NA`), `compare_report.html` (самодостаточный
  offline HTML: inline CSS, без CDN/скриптов/внешних URL; секции summary,
  config, samples, inputs, design, software, resources, timings, artifacts,
  warnings, effects, incompatibilities, limitations; большие таблицы явно
  ограничены с указанием файла с полными данными) и `compare_manifest.json`
  (`kind: rtrans_run_comparison_export`, `status`, `runs`, `thresholds`,
  `files`, `file_sizes`, `file_sha256`, `summary`).
- Статусы: `identical` — нет семантических различий (config/samples/inputs/
  design/software/resources/artifacts/warnings/effects; тайминги могут
  отличаться и отражаются в `summary.timing_changed`); `changed` — различия
  есть, все сравнимые эффекты совместимы и проверены; `incompatible` — есть
  несовместимые/недоступные/ошибочные сравнения, проблема целостности
  артефактов или несогласованность манифеста.
- Коды возврата: `0` — сравнение выполнено и совместимо (`identical` или
  `changed`); `2` — `incompatible` (с `--allow-incompatible` возвращается `0`,
  но статус в отчёте остаётся `incompatible`); `1` — ошибка использования/IO/
  валидации манифеста (включая ошибки аргументов). `--json` печатает
  машиночитаемую сводку (при ошибке `{"ok": false, "error": ...}`).
- Ограничения: архивы #12 не содержат таблиц результатов; сравнение
  корреляций/пересечений не является независимой валидацией; при сравнении
  старых запусков с текущим results-root on-disk целостность может не
  совпасть — это явный `incompatible`, для воспроизводимого обзора укажите
  снимки результатов (`--results-a`/`--results-b`).
- Тесты: `tests/test_compare_runs.py` (unit: deep diff, корреляции/краевые
  случаи, пороги; synthetic-запуски: identical, changed с config/samples/
  software/resources/timings/эффектами, descriptive two-sample, добавленные
  модели/методы, несовместимые contrast/estimator/organism/mode, нарушение
  целостности same-size/missing, legacy; CLI subprocess: `bin/rtrans.py` и
  `bin/rtrans`, коды возврата, `--json`, экспорт/манифест/HTML offline/TSV,
  `--overwrite`, ошибки).

### Межмодельный анализ (`cross_model`, цель `cross_model_all`, `steps.cross_model`)

Шаг `workflow/scripts/step_cross_model.R` (логика в `workflow/scripts/cross_model.R`,
правило `workflow/rules/cross_model.smk`) даёт обзор всего исследования по всем
моделям, не смешивая несопоставимые результаты (issue #17):

- **Входы:** только активные `results/models/<slug>/modern/modern_de.manifest.json`
  и объявленные в них файлы (проверяются наличие и размер; старые файлы из
  переиспользованного `results/` не подхватываются). Требует включённого
  `modern_de`; по умолчанию включён в `all`.
- **Проверка сопоставимости:** поддерживаются инференциальные методы
  DESeq2 (apeglm/MLE по манифесту), limma-voom, limma-trend (единицы
  `log2FC`, приоритет DESeq2 > limma-voom > limma-trend) и описательный
  two-sample режим `two_sample_log2fc_only` (без p-values). Для каждой модели в
  `model_summary.tsv` пишутся метод, файл/колонка эффекта, единицы,
  направление контраста (из `contrast`/`limma_effect`/`coefficient`/
  `two_sample_groups`/`effect_description`), флаг `direction_verified`,
  `contrast_reversed_of` (предупреждение `opposite_contrast_direction` при
  обратном порядке numerator/denominator) и причина исключения. Неизвестный
  метод, отсутствующий/необъявленный файл, изменение размера, нечисловые
  значения или дубликаты `gene_id` дают явный статус `unavailable`/`excluded`
  (с предупреждением в `warnings.tsv` и манифесте), а не тихое смешение.
- **Фингерпринт сопоставимости (issue #39):** для каждой доступной модели в
  `model_summary.tsv` дополнительно пишутся формула/коэффициенты дизайна
  (`design_formula`, `design_formula_used`, `design_formula_source`,
  `design_coefficients`, `design_status`), ковариаты/набор предикторов
  (`covariates`), членство образцов (`samples_used`, `n_samples_used`,
  `sample_set_hash`, `sample_set_status`), проверяемая генная вселенная
  (`gene_universe_size`, `gene_universe_hash`, `gene_universe_source`,
  `gene_universe_status`) и детерминированный
  `comparability_fingerprint` (`rtrans_cross_model_comparability_v1`,
  `fingerprint_algorithm`, `fingerprint_status`, `fingerprint_missing`).
  Отпечаток — хеш канонического JSON из нормализованной формулы
  (`design_formula_used`, иначе `design_formula`, без пробелов),
  отсортированных `design_columns`, отсортированных предикторов, хеша
  множества образцов и хеша вселенной генов; ID сортируются в UTF-8
  C/radix-порядке и соединяются `\n` без завершающего перевода строки,
  используется SHA-256 (`digest`) с явным MD5-fallback (алгоритм
  записывается). `gene_universe_hash` из `modern_de.manifest.json` сверяется
  с `gene_id` объявленной DE-таблицы; несовпадение даёт явный `invalid`,
  предупреждение и `NA`-отпечаток. Legacy/неполные манифесты без дизайна или
  `samples_used` оставляют отпечаток `NA` и
  `fingerprint_status = incomplete (...)` (вселенная может быть выведена из
  объявленной DE-таблицы с явным источником).
  **Политика пар — warn-and-retain:** пары с различающимися образцами,
  дизайном/коэффициентами, ковариатами (adjustment set) или вселенной генов,
  а также пары с неполными отпечатками, помечаются в
  `similarity_{inferential,descriptive}.tsv` и `pairwise_overlap.tsv`
  (`comparable`, `comparability_status`, `comparability_details`,
  `samples_match`, `design_match`, `covariates_match`, `universe_match`) и
  предупреждениями `incomparable_model_pair` / `comparability_unknown_pairs`;
  пары не исключаются молча из матриц/корреляций/кластеров/пересечений (для
  прямых сравнений фильтруйте `comparable == TRUE`). `cross_model.html`
  содержит раздел «Comparability fingerprints and pairwise flags» с политикой
  и ограничениями интерпретации; `cross_model.manifest.json` —
  `comparability.fingerprint_schema`, `fingerprint_algorithm`,
  `pair_policy = warn_and_retain`, счётчики пар и per-model записи.
  Ограничения: совпадение отпечатка подтверждает только совпадение
  записанных дизайна/коэффициентов, ковариат, состава образцов и проверяемой
  вселенной генов, но не направление эффекта (проверяется отдельно),
  метод/оценщик/shrinkage, мощность/значимость или отсутствие незаписанных
  конфаундеров.
- **Разделение descriptive/inferential:** описательные two-sample сравнения
  никогда не смешиваются с инференциальными моделями: для классов строятся
  отдельные матрицы, heatmaps, similarity-графики/матрицы, кластеры моделей;
  в пересечения значимых генов (`padj <= padj_threshold`, `|log2FC| >=
  lfc_threshold`) входят только инференциальные модели; descriptive-модели
  имеют статус `significance_status = not applicable (descriptive two-sample;
  no p-values)`.
- **Выходы (`results/cross_model/`):**
  - `model_summary.tsv`, `gene_effect_long.tsv` (выровненная длинная таблица),
    `gene_effect_matrix_inferential.tsv`, `gene_effect_matrix_descriptive.tsv`
    (гены × модели; пропущенные гены/значения остаются `NA`, без zero-fill);
  - `geneset_nes_matrix.tsv` и `geneset_padj_matrix.tsv` (fgsea NES/padj,
    генсеты × инференциальные модели; при отсутствии fgsea — пустая матрица с
    заголовком, явный статус `skipped/partial` и предупреждение
    `geneset_unavailable`/`geneset_matrix_empty`);
  - `significant_genes.tsv`, `intersection_summary.tsv` (паттерны пересечений
    с полным списком генов), `pairwise_overlap.tsv` (overlap/Jaccard);
  - `similarity_{inferential,descriptive}.tsv` (парные корреляции, число общих
    генов, статус пары) и `similarity_matrix_*.tsv`, `cluster_models_*.tsv`
    (average-linkage по `1 - correlation`, порог
    `cluster_correlation_threshold`), `cluster_genes_inferential.tsv` (top
    полных по всем инференциальным моделям генов, `gene_cluster_k`);
  - base-R PNG в `plots/`: heatmaps генов/генсетов, similarity-heatmaps,
    дендрограммы моделей/генов, barplot пересечений;
  - `warnings.tsv` (коды/уровни/объекты/сообщения), самодостаточный
    `cross_model.html` (inline CSS, base64 PNG, таблицы и пояснения) и
    `cross_model.manifest.json` (`files`/`file_sizes`, статус, пороги,
    размеры матриц, классы моделей, проверки направлений, список предупреждений).
- **Устойчивость:** отсутствующие манифесты/таблицы/генсеты, `NA` в эффектах и
  p-value, одна модель (similarity/cluster явно `skipped`), пустой набор
  моделей (`empty (no models configured)`), а также большой набор моделей
  (проверено на 30 моделях) обрабатываются без падений и с явными статусами.
  `bin/check_results.py` проверяет `cross_model/cross_model.manifest.json` в
  режимах `--config` (по плану) и сканирования (`results/cross_model/`), включая
  stale-файлы/размеры. Сводный Quarto-отчёт выводит статус и предупреждения
  `cross_model`, если манифест присутствует.

### Офлайн-интерактивный дашборд (`dashboard`, цель `dashboard_all`, `steps.dashboard`)

Шаг `workflow/scripts/dashboard.py` (шаблон `workflow/scripts/dashboard_template.html`,
правило `workflow/rules/dashboard.smk`) делает большие отчёты доступными для поиска
**без запущенного R/Quarto-сервера и без сети/CDN** (issue #18). Правило запускается
обычным Python из внешнего `script:`-wrapper'а (`workflow/scripts/rule_dashboard.py`), поэтому R-пакеты не требуются; цель `dashboard_all`
включена в `all`, флаг `steps.dashboard` по умолчанию `true`, параметры `dashboard:`
описаны в схеме и `config/config.yaml`:

```yaml
steps:
  dashboard: true
dashboard:
  padj_threshold: 0.05       # начальный порог padj в UI
  lfc_threshold: 1.0         # начальный порог |log2FC| в UI
  max_volcano_points: 1500   # точек volcano на модель/метод (детерм. шаг)
  max_heatmap_genes: 40      # генов на метод в heatmap и в матрицах cross_model
  max_geneset_heatmap_rows: 40
  max_table_rows: 3000       # строк на объявленную таблицу
```

- **Входы только активные/объявленные:** `analysis_plan.json` задаёт зависимости
  (`modern_de`, `de_comparison`, `enrichplot_viz`, `qc`, `cross_model`,
  `annotation_coverage`, `wgcna`, `summaries`), а генератор читает только манифесты
  и **объявленные в них** TSV/JSON (проверяет `file_sizes`; небезопасные/старые пути
  и файлы с несовпавшим размером отклоняются с явным issue). Сканирования каталогов
  и подхвата stale-файлов нет. Шаг не требует `modern_de` и при отключённых шагах
  пишет явные статусы `not_run`/`skipped`.
- **Явные статусы и отсутствие подмен:** отсутствующий/битый манифест, отсутствующая
  объявленная таблица, непрошеный метод (`not_run`), запрошенный, но не объявленный
  вывод (`not_declared`), `not_applicable`, `skipped`, `NA` показываются в
  `dashboard_data.json`, `dashboard.manifest.json` (`status: ok|partial|empty`,
  `issues`, `model_statuses`, `section_statuses`) и в логе `logs/dashboard.log`.
  `NA`/`NaN`/пустые значения сохраняются как `null`/`NA` и не заменяются нулём.
  Descriptive two-sample модели (`method=two_sample_log2fc_only`,
  `de_log2fc_only.tsv`) отделены от inferential: для них нет p-values/volcano,
  методы помечены `not_applicable`, а `cross_model`-матрицы
  inferential/descriptive не смешиваются. Fallback DESeq2 shrinkage/counts cache
  отражается как предупреждение.
- **Выходы (`results/dashboard/`):**
  - `dashboard.html` — полностью самодостаточная страница (inline CSS/JS/JSON,
    без `http(s)`/CDN/внешних ресурсов, открывается из `file://`): таблицы с
    поиском по всем колонкам, фильтром по выбранной колонке, сортировкой
    (кнопки в заголовках, `aria-sort`), пагинацией и экспортом **отфильтрованных**
    строк в CSV/TSV (client-side `Blob`/download); связанный выбор модели и
    DE-метода обновляет DE-таблицу, volcano и heatmap; интерактивный volcano
    (пороги padj/|log2FC|, подписи, hover-тултип, zoom/pan колесом/перетаскиванием
    и кнопками, клавиатура: стрелки — пан, `+`/`-`/`0`/`Home`, `Escape`);
    zoomable heatmap выбранной модели/метода (log2(CPM+1) из объявленного
    `cpm_matrix.tsv`, топ-гены метода, аннотации log2FC/padj и метаданных образцов,
    стрелки — выбор клетки, Shift+стрелки — пан, `+`/`-`/`0`, `Escape`) и
    отдельные zoomable heatmap-матрицы `cross_model` (gene effects
    inferential/descriptive и fgsea NES с аннотациями класса/метода модели);
    QC/генсеты/de_comparison/cross_model/annotation_coverage/wgcna — через
    проводник таблиц; локальные относительные ссылки на отчёты (`../...`).
  - **Доступность и статические fallback'и:** skip-link, `tabindex`, `role="img"`,
    `aria-label`, `aria-describedby`, `aria-live`/`role="status"`, `aria-sort`,
    видимый focus, нативные `<select>`/`<input>`/`<button>`/`<details>`,
    клавиатурные обработчики и доступная таблица значений heatmap. В HTML всегда
    предрендерена ограниченная статическая версия (`#static-fallback`: модели,
    статусы методов, превью DE/QC/cross-model, шаги плана, ссылки) и `<noscript>`:
    без JavaScript она остаётся видимой, а интерактивные элементы скрываются.
  - **Ограничение размера:** лимиты `dashboard.*` применяются на уровне таблиц,
    volcano-точек (детерминированный равномерный шаг по загруженным строкам) и
    heatmap; для каждого усечения записываются `total_rows`/`shown_rows`/
    `truncated`/`selection` и `strategy` — тихого усечения нет. Проверено на
    синтетической фикстуре из 50 моделей (`tests/test_dashboard.py`: время
    генерации и размер HTML/JSON ограничены).
  - `dashboard_data.json` — компактный машиночитаемый датасет (модели, методы,
    статусы, таблицы, volcano-точки, heatmap-значения, QC/cross_model, ссылки);
    `dashboard.manifest.json` — `files`/`file_sizes`, `status`, `options`,
    `data_caps`, `inputs`, `model_statuses`, `section_statuses`, `issues`,
    `caveats`.
- **Проверки:** `bin/check_results.py` проверяет `dashboard/dashboard.manifest.json`
  по плану (`--config`), файлы/размеры/HTML и stale-файлы в `results/dashboard/`
  и в scan-режиме; `run_manifest` включает артефакты дашборда; `summary_report.qmd`
  содержит ссылку на `../dashboard/dashboard.html` и `dashboard_data.json`.
  Тесты: `tests/test_dashboard.py` (план/правила/схема/валидация/конвертер/
  check_results, контракт данных, missing/skipped/NA/descriptive, volcano/heatmap
  контролы, offline/клавиатура/static fallback, caps/truncation, 50-модельный
  фикстур, `node --check` JS при наличии node), обновлены
  `tests/test_analysis_plan.py`, `tests/test_check_results.py`,
  `tests/test_run_manifest.py`, `tests/test_benchmarks_wiring.py`,
  `tests/test_summarize_benchmarks.py`; фикстура плана
  `tests/reference/repo_analysis_plan.json` (ранее `config/analysis_plan.json`)
  перегенерирована. Открытие `dashboard.html` из `file://` в браузере,
  keyboard/zoom и визуальная проверка выполняются вручную/на сервере (локально нет
  браузера; R/Quarto для самого дашборда не требуются). Локальный
  `python -m snakemake -n --cores 1 modern_de_all` проходит; `dashboard_all`/полный
  `-n` на Windows упирается в уже существующее в других правилах (`de_comparison`,
  `cross_model`, legacy и т.п.) несоответствие разделителей путей Snakemake 9, не
  связанное с самим dashboard (на Linux/CI DAG проверяется job `snakemake-dry-run`).

### Бенчмарки стадий и профили нагрузки (issue #11)

Для дорогих правил добавлены `benchmark:`-файлы Snakemake под
`logs/benchmarks/` (не в `results/`, поэтому канонические манифесты,
`bin/check_results.py` и артефакты `results/run_manifest.json` не меняются):
`de`, `modern_de`, `de_comparison`, `enrichplot_viz`, `annotation_resources`,
`annotation_coverage`, `wikipathways_gmt`, `qc`, `cross_model`, `wgcna`,
`report`/`summary_report` (Quarto), legacy-шаги, `prepare`, `summaries`,
`analysis_plan`, `run_manifest`. Пути предсказуемы:
`logs/benchmarks/models/<slug>/<rule>.tsv` для per-model правил и
`logs/benchmarks/<rule>.tsv` для глобальных. Snakemake перезаписывает файл
при каждом выполнении правила; поддерживаются стандартный формат и
`--benchmark-extended`. Все правила с `benchmark:` выполняются во внешнем
процессе (`shell:`/`script:`); бывшие in-process `run:` правила
(`analysis_plan`, `report_params`, `summary_report_params`, `run_manifest`,
`dashboard`, `de_excel`, `de_excel_joint`) перенесены в
`workflow/scripts/rule_*.py`, чтобы CPU/память не приписывались
долгоживущему процессу Snakemake (issue #33).

Суммаризация — отдельная опциональная цель (не входит в `all`, чтобы не
менять существующий DAG/тесты):

```bash
snakemake benchmark_summary --cores 1     # или snakemake benchmarks_all --cores 1
python workflow/scripts/summarize_benchmarks.py \
  --benchmarks-dir logs/benchmarks \
  --out-dir logs/benchmarks/summary \
  --config config/config.yaml
```

`workflow/scripts/summarize_benchmarks.py` читает TSV-бенчмарки, явно
обрабатывает отсутствующие/пустые/битые файлы и колонки, пишет
`logs/benchmarks/summary/`:

- `benchmark_jobs.tsv` — нормализованные записи по job;
- `benchmark_summary.tsv` — агрегация по правилу + модели: elapsed (wall),
  CPU time, peak RSS/VMS/USS/PSS (MB), I/O (bytes), mean load, threads,
  число job'ов, доля elapsed, счётчики `n_missing_*`;
- `benchmark_by_rule.tsv` — агрегация по правилу через все модели (top стадий);
- `benchmark_summary.html` — самодостаточный отчёт (top-правила, таблицы,
  issues, действующий `resources:` из конфига);
- `benchmark_summary.manifest.json` — `files`/`file_sizes`, `status`
  (`ok`/`partial`/`failed`/`empty`), детали файлов и явные `issues`.
  Пропущенные значения записываются как `NA` и считаются, а не заменяются
  нулём; `--strict` завершает CLI с ошибкой при статусе не `ok`.
  Невозможная атрибуция CPU/памяти (например `cpu_time > elapsed` при
  `threads: 1`, характерная для `run:`-блоков) помечается
  `status=unattributable`, попадает в `issues`/`unattributable_jobs` и
  исключается из всех агрегатов (`unattributable_job_count`,
  `excluded_job_count`), а не суммируется молча (issue #33).

Воспроизводимые фикстуры для трёх профилей нагрузки лежат в `benchmarks/`:

| Профиль | Образцы | Модели | Нагрузка |
|---|---|---|---|
| `descriptive` | 2 (1 vs 1) | 2 (`Condition`, `Contrast2`) | two-sample log2FC-only, 120 синтетических генов |
| `replicated` | 8 (4 vs 4) | 2 (`Condition`, сбалансированный `Batch`) | DESeq2/limma-voom/limma-trend, fgsea/GSVA/ssGSEA |
| `many_model` | 8 (4 vs 4) | 9 сбалансированных предикторов | тот же инференциальный стек на каждую модель (масштабирование) |
| `representative` | 24 (12 vs 12) | 3 (`Condition`, `Batch`, `Group`) | репрезентативный масштаб (issue #34): 2000 синтетических генов, DESeq2 + limma-voom/limma-trend + plots |

`benchmarks/run_fixture.py` создаёт временный проект (линкует/копирует
реальные `Snakefile`, `workflow/`, `reports/`), детерминированно генерирует
counts/samples и офлайн-кэш синтетической аннотации/генсетов
(`resources/annotation_cache/bench/`, без сети) и запускает Snakemake с
`--benchmark-extended`. Команды для сервера `eimb2-internal`:

```bash
export PATH=/local/klimovKA/envs/rtrans/bin:$PATH
for p in descriptive replicated many_model representative; do
  python benchmarks/run_fixture.py generate --profile "$p" --out-dir "/tmp/rtrans_bench/$p" --force
  python benchmarks/run_fixture.py run --profile "$p" --out-dir "/tmp/rtrans_bench/$p" --cores 4 --target all
done
python benchmarks/compare_fixtures.py \
  --project descriptive=/tmp/rtrans_bench/descriptive \
  --project replicated=/tmp/rtrans_bench/replicated \
  --project many_model=/tmp/rtrans_bench/many_model \
  --project representative=/tmp/rtrans_bench/representative \
  --out-dir /tmp/rtrans_bench/comparison
```

Методика, ограничения и порядок обновления эталонов:
`benchmarks/README.md` и `docs/architecture.md` раздел 18. Замеры выполнены
на `eimb2-internal` (2026-12-20, `--cores 4`, Snakemake 9.27.2, R 4.5.3,
Quarto 1.11.9, после исправления атрибуции issue #33): все три профиля
(`descriptive`, `replicated`, `many_model`) завершились `ok`,
`unattributable_job_count=0`; итоги — `descriptive` 45.35 с elapsed / 32.30 с
CPU, `replicated` 82.99 / 69.62, `many_model` 338.93 / 293.65; сводка и
per-rule метрики сохранены в `benchmarks/baselines/measured_baseline.yaml`
(`status: measured`), таблица — в разделе 18, сырые артефакты —
`/local/klimovKA/rtrans_trials/benchmark_issue33/`. Прежние значения
2026-12-18 для `run:`-правил (`analysis_plan`, `report_params`,
`summary_report_params`, `run_manifest`) включали CPU процесса Snakemake и
заменены. Шаблон для будущих замеров остаётся
`benchmarks/baselines/measured_baseline.template.yaml` (`status: unmeasured`);
дефолты `resources:` не изменялись до ревью измерений на реальных данных.

Репрезентативный профиль `representative` (issue #34: 24 образца, 3 модели,
2000 генов, DESeq2 + limma-voom/limma-trend + plots) прогнан на
`eimb2-internal` 2026-12-20 (`--cores 4`): 41/41 шагов, 40 benchmark jobs,
status `ok`, wall elapsed 30.6 с, максимальный peak RSS 908.04 МБ
(`modern_de_de`). Существующие дефолты `resources:` как минимум в 15 раз выше
наблюдавшегося peak RSS и оставлены консервативными запросами (реальные
исследования могут быть крупнее); снимок —
`benchmarks/baselines/representative_measured_2026-12-20.yaml`, сырые сводки —
`docs/validation/representative_workload/`, калибровочная таблица и
обоснование — `docs/validation/representative_workload_summary.md`,
`benchmarks/resource_defaults.yaml` (`status: measured_conservative`,
блок `calibration`). Глобальный `resources.mem_mb` объявлен deprecated и
не используется: удалён из новых конфигов (`bin/rtrans-params-to-yaml.py`,
`config/config.yaml`), в JSON-схеме остаётся `deprecated: true` для обратной
совместимости, а валидация выдаёт предупреждение `resources_mem_mb_deprecated`;
используйте ключи `resources.<step>_mem_mb`.

**Бенчмарк кэша counts (issue #10):** `benchmarks/counts_cache_benchmark.py`
генерирует детерминированные overlapping (общие образцы/файлы у нескольких
«моделей») и disjoint (у каждой модели свои образцы/файлы) фикстуры, запускает
`benchmarks/counts_cache_benchmark.R` в отдельных R-процессах для режимов
`cache` (`counts.cache=auto`) и `direct` (`counts.cache=off`) и пишет в
`--out-dir` `counts_cache_benchmark.tsv`, `counts_cache_summary.tsv`,
`counts_cache_comparison.tsv`, `counts_cache_summary.md` и
`counts_cache_benchmark.manifest.json` (время/CPU, `/proc/self/io` I/O и peak
RSS на Linux, иначе `NA` с явными счётчиками; подписи матриц для проверки
идентичности значений/порядка). Команда для сервера:

```bash
python benchmarks/counts_cache_benchmark.py run \
  --out-dir /tmp/rtrans_counts_bench \
  --consumers 9 --samples 8 --genes 300 --disjoint-samples 2
```

Реальные замеры выполнены на сервере `eimb2-internal` (2026-12-18, R 4.5.3,
9 потребителей × 8 образцов × 300 генов, 2 disjoint-образца):
- `overlapping`: 8 hits / 1 miss; cache vs direct — elapsed 1.408 vs 1.188 с,
  чтение 4.92 vs 6.90 МБ (`rchar`, −28.7%), peak RSS 93.51 vs 93.25 МБ;
  матрицы идентичны.
- `disjoint`: 0 hits / 9 misses; cache vs direct — elapsed 2.344 vs 1.163 с,
  чтение 9.45 vs 6.68 МБ, peak RSS 93.52 vs 93.27 МБ; матрицы идентичны.
Вывод: кэш снижает I/O для overlapping на крупных/повторных чтениях, но на
маленьких файлах и disjoint-моделях прямой путь (`counts.cache: "off"`)
предпочтительнее; дефолт `auto` оставлен. Снимок —
`benchmarks/baselines/counts_cache_measured.yaml`, сырые результаты —
`/local/klimovKA/rtrans_trials/counts_cache_bench/`.

**Ресурсные дефолты (текущие запрошенные значения, не измерения):**

| Правило(а) | Threads (ключ) | `mem_mb` (ключ) |
|---|---|---|
| `de` | `resources.de_threads` = 1 | `resources.de_mem_mb` = 12000 |
| `modern_de` | `resources.modern_de_threads` = 1 | `resources.modern_de_mem_mb` = 16000 |
| `enrichplot_viz` | 1 | `resources.enrichplot_mem_mb` = 12000 |
| `de_comparison` | 1 | `resources.de_comparison_mem_mb` = 4000 |
| `annotation_resources` | 1 | `resources.annotation_mem_mb` = 16000 |
| `annotation_coverage` | 1 | `resources.annotation_coverage_mem_mb` = 4000 |
| `qc` | 1 | `resources.qc_mem_mb` = 4000 |
| `cross_model` | 1 | `resources.cross_model_mem_mb` = 8000 |
| `wgcna` | `resources.wgcna_threads` = 4 | `resources.wgcna_mem_mb` = 32000 |
| `report` / `summary_report` (Quarto) | 1 | `resources.report_mem_mb` = 8000 |
| `dashboard` (офлайн-HTML, issue #18) | 1 | `resources.dashboard_mem_mb` = 2000 |
| legacy-шаги (`heatmaps`, `indetails`, `enrichment`, `topgo_enrichment`, `kegg_viz`, `profile`, `summaries`) | 1 | `resources.step_mem_mb` = 12000 |
| `prepare` | 1 | `resources.prepare_mem_mb` = 16000 |
| `run_manifest` | 1 | `resources.run_manifest_mem_mb` = 500 |
| `wikipathways_gmt` | 1 | 2000 |
| `report_params`, `summary_report_params`, `analysis_plan` | 1 | 200 |
| `benchmark_summary` | 1 | 500 |

`resources.mem_mb` объявлен deprecated и не читается ни одним правилом
(issue #34; удалён из новых конфигов, старые конфиги валидны с предупреждением
`resources_mem_mb_deprecated`). Используйте специфичные ключи выше. Снимок
дефолтов, калибровка и тесты на соответствие правилам —
`benchmarks/resource_defaults.yaml`, `docs/validation/representative_workload_summary.md`,
`tests/test_benchmarks_wiring.py`. Дефолты сохранены консервативными по
результатам репрезентативного бенчмарка (issue #34).

**Потоки и пользовательские overrides:** `threads:` правила — верхний
предел на job; фактический параллелизм задаёт `--cores N` (например,
`wgcna_threads: 4` работает только при `--cores >= 4`). Переопределение
ресурсов без правки `config/config.yaml` — через `--configfile` с
YAML-файлом (ресурсный override сохраняет consistency-проверки; для
вложенного `resources:` используйте `--configfile`, а не `--config
key=value`, который задаёт ключи верхнего уровня); проверка перед запуском:
`python bin/check_config.py config/config.yaml --configfile <override.yaml>`.
Примеры и ограничения — в `benchmarks/README.md`.

### Публикационные материалы (`publication`, цель `publication_all`, `steps.publication`)

Глобальный шаг `publication` (флаг `steps.publication`, по умолчанию `true`;
зависит от включённых манифестов/отчётов и `run_manifest`, если он включён)
генерирует редактируемый пакет для статьи из фактических данных запуска —
`results/publication/`:

- `methods.md` — редактируемый текст Methods (Markdown) из фактической
  конфигурации, таблицы образцов, манифестов стадий и `run_manifest.json`:
  организм/профиль, число образцов и групп, модели/дизайн/формулы/контрасты/
  референс-уровни, реально выполненные DE-методы и их параметры, описательные
  two-sample модели (явно без p-values), QC/annotation coverage/WGCNA/
  cross-model/de_comparison/enrichplot, пороги, ресурсы и версии; **шаги,
  отключённые/пропущенные или не имеющие манифеста, не описываются как
  выполненные**, а перечисляются отдельно в разделе «Skipped or not performed
  analyses»; fallback-и (DESeq2 `apeglm`→MLE, counts-cache fallback,
  annotation fallback и т.п.) вынесены явно;
- `methods.docx` — валидный DOCX-экспорт того же содержания (заголовки,
  параграфы, списки, таблицы) на stdlib (`zipfile` + OOXML), без
  `python-docx`/Pandoc/LibreOffice;
- `software_versions.tsv` — `component/role/version/source/status/detail`:
  версии берутся **только** из `run_manifest.json`
  (`package_versions`/`environment.runtime.r` и `.python`) либо из
  environment lock (`workflow/envs/rtrans.yaml` / `run_manifest.environment.lock`);
  при отсутствии — явный статус `not_recorded`/`not_available`, версии не
  выдумываются; перечень пакетов соответствует реально выполненным методам
  (например, `apeglm` не попадает при MLE-fallback, WGCNA/fgsea/GSVA — при
  отключённых шагах/отсутствии результатов);
- `references.bib` — BibTeX только для реально использованных инструментов/
  методов (DESeq2, apeglm, limma/edgeR, fgsea, GSVA, WGCNA, clusterProfiler/
  ReactomePA/DOSE, topGO, pathview, Quarto, Snakemake, R/Python); неиспользованные
  методы/пакеты не цитируются;
- `supplementary_tables/` — `samples.tsv`, `sample_groups.tsv`,
  `models_design.tsv`, `de_methods.tsv`, `de_comparison.tsv`, `qc_summary.tsv`,
  `resources_timings.tsv`, `skipped_fallbacks.tsv`; отсутствующие/пропущенные
  данные записываются явными статусами/`NA`, не нулями;
- `publication.manifest.json` — `files`/`file_sizes`/`status`/`inputs` (SHA-256
  источников) и `facts` (шаги, методы, описательные модели, fallback-и,
  ссылки); проверяется `bin/check_results.py` в режимах `--config` и
  сканирования (`results/publication/`, stale-файлы и размеры).

Запуск: `snakemake publication_all --cores 1` (или `all`), либо напрямую
`python workflow/scripts/publication.py --root . --config config/config.yaml
--results-dir results --out-dir results/publication`. `run_manifest.json`
пишется до публикации (публикация использует свежие версии/тайминги/fallback-и),
а собственно `results/publication/` исключён из artifacts `run_manifest` как
производный пакет, валидируемый собственным манифестом. Тесты:
`tests/test_publication.py` (полный стек + fallback/descriptive/skipped +
DOCX/BibTeX/таблицы + `check_results`; отдельные проверки «unused methods
never credited», missing/partial манифестов и версий, план/схема/конвертер/CLI).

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
- [x] Трек A: `workflow/scripts/plot_utils.R` + исправления `enrichplot_viz`
      (перенос/усечение подписей, динамические размеры холста, ограничение
      категорий для dotplot/cnetplot/emapplot/heatplot; emapplot считается после
      переноса подписей); обёртки legacy enrichplot-функций и `png.mod`;
      переписаны Quarto-отчёты (HTML-таблицы, компактная GSVA-сводка + heatmap,
      `formatC` для p-value, `<details>`, base64-панели);
      legacy-выходы раскладываются из скрытого `.legacy/` в канонические папки,
      `summaries` → `results/summaries/`, добавлен `bin/check_results.py`.
- [x] Трек B: organism-профили (`workflow/organisms.yaml`), кэш аннотаций
      `annotation_resources` (Ensembl Plants/Fungi/custom GTF, OrgDb, EBI
      QuickGO, Zenodo Linum YY5 GO/KO, AmaranthGDB v3 GO/KEGG/MapMan, PLAZA
      MapMan, Plant Reactome, KEGG REST/KO→pathway, WikiPathways GMT),
      organism-независимые `modern_de`/`enrichplot_viz`/отчёты; статусы
      `skipped (not applicable for organism)` для человеко-специфичных баз.
- [x] Проверено на синтетических тестовых данных (6 организмов, полный `all`:
      `annotations → modern_de → enrichplot_viz → model_report + summary_report`):
      Arabidopsis (GO BP 5458 терминов, KEGG 164, Plant Reactome 232, MapMan
      4754, WikiPathways 25; ORA top-300 дал 113 GO BP терминов и др.),
      Medicago (Plant Reactome 236 путей, 1428 генов; ORA 2 термина),
      Linum (GO 7974 BP, KO KEGG 137; ORA 173 GO BP терминов), Amaranthus
      (GO 6717 BP, KEGG 396, MapMan 6298; ORA 63 GO BP), Aspergillus (GO 2179
      терминов/1289 генов, KEGG 159; ORA 9 KEGG), S. cerevisiae (GO 8176
      терминов/6164 гена, KEGG 144, WikiPathways 100; ORA 53 GO BP). Тестовые
      наборы и конфиги: `/local/klimovKA/rtrans_tests/<organism>/` (на сервере).
- [x] Лист `Model design` в Excel-конвертере (формулы, коэффициенты,
  контрасты, референсные уровни сохраняются при повторной конвертации);
  шаблон обновлён.
- [x] WGCNA для не-legacy организмов: `step_wgcna.R`/`wgcna.smk` считают CPM из
  валидированных raw counts по `samples`/`counts` (legacy-путь через
  `CPMs.tsv` сохранён), используют современный кэш аннотаций; проверено на
  синтетике Arabidopsis (13 модулей, 13 файлов, `check_results` учитывает
  `wgcna.manifest.json`).
- [x] Автотесты (`tests/`) и CI workflow (`.github/workflows/ci.yml`):
  Python unit-тесты, R-интеграционные тесты `step_modern_de.R` и поэтапные
  `tests/test_modern_de_stages.R`,
  R-тесты `enrichplot_inputs.R` (манифестные входы enrichplot: reused
  directory, disabled DE, limma-trend-only, missing artifacts, descriptive
  comparisons) и Snakemake dry-run.
- [x] Полный прогон Atlant по обновлённому коду в новой папке
  `/local/klimovKA/rtrans_trials/drought_atlant/retest` (88 моделей: 24
  DESeq2/limma + 64 two-sample log2FC-only; 267 шагов, 2:07 на 32 ядрах;
  88 отчётов моделей + сводный; `check_results.py --config` — OK).
- [x] Реальный end-to-end reference-прогон #42 (Linum Atlant, 184 образца,
  13 моделей включая 5 paired `~ PairBlock + Condition_*`, полный DAG,
  1337 артефактов) в чистом pinned окружении по explicit lockfile:
  `snakemake all --cores 16` + `check_config` + `check_results` +
  `check_run` — все exit 0; рецепт, конфиг, компактный baseline (метрики,
  SHA-256 всех манифестов, версии R/Python, проверки) и ограничения —
  в `tests/reference/real_atlant_2026/` (сырые данные не коммитятся);
  контракт проверяется `tests/test_real_reference_run.py`. Заодно исправлен
  баг `_collect_r_versions` в `run_manifest.py` (лишняя `}` в R-коде из-за
  чего runtime R/пакеты ошибочно писались как `unavailable`) — теперь
  reference manifest фиксирует R 4.5.3 и версии пакетов.
- [ ] Сверка с эталонным прогоном старой версии (R 3.6 / Bioc ~3.10): solve
      старого окружения не собрался; проверки — функциональные на современном
      стеке.

## Поиск и карточка гена (`gene_lookup`, issue #19)

Глобальный шаг `gene_lookup` (правило `workflow/rules/gene_lookup.smk`,
скрипты `workflow/scripts/step_gene_lookup.py` + `gene_lookup.py`, цель
`gene_lookup_all`, флаг `steps.gene_lookup`, по умолчанию `true`, требует
`modern_de`) собирает единый индекс генов эксперимента и самодостаточный
offline-отчёт `results/gene_lookup/gene_lookup.html` (без CDN/внешних
скриптов) — читатель может проследить ген по всем моделям, не открывая отчёт
каждой модели по отдельности.

- **Источники (строго manifest-declared):** активные
  `models/<slug>/modern/modern_de.manifest.json` и объявленные в них
  DE-таблицы (`de_deseq2_{apeglm,mle}.tsv`, `de_limma_voom.tsv`,
  `de_limma_trend.tsv`, для two-sample — `de_log2fc_only.tsv`) и
  `cpm_matrix.tsv`; опционально `de_comparison` (`de_method_overview.tsv`,
  `de_method_pairs.tsv`, `de_sign_disagreements.tsv`), `wgcna`
  (`module_assignments.tsv`), `annotation_coverage`
  (`identifier_mapping.tsv`) и кэш аннотации
  `resources/annotation_cache/<code>/annotation.tsv`. Необъявленные/устаревшие
  файлы не читаются; отсутствие файла/модуля/таблицы — явный статус
  (`not available`/`missing`), без zero-fill.
- **Поиск и disambiguation:** по стабильному `gene_id` (точное/нормализованное
  casefold+trim сравнение, в т.ч. без версии Ensembl), символу, алиасам и
  Entrez. Опциональные колонки `aliases`/`synonyms` (разделители `| ; ,`) и
  `uniprot` в `annotation.tsv` поддерживаются; при их отсутствии явно
  документирована нормализация casefold/trim + компактный alphanumeric-key
  fallback. Неоднозначные символы/алиасы возвращают **список кандидатов**
  (`gene_id`, символ, биотип, описание, поле совпадения), а не выбирают один
  молча; неизвестный ID/символ даёт явный `not found` (без выдуманных
  записей). То же самое реализовано в Python (`gene_lookup.search_genes`) и в
  inline-JS HTML.
- **Структурный/фасетный и пакетный поиск (issue #79):** в
  `gene_lookup.html` и Python-хелперах (`parse_search_query`,
  `evaluate_search_query`, `search_genes_structured`, `bulk_search_genes`)
  поддержаны условия `model:`, `method:`, `direction:`, `padj<0.05`,
  `pvalue<=...`, `|log2FC|>=1`, `abs_log2FC>=1`, `log2FC>=...`, `stat>=...`,
  `family:`, `orthogroup:`, `family_source:`, `panel:`, `consensus:<status>`
  и `consensus:>=k/N`; кавычки/экранирование, AND по умолчанию, `OR` в
  верхнем регистре; неизвестные/неоднозначные значения дают явные
  `invalid_query`/`ambiguous` с кандидатами. В HTML добавлены пакетный
  ввод/загрузка списка (FileReader, offline) с таблицей
  mapped/unmapped/ambiguous/duplicate и TSV `gene_lookup_bulk_results.tsv`,
  явные лимиты/усечение (`limits`/`search` в манифесте), глубокие ссылки
  (`?gene=`, `?q=`, `?query=`, `?panel=`, `?family=`, `?orthogroup=`,
  `?model=`, ...), выбор генов чекбоксами с экспортом
  `gene_lookup_selection.tsv`/`gene_lookup_selection_ids.txt` и командой
  `bin/rtrans-gene-panel --genes-file`. `overview`/`gene_panels` ссылаются на
  отфильтрованные карточки/семейства/панели; `--genes-file` пишет provenance
  в манифест/README/Sources; полная семантика — в
  [docs/gene_search.md](../gene_search.md).
- **Карточка гена объединяет:** нормализованную экспрессию (CPM и
  `log2(CPM+1)` по образцам/моделям; при отсутствии матрицы — явный статус);
  DE-оценки по моделям и методам (`log2FC`, `padj`, метод, направление
  эффекта; для `two_sample_log2fc_only` — явно `descriptive two-sample log2FC
  (no p-values)`, `padj` не показывается как inferential); согласие методов
  (per-gene sign agreement + `de_comparison` pair-метрики и
  `de_sign_disagreements`); WGCNA membership (`module`, `module_label`,
  `own_kME`; отсутствие гена в выбранных генах или WGCNA —
  `not in WGCNA selected genes`/`not available`); аннотацию
  (`symbol`/`biotype`/`description`/`entrez`/алиасы) и
  `annotation_coverage`; детерминированные внешние ссылки (Ensembl по
  профилю организма и `gene_id`, NCBI Gene по Entrez, UniProt/InterPro по
  accession или UniProt search по символу+taxid) — при отсутствии нужного
  ID/профиля ссылка помечается `unavailable` с причиной.
- **Ссылки обратно к моделям и provenance:** относительные ссылки на
  `models/<slug>/report/model_report.html` (если отчёт есть; иначе явный
  статус + ссылка на манифест), `modern_de.manifest.json`, DE-таблицы и
  `de_comparison.html`; переходы «previous/next gene» и между кандидатами.
  UI доступен с клавиатуры/ARIA (`role=combobox/listbox`, `aria-live`,
  ArrowUp/Down/Enter/Escape), есть фильтр по модели/наличию DE, экспорт
  кандидатов TSV и гена JSON. Static fallback: `<noscript>` и
  предрендеренная таблица генов (первые N с явной пометкой об усечении,
  полный список — в `gene_index.tsv`).
- **Выходы (`results/gene_lookup/`)**: `gene_lookup.html`,
  `gene_lookup.manifest.json` (`files`/`file_sizes`, статус, `source_files`,
  предупреждения, `model_status`, `expression_embedding`),
  `gene_lookup_data.json`, `gene_index.tsv`, `gene_aliases.tsv`,
  `gene_annotations.tsv`, `gene_de.tsv`, `gene_method_agreement.tsv`,
  `method_agreement_overview.tsv`, `gene_model_status.tsv`,
  `de_method_status.tsv`, `gene_expression_summary.tsv`, `gene_wgcna.tsv`,
  `gene_external_links.tsv`. В `gene_lookup.html` встраивается sample-level
  CPM/log2CPM в пределах бюджета (`DEFAULT_MAX_EMBEDDED_EXPRESSION_VALUES =
  500000` значений); при превышении бюджета summary-статистика остаётся в
  HTML, а sample-level значения — в исходной CPM-матрице (явная пометка
  `sample_level_embedded=false` и причина в манифесте/JSON/HTML).
  `bin/check_results.py` проверяет `gene_lookup/gene_lookup.manifest.json`
  (включая `--config` и scan-режим, stale/размеры) и `gene_lookup.html`;
  сводный отчёт `reports/summary_report.html` ссылается на
  `../gene_lookup/gene_lookup.html`; `run_manifest` и `analysis_plan`
  включают новый шаг. Тесты: `tests/test_gene_lookup.py` (синтетический
  мультимодельный фикстур: inferential, descriptive, missing DE/manifest,
  duplicate symbol/alias, missing WGCNA, alias/unknown search, external links,
  HTML/offline/ARIA/fallback, manifest sizes, `check_results`,
  производительность), `tests/test_gene_lookup_wiring.py` (план/правило/
  схема/валидация/конвертер/отчёты/документация). Локально R/Quarto не
  требуются: шаг полностью на Python; на сервере/CI нужно проверить открытие
  `gene_lookup.html` из `file://` в браузере и реальные данные/ссылки.

## Анализ выживаемости с явными метаданными событий и цензурирования (`survival`, issue #24)

Длительность наблюдения (follow-up) сама по себе не задаёт событие, а
time-to-event вопросы принципиально отделены от обычных моделей
«экспрессия ~ числовой предиктор». Шаг `survival` (цель `survival_all`,
правило `workflow/rules/survival.smk`, скрипты `workflow/scripts/survival.R`,
`step_survival.R` и Python-зеркало валидации `survival_metadata.py`) является
**opt-in**: без блока `survival:` в `config/config.yaml` шаг пропускается с
явной причиной `not_configured` в `analysis_plan.json` и не меняет `all` /
существующие конфиги.

### Обязательные метаданные (без угадывания)

```yaml
survival:
  time_column: days to recurrence        # колонка времени в samples.tsv
  time_unit: days                        # days | weeks | months | years (обязательно, без конвертации)
  event_column: recurrence_status        # колонка кодов события/цензурирования
  event_codes: [1]                       # явные значения события (можно строки, напр. ["recurrence"])
  censor_codes: [0]                      # явные значения цензурирования (не пересекаются с event_codes)
  # опционально:
  event_time_column: days to recurrence  # если задано: time_column = follow-up; для событий event_time <= follow-up
  time_unit_column: time_unit_label      # построчная единица должна совпадать с time_unit
  subject_column: subject_id             # дубликаты subject исключаются/сообщаются
  group_column: group                    # заранее заданные группы для KM/log-rank
  covariates: [age, group]               # числовые — непрерывные на 1 единицу; категориальные — через reference_levels
  reference_levels: {group: B}           # обязательный baseline для категориального ковариата
  padj_cutoff: 0.05                      # BH FDR порог (по умолчанию 0.05)
  ci_level: 0.95                         # уровень Wald CI
  ties: efron                            # efron | breslow
  padj_method: BH                        # только Benjamini-Hochberg
  min_samples: 10                        # минимум валидных образцов (иначе явная ошибка)
  min_events: 5                          # минимум событий (иначе явная ошибка)
  top_genes: 20                          # top-гены для отчёта/PH-диагностики (FDR — по всем протестированным)
```

Валидация (`config_validation.py` + `survival_metadata.py`, а также R-шаг):
отсутствие любого обязательного поля — ошибка конфигурации; `steps.survival:
false` — `disabled_by_config`; `steps.survival: true` без блока `survival:` —
ошибка. По записям выявляются и явно перечисляются в
`survival_issues.tsv`/предупреждениях: пустые/нечисловые/отрицательные/нулевые
времена, неизвестные коды события, конфликт «событие после follow-up»
(`event_time > time`), непустое event-time у цензурированной записи, отсутствие
event-time у события, дубликаты sample/subject, несовместимые/неизвестные
единицы, пропущенные ковариаты/группы, отсутствующие counts. Проблемные записи
**исключаются** (без импутации и без вывода события из длительности
наблюдения); если валидных образцов/событий меньше `min_samples`/`min_events`
или событий нет — шаг завершается явной ошибкой. Событие определяется только
совпадением с `event_codes`/`censor_codes` (номерные коды канонизируются:
`1`, `"1"`, `"1.0"` → `"1"`; текстовые коды сравниваются с точностью до
пробелов). При наличии `survival:` колонки времени/события, использованные как
предикторы в обычных `models`, дают явное предупреждение
`survival_column_used_as_model_predictor` (существующий `config.yaml` без
`survival:` не затронут).

### Что моделируется и как документируются допущения

- **Генные ассоциации (основной результат):** отдельная Cox PH модель на ген
  (`survival::coxph`, right-censored) для непрерывной экспрессии
  `log2(CPM + 1)` (CPM = count / library_size × 1e6, library_size = сумма
  валидированных raw counts по генам образца, prior count = 1; единый
  детерминированный расчёт без скрытой зависимости от edgeR), опционально с
  ковариатами. Выдаются `coefficient`, `hazard_ratio` (на 1 единицу
  log2(CPM+1)), `se`, `z`, двусторонний Wald `p_value`, Wald CI (`ci_low`,
  `ci_high` при `ci_level`), `padj` (BH по всем генам с оценённой моделью) и
  явный `status` (`ok`, `skipped_constant_expression`, `error`, `not_estimable`).
  Константные по экспрессии гены не тестируются и явно перечислены.
- **Мультипликативность:** BH FDR по всем протестированным генам; порог
  `padj_cutoff` и лимит `top_genes` записаны в манифест, `survival_methods.tsv`
  и HTML; significance — только `padj <= padj_cutoff` (без скрытых порогов по
  HR). `fdr_significant` в таблице; полная таблица не усекается.
- **Диагностика:** `events_per_variable` = events / число коэффициентов
  (флаг `low_epv` при < 10 — эвристика, не гарантия), перехват
  предупреждений/ошибок `coxph` (`convergence_warnings`, статусы
  `error`/`not_estimable`), эвристический флаг `separation_suspected`
  (|β| > 15, SE > 10 или separation-предупреждение), проверка
  пропорциональных рисков `cox.zph(transform="km")` для top-генов
  (`survival_ph_diagnostics.tsv`, диагностический alpha 0.05).
- **Групповой анализ (опционально, только предзаданный `group_column`):**
  Kaplan-Meier медианы по группам и log-rank тест (`rho = 0`) в
  `survival_group_summary.tsv`/`survival_group_tests.tsv`; при <2 группах или
  <2 событиях — явный статус `not_testable`, без фиктивного p-value.
  Непрерывная экспрессия **не дихотомизируется** по медиане/оптимальной точке.
- **Допущения и ограничения (фиксируются в `survival_methods.tsv`, HTML,
  манифесте):** правое цензурирование предполагается независимым
  (неинформативным), конкурирующие риски и левое усечение/отложенное включение
  не моделируются, time-varying ковариаты не поддерживаются, единицы времени
  не конвертируются, proportional hazards предполагаются для каждой генной
  модели (диагностика не гарантирует отсутствие нарушения), непрерывная
  экспрессия входит линейно в log-hazard, пропуски — complete-case без
  импутации, результаты — ассоциации, не причинность.

### Выходы и интеграция

`results/survival/`: `survival.manifest.json` (`files`/`file_sizes`/`status`,
`config`, `thresholds`, `metadata_summary`, `gene_summary`, `group_analysis`,
`ph_diagnostics`, `issues`, `warnings`, `counts_validation`),
`survival.html` (самодостаточный отчёт с допущениями, диагностикой,
неопределённостью и мультипликативностью), `survival_samples.tsv`,
`survival_issues.tsv`, `survival_methods.tsv`, `survival_covariates.tsv`,
`survival_gene_associations.tsv`, `survival_top_genes.tsv`,
`survival_ph_diagnostics.tsv`, `survival_group_summary.tsv`,
`survival_group_tests.tsv`. Шаг включён в `analysis_plan.json`
(`not_configured` без блока `survival:`), `common.smk`/`Snakefile`
(`survival_all`), `bin/check_results.py` (manifest/HTML, `--config` и scan,
stale/размеры), `run_manifest` (предупреждения/пропуски),
`reports/summary_report.qmd` (секция и ссылка на `survival.html`). В
`workflow/envs/rtrans.yaml` и `rtrans-bioc-ci.yaml` добавлен `r-survival`, в
`.github/workflows/ci.yml` (`r-tests`) — `any::survival` и
`Rscript tests/test_survival.R`. Тесты: `tests/test_survival.R` (синтетический
цензурированный fixture с известными эталонными значениями Cox HR/SE/p/CI/BH,
age-adjusted модель, категориальный ковариат, log-rank p, KM медианы,
PH-диагностика, валидация конфликтных записей, CLI-прогон) и
`tests/test_survival_wiring.py` (валидация/план/check_results/конвертер/env/CI).
R/Quarto локально могут отсутствовать: R-тест нужно прогнать на CI/сервере
(`Rscript tests/test_survival.R`) и проверить Snakemake dry-run с реальным
`survival:`-конфигом.

## Feasibility/scoping-заметки (P3, issues #25 и #26)

Материалы этапа оценки расширений, выходящих за рамки gene-level single-assay
RNA-seq workflow; основной DAG, `all`/`modern_de_all`, конфиг-схема и R-код
не изменены. Индекс: [`docs/feasibility/README.md`](../feasibility/README.md).

- **Issue #25 — альтернативный сплайсинг как опциональный модуль:**
  [`docs/feasibility/alternative_splicing.md`](../feasibility/alternative_splicing.md)
  — сравнение входов (exon/transcript/junction counts, BAM/FASTQ,
  аннотация), идентификаторов/версий и organism profiles, методов
  (rMATS-turbo, SUPPA2, DEXSeq, DRIMSeq, edgeR `diffSplice`, leafcutter,
  MAJIQ/Whippet), ресурсных затрат и ограничений; proposed outputs/контракт
  манифеста, диагностика неподдерживаемых входов и решение (**NO-GO для
  ядра; GO (условный) для отдельного опционального модуля `splicing`**).
  Фикстура — `tests/fixtures/splicing/`, standalone-валидатор —
  `workflow/scripts/splicing_feasibility.py` (PSI из junction counts,
  `--list-diagnostics`, `--report`, `--psi-tsv`), тесты —
  `tests/test_feasibility_splicing.py`.
- **Issue #26 — multi-omics интеграция и выравнивание образцов:**
  [`docs/feasibility/multi_omics.md`](../feasibility/multi_omics.md) —
  sample identity (реестр образцов, subject/timepoint/batch, алиасы,
  matched/unmatched/повторные измерения), assay metadata, feature mappings
  с версиями/ambiguous/unmapped, missing-data handling (только явный `NA`,
  без zero-fill/импутации по умолчанию), provenance/checksum-требования,
  candidate approaches (concordance/CCA/sPLS-DIABLO/MOFA+/ассоциативные),
  ограничения, критерии валидации и решение (**NO-GO для ядра; GO
  (условный) для отдельного опционального прототипа `multi_omics`**).
  Matched/unmatched фикстура — `tests/fixtures/multi_omics/`,
  standalone-валидатор — `workflow/scripts/multi_omics_feasibility.py`
  (sample/feature alignment, маски пропусков, проверка provenance
  checksum), тесты — `tests/test_feasibility_multi_omics.py`.

## Временные ряды / time-course с явными метаданными времени (`time_course`, issue #23)

Longitudinal-анализ — отдельный **opt-in** шаг `time_course` (правило
`workflow/rules/time_course.smk`, цель `time_course_all`, флаг
`steps.time_course`, по умолчанию отсутствует/false). Без блока
`time_course:` план даёт `skip_reasons.time_course.code = not_configured`
(метаданные времени никогда не выводятся из имён колонок или paired-блока);
`steps.time_course: false` → `disabled_by_config`; `steps.time_course: true`
без блока `time_course:` — ошибка валидации. Все обычные legacy/modern шаги
не меняются.

```yaml
time_course:
  time_column: time_days        # обязательная колонка samples.tsv: конечные числа
  time_unit: days               # обязательная единица: hours|days|weeks|months|years (без конвертации)
  timepoint_order: [0, 6, 12]   # опционально: строго возрастающий явный порядок; перечисленные, но отсутствующие точки → missing_timepoint
  subject_column: subject_id    # опционально; при отсутствии явно берётся paired.subject_column (issue #22)
  subject_effect: fixed         # поддерживается только fixed (без random/mixed моделей)
  group_column: group           # опционально: group-specific траектории и group_by_time
  covariates: [age, batch]      # опционально; числовые continuous, категориальные требуют reference_levels
  reference_levels:
    batch: B1
  hypotheses:                   # опционально; по умолчанию все поддерживаемые
    - time_effect
    - group_by_time
    - within_subject_time_effect
    - timepoint_contrasts
  trend_model: linear          # linear (по фактическим числовым значениям времени) | spline (natural cubic ns)
  spline_df: 3                 # для trend_model: spline; требуется достаточно различных точек времени
  padj_threshold: 0.05
  lfc_threshold: 1.0
  ci_level: 0.95               # t-based CI средних траекторий (n >= 2)
  padj_method: BH
  min_samples: 4
  min_samples_per_timepoint: 2 # меньше → sparse_timepoint
  min_replicates: 2            # меньше в ячейке group × timepoint → sparse_timepoint_group
  min_timepoints: 2
  top_genes: 20
```

**Метаданные и гипотезы.** Время — конечные числа в `time_column`; единицы
задаются только `time_unit` и не конвертируются. `timepoint_order` должен быть
строго возрастающим и покрывать все наблюдаемые значения; иначе запись
исключается с `timepoint_not_in_order`, а перечисленные-но-отсутствующие точки
помечаются `missing_timepoint`. Повторные наблюдения согласованы с issue #22:
`time_course.subject_column` имеет приоритет, иначе явно используется
`paired.subject_column` (`subject_column_source` фиксируется в манифесте;
конфликт явных значений — ошибка); эффекты субъектов только фиксированные.
Поддерживаемые гипотезы (явно перечисляются в `hypotheses`, дизайн/статусы —
в `time_course_design.tsv`):

- `time_effect` — общий тренд (линейный по фактическим значениям времени или
  natural spline `splines::ns(time, df=spline_df)`), опционально с ковариатами;
- `group_by_time` — различие трендов каждой группы относительно явной
  reference-группы (`reference_levels[group_column]` или первая группа);
- `within_subject_time_effect` — тренд с fixed subject effects (subject
  dummies); при отсутствии повторных наблюдений — явный `not_applicable`;
- `timepoint_contrasts` — контрасты каждой последующей наблюдаемой точки
  против первой упорядоченной (факторная модель).

Гипотезы с отсутствующими предпосылками получают `not_applicable`; явный
запрос `group_by_time` без `group_column` или `within_subject_time_effect` без
subject-колонки — ошибка конфигурации. Выражение — `log2(CPM + 1)`
(CPM = count/library_size×1e6, library_size = сумма валидированных raw counts,
prior count = 1). Генные OLS-модели используют явные design matrix, partial
t-тесты (1 df) / partial F-тесты (>1 df), BH FDR внутри семейства каждой
гипотезы (включая пары gene × contrast). Константные гены —
`skipped_constant_expression`; rank-deficient/недостаточные дизайны —
`not_estimable_rank_deficient`/`not_estimable_no_residual_df` и др. с явными
статусами и NA p-value; тихих пропусков и p-value для описательных
траекторий нет.

**Валидация и разреженные/пропущенные точки.** Python-зеркало
`workflow/scripts/time_course_metadata.py` (используется `config_validation.py`
и тестами) и R-реализация проверяют обязательные `time_column`/`time_unit`,
конечность времени, принадлежность `timepoint_order`, дубликаты sample и
subject × timepoint, пропущенные subject/group/covariate, нечисловые
continuous-ковариаты, коллизии ролей, reference levels и пороги. Проблемы
записей исключают запись (complete-case, без импутации/NA→0) и попадают в
`time_course_issues.tsv` + warnings конфигурации/манифеста. Разреженные точки
(меньше `min_samples_per_timepoint`), ячейки group × timepoint
(`missing_timepoint_group`/`sparse_timepoint_group`) и запрошенные отсутствующие
точки (`missing_timepoint`) — предупреждения с явными флагами, без исключения
записей. Слишком мало валидных образцов/точек времени или невозможно
построить spline — явная ошибка с диагностикой. Нерегулярные расписания
моделируются по фактическим числовым значениям времени (равномерность не
предполагается). При наличии `time_course:` ролевые колонки времени/субъекта/
группы, используемые как предикторы обычных `models`, дают предупреждение
`time_course_column_used_as_model_predictor`.

**Результаты (`results/time_course/`).** `time_course_timepoints.tsv`
(порядок, n, missing/sparse, группы), `time_course_design.tsv` (гипотезы,
модели, rank/residual df, контрасты, статусы), `time_course_genes.tsv`
(`gene_id, hypothesis, contrast, model, n_samples, n_timepoints,
n_coefficients, df_num, df_den, statistic_type, statistic, effect_log2,
se_log2, p_value, padj, significant, lfc_significant, status, detail`),
`time_course_trajectories.tsv` (gene × timepoint × group: n, mean, median, SE,
t-CI, missing/sparse/missing_timepoint/sparse_timepoint флаги),
`time_course_issues.tsv`, `time_course_methods.tsv`, а также
`time_course_trajectories.html` (полный офлайн-отчёт с inline SVG
траекториями, полосами/погрешностями CI, маркировкой sparse/missing и
таблицами) и его канонический алиас `time_course.html`, `time_course.manifest.json`
(`files`/`file_sizes`/`status`, `config`, `thresholds`, `metadata_summary`,
`hypothesis_summary`, `issues`, `warnings`, `counts_validation`,
`provenance`). HTML не использует внешние CDN/скрипты; все текстовые
значения экранируются.

**Ограничения:** малые/несбалансированные выборки, разреженные и пропущенные
точки только помечаются (не импутируются), fixed subject effects не заменяют
random/mixed модели, between-subject ковариаты, постоянные внутри субъекта,
коллинеарны subject fixed effects (явный `not_estimable_rank_deficient`),
модели предполагают независимые ошибки (без повторных измерений ковариации),
BH FDR контролирует только внутри каждой гипотезы, экстремальные/нерегулярные
расписания требуют интерпретации с осторожностью; результаты — ассоциации, не
причинность.

Интеграция: `analysis_plan.py` (шаг `kind=analysis`, `scope=global`, opt-in
`not_configured`, inputs samples/config/counts), `common.smk`/`Snakefile`
(`time_course_all`), `bin/check_results.py` (top-manifest `(time_course)` +
scan/stale/размеры и HTML), `run_manifest.py` (warnings/missing/sparse),
`reports/summary_report.qmd` (ссылка на отчёт/fallback-текст),
`workflow/schemas/config.schema.yaml`, `config_validation.py`,
`benchmarks/resource_defaults.yaml`, фикстура плана
`tests/reference/repo_analysis_plan.json` (ранее `config/analysis_plan.json`).
Тесты: синтетические фикстуры `tests/fixtures/time_course/`
(`reference_samples.tsv`/`reference_counts.tsv` — регулярное расписание,
2 группы, 4 повторно наблюдаемых субъекта, 6 генов с 2 константными;
`irregular_samples.tsv` — нерегулярные 0/2/11; `sparse_samples.tsv`/`sparse_counts.tsv`
— sparse/missing точки и ячейки; `validation_samples.tsv` — конфликтные
записи), `tests/test_time_course.R` (независимые base R `lm`/`model.matrix`
эталоны для всех гипотез, spline partial F, нерегулярное расписание, CI
траекторий, rank deficiency, offline HTML, CLI/манифест; в CI `r-tests` как
`Rscript tests/test_time_course.R`) и `tests/test_time_course_wiring.py`
(валидация/план/check_results/конвертер/проводка/CI/HTML-escaping).
R/Quarto локально могут отсутствовать: R-тест нужно прогнать на
CI/сервере, а dry-run `time_course_all` — с реальным блоком `time_course:`.

## Шаблоны метаданных и onboarding-проверка (issue #43)

Для opt-in модулей (`paired`, `time_course`, `survival`) в репозитории есть
самодостаточные синтетические шаблоны в [`examples/metadata/`](../../examples/metadata/):
в каждом каталоге лежат `samples.tsv`, согласованный с ним по именам колонок
`counts.tsv` и валидный `config.yaml`. Все ID, группы, возрасты и counts —
**синтетические заглушки** (`SYN-...`), а не клинические данные; замените их
своими. Шаблоны проверяются реальными валидаторами
(`tests/test_metadata_templates.py`).

| Дизайн | Каталог | Ключевые колонки `samples.tsv` |
| --- | --- | --- |
| Paired / repeated measures | [`examples/metadata/paired/`](../../examples/metadata/paired/) | `Sample names`, `Subject`, `Condition` |
| Нерегулярный time-course (0, 2, 11 дней) | [`examples/metadata/time_course_irregular/`](../../examples/metadata/time_course_irregular/) | `Sample names`, `time_days`, `Subject`, `Group`, `Age`, `Batch` |
| Right-censored survival | [`examples/metadata/survival_right_censored/`](../../examples/metadata/survival_right_censored/) | `Sample names`, `time_days`, `event_status`, `Subject`, `Group`, `Age` |

## Диагностика смещений по длине транскриптов/уровню экспрессии (`bias_diagnostics`, issue #87)

Opt-in шаг `bias_diagnostics` (правило `bias_diagnostics`, цель
`bias_diagnostics_all`, флаг `steps.bias_diagnostics`, по умолчанию false)
требует явный блок `bias_diagnostics:` с таблицей длин транскриптов на уровне
генов (`transcript_lengths.source: user_tsv` + `path` или
`organism_annotation` с `annotation_table`/кэшем аннотации). Без блока шаг
пропускается с `not_configured`; валидация отклоняет отсутствующие/дублирующиеся
гены, неположительные/нечисловые длины, слишком мало генов/бинов и конфликтующие
опции forced-fit (`forced_slope`/`forced_intercept` несовместимы с `mode: fit`).

Диагностика (read-only) пишет в `results/bias_diagnostics/`: таблицы длин и
уровня экспрессии (`log2(CPM + pseudocount)`), детерминированные бины,
корреляции/регрессии logFC/stat против длины/экспрессии, графики,
`bias_diagnostics.html` и `bias_diagnostics.manifest.json` (SHA-256 входной
аннотации, правила бининга, число образцов/генов, предупреждения). Предупреждения
указывают на связь длины/экспрессии с logFC/DE-значимостью и на конфандинг с
биологическими группами; это ассоциативные доказательства, а не замена
экспериментальному дизайну/рандомизации/блокировке.

Опциональная ветка `logfc_adjustment` (по умолчанию выключена) поддерживает
`strength` 0..1 (0 = без изменений), `mode: fit|force`, `bad_fit_policy:
ignore|error`; формула
`adjusted_logFC = original_logFC - strength * (intercept + slope * log2(transcript_length / 1000))`.
Результаты пишутся ТОЛЬКО в `results/bias_diagnostics/transcript_length_adjusted/`
(маркировка `variant: transcript_length_adjusted`, exploratory; p-value не
пересчитываются; причины пропуска генов записываются), канонические DE-таблицы и
counts не изменяются. Ветка является исследовательской и не заменяет
канонические inferential результаты; подробности — `docs/bias_diagnostics.md`.

### Paired (`examples/metadata/paired/`)

```tsv
Sample names	Subject	Condition
SYN-P01-control	SYN-SUB-01	control
SYN-P01-treatment	SYN-SUB-01	treatment
SYN-P02-control	SYN-SUB-02	control
SYN-P02-treatment	SYN-SUB-02	treatment
```

В `config.yaml` обязательны `paired.subject_column` и непустые ID субъектов у
всех образцов; `condition_column` используется для диагностики пар, модель
задаёт fixed subject effect явно:

```yaml
paired:
  subject_column: Subject
  condition_column: Condition
  design: paired                 # auto | paired | repeated_measures
  subject_effect: fixed          # только fixed
models:
- name: Condition
  slug: condition
  formula: "~ Subject + Condition"
  contrast: {factor: Condition, numerator: treatment, denominator: control}
  reference_levels: {Condition: control}
  paired: true
```

`paired: true` требует `subject_column` в формуле; `paired: false` — явный
отказ от subject effect. Случайные/коррелированные эффекты не поддерживаются.
Дублирующиеся наблюдения subject × condition не удаляются молча, а
флагируются в QC/манифесте; пропущенные пары не восстанавливаются.

### Нерегулярный time-course (`examples/metadata/time_course_irregular/`)

```tsv
Sample names	time_days	Subject	Group	Age	Batch
SYN-TC-A1-T0	0	SYN-TC-A1	control	40	B1
SYN-TC-A2-T0	0	SYN-TC-A2	control	50	B2
SYN-TC-B1-T2	2	SYN-TC-B1	treated	45	B1
SYN-TC-B2-T11	11	SYN-TC-B2	treated	55	B2
```

Время задаётся конечными числами в `time_column`, единицы — только явным
`time_unit` (`hours|days|weeks|months|years`, без неявной конвертации).
Интервалы 0/2/11 не выравниваются: `trend_model: linear` использует фактические
числовые значения. `timepoint_order` должен быть строго возрастающим и
покрывать все наблюдаемые значения; иначе запись исключается с
`timepoint_not_in_order`, а отсутствующие запрошенные точки помечаются
`missing_timepoint`. Нулевое время допустимо как baseline (в отличие от
survival, где время должно быть > 0).

```yaml
time_course:
  time_column: time_days
  time_unit: days
  timepoint_order: [0, 2, 11]
  subject_column: Subject
  subject_effect: fixed
  group_column: Group
  covariates: [Age, Batch]
  reference_levels: {Batch: B1, Group: control}
  hypotheses: [time_effect, group_by_time,
               within_subject_time_effect, timepoint_contrasts]
  trend_model: linear
```

`subject_column` можно не дублировать, если задан `paired.subject_column`
(он используется явно, источник фиксируется в манифесте; конфликт значений —
ошибка). `group_by_time` требует `group_column`, `within_subject_time_effect`
— subject-колонку. Повторные наблюдения одного субъекта в одной точке времени
(дубликат subject × timepoint) исключаются и перечисляются в
`time_course_issues.tsv`; sparse/missing точки — только предупреждения.

### Right-censored survival (`examples/metadata/survival_right_censored/`)

```tsv
Sample names	time_days	event_status	Subject	Group	Age
SYN-S01	5	1	SYN-SUB-01	A	52
SYN-S02	9	0	SYN-SUB-02	B	61
SYN-S03	14	1	SYN-SUB-03	A	47
SYN-S04	21	1	SYN-SUB-04	B	68
```

Здесь `time_days` — время анализа: для события (`event_status = 1`) это время
события, для право-цензурированной записи (`event_status = 0`) — время
последнего наблюдения (follow-up). Статус события задаётся **только** явными
`event_codes` и `censor_codes`; длительность наблюдения никогда не трактуется
как событие, даже если время большое, а код пустой.

```yaml
survival:
  time_column: time_days
  time_unit: days
  event_column: event_status
  event_codes: [1]               # явные коды события
  censor_codes: [0]              # явные коды цензурирования (не пересекаются)
  subject_column: Subject
  group_column: Group
  covariates: [Age]
  min_samples: 10
  min_events: 5
```

Правое цензурирование означает, что событие не произошло до момента
последнего наблюдения (запись учитывается в риске до этого момента и далее не
наблюдается). Кодирование:

- коды сравниваются как явные значения; числовые формы канонизируются
  (`1`, `"1"`, `"1.0"` → `"1"`), текст — с точностью до пробелов (регистр
  важен); `event_codes` и `censor_codes` должны быть непустыми и не
  пересекаться;
- пустой или неизвестный код события, `time <= 0`, нечисловое/неконечное
  время, дубликат sample/subject, несовпадающая построчная единица
  (`time_unit_column`) или пропущенный ковариат/группа исключают запись и
  попадают в `survival_issues.tsv`/предупреждения;
- если задан `event_time_column`, то `time_column` — follow-up: у события
  `event_time` должен быть > 0 и ≤ follow-up (эффективное время — event time),
  у цензурированной записи `event_time` обязан быть пустым; конфликты
  («событие после follow-up», event time у цензурированной записи) исключаются,
  а не разрешаются молча;
- если после исключений меньше `min_samples`/`min_events` валидных записей,
  шаг/конфигурация завершаются явной ошибкой.

### Общая проверка до вычислений

Рекомендуемая последовательность: `init -> validate -> doctor -> plan --summary
-> run --dry-run -> run`. Используйте `bin/check_config.py`/`rtrans validate`
(те же валидаторы метаданных, что и Snakefile; сообщения содержат
расположение, значение, ожидание и подсказку), затем read-only `rtrans doctor`
(окружение, counts/выравнивание образцов, предикторы, файлы аннотаций/opt-in,
записываемость `results_dir`; ошибки — код `1`, только предупреждения — `0`
или `1` при `--strict`), затем plan и dry-run DAG:

```bash
# 1. Проверить шаблон или его копию со своими данными
python bin/check_config.py examples/metadata/paired/config.yaml
python bin/check_config.py examples/metadata/time_course_irregular/config.yaml
python bin/check_config.py examples/metadata/survival_right_censored/config.yaml

# 2. Полный отчёт в JSON (checks + warnings, включая исключаемые записи)
python bin/check_config.py my_study/config.yaml --json

# 3. Read-only preflight окружения/входов (не скачивает и не меняет файлы)
python bin/rtrans.py doctor --config my_study/config.yaml --json
python bin/rtrans.py doctor --config my_study/config.yaml --strict

# 4. Только после успешной проверки — план, dry-run DAG и запуск
python bin/rtrans.py plan --config my_study/config.yaml --summary
python bin/rtrans.py plan --config my_study/config.yaml --stdout
python bin/rtrans.py run --dry-run --project my_study --cores 1
python bin/rtrans.py run --project my_study --cores 4
```

Для своего исследования скопируйте каталог шаблона, замените `samples.tsv`,
`counts.tsv`, пути и модели в `config.yaml` и запустите
`python bin/check_config.py <ваш-config.yaml>` до
`rtrans run --dry-run`/расчёта.
Ошибки (отсутствующая колонка, неизвестный/пересекающийся код, пустой subject
ID, несовместимая единица, отсутствующая reference-группа, `steps.<module>:
true` без блока модуля) блокируют запуск; предупреждения о проблемных записях
показываются в отчёте, а сами записи явно исключаются с таблицей issues.
Опциональные шаги без своего блока пропускаются с `not_configured` и не
включаются в `all`.

### Частые ошибки в метаданных

- **Имена и формат колонок.** `samples.tsv` — TSV с заголовком и обязательной
  первой колонкой `Sample names`; имена в `config.yaml`
  (`time_column`, `event_column`, `subject_column`, `covariates`, ...) должны
  совпадать с заголовком буквально (регистр и пробелы), а ID образцов — с
  колонками counts. Не используйте запятую в именах образцов при стандартном
  `merge_samples_separator: ","`.
- **NA/пустые значения — не ноль и не «цензурировано».** Пропуск в event- или
  time-колонке исключает запись (а не кодирует цензурирование/0); пропуск
  ковариата исключает запись только из моделей с ковариатом, но пишется в
  issues. Никакой импутации нет.
- **Не кодируйте статус события длительностью или именем колонки.** Например,
  `days to recurrence` с пропусками у цензурированных не задаёт статус: нужна
  отдельная колонка события и явные `event_codes`/`censor_codes`. Проверьте,
  что в данных нет смеси кодов (например, `1/0` и `yes/no`) без явного
  перечисления всех вариантов в соответствующем списке.
- **Единицы времени не конвертируются.** `days` в шаблоне и `months` в
  реальных данных — ошибка, если `time_unit` не изменён; при
  `time_unit_column` каждая запись должна совпадать с `time_unit` (с
  допустимыми алиасами `day/days/d`, `week/wks`, ...).
- **Категориальные ковариаты требуют baseline.** Числовые колонки трактуются
  как непрерывные (на 1 единицу); текстовые/кодовые (например, `Batch`, `Group`)
  нужно перечислить в `covariates` и задать `reference_levels.<column>`, иначе
  валидатор сообщит о нечисловом ковариате/отсутствующем baseline.
- **Дизайн-колонки — не предикторы обычных моделей.** Колонки времени,
  субъекта, группы/условия и события/цензурирования следует анализировать
  соответствующим модулем; использование их как обычных предикторов `models`
  даёт явное предупреждение (`survival_column_used_as_model_predictor` /
  `time_course_column_used_as_model_predictor`).
- **Повторы и пары.** Отсутствующий/`NA` subject ID — ошибка; дубликат
  subject × condition (paired) или subject × timepoint (time-course) не
  «усредняется» молча, а флагируется/исключается с явной диагностикой.
- **Предупреждения тоже важны.** Успешный `check_config.py` с warnings означает,
  что часть записей будет исключена; просмотрите `warnings`/`*_issues.tsv` до
  интерпретации результатов. Пороговые ошибки (`min_samples`, `min_events`,
  `min_timepoints`) возникают уже после исключения невалидных записей.

## Единый обзор результатов и генные семейства (`overview`, `gene_families`)

**Статус:** реализовано (issues #60, #61, #62). Точка входа —
самодостаточный offline-файл `results/index.html` (без CDN/сети); подробные
отчёты (`dashboard`, `gene_lookup`, Quarto, QC, cross-model и др.) остаются и
связаны из обзора.

- **`gene_families`** (`steps.gene_families` по умолчанию `true`, цель
  `gene_families_all`) получает внешние генные семейства и пишет
  нормализованные `results/gene_families/{gene_families.tsv,family_index.tsv,
  gene_families.manifest.json}`:
  - `human` — `hgnc_gene_groups` (HGNC complete set `gene_group`/`gene_group_id`,
    pipe-separated multi-membership; `ensembl_paralogues` можно добавить явно в
    `gene_families.sources`, но полногеномный BioMart-запрос для человека
    может быть медленным, поэтому в `auto` он не входит);
  - остальные организмы Ensembl (mouse/rat/fly/chimp/zebrafish/worm,
    arabidopsis/medicago, fungi/yeast) — Ensembl BioMart within-species
    paralogues (связные компоненты), для растений также MapMan bins при
    наличии;
  - `amaranthus` — `eggNOG_OGs`/`PFAMs` из уже скачанного архива
    AmaranthusGDB + MapMan bins;
  - `linum`/`custom` — явный `gene_families.custom_table` (TSV/GMT) или
    `gene_families.import_orthogroups` (OrthoFinder wide / long / eggNOG-mapper
    TSV); без источника шаг честно пишет статус `unavailable`.
  Сырые загрузки кэшируются в `resources/annotation_cache/<code>/families/` с
  URL/релизом/датой/SHA-256; отчёты читают только объявленные таблицы и не
  ходят в сеть. `gene_families.ensembl_release` позволяет явно проверить релиз
  Ensembl; несовпадение — явная ошибка источника. Несмаппленные/неоднозначные
  ID считаются в манифесте и не подменяются.
- **`overview`** (`steps.overview` по умолчанию `true`, цель `overview_all`)
  строит `results/index.html` и `results/overview/{overview.manifest.json,
  overview_data.json,findings.tsv,findings.json,family_summary.tsv}` только из
  активных manifest-declared выходов. Разделы: обзор, находки (биология + QC),
  семейства генов (переключатель источника, карточки семейств и переходы к
  карточкам генов), сводка моделей, ссылки на отчёты, качество данных и
  `<noscript>`-fallback.
- **Находки:** биологические только для inferential-моделей
  (`shared_hit`/`robust_hit`, `top_effect`, `method_disagreement`,
  `family_candidate` — без новых стат-тестов), плюс QC/design/comparability/
  annotation/skip/truncation. Descriptive two-sample модели никогда не дают
  significance-находок. Пороги и лимиты — в блоке `overview:`; все усечения
  записываются в `overview.manifest.json`.
- **Карточка гена:** `gene_lookup` читает объявленные таблицы `gene_families`
  и показывает секцию «Gene families» со ссылками на якоря семейств в
  `../index.html`; при отсутствии/недоступности шага — явный статус.
- Подробности, таблица источников и ограничения:
  [overview_and_gene_families.md](../overview_and_gene_families.md). Команда
  проверки: `python bin/check_results.py --results results --config
  config/config.yaml` проверяет и `gene_families`, и `overview` (включая
  `results/index.html`).

## Разработка, тесты и структура репозитория

Команды локальных проверок, CI-джобы, статический анализ/типизация/покрытие,
архитектурное ядро и подробная структура репозитория вынесены из
руководства пользователя в developer-документацию:

- [developer_architecture.md](../developer_architecture.md) — английский обзор
  архитектуры, контрактов, тестирования и журнала миграции;
- [docs/architecture.md](../architecture.md) — подробный русскоязычный журнал
  миграции, аудита и реализации issues #5–#43;
- [configuration_reference.md](../configuration_reference.md) — справочник по
  всем ключам `config.yaml`, генерируемый из
  `workflow/schemas/config.schema.yaml` (`python bin/gen_config_reference.py`);
- [methods_and_limitations.md](../methods_and_limitations.md) — научные методы,
  допущения, ограничения и статусы шагов;
- проверка документации: `python bin/check_docs.py` и
  `python -m unittest discover -s tests -p "test_docs_structure.py" -v`.

## Opt-in коррекция нежелательной вариации (`unwanted_variation`)

`steps.unwanted_variation` (по умолчанию `false`) требует явного блока
`unwanted_variation:` с TSV-файлом факторов (`factors_file`: колонка
идентификаторов образцов, числовые факторы, опциональная колонка `weight` с
положительными весами). Валидация отклоняет отсутствующие/дублирующиеся
образцы, нечисловые факторы, некорректные/отрицательные веса, несовпадение
выборки факторов с samples table и конфликтующие опции. При включённом шаге
файл факторов объявляется входом правила; без блока план помечает шаг
`not_configured`, и ничего не запускается.

Коррекция детерминированная: взвешенная последовательная поправка
log2(CPM + pseudo_count) (или линейного CPM) с явной политикой pseudo-count
(`individual`/`average`/число), метрикой ассоциации и весами генов/образцов,
числом раундов/затуханием веса, максимальным коэффициентом коррекции и
guard-правилом revert-if-worse. Все результаты изолированы в
`results/unwanted_variation/`: исправленные log-CPM/CPM, ассоциации факторов,
статистика/предупреждения/revert по генам, PCA/MDS до и после, автономный HTML
и манифест с SHA-256 файла факторов, параметрами и статусами. Канонические
счётчики, нормализованная экспрессия и DE по умолчанию не изменяются;
опциональный corrected DE существует только в этой папке и помечен
`variant: uvf` (exploratory/adjusted). Допущения, риски confounding и
избыточной коррекции и связь с `batch_sensitivity` описаны в
[unwanted_variation.md](../unwanted_variation.md).

## Opt-in режим больших наборов данных (`large_dataset`)

Явный блок `large_dataset:` ограничивает только отображаемые/отчётные
артефакты для больших исследований, не меняя статистический вывод.
`mode: auto` детерминированно активируется при достижении порогов по числу
образцов (`n_samples`), генов (`n_genes`) или размеру входных count-файлов
(`>=`, порог `0` отключает измерение); `mode: always` включает ограничения
принудительно; `mode: never` (или отсутствие блока) оставляет отчёты без
изменений. Разрешённое состояние (`mode`, `active`, `reason_code`, `reason`,
`seed`, `thresholds`, `caps`, `metrics`) записывается в `analysis_plan.json`,
манифесты шагов, `run_manifest.json` и статусы отчётов; ничего не скрывается.

При активном режиме ограничиваются только display-артефакты: per-sample листы
экспрессии Excel заменяются описательными средними/медианами по группам
(`de_excel.group_column`) либо детерминированной seeded-подвыборкой образцов и
генов; таблицы/точки volcano/heatmap/geneset-превью dashboard и findings/семьи
overview ограничиваются по явным cap. Каждая подвыборка/усечение/пропуск
фиксируется с seed, исходным и показанным размером, числом и списком
пропущенных элементов (список ограничен, общее число точное) и кодом причины в
манифестах и видимых сводках (Excel `Summary`, dashboard/overview,
`run_manifest.json`). Канонические counts/CPM, DE-вывод, статистика обогащения
и статистические таблицы DE гарантированно не изменяются. Точные правила
активации, таблица политики по артефактам, компромиссы и поля манифестов — в
[large_dataset.md](../large_dataset.md).

## Режим miRNA / small-RNA (`input_type`, `mirna_mode`)

Явный режим малых РНК (issue #91) задаётся `input_type: mrna|mirna` или
George-совместимым `mirna_mode: auto|true|false`; конфликтующие значения
отклоняются валидацией. При отсутствии обоих ключей выполняется детерминированное
автоопределение по ID признаков в счётчиках (`mirna_detection.threshold`,
`ambiguous_min_fraction`, `minimum_features`, настраиваемые regex-паттерны
`mature`/`precursor`/`primary`); автоопределение никогда не включает miRNA-режим
из-за отсутствия biomaRt/OrgDB/аннотации. Для `species: other` неоднозначная доля
miRNA-подобных ID требует явного выбора режима; однозначное большинство
сопровождается предупреждением.

В miRNA-режиме mRNA-ориентированные шаги и ресурсы (legacy prepare/de/enrichment,
GO/KEGG/Reactome/WikiPathways/MSigDB генные наборы, orthology/gene families,
gene_panels, annotation_coverage, enrichplot) явно пропускаются со статусами
`not_applicable_for_input_mode` / `annotation_unavailable_in_mirna_mode`; modern DE
(`deseq2`/`limma`/`edger_ql`, plots) работает с исходными miRNA ID. Поддерживаются
miRBase-style/пользовательские таблицы `mirna_annotation` (mature/pre-miRNA/
pri-miRNA ID сохраняются раздельно; типы не склеиваются) с опциональными
SHA-256/release пинами и отдельными `target_genes` (направление `gene -> miRNA`)
и `direct_annotation`. Целевая аннотация (`gene -> miRNA`) не выдаётся за прямую
GO-аннотацию miRNA; предсказание/обогащение целей вне области проекта. Режим,
источник (`explicit`/`auto`), причина/пороги детекции и пропущенные ресурсы
записываются в `analysis_plan.json`, `run_manifest.json`, параметры отчётов,
Excel и overview/dashboard; метки используют `gene -> miRNA` (локаль ru:
`ген -> miRNA`). Подробности и ограничения:
[mirna_mode.md](../mirna_mode.md).

## Лицензия

Оригинальный RTrans не содержал файла лицензии; форк сохраняет это состояние до
согласования с автором.
