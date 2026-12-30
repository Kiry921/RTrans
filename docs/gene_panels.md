# Тематические панели генов (`gene_panels`, opt-in)

`gene_panels` — отдельный опциональный шаг RTrans и CLI
`bin/rtrans-gene-panel`, который собирает уже готовые результаты
(`modern_de`, `enrichplot_viz`, `gene_families`, аннотацию и GO/InterPro) в
фильтруемые Excel-книги и TSV-таблицы по выбранной теме. По умолчанию шаг
выключен; включается явно:

```yaml
steps:
  gene_panels: true          # или gene_panels.enabled: true
gene_panels:
  padj_threshold: 0.05
  lfc_threshold: 1.0
  builtin_panels: [cell_wall, lignin, phenylpropanoid]
  include_self_clusters: false
  include_full_matrix: true
  max_excel_rows: 800000
```

Требуется включённый `modern_de`; для ORA/семейств шаг использует
`enrichplot_viz`/`gene_families`, если они включены. Если их нет, соответствующие
колонки/листы заполняются явными `NA`/предупреждениями, без скрытого
заполнения нулями.

## Встроенные панели

Версия пресетов: `builtin_panels_version = 1`. Определения — фильтры
кандидатов по ключевым словам аннотации (InterPro-описания), GO-терминам и
InterPro-терминам:

- `cell_wall` — биогенез/ремоделирование клеточной стенки: целлюлозные и
  каллозные синтазы, экспансины, ксилоглюкан/ксилан/пектин/арабиногалактан/
  экстенсин/fasciclin, пектинэстеразы и их ингибиторы, полигалактуроназы,
  пектатлиазы, GT61/GAUT/Exostosin и др.;
- `lignin` — монолигнольный путь и лигнификация: PAL, C4H, 4CL, HCT/C3H,
  CCoAOMT/COMT, CCR, CAD, F5H, лакказы, plant/secretory peroxidase,
  dirigent/DESIGUAL, PCBER и др.;
- `phenylpropanoid` — более широкий фенилпропаноидный/флавоноидный путь:
  гены лигнина + chalcone synthase/isomerase, flavonoid reductase,
  дигидрофлавонолредуктаза и родственные ферменты.

Пересечения сохраняются: `Genes` содержит булевы колонки `in_cell_wall`,
`in_lignin`, `in_phenylpropanoid` (и `panel_categories`); `lignin` входит в
`phenylpropanoid`, а `cell_wall` — отдельная тематическая категория.

Пользовательские панели задаются в `gene_panels.panels` (id по маске
`^[a-z0-9_]+$`):

```yaml
gene_panels:
  panels:
    my_genes:
      label: "Мои гены"
      annotation_regex: "laccase|expansin"   # строка или список regex
      go_terms: [GO:0042545, GO:0009664]
      interpro_terms: [IPR017761]
      explicit_genes: [g123, g456]
```

Ключи панели можно переопределять для встроенного id; `annotation_regex`
применяется к `description`, `go_terms`/`interpro_terms` — к
TERM2GENE-таблицам, `explicit_genes` добавляет гены вручную.

## Excel-книга

Для каждой панели создаётся `results/gene_panels/<panel>.xlsx`:

- `README` — пороги, консенсус методов, направления, инструкция по фильтрам,
  ограничения интерпретации и предупреждения сборки;
- `Genes` — гены панели, аннотация, доказательства (`annotation`/`GO`/
  `InterPro`/`explicit`), термины, семейства, категории и сводка по моделям;
- `DE_significant` — строки `ген × модель`, значимые хотя бы одним методом
  (`padj < padj_threshold` и `|log2FC| >= lfc_threshold`);
- `DE_full` — все гены панели × все модели (если `genes × models` не
  превышает `max_excel_rows` и лимит Excel; иначе лист пропускается с
  предупреждением, полная матрица остаётся в `<panel>_de_full.tsv.gz`);
- `Model_summary` — число значимых генов по моделям (`any`/`majority2`/`all3`,
  up/down), общие счётчики консенсуса (`n_robust_consensus`,
  `n_direction_conflict`, `n_method_disagreement`), счётчики категорий и топ
  релевантных терминов FGSEA/ORA;
- `Enrichment` — FGSEA/ORA по терминам, релевантным панели (по ID терминов и
  regex названий), с `leading_edge`, пересечением с генами панели, `padj`/`NES`
  или `p_adjust`/`FoldEnrichment`/`Count`;
- `Cross_model_top` — гены, отсортированные по числу моделей значимости;
- `Gene_families` — членство в семействах и другие члены семейства в организме
  (для `shared_orthofinder_db_diamond` — гомология, для `diamond_self_clusters`
  — внутривидовые паралоги; последние включаются только при
  `include_self_clusters: true`);
- `Sources` — параметры панели, версии, даты, счётчики строк и SHA-256
  манифестов/входных таблиц.

Все листы имеют закреплённую шапку и автофильтр; для `consensus`/`direction`
применена подсветка. Рядом пишутся TSV:
`<panel>_genes.tsv`, `<panel>_de_significant.tsv`, `<panel>_de_full.tsv.gz`,
`<panel>_model_summary.tsv`, `<panel>_enrichment.tsv`,
`<panel>_cross_model_top.tsv`, `<panel>_families.tsv`,
`<panel>_sources.tsv`, а также общий `gene_panels.manifest.json` и `README.txt`.

## Методы, консенсус и направления

- Инференциальные методы из канонического реестра (`consumer_method_keys.gene_panels`):
  `DESeq2 + apeglm` (MLE fallback при явном `de_deseq2_mle.tsv`), `limma-voom`,
  `limma-trend`, `edgeR QL F-test` (`edger_ql`, unshrunken log2FC; колонки
  `log2FC_edger_ql`/`padj_edger_ql`/`sig_edger_ql`). Используются только
  объявленные/доступные методы; они используют одни и те же образцы и
  **не являются независимой валидацией**.
- Устаревшая метка `consensus`: `all3` = 3 значимых метода, `majority2` = ровно
  2, `any` = ровно 1, `none` = 0 (для >3 методов — `all_available`/`majority`).
  Для фильтра «>= 2 методов» используйте булевы `is_majority2` и `is_all3`.
- Общий статус консенсуса (`consensus_status`, `consensus_direction`,
  `consensus_min_methods`, `n_methods_agreeing`, `is_robust_consensus`,
  `is_all_available`) использует `de_comparison.consensus.enabled` и
  `min_methods` (по умолчанию `true`/2): `robust_consensus`,
  `direction_conflict`, `method_disagreement`, `not_significant`,
  `insufficient_methods` (плюс `disabled`, `not_applicable` для descriptive
  two-sample и `not_available` для недоступных моделей). Пороги значимости для колонок
  панели — `gene_panels.padj_threshold`/`lfc_threshold`; если
  `de_comparison.consensus` явно задаёт другие пороги, это фиксируется
  info-предупреждением `consensus_thresholds_ignored` и не смешивается молча.
  Отсутствующие методы исключаются из N и никогда не считаются согласием.
- Направление всегда относительно числителя контраста (`numerator` vs
  `denominator`): `log2FC > 0` = выше в numerator; `direction` — up/down/mixed
  по значимым методам, `direction_primary` — знак DESeq2+apeglm (или первого
  доступного метода).
- Отсутствующие значения записываются как явные `NA`, без заполнения нулями.

## CLI

```bash
# список встроенных панелей
python bin/rtrans-gene-panel --list-builtin

# все встроенные панели по результатам и конфигу
python bin/rtrans-gene-panel --config config/config.yaml --results results \
  --out results/gene_panels --all-builtin

# только панель клеточной стенки
python bin/rtrans-gene-panel --config config/config.yaml --results results \
  --out results/gene_panels --panel cell_wall

# разовая пользовательская панель без правки config.yaml
python bin/rtrans-gene-panel --results results --config config/config.yaml \
  --out /tmp/my_panel --panel my_panel \
  --annotation-regex "laccase|expansin" --go-terms GO:0042545 --genes g123
```

CLI читает только manifest-declared файлы (`modern_de.manifest.json`,
`enrichplot.manifest.json`, `gene_families.manifest.json`) и аннотацию
(`--annotation`, либо путь из конфига/кэша). Выходная директория управляется
целиком: при запуске она очищается от старых файлов, чтобы манифест и
`bin/check_results.py` оставались согласованными.

## Snakemake

```bash
# один раз собрать панели, не перезапуская весь пайплайн
snakemake gene_panels_all --cores 1
```

Цель `gene_panels_all` включена в общий `all` только когда шаг разрешён явно;
результаты покрываются `run_manifest.json` и проверяются
`python bin/check_results.py --results results --config config/config.yaml`.

## Интеграция с gene_lookup

Если шаг `gene_panels` включён и создан `results/gene_panels/gene_panels.manifest.json`,
`gene_lookup` читает только объявленные и валидированные по размеру таблицы
`<panel>_genes.tsv` (без сканирования каталога), добавляет членство в панелях в
JSON/карточку гена и пишет аддитивную таблицу
`results/gene_lookup/gene_panel_membership.tsv`. Отсутствующий/невалидный
манифест даёт явный статус `not available`/`partial`/`error`, неизвестные
`gene_id` не создают новых записей. При включённом шаге манифест панелей
является входом/зависимостью `gene_lookup`.

## Выбранные гены из gene_lookup и глубокие ссылки (issue #79)

В `gene_lookup.html` отметьте гены в результатах поиска/пакетного списка и
экспортируйте `gene_lookup_selection.tsv` (первая колонка `gene_id`) или
`gene_lookup_selection_ids.txt` (по одному ID в строке). Готовую команду можно
скопировать из блока выбора; CLI `bin/rtrans-gene-panel` принимает
`--genes-file PATH` и создаёт пользовательскую панель/workbook:

```bash
python bin/rtrans-gene-panel --results results --config config/config.yaml \
  --out results/gene_panels_custom --panel custom \
  --genes-file gene_lookup_selection.tsv
```

`load_genes_file(path)` читает selection TSV (колонка `gene_id`/`gene`/`id`
или первая колонка TSV) либо текст с одним ID на строку; пустые строки и
комментарии `#` пропускаются, дубликаты отбрасываются с подсчётом, пустой или
отсутствующий файл даёт ошибку с кодом выхода 2. Исходный файл, его SHA-256,
размер, число строк/дубликатов и разобранные ID записываются в
`inputs.selection_file`/`inputs.selection`, верхнеуровневый `selection`,
лист `Sources` (`gene_selection_file`) и `README.txt`; отсутствующие в
аннотации ID отмечаются предупреждением `selection_genes_missing_from_annotation`
и остаются явными генами с `NA`-аннотацией. `--genes` и `--genes-file` можно
объединять. Точная семантика поиска и selection TSV описана в
[gene_search.md](gene_search.md).

Для каждой панели манифест (`panels.<id>.gene_lookup_url`, а также
`links.panel_gene_lookup_urls`) и `README.txt` содержат относительную
глубокую ссылку
`../gene_lookup/gene_lookup.html?query=panel:<panel_id>` (относительно
выходного каталога `results/gene_panels/`); ссылка открывает
`gene_lookup.html` с предустановленным фильтром `panel:<id>` (локально, без
сети). Шаги `overview`/`gene_lookup` также ссылаются на семейства и гены с
`gene`+`model`.

## Ограничения

Панель — тематический фильтр кандидатов, а не доказательство функции.
Ортогруппа (`OG...`) — контекст гомологии, не название функции; проверяйте
аннотацию, экспрессию и литературу. FGSEA/ORA в книге ограничены терминами,
релевантными панели (по ID и regex названий); полные таблицы обогащения
остаются в `results/models/<slug>/modern/` и `results/models/<slug>/enrichplot/`.
