# Единый CLI RTrans (`bin/rtrans.py` / `bin/rtrans`)

Issue #51: единая точка входа для валидации конфигурации, предполётной
проверки (`doctor`, issue #96), планирования, запуска workflow, сводки
статуса, проверки результатов, просмотра кэша counts и сравнения запусков.
Issue #98 делает `rtrans run` основным пользовательским entrypoint:
рекомендуемый golden path — `init -> validate -> doctor -> plan --summary ->
run --dry-run -> run`. Каждая подкоманда — обёртка над существующими
скриптами; прямые вызовы `bin/check_config.py`, `bin/check_results.py`,
`bin/check_run.py`, `bin/rtrans-params-to-yaml.py`,
`workflow/scripts/analysis_plan.py`, `workflow/scripts/compare_runs.py` и
Snakefile сохраняются без изменений контрактов. Snakemake остаётся базовым
движком и advanced/custom интерфейсом для отдельных целей/сырых опций.

## Запуск

```bash
# POSIX-лаунчер (shebang; можно положить bin/ на PATH)
bin/rtrans --help
bin/rtrans validate config/config.yaml

# Windows / явный вызов
python bin/rtrans.py --help
python bin/rtrans.py validate config/config.yaml
python bin/rtrans validate config/config.yaml   # bin/rtrans — тоже Python-файл
```

Общие соглашения:

- `--help` есть у верхнего уровня и у каждой подкоманды/действия;
- коды возврата:
  - `0` — успех;
  - `1` — ошибка CLI/валидации/IO или неуспешная проверка;
  - `2` — `compare`: запуски несовместимы (`--allow-incompatible` возвращает `0`);
  - `127` — не найден внешний исполняемый файл `snakemake` (для `run`);
- `--json` (где поддерживается) печатает один JSON-документ в stdout;
  диагностические сообщения при этом не смешиваются с JSON.

### Переопределения конфигурации и профиля

Для подкоманд, работающих с конфигурацией (`validate`, `doctor`, `plan`,
`status`, `report`; для `run` — см. ниже):

- `--config FILE` — базовый `config.yaml` (для `validate` также принимается
  позиционный `CONFIG`; для `plan` по умолчанию `<root>/config/config.yaml`);
- `--configfile FILE` — override YAML, рекурсивно накладываемый на базовый
  конфиг (можно повторять; порядок важен, последний побеждает);
- `--organism PROFILE` — переопределение organism-профиля (`human`,
  `arabidopsis`, `custom`, ...): обёртка создаёт временный override
  `organism: PROFILE` и передаёт его последним `--configfile`, поэтому
  действует та же явная классификация override в validation report, что и у
  Snakemake (`check_config.py`/`analysis_plan.py`).

В `run` дополнительно доступен `--profile PROFILE` — это профиль Snakemake
(каталог/имя), передаваемый как `--profile` без изменений; `--organism` и
здесь превращается во временный `--configfile`, удаляемый после завершения
запуска.

## Подкоманды

### `validate`

Обёртка `bin/check_config.py`: схема, модели/образцы, согласованность
Excel/YAML/TSV, метаданные, разрешение organism-профиля.

```bash
rtrans validate config/config.yaml
rtrans validate --config config/config.yaml --json
rtrans validate config/config.yaml --configfile override.yaml
rtrans validate examples/metadata/paired/config.yaml --organism human --json
rtrans validate examples/minimal_project/config.yaml --json
```

Опции: `[CONFIG]`, `--config FILE`, `--configfile FILE ...`,
`--organism PROFILE`, `--root DIR` (корень проекта; по умолчанию выводится
из пути конфига), `--json` (пробрасывается в `check_config.py --json`,
stdout — один JSON validation report с `valid`/`ok`/`errors`/`diagnostics`).
Код возврата `check_config.py` сохраняется. Ошибки содержат файл/лист,
строку/колонку/ячейку (где применимо), проблемное значение, ожидаемый
тип/допустимые значения и конкретную подсказку (`hint`); невалидный YAML
сообщает `line`/`column` и фрагмент строки. Validation report (`--json` и текстовый вывод) включает блок
`minimal_contract` (обязательные ключи и необязательные секции, issue #93);
ошибки отсутствующих/неизвестных ключей схемы также печатаются в JSON
(`valid: false`, `error`, `minimal_contract`) и перечисляют минимальный
контракт. Пример минимального проекта:
[examples/minimal_project/config.yaml](../examples/minimal_project/config.yaml).


### `doctor`

Read-only предполётная проверка (issue #96), ничего не скачивает, не изменяет
файлы и не запускает Snakemake:

```bash
rtrans doctor --config config/config.yaml --json
rtrans doctor config/config.yaml --strict
rtrans doctor --config config/config.yaml --configfile override.yaml --organism human
```

Опции: `[CONFIG]`, `--config FILE`, `--configfile FILE ...` (повторяемый),
`--organism PROFILE`, `--root DIR`, `--strict` (предупреждения становятся
ошибкой, код `1` при warnings-only), `--json`. Проверки разделены на
`environment` и project/input: Python/R/Snakemake в PATH и обязательные пакеты
(Python и R-пакеты через read-only `Rscript -e`), валидность
конфига/схемы/семантики, counts-входы и выравнивание колонок/файлов образцов,
samples/метаданные, предикторы моделей (отсутствующие/константные/NA),
дубликаты sample/model ID, файлы аннотаций и настроенных opt-in входов,
записываемость `results_dir` (отсутствующий каталог с записываемым родителем —
warning). Коды возврата: `0` — здоровый проект или только предупреждения (без
`--strict`), `1` — блокирующие ошибки (или предупреждения при `--strict`).

JSON (один документ в stdout): `ok`, `command` (`"doctor"`), `strict`,
`read_only` (`true`), `root`, `config`, `config_source`, `config_files`,
`overrides` (`configfiles`, `organism`), `environment`, `checks`
(`name`, `category`, `status`: `passed|warning|failed|skipped`, `detail`,
опционально `hint`/`file`/`value`/`expected`), `errors`, `warnings`,
`diagnostics`, `error_count`, `warning_count`, `strict_failed`, `summary`
(`passed`/`warning`/`failed`/`skipped`/`errors`/`warnings`/`checks`).
Человекочитаемый вывод группирует `Environment:` и `Project / inputs:` и
печатает рекомендуемую последовательность
`validate -> doctor -> plan -> run --dry-run`.

### `plan`

Обёртка `workflow/scripts/analysis_plan.py`: строит/записывает
organism-aware `analysis_plan.json`.

```bash
rtrans plan --config config/config.yaml
rtrans plan --config config/config.yaml --summary
rtrans plan --config config/config.yaml --summary --out review.md
rtrans plan --config config/config.yaml --format yaml --out plan.yaml
rtrans plan --root . --config config/config.yaml --out /tmp/plan.json
rtrans plan --config config/config.yaml --json --out /tmp/plan.json
rtrans plan --config config/config.yaml --stdout
rtrans plan --config config/config.yaml --organism arabidopsis --stdout
```

- по умолчанию (JSON) пишется `<root>/<results_dir>/analysis_plan.json` (как у
  `analysis_plan.py --root ... --config ...`);
- `--out PATH` — явный путь; `--out -` или `--stdout` — вывести JSON плана в
  stdout без записи файла;
- `--json` — записать план (в `--out` или путь по умолчанию) и вывести его
  JSON в stdout (сообщение `Wrote ...` подавляется); при ошибке в stdout
  выводится `{"ok": false, "error": ...}`;
- `--root DIR` — корень проекта для профилей/относительного `results_dir`
  (по умолчанию корень репозитория);
- для вычисления пути по умолчанию при `--json` учитываются `--configfile` и
  `--organism`;
- `--summary` (issue #97) — детерминированный человекочитаемый Markdown-обзор
  разрешённого плана (`analysis_plan.py`) для проверки перед запуском или
  вставки в issue/лог. Pure read-only view: логика планирования не
  дублируется, `analysis_plan.json`/другие файлы **не** пишутся, если явно не
  задан `--out PATH` (тогда туда сохраняется тот же текст, что выводится в
  stdout). Содержит: организм/профиль и источник, input mode (mode/source,
  feature-классы, статус аннотации), входные пути и counts-настройки, число
  образцов/генов, модели (name/formula/coefficient/contrast/reference levels/
  paired/correlation), активные `modern_de` features/методы и gene sets,
  состояние `large_dataset` (режим/порог/триггеры/caps), `model_overrides`
  (changed keys/effective values/sha256/warnings), полную таблицу шагов
  (`enabled`, `disabled`, `opt-in (not configured)`) с флагом/источником и
  явными кодами/деталями причин пропуска, предупреждения, ожидаемые отчёты/
  HTML-точки входа/книги/манифесты/ресурсы/run manifest и рекомендуемые
  следующие команды. `--summary` работает и для minimal/default/opt-in/
  отключённых конфигураций; пропущенные шаги не опускаются;
- `--format summary|json|yaml` — выбор формата: `summary` эквивалентен
  `--summary`, `json` — прежний контракт полного JSON-плана (по умолчанию),
  `yaml` — план в YAML (read-only: stdout, либо файл при `--out PATH`, без
  записи JSON-файла по умолчанию). Недопустимый формат — ошибка CLI (код `1`);
  `--summary`/`--format summary|yaml` нельзя комбинировать с `--json`
  (ошибка), `--stdout` и `--out FILE` по-прежнему взаимоисключающие.

Рекомендуемая последовательность перед запуском:

```bash
rtrans validate --config config/config.yaml
rtrans plan --config config/config.yaml --summary
rtrans run --dry-run --cores 1 --config config/config.yaml
rtrans run --cores N --config config/config.yaml
```

### `run`

Основной пользовательский entrypoint запуска workflow (issue #98). Запуск
идёт через Snakemake с безопасной передачей аргументов: команда собирается
списком и запускается без `shell=True` (пробелы/спецсимволы в путях и
аргументах не интерпретируются оболочкой). Известные опции обёртки
транслируются явно:

```bash
rtrans run --project my_study --dry-run --cores 1
rtrans run --project my_study --cores 4
rtrans run --dry-run --cores 1
rtrans run --cores 4 --configfile override.yaml all
rtrans run --cores 4 --profile my_snakemake_profile all
rtrans run --configfile override.yaml --organism arabidopsis --dry-run --cores 1
rtrans run --snakemake-arg=--keep-going --cores 2 modern_de_all
rtrans run -n --cores 1 -- --keep-going --rerun-incomplete
```

- без явной цели используется безопасная цель по умолчанию `all`
  (`rtrans run --project my_study --cores 4`); позиционные `TARGET`
  (например `modern_de_all`, файлы результатов) остаются явными
  advanced/custom целями Snakemake;
- `--project DIR` — проект `rtrans init` (`DIR/config.yaml`) или копия
  проекта RTrans (`DIR/config/config.yaml`); найденный конфиг передаётся
  первым `--configfile` поверх базового `config/config.yaml` (как и
  `--config FILE`), относительные пути разрешаются от каталога вызова;
  `--project` и `--config` взаимоисключающие;
- перед запуском печатается краткий resolved-контекст: проект/конфиги,
  организм/профиль, input mode, модели, число enabled/disabled/opt-in шагов,
  предупреждения (profile/input mode/large_dataset/model_overrides),
  выбранная цель, cores/profile, dry-run и каталоги результатов/логов/плана/
  run manifest; значения строятся из `build_analysis_plan` (та же логика
  планирования, без дублирования);
- `--dry-run`/`-n` передаёт Snakemake `--dry-run` (проверка DAG) и явно
  сообщает в контексте, что задания не запускаются;
- `--cores N`, `--dry-run`/`-n`, `--profile PROFILE`, `--configfile FILE`
  (повторяемый) передаются Snakemake в порядке configfile → organism →
  profile → cores → dry-run; `--profile` с путём (содержит разделитель)
  проверяется на существующий каталог, простое имя профиля передаётся
  Snakemake как есть;
- `--config FILE` трактуется как дополнительный `--configfile FILE`
  (Snakefile всегда стартует с `config/config.yaml`, а `--configfile`
  накладывается поверх); отсутствующий `--config`/`--configfile`/`--project`
  — понятная ошибка `1` до запуска;
- `--organism PROFILE` проверяется по `workflow/organisms.yaml` (неизвестный
  профиль — ошибка со списком известных) и добавляется последним временным
  `--configfile`, удаляемым после завершения запуска;
- `--snakemake-arg ARG` передаёт один сырой токен (повторяйте для нескольких
  токенов; значение может начинаться с `-`, в т.ч. форма
  `--snakemake-arg=--flag`); произвольные аргументы после `--` передаются
  дословно в конец командной строки;
- интерактивных подтверждений нет (CI-safe); `--yes`/`-y` и `--no-confirm`
  принимаются для явности в скриптах;
- `--snakemake-executable PATH` или переменная окружения `RTRANS_SNAKEMAKE`
  задают исполняемый файл; по умолчанию ищется `snakemake` в `PATH`; если не
  найден — понятная ошибка и код `127`; код возврата Snakemake пробрасывается
  как есть; при ненулевом коде в stderr печатаются путь к логам шагов,
  `.snakemake/log`, `analysis_plan.json`/`run_manifest.json` и подсказки
  `rtrans status --results <dir>` / `rtrans report all --results <dir>`.

### `status`

Read-only сводка по results-каталогу (ничего не изменяет):

```bash
rtrans status --results results --json
rtrans status --config config/config.yaml
rtrans status --config base.yaml --configfile override.yaml --json
```

Читает:

- `<results>/analysis_plan.json` (валидируется `validate_analysis_plan`);
- counts-конфигурацию из плана (или эффективного конфига), наличие
  resolved counts-входов (glob раскрывается) и сводку кэша
  `resources/cache/counts` (или `--cache-dir`/`RTRANS_COUNTS_CACHE_DIR`);
- `<results>/run_manifest.json` (структурная проверка `run_manifest.py`),
  `<results>/runs/active_run.json` и `<results>/runs/index.json`;
- наличие ожидаемых манифестов/отчётов из `expected_outputs` плана
  (простая сводка present/expected, без подмены `check_results.py`).

JSON содержит `ok`, `results_dir`, `results_exists`, `config`, `plan`
(`present`, `schema_version`, `organism`, `models`, `enabled_steps`,
`skip_reasons`, ...), `counts` (`config`, `resolved_inputs`, `inputs`,
`input_files_found`, `cache`), `outputs`, `run` (`canonical_manifest`,
`active_run`, `archived_runs`), `warnings`, `errors`. Отсутствие results или
плана — штатное состояние (`ok: true`, `present: false`, явные `warnings`);
повреждённый JSON плана/манифеста/index — `ok: false`, код `1`, ошибки в
`errors` и stderr.

### `report`

Обёртка канонических проверок:

```bash
rtrans report results --results results --config config/config.yaml
rtrans report results --results results --config base.yaml --configfile override.yaml --allow-empty
rtrans report run --results results --json
rtrans report run --results results --list-runs
rtrans report run --results results --run-id <run_id> --check-extras
rtrans report run --results results --export-rocrate ro-crate
rtrans report all --results results --config config/config.yaml --json
```

- `results` (по умолчанию) — `bin/check_results.py` (манифесты/файлы/HTML,
  ожидаемые выходы при `--config`; публикационные манифесты проверяются в
  этом же режиме при включённом `publication`);
- `run` — `bin/check_run.py` (целостность `run_manifest.json` по размерам и
  SHA-256; `--run-manifest`, `--run-id`, `--check-extras`, `--list-runs`,
  `--export-rocrate`, `--rocrate-skip-artifacts` пробрасываются);
- `all` — обе проверки последовательно; если в results нет ни
  `run_manifest.json`, ни `runs/index.json`/`active_run.json` и не задан
  явный выбор запуска, проверка `run` явно помечается `skipped` с причиной
  (`steps.run_manifest` может быть отключён), а не падает молча;
- `--config`/`--configfile`/`--organism` формируют эффективную конфигурацию
  для `check_results.py` (обёртка передаёт `--configfile` в
  `check_results.py`, который поддерживает этот флаг; при `--configfile` без
  `--config` берётся `config/config.yaml`);
- `--json` печатает конверт:
  `{"ok", "command": "report", "target", "results_dir", "config", "checks":
  {"results": {"status", "returncode", "stdout", "stderr"}, "run":
  {"status", "returncode", "json", "stdout", "stderr"}}, "errors"}`; для
  `run` вложенный JSON `check_run.py --json` разбирается в `checks.run.json`.
  Код возврата `0`, только если все выполненные проверки прошли (`skipped`
  не считается ошибкой).

### `cache`

Read-only инспекция кэша валидированных raw counts
(`resources/cache/counts/<cache_key>/{manifest.json,matrix.rds}`, см.
`workflow/scripts/count_cache.R`, issue #10). Поддерживаются действия:

```bash
rtrans cache list --json
rtrans cache list --root /path/to/project --cache-dir /alt/cache
rtrans cache info <cache_key> --json
```

- `list` показывает записи (`status`: `ok`/`hidden`/`incomplete`/`invalid`/
  `unexpected_file`), метаданные manifest (создание, размеры, samples/genes,
  hash algorithm, counts_config), итоги кэша, `read_only: true`. Список
  **не** хеширует `matrix.rds` (быстрый обзор);
- `info CACHE_KEY` читает одну запись и проверяет соответствие записанной в
  manifest контрольной суммы `matrix.rds` (SHA-256/MD5 по
  `hash_algorithm`), путь/ключ проверяются на безопасность;
- пути: `--cache-dir` → `RTRANS_COUNTS_CACHE_DIR` →
  `<root>/resources/cache/counts` (по умолчанию `root` — корень
  репозитория, задаётся `--root`);
- отсутствующий каталог кэша для `list` — `exists: false`, пустой список,
  код `0`; отсутствующая запись/каталог для `info` и недопустимый ключ
  (`../...`) — код `1`;
- **prune/TTL/LRU** реализованы в lifecycle-инструменте issue #35
  `python bin/rtrans-cache.py list|info|prune` (dry-run по умолчанию,
  `--apply` — атомарное удаление, политики `--ttl-days`/`--max-bytes`/
  `--max-mb`/`--max-entries`, учёт `.in-use-*` блокировок читателей,
  `--json`); см. `docs/cache_management.md`. `rtrans cache list|info` остаётся
  read-only обзором (тот же контракт, что и выше); `run_manifest.json`
  записывает `cache_summary` (footprint и hit/miss savings).

### `compare`

Поведение issue #20 сохранено без изменений (включая старый вызов
`bin/rtrans compare ...`, коды `0/1/2`, `--json`, экспорт отчёта/HTML/TSV и
`--allow-incompatible`). Подробности — в разделе README «Сравнение запусков
(`rtrans compare`, issue #20)» и `docs/architecture.md` §22.

```bash
rtrans compare RUN_A RUN_B --out-dir compare_out
rtrans compare --results-a results_a --results-b results_b run_a run_b --json
```

### `init`

Issue #94: `rtrans init <project-dir>` создаёт минимальный понятный проект
(`config.yaml`, `samples.tsv`, `counts/` с заглушками или ссылкой на ваши
данные, короткий `README.md`) и печатает созданные файлы и точные следующие
команды (`rtrans validate`, `rtrans plan`, `rtrans run --dry-run`, `rtrans run`).
Сгенерированный `config.yaml` проверяется общим валидатором
(`config_validation.validate_workflow_config`) и `analysis_plan.py`, без
отдельной схемы. В `config.yaml` выставляются `preset: minimal` и явные
`steps.*` (включён только `modern_de`), поэтому опциональные/legacy-шаги
выключены и не подмешиваются из базового `config/config.yaml` при запуске
через `--configfile`.

```bash
# интерактивно (на TTY спрашивает organism, counts path/format,
# samples source/template, model name/formula/contrast)
rtrans init my_study

# неинтерактивно для скриптов/тестов (флаги и детерминированные умолчания)
rtrans init my_study --non-interactive --organism arabidopsis \
  --counts-dir data/counts --samples data/samples.tsv \
  --model-name Genotype --model-slug genotype \
  --formula "~ Genotype" --contrast Genotype:mutant:wild_type

# шаблон парного дизайна и/или перезапись существующих файлов
rtrans init my_study --non-interactive --sample-template paired --force
rtrans init my_study --non-interactive --json

# необязательный Excel-шаблон и импорт (issue #95; нужен openpyxl)
rtrans init --excel-template template.xlsx
rtrans init my_study --from-excel template.xlsx --json
```

- Организм: `--organism PROFILE`/`--species SPECIES` (по умолчанию `human`);
  неизвестный профиль/вид — ошибка со списком известных профилей.
- Counts: `--counts-dir DIR` (посуффиксные `<sample><suffix>` файлы,
  `--counts-suffix`, по умолчанию `.txt`) или `--counts-table FILE` (TSV
  `gene_id` + колонки образцов). Без них создаются явно помеченные
  синтетические заглушки в `counts/` (не биологические данные).
- Samples: `--samples FILE` (существующая таблица с колонкой `Sample names`,
  файл не копируется) или `--sample-template`/`--template NAME`
  (`two_group` по умолчанию, `paired` добавляет `paired:` и `paired: true`).
  Несовпадение имён образцов и counts-файлов/колонок — ошибка.
- Модель: `--model-name`, `--model-slug`, `--formula`, `--coefficient` или
  `--contrast FACTOR:NUMERATOR:DENOMINATOR` (также
  `--contrast-factor`/`--contrast-numerator`/`--contrast-denominator`);
  `--coefficient` и `--contrast` вместе запрещены.
- Интерактивность: при TTY без `--non-interactive`/`--yes` задаются вопросы;
  `--non-interactive`/`--yes` отключают вопросы, `--interactive` форсирует
  вопросы даже без TTY (удобно тестировать через piped stdin);
  `--json` печатает один JSON-документ в stdout, а вопросы/ошибки — в stderr.
- Защита перезаписи: существующие непустые файлы не перезаписываются без
  `--force` или явного интерактивного подтверждения (`y`); существующий
  каталог с посторонними файлами обрабатывается нормально (посторонние файлы
  не трогаются). При импорте `--from-excel` подтверждение не запрашивается:
  для перезаписи существующего проекта нужен `--force`.
- Необязательный Excel-шаблон (issue #95): `rtrans init --excel-template XLSX`
  (без `PROJECT_DIR`) пишет чистый современный шаблон в
  `examples/templates/rtrans_project_template.xlsx`-совместимом формате:
  листы `Experiment`, `Samples`, `Models`, опциональный `Options` и лист
  инструкций `README`; стабильные заголовки, выпадающие списки/data validation
  (`openpyxl.DataValidation`), без макросов/внешних ссылок/сетевых требований.
  Существующий непустой файл защищён; `--force` перезаписывает; `--json`
  печатает машинный отчёт.
- Импорт Excel: `rtrans init PROJECT_DIR --from-excel XLSX` компилирует лист
  `Experiment` (organism/species/results_dir/counts_dir/counts_table/
  counts_suffix/формула и contrast по умолчанию/options, опциональные
  paired-поля), `Samples` (колонки/группы, обязательна `Sample names`),
  `Models` (name, slug, formula, coefficient, contrast, reference_levels,
  paired, correlation, безопасные `model_overrides`) и опциональный `Options`
  (допустимые метки для колонок Samples) в канонические `config.yaml`,
  `samples.tsv`, заглушки/ссылки counts и `README.md`; затем выполняются общий
  `config_validation.validate_workflow_config` и
  `analysis_plan.build_analysis_plan` (второй схемы нет). Excel — только
  необязательный front-end: канонические YAML/TSV остаются источником истины,
  после правок книги нужен повторный импорт, а validate/plan/run книгу не
  читают. `--from-excel` нельзя комбинировать с флагами проекта
  (`--organism`, `--counts-*`, `--samples`, `--model-*`, `--formula`,
  `--contrast` и т.п.) или `--interactive`: источник истины — книга.
- Диагностика импорта имеет точность ячейки/строки/колонки, например
  `Samples!C14: missing sample name`; при ошибках код возврата `1`, а `--json`
  возвращает `diagnostics` (severity/code/sheet/cell/message). Блокирующие
  ошибки: отсутствующие/дублирующиеся листы, merged cells, пустые/дублирующиеся
  заголовки, отсутствующие обязательные колонки, неизвестные поля/колонки/
  предикторы/группы, дубли sample ID и имён/slug моделей, пустые обязательные
  ячейки, некорректные contrast/formula/boolean/options/correlation/
  model_overrides, формулы без кэшированного значения (openpyxl data_only не
  вычисляет формулы; нужно сохранить книгу в Excel/LibreOffice или заменить
  формулу значением), макросы (.xlsm/VBA). Внешние ссылки не вычисляются и не
  загружаются (предупреждение, без сети). Шаблон не содержит макросов/внешних
  ссылок/формул.
- Необязательная зависимость: `openpyxl` импортируется лениво только для
  `--excel-template`/`--from-excel` (в CI/dev он уже используется de_excel);
  при отсутствии `openpyxl` эти команды дают явную ошибку с инструкцией
  установить зависимость вручную, без автоустановки/сети. Обычный `rtrans init`
  без Excel и остальные команды от `openpyxl` не зависят.
- Коды возврата: `0` успех, `1` ошибка валидации/путей/конфликта/CLI.
  Подробности — в `rtrans init --help`, `tests/test_rtrans_init.py` и
  `tests/test_rtrans_excel_import.py`.

## Тесты

`tests/test_rtrans_cli.py` содержит модульные тесты помощников (сборка
команды Snakemake, разбор `--`/`--snakemake-arg`, резолв snakemake, scan
кэша) и subprocess-интеграцию: `--help`/коды возврата, `validate`
(JSON/configfile/organism), `plan` (файл/`--json`/`--stdout`/override),
`run` (fake snakemake через PATH и `--snakemake-executable`, проброс
аргументов/кода возврата, отсутствие snakemake → 127), `status` (JSON/текст,
counts+кэш+run/active, повреждённые файлы), `report`
(results/run/all/JSON/skip/configfile override), `cache`
(list/info/checksum/read-only/ошибки), обратную совместимость `compare`.
`tests/test_plan_summary.py` покрывает `plan --summary`/`--format
summary|json|yaml`: minimal/default/opt-in/disabled конфигурации, явные skip
reasons, `model_overrides`/input mode/`large_dataset`, детерминизм и
read-only поведение (файл плана не меняется), `--out`, `--help` и ошибки
формата/конфликтов, неизменность JSON-контракта.

`tests/test_rtrans_run_cli.py` покрывает issue #98: цель по умолчанию `all`,
порядок argv (configfile → organism → profile → cores → dry-run → raw args →
target → passthrough), явные цели, `--project` для `config.yaml` и
`config/config.yaml`, resolved-контекст и dry-run сообщение, ошибки
config/project/configfile/profile/organism, коды возврата Snakemake и 127,
подсказки по логам/манифестам и `rtrans status`/`rtrans report` при ошибке,
`--yes`/`--no-confirm`/`--help`, отсутствие shell-инъекций.

`tests/test_rtrans_init.py` покрывает генерацию `rtrans init` (validate/plan/
mock dry-run, шаблоны, overwrite/--force, ошибки организма/путей/counts/
samples, интерактивные ответы через `--interactive`/инъекцию потоков и JSON).

`tests/test_doctor.py` покрывает `rtrans doctor` на временных фикстурах
(healthy/blocking/warnings-only/`--strict`, отсутствующие executables/packages
через PATH/mock, JSON-контракт, `--configfile`/`--organism`, `--help`,
read-only снимки файлов) и действенность диагностики `validate`/конвертера
(missing counts dir/file, sample mismatch, missing predictor, duplicate sample,
invalid YAML/imported cell, unsupported value).
