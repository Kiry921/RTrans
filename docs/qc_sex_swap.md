# QC: opt-in проверка пола по маркерам и диагностика sample-swap/дубликатов (`issue #46`)

Дополнительные диагностики шага `qc` (`workflow/scripts/step_qc.R`) — строго
**opt-in**: по умолчанию (`qc.sex_check.enabled: false`,
`qc.sample_identity.enabled: false`) существующие пороги, предупреждения и
наборы выходных файлов QC не меняются. Обе диагностики носят
рекомендательный характер: помеченные образцы **никогда не удаляются,
не переименовываются и не объединяются**; флаги попадают в
`warning_summary.tsv`, `qc_thresholds.tsv`, `qc_report.html` и
`qc.manifest.json`.

## Пример конфигурации

```yaml
qc:
  sex_check:
    enabled: true
    biological_sex_column: Sex      # опционально; колонка samples table
    min_marker_log2_cpm: 1.0        # порог log2(CPM+1) для X/Y маркеров
    min_call_margin: 1.0            # требуемое превосходство над противоположным набором
  sample_identity:
    enabled: true
    high_similarity_threshold: 0.98 # высокая корреляция неожиданных пар
    duplicate_threshold: 0.999      # почти идентичные профили (дубликаты)
```

Оба блока валидируются JSON-схемой
(`workflow/schemas/config.schema.yaml`) и `workflow/scripts/config_validation.py`:
неизвестные ключи, неверные типы, значения вне диапазонов и
`duplicate_threshold < high_similarity_threshold` отклоняются явно.

## Проверка пола по маркерам (`qc.sex_check`)

- Маркеры берутся только из профиля организма в `workflow/organisms.yaml`
  с явным `sex_markers.status: validated`. Валидированы панели только для
  `human` (`XIST`; `RPS4Y1`, `DDX3Y`, `KDM5D`, `UTY`, `ZFY`, `EIF1AY`,
  `USP9Y`, `NLGN4Y`) и `mouse` (`Xist`; `Ddx3y`, `Eif2s3y`, `Kdm5d`, `Uty`,
  `Zfy1`, `Zfy2`). Идентификаторы генов — символы и должны **точно**
  совпадать с ID в матрице счётчиков; нечёткое сопоставление/угадывание
  маркеров не выполняется.
- Для организмов без валидированного профиля (растения, грибы, другие
  животные, `custom` и т. п.) или если ни один маркер не найден в матрице,
  статус явно равен `not_applicable` (`sex_check_not_applicable`, severity
  `info`), без попыток угадать маркеры.
- Оценки: `x_marker_score` и `y_marker_score` — среднее `log2(CPM+1)` по
  найденным маркерам X и Y. Вызов `male` требует
  `y_marker_score >= min_marker_log2_cpm` и превосходство над X не меньше
  `min_call_margin`; `female` — симметрично для X. Иначе вызов `ambiguous`
  (не принудительно `male`/`female`); при отсутствии оценок —
  `not_evaluable`.
- Метаданные биологического пола сравниваются только если явно задана
  колонка `biological_sex_column`; она никогда не угадывается по именам
  образцов. Принимаются только токены `male`/`m` и `female`/`f`
  (без учёта регистра); пустые значения — `missing`/`metadata_unavailable`,
  прочие значения — `ambiguous`/`metadata_ambiguous` (`info`).
- Статусы сравнения на образец (`sex_check.tsv`): `concordant`,
  `mismatched` (warning `sex_mismatch`), `metadata_unavailable`,
  `metadata_not_configured`, `metadata_ambiguous`, `call_ambiguous`,
  `not_evaluable`, `not_applicable`.
- Ограничения интерпретации: состав ткани/клеточных типов, стадия развития,
  гормональный статус, анеуплоидия/мозаицизм половых хромосом и низкая
  экспрессия маркеров могут размывать или инвертировать вызов; панель
  зависит от организма, сборки и точного совпадения ID генов. Флаги
  `sex_mismatch`/`sex_call_ambiguous` — повод проверить идентичность
  образца (swap/контаминацию) и метаданные, а не автоматическая правка.

## Диагностика sample identity / duplicate-expression (`qc.sample_identity`)

- Для всех неупорядоченных пар образцов (self-пары исключены;
  `n_self_pairs_excluded` фиксируется в манифесте) используются Pearson
  корреляции из `sample_correlations.tsv` (отобранные top-variable гены,
  `qc.max_genes`). Пары с неопределённой корреляцией пропускаются.
- Ожидаемые пары определяются только по явным признакам: одинаковый полный
  профиль метаданных или одно и то же значение `paired.subject_column`
  (если paired-дизайн настроен). Остальные пары считаются `unexpected`.
- Флаги:
  - `sample_high_similarity_pair` (warning) — неожиданная пара с
    `r >= high_similarity_threshold`;
  - `sample_duplicate_expression` (warning) — `r >= duplicate_threshold`
    (в т. ч. для ожидаемых пар, с пояснением про возможный дубликат
    библиотеки/реплику);
  - `sample_high_similarity_expected_pair` (info) — ожидаемая пара выше
    `high_similarity_threshold`;
  - `sample_identity_skipped` (info) — менее 2 образцов или матрица
    корреляций недоступна.
- Высокая корреляция не является доказательством swap/дубликата:
  реплики, парные образцы, клональные линии и сходный тканевой/стадийный
  профиль могут коррелировать сильно; образцы с похожей транскрипционной
  программой могут остаться незамеченными. Сами образцы не удаляются,
  не объединяются и не переименовываются.

## Выходные файлы и манифест

При включении соответствующей опции добавляются:

- `results/qc/sex_check.tsv` — по образцу: `sample`,
  `biological_sex_column`, `metadata_raw`, `metadata_sex`, `metadata_status`,
  `n_x_markers_found`, `n_y_markers_found`, `x_marker_score`,
  `y_marker_score`, `marker_call`, `comparison_status`, `concordant`,
  `status`, `note`;
- `results/qc/sample_identity_pairs.tsv` — пары с корреляцией не ниже
  `high_similarity_threshold`: `sample_a`, `sample_b`,
  `pearson_correlation`, `pair_class`, `expected_pair`,
  `duplicate_expression`, `warning_code`, `note`.

Всегда доступны:

- строки `sex_check`, `sex_check_thresholds`, `sex_check_limitations`,
  `sample_identity`, `sample_identity_thresholds`,
  `sample_identity_limitations` в `qc_thresholds.tsv` (значение
  `(not configured)` при выключенной опции);
- блоки `sex_check` и `sample_identity` в `qc.manifest.json` (статус
  `not_configured` по умолчанию; при включении — статус, найденные маркеры,
  пороги, счётчики, `warning_codes` и `limitations`);
- разделы «Sex-marker check (opt-in)» и «Sample identity /
  duplicate-expression diagnostics (opt-in)» с ограничениями и таблицами в
  `qc_report.html`;
- предупреждения диагностик в `warning_summary.tsv` с категориями `sex` и
  `identity`, явными `threshold`, `explanation` и `action` («samples
  preserved for review ...»).

## Тесты

- `tests/test_qc_sex_swap.R` — синтетические фикстуры: выключенные по
  умолчанию опции, конкордантные/дискордантные/недоступные/неоднозначные
  метаданные пола, неподдерживаемый организм и отсутствие маркерных генов
  (`not_applicable`), неожиданные высокоподобные пары, дубликаты,
  ожидаемые пары, исключение self-пар, манифест/TSV/HTML и сохранение всех
  образцов;
- `tests/test_qc_wiring.py` и `tests/test_config_validation.py` — проводка
  параметров, наличие валидированных маркеров только у human/mouse и
  валидация новых ключей конфигурации.
