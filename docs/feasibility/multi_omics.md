# Feasibility note: multi-omics интеграция и выравнивание образцов (issue #26)

Статус: **feasibility-only / scoping (P3)**, это не шаг пайплайна;
полноценный multi-omics интегратор в рамках issue не реализуется.
Англоязычная сводка статусов и ограничений:
[methods_and_limitations.md](../methods_and_limitations.md); индекс:
[README.md](README.md). Артефакты: настоящая записка, контракт
метаданных/провенанса, детерминированный matched/unmatched пример
`tests/fixtures/multi_omics/` и standalone-валидатор
`workflow/scripts/multi_omics_feasibility.py` (тесты —
`tests/test_feasibility_multi_omics.py`). Основной single-assay workflow,
конфиг-схема, DAG и R-код не изменялись.

Итоговая рекомендация (подробнее в разделе 9):

- **NO-GO для встраивания в ядро single-assay workflow** (`all`,
  `modern_de_all`, текущий `samples.tsv` как единственный источник истины).
- **GO (условный) для отдельного опционального прототипа `multi_omics`**
  только после утверждения канонического реестра образцов, контракта
  провенанса и одного ограниченного метода интеграции с валидацией на
  фикстуре и серверных данных (раздел 9).

## 1. Текущие допущения RTrans и где нужна связка с другими assay

Сейчас RTrans — single-assay RNA-seq пайплайн:

- `config/samples.tsv` (и `config/annotations.tsv`) — таблица образцов:
  колонка `Sample names` + колонки предикторов/условий/групп; `samples` в
  `config/config.yaml` указывает на неё, `config_validation.py` проверяет
  соответствие моделей/предикторов и referenced inputs.
- `counts.dir`/`counts.suffix`/`counts.table` + `count_io.R`/`count_cache.R`
  — gene-level raw counts, валидация ID/образцов/целых значений; образцы
  идентифицируются именами колонок, совпадающими с `Sample names`.
- `workflow/organisms.yaml` и `resources/annotation_cache/<code>/` —
  organism profile и gene-level аннотация (включая `annotation.tsv`,
  `organism_profile.json`, `annotation.manifest.json`).
- `modern_de` (DESeq2/apeglm, limma-voom/trend, fgsea/GSVA/ssGSEA),
  `de_comparison`, `cross_model`, `wgcna`, `qc`, `gene_lookup`,
  `run_manifest`/`rtrans compare`, `publication`, `dashboard`, `de_excel`.
- `run_manifest.py` фиксирует run_id, resolved config/plan, git,
  environment/package versions, annotation versions, inputs snapshot,
  artifacts (size/sha256), warnings/fallbacks; `bin/check_results.py`
  проверяет манифесты/размеры/stale.
- В `samples.tsv` нет понятий `subject_id`, `timepoint`, `batch`,
  `aliases`, а также метаданных второго assay (платформа, единицы,
  обработка, батч, файлы). Следовательно, связывать дополнительные assay с
  RNA-seq можно только через новый явный слой метаданных, **не меняя**
  семантику существующих single-assay шагов и их файлов.

## 2. Sample identity: как связывать образцы между assay

### 2.1 Канонический реестр образцов

Предлагается ввести канонический реестр (в фикстуре — `samples.tsv`),
расширяющий текущую таблицу образцов:

| Поле | Обязательное | Смысл |
| --- | --- | --- |
| `sample_id` | да | неизменяемый канонический ID биологического образца/аликвоты, согласованный с текущими `Sample names` RNA-seq (в будущем — маппинг 1:1) |
| `subject_id` | да | субъект/животное/пациент/линия; несколько образцов могут иметь один `subject_id` (повторные измерения/точки) |
| `timepoint` | да | точка/визит/условие забора (например `V1`, `day0`); не путать с condition |
| `condition` | да | экспериментальная группа/состояние |
| `batch` | да | батч/партия образца (для диагностики конфаундинга) |
| `aliases` | нет | зарегистрированные альтернативные ID через `\|`; `NA` = нет. Алиасы должны быть уникальны во всем реестре |

Правила идентичности (реализованы в валидаторе и фикстуре):

1. `sample_id` уникален; пустые/`NA` значения обязательных полей запрещены
   (`MULTIOMICS_MISSING_SAMPLE_METADATA`), дубли — явная ошибка
   (`MULTIOMICS_DUPLICATE_SAMPLE_ID`).
2. Алиас не может совпадать с другим `sample_id` или алиасом другого
   образца (`MULTIOMICS_ALIAS_COLLISION`); разрешение алиаса — точное
   сравнение после trim, **без** неявного casefold/нечёткого сходства.
3. Дополнительный assay имеет собственную таблицу образцов (в фикстуре
   `assay_proteomics.samples.tsv`) с полями `assay_sample_id`,
   `rna_sample_id`, `subject_id`, `timepoint`, `condition`, `batch`.
   Связь задаётся **только явно** через `rna_sample_id`:
   - канонический `sample_id` → прямое совпадение;
   - зарегистрированный alias → разрешение через реестр с записью
     `MULTIOMICS_SAMPLE_ALIAS_RESOLVED` (info);
   - `NA` → образец остаётся в матрице с явным статусом unmatched
     (`MULTIOMICS_UNMATCHED_ASSAY_SAMPLE`, warning), **никогда не
     отбрасывается молча**;
   - неизвестный/пустой ID → ошибка `MULTIOMICS_UNRESOLVED_SAMPLE_ID` или
     `MULTIOMICS_MISSING_SAMPLE_METADATA`; запрещено «угадывать» соответствие
     по совпадению `subject_id`/`timepoint`.
4. Два разных `assay_sample_id` одного assay не могут отображаться на один
   канонический образец (`MULTIOMICS_DUPLICATE_SAMPLE_MAPPING`).
5. Для сопоставленных образцов `subject_id`, `timepoint` и `condition`
   должны совпадать с каноническим реестром; расхождение — ошибка
   `MULTIOMICS_SAMPLE_METADATA_CONFLICT` (идентичность важнее удобства).
   `batch` assay-специфичен и не обязан совпадать с RNA-batch, но
   фиксируется.
6. Отсутствие образца в дополнительном assay не заполняется: для каждого
   канонического образца строится явная маска
   `missing_assay_masks[sample_id] = [assay_id, ...]` и диагностика
   `MULTIOMICS_SAMPLE_WITHOUT_ASSAY` (warning).

### 2.2 Matched vs unmatched, повторные измерения

- **Matched** — есть явная связь `assay_sample_id -> canonical_sample_id` и
  совпадают subject/timepoint/condition; только такие пары попадают в
  `matched_samples`.
- **Unmatched** — `rna_sample_id: NA` (assay-only образец, например внешний
  контроль/пул) или канонический образец без assay; остаются в отчёте и
  масках, исключаются из парных расчётов до явного решения.
- **Repeated measures** — один `subject_id` с несколькими `timepoint`/
  образцами: пары строятся по `sample_id` (аликвоте/точке), а не по
  `subject_id`; смешивание уровней (образец vs субъект) должно быть явно
  отражено в будущем дизайне (учитывать subject как blocking/random factor),
  иначе псевдорепликация. Валидатор не запрещает несколько образцов одного
  субъекта, но сохраняет `subject_id`/`timepoint` для последующего контроля.
- **Pooled/technical replicates** должны получать отдельные `sample_id` и
  явные метаданные; автоматическое объединение по alias/имени запрещено.
- **Identity conflicts** (дубли, коллизии алиасов, конфликт субъекта/точки/
  условия, двойное отображение) — всегда ошибки, а не предупреждения.

## 3. Assay metadata

Для каждого assay предлагается строка в `assay_metadata.tsv`:

| Поле | Смысл |
| --- | --- |
| `assay_id` | уникальный ID assay (`rna_seq`, `proteomics`, `methylation`, `metabolomics`, `atac_seq`, …) |
| `assay_type` | тип (`transcriptomics`, `proteomics`, `epigenomics`, `metabolomics`, …) |
| `platform` | платформа/инструмент (`Illumina_NovaSeq`, `Orbitrap_Exploris_480`, `ONP_Nanopore`, …) |
| `feature_type` | тип измеряемой сущности (`gene`, `transcript`, `protein_group`, `metabolite`, `cpg`, `peak`, …) |
| `units` | единицы и преобразование (`log2(TPM+1)`, `log2(LFQ_intensity)`, `beta`, `raw_count`, …) — явно, чтобы не смешивать шкалы |
| `processing` | версия/пайплайн обработки (`salmon_quant_v1.10`, `maxlfq_v1.8`, …) |
| `batch_variable` | имя/смысл батч-переменной (обычно `batch`) |
| `matrix_file` | путь к матрице признаков (TSV `feature_id` × образцы) относительно каталога данных |
| `sample_sheet` | путь к таблице образцов assay; для референсного RNA-seq — `samples.tsv` |
| `mapping_file` | путь к feature mapping для дополнительного assay; `NA` для референсного |

Правила: обязательные поля непустые и не `NA`
(`MULTIOMICS_MISSING_SAMPLE_METADATA`), `assay_id` уникален, ровно один
референсный assay с `sample_sheet = samples.tsv`
(`MULTIOMICS_INVALID_ASSAY_METADATA`), минимум два assay
(`MULTIOMICS_SINGLE_ASSAY`). Матрица должна иметь колонки, точно совпадающие
с ожидаемыми ID образцов (канонические `sample_id` для референса,
`assay_sample_id` для дополнительного assay); пропущенные/лишние/дубли
колонок — `MULTIOMICS_MATRIX_SAMPLE_MISMATCH` / `MULTIOMICS_INVALID_TABLE`.
Ячейки: конечные числа или строго `NA`; пустые/non-numeric/non-finite —
`MULTIOMICS_INVALID_VALUE` (без молчаливой замены). Значения не
нормализуются и не переводятся в другие единицы валидатором: шкала задаётся
в `units` и должна быть согласована в будущем методе.

Пример из фикстуры:

```tsv
assay_id	assay_type	platform	feature_type	units	processing	batch_variable	matrix_file	sample_sheet	mapping_file
rna_seq	transcriptomics	Illumina_NovaSeq	gene	log2(TPM+1)	salmon_quant_v1.10	batch	assay_rna_seq.tsv	samples.tsv	NA
proteomics	proteomics	Orbitrap_Exploris_480	protein_group	log2(LFQ_intensity)	maxlfq_v1.8	batch	assay_proteomics.tsv	assay_proteomics.samples.tsv	feature_mapping_proteomics.tsv
```

## 4. Feature mappings

### 4.1 Требования к соответствию признаков

Для каждого дополнительного assay задаётся таблица `mapping_file`
(в фикстуре `feature_mapping_proteomics.tsv`) со столбцами:
`feature_id`, `source_feature_type`, `target_feature_type`,
`target_feature_id`, `mapping_status`, `mapping_version`,
`candidate_target_ids` (опционально), `note`.

Правила:

- Каждый `feature_id` матрицы должен иметь ровно одну строку маппинга;
  отсутствие строки — `MULTIOMICS_MISSING_FEATURE_MAPPING` (error), дубль —
  `MULTIOMICS_DUPLICATE_FEATURE_MAPPING` (error); строки для признаков вне
  матрицы — `MULTIOMICS_EXTRA_FEATURE_MAPPING` (warning) без молчаливого
  удаления.
- `mapping_status` ∈ `{mapped, ambiguous, unmapped}`; иное значение —
  `MULTIOMICS_INVALID_FEATURE_MAPPING`. `mapping_version` обязателен и
  един для файла (смешение версий — ошибка): версия mapping-ресурса
  (Ensembl/UniProt/HMDB/собственный файл) входит в провенанс.
- `target_feature_type` должен совпадать с `feature_type` референсного
  assay (в фикстуре `gene`); `source_feature_type` фиксирует тип ID
  источника (`protein_group`, `transcript`, `metabolite`, …).
- `mapped`: ровно один непустой `target_feature_id`. Если целевой признак
  отсутствует в матрице референса — `MULTIOMICS_TARGET_FEATURE_ABSENT`
  (warning), пара не входит в `linked_pairs`, но фиксируется в отчёте.
- `ambiguous`: `target_feature_id` должен быть пуст/`NA`, кандидаты
  перечисляются в `candidate_target_ids` (через `|`); диагностика
  `MULTIOMICS_AMBIGUOUS_FEATURE_MAPPING` (warning). Автоматический выбор
  одного кандидата запрещён.
- `unmapped`: `target_feature_id` пуст/`NA`; диагностика
  `MULTIOMICS_UNMAPPED_FEATURE` (warning). Признак остаётся в матрице и
  маске, но исключается из `linked_pairs`.
- Если ни один признак дополнительного assay не смаплен на признак,
  присутствующий в референсной матрице, — `MULTIOMICS_NO_MAPPED_FEATURES`
  (error).
- Для метаболомики/протеомики/транскриптомики нельзя полагаться на символы
  генов без версии/базы: mapping должен ссылаться на стабильные ID целевой
  аннотации (например Ensembl gene ID) с зафиксированной версией/датой
  ресурса; one-to-many (один белок/метаболит → несколько генов/реакций)
  должен быть явно `ambiguous`/расширяемым списком кандидатов, а не
  произвольным выбором. Направление маппинга — всегда
  `source_assay -> reference_assay feature space`; при смене референсного
  assay mapping пересчитывается/версионируется заново.

### 4.2 Отчёт о соответствии

Валидатор формирует `feature_alignment` по каждому дополнительному assay:
`mapped`, `ambiguous`, `unmapped`, `absent_targets`, `linked_pairs`,
счётчики `n_mapped/n_ambiguous/n_unmapped/n_linked`, `mapping_version` и
список референсных признаков. В фикстуре: 5 белковых групп → `PROT1->G1`,
`PROT2->G2`, `PROT3->G3` (mapped/linked), `PROT4` ambiguous (`G4|G9`),
`PROT5` unmapped; итого 3 linked pairs.

## 5. Missing-data handling

Различаются четыре уровня пропусков, и все они отражаются явно:

1. **Пропущенный assay у образца** — канонический образец есть в
   реестре, но отсутствует в дополнительном assay: `samples_without_assay`,
   `missing_assay_masks` (например `RNA_S5 → ["proteomics"]`), warning
   `MULTIOMICS_SAMPLE_WITHOUT_ASSAY`. Образец не удаляется из реестра и не
   заполняется.
2. **Unmatched образец assay** — `assay_sample_id` с `rna_sample_id: NA`:
   остаётся в матрице/отчёте как `unmatched_assay_samples` (warning
   `MULTIOMICS_UNMATCHED_ASSAY_SAMPLE`), не участвует в matched-парах.
3. **Пропущенный признак/несоответствие mapping** — `ambiguous`/`unmapped`/
   `absent_targets`/`extra mapping`: явные списки и маски; признак не
   удаляется из исходной матрицы и не считается linked.
4. **Пропущенное значение в ячейке матрицы** — допускается только явный
   токен `NA`; он сохраняется как `null` в отчёте и попадает в
   `missing_data.masks` (`status: "NA_preserved"`) со счётчиками по assay и
   всего (`n_cells_total`, `n_missing`). Пустая ячейка/`NaN`/`Inf` —
   ошибка `MULTIOMICS_INVALID_VALUE`.

Политика по умолчанию: **никакого zero-fill и никакой импутации**; в
отчёте фиксируется `"imputation": "none"`, `"zero_fill": "none"`. Будущий
production-модуль может добавить явную опциональную импутацию только как
отдельный документированный шаг с методом/параметрами/маской и записью в
манифест (и с предупреждением о статистических ограничениях), но не по
умолчанию. Диагностика также включает проверку конфаундинга «условие ×
батч» внутри assay: если каждое условие встречается только в одном батче —
`MULTIOMICS_BATCH_CONDITION_CONFOUNDING` (warning). Для интеграции в
отчёте доступны overlap-сводки: число matched-образцов, образцов без
assay, linked-признаков, missing-ячеек; при малых n/высокой доле пропусков
метод должен явно помечать неустойчивость, а не интерполировать.

## 6. Provenance requirements

Для воспроизводимости каждый интегрируемый набор данных должен иметь
`provenance.json` (или эквивалентный блок в манифесте), связанный с
RNA-seq запуском RTrans:

- `schema_version`, `kind = rtrans_multi_omics_provenance`, `provenance_id`;
- `rna_run`: `run_id` RNA-seq запуска RTrans, `pipeline` (например
  `RTrans/Snakemake`), `config`, `commit` (связь с `run_manifest.json`);
- `assays`: по записи на каждый `assay_id` из `assay_metadata.tsv` с
  `assay_type`/`platform` (совпадают с метаданными), `source_run_id`
  (отдельный run ID для внешнего assay), `software` (непустой объект
  версий), `parameters` (квантификация/нормализация/фильтры), ссылками
  `matrix_file`/`sample_sheet`/`mapping_file`, `data_origin`
  (`experimental`/`synthetic_fixture`/…);
- `files`: список `{path, sha256}` для всех обязательных файлов
  (`samples.tsv`, `assay_metadata.tsv`, матрицы, sample sheets, mapping
  files); пути относительные и безопасные (без абсолютных/`..`); checksum —
  SHA-256 текста после нормализации `\r\n`/`\r` → `\n` (совпадает с
  `file_sha256(..., normalize_newlines=True)` в
  `config_validation.py` и не зависит от `core.autocrlf` Windows/Linux).

Диагностика провенанса: отсутствие/битый JSON — `MULTIOMICS_MISSING_PROVENANCE`
(error); неполные поля/несовпадение с `assay_metadata.tsv`/небезопасные
пути/дубли — `MULTIOMICS_PROVENANCE_INCOMPLETE` (error); обязательный файл
без записи checksum — `MULTIOMICS_PROVENANCE_MISSING_CHECKSUM` (error);
перечисленный файл отсутствует — `MULTIOMICS_PROVENANCE_MISSING_FILE`
(error); несовпадение checksum — `MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH`
(error). Будущий модуль должен включать в `run_manifest`/собственный
манифест хэши входных assay-манифестов/провенанса, версии софта, параметры
интеграции, warnings/fallbacks и артефакты (по аналогии с
`run_manifest.py`/`check_results.py`), а также поддерживать offline
воспроизводимость и, при необходимости, экспорт RO-Crate.

## 7. Candidate approaches (концепции и требования)

Ниже — кандидаты для будущего прототипа; конкретный метод не выбран, и
никаких benchmark-результатов здесь не заявляется. Все подходы требуют
явного sample alignment, feature mapping, масок пропусков и провенанса из
разделов 2–6.

| Подход | Идея | Требования к данным | Когда уместен | Ограничения |
| --- | --- | --- | --- | --- |
| Sample-level concordance/ассоциации | Сопоставление пар образцов: корреляции/ранговые метрики, простые регрессии «RNA-признак vs белок/метаболит» на matched samples | Матчинг образцов, согласованные единицы/нормализация, достаточное n; multiple testing контроль | Первый, самый прозрачный прототип; проверка качестваalignment и биологии | Малое n, выбросы, confounding, множественные проверки, корреляция ≠ причинность; не использует кросс-omics структуру полностью |
| Canonical Correlation Analysis (CCA), regularized/sparse CCA | Линейные комбинации признаков двух блоков с максимальной корреляцией | Матчинг, n > p или регуляризация, масштабирование, обработка пропусков (полные случаи или явная маска) | Два блока, explorative; поиск совместных осей | Нестабильность при малом n, переобучение, интерпретация loadings, чувствительность к выбросам/масштабу; не для причинности |
| sPLS / PLS-DA / DIABLO (`mixOmics`) | Sparse PLS/multi-block дискриминантный анализ, отбор признаков и классификация/интеграция | Матчинг образцов, заданные группы, настройка компонент/признаков, кросс-валидация; обработка missing modalities | Несколько блоков с общей структурой/группами; интеграция с отбором признаков | Риск переобучения и утечки при малом n, нужна вложенная CV, выбор числа компонент/признаков, чувствительность к дисбалансу классов |
| MOFA/MOFA+ (`MOFA2`) | Факторная модель для нескольких views с обработкой пропущенных значений/отсутствующих view | Матрицы views, matched samples, контроль сходимости/числа факторов, нормализация; missingness-маска | Несколько omics с неполным пересечением образцов, explorative факторы | Сложность интерпретации, чувствительность к масштабу/распределениям, вычислительная стоимость, нужна валидация стабильности факторов |
| Ассоциативные/мета-подходы, pathway/gene-set интеграция | Сначала раздельный анализ assay (DE/QSAR/ассоциации), затем интеграция на уровне генов/путей (gene-set overlap, meta-analysis p-value) | Feature mapping, согласованные аннотации/версии, раздельные QC и маски | Когда нельзя объединять образцы или n мало; консенсусные гипотезы | Не использует индивидуальные matched-пары, зависит от качества mapping/аннотаций, риск «двойного» тестирования; требует поправки на множественность |
| Network/regression (multi-block sPLS, линейные модели с латентными факторами) | Совместная модель исходов/предикторов с ковариатами (batch, subject) | Матчинг, дизайн с blocking/random effects, проверка confounding, n | Гипотезо-ориентированные вопросы при наличии ковариат | Сложность спецификации, риск overfit/мультиколлинеарности, требует внешней валидации |

Практический порядок для будущего прототипа: начать с прозрачного
sample-level concordance/association и строгого alignment/missing-data
контура (это проверяет инфраструктуру и ловит ошибки идентичности), затем
при достаточном n — один multi-block метод (например regularized CCA или
sPLS/DIABLO или MOFA2) с вложенной кросс-валидацией и negative controls.
Выбор метода фиксируется в отдельном решении/issue после пилота.

## 8. Ограничения и критерии валидации

### 8.1 Ограничения

- **Малое n / высокая размерность**: p ≫ n ведёт к переобучению, нестабильным
  компонентам/факторам и завышенным корреляциям; нужна регуляризация,
  вложенная CV и внешняя/permutation-валидация.
- **Batch confounding и нормализация**: батч/платформа/условие могут быть
  коллинеарны (`MULTIOMICS_BATCH_CONDITION_CONFOUNDING`); разные единицы и
  преобразования (log2 TPM vs LFQ vs beta) нельзя смешивать без явной
  нормализации, зафиксированной в `units`/`processing`.
- **Missing omics**: пропуск assay/образца/признака/ячейки может быть
  неслучайным (MNAR) и связан с группой/батчем; импутация по умолчанию
  запрещена, а при явной — должна быть документирована и проверена.
- **Feature mapping**: версии ID, один-ко-многим, символы генов, паралоги,
  metabolite-идентификаторы без версии базы → ложные/потерянные связи;
  ambiguous/unmapped нельзя «разрешать» молча.
- **Идентичность образцов**: ошибки alias/дублей/субъектов/точек могут
  полностью исказить результат; поэтому conflicts — errors.
- **Повторные измерения/псевдорепликация**: несколько образцов одного
  субъекта требуют учёта subject (blocking/random) в дизайне; наивное
  объединение завышает значимость.
- **Множественные сравнения и причинность**: корреляции/факторы не
  доказывают причинно-следственную связь; нужен контроль FDR и явные
  пороги/эффекты, внешняя валидация.
- **Организм/аннотации**: для не-модельных организмов и custom GTF качество
  mapping/ID может быть ниже; mapping должен быть версионирован.

### 8.2 Критерии валидации будущего прототипа

1. **Identity**: на фикстуре и серверных данных — 100% явных matched/
   unmatched/conflict статусов; ни одного неявного сопоставления по
   субъекту/символу; тесты на дубли, коллизии alias, конфликт метаданных,
   двойное отображение, unresolved ID.
2. **Feature mapping**: полное покрытие признаков матрицы; `mapped` только
   на существующий референсный признак; ambiguous/unmapped/absent
   перечислены и исключены из linked pairs; версия mapping зафиксирована;
   тесты на missing/duplicate/invalid rows и пустой linked set.
3. **Missing data**: все `NA` сохранены в маске, `n_missing`/`n_cells`
   согласованы; zero-fill/imputation отсутствуют по умолчанию; образцы без
   assay/unmatched явно перечислены; тесты на invalid cell (`empty`/non-
   numeric/Inf) и confounding warning.
4. **Provenance**: `provenance.json` проходит проверку checksum на
   Windows/Linux (нормализация EOL); тесты на отсутствие/неполноту/
   отсутствующий checksum/отсутствующий файл/несовпадение checksum;
   манифест интеграции содержит версии/параметры/входные хэши и
   warnings/fallbacks.
5. **Matched/unmatched пример**: фикстура `tests/fixtures/multi_omics/`
   должна стабильно давать `status=warnings` (0 errors), matched=4,
   RNA-only=`RNA_S5`, proteomics-only=`P_EXT`, linked=3, ambiguous=1,
   unmapped=1, missing=2, alias `RNA-S2 → RNA_S2`.
6. **Статистическая валидация (для будущего метода)**: на синтетике с
   известным межomics-сигналом метод восстанавливает его на matched-данных,
   а при перемешивании меток образцов (permutation/negative control) сигнал
   пропадает; отчёт содержит метрики/CI/число образцов и признаков;
   вложенная кросс-валидация/разделение train/test исключает утечку; при
   малом n и большом missingness — явный статус insufficient/exploratory.
7. **Регресс single-assay**: включение/выключение `multi_omics` не меняет
   `all`/`modern_de_all`, существующие манифесты, `check_config.py`,
   `check_results.py` и baseline-тесты; отдельное conda-окружение/опциональный
   шаг с `steps.multi_omics: false` по умолчанию.

## 9. Small matched/unmatched example

`tests/fixtures/multi_omics/` — детерминированная синтетическая фикстура:
5 канонических RNA-seq образцов (`RNA_S1..RNA_S5`, субъекты `S1..S5`,
timepoint `V1`, `control`/`treated`, батчи `B1`/`B2`), протеомный assay из
5 образцов (`P01..P04`, `P_EXT`), матрицы `gene` × `sample` и
`protein_group` × `assay_sample`, feature mapping версии `map-v1.0`,
`provenance.json` с checksum. Ожидаемое поведение:

- matched: 4 пары (`P01→RNA_S1`, `P02→RNA-S2→alias→RNA_S2`,
  `P03→RNA_S3`, `P04→RNA_S4`);
- RNA-only: `RNA_S5` → маска `missing_assay_masks={"RNA_S5":["proteomics"]}`;
- proteomics-only: `P_EXT` (`rna_sample_id: NA`) — explicit unmatched;
- alias resolution: `P02` / `RNA-S2` → `RNA_S2` (info-диагностика);
- feature mapping: `PROT1->G1`, `PROT2->G2`, `PROT3->G3` linked (3),
  `PROT4` ambiguous (`G4|G9`), `PROT5` unmapped;
- missing values: `G4/RNA_S5` и `PROT3/P04` — явные `NA`, сохранены в
  маске (`n_missing=2`, `imputation=none`, `zero_fill=none`);
- provenance: все обязательные файлы перечислены, checksum совпадают,
  checksum-проверка не зависит от CRLF/LF.

Тесты (`tests/test_feasibility_multi_omics.py`) дополнительно копируют
фикстуру во временный каталог и мутируют по одному аспекту, проверяя
явные коды ошибок/предупреждений: дубликат sample_id, коллизия alias,
конфликт subject/condition, неизвестный `rna_sample_id`, дублирующее
отображение, mismatch колонок матрицы, нечисловая/пустая ячейка, отсутствие
mapping/строки mapping, duplicate/invalid mapping, ambiguous/unmapped,
отсутствующий target, пустой linked set, batch confounding, отсутствие/
неполнота/несовпадение checksum, один assay, zero matched. Валидатор не
требует R/Quarto/сети и не меняет основной DAG.

## 10. Рекомендация и следующие шаги

**Решение: NO-GO для ядра; GO (условный) для отдельного опционального
прототипа `multi_omics`.**

Почему NO-GO для ядра:

1. Текущие single-assay контракты (`samples.tsv`, `counts`, `analysis_plan`,
   `run_manifest`, отчёты) не содержат понятий subject/timepoint/batch/
   alias, метаданных второго assay, feature mapping и provenance внешних
   наборов; менять их «по умолчанию» рискованно и не требуется для
   пользователей RNA-seq.
2. Полноценная интеграция (CCA/DIABLO/MOFA2 и т. п.) требует отдельного
   статистического прототипа, валидации на реальных matched/unmatched
   данных и выбора метода; преждевременное включение в `all` создало бы
   ложное впечатление готового анализа и риск неверных выводов при малом n.
3. Для разных assay нужны отдельные окружения/ресурсы и явные
   единицы/нормализации; смешивание с ядром усложнит CI и воспроизводимость.

Условия GO для будущего прототипа (все обязательны):

1. Утвердить канонический реестр образцов (расширение `samples.tsv` или
   отдельный registry с 1:1 маппингом на текущие `Sample names`), правила
   alias/matched/unmatched/conflicts и сохранить обратную совместимость
   single-assay config/schema.
2. Утвердить схему `provenance.json`/манифеста интеграции и checksum-
   политику (нормализация EOL; связь с `run_manifest.json` RNA-seq);
   реализовать проверку в standalone-валидаторе/тестах (частично уже
   сделано этим артефактом).
3. Реализовать отдельный опциональный шаг/модуль (`steps.multi_omics:
   false` по умолчанию, отдельная цель, отдельное conda-окружение, не
   входящий в `all`), который читает только валидированные метаданные/
   матрицы/провенанс и пишет собственный манифест/отчёт с явными
   масками пропусков, mapping status и warnings/fallbacks.
4. Выбрать один ограниченный метод первого прототипа (рекомендуется начать
   с прозрачного sample-level concordance/association на matched парах;
   multi-block метод — после оценки n/структуры) и зафиксировать критерии
   валидации из раздела 8.2 (включая permutation/negative control и
   вложенную CV).
5. Провести серверную валидацию на реальном matched/unmatched примере
   (человек + минимум один не-модельный организм, если применимо),
   проверить ресурсы, воспроизводимость checksum, `check_results` и
   регресс существующих тестов/целей; обновить README, `docs/user_guide.md`,
   `docs/configuration_reference.md`, `docs/methods_and_limitations.md` и
   `docs/architecture.md`, описать ограничения (малое n, confounding,
   missingness, causality).
6. До выполнения условий multi-omics остаётся scoping-артефактом: фикстура
   + валидатор + эта записка; production-интеграция не выполняется.

## 11. Источники (официальная документация/публикации, ориентиры)

- mixOmics (sPLS/DIABLO, PLS): <https://mixomics.org/>,
  <https://bioconductor.org/packages/release/bioc/html/mixOmics.html>;
  Rohart et al., PLoS Comput Biol 2017, <https://doi.org/10.1371/journal.pcbi.1005752>.
- MOFA2: <https://bioconductor.org/packages/release/bioc/html/MOFA2.html>,
  <https://biofam.github.io/MOFA2/>;
  Argelaguet et al., Molecular Systems Biology 2020,
  <https://doi.org/10.15252/msb.20199088>.
- CCA/regularized CCA: обзор Witten & Tibshirani, Statistical Surveys 2009,
  <https://doi.org/10.1214/09-SS051> (концептуальный ориентир; реализация
  зависит от выбранного пакета).
- Провенанс/воспроизводимость: W3C PROV <https://www.w3.org/TR/prov-overview/>;
  RO-Crate <https://www.researchobject.org/ro-crate/>.
- Существующие конвенции проекта: `docs/architecture.md` (run_manifest,
  check_results, organism-aware plan), `workflow/scripts/run_manifest.py`,
  `workflow/scripts/config_validation.py`.
