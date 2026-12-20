# Feasibility note: альтернативный сплайсинг как опциональный модуль (issue #25)

Статус: **feasibility-only / scoping (P3)**, это не шаг пайплайна; реализация
splicing-пайплайна в рамках issue не требуется. Англоязычная сводка статусов
и ограничений: [methods_and_limitations.md](../methods_and_limitations.md);
индекс: [README.md](README.md). Артефакты: настоящая записка, контракт диагностики и
proposed outputs, детерминированная фикстура `tests/fixtures/splicing/` и
проверяющий её standalone-валидатор `workflow/scripts/splicing_feasibility.py`
(тесты — `tests/test_feasibility_splicing.py`). Основной DAG, `all`,
`modern_de_all`, конфиг-схема и R-код не изменялись.

Итоговое решение (подробнее в разделе 10):

- **NO-GO для ядра** (`all` / `modern_de_all` / default workflow): splicing не
  встраивается в существующие gene-level шаги и окружение по умолчанию.
- **GO (условный, ограниченный прототип) для отдельного опционального модуля
  `splicing`** за флагом `steps.splicing: false` — только после выполнения
  перечисленных в разделе 10 условий (расширение annotation cache до
  exon/transcript-уровня, отдельное окружение, выбранный метод под доступный
  тип входов, серверная валидация, явные diagnostics без silent fallback).

## 1. Что уже есть в RTrans и чего не хватает для splicing

Текущий RNA-seq стек работает **строго на gene-level counts**:

- `workflow/scripts/count_io.R` + `count_cache.R`: вход — per-sample или
  merged-таблицы gene × sample (`counts.dir` / `counts.suffix` /
  `counts.table`); проверяются уникальные непустые gene ID, одинаковый набор
  генов между образцами, неотрицательные целые значения, запрет `NA→0`,
  политика fractional counts `reject` по умолчанию (`round` — только явно и с
  записью в манифест). Exon/transcript/junction counts этим контрактом не
  предусмотрены.
- `workflow/scripts/modern_de_*.R`: DESeq2/apeglm, limma-voom, limma-trend,
  fgsea/GSVA/ssGSEA, стадии `modern_de_design/de/genesets/plots`. Дизайн
  задаётся формулой/коэффициентом/контрастом/референсными уровнями
  (`Model design` в Excel-конвертере); при отсутствии реплик допускается
  только явно помеченный descriptive two-sample log2FC без p-value.
- `workflow/organisms.yaml`: профили организмов (`human`, `mouse`, …,
  `arabidopsis`, `medicago`, `linum`, `amaranthus`, `aspergillus`,
  `neurospora`, `candida`, `yeast`, `custom`), `ensembl.source:
  ensembl|plants|fungi|custom|none`, `strip_version` (по умолчанию `true`),
  `orgdb`, `go_gaf`, `gene_sets` и т. д.
- `workflow/scripts/annotation_resources.R`: скачивает/разбирает GTF/GFF,
  но в `extract_gtf_gene_lines` **явно исключает строки `exon` и `CDS`**
  (`$3 != "exon" && $3 != "CDS"`), извлекая только gene-level атрибуты
  (`gene_id`, `gene_name`, `gene_biotype`, …). Кэш
  `resources/annotation_cache/<code>/` содержит `annotation.tsv`,
  `sets/*.tsv.gz`, `organism_profile.json`, `annotation.manifest.json` —
  **нет** таблицы транскриптов/экзонов, координат экзонов, транскриптома
  (cDNA FASTA) и его индексов. `annotation_coverage.R` также оперирует
  gene-level `annotation.tsv` и TERM2GENE-наборами.
- `analysis_plan.py`: шаги описываются `kind/scope/outputs/skip_reason`;
  используются коды `disabled_by_config`, `missing_prerequisite`,
  `not_applicable_for_organism`; ресурсы правил задаются через
  `resources.*_mem_mb` / `*_threads` (например `modern_de_mem_mb: 16000`,
  `modern_de_threads: 1`, `wgcna_threads: 4`, общий `resources.mem_mb:
  8000` в `config/config.yaml`).
- `run_manifest.py`, `bin/check_results.py`, `bin/check_config.py`: контролируют
  манифесты/размеры файлов, провенанс и согласованность конфигурации.

Следовательно, для splicing не хватает: (1) exon/transcript/junction counts
или BAM/FASTQ + splice-aware alignment, (2) exon/transcript-структуры
аннотации и/или транскриптома, (3) отдельного окружения с splicing-пакетами,
(4) отдельного контракта выходов/манифестов и диагностики, (5) дизайна с
репликами и блокировкой (парные/повторные измерения/батч).

## 2. Сравнение входных требований

| Тип входа | Что содержит | Кто использует | Требования к аннотации | Совместимость с текущим RTrans |
| --- | --- | --- | --- | --- |
| Gene-level counts (сейчас) | gene_id × sample, целые | DESeq2, limma-voom/trend, fgsea/GSVA/ssGSEA | `annotation.tsv` + organism profile | **Да**, это ядро; для splicing недостаточно (нет разрешения exon/isoform) |
| Exon counts | exon_id (или exon-bin/gene-exon) × sample, целые | DEXSeq, edgeR `diffSplice` | exon- и transcript-структура из того же GTF; для DEXSeq — «flattened» GTF (`dxd`/`DEXSeqDataSetFromHTSeq`/аналог) | Нет в `counts`/кэше; можно генерировать из GTF после расширения `annotation_resources.R` |
| Transcript counts | transcript_id × sample, целые; либо TPM/expected counts | DRIMSeq (целые), SUPPA2 (TPM), edgeR `diffSplice` (целые) | transcript-exon структура; для SUPPA2 — GTF + события, транскриптом для квантификации | Нет; кэш `annotation.tsv` gene-level, транскриптома нет |
| Junction counts | junction_id (upstream/downstream exon или координаты intron) × sample, целые | rMATS-подобные события, leafcutter (intron excision), PSI-расчёт | exon-структура для аннотированных событий; leafcutter может работать annotation-free, но для интерпретации/фильтра по аннотации нужен GTF | Нет; требует нового контракта `junctions.tsv`/`events.tsv`/`junction_counts.tsv` |
| BAM (splice-aware alignment) | выровненные reads, CIGAR `N`, `SJ.out.tab`/junction reads | rMATS-turbo, leafcutter/regtools, MAJIQ, featureCounts `-J` (проверить версию), извлечение exon/junction counts | GTF/GFF3 (и версия генома/индекса aligner'а) | Нет; в текущем workflow BAM не создаются и не хранятся |
| FASTQ + транскриптом | raw reads + cDNA FASTA/индекс | Salmon/kallisto → transcript counts → SUPPA2/DRIMSeq; либо STAR/HISAT2 → BAM → rMATS/leafcutter | Транскриптом FASTA, GTF, версия/чексумма | Нет; потребует нового этапа квантификации/выравнивания и хранения больших файлов |

Важно: **gene-level counts нельзя использовать как fallback** для splicing —
это разные единицы наблюдения и разная статистическая модель. Валидатор
фикстуры явно возвращает `SPLICING_NO_SPLICE_INPUTS`, если нет ни одного из
`exon_counts.tsv` / `transcript_counts.tsv` / `junction_counts.tsv`.

## 3. Идентификаторы и совместимость с organism profiles / annotation cache

### 3.1 Уровни идентификаторов

- Гены: стабильные ID (`ENSG…` у Ensembl/GENCODE, `AT1G…` у TAIR и т. п.),
  символы, Entrez — сейчас нормализуются в `annotation.tsv`/`gene_lookup`.
- Транскрипты: `transcript_id` (например `ENST…`, `AT1G01010.1`), уникальны
  в пределах релиза аннотации; один ген → много транскриптов.
- Экзоны: `exon_id`/координаты (`chromosome, start, end, strand`) могут
  разделяться несколькими транскриптами; один и тот же `exon_id` в
  аннотации встречается в нескольких `transcript_id`. Контракт фикстуры
  поэтому хранит строки `transcript_id × exon_id` с `exon_number`, но требует
  согласованности координат для одного `exon_id`.
- Соединения (junctions): в аннотации задаются парой
  `upstream_exon_id → downstream_exon_id` **в ориентации транскрипта**
  (`+`: upstream левее downstream; `-`: upstream правее downstream), а не
  «по возрастанию координат». Это критично для минус-цепочных генов (в
  фикстуре `G2` на `-`-цепи: `E4→E5→E6` при координатах
  `5000→4000→3000`). События кассетного экзона (`cassette_exon`) ссылаются
  на `target_exon_id`, список inclusion-junction и skipping-junction.

### 3.2 Версии и аннотационный drift

- Ensembl GTF по умолчанию в RTrans парсится со `strip_version: true`
  (суффикс `.N` снимается). Счётчики/транскриптомы от внешних инструментов
  часто содержат версионные ID (`ENSG… .12`, `ENST… .3`). **Молчаливое
  снятие версии запрещено**: валидатор различает обычное несовпадение
  (`SPLICING_ID_MISMATCH`) и несовпадение только по суффиксу
  (`SPLICING_ID_VERSION_MISMATCH`) и требует явного выравнивания ID.
- Для splicing аннотация должна фиксироваться как единый релиз: GTF + (при
  необходимости) транскриптом FASTA + таблицы exon/transcript, полученные из
  **одного и того же** файла GTF, с SHA-256 в `annotation.manifest.json`.
  Нельзя смешивать экзоны из одного релиза Ensembl с junction counts,
  полученными на другом релизе/геноме.
- Предлагаемое расширение кэша: в
  `resources/annotation_cache/<code>/` добавить (при включённом splicing)
  `annotation_exons.tsv` (контракт как
  `tests/fixtures/splicing/annotation_exons.tsv`), опционально
  `annotation_transcripts.fa(.gz)`/индекс и секцию `exon_annotation` в
  `annotation.manifest.json` (источник, release, URL/local_path, sha256,
  `strip_version`, organism profile). Gene-level `annotation.tsv` и
  TERM2GENE-наборы остаются без изменений.

### 3.3 Совместимость с organism profiles

| Профиль / источник | Есть GTF? | Пригодность для splicing | Диагностика/условие |
| --- | --- | --- | --- |
| `human`, `mouse` и др. animal (`ensembl.source: ensembl`, `orgdb`) | Да, Ensembl GTF; можно извлечь exon/transcript | Условно да после расширения парсера (сейчас exon-строки отбрасываются) | Нужны exon/transcript-таблицы из того же релиза; проверить версию/сборку |
| `arabidopsis`, `medicago`, `aspergillus`, `neurospora`, `candida`, `yeast` (`ensembl.source: plants|fungi|ensembl`) | Да | Условно да; качество аннотации и число транскриптов/изоформ варьируют | Проверить наличие достаточного числа транскриптов на событие; для растений/грибов возможны бедные аннотации |
| `linum`, `amaranthus` (`ensembl.source: custom`, локальный/архивный GTF) | Да, `local_path`/архив | Условно да, если GTF содержит `exon`/`transcript` и согласованные ID | Для `linum`/`amaranthus` проверить фактический формат GTF (lenient GTF), версии ID; транскриптом может отсутствовать |
| `custom` с `ensembl.source: custom` | Только если пользователь задал `local_path` | Нет, пока не задан exon-содержащий GTF | `SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE` / `SPLICING_MISSING_ANNOTATION` |
| `custom` с `ensembl.source: none` (или без GTF) | Нет | **Нет** | Явный отказ `SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE`; gene-level `annotation_tsv`/OrgDb не заменяет exon-структуру |
| Только `annotation_tsv`/OrgDb без GTF | Нет exon-структуры | Нет | Явный отказ, без fallback на gene-level |

Если для выбранного метода нужен транскриптом (SUPPA2, Salmon/kallisto), его
отсутствие — отдельный явный отказ (`SPLICING_NO_TRANSCRIPTOME`); скачивание
транскриптома «на лету» должно быть отдельным воспроизводимым ресурсным
шагом с checksum, а не скрытым действием анализа.

## 4. Поддерживаемые методы и их требования

Ниже — сравнение по официальной документации/публикациям (ссылки в разделе 9).
Ресурсные оценки — **ориентиры для планирования**, их нужно измерить на
пилоте; они не являются гарантией.

| Метод | Вход | Аннотация | Модель/статистика | Реплики/дизайн | Ресурсы (ориентир) | Ограничения/примечания |
| --- | --- | --- | --- | --- | --- | --- |
| **rMATS-turbo** (`rmats.py`) | BAM (splice-aware alignment, обычно STAR; индекс BAM) | GTF (для определения событий; также возможен `--b1/--b2` BAM) | События SE/A5SS/A3SS/MXE/RI/AF/AL; junction counts; параметрическая/эмпирическая оценка различий (FDR) | Группы с репликами; поддерживает парный дизайн через `--paired-stats`/`--variable-read-length` и т. п. (сверять с версией) | Высокие: RAM растёт с числом junction reads и размером BAM; для mammalian BAM планировать десятки ГБ RAM и десятки–сотни ГБ диска; CPU-время пропорционально глубине/BAM; отдельный conda-пакет | Нужны BAM и выравнивание; чувствительность к глубине/качеству; событие-центричный подход; версии GTF/генома должны совпадать с BAM |
| **SUPPA2** | Transcript TPM/expected counts (Salmon/kallisto/RSEM) + GTF событий | GTF (для `generateEvents`), транскриптом для квантификации | PSI на событие; `diffSplice` — эмпирические p-value/ΔPSI по репликам (или edgeR-режим в зависимости от версии/опций) | Для дифференциального анализа нужны реплики (обычно ≥3 рекомендуется; при 2 — ограниченно, проверять документацию) | Низкие/средние: быстрые табличные расчёты; основная стоимость — квантификация transcript-level | Сильная зависимость от качества transcript quantification и полноты аннотации; isoform ambiguity; не работает напрямую с BAM/junction counts без квантификации |
| **DEXSeq** | Exon-level counts (целые) по экзонам/бинам + flattened GTF (`dxd`/`DEXSeqDataSet`) | GTF, преобразованный в экзонные bins | Negative binomial GLM на экзон; тест differential exon usage; dispersion/shrinkage; FDR | Поддерживает дизайн с формулой (парные/блоки/батч); нужны реплики | Средние: R/Bioconductor, RAM пропорционален числу экзонов/образцов; заметно дешевле BAM-методов | Требует exon counts и подготовленной аннотации; не различает изоформы внутри одного экзона; чувствителен к перекрытиям/мультимаппингу |
| **DRIMSeq** | Transcript-level counts (целые, не TPM) | TxDb/GRanges transcript-аннотация (из GTF/TxDb) | Dirichlet-multinomial на транскриптах; тест DTU (differential transcript usage); FDR; часто комбинируют со `stageR` для двухстадийного контроля | Нужны реплики; дизайн с ковариатами (batch/paired) через модель | Средние/низкие в R; память зависит от числа транскриптов/образцов | Требует надёжной transcript quantification (Salmon/kallisto/RSEM) и фильтрации; isoform ambiguity и низкие counts снижают мощность; DTU ≠ gene-level DE |
| **edgeR `diffSplice`** | Exon- или transcript-level counts + mapping exon→gene/transcript | Exon/transcript annotation | Quasi-likelihood F-test (diffSpliceDGE/diffSplice) на использование экзонов/транскриптов; FDR | Дизайн-матрица (парные/блоки/батч), реплики | Низкие/средние: уже привычный Bioconductor-стек, память как у edgeR (сотни МБ–несколько ГБ) | Требует корректного exon/transcript counts; общая статистика на ген; чувствительность к низким counts; не панацея для слабых событий |
| **leafcutter** | BAM + intron junction reads (через `regtools`/STAR); опционально GTF для аннотации intron-кластеров | Может работать annotation-free; GTF используется для кластеризации/интерпретации | Intron excision ratios; Dirichlet-multinomial/beta-binomial GLM (R-пакет `leafcutter`); возможность парных/групповых контрастов через модель | Реплики; дизайн-формулы с ковариатами | Средние/высокие: BAM-обработка и хранение, RAM под BAM/junction counts; CPU зависит от глубины | Нужны BAM; novel junctions без аннотации; сложнее сопоставлять события между версиями аннотации; много событий → multiple testing/FDR |
| **MAJIQ / Whippet** (рассмотреть позже) | BAM/FASTQ + GTF/GFF3 (MAJIQ), FASTQ/BAM (Whippet) | Своя модель локальных splice variations/LSV | Байесовские/вероятностные LSV (MAJIQ) или событийные PSI (Whippet) | Реплики; настройка под дизайн | Высокие для MAJIQ (LSV/Voila, память/время), средние/высокие для Whippet | Дополнительная сложность интеграции и валидации; не выбирать первым прототипом без пилота |

Практический вывод по методам:

- Если доступны только **gene-level counts** — splicing **не поддерживается**
  (NO-GO).
- Если появляются **junction counts** (или BAM) — естественный первый
  прототип: аннотированные cassette-exon события + PSI/ΔPSI (как в
  фикстуре) и/или rMATS-подобный/leafcutter-подобный расчёт; для
  inferential-теста нужны реплики.
- Если доступны **exon counts** — DEXSeq или edgeR `diffSplice` (минимум
  новых зависимостей в R/Bioconductor, проще встроить в отдельное правило).
- Если доступны **transcript counts** — DRIMSeq (целые) или SUPPA2 (TPM,
  плюс транскриптом); требуется явная квантификация и контроль версий
  транскриптома.

## 5. Ресурсные затраты и зависимости

Ориентировочные требования для планирования (проверить на пилоте; цифры не
являются обязательствами):

| Компонент | CPU | RAM | Диск | Время | Зависимости/примечание |
| --- | --- | --- | --- | --- | --- |
| Валидатор фикстуры/PSI (этот артефакт) | 1 ядро | < 100 МБ | КБ | < 1 с | чистый Python stdlib; не является production-пайплайном |
| Exon/transcript counts из BAM (`featureCounts`/`htseq`/аналог) | 1–8 ядер на образец | 2–16 ГБ | BAM + counts: десятки ГБ на mammal-когорту | минуты–часы на образец | нужен BAM/выравнивание |
| DEXSeq / edgeR `diffSplice` | 1–4 ядра | 2–16 ГБ (растёт с числом экзонов/образцов) | counts + результаты: МБ–ГБ | минуты–часы | R/Bioconductor; отдельное conda-окружение или существующий bioc-стек после проверки версий |
| DRIMSeq / SUPPA2 (после квантификации) | 1–4 ядра | 2–8 ГБ | МБ–ГБ | минуты–часы | transcript quantification (Salmon/kallisto/RSEM), транскриптом |
| rMATS-turbo | многопоточно (зависит от `-t`/`--nthread`) | высокие, десятки ГБ+ для mammalian BAM (оценить на пилоте) | BAM + intermediates + результаты: сотни ГБ | часы на группу | отдельный conda-пакет; согласованность GTF/генома/BAM |
| leafcutter | многопоточно | средние/высокие (BAM/junction counts) | BAM + intron counts: десятки–сотни ГБ | часы | `regtools`, R-пакет `leafcutter`; отдельное окружение |
| Salmon/kallisto | 4–16 ядер | 4–16 ГБ | транскриптом-индекс + quant: ГБ | минуты–часы на образец | транскриптом FASTA + версия/чексумма |

Текущая модель ресурсов RTrans задаёт `resources.de_threads`,
`enrichment_threads`, `wgcna_threads`, `mem_mb: 8000` и per-rule
`*_mem_mb` (например `modern_de_mem_mb: 16000`). Для splicing потребуются
отдельные ключи (предложение: `resources.splicing_threads`,
`resources.splicing_mem_mb`, `resources.splicing_align_mem_mb`) и
**отдельный conda env** (например `workflow/envs/rtrans-splicing.yaml`),
чтобы не раздувать основной `rtrans.yaml` тяжёлыми/несовместимыми пакетами
(rMATS/leafcutter/STAR). `retries` для сетевых/тяжёлых шагов — по аналогии с
существующими правилами, но без скрытых fallback.

## 6. Ограничения и научные риски

- **Isoform ambiguity**: короткие reads неоднозначно картируют на изоформы;
  transcript-level quantification (Salmon/kallisto) и PSI зависят от
  полноты/качества аннотации и мультимаппинга. DTU/PSI не равны доказанной
  функции изоформы.
- **Мощность и реплики**: для inferential-анализа нужны биологические
  реплики; при 2 репликах на группу возможен только descriptive/ограниченный
  анализ с явной пометкой. Групповые/парные дизайны (повторные измерения,
  батч) должны задаваться явно (формула/блок), иначе батч/субъект
  конфаундится с условием.
- **Annotation version drift**: разные релизы GTF/транскриптома меняют
  exon/transcript ID и события; без фиксации версии/чексумм результаты не
  воспроизводимы и события нельзя сравнивать между запусками.
- **Покрытие и шум**: низкая глубина → мало junction-spanning reads, нули в
  знаменателе PSI (в валидаторе — явный `null` + `SPLICING_ZERO_DENOMINATOR`,
  не 0); ошибки выравнивания в повторяющихся регионах/паралогах.
- **Множественные сравнения**: тысячи событий/экзонов; необходим контроль FDR
  и явные пороги эффекта (ΔPSI), а также разделение gene-level DE и
  splicing-сигнала (иначе изменение общего уровня гена маскируется под
  splicing).
- **Новизна/неполнота аннотации**: novel junctions/intron retention не
  покрываются аннотированными событиями; leafcutter/MAJIQ могут
  обнаруживать новые события, но это отдельная задача валидации и
  интерпретации.
- **Организмы**: для растений/грибов/кастомных GTF качество аннотации и
  число транскриптов на ген могут быть ниже; `ensembl.source: none` не даёт
  exon-структуры; нельзя подставлять gene-level `annotation.tsv`/OrgDb.
- **Ресурсы**: BAM/выравнивание и rMATS/leafcutter существенно тяжелее
  текущего gene-level стека; запуск на ноутбуке/небольшом сервере
  нереалистичен для полноразмерных mammalian-данных.

## 7. Proposed outputs, контракт и встраивание как опционального модуля

### 7.1 Встраивание без изменения single-assay workflow

- Новый шаг **`splicing`** только в отдельном модуле; флаг
  `steps.splicing` в `config.yaml`/схеме, **по умолчанию `false`**.
  Отдельные цели Snakemake (`splicing_all`) не входят в `all` и не меняют
  `modern_de_all`; при `steps.splicing: false` `analysis_plan.py` фиксирует
  `skip_reason = disabled_by_config`, outputs пустые, `check_results` и
  `run_manifest` не требуют splicing-артефактов.
- При включении, но отсутствии/несовместимости входов — явный
  `skip_reason` нового типа (предложение: `unsupported_inputs` с
  диагностическим кодом) или ошибка валидации конфига; **не** тихий переход
  на gene-level counts.
- Конфиг-предложение (не реализовывать в этой задаче):
  ```yaml
  splicing:
    method: junction_psi          # future: rmats|leafcutter|dexseq|drimseq|suppa2|edger_diffsplice
    input:
      dir: splicing_inputs        # exon_counts.tsv / transcript_counts.tsv / junction_counts.tsv
      annotation: annotation_exons.tsv
      junctions: junctions.tsv
      events: events.tsv
    min_replicates: 2
    psi_min_total_reads: 20       # явный порог, фиксируется в манифесте
    delta_psi_threshold: 0.1
    fdr_threshold: 0.05
  ```
- Манифест и диагностика: `splicing.manifest.json` по образцу существующих
  манифестов (`schema_version`, `kind: rtrans_splicing_manifest`, `step`,
  `status`, `method`, `input_type`, `inputs` с размерами/чексуммами,
  `annotation` с release/sha256/версией ID, `params`, `samples`,
  `events`/`tests`, `counts_policy`, `diagnostics`, `warnings`, `fallbacks`
  (пусто/явно), `files`/`file_sizes`, `provenance`, `limits`/`truncated`).
  `bin/check_results.py` должен проверять манифест и размеры файлов, stale/
  scan-режим; `run_manifest.py` — подхватывать артефакты/warnings/fallbacks.

### 7.2 Предлагаемая раскладка результатов

```
results/
  splicing/
    splicing.manifest.json          # глобальный манифест модуля (step-level)
    diagnostics.json                # машиночитаемые диагностики (коды/severity/details)
    diagnostics.tsv                 # плоская таблица для отчётов/QC
    annotation/
      annotation_exons.tsv          # копия/ссылка на проверенную версию из cache
      annotation.manifest.json      # источник, release, sha256, strip_version
    inputs/
      samples.tsv                   # канонический порядок образцов/условий
      junctions.tsv                 # проверенные junction-пары
      events.tsv                    # события, прошедшие структурную проверку
    psi/
      psi_matrix.tsv                # event_id × sample_id (NA при нулевой сумме)
      psi_summary_by_condition.tsv  # mean PSI/median/n по условиям
      psi_delta.tsv                 # comparison - reference, n/предупреждения
    qc/
      event_support.tsv             # inclusion/skipping reads, покрытие, фильтры
      annotation_compatibility.json # organism code/source/release/checksums
      sample_alignment.tsv          # sample_id, condition, replicate, matrix columns
    models/<slug>/splicing/
      differential_splicing.tsv     # будущий inferential-метод: event, stat, p, FDR, deltaPSI
      differential_splicing.manifest.json
    report/
      splicing_report.html          # опционально (Quarto/static), со ссылками на диагностику
```

Ключевые контракты:

- `psi_matrix.tsv`: `event_id`, `gene_id`, `target_exon_id`, `sample_id`,
  `condition`, `inclusion_reads`, `skipping_reads`, `psi`; PSI =
  `sum(inclusion_junctions) / (sum(inclusion) + sum(skipping))`; при нулевом
  знаменателе `psi = NA` и warning `SPLICING_ZERO_DENOMINATOR`; никакого
  `0`-fill.
- Все счётчики — неотрицательные целые; fractional/negative/NA отклоняются
  явно (`SPLICING_NON_INTEGER_COUNTS` / `SPLICING_INVALID_COUNTS`), как в
  `count_io.R`.
- В манифесте фиксируются `fallbacks: []` либо явный список fallback с
  причиной и диагностическим кодом; неявные fallback запрещены.

### 7.3 Диагностика неподдерживаемых входов

Валидатор `workflow/scripts/splicing_feasibility.py` уже реализует и
проверяет следующие коды (каталог доступен через
`--list-diagnostics`):

| Код | Severity | Когда возникает |
| --- | --- | --- |
| `SPLICING_NO_SPLICE_INPUTS` | error | нет ни exon/transcript/junction counts (только gene-level) |
| `SPLICING_MISSING_ANNOTATION` | error | нет/нечитаема `annotation_exons.tsv`; gene-level `annotation.tsv` не заменяет |
| `SPLICING_MISSING_JUNCTION_ANNOTATION` | error | нет/нечитаема `junctions.tsv` |
| `SPLICING_MISSING_JUNCTION_COUNTS` | error | нет `junction_counts.tsv` для junction-based PSI |
| `SPLICING_MISSING_EVENTS` | error | нет/нечитаема `events.tsv` |
| `SPLICING_INVALID_TABLE` | error | битые TSV: колонки/строки, пустые/дублирующиеся ID |
| `SPLICING_INVALID_SAMPLES` | error | нет `samples.tsv`, пустые/дублирующиеся `sample_id`/`condition` |
| `SPLICING_INSUFFICIENT_CONDITIONS` | error | меньше двух условий |
| `SPLICING_INSUFFICIENT_REPLICATES` | error | в условии меньше 2 реплик |
| `SPLICING_SAMPLE_MISMATCH` | error | колонки матрицы не совпадают с `samples.tsv` (лишние/пропущенные/дубли) |
| `SPLICING_INVALID_COUNTS` | error | NA/NaN/Inf/отрицательные/нечисловые counts |
| `SPLICING_NON_INTEGER_COUNTS` | error | дробные counts (без округления) |
| `SPLICING_ANNOTATION_INCONSISTENT` | error | конфликт координат экзона, разрыв `exon_number`, неверный порядок/цепь |
| `SPLICING_INVALID_JUNCTION` | error | дубль junction ID, неизвестный/чужой экзон, не соседняя пара в транскрипте, неверный порядок 5'→3' |
| `SPLICING_UNSUPPORTED_EVENT_TYPE` | error | тип события не `cassette_exon` |
| `SPLICING_AMBIGUOUS_EVENT` | error | событие ссылается на неизвестные/чужие/пересекающиеся junction или не подтверждено inclusion+skipping транскриптами |
| `SPLICING_ID_MISMATCH` | error | ID фич матрицы/таблиц отсутствуют в аннотации |
| `SPLICING_ID_VERSION_MISMATCH` | error | ID отличаются только суффиксом версии `.N`; нужно явное выравнивание |
| `SPLICING_ZERO_DENOMINATOR` | warning | сумма inclusion+skipping = 0 → PSI `null`, не 0 |

Для будущего production-модуля зарезервированы (документируются как
контракт, в текущем валидаторе не эмитятся): `SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE`
(профиль без exon-содержащего GTF, например `ensembl.source: none`),
`SPLICING_NO_TRANSCRIPTOME` (метод требует транскриптом FASTA, его нет),
`SPLICING_UNSUPPORTED_METHOD` (метод не поддержан выбранным типом входов).
Все ошибки должны попадать в `diagnostics.json`/манифест/лог; при
`status=error` артефакты не считаются валидными (exit code 1).

## 8. Валидационная фикстура и проверка

`tests/fixtures/splicing/` — детерминированная синтетическая фикстура:
6 образцов (2 условия × 3 реплики), 2 гена на разных цепях, 2 события
кассетного экзона, exon/transcript/junction counts, аннотация экзонов,
junctions и events. Для `G1` включение высокое в `control` и низкое в
`treated`; для `G2` — наоборот; PSI считается из junction counts с явным
`null` при нулевой сумме.

Валидатор `workflow/scripts/splicing_feasibility.py`:

- проверяет контракт таблиц, уникальность/полноту ID, согласованность
  аннотации (цепь, порядок экзонов, соседство junction-пар), версии ID,
  соответствие образцов, целочисленность counts, реплики/условия;
- вычисляет PSI, средние по условиям и `delta_psi = mean(treated) -
  mean(control)` по junction counts, пишет отчёт JSON и (опционально) TSV;
- на фикстуре возвращает `status=ok`, `n_errors=0`, `delta_psi` около `-0.667`
  для `EV1` и `+0.702` для `EV2` (см. `tests/test_feasibility_splicing.py`);
- на мутациях фикстуры (тесты) выдаёт соответствующие коды из таблицы 7.3:
  отсутствие junction counts/exon+transcript counts, отсутствие аннотации,
  несовпадение ID, version mismatch, дробные/NA counts, недостаток реплик,
  несовместимый GTF/структуру событий, нулевой знаменатель PSI и др.;
- не требует R/Quarto/сети и не меняет основной DAG.

## 9. Источники (официальные требования/документация)

- rMATS / rMATS-turbo: <https://github.com/Xinglab/rmats-turbo>;
  Shen et al., PNAS 2014, <https://doi.org/10.1073/pnas.1410429111>.
- SUPPA / SUPPA2: <https://github.com/comprna/SUPPA>;
  Trincado et al., Genome Biology 2018, <https://doi.org/10.1186/s13059-018-1417-1>.
- DEXSeq: <https://bioconductor.org/packages/release/bioc/html/DEXSeq.html>;
  Anders et al., Genome Research 2012, <https://doi.org/10.1101/gr.133744.111>.
- DRIMSeq: <https://bioconductor.org/packages/release/bioc/html/DRIMSeq.html>;
  Nowicka & Robinson, F1000Research 2016, <https://doi.org/10.12688/f1000research.8900.2>;
  stageR: <https://bioconductor.org/packages/release/bioc/html/stageR.html>.
- edgeR (`diffSplice`): <https://bioconductor.org/packages/release/bioc/html/edgeR.html>;
  User's Guide: <https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf>.
- leafcutter: <https://github.com/davidaknowles/leafcutter> и regtools:
  <https://github.com/griffithlab/regtools>;
  Li et al., Nature Genetics 2018, <https://doi.org/10.1038/s41588-017-0004-9>.
- MAJIQ: <https://majiq.biociphers.org/>;
  Vaquero-Garcia et al., eLife 2016, <https://doi.org/10.7554/eLife.11752>.
- Salmon: <https://github.com/COMBINE-lab/salmon>,
  <https://doi.org/10.1038/nmeth.4197>; kallisto:
  <https://github.com/pachterlab/kallisto>, <https://doi.org/10.1038/nbt.3519>.
- STAR: <https://github.com/alexdobin/STAR>,
  Dobin et al., Bioinformatics 2013, <https://doi.org/10.1093/bioinformatics/bts635>.
- Аннотации Ensembl/GENCODE: <https://www.ensembl.org/info/data/ftp/index.html>,
  <https://www.gencodegenes.org/>.

(Требования к флагам/форматам конкретных версий инструментов следует
сверять с зафиксированной версией окружения при старте прототипа.)

## 10. Go/No-Go решение

**Решение: NO-GO для ядра; GO (условный) для отдельного опционального
модуля-прототипа `splicing`.**

Обоснование NO-GO для ядра:

1. Текущий default workflow и цели `all`/`modern_de_all` построены на
   gene-level counts и R/Bioconductor-стеке; splicing требует других единиц
   наблюдения, другой аннотации и, как правило, отдельного окружения и
   существенно больших ресурсов (BAM/CPU/RAM/диск).
2. Встраивание в ядро нарушило бы контракты `counts`/`count_io.R`,
   `analysis_plan.py`, `check_results.py` и ожидания пользователей, которым
   splicing не нужен; риск скрытых fallback и ложной интерпретации
   gene-level результатов выше пользы.
3. В текущем кэше аннотации отсутствуют exon/transcript-таблицы и
   транскриптом; organism profiles с `ensembl.source: none`/неполным custom
   GTF не покрывают splicing.

Условия GO для отдельного модуля (все обязательны до production-статуса):

1. **Annotation contract**: расширить `annotation_resources.R` (или отдельный
   ресурсный шаг) извлечением exon/transcript-таблиц из того же GTF, что и
   gene-level `annotation.tsv`, с `release/sha256/strip_version` в
   `annotation.manifest.json`; для custom/plant/fungal профилей проверить
   наличие exon-строк и явно отклонять `ensembl.source: none` кодом
   `SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE`; при transcript-based методе —
   отдельный ресурс транскриптома с checksum (`SPLICING_NO_TRANSCRIPTOME`).
2. **Input contract**: поддержать минимум один явный тип входа
   (`junction_counts`/`exon_counts`/`transcript_counts`) с контрактом как в
   фикстуре; запретить fallback на gene-level counts; диагностика из
   раздела 7.3 обязательна в манифесте/логе.
3. **Method scope (первый прототип)**: реализовать один inferential-метод
   под доступный тип counts (предпочтительно DEXSeq или edgeR `diffSplice`
   для exon counts — минимум новых зависимостей; либо rMATS/leafcutter-путь
   при наличии BAM/junction pipeline) + уже описанный junction-PSI слой;
   выбор метода зафиксировать в manifest и docs. Дизайн с репликами,
   парными/блочными ковариатами и явным порогом ΔPSI/FDR; при n<2 на группу
   — только descriptive-статус, без p-value.
4. **Isolation**: отдельное conda-окружение (например
   `workflow/envs/rtrans-splicing.yaml`), отдельные правила/цель
   `splicing_all`, `steps.splicing: false` по умолчанию, `skip_reason`
   `disabled_by_config`, нулевое влияние на `all`/`modern_de_all`/существующие
   манифесты и тесты; `splicing.manifest.json` + `check_results.py` +
   `run_manifest.py` интеграция.
5. **Validation**: сохранить/расширить фикстуру и Python-тесты; добавить
   серверный прогон на человеке и минимум одном растении/грибе (реальные
   counts/аннотация, проверка RAM/времени, воспроизводимости checksum,
   `check_results.py --config`). Определить и задокументировать пороги
   фильтрации (минимальное покрытие junction/exon, число событий, FDR
   multiple testing, обработка нулевых знаменателей PSI).
6. **Документация/провенанс**: обновить `docs/architecture.md`,
   `docs/user_guide.md`, `docs/configuration_reference.md`,
   `docs/methods_and_limitations.md` и README (входы, outputs, ограничения,
   диагностика, ресурсы), описать несовместимые входы и запрет silent fallback.

До выполнения этих условий splicing остаётся **scoping-артефактом**:
фикстура + валидатор + эта записка; production-выводы не генерируются.
