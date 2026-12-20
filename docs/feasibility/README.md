# Feasibility / scoping notes (P3)

Материалы scoping-этапа для расширений, выходящих за рамки gene-level
single-assay RNA-seq workflow. Ни один из документов не меняет основной DAG,
`all`/`modern_de_all`, конфиг-схему или существующие манифесты.

**Статус: feasibility-only — это не шаги пайплайна** (нет Snakemake-правил,
флагов `steps.*`, блоков config-схемы и R-кода). Англоязычная сводка методов,
статусов и ограничений: [methods_and_limitations.md](../methods_and_limitations.md);
обзор документации: [README](../../README.md) и
[user_guide.md](../user_guide.md).

| Issue | Документ | Артефакты | Решение |
| --- | --- | --- | --- |
| #25 «Assess alternative splicing analysis as an optional module» | [`alternative_splicing.md`](alternative_splicing.md) | `tests/fixtures/splicing/`, `workflow/scripts/splicing_feasibility.py`, `tests/test_feasibility_splicing.py` | **NO-GO для ядра; GO (условный) для отдельного опционального модуля `splicing`** после расширения exon/transcript-аннотации, отдельного окружения и серверной валидации |
| #26 «Evaluate multi-omics integration and sample alignment» | [`multi_omics.md`](multi_omics.md) | `tests/fixtures/multi_omics/`, `workflow/scripts/multi_omics_feasibility.py`, `tests/test_feasibility_multi_omics.py` | **NO-GO для ядра; GO (условный) для отдельного опционального прототипа `multi_omics`** после утверждения реестра образцов, провенанса и ограниченного метода интеграции |

Проверка артефактов локально (без R/Quarto/сети):

```bash
python workflow/scripts/splicing_feasibility.py --input-dir tests/fixtures/splicing
python workflow/scripts/multi_omics_feasibility.py --input-dir tests/fixtures/multi_omics
python -m unittest discover -s tests -p "test_feasibility_*.py" -v
```

Оба валидатора — standalone Python-скрипты (stdlib), печатают JSON-отчёт в
stdout, возвращают ненулевой код при `status="error"` и поддерживают
`--report`/`--list-diagnostics` (у splicing дополнительно `--psi-tsv`).
