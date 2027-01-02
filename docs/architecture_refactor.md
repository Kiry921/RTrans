# Architecture refactor: cohesive modules, cache adapter and ratchets (#57)

Related documents: [Detailed architecture journal](architecture.md) ~
[Developer architecture](developer_architecture.md) ~
[Cache management](cache_management.md) ~
[CLI reference](cli.md)

This page documents the package decomposition completed for issue #57. The
goal was to break up the remaining Python monoliths without changing any
CLI/JSON/TSV/XLSX/manifest contract, remove duplicated cache/helper logic and
extend the static/typing/coverage ratchets to the extracted code. Legacy
module paths stay importable and executable as compatibility shims.

## Design principles

- **Contracts first.** Public module paths (`bin/rtrans.py`,
  `workflow/scripts/compare_runs.py`, `workflow/scripts/publication.py`,
  `workflow/scripts/de_excel.py`, `workflow/scripts/power_analysis.py`),
  command names, exit codes, JSON/TSV schemas and manifest writers are
  unchanged. Characterization tests continue to pass without relaxation.
- **One canonical cache lifecycle.** `workflow/scripts/rtrans_core/cache.py`
  remains the only implementation of scan/inspect/prune/lock handling.
  `workflow/scripts/rtrans_core/cache_adapter.py` provides the historical
  `rtrans cache` view on top of it; no duplicate cache scanner is kept in
  `bin/rtrans.py`.
- **Backward-compatible shims are intentional and documented.** A shim
  contains no analysis logic; it only preserves the old module entry point and
  re-exports historical names (including private helpers used by tests).
- **No silent behavior changes.** Where the legacy read-only cache view differs
  from the canonical lifecycle semantics, the adapter makes the mapping
  explicit (see below) and parity tests assert both CLIs agree on the core
  verdicts.

## New package map

| Package / module | Responsibility | Former monolith |
| --- | --- | --- |
| `workflow/scripts/rtrans_cli/common.py` | shared CLI constants, config YAML merge, error/JSON helpers | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/init.py` | `rtrans init` minimal project scaffolding with shared validation (issue #94) and Excel template/import CLI wiring (issue #95) | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/excel_project.py` | optional Excel project template and importer with cell-level diagnostics (issue #95; lazy optional `openpyxl`, canonical YAML/TSV source of truth) | new module |
| `workflow/scripts/rtrans_cli/validate.py` | `rtrans validate` wrapper | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/doctor.py` | read-only `rtrans doctor` preflight (#96) | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/plan.py` | `rtrans plan` wrapper | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/run.py` | primary `rtrans run` entrypoint (#98): default `all` target, `--project DIR`, resolved context, safe Snakemake list-based pass-through and failure hints | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/cache.py` | `rtrans cache list/info/prune` via cache adapter | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/status.py` | read-only results/plan/counts/run summary | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/report.py` | `check_results`/`check_run` report wrapper | `bin/rtrans.py` |
| `workflow/scripts/rtrans_cli/dispatch.py` | top-level parser and command dispatch | `bin/rtrans.py` |
| `workflow/scripts/compare_runs_lib/constants.py` | comparison/schema constants and method specs | `compare_runs.py` |
| `workflow/scripts/compare_runs_lib/errors.py` | `CompareError`, `TableError` | `compare_runs.py` |
| `workflow/scripts/compare_runs_lib/serialization.py` | atomic JSON/TSV/text IO and scalar helpers | `compare_runs.py` |
| `workflow/scripts/compare_runs_lib/diff.py` | generic JSON deep-diff | `compare_runs.py` |
| `workflow/scripts/compare_runs_lib/stats.py` | Pearson/Spearman and tolerance helpers | `compare_runs.py` |
| `workflow/scripts/compare_runs_lib/html.py` | standalone offline HTML report rendering | `compare_runs.py` |
| `workflow/scripts/compare_runs_lib/exports.py` | TSV row builders and export writers | `compare_runs.py` |
| `workflow/scripts/compare_runs_lib/cli.py` | `rtrans compare` parser/entry point | `compare_runs.py` |
| `workflow/scripts/publication_lib/citations.py` | citations and method package metadata | `publication.py` |
| `workflow/scripts/publication_lib/constants.py` | publication step constants | `publication.py` |
| `workflow/scripts/publication_lib/helpers.py` | normalization, atomic writers, lock helpers | `publication.py` |
| `workflow/scripts/publication_lib/facts.py` | fact collection from active manifests/config/plan | `publication.py` |
| `workflow/scripts/publication_lib/software.py` | software-version lookup and BibTeX | `publication.py` |
| `workflow/scripts/publication_lib/tables.py` | supplementary tables | `publication.py` |
| `workflow/scripts/publication_lib/cli.py` | publication CLI entry point | `publication.py` |
| `workflow/scripts/de_excel_lib/constants.py` | workbook constants and policy strings | `de_excel.py` |
| `workflow/scripts/de_excel_lib/helpers.py` | parsing/IO helpers delegating to `rtrans_core` | `de_excel.py` |
| `workflow/scripts/de_excel_lib/configuration.py` | config/options and manifest validation | `de_excel.py` |
| `workflow/scripts/de_excel_lib/tables.py` | DE/CPM table parsing and significance helpers | `de_excel.py` |
| `workflow/scripts/de_excel_lib/analysis.py` | per-model analysis aggregation | `de_excel.py` |
| `workflow/scripts/de_excel_lib/workbook.py` | xlsxwriter per-model and joint workbooks | `de_excel.py` |
| `workflow/scripts/de_excel_lib/cli.py` | step runners and CLI entry point | `de_excel.py` |
| `workflow/scripts/power_analysis_lib/constants.py` | power-analysis constants and metadata | `power_analysis.py` |
| `workflow/scripts/power_analysis_lib/models.py` | errors and parameter/pilot dataclasses | `power_analysis.py` |
| `workflow/scripts/power_analysis_lib/params.py` | pilot loading and parameter resolution | `power_analysis.py` |
| `workflow/scripts/power_analysis_lib/stats.py` | NB2 simulation, exact draws and power search | `power_analysis.py` |
| `workflow/scripts/power_analysis_lib/report.py` | assumptions, Markdown/TSV report and manifest | `power_analysis.py` |
| `workflow/scripts/power_analysis_lib/cli.py` | config merge, parser and CLI entry point | `power_analysis.py` |
| `workflow/scripts/rtrans_core/cache_adapter.py` | legacy `rtrans cache` JSON/text views over canonical cache core | `bin/rtrans.py` cache section |

### Module line counts after decomposition

| Module | Role | Approximate lines |
| --- | --- | --- |
| `bin/rtrans.py` | executable entry point + re-export shim | 116 |
| `workflow/scripts/compare_runs.py` | comparison engine + re-export shim | 2948 |
| `workflow/scripts/publication.py` | methods content/writer + re-export shim | 872 |
| `workflow/scripts/de_excel.py` | executable/re-export shim | 121 |
| `workflow/scripts/power_analysis.py` | executable/re-export shim | 125 |
| `workflow/scripts/rtrans_cli/` | modular rtrans CLI | 10 modules |
| `workflow/scripts/compare_runs_lib/` | comparison helpers/render/export/CLI | 9 modules |
| `workflow/scripts/publication_lib/` | publication helpers/facts/software/tables/CLI | 8 modules |
| `workflow/scripts/de_excel_lib/` | de_excel config/tables/analysis/workbook/CLI | 8 modules |
| `workflow/scripts/power_analysis_lib/` | power params/stats/report/CLI | 7 modules |

`compare_runs.py` still holds the domain comparison engine (`compare_*`,
`run_comparison`, artifact verification) because it is the second largest
cohesive unit after extracting rendering/export/CLI/diff/stats. Further
splitting of `compare_effects` tables and `publication_lib/facts.py::collect_facts`
is tracked as a follow-up rather than mixed into this contract-preserving
change. `dashboard.py`, `gene_lookup.py` and `overview.py` were intentionally
left untouched because issues #50/#52 modify them; they keep their own
module-local helpers for now.

## Cache adapter and CLI parity (#35/#57)

- `rtrans_core.cache` owns `scan_cache`, `inspect_cache_entry`,
  `verify_matrix_checksum`, `prune_cache` and `summarize_cache_usage`.
- `rtrans_core.hashing` now exposes generic `hash_file(path, algorithm)` and
  `hash_bytes`; cache checksums support the manifest's `sha256` and `md5`
  algorithms explicitly.
- `rtrans_core.cache_adapter` provides `resolve_counts_cache_dir`,
  `manifest_summary`, `entry_info`, `scan_counts_cache` and
  `entry_info_from_cache`. It reuses canonical scan metadata (bytes, hidden
  staging dirs, lock markers) and only maps the legacy output shape:
  * statuses `ok` / `invalid` / `incomplete` / `hidden` / `unexpected_file`;
  * stray files at the cache root are listed as `unexpected_file` (the
    canonical scanner ignores non-directories);
  * every dot-prefixed directory is treated as `hidden` (canonical scanner
    recognises `.tmp-`, `.invalid-`, `.prune-`);
  * a legacy manifest with omitted `kind` is still accepted by the read-only
    view while the canonical reader requires explicit `rtrans_counts_cache`;
  * an entry with a manifest but missing `matrix.rds` is reported as `invalid`
    by the legacy view, while canonical scan calls it `incomplete`.
- `rtrans cache list`/`info` keep their JSON envelopes and text output;
  `info --no-verify` skips hashing. `rtrans cache prune` was added as an
  explicit lifecycle command with the same options/exit codes/JSON result as
  `bin/rtrans-cache.py prune` (dry-run by default, exit 2 for invalid policy,
  exit 1 for deletion status `error`).
- `RTRANS_COUNTS_CACHE_DIR` resolution is centralized in
  `resolve_counts_cache_dir` (`--cache-dir` > env > `<root>/resources/cache/counts`).
- `tests/test_cache_parity.py` runs both CLIs against the same fixture and
  checks list totals/statuses/bytes, sha256 + md5 checksum verification,
  `--no-verify`, invalid/incomplete entries, live and stale `.in-use-*` locks,
  dry-run/apply prune decisions and env override parity.

## Shared helper consolidation

- Cache scan/inspect/prune/manifest projections exist once (core + adapter).
- `rtrans_core.io.clean_directory` replaces local clean-output-directory
  duplicates in `de_excel`; `rtrans_core.numbers` parsing backs `de_excel`
  `parse_number`; `rtrans_core.io.default_tsv_value` backs comparison TSV
  serialization; publication/de_excel/compare helpers delegate hashing, atomic
  writes, strict TSV and lock parsing to `rtrans_core`.
- Intentional compatibility shims: `bin/rtrans.py`, `publication.py`,
  `de_excel.py`, `power_analysis.py` and the import/reexport surface of
  `compare_runs.py`. They re-export historical names (including underscore
  helpers consumed by characterization tests) and preserve direct
  `python <module>.py` execution for rules.
- Remaining duplicated helpers in `dashboard.py`, `gene_lookup.py`,
  `overview.py` and other untouched scripts are left for the issues that
  refactor those modules.

## Ratchet policy updates

- **Mypy allow-list (`pyproject.toml`):** adds
  `workflow/scripts/rtrans_core/cache_adapter.py`, `bin/rtrans.py`, the
  `workflow/scripts/rtrans_cli/` package (including
  `excel_project.py` for the optional Excel front-end, issue #95), the new
  `*_lib` packages and the updated shims `compare_runs.py`, `publication.py`,
  `de_excel.py`, `power_analysis.py`. `python -m mypy` passes for the complete
  allow-list.
- **Ruff format guard (`.github/workflows/ci.yml` and
  `tests/test_static_analysis.py`):** includes the new packages (including
  `workflow/scripts/rtrans_cli/excel_project.py` and
  `tests/test_rtrans_excel_import.py`), shims, `bin/rtrans.py` and
  `tests/test_cache_parity.py`. `ruff check .` remains repo-wide; large legacy
  modules not decomposed remain advisory for format.
- **Coverage ratchet (`.github/workflows/ci.yml`):** `coverage report
  --include=...` now covers `rtrans_core/*.py`, `rtrans_cli/*.py`,
  `compare_runs_lib/*.py`, `publication_lib/*.py`, `de_excel_lib/*.py`,
  `power_analysis_lib/*.py` and `bin/rtrans.py` in addition to the existing
  core modules, with `--fail-under=70` retained (combined actual coverage
  remains above the threshold; static policy tests assert the include globs).
- `bin/check_static.py` and JSON-schema/YAML duplicate-key validation are
  unchanged; new modules do not alter configuration schemas.

## Verification commands

```bash
python -m unittest discover -s tests -p "test_cache_parity.py" -v
python -m unittest discover -s tests -p "test_rtrans_cli.py" -v
python -m unittest discover -s tests -p "test_rtrans_init.py" -v
python -m unittest discover -s tests -p "test_rtrans_excel_import.py" -v
python -m unittest discover -s tests -p "test_cache_admin.py" -v
python -m unittest discover -s tests -p "test_static_analysis.py" -v
python -m mypy
python -m ruff check .
python bin/check_static.py
```

R integration tests are unchanged and still require R/Rscript on the server or
CI (`tests/test_modern_de.R`, `tests/test_count_cache.R`, etc.).
