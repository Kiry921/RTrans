# Localization (English default, Russian selectable)

Issue #50 introduces a shared locale/catalog mechanism for RTrans interactive
reports, dashboards, primary HTML/Quarto reports and CLI/report metadata.
English (`en`) is the default; Russian (`ru`) is a selectable translation.
Existing configurations that do not set a locale keep the English default.

## Selecting a locale

Locale resolution uses the first explicitly defined value:

1. `--locale <en|ru>` on CLI entry points (`dashboard.py`, `overview.py`,
   `gene_lookup.py`) or report-rule parameters;
2. `ui.locale` in `config/config.yaml`;
3. `reports.locale` in `config/config.yaml`;
4. top-level `locale` in `config/config.yaml`;
5. default `en`.

`dashboard.locale` and `overview.locale` are optional per-step overrides.
Values are normalized from BCP-47-like forms (for example `ru-RU` to `ru`);
unsupported values are rejected explicitly rather than silently falling back.

```yaml
# Example: Russian UI/reports
ui:
  locale: ru
```

## Central catalogs and helper modules

- Catalogs: `workflow/scripts/locales/en.json` and
  `workflow/scripts/locales/ru.json`. Each catalog records its `locale`,
  `version` (`locale_version` in report metadata) and flat `messages` map.
  Both catalogs must contain the same keys; `validate_catalogs()` enforces
  parity and rejects invalid key names.
- Python helper: `workflow/scripts/i18n.py` provides `normalize_locale`,
  `resolve_locale`, `t`/`R`, `locale_context`, `locale_metadata`,
  `localize_placeholders`, `format_number`, `format_int`, `format_date`,
  `format_datetime` and `format_percent`.
- R helper: `workflow/scripts/i18n.R` reads the same JSON catalogs and
  provides `rtrans_normalize_locale`, `rtrans_resolve_locale`, `rtrans_t`,
  `rtrans_locale_metadata`, `rtrans_format_number` and `rtrans_format_date`.
  It is sourced by `workflow/scripts/common.R`, so R report scripts and Quarto
  documents use the same translations.

HTML templates use offline generation-time placeholders (`__T_<key>__`,
`__TJ_<key>__`, `__TC_<key>__`, `__LOCALE__`, `__LOCALE_VERSION__`) that are
rendered into the page before writing. No network/CDN or external resource is
added to generated reports; `dashboard.html`, `index.html`,
`gene_lookup.html`, `annotation_coverage.html` and rendered Quarto HTML remain
self-contained offline documents.

## Localized reports and metadata

Localized surfaces include the dashboard template/generator, overview
template/generator, gene lookup template/status labels, annotation coverage
HTML report, de_comparison HTML caveat/empty state, gene-panel workbook
README help, model/summary Quarto reports, and table/column labels generated
by the Python report code.

Affected manifests and report metadata record:

- `locale`: canonical locale code (`en` or `ru`);
- `locale_version`: catalog version;
- `locale_catalog`: relative catalog path (`workflow/scripts/locales/<locale>.json`);
- `localization`: nested copy of the same metadata where structured payloads
  are used.

HTML outputs also expose `<html lang="...">`, a
`<meta name="rtrans-locale" content="...">` tag and a locale/version metadata
marker. Analytical values, counts, row ordering, NA handling and machine
TSV/JSON payload fields are not changed by localization; only display labels
and formatted display values vary by locale.

## Locale-safe display formatting

Machine-readable TSV/JSON payloads keep raw numeric values and ISO timestamps.
Display helpers format values deterministically:

- English: decimal point and comma thousands separator (`1,234.5`);
- Russian: decimal comma and non-breaking-space thousands separator
  (`1 234,5`, containing `U+00A0`); dates use `DD.MM.YYYY` while English uses
  `YYYY-MM-DD`;
- missing or non-finite values are rendered as explicit `NA` (never zero).

## Tests and validation

- Python unit/smoke tests: `tests/test_i18n.py` (catalog parity, locale
  resolution, formatting, config schema/validation, report params metadata,
  dashboard/overview/gene_lookup rendering in `en` and `ru`, offline checks
  and identical analytical counters).
- R tests: `tests/test_localization.R` (shared catalogs/helpers, formatting,
  annotation_coverage HTML and manifest metadata in `en` and `ru`).
- Static/schema checks: `python bin/check_static.py` and
  `python workflow/scripts/config_validation.py` validate locale values.
  Regenerate `docs/configuration_reference.md` after schema changes:
  `python bin/gen_config_reference.py`.

To add or change a message, update both `en.json` and `ru.json` with the same
key and run `python -m unittest discover -s tests -p "test_i18n.py" -v`. To add
a new locale, extend `SUPPORTED_LOCALES`/`CATALOG_FILES` in `i18n.py` and the
R helper locale lists, add a catalog with a matching key set, and update the
schema enums and validation.
