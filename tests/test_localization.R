#!/usr/bin/env Rscript
# Localization helper and R report rendering tests (issue #50).
# Covers shared en/ru catalogs, locale resolution, locale-safe display
# formatting and annotation_coverage HTML rendering in both locales.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_localization.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

for (pkg in c("data.table", "jsonlite", "yaml")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation_coverage.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
expect_error_pattern <- function(expr, pattern, msg) {
  err <- tryCatch({ force(expr); NULL }, error = function(e) e)
  assert_true(!is.null(err), paste("expected error:", msg))
  assert_true(grepl(pattern, conditionMessage(err), perl = TRUE),
              sprintf("error message mismatch (%s): got '%s'", msg, conditionMessage(err)))
}
has_cyrillic <- function(text) grepl("[\\x{0400}-\\x{04FF}]", text, perl = TRUE)

# ---- shared catalogs and helpers ----
assert_true(file.exists(file.path(root, "workflow", "scripts", "locales", "en.json")),
            "en catalog exists")
assert_true(file.exists(file.path(root, "workflow", "scripts", "locales", "ru.json")),
            "ru catalog exists")
en_cat <- rtrans_load_catalog("en")
ru_cat <- rtrans_load_catalog("ru")
assert_true(identical(as.character(en_cat$version), as.character(ru_cat$version)),
            "en/ru catalog versions match")
assert_true(setequal(names(en_cat$messages), names(ru_cat$messages)),
            "en/ru catalog keys match")
assert_true(!has_cyrillic(paste(unlist(en_cat$messages), collapse = " ")),
            "English catalog has no Cyrillic messages")
assert_true(has_cyrillic(paste(unlist(ru_cat$messages), collapse = " ")),
            "Russian catalog contains Cyrillic translations")

assert_true(identical(rtrans_normalize_locale(NULL), "en"), "default locale en")
assert_true(identical(rtrans_normalize_locale("ru-RU"), "ru"), "BCP47 locale normalized")
assert_true(identical(rtrans_resolve_locale(list(ui = list(locale = "ru"))), "ru"),
            "ui.locale resolved")
assert_true(identical(rtrans_resolve_locale(list(reports = list(locale = "ru"))), "ru"),
            "reports.locale resolved")
assert_true(identical(rtrans_resolve_locale(list(locale = "en"), "ru"), "ru"),
            "explicit locale wins")
expect_error_pattern(rtrans_normalize_locale("de"), "Unsupported locale", "invalid locale rejected")

assert_true(identical(rtrans_t("gl.search", locale = "en"), "Search genes"),
            "English message")
assert_true(grepl("Поиск", rtrans_t("gl.search", locale = "ru"), fixed = TRUE),
            "Russian message")
assert_true(grepl("Поиск", rtrans_t("gl.search", locale = "ru-RU"), fixed = TRUE),
            "Russian BCP47 message")
expect_error_pattern(rtrans_t("no.such.key", locale = "en"), "Unknown localization key",
                     "unknown key rejected")

meta <- rtrans_locale_metadata("ru")
assert_true(identical(meta$locale, "ru"), "metadata locale")
assert_true(nzchar(meta$locale_version), "metadata locale_version")
assert_true(identical(meta$locale_catalog, "workflow/scripts/locales/ru.json"),
            "metadata locale_catalog")

assert_true(identical(rtrans_format_number(1234.5, "en"), "1,234.5"),
            "en number formatting")
assert_true(identical(rtrans_format_number(1234.5, "ru"), "1\u00a0234,5"),
            "ru number formatting")
assert_true(identical(rtrans_format_number(NA_real_, "en"), "NA"),
            "missing number is NA, not zero")
assert_true(identical(rtrans_format_date("2026-12-30T12:00:00Z", "en"), "2026-12-30"),
            "en date formatting")
assert_true(identical(rtrans_format_date("2026-12-30T12:00:00Z", "ru"), "30.12.2026"),
            "ru date formatting")

assert_true(grepl("No rows", rtrans_t("dc.empty", "en"), fixed = TRUE),
            "de_comparison empty message en")
assert_true(grepl("Нет строк", rtrans_t("dc.empty", "ru"), fixed = TRUE),
            "de_comparison empty message ru")

# ---- annotation_coverage HTML rendering in both locales ----
cov <- data.frame(
  source = "go", collection = "go_bp", status = "ok", status_reason = "",
  n_terms = 10, genes_in_collection_total = 5,
  annotation_universe_covered_genes = 4, annotation_universe_genes = 5,
  genes_in_collection_matched_annotation = 4,
  input_genes_in_collection = 3, input_universe_genes = 4,
  set_size_min = 2, set_size_median = 3, set_size_max = 5,
  n_sets_before_filter = 4, n_sets_in_size_range = 3,
  size_filter_min = 15, size_filter_max = 500, n_sets_below_min = 1, n_sets_above_max = 0,
  duplicate_pairs = 0, ambiguous_terms = 0,
  resource_version = "v1", source_url = "https://example.org",
  stringsAsFactors = FALSE
)
ids <- data.frame(
  scope = "all", identifier = "gene_id", status = "ok",
  total = 5, unique = 5, present = 5, missing = 0, duplicate = 0, ambiguous = 0,
  matched = 4, unmatched = 1, denominator = 5, details = "",
  stringsAsFactors = FALSE
)
versions <- data.frame(
  resource = "go", kind = "collection", version = "v1", source = "cache",
  status = "ok", modified = "2026-01-01", bytes = 100,
  stringsAsFactors = FALSE
)
summary <- list(
  name = "Human", organism = "human", code = "hsa", kingdom = "eukaryota",
  cache_dir = "/tmp/cache", n_annotation_rows = 5, n_annotation_genes = 5,
  annotation_manifest = "2026-01-01T00:00:00Z",
  input_universe_genes = 4, input_universe_status = "ok",
  input_universe_source = "counts",
  min_set_size = 15, max_set_size = 500,
  generated = "2026-01-01T00:00:00Z", profile_gene_sets = list("go_bp")
)
html_en <- render_annotation_coverage_html(cov, ids, versions, summary, locale = "en")
html_ru <- render_annotation_coverage_html(cov, ids, versions, summary, locale = "ru")
assert_true(grepl('<html lang="en">', html_en, fixed = TRUE), "annotation coverage en lang")
assert_true(grepl('<html lang="ru">', html_ru, fixed = TRUE), "annotation coverage ru lang")
assert_true(grepl('name="rtrans-locale" content="en"', html_en, fixed = TRUE),
            "annotation coverage en meta")
assert_true(grepl('name="rtrans-locale-version"', html_ru, fixed = TRUE),
            "annotation coverage ru version meta")
assert_true(!has_cyrillic(html_en), "annotation coverage English output has no Cyrillic")
assert_true(has_cyrillic(html_ru), "annotation coverage Russian output has Cyrillic")
assert_true(grepl("80.0% (4 / 5)", html_en, fixed = TRUE) &&
              grepl("80.0% (4 / 5)", html_ru, fixed = TRUE),
            "analytical coverage fractions identical in both locales")
assert_true(grepl("Покрытие аннотаций", html_ru, fixed = TRUE),
            "Russian annotation coverage heading")

# ---- explicit locale/version recording in manifests ----
td <- tempfile("rtrans_loc_test_")
dir.create(td, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(td, recursive = TRUE), add = TRUE)
result <- list(
  coverage = cov, identifiers = ids, versions = versions, summary = summary
)
out_en <- write_annotation_coverage_outputs(result, file.path(td, "en"),
                                            root = root, locale = "en")
out_ru <- write_annotation_coverage_outputs(result, file.path(td, "ru"),
                                            root = root, locale = "ru")
mf_en <- jsonlite::fromJSON(out_en$manifest, simplifyVector = FALSE)
mf_ru <- jsonlite::fromJSON(out_ru$manifest, simplifyVector = FALSE)
assert_true(identical(as.character(mf_en$locale), "en"), "manifest en locale")
assert_true(identical(as.character(mf_ru$locale), "ru"), "manifest ru locale")
assert_true(nzchar(as.character(mf_ru$locale_version)), "manifest ru locale_version")
assert_true(identical(as.character(mf_ru$locale_catalog),
                      "workflow/scripts/locales/ru.json"), "manifest ru locale_catalog")

cat("OK: localization tests passed (en default, ru selectable)\n")
