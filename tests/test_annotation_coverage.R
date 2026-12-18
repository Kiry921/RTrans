#!/usr/bin/env Rscript
# Unit/integration tests for workflow/scripts/annotation_coverage.R and
# step_annotation_coverage.R output helpers.
# Covers: partial mappings, duplicate/ambiguous identifiers, an empty
# collection, unavailable/skipped/failed sources (NA not zero), InterPro-only
# custom genome statuses, input-universe denominators, set-size filter, resource
# versions, TSV/HTML export and manifest generation. No network required.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_annotation_coverage.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("R test dependency is not installed: data.table")
}
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R test dependency is not installed: jsonlite")
}
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation_coverage.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_equal_num <- function(actual, expected, msg, tol = 1e-9) {
  if (length(actual) != 1L || is.na(actual) || !is.finite(actual) ||
      abs(actual - expected) > tol) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s",
                 msg, as.character(expected), paste(as.character(actual), collapse = ",")),
         call. = FALSE)
  }
}
assert_true_num <- function(actual, expected, msg) {
  if (is.na(actual) || actual != expected) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s", msg, expected, actual),
         call. = FALSE)
  }
}
assert_na <- function(actual, msg) {
  if (!(length(actual) == 1L && is.na(actual))) {
    stop(sprintf("ASSERTION FAILED: %s | expected NA, got %s",
                 msg, paste(as.character(actual), collapse = ",")), call. = FALSE)
  }
}

work <- tempfile("rtrans_annotation_coverage_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

write_sets <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(df, path, sep = "\t", compress = "gzip")
}

# ---- fixture: partial mapping, duplicates, ambiguous symbols/terms, empty ----
cache <- file.path(work, "resources", "annotation_cache", "cus")
sets_dir <- file.path(cache, "sets")
raw_dir <- file.path(work, "resources", "annotation_cache", "_raw")
dir.create(sets_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

ann <- data.frame(
  gene_id = c("G1", "G2", "G2", "G3", "G4", "G5"),
  symbol = c("alpha", "beta", "beta", "Beta", NA, "gamma"),
  description = c("desc1", "desc2", "desc2", "desc3", NA, "desc5"),
  biotype = c("protein_coding", "protein_coding", "protein_coding",
              "protein_coding", NA, "protein_coding"),
  entrez = c("1", "2", "2", "2", NA, "5"),
  stringsAsFactors = FALSE
)
data.table::fwrite(ann, file.path(cache, "annotation.tsv"), sep = "\t", na = "NA")

go_bp <- data.frame(
  term_id = c("GO:0001", "GO:0001", "GO:0001", "GO:0001", "GO:0002", "GO:0002", "GO:0003"),
  term_name = c("bp term 1", "bp term 1", "bp term 1", "bp term 1",
                "bp term 2", "bp term 2 alt", "bp term 3"),
  namespace = rep("BP", 7),
  gene_id = c("G1", "G2", "G9", "G1", "G3", "G4", "G4"),
  stringsAsFactors = FALSE
)
write_sets(go_bp, file.path(sets_dir, "go_bp.tsv.gz"))

# present but empty collection
go_mf_empty <- data.frame(term_id = character(), term_name = character(),
                          namespace = character(), gene_id = character(),
                          stringsAsFactors = FALSE)
write_sets(go_mf_empty, file.path(sets_dir, "go_mf.tsv.gz"))

interpro <- data.frame(
  term_id = c("IPR1", "IPR1", "IPR2", "IPR2", "IPR3"),
  term_name = c("IPR1", "IPR1", "IPR2", "IPR2", "IPR3"),
  namespace = rep("interpro", 5),
  gene_id = c("G1", "G5", "G4", "G5", "G1"),
  stringsAsFactors = FALSE
)
write_sets(interpro, file.path(sets_dir, "interpro.tsv.gz"))

profile <- list(
  profile_key = "custom", code = "cus", name = "Custom test organism",
  kingdom = "custom", legacy = FALSE,
  gene_sets = list("go_bp", "go_mf", "go_cc", "kegg", "interpro"),
  ensembl = list(source = "custom", local_path = "/tmp/custom.gtf"),
  kegg = list(code = "cus", mode = "rest"),
  wikipathways = "Custom_test"
)
jsonlite::write_json(profile, file.path(cache, "organism_profile.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")

manifest <- list(
  step = "annotation_resources", organism = "custom", code = "cus",
  created = "2026-01-01T00:00:00+0000",
  gene_sets = list("go_bp", "go_mf", "go_cc", "kegg", "interpro"),
  collections = list(
    go_bp = list(status = "ok (GO)", sources = list("test GO source"), source_url = "https://example.org/go"),
    go_mf = list(status = "ok (GO)"),
    go_cc = list(status = "skipped (no GO annotations matched genes)"),
    kegg = list(status = "failed (network timeout)"),
    interpro = list(status = "ok (InterPro descriptions)", source_url = "https://example.org/interpro")
  )
)
jsonlite::write_json(manifest, file.path(cache, "annotation.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
writeLines("source\tvalue\ntest\t1", file.path(raw_dir, "test_source.tsv"))

input_file <- file.path(work, "input_universe.tsv")
writeLines(c("gene_id", "G1", "G2", "G4", "G9", "G1", "G10"), input_file)
input_ids <- read_universe_ids_file(input_file)
assert_true(identical(as.character(input_ids), c("G1", "G2", "G4", "G9", "G1", "G10")),
            "explicit input universe TSV read")

res <- compute_annotation_coverage(
  cache_dir = cache, org = profile, manifest = manifest, root = root,
  raw_dir = raw_dir, input_ids = input_ids,
  input_status = "ok (explicit --input-universe)", input_source = input_file,
  min_set_size = 2L, max_set_size = 5L
)
cov <- res$coverage
ids <- res$identifiers
ver <- res$versions
assert_true(all(COVERAGE_COLUMNS %in% names(cov)), "coverage table has declared columns")
assert_true(all(IDENTIFIER_COLUMNS %in% names(ids)), "identifier table has declared columns")
assert_true(all(VERSION_COLUMNS %in% names(ver)), "version table has declared columns")
row_for <- function(coll) cov[cov$collection == coll, , drop = FALSE]
id_row <- function(scope, ident) {
  ids[ids$scope == scope & ids$identifier == ident, , drop = FALSE]
}

# partial mapping + duplicate pairs + ambiguous term names
gb <- row_for("go_bp")
assert_true(nrow(gb) == 1L, "go_bp row present")
assert_true(grepl("partial mapping", gb$status, fixed = TRUE), "partial mapping status recorded")
assert_true_num(gb$annotation_universe_genes, 5L, "annotation universe denominator")
assert_true_num(gb$annotation_universe_covered_genes, 4L, "GO BP covers 4 annotation genes")
assert_equal_num(gb$coverage_annotation_universe, 0.8, "GO BP annotation coverage fraction")
assert_true_num(gb$genes_in_collection_total, 5L, "GO BP unique collection genes")
assert_true_num(gb$genes_in_collection_missing_annotation, 1L, "GO BP missing gene IDs")
assert_equal_num(gb$collection_mapping_fraction, 0.8, "GO BP collection mapping fraction")
assert_true_num(gb$n_terms, 3L, "GO BP terms")
assert_true_num(gb$n_pairs, 7L, "GO BP raw pairs")
assert_true_num(gb$valid_pairs, 6L, "GO BP unique pairs")
assert_true_num(gb$duplicate_pairs, 1L, "GO BP duplicate pairs")
assert_true_num(gb$ambiguous_terms, 1L, "GO BP ambiguous term mapping")
assert_true_num(gb$input_universe_genes, 5L, "input universe denominator")
assert_true_num(gb$input_genes_matched_annotation, 3L, "input genes matched annotation")
assert_true_num(gb$input_genes_in_collection, 4L, "input genes covered by GO BP")
assert_equal_num(gb$coverage_input_universe, 0.8, "input universe coverage by GO BP")
assert_true_num(gb$n_sets_before_filter, 3L, "GO BP sets before filter")
assert_true_num(gb$n_sets_below_min, 2L, "GO BP sets below min size")
assert_true_num(gb$n_sets_in_size_range, 1L, "GO BP sets inside size filter")
assert_true_num(gb$n_sets_above_max, 0L, "GO BP sets above max size")
assert_true_num(gb$set_size_min, 1L, "GO BP min set size")
assert_true_num(gb$set_size_median, 1L, "GO BP median set size")
assert_true_num(gb$set_size_max, 3L, "GO BP max set size")
assert_true(identical(gb$set_size_universe, "input_universe"), "set size universe is input universe")
assert_true(identical(gb$source_url, "https://example.org/go"), "source URL taken from manifest")
assert_true(!is.na(gb$resource_version), "resource version recorded for set file")

# empty collection: explicit status, real zero counts, no division by zero
gm <- row_for("go_mf")
assert_true(identical(gm$status, "empty collection (0 pairs)"), "empty collection status")
assert_true_num(gm$n_terms, 0L, "empty collection terms")
assert_true_num(gm$n_pairs, 0L, "empty collection pairs")
assert_true_num(gm$genes_in_collection_total, 0L, "empty collection genes")
assert_equal_num(gm$coverage_annotation_universe, 0, "empty collection annotation coverage zero with positive denominator")
assert_equal_num(gm$coverage_input_universe, 0, "empty collection input coverage zero with positive denominator")
assert_true_num(gm$n_sets_before_filter, 0L, "empty collection sets before filter")
assert_na(gm$set_size_min, "empty collection set size min is NA (not zero)")

# skipped/failed sources are explicit and NA (never zero counts)
gc <- row_for("go_cc")
assert_true(identical(gc$status, "skipped (no GO annotations matched genes)"), "skipped GO CC status preserved")
assert_na(gc$n_terms, "skipped GO CC terms are NA")
assert_na(gc$coverage_annotation_universe, "skipped GO CC coverage is NA")
assert_true_num(gc$annotation_universe_genes, 5L, "skipped GO CC still reports denominator")
assert_na(gc$genes_in_collection_total, "skipped GO CC collection genes NA")

kg <- row_for("kegg")
assert_true(identical(kg$status, "failed (network timeout)"), "failed KEGG status preserved")
assert_na(kg$n_terms, "failed KEGG terms are NA")
assert_na(kg$n_pairs, "failed KEGG pairs are NA")
assert_na(kg$coverage_input_universe, "failed KEGG coverage NA")

ipr <- row_for("interpro")
assert_true(identical(ipr$status, "ok"), "InterPro ok status")
assert_true_num(ipr$n_terms, 3L, "InterPro terms")
assert_true_num(ipr$genes_in_collection_total, 3L, "InterPro unique genes")
assert_true_num(ipr$annotation_universe_covered_genes, 3L, "InterPro covers 3 annotation genes")
assert_equal_num(ipr$coverage_annotation_universe, 0.6, "InterPro annotation coverage")
assert_true_num(ipr$input_genes_in_collection, 2L, "InterPro input genes in collection")
assert_equal_num(ipr$coverage_input_universe, 0.4, "InterPro input coverage")

# identifier mapping metrics
gid <- id_row("annotation", "gene_id")
assert_true_num(gid$total, 6L, "annotation rows total")
assert_true_num(gid$unique, 5L, "unique annotation gene IDs")
assert_true_num(gid$duplicate, 1L, "duplicate annotation gene_id row")
assert_true_num(gid$ambiguous, 0L, "no ambiguous normalized gene IDs")
sym <- id_row("annotation", "symbol")
assert_true_num(sym$present, 4L, "genes with symbol")
assert_true_num(sym$missing, 1L, "genes missing symbol")
assert_true_num(sym$ambiguous, 1L, "ambiguous normalized symbols (beta/Beta)")
ent <- id_row("annotation", "entrez")
assert_true_num(ent$duplicate, 1L, "duplicate entrez value")
assert_true_num(ent$ambiguous, 1L, "ambiguous entrez mapping")
iu <- id_row("input_universe", "gene_id")
assert_true(identical(iu$status, "measured"), "input universe measured")
assert_true_num(iu$total, 6L, "input raw rows")
assert_true_num(iu$unique, 5L, "input unique IDs")
assert_true_num(iu$duplicate, 1L, "duplicate input ID")
assert_true_num(iu$matched, 3L, "input exact matched IDs")
assert_true_num(iu$missing, 2L, "input missing/unaligned IDs")
assert_equal_num(iu$fraction, 0.6, "input matched fraction with denominator unique")
coll_id <- id_row("collection", "go_bp")
assert_true_num(coll_id$matched, 4L, "collection identifier row matched")
assert_true_num(coll_id$missing, 1L, "collection identifier row missing")
coll_unavail <- id_row("collection", "kegg")
assert_true(identical(coll_unavail$status, "failed (network timeout)"), "unavailable collection identifier status")
assert_na(coll_unavail$total, "unavailable collection identifier total is NA")

# resource versions
raw_row <- ver[ver$kind == "raw_download" & grepl("test_source.tsv", ver$resource, fixed = TRUE), , drop = FALSE]
assert_true(nrow(raw_row) == 1L && identical(raw_row$status, "ok (cached raw file)"),
            "raw source version/cache recorded")
assert_true(!is.na(raw_row$version) && raw_row$bytes > 0, "raw source version metadata present")
dt_row <- ver[ver$resource == "data.table" & ver$kind == "package", , drop = FALSE]
assert_true(nrow(dt_row) == 1L, "data.table package row present")
assert_true(identical(dt_row$status, "installed") && !is.na(dt_row$version),
            "installed package version recorded")
manifest_rows <- ver[ver$kind == "collection_manifest" & ver$resource == "collection:kegg", , drop = FALSE]
assert_true(nrow(manifest_rows) == 1L && identical(manifest_rows$status, "failed (network timeout)"),
            "manifest collection status in versions table")

# TSV / HTML / manifest export
out_dir <- file.path(work, "out")
out <- write_annotation_coverage_outputs(res, out_dir, root = root)
assert_true(file.exists(out$table) && file.exists(out$identifiers) &&
              file.exists(out$versions) && file.exists(out$html) &&
              file.exists(out$manifest), "all output files written")
cov_back <- data.table::fread(out$table, data.table = FALSE, na.strings = "NA")
assert_true(nrow(cov_back) == nrow(cov), "TSV round-trip rows")
assert_true(is.na(cov_back$n_terms[cov_back$collection == "kegg"][1]),
            "unavailable source has NA (not 0) in exported TSV")
assert_true(is.na(cov_back$n_terms[cov_back$collection == "go_cc"][1]),
            "empty collection exported with NA status metrics where unavailable")
html <- paste(readLines(out$html, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
assert_true(grepl("80.0% (4 / 5)", html, fixed = TRUE),
            "HTML shows coverage fraction with denominator")
assert_true(grepl("failed (network timeout)", html, fixed = TRUE),
            "HTML contains unavailable source reason")
assert_true(grepl("empty collection (0 pairs)", html, fixed = TRUE),
            "HTML contains empty collection status")
assert_true(!grepl("NaN", html, fixed = TRUE) && !grepl("Inf", html, fixed = TRUE),
            "HTML contains no NaN/Inf")
assert_true(!grepl("NaN", paste(readLines(out$table, warn = FALSE), collapse = "\n"), fixed = TRUE),
            "TSV contains no NaN")
mf <- jsonlite::fromJSON(out$manifest, simplifyVector = FALSE)
assert_true(identical(mf$step, "annotation_coverage"), "manifest step recorded")
assert_true(all(c("annotation_coverage.tsv", "identifier_mapping.tsv",
                  "resource_versions.tsv", "annotation_coverage.html") %in% unlist(mf$files)),
            "manifest lists all outputs")
assert_true(length(mf$file_sizes) >= 4L, "manifest records file sizes")

# ---- custom InterPro-only genome: GO/KEGG unavailable with reason, not zero ----
custom_cache <- file.path(work, "resources", "annotation_cache", "cus2")
dir.create(file.path(custom_cache, "sets"), recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(data.frame(
  gene_id = c("C1", "C2"), symbol = c("s1", NA), description = c("InterPro: IPR1", "IPR2"),
  biotype = c(NA, NA), entrez = c(NA, NA), stringsAsFactors = FALSE
), file.path(custom_cache, "annotation.tsv"), sep = "\t", na = "NA")
write_sets(data.frame(term_id = c("IPR1", "IPR2"), term_name = c("IPR1", "IPR2"),
                      namespace = c("interpro", "interpro"), gene_id = c("C1", "C2"),
                      stringsAsFactors = FALSE),
           file.path(custom_cache, "sets", "interpro.tsv.gz"))
custom_profile <- list(profile_key = "custom", code = "cus2", name = "InterPro-only custom",
                       kingdom = "custom", legacy = FALSE, gene_sets = list("interpro"),
                       ensembl = list(source = "custom", local_path = "/tmp/custom2.gtf"))
jsonlite::write_json(custom_profile, file.path(custom_cache, "organism_profile.json"),
                     auto_unbox = TRUE, pretty = TRUE)
custom_manifest <- list(step = "annotation_resources", organism = "custom", code = "cus2",
                        collections = list(
                          interpro = list(status = "ok (InterPro descriptions)"),
                          go_bp = list(status = "skipped (no GO source configured/available)"),
                          go_cc = list(status = "skipped (no GO source configured/available)"),
                          go_mf = list(status = "skipped (no GO source configured/available)"),
                          kegg = list(status = "skipped (no KEGG source for organism)"),
                          mapman = list(status = "ok (PLAZA MapMan)")  # manifest ok but file missing
                        ))
jsonlite::write_json(custom_manifest, file.path(custom_cache, "annotation.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE)
res2 <- compute_annotation_coverage(
  cache_dir = custom_cache, org = custom_profile, manifest = custom_manifest,
  root = root, raw_dir = file.path(work, "empty_raw"),
  input_ids = NULL, input_status = "not provided",
  min_set_size = 15L, max_set_size = 500L
)
cov2 <- res2$coverage
c2 <- function(coll) cov2[cov2$collection == coll, , drop = FALSE]
assert_true(identical(c2("interpro")$status, "ok"), "InterPro-only custom genome InterPro ok")
assert_true(grepl("skipped", c2("go_bp")$status, fixed = TRUE), "custom GO unavailable status preserved")
assert_na(c2("kegg")$n_terms, "custom KEGG terms NA not zero")
assert_na(c2("kegg")$coverage_annotation_universe, "custom KEGG coverage NA")
assert_true_num(c2("kegg")$annotation_universe_genes, 2L, "custom KEGG retains denominator")
assert_true(grepl("manifest reports ok but set file is missing", c2("mapman")$status, fixed = TRUE),
            "manifest ok + missing file becomes explicit unavailable status")
assert_na(c2("mapman")$n_terms, "missing file metrics are NA")
assert_true(is.na(c2("interpro")$input_universe_genes), "no input universe -> NA denominator")
assert_na(c2("interpro")$coverage_input_universe, "no input universe -> NA coverage")
assert_true_num(c2("interpro")$set_size_min, 1L, "custom InterPro set size min")
assert_true_num(c2("interpro")$set_size_max, 1L, "custom InterPro set size max")
# Not-configured collection not in manifest: explicit reason, NA metrics
res2b <- compute_annotation_coverage(
  cache_dir = custom_cache, org = custom_profile,
  manifest = list(collections = list(interpro = list(status = "ok (InterPro descriptions)"))),
  root = root, raw_dir = file.path(work, "empty_raw"),
  input_ids = NULL, input_status = "not provided"
)
kg2 <- res2b$coverage[res2b$coverage$collection == "kegg", , drop = FALSE]
assert_true(grepl("not available \\(not configured in organism profile gene_sets\\)", kg2$status),
            "unconfigured source has explicit not available status")
assert_na(kg2$n_terms, "unconfigured source terms NA")
id_in <- res2b$identifiers[res2b$identifiers$scope == "input_universe", , drop = FALSE]
assert_true(nrow(id_in) == 1L && !identical(id_in$status, "measured"),
            "unavailable input universe status explicit")
assert_na(id_in$matched, "unavailable input universe matched NA")

# ---- input universe from configured counts (direct file precedence) ----------
cfg_root <- file.path(work, "cfg_root")
dir.create(file.path(cfg_root, "config"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg_root, "counts_data"), recursive = TRUE, showWarnings = FALSE)
writeLines(c("Sample names\tCondition", "S1\tA", "S2\tB"), file.path(cfg_root, "config", "samples.tsv"))
writeLines(c("G1\t1", "G2\t2"), file.path(cfg_root, "counts_data", "S1.txt"))
writeLines(c("G1\t3", "G3\t4"), file.path(cfg_root, "counts_data", "S2.txt"))
cfg <- list(samples = "config/samples.tsv",
            counts = list(dir = "counts_data", suffix = ".txt", table = NULL),
            merge_samples_separator = ",")
iu_cfg <- read_input_universe_from_config(cfg_root, cfg)
assert_true(startsWith(iu_cfg$status, "ok"), "configured counts input universe status ok")
assert_true(identical(as.character(iu_cfg$ids), c("G1", "G2")),
            "configured counts input universe uses first sample gene IDs")
cfg_missing <- cfg
cfg_missing$counts$dir <- "missing_counts"
iu_missing <- read_input_universe_from_config(cfg_root, cfg_missing)
assert_true(!startsWith(iu_missing$status, "ok") && grepl("not available", iu_missing$status),
            "missing counts recorded as explicit unavailable status")
assert_true(is.null(iu_missing$ids), "missing counts gives no invented input IDs")

cat("OK: R annotation coverage tests passed (", work, ")\n", sep = "")
