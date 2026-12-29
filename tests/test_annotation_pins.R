#!/usr/bin/env Rscript
# Tests for pinned external annotation resources, provenance manifests and
# offline clean-cache recreation from checksummed bundles (issue #37).
# Synthetic local fixtures only: no network access is performed.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_annotation_pins.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
for (pkg in c("data.table", "jsonlite", "yaml", "digest", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "annotation_resources.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_equal <- function(actual, expected, msg) {
  if (!identical(actual, expected)) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s",
                 msg, paste(as.character(expected), collapse = ","),
                 paste(as.character(actual), collapse = ",")), call. = FALSE)
  }
}
assert_error <- function(expr, pattern = NULL, msg = "expected error") {
  obj <- tryCatch({ force(expr); NULL }, error = function(e) e)
  if (is.null(obj)) stop("ASSERTION FAILED: ", msg, " (no error raised)", call. = FALSE)
  if (!is.null(pattern) && !grepl(pattern, conditionMessage(obj), fixed = TRUE)) {
    stop(sprintf("ASSERTION FAILED: %s | error did not match '%s': %s",
                 msg, pattern, conditionMessage(obj)), call. = FALSE)
  }
  invisible(obj)
}

work <- tempfile("rtrans_annotation_pins_")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

make_gtf <- function(path, n = 30L) {
  lines <- c(
    "##gff-version 2",
    sprintf("chr1\ttoy\tgene\t%d\t%d\t.\t+\t.\tgene_id \"G%d\"; gene_name \"SYM%d\"; gene_biotype \"protein_coding\";",
            seq_len(n), seq_len(n) * 10L + 100L, seq_len(n), seq_len(n))
  )
  writeLines(lines, path)
  invisible(path)
}

# ---- helpers: pin parsing/conflict errors -----------------------------------
tmp_pin <- file.path(work, "pin_probe.tsv")
writeLines(c("from_id\tto_id", "G1\tG1"), tmp_pin)
sha_tmp <- ann_sha256_file(tmp_pin)
assert_true(grepl("^[0-9a-f]{64}$", sha_tmp), "sha256 helper returns 64 hex chars")

url_pin <- "https://example.org/pins/release-115/toy.release-115.gtf"
org_pin <- list(
  code = "toy",
  ensembl = list(source = "custom", url = url_pin, release = "115", sha256 = sha_tmp),
  pins = list(ensembl_release = "release-115")
)
assert_equal(ann_pin_release(org_pin, "ensembl"), "115", "release pin normalized")
assert_equal(ann_pin_url(org_pin, "ensembl", configured = url_pin), url_pin,
             "matching URL pin accepted")

org_rel_conflict <- org_pin
org_rel_conflict$pins$ensembl_release <- "116"
assert_error(ann_pin_release(org_rel_conflict, "ensembl"),
             "Conflicting release pins for ensembl", "conflicting release pins rejected")

org_url_conflict <- org_pin
org_url_conflict$pins$urls <- list(ensembl = "https://example.org/other.gtf")
assert_error(ann_pin_url(org_url_conflict, "ensembl", configured = url_pin),
             "URL pin mismatch for ensembl", "URL pin conflict rejected")

assert_error(ann_pin_sha256(org_pin, explicit = "not-a-sha", label = "probe"),
             "Invalid SHA-256 pin", "malformed SHA-256 pin rejected")
assert_error(ann_norm_sha256("zz", "probe"), "Invalid SHA-256 pin",
             "malformed checksum rejected")

# ---- build with pinned custom GTF + custom collection (offline) --------------
mk_root <- function(name) {
  r <- file.path(work, name)
  dir.create(file.path(r, "resources", "annotation_cache", "_raw"),
             recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(r, "resources", "inputs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(r, "resources", "annotation_cache", "toy"),
             recursive = TRUE, showWarnings = FALSE)
  r
}

make_profile <- function(r, gtf_sha, gmt_sha, map_sha) {
  list(
    profile_key = "custom", code = "toy", name = "Toy pinned organism",
    kingdom = "custom", legacy = FALSE,
    ensembl = list(
      source = "custom",
      url = url_pin,
      filename = "toy.release-115.gtf",
      release = "115",
      sha256 = gtf_sha
    ),
    pins = list(
      ensembl_release = "115",
      release = list(kegg = "2026-01")
    ),
    gene_sets = list("my_gmt"),
    kegg = list(mode = "none"),
    wikipathways = NULL,
    custom_gene_sets = list(
      list(id = "my_gmt", path = "resources/inputs/my_gmt.gmt", format = "gmt",
           release = "2026-01", sha256 = gmt_sha)
    ),
    id_mappings = list(
      list(id = "tbl", method = "table", path = "resources/inputs/map.tsv",
           from_column = "from_id", to_column = "to_id", release = "v1",
           sha256 = map_sha)
    )
  )
}

root1 <- mk_root("root1")
gtf_path <- make_gtf(file.path(root1, "resources", "annotation_cache", "_raw", "toy.release-115.gtf"))
gtf_sha <- ann_sha256_file(gtf_path)
assert_true(file.info(gtf_path)$size > 1000, "synthetic GTF exceeds min_bytes")
gmt_path <- file.path(root1, "resources", "inputs", "my_gmt.gmt")
writeLines(c(
  "Pathway_A\tdesc A\tG1\tG2\tG3",
  "Pathway_B\tdesc B\tG2\tG4"
), gmt_path)
gmt_sha <- ann_sha256_file(gmt_path)
map_path <- file.path(root1, "resources", "inputs", "map.tsv")
writeLines(c("from_id\tto_id", "G1\tG1", "G2\tG2"), map_path)
map_sha <- ann_sha256_file(map_path)
org <- make_profile(root1, gtf_sha, gmt_sha, map_sha)

manifest <- build_annotation_resources(root1, org, force = TRUE)
cache_toy <- file.path(root1, "resources", "annotation_cache", "toy")
ann_path <- file.path(cache_toy, "annotation.tsv")
assert_true(file.exists(ann_path), "annotation.tsv built")
assert_equal(manifest$step, "annotation_resources", "manifest step")
assert_equal(manifest$pins$ensembl_release, "115", "manifest records ensembl release pin")
assert_true(manifest$pins$configured$ensembl_release == "115", "manifest records configured pins")

# annotation table provenance
assert_equal(manifest$annotation$sha256, ann_sha256_file(ann_path),
             "manifest records annotation.tsv sha256")
ann_sources <- manifest$annotation$sources
gtf_rec <- Filter(function(r) identical(r$role, "custom_gtf"), ann_sources)
assert_true(length(gtf_rec) >= 1L, "annotation provenance records custom GTF source")
gtf_rec <- gtf_rec[[1]]
assert_equal(gtf_rec$source_url, url_pin, "provenance source URL")
assert_equal(gtf_rec$release, "115", "provenance release")
assert_equal(gtf_rec$release_source, "pinned", "provenance release source")
assert_equal(gtf_rec$sha256, gtf_sha, "provenance source checksum")
assert_true(!is.null(gtf_rec$fetched_utc) && nzchar(gtf_rec$fetched_utc), "provenance fetch date")
assert_true(!is.null(gtf_rec$tool_version) && nzchar(gtf_rec$tool_version), "provenance tool version")
assert_true(nzchar(manifest$tool_versions$r_version), "manifest tool_versions r_version")
assert_true(identical(manifest$provenance_policy$checksum_mismatch, "fatal (rtrans_pin_error)"),
            "manifest provenance policy recorded")

# custom collection provenance
my <- manifest$collections$my_gmt
assert_true(startsWith(my$status, "ok (custom gmt)"), "custom collection built")
set_path <- file.path(cache_toy, "sets", "my_gmt.tsv.gz")
assert_true(file.exists(set_path), "custom collection set file written")
assert_equal(my$provenance$collection_sha256, ann_sha256_file(set_path),
             "collection provenance sha256 matches generated file")
assert_true(length(my$provenance$sources) >= 1L, "collection provenance sources recorded")
csrc <- my$provenance$sources[[1]]
assert_equal(csrc$sha256, gmt_sha, "custom source checksum recorded")
assert_equal(csrc$release, "2026-01", "custom source release recorded")
assert_true(!is.null(csrc$fetched_utc) && nzchar(csrc$fetched_utc), "custom source fetch date")
assert_true(!is.null(my$provenance$tool_versions) && length(my$provenance$tool_versions) >= 1L,
            "collection tool versions recorded")

# id mapping provenance
mp <- manifest$id_mappings$tbl
assert_true(startsWith(mp$status, "ok (table mapping"), "table mapping ok")
assert_equal(mp$provenance$collection_sha256,
             ann_sha256_file(file.path(cache_toy, "id_mappings", "tbl.tsv")),
             "id mapping provenance checksum recorded")
assert_true(length(mp$provenance$sources) >= 1L, "id mapping provenance source recorded")
assert_equal(mp$provenance$sources[[1]]$sha256, map_sha, "id mapping source checksum")
assert_equal(mp$provenance$sources[[1]]$release, "v1", "id mapping release")

manifest_disk <- jsonlite::fromJSON(file.path(cache_toy, "annotation.manifest.json"),
                                    simplifyVector = FALSE)
assert_equal(manifest_disk$annotation$sha256, manifest$annotation$sha256,
             "manifest provenance persisted to disk")

# ---- explicit checksum / release mismatch errors -----------------------------
root_bad <- mk_root("root_bad")
make_gtf(file.path(root_bad, "resources", "annotation_cache", "_raw", "toy.release-115.gtf"))
org_bad_sha <- make_profile(root_bad, strrep("0", 64), gmt_sha, map_sha)
e_sha <- assert_error(build_annotation_resources(root_bad, org_bad_sha, force = TRUE),
                      "SHA-256 mismatch", "GTF checksum mismatch is fatal")
assert_true(is_annotation_pin_error(e_sha), "checksum mismatch is rtrans_pin_error")

root_rel <- mk_root("root_rel")
make_gtf(file.path(root_rel, "resources", "annotation_cache", "_raw", "toy.release-115.gtf"))
org_bad_rel <- make_profile(root_rel, gtf_sha, gmt_sha, map_sha)
org_bad_rel$ensembl$release <- "116"
org_bad_rel$pins$ensembl_release <- "116"
assert_error(build_annotation_resources(root_rel, org_bad_rel, force = TRUE),
             "Cannot confirm pinned Ensembl release 116",
             "Ensembl release mismatch/unconfirmable release is fatal")

root_url <- mk_root("root_url")
make_gtf(file.path(root_url, "resources", "annotation_cache", "_raw", "toy.release-115.gtf"))
org_bad_url <- make_profile(root_url, gtf_sha, gmt_sha, map_sha)
org_bad_url$pins$urls <- list(ensembl = "https://example.org/pins/release-115/other.gtf")
assert_error(build_annotation_resources(root_url, org_bad_url, force = TRUE),
             "URL pin mismatch for ensembl", "URL pin mismatch is fatal")

root_set <- mk_root("root_set")
make_gtf(file.path(root_set, "resources", "annotation_cache", "_raw", "toy.release-115.gtf"))
set_gmt <- file.path(root_set, "resources", "inputs", "my_gmt.gmt")
writeLines(c("Pathway_A\tdesc A\tG1"), set_gmt)
set_map <- file.path(root_set, "resources", "inputs", "map.tsv")
writeLines(c("from_id\tto_id", "G1\tG1"), set_map)
org_bad_set <- make_profile(root_set, gtf_sha, strrep("1", 64), ann_sha256_file(set_map))
assert_error(build_annotation_resources(root_set, org_bad_set, force = TRUE),
             "SHA-256 mismatch", "custom collection checksum mismatch is fatal")

root_map <- mk_root("root_map")
make_gtf(file.path(root_map, "resources", "annotation_cache", "_raw", "toy.release-115.gtf"))
map_gmt <- file.path(root_map, "resources", "inputs", "my_gmt.gmt")
writeLines(c("Pathway_A\tdesc A\tG1"), map_gmt)
map_map <- file.path(root_map, "resources", "inputs", "map.tsv")
writeLines(c("from_id\tto_id", "G1\tG1"), map_map)
org_bad_map <- make_profile(root_map, gtf_sha, ann_sha256_file(map_gmt), strrep("2", 64))
assert_error(build_annotation_resources(root_map, org_bad_map, force = TRUE),
             "SHA-256 mismatch", "id mapping checksum mismatch is fatal")

# ---- offline clean-cache rebuild + bundle export/import ----------------------
expected_ann_sha <- manifest$annotation$sha256
expected_src_sha <- gtf_sha
expected_set_sha <- ann_sha256_file(file.path(cache_toy, "sets", "my_gmt.tsv.gz"))

# Simulate clean organism cache with only the restored raw download cache:
# rebuild must work offline and stay consistent with pinned checksums.
unlink(cache_toy, recursive = TRUE, force = TRUE)
manifest_rebuilt <- build_annotation_resources(root1, org, force = TRUE)
assert_equal(manifest_rebuilt$annotation$sha256, expected_ann_sha,
             "offline clean-cache rebuild reproduces annotation.tsv checksum")
assert_equal(manifest_rebuilt$annotation$sources[[1]]$sha256, expected_src_sha,
             "rebuild verifies pinned raw source checksum")
rebuilt_set <- file.path(cache_toy, "sets", "my_gmt.tsv.gz")
assert_true(file.exists(rebuilt_set), "offline rebuild regenerates custom set")
assert_equal(manifest_rebuilt$collections$my_gmt$provenance$collection_sha256,
             ann_sha256_file(rebuilt_set),
             "rebuild manifest records collection checksum")
rebuilt_dt <- data.table::fread(rebuilt_set, data.table = FALSE)
assert_equal(nrow(rebuilt_dt), 5L, "offline rebuilt custom collection has all pairs")
old_manifest <- manifest

py_cands <- Sys.which(c("python3", "python"))
py_cands <- unname(py_cands[nzchar(py_cands)])
py <- if (length(py_cands)) py_cands[[1]] else ""
if (!nzchar(py)) {
  cat("NOTE: python3/python not found; skipping bundle CLI integration subtest\n")
} else {
  cli <- file.path(root, "bin", "rtrans-annotation-bundle.py")
  bundle <- file.path(work, "toy-bundle.tar.gz")
  exp_log <- suppressWarnings(system2(
    py, c(shQuote(cli), "--root", shQuote(root1), "export",
          "--organism", "toy", "--out", shQuote(bundle)),
    stdout = TRUE, stderr = TRUE
  ))
  exp_status <- attr(exp_log, "status")
  assert_true(is.null(exp_status) || identical(as.integer(exp_status), 0L),
              paste0("bundle export failed: ", paste(exp_log, collapse = " | ")))
  assert_true(file.exists(bundle), "bundle export wrote archive")

  # Remove the whole annotation cache and restore it solely from the bundle.
  unlink(file.path(root1, "resources", "annotation_cache"), recursive = TRUE, force = TRUE)
  imp_log <- suppressWarnings(system2(
    py, c(shQuote(cli), "--root", shQuote(root1), "import", "--bundle", shQuote(bundle)),
    stdout = TRUE, stderr = TRUE
  ))
  imp_status <- attr(imp_log, "status")
  assert_true(is.null(imp_status) || identical(as.integer(imp_status), 0L),
              paste0("bundle import failed: ", paste(imp_log, collapse = " | ")))
  imported_manifest_path <- file.path(cache_toy, "annotation.manifest.json")
  assert_true(file.exists(imported_manifest_path), "import restored annotation manifest")
  imported_manifest <- jsonlite::fromJSON(imported_manifest_path, simplifyVector = FALSE)
  assert_equal(imported_manifest$annotation$sha256, expected_ann_sha,
               "imported annotation.tsv checksum matches original")
  raw_gtf_restored <- file.path(root1, "resources", "annotation_cache", "_raw",
                                "toy.release-115.gtf")
  assert_true(file.exists(raw_gtf_restored), "import restored raw GTF source")
  assert_equal(ann_sha256_file(raw_gtf_restored), expected_src_sha,
               "imported raw source checksum matches pin")
  assert_true(file.exists(file.path(root1, "resources", "inputs", "my_gmt.gmt")),
              "bundle restores referenced local custom source")
  # Clean organism cache (keep restored raw cache): rebuild offline from bundle.
  unlink(cache_toy, recursive = TRUE, force = TRUE)
  manifest_from_bundle <- build_annotation_resources(root1, org, force = TRUE)
  assert_equal(manifest_from_bundle$annotation$sha256, expected_ann_sha,
               "bundle-restored raw cache rebuild reproduces annotation.tsv")
  assert_equal(manifest_from_bundle$annotation$sources[[1]]$sha256, expected_src_sha,
               "bundle-restored source checksum matches pin")
  assert_true(file.exists(file.path(cache_toy, "sets", "my_gmt.tsv.gz")),
              "bundle-restored raw cache rebuild regenerates collections")
}

cat("OK: R annotation pin/provenance tests passed (", work, ")\n", sep = "")
