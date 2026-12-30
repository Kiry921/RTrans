#!/usr/bin/env Rscript
# Unit/integration tests for workflow/scripts/count_cache.R (issue #10):
#   * cache key fingerprint components (input file content/size/mtime hashes,
#     ordered sample mapping, merge policy/direct precedence, fractional
#     policy, counts config, reader version);
#   * cache hits/misses and identical values/order/validation report vs direct
#     validated reads for per-sample, merged and counts.table modes;
#   * invalidation on content/sample mapping/merge/fractional/reader changes;
#   * atomic publish (no partial/temporary entries visible as cache hits);
#   * corrupt/invalid cache fallback in auto mode and explicit error in on mode;
#   * direct-read bypass in off mode.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_count_cache.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
for (pkg in c("data.table", "jsonlite")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "count_cache.R"))

# Existing cache mechanics tests use tiny fixtures; force the adaptive auto
# policy threshold to 0 so they exercise the cache path.  The explicit adaptive
# policy tests below call .cached_default (the real function) with default and
# custom thresholds.
.cached_default <- read_counts_validated_cached
read_counts_validated_cached <- function(...) {
  .cached_default(..., auto_max_bytes = 0)
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
expect_error <- function(expr, pattern, msg) {
  err <- tryCatch({
    force(expr)
    NULL
  }, error = function(e) conditionMessage(e))
  if (is.null(err)) stop("ASSERTION FAILED (expected error): ", msg, call. = FALSE)
  if (!grepl(pattern, err, ignore.case = TRUE)) {
    stop("ASSERTION FAILED: ", msg, " | unexpected error: ", err, call. = FALSE)
  }
  invisible(err)
}
catch_warnings <- function(expr) {
  warns <- character()
  value <- withCallingHandlers(
    force(expr),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = warns)
}
same_counts <- function(a, b, label) {
  assert_true(identical(dimnames(a), dimnames(b)), paste(label, "dimnames/order differ"))
  assert_true(identical(as.numeric(a), as.numeric(b)), paste(label, "values differ"))
  assert_true(identical(attr(a, "counts_validation"), attr(b, "counts_validation")),
              paste(label, "counts_validation report differs"))
}

work <- tempfile("rtrans_count_cache_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

write_pairs <- function(path, genes, vals) {
  write.table(data.frame(genes, vals, stringsAsFactors = FALSE), path,
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

genes <- c("G1", "G2", "G3")
make_counts_dir <- function(name, vals1 = c(1, 2, 3), vals2 = c(4, 5, 6),
                            vals3 = c(7, 8, 9), genes2 = genes) {
  d <- file.path(work, name)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  write_pairs(file.path(d, "S1.txt"), genes, vals1)
  write_pairs(file.path(d, "S2.txt"), genes2, rev(vals2))
  write_pairs(file.path(d, "S3.txt"), genes, vals3)
  d
}

# ---- 1. miss -> hit, identical values/order/validation, metadata ------------
nz_dir <- make_counts_dir("counts_nz")
cache_dir <- file.path(work, "cache_main")
direct <- read_counts_validated(c("S1", "S2", "S3"), root, nz_dir, ".txt", context = "test")

miss <- read_counts_validated_cached(
  c("S1", "S2", "S3"), root, nz_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_dir
)
info_miss <- attr(miss, "counts_cache")
assert_true(identical(info_miss$status, "miss"), "first run is a cache miss")
assert_true(isTRUE(info_miss$published), "miss published a cache entry")
assert_true(identical(info_miss$mode, "auto"), "cache mode recorded")
same_counts(miss, direct, "miss vs direct")
entry <- file.path(cache_dir, info_miss$cache_key)
assert_true(dir.exists(entry), "cache entry directory exists")
entry_files <- sort(list.files(cache_dir, all.files = TRUE, no.. = TRUE))
assert_true(identical(entry_files, info_miss$cache_key), "only final entry visible in cache store")
assert_true(identical(sort(list.files(entry, all.files = TRUE, no.. = TRUE)),
                      c("manifest.json", "matrix.rds")), "entry has matrix.rds and manifest.json only")

mf <- jsonlite::fromJSON(file.path(entry, "manifest.json"), simplifyVector = FALSE)
for (field in c("cache_key", "fingerprint", "fingerprint_json", "hash_algorithm",
                "reader_version", "count_io_sha256", "count_cache_sha256",
                "matrix_sha256", "samples", "n_genes", "n_samples", "genes_sha256",
                "counts_validation", "fractional_policy", "created", "matrix_file")) {
  assert_true(!is.null(mf[[field]]), paste("cache manifest contains", field))
}
assert_true(identical(as.character(mf$cache_key), info_miss$cache_key), "manifest key recorded")
assert_true(identical(as.character(mf$matrix_file), "matrix.rds"), "manifest matrix_file recorded")
assert_true(identical(as.integer(mf$n_genes), 3L) && identical(as.integer(mf$n_samples), 3L),
            "manifest dimensions recorded")
assert_true(identical(as.character(unlist(mf$samples, use.names = FALSE)),
                      c("S1", "S2", "S3")), "manifest sample order recorded")
assert_true(identical(as.character(unlist(mf$fingerprint$samples, use.names = FALSE)),
                      c("S1", "S2", "S3")), "fingerprint ordered samples recorded")
assert_true(identical(as.character(mf$fingerprint$merge_policy$separator), ","),
            "fingerprint merge separator recorded")
assert_true(identical(as.character(mf$fingerprint$merge_policy$direct_precedence),
                      "direct_file_over_merged_parts"), "fingerprint direct precedence recorded")
assert_true(identical(as.character(mf$fingerprint$fractional_policy), "reject"),
            "fingerprint fractional policy recorded")
assert_true(identical(as.character(mf$fingerprint$source$mode), "per_sample"),
            "fingerprint source mode recorded")
sample_map <- mf$fingerprint$sample_map
assert_true(length(sample_map) == 3L, "sample map covers all ordered samples")
assert_true(identical(as.character(sample_map[[1]]$sample), "S1") &&
              identical(as.character(sample_map[[1]]$kind), "direct"),
            "sample map records direct sample kind")
fp_file <- sample_map[[1]]$files[[1]]
for (field in c("path", "size", "mtime", "content_hash", "hash_algorithm")) {
  assert_true(!is.null(fp_file[[field]]), paste("file fingerprint contains", field))
}
assert_true(grepl("^[0-9a-f]{32,64}$", as.character(fp_file$content_hash)),
            "input content hash present")
assert_true(identical(as.character(mf$fingerprint$reader$count_io_reader_version), "1"),
            "reader version recorded in fingerprint")
assert_true(is.numeric(info_miss$input_bytes) && info_miss$input_bytes > 0,
            "input bytes recorded in cache status")
assert_true(is.character(info_miss$auto_policy_hint) &&
              grepl("small input", info_miss$auto_policy_hint, fixed = TRUE),
            "small-input auto policy hint recorded for awareness")
# Reader lock marker helpers (issue #35): acquired marker is visible while held
# and released cleanly; load() must not leave .in-use-* files behind.
lock_marker <- counts_cache_lock_acquire(entry)
assert_true(!is.null(lock_marker) && file.exists(lock_marker),
            "cache reader lock marker can be acquired")
assert_true(length(list.files(entry, pattern = "^\\.in-use-", all.files = TRUE)) == 1L,
            "active lock marker visible in entry")
counts_cache_lock_release(lock_marker)
assert_true(!file.exists(lock_marker), "cache reader lock marker released")
assert_true(length(list.files(entry, pattern = "^\\.in-use-", all.files = TRUE)) == 0L,
            "no lock marker left after load/release")

hit <- read_counts_validated_cached(
  c("S1", "S2", "S3"), root, nz_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_dir
)
info_hit <- attr(hit, "counts_cache")
assert_true(identical(info_hit$status, "hit"), "second run is a cache hit")
assert_true(identical(info_hit$cache_key, info_miss$cache_key), "hit uses same key")
same_counts(hit, direct, "hit vs direct")
assert_true(identical(rownames(hit), c("G1", "G2", "G3")), "gene order preserved on hit")
assert_true(identical(colnames(hit), c("S1", "S2", "S3")), "sample order preserved on hit")
entries <- list.files(cache_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE)
assert_true(all(dirname(entries) == cache_dir), "cache entries stored directly under cache dir")

# direct-file precedence: fingerprint tracks only files actually used
prec_dir <- file.path(work, "counts_precedence")
dir.create(prec_dir)
write_pairs(file.path(prec_dir, "A.txt"), c("G1", "G2"), c(1, 2))
write_pairs(file.path(prec_dir, "B.txt"), c("G1", "G2"), c(10, 20))
write_pairs(file.path(prec_dir, "A,B.txt"), c("G1", "G2"), c(7, 8))
cache_prec <- file.path(work, "cache_precedence")
p1 <- read_counts_validated_cached(c("A,B"), root, prec_dir, ".txt",
                                   merge_sep = ",", context = "test",
                                   cache_mode = "auto", cache_dir = cache_prec)
assert_true(identical(as.numeric(p1[, "A,B"]), c(7, 8)), "direct file wins over merged parts")
k1 <- attr(p1, "counts_cache")$cache_key
# changing an unused merged part must not invalidate a direct-file cache entry
write_pairs(file.path(prec_dir, "B.txt"), c("G1", "G2"), c(99, 99))
p2 <- read_counts_validated_cached(c("A,B"), root, prec_dir, ".txt",
                                   merge_sep = ",", context = "test",
                                   cache_mode = "auto", cache_dir = cache_prec)
assert_true(identical(attr(p2, "counts_cache")$status, "hit"), "unused part does not invalidate direct entry")
assert_true(identical(attr(p2, "counts_cache")$cache_key, k1), "direct key unchanged when unused part changes")
# removing the direct file switches to merged parts and changes the key
unlink(file.path(prec_dir, "A,B.txt"))
p3 <- read_counts_validated_cached(c("A,B"), root, prec_dir, ".txt",
                                   merge_sep = ",", context = "test",
                                   cache_mode = "auto", cache_dir = cache_prec)
assert_true(identical(attr(p3, "counts_cache")$status, "miss"), "removing direct file invalidates key")
assert_true(!identical(attr(p3, "counts_cache")$cache_key, k1), "merged-parts key differs from direct key")
assert_true(identical(as.numeric(p3[, "A,B"]), c(100, 101)), "merged parts summed")

# ---- 2. invalidation: content, sample order, merge separator, fractional, reader
content_dir <- make_counts_dir("counts_content")
cache_content <- file.path(work, "cache_content")
c1 <- read_counts_validated_cached(c("S1", "S2", "S3"), root, content_dir, ".txt",
                                   context = "test", cache_mode = "auto", cache_dir = cache_content)
key_c1 <- attr(c1, "counts_cache")$cache_key
assert_true(identical(c1["G1", "S1"], 1), "initial content value")
# same byte length, different content
write_pairs(file.path(content_dir, "S1.txt"), genes, c(9, 2, 3))
c2 <- read_counts_validated_cached(c("S1", "S2", "S3"), root, content_dir, ".txt",
                                   context = "test", cache_mode = "auto", cache_dir = cache_content)
assert_true(identical(attr(c2, "counts_cache")$status, "miss"), "content change (same size) invalidates cache")
assert_true(!identical(attr(c2, "counts_cache")$cache_key, key_c1), "content change changes key")
assert_true(identical(c2["G1", "S1"], 9), "new content values returned after invalidation")

# sample mapping order
cache_order <- file.path(work, "cache_order")
o1 <- read_counts_validated_cached(c("S1", "S2", "S3"), root, nz_dir, ".txt",
                                   context = "test", cache_mode = "auto", cache_dir = cache_order)
o2 <- read_counts_validated_cached(c("S3", "S1", "S2"), root, nz_dir, ".txt",
                                   context = "test", cache_mode = "auto", cache_dir = cache_order)
assert_true(!identical(attr(o1, "counts_cache")$cache_key, attr(o2, "counts_cache")$cache_key),
            "sample order changes cache key")
assert_true(identical(attr(o2, "counts_cache")$status, "miss"), "reordered samples miss cache")
assert_true(identical(colnames(o2), c("S3", "S1", "S2")), "reordered sample columns match request")
assert_true(identical(as.numeric(o2[, "S3"]), c(7, 8, 9)), "reordered sample values correct")
o3 <- read_counts_validated_cached(c("S3", "S1", "S2"), root, nz_dir, ".txt",
                                   context = "test", cache_mode = "auto", cache_dir = cache_order)
assert_true(identical(attr(o3, "counts_cache")$status, "hit"), "reordered sample mapping hits on repeat")
same_counts(o3, o2, "reordered hit")

# merge policy separator is part of the key even when direct file is used
cache_merge <- file.path(work, "cache_merge")
# use a dir with direct file only so both separators valid
direct_only <- file.path(work, "counts_direct_only")
dir.create(direct_only)
write_pairs(file.path(direct_only, "A,B.txt"), c("G1", "G2"), c(7, 8))
m_sep1 <- read_counts_validated_cached(c("A,B"), root, direct_only, ".txt",
                                       merge_sep = ",", context = "test",
                                       cache_mode = "auto", cache_dir = cache_merge)
m_sep2 <- read_counts_validated_cached(c("A,B"), root, direct_only, ".txt",
                                       merge_sep = "", context = "test",
                                       cache_mode = "auto", cache_dir = cache_merge)
assert_true(!identical(attr(m_sep1, "counts_cache")$cache_key,
                       attr(m_sep2, "counts_cache")$cache_key),
            "merge separator changes cache key")
assert_true(identical(as.numeric(m_sep2[, "A,B"]), c(7, 8)),
            "disabled separator reads direct composite file")

# merged parts order changes sample mapping/key
parts_dir <- file.path(work, "counts_parts")
dir.create(parts_dir)
write_pairs(file.path(parts_dir, "A.txt"), c("G1", "G2"), c(1, 2))
write_pairs(file.path(parts_dir, "B.txt"), c("G1", "G2"), c(10, 20))
cache_parts <- file.path(work, "cache_parts")
pa <- read_counts_validated_cached(c("A,B"), root, parts_dir, ".txt", merge_sep = ",",
                                   context = "test", cache_mode = "auto", cache_dir = cache_parts)
pb <- read_counts_validated_cached(c("B,A"), root, parts_dir, ".txt", merge_sep = ",",
                                   context = "test", cache_mode = "auto", cache_dir = cache_parts)
assert_true(!identical(attr(pa, "counts_cache")$cache_key, attr(pb, "counts_cache")$cache_key),
            "merged component order changes cache key")
assert_true(identical(as.numeric(pa[, "A,B"]), c(11, 22)) &&
              identical(as.numeric(pb[, "B,A"]), c(11, 22)),
            "merged parts sum matches both sample orders")

# fractional policy part of key; round cache preserves validation info on hit
frac_dir <- file.path(work, "counts_frac")
dir.create(frac_dir)
write_pairs(file.path(frac_dir, "S1.txt"), genes, c(1, 2.25, 3))
write_pairs(file.path(frac_dir, "S2.txt"), genes, c(4, 5, 6))
cache_frac <- file.path(work, "cache_frac")
fp_reject <- counts_cache_build_fingerprint(c("S1", "S2"), root, frac_dir, ".txt",
                                            fractional_policy = "reject")
fp_round <- counts_cache_build_fingerprint(c("S1", "S2"), root, frac_dir, ".txt",
                                           fractional_policy = "round")
assert_true(!identical(fp_reject$key, fp_round$key), "fractional policy changes cache key")
expect_error(
  read_counts_validated_cached(c("S1", "S2"), root, frac_dir, ".txt",
                               fractional_policy = "reject", context = "test",
                               cache_mode = "auto", cache_dir = cache_frac),
  "Non-integer", "fractional counts rejected before caching"
)
assert_true(!dir.exists(file.path(cache_frac, fp_reject$key)), "rejected read does not publish cache")
fr1 <- suppressWarnings(read_counts_validated_cached(
  c("S1", "S2"), root, frac_dir, ".txt", fractional_policy = "round",
  context = "test", cache_mode = "auto", cache_dir = cache_frac
))
assert_true(identical(attr(fr1, "counts_cache")$status, "miss"), "round run misses first")
assert_true(attr(fr1, "counts_validation")$fractional_counts$n_affected == 1L,
            "round validation report recorded")
assert_true(identical(as.numeric(fr1["G2", "S1"]), 2), "round matrix stored")
fr2 <- suppressWarnings(read_counts_validated_cached(
  c("S1", "S2"), root, frac_dir, ".txt", fractional_policy = "round",
  context = "test", cache_mode = "auto", cache_dir = cache_frac
))
assert_true(identical(attr(fr2, "counts_cache")$status, "hit"), "round second run hits")
same_counts(fr2, fr1, "round hit vs miss")
assert_true(identical(attr(fr2, "counts_validation")$fractional_counts$n_affected, 1L),
            "round validation report preserved on cache hit")

# reader version part of key
cache_reader <- file.path(work, "cache_reader")
r1 <- read_counts_validated_cached(c("S1", "S2", "S3"), root, nz_dir, ".txt",
                                   context = "test", cache_mode = "auto",
                                   cache_dir = cache_reader, reader_version = "reader-A")
r2 <- read_counts_validated_cached(c("S1", "S2", "S3"), root, nz_dir, ".txt",
                                   context = "test", cache_mode = "auto",
                                   cache_dir = cache_reader, reader_version = "reader-B")
assert_true(!identical(attr(r1, "counts_cache")$cache_key, attr(r2, "counts_cache")$cache_key),
            "reader version changes cache key")
assert_true(identical(attr(r2, "counts_cache")$status, "miss"), "changed reader version misses")
r3 <- read_counts_validated_cached(c("S1", "S2", "S3"), root, nz_dir, ".txt",
                                   context = "test", cache_mode = "auto",
                                   cache_dir = cache_reader, reader_version = "reader-B")
assert_true(identical(attr(r3, "counts_cache")$status, "hit"), "same reader version hits")

# counts config dir/suffix changes key; table mode cache hit + invalidation
cfg_dir2 <- file.path(work, "counts_nz_alt")
dir.create(cfg_dir2)
file.copy(list.files(nz_dir, full.names = TRUE), cfg_dir2)
fp_cfg_a <- counts_cache_build_fingerprint(c("S1", "S2", "S3"), root, nz_dir, ".txt")
fp_cfg_b <- counts_cache_build_fingerprint(c("S1", "S2", "S3"), root, cfg_dir2, ".txt")
assert_true(!identical(fp_cfg_a$key, fp_cfg_b$key), "counts dir changes cache key")

table_path <- file.path(work, "counts.tsv")
tab <- data.frame(gene_id = genes, S1 = c(1, 2, 3), S2 = c(4, 5, 6), S3 = c(7, 8, 9),
                  check.names = FALSE)
write.table(tab, table_path, sep = "\t", quote = FALSE, row.names = FALSE)
cache_table <- file.path(work, "cache_table")
tdirect <- read_counts_validated(c("S3", "S1"), root, nz_dir, ".txt", counts_table = table_path,
                                 context = "test")
t1 <- read_counts_validated_cached(c("S3", "S1"), root, nz_dir, ".txt", counts_table = table_path,
                                   context = "test", cache_mode = "auto", cache_dir = cache_table)
assert_true(identical(attr(t1, "counts_cache")$status, "miss"), "table mode first miss")
same_counts(t1, tdirect, "table miss vs direct")
t2 <- read_counts_validated_cached(c("S3", "S1"), root, nz_dir, ".txt", counts_table = table_path,
                                   context = "test", cache_mode = "auto", cache_dir = cache_table)
assert_true(identical(attr(t2, "counts_cache")$status, "hit"), "table mode hit")
same_counts(t2, tdirect, "table hit vs direct")
mf_t <- jsonlite::fromJSON(
  file.path(cache_table, attr(t1, "counts_cache")$cache_key, "manifest.json"),
  simplifyVector = FALSE
)
assert_true(identical(as.character(mf_t$fingerprint$source$mode), "table"), "table source mode recorded")
assert_true(identical(as.character(mf_t$fingerprint$sample_map[[1]]$kind), "table_column"),
            "table sample mapping recorded")
tkey <- attr(t1, "counts_cache")$cache_key
tab2 <- tab
tab2$S1 <- c(9, 2, 3)
write.table(tab2, table_path, sep = "\t", quote = FALSE, row.names = FALSE)
t3 <- read_counts_validated_cached(c("S3", "S1"), root, nz_dir, ".txt", counts_table = table_path,
                                   context = "test", cache_mode = "auto", cache_dir = cache_table)
assert_true(!identical(attr(t3, "counts_cache")$cache_key, tkey), "table content change changes key")
assert_true(identical(attr(t3, "counts_cache")$status, "miss"), "table content change misses")
assert_true(identical(as.numeric(t3["G1", "S1"]), 9), "updated table value returned")

# ---- 3. corrupt/invalid cache: auto fallback + repair, on error -------------
corrupt_dir <- make_counts_dir("counts_corrupt")
cache_corrupt <- file.path(work, "cache_corrupt")
direct_corrupt <- read_counts_validated(c("S1", "S2", "S3"), root, corrupt_dir, ".txt", context = "test")
base <- read_counts_validated_cached(c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
                                     context = "test", cache_mode = "auto",
                                     cache_dir = cache_corrupt)
ckey <- attr(base, "counts_cache")$cache_key
centry <- file.path(cache_corrupt, ckey)
# tamper matrix without updating manifest checksum
obj <- readRDS(file.path(centry, "matrix.rds"))
obj$matrix[1, 1] <- obj$matrix[1, 1] + 1
saveRDS(obj, file.path(centry, "matrix.rds"), compress = FALSE)
fb <- catch_warnings(read_counts_validated_cached(
  c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_corrupt
))
assert_true(length(fb$warnings) >= 1L && any(grepl("cache", fb$warnings, ignore.case = TRUE)),
            "corrupt cache emits explicit warning")
assert_true(identical(attr(fb$value, "counts_cache")$status, "fallback"),
            "corrupt cache falls back to direct read")
assert_true(grepl("checksum|invalid", attr(fb$value, "counts_cache")$reason, ignore.case = TRUE),
            "fallback reason recorded")
same_counts(fb$value, direct_corrupt, "fallback values vs direct")
repaired <- read_counts_validated_cached(
  c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_corrupt
)
assert_true(identical(attr(repaired, "counts_cache")$status, "hit"),
            "invalid entry quarantined and repaired on publish")
same_counts(repaired, direct_corrupt, "repaired hit")

# on mode fails explicitly on corrupt entry
obj <- readRDS(file.path(centry, "matrix.rds"))
obj$matrix[1, 1] <- obj$matrix[1, 1] + 5
saveRDS(obj, file.path(centry, "matrix.rds"), compress = FALSE)
expect_error(
  read_counts_validated_cached(c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
                               context = "test", cache_mode = "on", cache_dir = cache_corrupt),
  "Counts cache entry is invalid", "strict mode errors on corrupt cache"
)
# repair it again for later checks
invisible(suppressWarnings(read_counts_validated_cached(
  c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_corrupt
)))

# corrupt manifest JSON -> fallback
writeLines("{not-json", file.path(centry, "manifest.json"))
fb2 <- catch_warnings(read_counts_validated_cached(
  c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_corrupt
))
assert_true(identical(attr(fb2$value, "counts_cache")$status, "fallback"),
            "unparseable manifest falls back")
same_counts(fb2$value, direct_corrupt, "bad manifest fallback values")

# missing manifest -> incomplete entry fallback
unlink(file.path(centry, "manifest.json"))
fb3 <- catch_warnings(read_counts_validated_cached(
  c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_corrupt
))
assert_true(identical(attr(fb3$value, "counts_cache")$status, "fallback"),
            "incomplete cache entry falls back")
same_counts(fb3$value, direct_corrupt, "incomplete entry fallback values")

# manifest fingerprint mismatch -> fallback
mf3 <- jsonlite::fromJSON(file.path(centry, "manifest.json"), simplifyVector = FALSE)
mf3$fingerprint_json <- paste0(mf3$fingerprint_json, " ")
counts_cache_write_json(mf3, file.path(centry, "manifest.json"))
fb4 <- catch_warnings(read_counts_validated_cached(
  c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = cache_corrupt
))
assert_true(identical(attr(fb4$value, "counts_cache")$status, "fallback"),
            "fingerprint mismatch falls back")
assert_true(grepl("fingerprint", attr(fb4$value, "counts_cache")$reason, ignore.case = TRUE),
            "fingerprint mismatch reason recorded")
same_counts(fb4$value, direct_corrupt, "fingerprint mismatch fallback values")

# publish failure (cache dir path is a regular file) -> auto fallback, on error
bad_cache_root <- file.path(work, "cache_is_file")
writeLines("not a directory", bad_cache_root)
pub_fb <- catch_warnings(read_counts_validated_cached(
  c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
  context = "test", cache_mode = "auto", cache_dir = bad_cache_root
))
assert_true(identical(attr(pub_fb$value, "counts_cache")$status, "fallback"),
            "unwritable cache falls back in auto mode")
assert_true(length(pub_fb$warnings) >= 1L, "unwritable cache warns explicitly")
same_counts(pub_fb$value, direct_corrupt, "publish failure fallback values")
expect_error(
  read_counts_validated_cached(c("S1", "S2", "S3"), root, corrupt_dir, ".txt",
                               context = "test", cache_mode = "on", cache_dir = bad_cache_root),
  "Counts cache publish failed", "unwritable cache fails in on mode"
)

# missing input file errors consistently before cache lookup
expect_error(
  read_counts_validated_cached(c("S1", "MISSING"), root, nz_dir, ".txt",
                               context = "test", cache_mode = "auto", cache_dir = cache_dir),
  "Counts file not found", "missing count file rejected with cache enabled"
)

# ---- 4. direct bypass mode off ----------------------------------------------
off_cache <- file.path(work, "cache_off")
off <- read_counts_validated_cached(
  c("S1", "S2", "S3"), root, nz_dir, ".txt",
  context = "test", cache_mode = "off", cache_dir = off_cache
)
assert_true(identical(attr(off, "counts_cache")$status, "disabled"), "off mode status disabled")
assert_true(isFALSE(attr(off, "counts_cache")$enabled), "off mode enabled=FALSE")
same_counts(off, direct, "off mode vs direct")
assert_true(!dir.exists(off_cache), "off mode does not create cache directory")

# CLI/config mode resolution
assert_true(identical(normalize_counts_cache_mode("auto"), "auto"), "mode auto")
assert_true(identical(normalize_counts_cache_mode("ON"), "on"), "mode on normalized")
assert_true(identical(normalize_counts_cache_mode("false"), "off"), "mode false -> off")
expect_error(normalize_counts_cache_mode("maybe"), "Unknown counts cache mode", "bad mode rejected")
assert_true(identical(resolve_counts_cache_mode(list(), default = "auto"), "auto"),
            "default cache mode auto")
assert_true(identical(resolve_counts_cache_mode(list("no-counts-cache" = "TRUE")), "off"),
            "--no-counts-cache disables cache")
assert_true(identical(resolve_counts_cache_mode(list("counts-cache" = "on")), "on"),
            "--counts-cache on honoured")

# ---- 5. atomic publish / concurrent publisher / hidden temp ignored --------
atomic_cache <- file.path(work, "cache_atomic")
a_dir <- make_counts_dir("counts_atomic")
a_miss <- read_counts_validated_cached(c("S1", "S2", "S3"), root, a_dir, ".txt",
                                       context = "test", cache_mode = "auto",
                                       cache_dir = atomic_cache)
a_key <- attr(a_miss, "counts_cache")$cache_key
fp_atomic <- counts_cache_build_fingerprint(c("S1", "S2", "S3"), root, a_dir, ".txt")
pub_again <- counts_cache_publish(
  atomic_cache, fp_atomic, a_miss, attr(a_miss, "counts_validation")
)
assert_true(isTRUE(pub_again$ok), "publishing existing key succeeds without replacing it")
assert_true(isTRUE(pub_again$raced), "existing entry reported as concurrent/raced")
assert_true(identical(sort(list.files(atomic_cache, all.files = TRUE, no.. = TRUE)), a_key),
            "concurrent publish leaves no temporary directories")
# hidden temp directory is never treated as a cache entry
dir.create(file.path(atomic_cache, ".tmp-stale-123"))
hidden_hit <- read_counts_validated_cached(c("S1", "S2", "S3"), root, a_dir, ".txt",
                                           context = "test", cache_mode = "auto",
                                           cache_dir = atomic_cache)
assert_true(identical(attr(hidden_hit, "counts_cache")$status, "hit") &&
              identical(attr(hidden_hit, "counts_cache")$cache_key, a_key),
            "hidden temporary directory does not affect cache hit")

# ---- 6. adaptive auto policy (issue #59) ------------------------------------
policy_dir <- make_counts_dir("counts_policy")
policy_stats <- counts_cache_input_stats(c("S1", "S2", "S3"), root, policy_dir, ".txt")
assert_true(identical(policy_stats$input_files, 3L) &&
              is.finite(policy_stats$input_bytes) && policy_stats$input_bytes > 0,
            "input stats measure files/bytes before fingerprinting")
fp_policy <- counts_cache_build_fingerprint(c("S1", "S2", "S3"), root, policy_dir, ".txt")
assert_true(identical(as.numeric(policy_stats$input_bytes), as.numeric(fp_policy$input_bytes)),
            "input stats bytes match fingerprint input bytes")
policy_direct <- read_counts_validated(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                                       context = "test")

# Default auto: small input (<64 KiB) bypasses cache without creating store.
policy_cache <- file.path(work, "cache_policy_bypass")
byp <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                       context = "test", cache_mode = "auto",
                       cache_dir = policy_cache)
info_byp <- attr(byp, "counts_cache")
assert_true(identical(info_byp$status, "bypassed"), "small auto input status bypassed")
assert_true(identical(info_byp$mode, "auto") && isTRUE(info_byp$enabled),
            "bypassed auto still records mode=auto enabled=TRUE")
assert_true(isFALSE(info_byp$published) && is.null(info_byp$cache_key) &&
              is.null(info_byp$cache_entry) && identical(info_byp$cache_bytes, 0),
            "bypassed auto does not publish or reference cache entry")
assert_true(grepl("bypassed cache for small input", info_byp$reason, fixed = TRUE),
            "bypass reason explicit")
assert_true(is.list(info_byp$auto_policy) &&
              identical(info_byp$auto_policy$decision, "bypass_small_input") &&
              identical(info_byp$auto_policy$policy_version, COUNTS_CACHE_AUTO_POLICY_VERSION) &&
              isTRUE(info_byp$auto_policy$use_cache == FALSE) &&
              identical(as.numeric(info_byp$auto_policy$threshold_bytes),
                        as.numeric(COUNTS_CACHE_AUTO_SMALL_MAX_BYTES)) &&
              identical(as.numeric(info_byp$auto_policy$input_bytes),
                        as.numeric(policy_stats$input_bytes)),
            "structured auto_policy decision recorded")
assert_true(is.numeric(info_byp$input_bytes) && info_byp$input_bytes > 0 &&
              identical(as.integer(info_byp$input_files), 3L),
            "bypass status records input stats")
dec_parity <- counts_cache_auto_policy_decision(
  policy_stats, mode = "auto", auto_max_bytes = COUNTS_CACHE_AUTO_SMALL_MAX_BYTES
)
assert_true(identical(info_byp$auto_policy, dec_parity),
            "inline bypass auto_policy matches helper decision")
assert_true(is.character(info_byp$auto_policy_hint) &&
              grepl("small input", info_byp$auto_policy_hint, fixed = TRUE),
            "small input policy hint recorded")
same_counts(byp, policy_direct, "bypass vs direct")
assert_true(!dir.exists(policy_cache),
            "auto bypass does not create cache directory or entries")

# Same sample keeps bypassing (deterministic, no cache publication).
byp2 <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                        context = "test", cache_mode = "auto",
                        cache_dir = policy_cache)
assert_true(identical(attr(byp2, "counts_cache")$status, "bypassed"),
            "small auto bypass is deterministic on repeat")
same_counts(byp2, policy_direct, "repeat bypass vs direct")
assert_true(!dir.exists(policy_cache), "repeat bypass still writes nothing")

# Threshold boundary: strictly below bypasses; equal uses cache.
policy_cache_eq <- file.path(work, "cache_policy_equal")
eq <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                      context = "test", cache_mode = "auto",
                      cache_dir = policy_cache_eq,
                      auto_max_bytes = policy_stats$input_bytes)
info_eq <- attr(eq, "counts_cache")
assert_true(identical(info_eq$status, "miss"),
            "input_bytes == threshold uses cache (miss)")
assert_true(isTRUE(info_eq$published) && !is.null(info_eq$cache_key),
            "threshold-equal input publishes cache")
assert_true(identical(info_eq$auto_policy$decision, "use_cache_above_threshold") &&
              identical(as.numeric(info_eq$auto_policy$threshold_bytes),
                        as.numeric(policy_stats$input_bytes)),
            "threshold-equal auto policy records cache use")
eq_hit <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                          context = "test", cache_mode = "auto",
                          cache_dir = policy_cache_eq,
                          auto_max_bytes = policy_stats$input_bytes)
assert_true(identical(attr(eq_hit, "counts_cache")$status, "hit"),
            "threshold-equal repeat hits cache")
same_counts(eq_hit, policy_direct, "threshold-equal hit")

# One byte above input size bypasses.
above <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                         context = "test", cache_mode = "auto",
                         cache_dir = policy_cache_eq,
                         auto_max_bytes = policy_stats$input_bytes + 1)
assert_true(identical(attr(above, "counts_cache")$status, "bypassed"),
            "threshold above input size bypasses even with existing entry")
assert_true(identical(as.numeric(attr(above, "counts_cache")$auto_policy$threshold_bytes),
                      as.numeric(policy_stats$input_bytes + 1)),
            "custom threshold recorded")

# Explicit on ignores size threshold and always uses/requires cache.
on_cache <- file.path(work, "cache_policy_on")
on1 <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                       context = "test", cache_mode = "on",
                       cache_dir = on_cache, auto_max_bytes = 1e9)
info_on1 <- attr(on1, "counts_cache")
assert_true(identical(info_on1$status, "miss") && isTRUE(info_on1$published),
            "explicit on uses cache for small input despite threshold")
assert_true(is.null(info_on1$auto_policy), "explicit on has no auto policy decision")
on2 <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                       context = "test", cache_mode = "on",
                       cache_dir = on_cache, auto_max_bytes = 1e9)
assert_true(identical(attr(on2, "counts_cache")$status, "hit"),
            "explicit on second read hits")
same_counts(on2, policy_direct, "explicit on hit")

# Explicit off ignores cache even for small input.
off_small_cache <- file.path(work, "cache_policy_off")
off_small <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                             context = "test", cache_mode = "off",
                             cache_dir = off_small_cache)
assert_true(identical(attr(off_small, "counts_cache")$status, "disabled") &&
              is.null(attr(off_small, "counts_cache")$auto_policy),
            "explicit off status disabled with no auto policy")
assert_true(!dir.exists(off_small_cache), "explicit off creates no cache directory")
same_counts(off_small, policy_direct, "explicit off vs direct")

# Threshold 0 disables the small-input bypass.
zero_cache <- file.path(work, "cache_policy_zero")
z1 <- .cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                      context = "test", cache_mode = "auto",
                      cache_dir = zero_cache, auto_max_bytes = 0)
assert_true(identical(attr(z1, "counts_cache")$status, "miss") &&
              isTRUE(attr(z1, "counts_cache")$published),
            "auto_max_bytes=0 disables bypass")
assert_true(identical(attr(z1, "counts_cache")$auto_policy$decision,
                      "use_cache_above_threshold"),
            "auto threshold 0 records cache decision")

# Table mode stats and bypass.
policy_table <- file.path(work, "cache_policy_table")
tab_byp <- .cached_default(c("S3", "S1"), root, policy_dir, ".txt",
                           counts_table = table_path, context = "test",
                           cache_mode = "auto", cache_dir = policy_table)
assert_true(identical(attr(tab_byp, "counts_cache")$status, "bypassed"),
            "small counts.table input bypasses auto cache")
assert_true(identical(as.integer(attr(tab_byp, "counts_cache")$auto_policy$input_files), 1L),
            "table bypass records one input file")
assert_true(!dir.exists(policy_table), "table bypass creates no cache directory")

# Policy decision and CLI threshold resolution helpers.
dec_small <- counts_cache_auto_policy_decision(policy_stats, mode = "auto")
assert_true(isFALSE(dec_small$use_cache) &&
              identical(dec_small$decision, "bypass_small_input") &&
              identical(as.numeric(dec_small$threshold_bytes),
                        as.numeric(COUNTS_CACHE_AUTO_SMALL_MAX_BYTES)),
            "decision helper bypasses small auto input using default threshold")
dec_large <- counts_cache_auto_policy_decision(
  list(input_files = 1L, input_bytes = 65536, mode = "per_sample"),
  mode = "auto", auto_max_bytes = 65536
)
assert_true(isTRUE(dec_large$use_cache) &&
              identical(dec_large$decision, "use_cache_above_threshold"),
            "decision helper uses cache at threshold")
dec_on <- counts_cache_auto_policy_decision(policy_stats, mode = "on",
                                            auto_max_bytes = 1e9)
assert_true(isTRUE(dec_on$use_cache) && identical(dec_on$decision, "explicit_on_use_cache"),
            "decision helper explicit on")
dec_off <- counts_cache_auto_policy_decision(policy_stats, mode = "off")
assert_true(isFALSE(dec_off$use_cache) && identical(dec_off$decision, "explicit_off"),
            "decision helper explicit off")
assert_true(identical(resolve_counts_cache_auto_max_bytes(list()), 1048576),
            "default auto max bytes is 1048576 (1 MiB)")
assert_true(identical(resolve_counts_cache_auto_max_bytes(
  list("counts-cache-auto-max-bytes" = "1024")), 1024),
  "CLI auto max bytes parsed")
assert_true(identical(resolve_counts_cache_auto_max_bytes(
  list("counts-cache-auto-max-bytes" = "0")), 0),
  "CLI auto max bytes 0 accepted")
expect_error(counts_cache_auto_policy_decision(policy_stats, mode = "auto",
                                               auto_max_bytes = -1),
             "non-negative", "negative threshold rejected")
expect_error(resolve_counts_cache_auto_max_bytes(
  list("counts-cache-auto-max-bytes" = "abc")),
  "Invalid --counts-cache-auto-max-bytes", "invalid CLI threshold rejected")
expect_error(.cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                             context = "test", cache_mode = "auto",
                             cache_dir = policy_cache, auto_max_bytes = -5),
             "non-negative", "invalid read threshold rejected")
expect_error(.cached_default(c("S1", "S2", "S3"), root, policy_dir, ".txt",
                             context = "test", cache_mode = "auto",
                             cache_dir = policy_cache, auto_max_bytes = TRUE),
             "non-negative", "logical threshold rejected")
assert_true(!dir.exists(policy_cache), "rejected threshold call writes nothing")

cat("OK: R counts cache tests passed (", work, ")\n", sep = "")
