# Shared validated raw-counts cache (issue #10).
#
# Caches ONLY the validated raw counts matrix (post fractional-policy handling)
# and its validation report; design-dependent filtering, CPM/normalization and
# annotation stay local to each model/QC/WGCNA step.
#
# Cache key / fingerprint components:
#   * cache schema version and reader version + SHA-256 of count_io.R and
#     count_cache.R (when source files are available under root);
#   * fingerprints (normalized path, size, mtime, content hash) of the input
#     count file(s) actually used for every requested sample, respecting
#     direct-file precedence over merged parts and the configured merge
#     separator;
#   * ordered sample mapping (sample names, direct file vs merged parts,
#     ordered parts/files; table column mapping for counts.table);
#   * merge policy (separator + direct-file precedence), fractional policy and
#     the effective counts config (dir/suffix/table);
#   * hash algorithm (SHA-256 via digest when installed, explicit MD5 fallback
#     recorded in the key/manifest when digest is unavailable).
#
# Storage: <root>/resources/cache/counts/<cache_key>/ with matrix.rds and
# manifest.json (or $RTRANS_COUNTS_CACHE_DIR / explicit cache_dir for isolated
# tests/benchmarks).  Entries are written into a hidden temporary directory in
# the same store and published with an atomic directory rename; readers only
# ever look at the final directory.  Concurrent writers may both compute the
# entry; the loser cleans its temporary directory and reuses the winner's
# entry.  Hidden .tmp-*/.invalid-* directories are never treated as cache hits.
#
# On load the manifest key/fingerprint, reader identity, matrix checksum,
# dimensions, sample order and gene-order checksum are verified.  Behavior for
# invalid/corrupt entries or I/O failures:
#   * mode "auto" (default): warn explicitly, fall back to the direct validated
#     read (read_counts_validated), attempt to quarantine/repair the invalid
#     entry and record status="fallback" + reason in the returned
#     `counts_cache` attribute (written to step manifests/logs);
#   * mode "on": stop with an explicit error instead of falling back;
#   * mode "off": bypass cache entirely (direct validated read only, no reads
#     or writes in the cache directory), status="disabled".
#
# Adaptive `auto` policy (issue #59): before hashing/fingerprinting inputs,
# `auto` resolves the actual source files and measures their total size.  If
# the total input size is below the threshold (default 1 MiB = 1048576 bytes,
# COUNTS_CACHE_AUTO_SMALL_MAX_BYTES, configurable via
# `counts.cache_auto_max_bytes` / `--counts-cache-auto-max-bytes` /
# `read_counts_validated_cached(auto_max_bytes=...)`), `auto` performs a direct
# validated read without cache fingerprinting, publication or writes and
# records status="bypassed" with an explicit reason and structured
# `auto_policy` block.  This follows the measured benchmark (issue #10/#35/#59,
# docs/cache_management.md): below ~1 MiB cache hashing/publication overhead
# exceeds reuse even for overlapping consumers, and disjoint workloads pay it
# with no hits; at ~2.5 MiB overlapping consumers are neutral-to-slightly
# faster with cache hits (pooled median elapsed ratio ~0.965).
# Inputs at/above the threshold use the normal cache lookup/publish/fallback
# path.  Explicit `"on"` always uses/requires the cache regardless of size;
# `"off"` never touches it.
#
# Modes come from config `counts.cache: auto|on|off`, CLI `--counts-cache
# <auto|on|off>` / `--no-counts-cache` (or `RTRANS_COUNTS_CACHE_DIR` for the
# storage location, mainly for tests/benchmarks).

COUNTS_CACHE_SCHEMA_VERSION <- 1L
COUNTS_CACHE_READER_VERSION <- "1"
COUNTS_CACHE_MERGE_PRECEDENCE <- "direct_file_over_merged_parts"
COUNTS_CACHE_AUTO_POLICY_VERSION <- "bypass_small_input_v1"
COUNTS_CACHE_AUTO_SMALL_MAX_BYTES <- 1048576

counts_cache_as_chr <- function(x) {
  if (is.null(x) || !length(x)) return("")
  v <- as.character(x)[1]
  if (is.na(v)) "" else v
}

# Short-lived reader marker created while a cache entry is being loaded.  The
# Python lifecycle tool (rtrans_core.cache.prune_cache / bin/rtrans-cache.py)
# skips entries with active .in-use-<pid>-* markers.
counts_cache_lock_acquire <- function(entry) {
  if (!dir.exists(entry)) return(NULL)
  token <- paste(sample(c(letters, 0:9), 8L, replace = TRUE), collapse = "")
  marker <- file.path(entry, sprintf(".in-use-%d-%s", Sys.getpid(), token))
  ok <- tryCatch(file.create(marker), error = function(e) FALSE)
  if (isTRUE(ok)) marker else NULL
}

counts_cache_lock_release <- function(marker) {
  if (!is.null(marker) && file.exists(marker)) {
    suppressWarnings(unlink(marker, force = TRUE))
  }
  invisible(TRUE)
}

counts_cache_norm_path <- function(path) {
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

counts_cache_display_path <- function(root, path) {
  rp <- counts_cache_norm_path(root)
  pp <- counts_cache_norm_path(path)
  prefix <- paste0(sub("/+$", "", rp), "/")
  if (startsWith(pp, prefix)) substring(pp, nchar(prefix) + 1L) else pp
}

counts_cache_default_hash_algorithm <- function() {
  if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5"
}

counts_cache_hash_text <- function(text, algorithm = counts_cache_default_hash_algorithm()) {
  text <- enc2utf8(paste(as.character(text), collapse = ""))
  if (identical(algorithm, "sha256")) {
    if (!requireNamespace("digest", quietly = TRUE)) {
      stop("Package digest is required for sha256 counts cache fingerprints")
    }
    return(list(value = as.character(digest::digest(object = text, algo = "sha256",
                                                    serialize = FALSE)),
                algorithm = "sha256"))
  }
  if (identical(algorithm, "md5")) {
    tf <- tempfile("rtrans_counts_hash_")
    on.exit(unlink(tf, force = TRUE), add = TRUE)
    con <- file(tf, open = "wb")
    writeBin(charToRaw(text), con)
    close(con)
    return(list(value = unname(as.character(tools::md5sum(tf))), algorithm = "md5"))
  }
  stop("Unsupported counts cache hash algorithm: ", algorithm)
}

counts_cache_hash_file <- function(path, algorithm = counts_cache_default_hash_algorithm()) {
  if (!file.exists(path)) stop("File not found for counts cache fingerprint: ", path)
  if (identical(algorithm, "sha256")) {
    if (!requireNamespace("digest", quietly = TRUE)) {
      stop("Package digest is required for sha256 counts cache fingerprints")
    }
    return(list(value = as.character(digest::digest(object = path, file = TRUE,
                                                    algo = "sha256")),
                algorithm = "sha256"))
  }
  if (identical(algorithm, "md5")) {
    return(list(value = unname(as.character(tools::md5sum(path))), algorithm = "md5"))
  }
  stop("Unsupported counts cache hash algorithm: ", algorithm)
}

counts_cache_canonical_json <- function(x) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package jsonlite is required for the counts cache")
  }
  as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null",
                                digits = NA, pretty = FALSE))
}

counts_cache_write_json <- function(x, path) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package jsonlite is required for the counts cache")
  }
  jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, null = "null",
                       na = "null")
  invisible(path)
}

normalize_counts_cache_mode <- function(mode = "auto") {
  if (is.null(mode) || !length(mode)) return("auto")
  raw <- as.character(mode)[1]
  if (is.na(raw)) return("auto")
  key <- tolower(trimws(raw))
  if (key %in% c("", "auto")) return("auto")
  if (key %in% c("on", "true", "1", "yes", "y")) return("on")
  if (key %in% c("off", "false", "0", "no", "n")) return("off")
  stop("Unknown counts cache mode '", raw, "'; expected 'auto', 'on' or 'off'")
}

resolve_counts_cache_mode <- function(args, default = "auto") {
  if (!is.null(args[["no-counts-cache"]]) &&
      tolower(counts_cache_as_chr(args[["no-counts-cache"]])) %in% c("true", "1", "yes", "y")) {
    return("off")
  }
  if (!is.null(args[["counts-cache"]])) {
    return(normalize_counts_cache_mode(args[["counts-cache"]]))
  }
  normalize_counts_cache_mode(default)
}

counts_cache_auto_max_bytes_value <- function(auto_max_bytes = NULL) {
  if (is.null(auto_max_bytes) || !length(auto_max_bytes)) {
    return(COUNTS_CACHE_AUTO_SMALL_MAX_BYTES)
  }
  raw <- auto_max_bytes[[1]]
  v <- suppressWarnings(as.numeric(raw))
  if (is.logical(raw) || is.na(v) || !is.finite(v) || v < 0) {
    stop("Invalid counts cache auto max bytes threshold '", as.character(raw)[1],
         "'; expected a non-negative finite number of bytes")
  }
  v
}

resolve_counts_cache_auto_max_bytes <- function(args, default = COUNTS_CACHE_AUTO_SMALL_MAX_BYTES) {
  default_val <- counts_cache_auto_max_bytes_value(default)
  if (is.null(args[["counts-cache-auto-max-bytes"]])) return(default_val)
  raw <- trimws(counts_cache_as_chr(args[["counts-cache-auto-max-bytes"]]))
  if (!nzchar(raw)) return(default_val)
  v <- suppressWarnings(as.numeric(raw))
  if (is.na(v) || !is.finite(v) || v < 0) {
    stop("Invalid --counts-cache-auto-max-bytes '", raw,
         "'; expected a non-negative finite number of bytes")
  }
  v
}

counts_cache_dir <- function(root, cache_dir = NULL) {
  if (!is.null(cache_dir) && length(cache_dir) && nzchar(counts_cache_as_chr(cache_dir))) {
    return(counts_cache_as_chr(cache_dir))
  }
  env <- Sys.getenv("RTRANS_COUNTS_CACHE_DIR", unset = "")
  if (nzchar(env)) return(env)
  file.path(root, "resources", "cache", "counts")
}

counts_cache_reader_identity <- function(root = NULL, reader_version = NULL,
                                         hash_algorithm = counts_cache_default_hash_algorithm()) {
  explicit <- if (is.null(reader_version)) {
    COUNTS_CACHE_READER_VERSION
  } else {
    as.character(reader_version)[1]
  }
  io_hash <- NULL
  cache_hash <- NULL
  if (!is.null(root)) {
    f_io <- file.path(root, "workflow", "scripts", "count_io.R")
    f_cache <- file.path(root, "workflow", "scripts", "count_cache.R")
    if (file.exists(f_io)) {
      io_hash <- tryCatch(counts_cache_hash_file(f_io, algorithm = hash_algorithm)$value,
                          error = function(e) NULL)
    }
    if (file.exists(f_cache)) {
      cache_hash <- tryCatch(counts_cache_hash_file(f_cache, algorithm = hash_algorithm)$value,
                             error = function(e) NULL)
    }
  }
  list(
    schema_version = COUNTS_CACHE_SCHEMA_VERSION,
    reader_version = explicit,
    count_io_reader_version = if (exists("COUNT_IO_READER_VERSION", inherits = TRUE)) {
      as.character(get("COUNT_IO_READER_VERSION", inherits = TRUE))[1]
    } else NULL,
    count_io_sha256 = io_hash,
    count_cache_sha256 = cache_hash
  )
}

counts_cache_file_fingerprint <- function(path, algorithm) {
  if (!file.exists(path)) stop("Counts file not found: ", path)
  info <- file.info(path)
  if (is.na(info$size) || is.na(info$mtime)) {
    stop("Cannot stat counts file for cache fingerprint: ", path)
  }
  h <- counts_cache_hash_file(path, algorithm = algorithm)
  list(
    path = counts_cache_norm_path(path),
    size = as.numeric(info$size),
    mtime = sprintf("%.6f", as.numeric(info$mtime)),
    content_hash = h$value,
    hash_algorithm = h$algorithm
  )
}

# Cheap source-size inspection used by the adaptive auto policy before any
# content hashing/fingerprinting.  Resolves the same direct-file/merged-parts
# precedence as read_counts_validated() and counts_cache_build_fingerprint(),
# but only stats files.
counts_cache_input_stats <- function(samples_keep, root, counts_dir, counts_suffix,
                                     counts_table = NULL, merge_sep = ",") {
  samples_keep <- as.character(samples_keep)
  if (!length(samples_keep)) stop("No samples requested for counts cache policy")
  merge_sep <- normalize_merge_separator(merge_sep)
  counts_dir_val <- if (is.null(counts_dir)) NULL else as.character(counts_dir)[1]
  counts_suffix_val <- if (is.null(counts_suffix)) NULL else as.character(counts_suffix)[1]
  has_table <- !is.null(counts_table) && length(counts_table) == 1L &&
    !is.na(counts_table) && nzchar(as.character(counts_table)) &&
    as.character(counts_table) != "null"
  if (has_table) {
    table_path <- resolve_counts_path(root, as.character(counts_table)[1])
    if (!file.exists(table_path)) stop("Counts table not found: ", table_path)
    info <- file.info(table_path)
    if (is.na(info$size)) stop("Cannot stat counts table for cache policy: ", table_path)
    return(list(mode = "table", input_files = 1L, input_bytes = as.numeric(info$size)))
  }
  cdir <- if (is.null(counts_dir_val) || !nzchar(counts_dir_val)) "counts_data" else counts_dir_val
  sfx <- if (is.null(counts_suffix_val) || !nzchar(counts_suffix_val)) ".txt" else counts_suffix_val
  counts_abs <- resolve_counts_path(root, cdir)
  sources <- resolve_per_sample_sources(counts_abs, samples_keep, sfx, merge_sep = merge_sep)
  unique_paths <- unique(unlist(lapply(sources, function(src) as.character(src$files)),
                                use.names = FALSE))
  missing_files <- unique_paths[!file.exists(unique_paths)]
  if (length(missing_files)) {
    stop("Counts file not found: ", missing_files[1])
  }
  sizes <- vapply(unique_paths, function(p) {
    sz <- file.info(p)$size
    if (is.na(sz)) stop("Cannot stat counts file for cache policy: ", p)
    as.numeric(sz)
  }, numeric(1))
  list(mode = "per_sample", input_files = length(unique_paths),
       input_bytes = sum(sizes))
}

counts_cache_auto_policy_decision <- function(input_stats, mode = "auto",
                                              auto_max_bytes = COUNTS_CACHE_AUTO_SMALL_MAX_BYTES,
                                              policy_version = COUNTS_CACHE_AUTO_POLICY_VERSION) {
  mode <- normalize_counts_cache_mode(mode)
  threshold <- counts_cache_auto_max_bytes_value(auto_max_bytes)
  input_bytes <- input_stats$input_bytes
  input_files <- input_stats$input_files
  if (is.null(input_bytes) || length(input_bytes) != 1L ||
      is.na(input_bytes) || !is.finite(input_bytes) || input_bytes < 0) {
    stop("Invalid input byte count for counts cache policy decision")
  }
  base <- list(
    policy_version = policy_version,
    threshold_bytes = threshold,
    input_bytes = as.numeric(input_bytes),
    input_files = as.integer(input_files),
    source_mode = counts_cache_as_chr(input_stats$mode)
  )
  if (identical(mode, "off")) {
    return(c(base, list(
      use_cache = FALSE,
      decision = "explicit_off",
      reason = "counts.cache=off: cache bypassed by explicit configuration; direct validated read used"
    )))
  }
  if (identical(mode, "auto") && as.numeric(input_bytes) < threshold) {
    return(c(base, list(
      use_cache = FALSE,
      decision = "bypass_small_input",
      reason = sprintf(paste0(
        "counts.cache=auto bypassed cache for small input (%s bytes < %s-byte threshold): ",
        "direct validated read used without cache fingerprint/publication; ",
        "benchmark issue #59 shows cache overhead exceeds reuse for small inputs ",
        "(use counts.cache: on to force caching, off for explicit direct reads)"),
        format(input_bytes, scientific = FALSE, trim = TRUE),
        format(threshold, scientific = FALSE, trim = TRUE))
    )))
  }
  c(base, list(
    use_cache = TRUE,
    decision = if (identical(mode, "on")) "explicit_on_use_cache" else "use_cache_above_threshold",
    reason = if (identical(mode, "auto")) {
      sprintf("counts.cache=auto uses cache: input %s bytes >= %s-byte threshold",
              format(input_bytes, scientific = FALSE, trim = TRUE),
              format(threshold, scientific = FALSE, trim = TRUE))
    } else NULL
  ))
}

counts_cache_build_fingerprint <- function(samples_keep, root, counts_dir, counts_suffix,
                                           counts_table = NULL, merge_sep = ",",
                                           fractional_policy = "reject",
                                           reader_version = NULL,
                                           hash_algorithm = NULL) {
  samples_keep <- as.character(samples_keep)
  merge_sep <- normalize_merge_separator(merge_sep)
  fractional_policy <- normalize_fractional_policy(fractional_policy)
  if (is.null(hash_algorithm)) hash_algorithm <- counts_cache_default_hash_algorithm()
  reader_identity <- counts_cache_reader_identity(root, reader_version = reader_version,
                                                  hash_algorithm = hash_algorithm)
  counts_dir_val <- if (is.null(counts_dir)) NULL else as.character(counts_dir)[1]
  counts_suffix_val <- if (is.null(counts_suffix)) NULL else as.character(counts_suffix)[1]
  has_table <- !is.null(counts_table) && length(counts_table) == 1L &&
    !is.na(counts_table) && nzchar(as.character(counts_table)) &&
    as.character(counts_table) != "null"
  table_val <- if (has_table) as.character(counts_table)[1] else NULL

  if (has_table) {
    table_path <- resolve_counts_path(root, table_val)
    if (!file.exists(table_path)) stop("Counts table not found: ", table_path)
    file_fp <- counts_cache_file_fingerprint(table_path, algorithm = hash_algorithm)
    source_info <- list(
      mode = "table",
      counts_dir = counts_dir_val,
      counts_suffix = counts_suffix_val,
      table = table_val,
      table_path = counts_cache_norm_path(table_path),
      file = file_fp
    )
    sample_map <- lapply(samples_keep, function(s) {
      list(sample = s, kind = "table_column", column = s)
    })
    input_files <- 1L
    input_bytes <- as.numeric(file_fp$size)
    effective_dir <- counts_dir_val
    effective_suffix <- counts_suffix_val
  } else {
    cdir <- if (is.null(counts_dir_val) || !nzchar(counts_dir_val)) "counts_data" else counts_dir_val
    sfx <- if (is.null(counts_suffix_val) || !nzchar(counts_suffix_val)) ".txt" else counts_suffix_val
    counts_abs <- resolve_counts_path(root, cdir)
    sources <- resolve_per_sample_sources(counts_abs, samples_keep, sfx, merge_sep = merge_sep)
    unique_paths <- unique(unlist(lapply(sources, function(src) as.character(src$files)),
                                  use.names = FALSE))
    fp_entries <- lapply(unique_paths, function(p) {
      counts_cache_file_fingerprint(p, algorithm = hash_algorithm)
    })
    sample_map <- lapply(sources, function(src) {
      files <- as.character(src$files)
      fp_idx <- match(files, unique_paths)
      list(
        sample = src$sample,
        kind = src$kind,
        parts = as.list(as.character(src$parts)),
        files = lapply(fp_idx, function(i) fp_entries[[i]])
      )
    })
    source_info <- list(
      mode = "per_sample",
      counts_dir = counts_dir_val,
      counts_suffix = counts_suffix_val,
      table = NULL,
      counts_dir_abs = counts_cache_norm_path(counts_abs),
      effective_dir = cdir,
      effective_suffix = sfx
    )
    input_files <- length(unique_paths)
    input_bytes <- sum(vapply(unique_paths, function(p) {
      as.numeric(file.info(p)$size)
    }, numeric(1)))
    effective_dir <- cdir
    effective_suffix <- sfx
  }

  fingerprint <- list(
    cache_schema_version = COUNTS_CACHE_SCHEMA_VERSION,
    reader = reader_identity,
    hash_algorithm = hash_algorithm,
    source = source_info,
    samples = as.list(samples_keep),
    sample_map = sample_map,
    merge_policy = list(
      separator = merge_sep,
      direct_precedence = COUNTS_CACHE_MERGE_PRECEDENCE
    ),
    fractional_policy = fractional_policy,
    counts_config = list(
      dir = counts_dir_val,
      suffix = counts_suffix_val,
      table = table_val,
      effective_dir = effective_dir,
      effective_suffix = effective_suffix
    )
  )
  fp_json <- counts_cache_canonical_json(fingerprint)
  h <- counts_cache_hash_text(fp_json, algorithm = hash_algorithm)
  list(
    key = h$value,
    fingerprint = fingerprint,
    fingerprint_json = fp_json,
    hash_algorithm = h$algorithm,
    reader_identity = reader_identity,
    merge_sep = merge_sep,
    fractional_policy = fractional_policy,
    input_files = input_files,
    input_bytes = input_bytes
  )
}

counts_cache_genes_sha256 <- function(genes, algorithm) {
  counts_cache_hash_text(paste(as.character(genes), collapse = "\n"),
                         algorithm = algorithm)$value
}

counts_cache_entry_bytes <- function(entry) {
  if (!dir.exists(entry)) return(0)
  fs <- list.files(entry, full.names = TRUE, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  fs <- fs[!dir.exists(fs)]
  if (!length(fs)) return(0)
  sizes <- file.info(fs)$size
  sum(as.numeric(sizes[!is.na(sizes)]))
}

counts_cache_load <- function(cache_root, fp_info, samples_keep) {
  key <- fp_info$key
  entry <- file.path(cache_root, key)
  fail <- function(reason) {
    list(ok = FALSE, invalid = TRUE, reason = reason, entry = entry)
  }
  if (!dir.exists(entry)) {
    return(list(ok = FALSE, invalid = FALSE, reason = "cache entry not found", entry = entry))
  }
  lock_marker <- counts_cache_lock_acquire(entry)
  if (!is.null(lock_marker)) {
    on.exit(counts_cache_lock_release(lock_marker), add = TRUE)
  }
  manifest_path <- file.path(entry, "manifest.json")
  matrix_path <- file.path(entry, "matrix.rds")
  if (!file.exists(manifest_path) || !file.exists(matrix_path)) {
    return(fail("incomplete cache entry (manifest.json or matrix.rds missing)"))
  }
  manifest <- tryCatch(
    jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
    error = function(e) e
  )
  if (inherits(manifest, "error") || !is.list(manifest)) {
    return(fail(paste0("cannot parse cache manifest: ",
                       if (inherits(manifest, "error")) conditionMessage(manifest)
                       else "not a JSON object")))
  }
  if (!identical(counts_cache_as_chr(manifest$cache_key), key)) {
    return(fail("cache manifest key does not match requested key"))
  }
  if (!identical(counts_cache_as_chr(manifest$schema_version),
                 as.character(COUNTS_CACHE_SCHEMA_VERSION))) {
    return(fail("cache manifest schema_version mismatch"))
  }
  if (!identical(counts_cache_as_chr(manifest$fingerprint_json),
                 fp_info$fingerprint_json)) {
    return(fail("cache manifest fingerprint does not match current inputs"))
  }
  if (!identical(counts_cache_as_chr(manifest$reader_version),
                 counts_cache_as_chr(fp_info$reader_identity$reader_version))) {
    return(fail("cache manifest reader_version mismatch"))
  }
  if (!identical(counts_cache_as_chr(manifest$hash_algorithm),
                 counts_cache_as_chr(fp_info$hash_algorithm))) {
    return(fail("cache manifest hash_algorithm mismatch"))
  }
  manifest_algo <- counts_cache_as_chr(manifest$hash_algorithm)
  if (!(manifest_algo %in% c("sha256", "md5"))) {
    return(fail(paste0("cache manifest has unsupported hash algorithm: ", manifest_algo)))
  }
  # Verify reader source hashes when both sides provide them.
  check_opt_hash <- function(field, current) {
    if (is.null(current)) return(TRUE)
    stored <- counts_cache_as_chr(manifest[[field]])
    if (!nzchar(stored)) return(FALSE)
    identical(stored, counts_cache_as_chr(current))
  }
  if (!check_opt_hash("count_io_sha256", fp_info$reader_identity$count_io_sha256)) {
    return(fail("cache manifest count_io.R hash mismatch"))
  }
  if (!check_opt_hash("count_cache_sha256", fp_info$reader_identity$count_cache_sha256)) {
    return(fail("cache manifest count_cache.R hash mismatch"))
  }
  if (!identical(counts_cache_as_chr(manifest$matrix_file), "matrix.rds")) {
    return(fail("cache manifest matrix_file is not matrix.rds"))
  }
  checksum <- tryCatch(
    counts_cache_hash_file(matrix_path, algorithm = manifest_algo)$value,
    error = function(e) e
  )
  if (inherits(checksum, "error")) {
    return(fail(paste0("cannot verify cache matrix checksum: ", conditionMessage(checksum))))
  }
  if (!identical(counts_cache_as_chr(checksum), counts_cache_as_chr(manifest$matrix_sha256))) {
    return(fail("cache matrix checksum mismatch"))
  }
  obj <- tryCatch(suppressWarnings(readRDS(matrix_path)), error = function(e) e)
  if (inherits(obj, "error") || !is.list(obj) || is.null(obj$matrix)) {
    return(fail(paste0("cannot read cache matrix.rds: ",
                       if (inherits(obj, "error")) conditionMessage(obj)
                       else "unexpected object structure")))
  }
  if (!identical(counts_cache_as_chr(obj$cache_key), key)) {
    return(fail("cache matrix object key mismatch"))
  }
  mat <- obj$matrix
  if (!is.matrix(mat) || !is.numeric(mat)) {
    return(fail("cached matrix is not a numeric matrix"))
  }
  if (!identical(colnames(mat), samples_keep)) {
    return(fail("cached sample order/names do not match requested samples"))
  }
  if (is.null(rownames(mat)) || length(rownames(mat)) != nrow(mat)) {
    return(fail("cached matrix has invalid gene IDs"))
  }
  if (!identical(counts_cache_as_chr(manifest$n_samples), as.character(ncol(mat)))) {
    return(fail("cached sample count does not match manifest"))
  }
  if (!identical(counts_cache_as_chr(manifest$n_genes), as.character(nrow(mat)))) {
    return(fail("cached gene count does not match manifest"))
  }
  genes_hash <- counts_cache_genes_sha256(rownames(mat), manifest_algo)
  if (!identical(genes_hash, counts_cache_as_chr(manifest$genes_sha256))) {
    return(fail("cached gene order/checksum does not match manifest"))
  }
  manifest_samples <- as.character(unlist(manifest$samples, use.names = FALSE))
  if (!identical(manifest_samples, colnames(mat))) {
    return(fail("cached sample order does not match manifest"))
  }
  cv <- obj$counts_validation
  if (is.null(cv) || !is.list(cv)) {
    return(fail("cached counts_validation report missing or invalid"))
  }
  list(ok = TRUE, invalid = FALSE, matrix = mat, counts_validation = cv,
       entry = entry, manifest = manifest)
}

counts_cache_publish <- function(cache_root, fp_info, matrix, counts_validation) {
  if (!dir.exists(cache_root)) {
    dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(cache_root)) {
    return(list(ok = FALSE, error = paste0("cannot create counts cache directory: ", cache_root)))
  }
  final <- file.path(cache_root, fp_info$key)
  existing_ok <- function() {
    existing <- counts_cache_load(cache_root, fp_info, colnames(matrix))
    isTRUE(existing$ok)
  }
  if (dir.exists(final)) {
    if (existing_ok()) {
      return(list(ok = TRUE, raced = TRUE, path = final))
    }
    return(list(ok = FALSE, path = final,
                error = "cache target directory exists but is invalid"))
  }
  tmp <- file.path(cache_root, basename(tempfile(pattern = sprintf(".tmp-%s-", fp_info$key),
                                                 tmpdir = cache_root)))
  if (!dir.create(tmp, recursive = FALSE, showWarnings = FALSE)) {
    return(list(ok = FALSE, error = paste0("cannot create temporary cache directory under ", cache_root)))
  }
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  err <- NULL
  raced <- FALSE
  ok <- tryCatch({
    mat <- matrix
    attr(mat, "counts_validation") <- NULL
    attr(mat, "counts_cache") <- NULL
    storage.mode(mat) <- "numeric"
    algorithm <- fp_info$hash_algorithm
    genes_hash <- counts_cache_genes_sha256(rownames(mat), algorithm)
    obj <- list(
      schema_version = COUNTS_CACHE_SCHEMA_VERSION,
      cache_key = fp_info$key,
      matrix = mat,
      counts_validation = counts_validation,
      samples = colnames(mat),
      genes_sha256 = genes_hash
    )
    matrix_path <- file.path(tmp, "matrix.rds")
    saveRDS(obj, matrix_path, compress = FALSE)
    if (!file.exists(matrix_path)) stop("matrix.rds was not written")
    matrix_hash <- counts_cache_hash_file(matrix_path, algorithm = algorithm)$value
    manifest <- list(
      schema_version = COUNTS_CACHE_SCHEMA_VERSION,
      kind = "rtrans_counts_cache",
      tool = "RTrans counts cache",
      created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      cache_key = fp_info$key,
      fingerprint = fp_info$fingerprint,
      fingerprint_json = fp_info$fingerprint_json,
      hash_algorithm = algorithm,
      reader_version = fp_info$reader_identity$reader_version,
      count_io_reader_version = fp_info$reader_identity$count_io_reader_version,
      count_io_sha256 = fp_info$reader_identity$count_io_sha256,
      count_cache_sha256 = fp_info$reader_identity$count_cache_sha256,
      matrix_file = "matrix.rds",
      matrix_sha256 = matrix_hash,
      samples = as.list(colnames(mat)),
      n_samples = ncol(mat),
      n_genes = nrow(mat),
      genes_sha256 = genes_hash,
      fractional_policy = fp_info$fractional_policy,
      counts_validation = counts_validation,
      input_files = fp_info$input_files,
      input_bytes = fp_info$input_bytes
    )
    counts_cache_write_json(manifest, file.path(tmp, "manifest.json"))
    renamed <- suppressWarnings(file.rename(tmp, final))
    if (!renamed) {
      if (dir.exists(final) && existing_ok()) {
        # Another process published the same key concurrently; reuse it.
        raced <<- TRUE
        TRUE
      } else if (dir.exists(final)) {
        stop("atomic rename failed: existing cache target is invalid")
      } else {
        stop("atomic rename of cache directory failed")
      }
    } else {
      TRUE
    }
  }, error = function(e) {
    err <<- conditionMessage(e)
    FALSE
  })
  if (!isTRUE(ok)) {
    return(list(ok = FALSE, error = if (is.null(err)) "unknown publish error" else err,
                path = final))
  }
  list(ok = TRUE, raced = isTRUE(raced), path = final)
}

counts_cache_quarantine_invalid <- function(entry) {
  if (!dir.exists(entry)) return(TRUE)
  quarantine <- file.path(dirname(entry),
                          basename(tempfile(pattern = paste0(".invalid-", basename(entry), "-"),
                                            tmpdir = dirname(entry))))
  moved <- suppressWarnings(file.rename(entry, quarantine))
  if (moved) {
    unlink(quarantine, recursive = TRUE, force = TRUE)
    return(TRUE)
  }
  if (!dir.exists(entry)) return(TRUE)
  unlink(entry, recursive = TRUE, force = TRUE)
  !dir.exists(entry)
}

counts_cache_status_info <- function(status, mode, root, cache_root, key, fp_info,
                                     published = FALSE, n_genes = NULL, n_samples = NULL,
                                     reason = NULL, auto_policy = NULL) {
  entry <- if (!is.null(key)) file.path(cache_root, key) else NULL
  cache_bytes <- if (!is.null(entry)) counts_cache_entry_bytes(entry) else 0
  reader_identity <- if (!is.null(fp_info$reader_identity)) fp_info$reader_identity else list()
  bypass_small <- is.list(auto_policy) &&
    identical(counts_cache_as_chr(auto_policy$decision), "bypass_small_input")
  hint <- NULL
  if (identical(mode, "auto") && !is.null(fp_info$input_bytes) &&
      is.finite(fp_info$input_bytes) &&
      (bypass_small || fp_info$input_bytes < 65536)) {
    if (bypass_small) {
      hint <- sprintf(paste0(
        "small input (%s bytes < %s-byte threshold): counts.cache=auto bypassed ",
        "cache and used the direct validated read (issue #59); use counts.cache: on ",
        "to force caching"),
        format(auto_policy$input_bytes, scientific = FALSE, trim = TRUE),
        format(auto_policy$threshold_bytes, scientific = FALSE, trim = TRUE))
    } else {
      hint <- paste0("small input (<64 KB): counts.cache=off may be faster for ",
                     "single-consumer/disjoint workloads (benchmark issue #10/#35); ",
                     "auto retains cache for cross-run/multi-consumer reuse")
    }
  }
  list(
    status = status,
    mode = mode,
    enabled = !identical(mode, "off"),
    cache_key = key,
    cache_dir = counts_cache_display_path(root, cache_root),
    cache_entry = if (!is.null(entry)) counts_cache_display_path(root, entry) else NULL,
    reader_version = reader_identity$reader_version,
    count_io_reader_version = reader_identity$count_io_reader_version,
    count_io_sha256 = reader_identity$count_io_sha256,
    count_cache_sha256 = reader_identity$count_cache_sha256,
    hash_algorithm = fp_info$hash_algorithm,
    published = isTRUE(published),
    input_files = fp_info$input_files,
    input_bytes = fp_info$input_bytes,
    cache_bytes = cache_bytes,
    n_genes = n_genes,
    n_samples = n_samples,
    auto_policy_hint = hint,
    auto_policy = auto_policy,
    reason = reason
  )
}

counts_cache_log_line <- function(info) {
  if (!is.list(info)) return("status=unknown")
  fmt <- counts_cache_as_chr
  reason <- fmt(info$reason)
  sprintf("status=%s mode=%s key=%s published=%s%s",
          if (nzchar(fmt(info$status))) fmt(info$status) else "unknown",
          fmt(info$mode), fmt(info$cache_key),
          if (isTRUE(info$published)) "true" else "false",
          if (nzchar(reason)) paste0(" reason=", reason) else "")
}

# Drop-in cached wrapper around read_counts_validated().  Returns the same
# validated numeric matrix (identical values/order and counts_validation
# attribute) plus a `counts_cache` attribute describing cache status.
read_counts_validated_cached <- function(samples_keep, root, counts_dir, counts_suffix,
                                         counts_table = NULL, merge_sep = ",",
                                         fractional_policy = "reject",
                                         context = "modern_de",
                                         cache_mode = "auto",
                                         cache_dir = NULL,
                                         reader_version = NULL,
                                         auto_max_bytes = COUNTS_CACHE_AUTO_SMALL_MAX_BYTES) {
  mode <- normalize_counts_cache_mode(cache_mode)
  cache_root <- counts_cache_dir(root, cache_dir = cache_dir)
  if (identical(mode, "off")) {
    out <- read_counts_validated(
      samples_keep, root,
      counts_dir = counts_dir,
      counts_suffix = counts_suffix,
      counts_table = counts_table,
      merge_sep = merge_sep,
      fractional_policy = fractional_policy,
      context = context
    )
    attr(out, "counts_cache") <- list(
      status = "disabled",
      mode = "off",
      enabled = FALSE,
      cache_key = NULL,
      cache_dir = counts_cache_display_path(root, cache_root),
      cache_entry = NULL,
      published = FALSE,
      input_files = NULL,
      input_bytes = NULL,
      cache_bytes = 0,
      n_genes = nrow(out),
      n_samples = ncol(out),
      auto_policy_hint = NULL,
      auto_policy = NULL,
      reason = "counts cache disabled (counts.cache=off or --counts-cache off); direct validated read used"
    )
    return(out)
  }

  auto_decision <- NULL
  if (identical(mode, "auto")) {
    # The adaptive policy check is intentionally inlined in the wrapper so a
    # small-input auto bypass does not compile/load extra cache helpers or
    # touch the cache store; the same logic is exposed via
    # counts_cache_input_stats()/counts_cache_auto_policy_decision() for tests
    # and documentation.
    auto_threshold <- if (is.null(auto_max_bytes) || !length(auto_max_bytes)) {
      COUNTS_CACHE_AUTO_SMALL_MAX_BYTES
    } else {
      raw_thr <- auto_max_bytes[[1]]
      v_thr <- suppressWarnings(as.numeric(raw_thr))
      if (is.logical(raw_thr) || is.na(v_thr) || !is.finite(v_thr) || v_thr < 0) {
        stop("Invalid counts cache auto max bytes threshold '", as.character(raw_thr)[1],
             "'; expected a non-negative finite number of bytes")
      }
      v_thr
    }
    samples_chr <- as.character(samples_keep)
    if (!length(samples_chr)) stop("No samples requested for counts cache policy")
    merge_sep_val <- normalize_merge_separator(merge_sep)
    counts_dir_val <- if (is.null(counts_dir)) NULL else as.character(counts_dir)[1]
    counts_suffix_val <- if (is.null(counts_suffix)) NULL else as.character(counts_suffix)[1]
    has_table <- !is.null(counts_table) && length(counts_table) == 1L &&
      !is.na(counts_table) && nzchar(as.character(counts_table)) &&
      as.character(counts_table) != "null"
    if (has_table) {
      table_path <- resolve_counts_path(root, as.character(counts_table)[1])
      if (!file.exists(table_path)) stop("Counts table not found: ", table_path)
      tinfo <- file.info(table_path)
      if (is.na(tinfo$size)) stop("Cannot stat counts table for cache policy: ", table_path)
      input_files_val <- 1L
      input_bytes_val <- as.numeric(tinfo$size)
      source_mode_val <- "table"
    } else {
      cdir <- if (is.null(counts_dir_val) || !nzchar(counts_dir_val)) "counts_data" else counts_dir_val
      sfx <- if (is.null(counts_suffix_val) || !nzchar(counts_suffix_val)) ".txt" else counts_suffix_val
      counts_abs <- resolve_counts_path(root, cdir)
      sources <- resolve_per_sample_sources(counts_abs, samples_chr, sfx,
                                            merge_sep = merge_sep_val)
      unique_paths <- unique(unlist(lapply(sources, function(src) as.character(src$files)),
                                    use.names = FALSE))
      missing_files <- unique_paths[!file.exists(unique_paths)]
      if (length(missing_files)) stop("Counts file not found: ", missing_files[1])
      sizes <- vapply(unique_paths, function(p) {
        sz <- file.info(p)$size
        if (is.na(sz)) stop("Cannot stat counts file for cache policy: ", p)
        as.numeric(sz)
      }, numeric(1))
      input_files_val <- length(unique_paths)
      input_bytes_val <- sum(sizes)
      source_mode_val <- "per_sample"
    }
    auto_decision <- list(
      policy_version = COUNTS_CACHE_AUTO_POLICY_VERSION,
      threshold_bytes = auto_threshold,
      input_bytes = as.numeric(input_bytes_val),
      input_files = as.integer(input_files_val),
      source_mode = source_mode_val,
      use_cache = !(as.numeric(input_bytes_val) < auto_threshold),
      decision = if (as.numeric(input_bytes_val) < auto_threshold) {
        "bypass_small_input"
      } else {
        "use_cache_above_threshold"
      },
      reason = if (as.numeric(input_bytes_val) < auto_threshold) {
        sprintf(paste0(
          "counts.cache=auto bypassed cache for small input (%s bytes < %s-byte threshold): ",
          "direct validated read used without cache fingerprint/publication; ",
          "benchmark issue #59 shows cache overhead exceeds reuse for small inputs ",
          "(use counts.cache: on to force caching, off for explicit direct reads)"),
          format(input_bytes_val, scientific = FALSE, trim = TRUE),
          format(auto_threshold, scientific = FALSE, trim = TRUE))
      } else {
        sprintf("counts.cache=auto uses cache: input %s bytes >= %s-byte threshold",
                format(input_bytes_val, scientific = FALSE, trim = TRUE),
                format(auto_threshold, scientific = FALSE, trim = TRUE))
      }
    )
    if (!isTRUE(auto_decision$use_cache)) {
      out <- read_counts_validated(
        samples_chr, root,
        counts_dir = counts_dir,
        counts_suffix = counts_suffix,
        counts_table = counts_table,
        merge_sep = merge_sep,
        fractional_policy = fractional_policy,
        context = context
      )
      reader_version_val <- if (is.null(reader_version)) {
        COUNTS_CACHE_READER_VERSION
      } else {
        as.character(reader_version)[1]
      }
      count_io_version <- if (exists("COUNT_IO_READER_VERSION", inherits = TRUE)) {
        as.character(get("COUNT_IO_READER_VERSION", inherits = TRUE))[1]
      } else NULL
      rp <- normalizePath(root, winslash = "/", mustWork = FALSE)
      pp <- normalizePath(cache_root, winslash = "/", mustWork = FALSE)
      prefix <- paste0(sub("/+$", "", rp), "/")
      cache_dir_disp <- if (startsWith(pp, prefix)) substring(pp, nchar(prefix) + 1L) else pp
      hint <- sprintf(paste0(
        "small input (%s bytes < %s-byte threshold): counts.cache=auto bypassed ",
        "cache and used the direct validated read (issue #59); use counts.cache: on ",
        "to force caching"),
        format(auto_decision$input_bytes, scientific = FALSE, trim = TRUE),
        format(auto_decision$threshold_bytes, scientific = FALSE, trim = TRUE))
      attr(out, "counts_cache") <- list(
        status = "bypassed",
        mode = mode,
        enabled = TRUE,
        cache_key = NULL,
        cache_dir = cache_dir_disp,
        cache_entry = NULL,
        reader_version = reader_version_val,
        count_io_reader_version = count_io_version,
        count_io_sha256 = NULL,
        count_cache_sha256 = NULL,
        hash_algorithm = NULL,
        published = FALSE,
        input_files = auto_decision$input_files,
        input_bytes = auto_decision$input_bytes,
        cache_bytes = 0,
        n_genes = nrow(out),
        n_samples = ncol(out),
        auto_policy_hint = hint,
        auto_policy = auto_decision,
        reason = auto_decision$reason
      )
      return(out)
    }
  }

  fp_info <- counts_cache_build_fingerprint(
    samples_keep, root,
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = counts_table,
    merge_sep = merge_sep,
    fractional_policy = fractional_policy,
    reader_version = reader_version
  )

  hit <- counts_cache_load(cache_root, fp_info, as.character(samples_keep))
  if (isTRUE(hit$ok)) {
    out <- hit$matrix
    storage.mode(out) <- "numeric"
    attr(out, "counts_validation") <- hit$counts_validation
    attr(out, "counts_cache") <- counts_cache_status_info(
      "hit", mode, root, cache_root, fp_info$key, fp_info,
      published = FALSE, n_genes = nrow(out), n_samples = ncol(out),
      auto_policy = auto_decision
    )
    return(out)
  }

  invalid <- isTRUE(hit$invalid)
  invalid_reason <- if (invalid) counts_cache_as_chr(hit$reason) else ""
  if (invalid && identical(mode, "on")) {
    stop("Counts cache entry is invalid (counts.cache=on): ", invalid_reason,
         " [", counts_cache_display_path(root, hit$entry), "]")
  }
  if (invalid) {
    warning("Counts cache entry is invalid (", invalid_reason,
            "); falling back to direct validated read and attempting repair: ",
            counts_cache_display_path(root, hit$entry), call. = FALSE)
    counts_cache_quarantine_invalid(hit$entry)
  }

  out <- read_counts_validated(
    samples_keep, root,
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = counts_table,
    merge_sep = merge_sep,
    fractional_policy = fractional_policy,
    context = context
  )
  cv <- attr(out, "counts_validation")
  pub <- counts_cache_publish(cache_root, fp_info, out, cv)
  published <- isTRUE(pub$ok)
  status <- "miss"
  reason <- NULL
  if (invalid) {
    status <- "fallback"
    reason <- paste0("invalid cache entry (", invalid_reason, ")")
    if (!published) {
      reason <- paste0(reason, "; publish failed: ", counts_cache_as_chr(pub$error))
    } else {
      reason <- paste0(reason, "; direct read used and cache republished")
    }
  } else if (!published) {
    status <- "fallback"
    reason <- paste0("cache publish failed: ", counts_cache_as_chr(pub$error))
    if (identical(mode, "on")) {
      stop("Counts cache publish failed (counts.cache=on): ", counts_cache_as_chr(pub$error))
    }
    warning("Counts cache publish failed (", counts_cache_as_chr(pub$error),
            "); direct validated read used without a cache entry", call. = FALSE)
  } else if (isTRUE(pub$raced)) {
    reason <- "another process published the same cache key concurrently"
  }
  attr(out, "counts_cache") <- counts_cache_status_info(
    status, mode, root, cache_root, fp_info$key, fp_info,
    published = published, n_genes = nrow(out), n_samples = ncol(out),
    reason = reason, auto_policy = auto_decision
  )
  out
}
