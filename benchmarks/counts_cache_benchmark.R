#!/usr/bin/env Rscript
# Micro-benchmark helper for the shared validated raw-counts cache (issue #10).
#
# Executed once per consumer (in a fresh R process) by
# benchmarks/counts_cache_benchmark.py so memory is per-model and the cache is
# exercised across processes, matching the Snakemake rule layout.  Measures
# wall/CPU time, /proc/self/io byte counters (Linux; NA elsewhere) and peak RSS
# (VmHWM on Linux; NA elsewhere) around read_counts_validated_cached(), and
# records a deterministic signature of the returned matrix values/order so
# cache and direct modes can be compared for identical results.
#
# CLI arguments: --root, --counts-dir, --counts-suffix, --counts-table,
# --samples-file, --merge-separator, --fractional-policy, --cache-dir,
# --cache-mode, --consumer, --context, --out.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
.script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("benchmarks/counts_cache_benchmark.R", winslash = "/", mustWork = TRUE)
}
.root_default <- normalizePath(file.path(dirname(.script_path), ".."), winslash = "/", mustWork = TRUE)

.raw_argv <- commandArgs(trailingOnly = TRUE)
.root <- .root_default
.i <- 1L
while (.i <= length(.raw_argv)) {
  a <- .raw_argv[[.i]]
  if (identical(a, "--root") && .i < length(.raw_argv)) {
    .root <- normalizePath(.raw_argv[[.i + 1L]], winslash = "/", mustWork = TRUE)
    break
  }
  if (grepl("^--root=", a)) {
    .root <- normalizePath(sub("^--root=", "", a), winslash = "/", mustWork = TRUE)
    break
  }
  .i <- .i + 1L
}

source(file.path(.root, "workflow", "scripts", "common.R"))
source(file.path(.root, "workflow", "scripts", "count_io.R"))
source(file.path(.root, "workflow", "scripts", "count_cache.R"))
args <- parse_cli(.raw_argv)

counts_benchmark_proc_io <- function() {
  p <- "/proc/self/io"
  if (!file.exists(p)) {
    return(list(rchar = NA_real_, wchar = NA_real_, read_bytes = NA_real_,
                write_bytes = NA_real_))
  }
  lines <- tryCatch(readLines(p, warn = FALSE), error = function(e) character())
  get_val <- function(key) {
    hit <- lines[startsWith(lines, paste0(key, ":"))]
    if (!length(hit)) return(NA_real_)
    val <- suppressWarnings(as.numeric(trimws(sub("^[^:]+:", "", hit[1]))))
    if (is.na(val)) NA_real_ else val
  }
  list(rchar = get_val("rchar"), wchar = get_val("wchar"),
       read_bytes = get_val("read_bytes"), write_bytes = get_val("write_bytes"))
}

counts_benchmark_peak_rss_mb <- function() {
  p <- "/proc/self/status"
  if (!file.exists(p)) return(NA_real_)
  lines <- tryCatch(readLines(p, warn = FALSE), error = function(e) character())
  hit <- lines[startsWith(lines, "VmHWM:")]
  if (!length(hit)) return(NA_real_)
  kb <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", sub("^VmHWM:", "", hit[1]))))
  if (is.na(kb)) NA_real_ else kb / 1024
}

counts_benchmark_matrix_signature <- function(mat, algorithm = NULL) {
  payload <- list(
    dim = as.integer(dim(mat)),
    genes = as.character(rownames(mat)),
    samples = as.character(colnames(mat)),
    values = as.numeric(mat)
  )
  if (is.null(algorithm)) algorithm <- counts_cache_default_hash_algorithm()
  if (identical(algorithm, "sha256") && requireNamespace("digest", quietly = TRUE)) {
    return(list(value = as.character(digest::digest(object = payload, algo = "sha256",
                                                    serialize = TRUE)),
                algorithm = "sha256"))
  }
  tf <- tempfile("rtrans_bench_sig_")
  on.exit(unlink(tf, force = TRUE), add = TRUE)
  saveRDS(payload, tf, compress = FALSE)
  list(value = unname(as.character(tools::md5sum(tf))), algorithm = "md5")
}

samples_file <- counts_cache_as_chr(args[["samples-file"]])
if (!nzchar(samples_file) || !file.exists(samples_file)) {
  stop("--samples-file with one sample name per line is required")
}
samples_keep <- trimws(readLines(samples_file, warn = FALSE))
samples_keep <- samples_keep[nzchar(samples_keep)]
if (!length(samples_keep)) stop("Samples file is empty: ", samples_file)

cache_mode <- counts_cache_as_chr(args[["cache-mode"]])
if (!nzchar(cache_mode)) cache_mode <- "auto"
cache_dir <- counts_cache_as_chr(args[["cache-dir"]])
if (!nzchar(cache_dir)) stop("--cache-dir is required")
out_path <- counts_cache_as_chr(args[["out"]])
if (!nzchar(out_path)) stop("--out is required")
consumer <- counts_cache_as_chr(args[["consumer"]])
if (!nzchar(consumer)) consumer <- "consumer"
context <- counts_cache_as_chr(args[["context"]])
if (!nzchar(context)) context <- "benchmark_counts_cache"
counts_dir <- args[["counts-dir"]]
counts_suffix <- if (is.null(args[["counts-suffix"]])) ".txt" else args[["counts-suffix"]]
counts_table <- args[["counts-table"]]
merge_sep <- if (is.null(args[["merge-separator"]])) "," else args[["merge-separator"]]
fractional_policy <- if (is.null(args[["fractional-policy"]])) {
  "reject"
} else {
  args[["fractional-policy"]]
}

io_before <- counts_benchmark_proc_io()
proc_before <- proc.time()
out <- tryCatch(
  read_counts_validated_cached(
    samples_keep, .root,
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = counts_table,
    merge_sep = merge_sep,
    fractional_policy = fractional_policy,
    context = context,
    cache_mode = cache_mode,
    cache_dir = cache_dir
  ),
  error = function(e) e
)
proc_after <- proc.time()
io_after <- counts_benchmark_proc_io()
peak_rss_mb <- counts_benchmark_peak_rss_mb()

if (inherits(out, "error")) {
  record <- list(
    schema_version = 1L,
    consumer = consumer,
    context = context,
    cache_mode = cache_mode,
    status = "error",
    error = conditionMessage(out),
    r_version = R.version.string,
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  counts_cache_write_json(record, out_path)
  quit(status = 1L)
}

cache_info <- attr(out, "counts_cache")
if (is.null(cache_info)) cache_info <- list()
t_sig <- counts_benchmark_matrix_signature(out)
delta_num <- function(a, b) {
  if (is.na(a) || is.na(b)) return(NA_real_)
  as.numeric(b - a)
}
record <- list(
  schema_version = 1L,
  consumer = consumer,
  context = context,
  cache_mode = cache_mode,
  status = counts_cache_as_chr(cache_info$status),
  cache_published = isTRUE(cache_info$published),
  cache_key = cache_info$cache_key,
  cache_reason = cache_info$reason,
  cache_auto_policy_decision = if (is.list(cache_info$auto_policy)) {
    counts_cache_as_chr(cache_info$auto_policy$decision)
  } else NULL,
  cache_auto_policy_threshold_bytes = if (is.list(cache_info$auto_policy)) {
    cache_info$auto_policy$threshold_bytes
  } else NULL,
  hash_algorithm = cache_info$hash_algorithm,
  elapsed_s = as.numeric((proc_after - proc_before)[["elapsed"]]),
  cpu_user_s = as.numeric((proc_after - proc_before)[["user.self"]]),
  cpu_sys_s = as.numeric((proc_after - proc_before)[["sys.self"]]),
  rchar_bytes = delta_num(io_before$rchar, io_after$rchar),
  wchar_bytes = delta_num(io_before$wchar, io_after$wchar),
  read_bytes = delta_num(io_before$read_bytes, io_after$read_bytes),
  write_bytes = delta_num(io_before$write_bytes, io_after$write_bytes),
  peak_rss_mb = peak_rss_mb,
  input_files = cache_info$input_files,
  input_bytes = cache_info$input_bytes,
  cache_bytes = cache_info$cache_bytes,
  n_genes = nrow(out),
  n_samples = ncol(out),
  samples = as.list(colnames(out)),
  matrix_signature = t_sig$value,
  matrix_signature_algorithm = t_sig$algorithm,
  digest_available = requireNamespace("digest", quietly = TRUE),
  r_version = R.version.string,
  timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
counts_cache_write_json(record, out_path)
