#!/usr/bin/env Rscript
# Rule: qc -- experiment-level QC and model design diagnostics.
#
# Gives researchers a reviewable summary before interpreting DE/model results:
#   * library sizes and detected genes;
#   * PCA and classical MDS (PCoA) on top-variable log2(CPM+1) genes;
#   * sample-sample Pearson correlations and average-linkage clustering;
#   * metadata gaps (column and per-sample, without dropping/imputing samples);
#   * pairing / repeated metadata profiles (ID-like or explicitly configured
#     columns and repeated full metadata combinations);
#   * confounding between metadata columns (Spearman / Cramer's V / eta^2);
#   * design-matrix rank, aliasing, constant predictors and explicit effect
#     (formula / coefficient / contrast / reference_levels) diagnostics for
#     every configured model;
#   * a unified warning summary (warning_summary.tsv) and self-contained
#     qc_report.html.
#
# Counts are read through the shared validated loader count_io.R (same rules
# as modern_de/WGCNA: no NA/zero-fill, fractional policy, merge separator,
# direct-file precedence).  Flagged samples and incomplete metadata are NEVER
# removed or imputed: they are preserved for review and only reported.
#
# Outputs (results/qc/): TSV tables, plots/*.png, qc_report.html,
# qc.manifest.json.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "count_cache.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

results_dir <- if (is.null(args[["results-dir"]])) "results" else as.character(args[["results-dir"]])[1]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- if (is.null(args[["species"]])) "" else as.character(args[["species"]])[1]
org <- organism_from_cli(args, root, if (nzchar(species)) species else NULL)
org_name <- if (is.null(org$name) || !length(org$name)) "" else as.character(org$name)[1]
input_mode_meta <- decode_json_b64(args[["input-mode-b64"]])
if (is.null(input_mode_meta) || !is.list(input_mode_meta)) {
  input_mode_meta <- list(mode = "mrna", source = "default")
}

# ---- helpers -----------------------------------------------------------------
as_chr1 <- function(x) {
  if (is.null(x) || !length(x)) return("")
  x <- as.character(x)[1]
  if (is.na(x)) "" else x
}

model_text <- function(x) design_spec_text(x)

decode_json_arg <- function(name) {
  raw <- args[[name]]
  if (is.null(raw) || !length(raw) || !nzchar(as.character(raw)[1])) return(NULL)
  if (!requireNamespace("base64enc", quietly = TRUE)) {
    stop("Package base64enc is required to decode --", name)
  }
  txt <- tryCatch(
    rawToChar(base64enc::base64decode(as.character(raw)[1])),
    error = function(e) stop("Invalid base64 in --", name, ": ", conditionMessage(e))
  )
  tryCatch(
    jsonlite::fromJSON(txt, simplifyVector = FALSE),
    error = function(e) stop("Invalid JSON in --", name, ": ", conditionMessage(e))
  )
}

# ---- QC thresholds (defaults documented; optional config `qc:` overrides) ---
qc_cfg <- decode_json_arg("qc-b64")
if (is.null(qc_cfg)) qc_cfg <- list()
if (!is.list(qc_cfg)) stop("`qc` configuration must be a mapping")

read_num_param <- function(name, default, lower = -Inf, upper = Inf, integer = FALSE) {
  val <- qc_cfg[[name]]
  if (is.null(val)) val <- default
  if (is.logical(val) || !is.numeric(val) || length(val) != 1L || !is.finite(val)) {
    stop(sprintf("`qc.%s` must be a finite number", name))
  }
  if (val < lower || val > upper) {
    stop(sprintf("`qc.%s` must be in [%s, %s]", name, lower, upper))
  }
  if (integer) {
    if (val != as.integer(val)) stop(sprintf("`qc.%s` must be an integer", name))
    val <- as.integer(val)
  }
  val
}

qc <- list(
  max_genes = read_num_param("max_genes", 500L, lower = 2, integer = TRUE),
  low_library_factor = read_num_param("low_library_factor", 0.25, lower = 1e-9),
  high_library_factor = read_num_param("high_library_factor", 4, lower = 1e-9),
  low_detected_factor = read_num_param("low_detected_factor", 0.25, lower = 1e-9),
  correlation_threshold = read_num_param("correlation_threshold", 0.5, lower = -1, upper = 1),
  clustering_correlation_threshold = read_num_param("clustering_correlation_threshold", 0.5, lower = -1, upper = 1),
  confounding_threshold = read_num_param("confounding_threshold", 0.8, lower = 0, upper = 1),
  outlier_z = read_num_param("outlier_z", 3.5, lower = 1e-9),
  min_samples = read_num_param("min_samples", 3L, lower = 1, integer = TRUE),
  pairing_columns = as.character(unlist(qc_cfg[["pairing_columns"]], use.names = FALSE))
)
if (length(qc$pairing_columns)) {
  qc$pairing_columns <- trimws(qc$pairing_columns)
  if (anyNA(qc$pairing_columns) || any(!nzchar(qc$pairing_columns))) {
    stop("`qc.pairing_columns` must contain non-empty strings")
  }
}

read_qc_section <- function(name) {
  raw <- qc_cfg[[name]]
  if (is.null(raw)) return(list())
  if (!is.list(raw)) stop(sprintf("`qc.%s` must be a mapping", name))
  raw
}
read_qc_bool <- function(sec, section, key, default = FALSE) {
  val <- sec[[key]]
  if (is.null(val)) return(isTRUE(default))
  if (is.list(val)) val <- unlist(val, use.names = FALSE)
  if (!is.logical(val) || length(val) != 1L || is.na(val)) {
    stop(sprintf("`qc.%s.%s` must be true or false", section, key))
  }
  isTRUE(val)
}
read_qc_section_num <- function(sec, section, key, default, lower = -Inf, upper = Inf) {
  val <- sec[[key]]
  if (is.null(val)) val <- default
  if (is.list(val)) val <- unlist(val, use.names = FALSE)
  if (is.logical(val) || !is.numeric(val) || length(val) != 1L || !is.finite(val)) {
    stop(sprintf("`qc.%s.%s` must be a finite number", section, key))
  }
  if (val < lower || val > upper) {
    stop(sprintf("`qc.%s.%s` must be in [%s, %s]", section, key, lower, upper))
  }
  as.numeric(val)
}

sex_cfg_raw <- read_qc_section("sex_check")
sex_col_raw <- sex_cfg_raw[["biological_sex_column"]]
if (is.null(sex_col_raw)) sex_col_raw <- ""
if (is.list(sex_col_raw)) sex_col_raw <- unlist(sex_col_raw, use.names = FALSE)
if (!is.character(sex_col_raw) || length(sex_col_raw) != 1L) {
  stop("`qc.sex_check.biological_sex_column` must be a string or null")
}
sex_col <- trimws(sex_col_raw)
if (tolower(sex_col) %in% c("", "null", "none", "na")) sex_col <- ""
qc$sex_check <- list(
  enabled = read_qc_bool(sex_cfg_raw, "sex_check", "enabled", FALSE),
  biological_sex_column = sex_col,
  min_marker_log2_cpm = read_qc_section_num(
    sex_cfg_raw, "sex_check", "min_marker_log2_cpm", 1.0, lower = 0
  ),
  min_call_margin = read_qc_section_num(
    sex_cfg_raw, "sex_check", "min_call_margin", 1.0, lower = 0
  )
)
identity_cfg_raw <- read_qc_section("sample_identity")
qc$sample_identity <- list(
  enabled = read_qc_bool(identity_cfg_raw, "sample_identity", "enabled", FALSE),
  high_similarity_threshold = read_qc_section_num(
    identity_cfg_raw, "sample_identity", "high_similarity_threshold", 0.98,
    lower = 0, upper = 1
  ),
  duplicate_threshold = read_qc_section_num(
    identity_cfg_raw, "sample_identity", "duplicate_threshold", 0.999,
    lower = 0, upper = 1
  )
)
if (qc$sample_identity$duplicate_threshold < qc$sample_identity$high_similarity_threshold) {
  stop("`qc.sample_identity.duplicate_threshold` must be >= `qc.sample_identity.high_similarity_threshold`")
}

models <- decode_json_arg("models-b64")
if (is.null(models)) models <- list()
if (!is.list(models)) stop("`models-b64` must decode to a list of model specs")

pair_raw <- NULL
if (!is.null(args[["paired-b64"]])) pair_raw <- decode_json_arg("paired-b64")
if (is.null(pair_raw)) pair_raw <- list()
paired_cfg <- paired_config_normalize(pair_raw)
paired_subject_cols <- if (isTRUE(paired_cfg$active)) paired_cfg$subject_column else character()

infer_paired_condition_column <- function(models_list, cfg) {
  if (!isTRUE(cfg$active) || nzchar(cfg$condition_column)) return(cfg$condition_column)
  candidates <- character()
  for (m in models_list) {
    if (!is.list(m)) next
    if (identical(m$paired, FALSE)) next
    formula_explicit <- model_text(m$formula)
    preds <- character()
    if (!is.null(formula_explicit)) {
      fstr <- formula_explicit
      if (!startsWith(fstr, "~")) fstr <- paste("~", fstr)
      f <- tryCatch(stats::as.formula(fstr), error = function(e) NULL)
      if (is.null(f)) next
      preds <- unique(all.vars(f))
      if (!(cfg$subject_column %in% preds)) next
    } else {
      model_clean <- gsub("~", "", as_chr1(m$name), fixed = TRUE)
      base <- trimws(strsplit(model_clean, "+", fixed = TRUE)[[1]])
      base <- base[nzchar(base)]
      preds <- unique(c(cfg$subject_column, base))
    }
    cr <- m$contrast
    cf <- NULL
    if (is.list(cr) && length(cr)) {
      if (!is.null(names(cr))) cf <- model_text(cr$factor)
      else cf <- model_text(cr[[1]])
    } else if (is.character(cr) && length(cr)) {
      cf <- model_text(cr[1])
    }
    cc <- paired_choose_condition_column(cfg, preds, cfg$subject_column, cf)
    if (nzchar(cc) && !(cc %in% candidates)) candidates <- c(candidates, cc)
  }
  if (length(candidates) == 1L) candidates else ""
}
paired_condition_inferred <- FALSE
if (isTRUE(paired_cfg$active) && !nzchar(paired_cfg$condition_column)) {
  inferred_cond <- infer_paired_condition_column(models, paired_cfg)
  if (nzchar(inferred_cond)) {
    paired_cfg$condition_column <- inferred_cond
    paired_condition_inferred <- TRUE
  }
}

# ---- output directory --------------------------------------------------------
final_out_dir <- file.path(results_abs, "qc")
# Transactional outputs (issue #63): QC tables, plots, HTML and manifest are
# written into a staging directory and the canonical results/qc directory is
# replaced only after the whole run succeeds.  A failed rerun (bad counts,
# config/parameter error, missing input) preserves the previous valid QC
# outputs and manifest; stale files are removed only on successful commit.
tx <- stage_tx_begin(final_out_dir, mode = "replace")
out_dir <- tx$staging_out_dir
tryCatch({
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
produced <- character()
out_file <- function(name) {
  p <- file.path(out_dir, name)
  produced <<- c(produced, name)
  p
}
write_tsv <- function(df, name) {
  path <- out_file(name)
  data.table::fwrite(df, path, sep = "\t", na = "NA", quote = "auto")
  invisible(df)
}

log_msg("qc", sprintf("Experiment QC: organism=%s, species=%s, results=%s",
                       org$code, if (nzchar(species)) species else "<resolved>", final_out_dir))

# ---- unified warnings --------------------------------------------------------
empty_warnings_df <- function() {
  data.frame(
    warning_code = character(), severity = character(), category = character(),
    target = character(), metric = character(), value = character(),
    threshold = character(), message = character(), explanation = character(),
    action = character(), stringsAsFactors = FALSE
  )
}
warnings_list <- list()
default_action <- function(category) {
  if (identical(category, "sample")) {
    return("sample preserved for review (not removed or re-labeled)")
  }
  if (identical(category, "metadata") || identical(category, "pairing")) {
    return("metadata and samples preserved as-is (not imputed or aggregated)")
  }
  if (identical(category, "design")) {
    return("model design not modified automatically; review/correct config model spec")
  }
  if (identical(category, "confounding")) {
    return("metadata preserved; review adjustment set/design before modeling")
  }
  if (identical(category, "sex")) {
    return("sample preserved for review (not removed or re-labeled); verify sample identity/swap and metadata before interpreting results")
  }
  if (identical(category, "identity")) {
    return("samples preserved for review (not removed, merged or re-labeled); check for sample swap, duplication or shared replicate/biology")
  }
  "no automatic changes applied; review before interpreting results"
}
add_warning <- function(code, category, target = "", metric = "", value = "",
                        threshold = "", message = "", explanation = "",
                        action = "", severity = "warning") {
  if (!nzchar(as_chr1(action))) action <- default_action(category)
  if (!nzchar(as_chr1(explanation))) {
    explanation <- "Flagged by a QC diagnostic rule; see message and threshold for details."
  }
  if (!nzchar(as_chr1(threshold))) threshold <- "see message/rule"
  row <- data.frame(
    warning_code = as_chr1(code),
    severity = as_chr1(severity),
    category = as_chr1(category),
    target = as_chr1(target),
    metric = as_chr1(metric),
    value = if (is.null(value) || !length(value)) "" else as_chr1(paste(format(value, digits = 6, trim = TRUE), collapse = ",")),
    threshold = as_chr1(threshold),
    message = as_chr1(message),
    explanation = as_chr1(explanation),
    action = as_chr1(action),
    stringsAsFactors = FALSE
  )
  warnings_list[[length(warnings_list) + 1L]] <<- row
  log_msg("qc", sprintf("FLAG [%s/%s] %s %s: %s", row$severity, row$warning_code,
                         row$category, row$target, row$message))
  invisible(row)
}

save_png <- function(name, width = 1200L, height = 900L, draw_fun) {
  rel <- file.path("plots", name)
  path <- file.path(out_dir, rel)
  ok <- FALSE
  err <- NULL
  tryCatch({
    grDevices::png(path, width = width, height = height, res = 130)
    draw_fun()
    ok <- TRUE
  }, error = function(e) {
    err <<- conditionMessage(e)
  })
  if (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
  if (ok && file.exists(path) && !is.na(file.info(path)$size) && file.info(path)$size > 0) {
    produced <<- c(produced, rel)
    return(invisible(TRUE))
  }
  try(unlink(path), silent = TRUE)
  add_warning(
    "plot_generation_failed", "report", target = name, metric = "plot_status",
    value = "failed", threshold = "plot generated",
    message = sprintf("Plot '%s' could not be generated: %s", name,
                      if (is.null(err)) "empty or missing file" else err),
    explanation = "QC tables remain available; the plot is omitted from the report."
  )
  invisible(FALSE)
}

# ---- inputs: sample table (preserved as-is, missing tokens normalized) ------
samples_file <- if (is.null(args[["samples"]])) "config/samples.tsv" else as.character(args[["samples"]])[1]
samples_abs <- resolve_counts_path(root, samples_file)
if (!file.exists(samples_abs)) stop("Sample table not found: ", samples_abs)
samples <- tryCatch(
  utils::read.delim(samples_abs, check.names = FALSE, colClasses = "character",
                    stringsAsFactors = FALSE,
                    na.strings = c("NA", "NaN", "NULL", "N/A"),
                    comment.char = "", quote = "\""),
  error = function(e) stop("Cannot read sample table ", samples_abs, ": ", conditionMessage(e))
)
if (!("Sample names" %in% colnames(samples))) {
  stop("Sample table has no 'Sample names' column: ", samples_abs)
}
sample_ids <- trimws(as.character(samples[["Sample names"]]))
if (anyNA(sample_ids) || any(!nzchar(sample_ids))) {
  stop("Sample table contains empty sample names: ", samples_abs)
}
if (anyDuplicated(sample_ids)) {
  stop("Duplicate sample names in sample table: ",
       paste(unique(sample_ids[duplicated(sample_ids)]), collapse = ", "))
}
rownames(samples) <- sample_ids
n_samples <- length(sample_ids)
if (n_samples < 1L) stop("Sample table contains no samples: ", samples_abs)

normalize_missing <- function(v) {
  v <- trimws(as.character(v))
  v[is.na(v) | !nzchar(v) | toupper(v) %in% c("NA", "NAN", "NULL", "N/A")] <- NA_character_
  v
}

all_cols <- setdiff(colnames(samples), "Sample names")
metadata_cols <- setdiff(all_cols, "File names")
raw_all <- samples[, all_cols, drop = FALSE]
for (cn in all_cols) raw_all[[cn]] <- normalize_missing(raw_all[[cn]])
meta_raw <- raw_all[, metadata_cols, drop = FALSE]

# Infer column type once (used by metadata QA, confounding and model design).
col_info <- list()
for (cn in all_cols) {
  v <- raw_all[[cn]]
  present <- v[!is.na(v)]
  n_present <- length(present)
  if (n_present == 0L) {
    col_info[[cn]] <- list(type = "empty", values = rep(NA_character_, n_samples),
                           n_present = 0L, n_missing = n_samples, n_unique = 0L,
                           constant = FALSE)
    next
  }
  num_all <- suppressWarnings(as.numeric(v))
  parsed <- suppressWarnings(as.numeric(present))
  is_num <- all(is.finite(parsed))
  if (is_num) {
    values <- num_all
    n_unique <- length(unique(parsed))
    col_type <- "numeric"
  } else {
    values <- v
    n_unique <- length(unique(present))
    col_type <- "categorical"
  }
  col_info[[cn]] <- list(
    type = col_type, values = values, n_present = n_present,
    n_missing = n_samples - n_present, n_unique = n_unique,
    constant = n_present > 0L && n_unique < 2L
  )
}

# ---- inputs: validated raw counts --------------------------------------------
counts_cfg <- args[["counts-dir"]]
counts_suffix <- args[["counts-suffix"]]
counts_table <- args[["counts-table"]]
merge_sep <- normalize_merge_separator(args[["merge-separator"]], default = ",")
fractional_policy <- normalize_fractional_policy(args[["fractional-policy"]])
counts_cache_mode <- resolve_counts_cache_mode(args, default = "auto")
counts_cache_auto_max_bytes <- resolve_counts_cache_auto_max_bytes(args)

counts <- read_counts_validated_cached(
  sample_ids, root,
  counts_dir = counts_cfg,
  counts_suffix = counts_suffix,
  counts_table = counts_table,
  merge_sep = merge_sep,
  fractional_policy = fractional_policy,
  context = "qc",
  cache_mode = counts_cache_mode,
  auto_max_bytes = counts_cache_auto_max_bytes
)
counts_cache <- attr(counts, "counts_cache")
if (is.null(counts_cache)) {
  counts_cache <- list(status = "disabled", mode = counts_cache_mode, enabled = FALSE)
}
log_msg("qc", sprintf("Counts cache: %s", counts_cache_log_line(counts_cache)))
counts_validation <- attr(counts, "counts_validation")
if (is.null(counts_validation)) {
  counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L,
                                                     action = "none", examples = list()))
}
counts_validation$merge_separator <- merge_sep
counts_validation$merge_precedence <- "direct_file_over_merged_parts"
fc <- counts_validation$fractional_counts
if (!is.null(fc) && isTRUE(as.integer(fc$n_affected) > 0L)) {
  log_msg("qc", sprintf("Fractional counts: policy=%s, affected=%d of %d values",
                         fc$policy, fc$n_affected, fc$n_values))
}
counts_source <- if (!is.null(counts_table) && length(counts_table) && nzchar(counts_table) && counts_table != "null") {
  counts_table
} else if (!is.null(counts_cfg) && length(counts_cfg) && nzchar(counts_cfg)) {
  counts_cfg
} else {
  "counts_data"
}
n_genes <- nrow(counts)
if (n_genes < 1L) stop("Counts matrix has no genes")
log_msg("qc", sprintf("Counts validated: %d genes x %d samples (source=%s, merge_separator=%s, fractional_policy=%s)",
                       n_genes, ncol(counts), counts_source,
                       if (nzchar(merge_sep)) paste0("'", merge_sep, "'") else "disabled",
                       fractional_policy))

# ---- library sizes & detected genes -----------------------------------------
lib_sizes <- stats::setNames(as.numeric(colSums(counts)), colnames(counts))
detected <- stats::setNames(as.integer(colSums(counts > 0)), colnames(counts))
if (!identical(names(lib_sizes), sample_ids)) lib_sizes <- lib_sizes[sample_ids]
if (!identical(names(detected), sample_ids)) detected <- detected[sample_ids]

library_df <- data.frame(
  sample = sample_ids,
  library_size = as.numeric(lib_sizes[sample_ids]),
  detected_genes = as.integer(detected[sample_ids]),
  pct_genes_detected = if (n_genes > 0L) 100 * as.numeric(detected[sample_ids]) / n_genes else NA_real_,
  log10_library_size = ifelse(lib_sizes[sample_ids] > 0, log10(lib_sizes[sample_ids]), NA_real_),
  stringsAsFactors = FALSE
)

med_lib <- if (length(lib_sizes)) stats::median(lib_sizes, na.rm = TRUE) else NA_real_
med_det <- if (length(detected)) stats::median(detected, na.rm = TRUE) else NA_real_
low_lib_thr <- qc$low_library_factor * med_lib
high_lib_thr <- qc$high_library_factor * med_lib
low_det_thr <- qc$low_detected_factor * med_det

for (s in sample_ids) {
  lib <- as.numeric(lib_sizes[[s]])
  if (!is.finite(lib) || lib <= 0) {
    add_warning(
      "library_size_outlier", "sample", target = s, metric = "library_size",
      value = lib, threshold = sprintf("zero (median=%.1f)", med_lib),
      message = sprintf("Sample '%s' has zero library size (outlier).", s),
      explanation = "A sample with no counts has an undefined expression profile (correlations may be NA); it is retained and flagged for review."
    )
  } else if (is.finite(low_lib_thr) && lib < low_lib_thr) {
    add_warning(
      "library_size_outlier", "sample", target = s, metric = "library_size",
      value = round(lib, 2), threshold = sprintf("< %.2f (%.2f x median %.2f)", low_lib_thr, qc$low_library_factor, med_lib),
      message = sprintf("Sample '%s' has low library size %.0f (outlier below %.2f x median).", s, lib, qc$low_library_factor),
      explanation = "Low total counts can reduce detection power and distort normalized profiles; the sample is retained for review."
    )
  } else if (is.finite(high_lib_thr) && lib > high_lib_thr) {
    add_warning(
      "library_size_outlier", "sample", target = s, metric = "library_size",
      value = round(lib, 2), threshold = sprintf("> %.2f (%.2f x median %.2f)", high_lib_thr, qc$high_library_factor, med_lib),
      message = sprintf("Sample '%s' has high library size %.0f (outlier above %.2f x median).", s, lib, qc$high_library_factor),
      explanation = "Unusually deep libraries can dominate CPM/ordination diagnostics if unbalanced; the sample is retained for review."
    )
  }
  det <- as.integer(detected[[s]])
  if (det == 0L) {
    add_warning(
      "detected_genes_outlier", "sample", target = s, metric = "detected_genes",
      value = det, threshold = sprintf("zero (median=%.1f)", med_det),
      message = sprintf("Sample '%s' has zero detected genes (outlier).", s),
      explanation = "No gene has a positive count in this sample; it is retained and flagged for review."
    )
  } else if (is.finite(low_det_thr) && det < low_det_thr) {
    add_warning(
      "detected_genes_outlier", "sample", target = s, metric = "detected_genes",
      value = det, threshold = sprintf("< %.2f (%.2f x median %.2f)", low_det_thr, qc$low_detected_factor, med_det),
      message = sprintf("Sample '%s' detects only %d genes (outlier below %.2f x median).", s, det, qc$low_detected_factor),
      explanation = "Few detected genes may indicate low RNA quality/input or a failed library; the sample is retained for review."
    )
  }
}

# ---- metadata gaps -----------------------------------------------------------
empty_metadata_gaps <- function() {
  data.frame(column = character(), n_samples = integer(), n_present = integer(),
             n_missing = integer(), missing_pct = numeric(), n_unique = integer(),
             column_type = character(), constant = logical(), note = character(),
             stringsAsFactors = FALSE)
}
metadata_gap_rows <- list()
for (cn in metadata_cols) {
  info <- col_info[[cn]]
  n_missing <- as.integer(info$n_missing)
  n_present <- as.integer(info$n_present)
  miss_pct <- if (n_samples > 0L) 100 * n_missing / n_samples else NA_real_
  notes <- character()
  if (n_present == 0L) notes <- c(notes, "all values missing (empty column)")
  if (isTRUE(info$constant)) notes <- c(notes, "constant value")
  metadata_gap_rows[[length(metadata_gap_rows) + 1L]] <- data.frame(
    column = cn, n_samples = as.integer(n_samples), n_present = n_present,
    n_missing = n_missing, missing_pct = round(miss_pct, 2),
    n_unique = as.integer(info$n_unique), column_type = info$type,
    constant = isTRUE(info$constant), note = paste(notes, collapse = "; "),
    stringsAsFactors = FALSE
  )
  if (n_missing > 0L) {
    add_warning(
      "metadata_missing", "metadata", target = cn, metric = "n_missing",
      value = n_missing, threshold = "> 0 missing values",
      message = sprintf("Metadata column '%s' has %d missing value(s) of %d samples (%.1f%%).",
                        cn, n_missing, n_samples, miss_pct),
      explanation = "Missing metadata is reported as-is. QC does not impute values and does not drop samples; models that require this predictor may use complete cases only."
    )
  }
  if (n_present == 0L) {
    add_warning(
      "empty_metadata_column", "metadata", target = cn, metric = "n_present",
      value = 0L, threshold = "== 0 present values",
      message = sprintf("Metadata column '%s' is completely empty (all %d values missing).", cn, n_samples),
      explanation = "An all-missing column carries no information; it is preserved in the sample table and flagged for review."
    )
  }
  if (isTRUE(info$constant) && n_present > 0L) {
    add_warning(
      "constant_metadata_column", "metadata", target = cn, metric = "n_unique",
      value = info$n_unique, threshold = "< 2 distinct non-missing values",
      message = sprintf("Metadata column '%s' is constant (%d distinct value(s) among %d present).",
                        cn, info$n_unique, n_present),
      explanation = "A constant predictor cannot be estimated in a design matrix; it is reported here and also checked in model design diagnostics."
    )
  }
}
metadata_gaps_df <- if (length(metadata_gap_rows)) do.call(rbind, metadata_gap_rows) else empty_metadata_gaps()

sample_gap_rows <- list()
if (length(metadata_cols)) {
  missing_mat <- as.matrix(is.na(meta_raw))
  for (i in seq_len(n_samples)) {
    miss_cols <- metadata_cols[which(missing_mat[i, ])]
    n_miss <- length(miss_cols)
    sample_gap_rows[[i]] <- data.frame(
      sample = sample_ids[i], n_metadata_columns = as.integer(length(metadata_cols)),
      n_missing = as.integer(n_miss), missing_columns = paste(miss_cols, collapse = ";"),
      incomplete = n_miss > 0L, stringsAsFactors = FALSE
    )
    if (n_miss > 0L) {
      add_warning(
        "incomplete_metadata", "sample", target = sample_ids[i],
        metric = "n_missing_metadata_fields", value = n_miss, threshold = "> 0",
        message = sprintf("Sample '%s' has %d missing metadata field(s): %s.",
                          sample_ids[i], n_miss, paste(miss_cols, collapse = ", ")),
        explanation = "Sample and metadata are preserved for review (not removed or imputed). Complete-case model fitting may exclude this sample when a model uses the missing predictor."
      )
    }
  }
} else {
  for (i in seq_len(n_samples)) {
    sample_gap_rows[[i]] <- data.frame(
      sample = sample_ids[i], n_metadata_columns = 0L, n_missing = 0L,
      missing_columns = "", incomplete = FALSE, stringsAsFactors = FALSE
    )
  }
}
sample_gaps_df <- do.call(rbind, sample_gap_rows)

# ---- expression matrix, variable-gene selection, PCA/MDS --------------------
expr <- log2(sweep(counts, 2, pmax(lib_sizes[sample_ids], 1), "/") * 1e6 + 1)
n_variable_genes <- 0L
sel_genes <- character()
row_var <- rep(NA_real_, nrow(expr))
if (n_samples >= 2L) {
  row_mean <- rowMeans(expr)
  row_var <- (rowSums(expr^2) - n_samples * row_mean^2) / (n_samples - 1)
  row_var[!is.finite(row_var)] <- NA_real_
  tiny_neg <- !is.na(row_var) & row_var < 0 & row_var > -1e-8
  row_var[tiny_neg] <- 0
  usable <- !is.na(row_var) & row_var > 0
  n_variable_genes <- as.integer(sum(usable))
  if (n_variable_genes > 0L) {
    ord <- order(row_var[usable], decreasing = TRUE)
    sel_genes <- rownames(expr)[usable][ord]
    sel_genes <- utils::head(sel_genes, qc$max_genes)
  }
}

if (n_samples < qc$min_samples) {
  add_warning(
    "low_sample_count", "experiment", target = "experiment", metric = "n_samples",
    value = n_samples, threshold = sprintf("< %d", qc$min_samples),
    message = sprintf("Low sample count: %d sample(s) (< %d); ordination, correlation and clustering may be unstable or skipped.",
                      n_samples, qc$min_samples),
    explanation = "Small experiments cannot reliably estimate variance/correlations; all samples are retained and diagnostics are reported with explicit skipped/limited status."
  )
}
if (n_samples < 2L) {
  add_warning(
    "insufficient_samples_for_expression_qc", "experiment", target = "experiment",
    metric = "n_samples", value = n_samples, threshold = "< 2",
    message = sprintf("Only %d sample(s): PCA/MDS/correlations/clustering are skipped.", n_samples),
    explanation = "At least two samples are required for any pairwise comparison; the sample is preserved in library/detected-gene and metadata tables."
  )
}
if (n_variable_genes < 2L) {
  add_warning(
    "insufficient_variable_genes", "experiment", target = "experiment",
    metric = "n_variable_genes", value = n_variable_genes, threshold = "< 2",
    message = sprintf("Only %d variable gene(s) across samples: PCA/MDS/correlations/clustering are skipped (or limited).", n_variable_genes),
    explanation = "Expression-based diagnostics require at least two genes with positive variance; no values are imputed and all samples are retained."
  )
} else if (n_variable_genes < 10L) {
  add_warning(
    "few_variable_genes", "experiment", target = "experiment",
    metric = "n_variable_genes", value = n_variable_genes, threshold = "< 10",
    message = sprintf("Few variable genes (%d) across samples; ordination/correlation diagnostics may be unstable.", n_variable_genes),
    explanation = "Diagnostics are still computed on available variable genes; interpret with caution."
  )
}

# ---- PCA ---------------------------------------------------------------------
pca_status <- "skipped"
pca_note <- ""
empty_pca_coords <- function() {
  data.frame(sample = sample_ids, PC1 = rep(NA_real_, n_samples),
             PC2 = rep(NA_real_, n_samples), PC3 = rep(NA_real_, n_samples),
             stringsAsFactors = FALSE)
}
empty_pca_var <- function() {
  data.frame(PC = character(), variance = numeric(), prop_variance = numeric(),
             cumulative_prop = numeric(), stringsAsFactors = FALSE)
}
pca_coords_df <- empty_pca_coords()
pca_var_df <- empty_pca_var()
pca_plot_ok <- FALSE
if (n_samples >= 2L && length(sel_genes) >= 2L) {
  mat <- t(expr[sel_genes, sample_ids, drop = FALSE])
  pca <- tryCatch(stats::prcomp(mat, center = TRUE, scale. = FALSE), error = function(e) e)
  if (inherits(pca, "error")) {
    pca_status <- "failed"
    pca_note <- conditionMessage(pca)
    add_warning("pca_failed", "experiment", target = "pca", metric = "pca_status",
                value = "failed", threshold = "prcomp succeeds",
                message = paste0("PCA failed: ", pca_note),
                explanation = "PCA could not be computed on the selected variable genes; other QC tables remain available.")
  } else {
    sdev <- pca$sdev
    var_exp <- sdev^2
    total_var <- sum(var_exp)
    n_pc <- length(sdev)
    props <- if (is.finite(total_var) && total_var > 0) var_exp / total_var else rep(NA_real_, n_pc)
    pca_var_df <- data.frame(
      PC = paste0("PC", seq_len(n_pc)),
      variance = as.numeric(var_exp),
      prop_variance = as.numeric(props),
      cumulative_prop = as.numeric(cumsum(props)),
      stringsAsFactors = FALSE
    )
    coords <- pca$x
    for (k in 1:3) {
      col <- paste0("PC", k)
      pca_coords_df[[col]] <- if (k <= ncol(coords)) as.numeric(coords[, k]) else rep(NA_real_, n_samples)
    }
    pca_status <- "ok"
    pca_note <- sprintf("prcomp on %d samples x %d top-variable genes; %d component(s)",
                        n_samples, length(sel_genes), n_pc)

    # PCA outlier flag: robust distance from centroid in PC1/PC2 space.
    axes <- intersect(c("PC1", "PC2"), colnames(coords))
    if (n_samples >= 4L && length(axes) >= 1L) {
      pts <- as.matrix(coords[, axes, drop = FALSE])
      finite_rows <- apply(pts, 1, function(r) all(is.finite(r)))
      if (all(finite_rows)) {
        d <- sqrt(rowSums(sweep(pts, 2, colMeans(pts), "-")^2))
        med_d <- stats::median(d)
        mad_d <- stats::mad(d)
        if (is.finite(mad_d) && mad_d > 0) {
          z <- 0.6745 * (d - med_d) / mad_d
          for (i in which(is.finite(z) & z > qc$outlier_z)) {
            add_warning(
              "pca_outlier", "sample", target = sample_ids[i],
              metric = "pca_centroid_distance_robust_z", value = round(z[i], 2),
              threshold = sprintf("> %.2f (robust z)", qc$outlier_z),
              message = sprintf("Sample '%s' is a PCA outlier (robust z=%.2f in PC space).", sample_ids[i], z[i]),
              explanation = "Large distance from the centroid in PCA coordinates on top-variable genes may indicate a technical outlier or distinct biology; the sample is retained for review."
            )
          }
        } else if (n_samples >= 4L && is.finite(med_d) && med_d > 0) {
          for (i in which(is.finite(d) & d > 2 * med_d)) {
            add_warning(
              "pca_outlier", "sample", target = sample_ids[i],
              metric = "pca_centroid_distance_ratio", value = round(d[i] / med_d, 2),
              threshold = "> 2 x median distance (MAD=0 fallback)",
              message = sprintf("Sample '%s' is a PCA outlier (distance %.2f x median).", sample_ids[i], d[i] / med_d),
              explanation = "Large distance from the centroid in PCA coordinates may indicate a technical outlier or distinct biology; the sample is retained for review."
            )
          }
        }
      }
    }

    if (ncol(coords) >= 2L) {
      pca_plot_ok <- save_png("pca.png", width = 1200L, height = 900L, draw_fun = function() {
        x <- pca_coords_df$PC1
        y <- pca_coords_df$PC2
        xlab <- sprintf("PC1 (%.1f%%)", 100 * (if (nrow(pca_var_df) >= 1) pca_var_df$prop_variance[1] else NA_real_))
        ylab <- sprintf("PC2 (%.1f%%)", 100 * (if (nrow(pca_var_df) >= 2) pca_var_df$prop_variance[2] else NA_real_))
        graphics::plot(x, y, xlab = xlab, ylab = ylab, pch = 19, col = "#1f77b4",
                       main = "PCA (top-variable log2(CPM+1) genes)")
        graphics::text(x, y, labels = sample_ids, pos = 3, cex = 0.65)
      })
    }
  }
}

# ---- MDS (classical PCoA on Euclidean distances) -----------------------------
mds_status <- "skipped"
mds_note <- ""
mds_coords_df <- data.frame(sample = sample_ids, MDS1 = rep(NA_real_, n_samples),
                            MDS2 = rep(NA_real_, n_samples), stringsAsFactors = FALSE)
mds_plot_ok <- FALSE
if (n_samples >= 2L && length(sel_genes) >= 2L) {
  mat <- t(expr[sel_genes, sample_ids, drop = FALSE])
  d <- stats::dist(mat, method = "euclidean")
  k <- min(2L, n_samples - 1L)
  mds <- tryCatch(stats::cmdscale(d, k = k, eig = TRUE), error = function(e) e)
  if (inherits(mds, "error") || is.null(mds$points)) {
    mds_status <- "failed"
    mds_note <- if (inherits(mds, "error")) conditionMessage(mds) else "cmdscale returned no points"
    add_warning("mds_failed", "experiment", target = "mds", metric = "mds_status",
                value = "failed", threshold = "cmdscale succeeds",
                message = paste0("MDS (classical PCoA) failed: ", mds_note),
                explanation = "MDS could not be computed on the selected variable genes; other QC tables remain available.")
  } else {
    pts <- mds$points
    if (is.null(dim(pts))) pts <- matrix(pts, ncol = 1L)
    mds_coords_df$MDS1 <- as.numeric(pts[, 1])
    mds_coords_df$MDS2 <- if (ncol(pts) >= 2L) as.numeric(pts[, 2]) else rep(NA_real_, n_samples)
    mds_status <- "ok"
    mds_note <- sprintf("classical MDS (cmdscale) on Euclidean distances of top-variable log2(CPM+1) genes; %d axis/axes",
                        ncol(pts))
    if (ncol(pts) >= 2L) {
      mds_plot_ok <- save_png("mds.png", width = 1200L, height = 900L, draw_fun = function() {
        graphics::plot(mds_coords_df$MDS1, mds_coords_df$MDS2,
                       xlab = "MDS1", ylab = "MDS2", pch = 19, col = "#2ca02c",
                       main = "Classical MDS (PCoA on Euclidean distance)")
        graphics::text(mds_coords_df$MDS1, mds_coords_df$MDS2,
                       labels = sample_ids, pos = 3, cex = 0.65)
      })
    }
  }
}

# ---- sample-sample correlations ----------------------------------------------
cor_status <- "skipped"
cor_mat <- NULL
cor_summary_df <- data.frame(
  sample = sample_ids, mean_corr = rep(NA_real_, n_samples),
  median_corr = rep(NA_real_, n_samples), min_corr = rep(NA_real_, n_samples),
  max_corr = rep(NA_real_, n_samples), nearest_sample = rep(NA_character_, n_samples),
  nearest_corr = rep(NA_real_, n_samples),
  n_undefined_pairs = rep(NA_integer_, n_samples), stringsAsFactors = FALSE
)
cor_matrix_df <- data.frame(sample = sample_ids, stringsAsFactors = FALSE)
if (n_samples >= 2L && length(sel_genes) >= 2L) {
  cor_mat <- stats::cor(expr[sel_genes, sample_ids, drop = FALSE], method = "pearson")
  cor_mat <- as.matrix(cor_mat)
  dimnames(cor_mat) <- list(sample_ids, sample_ids)
  # Keep NA where a sample has a constant profile (e.g. zero library).
  for (i in seq_len(n_samples)) {
    others <- setdiff(seq_len(n_samples), i)
    vals <- cor_mat[i, others]
    finite_vals <- vals[is.finite(vals)]
    n_undef <- sum(!is.finite(vals))
    if (length(finite_vals)) {
      cor_summary_df$mean_corr[i] <- mean(finite_vals)
      cor_summary_df$median_corr[i] <- stats::median(finite_vals)
      cor_summary_df$min_corr[i] <- min(finite_vals)
      cor_summary_df$max_corr[i] <- max(finite_vals)
      best <- others[which.max(ifelse(is.finite(cor_mat[i, others]), cor_mat[i, others], -Inf))]
      cor_summary_df$nearest_sample[i] <- sample_ids[best]
      cor_summary_df$nearest_corr[i] <- cor_mat[i, best]
    }
    cor_summary_df$n_undefined_pairs[i] <- as.integer(n_undef)
    if (n_undef > 0L) {
      add_warning(
        "correlation_undefined", "sample", target = sample_ids[i],
        metric = "undefined_correlation_pairs", value = n_undef,
        threshold = "correlation is NA/undefined",
        message = sprintf("Sample '%s' has %d undefined correlation(s) to other samples (zero-variance profile).",
                          sample_ids[i], n_undef),
        explanation = "A constant expression profile (e.g. zero library size) makes Pearson correlation undefined; NA values are kept in sample_correlations.tsv and samples are not removed."
      )
    }
    if (is.finite(cor_summary_df$mean_corr[i]) && cor_summary_df$mean_corr[i] < qc$correlation_threshold) {
      add_warning(
        "low_sample_correlation", "sample", target = sample_ids[i],
        metric = "mean_pearson_correlation", value = round(cor_summary_df$mean_corr[i], 3),
        threshold = sprintf("< %.2f", qc$correlation_threshold),
        message = sprintf("Sample '%s' has low mean correlation to other samples (%.3f < %.2f); possible outlier.",
                          sample_ids[i], cor_summary_df$mean_corr[i], qc$correlation_threshold),
        explanation = "Pearson correlation is computed on log2(CPM+1) of the selected top-variable genes; low average similarity may indicate a sample swap, contamination, degradation or technical outlier. The sample is retained for review."
      )
    }
  }
  cor_matrix_df <- data.frame(sample = sample_ids, check.names = FALSE, stringsAsFactors = FALSE)
  for (j in seq_len(n_samples)) cor_matrix_df[[sample_ids[j]]] <- as.numeric(cor_mat[sample_ids, sample_ids[j]])
  cor_status <- "ok"
} else {
  for (j in seq_len(n_samples)) cor_matrix_df[[sample_ids[j]]] <- rep(NA_real_, n_samples)
}

# ---- hierarchical clustering -------------------------------------------------
clustering_status <- "skipped"
clustering_note <- ""
clustering_method <- "average-linkage hierarchical clustering on 1 - Pearson correlation"
cut_height <- 1 - qc$clustering_correlation_threshold
sample_cluster_df <- data.frame(
  sample = sample_ids, cluster = rep(NA_integer_, n_samples),
  cluster_size = rep(NA_integer_, n_samples),
  dendrogram_order = rep(NA_integer_, n_samples),
  nearest_sample = rep(NA_character_, n_samples),
  nearest_correlation = rep(NA_real_, n_samples),
  stringsAsFactors = FALSE
)
clustering_plot_ok <- FALSE
if (n_samples >= 2L && !is.null(cor_mat)) {
  dist_mat <- 1 - cor_mat
  n_na_dist <- sum(!is.finite(dist_mat[upper.tri(dist_mat)]))
  if (any(!is.finite(dist_mat))) dist_mat[!is.finite(dist_mat)] <- 2
  diag(dist_mat) <- 0
  dist_mat[dist_mat < 0] <- 0
  d <- stats::as.dist(dist_mat)
  hc <- tryCatch(stats::hclust(d, method = "average"), error = function(e) e)
  if (inherits(hc, "error")) {
    clustering_status <- "failed"
    clustering_note <- conditionMessage(hc)
    add_warning("clustering_failed", "experiment", target = "clustering",
                metric = "clustering_status", value = "failed", threshold = "hclust succeeds",
                message = paste0("Sample clustering failed: ", clustering_note),
                explanation = "Clustering could not be computed; correlation matrix and summary remain available.")
  } else {
    clusters <- tryCatch({
      if (cut_height <= 0) rep(1L, n_samples) else stats::cutree(hc, h = cut_height)
    }, error = function(e) rep(1L, n_samples))
    clusters <- as.integer(clusters)
    names(clusters) <- sample_ids
    cluster_sizes <- as.integer(table(clusters)[as.character(clusters)])
    ord_pos <- integer(n_samples)
    names(ord_pos) <- sample_ids
    ord_pos[hc$labels[hc$order]] <- seq_len(n_samples)
    sample_cluster_df$cluster <- unname(clusters[sample_ids])
    sample_cluster_df$cluster_size <- cluster_sizes
    sample_cluster_df$dendrogram_order <- as.integer(ord_pos[sample_ids])
    sample_cluster_df$nearest_sample <- cor_summary_df$nearest_sample
    sample_cluster_df$nearest_correlation <- cor_summary_df$nearest_corr
    clustering_status <- "ok"
    clustering_note <- sprintf("%s; cut at height %.3f (1 - %.2f); %d cluster(s)%s",
                              clustering_method, cut_height, qc$clustering_correlation_threshold,
                              length(unique(clusters)),
                              if (n_na_dist > 0L) sprintf("; %d undefined correlation pair(s) set to distance 2 for clustering", n_na_dist) else "")
    if (n_na_dist > 0L) {
      add_warning("clustering_undefined_distance", "experiment", target = "clustering",
                  metric = "undefined_distance_pairs", value = n_na_dist,
                  threshold = "> 0 NA correlation pairs",
                  message = sprintf("Clustering used fallback distance 2.0 for %d undefined correlation pair(s).", n_na_dist),
                  explanation = "Undefined correlations (zero-variance profiles) cannot be ordered by correlation; only clustering uses the explicit maximum distance, while the correlation table keeps NA.",
                  severity = "info")
    }
    if (n_samples >= 4L) {
      for (i in which(cluster_sizes == 1L)) {
        add_warning(
          "singleton_cluster", "sample", target = sample_ids[i],
          metric = "cluster_size", value = 1L,
          threshold = "cluster size == 1 (with n_samples >= 4)",
          message = sprintf("Sample '%s' forms a singleton cluster in hierarchical clustering.", sample_ids[i]),
          explanation = "A single-sample cluster may indicate an expression outlier or distinct biology; the sample is retained for review."
        )
      }
    }
    clustering_plot_ok <- save_png("sample_clustering.png", width = 1400L, height = 950L, draw_fun = function() {
      graphics::par(mar = c(7, 4, 3, 1) + 0.1)
      plot(hc, main = "Sample clustering (1 - Pearson correlation, average linkage)",
           xlab = "", sub = "", hang = -1, cex = 0.7)
    })
  }
}

# ---- correlations heatmap ----------------------------------------------------
cor_plot_ok <- FALSE
if (cor_status == "ok" && !is.null(cor_mat) && n_samples >= 2L) {
  cor_plot_ok <- save_png("sample_correlations.png", width = 1000L, height = 900L, draw_fun = function() {
    n <- nrow(cor_mat)
    graphics::par(mar = c(7, 7, 3, 1) + 0.1)
    z <- cor_mat[n:1, n:1, drop = FALSE]
    graphics::image(seq_len(n), seq_len(n), t(z), axes = FALSE,
                    xlab = "", ylab = "",
                    main = "Sample-sample Pearson correlation (top-variable genes)",
                    col = grDevices::colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
                    zlim = c(-1, 1))
    graphics::axis(1, at = seq_len(n), labels = colnames(z), las = 2, cex.axis = 0.65)
    graphics::axis(2, at = seq_len(n), labels = rownames(z), las = 2, cex.axis = 0.65)
    graphics::box()
  })
}

# ---- pairing / repeated metadata profiles -----------------------------------
# Rule: pairing candidates are (a) columns explicitly listed in
# qc.pairing_columns or (b) columns whose name is ID-like (id/subject/patient/
# donor/individual/animal/mouse/plant/pair/block/replicate) AND have repeated
# non-missing values.  Repeated full metadata profiles across all metadata
# columns are also reported as repeated groups.  Nothing is aggregated/removed.
id_like_col <- function(cn) {
  key <- gsub("[^a-z0-9]", "", tolower(cn))
  if (!nzchar(key)) return(FALSE)
  grepl("(id|subject|patient|donor|individual|animal|mouse|plant|pair|block|replicate)", key)
}
unknown_pair_cols <- setdiff(qc$pairing_columns, metadata_cols)
for (cn in unknown_pair_cols) {
  add_warning("pairing_column_not_found", "pairing", target = cn, metric = "pairing_columns",
              value = cn, threshold = "column must exist in samples table",
              message = sprintf("Configured qc.pairing_columns entry '%s' is not a column in the sample table.", cn),
              explanation = "The pairing rule cannot evaluate a missing column; available sample columns were used as-is.",
              severity = "info")
}
pairing_summary_rows <- list()
pairing_group_rows <- list()
for (cn in metadata_cols) {
  v <- meta_raw[[cn]]
  present <- v[!is.na(v)]
  n_present <- length(present)
  explicit_qc <- cn %in% qc$pairing_columns
  configured_pairing <- cn %in% paired_subject_cols
  explicit <- explicit_qc || configured_pairing
  id_like <- id_like_col(cn)
  if (n_present == 0L) {
    tab <- integer(0)
    n_unique <- 0L
  } else {
    tab <- table(present)
    n_unique <- length(tab)
  }
  counts <- as.integer(tab)
  names(counts) <- names(tab)
  max_repeat <- if (length(counts)) max(counts) else 0L
  repeat_groups <- names(counts)[counts >= 2L]
  n_repeat_groups <- length(repeat_groups)
  n_in_repeat <- sum(counts[counts >= 2L])
  has_repeats <- n_present >= 2L && n_unique < n_present
  candidate <- has_repeats && (explicit || id_like)
  reason <- if (configured_pairing && has_repeats) {
    "explicit paired.subject_column with repeated values"
  } else if (configured_pairing) {
    "explicit paired.subject_column; no repeated values"
  } else if (explicit_qc && has_repeats) {
    "explicit qc.pairing_columns with repeated values"
  } else if (explicit_qc) {
    "explicit qc.pairing_columns; no repeated values"
  } else if (id_like && has_repeats) {
    "ID-like column name with repeated values"
  } else if (has_repeats) {
    "values repeat but column is not ID-like/configured (not treated as pairing)"
  } else {
    "no repeated values"
  }
  pairing_summary_rows[[length(pairing_summary_rows) + 1L]] <- data.frame(
    column = cn,
    column_type = col_info[[cn]]$type,
    n_samples = as.integer(n_samples),
    n_present = as.integer(n_present),
    n_unique_nonmissing = as.integer(n_unique),
    max_repeat = as.integer(max_repeat),
    n_repeat_groups = as.integer(n_repeat_groups),
    n_samples_in_repeat_groups = as.integer(n_in_repeat),
    id_like_name = id_like,
    explicit_pairing = explicit,
    candidate_pairing = candidate,
    reason = reason,
    configured_pairing = configured_pairing,
    stringsAsFactors = FALSE
  )
  if (candidate) {
    for (val in repeat_groups[order(repeat_groups)]) {
      idx <- which(!is.na(v) & v == val)
      pairing_group_rows[[length(pairing_group_rows) + 1L]] <- data.frame(
        basis = cn, group_key = val,
        samples = paste(sample_ids[idx], collapse = ";"),
        size = as.integer(length(idx)),
        note = if (explicit) "explicit pairing column" else "ID-like column with repeated values",
        stringsAsFactors = FALSE
      )
    }
  }
}
candidate_cols <- character()
if (length(pairing_summary_rows)) {
  ps <- do.call(rbind, pairing_summary_rows)
  candidate_cols <- ps$column[ps$candidate_pairing]
}
if (length(candidate_cols)) {
  add_warning(
    "pairing_detected", "pairing",
    target = paste(candidate_cols, collapse = ","),
    metric = "pairing_candidate_columns",
    value = length(candidate_cols),
    threshold = "repeated values in ID-like or qc.pairing_columns column",
    message = sprintf("Potential pairing/blocking structure in column(s): %s.",
                      paste(candidate_cols, collapse = ", ")),
    explanation = "Repeated IDs or configured pairing columns indicate paired/blocked samples. Pairing is reported for design review and is not an error; samples are not aggregated or removed.",
    severity = "info"
  )
}
# Repeated full metadata profiles across all metadata columns.
if (length(metadata_cols) >= 1L) {
  profile_keys <- vapply(seq_len(n_samples), function(i) {
    vals <- vapply(metadata_cols, function(cn) {
      val <- meta_raw[[cn]][i]
      if (is.na(val)) "<NA>" else val
    }, character(1))
    paste(paste(metadata_cols, vals, sep = "="), collapse = "; ")
  }, character(1))
  prof_groups <- split(seq_len(n_samples), profile_keys)
  prof_groups <- prof_groups[lengths(prof_groups) >= 2L]
  if (length(prof_groups)) {
    for (key in names(prof_groups)) {
      idx <- prof_groups[[key]]
      pairing_group_rows[[length(pairing_group_rows) + 1L]] <- data.frame(
        basis = "metadata_profile", group_key = key,
        samples = paste(sample_ids[idx], collapse = ";"),
        size = as.integer(length(idx)),
        note = "identical metadata values across all metadata columns",
        stringsAsFactors = FALSE
      )
    }
    add_warning(
      "repeated_metadata_profile", "pairing", target = "metadata_profile",
      metric = "repeated_profile_groups", value = length(prof_groups),
      threshold = ">= 2 samples share the same complete metadata profile",
      message = sprintf("%d group(s) of samples share identical metadata profiles.", length(prof_groups)),
      explanation = "Identical metadata combinations can represent replicates/paired blocks or duplicated metadata; review pairing/replication structure. Samples are retained and metadata is not changed.",
      severity = "info"
    )
  }
}
pairing_summary_df <- if (length(pairing_summary_rows)) {
  do.call(rbind, pairing_summary_rows)
} else {
  data.frame(column = character(), column_type = character(), n_samples = integer(),
             n_present = integer(), n_unique_nonmissing = integer(), max_repeat = integer(),
             n_repeat_groups = integer(), n_samples_in_repeat_groups = integer(),
             id_like_name = logical(), explicit_pairing = logical(),
             candidate_pairing = logical(), reason = character(),
             configured_pairing = logical(), stringsAsFactors = FALSE)
}
pairing_groups_df <- if (length(pairing_group_rows)) {
  do.call(rbind, pairing_group_rows)
} else {
  data.frame(basis = character(), group_key = character(), samples = character(),
             size = integer(), note = character(), stringsAsFactors = FALSE)
}

# ---- paired / repeated-measures design diagnostics (issue #22) --------------
# Explicitly configured paired.subject_column: per-subject completeness,
# missing pairs, duplicate subject x condition cells and subject x metadata
# confounding.  Diagnostics are advisory (samples preserved) and warnings use
# the unified warning_summary table.
paired_diag <- list(
  summary = paired_empty_summary_df(),
  subjects = paired_empty_subjects_df(),
  confounding = paired_empty_confounding_df(),
  warnings = list(),
  condition_column = if (isTRUE(paired_cfg$active)) paired_cfg$condition_column else ""
)
if (isTRUE(paired_cfg$active)) {
  pv <- paired_extract_sample_values(
    samples, sample_ids, paired_cfg,
    error_on_missing_subject = FALSE,
    error_on_missing_condition = FALSE
  )
  metadata_for_paired <- meta_raw[, setdiff(metadata_cols, paired_cfg$subject_column), drop = FALSE]
  paired_diag <- paired_diagnose_values(
    sample_ids,
    subject = pv$subject,
    condition = if (isTRUE(pv$has_condition)) pv$condition else NULL,
    condition_column = pv$condition_column,
    metadata = metadata_for_paired,
    paired_cfg = paired_cfg
  )
  for (w in paired_diag$warnings) {
    add_warning(
      w$code, "pairing", target = w$target, metric = w$metric,
      value = w$value, threshold = w$threshold, message = w$message,
      explanation = w$explanation, severity = w$severity
    )
  }
}
paired_summary_df <- paired_diag$summary
paired_subjects_df <- paired_diag$subjects
paired_confounding_df <- paired_diag$confounding

# ---- opt-in sex-marker check (issue #46) ------------------------------------
# Advisory, organism-aware and strictly opt-in (`qc.sex_check.enabled`).
# Markers come only from organism profiles that declare `sex_markers.status:
# validated` (currently human/mouse); other profiles report explicit
# not_applicable without guessing markers.  Samples are never removed or
# relabeled and biological sex metadata is never inferred from column values
# other than the explicit qc.sex_check.biological_sex_column mapping.
sex_check_limitations <- c(
  "Sex-marker panels depend on organism, assembly and exact gene IDs: only profiles with validated markers (currently human and mouse, gene symbols) are evaluated; missing/unmatched marker IDs or unsupported organisms report explicit not_applicable without guessing.",
  "Marker-based calls can be blurred or inverted by tissue/cell-type composition, developmental stage, hormonal status, sex-chromosome aneuploidy/mosaicism and low marker expression; ambiguous calls are reported as ambiguous and never forced to male/female.",
  "Biological sex metadata is compared only when explicitly configured via qc.sex_check.biological_sex_column; it is never inferred from sample names, and missing/unrecognized values are reported explicitly.",
  "This diagnostic is advisory: discordant or ambiguous samples are preserved in all QC tables and are never removed or relabeled."
)
empty_sex_check_df <- function() {
  data.frame(
    sample = character(), biological_sex_column = character(),
    metadata_raw = character(), metadata_sex = character(),
    metadata_status = character(),
    n_x_markers_found = integer(), n_y_markers_found = integer(),
    x_marker_score = numeric(), y_marker_score = numeric(),
    marker_call = character(), comparison_status = character(),
    concordant = logical(), status = character(), note = character(),
    stringsAsFactors = FALSE
  )
}
sex_check_df <- empty_sex_check_df()
sex_check_status <- "not_configured"
sex_check_reason <- ""
sex_check_profile_key <- if (!is.null(org$profile_key)) as_chr1(org$profile_key) else org_name
sex_check_profile_markers <- if (is.list(org$sex_markers)) org$sex_markers else list()
sex_check_profile_ok <- is.list(sex_check_profile_markers) &&
  identical(tolower(as_chr1(sex_check_profile_markers$status)), "validated")
marker_genes_from <- function(x) {
  if (is.null(x)) return(character())
  x <- trimws(as.character(unlist(x, use.names = FALSE)))
  x[!is.na(x) & nzchar(x)]
}
sex_x_declared <- marker_genes_from(sex_check_profile_markers$x_markers)
sex_y_declared <- marker_genes_from(sex_check_profile_markers$y_markers)
sex_x_found <- character()
sex_y_found <- character()
sex_col_found <- FALSE
sex_check_note <- "disabled (opt-in via qc.sex_check.enabled: true)"
if (isTRUE(qc$sex_check$enabled)) {
  sex_log <- function(msg) log_msg("qc", sprintf("Sex check: %s", msg))
  if (!sex_check_profile_ok || !length(sex_x_declared) || !length(sex_y_declared)) {
    sex_check_status <- "not_applicable"
    sex_check_reason <- sprintf(
      "Organism profile '%s' does not define a validated sex marker panel (need sex_markers.status: validated plus x_markers and y_markers); no marker-based sex calls were attempted.",
      sex_check_profile_key
    )
    sex_check_note <- sex_check_reason
    add_warning(
      "sex_check_not_applicable", "sex", target = sex_check_profile_key,
      metric = "sex_check_status", value = "not_applicable",
      threshold = "organism profile defines validated sex_markers",
      message = sprintf("Sex-marker check not applicable for organism profile '%s' (no validated marker panel).", sex_check_profile_key),
      explanation = paste(sex_check_limitations, collapse = " "),
      severity = "info"
    )
    sex_rows <- lapply(seq_len(n_samples), function(i) {
      data.frame(
        sample = sample_ids[i],
        biological_sex_column = if (nzchar(qc$sex_check$biological_sex_column)) qc$sex_check$biological_sex_column else "",
        metadata_raw = "", metadata_sex = "", metadata_status = "not_evaluated",
        n_x_markers_found = 0L, n_y_markers_found = 0L,
        x_marker_score = NA_real_, y_marker_score = NA_real_,
        marker_call = "not_evaluable", comparison_status = "not_applicable",
        concordant = NA, status = "not_applicable", note = sex_check_reason,
        stringsAsFactors = FALSE
      )
    })
    sex_check_df <- do.call(rbind, sex_rows)
    sex_log(sex_check_reason)
  } else {
    # Note: the pairing loop above shadows `counts` with a local table count;
    # `expr` retains the validated count-matrix gene IDs (rownames).
    sex_x_found <- intersect(sex_x_declared, rownames(expr))
    sex_y_found <- intersect(sex_y_declared, rownames(expr))
    if (!length(sex_x_found) && !length(sex_y_found)) {
      sex_check_status <- "not_applicable"
      sex_check_reason <- sprintf(
        "None of the validated sex marker genes for profile '%s' were found in the count matrix by exact gene ID (declared X: %s; declared Y: %s).",
        sex_check_profile_key,
        paste(sex_x_declared, collapse = ", "),
        paste(sex_y_declared, collapse = ", ")
      )
      sex_check_note <- sex_check_reason
      add_warning(
        "sex_check_not_applicable", "sex", target = sex_check_profile_key,
        metric = "sex_check_status", value = "not_applicable_markers_absent",
        threshold = "at least one validated X or Y marker gene present by exact ID",
        message = sprintf("Sex-marker check not applicable: no validated marker gene IDs for '%s' were found in the count matrix.", sex_check_profile_key),
        explanation = paste(sex_check_limitations, collapse = " "),
        severity = "info"
      )
      sex_rows <- lapply(seq_len(n_samples), function(i) {
        data.frame(
          sample = sample_ids[i],
          biological_sex_column = if (nzchar(qc$sex_check$biological_sex_column)) qc$sex_check$biological_sex_column else "",
          metadata_raw = "", metadata_sex = "", metadata_status = "not_evaluated",
          n_x_markers_found = 0L, n_y_markers_found = 0L,
          x_marker_score = NA_real_, y_marker_score = NA_real_,
          marker_call = "not_evaluable", comparison_status = "not_applicable",
          concordant = NA, status = "not_applicable", note = sex_check_reason,
          stringsAsFactors = FALSE
        )
      })
      sex_check_df <- do.call(rbind, sex_rows)
      sex_log(sex_check_reason)
    } else {
      sex_check_status <- "evaluated"
      sex_col <- qc$sex_check$biological_sex_column
      sex_col_found <- nzchar(sex_col) && sex_col %in% metadata_cols
      sex_meta_raw <- rep(NA_character_, n_samples)
      if (nzchar(sex_col) && !sex_col_found) {
        add_warning(
          "sex_check_column_not_found", "sex", target = sex_col,
          metric = "biological_sex_column", value = "not_found",
          threshold = "column must exist in samples table metadata columns",
          message = sprintf("Configured qc.sex_check.biological_sex_column '%s' is not a metadata column in the sample table; metadata comparison is skipped.", sex_col),
          explanation = "Marker-based calls are still reported; biological sex metadata comparison is not performed and samples are preserved as-is.",
          severity = "warning"
        )
      } else if (sex_col_found) {
        sex_meta_raw <- normalize_missing(samples[[sex_col]])
      }
      sex_x_scores <- if (length(sex_x_found)) {
        colMeans(expr[sex_x_found, sample_ids, drop = FALSE])
      } else {
        stats::setNames(rep(NA_real_, n_samples), sample_ids)
      }
      sex_y_scores <- if (length(sex_y_found)) {
        colMeans(expr[sex_y_found, sample_ids, drop = FALSE])
      } else {
        stats::setNames(rep(NA_real_, n_samples), sample_ids)
      }
      min_marker <- qc$sex_check$min_marker_log2_cpm
      min_margin <- qc$sex_check$min_call_margin
      sex_rows <- list()
      for (i in seq_len(n_samples)) {
        xv <- as.numeric(sex_x_scores[[sample_ids[i]]])
        yv <- as.numeric(sex_y_scores[[sample_ids[i]]])
        has_x <- is.finite(xv) && xv >= min_marker
        has_y <- is.finite(yv) && yv >= min_marker
        male_ok <- is.finite(yv) && yv >= min_marker
        if (is.finite(xv)) male_ok <- male_ok && (yv - xv) >= min_margin
        female_ok <- is.finite(xv) && xv >= min_marker
        if (is.finite(yv)) female_ok <- female_ok && (xv - yv) >= min_margin
        marker_call <- if (!is.finite(xv) && !is.finite(yv)) {
          "not_evaluable"
        } else if (male_ok && !female_ok) {
          "male"
        } else if (female_ok && !male_ok) {
          "female"
        } else {
          "ambiguous"
        }
        call_note <- sprintf(
          "x_score=%s; y_score=%s; min_marker_log2_cpm=%.3f; min_call_margin=%.3f",
          if (is.finite(xv)) format(round(xv, 4)) else "NA",
          if (is.finite(yv)) format(round(yv, 4)) else "NA",
          min_marker, min_margin
        )
        meta_raw_val <- sex_meta_raw[i]
        meta_sex <- ""
        meta_status <- "not_configured"
        if (nzchar(sex_col) && !sex_col_found) {
          meta_status <- "not_configured"
        } else if (sex_col_found) {
          if (is.na(meta_raw_val)) {
            meta_status <- "missing"
          } else {
            mkey <- tolower(trimws(as.character(meta_raw_val)))
            if (mkey %in% c("male", "m")) {
              meta_sex <- "male"; meta_status <- "available"
            } else if (mkey %in% c("female", "f")) {
              meta_sex <- "female"; meta_status <- "available"
            } else {
              meta_sex <- ""; meta_status <- "ambiguous"
            }
          }
        }
        comparison_status <- ""
        concordant <- NA
        if (marker_call == "not_evaluable") {
          comparison_status <- "not_evaluable"
        } else if (identical(meta_status, "ambiguous")) {
          comparison_status <- "metadata_ambiguous"
          add_warning(
            "sex_metadata_ambiguous", "sex", target = sample_ids[i],
            metric = "biological_sex_metadata", value = as_chr1(meta_raw_val),
            threshold = "accepted tokens: male/m, female/f",
            message = sprintf("Sample '%s' has unrecognized biological sex metadata value '%s' in column '%s'; comparison skipped for this sample.", sample_ids[i], as_chr1(meta_raw_val), sex_col),
            explanation = paste0("Only explicit tokens male/m and female/f are interpreted (no silent guessing). ", paste(sex_check_limitations, collapse = " ")),
            severity = "info"
          )
        } else if (identical(marker_call, "ambiguous")) {
          comparison_status <- "call_ambiguous"
          add_warning(
            "sex_call_ambiguous", "sex", target = sample_ids[i],
            metric = "sex_marker_call", value = "ambiguous",
            threshold = sprintf("marker score >= %.3f and margin >= %.3f over opposite marker set", min_marker, min_margin),
            message = sprintf("Sample '%s' has an ambiguous sex-marker call (%s); no male/female call was forced.", sample_ids[i], call_note),
            explanation = paste0("Ambiguous marker calls can reflect low marker expression, mixed tissue/cell composition, developmental stage or technical effects and cannot be used to confirm or refute recorded sex. ", paste(sex_check_limitations, collapse = " ")),
            severity = "info"
          )
        } else if (identical(meta_status, "missing")) {
          comparison_status <- "metadata_unavailable"
        } else if (identical(meta_status, "not_configured")) {
          comparison_status <- "metadata_not_configured"
        } else if (identical(marker_call, meta_sex)) {
          comparison_status <- "concordant"; concordant <- TRUE
        } else {
          comparison_status <- "mismatched"; concordant <- FALSE
          add_warning(
            "sex_mismatch", "sex", target = sample_ids[i],
            metric = "sex_marker_vs_metadata", value = sprintf("%s_vs_%s", marker_call, meta_sex),
            threshold = "marker-based sex call must match recorded biological sex",
            message = sprintf("Sample '%s' sex mismatch: marker-based call is '%s' but samples-table column '%s' records '%s' (%s).", sample_ids[i], marker_call, sex_col, meta_sex, call_note),
            explanation = paste0("A discordant marker/metadata sex pair can indicate a sample swap, mislabeled metadata, contamination or biological/technical factors affecting marker expression. Samples are preserved for review and are not removed or relabeled. ", paste(sex_check_limitations, collapse = " ")),
            severity = "warning"
          )
        }
        sex_rows[[length(sex_rows) + 1L]] <- data.frame(
          sample = sample_ids[i],
          biological_sex_column = if (nzchar(sex_col)) sex_col else "",
          metadata_raw = if (is.na(meta_raw_val)) "" else as_chr1(meta_raw_val),
          metadata_sex = meta_sex, metadata_status = meta_status,
          n_x_markers_found = as.integer(length(sex_x_found)),
          n_y_markers_found = as.integer(length(sex_y_found)),
          x_marker_score = if (is.finite(xv)) round(xv, 6) else NA_real_,
          y_marker_score = if (is.finite(yv)) round(yv, 6) else NA_real_,
          marker_call = marker_call, comparison_status = comparison_status,
          concordant = concordant, status = comparison_status,
          note = call_note, stringsAsFactors = FALSE
        )
      }
      sex_check_df <- do.call(rbind, sex_rows)
      sex_check_note <- sprintf(
        "evaluated: %d X marker(s) and %d Y marker(s) found; markers from organism profile '%s' (status=validated)",
        length(sex_x_found), length(sex_y_found), sex_check_profile_key
      )
      sex_log(sex_check_note)
    }
  }
}

# ---- opt-in sample identity / duplicate-expression diagnostics (issue #46) --
# Advisory pairwise Pearson-correlation diagnostic; self-pairs are excluded and
# pairs are classified against identical metadata profiles / shared paired
# subject metadata.  Samples are never removed, merged or relabeled.
sample_identity_limitations <- c(
  "High expression similarity is not proof of a sample swap or duplication: expected replicates, paired subject samples, clonal lines or samples sharing tissue/developmental state can correlate strongly; expected pairs are identified only from identical metadata profiles or a shared configured paired.subject_column.",
  "Pairwise similarity uses Pearson correlation on log2(CPM+1) of the selected top-variable genes (qc.max_genes); few variable genes, zero-variance samples or outlier-driven profiles can distort correlations; undefined correlations are skipped.",
  "Self-pairs (sample with itself) are excluded from evaluation and reported in the manifest; only pairs at or above the high-similarity threshold are exported to sample_identity_pairs.tsv.",
  "This diagnostic is advisory: flagged samples/pairs are preserved and are never removed, merged or relabeled; swaps between transcriptionally similar samples may remain undetectable."
)
empty_identity_pairs_df <- function() {
  data.frame(
    sample_a = character(), sample_b = character(),
    pearson_correlation = numeric(), pair_class = character(),
    expected_pair = logical(), duplicate_expression = logical(),
    warning_code = character(), note = character(),
    stringsAsFactors = FALSE
  )
}
sample_identity_pairs_df <- empty_identity_pairs_df()
sample_identity_status <- "not_configured"
sample_identity_reason <- ""
sample_identity_summary <- list(
  n_samples = as.integer(n_samples),
  n_pairs_total = as.integer(if (n_samples >= 2L) n_samples * (n_samples - 1L) / 2L else 0L),
  n_self_pairs_excluded = as.integer(n_samples),
  n_pairs_evaluated = NA_integer_,
  n_pairs_high_similarity = NA_integer_,
  n_pairs_unexpected_high_similarity = NA_integer_,
  n_pairs_expected_high_similarity = NA_integer_,
  n_pairs_duplicate_expression = NA_integer_
)
if (isTRUE(qc$sample_identity$enabled)) {
  if (n_samples < 2L || is.null(cor_mat) || !identical(cor_status, "ok")) {
    sample_identity_status <- "skipped"
    sample_identity_reason <- if (n_samples < 2L) {
      "fewer than 2 samples: no unordered sample pairs to evaluate"
    } else {
      "sample-sample correlation matrix unavailable (insufficient variable genes or skipped correlation step)"
    }
    add_warning(
      "sample_identity_skipped", "identity", target = "sample_identity",
      metric = "sample_identity_status", value = "skipped",
      threshold = ">= 2 samples and a computed sample correlation matrix",
      message = paste0("Sample identity/duplicate-expression diagnostics skipped: ", sample_identity_reason, "."),
      explanation = paste(sample_identity_limitations, collapse = " "),
      severity = "info"
    )
    sample_identity_summary$n_pairs_evaluated <- 0L
    sample_identity_summary$n_pairs_high_similarity <- 0L
    sample_identity_summary$n_pairs_unexpected_high_similarity <- 0L
    sample_identity_summary$n_pairs_expected_high_similarity <- 0L
    sample_identity_summary$n_pairs_duplicate_expression <- 0L
  } else {
    sample_identity_status <- "evaluated"
    high_thr <- qc$sample_identity$high_similarity_threshold
    dup_thr <- qc$sample_identity$duplicate_threshold
    paired_subject_values <- NULL
    if (isTRUE(paired_cfg$active) && nzchar(paired_cfg$subject_column) &&
        paired_cfg$subject_column %in% metadata_cols) {
      paired_subject_values <- normalize_missing(samples[[paired_cfg$subject_column]])
    }
    rows <- list()
    n_eval <- 0L; n_high <- 0L; n_unexp <- 0L; n_exp <- 0L; n_dup <- 0L
    for (i in seq_len(n_samples - 1L)) {
      for (j in seq.int(i + 1L, n_samples)) {
        r <- as.numeric(cor_mat[i, j])
        if (!is.finite(r)) next
        n_eval <- n_eval + 1L
        reasons <- character()
        if (!is.null(paired_subject_values)) {
          a <- paired_subject_values[i]; b <- paired_subject_values[j]
          if (!is.na(a) && !is.na(b) && identical(as.character(a), as.character(b))) {
            reasons <- c(reasons, sprintf("same paired subject (%s=%s)", paired_cfg$subject_column, a))
          }
        }
        if (length(metadata_cols)) {
          eq <- vapply(metadata_cols, function(cn) {
            a <- meta_raw[[cn]][i]; b <- meta_raw[[cn]][j]
            !is.na(a) && !is.na(b) && identical(as.character(a), as.character(b))
          }, logical(1))
          if (length(eq) && all(eq)) reasons <- c(reasons, "identical metadata profile")
        }
        expected <- length(reasons) > 0L
        pair_class <- if (expected) paste0("expected: ", paste(unique(reasons), collapse = "; ")) else "unexpected"
        if (r < high_thr) next
        n_high <- n_high + 1L
        if (expected) n_exp <- n_exp + 1L else n_unexp <- n_unexp + 1L
        is_dup <- r >= dup_thr
        target <- paste(sample_ids[i], sample_ids[j], sep = "|")
        warning_code <- ""
        pair_note <- if (expected) pair_class else "different metadata profile/paired subject: unexpected high similarity"
        if (is_dup) {
          n_dup <- n_dup + 1L
          warning_code <- "sample_duplicate_expression"
          add_warning(
            "sample_duplicate_expression", "identity", target = target,
            metric = "pearson_correlation_pair", value = round(r, 4),
            threshold = sprintf(">= %.4f (duplicate_threshold; high_similarity_threshold=%.4f)", dup_thr, high_thr),
            message = sprintf("Samples '%s' and '%s' have near-identical expression profiles (Pearson r=%.4f >= duplicate_threshold %.4f; %s).", sample_ids[i], sample_ids[j], r, dup_thr, pair_note),
            explanation = paste0("Near-identical expression profiles may indicate a duplicated library/sample or technical replicate; duplicated metadata alone does not prove equivalence. Samples are preserved for review and are not removed, merged or relabeled. ", paste(sample_identity_limitations, collapse = " ")),
            severity = "warning"
          )
        } else if (expected) {
          warning_code <- "sample_high_similarity_expected_pair"
          add_warning(
            "sample_high_similarity_expected_pair", "identity", target = target,
            metric = "pearson_correlation_pair", value = round(r, 4),
            threshold = sprintf(">= %.4f (high_similarity_threshold)", high_thr),
            message = sprintf("Samples '%s' and '%s' have high expression similarity (Pearson r=%.4f; expected pair: %s).", sample_ids[i], sample_ids[j], r, pair_note),
            explanation = paste0("High similarity is expected/reported separately when metadata is identical or samples share a paired subject; still review whether these are intentional replicates. Samples are preserved. ", paste(sample_identity_limitations, collapse = " ")),
            severity = "info"
          )
        } else {
          warning_code <- "sample_high_similarity_pair"
          add_warning(
            "sample_high_similarity_pair", "identity", target = target,
            metric = "pearson_correlation_pair", value = round(r, 4),
            threshold = sprintf(">= %.4f (high_similarity_threshold)", high_thr),
            message = sprintf("Unexpected high expression similarity between samples '%s' and '%s' (Pearson r=%.4f >= %.4f; %s).", sample_ids[i], sample_ids[j], r, high_thr, pair_note),
            explanation = paste0("High similarity between samples that are not an expected replicate/paired pair can indicate a sample swap, cross-contamination or duplicated library; this is not proof and should be reviewed with metadata/genotyping. Samples are preserved for review and are not removed, merged or relabeled. ", paste(sample_identity_limitations, collapse = " ")),
            severity = "warning"
          )
        }
        rows[[length(rows) + 1L]] <- data.frame(
          sample_a = sample_ids[i], sample_b = sample_ids[j],
          pearson_correlation = round(r, 6), pair_class = pair_class,
          expected_pair = expected, duplicate_expression = is_dup,
          warning_code = warning_code, note = pair_note,
          stringsAsFactors = FALSE
        )
      }
    }
    sample_identity_pairs_df <- if (length(rows)) do.call(rbind, rows) else empty_identity_pairs_df()
    sample_identity_summary$n_pairs_evaluated <- as.integer(n_eval)
    sample_identity_summary$n_pairs_high_similarity <- as.integer(n_high)
    sample_identity_summary$n_pairs_unexpected_high_similarity <- as.integer(n_unexp)
    sample_identity_summary$n_pairs_expected_high_similarity <- as.integer(n_exp)
    sample_identity_summary$n_pairs_duplicate_expression <- as.integer(n_dup)
    sample_identity_reason <- sprintf(
      "evaluated %d unordered pair(s) of %d possible (self-pairs excluded: %d); %d pair(s) >= high_similarity_threshold %.4f (%d unexpected, %d expected); %d duplicate_expression",
      n_eval,
      as.integer(if (n_samples >= 2L) n_samples * (n_samples - 1L) / 2L else 0L),
      as.integer(n_samples), n_high, high_thr, n_unexp, n_exp, n_dup
    )
    log_msg("qc", sprintf("Sample identity diagnostics: %s", sample_identity_reason))
  }
}

# ---- confounding among metadata columns -------------------------------------
conf_rows <- list()
conf_pairs <- if (length(metadata_cols) >= 2L) utils::combn(metadata_cols, 2L, simplify = FALSE) else list()
for (pair in conf_pairs) {
  v1 <- pair[1]; v2 <- pair[2]
  x <- col_info[[v1]]$values
  y <- col_info[[v2]]$values
  type1 <- col_info[[v1]]$type
  type2 <- col_info[[v2]]$type
  method <- "none"; estimate <- NA_real_; pvalue <- NA_real_; note <- ""
  complete_flag <- FALSE; flagged <- FALSE
  if (type1 %in% c("empty") || type2 %in% c("empty")) {
    note <- "empty metadata column"
  } else {
    ok <- !is.na(x) & !is.na(y)
    n_ok <- sum(ok)
    if (n_ok < 3L) {
      note <- sprintf("insufficient complete pairs (%d < 3)", n_ok)
    } else if (type1 == "numeric" && type2 == "numeric") {
      method <- "spearman_rank_correlation"
      xv <- as.numeric(x[ok]); yv <- as.numeric(y[ok])
      if (length(unique(xv)) < 2L || length(unique(yv)) < 2L) {
        note <- "constant numeric variable"
      } else {
        rx <- rank(xv, ties.method = "average")
        ry <- rank(yv, ties.method = "average")
        estimate <- suppressWarnings(stats::cor(rx, ry, method = "pearson"))
        if (!is.finite(estimate)) {
          note <- "correlation undefined"
          estimate <- NA_real_
        } else {
          if (abs(estimate) >= 1 - 1e-12) {
            pvalue <- 0
          } else if (n_ok > 2L) {
            tstat <- estimate * sqrt((n_ok - 2) / (1 - estimate^2))
            pvalue <- 2 * stats::pt(-abs(tstat), df = n_ok - 2)
          }
          flagged <- abs(estimate) >= qc$confounding_threshold
          complete_flag <- abs(estimate) >= 0.999
        }
      }
    } else if (type1 == "categorical" && type2 == "categorical") {
      method <- "cramers_v"
      xc <- as.character(x[ok]); yc <- as.character(y[ok])
      if (length(unique(xc)) < 2L || length(unique(yc)) < 2L) {
        note <- "constant categorical variable"
      } else {
        tab <- table(xc, yc)
        tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
        r <- nrow(tab); cc <- ncol(tab)
        if (r < 2L || cc < 2L) {
          note <- "insufficient contingency levels"
        } else {
          expected <- outer(rowSums(tab), colSums(tab)) / n_ok
          chi2 <- sum((tab - expected)^2 / expected)
          df <- (r - 1L) * (cc - 1L)
          estimate <- sqrt(max(0, chi2 / (n_ok * min(r - 1L, cc - 1L))))
          estimate <- min(1, estimate)
          pvalue <- stats::pchisq(chi2, df = df, lower.tail = FALSE)
          perfect_map <- all(rowSums(tab > 0) == 1L) || all(colSums(tab > 0) == 1L)
          complete_flag <- estimate >= 0.999 || perfect_map
          flagged <- complete_flag || estimate >= qc$confounding_threshold
          if (perfect_map) note <- "deterministic/nested mapping between levels"
          if (min(expected) < 1) {
            note <- paste(c(note[nzchar(note)], "some expected counts < 1 (small sample)"), collapse = "; ")
          }
        }
      }
    } else {
      method <- "correlation_ratio_eta2"
      if (type1 == "numeric") {
        xv <- as.numeric(x[ok]); gv <- as.character(y[ok])
      } else {
        xv <- as.numeric(y[ok]); gv <- as.character(x[ok])
      }
      if (length(unique(gv)) < 2L || length(unique(xv)) < 2L) {
        note <- "constant variable"
      } else {
        grand <- mean(xv)
        ss_total <- sum((xv - grand)^2)
        if (!is.finite(ss_total) || ss_total <= 0) {
          note <- "zero total variance"
        } else {
          groups <- split(xv, gv)
          k <- length(groups)
          ss_between <- sum(vapply(groups, function(g) length(g) * (mean(g) - grand)^2, numeric(1)))
          estimate <- max(0, min(1, ss_between / ss_total))
          if (estimate >= 0.999) {
            pvalue <- 0
          } else if (n_ok > k && (ss_total - ss_between) > 0) {
            fstat <- (ss_between / (k - 1)) / ((ss_total - ss_between) / (n_ok - k))
            pvalue <- stats::pf(fstat, df1 = k - 1, df2 = n_ok - k, lower.tail = FALSE)
          }
          flagged <- estimate >= qc$confounding_threshold
          complete_flag <- estimate >= 0.999
        }
      }
    }
  }
  conf_rows[[length(conf_rows) + 1L]] <- data.frame(
    var1 = v1, var2 = v2, type1 = type1, type2 = type2,
    n_complete = as.integer(if (type1 %in% c("empty") || type2 %in% c("empty")) 0L else sum(!is.na(col_info[[v1]]$values) & !is.na(col_info[[v2]]$values))),
    method = method, estimate = if (is.finite(estimate)) as.numeric(estimate) else NA_real_,
    abs_estimate = if (is.finite(estimate)) as.numeric(abs(estimate)) else NA_real_,
    pvalue = if (is.finite(pvalue)) as.numeric(pvalue) else NA_real_,
    threshold = qc$confounding_threshold,
    flagged = isTRUE(flagged),
    complete_confounding = isTRUE(complete_flag),
    note = note,
    stringsAsFactors = FALSE
  )
  if (isTRUE(flagged)) {
    code <- if (isTRUE(complete_flag)) "confounding_complete" else "confounding_strong"
    msg <- if (isTRUE(complete_flag)) {
      sprintf("Complete confounding/association between metadata '%s' and '%s' (%s = %.3f, n=%d%s).",
              v1, v2, method, estimate,
              sum(!is.na(col_info[[v1]]$values) & !is.na(col_info[[v2]]$values)),
              if (nzchar(note)) paste0("; ", note) else "")
    } else {
      sprintf("Strong association between metadata '%s' and '%s' (%s = %.3f >= %.2f, n=%d).",
              v1, v2, method, estimate, qc$confounding_threshold,
              sum(!is.na(col_info[[v1]]$values) & !is.na(col_info[[v2]]$values)))
    }
    add_warning(
      code, "confounding", target = paste0(v1, " ~ ", v2), metric = method,
      value = round(estimate, 4),
      threshold = sprintf(">= %.2f (complete >= 0.999 or deterministic mapping)", qc$confounding_threshold),
      message = msg,
      explanation = "Associated metadata variables can confound each other and make joint model effects non-identifiable or rank-deficient. Metadata is preserved as-is; review the model design/adjustment set."
    )
  }
}
confounding_df <- if (length(conf_rows)) {
  do.call(rbind, conf_rows)
} else {
  data.frame(var1 = character(), var2 = character(), type1 = character(), type2 = character(),
             n_complete = integer(), method = character(), estimate = numeric(),
             abs_estimate = numeric(), pvalue = numeric(), threshold = numeric(),
             flagged = logical(), complete_confounding = logical(), note = character(),
             stringsAsFactors = FALSE)
}

# ---- model design diagnostics ------------------------------------------------
write_design_row <- function(...) {
  row <- data.frame(..., stringsAsFactors = FALSE)
  row
}
empty_design_df <- function() {
  data.frame(
    model_name = character(), slug = character(), formula = character(),
    formula_source = character(), predictors = character(),
    n_samples_total = integer(), n_samples_complete = integer(),
    n_samples_dropped = integer(), design_rows = integer(),
    design_columns = integer(), design_rank = integer(), residual_df = integer(),
    rank_deficient = logical(), aliased_columns = character(),
    constant_predictors = character(), coefficient = character(),
    contrast = character(), effect_status = character(),
    effect_description = character(), status = character(),
    warnings = character(), note = character(),
    paired = logical(), subject_column = character(), n_subjects = integer(),
    subject_effect = character(), paired_status = character(),
    stringsAsFactors = FALSE
  )
}
rewrite_formula_expr <- function(expr, map) {
  design_rewrite_formula_expr(expr, map)
}

design_rows <- list()
for (mi in seq_along(models)) {
  m <- models[[mi]]
  if (!is.list(m)) next
  name <- if (!is.null(m$name) && nzchar(as_chr1(m$name))) as_chr1(m$name) else paste0("model_", mi)
  slug <- as_chr1(m$slug)
  label <- if (nzchar(slug)) sprintf("%s [%s]", name, slug) else name
  model_warns <- character()
  mw <- function(code, msg, explanation = "", metric = "", value = "", threshold = "", severity = "warning") {
    model_warns <<- c(model_warns, code)
    if (!nzchar(as_chr1(metric))) metric <- "design_diagnostic"
    if (!nzchar(as_chr1(threshold))) {
      threshold <- switch(
        code,
        design_spec_invalid = "coefficient XOR contrast; valid reference_levels",
        design_contrast_invalid = "valid contrast specification required",
        design_formula_invalid = "valid right-hand-side R formula required",
        design_predictor_missing = "predictor must exist in samples table",
        design_reference_unknown_predictor = "reference_levels predictors must be model predictors",
        design_no_complete_samples = ">= 1 complete predictor row",
        design_reference_level_missing = "reference level must be observed",
        design_matrix_error = "model.matrix succeeds",
        design_coefficient_missing = "coefficient must be a non-intercept design column",
        design_paired_spec_invalid = "paired model spec must be consistent with paired.subject_column",
        design_effect_not_estimable = "effect vector must lie in the row space of the design matrix",
        "design diagnostic condition not satisfied (see message)"
      )
    }
    add_warning(code, "design", target = label, metric = metric, value = value,
                threshold = threshold, message = msg, explanation = explanation,
                severity = severity)
  }
  row <- list(
    model_name = name, slug = slug, formula = "", formula_source = "",
    predictors = "", n_samples_total = as.integer(n_samples),
    n_samples_complete = NA_integer_, n_samples_dropped = NA_integer_,
    design_rows = NA_integer_, design_columns = NA_integer_,
    design_rank = NA_integer_, residual_df = NA_integer_,
    rank_deficient = NA, aliased_columns = "", constant_predictors = "",
    coefficient = "", contrast = "", effect_status = "",
    effect_description = "", status = "", warnings = "", note = "",
    paired = FALSE, subject_column = "", n_subjects = NA_integer_,
    subject_effect = "", paired_status = "not_applicable"
  )
  finish_model <- function() {
    row$warnings <- paste(unique(model_warns), collapse = ";")
    design_rows[[length(design_rows) + 1L]] <<- as.data.frame(row, stringsAsFactors = FALSE)
  }

  formula_explicit <- model_text(m$formula)
  coef_explicit <- model_text(m$coefficient)
  model_paired_flag <- m$paired
  if (!is.null(model_paired_flag)) {
    if (is.list(model_paired_flag)) model_paired_flag <- unlist(model_paired_flag, use.names = FALSE)
    if (!is.logical(model_paired_flag) || length(model_paired_flag) != 1L || is.na(model_paired_flag)) {
      mw("design_spec_invalid", sprintf("Model '%s': `paired` must be true, false or null.", name),
         "Invalid model paired flag; design diagnostics skipped.", metric = "paired", value = "invalid")
      row$status <- "invalid_spec"
      finish_model()
      next
    }
  }
  if (isTRUE(model_paired_flag) && !isTRUE(paired_cfg$active)) {
    mw("design_paired_spec_invalid",
       sprintf("Model '%s': `paired: true` requires top-level paired.subject_column configuration.", name),
       "Add `paired: {subject_column: ...}` to config or remove `paired: true`.")
    row$status <- "invalid_paired_spec"
    finish_model()
    next
  }
  row$coefficient <- if (is.null(coef_explicit)) "" else coef_explicit
  contrast_spec <- design_normalize_contrast(m$contrast)
  contrast_raw <- if (identical(contrast_spec$status, "absent")) NULL else m$contrast
  if (!is.null(coef_explicit) && !is.null(contrast_raw)) {
    mw("design_spec_invalid", sprintf("Model '%s': both coefficient and contrast are specified.", name),
       "Specify either coefficient or contrast; design diagnostics skipped.", metric = "effect_spec", value = "coefficient+contrast")
    row$status <- "invalid_spec"
    finish_model()
    next
  }
  contrast_factor <- contrast_num <- contrast_den <- NULL
  if (!is.null(contrast_raw)) {
    if (identical(contrast_spec$status, "invalid")) {
      mw("design_contrast_invalid", sprintf("Model '%s': contrast must define factor, numerator and denominator.", name),
         "Invalid contrast specification; design diagnostics skipped.", metric = "contrast", value = "incomplete")
      row$status <- "invalid_contrast"
      finish_model()
      next
    }
    contrast_factor <- contrast_spec$factor
    contrast_num <- contrast_spec$numerator
    contrast_den <- contrast_spec$denominator
    row$contrast <- contrast_spec$display
    if (identical(contrast_num, contrast_den)) {
      mw("design_contrast_invalid", sprintf("Model '%s': contrast numerator and denominator must differ.", name),
         "Invalid contrast specification; design diagnostics skipped.", metric = "contrast", value = row$contrast)
      row$status <- "invalid_contrast"
      finish_model()
      next
    }
  }
  ref_levels <- list()
  ref_raw <- m$reference_levels
  if (!is.null(ref_raw)) {
    if (!is.list(ref_raw) || is.null(names(ref_raw)) || any(!nzchar(names(ref_raw)))) {
      mw("design_spec_invalid", sprintf("Model '%s': reference_levels must be a mapping predictor -> level.", name),
         "Invalid reference_levels specification; design diagnostics skipped.", metric = "reference_levels")
      row$status <- "invalid_reference_levels"
      finish_model()
      next
    }
    ref_levels <- lapply(ref_raw, function(x) as_chr1(x))
    names(ref_levels) <- names(ref_raw)
  }

  formula_input <- NULL
  if (!is.null(formula_explicit)) {
    formula_info <- design_parse_formula(formula_explicit)
    if (!isTRUE(formula_info$ok)) {
      if (identical(formula_info$error, "invalid_formula_syntax")) {
        mw("design_formula_invalid", sprintf("Model '%s': invalid formula '%s': %s", name, formula_info$fstr, formula_info$message),
           "Formula syntax is invalid; design diagnostics skipped.")
      } else if (identical(formula_info$error, "formula_has_response")) {
        mw("design_formula_invalid", sprintf("Model '%s': formula must not contain a response variable.", name),
           "Use a right-hand-side-only formula such as '~ Condition + Age'; design diagnostics skipped.")
      } else {
        mw("design_formula_invalid", sprintf("Model '%s': formula must reference explicit predictor columns.", name),
           "Design diagnostics skipped.")
      }
      row$status <- "invalid_formula"
      finish_model()
      next
    }
    formula_input <- formula_info$formula_input
    predictors <- formula_info$predictors
    row$formula <- formula_info$fstr
    row$formula_source <- "config"
  } else {
    derived <- design_derived_predictors(name)
    predictors <- derived$predictors
    if (!length(predictors)) {
      mw("design_formula_invalid", sprintf("Model '%s': cannot derive predictors from model name.", name),
         "Provide an explicit formula in config$models[] or use 'Predictor' / 'A + B' model names.")
      row$status <- "invalid_formula"
      finish_model()
      next
    }
    row$formula <- derived$formula
    row$formula_source <- "derived"
  }
  # Paired/repeated-measures model resolution (mirrors modern_de design stage):
  # derived formulas prepend subject_column unless paired: false; explicit
  # formulas must be consistent with the model paired flag.
  paired_res <- design_resolve_paired(
    formula_explicit, model_paired_flag, predictors, paired_cfg
  )
  if (!isTRUE(paired_res$ok)) {
    if (identical(paired_res$error, "paired_true_requires_subject_in_formula")) {
      mw("design_paired_spec_invalid",
         sprintf("Model '%s': `paired: true` requires subject_column '%s' in the design formula.",
                 name, paired_cfg$subject_column),
         "Add the subject fixed effect to the formula or remove `paired: true`.")
    } else if (identical(paired_res$error, "paired_false_conflicts_subject_in_formula")) {
      mw("design_paired_spec_invalid",
         sprintf("Model '%s': `paired: false` conflicts with a formula containing subject_column '%s'.",
                 name, paired_cfg$subject_column),
         "Remove `paired: false` or the subject term from the formula.")
    } else if (identical(paired_res$error, "paired_false_conflicts_subject_in_derived")) {
      mw("design_paired_spec_invalid",
         sprintf("Model '%s': `paired: false` conflicts with subject_column '%s' in derived predictors.",
                 name, paired_cfg$subject_column),
         "Remove `paired: false` or rename the model.")
    } else {
      mw("design_paired_spec_invalid",
         sprintf("Model '%s': `paired: true` requires top-level paired.subject_column configuration.", name),
         "Add `paired: {subject_column: ...}` to config or remove `paired: true`.")
    }
    row$status <- "invalid_paired_spec"
    finish_model()
    next
  }
  if (isTRUE(paired_res$changed)) {
    predictors <- paired_res$predictors
    row$formula <- paired_res$formula
    row$formula_source <- paired_res$formula_source
  }
  paired_model <- isTRUE(paired_res$paired_model)
  paired_subject_omitted <- isTRUE(paired_res$subject_omitted)
  if (isTRUE(paired_model)) {
    row$paired <- TRUE
    row$subject_column <- paired_cfg$subject_column
    row$subject_effect <- "fixed"
  } else if (isTRUE(paired_cfg$active) && isTRUE(paired_subject_omitted)) {
    row$paired_status <- "subject_omitted"
    mw("paired_subject_omitted",
       sprintf("Model '%s' does not include paired subject_column '%s'; treated as an unpaired model.",
               name, paired_cfg$subject_column),
       "Set model `paired: false` to confirm an unpaired analysis, or include the subject fixed effect in the formula.",
       metric = "paired", value = "subject_omitted", severity = "info")
  }
  row$predictors <- paste(predictors, collapse = ";")
  missing_preds <- setdiff(predictors, all_cols)
  if (length(missing_preds)) {
    mw("design_predictor_missing", sprintf("Model '%s': predictor(s) not found in sample table: %s.", name, paste(missing_preds, collapse = ", ")),
       "Design diagnostics skipped; add columns to the sample table or fix model definition.")
    row$status <- "missing_predictor"
    finish_model()
    next
  }
  unknown_ref <- setdiff(names(ref_levels), predictors)
  if (length(unknown_ref)) {
    mw("design_reference_unknown_predictor", sprintf("Model '%s': reference_levels refer to predictor(s) not in model: %s.", name, paste(unknown_ref, collapse = ", ")),
       "Unknown reference_levels entries are ignored by design diagnostics; fix config model spec.")
  }
  factor_preds <- intersect(unique(c(
    names(ref_levels), if (!is.null(contrast_factor)) contrast_factor,
    if (isTRUE(paired_model)) paired_cfg$subject_column
  )), predictors)
  if (!is.null(contrast_factor) && !(contrast_factor %in% predictors)) {
    mw("design_contrast_invalid", sprintf("Model '%s': contrast factor '%s' is not a model predictor.", name, contrast_factor),
       "Invalid contrast specification; effect is not estimable.")
  }


  meta_preds <- as.data.frame(lapply(predictors, function(p) col_info[[p]]$values), check.names = FALSE)
  colnames(meta_preds) <- predictors
  rownames(meta_preds) <- sample_ids
  keep <- stats::complete.cases(meta_preds)
  n_complete <- sum(keep)
  row$n_samples_complete <- as.integer(n_complete)
  row$n_samples_dropped <- as.integer(n_samples - n_complete)
  if (isTRUE(paired_model)) {
    row$n_subjects <- as.integer(length(unique(as.character(meta_preds[[paired_cfg$subject_column]][keep]))))
  }
  if (n_complete < 1L) {
    mw("design_no_complete_samples", sprintf("Model '%s': no samples have complete values for predictors: %s.", name, paste(predictors, collapse = ", ")),
       "Design rank cannot be evaluated; incomplete metadata samples are preserved in QC tables.")
    row$status <- "no_complete_samples"
    finish_model()
    next
  }
  if (row$n_samples_dropped > 0L) {
    mw("design_incomplete_cases",
       sprintf("Model '%s': %d sample(s) have missing predictor values; design diagnostic uses %d complete sample(s).",
               name, row$n_samples_dropped, n_complete),
       "QC retains all samples and metadata as-is; matching modeling behavior, the design matrix diagnostic uses complete predictor rows only.",
       metric = "n_samples_dropped", value = row$n_samples_dropped,
       threshold = "> 0 incomplete predictor rows", severity = "info")
  }
  meta2 <- meta_preds[keep, , drop = FALSE]
  safe_predictors <- make.names(predictors, unique = TRUE)
  predictor_safe <- stats::setNames(safe_predictors, predictors)
  constant_preds <- character()
  factor_error <- FALSE
  for (i in seq_along(predictors)) {
    p <- predictors[i]; sp <- safe_predictors[i]
    info <- col_info[[p]]
    v <- meta2[[p]]
    if (p %in% factor_preds || info$type != "numeric") {
      ch <- trimws(as.character(v))
      vals <- sort(unique(ch[!is.na(ch)]))
      if (length(vals) < 2L) {
        constant_preds <- c(constant_preds, p)
        factor_error <- TRUE
        meta2[[sp]] <- factor(ch, levels = if (length(vals)) vals else character())
        next
      }
      ref <- if (p %in% names(ref_levels)) ref_levels[[p]] else NULL
      if (!is.null(ref) && !(ref %in% vals)) {
        mw("design_reference_level_missing",
           sprintf("Model '%s': reference level '%s' for predictor '%s' is not among observed levels: %s.",
                   name, ref, p, paste(vals, collapse = ", ")),
           "Design diagnostics use observed alphabetical levels; fix reference_levels in config.")
        ref <- NULL
      }
      lv <- if (!is.null(ref)) c(ref, setdiff(vals, ref)) else vals
      meta2[[sp]] <- factor(ch, levels = lv)
    } else {
      num <- as.numeric(v)
      if (any(!is.finite(num))) {
        msg <- sprintf("Model '%s': predictor '%s' contains non-finite values.", name, p)
        mw("design_matrix_error", msg, "Design diagnostics skipped.")
        factor_error <- TRUE
        next
      }
      u <- unique(num)
      if (length(u) < 2L) {
        constant_preds <- c(constant_preds, p)
      }
      rng <- diff(range(num))
      meta2[[sp]] <- if (is.finite(rng) && rng > 0) num / rng else num
    }
  }
  row$constant_predictors <- paste(constant_preds, collapse = ";")
  if (length(constant_preds)) {
    for (cp in constant_preds) {
      mw("design_constant_predictor",
         sprintf("Model '%s': predictor '%s' is constant across complete samples.", name, cp),
         "A constant predictor cannot be estimated and causes aliasing with the intercept; review model design.",
         metric = "predictor", value = cp, threshold = "< 2 distinct values")
    }
  }
  if (factor_error && length(constant_preds)) {
    row$status <- "constant_predictor"
    row$effect_status <- "not_evaluated"
    finish_model()
    next
  }

  if (!is.null(formula_input)) {
    rhs <- rewrite_formula_expr(formula_input[[length(formula_input)]], predictor_safe)
    design_formula <- tryCatch(eval(call("~", rhs)), error = function(e) e)
  } else {
    design_formula <- tryCatch(stats::as.formula(paste("~", paste(safe_predictors, collapse = " + "))), error = function(e) e)
  }
  if (inherits(design_formula, "error")) {
    mw("design_formula_invalid", sprintf("Model '%s': cannot build formula after predictor name mapping: %s", name, conditionMessage(design_formula)),
       "Design diagnostics skipped.")
    row$status <- "invalid_formula"
    finish_model()
    next
  }
  design <- tryCatch(stats::model.matrix(design_formula, data = meta2), error = function(e) e)
  if (inherits(design, "error")) {
    mw("design_matrix_error", sprintf("Model '%s': model.matrix failed: %s", name, conditionMessage(design)),
       "Design rank cannot be evaluated; check predictor types/formula.")
    row$status <- "error"
    finish_model()
    next
  }
  if (anyNA(design)) {
    mw("design_matrix_na", sprintf("Model '%s': design matrix contains NA values.", name),
       "Design rank cannot be evaluated without missing values; check metadata.")
    row$status <- "error"
    finish_model()
    next
  }
  design_info <- design_matrix_info(design)
  rank <- design_info$design_rank
  row$design_rows <- design_info$design_rows
  row$design_columns <- design_info$design_columns
  row$design_rank <- rank
  row$residual_df <- design_info$residual_df
  rank_def <- isTRUE(design_info$rank_deficient)
  row$rank_deficient <- rank_def
  if (rank_def) {
    aliased <- design_info$aliased_columns
    row$aliased_columns <- paste(aliased, collapse = ";")
    mw("design_rank_deficient",
       sprintf("Model '%s': design matrix is rank-deficient (rank %d < %d columns); aliased/linearly dependent column(s): %s.",
               name, rank, design_info$design_columns, paste(aliased, collapse = ", ")),
       "Rank deficiency means some coefficients/effects are not identifiable (collinear or aliased predictors, e.g. confounded metadata). Model design is not modified automatically.",
       metric = "design_rank", value = sprintf("%d/%d", rank, design_info$design_columns),
       threshold = "rank < ncol(design)")
  }
  if (!("(Intercept)" %in% colnames(design))) {
    mw("design_no_intercept", sprintf("Model '%s': design matrix has no intercept column.", name),
       "Models without an intercept can change interpretation; include '~ ...' with an intercept unless intentional.",
       metric = "design_columns", value = paste(colnames(design), collapse = ","), threshold = "intercept expected")
  }
  paired_scaling <- if (isTRUE(paired_model)) {
    paired_design_scaling(design, row$n_subjects)
  } else {
    NULL
  }
  if (isTRUE(paired_scaling$large_design)) {
    mw("design_large_paired_fixed_effects",
       sprintf("Model '%s': %s", name, paired_scaling$message),
       paste0("Fixed subject-effect dummies add one coefficient per subject: the design matrix ",
              "grows linearly and can become slow/large for cohorts above the documented practical ",
              "threshold. Fixed effects target within-subject (conditional) effects, not ",
              "population-level variance; see docs/validation/paired_design_scaling.md and ",
              "docs/validation/paired_random_effects_assessment.md."),
       metric = "n_subjects", value = row$n_subjects,
       threshold = sprintf(">= %d subjects or >= %d coefficients (or >= %d matrix cells)",
                           paired_scaling$warn_subjects, paired_scaling$warn_columns,
                           paired_scaling$warn_cells))
  }
  non_int_cols <- setdiff(colnames(design), "(Intercept)")
  effect_status <- "ok"; effect_desc <- ""; effect_vec <- NULL
  if (!is.null(contrast_raw) && !is.null(contrast_factor) && contrast_factor %in% predictors) {
    tlabels <- attr(stats::terms(design_formula), "term.labels")
    if (isTRUE(paired_model) && identical(contrast_factor, paired_cfg$subject_column)) {
      effect_status <- "invalid"
      effect_desc <- "contrast factor is the paired subject column"
      mw("design_contrast_invalid",
         sprintf("Model '%s': contrast factor cannot be the paired subject_column '%s'.", name, paired_cfg$subject_column),
         "Paired contrasts must target within-subject condition/time predictors; subject terms are blocking/nuisance fixed effects.",
         metric = "contrast", value = row$contrast)
    } else if (any(grepl(":", tlabels, fixed = TRUE))) {
      effect_status <- "invalid"
      effect_desc <- "contrast unsupported with interaction terms"
      mw("design_contrast_invalid",
         sprintf("Model '%s': explicit contrast is not supported with interaction terms.", name),
         "Use coefficient or a main-effects formula; effect diagnostics marked invalid.",
         metric = "contrast", value = row$contrast)
    } else if (!(contrast_factor %in% factor_preds) && col_info[[contrast_factor]]$type == "numeric") {
      # contrast factor was added to factor_preds above; this branch is defensive
      effect_status <- "invalid"
      effect_desc <- "contrast factor is not categorical"
      mw("design_contrast_invalid",
         sprintf("Model '%s': contrast factor '%s' is not categorical.", name, contrast_factor),
         "Contrast requires a categorical factor; effect diagnostics marked invalid.",
         metric = "contrast", value = row$contrast)
    } else {
      f_safe <- predictor_safe[[contrast_factor]]
      fv <- meta2[[f_safe]]
      lv <- levels(fv)
      if (!(contrast_num %in% lv)) {
        effect_status <- "invalid"
        mw("design_contrast_invalid",
           sprintf("Model '%s': contrast numerator '%s' not found in levels of '%s': %s.",
                   name, contrast_num, contrast_factor, paste(lv, collapse = ", ")),
           "Effect diagnostics marked invalid; fix contrast in config.",
           metric = "contrast", value = row$contrast)
      }
      if (!(contrast_den %in% lv)) {
        effect_status <- "invalid"
        mw("design_contrast_invalid",
           sprintf("Model '%s': contrast denominator '%s' not found in levels of '%s': %s.",
                   name, contrast_den, contrast_factor, paste(lv, collapse = ", ")),
           "Effect diagnostics marked invalid; fix contrast in config.",
           metric = "contrast", value = row$contrast)
      }
      if (effect_status != "invalid") {
        effect_desc <- sprintf("contrast: %s %s vs %s", contrast_factor, contrast_num, contrast_den)
        cv_res <- design_contrast_vector(
          design, design_formula, meta2, f_safe, contrast_num, contrast_den
        )
        if (identical(cv_res$status, "not_factor")) {
          effect_status <- "invalid"
          mw("design_contrast_invalid", sprintf("Model '%s': contrast factor '%s' is not categorical.", name, contrast_factor),
             "Contrast requires a categorical factor; effect diagnostics marked invalid.",
             metric = "contrast", value = row$contrast)
        } else if (identical(cv_res$status, "levels_missing")) {
          effect_status <- "invalid"
          mw("design_contrast_invalid", sprintf("Model '%s': contrast levels are not present in factor '%s'.", name, contrast_factor),
             "Effect diagnostics marked invalid; fix contrast in config.",
             metric = "contrast", value = row$contrast)
        } else if (identical(cv_res$status, "align_failed")) {
          effect_status <- "invalid"
          mw("design_contrast_invalid", sprintf("Model '%s': failed to align contrast with design columns.", name),
             "Effect diagnostics marked invalid.", metric = "contrast", value = row$contrast)
        } else if (identical(cv_res$status, "na") || identical(cv_res$status, "zero")) {
          effect_status <- "non_estimable"
          mw("design_contrast_zero", sprintf("Model '%s': contrast vector is zero or contains NA.", name),
             "The contrast does not estimate a nonzero effect in this design; review model/contrast.",
             metric = "contrast", value = row$contrast)
        } else {
          effect_vec <- cv_res$vector
          if (!isTRUE(design_effect_estimable(design, effect_vec))) {
            effect_status <- "non_estimable"
            mw("design_effect_not_estimable",
               sprintf("Model '%s': contrast vector for '%s' is not estimable in this design matrix%s.",
                       name, row$contrast,
                       if (isTRUE(paired_model)) paste0(" (paired subject_column '", paired_cfg$subject_column, "')") else ""),
               "The contrast vector is not in the row space of the design matrix (aliased/collinear predictors); the effect cannot be estimated.",
               metric = "contrast", value = row$contrast)
          }
        }
      }
    }
  } else if (!is.null(coef_explicit)) {
    if (!(coef_explicit %in% non_int_cols)) {
      effect_status <- "invalid"
      effect_desc <- sprintf("coefficient '%s' not found", coef_explicit)
      mw("design_coefficient_missing",
         sprintf("Model '%s': coefficient '%s' not found in design columns: %s.",
                 name, coef_explicit, paste(non_int_cols, collapse = ", ")),
         "Effect diagnostics marked invalid; fix coefficient in config.",
         metric = "coefficient", value = coef_explicit)
    } else {
      effect_desc <- sprintf("coefficient '%s'", coef_explicit)
      effect_vec <- design_coefficient_vector(design, coef_explicit)
      if (!isTRUE(design_effect_estimable(design, effect_vec))) {
        effect_status <- "non_estimable"
        mw("design_effect_not_estimable",
           sprintf("Model '%s': coefficient '%s' is not estimable in this design matrix%s.",
                   name, coef_explicit,
                   if (isTRUE(paired_model)) paste0(" (paired subject_column '", paired_cfg$subject_column, "')") else ""),
           "The coefficient is aliased/linearly dependent on other design columns; the effect cannot be estimated.",
           metric = "coefficient", value = coef_explicit)
      }
    }
  } else {
    if (length(non_int_cols) == 1L) {
      effect_desc <- sprintf("derived single coefficient '%s'", non_int_cols[1])
      effect_vec <- design_coefficient_vector(design, non_int_cols[1])
      if (!isTRUE(design_effect_estimable(design, effect_vec))) {
        effect_status <- "non_estimable"
        mw("design_effect_not_estimable",
           sprintf("Model '%s': derived coefficient '%s' is not estimable in this design matrix%s.",
                   name, non_int_cols[1],
                   if (isTRUE(paired_model)) paste0(" (paired subject_column '", paired_cfg$subject_column, "')") else ""),
           "The coefficient is aliased/linearly dependent on other design columns; the effect cannot be estimated.",
           metric = "coefficient", value = non_int_cols[1])
      }
    } else if (length(non_int_cols) > 1L) {
      effect_status <- "ambiguous"
      effect_desc <- paste("ambiguous:", paste(non_int_cols, collapse = ", "))
      mw("design_ambiguous_effect",
         sprintf("Model '%s' has %d non-intercept coefficients (%s) without explicit coefficient/contrast.",
                 name, length(non_int_cols), paste(non_int_cols, collapse = ", ")),
         "The tested effect is ambiguous; specify coefficient or contrast in config$models[] (modern_de rejects this configuration).",
         metric = "non_intercept_coefficients", value = length(non_int_cols),
         threshold = "> 1 without coefficient/contrast")
    } else {
      effect_status <- "no_effect"
      effect_desc <- "no non-intercept coefficients"
      mw("design_no_effect",
         sprintf("Model '%s' has no non-intercept coefficients in the design matrix.", name),
         "There is no predictor effect to test; review model formula.",
         metric = "non_intercept_coefficients", value = 0L, threshold = "== 0")
    }
  }
  row$effect_status <- effect_status
  row$effect_description <- effect_desc
  if (isTRUE(paired_model)) {
    if (rank_def) {
      row$paired_status <- "rank_deficient"
    } else if (!is.null(paired_diag$summary) && nrow(paired_diag$summary)) {
      ps <- as_chr1(paired_diag$summary$status[1])
      row$paired_status <- if (nzchar(ps)) ps else "ok"
    } else {
      row$paired_status <- "ok"
    }
  } else if (!identical(row$paired_status, "subject_omitted")) {
    row$paired_status <- if (isTRUE(paired_cfg$active)) "not_paired" else "not_configured"
  }
  row$status <- if (rank_def) "rank_deficient" else if (length(constant_preds)) "constant_predictor" else "ok"
  row$note <- paste(c(
    if (nrow(meta2) < 3L) sprintf("only %d complete sample(s)", nrow(meta2)),
    if (length(constant_preds)) sprintf("constant predictor(s): %s", paste(constant_preds, collapse = ", ")),
    if (rank_def) sprintf("aliased: %s", row$aliased_columns)
  ), collapse = "; ")
  finish_model()
}
design_df <- if (length(design_rows)) do.call(rbind, design_rows) else empty_design_df()

# ---- thresholds table --------------------------------------------------------
paired_param_value <- if (isTRUE(paired_cfg$active)) {
  sprintf("subject_column=%s; condition_column=%s%s; design=%s; subject_effect=%s",
          paired_cfg$subject_column,
          if (nzchar(paired_cfg$condition_column)) paired_cfg$condition_column else "(none)",
          if (paired_condition_inferred) " (inferred from model)" else "",
          paired_cfg$design, paired_cfg$subject_effect)
} else {
  "(not configured)"
}
sex_param_value <- if (isTRUE(qc$sex_check$enabled)) {
  sprintf("enabled; status=%s; organism_profile=%s; biological_sex_column=%s; markers_found=X:%d,Y:%d",
          sex_check_status, sex_check_profile_key,
          if (nzchar(qc$sex_check$biological_sex_column)) qc$sex_check$biological_sex_column else "(none)",
          length(sex_x_found), length(sex_y_found))
} else {
  "(not configured)"
}
sex_threshold_value <- sprintf("min_marker_log2_cpm=%.3f; min_call_margin=%.3f",
                               qc$sex_check$min_marker_log2_cpm,
                               qc$sex_check$min_call_margin)
identity_param_value <- if (isTRUE(qc$sample_identity$enabled)) {
  sprintf("enabled; status=%s; n_pairs_evaluated=%s; n_pairs_high_similarity=%s; n_pairs_duplicate_expression=%s",
          sample_identity_status,
          as_chr1(sample_identity_summary$n_pairs_evaluated),
          as_chr1(sample_identity_summary$n_pairs_high_similarity),
          as_chr1(sample_identity_summary$n_pairs_duplicate_expression))
} else {
  "(not configured)"
}
identity_threshold_value <- sprintf("high_similarity_threshold=%.4f; duplicate_threshold=%.4f; self_pairs_excluded=%d",
                                    qc$sample_identity$high_similarity_threshold,
                                    qc$sample_identity$duplicate_threshold,
                                    as.integer(n_samples))
thresholds_df <- data.frame(
  parameter = c("max_genes", "low_library_factor", "high_library_factor",
                "low_detected_factor", "correlation_threshold",
                "clustering_correlation_threshold", "confounding_threshold",
                "outlier_z", "min_samples", "pairing_columns",
                "paired_design", "paired_missing_pairs",
                "paired_duplicate_observations", "paired_subject_confounding",
                "sex_check", "sex_check_thresholds",
                "sex_check_limitations", "sample_identity",
                "sample_identity_thresholds", "sample_identity_limitations"),
  value = c(
    as.character(qc$max_genes),
    as.character(qc$low_library_factor),
    as.character(qc$high_library_factor),
    as.character(qc$low_detected_factor),
    as.character(qc$correlation_threshold),
    as.character(qc$clustering_correlation_threshold),
    as.character(qc$confounding_threshold),
    as.character(qc$outlier_z),
    as.character(qc$min_samples),
    if (length(qc$pairing_columns)) paste(qc$pairing_columns, collapse = ",") else "(none)",
    paired_param_value,
    "subject x condition cells",
    "> 1 sample per subject x condition cell",
    "fraction of subjects with a single level of the variable",
    sex_param_value,
    sex_threshold_value,
    paste(sex_check_limitations, collapse = " "),
    identity_param_value,
    identity_threshold_value,
    paste(sample_identity_limitations, collapse = " ")
  ),
  rule = c(
    "top-variable genes selected by variance of log2(CPM+1) for PCA/MDS/correlations/clustering",
    "sample flagged library_size_outlier (low) when library_size < factor * median(library_size)",
    "sample flagged library_size_outlier (high) when library_size > factor * median(library_size)",
    "sample flagged detected_genes_outlier when detected_genes < factor * median(detected_genes)",
    "sample flagged low_sample_correlation when mean Pearson correlation to others < threshold",
    "average-linkage hierarchical clustering on 1 - Pearson correlation, cut at height 1 - threshold",
    "metadata pair flagged strong when association >= threshold (complete at >= 0.999 or deterministic mapping)",
    "PCA centroid-distance robust z-score threshold for pca_outlier",
    "warning low_sample_count when n_samples < threshold",
    "explicit pairing columns (in addition to ID-like column names with repeated values)",
    "explicit paired.subject_column (fixed subject effect); supported designs: paired, repeated_measures; subject_effect=fixed only (random/blocking duplicateCorrelation unsupported)",
    "subject flagged paired_missing_pair when observed condition levels < global condition levels; global paired_unbalanced warning",
    "subject x condition cell with >1 sample flagged paired_duplicate_observation (samples retained, not aggregated)",
    "complete subject x variable confounding (subject nested in variable, fraction subjects single-level == 1) flagged paired_subject_condition_confounded / paired_subject_variable_nested; partial (0 < fraction < 1) flagged paired_partial_confounding",
    "opt-in organism-aware X/Y sex-marker diagnostic: validated organism profiles only (currently human/mouse); unsupported profiles report not_applicable; no samples removed/relabeled",
    "marker call male/female requires marker score >= min_marker_log2_cpm and dominance margin >= min_call_margin over the opposite marker set; otherwise ambiguous; metadata comparison uses explicit biological_sex_column tokens male/m, female/f only",
    "advisory limitations: tissue/cell-type composition, developmental stage, hormonal status, sex-chromosome aneuploidy/mosaicism, organism/assembly/exact gene-ID marker coverage; metadata never inferred from names",
    "opt-in sample-identity/duplicate-expression diagnostic on unordered sample pairs (self-pairs excluded); expected pairs = identical metadata profile or shared paired.subject_column; samples never removed/merged/relabeled",
    "pair flagged sample_high_similarity_pair when unexpected and Pearson r >= high_similarity_threshold; sample_duplicate_expression when r >= duplicate_threshold; expected high-similarity pairs reported as info",
    "advisory limitations: high similarity is not proof of swap/duplication (replicates/clonal/paired samples can correlate strongly); correlation uses selected top-variable genes; swaps between similar profiles may be undetectable"
  ),
  stringsAsFactors = FALSE
)

# ---- save TSV tables ---------------------------------------------------------
write_tsv(library_df, "library_sizes.tsv")
write_tsv(pca_var_df, "pca_variance.tsv")
write_tsv(pca_coords_df, "pca_coordinates.tsv")
write_tsv(mds_coords_df, "mds_coordinates.tsv")
write_tsv(cor_matrix_df, "sample_correlations.tsv")
write_tsv(cor_summary_df, "sample_correlation_summary.tsv")
write_tsv(sample_cluster_df, "sample_clustering.tsv")
write_tsv(metadata_gaps_df, "metadata_gaps.tsv")
write_tsv(sample_gaps_df, "sample_metadata_gaps.tsv")
write_tsv(pairing_summary_df, "pairing_summary.tsv")
write_tsv(pairing_groups_df, "pairing_groups.tsv")
write_tsv(paired_summary_df, "paired_design.tsv")
write_tsv(paired_subjects_df, "paired_subjects.tsv")
write_tsv(paired_confounding_df, "paired_confounding.tsv")
write_tsv(confounding_df, "confounding_associations.tsv")
write_tsv(design_df, "design_rank.tsv")
write_tsv(thresholds_df, "qc_thresholds.tsv")
if (isTRUE(qc$sex_check$enabled)) {
  write_tsv(sex_check_df, "sex_check.tsv")
}
if (isTRUE(qc$sample_identity$enabled)) {
  write_tsv(sample_identity_pairs_df, "sample_identity_pairs.tsv")
}

warnings_df <- if (length(warnings_list)) {
  do.call(rbind, warnings_list)
} else {
  empty_warnings_df()
}
write_tsv(warnings_df, "warning_summary.tsv")

# ---- self-contained HTML report ---------------------------------------------
html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "NA"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}
df_to_html <- function(df, max_rows = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return("<p class=\"empty\">No rows / not applicable.</p>")
  }
  if (!is.null(max_rows) && nrow(df) > max_rows) df <- df[seq_len(max_rows), , drop = FALSE]
  header <- paste0("<th>", html_escape(names(df)), "</th>", collapse = "")
  rows_html <- vapply(seq_len(nrow(df)), function(i) {
    cells <- vapply(df, function(col) {
      v <- col[i]
      if (is.numeric(v) && is.finite(v)) {
        format(v, digits = 5, trim = TRUE, scientific = FALSE)
      } else {
        html_escape(v)
      }
    }, character(1))
    paste0("<tr>", paste0("<td>", cells, "</td>", collapse = ""), "</tr>")
  }, character(1))
  sprintf("<div class=\"table-wrap\"><table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>",
          header, paste(rows_html, collapse = "\n"))
}
img_html <- function(name, caption) {
  p <- file.path(out_dir, "plots", name)
  if (!file.exists(p) || is.na(file.info(p)$size) || file.info(p)$size <= 0) return("")
  if (requireNamespace("base64enc", quietly = TRUE)) {
    b64 <- gsub("[\r\n]", "", base64enc::base64encode(p))
    src <- paste0("data:image/png;base64,", b64)
  } else {
    src <- file.path("plots", name)
  }
  sprintf("<figure><img src=\"%s\" alt=\"%s\" style=\"max-width:100%%;height:auto;\"><figcaption>%s</figcaption></figure>",
          src, html_escape(caption), html_escape(caption))
}

flagged_samples <- if (nrow(warnings_df)) {
  sort(unique(warnings_df$target[warnings_df$category == "sample" & nzchar(warnings_df$target)]))
} else {
  character()
}
n_warn <- as.integer(sum(warnings_df$severity == "warning"))
n_info <- as.integer(sum(warnings_df$severity == "info"))

report_lines <- c(
  "<!DOCTYPE html>",
  "<html lang=\"en\"><head><meta charset=\"utf-8\">",
  "<title>RTrans QC report</title>",
  "<style>",
  "body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:1.5rem auto;max-width:1400px;padding:0 1rem;color:#1b1b1b;line-height:1.45}",
  "h1{font-size:1.7rem}h2{font-size:1.3rem;margin-top:2rem;border-bottom:2px solid #e2e2e2;padding-bottom:.25rem}h3{font-size:1.05rem}",
  ".table-wrap{overflow-x:auto;max-width:100%;margin:.5rem 0 1rem 0}",
  "table{border-collapse:collapse;font-size:.82rem;width:100%}",
  "th,td{border:1px solid #d7d7d7;padding:.25rem .4rem;text-align:left;vertical-align:top}",
  "th{background:#f3f5f8;position:sticky;top:0}",
  "tr:nth-child(even) td{background:#fafbfc}",
  ".empty{color:#666;font-style:italic}.note{background:#fff8e1;border-left:4px solid #f0ad4e;padding:.6rem .8rem;margin:.8rem 0}",
  ".preserve{background:#e8f5e9;border-left:4px solid #2e7d32;padding:.6rem .8rem;margin:.8rem 0}",
  "figure{margin:1rem 0;padding:.5rem;border:1px solid #e2e2e2;border-radius:4px;background:#fff}",
  "figcaption{font-size:.82rem;color:#555;margin-top:.4rem}",
  "code{background:#f1f3f5;padding:.1rem .25rem;border-radius:3px;font-size:.85em}",
  "</style></head><body>",
  "<h1>RTrans experiment QC and model design diagnostics</h1>",
  sprintf("<p>Organism: <code>%s</code> (%s). Samples: <strong>%d</strong>. Genes: <strong>%d</strong>. Counts source: <code>%s</code>.</p>",
          html_escape(org$code), html_escape(org_name),
          n_samples, n_genes, html_escape(counts_source)),
  sprintf("<p>Counts cache: <code>%s</code> (mode <code>%s</code>, key <code>%s</code>%s).</p>",
          html_escape(if (is.null(counts_cache$status)) "unknown" else as_chr1(counts_cache$status)),
          html_escape(if (is.null(counts_cache$mode)) counts_cache_mode else as_chr1(counts_cache$mode)),
          html_escape(if (is.null(counts_cache$cache_key)) "" else as_chr1(counts_cache$cache_key)),
          if (!is.null(counts_cache$reason) && nzchar(as_chr1(counts_cache$reason)))
            paste0("; reason: ", html_escape(as_chr1(counts_cache$reason))) else ""),
  "<div class=\"preserve\"><strong>Preserve-samples policy:</strong> QC is advisory. All samples (including flagged outliers and samples with incomplete metadata) are preserved in every QC table and are not removed, imputed or relabeled.</div>",
  sprintf("<p>Unified flags: <strong>%d warning(s)</strong>, %d informational note(s). Flagged samples preserved for review: %s.</p>",
          n_warn, n_info,
          if (length(flagged_samples)) paste0("<code>", paste(html_escape(flagged_samples), collapse = "</code>, <code>"), "</code>") else "none"),
  "<h2>Unified warning summary</h2>",
  df_to_html(warnings_df),
  "<h2>QC rules and thresholds</h2>",
  df_to_html(thresholds_df),
  "<h2>Library sizes and detected genes</h2>",
  df_to_html(library_df),
  "<h2>PCA and MDS</h2>",
  sprintf("<p>PCA: <code>%s</code> (%s). MDS: <code>%s</code> (%s). Gene selection: top %d variable genes by variance of log2(CPM+1) (selected %d of %d variable genes out of %d total).</p>",
          html_escape(pca_status), html_escape(pca_note), html_escape(mds_status), html_escape(mds_note),
          as.integer(qc$max_genes), length(sel_genes), n_variable_genes, n_genes),
  img_html("pca.png", "PCA on top-variable log2(CPM+1) genes"),
  "<h3>PCA variance explained</h3>", df_to_html(pca_var_df),
  "<h3>PCA coordinates</h3>", df_to_html(pca_coords_df),
  img_html("mds.png", "Classical MDS (PCoA) on Euclidean distances"),
  "<h3>MDS coordinates</h3>", df_to_html(mds_coords_df),
  "<h2>Sample-sample correlations</h2>",
  "<p>Pearson correlation on log2(CPM+1) of selected top-variable genes. Undefined correlations (zero-variance profile) remain NA.</p>",
  img_html("sample_correlations.png", "Sample-sample Pearson correlation heatmap"),
  "<h3>Correlation summary</h3>", df_to_html(cor_summary_df),
  "<h3>Correlation matrix</h3>", df_to_html(cor_matrix_df, max_rows = 200L),
  "<h2>Sample clustering</h2>",
  sprintf("<p>Status: <code>%s</code>. %s</p>", html_escape(clustering_status), html_escape(clustering_note)),
  img_html("sample_clustering.png", "Sample hierarchical clustering dendrogram"),
  df_to_html(sample_cluster_df),
  "<h2>Metadata gaps</h2>",
  "<p>Missing values are reported as-is; no imputation and no sample removal are performed.</p>",
  "<h3>By metadata column</h3>", df_to_html(metadata_gaps_df),
  "<h3>By sample</h3>", df_to_html(sample_gaps_df),
  "<h2>Pairing and repeated metadata profiles</h2>",
  "<p>Pairing rule: a column is a pairing candidate when its name is ID-like (id/subject/patient/donor/individual/animal/mouse/plant/pair/block/replicate) or listed in <code>qc.pairing_columns</code>, and it has repeated non-missing values; groups of samples sharing an identical full metadata profile are also reported. This is diagnostic only: samples are not aggregated or removed.</p>",
  "<h3>Pairing summary</h3>", df_to_html(pairing_summary_df),
  "<h3>Pairing/repeated groups</h3>", df_to_html(pairing_groups_df),
  "<h2>Paired and repeated-measures design diagnostics</h2>",
  paste0("<p>Configured paired design: <code>", html_escape(paired_param_value),
         "</code>. Subject IDs are modelled as categorical fixed effects (e.g. <code>~ Subject + Condition</code>); ",
         "subject fixed-effect coefficients are blocking/nuisance terms and paired contrasts target within-subject ",
         "condition/time effects. Random/correlated blocking effects (e.g. limma duplicateCorrelation) are not ",
         "implemented. Diagnostics are advisory: missing pairs, duplicate subject x condition observations and ",
         "subject x condition/group confounding are flagged and samples are preserved (not imputed, aggregated or removed).</p>"),
  "<h3>Paired design summary</h3>", df_to_html(paired_summary_df),
  "<h3>Per-subject completeness</h3>", df_to_html(paired_subjects_df),
  "<h3>Subject x metadata confounding/nesting</h3>", df_to_html(paired_confounding_df),
  "<h2>Confounding between metadata variables</h2>",
  "<p>Associations: Spearman rank correlation for numeric-numeric, Cramer's V for categorical-categorical, correlation ratio eta^2 for mixed pairs. Strong association is flagged at the configured threshold; complete confounding is flagged at >= 0.999 or deterministic/nested level mapping.</p>",
  df_to_html(confounding_df),
  "<h2>Model design rank diagnostics</h2>",
  "<p>Design matrices are built from <code>config$models[]</code> (formula / coefficient / contrast / reference_levels) on complete predictor rows. Rank deficiency, aliasing, constant predictors and ambiguous/invalid effects are reported; model design is not modified automatically.</p>",
  df_to_html(design_df),
  "<h2>Sex-marker check (opt-in)</h2>",
  sprintf("<p>Status: <code>%s</code>. %s</p>",
          html_escape(sex_check_status), html_escape(sex_check_note)),
  sprintf("<p>Organism profile: <code>%s</code>; validated marker panel: %s. Biological sex metadata column: <code>%s</code>.</p>",
          html_escape(sex_check_profile_key),
          if (sex_check_profile_ok) "yes (status: validated)" else "no (not_applicable, no marker guessing)",
          if (nzchar(qc$sex_check$biological_sex_column)) html_escape(qc$sex_check$biological_sex_column) else "(not configured)"),
  paste0("<p><strong>Limitations:</strong> ", html_escape(paste(sex_check_limitations, collapse = " ")),
         " This diagnostic is advisory only: flagged samples are preserved and never removed or relabeled.</p>"),
  if (isTRUE(qc$sex_check$enabled)) df_to_html(sex_check_df) else "<p class=\"empty\">Sex-marker check is disabled by default (opt-in via <code>qc.sex_check.enabled: true</code>).</p>",
  "<h2>Sample identity / duplicate-expression diagnostics (opt-in)</h2>",
  sprintf("<p>Status: <code>%s</code>. %s</p>",
          html_escape(sample_identity_status), html_escape(sample_identity_reason)),
  sprintf("<p>Thresholds: high similarity Pearson r >= <code>%.4f</code>; duplicate expression r >= <code>%.4f</code>. Unordered pairs evaluated: %s; self-pairs excluded: %d.</p>",
          qc$sample_identity$high_similarity_threshold,
          qc$sample_identity$duplicate_threshold,
          if (is.na(sample_identity_summary$n_pairs_evaluated)) "NA" else as.character(sample_identity_summary$n_pairs_evaluated),
          as.integer(n_samples)),
  paste0("<p><strong>Limitations:</strong> ", html_escape(paste(sample_identity_limitations, collapse = " ")),
         " Samples are never removed, merged or relabeled.</p>"),
  if (isTRUE(qc$sample_identity$enabled)) df_to_html(sample_identity_pairs_df) else "<p class=\"empty\">Sample identity diagnostics are disabled by default (opt-in via <code>qc.sample_identity.enabled: true</code>).</p>",
  "<h2>Files</h2>",
  sprintf("<p>All tables are exported as TSV in <code>qc/</code>; the manifest lists every produced file and size. Plot generation: PCA=%s, MDS=%s, correlations=%s, clustering=%s.</p>",
          if (pca_plot_ok) "ok" else "omitted/failed", if (mds_plot_ok) "ok" else "omitted/failed",
          if (cor_plot_ok) "ok" else "omitted/failed", if (clustering_plot_ok) "ok" else "omitted/failed"),
  "</body></html>"
)
report_path <- out_file("qc_report.html")
report_text <- paste(report_lines, collapse = "\n")
if (exists("rtrans_redaction_html", mode = "function")) {
  report_text <- rtrans_redaction_html(redaction_ctx, report_text)
}
writeLines(report_text, report_path, useBytes = TRUE)
if (!file.exists(report_path) || file.info(report_path)$size <= 0) {
  stop("Failed to write QC report: ", report_path)
}

# ---- manifest ----------------------------------------------------------------
warnings_by_code <- if (nrow(warnings_df)) as.list(table(warnings_df$warning_code)) else list()
design_status <- if (nrow(design_df)) as.list(table(design_df$status)) else list()
paired_manifest_info <- if (isTRUE(paired_cfg$active)) {
  ps <- if (nrow(paired_diag$summary)) paired_diag$summary[1, , drop = FALSE] else NULL
  list(
    configured = TRUE,
    subject_column = paired_cfg$subject_column,
    condition_column = as.character(paired_diag$condition_column),
    condition_column_inferred = isTRUE(paired_condition_inferred),
    requested_design = paired_cfg$design,
    subject_effect = paired_cfg$subject_effect,
    supported_designs = list("paired", "repeated_measures"),
    subject_effect_supported = list("fixed"),
    status = if (!is.null(ps)) as.character(ps$status) else "not_assessed",
    observed_design = if (!is.null(ps)) as.character(ps$observed_design) else "",
    n_subjects = if (!is.null(ps)) as.integer(ps$n_subjects) else NA_integer_,
    n_conditions = if (!is.null(ps)) as.integer(ps$n_conditions) else NA_integer_,
    n_missing_subject_ids = if (!is.null(ps)) as.integer(ps$n_missing_subject_ids) else NA_integer_,
    n_missing_pair_cells = if (!is.null(ps)) as.integer(ps$n_missing_pair_cells) else NA_integer_,
    n_subjects_missing_pair = if (!is.null(ps)) as.integer(ps$n_subjects_missing_pair) else NA_integer_,
    n_duplicate_cells = if (!is.null(ps)) as.integer(ps$n_duplicate_cells) else NA_integer_,
    n_duplicate_samples = if (!is.null(ps)) as.integer(ps$n_duplicate_samples) else NA_integer_,
    complete_paired = if (!is.null(ps)) isTRUE(ps$complete_paired) else FALSE,
    balanced = if (!is.null(ps)) isTRUE(ps$balanced) else FALSE,
    repeated_measures = if (!is.null(ps)) isTRUE(ps$repeated_measures) else FALSE,
    complete_repeated_measures = if (!is.null(ps)) isTRUE(ps$complete_repeated_measures) else FALSE,
    subject_condition_confounded = if (!is.null(ps)) isTRUE(ps$subject_condition_confounded) else FALSE,
    subject_condition_confounding_status = if (!is.null(ps)) as.character(ps$subject_condition_confounding_status) else "",
    design_matches_requested = if (!is.null(ps)) isTRUE(ps$design_matches_requested) else TRUE,
    issues = if (!is.null(ps)) as.character(ps$issues) else "",
    notes = if (!is.null(ps)) as.character(ps$notes) else "",
    warning_codes = as.list(unique(vapply(paired_diag$warnings, function(w) as.character(w$code), character(1))))
  )
} else {
  list(configured = FALSE, status = "not_configured")
}
sex_check_warning_codes <- if (nrow(warnings_df)) {
  as.list(unique(warnings_df$warning_code[
    warnings_df$warning_code %in% c(
      "sex_mismatch", "sex_call_ambiguous", "sex_metadata_ambiguous",
      "sex_check_not_applicable", "sex_check_column_not_found"
    )
  ]))
} else {
  list()
}
identity_warning_codes <- if (nrow(warnings_df)) {
  as.list(unique(warnings_df$warning_code[
    warnings_df$warning_code %in% c(
      "sample_high_similarity_pair", "sample_high_similarity_expected_pair",
      "sample_duplicate_expression", "sample_identity_skipped"
    )
  ]))
} else {
  list()
}
sex_check_manifest <- list(
  enabled = isTRUE(qc$sex_check$enabled),
  configured = isTRUE(qc$sex_check$enabled),
  status = sex_check_status,
  reason = sex_check_reason,
  organism = org$code,
  organism_profile = sex_check_profile_key,
  marker_profile_status = as_chr1(sex_check_profile_markers$status),
  marker_profile_source = as_chr1(sex_check_profile_markers$source),
  marker_profile_note = as_chr1(sex_check_profile_markers$note),
  x_markers_declared = as.list(sex_x_declared),
  y_markers_declared = as.list(sex_y_declared),
  x_markers_found = as.list(sex_x_found),
  y_markers_found = as.list(sex_y_found),
  biological_sex_column = qc$sex_check$biological_sex_column,
  biological_sex_column_found = isTRUE(sex_col_found),
  min_marker_log2_cpm = qc$sex_check$min_marker_log2_cpm,
  min_call_margin = qc$sex_check$min_call_margin,
  n_samples = as.integer(n_samples),
  n_marker_male = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$marker_call == "male") else 0L),
  n_marker_female = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$marker_call == "female") else 0L),
  n_marker_ambiguous = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$marker_call == "ambiguous") else 0L),
  n_marker_not_evaluable = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$marker_call == "not_evaluable") else 0L),
  n_concordant = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$comparison_status == "concordant", na.rm = TRUE) else 0L),
  n_mismatched = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$comparison_status == "mismatched", na.rm = TRUE) else 0L),
  n_metadata_unavailable = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$comparison_status == "metadata_unavailable", na.rm = TRUE) else 0L),
  n_metadata_ambiguous = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$comparison_status == "metadata_ambiguous", na.rm = TRUE) else 0L),
  n_metadata_not_configured = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$comparison_status == "metadata_not_configured", na.rm = TRUE) else 0L),
  n_call_ambiguous = as.integer(if (nrow(sex_check_df)) sum(sex_check_df$comparison_status == "call_ambiguous", na.rm = TRUE) else 0L),
  warning_codes = sex_check_warning_codes,
  limitations = as.list(sex_check_limitations)
)
sample_identity_manifest <- list(
  enabled = isTRUE(qc$sample_identity$enabled),
  configured = isTRUE(qc$sample_identity$enabled),
  status = sample_identity_status,
  reason = sample_identity_reason,
  high_similarity_threshold = qc$sample_identity$high_similarity_threshold,
  duplicate_threshold = qc$sample_identity$duplicate_threshold,
  n_samples = as.integer(n_samples),
  n_pairs_total = as.integer(if (n_samples >= 2L) n_samples * (n_samples - 1L) / 2L else 0L),
  n_self_pairs_excluded = as.integer(n_samples),
  n_pairs_evaluated = as.integer(sample_identity_summary$n_pairs_evaluated),
  n_pairs_high_similarity = as.integer(sample_identity_summary$n_pairs_high_similarity),
  n_pairs_unexpected_high_similarity = as.integer(sample_identity_summary$n_pairs_unexpected_high_similarity),
  n_pairs_expected_high_similarity = as.integer(sample_identity_summary$n_pairs_expected_high_similarity),
  n_pairs_duplicate_expression = as.integer(sample_identity_summary$n_pairs_duplicate_expression),
  gene_basis = sprintf("Pearson correlation on log2(CPM+1) of %d selected top-variable genes", length(sel_genes)),
  warning_codes = identity_warning_codes,
  limitations = as.list(sample_identity_limitations)
)
thresholds_list <- list(
  max_genes = qc$max_genes,
  low_library_factor = qc$low_library_factor,
  high_library_factor = qc$high_library_factor,
  low_detected_factor = qc$low_detected_factor,
  correlation_threshold = qc$correlation_threshold,
  clustering_correlation_threshold = qc$clustering_correlation_threshold,
  confounding_threshold = qc$confounding_threshold,
  outlier_z = qc$outlier_z,
  min_samples = qc$min_samples,
  pairing_columns = as.list(qc$pairing_columns),
  paired_fixed_effect_warn_subjects = PAIRED_FIXED_EFFECT_WARN_SUBJECTS,
  paired_fixed_effect_warn_columns = PAIRED_FIXED_EFFECT_WARN_COLUMNS,
  sex_check = list(
    enabled = isTRUE(qc$sex_check$enabled),
    status = sex_check_status,
    biological_sex_column = qc$sex_check$biological_sex_column,
    min_marker_log2_cpm = qc$sex_check$min_marker_log2_cpm,
    min_call_margin = qc$sex_check$min_call_margin,
    limitations = as.list(sex_check_limitations)
  ),
  sample_identity = list(
    enabled = isTRUE(qc$sample_identity$enabled),
    status = sample_identity_status,
    high_similarity_threshold = qc$sample_identity$high_similarity_threshold,
    duplicate_threshold = qc$sample_identity$duplicate_threshold,
    limitations = as.list(sample_identity_limitations)
  )
)
write_manifest(
  file.path(out_dir, "qc.manifest.json"),
  step = "qc",
  files = as.list(produced),
  extra = list(
    organism = org$code,
    organism_name = org_name,
    species = species,
    input_mode = input_mode_meta,
    feature_label = if (is.list(input_mode_meta) &&
                        identical(as.character(input_mode_meta$mode)[1], "mirna")) "gene -> miRNA" else "gene",
    samples_source = samples_file,
    counts_source = counts_source,
    merge_separator = merge_sep,
    fractional_policy = fractional_policy,
    counts_validation = counts_validation,
    counts_cache = counts_cache,
    n_samples_total = as.integer(n_samples),
    n_samples_preserved = as.integer(n_samples),
    samples_preserved = TRUE,
    removal_policy = "none; all samples, including flagged samples and incomplete metadata, are preserved for review",
    samples_flagged = as.list(flagged_samples),
    n_samples_flagged = as.integer(length(flagged_samples)),
    n_genes = as.integer(n_genes),
    n_variable_genes = as.integer(n_variable_genes),
    n_genes_selected = as.integer(length(sel_genes)),
    pca_status = pca_status,
    pca_note = pca_note,
    mds_status = mds_status,
    mds_note = mds_note,
    correlation_status = cor_status,
    clustering_status = clustering_status,
    clustering_note = clustering_note,
    design_models = as.integer(length(models)),
    design_status = design_status,
    paired = paired_manifest_info,
    sex_check = sex_check_manifest,
    sample_identity = sample_identity_manifest,
    warning_count = as.integer(nrow(warnings_df)),
    warnings_by_code = warnings_by_code,
    thresholds = thresholds_list,
    redaction = rtrans_redaction_metadata(redaction_ctx),
    created_files = as.list(produced)
  )
)
stage_tx_commit(tx)
}, error = function(e) {
  stage_tx_abort(tx)
  stop(e)
})
log_msg("qc", sprintf("Done: %d files in %s (%d warning(s), %d informational note(s); %d sample(s) preserved)",
                       length(produced), final_out_dir, n_warn, n_info, n_samples))
