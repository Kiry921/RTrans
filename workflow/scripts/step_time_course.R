#!/usr/bin/env Rscript
# Rule: time_course -- explicit longitudinal / time-course analysis (issue #23).
#
# Usage:
#   Rscript workflow/scripts/step_time_course.R --root <root> \
#       [--results-dir results] [--out-dir results/time_course] \
#       [--samples config/samples.tsv] [--config config/config.yaml] \
#       [--counts-dir counts_data] [--counts-suffix .txt] \
#       [--counts-table <table.tsv|null>] [--merge-separator ,] \
#       [--fractional-policy reject] [--time-course-b64 <base64 json>]
#
# Requires an explicit `time_course:` configuration block (time_column,
# time_unit).  Time values are finite numbers; units are never converted
# implicitly; optional timepoint_order must be strictly increasing.  Repeated
# observations coordinate with paired.subject_column (issue #22) using fixed
# subject effects only.  Records with missing/invalid/conflicting metadata are
# excluded explicitly in time_course_issues.tsv; sparse/missing timepoints are
# flagged explicitly without imputation.
#
# Outputs (results/time_course/):
#   time_course_issues.tsv, time_course_timepoints.tsv, time_course_design.tsv,
#   time_course_genes.tsv, time_course_trajectories.tsv,
#   time_course_sensitivity.tsv, time_course_methods.tsv,
#   time_course_trajectories.html, time_course.html,
#   time_course.manifest.json.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "time_course.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the time_course step")
}

# ---- configuration ----------------------------------------------------------
resolve_config_path <- function() {
  config_path <- args[["config"]]
  if (is.null(config_path) || !nzchar(as.character(config_path)[1])) {
    return(file.path(root, "config", "config.yaml"))
  }
  config_path <- as.character(config_path)[1]
  if (!grepl("^(/|[A-Za-z]:)", config_path)) config_path <- file.path(root, config_path)
  config_path
}
config_path <- resolve_config_path()

time_course_raw <- NULL
paired_raw <- NULL
b64_arg <- args[["time-course-b64"]]
if (!is.null(b64_arg) && nzchar(as.character(b64_arg)[1]) &&
    !(toupper(as.character(b64_arg)[1]) %in% c("NULL", "NA", "NONE"))) {
  decoded <- decode_json_b64(b64_arg)
  if (is.null(decoded)) {
    stop("--time-course-b64 could not be decoded (base64/jsonlite required)")
  }
  if (is.list(decoded) && "time_course" %in% names(decoded)) {
    time_course_raw <- decoded$time_course
    paired_raw <- decoded$paired
  } else {
    time_course_raw <- decoded
  }
} else {
  cfg_yaml <- if (file.exists(config_path)) tryCatch(yaml::read_yaml(config_path), error = function(e) NULL) else NULL
  if (is.null(cfg_yaml) || is.null(cfg_yaml$time_course)) {
    stop("`time_course:` configuration block is required for the time_course step")
  }
  time_course_raw <- cfg_yaml$time_course
  paired_raw <- cfg_yaml$paired
}
cfg <- tc_merge_config(time_course_raw, paired_raw)

# ---- paths and optional config fallbacks -----------------------------------
cfg_yaml <- if (file.exists(config_path)) {
  tryCatch(yaml::read_yaml(config_path), error = function(e) list())
} else list()
if (!is.list(cfg_yaml)) cfg_yaml <- list()

arg_or_cfg <- function(name, cfg_value) {
  v <- args[[name]]
  if (is.null(v) || !length(v) || !nzchar(as.character(v)[1])) return(cfg_value)
  as.character(v)[1]
}

results_dir <- as.character(arg_or_cfg(
  "results-dir",
  if (!is.null(cfg_yaml$results_dir)) as.character(cfg_yaml$results_dir)[1] else "results"
))[1]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)

out_dir_arg <- args[["out-dir"]]
out_dir <- if (!is.null(out_dir_arg) && nzchar(as.character(out_dir_arg)[1])) {
  p <- as.character(out_dir_arg)[1]
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  norm_path(p)
} else {
  file.path(results_abs, "time_course")
}

samples_arg <- args[["samples"]]
samples_rel <- if (!is.null(samples_arg) && nzchar(as.character(samples_arg)[1])) {
  as.character(samples_arg)[1]
} else if (!is.null(cfg_yaml$samples)) {
  as.character(cfg_yaml$samples)[1]
} else {
  "config/samples.tsv"
}
samples_path <- if (grepl("^(/|[A-Za-z]:)", samples_rel)) samples_rel else file.path(root, samples_rel)
if (!file.exists(samples_path)) stop("samples file not found: ", samples_path)

counts_cfg <- if (is.list(cfg_yaml$counts)) cfg_yaml$counts else list()
counts_dir <- as.character(arg_or_cfg("counts-dir", if (!is.null(counts_cfg$dir)) counts_cfg$dir else "counts_data"))[1]
counts_suffix <- as.character(arg_or_cfg("counts-suffix", if (!is.null(counts_cfg$suffix)) counts_cfg$suffix else ".txt"))[1]
counts_table_default <- "null"
if (!is.null(counts_cfg$table)) {
  ct <- counts_cfg$table
  if (length(ct) && !is.na(ct[[1]]) && nzchar(as.character(ct[[1]]))) {
    counts_table_default <- as.character(ct[[1]])
  }
}
counts_table <- as.character(arg_or_cfg("counts-table", counts_table_default))[1]
merge_sep_default <- if ("merge_samples_separator" %in% names(cfg_yaml)) {
  if (is.null(cfg_yaml$merge_samples_separator)) "none" else as.character(cfg_yaml$merge_samples_separator)[1]
} else ","
merge_sep_default <- merge_sep_default[1]
merge_sep <- as.character(arg_or_cfg("merge-separator", merge_sep_default))[1]
fractional_policy <- as.character(arg_or_cfg(
  "fractional-policy",
  if (!is.null(counts_cfg$fractional_policy)) as.character(counts_cfg$fractional_policy)[1] else "reject"
))[1]

# ---- read samples and validate metadata ------------------------------------
samples <- tryCatch(
  utils::read.delim(samples_path, sep = "\t", header = TRUE, quote = "",
                    comment.char = "", colClasses = "character",
                    check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = character(0), fileEncoding = "UTF-8"),
  error = function(e) stop("cannot read samples table ", samples_path, ": ", conditionMessage(e))
)
if (ncol(samples) >= 1L) {
  colnames(samples)[1] <- sub("^\ufeff", "", colnames(samples)[1])
}
rec <- tc_validate_records(samples, cfg)
records <- rec$records
issues <- rec$issues

clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

add_issue <- function(row, sample, subject, timepoint, group, field, code, detail) {
  issues <<- rbind(issues, tc_make_issue(
    "record", row, sample, subject, timepoint, group, field, code, "error", detail
  ))
}

exclude_record <- function(sample, code, field, detail) {
  for (k in seq_along(records)) {
    r <- records[[k]]
    if (identical(as.character(r$sample), as.character(sample)) && isTRUE(r$included_base)) {
      add_issue(r$row, r$sample, r$subject, r$timepoint, r$group, field, code, detail)
      r$included_base <- FALSE
      r$included_model <- FALSE
      r$exclusion_codes <- unique(c(r$exclusion_codes, code))
      records[[k]] <- r
    }
  }
  records <<- records
}

write_validation_tables <- function(meta) {
  tc_write_tsv(meta$issues, file.path(out_dir, "time_course_issues.tsv"))
  tc_write_tsv(meta$timepoints, file.path(out_dir, "time_course_timepoints.tsv"))
}

# ---- counts availability pre-check (explicit exclusions, never imputed) -----
base_records <- if (length(records)) Filter(function(r) isTRUE(r$included_base), records) else list()
counts_table_is_null <- is.na(counts_table) || !nzchar(counts_table) ||
  tolower(counts_table) %in% c("null", "none", "na")

if (counts_table_is_null) {
  counts_abs <- resolve_counts_path(root, counts_dir)
  norm_sep <- normalize_merge_separator(merge_sep, default = ",")
  for (r in base_records) {
    src <- tryCatch(
      resolve_per_sample_sources(counts_abs, r$sample, counts_suffix, merge_sep = norm_sep),
      error = function(e) NULL
    )
    ok <- !is.null(src) && length(src) == 1L &&
      all(vapply(src[[1]]$files, function(f) file.exists(f), logical(1)))
    if (!ok) {
      detail <- if (!is.null(src) && length(src)) {
        sprintf("count file(s) not found for sample '%s': %s",
                r$sample, paste(src[[1]]$files, collapse = ", "))
      } else {
        sprintf("cannot resolve count source for sample '%s'", r$sample)
      }
      exclude_record(r$sample, "missing_counts", "counts", detail)
    }
  }
} else {
  table_path <- resolve_counts_path(root, counts_table)
  if (!file.exists(table_path)) {
    stop("counts table not found: ", table_path)
  }
  header_line <- readLines(table_path, n = 1L, warn = FALSE)
  tab_cols <- gsub('^"|"$', "", strsplit(header_line, "\t", fixed = TRUE)[[1]])
  sample_cols <- if (length(tab_cols) >= 2L) tab_cols[-1] else character()
  for (r in base_records) {
    if (!(r$sample %in% sample_cols)) {
      exclude_record(r$sample, "missing_counts", "counts",
                     sprintf("sample '%s' not found in counts table %s", r$sample, counts_table))
    }
  }
}

base_records <- if (length(records)) Filter(function(r) isTRUE(r$included_base), records) else list()
samples_keep <- vapply(base_records, function(r) as.character(r$sample), character(1))
if (!length(samples_keep)) {
  meta <- tc_summarize_schedule(records, issues, cfg)
  write_validation_tables(meta)
  stop("time_course analysis has no samples with valid metadata and available counts; ",
       "see time_course_issues.tsv")
}

counts <- tryCatch(
  read_counts_validated(
    samples_keep = samples_keep, root = root, counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (counts_table_is_null) NULL else counts_table,
    merge_sep = merge_sep, fractional_policy = fractional_policy,
    context = "time_course"
  ),
  error = function(e) stop("validated counts read failed for time_course: ", conditionMessage(e))
)
counts_validation <- attr(counts, "counts_validation")
lib_sizes <- colSums(counts)
zero_lib <- names(lib_sizes)[!is.finite(lib_sizes) | lib_sizes <= 0]
for (s in zero_lib) {
  exclude_record(s, "zero_library_size", "counts",
                 sprintf("library size <= 0 for sample '%s' (cannot compute CPM)", s))
}
if (length(zero_lib)) {
  keep_cols <- setdiff(colnames(counts), zero_lib)
  counts <- counts[, keep_cols, drop = FALSE]
}
if (!ncol(counts)) {
  meta <- tc_summarize_schedule(records, issues, cfg)
  write_validation_tables(meta)
  stop("time_course analysis has no samples with positive library size after validation; see time_course_issues.tsv")
}
lib_sizes <- colSums(counts)
if (any(!is.finite(lib_sizes)) || any(lib_sizes <= 0)) {
  stop("invalid library sizes after validation (non-finite or <= 0)")
}
expr_mat <- log2(sweep(counts, 2, lib_sizes, "/") * 1e6 + 1)
storage.mode(expr_mat) <- "double"
if (any(!is.finite(expr_mat))) {
  stop("non-finite log2(CPM+1) expression values computed from validated counts")
}

# finalize metadata/schedule diagnostics on records that survived counts checks
meta <- tc_summarize_schedule(records, issues, cfg)
records <- meta$records
issues <- meta$issues
timepoints_df <- meta$timepoints
summary <- meta$summary
write_validation_tables(meta)

if (summary$n_model_valid < cfg$min_samples) {
  stop(sprintf("time_course analysis has too few valid samples after validation: %d < min_samples=%d (see time_course_issues.tsv)",
               summary$n_model_valid, cfg$min_samples))
}
if (summary$n_model_timepoints < cfg$min_timepoints) {
  stop(sprintf("time_course analysis has too few valid timepoints after validation: %d < min_timepoints=%d (observed: %s; see time_course_issues.tsv)",
               summary$n_model_timepoints, cfg$min_timepoints,
               paste(vapply(summary$model_timepoints, tc_format_number, character(1)), collapse = ", ")))
}
if (cfg$trend_model == "spline" && summary$n_model_timepoints <= cfg$spline_df) {
  stop(sprintf("time_course trend_model=spline requires > spline_df=%d distinct valid timepoints; got %d",
               cfg$spline_df, summary$n_model_timepoints))
}

# align final base records to expression columns
base_records <- Filter(function(r) isTRUE(r$included_base), records)
base_samples <- vapply(base_records, function(r) as.character(r$sample), character(1))
base_order <- match(colnames(expr_mat), base_samples)
if (anyNA(base_order)) {
  stop("internal alignment error between validated samples and expression columns")
}
base_records <- base_records[base_order]

# ---- trajectories (descriptive, with uncertainty and sparse/missing flags) --
trajectories <- tryCatch(
  tc_build_trajectories(expr_mat, base_records, cfg),
  error = function(e) stop("time_course trajectory computation failed: ", conditionMessage(e))
)

# ---- gene-level hypothesis models ------------------------------------------
model_records <- Filter(function(r) isTRUE(r$included_model), records)
model_samples <- vapply(model_records, function(r) as.character(r$sample), character(1))
model_idx <- match(model_samples, colnames(expr_mat))
if (anyNA(model_idx)) {
  stop("internal alignment error between model-valid samples and expression columns")
}
expr_model <- expr_mat[, model_idx, drop = FALSE]
fit <- tryCatch(
  tc_fit_gene_models(expr_model, model_records, cfg),
  error = function(e) stop("time_course gene models failed: ", conditionMessage(e))
)
genes_df <- fit$table
design_df <- fit$design
hyp_summary <- tc_hypothesis_summary(design_df, genes_df, cfg)
methods_df <- tc_methods_table(cfg, summary, design_df)
sensitivity_df <- tc_sensitivity_diagnostics(
  summary, design_df, genes_df, cfg, timepoints_df, trajectories
)
n_sensitivity_warnings <- sum(sensitivity_df$severity == "warning")

# ---- warnings / manifest metadata ------------------------------------------
warn_list <- list()
add_warn <- function(code, severity, message) {
  warn_list[[length(warn_list) + 1L]] <<- list(
    code = code, severity = severity, message = message
  )
}
if (length(summary$issues_by_code)) {
  for (nm in sort(names(summary$issues_by_code))) {
    add_warn(
      paste0("time_course_", nm), "warning",
      sprintf("time_course metadata/schedule issue '%s' affects %d item(s); see time_course_issues.tsv",
              nm, summary$issues_by_code[[nm]])
    )
  }
}
for (hyp in names(hyp_summary)) {
  st <- hyp_summary[[hyp]]$status
  if (!(st %in% c("ok", "not_applicable", "not_requested", "not_configured"))) {
    add_warn(
      paste0("time_course_hypothesis_", hyp), "warning",
      sprintf("hypothesis %s status: %s; see time_course_design.tsv/time_course_genes.tsv", hyp, st)
    )
  }
}
n_tested_genes <- sum(genes_df$status == "ok")
if (n_tested_genes == 0L) {
  add_warn(
    "time_course_no_tested_genes", "warning",
    "time_course tested zero gene-contrast rows (all genes/designs skipped or not estimable); see time_course_genes.tsv"
  )
}
if (n_sensitivity_warnings > 0L) {
  for (i in which(sensitivity_df$severity == "warning")) {
    add_warn(
      paste0("time_course_sensitivity_", sensitivity_df$code[[i]]), "warning",
      sprintf("time_course sensitivity diagnostic '%s': %s",
              sensitivity_df$code[[i]], sensitivity_df$detail[[i]])
    )
  }
}
analysis_status <- if (length(warn_list)) "ok_with_warnings" else "ok"

# ---- write outputs ----------------------------------------------------------
written <- character()
write_out <- function(df, rel) {
  tc_write_tsv(df, file.path(out_dir, rel))
  written <<- unique(c(written, rel))
}
write_out(issues, "time_course_issues.tsv")
write_out(timepoints_df, "time_course_timepoints.tsv")
write_out(design_df, "time_course_design.tsv")
write_out(genes_df, "time_course_genes.tsv")
write_out(trajectories, "time_course_trajectories.tsv")
write_out(sensitivity_df, "time_course_sensitivity.tsv")
write_out(methods_df, "time_course_methods.tsv")

html_files_preview <- c(
  written, "time_course_trajectories.html", "time_course.html"
)
html <- tc_render_html(
  cfg, summary, timepoints_df, design_df, genes_df, trajectories, issues,
  methods_df, html_files_preview, analysis_status, sensitivity_df
)
if (exists("rtrans_redaction_html", mode = "function")) {
  html <- rtrans_redaction_html(redaction_ctx, html)
}
writeLines(html, file.path(out_dir, "time_course_trajectories.html"), useBytes = TRUE)
writeLines(html, file.path(out_dir, "time_course.html"), useBytes = TRUE)
written <- unique(c(written, "time_course_trajectories.html", "time_course.html"))

manifest_extra <- list(
  status = analysis_status,
  config = cfg,
  thresholds = list(
    padj_threshold = cfg$padj_threshold, lfc_threshold = cfg$lfc_threshold,
    ci_level = cfg$ci_level, padj_method = cfg$padj_method,
    padj_scope = cfg$padj_scope,
    min_samples = cfg$min_samples,
    min_samples_per_timepoint = cfg$min_samples_per_timepoint,
    min_replicates = cfg$min_replicates,
    min_timepoints = cfg$min_timepoints,
    top_genes = cfg$top_genes
  ),
  multiplicity = list(
    method = cfg$padj_method, scope = cfg$padj_scope,
    threshold = cfg$padj_threshold, lfc_threshold = cfg$lfc_threshold
  ),
  sensitivity = list(
    file = "time_course_sensitivity.tsv",
    n_diagnostics = nrow(sensitivity_df),
    n_warnings = as.integer(n_sensitivity_warnings),
    inferential_support = if (n_sensitivity_warnings > 0L) "exploratory_only" else "standard_caution",
    diagnostics = lapply(seq_len(nrow(sensitivity_df)), function(i) {
      as.list(sensitivity_df[i, , drop = FALSE])
    })
  ),
  expression_scale = TC_EXPRESSION_SCALE,
  time_unit = cfg$time_unit,
  time_column = cfg$time_column,
  trend_model = cfg$trend_model,
  hypotheses = as.list(cfg$hypotheses),
  subject_column = cfg$subject_column,
  subject_column_source = cfg$subject_column_source,
  paired_subject_column = cfg$paired_subject_column,
  group_column = cfg$group_column,
  metadata_summary = summary,
  hypothesis_summary = hyp_summary,
  issues = as.list(summary$issues_by_code),
  warnings = warn_list,
  warning_count = length(warn_list),
  counts_validation = counts_validation,
  methods_file = "time_course_methods.tsv",
  design_file = "time_course_design.tsv",
  sensitivity_file = "time_course_sensitivity.tsv",
  redaction = rtrans_redaction_metadata(redaction_ctx),
  provenance = list(
    samples = basename(samples_path),
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (counts_table_is_null) NULL else counts_table,
    gene_identifier_source = "validated raw counts table gene_id column (same identifiers as count_io.R/modern_de)",
    counts_validation = counts_validation,
    record_inclusion = "complete-case for each model; record errors excluded in time_course_issues.tsv"
  )
)
manifest_path <- file.path(out_dir, "time_course.manifest.json")
write_manifest(manifest_path, step = "time_course", model = NULL,
               files = written, extra = manifest_extra)

log_msg("time_course", sprintf(
  "Done: %d/%d model-valid samples (base=%d), %d timepoints observed/%d ordered, %d issues (%d errors, %d warnings), %d gene rows tested, %d significant (BH FDR %s <= %s), sensitivity warnings=%d; time_unit=%s; trend=%s; out=%s",
  summary$n_model_valid, summary$n_rows, summary$n_base_valid,
  summary$n_observed_timepoints, summary$n_ordered_timepoints,
  summary$n_issues, summary$n_error_issues, summary$n_warning_issues,
  n_tested_genes, sum(genes_df$significant %in% TRUE),
  cfg$padj_scope, format(cfg$padj_threshold),
  as.integer(n_sensitivity_warnings), cfg$time_unit, cfg$trend_model, out_dir
))
log_msg("time_course", sprintf("Manifest: %s | HTML: %s",
                               manifest_path,
                               file.path(out_dir, "time_course_trajectories.html")))
