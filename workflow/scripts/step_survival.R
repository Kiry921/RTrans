#!/usr/bin/env Rscript
# Rule: survival -- explicit time-to-event analysis (issue #24).
#
# Usage:
#   Rscript workflow/scripts/step_survival.R --root <root> \
#       [--results-dir results] [--out-dir results/survival] \
#       [--samples config/samples.tsv] [--config config/config.yaml] \
#       [--counts-dir counts_data] [--counts-suffix .txt] \
#       [--counts-table <table.tsv|null>] [--merge-separator ,] \
#       [--fractional-policy reject] [--survival-b64 <base64 json>]
#
# Requires an explicit `survival:` configuration block (time_column,
# time_unit, event_column, event_codes, censor_codes).  Event status is never
# inferred from follow-up duration or column names; records with missing,
# invalid or conflicting metadata are excluded explicitly in
# survival_issues.tsv and never imputed.
#
# Outputs (results/survival/):
#   survival_samples.tsv, survival_issues.tsv, survival_methods.tsv,
#   survival_covariates.tsv, survival_gene_associations.tsv,
#   survival_top_genes.tsv, survival_ph_diagnostics.tsv,
#   survival_group_summary.tsv, survival_group_tests.tsv, survival.html,
#   survival.manifest.json.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "survival.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

if (!requireNamespace("survival", quietly = TRUE)) {
  stop("R package 'survival' is required for the survival step (issue #24)")
}
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the survival step")
}

# ---- configuration ----------------------------------------------------------
if (!is.null(args[["survival-b64"]]) && nzchar(as.character(args[["survival-b64"]])[1]) &&
    !(toupper(as.character(args[["survival-b64"]])[1]) %in% c("NULL", "NA", "NONE"))) {
  survival_raw <- decode_json_b64(args[["survival-b64"]])
  if (is.null(survival_raw)) {
    stop("--survival-b64 could not be decoded (base64/jsonlite required)")
  }
} else {
  config_path <- args[["config"]]
  if (is.null(config_path) || !nzchar(as.character(config_path)[1])) {
    config_path <- file.path(root, "config", "config.yaml")
  } else {
    config_path <- as.character(config_path)[1]
    if (!grepl("^(/|[A-Za-z]:)", config_path)) config_path <- file.path(root, config_path)
  }
  if (!file.exists(config_path)) stop("survival configuration not found: no --survival-b64 and ", config_path, " missing")
  cfg_yaml <- tryCatch(yaml::read_yaml(config_path), error = function(e) NULL)
  if (is.null(cfg_yaml) || is.null(cfg_yaml$survival)) {
    stop("`survival:` configuration block is required for the survival step")
  }
  survival_raw <- cfg_yaml$survival
}
cfg <- sv_merge_config(survival_raw)

# ---- paths and optional config fallbacks -----------------------------------
config_path <- args[["config"]]
if (is.null(config_path) || !nzchar(as.character(config_path)[1])) {
  config_path <- file.path(root, "config", "config.yaml")
} else {
  config_path <- as.character(config_path)[1]
  if (!grepl("^(/|[A-Za-z]:)", config_path)) config_path <- file.path(root, config_path)
}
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
  file.path(results_abs, "survival")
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
meta <- sv_validate_metadata(samples, cfg)
records <- meta$records
issues <- meta$issues

clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

add_issue <- function(row, sample, subject, field, code, detail) {
  issues <<- rbind(issues, data.frame(
    row = as.integer(row), sample = as.character(sample),
    subject = as.character(subject), field = as.character(field),
    code = as.character(code), severity = "error",
    detail = as.character(detail), stringsAsFactors = FALSE
  ))
}

exclude_gene <- function(sample, code, field, detail) {
  for (k in seq_along(records)) {
    r <- records[[k]]
    if (identical(as.character(r$sample), as.character(sample)) && isTRUE(r$included_gene)) {
      add_issue(r$row, r$sample, r$subject, field, code, detail)
      r$included_gene <- FALSE
      r$exclusion_codes <- unique(c(r$exclusion_codes, code))
      tmp_records <- records
      tmp_records[[k]] <- r
      records <<- tmp_records
    }
  }
}

write_validation_tables <- function() {
  sv_write_tsv(issues, file.path(out_dir, "survival_issues.tsv"))
  sv_write_tsv(sv_samples_table(records, issues), file.path(out_dir, "survival_samples.tsv"))
}

# ---- counts availability pre-check (explicit exclusions, never imputed) -----
gene_recs <- Filter(function(r) isTRUE(r$included_gene), records)
counts_table_is_null <- is.na(counts_table) || !nzchar(counts_table) ||
  tolower(counts_table) %in% c("null", "none", "na")

if (counts_table_is_null) {
  counts_abs <- resolve_counts_path(root, counts_dir)
  norm_sep <- normalize_merge_separator(merge_sep, default = ",")
  for (r in gene_recs) {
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
      exclude_gene(r$sample, "missing_counts", "counts", detail)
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
  for (r in gene_recs) {
    if (!(r$sample %in% sample_cols)) {
      exclude_gene(r$sample, "missing_counts", "counts",
                   sprintf("sample '%s' not found in counts table %s", r$sample, counts_table))
    }
  }
}

gene_recs <- Filter(function(r) isTRUE(r$included_gene), records)
samples_keep <- vapply(gene_recs, function(r) as.character(r$sample), character(1))
if (!length(samples_keep)) {
  write_validation_tables()
  stop("survival analysis has no samples with valid metadata and available counts; ",
       "see survival_issues.tsv (events are never inferred from follow-up duration)")
}

counts <- tryCatch(
  read_counts_validated(
    samples_keep = samples_keep, root = root, counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (counts_table_is_null) NULL else counts_table,
    merge_sep = merge_sep, fractional_policy = fractional_policy,
    context = "survival"
  ),
  error = function(e) stop("validated counts read failed for survival: ", conditionMessage(e))
)
counts_validation <- attr(counts, "counts_validation")
lib_sizes <- colSums(counts)
zero_lib <- names(lib_sizes)[!is.finite(lib_sizes) | lib_sizes <= 0]
for (s in zero_lib) {
  exclude_gene(s, "zero_library_size", "counts",
               sprintf("library size <= 0 for sample '%s' (cannot compute CPM)", s))
}
if (length(zero_lib)) {
  keep_cols <- setdiff(colnames(counts), zero_lib)
  counts <- counts[, keep_cols, drop = FALSE]
  samples_keep <- colnames(counts)
}
if (!ncol(counts)) {
  write_validation_tables()
  stop("survival analysis has no samples with positive library size after validation; see survival_issues.tsv")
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

# align final gene records to expression column order
gene_recs <- Filter(function(r) isTRUE(r$included_gene), records)
rec_order <- match(samples_keep, vapply(gene_recs, function(r) as.character(r$sample), character(1)))
recs_final <- gene_recs[rec_order]
if (anyNA(rec_order) || length(recs_final) != ncol(expr_mat)) {
  stop("internal alignment error between validated samples and expression columns")
}
time <- vapply(recs_final, function(r) as.numeric(r$time_used), numeric(1))
status <- vapply(recs_final, function(r) as.integer(r$status), integer(1))
if (length(time) < cfg$min_samples) {
  write_validation_tables()
  stop(sprintf("survival analysis has too few valid samples after validation: %d < min_samples=%d",
               length(time), cfg$min_samples))
}
if (sum(status == 1L) < cfg$min_events) {
  write_validation_tables()
  stop(sprintf("survival analysis has too few events after validation: %d < min_events=%d (events come only from explicit event_codes)",
               sum(status == 1L), cfg$min_events))
}

# ---- covariate encoding and models -----------------------------------------
cov_list <- tryCatch(sv_build_covariates(recs_final, cfg),
                     error = function(e) stop("survival covariate encoding failed: ", conditionMessage(e)))
assoc <- tryCatch(sv_fit_gene_associations(expr_mat, time, status, cov_list, cfg),
                  error = function(e) stop("survival Cox gene models failed: ", conditionMessage(e)))
top <- sv_top_genes_table(assoc, cfg)
top_genes <- if (nrow(top)) as.character(top$gene_id) else character()
ph <- tryCatch(sv_ph_diagnostics(expr_mat, time, status, cov_list, top_genes, cfg),
               error = function(e) stop("survival PH diagnostics failed: ", conditionMessage(e)))
group_res <- tryCatch(sv_run_group_analysis(records, cfg),
                      error = function(e) stop("survival group analysis failed: ", conditionMessage(e)))

summary <- sv_summarize_records(records, issues)

methods_df <- sv_methods_table(cfg)
methods_df <- rbind(
  methods_df,
  data.frame(key = c("r_package_survival_version", "counts_fractional_policy"),
             value = c(as.character(utils::packageVersion("survival")), fractional_policy),
             stringsAsFactors = FALSE)
)

# ---- warnings / manifest metadata ------------------------------------------
warn_list <- list()
add_warn <- function(code, severity, message) {
  warn_list[[length(warn_list) + 1L]] <<- list(code = code, severity = severity,
                                               message = message)
}
if (length(summary$issues_by_code)) {
  for (nm in sort(names(summary$issues_by_code))) {
    add_warn(paste0("survival_", nm), "warning",
             sprintf("survival metadata validation issue '%s' excluded %d record(s); see survival_issues.tsv",
                     nm, summary$issues_by_code[[nm]]))
  }
}
if (isTRUE(assoc$summary$n_low_epv > 0L)) {
  add_warn("survival_low_events_per_variable", "warning",
           sprintf("%d gene model(s) have fewer than %s events per variable (heuristic flag)",
                   assoc$summary$n_low_epv, format(SV_EPV_THRESHOLD)))
}
if (isTRUE(assoc$summary$n_separation_suspected > 0L)) {
  add_warn("survival_separation_suspected", "warning",
           sprintf("%d gene model(s) flagged with suspected separation/extreme coefficient; interpret with caution",
                   assoc$summary$n_separation_suspected))
}
if (isTRUE(assoc$summary$n_genes_error > 0L)) {
  add_warn("survival_gene_model_errors", "warning",
           sprintf("%d gene model(s) were not estimable (errors/collinearity); see status/detail in survival_gene_associations.tsv",
                   assoc$summary$n_genes_error))
}
ph_violated <- if (nrow(ph)) sum(ph$ph_violated %in% TRUE) else 0L
if (ph_violated > 0L) {
  add_warn("survival_ph_violation", "warning",
           sprintf("%d top gene(s) show evidence against proportional hazards (cox.zph p < %s); see survival_ph_diagnostics.tsv",
                   ph_violated, format(SV_PH_ALPHA)))
}
if (!is.null(cfg$group_column) && !identical(group_res$status, "ok")) {
  add_warn("survival_group_not_testable", "warning",
           sprintf("pre-specified group analysis (%s) status: %s (%s)",
                   cfg$group_column, group_res$status, group_res$detail))
}

# ---- write outputs ----------------------------------------------------------
written <- character()
write_tsv_out <- function(df, rel) {
  sv_write_tsv(df, file.path(out_dir, rel))
  written <<- unique(c(written, rel))
}
write_tsv_out(issues, "survival_issues.tsv")
write_tsv_out(sv_samples_table(records, issues), "survival_samples.tsv")
write_tsv_out(methods_df, "survival_methods.tsv")
write_tsv_out(cov_list$specs, "survival_covariates.tsv")
write_tsv_out(assoc$table, "survival_gene_associations.tsv")
write_tsv_out(top, "survival_top_genes.tsv")
write_tsv_out(ph, "survival_ph_diagnostics.tsv")
write_tsv_out(group_res$summary, "survival_group_summary.tsv")
write_tsv_out(group_res$test, "survival_group_tests.tsv")

analysis_status <- if (length(warn_list)) "ok_with_warnings" else "ok"
html_files <- c(written, "survival.html")
manifest_info <- list(status = analysis_status, files = html_files)
html <- sv_render_html(cfg, list(summary = summary, issues = issues), issues,
                       assoc, top, ph, cov_list$specs, group_res, methods_df,
                       manifest_info)
if (exists("rtrans_redaction_html", mode = "function")) {
  html <- rtrans_redaction_html(redaction_ctx, html)
}
writeLines(html, file.path(out_dir, "survival.html"), useBytes = TRUE)
written <- unique(c(written, "survival.html"))

manifest_extra <- list(
  status = analysis_status,
  config = cfg,
  thresholds = list(
    padj_cutoff = cfg$padj_cutoff, padj_method = cfg$padj_method,
    ci_level = cfg$ci_level, ties = cfg$ties,
    min_samples = cfg$min_samples, min_events = cfg$min_events,
    top_genes = cfg$top_genes, ph_alpha = SV_PH_ALPHA,
    epv_threshold = SV_EPV_THRESHOLD
  ),
  expression_scale = SV_EXPRESSION_SCALE,
  time_unit = cfg$time_unit,
  survival_package_version = as.character(utils::packageVersion("survival")),
  metadata_summary = summary,
  gene_summary = assoc$summary,
  group_analysis = list(status = group_res$status, detail = group_res$detail),
  ph_diagnostics = list(n_genes = nrow(ph), n_violated = ph_violated,
                        alpha = SV_PH_ALPHA),
  issues = as.list(summary$issues_by_code),
  warnings = warn_list,
  warning_count = length(warn_list),
  counts_validation = counts_validation,
  methods_file = "survival_methods.tsv",
  redaction = rtrans_redaction_metadata(redaction_ctx),
  event_inference = "none: event status is derived only from explicit event_codes/censor_codes"
)
manifest_path <- file.path(out_dir, "survival.manifest.json")
write_manifest(manifest_path, step = "survival", model = NULL,
               files = written, extra = manifest_extra)

log_msg("survival", sprintf(
  "Done: %d/%d samples included (events=%d, censored=%d), %d issues, %d genes tested, %d significant (BH FDR <= %s), %d PH violations; time_unit=%s; out=%s",
  summary$n_gene_included, summary$n_rows, summary$n_events_gene,
  summary$n_censored_gene, summary$n_issues, assoc$summary$n_genes_tested,
  assoc$summary$n_significant, format(cfg$padj_cutoff), ph_violated,
  cfg$time_unit, out_dir
))
log_msg("survival", sprintf("Manifest: %s | HTML: %s", manifest_path,
                            file.path(out_dir, "survival.html")))
