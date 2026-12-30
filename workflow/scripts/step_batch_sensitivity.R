#!/usr/bin/env Rscript
# Rule: batch_sensitivity -- explicit batch-effect modelling and sensitivity
# workflow (issue #45).
#
# Usage:
#   Rscript workflow/scripts/step_batch_sensitivity.R --root <root> \
#       [--results-dir results] [--out-dir results/batch_sensitivity] \
#       [--samples config/samples.tsv] [--config config/config.yaml] \
#       [--counts-dir counts_data] [--counts-suffix .txt] \
#       [--counts-table <table.tsv|null>] [--merge-separator ,] \
#       [--fractional-policy reject] \
#       [--batch-sensitivity-b64 <base64 json>]
#
# Requires an explicit `batch_sensitivity:` configuration block.  Counts are
# never modified or batch-corrected: known batch columns and optionally
# estimated surrogate factors are added as design covariates only, and every
# adjustment/guard/limitation is recorded in outputs and the manifest.
#
# Outputs (results/batch_sensitivity/):
#   batch_sensitivity_samples.tsv, batch_sensitivity_issues.tsv,
#   batch_sensitivity_diagnostics.tsv, batch_sensitivity_confounding.tsv,
#   batch_sensitivity_design.tsv, batch_sensitivity_surrogate_components.tsv,
#   batch_sensitivity_surrogates.tsv, batch_sensitivity_genes.tsv,
#   batch_sensitivity_summary.tsv, batch_sensitivity_methods.tsv,
#   batch_sensitivity.html, batch_sensitivity.manifest.json.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "batch_sensitivity.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the batch_sensitivity step")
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

bs_raw <- NULL
b64_arg <- args[["batch-sensitivity-b64"]]
if (!is.null(b64_arg) && nzchar(as.character(b64_arg)[1]) &&
    !(toupper(as.character(b64_arg)[1]) %in% c("NULL", "NA", "NONE"))) {
  decoded <- decode_json_b64(b64_arg)
  if (is.null(decoded)) {
    stop("--batch-sensitivity-b64 could not be decoded (base64/jsonlite required)")
  }
  if (is.list(decoded) && "batch_sensitivity" %in% names(decoded)) {
    bs_raw <- decoded$batch_sensitivity
  } else {
    bs_raw <- decoded
  }
} else {
  cfg_yaml <- if (file.exists(config_path)) {
    tryCatch(yaml::read_yaml(config_path), error = function(e) NULL)
  } else NULL
  if (is.null(cfg_yaml) || is.null(cfg_yaml$batch_sensitivity)) {
    stop("`batch_sensitivity:` configuration block is required for the batch_sensitivity step")
  }
  bs_raw <- cfg_yaml$batch_sensitivity
}
cfg <- bs_merge_config(bs_raw)

# ---- paths ------------------------------------------------------------------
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
  file.path(results_abs, "batch_sensitivity")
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
merge_sep <- as.character(arg_or_cfg("merge-separator", merge_sep_default[1]))[1]
fractional_policy <- as.character(arg_or_cfg(
  "fractional-policy",
  if (!is.null(counts_cfg$fractional_policy)) as.character(counts_cfg$fractional_policy)[1] else "reject"
))[1]

log_msg("batch_sensitivity", sprintf(
  "Explicit batch-effect sensitivity: effect=%s:%s_vs_%s batch_columns=%s surrogates=%s count_model=%s",
  cfg$effect$factor, cfg$effect$numerator, cfg$effect$denominator,
  if (length(cfg$batch_columns)) paste(cfg$batch_columns, collapse = ",") else "<none>",
  if (isTRUE(cfg$surrogates$enabled)) cfg$surrogates$method else "disabled",
  cfg$count_model
))

# ---- read samples and validate metadata -------------------------------------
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
if (!("Sample names" %in% colnames(samples))) {
  stop("Sample table has no 'Sample names' column: ", samples_path)
}
sample_ids <- trimws(as.character(samples[["Sample names"]]))
if (anyNA(sample_ids) || any(!nzchar(sample_ids))) {
  stop("Sample table contains empty sample names: ", samples_path)
}
if (anyDuplicated(sample_ids)) {
  stop("Duplicate sample names in sample table: ",
       paste(unique(sample_ids[duplicated(sample_ids)]), collapse = ", "))
}
# Preserve the samples table read-only: rows are never dropped from the input.
samples_raw <- samples
meta <- bs_validate_metadata(samples_raw, sample_ids, cfg)
if (!isTRUE(meta$ok)) {
  stop("batch_sensitivity metadata validation failed: ",
       paste(meta$errors, collapse = "; "), call. = FALSE)
}
complete_samples <- meta$complete_samples
if (!length(complete_samples)) stop("no complete samples for batch_sensitivity")

# ---- validated raw counts (never modified) ----------------------------------
counts <- tryCatch(
  read_counts_validated(
    samples_keep = complete_samples, root = root, counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_sep = merge_sep, fractional_policy = fractional_policy,
    context = "batch_sensitivity"
  ),
  error = function(e) stop("validated counts read failed for batch_sensitivity: ", conditionMessage(e))
)
counts_validation <- attr(counts, "counts_validation")
if (is.null(counts_validation)) {
  counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L))
}
counts_validation$merge_separator <- merge_sep
library_sizes <- colSums(counts)
zero_lib <- names(library_sizes)[!is.finite(library_sizes) | library_sizes <= 0]
if (length(zero_lib)) {
  ex <- bs_exclude_samples(
    meta$records, meta$issues, zero_lib, "zero_library_size", "counts",
    "library size <= 0 (cannot compute log2 CPM); sample excluded from models"
  )
  meta$records <- ex$records
  meta$issues <- ex$issues
  meta$summary <- bs_metadata_summary(
    meta$records, meta$issues, meta$col_info, cfg, meta$effect_levels,
    cfg$effect$numerator, cfg$effect$denominator
  )
  keep_cols <- setdiff(colnames(counts), zero_lib)
  counts <- counts[, keep_cols, drop = FALSE]
  if (ncol(counts) < cfg$min_samples) {
    stop(sprintf(
      "batch_sensitivity has too few complete samples with positive library size: %d < min_samples=%d",
      ncol(counts), cfg$min_samples
    ))
  }
  excluded_fraction <- 1 - ncol(counts) / length(sample_ids)
  if (excluded_fraction > cfg$max_missing_fraction + 1e-12) {
    stop(sprintf(
      "batch_sensitivity excluded fraction %.3f (zero library size/missing metadata) > max_missing_fraction=%s",
      excluded_fraction, format(cfg$max_missing_fraction)
    ))
  }
}
complete_samples <- colnames(counts)
if (length(complete_samples) < cfg$min_samples) {
  stop(sprintf("batch_sensitivity has too few complete samples: %d < min_samples=%d",
               length(complete_samples), cfg$min_samples))
}
library_sizes <- colSums(counts)
if (any(!is.finite(library_sizes)) || any(library_sizes <= 0)) {
  stop("invalid library sizes after validation (non-finite or <= 0)")
}
expr <- log2(sweep(counts, 2, library_sizes, "/") * 1e6 + 1)
storage.mode(expr) <- "double"
if (any(!is.finite(expr))) {
  stop("non-finite log2(CPM+1) expression values computed from validated counts")
}

# ---- effective batch columns and confounding diagnostics --------------------
batch_used <- character()
batch_excluded <- list()
for (col in cfg$batch_columns) {
  vals <- bs_normalize_missing(as.character(meta$batch_values[[col]][complete_samples]))
  info_c <- bs_column_info(vals)
  if (length(vals) == 0L || info_c$type == "empty") {
    batch_excluded[[length(batch_excluded) + 1L]] <- list(column = col, reason = "no non-missing values")
    next
  }
  if (isTRUE(info_c$constant)) {
    reason <- if (isTRUE(meta$col_info[[col]]$constant)) {
      "constant across the samples table"
    } else {
      "constant among complete samples"
    }
    batch_excluded[[length(batch_excluded) + 1L]] <- list(column = col, reason = reason)
    next
  }
  batch_used <- c(batch_used, col)
}
confounding_df <- bs_confounding(
  meta$effect_values, meta$batch_values, meta$col_info, cfg, complete_samples
)

# ---- design diagnostics (unadjusted baseline and known-batch model) ---------
effect_desc <- sprintf("%s: %s vs %s", cfg$effect$factor, cfg$effect$numerator, cfg$effect$denominator)
meta_master <- bs_build_meta(
  complete_samples, cfg, meta$effect_values, meta$batch_values, batch_used
)
base_unadj <- bs_build_design(
  meta_master, cfg$effect$factor, cfg$effect$factor,
  cfg$effect$numerator, cfg$effect$denominator, "unadjusted"
)
if (!isTRUE(base_unadj$ok)) {
  stop(sprintf(
    "unadjusted baseline design is not estimable (%s): %s",
    base_unadj$status, base_unadj$note
  ), call. = FALSE)
}
base_batch <- NULL
if (length(batch_used)) {
  base_batch <- bs_build_design(
    meta_master, c(cfg$effect$factor, batch_used), cfg$effect$factor,
    cfg$effect$numerator, cfg$effect$denominator, "known_batch"
  )
}
reduced_cols <- if (length(batch_used)) batch_used else character()
design_reduced <- bs_build_design(
  meta_master, reduced_cols, cfg$effect$factor,
  cfg$effect$numerator, cfg$effect$denominator, "reduced"
)

# ---- optional surrogate-variable estimation with explicit guards ------------
surr_res <- bs_estimate_surrogates(
  expr = expr, counts = counts, complete_samples = complete_samples,
  meta = meta_master, cfg = cfg, batch_used = batch_used,
  design_base_full = if (length(batch_used) && !is.null(base_batch)) base_batch else base_unadj,
  design_reduced = design_reduced
)
sv_names <- character()
sv_matrix <- NULL
if (identical(surr_res$status, "ok") && !is.null(surr_res$surrogates) && ncol(surr_res$surrogates) > 0L) {
  sv_matrix <- surr_res$surrogates[complete_samples, , drop = FALSE]
  sv_names <- colnames(sv_matrix)
  for (j in seq_along(sv_names)) meta_master[[sv_names[j]]] <- as.numeric(sv_matrix[, j])
}

# ---- build all requested model designs --------------------------------------
confounded_complete <- nrow(confounding_df) > 0L && any(confounding_df$complete_confounding %in% TRUE)
design_rows <- list()
built_models <- list()

design_rows[[length(design_rows) + 1L]] <- bs_design_row(
  "unadjusted", base_unadj, effect_desc,
  warning_codes = if (identical(base_unadj$status, "ok")) character() else base_unadj$status
)
built_models[["unadjusted"]] <- base_unadj

if (length(batch_used) && !is.null(base_batch)) {
  warn_batch <- character()
  if (!identical(base_batch$status, "ok")) {
    if (confounded_complete) warn_batch <- c(warn_batch, "batch_effect_confounded")
    if (identical(base_batch$status, "rank_deficient")) warn_batch <- c(warn_batch, "design_rank_deficient")
    if (identical(base_batch$status, "effect_not_estimable")) warn_batch <- c(warn_batch, "design_effect_not_estimable")
  }
  design_rows[[length(design_rows) + 1L]] <- bs_design_row(
    "known_batch", base_batch, effect_desc, warning_codes = warn_batch
  )
  built_models[["known_batch"]] <- base_batch
} else {
  design_rows[[length(design_rows) + 1L]] <- bs_placeholder_design_row(
    "known_batch", "not_applicable_no_batch", length(complete_samples),
    "no effective batch columns configured (or all configured batch columns are constant/empty)"
  )
  built_models[["known_batch"]] <- NULL
}

surrogate_ok <- identical(surr_res$status, "ok") && length(sv_names) > 0L
if (isTRUE(cfg$surrogates$enabled) && surrogate_ok) {
  surrogate_built <- bs_build_design(
    meta_master, c(cfg$effect$factor, sv_names), cfg$effect$factor,
    cfg$effect$numerator, cfg$effect$denominator, "surrogate"
  )
  warn_surr <- character()
  if (!identical(surrogate_built$status, "ok")) {
    if (identical(surrogate_built$status, "rank_deficient")) warn_surr <- c(warn_surr, "design_rank_deficient")
    if (identical(surrogate_built$status, "effect_not_estimable")) warn_surr <- c(warn_surr, "design_effect_not_estimable")
  }
  design_rows[[length(design_rows) + 1L]] <- bs_design_row(
    "surrogate", surrogate_built, effect_desc, warning_codes = warn_surr
  )
  built_models[["surrogate"]] <- surrogate_built
} else {
  status_s <- if (!isTRUE(cfg$surrogates$enabled)) "not_configured" else paste0("skipped_", surr_res$status)
  note_s <- if (!isTRUE(cfg$surrogates$enabled)) {
    "surrogates.enabled is false (surrogate estimation is opt-in)"
  } else {
    surr_res$reason
  }
  design_rows[[length(design_rows) + 1L]] <- bs_placeholder_design_row(
    "surrogate", status_s, length(complete_samples), note_s
  )
  built_models[["surrogate"]] <- NULL
}

if (length(batch_used) && surrogate_ok) {
  batch_surrogate_built <- bs_build_design(
    meta_master, c(cfg$effect$factor, batch_used, sv_names), cfg$effect$factor,
    cfg$effect$numerator, cfg$effect$denominator, "batch_surrogate"
  )
  warn_bs <- character()
  if (!identical(batch_surrogate_built$status, "ok")) {
    if (identical(batch_surrogate_built$status, "rank_deficient")) warn_bs <- c(warn_bs, "design_rank_deficient")
    if (identical(batch_surrogate_built$status, "effect_not_estimable")) warn_bs <- c(warn_bs, "design_effect_not_estimable")
  }
  design_rows[[length(design_rows) + 1L]] <- bs_design_row(
    "batch_surrogate", batch_surrogate_built, effect_desc, warning_codes = warn_bs
  )
  built_models[["batch_surrogate"]] <- batch_surrogate_built
} else {
  status_bs <- if (!length(batch_used)) {
    "not_applicable_no_batch"
  } else if (!isTRUE(cfg$surrogates$enabled)) {
    "not_configured"
  } else {
    paste0("skipped_", surr_res$status)
  }
  note_bs <- if (!length(batch_used)) {
    "no effective batch columns configured"
  } else if (!isTRUE(cfg$surrogates$enabled)) {
    "surrogates.enabled is false (surrogate estimation is opt-in)"
  } else {
    surr_res$reason
  }
  design_rows[[length(design_rows) + 1L]] <- bs_placeholder_design_row(
    "batch_surrogate", status_bs, length(complete_samples), note_bs
  )
  built_models[["batch_surrogate"]] <- NULL
}
design_df <- do.call(rbind, design_rows)

# ---- per-gene fits on the same complete samples (counts untouched) ----------
gene_tables <- list()
gene_fit_stats <- list()
for (i in seq_len(nrow(design_df))) {
  model_name <- design_df$model[i]
  built <- built_models[[model_name]]
  if (is.null(built) || !isTRUE(built$ok)) next
  fit <- bs_fit_genes(expr, complete_samples, built, model_name, cfg)
  gene_tables[[model_name]] <- fit$table
  gene_fit_stats[[model_name]] <- fit
}
genes_df <- if (length(gene_tables)) do.call(rbind, gene_tables) else data.frame(
  model = character(), gene_id = character(), log2FC = numeric(), se = numeric(),
  t = numeric(), pvalue = numeric(), padj = numeric(), significant = logical(),
  status = character(), note = character(), stringsAsFactors = FALSE
)
rownames(genes_df) <- NULL

# Update design rows with fitted gene counts / explicit errors
design_df$n_genes_tested <- 0L
design_df$n_genes_not_tested <- 0L
design_df$n_significant <- 0L
for (i in seq_len(nrow(design_df))) {
  model_name <- design_df$model[i]
  if (!is.null(gene_fit_stats[[model_name]])) {
    st <- gene_fit_stats[[model_name]]
    design_df$n_genes_tested[i] <- as.integer(st$n_tested)
    design_df$n_genes_not_tested[i] <- as.integer(st$n_constant)
    design_df$n_significant[i] <- as.integer(st$n_significant)
  }
}

sensitivity_df <- bs_sensitivity_summary(
  design_df, gene_tables, cfg, effect_desc, NULL
)

# ---- opt-in count/QL (edgeR QL) sensitivity model ---------------------------
count_model_requested <- identical(cfg$count_model, "edgeR_ql")
edgeR_count_available <- requireNamespace("edgeR", quietly = TRUE)
count_gene_tables <- list()
count_fit_stats <- list()
count_design_df <- NULL
count_genes_df <- bs_count_empty_table()
count_summary_df <- NULL
count_model_status <- if (count_model_requested) "unavailable_package" else "disabled"
count_model_package_version <- NA_character_
count_model_normalization <- NA_character_
count_model_normalization_fallback <- FALSE
count_model_normalization_fallback_reason <- ""
if (count_model_requested) {
  count_design_rows <- list()
  for (i in seq_len(nrow(design_df))) {
    model_name <- design_df$model[i]
    built <- built_models[[model_name]]
    if (is.null(built) || !isTRUE(built$ok)) {
      status_c <- if (is.null(built)) design_df$status[i] else built$status
      note_c <- if (is.null(built)) design_df$note[i] else built$note
      count_design_rows[[length(count_design_rows) + 1L]] <- data.frame(
        model = model_name,
        design_formula = design_df$design_formula[i],
        n_samples = as.integer(design_df$n_samples[i]),
        design_columns = as.integer(design_df$design_columns[i]),
        design_rank = as.integer(design_df$design_rank[i]),
        residual_df = as.integer(design_df$residual_df[i]),
        status = status_c,
        note = note_c,
        warning_codes = design_df$warning_codes[i],
        n_genes_tested = 0L,
        n_genes_not_tested = 0L,
        n_significant = 0L,
        normalization = NA_character_,
        package_version = NA_character_,
        stringsAsFactors = FALSE
      )
      next
    }
    fitc <- bs_fit_count_genes_edger(counts, complete_samples, built, model_name, cfg)
    count_fit_stats[[model_name]] <- fitc
    if (identical(fitc$status, "ok")) {
      count_gene_tables[[model_name]] <- fitc$table
    }
    if (!is.na(fitc$package_version)) count_model_package_version <- fitc$package_version
    if (!is.na(fitc$normalization)) count_model_normalization <- fitc$normalization
    if (isTRUE(fitc$norm_fallback)) {
      count_model_normalization_fallback <- TRUE
      count_model_normalization_fallback_reason <- fitc$normalization_fallback_reason %||% ""
    }
    count_design_rows[[length(count_design_rows) + 1L]] <- data.frame(
      model = model_name,
      design_formula = design_df$design_formula[i],
      n_samples = as.integer(design_df$n_samples[i]),
      design_columns = as.integer(design_df$design_columns[i]),
      design_rank = as.integer(design_df$design_rank[i]),
      residual_df = as.integer(design_df$residual_df[i]),
      status = fitc$status,
      note = fitc$note,
      warning_codes = design_df$warning_codes[i],
      n_genes_tested = as.integer(fitc$n_tested),
      n_genes_not_tested = as.integer(fitc$n_constant),
      n_significant = as.integer(fitc$n_significant),
      normalization = if (is.na(fitc$normalization)) NA_character_ else fitc$normalization,
      package_version = if (is.na(fitc$package_version)) NA_character_ else fitc$package_version,
      stringsAsFactors = FALSE
    )
  }
  count_design_df <- do.call(rbind, count_design_rows)
  count_genes_df <- if (length(count_gene_tables)) do.call(rbind, count_gene_tables) else bs_count_empty_table()
  rownames(count_genes_df) <- NULL
  count_summary_df <- bs_sensitivity_summary(count_design_df, count_gene_tables, cfg, effect_desc, NULL)
  if (!edgeR_count_available) {
    count_model_status <- "unavailable_package"
  } else if (any(count_design_df$status == "fit_error")) {
    count_model_status <- "partial_fit_errors"
  } else if (all(count_design_df$status %in% c("ok", "not_configured", "not_applicable_no_batch"))) {
    count_model_status <- "ok"
  } else if (any(count_design_df$status == "ok")) {
    count_model_status <- "partial"
  } else {
    count_model_status <- "unavailable_package"
  }
}

# ---- diagnostics, warnings and limitations ----------------------------------
diag_rows <- list()
add_diag <- function(code, severity, category, target = "", status = "", detail = "", action = "") {
  diag_rows[[length(diag_rows) + 1L]] <<- data.frame(
    code = as.character(code), severity = as.character(severity),
    category = as.character(category), target = as.character(target),
    status = as.character(status), detail = as.character(detail),
    action = as.character(action), stringsAsFactors = FALSE
  )
}
add_diag(
  "counts_not_modified", "info", "policy", target = "counts",
  status = "enforced",
  detail = BS_ADJUSTMENT_POLICY,
  action = "no automatic batch correction; inspect side-by-side sensitivity summary"
)
if (nrow(meta$issues)) {
  codes <- unique(unlist(strsplit(meta$issues$codes, ";", fixed = TRUE)))
  for (code in sort(codes)) {
    idx <- grepl(code, meta$issues$codes, fixed = TRUE)
    samples_hit <- unique(meta$issues$sample[idx & nzchar(meta$issues$sample)])
    add_diag(
      paste0("sample_", code), "warning", "sample",
      target = paste(samples_hit, collapse = ","), status = "excluded",
      detail = sprintf("%d sample(s) excluded from batch_sensitivity models (%s): %s",
                       length(samples_hit), code, paste(samples_hit, collapse = ", ")),
      action = "sample excluded explicitly (never imputed); samples table unchanged"
    )
  }
}
for (item in batch_excluded) {
  add_diag(
    "batch_column_excluded", "warning", "batch", target = item$column,
    status = "excluded_from_design",
    detail = sprintf("batch column '%s' excluded from adjustment design: %s",
                     item$column, item$reason),
    action = "column recorded as excluded; no silent substitution"
  )
}
if (!length(batch_used) && !isTRUE(cfg$surrogates$enabled)) {
  add_diag(
    "no_effective_adjustment", "warning", "batch", target = "batch_columns",
    status = "not_applicable",
    detail = paste0(
      "no effective known batch columns (all configured batch columns are constant/empty) ",
      "and surrogate estimation is disabled; only the unadjusted baseline is evaluated"
    ),
    action = "configure informative batch columns or explicit guarded surrogates"
  )
}
if (nrow(confounding_df)) {
  for (i in seq_len(nrow(confounding_df))) {
    row <- confounding_df[i, , drop = FALSE]
    if (!isTRUE(row$flagged)) next
    code <- if (isTRUE(row$complete_confounding)) "batch_effect_confounded" else "batch_effect_associated"
    detail <- sprintf(
      "%s between batch '%s' and effect '%s': %s=%s (threshold=%s; complete confounding=%s; n=%d%s)",
      if (isTRUE(row$complete_confounding)) "Complete confounding/association" else "Strong association",
      row$batch_column, row$effect_factor, row$method,
      bs_format_number(row$estimate), bs_format_number(row$threshold),
      tolower(as.character(isTRUE(row$complete_confounding))), as.integer(row$n_samples),
      if (nzchar(row$note)) paste0("; ", row$note) else ""
    )
    add_diag(
      code, "warning", "confounding", target = row$batch_column,
      status = if (isTRUE(row$complete_confounding)) "complete_confounding" else "strong_association",
      detail = detail,
      action = paste0(
        "report unadjusted and adjusted models side-by-side; do not adjust automatically; ",
        "complete confounding makes effect and batch non-separable"
      )
    )
  }
}
if (nrow(surr_res$guards) > 0L) {
  for (i in seq_len(nrow(surr_res$guards))) {
    g <- surr_res$guards[i, , drop = FALSE]
    sev <- if (identical(g$status, "failed")) "warning" else if (identical(g$status, "warning")) "warning" else "info"
    add_diag(
      g$code, sev, "surrogate", target = g$check, status = g$status,
      detail = g$detail,
      action = "surrogate guard evaluated explicitly; guarded/failed estimation produces no surrogate model"
    )
  }
}
if (isTRUE(cfg$surrogates$enabled)) {
  add_diag(
    paste0("surrogate_", surr_res$status),
    if (identical(surr_res$status, "ok")) "info" else "warning",
    "surrogate", target = cfg$surrogates$method, status = surr_res$status,
    detail = surr_res$reason,
    action = "surrogate factors are never applied automatically; review guards and side-by-side summary"
  )
}
for (i in seq_len(nrow(design_df))) {
  row <- design_df[i, , drop = FALSE]
  if (row$status %in% c("ok", "not_configured", "not_applicable_no_batch")) next
  code <- if (row$status == "rank_deficient" && confounded_complete &&
              row$model %in% c("known_batch", "batch_surrogate")) {
    "batch_effect_confounded_design"
  } else if (row$status == "rank_deficient") {
    "design_rank_deficient"
  } else if (row$status == "effect_not_estimable") {
    "design_effect_not_estimable"
  } else {
    paste0("design_", row$status)
  }
  add_diag(
    code, "warning", "design", target = row$model, status = row$status,
    detail = sprintf("model '%s' (%s) not fitted: %s",
                     row$model, row$design_formula, row$note),
    action = "comparison reported explicitly as not evaluated; no silent fallback to another adjustment"
  )
}
if (count_model_requested) {
  if (!edgeR_count_available) {
    add_diag(
      "count_model_unavailable_package", "warning", "count_model",
      target = "edgeR_ql", status = "unavailable_package",
      detail = paste(
        "batch_sensitivity.count_model=edgeR_ql requested but R package edgeR is not installed;",
        "count/QL sensitivity model skipped explicitly (no silent fallback to OLS or another model)"
      ),
      action = "install edgeR or keep count_model: none; OLS sensitivity tables remain complete"
    )
  } else {
    add_diag(
      "count_model_edgeR_ql",
      if (identical(count_model_status, "ok")) "info" else "warning",
      "count_model", target = "edgeR_ql", status = count_model_status,
      detail = sprintf(paste(
        "exploratory edgeR QL count sensitivity model (TMM normLibSizes/calcNormFactors fallback,",
        "estimateDisp(robust=TRUE), glmQLFit(robust=TRUE, legacy=FALSE), glmQLFTest): status=%s;",
        "package_version=%s; %d model(s) fitted with n_significant>0"
      ), count_model_status,
      if (is.na(count_model_package_version)) "NA" else count_model_package_version,
      sum(count_design_df$status == "ok")),
      action = "interpret count/QL sensitivity side-by-side with OLS outputs; counts were not modified"
    )
    if (isTRUE(count_model_normalization_fallback)) {
      add_diag(
        "count_model_normalization_fallback", "info", "count_model",
        target = "edgeR_ql", status = "fallback",
        detail = count_model_normalization_fallback_reason,
        action = "explicit compatibility fallback recorded in manifest"
      )
    }
    for (i in seq_len(nrow(count_design_df))) {
      row_c <- count_design_df[i, , drop = FALSE]
      if (row_c$status %in% c("ok", "not_configured", "not_applicable_no_batch")) next
      add_diag(
        paste0("count_model_", row_c$status), "warning", "count_model",
        target = row_c$model, status = row_c$status,
        detail = sprintf("count/QL model '%s' not fitted: %s", row_c$model, row_c$note),
        action = "count/QL sensitivity reported explicitly as not evaluated; OLS model table is unaffected; no silent fallback"
      )
    }
  }
}
diagnostics_df <- if (length(diag_rows)) do.call(rbind, diag_rows) else data.frame(
  code = character(), severity = character(), category = character(),
  target = character(), status = character(), detail = character(),
  action = character(), stringsAsFactors = FALSE
)

warn_rows <- diagnostics_df[diagnostics_df$severity %in% c("warning", "error"), , drop = FALSE]
warnings_list <- if (nrow(warn_rows)) lapply(seq_len(nrow(warn_rows)), function(i) {
  list(code = warn_rows$code[i], severity = warn_rows$severity[i],
       message = warn_rows$detail[i], category = warn_rows$category[i],
       target = warn_rows$target[i])
}) else list()
analysis_status <- if (length(warnings_list)) "ok_with_warnings" else "ok"

# ---- methods and limitations ------------------------------------------------
methods_df <- data.frame(
  key = c(
    "expression_scale", "counts_policy", "model", "known_batch",
    "confounding_diagnostics", "surrogate_estimation", "surrogate_guards",
    "sensitivity_summary", "automatic_adjustment", "use_guidance",
    "limitations", "thresholds", "counts_modified_effect"
  ),
  value = c(
    BS_EXPRESSION_SCALE,
    BS_ADJUSTMENT_POLICY,
    paste(
      "Per-gene ordinary least squares on log2(CPM+1) with explicit design",
      "matrices and two-sided t tests (df = n - rank); BH FDR per model over",
      "tested genes with finite p-values; significance = padj <= padj_threshold",
      "and |log2FC| >= lfc_threshold. Unadjusted baseline ~ effect is always",
      "fitted on the same complete samples as adjusted models."
    ),
    paste(
      "Known batch columns are included as fixed-effect covariates in adjusted",
      "models only: ~ effect + batch (categorical batch columns with explicit",
      "reference_levels or alphabetical reference; numeric batch columns are",
      "continuous per unit). Constant/empty batch columns are excluded explicitly",
      "and recorded in the manifest/diagnostics."
    ),
    paste(
      "Cramer's V (categorical batch) and correlation ratio eta^2 (numeric batch)",
      "quantify association between each batch column and the tested effect;",
      "strong association is flagged at confounding_threshold and complete",
      "confounding (>= 0.999 or deterministic/nested mapping) is flagged explicitly.",
      "Complete confounding makes ~ effect + batch rank-deficient/effect",
      "non-estimable; this is reported and never hidden."
    ),
    paste(
      "residual_svd (default): deterministic SVD of residuals from the reduced",
      "design (intercept + known batch columns, excluding the tested effect);",
      "components selected by variance threshold or explicit n_surrogates,",
      "with a deterministic sign convention. sva (optional): sva::svaseq with",
      "explicit seed on the same complete samples; requires the R package sva",
      "and reports package version. No silent fallback between methods."
    ),
    paste(
      "Guards: minimum complete samples, maximum excluded/missing fraction,",
      "confounded effect-batch design, full-rank reduced/full designs,",
      "residual degrees of freedom, requested surrogate count vs available",
      "residual rank, variance threshold, final adjusted residual df and",
      "package availability. Guard failure yields explicit status and no",
      "surrogate model."
    ),
    paste(
      "Every adjusted model is compared to the unadjusted baseline: tested",
      "gene counts, significant-gene counts, shared/gained/lost significant",
      "genes, Jaccard, LFC Pearson/Spearman correlation, sign agreement and",
      "absolute LFC difference medians/maxima. Interpretation text is descriptive",
      "only and never selects a preferred adjustment."
    ),
    "Never automatic. No adjustment is applied without explicit configuration; no over-correction; the unadjusted baseline is always reported side-by-side with adjusted models.",
    paste(
      "Use known batch covariates in the design when batch is known and not",
      "confounded with the tested effect; use surrogate estimation only when",
      "unmeasured technical variation is suspected and guards pass. Report both",
      "unadjusted and adjusted results and avoid presenting adjusted results as",
      "a single corrected truth. For final DESeq2/limma DE include known batch",
      "columns explicitly in model formulas and inspect QC design diagnostics."
    ),
    paste(
      "OLS on log2(CPM+1) (not negative-binomial/limma-voom) is a sensitivity",
      "screen; no interactions/random effects; surrogate factors may absorb",
      "biological signal and reduce residual df; complete-case exclusion of",
      "samples with missing metadata is explicit; p-values are nominal/FDR",
      "within each model and comparisons across models are descriptive."
    ),
    sprintf(
      "padj_threshold=%s; lfc_threshold=%s; min_samples=%d; min_residual_df=%d; max_missing_fraction=%s; confounding_threshold=%s; surrogates: enabled=%s method=%s n_surrogates=%s max_surrogates=%d variance_threshold=%s seed=%d",
      format(cfg$padj_threshold), format(cfg$lfc_threshold),
      as.integer(cfg$min_samples), as.integer(cfg$min_residual_df),
      format(cfg$max_missing_fraction), format(cfg$confounding_threshold),
      tolower(as.character(isTRUE(cfg$surrogates$enabled))),
      cfg$surrogates$method,
      if (is.null(cfg$surrogates$n_surrogates)) "auto" else as.character(cfg$surrogates$n_surrogates),
      as.integer(cfg$surrogates$max_surrogates),
      format(cfg$surrogates$variance_threshold), as.integer(cfg$surrogates$seed)
    ),
    "none: raw counts and expression matrix are never batch-corrected or modified"
  ),
  stringsAsFactors = FALSE
)
methods_df <- rbind(
  methods_df,
  data.frame(
    key = c("count_model", "count_model_status"),
    value = c(
      paste(
        "optional count/QL sensitivity model (exploratory, separate outputs):",
        "count_model: edgeR_ql fits the same unadjusted/known_batch/surrogate/",
        "batch_surrogate designs on validated raw counts with edgeR::DGEList ->",
        "TMM normLibSizes (recorded calcNormFactors fallback) -> estimateDisp(robust=TRUE)",
        "-> glmQLFit(robust=TRUE, legacy=FALSE) -> glmQLFTest for the tested contrast,",
        "BH FDR; residual df must be >= min_residual_df; no silent fallback to OLS",
        "and no counts modification. Default count_model: none preserves OLS-only outputs."
      ),
      sprintf(
        "requested=%s; status=%s; package_version=%s; normalization=%s",
        cfg$count_model,
        if (count_model_requested) count_model_status else "disabled",
        if (is.na(count_model_package_version)) "NA" else count_model_package_version,
        if (is.na(count_model_normalization)) "NA" else count_model_normalization
      )
    ),
    stringsAsFactors = FALSE
  )
)

# ---- tables for output ------------------------------------------------------
samples_out <- meta$records[, c("sample", "effect_value", "included",
                                "exclusion_codes", "exclusion_detail",
                                paste0("batch:", cfg$batch_columns)), drop = FALSE]
names(samples_out)[names(samples_out) == "effect_value"] <- paste0("effect:", cfg$effect$factor)
for (col in cfg$batch_columns) {
  nm <- paste0("batch:", col)
  if (nm %in% names(samples_out)) names(samples_out)[names(samples_out) == nm] <- paste0("batch:", col)
}
issues_out <- meta$issues
if (!nrow(issues_out)) {
  issues_out <- data.frame(
    row = integer(), sample = character(), field = character(), code = character(),
    codes = character(), severity = character(), detail = character(),
    stringsAsFactors = FALSE
  )
}
surrogates_long <- if (!is.null(sv_matrix) && ncol(sv_matrix) > 0L) {
  do.call(rbind, lapply(seq_along(sv_names), function(j) {
    data.frame(
      component = sv_names[j],
      sample = rownames(sv_matrix),
      loading = as.numeric(sv_matrix[, j]),
      stringsAsFactors = FALSE
    )
  }))
} else {
  data.frame(component = character(), sample = character(), loading = numeric(),
             stringsAsFactors = FALSE)
}
components_df <- surr_res$components
if (!nrow(components_df)) {
  components_df <- data.frame(
    component = character(), singular_value = numeric(),
    variance_proportion = numeric(), cumulative_proportion = numeric(),
    selected = logical(), threshold = numeric(), note = character(),
    stringsAsFactors = FALSE
  )
}

summary_for_html <- meta$summary
summary_for_html$surrogates_status <- surr_res$status
summary_for_html$surrogates_n_selected <- surr_res$n_selected
summary_for_html$surrogates_reason <- surr_res$reason

genes_preview <- genes_df
if (nrow(genes_preview) > 0L) {
  ord <- order(genes_preview$model, is.na(genes_preview$padj), genes_preview$padj,
               -abs(genes_preview$log2FC), genes_preview$gene_id)
  genes_preview <- genes_preview[ord, , drop = FALSE]
  genes_preview <- utils::head(genes_preview, 200L)
}
count_genes_preview <- count_genes_df
if (nrow(count_genes_preview) > 0L) {
  ord_c <- order(count_genes_preview$model, is.na(count_genes_preview$padj),
                 count_genes_preview$padj, -abs(count_genes_preview$log2FC),
                 count_genes_preview$gene_id)
  count_genes_preview <- count_genes_preview[ord_c, , drop = FALSE]
  count_genes_preview <- utils::head(count_genes_preview, 200L)
}
count_model_meta_html <- list(
  requested = cfg$count_model,
  model = if (count_model_requested) "edgeR_ql" else "none",
  status = if (count_model_requested) count_model_status else "disabled"
)
html <- bs_render_html(
  cfg, summary_for_html, design_df, confounding_df, components_df,
  surrogates_long, sensitivity_df, diagnostics_df, methods_df,
  genes_preview, analysis_status, warnings_list,
  count_meta = count_model_meta_html,
  count_design_df = if (count_model_requested) count_design_df else NULL,
  count_summary_df = if (count_model_requested) count_summary_df else NULL,
  count_genes_preview = if (count_model_requested) count_genes_preview else NULL
)
if (exists("rtrans_redaction_html", mode = "function")) {
  html <- rtrans_redaction_html(redaction_ctx, html)
}

# ---- write outputs (only after successful computation) ----------------------
clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(df, name) {
  path <- file.path(out_dir, name)
  if (requireNamespace("data.table", quietly = TRUE)) {
    data.table::fwrite(df, path, sep = "\t", na = "NA", quote = "auto")
  } else {
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
                       col.names = TRUE, na = "NA")
  }
  path
}
written <- character()
write_out <- function(df, name) {
  write_tsv(df, name)
  written <<- unique(c(written, name))
}
write_out(samples_out, "batch_sensitivity_samples.tsv")
write_out(issues_out, "batch_sensitivity_issues.tsv")
write_out(diagnostics_df, "batch_sensitivity_diagnostics.tsv")
write_out(confounding_df, "batch_sensitivity_confounding.tsv")
write_out(design_df, "batch_sensitivity_design.tsv")
write_out(components_df, "batch_sensitivity_surrogate_components.tsv")
write_out(surrogates_long, "batch_sensitivity_surrogates.tsv")
write_out(genes_df, "batch_sensitivity_genes.tsv")
write_out(sensitivity_df, "batch_sensitivity_summary.tsv")
write_out(methods_df, "batch_sensitivity_methods.tsv")
if (count_model_requested) {
  write_out(count_design_df, "batch_sensitivity_count_design.tsv")
  write_out(count_summary_df, "batch_sensitivity_count_summary.tsv")
  write_out(count_genes_df, "batch_sensitivity_count_genes.tsv")
}
writeLines(html, file.path(out_dir, "batch_sensitivity.html"), useBytes = TRUE)
written <- c(written, "batch_sensitivity.html")

df_to_rows <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(list())
  lapply(seq_len(nrow(df)), function(i) as.list(df[i, , drop = FALSE]))
}

manifest_extra <- list(
  status = analysis_status,
  counts_modified = FALSE,
  counts_modified_effect = "none",
  expression_scale = BS_EXPRESSION_SCALE,
  adjustment_policy = BS_ADJUSTMENT_POLICY,
  config = cfg,
  effect = list(
    factor = cfg$effect$factor,
    numerator = cfg$effect$numerator,
    denominator = cfg$effect$denominator,
    contrast = paste0(cfg$effect$numerator, "_vs_", cfg$effect$denominator),
    description = effect_desc
  ),
  batch_columns_requested = as.list(cfg$batch_columns),
  batch_columns_used = as.list(batch_used),
  batch_columns_excluded = lapply(batch_excluded, function(x) {
    list(column = x$column, reason = x$reason)
  }),
  surrogates = list(
    enabled = isTRUE(cfg$surrogates$enabled),
    method = cfg$surrogates$method,
    status = surr_res$status,
    reason = surr_res$reason,
    n_requested = cfg$surrogates$n_surrogates,
    n_selected = as.integer(surr_res$n_selected),
    selected_components = as.list(surr_res$selected_components),
    variance_threshold = cfg$surrogates$variance_threshold,
    max_surrogates = as.integer(cfg$surrogates$max_surrogates),
    seed = as.integer(cfg$surrogates$seed),
    package_version = surr_res$package_version,
    variance_explained = if (is.finite(surr_res$variance_explained)) surr_res$variance_explained else NULL,
    counts_modified_effect = "none",
    surrogates_file = "batch_sensitivity_surrogates.tsv",
    components_file = "batch_sensitivity_surrogate_components.tsv",
    guards = df_to_rows(surr_res$guards),
    components = df_to_rows(components_df)
  ),
  comparisons = df_to_rows(design_df),
  sensitivity = list(
    file = "batch_sensitivity_summary.tsv",
    baseline_model = "unadjusted",
    n_models = nrow(sensitivity_df),
    summary = df_to_rows(sensitivity_df)
  ),
  count_model = list(
    requested = cfg$count_model,
    model = if (count_model_requested) "edgeR_ql" else "none",
    status = if (count_model_requested) count_model_status else "disabled",
    exploratory = TRUE,
    package_version = if (is.na(count_model_package_version)) NULL else count_model_package_version,
    normalization = if (is.na(count_model_normalization)) NULL else count_model_normalization,
    normalization_fallback = isTRUE(count_model_normalization_fallback),
    normalization_fallback_reason = if (nzchar(count_model_normalization_fallback_reason))
      count_model_normalization_fallback_reason else NULL,
    n_models_fitted = if (count_model_requested) sum(count_design_df$status == "ok") else 0L,
    counts_modified_effect = "none",
    files = if (count_model_requested) list(
      design = "batch_sensitivity_count_design.tsv",
      summary = "batch_sensitivity_count_summary.tsv",
      genes = "batch_sensitivity_count_genes.tsv"
    ) else list(),
    design = if (count_model_requested) df_to_rows(count_design_df) else list(),
    summary = if (count_model_requested) df_to_rows(count_summary_df) else list(),
    note = if (count_model_requested) paste(
      "Exploratory edgeR QL count sensitivity model on validated raw counts;",
      "counts are never modified. Separate outputs preserve OLS tables. Guarded/",
      "unavailable designs are reported explicitly without silent fallback."
    ) else "count_model is opt-in (default none); OLS sensitivity outputs only."
  ),
  confounding = list(
    file = "batch_sensitivity_confounding.tsv",
    n_batch_columns = nrow(confounding_df),
    n_flagged = as.integer(if (nrow(confounding_df)) sum(confounding_df$flagged %in% TRUE) else 0L),
    n_complete_confounding = as.integer(if (nrow(confounding_df)) sum(confounding_df$complete_confounding %in% TRUE) else 0L),
    rows = df_to_rows(confounding_df)
  ),
  diagnostics = list(
    file = "batch_sensitivity_diagnostics.tsv",
    n_rows = nrow(diagnostics_df),
    warnings = warnings_list
  ),
  warnings = warnings_list,
  warning_count = length(warnings_list),
  thresholds = list(
    padj_threshold = cfg$padj_threshold,
    lfc_threshold = cfg$lfc_threshold,
    min_samples = as.integer(cfg$min_samples),
    min_residual_df = as.integer(cfg$min_residual_df),
    max_missing_fraction = cfg$max_missing_fraction,
    confounding_threshold = cfg$confounding_threshold,
    padj_method = "BH",
    significance_rule = "padj <= padj_threshold and |log2FC| >= lfc_threshold"
  ),
  metadata_summary = meta$summary,
  samples_table_modified = FALSE,
  samples_used = as.list(complete_samples),
  samples_excluded_from_models = as.list(meta$summary$excluded_samples),
  files_policy = "counts, expression and samples are never batch-corrected or imputed; exclusions listed explicitly",
  methods_file = "batch_sensitivity_methods.tsv",
  design_file = "batch_sensitivity_design.tsv",
  genes_file = "batch_sensitivity_genes.tsv",
  summary_file = "batch_sensitivity_summary.tsv",
  count_genes_file = if (count_model_requested) "batch_sensitivity_count_genes.tsv" else NULL,
  count_summary_file = if (count_model_requested) "batch_sensitivity_count_summary.tsv" else NULL,
  count_design_file = if (count_model_requested) "batch_sensitivity_count_design.tsv" else NULL,
  confounding_file = "batch_sensitivity_confounding.tsv",
  diagnostics_file = "batch_sensitivity_diagnostics.tsv",
  html_file = "batch_sensitivity.html",
  redaction = rtrans_redaction_metadata(redaction_ctx),
  counts_validation = counts_validation,
  provenance = list(
    samples = basename(samples_path),
    samples_path = samples_rel,
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_separator = merge_sep,
    fractional_policy = fractional_policy,
    expression_scale = BS_EXPRESSION_SCALE,
    gene_identifier_source = "validated raw counts table gene_id column (same identifiers as count_io.R/modern_de)",
    counts_validation = counts_validation,
    record_inclusion = "complete-case for effect factor and known batch columns; excluded samples listed in batch_sensitivity_samples.tsv/issues.tsv; never imputed",
    counts_modified = FALSE
  )
)
manifest_path <- file.path(out_dir, "batch_sensitivity.manifest.json")
write_manifest(
  manifest_path, step = "batch_sensitivity", model = NULL,
  files = written, extra = manifest_extra
)

log_msg("batch_sensitivity", sprintf(
  "Done: %d/%d samples used (%d excluded), %d model comparison(s), surrogate=%s (%d selected), warning(s)=%d; counts_modified=FALSE; out=%s",
  length(complete_samples), as.integer(meta$summary$n_rows),
  as.integer(meta$summary$n_excluded), nrow(design_df), surr_res$status,
  as.integer(surr_res$n_selected), length(warnings_list), out_dir
))
log_msg("batch_sensitivity", sprintf("Manifest: %s | HTML: %s",
                                     manifest_path,
                                     file.path(out_dir, "batch_sensitivity.html")))
