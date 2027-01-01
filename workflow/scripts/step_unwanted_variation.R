#!/usr/bin/env Rscript
# Rule: unwanted_variation -- opt-in unwanted-variation factor (UVF)
# correction with before/after diagnostics (issue #81).
#
# Usage:
#   Rscript workflow/scripts/step_unwanted_variation.R --root <root> \
#       [--results-dir results] [--out-dir results/unwanted_variation] \
#       [--samples config/samples.tsv] [--config config/config.yaml] \
#       [--counts-dir counts_data] [--counts-suffix .txt] \
#       [--counts-table <table.tsv|null>] [--merge-separator ,] \
#       [--fractional-policy reject] \
#       [--unwanted-variation-b64 <base64 json>] [--redaction-b64 <base64 json>]
#
# Requires an explicit `unwanted_variation:` configuration block with a factors
# TSV.  Canonical raw counts, normalized expression and default DE outputs are
# never modified: correction and diagnostics are written only under
# results/unwanted_variation/ (isolated exploratory branch, variant: uvf).
#
# Outputs (results/unwanted_variation/):
#   unwanted_variation.manifest.json, unwanted_variation.html,
#   unwanted_variation_samples.tsv, unwanted_variation_factors.tsv,
#   unwanted_variation_sample_associations.tsv,
#   unwanted_variation_associations.tsv,
#   unwanted_variation_gene_statistics.tsv,
#   unwanted_variation_corrected_log_cpm.tsv,
#   unwanted_variation_corrected_cpm.tsv,
#   unwanted_variation_pca.tsv, unwanted_variation_pca_samples.tsv,
#   unwanted_variation_mds.tsv, unwanted_variation_dimension_summary.tsv,
#   unwanted_variation_methods.tsv; optional corrected DE branch:
#   unwanted_variation_de_genes.tsv, unwanted_variation_de_summary.tsv.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "unwanted_variation.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the unwanted_variation step")
}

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

uv_raw <- NULL
b64_arg <- args[["unwanted-variation-b64"]]
if (!is.null(b64_arg) && nzchar(as.character(b64_arg)[1]) &&
    !(toupper(as.character(b64_arg)[1]) %in% c("NULL", "NA", "NONE"))) {
  decoded <- decode_json_b64(b64_arg)
  if (is.null(decoded)) {
    stop("--unwanted-variation-b64 could not be decoded (base64/jsonlite required)")
  }
  if (is.list(decoded) && "unwanted_variation" %in% names(decoded)) {
    uv_raw <- decoded$unwanted_variation
  } else {
    uv_raw <- decoded
  }
} else {
  cfg_yaml <- if (file.exists(config_path)) {
    tryCatch(yaml::read_yaml(config_path), error = function(e) NULL)
  } else NULL
  if (is.null(cfg_yaml) || is.null(cfg_yaml$unwanted_variation)) {
    stop("`unwanted_variation:` configuration block is required for the unwanted_variation step")
  }
  uv_raw <- cfg_yaml$unwanted_variation
}
cfg <- uv_merge_config(uv_raw)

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
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) {
  norm_path(results_dir)
} else {
  norm_path(root, results_dir)
}

out_dir_arg <- args[["out-dir"]]
out_dir <- if (!is.null(out_dir_arg) && nzchar(as.character(out_dir_arg)[1])) {
  p <- as.character(out_dir_arg)[1]
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  norm_path(p)
} else {
  file.path(results_abs, "unwanted_variation")
}

samples_arg <- args[["samples"]]
samples_rel <- if (!is.null(samples_arg) && nzchar(as.character(samples_arg)[1])) {
  as.character(samples_arg)[1]
} else if (!is.null(cfg_yaml$samples)) {
  as.character(cfg_yaml$samples)[1]
} else {
  "config/samples.tsv"
}
samples_path <- if (grepl("^(/|[A-Za-z]:)", samples_rel)) {
  samples_rel
} else {
  file.path(root, samples_rel)
}
if (!file.exists(samples_path)) stop("samples file not found: ", samples_path)

factors_path <- as.character(cfg$factors_file)[1]
if (!grepl("^(/|[A-Za-z]:)", factors_path)) {
  factors_path <- file.path(root, factors_path)
}
factors_rel <- if (!grepl("^(/|[A-Za-z]:)", as.character(cfg$factors_file)[1])) {
  as.character(cfg$factors_file)[1]
} else {
  as.character(cfg$factors_file)[1]
}
if (!file.exists(factors_path)) stop("factors file not found: ", factors_path)

counts_cfg <- if (is.list(cfg_yaml$counts)) cfg_yaml$counts else list()
counts_dir <- as.character(arg_or_cfg(
  "counts-dir",
  if (!is.null(counts_cfg$dir)) counts_cfg$dir else "counts_data"
))[1]
counts_suffix <- as.character(arg_or_cfg(
  "counts-suffix",
  if (!is.null(counts_cfg$suffix)) counts_cfg$suffix else ".txt"
))[1]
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
} else {
  ","
}
merge_sep <- as.character(arg_or_cfg("merge-separator", merge_sep_default[1]))[1]
fractional_policy <- as.character(arg_or_cfg(
  "fractional-policy",
  if (!is.null(counts_cfg$fractional_policy)) as.character(counts_cfg$fractional_policy)[1] else "reject"
))[1]

log_msg("unwanted_variation", sprintf(
  "Explicit unwanted-variation correction: factors_file=%s log2_pre_transform=%s pseudo_count=%s metric=%s rounds=%d max_ratio=%s revert_if_worse=%s corrected_de=%s",
  factors_rel, cfg$log2_pre_transform, paste(cfg$pseudo_count, collapse = ""),
  cfg$association_metric, cfg$rounds, uv_format_number(cfg$max_correction_ratio),
  cfg$revert_if_worse,
  if (isTRUE(cfg$corrected_de$enabled)) cfg$corrected_de$method else "disabled"
))

# ---- read samples -----------------------------------------------------------
samples <- tryCatch(
  utils::read.delim(samples_path, sep = "\t", header = TRUE, quote = "",
                    comment.char = "", colClasses = "character",
                    check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = character(0), fileEncoding = "UTF-8"),
  error = function(e) stop("cannot read samples table ", samples_path, ": ",
                           conditionMessage(e))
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

# ---- read and validate factors ---------------------------------------------
factors_res <- uv_read_factors(factors_path, sample_ids, cfg)
if (!isTRUE(factors_res$ok)) {
  stop("unwanted_variation factors validation failed: ",
       paste(factors_res$errors, collapse = "; "), call. = FALSE)
}
warnings_list <- factors_res$warnings

# ---- validated raw counts (never modified) ---------------------------------
counts <- tryCatch(
  read_counts_validated(
    samples_keep = sample_ids, root = root, counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_sep = merge_sep, fractional_policy = fractional_policy,
    context = "unwanted_variation"
  ),
  error = function(e) stop("validated counts read failed for unwanted_variation: ",
                           conditionMessage(e))
)
counts_validation <- attr(counts, "counts_validation")
if (is.null(counts_validation)) {
  counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L))
}
counts_validation$merge_separator <- merge_sep
library_sizes <- colSums(counts)
zero_lib <- names(library_sizes)[!is.finite(library_sizes) | library_sizes <= 0]
excluded_samples <- list()
if (length(zero_lib)) {
  excluded_samples <- lapply(zero_lib, function(s) {
    list(sample = s, reason = "zero_library_size",
         detail = "library size <= 0; sample excluded explicitly from UVF correction")
  })
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "sample_excluded_zero_library",
    severity = "warning",
    message = sprintf("%d sample(s) with zero library size excluded explicitly: %s",
                      length(zero_lib), paste(zero_lib, collapse = ", ")),
    count = length(zero_lib)
  )
  counts <- counts[, setdiff(colnames(counts), zero_lib), drop = FALSE]
}
sample_ids_used <- colnames(counts)
if (length(sample_ids_used) < cfg$min_samples) {
  stop(sprintf(
    "unwanted_variation has too few samples after explicit exclusions: %d < min_samples=%d",
    length(sample_ids_used), cfg$min_samples
  ))
}
library_sizes <- colSums(counts)
if (any(!is.finite(library_sizes)) || any(library_sizes <= 0)) {
  stop("invalid library sizes after validation (non-finite or <= 0)")
}

# Align factors/weights to included samples (exact alignment already checked).
fm_all <- factors_res$factor_matrix
weights_all <- factors_res$weights
fm <- fm_all[sample_ids_used, , drop = FALSE]
w <- as.numeric(weights_all[sample_ids_used])
names(w) <- sample_ids_used
if (any(!is.finite(w)) || any(w <= 0)) {
  stop("sample weights after alignment must be finite positive numbers")
}

# Re-evaluate constant factors after any explicit sample exclusion.
usable_factors <- colnames(fm)
if (length(usable_factors)) {
  keep_factors <- character()
  for (f in usable_factors) {
    v <- fm[, f]
    if (length(unique(v)) > 1L && (max(v) - min(v)) >
        1e-12 * max(1, abs(max(v)), abs(min(v)))) {
      keep_factors <- c(keep_factors, f)
    } else {
      warnings_list[[length(warnings_list) + 1L]] <- list(
        code = "factor_constant_after_exclusion",
        severity = "warning",
        message = sprintf(
          "factor column '%s' became constant after explicit sample exclusion and is excluded from correction",
          f
        ),
        column = f
      )
    }
  }
  usable_factors <- keep_factors
  fm <- fm[, usable_factors, drop = FALSE]
}

# ---- CPM, transform and deterministic correction ---------------------------
cpm <- sweep(counts, 2, library_sizes, "/") * 1e6
storage.mode(cpm) <- "double"
if (any(!is.finite(cpm))) stop("non-finite CPM values computed from validated counts")
transform <- uv_transform_expression(cpm, cfg)
expr_work <- transform$expr
zero_counts_genes <- rownames(counts)[rowSums(counts) <= 0]

corr <- uv_correct_expression(
  expr_work, fm, w, cfg,
  factor_columns = usable_factors,
  working_scale = transform$working_scale,
  zero_counts_genes = zero_counts_genes
)

# ---- output matrices --------------------------------------------------------
if (isTRUE(cfg$log2_pre_transform)) {
  corrected_log_cpm <- corr$expr
  pseudo_mat <- matrix(transform$pseudo_values, nrow = nrow(corrected_log_cpm),
                       ncol = ncol(corrected_log_cpm),
                       dimnames = dimnames(corrected_log_cpm))
  corrected_cpm_raw <- 2^corrected_log_cpm - pseudo_mat
  cpm_clamped_negative <- sum(corrected_cpm_raw < 0 & is.finite(corrected_cpm_raw))
  corrected_cpm <- pmax(corrected_cpm_raw, 0)
  storage.mode(corrected_cpm) <- "double"
  diag_before <- expr_work
  diag_after <- corrected_log_cpm
} else {
  corrected_cpm <- pmax(corr$expr, 0)
  storage.mode(corrected_cpm) <- "double"
  corrected_log_cpm <- log2(corrected_cpm + 1)
  diag_before <- log2(cpm + 1)
  diag_after <- corrected_log_cpm
  cpm_clamped_negative <- 0L
}
storage.mode(corrected_log_cpm) <- "double"
if (any(!is.finite(corrected_log_cpm))) {
  stop("non-finite corrected log-CPM values produced")
}

# ---- associations and diagnostics ------------------------------------------
sample_assoc_df <- uv_sample_associations(
  fm, w, samples, sample_ids_used, cfg
)
if (nrow(sample_assoc_df)) {
  for (i in seq_len(nrow(sample_assoc_df))) {
    if (isTRUE(sample_assoc_df$flagged[i])) {
      code <- if (identical(sample_assoc_df$association_type[i], "factor_factor")) {
        "factor_collinearity"
      } else {
        "factor_metadata_confounding"
      }
      warnings_list[[length(warnings_list) + 1L]] <- list(
        code = code,
        severity = "warning",
        message = sprintf(
          "%s: factor '%s' vs %s '%s' (%s)=%s >= confounding_threshold=%s; review confounding/over-correction risk",
          sample_assoc_df$association_type[i], sample_assoc_df$factor[i],
          if (identical(sample_assoc_df$association_type[i], "factor_factor"))
            "factor" else "metadata",
          sample_assoc_df$other[i], sample_assoc_df$method[i],
          uv_format_number(sample_assoc_df$estimate[i]),
          uv_format_number(cfg$confounding_threshold)
        ),
        factor = sample_assoc_df$factor[i],
        other = sample_assoc_df$other[i],
        estimate = sample_assoc_df$estimate[i]
      )
    }
  }
}

# Factor summary table with aggregate before/after associations.
factor_summary_df <- do.call(rbind, lapply(factors_res$factor_summary, function(x) {
  data.frame(
    factor = x$column,
    n_present = as.integer(x$n_present),
    n_missing = as.integer(x$n_missing),
    min = if (is.null(x$min)) NA_real_ else as.numeric(x$min),
    max = if (is.null(x$max)) NA_real_ else as.numeric(x$max),
    mean = if (is.null(x$mean)) NA_real_ else as.numeric(x$mean),
    constant = isTRUE(x$constant),
    status = x$status,
    included_in_correction = x$column %in% usable_factors,
    mean_abs_association_before = if (x$column %in% colnames(corr$associations_before)) {
      v <- abs(corr$associations_before[, x$column])
      v <- v[is.finite(v)]
      if (length(v)) mean(v) else NA_real_
    } else NA_real_,
    mean_abs_association_after = if (x$column %in% colnames(corr$associations_after)) {
      v <- abs(corr$associations_after[, x$column])
      v <- v[is.finite(v)]
      if (length(v)) mean(v) else NA_real_
    } else NA_real_,
    max_abs_association_before = if (x$column %in% colnames(corr$associations_before)) {
      v <- abs(corr$associations_before[, x$column])
      v <- v[is.finite(v)]
      if (length(v)) max(v) else NA_real_
    } else NA_real_,
    max_abs_association_after = if (x$column %in% colnames(corr$associations_after)) {
      v <- abs(corr$associations_after[, x$column])
      v <- v[is.finite(v)]
      if (length(v)) max(v) else NA_real_
    } else NA_real_,
    note = if (x$column %in% usable_factors) "" else
      if (isTRUE(x$constant)) "constant factor excluded" else "excluded",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}))
if (is.null(factor_summary_df) || !is.data.frame(factor_summary_df)) {
  factor_summary_df <- data.frame(
    factor = character(), n_present = integer(), n_missing = integer(),
    min = numeric(), max = numeric(), mean = numeric(), constant = logical(),
    status = character(), included_in_correction = logical(),
    mean_abs_association_before = numeric(),
    mean_abs_association_after = numeric(),
    max_abs_association_before = numeric(),
    max_abs_association_after = numeric(), note = character(),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

# Long per-gene/factor association table.
assoc_rows <- list()
if (length(usable_factors)) {
  for (f in usable_factors) {
    assoc_rows[[length(assoc_rows) + 1L]] <- data.frame(
      gene_id = rownames(expr_work),
      factor = f,
      association_before = as.numeric(corr$associations_before[, f]),
      association_after = as.numeric(corr$associations_after[, f]),
      gene_weight_round1 = as.numeric(corr$association_weights[, f]),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
}
associations_df <- if (length(assoc_rows)) {
  do.call(rbind, assoc_rows)
} else {
  data.frame(
    gene_id = character(), factor = character(),
    association_before = numeric(), association_after = numeric(),
    gene_weight_round1 = numeric(),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

# Explicit sample alignment table (used/kept/excluded plus factor values/weights).
samples_out <- factors_res$samples
samples_out$in_samples_table <- samples_out$sample %in% sample_ids
samples_out$used_in_correction <- samples_out$sample %in% sample_ids_used
excl_reasons <- vapply(samples_out$sample, function(s) {
  if (s %in% zero_lib) "zero_library_size" else if (!(s %in% sample_ids_used)) "excluded" else ""
}, character(1))
samples_out$exclusion_reason <- excl_reasons

# Warnings for gene-level statuses/clipping/reverts.
gene_stats <- corr$gene_stats
gs_status_counts <- table(gene_stats$status)
n_zero_counts <- sum(gene_stats$status == "zero_counts")
n_zero_var <- sum(gene_stats$status == "zero_variance")
n_na_genes <- sum(gene_stats$status == "na_values")
n_reverted <- sum(gene_stats$status == "reverted")
n_below <- sum(gene_stats$status == "below_association_threshold")
n_clipped_genes <- sum(gene_stats$clipped_gene %in% TRUE)
if (n_zero_counts > 0L) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "zero_count_genes", severity = "info",
    message = sprintf("%d all-zero count gene(s) left uncorrected (explicit status zero_counts)",
                      n_zero_counts),
    count = n_zero_counts
  )
}
if (n_zero_var > 0L) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "zero_variance_genes", severity = "info",
    message = sprintf("%d zero-variance gene(s) left uncorrected (explicit status zero_variance)",
                      n_zero_var),
    count = n_zero_var
  )
}
if (n_na_genes > 0L) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "na_genes", severity = "warning",
    message = sprintf("%d gene(s) with non-finite input values left uncorrected (explicit status na_values)",
                      n_na_genes),
    count = n_na_genes
  )
}
if (n_clipped_genes > 0L) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "max_correction_ratio_clipped", severity = "warning",
    message = sprintf(
      "%d gene(s) had correction entries clipped by max_correction_ratio=%s (total clipped entries=%d); see gene statistics",
      n_clipped_genes, uv_format_number(cfg$max_correction_ratio),
      corr$clipped_count
    ),
    count = n_clipped_genes
  )
}
if (n_reverted > 0L) {
  examples <- head(corr$reverted_genes, 5L)
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "revert_if_worse", severity = "warning",
    message = sprintf(
      "%d gene(s) reverted to uncorrected values by revert_if_worse guard (examples: %s); see gene statistics",
      n_reverted, paste(examples, collapse = ", ")
    ),
    count = n_reverted
  )
}
if (n_below > 0L) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "below_association_threshold", severity = "info",
    message = sprintf(
      "%d gene(s) left uncorrected because association was below min_abs_association=%s",
      n_below, uv_format_number(cfg$min_abs_association)
    ),
    count = n_below
  )
}
if (isTRUE(transform$pseudo_summary$n_genes_zero_fallback > 0L)) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "pseudo_count_zero_fallback", severity = "info",
    message = sprintf(
      "%d all-zero gene(s) used the global minimum positive CPM (%s) as explicit pseudo-count fallback",
      transform$pseudo_summary$n_genes_zero_fallback,
      uv_format_number(transform$pseudo_summary$zero_fallback_value)
    ),
    count = transform$pseudo_summary$n_genes_zero_fallback
  )
}

# ---- before/after PCA and MDS summaries ------------------------------------
dim_tables <- uv_dimension_tables(diag_before, diag_after)

# ---- optional isolated corrected DE branch ---------------------------------
de_res <- uv_fit_corrected_de(
  corrected_log_cpm, samples, sample_ids_used, cfg$corrected_de
)
if (isTRUE(cfg$corrected_de$enabled) && !identical(de_res$status, "ok")) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = paste0("corrected_de_", de_res$status),
    severity = "warning",
    message = sprintf(
      "optional corrected DE branch (variant: uvf) status=%s: %s",
      de_res$status, de_res$status_detail
    ),
    status = de_res$status
  )
}

# ---- source provenance ------------------------------------------------------
factors_sha <- uv_sha256_file(factors_path)
samples_sha <- uv_sha256_file(samples_path)
if (is.na(factors_sha) || !nzchar(factors_sha)) {
  warnings_list[[length(warnings_list) + 1L]] <- list(
    code = "factors_sha256_unavailable", severity = "warning",
    message = "factors file SHA-256 could not be computed (digest/sha256sum unavailable)"
  )
}

# ---- status -----------------------------------------------------------------
n_genes_total <- nrow(gene_stats)
if (length(usable_factors) == 0L) {
  analysis_status <- "empty"
  analysis_status_detail <- paste(
    "no usable non-constant factors remained after alignment/exclusions;",
    "corrected matrix equals the input working matrix and no correction was applied"
  )
} else if (n_genes_total == 0L) {
  analysis_status <- "empty"
  analysis_status_detail <- "no genes available for correction"
} else {
  analysis_status <- "ok"
  analysis_status_detail <- sprintf(
    "corrected %d gene(s) with %d usable factor(s) over %d sample(s); warnings=%d; reverted=%d; clipped_genes=%d",
    n_genes_total, length(usable_factors), length(sample_ids_used),
    length(warnings_list), n_reverted, n_clipped_genes
  )
}

# ---- methods and HTML -------------------------------------------------------
methods_df <- uv_methods_table(
  cfg, transform$working_scale, factors_res$weight_column,
  factors_res$sample_column, transform$pseudo_summary
)
meta_html <- list(
  factors_file_rel = factors_rel,
  factors_file_sha256 = factors_sha,
  algorithm_name = UV_ALGORITHM_NAME,
  algorithm_version = UV_ALGORITHM_VERSION,
  working_scale = transform$working_scale,
  n_samples = length(sample_ids_used),
  n_samples_table = length(sample_ids),
  n_genes = n_genes_total
)
html <- uv_render_html(
  cfg, analysis_status, analysis_status_detail, factors_res,
  factor_summary_df, sample_assoc_df, associations_df, gene_stats,
  dim_tables,
  corrected_de_summary = if (isTRUE(cfg$corrected_de$enabled)) de_res$summary else NULL,
  warnings_list = warnings_list,
  candidate_counts = list(
    clipped_count = corr$clipped_count,
    revert_count = n_reverted
  ),
  meta = meta_html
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
matrix_to_df <- function(mat) {
  out <- data.frame(gene_id = rownames(mat), mat, check.names = FALSE,
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

write_out(samples_out, "unwanted_variation_samples.tsv")
write_out(factor_summary_df, "unwanted_variation_factors.tsv")
write_out(sample_assoc_df, "unwanted_variation_sample_associations.tsv")
write_out(associations_df, "unwanted_variation_associations.tsv")
write_out(gene_stats, "unwanted_variation_gene_statistics.tsv")
write_out(matrix_to_df(corrected_log_cpm), "unwanted_variation_corrected_log_cpm.tsv")
write_out(matrix_to_df(corrected_cpm), "unwanted_variation_corrected_cpm.tsv")
write_out(dim_tables$pca, "unwanted_variation_pca.tsv")
write_out(dim_tables$pca_samples, "unwanted_variation_pca_samples.tsv")
write_out(dim_tables$mds, "unwanted_variation_mds.tsv")
write_out(dim_tables$summary, "unwanted_variation_dimension_summary.tsv")
write_out(methods_df, "unwanted_variation_methods.tsv")
if (isTRUE(cfg$corrected_de$enabled)) {
  write_out(de_res$genes %||% uv_empty_de_genes(), "unwanted_variation_de_genes.tsv")
  write_out(de_res$summary %||% uv_empty_de_summary(), "unwanted_variation_de_summary.tsv")
}
writeLines(html, file.path(out_dir, "unwanted_variation.html"), useBytes = TRUE)
written <- unique(c(written, "unwanted_variation.html"))

df_to_rows <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(list())
  lapply(seq_len(nrow(df)), function(i) as.list(df[i, , drop = FALSE]))
}

status_table <- as.list(as.integer(gs_status_counts))
names(status_table) <- names(gs_status_counts)
round_stats_rows <- lapply(corr$round_stats, function(x) {
  list(round = x$round, factor = x$factor, decay = x$decay,
       n_active = x$n_active, mean_gene_weight = x$mean_gene_weight)
})

de_manifest <- if (isTRUE(cfg$corrected_de$enabled)) {
  list(
    enabled = TRUE,
    method = cfg$corrected_de$method,
    label = cfg$corrected_de$label,
    variant = "uvf",
    exploratory = TRUE,
    adjusted = TRUE,
    status = de_res$status,
    status_detail = de_res$status_detail,
    package_version = de_res$package_version,
    canonical_de_modified = FALSE,
    n_rows = nrow(de_res$genes %||% uv_empty_de_genes()),
    n_significant = if (!is.null(de_res$summary)) as.integer(de_res$summary$n_significant[1]) else 0L,
    files = list(
      genes = "unwanted_variation_de_genes.tsv",
      summary = "unwanted_variation_de_summary.tsv"
    ),
    summary = df_to_rows(de_res$summary)
  )
} else {
  list(
    enabled = FALSE,
    method = cfg$corrected_de$method,
    label = cfg$corrected_de$label,
    variant = "uvf",
    exploratory = TRUE,
    adjusted = TRUE,
    status = "skipped",
    status_detail = "corrected_de disabled (opt-in; canonical DE untouched)",
    canonical_de_modified = FALSE,
    files = list(),
    summary = list()
  )
}

manifest_extra <- list(
  status = analysis_status,
  status_detail = analysis_status_detail,
  algorithm = list(
    name = UV_ALGORITHM_NAME,
    version = UV_ALGORITHM_VERSION,
    implementation = "R/base",
    deterministic = TRUE,
    seed = NULL,
    expression_input = "validated raw counts -> CPM via count_io.R",
    working_scale = transform$working_scale,
    note = paste(
      "Weighted sequential factor correction on log-CPM/CPM; no random numbers",
      "or stochastic steps; canonical counts/DE never modified."
    )
  ),
  parameters = cfg,
  factors_file = factors_rel,
  factors_file_path = factors_path,
  factors_file_sha256 = if (is.na(factors_sha)) NULL else factors_sha,
  factors_file_sha256_status = if (is.na(factors_sha)) "unavailable" else "computed",
  samples_file = list(
    path = samples_rel,
    sha256 = if (is.na(samples_sha)) NULL else samples_sha
  ),
  sample_alignment = list(
    status = if (isTRUE(factors_res$summary$n_matched ==
                        factors_res$summary$n_samples_table)) "matched" else "mismatch",
    n_samples_table = factors_res$summary$n_samples_table,
    n_samples_factors = factors_res$summary$n_rows,
    n_matched = factors_res$summary$n_matched,
    missing_in_factors = factors_res$summary$missing_in_factors,
    extra_in_factors = factors_res$summary$extra_in_factors,
    order_matches = factors_res$summary$order_matches,
    sample_column = factors_res$summary$sample_column,
    sample_column_source = factors_res$summary$sample_column_source,
    weight_column = factors_res$summary$weight_column,
    weight_column_source = factors_res$summary$weight_column_source,
    samples_used = as.list(sample_ids_used),
    samples_excluded = excluded_samples
  ),
  factors = list(
    requested = factors_res$summary$factor_columns_requested,
    resolved = factors_res$summary$factor_columns_resolved,
    used = as.list(usable_factors),
    excluded = factors_res$summary$excluded_factors,
    correction_order = as.list(usable_factors),
    summary = df_to_rows(factor_summary_df),
    outliers = list()
  ),
  sample_associations = list(
    file = "unwanted_variation_sample_associations.tsv",
    n_rows = nrow(sample_assoc_df),
    n_flagged = if (nrow(sample_assoc_df)) as.integer(sum(sample_assoc_df$flagged %in% TRUE)) else 0L,
    confounding_threshold = cfg$confounding_threshold,
    rows = df_to_rows(sample_assoc_df)
  ),
  associations = list(
    file = "unwanted_variation_associations.tsv",
    n_rows = nrow(associations_df),
    n_factors = length(usable_factors),
    metric = cfg$association_metric,
    note = "per-gene/per-factor associations before and after correction; gene_weight_round1 records initial per-gene weights"
  ),
  correction = list(
    rounds = cfg$rounds,
    weight_decay = cfg$weight_decay,
    association_metric = cfg$association_metric,
    gene_weighting = cfg$gene_weighting,
    sample_weighting = cfg$sample_weighting,
    min_abs_association = cfg$min_abs_association,
    association_saturation = cfg$association_saturation %||% 0.6,
    max_correction_ratio = cfg$max_correction_ratio,
    revert_if_worse = cfg$revert_if_worse,
    working_scale = transform$working_scale,
    log2_pre_transform = cfg$log2_pre_transform,
    pseudo_count = transform$pseudo_summary,
    top_level_pseudo_policy = cfg$pseudo_count,
    clipped_entries = as.integer(corr$clipped_count),
    clipped_genes = as.integer(n_clipped_genes),
    revert_count = as.integer(n_reverted),
    reverted_genes = as.list(corr$reverted_genes),
    below_association_threshold_genes = as.integer(n_below),
    round_stats = round_stats_rows,
    back_transform = if (isTRUE(cfg$log2_pre_transform)) {
      "max(0, 2^corrected_log2_cpm - pseudo_count)"
    } else {
      "corrected_cpm is linear CPM; corrected_log2_cpm = log2(corrected_cpm + 1)"
    },
    cpm_clamped_negative_entries = as.integer(cpm_clamped_negative)
  ),
  gene_summary = list(
    n_genes = as.integer(n_genes_total),
    n_usable_genes = as.integer(sum(gene_stats$status %in% c("ok", "reverted", "below_association_threshold"))),
    status_counts = status_table,
    n_zero_counts = as.integer(n_zero_counts),
    n_zero_variance = as.integer(n_zero_var),
    n_na_genes = as.integer(n_na_genes),
    n_reverted = as.integer(n_reverted),
    n_clipped_genes = as.integer(n_clipped_genes),
    n_below_association_threshold = as.integer(n_below),
    gene_statistics_file = "unwanted_variation_gene_statistics.tsv"
  ),
  dimension = list(
    pca_file = "unwanted_variation_pca.tsv",
    pca_samples_file = "unwanted_variation_pca_samples.tsv",
    mds_file = "unwanted_variation_mds.tsv",
    summary_file = "unwanted_variation_dimension_summary.tsv",
    summary = df_to_rows(dim_tables$summary),
    plots_status = "not_generated",
    plots_policy = "TSV summaries are the canonical before/after PCA/MDS diagnostics; no binary plot files are written"
  ),
  corrected_de = de_manifest,
  corrected_branch = list(
    variant = "uvf",
    exploratory = TRUE,
    adjusted = TRUE,
    label = cfg$corrected_de$label,
    isolated = TRUE,
    canonical_counts_modified = FALSE,
    canonical_de_modified = FALSE,
    note = paste(
      "Isolated exploratory/adjusted UVF corrected branch (variant: uvf);",
      "canonical raw counts, normalized expression and default DE outputs",
      "are never overwritten or modified."
    )
  ),
  counts_modified = FALSE,
  canonical_counts_modified = FALSE,
  canonical_de_modified = FALSE,
  warnings = warnings_list,
  warning_count = length(warnings_list),
  revert_count = as.integer(n_reverted),
  clipped_count = as.integer(corr$clipped_count),
  clipped_gene_count = as.integer(n_clipped_genes),
  methods_file = "unwanted_variation_methods.tsv",
  html_file = "unwanted_variation.html",
  samples_file = "unwanted_variation_samples.tsv",
  factors_summary_file = "unwanted_variation_factors.tsv",
  sample_associations_file = "unwanted_variation_sample_associations.tsv",
  associations_file = "unwanted_variation_associations.tsv",
  gene_statistics_file = "unwanted_variation_gene_statistics.tsv",
  corrected_log_cpm_file = "unwanted_variation_corrected_log_cpm.tsv",
  corrected_cpm_file = "unwanted_variation_corrected_cpm.tsv",
  pca_file = "unwanted_variation_pca.tsv",
  pca_samples_file = "unwanted_variation_pca_samples.tsv",
  mds_file = "unwanted_variation_mds.tsv",
  dimension_summary_file = "unwanted_variation_dimension_summary.tsv",
  de_genes_file = if (isTRUE(cfg$corrected_de$enabled)) "unwanted_variation_de_genes.tsv" else NULL,
  de_summary_file = if (isTRUE(cfg$corrected_de$enabled)) "unwanted_variation_de_summary.tsv" else NULL,
  redaction = rtrans_redaction_metadata(redaction_ctx),
  counts_validation = counts_validation,
  provenance = list(
    samples = basename(samples_path),
    samples_path = samples_rel,
    samples_sha256 = if (is.na(samples_sha)) NULL else samples_sha,
    factors_path = factors_rel,
    factors_sha256 = if (is.na(factors_sha)) NULL else factors_sha,
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_separator = merge_sep,
    fractional_policy = fractional_policy,
    expression_scale = transform$working_scale,
    expression_input = "validated raw counts via count_io.R (same fractional/merge rules as other steps)",
    pseudo_count_resolution = transform$pseudo_summary,
    record_inclusion = "exact sample alignment with samples table; zero-library-size samples excluded explicitly and listed; missing/extra/duplicate samples are errors (never imputed)",
    counts_validation = counts_validation,
    counts_modified = FALSE,
    canonical_de_modified = FALSE
  )
)

manifest_path <- file.path(out_dir, "unwanted_variation.manifest.json")
write_manifest(
  manifest_path, step = "unwanted_variation", model = NULL,
  files = written, extra = manifest_extra
)

log_msg("unwanted_variation", sprintf(
  "Done: status=%s, %d/%d samples used, %d genes, %d factor(s) corrected, warnings=%d, reverted=%d, clipped=%d; counts_modified=FALSE; out=%s",
  analysis_status, length(sample_ids_used), length(sample_ids),
  n_genes_total, length(usable_factors), length(warnings_list),
  n_reverted, corr$clipped_count, out_dir
))
log_msg("unwanted_variation", sprintf(
  "Manifest: %s | HTML: %s",
  manifest_path, file.path(out_dir, "unwanted_variation.html")
))
