#!/usr/bin/env Rscript
# Rule: bias_diagnostics -- modern transcript-length / expression-level bias
# diagnostics and optional isolated exploratory transcript-length LogFC
# adjustment (issue #87).
#
# Usage:
#   Rscript workflow/scripts/step_bias_diagnostics.R --root <root> \
#       [--results-dir results] [--out-dir results/bias_diagnostics] \
#       [--samples config/samples.tsv] [--counts-dir counts_data] \
#       [--counts-suffix .txt] [--counts-table <table.tsv|null>] \
#       [--merge-separator ,] [--fractional-policy reject] \
#       [--organism-profile-b64 <base64 json>] \
#       [--bias-diagnostics-b64 <base64 json>] [--redaction-b64 <base64 json>]
#
# Requires an explicit `bias_diagnostics:` configuration block.  Diagnostics
# are read-only with respect to default DE tables, counts and samples.
# Optional logfc_adjustment writes ONLY under
# results/bias_diagnostics/transcript_length_adjusted/ (variant
# transcript_length_adjusted, exploratory) and never mutates canonical DE
# tables/counts; p-values are never recomputed.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "plot_utils.R"))
source(file.path(root, "workflow", "scripts", "bias_diagnostics.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the bias_diagnostics step")
}
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("R package 'yaml' is required for the bias_diagnostics step")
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
cfg_yaml <- if (file.exists(config_path)) {
  tryCatch(yaml::read_yaml(config_path), error = function(e) list())
} else list()
if (!is.list(cfg_yaml)) cfg_yaml <- list()

models_cfg <- cfg_yaml$models
if (is.null(models_cfg)) models_cfg <- list()
b64_arg <- args[["bias-diagnostics-b64"]]
bd_raw <- NULL
if (!is.null(b64_arg) && nzchar(as.character(b64_arg)[1]) &&
    !(toupper(as.character(b64_arg)[1]) %in% c("NULL", "NA", "NONE"))) {
  decoded <- decode_json_b64(b64_arg)
  if (is.null(decoded)) {
    stop("--bias-diagnostics-b64 could not be decoded (base64/jsonlite required)")
  }
  if (is.list(decoded) && "bias_diagnostics" %in% names(decoded)) {
    bd_raw <- decoded$bias_diagnostics
    if (!is.null(decoded$models)) models_cfg <- decoded$models
  } else {
    bd_raw <- decoded
  }
} else if (!is.null(cfg_yaml$bias_diagnostics)) {
  bd_raw <- cfg_yaml$bias_diagnostics
} else {
  stop("`bias_diagnostics:` configuration block is required for the bias_diagnostics step")
}
if (is.null(bd_raw)) {
  stop("`bias_diagnostics:` configuration block is required for the bias_diagnostics step")
}
cfg_res <- bd_resolve_config(bd_raw)
if (!isTRUE(cfg_res$ok)) {
  stop("bias_diagnostics config validation failed: ",
       paste(cfg_res$errors, collapse = "; "), call. = FALSE)
}
cfg <- cfg_res$cfg

organism <- decode_organism_profile_b64(args[["organism-profile-b64"]])
if (is.null(organism) && is.list(cfg_yaml$organism)) organism <- cfg_yaml$organism

arg_or <- function(name, default) {
  v <- args[[name]]
  if (is.null(v) || !length(v) || !nzchar(as.character(v)[1])) return(default)
  as.character(v)[1]
}
results_dir <- arg_or(
  "results-dir",
  if (!is.null(cfg_yaml$results_dir)) as.character(cfg_yaml$results_dir)[1] else "results"
)
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) {
  normalizePath(results_dir, winslash = "/", mustWork = FALSE)
} else {
  normalizePath(file.path(root, results_dir), winslash = "/", mustWork = FALSE)
}
out_dir_arg <- args[["out-dir"]]
out_dir <- if (!is.null(out_dir_arg) && nzchar(as.character(out_dir_arg)[1])) {
  p <- as.character(out_dir_arg)[1]
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  normalizePath(p, winslash = "/", mustWork = FALSE)
} else {
  file.path(results_abs, "bias_diagnostics")
}
samples_rel <- arg_or(
  "samples",
  if (!is.null(cfg_yaml$samples)) as.character(cfg_yaml$samples)[1] else "config/samples.tsv"
)
samples_path <- if (grepl("^(/|[A-Za-z]:)", samples_rel)) {
  samples_rel
} else {
  file.path(root, samples_rel)
}
if (!file.exists(samples_path)) stop("samples file not found: ", samples_path)

counts_cfg <- if (is.list(cfg_yaml$counts)) cfg_yaml$counts else list()
counts_dir <- arg_or("counts-dir", if (!is.null(counts_cfg$dir)) as.character(counts_cfg$dir)[1] else "counts_data")
counts_suffix <- arg_or("counts-suffix", if (!is.null(counts_cfg$suffix)) as.character(counts_cfg$suffix)[1] else ".txt")
counts_table_default <- "null"
if (!is.null(counts_cfg$table)) {
  ct <- counts_cfg$table
  if (length(ct) && !is.na(ct[[1]]) && nzchar(as.character(ct[[1]]))) {
    counts_table_default <- as.character(ct[[1]])
  }
}
counts_table <- arg_or("counts-table", counts_table_default)
merge_sep_default <- if ("merge_samples_separator" %in% names(cfg_yaml)) {
  if (is.null(cfg_yaml$merge_samples_separator)) "none" else as.character(cfg_yaml$merge_samples_separator)[1]
} else ","
merge_sep <- arg_or("merge-separator", merge_sep_default)
fractional_policy <- arg_or(
  "fractional-policy",
  if (!is.null(counts_cfg$fractional_policy)) as.character(counts_cfg$fractional_policy)[1] else "reject"
)

log_msg("bias_diagnostics", sprintf(
  "Config: transcript source=%s; pseudocount=%s; n_bins=%s (%s); min_genes=%d; adjustment_enabled=%s",
  cfg$transcript_lengths$source, cfg$expression_level$pseudocount,
  cfg$binning$n_bins, cfg$binning$method, cfg$diagnostics$min_genes,
  isTRUE(cfg$logfc_adjustment$enabled)
))

# ---- read samples and validated raw counts ---------------------------------
samples <- tryCatch(
  utils::read.delim(samples_path, sep = "\t", header = TRUE, quote = "",
                    comment.char = "", colClasses = "character",
                    check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = character(0), fileEncoding = "UTF-8"),
  error = function(e) stop("cannot read samples table ", samples_path, ": ", conditionMessage(e))
)
if (ncol(samples) >= 1L) colnames(samples)[1L] <- sub("^\ufeff", "", colnames(samples)[1L])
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
samples_raw <- samples

counts <- tryCatch(
  read_counts_validated(
    samples_keep = sample_ids, root = root, counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_sep = merge_sep, fractional_policy = fractional_policy,
    context = "bias_diagnostics"
  ),
  error = function(e) stop("validated counts read failed for bias_diagnostics: ", conditionMessage(e))
)
counts_validation <- attr(counts, "counts_validation")
if (is.null(counts_validation)) {
  counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L))
}
counts_validation$merge_separator <- merge_sep
library_sizes <- colSums(counts)
excluded_samples <- character()
zero_lib <- names(library_sizes)[!is.finite(library_sizes) | library_sizes <= 0]
if (length(zero_lib)) {
  excluded_samples <- zero_lib
  counts <- counts[, setdiff(colnames(counts), zero_lib), drop = FALSE]
}
if (ncol(counts) < 2L) {
  stop("bias_diagnostics requires at least 2 samples with positive library size")
}
library_sizes <- colSums(counts)
expr_log2 <- bd_log2_cpm(counts, library_sizes, cfg$expression_level$pseudocount)

# ---- transcript lengths and deterministic bins -----------------------------
lengths_resolved <- bd_resolve_transcript_path(cfg, root, organism)
lengths_path <- lengths_resolved$path
lengths_input_hash <- bd_sha256_file(lengths_path)
lengths_raw <- tryCatch(bd_read_tsv(lengths_path), error = function(e) {
  stop("cannot read transcript length table ", lengths_path, ": ", conditionMessage(e))
})
lengths_validation <- bd_validate_length_table(
  lengths_raw, cfg$transcript_lengths$gene_column,
  cfg$transcript_lengths$length_column, cfg
)
if (!isTRUE(lengths_validation$ok)) {
  stop("transcript length validation failed: ",
       paste(lengths_validation$errors, collapse = "; "), call. = FALSE)
}
lengths_df <- lengths_validation$data
bin_info <- lengths_validation$bin_info
lengths_df$log2_transcript_length <- log2(lengths_df$transcript_length)
lengths_df$log2_transcript_length_kb <- log2(lengths_df$transcript_length / 1000)
lengths_df$length_bin <- as.integer(bin_info$bins)
lengths_df$length_bin_label <- paste0("bin", lengths_df$length_bin)
lengths_by_gene <- stats::setNames(lengths_df$transcript_length, lengths_df$gene_id)
length_kb_by_gene <- stats::setNames(lengths_df$log2_transcript_length_kb, lengths_df$gene_id)
log2_len_by_gene <- stats::setNames(lengths_df$log2_transcript_length, lengths_df$gene_id)
bin_by_gene <- stats::setNames(lengths_df$length_bin, lengths_df$gene_id)

# gene-level expression (mean log2(CPM + pseudocount) across used samples)
gene_ids_expr <- rownames(expr_log2)
mean_expr <- rowMeans(expr_log2)
mean_expr_by_gene <- stats::setNames(as.numeric(mean_expr), gene_ids_expr)

expr_idx <- match(gene_ids_expr, lengths_df$gene_id)
expr_has_len <- !is.na(expr_idx)
expression_df <- data.frame(
  gene_id = gene_ids_expr[expr_has_len],
  transcript_length = lengths_df$transcript_length[expr_idx[expr_has_len]],
  log2_transcript_length = lengths_df$log2_transcript_length[expr_idx[expr_has_len]],
  log2_transcript_length_kb = lengths_df$log2_transcript_length_kb[expr_idx[expr_has_len]],
  length_bin = lengths_df$length_bin[expr_idx[expr_has_len]],
  mean_log2_cpm = as.numeric(mean_expr[expr_has_len]),
  n_samples = rep(ncol(counts), sum(expr_has_len)),
  stringsAsFactors = FALSE
)
expression_df$expression_bin <- NA_integer_
expr_bin_info <- bd_assign_bins(
  expression_df$mean_log2_cpm,
  n_bins = cfg$binning$n_bins,
  method = cfg$binning$method,
  min_bins = cfg$diagnostics$min_bins,
  min_genes_per_bin = cfg$diagnostics$min_genes_per_bin
)
if (isTRUE(expr_bin_info$ok)) {
  expression_df$expression_bin <- as.integer(expr_bin_info$bins)
}
expression_bins_by_gene <- stats::setNames(expression_df$expression_bin, expression_df$gene_id)
expression_by_gene <- stats::setNames(expression_df$mean_log2_cpm, expression_df$gene_id)

gene_lengths_df <- lengths_df
gene_lengths_df$mean_log2_cpm <- unname(mean_expr_by_gene[gene_lengths_df$gene_id])
gene_lengths_df$expression_bin <- as.integer(
  unname(expression_bins_by_gene[gene_lengths_df$gene_id])
)
gene_lengths_df$has_expression <- !is.na(gene_lengths_df$mean_log2_cpm)

# ---- diagnostics/warnings helpers -----------------------------------------
diag_rows <- list()
warnings_list <- list()
add_diag <- function(code, severity = "info", model = NA_character_,
                     method = NA_character_, scope = "", target = "",
                     metric = "", value = NA_real_, threshold = NA_real_,
                     detail = "", as_warning = FALSE, message = NULL) {
  diag_rows[[length(diag_rows) + 1L]] <<- data.frame(
    model = as.character(model), method = as.character(method),
    code = as.character(code), severity = as.character(severity),
    scope = as.character(scope), target = as.character(target),
    metric = as.character(metric), value = as.numeric(value),
    threshold = as.numeric(threshold), detail = as.character(detail),
    stringsAsFactors = FALSE
  )
  if (isTRUE(as_warning) || identical(severity, "warning")) {
    warnings_list[[length(warnings_list) + 1L]] <<- list(
      code = as.character(code),
      severity = if (identical(severity, "warning")) "warning" else as.character(severity),
      model = as.character(model),
      method = as.character(method),
      metric = as.character(metric),
      value = if (is.finite(value)) as.numeric(value) else NULL,
      threshold = if (is.finite(threshold)) as.numeric(threshold) else NULL,
      message = if (!is.null(message)) as.character(message) else as.character(detail)
    )
  }
  invisible(NULL)
}

if (!isTRUE(expr_bin_info$ok)) {
  add_diag(
    "expression_bins_too_few", "warning", scope = "expression",
    metric = "mean_log2_cpm", detail = paste(
      "expression-level bins could not be formed with configured rules:",
      paste(expr_bin_info$errors, collapse = "; "),
      "(continuous expression associations are still reported)"
    ), as_warning = TRUE
  )
}

# ---- models and DE diagnostics --------------------------------------------
models_cfg <- if (is.list(models_cfg)) models_cfg else list()
if (!length(models_cfg) && is.list(cfg_yaml$models)) models_cfg <- cfg_yaml$models

de_candidates <- c(
  deseq2_apeglm = "de_deseq2_apeglm.tsv",
  deseq2_mle = "de_deseq2_mle.tsv",
  limma_voom = "de_limma_voom.tsv",
  limma_trend = "de_limma_trend.tsv",
  edger_ql = "de_edger_ql.tsv",
  two_sample_log2fc_only = "de_log2fc_only.tsv"
)

assoc_rows <- list()
bin_rows <- list()
model_rows <- list()
group_conf_list <- list()
group_slope_list <- list()
group_bin_list <- list()
adjusted_tables <- list()
adjustment_summary_rows <- list()
plot_jobs <- list()

length_bin_breaks <- as.numeric(bin_info$breaks)

bin_summary_rows_for <- function(df, bins, values, outcome, outcome2, significance, bin_var,
                                 lower, upper, median_val, bias_factor, model, method) {
  out <- list()
  for (b in sort(unique(as.integer(bins[is.finite(bins) & bins > 0])))) {
    idx <- is.finite(bins) & as.integer(bins) == b
    if (!any(idx)) next
    ov <- outcome[idx]
    ov_f <- ov[is.finite(ov)]
    o2 <- outcome2[idx]
    o2_f <- o2[is.finite(o2)]
    sig <- significance[idx]
    n_sig <- if (length(sig)) sum(sig %in% TRUE, na.rm = TRUE) else 0L
    out[[length(out) + 1L]] <- data.frame(
      model = model, method = method, bias_factor = bias_factor,
      bin_variable = bin_var, bin = as.integer(b),
      n_genes = sum(idx),
      lower_value = if (length(lower)) lower[b] else NA_real_,
      upper_value = if (length(upper)) upper[b] else NA_real_,
      median_value = if (length(median_val)) median_val[b] else NA_real_,
      n_finite_outcome = length(ov_f),
      mean_logfc = if (length(ov_f)) mean(ov_f) else NA_real_,
      median_logfc = if (length(ov_f)) stats::median(ov_f) else NA_real_,
      sd_logfc = if (length(ov_f) > 1L) stats::sd(ov_f) else NA_real_,
      mean_stat = if (length(o2_f)) mean(o2_f) else NA_real_,
      n_significant = as.integer(n_sig),
      frac_significant = if (sum(idx) > 0L) n_sig / sum(idx) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  out
}

for (model_idx in seq_along(models_cfg)) {
  m <- models_cfg[[model_idx]]
  if (!is.list(m)) next
  model_name <- if (!is.null(m$name)) as.character(m$name)[1] else paste0("model", model_idx)
  slug <- if (!is.null(m$slug)) as.character(m$slug)[1] else model_name
  manifest_path <- file.path(results_abs, "models", slug, "modern", "modern_de.manifest.json")
  if (!file.exists(manifest_path)) {
    add_diag(
      "de_manifest_missing", "warning", model = slug,
      scope = "model", target = manifest_path,
      detail = paste(
        "modern_de.manifest.json not found for configured model;",
        "length/expression diagnostics are still produced but DE associations",
        "and adjustment are skipped for this model"
      ), as_warning = TRUE
    )
    model_rows[[length(model_rows) + 1L]] <- data.frame(
      model = slug, model_name = model_name, method = NA_character_,
      de_file = NA_character_, status = "skipped_no_modern_de_manifest",
      n_genes_de = NA_integer_, n_with_length = NA_integer_,
      n_used = NA_integer_, logfc_column = NA_character_,
      stat_column = NA_character_, reason = "modern_de.manifest.json missing",
      stringsAsFactors = FALSE
    )
    next
  }
  manifest <- tryCatch(
    jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
    error = function(e) NULL
  )
  if (is.null(manifest)) {
    add_diag(
      "de_manifest_invalid", "warning", model = slug,
      scope = "model", target = manifest_path,
      detail = "modern_de.manifest.json could not be parsed as JSON",
      as_warning = TRUE
    )
    next
  }
  manifest_files <- as.character(unlist(manifest$files, use.names = FALSE))
  manifest_dir <- dirname(manifest_path)
  group_columns <- character()
  if (is.list(manifest$contrast) && !is.null(manifest$contrast$factor)) {
    group_columns <- c(group_columns, as.character(manifest$contrast$factor)[1])
  }
  if (!is.null(manifest$predictors)) {
    group_columns <- c(group_columns, as.character(unlist(manifest$predictors, use.names = FALSE)))
  }
  if (!is.null(manifest$design_columns)) {
    dc <- as.character(unlist(manifest$design_columns, use.names = FALSE))
    dc <- dc[!(dc %in% c("(Intercept)", ""))]
    dc <- dc[!grepl(":", dc, fixed = TRUE)]
    group_columns <- c(group_columns, dc)
  }
  if (!is.null(m$contrast) && is.list(m$contrast) && !is.null(m$contrast$factor)) {
    group_columns <- c(group_columns, as.character(m$contrast$factor)[1])
  }
  if (!is.null(m$formula) && is.character(m$formula) && length(m$formula) == 1L) {
    f <- sub("^\\s*~\\s*", "", m$formula)
    toks <- unlist(strsplit(f, "[+*:() ]+"))
    toks <- toks[nzchar(toks) & !grepl("^[0-9.]+$", toks)]
    group_columns <- c(group_columns, toks)
  }
  group_columns <- unique(group_columns[group_columns %in% colnames(samples_raw) &
                                           !(group_columns %in% c("Sample names", "File names"))])

  found_any <- FALSE
  for (method in names(de_candidates)) {
    fname <- de_candidates[[method]]
    if (!(fname %in% manifest_files)) next
    de_path <- file.path(manifest_dir, fname)
    if (!file.exists(de_path)) {
      add_diag(
        "de_file_missing", "warning", model = slug, method = method,
        scope = "model", target = de_path,
        detail = paste("DE table declared in modern_de manifest is missing:", fname),
        as_warning = TRUE
      )
      next
    }
    found_any <- TRUE
    de_raw <- tryCatch(
      if (requireNamespace("data.table", quietly = TRUE)) {
        data.table::fread(de_path, sep = "\t", data.table = FALSE, check.names = FALSE,
                          showProgress = FALSE)
      } else {
        utils::read.delim(de_path, sep = "\t", header = TRUE, quote = "",
                          check.names = FALSE, stringsAsFactors = FALSE)
      },
      error = function(e) NULL
    )
    if (is.null(de_raw) || !nrow(de_raw) || !("gene_id" %in% names(de_raw))) {
      add_diag(
        "de_table_invalid", "warning", model = slug, method = method,
        scope = "model", target = de_path,
        detail = paste("DE table missing or has no gene_id column:", fname),
        as_warning = TRUE
      )
      next
    }
    de_raw$gene_id <- as.character(de_raw$gene_id)
    cols <- bd_detect_de_columns(de_raw)
    if (is.na(cols$logfc)) {
      add_diag(
        "de_logfc_column_missing", "warning", model = slug, method = method,
        scope = "model", target = de_path,
        detail = paste("no logFC/log2FoldChange column in", fname),
        as_warning = TRUE
      )
      next
    }
    logfc <- suppressWarnings(as.numeric(de_raw[[cols$logfc]]))
    stat <- if (!is.na(cols$stat)) suppressWarnings(as.numeric(de_raw[[cols$stat]])) else rep(NA_real_, nrow(de_raw))
    pvalue <- if (!is.na(cols$pvalue)) suppressWarnings(as.numeric(de_raw[[cols$pvalue]])) else rep(NA_real_, nrow(de_raw))
    padj <- if (!is.na(cols$padj)) suppressWarnings(as.numeric(de_raw[[cols$padj]])) else rep(NA_real_, nrow(de_raw))
    gene_ids <- de_raw$gene_id
    len <- unname(lengths_by_gene[gene_ids])
    len_kb <- unname(length_kb_by_gene[gene_ids])
    log2_len <- unname(log2_len_by_gene[gene_ids])
    len_bin <- unname(bin_by_gene[gene_ids])
    expr_val <- unname(expression_by_gene[gene_ids])
    expr_bin <- unname(expression_bins_by_gene[gene_ids])
    has_len <- is.finite(len) & len > 0
    sig_flag <- is.finite(padj) & is.finite(logfc) &
      padj <= cfg$diagnostics$padj_threshold & abs(logfc) >= cfg$diagnostics$lfc_threshold

    n_finite_lfc_len <- sum(has_len & is.finite(logfc))
    model_status <- "ok"
    model_reason <- ""
    if (n_finite_lfc_len < cfg$diagnostics$min_genes) {
      model_status <- "skipped_too_few_genes"
      model_reason <- sprintf(
        "n_genes_with_length_and_logFC=%d < min_genes=%d",
        n_finite_lfc_len, cfg$diagnostics$min_genes
      )
      add_diag(
        "de_too_few_genes", "warning", model = slug, method = method,
        scope = "association", metric = "n_genes_with_length_and_logFC",
        value = n_finite_lfc_len, threshold = cfg$diagnostics$min_genes,
        detail = model_reason, as_warning = TRUE
      )
    }
    if (identical(model_status, "ok")) {
      # transcript_length vs logFC
      x_kb <- len_kb[has_len & is.finite(logfc)]
      y_lfc <- logfc[has_len & is.finite(logfc)]
      cor_s <- bd_cor_safe(x_kb, y_lfc, "spearman")
      cor_p <- bd_cor_safe(x_kb, y_lfc, "pearson")
      fit <- bd_lm_safe(x_kb, y_lfc)
      assoc_rows[[length(assoc_rows) + 1L]] <- data.frame(
        model = slug, method = method, bias_factor = "transcript_length",
        outcome = "logFC", n_genes = cor_s$n,
        logfc_column = cols$logfc, stat_column = cols$stat,
        pvalue_column = cols$pvalue, padj_column = cols$padj,
        spearman_rho = if (isTRUE(cor_s$ok)) cor_s$estimate else NA_real_,
        spearman_p = if (isTRUE(cor_s$ok)) cor_s$pvalue else NA_real_,
        pearson_r = if (isTRUE(cor_p$ok)) cor_p$estimate else NA_real_,
        pearson_p = if (isTRUE(cor_p$ok)) cor_p$pvalue else NA_real_,
        lm_slope = if (isTRUE(fit$ok)) fit$slope else NA_real_,
        lm_intercept = if (isTRUE(fit$ok)) fit$intercept else NA_real_,
        lm_r2 = if (isTRUE(fit$ok)) fit$r2 else NA_real_,
        lm_pvalue = if (isTRUE(fit$ok)) fit$pvalue else NA_real_,
        status = if (isTRUE(cor_s$ok)) "ok" else paste0("not_estimated:", cor_s$reason),
        reason = if (isTRUE(cor_s$ok)) "" else cor_s$reason,
        stringsAsFactors = FALSE
      )
      # transcript_length vs DE stat (if available/finite)
      if (any(is.finite(stat))) {
        keep_st <- has_len & is.finite(stat)
        st_s <- bd_cor_safe(len_kb[keep_st], stat[keep_st], "spearman")
        st_p <- bd_cor_safe(len_kb[keep_st], stat[keep_st], "pearson")
        st_fit <- bd_lm_safe(len_kb[keep_st], stat[keep_st])
        assoc_rows[[length(assoc_rows) + 1L]] <- data.frame(
          model = slug, method = method, bias_factor = "transcript_length",
          outcome = "DE_stat", n_genes = st_s$n,
          logfc_column = cols$logfc, stat_column = cols$stat,
          pvalue_column = cols$pvalue, padj_column = cols$padj,
          spearman_rho = if (isTRUE(st_s$ok)) st_s$estimate else NA_real_,
          spearman_p = if (isTRUE(st_s$ok)) st_s$pvalue else NA_real_,
          pearson_r = if (isTRUE(st_p$ok)) st_p$estimate else NA_real_,
          pearson_p = if (isTRUE(st_p$ok)) st_p$pvalue else NA_real_,
          lm_slope = if (isTRUE(st_fit$ok)) st_fit$slope else NA_real_,
          lm_intercept = if (isTRUE(st_fit$ok)) st_fit$intercept else NA_real_,
          lm_r2 = if (isTRUE(st_fit$ok)) st_fit$r2 else NA_real_,
          lm_pvalue = if (isTRUE(st_fit$ok)) st_fit$pvalue else NA_real_,
          status = if (isTRUE(st_s$ok)) "ok" else paste0("not_estimated:", st_s$reason),
          reason = if (isTRUE(st_s$ok)) "" else st_s$reason,
          stringsAsFactors = FALSE
        )
      } else {
        add_diag(
          "de_stat_not_available", "info", model = slug, method = method,
          scope = "association", detail = "DE stat column is absent or all NA; stat association not estimated"
        )
      }
      # expression_level vs logFC
      keep_ex <- has_len & is.finite(logfc) & is.finite(expr_val)
      ex_s <- bd_cor_safe(expr_val[keep_ex], logfc[keep_ex], "spearman")
      ex_p <- bd_cor_safe(expr_val[keep_ex], logfc[keep_ex], "pearson")
      ex_fit <- bd_lm_safe(expr_val[keep_ex], logfc[keep_ex])
      assoc_rows[[length(assoc_rows) + 1L]] <- data.frame(
        model = slug, method = method, bias_factor = "expression_level",
        outcome = "logFC", n_genes = ex_s$n,
        logfc_column = cols$logfc, stat_column = cols$stat,
        pvalue_column = cols$pvalue, padj_column = cols$padj,
        spearman_rho = if (isTRUE(ex_s$ok)) ex_s$estimate else NA_real_,
        spearman_p = if (isTRUE(ex_s$ok)) ex_s$pvalue else NA_real_,
        pearson_r = if (isTRUE(ex_p$ok)) ex_p$estimate else NA_real_,
        pearson_p = if (isTRUE(ex_p$ok)) ex_p$pvalue else NA_real_,
        lm_slope = if (isTRUE(ex_fit$ok)) ex_fit$slope else NA_real_,
        lm_intercept = if (isTRUE(ex_fit$ok)) ex_fit$intercept else NA_real_,
        lm_r2 = if (isTRUE(ex_fit$ok)) ex_fit$r2 else NA_real_,
        lm_pvalue = if (isTRUE(ex_fit$ok)) ex_fit$pvalue else NA_real_,
        status = if (isTRUE(ex_s$ok)) "ok" else paste0("not_estimated:", ex_s$reason),
        reason = if (isTRUE(ex_s$ok)) "" else ex_s$reason,
        stringsAsFactors = FALSE
      )
      if (any(is.finite(stat))) {
        keep_es <- has_len & is.finite(stat) & is.finite(expr_val)
        es_s <- bd_cor_safe(expr_val[keep_es], stat[keep_es], "spearman")
        es_p <- bd_cor_safe(expr_val[keep_es], stat[keep_es], "pearson")
        es_fit <- bd_lm_safe(expr_val[keep_es], stat[keep_es])
        assoc_rows[[length(assoc_rows) + 1L]] <- data.frame(
          model = slug, method = method, bias_factor = "expression_level",
          outcome = "DE_stat", n_genes = es_s$n,
          logfc_column = cols$logfc, stat_column = cols$stat,
          pvalue_column = cols$pvalue, padj_column = cols$padj,
          spearman_rho = if (isTRUE(es_s$ok)) es_s$estimate else NA_real_,
          spearman_p = if (isTRUE(es_s$ok)) es_s$pvalue else NA_real_,
          pearson_r = if (isTRUE(es_p$ok)) es_p$estimate else NA_real_,
          pearson_p = if (isTRUE(es_p$ok)) es_p$pvalue else NA_real_,
          lm_slope = if (isTRUE(es_fit$ok)) es_fit$slope else NA_real_,
          lm_intercept = if (isTRUE(es_fit$ok)) es_fit$intercept else NA_real_,
          lm_r2 = if (isTRUE(es_fit$ok)) es_fit$r2 else NA_real_,
          lm_pvalue = if (isTRUE(es_fit$ok)) es_fit$pvalue else NA_real_,
          status = if (isTRUE(es_s$ok)) "ok" else paste0("not_estimated:", es_s$reason),
          reason = if (isTRUE(es_s$ok)) "" else es_s$reason,
          stringsAsFactors = FALSE
        )
      }
      # warnings for detected associations
      if (isTRUE(cor_s$ok) && is.finite(cor_s$pvalue) &&
          cor_s$pvalue < cfg$diagnostics$confounding_alpha &&
          abs(cor_s$estimate) >= cfg$diagnostics$confounding_threshold) {
        add_diag(
          "bias_length_logfc_association_detected", "warning",
          model = slug, method = method, scope = "transcript_length",
          target = "logFC", metric = "spearman_rho", value = cor_s$estimate,
          threshold = cfg$diagnostics$confounding_threshold,
          detail = sprintf(
            "transcript length (log2 kb) is associated with logFC in %s/%s: Spearman rho=%s, p=%s (|rho| >= %s, p < %s)",
            slug, method, format(cor_s$estimate, digits = 4),
            format(cor_s$pvalue, digits = 4), cfg$diagnostics$confounding_threshold,
            cfg$diagnostics$confounding_alpha
          ), as_warning = TRUE
        )
      }
      if (isTRUE(ex_s$ok) && is.finite(ex_s$pvalue) &&
          ex_s$pvalue < cfg$diagnostics$confounding_alpha &&
          abs(ex_s$estimate) >= cfg$diagnostics$confounding_threshold) {
        add_diag(
          "bias_expression_logfc_association_detected", "warning",
          model = slug, method = method, scope = "expression_level",
          target = "logFC", metric = "spearman_rho", value = ex_s$estimate,
          threshold = cfg$diagnostics$confounding_threshold,
          detail = sprintf(
            "expression level is associated with logFC in %s/%s: Spearman rho=%s, p=%s",
            slug, method, format(ex_s$estimate, digits = 4),
            format(ex_s$pvalue, digits = 4)
          ), as_warning = TRUE
        )
      }
      # DE significance confounded with transcript length
      if (sum(is.finite(padj)) >= cfg$diagnostics$min_genes && sum(sig_flag) >= 2L &&
          sum(!sig_flag & is.finite(logfc) & has_len) >= 2L) {
        sig_len <- log2_len[has_len & is.finite(logfc) & sig_flag]
        nonsig_len <- log2_len[has_len & is.finite(logfc) & !sig_flag]
        wt <- tryCatch(
          suppressWarnings(stats::wilcox.test(sig_len, nonsig_len)),
          error = function(e) NULL
        )
        diff_mean <- if (length(sig_len) && length(nonsig_len)) {
          abs(mean(sig_len) - mean(nonsig_len))
        } else NA_real_
        wt_p <- if (!is.null(wt)) as.numeric(wt$p.value) else NA_real_
        if (is.finite(wt_p) && wt_p < cfg$diagnostics$confounding_alpha &&
            is.finite(diff_mean) && diff_mean >= cfg$diagnostics$confounding_threshold) {
          add_diag(
            "bias_de_significance_confounded_with_length", "warning",
            model = slug, method = method, scope = "transcript_length",
            target = "DE_significance", metric = "mean_log2_length_difference",
            value = diff_mean, threshold = cfg$diagnostics$confounding_threshold,
            detail = sprintf(
              "significant DE genes (padj<=%s and |logFC|>=%s) differ in transcript length from non-significant genes in %s/%s: Wilcoxon p=%s, |delta mean log2 length|=%s",
              cfg$diagnostics$padj_threshold, cfg$diagnostics$lfc_threshold,
              slug, method, format(wt_p, digits = 4), format(diff_mean, digits = 4)
            ), as_warning = TRUE
          )
        }
      } else {
        add_diag(
          "significance_test_not_applicable", "info", model = slug, method = method,
          scope = "transcript_length", target = "DE_significance",
          detail = "not enough finite padj/significant genes to test DE-significance vs length confounding"
        )
      }
      # bin summaries
      n_len_bins <- max(c(0L, len_bin), na.rm = TRUE)
      len_meds <- if (n_len_bins > 0L) {
        vapply(seq_len(n_len_bins), function(b) {
          vals <- log2_len[!is.na(len_bin) & len_bin == b]
          if (length(vals[is.finite(vals)])) stats::median(vals[is.finite(vals)]) else NA_real_
        }, numeric(1))
      } else numeric()
      bin_rows <- c(bin_rows, bin_summary_rows_for(
        de_raw, len_bin, len_kb, logfc, stat, sig_flag,
        "log2_transcript_length", length_bin_breaks[-length(length_bin_breaks)],
        length_bin_breaks[-1L],
        len_meds,
        "transcript_length", slug, method
      ))
      if (any(is.finite(expr_bin) & expr_bin > 0)) {
        expr_breaks <- if (isTRUE(expr_bin_info$ok)) as.numeric(expr_bin_info$breaks) else numeric()
        n_expr_bins <- max(c(0L, expr_bin), na.rm = TRUE)
        expr_meds <- vapply(seq_len(n_expr_bins), function(b) {
          vals <- expr_val[!is.na(expr_bin) & expr_bin == b]
          if (length(vals[is.finite(vals)])) stats::median(vals[is.finite(vals)]) else NA_real_
        }, numeric(1))
        bin_rows <- c(bin_rows, bin_summary_rows_for(
          de_raw, expr_bin, len_kb, logfc, stat, sig_flag,
          "mean_log2_cpm",
          if (length(expr_breaks) > 1L) expr_breaks[-length(expr_breaks)] else numeric(),
          if (length(expr_breaks) > 1L) expr_breaks[-1L] else numeric(),
          expr_meds,
          "expression_level", slug, method
        ))
      }
    }
    model_rows[[length(model_rows) + 1L]] <- data.frame(
      model = slug, model_name = model_name, method = method,
      de_file = file.path("models", slug, "modern", fname),
      status = model_status,
      n_genes_de = nrow(de_raw), n_with_length = sum(has_len),
      n_used = n_finite_lfc_len, logfc_column = cols$logfc,
      stat_column = cols$stat, reason = model_reason,
      stringsAsFactors = FALSE
   )

    # ---- optional exploratory LogFC adjustment branch ---------------------
    if (isTRUE(cfg$logfc_adjustment$enabled)) {
      keep_fit <- has_len & is.finite(logfc)
      fit <- bd_lm_safe(len_kb[keep_fit], logfc[keep_fit])
      gate <- bd_evaluate_adjustment_gate(fit, cfg)
      if (identical(cfg$logfc_adjustment$mode, "fit") && !isTRUE(gate$ok) &&
          identical(cfg$logfc_adjustment$bad_fit_policy, "error") &&
          cfg$logfc_adjustment$strength > 0) {
        stop(sprintf(
          "bias_diagnostics logfc_adjustment: poor transcript-length fit for model %s method %s (%s); set bad_fit_policy: ignore or provide forced slope/intercept",
          slug, method, gate$reason
        ), call. = FALSE)
      }
      de_tagged <- de_raw
      attr(de_tagged, "bd_logfc_col") <- cols$logfc
      attr(de_tagged, "bd_stat_col") <- cols$stat
      attr(de_tagged, "bd_pvalue_col") <- cols$pvalue
      attr(de_tagged, "bd_padj_col") <- cols$padj
      adj_tab <- bd_adjust_table(
        de_tagged, lengths_by_gene, slug, method, fname, fit, gate, cfg
      )
      rel_model_dir <- file.path("transcript_length_adjusted", "models", slug)
      rel_file <- file.path(rel_model_dir, paste0(method, "_logfc_adjusted.tsv"))
      adjusted_tables[[rel_file]] <- adj_tab
      skip_tab <- table(adj_tab$skip_reason)
      skip_txt <- paste(
        paste0(names(skip_tab), "=", as.integer(skip_tab)),
        collapse = ";"
      )
      adjustment_summary_rows[[length(adjustment_summary_rows) + 1L]] <- data.frame(
        model = slug, method = method,
        source_de_file = fname,
        branch_status = attr(adj_tab, "model_status"),
        branch_reason = attr(adj_tab, "model_reason"),
        n_genes_total = nrow(adj_tab),
        n_adjusted = as.integer(attr(adj_tab, "n_adjusted")),
        n_skipped = as.integer(attr(adj_tab, "n_skipped")),
        skip_reason_counts = skip_txt,
        fit_source = gate$source,
        fit_slope = gate$slope,
        fit_intercept = gate$intercept,
        fit_r2 = if (isTRUE(fit$ok)) fit$r2 else NA_real_,
        fit_pvalue = if (isTRUE(fit$ok)) fit$pvalue else NA_real_,
        fit_n_genes = if (isTRUE(fit$ok)) as.integer(fit$n) else 0L,
        strength = cfg$logfc_adjustment$strength,
        mode = cfg$logfc_adjustment$mode,
        bad_fit_policy = cfg$logfc_adjustment$bad_fit_policy,
        stringsAsFactors = FALSE
      )
    }
    # plotting jobs per model/method
    if (isTRUE(cfg$diagnostics$plots)) {
      keep_plot <- has_len & is.finite(logfc)
      if (sum(keep_plot) >= 3L) {
        plot_jobs[[length(plot_jobs) + 1L]] <- list(
          kind = "length_vs_logfc", model = slug, method = method,
          x = len_kb[keep_plot], y = logfc[keep_plot],
          xlab = "log2(transcript length / 1000)",
          ylab = "DE logFC",
          title = sprintf("Transcript length vs logFC (%s, %s)", slug, method),
          fit = bd_lm_safe(len_kb[keep_plot], logfc[keep_plot])
        )
      }
      keep_plot_expr <- has_len & is.finite(logfc) & is.finite(expr_val)
      if (sum(keep_plot_expr) >= 3L) {
        plot_jobs[[length(plot_jobs) + 1L]] <- list(
          kind = "expression_vs_logfc", model = slug, method = method,
          x = expr_val[keep_plot_expr], y = logfc[keep_plot_expr],
          xlab = "mean log2(CPM + pseudocount)",
          ylab = "DE logFC",
          title = sprintf("Expression level vs logFC (%s, %s)", slug, method),
          fit = bd_lm_safe(expr_val[keep_plot_expr], logfc[keep_plot_expr])
        )
      }
    }
  }
  # group-confounding diagnostics are expression-based and evaluated once per model
  if (length(group_columns)) {
    gc <- bd_group_confounding(
      expression_df, expr_log2, samples_raw, sample_ids,
      slug, group_columns, cfg
    )
    if (nrow(gc$confounding)) {
      group_conf_list[[length(group_conf_list) + 1L]] <- gc$confounding
    }
    if (nrow(gc$slopes)) {
      group_slope_list[[length(group_slope_list) + 1L]] <- gc$slopes
    }
    if (nrow(gc$bins)) {
      group_bin_list[[length(group_bin_list) + 1L]] <- gc$bins
    }
    for (i in seq_len(nrow(gc$confounding))) {
      row <- gc$confounding[i, , drop = FALSE]
      if (isTRUE(row$confounded)) {
        add_diag(
          "bias_expression_confounded_with_group", "warning",
          model = slug, method = NA_character_, scope = "biological_group",
          target = row$group_column, metric = "length_x_group_interaction",
          value = row$interaction_pvalue,
          threshold = cfg$diagnostics$confounding_alpha,
          detail = sprintf(
            paste(
              "transcript-length/expression relationship differs between",
              "biological groups of %s in %s: interaction p=%s, slope",
              "difference=%s (threshold alpha=%s, slope>=%s); group",
              "differences may be confounded with length bias"
            ),
            row$group_column, slug,
            format(row$interaction_pvalue, digits = 4),
            format(row$max_slope_difference, digits = 4),
            cfg$diagnostics$confounding_alpha,
            cfg$diagnostics$confounding_threshold
          ), as_warning = TRUE
        )
      }
    }
  }
  if (!found_any) {
    add_diag(
      "no_de_tables_found", "warning", model = slug, scope = "model",
      target = manifest_path,
      detail = "modern_de manifest declares no supported DE tables; model skipped",
      as_warning = TRUE
    )
    model_rows[[length(model_rows) + 1L]] <- data.frame(
      model = slug, model_name = model_name, method = NA_character_,
      de_file = NA_character_, status = "skipped_no_de_tables",
      n_genes_de = NA_integer_, n_with_length = NA_integer_,
      n_used = NA_integer_, logfc_column = NA_character_,
      stat_column = NA_character_, reason = "no declared supported DE tables",
      stringsAsFactors = FALSE
    )
  }
}

# global transcript length vs expression plot job
if (isTRUE(cfg$diagnostics$plots) && nrow(expression_df) >= 3L &&
    length(unique(expression_df$log2_transcript_length_kb[is.finite(expression_df$mean_log2_cpm)])) >= 2L) {
  keep_g <- is.finite(expression_df$log2_transcript_length_kb) & is.finite(expression_df$mean_log2_cpm)
  plot_jobs[[length(plot_jobs) + 1L]] <- list(
    kind = "length_vs_expression", model = NA_character_, method = NA_character_,
    x = expression_df$log2_transcript_length_kb[keep_g],
    y = expression_df$mean_log2_cpm[keep_g],
    xlab = "log2(transcript length / 1000)",
    ylab = "mean log2(CPM + pseudocount)",
    title = "Transcript length vs expression level (all used samples)",
    fit = bd_lm_safe(expression_df$log2_transcript_length_kb[keep_g],
                     expression_df$mean_log2_cpm[keep_g])
  )
}

# merge auxiliary tables
bind_or_empty <- function(lst, empty_df) {
  if (!length(lst)) return(empty_df)
  do.call(rbind, lst)
}
associations_df <- if (length(assoc_rows)) do.call(rbind, assoc_rows) else data.frame(
  model = character(), method = character(), bias_factor = character(),
  outcome = character(), n_genes = integer(), logfc_column = character(),
  stat_column = character(), pvalue_column = character(), padj_column = character(),
  spearman_rho = numeric(), spearman_p = numeric(), pearson_r = numeric(),
  pearson_p = numeric(), lm_slope = numeric(), lm_intercept = numeric(),
  lm_r2 = numeric(), lm_pvalue = numeric(), status = character(),
  reason = character(), stringsAsFactors = FALSE
)
bins_df <- if (length(bin_rows)) do.call(rbind, bin_rows) else data.frame(
  model = character(), method = character(), bias_factor = character(),
  bin_variable = character(), bin = integer(), n_genes = integer(),
  lower_value = numeric(), upper_value = numeric(), median_value = numeric(),
  n_finite_outcome = integer(), mean_logfc = numeric(), median_logfc = numeric(),
  sd_logfc = numeric(), mean_stat = numeric(), n_significant = integer(),
  frac_significant = numeric(), stringsAsFactors = FALSE
)
models_df <- if (length(model_rows)) do.call(rbind, model_rows) else data.frame(
  model = character(), model_name = character(), method = character(),
  de_file = character(), status = character(), n_genes_de = integer(),
  n_with_length = integer(), n_used = integer(), logfc_column = character(),
  stat_column = character(), reason = character(), stringsAsFactors = FALSE
)
group_conf_df <- bind_or_empty(group_conf_list, data.frame(
  model = character(), group_column = character(), n_levels = integer(),
  n_samples = integer(), n_genes = integer(), interaction_pvalue = numeric(),
  max_group_slope = numeric(), min_group_slope = numeric(),
  max_slope_difference = numeric(), confounding_alpha = numeric(),
  confounding_threshold = numeric(), confounded = logical(),
  status = character(), stringsAsFactors = FALSE
))
group_slopes_df <- bind_or_empty(group_slope_list, data.frame(
  model = character(), group_column = character(), group_level = character(),
  n_samples = integer(), n_genes = integer(), spearman_rho = numeric(),
  spearman_p = numeric(), lm_slope = numeric(), lm_intercept = numeric(),
  lm_r2 = numeric(), lm_pvalue = numeric(), stringsAsFactors = FALSE
))
group_bins_df <- bind_or_empty(group_bin_list, data.frame(
  model = character(), group_column = character(), group_level = character(),
  expression_bin = integer(), n_genes = integer(), mean_log2_cpm = numeric(),
  sd_log2_cpm = numeric(), method = character(), stringsAsFactors = FALSE
))
diagnostics_df <- bind_or_empty(diag_rows, data.frame(
  model = character(), method = character(), code = character(),
  severity = character(), scope = character(), target = character(),
  metric = character(), value = numeric(), threshold = numeric(),
  detail = character(), stringsAsFactors = FALSE
))
adjustment_summary_df <- bind_or_empty(adjustment_summary_rows, data.frame(
  model = character(), method = character(), source_de_file = character(),
  branch_status = character(), branch_reason = character(),
  n_genes_total = integer(), n_adjusted = integer(), n_skipped = integer(),
  skip_reason_counts = character(), fit_source = character(),
  fit_slope = numeric(), fit_intercept = numeric(), fit_r2 = numeric(),
  fit_pvalue = numeric(), fit_n_genes = integer(), strength = numeric(),
  mode = character(), bad_fit_policy = character(), stringsAsFactors = FALSE
))

# methods table
methods_df <- data.frame(
  topic = c(
    "input_transcript_lengths", "expression_level", "binning",
    "association_diagnostics", "confounding_warnings",
    "logfc_adjustment_formula", "logfc_adjustment_guards",
    "logfc_adjustment_policy", "pvalues", "default_outputs",
    "limitations"
  ),
  setting = c(
    paste0(cfg$transcript_lengths$source, " (gene_column=",
           cfg$transcript_lengths$gene_column, ", length_column=",
           cfg$transcript_lengths$length_column, ")"),
    sprintf("log2(CPM + %s) from validated raw counts", cfg$expression_level$pseudocount),
    sprintf("method=%s, n_bins=%d, min_bins=%d, min_genes_per_bin=%d",
            cfg$binning$method, cfg$binning$n_bins, cfg$diagnostics$min_bins,
            cfg$diagnostics$min_genes_per_bin),
    sprintf("Spearman/Pearson correlations and OLS logFC ~ %s (plus bin summaries); alpha=%s, threshold=%s",
            BD_PREDICTOR_SCALE, cfg$diagnostics$confounding_alpha,
            cfg$diagnostics$confounding_threshold),
    paste("warnings when length/expression associates with logFC/DE significance or",
          "group x length interaction suggests confounding with biological groups"),
    BD_ADJUSTMENT_FORMULA,
    sprintf("fit mode requires n>=%d, r2>=%s, p<=%s; force mode requires explicit forced_slope/forced_intercept",
            cfg$logfc_adjustment$min_fit_genes, cfg$logfc_adjustment$min_fit_r2,
            cfg$logfc_adjustment$max_fit_pvalue),
    sprintf("bad_fit_policy=%s; strength in [0,1]; strength 0 leaves logFC unchanged",
            cfg$logfc_adjustment$bad_fit_policy),
    "p-values/padj are NOT recomputed in the adjusted branch and original DE tables keep canonical p-values",
    "diagnostics never modify default DE tables, counts or samples; adjusted branch is isolated under transcript_length_adjusted/",
    "exploratory diagnostics/adjustment cannot replace experimental design, randomization or blocking; association is not causation"
  ),
  stringsAsFactors = FALSE
)

# ---- write outputs ---------------------------------------------------------
# Compute/check all outputs before touching the canonical directory.  For
# bad_fit_policy=error we have already raised before this point, preserving any
# previous valid outputs.
clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(df, rel_name) {
  path <- file.path(out_dir, rel_name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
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
  invisible(NULL)
}

gene_lengths_out <- gene_lengths_df[, c("gene_id", "transcript_length",
                                        "log2_transcript_length",
                                        "log2_transcript_length_kb",
                                        "length_bin", "length_bin_label",
                                        "mean_log2_cpm", "expression_bin",
                                        "has_expression"), drop = FALSE]
write_out(gene_lengths_out, "bias_diagnostics_gene_lengths.tsv")
write_out(expression_df, "bias_diagnostics_expression.tsv")
write_out(bins_df, "bias_diagnostics_bins.tsv")
write_out(associations_df, "bias_diagnostics_associations.tsv")
write_out(group_conf_df, "bias_diagnostics_group_confounding.tsv")
write_out(group_slopes_df, "bias_diagnostics_group_slopes.tsv")
write_out(group_bins_df, "bias_diagnostics_group_bins.tsv")
write_out(models_df, "bias_diagnostics_models.tsv")
write_out(diagnostics_df, "bias_diagnostics_diagnostics.tsv")
write_out(methods_df, "bias_diagnostics_methods.tsv")

# plots (ggplot2 existing project dependency; explicit status if unavailable)
plot_status <- "not_requested"
if (isTRUE(cfg$diagnostics$plots)) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    plot_status <- "skipped_ggplot2_unavailable"
    add_diag("plots_skipped_package_unavailable", "warning", scope = "plots",
             detail = "ggplot2 is not installed; diagnostic plots were skipped",
             as_warning = TRUE)
    # rewrite diagnostics table with appended warning
    write_out(diagnostics_df, "bias_diagnostics_diagnostics.tsv")
  } else if (length(plot_jobs)) {
    plot_status <- "ok"
    for (job in plot_jobs) {
      pdf_dev <- paste0(job$kind,
                        if (!is.na(job$model)) paste0("_", job$model, "_", job$method) else "")
      png_rel <- file.path("plots", paste0(pdf_dev, ".png"))
      pdf_rel <- file.path("plots", paste0(pdf_dev, ".pdf"))
      dfp <- data.frame(x = job$x, y = job$y)
      p <- ggplot2::ggplot(dfp, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(alpha = 0.55, size = 1.2, colour = "#2c7fb8") +
        ggplot2::labs(x = job$xlab, y = job$ylab, title = job$title) +
        ggplot2::theme_bw(base_size = 10)
      if (isTRUE(job$fit$ok)) {
        p <- p + ggplot2::geom_abline(
          intercept = job$fit$intercept, slope = job$fit$slope,
          colour = "#d95f0e", linewidth = 0.7
        ) + ggplot2::labs(
          subtitle = sprintf("OLS slope=%s, R2=%s, p=%s",
                             format(job$fit$slope, digits = 3),
                             format(job$fit$r2, digits = 3),
                             format(job$fit$pvalue, digits = 3))
        )
      }
      ok_pair <- tryCatch(
        save_plot_pair(p, file.path(out_dir, png_rel), file.path(out_dir, pdf_rel),
                       width = 7, height = 5, dpi = 150),
        error = function(e) FALSE
      )
      if (isTRUE(ok_pair)) {
        written <- unique(c(written, png_rel, pdf_rel))
      } else {
        add_diag("plot_save_failed", "warning", scope = "plots",
                 target = pdf_dev, detail = "failed to save plot pair",
                 as_warning = TRUE)
      }
    }
  }
}

# ---- adjusted branch outputs (isolated) -----------------------------------
adjusted_branch_extra <- list(
  enabled = isTRUE(cfg$logfc_adjustment$enabled),
  variant = BD_VARIANT,
  exploratory = TRUE,
  formula = BD_ADJUSTMENT_FORMULA,
  predictor_scale = BD_PREDICTOR_SCALE,
  strength = cfg$logfc_adjustment$strength,
  mode = cfg$logfc_adjustment$mode,
  bad_fit_policy = cfg$logfc_adjustment$bad_fit_policy,
  default_de_modified = FALSE,
  counts_modified = FALSE,
  pvalues_recomputed = FALSE,
  files = list(),
  status = "disabled",
  reason = NULL
)
if (isTRUE(cfg$logfc_adjustment$enabled)) {
  branch_dir <- file.path(out_dir, "transcript_length_adjusted")
  dir.create(branch_dir, recursive = TRUE, showWarnings = FALSE)
  branch_files <- character()
  if (nrow(adjustment_summary_df)) {
    write_out(adjustment_summary_df, "bias_diagnostics_adjustment_summary.tsv")
  }
  if (length(adjusted_tables)) {
    for (rel in names(adjusted_tables)) {
      write_tsv(adjusted_tables[[rel]], rel)
      written <- unique(c(written, rel))
      branch_files <- c(
        branch_files,
        sub("^transcript_length_adjusted/", "", rel)
      )
    }
  }
  overall_status <- if (!nrow(adjustment_summary_df)) {
    "skipped_no_de_tables"
  } else if (all(adjustment_summary_df$branch_status == "ok")) {
    "ok"
  } else if (any(adjustment_summary_df$branch_status == "ok")) {
    "partial"
  } else if (all(adjustment_summary_df$branch_status == "skipped_strength_zero")) {
    "skipped_strength_zero"
  } else {
    "skipped_bad_fit"
  }
  overall_reason <- if (overall_status == "skipped_no_de_tables") {
    "no supported DE tables were available for adjustment"
  } else if (overall_status == "skipped_strength_zero") {
    "strength=0 leaves every logFC unchanged"
  } else if (overall_status == "skipped_bad_fit") {
    "no model/method passed the fit guards; reasons recorded per model"
  } else if (overall_status == "partial") {
    "some model/method fits failed guards or strength was zero; see summary"
  } else NULL
  add_diag(
    "adjustment_branch_status", "info", scope = "transcript_length_adjusted",
    target = "branch_manifest.json", metric = "status",
    detail = paste0("status=", overall_status,
                    if (!is.null(overall_reason)) paste0("; ", overall_reason) else "")
  )
  branch_manifest_path <- file.path(branch_dir, "branch_manifest.json")
  write_manifest(
    branch_manifest_path,
    step = "bias_diagnostics",
    model = NULL,
    files = branch_files,
    extra = list(
      variant = BD_VARIANT,
      exploratory = TRUE,
      not_for_inference = TRUE,
      formula = BD_ADJUSTMENT_FORMULA,
      predictor_scale = BD_PREDICTOR_SCALE,
      default_de_modified = FALSE,
      counts_modified = FALSE,
      pvalues_recomputed = FALSE,
      config = cfg$logfc_adjustment,
      status = overall_status,
      reason = overall_reason,
      models = if (nrow(adjustment_summary_df)) {
        lapply(seq_len(nrow(adjustment_summary_df)), function(i) {
          as.list(adjustment_summary_df[i, , drop = FALSE])
        })
      } else list(),
      files_policy = paste(
        "Exploratory transcript-length LogFC adjustment only; original DE",
        "tables/counts are unchanged and p-values are not recomputed;",
        "adjusted tables must not replace canonical inferential DE results."
      )
    )
  )
  written <- unique(c(written, "transcript_length_adjusted/branch_manifest.json"))
  adjusted_branch_extra$files <- as.list(
    c(branch_files, "branch_manifest.json")
  )
  adjusted_branch_extra$status <- overall_status
  adjusted_branch_extra$reason <- overall_reason
  adjusted_branch_extra$path <- "transcript_length_adjusted/branch_manifest.json"
}

# rewrite diagnostics table including any warnings generated during output
diagnostics_df <- bind_or_empty(diag_rows, data.frame(
  model = character(), method = character(), code = character(),
  severity = character(), scope = character(), target = character(),
  metric = character(), value = numeric(), threshold = numeric(),
  detail = character(), stringsAsFactors = FALSE
))
write_tsv(diagnostics_df, "bias_diagnostics_diagnostics.tsv")
if (!("bias_diagnostics_diagnostics.tsv" %in% written)) {
  written <- c(written, "bias_diagnostics_diagnostics.tsv")
}
if (!("bias_diagnostics_adjustment_summary.tsv" %in% written) &&
    file.exists(file.path(out_dir, "bias_diagnostics_adjustment_summary.tsv"))) {
  written <- c(written, "bias_diagnostics_adjustment_summary.tsv")
}

# ---- manifest --------------------------------------------------------------
gene_counts <- list(
  n_gene_length_table = nrow(gene_lengths_df),
  n_expression_genes = nrow(expression_df),
  n_gene_length_bins = length(bin_info$counts),
  n_expression_bins = if (isTRUE(expr_bin_info$ok)) length(expr_bin_info$counts) else 0L,
  n_models_configured = length(models_cfg),
  n_model_de_tables = sum(!is.na(models_df$method))
)
sample_counts <- list(
  n_samples_total = length(sample_ids),
  n_samples_used = ncol(counts),
  n_samples_excluded = length(excluded_samples),
  excluded_samples = as.list(excluded_samples),
  samples_used = as.list(colnames(counts))
)
input_annotation <- list(
  source = cfg$transcript_lengths$source,
  configured_path = lengths_resolved$info$configured_path,
  resolved_path = lengths_path,
  gene_column = cfg$transcript_lengths$gene_column,
  length_column = cfg$transcript_lengths$length_column,
  sha256 = lengths_input_hash,
  n_genes_raw = nrow(lengths_raw),
  n_genes_valid = nrow(lengths_df)
)
binning_rules <- list(
  length_variable = "log2(transcript_length)",
  method = cfg$binning$method,
  n_bins_requested = cfg$binning$n_bins,
  n_bins_observed = max(0L, length(bin_info$breaks) - 1L),
  min_bins = cfg$diagnostics$min_bins,
  min_genes_per_bin = cfg$diagnostics$min_genes_per_bin,
  breaks_log2_length = as.list(as.numeric(bin_info$breaks)),
  bin_counts = as.list(as.integer(bin_info$counts)),
  expression_variable = "mean_log2_cpm",
  expression_bins_ok = isTRUE(expr_bin_info$ok),
  expression_bin_error = if (isTRUE(expr_bin_info$ok)) NULL else paste(expr_bin_info$errors, collapse = "; ")
)
status <- if (length(warnings_list)) "ok_with_warnings" else "ok"
df_to_rows <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(list())
  lapply(seq_len(nrow(df)), function(i) as.list(df[i, , drop = FALSE]))
}
manifest_extra <- list(
  status = status,
  counts_modified = FALSE,
  default_de_modified = FALSE,
  samples_modified = FALSE,
  variant = "diagnostics_only",
  exploratory_adjustment_available = isTRUE(cfg$logfc_adjustment$enabled),
  input_annotation_hash = lengths_input_hash,
  input_annotation = input_annotation,
  config = cfg,
  parameters = cfg,
  binning_rules = binning_rules,
  binning = binning_rules,
  sample_counts = sample_counts,
  gene_counts = gene_counts,
  models = df_to_rows(models_df),
  associations_file = "bias_diagnostics_associations.tsv",
  bins_file = "bias_diagnostics_bins.tsv",
  gene_lengths_file = "bias_diagnostics_gene_lengths.tsv",
  expression_file = "bias_diagnostics_expression.tsv",
  group_confounding_file = "bias_diagnostics_group_confounding.tsv",
  group_slopes_file = "bias_diagnostics_group_slopes.tsv",
  group_bins_file = "bias_diagnostics_group_bins.tsv",
  models_file = "bias_diagnostics_models.tsv",
  diagnostics_file = "bias_diagnostics_diagnostics.tsv",
  methods_file = "bias_diagnostics_methods.tsv",
  html_file = "bias_diagnostics.html",
  adjusted_summary_file = if (isTRUE(cfg$logfc_adjustment$enabled) &&
                               file.exists(file.path(out_dir, "bias_diagnostics_adjustment_summary.tsv"))) {
    "bias_diagnostics_adjustment_summary.tsv"
  } else NULL,
  adjusted_branch = adjusted_branch_extra,
  warnings = warnings_list,
  warning_count = length(warnings_list),
  diagnostics = list(
    n_rows = nrow(diagnostics_df),
    n_warnings = sum(tolower(diagnostics_df$severity) == "warning")
  ),
  methods_file_note = "bias_diagnostics_methods.tsv describes methods, thresholds, formulas and limitations",
  provenance = list(
    samples = basename(samples_path),
    samples_path = samples_rel,
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_separator = merge_sep,
    fractional_policy = fractional_policy,
    expression_scale = sprintf("log2(CPM + %s)", cfg$expression_level$pseudocount),
    pseudocount = cfg$expression_level$pseudocount,
    counts_validation = counts_validation,
    model_input_policy = "DE tables are read only when declared in results/models/<slug>/modern/modern_de.manifest.json",
    default_de_modified = FALSE,
    counts_modified = FALSE,
    samples_modified = FALSE,
    organism_code = if (is.list(organism) && !is.null(organism$code)) as.character(organism$code)[1] else NA_character_,
    software = list(
      R = as.character(getRversion()),
      data.table = if (requireNamespace("data.table", quietly = TRUE)) as.character(utils::packageVersion("data.table")) else NA_character_,
      ggplot2 = if (requireNamespace("ggplot2", quietly = TRUE)) as.character(utils::packageVersion("ggplot2")) else NA_character_,
      jsonlite = as.character(utils::packageVersion("jsonlite"))
    )
  )
)

# HTML (rendered after manifest block shape known; redacted when configured)
final_files_preview <- unique(c(written, "bias_diagnostics.html"))
html <- bd_render_html(
  cfg, manifest_extra, gene_lengths_out, expression_df, bins_df,
  associations_df, models_df, group_conf_df, diagnostics_df,
  adjustment_summary_df, warnings_list, final_files_preview, status
)
if (exists("rtrans_redaction_html", mode = "function")) {
  html <- rtrans_redaction_html(redaction_ctx, html)
}
writeLines(html, file.path(out_dir, "bias_diagnostics.html"), useBytes = TRUE)
written <- unique(c(written, "bias_diagnostics.html"))

manifest_path <- file.path(out_dir, "bias_diagnostics.manifest.json")
write_manifest(
  manifest_path, step = "bias_diagnostics", model = NULL,
  files = written, extra = manifest_extra
)

log_msg("bias_diagnostics", sprintf(
  "Done: %d genes (length table), %d genes with expression, %d DE model/method table(s), %d warning(s), adjustment=%s; out=%s",
  nrow(gene_lengths_out), nrow(expression_df), gene_counts$n_model_de_tables,
  length(warnings_list), adjusted_branch_extra$status, out_dir
))
log_msg("bias_diagnostics", sprintf("Manifest: %s | HTML: %s",
                                    manifest_path,
                                    file.path(out_dir, "bias_diagnostics.html")))
