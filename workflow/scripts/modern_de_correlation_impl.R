# Opt-in correlation main-test implementation (issue #88).
#
# Produces de_correlation.tsv with columns corr_r, p_value, padj, n, method
# (plus gene_id/status/symbol/biotype).  r is never labelled or stored as a
# log2 fold change.  Supports spearman, pearson, log_pearson (pseudo-count and
# main-component additive/ratio controls) and strictly validated precomputed
# correlation tables.  Missing values are handled listwise per gene; BH FDR is
# applied across genes with finite p-values.

modern_de_correlation_annotation <- function(ann, df) {
  if (!is.null(ann) && nrow(df)) {
    idx <- match(as.character(df$gene_id), ann$gene_id)
    df$symbol <- ann$symbol[idx]
    df$biotype <- ann$biotype[idx]
  }
  if (!("symbol" %in% names(df))) df$symbol <- NA_character_
  if (!("biotype" %in% names(df))) df$biotype <- NA_character_
  df
}

modern_de_correlation_table_columns <- function() {
  c("gene_id", "corr_r", "p_value", "padj", "n", "method", "status",
    "symbol", "biotype")
}

modern_de_run_correlation <- function(ctx, design_state, out_file,
                                      ann = NULL) {
  corr <- design_state$correlation
  if (is.null(corr) || !isTRUE(corr$enabled)) return(NULL)
  root <- if (!is.null(ctx$root)) ctx$root else design_state$root
  out_path <- out_file("de_correlation.tsv")

  if (!is.null(corr$precomputed)) {
    pc_path <- corr$precomputed$resolved_path
    if (is.null(pc_path) || !nzchar(pc_path)) {
      pc_path <- corr$precomputed$path
      if (!grepl("^(/|[A-Za-z]:)", pc_path)) pc_path <- file.path(root, pc_path)
    }
    pin <- corr$precomputed$sha256
    if (is.null(pin) || !nzchar(pin)) pin <- NULL
    pc_res <- modern_de_correlation_validate_precomputed(
      pc_path, method = corr$method, sha256_pin = pin, root = root
    )
    if (!is.null(corr$precomputed$source_hash) &&
        !identical(tolower(pc_res$info$sha256), tolower(corr$precomputed$source_hash))) {
      stop(paste0(
        "precomputed correlation table changed between design and DE stages: ",
        pc_path, " (design sha256=", corr$precomputed$source_hash,
        ", current=", pc_res$info$sha256, ")"
      ), call. = FALSE)
    }
    df <- pc_res$table
    p_val <- as.numeric(df$p)
    padj <- rep(NA_real_, length(p_val))
    finite_p <- is.finite(p_val) & p_val >= 0 & p_val <= 1
    if (any(finite_p)) {
      padj[finite_p] <- stats::p.adjust(p_val[finite_p], method = "BH")
    }
    out <- data.frame(
      gene_id = as.character(df$gene_id),
      corr_r = as.numeric(df$r),
      p_value = p_val,
      padj = padj,
      n = if (is.null(df$n)) rep(NA_integer_, nrow(df)) else as.integer(df$n),
      method = rep(corr$method, nrow(df)),
      status = rep("ok", nrow(df)),
      stringsAsFactors = FALSE
    )
    out <- modern_de_correlation_annotation(ann, out)
    out <- out[, modern_de_correlation_table_columns(), drop = FALSE]
    out <- out[order(is.na(out$padj), out$padj, out$gene_id), , drop = FALSE]
    data.table::fwrite(out, out_path, sep = "\t")
    info <- corr
    info$predictor_values <- NULL
    info$output_file <- "de_correlation.tsv"
    info$output_columns <- as.list(modern_de_correlation_table_columns())
    info$padj_source <- "BH recomputed from precomputed p_value column"
    info$source_type <- "precomputed"
    info$precomputed <- corr$precomputed
    info$precomputed$info <- pc_res$info
    info$precomputed$source_hash <- pc_res$info$sha256
    info$precomputed$source_hash_algorithm <- pc_res$info$sha256_algorithm
    info$precomputed$method <- corr$method
    info$precomputed$source_methods <- pc_res$info$methods
    info$table_summary <- list(
      n_genes = nrow(out),
      n_finite_r = as.integer(sum(is.finite(out$corr_r))),
      n_finite_p = as.integer(sum(is.finite(out$p_value))),
      n_finite_padj = as.integer(sum(is.finite(out$padj))),
      n_status_ok = as.integer(sum(out$status == "ok")),
      n_insufficient_n = 0L,
      n_constant_expression = 0L,
      n_constant_predictor = 0L,
      n_non_finite_statistic = 0L
    )
    info$status <- "ok"
    return(list(table = out, info = info))
  }

  predictor_values <- corr$predictor_values
  if (is.null(predictor_values) || !length(predictor_values)) {
    stop("correlation predictor values missing in design state", call. = FALSE)
  }
  cpm <- design_state$cpm_mat
  if (is.null(cpm) || !is.matrix(cpm)) {
    stop("correlation mode requires the normalized CPM matrix from modern_de design", call. = FALSE)
  }
  genes <- rownames(design_state$counts_nz)
  if (is.null(genes) || !length(genes)) {
    stop("correlation mode: tested gene universe is empty", call. = FALSE)
  }
  missing_genes <- setdiff(genes, rownames(cpm))
  if (length(missing_genes)) {
    stop(sprintf(
      "correlation mode: CPM matrix lacks %d tested gene(s) (e.g. %s)",
      length(missing_genes), paste(utils::head(missing_genes, 5L), collapse = ", ")
    ), call. = FALSE)
  }
  sample_ids <- names(predictor_values)
  if (is.null(sample_ids) || !length(sample_ids)) {
    stop("correlation mode: predictor values are not named by sample ID", call. = FALSE)
  }
  if (!all(sample_ids %in% colnames(cpm))) {
    missing_samples <- setdiff(sample_ids, colnames(cpm))
    stop(sprintf(
      "correlation mode: CPM matrix lacks sample(s) used by the model: %s",
      paste(missing_samples, collapse = ", ")
    ), call. = FALSE)
  }
  pred <- as.numeric(predictor_values[sample_ids])
  names(pred) <- sample_ids
  if (identical(corr$method, "log_pearson")) {
    lp <- corr$log_pearson
    pred_arg <- pred * lp$main_component_ratio + lp$main_component_additive
    if (any(is.finite(pred) & (!is.finite(pred_arg) | pred_arg <= 0))) {
      stop("correlation mode: log_pearson transformed predictor is non-positive/non-finite", call. = FALSE)
    }
    pred_used <- log2(pred_arg)
    names(pred_used) <- sample_ids
  } else {
    pred_used <- pred
  }
  expr <- cpm[genes, sample_ids, drop = FALSE]
  n_genes <- length(genes)
  r_val <- rep(NA_real_, n_genes)
  p_val <- rep(NA_real_, n_genes)
  n_used <- integer(n_genes)
  status <- rep("ok", n_genes)
  for (i in seq_len(n_genes)) {
    x <- as.numeric(expr[i, ])
    y <- as.numeric(pred_used)
    complete <- is.finite(x) & is.finite(y)
    n_i <- sum(complete)
    n_used[i] <- as.integer(n_i)
    if (n_i < as.integer(corr$min_n)) {
      status[i] <- "insufficient_n"
      next
    }
    xi <- x[complete]
    yi <- y[complete]
    if (length(unique(xi)) < 2L) {
      status[i] <- "constant_expression"
      next
    }
    if (length(unique(yi)) < 2L) {
      status[i] <- "constant_predictor"
      next
    }
    if (identical(corr$method, "log_pearson")) {
      xt <- log2(xi + corr$log_pearson$pseudo_count)
      if (any(!is.finite(xt))) {
        status[i] <- "invalid_log_transform"
        next
      }
      ct <- tryCatch(
        suppressWarnings(stats::cor.test(xt, yi, method = "pearson", alternative = "two.sided")),
        error = function(e) NULL
      )
    } else if (identical(corr$method, "spearman")) {
      ct <- tryCatch(
        suppressWarnings(stats::cor.test(xi, yi, method = "spearman", alternative = "two.sided")),
        error = function(e) NULL
      )
    } else {
      ct <- tryCatch(
        suppressWarnings(stats::cor.test(xi, yi, method = "pearson", alternative = "two.sided")),
        error = function(e) NULL
      )
    }
    if (is.null(ct)) {
      status[i] <- "non_finite_statistic"
      next
    }
    r <- suppressWarnings(as.numeric(ct$estimate)[1])
    pv <- suppressWarnings(as.numeric(ct$p.value)[1])
    if (!is.finite(r) || !is.finite(pv)) {
      status[i] <- "non_finite_statistic"
      next
    }
    r_val[i] <- r
    p_val[i] <- pv
  }
  padj <- rep(NA_real_, n_genes)
  finite_p <- is.finite(p_val) & p_val >= 0 & p_val <= 1
  if (any(finite_p)) {
    padj[finite_p] <- stats::p.adjust(p_val[finite_p], method = "BH")
  }
  out <- data.frame(
    gene_id = genes,
    corr_r = r_val,
    p_value = p_val,
    padj = padj,
    n = as.integer(n_used),
    method = rep(corr$method, n_genes),
    status = status,
    stringsAsFactors = FALSE
  )
  out <- modern_de_correlation_annotation(ann, out)
  out <- out[, modern_de_correlation_table_columns(), drop = FALSE]
  out <- out[order(is.na(out$padj), out$padj, out$gene_id), , drop = FALSE]
  data.table::fwrite(out, out_path, sep = "\t")

  info <- corr
  info$predictor_values <- NULL
  info$output_file <- "de_correlation.tsv"
  info$output_columns <- as.list(modern_de_correlation_table_columns())
  info$padj_source <- "BH across genes with finite p_value (stats::p.adjust method='BH')"
  info$source_type <- "computed"
  info$precomputed <- NULL
  info$tie_handling <- if (identical(corr$method, "spearman")) {
    paste0("average ranks in stats::cor.test(method='spearman'); exact AS 89 p-value ",
           "when available (no ties and n < 1290), otherwise asymptotic t approximation; ",
           "ties are not broken")
  } else {
    "not_applicable (Pearson/log-Pearson continuous correlation)"
  }
  info$table_summary <- list(
    n_genes = n_genes,
    n_finite_r = as.integer(sum(is.finite(r_val))),
    n_finite_p = as.integer(sum(is.finite(p_val))),
    n_finite_padj = as.integer(sum(is.finite(padj))),
    n_status_ok = as.integer(sum(status == "ok")),
    n_insufficient_n = as.integer(sum(status == "insufficient_n")),
    n_constant_expression = as.integer(sum(status == "constant_expression")),
    n_constant_predictor = as.integer(sum(status == "constant_predictor")),
    n_invalid_log_transform = as.integer(sum(status == "invalid_log_transform")),
    n_non_finite_statistic = as.integer(sum(status == "non_finite_statistic"))
  )
  info$status <- "ok"
  list(table = out, info = info)
}
