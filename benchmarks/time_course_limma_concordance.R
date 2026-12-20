#!/usr/bin/env Rscript
# Concordance benchmark: RTrans time_course OLS (log2(CPM+1), base R) vs
# limma-trend (empirical-Bayes moderated t) on the same design matrices and
# log2(CPM+1) expression scale (issue #40).
#
# Usage:
#   Rscript benchmarks/time_course_limma_concordance.R \
#     [--root <repo-root>] [--out-dir <dir>] [--genes 1500] [--seed 20261220]
#
# Requires limma, jsonlite, yaml, base64enc and splines (production/bioc CI
# environments).  Writes (when --out-dir is given):
#   concordance_metrics.tsv, concordance_summary.json,
#   concordance_report.md.
#
# The benchmark compares every single-coefficient hypothesis/contrast on:
#   * the tiny deterministic tests/fixtures/time_course reference fixture, and
#   * a deterministic synthetic realistic dataset (2 groups x 6 subjects x
#     3 timepoints, 36 samples, thousands of genes by default) with negative
#     binomial counts and known time/group/group-by-time effects.
# Limma uses eBayes(trend=TRUE) on the same design matrix and expression scale;
# differences are expected because limma moderates residual variance across
# genes (empirical Bayes) while RTrans uses ordinary least squares per gene.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("benchmarks/time_course_limma_concordance.R", winslash = "/", mustWork = TRUE)
}
root_default <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

parse_args <- function(argv) {
  out <- list(root = root_default, `out-dir` = NULL, genes = "1500", seed = "20261220")
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (grepl("^--[^=]+=", a)) {
      key <- sub("^--([^=]+)=.*$", "\\1", a)
      out[[key]] <- sub("^--[^=]+=", "", a)
      i <- i + 1L
    } else if (grepl("^--", a)) {
      key <- sub("^--", "", a)
      if (i < length(argv) && !grepl("^--", argv[[i + 1L]])) {
        out[[key]] <- argv[[i + 1L]]
        i <- i + 2L
      } else {
        out[[key]] <- "TRUE"
        i <- i + 1L
      }
    } else {
      i <- i + 1L
    }
  }
  out
}

.args <- parse_args(commandArgs(trailingOnly = TRUE))
root <- normalizePath(as.character(.args$root), winslash = "/", mustWork = TRUE)
n_genes <- suppressWarnings(as.integer(.args$genes))
if (is.na(n_genes) || n_genes < 50L) stop("--genes must be an integer >= 50")
seed <- suppressWarnings(as.integer(.args$seed))
if (is.na(seed)) stop("--seed must be an integer")

if (!requireNamespace("limma", quietly = TRUE)) {
  stop("R package 'limma' is required for the time-course concordance benchmark")
}
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the time-course concordance benchmark")
}

source(file.path(root, "workflow", "scripts", "common.R"), local = FALSE)
source(file.path(root, "workflow", "scripts", "time_course.R"), local = FALSE)

safe_cor <- function(a, b, method = "pearson") {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3L) return(NA_real_)
  if (stats::sd(a[ok]) <= 1e-12 || stats::sd(b[ok]) <= 1e-12) return(NA_real_)
  as.numeric(stats::cor(a[ok], b[ok], method = method))
}

build_model_data <- function(samples, counts_mat, cfg) {
  meta <- tc_validate_metadata(samples, cfg)
  base_records <- Filter(function(r) isTRUE(r$included_base), meta$records)
  model_records <- Filter(function(r) isTRUE(r$included_model), meta$records)
  if (!length(base_records) || !length(model_records)) {
    stop("no valid base/model records in benchmark dataset")
  }
  base_samples <- vapply(base_records, function(r) as.character(r$sample), character(1))
  if (!all(base_samples %in% colnames(counts_mat))) {
    stop("count matrix columns do not cover valid metadata samples")
  }
  counts_base <- counts_mat[, base_samples, drop = FALSE]
  lib_sizes <- colSums(counts_base)
  if (any(!is.finite(lib_sizes)) || any(lib_sizes <= 0)) {
    stop("invalid library sizes in benchmark dataset")
  }
  expr_base <- log2(sweep(counts_base, 2, lib_sizes, "/") * 1e6 + 1)
  storage.mode(expr_base) <- "double"
  model_samples <- vapply(model_records, function(r) as.character(r$sample), character(1))
  model_idx <- match(model_samples, colnames(expr_base))
  if (anyNA(model_idx)) stop("model samples missing from expression matrix")
  expr_model <- expr_base[, model_idx, drop = FALSE]
  fit <- tc_fit_gene_models(expr_model, model_records, cfg)
  list(meta = meta, fit = fit, expr_model = expr_model,
       model_records = model_records)
}

limma_rows_for_dataset <- function(model_data, cfg) {
  specs <- tc_build_model_specs(model_data$model_records, cfg)
  expr_model <- model_data$expr_model
  rows <- list()
  for (spec in specs) {
    if (!identical(spec$status, "ok") || !length(spec$tests)) next
    single_tests <- Filter(function(t) identical(t$status, "ok") && identical(t$kind, "single"),
                           spec$tests)
    if (!length(single_tests)) next
    fit <- limma::lmFit(expr_model, design = spec$X)
    fit <- limma::eBayes(fit, trend = TRUE, robust = FALSE)
    genes <- rownames(expr_model)
    for (test in single_tests) {
      j <- test$cols[[1]]
      eff_scale <- if (is.finite(test$effect_scale)) test$effect_scale else 1
      coeff <- as.numeric(fit$coefficients[, j]) * eff_scale
      stat <- as.numeric(fit$t[, j])
      pval <- as.numeric(fit$p.value[, j])
      rows[[length(rows) + 1L]] <- data.frame(
        gene_id = genes, hypothesis = spec$hypothesis,
        contrast = test$contrast, effect_log2_limma = coeff,
        statistic_limma = stat, p_value_limma = pval,
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(rows)) {
    return(data.frame(
      gene_id = character(), hypothesis = character(), contrast = character(),
      effect_log2_limma = numeric(), statistic_limma = numeric(),
      p_value_limma = numeric(), padj_limma = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  out <- do.call(rbind, rows)
  out$padj_limma <- NA_real_
  for (hyp in unique(out$hypothesis)) {
    idx <- which(out$hypothesis == hyp & is.finite(out$p_value_limma))
    if (length(idx)) {
      out$padj_limma[idx] <- stats::p.adjust(out$p_value_limma[idx], method = cfg$padj_method)
    }
  }
  out
}

compare_rows <- function(dataset, ours, limma_df, cfg, hyp, contrast,
                         hypothesis_family = TRUE) {
  ours_sub <- ours[ours$hypothesis == hyp & ours$contrast == contrast &
                     ours$status == "ok", , drop = FALSE]
  limma_sub <- limma_df[limma_df$hypothesis == hyp & limma_df$contrast == contrast, , drop = FALSE]
  merged <- merge(
    ours_sub[, c("gene_id", "effect_log2", "statistic", "p_value", "padj")],
    limma_sub[, c("gene_id", "effect_log2_limma", "statistic_limma",
                  "p_value_limma", "padj_limma")],
    by = "gene_id"
  )
  if (!nrow(merged)) {
    return(data.frame(
      dataset = dataset, hypothesis = hyp, contrast = contrast,
      n_compared = 0L, pearson_effect = NA_real_, spearman_effect = NA_real_,
      pearson_statistic = NA_real_, spearman_statistic = NA_real_,
      median_abs_effect_diff = NA_real_, max_abs_effect_diff = NA_real_,
      direction_agreement = NA_real_, significant_ours = 0L,
      significant_limma = 0L, significant_overlap = 0L,
      jaccard_significant = NA_real_, stringsAsFactors = FALSE
    ))
  }
  ok_p <- is.finite(merged$p_value) & is.finite(merged$p_value_limma)
  ok_eff <- is.finite(merged$effect_log2) & is.finite(merged$effect_log2_limma)
  eff_diff <- abs(merged$effect_log2[ok_eff] - merged$effect_log2_limma[ok_eff])
  sig_ours <- ok_p & merged$padj <= cfg$padj_threshold
  sig_limma <- ok_p & merged$padj_limma <= cfg$padj_threshold
  overlap <- sum(sig_ours & sig_limma)
  union <- sum(sig_ours | sig_limma)
  dir_ok <- ok_eff & merged$effect_log2 != 0 & merged$effect_log2_limma != 0
  dir_agree <- if (any(dir_ok)) {
    mean(sign(merged$effect_log2[dir_ok]) == sign(merged$effect_log2_limma[dir_ok]))
  } else {
    NA_real_
  }
  data.frame(
    dataset = dataset, hypothesis = hyp, contrast = contrast,
    n_compared = as.integer(sum(ok_p)),
    pearson_effect = safe_cor(merged$effect_log2, merged$effect_log2_limma, "pearson"),
    spearman_effect = safe_cor(merged$effect_log2, merged$effect_log2_limma, "spearman"),
    pearson_statistic = safe_cor(merged$statistic, merged$statistic_limma, "pearson"),
    spearman_statistic = safe_cor(merged$statistic, merged$statistic_limma, "spearman"),
    median_abs_effect_diff = if (length(eff_diff)) stats::median(eff_diff) else NA_real_,
    max_abs_effect_diff = if (length(eff_diff)) max(eff_diff) else NA_real_,
    direction_agreement = dir_agree,
    significant_ours = as.integer(sum(sig_ours)),
    significant_limma = as.integer(sum(sig_limma)),
    significant_overlap = as.integer(overlap),
    jaccard_significant = if (union > 0L) overlap / union else NA_real_,
    stringsAsFactors = FALSE
  )
}

compare_dataset <- function(dataset, samples, counts_mat, cfg) {
  model_data <- build_model_data(samples, counts_mat, cfg)
  ours <- model_data$fit$table
  limma_df <- limma_rows_for_dataset(model_data, cfg)
  metrics <- list()
  contrasts <- unique(limma_df[, c("hypothesis", "contrast")])
  for (i in seq_len(nrow(contrasts))) {
    hyp <- as.character(contrasts$hypothesis[[i]])
    con <- as.character(contrasts$contrast[[i]])
    metrics[[length(metrics) + 1L]] <- compare_rows(
      dataset, ours, limma_df, cfg, hyp, con
    )
  }
  # Also aggregate per hypothesis across all contrasts/genes (pooled table).
  for (hyp in unique(limma_df$hypothesis)) {
    ours_h <- ours[ours$hypothesis == hyp & ours$status == "ok", , drop = FALSE]
    limma_h <- limma_df[limma_df$hypothesis == hyp, , drop = FALSE]
    temp <- compare_rows(dataset, ours, limma_df, cfg, hyp, "", hypothesis_family = TRUE)
    # compare_rows filters contrast == "" -> empty; build pooled explicitly:
    merged <- merge(
      ours_h[, c("gene_id", "contrast", "effect_log2", "statistic", "p_value", "padj")],
      limma_h[, c("gene_id", "contrast", "effect_log2_limma", "statistic_limma",
                  "p_value_limma", "padj_limma")],
      by = c("gene_id", "contrast")
    )
    if (nrow(merged)) {
      ok_p <- is.finite(merged$p_value) & is.finite(merged$p_value_limma)
      ok_eff <- is.finite(merged$effect_log2) & is.finite(merged$effect_log2_limma)
      eff_diff <- abs(merged$effect_log2[ok_eff] - merged$effect_log2_limma[ok_eff])
      sig_ours <- ok_p & merged$padj <= cfg$padj_threshold
      sig_limma <- ok_p & merged$padj_limma <= cfg$padj_threshold
      overlap <- sum(sig_ours & sig_limma)
      union <- sum(sig_ours | sig_limma)
      dir_ok <- ok_eff & merged$effect_log2 != 0 & merged$effect_log2_limma != 0
      dir_agree <- if (any(dir_ok)) {
        mean(sign(merged$effect_log2[dir_ok]) == sign(merged$effect_log2_limma[dir_ok]))
      } else NA_real_
      metrics[[length(metrics) + 1L]] <- data.frame(
        dataset = dataset, hypothesis = hyp, contrast = "(pooled)",
        n_compared = as.integer(sum(ok_p)),
        pearson_effect = safe_cor(merged$effect_log2, merged$effect_log2_limma, "pearson"),
        spearman_effect = safe_cor(merged$effect_log2, merged$effect_log2_limma, "spearman"),
        pearson_statistic = safe_cor(merged$statistic, merged$statistic_limma, "pearson"),
        spearman_statistic = safe_cor(merged$statistic, merged$statistic_limma, "spearman"),
        median_abs_effect_diff = if (length(eff_diff)) stats::median(eff_diff) else NA_real_,
        max_abs_effect_diff = if (length(eff_diff)) max(eff_diff) else NA_real_,
        direction_agreement = dir_agree,
        significant_ours = as.integer(sum(sig_ours)),
        significant_limma = as.integer(sum(sig_limma)),
        significant_overlap = as.integer(overlap),
        jaccard_significant = if (union > 0L) overlap / union else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  list(meta = model_data$meta, metrics = do.call(rbind, metrics),
       ours = model_data$fit$table, limma = limma_df)
}

read_chr_tsv <- function(path) {
  df <- utils::read.delim(path, sep = "\t", header = TRUE, quote = "",
                          comment.char = "", colClasses = "character",
                          check.names = FALSE, stringsAsFactors = FALSE,
                          na.strings = character(0), fileEncoding = "UTF-8")
  if (ncol(df) >= 1L) colnames(df)[1] <- sub("^\ufeff", "", colnames(df)[1])
  df
}

read_counts_matrix <- function(path) {
  df <- utils::read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                          stringsAsFactors = FALSE)
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- as.character(df[[1]])
  storage.mode(mat) <- "double"
  if (anyNA(mat)) stop("count matrix contains NA/NaN: ", path)
  mat
}

# ---- fixture dataset --------------------------------------------------------
fixture_dir <- file.path(root, "tests", "fixtures", "time_course")
ref_samples <- read_chr_tsv(file.path(fixture_dir, "reference_samples.tsv"))
ref_counts <- read_counts_matrix(file.path(fixture_dir, "reference_counts.tsv"))
cfg_fixture <- tc_merge_config(list(
  time_column = "time_days", time_unit = "days",
  subject_column = "subject_id", group_column = "group",
  timepoint_order = c(0, 6, 12), min_samples = 4L,
  min_samples_per_timepoint = 2L, min_replicates = 2L,
  min_timepoints = 2L, top_genes = 5L
))
fixture_res <- compare_dataset("fixture_reference_6genes_12samples",
                               ref_samples, ref_counts, cfg_fixture)

# ---- deterministic synthetic realistic dataset -----------------------------
generate_realistic <- function(n_genes, seed) {
  set.seed(seed)
  groups <- c("A", "B")
  subjects <- sprintf("S%02d", seq_len(12L))
  subj_group <- c(rep("A", 6L), rep("B", 6L))
  times <- c(0, 2, 7)
  rows <- list()
  for (s in seq_along(subjects)) {
    for (t in times) {
      rows[[length(rows) + 1L]] <- data.frame(
        "Sample names" = sprintf("%s_T%s_%s", subj_group[[s]],
                                 tc_format_number(t), subjects[[s]]),
        time_days = as.character(t),
        subject_id = subjects[[s]],
        group = subj_group[[s]],
        stringsAsFactors = FALSE, check.names = FALSE
      )
    }
  }
  samples <- do.call(rbind, rows)
  colnames(samples)[1] <- "Sample names"
  n_samples <- nrow(samples)
  sample_group <- samples$group
  sample_time <- as.numeric(samples$time_days)
  sample_subject <- samples$subject_id

  base_mu <- exp(stats::rnorm(n_genes, mean = log(140), sd = 1.05))
  size_factor <- exp(stats::rnorm(n_samples, 0, 0.18))
  disp <- exp(stats::rnorm(n_genes, mean = log(0.06), sd = 0.55))
  size_param <- 1 / pmax(disp, 0.005)
  n_time <- floor(0.20 * n_genes)
  n_group <- floor(0.10 * n_genes)
  n_gxt <- floor(0.10 * n_genes)
  n_zero <- min(25L, max(5L, floor(0.02 * n_genes)))
  time_coef <- numeric(n_genes)
  group_coef <- numeric(n_genes)
  gxt_coef <- numeric(n_genes)
  if (n_time > 0L) {
    time_coef[seq_len(n_time)] <- stats::rnorm(n_time, 0, 1.1)
  }
  if (n_group > 0L) {
    idx <- n_time + seq_len(n_group)
    group_coef[idx] <- stats::rnorm(n_group, 0, 0.8)
  }
  if (n_gxt > 0L) {
    idx <- n_time + n_group + seq_len(n_gxt)
    gxt_coef[idx] <- stats::rnorm(n_gxt, 0, 1.2)
  }
  log_mu <- matrix(NA_real_, nrow = n_genes, ncol = n_samples)
  for (i in seq_len(n_genes)) {
    tt <- sample_time / max(times)
    group_b <- as.numeric(sample_group == "B")
    log_mu[i, ] <- log(base_mu[[i]]) + log(size_factor) +
      log(2) * (time_coef[[i]] * tt +
                  group_coef[[i]] * group_b +
                  gxt_coef[[i]] * tt * group_b)
  }
  mu <- exp(log_mu)
  counts <- matrix(0, nrow = n_genes, ncol = n_samples)
  for (i in seq_len(n_genes)) {
    counts[i, ] <- stats::rnbinom(n_samples, mu = mu[i, ], size = size_param[[i]])
  }
  if (n_zero > 0L) {
    counts[seq_len(n_zero), ] <- 0L
  }
  gene_ids <- sprintf("SYN%05d", seq_len(n_genes))
  rownames(counts) <- gene_ids
  colnames(counts) <- samples[["Sample names"]]
  list(samples = samples, counts = counts)
}

realistic <- generate_realistic(n_genes, seed)
cfg_realistic <- tc_merge_config(list(
  time_column = "time_days", time_unit = "days",
  subject_column = "subject_id", group_column = "group",
  timepoint_order = c(0, 2, 7), min_samples = 6L,
  min_samples_per_timepoint = 4L, min_replicates = 4L,
  min_timepoints = 2L, top_genes = 10L
))
realistic_res <- compare_dataset(
  sprintf("synthetic_realistic_%dgenes_36samples", n_genes),
  realistic$samples, realistic$counts, cfg_realistic
)

metrics <- rbind(fixture_res$metrics, realistic_res$metrics)
rownames(metrics) <- NULL

summarise_dataset <- function(ds, res) {
  m <- res$metrics
  pooled <- m[m$contrast == "(pooled)", , drop = FALSE]
  list(
    dataset = ds,
    n_genes = length(unique(res$ours$gene_id)),
    n_samples = length(unique(res$meta$records)),
    n_limma_rows = nrow(res$limma),
    n_ours_ok_rows = sum(res$ours$status == "ok"),
    n_contrasts = length(unique(paste(m$hypothesis, m$contrast))),
    pearson_effect_min = suppressWarnings(min(m$pearson_effect, na.rm = TRUE)),
    pearson_effect_median = suppressWarnings(stats::median(m$pearson_effect, na.rm = TRUE)),
    spearman_effect_min = suppressWarnings(min(m$spearman_effect, na.rm = TRUE)),
    pearson_statistic_min = suppressWarnings(min(m$pearson_statistic, na.rm = TRUE)),
    direction_agreement_min = suppressWarnings(min(m$direction_agreement, na.rm = TRUE)),
    median_abs_effect_diff_max = suppressWarnings(max(m$median_abs_effect_diff, na.rm = TRUE)),
    significant_ours = sum(pooled$significant_ours),
    significant_limma = sum(pooled$significant_limma),
    significant_overlap = sum(pooled$significant_overlap),
    jaccard_significant_min = suppressWarnings(min(m$jaccard_significant, na.rm = TRUE))
  )
}

summary_payload <- list(
  schema_version = 1L,
  kind = "rtrans_time_course_limma_concordance",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  software = list(
    r = R.version.string,
    limma = as.character(utils::packageVersion("limma")),
    jsonlite = as.character(utils::packageVersion("jsonlite"))
  ),
  method = list(
    expression_scale = "log2(CPM + 1); library_size = sum of raw counts per sample",
    rtrans = "base R OLS per gene (tc_fit_gene_models), partial t/F tests",
    limma = "limma::lmFit + limma::eBayes(trend = TRUE, robust = FALSE) on the same design matrix and expression matrix",
    multiplicity = "BH FDR within each hypothesis family for both methods",
    note = "Effects and t-statistics should be close; p-values/FDR differ because limma moderates variance across genes (empirical Bayes) while RTrans uses per-gene OLS residual variance. Block F-tests (spline) are out of scope of this linear-trend benchmark."
  ),
  parameters = list(genes = n_genes, seed = seed),
  datasets = list(
    fixture = summarise_dataset("fixture_reference_6genes_12samples", fixture_res),
    realistic = summarise_dataset(
      sprintf("synthetic_realistic_%dgenes_36samples", n_genes), realistic_res)
  ),
  metrics = lapply(seq_len(nrow(metrics)), function(i) as.list(metrics[i, , drop = FALSE]))
)

out_dir <- .args[["out-dir"]]
if (!is.null(out_dir) && nzchar(as.character(out_dir)[1])) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tc_write_tsv(metrics, file.path(out_dir, "concordance_metrics.tsv"))
  jsonlite::write_json(summary_payload, file.path(out_dir, "concordance_summary.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  md <- c(
    "# Time-course validation: RTrans OLS vs limma-trend (issue #40)",
    "",
    sprintf("- Generated (UTC): %s", summary_payload$generated_at),
    sprintf("- R: %s; limma: %s", summary_payload$software$r, summary_payload$software$limma),
    sprintf("- Expression scale: %s", summary_payload$method$expression_scale),
    "- RTrans: base R OLS per gene on log2(CPM+1), BH FDR within hypothesis family.",
    "- Reference: limma::lmFit + limma::eBayes(trend = TRUE, robust = FALSE) on the same design matrix and expression matrix, BH FDR within hypothesis family.",
    "",
    "## Dataset summaries",
    "",
    tc_html_table(data.frame(
      dataset = c(summary_payload$datasets$fixture$dataset,
                  summary_payload$datasets$realistic$dataset),
      genes = c(summary_payload$datasets$fixture$n_genes,
                summary_payload$datasets$realistic$n_genes),
      samples = c(summary_payload$datasets$fixture$n_samples,
                  summary_payload$datasets$realistic$n_samples),
      contrasts = c(summary_payload$datasets$fixture$n_contrasts,
                    summary_payload$datasets$realistic$n_contrasts),
      pearson_effect_median = round(c(summary_payload$datasets$fixture$pearson_effect_median,
                                      summary_payload$datasets$realistic$pearson_effect_median), 4),
      pearson_effect_min = round(c(summary_payload$datasets$fixture$pearson_effect_min,
                                   summary_payload$datasets$realistic$pearson_effect_min), 4),
      direction_agreement_min = round(c(summary_payload$datasets$fixture$direction_agreement_min,
                                        summary_payload$datasets$realistic$direction_agreement_min), 4),
      stringsAsFactors = FALSE
    )),
    "",
    "## Per-contrast concordance",
    "",
    tc_html_table(metrics[, c("dataset", "hypothesis", "contrast", "n_compared",
                              "pearson_effect", "spearman_effect",
                              "pearson_statistic", "median_abs_effect_diff",
                              "direction_agreement", "significant_ours",
                              "significant_limma", "significant_overlap",
                              "jaccard_significant")]),
    "",
    "## Interpretation",
    "",
    "- Effect sizes and t-statistics are compared on matched gene/contrast rows; Pearson/Spearman correlations quantify agreement.",
    "- Significance overlap uses BH FDR <= 0.05 and is expected to differ most at small n / low counts because limma-trend borrows variance information across genes while RTrans uses per-gene OLS.",
    "- The deterministic synthetic dataset is generated with negative-binomial counts and explicit time, group and group-by-time effects; it is a reproducibility benchmark, not a biological validation dataset.",
    "- Limitations: linear trend only (spline block F-tests are not covered by the limma contrast comparison), fixed subject effects, no random/mixed models, independent errors assumed by both methods.",
    ""
  )
  writeLines(md, file.path(out_dir, "concordance_report.md"), useBytes = TRUE)
}

cat(jsonlite::toJSON(summary_payload, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"), "\n")
