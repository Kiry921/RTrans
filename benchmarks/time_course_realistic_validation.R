#!/usr/bin/env Rscript
# Realistic longitudinal time-course validation for issue #58: compares RTrans
# time-course OLS (log2(CPM+1), base R) against limma-trend on the checked-in
# deterministic realistic fixture and records sensitivity diagnostics.
#
# Run on eimb2 (production env with limma/jsonlite):
#   Rscript benchmarks/time_course_realistic_validation.R \
#     --root . --out-dir docs/validation
#
# Writes time_course_realistic_{report.md,metrics.tsv,summary.json,diagnostics.tsv}.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("benchmarks/time_course_realistic_validation.R", winslash = "/", mustWork = TRUE)
}
root_default <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

parse_args <- function(argv) {
  out <- list(root = root_default, `out-dir` = NULL)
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
out_dir <- .args[["out-dir"]]

if (!requireNamespace("limma", quietly = TRUE)) {
  stop("R package 'limma' is required for the time-course realistic validation")
}
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the time-course realistic validation")
}

source(file.path(root, "workflow", "scripts", "common.R"), local = FALSE)
source(file.path(root, "workflow", "scripts", "time_course.R"), local = FALSE)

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

safe_cor <- function(a, b, method = "pearson") {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3L) return(NA_real_)
  if (stats::sd(a[ok]) <= 1e-12 || stats::sd(b[ok]) <= 1e-12) return(NA_real_)
  as.numeric(stats::cor(a[ok], b[ok], method = method))
}

prepare_dataset <- function(samples, counts_mat, cfg) {
  meta <- tc_validate_metadata(samples, cfg)
  base_records <- Filter(function(r) isTRUE(r$included_base), meta$records)
  model_records <- Filter(function(r) isTRUE(r$included_model), meta$records)
  if (!length(base_records) || !length(model_records)) {
    stop("no valid base/model records")
  }
  base_samples <- vapply(base_records, function(r) as.character(r$sample), character(1))
  if (!all(base_samples %in% colnames(counts_mat))) {
    stop("count matrix columns do not cover valid metadata samples")
  }
  counts_base <- counts_mat[, base_samples, drop = FALSE]
  lib_sizes <- colSums(counts_base)
  if (any(!is.finite(lib_sizes)) || any(lib_sizes <= 0)) stop("invalid library sizes")
  expr_base <- log2(sweep(counts_base, 2, lib_sizes, "/") * 1e6 + 1)
  storage.mode(expr_base) <- "double"
  model_samples <- vapply(model_records, function(r) as.character(r$sample), character(1))
  model_idx <- match(model_samples, colnames(expr_base))
  if (anyNA(model_idx)) stop("model samples missing from expression matrix")
  expr_model <- expr_base[, model_idx, drop = FALSE]
  fit <- tc_fit_gene_models(expr_model, model_records, cfg)
  traj <- tc_build_trajectories(expr_base, base_records, cfg)
  sens <- tc_sensitivity_diagnostics(
    meta$summary, fit$design, fit$table, cfg, meta$timepoints, traj
  )
  list(meta = meta, fit = fit, expr_model = expr_model,
       model_records = model_records, sens = sens, traj = traj)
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
      rows[[length(rows) + 1L]] <- data.frame(
        gene_id = genes, hypothesis = spec$hypothesis,
        contrast = test$contrast,
        effect_log2_limma = as.numeric(fit$coefficients[, j]) * eff_scale,
        statistic_limma = as.numeric(fit$t[, j]),
        p_value_limma = as.numeric(fit$p.value[, j]),
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(rows)) stop("no single-coefficient limma rows were produced")
  out <- do.call(rbind, rows)
  out$padj_limma <- NA_real_
  for (hyp in unique(out$hypothesis)) {
    idx <- which(out$hypothesis == hyp & is.finite(out$p_value_limma))
    if (length(idx)) {
      out$padj_limma[idx] <- stats::p.adjust(out$p_value_limma[idx], method = "BH")
    }
  }
  out
}

compare_rows <- function(dataset, ours, limma_df, cfg, hyp, contrast) {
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

compare_dataset <- function(dataset, model_data, cfg) {
  ours <- model_data$fit$table
  limma_df <- limma_rows_for_dataset(model_data, cfg)
  metrics <- list()
  contrasts <- unique(limma_df[, c("hypothesis", "contrast")])
  for (i in seq_len(nrow(contrasts))) {
    metrics[[length(metrics) + 1L]] <- compare_rows(
      dataset, ours, limma_df, cfg,
      as.character(contrasts$hypothesis[[i]]),
      as.character(contrasts$contrast[[i]])
    )
  }
  for (hyp in unique(limma_df$hypothesis)) {
    ours_h <- ours[ours$hypothesis == hyp & ours$status == "ok", , drop = FALSE]
    limma_h <- limma_df[limma_df$hypothesis == hyp, , drop = FALSE]
    merged <- merge(
      ours_h[, c("gene_id", "contrast", "effect_log2", "statistic", "p_value", "padj")],
      limma_h[, c("gene_id", "contrast", "effect_log2_limma", "statistic_limma",
                  "p_value_limma", "padj_limma")],
      by = c("gene_id", "contrast")
    )
    if (!nrow(merged)) next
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
  list(metrics = do.call(rbind, metrics), ours = ours, limma = limma_df)
}

# ---- realistic checked-in longitudinal fixture -----------------------------
fixture_dir <- file.path(root, "tests", "fixtures", "validation", "time_course")
samples <- read_chr_tsv(file.path(fixture_dir, "realistic_samples.tsv"))
counts <- read_counts_matrix(file.path(fixture_dir, "realistic_counts.tsv"))
cfg_real <- tc_merge_config(list(
  time_column = "time_days", time_unit = "days",
  subject_column = "subject_id", group_column = "group",
  timepoint_order = c(0, 3, 14), min_samples = 6L,
  min_samples_per_timepoint = 4L, min_replicates = 4L,
  min_timepoints = 2L, top_genes = 10L
))
model_data <- prepare_dataset(samples, counts, cfg_real)
dataset_id <- "realistic_fixture_200genes_24samples"
real_res <- compare_dataset(dataset_id, model_data, cfg_real)

# ---- sparse design sensitivity diagnostics (existing fixture) --------------
sparse_dir <- file.path(root, "tests", "fixtures", "time_course")
sparse_samples <- read_chr_tsv(file.path(sparse_dir, "sparse_samples.tsv"))
sparse_counts <- read_counts_matrix(file.path(sparse_dir, "sparse_counts.tsv"))
cfg_sparse <- tc_merge_config(list(
  time_column = "time_days", time_unit = "days",
  subject_column = "subject_id", group_column = "group",
  timepoint_order = c(0, 6, 12, 24), min_samples = 4L,
  min_samples_per_timepoint = 4L, min_replicates = 2L,
  min_timepoints = 2L, top_genes = 5L
))
sparse_data <- prepare_dataset(sparse_samples, sparse_counts, cfg_sparse)

diagnostics <- rbind(
  cbind(dataset = dataset_id, model_data$sens, stringsAsFactors = FALSE),
  cbind(dataset = "sparse_reference_6genes_9samples", sparse_data$sens, stringsAsFactors = FALSE)
)
rownames(diagnostics) <- NULL

metrics <- real_res$metrics
rownames(metrics) <- NULL

summarise_dataset <- function(ds, res, sens, n_samples_valid) {
  m <- res$metrics
  pooled <- m[m$contrast == "(pooled)", , drop = FALSE]
  warnings <- sens[sens$severity == "warning", , drop = FALSE]
  list(
    dataset = ds,
    n_genes = length(unique(res$ours$gene_id)),
    n_samples = as.integer(n_samples_valid),
    n_samples_valid = as.integer(n_samples_valid),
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
    jaccard_significant_min = suppressWarnings(min(m$jaccard_significant, na.rm = TRUE)),
    sensitivity_warnings = nrow(warnings),
    sensitivity_warning_codes = as.list(unique(as.character(warnings$code)))
  )
}

realistic_summary <- summarise_dataset(
  dataset_id, real_res, model_data$sens, model_data$meta$summary$n_model_valid
)
sparse_warnings <- sparse_data$sens$severity == "warning"
sparse_summary <- list(
  dataset = "sparse_reference_6genes_9samples",
  n_genes = length(unique(sparse_data$fit$table$gene_id)),
  n_model_valid = sparse_data$meta$summary$n_model_valid,
  n_observed_timepoints = sparse_data$meta$summary$n_observed_timepoints,
  n_missing_timepoints = sparse_data$meta$summary$n_missing_timepoints,
  n_sparse_timepoints = sparse_data$meta$summary$n_sparse_timepoints,
  sensitivity_warnings = sum(sparse_warnings),
  sensitivity_warning_codes = as.list(
    unique(as.character(sparse_data$sens$code[sparse_warnings]))
  ),
  inferential_support = if (any(sparse_warnings)) "exploratory_only" else "standard_caution"
)
realistic_summary$inferential_support <- if (realistic_summary$sensitivity_warnings > 0L) {
  "exploratory_only"
} else {
  "standard_caution"
}

summary_payload <- list(
  schema_version = 1L,
  kind = "rtrans_time_course_realistic_validation",
  status = "experimental_validation",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  software = list(
    r = R.version.string,
    limma = as.character(utils::packageVersion("limma")),
    jsonlite = as.character(utils::packageVersion("jsonlite"))
  ),
  method = list(
    expression_scale = "log2(CPM + 1); library_size = sum of raw counts per sample",
    rtrans = "base R OLS per gene (tc_fit_gene_models), partial t/F tests, fixed subject effects",
    limma = "limma::lmFit + limma::eBayes(trend = TRUE, robust = FALSE) on same design/expression matrix",
    multiplicity = "BH FDR within each hypothesis family for both methods",
    fixture = "tests/fixtures/validation/time_course (deterministic synthetic negative-binomial realistic longitudinal design; not biological data)",
    note = "Effect estimates are expected to agree (same OLS design); t-statistics/p-values/FDR differ because limma moderates residual variance across genes while RTrans uses per-gene OLS. Spline block F-tests, random/mixed subject models and count-aware GLM/voom are out of scope."
  ),
  dataset = realistic_summary,
  diagnostics = lapply(seq_len(nrow(diagnostics)), function(i) as.list(diagnostics[i, , drop = FALSE])),
  sparse_diagnostics_summary = sparse_summary,
  metrics = lapply(seq_len(nrow(metrics)), function(i) as.list(metrics[i, , drop = FALSE]))
)

if (!is.null(out_dir) && nzchar(as.character(out_dir)[1])) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.table(metrics, file.path(out_dir, "time_course_realistic_metrics.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  utils::write.table(diagnostics, file.path(out_dir, "time_course_realistic_diagnostics.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  jsonlite::write_json(summary_payload,
                       file.path(out_dir, "time_course_realistic_summary.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  md <- c(
    "# Time-course realistic longitudinal validation (issue #58)",
    "",
    "- Status: **experimental validation** (issue #58); time-course OLS remains",
    "  opt-in/experimental decision support, not production-validated.",
    sprintf("- Generated (UTC): %s", summary_payload$generated_at),
    sprintf("- R: %s; limma: %s",
            summary_payload$software$r, summary_payload$software$limma),
    "- Fixture: deterministic synthetic negative-binomial realistic longitudinal design (2 groups x 4 subjects x timepoints 0/3/14 days = 24 samples, 200 genes; `tests/fixtures/validation/time_course`). Not biological data.",
    "- Expression scale: log2(CPM+1) with library size = sum of validated raw counts per sample.",
    "- RTrans: base R OLS per gene, fixed subject effects, BH FDR within each hypothesis family.",
    "- Reference: limma::lmFit + limma::eBayes(trend = TRUE, robust = FALSE) on same design/expression matrix, BH FDR within each hypothesis family.",
    "",
    "## Dataset summary",
    "",
    sprintf("- Model-valid samples: %d; genes: %d; limma rows: %d; RTrans ok rows: %d; contrasts: %d.",
            realistic_summary$n_samples, realistic_summary$n_genes,
            realistic_summary$n_limma_rows, realistic_summary$n_ours_ok_rows,
            realistic_summary$n_contrasts),
    sprintf("- Effect Pearson min/median: %.4f / %.4f; Spearman min: %.4f.",
            realistic_summary$pearson_effect_min,
            realistic_summary$pearson_effect_median,
            realistic_summary$spearman_effect_min),
    sprintf("- t-statistic Pearson min: %.4f; direction agreement min: %.4f; max median |effect diff|: %.3g.",
            realistic_summary$pearson_statistic_min,
            realistic_summary$direction_agreement_min,
            realistic_summary$median_abs_effect_diff_max),
    sprintf("- Significant rows (pooled across hypotheses): RTrans %d, limma %d, overlap %d; Jaccard min: %.4f.",
            realistic_summary$significant_ours, realistic_summary$significant_limma,
            realistic_summary$significant_overlap,
            realistic_summary$jaccard_significant_min),
    sprintf("- Sensitivity diagnostics warnings: %d (%s); inferential support: %s.",
            realistic_summary$sensitivity_warnings,
            paste(unlist(realistic_summary$sensitivity_warning_codes), collapse = ", "),
            realistic_summary$inferential_support),
    "",
    "## Per-contrast concordance",
    "",
    tc_html_table(metrics[, c("hypothesis", "contrast", "n_compared",
                              "pearson_effect", "spearman_effect",
                              "pearson_statistic", "median_abs_effect_diff",
                              "direction_agreement", "significant_ours",
                              "significant_limma", "significant_overlap",
                              "jaccard_significant")]),
    "",
    "## Sensitivity diagnostics on the realistic and sparse designs",
    "",
    tc_html_table(diagnostics[, c("dataset", "code", "severity", "metric", "value",
                                  "threshold", "detail")]),
    "",
    "## Interpretation and limits",
    "",
    "- Coefficient estimates agree on matched gene/contrast rows because both methods use the same design and expression scale; the realistic fixture exercises repeated measures with fixed subject effects and multiple timepoints.",
    "- limma-trend moderates residual variance across genes (empirical Bayes), so t-statistics, p-values and significant-gene Jaccard are expected to differ, most at small n/low counts; RTrans OLS is not claimed to replace a count-aware/empirical-Bayes framework.",
    "- The clean realistic design passes sensitivity checks (`standard_caution`); the sparse reference fixture triggers explicit sensitivity warnings and `exploratory_only` support, validated in `time_course_realistic_diagnostics.tsv`.",
    "- Limitations: fixture is synthetic (realistic published-style counts/design, not a real biological/public dataset offline); linear-trend single-coefficient hypotheses only; spline block F-tests, nonlinear trajectories, random/mixed subject effects and count-aware GLM/limma-voom are outside this benchmark.",
    ""
  )
  writeLines(md, file.path(out_dir, "time_course_realistic_report.md"), useBytes = TRUE)
}

cat(jsonlite::toJSON(list(dataset = realistic_summary, sparse = sparse_summary),
                     auto_unbox = TRUE, pretty = TRUE, na = "null"), "\n")
