#!/usr/bin/env Rscript
# Robustness / design sensitivity diagnostics:
# * full limma fit on log2(CPM+1) from manifest-declared cpm_matrix.tsv;
# * exact OLS leave-one-sample-out effect/sign/t sensitivity (fast update);
# * PCA surrogate-variable sensitivity (top residual PCs added as covariates).
# Uses only existing manifest-declared files and design.rds state.

suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
  library(limma)
})

`%||%` <- function(a, b) if (is.null(a)) b else a
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  hit <- which(args == key)
  if (length(hit) == 0) return(default)
  if (hit[1] == length(args)) return(default)
  args[hit[1] + 1]
}
root <- get_arg("--root", ".")
results_dir <- get_arg("--results-dir", file.path(root, "results"))
config_path <- get_arg("--config", file.path(root, "config", "config.yaml"))
out_dir <- get_arg("--out-dir", file.path(results_dir, "robustness"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (f in list.files(out_dir, full.names = TRUE)) unlink(f, recursive = TRUE)

# Shared advanced-step manifest status schema (issue #69):
# ok / partial / empty / unavailable / error / skipped.
write_error_manifest <- function(message) {
  manifest <- list(
    schema_version = 1,
    step = "robustness",
    status = "error",
    status_detail = as.character(message),
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC"),
    files = character(0),
    file_sizes = list(),
    warnings = list(list(code = "exception", severity = "error",
                         message = as.character(message))),
    fallbacks = list(),
    n_models = 0L,
    n_rows = 0L,
    notes = list("Step raised an exception; see status_detail and warnings.")
  )
  try(write_json(manifest, file.path(out_dir, "robustness.manifest.json"),
                 auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"),
      silent = TRUE)
}
options(error = function() {
  try(write_error_manifest(geterrmessage()), silent = TRUE)
  quit(save = "no", status = 1L)
})

cfg <- tryCatch(read_yaml(config_path), error = function(e) list())
rob_opt <- cfg$robustness %||% list()
padj_cut <- as.numeric(rob_opt$padj_threshold %||% 0.05)
lfc_cut <- as.numeric(rob_opt$lfc_threshold %||% 1.0)
n_pcs <- as.integer(rob_opt$surrogate_pcs %||% 2)
if (is.na(n_pcs) || n_pcs < 0) n_pcs <- 2L
max_models <- as.integer(rob_opt$max_models %||% 0L)

all_slugs <- character(0)
plan_path <- file.path(results_dir, "analysis_plan.json")
if (file.exists(plan_path)) {
  plan <- tryCatch(fromJSON(plan_path, simplifyVector = TRUE), error = function(e) NULL)
  if (!is.null(plan) && !is.null(plan$models)) {
    if (is.data.frame(plan$models) && "slug" %in% names(plan$models)) {
      all_slugs <- as.character(plan$models$slug)
    } else if (is.list(plan$models)) {
      all_slugs <- vapply(plan$models, function(m) as.character(m$slug %||% ""), character(1))
    }
  }
}
if (length(all_slugs) == 0 || all(!nzchar(all_slugs))) {
  all_slugs <- sort(list.dirs(file.path(results_dir, "models"), recursive = FALSE, full.names = FALSE))
}
models_opt <- rob_opt$models %||% "all"
if (is.character(models_opt) && length(models_opt) == 1 && tolower(models_opt) == "all") {
  slugs <- all_slugs
} else {
  slugs <- as.character(models_opt)
  slugs <- slugs[nzchar(slugs)]
}
if (max_models > 0 && length(slugs) > max_models) slugs <- slugs[seq_len(max_models)]

genes_list <- list()
summary_rows <- list()
warnings <- list()
n_models_done <- 0L
for (slug in slugs) {
  mpath <- file.path(results_dir, "models", slug, "modern", "modern_de.manifest.json")
  if (!file.exists(mpath)) {
    warnings[[length(warnings) + 1]] <- list(code = "missing_manifest",
      message = paste0(slug, ": modern_de.manifest.json missing"))
    next
  }
  man <- tryCatch(fromJSON(mpath, simplifyVector = TRUE), error = function(e) NULL)
  if (is.null(man)) next
  model_name <- as.character(man$model %||% slug)
  files <- as.character(man$files)
  cpm_rel <- "cpm_matrix.tsv"
  if (!(cpm_rel %in% files)) {
    warnings[[length(warnings) + 1]] <- list(code = "missing_cpm",
      message = paste0(slug, ": cpm_matrix.tsv not declared in manifest"))
    next
  }
  cpm_path <- file.path(results_dir, "models", slug, "modern", cpm_rel)
  design_path <- file.path(results_dir, ".modern_de_stages", slug, "design.rds")
  if (!file.exists(cpm_path) || !file.exists(design_path)) {
    warnings[[length(warnings) + 1]] <- list(code = "missing_inputs",
      message = paste0(slug, ": cpm_matrix.tsv or design.rds missing"))
    next
  }
  design_obj <- tryCatch(readRDS(design_path), error = function(e) NULL)
  if (is.null(design_obj) || is.null(design_obj$design) || is.null(design_obj$contrast_vec)) {
    warnings[[length(warnings) + 1]] <- list(code = "invalid_design",
      message = paste0(slug, ": design state lacks design/contrast_vec"))
    next
  }
  X <- design_obj$design
  if (is.null(rownames(X))) rownames(X) <- design_obj$sample_ids
  contrast <- as.numeric(design_obj$contrast_vec)
  if (is.null(names(contrast))) names(contrast) <- colnames(X)
  cpm <- tryCatch(read.delim(cpm_path, check.names = FALSE, row.names = 1),
                  error = function(e) NULL)
  if (is.null(cpm) || ncol(cpm) < 4) {
    warnings[[length(warnings) + 1]] <- list(code = "too_few_cpm_samples",
      message = paste0(slug, ": cpm_matrix.tsv unreadable or has fewer than 4 samples"))
    next
  }
  common <- intersect(rownames(X), colnames(cpm))
  if (length(common) < max(5, ncol(X) + 2)) {
    warnings[[length(warnings) + 1]] <- list(code = "too_few_samples",
      message = paste0(slug, ": too few matched samples"))
    next
  }
  Xc <- X[common, , drop = FALSE]
  Y <- log2(as.matrix(cpm[, common, drop = FALSE]) + 1)
  storage.mode(Y) <- "double"
  # drop zero-variance genes
  keep <- apply(Y, 1, sd) > 0
  Y <- Y[keep, , drop = FALSE]
  if (nrow(Y) < 10) {
    warnings[[length(warnings) + 1]] <- list(code = "too_few_variable_genes",
      message = paste0(slug, ": fewer than 10 variable genes in cpm_matrix.tsv"))
    next
  }
  fit <- lmFit(Y, Xc)
  fit2 <- contrasts.fit(fit, contrast)
  fit2 <- eBayes(fit2)
  tt <- topTable(fit2, number = Inf, sort.by = "none")
  # exact OLS leave-one-out updates
  A <- tryCatch(solve(crossprod(Xc)), error = function(e) NULL)
  if (is.null(A)) {
    warnings[[length(warnings) + 1]] <- list(code = "singular_design",
      message = paste0(slug, ": singular design matrix"))
    next
  }
  H <- rowSums((Xc %*% A) * Xc)
  denom <- pmax(1 - H, 1e-8)
  alpha <- as.numeric(crossprod(contrast, A %*% t(Xc)))
  B <- Y %*% Xc %*% A
  E <- Y - B %*% t(Xc)
  eff <- as.numeric(B %*% contrast)
  E_scaled <- sweep(E, 2, alpha / denom, "*")
  eff_loo <- eff - E_scaled
  same <- sign(eff_loo) == sign(eff)
  sign_stab <- rowMeans(same)
  max_change <- apply(abs(eff_loo - eff), 1, max)
  RSS <- rowSums(E^2)
  df <- nrow(Xc) - ncol(Xc)
  v_full <- as.numeric(crossprod(contrast, A %*% contrast))
  pmat <- matrix(1, nrow = nrow(Y), ncol = ncol(E))
  for (i in seq_len(ncol(E))) {
    rss_i <- pmax(RSS - E[, i]^2 / denom[i], 0)
    mse_i <- rss_i / max(1, df - 1)
    v_i <- v_full + alpha[i]^2 / denom[i]
    t_i <- eff_loo[, i] / sqrt(pmax(mse_i * v_i, 1e-300))
    pmat[, i] <- 2 * pt(-abs(t_i), df = max(1, df - 1))
  }
  min_p <- apply(pmat, 1, min)
  frac_nom <- rowMeans(pmat < 0.05 & abs(eff_loo) >= lfc_cut)
  # PCA surrogate sensitivity
  pca_logFC <- rep(NA_real_, nrow(Y))
  pca_agree <- rep(NA, nrow(Y))
  pca_global <- NA_real_
  if (n_pcs > 0 && nrow(Y) > 10 && df > n_pcs) {
    top_idx <- order(apply(E, 1, var), decreasing = TRUE)
    top_idx <- head(top_idx, min(2000, nrow(Y)))
    pr <- tryCatch(prcomp(t(E[top_idx, , drop = FALSE]), center = TRUE, scale. = FALSE),
                   error = function(e) NULL)
    if (!is.null(pr)) {
      k <- min(n_pcs, ncol(pr$x), max(0, df - 1))
      if (k > 0) {
        PCs <- pr$x[, seq_len(k), drop = FALSE]
        Xp <- cbind(Xc, PCs)
        contrast_p <- c(contrast, rep(0, k))
        names(contrast_p) <- colnames(Xp)
        fit_p <- lmFit(Y, Xp)
        fit_p2 <- contrasts.fit(fit_p, contrast_p)
        fit_p2 <- eBayes(fit_p2)
        tt_p <- topTable(fit_p2, number = Inf, sort.by = "none")
        pca_logFC <- tt_p$logFC
        pca_agree <- sign(pca_logFC) == sign(eff)
        pca_global <- mean(pca_agree, na.rm = TRUE)
      }
    }
  }
  full_sig <- !is.na(tt$adj.P.Val) & tt$adj.P.Val < padj_cut & abs(tt$logFC) >= lfc_cut
  df_out <- data.frame(
    model_slug = slug,
    model_name = model_name,
    gene_id = rownames(Y),
    full_logFC = tt$logFC,
    full_padj = tt$adj.P.Val,
    full_significant = full_sig,
    loo_sign_stability = sign_stab,
    loo_max_abs_logFC_change = max_change,
    loo_min_pvalue = min_p,
    loo_fraction_nominal_sig = frac_nom,
    pca_surrogate_logFC = pca_logFC,
    pca_sign_agree = pca_agree,
    stringsAsFactors = FALSE
  )
  # keep significant genes plus unstable/non-agreeing genes (compact)
  keep_out <- df_out$full_significant |
    (!is.na(df_out$loo_sign_stability) & df_out$loo_sign_stability < 0.95) |
    (!is.na(df_out$pca_sign_agree) & !df_out$pca_sign_agree)
  genes_list[[length(genes_list) + 1]] <- df_out[keep_out, , drop = FALSE]
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    model_slug = slug,
    model_name = model_name,
    n_samples = length(common),
    n_genes_tested = nrow(Y),
    n_full_significant = sum(full_sig),
    median_loo_sign_stability = median(sign_stab, na.rm = TRUE),
    fraction_sign_stable_ge_0.95 = mean(sign_stab >= 0.95, na.rm = TRUE),
    median_loo_max_abs_change = median(max_change, na.rm = TRUE),
    pca_sign_agreement = pca_global,
    n_pcs = n_pcs,
    stringsAsFactors = FALSE
  )
  n_models_done <- n_models_done + 1L
}

cols <- c("model_slug", "model_name", "gene_id", "full_logFC", "full_padj",
          "full_significant", "loo_sign_stability", "loo_max_abs_logFC_change",
          "loo_min_pvalue", "loo_fraction_nominal_sig", "pca_surrogate_logFC",
          "pca_sign_agree")
genes_df <- if (length(genes_list)) do.call(rbind, genes_list) else {
  d <- as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
  d
}
genes_path <- file.path(out_dir, "robustness_genes.tsv.gz")
con <- gzfile(genes_path, "wt")
write.table(genes_df[, cols, drop = FALSE], con, sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
close(con)
summary_df <- if (length(summary_rows)) do.call(rbind, summary_rows) else data.frame(
  model_slug = character(), model_name = character(), n_samples = integer(),
  n_genes_tested = integer(), n_full_significant = integer(),
  median_loo_sign_stability = numeric(), fraction_sign_stable_ge_0.95 = numeric(),
  median_loo_max_abs_change = numeric(), pca_sign_agreement = numeric(),
  n_pcs = integer(), stringsAsFactors = FALSE)
summary_path <- file.path(out_dir, "robustness_summary.tsv")
write.table(summary_df, summary_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
files <- c(basename(genes_path), basename(summary_path))
file_sizes <- setNames(as.list(as.numeric(file.info(file.path(out_dir, files))$size)), files)
warning_level_codes <- unique(vapply(
  Filter(function(w) !identical(tolower(as.character(w$severity %||% "warning")), "info"), warnings),
  function(w) as.character(w$code %||% "warning"), character(1)))
status <- "ok"
status_detail <- "ok"
if (length(slugs) == 0L) {
  status <- "skipped"
  status_detail <- "no models selected"
} else if (n_models_done == 0L) {
  if (length(warning_level_codes) > 0L) {
    status <- "unavailable"
    status_detail <- paste0("no model processed: ", paste(warning_level_codes, collapse = ", "))
  } else {
    status <- "empty"
    status_detail <- "no model inputs processed"
  }
} else if (nrow(genes_df) == 0L) {
  status <- "empty"
  status_detail <- "no genes passed robustness output filters"
} else if (length(warning_level_codes) > 0L) {
  status <- "partial"
  status_detail <- paste0("warnings: ", paste(warning_level_codes, collapse = ", "))
}
manifest <- list(
  schema_version = 1,
  step = "robustness",
  status = status,
  status_detail = status_detail,
  created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC"),
  files = files,
  file_sizes = file_sizes,
  warnings = warnings,
  fallbacks = list(),
  n_models = n_models_done,
  n_rows = nrow(genes_df),
  options = list(models = as.list(slugs), padj_threshold = padj_cut,
                 lfc_threshold = lfc_cut, surrogate_pcs = n_pcs,
                 max_models = max_models),
  notes = list(
    "Leave-one-sample-out effects use exact OLS update formulas on log2(CPM+1); p-values are nominal t-test approximations, not limma eBayes p-values.",
    "PCA surrogate sensitivity adds top residual-expression PCs as covariates to the limma design.",
    "This is an explicit sensitivity diagnostic, not a replacement for RUVSeq/SVA or experimental validation."
  )
)
write_json(manifest, file.path(out_dir, "robustness.manifest.json"),
           auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
cat(sprintf("robustness: models=%d rows=%d warnings=%d\n", n_models_done, nrow(genes_df), length(warnings)))
