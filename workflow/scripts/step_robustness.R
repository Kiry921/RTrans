#!/usr/bin/env Rscript
# Robustness / design sensitivity diagnostics:
# * full limma fit on log2(CPM+1) from manifest-declared cpm_matrix.tsv;
# * exact OLS leave-one-sample-out effect/sign/t sensitivity (fast update);
# * PCA surrogate-variable sensitivity (top residual PCs added as covariates);
# * opt-in edgeR QL full fit + leave-one-sample-out sign stability
#   (robustness.edger_ql_loo);
# * opt-in limma/edgeR voom quality/sample-weight sensitivity path
#   (robustness.voom_sample_weights);
# * opt-in correlated-block (duplicateCorrelation) sensitivity for paired /
#   repeated designs alongside fixed subject effects
#   (robustness.correlated_subject_sensitivity).
# Uses only existing manifest-declared files and design.rds state.  Defaults
# preserve the original OLS/PCA diagnostics; all opt-in paths are explicit and
# record skipped/guarded/error states rather than silently substituting values.

suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
  library(limma)
})

`%||%` <- function(a, b) if (is.null(a)) b else a
opt_bool <- function(x, default = FALSE) {
  if (is.null(x)) return(isTRUE(default))
  if (is.logical(x) && length(x)) return(isTRUE(x[1]))
  v <- tolower(trimws(as.character(x)[1]))
  if (is.na(v) || !nzchar(v)) return(isTRUE(default))
  v %in% c("true", "t", "yes", "y", "1")
}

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
edger_ql_loo_opt <- opt_bool(rob_opt$edger_ql_loo, FALSE)
edger_ql_max_loo_samples <- as.integer(rob_opt$edger_ql_max_loo_samples %||% 24L)
if (is.na(edger_ql_max_loo_samples) || edger_ql_max_loo_samples < 4L) {
  edger_ql_max_loo_samples <- 24L
}
voom_sample_weights_opt <- opt_bool(rob_opt$voom_sample_weights, FALSE)
correlated_subject_opt <- opt_bool(rob_opt$correlated_subject_sensitivity, FALSE)
paired_correlated_min_subjects <- as.integer(rob_opt$paired_correlated_min_subjects %||% 3L)
if (is.na(paired_correlated_min_subjects) || paired_correlated_min_subjects < 2L) {
  paired_correlated_min_subjects <- 3L
}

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

# ---------------------------------------------------------------------------
# Opt-in sensitivity helpers
# ---------------------------------------------------------------------------
rob_align_counts <- function(design_obj, samples, target_genes) {
  counts <- design_obj$counts_nz
  if (is.null(counts)) counts <- design_obj$counts_mat
  if (is.null(counts) || !(is.matrix(counts) || is.data.frame(counts))) return(NULL)
  counts <- as.matrix(counts)
  storage.mode(counts) <- "double"
  if (is.null(rownames(counts)) || is.null(colnames(counts))) return(NULL)
  if (!all(samples %in% colnames(counts))) return(NULL)
  genes <- intersect(target_genes, rownames(counts))
  if (length(genes) < 2L) return(NULL)
  out <- counts[genes, samples, drop = FALSE]
  if (any(!is.finite(out)) || any(out < 0)) return(NULL)
  list(counts = out, genes = genes)
}

rob_edger_ql_fit <- function(counts, design, contrast) {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    return(list(ok = FALSE, status = "unavailable_package",
                reason = "R package edgeR is not installed"))
  }
  cv <- as.numeric(contrast[colnames(design)])
  if (length(cv) != ncol(design) || anyNA(cv) || any(!is.finite(cv))) {
    return(list(ok = FALSE, status = "invalid_contrast",
                reason = "contrast vector cannot be aligned to design columns"))
  }
  norm_fallback <- FALSE
  norm_reason <- ""
  norm_fn <- "edgeR::normLibSizes"
  res <- tryCatch({
    dge <- edgeR::DGEList(counts = counts)
    if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
      dge <- edgeR::normLibSizes(dge, method = "TMM")
    } else {
      norm_fn <- "edgeR::calcNormFactors"
      norm_fallback <- TRUE
      norm_reason <- "edgeR::normLibSizes is not exported; explicit calcNormFactors(method='TMM') compatibility fallback"
      dge <- edgeR::calcNormFactors(dge, method = "TMM")
    }
    dge <- edgeR::estimateDisp(dge, design, robust = TRUE)
    qlfit <- edgeR::glmQLFit(dge, design, robust = TRUE, legacy = FALSE)
    qlftest <- edgeR::glmQLFTest(qlfit, contrast = cv)
    tt <- edgeR::topTags(qlftest, n = Inf, adjust.method = "BH", sort.by = "none")$table
    req <- c("logFC", "logCPM", "F", "PValue", "FDR")
    miss <- setdiff(req, colnames(tt))
    if (length(miss)) {
      stop("edgeR topTags output lacks columns: ", paste(miss, collapse = ", "))
    }
    tt <- tt[rownames(counts), , drop = FALSE]
    data.frame(
      gene_id = rownames(counts),
      logFC = as.numeric(tt$logFC),
      logCPM = as.numeric(tt$logCPM),
      F = as.numeric(tt$F),
      pvalue = as.numeric(tt$PValue),
      padj = as.numeric(tt$FDR),
      stringsAsFactors = FALSE
    )
  }, error = function(e) e)
  if (inherits(res, "error")) {
    return(list(ok = FALSE, status = "fit_error", reason = conditionMessage(res)))
  }
  list(
    ok = TRUE, status = "ok", table = res, reason = "",
    edgeR_version = as.character(utils::packageVersion("edgeR")),
    normalization = norm_fn, norm_fallback = norm_fallback,
    norm_fallback_reason = norm_reason
  )
}

genes_list <- list()
summary_rows <- list()
sensitivity_manifest <- list()
warnings <- list()
add_warning <- function(code, message, severity = "warning") {
  warnings[[length(warnings) + 1]] <<- list(code = code, severity = severity, message = message)
}
n_models_done <- 0L
for (slug in slugs) {
  mpath <- file.path(results_dir, "models", slug, "modern", "modern_de.manifest.json")
  if (!file.exists(mpath)) {
    add_warning("missing_manifest", paste0(slug, ": modern_de.manifest.json missing"))
    next
  }
  man <- tryCatch(fromJSON(mpath, simplifyVector = TRUE), error = function(e) NULL)
  if (is.null(man)) next
  model_name <- as.character(man$model %||% slug)
  files <- as.character(man$files)
  cpm_rel <- "cpm_matrix.tsv"
  if (!(cpm_rel %in% files)) {
    add_warning("missing_cpm", paste0(slug, ": cpm_matrix.tsv not declared in manifest"))
    next
  }
  cpm_path <- file.path(results_dir, "models", slug, "modern", cpm_rel)
  design_path <- file.path(results_dir, ".modern_de_stages", slug, "design.rds")
  if (!file.exists(cpm_path) || !file.exists(design_path)) {
    add_warning("missing_inputs", paste0(slug, ": cpm_matrix.tsv or design.rds missing"))
    next
  }
  design_obj <- tryCatch(readRDS(design_path), error = function(e) NULL)
  if (is.null(design_obj) || is.null(design_obj$design) || is.null(design_obj$contrast_vec)) {
    add_warning("invalid_design", paste0(slug, ": design state lacks design/contrast_vec"))
    next
  }
  X <- design_obj$design
  if (is.null(rownames(X))) rownames(X) <- design_obj$sample_ids
  contrast <- as.numeric(design_obj$contrast_vec)
  if (is.null(names(contrast))) names(contrast) <- colnames(X)
  cpm <- tryCatch(read.delim(cpm_path, check.names = FALSE, row.names = 1),
                  error = function(e) NULL)
  if (is.null(cpm) || ncol(cpm) < 4) {
    add_warning("too_few_cpm_samples", paste0(slug, ": cpm_matrix.tsv unreadable or has fewer than 4 samples"))
    next
  }
  common <- intersect(rownames(X), colnames(cpm))
  if (length(common) < max(5, ncol(X) + 2)) {
    add_warning("too_few_samples", paste0(slug, ": too few matched samples"))
    next
  }
  Xc <- X[common, , drop = FALSE]
  Y <- log2(as.matrix(cpm[, common, drop = FALSE]) + 1)
  storage.mode(Y) <- "double"
  # drop zero-variance genes
  keep <- apply(Y, 1, sd) > 0
  Y <- Y[keep, , drop = FALSE]
  if (nrow(Y) < 10) {
    add_warning("too_few_variable_genes", paste0(slug, ": fewer than 10 variable genes in cpm_matrix.tsv"))
    next
  }
  fit <- lmFit(Y, Xc)
  fit2 <- contrasts.fit(fit, contrast)
  fit2 <- eBayes(fit2)
  tt <- topTable(fit2, number = Inf, sort.by = "none")
  # exact OLS leave-one-out updates
  A <- tryCatch(solve(crossprod(Xc)), error = function(e) NULL)
  if (is.null(A)) {
    add_warning("singular_design", paste0(slug, ": singular design matrix"))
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

  # -------------------------------------------------------------------------
  # 1) edgeR QL full fit + leave-one-sample-out sign stability (opt-in)
  # -------------------------------------------------------------------------
  edger_status <- if (edger_ql_loo_opt) "requested" else "disabled"
  edger_reason <- if (edger_ql_loo_opt) "" else "opt-in robustness.edger_ql_loo=false"
  edger_loo_status <- if (edger_ql_loo_opt) "not_computed" else "disabled"
  edger_loo_failed <- 0L
  edger_full_lfc <- rep(NA_real_, nrow(Y))
  edger_full_padj <- rep(NA_real_, nrow(Y))
  edger_full_sig <- rep(NA, nrow(Y))
  edger_full_F <- rep(NA_real_, nrow(Y))
  edger_full_logCPM <- rep(NA_real_, nrow(Y))
  edger_loo_stab <- rep(NA_real_, nrow(Y))
  edger_loo_maxchange <- rep(NA_real_, nrow(Y))
  edger_n_sig <- NA_integer_
  edger_median_loo_stab <- NA_real_
  edger_median_loo_change <- NA_real_
  edger_version <- NA_character_
  edger_norm <- NA_character_
  if (isTRUE(edger_ql_loo_opt)) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
      edger_status <- "unavailable_package"
      edger_reason <- "R package edgeR is not installed; OLS/limma path preserved"
      edger_loo_status <- "unavailable_package"
      add_warning("edger_ql_unavailable_package", paste0(slug, ": ", edger_reason))
    } else {
      al <- rob_align_counts(design_obj, common, rownames(Y))
      if (is.null(al)) {
        edger_status <- "skipped_no_counts"
        edger_reason <- "raw counts (design state counts_nz/counts_mat) unavailable or incompatible with cpm_matrix samples/genes"
        edger_loo_status <- "skipped_no_counts"
        add_warning("edger_ql_missing_counts", paste0(slug, ": ", edger_reason))
      } else {
        fit_e <- rob_edger_ql_fit(al$counts, Xc, contrast)
        if (!isTRUE(fit_e$ok)) {
          edger_status <- fit_e$status
          edger_reason <- fit_e$reason
          edger_loo_status <- fit_e$status
          add_warning("edger_ql_fit", paste0(slug, ": edgeR QL fit failed (", edger_status, "): ", edger_reason))
        } else {
          edger_status <- "ok"
          edger_version <- fit_e$edgeR_version
          edger_norm <- fit_e$normalization
          if (isTRUE(fit_e$norm_fallback)) {
            add_warning("edger_ql_normalization_fallback", paste0(slug, ": ", fit_e$norm_fallback_reason), severity = "info")
          }
          et <- fit_e$table
          idx <- match(rownames(Y), et$gene_id)
          lfc_e <- et$logFC[idx]
          padj_e <- et$padj[idx]
          sig_e <- is.finite(lfc_e) & is.finite(padj_e) &
            padj_e < padj_cut & abs(lfc_e) >= lfc_cut
          edger_full_lfc[] <- lfc_e
          edger_full_padj[] <- padj_e
          edger_full_sig[] <- sig_e
          edger_full_F[] <- et$F[idx]
          edger_full_logCPM[] <- et$logCPM[idx]
          edger_n_sig <- as.integer(sum(sig_e, na.rm = TRUE))
          if (nrow(Xc) > edger_ql_max_loo_samples) {
            edger_loo_status <- "skipped_sample_guard"
            add_warning(
              "edger_ql_loo_skipped_sample_guard",
              sprintf("%s: n_samples=%d > edger_ql_max_loo_samples=%d; edgeR QL full fit kept, LOO skipped",
                      slug, nrow(Xc), edger_ql_max_loo_samples),
              severity = "info"
            )
          } else if (nrow(Xc) < 3L) {
            edger_loo_status <- "skipped_too_few_samples"
          } else {
            same_count <- rep(0L, nrow(Y))
            total_count <- rep(0L, nrow(Y))
            max_abs <- rep(0, nrow(Y))
            for (i in seq_len(nrow(Xc))) {
              Xi <- Xc[-i, , drop = FALSE]
              if (qr(Xi)$rank < ncol(Xi) || (nrow(Xi) - ncol(Xi)) < 1L) {
                edger_loo_failed <- edger_loo_failed + 1L
                next
              }
              ci <- al$counts[, -i, drop = FALSE]
              fi <- tryCatch(rob_edger_ql_fit(ci, Xi, contrast), error = function(e) list(ok = FALSE))
              if (!isTRUE(fi$ok)) {
                edger_loo_failed <- edger_loo_failed + 1L
                next
              }
              ti <- fi$table
              idx_i <- match(rownames(Y), ti$gene_id)
              lfc_i <- ti$logFC[idx_i]
              finite <- is.finite(lfc_i) & is.finite(lfc_e)
              same_count[finite] <- same_count[finite] + (sign(lfc_i[finite]) == sign(lfc_e[finite]))
              total_count[finite] <- total_count[finite] + 1L
              d <- abs(lfc_i - lfc_e)
              d_fin <- finite & is.finite(d)
              max_abs[d_fin] <- pmax(max_abs[d_fin], d[d_fin])
            }
            if (all(total_count == 0L)) {
              edger_loo_status <- "failed_all"
              add_warning("edger_ql_loo_failed", paste0(slug, ": all edgeR QL LOO fits failed"))
            } else {
              edger_loo_status <- if (edger_loo_failed > 0L) "ok_partial" else "ok"
              if (edger_loo_failed > 0L) {
                add_warning(
                  "edger_ql_loo_partial",
                  sprintf("%s: %d of %d edgeR QL LOO fits failed; stability computed over successful fits",
                          slug, edger_loo_failed, nrow(Xc)),
                  severity = "info"
                )
              }
            }
            edger_loo_stab <- ifelse(total_count > 0L, same_count / total_count, NA_real_)
            edger_loo_maxchange <- ifelse(total_count > 0L, max_abs, NA_real_)
            edger_median_loo_stab <- suppressWarnings(stats::median(edger_loo_stab, na.rm = TRUE))
            edger_median_loo_change <- suppressWarnings(stats::median(edger_loo_maxchange, na.rm = TRUE))
            if (!is.finite(edger_median_loo_stab)) edger_median_loo_stab <- NA_real_
            if (!is.finite(edger_median_loo_change)) edger_median_loo_change <- NA_real_
          }
        }
      }
    }
  }

  # -------------------------------------------------------------------------
  # 2) voom sample/quality weight sensitivity (opt-in)
  # -------------------------------------------------------------------------
  voom_status <- if (voom_sample_weights_opt) "requested" else "disabled"
  voom_reason <- if (voom_sample_weights_opt) "" else "opt-in robustness.voom_sample_weights=false"
  voom_method <- NA_character_
  voom_lfc <- rep(NA_real_, nrow(Y))
  voom_padj <- rep(NA_real_, nrow(Y))
  voom_sig <- rep(NA, nrow(Y))
  voom_agree <- rep(NA, nrow(Y))
  voom_n_sig <- NA_integer_
  voom_sign_agreement <- NA_real_
  voom_sw_min <- NA_real_
  voom_sw_max <- NA_real_
  voom_sample_weights <- NULL
  if (isTRUE(voom_sample_weights_opt)) {
    al_v <- rob_align_counts(design_obj, common, rownames(Y))
    if (is.null(al_v)) {
      voom_status <- "skipped_no_counts"
      voom_reason <- "raw counts (design state counts_nz/counts_mat) unavailable or incompatible with cpm_matrix samples/genes"
      add_warning("voom_sample_weights_missing_counts", paste0(slug, ": ", voom_reason))
    } else {
      has_edger_voom <- requireNamespace("edgeR", quietly = TRUE) &&
        ("voomLmFit" %in% getNamespaceExports("edgeR"))
      has_limma_qw <- "voomWithQualityWeights" %in% getNamespaceExports("limma")
      if (!has_edger_voom && !has_limma_qw) {
        voom_status <- "unavailable_package"
        voom_reason <- "neither edgeR::voomLmFit nor limma::voomWithQualityWeights is available"
        add_warning("voom_sample_weights_unavailable_package", paste0(slug, ": ", voom_reason))
      } else {
        vres <- tryCatch({
          if (has_edger_voom) {
            voom_method <- "edgeR::voomLmFit(sample.weights=TRUE)"
            vfit <- edgeR::voomLmFit(al_v$counts, design = Xc, sample.weights = TRUE, plot = FALSE)
            sw <- vfit$targets$sample.weight
            if (is.null(sw)) sw <- vfit$targets$sample.weights
            vf <- limma::contrasts.fit(vfit, contrast)
            vf <- limma::eBayes(vf)
            vt <- limma::topTable(vf, coef = 1, number = Inf, sort.by = "none")
          } else {
            voom_method <- "limma::voomWithQualityWeights"
            vw <- limma::voomWithQualityWeights(al_v$counts, design = Xc, plot = FALSE)
            sw <- vw$targets$sample.weights
            if (is.null(sw)) sw <- vw$targets$sample.weight
            vf <- limma::lmFit(vw, design = Xc)
            vf <- limma::contrasts.fit(vf, contrast)
            vf <- limma::eBayes(vf)
            vt <- limma::topTable(vf, coef = 1, number = Inf, sort.by = "none")
          }
          list(table = vt, sample_weights = sw)
        }, error = function(e) e)
        if (inherits(vres, "error")) {
          voom_status <- "fit_error"
          voom_reason <- conditionMessage(vres)
          add_warning("voom_sample_weights_fit", paste0(slug, ": ", voom_reason))
        } else {
          voom_status <- "ok"
          vt <- vres$table
          idx <- match(rownames(Y), rownames(vt))
          lfc_v <- as.numeric(vt$logFC[idx])
          padj_v <- as.numeric(vt$adj.P.Val[idx])
          sig_v <- is.finite(lfc_v) & is.finite(padj_v) &
            padj_v < padj_cut & abs(lfc_v) >= lfc_cut
          voom_lfc[] <- lfc_v
          voom_padj[] <- padj_v
          voom_sig[] <- sig_v
          voom_agree <- sign(lfc_v) == sign(eff)
          voom_n_sig <- as.integer(sum(sig_v, na.rm = TRUE))
          fin_agree <- is.finite(lfc_v) & is.finite(eff) & (lfc_v != 0) & (eff != 0)
          voom_sign_agreement <- if (any(fin_agree)) mean(voom_agree[fin_agree]) else NA_real_
          sw <- as.numeric(vres$sample_weights)
          if (length(sw)) {
            voom_sw_min <- min(sw, na.rm = TRUE)
            voom_sw_max <- max(sw, na.rm = TRUE)
            if (!is.finite(voom_sw_min)) voom_sw_min <- NA_real_
            if (!is.finite(voom_sw_max)) voom_sw_max <- NA_real_
            names(sw) <- common
            voom_sample_weights <- as.list(sw)
          }
          if (!has_edger_voom) {
            add_warning(
              "voom_sample_weights_limma_quality_weights",
              sprintf("%s: edgeR::voomLmFit unavailable; explicit limma::voomWithQualityWeights sensitivity path used", slug),
              severity = "info"
            )
          }
        }
      }
    }
  }

  # -------------------------------------------------------------------------
  # 3) correlated-block sensitivity for paired/repeated designs (opt-in)
  # -------------------------------------------------------------------------
  paired_status <- if (correlated_subject_opt) "requested" else "disabled"
  paired_reason <- if (correlated_subject_opt) "" else "opt-in robustness.correlated_subject_sensitivity=false"
  paired_n_subjects <- NA_integer_
  paired_corr <- NA_real_
  paired_lfc <- rep(NA_real_, nrow(Y))
  paired_padj <- rep(NA_real_, nrow(Y))
  paired_sig <- rep(NA, nrow(Y))
  paired_agree <- rep(NA, nrow(Y))
  paired_n_sig <- NA_integer_
  paired_sign_agreement <- NA_real_
  paired_n_incomplete <- NA_integer_
  if (isTRUE(correlated_subject_opt)) {
    pinfo <- design_obj$paired_info
    is_paired <- is.list(pinfo) && isTRUE(pinfo$paired_model)
    if (!is_paired) {
      paired_status <- "not_applicable_unpaired"
      paired_reason <- "model is not a paired/fixed-subject model (paired_info$paired_model is not TRUE)"
      add_warning("paired_correlated_not_applicable", paste0(slug, ": ", paired_reason), severity = "info")
    } else {
      subj_col <- as.character(pinfo$subject_column %||% "")
      pred_safe <- design_obj$predictor_safe
      subj_safe <- if (!is.null(pred_safe) && nzchar(subj_col) && subj_col %in% names(pred_safe)) {
        as.character(pred_safe[[subj_col]])
      } else subj_col
      meta2 <- design_obj$meta2
      subj <- NULL
      if (!is.null(meta2) && is.data.frame(meta2) && nzchar(subj_safe) && subj_safe %in% colnames(meta2)) {
        if (!is.null(rownames(meta2)) && all(common %in% rownames(meta2))) {
          subj <- as.character(meta2[common, subj_safe])
        }
      }
      if (is.null(subj) || length(subj) != length(common) || anyNA(subj) || any(!nzchar(subj))) {
        paired_status <- "guarded_missing_subject"
        paired_reason <- paste0("paired subject values unavailable in design state for subject_column '", subj_col, "'")
        add_warning("paired_correlated_missing_subject", paste0(slug, ": ", paired_reason))
      } else {
        subjects <- factor(subj)
        paired_n_subjects <- nlevels(subjects)
        if (paired_n_subjects < 2L) {
          paired_status <- "guarded_single_subject"
          paired_reason <- sprintf("at least 2 subjects required for correlated-block sensitivity (got %d)", paired_n_subjects)
          add_warning("paired_correlated_single_subject", paste0(slug, ": ", paired_reason))
        } else if (paired_n_subjects < paired_correlated_min_subjects) {
          paired_status <- "guarded_insufficient_subjects"
          paired_reason <- sprintf("n_subjects=%d < paired_correlated_min_subjects=%d",
                                   paired_n_subjects, paired_correlated_min_subjects)
          add_warning("paired_correlated_insufficient_subjects", paste0(slug, ": ", paired_reason))
        } else {
          obs_tab <- table(subjects)
          if (any(obs_tab < 2L)) {
            # record unbalanced/single-observation subjects explicitly
            add_warning(
              "paired_correlated_single_observation_subjects",
              sprintf("%s: %d subject(s) have only one observation; correlated-block fit kept with explicit note",
                      slug, sum(obs_tab < 2L)),
              severity = "info"
            )
          }
          # condition-level missing pair / duplicate-cell diagnostics when resolvable
          cinfo <- design_obj$contrast_info
          cond_values <- NULL
          if (is.list(cinfo) && !is.null(cinfo$factor) && nzchar(as.character(cinfo$factor)[1])) {
            cf <- as.character(cinfo$factor)[1]
            cf_safe <- if (!is.null(pred_safe) && cf %in% names(pred_safe)) {
              as.character(pred_safe[[cf]])
            } else cf
            if (!is.null(meta2) && is.data.frame(meta2) && cf_safe %in% colnames(meta2) &&
                !is.null(rownames(meta2)) && all(common %in% rownames(meta2))) {
              cond_values <- as.character(meta2[common, cf_safe])
            }
          }
          if (!is.null(cond_values) && !anyNA(cond_values) && length(unique(cond_values)) >= 2L) {
            cell_tab <- table(subjects, cond_values)
            if (any(cell_tab > 1L)) {
              paired_status <- "guarded_duplicate_subject_condition"
              paired_reason <- "duplicate subject x condition observations detected; paired correlated-block sensitivity skipped"
              add_warning("paired_correlated_duplicate_cells", paste0(slug, ": ", paired_reason))
            } else {
              n_levels <- ncol(cell_tab)
              obs_levels <- rowSums(cell_tab > 0)
              paired_n_incomplete <- as.integer(sum(obs_levels < n_levels))
              if (paired_n_incomplete == paired_n_subjects) {
                paired_status <- "guarded_no_within_subject_contrast"
                paired_reason <- "no subject has >=2 condition levels; within-subject contrast not estimable"
                add_warning("paired_correlated_no_within_subject_contrast", paste0(slug, ": ", paired_reason))
              }
            }
          }
          if (identical(paired_status, "requested")) {
            # Drop subject fixed-effect dummy columns: correlated-block model
            # estimates the same within-subject contrast with exchangeable
            # subject random effects instead of fixed subject dummies.
            meta_sub <- if (!is.null(meta2) && is.data.frame(meta2) && all(common %in% rownames(meta2))) {
              meta2[common, , drop = FALSE]
            } else NULL
            smm <- NULL
            if (!is.null(meta_sub) && nzchar(subj_safe) && subj_safe %in% colnames(meta_sub)) {
              smm <- tryCatch(
                stats::model.matrix(stats::as.formula(paste0("~ `", subj_safe, "`")), data = meta_sub),
                error = function(e) NULL
              )
            }
            subject_dummy_names <- if (!is.null(smm)) setdiff(colnames(smm), "(Intercept)") else character()
            subject_cols <- intersect(subject_dummy_names, colnames(Xc))
            if (!length(subject_cols) && nzchar(subj_safe)) {
              subject_cols <- grep(paste0("^", subj_safe), colnames(Xc), value = TRUE)
            }
            if (!length(subject_cols)) {
              paired_status <- "guarded_no_subject_terms"
              paired_reason <- "could not identify subject fixed-effect columns in design matrix"
              add_warning("paired_correlated_no_subject_terms", paste0(slug, ": ", paired_reason))
            } else if (any(abs(contrast[subject_cols]) > 1e-12, na.rm = TRUE)) {
              paired_status <- "guarded_subject_contrast"
              paired_reason <- "tested contrast includes subject fixed-effect terms; correlated-block reduced-design mapping is not valid"
              add_warning("paired_correlated_subject_contrast", paste0(slug, ": ", paired_reason))
            } else {
              X_red <- Xc[, setdiff(colnames(Xc), subject_cols), drop = FALSE]
              cv_red <- contrast[colnames(X_red)]
              if (ncol(X_red) < 1L || length(cv_red) != ncol(X_red) || anyNA(cv_red) ||
                  all(abs(cv_red) < 1e-12)) {
                paired_status <- "guarded_invalid_reduced_contrast"
                paired_reason <- "contrast is not represented in the reduced (non-subject) design"
                add_warning("paired_correlated_invalid_contrast", paste0(slug, ": ", paired_reason))
              } else if (qr(X_red)$rank < ncol(X_red)) {
                paired_status <- "guarded_singular_reduced_design"
                paired_reason <- sprintf("reduced correlated-block design is rank-deficient (%d < %d)",
                                         qr(X_red)$rank, ncol(X_red))
                add_warning("paired_correlated_singular_design", paste0(slug, ": ", paired_reason))
              } else if ((nrow(X_red) - ncol(X_red)) < 1L) {
                paired_status <- "guarded_insufficient_residual_df"
                paired_reason <- "reduced correlated-block design has <1 residual df"
                add_warning("paired_correlated_residual_df", paste0(slug, ": ", paired_reason))
              } else {
                dup <- tryCatch(
                  limma::duplicateCorrelation(Y, design = X_red, block = subjects),
                  error = function(e) e
                )
                if (inherits(dup, "error")) {
                  paired_status <- "guarded_duplicate_correlation_error"
                  paired_reason <- conditionMessage(dup)
                  add_warning("paired_correlated_duplicate_correlation_error", paste0(slug, ": ", paired_reason))
                } else {
                  corr <- as.numeric(dup$consensus.correlation)
                  if (length(corr) != 1L || !is.finite(corr)) {
                    paired_status <- "guarded_nonfinite_correlation"
                    paired_reason <- "duplicateCorrelation returned a non-finite consensus correlation"
                    add_warning("paired_correlated_nonfinite_correlation", paste0(slug, ": ", paired_reason))
                  } else {
                    fc <- tryCatch({
                      f <- limma::lmFit(Y, X_red, block = subjects, correlation = corr)
                      f <- limma::contrasts.fit(f, cv_red)
                      limma::eBayes(f)
                    }, error = function(e) e)
                    if (inherits(fc, "error")) {
                      paired_status <- "guarded_fit_error"
                      paired_reason <- conditionMessage(fc)
                      add_warning("paired_correlated_fit_error", paste0(slug, ": ", paired_reason))
                    } else {
                      paired_status <- "ok"
                      paired_corr <- corr
                      ctt <- limma::topTable(fc, number = Inf, sort.by = "none")
                      idx_c <- match(rownames(Y), rownames(ctt))
                      lfc_c <- as.numeric(ctt$logFC[idx_c])
                      padj_c <- as.numeric(ctt$adj.P.Val[idx_c])
                      sig_c <- is.finite(lfc_c) & is.finite(padj_c) &
                        padj_c < padj_cut & abs(lfc_c) >= lfc_cut
                      paired_lfc[] <- lfc_c
                      paired_padj[] <- padj_c
                      paired_sig[] <- sig_c
                      paired_agree <- sign(lfc_c) == sign(eff)
                      paired_n_sig <- as.integer(sum(sig_c, na.rm = TRUE))
                      fin_agree <- is.finite(lfc_c) & is.finite(eff) & (lfc_c != 0) & (eff != 0)
                      paired_sign_agreement <- if (any(fin_agree)) mean(paired_agree[fin_agree]) else NA_real_
                      if (abs(corr) >= 0.999) {
                        add_warning(
                          "paired_correlated_boundary_correlation",
                          sprintf("%s: consensus correlation %.4f is near +/-1; interpret with caution", slug, corr),
                          severity = "info"
                        )
                      }
                    }
                  }
                }
              }
            }
          }
        }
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
    edger_ql_logFC = edger_full_lfc,
    edger_ql_padj = edger_full_padj,
    edger_ql_significant = edger_full_sig,
    edger_ql_F = edger_full_F,
    edger_ql_logCPM = edger_full_logCPM,
    edger_ql_loo_sign_stability = edger_loo_stab,
    edger_ql_loo_max_abs_logFC_change = edger_loo_maxchange,
    voom_weights_logFC = voom_lfc,
    voom_weights_padj = voom_padj,
    voom_weights_significant = voom_sig,
    voom_weights_sign_agree = voom_agree,
    paired_correlated_logFC = paired_lfc,
    paired_correlated_padj = paired_padj,
    paired_correlated_significant = paired_sig,
    paired_correlated_sign_agree = paired_agree,
    stringsAsFactors = FALSE
  )
  # keep significant genes plus unstable/non-agreeing genes (compact)
  keep_out <- df_out$full_significant |
    (!is.na(df_out$loo_sign_stability) & df_out$loo_sign_stability < 0.95) |
    (!is.na(df_out$pca_sign_agree) & !df_out$pca_sign_agree) |
    (!is.na(df_out$edger_ql_significant) & df_out$edger_ql_significant %in% TRUE) |
    (!is.na(df_out$edger_ql_loo_sign_stability) & df_out$edger_ql_loo_sign_stability < 0.95) |
    (!is.na(df_out$voom_weights_significant) & df_out$voom_weights_significant %in% TRUE) |
    (!is.na(df_out$voom_weights_sign_agree) & !df_out$voom_weights_sign_agree) |
    (!is.na(df_out$paired_correlated_significant) & df_out$paired_correlated_significant %in% TRUE) |
    (!is.na(df_out$paired_correlated_sign_agree) & !df_out$paired_correlated_sign_agree)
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
    edger_ql_status = edger_status,
    edger_ql_n_significant = edger_n_sig,
    edger_ql_loo_status = edger_loo_status,
    edger_ql_loo_n_failed = edger_loo_failed,
    median_edger_ql_loo_sign_stability = edger_median_loo_stab,
    median_edger_ql_loo_max_abs_change = edger_median_loo_change,
    edger_ql_version = edger_version,
    edger_ql_normalization = edger_norm,
    voom_weights_status = voom_status,
    voom_weights_method = voom_method,
    voom_weights_n_significant = voom_n_sig,
    voom_weights_sign_agreement = voom_sign_agreement,
    voom_weights_sample_weight_min = voom_sw_min,
    voom_weights_sample_weight_max = voom_sw_max,
    paired_correlated_status = paired_status,
    paired_n_subjects = paired_n_subjects,
    paired_n_incomplete_subjects = paired_n_incomplete,
    paired_consensus_correlation = paired_corr,
    paired_correlated_n_significant = paired_n_sig,
    paired_correlated_sign_agreement = paired_sign_agreement,
    stringsAsFactors = FALSE
  )
  sensitivity_manifest[[length(sensitivity_manifest) + 1]] <- list(
    model_slug = slug,
    edger_ql_loo = list(
      enabled = isTRUE(edger_ql_loo_opt), status = edger_status, reason = edger_reason,
      loo_status = edger_loo_status, loo_failed_fits = as.integer(edger_loo_failed),
      n_significant = if (is.na(edger_n_sig)) NULL else as.integer(edger_n_sig),
      package_version = if (is.na(edger_version)) NULL else edger_version,
      normalization = if (is.na(edger_norm)) NULL else edger_norm,
      max_loo_samples = as.integer(edger_ql_max_loo_samples)
    ),
    voom_sample_weights = list(
      enabled = isTRUE(voom_sample_weights_opt), status = voom_status, reason = voom_reason,
      method = if (is.na(voom_method)) NULL else voom_method,
      n_significant = if (is.na(voom_n_sig)) NULL else as.integer(voom_n_sig),
      sign_agreement = if (is.finite(voom_sign_agreement)) voom_sign_agreement else NULL,
      sample_weight_min = if (is.finite(voom_sw_min)) voom_sw_min else NULL,
      sample_weight_max = if (is.finite(voom_sw_max)) voom_sw_max else NULL,
      sample_weights = voom_sample_weights
    ),
    paired_correlated_sensitivity = list(
      enabled = isTRUE(correlated_subject_opt), status = paired_status, reason = paired_reason,
      n_subjects = if (is.na(paired_n_subjects)) NULL else as.integer(paired_n_subjects),
      n_incomplete_subjects = if (is.na(paired_n_incomplete)) NULL else as.integer(paired_n_incomplete),
      consensus_correlation = if (is.finite(paired_corr)) paired_corr else NULL,
      n_significant = if (is.na(paired_n_sig)) NULL else as.integer(paired_n_sig),
      sign_agreement = if (is.finite(paired_sign_agreement)) paired_sign_agreement else NULL,
      estimand_difference = paste(
        "fixed baseline estimates within-subject contrasts conditional on observed subjects",
        "(subject fixed-effect dummies); correlated-block sensitivity uses exchangeable",
        "random subject effects via duplicateCorrelation + lmFit(block=subject) and targets",
        "population-level inference; primary modern_de model remains fixed-subject."
      )
    )
  )
  n_models_done <- n_models_done + 1L
}

cols <- c("model_slug", "model_name", "gene_id", "full_logFC", "full_padj",
          "full_significant", "loo_sign_stability", "loo_max_abs_logFC_change",
          "loo_min_pvalue", "loo_fraction_nominal_sig", "pca_surrogate_logFC",
          "pca_sign_agree", "edger_ql_logFC", "edger_ql_padj",
          "edger_ql_significant", "edger_ql_F", "edger_ql_logCPM",
          "edger_ql_loo_sign_stability", "edger_ql_loo_max_abs_logFC_change",
          "voom_weights_logFC", "voom_weights_padj", "voom_weights_significant",
          "voom_weights_sign_agree", "paired_correlated_logFC",
          "paired_correlated_padj", "paired_correlated_significant",
          "paired_correlated_sign_agree")
genes_df <- if (length(genes_list)) do.call(rbind, genes_list) else {
  d <- as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
  d
}
genes_path <- file.path(out_dir, "robustness_genes.tsv.gz")
con <- gzfile(genes_path, "wt")
write.table(genes_df[, cols, drop = FALSE], con, sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
close(con)
summary_cols <- c(
  "model_slug", "model_name", "n_samples", "n_genes_tested",
  "n_full_significant", "median_loo_sign_stability",
  "fraction_sign_stable_ge_0.95", "median_loo_max_abs_change",
  "pca_sign_agreement", "n_pcs",
  "edger_ql_status", "edger_ql_n_significant", "edger_ql_loo_status",
  "edger_ql_loo_n_failed", "median_edger_ql_loo_sign_stability",
  "median_edger_ql_loo_max_abs_change", "edger_ql_version",
  "edger_ql_normalization",
  "voom_weights_status", "voom_weights_method", "voom_weights_n_significant",
  "voom_weights_sign_agreement", "voom_weights_sample_weight_min",
  "voom_weights_sample_weight_max",
  "paired_correlated_status", "paired_n_subjects",
  "paired_n_incomplete_subjects", "paired_consensus_correlation",
  "paired_correlated_n_significant", "paired_correlated_sign_agreement"
)
summary_df <- if (length(summary_rows)) do.call(rbind, summary_rows) else {
  empty <- list(
    model_slug = character(), model_name = character(), n_samples = integer(),
    n_genes_tested = integer(), n_full_significant = integer(),
    median_loo_sign_stability = numeric(), fraction_sign_stable_ge_0.95 = numeric(),
    median_loo_max_abs_change = numeric(), pca_sign_agreement = numeric(),
    n_pcs = integer(),
    edger_ql_status = character(), edger_ql_n_significant = integer(),
    edger_ql_loo_status = character(), edger_ql_loo_n_failed = integer(),
    median_edger_ql_loo_sign_stability = numeric(),
    median_edger_ql_loo_max_abs_change = numeric(), edger_ql_version = character(),
    edger_ql_normalization = character(),
    voom_weights_status = character(), voom_weights_method = character(),
    voom_weights_n_significant = integer(), voom_weights_sign_agreement = numeric(),
    voom_weights_sample_weight_min = numeric(), voom_weights_sample_weight_max = numeric(),
    paired_correlated_status = character(), paired_n_subjects = integer(),
    paired_n_incomplete_subjects = integer(), paired_consensus_correlation = numeric(),
    paired_correlated_n_significant = integer(),
    paired_correlated_sign_agreement = numeric()
  )
  as.data.frame(empty, stringsAsFactors = FALSE)
}
summary_df <- summary_df[, summary_cols, drop = FALSE]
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
  options = list(
    models = as.list(slugs), padj_threshold = padj_cut,
    lfc_threshold = lfc_cut, surrogate_pcs = n_pcs,
    max_models = max_models,
    edger_ql_loo = isTRUE(edger_ql_loo_opt),
    edger_ql_max_loo_samples = as.integer(edger_ql_max_loo_samples),
    voom_sample_weights = isTRUE(voom_sample_weights_opt),
    correlated_subject_sensitivity = isTRUE(correlated_subject_opt),
    paired_correlated_min_subjects = as.integer(paired_correlated_min_subjects)
  ),
  sensitivity_paths = sensitivity_manifest,
  notes = list(
    "Leave-one-sample-out effects use exact OLS update formulas on log2(CPM+1); p-values are nominal t-test approximations, not limma eBayes p-values.",
    "PCA surrogate sensitivity adds top residual-expression PCs as covariates to the limma design.",
    "edgeR QL sensitivity (opt-in robustness.edger_ql_loo) fits DGEList -> TMM (normLibSizes, recorded calcNormFactors fallback) -> estimateDisp(robust=TRUE) -> glmQLFit(robust=TRUE, legacy=FALSE) -> glmQLFTest for the same design/contrast on design-state raw counts; LOO sign stability/max |logFC change| refit edgeR QL leaving out each sample and is skipped by the edger_ql_max_loo_samples guard. No CI is computed for edgeR QL (per-gene SE/df not defined by the QL F-test table).",
    "voom sample-weight sensitivity (opt-in robustness.voom_sample_weights) uses edgeR::voomLmFit(sample.weights=TRUE) when available, otherwise explicitly records and uses limma::voomWithQualityWeights; default limma-voom modern_de is unchanged. Sign agreement is compared against the fixed-design limma fit; sample weight min/max are recorded.",
    "correlated_subject_sensitivity (opt-in robustness.correlated_subject_sensitivity) fits limma::duplicateCorrelation + lmFit(block=subject, correlation=consensus) on the reduced non-subject design for paired models. Fixed-subject effects estimate conditional within-subject contrasts for observed subjects; correlated-block sensitivity uses exchangeable random subject effects and targets population-level inference. The primary modern_de model remains fixed-subject and is not changed.",
    "This is an explicit sensitivity diagnostic, not a replacement for RUVSeq/SVA, mixed models or experimental validation."
  )
)
write_json(manifest, file.path(out_dir, "robustness.manifest.json"),
           auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
cat(sprintf("robustness: models=%d rows=%d warnings=%d\n", n_models_done, nrow(genes_df), length(warnings)))
