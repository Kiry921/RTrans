# Stage 2 (modern_de_de): differential expression methods (DESeq2 + apeglm,
# limma-voom, limma-trend, edgeR quasi-likelihood F-test) and two-sample
# descriptive log2FC tables.  Owns de_*.tsv tables and the DE stage
# state/manifest (issue #9, issue #73).

modern_de_add_annotation <- function(ann, df, gene_col = "gene_id") {
  if (is.null(ann) || !nrow(df)) return(df)
  idx <- match(as.character(df[[gene_col]]), ann$gene_id)
  df$symbol <- ann$symbol[idx]
  df$biotype <- ann$biotype[idx]
  df
}

modern_de_de_stage <- function(ctx, design_state) {
  list2env(design_state, envir = environment())
  model <- design_state$model
  slug <- design_state$slug
  features <- ctx$features
  has_feature <- function(f) f %in% features
  out_dir <- if (!is.null(ctx$out_dir)) ctx$out_dir else design_state$out_dir

  pkgs <- "data.table"
  if (!two_sample_mode) {
    if (has_feature("deseq2")) pkgs <- c(pkgs, "DESeq2", "apeglm")
    if (has_feature("limma_voom") || has_feature("limma_trend")) pkgs <- c(pkgs, "limma", "edgeR")
    if (has_feature("edger_ql")) pkgs <- c(pkgs, "edgeR")
  }
  modern_de_require_stage_packages(pkgs, "de")
  suppressPackageStartupMessages(library(data.table))

  # Output/stale-file cleanup is handled by the caller's transactional commit
  # (issue #63); this stage only writes its new files into out_dir.
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  produced <- character()
  out_file <- function(name) {
    p <- file.path(out_dir, name)
    produced <<- c(produced, name)
    p
  }

  # ---- analysis outputs registry ----------------------------------------------
  de_results_store <- list()
  deseq2_coef_name <- NULL
  deseq2_contrast_used <- NULL
  deseq2_effect_label <- NULL
  deseq2_shrinkage <- NULL
  deseq2_output_file <- NULL
  edger_ql_info <- NULL
  edger_ql_version <- NULL
  edger_ql_output_file <- NULL
  edger_ql_effect <- NULL
  edger_ql_coefficient <- NULL
  edger_ql_contrast <- NULL
  two_sample_groups <- NULL
  correlation_info <- NULL
  correlation_table <- NULL
  limma_normalization <- NULL
  software_versions <- modern_de_package_versions(
    c("DESeq2", "apeglm", "limma", "edgeR", "fgsea", "GSVA"))

  # ---- two-sample descriptive log2FC (no replicates: no p-values) -------------
  two_sample_de <- NULL
  if (two_sample_mode) {
    p <- predictors[1]
    p_safe <- safe_predictors[1]
    if (!is.null(contrast_info)) {
      grp1 <- contrast_info$denominator; grp2 <- contrast_info$numerator
      raw_ch <- trimws(as.character(meta[[p]]))
      i1 <- which(raw_ch == grp1); i2 <- which(raw_ch == grp2)
    } else if (is.factor(meta2[[p_safe]])) {
      lv <- levels(meta2[[p_safe]])
      grp1 <- lv[1]; grp2 <- lv[2]
      i1 <- which(meta2[[p_safe]] == lv[1]); i2 <- which(meta2[[p_safe]] == lv[2])
    } else {
      u <- sort(unique(meta[[p]]))
      grp1 <- as.character(u[1]); grp2 <- as.character(u[2])
      i1 <- which(meta[[p]] == u[1]); i2 <- which(meta[[p]] == u[2])
    }
    if (length(i1) != 1L || length(i2) != 1L) {
      stop("Two-sample log2FC-only mode requires exactly one sample per group")
    }
    s1 <- rownames(meta2)[i1]; s2 <- rownames(meta2)[i2]
    if (requireNamespace("edgeR", quietly = TRUE)) {
      cpm_two <- edgeR::cpm(counts_nz, log = FALSE)
    } else {
      lib <- pmax(colSums(counts_nz), 1)
      cpm_two <- sweep(counts_nz, 2, lib, "/") * 1e6
    }
    lfc <- log2((cpm_two[, s2] + 1) / (cpm_two[, s1] + 1))
    de_two <- data.frame(
      gene_id = rownames(counts_nz),
      baseMean = rowMeans(counts_nz),
      log2FoldChange = unname(lfc),
      lfcSE = NA_real_, stat = NA_real_, pvalue = NA_real_, padj = NA_real_,
      log2FoldChange_MLE = unname(lfc),
      stringsAsFactors = FALSE
    )
    de_two <- modern_de_add_annotation(ann, de_two)
    de_two <- de_two[order(-abs(de_two$log2FoldChange)), , drop = FALSE]
    fwrite(de_two, out_file("de_log2fc_only.tsv"), sep = "\t")
    log_msg("modern_de", sprintf("Two-sample log2FC table saved: %d genes (%s vs %s; no p-values)",
                                 nrow(de_two), grp2, grp1))
    two_sample_de <- de_two
    two_sample_groups <- list(denominator = grp1, numerator = grp2)
    effect_description <- sprintf("descriptive log2FC: %s vs %s (no p-values)", grp2, grp1)
  }

  resolve_deseq_effect <- function(rn) {
    rn_nonint <- setdiff(rn, "Intercept")
    if (!is.null(contrast_info)) {
      f_raw <- contrast_info$factor; f_safe <- contrast_factor_safe
      num <- contrast_info$numerator; den <- contrast_info$denominator
      cand <- rn_nonint[startsWith(rn_nonint, paste0(f_safe, "_")) &
                          endsWith(rn_nonint, paste0("_", num, "_vs_", den))]
      if (length(cand) == 1L) {
        return(list(mode = "name", name = cand, label = cand, sign = 1,
                    contrast = c(f_safe, num, den)))
      }
      cand_rev <- rn_nonint[startsWith(rn_nonint, paste0(f_safe, "_")) &
                              endsWith(rn_nonint, paste0("_", den, "_vs_", num))]
      if (length(cand_rev) == 1L) {
        return(list(mode = "name", name = cand_rev,
                    label = paste0(f_raw, ":", num, "_vs_", den), sign = -1,
                    contrast = c(f_safe, num, den)))
      }
      return(list(mode = "contrast", contrast = c(f_safe, num, den),
                  label = paste0(f_raw, ":", num, "_vs_", den), sign = 1))
    }
    if (!is.null(coef_col)) {
      # DESeq2 normalizes model.matrix coefficient names with make.names()
      # (e.g. interaction "Time_h:Infectioninfected" becomes
      # "Time_h.Infectioninfected"); accept the raw and normalized forms while
      # keeping the user-facing label as the configured coefficient.
      coef_candidates <- unique(c(coef_col, make.names(coef_col),
                                  gsub(":", ".", coef_col, fixed = TRUE)))
      hit <- coef_candidates[coef_candidates %in% rn_nonint]
      if (length(hit)) {
        return(list(mode = "name", name = hit[1], label = coef_col, sign = 1))
      }
      for (i in seq_along(predictors)) {
        p_raw <- predictors[i]
        p_safe <- safe_predictors[i]
        if (!is.factor(meta2[[p_safe]])) next
        lv <- levels(meta2[[p_safe]])
        if (length(lv) < 2L) next
        mmf <- model.matrix(as.formula(paste("~", p_safe)), data = meta2)
        cnames <- setdiff(colnames(mmf), "(Intercept)")
        idx <- match(coef_col, cnames)
        if (!is.na(idx) && idx <= length(lv) - 1L) {
          lev <- lv[idx + 1L]; ref <- lv[1]
          cand <- rn_nonint[startsWith(rn_nonint, paste0(p_safe, "_")) &
                              endsWith(rn_nonint, paste0("_", lev, "_vs_", ref))]
          if (length(cand) == 1L) {
            return(list(mode = "name", name = cand, label = cand, sign = 1))
          }
          return(list(mode = "contrast", contrast = c(p_safe, lev, ref),
                      label = paste0(p_raw, ":", lev, "_vs_", ref), sign = 1))
        }
      }
      stop("Cannot map coefficient '", coef_col, "' to a DESeq2 results name for model '", model,
           "'. Available DESeq2 coefficients: ", paste(rn_nonint, collapse = ", "),
           ". Use `contrast: {factor: ..., numerator: ..., denominator: ...}` in config.")
    }
    if (length(rn_nonint) != 1L) {
      stop("DESeq2: tested coefficient is ambiguous (", paste(rn_nonint, collapse = ", "),
           "); specify `coefficient` or `contrast` in config")
    }
    list(mode = "name", name = rn_nonint[1], label = rn_nonint[1], sign = 1)
  }

  # ---- opt-in correlation main test (issue #88) -------------------------------
  if (!is.null(design_state$correlation) && isTRUE(design_state$correlation$enabled)) {
    log_msg("modern_de", sprintf(
      "Running correlation main test (%s; %s) ...",
      design_state$correlation$method_key, design_state$correlation$source_type))
    corr_res <- modern_de_run_correlation(ctx, design_state, out_file, ann)
    if (!is.null(corr_res)) {
      correlation_table <- corr_res$table
      correlation_info <- corr_res$info
      de_results_store[[correlation_info$method_key]] <- correlation_table
      ts <- correlation_info$table_summary
      log_msg("modern_de", sprintf(
        "Correlation main test done: method=%s, genes=%d, finite r=%d, finite p=%d, finite BH padj=%d, insufficient_n=%d, constant_expression=%d",
        correlation_info$method, ts$n_genes, ts$n_finite_r, ts$n_finite_p,
        ts$n_finite_padj, ts$n_insufficient_n, ts$n_constant_expression))
    }
  }

  # ---- DESeq2 ------------------------------------------------------------------
  if (has_feature("deseq2") && !two_sample_mode) {
    log_msg("modern_de", "Running DESeq2 (requested LFC shrinkage: apeglm) ...")
    t0 <- Sys.time()
    suppressPackageStartupMessages({ library(DESeq2); library(apeglm) })
    dds <- DESeqDataSetFromMatrix(countData = counts_nz, colData = meta2, design = design_formula)
    dds <- DESeq(dds, quiet = TRUE)
    rn <- resultsNames(dds)
    eff <- resolve_deseq_effect(rn)
    deseq2_effect_label <- eff$label
    eff_sign <- if (!is.null(eff$sign)) eff$sign else 1
    requested_shrinkage <- "apeglm"
    if (identical(eff$mode, "name")) {
      deseq2_coef_name <- eff$name
      deseq2_contrast_used <- if (!is.null(eff$contrast)) eff$contrast else NULL
      # For explicit contrasts use results(contrast=...) so direction matches the
      # requested contrast even when an equivalent coefficient is used with -1.
      res_mle <- if (!is.null(contrast_info) && !is.null(eff$contrast)) {
        results(dds, contrast = eff$contrast, alpha = 0.05)
      } else {
        results(dds, name = eff$name, alpha = 0.05)
      }
      shrink_failed <- NULL
      res_shr <- tryCatch(
        suppressMessages(lfcShrink(dds, coef = eff$name, type = "apeglm", quiet = TRUE)),
        error = function(e) {
          shrink_failed <<- conditionMessage(e)
          NULL
        }
      )
      if (!is.null(res_shr)) {
        if (eff_sign < 0) res_shr$log2FoldChange <- -res_shr$log2FoldChange
        deseq2_shrinkage <- list(
          requested = requested_shrinkage,
          actual = "apeglm",
          applied = TRUE,
          estimate = "apeglm-shrunk log2FC",
          method_label = "DESeq2 + apeglm",
          reason = NULL,
          fallback = FALSE,
          coefficient_used = eff$name,
          coefficient_sign = eff_sign,
          contrast_used = if (!is.null(eff$contrast)) as.list(eff$contrast) else NULL
        )
      } else {
        reason <- sprintf("apeglm lfcShrink(coef='%s') failed: %s", eff$name, shrink_failed)
        warning(reason, "; using MLE log2FC")
        res_shr <- res_mle
        deseq2_shrinkage <- list(
          requested = requested_shrinkage,
          actual = "MLE",
          applied = FALSE,
          estimate = "MLE log2FC (unshrunken)",
          method_label = "DESeq2 (MLE log2FC; apeglm failed)",
          reason = reason,
          fallback = TRUE,
          coefficient_used = eff$name,
          coefficient_sign = eff_sign,
          contrast_used = if (!is.null(eff$contrast)) as.list(eff$contrast) else NULL
        )
      }
    } else {
      deseq2_coef_name <- NULL
      deseq2_contrast_used <- eff$contrast
      res_mle <- results(dds, contrast = eff$contrast, alpha = 0.05)
      # apeglm requires a single named coefficient (`coef=`); an explicit contrast
      # without an equivalent coefficient cannot be shrunk with apeglm.  Record
      # the actual MLE estimate honestly instead of labeling it as apeglm.
      cvec <- as.character(eff$contrast)
      reason <- sprintf(paste0(
        "contrast %s:%s_vs_%s has no equivalent single DESeq2 coefficient; ",
        "apeglm lfcShrink requires coef= and does not support arbitrary contrast vectors. ",
        "Using unshrunken MLE log2FoldChange."),
        cvec[1], cvec[2], cvec[3])
      warning(reason)
      res_shr <- res_mle
      deseq2_shrinkage <- list(
        requested = requested_shrinkage,
        actual = "MLE",
        applied = FALSE,
        estimate = "MLE log2FC (unshrunken)",
        method_label = "DESeq2 (MLE log2FC; no equivalent apeglm coef)",
        reason = reason,
        fallback = TRUE,
        coefficient_used = NULL,
        contrast_used = as.list(eff$contrast)
      )
    }
    deseq2_output_file <- if (isTRUE(deseq2_shrinkage$applied)) {
      "de_deseq2_apeglm.tsv"
    } else {
      "de_deseq2_mle.tsv"
    }
    deseq2_shrinkage$output_file <- deseq2_output_file
    de_deseq2 <- data.frame(
      gene_id = rownames(res_mle),
      baseMean = res_mle$baseMean,
      log2FoldChange = res_shr$log2FoldChange,
      lfcSE = res_shr$lfcSE,
      stat = res_mle$stat,
      pvalue = res_mle$pvalue,
      padj = res_mle$padj,
      log2FoldChange_MLE = res_mle$log2FoldChange,
      stringsAsFactors = FALSE
    )
    de_deseq2 <- modern_de_add_annotation(ann, de_deseq2)
    de_deseq2 <- de_deseq2[order(is.na(de_deseq2$padj), de_deseq2$padj), , drop = FALSE]
    fwrite(de_deseq2, out_file(deseq2_output_file), sep = "\t")
    de_results_store[["deseq2"]] <- de_deseq2
    log_msg("modern_de", sprintf(
      "DESeq2 done in %.1f sec (%d genes, %d padj<0.05; effect: %s; LFC estimate: %s [requested shrink: %s])",
      as.numeric(difftime(Sys.time(), t0, units = "secs")),
      nrow(de_deseq2), sum(de_deseq2$padj < 0.05, na.rm = TRUE), eff$label,
      deseq2_shrinkage$estimate, deseq2_shrinkage$requested))
    if (!isTRUE(deseq2_shrinkage$applied)) {
      log_msg("modern_de", sprintf("DESeq2 fallback reason: %s; output table: %s",
                                   deseq2_shrinkage$reason, deseq2_output_file))
    }
  }

  # ---- limma-voom / limma-trend ------------------------------------------------
  apply_limma_effect <- function(fit, trend = FALSE) {
    if (!is.null(contrast_vec)) {
      cm <- matrix(contrast_vec, ncol = 1L, dimnames = list(names(contrast_vec), "contrast"))
      fit <- contrasts.fit(fit, cm)
      fit <- eBayes(fit, trend = isTRUE(trend), robust = TRUE)
      topTable(fit, coef = 1L, number = Inf, sort.by = "none")
    } else {
      fit <- eBayes(fit, trend = isTRUE(trend), robust = TRUE)
      topTable(fit, coef = coef_col, number = Inf, sort.by = "none")
    }
  }
  if ((has_feature("limma_voom") || has_feature("limma_trend")) && !two_sample_mode) {
    suppressPackageStartupMessages({ library(limma); library(edgeR) })
    dge <- DGEList(counts = counts_nz)
    norm_fn <- modern_de_edger_norm_function()
    dge <- modern_de_norm_lib_sizes(dge, method = "TMM")
    limma_normalization <- list(
      method = "TMM",
      function_name = norm_fn,
      edgeR_version = software_versions$edgeR$version,
      limma_version = software_versions$limma$version,
      legacy_fallback = !identical(norm_fn, "normLibSizes")
    )
    limma_effect_label <- if (!is.null(contrast_info)) {
      paste0(contrast_info$factor, ":", contrast_info$numerator, "_vs_", contrast_info$denominator)
    } else coef_col
    if (has_feature("limma_voom")) {
      log_msg("modern_de", "Running limma-voom ...")
      t0 <- Sys.time()
      v <- voom(dge, design, plot = FALSE)
      fit <- lmFit(v, design)
      tt <- apply_limma_effect(fit, trend = FALSE)
      de_voom <- data.frame(gene_id = rownames(tt), AveExpr = tt$AveExpr,
                            logFC = tt$logFC, t = tt$t, pvalue = tt$P.Value,
                            padj = tt$adj.P.Val, B = tt$B, stringsAsFactors = FALSE)
      de_voom <- modern_de_add_annotation(ann, de_voom)
      de_voom <- de_voom[order(is.na(de_voom$padj), de_voom$padj), , drop = FALSE]
      fwrite(de_voom, out_file("de_limma_voom.tsv"), sep = "\t")
      de_results_store[["limma_voom"]] <- de_voom
      log_msg("modern_de", sprintf("limma-voom done in %.1f sec (%d padj<0.05; effect: %s)",
                                   as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                   sum(de_voom$padj < 0.05, na.rm = TRUE), limma_effect_label))
    }
    if (has_feature("limma_trend")) {
      log_msg("modern_de", "Running limma-trend ...")
      t0 <- Sys.time()
      logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
      fit_t <- lmFit(logcpm, design)
      tt <- apply_limma_effect(fit_t, trend = TRUE)
      de_trend <- data.frame(gene_id = rownames(tt), AveExpr = tt$AveExpr,
                             logFC = tt$logFC, t = tt$t, pvalue = tt$P.Value,
                             padj = tt$adj.P.Val, B = tt$B, stringsAsFactors = FALSE)
      de_trend <- modern_de_add_annotation(ann, de_trend)
      de_trend <- de_trend[order(is.na(de_trend$padj), de_trend$padj), , drop = FALSE]
      fwrite(de_trend, out_file("de_limma_trend.tsv"), sep = "\t")
      de_results_store[["limma_trend"]] <- de_trend
      log_msg("modern_de", sprintf("limma-trend done in %.1f sec (%d padj<0.05; effect: %s)",
                                   as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                   sum(de_trend$padj < 0.05, na.rm = TRUE), limma_effect_label))
    }
  }

  # ---- edgeR quasi-likelihood GLM F-test (issue #73) -------------------------
  if (has_feature("edger_ql") && !two_sample_mode) {
    log_msg("modern_de", "Running edgeR quasi-likelihood GLM F-test (edger_ql) ...")
    t0 <- Sys.time()
    suppressPackageStartupMessages(library(edgeR))
    edger_ql_version <- as.character(utils::packageVersion("edgeR"))

    design_cols <- colnames(design)
    effect_mode <- NULL
    effect_coef <- NULL
    effect_contrast <- NULL
    effect_label <- NULL
    effect_desc_local <- if (is.null(effect_description)) "" else as.character(effect_description)[1]
    if (!is.null(contrast_vec)) {
      if (is.null(names(contrast_vec)) || length(contrast_vec) != length(design_cols) ||
          !all(design_cols %in% names(contrast_vec))) {
        stop("edgeR QL: contrast vector is missing/ambiguous for the design columns (",
             paste(design_cols, collapse = ", "), ")", call. = FALSE)
      }
      cv <- as.numeric(contrast_vec[design_cols])
      names(cv) <- design_cols
      if (anyNA(cv) || any(!is.finite(cv))) {
        stop("edgeR QL: contrast vector contains non-finite values", call. = FALSE)
      }
      if (!isTRUE(design_effect_estimable(design, cv))) {
        stop("edgeR QL: tested contrast is not estimable in the design matrix", call. = FALSE)
      }
      effect_mode <- "contrast"
      effect_contrast <- cv
      if (!is.null(contrast_info)) {
        effect_label <- sprintf("%s:%s_vs_%s", contrast_info$factor,
                                contrast_info$numerator, contrast_info$denominator)
        if (!nzchar(effect_desc_local)) {
          effect_desc_local <- sprintf("%s: %s vs %s", contrast_info$factor,
                                       contrast_info$numerator, contrast_info$denominator)
        }
      } else {
        if (!nzchar(effect_desc_local)) effect_desc_local <- "contrast"
        effect_label <- effect_desc_local
      }
    } else if (!is.null(coef_col)) {
      if (!(coef_col %in% design_cols)) {
        stop("edgeR QL: coefficient '", coef_col, "' not found in design columns: ",
             paste(design_cols, collapse = ", "), call. = FALSE)
      }
      cv <- design_coefficient_vector(design, coef_col)
      if (is.null(cv) || !isTRUE(design_effect_estimable(design, cv))) {
        stop("edgeR QL: coefficient '", coef_col, "' is not estimable in the design matrix",
             call. = FALSE)
      }
      effect_mode <- "coefficient"
      effect_coef <- coef_col
      effect_label <- coef_col
      if (!nzchar(effect_desc_local)) effect_desc_local <- sprintf("coefficient '%s'", coef_col)
    } else {
      stop("edgeR QL: tested effect is ambiguous (no coefficient or contrast resolved); ",
           "specify `coefficient` or `contrast` in config", call. = FALSE)
    }

    dge <- edgeR::DGEList(counts = counts_nz)
    norm_fallback <- FALSE
    norm_fallback_reason <- NA_character_
    if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
      norm_fn <- "edgeR::normLibSizes"
      dge <- tryCatch(
        edgeR::normLibSizes(dge, method = "TMM"),
        error = function(e) {
          stop("edgeR QL normalization edgeR::normLibSizes(method='TMM') failed: ",
               conditionMessage(e), call. = FALSE)
        }
      )
    } else {
      norm_fn <- "edgeR::calcNormFactors"
      norm_fallback <- TRUE
      norm_fallback_reason <- paste0(
        "edgeR::normLibSizes is not exported by installed edgeR ",
        edger_ql_version, "; used edgeR::calcNormFactors(method='TMM') compatibility fallback"
      )
      dge <- tryCatch(
        edgeR::calcNormFactors(dge, method = "TMM"),
        error = function(e) {
          stop("edgeR QL normalization edgeR::calcNormFactors(method='TMM') failed: ",
               conditionMessage(e), call. = FALSE)
        }
      )
      log_msg("modern_de", paste0("edgeR QL normalization fallback: ", norm_fallback_reason))
    }

    dge <- tryCatch(
      edgeR::estimateDisp(dge, design, robust = TRUE),
      error = function(e) stop("edgeR QL estimateDisp(robust=TRUE) failed: ",
                               conditionMessage(e), call. = FALSE)
    )
    qlfit <- tryCatch(
      edgeR::glmQLFit(dge, design, robust = TRUE, legacy = FALSE),
      error = function(e) stop("edgeR QL glmQLFit(robust=TRUE, legacy=FALSE) failed: ",
                               conditionMessage(e), call. = FALSE)
    )
    qlftest <- tryCatch(
      if (identical(effect_mode, "contrast")) {
        edgeR::glmQLFTest(qlfit, contrast = effect_contrast)
      } else {
        edgeR::glmQLFTest(qlfit, coef = effect_coef)
      },
      error = function(e) stop("edgeR QL glmQLFTest failed (effect ", effect_label, "): ",
                               conditionMessage(e), call. = FALSE)
    )
    tt <- tryCatch(
      edgeR::topTags(qlftest, n = Inf, adjust.method = "BH", sort.by = "none")$table,
      error = function(e) stop("edgeR QL topTags failed: ", conditionMessage(e), call. = FALSE)
    )
    req_cols <- c("logFC", "logCPM", "F", "PValue", "FDR")
    miss_cols <- setdiff(req_cols, colnames(tt))
    if (length(miss_cols)) {
      stop("edgeR QL topTags output lacks expected columns: ",
           paste(miss_cols, collapse = ", "), call. = FALSE)
    }
    if (is.null(rownames(tt)) || nrow(tt) != nrow(counts_nz) ||
        !setequal(rownames(tt), rownames(counts_nz))) {
      stop("edgeR QL result does not cover the tested gene universe (", nrow(tt),
           " rows vs ", nrow(counts_nz), " tested genes)", call. = FALSE)
    }

    de_edger_ql <- data.frame(
      gene_id = rownames(tt),
      logFC = as.numeric(tt$logFC),
      logCPM = as.numeric(tt$logCPM),
      F = as.numeric(tt$F),
      pvalue = as.numeric(tt$PValue),
      padj = as.numeric(tt$FDR),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    de_edger_ql <- modern_de_add_annotation(ann, de_edger_ql)
    # Harmonized contract always carries symbol/biotype columns; when no
    # annotation table is available they remain explicit NA (never dropped).
    if (!("symbol" %in% names(de_edger_ql))) de_edger_ql$symbol <- NA_character_
    if (!("biotype" %in% names(de_edger_ql))) de_edger_ql$biotype <- NA_character_
    de_edger_ql <- de_edger_ql[, c("gene_id", "logFC", "logCPM", "F",
                                   "pvalue", "padj", "symbol", "biotype"),
                               drop = FALSE]
    de_edger_ql <- de_edger_ql[order(is.na(de_edger_ql$padj), de_edger_ql$padj), , drop = FALSE]
    edger_ql_output_file <- "de_edger_ql.tsv"
    fwrite(de_edger_ql, out_file(edger_ql_output_file), sep = "\t")
    de_results_store[["edger_ql"]] <- de_edger_ql

    edger_ql_effect <- effect_label
    edger_ql_coefficient <- effect_coef
    edger_ql_contrast <- contrast_info
    effect_info <- list(
      mode = effect_mode,
      label = effect_label,
      description = effect_desc_local,
      logfc_scale = "log2"
    )
    if (!is.null(effect_coef)) effect_info$coefficient <- effect_coef
    if (!is.null(contrast_info)) effect_info$contrast <- contrast_info
    if (!is.null(effect_contrast)) effect_info$contrast_vector <- as.list(effect_contrast)
    edger_ql_info <- list(
      method = "edger_ql",
      method_label = "edgeR QL F-test",
      feature = "edger_ql",
      package = "edgeR",
      package_version = edger_ql_version,
      package_provenance = list(
        edgeR = edger_ql_version,
        limma = tryCatch(as.character(utils::packageVersion("limma")),
                         error = function(e) NA_character_),
        R = as.character(getRversion()),
        R_version = R.version.string,
        platform = R.version$platform
      ),
      normalization = list(
        method = "TMM",
        function_name = norm_fn,
        fallback = isTRUE(norm_fallback),
        fallback_reason = norm_fallback_reason
      ),
      normalization_method = "TMM",
      robust = TRUE,
      legacy = FALSE,
      dispersion = list(method = "estimateDisp", robust = TRUE),
      ql_fit = list(method = "glmQLFit", robust = TRUE, legacy = FALSE),
      test = list(
        method = "glmQLFTest",
        statistic = "F",
        adjust_method = "BH",
        sort_by = "none"
      ),
      coefficient = if (is.null(effect_coef)) NA_character_ else effect_coef,
      contrast = if (is.null(contrast_info)) NA_character_ else contrast_info,
      contrast_vector = if (is.null(effect_contrast)) NA_character_ else as.list(effect_contrast),
      effect = effect_info,
      logfc_scale = "log2",
      pvalue_adjust = "BH",
      output_file = edger_ql_output_file,
      fallback = FALSE
    )

    log_msg("modern_de", sprintf(
      "edgeR QL F-test done in %.1f sec (%d genes, %d padj<0.05; effect: %s; edgeR %s; normalization: %s)",
      as.numeric(difftime(Sys.time(), t0, units = "secs")),
      nrow(de_edger_ql), sum(de_edger_ql$padj < 0.05, na.rm = TRUE),
      effect_label, edger_ql_version, norm_fn))
  }

  analysis_method <- if (!is.null(design_state$analysis_method)) {
    design_state$analysis_method
  } else if (isTRUE(two_sample_mode)) {
    "two_sample_log2fc_only"
  } else {
    "deseq2/limma"
  }
  status <- if (isTRUE(two_sample_mode)) {
    if ("de_log2fc_only.tsv" %in% produced) "ok (two-sample log2FC-only)" else "skipped (two-sample log2FC-only)"
  } else if (length(produced)) {
    if (!is.null(correlation_info)) "ok (correlation mode)" else "ok"
  } else {
    "skipped (no DE features requested)"
  }

  de_state <- list(
    stage = "de",
    model = model,
    slug = slug,
    features = features,
    analysis_method = analysis_method,
    analysis_mode = if (!is.null(correlation_info)) "correlation" else "de",
    correlation = correlation_info,
    produced = unique(produced),
    de_methods_run = names(de_results_store),
    deseq2_coef_name = deseq2_coef_name,
    deseq2_contrast_used = deseq2_contrast_used,
    deseq2_shrinkage = deseq2_shrinkage,
    deseq2_output_file = deseq2_output_file,
    limma_normalization = limma_normalization,
    software_versions = software_versions,
    edger_ql = edger_ql_info,
    edger_ql_version = edger_ql_version,
    edger_ql_output_file = edger_ql_output_file,
    edger_ql_effect = edger_ql_effect,
    edger_ql_coefficient = edger_ql_coefficient,
    edger_ql_contrast = edger_ql_contrast,
    two_sample_groups = two_sample_groups,
    effect_description = effect_description,
    status = status
  )
  modern_de_save_state(ctx$state_dir, "de", de_state)
  de_extra <- list(
    features = as.list(features),
    de_methods_run = as.list(de_state$de_methods_run),
    effect_description = effect_description,
    deseq2_coefficient = if (!is.null(deseq2_coef_name)) deseq2_coef_name else NA_character_,
    deseq2_contrast = if (!is.null(deseq2_contrast_used)) as.list(deseq2_contrast_used) else NA_character_,
    deseq2_output_file = if (!is.null(deseq2_output_file)) deseq2_output_file else NA_character_,
    deseq2_shrinkage = if (!is.null(deseq2_shrinkage)) deseq2_shrinkage else NA_character_,
    limma_normalization = if (!is.null(limma_normalization)) limma_normalization else NA_character_,
    software_versions = software_versions,
    edger_ql = if (!is.null(edger_ql_info)) edger_ql_info else NA_character_,
    edger_ql_version = if (!is.null(edger_ql_version)) edger_ql_version else NA_character_,
    edger_ql_output_file = if (!is.null(edger_ql_output_file)) edger_ql_output_file else NA_character_,
    edger_ql_effect = if (!is.null(edger_ql_effect)) edger_ql_effect else NA_character_,
    edger_ql_coefficient = if (!is.null(edger_ql_coefficient)) edger_ql_coefficient else NA_character_,
    edger_ql_contrast = if (!is.null(edger_ql_contrast)) edger_ql_contrast else NA_character_,
    two_sample_groups = if (!is.null(two_sample_groups)) two_sample_groups else NA_character_
  )
  if (!is.null(correlation_info)) {
    de_extra$method <- correlation_info$method_key
    de_extra$analysis_mode <- "correlation"
    de_extra$correlation <- correlation_info
    de_extra$correlation_output_file <- "de_correlation.tsv"
  }
  modern_de_write_stage_manifest(
    out_dir, "de", model, slug,
    files = de_state$produced,
    status = status,
    extra = de_extra
  )
  de_state
}
