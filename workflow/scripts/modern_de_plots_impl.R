# Stage 4 (modern_de_plots): volcano / MA plots for DE tables and the
# two-sample descriptive log2FC plot.  Owns plots/*.{png,pdf} and the plot
# stage state/manifest (issue #9).  Reads ONLY the design state and DE tables
# (never the gene-set stage), so plotting changes never rerun DE/gene sets.

modern_de_plots_stage <- function(ctx, design_state, de_state) {
  list2env(design_state, envir = environment())
  model <- design_state$model
  slug <- design_state$slug
  features <- ctx$features
  has_feature <- function(f) f %in% features
  out_dir <- if (!is.null(ctx$out_dir)) ctx$out_dir else design_state$out_dir
  read_dir <- if (!is.null(ctx$read_out_dir)) ctx$read_out_dir else design_state$out_dir

  modern_de_require_stage_packages(c("data.table", "ggplot2", "ggrepel"), "plots")
  suppressPackageStartupMessages({
    library(ggplot2)
    library(ggrepel)
  })

  # Output/stale-file cleanup is handled by the caller's transactional commit
  # (issue #63); the plots directory is replaced as an owned directory there.
  dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)

  produced <- character()
  out_file <- function(name) {
    p <- file.path(out_dir, name)
    produced <<- c(produced, name)
    p
  }
  read_de <- function(fn) {
    fp <- file.path(read_dir, fn)
    if (!file.exists(fp)) stop(sprintf("modern_de plots: DE table not found: %s", fp), call. = FALSE)
    as.data.frame(data.table::fread(fp, sep = "\t", header = TRUE,
                                    data.table = FALSE, check.names = FALSE,
                                    showProgress = FALSE))
  }

  if (isTRUE(two_sample_mode)) {
    grps <- de_state$two_sample_groups
    if (is.null(grps)) stop("modern_de plots: two-sample group metadata missing in DE stage state")
    grp1 <- grps$denominator
    grp2 <- grps$numerator
    de_two <- read_de("de_log2fc_only.tsv")
    de_two$baseMean <- as.numeric(de_two$baseMean)
    de_two$log2FoldChange <- as.numeric(de_two$log2FoldChange)
    p_ts <- ggplot(de_two[is.finite(de_two$baseMean) & is.finite(de_two$log2FoldChange), , drop = FALSE],
                   aes(x = log10(baseMean + 1), y = log2FoldChange)) +
      geom_point(size = 0.6, alpha = 0.6, colour = "grey35") +
      geom_hline(yintercept = c(-1, 1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
      labs(x = "log10(baseMean + 1)", y = "log2 fold change",
           title = sprintf("%s: log2FC only (2 samples, 1 vs 1)", model),
           subtitle = sprintf("%s vs %s; p-values not computed (no replicates)", grp2, grp1)) +
      theme_bw(base_size = 11)
    for (ext in c("png", "pdf")) {
      ggsave(out_file(file.path("plots", paste0("log2fc_only.", ext))), p_ts,
             width = 7.5, height = 5.5, dpi = if (ext == "png") 150 else 300)
    }
  }

  # ---- volcano / MA plots ------------------------------------------------------
  if (has_feature("plots") && !isTRUE(two_sample_mode) && length(de_state$de_methods_run)) {
    plot_one <- function(df, lfc_col, p_col, x_lab, method) {
      lfc_num <- as.numeric(df[[lfc_col]])
      padj_num <- as.numeric(df[[p_col]])
      d <- data.frame(lfc = lfc_num, padj = padj_num, gene = as.character(df$gene_id),
                      symbol = if ("symbol" %in% names(df)) as.character(df$symbol) else NA_character_,
                      stringsAsFactors = FALSE)
      d <- d[is.finite(d$lfc) & !is.na(d$padj), , drop = FALSE]
      d$neg_log10_padj <- -log10(pmax(d$padj, .Machine$double.xmin))
      thr_lfc <- 1
      d$status <- ifelse(d$padj < 0.05 & d$lfc > thr_lfc, "Up",
                         ifelse(d$padj < 0.05 & d$lfc < -thr_lfc, "Down", "NS"))
      d$label <- ifelse(!is.na(d$symbol) & nzchar(d$symbol), d$symbol, d$gene)
      top <- d[order(d$padj), , drop = FALSE]
      top <- head(top[top$status != "NS", , drop = FALSE], 10)
      p <- ggplot(d, aes(x = lfc, y = neg_log10_padj, color = status)) +
        geom_point(size = 0.9, alpha = 0.7) +
        scale_color_manual(values = c(Up = "#d62728", Down = "#1f77b4", NS = "grey65")) +
        geom_vline(xintercept = c(-thr_lfc, thr_lfc), linetype = "dashed", color = "grey40", linewidth = 0.3) +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.3) +
        labs(x = x_lab, y = "-log10(FDR)", color = NULL,
             title = sprintf("%s: %s", model, method)) +
        theme_bw(base_size = 11) +
        theme(legend.position = "top")
      if (nrow(top)) {
        p <- p + geom_text_repel(data = top, aes(label = label), size = 3,
                                 max.overlaps = 20, show.legend = FALSE)
      }
      for (ext in c("png", "pdf")) {
        fn <- sprintf("volcano_%s.%s", method, ext)
        ggsave(out_file(file.path("plots", fn)), p,
               width = 7.5, height = 6, dpi = if (ext == "png") 150 else 300)
      }
      if (any(c("baseMean", "AveExpr", "logCPM") %in% names(df))) {
        if ("baseMean" %in% names(df)) {
          xval <- log10(as.numeric(df$baseMean) + 1)
          x_lab_ma <- "log10(baseMean + 1)"
        } else if ("AveExpr" %in% names(df)) {
          xval <- as.numeric(df$AveExpr)
          x_lab_ma <- "AveExpr"
        } else {
          xval <- as.numeric(df$logCPM)
          x_lab_ma <- "logCPM"
        }
        d2 <- data.frame(x = xval, lfc = lfc_num)
        p2 <- ggplot(d2[is.finite(d2$x) & is.finite(d2$lfc), , drop = FALSE],
                     aes(x = x, y = lfc)) +
          geom_point(size = 0.7, alpha = 0.5, color = "grey30") +
          geom_hline(yintercept = 0, color = "red", linewidth = 0.4) +
          labs(x = x_lab_ma,
               y = x_lab, title = sprintf("%s: %s (MA)", model, method)) +
          theme_bw(base_size = 11)
        for (ext in c("png", "pdf")) {
          fn <- sprintf("ma_%s.%s", method, ext)
          ggsave(out_file(file.path("plots", fn)), p2,
                 width = 7.5, height = 5, dpi = if (ext == "png") 150 else 300)
        }
      }
    }
    if ("deseq2" %in% de_state$de_methods_run) {
      fn <- de_state$deseq2_output_file
      if (is.null(fn) || !nzchar(fn)) fn <- "de_deseq2_apeglm.tsv"
      de_deseq2 <- read_de(fn)
      deseq_lfc_xlab <- if (!is.null(de_state$deseq2_shrinkage) && isTRUE(de_state$deseq2_shrinkage$applied)) {
        "log2 fold change (apeglm-shrunk)"
      } else {
        "log2 fold change (MLE, unshrunken)"
      }
      plot_one(de_deseq2, "log2FoldChange", "padj", deseq_lfc_xlab, "deseq2")
    }
    if ("limma_voom" %in% de_state$de_methods_run) {
      de_voom <- read_de("de_limma_voom.tsv")
      plot_one(de_voom, "logFC", "padj", "log2 fold change (limma-voom)", "limma_voom")
    }
    if ("limma_trend" %in% de_state$de_methods_run) {
      de_trend <- read_de("de_limma_trend.tsv")
      plot_one(de_trend, "logFC", "padj", "log2 fold change (limma-trend)", "limma_trend")
    }
    if ("edger_ql" %in% de_state$de_methods_run) {
      de_edger <- read_de("de_edger_ql.tsv")
      plot_one(de_edger, "logFC", "padj", "log2 fold change (edgeR QL)", "edger_ql")
    }
  }

  status <- if (isTRUE(two_sample_mode)) {
    if (length(produced)) "ok (two-sample log2FC-only plots)" else "skipped (two-sample log2FC-only)"
  } else if (!has_feature("plots")) {
    "skipped (plots feature not requested)"
  } else if (!length(de_state$de_methods_run)) {
    "skipped (no DE tables to plot)"
  } else if (length(produced)) {
    "ok"
  } else {
    "skipped (no plots produced)"
  }

  plots_state <- list(
    stage = "plots",
    model = model,
    slug = slug,
    produced = unique(produced),
    status = status
  )
  modern_de_save_state(ctx$state_dir, "plots", plots_state)
  modern_de_write_stage_manifest(
    out_dir, "plots", model, slug,
    files = plots_state$produced,
    status = status,
    extra = list(features = as.list(features))
  )
  plots_state
}
