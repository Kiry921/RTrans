#!/usr/bin/env Rscript
# Rule: modern_de -- modern differential expression, gene set analyses and
# diagnostic plots for one model (independent of the legacy pipeline).
#
# Analyses (controlled by --features, comma separated):
#   deseq2       DESeq2 + apeglm LFC shrinkage
#   limma_voom   limma-voom
#   limma_trend  limma-trend on log2-CPM
#   fgsea        fast GSEA (MSigDB collections, default: H)
#   gsva         GSVA scores (MSigDB collections)
#   ssgsea       ssGSEA scores (MSigDB collections)
#   plots        volcano / MA plots for DE results
#
# Inputs: results/CPMs.tsv (normalized CPMs and filtered gene set), config
# samples table, raw counts files, cached species annotation.
# Outputs: results/models/<slug>/modern/*.tsv, plots/*.png|pdf, manifest.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
args <- parse_cli(.argv)

results_dir <- args[["results-dir"]]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- args[["species"]]
model <- args[["model"]]
slug <- args[["slug"]]
samples_file <- args[["samples"]]
if (is.null(samples_file)) samples_file <- "config/samples.tsv"
samples_abs <- if (grepl("^(/|[A-Za-z]:)", samples_file)) samples_file else file.path(root, samples_file)
features <- tolower(trimws(strsplit(if (is.null(args[["features"]])) "" else args[["features"]], ",")[[1]]))
features <- features[nzchar(features)]
gs_arg <- args[["gene-sets"]]
if (is.null(gs_arg) || grepl("^--", gs_arg)) {
  gene_set_collections <- "H"
} else if (toupper(trimws(as.character(gs_arg))) %in% c("", "NONE", "NULL", "NA", "TRUE", "FALSE")) {
  gene_set_collections <- character(0)
} else {
  gene_set_collections <- trimws(strsplit(as.character(gs_arg), ",")[[1]])
  gene_set_collections <- gene_set_collections[nzchar(gene_set_collections)]
}
if (any(vapply(list(model, slug), is.null, logical(1)))) stop("--model and --slug are required")
has_feature <- function(f) f %in% features
org <- organism_from_cli(args, root, species)

out_dir <- file.path(results_abs, "models", slug, "modern")
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
produced <- character()
out_file <- function(name) {
  p <- file.path(out_dir, name)
  produced <<- c(produced, name)
  p
}
log_msg("modern_de", sprintf("Model '%s' (slug=%s), organism=%s, features: %s", model, slug, org$code, paste(features, collapse = ", ")))

# ---- packages ---------------------------------------------------------------
need_pkgs <- c("data.table", "ggplot2", "ggrepel")
if (has_feature("deseq2")) need_pkgs <- c(need_pkgs, "DESeq2", "apeglm")
if (has_feature("limma_voom") || has_feature("limma_trend")) need_pkgs <- c(need_pkgs, "limma", "edgeR")
if ((has_feature("fgsea") || any(c("gsva", "ssgsea") %in% features)) && isTRUE(org$msigdb)) need_pkgs <- c(need_pkgs, "msigdbr")
if (has_feature("fgsea")) need_pkgs <- c(need_pkgs, "fgsea")
if (any(c("gsva", "ssgsea") %in% features)) need_pkgs <- c(need_pkgs, "GSVA")
for (p in unique(need_pkgs)) {
  if (!requireNamespace(p, quietly = TRUE)) stop(sprintf("Package %s is required for modern_de", p))
}
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ---- inputs: samples, model design, raw counts, CPMs -------------------------
samples <- read.delim(samples_abs, check.names = FALSE, stringsAsFactors = FALSE)
sample_ids <- as.character(samples[["Sample names"]])
rownames(samples) <- sample_ids

# Model definition: either a single predictor column or "~ A + B" / "A + B".
model_clean <- gsub("~", "", model, fixed = TRUE)
if (grepl("+", model_clean, fixed = TRUE)) {
  predictors <- trimws(strsplit(model_clean, "+", fixed = TRUE)[[1]])
} else {
  predictors <- trimws(model_clean)
}
missing_preds <- setdiff(predictors, colnames(samples))
if (length(missing_preds)) {
  stop("Predictor(s) not found in sample table: ", paste(missing_preds, collapse = ", "))
}

cpm_file <- file.path(results_abs, "CPMs.tsv")
legacy_cpm_available <- isTRUE(org$legacy) && file.exists(cpm_file)
if (legacy_cpm_available) {
  header_line <- readLines(cpm_file, n = 1)
  cpm_header_fields <- gsub('^"|"$', "", strsplit(header_line, "\t", fixed = TRUE)[[1]])
  sample_candidates <- cpm_header_fields
  missing_samples <- setdiff(sample_candidates, rownames(samples))
  if (length(missing_samples)) {
    stop("Samples from CPMs.tsv not found in sample table: ", paste(head(missing_samples), collapse = ", "))
  }
} else {
  sample_candidates <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
}

meta <- samples[sample_candidates, predictors, drop = FALSE]
for (cn in names(meta)) {
  v <- meta[[cn]]
  if (is.character(v)) {
    v <- trimws(v)
    v[v == ""] <- NA_character_
    meta[[cn]] <- v
  }
}
keep <- complete.cases(meta)
if (sum(keep) < 2) stop("Not enough samples with complete predictor values")
meta <- meta[keep, , drop = FALSE]
log_msg("modern_de", sprintf("Samples used: %d (dropped %d with NA predictors)", nrow(meta), sum(!keep)))

# Coerce predictor types. Numeric (incl. 0/1) are scaled by range (like legacy
# Normalize.predictors) so that coefficients correspond to the full observed
# range of the predictor; other columns become factors.
orig_predictors <- predictors
safe_predictors <- make.names(predictors, unique = TRUE)
meta2 <- as.data.frame(meta, check.names = FALSE)
colnames(meta2) <- safe_predictors
for (i in seq_along(predictors)) {
  v <- meta2[[i]]
  if (is.character(v) || is.factor(v)) {
    meta2[[i]] <- factor(v)
  } else {
    v <- as.numeric(v)
    rng <- diff(range(v, na.rm = TRUE))
    meta2[[i]] <- if (is.finite(rng) && rng > 0) v / rng else v
  }
}
design_formula <- as.formula(paste("~", paste(safe_predictors, collapse = " + ")))
design <- model.matrix(design_formula, data = meta2)
coef_name <- tail(colnames(design), 1)
two_sample_mode <- nrow(meta2) < 3L
if (two_sample_mode) {
  if (nrow(meta2) != 2L || length(unique(meta2[[1]])) != 2L) {
    stop("Not enough samples with complete predictor values (need >=3, or exactly 2 groups with 1 sample each for log2FC-only mode)")
  }
  log_msg("modern_de", "Only 2 samples (1 per group): descriptive log2FC-only mode (no p-values; DESeq2/limma skipped)")
}
log_msg("modern_de", sprintf("Design: ~ %s | coefficient of interest: %s",
                             paste(safe_predictors, collapse = " + "), coef_name))

use_samples <- rownames(meta2)
counts_cfg <- args[["counts-dir"]]
counts_suffix <- args[["counts-suffix"]]
counts_table <- args[["counts-table"]]

read_counts_full <- function(samples_keep) {
  if (!is.null(counts_table) && nzchar(counts_table) && counts_table != "null") {
    tab_path <- if (grepl("^(/|[A-Za-z]:)", counts_table)) counts_table else file.path(root, counts_table)
    raw <- data.table::fread(tab_path, data.table = FALSE, check.names = TRUE, showProgress = FALSE)
    gene_col <- as.character(raw[[1]])
    raw_mat <- as.matrix(raw[, -1, drop = FALSE])
    rownames(raw_mat) <- gene_col
    miss_cols <- setdiff(samples_keep, colnames(raw_mat))
    if (length(miss_cols)) stop("Samples not found in counts table: ", paste(miss_cols, collapse = ", "))
    out <- raw_mat[, samples_keep, drop = FALSE]
  } else {
    counts_dir <- if (is.null(counts_cfg)) "counts_data" else counts_cfg
    if (is.null(counts_suffix)) counts_suffix <- ".txt"
    counts_abs <- if (grepl("^(/|[A-Za-z]:)", counts_dir)) counts_dir else file.path(root, counts_dir)
    read_one <- function(sample) {
      f <- file.path(counts_abs, paste0(sample, counts_suffix))
      if (!file.exists(f)) stop("Counts file not found: ", f)
      d <- data.table::fread(f, header = FALSE, data.table = FALSE, showProgress = FALSE)
      v <- as.numeric(d[[2]])
      names(v) <- as.character(d[[1]])
      v
    }
    cols <- lapply(samples_keep, read_one)
    genes_all <- names(cols[[1]])
    cols <- lapply(cols, function(v) v[genes_all])
    out <- do.call(cbind, cols)
    rownames(out) <- genes_all
    colnames(out) <- samples_keep
  }
  storage.mode(out) <- "numeric"
  out[is.na(out)] <- 0
  round(out)
}

counts_full <- read_counts_full(use_samples)
cpm_mat <- NULL
if (legacy_cpm_available) {
  dt <- data.table::fread(cpm_file, sep = "\t", header = FALSE, skip = 1, data.table = FALSE,
                          check.names = FALSE, showProgress = FALSE)
  if (ncol(dt) == length(cpm_header_fields) + 1L) {
    genes_cpm <- as.character(dt[[1]])
    cpm_mat <- as.matrix(dt[, -1, drop = FALSE])
    cpm_cols <- cpm_header_fields
  } else if (ncol(dt) == length(cpm_header_fields)) {
    genes_cpm <- as.character(dt[[1]])
    cpm_mat <- as.matrix(dt[, -1, drop = FALSE])
    cpm_cols <- cpm_header_fields[-1]
  } else {
    stop(sprintf("Unexpected CPMs.tsv layout: %d columns vs %d header fields",
                 ncol(dt), length(cpm_header_fields)))
  }
  rownames(cpm_mat) <- genes_cpm
  colnames(cpm_mat) <- cpm_cols
  storage.mode(cpm_mat) <- "double"
  gene_set <- rownames(cpm_mat)
  counts_mat <- matrix(0, nrow = length(gene_set), ncol = length(use_samples),
                       dimnames = list(gene_set, use_samples))
  common_genes <- intersect(gene_set, rownames(counts_full))
  counts_mat[common_genes, use_samples] <- counts_full[common_genes, use_samples, drop = FALSE]
  log_msg("modern_de", sprintf("Using legacy Prepare CPMs.tsv (%d genes) for %s", nrow(cpm_mat), org$code))
} else {
  # Organism-independent path: filter genes and compute CPMs from raw counts.
  keep_genes <- rep(TRUE, nrow(counts_full))
  if (two_sample_mode) {
    keep_genes <- rowSums(counts_full) >= 10
  } else if (requireNamespace("edgeR", quietly = TRUE)) {
    keep_genes <- tryCatch(edgeR::filterByExpr(counts_full, design = design),
                           error = function(e) NULL)
    if (is.null(keep_genes) || !is.logical(keep_genes) || length(keep_genes) != nrow(counts_full)) {
      keep_genes <- rep(TRUE, nrow(counts_full))
    }
  }
  if (!any(keep_genes)) keep_genes <- rowSums(counts_full) > 0
  counts_work <- counts_full[keep_genes, , drop = FALSE]
  if (requireNamespace("edgeR", quietly = TRUE)) {
    cpm_mat <- edgeR::cpm(counts_work, log = FALSE)
  } else {
    lib <- pmax(colSums(counts_work), 1)
    cpm_mat <- sweep(counts_work, 2, lib, "/") * 1e6
  }
  counts_mat <- counts_work
  cpm_out <- data.frame(gene_id = rownames(cpm_mat), as.data.frame(cpm_mat, check.names = FALSE),
                        check.names = FALSE)
  data.table::fwrite(cpm_out, out_file("cpm_matrix.tsv"), sep = "\t")
  log_msg("modern_de", sprintf("Computed CPM matrix from raw counts for %s: %d genes x %d samples (filterByExpr)",
                               org$code, nrow(cpm_mat), ncol(cpm_mat)))
}

# Drop genes with zero counts across used samples for count-based methods
nz <- rowSums(counts_mat) > 0
log_msg("modern_de", sprintf("Raw counts matrix: %d genes x %d samples (%d zero genes dropped)",
                             nrow(counts_mat), ncol(counts_mat), sum(!nz)))
counts_nz <- counts_mat[nz, , drop = FALSE]

# Annotation for output tables
ann <- tryCatch(load_modern_annotation(root, org), error = function(e) {
  warning("Annotation table unavailable: ", conditionMessage(e))
  NULL
})
add_annotation <- function(df, gene_col = "gene_id") {
  if (is.null(ann) || !nrow(df)) return(df)
  idx <- match(as.character(df[[gene_col]]), ann$gene_id)
  df$symbol <- ann$symbol[idx]
  df$biotype <- ann$biotype[idx]
  df
}

# ---- gene set collections (MSigDB for model animals, cached sets otherwise) --
msig_species_name <- function(sp) {
  key <- tolower(sp)
  if (key %in% c("human", "hsa")) return("human")
  if (key %in% c("mouse", "mmu")) return("mouse")
  if (key %in% c("rat", "rno")) return("rat")
  if (key %in% c("fly", "dme")) return("fly")
  "human"
}
get_msigdb_sets <- function(collection, species_name) {
  if (!isTRUE(org$msigdb)) stop("MSigDB is not applicable to this organism profile")
  cache_rds <- file.path(out_dir, sprintf("msigdb_%s_%s.rds", msig_species_name(species), collection))
  if (file.exists(cache_rds)) return(readRDS(cache_rds))
  tab <- tryCatch(
    suppressMessages(suppressWarnings(
      msigdbr::msigdbr(species = msig_species_name(species), collection = collection)
    )),
    error = function(e) {
      stop(sprintf("msigdbr() failed for collection %s: %s", collection, conditionMessage(e)))
    }
  )
  tab <- as.data.frame(tab)
  if (!nrow(tab)) return(list())
  list(genes = split(tab$ensembl_gene, tab$gs_name),
       symbols = split(tab$gene_symbol, tab$gs_name),
       source = tab)
}

# Unified collection loader: cached TERM2GENE sets (plants/fungi/yeast and
# profile collections) or MSigDB (model animals only).  Returns genes keyed by
# term id plus optional readable names / symbols.
get_collection_sets <- function(collection, universe_genes) {
  coll <- load_gene_set_collection(root, org, collection)
  if (!is.null(coll)) {
    genes <- lapply(coll$terms, function(x) intersect(unique(x), universe_genes))
    names(genes) <- names(coll$terms)
    return(list(genes = genes, symbols = list(), names = coll$term_name,
                source = coll$file, kind = "cache"))
  }
  if (isTRUE(org$msigdb)) {
    raw <- get_msigdb_sets(collection, species)
    if (is.null(raw) || !length(raw$genes)) return(NULL)
    return(list(genes = raw$genes, symbols = raw$symbols, names = NULL,
                source = "msigdbr", kind = "msigdb"))
  }
  NULL
}

collection_status_rows <- list()
record_collection_status <- function(analysis, collection, status, n_sets = 0L,
                                     n_genes = 0L, source = "") {
  collection_status_rows[[length(collection_status_rows) + 1L]] <<- data.frame(
    analysis = analysis, collection = collection, n_sets = as.integer(n_sets),
    n_genes = as.integer(n_genes), status = status, source = source,
    stringsAsFactors = FALSE)
}

# ---- analysis outputs registry ----------------------------------------------
de_results_store <- list()

# ---- two-sample descriptive log2FC (no replicates: no p-values) ---------------
two_sample_de <- NULL
if (two_sample_mode) {
  v <- meta2[[1]]
  if (is.factor(v)) {
    lv <- levels(v)
    i1 <- which(v == lv[1]); i2 <- which(v == lv[2])
    grp1 <- lv[1]; grp2 <- lv[2]
  } else {
    u <- sort(unique(v))
    i1 <- which(v == u[1]); i2 <- which(v == u[2])
    grp1 <- as.character(u[1]); grp2 <- as.character(u[2])
  }
  s1 <- rownames(meta2)[i1][1]; s2 <- rownames(meta2)[i2][1]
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
  de_two <- add_annotation(de_two)
  de_two <- de_two[order(-abs(de_two$log2FoldChange)), , drop = FALSE]
  fwrite(de_two, out_file("de_log2fc_only.tsv"), sep = "\t")
  p_ts <- ggplot2::ggplot(de_two[is.finite(de_two$baseMean) & is.finite(de_two$log2FoldChange), , drop = FALSE],
                          ggplot2::aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    ggplot2::geom_point(size = 0.6, alpha = 0.6, colour = "grey35") +
    ggplot2::geom_hline(yintercept = c(-1, 1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    ggplot2::labs(x = "log10(baseMean + 1)", y = "log2 fold change",
                  title = sprintf("%s: log2FC only (2 samples, 1 vs 1)", model),
                  subtitle = sprintf("%s vs %s; p-values not computed (no replicates)", grp2, grp1)) +
    ggplot2::theme_bw(base_size = 11)
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(out_file(file.path("plots", paste0("log2fc_only.", ext))), p_ts,
                    width = 7.5, height = 5.5, dpi = if (ext == "png") 150 else 300)
  }
  log_msg("modern_de", sprintf("Two-sample log2FC table saved: %d genes (%s vs %s; no p-values)",
                               nrow(de_two), grp2, grp1))
  two_sample_de <- de_two
  if (has_feature("fgsea")) record_collection_status("fgsea", "all", "skipped (two-sample log2FC-only mode)")
  if (any(c("gsva", "ssgsea") %in% features)) record_collection_status("gsva", "all", "skipped (two-sample log2FC-only mode)")
}

# ---- DESeq2 ------------------------------------------------------------------
if (has_feature("deseq2") && !two_sample_mode) {
  log_msg("modern_de", "Running DESeq2 + apeglm ...")
  t0 <- Sys.time()
  suppressPackageStartupMessages({ library(DESeq2); library(apeglm) })
  dds <- DESeqDataSetFromMatrix(countData = counts_nz, colData = meta2, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  rn <- resultsNames(dds)
  coef_dds <- tail(rn, 1)
  res_mle <- results(dds, name = coef_dds, alpha = 0.05)
  res_shr <- tryCatch(
    suppressMessages(lfcShrink(dds, coef = coef_dds, type = "apeglm", quiet = TRUE)),
    error = function(e) {
      warning("apeglm lfcShrink failed (", conditionMessage(e), "); using MLE log2FC")
      res_mle
    }
  )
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
  de_deseq2 <- add_annotation(de_deseq2)
  de_deseq2 <- de_deseq2[order(is.na(de_deseq2$padj), de_deseq2$padj), , drop = FALSE]
  fwrite(de_deseq2, out_file("de_deseq2_apeglm.tsv"), sep = "\t")
  de_results_store[["deseq2"]] <- de_deseq2
  log_msg("modern_de", sprintf("DESeq2 done in %.1f sec (%d genes, %d padj<0.05)",
                               as.numeric(difftime(Sys.time(), t0, units = "secs")),
                               nrow(de_deseq2), sum(de_deseq2$padj < 0.05, na.rm = TRUE)))
}

# ---- limma-voom / limma-trend ------------------------------------------------
if ((has_feature("limma_voom") || has_feature("limma_trend")) && !two_sample_mode) {
  suppressPackageStartupMessages({ library(limma); library(edgeR) })
  dge <- DGEList(counts = counts_nz)
  dge <- calcNormFactors(dge, method = "TMM")
  if (has_feature("limma_voom")) {
    log_msg("modern_de", "Running limma-voom ...")
    t0 <- Sys.time()
    v <- voom(dge, design, plot = FALSE)
    fit <- lmFit(v, design)
    fit <- eBayes(fit, robust = TRUE)
    tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
    de_voom <- data.frame(gene_id = rownames(tt), AveExpr = tt$AveExpr,
                          logFC = tt$logFC, t = tt$t, pvalue = tt$P.Value,
                          padj = tt$adj.P.Val, B = tt$B, stringsAsFactors = FALSE)
    de_voom <- add_annotation(de_voom)
    de_voom <- de_voom[order(is.na(de_voom$padj), de_voom$padj), , drop = FALSE]
    fwrite(de_voom, out_file("de_limma_voom.tsv"), sep = "\t")
    de_results_store[["limma_voom"]] <- de_voom
    log_msg("modern_de", sprintf("limma-voom done in %.1f sec (%d padj<0.05)",
                                 as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                 sum(de_voom$padj < 0.05, na.rm = TRUE)))
  }
  if (has_feature("limma_trend")) {
    log_msg("modern_de", "Running limma-trend ...")
    t0 <- Sys.time()
    logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
    fit_t <- lmFit(logcpm, design)
    fit_t <- eBayes(fit_t, trend = TRUE, robust = TRUE)
    tt <- topTable(fit_t, coef = coef_name, number = Inf, sort.by = "none")
    de_trend <- data.frame(gene_id = rownames(tt), AveExpr = tt$AveExpr,
                           logFC = tt$logFC, t = tt$t, pvalue = tt$P.Value,
                           padj = tt$adj.P.Val, B = tt$B, stringsAsFactors = FALSE)
    de_trend <- add_annotation(de_trend)
    de_trend <- de_trend[order(is.na(de_trend$padj), de_trend$padj), , drop = FALSE]
    fwrite(de_trend, out_file("de_limma_trend.tsv"), sep = "\t")
    de_results_store[["limma_trend"]] <- de_trend
    log_msg("modern_de", sprintf("limma-trend done in %.1f sec (%d padj<0.05)",
                                 as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                 sum(de_trend$padj < 0.05, na.rm = TRUE)))
  }
}

# ---- volcano / MA plots ------------------------------------------------------
if (has_feature("plots") && !two_sample_mode && length(de_results_store)) {
  suppressPackageStartupMessages(library(ggrepel))
  plot_one <- function(df, lfc_col, p_col, x_lab, method) {
    d <- data.frame(lfc = df[[lfc_col]], padj = df[[p_col]], gene = df$gene_id,
                    symbol = if ("symbol" %in% names(df)) df$symbol else NA,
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
    if ("baseMean" %in% names(df) || "AveExpr" %in% names(df)) {
      xval <- if ("baseMean" %in% names(df)) log10(df$baseMean + 1) else df$AveExpr
      d2 <- data.frame(x = xval, lfc = df[[lfc_col]])
      p2 <- ggplot(d2[is.finite(d2$x) & is.finite(d2$lfc), , drop = FALSE],
                   aes(x = x, y = lfc)) +
        geom_point(size = 0.7, alpha = 0.5, color = "grey30") +
        geom_hline(yintercept = 0, color = "red", linewidth = 0.4) +
        labs(x = if ("baseMean" %in% names(df)) "log10(baseMean + 1)" else "AveExpr",
             y = x_lab, title = sprintf("%s: %s (MA)", model, method)) +
        theme_bw(base_size = 11)
      for (ext in c("png", "pdf")) {
        fn <- sprintf("ma_%s.%s", method, ext)
        ggsave(out_file(file.path("plots", fn)), p2,
               width = 7.5, height = 5, dpi = if (ext == "png") 150 else 300)
      }
    }
  }
  if (!is.null(de_results_store$deseq2)) {
    plot_one(de_results_store$deseq2, "log2FoldChange", "padj", "log2 fold change (apeglm)", "deseq2")
  }
  if (!is.null(de_results_store$limma_voom)) {
    plot_one(de_results_store$limma_voom, "logFC", "padj", "log2 fold change (limma-voom)", "limma_voom")
  }
  if (!is.null(de_results_store$limma_trend)) {
    plot_one(de_results_store$limma_trend, "logFC", "padj", "log2 fold change (limma-trend)", "limma_trend")
  }
}

# Ranked statistic for GSEA: prefer limma-voom, else DESeq2.
rank_stats_ensg <- function() {
  if (!is.null(de_results_store$limma_voom)) {
    d <- de_results_store$limma_voom
    v <- setNames(d$t, d$gene_id)
  } else if (!is.null(de_results_store$deseq2)) {
    d <- de_results_store$deseq2
    v <- setNames(d$stat, d$gene_id)
  } else {
    return(NULL)
  }
  v <- v[is.finite(v)]
  v <- v[order(-abs(v))]
  v <- v[!duplicated(names(v))]
  sort(v, decreasing = TRUE)
}

# ---- fgsea -------------------------------------------------------------------
if (has_feature("fgsea") && !two_sample_mode) {
  suppressPackageStartupMessages(library(fgsea))
  stats <- rank_stats_ensg()
  if (is.null(stats) || length(stats) < 100) {
    warning("No suitable DE ranking available for fgsea; skipping")
  } else {
    for (gs in gene_set_collections) {
      log_msg("modern_de", sprintf("Running fgsea for collection %s ...", gs))
      sets_raw <- get_collection_sets(gs, names(stats))
      if (is.null(sets_raw) || !length(sets_raw$genes)) {
        warning("Collection not available for this organism: ", gs)
        record_collection_status("fgsea", gs, "skipped (collection not available)")
        next
      }
      sets <- lapply(sets_raw$genes, function(x) intersect(unique(x), names(stats)))
      sizes <- lengths(sets)
      min_sz <- if (identical(sets_raw$kind, "msigdb") || startsWith(gs, "go")) 15L else 5L
      sets <- sets[sizes >= min_sz & sizes <= 500]
      if (!length(sets)) {
        warning("No gene sets of suitable size in ", gs)
        record_collection_status("fgsea", gs, sprintf("skipped (no sets of size %d-500)", min_sz), 0L, 0L,
                                 if (is.null(sets_raw$source)) "" else sets_raw$source)
        next
      }
      set.seed(42)
      fg <- fgsea::fgsea(pathways = sets, stats = stats, minSize = min_sz, maxSize = 500,
                         eps = 0, nPermSimple = 10000)
      fg <- as.data.frame(fg)
      fg$pathway <- as.character(fg$pathway)
      fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
      if (identical(sets_raw$kind, "cache")) {
        pn <- unname(sets_raw$names[fg$pathway])
        fg$pathway_name <- ifelse(is.na(pn) | !nzchar(pn), fg$pathway, pn)
      } else {
        fg$pathway_name <- sub("^[A-Z0-9]+_", "", fg$pathway)
      }
      if (!is.null(ann) && length(sets_raw$symbols)) {
        idx <- match(fg$pathway, names(sets_raw$genes))
        sym <- vapply(sets_raw$symbols[names(sets_raw$genes)[idx]], function(x) paste(unique(x), collapse = ";"), character(1))
        fg$genes <- unname(sym)
      }
      fg <- fg[, c(intersect(c("pathway", "pathway_name"), names(fg)),
                   setdiff(names(fg), c("pathway", "pathway_name"))), drop = FALSE]
      fg <- fg[order(fg$padj, fg$pval), , drop = FALSE]
      fwrite(fg, out_file(sprintf("fgsea_%s.tsv", gsub("[^A-Za-z0-9]+", "_", gs))), sep = "\t")
      record_collection_status("fgsea", gs, "ok", length(sets), length(unique(unlist(sets))),
                               if (is.null(sets_raw$source)) "" else as.character(sets_raw$source))
      log_msg("modern_de", sprintf("fgsea %s: %d sets tested, %d padj<0.25", gs, nrow(fg), sum(fg$padj < 0.25, na.rm = TRUE)))
    }
  }
}

# ---- GSVA / ssGSEA -----------------------------------------------------------
if (any(c("gsva", "ssgsea") %in% features) && !two_sample_mode) {
  suppressPackageStartupMessages(library(GSVA))
  expr <- log2(cpm_mat[, rownames(meta2), drop = FALSE] + 1)
  for (gs in gene_set_collections) {
    sets_raw <- get_collection_sets(gs, rownames(expr))
    if (is.null(sets_raw) || !length(sets_raw$genes)) {
      record_collection_status("gsva", gs, "skipped (collection not available)")
      next
    }
    sets <- lapply(sets_raw$genes, function(x) intersect(unique(x), rownames(expr)))
    sizes <- lengths(sets)
    min_sz <- if (identical(sets_raw$kind, "msigdb") || startsWith(gs, "go")) 15L else 5L
    sets <- sets[sizes >= min_sz & sizes <= 500]
    if (!length(sets)) {
      record_collection_status("gsva", gs, sprintf("skipped (no sets of size %d-500)", min_sz))
      next
    }
    if (has_feature("ssgsea")) {
      log_msg("modern_de", sprintf("Running ssGSEA for collection %s ...", gs))
      t0 <- Sys.time()
      param <- ssgseaParam(exprData = expr, geneSets = sets, minSize = min_sz, maxSize = 500,
                           normalize = TRUE, verbose = FALSE)
      sc <- gsva(param, verbose = FALSE)
      df <- data.frame(gene_set = rownames(sc), as.data.frame(sc, check.names = FALSE),
                       check.names = FALSE, stringsAsFactors = FALSE)
      fwrite(df, out_file(sprintf("ssgsea_%s.tsv", gsub("[^A-Za-z0-9]+", "_", gs))), sep = "\t")
      log_msg("modern_de", sprintf("ssGSEA %s done in %.1f sec", gs, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
    if (has_feature("gsva")) {
      log_msg("modern_de", sprintf("Running GSVA for collection %s ...", gs))
      t0 <- Sys.time()
      param <- gsvaParam(exprData = expr, geneSets = sets, minSize = min_sz, maxSize = 500,
                         kcdf = "Gaussian", verbose = FALSE)
      sc <- gsva(param, verbose = FALSE)
      df <- data.frame(gene_set = rownames(sc), as.data.frame(sc, check.names = FALSE),
                       check.names = FALSE, stringsAsFactors = FALSE)
      fwrite(df, out_file(sprintf("gsva_%s.tsv", gsub("[^A-Za-z0-9]+", "_", gs))), sep = "\t")
      log_msg("modern_de", sprintf("GSVA %s done in %.1f sec", gs, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
}

# ---- manifest ----------------------------------------------------------------
collection_status_df <- if (length(collection_status_rows)) do.call(rbind, collection_status_rows) else data.frame()
write_manifest(
  file.path(out_dir, "modern_de.manifest.json"),
  step = "modern_de",
  model = model,
  files = as.list(produced),
  extra = list(
    slug = slug,
    organism = org$code,
    organism_name = if (is.null(org$name)) "" else as.character(org$name),
    method = if (two_sample_mode) "two_sample_log2fc_only" else "deseq2/limma",
    n_samples_used = nrow(meta2),
    features = as.list(features),
    gene_sets = as.list(gene_set_collections),
    predictors = as.list(orig_predictors),
    coefficient = coef_name,
    samples_used = as.list(rownames(meta2)),
    collections = if (nrow(collection_status_df)) split(collection_status_df, seq_len(nrow(collection_status_df))) else list(),
    created_files = as.list(produced)
  )
)
log_msg("modern_de", sprintf("Done: %d files in %s", length(produced), out_dir))
