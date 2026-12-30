#!/usr/bin/env Rscript
# Rule: wgcna -- full WGCNA co-expression module analysis.
#
# Inputs: results/CPMs.tsv, WGCNA groups/traits table (TSV: first column
# "Sample names", other columns = traits; binary groups should be coded 0/1 or
# two-level factors), cached species annotation.
# Outputs: results/wgcna/* (soft threshold, modules, eigengenes, module-trait
# correlations, hub genes, plots, manifest).

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "count_cache.R"))
args <- parse_cli(.argv)

results_dir <- args[["results-dir"]]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- args[["species"]]
groups_file <- args[["groups"]]
if (is.null(groups_file) || !nzchar(groups_file) || groups_file == "null") stop("--groups table is required for WGCNA")
groups_abs <- if (grepl("^(/|[A-Za-z]:)", groups_file)) groups_file else file.path(root, groups_file)
if (!file.exists(groups_abs)) stop("WGCNA groups file not found: ", groups_abs)
max_genes <- if (is.null(args[["max-genes"]])) 5000L else as.integer(args[["max-genes"]])
min_module_size <- if (is.null(args[["min-module-size"]])) 30L else as.integer(args[["min-module-size"]])
merge_cut <- if (is.null(args[["merge-cut"]])) 0.25 else as.numeric(args[["merge-cut"]])
n_threads <- if (is.null(args[["threads"]])) 1L else as.integer(args[["threads"]])
n_hub <- if (is.null(args[["hub-n"]])) 10L else as.integer(args[["hub-n"]])
org <- organism_from_cli(args, root, species)

out_dir <- file.path(results_abs, "wgcna")
# Remove stale WGCNA outputs from previous runs/configs before writing new ones.
clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
produced <- character()
out_file <- function(name) {
  p <- file.path(out_dir, name)
  produced <<- c(produced, name)
  p
}

for (p in c("WGCNA", "ggplot2", "data.table")) {
  if (!requireNamespace(p, quietly = TRUE)) stop(sprintf("Package %s is required for WGCNA step", p))
}
suppressPackageStartupMessages({ library(WGCNA); library(ggplot2); library(data.table) })
options(stringsAsFactors = FALSE)
# WGCNA's allowWGCNAThreads() requires nThreads >= 2; for a single requested
# thread explicitly disable its threading support instead of passing 1.
if (is.na(n_threads) || n_threads < 2L) {
  n_threads <- 1L
  suppressWarnings(try(disableWGCNAThreads(), silent = TRUE))
} else {
  allowWGCNAThreads(nThreads = n_threads)
}

log_msg("wgcna", sprintf("Loading traits and CPMs (max genes=%d, minModuleSize=%d, mergeCutHeight=%.2f)",
                         max_genes, min_module_size, merge_cut))
traits <- read.delim(groups_abs, check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(traits) < 2) stop("WGCNA groups table must contain 'Sample names' and at least one trait column")
rownames(traits) <- as.character(traits[[1]])
traits <- traits[, -1, drop = FALSE]

# CPM source: legacy Prepare output (CPMs.tsv) when present, otherwise compute
# CPM from validated raw counts using the sample table (non-legacy organisms).
counts_cache_mode <- resolve_counts_cache_mode(args, default = "auto")
counts_cache_auto_max_bytes <- resolve_counts_cache_auto_max_bytes(args)
counts_cache <- list(
  status = "not_used",
  mode = "n/a",
  enabled = FALSE,
  reason = "legacy Prepare CPMs.tsv used instead of validated raw counts"
)
cpm_file <- file.path(results_abs, "CPMs.tsv")
if (file.exists(cpm_file)) {
  cpm_source <- "CPMs.tsv"
  cpm <- read_cpms_matrix(cpm_file)
  cpm_mat <- cpm$mat
  common_samples <- intersect(rownames(traits), colnames(cpm_mat))
} else {
  samples_file <- args[["samples"]]
  if (is.null(samples_file) || !nzchar(samples_file) || samples_file == "null") {
    stop("--samples is required for WGCNA when results/CPMs.tsv is absent")
  }
  samples_abs <- resolve_counts_path(root, samples_file)
  if (!file.exists(samples_abs)) stop("Sample table not found: ", samples_abs)
  samples <- read.delim(samples_abs, check.names = FALSE, stringsAsFactors = FALSE)
  if (!("Sample names" %in% colnames(samples))) stop("Sample table has no 'Sample names' column: ", samples_abs)
  sample_ids <- trimws(as.character(samples[["Sample names"]]))
  common_samples <- intersect(rownames(traits), sample_ids)
  if (length(common_samples) < 5) {
    stop("Fewer than 5 samples match between WGCNA groups and sample table (", samples_abs, ")")
  }
  counts_cfg <- args[["counts-dir"]]
  counts_suffix <- args[["counts-suffix"]]
  counts_table <- args[["counts-table"]]
  merge_sep <- normalize_merge_separator(args[["merge-separator"]], default = ",")
  fractional_policy <- normalize_fractional_policy(args[["fractional-policy"]])
  counts <- read_counts_validated_cached(
    common_samples, root,
    counts_dir = counts_cfg,
    counts_suffix = counts_suffix,
    counts_table = counts_table,
    merge_sep = merge_sep,
    fractional_policy = fractional_policy,
    context = "wgcna",
    cache_mode = counts_cache_mode,
    auto_max_bytes = counts_cache_auto_max_bytes
  )
  counts_cache <- attr(counts, "counts_cache")
  if (is.null(counts_cache)) {
    counts_cache <- list(status = "disabled", mode = counts_cache_mode, enabled = FALSE)
  }
  log_msg("wgcna", sprintf("Counts cache: %s", counts_cache_log_line(counts_cache)))
  counts_validation <- attr(counts, "counts_validation")
  if (is.null(counts_validation)) {
    counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L,
                                                       action = "none", examples = list()))
  }
  counts_validation$merge_separator <- merge_sep
  counts_validation$merge_precedence <- "direct_file_over_merged_parts"
  fc <- counts_validation$fractional_counts
  if (!is.null(fc) && isTRUE(as.integer(fc$n_affected) > 0L)) {
    log_msg("wgcna", sprintf("Fractional counts: policy=%s, affected=%d of %d values (rounded/recorded)",
                             fc$policy, fc$n_affected, fc$n_values))
  }
  log_msg("wgcna", sprintf("Counts validation: merge_separator=%s, fractional policy=%s (affected=%d)",
                           if (nzchar(merge_sep)) paste0("'", merge_sep, "'") else "disabled",
                           fc$policy, fc$n_affected))
  cpm_mat <- compute_cpm_matrix(counts, log = FALSE)
  cpm_source <- if (!is.null(counts_table) && nzchar(counts_table) && counts_table != "null") {
    counts_table
  } else if (!is.null(counts_cfg) && nzchar(counts_cfg)) counts_cfg else "counts_data"
  log_msg("wgcna", sprintf("Computed CPM matrix from raw counts for %s: %d genes x %d samples",
                           org$code, nrow(cpm_mat), ncol(cpm_mat)))
}
if (length(common_samples) < 5) stop("Fewer than 5 samples match between WGCNA groups and expression matrix")
traits <- traits[common_samples, , drop = FALSE]
traits_num <- as.data.frame(lapply(traits, function(v) {
  if (is.character(v) || is.factor(v)) {
    f <- factor(v)
    if (nlevels(f) != 2) stop("Trait must be numeric or a two-level factor to be encoded as 0/1")
    return(as.numeric(f) - 1)
  }
  as.numeric(v)
}), check.names = FALSE)
rownames(traits_num) <- common_samples
log_msg("wgcna", sprintf("Samples: %d | traits: %s", length(common_samples), paste(colnames(traits_num), collapse = ", ")))

expr_log <- log2(cpm_mat[, common_samples, drop = FALSE] + 1)
gene_mad <- apply(expr_log, 1, stats::mad)
gene_mad <- gene_mad[is.finite(gene_mad) & gene_mad > 0]
n_sel <- min(max_genes, length(gene_mad))
sel_genes <- names(sort(gene_mad, decreasing = TRUE))[seq_len(n_sel)]
datExpr <- t(expr_log[sel_genes, common_samples, drop = FALSE])
log_msg("wgcna", sprintf("Selected top %d variable genes", ncol(datExpr)))

gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
  traits_num <- traits_num[rownames(datExpr), , drop = FALSE]
  log_msg("wgcna", sprintf("After goodSamplesGenes: %d samples x %d genes", nrow(datExpr), ncol(datExpr)))
}

# ---- soft threshold ----------------------------------------------------------
powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "unsigned",
                         verbose = 0, blockSize = max(2000, ncol(datExpr)))
fit <- sft$fitIndices
fit_tab <- data.frame(
  power = fit$Power,
  SFT.R.sq = round(fit$SFT.R.sq, 3),
  slope = round(fit$slope, 3),
  mean.k. = round(fit$mean.k., 3),
  median.k. = round(fit$median.k., 3),
  max.k. = round(fit$max.k., 3)
)
fwrite(fit_tab, out_file("soft_threshold.tsv"), sep = "\t")

fit_signed <- -sign(fit$slope) * fit$SFT.R.sq
cand <- which(fit_signed >= 0.85)
power <- if (length(cand)) fit$Power[min(cand)] else fit$Power[which.max(fit_signed)]
if (is.na(power) || power < 1) power <- 6
log_msg("wgcna", sprintf("Selected soft-threshold power: %d (scale-free R^2 = %.2f)", power, max(fit_signed, na.rm = TRUE)))

p_sft <- ggplot(fit_tab, aes(x = power, y = SFT.R.sq)) +
  geom_hline(yintercept = 0.85, linetype = "dashed", color = "red") +
  geom_point(color = "#1f77b4") +
  geom_text(aes(label = power), size = 2.6, vjust = -0.8) +
  labs(x = "Soft-threshold power", y = "Scale-free topology model fit (signed R^2)",
       title = sprintf("WGCNA soft-threshold selection (chosen power = %d)", power)) +
  ylim(-1, 1) + theme_bw(base_size = 11)
ggsave(out_file("soft_threshold.png"), p_sft, width = 7, height = 5, dpi = 150)
ggsave(out_file("soft_threshold.pdf"), p_sft, width = 7, height = 5)

# ---- network construction & modules -----------------------------------------
log_msg("wgcna", "Building network and detecting modules (blockwiseModules) ...")
t0 <- Sys.time()
net <- blockwiseModules(
  datExpr, power = power, networkType = "unsigned", TOMType = "unsigned",
  corType = "pearson", minModuleSize = min_module_size, mergeCutHeight = merge_cut,
  numericLabels = TRUE, pamRespectsDendro = FALSE, saveTOMs = FALSE,
  maxBlockSize = max(5000, ncol(datExpr) + 1), nThreads = n_threads,
  verbose = 0, randomSeed = 42
)
module_labels <- net$colors
module_colors <- labels2colors(module_labels)
names(module_colors) <- colnames(datExpr)
n_modules <- length(unique(module_colors))
log_msg("wgcna", sprintf("Modules detected: %d (grey=%d genes) in %.1f sec",
                         n_modules, sum(module_colors == "grey"),
                         as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# ---- eigengenes --------------------------------------------------------------
MEs <- orderMEs(moduleEigengenes(datExpr, module_colors, excludeGrey = FALSE)$eigengenes)
ME_tab <- data.frame(sample = rownames(MEs), MEs, check.names = FALSE)
fwrite(ME_tab, out_file("module_eigengenes.tsv"), sep = "\t")
MEs_nogrey <- MEs[, colnames(MEs) != "MEgrey", drop = FALSE]

# ---- module-trait correlations ------------------------------------------------
cor_rows <- list()
for (me in colnames(MEs_nogrey)) {
  for (tr in colnames(traits_num)) {
    ok <- is.finite(MEs_nogrey[[me]]) & is.finite(traits_num[[tr]])
    if (sum(ok) < 4) next
    ct <- suppressWarnings(stats::cor.test(MEs_nogrey[[me]][ok], traits_num[[tr]][ok], method = "pearson"))
    cor_rows[[length(cor_rows) + 1L]] <- data.frame(
      module = sub("^ME", "", me), trait = tr,
      cor = unname(ct$estimate), pvalue = ct$p.value,
      n = sum(ok), stringsAsFactors = FALSE
    )
  }
}
module_trait <- if (length(cor_rows)) do.call(rbind, cor_rows) else data.frame()
if (nrow(module_trait)) {
  module_trait$padj <- p.adjust(module_trait$pvalue, method = "BH")
  module_trait$n_genes <- vapply(module_trait$module, function(m) sum(module_colors == m), integer(1))
  module_trait <- module_trait[order(module_trait$pvalue), , drop = FALSE]
  fwrite(module_trait, out_file("module_trait_correlations.tsv"), sep = "\t")

  cor_mat <- matrix(NA_real_, nrow = length(unique(module_trait$module)), ncol = ncol(traits_num),
                    dimnames = list(unique(module_trait$module), colnames(traits_num)))
  p_mat <- cor_mat
  for (i in seq_len(nrow(module_trait))) {
    cor_mat[module_trait$module[i], module_trait$trait[i]] <- module_trait$cor[i]
    p_mat[module_trait$module[i], module_trait$trait[i]] <- module_trait$pvalue[i]
  }
  text_mat <- matrix(sprintf("%.2f\n(%.1e)", cor_mat, p_mat), nrow = nrow(cor_mat), dimnames = dimnames(cor_mat))
  for (ext in c("png", "pdf")) {
    fn <- out_file(sprintf("module_trait_heatmap.%s", ext))
    if (ext == "png") grDevices::png(fn, width = 1000, height = max(500, 120 + 40 * nrow(cor_mat)), res = 110)
    else grDevices::pdf(fn, width = 9, height = max(5, 2 + 0.8 * nrow(cor_mat)))
    WGCNA::labeledHeatmap(Matrix = cor_mat, xLabels = colnames(cor_mat), yLabels = rownames(cor_mat),
                          ySymbols = rownames(cor_mat), colorLabels = FALSE,
                          colors = WGCNA::blueWhiteRed(50), textMatrix = text_mat,
                          setStdMargins = FALSE, cex.text = 0.6, zlim = c(-1, 1),
                          main = "Module-trait relationships")
    grDevices::dev.off()
  }
}

# ---- dendrogram & eigengene heatmap -------------------------------------------
for (ext in c("png", "pdf")) {
  fn <- out_file(sprintf("module_dendrogram.%s", ext))
  if (ext == "png") grDevices::png(fn, width = 1800, height = 900, res = 150)
  else grDevices::pdf(fn, width = 12, height = 6)
  WGCNA::plotDendroAndColors(net$dendrograms[[1]], module_colors[net$blockGenes[[1]]],
                             "Module colors", dendroLabels = FALSE, hang = 0.03,
                             addGuide = TRUE, guideHang = 0.05,
                             main = "Gene dendrogram and module colors")
  grDevices::dev.off()
}
if (ncol(MEs_nogrey) > 1) {
  for (ext in c("png", "pdf")) {
    fn <- out_file(sprintf("eigengene_heatmap.%s", ext))
    if (ext == "png") grDevices::png(fn, width = 1400, height = 1000, res = 130)
    else grDevices::pdf(fn, width = 10, height = 7.5)
    WGCNA::plotEigengeneNetworks(MEs_nogrey, "Eigengene adjacency heatmap",
                                 marHeatmap = c(3, 4, 2, 2), plotDendrograms = FALSE,
                                 xLabelsAngle = 90)
    grDevices::dev.off()
  }
}

# ---- gene assignments & hub genes --------------------------------------------
kME <- WGCNA::signedKME(datExpr, MEs)
gene_assign <- data.frame(
  gene_id = colnames(datExpr),
  module = module_colors[colnames(datExpr)],
  module_label = module_labels[colnames(datExpr)],
  own_kME = vapply(seq_len(ncol(datExpr)), function(j) kME[j, paste0("kME", module_colors[colnames(datExpr)[j]])], numeric(1)),
  stringsAsFactors = FALSE
)
ann <- tryCatch(load_modern_annotation(root, org), error = function(e) {
  warning("Annotation table unavailable for WGCNA: ", conditionMessage(e))
  NULL
})
if (!is.null(ann) && nrow(ann)) {
  ann$symbol <- if ("symbol" %in% names(ann)) as.character(ann$symbol) else NA_character_
  ann$description <- if ("description" %in% names(ann)) as.character(ann$description) else NA_character_
  idx <- match(gene_assign$gene_id, as.character(ann$gene_id))
  gene_assign$symbol <- ann$symbol[idx]
  gene_assign$description <- ann$description[idx]
  gene_assign <- gene_assign[, c("gene_id", "symbol", "module", "module_label", "own_kME", "description"), drop = FALSE]
}
gene_assign <- gene_assign[order(gene_assign$module, -abs(gene_assign$own_kME)), , drop = FALSE]
fwrite(gene_assign, out_file("module_assignments.tsv"), sep = "\t")

hub_rows <- list()
for (m in setdiff(sort(unique(gene_assign$module)), "grey")) {
  sub <- gene_assign[gene_assign$module == m, , drop = FALSE]
  sub <- head(sub[order(-abs(sub$own_kME)), , drop = FALSE], n_hub)
  if (nrow(sub)) {
    sub$rank <- seq_len(nrow(sub))
    hub_rows[[length(hub_rows) + 1L]] <- sub
  }
}
hub_tab <- if (length(hub_rows)) do.call(rbind, hub_rows) else data.frame()
if (nrow(hub_tab)) {
  rownames(hub_tab) <- NULL
  fwrite(hub_tab, out_file("hub_genes.tsv"), sep = "\t")
}

# ---- manifest -----------------------------------------------------------------
write_manifest(
  file.path(out_dir, "wgcna.manifest.json"),
  step = "wgcna",
  files = as.list(produced),
  extra = list(
    species = species,
    organism = org$code,
    cpm_source = cpm_source,
    counts_validation = if (exists("counts_validation")) counts_validation else NA_character_,
    counts_cache = counts_cache,
    samples = as.list(rownames(datExpr)),
    traits = as.list(colnames(traits_num)),
    n_input_genes = nrow(cpm_mat),
    n_selected_genes = ncol(datExpr),
    max_genes = max_genes,
    min_module_size = min_module_size,
    merge_cut_height = merge_cut,
    soft_power = power,
    scale_free_r2 = max(fit_signed, na.rm = TRUE),
    n_modules = n_modules,
    modules = as.list(sort(unique(module_colors)))
  )
)
log_msg("wgcna", sprintf("Done: %d files in %s", length(produced), out_dir))
