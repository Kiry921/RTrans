#!/usr/bin/env Rscript
# Exploratory transcript-level differential expression and transcript-usage
# analysis from a declared transcript count matrix.  DRIMSeq/DEXSeq/stageR are
# not required for this exploratory mode; results are explicitly labelled as
# limma transcript/usage exploratory, not a Dirichlet-multinomial DTU test.
# If no transcript count matrix is configured, the step writes an explicit
# unavailable status instead of fabricating counts.

suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
  library(limma)
  library(data.table)
  library(rtracklayer)
  library(GenomicAlignments)
  library(parallel)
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
out_dir <- get_arg("--out-dir", file.path(results_dir, "isoform_dtu"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cache_counts_name <- "transcript_counts.tsv.gz"
for (f in list.files(out_dir, full.names = TRUE)) {
  if (basename(f) != cache_counts_name) unlink(f, recursive = TRUE)
}

# Exploratory labelling + shared advanced-step manifest status schema
# (issues #69/#70): ok / partial / empty / unavailable / error / skipped.
EXPLORATORY_METHOD_CLASS <- "exploratory"
ISO_METHOD_LABEL <- "Exploratory limma transcript-level DE and transcript-usage sensitivity (not a DTU test)"
ISO_CAVEATS <- c(
  "Not a DTU test: DRIMSeq/DEXSeq/stageR Dirichlet-multinomial or negative-binomial isoform-ratio testing is not implemented.",
  "When transcript counts are generated from BAMs, GenomicAlignments::summarizeOverlaps is called with mode='Union', ignore.strand=TRUE, singleEnd=FALSE and inter.feature=FALSE; overlapping/antisense transcripts are not resolved and no fragment-length/paired-end model is applied.",
  "Transcript usage is the within-gene CPM proportion analysed with limma; this is exploratory sensitivity, not formal differential transcript usage inference.",
  "Transcript-table sample columns are restricted to declared sample IDs (samples table / modern_de samples_used); undeclared metadata columns are ignored and recorded.",
  "Rows with NA/non-finite transcript counts are excluded (no zero imputation); see na_policy, n_na_cells and n_rows_dropped_na."
)

write_error_manifest <- function(message) {
  manifest <- list(
    schema_version = 1, step = "isoform_dtu", status = "error",
    status_detail = as.character(message),
    evidence_level = EXPLORATORY_METHOD_CLASS,
    method_class = EXPLORATORY_METHOD_CLASS,
    method_label = ISO_METHOD_LABEL,
    caveats = as.list(ISO_CAVEATS),
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC"),
    files = character(0), file_sizes = list(),
    warnings = list(list(code = "exception", severity = "error",
                         message = as.character(message))),
    fallbacks = list(), n_models = 0L, n_rows = 0L,
    notes = list("Step raised an exception; see status_detail and warnings.")
  )
  try(write_json(manifest, file.path(out_dir, "isoform_dtu.manifest.json"),
                 auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"),
      silent = TRUE)
}
options(error = function() {
  try(write_error_manifest(geterrmessage()), silent = TRUE)
  quit(save = "no", status = 1L)
})

cfg <- tryCatch(read_yaml(config_path), error = function(e) list())
opt <- cfg$isoform_dtu %||% list()
padj_cut <- as.numeric(opt$padj_threshold %||% 0.05)
lfc_cut <- as.numeric(opt$lfc_threshold %||% 0.5)
counts_cfg <- opt$transcript_counts %||% NULL
counts_path <- NULL
if (is.character(counts_cfg) && nzchar(counts_cfg)) {
  counts_path <- if (grepl("^(/|[A-Za-z]:)", counts_cfg)) counts_cfg else file.path(root, counts_cfg)
}
bam_dir_cfg <- opt$bam_dir %||% NULL
gff_cfg <- opt$annotation_gff3 %||% NULL
count_cores <- as.integer(opt$cores %||% 16L)
if (is.na(count_cores) || count_cores < 1) count_cores <- 16L
warnings <- list()

write_unavailable <- function(reason, code = "transcript_counts_unavailable") {
  status_path <- file.path(out_dir, "isoform_dtu_status.tsv")
  st <- data.frame(step = "isoform_dtu", status = "unavailable",
                   reason = reason, stringsAsFactors = FALSE)
  write.table(st, status_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  files <- c(basename(status_path))
  manifest <- list(
    schema_version = 1, step = "isoform_dtu", status = "unavailable",
    status_detail = reason,
    evidence_level = EXPLORATORY_METHOD_CLASS,
    method_class = EXPLORATORY_METHOD_CLASS,
    method_label = ISO_METHOD_LABEL,
    caveats = as.list(ISO_CAVEATS),
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC"),
    files = files,
    file_sizes = setNames(as.list(as.numeric(file.info(file.path(out_dir, files))$size)), files),
    warnings = list(list(code = code, severity = "warning", message = reason)),
    fallbacks = list(), n_models = 0L, n_rows = 0L,
    notes = list(
      "No transcript count matrix was configured or found; no DTU results were fabricated.",
      "Provide isoform_dtu.transcript_counts (TSV/GZ with transcript_id, gene_id and declared sample columns) to run exploratory limma transcript/usage analysis."
    )
  )
  write_json(manifest, file.path(out_dir, "isoform_dtu.manifest.json"),
             auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  cat(sprintf("isoform_dtu: unavailable (%s)\n", reason))
}

# model selection (needed before optional transcript counting)
all_slugs <- character(0)
plan_path <- file.path(results_dir, "analysis_plan.json")
if (file.exists(plan_path)) {
  plan <- tryCatch(fromJSON(plan_path, simplifyVector = TRUE), error = function(e) NULL)
  if (!is.null(plan) && !is.null(plan$models)) {
    if (is.data.frame(plan$models) && "slug" %in% names(plan$models)) {
      all_slugs <- as.character(plan$models$slug)
    }
  }
}
if (length(all_slugs) == 0) {
  all_slugs <- sort(list.dirs(file.path(results_dir, "models"), recursive = FALSE, full.names = FALSE))
}
models_opt <- opt$models %||% "all"
if (is.character(models_opt) && length(models_opt) == 1 && tolower(models_opt) == "all") {
  slugs <- all_slugs
} else {
  slugs <- as.character(models_opt)
  slugs <- slugs[nzchar(slugs)]
}

read_declared_samples <- function() {
  ids <- character(0)
  samples_cfg <- cfg$samples
  if (is.character(samples_cfg) && length(samples_cfg) == 1 && nzchar(samples_cfg)) {
    sp <- if (grepl("^(/|[A-Za-z]:)", samples_cfg)) samples_cfg else file.path(root, samples_cfg)
    if (file.exists(sp)) {
      st <- tryCatch(read.delim(sp, check.names = FALSE, stringsAsFactors = FALSE),
                     error = function(e) NULL)
      if (!is.null(st) && ncol(st) >= 1) {
        nm <- names(st)
        col <- if ("Sample names" %in% nm) "Sample names" else if ("sample" %in% nm) "sample" else if ("sample_id" %in% nm) "sample_id" else nm[1]
        vals <- trimws(as.character(st[[col]]))
        vals <- vals[!is.na(vals) & nzchar(vals)]
        ids <- union(ids, vals)
      }
    }
  }
  for (slug in slugs) {
    mp <- file.path(results_dir, "models", slug, "modern", "modern_de.manifest.json")
    if (!file.exists(mp)) next
    man <- tryCatch(fromJSON(mp, simplifyVector = TRUE), error = function(e) NULL)
    if (!is.null(man) && length(man$samples_used) > 0) {
      vals <- trimws(as.character(man$samples_used))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      ids <- union(ids, vals)
    }
  }
  ids
}
declared_samples <- read_declared_samples()
generated_sample_ids <- NULL

generated_counts <- FALSE
if (is.null(counts_path) || !file.exists(counts_path)) {
  bam_dir <- if (is.character(bam_dir_cfg) && nzchar(bam_dir_cfg)) {
    if (grepl("^(/|[A-Za-z]:)", bam_dir_cfg)) bam_dir_cfg else file.path(root, bam_dir_cfg)
  } else NULL
  gff_path <- if (is.character(gff_cfg) && nzchar(gff_cfg)) {
    if (grepl("^(/|[A-Za-z]:)", gff_cfg)) gff_cfg else file.path(root, gff_cfg)
  } else NULL
  if (!is.null(bam_dir) && dir.exists(bam_dir) && !is.null(gff_path) && file.exists(gff_path)) {
    needed <- character(0)
    for (slug in slugs) {
      mp <- file.path(results_dir, "models", slug, "modern", "modern_de.manifest.json")
      if (!file.exists(mp)) next
      man <- tryCatch(fromJSON(mp, simplifyVector = TRUE), error = function(e) NULL)
      if (!is.null(man) && !is.null(man$samples_used)) {
        needed <- union(needed, as.character(man$samples_used))
      }
    }
    bam_files <- list.files(bam_dir, pattern = "_Aligned\\.sortedByCoord\\.out\\.bam$", full.names = TRUE)
    bam_samples <- sub("_Aligned\\.sortedByCoord\\.out\\.bam$", "", basename(bam_files))
    if (length(needed) > 0) {
      kb <- bam_samples %in% needed
      bam_files <- bam_files[kb]
      bam_samples <- bam_samples[kb]
    }
    if (length(bam_files) == 0) {
      write_unavailable("no coordinate-sorted BAMs matched selected model samples")
      quit(save = "no", status = 0)
    }
    gff <- tryCatch(import(gff_path), error = function(e) NULL)
    if (is.null(gff)) {
      write_unavailable("cannot import annotation GFF3 for transcript counting")
      quit(save = "no", status = 0)
    }
    tx <- gff[gff$type %in% c("mRNA", "transcript")]
    tx_m <- mcols(tx)
    tx_ids_all <- as.character(tx_m$transcript_id %||% tx_m$ID)
    tx_gene <- setNames(as.character(tx_m$gene_id), tx_ids_all)
    exons <- gff[gff$type == "exon"]
    parent <- sub("[,;].*$", "", as.character(mcols(exons)$Parent))
    keep_ex <- !is.na(parent) & nzchar(parent)
    exons <- exons[keep_ex]
    parent <- parent[keep_ex]
    tx_exons <- split(exons, parent)
    if (length(tx_exons) == 0) {
      write_unavailable("no exon-to-transcript groups found in annotation GFF3")
      quit(save = "no", status = 0)
    }
    count_one <- function(b) {
      tryCatch({
        se <- summarizeOverlaps(tx_exons, BamFile(b, yieldSize = 200000),
                                mode = "Union", ignore.strand = TRUE,
                                singleEnd = FALSE, inter.feature = FALSE)
        as.integer(assay(se)[, 1])
      }, error = function(e) NULL)
    }
    res <- mclapply(bam_files, count_one, mc.cores = count_cores)
    ok <- !vapply(res, is.null, logical(1))
    if (!any(ok)) {
      write_unavailable("transcript counting failed for all selected BAMs")
      quit(save = "no", status = 0)
    }
    res <- res[ok]
    bam_samples <- bam_samples[ok]
    generated_sample_ids <- bam_samples
    mat <- do.call(cbind, res)
    colnames(mat) <- bam_samples
    tx_ids <- names(tx_exons)
    gene_ids_vec <- unname(tx_gene[tx_ids])
    gene_ids_vec[is.na(gene_ids_vec) | !nzchar(gene_ids_vec)] <- ""
    counts_path <- file.path(out_dir, cache_counts_name)
    con <- gzfile(counts_path, "wt")
    write.table(data.frame(transcript_id = tx_ids, gene_id = gene_ids_vec, mat,
                           check.names = FALSE),
                con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    close(con)
    generated_counts <- TRUE
  }
}

if (is.null(counts_path) || !file.exists(counts_path)) {
  write_unavailable(paste0("transcript count matrix not found: ", counts_path %||% "<not configured>"))
  quit(save = "no", status = 0)
}

tab <- tryCatch(fread(counts_path, data.table = FALSE), error = function(e) NULL)
if (is.null(tab) || !all(c("transcript_id", "gene_id") %in% names(tab))) {
  write_unavailable("transcript count matrix must contain transcript_id and gene_id columns")
  quit(save = "no", status = 0)
}
declared <- declared_samples
if (length(declared) == 0 && !is.null(generated_sample_ids)) {
  declared <- generated_sample_ids
}
if (length(declared) == 0) {
  write_unavailable("no declared sample IDs available (config.samples table or modern_de samples_used); refusing to treat arbitrary transcript-table columns as samples")
  quit(save = "no", status = 0)
}
available_cols <- setdiff(names(tab), c("transcript_id", "gene_id"))
sample_cols <- intersect(declared, available_cols)
excluded_cols <- setdiff(available_cols, sample_cols)
if (length(excluded_cols) > 0) {
  warnings[[length(warnings) + 1]] <- list(
    code = "ignored_non_sample_columns", severity = "info",
    message = paste0("ignored transcript-table columns not present in declared sample IDs: ",
                     paste(excluded_cols, collapse = ", ")),
    details = list(excluded_columns = as.list(excluded_cols))
  )
}
if (length(sample_cols) < 4) {
  write_unavailable(paste0("transcript count matrix has fewer than 4 declared sample columns (matched: ",
                           length(sample_cols), ")"))
  quit(save = "no", status = 0)
}
count_mat <- matrix(NA_real_, nrow = nrow(tab), ncol = length(sample_cols))
for (j in seq_along(sample_cols)) {
  v <- tab[[sample_cols[j]]]
  if (is.character(v) || is.factor(v)) {
    v <- suppressWarnings(as.numeric(as.character(v)))
  } else {
    v <- suppressWarnings(as.numeric(v))
  }
  count_mat[, j] <- v
}
colnames(count_mat) <- sample_cols
nonfinite <- is.na(count_mat) | !is.finite(count_mat)
n_na_cells <- sum(nonfinite)
n_rows_dropped_na <- 0L
na_policy <- "exclude_rows"
if (n_na_cells > 0L) {
  row_ok <- rowSums(nonfinite) == 0L
  n_rows_dropped_na <- sum(!row_ok)
  warnings[[length(warnings) + 1]] <- list(
    code = "na_counts_excluded", severity = "warning",
    message = sprintf("excluded %d transcript row(s) containing %d NA/non-finite count cell(s) (na_policy=exclude_rows; no zero imputation)",
                      n_rows_dropped_na, n_na_cells),
    details = list(na_policy = na_policy, n_na_cells = as.integer(n_na_cells),
                   n_rows_dropped_na = as.integer(n_rows_dropped_na))
  )
  tab <- tab[row_ok, , drop = FALSE]
  count_mat <- count_mat[row_ok, , drop = FALSE]
}
if (nrow(count_mat) == 0L) {
  write_unavailable("all transcript rows contain NA/non-finite counts; refusing zero imputation")
  quit(save = "no", status = 0)
}
counts <- count_mat
rownames(counts) <- as.character(tab$transcript_id)
gene_ids <- as.character(tab$gene_id)

rows_list <- list()
summary_rows <- list()
n_models_done <- 0L
for (slug in slugs) {
  design_path <- file.path(results_dir, ".modern_de_stages", slug, "design.rds")
  if (!file.exists(design_path)) {
    warnings[[length(warnings) + 1]] <- list(code = "missing_design",
      message = paste0(slug, ": design.rds missing"))
    next
  }
  design_obj <- tryCatch(readRDS(design_path), error = function(e) NULL)
  if (is.null(design_obj) || is.null(design_obj$design) || is.null(design_obj$contrast_vec)) {
    warnings[[length(warnings) + 1]] <- list(code = "invalid_design",
      message = paste0(slug, ": design.rds lacks design/contrast_vec"))
    next
  }
  X <- design_obj$design
  if (is.null(rownames(X))) rownames(X) <- design_obj$sample_ids
  common <- intersect(rownames(X), colnames(counts))
  if (length(common) < max(5, ncol(X) + 2)) {
    warnings[[length(warnings) + 1]] <- list(code = "too_few_samples",
      message = paste0(slug, ": too few matched samples (", length(common), ")"))
    next
  }
  Xc <- X[common, , drop = FALSE]
  C <- counts[, common, drop = FALSE]
  lib <- colSums(C)
  lib[lib <= 0] <- 1
  cpm <- sweep(C, 2, lib, "/") * 1e6
  logcpm <- log2(cpm + 1)
  # transcript usage proportions within gene
  gene_tot <- rowsum(cpm, group = gene_ids, reorder = FALSE)
  gene_tot_mat <- gene_tot[gene_ids, , drop = FALSE]
  usage <- cpm / pmax(gene_tot_mat, 1e-12)
  logusage <- log2(usage + 1e-6)
  keep <- rowSums(cpm > 1) >= max(2, floor(length(common) / 4))
  if (sum(keep) < 10) {
    warnings[[length(warnings) + 1]] <- list(code = "too_few_transcripts",
      message = paste0(slug, ": fewer than 10 transcripts passed expression filter"))
    next
  }
  Y <- logcpm[keep, , drop = FALSE]
  U <- logusage[keep, , drop = FALSE]
  fit <- lmFit(Y, Xc)
  fit2 <- contrasts.fit(fit, design_obj$contrast_vec)
  fit2 <- eBayes(fit2)
  tt <- topTable(fit2, number = Inf, sort.by = "none")
  ufit <- lmFit(U, Xc)
  ufit2 <- contrasts.fit(ufit, design_obj$contrast_vec)
  ufit2 <- eBayes(ufit2)
  utt <- topTable(ufit2, number = Inf, sort.by = "none")
  df <- data.frame(
    model_slug = slug,
    transcript_id = rownames(Y),
    gene_id = gene_ids[keep],
    transcript_logFC = tt$logFC,
    transcript_padj = tt$adj.P.Val,
    usage_logFC = utt$logFC,
    usage_padj = utt$adj.P.Val,
    transcript_significant = !is.na(tt$adj.P.Val) & tt$adj.P.Val < padj_cut & abs(tt$logFC) >= lfc_cut,
    usage_significant = !is.na(utt$adj.P.Val) & utt$adj.P.Val < padj_cut & abs(utt$logFC) >= lfc_cut,
    stringsAsFactors = FALSE
  )
  keep_out <- df$transcript_significant | df$usage_significant |
    (!is.na(df$transcript_padj) & df$transcript_padj < 0.1) |
    (!is.na(df$usage_padj) & df$usage_padj < 0.1)
  rows_list[[length(rows_list) + 1]] <- df[keep_out, , drop = FALSE]
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    model_slug = slug,
    n_transcripts_tested = nrow(Y),
    n_transcript_sig = sum(df$transcript_significant),
    n_usage_sig = sum(df$usage_significant),
    n_genes_with_usage_sig = length(unique(df$gene_id[df$usage_significant])),
    stringsAsFactors = FALSE
  )
  n_models_done <- n_models_done + 1L
}

cols <- c("model_slug", "transcript_id", "gene_id", "transcript_logFC",
          "transcript_padj", "usage_logFC", "usage_padj",
          "transcript_significant", "usage_significant")
rows_df <- if (length(rows_list)) do.call(rbind, rows_list) else {
  d <- as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
  d
}
rows_df$method_class <- rep(EXPLORATORY_METHOD_CLASS, nrow(rows_df))
rows_df$evidence_level <- rep(EXPLORATORY_METHOD_CLASS, nrow(rows_df))
cols <- c(cols, "method_class", "evidence_level")
detail_path <- file.path(out_dir, "isoform_dtu.tsv.gz")
con <- gzfile(detail_path, "wt")
write.table(rows_df[, cols, drop = FALSE], con, sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
close(con)
summary_df <- if (length(summary_rows)) do.call(rbind, summary_rows) else data.frame(
  model_slug = character(), n_transcripts_tested = integer(),
  n_transcript_sig = integer(), n_usage_sig = integer(),
  n_genes_with_usage_sig = integer(), stringsAsFactors = FALSE)
summary_df$method_class <- rep(EXPLORATORY_METHOD_CLASS, nrow(summary_df))
summary_df$evidence_level <- rep(EXPLORATORY_METHOD_CLASS, nrow(summary_df))
summary_path <- file.path(out_dir, "isoform_dtu_summary.tsv")
write.table(summary_df, summary_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
warning_level_codes <- unique(vapply(
  Filter(function(w) !identical(tolower(as.character(w$severity %||% "warning")), "info"), warnings),
  function(w) as.character(w$code %||% "warning"), character(1)))
status <- "ok"
status_detail <- "ok"
if (length(slugs) == 0L) {
  status <- "skipped"
  status_detail <- "no models selected"
} else if (n_models_done == 0L) {
  status <- "unavailable"
  if (length(warning_level_codes) > 0L) {
    status_detail <- paste0("no model processed: ", paste(warning_level_codes, collapse = ", "))
  } else {
    status_detail <- "no model design/count inputs matched"
  }
} else if (nrow(rows_df) == 0L) {
  status <- "empty"
  status_detail <- "no transcript/usage rows passed output filter"
} else if (length(warning_level_codes) > 0L) {
  status <- "partial"
  status_detail <- paste0("warnings: ", paste(warning_level_codes, collapse = ", "))
}
files <- c(basename(detail_path), basename(summary_path))
if (generated_counts) files <- c(files, cache_counts_name)
file_sizes <- setNames(as.list(as.numeric(file.info(file.path(out_dir, files))$size)), files)
manifest <- list(
  schema_version = 1, step = "isoform_dtu", status = status,
  status_detail = status_detail,
  evidence_level = EXPLORATORY_METHOD_CLASS,
  method_class = EXPLORATORY_METHOD_CLASS,
  method_label = ISO_METHOD_LABEL,
  caveats = as.list(ISO_CAVEATS),
  created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC"),
  files = files, file_sizes = file_sizes, warnings = warnings, fallbacks = list(),
  n_models = n_models_done, n_rows = nrow(rows_df),
  na_policy = na_policy, n_na_cells = as.integer(n_na_cells),
  n_rows_dropped_na = as.integer(n_rows_dropped_na),
  options = list(transcript_counts = counts_path, models = as.list(slugs),
                 padj_threshold = padj_cut, lfc_threshold = lfc_cut,
                 bam_dir = bam_dir_cfg, annotation_gff3 = gff_cfg,
                 cores = count_cores, generated_counts = generated_counts,
                 declared_samples = as.list(declared),
                 sample_columns = as.list(sample_cols),
                 excluded_columns = as.list(excluded_cols),
                 na_policy = na_policy, n_na_cells = as.integer(n_na_cells),
                 n_rows_dropped_na = as.integer(n_rows_dropped_na)),
  notes = list(
    "Exploratory limma transcript-level DE and transcript-usage (proportion) sensitivity; this is not a DRIMSeq/DEXSeq Dirichlet-multinomial DTU test.",
    "When bam_dir/annotation_gff3 are configured, transcript counts are generated from coordinate-sorted BAMs with GenomicAlignments::summarizeOverlaps(mode='Union', ignore.strand=TRUE, singleEnd=FALSE, inter.feature=FALSE) and cached as transcript_counts.tsv.gz.",
    "Transcript-table sample columns are limited to declared sample IDs; undeclared columns are ignored and listed in options.excluded_columns.",
    "NA/non-finite transcript counts are excluded at transcript-row level (na_policy=exclude_rows) instead of zero imputation."
  )
)
write_json(manifest, file.path(out_dir, "isoform_dtu.manifest.json"),
           auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
cat(sprintf("isoform_dtu: models=%d rows=%d warnings=%d\n", n_models_done, nrow(rows_df), length(warnings)))
