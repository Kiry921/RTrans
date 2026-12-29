#!/usr/bin/env Rscript
# Pathway-level differential activity from declared GSVA/ssGSEA matrices.
# Reads only modern_de manifests, declared GSVA/ssGSEA tables and the
# manifest-declared design state (.modern_de_stages/<slug>/design.rds).

suppressPackageStartupMessages({
  library(jsonlite)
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
out_dir <- get_arg("--out-dir", file.path(results_dir, "pathway_activity_de"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (f in list.files(out_dir, full.names = TRUE)) unlink(f, recursive = TRUE)

# Shared advanced-step manifest status schema (issue #69):
# ok / partial / empty / unavailable / error / skipped.
write_error_manifest <- function(message) {
  manifest <- list(
    schema_version = 1,
    step = "pathway_activity_de",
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
  try(write_json(manifest, file.path(out_dir, "pathway_activity_de.manifest.json"),
                 auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"),
      silent = TRUE)
}
options(error = function() {
  try(write_error_manifest(geterrmessage()), silent = TRUE)
  quit(save = "no", status = 1L)
})

manifest_path <- file.path(results_dir, "analysis_plan.json")
slugs <- character(0)
if (file.exists(manifest_path)) {
  plan <- tryCatch(fromJSON(manifest_path, simplifyVector = TRUE), error = function(e) NULL)
  if (!is.null(plan) && !is.null(plan$models)) {
    if (is.data.frame(plan$models) && "slug" %in% names(plan$models)) {
      slugs <- as.character(plan$models$slug)
    } else if (is.list(plan$models)) {
      slugs <- vapply(plan$models, function(m) as.character(m$slug %||% ""), character(1))
    }
  }
}
if (length(slugs) == 0 || all(!nzchar(slugs))) {
  dirs <- list.dirs(file.path(results_dir, "models"), recursive = FALSE, full.names = FALSE)
  slugs <- sort(dirs)
}

rows_list <- list()
summary_rows <- list()
warnings <- list()
n_rows <- 0L
n_models_with_score_files <- 0L
for (slug in slugs) {
  mpath <- file.path(results_dir, "models", slug, "modern", "modern_de.manifest.json")
  if (!file.exists(mpath)) {
    warnings[[length(warnings) + 1]] <- list(code = "missing_manifest",
      message = paste0(slug, ": modern_de.manifest.json missing"))
    next
  }
  man <- tryCatch(fromJSON(mpath, simplifyVector = TRUE), error = function(e) NULL)
  if (is.null(man)) {
    warnings[[length(warnings) + 1]] <- list(code = "manifest_parse",
      message = paste0(slug, ": cannot parse manifest"))
    next
  }
  model_name <- if (!is.null(man$model)) as.character(man$model) else slug
  files <- as.character(man$files)
  score_files <- files[grepl("^(gsva|ssgsea)_.*\\.tsv$", files)]
  if (length(score_files) == 0) {
    warnings[[length(warnings) + 1]] <- list(code = "missing_score_matrix",
      message = paste0(slug, ": no gsva/ssgsea score matrices declared in modern_de manifest"))
    next
  }
  n_models_with_score_files <- n_models_with_score_files + 1L
  design_path <- file.path(results_dir, ".modern_de_stages", slug, "design.rds")
  if (!file.exists(design_path)) {
    warnings[[length(warnings) + 1]] <- list(code = "missing_design_state",
      message = paste0(slug, ": design.rds missing; pathway activity skipped"))
    next
  }
  design_obj <- tryCatch(readRDS(design_path), error = function(e) NULL)
  if (is.null(design_obj) || is.null(design_obj$design) || is.null(design_obj$contrast_vec)) {
    warnings[[length(warnings) + 1]] <- list(code = "invalid_design_state",
      message = paste0(slug, ": design state lacks design/contrast_vec"))
    next
  }
  X <- design_obj$design
  contrast_vec <- design_obj$contrast_vec
  if (is.null(rownames(X))) rownames(X) <- design_obj$sample_ids
  for (rel in score_files) {
    method <- sub("_.*$", "", basename(rel))
    collection <- sub("^[^_]+_", "", sub("\\.tsv$", "", basename(rel)))
    p <- file.path(results_dir, "models", slug, "modern", rel)
    if (!file.exists(p)) {
      warnings[[length(warnings) + 1]] <- list(code = "missing_score_file",
        message = paste0(slug, ": missing ", rel))
      next
    }
    tab <- tryCatch(read.delim(p, check.names = FALSE, stringsAsFactors = FALSE),
                    error = function(e) NULL)
    if (is.null(tab) || ncol(tab) < 2) {
      warnings[[length(warnings) + 1]] <- list(code = "score_parse",
        message = paste0(slug, ": cannot parse ", rel))
      next
    }
    gs <- as.character(tab[[1]])
    mat <- as.matrix(tab[, -1, drop = FALSE])
    storage.mode(mat) <- "double"
    common <- intersect(rownames(X), colnames(mat))
    if (length(common) < 3) {
      warnings[[length(warnings) + 1]] <- list(code = "too_few_samples",
        message = paste0(slug, "/", rel, ": fewer than 3 matched samples"))
      next
    }
    fit <- lmFit(mat[, common, drop = FALSE], X[common, , drop = FALSE])
    fit2 <- contrasts.fit(fit, contrast_vec)
    fit2 <- eBayes(fit2)
    tt <- topTable(fit2, number = Inf, sort.by = "none")
    df <- data.frame(
      model_slug = slug,
      model_name = model_name,
      collection = collection,
      method = method,
      gene_set = gs,
      logFC = tt$logFC,
      AveExpr = tt$AveExpr,
      t = tt$t,
      pvalue = tt$P.Value,
      padj = tt$adj.P.Val,
      B = tt$B,
      stringsAsFactors = FALSE
    )
    rows_list[[length(rows_list) + 1]] <- df
    n_rows <- n_rows + nrow(df)
    sig <- !is.na(df$padj) & df$padj < 0.05
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      model_slug = slug, model_name = model_name, collection = collection,
      method = method, n_tested = nrow(df),
      n_padj_lt_0.05 = sum(sig),
      n_up = sum(sig & df$logFC > 0),
      n_down = sum(sig & df$logFC < 0),
      stringsAsFactors = FALSE
    )
  }
}

all_df <- if (length(rows_list)) do.call(rbind, rows_list) else data.frame(
  model_slug = character(), model_name = character(), collection = character(),
  method = character(), gene_set = character(), logFC = numeric(),
  AveExpr = numeric(), t = numeric(), pvalue = numeric(), padj = numeric(),
  B = numeric(), stringsAsFactors = FALSE)
detail_path <- file.path(out_dir, "pathway_activity_de.tsv.gz")
con <- gzfile(detail_path, "wt")
write.table(all_df, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
close(con)
summary_df <- if (length(summary_rows)) do.call(rbind, summary_rows) else data.frame(
  model_slug = character(), model_name = character(), collection = character(),
  method = character(), n_tested = integer(), n_padj_lt_0.05 = integer(),
  n_up = integer(), n_down = integer(), stringsAsFactors = FALSE)
summary_path <- file.path(out_dir, "pathway_activity_de_summary.tsv")
write.table(summary_df, summary_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

files <- c(basename(detail_path), basename(summary_path))
file_sizes <- setNames(as.list(as.numeric(file.info(file.path(out_dir, files))$size)), files)
warning_level_codes <- unique(vapply(
  Filter(function(w) !identical(tolower(as.character(w$severity %||% "warning")), "info"), warnings),
  function(w) as.character(w$code %||% "warning"), character(1)))
status <- "ok"
status_detail <- "ok"
if (length(slugs) == 0 || all(!nzchar(slugs))) {
  status <- "skipped"
  status_detail <- "no models configured"
} else if (n_models_with_score_files == 0L) {
  status <- "unavailable"
  status_detail <- "no GSVA/ssGSEA score matrices declared in model manifests"
} else if (nrow(all_df) == 0L) {
  status <- "empty"
  status_detail <- "no pathway rows produced"
} else if (length(warning_level_codes) > 0L) {
  status <- "partial"
  status_detail <- paste0("warnings: ", paste(warning_level_codes, collapse = ", "))
}
manifest <- list(
  schema_version = 1,
  step = "pathway_activity_de",
  status = status,
  status_detail = status_detail,
  created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC"),
  files = files,
  file_sizes = file_sizes,
  warnings = warnings,
  fallbacks = list(),
  n_models = length(unique(all_df$model_slug)),
  n_rows = nrow(all_df),
  options = list(padj_threshold = 0.05),
  notes = list(
    "limma moderated t-tests on GSVA/ssGSEA pathway scores using the same design/contrast as the model.",
    "Pathway scores are summaries of the same expression data; pathway p-values are not independent validation of gene-level DE."
  )
)
write_json(manifest, file.path(out_dir, "pathway_activity_de.manifest.json"),
           auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
cat(sprintf("pathway_activity_de: models=%d rows=%d files=%d warnings=%d\n",
            length(unique(all_df$model_slug)), nrow(all_df), length(files), length(warnings)))
