# Manifest-driven input resolution for step_enrichplot_viz.R.
#
# enrichplot must never discover DE or fgsea files by scanning the results
# directory: after disabling modern DE and reusing a results directory, old
# tables from previous runs/configs would otherwise be picked up silently.
# Inputs are read exclusively from the active modern_de.manifest.json and it
# must belong to the current model/slug/organism.
#
# Supported modern DE methods:
#   * deseq2_apeglm <- de_deseq2_apeglm.tsv (log2FoldChange/stat)
#   * deseq2_mle    <- de_deseq2_mle.tsv    (log2FoldChange/stat; explicit
#     fallback when no equivalent apeglm coefficient exists)
#   * limma_voom    <- de_limma_voom.tsv    (logFC/t)
#   * limma_trend   <- de_limma_trend.tsv   (logFC/t)
#   * descriptive two-sample comparison (manifest method =
#     two_sample_log2fc_only, de_log2fc_only.tsv) has no inferential p-values
#     and is reported as an explicit skip.

ENRICHPLOT_DE_METHODS <- list(
  deseq2_apeglm = list(
    file = "de_deseq2_apeglm.tsv",
    label = "DESeq2 + apeglm",
    lfc_col = "log2FoldChange",
    stat_col = "stat"
  ),
  limma_voom = list(
    file = "de_limma_voom.tsv",
    label = "limma-voom",
    lfc_col = "logFC",
    stat_col = "t"
  ),
  limma_trend = list(
    file = "de_limma_trend.tsv",
    label = "limma-trend",
    lfc_col = "logFC",
    stat_col = "t"
  )
)

enrichplot_scalar <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  v <- x[[1]]
  if (is.null(v) || !length(v)) return(NULL)
  s <- trimws(as.character(v[1]))
  if (is.na(s) || !nzchar(s)) NULL else s
}

enrichplot_deseq2_info <- function(manifest) {
  shrink <- if (!is.null(manifest$deseq2_shrinkage) && is.list(manifest$deseq2_shrinkage)) {
    manifest$deseq2_shrinkage
  } else NULL
  named <- enrichplot_scalar(manifest$deseq2_output_file)
  if (is.null(named) && !is.null(shrink)) named <- enrichplot_scalar(shrink$output_file)
  actual <- if (!is.null(shrink)) enrichplot_scalar(shrink$actual) else NULL
  applied <- if (!is.null(shrink) && !is.null(shrink$applied)) isTRUE(shrink$applied) else NULL
  is_mle <- identical(named, "de_deseq2_mle.tsv") ||
    (!is.null(actual) && identical(toupper(actual), "MLE")) ||
    identical(applied, FALSE)
  file <- if (!is.null(named) && nzchar(named)) named else {
    if (is_mle) "de_deseq2_mle.tsv" else "de_deseq2_apeglm.tsv"
  }
  if (!(file %in% c("de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv"))) {
    stop(sprintf("Unsupported DESeq2 output file declared in manifest: %s", file), call. = FALSE)
  }
  label <- if (!is.null(shrink)) enrichplot_scalar(shrink$method_label) else NULL
  if (is.null(label) || !nzchar(label)) {
    label <- if (is_mle) "DESeq2 (MLE log2FC; unshrunken)" else "DESeq2 + apeglm"
  }
  list(file = file, label = label, is_mle = is_mle,
       shrinkage = if (!is.null(shrink)) shrink else NULL)
}

enrichplot_declared_files <- function(manifest) {
  files <- manifest$files
  if (is.null(files)) return(character())
  files <- as.character(unlist(files, use.names = FALSE))
  files <- files[!is.na(files) & nzchar(files)]
  unique(files)
}

enrichplot_file_size_problem <- function(manifest, modern_dir, rel) {
  sizes <- manifest$file_sizes
  if (is.null(sizes) || !is.list(sizes) || is.null(sizes[[rel]])) return(NULL)
  exp <- suppressWarnings(as.numeric(sizes[[rel]][1]))
  fp <- file.path(modern_dir, rel)
  if (!file.exists(fp) || dir.exists(fp)) return("missing")
  act <- suppressWarnings(as.numeric(file.info(fp)$size))
  if (!is.na(exp) && !is.na(act) && act != exp) {
    return(sprintf("size mismatch (%s on disk != %s recorded; stale or corrupted artifact)", act, exp))
  }
  NULL
}

enrichplot_check_declared_file <- function(manifest, modern_dir, rel, what) {
  fp <- file.path(modern_dir, rel)
  if (!file.exists(fp) || dir.exists(fp)) {
    stop(sprintf(
      "Active modern_de.manifest.json declares %s '%s' but the file is missing in %s",
      what, rel, modern_dir), call. = FALSE)
  }
  size_problem <- enrichplot_file_size_problem(manifest, modern_dir, rel)
  if (!is.null(size_problem) && !identical(size_problem, "missing")) {
    stop(sprintf(
      "Active modern_de.manifest.json declares %s '%s', but the file on disk has a %s",
      what, rel, size_problem), call. = FALSE)
  }
  fp
}

enrichplot_order_fgsea <- function(files) {
  files <- unique(as.character(files))
  if (!length(files)) return(character())
  c(files[files == "fgsea_H.tsv"], sort(files[files != "fgsea_H.tsv"]))
}

enrichplot_read_de_manifest <- function(modern_dir, model, slug, organism = NULL) {
  manifest_path <- file.path(modern_dir, "modern_de.manifest.json")
  if (!file.exists(manifest_path) || dir.exists(manifest_path)) {
    stop(sprintf(paste0(
      "Active modern DE manifest not found: %s. ",
      "modern_de may be disabled in config or was not run for model '%s' (slug=%s); ",
      "refusing to scan the directory for old DE/fgsea files."),
      manifest_path, model, slug), call. = FALSE)
  }
  manifest <- tryCatch(
    jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
    error = function(e) stop(sprintf(
      "Cannot parse active modern DE manifest %s: %s", manifest_path, conditionMessage(e)), call. = FALSE)
  )
  if (!is.list(manifest)) {
    stop(sprintf("Manifest %s is not a JSON object", manifest_path), call. = FALSE)
  }
  m_step <- enrichplot_scalar(manifest$step)
  if (is.null(m_step) || !identical(m_step, "modern_de")) {
    stop(sprintf("Manifest %s is not a modern_de manifest (step=%s)",
                 manifest_path, if (is.null(m_step)) "<missing>" else m_step), call. = FALSE)
  }
  m_model <- enrichplot_scalar(manifest$model)
  if (is.null(m_model) || !identical(m_model, as.character(model))) {
    stop(sprintf("Manifest %s belongs to model '%s', expected '%s' (stale manifest from another run)",
                 manifest_path, if (is.null(m_model)) "<missing>" else m_model, model), call. = FALSE)
  }
  m_slug <- enrichplot_scalar(manifest$slug)
  if (is.null(m_slug)) {
    stop(sprintf("Manifest %s does not record a slug; cannot verify it belongs to active model '%s'",
                 manifest_path, slug), call. = FALSE)
  }
  if (!identical(m_slug, as.character(slug))) {
    stop(sprintf("Manifest %s belongs to slug '%s', expected '%s' (stale manifest from another run)",
                 manifest_path, m_slug, slug), call. = FALSE)
  }
  m_org <- enrichplot_scalar(manifest$organism)
  if (!is.null(organism) && !is.null(m_org) && nzchar(m_org) &&
      !identical(tolower(m_org), tolower(as.character(organism)))) {
    stop(sprintf("Manifest %s belongs to organism '%s', expected '%s' (stale manifest from another run)",
                 manifest_path, m_org, organism), call. = FALSE)
  }
  declared <- enrichplot_declared_files(manifest)
  if (!length(declared)) {
    stop(sprintf("Active modern DE manifest %s declares no files", manifest_path), call. = FALSE)
  }
  list(path = manifest_path, manifest = manifest, declared = declared)
}

enrichplot_resolve_inputs <- function(modern_dir, model, slug, organism = NULL,
                                      requested_method = NULL) {
  info <- enrichplot_read_de_manifest(modern_dir, model, slug, organism)
  manifest <- info$manifest
  declared <- info$declared
  m_method <- enrichplot_scalar(manifest$method)
  if (is.null(m_method)) {
    stop(sprintf("Active modern DE manifest %s has no method field; cannot select a supported DE source",
                 info$path), call. = FALSE)
  }
  requested_raw <- enrichplot_scalar(requested_method)
  requested <- requested_raw
  if (!is.null(requested) && toupper(requested) %in% c("TRUE", "FALSE", "NULL", "NA", "NONE")) {
    requested <- NULL
    requested_raw <- NULL
  }
  # DESeq2 may write de_deseq2_apeglm.tsv or an explicit MLE fallback
  # (de_deseq2_mle.tsv); the manifest records the actual output and label.
  deseq_info <- enrichplot_deseq2_info(manifest)
  deseq_key <- if (isTRUE(deseq_info$is_mle)) "deseq2_mle" else "deseq2_apeglm"
  dynamic_methods <- c(
    stats::setNames(list(list(
      file = deseq_info$file, label = deseq_info$label,
      lfc_col = "log2FoldChange", stat_col = "stat"
    )), deseq_key),
    ENRICHPLOT_DE_METHODS[c("limma_voom", "limma_trend")]
  )
  if (!is.null(requested)) {
    if (identical(requested, "deseq2_apeglm") && !("deseq2_apeglm" %in% names(dynamic_methods)) &&
        ("deseq2_mle" %in% names(dynamic_methods))) {
      requested <- "deseq2_mle"
    } else if (identical(requested, "deseq2_mle") && !("deseq2_mle" %in% names(dynamic_methods)) &&
               ("deseq2_apeglm" %in% names(dynamic_methods))) {
      requested <- "deseq2_apeglm"
    }
    if (!(requested %in% names(dynamic_methods))) {
      stop(sprintf("Unsupported --de-method '%s'. Supported methods: %s",
                   requested_raw, paste(names(dynamic_methods), collapse = ", ")), call. = FALSE)
    }
  }

  fgsea_declared <- declared[grepl("^fgsea_.*\\.tsv$", declared) & !grepl("[/\\\\]", declared)]
  fgsea_declared <- enrichplot_order_fgsea(fgsea_declared)
  fgsea_used <- character()
  fgsea_missing <- character()
  fgsea_changed <- character()
  for (fn in fgsea_declared) {
    fp <- file.path(modern_dir, fn)
    if (!file.exists(fp) || dir.exists(fp)) {
      fgsea_missing <- c(fgsea_missing, fn)
      next
    }
    size_problem <- enrichplot_file_size_problem(manifest, modern_dir, fn)
    if (!is.null(size_problem) && !identical(size_problem, "missing")) {
      fgsea_changed <- c(fgsea_changed, fn)
      next
    }
    fgsea_used <- c(fgsea_used, fn)
  }

  base_res <- list(
    manifest = manifest,
    manifest_path = info$path,
    manifest_method = m_method,
    declared = declared,
    deseq2_info = deseq_info,
    de_shrinkage = deseq_info$shrinkage,
    fgsea_declared = fgsea_declared,
    fgsea_rel = fgsea_used,
    fgsea_files = file.path(modern_dir, fgsea_used),
    fgsea_missing = fgsea_missing,
    fgsea_changed = fgsea_changed
  )

  if (identical(m_method, "two_sample_log2fc_only")) {
    if (!("de_log2fc_only.tsv" %in% declared)) {
      stop(sprintf(paste0(
        "Active modern DE manifest %s records method 'two_sample_log2fc_only' but does not declare ",
        "'de_log2fc_only.tsv'"), info$path), call. = FALSE)
    }
    fp <- enrichplot_check_declared_file(manifest, modern_dir, "de_log2fc_only.tsv",
                                         "descriptive log2FC table")
    return(c(base_res, list(
      status = "skipped",
      method_key = "two_sample_log2fc_only",
      method_label = "descriptive two-sample log2FC",
      reason = paste0(
        "descriptive comparison (two-sample log2FC only; no inferential p-values); ",
        "ORA and GSEA are not applicable"),
      de_file = fp,
      de_rel = "de_log2fc_only.tsv",
      lfc_col = "log2FoldChange",
      stat_col = NA_character_,
      candidates = character(),
      selection_rule = "manifest method = two_sample_log2fc_only"
    )))
  }

  if (!identical(m_method, "deseq2/limma")) {
    stop(sprintf(paste0(
      "Unsupported method '%s' in active modern DE manifest %s. Supported methods: ",
      "'deseq2/limma' and 'two_sample_log2fc_only'."), m_method, info$path), call. = FALSE)
  }

  candidates <- names(dynamic_methods)[vapply(
    dynamic_methods, function(x) x$file %in% declared, logical(1))]
  features <- as.character(unlist(manifest$features, use.names = FALSE))
  features <- features[!is.na(features) & nzchar(features)]
  if (!length(candidates)) {
    stop(sprintf(paste0(
      "Active modern DE manifest %s (method='deseq2/limma') declares no supported inferential ",
      "DE table (%s). Declared files: %s. Configure modern_de.features to include ",
      "deseq2/limma_voom/limma_trend and rerun modern_de."),
      info$path,
      paste(vapply(dynamic_methods, function(x) x$file, character(1)), collapse = ", "),
      paste(declared, collapse = ", ")), call. = FALSE)
  }

  if (!is.null(requested)) {
    if (!(requested %in% candidates)) {
      stop(sprintf(paste0(
        "Requested DE method '%s' (%s) is not declared in active modern DE manifest %s. ",
        "Declared supported methods: %s"),
        requested_raw, dynamic_methods[[requested]]$file, info$path,
        paste(candidates, collapse = ", ")), call. = FALSE)
    }
    selected <- requested
    selection_rule <- sprintf("explicit --de-method %s", requested_raw)
  } else {
    selected <- candidates[1]
    selection_rule <- sprintf("manifest-declared priority order (%s); selected %s",
                              paste(names(dynamic_methods), collapse = " > "), selected)
  }
  method_info <- dynamic_methods[[selected]]
  de_fp <- enrichplot_check_declared_file(
    manifest, modern_dir, method_info$file,
    sprintf("DE table for method '%s'", selected))

  c(base_res, list(
    status = "ok",
    method_key = selected,
    method_label = method_info$label,
    reason = NULL,
    de_file = de_fp,
    de_rel = method_info$file,
    lfc_col = method_info$lfc_col,
    stat_col = method_info$stat_col,
    candidates = candidates,
    selection_rule = selection_rule,
    features = features
  ))
}
