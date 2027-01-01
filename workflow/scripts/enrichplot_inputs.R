# Manifest-driven input resolution for step_enrichplot_viz.R.
#
# enrichplot must never discover DE or fgsea files by scanning the results
# directory: after disabling modern DE and reusing a results directory, old
# tables from previous runs/configs would otherwise be picked up silently.
# Inputs are read exclusively from the active modern_de.manifest.json and it
# must belong to the current model/slug/organism.
#
# Supported modern DE methods are read from the canonical shared registry
# (workflow/scripts/de_method_registry.json, issue #75): keys, output files,
# labels and effect/stat columns are not duplicated here.
if (!exists("de_registry_load", mode = "function")) {
  .de_registry_helper <- if (exists("root", inherits = TRUE)) {
    file.path(get("root", inherits = TRUE), "workflow", "scripts", "de_method_registry.R")
  } else {
    file.path("workflow", "scripts", "de_method_registry.R")
  }
  if (!file.exists(.de_registry_helper)) {
    stop("DE method registry helper not found: ", .de_registry_helper, call. = FALSE)
  }
  source(.de_registry_helper, local = FALSE)
  rm(.de_registry_helper)
}

enrichplot_registry_methods <- function(root = NULL) {
  keys <- de_registry_inferential_keys(root = root)
  out <- list()
  for (key in keys) {
    spec <- de_registry_spec(key, root = root)
    out[[key]] <- list(
      file = spec$file,
      label = spec$label,
      lfc_col = spec$effect_col,
      stat_col = spec$stat_col
    )
  }
  out
}

ENRICHPLOT_DE_METHODS <- enrichplot_registry_methods()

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
  mle_file <- de_registry_output_file("deseq2_mle")
  apeglm_file <- de_registry_output_file("deseq2_apeglm")
  deseq_files <- c(de_registry_output_file("deseq2_apeglm"),
                   de_registry_output_file("deseq2_mle"))
  is_mle <- identical(named, mle_file) ||
    (!is.null(actual) && identical(toupper(actual), "MLE")) ||
    identical(applied, FALSE)
  file <- if (!is.null(named) && nzchar(named)) named else {
    if (is_mle) mle_file else apeglm_file
  }
  if (!(file %in% deseq_files)) {
    stop(sprintf("Unsupported DESeq2 output file declared in manifest: %s", file), call. = FALSE)
  }
  label <- if (!is.null(shrink)) enrichplot_scalar(shrink$method_label) else NULL
  if (is.null(label) || !nzchar(label)) {
    label <- if (is_mle) de_registry_label("deseq2_mle") else de_registry_label("deseq2_apeglm")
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
  deseq_spec <- de_registry_spec(deseq_key)
  dynamic_methods <- list()
  for (key in de_registry_inferential_keys()) {
    spec <- de_registry_spec(key)
    if (identical(spec$family, "deseq2")) {
      if (identical(key, deseq_key)) {
        dynamic_methods[[key]] <- list(
          file = deseq_info$file, label = deseq_info$label,
          lfc_col = deseq_spec$effect_col, stat_col = deseq_spec$stat_col
        )
      }
    } else {
      dynamic_methods[[key]] <- ENRICHPLOT_DE_METHODS[[key]]
    }
  }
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

  desc_key <- de_registry_descriptive_key()
  if (identical(m_method, desc_key)) {
    desc_spec <- de_registry_spec(desc_key)
    if (!(desc_spec$file %in% declared)) {
      stop(sprintf(paste0(
        "Active modern DE manifest %s records method '%s' but does not declare ",
        "'%s'"), info$path, desc_key, desc_spec$file), call. = FALSE)
    }
    fp <- enrichplot_check_declared_file(manifest, modern_dir, desc_spec$file,
                                         "descriptive log2FC table")
    return(c(base_res, list(
      status = "skipped",
      method_key = desc_key,
      method_label = desc_spec$label,
      reason = paste0(
        "descriptive comparison (two-sample log2FC only; no inferential p-values); ",
        "ORA and GSEA are not applicable"),
      de_file = fp,
      de_rel = desc_spec$file,
      lfc_col = desc_spec$effect_col,
      stat_col = NA_character_,
      candidates = character(),
      selection_rule = paste0("manifest method = ", desc_key)
    )))
  }

  if (de_registry_is_correlation_key(m_method)) {
    cspec <- de_registry_correlation_spec(m_method)
    fn <- as.character(cspec$output_file)[1]
    if (!(fn %in% declared)) {
      stop(sprintf(paste0(
        "Active modern DE manifest %s records correlation method '%s' but does not declare ",
        "'%s'"), info$path, m_method, fn), call. = FALSE)
    }
    fp <- enrichplot_check_declared_file(manifest, modern_dir, fn,
                                         "correlation result table")
    return(c(base_res, list(
      status = "skipped",
      method_key = m_method,
      method_label = as.character(cspec$label)[1],
      reason = paste0(
        "correlation main-test mode reports corr_r (r), p_value and BH padj, ",
        "not log2FC; ORA and GSEA are not applicable"),
      de_file = fp,
      de_rel = fn,
      lfc_col = NA_character_,
      stat_col = NA_character_,
      candidates = character(),
      selection_rule = paste0("manifest method = ", m_method)
    )))
  }

  if (!identical(m_method, "deseq2/limma")) {
    stop(sprintf(paste0(
      "Unsupported method '%s' in active modern DE manifest %s. Supported methods: ",
      "'deseq2/limma', correlation methods and '%s'."), m_method, info$path, desc_key), call. = FALSE)
  }

  candidates <- names(dynamic_methods)[vapply(
    dynamic_methods, function(x) x$file %in% declared, logical(1))]
  features <- as.character(unlist(manifest$features, use.names = FALSE))
  features <- features[!is.na(features) & nzchar(features)]
  if (!length(candidates)) {
    stop(sprintf(paste0(
      "Active modern DE manifest %s (method='deseq2/limma') declares no supported inferential ",
      "DE table (%s). Declared files: %s. Configure modern_de.features to include ",
      "one of the registry inferential DE methods (%s) and rerun modern_de."),
      info$path,
      paste(vapply(dynamic_methods, function(x) x$file, character(1)), collapse = ", "),
      paste(declared, collapse = ", "),
      paste(names(dynamic_methods), collapse = ", ")), call. = FALSE)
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
