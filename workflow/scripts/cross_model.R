# Helpers for the global cross-model step (step_cross_model.R).
#
# Design rules:
#   * Inputs are read only through the active per-model modern_de.manifest.json
#     (declared files + recorded sizes); stale files are never discovered by
#     directory scanning.
#   * Every comparable effect is log2 fold change. Unsupported methods, missing
#     required columns/files or changed file sizes make the model explicitly
#     unavailable instead of silently mixing incomparable values.
#   * Descriptive two-sample comparisons (two_sample_log2fc_only, no p-values)
#     are always kept in a separate class from inferential DESeq2/limma models:
#     separate matrices, heatmaps, similarity/clusters and no intersections of
#     "significant" genes for descriptive comparisons.
#   * Missing genes/values stay NA; no zero-fill/imputation.

cm_default_config <- function() {
  list(
    padj_threshold = 0.05,
    lfc_threshold = 1.0,
    top_genes = 50L,
    max_intersections = 20L,
    min_common_genes = 10L,
    similarity_method = "spearman",
    cluster_correlation_threshold = 0.5,
    gene_cluster_k = 4L
  )
}

cm_scalar <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  v <- x[[1]]
  if (is.null(v) || !length(v)) return(NULL)
  s <- trimws(as.character(v[1]))
  if (is.na(s) || !nzchar(s)) NULL else s
}

cm_merge_config <- function(raw) {
  cfg <- cm_default_config()
  if (is.null(raw)) return(cfg)
  if (!is.list(raw) || (length(raw) && is.null(names(raw)))) {
    stop("`cross_model` configuration must be a mapping")
  }
  for (nm in names(raw)) {
    val <- raw[[nm]]
    if (!(nm %in% names(cfg))) stop("unknown `cross_model` configuration key: ", nm)
    if (is.null(val)) next
    if (nm %in% c("top_genes", "max_intersections", "min_common_genes", "gene_cluster_k")) {
      num <- suppressWarnings(as.numeric(val[1]))
      if (!is.finite(num) || num != floor(num)) stop("`cross_model.", nm, "` must be an integer")
      cfg[[nm]] <- as.integer(num)
    } else if (nm == "similarity_method") {
      s <- tolower(trimws(as.character(val[1])))
      if (!(s %in% c("spearman", "pearson"))) {
        stop("`cross_model.similarity_method` must be 'spearman' or 'pearson'")
      }
      cfg[[nm]] <- s
    } else {
      num <- suppressWarnings(as.numeric(val[1]))
      if (!is.finite(num)) stop("`cross_model.", nm, "` must be a finite number")
      cfg[[nm]] <- num
    }
  }
  if (cfg$padj_threshold < 0 || cfg$padj_threshold > 1) {
    stop("`cross_model.padj_threshold` must be between 0 and 1")
  }
  if (cfg$lfc_threshold < 0) stop("`cross_model.lfc_threshold` must be >= 0")
  if (cfg$top_genes < 1L) stop("`cross_model.top_genes` must be >= 1")
  if (cfg$max_intersections < 1L) stop("`cross_model.max_intersections` must be >= 1")
  if (cfg$min_common_genes < 1L) stop("`cross_model.min_common_genes` must be >= 1")
  if (cfg$cluster_correlation_threshold < -1 || cfg$cluster_correlation_threshold > 1) {
    stop("`cross_model.cluster_correlation_threshold` must be between -1 and 1")
  }
  if (cfg$gene_cluster_k < 2L) stop("`cross_model.gene_cluster_k` must be >= 2")
  cfg
}

cm_read_tsv <- function(path) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    df <- data.table::fread(path, sep = "\t", header = TRUE, data.table = FALSE,
                            check.names = FALSE, showProgress = FALSE)
  } else {
    df <- utils::read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                            stringsAsFactors = FALSE, quote = "")
  }
  df
}

cm_declared_files <- function(manifest) {
  if (is.null(manifest$files) || !length(manifest$files)) return(character())
  files <- as.character(unlist(manifest$files, use.names = FALSE))
  unique(files[!is.na(files) & nzchar(files)])
}

cm_declared_problem <- function(manifest, base_dir, rel) {
  declared <- cm_declared_files(manifest)
  if (!(rel %in% declared)) {
    return(sprintf("'%s' is not declared in active modern_de.manifest.json", rel))
  }
  fp <- file.path(base_dir, rel)
  if (!file.exists(fp) || dir.exists(fp)) {
    return(sprintf("declared file '%s' is missing on disk", rel))
  }
  sizes <- manifest$file_sizes
  if (is.list(sizes) && !is.null(names(sizes)) && rel %in% names(sizes)) {
    exp <- suppressWarnings(as.numeric(unlist(sizes[[rel]], use.names = FALSE)[1]))
    act <- suppressWarnings(as.numeric(file.info(fp)$size))
    if (is.finite(exp) && is.finite(act) && act != exp) {
      return(sprintf("declared file '%s' changed size (%s on disk != %s recorded in manifest)",
                     rel, format(act, scientific = FALSE, trim = TRUE),
                     format(exp, scientific = FALSE, trim = TRUE)))
    }
  }
  NULL
}

cm_extract_direction <- function(manifest) {
  c_info <- manifest$contrast
  if (is.list(c_info) && !is.null(c_info$factor) &&
      !is.null(c_info$numerator) && !is.null(c_info$denominator)) {
    f <- cm_scalar(c_info$factor)
    num <- cm_scalar(c_info$numerator)
    den <- cm_scalar(c_info$denominator)
    if (!is.null(f) && !is.null(num) && !is.null(den)) {
      return(list(direction = sprintf("%s:%s_vs_%s", f, num, den), source = "manifest.contrast"))
    }
  }
  tsg <- manifest$two_sample_groups
  if (is.list(tsg) && !is.null(tsg$numerator) && !is.null(tsg$denominator)) {
    num <- cm_scalar(tsg$numerator)
    den <- cm_scalar(tsg$denominator)
    if (!is.null(num) && !is.null(den)) {
      return(list(direction = sprintf("two_sample:%s_vs_%s", num, den),
                  source = "manifest.two_sample_groups"))
    }
  }
  for (key in c("limma_effect", "coefficient", "deseq2_coefficient", "effect_description")) {
    val <- cm_scalar(manifest[[key]])
    if (!is.null(val)) {
      return(list(direction = val, source = paste0("manifest.", key)))
    }
  }
  list(direction = "", source = "")
}

cm_coerce_numeric_column <- function(v, col, rel) {
  if (is.logical(v) && all(is.na(v))) return(rep(NA_real_, length(v)))
  if (is.numeric(v) || is.integer(v)) return(as.numeric(v))
  ch <- trimws(as.character(v))
  parsed <- suppressWarnings(as.numeric(ch))
  known_missing <- is.na(ch) | !nzchar(ch) | toupper(ch) %in% c("NA", "NAN", "INF", "-INF")
  bad <- !known_missing & is.na(parsed)
  if (any(bad)) {
    stop(sprintf("column '%s' in '%s' contains non-numeric value(s), e.g. %s",
                 col, rel, paste(utils::head(unique(ch[bad]), 3), collapse = ", ")))
  }
  parsed[!is.na(parsed) & !is.finite(parsed)] <- NA_real_
  parsed
}

cm_empty_summary <- function(name, slug) {
  data.frame(
    model = as.character(name), slug = as.character(slug),
    manifest_path = sprintf("models/%s/modern/modern_de.manifest.json", slug),
    manifest_status = "", model_class = "unavailable",
    method = "", method_key = "", method_label = "", de_file = "",
    effect_column = "", effect_units = "", effect_estimator = "",
    direction = "", direction_source = "", direction_verified = FALSE,
    contrast_reversed_of = "", comparability_status = "",
    significance_status = "", geneset_collection = "", geneset_file = "",
    geneset_status = "", n_genes = 0L, n_genes_finite_effect = 0L,
    reason = "", stringsAsFactors = FALSE
  )
}

# Analyse one configured model from its active modern_de manifest. Returns
# list(summary = one-row data.frame, de = data.frame|NULL,
#      geneset = data.frame|NULL, warnings = data.frame|NULL,
#      model_name = name, slug = slug).
cm_analyze_model <- function(entry, results_dir, expected_organism = NULL) {
  if (is.list(entry)) {
    name <- cm_scalar(entry$name)
    slug <- cm_scalar(entry$slug)
  } else {
    name <- cm_scalar(entry)
    slug <- name
  }
  if (is.null(name)) name <- slug
  if (is.null(slug)) slug <- name
  if (is.null(name) || is.null(slug)) stop("configured model entry must have non-empty name and slug")

  s <- cm_empty_summary(name, slug)
  warnings <- list()
  add_w <- function(code, severity, target, message) {
    warnings[[length(warnings) + 1L]] <<- data.frame(
      warning_code = code, severity = severity, target = target,
      message = message, stringsAsFactors = FALSE)
  }
  fail <- function(manifest_status, reason, code = "model_unavailable") {
    s$manifest_status <<- manifest_status
    s$model_class <<- "unavailable"
    s$reason <<- reason
    s$comparability_status <<- paste0("excluded: ", reason)
    s$significance_status <<- "excluded"
    s$geneset_status <<- "not available (model unavailable)"
    add_w(code, "warning", slug, sprintf("model '%s' unavailable: %s", name, reason))
    list(summary = s, de = NULL, geneset = NULL,
         warnings = if (length(warnings)) do.call(rbind, warnings) else NULL,
         model_name = name, slug = slug)
  }

  modern_dir <- file.path(results_dir, "models", slug, "modern")
  manifest_path <- file.path(modern_dir, "modern_de.manifest.json")
  if (!file.exists(manifest_path) || dir.exists(manifest_path)) {
    return(fail("missing", "active modern_de.manifest.json is missing", "missing_manifest"))
  }
  manifest <- tryCatch(jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
                       error = function(e) e)
  if (inherits(manifest, "error")) {
    return(fail("invalid", sprintf("cannot parse modern_de.manifest.json: %s",
                                   conditionMessage(manifest)), "invalid_manifest"))
  }
  if (!is.list(manifest)) return(fail("invalid", "modern_de.manifest.json is not a JSON object", "invalid_manifest"))
  s$manifest_status <- "ok"

  m_step <- cm_scalar(manifest$step)
  if (is.null(m_step) || !identical(m_step, "modern_de")) {
    return(fail("invalid", sprintf("manifest step is '%s', expected 'modern_de'",
                                   if (is.null(m_step)) "<missing>" else m_step), "invalid_manifest"))
  }
  m_slug <- cm_scalar(manifest$slug)
  if (is.null(m_slug) || !identical(m_slug, slug)) {
    return(fail("invalid", sprintf("manifest slug is '%s', expected '%s'",
                                   if (is.null(m_slug)) "<missing>" else m_slug, slug), "invalid_manifest"))
  }
  m_model <- cm_scalar(manifest$model)
  if (!is.null(m_model) && !identical(m_model, name)) {
    return(fail("invalid", sprintf("manifest model is '%s', expected '%s'", m_model, name), "invalid_manifest"))
  }
  m_org <- cm_scalar(manifest$organism)
  if (!is.null(expected_organism) && nzchar(expected_organism) &&
      !is.null(m_org) && !identical(tolower(m_org), tolower(expected_organism))) {
    return(fail("invalid", sprintf("manifest organism is '%s', expected '%s'", m_org, expected_organism), "invalid_manifest"))
  }

  method <- cm_scalar(manifest$method)
  s$method <- if (is.null(method)) "" else method
  if (is.null(method)) {
    return(fail("invalid", "active modern_de.manifest.json has no method field", "invalid_manifest"))
  }

  declared <- cm_declared_files(manifest)
  geneset_df <- NULL
  geneset_collection <- ""
  geneset_file <- ""

  # ---- two-sample descriptive mode ----------------------------------------
  if (identical(method, "two_sample_log2fc_only")) {
    s$model_class <- "descriptive"
    s$method_key <- "two_sample_log2fc_only"
    s$method_label <- "descriptive two-sample log2FC (no p-values)"
    s$effect_column <- "log2FoldChange"
    s$effect_units <- "log2FC"
    s$effect_estimator <- "descriptive two-sample log2FC (1 vs 1; no p-values)"
    d <- cm_extract_direction(manifest)
    s$direction <- d$direction
    s$direction_source <- d$source
    s$direction_verified <- nzchar(d$direction)
    de_rel <- "de_log2fc_only.tsv"
    s$de_file <- de_rel
    problem <- cm_declared_problem(manifest, modern_dir, de_rel)
    if (!is.null(problem)) return(fail("ok", problem, "missing_de_table"))
    df <- tryCatch(cm_read_tsv(file.path(modern_dir, de_rel)),
                   error = function(e) e)
    if (inherits(df, "error")) {
      return(fail("ok", sprintf("cannot read %s: %s", de_rel, conditionMessage(df)), "invalid_de_table"))
    }
    if (!("gene_id" %in% names(df))) return(fail("ok", sprintf("%s has no gene_id column", de_rel), "invalid_de_table"))
    if (!("log2FoldChange" %in% names(df))) {
      return(fail("ok", sprintf("%s has no log2FoldChange column", de_rel), "invalid_de_table"))
    }
    gid <- trimws(as.character(df$gene_id))
    if (any(is.na(gid) | !nzchar(gid))) return(fail("ok", sprintf("%s contains empty gene_id values", de_rel), "invalid_de_table"))
    if (anyDuplicated(gid)) return(fail("ok", sprintf("%s contains duplicate gene_id values", de_rel), "invalid_de_table"))
    err_holder <- NULL
    eff <- tryCatch(cm_coerce_numeric_column(df$log2FoldChange, "log2FoldChange", de_rel),
                    error = function(e) { err_holder <<- conditionMessage(e); NULL })
    if (!is.null(err_holder)) return(fail("ok", err_holder, "invalid_de_table"))
    out_df <- data.frame(
      gene_id = gid, effect = eff, padj = NA_real_,
      symbol = if ("symbol" %in% names(df)) as.character(df$symbol) else NA_character_,
      model_class = "descriptive", stringsAsFactors = FALSE
    )
    s$n_genes <- nrow(out_df)
    s$n_genes_finite_effect <- sum(is.finite(out_df$effect))
    if (!s$direction_verified) {
      s$comparability_status <- "descriptive_only_separate; direction not recorded (explicit flag)"
      add_w("direction_unverified", "warning", slug,
            sprintf("model '%s': effect direction is not recorded in manifest; kept in descriptive class with explicit flag", name))
    } else {
      s$comparability_status <- "descriptive_only_separate"
    }
    s$significance_status <- "not applicable (descriptive two-sample; no p-values)"
    s$geneset_status <- "not applicable (descriptive two-sample; no inferential gene-set scores)"
    return(list(summary = s, de = out_df, geneset = NULL,
                warnings = if (length(warnings)) do.call(rbind, warnings) else NULL,
                model_name = name, slug = slug))
  }

  if (!identical(method, "deseq2/limma")) {
    return(fail("ok", sprintf("unsupported modern_de method '%s'", method), "unsupported_method"))
  }

  # ---- inferential DESeq2 / limma -----------------------------------------
  s$model_class <- "inferential"
  candidates <- list()
  d_named <- cm_scalar(manifest$deseq2_output_file)
  if (is.null(d_named) && is.list(manifest$deseq2_shrinkage)) {
    d_named <- cm_scalar(manifest$deseq2_shrinkage$output_file)
  }
  shrink_label <- NULL
  shrink_est <- NULL
  if (is.list(manifest$deseq2_shrinkage)) {
    shrink_label <- cm_scalar(manifest$deseq2_shrinkage$method_label)
    shrink_est <- cm_scalar(manifest$deseq2_shrinkage$estimate)
  }
  if (!is.null(d_named)) {
    if (!(d_named %in% c("de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv"))) {
      return(fail("ok", sprintf("unsupported DESeq2 output file declared in manifest: %s", d_named), "unsupported_method"))
    }
    is_mle <- identical(d_named, "de_deseq2_mle.tsv")
    lbl <- if (!is.null(shrink_label)) shrink_label else if (is_mle) "DESeq2 (MLE log2FC; unshrunken)" else "DESeq2 + apeglm"
    est <- if (!is.null(shrink_est)) shrink_est else if (is_mle) "MLE log2FC (unshrunken)" else "apeglm-shrunk log2FC"
    candidates[[length(candidates) + 1L]] <- list(
      key = if (is_mle) "deseq2_mle" else "deseq2_apeglm", file = d_named,
      label = lbl, effect_col = "log2FoldChange", padj_col = "padj",
      estimator = est, priority = 1L
    )
  }
  for (spec in list(
    list(key = "limma_voom", file = "de_limma_voom.tsv", label = "limma-voom",
         effect_col = "logFC", padj_col = "padj", estimator = "limma-voom log2FC", priority = 2L),
    list(key = "limma_trend", file = "de_limma_trend.tsv", label = "limma-trend",
         effect_col = "logFC", padj_col = "padj", estimator = "limma-trend log2FC", priority = 3L)
  )) {
    if (spec$file %in% declared) candidates[[length(candidates) + 1L]] <- spec
  }
  if (!length(candidates)) {
    return(fail("ok", "active manifest (method='deseq2/limma') declares no supported inferential DE table (de_deseq2_*.tsv, de_limma_voom.tsv, de_limma_trend.tsv)", "missing_de_table"))
  }
  pr <- vapply(candidates, function(x) as.numeric(x$priority), numeric(1))
  cand <- candidates[[order(pr)[1]]]
  s$method_key <- cand$key
  s$method_label <- cand$label
  s$de_file <- cand$file
  s$effect_column <- cand$effect_col
  s$effect_units <- "log2FC"
  s$effect_estimator <- cand$estimator
  d <- cm_extract_direction(manifest)
  s$direction <- d$direction
  s$direction_source <- d$source
  s$direction_verified <- nzchar(d$direction)

  problem <- cm_declared_problem(manifest, modern_dir, cand$file)
  if (!is.null(problem)) return(fail("ok", problem, "missing_de_table"))
  df <- tryCatch(cm_read_tsv(file.path(modern_dir, cand$file)),
                 error = function(e) e)
  if (inherits(df, "error")) {
    return(fail("ok", sprintf("cannot read %s: %s", cand$file, conditionMessage(df)), "invalid_de_table"))
  }
  required_cols <- c("gene_id", cand$effect_col, cand$padj_col)
  miss <- setdiff(required_cols, names(df))
  if (length(miss)) {
    return(fail("ok", sprintf("%s is missing required column(s): %s", cand$file, paste(miss, collapse = ", ")), "invalid_de_table"))
  }
  gid <- trimws(as.character(df$gene_id))
  if (any(is.na(gid) | !nzchar(gid))) return(fail("ok", sprintf("%s contains empty gene_id values", cand$file), "invalid_de_table"))
  if (anyDuplicated(gid)) return(fail("ok", sprintf("%s contains duplicate gene_id values", cand$file), "invalid_de_table"))
  err_holder <- NULL
  eff <- tryCatch(cm_coerce_numeric_column(df[[cand$effect_col]], cand$effect_col, cand$file),
                  error = function(e) { err_holder <<- conditionMessage(e); NULL })
  if (!is.null(err_holder)) return(fail("ok", err_holder, "invalid_de_table"))
  padj <- tryCatch(cm_coerce_numeric_column(df[[cand$padj_col]], cand$padj_col, cand$file),
                   error = function(e) { err_holder <<- conditionMessage(e); NULL })
  if (!is.null(err_holder)) return(fail("ok", err_holder, "invalid_de_table"))
  out_df <- data.frame(
    gene_id = gid, effect = eff, padj = padj,
    symbol = if ("symbol" %in% names(df)) as.character(df$symbol) else NA_character_,
    model_class = "inferential", stringsAsFactors = FALSE
  )
  s$n_genes <- nrow(out_df)
  s$n_genes_finite_effect <- sum(is.finite(out_df$effect))
  if (!s$direction_verified) {
    s$comparability_status <- "included (inferential; direction unverified; explicit flag)"
    add_w("direction_unverified", "warning", slug,
          sprintf("model '%s': effect direction is not recorded in manifest; included with explicit flag", name))
  } else {
    s$comparability_status <- "included (inferential)"
  }
  s$significance_status <- "ok (padj and |log2FC| thresholds)"

  # Gene sets: declared fgsea tables only (H preferred, otherwise first sorted)
  fg_files <- sort(declared[grepl("^fgsea_.*\\.tsv$", declared) & !grepl("[/\\\\]", declared)])
  fg_rel <- if ("fgsea_H.tsv" %in% fg_files) "fgsea_H.tsv" else if (length(fg_files)) fg_files[1] else ""
  if (!nzchar(fg_rel)) {
    s$geneset_status <- "skipped (no fgsea_*.tsv declared in active modern_de.manifest.json)"
    add_w("geneset_unavailable", "warning", slug,
          sprintf("model '%s': no fgsea_*.tsv declared in active modern_de.manifest.json; gene-set matrix column is NA", name))
  } else {
    s$geneset_file <- fg_rel
    s$geneset_collection <- sub("^fgsea_(.*)\\.tsv$", "\\1", fg_rel)
    problem <- cm_declared_problem(manifest, modern_dir, fg_rel)
    if (!is.null(problem)) {
      s$geneset_status <- paste0("unavailable (", problem, ")")
      add_w("geneset_unavailable", "warning", slug,
            sprintf("model '%s': %s; gene-set matrix column is NA", name, problem))
    } else {
      gs <- tryCatch(cm_read_tsv(file.path(modern_dir, fg_rel)),
                     error = function(e) NULL)
      if (is.null(gs)) {
        s$geneset_status <- sprintf("unavailable (cannot read %s)", fg_rel)
        add_w("geneset_unavailable", "warning", slug,
              sprintf("model '%s': cannot read %s; gene-set matrix column is NA", name, fg_rel))
      } else {
        miss_gs <- setdiff(c("pathway", "NES", "padj"), names(gs))
        if (length(miss_gs)) {
          s$geneset_status <- sprintf("unavailable (%s missing column(s): %s)", fg_rel, paste(miss_gs, collapse = ", "))
          add_w("geneset_unavailable", "warning", slug,
                sprintf("model '%s': %s; gene-set matrix column is NA", name, s$geneset_status))
        } else {
          pw <- trimws(as.character(gs$pathway))
          ok_row <- !is.na(pw) & nzchar(pw) & !duplicated(pw)
          if (anyDuplicated(pw[!is.na(pw) & nzchar(pw)])) {
            s$geneset_status <- sprintf("unavailable (%s contains duplicate pathway IDs)", fg_rel)
            add_w("geneset_unavailable", "warning", slug,
                  sprintf("model '%s': %s; gene-set matrix column is NA", name, s$geneset_status))
          } else {
            nes <- tryCatch(cm_coerce_numeric_column(gs$NES, "NES", fg_rel),
                            error = function(e) NULL)
            p_gs <- tryCatch(cm_coerce_numeric_column(gs$padj, "padj", fg_rel),
                             error = function(e) NULL)
            if (is.null(nes) || is.null(p_gs)) {
              s$geneset_status <- sprintf("unavailable (%s has non-numeric NES/padj values)", fg_rel)
              add_w("geneset_unavailable", "warning", slug,
                    sprintf("model '%s': %s; gene-set matrix column is NA", name, s$geneset_status))
            } else {
              geneset_df <- data.frame(
                pathway = pw[ok_row], NES = nes[ok_row], padj = p_gs[ok_row],
                pathway_name = if ("pathway_name" %in% names(gs)) as.character(gs$pathway_name)[ok_row] else NA_character_,
                stringsAsFactors = FALSE
              )
              if (!nrow(geneset_df)) {
                s$geneset_status <- sprintf("empty (%s; 0 usable gene sets)", fg_rel)
                add_w("geneset_unavailable", "warning", slug,
                      sprintf("model '%s': %s has 0 usable gene sets; gene-set matrix column is NA", name, fg_rel))
                geneset_df <- NULL
              } else {
                s$geneset_status <- sprintf("ok (%s; %d sets)", fg_rel, nrow(geneset_df))
              }
            }
          }
        }
      }
    }
  }
  list(summary = s, de = out_df, geneset = geneset_df,
       warnings = if (length(warnings)) do.call(rbind, warnings) else NULL,
       model_name = name, slug = slug)
}

cm_matrix_from_tables <- function(tables, slugs) {
  if (!length(slugs)) {
    return(matrix(numeric(0), nrow = 0L, ncol = 0L,
                  dimnames = list(character(), character())))
  }
  gene_lists <- lapply(slugs, function(sl) {
    d <- tables[[sl]]
    if (is.null(d) || !nrow(d)) character() else as.character(d$gene_id)
  })
  all_genes <- sort(unique(as.character(unlist(gene_lists, use.names = FALSE))))
  mat <- matrix(NA_real_, nrow = length(all_genes), ncol = length(slugs),
                dimnames = list(all_genes, slugs))
  if (length(all_genes)) {
    for (sl in slugs) {
      d <- tables[[sl]]
      if (is.null(d) || !nrow(d)) next
      idx <- match(d$gene_id, all_genes)
      keep <- !is.na(idx)
      mat[idx[keep], sl] <- d$effect[keep]
    }
  }
  mat
}

cm_matrix_to_wide_df <- function(mat, first_col = "gene_id") {
  if (is.null(dim(mat)) || ncol(mat) == 0L) {
    out <- data.frame(first = character(0), stringsAsFactors = FALSE)
    names(out)[1] <- first_col
    return(out)
  }
  ids <- rownames(mat)
  if (is.null(ids)) ids <- character(nrow(mat))
  out <- data.frame(ids, stringsAsFactors = FALSE)
  names(out)[1] <- first_col
  for (j in seq_len(ncol(mat))) {
    out[[colnames(mat)[j]]] <- unname(mat[, j])
  }
  out
}

cm_build_geneset_matrices <- function(gs_tables, slugs) {
  slugs <- slugs[vapply(slugs, function(sl) {
    d <- gs_tables[[sl]]
    !is.null(d) && nrow(d) > 0
  }, logical(1))]
  if (!length(slugs)) {
    empty <- matrix(numeric(0), nrow = 0L, ncol = 0L,
                    dimnames = list(character(), character()))
    return(list(nes = empty, padj = empty, slugs = character(),
                nes_df = cm_matrix_to_wide_df(empty, "gene_set"),
                padj_df = cm_matrix_to_wide_df(empty, "gene_set")))
  }
  pw_lists <- lapply(slugs, function(sl) as.character(gs_tables[[sl]]$pathway))
  all_pw <- sort(unique(unlist(pw_lists, use.names = FALSE)))
  nes <- matrix(NA_real_, nrow = length(all_pw), ncol = length(slugs),
                dimnames = list(all_pw, slugs))
  padj <- matrix(NA_real_, nrow = length(all_pw), ncol = length(slugs),
                 dimnames = list(all_pw, slugs))
  for (sl in slugs) {
    d <- gs_tables[[sl]]
    idx <- match(d$pathway, all_pw)
    keep <- !is.na(idx)
    nes[idx[keep], sl] <- d$NES[keep]
    padj[idx[keep], sl] <- d$padj[keep]
  }
  list(nes = nes, padj = padj, slugs = slugs,
       nes_df = cm_matrix_to_wide_df(nes, "gene_set"),
       padj_df = cm_matrix_to_wide_df(padj, "gene_set"))
}

cm_pairwise_similarity <- function(tables, slugs, names_map, method, min_common_genes) {
  n <- length(slugs)
  empty <- data.frame(
    model_a_slug = character(), model_b_slug = character(),
    model_a = character(), model_b = character(),
    n_common_genes = integer(), correlation = numeric(),
    method = character(), status = character(), stringsAsFactors = FALSE)
  if (n < 2L) {
    mat <- matrix(NA_real_, nrow = n, ncol = n, dimnames = list(slugs, slugs))
    if (n == 1L) mat[1, 1] <- 1
    return(list(long = empty, matrix = mat, n_models = n))
  }
  rows <- list()
  mat <- matrix(NA_real_, nrow = n, ncol = n, dimnames = list(slugs, slugs))
  diag(mat) <- 1
  for (i in seq_len(n - 1L)) {
    for (j in seq(i + 1L, n)) {
      si <- slugs[i]; sj <- slugs[j]
      di <- tables[[si]]; dj <- tables[[sj]]
      common <- intersect(as.character(di$gene_id), as.character(dj$gene_id))
      vi <- di$effect[match(common, di$gene_id)]
      vj <- dj$effect[match(common, dj$gene_id)]
      ok <- is.finite(vi) & is.finite(vj)
      n_ok <- sum(ok)
      r <- NA_real_
      status <- "ok"
      if (n_ok < min_common_genes) {
        status <- sprintf("insufficient_common_genes (< %d)", min_common_genes)
      } else {
        r <- tryCatch(suppressWarnings(stats::cor(vi[ok], vj[ok], method = method)),
                      error = function(e) NA_real_)
        if (!is.finite(r)) {
          r <- NA_real_
          status <- "undefined (constant or non-finite values)"
        } else {
          r <- max(-1, min(1, r))
        }
      }
      mat[i, j] <- r
      mat[j, i] <- r
      rows[[length(rows) + 1L]] <- data.frame(
        model_a_slug = si, model_b_slug = sj,
        model_a = unname(names_map[[si]]), model_b = unname(names_map[[sj]]),
        n_common_genes = as.integer(n_ok), correlation = r,
        method = method, status = status, stringsAsFactors = FALSE)
    }
  }
  list(long = do.call(rbind, rows), matrix = mat, n_models = n)
}

cm_cluster_models <- function(cor_mat, names_map, threshold) {
  empty_df <- data.frame(model_slug = character(), model_name = character(),
                         cluster = integer(), stringsAsFactors = FALSE)
  n <- nrow(cor_mat)
  if (n < 2L) {
    return(list(ok = FALSE, cluster_df = empty_df, hc = NULL,
                status = "skipped (fewer than 2 comparable models in class)",
                warnings = data.frame(warning_code = character(), severity = character(),
                                      target = character(), message = character(),
                                      stringsAsFactors = FALSE)))
  }
  warnings <- list()
  d <- 1 - cor_mat
  diag(d) <- 0
  na_pairs <- sum(is.na(d[upper.tri(d)]))
  if (any(is.na(d[upper.tri(d)]))) {
    d[is.na(d)] <- 1
    diag(d) <- 0
    warnings[[length(warnings) + 1L]] <- data.frame(
      warning_code = "missing_similarity_distance_set_to_1", severity = "warning",
      target = "similarity", message = sprintf(
        "%d model pair(s) had undefined correlation; distance 1 used explicitly for clustering", na_pairs),
      stringsAsFactors = FALSE)
  }
  hc <- tryCatch(stats::hclust(stats::as.dist(d), method = "average"),
                 error = function(e) NULL)
  if (is.null(hc)) {
    return(list(ok = FALSE, cluster_df = empty_df, hc = NULL,
                status = "skipped (hclust failed on similarity distances)",
                warnings = if (length(warnings)) do.call(rbind, warnings) else
                  data.frame(warning_code = character(), severity = character(),
                             target = character(), message = character(),
                             stringsAsFactors = FALSE)))
  }
  h <- max(0, 1 - threshold)
  cl <- tryCatch(stats::cutree(hc, h = h), error = function(e) stats::cutree(hc, k = 1L))
  cluster_df <- data.frame(
    model_slug = rownames(cor_mat),
    model_name = vapply(rownames(cor_mat), function(sl) {
      v <- names_map[[sl]]; if (is.null(v)) sl else as.character(v)
    }, character(1)),
    cluster = as.integer(cl),
    stringsAsFactors = FALSE
  )
  wdf <- if (length(warnings)) do.call(rbind, warnings) else
    data.frame(warning_code = character(), severity = character(),
               target = character(), message = character(), stringsAsFactors = FALSE)
  list(ok = TRUE, cluster_df = cluster_df, hc = hc,
       status = sprintf("ok (average-linkage on 1 - %s; cut height %.3f -> %d cluster(s))",
                        "correlation", h, length(unique(cl))),
       warnings = wdf)
}

cm_cluster_genes <- function(mat, top_genes, k, names_map = NULL) {
  empty_df <- data.frame(gene_id = character(), gene_cluster = integer(),
                         mean_abs_effect = numeric(), stringsAsFactors = FALSE)
  if (nrow(mat) < 2L || ncol(mat) < 2L) {
    return(list(ok = FALSE, cluster_df = empty_df, hc = NULL,
                status = "skipped (requires >=2 models and >=2 genes)"))
  }
  complete <- apply(mat, 1, function(r) all(is.finite(r)))
  if (sum(complete) < 2L) {
    return(list(ok = FALSE, cluster_df = empty_df, hc = NULL,
                status = "skipped (fewer than 2 genes complete across all inferential models)"))
  }
  sub <- mat[complete, , drop = FALSE]
  score <- apply(sub, 1, function(r) mean(abs(r)))
  ord <- order(-score, rownames(sub))
  take <- ord[seq_len(min(as.integer(top_genes), length(ord)))]
  sub <- sub[take, , drop = FALSE]
  score <- score[take]
  hc <- tryCatch(stats::hclust(stats::dist(sub, method = "euclidean"), method = "average"),
                 error = function(e) NULL)
  if (is.null(hc)) {
    return(list(ok = FALSE, cluster_df = empty_df, hc = NULL,
                status = "skipped (gene hclust failed)"))
  }
  k_use <- min(as.integer(k), nrow(sub))
  cl <- stats::cutree(hc, k = k_use)
  cluster_df <- data.frame(
    gene_id = rownames(sub),
    gene_cluster = as.integer(cl),
    mean_abs_effect = as.numeric(score),
    stringsAsFactors = FALSE
  )
  list(ok = TRUE, cluster_df = cluster_df, hc = hc,
       status = sprintf("ok (top %d complete genes by mean |log2FC|; k=%d; average-linkage Euclidean)",
                        nrow(sub), k_use))
}

cm_significant_genes <- function(inferential_tables, inferential_slugs, summary_df,
                                 padj_threshold, lfc_threshold) {
  rows <- list()
  for (sl in inferential_slugs) {
    d <- inferential_tables[[sl]]
    if (is.null(d) || !nrow(d)) next
    name <- summary_df$model[summary_df$slug == sl][1]
    sig <- is.finite(d$padj) & d$padj <= padj_threshold &
      is.finite(d$effect) & abs(d$effect) >= lfc_threshold
    if (!any(sig)) next
    dd <- d[sig, , drop = FALSE]
    rows[[length(rows) + 1L]] <- data.frame(
      model_slug = sl, model_name = name, model_class = "inferential",
      gene_id = as.character(dd$gene_id),
      symbol = ifelse(is.na(dd$symbol), "", as.character(dd$symbol)),
      effect_log2fc = dd$effect, padj = dd$padj,
      direction = ifelse(dd$effect > 0, "up", ifelse(dd$effect < 0, "down", "zero")),
      stringsAsFactors = FALSE
    )
  }
  if (!length(rows)) {
    return(data.frame(
      model_slug = character(), model_name = character(), model_class = character(),
      gene_id = character(), symbol = character(), effect_log2fc = numeric(),
      padj = numeric(), direction = character(), stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

cm_intersections <- function(sig_df, inferential_slugs, names_map) {
  empty_sum <- data.frame(
    pattern = character(), n_models = integer(), n_genes = integer(),
    model_slugs = character(), model_names = character(), genes = character(),
    stringsAsFactors = FALSE)
  empty_pair <- data.frame(
    model_a_slug = character(), model_b_slug = character(),
    model_a = character(), model_b = character(),
    n_sig_a = integer(), n_sig_b = integer(), overlap = integer(),
    union = integer(), jaccard = numeric(), stringsAsFactors = FALSE)
  if (!nrow(sig_df) || !length(inferential_slugs)) {
    return(list(summary = empty_sum, pairwise = empty_pair,
                status = "skipped (no significant inferential genes at configured thresholds)"))
  }
  all_genes <- sort(unique(as.character(sig_df$gene_id)))
  members <- lapply(all_genes, function(g) {
    inferential_slugs[vapply(inferential_slugs, function(sl) {
      any(sig_df$model_slug == sl & sig_df$gene_id == g)
    }, logical(1))]
  })
  patterns <- vapply(members, function(m) paste(m, collapse = ";"), character(1))
  genes_by_pattern <- split(all_genes, patterns)
  rows <- lapply(names(genes_by_pattern), function(pat) {
    gl <- sort(genes_by_pattern[[pat]])
    ms <- strsplit(pat, ";", fixed = TRUE)[[1]]
    data.frame(
      pattern = pat, n_models = length(ms), n_genes = length(gl),
      model_slugs = pat,
      model_names = paste(vapply(ms, function(sl) {
        v <- names_map[[sl]]; if (is.null(v)) sl else as.character(v)
      }, character(1)), collapse = "; "),
      genes = paste(gl, collapse = ";"), stringsAsFactors = FALSE
    )
  })
  sm <- do.call(rbind, rows)
  sm <- sm[order(-sm$n_genes, sm$pattern), , drop = FALSE]
  rownames(sm) <- NULL

  sig_sets <- lapply(inferential_slugs, function(sl) {
    unique(as.character(sig_df$gene_id[sig_df$model_slug == sl]))
  })
  names(sig_sets) <- inferential_slugs
  pairs <- list()
  if (length(inferential_slugs) >= 2L) {
    for (i in seq_len(length(inferential_slugs) - 1L)) {
      for (j in seq(i + 1L, length(inferential_slugs))) {
        a <- inferential_slugs[i]; b <- inferential_slugs[j]
        sa <- sig_sets[[a]]; sb <- sig_sets[[b]]
        ov <- length(intersect(sa, sb))
        un <- length(union(sa, sb))
        pairs[[length(pairs) + 1L]] <- data.frame(
          model_a_slug = a, model_b_slug = b,
          model_a = unname(names_map[[a]]), model_b = unname(names_map[[b]]),
          n_sig_a = length(sa), n_sig_b = length(sb),
          overlap = ov, union = un,
          jaccard = if (un > 0) ov / un else NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  pw <- if (length(pairs)) do.call(rbind, pairs) else empty_pair
  list(summary = sm, pairwise = pw,
       status = sprintf("ok (%d gene(s) in %d intersection pattern(s); %d inferential model(s))",
                        length(all_genes), nrow(sm), sum(vapply(sig_sets, length, integer(1)) > 0)))
}

cm_html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "NA"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

cm_df_to_html <- function(df, caption = NULL, max_rows = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return("<p class=\"empty\">No rows / not applicable.</p>")
  }
  if (!is.null(max_rows) && nrow(df) > max_rows) df <- df[seq_len(max_rows), , drop = FALSE]
  header <- paste0("<th>", cm_html_escape(names(df)), "</th>", collapse = "")
  rows_html <- vapply(seq_len(nrow(df)), function(i) {
    cells <- vapply(df, function(col) {
      v <- col[i]
      if (is.numeric(v) && is.finite(v)) {
        format(v, digits = 5, trim = TRUE, scientific = FALSE)
      } else {
        cm_html_escape(v)
      }
    }, character(1))
    paste0("<tr>", paste0("<td>", cells, "</td>", collapse = ""), "</tr>")
  }, character(1))
  cap <- if (!is.null(caption) && nzchar(caption)) {
    paste0("<caption>", cm_html_escape(caption), "</caption>")
  } else ""
  sprintf("<div class=\"table-wrap\"><table>%s<thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>",
          cap, header, paste(rows_html, collapse = "\n"))
}

cm_img_html <- function(out_dir, rel, caption) {
  p <- file.path(out_dir, rel)
  if (!file.exists(p) || is.na(file.info(p)$size) || file.info(p)$size <= 0) return("")
  if (requireNamespace("base64enc", quietly = TRUE)) {
    b64 <- gsub("[\r\n]", "", base64enc::base64encode(p))
    src <- paste0("data:image/png;base64,", b64)
  } else {
    src <- rel
  }
  sprintf("<figure><img src=\"%s\" alt=\"%s\" style=\"max-width:100%%;height:auto;\"><figcaption>%s</figcaption></figure>",
          src, cm_html_escape(caption), cm_html_escape(caption))
}

cm_render_report <- function(report, out_dir) {
  style <- paste(
    "body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:1.5rem auto;max-width:1400px;padding:0 1rem;color:#1b1b1b;line-height:1.45}",
    "h1{font-size:1.7rem}h2{font-size:1.3rem;margin-top:2rem;border-bottom:2px solid #e2e2e2;padding-bottom:.25rem}h3{font-size:1.05rem}",
    ".table-wrap{overflow-x:auto;max-width:100%;margin:.5rem 0 1rem 0}",
    "table{border-collapse:collapse;font-size:.82rem;width:100%}",
    "th,td{border:1px solid #d7d7d7;padding:.25rem .4rem;text-align:left;vertical-align:top}",
    "th{background:#f3f5f8}",
    "caption{text-align:left;font-weight:600;padding:.25rem 0;caption-side:top}",
    "figure{margin:1rem 0}figcaption{font-size:.85rem;color:#444}",
    ".note{background:#f7f9fc;border-left:4px solid #4c72b0;padding:.6rem .9rem;margin:.75rem 0}",
    ".warn{background:#fff7e6;border-left:4px solid #d99b00;padding:.6rem .9rem;margin:.75rem 0}"
  )
  th <- report$thresholds
  status_line <- sprintf(
    "<p>Overall status: <strong>%s</strong>. Configured models: %d; inferential: %d; descriptive two-sample: %d; unavailable: %d.</p>",
    cm_html_escape(report$status), report$n_configured, report$n_inferential,
    report$n_descriptive, report$n_unavailable)
  th_line <- sprintf(
    "<p>Thresholds: padj &le; %.4g, |log2FC| &ge; %.4g; similarity method: <code>%s</code>; model cluster correlation threshold: %.3f; top genes per heatmap: %d; min common genes: %d; gene clusters k: %d.</p>",
    th$padj_threshold, th$lfc_threshold, cm_html_escape(th$similarity_method),
    th$cluster_correlation_threshold, th$top_genes, th$min_common_genes, th$gene_cluster_k)

  lines <- c(
    "<!DOCTYPE html>", "<html lang=\"en\"><head><meta charset=\"utf-8\">",
    "<title>RTrans cross-model analysis</title>",
    paste0("<style>", style, "</style></head><body>"),
    "<h1>RTrans cross-model analysis</h1>", status_line, th_line,
    "<div class=\"note\"><strong>Separation rule:</strong> descriptive two-sample comparisons (<code>two_sample_log2fc_only</code>, no p-values) are never mixed with inferential DESeq2/limma models in matrices, heatmaps, similarity/clusters or significant-gene intersections. Descriptive results are shown in a separate section and have no significance/intersection rows.</div>"
  )
  if (nrow(report$warnings_df)) {
    lines <- c(lines, "<h2>Warnings and explicit statuses</h2>",
               cm_df_to_html(report$warnings_df, "Warnings / limitations recorded in the manifest"))
  }
  lines <- c(lines, "<h2>Models and comparability</h2>",
             cm_df_to_html(report$summary_df, "Per-model method, effect units, contrast direction and status", max_rows = 200L))

  lines <- c(lines, "<h2>Gene-by-model analysis (inferential)</h2>",
             sprintf("<p>Matrix: %d gene(s) &times; %d inferential model(s). Heatmap shows top %d genes by mean |log2FC|; NA cells are grey (missing gene/value, never zero-filled). %s</p>",
                     report$n_genes_inferential,
                     report$n_models_inferential,
                     min(report$thresholds$top_genes, max(1L, report$n_genes_inferential)),
                     cm_html_escape(report$gene_heatmap_note)),
             cm_img_html(out_dir, "plots/gene_heatmap_inferential.png", "Gene-by-model log2FC heatmap (inferential models)"),
             cm_df_to_html(report$gene_preview_inferential, "Preview: top genes by mean |log2FC| (inferential matrix)"))
  if (report$n_models_descriptive > 0L) {
    lines <- c(lines, "<h2>Gene-by-model analysis (descriptive two-sample, separate)</h2>",
               sprintf("<p>Matrix: %d gene(s) &times; %d descriptive model(s). No p-values exist; these values are kept separate from all inferential rankings/clusters/intersections.</p>",
                       report$n_genes_descriptive, report$n_models_descriptive),
               cm_img_html(out_dir, "plots/gene_heatmap_descriptive.png", "Gene-by-model log2FC heatmap (descriptive two-sample models)"),
               cm_df_to_html(report$gene_preview_descriptive, "Preview: top genes by mean |log2FC| (descriptive matrix)"))
  } else {
    lines <- c(lines, "<h2>Gene-by-model analysis (descriptive two-sample, separate)</h2>",
               "<p>No descriptive two-sample models available.</p>")
  }

  lines <- c(lines, "<h2>Gene-set-by-model analysis</h2>",
             sprintf("<p>Status: %s.</p>", cm_html_escape(report$geneset_status)),
             cm_img_html(out_dir, "plots/geneset_nes_heatmap.png", "Gene-set NES heatmap (fgsea, inferential models)"),
             cm_df_to_html(report$geneset_preview, "Preview: gene-set NES matrix (inferential models)"))

  lines <- c(lines, "<h2>Model similarity and clustering</h2>")
  for (cl in c("inferential", "descriptive")) {
    st <- report$similarity_status[[cl]]
    lines <- c(lines, sprintf("<h3>%s models</h3>", if (cl == "inferential") "Inferential" else "Descriptive two-sample"),
               sprintf("<p>Similarity status: %s. Model clustering: %s.</p>",
                       cm_html_escape(st), cm_html_escape(report$cluster_status[[cl]])),
               cm_img_html(out_dir, sprintf("plots/similarity_%s.png", cl),
                           sprintf("Pairwise %s correlation heatmap (%s models)", report$thresholds$similarity_method, cl)),
               cm_img_html(out_dir, sprintf("plots/model_dendrogram_%s.png", cl),
                           sprintf("Model clustering dendrogram (%s models)", cl)),
               cm_df_to_html(report$similarity_preview[[cl]], sprintf("Pairwise similarity (%s models)", cl)),
               cm_df_to_html(report$cluster_preview[[cl]], sprintf("Model clusters (%s models)", cl)))
  }

  lines <- c(lines, "<h2>Significant genes and intersections (inferential models)</h2>",
             sprintf("<p>Status: %s. Descriptive two-sample models are excluded from significance/intersections because they have no inferential p-values.</p>",
                     cm_html_escape(report$intersection_status)),
             cm_img_html(out_dir, "plots/intersections.png", "Top intersection patterns of significant genes"),
             cm_df_to_html(report$intersection_preview, "Intersection patterns across inferential models"),
             cm_df_to_html(report$pairwise_preview, "Pairwise overlap of significant genes"))

  lines <- c(lines, "<h2>Gene clustering (inferential genes)</h2>",
             sprintf("<p>Status: %s.</p>", cm_html_escape(report$gene_cluster_status)),
             cm_img_html(out_dir, "plots/gene_dendrogram_inferential.png", "Top complete genes clustering dendrogram"),
             cm_df_to_html(report$gene_cluster_preview, "Gene clusters (inferential matrix)"))

  lines <- c(lines, "<p>All aligned matrices, tables and plots are exported in <code>results/cross_model/</code>; every produced file and size is listed in <code>cross_model.manifest.json</code>.</p>",
             "</body></html>")
  lines
}

# ---- base-R plotting helpers ------------------------------------------------
cm_tile_plot <- function(mat, path, title, subtitle = NULL, max_rows = 50L,
                         row_order = NULL, fixed_lim = NULL) {
  mat <- as.matrix(mat)
  if (!length(mat) || nrow(mat) == 0L || ncol(mat) == 0L) return(FALSE)
  if (!is.numeric(mat)) storage.mode(mat) <- "double"
  rn <- rownames(mat); if (is.null(rn)) rn <- paste0("row", seq_len(nrow(mat)))
  cn <- colnames(mat); if (is.null(cn)) cn <- paste0("col", seq_len(ncol(mat)))
  if (!is.null(row_order)) {
    ord <- match(row_order, rn)
    ord <- ord[!is.na(ord)]
    ord <- c(ord, setdiff(seq_len(nrow(mat)), ord))
  } else {
    score <- apply(mat, 1, function(v) {
      v <- v[is.finite(v)]
      if (length(v)) mean(abs(v)) else -Inf
    })
    ord <- order(-score, rn)
  }
  keep <- ord[seq_len(min(as.integer(max_rows), length(ord)))]
  m <- mat[keep, , drop = FALSE]
  rn <- rn[keep]
  nr <- nrow(m); nc <- ncol(m)
  short <- function(x, n = 34L) ifelse(nchar(x) > n, paste0(substr(x, 1L, n - 3L), "..."), x)
  ok <- tryCatch({
    grDevices::png(path,
                   width = max(900L, min(4000L, as.integer(110L * nc + 300L))),
                   height = max(500L, min(4000L, as.integer(24L * nr + 180L))),
                   res = 120L)
    on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
    graphics::par(mar = c(8, 14, 4, 2) + 0.1)
    graphics::plot.new()
    graphics::plot.window(xlim = c(0, nc), ylim = c(0, nr))
    vals <- m[is.finite(m)]
    lim <- if (!is.null(fixed_lim)) fixed_lim else if (length(vals)) max(abs(vals)) else 1
    if (!is.finite(lim) || lim <= 0) lim <- 1
    pal <- grDevices::colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(101)
    for (i in seq_len(nr)) {
      for (j in seq_len(nc)) {
        v <- m[i, j]
        col <- if (is.finite(v)) {
          idx <- 1L + as.integer(floor((max(-lim, min(lim, v)) + lim) / (2 * lim) * 100))
          pal[max(1L, min(101L, idx))]
        } else "grey80"
        graphics::rect(j - 1, nr - i, j, nr - i + 1, col = col, border = "white")
      }
    }
    graphics::axis(1, at = seq_len(nc) - 0.5, labels = short(cn, 24L), las = 2,
                   cex.axis = if (nc > 20L) 0.5 else if (nc > 10L) 0.65 else 0.8,
                   tick = FALSE, line = -0.6)
    graphics::axis(2, at = rev(seq_len(nr)) - 0.5, labels = short(rn, 30L), las = 2,
                   cex.axis = if (nr > 25L) 0.5 else if (nr > 12L) 0.65 else 0.8,
                   tick = FALSE, line = -0.6)
    graphics::title(main = title, cex.main = 1.0)
    if (!is.null(subtitle) && nzchar(subtitle)) graphics::mtext(subtitle, side = 3, line = 0.25, cex = 0.75)
    graphics::box(col = "grey70")
    grDevices::dev.off()
    TRUE
  }, error = function(e) {
    if (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
    FALSE
  })
  if (!isTRUE(ok)) { try(unlink(path), silent = TRUE); return(FALSE) }
  file.exists(path) && is.finite(file.info(path)$size) && file.info(path)$size > 0
}

cm_heatmap_png <- function(mat, path, title, subtitle = NULL, max_rows = 50L,
                           row_order = NULL) {
  cm_tile_plot(mat, path, title, subtitle = subtitle, max_rows = max_rows,
               row_order = row_order)
}

cm_similarity_png <- function(cor_mat, path, title) {
  cm_tile_plot(cor_mat, path, title, max_rows = nrow(cor_mat),
               row_order = rownames(cor_mat), fixed_lim = 1)
}

cm_dendrogram_png <- function(hc, path, title) {
  if (is.null(hc)) return(FALSE)
  ok <- tryCatch({
    grDevices::png(path, width = 1200L, height = 750L, res = 120L)
    on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
    graphics::par(mar = c(6, 4, 4, 2) + 0.1)
    graphics::plot(hc, main = title, xlab = "", sub = "", hang = -1,
                   cex = 0.8, cex.main = 1.0, col = "#2f4f6f")
    grDevices::dev.off()
    TRUE
  }, error = function(e) {
    if (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
    FALSE
  })
  if (!isTRUE(ok)) { try(unlink(path), silent = TRUE); return(FALSE) }
  file.exists(path) && is.finite(file.info(path)$size) && file.info(path)$size > 0
}

cm_intersections_png <- function(int_summary, path, title, max_bars = 20L) {
  if (is.null(int_summary) || !nrow(int_summary)) return(FALSE)
  d <- int_summary[seq_len(min(as.integer(max_bars), nrow(int_summary))), , drop = FALSE]
  labels <- ifelse(nchar(d$pattern) > 42L,
                   paste0(substr(d$pattern, 1L, 39L), "..."), d$pattern)
  vals <- as.numeric(d$n_genes)
  ok <- tryCatch({
    grDevices::png(path, width = 1250L,
                   height = max(500L, as.integer(42L * nrow(d) + 200L)), res = 120L)
    on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
    graphics::par(mar = c(4.5, 18, 4, 2) + 0.1)
    graphics::barplot(rev(vals), names.arg = rev(labels), horiz = TRUE, las = 1,
                      cex.names = if (nrow(d) > 12L) 0.55 else 0.7,
                      col = "#4c72b0", border = NA,
                      xlab = "Number of significant genes", main = title)
    graphics::box(col = "grey70")
    grDevices::dev.off()
    TRUE
  }, error = function(e) {
    if (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
    FALSE
  })
  if (!isTRUE(ok)) { try(unlink(path), silent = TRUE); return(FALSE) }
  file.exists(path) && is.finite(file.info(path)$size) && file.info(path)$size > 0
}
