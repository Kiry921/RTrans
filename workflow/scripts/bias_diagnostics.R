# Modern transcript-length / expression-level bias diagnostics and optional
# isolated exploratory transcript-length LogFC adjustment (issue #87).
#
# Scientific scope:
#   * diagnostics are evidence/QC describing whether transcript length or
#     expression level is associated with DE logFC/statistics and whether that
#     association is confounded with biological groups or DE significance;
#   * any LogFC adjustment is opt-in, exploratory, written ONLY under
#     results/bias_diagnostics/transcript_length_adjusted/ (variant
#     transcript_length_adjusted), never mutates canonical DE tables/counts and
#     does NOT recompute p-values;
#   * none of this replaces experimental design / randomization / blocking.

if (!exists("%||%", mode = "function")) {
  "%||%" <- function(a, b) {
    if (is.null(a) || length(a) == 0L) return(b)
    if (length(a) == 1L && is.na(a)) return(b)
    a
  }
}

BD_VARIANT <- "transcript_length_adjusted"
BD_PREDICTOR_SCALE <- "log2(transcript_length / 1000)"
BD_ADJUSTMENT_FORMULA <- paste(
  "adjusted_logFC = original_logFC - strength * (intercept + slope *",
  "log2(transcript_length / 1000))"
)

bd_default_config <- function() {
  list(
    transcript_lengths = list(
      source = "user_tsv",
      path = NULL,
      annotation_table = NULL,
      gene_column = "gene_id",
      length_column = "transcript_length"
    ),
    expression_level = list(pseudocount = 1.0),
    binning = list(n_bins = 10L, method = "quantile", min_genes_per_bin = 3L),
    diagnostics = list(
      min_genes = 50L, min_bins = 3L, min_genes_per_bin = 3L,
      confounding_alpha = 0.05, confounding_threshold = 0.3,
      padj_threshold = 0.05, lfc_threshold = 1.0, plots = TRUE
    ),
    logfc_adjustment = list(
      enabled = FALSE, strength = 1.0, mode = "fit",
      forced_slope = NULL, forced_intercept = NULL,
      bad_fit_policy = "ignore", min_fit_genes = 20L,
      min_fit_r2 = 0.01, max_fit_pvalue = 0.05
    )
  )
}

bd_is_num <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
}

bd_is_bool <- function(x) {
  is.logical(x) && length(x) == 1L && !is.na(x)
}

bd_is_whole <- function(x) {
  bd_is_num(x) && abs(x - round(x)) < 1e-9
}

bd_append_error <- function(msg) {
  # Update the `errors` list in the bd_resolve_config() frame (two frames up
  # through the parameter helpers).
  pf <- parent.frame(2L)
  cur <- if (exists("errors", envir = pf, inherits = FALSE)) {
    get("errors", envir = pf)
  } else list()
  assign("errors", c(cur, list(as.character(msg)[1])), envir = pf)
  invisible(NULL)
}

bd_chr_or_null <- function(x, field, errors) {
  if (is.null(x)) return(NULL)
  if (!is.character(x) || length(x) != 1L || !nzchar(trimws(x))) {
    bd_append_error(sprintf("`%s` must be a non-empty string or null", field))
    return(NULL)
  }
  trimws(x)
}

bd_int_param <- function(raw, default, field, errors, min = NULL, max = NULL) {
  val <- if (is.null(raw)) default else raw
  if (!bd_is_whole(val)) {
    bd_append_error(sprintf(
      "`%s` must be an integer, got %s", field,
      paste(utils::capture.output(dput(raw)), collapse = "")
    ))
    return(default)
  }
  val <- as.integer(round(val))
  if (!is.null(min) && val < min) {
    bd_append_error(sprintf("`%s` must be >= %s, got %s", field, min, val))
  }
  if (!is.null(max) && val > max) {
    bd_append_error(sprintf("`%s` must be <= %s, got %s", field, max, val))
  }
  val
}

bd_num_param <- function(raw, default, field, errors, min = NULL, max = NULL,
                         min_exclusive = FALSE, max_exclusive = FALSE) {
  val <- if (is.null(raw)) default else raw
  if (!bd_is_num(val)) {
    bd_append_error(sprintf("`%s` must be a finite number, got %s", field,
                            paste(utils::capture.output(dput(raw)), collapse = "")))
    return(as.numeric(default))
  }
  val <- as.numeric(val)
  if (!is.null(min)) {
    if (min_exclusive && val <= min + 1e-12) {
      bd_append_error(sprintf("`%s` must be > %s, got %s", field, min, val))
    } else if (!min_exclusive && val < min - 1e-12) {
      bd_append_error(sprintf("`%s` must be >= %s, got %s", field, min, val))
    }
  }
  if (!is.null(max)) {
    if (max_exclusive && val >= max - 1e-12) {
      bd_append_error(sprintf("`%s` must be < %s, got %s", field, max, val))
    } else if (!max_exclusive && val > max + 1e-12) {
      bd_append_error(sprintf("`%s` must be <= %s, got %s", field, max, val))
    }
  }
  val
}

bd_bool_param <- function(raw, default, field, errors) {
  val <- if (is.null(raw)) default else raw
  if (!bd_is_bool(val)) {
    bd_append_error(sprintf("`%s` must be true or false", field))
    return(as.logical(default))
  }
  val
}

bd_check_unknown <- function(x, allowed, prefix, errors) {
  if (!is.list(x) || is.null(names(x))) return(invisible(NULL))
  nms <- names(x)
  nms <- nms[!is.na(nms) & nzchar(nms)]
  unknown <- setdiff(nms, allowed)
  for (k in unknown) {
    bd_append_error(sprintf(
      "unknown `%s` key: '%s' (allowed: %s)", prefix, k, paste(sort(allowed), collapse = ", ")
    ))
  }
  invisible(NULL)
}

# Resolve defaults and validate structural configuration (mirrors
# workflow/scripts/bias_diagnostics_metadata.py).
bd_resolve_config <- function(raw) {
  errors <- list()
  def <- bd_default_config()
  if (is.null(raw)) raw <- list()
  if (!is.list(raw)) {
    return(list(ok = FALSE, cfg = def, errors = list("`bias_diagnostics` must be a mapping")))
  }
  bd_check_unknown(raw, c("transcript_lengths", "expression_level", "binning",
                          "diagnostics", "logfc_adjustment"),
                   "bias_diagnostics", errors)

  tl_raw <- raw$transcript_lengths
  if (is.null(tl_raw)) {
    errors[[length(errors) + 1L]] <- paste(
      "`bias_diagnostics.transcript_lengths` is required: configure a gene-level",
      "transcript-length table (`source: user_tsv` + `path`, or",
      "`source: organism_annotation` with an explicit `annotation_table` or",
      "cached gene-length table)"
    )
    tl_raw <- list()
  } else if (!is.list(tl_raw)) {
    errors[[length(errors) + 1L]] <- "`bias_diagnostics.transcript_lengths` must be a mapping"
    tl_raw <- list()
  }
  bd_check_unknown(tl_raw, c("source", "path", "annotation_table", "gene_column",
                             "length_column"),
                   "bias_diagnostics.transcript_lengths", errors)
  source <- tl_raw$source
  if (is.null(source) || !is.character(source) || !(source %in% c("user_tsv", "organism_annotation"))) {
    errors[[length(errors) + 1L]] <- sprintf(
      "`bias_diagnostics.transcript_lengths.source` must be one of: user_tsv, organism_annotation (got %s)",
      paste(utils::capture.output(dput(source)), collapse = "")
    )
    source <- "user_tsv"
  }
  path <- bd_chr_or_null(tl_raw$path, "bias_diagnostics.transcript_lengths.path", errors)
  annotation_table <- bd_chr_or_null(
    tl_raw$annotation_table, "bias_diagnostics.transcript_lengths.annotation_table", errors
  )
  if (identical(source, "user_tsv")) {
    if (is.null(path)) {
      errors[[length(errors) + 1L]] <- paste(
        "`bias_diagnostics.transcript_lengths.path` is required when",
        "source='user_tsv' (path to a gene-level TSV with gene IDs and positive",
        "transcript lengths)"
      )
    }
    if (!is.null(annotation_table)) {
      errors[[length(errors) + 1L]] <- paste(
        "`bias_diagnostics.transcript_lengths.annotation_table` is only valid",
        "with source='organism_annotation'; use `path` for user_tsv"
      )
    }
  } else {
    if (!is.null(path)) {
      errors[[length(errors) + 1L]] <- paste(
        "`bias_diagnostics.transcript_lengths.path` is only valid with",
        "source='user_tsv'; use `annotation_table` or the organism annotation",
        "cache for source='organism_annotation'"
      )
    }
  }
  gene_column <- if (is.null(tl_raw$gene_column)) "gene_id" else tl_raw$gene_column
  length_column <- if (is.null(tl_raw$length_column)) "transcript_length" else tl_raw$length_column
  if (!is.character(gene_column) || length(gene_column) != 1L || !nzchar(trimws(gene_column))) {
    errors[[length(errors) + 1L]] <- "`bias_diagnostics.transcript_lengths.gene_column` must be a non-empty string"
    gene_column <- "gene_id"
  }
  if (!is.character(length_column) || length(length_column) != 1L || !nzchar(trimws(length_column))) {
    errors[[length(errors) + 1L]] <- "`bias_diagnostics.transcript_lengths.length_column` must be a non-empty string"
    length_column <- "transcript_length"
  }

  expr_raw <- raw$expression_level
  if (is.null(expr_raw)) expr_raw <- list()
  if (!is.list(expr_raw)) {
    errors[[length(errors) + 1L]] <- "`bias_diagnostics.expression_level` must be a mapping"
    expr_raw <- list()
  }
  bd_check_unknown(expr_raw, c("pseudocount"), "bias_diagnostics.expression_level", errors)
  pseudocount <- bd_num_param(
    expr_raw$pseudocount, def$expression_level$pseudocount,
    "bias_diagnostics.expression_level.pseudocount", errors, min = 0
  )

  bin_raw <- raw$binning
  if (is.null(bin_raw)) bin_raw <- list()
  if (!is.list(bin_raw)) {
    errors[[length(errors) + 1L]] <- "`bias_diagnostics.binning` must be a mapping"
    bin_raw <- list()
  }
  bd_check_unknown(bin_raw, c("n_bins", "method", "min_genes_per_bin"),
                   "bias_diagnostics.binning", errors)
  n_bins <- bd_int_param(bin_raw$n_bins, def$binning$n_bins,
                         "bias_diagnostics.binning.n_bins", errors, min = 2L, max = 100L)
  method <- if (is.null(bin_raw$method)) def$binning$method else bin_raw$method
  if (!is.character(method) || length(method) != 1L ||
      !(method %in% c("quantile", "equal_width"))) {
    errors[[length(errors) + 1L]] <- sprintf(
      "`bias_diagnostics.binning.method` must be one of: quantile, equal_width (got %s)",
      paste(utils::capture.output(dput(bin_raw$method)), collapse = "")
    )
    method <- "quantile"
  }
  min_genes_per_bin <- bd_int_param(
    bin_raw$min_genes_per_bin, def$binning$min_genes_per_bin,
    "bias_diagnostics.binning.min_genes_per_bin", errors, min = 1L
  )

  diag_raw <- raw$diagnostics
  if (is.null(diag_raw)) diag_raw <- list()
  if (!is.list(diag_raw)) {
    errors[[length(errors) + 1L]] <- "`bias_diagnostics.diagnostics` must be a mapping"
    diag_raw <- list()
  }
  bd_check_unknown(diag_raw, c("min_genes", "min_bins", "min_genes_per_bin",
                               "confounding_alpha", "confounding_threshold",
                               "padj_threshold", "lfc_threshold", "plots"),
                   "bias_diagnostics.diagnostics", errors)
  min_genes <- bd_int_param(diag_raw$min_genes, def$diagnostics$min_genes,
                            "bias_diagnostics.diagnostics.min_genes", errors, min = 4L)
  min_bins <- bd_int_param(diag_raw$min_bins, def$diagnostics$min_bins,
                           "bias_diagnostics.diagnostics.min_bins", errors, min = 2L)
  diag_min_per_bin <- bd_int_param(
    diag_raw$min_genes_per_bin,
    min_genes_per_bin,
    "bias_diagnostics.diagnostics.min_genes_per_bin", errors, min = 1L
  )
  if (min_bins > n_bins) {
    errors[[length(errors) + 1L]] <- sprintf(
      "`bias_diagnostics.diagnostics.min_bins` (%d) cannot exceed `bias_diagnostics.binning.n_bins` (%d)",
      min_bins, n_bins
    )
  }
  if (min_genes < n_bins * diag_min_per_bin) {
    errors[[length(errors) + 1L]] <- sprintf(
      paste("`bias_diagnostics.diagnostics.min_genes` (%d) is too small for",
            "n_bins=%d * min_genes_per_bin=%d (need at least %d)"),
      min_genes, n_bins, diag_min_per_bin, n_bins * diag_min_per_bin
    )
  }
  confounding_alpha <- bd_num_param(
    diag_raw$confounding_alpha, def$diagnostics$confounding_alpha,
    "bias_diagnostics.diagnostics.confounding_alpha", errors, min = 0, max = 1,
    min_exclusive = TRUE
  )
  confounding_threshold <- bd_num_param(
    diag_raw$confounding_threshold, def$diagnostics$confounding_threshold,
    "bias_diagnostics.diagnostics.confounding_threshold", errors, min = 0, max = 1
  )
  padj_threshold <- bd_num_param(
    diag_raw$padj_threshold, def$diagnostics$padj_threshold,
    "bias_diagnostics.diagnostics.padj_threshold", errors, min = 0, max = 1,
    min_exclusive = TRUE
  )
  lfc_threshold <- bd_num_param(
    diag_raw$lfc_threshold, def$diagnostics$lfc_threshold,
    "bias_diagnostics.diagnostics.lfc_threshold", errors, min = 0
  )
  plots <- bd_bool_param(diag_raw$plots, def$diagnostics$plots,
                         "bias_diagnostics.diagnostics.plots", errors)

  adj_raw <- raw$logfc_adjustment
  if (is.null(adj_raw)) adj_raw <- list()
  if (!is.list(adj_raw)) {
    errors[[length(errors) + 1L]] <- "`bias_diagnostics.logfc_adjustment` must be a mapping"
    adj_raw <- list()
  }
  bd_check_unknown(adj_raw, c("enabled", "strength", "mode", "forced_slope",
                              "forced_intercept", "bad_fit_policy",
                              "min_fit_genes", "min_fit_r2", "max_fit_pvalue"),
                   "bias_diagnostics.logfc_adjustment", errors)
  enabled <- bd_bool_param(adj_raw$enabled, def$logfc_adjustment$enabled,
                           "bias_diagnostics.logfc_adjustment.enabled", errors)
  strength <- bd_num_param(adj_raw$strength, def$logfc_adjustment$strength,
                           "bias_diagnostics.logfc_adjustment.strength", errors,
                           min = 0, max = 1)
  mode <- if (is.null(adj_raw$mode)) def$logfc_adjustment$mode else adj_raw$mode
  if (!is.character(mode) || length(mode) != 1L || !(mode %in% c("fit", "force"))) {
    errors[[length(errors) + 1L]] <- sprintf(
      "`bias_diagnostics.logfc_adjustment.mode` must be one of: fit, force (got %s)",
      paste(utils::capture.output(dput(adj_raw$mode)), collapse = "")
    )
    mode <- "fit"
  }
  forced_slope_raw <- adj_raw$forced_slope
  forced_intercept_raw <- adj_raw$forced_intercept
  forced_slope <- NULL
  forced_intercept <- NULL
  if (!is.null(forced_slope_raw)) {
    if (!bd_is_num(forced_slope_raw)) {
      errors[[length(errors) + 1L]] <- "`bias_diagnostics.logfc_adjustment.forced_slope` must be a finite number or null"
    } else {
      forced_slope <- as.numeric(forced_slope_raw)
    }
  }
  if (!is.null(forced_intercept_raw)) {
    if (!bd_is_num(forced_intercept_raw)) {
      errors[[length(errors) + 1L]] <- "`bias_diagnostics.logfc_adjustment.forced_intercept` must be a finite number or null"
    } else {
      forced_intercept <- as.numeric(forced_intercept_raw)
    }
  }
  if (identical(mode, "fit")) {
    if (!is.null(forced_slope_raw) || !is.null(forced_intercept_raw)) {
      errors[[length(errors) + 1L]] <- paste(
        "conflicting forced-fit options: `forced_slope`/`forced_intercept` are",
        "incompatible with `mode: fit`; set `mode: force` to use explicit",
        "forced values or remove the forced options"
      )
    }
  } else {
    if (is.null(forced_slope)) {
      errors[[length(errors) + 1L]] <- "`bias_diagnostics.logfc_adjustment.forced_slope` is required when mode='force'"
    }
    if (is.null(forced_intercept)) {
      errors[[length(errors) + 1L]] <- "`bias_diagnostics.logfc_adjustment.forced_intercept` is required when mode='force'"
    }
  }
  bad_fit_policy <- if (is.null(adj_raw$bad_fit_policy)) {
    def$logfc_adjustment$bad_fit_policy
  } else adj_raw$bad_fit_policy
  if (!is.character(bad_fit_policy) || length(bad_fit_policy) != 1L ||
      !(bad_fit_policy %in% c("ignore", "error"))) {
    errors[[length(errors) + 1L]] <- sprintf(
      "`bias_diagnostics.logfc_adjustment.bad_fit_policy` must be one of: ignore, error (got %s)",
      paste(utils::capture.output(dput(adj_raw$bad_fit_policy)), collapse = "")
    )
    bad_fit_policy <- "ignore"
  }
  min_fit_genes <- bd_int_param(
    adj_raw$min_fit_genes, def$logfc_adjustment$min_fit_genes,
    "bias_diagnostics.logfc_adjustment.min_fit_genes", errors, min = 4L
  )
  min_fit_r2 <- bd_num_param(
    adj_raw$min_fit_r2, def$logfc_adjustment$min_fit_r2,
    "bias_diagnostics.logfc_adjustment.min_fit_r2", errors, min = 0, max = 1
  )
  max_fit_pvalue <- bd_num_param(
    adj_raw$max_fit_pvalue, def$logfc_adjustment$max_fit_pvalue,
    "bias_diagnostics.logfc_adjustment.max_fit_pvalue", errors, min = 0, max = 1,
    min_exclusive = TRUE
  )

  cfg <- list(
    transcript_lengths = list(
      source = source, path = path, annotation_table = annotation_table,
      gene_column = trimws(gene_column), length_column = trimws(length_column)
    ),
    expression_level = list(pseudocount = pseudocount),
    binning = list(
      n_bins = n_bins, method = method, min_genes_per_bin = min_genes_per_bin
    ),
    diagnostics = list(
      min_genes = min_genes, min_bins = min_bins,
      min_genes_per_bin = diag_min_per_bin,
      confounding_alpha = confounding_alpha,
      confounding_threshold = confounding_threshold,
      padj_threshold = padj_threshold, lfc_threshold = lfc_threshold,
      plots = plots
    ),
    logfc_adjustment = list(
      enabled = enabled, strength = strength, mode = mode,
      forced_slope = forced_slope, forced_intercept = forced_intercept,
      bad_fit_policy = bad_fit_policy, min_fit_genes = min_fit_genes,
      min_fit_r2 = min_fit_r2, max_fit_pvalue = max_fit_pvalue
    )
  )
  list(ok = length(errors) == 0L, cfg = cfg,
       errors = if (length(errors)) as.character(unlist(errors)) else character())
}

bd_sha256_file <- function(path) {
  if (requireNamespace("digest", quietly = TRUE)) {
    return(as.character(digest::digest(object = path, file = TRUE, algo = "sha256")))
  }
  out <- tryCatch(
    suppressWarnings(system2("sha256sum", shQuote(path), stdout = TRUE, stderr = FALSE)),
    error = function(e) character()
  )
  if (length(out) && grepl("^[0-9a-fA-F]{64}", out[1L])) {
    return(tolower(sub("\\s.*$", "", out[1L])))
  }
  stop("cannot compute SHA-256 of ", path, ": install the R package 'digest' or provide sha256sum")
}

bd_resolve_transcript_path <- function(cfg, root, organism = NULL) {
  tl <- cfg$transcript_lengths
  resolve_path <- function(p) {
    p <- trimws(as.character(p)[1])
    if (!grepl("^(/|[A-Za-z]:[/\\\\])", p)) p <- file.path(root, p)
    normalizePath(p, winslash = "/", mustWork = FALSE)
  }
  if (identical(tl$source, "user_tsv")) {
    p_raw <- tl$path
    if (is.null(p_raw) || !nzchar(trimws(as.character(p_raw)[1]))) {
      stop("`bias_diagnostics.transcript_lengths.path` is required when source='user_tsv'", call. = FALSE)
    }
    p <- resolve_path(p_raw)
    if (!file.exists(p) || dir.exists(p)) {
      stop("transcript_lengths.path not found: ", p,
           " (expected a gene-level TSV with positive transcript lengths)", call. = FALSE)
    }
    return(list(path = p, info = list(
      source = "user_tsv", configured_path = trimws(as.character(p_raw)[1]),
      resolved_path = p
    )))
  }
  if (identical(tl$source, "organism_annotation")) {
    ann_tab <- tl$annotation_table
    if (!is.null(ann_tab) && nzchar(trimws(as.character(ann_tab)[1]))) {
      p <- resolve_path(ann_tab)
      if (!file.exists(p) || dir.exists(p)) {
        stop("transcript_lengths.annotation_table not found: ", p, call. = FALSE)
      }
      return(list(path = p, info = list(
        source = "organism_annotation",
        configured_path = trimws(as.character(ann_tab)[1]),
        resolved_path = p
      )))
    }
    code <- if (is.list(organism) && !is.null(organism$code)) as.character(organism$code)[1] else NA_character_
    if (is.na(code) || !nzchar(code)) {
      stop(paste(
        "cannot resolve organism profile code for",
        "transcript_lengths.source='organism_annotation'; pass an organism",
        "profile or provide an explicit `transcript_lengths.annotation_table`"
      ), call. = FALSE)
    }
    cache_dir <- file.path(root, "resources", "annotation_cache", code)
    candidates <- c(
      file.path(cache_dir, "transcript_lengths.tsv"),
      file.path(cache_dir, "gene_lengths.tsv")
    )
    for (cand in candidates) {
      if (file.exists(cand) && !dir.exists(cand)) {
        return(list(path = cand, info = list(
          source = "organism_annotation", organism_code = code,
          resolved_path = cand, candidate = basename(cand)
        )))
      }
    }
    annotation_tsv <- file.path(cache_dir, "annotation.tsv")
    if (file.exists(annotation_tsv)) {
      hdr <- tryCatch(names(bd_read_tsv(annotation_tsv)), error = function(e) character())
      if (tl$length_column %in% hdr) {
        return(list(path = annotation_tsv, info = list(
          source = "organism_annotation", organism_code = code,
          resolved_path = annotation_tsv, candidate = "annotation.tsv"
        )))
      }
    }
    stop(sprintf(
      paste("organism annotation cache for '%s' has no transcript-length table",
            "(searched: %s); provide an explicit",
            "`bias_diagnostics.transcript_lengths.annotation_table` or switch",
            "to `source: user_tsv` with a TSV containing gene IDs and positive",
            "transcript lengths"),
      code, paste(c(candidates, annotation_tsv), collapse = ", ")
    ), call. = FALSE)
  }
  stop("`bias_diagnostics.transcript_lengths.source` must be one of: user_tsv, organism_annotation", call. = FALSE)
}

# ---------------------------------------------------------------------------
# Transcript length input and deterministic binning
# ---------------------------------------------------------------------------
bd_read_tsv <- function(path) {
  if (!file.exists(path) || dir.exists(path)) {
    stop("transcript length table not found: ", path, call. = FALSE)
  }
  if (requireNamespace("data.table", quietly = TRUE)) {
    df <- data.table::fread(path, sep = "\t", data.table = FALSE,
                            check.names = FALSE, na.strings = character(0),
                            showProgress = FALSE)
  } else {
    df <- utils::read.delim(path, sep = "\t", header = TRUE, quote = "",
                            comment.char = "", check.names = FALSE,
                            stringsAsFactors = FALSE, na.strings = character(0),
                            fileEncoding = "UTF-8")
  }
  if (ncol(df) >= 1L) colnames(df)[1L] <- sub("^\ufeff", "", colnames(df)[1L])
  df
}

bd_assign_bins <- function(log2_values, n_bins = 10L, method = "quantile",
                           min_bins = 2L, min_genes_per_bin = 1L) {
  errors <- character()
  vals <- suppressWarnings(as.numeric(log2_values))
  if (!length(vals)) {
    return(list(ok = FALSE, breaks = numeric(), bins = integer(),
                counts = integer(), errors = "no finite values for binning"))
  }
  if (any(!is.finite(vals))) {
    return(list(ok = FALSE, breaks = numeric(), bins = integer(),
                counts = integer(), errors = "non-finite values for binning"))
  }
  s <- sort(vals)
  collapse_unique <- function(x) {
    x <- sort(as.numeric(x))
    out <- x[1L]
    for (v in x[-1L]) {
      if (length(out) == 0L || abs(v - out[length(out)]) > 1e-12) {
        out <- c(out, v)
      }
    }
    out
  }
  if (identical(method, "quantile")) {
    probs <- seq(0, 1, length.out = n_bins + 1L)
    raw <- as.numeric(stats::quantile(s, probs = probs, type = 7, names = FALSE))
    breaks <- collapse_unique(raw)
  } else if (identical(method, "equal_width")) {
    lo <- s[1L]
    hi <- s[length(s)]
    if (hi <= lo) {
      breaks <- lo
    } else {
      breaks <- collapse_unique(seq(lo, hi, length.out = n_bins + 1L))
    }
  } else {
    return(list(ok = FALSE, breaks = numeric(), bins = integer(),
                counts = integer(), errors = sprintf("unknown binning method '%s'", method)))
  }
  n_actual <- max(0L, length(breaks) - 1L)
  if (n_actual < min_bins) {
    errors <- c(errors, sprintf(
      paste("too few bins: requested n_bins=%d with method='%s' produced %d",
            "unique bins (< min_bins=%d); provide more distinct transcript",
            "lengths or lower min_bins/n_bins"),
      n_bins, method, n_actual, min_bins
    ))
  }
  bins <- integer(length(vals))
  counts <- integer(n_actual)
  names(counts) <- as.character(seq_len(n_actual))
  if (n_actual > 0L) {
    for (i in seq_along(vals)) {
      v <- vals[i]
      if (v <= breaks[1L]) {
        idx <- 1L
      } else if (v >= breaks[length(breaks)]) {
        idx <- n_actual
      } else {
        idx <- findInterval(v, breaks)
        if (idx < 1L) idx <- 1L
        if (idx > n_actual) idx <- n_actual
      }
      bins[i] <- as.integer(idx)
      counts[idx] <- counts[idx] + 1L
    }
    for (i in seq_len(n_actual)) {
      if (counts[i] < min_genes_per_bin) {
        errors <- c(errors, sprintf(
          "too few genes in bin(s) (< min_genes_per_bin=%d): bin %d has %d gene(s)",
          min_genes_per_bin, i, counts[i]
        ))
      }
    }
  } else {
    bins[] <- 0L
  }
  list(ok = length(errors) == 0L, breaks = breaks, bins = bins,
       counts = counts, errors = errors)
}

bd_validate_length_table <- function(df, gene_column, length_column, cfg) {
  errors <- character()
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(list(ok = FALSE, data = data.frame(gene_id = character(),
                                              transcript_length = numeric(),
                                              stringsAsFactors = FALSE),
                bin_info = NULL, summary = list(), errors = "transcript length table is empty"))
  }
  if (!(gene_column %in% names(df))) {
    errors <- c(errors, sprintf(
      "transcript length table missing gene column '%s' (columns found: %s)",
      gene_column, paste(names(df), collapse = ", ")
    ))
  }
  if (!(length_column %in% names(df))) {
    errors <- c(errors, sprintf(
      "transcript length table missing length column '%s' (columns found: %s)",
      length_column, paste(names(df), collapse = ", ")
    ))
  }
  if (length(errors)) {
    return(list(ok = FALSE, data = data.frame(gene_id = character(),
                                              transcript_length = numeric(),
                                              stringsAsFactors = FALSE),
                bin_info = NULL, summary = list(), errors = errors))
  }
  gene_raw <- as.character(df[[gene_column]])
  gene <- trimws(gene_raw)
  missing_tokens <- c("", "na", "nan", "null", "n/a")
  missing_gene <- is.na(gene_raw) | !nzchar(gene) | tolower(gene) %in% missing_tokens
  len_raw <- df[[length_column]]
  len_chr <- trimws(as.character(len_raw))
  missing_len <- is.na(len_raw) | !nzchar(len_chr) | tolower(len_chr) %in% missing_tokens
  len_num <- suppressWarnings(as.numeric(len_chr))
  invalid <- !missing_len & (is.na(len_num) | !is.finite(len_num))
  nonpos <- !missing_len & !invalid & len_num <= 0
  dup <- !missing_gene & duplicated(gene)
  if (any(missing_gene)) {
    errors <- c(errors, sprintf(
      "transcript length table has %d row(s) with missing/empty gene ID (rows: %s)",
      sum(missing_gene), paste(head(which(missing_gene), 5L), collapse = ", ")
    ))
  }
  if (any(dup)) {
    dup_genes <- unique(gene[dup])
    errors <- c(errors, sprintf(
      "transcript length table has %d duplicate gene ID(s): %s",
      length(dup_genes), paste(head(dup_genes, 5L), collapse = ", ")
    ))
  }
  if (any(invalid)) {
    errors <- c(errors, sprintf(
      "transcript length table has %d missing/non-numeric length value(s): %s",
      sum(invalid),
      paste(head(paste0(gene[invalid], "=", shQuote(len_chr[invalid])), 5L), collapse = ", ")
    ))
  }
  if (any(nonpos)) {
    errors <- c(errors, sprintf(
      "transcript length table has %d non-positive transcript length value(s) (lengths must be > 0): %s",
      sum(nonpos),
      paste(head(paste0(gene[nonpos], "=", len_num[nonpos]), 5L), collapse = ", ")
    ))
  }
  valid_idx <- !missing_gene & !dup & !missing_len & !invalid & !nonpos
  data <- data.frame(
    gene_id = gene[valid_idx],
    transcript_length = as.numeric(len_num[valid_idx]),
    stringsAsFactors = FALSE
  )
  min_genes <- cfg$diagnostics$min_genes
  if (nrow(data) < min_genes) {
    errors <- c(errors, sprintf(
      "too few valid genes in transcript length table: %d < bias_diagnostics.diagnostics.min_genes=%d",
      nrow(data), min_genes
    ))
  }
  bin_info <- NULL
  if (!length(errors) && nrow(data) > 0L) {
    bin_info <- bd_assign_bins(
      log2(data$transcript_length),
      n_bins = cfg$binning$n_bins,
      method = cfg$binning$method,
      min_bins = cfg$diagnostics$min_bins,
      min_genes_per_bin = cfg$diagnostics$min_genes_per_bin
    )
    if (!isTRUE(bin_info$ok)) errors <- c(errors, bin_info$errors)
  }
  summary <- list(
    n_rows = nrow(df),
    n_valid_genes = nrow(data),
    n_duplicate_genes = length(unique(gene[dup])),
    n_missing_gene_ids = sum(missing_gene),
    n_invalid_lengths = sum(invalid),
    n_nonpositive_lengths = sum(nonpos),
    n_unique_lengths = length(unique(round(data$transcript_length, 12)))
  )
  if (!is.null(bin_info)) {
    summary$bin_method <- cfg$binning$method
    summary$n_bins_requested <- cfg$binning$n_bins
    summary$n_bins_observed <- max(0L, length(bin_info$breaks) - 1L)
    summary$min_bins <- cfg$diagnostics$min_bins
    summary$min_genes_per_bin <- cfg$diagnostics$min_genes_per_bin
    summary$breaks_log2_length <- as.list(as.numeric(bin_info$breaks))
    summary$bin_counts <- as.list(as.integer(bin_info$counts))
  }
  list(ok = length(errors) == 0L, data = data, bin_info = bin_info,
       summary = summary, errors = errors)
}

# ---------------------------------------------------------------------------
# Statistics helpers
# ---------------------------------------------------------------------------
bd_cor_safe <- function(x, y, method = c("spearman", "pearson")) {
  method <- match.arg(method)
  keep <- is.finite(x) & is.finite(y)
  x <- as.numeric(x[keep]); y <- as.numeric(y[keep])
  if (length(x) < 3L) {
    return(list(ok = FALSE, estimate = NA_real_, pvalue = NA_real_,
                n = length(x), reason = "too_few_genes"))
  }
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(list(ok = FALSE, estimate = NA_real_, pvalue = NA_real_,
                n = length(x), reason = "constant_values"))
  }
  res <- tryCatch(
    suppressWarnings(stats::cor.test(x, y, method = method)),
    error = function(e) NULL
  )
  if (is.null(res)) {
    return(list(ok = FALSE, estimate = NA_real_, pvalue = NA_real_,
                n = length(x), reason = "correlation_failed"))
  }
  list(ok = TRUE, estimate = unname(as.numeric(res$estimate)),
       pvalue = as.numeric(res$p.value), n = length(x), reason = "")
}

bd_lm_safe <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  x <- as.numeric(x[keep]); y <- as.numeric(y[keep])
  if (length(x) < 3L) {
    return(list(ok = FALSE, slope = NA_real_, intercept = NA_real_,
                r2 = NA_real_, pvalue = NA_real_, n = length(x),
                reason = "too_few_genes"))
  }
  if (length(unique(x)) < 2L) {
    return(list(ok = FALSE, slope = NA_real_, intercept = NA_real_,
                r2 = NA_real_, pvalue = NA_real_, n = length(x),
                reason = "constant_predictor"))
  }
  fit <- tryCatch(stats::lm(y ~ x), error = function(e) NULL)
  if (is.null(fit)) {
    return(list(ok = FALSE, slope = NA_real_, intercept = NA_real_,
                r2 = NA_real_, pvalue = NA_real_, n = length(x),
                reason = "fit_failed"))
  }
  sm <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(sm) || nrow(sm$coefficients) < 2L ||
      any(!is.finite(sm$coefficients[1:2, 1L]))) {
    return(list(ok = FALSE, slope = NA_real_, intercept = NA_real_,
                r2 = NA_real_, pvalue = NA_real_, n = length(x),
                reason = "rank_deficient_fit"))
  }
  pval <- suppressWarnings(as.numeric(sm$coefficients[2L, 4L]))
  if (!is.finite(pval)) pval <- NA_real_
  list(ok = TRUE, slope = as.numeric(sm$coefficients[2L, 1L]),
       intercept = as.numeric(sm$coefficients[1L, 1L]),
       r2 = as.numeric(sm$r.squared), pvalue = pval,
       n = length(x), reason = "")
}

bd_log2_cpm <- function(counts, lib_sizes, pseudocount) {
  cpm <- sweep(counts, 2L, lib_sizes, "/") * 1e6
  if (pseudocount <= 0 && any(cpm <= 0)) {
    stop("expression_level.pseudocount=0 with zero CPM values would produce -Inf; set a positive pseudocount")
  }
  out <- log2(cpm + pseudocount)
  if (any(!is.finite(out))) {
    stop("non-finite log2(CPM + pseudocount) expression values computed from validated counts")
  }
  storage.mode(out) <- "double"
  out
}

bd_find_col <- function(df, candidates) {
  for (cand in candidates) {
    if (cand %in% names(df)) return(cand)
  }
  NA_character_
}

bd_detect_de_columns <- function(df) {
  logfc_col <- bd_find_col(df, c("log2FoldChange", "logFC", "log2FC"))
  stat_col <- bd_find_col(df, c("stat", "t", "F"))
  pvalue_col <- bd_find_col(df, c("pvalue", "P.Value"))
  padj_col <- bd_find_col(df, c("padj", "FDR", "fdr", "qvalue"))
  list(logfc = logfc_col, stat = stat_col, pvalue = pvalue_col, padj = padj_col)
}

# ---------------------------------------------------------------------------
# Diagnostics / adjustment core helpers (exported for R unit tests)
# ---------------------------------------------------------------------------
bd_compute_fit <- function(log2_length_kb, logfc) {
  bd_lm_safe(log2_length_kb, logfc)
}

bd_fit_bad_reason <- function(fit, cfg) {
  adj <- cfg$logfc_adjustment
  reasons <- character()
  if (!isTRUE(fit$ok)) {
    reasons <- c(reasons, paste0("fit_failed:", if (nzchar(fit$reason)) fit$reason else "unknown"))
    return(paste(reasons, collapse = "; "))
  }
  if (!is.finite(fit$n) || fit$n < adj$min_fit_genes) {
    reasons <- c(reasons, sprintf("too_few_genes (n=%d < min_fit_genes=%d)",
                                  as.integer(fit$n), adj$min_fit_genes))
  }
  if (!is.finite(fit$r2) || fit$r2 < adj$min_fit_r2 - 1e-12) {
    reasons <- c(reasons, sprintf("low_r2 (%s < min_fit_r2=%s)",
                                  format(fit$r2, digits = 4), format(adj$min_fit_r2)))
  }
  if (!is.finite(fit$pvalue) || fit$pvalue > adj$max_fit_pvalue + 1e-12) {
    reasons <- c(reasons, sprintf("non_significant_fit (p=%s > max_fit_pvalue=%s)",
                                  format(fit$pvalue, digits = 4),
                                  format(adj$max_fit_pvalue)))
  }
  paste(reasons, collapse = "; ")
}

bd_evaluate_adjustment_gate <- function(fit, cfg) {
  adj <- cfg$logfc_adjustment
  if (identical(adj$mode, "force")) {
    return(list(ok = TRUE, status = "ok", reason = "",
                slope = adj$forced_slope, intercept = adj$forced_intercept,
                source = "forced"))
  }
  reason <- bd_fit_bad_reason(fit, cfg)
  if (nzchar(reason)) {
    return(list(ok = FALSE, status = "skipped_bad_fit",
                reason = paste0("bad_fit:", reason),
                slope = NA_real_, intercept = NA_real_, source = "fit"))
  }
  list(ok = TRUE, status = "ok", reason = "",
       slope = fit$slope, intercept = fit$intercept, source = "fit")
}

bd_adjust_table <- function(de_table, lengths_by_gene, model, method, source_file,
                            fit, gate, cfg) {
  adj <- cfg$logfc_adjustment
  n <- nrow(de_table)
  gene <- as.character(de_table$gene_id)
  logfc_col <- attr(de_table, "bd_logfc_col")
  if (is.null(logfc_col)) logfc_col <- bd_find_col(de_table, c("log2FoldChange", "logFC", "log2FC"))
  original <- suppressWarnings(as.numeric(de_table[[logfc_col]]))
  stat_col <- attr(de_table, "bd_stat_col")
  if (is.null(stat_col) || is.na(stat_col)) stat_col <- bd_find_col(de_table, c("stat", "t", "F"))
  pval_col <- attr(de_table, "bd_pvalue_col")
  if (is.null(pval_col) || is.na(pval_col)) pval_col <- bd_find_col(de_table, c("pvalue", "P.Value"))
  padj_col <- attr(de_table, "bd_padj_col")
  if (is.null(padj_col) || is.na(padj_col)) padj_col <- bd_find_col(de_table, c("padj", "FDR", "fdr", "qvalue"))
  stat <- if (!is.na(stat_col)) suppressWarnings(as.numeric(de_table[[stat_col]])) else rep(NA_real_, n)
  pvalue <- if (!is.na(pval_col)) suppressWarnings(as.numeric(de_table[[pval_col]])) else rep(NA_real_, n)
  padj <- if (!is.na(padj_col)) suppressWarnings(as.numeric(de_table[[padj_col]])) else rep(NA_real_, n)
  lengths <- unname(lengths_by_gene[gene])
  x <- unname(ifelse(is.finite(lengths) & lengths > 0, log2(lengths / 1000), NA_real_))

  strength_zero <- adj$strength == 0
  if (strength_zero) {
    model_status <- "skipped_strength_zero"
    model_reason <- "strength_zero"
  } else if (!isTRUE(gate$ok)) {
    model_status <- gate$status
    model_reason <- gate$reason
    if (identical(adj$bad_fit_policy, "error")) {
      stop(sprintf(
        "bias_diagnostics logfc_adjustment: poor transcript-length fit for model %s method %s (%s); set bad_fit_policy: ignore or provide forced slope/intercept",
        model, method, gate$reason
      ), call. = FALSE)
    }
  } else {
    model_status <- "ok"
    model_reason <- ""
  }

  adjusted <- original
  delta <- rep(0, n)
  applied <- rep(FALSE, n)
  skip_reason <- rep("", n)
  predicted <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    if (strength_zero) {
      skip_reason[i] <- "strength_zero"
      next
    }
    if (!isTRUE(gate$ok)) {
      skip_reason[i] <- model_reason
      next
    }
    if (is.na(original[i]) || !is.finite(original[i])) {
      skip_reason[i] <- "non_finite_logFC"
      adjusted[i] <- original[i]
      next
    }
    if (is.na(lengths[i]) || !is.finite(lengths[i]) || lengths[i] <= 0) {
      skip_reason[i] <- "missing_transcript_length"
      adjusted[i] <- original[i]
      next
    }
    pred <- gate$intercept + gate$slope * x[i]
    if (!is.finite(pred)) {
      skip_reason[i] <- "non_finite_predicted_bias"
      adjusted[i] <- original[i]
      next
    }
    adj_val <- original[i] - adj$strength * pred
    if (!is.finite(adj_val)) {
      skip_reason[i] <- "non_finite_adjusted_logFC"
      adjusted[i] <- original[i]
      next
    }
    predicted[i] <- pred
    adjusted[i] <- adj_val
    delta[i] <- adj_val - original[i]
    applied[i] <- TRUE
    skip_reason[i] <- ""
  }
  if (!isTRUE(gate$ok) && !strength_zero) {
    applied[] <- FALSE
    adjusted <- original
    delta[] <- 0
  }
  if (strength_zero) {
    applied[] <- FALSE
    adjusted <- original
    delta[] <- 0
  }
  out <- data.frame(
    gene_id = gene,
    model = rep(as.character(model), n),
    method = rep(as.character(method), n),
    variant = rep(BD_VARIANT, n),
    source_de_file = rep(as.character(source_file), n),
    original_logFC = original,
    adjusted_logFC = adjusted,
    adjustment_delta = delta,
    adjustment_applied = applied,
    skip_reason = skip_reason,
    original_stat = stat,
    original_pvalue = pvalue,
    original_padj = padj,
    transcript_length = as.numeric(lengths),
    log2_transcript_length_kb = x,
    predicted_bias = predicted,
    model_fit_slope = rep(if (is.null(gate$slope)) NA_real_ else gate$slope, n),
    model_fit_intercept = rep(if (is.null(gate$intercept)) NA_real_ else gate$intercept, n),
    model_fit_r2 = rep(if (isTRUE(fit$ok)) fit$r2 else NA_real_, n),
    model_fit_pvalue = rep(if (isTRUE(fit$ok)) fit$pvalue else NA_real_, n),
    model_fit_n_genes = rep(if (isTRUE(fit$ok)) as.integer(fit$n) else 0L, n),
    adjustment_strength = rep(adj$strength, n),
    adjustment_mode = rep(adj$mode, n),
    fit_source = rep(gate$source, n),
    branch_status = rep(model_status, n),
    branch_reason = rep(model_reason, n),
    stringsAsFactors = FALSE,
    row.names = seq_len(n)
  )
  attr(out, "model_status") <- model_status
  attr(out, "model_reason") <- model_reason
  attr(out, "n_adjusted") <- sum(applied)
  attr(out, "n_skipped") <- sum(!applied)
  out
}

# ---------------------------------------------------------------------------
# Group-confounding diagnostics
# ---------------------------------------------------------------------------
bd_group_confounding <- function(expression_df, expr_log2, samples_df, sample_ids,
                                 model, group_columns, cfg) {
  x_by_gene <- stats::setNames(
    log2(expression_df$transcript_length / 1000),
    expression_df$gene_id
  )
  expr_gene_ids <- expression_df$gene_id
  rows <- list()
  slope_rows <- list()
  bin_rows <- list()
  for (col in group_columns) {
    if (!(col %in% names(samples_df))) next
    vals <- trimws(as.character(samples_df[[col]]))
    names(vals) <- sample_ids
    keep_samples <- intersect(sample_ids, colnames(expr_log2))
    vals <- vals[keep_samples]
    ok_s <- !is.na(vals) & nzchar(vals) & !(tolower(vals) %in% c("na", "nan", "null", "n/a"))
    vals <- vals[ok_s]
    if (!length(vals)) next
    tab <- table(vals)
    tab <- tab[tab >= 2L]
    if (length(tab) < 2L || length(tab) > 30L) next
    levels_keep <- names(tab)
    matched_samples <- names(vals)[vals %in% levels_keep]
    if (length(matched_samples) < 4L) next
    # gene-level per-group mean expression
    long_list <- list()
    for (lv in levels_keep) {
      sids <- names(vals)[vals == lv]
      sids <- intersect(sids, colnames(expr_log2))
      if (length(sids) < 2L) next
      gmean <- rowMeans(expr_log2[expr_gene_ids, sids, drop = FALSE])
      long_list[[lv]] <- data.frame(
        gene_id = expr_gene_ids,
        x = as.numeric(x_by_gene[expr_gene_ids]),
        y = as.numeric(gmean),
        group = lv,
        stringsAsFactors = FALSE
      )
    }
    if (length(long_list) < 2L) next
    long <- do.call(rbind, long_list)
    long <- long[is.finite(long$x) & is.finite(long$y), , drop = FALSE]
    if (nrow(long) < cfg$diagnostics$min_genes) next
    # interaction test: group-specific length-expression slopes
    interaction_p <- NA_real_
    max_slope <- NA_real_
    min_slope <- NA_real_
    slopes <- numeric(0)
    for (lv in levels_keep) {
      sub <- long[long$group == lv, , drop = FALSE]
      lv_fit <- bd_lm_safe(sub$x, sub$y)
      slopes <- c(slopes, if (isTRUE(lv_fit$ok)) lv_fit$slope else NA_real_)
      rho <- bd_cor_safe(sub$x, sub$y, "spearman")
      slope_rows[[length(slope_rows) + 1L]] <- data.frame(
        model = model, group_column = col, group_level = lv,
        n_samples = length(intersect(names(vals)[vals == lv], colnames(expr_log2))),
        n_genes = nrow(sub),
        spearman_rho = if (isTRUE(rho$ok)) rho$estimate else NA_real_,
        spearman_p = if (isTRUE(rho$ok)) rho$pvalue else NA_real_,
        lm_slope = if (isTRUE(lv_fit$ok)) lv_fit$slope else NA_real_,
        lm_intercept = if (isTRUE(lv_fit$ok)) lv_fit$intercept else NA_real_,
        lm_r2 = if (isTRUE(lv_fit$ok)) lv_fit$r2 else NA_real_,
        lm_pvalue = if (isTRUE(lv_fit$ok)) lv_fit$pvalue else NA_real_,
        stringsAsFactors = FALSE
      )
      # per-length-bin group sums for reporting
      bins_here <- expression_df$expression_bin
      if (!is.null(bins_here) && any(is.finite(bins_here) & bins_here > 0)) {
        df_lv <- data.frame(bin = bins_here, y = as.numeric(gmean), stringsAsFactors = FALSE)
        df_lv <- df_lv[is.finite(df_lv$bin) & df_lv$bin > 0 & is.finite(df_lv$y), , drop = FALSE]
        if (nrow(df_lv)) {
          sp <- split(df_lv$y, df_lv$bin)
          for (bn in names(sp)) {
            bin_rows[[length(bin_rows) + 1L]] <- data.frame(
              model = model, group_column = col, group_level = lv,
              expression_bin = as.integer(bn), n_genes = length(sp[[bn]]),
              mean_log2_cpm = mean(sp[[bn]]),
              sd_log2_cpm = if (length(sp[[bn]]) > 1L) stats::sd(sp[[bn]]) else NA_real_,
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
    slopes_finite <- slopes[is.finite(slopes)]
    if (length(slopes_finite) >= 2L) {
      max_slope <- max(slopes_finite)
      min_slope <- min(slopes_finite)
    }
    # interaction p-value from nested linear models (y ~ x + group vs x * group)
    if (length(unique(long$group)) >= 2L && length(unique(long$x)) >= 2L) {
      fit_null <- tryCatch(stats::lm(y ~ x + group, data = long), error = function(e) NULL)
      fit_full <- tryCatch(stats::lm(y ~ x * group, data = long), error = function(e) NULL)
      if (!is.null(fit_null) && !is.null(fit_full)) {
        an <- tryCatch(stats::anova(fit_null, fit_full), error = function(e) NULL)
        if (!is.null(an) && nrow(an) >= 2L) {
          interaction_p <- suppressWarnings(as.numeric(an$`Pr(>F)`[2L]))
          if (!is.finite(interaction_p)) interaction_p <- NA_real_
        }
      }
    }
    slope_diff <- if (is.finite(max_slope) && is.finite(min_slope)) {
      abs(max_slope - min_slope)
    } else NA_real_
    confounded <- is.finite(interaction_p) &&
      interaction_p < cfg$diagnostics$confounding_alpha &&
      is.finite(slope_diff) &&
      slope_diff >= cfg$diagnostics$confounding_threshold
    rows[[length(rows) + 1L]] <- data.frame(
      model = model, group_column = col, n_levels = length(levels_keep),
      n_samples = length(intersect(names(vals), colnames(expr_log2))),
      n_genes = nrow(long),
      interaction_pvalue = interaction_p,
      max_group_slope = max_slope,
      min_group_slope = min_slope,
      max_slope_difference = slope_diff,
      confounding_alpha = cfg$diagnostics$confounding_alpha,
      confounding_threshold = cfg$diagnostics$confounding_threshold,
      confounded = confounded,
      status = if (is.finite(interaction_p)) "evaluated" else "interaction_not_estimable",
      stringsAsFactors = FALSE
    )
  }
  list(
    confounding = if (length(rows)) do.call(rbind, rows) else data.frame(
      model = character(), group_column = character(), n_levels = integer(),
      n_samples = integer(), n_genes = integer(), interaction_pvalue = numeric(),
      max_group_slope = numeric(), min_group_slope = numeric(),
      max_slope_difference = numeric(), confounding_alpha = numeric(),
      confounding_threshold = numeric(), confounded = logical(),
      status = character(), stringsAsFactors = FALSE
    ),
    slopes = if (length(slope_rows)) do.call(rbind, slope_rows) else data.frame(
      model = character(), group_column = character(), group_level = character(),
      n_samples = integer(), n_genes = integer(), spearman_rho = numeric(),
      spearman_p = numeric(), lm_slope = numeric(), lm_intercept = numeric(),
      lm_r2 = numeric(), lm_pvalue = numeric(), stringsAsFactors = FALSE
    ),
    bins = if (length(bin_rows)) do.call(rbind, bin_rows) else data.frame(
      model = character(), group_column = character(), group_level = character(),
      expression_bin = integer(), n_genes = integer(), mean_log2_cpm = numeric(),
      sd_log2_cpm = numeric(), stringsAsFactors = FALSE
    )
  )
}

# ---------------------------------------------------------------------------
# HTML rendering (self-contained, no external assets/scripts)
# ---------------------------------------------------------------------------
bd_html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&#39;", x, fixed = TRUE)
  x
}

bd_html_table <- function(df, max_rows = 200L) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return("<p class=\"muted\">No rows.</p>")
  }
  total <- nrow(df)
  if (nrow(df) > max_rows) df <- df[seq_len(max_rows), , drop = FALSE]
  head <- paste0("<tr>", paste0("<th>", bd_html_escape(names(df)), "</th>", collapse = ""), "</tr>")
  body <- vapply(seq_len(nrow(df)), function(i) {
    vals <- vapply(df[i, , drop = FALSE], function(v) {
      if (length(v) == 0L || is.na(v[1L])) "" else format(v[1L], digits = 6)
    }, character(1))
    paste0("<tr>", paste0("<td>", bd_html_escape(vals), "</td>", collapse = ""), "</tr>")
  }, character(1))
  note <- if (total > max_rows) {
    sprintf("<p class=\"muted\">Showing %d of %d rows; see TSV tables for all rows.</p>", max_rows, total)
  } else ""
  paste0("<table><thead>", head, "</thead><tbody>", paste(body, collapse = ""),
         "</tbody></table>", note)
}

bd_render_html <- function(cfg, manifest_like, gene_lengths, expression_df,
                           bins_df, associations_df, models_df, group_conf,
                           diagnostics_df, adjusted_summary_df, warnings_list,
                           files_written, status) {
  esc <- bd_html_escape
  warn_html <- if (length(warnings_list)) {
    items <- vapply(warnings_list, function(w) {
      sprintf("<li><strong>%s</strong> [%s]: %s</li>",
              esc(w$code %||% ""), esc(w$severity %||% "warning"),
              esc(w$message %||% ""))
    }, character(1))
    paste0("<ul>", paste(items, collapse = ""), "</ul>")
  } else "<p>No warnings recorded.</p>"
  adj <- manifest_like$adjusted_branch
  adj_html <- if (isTRUE(adj$enabled)) {
    sprintf(paste0(
      "<p><strong>Exploratory transcript-length LogFC adjustment branch</strong>: ",
      "variant=<code>%s</code>, exploratory=TRUE, status=<code>%s</code>%s.</p>",
      "<p>Formula: <code>%s</code>. Strength=%s, mode=%s, bad_fit_policy=%s.</p>",
      "<p>This branch is exploratory; p-values were NOT recomputed and default ",
      "DE tables/counts were NOT modified. It is not a substitute for ",
      "experimental design/randomization/blocking.</p>"),
      esc(adj$variant), esc(adj$status %||% ""),
      if (length(adj$reason) && nzchar(adj$reason)) paste0(", reason=", esc(adj$reason)) else "",
      esc(BD_ADJUSTMENT_FORMULA),
      esc(cfg$logfc_adjustment$strength), esc(cfg$logfc_adjustment$mode),
      esc(cfg$logfc_adjustment$bad_fit_policy)
    )
  } else {
    paste0("<p>Exploratory transcript-length LogFC adjustment branch is disabled ",
           "(<code>logfc_adjustment.enabled=false</code>). Diagnostics are read-only.</p>")
  }
  file_list <- paste0("<code>", esc(as.character(files_written)), "</code>", collapse = ", ")
  paste0(
    "<!DOCTYPE html><html><head><meta charset=\"utf-8\">",
    "<title>RTrans bias diagnostics</title>",
    "<style>body{font-family:system-ui,Arial,sans-serif;margin:24px;color:#222;} ",
    "table{border-collapse:collapse;margin:12px 0;font-size:12px;} ",
    "th,td{border:1px solid #ccc;padding:4px 8px;text-align:left;vertical-align:top;} ",
    "th{background:#f3f3f3;} .muted{color:#666;font-size:12px;} ",
    "code{background:#f5f5f5;padding:1px 3px;}</style></head><body>",
    "<h1>RTrans transcript-length / expression-level bias diagnostics</h1>",
    sprintf("<p><strong>Status:</strong> %s. <strong>Step:</strong> bias_diagnostics (issue #87).</p>", esc(status)),
    "<p>Diagnostics describe associations between transcript length / expression level ",
    "and DE logFC/statistics and flag confounding with biological groups or DE significance. ",
    "They are evidence/QC, not proof of a mechanism, and they do not replace experimental ",
    "design, randomization or blocking. Any adjusted branch is exploratory and must not be ",
    "treated as canonical inferential results.</p>",
    "<h2>Inputs and provenance</h2>",
    sprintf("<p>Transcript-length source: <code>%s</code>; input_annotation_hash=<code>%s</code>; ",
            "genes=%s; samples used=%s/%s.</p>",
            esc(manifest_like$input_annotation$source),
            esc(manifest_like$input_annotation_hash),
            esc(manifest_like$gene_counts$n_gene_length_table),
            esc(manifest_like$sample_counts$n_samples_used),
            esc(manifest_like$sample_counts$n_samples_total)),
    sprintf("<p>Binning: method=%s, n_bins=%s, min_bins=%s, min_genes_per_bin=%s.</p>",
            esc(cfg$binning$method), esc(cfg$binning$n_bins),
            esc(cfg$diagnostics$min_bins), esc(cfg$diagnostics$min_genes_per_bin)),
    "<h2>Warnings</h2>", warn_html,
    "<h2>Models and DE tables</h2>", bd_html_table(models_df, max_rows = 100L),
    "<h2>Association diagnostics</h2>", bd_html_table(associations_df, max_rows = 100L),
    "<h2>Bin-level summaries</h2>", bd_html_table(bins_df, max_rows = 100L),
    "<h2>Biological-group confounding</h2>", bd_html_table(group_conf, max_rows = 100L),
    "<h2>Adjusted LogFC branch (exploratory)</h2>", adj_html,
    bd_html_table(adjusted_summary_df, max_rows = 100L),
    "<h2>Diagnostic issues and skips</h2>", bd_html_table(diagnostics_df, max_rows = 200L),
    "<h2>Output files</h2><p>", file_list, "</p>",
    "</body></html>"
  )
}
