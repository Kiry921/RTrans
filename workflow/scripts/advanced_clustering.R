# Advanced sample clustering with bootstrap branch support and deterministic
# automatic parameter selection (issue #84).  Core R implementation used by
# workflow/scripts/step_advanced_clustering.R and unit/integration tests.
#
# Dependencies: base R + stats + grDevices + parallel (all base/recommended
# packages).  pvclust/dendextend/ggplot2 are NOT required; optional package
# availability is recorded explicitly in the manifest (never a silent
# fallback).  Bootstrap branch support is the ordinary bootstrap probability
# (BP = fraction of valid bootstrap dendrograms containing the original clade)
# and measures cluster/branch stability, NOT a p-value.

AC_DISTANCE_METRICS <- c("pearson", "spearman", "euclidean", "manhattan", "canberra", "maximum")
AC_METHODS <- c(
  "ward.D2", "ward.D", "single", "complete", "average", "mcquitty",
  "median", "centroid"
)
AC_SUPPORT_DEFINITION <- paste(
  "Bootstrap branch support (BP) is the fraction of valid bootstrap",
  "dendrograms (genes resampled with replacement, same metric/method)",
  "containing the exact original clade. It measures cluster/branch stability,",
  "not a p-value or significance test; no AU/multiscale p-values are computed."
)
AC_SELECTION_CRITERION <- paste(
  "Automatic selection maximizes mean silhouette width over the candidate grid",
  "(gene count x method x k) computed on the same metric distance matrix;",
  "tie-breaks are deterministic: (1) higher mean silhouette (rounded to 12",
  "decimals), (2) smaller k, (3) smaller effective gene count, (4) smaller",
  "requested gene count, (5) earlier method in the configured methods order."
)
AC_COST_NOTE <- paste(
  "Computational cost is O(sum over candidate gene counts of",
  "n_methods * n_k * n_samples^2) for the selection grid plus",
  "O(bootstrap_replicates * gene_count * n_samples^2) for bootstrap support",
  "per analyzed scope (global scope plus each configured subset)."
)
AC_ADJUSTMENT_POLICY <- paste(
  "Read-only exploratory clustering: counts, log2(CPM+1) expression, sample",
  "table and default QC/DE inference are never modified."
)

`%||%` <- function(a, b) if (is.null(a)) b else a

ac_default_config <- function() {
  list(
    distance_metric = "pearson",
    gene_counts = c(500L, 1000L, 2000L),
    methods = c("ward.D2", "average", "complete"),
    bootstrap_replicates = 100L,
    seed = 1L,
    threads = 1L,
    min_cluster_size = 2L,
    k_range = c(2L, 6L),
    k = NULL,
    gene_count = NULL,
    override_reason = NULL,
    min_samples = 4L,
    subsets = list()
  )
}

ac_is_scalar_list <- function(x) {
  is.list(x) && length(x) == 1L
}

ac_unbox <- function(x) {
  if (is.null(x)) return(NULL)
  if (ac_is_scalar_list(x)) return(x[[1L]])
  x
}

ac_chr_vec <- function(x) {
  if (is.null(x)) return(character(0))
  if (is.list(x)) {
    if (!length(x)) return(character(0))
    vals <- lapply(x, ac_unbox)
    return(vapply(vals, function(v) as.character(v)[1L], character(1)))
  }
  as.character(x)
}

ac_int_scalar <- function(x) {
  x <- ac_unbox(x)
  if (is.null(x) || is.logical(x) || !is.numeric(x) || length(x) != 1L ||
      !is.finite(x) || x != floor(x)) {
    return(NULL)
  }
  as.integer(x)
}

ac_num_scalar <- function(x) {
  x <- ac_unbox(x)
  if (is.null(x) || is.logical(x) || !is.numeric(x) || length(x) != 1L ||
      !is.finite(x)) {
    return(NULL)
  }
  as.numeric(x)
}

ac_resolve_config <- function(raw) {
  errors <- character(0)
  cfg <- ac_default_config()
  if (is.null(raw)) raw <- list()
  if (!is.list(raw)) {
    return(list(ok = FALSE, errors = "`advanced_clustering` must be a mapping", cfg = cfg))
  }
  allowed <- c(
    "distance_metric", "gene_counts", "methods", "bootstrap_replicates",
    "seed", "threads", "min_cluster_size", "k_range", "k", "gene_count",
    "override_reason", "min_samples", "subsets"
  )
  for (key in names(raw)) {
    if (!nzchar(key) || !(key %in% allowed)) {
      errors <- c(errors, sprintf("unknown `advanced_clustering` configuration key: '%s'", key))
    }
  }

  if ("distance_metric" %in% names(raw) && !is.null(raw$distance_metric)) {
    metric <- as.character(ac_unbox(raw$distance_metric))[1L]
    if (!(metric %in% AC_DISTANCE_METRICS)) {
      errors <- c(errors, sprintf(
        "`advanced_clustering.distance_metric` must be one of %s, got '%s'",
        paste(AC_DISTANCE_METRICS, collapse = ", "), metric
      ))
    } else {
      cfg$distance_metric <- metric
    }
  }

  if ("gene_counts" %in% names(raw) && !is.null(raw$gene_counts)) {
    gc_raw <- raw$gene_counts
    vals <- if (is.list(gc_raw)) lapply(gc_raw, ac_int_scalar) else lapply(as.list(gc_raw), ac_int_scalar)
    if (!length(vals) || any(vapply(vals, is.null, logical(1)))) {
      errors <- c(errors, "`advanced_clustering.gene_counts` must be a non-empty list of integers >= 2")
    } else {
      v <- vapply(vals, function(x) as.integer(x), integer(1))
      if (any(v < 2L)) {
        errors <- c(errors, "`advanced_clustering.gene_counts` entries must be integers >= 2")
      } else if (anyDuplicated(v)) {
        errors <- c(errors, "`advanced_clustering.gene_counts` contains duplicate values")
      } else {
        cfg$gene_counts <- v
      }
    }
  }

  if ("methods" %in% names(raw) && !is.null(raw$methods)) {
    m <- ac_chr_vec(raw$methods)
    if (!length(m)) {
      errors <- c(errors, "`advanced_clustering.methods` must be a non-empty list of clustering methods")
    } else {
      bad <- setdiff(m, AC_METHODS)
      if (length(bad)) {
        errors <- c(errors, sprintf(
          "`advanced_clustering.methods` entries must be one of %s, got '%s'",
          paste(AC_METHODS, collapse = ", "), bad[1L]
        ))
      } else if (anyDuplicated(m)) {
        errors <- c(errors, "`advanced_clustering.methods` contains duplicate methods")
      } else {
        cfg$methods <- m
      }
    }
  }

  int_opt <- function(key, minimum) {
    if (!(key %in% names(raw)) || is.null(raw[[key]])) return(NULL)
    val <- ac_int_scalar(raw[[key]])
    if (is.null(val)) {
      errors <<- c(errors, sprintf("`advanced_clustering.%s` must be an integer", key))
      return(NULL)
    }
    if (val < minimum) {
      errors <<- c(errors, sprintf("`advanced_clustering.%s` must be >= %d", key, minimum))
      return(NULL)
    }
    val
  }

  v <- int_opt("bootstrap_replicates", 2L)
  if (!is.null(v)) cfg$bootstrap_replicates <- v
  v <- int_opt("seed", 0L)
  if (!is.null(v)) cfg$seed <- v
  v <- int_opt("threads", 1L)
  if (!is.null(v)) cfg$threads <- v
  v <- int_opt("min_cluster_size", 1L)
  if (!is.null(v)) cfg$min_cluster_size <- v
  v <- int_opt("min_samples", 3L)
  if (!is.null(v)) cfg$min_samples <- v

  if ("k_range" %in% names(raw) && !is.null(raw$k_range)) {
    kr <- raw$k_range
    vals <- if (is.list(kr)) lapply(kr, ac_int_scalar) else lapply(as.list(kr), ac_int_scalar)
    if (length(vals) != 2L || any(vapply(vals, is.null, logical(1)))) {
      errors <- c(errors, "`advanced_clustering.k_range` must be a two-element list [k_min, k_max]")
    } else {
      krv <- vapply(vals, function(x) as.integer(x), integer(1))
      if (krv[1L] < 2L || krv[1L] > krv[2L]) {
        errors <- c(errors, "`advanced_clustering.k_range` must satisfy 2 <= k_min <= k_max")
      } else {
        cfg$k_range <- krv
      }
    }
  }

  if ("k" %in% names(raw) && !is.null(raw$k)) {
    val <- ac_int_scalar(raw$k)
    if (is.null(val) || val < 2L) {
      errors <- c(errors, "`advanced_clustering.k` must be an integer >= 2 or null")
    } else {
      cfg$k <- val
    }
  }
  if ("gene_count" %in% names(raw) && !is.null(raw$gene_count)) {
    val <- ac_int_scalar(raw$gene_count)
    if (is.null(val) || val < 2L) {
      errors <- c(errors, "`advanced_clustering.gene_count` must be an integer >= 2 or null")
    } else {
      cfg$gene_count <- val
    }
  }
  if ("override_reason" %in% names(raw) && !is.null(raw$override_reason)) {
    reason <- ac_unbox(raw$override_reason)
    if (!is.character(reason) || !nzchar(trimws(reason))) {
      errors <- c(errors, "`advanced_clustering.override_reason` must be a non-empty string or null")
    } else {
      cfg$override_reason <- trimws(reason)
    }
  }

  if ("subsets" %in% names(raw) && !is.null(raw$subsets)) {
    subs <- raw$subsets
    if (!is.list(subs) || (length(subs) && !is.null(names(subs)))) {
      # a YAML list of mappings decodes as unnamed list; reject mappings/strings
      if (!is.list(subs)) {
        errors <- c(errors, "`advanced_clustering.subsets` must be a list of subset mappings")
        subs <- list()
      } else if (length(subs) && !is.null(names(subs))) {
        errors <- c(errors, "`advanced_clustering.subsets` must be a list of subset mappings")
        subs <- list()
      }
    }
    cleaned <- list()
    seen <- character(0)
    for (i in seq_along(subs)) {
      item <- subs[[i]]
      prefix <- sprintf("`advanced_clustering.subsets[%d]`", i - 1L)
      if (!is.list(item)) {
        errors <- c(errors, sprintf("%s must be a mapping", prefix))
        next
      }
      sub_allowed <- c("name", "model", "description", "samples", "column", "values")
      for (key in names(item)) {
        if (!nzchar(key) || !(key %in% sub_allowed)) {
          errors <- c(errors, sprintf("%s: unknown configuration key: '%s'", prefix, key))
        }
      }
      name <- ac_unbox(item$name)
      out <- list(
        name = NULL, model = NULL, description = NULL,
        samples = NULL, column = NULL, values = NULL
      )
      if (!is.character(name) || !nzchar(trimws(name))) {
        errors <- c(errors, sprintf("%s.name is required and must be a non-empty string", prefix))
      } else {
        name <- trimws(name)
        if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", name)) {
          errors <- c(errors, sprintf(
            "%s.name '%s' must match ^[A-Za-z0-9][A-Za-z0-9_.-]*$", prefix, name
          ))
        } else if (tolower(name) == "global") {
          errors <- c(errors, sprintf("%s.name '%s' is reserved", prefix, name))
        } else {
          out$name <- name
        }
      }
      if (!is.null(item$model)) {
        model <- ac_unbox(item$model)
        if (!is.character(model) || !nzchar(trimws(model))) {
          errors <- c(errors, sprintf("%s.model must be a non-empty model slug string or null", prefix))
        } else {
          out$model <- trimws(model)
        }
      }
      if (!is.null(item$description)) {
        desc <- ac_unbox(item$description)
        if (!is.character(desc)) {
          errors <- c(errors, sprintf("%s.description must be a string or null", prefix))
        } else {
          out$description <- trimws(desc)
        }
      }
      has_samples <- "samples" %in% names(item) && !is.null(item$samples)
      has_column <- "column" %in% names(item) && !is.null(item$column)
      has_values <- "values" %in% names(item) && !is.null(item$values)
      if (has_samples && (has_column || has_values)) {
        errors <- c(errors, sprintf(
          "%s must define either explicit `samples` or `column` + `values`, not both", prefix
        ))
      } else if (has_samples) {
        s <- ac_chr_vec(item$samples)
        if (!is.list(item$samples) && !is.character(item$samples)) {
          errors <- c(errors, sprintf("%s.samples must be a list of non-empty sample IDs", prefix))
        } else if (any(!nzchar(trimws(s)))) {
          errors <- c(errors, sprintf("%s.samples must be a list of non-empty sample IDs", prefix))
        } else if (anyDuplicated(trimws(s))) {
          errors <- c(errors, sprintf("%s.samples contains duplicate sample IDs", prefix))
        } else {
          out$samples <- trimws(s)
        }
      } else if (has_column || has_values) {
        col <- ac_unbox(item$column)
        vals <- item$values
        if (!is.character(col) || !nzchar(trimws(col))) {
          errors <- c(errors, sprintf(
            "%s.column is required with `values` and must be a non-empty string", prefix
          ))
        } else {
          out$column <- trimws(col)
        }
        raw_vals <- if (is.null(vals)) list() else if (is.list(vals)) vals else as.list(vals)
        if (!length(raw_vals)) {
          errors <- c(errors, sprintf("%s.values must be a non-empty list of sample metadata values", prefix))
        } else {
          vv <- vapply(raw_vals, function(x) {
            x <- ac_unbox(x)
            if (is.logical(x) || !(is.character(x) || is.numeric(x))) return(NA_character_)
            trimws(as.character(x)[1L])
          }, character(1))
          if (anyNA(vv) || any(!nzchar(vv))) {
            errors <- c(errors, sprintf("%s.values entries must be non-empty strings or numbers", prefix))
          } else {
            out$values <- vv
          }
        }
      } else {
        errors <- c(errors, sprintf(
          "%s must define either explicit `samples` or `column` + `values`", prefix
        ))
      }
      if (!is.null(out$name)) {
        if (out$name %in% seen) {
          errors <- c(errors, sprintf("%s.name '%s' is duplicated", prefix, out$name))
        }
        seen <- c(seen, out$name)
      }
      cleaned[[length(cleaned) + 1L]] <- out
    }
    cfg$subsets <- cleaned
  }
  list(ok = !length(errors), errors = errors, cfg = cfg)
}

ac_merge_config <- function(raw) {
  res <- ac_resolve_config(raw)
  if (!isTRUE(res$ok)) {
    stop("advanced_clustering configuration validation failed: ",
         paste(res$errors, collapse = "; "), call. = FALSE)
  }
  res$cfg
}

ac_get_config <- function(raw) ac_resolve_config(raw)$cfg

ac_html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "NA"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&#39;", x, fixed = TRUE)
  x
}

ac_clamp <- function(x, lo, hi) max(lo, min(hi, x))

# ---- distance metrics and gene selection -----------------------------------
ac_metric_kind <- function(metric) {
  if (metric %in% c("pearson", "spearman")) "correlation" else "dist"
}

ac_sample_distances <- function(expr, metric) {
  if (!is.matrix(expr)) expr <- as.matrix(expr)
  storage.mode(expr) <- "double"
  samples <- colnames(expr)
  n <- ncol(expr)
  if (n < 2L) {
    return(list(status = "too_few_samples", detail = "fewer than 2 samples", distance = NULL))
  }
  if (any(!is.finite(expr))) {
    return(list(
      status = "non_finite_distance",
      detail = "expression matrix contains non-finite values",
      distance = NULL
    ))
  }
  if (ac_metric_kind(metric) == "correlation") {
    sds <- apply(expr, 2L, stats::sd)
    zero_var <- samples[!is.finite(sds) | sds <= 0]
    if (length(zero_var)) {
      return(list(
        status = "constant_sample_profile",
        detail = sprintf(
          "zero-variance sample profile(s) across selected genes make correlation distance undefined: %s",
          paste(zero_var, collapse = ", ")
        ),
        distance = NULL,
        zero_variance_samples = zero_var
      ))
    }
    method <- if (identical(metric, "pearson")) "pearson" else "spearman"
    cm <- tryCatch(
      suppressWarnings(stats::cor(expr, method = method)),
      error = function(e) NULL
    )
    if (is.null(cm) || any(!is.finite(cm))) {
      return(list(
        status = "singular_distance_matrix",
        detail = "correlation distance produced non-finite values",
        distance = NULL
      ))
    }
    cm <- pmax(pmin(cm, 1), -1)
    d <- 1 - cm
    diag(d) <- 0
    d <- (d + t(d)) / 2
  } else {
    dm <- switch(
      metric,
      euclidean = "euclidean",
      manhattan = "manhattan",
      canberra = "canberra",
      maximum = "maximum",
      NULL
    )
    if (is.null(dm)) {
      return(list(status = "invalid_metric", detail = sprintf("unsupported metric '%s'", metric),
                  distance = NULL))
    }
    d <- tryCatch(as.matrix(stats::dist(t(expr), method = dm)), error = function(e) NULL)
    if (is.null(d) || any(!is.finite(d))) {
      return(list(
        status = "singular_distance_matrix",
        detail = "distance computation produced non-finite values",
        distance = NULL
      ))
    }
    diag(d) <- 0
    d <- (d + t(d)) / 2
  }
  rownames(d) <- samples
  colnames(d) <- samples
  if (any(d < -1e-12)) {
    return(list(
      status = "singular_distance_matrix",
      detail = "distance matrix contains negative values",
      distance = NULL
    ))
  }
  d[d < 0] <- 0
  if (any(!is.finite(d))) {
    return(list(
      status = "non_finite_distance",
      detail = "distance matrix contains non-finite values",
      distance = NULL
    ))
  }
  if (max(d) <= 1e-12) {
    identical_cols <- all(apply(expr, 2L, function(col) all(abs(col - expr[, 1L]) <= 1e-12)))
    return(list(
      status = if (identical_cols) "all_identical_samples" else "constant_distances",
      detail = if (identical_cols) {
        "all sample expression profiles are identical (zero distances)"
      } else {
        "distance matrix is constant (all pairwise distances are zero)"
      },
      distance = NULL
    ))
  }
  list(status = "ok", detail = "", distance = d)
}

ac_select_top_genes <- function(expr, n_requested) {
  if (!is.matrix(expr)) expr <- as.matrix(expr)
  gene_ids <- rownames(expr)
  if (is.null(gene_ids)) gene_ids <- sprintf("gene_%d", seq_len(nrow(expr)))
  n <- ncol(expr)
  if (n < 2L) {
    vars <- rep(NA_real_, nrow(expr))
  } else {
    vars <- apply(expr, 1L, stats::var)
  }
  finite <- is.finite(vars)
  positive <- finite & vars > 0
  n_variable <- sum(positive)
  n_zero_var <- sum(finite & vars <= 0)
  n_nonfinite <- sum(!finite)
  n_used <- as.integer(min(as.integer(n_requested), n_variable))
  selected <- character(0)
  if (n_used > 0L) {
    pos_idx <- which(positive)
    ord <- order(-vars[pos_idx], gene_ids[pos_idx], method = "radix")
    selected <- gene_ids[pos_idx][ord][seq_len(n_used)]
  }
  list(
    selected = selected,
    n_input = nrow(expr),
    n_variable = as.integer(n_variable),
    n_zero_variance = as.integer(n_zero_var),
    n_nonfinite = as.integer(n_nonfinite),
    n_requested = as.integer(n_requested),
    n_used = n_used,
    capped = as.integer(n_requested) > n_variable
  )
}

# ---- silhouette -------------------------------------------------------------
ac_silhouette <- function(dist_mat, clusters) {
  n <- nrow(dist_mat)
  cl <- as.integer(factor(clusters))
  uniq <- sort(unique(cl))
  s <- rep(0, n)
  if (length(uniq) < 2L) {
    return(list(values = s, mean = NA_real_, valid = FALSE,
                detail = "fewer than 2 clusters"))
  }
  for (i in seq_len(n)) {
    same <- which(cl == cl[i])
    same <- same[same != i]
    if (!length(same)) {
      # singleton clusters have silhouette 0 by definition (documented)
      s[i] <- 0
      next
    }
    a <- mean(dist_mat[i, same])
    other_means <- vapply(uniq[uniq != cl[i]], function(g) {
      members <- which(cl == g)
      mean(dist_mat[i, members])
    }, numeric(1))
    b <- min(other_means)
    if (!is.finite(a) || !is.finite(b)) {
      s[i] <- NA_real_
    } else if (max(a, b) <= 0) {
      s[i] <- 0
    } else {
      s[i] <- (b - a) / max(a, b)
    }
  }
  names(s) <- rownames(dist_mat)
  mean_s <- if (any(!is.finite(s))) NA_real_ else mean(s)
  list(values = s, mean = mean_s, valid = is.finite(mean_s), detail = "")
}

# ---- candidate grid and deterministic selection ----------------------------
ac_candidate_skip_code <- function(statuses) {
  if (any(statuses == "all_identical_samples")) return("all_identical_samples")
  if (any(statuses == "constant_distances")) return("constant_distances")
  if (any(statuses == "constant_sample_profile")) return("constant_sample_profile")
  if (any(statuses == "non_finite_distance" | statuses == "singular_distance_matrix")) {
    return("singular_distance_matrix")
  }
  "no_valid_candidate"
}

ac_select_candidates <- function(expr, cfg) {
  n <- ncol(expr)
  samples <- colnames(expr)
  warnings <- list()
  add_warn <- function(code, severity, detail, category = "selection") {
    warnings[[length(warnings) + 1L]] <<- list(
      code = code, severity = severity, category = category, detail = detail
    )
  }
  if (n < cfg$min_samples) {
    return(list(
      status = "skipped",
      skip_code = "too_few_samples",
      skip_detail = sprintf("n_samples=%d < min_samples=%d", n, cfg$min_samples),
      warnings = warnings
    ))
  }
  if (n < 3L) {
    return(list(
      status = "skipped",
      skip_code = "too_few_samples",
      skip_detail = "at least 3 samples are required for clustering and silhouette",
      warnings = warnings
    ))
  }
  # gene variance diagnostics on the full scope expression
  gene_info_any <- ac_select_top_genes(expr, 2L)
  if (gene_info_any$n_variable == 0L) {
    identical_cols <- n >= 2L && all(apply(expr, 2L, function(col) {
      all(abs(col - expr[, 1L]) <= 1e-12)
    }))
    if (identical_cols) {
      add_warn(
        "all_identical_samples", "warning",
        "all sample expression profiles are identical across the input genes (zero-variance genes across samples)",
        category = "distance"
      )
    }
    return(list(
      status = "skipped",
      skip_code = "no_variable_genes",
      skip_detail = sprintf(
        "zero variable genes across samples: input=%d, zero_variance=%d, non_finite=%d%s",
        gene_info_any$n_input, gene_info_any$n_zero_variance, gene_info_any$n_nonfinite,
        if (identical_cols) "; all sample profiles are identical" else ""
      ),
      warnings = warnings
    ))
  }
  if (gene_info_any$n_variable < 2L) {
    return(list(
      status = "skipped",
      skip_code = "too_few_variable_genes",
      skip_detail = sprintf(
        "only %d variable gene(s) across samples (need >= 2)",
        gene_info_any$n_variable
      ),
      warnings = warnings
    ))
  }
  if (gene_info_any$n_zero_variance > 0L) {
    add_warn(
      "zero_variance_genes_excluded", "warning",
      sprintf(
        "%d zero-variance gene(s) excluded explicitly from variable-gene selection (input=%d, variable=%d)",
        gene_info_any$n_zero_variance, gene_info_any$n_input, gene_info_any$n_variable
      ),
      category = "genes"
    )
  }
  if (gene_info_any$n_nonfinite > 0L) {
    add_warn(
      "non_finite_variance_genes_excluded", "warning",
      sprintf("%d gene(s) with non-finite variance excluded explicitly", gene_info_any$n_nonfinite),
      category = "genes"
    )
  }

  requested_gc <- if (!is.null(cfg$gene_count)) as.integer(cfg$gene_count) else as.integer(cfg$gene_counts)
  selected_genes_cache <- list()
  for (req in requested_gc) {
    sel <- ac_select_top_genes(expr, req)
    selected_genes_cache[[as.character(req)]] <- sel
    if (sel$capped) {
      add_warn(
        "gene_count_capped", "warning",
        sprintf(
          "requested top-variable gene count %d exceeds variable genes (%d); capped explicitly to %d",
          req, sel$n_variable, sel$n_used
        ),
        category = "genes"
      )
    }
  }

  manual_k <- !is.null(cfg$k)
  k_max_allowed <- n - 1L
  if (manual_k) {
    k_candidates <- as.integer(cfg$k)
    if (k_candidates > k_max_allowed) {
      return(list(
        status = "skipped",
        skip_code = "invalid_k",
        skip_detail = sprintf(
          "manual k=%d exceeds n_samples-1=%d", k_candidates, k_max_allowed
        ),
        warnings = warnings,
        gene_info = gene_info_any,
        selected_genes_cache = selected_genes_cache
      ))
    }
  } else {
    k_raw <- seq.int(cfg$k_range[1L], cfg$k_range[2L])
    k_candidates <- k_raw[k_raw >= 2L & k_raw <= k_max_allowed]
    if (!length(k_candidates)) {
      return(list(
        status = "skipped",
        skip_code = "no_candidate_k",
        skip_detail = sprintf(
          "no candidate k in k_range=[%d, %d] is valid for n_samples=%d (max k=%d)",
          cfg$k_range[1L], cfg$k_range[2L], n, k_max_allowed
        ),
        warnings = warnings,
        gene_info = gene_info_any,
        selected_genes_cache = selected_genes_cache
      ))
    }
    if (any(k_raw > k_max_allowed)) {
      add_warn(
        "k_range_clamped", "warning",
        sprintf(
          "k_range=[%d, %d] clamped to [%d, %d] for n_samples=%d (k <= n_samples-1)",
          cfg$k_range[1L], cfg$k_range[2L], min(k_candidates), max(k_candidates), n
        ),
        category = "selection"
      )
    }
  }

  metric <- cfg$distance_metric
  used_counts <- unique(vapply(
    requested_gc, function(req) selected_genes_cache[[as.character(req)]]$n_used, integer(1)
  ))
  dist_cache <- list()
  for (used in used_counts) {
    match_idx <- which(vapply(
      requested_gc, function(req) selected_genes_cache[[as.character(req)]]$n_used == used,
      logical(1)
    ))[1L]
    req_match <- requested_gc[match_idx]
    sel <- selected_genes_cache[[as.character(req_match)]]
    sub_expr <- expr[sel$selected, , drop = FALSE]
    dist_res <- ac_sample_distances(sub_expr, metric)
    dist_cache[[as.character(used)]] <- dist_res
    if (!identical(dist_res$status, "ok")) {
      add_warn(
        dist_res$status, "warning",
        sprintf(
          "distance matrix invalid for gene_count_used=%d (metric=%s): %s",
          used, metric, dist_res$detail
        ),
        category = "distance"
      )
    }
  }

  rows <- list()
  for (req in requested_gc) {
    sel <- selected_genes_cache[[as.character(req)]]
    used <- sel$n_used
    dist_res <- dist_cache[[as.character(used)]]
    for (m_idx in seq_along(cfg$methods)) {
      method <- cfg$methods[m_idx]
      hc <- NULL
      hc_error <- ""
      if (identical(dist_res$status, "ok")) {
        hc <- tryCatch(
          stats::hclust(stats::as.dist(dist_res$distance), method = method),
          error = function(e) {
            hc_error <<- conditionMessage(e)
            NULL
          }
        )
      }
      for (k in k_candidates) {
        base_row <- list(
          distance_metric = metric,
          gene_count_requested = as.integer(req),
          gene_count_used = as.integer(used),
          method = method,
          method_index = as.integer(m_idx),
          k = as.integer(k),
          n_samples = as.integer(n),
          n_genes_variable = as.integer(sel$n_variable),
          mean_silhouette = NA_real_,
          min_cluster_size_observed = NA_integer_,
          n_clusters_observed = NA_integer_,
          valid = FALSE,
          invalid_reason = "",
          selected = FALSE
        )
        if (!identical(dist_res$status, "ok")) {
          base_row$invalid_reason <- dist_res$status
          rows[[length(rows) + 1L]] <- base_row
          next
        }
        if (is.null(hc)) {
          base_row$invalid_reason <- "hclust_error"
          rows[[length(rows) + 1L]] <- base_row
          next
        }
        cl <- tryCatch(stats::cutree(hc, k = k), error = function(e) NULL)
        if (is.null(cl)) {
          base_row$invalid_reason <- "cutree_error"
          rows[[length(rows) + 1L]] <- base_row
          next
        }
        observed <- length(unique(cl))
        min_size <- min(as.integer(table(cl)))
        sil <- ac_silhouette(dist_res$distance, cl)
        base_row$mean_silhouette <- if (is.finite(sil$mean)) sil$mean else NA_real_
        base_row$min_cluster_size_observed <- as.integer(min_size)
        base_row$n_clusters_observed <- as.integer(observed)
        if (!is.finite(sil$mean)) {
          base_row$invalid_reason <- "non_finite_silhouette"
        } else if (observed != k) {
          base_row$invalid_reason <- "cluster_count_mismatch"
        } else if (min_size < cfg$min_cluster_size) {
          base_row$invalid_reason <- "below_min_cluster_size"
        } else {
          base_row$valid <- TRUE
        }
        rows[[length(rows) + 1L]] <- base_row
      }
    }
  }

  candidates_df <- data.frame(
    distance_metric = vapply(rows, function(r) r$distance_metric, character(1)),
    gene_count_requested = vapply(rows, function(r) r$gene_count_requested, integer(1)),
    gene_count_used = vapply(rows, function(r) r$gene_count_used, integer(1)),
    method = vapply(rows, function(r) r$method, character(1)),
    method_index = vapply(rows, function(r) r$method_index, integer(1)),
    k = vapply(rows, function(r) r$k, integer(1)),
    n_samples = vapply(rows, function(r) r$n_samples, integer(1)),
    n_genes_variable = vapply(rows, function(r) r$n_genes_variable, integer(1)),
    mean_silhouette = vapply(rows, function(r) r$mean_silhouette, numeric(1)),
    min_cluster_size_observed = vapply(rows, function(r) r$min_cluster_size_observed, integer(1)),
    n_clusters_observed = vapply(rows, function(r) r$n_clusters_observed, integer(1)),
    valid = vapply(rows, function(r) isTRUE(r$valid), logical(1)),
    invalid_reason = vapply(rows, function(r) r$invalid_reason, character(1)),
    selected = FALSE,
    stringsAsFactors = FALSE
  )

  finite_rows <- which(is.finite(candidates_df$mean_silhouette) &
                         candidates_df$n_clusters_observed >= 2L &
                         candidates_df$invalid_reason %in%
                           c("", "below_min_cluster_size"))
  if (!length(finite_rows)) {
    statuses <- vapply(dist_cache, function(d) d$status, character(1))
    skip_code <- ac_candidate_skip_code(statuses)
    details <- unique(vapply(dist_cache, function(d) d$detail, character(1)))
    return(list(
      status = "skipped",
      skip_code = skip_code,
      skip_detail = paste(details[nzchar(details)], collapse = "; "),
      warnings = warnings,
      candidates = candidates_df,
      gene_info = gene_info_any,
      selected_genes_cache = selected_genes_cache
    ))
  }

  min_size_ok <- candidates_df$valid[finite_rows]
  selection_fallback <- NULL
  if (manual_k) {
    eligible <- finite_rows
  } else if (any(min_size_ok)) {
    eligible <- finite_rows[candidates_df$valid[finite_rows]]
  } else {
    eligible <- finite_rows
    selection_fallback <- "no_candidate_meets_min_cluster_size"
    add_warn(
      "min_cluster_size_relaxed", "warning",
      sprintf(
        "no automatic candidate satisfies min_cluster_size=%d; falling back explicitly to the best silhouette candidate ignoring min_cluster_size",
        cfg$min_cluster_size
      ),
      category = "selection"
    )
  }
  # deterministic tie-breaks
  key_score <- round(candidates_df$mean_silhouette[eligible], 12L)
  ord <- order(
    -key_score,
    candidates_df$k[eligible],
    candidates_df$gene_count_used[eligible],
    candidates_df$gene_count_requested[eligible],
    candidates_df$method_index[eligible]
  )
  pick <- eligible[ord[1L]]
  candidates_df$selected[pick] <- TRUE
  pr <- rows[[pick]]
  sel_pick <- selected_genes_cache[[as.character(pr$gene_count_requested)]]
  dist_pick <- dist_cache[[as.character(pr$gene_count_used)]]
  hc_pick <- stats::hclust(stats::as.dist(dist_pick$distance), method = pr$method)
  cl_pick <- stats::cutree(hc_pick, k = pr$k)
  sil_pick <- ac_silhouette(dist_pick$distance, cl_pick)
  selected <- list(
    distance_metric = metric,
    gene_count_requested = pr$gene_count_requested,
    gene_count_used = pr$gene_count_used,
    method = pr$method,
    k = pr$k,
    mean_silhouette = pr$mean_silhouette,
    min_cluster_size_observed = pr$min_cluster_size_observed,
    n_clusters_observed = pr$n_clusters_observed,
    clusters = cl_pick,
    silhouette_values = sil_pick$values,
    distance = dist_pick$distance,
    hclust = hc_pick,
    genes = sel_pick$selected,
    valid = isTRUE(pr$valid),
    selection_fallback = selection_fallback,
    selection_mode = if (manual_k) "manual_k" else "automatic",
    manual_k = manual_k,
    manual_gene_count = !is.null(cfg$gene_count),
    override_reason = cfg$override_reason,
    tie_break = list(
      rule = selected_tie_rule(),
      mean_silhouette_rounded = round(pr$mean_silhouette, 12L),
      candidate_index = pick
    )
  )
  if (manual_k && pr$min_cluster_size_observed < cfg$min_cluster_size) {
    add_warn(
      "manual_k_below_min_cluster_size", "warning",
      sprintf(
        "manual k=%d produces a cluster of size %d < min_cluster_size=%d (manual override kept and recorded)",
        pr$k, pr$min_cluster_size_observed, cfg$min_cluster_size
      ),
      category = "selection"
    )
  }
  if ((manual_k || !is.null(cfg$gene_count)) && is.null(cfg$override_reason)) {
    add_warn(
      "manual_override_without_reason", "warning",
      "manual k/gene_count override is set without override_reason; no rationale was provided",
      category = "selection"
    )
  }
  list(
    status = "ok",
    candidates = candidates_df,
    selected = selected,
    warnings = warnings,
    gene_info = gene_info_any,
    selected_genes_cache = selected_genes_cache,
    selection_fallback = selection_fallback
  )
}

selected_tie_rule <- function() {
  paste(
    "1) higher mean silhouette (rounded to 12 decimals); 2) smaller k;",
    "3) smaller effective gene count; 4) smaller requested gene count;",
    "5) earlier method in configured methods order"
  )
}

# ---- clades, bootstrap, dendrogram and Newick ------------------------------
ac_tree_clades <- function(hc, labels) {
  n <- length(labels)
  if (n < 2L) stop("hclust tree requires at least 2 leaves")
  clades <- vector("list", 2L * n - 1L)
  for (i in seq_len(n)) clades[[i]] <- labels[i]
  node_ids <- integer(0)
  merge_row <- integer(0)
  for (row in seq_len(n - 1L)) {
    a <- hc$merge[row, 1L]
    b <- hc$merge[row, 2L]
    a_node <- if (a < 0L) -a else n + a
    b_node <- if (b < 0L) -b else n + b
    node_id <- n + row
    clades[[node_id]] <- sort(unique(c(clades[[a_node]], clades[[b_node]])))
    node_ids <- c(node_ids, node_id)
    merge_row <- c(merge_row, row)
  }
  clade_key <- function(x) paste(sort(x), collapse = "\u001f")
  list(
    clades = clades,
    node_ids = node_ids,
    merge_row = merge_row,
    labels = labels,
    n = n,
    keys = vapply(node_ids, function(id) clade_key(clades[[id]]), character(1))
  )
}

ac_all_clade_keys <- function(hc, labels) {
  ac_tree_clades(hc, labels)$keys
}

ac_bootstrap_support <- function(expr_selected, metric, method, hc, cfg) {
  labels <- colnames(expr_selected)
  n <- length(labels)
  tree <- ac_tree_clades(hc, labels)
  orig_keys <- tree$keys
  B <- as.integer(cfg$bootstrap_replicates)
  master_seed <- as.integer(cfg$seed)
  replicates <- seq_len(B)
  one_rep <- function(b) {
    set.seed(master_seed + b - 1L)
    G <- nrow(expr_selected)
    idx <- sample.int(G, G, replace = TRUE)
    be <- expr_selected[idx, , drop = FALSE]
    dres <- ac_sample_distances(be, metric)
    if (!identical(dres$status, "ok")) {
      return(list(valid = FALSE, reason = dres$status, hits = NULL))
    }
    hc_b <- tryCatch(
      stats::hclust(stats::as.dist(dres$distance), method = method),
      error = function(e) NULL
    )
    if (is.null(hc_b)) {
      return(list(valid = FALSE, reason = "hclust_error", hits = NULL))
    }
    keys_b <- tryCatch(ac_all_clade_keys(hc_b, labels), error = function(e) NULL)
    if (is.null(keys_b)) {
      return(list(valid = FALSE, reason = "clade_error", hits = NULL))
    }
    list(valid = TRUE, reason = "", hits = orig_keys %in% keys_b)
  }
  threads <- as.integer(cfg$threads)
  backend <- "serial"
  threads_used <- 1L
  results <- NULL
  if (threads > 1L && .Platform$OS.type == "unix" &&
      requireNamespace("parallel", quietly = TRUE)) {
    backend <- "mclapply"
    threads_used <- min(threads, B)
    results <- parallel::mclapply(
      replicates, one_rep,
      mc.cores = threads_used, mc.set.seed = FALSE, mc.preschedule = TRUE
    )
  } else {
    results <- lapply(replicates, one_rep)
  }
  valid <- vapply(results, function(r) {
    is.list(r) && isTRUE(r$valid) && is.logical(r$hits) && length(r$hits) == length(orig_keys)
  }, logical(1))
  n_valid <- sum(valid)
  n_invalid <- B - n_valid
  invalid_reasons <- character(0)
  if (n_invalid > 0L) {
    for (i in which(!valid)) {
      r <- results[[i]]
      reason <- if (is.list(r) && is.character(r$reason) && nzchar(r$reason)) {
        r$reason
      } else {
        "worker_error"
      }
      invalid_reasons <- c(invalid_reasons, reason)
    }
  }
  invalid_tab <- if (length(invalid_reasons)) {
    tab <- table(invalid_reasons)
    paste(sprintf("%s=%d", names(tab), as.integer(tab)), collapse = ", ")
  } else ""
  support_count <- rep(NA_integer_, length(orig_keys))
  support_bp <- rep(NA_real_, length(orig_keys))
  if (n_valid > 0L) {
    hit_mat <- do.call(rbind, lapply(results[valid], function(r) r$hits))
    support_count <- as.integer(colSums(hit_mat))
    support_bp <- support_count / n_valid
  }
  names(support_bp) <- orig_keys
  list(
    support_bp = support_bp,
    support_count = support_count,
    orig_keys = orig_keys,
    n_requested = B,
    n_valid = as.integer(n_valid),
    n_invalid = as.integer(n_invalid),
    invalid_reasons = invalid_tab,
    backend = backend,
    threads_requested = as.integer(threads),
    threads_used = as.integer(threads_used),
    seed = master_seed,
    seed_rule = "set.seed(seed + (b - 1)) for replicate b = 1..B",
    replicate_seeds = list(first = master_seed, last = master_seed + B - 1L),
    support_status = if (n_valid > 0L) "ok" else "no_valid_replicates"
  )
}

ac_branch_table <- function(hc, labels, bootstrap, selected_k) {
  tree <- ac_tree_clades(hc, labels)
  n <- tree$n
  row_to_node <- setNames(tree$node_ids, tree$merge_row)
  parent_of <- function(node_id) {
    p <- NA_integer_
    for (row in seq_len(n - 1L)) {
      a <- hc$merge[row, 1L]
      b <- hc$merge[row, 2L]
      a_node <- if (a < 0L) -a else n + a
      b_node <- if (b < 0L) -b else n + b
      if (node_id %in% c(a_node, b_node)) p <- n + row
    }
    p
  }
  child_desc <- function(x) if (x < 0L) paste0("leaf:", labels[-x]) else paste0("node:", n + x)
  cl_with_k <- stats::cutree(hc, k = selected_k)
  cluster_node_map <- list()
  if (!is.null(cl_with_k)) {
    for (cid in sort(unique(as.integer(cl_with_k)))) {
      members <- sort(labels[as.integer(cl_with_k) == cid])
      key <- paste(members, collapse = "\u001f")
      m <- match(key, tree$keys)
      if (!is.na(m)) cluster_node_map[[as.character(cid)]] <- tree$node_ids[m]
    }
  }
  rows <- lapply(seq_along(tree$node_ids), function(i) {
    node_id <- tree$node_ids[i]
    row <- tree$merge_row[i]
    clade <- tree$clades[[node_id]]
    sup <- if (identical(bootstrap$support_status, "ok")) {
      unname(bootstrap$support_bp[tree$keys[i]])
    } else NA_real_
    cnt <- if (identical(bootstrap$support_status, "ok")) {
      unname(bootstrap$support_count[tree$keys[i]])
    } else NA_integer_
    cluster_id <- NA_integer_
    for (cid_txt in names(cluster_node_map)) {
      if (identical(as.integer(cluster_node_map[[cid_txt]]), as.integer(node_id))) {
        cluster_id <- as.integer(cid_txt)
        break
      }
    }
    data.frame(
      node_id = as.integer(node_id),
      merge_row = as.integer(row),
      parent_node = as.integer(parent_of(node_id)),
      left_child = child_desc(hc$merge[row, 1L]),
      right_child = child_desc(hc$merge[row, 2L]),
      height = as.numeric(hc$height[row]),
      clade_size = as.integer(length(clade)),
      clade_samples = paste(clade, collapse = ";"),
      support_bp = sup,
      support_count = as.integer(cnt),
      support_valid_total = as.integer(bootstrap$n_valid),
      support_requested_total = as.integer(bootstrap$n_requested),
      is_root = identical(as.integer(node_id), as.integer(2L * n - 1L)),
      cluster_id_at_k = as.integer(cluster_id),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

ac_newick_quote <- function(label) {
  label <- as.character(label)
  if (grepl("[\\s(),:;\\[\\]']", label)) {
    paste0("'", gsub("'", "''", label, fixed = TRUE), "'")
  } else {
    label
  }
}

ac_fmt_num <- function(x) {
  if (!is.finite(x)) return("NA")
  formatC(x, format = "fg", digits = 8L)
}

ac_to_newick <- function(hc, labels, support_by_node = NULL) {
  n <- length(labels)
  heights <- hc$height
  rec <- function(node_id, parent_h) {
    if (node_id <= n) {
      return(sprintf("%s:%s", ac_newick_quote(labels[node_id]), ac_fmt_num(parent_h)))
    }
    row <- node_id - n
    a <- hc$merge[row, 1L]
    b <- hc$merge[row, 2L]
    a_node <- if (a < 0L) -a else n + a
    b_node <- if (b < 0L) -b else n + b
    h <- heights[row]
    left_s <- rec(a_node, h)
    right_s <- rec(b_node, h)
    is_root <- identical(node_id, 2L * n - 1L)
    sup <- if (!is.null(support_by_node)) support_by_node[[as.character(node_id)]] else NULL
    label_txt <- ""
    if (!is.null(sup) && is.finite(sup)) {
      label_txt <- sprintf("%.0f", 100 * sup)
    }
    if (is_root) {
      sprintf("(%s,%s)%s;", left_s, right_s, label_txt)
    } else {
      sprintf("(%s,%s)%s:%s", left_s, right_s, label_txt, ac_fmt_num(parent_h - h))
    }
  }
  root_id <- 2L * n - 1L
  rec(root_id, heights[n - 1L])
}

ac_dendrogram_with_support <- function(hc, labels, bootstrap) {
  dend <- stats::as.dendrogram(hc)
  if (!identical(bootstrap$support_status, "ok")) return(dend)
  support_map <- list()
  keys <- bootstrap$orig_keys
  vals <- as.numeric(bootstrap$support_bp)
  for (i in seq_along(keys)) support_map[[keys[i]]] <- vals[i]
  dend <- stats::dendrapply(dend, function(node) {
    lbls <- sort(labels(node))
    if (length(lbls) >= 2L) {
      key <- paste(lbls, collapse = "\u001f")
      if (!is.null(support_map[[key]])) {
        attr(node, "bootstrap_support_bp") <- support_map[[key]]
      }
    }
    node
  })
  attr(dend, "bootstrap_support_definition") <- AC_SUPPORT_DEFINITION
  dend
}

# ---- MDS -------------------------------------------------------------------
ac_mds_coordinates <- function(dist_mat, clusters) {
  n <- nrow(dist_mat)
  warnings <- list()
  if (n < 3L) {
    return(list(
      ok = FALSE, coords = NULL, negative_eigenvalues = NA_integer_,
      warnings = list(list(code = "mds_skipped_too_few_samples", severity = "warning",
                           category = "mds",
                           detail = "fewer than 3 samples; 2D classical MDS not computed"))
    ))
  }
  res <- tryCatch(
    stats::cmdscale(stats::as.dist(dist_mat), k = 2L, eig = TRUE),
    error = function(e) NULL
  )
  if (is.null(res) || is.null(res$points) || any(!is.finite(res$points))) {
    return(list(
      ok = FALSE, coords = NULL, negative_eigenvalues = NA_integer_,
      warnings = list(list(code = "mds_failed", severity = "warning", category = "mds",
                           detail = "classical MDS (cmdscale) failed or returned non-finite coordinates; no MDS output fabricated"))
    ))
  }
  pts <- as.matrix(res$points)
  if (ncol(pts) < 2L) pts <- cbind(pts, 0)
  pts <- pts[, 1:2, drop = FALSE]
  colnames(pts) <- c("MDS1", "MDS2")
  rownames(pts) <- rownames(dist_mat)
  eig <- if (!is.null(res$eig)) as.numeric(res$eig) else numeric(0)
  neg <- sum(eig < -1e-10 * max(1, max(abs(eig))))
  if (neg > 0L) {
    warnings[[length(warnings) + 1L]] <- list(
      code = "mds_negative_eigenvalues", severity = "info", category = "mds",
      detail = sprintf(
        "%d negative eigenvalue(s) in classical MDS (expected for non-Euclidean distances); coordinates reported as computed",
        neg
      )
    )
  }
  rng <- max(apply(pts, 2L, function(v) max(v) - min(v)))
  if (!is.finite(rng) || rng <= 1e-10) {
    warnings[[length(warnings) + 1L]] <- list(
      code = "mds_degenerate_coordinates", severity = "warning", category = "mds",
      detail = "classical MDS coordinates are degenerate (all points coincide) despite positive distances; MDS plot not fabricated"
    )
    return(list(
      ok = FALSE, coords = NULL, negative_eigenvalues = as.integer(neg),
      warnings = warnings
    ))
  }
  coords <- data.frame(
    sample = rownames(pts),
    MDS1 = as.numeric(pts[, 1L]),
    MDS2 = as.numeric(pts[, 2L]),
    cluster = as.integer(clusters[rownames(pts)]),
    stringsAsFactors = FALSE
  )
  list(ok = TRUE, coords = coords, negative_eigenvalues = as.integer(neg),
       warnings = warnings)
}

ac_write_mds_plot <- function(coords, path, title) {
  ok <- FALSE
  tryCatch({
    grDevices::png(path, width = 960L, height = 720L, res = 120L)
    graphics::par(mar = c(4.5, 4.5, 3, 1) + 0.1)
    k <- length(unique(coords$cluster))
    cols <- grDevices::hcl.colors(max(1L, k), palette = "Dark 3")
    graphics::plot(
      coords$MDS1, coords$MDS2,
      pch = 19L, col = cols[as.integer(factor(coords$cluster))],
      xlab = "MDS1", ylab = "MDS2", main = title
    )
    graphics::text(coords$MDS1, coords$MDS2, labels = coords$sample,
                   pos = 3, cex = 0.75)
    graphics::legend(
      "topright", legend = paste0("cluster ", sort(unique(coords$cluster))),
      col = cols[seq_along(sort(unique(coords$cluster)))],
      pch = 19L, bty = "n", cex = 0.8
    )
    grDevices::dev.off()
    ok <- TRUE
  }, error = function(e) {
    try(grDevices::dev.off(), silent = TRUE)
    if (file.exists(path)) unlink(path, force = TRUE)
    ok <<- FALSE
  })
  ok
}

# ---- one scope analysis ----------------------------------------------------
ac_run_scope <- function(expr, cfg) {
  samples <- colnames(expr)
  n <- length(samples)
  warnings <- list()
  add_warn <- function(code, severity, detail, category = "scope") {
    warnings[[length(warnings) + 1L]] <<- list(
      code = code, severity = severity, category = category, detail = detail
    )
  }
  if (n == 0L) {
    return(list(
      status = "skipped", skip_code = "empty_subset",
      skip_detail = "no samples available for this scope",
      warnings = warnings, n_samples = 0L
    ))
  }
  sel <- ac_select_candidates(expr, cfg)
  warnings <- c(warnings, sel$warnings)
  if (!identical(sel$status, "ok")) {
    return(list(
      status = "skipped",
      skip_code = sel$skip_code,
      skip_detail = sel$skip_detail,
      warnings = warnings,
      n_samples = as.integer(n),
      n_genes_input = as.integer(if (!is.null(sel$gene_info)) sel$gene_info$n_input else nrow(expr)),
      n_genes_variable = as.integer(if (!is.null(sel$gene_info)) sel$gene_info$n_variable else NA_integer_),
      n_genes_zero_variance = as.integer(if (!is.null(sel$gene_info)) sel$gene_info$n_zero_variance else NA_integer_),
      n_genes_nonfinite = as.integer(if (!is.null(sel$gene_info)) sel$gene_info$n_nonfinite else NA_integer_),
      candidates = sel$candidates
    ))
  }
  selected <- sel$selected
  gene_info <- sel$gene_info
  sub_expr <- expr[selected$genes, , drop = FALSE]
  boot <- ac_bootstrap_support(
    sub_expr, selected$distance_metric, selected$method, selected$hclust, cfg
  )
  if (!identical(boot$support_status, "ok")) {
    add_warn(
      "bootstrap_no_valid_replicates", "warning",
      sprintf(
        "no valid bootstrap replicates (%d/%d invalid: %s); branch support is NA",
        boot$n_invalid, boot$n_requested, boot$invalid_reasons
      ),
      category = "bootstrap"
    )
  } else if (boot$n_invalid > 0L) {
    add_warn(
      "bootstrap_invalid_replicates", "warning",
      sprintf(
        "%d/%d bootstrap replicate(s) invalid and excluded from the support denominator (%s)",
        boot$n_invalid, boot$n_requested, boot$invalid_reasons
      ),
      category = "bootstrap"
    )
  }
  if (boot$threads_requested > 1L && boot$threads_used == 1L) {
    add_warn(
      "threads_serial_fallback", "info",
      sprintf(
        "threads=%d requested but parallel execution is unavailable on this platform; serial deterministic execution used",
        boot$threads_requested
      ),
      category = "bootstrap"
    )
  }
  branches <- ac_branch_table(selected$hclust, samples, boot, selected$k)
  support_by_node <- list()
  for (i in seq_len(nrow(branches))) {
    support_by_node[[as.character(branches$node_id[i])]] <- branches$support_bp[i]
  }
  newick <- ac_to_newick(selected$hclust, samples, support_by_node)
  dend <- ac_dendrogram_with_support(selected$hclust, samples, boot)
  mds <- ac_mds_coordinates(selected$distance, selected$clusters)
  warnings <- c(warnings, mds$warnings)
  cluster_summary <- do.call(rbind, lapply(sort(unique(as.integer(selected$clusters))), function(cid) {
    members <- names(selected$clusters)[as.integer(selected$clusters) == cid]
    key <- paste(sort(members), collapse = "\u001f")
    sup <- if (identical(boot$support_status, "ok")) {
      unname(boot$support_bp[key])
    } else NA_real_
    cnt <- if (identical(boot$support_status, "ok")) {
      unname(boot$support_count[key])
    } else NA_integer_
    data.frame(
      cluster = as.integer(cid),
      n_samples = as.integer(length(members)),
      support_bp = sup,
      support_count = as.integer(cnt),
      support_valid_total = as.integer(boot$n_valid),
      clade_samples = paste(sort(members), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }))
  assignments <- data.frame(
    sample = samples,
    cluster = as.integer(selected$clusters[samples]),
    silhouette = as.numeric(selected$silhouette_values[samples]),
    stringsAsFactors = FALSE
  )
  cluster_sizes <- table(assignments$cluster)
  assignments$cluster_size <- as.integer(cluster_sizes[as.character(assignments$cluster)])
  cluster_support <- setNames(cluster_summary$support_bp, as.character(cluster_summary$cluster))
  assignments$cluster_support_bp <- as.numeric(cluster_support[as.character(assignments$cluster)])
  mean_support <- if (identical(boot$support_status, "ok")) {
    nonroot <- branches$support_bp[!branches$is_root]
    nonroot <- nonroot[is.finite(nonroot)]
    if (length(nonroot)) nonroot else NA_real_
  } else numeric(0)
  min_support <- if (length(mean_support)) min(mean_support) else NA_real_
  median_support <- if (length(mean_support)) stats::median(mean_support) else NA_real_
  list(
    status = "ok",
    skip_code = NULL,
    skip_detail = NULL,
    warnings = warnings,
    n_samples = as.integer(n),
    n_genes_input = as.integer(gene_info$n_input),
    n_genes_variable = as.integer(gene_info$n_variable),
    n_genes_zero_variance = as.integer(gene_info$n_zero_variance),
    n_genes_nonfinite = as.integer(gene_info$n_nonfinite),
    candidates = sel$candidates,
    selected = selected,
    bootstrap = boot,
    branches = branches,
    dendrogram = dend,
    newick = newick,
    cluster_summary = cluster_summary,
    assignments = assignments,
    mds = mds,
    summary_stats = list(
      min_branch_support_bp = min_support,
      median_branch_support_bp = median_support
    )
  )
}

# ---- HTML report -----------------------------------------------------------
ac_df_to_html_table <- function(df, max_rows = 50L) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return("<p class=\"na\">No rows.</p>")
  }
  truncated <- nrow(df) > max_rows
  d <- utils::head(df, max_rows)
  header <- paste0(
    "<tr>", paste0("<th>", ac_html_escape(names(d)), "</th>", collapse = ""), "</tr>"
  )
  body <- vapply(seq_len(nrow(d)), function(i) {
    cells <- vapply(seq_along(d), function(j) {
      v <- d[[j]][i]
      txt <- if (is.numeric(v) && is.finite(v)) format(v, digits = 6) else as.character(v)
      if (is.na(v)) txt <- "NA"
      paste0("<td>", ac_html_escape(txt), "</td>")
    }, character(1))
    paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }, character(1))
  note <- if (truncated) {
    sprintf("<p class=\"na\">Showing first %d of %d rows; full table is in the manifest-listed TSV.</p>",
            max_rows, nrow(df))
  } else ""
  paste0("<table>", header, paste(body, collapse = ""), "</table>", note)
}

ac_render_html <- function(cfg, summary_df, methods_df, diagnostics_df,
                           scope_previews = list(), status = "ok",
                           warnings_list = list(), clean_tools = list()) {
  css <- paste(
    "body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;",
    "margin:24px;color:#1f2933;background:#ffffff;line-height:1.4}",
    "h1{font-size:1.5rem}h2{font-size:1.2rem;margin-top:1.8rem}",
    "table{border-collapse:collapse;margin:8px 0;font-size:0.9rem}",
    "th,td{border:1px solid #d5dbe1;padding:4px 8px;text-align:left;vertical-align:top}",
    "th{background:#f2f5f8}code{background:#f2f5f8;padding:1px 4px;border-radius:3px}",
    ".na{color:#6b7280}.warn{color:#92400e}",
    ".note{background:#f8fafc;border-left:4px solid #64748b;padding:8px 12px;margin:10px 0}"
  )
  parts <- c(
    "<!DOCTYPE html>",
    "<html lang=\"en\">",
    "<head><meta charset=\"utf-8\">",
    "<title>Advanced sample clustering</title>",
    paste0("<style>", css, "</style>"),
    "</head>",
    "<body>",
    "<h1>Advanced sample clustering (bootstrap branch support)</h1>",
    sprintf("<p>Status: <strong>%s</strong>. Step: opt-in advanced sample clustering (issue #84).</p>",
            ac_html_escape(status)),
    "<div class=\"note\">",
    "<p><strong>Important:</strong> ", ac_html_escape(AC_SUPPORT_DEFINITION), "</p>",
    "<p>", ac_html_escape(AC_ADJUSTMENT_POLICY), "</p>",
    "<p>", ac_html_escape(AC_COST_NOTE), "</p>",
    "</div>"
  )
  if (length(warnings_list)) {
    warn_df <- data.frame(
      code = vapply(warnings_list, function(x) as.character(x$code %||% ""), character(1)),
      severity = vapply(warnings_list, function(x) as.character(x$severity %||% "warning"), character(1)),
      message = vapply(warnings_list, function(x) as.character(x$detail %||% x$message %||% ""), character(1)),
      stringsAsFactors = FALSE
    )
    parts <- c(parts, "<h2>Warnings and skipped states</h2>",
               ac_df_to_html_table(warn_df, max_rows = 200L))
  }
  parts <- c(parts, "<h2>Scope summary</h2>",
             ac_df_to_html_table(summary_df, max_rows = 200L))
  for (pv in scope_previews) {
    parts <- c(
      parts,
      sprintf("<h2>Scope: %s</h2>", ac_html_escape(pv$scope_id)),
      sprintf("<p>Status: <strong>%s</strong>. Selected: metric=%s, gene_count=%s (requested %s), method=%s, k=%s, mean silhouette=%s, selection=%s%s.</p>",
              ac_html_escape(pv$status),
              ac_html_escape(pv$distance_metric %||% "NA"),
              ac_html_escape(pv$gene_count_used %||% "NA"),
              ac_html_escape(pv$gene_count_requested %||% "NA"),
              ac_html_escape(pv$method %||% "NA"),
              ac_html_escape(pv$k %||% "NA"),
              ac_html_escape(if (is.numeric(pv$mean_silhouette) && is.finite(pv$mean_silhouette)) format(pv$mean_silhouette, digits = 4) else "NA"),
              ac_html_escape(pv$selection_mode %||% "NA"),
              if (!is.null(pv$selection_fallback)) paste0(" (fallback: ", pv$selection_fallback, ")") else ""
      )
    )
    if (!is.null(pv$skip_code)) {
      parts <- c(parts, sprintf("<p class=\"warn\">Skipped: <code>%s</code> &mdash; %s</p>",
                                ac_html_escape(pv$skip_code),
                                ac_html_escape(pv$skip_detail %||% "")))
    }
    if (!is.null(pv$branches) && is.data.frame(pv$branches)) {
      parts <- c(parts, "<h3>Branch bootstrap support (BP)</h3>",
                 ac_df_to_html_table(pv$branches, max_rows = 60L))
    }
    if (!is.null(pv$assignments) && is.data.frame(pv$assignments)) {
      parts <- c(parts, "<h3>Cluster assignments</h3>",
                 ac_df_to_html_table(pv$assignments, max_rows = 100L))
    }
    if (!is.null(pv$mds_coords) && is.data.frame(pv$mds_coords)) {
      parts <- c(parts, "<h3>MDS coordinates (classical MDS)</h3>",
                 ac_df_to_html_table(pv$mds_coords, max_rows = 100L))
    }
  }
  parts <- c(parts, "<h2>Methods and limitations</h2>",
             ac_df_to_html_table(methods_df, max_rows = 200L),
             "<h2>Diagnostics</h2>",
             ac_df_to_html_table(diagnostics_df, max_rows = 300L),
             "</body>", "</html>")
  paste(parts, collapse = "\n")
}
