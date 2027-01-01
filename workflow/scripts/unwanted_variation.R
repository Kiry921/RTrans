# Explicit unwanted-variation factor (UVF) correction helpers (issue #81).
#
# Scientific scope
# ----------------
# * Opt-in, factors-file driven correction of sample-level technical factors
#   on validated counts-derived CPM / log2(CPM + pseudo_count).  Canonical raw
#   counts, normalized expression and default DE outputs are NEVER modified.
# * Deterministic weighted sequential factor correction on the working scale:
#   for each round (weight_decay^(round-1)) and each factor in declared order,
#   per-gene weighted association weights (configured metric) gate shrinkage,
#   weighted least squares estimates the factor effect per gene, and the
#   correction is applied with a maximum correction ratio guard.
# * Per-sample weights come from the factors TSV optional `weight` column
#   (finite numbers > 0) or uniform weights.  Per-gene weights come from the
#   configured association metric (soft threshold min_abs_association) or are
#   uniform when gene_weighting=uniform.
# * Zero-count, zero-variance and NA genes are handled explicitly (never
#   imputed or silently corrected).  The revert-if-worse guard restores a
#   gene when correction increases total variance or maximum absolute factor
#   association; every reverted/clipped gene is reported.
# * Before/after factor associations, per-gene correction statistics,
#   PCA/MDS summaries, an optional isolated corrected DE branch (variant: uvf,
#   exploratory/adjusted label, canonical DE untouched) and an offline HTML +
#   manifest report are written under results/unwanted_variation/.

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

UV_ALGORITHM_NAME <- "uvf_weighted_sequential"
UV_ALGORITHM_VERSION <- "1.0"
UV_PSEUDO_POLICIES <- c("individual", "average")
UV_ASSOCIATION_METRICS <- c("spearman", "pearson")
UV_GENE_WEIGHTINGS <- c("association", "uniform")
UV_SAMPLE_WEIGHTINGS <- c("file", "uniform")
UV_DE_METHODS <- c("ols", "limma")
UV_DEFAULTS <- list(
  factors_file = NULL,
  sample_column = NULL,
  factor_columns = character(),
  weight_column = NULL,
  log2_pre_transform = TRUE,
  pseudo_count = "individual",
  association_metric = "spearman",
  gene_weighting = "association",
  sample_weighting = "file",
  rounds = 1L,
  weight_decay = 0.5,
  max_correction_ratio = 2.0,
  revert_if_worse = TRUE,
  min_samples = 4L,
  min_abs_association = 0.3,
  association_saturation = 0.6,
  confounding_threshold = 0.8,
  corrected_de = list(
    enabled = FALSE,
    method = "ols",
    group_column = NULL,
    numerator = NULL,
    denominator = NULL,
    covariates = character(),
    padj_threshold = 0.05,
    lfc_threshold = 1.0,
    label = "uvf_adjusted"
  )
)
UV_ALLOWED_KEYS <- c(
  "factors_file", "sample_column", "factor_columns", "weight_column",
  "log2_pre_transform", "pseudo_count", "association_metric",
  "gene_weighting", "sample_weighting", "rounds", "weight_decay",
  "max_correction_ratio", "revert_if_worse", "min_samples",
  "min_abs_association", "association_saturation", "confounding_threshold",
  "corrected_de"
)
UV_DE_ALLOWED_KEYS <- c(
  "enabled", "method", "group_column", "numerator", "denominator",
  "covariates", "padj_threshold", "lfc_threshold", "label"
)
UV_MISSING_TOKENS <- c("", "NA", "NAN", "NULL", "N/A")

uv_chr1 <- function(x, default = "") {
  if (is.null(x) || !length(x)) return(default)
  x <- as.character(x)[1]
  if (is.na(x)) default else x
}

uv_as_vec <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x)) unlist(x, use.names = FALSE) else x
}

uv_is_number <- function(x) {
  if (length(x) != 1L) return(FALSE)
  if (is.logical(x) || !is.numeric(x)) return(FALSE)
  is.finite(as.numeric(x))
}

uv_is_int <- function(x) {
  if (length(x) != 1L) return(FALSE)
  if (is.logical(x) || !is.numeric(x)) return(FALSE)
  v <- as.numeric(x)
  is.finite(v) && v == round(v) && abs(v) < 1e9
}

uv_parse_finite <- function(x) {
  if (is.null(x) || !length(x)) return(NA_real_)
  s <- trimws(as.character(x)[1])
  if (is.na(s) || !nzchar(s)) return(NA_real_)
  num_re <- "^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$"
  if (!grepl(num_re, s)) return(NA_real_)
  v <- suppressWarnings(as.numeric(s))
  if (!is.finite(v)) NA_real_ else v
}

uv_format_number <- function(x) {
  if (is.null(x) || !length(x)) return("")
  v <- suppressWarnings(as.numeric(x[1]))
  if (is.na(v) || !is.finite(v)) return("")
  if (v == round(v) && abs(v) < 1e15) {
    return(format(as.integer(round(v)), scientific = FALSE))
  }
  format(v, scientific = FALSE, trim = TRUE, digits = 15)
}

uv_normalize_missing <- function(v) {
  v <- trimws(as.character(v))
  v[is.na(v) | !nzchar(v) | toupper(v) %in% c("NA", "NAN", "NULL", "N/A")] <- NA_character_
  v
}

uv_sha256_file <- function(path) {
  if (is.null(path) || length(path) != 1L || is.na(path) ||
      !file.exists(path) || dir.exists(path)) {
    return(NA_character_)
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    v <- tryCatch(
      as.character(digest::digest(object = path, file = TRUE, algo = "sha256")),
      error = function(e) NA_character_
    )
    if (!is.na(v) && nzchar(v)) return(tolower(v))
  }
  out <- tryCatch(
    suppressWarnings(system(sprintf("sha256sum %s 2>/dev/null", shQuote(path)),
                            intern = TRUE)),
    error = function(e) character()
  )
  if (length(out)) {
    v <- tolower(strsplit(trimws(out[1]), "[[:space:]]+")[[1]][1])
    if (grepl("^[0-9a-f]{64}$", v)) return(v)
  }
  NA_character_
}

uv_html_escape <- function(x) {
  s <- as.character(x)
  s[is.na(s)] <- ""
  s <- gsub("&", "&amp;", s, fixed = TRUE)
  s <- gsub("<", "&lt;", s, fixed = TRUE)
  s <- gsub(">", "&gt;", s, fixed = TRUE)
  s <- gsub("\"", "&quot;", s, fixed = TRUE)
  s <- gsub("'", "&#39;", s, fixed = TRUE)
  s
}

# ---------------------------------------------------------------------------
# Configuration resolution (mirrors Python unwanted_variation_metadata.py)
# ---------------------------------------------------------------------------
uv_resolve_config <- function(raw) {
  errors <- character()
  cfg <- UV_DEFAULTS
  if (!is.list(raw)) {
    return(list(ok = FALSE,
                errors = "`unwanted_variation` must be a mapping",
                cfg = cfg))
  }
  unknown <- setdiff(names(raw), UV_ALLOWED_KEYS)
  if (length(unknown)) {
    errors <- c(errors, sprintf(
      "unknown `unwanted_variation` configuration key(s): %s",
      paste(unknown, collapse = ", ")
    ))
  }
  if (is.null(raw$factors_file)) {
    errors <- c(errors, "`unwanted_variation.factors_file` is required")
  } else if (!is.character(raw$factors_file) || length(raw$factors_file) != 1L ||
             !nzchar(trimws(raw$factors_file))) {
    errors <- c(errors, "`unwanted_variation.factors_file` must be a non-empty string")
  } else {
    cfg$factors_file <- trimws(raw$factors_file)
  }

  for (key in c("sample_column", "weight_column")) {
    if (key %in% names(raw)) {
      val <- raw[[key]]
      if (!is.null(val)) {
        if (!is.character(val) || length(val) != 1L || !nzchar(trimws(val))) {
          errors <- c(errors, sprintf(
            "`unwanted_variation.%s` must be a non-empty string or null", key
          ))
        } else {
          cfg[[key]] <- trimws(val)
        }
      }
    }
  }

  factor_cols <- raw$factor_columns
  if (is.null(factor_cols)) factor_cols <- character()
  if (is.list(factor_cols)) factor_cols <- uv_as_vec(factor_cols)
  if (!is.character(factor_cols) ||
      (length(factor_cols) &&
       any(is.na(factor_cols) | !nzchar(trimws(factor_cols))))) {
    errors <- c(errors, "`unwanted_variation.factor_columns` must be a list of non-empty column names")
    factor_cols <- character()
  } else {
    factor_cols <- trimws(factor_cols)
    if (anyDuplicated(factor_cols)) {
      errors <- c(errors, "`unwanted_variation.factor_columns` contains duplicate column names")
    }
  }
  cfg$factor_columns <- factor_cols
  if (!is.null(cfg$sample_column) && cfg$sample_column %in% factor_cols) {
    errors <- c(errors, sprintf(
      "`unwanted_variation.factor_columns` must not include the sample ID column '%s'",
      cfg$sample_column
    ))
  }
  if (!is.null(cfg$weight_column) && cfg$weight_column %in% factor_cols) {
    errors <- c(errors, sprintf(
      "`unwanted_variation.factor_columns` must not include the weight column '%s'",
      cfg$weight_column
    ))
  }
  if (!is.null(cfg$sample_column) && !is.null(cfg$weight_column) &&
      identical(cfg$sample_column, cfg$weight_column)) {
    errors <- c(errors, "`unwanted_variation.sample_column` and `weight_column` must differ")
  }

  if ("log2_pre_transform" %in% names(raw) && !is.null(raw$log2_pre_transform)) {
    val <- raw$log2_pre_transform
    if (!is.logical(val) || length(val) != 1L || is.na(val)) {
      errors <- c(errors, "`unwanted_variation.log2_pre_transform` must be a boolean")
    } else {
      cfg$log2_pre_transform <- isTRUE(val)
    }
  }

  if ("pseudo_count" %in% names(raw) && !is.null(raw$pseudo_count)) {
    val <- raw$pseudo_count
    if (is.logical(val)) {
      errors <- c(errors, paste(
        "`unwanted_variation.pseudo_count` must be 'individual', 'average'",
        "or a positive finite number"
      ))
    } else if (is.character(val)) {
      if (length(val) != 1L || !(trimws(val) %in% UV_PSEUDO_POLICIES)) {
        errors <- c(errors, sprintf(
          "`unwanted_variation.pseudo_count` must be one of %s or a positive finite number, got '%s'",
          paste(UV_PSEUDO_POLICIES, collapse = ", "), uv_chr1(val)
        ))
      } else {
        cfg$pseudo_count <- trimws(val)
      }
    } else if (uv_is_number(val) && as.numeric(val) > 0) {
      cfg$pseudo_count <- as.numeric(val)
    } else {
      errors <- c(errors, sprintf(
        "`unwanted_variation.pseudo_count` must be 'individual', 'average' or a positive finite number, got '%s'",
        uv_chr1(val)
      ))
    }
  }
  if (!isTRUE(cfg$log2_pre_transform) && "pseudo_count" %in% names(raw)) {
    errors <- c(errors, paste(
      "`unwanted_variation.pseudo_count` only applies when",
      "`log2_pre_transform: true`; remove it or enable log2 pre-transform",
      "(conflicting options)"
    ))
  }

  check_enum <- function(key, allowed) {
    if (!(key %in% names(raw)) || is.null(raw[[key]])) return(invisible(NULL))
    val <- raw[[key]]
    if (!is.character(val) || length(val) != 1L || !(val %in% allowed)) {
      errors <<- c(errors, sprintf(
        "`unwanted_variation.%s` must be one of %s, got '%s'",
        key, paste(allowed, collapse = ", "), uv_chr1(val)
      ))
    } else {
      cfg[[key]] <<- val
    }
    invisible(NULL)
  }
  check_enum("association_metric", UV_ASSOCIATION_METRICS)
  check_enum("gene_weighting", UV_GENE_WEIGHTINGS)
  check_enum("sample_weighting", UV_SAMPLE_WEIGHTINGS)

  num_opt <- function(key, lower = -Inf, upper = Inf, exclusive_lower = FALSE,
                      exclusive_upper = FALSE, integer = FALSE) {
    if (!(key %in% names(raw)) || is.null(raw[[key]])) return(invisible(NULL))
    val <- raw[[key]]
    if (is.logical(val) || !is.numeric(val) || length(val) != 1L || !is.finite(val)) {
      errors <<- c(errors, sprintf("`unwanted_variation.%s` must be a finite number", key))
      return(invisible(NULL))
    }
    if (integer && val != round(val)) {
      errors <<- c(errors, sprintf("`unwanted_variation.%s` must be an integer", key))
      return(invisible(NULL))
    }
    if (exclusive_lower && val <= lower) {
      errors <<- c(errors, sprintf("`unwanted_variation.%s` must be > %s", key, format(lower)))
      return(invisible(NULL))
    }
    if (!exclusive_lower && val < lower) {
      errors <<- c(errors, sprintf("`unwanted_variation.%s` must be >= %s", key, format(lower)))
      return(invisible(NULL))
    }
    if (exclusive_upper && val >= upper) {
      errors <<- c(errors, sprintf("`unwanted_variation.%s` must be < %s", key, format(upper)))
      return(invisible(NULL))
    }
    if (!exclusive_upper && val > upper) {
      errors <<- c(errors, sprintf("`unwanted_variation.%s` must be <= %s", key, format(upper)))
      return(invisible(NULL))
    }
    if (integer) val <- as.integer(val)
    cfg[[key]] <<- val
    invisible(NULL)
  }
  num_opt("rounds", lower = 1, upper = 50, integer = TRUE)
  num_opt("weight_decay", lower = 0, upper = 1, exclusive_lower = TRUE)
  num_opt("max_correction_ratio", lower = 1, exclusive_lower = TRUE)
  num_opt("min_samples", lower = 3, integer = TRUE)
  num_opt("min_abs_association", lower = 0, upper = 1, exclusive_upper = TRUE)
  num_opt("association_saturation", lower = 0, upper = 1, exclusive_lower = TRUE)
  num_opt("confounding_threshold", lower = 0, upper = 1)
  if (is.numeric(cfg$association_saturation) &&
      is.numeric(cfg$min_abs_association) &&
      cfg$association_saturation <= cfg$min_abs_association) {
    errors <- c(errors, sprintf(paste(
      "`unwanted_variation.association_saturation` (%s) must be >",
      "`min_abs_association` (%s); adjust the weighting thresholds",
      "(conflicting options)"
    ), uv_format_number(cfg$association_saturation),
    uv_format_number(cfg$min_abs_association)))
  }

  if ("revert_if_worse" %in% names(raw) && !is.null(raw$revert_if_worse)) {
    val <- raw$revert_if_worse
    if (!is.logical(val) || length(val) != 1L || is.na(val)) {
      errors <- c(errors, "`unwanted_variation.revert_if_worse` must be a boolean")
    } else {
      cfg$revert_if_worse <- isTRUE(val)
    }
  }

  if (identical(cfg$sample_weighting, "uniform") &&
      !is.null(raw$weight_column)) {
    errors <- c(errors, paste(
      "`unwanted_variation.weight_column` conflicts with",
      "`sample_weighting: uniform`; omit weight_column or use",
      "`sample_weighting: file`"
    ))
  }

  de <- UV_DEFAULTS$corrected_de
  de_raw <- raw$corrected_de
  if (!is.null(de_raw)) {
    if (!is.list(de_raw)) {
      errors <- c(errors, "`unwanted_variation.corrected_de` must be a mapping")
    } else {
      unknown_de <- setdiff(names(de_raw), UV_DE_ALLOWED_KEYS)
      if (length(unknown_de)) {
        errors <- c(errors, sprintf(
          "unknown `unwanted_variation.corrected_de` configuration key(s): %s",
          paste(unknown_de, collapse = ", ")
        ))
      }
      if ("enabled" %in% names(de_raw) && !is.null(de_raw$enabled)) {
        if (!is.logical(de_raw$enabled) || length(de_raw$enabled) != 1L ||
            is.na(de_raw$enabled)) {
          errors <- c(errors, "`unwanted_variation.corrected_de.enabled` must be a boolean")
        } else {
          de$enabled <- isTRUE(de_raw$enabled)
        }
      }
      method <- de_raw$method %||% UV_DEFAULTS$corrected_de$method
      if (!is.character(method) || length(method) != 1L || !(method %in% UV_DE_METHODS)) {
        errors <- c(errors, sprintf(
          "`unwanted_variation.corrected_de.method` must be one of %s, got '%s'",
          paste(UV_DE_METHODS, collapse = ", "), uv_chr1(method)
        ))
      } else {
        de$method <- method
      }
      for (key in c("group_column", "numerator", "denominator")) {
        if (key %in% names(de_raw) && !is.null(de_raw[[key]])) {
          val <- de_raw[[key]]
          if (!is.character(val) || length(val) != 1L || !nzchar(trimws(val))) {
            errors <- c(errors, sprintf(
              "`unwanted_variation.corrected_de.%s` must be a non-empty string or null",
              key
            ))
          } else {
            de[[key]] <- trimws(val)
          }
        }
      }
      covs <- de_raw$covariates
      if (is.null(covs)) covs <- character()
      if (is.list(covs)) covs <- uv_as_vec(covs)
      if (!is.character(covs) ||
          (length(covs) && any(is.na(covs) | !nzchar(trimws(covs))))) {
        errors <- c(errors, "`unwanted_variation.corrected_de.covariates` must be a list of non-empty column names")
        covs <- character()
      } else {
        covs <- trimws(covs)
        if (anyDuplicated(covs)) {
          errors <- c(errors, "`unwanted_variation.corrected_de.covariates` contains duplicate column names")
        }
      }
      de$covariates <- covs
      if ("padj_threshold" %in% names(de_raw) && !is.null(de_raw$padj_threshold)) {
        val <- de_raw$padj_threshold
        if (!uv_is_number(val) || as.numeric(val) <= 0 || as.numeric(val) > 1) {
          errors <- c(errors, "`unwanted_variation.corrected_de.padj_threshold` must be > 0 and <= 1")
        } else {
          de$padj_threshold <- as.numeric(val)
        }
      }
      if ("lfc_threshold" %in% names(de_raw) && !is.null(de_raw$lfc_threshold)) {
        val <- de_raw$lfc_threshold
        if (!uv_is_number(val) || as.numeric(val) < 0) {
          errors <- c(errors, "`unwanted_variation.corrected_de.lfc_threshold` must be >= 0")
        } else {
          de$lfc_threshold <- as.numeric(val)
        }
      }
      if ("label" %in% names(de_raw) && !is.null(de_raw$label)) {
        val <- de_raw$label
        if (!is.character(val) || length(val) != 1L || !nzchar(trimws(val))) {
          errors <- c(errors, "`unwanted_variation.corrected_de.label` must be a non-empty string")
        } else {
          de$label <- trimws(val)
        }
      }
      if (isTRUE(de$enabled)) {
        if (is.null(de$group_column)) {
          errors <- c(errors, paste(
            "`unwanted_variation.corrected_de.enabled: true` requires",
            "`corrected_de.group_column` in the samples table"
          ))
        }
        for (key in c("numerator", "denominator")) {
          if (is.null(de[[key]])) {
            errors <- c(errors, sprintf(
              "`unwanted_variation.corrected_de.enabled: true` requires `corrected_de.%s`",
              key
            ))
          }
        }
        if (!is.null(de$numerator) && !is.null(de$denominator) &&
            identical(de$numerator, de$denominator)) {
          errors <- c(errors, "`unwanted_variation.corrected_de.numerator` and `corrected_de.denominator` must differ")
        }
        if (!is.null(de$group_column) && de$group_column %in% de$covariates) {
          errors <- c(errors, sprintf(
            "`unwanted_variation.corrected_de.covariates` must not include the group column '%s'",
            de$group_column
          ))
        }
      }
    }
  }
  cfg$corrected_de <- de
  list(ok = length(errors) == 0L, errors = errors, cfg = cfg)
}

uv_merge_config <- function(raw) {
  res <- uv_resolve_config(raw)
  if (!isTRUE(res$ok)) {
    stop("Invalid `unwanted_variation` configuration: ",
         paste(res$errors, collapse = "; "), call. = FALSE)
  }
  res$cfg
}

# ---------------------------------------------------------------------------
# Factors TSV parsing and strict sample alignment
# ---------------------------------------------------------------------------
uv_read_factors <- function(path, sample_names, cfg) {
  errors <- character()
  warnings <- list()
  empty_summary <- list(
    sample_column = NULL, sample_column_source = "none",
    weight_column = NULL, weight_column_source = "none",
    factor_columns = character(), usable_factors = character(),
    excluded_factors = character(), n_rows = 0L,
    n_samples_table = length(sample_names), n_matched = 0L,
    missing_in_factors = list(), extra_in_factors = list(),
    order_matches = FALSE, factors = list(), weights = NULL
  )
  fail <- function() {
    list(ok = FALSE, errors = errors, warnings = warnings,
         samples = NULL, factor_matrix = NULL, weights = NULL,
         sample_ids = NULL, factor_summary = NULL, summary = empty_summary)
  }
  if (is.null(path) || !is.character(path) || length(path) != 1L ||
      !nzchar(path) || !file.exists(path)) {
    errors <- c(errors, sprintf("factors file not found: %s", uv_chr1(path)))
    return(fail())
  }
  tab <- tryCatch(
    utils::read.delim(
      path, sep = "\t", header = TRUE, quote = "", comment.char = "",
      colClasses = "character", check.names = FALSE, stringsAsFactors = FALSE,
      na.strings = character(0), fileEncoding = "UTF-8"
    ),
    error = function(e) e
  )
  if (inherits(tab, "error")) {
    errors <- c(errors, sprintf("cannot read factors TSV %s: %s",
                                path, conditionMessage(tab)))
    return(fail())
  }
  if (ncol(tab) < 1L) {
    errors <- c(errors, "factors TSV has no columns")
    return(fail())
  }
  colnames(tab)[1] <- sub("^\ufeff", "", colnames(tab)[1])
  header <- trimws(colnames(tab))

  # Resolve sample ID column.
  sample_col <- NULL
  sample_source <- "first_column"
  if (!is.null(cfg$sample_column)) {
    if (!(cfg$sample_column %in% header)) {
      errors <- c(errors, sprintf(
        "`unwanted_variation.sample_column` '%s' is not a column in the factors TSV: %s",
        cfg$sample_column, paste(header, collapse = ", ")
      ))
      sample_source <- "explicit_missing"
    } else {
      sample_col <- cfg$sample_column
      sample_source <- "sample_column"
    }
  } else if ("sample_id" %in% header) {
    sample_col <- "sample_id"
    sample_source <- "sample_id_column"
  } else {
    sample_col <- header[1]
    sample_source <- "first_column"
  }

  # Resolve weight column.
  weight_col <- NULL
  weight_source <- "none"
  if (identical(cfg$sample_weighting, "uniform")) {
    weight_source <- "uniform"
  } else if (!is.null(cfg$weight_column)) {
    if (!(cfg$weight_column %in% header)) {
      errors <- c(errors, sprintf(
        "`unwanted_variation.weight_column` '%s' is not a column in the factors TSV: %s",
        cfg$weight_column, paste(header, collapse = ", ")
      ))
      weight_source <- "explicit_missing"
    } else if (identical(cfg$weight_column, sample_col)) {
      errors <- c(errors, sprintf(
        "`unwanted_variation.weight_column` cannot be the sample ID column '%s'",
        cfg$weight_column
      ))
      weight_source <- "conflict"
    } else {
      weight_col <- cfg$weight_column
      weight_source <- "weight_column"
    }
  } else if ("weight" %in% header && !("weight" %in% cfg$factor_columns)) {
    weight_col <- "weight"
    weight_source <- "auto_weight_column"
  }

  # Resolve factor columns.
  explicit_factors <- as.character(cfg$factor_columns %||% character())
  resolved_factors <- character()
  if (length(explicit_factors)) {
    missing_cols <- setdiff(explicit_factors, header)
    if (length(missing_cols)) {
      errors <- c(errors, sprintf(
        "`unwanted_variation.factor_columns` references column(s) not found in the factors TSV: %s",
        paste(missing_cols, collapse = ", ")
      ))
    }
    for (col in explicit_factors) {
      if (!(col %in% header)) next
      if (!is.null(sample_col) && identical(col, sample_col)) {
        errors <- c(errors, sprintf(
          "`unwanted_variation.factor_columns` must not include the sample ID column '%s'",
          col
        ))
        next
      }
      if (!is.null(weight_col) && identical(col, weight_col)) {
        errors <- c(errors, sprintf(
          "`unwanted_variation.factor_columns` must not include the weight column '%s'; set `weight_column` to null or remove it from factor_columns",
          col
        ))
        next
      }
      resolved_factors <- c(resolved_factors, col)
    }
  } else {
    resolved_factors <- setdiff(header, c(sample_col, weight_col))
  }
  if (!length(resolved_factors)) {
    errors <- c(errors, paste(
      "factors TSV has no usable numeric factor columns after excluding the",
      "sample ID and weight columns"
    ))
  }

  n <- nrow(tab)
  sample_ids <- if (!is.null(sample_col)) trimws(as.character(tab[[sample_col]])) else rep("", n)
  if (!is.null(sample_col)) {
    sample_ids[is.na(sample_ids)] <- ""
    if (any(!nzchar(sample_ids))) {
      bad <- which(!nzchar(sample_ids))
      errors <- c(errors, sprintf(
        "row %d: missing/empty sample identifier in factors TSV column '%s'",
        bad[1], sample_col
      ))
    }
    dup <- unique(sample_ids[duplicated(sample_ids) & nzchar(sample_ids)])
    if (length(dup)) {
      errors <- c(errors, sprintf(
        "duplicate sample(s) in factors TSV: %s", paste(dup, collapse = ", ")
      ))
    }
  }

  # Parse factor values.
  factor_mat <- matrix(NA_real_, nrow = n, ncol = length(resolved_factors),
                       dimnames = list(sample_ids, resolved_factors))
  factor_summary <- list()
  usable_factors <- character()
  for (col in resolved_factors) {
    vals <- rep(NA_real_, n)
    for (i in seq_len(n)) {
      raw_v <- uv_chr1(tab[[col]][i])
      norm <- uv_normalize_missing(raw_v)
      if (is.na(norm)) {
        errors <- c(errors, sprintf(
          "row %d sample %s: missing factor value in column '%s'",
          i, sample_ids[i] %||% "?", col
        ))
      } else {
        parsed <- uv_parse_finite(norm)
        if (is.na(parsed)) {
          errors <- c(errors, sprintf(
            "row %d sample %s: non-numeric factor value '%s' in column '%s'",
            i, sample_ids[i], raw_v, col
          ))
        } else {
          vals[i] <- parsed
        }
      }
    }
    factor_mat[, col] <- vals
    present <- vals[!is.na(vals)]
    constant <- FALSE
    status <- "usable"
    if (!length(present)) {
      status <- "empty"
      errors <- c(errors, sprintf("factor column '%s' has no values", col))
    } else if (length(present) < n) {
      status <- "invalid_missing_values"
    } else if ((max(present) - min(present)) <=
               1e-12 * max(1, abs(max(present)), abs(min(present)))) {
      constant <- TRUE
      status <- "constant"
      warnings[[length(warnings) + 1L]] <- list(
        code = "factor_constant",
        severity = "warning",
        message = sprintf(
          "factor column '%s' is constant across samples and is excluded from correction (recorded explicitly)",
          col
        ),
        column = col
      )
    } else {
      usable_factors <- c(usable_factors, col)
    }
    factor_summary[[length(factor_summary) + 1L]] <-
      if (length(present)) {
        list(
          column = col, n_present = length(present), n_missing = n - length(present),
          min = min(present), max = max(present), mean = mean(present),
          constant = constant, status = status
        )
      } else {
        list(column = col, n_present = 0L, n_missing = n,
             min = NULL, max = NULL, mean = NULL,
             constant = FALSE, status = status)
      }
  }
  if (length(resolved_factors) && !length(usable_factors) &&
      !any(grepl("no usable non-constant", errors, fixed = TRUE))) {
    errors <- c(errors, sprintf(
      "no usable non-constant numeric factor columns in factors TSV (candidate columns: %s)",
      paste(resolved_factors, collapse = ", ")
    ))
  }

  # Weights (strictly finite > 0).
  weights <- rep(1, n)
  names(weights) <- sample_ids
  weights_summary <- NULL
  if (!is.null(weight_col)) {
    for (i in seq_len(n)) {
      raw_w <- uv_chr1(tab[[weight_col]][i])
      norm_w <- uv_normalize_missing(raw_w)
      if (is.na(norm_w)) {
        errors <- c(errors, sprintf(
          "row %d sample %s: missing weight value in column '%s'",
          i, sample_ids[i], weight_col
        ))
        weights[i] <- NA_real_
      } else {
        parsed <- uv_parse_finite(norm_w)
        if (is.na(parsed)) {
          errors <- c(errors, sprintf(
            "row %d sample %s: non-numeric weight '%s' in column '%s'",
            i, sample_ids[i], raw_w, weight_col
          ))
          weights[i] <- NA_real_
        } else if (parsed <= 0) {
          errors <- c(errors, sprintf(
            "row %d sample %s: invalid weight %s in column '%s' (weights must be finite numbers > 0)",
            i, sample_ids[i], uv_format_number(parsed), weight_col
          ))
          weights[i] <- NA_real_
        } else {
          weights[i] <- parsed
        }
      }
    }
    valid_w <- weights[is.finite(weights) & weights > 0]
    if (length(valid_w)) {
      weights_summary <- list(
        min = min(valid_w), max = max(valid_w), mean = mean(valid_w),
        sum = sum(valid_w), n = length(valid_w), normalized = FALSE
      )
    }
  }

  # Sample alignment against the samples table (strict exact match).
  sample_names_chr <- trimws(as.character(sample_names %||% character()))
  missing_in_factors <- setdiff(sample_names_chr, sample_ids)
  extra_in_factors <- setdiff(sample_ids[!is.na(sample_ids)], sample_names_chr)
  if (length(sample_names_chr)) {
    if (length(missing_in_factors)) {
      errors <- c(errors, sprintf(
        "sample alignment mismatch: samples present in samples table but missing from factors TSV: %s",
        paste(sort(missing_in_factors), collapse = ", ")
      ))
    }
    if (length(extra_in_factors)) {
      errors <- c(errors, sprintf(
        "sample alignment mismatch: factors TSV contains sample(s) not present in samples table: %s",
        paste(sort(extra_in_factors), collapse = ", ")
      ))
    }
  }
  order_matches <- identical(sample_ids, sample_names_chr)
  min_samples <- as.integer(cfg$min_samples %||% 4L)
  if (n < min_samples) {
    errors <- c(errors, sprintf(
      "factors TSV has %d sample row(s) but min_samples=%d is required",
      n, min_samples
    ))
  }

  records <- data.frame(
    row = seq_len(n),
    sample = sample_ids,
    weight = as.numeric(weights),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  for (col in resolved_factors) records[[col]] <- factor_mat[, col]

  summary <- list(
    n_rows = n,
    n_samples_table = length(sample_names_chr),
    n_matched = length(intersect(sample_ids, sample_names_chr)),
    missing_in_factors = as.list(sort(missing_in_factors)),
    extra_in_factors = as.list(sort(extra_in_factors)),
    order_matches = order_matches,
    sample_column = sample_col,
    sample_column_source = sample_source,
    weight_column = weight_col,
    weight_column_source = weight_source,
    factor_columns_requested = as.list(explicit_factors),
    factor_columns_resolved = as.list(resolved_factors),
    factors = factor_summary,
    usable_factors = as.list(usable_factors),
    excluded_factors = as.list(setdiff(resolved_factors, usable_factors)),
    weights = weights_summary,
    min_samples = min_samples,
    association_metric = cfg$association_metric,
    gene_weighting = cfg$gene_weighting,
    sample_weighting = cfg$sample_weighting,
    log2_pre_transform = cfg$log2_pre_transform,
    pseudo_count = cfg$pseudo_count,
    rounds = cfg$rounds,
    weight_decay = cfg$weight_decay,
    max_correction_ratio = cfg$max_correction_ratio,
    revert_if_worse = cfg$revert_if_worse,
    min_abs_association = cfg$min_abs_association,
    association_saturation = cfg$association_saturation %||% 0.6,
    confounding_threshold = cfg$confounding_threshold
  )

  list(
    ok = length(errors) == 0L,
    errors = errors,
    warnings = warnings,
    samples = records,
    factor_matrix = factor_mat[, usable_factors, drop = FALSE],
    all_factor_matrix = factor_mat,
    weights = weights,
    sample_ids = sample_ids,
    factor_summary = factor_summary,
    summary = summary,
    usable_factors = usable_factors,
    weight_column = weight_col,
    sample_column = sample_col,
    resolved_factors = resolved_factors
  )
}

# ---------------------------------------------------------------------------
# Pseudo-count policy and CPM/log-CPM transform
# ---------------------------------------------------------------------------
uv_resolve_pseudo_count <- function(cpm, policy) {
  n_genes <- nrow(cpm)
  if (is.numeric(policy) && length(policy) == 1L && is.finite(policy) &&
      policy > 0) {
    return(list(
      ok = TRUE,
      values = rep(as.numeric(policy), n_genes),
      policy = "explicit",
      source = "explicit_numeric",
      summary = list(
        policy = "explicit", value = as.numeric(policy),
        n_genes_zero_fallback = 0L, global_min_positive = NULL
      )
    ))
  }
  if (!is.character(policy) || length(policy) != 1L ||
      !(policy %in% UV_PSEUDO_POLICIES)) {
    return(list(ok = FALSE, errors = sprintf(
      "invalid pseudo_count policy: %s", uv_chr1(policy)
    )))
  }
  min_positive <- apply(cpm, 1, function(v) {
    vp <- v[is.finite(v) & v > 0]
    if (length(vp)) min(vp) else NA_real_
  })
  all_positive <- cpm[is.finite(cpm) & cpm > 0]
  if (!length(all_positive)) {
    return(list(ok = FALSE, errors = paste(
      "no positive CPM values available to resolve pseudo-count policy",
      policy
    )))
  }
  global_min <- min(all_positive)
  if (identical(policy, "individual")) {
    missing_idx <- which(!is.finite(min_positive))
    values <- min_positive
    if (length(missing_idx)) values[missing_idx] <- global_min
    return(list(
      ok = TRUE,
      values = values,
      policy = "individual",
      source = "per_gene_min_positive_cpm",
      summary = list(
        policy = "individual",
        n_genes_zero_fallback = length(missing_idx),
        zero_fallback_value = global_min,
        global_min_positive = global_min,
        n_genes = length(values)
      )
    ))
  }
  # average
  present <- min_positive[is.finite(min_positive)]
  avg <- mean(present)
  return(list(
    ok = TRUE,
    values = rep(avg, n_genes),
    policy = "average",
    source = "mean_of_per_gene_min_positive_cpm",
    summary = list(
      policy = "average",
      value = avg,
      n_genes_zero_fallback = sum(!is.finite(min_positive)),
      global_min_positive = global_min,
      n_genes = n_genes
    )
  ))
}

uv_transform_expression <- function(cpm, cfg) {
  if (isTRUE(cfg$log2_pre_transform)) {
    pseudo <- uv_resolve_pseudo_count(cpm, cfg$pseudo_count)
    if (!isTRUE(pseudo$ok)) {
      stop("pseudo-count resolution failed: ",
           paste(pseudo$errors, collapse = "; "), call. = FALSE)
    }
    expr <- log2(sweep(cpm, 1, pseudo$values, "+"))
    storage.mode(expr) <- "double"
    if (any(!is.finite(expr))) {
      stop("non-finite log2(CPM + pseudo_count) values after transform")
    }
    return(list(
      expr = expr,
      pseudo_values = pseudo$values,
      pseudo_summary = pseudo$summary,
      working_scale = "log2_cpm_plus_pseudo"
    ))
  }
  expr <- cpm
  storage.mode(expr) <- "double"
  list(
    expr = expr,
    pseudo_values = NULL,
    pseudo_summary = list(
      policy = "none", value = NULL,
      reason = "log2_pre_transform=false (linear CPM working scale)"
    ),
    working_scale = "cpm"
  )
}

# ---------------------------------------------------------------------------
# Weighted association, correction and guards
# ---------------------------------------------------------------------------
uv_weighted_cor <- function(x, y, w, metric = "pearson") {
  if (length(x) != length(y) || length(x) != length(w)) return(NA_real_)
  ok <- is.finite(x) & is.finite(y) & is.finite(w) & w > 0
  if (sum(ok) < 3L) return(NA_real_)
  xv <- as.numeric(x[ok])
  yv <- as.numeric(y[ok])
  wv <- as.numeric(w[ok])
  if (identical(metric, "spearman")) {
    xv <- rank(xv, ties.method = "average")
    yv <- rank(yv, ties.method = "average")
  } else if (!identical(metric, "pearson")) {
    stop("unsupported association metric: ", metric)
  }
  sw <- sum(wv)
  mx <- sum(wv * xv) / sw
  my <- sum(wv * yv) / sw
  dx <- xv - mx
  dy <- yv - my
  vx <- sum(wv * dx * dx)
  vy <- sum(wv * dy * dy)
  if (!is.finite(vx) || !is.finite(vy) || vx <= 0 || vy <= 0) return(NA_real_)
  r <- sum(wv * dx * dy) / sqrt(vx * vy)
  max(-1, min(1, r))
}

uv_assoc_matrix <- function(expr, factor_mat, sample_weights, metric) {
  genes <- rownames(expr)
  factors <- colnames(factor_mat)
  out <- matrix(NA_real_, nrow = nrow(expr), ncol = length(factors),
                dimnames = list(genes, factors))
  if (!length(factors)) return(out)
  for (f in factors) {
    x <- factor_mat[, f]
    for (i in seq_len(nrow(expr))) {
      out[i, f] <- uv_weighted_cor(expr[i, ], x, sample_weights, metric)
    }
  }
  out
}

uv_clamp_correction_vector <- function(delta, orig, working_scale,
                                       max_correction_ratio) {
  clipped <- rep(FALSE, length(delta))
  if (identical(working_scale, "log2_cpm_plus_pseudo")) {
    limit <- log2(max_correction_ratio)
    out <- delta
    hi <- which(delta > limit)
    lo <- which(delta < -limit)
    if (length(hi)) {
      out[hi] <- limit
      clipped[hi] <- TRUE
    }
    if (length(lo)) {
      out[lo] <- -limit
      clipped[lo] <- TRUE
    }
    return(list(delta = out, clipped = clipped))
  }
  # Linear CPM scale: clamp corrected CPM to [orig/ratio, orig*ratio] (>= 0).
  corrected <- orig - delta
  upper <- ifelse(orig > 0, orig * max_correction_ratio, 0)
  lower <- ifelse(orig > 0, orig / max_correction_ratio, 0)
  wanted <- corrected
  corrected <- pmin(pmax(corrected, lower), upper)
  corrected[!is.finite(corrected)] <- orig[!is.finite(corrected)]
  clipped <- is.finite(wanted) & abs(wanted - corrected) > 1e-12
  list(delta = orig - corrected, clipped = clipped)
}

uv_gene_weight_matrix <- function(assoc, cfg) {
  if (identical(cfg$gene_weighting, "uniform")) {
    out <- matrix(1, nrow = nrow(assoc), ncol = ncol(assoc),
                  dimnames = dimnames(assoc))
    return(out)
  }
  threshold <- as.numeric(cfg$min_abs_association)
  saturation <- as.numeric(cfg$association_saturation %||% 0.6)
  out <- matrix(0, nrow = nrow(assoc), ncol = ncol(assoc),
                dimnames = dimnames(assoc))
  a <- abs(assoc)
  a[!is.finite(a)] <- 0
  if (threshold >= 1 || saturation <= threshold) return(out)
  out <- pmin(1, pmax(0, (a - threshold) / (saturation - threshold)))
  out[!is.finite(out)] <- 0
  out
}

uv_eval_revert_guard <- function(before, after, factor_mat, sample_weights,
                                 cfg, gene_ids = rownames(before)) {
  # before/after: genes x samples matrices.  Returns per-gene decision table.
  metric <- cfg$association_metric
  assoc_before <- if (ncol(factor_mat)) {
    uv_assoc_matrix(before, factor_mat, sample_weights, metric)
  } else matrix(NA_real_, nrow(before), 0)
  assoc_after <- if (ncol(factor_mat)) {
    uv_assoc_matrix(after, factor_mat, sample_weights, metric)
  } else matrix(NA_real_, nrow(before), 0)
  max_abs <- function(m) {
    if (!ncol(m)) return(rep(NA_real_, nrow(m)))
    apply(abs(m), 1, function(v) {
      v <- v[is.finite(v)]
      if (length(v)) max(v) else NA_real_
    })
  }
  max_before <- max_abs(assoc_before)
  max_after <- max_abs(assoc_after)
  var_fun <- function(mat, i) {
    v <- mat[i, ]
    if (any(!is.finite(v))) return(NA_real_)
    stats::var(v)
  }
  var_before <- vapply(seq_len(nrow(before)), function(i) var_fun(before, i), numeric(1))
  var_after <- vapply(seq_len(nrow(after)), function(i) var_fun(after, i), numeric(1))
  revert <- rep(FALSE, nrow(before))
  reason <- rep("", nrow(before))
  for (i in seq_len(nrow(before))) {
    reasons <- character()
    if (is.finite(var_before[i]) && is.finite(var_after[i]) &&
        var_after[i] > var_before[i] + 1e-9 * max(1, abs(var_before[i])) + 1e-12) {
      reasons <- c(reasons, "variance_increased")
    }
    if (is.finite(max_before[i]) && is.finite(max_after[i]) &&
        max_after[i] > max_before[i] + 1e-9) {
      reasons <- c(reasons, "association_increased")
    }
    if (length(reasons)) {
      revert[i] <- TRUE
      reason[i] <- paste(reasons, collapse = ";")
    }
  }
  list(
    revert = revert,
    reason = reason,
    variance_before = var_before,
    variance_after = var_after,
    max_abs_association_before = max_before,
    max_abs_association_after = max_after,
    associations_before = assoc_before,
    associations_after = assoc_after
  )
}

uv_correct_expression <- function(expr, factor_matrix, sample_weights, cfg,
                                  factor_columns = colnames(factor_matrix),
                                  working_scale = "log2_cpm_plus_pseudo",
                                  zero_counts_genes = character()) {
  genes <- rownames(expr)
  samples <- colnames(expr)
  if (is.null(genes) || is.null(samples)) {
    stop("expression matrix must have gene and sample dimnames")
  }
  if (is.null(factor_matrix) || !ncol(factor_matrix) ||
      is.null(colnames(factor_matrix))) {
    stop("factor_matrix must have factor column names")
  }
  factor_matrix <- as.matrix(factor_matrix)[samples, factor_columns, drop = FALSE]
  if (nrow(factor_matrix) != length(samples)) {
    stop("factor_matrix sample rows do not align with expression columns")
  }
  w <- as.numeric(sample_weights)
  if (length(w) != length(samples) || any(!is.finite(w)) || any(w <= 0)) {
    stop("sample_weights must be finite positive numbers aligned to samples")
  }
  names(w) <- samples
  n <- ncol(expr)
  g <- nrow(expr)
  orig <- expr
  current <- expr
  total_delta <- matrix(0, nrow = g, ncol = n, dimnames = dimnames(expr))
  clipped_values <- rep(0L, g)
  names(clipped_values) <- genes
  assoc_before <- uv_assoc_matrix(orig, factor_matrix, w, cfg$association_metric)

  # Explicit gene status detection.
  gene_status <- rep("ok", g)
  names(gene_status) <- genes
  na_gene <- apply(orig, 1, function(v) any(!is.finite(v)))
  gene_status[na_gene] <- "na_values"
  var_before <- rep(NA_real_, g)
  names(var_before) <- genes
  for (i in seq_len(g)) {
    if (!na_gene[i]) var_before[i] <- stats::var(orig[i, ])
  }
  zero_var <- !na_gene & is.finite(var_before) & var_before <= 1e-12
  gene_status[zero_var] <- "zero_variance"
  if (length(zero_counts_genes)) {
    zc <- intersect(zero_counts_genes, genes)
    gene_status[zc] <- "zero_counts"
  }
  active <- gene_status == "ok"

  round_stats <- list()
  association_weight_used <- matrix(0, nrow = g, ncol = ncol(factor_matrix),
                                    dimnames = dimnames(assoc_before))
  for (r in seq_len(as.integer(cfg$rounds))) {
    decay <- cfg$weight_decay^(r - 1L)
    for (f in colnames(factor_matrix)) {
      x <- factor_matrix[, f]
      if (any(!is.finite(x))) {
        stop("factor column '", f, "' contains non-finite values")
      }
      wsum <- sum(w)
      xmean <- sum(w * x) / wsum
      xc <- x - xmean
      denom <- sum(w * xc * xc)
      if (!is.finite(denom) || denom <= 0) next
      assoc_f <- uv_assoc_matrix(current, factor_matrix[, f, drop = FALSE],
                                 w, cfg$association_metric)[, 1]
      gw <- if (identical(cfg$gene_weighting, "uniform")) {
        rep(1, g)
      } else {
        a <- abs(assoc_f)
        a[!is.finite(a)] <- 0
        t <- cfg$min_abs_association
        s <- cfg$association_saturation %||% 0.6
        if (s <= t) {
          rep(0, g)
        } else {
          pmin(1, pmax(0, (a - t) / (s - t)))
        }
      }
      gw[!is.finite(gw)] <- 0
      if (r == 1L) {
        association_weight_used[, f] <- gw
      }
      for (i in which(active)) {
        y <- current[i, ]
        if (any(!is.finite(y))) next
        ymean <- sum(w * y) / wsum
        yc <- y - ymean
        beta <- sum(w * xc * yc) / denom
        if (!is.finite(beta)) next
        delta_step <- decay * gw[i] * beta * xc
        proposed_total <- total_delta[i, ] + delta_step
        clamped <- uv_clamp_correction_vector(
          proposed_total, orig[i, ], working_scale, cfg$max_correction_ratio
        )
        actual_delta <- clamped$delta
        if (any(clamped$clipped)) {
          clipped_values[i] <- clipped_values[i] + sum(clamped$clipped)
        }
        total_delta[i, ] <- actual_delta
        current[i, ] <- orig[i, ] - actual_delta
      }
      round_stats[[length(round_stats) + 1L]] <- list(
        round = as.integer(r), factor = f, decay = as.numeric(decay),
        n_active = as.integer(sum(active)),
        mean_gene_weight = if (length(which(active))) mean(gw[active]) else 0
      )
    }
  }

  # Revert-if-worse guard on final matrix.
  reverted <- rep(FALSE, g)
  revert_reason <- rep("", g)
  if (isTRUE(cfg$revert_if_worse)) {
    guard <- uv_eval_revert_guard(orig, current, factor_matrix, w, cfg)
    guard_revert <- guard$revert
    guard_revert[!active] <- FALSE
    for (i in which(guard_revert)) {
      current[i, ] <- orig[i, ]
      total_delta[i, ] <- 0
      reverted[i] <- TRUE
      revert_reason[i] <- guard$reason[i]
      gene_status[i] <- "reverted"
    }
  }
  assoc_after <- uv_assoc_matrix(current, factor_matrix, w, cfg$association_metric)

  # Per-gene statistics.
  max_abs_assoc <- function(m) {
    if (!ncol(m)) return(rep(NA_real_, nrow(m)))
    apply(abs(m), 1, function(v) {
      v <- v[is.finite(v)]
      if (length(v)) max(v) else NA_real_
    })
  }
  max_assoc_before <- max_abs_assoc(assoc_before)
  max_assoc_after <- max_abs_assoc(assoc_after)
  mean_fun <- function(mat, i) {
    v <- mat[i, ]
    if (any(!is.finite(v))) return(NA_real_)
    mean(v)
  }
  var_fun <- function(mat, i) {
    v <- mat[i, ]
    if (any(!is.finite(v))) return(NA_real_)
    stats::var(v)
  }
  max_corr <- apply(abs(total_delta), 1, function(v) {
    v <- v[is.finite(v)]
    if (length(v)) max(v) else NA_real_
  })
  l2_corr <- apply(total_delta, 1, function(v) {
    if (any(!is.finite(v))) return(NA_real_)
    sqrt(sum(v * v))
  })
  warnings_col <- rep("", g)
  warnings_col[gene_status == "na_values"] <- "non-finite input values; gene left uncorrected"
  warnings_col[gene_status == "zero_variance"] <- "zero-variance gene; left uncorrected"
  warnings_col[gene_status == "zero_counts"] <- "all-zero counts gene; left uncorrected"
  warnings_col[gene_status == "reverted"] <- paste0("reverted_if_worse: ", revert_reason)
  clipped_gene <- clipped_values > 0
  warnings_col[clipped_gene & !nzchar(warnings_col)] <- "correction ratio clipped"

  # Genes not corrected because association was below threshold (association mode).
  below_threshold <- rep(FALSE, g)
  if (identical(cfg$gene_weighting, "association") && ncol(factor_matrix)) {
    max_w <- apply(association_weight_used, 1, function(v) {
      v <- v[is.finite(v)]
      if (length(v)) max(v) else 0
    })
    below_threshold <- gene_status == "ok" & max_w <= 0 &
      (!is.finite(max_corr) | max_corr <= 1e-12)
    below_threshold[is.na(below_threshold)] <- FALSE
    gene_status[below_threshold] <- "below_association_threshold"
    warnings_col[below_threshold] <- "association below min_abs_association; left uncorrected"
  }

  gene_stats <- data.frame(
    gene_id = genes,
    status = gene_status,
    n_samples = as.integer(n),
    mean_before = vapply(seq_len(g), function(i) mean_fun(orig, i), numeric(1)),
    mean_after = vapply(seq_len(g), function(i) mean_fun(current, i), numeric(1)),
    variance_before = vapply(seq_len(g), function(i) var_fun(orig, i), numeric(1)),
    variance_after = vapply(seq_len(g), function(i) var_fun(current, i), numeric(1)),
    max_abs_association_before = max_assoc_before,
    max_abs_association_after = max_assoc_after,
    max_abs_correction = max_corr,
    l2_correction = l2_corr,
    clipped_values = as.integer(clipped_values),
    clipped_gene = clipped_gene,
    reverted = reverted,
    revert_reason = revert_reason,
    below_association_threshold = below_threshold,
    warning = warnings_col,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  list(
    expr = current,
    total_correction = total_delta,
    gene_stats = gene_stats,
    associations_before = assoc_before,
    associations_after = assoc_after,
    association_weights = association_weight_used,
    clipped_count = sum(clipped_values),
    clipped_genes = sum(clipped_gene),
    revert_count = sum(reverted),
    reverted_genes = genes[reverted],
    round_stats = round_stats,
    working_scale = working_scale
  )
}

# ---------------------------------------------------------------------------
# Before/after PCA and MDS summaries
# ---------------------------------------------------------------------------
uv_dimension_tables <- function(expr_before, expr_after) {
  pca_rows <- list()
  pca_sample_rows <- list()
  mds_rows <- list()
  summary_rows <- list()
  datasets <- list(before = expr_before, after = expr_after)
  for (ds in names(datasets)) {
    mat <- datasets[[ds]]
    if (is.null(mat) || !nrow(mat) || !ncol(mat)) next
    keep <- apply(mat, 1, function(v) all(is.finite(v)) && stats::var(v) > 0)
    mat_keep <- mat[keep, , drop = FALSE]
    n_samples <- ncol(mat_keep)
    n_genes <- nrow(mat_keep)
    if (n_samples < 2L || n_genes < 2L) {
      summary_rows[[length(summary_rows) + 1L]] <- list(
        dataset = ds, approach = "pca", n_samples = n_samples,
        n_genes = n_genes, dim1_prop = NA_real_, dim2_prop = NA_real_,
        cum2_prop = NA_real_, note = "insufficient samples or variable genes"
      )
      next
    }
    x <- t(mat_keep)  # samples x genes
    xc <- scale(x, center = TRUE, scale = FALSE)
    pc <- tryCatch(stats::prcomp(xc, center = FALSE, scale. = FALSE),
                   error = function(e) NULL)
    if (!is.null(pc)) {
      vars <- pc$sdev^2
      props <- vars / sum(vars)
      cum <- cumsum(props)
      for (k in seq_along(vars)) {
        pca_rows[[length(pca_rows) + 1L]] <- list(
          dataset = ds, component = as.integer(k),
          variance = as.numeric(vars[k]),
          variance_proportion = as.numeric(props[k]),
          cumulative_proportion = as.numeric(cum[k])
        )
      }
      n_show <- min(5L, ncol(pc$x))
      for (k in seq_len(n_show)) {
        for (j in seq_len(nrow(pc$x))) {
          pca_sample_rows[[length(pca_sample_rows) + 1L]] <- list(
            dataset = ds, sample = rownames(xc)[j],
            component = as.integer(k), value = as.numeric(pc$x[j, k])
          )
        }
      }
      sum_row <- list(
        dataset = ds, approach = "pca", n_samples = as.integer(n_samples),
        n_genes = as.integer(n_genes),
        dim1_prop = as.numeric(props[1]),
        dim2_prop = if (length(props) >= 2L) as.numeric(props[2]) else NA_real_,
        cum2_prop = if (length(props) >= 2L) as.numeric(cum[2]) else as.numeric(cum[1]),
        note = ""
      )
      summary_rows[[length(summary_rows) + 1L]] <- sum_row
    }
    d <- stats::dist(xc)
    mds <- tryCatch(stats::cmdscale(d, k = 2L, eig = TRUE),
                    error = function(e) NULL)
    if (!is.null(mds) && is.matrix(mds$points) && nrow(mds$points) == n_samples) {
      pts <- mds$points
      m1 <- if (ncol(pts) >= 1L) pts[, 1] else rep(NA_real_, n_samples)
      m2 <- if (ncol(pts) >= 2L) pts[, 2] else rep(NA_real_, n_samples)
      for (j in seq_len(n_samples)) {
        mds_rows[[length(mds_rows) + 1L]] <- list(
          dataset = ds, sample = rownames(xc)[j],
          MDS1 = as.numeric(m1[j]), MDS2 = as.numeric(m2[j])
        )
      }
      eig <- mds$eig
      pos <- eig[is.finite(eig) & eig > 0]
      total <- if (length(pos)) sum(pos) else NA_real_
      summary_rows[[length(summary_rows) + 1L]] <- list(
        dataset = ds, approach = "mds", n_samples = as.integer(n_samples),
        n_genes = as.integer(n_genes),
        dim1_prop = if (is.finite(total) && length(pos) >= 1L) pos[1] / total else NA_real_,
        dim2_prop = if (is.finite(total) && length(pos) >= 2L) pos[2] / total else NA_real_,
        cum2_prop = if (is.finite(total) && length(pos) >= 2L) (pos[1] + pos[2]) / total else NA_real_,
        note = "classical MDS on Euclidean distances of centered sample profiles"
      )
    }
  }
  bind_rows <- function(rows, empty_cols) {
    if (!length(rows)) {
      return(as.data.frame(setNames(
        lapply(empty_cols, function(x) character()), names(empty_cols)
      ), stringsAsFactors = FALSE, check.names = FALSE))
    }
    do.call(rbind, lapply(rows, function(x) as.data.frame(x, stringsAsFactors = FALSE)))
  }
  list(
    pca = bind_rows(pca_rows, list(dataset = "", component = "", variance = "",
                                   variance_proportion = "", cumulative_proportion = "")),
    pca_samples = bind_rows(pca_sample_rows,
                            list(dataset = "", sample = "", component = "", value = "")),
    mds = bind_rows(mds_rows, list(dataset = "", sample = "", MDS1 = "", MDS2 = "")),
    summary = bind_rows(summary_rows,
                        list(dataset = "", approach = "", n_samples = "", n_genes = "",
                             dim1_prop = "", dim2_prop = "", cum2_prop = "", note = ""))
  )
}

# ---------------------------------------------------------------------------
# Optional corrected DE branch (variant: uvf; isolated exploratory/adjusted)
# ---------------------------------------------------------------------------
uv_empty_de_genes <- function() {
  data.frame(
    variant = character(), adjusted_label = character(), exploratory = logical(),
    gene_id = character(), log2FC = numeric(), t = numeric(), pvalue = numeric(),
    padj = numeric(), significant = logical(), method = character(),
    status = character(), note = character(),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

uv_empty_de_summary <- function() {
  data.frame(
    variant = character(), adjusted_label = character(), exploratory = logical(),
    method = character(), status = character(), status_detail = character(),
    group_column = character(), numerator = character(), denominator = character(),
    contrast = character(), covariates = character(), n_samples = integer(),
    n_genes = integer(), n_tested = integer(), n_significant = integer(),
    padj_threshold = numeric(), lfc_threshold = numeric(),
    package_version = character(), canonical_de_modified = logical(), note = character(),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

uv_fit_corrected_de <- function(corrected_logcpm, samples_df, sample_ids,
                                de_cfg, label_default = "uvf_adjusted") {
  if (!isTRUE(de_cfg$enabled)) {
    return(list(enabled = FALSE, status = "skipped",
                status_detail = "corrected_de disabled (opt-in; canonical DE untouched)",
                genes = NULL, summary = NULL, package_version = NULL,
                design_info = NULL))
  }
  fail <- function(status, detail, genes = uv_empty_de_genes(),
                   summary_row = NULL, pkg = NULL, design_info = NULL) {
    if (is.null(summary_row)) {
      summary_row <- data.frame(
        variant = "uvf", adjusted_label = de_cfg$label %||% label_default,
        exploratory = TRUE, method = de_cfg$method %||% "ols",
        status = status, status_detail = detail,
        group_column = de_cfg$group_column %||% "",
        numerator = de_cfg$numerator %||% "",
        denominator = de_cfg$denominator %||% "",
        contrast = paste0(de_cfg$group_column %||% "?", ":",
                          de_cfg$numerator %||% "?", "_vs_",
                          de_cfg$denominator %||% "?"),
        covariates = paste(as.character(de_cfg$covariates %||% character()), collapse = ","),
        n_samples = length(sample_ids),
        n_genes = nrow(corrected_logcpm),
        n_tested = 0L, n_significant = 0L,
        padj_threshold = as.numeric(de_cfg$padj_threshold %||% 0.05),
        lfc_threshold = as.numeric(de_cfg$lfc_threshold %||% 1.0),
        package_version = pkg %||% "",
        canonical_de_modified = FALSE,
        note = paste(
          "Exploratory/adjusted UVF corrected branch (variant: uvf);",
          "canonical DE results are never overwritten or modified."
        ),
        stringsAsFactors = FALSE, check.names = FALSE
      )
    }
    list(enabled = TRUE, status = status, status_detail = detail,
         genes = genes, summary = summary_row, package_version = pkg,
         design_info = design_info)
  }

  group_col <- de_cfg$group_column
  numerator <- de_cfg$numerator
  denominator <- de_cfg$denominator
  if (is.null(group_col) || is.null(numerator) || is.null(denominator)) {
    return(fail("invalid_config", "corrected_de requires group_column, numerator and denominator"))
  }
  if (!all(sample_ids %in% samples_df[["Sample names"]])) {
    return(fail("sample_alignment_error",
                "corrected DE samples are missing from the samples table"))
  }
  meta <- samples_df[match(sample_ids, samples_df[["Sample names"]]), , drop = FALSE]
  rownames(meta) <- sample_ids
  if (!(group_col %in% colnames(meta))) {
    return(fail("missing_group_column",
                sprintf("group_column '%s' not found in samples table", group_col)))
  }
  group_raw <- uv_normalize_missing(as.character(meta[[group_col]]))
  if (any(is.na(group_raw))) {
    return(fail("missing_group_values",
                sprintf("group_column '%s' contains missing/empty values", group_col)))
  }
  levels_obs <- sort(unique(group_raw))
  if (!(numerator %in% levels_obs) || !(denominator %in% levels_obs)) {
    return(fail("invalid_contrast_levels", sprintf(
      "numerator '%s' / denominator '%s' not both present in group '%s' (levels: %s)",
      numerator, denominator, group_col, paste(levels_obs, collapse = ", ")
    )))
  }
  if (identical(numerator, denominator)) {
    return(fail("invalid_contrast_levels", "numerator and denominator must differ"))
  }
  group_levels <- c(denominator, setdiff(levels_obs, denominator))
  group_fac <- factor(group_raw, levels = group_levels)
  model_df <- data.frame(group = group_fac, stringsAsFactors = FALSE,
                         check.names = FALSE)
  cov_names <- as.character(de_cfg$covariates %||% character())
  for (cov in cov_names) {
    if (!(cov %in% colnames(meta))) {
      return(fail("missing_covariate",
                  sprintf("covariate '%s' not found in samples table", cov)))
    }
    if (identical(cov, group_col)) {
      return(fail("invalid_config", "covariates must not include group_column"))
    }
    vals <- uv_normalize_missing(as.character(meta[[cov]]))
    if (any(is.na(vals))) {
      return(fail("missing_covariate_values",
                  sprintf("covariate '%s' contains missing/empty values", cov)))
    }
    parsed <- vapply(vals, uv_parse_finite, numeric(1))
    if (all(is.finite(parsed))) {
      model_df[[cov]] <- as.numeric(parsed)
    } else {
      model_df[[cov]] <- factor(vals)
    }
  }
  formula_txt <- paste("~ group",
                       if (length(cov_names)) paste("+", paste(sprintf("`%s`", cov_names), collapse = " + ")) else "")
  design <- tryCatch(
    stats::model.matrix(stats::as.formula(formula_txt), data = model_df),
    error = function(e) e
  )
  if (inherits(design, "error")) {
    return(fail("design_error", sprintf("cannot build corrected DE design: %s",
                                        conditionMessage(design))))
  }
  if (!nrow(design) || ncol(design) < 2L) {
    return(fail("rank_deficient", "corrected DE design has no estimable group contrast"))
  }
  info <- design_matrix_info(design)
  if (isTRUE(info$rank_deficient)) {
    return(fail("rank_deficient", sprintf(
      "corrected DE design is rank-deficient (rank=%d, columns=%d, aliased=%s)",
      info$design_rank, info$design_columns,
      paste(info$aliased_columns, collapse = ",")
    ), design_info = info))
  }
  residual_df <- info$residual_df
  if (!is.finite(residual_df) || residual_df < 1L) {
    return(fail("insufficient_residual_df", sprintf(
      "corrected DE residual df=%s < 1", uv_format_number(residual_df)
    ), design_info = info))
  }
  # Contrast vector: numerator row - denominator row with covariates held fixed.
  tmpl <- model_df[1, , drop = FALSE]
  tmpl_num <- tmpl
  tmpl_den <- tmpl
  tmpl_num$group <- factor(numerator, levels = group_levels)
  tmpl_den$group <- factor(denominator, levels = group_levels)
  x2 <- tryCatch(
    stats::model.matrix(stats::as.formula(formula_txt),
                        data = rbind(tmpl_num, tmpl_den)),
    error = function(e) NULL
  )
  if (is.null(x2) || !all(colnames(design) %in% colnames(x2))) {
    return(fail("invalid_contrast", "cannot align contrast rows to design columns",
                design_info = info))
  }
  cvec <- as.numeric(x2[1, colnames(design), drop = FALSE] -
                       x2[2, colnames(design), drop = FALSE])
  names(cvec) <- colnames(design)
  if (all(abs(cvec) < 1e-12)) {
    return(fail("invalid_contrast", "contrast vector is zero", design_info = info))
  }
  if (!design_effect_estimable(design, cvec)) {
    return(fail("non_estimable_contrast",
                "group contrast is not estimable in the corrected DE design",
                design_info = info))
  }

  method <- de_cfg$method %||% "ols"
  label <- de_cfg$label %||% label_default
  padj_threshold <- as.numeric(de_cfg$padj_threshold %||% 0.05)
  lfc_threshold <- as.numeric(de_cfg$lfc_threshold %||% 1.0)
  genes_all <- rownames(corrected_logcpm)

  if (identical(method, "limma")) {
    if (!requireNamespace("limma", quietly = TRUE)) {
      return(fail(
        "unavailable_package",
        paste(
          "R package 'limma' is not installed for method='limma';",
          "corrected DE branch not produced (no silent fallback to OLS)"
        ),
        design_info = info
      ))
    }
    fit <- tryCatch({
      fit0 <- limma::lmFit(corrected_logcpm, design)
      cmat <- matrix(as.numeric(cvec), ncol = 1L,
                     dimnames = list(names(cvec), "uvf_contrast"))
      fit1 <- limma::contrasts.fit(fit0, cmat)
      limma::eBayes(fit1)
    }, error = function(e) e)
    if (inherits(fit, "error")) {
      return(fail("fit_error", sprintf("limma fit failed: %s",
                                       conditionMessage(fit)), design_info = info))
    }
    est <- as.numeric(fit$coefficients[, 1])
    tstat <- as.numeric(fit$t[, 1])
    pval <- as.numeric(fit$p.value[, 1])
    pkg <- as.character(utils::packageVersion("limma"))
  } else if (identical(method, "ols")) {
    y <- t(corrected_logcpm)  # samples x genes
    fit <- tryCatch(stats::lm.fit(design, y), error = function(e) e)
    if (inherits(fit, "error")) {
      return(fail("fit_error", sprintf("OLS fit failed: %s",
                                       conditionMessage(fit)), design_info = info))
    }
    beta <- fit$coefficients  # p x genes
    est <- as.numeric(crossprod(cvec, beta))
    residuals <- fit$residuals  # samples x genes
    rss <- colSums(residuals * residuals)
    sigma2 <- rss / residual_df
    xtxinv <- tryCatch(chol2inv(qr.R(qr(design))), error = function(e) NULL)
    if (is.null(xtxinv)) {
      return(fail("fit_error", "cannot invert corrected DE design cross-product",
                  design_info = info))
    }
    var_est <- sigma2 * as.numeric(t(cvec) %*% xtxinv %*% cvec)
    se <- sqrt(pmax(var_est, 0))
    tstat <- ifelse(is.finite(se) & se > 0, est / se, NA_real_)
    pval <- ifelse(is.finite(tstat), 2 * stats::pt(-abs(tstat), df = residual_df),
                   NA_real_)
    pkg <- paste0("R ", getRversion())
  } else {
    return(fail("invalid_method", sprintf("unsupported corrected DE method: %s", method)))
  }
  padj <- stats::p.adjust(pval, method = "BH")
  significant <- is.finite(padj) & padj <= padj_threshold &
    abs(est) >= lfc_threshold
  gene_status <- ifelse(is.finite(est) & is.finite(pval), "ok", "fit_error")
  note <- rep("", length(genes_all))
  note[!is.finite(pval)] <- "non-finite test statistic/p-value (e.g. zero residual variance)"
  genes_df <- data.frame(
    variant = rep("uvf", length(genes_all)),
    adjusted_label = rep(label, length(genes_all)),
    exploratory = rep(TRUE, length(genes_all)),
    gene_id = genes_all,
    log2FC = est,
    t = tstat,
    pvalue = pval,
    padj = padj,
    significant = significant,
    method = rep(method, length(genes_all)),
    status = gene_status,
    note = note,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  summary_row <- data.frame(
    variant = "uvf",
    adjusted_label = label,
    exploratory = TRUE,
    method = method,
    status = "ok",
    status_detail = sprintf(
      "exploratory/adjusted corrected branch (variant: uvf); OLS/limma on corrected log-CPM; %s",
      if (identical(method, "limma")) "limma eBayes" else "base R OLS t-test"
    ),
    group_column = group_col,
    numerator = numerator,
    denominator = denominator,
    contrast = paste0(group_col, ":", numerator, "_vs_", denominator),
    covariates = paste(cov_names, collapse = ","),
    n_samples = as.integer(length(sample_ids)),
    n_genes = as.integer(length(genes_all)),
    n_tested = as.integer(sum(is.finite(pval))),
    n_significant = as.integer(sum(significant)),
    padj_threshold = padj_threshold,
    lfc_threshold = lfc_threshold,
    package_version = pkg %||% "",
    canonical_de_modified = FALSE,
    note = paste(
      "Isolated exploratory/adjusted UVF corrected branch (variant: uvf);",
      "not canonical DE and never written into models/<slug>/modern_de/."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  list(enabled = TRUE, status = "ok",
       status_detail = summary_row$status_detail[1],
       genes = genes_df, summary = summary_row,
       package_version = pkg, design_info = info)
}

# ---------------------------------------------------------------------------
# Sample-level association diagnostics (factor-factor and factor-metadata)
# ---------------------------------------------------------------------------
uv_sample_associations <- function(factor_matrix, sample_weights, samples_df,
                                   sample_ids, cfg) {
  rows <- list()
  factors <- colnames(factor_matrix)
  metric <- cfg$association_metric
  if (length(factors) >= 2L) {
    for (i in seq_len(length(factors) - 1L)) {
      for (j in seq.int(i + 1L, length(factors))) {
        f1 <- factors[i]
        f2 <- factors[j]
        est <- uv_weighted_cor(factor_matrix[, f1], factor_matrix[, f2],
                               sample_weights, metric)
        rows[[length(rows) + 1L]] <- list(
          association_type = "factor_factor",
          factor = f1,
          other = f2,
          method = metric,
          estimate = est,
          n = length(sample_ids),
          flagged = is.finite(est) && abs(est) >= cfg$confounding_threshold,
          note = if (is.finite(est) && abs(est) >= cfg$confounding_threshold) {
            "collinear/strongly associated factors; sequential correction may over-correct shared variance"
          } else ""
        )
      }
    }
  }
  meta <- samples_df[match(sample_ids, samples_df[["Sample names"]]), , drop = FALSE]
  meta_cols <- setdiff(colnames(meta), "Sample names")
  for (f in factors) {
    for (col in meta_cols) {
      vals_raw <- uv_normalize_missing(as.character(meta[[col]]))
      if (all(is.na(vals_raw))) next
      present <- !is.na(vals_raw)
      if (sum(present) < 3L) next
      parsed <- vapply(uv_normalize_missing(vals_raw[present]), uv_parse_finite,
                       numeric(1))
      fvals <- factor_matrix[present, f]
      if (all(is.finite(parsed))) {
        est <- uv_weighted_cor(fvals, parsed, sample_weights[present], metric)
        method <- metric
      } else {
        # correlation ratio eta^2 for numeric factor vs categorical metadata
        groups <- vals_raw[present]
        uniq <- unique(groups)
        if (length(uniq) < 2L || length(unique(fvals)) < 2L) {
          est <- NA_real_
        } else {
          grand <- mean(fvals)
          ss_total <- sum((fvals - grand)^2)
          ss_between <- sum(vapply(uniq, function(g) {
            grp <- fvals[groups == g]
            length(grp) * (mean(grp) - grand)^2
          }, numeric(1)))
          est <- if (ss_total > 0) sqrt(max(0, min(1, ss_between / ss_total))) else NA_real_
        }
        method <- "eta_squared_sqrt"
      }
      rows[[length(rows) + 1L]] <- list(
        association_type = "factor_metadata",
        factor = f,
        other = col,
        method = method,
        estimate = est,
        n = sum(present),
        flagged = is.finite(est) && abs(est) >= cfg$confounding_threshold,
        note = if (is.finite(est) && abs(est) >= cfg$confounding_threshold) {
          "factor strongly associated with sample metadata; check confounding with biological design before using corrected branch"
        } else ""
      )
    }
  }
  if (!length(rows)) {
    return(data.frame(
      association_type = character(), factor = character(), other = character(),
      method = character(), estimate = numeric(), n = integer(),
      flagged = logical(), note = character(),
      stringsAsFactors = FALSE, check.names = FALSE
    ))
  }
  do.call(rbind, lapply(rows, function(x) {
    data.frame(
      association_type = x$association_type, factor = x$factor,
      other = x$other, method = x$method, estimate = x$estimate,
      n = x$n, flagged = x$flagged, note = x$note,
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }))
}

uv_methods_table <- function(cfg, working_scale, weight_col, sample_col,
                             pseudo_summary) {
  data.frame(
    section = c(
      "assumption", "assumption", "expression_input", "pre_transform",
      "pseudo_count", "association", "weighting", "correction",
      "max_correction_ratio", "revert_if_worse", "zero_na_genes",
      "corrected_de", "isolation", "limitations", "limitations", "batch_sensitivity"
    ),
    item = c(
      "unwanted_factors", "sample_alignment", "counts", "working_scale",
      "pseudo_count_policy", "association_metric", "gene_and_sample_weights",
      "algorithm", "max_correction_ratio", "revert_guard", "zero_na_policy",
      "corrected_de_branch", "canonical_outputs", "confounding",
      "over_correction", "relationship_to_batch_sensitivity"
    ),
    value = c(
      sprintf("Configured factor columns: %s (order = correction order)",
              paste(uv_as_vec(cfg$factor_columns), collapse = ", ")),
      "Exact sample ID match with samples table; missing/extra/duplicate samples are errors",
      "Validated raw counts via count_io.R (fractional policy/merge rules preserved; counts never modified)",
      sprintf("working_scale=%s; log2_pre_transform=%s", working_scale, cfg$log2_pre_transform),
      sprintf("resolved policy=%s (%s)", pseudo_summary$policy %||% "none",
              pseudo_summary$value %||% pseudo_summary$reason %||% ""),
      cfg$association_metric,
      sprintf("gene_weighting=%s (soft threshold min_abs_association=%s, saturation=%s); sample_weighting=%s (weight_column=%s); sample_column=%s",
              cfg$gene_weighting, cfg$min_abs_association,
              cfg$association_saturation %||% 0.6, cfg$sample_weighting,
              weight_col %||% "none", sample_col %||% "none"),
      sprintf("Weighted sequential least squares per gene/factor; rounds=%d; weight_decay=%s; deterministic (no RNG)",
              cfg$rounds, cfg$weight_decay),
      sprintf("Per-element total correction bounded by max_correction_ratio=%s (fold-change ratio)", cfg$max_correction_ratio),
      sprintf("revert_if_worse=%s (variance or maximum absolute association increased -> restore gene)",
              cfg$revert_if_worse),
      "Zero-count/zero-variance/NA genes left uncorrected with explicit status; never imputed",
      sprintf("enabled=%s method=%s label=%s (variant: uvf, exploratory/adjusted, isolated files)",
              cfg$corrected_de$enabled, cfg$corrected_de$method, cfg$corrected_de$label),
      "Raw counts, CPM/log-CPM canonical files, models/<slug>/modern_de and default DE outputs are never modified",
      "Factors may correlate with biological design; factor-vs-metadata and factor-factor associations are reported as warnings and must be reviewed before using corrected values",
      "Correction shrinks factor-associated variation which can remove real biological signal; prefer known technical factors, inspect before/after diagnostics and P-y, and never treat the corrected branch as validated truth",
      "batch_sensitivity diagnoses/compares designs without modifying data; unwanted_variation is a separate opt-in branch that proposes corrected log-CPM/CPM and optional corrected DE (variant: uvf) in its own results/ folder; use both side by side"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

# ---------------------------------------------------------------------------
# Self-contained offline HTML report
# ---------------------------------------------------------------------------
uv_html_table <- function(df, caption, max_rows = NULL) {
  if (is.null(df) || !is.data.frame(df) || !nrow(df)) {
    return(sprintf("<p><em>%s: no rows.</em></p>", uv_html_escape(caption)))
  }
  shown <- df
  truncated <- FALSE
  if (!is.null(max_rows) && nrow(shown) > max_rows) {
    shown <- shown[seq_len(max_rows), , drop = FALSE]
    truncated <- TRUE
  }
  header <- paste0("<tr>", paste(sprintf("<th>%s</th>", uv_html_escape(colnames(shown))),
                                 collapse = ""), "</tr>")
  body_rows <- vapply(seq_len(nrow(shown)), function(i) {
    cells <- vapply(shown, function(col) {
      v <- col[i]
      s <- if (is.na(v)) "NA" else if (is.logical(v)) tolower(as.character(v)) else as.character(v)
      sprintf("<td>%s</td>", uv_html_escape(s))
    }, character(1))
    paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }, character(1))
  paste0(
    "<h3>", uv_html_escape(caption), "</h3>",
    if (truncated) sprintf("<p><em>Showing first %d of %d rows (full table in TSV).</em></p>",
                           nrow(shown), nrow(df)) else "",
    "<table><thead>", header, "</thead><tbody>",
    paste(body_rows, collapse = ""), "</tbody></table>"
  )
}

uv_render_html <- function(cfg, status, status_detail, factors_info,
                           factor_summary_df, sample_assoc_df, assoc_df,
                           gene_stats, dim_tables, corrected_de_summary,
                           warnings_list, candidate_counts, meta) {
  css <- paste(
    "body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;margin:24px;color:#1f2933;background:#fff;}",
    "h1,h2,h3{color:#102a43;}",
    "table{border-collapse:collapse;margin:12px 0 24px 0;font-size:12px;}",
    "th,td{border:1px solid #d9e2ec;padding:4px 8px;text-align:left;vertical-align:top;}",
    "th{background:#f0f4f8;}",
    "code{background:#f0f4f8;padding:1px 4px;border-radius:3px;}",
    ".note{background:#fffbea;border:1px solid #f0b429;padding:8px 12px;margin:12px 0;}"
  )
  parts <- c(
    "<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\">",
    "<title>Unwanted-variation factor correction report</title>",
    sprintf("<style>%s</style></head><body>", css),
    "<h1>Unwanted-variation factor (UVF) correction report</h1>",
    sprintf("<p><strong>Status:</strong> <code>%s</code> &mdash; %s</p>",
            uv_html_escape(status), uv_html_escape(status_detail)),
    "<div class=\"note\"><strong>Isolated exploratory branch.</strong> ",
    "Canonical raw counts, normalized expression and default DE outputs are ",
    "never modified. Corrected CPM/log-CPM and optional corrected DE ",
    "(<code>variant: uvf</code>, exploratory/adjusted) live only under ",
    "<code>results/unwanted_variation/</code>. Review confounding and ",
    "over-correction risks before using corrected values.</div>",
    sprintf("<p>Factors file: <code>%s</code> (SHA-256: <code>%s</code>)</p>",
            uv_html_escape(meta$factors_file_rel %||% ""),
            uv_html_escape(meta$factors_file_sha256 %||% "NA")),
    sprintf(paste0(
      "<p>Algorithm: <code>%s</code> version <code>%s</code>; working scale ",
      "<code>%s</code>; metric <code>%s</code>; rounds=%s; weight_decay=%s; ",
      "max_correction_ratio=%s; revert_if_worse=%s; seed: none (deterministic).</p>"
    ), uv_html_escape(meta$algorithm_name), uv_html_escape(meta$algorithm_version),
    uv_html_escape(meta$working_scale), uv_html_escape(cfg$association_metric),
    uv_html_escape(cfg$rounds), uv_html_escape(cfg$weight_decay),
    uv_html_escape(cfg$max_correction_ratio), uv_html_escape(cfg$revert_if_worse)),
    sprintf(paste0(
      "<p>Samples: %d aligned (%d table rows; factor rows=%d); genes: %d; ",
      "clipped values=%d; reverted genes=%d; warnings=%d.</p>"
    ), as.integer(meta$n_samples), as.integer(meta$n_samples_table),
    as.integer(factors_info$n_rows), as.integer(meta$n_genes),
    as.integer(candidate_counts$clipped_count %||% 0L),
    as.integer(candidate_counts$revert_count %||% 0L),
    length(warnings_list)),
    uv_html_table(factor_summary_df, "Factor columns and status"),
    uv_html_table(sample_assoc_df, "Sample-level factor associations / confounding diagnostics", 100),
    uv_html_table(dim_tables$summary, "Before/after PCA and MDS dimensionality summary"),
    uv_html_table(gene_stats, "Per-gene correction statistics (preview; full TSV has all genes)", 100)
  )
  if (!is.null(corrected_de_summary)) {
    parts <- c(parts,
               "<h2>Optional corrected DE branch (variant: uvf)</h2>",
               uv_html_table(corrected_de_summary, "Corrected DE summary"))
  }
  if (length(warnings_list)) {
    warn_df <- do.call(rbind, lapply(warnings_list, function(w) {
      data.frame(
        code = if (!is.null(w$code)) as.character(w$code) else "",
        severity = if (!is.null(w$severity)) as.character(w$severity) else "warning",
        message = if (!is.null(w$message)) as.character(w$message) else "",
        stringsAsFactors = FALSE, check.names = FALSE
      )
    }))
    parts <- c(parts, uv_html_table(warn_df, "Warnings and explicit guards"))
  } else {
    parts <- c(parts, "<p><em>No warnings recorded.</em></p>")
  }
  parts <- c(parts,
             "<h2>Interpretation and limitations</h2>",
             "<ul>",
             "<li>Correction removes variance associated with the configured technical factors; factors correlated with the biological design can remove real biological signal (confounding).</li>",
             "<li>Per-gene weights are soft-thresholded by association magnitude; unrelated factors induce minimal change by design, but small residual changes can remain.</li>",
             "<li>The maximum correction ratio caps extreme corrections; clipped entries and revert-if-worse genes are listed explicitly.</li>",
             "<li>Use <code>batch_sensitivity</code> for side-by-side design sensitivity without modifying data; this step only provides an isolated exploratory corrected branch.</li>",
             "<li>Corrected DE (when enabled) is exploratory/adjusted and must never replace canonical model outputs.</li>",
             "</ul>",
             "</body></html>")
  paste(parts, collapse = "\n")
}
