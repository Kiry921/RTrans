# Explicit batch-effect modelling and sensitivity analysis helpers (issue #45).
#
# Scientific scope
# ----------------
# * Opt-in, metadata-driven sensitivity workflow for an explicit tested effect
#   (categorical factor, numerator vs denominator).  Known batch/technical
#   covariates are declared in `batch_sensitivity.batch_columns`; optional
#   surrogate-variable estimation is guarded and requires explicit opt-in.
# * Counts and expression values are NEVER modified or batch-corrected: the
#   expression scale is log2(CPM + 1) computed from validated raw counts
#   (count_io.R), and known batch columns / estimated surrogate factors are
#   added as design covariates only in adjusted models.  Raw counts,
#   normalized expression and the samples table are preserved untouched.
# * Side-by-side sensitivity: the same complete samples are fitted with OLS
#   per gene under an unadjusted baseline (~ effect) and adjusted models
#   (~ effect + batch), (~ effect + surrogates) and
#   (~ effect + batch + surrogates).  Effect estimates, nominal p-values,
#   BH-adjusted q-values, significant-gene sets and LFC concordance are
#   compared against the unadjusted baseline.  No adjustment is selected
#   automatically and no adjusted model is declared "the corrected truth".
# * Confounding diagnostics between each known batch column and the tested
#   effect (Cramer's V for categorical-categorical, correlation ratio eta^2 for
#   numeric batch) are reported; complete confounding makes the combined
#   effect + batch design rank-deficient and the effect non-estimable - this
#   is flagged explicitly and never hidden or silently replaced.
# * Surrogate-variable estimation (residual_svd deterministic base-R SVD of
#   reduced-model residuals, or optional sva::svaseq via the `sva` package)
#   is guarded: minimum complete samples, missingness fraction threshold,
#   residual degrees of freedom, full-rank reduced/full designs, confounded
#   design guard, requested-number guard, variance threshold and final
#   residual-df guard.  Guarded/failed estimation produces explicit status
#   and no surrogate model (no silent fallback).
# * Every adjustment, estimated factor, guard status and limitation is written
#   to TSV tables, the standalone offline HTML report and the manifest.

`%||%` <- function(a, b) if (is.null(a)) b else a

BS_METHODS <- c("residual_svd", "sva")
BS_COUNT_MODELS <- c("none", "edgeR_ql")
BS_DEFAULTS <- list(
  effect = list(factor = NULL, numerator = NULL, denominator = NULL),
  batch_columns = character(),
  reference_levels = list(),
  surrogates = list(
    enabled = FALSE,
    method = "residual_svd",
    n_surrogates = NULL,
    max_surrogates = 2L,
    variance_threshold = 0.5,
    seed = 1L
  ),
  padj_threshold = 0.05,
  lfc_threshold = 1.0,
  min_samples = 6L,
  min_residual_df = 3L,
  max_missing_fraction = 0.2,
  confounding_threshold = 0.8,
  count_model = "none"
)
BS_EXPRESSION_SCALE <- paste(
  "log2(CPM + 1); CPM = count / library_size * 1e6;",
  "library_size = sum of validated raw counts across genes per sample; prior count = 1"
)
BS_ADJUSTMENT_POLICY <- paste(
  "Counts and expression values are never modified or batch-corrected;",
  "known batch columns and estimated surrogate factors are added as model",
  "covariates only. Raw counts, normalized expression and the samples table",
  "are preserved as-is."
)
BS_RESERVED_SAMPLE_COLUMNS <- c("Sample names", "File names")
BS_MISSING_TOKENS <- c("", "NA", "NAN", "NULL", "N/A")

bs_chr1 <- function(x, default = "") {
  if (is.null(x) || !length(x)) return(default)
  x <- as.character(x)[1]
  if (is.na(x)) default else x
}

bs_as_vec <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x)) unlist(x, use.names = FALSE) else x
}

bs_is_number <- function(x) {
  if (length(x) != 1L) return(FALSE)
  if (is.logical(x) || !is.numeric(x)) return(FALSE)
  is.finite(as.numeric(x))
}

bs_is_int <- function(x) {
  if (length(x) != 1L) return(FALSE)
  if (is.logical(x) || !is.numeric(x)) return(FALSE)
  v <- as.numeric(x)
  is.finite(v) && v == round(v) && abs(v) < 1e9
}

bs_parse_finite <- function(x) {
  if (is.null(x) || !length(x)) return(NA_real_)
  s <- trimws(as.character(x)[1])
  if (is.na(s) || !nzchar(s)) return(NA_real_)
  num_re <- "^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$"
  if (!grepl(num_re, s)) return(NA_real_)
  v <- suppressWarnings(as.numeric(s))
  if (!is.finite(v)) NA_real_ else v
}

bs_format_number <- function(x) {
  if (is.null(x) || !length(x)) return("")
  v <- suppressWarnings(as.numeric(x[1]))
  if (is.na(v) || !is.finite(v)) return("")
  if (v == round(v) && abs(v) < 1e15) return(format(as.integer(round(v)), scientific = FALSE))
  format(v, scientific = FALSE, trim = TRUE, digits = 15)
}

bs_normalize_missing <- function(v) {
  v <- trimws(as.character(v))
  v[is.na(v) | !nzchar(v) | toupper(v) %in% c("NA", "NAN", "NULL", "N/A")] <- NA_character_
  v
}

bs_safe_name <- function(x) {
  gsub("[^A-Za-z0-9_]", "_", bs_chr1(x))
}

# ---------------------------------------------------------------------------
# Configuration resolution (mirrors Python batch_sensitivity_metadata.py)
# ---------------------------------------------------------------------------
bs_resolve_config <- function(raw) {
  errors <- character()
  cfg <- BS_DEFAULTS
  if (!is.list(raw)) {
    return(list(ok = FALSE, errors = "`batch_sensitivity` must be a mapping", cfg = cfg))
  }
  allowed <- c(
    "effect", "batch_columns", "reference_levels", "surrogates",
    "padj_threshold", "lfc_threshold", "min_samples", "min_residual_df",
    "max_missing_fraction", "confounding_threshold", "count_model"
  )
  unknown <- setdiff(names(raw), allowed)
  if (length(unknown)) {
    errors <- c(errors, sprintf("unknown `batch_sensitivity` configuration key(s): %s",
                                paste(unknown, collapse = ", ")))
  }
  if (is.null(raw$effect)) {
    errors <- c(errors, "`batch_sensitivity.effect` is required")
  } else {
    eff <- raw$effect
    if (!is.list(eff)) {
      errors <- c(errors, "`batch_sensitivity.effect` must be a mapping with factor/numerator/denominator")
    } else {
      unknown_eff <- setdiff(names(eff), c("factor", "numerator", "denominator"))
      if (length(unknown_eff)) {
        errors <- c(errors, sprintf("unknown `batch_sensitivity.effect` configuration key(s): %s",
                                    paste(unknown_eff, collapse = ", ")))
      }
      for (key in c("factor", "numerator", "denominator")) {
        val <- eff[[key]]
        if (is.null(val)) {
          errors <- c(errors, sprintf(
            "`batch_sensitivity.effect.%s` is required (explicit tested effect)", key
          ))
        } else if (!is.character(val) || length(val) != 1L || !nzchar(trimws(val))) {
          errors <- c(errors, sprintf("`batch_sensitivity.effect.%s` must be a non-empty string", key))
        } else {
          cleaned <- trimws(val)
          if (key == "factor" && cleaned %in% BS_RESERVED_SAMPLE_COLUMNS) {
            errors <- c(errors, sprintf(
              "`batch_sensitivity.effect.factor` cannot be the reserved column '%s'", cleaned
            ))
          } else {
            cfg$effect[[key]] <- cleaned
          }
        }
      }
      factor <- cfg$effect$factor
      numerator <- cfg$effect$numerator
      denominator <- cfg$effect$denominator
      if (!is.null(numerator) && !is.null(denominator) && identical(numerator, denominator)) {
        errors <- c(errors, "`batch_sensitivity.effect.numerator` and `batch_sensitivity.effect.denominator` must differ")
      }
      for (pair in list(c("numerator", numerator), c("denominator", denominator))) {
        if (!is.null(factor) && !is.null(pair[2]) && identical(pair[2], factor)) {
          errors <- c(errors, sprintf(
            "`batch_sensitivity.effect.%s` must differ from `batch_sensitivity.effect.factor`", pair[1]
          ))
        }
      }
    }
  }

  batch_cols <- raw$batch_columns
  if (is.null(batch_cols)) batch_cols <- character()
  if (is.list(batch_cols)) batch_cols <- unlist(batch_cols, use.names = FALSE)
  if (!is.character(batch_cols) ||
      (length(batch_cols) && any(is.na(batch_cols) | !nzchar(trimws(batch_cols))))) {
    errors <- c(errors, "`batch_sensitivity.batch_columns` must be a list of non-empty column names")
    batch_cols <- character()
  } else {
    batch_cols <- trimws(batch_cols)
    if (anyDuplicated(batch_cols)) {
      errors <- c(errors, "`batch_sensitivity.batch_columns` contains duplicate column names")
    }
    if (any(batch_cols %in% BS_RESERVED_SAMPLE_COLUMNS)) {
      errors <- c(errors, "`batch_sensitivity.batch_columns` cannot include reserved sample columns")
    }
    if (!is.null(cfg$effect$factor) && cfg$effect$factor %in% batch_cols) {
      errors <- c(errors, sprintf(
        "`batch_sensitivity.batch_columns` must not include the tested effect factor '%s'",
        cfg$effect$factor
      ))
    }
  }
  cfg$batch_columns <- batch_cols

  surr <- BS_DEFAULTS$surrogates
  surr_raw <- raw$surrogates
  if (!is.null(surr_raw)) {
    if (!is.list(surr_raw)) {
      errors <- c(errors, "`batch_sensitivity.surrogates` must be a mapping")
    } else {
      unknown_s <- setdiff(names(surr_raw), c(
        "enabled", "method", "n_surrogates", "max_surrogates",
        "variance_threshold", "seed"
      ))
      if (length(unknown_s)) {
        errors <- c(errors, sprintf(
          "unknown `batch_sensitivity.surrogates` configuration key(s): %s",
          paste(unknown_s, collapse = ", ")
        ))
      }
      if (!is.null(surr_raw$enabled)) {
        if (!is.logical(surr_raw$enabled) || length(surr_raw$enabled) != 1L || is.na(surr_raw$enabled)) {
          errors <- c(errors, "`batch_sensitivity.surrogates.enabled` must be a boolean")
        } else {
          surr$enabled <- isTRUE(surr_raw$enabled)
        }
      }
      method <- surr_raw$method
      if (is.null(method)) method <- "residual_svd"
      if (!is.character(method) || length(method) != 1L || !(method %in% BS_METHODS)) {
        errors <- c(errors, sprintf(
          "`batch_sensitivity.surrogates.method` must be one of %s, got '%s'",
          paste(BS_METHODS, collapse = ", "), bs_chr1(method)
        ))
      } else {
        surr$method <- method
      }
      if ("n_surrogates" %in% names(surr_raw)) {
        val <- surr_raw$n_surrogates
        if (!is.null(val)) {
          if (!bs_is_int(val) || as.numeric(val) < 1) {
            errors <- c(errors, "`batch_sensitivity.surrogates.n_surrogates` must be an integer >= 1 or null")
          } else {
            surr$n_surrogates <- as.integer(val)
          }
        }
      }
      if ("max_surrogates" %in% names(surr_raw)) {
        val <- surr_raw$max_surrogates
        if (is.null(val)) val <- BS_DEFAULTS$surrogates$max_surrogates
        if (!bs_is_int(val) || as.numeric(val) < 1) {
          errors <- c(errors, "`batch_sensitivity.surrogates.max_surrogates` must be an integer >= 1")
        } else {
          surr$max_surrogates <- as.integer(val)
        }
      }
      if ("variance_threshold" %in% names(surr_raw)) {
        val <- surr_raw$variance_threshold
        if (is.null(val)) val <- BS_DEFAULTS$surrogates$variance_threshold
        if (!bs_is_number(val) || as.numeric(val) <= 0 || as.numeric(val) > 1) {
          errors <- c(errors, "`batch_sensitivity.surrogates.variance_threshold` must be > 0 and <= 1")
        } else {
          surr$variance_threshold <- as.numeric(val)
        }
      }
      if ("seed" %in% names(surr_raw)) {
        val <- surr_raw$seed
        if (is.null(val)) val <- BS_DEFAULTS$surrogates$seed
        if (!bs_is_int(val)) {
          errors <- c(errors, "`batch_sensitivity.surrogates.seed` must be an integer")
        } else {
          surr$seed <- as.integer(val)
        }
      }
      if (!is.null(surr$n_surrogates) && surr$n_surrogates > surr$max_surrogates) {
        errors <- c(errors, sprintf(
          "`batch_sensitivity.surrogates.n_surrogates` (%d) must be <= `batch_sensitivity.surrogates.max_surrogates` (%d)",
          surr$n_surrogates, surr$max_surrogates
        ))
      }
    }
  }
  cfg$surrogates <- surr

  ref <- raw$reference_levels
  if (is.null(ref)) ref <- list()
  if (!is.list(ref)) {
    errors <- c(errors, "`batch_sensitivity.reference_levels` must be a mapping column -> reference level")
    ref <- list()
  } else {
    clean_ref <- list()
    for (nm in names(ref)) {
      val <- ref[[nm]]
      if (!nzchar(trimws(nm)) || !is.character(val) || length(val) != 1L || !nzchar(trimws(val))) {
        errors <- c(errors, "`batch_sensitivity.reference_levels` entries must map non-empty column names to non-empty level names")
      } else {
        clean_ref[[trimws(nm)]] <- trimws(val)
      }
    }
    allowed_ref <- unique(c(cfg$batch_columns, cfg$effect$factor))
    unknown_ref <- setdiff(names(clean_ref), allowed_ref)
    if (length(unknown_ref)) {
      errors <- c(errors, sprintf(
        "`batch_sensitivity.reference_levels` refers to column(s) not listed in `batch_columns` or `effect.factor`: %s",
        paste(sort(unknown_ref), collapse = ", ")
      ))
    }
    ref <- clean_ref
  }
  cfg$reference_levels <- ref

  num_opt <- function(key, lower = -Inf, upper = Inf, exclusive_lower = FALSE, integer = FALSE) {
    val <- raw[[key]]
    if (is.null(val)) return(invisible(NULL))
    if (is.logical(val) || !is.numeric(val) || length(val) != 1L || !is.finite(val)) {
      errors <<- c(errors, sprintf("`batch_sensitivity.%s` must be a finite number", key))
      return(invisible(NULL))
    }
    if (integer && val != round(val)) {
      errors <<- c(errors, sprintf("`batch_sensitivity.%s` must be an integer", key))
      return(invisible(NULL))
    }
    if (exclusive_lower && val <= lower) {
      errors <<- c(errors, sprintf("`batch_sensitivity.%s` must be > %s", key, format(lower)))
      return(invisible(NULL))
    }
    if (!exclusive_lower && val < lower) {
      errors <<- c(errors, sprintf("`batch_sensitivity.%s` must be >= %s", key, format(lower)))
      return(invisible(NULL))
    }
    if (val > upper) {
      errors <<- c(errors, sprintf("`batch_sensitivity.%s` must be <= %s", key, format(upper)))
      return(invisible(NULL))
    }
    if (integer) val <- as.integer(val)
    cfg[[key]] <<- val
    invisible(NULL)
  }
  num_opt("padj_threshold", lower = 0, upper = 1, exclusive_lower = TRUE)
  num_opt("lfc_threshold", lower = 0)
  num_opt("min_samples", lower = 3, integer = TRUE)
  num_opt("min_residual_df", lower = 1, integer = TRUE)
  num_opt("max_missing_fraction", lower = 0, upper = 1, exclusive_lower = TRUE)
  if (is.numeric(cfg$max_missing_fraction) && cfg$max_missing_fraction >= 1) {
    errors <- c(errors, "`batch_sensitivity.max_missing_fraction` must be < 1")
  }
  num_opt("confounding_threshold", lower = 0, upper = 1)

  count_model <- raw$count_model
  if (is.null(count_model)) count_model <- BS_DEFAULTS$count_model
  if (!is.character(count_model) || length(count_model) != 1L ||
      !(count_model %in% BS_COUNT_MODELS)) {
    errors <- c(errors, sprintf(
      "`batch_sensitivity.count_model` must be one of %s, got '%s'",
      paste(BS_COUNT_MODELS, collapse = ", "), bs_chr1(count_model)
    ))
  } else {
    cfg$count_model <- count_model
  }

  if (!length(cfg$batch_columns) && !isTRUE(cfg$surrogates$enabled)) {
    errors <- c(errors, paste(
      "`batch_sensitivity` requires at least one adjustment source: non-empty",
      "`batch_columns` or `surrogates.enabled: true` (no automatic adjustment)"
    ))
  }
  list(ok = length(errors) == 0L, errors = errors, cfg = cfg)
}

bs_merge_config <- function(raw) {
  res <- bs_resolve_config(raw)
  if (!isTRUE(res$ok)) {
    stop("Invalid `batch_sensitivity` configuration: ",
         paste(res$errors, collapse = "; "), call. = FALSE)
  }
  res$cfg
}

# ---------------------------------------------------------------------------
# Metadata validation (explicit exclusions, never imputed)
# ---------------------------------------------------------------------------
bs_column_info <- function(values, force_categorical = FALSE) {
  present <- values[!is.na(values)]
  n_present <- length(present)
  if (!n_present) {
    return(list(type = "empty", n_present = 0L, n_missing = length(values),
                n_unique = 0L, constant = FALSE, levels = integer(0),
                min_level_size = 0L, numeric_values = NULL))
  }
  parsed <- vapply(present, bs_parse_finite, numeric(1))
  is_num <- !isTRUE(force_categorical) && all(is.finite(parsed))
  if (is_num) {
    keys <- vapply(present, function(v) bs_format_number(bs_parse_finite(v)), character(1))
    tab <- table(keys)
    list(
      type = "numeric", n_present = n_present, n_missing = length(values) - n_present,
      n_unique = length(tab), constant = length(tab) < 2L,
      levels = tab, min_level_size = if (length(tab)) as.integer(min(tab)) else 0L,
      numeric_values = vapply(values, function(v) {
        if (is.na(v)) NA_real_ else as.numeric(v)
      }, numeric(1))
    )
  } else {
    tab <- table(present)
    list(
      type = "categorical", n_present = n_present, n_missing = length(values) - n_present,
      n_unique = length(tab), constant = length(tab) < 2L,
      levels = tab, min_level_size = if (length(tab)) as.integer(min(tab)) else 0L,
      numeric_values = NULL
    )
  }
}

bs_metadata_summary <- function(records, issues, col_info, cfg, effect_levels,
                                numerator, denominator) {
  n_total <- nrow(records)
  n_complete <- sum(records$included)
  n_excluded <- n_total - n_complete
  excluded_fraction <- if (n_total > 0L) n_excluded / n_total else 0
  codes <- character()
  if (nrow(issues)) {
    for (i in seq_len(nrow(issues))) {
      codes <- c(codes, strsplit(as.character(issues$codes[i]), ";", fixed = TRUE)[[1]])
    }
  }
  issues_by_code <- as.list(table(codes))
  factor <- cfg$effect$factor
  batch_cols <- cfg$batch_columns
  batch_summary <- lapply(batch_cols, function(col) {
    info <- col_info[[col]]
    list(
      name = col,
      type = info$type,
      n_present = as.integer(info$n_present),
      n_missing = as.integer(info$n_missing),
      n_unique = as.integer(info$n_unique),
      min_level_size = as.integer(info$min_level_size),
      constant = isTRUE(info$constant)
    )
  })
  list(
    n_rows = as.integer(n_total),
    n_samples = as.integer(nrow(records)),
    n_complete = as.integer(n_complete),
    n_excluded = as.integer(n_excluded),
    excluded_fraction = round(excluded_fraction, 6),
    n_excluded_missing_effect = as.integer(if (is.null(issues_by_code$missing_effect)) 0L else issues_by_code$missing_effect),
    n_excluded_missing_batch = as.integer(if (is.null(issues_by_code$missing_batch)) 0L else issues_by_code$missing_batch),
    excluded_samples = as.list(records$sample[!records$included & nzchar(records$sample)]),
    effect_factor = factor,
    effect_levels = as.list(effect_levels),
    numerator = numerator,
    denominator = denominator,
    batch_columns = batch_summary,
    issues_by_code = issues_by_code
  )
}

bs_validate_metadata <- function(samples, sample_ids, cfg) {
  errors <- character()
  effect_factor <- cfg$effect$factor
  numerator <- cfg$effect$numerator
  denominator <- cfg$effect$denominator
  batch_cols <- cfg$batch_columns
  n <- length(sample_ids)
  all_cols <- colnames(samples)
  required <- unique(c("Sample names", effect_factor, batch_cols))
  missing_cols <- setdiff(required, all_cols)
  if (length(missing_cols)) {
    errors <- c(errors, sprintf(
      "`batch_sensitivity` references column(s) not found in the samples table: %s",
      paste(sort(missing_cols), collapse = ", ")
    ))
    return(list(
      ok = FALSE, errors = errors, records = data.frame(), issues = data.frame(),
      col_info = list(), effect_values = setNames(rep(NA_character_, n), sample_ids),
      batch_values = setNames(lapply(batch_cols, function(...) setNames(rep(NA_character_, n), sample_ids)), batch_cols),
      effect_levels = character(), complete_samples = character(),
      summary = list()
    ))
  }
  effect_values <- bs_normalize_missing(samples[[effect_factor]])
  names(effect_values) <- sample_ids
  batch_values <- list()
  for (col in batch_cols) {
    v <- bs_normalize_missing(samples[[col]])
    names(v) <- sample_ids
    batch_values[[col]] <- v
  }
  col_info <- list()
  col_info[[effect_factor]] <- bs_column_info(effect_values, force_categorical = TRUE)
  for (col in batch_cols) col_info[[col]] <- bs_column_info(batch_values[[col]])
  effect_levels <- sort(unique(effect_values[!is.na(effect_values)]))
  if (col_info[[effect_factor]]$type == "empty") {
    errors <- c(errors, sprintf("effect factor '%s' has no non-missing values in the samples table", effect_factor))
  } else {
    if (!is.null(numerator) && !(numerator %in% effect_levels)) {
      errors <- c(errors, sprintf(
        "`batch_sensitivity.effect.numerator` '%s' is not present among observed levels of samples column '%s': %s",
        numerator, effect_factor, paste(effect_levels, collapse = ", ")
      ))
    }
    if (!is.null(denominator) && !(denominator %in% effect_levels)) {
      errors <- c(errors, sprintf(
        "`batch_sensitivity.effect.denominator` '%s' is not present among observed levels of samples column '%s': %s",
        denominator, effect_factor, paste(effect_levels, collapse = ", ")
      ))
    }
    if (length(effect_levels) < 2L) {
      errors <- c(errors, sprintf(
        "effect factor '%s' must have at least two observed levels (got: %s)",
        effect_factor, paste(effect_levels, collapse = ", ")
      ))
    }
  }
  for (col in names(cfg$reference_levels)) {
    ref_level <- cfg$reference_levels[[col]]
    info <- col_info[[col]]
    if (is.null(info)) next
    if (info$type == "numeric") {
      errors <- c(errors, sprintf(
        "`batch_sensitivity.reference_levels.%s` cannot target numeric column '%s'", col, col
      ))
      next
    }
    observed <- sort(unique(bs_normalize_missing(samples[[col]])))
    observed <- observed[!is.na(observed)]
    if (!(ref_level %in% observed)) {
      errors <- c(errors, sprintf(
        "`batch_sensitivity.reference_levels.%s` reference level '%s' is not present among values of samples column '%s'",
        col, ref_level, col
      ))
    }
  }

  sample_counts <- table(sample_ids)
  records <- data.frame(
    sample = sample_ids,
    effect_value = unname(effect_values),
    included = TRUE,
    exclusion_codes = "",
    exclusion_detail = "",
    stringsAsFactors = FALSE
  )
  for (col in batch_cols) {
    records[[paste0("batch:", col)]] <- unname(batch_values[[col]])
  }
  issues <- list()
  add_issue <- function(i, field, code, detail) {
    issues[[length(issues) + 1L]] <<- data.frame(
      row = as.integer(i), sample = sample_ids[i], field = field, code = code,
      codes = code, severity = "error", detail = detail, stringsAsFactors = FALSE
    )
  }
  for (i in seq_len(n)) {
    s <- sample_ids[i]
    codes <- character()
    details <- character()
    if (sample_counts[[s]] > 1L) {
      codes <- c(codes, "duplicate_sample")
      details <- c(details, sprintf("sample '%s' appears %d times", s, sample_counts[[s]]))
    }
    if (is.na(effect_values[i])) {
      codes <- c(codes, "missing_effect")
      details <- c(details, sprintf("effect factor column '%s' is empty/missing", effect_factor))
    }
    missing_batch <- batch_cols[vapply(batch_cols, function(col) is.na(batch_values[[col]][i]), logical(1))]
    if (length(missing_batch)) {
      codes <- c(codes, "missing_batch")
      details <- c(details, sprintf("batch column(s) empty/missing: %s", paste(missing_batch, collapse = ", ")))
    }
    if (length(codes)) {
      records$included[i] <- FALSE
      records$exclusion_codes[i] <- paste(unique(codes), collapse = ";")
      records$exclusion_detail[i] <- paste(details, collapse = "; ")
      issues[[length(issues) + 1L]] <- data.frame(
        row = as.integer(i), sample = s, field = "metadata",
        code = codes[1], codes = paste(unique(codes), collapse = ";"),
        severity = "error", detail = paste(details, collapse = "; "),
        stringsAsFactors = FALSE
      )
    }
  }
  issues_df <- if (length(issues)) do.call(rbind, issues) else data.frame(
    row = integer(), sample = character(), field = character(), code = character(),
    codes = character(), severity = character(), detail = character(),
    stringsAsFactors = FALSE
  )
  complete <- records$sample[records$included]
  n_total <- n
  n_complete <- length(complete)
  excluded_fraction <- if (n_total > 0L) (n_total - n_complete) / n_total else 0
  if (excluded_fraction > cfg$max_missing_fraction + 1e-12) {
    errors <- c(errors, sprintf(
      "batch_sensitivity metadata has too many excluded/incomplete samples: %d/%d (%.3f) > max_missing_fraction=%s",
      n_total - n_complete, n_total, excluded_fraction, format(cfg$max_missing_fraction)
    ))
  }
  if (n_complete < cfg$min_samples) {
    errors <- c(errors, sprintf(
      "batch_sensitivity metadata has too few complete samples: %d < min_samples=%d",
      n_complete, cfg$min_samples
    ))
  }
  summary <- bs_metadata_summary(records, issues_df, col_info, cfg, effect_levels,
                                 numerator, denominator)
  list(
    ok = length(errors) == 0L, errors = errors, records = records,
    issues = issues_df, col_info = col_info, effect_values = effect_values,
    batch_values = batch_values, effect_levels = effect_levels,
    complete_samples = complete, summary = summary
  )
}

bs_exclude_samples <- function(records, issues, exclude_samples, code, field, detail) {
  for (s in exclude_samples) {
    idx <- which(records$sample == s & records$included)
    if (!length(idx)) next
    i <- idx[1]
    records$included[i] <- FALSE
    prev <- records$exclusion_codes[i]
    records$exclusion_codes[i] <- if (nzchar(prev)) paste(prev, code, sep = ";") else code
    records$exclusion_detail[i] <- if (nzchar(records$exclusion_detail[i])) {
      paste(records$exclusion_detail[i], detail, sep = "; ")
    } else detail
    issues <- rbind(issues, data.frame(
      row = as.integer(i), sample = s, field = field, code = code,
      codes = code, severity = "error", detail = detail, stringsAsFactors = FALSE
    ))
  }
  list(records = records, issues = issues)
}

# ---------------------------------------------------------------------------
# Confounding diagnostics between known batch columns and the tested effect
# ---------------------------------------------------------------------------
bs_confounding <- function(effect_values, batch_values, col_info, cfg, samples) {
  effect_factor <- cfg$effect$factor
  threshold <- cfg$confounding_threshold
  rows <- list()
  for (col in cfg$batch_columns) {
    info <- col_info[[col]]
    eff <- effect_values[samples]
    b <- batch_values[[col]][samples]
    ok <- !is.na(eff) & !is.na(b)
    n_ok <- sum(ok)
    estimate <- NA_real_
    pvalue <- NA_real_
    complete_conf <- FALSE
    method <- "none"
    note <- ""
    if (info$type == "empty") {
      note <- "empty batch column"
    } else if (isTRUE(info$constant)) {
      note <- "constant batch column (excluded from adjustment design)"
    } else if (n_ok < 3L) {
      note <- sprintf("insufficient complete pairs (%d < 3)", n_ok)
    } else if (info$type == "numeric") {
      method <- "correlation_ratio_eta2"
      xv <- vapply(b[ok], function(v) bs_parse_finite(v), numeric(1))
      gv <- as.character(eff[ok])
      if (length(unique(gv)) < 2L || length(unique(xv)) < 2L) {
        note <- "constant batch or effect variable"
      } else {
        grand <- mean(xv)
        ss_total <- sum((xv - grand)^2)
        if (!is.finite(ss_total) || ss_total <= 0) {
          note <- "zero total variance"
        } else {
          groups <- split(xv, gv)
          k <- length(groups)
          ss_between <- sum(vapply(groups, function(g) length(g) * (mean(g) - grand)^2, numeric(1)))
          estimate <- max(0, min(1, ss_between / ss_total))
          if (estimate >= 0.999) {
            pvalue <- 0
            complete_conf <- TRUE
          } else if (n_ok > k && (ss_total - ss_between) > 0) {
            fstat <- (ss_between / (k - 1)) / ((ss_total - ss_between) / (n_ok - k))
            pvalue <- stats::pf(fstat, df1 = k - 1, df2 = n_ok - k, lower.tail = FALSE)
          }
        }
      }
    } else {
      method <- "cramers_v"
      xc <- as.character(eff[ok])
      yc <- as.character(b[ok])
      if (length(unique(xc)) < 2L || length(unique(yc)) < 2L) {
        note <- "constant batch or effect variable"
      } else {
        tab <- table(xc, yc)
        tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
        r <- nrow(tab); cc <- ncol(tab)
        if (r < 2L || cc < 2L) {
          note <- "insufficient contingency levels"
        } else {
          expected <- outer(rowSums(tab), colSums(tab)) / n_ok
          chi2 <- sum((tab - expected)^2 / expected)
          df <- (r - 1L) * (cc - 1L)
          estimate <- min(1, sqrt(max(0, chi2 / (n_ok * min(r - 1L, cc - 1L)))))
          pvalue <- stats::pchisq(chi2, df = df, lower.tail = FALSE)
          perfect <- all(rowSums(tab > 0) == 1L) || all(colSums(tab > 0) == 1L)
          complete_conf <- estimate >= 0.999 || perfect
          if (perfect) note <- "deterministic/nested mapping between batch and effect levels"
          if (min(expected) < 1) {
            note <- paste(c(note[nzchar(note)], "some expected counts < 1 (small sample)"), collapse = "; ")
          }
        }
      }
    }
    flagged <- is.finite(estimate) && (complete_conf || estimate >= threshold)
    rows[[length(rows) + 1L]] <- data.frame(
      batch_column = col,
      effect_factor = effect_factor,
      batch_type = info$type,
      n_samples = as.integer(n_ok),
      n_batch_levels = as.integer(info$n_unique),
      min_level_size = as.integer(info$min_level_size),
      method = method,
      estimate = if (is.finite(estimate)) round(estimate, 6) else NA_real_,
      pvalue = if (is.finite(pvalue)) pvalue else NA_real_,
      threshold = threshold,
      flagged = isTRUE(flagged),
      complete_confounding = isTRUE(complete_conf),
      note = note,
      stringsAsFactors = FALSE
    )
  }
  if (length(rows)) do.call(rbind, rows) else data.frame(
    batch_column = character(), effect_factor = character(), batch_type = character(),
    n_samples = integer(), n_batch_levels = integer(), min_level_size = integer(),
    method = character(), estimate = numeric(), pvalue = numeric(), threshold = numeric(),
    flagged = logical(), complete_confounding = logical(), note = character(),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# Design preparation and diagnostics
# ---------------------------------------------------------------------------
bs_build_meta <- function(complete_samples, cfg, effect_values, batch_values,
                          batch_used, sv_matrix = NULL) {
  factor <- cfg$effect$factor
  denominator <- cfg$effect$denominator
  meta <- data.frame(row.names = complete_samples, stringsAsFactors = FALSE)
  eff <- as.character(effect_values[complete_samples])
  ref_levels <- cfg$reference_levels
  ref <- if (factor %in% names(ref_levels)) ref_levels[[factor]] else denominator
  observed <- sort(unique(eff[!is.na(eff)]))
  if (!(ref %in% observed)) ref <- denominator
  lv <- c(ref, setdiff(observed, ref))
  meta[[factor]] <- factor(eff, levels = lv)
  for (col in batch_used) {
    info <- bs_column_info(bs_normalize_missing(as.character(batch_values[[col]][complete_samples])))
    if (info$type == "numeric") {
      meta[[col]] <- as.numeric(bs_normalize_missing(as.character(batch_values[[col]][complete_samples])))
    } else {
      vals <- as.character(batch_values[[col]][complete_samples])
      ref_b <- if (col %in% names(ref_levels)) ref_levels[[col]] else NULL
      obs <- sort(unique(vals[!is.na(vals)]))
      if (!is.null(ref_b) && !(ref_b %in% obs)) ref_b <- NULL
      lv_b <- if (!is.null(ref_b)) c(ref_b, setdiff(obs, ref_b)) else obs
      meta[[col]] <- factor(vals, levels = lv_b)
    }
  }
  if (!is.null(sv_matrix) && ncol(sv_matrix) > 0L) {
    for (j in seq_len(ncol(sv_matrix))) {
      meta[[colnames(sv_matrix)[j]]] <- as.numeric(sv_matrix[complete_samples, j])
    }
  }
  meta
}

bs_build_design <- function(meta, cols, effect_factor, numerator, denominator,
                            model_name, reference_levels = list()) {
  n <- nrow(meta)
  empty_info <- list(
    ok = FALSE, status = "error", formula_display = "", formula = NULL,
    design = NULL, meta_subset = meta, cvec = NULL, design_info = NULL,
    n_samples = n, aliased_columns = character(), note = ""
  )
  if (!length(cols)) {
    formula_str <- "~ 1"
  } else {
    formula_str <- design_formula_display(cols)
  }
  formula_obj <- tryCatch(stats::as.formula(formula_str), error = function(e) e)
  if (inherits(formula_obj, "error")) {
    empty_info$status <- "invalid_formula"
    empty_info$note <- conditionMessage(formula_obj)
    return(empty_info)
  }
  design <- tryCatch(stats::model.matrix(formula_obj, data = meta), error = function(e) e)
  if (inherits(design, "error")) {
    empty_info$status <- "design_error"
    empty_info$note <- conditionMessage(design)
    return(empty_info)
  }
  if (anyNA(design)) {
    empty_info$status <- "design_na"
    empty_info$note <- "design matrix contains NA values"
    return(empty_info)
  }
  design_info <- design_matrix_info(design)
  aliased <- if (isTRUE(design_info$rank_deficient)) {
    as.character(design_info$aliased_columns)
  } else character()
  out <- list(
    ok = FALSE, status = "ok", formula_display = formula_str,
    formula = formula_obj, design = design, meta_subset = meta, cvec = NULL,
    design_info = design_info, n_samples = n,
    aliased_columns = aliased, note = ""
  )
  if (!(effect_factor %in% cols)) {
    # Nuisance-only (reduced) design used for surrogate estimation.
    out$status <- if (isTRUE(design_info$rank_deficient)) "rank_deficient" else "ok"
    if (isTRUE(design_info$rank_deficient)) {
      out$note <- sprintf("reduced design rank-deficient (%d < %d); aliased: %s",
                          design_info$design_rank, design_info$design_columns,
                          paste(aliased, collapse = ", "))
    }
    return(out)
  }
  cv_res <- design_contrast_vector(
    design, formula_obj, meta, effect_factor, numerator, denominator
  )
  if (!identical(cv_res$status, "ok")) {
    out$status <- "invalid_contrast"
    out$note <- sprintf("contrast vector status: %s", cv_res$status)
    return(out)
  }
  cvec <- cv_res$vector
  if (!all(colnames(design) %in% names(cvec))) {
    out$status <- "invalid_contrast"
    out$note <- "contrast vector cannot be aligned to design columns"
    return(out)
  }
  cvec <- cvec[colnames(design)]
  out$cvec <- cvec
  estimable <- design_effect_estimable(design, cvec)
  out$effect_estimable <- isTRUE(estimable)
  if (isTRUE(design_info$rank_deficient)) {
    out$status <- "rank_deficient"
    out$note <- sprintf(
      "design matrix rank-deficient (%d < %d); aliased column(s): %s%s",
      design_info$design_rank, design_info$design_columns,
      paste(aliased, collapse = ", "),
      if (!estimable) "; tested effect is NOT estimable" else "; tested effect remains estimable but model is not fitted"
    )
    return(out)
  }
  if (!isTRUE(estimable)) {
    out$status <- "effect_not_estimable"
    out$note <- "tested effect contrast is not in the row space of the design matrix"
    return(out)
  }
  out$ok <- TRUE
  out$status <- "ok"
  out
}

bs_design_row <- function(model_name, built, effect_desc, warning_codes = character()) {
  info <- built$design_info
  data.frame(
    model = model_name,
    design_formula = built$formula_display,
    n_samples = as.integer(built$n_samples),
    design_columns = if (is.null(info)) NA_integer_ else as.integer(info$design_columns),
    design_rank = if (is.null(info)) NA_integer_ else as.integer(info$design_rank),
    residual_df = if (is.null(info)) NA_integer_ else as.integer(info$residual_df),
    rank_deficient = if (is.null(info)) NA else isTRUE(info$rank_deficient),
    aliased_columns = paste(built$aliased_columns, collapse = ";"),
    effect_estimable = if (is.null(built$effect_estimable)) NA else isTRUE(built$effect_estimable),
    effect_description = effect_desc,
    status = built$status,
    note = built$note,
    warning_codes = paste(unique(warning_codes), collapse = ";"),
    stringsAsFactors = FALSE
  )
}

bs_placeholder_design_row <- function(model_name, status, n_samples, note, warning_codes = character()) {
  data.frame(
    model = model_name,
    design_formula = "",
    n_samples = as.integer(n_samples),
    design_columns = NA_integer_,
    design_rank = NA_integer_,
    residual_df = NA_integer_,
    rank_deficient = NA,
    aliased_columns = "",
    effect_estimable = NA,
    effect_description = "",
    status = status,
    note = note,
    warning_codes = paste(unique(warning_codes), collapse = ";"),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# Surrogate-variable estimation with explicit guards
# ---------------------------------------------------------------------------
bs_guard_row <- function(check, status, code, detail, guard_group = "surrogate") {
  data.frame(
    check = check,
    status = status,
    code = code,
    guard_group = guard_group,
    detail = detail,
    stringsAsFactors = FALSE
  )
}

bs_svd_sign_fix <- function(loadings) {
  if (is.null(loadings) || !ncol(loadings)) return(loadings)
  for (j in seq_len(ncol(loadings))) {
    idx <- which.max(abs(loadings[, j]))
    if (length(idx) && is.finite(loadings[idx, j]) && loadings[idx, j] < 0) {
      loadings[, j] <- -loadings[, j]
    }
  }
  loadings
}

bs_estimate_surrogates <- function(expr, counts, complete_samples, meta, cfg,
                                   batch_used, design_base_full, design_reduced) {
  guards <- list()
  add_guard <- function(check, status, code, detail, guard_group = "surrogate") {
    guards[[length(guards) + 1L]] <<- bs_guard_row(check, status, code, detail, guard_group)
  }
  empty_components <- data.frame(
    component = character(), singular_value = numeric(),
    variance_proportion = numeric(), cumulative_proportion = numeric(),
    selected = logical(), threshold = numeric(), note = character(),
    stringsAsFactors = FALSE
  )
  out <- list(
    status = "disabled", reason = "", surrogates = NULL, components = empty_components,
    guards = data.frame(check = character(), status = character(), code = character(),
                        guard_group = character(), detail = character(),
                        stringsAsFactors = FALSE),
    selected_components = integer(), n_selected = 0L,
    variance_explained = NA_real_, method = cfg$surrogates$method,
    package_version = "", seed = cfg$surrogates$seed
  )
  if (!isTRUE(cfg$surrogates$enabled)) {
    return(out)
  }
  method <- cfg$surrogates$method
  n <- length(complete_samples)
  min_samples <- cfg$min_samples
  max_missing <- cfg$max_missing_fraction

  # Guard: minimum complete samples (already enforced metadata; explicit record)
  if (n < min_samples) {
    add_guard("min_samples", "failed", "surrogate_min_samples",
              sprintf("%d complete samples < min_samples=%d", n, min_samples))
    out$status <- "guarded"
    out$reason <- "min_samples guard failed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  add_guard("min_samples", "passed", "surrogate_min_samples",
            sprintf("%d complete samples >= min_samples=%d", n, min_samples))

  # Guard: confounded effect x batch design
  if (length(batch_used) > 0L && !isTRUE(design_base_full$ok)) {
    add_guard("confounded_design", "failed", "surrogate_confounded_design",
              sprintf(paste(
                "known batch design with tested effect is not estimable (%s): %s;",
                "surrogate estimation skipped to avoid over-correction/absorption of the effect"
              ), design_base_full$status, design_base_full$note))
    out$status <- "guarded"
    out$reason <- "confounded design guard failed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  add_guard("confounded_design", "passed", "surrogate_confounded_design",
            "tested effect is estimable with the known batch adjustment design")

  if (is.null(design_reduced) || !identical(design_reduced$status, "ok")) {
    add_guard("reduced_design_rank", "failed", "surrogate_reduced_design_rank",
              sprintf("reduced surrogate-estimation design is not full rank: %s",
                      if (is.null(design_reduced)) "not built" else design_reduced$note))
    out$status <- "guarded"
    out$reason <- "reduced design rank guard failed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  add_guard("reduced_design_rank", "passed", "surrogate_reduced_design_rank",
            sprintf("reduced design full rank (%d columns, residual df=%d)",
                    design_reduced$design_info$design_columns,
                    design_reduced$design_info$residual_df))

  rank_full_base <- if (isTRUE(design_base_full$ok)) {
    as.integer(design_base_full$design_info$design_rank)
  } else {
    as.integer(design_reduced$design_info$design_rank)
  }
  rank_reduced <- as.integer(design_reduced$design_info$design_rank)
  residual_space <- n - rank_reduced
  if (residual_space < 1L) {
    add_guard("residual_df", "failed", "surrogate_residual_df",
              sprintf("reduced-design residual df=%d < 1", residual_space))
    out$status <- "guarded"
    out$reason <- "residual df guard failed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  add_guard("residual_df", "passed", "surrogate_residual_df",
            sprintf("reduced-design residual df=%d; available residual space=%d",
                    residual_space, residual_space))

  Xr <- design_reduced$design
  Y <- expr[, complete_samples, drop = FALSE]
  fit_r <- tryCatch(stats::lm.fit(Xr, t(Y)), error = function(e) e)
  if (inherits(fit_r, "error")) {
    add_guard("reduced_fit", "failed", "surrogate_reduced_fit",
              paste("reduced model fit failed:", conditionMessage(fit_r)))
    out$status <- "failed"
    out$reason <- "reduced model fit failed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  res_mat <- t(fit_r$residuals)
  res_var <- apply(res_mat, 1, stats::var)
  keep_genes <- is.finite(res_var) & res_var > 0
  n_dropped <- sum(!keep_genes)
  if (sum(keep_genes) < 2L) {
    add_guard("variable_genes", "failed", "surrogate_insufficient_variable_genes",
              sprintf("%d gene(s) with positive residual variance (< 2 required); %d dropped",
                      sum(keep_genes), n_dropped))
    out$status <- "guarded"
    out$reason <- "insufficient variable genes for surrogate estimation"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  add_guard("variable_genes", "passed", "surrogate_variable_genes",
            sprintf("%d gene(s) with positive residual variance; %d zero-variance gene(s) excluded",
                    sum(keep_genes), n_dropped))
  res_mat <- res_mat[keep_genes, , drop = FALSE]

  explicit_k <- !is.null(cfg$surrogates$n_surrogates)
  requested_k <- if (explicit_k) as.integer(cfg$surrogates$n_surrogates) else NA_integer_
  max_k <- as.integer(cfg$surrogates$max_surrogates)
  threshold <- cfg$surrogates$variance_threshold

  if (identical(method, "residual_svd")) {
    sv <- tryCatch(svd(res_mat), error = function(e) e)
    if (inherits(sv, "error")) {
      add_guard("svd_fit", "failed", "surrogate_svd_failed",
                paste("residual SVD failed:", conditionMessage(sv)))
      out$status <- "failed"
      out$reason <- paste("residual SVD failed:", conditionMessage(sv))
      out$guards <- do.call(rbind, guards)
      return(out)
    }
    d <- sv$d
    tol <- max(dim(res_mat)) * max(d) * .Machine$double.eps
    numerical_rank <- sum(d > tol)
    available <- min(numerical_rank, residual_space, nrow(res_mat))
    if (available < 1L) {
      add_guard("available_rank", "failed", "surrogate_available_rank",
                "no residual singular values above numerical tolerance")
      out$status <- "guarded"
      out$reason <- "no residual rank available"
      out$guards <- do.call(rbind, guards)
      return(out)
    }
    total_var <- sum(d^2)
    props <- if (is.finite(total_var) && total_var > 0) d^2 / total_var else rep(NA_real_, length(d))
    cum <- cumsum(props)
    comp_df <- data.frame(
      component = paste0("SV", seq_along(d)),
      singular_value = as.numeric(d),
      variance_proportion = as.numeric(props),
      cumulative_proportion = as.numeric(cum),
      selected = FALSE,
      threshold = threshold,
      note = "residual_svd of reduced-model residuals",
      stringsAsFactors = FALSE
    )
    if (explicit_k) {
      if (requested_k > available) {
        add_guard("requested_surrogates", "failed", "surrogate_requested_exceeds_available",
                  sprintf("requested n_surrogates=%d > available residual rank=%d", requested_k, available))
        out$status <- "guarded"
        out$reason <- "requested surrogate count exceeds available residual rank"
        out$guards <- do.call(rbind, guards)
        out$components <- comp_df
        return(out)
      }
      add_guard("requested_surrogates", "passed", "surrogate_requested_surrogates",
                sprintf("requested n_surrogates=%d <= available residual rank=%d", requested_k, available))
      sel_idx <- seq_len(requested_k)
      selection_note <- sprintf("explicit n_surrogates=%d", requested_k)
    } else {
      eligible <- which(is.finite(props) & props >= threshold)
      if (!length(eligible)) {
        add_guard("variance_threshold", "warning", "surrogate_no_components_above_threshold",
                  sprintf("no residual component has variance proportion >= %.3f (top=%.3f)",
                          threshold, if (length(props)) max(props, na.rm = TRUE) else NA_real_))
        out$status <- "no_surrogates_selected"
        out$reason <- "no residual component met the variance threshold"
        out$guards <- do.call(rbind, guards)
        out$components <- comp_df
        return(out)
      }
      sel_idx <- utils::head(eligible[order(props[eligible], decreasing = TRUE)], max_k)
      add_guard("variance_threshold", "passed", "surrogate_variance_threshold",
                sprintf("selected %d component(s) with variance proportion >= %.3f (max_surrogates=%d)",
                        length(sel_idx), threshold, max_k))
      selection_note <- sprintf("variance_threshold=%.3f, max_surrogates=%d", threshold, max_k)
    }
    k <- length(sel_idx)
    final_resid_df <- n - (rank_full_base + k)
    if (final_resid_df < cfg$min_residual_df) {
      add_guard("final_residual_df", "failed", "surrogate_insufficient_final_residual_df",
                sprintf(paste(
                  "adjusted model with %d surrogate(s) would have residual df=%d < min_residual_df=%d",
                  "(rank base=%d, n=%d); surrogate estimation rejected"
                ), k, final_resid_df, cfg$min_residual_df, rank_full_base, n))
      out$status <- "guarded"
      out$reason <- "insufficient residual df after adding surrogates"
      out$guards <- do.call(rbind, guards)
      out$components <- comp_df
      return(out)
    }
    add_guard("final_residual_df", "passed", "surrogate_final_residual_df",
              sprintf("adjusted model residual df=%d >= min_residual_df=%d",
                      final_resid_df, cfg$min_residual_df))
    comp_df$selected[sel_idx] <- TRUE
    comp_df$note[comp_df$selected] <- paste(comp_df$note[comp_df$selected], selection_note, sep = "; ")
    loadings <- sv$v[, sel_idx, drop = FALSE]
    loadings <- bs_svd_sign_fix(loadings)
    colnames(loadings) <- paste0("SV", seq_len(k))
    rownames(loadings) <- complete_samples
    out$surrogates <- loadings
    out$components <- comp_df
    out$selected_components <- as.integer(sel_idx)
    out$n_selected <- k
    out$variance_explained <- sum(props[sel_idx], na.rm = TRUE)
    out$status <- "ok"
    out$reason <- sprintf("residual_svd estimated %d surrogate(s) (%s)", k, selection_note)
    out$guards <- do.call(rbind, guards)
    return(out)
  }

  # method == "sva"
  if (!requireNamespace("sva", quietly = TRUE)) {
    add_guard("sva_package", "failed", "surrogate_sva_package_missing",
              "R package 'sva' is required for surrogates.method=sva but is not installed; no silent fallback to residual_svd")
    out$status <- "unavailable_package"
    out$reason <- "R package 'sva' is not installed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  out$package_version <- as.character(utils::packageVersion("sva"))
  add_guard("sva_package", "passed", "surrogate_sva_package",
            sprintf("sva package version %s available", out$package_version))
  if (!isTRUE(design_base_full$ok)) {
    add_guard("confounded_design", "failed", "surrogate_confounded_design",
              "full effect+batch design is not estimable; sva surrogate estimation skipped")
    out$status <- "guarded"
    out$reason <- "confounded design guard failed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  mod <- design_base_full$design
  mod0 <- design_reduced$design
  available <- n - ncol(mod)
  if (explicit_k) {
    if (requested_k > available) {
      add_guard("requested_surrogates", "failed", "surrogate_requested_exceeds_available",
                sprintf("requested n_surrogates=%d > full-model residual df=%d", requested_k, available))
      out$status <- "guarded"
      out$reason <- "requested surrogate count exceeds available residual df"
      out$guards <- do.call(rbind, guards)
      return(out)
    }
    add_guard("requested_surrogates", "passed", "surrogate_requested_surrogates",
              sprintf("requested n_surrogates=%d <= full-model residual df=%d", requested_k, available))
  }
  counts_use <- counts[, complete_samples, drop = FALSE]
  seed <- cfg$surrogates$seed
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  svfit <- tryCatch(
    sva::svaseq(
      dat = counts_use, mod = mod, mod0 = mod0,
      n.sv = if (explicit_k) requested_k else NULL
    ),
    error = function(e) e
  )
  if (inherits(svfit, "error")) {
    add_guard("sva_fit", "failed", "surrogate_sva_failed",
              paste("sva::svaseq failed:", conditionMessage(svfit)))
    out$status <- "failed"
    out$reason <- "sva::svaseq failed"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  n_sv <- if (!is.null(svfit$n.sv)) as.integer(svfit$n.sv) else if (!is.null(svfit$sv)) ncol(svfit$sv) else 0L
  if (n_sv < 1L || is.null(svfit$sv)) {
    add_guard("sva_selected", "warning", "surrogate_sva_no_surrogates",
              "sva::svaseq returned zero surrogate variables")
    out$status <- "no_surrogates_selected"
    out$reason <- "sva::svaseq returned zero surrogate variables"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  if (!explicit_k && n_sv > max_k) {
    add_guard("max_surrogates", "failed", "surrogate_sva_exceeds_max_surrogates",
              sprintf(paste(
                "sva::svaseq selected %d surrogate(s) > max_surrogates=%d;",
                "set surrogates.n_surrogates explicitly or raise max_surrogates;",
                "surrogates were not applied"
              ), n_sv, max_k))
    out$status <- "guarded"
    out$reason <- "sva selected more surrogates than max_surrogates"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  final_resid_df <- n - (ncol(mod) + n_sv)
  if (final_resid_df < cfg$min_residual_df) {
    add_guard("final_residual_df", "failed", "surrogate_insufficient_final_residual_df",
              sprintf("adjusted model with %d surrogate(s) would have residual df=%d < min_residual_df=%d",
                      n_sv, final_resid_df, cfg$min_residual_df))
    out$status <- "guarded"
    out$reason <- "insufficient residual df after adding sva surrogates"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  add_guard("final_residual_df", "passed", "surrogate_final_residual_df",
            sprintf("adjusted model residual df=%d >= min_residual_df=%d",
                    final_resid_df, cfg$min_residual_df))
  loadings <- as.matrix(svfit$sv)
  if (nrow(loadings) != n) {
    add_guard("sva_shape", "failed", "surrogate_sva_shape",
              sprintf("sva::svaseq returned %d rows for %d samples", nrow(loadings), n))
    out$status <- "failed"
    out$reason <- "sva::svaseq returned unexpected surrogate matrix shape"
    out$guards <- do.call(rbind, guards)
    return(out)
  }
  loadings <- bs_svd_sign_fix(loadings[, seq_len(n_sv), drop = FALSE])
  colnames(loadings) <- paste0("SV", seq_len(n_sv))
  rownames(loadings) <- complete_samples
  comp_var <- apply(loadings, 2, stats::var)
  comp_props <- if (sum(comp_var) > 0) comp_var / sum(comp_var) else rep(NA_real_, n_sv)
  comp_df <- data.frame(
    component = colnames(loadings),
    singular_value = NA_real_,
    variance_proportion = as.numeric(comp_props),
    cumulative_proportion = as.numeric(cumsum(comp_props)),
    selected = TRUE,
    threshold = threshold,
    note = sprintf("sva::svaseq (seed=%d; n.sv=%d)", seed, n_sv),
    stringsAsFactors = FALSE
  )
  out$surrogates <- loadings
  out$components <- comp_df
  out$selected_components <- seq_len(n_sv)
  out$n_selected <- n_sv
  out$variance_explained <- sum(comp_props, na.rm = TRUE)
  out$status <- "ok"
  out$reason <- sprintf("sva::svaseq estimated %d surrogate(s) (seed=%d)", n_sv, seed)
  out$guards <- do.call(rbind, guards)
  out
}

# ---------------------------------------------------------------------------
# Gene-level OLS fits (counts never modified)
# ---------------------------------------------------------------------------
bs_fit_genes <- function(expr, complete_samples, built, model_name, cfg) {
  meta_used <- built$meta_subset
  samples <- rownames(meta_used)
  if (is.null(samples)) samples <- complete_samples
  X <- built$design
  Y <- t(as.matrix(expr[, samples, drop = FALSE]))
  fit <- tryCatch(stats::lm.fit(X, Y), error = function(e) e)
  if (inherits(fit, "error")) {
    return(list(table = data.frame(
      model = character(), gene_id = character(), log2FC = numeric(),
      se = numeric(), t = numeric(), pvalue = numeric(), padj = numeric(),
      significant = logical(), status = character(), note = character(),
      stringsAsFactors = FALSE
    ), n_tested = 0L, n_constant = 0L, n_significant = 0L))
  }
  coef_mat <- as.matrix(fit$coefficients)
  resid_mat <- as.matrix(fit$residuals)
  df <- nrow(X) - ncol(X)
  sigma2 <- colSums(resid_mat^2) / df
  qr_obj <- fit$qr
  XtXinv <- tryCatch(chol2inv(qr.R(qr_obj)), error = function(e) NULL)
  cvec <- built$cvec[colnames(X)]
  if (is.null(XtXinv)) {
    return(list(table = data.frame(
      model = character(), gene_id = character(), log2FC = numeric(),
      se = numeric(), t = numeric(), pvalue = numeric(), padj = numeric(),
      significant = logical(), status = character(), note = character(),
      stringsAsFactors = FALSE
    ), n_tested = 0L, n_constant = 0L, n_significant = 0L))
  }
  est <- as.numeric(crossprod(coef_mat, cvec))
  var_factor <- as.numeric(t(cvec) %*% XtXinv %*% cvec)
  se <- sqrt(sigma2 * var_factor)
  tstat <- est / se
  pval <- 2 * stats::pt(-abs(tstat), df = df)
  genes <- colnames(Y)
  if (is.null(genes)) genes <- rownames(expr)[seq_len(ncol(Y))]
  status <- rep("ok", length(genes))
  note <- rep("", length(genes))
  zero_var <- !is.finite(sigma2) | sigma2 <= 0
  status[zero_var] <- "zero_residual_variance"
  note[zero_var] <- "zero residual variance; p-value undefined (NA)"
  bad <- !is.finite(est) | !is.finite(se) | !is.finite(tstat)
  status[bad & !zero_var] <- "na_fit"
  note[bad & !zero_var] <- "non-finite effect/SE estimate"
  pval[status != "ok"] <- NA_real_
  tstat[status != "ok"] <- NA_real_
  se[status != "ok"] <- NA_real_
  finite_ok <- status == "ok" & is.finite(pval)
  padj <- rep(NA_real_, length(genes))
  if (any(finite_ok)) {
    padj[finite_ok] <- stats::p.adjust(pval[finite_ok], method = "BH")
  } else {
    finite_ok <- rep(FALSE, length(genes))
  }
  significant <- finite_ok & is.finite(padj) &
    padj <= cfg$padj_threshold & abs(est) >= cfg$lfc_threshold
  tab <- data.frame(
    model = rep(model_name, length(genes)),
    gene_id = genes,
    log2FC = as.numeric(est),
    se = as.numeric(se),
    t = as.numeric(tstat),
    pvalue = as.numeric(pval),
    padj = as.numeric(padj),
    significant = as.logical(significant),
    status = status,
    note = note,
    stringsAsFactors = FALSE
  )
  list(
    table = tab,
    n_tested = sum(status == "ok"),
    n_constant = sum(status != "ok"),
    n_significant = sum(significant, na.rm = TRUE)
  )
}

# ---------------------------------------------------------------------------
# Gene-level edgeR QL count model fits (opt-in; counts never modified)
# ---------------------------------------------------------------------------
bs_count_empty_table <- function() {
  data.frame(
    model = character(), gene_id = character(), log2FC = numeric(),
    logCPM = numeric(), F = numeric(), pvalue = numeric(), padj = numeric(),
    significant = logical(), status = character(), note = character(),
    stringsAsFactors = FALSE
  )
}

bs_fit_count_genes_edger <- function(counts, complete_samples, built, model_name, cfg) {
  empty <- bs_count_empty_table()
  fail <- function(status, note) {
    list(table = empty, status = status, note = note, reason = note,
         n_tested = 0L, n_constant = 0L, n_significant = 0L,
         normalization = NA_character_, package_version = NA_character_)
  }
  if (is.null(built) || !isTRUE(built$ok)) {
    return(fail(
      if (is.null(built)) "not_evaluated" else built$status,
      if (is.null(built)) "design not built" else built$note
    ))
  }
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    return(fail("unavailable_package",
                "R package edgeR is not installed; count/QL sensitivity model skipped (no silent fallback to OLS)"))
  }
  design <- built$design
  samples <- rownames(design)
  if (is.null(samples)) samples <- complete_samples
  if (length(samples) != nrow(design) || !all(samples %in% colnames(counts))) {
    return(fail("sample_mismatch", "design samples cannot be aligned to the validated counts matrix"))
  }
  df_res <- nrow(design) - ncol(design)
  if (!is.finite(df_res) || df_res < cfg$min_residual_df) {
    return(fail(
      "insufficient_residual_df",
      sprintf("residual df=%d < min_residual_df=%d; edgeR QL count model skipped",
              as.integer(df_res), as.integer(cfg$min_residual_df))
    ))
  }
  cv <- built$cvec[colnames(design)]
  if (length(cv) != ncol(design) || anyNA(cv) || any(!is.finite(cv))) {
    return(fail("invalid_contrast", "tested effect contrast cannot be aligned to design columns"))
  }
  counts_sub <- as.matrix(counts[, samples, drop = FALSE])
  storage.mode(counts_sub) <- "double"
  if (any(!is.finite(counts_sub)) || any(counts_sub < 0)) {
    return(fail("invalid_counts", "validated counts contain non-finite or negative values"))
  }
  pkg_version <- as.character(utils::packageVersion("edgeR"))
  norm_fallback <- FALSE
  norm_reason <- ""
  norm_fn <- "edgeR::normLibSizes"
  res <- tryCatch({
    dge <- edgeR::DGEList(counts = counts_sub)
    if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
      dge <- edgeR::normLibSizes(dge, method = "TMM")
    } else {
      norm_fn <- "edgeR::calcNormFactors"
      norm_fallback <- TRUE
      norm_reason <- "edgeR::normLibSizes is not exported; explicit calcNormFactors(method='TMM') compatibility fallback"
      dge <- edgeR::calcNormFactors(dge, method = "TMM")
    }
    dge <- edgeR::estimateDisp(dge, design, robust = TRUE)
    qlfit <- edgeR::glmQLFit(dge, design, robust = TRUE, legacy = FALSE)
    qlftest <- edgeR::glmQLFTest(qlfit, contrast = as.numeric(cv))
    tt <- edgeR::topTags(qlftest, n = Inf, adjust.method = "BH", sort.by = "none")$table
    req <- c("logFC", "logCPM", "F", "PValue", "FDR")
    miss <- setdiff(req, colnames(tt))
    if (length(miss)) {
      stop("edgeR topTags output lacks columns: ", paste(miss, collapse = ", "))
    }
    tt <- tt[rownames(counts_sub), , drop = FALSE]
    list(table = tt)
  }, error = function(e) e)
  if (inherits(res, "error")) {
    return(fail("fit_error", paste0("edgeR QL count model failed: ", conditionMessage(res))))
  }
  tt <- res$table
  genes <- rownames(counts_sub)
  if (is.null(genes)) genes <- rownames(counts)
  lfc <- as.numeric(tt$logFC)
  logcpm <- as.numeric(tt$logCPM)
  fstat <- as.numeric(tt$F)
  pvalue <- as.numeric(tt$PValue)
  padj <- as.numeric(tt$FDR)
  status <- rep("ok", length(genes))
  note <- rep("", length(genes))
  bad <- !is.finite(lfc) | !is.finite(pvalue) | !is.finite(padj)
  status[bad] <- "na_fit"
  note[bad] <- "non-finite edgeR QL effect/p-value/padj (e.g. zero counts or failed dispersion)"
  pvalue[bad] <- NA_real_
  padj[bad] <- NA_real_
  significant <- !bad & padj <= cfg$padj_threshold & abs(lfc) >= cfg$lfc_threshold
  tab <- data.frame(
    model = rep(model_name, length(genes)),
    gene_id = genes,
    log2FC = lfc,
    logCPM = logcpm,
    F = fstat,
    pvalue = pvalue,
    padj = padj,
    significant = as.logical(significant),
    status = status,
    note = note,
    stringsAsFactors = FALSE
  )
  list(
    table = tab, status = "ok", note = "",
    reason = if (nzchar(norm_reason)) norm_reason else "",
    n_tested = sum(status == "ok"), n_constant = sum(status != "ok"),
    n_significant = sum(significant, na.rm = TRUE),
    normalization = norm_fn, norm_fallback = norm_fallback,
    normalization_fallback_reason = norm_reason,
    package_version = pkg_version
  )
}

# ---------------------------------------------------------------------------
# Side-by-side sensitivity summary
# ---------------------------------------------------------------------------
bs_interpret_sensitivity <- function(status, n_compared, lfc_pearson, sign_agreement,
                                     n_shared, n_sig, n_base_sig) {
  if (!identical(status, "ok")) {
    return(sprintf("not evaluated (%s); no adjusted effect estimates are reported", status))
  }
  if (is.na(n_compared) || n_compared < 2L) {
    return("insufficient compared genes for sensitivity metrics")
  }
  material <- (is.finite(lfc_pearson) && lfc_pearson < 0.8) ||
    (is.finite(sign_agreement) && sign_agreement < 0.8)
  if (material) {
    return(paste(
      "effect estimates/signs change materially under this adjustment;",
      "results are sensitivity-dependent - report both unadjusted and adjusted models"
    ))
  }
  if (!identical(as.integer(n_shared), as.integer(n_sig)) ||
      !identical(as.integer(n_shared), as.integer(n_base_sig))) {
    return(paste(
      "effect estimates broadly stable but significant-gene sets differ;",
      "report both unadjusted and adjusted significant counts (avoid claiming a single corrected truth)"
    ))
  }
  "effect estimates and significant-gene set broadly stable under this adjustment"
}

bs_sensitivity_summary <- function(design_df, gene_tables, cfg, effect_desc,
                                   model_statuses) {
  base_model <- "unadjusted"
  base_tab <- gene_tables[[base_model]]
  base_ok <- if (!is.null(base_tab)) base_tab[base_tab$status == "ok", , drop = FALSE] else NULL
  base_sig <- if (!is.null(base_ok) && nrow(base_ok)) sum(base_ok$significant, na.rm = TRUE) else 0L
  rows <- list()
  for (i in seq_len(nrow(design_df))) {
    model <- design_df$model[i]
    status <- design_df$status[i]
    tab <- gene_tables[[model]]
    row_info <- design_df[i, , drop = FALSE]
    n_tested <- if (!is.null(tab)) sum(tab$status == "ok") else 0L
    n_sig <- if (!is.null(tab)) sum(tab$significant %in% TRUE) else 0L
    n_compared <- 0L
    lfc_pearson <- NA_real_; lfc_spearman <- NA_real_; sign_agreement <- NA_real_
    med_diff <- NA_real_; max_diff <- NA_real_
    n_shared <- NA_integer_; n_gained <- NA_integer_; n_lost <- NA_integer_
    jaccard <- NA_real_
    if (identical(model, base_model) && identical(status, "ok")) {
      interpretation <- "unadjusted baseline: no batch/surrogate adjustment (reference for sensitivity comparison)"
      n_compared <- n_tested
      if (n_tested > 0L) {
        lfc_pearson <- 1; lfc_spearman <- 1; sign_agreement <- 1
        med_diff <- 0; max_diff <- 0
        n_shared <- as.integer(n_sig); n_gained <- 0L; n_lost <- 0L
        jaccard <- if (n_sig > 0L) 1 else NA_real_
      }
    } else if (identical(status, "ok") && !is.null(tab) && !is.null(base_ok) && nrow(base_ok) && nrow(tab)) {
      ok_tab <- tab[tab$status == "ok", , drop = FALSE]
      m <- merge(
        base_ok[, c("gene_id", "log2FC", "significant")],
        ok_tab[, c("gene_id", "log2FC", "significant")],
        by = "gene_id", suffixes = c("_base", "_adj")
      )
      n_compared <- nrow(m)
      if (n_compared > 0L) {
        x <- m$log2FC_base; y <- m$log2FC_adj
        fin <- is.finite(x) & is.finite(y)
        if (sum(fin) >= 2L) {
          lfc_pearson <- suppressWarnings(stats::cor(x[fin], y[fin], method = "pearson"))
          rx <- rank(x[fin], ties.method = "average")
          ry <- rank(y[fin], ties.method = "average")
          lfc_spearman <- suppressWarnings(stats::cor(rx, ry, method = "pearson"))
          nz <- fin & x != 0 & y != 0
          sign_agreement <- if (any(nz)) mean(sign(x[nz]) == sign(y[nz])) else NA_real_
          d <- abs(y[fin] - x[fin])
          med_diff <- stats::median(d)
          max_diff <- max(d)
        }
        s_base <- m$gene_id[m$significant_base %in% TRUE]
        s_adj <- m$gene_id[m$significant_adj %in% TRUE]
        n_shared <- length(intersect(s_base, s_adj))
        n_gained <- length(setdiff(s_adj, s_base))
        n_lost <- length(setdiff(s_base, s_adj))
        union_n <- length(union(s_base, s_adj))
        jaccard <- if (union_n > 0L) n_shared / union_n else NA_real_
      }
      interpretation <- bs_interpret_sensitivity(
        status, n_compared, lfc_pearson, sign_agreement,
        if (is.na(n_shared)) 0L else n_shared, n_sig, base_sig
      )
    } else {
      interpretation <- sprintf("not evaluated (%s): %s", status, row_info$note)
    }
    rows[[length(rows) + 1L]] <- data.frame(
      model = model,
      design_formula = row_info$design_formula,
      status = status,
      n_samples = as.integer(row_info$n_samples),
      design_rank = as.integer(row_info$design_rank),
      residual_df = as.integer(row_info$residual_df),
      n_genes_tested = as.integer(n_tested),
      n_significant = as.integer(n_sig),
      baseline_model = base_model,
      baseline_n_genes_tested = as.integer(if (!is.null(base_ok)) nrow(base_ok) else 0L),
      baseline_n_significant = as.integer(base_sig),
      n_genes_compared = as.integer(n_compared),
      lfc_pearson = as.numeric(lfc_pearson),
      lfc_spearman = as.numeric(lfc_spearman),
      sign_agreement = as.numeric(sign_agreement),
      median_abs_lfc_diff = as.numeric(med_diff),
      max_abs_lfc_diff = as.numeric(max_diff),
      n_significant_shared = as.integer(n_shared),
      n_significant_gained = as.integer(n_gained),
      n_significant_lost = as.integer(n_lost),
      jaccard_significant = as.numeric(jaccard),
      interpretation = interpretation,
      warnings = row_info$warning_codes,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# HTML rendering (self-contained, offline, escaped)
# ---------------------------------------------------------------------------
bs_html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "NA"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&#39;", x, fixed = TRUE)
  x
}

bs_html_table <- function(df, caption, max_rows = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(sprintf("<p class=\"empty\">%s: no rows / not applicable.</p>", bs_html_escape(caption)))
  }
  total <- nrow(df)
  shown <- df
  truncated <- FALSE
  if (!is.null(max_rows) && total > max_rows) {
    shown <- df[seq_len(max_rows), , drop = FALSE]
    truncated <- TRUE
  }
  header <- paste0("<th>", bs_html_escape(names(shown)), "</th>", collapse = "")
  body <- vapply(seq_len(nrow(shown)), function(i) {
    cells <- vapply(shown, function(col) {
      v <- col[i]
      if (is.numeric(v) && length(v) == 1L && is.finite(v)) {
        format(v, digits = 6, trim = TRUE, scientific = FALSE)
      } else {
        bs_html_escape(v)
      }
    }, character(1))
    paste0("<tr>", paste0("<td>", cells, "</td>", collapse = ""), "</tr>")
  }, character(1))
  note <- if (truncated) {
    sprintf("<p class=\"empty\">Showing %d of %d rows; full table is in the TSV output.</p>", nrow(shown), total)
  } else ""
  sprintf(
    "<h3>%s</h3><div class=\"table-wrap\"><table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>%s",
    bs_html_escape(caption), header, paste(body, collapse = "\n"), note
  )
}

bs_render_html <- function(cfg, summary, design_df, confounding_df, components_df,
                           surrogates_df, sensitivity_df, diagnostics_df, methods_df,
                           genes_preview, status, warnings_list,
                           count_meta = NULL, count_design_df = NULL,
                           count_summary_df = NULL, count_genes_preview = NULL) {
  css <- paste(
    "body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:1.5rem auto;max-width:1400px;padding:0 1rem;color:#1b1b1b;line-height:1.45}",
    "h1{font-size:1.6rem}h2{font-size:1.25rem;margin-top:1.8rem;border-bottom:2px solid #e2e2e2;padding-bottom:.25rem}",
    ".table-wrap{overflow-x:auto;max-width:100%;margin:.5rem 0 1rem 0}",
    "table{border-collapse:collapse;font-size:.8rem;width:100%}",
    "th,td{border:1px solid #d7d7d7;padding:.25rem .4rem;text-align:left;vertical-align:top}",
    "th{background:#f3f5f8}",
    ".empty{color:#666;font-style:italic}",
    ".note{background:#fff8e1;border-left:4px solid #f0ad4e;padding:.6rem .8rem;margin:.8rem 0}",
    ".preserve{background:#e8f5e9;border-left:4px solid #2e7d32;padding:.6rem .8rem;margin:.8rem 0}",
    "code{background:#f1f3f5;padding:.1rem .25rem;border-radius:3px;font-size:.85em}",
    sep = "\n"
  )
  warn_html <- if (length(warnings_list)) {
    paste0(
      "<ul>",
      paste(vapply(warnings_list, function(w) {
        sprintf("<li><code>%s</code> [%s]: %s</li>",
                bs_html_escape(w$code), bs_html_escape(w$severity), bs_html_escape(w$message))
      }, character(1)), collapse = ""),
      "</ul>"
    )
  } else "<p>No warnings or guard failures recorded.</p>"
  lines <- c(
    "<!DOCTYPE html>",
    "<html lang=\"en\"><head><meta charset=\"utf-8\">",
    "<title>RTrans batch-effect sensitivity report</title>",
    "<style>", css, "</style></head><body>",
    "<h1>RTrans batch-effect modelling and sensitivity report</h1>",
    sprintf("<p>Status: <strong>%s</strong>. Tested effect: <code>%s: %s vs %s</code>. Model: per-gene OLS on log2(CPM+1) with explicit design matrices and BH FDR per model.</p>",
            bs_html_escape(status), bs_html_escape(cfg$effect$factor),
            bs_html_escape(cfg$effect$numerator), bs_html_escape(cfg$effect$denominator)),
    "<div class=\"preserve\"><strong>Counts are never modified:</strong> no batch correction, no expression modification, no sample imputation. Known batch columns and estimated surrogate factors are added only as design covariates in adjusted models; the unadjusted baseline is always reported side-by-side.</div>",
    sprintf(paste(
      "<p>Samples: %d total, %d complete/used, %d excluded (explicitly listed, never imputed);",
      "thresholds: padj &le; %s, |log2FC| &ge; %s, min_samples=%d, min_residual_df=%d,",
      "max_missing_fraction=%s, confounding_threshold=%s.</p>"
    ), as.integer(summary$n_rows), as.integer(summary$n_complete),
    as.integer(summary$n_excluded), bs_html_escape(cfg$padj_threshold),
    bs_html_escape(cfg$lfc_threshold), as.integer(cfg$min_samples),
    as.integer(cfg$min_residual_df), bs_html_escape(cfg$max_missing_fraction),
    bs_html_escape(cfg$confounding_threshold)),
    "<h2>Warnings and guard failures</h2>", warn_html,
    "<h2>Side-by-side sensitivity summary (with/without adjustment)</h2>",
    paste0("<p>Adjusted models are compared against the <code>unadjusted</code> baseline fitted on the same complete samples. ",
           "No adjustment is selected automatically; differences are reported transparently and adjusted results are not declared a single corrected truth.</p>"),
    bs_html_table(sensitivity_df, "batch_sensitivity_summary.tsv", max_rows = 50L),
    "<h2>Confounding between known batch and tested effect</h2>",
    bs_html_table(confounding_df, "batch_sensitivity_confounding.tsv", max_rows = 50L),
    "<h2>Design diagnostics</h2>",
    bs_html_table(design_df, "batch_sensitivity_design.tsv", max_rows = 50L),
    "<h2>Surrogate variables</h2>",
    sprintf("<p>Surrogate estimation: enabled=<code>%s</code>, method=<code>%s</code>, status=<code>%s</code>, selected=%d%s.</p>",
            bs_html_escape(cfg$surrogates$enabled), bs_html_escape(cfg$surrogates$method),
            bs_html_escape(if (is.null(summary$surrogates_status)) "" else summary$surrogates_status),
            as.integer(if (is.null(summary$surrogates_n_selected)) 0L else summary$surrogates_n_selected),
            if (!is.null(summary$surrogates_reason) && nzchar(as.character(summary$surrogates_reason)))
              paste0("; ", bs_html_escape(summary$surrogates_reason)) else ""),
    bs_html_table(components_df, "batch_sensitivity_surrogate_components.tsv", max_rows = 50L),
    bs_html_table(surrogates_df, "batch_sensitivity_surrogates.tsv (sample loadings used as covariates)", max_rows = 200L),
    "<h2>Gene-level sensitivity preview</h2>",
    "<p>Full per-gene estimates for every evaluated model are in <code>batch_sensitivity_genes.tsv</code>; preview below shows up to 200 rows.</p>",
    bs_html_table(genes_preview, "batch_sensitivity_genes.tsv (preview)", max_rows = 200L),
    "<h2>Diagnostics and explicit exclusions</h2>",
    bs_html_table(diagnostics_df, "batch_sensitivity_diagnostics.tsv", max_rows = 200L),
    "<h2>Methods and limitations</h2>",
    bs_html_table(methods_df, "batch_sensitivity_methods.tsv", max_rows = 100L),
    if (!is.null(count_meta) && !identical(as.character(count_meta$requested %||% cfg$count_model), "none")) {
      c(
        "<h2>Count/QL sensitivity model (exploratory; opt-in)</h2>",
        sprintf(paste(
          "<p>Count model: <code>%s</code> (requested <code>%s</code>), status <code>%s</code>.",
          "Counts are used as validated raw counts without modification; TMM normalization,",
          "estimateDisp(robust=TRUE), glmQLFit(robust=TRUE, legacy=FALSE) and glmQLFTest are",
          "fitted per design on the same complete samples. Separate outputs preserve the OLS tables.</p>"
        ), bs_html_escape(count_meta$model %||% ""),
           bs_html_escape(count_meta$requested %||% ""),
           bs_html_escape(count_meta$status %||% "")),
        bs_html_table(count_design_df, "batch_sensitivity_count_design.tsv", max_rows = 50L),
        bs_html_table(count_summary_df, "batch_sensitivity_count_summary.tsv", max_rows = 50L),
        bs_html_table(count_genes_preview, "batch_sensitivity_count_genes.tsv (preview)", max_rows = 200L),
        paste0("<p>Files: <code>batch_sensitivity_count_design.tsv</code>, ",
               "<code>batch_sensitivity_count_summary.tsv</code>, ",
               "<code>batch_sensitivity_count_genes.tsv</code>.</p>")
      )
    }
  )
  lines <- c(lines,
    "<h2>Files</h2>",
    paste0("<p>Tables are exported as TSV in <code>batch_sensitivity/</code> and listed in ",
           "<code>batch_sensitivity.manifest.json</code>: batch_sensitivity_samples.tsv, ",
           "batch_sensitivity_issues.tsv, batch_sensitivity_diagnostics.tsv, ",
           "batch_sensitivity_confounding.tsv, batch_sensitivity_design.tsv, ",
           "batch_sensitivity_surrogate_components.tsv, batch_sensitivity_surrogates.tsv, ",
           "batch_sensitivity_genes.tsv, batch_sensitivity_summary.tsv, ",
           "batch_sensitivity_methods.tsv, plus opt-in batch_sensitivity_count_*.tsv when ",
           "count_model: edgeR_ql.</p>"),
    "</body></html>"
  )
  paste(lines, collapse = "\n")
}
