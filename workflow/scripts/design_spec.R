# Canonical model-design specification helpers (issue #30).
#
# Single source of truth for design formula/contrast/paired specification
# parsing, design-matrix rank diagnostics and effect estimability checks.
# Shared by QC (step_qc.R), modern_de (modern_de_design_impl.R), time_course
# (time_course.R) and the paired helpers in common.R.  Pure base R so the
# functions are usable with or without Bioconductor packages.

design_spec_text <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  s <- trimws(as.character(x)[1])
  if (is.na(s) || !nzchar(s)) NULL else s
}

design_backtick <- function(x) {
  paste0("`", gsub("`", "\\\\`", x), "`")
}

design_quote_predictors <- function(predictors) {
  vapply(
    predictors,
    function(p) if (identical(make.names(p), p)) p else design_backtick(p),
    character(1)
  )
}

design_formula_display <- function(predictors) {
  paste("~", paste(design_quote_predictors(predictors), collapse = " + "))
}

design_rewrite_formula_expr <- function(expr, map) {
  if (is.symbol(expr)) {
    nm <- as.character(expr)
    if (nm %in% names(map)) return(as.name(map[[nm]]))
    return(expr)
  }
  if (is.call(expr)) {
    for (i in seq_along(expr)) {
      if (i == 1L) next
      ei <- tryCatch(expr[[i]], error = function(e) NULL)
      if (is.null(ei) || identical(ei, quote(expr = ))) next
      expr[[i]] <- design_rewrite_formula_expr(ei, map)
    }
  }
  expr
}

# Normalize a model `contrast` spec from JSON/config into a uniform result:
#   list(status, detail, factor, numerator, denominator, display)
# status: "absent" | "invalid" | "same_levels" | "ok".
# detail: "invalid_shape" | "incomplete" | "same_levels" | NULL.
design_normalize_contrast <- function(raw) {
  absent <- list(
    status = "absent", detail = NULL, factor = NULL, numerator = NULL,
    denominator = NULL, display = ""
  )
  if (is.null(raw)) return(absent)
  if (is.list(raw) && !length(raw)) return(absent)
  if (is.character(raw) && !length(raw)) return(absent)
  if (is.character(raw) && all(!nzchar(trimws(raw)))) return(absent)

  shape_ok <- TRUE
  if (is.list(raw) && !is.null(names(raw))) {
    factor <- design_spec_text(raw$factor)
    numerator <- design_spec_text(raw$numerator)
    denominator <- design_spec_text(raw$denominator)
  } else if (is.list(raw) && is.null(names(raw)) && length(raw) == 3L) {
    factor <- design_spec_text(raw[[1]])
    numerator <- design_spec_text(raw[[2]])
    denominator <- design_spec_text(raw[[3]])
  } else if (is.character(raw) && length(raw) == 3L) {
    factor <- design_spec_text(raw[1])
    numerator <- design_spec_text(raw[2])
    denominator <- design_spec_text(raw[3])
  } else {
    shape_ok <- FALSE
    factor <- numerator <- denominator <- NULL
  }
  if (!shape_ok) {
    return(list(
      status = "invalid", detail = "invalid_shape", factor = NULL,
      numerator = NULL, denominator = NULL, display = ""
    ))
  }
  if (is.null(factor) || is.null(numerator) || is.null(denominator)) {
    return(list(
      status = "invalid", detail = "incomplete", factor = factor,
      numerator = numerator, denominator = denominator, display = ""
    ))
  }
  display <- paste0(factor, ":", numerator, "_vs_", denominator)
  if (identical(numerator, denominator)) {
    return(list(
      status = "same_levels", detail = "same_levels", factor = factor,
      numerator = numerator, denominator = denominator, display = display
    ))
  }
  list(
    status = "ok", detail = NULL, factor = factor, numerator = numerator,
    denominator = denominator, display = display
  )
}

# Parse an explicit right-hand-side design formula.  Returns
#   list(ok, error, message, fstr, formula_input, predictors)
# error codes: invalid_formula_syntax | formula_has_response |
#              formula_no_explicit_predictors.
design_parse_formula <- function(formula_explicit) {
  out <- list(
    ok = FALSE, error = NULL, message = NULL, fstr = NULL,
    formula_input = NULL, predictors = NULL
  )
  if (is.null(formula_explicit)) {
    out$ok <- TRUE
    return(out)
  }
  fstr <- formula_explicit
  if (!startsWith(fstr, "~")) fstr <- paste("~", fstr)
  out$fstr <- fstr
  formula_input <- tryCatch(stats::as.formula(fstr), error = function(e) e)
  if (inherits(formula_input, "error")) {
    out$error <- "invalid_formula_syntax"
    out$message <- conditionMessage(formula_input)
    return(out)
  }
  terms_obj <- tryCatch(stats::terms(formula_input), error = function(e) e)
  if (inherits(terms_obj, "error")) {
    vars_only <- tryCatch(unique(all.vars(formula_input)), error = function(e) character())
    if (!length(vars_only) || any(vars_only == ".")) {
      out$error <- "formula_no_explicit_predictors"
      out$message <- "formula must reference explicit predictor columns"
    } else {
      out$error <- "invalid_formula_syntax"
      out$message <- conditionMessage(terms_obj)
    }
    return(out)
  }
  if (attr(terms_obj, "response") != 0L) {
    out$error <- "formula_has_response"
    out$message <- "formula must not contain a response variable"
    return(out)
  }
  predictors <- unique(all.vars(formula_input))
  if (!length(predictors) || any(predictors == ".")) {
    out$error <- "formula_no_explicit_predictors"
    out$message <- "formula must reference explicit predictor columns"
    return(out)
  }
  out$ok <- TRUE
  out$formula_input <- formula_input
  out$predictors <- predictors
  out
}

# Derive predictors and display formula from a legacy model name ("A + B").
design_derived_predictors <- function(model_name) {
  model_clean <- gsub("~", "", model_name, fixed = TRUE)
  predictors <- trimws(strsplit(model_clean, "+", fixed = TRUE)[[1]])
  predictors <- unique(predictors[nzchar(predictors)])
  list(predictors = predictors, formula = design_formula_display(predictors))
}

# Resolve paired/repeated-measures subject handling for a model spec.
#   list(ok, error, paired_model, subject_omitted, predictors,
#        formula, formula_source, changed)
# error codes: paired_true_requires_subject_in_formula |
#              paired_false_conflicts_subject_in_formula |
#              paired_false_conflicts_subject_in_derived |
#              paired_true_requires_subject_config.
design_resolve_paired <- function(formula_explicit, model_paired_flag,
                                  predictors, paired_cfg) {
  out <- list(
    ok = TRUE, error = NULL, paired_model = FALSE, subject_omitted = FALSE,
    predictors = predictors, formula = NULL, formula_source = NULL,
    changed = FALSE
  )
  active <- isTRUE(paired_cfg$active)
  if (active) {
    subj_col <- paired_cfg$subject_column
    subj_in <- subj_col %in% predictors
    if (!is.null(formula_explicit)) {
      if (isTRUE(model_paired_flag) && !subj_in) {
        out$ok <- FALSE
        out$error <- "paired_true_requires_subject_in_formula"
        return(out)
      }
      if (identical(model_paired_flag, FALSE) && subj_in) {
        out$ok <- FALSE
        out$error <- "paired_false_conflicts_subject_in_formula"
        return(out)
      }
      out$paired_model <- subj_in
      out$subject_omitted <- !subj_in && !identical(model_paired_flag, FALSE)
    } else {
      if (!identical(model_paired_flag, FALSE)) {
        if (!subj_in) {
          out$predictors <- unique(c(subj_col, predictors))
          out$formula <- design_formula_display(out$predictors)
          out$formula_source <- "derived_paired"
          out$changed <- TRUE
        }
        out$paired_model <- subj_col %in% out$predictors
      } else {
        out$paired_model <- subj_col %in% out$predictors
        if (out$paired_model) {
          out$ok <- FALSE
          out$error <- "paired_false_conflicts_subject_in_derived"
          return(out)
        }
      }
    }
  } else if (isTRUE(model_paired_flag)) {
    out$ok <- FALSE
    out$error <- "paired_true_requires_subject_config"
    return(out)
  }
  out
}

# Canonical design-matrix rank/aliasing diagnostics.
design_matrix_info <- function(design) {
  if (is.null(design) || !is.matrix(design)) {
    return(list(
      design_rows = NA_integer_, design_columns = NA_integer_,
      design_rank = NA_integer_, residual_df = NA_integer_,
      rank_deficient = NA, full_rank = NA, aliased_columns = character()
    ))
  }
  n_rows <- as.integer(nrow(design))
  n_cols <- as.integer(ncol(design))
  if (n_cols == 0L) {
    return(list(
      design_rows = n_rows, design_columns = 0L, design_rank = 0L,
      residual_df = n_rows, rank_deficient = FALSE, full_rank = FALSE,
      aliased_columns = character()
    ))
  }
  qr_design <- qr(design)
  rank <- as.integer(qr_design$rank)
  rank_def <- rank < n_cols
  aliased <- character()
  if (rank_def) {
    pivot <- qr_design$pivot
    aliased <- colnames(design)[pivot[seq.int(rank + 1L, n_cols)]]
    if (is.null(aliased)) aliased <- character()
  }
  list(
    design_rows = n_rows, design_columns = n_cols, design_rank = rank,
    residual_df = as.integer(n_rows - rank), rank_deficient = rank_def,
    full_rank = !rank_def, aliased_columns = aliased
  )
}

# TRUE when the linear combination `cvec` lies in the row space of `design`.
design_effect_estimable <- function(design, cvec) {
  if (is.null(design) || is.null(cvec)) return(FALSE)
  if (!is.matrix(design) || ncol(design) != length(cvec)) return(FALSE)
  if (anyNA(cvec) || any(!is.finite(as.numeric(cvec)))) return(FALSE)
  rank_design <- qr(design)$rank
  rank_ext <- qr(rbind(design, as.numeric(cvec)))$rank
  isTRUE(rank_ext == rank_design)
}

# Build a factor-level contrast vector (numerator - denominator) from the
# fitted design formula by evaluating two single-row model matrices.
#   list(status, levels, vector, numerator_present, denominator_present)
# status: not_factor | levels_missing | align_failed | na | zero | ok.
design_contrast_vector <- function(design, design_formula, meta, factor_safe,
                                   numerator, denominator) {
  if (!is.factor(meta[[factor_safe]])) {
    return(list(
      status = "not_factor", levels = character(), vector = NULL,
      numerator_present = FALSE, denominator_present = FALSE
    ))
  }
  lv <- levels(meta[[factor_safe]])
  num_ok <- numerator %in% lv
  den_ok <- denominator %in% lv
  if (!num_ok || !den_ok) {
    return(list(
      status = "levels_missing", levels = lv, vector = NULL,
      numerator_present = num_ok, denominator_present = den_ok
    ))
  }
  tmpl <- meta[1, , drop = FALSE]
  row_num <- tmpl
  row_den <- tmpl
  row_num[[factor_safe]] <- factor(numerator, levels = lv)
  row_den[[factor_safe]] <- factor(denominator, levels = lv)
  X2 <- tryCatch(
    stats::model.matrix(design_formula, data = rbind(row_num, row_den)),
    error = function(e) NULL
  )
  if (is.null(X2) || !all(colnames(design) %in% colnames(X2))) {
    return(list(
      status = "align_failed", levels = lv, vector = NULL,
      numerator_present = TRUE, denominator_present = TRUE
    ))
  }
  cv <- X2[1, colnames(design), drop = FALSE] - X2[2, colnames(design), drop = FALSE]
  cv <- as.numeric(cv)
  names(cv) <- colnames(design)
  if (anyNA(cv)) {
    return(list(
      status = "na", levels = lv, vector = cv,
      numerator_present = TRUE, denominator_present = TRUE
    ))
  }
  if (all(abs(cv) < 1e-12)) {
    return(list(
      status = "zero", levels = lv, vector = cv,
      numerator_present = TRUE, denominator_present = TRUE
    ))
  }
  list(
    status = "ok", levels = lv, vector = cv,
    numerator_present = TRUE, denominator_present = TRUE
  )
}

# Practical fixed-subject-effect thresholds documented by the scaling benchmark
# (issue #41): design columns grow ~ (#subjects + predictors); beyond these
# limits the per-subject dummy parameterization becomes unwieldy and
# random-effects/correlated-block alternatives should be considered.
PAIRED_FIXED_EFFECT_WARN_SUBJECTS <- 64L
PAIRED_FIXED_EFFECT_WARN_COLUMNS <- 65L
PAIRED_FIXED_EFFECT_WARN_CELLS <- 16384

# Scaling diagnostics for paired fixed-effect designs (issue #41).
paired_design_scaling <- function(design, n_subjects = NA_integer_) {
  info <- design_matrix_info(design)
  rows <- info$design_rows
  cols <- info$design_columns
  cells <- if (!is.na(rows) && !is.na(cols)) as.numeric(rows) * as.numeric(cols) else NA_real_
  bytes <- if (!is.na(cells)) cells * 8 else NA_real_
  subj <- suppressWarnings(as.integer(n_subjects))
  subject_flag <- !is.na(subj) && subj >= PAIRED_FIXED_EFFECT_WARN_SUBJECTS
  column_flag <- !is.na(cols) && cols >= PAIRED_FIXED_EFFECT_WARN_COLUMNS
  cell_flag <- !is.na(cells) && cells >= PAIRED_FIXED_EFFECT_WARN_CELLS
  large <- subject_flag || column_flag || cell_flag
  message <- ""
  if (large) {
    message <- sprintf(
      paste0("Large paired fixed-effect design: %s subject(s), %s coefficient column(s), ",
             "%s x %s design matrix (~%.1f KB); per-subject dummy fixed effects grow ",
             "linearly with subject count. Consider a random-effects / correlated-block ",
             "approach (limma duplicateCorrelation assessment) for large cohorts; fixed ",
             "subject effects estimate within-subject effects, not population-level variance."),
      if (is.na(subj)) "NA" else as.character(subj),
      if (is.na(cols)) "NA" else as.character(cols),
      if (is.na(rows)) "NA" else as.character(rows),
      if (is.na(cols)) "NA" else as.character(cols),
      if (is.na(bytes)) NA_real_ else bytes / 1024
    )
  }
  list(
    design_rows = rows, design_columns = cols,
    design_cells = cells, design_bytes = bytes,
    n_subjects = subj,
    warn_subjects = PAIRED_FIXED_EFFECT_WARN_SUBJECTS,
    warn_columns = PAIRED_FIXED_EFFECT_WARN_COLUMNS,
    warn_cells = PAIRED_FIXED_EFFECT_WARN_CELLS,
    large_design = isTRUE(large),
    trigger = if (subject_flag) "n_subjects" else if (column_flag) "design_columns" else if (cell_flag) "design_cells" else "",
    message = message
  )
}

# Unit effect vector for one non-intercept design coefficient (NULL if absent).
design_coefficient_vector <- function(design, coefficient) {
  if (is.null(design) || is.null(coefficient)) return(NULL)
  if (!(coefficient %in% colnames(design))) return(NULL)
  v <- stats::setNames(rep(0, ncol(design)), colnames(design))
  v[coefficient] <- 1
  v
}
