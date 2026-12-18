# Explicit time-to-event (survival) analysis helpers (issue #24).
#
# Scientific scope
# ----------------
# * Metadata-driven right-censored survival analysis: time, time unit, event
#   column, explicit event codes and explicit censoring codes are mandatory.
#   Event status is NEVER inferred from follow-up duration, column names or
#   missingness.
# * Gene-level Cox proportional hazards models associate continuous
#   log2(CPM + 1) expression (prior count 1, library size = sum of validated
#   raw counts per sample) with time-to-event outcomes, optionally adjusted
#   for explicit covariates.  HR/CI/Wald p-values are reported, with
#   Benjamini-Hochberg FDR across all tested genes and explicit limits
#   (top_genes, padj_cutoff, min_samples, min_events).
# * Optional pre-specified group analysis (group_column) reports Kaplan-Meier
#   medians per group and a rho=0 log-rank test.  Continuous expression is NOT
#   dichotomized for data-driven cutpoints.
# * Diagnostics: events-per-variable (EPV), convergence warnings, suspected
#   separation, and proportional-hazards (cox.zph) tests for top genes.
# * Assumptions and limitations are written to survival_methods.tsv, the
#   standalone HTML report and the manifest.

SV_TIME_UNITS <- c("days", "weeks", "months", "years")
SV_TIES <- c("efron", "breslow")
SV_PADJ_METHODS <- c("BH")
SV_DEFAULTS <- list(
  event_time_column = NULL,
  time_unit_column = NULL,
  subject_column = NULL,
  group_column = NULL,
  covariates = character(),
  reference_levels = list(),
  padj_cutoff = 0.05,
  ci_level = 0.95,
  ties = "efron",
  padj_method = "BH",
  min_samples = 10L,
  min_events = 5L,
  top_genes = 20L
)
SV_PH_ALPHA <- 0.05
SV_EPV_THRESHOLD <- 10
SV_EXPRESSION_SCALE <- "log2(CPM + 1); CPM = count / library_size * 1e6; library_size = sum of validated raw counts across genes per sample; prior count = 1"

sv_chr1 <- function(x, default = "") {
  if (is.null(x) || !length(x)) return(default)
  x <- as.character(x)[1]
  if (is.na(x)) default else x
}

sv_norm_code <- function(x) {
  out <- trimws(as.character(x))
  out[is.na(out)] <- ""
  num_re <- "^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$"
  is_num <- grepl(num_re, out)
  if (any(is_num)) {
    idx <- which(is_num)
    vals <- suppressWarnings(as.numeric(out[idx]))
    for (k in seq_along(idx)) {
      j <- idx[k]
      if (!is.finite(vals[k])) next
      if (vals[k] == round(vals[k])) {
        out[j] <- format(vals[k], scientific = FALSE, trim = TRUE, digits = 15)
      } else {
        out[j] <- format(vals[k], scientific = FALSE, trim = TRUE, digits = 15)
      }
    }
  }
  low <- tolower(out)
  out[low == "true"] <- "TRUE"
  out[low == "false"] <- "FALSE"
  out
}

sv_parse_finite <- function(x) {
  if (is.null(x) || !length(x)) return(NA_real_)
  s <- trimws(as.character(x)[1])
  if (is.na(s) || !nzchar(s)) return(NA_real_)
  num_re <- "^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$"
  if (!grepl(num_re, s)) return(NA_real_)
  v <- suppressWarnings(as.numeric(s))
  if (!is.finite(v)) NA_real_ else v
}

sv_normalize_time_unit <- function(x) {
  s <- tolower(trimws(sv_chr1(x)))
  map <- c(
    day = "days", days = "days", d = "days",
    week = "weeks", weeks = "weeks", wk = "weeks", wks = "weeks",
    month = "months", months = "months", mo = "months",
    year = "years", years = "years", yr = "years", yrs = "years"
  )
  if (!nzchar(s) || !(s %in% names(map))) return(NA_character_)
  unname(map[[s]])
}

sv_parse_code_list <- function(values, field) {
  if (is.null(values)) stop(sprintf("`survival.%s` must be provided explicitly", field))
  if (is.list(values)) {
    vals <- unlist(values, use.names = FALSE)
  } else {
    vals <- values
  }
  if (!length(vals)) {
    stop(sprintf("`survival.%s` must be a non-empty list of explicit codes", field))
  }
  if (any(vapply(vals, function(v) is.null(v) || (is.character(v) && !nzchar(trimws(v))), logical(1)))) {
    stop(sprintf("`survival.%s` entries must be non-empty scalar values", field))
  }
  codes <- sv_norm_code(vals)
  if (any(!nzchar(codes))) {
    stop(sprintf("`survival.%s` entries must be non-empty scalar values", field))
  }
  if (anyDuplicated(codes)) {
    stop(sprintf("`survival.%s` contains duplicate codes after normalization", field))
  }
  codes
}

sv_merge_config <- function(raw) {
  if (is.null(raw)) raw <- list()
  if (!is.list(raw)) stop("`survival` configuration must be a mapping")
  allowed <- c(
    "time_column", "time_unit", "event_column", "event_codes", "censor_codes",
    "event_time_column", "time_unit_column", "subject_column", "group_column",
    "covariates", "reference_levels", "padj_cutoff", "ci_level", "ties",
    "padj_method", "min_samples", "min_events", "top_genes"
  )
  unknown <- setdiff(names(raw), allowed)
  if (length(unknown)) {
    stop("unknown `survival` configuration key(s): ", paste(unknown, collapse = ", "))
  }
  required <- c("time_column", "time_unit", "event_column", "event_codes", "censor_codes")
  missing <- setdiff(required, names(raw))
  if (length(missing)) {
    stop("`survival` configuration is missing required explicit field(s): ",
         paste(missing, collapse = ", "))
  }
  req_str <- function(key) {
    v <- sv_chr1(raw[[key]])
    if (!nzchar(trimws(v))) stop(sprintf("`survival.%s` must be a non-empty string", key))
    trimws(v)
  }
  opt_str <- function(key) {
    v <- raw[[key]]
    if (is.null(v)) return(NULL)
    s <- sv_chr1(v)
    if (!nzchar(trimws(s))) stop(sprintf("`survival.%s` must be a non-empty string or null", key))
    trimws(s)
  }
  cfg <- list()
  cfg$time_column <- req_str("time_column")
  cfg$event_column <- req_str("event_column")
  cfg$time_unit <- req_str("time_unit")
  if (!(cfg$time_unit %in% SV_TIME_UNITS)) {
    stop(sprintf("`survival.time_unit` must be one of %s, got '%s'",
                 paste(SV_TIME_UNITS, collapse = ", "), cfg$time_unit))
  }
  cfg$event_codes <- sv_parse_code_list(raw[["event_codes"]], "event_codes")
  cfg$censor_codes <- sv_parse_code_list(raw[["censor_codes"]], "censor_codes")
  overlap <- intersect(cfg$event_codes, cfg$censor_codes)
  if (length(overlap)) {
    stop("`survival.event_codes` and `survival.censor_codes` must be disjoint; overlap: ",
         paste(overlap, collapse = ", "))
  }
  cfg$event_time_column <- opt_str("event_time_column")
  cfg$time_unit_column <- opt_str("time_unit_column")
  cfg$subject_column <- opt_str("subject_column")
  cfg$group_column <- opt_str("group_column")
  role_cols <- c(cfg$time_column, cfg$event_column, cfg$event_time_column,
                 cfg$time_unit_column)
  if (anyDuplicated(role_cols[!vapply(role_cols, is.null, logical(1))])) {
    stop("`survival` time/event columns must be distinct (time_column, event_column, event_time_column, time_unit_column)")
  }

  covars <- raw[["covariates"]]
  if (is.null(covars)) covars <- character()
  if (is.list(covars)) covars <- unlist(covars, use.names = FALSE)
  covars <- as.character(covars)
  if (anyNA(covars) || any(!nzchar(trimws(covars)))) {
    stop("`survival.covariates` must be a list of non-empty column names")
  }
  covars <- trimws(covars)
  if (anyDuplicated(covars)) stop("`survival.covariates` contains duplicate names")
  forbidden <- c(cfg$time_column, cfg$event_column, cfg$event_time_column)
  bad_cov <- intersect(covars, forbidden[!vapply(forbidden, is.null, logical(1))])
  if (length(bad_cov)) {
    stop("`survival.covariates` must not include time/event column(s): ",
         paste(bad_cov, collapse = ", "))
  }
  cfg$covariates <- covars

  refs <- raw[["reference_levels"]]
  if (is.null(refs)) refs <- list()
  if (!is.list(refs) || (length(refs) && is.null(names(refs)))) {
    stop("`survival.reference_levels` must be a mapping covariate -> reference level")
  }
  if (length(refs)) {
    ref_names <- names(refs)
    if (any(!nzchar(trimws(ref_names)))) {
      stop("`survival.reference_levels` keys must be non-empty covariate names")
    }
    for (nm in ref_names) {
      if (!(nm %in% covars)) {
        stop(sprintf("`survival.reference_levels` refers to covariate not listed in covariates: %s", nm))
      }
      lvl <- sv_chr1(refs[[nm]])
      if (!nzchar(trimws(lvl))) {
        stop(sprintf("`survival.reference_levels.%s` must be a non-empty level name", nm))
      }
      refs[[nm]] <- trimws(lvl)
    }
  }
  cfg$reference_levels <- refs

  read_num <- function(key, default, lower, upper, exclusive_lower = FALSE, integer = FALSE) {
    v <- raw[[key]]
    if (is.null(v)) v <- default
    if (is.logical(v) || !is.numeric(v) || length(v) != 1L || !is.finite(v)) {
      stop(sprintf("`survival.%s` must be a finite number", key))
    }
    if (integer && v != as.integer(v)) stop(sprintf("`survival.%s` must be an integer", key))
    if (exclusive_lower) {
      if (v <= lower) stop(sprintf("`survival.%s` must be > %s", key, lower))
    } else if (v < lower) {
      stop(sprintf("`survival.%s` must be >= %s", key, lower))
    }
    if (v > upper) stop(sprintf("`survival.%s` must be <= %s", key, upper))
    if (integer) as.integer(v) else as.numeric(v)
  }
  cfg$padj_cutoff <- read_num("padj_cutoff", SV_DEFAULTS$padj_cutoff, 0, 1, TRUE)
  cfg$ci_level <- read_num("ci_level", SV_DEFAULTS$ci_level, 0, 1, TRUE)
  cfg$min_samples <- read_num("min_samples", SV_DEFAULTS$min_samples, 2, Inf, FALSE, TRUE)
  cfg$min_events <- read_num("min_events", SV_DEFAULTS$min_events, 1, Inf, FALSE, TRUE)
  cfg$top_genes <- read_num("top_genes", SV_DEFAULTS$top_genes, 1, Inf, FALSE, TRUE)
  ties <- raw[["ties"]]
  if (is.null(ties)) ties <- SV_DEFAULTS$ties
  ties <- sv_chr1(ties)
  if (!(ties %in% SV_TIES)) stop("`survival.ties` must be 'efron' or 'breslow'")
  cfg$ties <- ties
  pm <- raw[["padj_method"]]
  if (is.null(pm)) pm <- SV_DEFAULTS$padj_method
  pm <- sv_chr1(pm)
  if (!(pm %in% SV_PADJ_METHODS)) stop("`survival.padj_method` must be 'BH'")
  cfg$padj_method <- pm
  cfg
}

sv_empty_issues <- function() {
  data.frame(
    row = integer(), sample = character(), subject = character(),
    field = character(), code = character(), severity = character(),
    detail = character(), stringsAsFactors = FALSE
  )
}

sv_validate_metadata <- function(samples, cfg) {
  header <- colnames(samples)
  if (is.null(header)) stop("samples table has no header")
  header <- trimws(header)
  colnames(samples) <- header
  if (!("Sample names" %in% header)) {
    stop("samples table has no 'Sample names' column")
  }
  needed <- c(cfg$time_column, cfg$event_column, cfg$event_time_column,
              cfg$time_unit_column, cfg$subject_column, cfg$group_column,
              cfg$covariates)
  needed <- as.character(needed)
  needed <- needed[!is.na(needed) & nzchar(needed)]
  missing_cols <- setdiff(needed, header)
  if (length(missing_cols)) {
    stop("survival column(s) not found in samples table: ",
         paste(missing_cols, collapse = ", "))
  }
  cell <- function(i, col) {
    if (is.null(col) || is.na(col) || !nzchar(col) || !(col %in% header)) return("")
    v <- samples[[col]][i]
    if (is.na(v)) "" else trimws(as.character(v))
  }
  n <- nrow(samples)
  sample_vals <- vapply(seq_len(n), function(i) cell(i, "Sample names"), character(1))
  subject_vals <- if (!is.null(cfg$subject_column)) {
    vapply(seq_len(n), function(i) cell(i, cfg$subject_column), character(1))
  } else rep("", n)
  sample_counts <- table(sample_vals[nzchar(sample_vals)])
  subject_counts <- if (!is.null(cfg$subject_column)) {
    table(subject_vals[nzchar(subject_vals)])
  } else integer()

  records <- vector("list", n)
  issues <- list()
  add_issue <- function(row, sample, subject, field, code, detail) {
    issues[[length(issues) + 1L]] <<- data.frame(
      row = as.integer(row), sample = sample, subject = subject,
      field = field, code = code, severity = "error", detail = detail,
      stringsAsFactors = FALSE
    )
  }

  for (i in seq_len(n)) {
    sample <- sample_vals[i]
    subject <- subject_vals[i]
    base_codes <- character()
    cov_codes <- character()
    group_codes <- character()

    if (!nzchar(sample)) {
      add_issue(i, sample, subject, "Sample names", "missing_sample_name",
                "Sample names cell is empty")
      base_codes <- c(base_codes, "missing_sample_name")
    } else if (!is.na(sample_counts[sample]) && sample_counts[[sample]] > 1L) {
      add_issue(i, sample, subject, "Sample names", "duplicate_sample",
                sprintf("sample '%s' appears %d times", sample, as.integer(sample_counts[[sample]])))
      base_codes <- c(base_codes, "duplicate_sample")
    }

    if (!is.null(cfg$subject_column)) {
      if (!nzchar(subject)) {
        add_issue(i, sample, subject, cfg$subject_column, "missing_subject",
                  sprintf("subject column '%s' is empty", cfg$subject_column))
        base_codes <- c(base_codes, "missing_subject")
      } else if (!is.na(subject_counts[subject]) && subject_counts[[subject]] > 1L) {
        add_issue(i, sample, subject, cfg$subject_column, "duplicate_subject",
                  sprintf("subject '%s' appears %d times", subject, as.integer(subject_counts[[subject]])))
        base_codes <- c(base_codes, "duplicate_subject")
      }
    }

    t_raw <- cell(i, cfg$time_column)
    time_val <- NA_real_
    if (!nzchar(t_raw)) {
      add_issue(i, sample, subject, cfg$time_column, "missing_time",
                sprintf("time column '%s' is empty", cfg$time_column))
      base_codes <- c(base_codes, "missing_time")
    } else {
      tp <- sv_parse_finite(t_raw)
      if (is.na(tp)) {
        add_issue(i, sample, subject, cfg$time_column, "non_numeric_time",
                  sprintf("non-numeric time value '%s'", t_raw))
        base_codes <- c(base_codes, "non_numeric_time")
      } else if (tp < 0) {
        add_issue(i, sample, subject, cfg$time_column, "negative_time",
                  sprintf("negative time value '%s'", t_raw))
        base_codes <- c(base_codes, "negative_time")
      } else if (tp == 0) {
        add_issue(i, sample, subject, cfg$time_column, "zero_time",
                  sprintf("zero time value '%s' (must be > 0)", t_raw))
        base_codes <- c(base_codes, "zero_time")
      } else {
        time_val <- tp
      }
    }

    u_raw <- if (!is.null(cfg$time_unit_column)) cell(i, cfg$time_unit_column) else ""
    if (!is.null(cfg$time_unit_column)) {
      if (!nzchar(u_raw)) {
        add_issue(i, sample, subject, cfg$time_unit_column, "missing_time_unit",
                  sprintf("time unit column '%s' is empty", cfg$time_unit_column))
        base_codes <- c(base_codes, "missing_time_unit")
      } else {
        u_norm <- sv_normalize_time_unit(u_raw)
        if (is.na(u_norm)) {
          add_issue(i, sample, subject, cfg$time_unit_column, "invalid_time_unit",
                    sprintf("unknown time unit '%s' (expected one of %s)",
                            u_raw, paste(SV_TIME_UNITS, collapse = ", ")))
          base_codes <- c(base_codes, "invalid_time_unit")
        } else if (!identical(u_norm, cfg$time_unit)) {
          add_issue(i, sample, subject, cfg$time_unit_column, "incompatible_time_unit",
                    sprintf("record unit '%s' (%s) differs from configured time_unit '%s'",
                            u_raw, u_norm, cfg$time_unit))
          base_codes <- c(base_codes, "incompatible_time_unit")
        }
      }
    }

    e_raw <- cell(i, cfg$event_column)
    status <- NA_integer_
    if (!nzchar(e_raw)) {
      add_issue(i, sample, subject, cfg$event_column, "missing_event",
                sprintf("event column '%s' is empty", cfg$event_column))
      base_codes <- c(base_codes, "missing_event")
    } else {
      e_code <- sv_norm_code(e_raw)
      if (e_code %in% cfg$event_codes) {
        status <- 1L
      } else if (e_code %in% cfg$censor_codes) {
        status <- 0L
      } else {
        add_issue(i, sample, subject, cfg$event_column, "unknown_event_code",
                  sprintf("event value '%s' is neither an explicit event code [%s] nor a censoring code [%s]",
                          e_raw, paste(sort(cfg$event_codes), collapse = ", "),
                          paste(sort(cfg$censor_codes), collapse = ", ")))
        base_codes <- c(base_codes, "unknown_event_code")
      }
    }

    et_raw <- if (!is.null(cfg$event_time_column)) cell(i, cfg$event_time_column) else ""
    time_used <- NA_real_
    if (!is.null(cfg$event_time_column)) {
      if (!is.na(status) && status == 1L) {
        if (!nzchar(et_raw)) {
          add_issue(i, sample, subject, cfg$event_time_column, "missing_event_time",
                    sprintf("event-coded record has empty '%s'", cfg$event_time_column))
          base_codes <- c(base_codes, "missing_event_time")
        } else {
          et_val <- sv_parse_finite(et_raw)
          if (is.na(et_val)) {
            add_issue(i, sample, subject, cfg$event_time_column, "non_numeric_event_time",
                      sprintf("non-numeric event time value '%s'", et_raw))
            base_codes <- c(base_codes, "non_numeric_event_time")
          } else if (et_val <= 0) {
            add_issue(i, sample, subject, cfg$event_time_column, "non_positive_event_time",
                      sprintf("event time value '%s' must be > 0", et_raw))
            base_codes <- c(base_codes, "non_positive_event_time")
          } else if (!is.na(time_val) && et_val > time_val) {
            add_issue(i, sample, subject, cfg$event_time_column, "event_after_followup",
                      sprintf("event time '%s' exceeds follow-up time '%s' (censoring/follow-up precedes event)",
                              et_raw, t_raw))
            base_codes <- c(base_codes, "event_after_followup")
          } else if (!is.na(time_val)) {
            time_used <- et_val
          }
        }
      } else if (!is.na(status) && status == 0L) {
        if (nzchar(et_raw)) {
          add_issue(i, sample, subject, cfg$event_time_column, "event_time_for_censored",
                    sprintf("censored record has a non-empty event time '%s' (conflicting event/censoring record)", et_raw))
          base_codes <- c(base_codes, "event_time_for_censored")
        } else if (!is.na(time_val)) {
          time_used <- time_val
        }
      }
    } else if (!is.na(status) && !is.na(time_val)) {
      time_used <- time_val
    }

    cov_values <- list()
    for (cov in cfg$covariates) {
      v_raw <- cell(i, cov)
      if (!nzchar(v_raw)) {
        add_issue(i, sample, subject, cov, "missing_covariate",
                  sprintf("covariate column '%s' is empty", cov))
        cov_codes <- c(cov_codes, paste0("missing_covariate:", cov))
      } else if (cov %in% names(cfg$reference_levels)) {
        cov_values[[cov]] <- v_raw
      } else {
        v_num <- sv_parse_finite(v_raw)
        if (is.na(v_num)) {
          add_issue(i, sample, subject, cov, "non_numeric_covariate",
                    sprintf("non-numeric covariate value '%s' for continuous covariate '%s' (configure reference_levels to treat it as categorical)",
                            v_raw, cov))
          cov_codes <- c(cov_codes, paste0("non_numeric_covariate:", cov))
        } else {
          cov_values[[cov]] <- v_num
        }
      }
    }

    group_val <- ""
    if (!is.null(cfg$group_column)) {
      group_val <- cell(i, cfg$group_column)
      if (!nzchar(group_val)) {
        add_issue(i, sample, subject, cfg$group_column, "missing_group",
                  sprintf("group column '%s' is empty", cfg$group_column))
        group_codes <- c(group_codes, "missing_group")
      }
    }

    included_base <- length(base_codes) == 0L && !is.na(status) && !is.na(time_used)
    included_gene <- included_base && length(cov_codes) == 0L
    included_group <- included_base && !is.null(cfg$group_column) && length(group_codes) == 0L
    records[[i]] <- list(
      row = i,
      sample = sample,
      subject = if (!is.null(cfg$subject_column)) subject else sample,
      time_raw = t_raw,
      event_raw = e_raw,
      event_time_raw = et_raw,
      time_unit_raw = u_raw,
      time_used = time_used,
      status = status,
      group = group_val,
      covariates = cov_values,
      included_base = included_base,
      included_gene = included_gene,
      included_group = included_group,
      exclusion_codes = unique(c(base_codes, cov_codes, group_codes))
    )
  }

  issues_df <- if (length(issues)) do.call(rbind, issues) else sv_empty_issues()
  gene_recs <- Filter(function(r) isTRUE(r$included_gene), records)
  group_recs <- Filter(function(r) isTRUE(r$included_group), records)
  base_recs <- Filter(function(r) isTRUE(r$included_base), records)
  issues_by_code <- list()
  if (nrow(issues_df)) {
    tb <- table(issues_df$code)
    for (nm in names(tb)) issues_by_code[[nm]] <- as.integer(tb[[nm]])
  }
  summary <- list(
    n_rows = n,
    n_base_valid = length(base_recs),
    n_gene_included = length(gene_recs),
    n_group_included = length(group_recs),
    n_events_gene = sum(vapply(gene_recs, function(r) identical(as.integer(r$status), 1L), logical(1))),
    n_censored_gene = sum(vapply(gene_recs, function(r) identical(as.integer(r$status), 0L), logical(1))),
    n_issues = nrow(issues_df),
    issues_by_code = issues_by_code
  )
  list(records = records, issues = issues_df, summary = summary)
}

sv_summarize_records <- function(records, issues) {
  gene_recs <- Filter(function(r) isTRUE(r$included_gene), records)
  group_recs <- Filter(function(r) isTRUE(r$included_group), records)
  base_recs <- Filter(function(r) isTRUE(r$included_base), records)
  issues_by_code <- list()
  if (!is.null(issues) && nrow(issues)) {
    tb <- table(issues$code)
    for (nm in names(tb)) issues_by_code[[nm]] <- as.integer(tb[[nm]])
  }
  list(
    n_rows = length(records),
    n_base_valid = length(base_recs),
    n_gene_included = length(gene_recs),
    n_group_included = length(group_recs),
    n_events_gene = sum(vapply(gene_recs, function(r) identical(as.integer(r$status), 1L), logical(1))),
    n_censored_gene = sum(vapply(gene_recs, function(r) identical(as.integer(r$status), 0L), logical(1))),
    n_issues = if (is.null(issues)) 0L else nrow(issues),
    issues_by_code = issues_by_code
  )
}

# ---- covariate encoding (explicit reference levels for categorical) --------
sv_build_covariates <- function(records, cfg) {
  n <- length(records)
  if (!length(cfg$covariates)) {
    return(list(df = data.frame(row.names = seq_len(n)), terms = character(),
                specs = data.frame(covariate = character(), type = character(),
                                   reference_level = character(), levels = character(),
                                   model_term = character(), stringsAsFactors = FALSE)))
  }
  df <- data.frame(row.names = seq_len(n))
  specs <- list()
  terms <- character()
  for (j in seq_along(cfg$covariates)) {
    cov <- cfg$covariates[j]
    vals <- vapply(records, function(r) {
      v <- r$covariates[[cov]]
      if (is.null(v)) NA_character_ else as.character(v)
    }, character(1))
    if (!anyNA(vals) && all(nzchar(trimws(vals)))) {
      if (cov %in% names(cfg$reference_levels)) {
        ref <- cfg$reference_levels[[cov]]
        levels_all <- sort(unique(trimws(vals)))
        if (!(ref %in% levels_all)) {
          stop(sprintf("`survival.reference_levels.%s` reference level '%s' is not present in the samples table", cov, ref))
        }
        others <- setdiff(levels_all, ref)
        if (!length(others)) {
          stop(sprintf("categorical covariate '%s' has no non-reference levels (reference='%s')", cov, ref))
        }
        for (k in seq_along(others)) {
          term <- sprintf("cov%d_level%d", j, k)
          df[[term]] <- as.numeric(trimws(vals) == others[k])
          terms <- c(terms, term)
          specs[[length(specs) + 1L]] <- data.frame(
            covariate = cov, type = "categorical", reference_level = ref,
            levels = paste(levels_all, collapse = ";"), model_term = term,
            stringsAsFactors = FALSE
          )
        }
      } else {
        num <- vapply(vals, sv_parse_finite, numeric(1))
        if (anyNA(num)) {
          stop(sprintf("covariate '%s' has non-numeric values; add survival.reference_levels.%s to treat it as categorical", cov, cov))
        }
        term <- sprintf("cov%d", j)
        df[[term]] <- as.numeric(num)
        terms <- c(terms, term)
        specs[[length(specs) + 1L]] <- data.frame(
          covariate = cov, type = "continuous", reference_level = "",
          levels = "", model_term = term, stringsAsFactors = FALSE
        )
      }
    } else {
      stop(sprintf("covariate '%s' contains missing values among records passed to covariate encoding", cov))
    }
  }
  specs_df <- if (length(specs)) do.call(rbind, specs) else data.frame(
    covariate = character(), type = character(), reference_level = character(),
    levels = character(), model_term = character(), stringsAsFactors = FALSE)
  list(df = df, terms = terms, specs = specs_df)
}

# ---- Cox proportional hazards per gene -------------------------------------
sv_fit_one_cox <- function(expr, time, status, cov_df, cfg, x_keep = FALSE, ph = FALSE) {
  df_model <- data.frame(stime = as.numeric(time), sstatus = as.integer(status),
                         .sv_expr = as.numeric(expr), stringsAsFactors = FALSE)
  cov_names <- if (!is.null(cov_df) && ncol(cov_df) > 0L) colnames(cov_df) else character()
  if (length(cov_names)) {
    df_model <- cbind(df_model, cov_df)
  }
  rhs_terms <- paste(c(".sv_expr", cov_names), collapse = " + ")
  fml <- stats::as.formula(paste("survival::Surv(stime, sstatus) ~", rhs_terms))
  warns <- character()
  fit <- tryCatch(
    withCallingHandlers(
      survival::coxph(
        fml,
        data = df_model, ties = cfg$ties, x = x_keep, y = TRUE,
        singular.ok = FALSE
      ),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) structure(list(error = conditionMessage(e)), class = "sv_cox_error")
  )
  if (inherits(fit, "sv_cox_error")) {
    return(list(ok = FALSE, status = "error", detail = fit$error,
                warns = paste(warns, collapse = " | ")))
  }
  coefs <- tryCatch(stats::coef(fit), error = function(e) NULL)
  if (is.null(coefs) || !(".sv_expr" %in% names(coefs))) {
    return(list(ok = FALSE, status = "not_estimable",
                detail = "expression coefficient not present in fitted model",
                warns = paste(warns, collapse = " | ")))
  }
  beta <- as.numeric(coefs[[".sv_expr"]])
  vc <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  se <- if (!is.null(vc) && ".sv_expr" %in% rownames(vc) && ".sv_expr" %in% colnames(vc)) {
    sqrt(as.numeric(vc[".sv_expr", ".sv_expr"]))
  } else NA_real_
  if (!is.finite(beta) || !is.finite(se) || se <= 0) {
    return(list(ok = FALSE, status = "not_estimable",
                detail = "non-finite coefficient or standard error (possible separation/collinearity)",
                warns = paste(warns, collapse = " | ")))
  }
  sep_warn <- any(grepl("infinite|converged before variable|did not converge", warns,
                        ignore.case = TRUE))
  separated <- sep_warn || abs(beta) > 15 || se > 10
  z <- beta / se
  p <- 2 * stats::pnorm(-abs(z))
  zcrit <- stats::qnorm(1 - (1 - cfg$ci_level) / 2)
  res <- list(
    ok = TRUE, status = "ok", detail = "",
    warns = paste(warns, collapse = " | "),
    beta = beta, se = se, z = z, p = p,
    hr = exp(beta), ci_low = exp(beta - zcrit * se), ci_high = exp(beta + zcrit * se),
    separation_suspected = separated,
    fit = if (x_keep) fit else NULL
  )
  if (isTRUE(ph) && !is.null(res$fit)) {
    zph <- tryCatch(
      withCallingHandlers(
        survival::cox.zph(res$fit, transform = "km"),
        warning = function(w) invokeRestart("muffleWarning")
      ),
      error = function(e) NULL
    )
    if (is.null(zph) || !is.matrix(zph$table)) {
      res$ph_status <- "error"
      res$ph_detail <- "cox.zph failed"
      res$ph_p <- NA_real_
      res$ph_global_p <- NA_real_
    } else {
      rn <- rownames(zph$table)
      idx <- which(rn == ".sv_expr")
      if (!length(idx)) idx <- which(rn != "GLOBAL")[1]
      gidx <- which(rn == "GLOBAL")
      res$ph_p <- if (length(idx) && !is.na(idx)) as.numeric(zph$table[idx, "p"]) else NA_real_
      res$ph_global_p <- if (length(gidx) && !is.na(gidx)) as.numeric(zph$table[gidx, "p"]) else NA_real_
      res$ph_status <- if (is.finite(res$ph_p) && is.finite(res$ph_global_p)) "ok" else "not_estimable"
      res$ph_detail <- ""
    }
  }
  res
}

sv_fit_gene_associations <- function(expr_mat, time, status, cov_list, cfg) {
  expr_mat <- as.matrix(expr_mat)
  storage.mode(expr_mat) <- "double"
  n <- length(time)
  if (ncol(expr_mat) != n) stop("expression matrix columns must match survival records")
  if (n < cfg$min_samples) {
    stop(sprintf("survival gene analysis requires at least min_samples=%d samples, got %d",
                 cfg$min_samples, n))
  }
  n_events <- sum(status == 1L)
  if (n_events < cfg$min_events) {
    stop(sprintf("survival gene analysis requires at least min_events=%d events, got %d",
                 cfg$min_events, n_events))
  }
  cov_df <- cov_list$df
  n_coef <- 1L + ncol(cov_df)
  genes <- rownames(expr_mat)
  if (is.null(genes) || anyNA(genes) || any(!nzchar(genes))) {
    stop("expression matrix must have non-empty unique gene IDs as rownames")
  }
  rows <- vector("list", length(genes))
  for (g in seq_along(genes)) {
    x <- as.numeric(expr_mat[g, ])
    base <- list(
      gene_id = genes[g], n_samples = n, n_events = n_events,
      n_coefficients = n_coef,
      events_per_variable = if (n_coef > 0) round(n_events / n_coef, 4) else NA_real_
    )
    if (length(x) < 2L || !all(is.finite(x)) || stats::sd(x) < 1e-12 ||
        diff(range(x)) <= 1e-12) {
      rows[[g]] <- data.frame(
        gene_id = genes[g], n_samples = n, n_events = n_events,
        n_coefficients = n_coef,
        events_per_variable = base$events_per_variable,
        coefficient = NA_real_, hazard_ratio = NA_real_, se = NA_real_,
        z = NA_real_, p_value = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
        padj = NA_real_, status = "skipped_constant_expression",
        convergence_warnings = "", separation_suspected = FALSE,
        low_epv = NA,
        detail = "constant expression across included samples; no model fitted",
        stringsAsFactors = FALSE
      )
      next
    }
    fit <- sv_fit_one_cox(x, time, status, cov_df, cfg, x_keep = FALSE, ph = FALSE)
    low_epv <- (n_events / n_coef) < SV_EPV_THRESHOLD
    if (!isTRUE(fit$ok)) {
      rows[[g]] <- data.frame(
        gene_id = genes[g], n_samples = n, n_events = n_events,
        n_coefficients = n_coef, events_per_variable = base$events_per_variable,
        coefficient = NA_real_, hazard_ratio = NA_real_, se = NA_real_,
        z = NA_real_, p_value = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
        padj = NA_real_, status = fit$status,
        convergence_warnings = if (is.null(fit$warns)) "" else fit$warns,
        separation_suspected = FALSE, low_epv = low_epv,
        detail = if (is.null(fit$detail)) "" else fit$detail,
        stringsAsFactors = FALSE
      )
    } else {
      rows[[g]] <- data.frame(
        gene_id = genes[g], n_samples = n, n_events = n_events,
        n_coefficients = n_coef, events_per_variable = base$events_per_variable,
        coefficient = fit$beta, hazard_ratio = fit$hr, se = fit$se,
        z = fit$z, p_value = fit$p, ci_low = fit$ci_low, ci_high = fit$ci_high,
        padj = NA_real_, status = "ok", convergence_warnings = fit$warns,
        separation_suspected = isTRUE(fit$separation_suspected),
        low_epv = low_epv, detail = "",
        stringsAsFactors = FALSE
      )
    }
  }
  tab <- do.call(rbind, rows)
  ok <- tab$status == "ok" & is.finite(tab$p_value)
  if (any(ok)) {
    tab$padj[ok] <- stats::p.adjust(tab$p_value[ok], method = cfg$padj_method)
  }
  tab$fdr_significant <- !is.na(tab$padj) & tab$padj <= cfg$padj_cutoff
  list(table = tab,
       summary = list(
         n_genes_total = nrow(tab),
         n_genes_tested = sum(ok),
         n_genes_skipped_constant = sum(tab$status == "skipped_constant_expression"),
         n_genes_error = sum(!(tab$status %in% c("ok", "skipped_constant_expression"))),
         n_significant = sum(tab$fdr_significant),
         n_low_epv = sum(tab$low_epv[tab$status == "ok"], na.rm = TRUE),
         n_separation_suspected = sum(tab$separation_suspected[tab$status == "ok"], na.rm = TRUE)
       ))
}

sv_top_genes_table <- function(assoc, cfg) {
  ok <- assoc$table[assoc$table$status == "ok" & is.finite(assoc$table$padj), , drop = FALSE]
  if (!nrow(ok)) {
    ok$rank <- integer(0)
    return(ok[, c("rank", setdiff(colnames(ok), "rank")), drop = FALSE])
  }
  ord <- order(ok$padj, ok$p_value, ok$gene_id)
  ok <- ok[ord, , drop = FALSE]
  ok <- utils::head(ok, cfg$top_genes)
  ok$rank <- seq_len(nrow(ok))
  ok[, c("rank", setdiff(colnames(ok), "rank")), drop = FALSE]
}

sv_ph_diagnostics <- function(expr_mat, time, status, cov_list, genes, cfg) {
  if (!length(genes)) {
    return(data.frame(gene_id = character(), ph_p_value = numeric(),
                      ph_global_p_value = numeric(), ph_violated = logical(),
                      status = character(), detail = character(),
                      stringsAsFactors = FALSE))
  }
  rows <- vector("list", length(genes))
  for (k in seq_along(genes)) {
    g <- genes[k]
    x <- as.numeric(expr_mat[g, ])
    fit <- sv_fit_one_cox(x, time, status, cov_list$df, cfg, x_keep = TRUE, ph = TRUE)
    if (!isTRUE(fit$ok)) {
      rows[[k]] <- data.frame(
        gene_id = g, ph_p_value = NA_real_, ph_global_p_value = NA_real_,
        ph_violated = NA, status = paste0("fit_", fit$status),
        detail = if (is.null(fit$detail)) "" else fit$detail,
        stringsAsFactors = FALSE
      )
    } else {
      ph_p <- if (is.null(fit$ph_p)) NA_real_ else fit$ph_p
      rows[[k]] <- data.frame(
        gene_id = g, ph_p_value = ph_p,
        ph_global_p_value = if (is.null(fit$ph_global_p)) NA_real_ else fit$ph_global_p,
        ph_violated = if (is.finite(ph_p)) ph_p < SV_PH_ALPHA else NA,
        status = if (is.null(fit$ph_status)) "error" else fit$ph_status,
        detail = if (is.null(fit$ph_detail)) "" else fit$ph_detail,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

# ---- optional pre-specified group Kaplan-Meier / log-rank ------------------
sv_group_km_summary <- function(time, status, group) {
  groups <- sort(unique(as.character(group)))
  rows <- vector("list", length(groups))
  for (k in seq_along(groups)) {
    g <- groups[k]
    sel <- as.character(group) == g
    t <- as.numeric(time[sel])
    s <- as.integer(status[sel])
    km_df <- data.frame(stime = t, sstatus = s)
    fit <- tryCatch(
      survival::survfit(survival::Surv(stime, sstatus) ~ 1, data = km_df),
      error = function(e) NULL
    )
    med <- NA_real_
    reached <- FALSE
    if (!is.null(fit) && length(fit$surv)) {
      surv_vals <- as.numeric(fit$surv)
      time_vals <- as.numeric(fit$time)
      idx <- which(surv_vals <= 0.5)
      if (length(idx)) {
        med <- time_vals[idx[1]]
        reached <- TRUE
      }
    }
    rows[[k]] <- data.frame(
      group = g, n_samples = length(t), n_events = sum(s == 1L),
      n_censored = sum(s == 0L), median_survival = med,
      median_reached = reached, status = if (is.null(fit)) "error" else "ok",
      detail = if (is.null(fit)) "survfit failed" else "",
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

sv_logrank_test <- function(time, status, group) {
  lr_df <- data.frame(stime = as.numeric(time), sstatus = as.integer(status),
                      sgroup = as.factor(group))
  tab <- tryCatch(survival::survdiff(survival::Surv(stime, sstatus) ~ sgroup,
                                     data = lr_df),
                  error = function(e) NULL)
  n_groups <- length(unique(as.character(group)))
  if (is.null(tab)) {
    return(data.frame(test = "log_rank_rho0", chi_square = NA_real_, df = NA_integer_,
                      p_value = NA_real_, n_groups = n_groups, n_samples = length(time),
                      n_events = sum(status == 1L), status = "error",
                      detail = "survdiff failed", stringsAsFactors = FALSE))
  }
  df <- length(tab$n) - 1L
  chisq <- as.numeric(tab$chisq)
  p <- if (is.finite(chisq) && df >= 1L) stats::pchisq(chisq, df = df, lower.tail = FALSE) else NA_real_
  data.frame(
    test = "log_rank_rho0", chi_square = chisq, df = as.integer(df),
    p_value = p, n_groups = n_groups, n_samples = length(time),
    n_events = sum(status == 1L),
    status = if (is.finite(p)) "ok" else "not_testable",
    detail = if (is.finite(p)) "" else "log-rank statistic not estimable",
    stringsAsFactors = FALSE
  )
}

sv_run_group_analysis <- function(records, cfg) {
  if (is.null(cfg$group_column)) {
    return(list(
      summary = data.frame(group = character(), n_samples = integer(),
                           n_events = integer(), n_censored = integer(),
                           median_survival = numeric(), median_reached = logical(),
                           status = character(), detail = character(),
                           stringsAsFactors = FALSE),
      test = data.frame(test = character(), chi_square = numeric(), df = integer(),
                        p_value = numeric(), n_groups = integer(),
                        n_samples = integer(), n_events = integer(),
                        status = character(), detail = character(),
                        stringsAsFactors = FALSE),
      status = "not_configured",
      detail = "group_column not configured"
    ))
  }
  recs <- Filter(function(r) isTRUE(r$included_group), records)
  if (!length(recs)) {
    empty_sum <- data.frame(group = character(), n_samples = integer(),
                            n_events = integer(), n_censored = integer(),
                            median_survival = numeric(), median_reached = logical(),
                            status = character(), detail = character(),
                            stringsAsFactors = FALSE)
    return(list(
      summary = empty_sum,
      test = data.frame(test = "log_rank_rho0", chi_square = NA_real_, df = NA_integer_,
                        p_value = NA_real_, n_groups = 0L,
                        n_samples = 0L, n_events = 0L,
                        status = "not_testable", detail = "no valid group records",
                        stringsAsFactors = FALSE),
      status = "not_testable",
      detail = "no valid group records"
    ))
  }
  time <- vapply(recs, function(r) as.numeric(r$time_used), numeric(1))
  status <- vapply(recs, function(r) as.integer(r$status), integer(1))
  group <- vapply(recs, function(r) as.character(r$group), character(1))
  km <- sv_group_km_summary(time, status, group)
  n_groups <- length(unique(group))
  if (n_groups < 2L) {
    test <- data.frame(test = "log_rank_rho0", chi_square = NA_real_, df = NA_integer_,
                       p_value = NA_real_, n_groups = n_groups,
                       n_samples = length(time), n_events = sum(status == 1L),
                       status = "not_testable",
                       detail = "fewer than two groups after validation",
                       stringsAsFactors = FALSE)
    return(list(summary = km, test = test, status = "not_testable",
                detail = "fewer than two groups after validation"))
  }
  if (sum(status == 1L) < 2L) {
    test <- data.frame(test = "log_rank_rho0", chi_square = NA_real_, df = NA_integer_,
                       p_value = NA_real_, n_groups = n_groups,
                       n_samples = length(time), n_events = sum(status == 1L),
                       status = "not_testable",
                       detail = "fewer than two events; log-rank test not estimable",
                       stringsAsFactors = FALSE)
    return(list(summary = km, test = test, status = "not_testable",
                detail = "fewer than two events"))
  }
  test <- sv_logrank_test(time, status, group)
  list(summary = km, test = test, status = test$status[1], detail = test$detail[1])
}

# ---- output helpers --------------------------------------------------------
sv_clean_df <- function(df) {
  if (!is.data.frame(df)) return(df)
  for (nm in colnames(df)) {
    if (is.character(df[[nm]])) {
      v <- df[[nm]]
      v <- gsub("[\t\r\n]+", " ", v)
      df[[nm]] <- v
    }
  }
  df
}

sv_write_tsv <- function(df, path) {
  df <- sv_clean_df(df)
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA")
  invisible(path)
}

sv_samples_table <- function(records, issues) {
  if (!length(records)) {
    rec_df <- data.frame(
      row = integer(), sample = character(), subject = character(),
      time_raw = character(), event_raw = character(),
      event_time_raw = character(), time_unit_raw = character(),
      time_used = numeric(), status = integer(), group = character(),
      included_base = logical(), included_gene = logical(),
      included_group = logical(), exclusion_codes = character(),
      stringsAsFactors = FALSE
    )
  } else {
    rec_df <- do.call(rbind, lapply(records, function(r) data.frame(
      row = as.integer(r$row), sample = r$sample, subject = r$subject,
      time_raw = r$time_raw, event_raw = r$event_raw,
      event_time_raw = r$event_time_raw, time_unit_raw = r$time_unit_raw,
      time_used = r$time_used,
      status = if (is.na(r$status)) NA_integer_ else as.integer(r$status),
      group = r$group,
      included_base = isTRUE(r$included_base),
      included_gene = isTRUE(r$included_gene),
      included_group = isTRUE(r$included_group),
      exclusion_codes = paste(r$exclusion_codes, collapse = ";"),
      stringsAsFactors = FALSE
    )))
  }
  rec_df
}

sv_html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

sv_html_table <- function(df, caption = NULL, max_rows = 200L) {
  parts <- character()
  if (!is.null(caption)) parts <- c(parts, sprintf("<p><strong>%s</strong></p>", sv_html_escape(caption)))
  if (is.null(df) || !nrow(df)) {
    parts <- c(parts, "<p><em>No rows.</em></p>")
    return(paste(parts, collapse = "\n"))
  }
  show <- utils::head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", sv_html_escape(colnames(show)), "</th>", collapse = ""), "</tr>")
  body <- apply(show, 1, function(row) {
    paste0("<tr>", paste0("<td>", sv_html_escape(row), "</td>", collapse = ""), "</tr>")
  })
  parts <- c(parts, "<table border='1' cellpadding='4' cellspacing='0'>",
             header, body, "</table>")
  if (nrow(df) > max_rows) {
    parts <- c(parts, sprintf("<p><em>Showing first %d of %d rows; full table in the TSV files.</em></p>",
                              max_rows, nrow(df)))
  }
  paste(parts, collapse = "\n")
}

sv_render_html <- function(cfg, meta, issues, assoc, top, ph, cov_specs,
                           group_res, methods_df, manifest_info) {
  st <- manifest_info$status
  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'><head><meta charset='utf-8'>",
    "<title>RTrans survival analysis (explicit time-to-event metadata)</title>",
    "<style>body{font-family:Arial,Helvetica,sans-serif;margin:24px;line-height:1.35;max-width:1200px}",
    "table{border-collapse:collapse;margin:8px 0 18px 0;font-size:12px}",
    "th{background:#eef3f8;text-align:left}td,th{border:1px solid #c8d2dc;padding:3px 6px;vertical-align:top}",
    "code{background:#f4f6f8;padding:1px 4px}h1,h2,h3{color:#1f3b54}.warn{color:#9a5b00}</style>",
    "</head><body>",
    "<h1>Survival analysis with explicit event and censoring metadata</h1>",
    sprintf("<p>Status: <strong>%s</strong></p>", sv_html_escape(st)),
    "<h2>Explicit metadata contract</h2>",
    "<p>Event status is derived only from the explicit <code>event_codes</code> / <code>censor_codes</code>; follow-up duration and column names never imply an event. Records with missing, non-numeric, negative/zero times, unknown codes or conflicting event/censoring fields are excluded explicitly and listed in <code>survival_issues.tsv</code> (never imputed or silently reclassified).</p>",
    sv_html_table(data.frame(
      parameter = c("time_column", "time_unit", "event_column", "event_codes",
                    "censor_codes", "event_time_column", "time_unit_column",
                    "subject_column", "group_column", "covariates",
                    "reference_levels", "padj_cutoff", "ci_level", "ties",
                    "padj_method", "min_samples", "min_events", "top_genes"),
      value = c(cfg$time_column, cfg$time_unit, cfg$event_column,
                paste(cfg$event_codes, collapse = ", "),
                paste(cfg$censor_codes, collapse = ", "),
                if (is.null(cfg$event_time_column)) "null" else cfg$event_time_column,
                if (is.null(cfg$time_unit_column)) "null" else cfg$time_unit_column,
                if (is.null(cfg$subject_column)) "null" else cfg$subject_column,
                if (is.null(cfg$group_column)) "null" else cfg$group_column,
                if (length(cfg$covariates)) paste(cfg$covariates, collapse = ", ") else "none",
                if (length(cfg$reference_levels)) paste(names(cfg$reference_levels), unlist(cfg$reference_levels), sep = "=", collapse = "; ") else "none",
                as.character(cfg$padj_cutoff), as.character(cfg$ci_level), cfg$ties,
                cfg$padj_method, as.character(cfg$min_samples),
                as.character(cfg$min_events), as.character(cfg$top_genes)),
      stringsAsFactors = FALSE
    ), "Configured survival metadata (all explicit)"),
    "<h2>Assumptions and scope</h2>",
    "<ul>",
    "<li>Right-censored time-to-event outcome measured on the declared <code>time_unit</code>; units are never converted implicitly.</li>",
    "<li>Censoring is assumed independent/non-informative (no informative dropout or competing risks).</li>",
    "<li>No left truncation/delayed entry and no time-varying covariates.</li>",
    "<li>Cox proportional hazards holds for each gene (PH diagnostics via <code>cox.zph</code> are reported for top genes, but not every violation is detectable).</li>",
    "<li>Continuous log2(CPM+1) expression enters linearly on the log-hazard scale with hazard ratio per 1-unit increase; continuous expression is not dichotomized.</li>",
    "<li>Gene models are separate association models; FDR (Benjamini-Hochberg) is applied across all tested genes and does not control family-wise error or establish causality.</li>",
    "<li>Complete-case analysis: samples with missing/invalid required metadata or covariates are excluded explicitly (no imputation).</li>",
    "</ul>",
    "<h2>Sample validation</h2>",
    sv_html_table(data.frame(
      metric = c("rows in samples table", "base-valid records", "gene-analysis samples",
                 "gene-analysis events", "gene-analysis censored", "group-analysis samples",
                 "validation issues", "issues by code"),
      value = c(meta$summary$n_rows, meta$summary$n_base_valid,
                meta$summary$n_gene_included, meta$summary$n_events_gene,
                meta$summary$n_censored_gene, meta$summary$n_group_included,
                meta$summary$n_issues,
                if (length(meta$summary$issues_by_code)) paste(names(meta$summary$issues_by_code),
                  unlist(meta$summary$issues_by_code), sep = "=", collapse = "; ") else "none"),
      stringsAsFactors = FALSE
    ), "Metadata validation summary"),
    sv_html_table(issues, "Validation issues (excluded records are never inferred)", max_rows = 100L),
    "<h2>Gene-level Cox proportional hazards associations</h2>",
    sprintf("<p>Expression scale: <code>%s</code>. Tested genes: %d of %d; significant at BH FDR &le; %s: %d; low events-per-variable (&lt; %s): %d; suspected separation: %d.</p>",
            sv_html_escape(SV_EXPRESSION_SCALE), assoc$summary$n_genes_tested,
            assoc$summary$n_genes_total, sv_html_escape(as.character(cfg$padj_cutoff)),
            assoc$summary$n_significant, sv_html_escape(as.character(SV_EPV_THRESHOLD)),
            assoc$summary$n_low_epv, assoc$summary$n_separation_suspected),
    "<p>Hazard ratios are per 1-unit increase in log2(CPM+1); uncertainty is reported as Wald confidence intervals at the configured level. P-values are two-sided Wald tests; multiplicity is controlled with BH FDR across all tested genes (skipped/constant/error genes are not tested and are listed in the full table).</p>",
    sv_html_table(top, "Top genes by BH-adjusted p-value (decision support only; not causal)", max_rows = 100L),
    "<h2>Proportional hazards diagnostics (top genes)</h2>",
    sprintf("<p>Schoenfeld-residual tests (<code>cox.zph</code>, transform=km; diagnostic alpha = %s) are run for the top %d genes. A small p-value flags evidence against proportional hazards for that gene; absence of evidence is not proof of PH.</p>",
            sv_html_escape(as.character(SV_PH_ALPHA)), nrow(ph)),
    sv_html_table(ph, "PH diagnostics for top genes", max_rows = 100L),
    "<h2>Pre-specified group Kaplan-Meier / log-rank</h2>",
    sv_html_table(group_res$summary, "Kaplan-Meier summary by group (descriptive medians)", max_rows = 100L),
    sv_html_table(group_res$test, "Log-rank test (rho=0)", max_rows = 20L),
    "<p>Group comparisons are available only for the pre-specified <code>group_column</code>; continuous expression is not split at data-driven cutpoints.</p>",
    "<h2>Covariate encoding</h2>",
    sv_html_table(cov_specs, "Covariate coding (categorical covariates use explicit reference_levels)", max_rows = 100L),
    "<h2>Methods, assumptions and diagnostics (machine-readable)</h2>",
    sv_html_table(methods_df, "survival_methods.tsv", max_rows = 100L),
    "<h2>Files</h2>",
    sprintf("<p>%s</p>", paste0("<code>", sv_html_escape(manifest_info$files), "</code>", collapse = ", ")),
    "</body></html>"
  )
  paste(lines, collapse = "\n")
}

sv_confint_text <- function(cfg) {
  sprintf("Wald confidence intervals at level %s (exp(coef +/- qnorm(1-(1-level)/2)*SE))",
          format(cfg$ci_level))
}

sv_methods_table <- function(cfg) {
  data.frame(
    key = c(
      "module", "time_unit", "estimand", "model", "expression_scale",
      "covariates", "censoring_assumption", "proportional_hazards_assumption",
      "time_scale_assumptions", "uncertainty", "multiplicity_method",
      "multiplicity_scope", "multiplicity_cutoff", "top_genes_limit",
      "ph_diagnostics", "epv_threshold", "convergence_check",
      "separation_rule", "missing_data_policy", "inference_scope",
      "group_analysis", "dichotomization_policy"
    ),
    value = c(
      "survival (explicit time-to-event; distinct from expression-vs-numeric-predictor models)",
      cfg$time_unit,
      "gene-level hazard ratio per 1-unit increase in log2(CPM+1) expression",
      sprintf("Cox proportional hazards, ties=%s, right-censored", cfg$ties),
      SV_EXPRESSION_SCALE,
      if (length(cfg$covariates)) paste(cfg$covariates, collapse = ", ") else "none (unadjusted)",
      "right-censoring assumed independent/non-informative; no competing risks",
      "assumed for each gene model; Schoenfeld residual tests reported for top genes",
      "no delayed entry/left truncation; no time-varying covariates; units not converted",
      sv_confint_text(cfg),
      cfg$padj_method,
      "all genes with an estimable Cox model (constant/error genes not tested and reported explicitly)",
      format(cfg$padj_cutoff),
      as.character(cfg$top_genes),
      sprintf("cox.zph(transform=km) on top %d genes; diagnostic alpha=%s (not a proof of PH)",
              cfg$top_genes, format(SV_PH_ALPHA)),
      sprintf("events per variable < %s flagged (heuristic, not a validity guarantee)", format(SV_EPV_THRESHOLD)),
      "coxph warnings and errors captured per gene; non-finite estimates reported as not_estimable/error",
      "abs(beta) > 15 or SE > 10 or separation-related warning flagged as separation_suspected",
      "complete-case exclusion with explicit survival_issues.tsv; never imputed or inferred",
      "associations only; no causal claims; FDR controls false discovery across tested genes",
      if (is.null(cfg$group_column)) "not_configured (no group_column)" else paste0("pre-specified group_column: ", cfg$group_column, "; KM medians + log-rank rho=0"),
      "continuous expression is not dichotomized; no data-driven cutpoints"
    ),
    stringsAsFactors = FALSE
  )
}
