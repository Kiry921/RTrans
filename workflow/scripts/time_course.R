# Explicit longitudinal / time-course analysis helpers (issue #23).
#
# Scientific scope
# ----------------
# * Metadata-driven time-course analysis: time_column (finite numeric) and
#   explicit time_unit are mandatory. Units are never assumed or converted
#   implicitly. An optional explicit timepoint_order must be strictly
#   increasing and cover every observed time value; listed timepoints absent
#   from the samples are flagged as missing_timepoint.
# * Repeated observations coordinate with the paired/repeated-measures design
#   (issue #22): subject IDs come from time_course.subject_column or, when
#   omitted, explicitly from paired.subject_column (source recorded). Subjects
#   are modelled as fixed effects only; no random/mixed models are implemented.
# * Expression: log2(CPM + 1), CPM = count / library_size * 1e6, prior count 1,
#   library size = sum of validated raw counts per sample. Gene-level ordinary
#   least squares models with explicit design matrices and t/F partial tests.
# * Supported hypotheses:
#     time_effect                overall time trend (linear on actual numeric
#                                time values, or natural cubic spline ns()),
#                                optionally adjusted for covariates;
#     group_by_time              group-specific trend differences (interaction
#                                vs an explicit reference group);
#     within_subject_time_effect time trend controlling for subject fixed
#                                effects (only when repeated observations exist);
#     timepoint_contrasts        later timepoints vs the first ordered observed
#                                timepoint (factor model).
#   Multiplicity: Benjamini-Hochberg FDR, either within each hypothesis family
#   (padj_scope=per_hypothesis, default) or pooled across all tested
#   gene x hypothesis/contrast rows (padj_scope=global); explicit NA/status rows
#   for constant or non-estimable genes/designs (no silent omissions and no
#   p-values for descriptive-only summaries).
# * Trajectories: per gene x timepoint x group mean/median, n, t-based SE and
#   CI (t_{1-alpha/2, n-1}); sparse/missing timepoints and group x timepoint
#   cells are flagged explicitly, never imputed. Irregular schedules are
#   modelled with the actual numeric time values (no equal-spacing assumption).
# * Sensitivity diagnostics for small/sparse/unbalanced designs (residual df,
#   sample size, timepoint coverage, sparse/missing cells) are written to
#   time_course_sensitivity.tsv, methods table, HTML and manifest; flagged
#   designs are explicitly marked exploratory rather than confirmatory.
# * Assumptions/limitations are written to time_course_methods.tsv, the
#   standalone offline HTML report and the manifest.

TC_TIME_UNITS <- c("hours", "days", "weeks", "months", "years")
TC_TREND_MODELS <- c("linear", "spline")
TC_PADJ_METHODS <- c("BH")
TC_PADJ_SCOPES <- c("per_hypothesis", "global")
TC_SUBJECT_EFFECTS <- c("fixed")
TC_HYPOTHESES <- c(
  "time_effect", "group_by_time", "within_subject_time_effect",
  "timepoint_contrasts"
)
TC_DEFAULTS <- list(
  time_column = NULL,
  time_unit = NULL,
  timepoint_order = NULL,
  subject_column = NULL,
  subject_effect = "fixed",
  group_column = NULL,
  covariates = character(),
  reference_levels = list(),
  hypotheses = TC_HYPOTHESES,
  trend_model = "linear",
  spline_df = 3L,
  padj_threshold = 0.05,
  lfc_threshold = 1.0,
  ci_level = 0.95,
  padj_method = "BH",
  padj_scope = "per_hypothesis",
  min_samples = 4L,
  min_samples_per_timepoint = 2L,
  min_replicates = 2L,
  min_timepoints = 2L,
  top_genes = 20L
)
TC_EXPRESSION_SCALE <- paste(
  "log2(CPM + 1); CPM = count / library_size * 1e6;",
  "library_size = sum of validated raw counts across genes per sample; prior count = 1"
)
TC_SPLINE_DF <- 3L

tc_chr1 <- function(x, default = "") {
  if (is.null(x) || !length(x)) return(default)
  x <- as.character(x)[1]
  if (is.na(x)) default else x
}

tc_as_vec <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x)) unlist(x, use.names = FALSE) else x
}

tc_parse_finite <- function(x) {
  if (is.null(x) || !length(x)) return(NA_real_)
  s <- trimws(as.character(x)[1])
  if (is.na(s) || !nzchar(s)) return(NA_real_)
  num_re <- "^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$"
  if (!grepl(num_re, s)) return(NA_real_)
  v <- suppressWarnings(as.numeric(s))
  if (!is.finite(v)) NA_real_ else v
}

tc_format_number <- function(x) {
  if (is.null(x) || !length(x)) return("")
  v <- suppressWarnings(as.numeric(x[1]))
  if (is.na(v) || !is.finite(v)) return("")
  if (v == round(v) && abs(v) < 1e15) return(format(as.integer(round(v)), scientific = FALSE))
  format(v, scientific = FALSE, trim = TRUE, digits = 15)
}

tc_safe_name <- function(x) {
  gsub("[^A-Za-z0-9_]", "_", tc_chr1(x))
}

tc_normalize_time_unit <- function(x) {
  s <- tolower(trimws(tc_chr1(x)))
  map <- c(
    hour = "hours", hours = "hours", h = "hours", hr = "hours", hrs = "hours",
    day = "days", days = "days", d = "days",
    week = "weeks", weeks = "weeks", wk = "weeks", wks = "weeks",
    month = "months", months = "months", mo = "months", mos = "months",
    year = "years", years = "years", yr = "years", yrs = "years"
  )
  if (!nzchar(s) || !(s %in% names(map))) return(NA_character_)
  unname(map[[s]])
}

tc_same_time <- function(a, b) {
  if (is.null(a) || is.null(b) || length(a) != 1L || length(b) != 1L) return(FALSE)
  if (is.na(a) || is.na(b) || !is.finite(a) || !is.finite(b)) return(FALSE)
  abs(as.numeric(a) - as.numeric(b)) <= 1e-9 * max(1, abs(as.numeric(a)), abs(as.numeric(b)))
}

tc_is_scalar_number <- function(v) {
  if (is.null(v) || length(v) != 1L) return(FALSE)
  if (is.logical(v) || is.character(v)) return(FALSE)
  if (!is.numeric(v)) return(FALSE)
  is.finite(as.numeric(v))
}

# ---------------------------------------------------------------------------
# Configuration contract (mirrored in Python time_course_metadata.py)
# ---------------------------------------------------------------------------
tc_merge_config <- function(raw, paired = NULL) {
  if (is.null(raw)) stop("`time_course` configuration block is required")
  if (!is.list(raw)) stop("`time_course` configuration must be a mapping")
  allowed <- names(TC_DEFAULTS)
  unknown <- setdiff(names(raw), allowed)
  if (length(unknown)) {
    stop("unknown `time_course` configuration key(s): ", paste(unknown, collapse = ", "))
  }
  required <- c("time_column", "time_unit")
  missing <- setdiff(required, names(raw))
  if (length(missing)) {
    stop("`time_course` configuration is missing required explicit field(s): ",
         paste(missing, collapse = ", "))
  }

  req_str <- function(key) {
    v <- raw[[key]]
    if (is.null(v) || !is.character(v) || length(v) != 1L || !nzchar(trimws(v))) {
      stop(sprintf("`time_course.%s` must be a non-empty string", key))
    }
    val <- trimws(v)
    if (val %in% c("Sample names", "File names")) {
      stop(sprintf("`time_course.%s` cannot be the reserved column '%s'", key, val))
    }
    val
  }
  opt_str <- function(key) {
    v <- raw[[key]]
    if (is.null(v)) return(NULL)
    if (!is.character(v) || length(v) != 1L || !nzchar(trimws(v))) {
      stop(sprintf("`time_course.%s` must be a non-empty string or null", key))
    }
    val <- trimws(v)
    if (val %in% c("Sample names", "File names")) {
      stop(sprintf("`time_course.%s` cannot be the reserved column '%s'", key, val))
    }
    val
  }

  cfg <- TC_DEFAULTS
  cfg$time_column <- req_str("time_column")
  time_unit <- raw[["time_unit"]]
  if (!is.character(time_unit) || length(time_unit) != 1L ||
      !(time_unit %in% TC_TIME_UNITS)) {
    stop(sprintf("`time_course.time_unit` must be one of %s, got '%s'",
                 paste(TC_TIME_UNITS, collapse = ", "), tc_chr1(time_unit)))
  }
  cfg$time_unit <- time_unit

  cfg$group_column <- opt_str("group_column")

  # subject column coordination with paired metadata (issue #22)
  paired <- if (is.list(paired)) paired else list()
  paired_sc <- paired[["subject_column"]]
  if (!is.null(paired_sc)) {
    paired_sc <- tc_chr1(paired_sc)
    if (!nzchar(trimws(paired_sc))) paired_sc <- NULL else paired_sc <- trimws(paired_sc)
  }
  raw_sc_present <- "subject_column" %in% names(raw)
  raw_sc_val <- raw[["subject_column"]]
  explicit_sc <- NULL
  if (raw_sc_present && !is.null(raw_sc_val)) {
    if (!is.character(raw_sc_val) || length(raw_sc_val) != 1L || !nzchar(trimws(raw_sc_val))) {
      stop("`time_course.subject_column` must be a non-empty string or null")
    }
    explicit_sc <- trimws(raw_sc_val)
    if (explicit_sc %in% c("Sample names", "File names")) {
      stop(sprintf("`time_course.subject_column` cannot be the reserved column '%s'", explicit_sc))
    }
  }
  if (!is.null(explicit_sc) && !is.null(paired_sc) && !identical(explicit_sc, paired_sc)) {
    stop(sprintf(paste0("`time_course.subject_column` ('%s') conflicts with ",
                        "`paired.subject_column` ('%s'); repeated observations must use one subject ID column"),
                 explicit_sc, paired_sc))
  }
  if (!is.null(explicit_sc)) {
    cfg$subject_column <- explicit_sc
    cfg$subject_column_source <- "time_course.subject_column"
  } else if (raw_sc_present && is.null(raw_sc_val)) {
    cfg$subject_column <- NULL
    cfg$subject_column_source <- NULL
  } else if (!is.null(paired_sc)) {
    cfg$subject_column <- paired_sc
    cfg$subject_column_source <- "paired.subject_column"
  } else {
    cfg$subject_column <- NULL
    cfg$subject_column_source <- NULL
  }
  cfg$paired_subject_column <- paired_sc

  se <- if (is.null(raw[["subject_effect"]])) "fixed" else raw[["subject_effect"]]
  if (length(se) != 1L || !(se %in% TC_SUBJECT_EFFECTS)) {
    stop(sprintf("`time_course.subject_effect`='%s' is not supported; only 'fixed' subject effects are implemented",
                 tc_chr1(se)))
  }
  cfg$subject_effect <- se

  tm <- if (is.null(raw[["trend_model"]])) "linear" else raw[["trend_model"]]
  if (length(tm) != 1L || !(tm %in% TC_TREND_MODELS)) {
    stop("`time_course.trend_model` must be one of: ", paste(TC_TREND_MODELS, collapse = ", "))
  }
  cfg$trend_model <- tm

  pm <- if (is.null(raw[["padj_method"]])) "BH" else raw[["padj_method"]]
  if (length(pm) != 1L || !(pm %in% TC_PADJ_METHODS)) {
    stop("`time_course.padj_method` must be one of: ", paste(TC_PADJ_METHODS, collapse = ", "))
  }
  cfg$padj_method <- pm

  pscope <- if (is.null(raw[["padj_scope"]])) "per_hypothesis" else raw[["padj_scope"]]
  if (!is.character(pscope) || length(pscope) != 1L || !(pscope %in% TC_PADJ_SCOPES)) {
    stop("`time_course.padj_scope` must be one of: ", paste(TC_PADJ_SCOPES, collapse = ", "),
         " (per_hypothesis or global across all tested gene x hypothesis/contrast rows)")
  }
  cfg$padj_scope <- pscope

  # covariates
  covs <- tc_as_vec(raw[["covariates"]])
  if (is.null(covs)) covs <- character()
  if (length(covs) && (!is.character(covs) || any(!nzchar(trimws(covs))))) {
    stop("`time_course.covariates` must be a list of non-empty column names")
  }
  covs <- trimws(as.character(covs))
  if (anyDuplicated(covs)) stop("`time_course.covariates` contains duplicate column names")
  cfg$covariates <- covs

  # reference levels
  rl_raw <- raw[["reference_levels"]]
  rl <- list()
  if (!is.null(rl_raw)) {
    if (!is.list(rl_raw) || (length(rl_raw) && is.null(names(rl_raw)))) {
      stop("`time_course.reference_levels` must be a mapping column -> reference level")
    }
    for (nm in names(rl_raw)) {
      v <- rl_raw[[nm]]
      if (!nzchar(trimws(nm)) || is.null(v) || !is.character(v) || length(v) != 1L ||
          !nzchar(trimws(v))) {
        stop("`time_course.reference_levels` entries must map non-empty column names to non-empty level names")
      }
      rl[[trimws(nm)]] <- trimws(v)
    }
  }
  allowed_ref <- c(covs, if (!is.null(cfg$group_column)) cfg$group_column else character())
  unknown_ref <- setdiff(names(rl), allowed_ref)
  if (length(unknown_ref)) {
    stop("`time_course.reference_levels` refers to column(s) not listed in `time_course.covariates` or `time_course.group_column`: ",
         paste(unknown_ref, collapse = ", "))
  }
  cfg$reference_levels <- rl

  # hypotheses
  hyp_explicit <- !is.null(raw[["hypotheses"]])
  hyp <- tc_as_vec(raw[["hypotheses"]])
  if (is.null(hyp)) hyp <- TC_HYPOTHESES
  if (is.character(hyp) && length(hyp) == 1L && grepl(",", hyp)) {
    hyp <- trimws(strsplit(hyp, ",", fixed = TRUE)[[1]])
  }
  if (!length(hyp) || !is.character(hyp) || any(!nzchar(trimws(hyp)))) {
    stop("`time_course.hypotheses` must be a non-empty list of supported hypotheses")
  }
  hyp <- trimws(hyp)
  invalid <- setdiff(hyp, TC_HYPOTHESES)
  if (length(invalid)) {
    stop("`time_course.hypotheses` contains unsupported value(s): ",
         paste(invalid, collapse = ", "), "; supported: ",
         paste(TC_HYPOTHESES, collapse = ", "))
  }
  if (anyDuplicated(hyp)) stop("`time_course.hypotheses` contains duplicate values")
  hyp <- TC_HYPOTHESES[TC_HYPOTHESES %in% hyp]
  cfg$hypotheses <- hyp
  if (hyp_explicit) {
    if ("group_by_time" %in% hyp && is.null(cfg$group_column)) {
      stop("`time_course.hypotheses` includes group_by_time but `time_course.group_column` is not set")
    }
    if ("within_subject_time_effect" %in% hyp && is.null(cfg$subject_column)) {
      stop(paste0("`time_course.hypotheses` includes within_subject_time_effect but no ",
                  "subject column is available (`time_course.subject_column` or `paired.subject_column`)"))
    }
  }

  # timepoint_order
  tpo_raw <- raw[["timepoint_order"]]
  if (!is.null(tpo_raw)) {
    tpo_vals <- tc_as_vec(tpo_raw)
    if (!length(tpo_vals)) {
      stop("`time_course.timepoint_order` must be a non-empty list of finite numbers or null")
    }
    if (is.list(tpo_raw)) tpo_vals <- tpo_raw
    ok_nums <- vapply(seq_along(tpo_vals), function(i) tc_is_scalar_number(tpo_vals[[i]]), logical(1))
    if (!all(ok_nums)) {
      stop("`time_course.timepoint_order` entries must be finite numbers")
    }
    vals <- vapply(seq_along(tpo_vals), function(i) as.numeric(tpo_vals[[i]]), numeric(1))
    if (anyDuplicated(vals)) stop("`time_course.timepoint_order` must not contain duplicate values")
    if (length(vals) > 1L && any(vals[-length(vals)] >= vals[-1L])) {
      stop("`time_course.timepoint_order` must be strictly increasing")
    }
    cfg$timepoint_order <- vals
  } else {
    cfg$timepoint_order <- NULL
  }

  # role collisions
  role_cols <- list(
    time_column = cfg$time_column,
    subject_column = cfg$subject_column,
    group_column = cfg$group_column
  )
  seen <- list()
  for (role in names(role_cols)) {
    col <- role_cols[[role]]
    if (is.null(col) || !nzchar(col)) next
    if (!is.null(seen[[col]])) {
      stop(sprintf("`time_course.%s` column '%s' duplicates `time_course.%s`; each role must use a distinct column",
                   role, col, seen[[col]]))
    }
    seen[[col]] <- role
  }
  for (cov in cfg$covariates) {
    if (!is.null(seen[[cov]])) {
      stop(sprintf("`time_course.covariates` must not include design role column '%s' (already used as `time_course.%s`)",
                   cov, seen[[cov]]))
    }
  }

  # numeric options
  num_opt <- function(key, lower = NULL, upper = NULL, exclusive_lower = FALSE,
                      integer = FALSE) {
    if (is.null(raw[[key]])) return(cfg[[key]])
    val <- raw[[key]]
    if (!tc_is_scalar_number(val)) {
      stop(sprintf("`time_course.%s` must be a finite number", key))
    }
    val <- as.numeric(val)
    if (integer && val != round(val)) {
      stop(sprintf("`time_course.%s` must be an integer", key))
    }
    if (!is.null(lower)) {
      if (exclusive_lower && val <= lower) stop(sprintf("`time_course.%s` must be > %s", key, lower))
      if (!exclusive_lower && val < lower) stop(sprintf("`time_course.%s` must be >= %s", key, lower))
    }
    if (!is.null(upper) && val > upper) {
      stop(sprintf("`time_course.%s` must be <= %s", key, upper))
    }
    if (integer) as.integer(val) else val
  }
  cfg$padj_threshold <- num_opt("padj_threshold", 0, 1, TRUE, FALSE)
  cfg$lfc_threshold <- num_opt("lfc_threshold", 0, NULL, FALSE, FALSE)
  cfg$ci_level <- num_opt("ci_level", 0, 1, TRUE, FALSE)
  cfg$min_samples <- num_opt("min_samples", 2, NULL, FALSE, TRUE)
  cfg$min_samples_per_timepoint <- num_opt("min_samples_per_timepoint", 1, NULL, FALSE, TRUE)
  cfg$min_replicates <- num_opt("min_replicates", 1, NULL, FALSE, TRUE)
  cfg$min_timepoints <- num_opt("min_timepoints", 2, NULL, FALSE, TRUE)
  cfg$top_genes <- num_opt("top_genes", 1, NULL, FALSE, TRUE)
  cfg$spline_df <- num_opt("spline_df", 2, NULL, FALSE, TRUE)

  cfg
}

# ---------------------------------------------------------------------------
# Metadata validation and schedule diagnostics
# ---------------------------------------------------------------------------
tc_empty_issues <- function() {
  data.frame(
    scope = character(), row = integer(), sample = character(),
    subject = character(), timepoint = character(), group = character(),
    field = character(), code = character(), severity = character(),
    detail = character(), stringsAsFactors = FALSE
  )
}

tc_make_issue <- function(scope, row, sample, subject, timepoint, group, field,
                          code, severity, detail) {
  data.frame(
    scope = as.character(scope),
    row = if (is.null(row) || is.na(row)) NA_integer_ else as.integer(row),
    sample = as.character(sample), subject = as.character(subject),
    timepoint = as.character(timepoint), group = as.character(group),
    field = as.character(field), code = as.character(code),
    severity = as.character(severity), detail = as.character(detail),
    stringsAsFactors = FALSE
  )
}

tc_cell <- function(samples, i, column) {
  if (is.null(column) || is.na(column) || !nzchar(column) || !(column %in% colnames(samples))) return("")
  v <- samples[[column]][i]
  if (is.na(v)) return("")
  trimws(as.character(v))
}

tc_validate_records <- function(samples, cfg) {
  samples <- as.data.frame(samples, stringsAsFactors = FALSE, check.names = FALSE)
  colnames(samples) <- trimws(sub("^\ufeff", "", colnames(samples)))
  required <- c(cfg$time_column, cfg$subject_column, cfg$group_column, cfg$covariates)
  required <- required[!is.null(required) & nzchar(required)]
  missing_cols <- setdiff(unique(required), colnames(samples))
  if (length(missing_cols)) {
    stop("`time_course` references column(s) not found in the samples table: ",
         paste(sort(missing_cols), collapse = ", "))
  }
  if (length(cfg$reference_levels)) {
    for (col in names(cfg$reference_levels)) {
      if (!(col %in% colnames(samples))) {
        stop(sprintf("`time_course.reference_levels` refers to column '%s' not found in the samples table", col))
      }
      vals <- trimws(as.character(samples[[col]]))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      ref <- cfg$reference_levels[[col]]
      if (!(ref %in% vals)) {
        stop(sprintf("`time_course.reference_levels.%s` reference level '%s' is not present among values of samples column '%s'",
                     col, ref, col))
      }
    }
  }

  sample_col <- "Sample names"
  time_col <- cfg$time_column
  subject_col <- cfg$subject_column
  group_col <- cfg$group_column
  n <- nrow(samples)
  sample_counts <- list()
  subject_time_counts <- list()
  if (n > 0L) {
    for (i in seq_len(n)) {
      sample <- tc_cell(samples, i, sample_col)
      if (nzchar(sample)) {
        sample_counts[[sample]] <- if (is.null(sample_counts[[sample]])) 1L else sample_counts[[sample]] + 1L
      }
      if (!is.null(subject_col)) {
        subject <- tc_cell(samples, i, subject_col)
        tval <- tc_parse_finite(tc_cell(samples, i, time_col))
        if (nzchar(subject) && is.finite(tval)) {
          key <- paste(subject, tc_format_number(tval), sep = "\r")
          subject_time_counts[[key]] <- if (is.null(subject_time_counts[[key]])) 1L else subject_time_counts[[key]] + 1L
        }
      }
    }
  }

  records <- vector("list", n)
  issues <- tc_empty_issues()
  if (n == 0L) return(list(records = records, issues = issues))

  for (i in seq_len(n)) {
    sample <- tc_cell(samples, i, sample_col)
    subject <- if (!is.null(subject_col)) tc_cell(samples, i, subject_col) else ""
    group <- if (!is.null(group_col)) tc_cell(samples, i, group_col) else ""
    time_raw <- tc_cell(samples, i, time_col)
    base_codes <- character()
    add <- function(field, code, detail, tp = "", grp = group) {
      issues <<- rbind(issues, tc_make_issue(
        "record", i, sample, subject, tp, grp, field, code, "error", detail
      ))
      base_codes <<- c(base_codes, code)
    }

    if (!nzchar(sample)) {
      add(sample_col, "missing_sample_name", "Sample names cell is empty")
    } else if (sample_counts[[sample]] > 1L) {
      add(sample_col, "duplicate_sample",
          sprintf("sample '%s' appears %d times", sample, sample_counts[[sample]]))
    }
    if (!is.null(subject_col) && !nzchar(subject)) {
      add(subject_col, "missing_subject", sprintf("subject column '%s' is empty", subject_col))
    }
    if (!is.null(group_col) && !nzchar(group)) {
      add(group_col, "missing_group", sprintf("group column '%s' is empty", group_col))
    }

    tval <- NA_real_
    tp_label <- ""
    if (!nzchar(time_raw)) {
      add(time_col, "missing_time", sprintf("time column '%s' is empty", time_col))
    } else {
      tval <- tc_parse_finite(time_raw)
      if (!is.finite(tval)) {
        add(time_col, "non_numeric_time",
            sprintf("non-numeric or non-finite time value '%s'", time_raw))
        tval <- NA_real_
      } else {
        tp_label <- tc_format_number(tval)
        if (!is.null(cfg$timepoint_order)) {
          in_order <- any(vapply(cfg$timepoint_order, function(t) tc_same_time(tval, t), logical(1)))
          if (!in_order) {
            add(time_col, "timepoint_not_in_order",
                sprintf("time value '%s' is not listed in time_course.timepoint_order [%s]",
                        time_raw, paste(vapply(cfg$timepoint_order, tc_format_number, character(1)), collapse = ", ")),
                tp = tp_label)
          }
        }
      }
    }
    if (!is.null(subject_col) && nzchar(subject) && is.finite(tval)) {
      key <- paste(subject, tp_label, sep = "\r")
      if (subject_time_counts[[key]] > 1L) {
        add(time_col, "duplicate_subject_timepoint",
            sprintf("subject '%s' has %d observations at timepoint %s",
                    subject, subject_time_counts[[key]], tp_label), tp = tp_label)
      }
    }

    cov_values <- list()
    cov_codes <- character()
    for (cov in cfg$covariates) {
      raw_cov <- tc_cell(samples, i, cov)
      if (!nzchar(raw_cov)) {
        issues <- rbind(issues, tc_make_issue(
          "record", i, sample, subject, tp_label, group, cov,
          "missing_covariate", "error", sprintf("covariate column '%s' is empty", cov)
        ))
        cov_codes <- c(cov_codes, "missing_covariate")
      } else if (cov %in% names(cfg$reference_levels)) {
        cov_values[[cov]] <- raw_cov
      } else {
        v_num <- tc_parse_finite(raw_cov)
        if (!is.finite(v_num)) {
          issues <- rbind(issues, tc_make_issue(
            "record", i, sample, subject, tp_label, group, cov,
            "non_numeric_covariate", "error",
            sprintf("non-numeric covariate value '%s' for continuous covariate '%s' (configure reference_levels to treat it as categorical)",
                    raw_cov, cov)
          ))
          cov_codes <- c(cov_codes, "non_numeric_covariate")
        } else {
          cov_values[[cov]] <- v_num
        }
      }
    }

    base_ok <- length(base_codes) == 0L
    model_ok <- base_ok && length(cov_codes) == 0L
    records[[i]] <- list(
      row = i, sample = sample, subject = subject,
      time_raw = time_raw, time_value = tval, timepoint = tp_label,
      group = group, covariates = cov_values,
      included_base = base_ok, included_model = model_ok,
      exclusion_codes = c(base_codes, cov_codes)
    )
  }
  list(records = records, issues = issues)
}

tc_summarize_schedule <- function(records, issues, cfg) {
  time_col <- cfg$time_column
  time_unit <- cfg$time_unit
  subject_col <- cfg$subject_column
  group_col <- cfg$group_column
  min_spt <- cfg$min_samples_per_timepoint
  min_rep <- cfg$min_replicates

  base_idx <- if (length(records)) which(vapply(records, function(r) isTRUE(r$included_base), logical(1))) else integer()
  base_recs <- records[base_idx]
  observed_times <- if (length(base_recs)) {
    sort(unique(vapply(base_recs, function(r) as.numeric(r$time_value), numeric(1))))
  } else numeric()
  ordered <- if (!is.null(cfg$timepoint_order)) as.numeric(cfg$timepoint_order) else observed_times
  groups <- if (!is.null(group_col) && length(base_recs)) {
    sort(unique(vapply(base_recs, function(r) as.character(r$group), character(1))))
  } else character()

  tp_rows <- list()
  for (ti in seq_along(ordered)) {
    t <- ordered[[ti]]
    tp_label <- tc_format_number(t)
    sel <- if (length(base_recs)) {
      which(vapply(base_recs, function(r) tc_same_time(r$time_value, t), logical(1)))
    } else integer()
    recs_t <- base_recs[sel]
    n <- length(recs_t)
    subjects <- if (!is.null(subject_col) && n) {
      unique(vapply(recs_t, function(r) as.character(r$subject), character(1)))
    } else character()
    n_subjects <- if (!is.null(subject_col)) length(subjects) else n
    present_groups <- if (!is.null(group_col) && n) {
      unique(vapply(recs_t, function(r) as.character(r$group), character(1)))
    } else character()
    missing <- n == 0L
    sparse <- (!missing) && n < min_spt
    cell_missing <- 0L
    cell_sparse <- 0L
    if (!is.null(group_col) && length(groups)) {
      gv <- if (n) vapply(recs_t, function(r) as.character(r$group), character(1)) else character()
      for (g in groups) {
        cnt <- sum(gv == g)
        if (cnt == 0L) cell_missing <- cell_missing + 1L
        else if (cnt < min_rep) cell_sparse <- cell_sparse + 1L
      }
    }
    tp_rows[[length(tp_rows) + 1L]] <- data.frame(
      timepoint_index = as.integer(ti), time_value = as.numeric(t),
      time_unit = time_unit, timepoint = tp_label,
      requested = !is.null(cfg$timepoint_order),
      observed = !missing, n_samples = as.integer(n),
      n_subjects = as.integer(n_subjects),
      n_groups_present = as.integer(length(present_groups)),
      min_samples_per_timepoint = as.integer(min_spt),
      missing = missing, sparse = sparse,
      group_cells_missing = as.integer(cell_missing),
      group_cells_sparse = as.integer(cell_sparse),
      stringsAsFactors = FALSE
    )
    if (missing) {
      issues <- rbind(issues, tc_make_issue(
        "timepoint", NA_integer_, "", "", tp_label, "", time_col,
        "missing_timepoint", "warning",
        sprintf("requested timepoint %s %s has no valid samples", tp_label, time_unit)
      ))
      next
    }
    if (sparse) {
      issues <- rbind(issues, tc_make_issue(
        "timepoint", NA_integer_, "", "", tp_label, "", time_col,
        "sparse_timepoint", "warning",
        sprintf("timepoint %s %s has %d valid sample(s) < min_samples_per_timepoint=%d",
                tp_label, time_unit, n, min_spt)
      ))
    }
    if (!is.null(group_col) && length(groups)) {
      gv <- vapply(recs_t, function(r) as.character(r$group), character(1))
      for (g in groups) {
        cnt <- sum(gv == g)
        if (cnt == 0L) {
          issues <- rbind(issues, tc_make_issue(
            "group_timepoint", NA_integer_, "", "", tp_label, g, group_col,
            "missing_timepoint_group", "warning",
            sprintf("group '%s' has no valid samples at timepoint %s %s", g, tp_label, time_unit)
          ))
        } else if (cnt < min_rep) {
          issues <- rbind(issues, tc_make_issue(
            "group_timepoint", NA_integer_, "", "", tp_label, g, group_col,
            "sparse_timepoint_group", "warning",
            sprintf("group '%s' has %d valid sample(s) at timepoint %s %s < min_replicates=%d",
                    g, cnt, tp_label, time_unit, min_rep)
          ))
        }
      }
    }
  }
  timepoints_df <- if (length(tp_rows)) {
    do.call(rbind, tp_rows)
  } else {
    data.frame(
      timepoint_index = integer(), time_value = numeric(), time_unit = character(),
      timepoint = character(), requested = logical(), observed = logical(),
      n_samples = integer(), n_subjects = integer(), n_groups_present = integer(),
      min_samples_per_timepoint = integer(), missing = logical(), sparse = logical(),
      group_cells_missing = integer(), group_cells_sparse = integer(),
      stringsAsFactors = FALSE
    )
  }

  model_recs <- if (length(records)) Filter(function(r) isTRUE(r$included_model), records) else list()
  model_times <- if (length(model_recs)) {
    sort(unique(vapply(model_recs, function(r) as.numeric(r$time_value), numeric(1))))
  } else numeric()

  n_repeated_subjects <- 0L
  if (!is.null(subject_col) && length(base_recs)) {
    subj_times <- list()
    for (r in base_recs) {
      key <- as.character(r$subject)
      tp <- tc_format_number(r$time_value)
      subj_times[[key]] <- unique(c(subj_times[[key]], tp))
    }
    n_repeated_subjects <- sum(vapply(subj_times, function(x) length(x) >= 2L, logical(1)))
  }

  issues_by_code <- list()
  if (nrow(issues)) {
    tb <- table(issues$code)
    for (nm in names(tb)) issues_by_code[[nm]] <- as.integer(tb[[nm]])
  }
  error_count <- if (nrow(issues)) sum(issues$severity == "error") else 0L
  warning_count <- if (nrow(issues)) sum(issues$severity != "error") else 0L
  valid_times <- if (length(base_recs)) vapply(base_recs, function(r) as.numeric(r$time_value), numeric(1)) else numeric()
  time_range <- if (length(valid_times) >= 2L) diff(range(valid_times)) else 0
  summary <- list(
    n_rows = length(records),
    n_base_valid = length(base_recs),
    n_model_valid = length(model_recs),
    n_issues = nrow(issues),
    n_error_issues = as.integer(error_count),
    n_warning_issues = as.integer(warning_count),
    issues_by_code = issues_by_code,
    n_observed_timepoints = length(observed_times),
    n_model_timepoints = length(model_times),
    n_ordered_timepoints = length(ordered),
    n_missing_timepoints = sum(timepoints_df$missing),
    n_sparse_timepoints = sum(timepoints_df$sparse),
    observed_timepoints = as.list(as.numeric(observed_times)),
    model_timepoints = as.list(as.numeric(model_times)),
    ordered_timepoints = as.list(as.numeric(ordered)),
    missing_timepoints = as.list(as.numeric(timepoints_df$time_value[timepoints_df$missing])),
    sparse_timepoints = as.list(as.numeric(timepoints_df$time_value[timepoints_df$sparse])),
    n_subjects = if (!is.null(subject_col)) length(unique(vapply(base_recs, function(r) as.character(r$subject), character(1)))) else 0L,
    n_repeated_subjects = as.integer(n_repeated_subjects),
    repeated_measures = n_repeated_subjects > 0L,
    n_groups = length(groups),
    groups = as.list(as.character(groups)),
    time_range = as.numeric(time_range),
    min_time_value = if (length(valid_times)) min(valid_times) else NA_real_,
    max_time_value = if (length(valid_times)) max(valid_times) else NA_real_,
    subject_column = if (is.null(subject_col)) NULL else subject_col,
    subject_column_source = if (is.null(cfg$subject_column_source)) NULL else cfg$subject_column_source
  )
  list(records = records, issues = issues, timepoints = timepoints_df, summary = summary)
}

tc_validate_metadata <- function(samples, cfg) {
  rec <- tc_validate_records(samples, cfg)
  tc_summarize_schedule(rec$records, rec$issues, cfg)
}

# ---------------------------------------------------------------------------
# Trajectory summaries with uncertainty and sparse/missing flags
# ---------------------------------------------------------------------------
tc_build_trajectories <- function(expr_mat, records, cfg) {
  expr_mat <- as.matrix(expr_mat)
  storage.mode(expr_mat) <- "double"
  genes <- rownames(expr_mat)
  base_idx <- if (length(records)) which(vapply(records, function(r) isTRUE(r$included_base), logical(1))) else integer()
  base_recs <- records[base_idx]
  if (length(base_recs) && ncol(expr_mat) != length(base_recs)) {
    stop("expression matrix columns must align with base-valid records for trajectories")
  }
  ordered <- if (!is.null(cfg$timepoint_order)) as.numeric(cfg$timepoint_order) else {
    if (length(base_recs)) sort(unique(vapply(base_recs, function(r) as.numeric(r$time_value), numeric(1)))) else numeric()
  }
  group_col <- cfg$group_column
  groups <- if (!is.null(group_col) && length(base_recs)) {
    sort(unique(vapply(base_recs, function(r) as.character(r$group), character(1))))
  } else "all"
  ci_level <- cfg$ci_level
  min_spt <- cfg$min_samples_per_timepoint
  min_rep <- cfg$min_replicates

  out <- list()
  for (ti in seq_along(ordered)) {
    t <- ordered[[ti]]
    idx_t <- if (length(base_recs)) {
      which(vapply(base_recs, function(r) tc_same_time(r$time_value, t), logical(1)))
    } else integer()
    n_overall <- length(idx_t)
    overall_missing <- n_overall == 0L
    overall_sparse <- (!overall_missing) && n_overall < min_spt
    for (g in groups) {
      idx <- idx_t
      if (!is.null(group_col)) {
        idx <- idx_t[vapply(base_recs[idx_t], function(r) identical(as.character(r$group), g), logical(1))]
      }
      n <- length(idx)
      n_subj <- if (!is.null(cfg$subject_column)) {
        if (n) length(unique(vapply(base_recs[idx], function(r) as.character(r$subject), character(1)))) else 0L
      } else n
      if (n == 0L) {
        row <- data.frame(
          gene_id = genes, group = rep(g, length(genes)),
          timepoint_index = rep(as.integer(ti), length(genes)),
          time_value = rep(as.numeric(t), length(genes)),
          time_unit = rep(cfg$time_unit, length(genes)),
          n = rep(0L, length(genes)), n_subjects = rep(0L, length(genes)),
          mean = rep(NA_real_, length(genes)), median = rep(NA_real_, length(genes)),
          se = rep(NA_real_, length(genes)), ci_level = rep(ci_level, length(genes)),
          ci_low = rep(NA_real_, length(genes)), ci_high = rep(NA_real_, length(genes)),
          missing = rep(TRUE, length(genes)),
          sparse = rep(FALSE, length(genes)),
          sparse_timepoint = rep(overall_sparse, length(genes)),
          missing_timepoint = rep(overall_missing, length(genes)),
          stringsAsFactors = FALSE
        )
      } else {
        sub <- expr_mat[, idx, drop = FALSE]
        m <- rowMeans(sub)
        med <- as.numeric(apply(sub, 1, stats::median))
        if (n >= 2L) {
          ss <- rowSums((sub - m)^2)
          se <- sqrt(ss / (n - 1) / n)
          tcrit <- stats::qt(1 - (1 - ci_level) / 2, df = n - 1)
          ci_low <- m - tcrit * se
          ci_high <- m + tcrit * se
        } else {
          se <- rep(NA_real_, length(genes))
          ci_low <- rep(NA_real_, length(genes))
          ci_high <- rep(NA_real_, length(genes))
        }
        sparse_cell <- if (!is.null(group_col)) n < min_rep else overall_sparse
        row <- data.frame(
          gene_id = genes, group = rep(g, length(genes)),
          timepoint_index = rep(as.integer(ti), length(genes)),
          time_value = rep(as.numeric(t), length(genes)),
          time_unit = rep(cfg$time_unit, length(genes)),
          n = rep(as.integer(n), length(genes)),
          n_subjects = rep(as.integer(n_subj), length(genes)),
          mean = as.numeric(m), median = med,
          se = as.numeric(se), ci_level = rep(ci_level, length(genes)),
          ci_low = as.numeric(ci_low), ci_high = as.numeric(ci_high),
          missing = rep(FALSE, length(genes)),
          sparse = rep(sparse_cell, length(genes)),
          sparse_timepoint = rep(overall_sparse, length(genes)),
          missing_timepoint = rep(overall_missing, length(genes)),
          stringsAsFactors = FALSE
        )
      }
      out[[length(out) + 1L]] <- row
    }
  }
  if (!length(out)) {
    return(data.frame(
      gene_id = character(), group = character(), timepoint_index = integer(),
      time_value = numeric(), time_unit = character(), n = integer(),
      n_subjects = integer(), mean = numeric(), median = numeric(),
      se = numeric(), ci_level = numeric(), ci_low = numeric(),
      ci_high = numeric(), missing = logical(), sparse = logical(),
      sparse_timepoint = logical(), missing_timepoint = logical(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, out)
}

# ---------------------------------------------------------------------------
# Design matrices and hypothesis models
# ---------------------------------------------------------------------------
tc_build_covariates <- function(records, cfg) {
  n <- length(records)
  if (!length(cfg$covariates)) {
    return(list(df = data.frame(row.names = seq_len(n)), specs = data.frame(
      covariate = character(), type = character(), reference_level = character(),
      model_terms = character(), n_terms = integer(), stringsAsFactors = FALSE
    ), status = "ok", detail = ""))
  }
  cols <- list()
  specs <- list()
  for (ci in seq_along(cfg$covariates)) {
    cov <- cfg$covariates[[ci]]
    vals_chr <- vapply(records, function(r) as.character(r$covariates[[cov]]), character(1))
    if (cov %in% names(cfg$reference_levels)) {
      ref <- cfg$reference_levels[[cov]]
      if (!(ref %in% vals_chr)) {
        return(list(
          df = data.frame(row.names = seq_len(n)), specs = data.frame(
            covariate = character(), type = character(), reference_level = character(),
            model_terms = character(), n_terms = integer(), stringsAsFactors = FALSE
          ),
          status = "not_estimable_missing_reference_level",
          detail = sprintf("reference level '%s' for categorical covariate '%s' is absent after record validation", ref, cov)
        ))
      }
      levels <- sort(setdiff(unique(vals_chr), ref))
      if (!length(levels)) {
        return(list(
          df = data.frame(row.names = seq_len(n)), specs = data.frame(
            covariate = character(), type = character(), reference_level = character(),
            model_terms = character(), n_terms = integer(), stringsAsFactors = FALSE
          ),
          status = "not_estimable_constant_covariate",
          detail = sprintf("categorical covariate '%s' has only reference level '%s' after record validation", cov, ref)
        ))
      }
      terms <- character()
      for (lv in levels) {
        nm <- paste0("cov", ci, "_", tc_safe_name(cov), "_", tc_safe_name(lv))
        cols[[nm]] <- as.numeric(vals_chr == lv)
        terms <- c(terms, nm)
      }
      specs[[length(specs) + 1L]] <- data.frame(
        covariate = cov, type = "categorical", reference_level = ref,
        model_terms = paste(terms, collapse = ";"), n_terms = length(terms),
        stringsAsFactors = FALSE
      )
    } else {
      nm <- paste0("cov", ci, "_", tc_safe_name(cov))
      vals_num <- suppressWarnings(as.numeric(vals_chr))
      if (any(!is.finite(vals_num))) {
        return(list(
          df = data.frame(row.names = seq_len(n)), specs = data.frame(
            covariate = character(), type = character(), reference_level = character(),
            model_terms = character(), n_terms = integer(), stringsAsFactors = FALSE
          ),
          status = "not_estimable_covariate_non_numeric",
          detail = sprintf("continuous covariate '%s' has non-finite values after record validation", cov)
        ))
      }
      cols[[nm]] <- vals_num
      specs[[length(specs) + 1L]] <- data.frame(
        covariate = cov, type = "continuous", reference_level = "",
        model_terms = nm, n_terms = 1L, stringsAsFactors = FALSE
      )
    }
  }
  df <- as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE)
  list(df = df, specs = do.call(rbind, specs), status = "ok", detail = "")
}

tc_time_basis <- function(times, cfg) {
  if (cfg$trend_model == "linear") {
    mat <- matrix(as.numeric(times), ncol = 1L)
    colnames(mat) <- "time"
    return(list(status = "ok", detail = "", mat = mat, df = 1L, kind = "linear"))
  }
  if (!requireNamespace("splines", quietly = TRUE)) {
    return(list(status = "not_estimable_missing_splines_package", detail = "R package 'splines' is required for trend_model=spline", mat = NULL, df = 0L, kind = "spline"))
  }
  nuniq <- length(unique(times))
  if (nuniq <= cfg$spline_df) {
    return(list(
      status = "not_estimable_insufficient_timepoints",
      detail = sprintf("spline_df=%d requires more than %d distinct timepoints; got %d",
                       cfg$spline_df, cfg$spline_df, nuniq),
      mat = NULL, df = 0L, kind = "spline"
    ))
  }
  mat <- tryCatch(splines::ns(as.numeric(times), df = cfg$spline_df), error = function(e) NULL)
  if (is.null(mat) || !ncol(mat)) {
    return(list(status = "not_estimable_spline_basis_failed", detail = "splines::ns failed to build the spline basis", mat = NULL, df = 0L, kind = "spline"))
  }
  mat <- as.matrix(mat)
  colnames(mat) <- paste0("time_spline", seq_len(ncol(mat)))
  list(status = "ok", detail = "", mat = mat, df = ncol(mat), kind = "spline")
}

tc_make_test <- function(contrast, cols = integer(), kind = "none", effect_scale = NA_real_) {
  list(
    contrast = as.character(contrast), cols = as.integer(cols), kind = kind,
    effect_scale = as.numeric(effect_scale), status = "ok", reason = "",
    X0 = NULL, XtX_inv0 = NULL
  )
}

tc_make_spec <- function(hypothesis, status = "ok", reason = "", n = 0L,
                         n_timepoints = NA_integer_, tests = list(),
                         formula = "", reference_group = "",
                         reference_timepoint = "") {
  list(
    hypothesis = hypothesis, status = status, reason = reason, n = as.integer(n),
    n_timepoints = as.integer(n_timepoints), tests = tests, formula = formula,
    reference_group = reference_group, reference_timepoint = reference_timepoint,
    X = NULL, XtX_inv = NULL, n_coefficients = NA_integer_, rank = NA_integer_,
    residual_df = NA_integer_
  )
}

tc_build_model_specs <- function(model_records, cfg) {
  n <- length(model_records)
  specs <- list()
  if (n == 0L) {
    for (hyp in TC_HYPOTHESES) {
      st <- if (!(hyp %in% cfg$hypotheses)) "not_requested" else "not_estimable_no_samples"
      rs <- if (st == "not_requested") "excluded from time_course.hypotheses" else "no valid model samples after metadata validation"
      specs[[length(specs) + 1L]] <- tc_make_spec(hyp, status = st, reason = rs)
    }
    return(specs)
  }

  times_raw <- vapply(model_records, function(r) as.numeric(r$time_value), numeric(1))
  times_unique <- sort(unique(times_raw))
  time_range <- if (length(times_unique) >= 2L) diff(range(times_unique)) else 0
  cov_info <- tc_build_covariates(model_records, cfg)
  cov_mat <- if (ncol(cov_info$df)) as.matrix(cov_info$df) else NULL
  basis <- tc_time_basis(times_raw, cfg)
  basis_label <- if (cfg$trend_model == "linear") "time" else sprintf("ns(time, df=%d)", cfg$spline_df)
  cov_label <- if (length(cfg$covariates)) paste0(" + covariate(s): ", paste(cfg$covariates, collapse = ", ")) else ""

  with_cov <- function(mat) {
    X <- mat
    if (!is.null(cov_mat)) X <- cbind(X, cov_mat)
    X <- as.matrix(X)
    storage.mode(X) <- "double"
    X
  }

  for (hyp in TC_HYPOTHESES) {
    if (!(hyp %in% cfg$hypotheses)) {
      specs[[length(specs) + 1L]] <- tc_make_spec(
        hyp, status = "not_requested", reason = "excluded from time_course.hypotheses",
        n = n, n_timepoints = length(times_unique)
      )
      next
    }
    spec <- NULL
    if (hyp == "time_effect") {
      if (length(times_unique) < cfg$min_timepoints) {
        spec <- tc_make_spec(hyp, status = "not_estimable_insufficient_timepoints",
          reason = sprintf("requires at least min_timepoints=%d distinct timepoints; got %d",
                           cfg$min_timepoints, length(times_unique)),
          n = n, n_timepoints = length(times_unique),
          formula = paste0("~ ", basis_label, cov_label))
      } else if (basis$status != "ok") {
        spec <- tc_make_spec(hyp, status = basis$status, reason = basis$detail,
          n = n, n_timepoints = length(times_unique),
          formula = paste0("~ ", basis_label, cov_label))
      } else {
        X <- with_cov(cbind(Intercept = rep(1, n), basis$mat))
        tcols <- 1L + seq_len(basis$df)
        scale <- if (cfg$trend_model == "linear") time_range else NA_real_
        test <- tc_make_test("time_trend", cols = tcols,
          kind = if (basis$df == 1L) "single" else "block", effect_scale = scale)
        spec <- tc_make_spec(hyp, n = n, n_timepoints = length(times_unique),
          tests = list(test), formula = paste0("~ ", basis_label, cov_label))
        spec$X <- X
      }
    } else if (hyp == "within_subject_time_effect") {
      fml <- paste0("~ subject (fixed) + ", basis_label, cov_label)
      if (is.null(cfg$subject_column)) {
        spec <- tc_make_spec(hyp, status = "not_applicable",
          reason = "subject_column not configured (no time_course.subject_column or paired.subject_column)",
          n = n, n_timepoints = length(times_unique), formula = fml)
      } else {
        subj <- vapply(model_records, function(r) as.character(r$subject), character(1))
        n_rep <- sum(vapply(split(times_raw, subj), function(x) length(unique(x)) >= 2L, logical(1)))
        if (n_rep == 0L) {
          spec <- tc_make_spec(hyp, status = "not_applicable",
            reason = "no repeated observations within subjects (no subject has >=2 distinct timepoints)",
            n = n, n_timepoints = length(times_unique), formula = fml)
        } else if (length(times_unique) < cfg$min_timepoints) {
          spec <- tc_make_spec(hyp, status = "not_estimable_insufficient_timepoints",
            reason = sprintf("requires at least min_timepoints=%d distinct timepoints; got %d",
                             cfg$min_timepoints, length(times_unique)),
            n = n, n_timepoints = length(times_unique), formula = fml)
        } else if (basis$status != "ok") {
          spec <- tc_make_spec(hyp, status = basis$status, reason = basis$detail,
            n = n, n_timepoints = length(times_unique), formula = fml)
        } else {
          subjects <- sort(unique(subj))
          subj_dummy <- NULL
          if (length(subjects) > 1L) {
            cols <- list()
            for (s in subjects[-1L]) {
              cols[[paste0("subject_", tc_safe_name(s))]] <- as.numeric(subj == s)
            }
            subj_dummy <- as.data.frame(cols, check.names = FALSE)
          }
          X <- cbind(Intercept = rep(1, n))
          if (!is.null(subj_dummy)) X <- cbind(X, as.matrix(subj_dummy))
          t_start <- ncol(X) + 1L
          X <- cbind(X, basis$mat)
          tcols <- t_start:(t_start + basis$df - 1L)
          X <- with_cov(X)
          scale <- if (cfg$trend_model == "linear") time_range else NA_real_
          test <- tc_make_test("within_subject_time_trend", cols = tcols,
            kind = if (basis$df == 1L) "single" else "block", effect_scale = scale)
          spec <- tc_make_spec(hyp, n = n, n_timepoints = length(times_unique),
            tests = list(test), formula = fml)
          spec$X <- X
        }
      }
    } else if (hyp == "group_by_time") {
      if (is.null(cfg$group_column)) {
        spec <- tc_make_spec(hyp, status = "not_applicable",
          reason = "group_column not configured", n = n,
          n_timepoints = length(times_unique),
          formula = paste0("~ ", basis_label, " * group", cov_label))
      } else {
        grp <- vapply(model_records, function(r) as.character(r$group), character(1))
        groups <- sort(unique(grp))
        ref_group <- cfg$reference_levels[[cfg$group_column]]
        if (is.null(ref_group) || !nzchar(ref_group)) ref_group <- if (length(groups)) groups[[1]] else ""
        fml <- paste0("~ ", basis_label, " * group [ref=", ref_group, "]", cov_label)
        if (length(groups) < 2L) {
          spec <- tc_make_spec(hyp, status = "not_applicable",
            reason = "fewer than two groups after validation", n = n,
            n_timepoints = length(times_unique), formula = fml,
            reference_group = ref_group)
        } else if (!(ref_group %in% groups)) {
          spec <- tc_make_spec(hyp, status = "not_estimable_missing_reference_level",
            reason = sprintf("reference group '%s' is absent after record validation (groups: %s)",
                             ref_group, paste(groups, collapse = ", ")),
            n = n, n_timepoints = length(times_unique), formula = fml,
            reference_group = ref_group,
            tests = list(tc_make_test("all", cols = integer(), kind = "none")))
        } else if (length(times_unique) < cfg$min_timepoints) {
          spec <- tc_make_spec(hyp, status = "not_estimable_insufficient_timepoints",
            reason = sprintf("requires at least min_timepoints=%d distinct timepoints; got %d",
                             cfg$min_timepoints, length(times_unique)),
            n = n, n_timepoints = length(times_unique), formula = fml,
            reference_group = ref_group)
        } else if (basis$status != "ok") {
          spec <- tc_make_spec(hyp, status = basis$status, reason = basis$detail,
            n = n, n_timepoints = length(times_unique), formula = fml,
            reference_group = ref_group)
        } else {
          others <- setdiff(groups, ref_group)
          X <- cbind(Intercept = rep(1, n))
          t_start <- ncol(X) + 1L
          X <- cbind(X, basis$mat)
          tcols <- t_start:(t_start + basis$df - 1L)
          g_dummy_cols <- list()
          for (g in others) {
            g_dummy_cols[[paste0("group_", tc_safe_name(g))]] <- as.numeric(grp == g)
          }
          g_dummy <- as.data.frame(g_dummy_cols, check.names = FALSE)
          X <- cbind(X, as.matrix(g_dummy))
          tests <- list()
          scale <- if (cfg$trend_model == "linear") time_range else NA_real_
          for (g in others) {
            cols <- integer()
            for (j in seq_len(basis$df)) {
              nm <- paste0("grp_", tc_safe_name(g), "_x_", colnames(basis$mat)[j])
              gd <- as.numeric(grp == g)
              X <- cbind(X, gd * basis$mat[, j])
              colnames(X)[ncol(X)] <- nm
              cols <- c(cols, ncol(X))
            }
            tests[[length(tests) + 1L]] <- tc_make_test(
              paste0(g, "_vs_", ref_group), cols = cols,
              kind = if (basis$df == 1L) "single" else "block",
              effect_scale = if (basis$df == 1L) scale else NA_real_
            )
          }
          # keep covariate columns after interactions; time/interaction indices are stable
          X <- with_cov(X)
          spec <- tc_make_spec(hyp, n = n, n_timepoints = length(times_unique),
            tests = tests, formula = fml, reference_group = ref_group)
          spec$X <- X
        }
      }
    } else if (hyp == "timepoint_contrasts") {
      ordered_model <- if (!is.null(cfg$timepoint_order)) {
        cfg$timepoint_order[vapply(cfg$timepoint_order, function(t) {
          any(vapply(times_unique, function(u) tc_same_time(t, u), logical(1)))
        }, logical(1))]
      } else {
        times_unique
      }
      fml <- paste0("~ factor(timepoint)", cov_label)
      if (length(ordered_model) < 2L) {
        spec <- tc_make_spec(hyp, status = "not_applicable",
          reason = "fewer than two observed timepoints after validation", n = n,
          n_timepoints = length(times_unique), formula = fml)
      } else {
        ref_t <- ordered_model[[1]]
        ref_label <- tc_format_number(ref_t)
        others <- ordered_model[-1L]
        X <- cbind(Intercept = rep(1, n))
        tests <- list()
        for (k in seq_along(others)) {
          tt <- others[[k]]
          in_tp <- vapply(times_raw, function(u) tc_same_time(tt, u), logical(1))
          nm <- paste0("timepoint_", tc_safe_name(tc_format_number(tt)))
          X <- cbind(X, as.numeric(in_tp))
          colnames(X)[ncol(X)] <- nm
          tests[[length(tests) + 1L]] <- tc_make_test(
            paste0(tc_format_number(tt), "_vs_", ref_label),
            cols = ncol(X), kind = "single", effect_scale = 1
          )
        }
        X <- with_cov(X)
        spec <- tc_make_spec(hyp, n = n, n_timepoints = length(times_unique),
          tests = tests, formula = paste0("~ factor(timepoint) [ref=", ref_label, "]", cov_label),
          reference_timepoint = ref_label)
        spec$X <- X
      }
    }

    if (is.null(spec)) {
      spec <- tc_make_spec(hyp, status = "not_applicable",
        reason = "hypothesis prerequisites not met", n = n,
        n_timepoints = length(times_unique))
    }

    # covariate encoding failure is explicit for every model
    if (cov_info$status != "ok" && spec$status == "ok") {
      spec$status <- cov_info$status
      spec$reason <- cov_info$detail
    }

    # design rank / residual df checks (canonical design_spec.R helpers)
    if (!is.null(spec$X)) {
      X_info <- design_matrix_info(spec$X)
      rk <- X_info$design_rank
      spec$n_coefficients <- X_info$design_columns
      spec$rank <- rk
      spec$residual_df <- X_info$residual_df
      if (spec$status == "ok") {
        if (isTRUE(X_info$rank_deficient)) {
          spec$status <- "not_estimable_rank_deficient"
          spec$reason <- sprintf(
            "design matrix rank %d < %d coefficients (rank-deficient/confounded design; columns: %s)",
            rk, X_info$design_columns, paste(colnames(spec$X), collapse = ", ")
          )
        } else if (spec$residual_df < 1L) {
          spec$status <- "not_estimable_no_residual_df"
          spec$reason <- sprintf(
            "residual df = %d (n=%d, coefficients=%d)",
            spec$residual_df, nrow(spec$X), X_info$design_columns
          )
        } else {
          inv <- tryCatch(solve(crossprod(spec$X)), error = function(e) NULL)
          if (is.null(inv)) {
            spec$status <- "not_estimable_rank_deficient"
            spec$reason <- "crossprod(X) is not invertible (rank-deficient design)"
          } else {
            spec$XtX_inv <- inv
          }
        }
      }
      if (spec$status == "ok") {
        for (ti in seq_along(spec$tests)) {
          test <- spec$tests[[ti]]
          if (test$kind == "single") {
            if (!length(test$cols) || any(test$cols < 1L | test$cols > ncol(spec$X))) {
              test$status <- "not_estimable_invalid_contrast"
              test$reason <- "contrast column index outside design matrix"
            }
          } else if (test$kind == "block") {
            X0 <- spec$X[, setdiff(seq_len(ncol(spec$X)), test$cols), drop = FALSE]
            X0_info <- design_matrix_info(X0)
            if (!isTRUE(X0_info$full_rank)) {
              test$status <- "not_estimable_rank_deficient"
              test$reason <- "reduced design matrix is rank deficient"
            } else {
              inv0 <- tryCatch(solve(crossprod(X0)), error = function(e) NULL)
              if (is.null(inv0)) {
                test$status <- "not_estimable_rank_deficient"
                test$reason <- "reduced crossprod is not invertible"
              } else {
                test$X0 <- X0
                test$XtX_inv0 <- inv0
              }
            }
          }
          spec$tests[[ti]] <- test
        }
      }
    }
    specs[[length(specs) + 1L]] <- spec
  }
  specs
}

tc_design_table <- function(specs, cfg) {
  rows <- list()
  add <- function(hypothesis, contrast, formula, status, reason, n, n_timepoints,
                  n_coefficients, rank, residual_df, df_num, reference_group,
                  reference_timepoint, effect_scale) {
    rows[[length(rows) + 1L]] <<- data.frame(
      hypothesis = as.character(hypothesis),
      contrast = as.character(contrast),
      model_formula = as.character(formula),
      status = as.character(status),
      reason = as.character(reason),
      n_samples = as.integer(n),
      n_timepoints = as.integer(n_timepoints),
      n_coefficients = as.integer(n_coefficients),
      rank = as.integer(rank),
      residual_df = as.integer(residual_df),
      df_num = as.integer(df_num),
      trend_model = as.character(cfg$trend_model),
      spline_df = as.integer(cfg$spline_df),
      subject_effect = as.character(cfg$subject_effect),
      reference_group = as.character(reference_group),
      reference_timepoint = as.character(reference_timepoint),
      effect_scale = as.numeric(effect_scale),
      stringsAsFactors = FALSE
    )
  }
  for (spec in specs) {
    if (!length(spec$tests)) {
      add(spec$hypothesis, "", spec$formula, spec$status, spec$reason, spec$n,
          spec$n_timepoints, spec$n_coefficients, spec$rank, spec$residual_df,
          NA_integer_, spec$reference_group, spec$reference_timepoint, NA_real_)
      next
    }
    for (test in spec$tests) {
      st <- if (spec$status != "ok") spec$status else test$status
      rs <- if (spec$status != "ok") spec$reason else test$reason
      df_num <- if (identical(test$kind, "block")) length(test$cols) else if (identical(test$kind, "single")) 1L else NA_integer_
      add(spec$hypothesis, test$contrast, spec$formula, st, rs, spec$n,
          spec$n_timepoints, spec$n_coefficients, spec$rank, spec$residual_df,
          df_num, spec$reference_group, spec$reference_timepoint, test$effect_scale)
    }
  }
  if (!length(rows)) {
    return(data.frame(
      hypothesis = character(), contrast = character(), model_formula = character(),
      status = character(), reason = character(), n_samples = integer(),
      n_timepoints = integer(), n_coefficients = integer(), rank = integer(),
      residual_df = integer(), df_num = integer(), trend_model = character(),
      spline_df = integer(), subject_effect = character(), reference_group = character(),
      reference_timepoint = character(), effect_scale = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, rows)
}

tc_empty_genes <- function() {
  data.frame(
    gene_id = character(), hypothesis = character(), contrast = character(),
    model = character(), n_samples = integer(), n_timepoints = integer(),
    n_coefficients = integer(), df_num = integer(), df_den = integer(),
    statistic_type = character(), statistic = numeric(),
    effect_log2 = numeric(), se_log2 = numeric(), p_value = numeric(),
    padj = numeric(), significant = logical(), lfc_significant = logical(),
    status = character(), detail = character(), stringsAsFactors = FALSE
  )
}

tc_fit_gene_models <- function(expr_mat, model_records, cfg) {
  expr_mat <- as.matrix(expr_mat)
  storage.mode(expr_mat) <- "double"
  genes <- rownames(expr_mat)
  if (is.null(genes) || anyNA(genes) || any(!nzchar(genes))) {
    stop("expression matrix must have non-empty unique gene IDs as rownames")
  }
  if (length(model_records) && ncol(expr_mat) != length(model_records)) {
    stop("expression matrix columns must match model records")
  }
  specs <- tc_build_model_specs(model_records, cfg)
  design <- tc_design_table(specs, cfg)
  rows <- list()
  add_row <- function(gene, hyp, contrast, model, n, nt, ncoef, df_num, df_den,
                      stat_type, stat, eff, se_eff, p, status, detail) {
    rows[[length(rows) + 1L]] <<- data.frame(
      gene_id = as.character(gene), hypothesis = as.character(hyp),
      contrast = as.character(contrast), model = as.character(model),
      n_samples = as.integer(n), n_timepoints = as.integer(nt),
      n_coefficients = as.integer(ncoef), df_num = as.integer(df_num),
      df_den = as.integer(df_den), statistic_type = as.character(stat_type),
      statistic = as.numeric(stat), effect_log2 = as.numeric(eff),
      se_log2 = as.numeric(se_eff), p_value = as.numeric(p),
      padj = NA_real_, significant = NA, lfc_significant = NA,
      status = as.character(status), detail = as.character(detail),
      stringsAsFactors = FALSE
    )
  }
  for (spec in specs) {
    if (!length(spec$tests)) next
    for (gi in seq_along(genes)) {
      gene <- genes[[gi]]
      if (spec$status != "ok") {
        for (test in spec$tests) {
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, NA_integer_,
                  spec$residual_df, NA_character_, NA_real_, NA_real_, NA_real_,
                  NA_real_, spec$status, spec$reason)
        }
        next
      }
      y <- as.numeric(expr_mat[gi, ])
      if (any(!is.finite(y))) {
        for (test in spec$tests) {
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, NA_integer_,
                  spec$residual_df, NA_character_, NA_real_, NA_real_, NA_real_,
                  NA_real_, "skipped_non_finite_expression",
                  "non-finite expression values across included samples")
        }
        next
      }
      if (length(y) < 2L || stats::sd(y) < 1e-12 || diff(range(y)) <= 1e-12) {
        for (test in spec$tests) {
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, NA_integer_,
                  spec$residual_df, NA_character_, NA_real_, NA_real_, NA_real_,
                  NA_real_, "skipped_constant_expression",
                  "constant expression across included samples; no model fitted")
        }
        next
      }
      X <- spec$X
      inv <- spec$XtX_inv
      df_den <- spec$residual_df
      beta <- as.numeric(inv %*% crossprod(X, y))
      fitted <- as.numeric(X %*% beta)
      rss <- sum((y - fitted)^2)
      scale_y <- max(1, sum(y^2))
      if (!is.finite(rss)) {
        for (test in spec$tests) {
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, NA_integer_, df_den,
                  NA_character_, NA_real_, NA_real_, NA_real_, NA_real_,
                  "not_estimable_fit_error", "non-finite residual sum of squares")
        }
        next
      }
      if (rss <= 1e-12 * scale_y) {
        for (test in spec$tests) {
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, NA_integer_, df_den,
                  NA_character_, NA_real_, NA_real_, NA_real_, NA_real_,
                  "not_estimable_zero_residual",
                  "residual sum of squares ~ 0 (perfect fit); partial tests not defined")
        }
        next
      }
      for (test in spec$tests) {
        if (!identical(test$status, "ok")) {
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, NA_integer_, df_den,
                  NA_character_, NA_real_, NA_real_, NA_real_, NA_real_,
                  test$status, test$reason)
          next
        }
        if (identical(test$kind, "single")) {
          j <- test$cols[[1]]
          b <- beta[[j]]
          se_b <- sqrt(max(inv[j, j], 0) * rss / df_den)
          if (!is.finite(b) || !is.finite(se_b) || se_b <= 0) {
            add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                    spec$n_timepoints, spec$n_coefficients, 1L, df_den,
                    "t", NA_real_, NA_real_, NA_real_, NA_real_,
                    "not_estimable_zero_se", "coefficient or standard error is not finite/positive")
            next
          }
          tstat <- b / se_b
          p <- 2 * stats::pt(-abs(tstat), df = df_den)
          eff <- if (is.finite(test$effect_scale)) b * test$effect_scale else NA_real_
          se_eff <- if (is.finite(test$effect_scale)) se_b * abs(test$effect_scale) else NA_real_
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, 1L, df_den,
                  "t", tstat, eff, se_eff, p, "ok", "")
        } else if (identical(test$kind, "block")) {
          X0 <- test$X0
          inv0 <- test$XtX_inv0
          df_num <- length(test$cols)
          beta0 <- as.numeric(inv0 %*% crossprod(X0, y))
          rss0 <- sum((y - as.numeric(X0 %*% beta0))^2)
          diff_rss <- rss0 - rss
          if (!is.finite(diff_rss)) {
            add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                    spec$n_timepoints, spec$n_coefficients, df_num, df_den,
                    "F", NA_real_, NA_real_, NA_real_, NA_real_,
                    "not_estimable_fit_error", "non-finite reduced residual sum of squares")
            next
          }
          if (diff_rss < 0 && abs(diff_rss) <= 1e-8 * max(1, rss0)) diff_rss <- 0
          if (diff_rss < 0) {
            add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                    spec$n_timepoints, spec$n_coefficients, df_num, df_den,
                    "F", NA_real_, NA_real_, NA_real_, NA_real_,
                    "not_estimable_numerical_error",
                    "reduced model RSS exceeds full model RSS")
            next
          }
          Fstat <- (diff_rss / df_num) / (rss / df_den)
          p <- stats::pf(Fstat, df1 = df_num, df2 = df_den, lower.tail = FALSE)
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, df_num, df_den,
                  "F", Fstat, NA_real_, NA_real_, p, "ok", "")
        } else {
          add_row(gene, spec$hypothesis, test$contrast, spec$formula, spec$n,
                  spec$n_timepoints, spec$n_coefficients, NA_integer_, df_den,
                  NA_character_, NA_real_, NA_real_, NA_real_, NA_real_,
                  "not_estimable_invalid_contrast", "unsupported contrast kind")
        }
      }
    }
  }
  tab <- if (length(rows)) do.call(rbind, rows) else tc_empty_genes()
  if (nrow(tab)) {
    if (identical(cfg$padj_scope, "global")) {
      idx <- which(tab$status == "ok" & is.finite(tab$p_value))
      if (length(idx)) {
        tab$padj[idx] <- stats::p.adjust(tab$p_value[idx], method = cfg$padj_method)
      }
    } else {
      for (hyp in unique(tab$hypothesis)) {
        idx <- which(tab$hypothesis == hyp & tab$status == "ok" & is.finite(tab$p_value))
        if (length(idx)) {
          tab$padj[idx] <- stats::p.adjust(tab$p_value[idx], method = cfg$padj_method)
        }
      }
    }
    tab$significant <- ifelse(is.na(tab$padj), NA, tab$padj <= cfg$padj_threshold)
    tab$lfc_significant <- ifelse(
      is.na(tab$padj) | is.na(tab$effect_log2), NA,
      tab$significant & abs(tab$effect_log2) >= cfg$lfc_threshold
    )
  }
  list(table = tab, design = design, specs = specs)
}

tc_hypothesis_summary <- function(design, genes, cfg) {
  out <- list()
  for (hyp in TC_HYPOTHESES) {
    d <- design[design$hypothesis == hyp, , drop = FALSE]
    g <- genes[genes$hypothesis == hyp, , drop = FALSE]
    if (!(hyp %in% cfg$hypotheses)) {
      status <- "not_requested"
    } else if (!nrow(d)) {
      status <- "not_configured"
    } else if (all(d$status == "ok")) {
      status <- "ok"
    } else if (all(d$status == "not_applicable")) {
      status <- "not_applicable"
    } else {
      bad <- sort(unique(d$status[d$status != "ok"]))
      status <- paste(bad, collapse = ";")
    }
    out[[hyp]] <- list(
      status = status,
      contrasts = nrow(d),
      estimable_contrasts = sum(d$status == "ok"),
      n_genes_tested = if (nrow(g)) sum(g$status == "ok") else 0L,
      n_genes_significant = if (nrow(g)) sum(g$significant %in% TRUE) else 0L
    )
  }
  out
}

tc_sensitivity_diagnostics <- function(summary, design, genes, cfg,
                                       timepoints = NULL, trajectories = NULL) {
  rows <- list()
  add <- function(code, severity, scope, metric, value, threshold, detail, recommendation) {
    rows[[length(rows) + 1L]] <<- data.frame(
      code = as.character(code), severity = as.character(severity),
      scope = as.character(scope), metric = as.character(metric),
      value = as.character(value), threshold = as.character(threshold),
      detail = as.character(detail), recommendation = as.character(recommendation),
      stringsAsFactors = FALSE
    )
  }
  emit <- function(code, condition, scope, metric, value, threshold,
                   ok_detail, warn_detail, recommendation) {
    sev <- if (isTRUE(condition)) "warning" else "info"
    add(code, sev, scope, metric, value, threshold,
        if (isTRUE(condition)) warn_detail else ok_detail, recommendation)
  }

  ok_design <- if (is.data.frame(design) && nrow(design)) {
    design[design$status == "ok" & is.finite(design$residual_df), , drop = FALSE]
  } else {
    design[0, , drop = FALSE]
  }
  min_df <- if (is.data.frame(ok_design) && nrow(ok_design)) {
    min(as.integer(ok_design$residual_df))
  } else {
    NA_integer_
  }
  emit(
    "low_residual_df", is.na(min_df) || min_df < 3L, "design",
    "min_residual_df", if (is.na(min_df)) "NA" else as.character(min_df),
    "< 3 residual df",
    sprintf("minimum residual df across estimable models is %d", min_df),
    sprintf("minimum residual df across estimable models is %d (< 3): t/F tests and p-values are unstable", min_df),
    "add biological replicates or simplify the model; treat p-values as exploratory"
  )

  n_tp <- if (!is.null(summary$n_model_timepoints)) {
    as.integer(summary$n_model_timepoints)
  } else {
    length(summary$model_timepoints)
  }
  min_tp <- as.integer(cfg$min_timepoints)
  emit(
    "minimal_timepoint_coverage", n_tp <= min_tp, "design",
    "n_model_timepoints", as.character(n_tp),
    sprintf("> min_timepoints=%d", min_tp),
    sprintf("%d model-valid timepoints (> min_timepoints=%d)", n_tp, min_tp),
    sprintf("%d model-valid timepoints (<= min_timepoints=%d): trend shape cannot be checked and tests have limited support", n_tp, min_tp),
    "add timepoints or keep trends descriptive"
  )

  n_sparse_tp <- as.integer(if (!is.null(summary$n_sparse_timepoints)) summary$n_sparse_timepoints else 0L)
  n_missing_tp <- as.integer(if (!is.null(summary$n_missing_timepoints)) summary$n_missing_timepoints else 0L)
  emit(
    "sparse_or_missing_timepoints", (n_sparse_tp + n_missing_tp) > 0L,
    "metadata", "sparse_timepoints;missing_timepoints",
    sprintf("%d;%d", n_sparse_tp, n_missing_tp), "0;0",
    sprintf("no sparse or missing requested timepoints (sparse=%d, missing=%d)", n_sparse_tp, n_missing_tp),
    sprintf("%d sparse and %d missing requested timepoint(s): trajectories/cells remain flagged and are not imputed", n_sparse_tp, n_missing_tp),
    "increase replication at sparse timepoints or restrict inference to observed timepoints"
  )

  code_count <- function(nm) {
    x <- summary$issues_by_code[[nm]]
    if (is.null(x) || !length(x)) 0L else as.integer(x[[1]])
  }
  n_cell_sparse <- code_count("sparse_timepoint_group")
  n_cell_missing <- code_count("missing_timepoint_group")
  emit(
    "sparse_or_missing_group_cells", (n_cell_sparse + n_cell_missing) > 0L,
    "metadata", "sparse_group_cells;missing_group_cells",
    sprintf("%d;%d", n_cell_sparse, n_cell_missing), "0;0",
    sprintf("no sparse or missing group x timepoint cells (sparse=%d, missing=%d)", n_cell_sparse, n_cell_missing),
    sprintf("%d sparse and %d missing group x timepoint cell(s): group-specific trends rely on unequal support", n_cell_sparse, n_cell_missing),
    "add samples to empty/sparse group x timepoint cells or avoid group-by-time contrasts"
  )

  min_tp_n <- NA_integer_
  if (!is.null(timepoints) && is.data.frame(timepoints) && nrow(timepoints)) {
    observed_n <- timepoints$n_samples[!is.na(timepoints$observed) & timepoints$observed & is.finite(timepoints$n_samples)]
    if (length(observed_n)) min_tp_n <- as.integer(min(observed_n))
  }
  emit(
    "small_timepoint_sample_size", is.na(min_tp_n) || min_tp_n < 3L,
    "metadata", "min_observed_timepoint_samples",
    if (is.na(min_tp_n)) "NA" else as.character(min_tp_n),
    "< 3 samples",
    sprintf("minimum observed samples per timepoint is %d (>= 3)", min_tp_n),
    sprintf("minimum observed samples per timepoint is %d (< 3): means/variances at that timepoint are unstable", min_tp_n),
    "add samples at thinly sampled timepoints or avoid contrasts involving them"
  )

  n_valid <- as.integer(summary$n_model_valid)
  sample_threshold <- max(as.integer(cfg$min_samples), 6L)
  emit(
    "small_sample_size", n_valid < sample_threshold, "design",
    "n_model_valid", as.character(n_valid),
    sprintf("< max(min_samples=%d, 6)", as.integer(cfg$min_samples)),
    sprintf("%d model-valid samples (>= %d)", n_valid, sample_threshold),
    sprintf("%d model-valid samples (< %d): low power and unstable variance estimates", n_valid, sample_threshold),
    "add biological replicates; report small-study results as exploratory"
  )

  n_gene_rows_ok <- if (is.data.frame(genes) && nrow(genes)) sum(genes$status == "ok") else 0L
  n_genes_total <- if (is.data.frame(genes) && nrow(genes)) length(unique(genes$gene_id)) else 0L
  n_genes_tested <- if (is.data.frame(genes) && nrow(genes)) length(unique(genes$gene_id[genes$status == "ok"])) else 0L
  emit(
    "few_tested_genes", n_genes_total == 0L || n_genes_tested == 0L,
    "data", "genes_tested",
    sprintf("%d/%d", n_genes_tested, n_genes_total), ">= 1 tested gene",
    sprintf("%d/%d genes contributed at least one estimable test (%d ok gene-contrast rows)", n_genes_tested, n_genes_total, n_gene_rows_ok),
    sprintf("only %d/%d genes contributed an estimable test: results cover limited data", n_genes_tested, n_genes_total),
    "review expression filtering/constant genes or metadata completeness"
  )

  if (nrow(do.call(rbind, rows))) {
    base_warn <- sum(vapply(rows, function(r) identical(r$severity[[1]], "warning"), logical(1)))
  } else {
    base_warn <- 0L
  }
  add(
    "inferential_interpretation",
    if (base_warn > 0L) "warning" else "info", "overall",
    "sensitivity_warnings", as.character(base_warn), "0 warnings",
    if (base_warn > 0L) {
      sprintf("%d sensitivity check(s) flagged small/sparse/unbalanced design: p-values/FDR are exploratory decision support, not confirmatory inference; descriptive trajectories remain available with explicit flags", base_warn)
    } else {
      "design passes minimum sensitivity checks; inferential results remain associational (OLS on log2(CPM+1), fixed subject effects, independent errors) and require biological validation"
    },
    if (base_warn > 0L) "do not over-interpret nominal significance; increase n/replicates/timepoints or report results as exploratory" else "report assumptions and limitations alongside results"
  )
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# Methods and HTML report helpers
# ---------------------------------------------------------------------------
tc_methods_table <- function(cfg, summary, design) {
  hyp_status <- vapply(TC_HYPOTHESES, function(h) {
    d <- design[design$hypothesis == h, , drop = FALSE]
    if (!(h %in% cfg$hypotheses)) return("not_requested")
    if (!nrow(d)) return("not_configured")
    if (all(d$status == "ok")) "ok" else paste(sort(unique(d$status)), collapse = ";")
  }, character(1))
  scope_text <- if (identical(cfg$padj_scope, "global")) {
    "across all tested gene x hypothesis/contrast rows (all hypotheses pooled); skipped/non-estimable genes are not tested"
  } else {
    "within each hypothesis family across all tested genes (including gene x contrast pairs); skipped/non-estimable genes are not tested"
  }
  data.frame(
    key = c(
      "module", "time_column", "time_unit", "timepoint_order", "trend_model",
      "spline_df", "hypotheses", "hypothesis_status", "subject_column",
      "subject_column_source", "subject_effect", "group_column", "covariates",
      "reference_levels", "repeated_measures_policy", "missing_record_policy",
      "sparse_timepoint_policy", "missing_timepoint_policy",
      "irregular_schedule_policy", "descriptive_only_policy",
      "expression_scale",
      "model_implementation", "uncertainty", "multiplicity_method",
      "padj_scope", "multiplicity_scope", "multiplicity_threshold", "lfc_threshold",
      "min_samples", "min_samples_per_timepoint", "min_replicates",
      "min_timepoints", "top_genes", "sensitivity_policy", "limitations"
    ),
    value = c(
      "time_course (explicit longitudinal/time-course analysis)",
      cfg$time_column, cfg$time_unit,
      if (is.null(cfg$timepoint_order)) "observed numeric values sorted ascending" else paste(vapply(cfg$timepoint_order, tc_format_number, character(1)), collapse = ", "),
      cfg$trend_model, as.character(cfg$spline_df),
      paste(cfg$hypotheses, collapse = ", "),
      paste(paste0(names(hyp_status), "=", unname(hyp_status)), collapse = "; "),
      if (is.null(cfg$subject_column)) "none" else cfg$subject_column,
      if (is.null(cfg$subject_column_source)) "none" else cfg$subject_column_source,
      cfg$subject_effect,
      if (is.null(cfg$group_column)) "none" else cfg$group_column,
      if (length(cfg$covariates)) paste(cfg$covariates, collapse = ", ") else "none",
      if (length(cfg$reference_levels)) paste(names(cfg$reference_levels), unlist(cfg$reference_levels, use.names = FALSE), sep = "=", collapse = "; ") else "none",
      "subject IDs modelled as categorical fixed effects only; no random/mixed models; within_subject_time_effect requires >=2 distinct timepoints per subject",
      "complete-case: records with missing/invalid time/sample/subject/group/covariate, duplicate sample, duplicate subject x timepoint or timepoint outside explicit order are excluded and listed in time_course_issues.tsv; never imputed",
      sprintf("flagged sparse_timepoint when valid samples per timepoint < min_samples_per_timepoint=%d; trajectories keep n/SE/CI", cfg$min_samples_per_timepoint),
      "requested timepoints (timepoint_order) absent from valid samples are flagged missing_timepoint and shown explicitly in trajectories/HTML with n=0 and NA statistics",
      "linear trend uses actual numeric time values (no equal-spacing assumption); irregular schedules are respected; spline uses natural cubic splines on actual values",
      "trajectories/medians are descriptive and have no p-values; inferential tests are reported only for explicit linear-model hypotheses",
      TC_EXPRESSION_SCALE,
      "base R OLS with explicit design matrices (qr/xtx inversion), partial t tests (1 df) and partial F tests (>1 df); no limma/DESeq2 mixed effects",
      sprintf("t-based standard error and CI at level %s for trajectory means (n>=2); coefficients: t/F tests with residual df", format(cfg$ci_level)),
      cfg$padj_method,
      cfg$padj_scope,
      scope_text,
      format(cfg$padj_threshold), format(cfg$lfc_threshold),
      as.character(cfg$min_samples), as.character(cfg$min_samples_per_timepoint),
      as.character(cfg$min_replicates), as.character(cfg$min_timepoints),
      as.character(cfg$top_genes),
      "time_course_sensitivity.tsv records residual-df, sample-size, timepoint-coverage and sparse/missing-cell diagnostics; any warning marks p-values/FDR as exploratory decision support rather than confirmatory inference",
      sprintf("small n/unbalanced designs, sparse/missing timepoints flagged not imputed, fixed subject effects only (between-subject covariates constant within subject can be confounded with subject fixed effects), irregular schedules use actual numeric times, multiple testing controlled via BH FDR (%s scope: %s), models assume independent errors (no repeated-measures covariance structure), results are associations not causality", cfg$padj_method, cfg$padj_scope)
    ),
    stringsAsFactors = FALSE
  )
}

tc_html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&#39;", x, fixed = TRUE)
  x
}

tc_html_table <- function(df, caption = NULL, max_rows = 200L) {
  parts <- character()
  if (!is.null(caption)) {
    parts <- c(parts, sprintf("<p><strong>%s</strong></p>", tc_html_escape(caption)))
  }
  if (is.null(df) || !nrow(df)) {
    parts <- c(parts, "<p><em>No rows.</em></p>")
    return(paste(parts, collapse = "\n"))
  }
  show <- utils::head(df, max_rows)
  header <- paste0(
    "<tr>", paste0("<th>", tc_html_escape(colnames(show)), "</th>", collapse = ""), "</tr>"
  )
  body <- vapply(seq_len(nrow(show)), function(i) {
    cells <- vapply(seq_len(ncol(show)), function(j) {
      v <- show[[j]][i]
      if (is.na(v)) "<td>NA</td>" else paste0("<td>", tc_html_escape(v), "</td>")
    }, character(1))
    paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }, character(1))
  parts <- c(parts, "<table border='1' cellpadding='4' cellspacing='0'>", header, body, "</table>")
  if (nrow(df) > max_rows) {
    parts <- c(parts, sprintf("<p><em>Showing first %d of %d rows; full table in TSV files.</em></p>",
                              max_rows, nrow(df)))
  }
  paste(parts, collapse = "\n")
}

tc_svg_trajectory <- function(gene_id, traj_gene, cfg, time_meta) {
  groups <- unique(traj_gene$group)
  tvals <- sort(unique(traj_gene$time_value))
  x_min <- min(tvals)
  x_max <- max(tvals)
  x_pos <- function(t) {
    if (length(tvals) <= 1L || x_max == x_min) return(rep(200, length(t)))
    55 + (as.numeric(t) - x_min) / (x_max - x_min) * 330
  }
  y_all <- c(traj_gene$mean, traj_gene$ci_low, traj_gene$ci_high)
  y_all <- y_all[is.finite(y_all)]
  if (!length(y_all)) y_all <- c(0, 1)
  y_min <- min(y_all); y_max <- max(y_all)
  if (y_max == y_min) { y_min <- y_min - 1; y_max <- y_max + 1 }
  pad <- (y_max - y_min) * 0.12
  y_min <- y_min - pad; y_max <- y_max + pad
  y_pos <- function(v) 185 - (as.numeric(v) - y_min) / (y_max - y_min) * 150
  colors <- c("#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2")
  parts <- character()
  parts <- c(parts, sprintf(
    "<svg xmlns='http://www.w3.org/2000/svg' width='460' height='245' viewBox='0 0 460 245' role='img' aria-label='%s trajectories'>",
    tc_html_escape(gene_id)
  ))
  parts <- c(parts, "<rect x='0' y='0' width='460' height='245' fill='#ffffff'/>")
  parts <- c(parts, sprintf("<text x='12' y='18' font-family='Arial,sans-serif' font-size='13' font-weight='bold' fill='#1f3b54'>%s</text>",
                            tc_html_escape(gene_id)))
  parts <- c(parts, "<line x1='55' y1='185' x2='400' y2='185' stroke='#555' stroke-width='1'/>")
  parts <- c(parts, "<line x1='55' y1='35' x2='55' y2='185' stroke='#555' stroke-width='1'/>")
  # y axis labels
  y_ticks <- c(y_min + (y_max - y_min) * 0.15, (y_min + y_max) / 2, y_max - (y_max - y_min) * 0.15)
  for (yv in y_ticks) {
    yy <- y_pos(yv)
    parts <- c(parts, sprintf("<line x1='50' y1='%.1f' x2='55' y2='%.1f' stroke='#777'/>", yy, yy))
    parts <- c(parts, sprintf("<text x='48' y='%.1f' text-anchor='end' font-family='Arial,sans-serif' font-size='9' fill='#444'>%.2f</text>", yy + 3, yv))
  }
  # x axis ticks + missing timepoint markers
  missing_t <- unique(traj_gene$time_value[traj_gene$missing_timepoint %in% TRUE])
  for (t in tvals) {
    xx <- x_pos(t)
    parts <- c(parts, sprintf("<line x1='%.1f' y1='185' x2='%.1f' y2='190' stroke='#777'/>", xx, xx))
    parts <- c(parts, sprintf("<text x='%.1f' y='202' text-anchor='middle' font-family='Arial,sans-serif' font-size='9' fill='#444'>%s</text>",
                              xx, tc_html_escape(tc_format_number(t))))
    if (t %in% missing_t) {
      parts <- c(parts, sprintf("<line x1='%.1f' y1='35' x2='%.1f' y2='185' stroke='#b22222' stroke-dasharray='4 3'/>", xx, xx))
      parts <- c(parts, sprintf("<text x='%.1f' y='30' text-anchor='middle' font-family='Arial,sans-serif' font-size='8' fill='#b22222'>missing tp</text>", xx))
    }
  }
  parts <- c(parts, sprintf("<text x='%d' y='223' text-anchor='middle' font-family='Arial,sans-serif' font-size='9' fill='#444'>time (%s, %s)</text>",
                            as.integer((55 + 400) / 2), tc_html_escape(cfg$time_unit),
                            tc_html_escape(if (cfg$trend_model == "linear") "linear actual values" else sprintf("ns df=%d", cfg$spline_df))))
  # groups: CI band + error bars + mean line
  for (gi in seq_along(groups)) {
    g <- groups[[gi]]
    d <- traj_gene[traj_gene$group == g, , drop = FALSE]
    d <- d[order(d$timepoint_index), , drop = FALSE]
    col <- colors[((gi - 1L) %% length(colors)) + 1L]
    obs <- d[!is.na(d$mean), , drop = FALSE]
    if (nrow(obs) >= 2L) {
      ok_ci <- obs[is.finite(obs$ci_low) & is.finite(obs$ci_high), , drop = FALSE]
      if (nrow(ok_ci) >= 2L) {
        upper <- paste(sprintf("%.1f,%.1f", x_pos(ok_ci$time_value), y_pos(ok_ci$ci_high)), collapse = " ")
        lower <- paste(sprintf("%.1f,%.1f", rev(x_pos(ok_ci$time_value)), rev(y_pos(ok_ci$ci_low))), collapse = " ")
        parts <- c(parts, sprintf("<polygon points='%s %s' fill='%s' fill-opacity='0.14' stroke='none'/>", upper, lower, col))
      }
      pts <- sprintf("%.1f,%.1f", x_pos(obs$time_value), y_pos(obs$mean))
      parts <- c(parts, sprintf("<polyline points='%s' fill='none' stroke='%s' stroke-width='2'/>",
                                paste(pts, collapse = " "), col))
    }
    for (k in seq_len(nrow(d))) {
      if (!is.finite(d$mean[k])) next
      xx <- x_pos(d$time_value[k]); yy <- y_pos(d$mean[k])
      if (is.finite(d$ci_low[k]) && is.finite(d$ci_high[k])) {
        ylo <- y_pos(d$ci_low[k]); yhi <- y_pos(d$ci_high[k])
        parts <- c(parts, sprintf("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='%s' stroke-width='1'/>", xx, ylo, xx, yhi, col))
        parts <- c(parts, sprintf("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='%s' stroke-width='1'/>", xx - 3, ylo, xx + 3, ylo, col))
        parts <- c(parts, sprintf("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='%s' stroke-width='1'/>", xx - 3, yhi, xx + 3, yhi, col))
      }
      sparse_flag <- isTRUE(d$sparse[k])
      fill <- if (sparse_flag) "#ffffff" else col
      stroke_w <- if (sparse_flag) "1.5" else "1"
      parts <- c(parts, sprintf("<circle cx='%.1f' cy='%.1f' r='%.1f' fill='%s' stroke='%s' stroke-width='%s'><title>%s group=%s n=%d%s</title></circle>",
                                xx, yy, if (sparse_flag) 3.2 else 3.8, fill, col, stroke_w,
                                tc_html_escape(gene_id), tc_html_escape(g), as.integer(d$n[k]),
                                if (sparse_flag) " sparse" else ""))
      if (sparse_flag) {
        parts <- c(parts, sprintf("<text x='%.1f' y='%.1f' font-family='Arial,sans-serif' font-size='7' fill='#9a5b00'>sparse</text>", xx + 5, yy - 4))
      }
    }
  }
  # legend
  lx <- 405
  for (gi in seq_along(groups)) {
    col <- colors[((gi - 1L) %% length(colors)) + 1L]
    parts <- c(parts, sprintf("<line x1='%d' y1='%d' x2='%d' y2='%d' stroke='%s' stroke-width='2'/>",
                              lx, 50 + (gi - 1L) * 14, lx + 14, 50 + (gi - 1L) * 14, col))
    parts <- c(parts, sprintf("<text x='%d' y='%d' font-family='Arial,sans-serif' font-size='9' fill='#333'>%s</text>",
                              lx + 18, 53 + (gi - 1L) * 14, tc_html_escape(g)))
  }
  parts <- c(parts, "<text x='12' y='238' font-family='Arial,sans-serif' font-size='8' fill='#666'>hollow point=sparse; dashed vertical=requested missing timepoint; bars/band=CI</text>")
  parts <- c(parts, "</svg>")
  paste(parts, collapse = "\n")
}

tc_render_html <- function(cfg, summary, timepoints, design, genes, traj, issues,
                           methods_df, files_list, manifest_status,
                           sensitivity = NULL) {
  tested <- genes[genes$status == "ok" & is.finite(genes$padj), , drop = FALSE]
  selected_genes <- character()
  if (nrow(tested)) {
    ord <- order(tested$padj, tested$p_value, tested$gene_id)
    selected_genes <- unique(tested$gene_id[ord])
  }
  all_traj_genes <- unique(traj$gene_id)
  selected_genes <- utils::head(unique(c(selected_genes, all_traj_genes)), cfg$top_genes)

  # top genes table sorted by minimum padj/p
  top_table <- data.frame()
  if (nrow(genes)) {
    ok <- genes[genes$status == "ok" & is.finite(genes$padj), , drop = FALSE]
    if (nrow(ok)) {
      ok <- ok[order(ok$hypothesis, ok$padj, ok$p_value, ok$gene_id), , drop = FALSE]
      ok <- do.call(rbind, lapply(split(ok, ok$hypothesis), function(d) utils::head(d, cfg$top_genes)))
      top_table <- ok
    }
  }

  svgs <- vapply(selected_genes, function(g) {
    tg <- traj[traj$gene_id == g, , drop = FALSE]
    tc_svg_trajectory(g, tg, cfg, timepoints)
  }, character(1))

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'><head><meta charset='utf-8'>",
    "<title>RTrans time-course analysis (explicit time metadata)</title>",
    "<style>body{font-family:Arial,Helvetica,sans-serif;margin:24px;line-height:1.35;max-width:1250px}",
    "table{border-collapse:collapse;margin:8px 0 18px 0;font-size:12px}",
    "th{background:#eef3f8;text-align:left}td,th{border:1px solid #c8d2dc;padding:3px 6px;vertical-align:top}",
    "code{background:#f4f6f8;padding:1px 4px}h1,h2,h3{color:#1f3b54}.warn{color:#9a5b00}",
    ".traj{display:inline-block;margin:6px 10px 10px 0;border:1px solid #dde3e9;padding:2px}",
    "</style></head><body>",
    "<h1>Time-course analysis with explicit time metadata</h1>",
    sprintf("<p>Status: <strong>%s</strong></p>", tc_html_escape(manifest_status)),
    "<h2>Explicit metadata contract</h2>",
    "<p>Time values are parsed as finite numbers from the configured <code>time_column</code> with the explicit <code>time_unit</code> (units are never converted implicitly). Optional <code>timepoint_order</code> must be strictly increasing and cover all observed values; listed-but-absent timepoints are flagged as <code>missing_timepoint</code>. Repeated observations use fixed subject effects coordinated with <code>paired.subject_column</code> (issue #22); random/mixed models are not implemented. Records with missing/invalid metadata or conflicting duplicates are excluded explicitly in <code>time_course_issues.tsv</code> (never imputed).</p>",
    tc_html_table(data.frame(
      parameter = c(
        "time_column", "time_unit", "timepoint_order", "trend_model", "spline_df",
        "subject_column", "subject_column_source", "subject_effect",
        "group_column", "covariates", "reference_levels", "hypotheses",
        "padj_threshold", "lfc_threshold", "ci_level", "padj_method", "padj_scope",
        "min_samples", "min_samples_per_timepoint", "min_replicates",
        "min_timepoints", "top_genes"
      ),
      value = c(
        tc_chr1(cfg$time_column), tc_chr1(cfg$time_unit),
        if (is.null(cfg$timepoint_order)) "observed numeric values sorted" else paste(vapply(cfg$timepoint_order, tc_format_number, character(1)), collapse = ", "),
        tc_chr1(cfg$trend_model), as.character(cfg$spline_df),
        if (is.null(cfg$subject_column)) "null" else cfg$subject_column,
        if (is.null(cfg$subject_column_source)) "null" else cfg$subject_column_source,
        tc_chr1(cfg$subject_effect),
        if (is.null(cfg$group_column)) "null" else cfg$group_column,
        if (length(cfg$covariates)) paste(cfg$covariates, collapse = ", ") else "none",
        if (length(cfg$reference_levels)) paste(names(cfg$reference_levels), unlist(cfg$reference_levels, use.names = FALSE), sep = "=", collapse = "; ") else "none",
        paste(cfg$hypotheses, collapse = ", "),
        as.character(cfg$padj_threshold), as.character(cfg$lfc_threshold),
        as.character(cfg$ci_level), tc_chr1(cfg$padj_method), tc_chr1(cfg$padj_scope),
        as.character(cfg$min_samples), as.character(cfg$min_samples_per_timepoint),
        as.character(cfg$min_replicates), as.character(cfg$min_timepoints),
        as.character(cfg$top_genes)
      ),
      stringsAsFactors = FALSE
    ), "Configured time-course metadata (explicit)"),
    "<h2>Assumptions and scope</h2>",
    "<ul>",
    "<li>Time values are finite numbers on the explicit declared unit; no implicit unit conversion or equal-spacing assumption.</li>",
    "<li>Trend model: linear on actual numeric time values or natural cubic spline; irregular schedules are respected.</li>",
    "<li>Repeated observations: subject fixed effects only (no random/mixed models); within-subject hypothesis requires repeated subjects and is reported not_applicable otherwise.</li>",
    "<li>Records with missing/invalid time, duplicate sample, duplicate subject x timepoint, missing group/subject/covariate or out-of-order timepoint are excluded explicitly; no imputation.</li>",
    "<li>Sparse and requested-missing timepoints/cells are flagged and shown with n=0 and NA statistics; they are never interpolated.</li>",
    "<li>Gene tests are OLS models on log2(CPM+1): partial t (1 df) or partial F (&gt;1 df) tests, BH FDR with the configured scope (per_hypothesis or global across all hypotheses); constant/non-estimable genes keep explicit statuses and NA p-values.</li>",
    "<li>Sensitivity diagnostics (residual df, sample size, timepoint coverage, sparse/missing cells) are reported in time_course_sensitivity.tsv; warning rows mean p-values/FDR are exploratory decision support, not confirmatory inference.</li>",
    "<li>Trajectory medians/means are descriptive without p-values; uncertainty is t-based SE/CI at the configured level (n &gt;= 2).</li>",
    "</ul>",
    "<h2>Metadata and schedule summary</h2>",
    tc_html_table(data.frame(
      metric = c(
        "rows in samples table", "base-valid records", "model-valid records",
        "observed timepoints", "ordered timepoints", "missing timepoints",
        "sparse timepoints", "subjects", "repeated subjects", "groups",
        "validation/schedule issues", "issues by code"
      ),
      value = c(
        summary$n_rows, summary$n_base_valid, summary$n_model_valid,
        summary$n_observed_timepoints, summary$n_ordered_timepoints,
        summary$n_missing_timepoints, summary$n_sparse_timepoints,
        summary$n_subjects, summary$n_repeated_subjects, summary$n_groups,
        summary$n_issues,
        if (length(summary$issues_by_code)) paste(names(summary$issues_by_code), unlist(summary$issues_by_code, use.names = FALSE), sep = "=", collapse = "; ") else "none"
      ),
      stringsAsFactors = FALSE
    ), "Metadata validation summary"),
    "<h2>Ordered timepoints and sparse/missing flags</h2>",
    tc_html_table(timepoints, "time_course_timepoints.tsv (requested missing and sparse timepoints are flagged)", max_rows = 200L),
    "<h2>Validation and schedule issues</h2>",
    tc_html_table(issues, "time_course_issues.tsv (record errors exclude records; schedule warnings flag sparse/missing timepoints)", max_rows = 100L),
    "<h2>Supported hypotheses and design estimability</h2>",
    "<p>Hypotheses: <code>time_effect</code> (overall trend/spline), <code>group_by_time</code> (group-specific trend differences vs explicit reference), <code>within_subject_time_effect</code> (time trend with subject fixed effects), <code>timepoint_contrasts</code> (later timepoints vs first ordered observed timepoint). Non-applicable or non-estimable designs are explicit statuses without silent fallback.</p>",
    tc_html_table(design, "time_course_design.tsv (model formulas, rank, residual df, contrasts and statuses)", max_rows = 100L),
    "<h2>Gene-level hypothesis tests</h2>",
    sprintf("<p>Expression scale: <code>%s</code>. Tested rows with status ok: %d. Significant by BH FDR &le; %s: %d. Full table: <code>time_course_genes.tsv</code> (constant/skipped genes have explicit status and NA p-values). Multiplicity uses BH FDR %s.</p>",
            tc_html_escape(TC_EXPRESSION_SCALE),
            sum(genes$status == "ok"), tc_html_escape(as.character(cfg$padj_threshold)),
            sum(genes$significant %in% TRUE),
            if (identical(cfg$padj_scope, "global")) "across all hypotheses pooled (global)" else "within each hypothesis family"),
    tc_html_table(top_table, "Top gene results per hypothesis (decision support only; full TSV is not truncated)", max_rows = 100L),
    "<h2>Trajectories with uncertainty (top genes)</h2>",
    sprintf("<p>Showing up to top_genes=%d gene(s) selected by smallest BH-adjusted p-value (or first trajectory genes if no inferential results). Points show group mean; bars/band show t-based CI at level %s; hollow points mark sparse cells; dashed vertical lines mark requested missing timepoints. Descriptive means/medians carry no p-values.</p>",
            cfg$top_genes, tc_html_escape(as.character(cfg$ci_level))),
    if (length(svgs)) paste0("<div>", paste0("<div class='traj'>", svgs, "</div>", collapse = "\n"), "</div>") else "<p><em>No trajectories available.</em></p>",
    "<h2>Sensitivity diagnostics (small/sparse designs)</h2>",
    if (is.data.frame(sensitivity) && nrow(sensitivity)) {
      tc_html_table(sensitivity, "time_course_sensitivity.tsv (warning rows mark exploratory-only inference)", max_rows = 100L)
    } else {
      "<p><em>No sensitivity diagnostics available.</em></p>"
    },
    "<h2>Methods, assumptions and diagnostics</h2>",
    tc_html_table(methods_df, "time_course_methods.tsv", max_rows = 100L),
    "<h2>Files</h2>",
    sprintf("<p>%s</p>", paste0("<code>", tc_html_escape(files_list), "</code>", collapse = ", ")),
    "</body></html>"
  )
  paste(lines, collapse = "\n")
}

# ---------------------------------------------------------------------------
# TSV output helpers
# ---------------------------------------------------------------------------
tc_clean_df <- function(df) {
  if (!is.data.frame(df)) return(df)
  if (!nrow(df)) return(df)
  for (nm in colnames(df)) {
    if (is.character(df[[nm]]) || is.factor(df[[nm]])) {
      v <- as.character(df[[nm]])
      v[is.na(v)] <- ""
      v <- gsub("[\t\r\n]+", " ", v)
      df[[nm]] <- v
    }
  }
  df
}

tc_write_tsv <- function(df, path) {
  df <- tc_clean_df(df)
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA")
  invisible(path)
}
