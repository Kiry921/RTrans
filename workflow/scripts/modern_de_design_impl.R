# Stage 1 (modern_de_design): model design, sample table, validated raw
# counts, CPM matrix and annotation loading.  Owns cpm_matrix.tsv and the
# design stage state/manifest (issue #9).

modern_de_spec_text <- function(x) design_spec_text(x)

modern_de_bt <- function(x) design_backtick(x)

modern_de_rewrite_formula_expr <- function(expr, map) {
  design_rewrite_formula_expr(expr, map)
}

modern_de_design_stage <- function(ctx) {
  root <- ctx$root
  args <- ctx$args
  results_abs <- ctx$results_abs
  species <- ctx$species
  model <- ctx$model
  slug <- ctx$slug
  samples_abs <- ctx$samples_abs
  model_spec <- ctx$model_spec
  paired_cfg <- ctx$paired
  if (is.null(paired_cfg)) paired_cfg <- paired_config_normalize(list())
  org <- ctx$org
  if (is.null(org)) stop("modern_de design stage requires an organism profile")
  out_dir <- ctx$out_dir
  state_out_dir <- if (!is.null(ctx$canonical_out_dir)) ctx$canonical_out_dir else out_dir
  features <- ctx$features

  modern_de_require_stage_packages("data.table", "design")
  suppressPackageStartupMessages(library(data.table))

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
  produced <- character()

  log_msg("modern_de", sprintf("Model '%s' (slug=%s), organism=%s, features: %s",
                               model, slug, org$code, paste(features, collapse = ", ")))

  # ---- inputs: samples, model design, raw counts, CPMs ----------------------
  samples <- read.delim(samples_abs, check.names = FALSE, stringsAsFactors = FALSE)
  if (!("Sample names" %in% colnames(samples))) stop("Sample table has no 'Sample names' column: ", samples_abs)
  sample_ids <- trimws(as.character(samples[["Sample names"]]))
  if (anyNA(sample_ids) || any(!nzchar(sample_ids))) stop("Sample table contains empty sample names")
  if (anyDuplicated(sample_ids)) {
    stop("Duplicate sample names in sample table: ",
         paste(head(unique(sample_ids[duplicated(sample_ids)]), 5), collapse = ", "))
  }
  rownames(samples) <- sample_ids

  # Paired/repeated-measures metadata (issue #22): validate subject IDs early
  # (missing/invalid subject IDs fail explicitly, no silent dropping) and read
  # the optional condition/time column used for pair completeness diagnostics.
  paired_values_all <- paired_extract_sample_values(
    samples, sample_ids, paired_cfg,
    error_on_missing_subject = TRUE,
    error_on_missing_condition = FALSE
  )

  # Model definition: optional explicit formula / coefficient / contrast /
  # reference_levels from config$models[] (passed as --model-spec-b64); otherwise
  # derive the design formula from the model name as before (single predictor or
  # "A + B" for multi-predictor legacy models).
  formula_explicit <- modern_de_spec_text(model_spec$formula)
  coef_explicit <- modern_de_spec_text(model_spec$coefficient)
  correlation_cfg <- modern_de_correlation_normalize(
    model_spec$correlation, model = model, root = root
  )
  correlation_enabled <- is.list(correlation_cfg) && isTRUE(correlation_cfg$enabled)
  model_paired_flag <- model_spec$paired
  if (!is.null(model_paired_flag)) {
    if (is.list(model_paired_flag)) model_paired_flag <- unlist(model_paired_flag, use.names = FALSE)
    if (!is.logical(model_paired_flag) || length(model_paired_flag) != 1L || is.na(model_paired_flag)) {
      stop("Model '", model, "': `paired` must be true, false or null")
    }
  }
  if (isTRUE(model_paired_flag) && !isTRUE(paired_cfg$active)) {
    stop("Model '", model, "': `paired: true` requires top-level `paired.subject_column` configuration")
  }
  contrast_spec <- design_normalize_contrast(model_spec$contrast)
  contrast_raw <- if (identical(contrast_spec$status, "absent")) NULL else model_spec$contrast
  if (identical(contrast_spec$status, "invalid") &&
      identical(contrast_spec$detail, "invalid_shape")) {
    stop("Model '", model, "': invalid `contrast` specification; expected {factor, numerator, denominator} or a 3-item list")
  }
  if (!is.null(coef_explicit) && !is.null(contrast_raw)) {
    stop("Model '", model, "': specify either `coefficient` or `contrast`, not both")
  }
  ref_levels_raw <- model_spec$reference_levels
  if (is.null(ref_levels_raw)) ref_levels_raw <- list()
  if (length(ref_levels_raw) > 0) {
    if (!is.list(ref_levels_raw) || is.null(names(ref_levels_raw)) || any(!nzchar(names(ref_levels_raw)))) {
      stop("Model '", model, "': `reference_levels` must be a mapping predictor -> reference level")
    }
    ref_levels <- lapply(ref_levels_raw, function(x) as.character(x)[1])
    names(ref_levels) <- names(ref_levels_raw)
  } else {
    ref_levels <- list()
  }

  formula_input <- NULL
  if (!is.null(formula_explicit)) {
    formula_info <- design_parse_formula(formula_explicit)
    if (!isTRUE(formula_info$ok)) {
      if (identical(formula_info$error, "invalid_formula_syntax")) {
        stop("Invalid formula for model '", model, "': ", formula_info$message)
      }
      if (identical(formula_info$error, "formula_has_response")) {
        stop("Model '", model, "': formula must not contain a response variable (use e.g. '~ treatment + age')")
      }
      stop("Model '", model, "': formula must reference explicit predictor columns")
    }
    formula_input <- formula_info$formula_input
    predictors <- formula_info$predictors
    formula_source <- "config"
    design_formula_display <- formula_info$fstr
  } else {
    derived <- design_derived_predictors(model)
    predictors <- derived$predictors
    if (!length(predictors)) stop("Model '", model, "' has no predictors")
    formula_source <- "derived"
    design_formula_display <- derived$formula
  }
  if (!length(predictors)) stop("Model '", model, "' has no predictors")

  # Paired/repeated-measures resolution: subject IDs are an explicit fixed
  # effect.  Explicit formulas must include the subject column when paired is
  # requested; derived formulas get the subject fixed effect prepended unless
  # the model explicitly opts out with `paired: false`.  No silent omission.
  paired_res <- design_resolve_paired(
    formula_explicit, model_paired_flag, predictors, paired_cfg
  )
  if (!isTRUE(paired_res$ok)) {
    if (identical(paired_res$error, "paired_true_requires_subject_in_formula")) {
      stop("Model '", model, "': `paired: true` requires subject_column '",
           paired_cfg$subject_column, "' in the design formula")
    }
    if (identical(paired_res$error, "paired_false_conflicts_subject_in_formula")) {
      stop("Model '", model, "': `paired: false` conflicts with a formula containing subject_column '",
           paired_cfg$subject_column, "'")
    }
    if (identical(paired_res$error, "paired_false_conflicts_subject_in_derived")) {
      stop("Model '", model, "': `paired: false` conflicts with subject_column '",
           paired_cfg$subject_column, "' in the derived predictors")
    }
    stop("Model '", model, "': `paired: true` requires top-level `paired.subject_column` configuration")
  }
  if (isTRUE(paired_res$changed)) {
    predictors <- paired_res$predictors
    design_formula_display <- paired_res$formula
    formula_source <- paired_res$formula_source
  }
  paired_model <- isTRUE(paired_res$paired_model)
  paired_subject_omitted <- isTRUE(paired_res$subject_omitted)
  paired_subject_column <- if (isTRUE(paired_model)) paired_cfg$subject_column else ""
  if (length(predictors) && paired_cfg$active && !paired_model && isTRUE(paired_subject_omitted)) {
    log_msg("modern_de", sprintf(
      "Model '%s' does not include paired subject_column '%s' (model treated as unpaired; set paired: false to silence/confirm)",
      model, paired_cfg$subject_column))
  }
  missing_preds <- setdiff(predictors, colnames(samples))
  if (length(missing_preds)) {
    stop("Predictor(s) not found in sample table: ", paste(missing_preds, collapse = ", "))
  }
  unknown_ref <- setdiff(names(ref_levels), predictors)
  if (length(unknown_ref)) {
    stop("Model '", model, "': reference_levels refers to predictor(s) not in the model: ",
         paste(unknown_ref, collapse = ", "))
  }

  # Model matrices / DESeq2 require syntactically valid column names.  Map raw
  # sample-table predictor names to safe names for modeling while keeping the
  # original names in the design summary / manifest.
  safe_predictors <- make.names(predictors, unique = TRUE)
  predictor_safe <- stats::setNames(safe_predictors, predictors)
  if (!is.null(formula_input)) {
    rhs <- modern_de_rewrite_formula_expr(formula_input[[length(formula_input)]], predictor_safe)
    design_formula <- eval(call("~", rhs))
  } else {
    design_formula <- as.formula(paste("~", paste(safe_predictors, collapse = " + ")))
  }

  contrast_factor <- contrast_num <- contrast_den <- NULL
  contrast_factor_safe <- NULL
  if (!is.null(contrast_raw)) {
    if (identical(contrast_spec$status, "invalid")) {
      stop("Model '", model, "': `contrast` must define factor, numerator and denominator")
    }
    contrast_factor <- contrast_spec$factor
    contrast_num <- contrast_spec$numerator
    contrast_den <- contrast_spec$denominator
    if (!(contrast_factor %in% predictors)) {
      stop("Model '", model, "': contrast factor '", contrast_factor, "' is not a model predictor")
    }
    if (identical(contrast_num, contrast_den)) {
      stop("Model '", model, "': contrast numerator and denominator must differ")
    }
    if (isTRUE(paired_model) && identical(contrast_factor, paired_subject_column)) {
      stop("Model '", model, "': contrast factor cannot be the paired subject_column '",
           paired_subject_column, "'; paired contrasts must target within-subject condition/time predictors")
    }
    tlabels <- attr(terms(design_formula), "term.labels")
    if (any(grepl(":", tlabels, fixed = TRUE))) {
      stop("Model '", model, "': explicit factor `contrast` is not supported with interaction terms; use `coefficient` or a main-effects formula")
    }
    contrast_factor_safe <- predictor_safe[[contrast_factor]]
  }

  cpm_file <- file.path(results_abs, "CPMs.tsv")
  legacy_cpm_available <- isTRUE(org$legacy) && file.exists(cpm_file)
  if (legacy_cpm_available) {
    header_line <- readLines(cpm_file, n = 1)
    cpm_header_fields <- trimws(gsub('^"|"$', "", strsplit(header_line, "\t", fixed = TRUE)[[1]]))
    if (anyNA(cpm_header_fields) || any(!nzchar(cpm_header_fields))) {
      stop("CPMs.tsv contains empty or NA sample IDs in header: ", cpm_file)
    }
    dup_cpm_samples <- unique(cpm_header_fields[duplicated(cpm_header_fields)])
    if (length(dup_cpm_samples)) {
      stop("Duplicate/ambiguous sample IDs in CPMs.tsv: ", paste(dup_cpm_samples, collapse = ", "))
    }
    sample_candidates <- cpm_header_fields
    missing_samples <- setdiff(sample_candidates, rownames(samples))
    if (length(missing_samples)) {
      stop("Samples from CPMs.tsv not found in sample table: ", paste(head(missing_samples), collapse = ", "))
    }
  } else {
    sample_candidates <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  }

  meta <- samples[sample_candidates, predictors, drop = FALSE]
  for (cn in names(meta)) {
    v <- meta[[cn]]
    if (is.character(v)) {
      v <- trimws(v)
      v[v == ""] <- NA_character_
      meta[[cn]] <- v
    } else if (is.numeric(v) && any(!is.finite(v) & !is.na(v))) {
      stop("Predictor '", cn, "' contains NaN/Inf values")
    }
  }
  keep <- complete.cases(meta)
  if (sum(keep) < 2) stop("Not enough samples with complete predictor values")
  meta <- meta[keep, , drop = FALSE]
  log_msg("modern_de", sprintf("Samples used: %d (dropped %d with NA predictors)", nrow(meta), sum(!keep)))

  # Coerce predictor types and validate the design before fitting any model.
  # Factor predictors use alphabetical levels by default (or the reference level
  # configured in `reference_levels`); numeric predictors (incl. 0/1) are scaled
  # by range (like legacy Normalize.predictors) so coefficients correspond to
  # the full observed range.
  factor_preds <- intersect(unique(c(names(ref_levels), contrast_factor,
                                     if (isTRUE(paired_model)) paired_subject_column)), predictors)
  meta2 <- as.data.frame(meta, check.names = FALSE)
  colnames(meta2) <- safe_predictors
  predictor_info <- list()
  for (i in seq_along(predictors)) {
    p <- predictors[i]
    sp <- safe_predictors[i]
    v <- meta[[p]]
    if (p %in% factor_preds) {
      ch <- trimws(as.character(v))
      vals <- sort(unique(ch[!is.na(ch)]))
      if (length(vals) < 2L) {
        stop("Predictor '", p, "' is constant (levels: ", paste(vals, collapse = ", "), "); design is not estimable")
      }
      ref <- if (p %in% names(ref_levels)) ref_levels[[p]] else NULL
      if (!is.null(ref) && !(ref %in% vals)) {
        stop("Reference level '", ref, "' for predictor '", p, "' not found among observed levels: ",
             paste(vals, collapse = ", "))
      }
      lv <- if (!is.null(ref)) c(ref, setdiff(vals, ref)) else vals
      meta2[[sp]] <- factor(ch, levels = lv)
      predictor_info[[p]] <- list(
        type = "factor", levels = as.list(lv),
        reference = if (is.null(ref)) lv[1] else ref,
        role = if (isTRUE(paired_model) && identical(p, paired_subject_column)) "subject_fixed_effect" else "predictor"
      )
    } else if (is.character(v) || is.factor(v)) {
      ch <- trimws(as.character(v))
      vals <- sort(unique(ch[!is.na(ch)]))
      if (length(vals) < 2L) {
        stop("Predictor '", p, "' is constant (levels: ", paste(vals, collapse = ", "), "); design is not estimable")
      }
      meta2[[sp]] <- factor(ch, levels = vals)
      predictor_info[[p]] <- list(type = "factor", levels = as.list(vals), reference = vals[1])
    } else {
      num <- as.numeric(v)
      if (any(!is.finite(num))) stop("Predictor '", p, "' contains non-finite values")
      u <- unique(num)
      if (length(u) < 2L) {
        stop("Predictor '", p, "' is constant (", u[1], "); design is not estimable")
      }
      rng <- diff(range(num))
      meta2[[sp]] <- if (is.finite(rng) && rng > 0) num / rng else num
      predictor_info[[p]] <- list(type = "numeric", range = as.list(range(num)))
    }
  }
  design_formula_str <- design_formula_display
  design_formula_used <- paste(deparse(design_formula, width.cutoff = 500L), collapse = "")
  design <- model.matrix(design_formula, data = meta2)
  if (anyNA(design)) stop("Design matrix contains missing values for model '", model, "'")
  if (!("(Intercept)" %in% colnames(design))) {
    stop("Model '", model, "': formula must include an intercept (e.g. '~ treatment + age')")
  }
  design_info <- design_matrix_info(design)
  design_rank <- design_info$design_rank
  if (isTRUE(design_info$rank_deficient)) {
    extra_msg <- if (isTRUE(paired_model)) {
      sprintf(paste0(" Paired design with subject_column '%s': subject fixed effects are aliased with ",
                     "other predictors (check subject x condition/group confounding, missing pairs or ",
                     "duplicate metadata)."),
              paired_subject_column)
    } else {
      " Check for constant/collinear/aliased predictors."
    }
    stop(sprintf("Design matrix is rank-deficient for model '%s' (rank %d < %d columns: %s).%s",
                 model, design_rank, design_info$design_columns, paste(colnames(design), collapse = ", "), extra_msg))
  }
  paired_scaling <- if (isTRUE(paired_model)) {
    subject_values <- unique(as.character(meta2[[predictor_safe[[paired_subject_column]]]]))
    paired_design_scaling(design, length(subject_values))
  } else {
    NULL
  }
  if (isTRUE(paired_scaling$large_design)) {
    log_msg("modern_de", sprintf("Warning: %s", paired_scaling$message))
  }
  non_int_cols <- setdiff(colnames(design), "(Intercept)")

  if (isTRUE(paired_model) && nrow(meta2) < 3L) {
    stop("Model '", model, "': paired design with subject_column '", paired_subject_column,
         "' requires at least 3 complete samples; descriptive two-sample log2FC-only mode is not supported for paired models")
  }
  if (correlation_enabled && nrow(meta2) < correlation_cfg$min_n) {
    stop(sprintf(
      "Model '%s': correlation mode requires at least min_n=%d complete samples; got %d",
      model, correlation_cfg$min_n, nrow(meta2)))
  }
  two_sample_mode <- nrow(meta2) < 3L
  if (two_sample_mode) {
    if (nrow(meta2) != 2L) {
      stop("Not enough samples with complete predictor values (need >=3, or exactly 2 samples for log2FC-only mode)")
    }
    if (length(predictors) != 1L) {
      stop("Two-sample log2FC-only mode supports a single predictor; model '", model,
           "' has predictors: ", paste(predictors, collapse = ", "))
    }
    if (!is.null(contrast_raw) && !identical(contrast_factor, predictors[1])) {
      stop("Model '", model, "': contrast factor does not match the single predictor")
    }
    if (length(unique(as.character(meta2[[safe_predictors[1]]]))) != 2L) {
      stop("Two-sample log2FC-only mode requires exactly 2 distinct groups (1 sample each)")
    }
    log_msg("modern_de", "Only 2 samples (1 per group): descriptive log2FC-only mode (no p-values; DESeq2/limma skipped)")
  }

  # Resolve the tested effect explicitly.  A model with one non-intercept
  # coefficient is unambiguous; models with several coefficients must declare
  # `coefficient` or `contrast` in config so the tested effect is not chosen
  # implicitly (e.g. "last coefficient").
  contrast_info <- NULL
  contrast_vec <- NULL
  coef_col <- NULL
  effect_description <- NULL
  if (!is.null(contrast_raw)) {
    f <- contrast_factor; f_safe <- contrast_factor_safe; num <- contrast_num; den <- contrast_den
    cv_res <- design_contrast_vector(design, design_formula, meta2, f_safe, num, den)
    if (identical(cv_res$status, "not_factor")) {
      stop("Model '", model, "': predictor '", f, "' used in factor contrast must be categorical")
    }
    if (!isTRUE(cv_res$numerator_present)) {
      stop("Contrast numerator level '", num, "' not found in predictor '", f, "' levels: ",
           paste(cv_res$levels, collapse = ", "))
    }
    if (!isTRUE(cv_res$denominator_present)) {
      stop("Contrast denominator level '", den, "' not found in predictor '", f, "' levels: ",
           paste(cv_res$levels, collapse = ", "))
    }
    if (identical(cv_res$status, "align_failed")) {
      stop("Failed to align design columns when building contrast vector for model '", model, "'")
    }
    if (identical(cv_res$status, "na")) {
      stop("Failed to build contrast vector for model '", model, "'")
    }
    if (identical(cv_res$status, "zero")) {
      stop("Contrast '", num, "' vs '", den, "' for '", f, "' yields a zero contrast vector")
    }
    contrast_vec <- cv_res$vector
    contrast_info <- list(factor = f, numerator = num, denominator = den)
    effect_description <- sprintf("%s: %s vs %s", f, num, den)
  } else if (!is.null(coef_explicit)) {
    if (!(coef_explicit %in% non_int_cols)) {
      stop("Coefficient '", coef_explicit, "' not found in design matrix for model '", model,
           "'. Available non-intercept coefficients: ", paste(non_int_cols, collapse = ", "))
    }
    coef_col <- coef_explicit
    effect_description <- sprintf("coefficient '%s'", coef_col)
  } else {
    if (length(non_int_cols) != 1L) {
      stop(sprintf(paste0("Model '%s' has %d coefficients (%s); the tested effect is ambiguous. ",
                          "Specify `coefficient` or `contrast` explicitly in the model entry in config/config.yaml."),
                   model, length(non_int_cols), paste(non_int_cols, collapse = ", ")))
    }
    coef_col <- non_int_cols[1]
    effect_description <- sprintf("coefficient '%s'", coef_col)
  }

  # Subject fixed-effect coefficients are blocking/nuisance terms, not the
  # tested paired effect; reject them explicitly when the model is paired.
  subject_dummy_names <- character()
  if (isTRUE(paired_model)) {
    subj_safe <- predictor_safe[[paired_subject_column]]
    smm <- tryCatch(
      stats::model.matrix(stats::as.formula(paste("~", subj_safe)), data = meta2),
      error = function(e) NULL
    )
    if (!is.null(smm)) subject_dummy_names <- setdiff(colnames(smm), "(Intercept)")
    if (!is.null(coef_col) && coef_col %in% subject_dummy_names) {
      stop("Model '", model, "': coefficient '", coef_col,
           "' is a subject fixed-effect (blocking/nuisance) term; paired effects must target ",
           "within-subject condition/time predictors via `contrast` or a condition coefficient")
    }
  }
  effect_cv <- NULL
  if (!is.null(contrast_vec)) {
    effect_cv <- as.numeric(contrast_vec)
    names(effect_cv) <- names(contrast_vec)
  } else if (!is.null(coef_col)) {
    effect_cv <- design_coefficient_vector(design, coef_col)
  }
  effect_estimable <- TRUE
  if (!is.null(effect_cv)) {
    effect_estimable <- design_effect_estimable(design, effect_cv)
    if (!isTRUE(effect_estimable)) {
      stop("Tested effect (", effect_description, ") is not estimable in the design matrix for model '", model,
           "' (contrast/coefficient is not in the row space of the design matrix",
           if (isTRUE(paired_model)) paste0("; paired subject fixed effects with subject_column '", paired_subject_column, "'") else "",
           ")")
    }
  }
  log_msg("modern_de", sprintf("Design: %s | effect: %s%s", design_formula_str, effect_description,
                               if (isTRUE(paired_model)) " [paired: subject fixed effect]" else ""))

  use_samples <- rownames(meta2)

  # Opt-in correlation main-test mode (issue #88): validate the numeric
  # predictor or precomputed table schema early, record provenance/choices.
  correlation_state <- NULL
  if (correlation_enabled) {
    correlation_state <- correlation_cfg
    if (!is.null(correlation_cfg$precomputed)) {
      pc_path <- correlation_cfg$precomputed$path
      if (!grepl("^(/|[A-Za-z]:)", pc_path)) pc_path <- file.path(root, pc_path)
      pc_res <- modern_de_correlation_validate_precomputed(
        pc_path, method = correlation_cfg$method,
        sha256_pin = correlation_cfg$precomputed$sha256, root = root
      )
      correlation_state$precomputed$path_declared <- correlation_cfg$precomputed$path
      correlation_state$precomputed$resolved_path <- pc_res$info$path
      correlation_state$precomputed$source_hash <- pc_res$info$sha256
      correlation_state$precomputed$source_hash_algorithm <- pc_res$info$sha256_algorithm
      correlation_state$precomputed$info <- pc_res$info
      correlation_state$predictor_values <- NULL
      correlation_state$predictor_info <- list(
        status = "not_applicable",
        reason = "precomputed correlation table supplied; predictor is not used"
      )
      correlation_state$samples_predictor_complete <- as.list(use_samples)
      correlation_state$samples_predictor_missing <- list()
      log_msg("modern_de", sprintf(
        "Correlation mode (precomputed): method=%s, table=%s, genes=%d, sha256=%s",
        correlation_state$method, pc_res$info$path, pc_res$info$n_genes, pc_res$info$sha256))
    } else {
      pred_res <- modern_de_correlation_validate_predictor(
        samples, use_samples, correlation_cfg$predictor,
        correlation_cfg$method, correlation_cfg$log_pearson,
        correlation_cfg$min_n
      )
      correlation_state$predictor_values <- pred_res$values
      correlation_state$predictor_info <- pred_res$info
      correlation_state$samples_predictor_complete <- as.list(use_samples[!is.na(pred_res$values)])
      correlation_state$samples_predictor_missing <- as.list(use_samples[is.na(pred_res$values)])
      log_msg("modern_de", sprintf(
        "Correlation mode: method=%s (%s), predictor=%s, n_complete=%d, min_n=%d, log_pearson options=%s",
        correlation_state$method, correlation_state$method_key,
        correlation_state$predictor, length(correlation_state$samples_predictor_complete),
        correlation_state$min_n,
        if (correlation_state$log_pearson_options_applied) {
          sprintf("pseudo_count=%s,main_component_additive=%s,main_component_ratio=%s",
                  correlation_state$log_pearson$pseudo_count,
                  correlation_state$log_pearson$main_component_additive,
                  correlation_state$log_pearson$main_component_ratio)
        } else "not_applied"))
    }
    correlation_state$n_samples_model <- nrow(meta2)
    correlation_state$samples_model <- as.list(use_samples)
    correlation_state$interpretation_limits <- list(
      correlation_is_not_causation = TRUE,
      continuous_predictor_assumptions = paste0(
        "numeric predictor validated finite and non-constant; association may be ",
        "non-linear or driven by confounders/composition; no causal inference"),
      missing_value_policy = paste0(
        "listwise per gene: non-finite expression/predictor pairs dropped; ",
        "used n recorded; no imputation"),
      tie_handling = paste0(
        "Spearman uses average ranks via stats::cor.test (exact AS 89 p-value ",
        "when available, otherwise asymptotic t approximation; ties are not broken)"),
      fdr = paste0(
        "Benjamini-Hochberg across genes with finite p-values; genes with ",
        "insufficient n or constant expression get NA p_value/NA padj")
    )
  }

  # Paired/repeated-measures diagnostics for the samples actually used by this
  # model (complete predictor rows).  Recorded in the design state and manifests
  # so downstream stages/reports can audit missing pairs, duplicates and
  # subject confounding; diagnostics never silently alter samples.
  paired_diag <- list(
    summary = paired_empty_summary_df(),
    subjects = paired_empty_subjects_df(),
    confounding = paired_empty_confounding_df(),
    warnings = list(),
    condition_column = ""
  )
  if (isTRUE(paired_cfg$active)) {
    diag_cond_col <- paired_choose_condition_column(
      paired_cfg, predictors, paired_subject_column, contrast_factor
    )
    diag_cfg <- paired_cfg
    diag_cfg$condition_column <- diag_cond_col
    samples_used <- samples[use_samples, , drop = FALSE]
    meta_diag_cols <- setdiff(
      colnames(samples_used),
      c("Sample names", "File names", paired_cfg$subject_column)
    )
    metadata_diag <- samples_used[, meta_diag_cols, drop = FALSE]
    pv <- paired_extract_sample_values(
      samples_used, use_samples, diag_cfg,
      error_on_missing_subject = TRUE,
      error_on_missing_condition = FALSE
    )
    paired_diag <- paired_diagnose_values(
      use_samples,
      subject = pv$subject,
      condition = if (isTRUE(pv$has_condition)) pv$condition else NULL,
      condition_column = pv$condition_column,
      metadata = metadata_diag,
      paired_cfg = diag_cfg
    )
    for (w in paired_diag$warnings) {
      log_msg("modern_de", sprintf("Paired diagnostic [%s/%s] %s: %s", w$severity, w$code, w$target, w$message))
    }
  }
  diag_summary_row <- if (nrow(paired_diag$summary)) paired_diag$summary[1, , drop = FALSE] else NULL
  paired_info <- list(
    configured = isTRUE(paired_cfg$active),
    subject_column = if (isTRUE(paired_cfg$active)) paired_cfg$subject_column else "",
    condition_column = if (isTRUE(paired_cfg$active)) as.character(paired_diag$condition_column) else "",
    requested_design = if (isTRUE(paired_cfg$active)) paired_cfg$design else "",
    observed_design = if (!is.null(diag_summary_row)) as.character(diag_summary_row$observed_design) else "",
    subject_effect = if (isTRUE(paired_model)) paired_cfg$subject_effect else "",
    subject_effect_supported = list("fixed"),
    supported_designs = list("paired", "repeated_measures"),
    paired_model = isTRUE(paired_model),
    subject_included = isTRUE(paired_model),
    subject_omitted = isTRUE(paired_subject_omitted),
    effect_estimable = isTRUE(effect_estimable),
    large_fixed_effect_design = isTRUE(paired_scaling$large_design),
    design_columns = if (!is.null(paired_scaling)) as.integer(paired_scaling$design_columns) else NA_integer_,
    design_matrix_bytes = if (!is.null(paired_scaling)) as.numeric(paired_scaling$design_bytes) else NA_real_,
    design_scaling_warning = if (isTRUE(paired_scaling$large_design)) paired_scaling$message else "",
    two_sample_supported = FALSE,
    status = if (!is.null(diag_summary_row)) {
      as.character(diag_summary_row$status)
    } else if (isTRUE(paired_cfg$active)) "not_assessed" else "not_configured",
    n_subjects = if (!is.null(diag_summary_row)) as.integer(diag_summary_row$n_subjects) else NA_integer_,
    n_conditions = if (!is.null(diag_summary_row)) as.integer(diag_summary_row$n_conditions) else NA_integer_,
    n_missing_pair_cells = if (!is.null(diag_summary_row)) as.integer(diag_summary_row$n_missing_pair_cells) else NA_integer_,
    n_subjects_missing_pair = if (!is.null(diag_summary_row)) as.integer(diag_summary_row$n_subjects_missing_pair) else NA_integer_,
    n_duplicate_cells = if (!is.null(diag_summary_row)) as.integer(diag_summary_row$n_duplicate_cells) else NA_integer_,
    n_duplicate_samples = if (!is.null(diag_summary_row)) as.integer(diag_summary_row$n_duplicate_samples) else NA_integer_,
    complete_paired = if (!is.null(diag_summary_row)) isTRUE(diag_summary_row$complete_paired) else FALSE,
    balanced = if (!is.null(diag_summary_row)) isTRUE(diag_summary_row$balanced) else FALSE,
    repeated_measures = if (!is.null(diag_summary_row)) isTRUE(diag_summary_row$repeated_measures) else FALSE,
    complete_repeated_measures = if (!is.null(diag_summary_row)) isTRUE(diag_summary_row$complete_repeated_measures) else FALSE,
    subject_condition_confounded = if (!is.null(diag_summary_row)) isTRUE(diag_summary_row$subject_condition_confounded) else FALSE,
    subject_condition_confounding_status = if (!is.null(diag_summary_row)) as.character(diag_summary_row$subject_condition_confounding_status) else "",
    design_matches_requested = if (!is.null(diag_summary_row)) isTRUE(diag_summary_row$design_matches_requested) else TRUE,
    issues = if (!is.null(diag_summary_row)) as.character(diag_summary_row$issues) else "",
    notes = if (!is.null(diag_summary_row)) as.character(diag_summary_row$notes) else "",
    diagnostic_warnings = lapply(paired_diag$warnings, function(w) {
      list(code = w$code, severity = w$severity, target = w$target,
           metric = w$metric, value = w$value, threshold = w$threshold,
           message = w$message)
    })
  )
  counts_cfg <- args[["counts-dir"]]
  counts_suffix <- args[["counts-suffix"]]
  counts_table <- args[["counts-table"]]
  merge_sep <- normalize_merge_separator(args[["merge-separator"]], default = ",")
  fractional_policy <- normalize_fractional_policy(args[["fractional-policy"]])
  counts_cache_mode <- resolve_counts_cache_mode(args, default = "auto")
  counts_cache_auto_max_bytes <- resolve_counts_cache_auto_max_bytes(args)

  read_counts_full <- function(samples_keep) {
    read_counts_validated_cached(
      samples_keep, root,
      counts_dir = counts_cfg,
      counts_suffix = counts_suffix,
      counts_table = counts_table,
      merge_sep = merge_sep,
      fractional_policy = fractional_policy,
      context = "modern_de",
      cache_mode = counts_cache_mode,
      auto_max_bytes = counts_cache_auto_max_bytes
    )
  }

  counts_full <- read_counts_full(use_samples)
  counts_cache <- attr(counts_full, "counts_cache")
  if (is.null(counts_cache)) {
    counts_cache <- list(status = "disabled", mode = counts_cache_mode, enabled = FALSE)
  }
  log_msg("modern_de", sprintf("Counts cache: %s", counts_cache_log_line(counts_cache)))
  counts_validation <- attr(counts_full, "counts_validation")
  if (is.null(counts_validation)) {
    counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L,
                                                       action = "none", examples = list()))
  }
  counts_validation$merge_separator <- merge_sep
  counts_validation$merge_precedence <- "direct_file_over_merged_parts"
  fc <- counts_validation$fractional_counts
  if (!is.null(fc) && isTRUE(as.integer(fc$n_affected) > 0L)) {
    log_msg("modern_de", sprintf("Fractional counts: policy=%s, affected=%d of %d values (rounded/recorded)",
                                 fc$policy, fc$n_affected, fc$n_values))
  }
  log_msg("modern_de", sprintf("Counts matrix validated: %d genes x %d samples (no NA/zero-filled values; merge_separator=%s)",
                               nrow(counts_full), ncol(counts_full),
                               if (nzchar(merge_sep)) paste0("'", merge_sep, "'") else "disabled"))
  cpm_mat <- NULL
  legacy_cpm_alignment <- NULL
  if (legacy_cpm_available) {
    dt <- data.table::fread(cpm_file, sep = "\t", header = FALSE, skip = 1, data.table = FALSE,
                            check.names = FALSE, showProgress = FALSE)
    if (ncol(dt) == length(cpm_header_fields) + 1L) {
      genes_cpm <- as.character(dt[[1]])
      cpm_mat <- as.matrix(dt[, -1, drop = FALSE])
      cpm_cols <- cpm_header_fields
    } else if (ncol(dt) == length(cpm_header_fields)) {
      genes_cpm <- as.character(dt[[1]])
      cpm_mat <- as.matrix(dt[, -1, drop = FALSE])
      cpm_cols <- cpm_header_fields[-1]
    } else {
      stop(sprintf("Unexpected CPMs.tsv layout: %d columns vs %d header fields",
                   ncol(dt), length(cpm_header_fields)))
    }
    rownames(cpm_mat) <- genes_cpm
    colnames(cpm_mat) <- cpm_cols
    storage.mode(cpm_mat) <- "double"
    aligned <- align_legacy_cpm(cpm_mat, counts_full, use_samples, cpm_file = cpm_file)
    cpm_mat <- aligned$cpm_mat
    counts_mat <- aligned$counts_mat
    legacy_cpm_alignment <- aligned$alignment
    log_msg("modern_de", sprintf(
      "Using legacy Prepare CPMs.tsv (%d genes) for %s; extra raw genes filtered: %d%s",
      nrow(cpm_mat), org$code, legacy_cpm_alignment$n_extra_raw_genes_filtered,
      if (legacy_cpm_alignment$n_extra_raw_genes_filtered > 0)
        paste0(" (e.g. ", paste(unlist(legacy_cpm_alignment$extra_raw_genes_examples[1:min(5, length(legacy_cpm_alignment$extra_raw_genes_examples))]), collapse = ", "), ")")
      else ""))
  } else {
    # Organism-independent path: filter genes and compute CPMs from raw counts.
    keep_genes <- rep(TRUE, nrow(counts_full))
    if (two_sample_mode) {
      keep_genes <- rowSums(counts_full) >= 10
    } else if (requireNamespace("edgeR", quietly = TRUE)) {
      keep_genes <- tryCatch(edgeR::filterByExpr(counts_full, design = design),
                             error = function(e) NULL)
      if (is.null(keep_genes) || !is.logical(keep_genes) || length(keep_genes) != nrow(counts_full)) {
        keep_genes <- rep(TRUE, nrow(counts_full))
      }
    }
    if (!any(keep_genes)) keep_genes <- rowSums(counts_full) > 0
    counts_work <- counts_full[keep_genes, , drop = FALSE]
    if (requireNamespace("edgeR", quietly = TRUE)) {
      cpm_mat <- edgeR::cpm(counts_work, log = FALSE)
    } else {
      lib <- pmax(colSums(counts_work), 1)
      cpm_mat <- sweep(counts_work, 2, lib, "/") * 1e6
    }
    counts_mat <- counts_work
    cpm_out <- data.frame(gene_id = rownames(cpm_mat), as.data.frame(cpm_mat, check.names = FALSE),
                          check.names = FALSE)
    data.table::fwrite(cpm_out, file.path(out_dir, "cpm_matrix.tsv"), sep = "\t")
    produced <- c(produced, "cpm_matrix.tsv")
    log_msg("modern_de", sprintf("Computed CPM matrix from raw counts for %s: %d genes x %d samples (filterByExpr)",
                                 org$code, nrow(cpm_mat), ncol(cpm_mat)))
  }

  # Drop genes with zero counts across used samples for count-based methods
  nz <- rowSums(counts_mat) > 0
  log_msg("modern_de", sprintf("Raw counts matrix: %d genes x %d samples (%d zero genes dropped)",
                               nrow(counts_mat), ncol(counts_mat), sum(!nz)))
  counts_nz <- counts_mat[nz, , drop = FALSE]

  # Annotation for output tables (loaded once and passed through stage states).
  # In miRNA mode the cache is built only from a configured miRBase-style/custom
  # table; missing annotation is explicit (never a biomaRt/legacy fallback).
  input_mode_ctx <- ctx$input_mode
  if (is.null(input_mode_ctx) || !is.list(input_mode_ctx)) {
    input_mode_ctx <- list(mode = "mrna")
  }
  ann <- tryCatch(load_modern_annotation(root, org), error = function(e) {
    warning("Annotation table unavailable: ", conditionMessage(e))
    NULL
  })
  annotation_status <- if (!is.null(ann) && is.data.frame(ann) && nrow(ann) > 0) {
    "available"
  } else if (identical(as.character(input_mode_ctx$mode)[1], "mirna")) {
    "unavailable_in_mirna_mode_no_mirna_annotation"
  } else {
    "unavailable"
  }

  counts_source <- if (!is.null(counts_table) && nzchar(counts_table) && counts_table != "null") {
    counts_table
  } else if (legacy_cpm_available) {
    "legacy Prepare CPMs.tsv + raw counts"
  } else if (is.null(counts_cfg)) "counts_data" else counts_cfg

  analysis_method <- if (correlation_enabled) {
    correlation_cfg$method_key
  } else if (two_sample_mode) {
    "two_sample_log2fc_only"
  } else {
    "deseq2/limma"
  }
  design_state <- list(
    stage = "design",
    model = model,
    slug = slug,
    analysis_method = analysis_method,
    correlation = correlation_state,
    species = species,
    org = org,
    root = root,
    results_abs = results_abs,
    out_dir = state_out_dir,
    samples_abs = samples_abs,
    meta = meta,
    meta2 = meta2,
    samples = samples,
    sample_ids = sample_ids,
    predictors = predictors,
    safe_predictors = safe_predictors,
    predictor_safe = predictor_safe,
    predictor_info = predictor_info,
    design_formula = design_formula,
    design_formula_str = design_formula_str,
    design_formula_used = design_formula_used,
    design = design,
    formula_source = formula_source,
    ref_levels = ref_levels,
    contrast_info = contrast_info,
    contrast_vec = contrast_vec,
    contrast_factor_safe = contrast_factor_safe,
    coef_col = coef_col,
    effect_description = effect_description,
    effect_estimable = effect_estimable,
    paired_info = paired_info,
    design_scaling = paired_scaling,
    two_sample_mode = two_sample_mode,
    counts_mat = counts_mat,
    counts_nz = counts_nz,
    counts_full = counts_full,
    cpm_mat = cpm_mat,
    cpm_file = cpm_file,
    legacy_cpm_available = legacy_cpm_available,
    legacy_cpm_alignment = legacy_cpm_alignment,
    counts_validation = counts_validation,
    counts_cache = counts_cache,
    counts_cfg = counts_cfg,
    counts_suffix = counts_suffix,
    counts_table = counts_table,
    merge_sep = merge_sep,
    fractional_policy = fractional_policy,
    ann = ann,
    input_mode = input_mode_ctx,
    annotation_status = annotation_status,
    n_genes_input = nrow(counts_mat),
    n_genes_tested = nrow(counts_nz),
    counts_source = counts_source,
    produced = produced,
    status = "ok"
  )

  modern_de_save_state(ctx$state_dir, "design", design_state)
  design_extra <- list(
    organism = org$code,
    organism_name = if (is.null(org$name)) "" else as.character(org$name),
    method = analysis_method,
    n_samples_used = nrow(meta2),
    design_formula = design_formula_str,
    design_formula_used = design_formula_used,
    design_columns = as.list(colnames(design)),
    formula_source = formula_source,
    predictors = as.list(predictors),
    predictor_map = as.list(predictor_safe),
    predictor_info = predictor_info,
    reference_levels = if (length(ref_levels)) as.list(ref_levels) else list(),
    coefficient = if (!is.null(coef_col)) coef_col else NA_character_,
    limma_effect = if (!is.null(contrast_info)) {
      paste0(contrast_info$factor, ":", contrast_info$numerator, "_vs_", contrast_info$denominator)
    } else coef_col,
    contrast = if (!is.null(contrast_info)) contrast_info else NA_character_,
    effect_description = effect_description,
    effect_estimable = isTRUE(effect_estimable),
    paired = paired_info,
    design_scaling = paired_scaling,
    counts_validation = counts_validation,
    counts_cache = counts_cache,
    legacy_cpm_alignment = if (!is.null(legacy_cpm_alignment)) legacy_cpm_alignment else NA_character_,
    counts_source = counts_source,
    input_mode = input_mode_ctx,
    annotation_status = annotation_status,
    feature_label = if (identical(as.character(input_mode_ctx$mode)[1], "mirna")) "gene -> miRNA" else "gene",
    n_genes_input = nrow(counts_mat),
    n_genes_tested = nrow(counts_nz)
  )
  if (correlation_enabled) {
    design_extra$analysis_mode <- "correlation"
    design_extra$correlation <- modern_de_correlation_manifest_block(correlation_state)
  }
  modern_de_write_stage_manifest(
    out_dir, "design", model, slug,
    files = produced,
    status = "ok",
    extra = design_extra
  )
  design_state
}
