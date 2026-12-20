#!/usr/bin/env Rscript
# Unit tests for the canonical design specification module (issue #30):
# formula/contrast/paired normalization, design-matrix rank diagnostics and
# effect estimability used by QC, modern_de, time_course and common.R.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_design_spec.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
design_spec_path <- file.path(root, "workflow", "scripts", "design_spec.R")
stopifnot(file.exists(design_spec_path))
if (!exists("design_matrix_info", mode = "function")) {
  source(design_spec_path, local = FALSE)
}
if (!exists("paired_config_normalize", mode = "function")) {
  source(file.path(root, "workflow", "scripts", "common.R"), local = FALSE)
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

assert_equal <- function(actual, expected, msg) {
  if (!isTRUE(all.equal(actual, expected, check.attributes = TRUE))) {
    stop(sprintf("ASSERTION FAILED: %s (actual=%s, expected=%s)", msg,
                 paste(utils::capture.output(str(actual)), collapse = " "),
                 paste(utils::capture.output(str(expected)), collapse = " ")),
         call. = FALSE)
  }
}

# ---- text / formula helpers --------------------------------------------------
assert_true(is.null(design_spec_text(NULL)), "design_spec_text(NULL) is NULL")
assert_true(is.null(design_spec_text("")), "design_spec_text('') is NULL")
assert_true(is.null(design_spec_text("   ")), "design_spec_text whitespace is NULL")
assert_true(is.null(design_spec_text(character(0))), "design_spec_text(character(0)) is NULL")
assert_equal(design_spec_text("  ~ Condition  "), "~ Condition", "design_spec_text trims")

assert_equal(design_backtick("a b"), "`a b`", "design_backtick wraps non-syntactic names")
assert_equal(design_formula_display(c("Condition", "Age")), "~ Condition + Age",
             "derived display formula joins predictors")
assert_equal(design_formula_display(c("group name", "Age")), "~ `group name` + Age",
             "derived display formula backticks non-syntactic predictors")

f <- stats::as.formula("~ log(Age) + Condition * Batch")
rhs <- design_rewrite_formula_expr(f[[length(f)]],
  c(Age = "Age_safe", Condition = "Condition_safe", Batch = "Batch_safe"))
f2 <- eval(call("~", rhs))
assert_equal(sort(all.vars(f2)), sort(c("Age_safe", "Condition_safe", "Batch_safe")),
             "formula symbol rewrite maps nested variables")

# ---- contrast normalization --------------------------------------------------
for (raw in list(NULL, list(), character(0), "", "   ")) {
  res <- design_normalize_contrast(raw)
  assert_equal(res$status, "absent", "blank/empty contrast is absent")
  assert_true(is.null(res$factor), "absent contrast has NULL factor")
}
res_named <- design_normalize_contrast(list(
  factor = " Condition ", numerator = " treatment ", denominator = " control "
))
assert_equal(res_named$status, "ok", "named contrast accepted")
assert_equal(res_named$factor, "Condition", "contrast factor trimmed")
assert_equal(res_named$numerator, "treatment", "contrast numerator trimmed")
assert_equal(res_named$denominator, "control", "contrast denominator trimmed")
assert_equal(res_named$display, "Condition:treatment_vs_control", "contrast display")

res_list3 <- design_normalize_contrast(list("Condition", "treatment", "control"))
assert_equal(res_list3$status, "ok", "3-item unnamed list contrast accepted")
assert_equal(res_list3$factor, "Condition", "3-item list factor")
res_char3 <- design_normalize_contrast(c("Batch", "B2", "B1"))
assert_equal(res_char3$status, "ok", "3-item character contrast accepted")
assert_equal(res_char3$display, "Batch:B2_vs_B1", "character contrast display")

res_incomplete <- design_normalize_contrast(list(factor = "Condition", numerator = "treatment"))
assert_equal(res_incomplete$status, "invalid", "incomplete contrast rejected")
assert_equal(res_incomplete$detail, "incomplete", "incomplete contrast detail")
res_scalar <- design_normalize_contrast("Condition")
assert_equal(res_scalar$status, "invalid", "scalar contrast rejected")
assert_equal(res_scalar$detail, "invalid_shape", "scalar contrast detail")
res_numeric <- design_normalize_contrast(5)
assert_equal(res_numeric$status, "invalid", "numeric contrast rejected")
assert_equal(res_numeric$detail, "invalid_shape", "numeric contrast detail")
res_same <- design_normalize_contrast(list(
  factor = "Condition", numerator = "treatment", denominator = "treatment"
))
assert_equal(res_same$status, "same_levels", "identical contrast levels flagged")
assert_equal(res_same$display, "Condition:treatment_vs_treatment", "same-level display")

# ---- formula parsing / derivation -------------------------------------------
parsed <- design_parse_formula("~ Condition + Age")
assert_true(isTRUE(parsed$ok), "valid explicit formula accepted")
assert_equal(parsed$predictors, c("Condition", "Age"), "explicit formula predictors")
assert_equal(parsed$fstr, "~ Condition + Age", "explicit formula string")
parsed_no_tilde <- design_parse_formula("Condition")
assert_true(isTRUE(parsed_no_tilde$ok), "formula without leading tilde accepted")
assert_equal(parsed_no_tilde$fstr, "~ Condition", "formula normalized with tilde")
assert_true(isTRUE(design_parse_formula(NULL)$ok), "NULL formula is valid (derived)")
assert_true(is.null(design_parse_formula(NULL)$predictors), "NULL formula has no predictors")

bad_syntax <- design_parse_formula("~ (Condition")
assert_true(!isTRUE(bad_syntax$ok), "invalid formula syntax rejected")
assert_equal(bad_syntax$error, "invalid_formula_syntax", "invalid formula error code")
bad_resp <- design_parse_formula("y ~ Condition")
assert_true(!isTRUE(bad_resp$ok), "response formula rejected")
assert_equal(bad_resp$error, "formula_has_response", "response formula error code")
bad_dot <- design_parse_formula("~ .")
assert_true(!isTRUE(bad_dot$ok), "dot formula rejected")
assert_equal(bad_dot$error, "formula_no_explicit_predictors", "dot formula error code")

derived <- design_derived_predictors("Condition + Batch")
assert_equal(derived$predictors, c("Condition", "Batch"), "derived predictors")
assert_equal(derived$formula, "~ Condition + Batch", "derived display formula")
derived_tilde <- design_derived_predictors("~ Condition")
assert_equal(derived_tilde$predictors, "Condition", "derived strips tilde")
derived_space <- design_derived_predictors("group name")
assert_equal(derived_space$formula, "~ `group name`", "derived backticks predictor")

# ---- paired resolution -------------------------------------------------------
paired_inactive <- list(active = FALSE, subject_column = "", condition_column = "",
                        design = "auto", subject_effect = "fixed")
paired_active <- list(active = TRUE, subject_column = "Subject", condition_column = "",
                      design = "auto", subject_effect = "fixed")

r_inactive <- design_resolve_paired(NULL, NULL, c("Condition"), paired_inactive)
assert_true(isTRUE(r_inactive$ok), "inactive paired config resolves")
assert_true(!isTRUE(r_inactive$paired_model), "inactive paired -> unpaired")
r_need_cfg <- design_resolve_paired(NULL, TRUE, c("Condition"), paired_inactive)
assert_true(!isTRUE(r_need_cfg$ok), "paired:true without config rejected")
assert_equal(r_need_cfg$error, "paired_true_requires_subject_config",
             "paired config error code")

r_explicit_subj <- design_resolve_paired("~ Subject + Condition", NULL,
                                         c("Subject", "Condition"), paired_active)
assert_true(isTRUE(r_explicit_subj$ok), "explicit formula with subject accepted")
assert_true(isTRUE(r_explicit_subj$paired_model), "explicit subject -> paired model")
assert_true(!isTRUE(r_explicit_subj$subject_omitted), "subject not omitted")
r_explicit_missing <- design_resolve_paired("~ Condition", TRUE, c("Condition"), paired_active)
assert_true(!isTRUE(r_explicit_missing$ok), "paired:true requires subject term")
assert_equal(r_explicit_missing$error, "paired_true_requires_subject_in_formula",
             "paired formula error code")
r_explicit_conflict <- design_resolve_paired("~ Subject + Condition", FALSE,
                                             c("Subject", "Condition"), paired_active)
assert_true(!isTRUE(r_explicit_conflict$ok), "paired:false conflicts with formula subject")
assert_equal(r_explicit_conflict$error, "paired_false_conflicts_subject_in_formula",
             "paired false formula error code")
r_explicit_omitted <- design_resolve_paired("~ Condition", NULL, c("Condition"), paired_active)
assert_true(isTRUE(r_explicit_omitted$ok), "explicit unpaired formula allowed")
assert_true(!isTRUE(r_explicit_omitted$paired_model), "explicit unpaired not paired")
assert_true(isTRUE(r_explicit_omitted$subject_omitted), "subject omitted flagged")
r_explicit_optout <- design_resolve_paired("~ Condition", FALSE, c("Condition"), paired_active)
assert_true(isTRUE(r_explicit_optout$ok), "explicit paired:false accepted")
assert_true(!isTRUE(r_explicit_optout$subject_omitted), "paired:false confirms unpaired")

r_derived <- design_resolve_paired(NULL, NULL, c("Condition"), paired_active)
assert_true(isTRUE(r_derived$ok), "derived paired resolution ok")
assert_true(isTRUE(r_derived$changed), "derived paired prepends subject")
assert_equal(r_derived$predictors, c("Subject", "Condition"), "derived paired predictors")
assert_equal(r_derived$formula, "~ Subject + Condition", "derived paired formula")
assert_equal(r_derived$formula_source, "derived_paired", "derived paired source")
assert_true(isTRUE(r_derived$paired_model), "derived paired model flag")
r_derived_existing <- design_resolve_paired(NULL, NULL, c("Subject", "Condition"), paired_active)
assert_true(!isTRUE(r_derived_existing$changed), "existing subject derivation unchanged")
assert_true(is.null(r_derived_existing$formula), "unchanged derivation has no new formula")
assert_true(isTRUE(r_derived_existing$paired_model), "existing subject is paired")
r_derived_conflict <- design_resolve_paired(NULL, FALSE, c("Subject", "Condition"), paired_active)
assert_true(!isTRUE(r_derived_conflict$ok), "paired:false conflicts with derived subject")
assert_equal(r_derived_conflict$error, "paired_false_conflicts_subject_in_derived",
             "paired false derived error code")
r_derived_optout <- design_resolve_paired(NULL, FALSE, c("Condition"), paired_active)
assert_true(isTRUE(r_derived_optout$ok), "derived paired:false without subject accepted")
assert_true(!isTRUE(r_derived_optout$paired_model), "derived paired:false unpaired")

# ---- design matrix rank / aliasing ------------------------------------------
rank_data <- data.frame(
  Condition = factor(c("a", "b", "a", "b")),
  Age = c(1, 2, 3, 4)
)
X <- stats::model.matrix(~ Condition + Age, data = rank_data)
info <- design_matrix_info(X)
assert_equal(info$design_rows, 4L, "design rows")
assert_equal(info$design_columns, 3L, "design columns")
assert_equal(info$design_rank, 3L, "design rank")
assert_equal(info$residual_df, 1L, "residual df")
assert_true(!isTRUE(info$rank_deficient), "full-rank matrix not deficient")
assert_true(isTRUE(info$full_rank), "full-rank flag true")
assert_equal(info$aliased_columns, character(), "full-rank matrix has no aliased columns")

conf_data <- data.frame(
  Batch = factor(c("b1", "b1", "b2", "b2")),
  Condition = factor(c("c1", "c1", "c2", "c2"))
)
X_conf <- stats::model.matrix(~ Batch + Condition, data = conf_data)
info_conf <- design_matrix_info(X_conf)
assert_equal(info_conf$design_rank, 2L, "confounded design rank")
assert_equal(info_conf$design_columns, 3L, "confounded design columns")
assert_equal(info_conf$residual_df, 2L, "confounded residual df")
assert_true(isTRUE(info_conf$rank_deficient), "confounded design rank-deficient")
assert_true(!isTRUE(info_conf$full_rank), "confounded full_rank false")
assert_true(length(info_conf$aliased_columns) >= 1L, "confounded aliased columns recorded")
assert_true(all(info_conf$aliased_columns %in% colnames(X_conf)),
            "aliased columns are design columns")

X0 <- matrix(numeric(0), nrow = 4L, ncol = 0L)
info0 <- design_matrix_info(X0)
assert_equal(info0$design_columns, 0L, "zero-column design columns")
assert_equal(info0$design_rank, 0L, "zero-column design rank")
assert_equal(info0$residual_df, 4L, "zero-column residual df")
assert_true(!isTRUE(info0$full_rank), "zero-column design not full rank")
assert_true(is.na(design_matrix_info(NULL)$design_rank), "non-matrix design info NA")

# ---- paired fixed-effect scaling diagnostics (issue #41) -------------------
small_meta <- data.frame(
  Subject = factor(sprintf("S%02d", rep(seq_len(4L), each = 2L))),
  Condition = factor(rep(c("control", "treatment"), times = 4L),
                     levels = c("control", "treatment"))
)
small_paired_design <- stats::model.matrix(~ Subject + Condition, data = small_meta)
scale_small <- paired_design_scaling(small_paired_design, 4L)
assert_true(!isTRUE(scale_small$large_design), "small paired design below threshold")
assert_equal(scale_small$design_rows, 8L, "small paired design rows")
assert_equal(scale_small$design_columns, 5L, "small paired design columns")
assert_equal(scale_small$design_cells, 40, "small paired design cells")
edge_meta <- data.frame(
  Subject = factor(sprintf("S%03d", rep(seq_len(63L), each = 2L))),
  Condition = factor(rep(c("control", "treatment"), times = 63L),
                     levels = c("control", "treatment"))
)
edge_design <- stats::model.matrix(~ Subject + Condition, data = edge_meta)
scale_edge <- paired_design_scaling(edge_design, 63L)
assert_true(!isTRUE(scale_edge$large_design), "63 subjects below practical threshold")
assert_equal(scale_edge$design_columns, 64L, "63-subject design columns")
large_meta <- data.frame(
  Subject = factor(sprintf("S%03d", rep(seq_len(64L), each = 2L))),
  Condition = factor(rep(c("control", "treatment"), times = 64L),
                     levels = c("control", "treatment"))
)
large_design <- stats::model.matrix(~ Subject + Condition, data = large_meta)
scale_large <- paired_design_scaling(large_design, 64L)
assert_true(isTRUE(scale_large$large_design), "64-subject paired design flagged large")
assert_equal(scale_large$design_columns, 65L, "64-subject design columns")
assert_equal(scale_large$design_cells, 128 * 65, "64-subject design cells")
assert_true(grepl("Large paired fixed-effect design", scale_large$message, fixed = TRUE),
            "large paired design warning message")
assert_true(grepl("duplicateCorrelation", scale_large$message, fixed = TRUE),
            "large paired design mentions duplicateCorrelation assessment")

# ---- estimability / effect vectors ------------------------------------------
assert_true(design_effect_estimable(X, c(0, 1, 0)), "unit contrast estimable in full rank")
assert_true(design_effect_estimable(X, c(0, 0, 1)), "second unit contrast estimable")
assert_true(!design_effect_estimable(X, c(0, 1)), "length mismatch not estimable")
assert_true(!design_effect_estimable(X, c(0, 1, NA_real_)), "NA contrast not estimable")
assert_true(design_effect_estimable(X_conf, c(1, 1, 1)), "row-space contrast estimable")
assert_true(design_effect_estimable(X_conf, c(0, 1, 1)), "sum of aliased columns estimable")
assert_true(!design_effect_estimable(X_conf, c(0, 1, -1)), "aliased difference not estimable")
assert_true(!design_effect_estimable(X_conf, c(0, 0, 1)), "aliased coefficient not estimable")
assert_true(!design_effect_estimable(NULL, c(1)), "NULL design not estimable")

cv_vec <- design_coefficient_vector(X, "Age")
assert_equal(names(cv_vec), colnames(X), "coefficient vector names")
assert_equal(as.numeric(cv_vec), c(0, 0, 1), "coefficient vector values")
assert_true(is.null(design_coefficient_vector(X, "NoSuchCoef")), "missing coefficient -> NULL")
assert_true(is.null(design_coefficient_vector(NULL, "Age")), "NULL design coefficient -> NULL")

# ---- contrast vector construction -------------------------------------------
meta <- data.frame(
  Condition = factor(c("control", "treatment", "control", "treatment"),
                     levels = c("control", "treatment")),
  Batch = factor(c("B1", "B1", "B2", "B2"), levels = c("B1", "B2")),
  Age = c(20, 30, 40, 50)
)
design_formula <- stats::as.formula("~ Condition + Batch")
design <- stats::model.matrix(design_formula, data = meta)
cv <- design_contrast_vector(design, design_formula, meta, "Condition",
                             "treatment", "control")
assert_equal(cv$status, "ok", "valid contrast vector built")
assert_equal(names(cv$vector), colnames(design), "contrast vector names design columns")
assert_true(isTRUE(all.equal(as.numeric(cv$vector), c(0, 1, 0))),
            "contrast vector equals treatment - control")
assert_true(isTRUE(cv$numerator_present) && isTRUE(cv$denominator_present),
            "contrast levels present")

cv_num_missing <- design_contrast_vector(design, design_formula, meta, "Condition",
                                         "nope", "control")
assert_equal(cv_num_missing$status, "levels_missing", "missing numerator status")
assert_true(!isTRUE(cv_num_missing$numerator_present), "numerator missing flagged")
assert_true(isTRUE(cv_num_missing$denominator_present), "denominator present flagged")
assert_equal(cv_num_missing$levels, c("control", "treatment"), "levels reported")
cv_den_missing <- design_contrast_vector(design, design_formula, meta, "Condition",
                                         "treatment", "nope")
assert_equal(cv_den_missing$status, "levels_missing", "missing denominator status")
assert_true(!isTRUE(cv_den_missing$denominator_present), "denominator missing flagged")

cv_not_factor <- design_contrast_vector(design, design_formula, meta, "Age",
                                        "treatment", "control")
assert_equal(cv_not_factor$status, "not_factor", "numeric contrast factor rejected")
assert_equal(cv_not_factor$levels, character(), "non-factor has no levels")

cv_align <- design_contrast_vector(design, stats::as.formula("~ Condition"), meta,
                                   "Condition", "treatment", "control")
assert_equal(cv_align$status, "align_failed", "unaligned design columns flagged")

design_one <- stats::model.matrix(~ 1, data = meta)
cv_zero <- design_contrast_vector(design_one, stats::as.formula("~ 1"), meta,
                                  "Condition", "treatment", "control")
assert_equal(cv_zero$status, "zero", "zero contrast vector flagged")
assert_equal(as.numeric(cv_zero$vector), 0, "zero contrast vector value")

# ---- common.R compatibility alias ------------------------------------------
assert_true(identical(paired_effect_estimable(X, c(0, 1, 0)),
                      design_effect_estimable(X, c(0, 1, 0))),
            "paired_effect_estimable delegates to design_effect_estimable")
assert_true(!isTRUE(paired_effect_estimable(X_conf, c(0, 0, 1))),
            "paired_effect_estimable rejects aliased coefficient")
paired_cfg <- paired_config_normalize(list(subject_column = "Subject"))
assert_true(isTRUE(paired_cfg$active), "paired_config_normalize active")
assert_true(!isTRUE(paired_config_normalize(list())$active), "paired_config_normalize inactive")

cat("OK: R design_spec tests passed\n")
