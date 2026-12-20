#!/usr/bin/env Rscript
# Unit/integration tests for the explicit time-course module (issue #23).
# Runs with the lightweight R test environment (jsonlite, yaml, base64enc) and
# checks:
#   * mandatory explicit time metadata / units / ordering and paired
#     coordination with issue #22,
#   * record-level exclusions and sparse/missing timepoint flags without
#     imputation,
#   * trajectory means/medians with t-based uncertainty and sparse/missing
#     flags,
#   * independent base R lm()/model.matrix references for time_effect,
#     group_by_time, within_subject_time_effect, timepoint_contrasts, spline
#     partial F tests and irregular schedules,
#   * explicit skipped/non-estimable statuses and BH FDR within hypothesis,
#   * offline HTML escaping and end-to-end CLI manifest/file contract.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_time_course.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
step_script <- file.path(root, "workflow", "scripts", "step_time_course.R")
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "time_course.R"))
stopifnot(file.exists(step_script))

for (pkg in c("jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_error <- function(expr, pattern, msg) {
  ok <- FALSE
  tryCatch({
    force(expr)
  }, error = function(e) {
    ok <<- grepl(pattern, conditionMessage(e), fixed = TRUE)
  })
  assert_true(ok, paste0(msg, " (expected error matching '", pattern, "')"))
}
assert_close <- function(actual, expected, tol = 1e-4, msg = "") {
  if (!is.finite(actual) || !is.finite(expected) || abs(actual - expected) > tol) {
    stop(sprintf("ASSERTION FAILED: %s (actual=%s expected=%s tol=%s)",
                 msg, format(actual, digits = 12), format(expected, digits = 12), tol),
         call. = FALSE)
  }
}
b64_json <- function(x) {
  json <- jsonlite::toJSON(x, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(json)))
}

fixture_dir <- file.path(root, "tests", "fixtures", "time_course")
ref_samples_path <- file.path(fixture_dir, "reference_samples.tsv")
ref_counts_path <- file.path(fixture_dir, "reference_counts.tsv")
irregular_samples_path <- file.path(fixture_dir, "irregular_samples.tsv")
sparse_samples_path <- file.path(fixture_dir, "sparse_samples.tsv")
sparse_counts_path <- file.path(fixture_dir, "sparse_counts.tsv")
val_samples_path <- file.path(fixture_dir, "validation_samples.tsv")
for (p in c(ref_samples_path, ref_counts_path, irregular_samples_path,
            sparse_samples_path, sparse_counts_path, val_samples_path)) {
  assert_true(file.exists(p), paste("fixture exists:", p))
}
read_chr_tsv <- function(path) {
  utils::read.delim(path, sep = "\t", header = TRUE, quote = "", comment.char = "",
                    colClasses = "character", check.names = FALSE,
                    stringsAsFactors = FALSE, na.strings = character(0))
}
read_counts_matrix <- function(path) {
  df <- utils::read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                          stringsAsFactors = FALSE)
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- as.character(df[[1]])
  storage.mode(mat) <- "double"
  mat
}

# ---------------------------------------------------------------------------
# 1. Explicit configuration contract, ordering and paired coordination
# ---------------------------------------------------------------------------
base_raw <- list(
  time_column = "time_days", time_unit = "days",
  subject_column = "subject_id", group_column = "group",
  timepoint_order = c(0, 6, 12), min_samples = 4L,
  min_samples_per_timepoint = 2L, min_replicates = 2L,
  min_timepoints = 2L, top_genes = 5L
)
cfg_ref <- tc_merge_config(base_raw)
assert_true(cfg_ref$time_unit == "days" && cfg_ref$trend_model == "linear" &&
              cfg_ref$subject_effect == "fixed" && cfg_ref$padj_method == "BH" &&
              cfg_ref$padj_scope == "per_hypothesis" &&
              cfg_ref$padj_threshold == 0.05 && cfg_ref$ci_level == 0.95 &&
              cfg_ref$spline_df == 3L && cfg_ref$min_samples == 4L,
            "documented defaults")
assert_true(cfg_ref$subject_column_source == "time_course.subject_column",
            "explicit subject source recorded")
assert_true(identical(cfg_ref$timepoint_order, c(0, 6, 12)), "explicit timepoint order")

cfg_paired <- tc_merge_config(
  list(time_column = "time_days", time_unit = "days"),
  paired = list(subject_column = "subject_id")
)
assert_true(cfg_paired$subject_column == "subject_id" &&
              cfg_paired$subject_column_source == "paired.subject_column",
            "paired.subject_column coordination is explicit and recorded")
cfg_optout <- tc_merge_config(
  list(time_column = "time_days", time_unit = "days", subject_column = NULL),
  paired = list(subject_column = "subject_id")
)
assert_true(is.null(cfg_optout$subject_column) &&
              is.null(cfg_optout$subject_column_source) &&
              cfg_optout$paired_subject_column == "subject_id",
            "explicit subject_column null opts out of paired coordination")
assert_error(
  tc_merge_config(list(time_column = "time_days", time_unit = "days",
                       subject_column = "other_subject"),
                  paired = list(subject_column = "subject_id")),
  "conflicts with `paired.subject_column`",
  "conflicting subject columns rejected"
)

assert_error(tc_merge_config(base_raw[setdiff(names(base_raw), "time_column")]),
             "required", "time_column mandatory")
assert_error(tc_merge_config(base_raw[setdiff(names(base_raw), "time_unit")]),
             "required", "time_unit mandatory")
assert_error(tc_merge_config(modifyList(base_raw, list(time_unit = "fortnights"))),
             "time_unit", "unknown unit rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(unknown_key = 1))),
             "unknown", "unknown key rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(trend_model = "quadratic"))),
             "trend_model", "unsupported trend model rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(subject_effect = "random"))),
             "subject_effect", "random subject effect rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(padj_method = "bonferroni"))),
             "padj_method", "unsupported padj method rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(padj_scope = "family"))),
             "padj_scope", "unsupported padj scope rejected")
cfg_global_scope <- tc_merge_config(modifyList(base_raw, list(padj_scope = "global")))
assert_true(cfg_global_scope$padj_scope == "global", "global padj_scope accepted")
assert_error(tc_merge_config(modifyList(base_raw, list(padj_threshold = 0))),
             "padj_threshold", "padj_threshold must be > 0")
assert_error(tc_merge_config(modifyList(base_raw, list(min_timepoints = 1L))),
             "min_timepoints", "min_timepoints must be >= 2")
assert_error(tc_merge_config(modifyList(base_raw, list(spline_df = 1L))),
             "spline_df", "spline_df must be >= 2")
assert_error(tc_merge_config(modifyList(base_raw, list(timepoint_order = c(0, 12, 6)))),
             "strictly increasing", "timepoint_order must be strictly increasing")
assert_error(tc_merge_config(modifyList(base_raw, list(timepoint_order = c(0, 6, 6)))),
             "duplicate", "timepoint_order duplicates rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(timepoint_order = list(0, "six")))),
             "finite numbers", "non-numeric timepoint_order rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(covariates = list("time_days")))),
             "must not include design role column", "role column cannot be covariate")
assert_error(tc_merge_config(modifyList(base_raw, list(
  covariates = list("age"), reference_levels = list(batch = "B1")))),
  "not listed in", "reference level requires covariate/group column")
assert_error(tc_merge_config(modifyList(base_raw, list(
  covariates = list("batch"), reference_levels = "bad"))),
  "must be a mapping", "invalid reference_levels mapping rejected")
cfg_badref <- tc_merge_config(modifyList(base_raw, list(
  covariates = list("batch"), reference_levels = list(batch = "B1"))))
cfg_badref$reference_levels <- list(batch = "NOPE")
assert_error(tc_validate_metadata(read_chr_tsv(ref_samples_path), cfg_badref),
             "not present", "absent reference level rejected in metadata validation")
assert_error(tc_merge_config(modifyList(base_raw, list(
  hypotheses = list("time_effect", "bogus")))),
  "unsupported", "unknown hypothesis rejected")
assert_error(tc_merge_config(modifyList(base_raw, list(
  hypotheses = list("group_by_time"), group_column = NULL))),
  "group_by_time", "explicit group_by_time requires group_column")
raw_no_subject <- base_raw
raw_no_subject$subject_column <- NULL
assert_error(tc_merge_config(modifyList(raw_no_subject, list(
  hypotheses = list("within_subject_time_effect")))),
  "subject column", "explicit within-subject hypothesis requires subject column")

# ---------------------------------------------------------------------------
# 2. Metadata validation, conflict exclusions, sparse/missing flags
# ---------------------------------------------------------------------------
ref_samples <- read_chr_tsv(ref_samples_path)
meta_ref <- tc_validate_metadata(ref_samples, cfg_ref)
assert_true(meta_ref$summary$n_rows == 12L &&
              meta_ref$summary$n_base_valid == 12L &&
              meta_ref$summary$n_model_valid == 12L &&
              meta_ref$summary$n_issues == 0L,
            "reference fixture metadata clean")
assert_true(identical(unlist(meta_ref$summary$observed_timepoints), c(0, 6, 12)),
            "observed timepoints sorted numeric")
assert_true(meta_ref$summary$n_subjects == 4L &&
              meta_ref$summary$n_repeated_subjects == 4L &&
              isTRUE(meta_ref$summary$repeated_measures),
            "repeated measures detected from subject observations")
assert_true(meta_ref$summary$n_groups == 2L &&
              identical(unlist(meta_ref$summary$groups), c("A", "B")) &&
              meta_ref$summary$time_range == 12,
            "groups and time range recorded")
assert_true(nrow(meta_ref$timepoints) == 3L &&
              all(!meta_ref$timepoints$missing) && all(!meta_ref$timepoints$sparse),
            "clean timepoint table")

sparse_samples <- read_chr_tsv(sparse_samples_path)
cfg_sparse <- tc_merge_config(modifyList(base_raw, list(
  timepoint_order = c(0, 6, 12, 24),
  min_samples_per_timepoint = 4L, min_replicates = 2L
)))
meta_sparse <- tc_validate_metadata(sparse_samples, cfg_sparse)
assert_true(meta_sparse$summary$n_rows == 9L && meta_sparse$summary$n_issues == 5L,
            "sparse fixture issue count")
sp_codes <- table(meta_sparse$issues$code)
assert_true(sp_codes[["missing_timepoint"]] == 1L &&
              sp_codes[["sparse_timepoint"]] == 2L &&
              sp_codes[["sparse_timepoint_group"]] == 1L &&
              sp_codes[["missing_timepoint_group"]] == 1L,
            "sparse/missing issue codes counted")
assert_true(identical(unlist(meta_sparse$summary$missing_timepoints), 24) &&
              identical(unlist(meta_sparse$summary$sparse_timepoints), c(6, 12)),
            "missing/sparse timepoint lists")
sp_tps <- meta_sparse$timepoints
assert_true(nrow(sp_tps) == 4L, "requested missing timepoint included in table")
t0 <- sp_tps[sp_tps$timepoint == "0", , drop = FALSE]
t6 <- sp_tps[sp_tps$timepoint == "6", , drop = FALSE]
t12 <- sp_tps[sp_tps$timepoint == "12", , drop = FALSE]
t24 <- sp_tps[sp_tps$timepoint == "24", , drop = FALSE]
assert_true(!t0$sparse && t0$n_samples == 4L, "t0 complete")
assert_true(t6$sparse && t6$n_samples == 3L && t6$group_cells_sparse == 1L,
            "t6 sparse overall and one sparse group cell")
assert_true(t12$sparse && t12$n_samples == 2L && t12$group_cells_missing == 1L,
            "t12 sparse overall and one missing group cell")
assert_true(t24$missing && t24$n_samples == 0L, "t24 requested missing timepoint")

val_samples <- read_chr_tsv(val_samples_path)
cfg_val <- tc_merge_config(modifyList(base_raw, list(
  covariates = list("age", "batch"), reference_levels = list(batch = "B1")
)))
meta_val <- tc_validate_metadata(val_samples, cfg_val)
assert_true(meta_val$summary$n_rows == 17L &&
              meta_val$summary$n_base_valid == 8L &&
              meta_val$summary$n_model_valid == 6L &&
              meta_val$summary$n_error_issues == 13L &&
              meta_val$summary$n_warning_issues == 2L,
            "validation fixture summary")
val_codes <- meta_val$summary$issues_by_code
for (nm in c("missing_sample_name", "non_numeric_time", "missing_subject",
             "missing_group", "missing_covariate", "non_numeric_covariate",
             "timepoint_not_in_order", "duplicate_subject_timepoint",
             "duplicate_sample", "missing_timepoint_group")) {
  assert_true(!is.null(val_codes[[nm]]), paste("validation issue code present:", nm))
}
assert_true(val_codes[["duplicate_subject_timepoint"]] == 4L &&
              val_codes[["duplicate_sample"]] == 2L &&
              val_codes[["missing_timepoint_group"]] == 2L,
            "validation issue counts")
rec_by_sample <- function(recs, s) Filter(function(r) identical(as.character(r$sample), s), recs)
v08 <- rec_by_sample(meta_val$records, "V08")[[1]]
assert_true(!isTRUE(v08$included_base) && "non_numeric_time" %in% v08$exclusion_codes,
            "non-numeric time record excluded explicitly")
v13 <- rec_by_sample(meta_val$records, "V13")[[1]]
assert_true(!isTRUE(v13$included_base) && "timepoint_not_in_order" %in% v13$exclusion_codes,
            "out-of-order timepoint excluded explicitly")
v11 <- rec_by_sample(meta_val$records, "V11")[[1]]
assert_true(isTRUE(v11$included_base) && !isTRUE(v11$included_model) &&
              "missing_covariate" %in% v11$exclusion_codes,
            "missing covariate excludes model use only")
v12 <- rec_by_sample(meta_val$records, "V12")[[1]]
assert_true(isTRUE(v12$included_base) && !isTRUE(v12$included_model) &&
              "non_numeric_covariate" %in% v12$exclusion_codes,
            "non-numeric covariate excludes model use only")
v14 <- rec_by_sample(meta_val$records, "V14")[[1]]
v15 <- rec_by_sample(meta_val$records, "V15")[[1]]
assert_true(!isTRUE(v14$included_base) && !isTRUE(v15$included_base) &&
              "duplicate_subject_timepoint" %in% v14$exclusion_codes,
            "duplicate subject x timepoint rows excluded")
v17 <- rec_by_sample(meta_val$records, "V17")
assert_true(length(v17) == 2L && all(vapply(v17, function(r) !isTRUE(r$included_base), logical(1))),
            "duplicate sample rows excluded")

# Irregular schedules: finite numeric values accepted; equal spacing never assumed.
irr_samples <- read_chr_tsv(irregular_samples_path)
raw_irr <- base_raw
raw_irr$timepoint_order <- NULL
cfg_irr <- tc_merge_config(raw_irr)
meta_irr <- tc_validate_metadata(irr_samples, cfg_irr)
assert_true(meta_irr$summary$n_issues == 0L &&
              meta_irr$summary$n_model_valid == 12L &&
              identical(unlist(meta_irr$summary$observed_timepoints), c(0, 2, 11)) &&
              meta_irr$summary$time_range == 11,
            "irregular schedule validated from actual numeric values")
meta_irr_regular_order <- tc_validate_metadata(irr_samples, cfg_ref)
assert_true(meta_irr_regular_order$summary$issues_by_code$timepoint_not_in_order == 8L &&
              meta_irr_regular_order$summary$n_base_valid == 4L,
            "irregular values outside explicit regular order are rejected")

# ---------------------------------------------------------------------------
# 3. Expression scale and trajectory summaries with uncertainty
# ---------------------------------------------------------------------------
ref_counts <- read_counts_matrix(ref_counts_path)
assert_true(all(colSums(ref_counts) == 1000), "reference counts library size = 1000")
assert_true(all(colnames(ref_counts) == vapply(meta_ref$records, function(r) r$sample, character(1))),
            "reference counts columns match sample order")
expr_ref <- log2(sweep(ref_counts, 2, colSums(ref_counts), "/") * 1e6 + 1)
assert_true(identical(rownames(expr_ref),
                      c("GENE_UP", "GENE_DOWN", "GENE_GxT", "GENE_CONST",
                        "GENE_ZERO", "GENE_FILL")),
            "gene identifiers preserved from validated counts")

traj_ref <- tc_build_trajectories(expr_ref, meta_ref$records, cfg_ref)
assert_true(nrow(traj_ref) == 6L * 3L * 2L, "trajectories cover gene x timepoint x group")
tg <- traj_ref[traj_ref$gene_id == "GENE_UP" & traj_ref$group == "A" &
                 traj_ref$time_value == 0, , drop = FALSE]
assert_true(nrow(tg) == 1L && tg$n == 2L && !tg$missing && !tg$sparse, "A t0 trajectory cell")
vals_t0 <- as.numeric(expr_ref["GENE_UP", c("A_T0_S1", "A_T0_S2")])
assert_close(tg$mean, mean(vals_t0), 1e-10, "trajectory mean")
assert_close(tg$median, stats::median(vals_t0), 1e-10, "trajectory median")
assert_close(tg$se, stats::sd(vals_t0) / sqrt(2), 1e-10, "trajectory SE")
tcrit_ref <- stats::qt(0.975, df = 1)
assert_close(tg$ci_low, mean(vals_t0) - tcrit_ref * stats::sd(vals_t0) / sqrt(2),
             1e-10, "trajectory CI low")
assert_close(tg$ci_high, mean(vals_t0) + tcrit_ref * stats::sd(vals_t0) / sqrt(2),
             1e-10, "trajectory CI high")
assert_true(identical(as.logical(traj_ref$missing), traj_ref$n == 0L),
            "missing flag matches n=0")

# Sparse/missing trajectory flags
sparse_counts <- read_counts_matrix(sparse_counts_path)
expr_sparse <- log2(sweep(sparse_counts, 2, colSums(sparse_counts), "/") * 1e6 + 1)
sparse_base <- Filter(function(r) isTRUE(r$included_base), meta_sparse$records)
sparse_order <- match(vapply(sparse_base, function(r) r$sample, character(1)),
                      colnames(expr_sparse))
assert_true(!anyNA(sparse_order), "sparse counts align to records")
expr_sparse <- expr_sparse[, sparse_order, drop = FALSE]
traj_sparse <- tc_build_trajectories(expr_sparse, sparse_base, cfg_sparse)
sb <- traj_sparse[traj_sparse$gene_id == "GENE_UP" & traj_sparse$group == "B" &
                    traj_sparse$time_value == 12, , drop = FALSE]
assert_true(nrow(sb) == 1L && sb$missing && sb$n == 0L && is.na(sb$mean) && is.na(sb$ci_low),
            "missing group x timepoint cell flagged with NA statistics")
sa <- traj_sparse[traj_sparse$gene_id == "GENE_UP" & traj_sparse$group == "A" &
                    traj_sparse$time_value == 6, , drop = FALSE]
assert_true(nrow(sa) == 1L && sa$n == 1L && sa$sparse && is.na(sa$se) &&
              is.na(sa$ci_low) && sa$sparse_timepoint,
            "single-replicate cell flagged sparse with no CI")
sm <- traj_sparse[traj_sparse$gene_id == "GENE_UP" &
                    traj_sparse$time_value == 24, , drop = FALSE]
assert_true(nrow(sm) == 2L && all(sm$missing) && all(sm$missing_timepoint) &&
              all(sm$n == 0L), "requested missing timepoint flagged in trajectories")

# ---------------------------------------------------------------------------
# 4. Independent base R reference fits for every hypothesis
# ---------------------------------------------------------------------------
model_records <- Filter(function(r) isTRUE(r$included_model), meta_ref$records)
model_samples <- vapply(model_records, function(r) r$sample, character(1))
model_times <- vapply(model_records, function(r) as.numeric(r$time_value), numeric(1))
model_subjects <- vapply(model_records, function(r) as.character(r$subject), character(1))
model_groups <- vapply(model_records, function(r) as.character(r$group), character(1))
model_idx <- match(model_samples, colnames(expr_ref))
assert_true(!anyNA(model_idx), "model samples align to expression")
expr_model <- expr_ref[, model_idx, drop = FALSE]

fit_ref <- tc_fit_gene_models(expr_model, model_records, cfg_ref)
gtab <- fit_ref$table
gdesign <- fit_ref$design
assert_true(all(c("gene_id", "hypothesis", "contrast", "effect_log2", "se_log2",
                  "statistic_type", "statistic", "p_value", "padj",
                  "significant", "lfc_significant", "status", "detail") %in%
                  colnames(gtab)), "genes table columns")
gene_row <- function(tab, gene, hyp, contrast = NULL) {
  d <- tab[tab$gene_id == gene & tab$hypothesis == hyp, , drop = FALSE]
  if (!is.null(contrast)) d <- d[d$contrast == contrast, , drop = FALSE]
  d
}
assert_true(nrow(gtab) == 30L, "all applicable gene x hypothesis/contrast rows present")
const_rows <- gtab[gtab$gene_id %in% c("GENE_CONST", "GENE_ZERO"), , drop = FALSE]
assert_true(nrow(const_rows) == 10L &&
              all(const_rows$status == "skipped_constant_expression") &&
              all(is.na(const_rows$p_value)) && all(is.na(const_rows$padj)) &&
              all(is.na(const_rows$significant)),
            "constant genes explicitly skipped with NA statistics")
assert_true(nrow(gtab[gtab$status == "ok", , drop = FALSE]) == 20L,
            "variable genes tested across applicable hypotheses/contrasts")
for (h in c("time_effect", "group_by_time", "within_subject_time_effect",
            "timepoint_contrasts")) {
  assert_true(any(gdesign$hypothesis == h & gdesign$status == "ok"),
              paste("design hypothesis ok:", h))
}

range_t <- diff(range(model_times))
y_up <- as.numeric(expr_model["GENE_UP", ])
y_gxt <- as.numeric(expr_model["GENE_GxT", ])

# time_effect: independent base lm(y ~ time)
ref_time <- summary(stats::lm(y_up ~ model_times))$coefficients
row_time <- gene_row(gtab, "GENE_UP", "time_effect")
assert_true(nrow(row_time) == 1L && row_time$status == "ok" &&
              row_time$statistic_type == "t" && row_time$df_num == 1L &&
              row_time$df_den == 10L && row_time$n_coefficients == 2L,
            "time_effect model metadata")
assert_close(row_time$effect_log2, ref_time["model_times", "Estimate"] * range_t,
             1e-5, "time_effect range effect vs lm")
assert_close(row_time$se_log2, ref_time["model_times", "Std. Error"] * range_t,
             1e-5, "time_effect effect SE vs lm")
assert_close(row_time$statistic, ref_time["model_times", "t value"],
             1e-5, "time_effect t statistic vs lm")
assert_close(row_time$p_value, ref_time["model_times", "Pr(>|t|)"],
             1e-6, "time_effect p-value vs lm")
assert_true(row_time$effect_log2 > 0, "GENE_UP increasing trend")

# BH FDR within time_effect hypothesis family
fam <- gtab[gtab$hypothesis == "time_effect" & gtab$status == "ok", , drop = FALSE]
ord_fam <- order(fam$gene_id)
fam <- fam[ord_fam, , drop = FALSE]
exp_padj <- stats::p.adjust(fam$p_value, method = "BH")
assert_true(isTRUE(all.equal(fam$padj, exp_padj, tolerance = 1e-10)),
            "BH FDR computed across tested genes within hypothesis")

# Global FDR: explicit padj_scope=global pools all tested gene x hypothesis/contrast rows
cfg_global_fit <- cfg_ref
cfg_global_fit$padj_scope <- "global"
fit_global <- tc_fit_gene_models(expr_model, model_records, cfg_global_fit)
g_global <- fit_global$table
ok_glob <- g_global$status == "ok" & is.finite(g_global$p_value)
exp_global <- stats::p.adjust(g_global$p_value[ok_glob], method = "BH")
assert_true(isTRUE(all.equal(g_global$padj[ok_glob], exp_global, tolerance = 1e-10)),
            "global padj equals BH across all pooled tested rows")
assert_true(any(abs(g_global$padj[ok_glob] - gtab$padj[ok_glob]) > 1e-12),
            "global scope differs from per-hypothesis family adjustment")
assert_true(all(g_global$padj[ok_glob] >= g_global$p_value[ok_glob] - 1e-12),
            "pooled BH adjusted p-values are never below raw p-values")

# group_by_time: independent lm(y ~ time * group) interaction
ref_group <- summary(stats::lm(y_gxt ~ model_times * factor(model_groups, levels = c("A", "B"))))$coefficients
int_names <- grep("^model_times:factor", rownames(ref_group), value = TRUE)
assert_true(length(int_names) == 1L, "single group x time interaction coefficient")
row_gxt <- gene_row(gtab, "GENE_GxT", "group_by_time", "B_vs_A")
assert_true(nrow(row_gxt) == 1L && row_gxt$status == "ok" &&
              row_gxt$statistic_type == "t" && row_gxt$df_den == 8L &&
              row_gxt$n_coefficients == 4L,
            "group_by_time model metadata")
assert_close(row_gxt$effect_log2, ref_group[int_names, "Estimate"] * range_t,
             1e-5, "group_by_time range interaction vs lm")
assert_close(row_gxt$se_log2, ref_group[int_names, "Std. Error"] * range_t,
             1e-5, "group_by_time interaction SE vs lm")
assert_close(row_gxt$p_value, ref_group[int_names, "Pr(>|t|)"],
             1e-6, "group_by_time interaction p vs lm")
assert_true(row_gxt$effect_log2 > 0, "GENE_GxT group B steeper than A")
row_ug <- gene_row(gtab, "GENE_UP", "group_by_time", "B_vs_A")
assert_true(nrow(row_ug) == 1L && abs(row_ug$effect_log2) < abs(row_gxt$effect_log2),
            "GENE_UP group trends similar vs GxT")
assert_true(nrow(gene_row(gtab, "GENE_UP", "group_by_time", "A_vs_B")) == 0L,
            "contrasts only against explicit sorted reference group A")

# within_subject_time_effect: independent lm(y ~ subject + time)
ref_within <- summary(stats::lm(y_up ~ factor(model_subjects) + model_times))$coefficients
row_within <- gene_row(gtab, "GENE_UP", "within_subject_time_effect")
assert_true(nrow(row_within) == 1L && row_within$status == "ok" &&
              row_within$n_coefficients == 5L && row_within$df_den == 7L,
            "within_subject model metadata (fixed subject effect)")
assert_close(row_within$effect_log2, ref_within["model_times", "Estimate"] * range_t,
             1e-5, "within_subject effect vs lm")
assert_close(row_within$se_log2, ref_within["model_times", "Std. Error"] * range_t,
             1e-5, "within_subject SE vs lm")
assert_close(row_within$p_value, ref_within["model_times", "Pr(>|t|)"],
             1e-6, "within_subject p vs lm")

# timepoint_contrasts: independent lm(y ~ factor(time)) vs first timepoint
ref_tp <- summary(stats::lm(y_up ~ factor(model_times)))$coefficients
for (tp in c("6", "12")) {
  row_tp <- gene_row(gtab, "GENE_UP", "timepoint_contrasts",
                     paste0(tp, "_vs_0"))
  rn <- paste0("factor(model_times)", tp)
  assert_true(nrow(row_tp) == 1L && row_tp$status == "ok" &&
                row_tp$df_den == 9L && row_tp$effect_log2 > 0,
              paste("timepoint contrast row", tp))
  assert_close(row_tp$effect_log2, ref_tp[rn, "Estimate"], 1e-5,
               paste("timepoint contrast effect", tp))
  assert_close(row_tp$se_log2, ref_tp[rn, "Std. Error"], 1e-5,
               paste("timepoint contrast SE", tp))
  assert_close(row_tp$p_value, ref_tp[rn, "Pr(>|t|)"], 1e-6,
               paste("timepoint contrast p", tp))
}

# Spline trend (partial F test over spline basis vs intercept-only)
cfg_spline <- cfg_ref
cfg_spline$trend_model <- "spline"
cfg_spline$spline_df <- 2L
fit_spline <- tc_fit_gene_models(expr_model, model_records, cfg_spline)
row_spline <- gene_row(fit_spline$table, "GENE_UP", "time_effect")
assert_true(nrow(row_spline) == 1L && row_spline$status == "ok" &&
              row_spline$statistic_type == "F" && row_spline$df_num == 2L &&
              row_spline$df_den == 9L && is.na(row_spline$effect_log2),
            "spline time_effect joint F metadata")
full_sp <- stats::lm(y_up ~ splines::ns(model_times, df = 2))
red_sp <- stats::lm(y_up ~ 1)
rss_full <- sum(stats::residuals(full_sp)^2)
rss_red <- sum(stats::residuals(red_sp)^2)
F_sp <- ((rss_red - rss_full) / 2) / (rss_full / 9)
p_sp <- stats::pf(F_sp, df1 = 2, df2 = 9, lower.tail = FALSE)
assert_close(row_spline$statistic, F_sp, 1e-5, "spline partial F vs base R")
assert_close(row_spline$p_value, p_sp, 1e-6, "spline partial F p-value vs base R")

# Irregular schedule against independent reference and unequal-spacing check
irr_base <- Filter(function(r) isTRUE(r$included_model), meta_irr$records)
irr_samples_names <- vapply(irr_base, function(r) r$sample, character(1))
irr_times <- vapply(irr_base, function(r) as.numeric(r$time_value), numeric(1))
expr_irr <- expr_ref[, match(irr_samples_names, colnames(expr_ref)), drop = FALSE]
fit_irr <- tc_fit_gene_models(expr_irr, irr_base, cfg_irr)
y_irr <- as.numeric(expr_irr["GENE_UP", ])
ref_irr_lm <- summary(stats::lm(y_irr ~ irr_times))$coefficients
row_irr <- gene_row(fit_irr$table, "GENE_UP", "time_effect")
range_irr <- diff(range(irr_times))
assert_true(range_irr == 11, "irregular observed range is 11")
assert_close(row_irr$effect_log2, ref_irr_lm["irr_times", "Estimate"] * range_irr,
             1e-5, "irregular effect uses actual numeric times")
assert_close(row_irr$se_log2, ref_irr_lm["irr_times", "Std. Error"] * range_irr,
             1e-5, "irregular effect SE uses actual numeric times")
assert_close(row_irr$p_value, ref_irr_lm["irr_times", "Pr(>|t|)"],
             1e-6, "irregular p-value vs lm")
assert_true(abs(row_irr$effect_log2 - row_time$effect_log2) > 1e-3,
            "irregular schedule effect differs from regular schedule")
times_wrong <- ifelse(irr_times == 0, 0, ifelse(irr_times == 2, 1, 2))
wrong_slope <- stats::coef(stats::lm(y_irr ~ times_wrong))[["times_wrong"]]
wrong_effect <- wrong_slope * diff(range(times_wrong))
assert_true(abs(row_irr$effect_log2 - wrong_effect) > 1e-3,
            "irregular schedule is not treated as equally spaced")

# Rank deficiency: subject-constant covariate age is confounded with subject FE
cfg_age <- cfg_ref
cfg_age$covariates <- "age"
meta_age <- tc_validate_metadata(ref_samples, cfg_age)
age_records <- Filter(function(r) isTRUE(r$included_model), meta_age$records)
age_samples <- vapply(age_records, function(r) r$sample, character(1))
expr_age <- expr_ref[, match(age_samples, colnames(expr_ref)), drop = FALSE]
fit_age <- tc_fit_gene_models(expr_age, age_records, cfg_age)
d_within_age <- fit_age$design[fit_age$design$hypothesis == "within_subject_time_effect", , drop = FALSE]
assert_true(nrow(d_within_age) == 1L &&
              d_within_age$status == "not_estimable_rank_deficient" &&
              grepl("rank-deficient", d_within_age$reason, fixed = TRUE),
            "confounded subject + age explicitly rank deficient")
g_within_age <- fit_age$table[fit_age$table$hypothesis == "within_subject_time_effect", , drop = FALSE]
assert_true(nrow(g_within_age) == 6L &&
              all(g_within_age$status == "not_estimable_rank_deficient") &&
              all(is.na(g_within_age$p_value)) && all(is.na(g_within_age$padj)),
            "non-estimable genes reported explicitly, no p-values")
d_time_age <- fit_age$design[fit_age$design$hypothesis == "time_effect", , drop = FALSE]
assert_true(d_time_age$status == "ok", "time_effect with age still estimable")

# Hypotheses whose prerequisites are absent are explicit not_applicable
cfg_nogroup <- cfg_ref
cfg_nogroup$group_column <- NULL
specs_nogroup <- tc_build_model_specs(model_records, cfg_nogroup)
spec_group_ng <- Filter(function(s) s$hypothesis == "group_by_time", specs_nogroup)[[1]]
assert_true(spec_group_ng$status == "not_applicable" &&
              grepl("group_column", spec_group_ng$reason, fixed = TRUE),
            "group_by_time not_applicable without group_column")
one_time_records <- Filter(function(r) r$time_value == 0, meta_ref$records)
specs_one <- tc_build_model_specs(one_time_records, cfg_ref)
spec_within_one <- Filter(function(s) s$hypothesis == "within_subject_time_effect", specs_one)[[1]]
assert_true(spec_within_one$status == "not_applicable" &&
              grepl("no repeated observations", spec_within_one$reason, fixed = TRUE),
            "within_subject not_applicable without repeated observations")
spec_time_one <- Filter(function(s) s$hypothesis == "time_effect", specs_one)[[1]]
assert_true(spec_time_one$status == "not_estimable_insufficient_timepoints",
            "time_effect requires min_timepoints")

# Hypothesis subset: unrequested hypotheses are recorded, not silently tested
cfg_sub <- cfg_ref
cfg_sub$hypotheses <- c("time_effect", "timepoint_contrasts")
fit_sub <- tc_fit_gene_models(expr_model, model_records, cfg_sub)
assert_true(!any(fit_sub$table$hypothesis %in% c("group_by_time", "within_subject_time_effect")),
            "unrequested hypotheses produce no gene rows")
assert_true(all(fit_sub$design$status[fit_sub$design$hypothesis == "group_by_time"] == "not_requested"),
            "unrequested hypotheses recorded as not_requested in design")
hyp_sub <- tc_hypothesis_summary(fit_sub$design, fit_sub$table, cfg_sub)
assert_true(hyp_sub$time_effect$status == "ok" &&
              hyp_sub$group_by_time$status == "not_requested",
            "hypothesis summary statuses")

# ---------------------------------------------------------------------------
# 5. Methods, sensitivity diagnostics, HTML escaping/offline contract
# ---------------------------------------------------------------------------
methods_df <- tc_methods_table(cfg_ref, meta_ref$summary, fit_ref$design)
for (key in c("limitations", "multiplicity_method", "multiplicity_scope",
              "padj_scope", "sensitivity_policy",
              "uncertainty", "repeated_measures_policy", "irregular_schedule_policy",
              "expression_scale", "hypothesis_status")) {
  assert_true(key %in% methods_df$key, paste("methods key present:", key))
}
assert_true(identical(
  methods_df$value[methods_df$key == "padj_scope"], "per_hypothesis"
), "methods record default padj_scope")
assert_true(grepl("within each hypothesis family",
                  methods_df$value[methods_df$key == "multiplicity_scope"],
                  fixed = TRUE),
            "methods record per-hypothesis multiplicity scope")
methods_global <- tc_methods_table(cfg_global_fit, meta_ref$summary, fit_global$design)
assert_true(identical(
  methods_global$value[methods_global$key == "padj_scope"], "global"
), "methods record global padj_scope")
assert_true(grepl("across all tested gene x hypothesis/contrast rows",
                  methods_global$value[methods_global$key == "multiplicity_scope"],
                  fixed = TRUE),
            "methods record global multiplicity scope text")
assert_true(any(grepl("log2", methods_df$value[methods_df$key == "expression_scale"], fixed = TRUE)),
            "expression scale documented")

sens_ref <- tc_sensitivity_diagnostics(
  meta_ref$summary, fit_ref$design, fit_ref$table, cfg_ref,
  meta_ref$timepoints, traj_ref
)
for (col in c("code", "severity", "scope", "metric", "value", "threshold",
              "detail", "recommendation")) {
  assert_true(col %in% colnames(sens_ref), paste("sensitivity column present:", col))
}
assert_true(nrow(sens_ref) >= 7L, "sensitivity diagnostics rows present")
assert_true(all(sens_ref$severity == "info"),
            "clean reference has no sensitivity warnings")
assert_true(any(sens_ref$code == "inferential_interpretation"),
            "inferential interpretation row present")
assert_true(grepl("associational",
                  sens_ref$detail[sens_ref$code == "inferential_interpretation"],
                  fixed = TRUE),
            "clean reference interpretation notes associational scope")

sparse_model_records <- Filter(function(r) isTRUE(r$included_model), meta_sparse$records)
sparse_model_samples <- vapply(sparse_model_records, function(r) r$sample, character(1))
expr_sparse_model <- expr_sparse[, match(sparse_model_samples, colnames(expr_sparse)),
                                 drop = FALSE]
fit_sparse <- tc_fit_gene_models(expr_sparse_model, sparse_model_records, cfg_sparse)
sens_sparse <- tc_sensitivity_diagnostics(
  meta_sparse$summary, fit_sparse$design, fit_sparse$table, cfg_sparse,
  meta_sparse$timepoints, traj_sparse
)
assert_true(any(sens_sparse$severity == "warning"),
            "sparse design sensitivity diagnostics warn")
sparse_sens_codes <- sens_sparse$code[sens_sparse$severity == "warning"]
assert_true(any(c("sparse_or_missing_timepoints",
                  "sparse_or_missing_group_cells",
                  "small_timepoint_sample_size") %in% sparse_sens_codes),
            "sparse design flags expected sensitivity codes")
assert_true(grepl("exploratory",
                  sens_sparse$detail[sens_sparse$code == "inferential_interpretation"],
                  fixed = TRUE),
            "sparse design marks inference exploratory")
assert_true(identical(
  sens_sparse$severity[sens_sparse$code == "inferential_interpretation"], "warning"
), "sparse interpretation row is warning severity")
assert_true(identical(tc_html_escape("<g>&\"'"), "&lt;g&gt;&amp;&quot;&#39;"),
            "HTML escaping of special characters")
assert_true(identical(tc_html_escape(NA_character_), ""), "HTML escape NA")

# ---------------------------------------------------------------------------
# 6. End-to-end CLI: manifest/file/HTML contracts
# ---------------------------------------------------------------------------
work <- tempfile("rtrans_time_course_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

run_cli <- function(out_dir, samples_path, counts_table, raw_cfg, log_file) {
  cli_args <- c(
    step_script, "--root", root, "--out-dir", out_dir,
    "--samples", samples_path, "--counts-table", counts_table,
    "--time-course-b64", b64_json(raw_cfg)
  )
  qargs <- vapply(cli_args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text)
}

out_ref <- file.path(work, "results", "time_course")
raw_gl <- list(
  time_column = "time_days", time_unit = "days",
  subject_column = "subject_id", group_column = "group",
  timepoint_order = c(0, 6, 12), min_samples = 4L,
  min_samples_per_timepoint = 2L, min_replicates = 2L,
  min_timepoints = 2L, top_genes = 3L
)
run_ref <- run_cli(out_ref, ref_samples_path, ref_counts_path, raw_gl,
                   file.path(work, "time_course_ref.log"))
assert_true(run_ref$status == 0,
            paste("time_course CLI exit status:", run_ref$status, "\n", run_ref$log))
manifest_path <- file.path(out_ref, "time_course.manifest.json")
assert_true(file.exists(manifest_path), "manifest written")
assert_true(file.exists(file.path(out_ref, "time_course.html")), "time_course.html written")
assert_true(file.exists(file.path(out_ref, "time_course_trajectories.html")),
            "time_course_trajectories.html written")
html_text <- paste(readLines(file.path(out_ref, "time_course_trajectories.html"), warn = FALSE),
                   collapse = "\n")
assert_true(nchar(html_text) > 0, "HTML report non-empty")
assert_true(!grepl("<script", html_text, fixed = TRUE) &&
              !grepl("@import", html_text, fixed = TRUE) &&
              !grepl("https://", html_text, fixed = TRUE) &&
              !grepl("http://", gsub("http://www.w3.org/2000/svg", "", html_text, fixed = TRUE), fixed = TRUE),
            "HTML report is offline (no scripts/CDN/network assets)")
assert_true(grepl("<svg xmlns=", html_text, fixed = TRUE), "HTML includes inline SVG trajectories")
assert_true(identical(readLines(file.path(out_ref, "time_course_trajectories.html"), warn = FALSE),
                      readLines(file.path(out_ref, "time_course.html"), warn = FALSE)),
            "time_course.html is the canonical alias of trajectories report")

man <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
assert_true(identical(man$step, "time_course"), "manifest step")
assert_true(identical(man$status, "ok"), "manifest status ok for clean reference")
assert_true(identical(man$time_unit, "days") &&
              identical(man$config$time_column, "time_days") &&
              identical(man$config$padj_scope, "per_hypothesis") &&
              identical(man$trend_model, "linear"),
            "manifest explicit time metadata and default padj_scope")
assert_true(identical(man$multiplicity$method, "BH") &&
              identical(man$multiplicity$scope, "per_hypothesis") &&
              identical(man$thresholds$padj_scope, "per_hypothesis"),
            "manifest records multiplicity method and default scope")
assert_true(man$sensitivity$n_warnings == 0L &&
              identical(man$sensitivity$inferential_support, "standard_caution") &&
              identical(man$sensitivity$file, "time_course_sensitivity.tsv") &&
              man$sensitivity$n_diagnostics >= 7L,
            "manifest records clean sensitivity diagnostics")
assert_true(identical(man$subject_column_source, "time_course.subject_column"),
            "manifest subject source")
assert_true(man$metadata_summary$n_rows == 12L &&
              man$metadata_summary$n_model_valid == 12L &&
              man$metadata_summary$n_observed_timepoints == 3L &&
              man$metadata_summary$n_missing_timepoints == 0L,
            "manifest metadata summary")
assert_true(identical(man$hypothesis_summary$time_effect$status, "ok") &&
              identical(man$hypothesis_summary$group_by_time$status, "ok") &&
              identical(man$hypothesis_summary$within_subject_time_effect$status, "ok") &&
              identical(man$hypothesis_summary$timepoint_contrasts$status, "ok"),
            "manifest hypothesis statuses")
assert_true(length(man$warnings) == 0L, "no warnings for clean reference")
expected_files <- c(
  "time_course.html", "time_course_trajectories.html",
  "time_course_genes.tsv", "time_course_trajectories.tsv",
  "time_course_timepoints.tsv", "time_course_design.tsv",
  "time_course_issues.tsv", "time_course_sensitivity.tsv",
  "time_course_methods.tsv"
)
listed_files <- as.character(unlist(man$files))
assert_true(all(expected_files %in% listed_files), "manifest lists all canonical outputs")
assert_true(all(file.exists(file.path(out_ref, expected_files))), "all declared outputs exist")
assert_true(length(man$file_sizes) == length(listed_files), "manifest file_sizes covers files")
for (f in listed_files) {
  assert_true(!is.null(man$file_sizes[[f]]) &&
                as.numeric(man$file_sizes[[f]]) == file.info(file.path(out_ref, f))$size,
              paste("manifest file size matches:", f))
}
man_prov <- man$provenance
assert_true(is.list(man_prov) && identical(man_prov$samples, "reference_samples.tsv"),
            "manifest provenance inputs recorded")

cli_genes <- utils::read.delim(file.path(out_ref, "time_course_genes.tsv"),
                               sep = "\t", header = TRUE, check.names = FALSE,
                               stringsAsFactors = FALSE)
cli_up <- cli_genes[cli_genes$gene_id == "GENE_UP" &
                      cli_genes$hypothesis == "time_effect", , drop = FALSE]
assert_true(nrow(cli_up) == 1L && cli_up$status == "ok", "CLI GENE_UP time_effect row")
assert_close(cli_up$effect_log2, row_time$effect_log2, 1e-5, "CLI matches in-memory effect")
assert_close(cli_up$p_value, row_time$p_value, 1e-6, "CLI matches in-memory p-value")
cli_const <- cli_genes[cli_genes$gene_id == "GENE_CONST", , drop = FALSE]
assert_true(nrow(cli_const) > 0L && all(cli_const$status == "skipped_constant_expression") &&
              all(is.na(cli_const$p_value)),
            "CLI constant gene rows explicit with NA p-values")
cli_issues <- utils::read.delim(file.path(out_ref, "time_course_issues.tsv"),
                                sep = "\t", header = TRUE, check.names = FALSE,
                                stringsAsFactors = FALSE)
assert_true(nrow(cli_issues) == 0L, "reference dataset has zero issues")
cli_sens <- utils::read.delim(file.path(out_ref, "time_course_sensitivity.tsv"),
                              sep = "\t", header = TRUE, check.names = FALSE,
                              stringsAsFactors = FALSE)
assert_true(nrow(cli_sens) >= 7L && all(cli_sens$severity == "info"),
            "CLI sensitivity table clean for reference")
assert_true(any(cli_sens$code == "inferential_interpretation"),
            "CLI sensitivity table has interpretation row")
assert_true(grepl("Sensitivity diagnostics", html_text, fixed = TRUE) &&
              grepl("time_course_sensitivity.tsv", html_text, fixed = TRUE),
            "HTML embeds sensitivity diagnostics table")
cli_design <- utils::read.delim(file.path(out_ref, "time_course_design.tsv"),
                                sep = "\t", header = TRUE, check.names = FALSE,
                                stringsAsFactors = FALSE)
assert_true(all(c("time_effect", "group_by_time", "within_subject_time_effect",
                  "timepoint_contrasts") %in% cli_design$hypothesis),
            "design table covers supported hypotheses")
cli_methods <- utils::read.delim(file.path(out_ref, "time_course_methods.tsv"),
                                 sep = "\t", header = TRUE, check.names = FALSE,
                                 stringsAsFactors = FALSE)
assert_true(any(grepl("limitation", cli_methods$key)) &&
              any(grepl("multiplicity", cli_methods$key)) &&
              identical(cli_methods$value[cli_methods$key == "padj_scope"],
                        "per_hypothesis"),
            "methods/assumptions/limitations documented")

# Global FDR CLI run: explicit padj_scope=global pools all hypotheses
out_global <- file.path(work, "results_global", "time_course")
raw_global <- modifyList(raw_gl, list(padj_scope = "global"))
run_global <- run_cli(out_global, ref_samples_path, ref_counts_path, raw_global,
                      file.path(work, "time_course_global.log"))
assert_true(run_global$status == 0,
            paste("global time_course CLI exit status:", run_global$status, "\n", run_global$log))
man_global <- jsonlite::fromJSON(file.path(out_global, "time_course.manifest.json"),
                                 simplifyVector = FALSE)
assert_true(identical(man_global$config$padj_scope, "global") &&
              identical(man_global$multiplicity$scope, "global") &&
              identical(man_global$thresholds$padj_scope, "global") &&
              identical(man_global$status, "ok"),
            "global scope recorded in manifest")
genes_global <- utils::read.delim(file.path(out_global, "time_course_genes.tsv"),
                                  sep = "\t", header = TRUE, check.names = FALSE,
                                  stringsAsFactors = FALSE)
ok_g <- genes_global$status == "ok" & is.finite(genes_global$p_value)
assert_true(isTRUE(all.equal(genes_global$padj[ok_g],
                             stats::p.adjust(genes_global$p_value[ok_g], method = "BH"),
                             tolerance = 1e-10)),
            "CLI global padj equals pooled BH across hypotheses")
assert_true(any(abs(genes_global$padj[ok_g] - cli_genes$padj[ok_g]) > 1e-12),
            "CLI global scope differs from per-hypothesis scope")
methods_global_cli <- utils::read.delim(file.path(out_global, "time_course_methods.tsv"),
                                        sep = "\t", header = TRUE, check.names = FALSE,
                                        stringsAsFactors = FALSE)
assert_true(identical(
  methods_global_cli$value[methods_global_cli$key == "padj_scope"], "global"
), "CLI methods record global scope")
html_global <- paste(readLines(file.path(out_global, "time_course_trajectories.html"),
                               warn = FALSE), collapse = "\n")
assert_true(grepl("global", html_global, fixed = TRUE) &&
              grepl("across all hypotheses pooled", html_global, fixed = TRUE),
            "global scope rendered in HTML report")

# Sparse + missing timepoint CLI run: explicit warning status and flags
out_sparse <- file.path(work, "results_sparse", "time_course")
raw_sparse <- list(
  time_column = "time_days", time_unit = "days",
  subject_column = "subject_id", group_column = "group",
  timepoint_order = c(0, 6, 12, 24),
  min_samples = 4L, min_samples_per_timepoint = 4L,
  min_replicates = 2L, min_timepoints = 2L, top_genes = 3L
)
run_sparse <- run_cli(out_sparse, sparse_samples_path, sparse_counts_path, raw_sparse,
                      file.path(work, "time_course_sparse.log"))
assert_true(run_sparse$status == 0,
            paste("sparse time_course CLI exit status:", run_sparse$status, "\n", run_sparse$log))
man_sparse <- jsonlite::fromJSON(file.path(out_sparse, "time_course.manifest.json"),
                                 simplifyVector = FALSE)
assert_true(identical(man_sparse$status, "ok_with_warnings"),
            "sparse/missing warnings change manifest status explicitly")
assert_true(man_sparse$metadata_summary$n_missing_timepoints == 1L &&
              man_sparse$metadata_summary$n_sparse_timepoints == 2L,
            "manifest records missing/sparse timepoints")
warn_codes <- vapply(man_sparse$warnings, function(w) as.character(w$code), character(1))
for (expected in c("time_course_missing_timepoint", "time_course_sparse_timepoint",
                   "time_course_missing_timepoint_group",
                   "time_course_sparse_timepoint_group")) {
  assert_true(expected %in% warn_codes, paste("manifest warning present:", expected))
}
assert_true(any(grepl("^time_course_sensitivity_", warn_codes)),
            "sparse design emits sensitivity warning code")
assert_true(man_sparse$sensitivity$n_warnings > 0L &&
              identical(man_sparse$sensitivity$inferential_support, "exploratory_only"),
            "sparse manifest marks inference exploratory")
sp_issues <- utils::read.delim(file.path(out_sparse, "time_course_issues.tsv"),
                               sep = "\t", header = TRUE, check.names = FALSE,
                               stringsAsFactors = FALSE)
assert_true(nrow(sp_issues) == 5L &&
              all(c("missing_timepoint", "sparse_timepoint",
                    "sparse_timepoint_group", "missing_timepoint_group") %in%
                    sp_issues$code),
            "issues table lists sparse/missing timepoints")
sp_traj <- utils::read.delim(file.path(out_sparse, "time_course_trajectories.tsv"),
                             sep = "\t", header = TRUE, check.names = FALSE,
                             stringsAsFactors = FALSE)
sp_traj_up <- sp_traj[sp_traj$gene_id == "GENE_UP", , drop = FALSE]
sp_b12 <- sp_traj_up[sp_traj_up$group == "B" & sp_traj_up$time_value == 12, , drop = FALSE]
assert_true(nrow(sp_b12) == 1L && isTRUE(sp_b12$missing) && sp_b12$n == 0L &&
              is.na(sp_b12$mean),
            "sparse CLI trajectories flag missing group x timepoint with NA")
sp_t24 <- sp_traj_up[sp_traj_up$time_value == 24, , drop = FALSE]
assert_true(nrow(sp_t24) == 2L && all(sp_t24$missing_timepoint) &&
              all(sp_t24$missing),
            "sparse CLI trajectories include requested missing timepoint")
sp_html <- paste(readLines(file.path(out_sparse, "time_course_trajectories.html"), warn = FALSE),
                 collapse = "\n")
assert_true(grepl("missing tp", sp_html, fixed = TRUE) &&
              grepl("sparse", sp_html, fixed = TRUE),
            "HTML marks missing/sparse timepoints explicitly")

cat("OK: time-course tests passed\n")
