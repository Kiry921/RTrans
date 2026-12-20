#!/usr/bin/env Rscript
# Tests for paired / repeated-measures study designs (issue #22).
# Covers synthetic complete paired, unbalanced/missing-pair, duplicate
# observation, confounded subject x condition and repeated-measures fixtures.
# Diagnostics (QC tables/flags/manifest) and modern_de design/contrasts are
# validated against independent base R references (stats::model.matrix,
# paired differences, lm() and manual contrast calculation).  No Bioconductor
# packages are required (modern_de runs with --features "").

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_paired_designs.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
qc_script <- file.path(root, "workflow", "scripts", "step_qc.R")
modern_script <- file.path(root, "workflow", "scripts", "step_modern_de.R")
stopifnot(file.exists(qc_script), file.exists(modern_script))

for (pkg in c("data.table", "ggplot2", "ggrepel", "jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

b64_json <- function(obj) {
  txt <- jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(txt)))
}

read_tsv <- function(path) {
  assert_true(file.exists(path), paste("missing TSV:", path))
  as.data.frame(data.table::fread(path, data.table = FALSE, check.names = FALSE,
                                  na.strings = "NA", showProgress = FALSE))
}

read_json <- function(path) {
  assert_true(file.exists(path), paste("missing JSON:", path))
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

has_warn <- function(w, code, target = NULL) {
  if (!is.data.frame(w) || !nrow(w)) return(FALSE)
  hit <- w$warning_code == code
  if (!is.null(target)) hit <- hit & grepl(target, w$target, fixed = TRUE)
  any(hit, na.rm = TRUE)
}

as_chr1 <- function(x) {
  if (is.null(x) || !length(x)) return("")
  v <- as.character(x)[1]
  if (is.na(v)) "" else v
}

write_counts <- function(work, name, sample_ids, n_genes = 12L) {
  d <- file.path(work, paste0("counts_", name))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  genes <- sprintf("G%02d", seq_len(n_genes))
  base <- 40 + seq_len(n_genes) * 9
  for (i in seq_along(sample_ids)) {
    s <- sample_ids[i]
    vals <- as.integer(round(base * (1 + 0.07 * ((i - 1L) %% 4L))))
    write.table(
      data.frame(genes, vals),
      file.path(d, paste0(s, ".txt")),
      sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
    )
  }
  d
}

run_qc <- function(work, name, samples_file, counts_dir, models = list(),
                   paired_cfg = NULL) {
  res_dir <- file.path(work, paste0("results_qc_", name))
  log_file <- file.path(work, paste0("log_qc_", name, ".txt"))
  args <- c(
    qc_script, "--root", root, "--results-dir", res_dir, "--species", "arabidopsis",
    "--samples", samples_file, "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--models-b64", b64_json(models),
    "--qc-b64", b64_json(list()),
    "--paired-b64", b64_json(if (is.null(paired_cfg)) list() else paired_cfg)
  )
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text, results = res_dir,
       qc = file.path(res_dir, "qc"))
}

run_modern <- function(work, name, model, samples_file, counts_dir,
                       model_spec = NULL, paired_cfg = NULL, features = "") {
  res_dir <- file.path(work, paste0("results_md_", name))
  log_file <- file.path(work, paste0("log_md_", name, ".txt"))
  spec <- if (is.null(model_spec)) list(name = model, slug = "test") else model_spec
  args <- c(
    modern_script, "--root", root, "--results-dir", res_dir,
    "--species", "arabidopsis", "--model", model, "--slug", "test",
    "--samples", samples_file, "--features", features, "--gene-sets", "none",
    "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--merge-separator", ",", "--fractional-policy", "reject",
    "--model-spec-b64", b64_json(spec),
    "--paired-b64", b64_json(if (is.null(paired_cfg)) list() else paired_cfg)
  )
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  modern_dir <- file.path(res_dir, "models", "test", "modern")
  list(
    status = status, log = log_text, results = res_dir,
    modern = modern_dir,
    manifest_path = file.path(modern_dir, "modern_de.manifest.json"),
    design_state_path = file.path(res_dir, ".modern_de_stages", "test", "design.rds")
  )
}

paired_spec <- list(
  name = "Condition", slug = "test",
  formula = "~ Subject + Condition",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  reference_levels = list(Condition = "control")
)

qc_model_spec <- function() {
  list(
    list(
      name = "Condition", slug = "condition", formula = "~ Subject + Condition",
      contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
      reference_levels = list(Condition = "control")
    )
  )
}

paired_cfg_paired <- list(
  subject_column = "Subject", condition_column = "Condition",
  design = "paired", subject_effect = "fixed"
)

# Independent reference: design matrix + within-subject contrast vector for
# a two-condition complete/unbalanced paired fixture using base R stats.
reference_paired <- function(sample_ids, subject, condition, ref_level = "control") {
  df <- data.frame(
    Subject = factor(subject),
    Condition = factor(condition, levels = c(ref_level, setdiff(sort(unique(condition)), ref_level))),
    row.names = sample_ids
  )
  X <- stats::model.matrix(~ Subject + Condition, data = df)
  row_num <- df[1, , drop = FALSE]; row_num$Condition <- factor("treatment", levels = levels(df$Condition))
  row_den <- df[1, , drop = FALSE]; row_den$Condition <- factor("control", levels = levels(df$Condition))
  X_num <- stats::model.matrix(~ Subject + Condition, data = row_num)
  X_den <- stats::model.matrix(~ Subject + Condition, data = row_den)
  cv <- X_num[1, colnames(X), drop = TRUE] - X_den[1, colnames(X), drop = TRUE]
  cv <- as.numeric(cv); names(cv) <- colnames(X)
  list(df = df, X = X, contrast = cv)
}

work <- tempfile("rtrans_paired_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)

# ===========================================================================
# 1. Complete paired design (4 subjects x 2 conditions = 8 samples)
# ===========================================================================
samples_complete <- data.frame(
  "Sample names" = sprintf("S%d", 1:8),
  Subject = rep(sprintf("Subj%d", 1:4), each = 2),
  Condition = rep(c("control", "treatment"), times = 4),
  Group = rep(c("A", "A", "B", "B"), each = 2),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_complete_file <- file.path(work, "samples_complete.tsv")
write_tsv(samples_complete, samples_complete_file)
counts_complete <- write_counts(work, "complete", samples_complete[["Sample names"]])

models_complete <- c(qc_model_spec(), list(
  list(name = "Condition unpaired opt-out", slug = "unpaired_opt_out",
       formula = "~ Condition", paired = FALSE),
  list(name = "Paired missing subject", slug = "invalid_paired",
       formula = "~ Condition", paired = TRUE,
       contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"))
))
qc_complete <- run_qc(work, "complete", samples_complete_file, counts_complete,
                      models = models_complete, paired_cfg = paired_cfg_paired)
assert_true(qc_complete$status == 0, paste("complete paired QC failed:", qc_complete$log))

for (f in c("paired_design.tsv", "paired_subjects.tsv", "paired_confounding.tsv")) {
  assert_true(file.exists(file.path(qc_complete$qc, f)), paste("missing paired QC output:", f))
}
pd <- read_tsv(file.path(qc_complete$qc, "paired_design.tsv"))
assert_true(nrow(pd) == 1L, "paired_design.tsv has one summary row when configured")
pdr <- pd[1, , drop = FALSE]
assert_true(identical(as.character(pdr$subject_column), "Subject"), "subject_column recorded")
assert_true(identical(as.character(pdr$condition_column), "Condition"), "condition_column recorded")
assert_true(identical(as.character(pdr$requested_design), "paired"), "requested design recorded")
assert_true(identical(as.character(pdr$observed_design), "paired"), "observed design inferred paired")
assert_true(as.integer(pdr$n_subjects) == 4L, "4 subjects summarised")
assert_true(as.integer(pdr$n_conditions) == 2L, "2 conditions summarised")
assert_true(as.integer(pdr$n_missing_pair_cells) == 0L, "no missing pairs in complete fixture")
assert_true(as.integer(pdr$n_duplicate_cells) == 0L, "no duplicate cells in complete fixture")
assert_true(as.integer(pdr$n_subjects_missing_pair) == 0L, "no subjects with missing pair")
assert_true(isTRUE(as.logical(pdr$complete_paired)), "complete paired design flag TRUE")
assert_true(isTRUE(as.logical(pdr$balanced)), "complete paired design balanced")
assert_true(!isTRUE(as.logical(pdr$repeated_measures)), "complete paired not repeated measures")
assert_true(!isTRUE(as.logical(pdr$subject_condition_confounded)), "no subject-condition confounding")
assert_true(identical(as.character(pdr$status), "ok"), "complete paired status ok")
assert_true(grepl("paired", as.character(pdr$issues), fixed = TRUE) == FALSE,
            "complete paired has no issues listed")

ps <- read_tsv(file.path(qc_complete$qc, "paired_subjects.tsv"))
assert_true(nrow(ps) == 4L, "per-subject table has 4 subjects")
assert_true(all(ps$status == "complete"), "all subjects complete")
assert_true(all(as.integer(ps$n_observations) == 2L), "each subject observed twice")
assert_true(all(ps$conditions == "control;treatment"), "each subject has both conditions")

pc <- read_tsv(file.path(qc_complete$qc, "paired_confounding.tsv"))
row_cond_conf <- pc[pc$variable == "Condition", , drop = FALSE]
assert_true(nrow(row_cond_conf) == 1L && identical(as.character(row_cond_conf$status[1]), "none"),
            "Condition not confounded with subject in complete paired fixture")
row_group_conf <- pc[pc$variable == "Group", , drop = FALSE]
assert_true(nrow(row_group_conf) == 1L && identical(as.character(row_group_conf$status[1]), "complete"),
            "between-subject Group is nested within subjects (reported as complete nesting)")

warn_complete <- read_tsv(file.path(qc_complete$qc, "warning_summary.tsv"))
assert_true(!has_warn(warn_complete, "paired_missing_pair"), "no missing-pair flag in complete fixture")
assert_true(!has_warn(warn_complete, "paired_duplicate_observation"), "no duplicate flag in complete fixture")
assert_true(!has_warn(warn_complete, "paired_subject_condition_confounded"),
            "no subject-condition confounding flag in complete fixture")
assert_true(has_warn(warn_complete, "paired_subject_variable_nested", "Group"),
            "between-subject variable nesting reported")
assert_true(!has_warn(warn_complete, "paired_subject_omitted", "condition ["),
            "paired condition model does not warn about omitted subject")

pair_sum <- read_tsv(file.path(qc_complete$qc, "pairing_summary.tsv"))
row_subj_pair <- pair_sum[pair_sum$column == "Subject", , drop = FALSE]
assert_true(nrow(row_subj_pair) == 1L && isTRUE(as.logical(row_subj_pair$configured_pairing[1])),
            "Subject marked as configured pairing column")

design_complete <- read_tsv(file.path(qc_complete$qc, "design_rank.tsv"))
row_cond_design <- design_complete[design_complete$slug == "condition", , drop = FALSE]
assert_true(nrow(row_cond_design) == 1L, "paired Condition design row present")
assert_true(isTRUE(as.logical(row_cond_design$paired[1])), "paired flag set in design_rank.tsv")
assert_true(identical(as.character(row_cond_design$subject_column[1]), "Subject"),
            "design_rank records subject_column")
assert_true(as.integer(row_cond_design$n_subjects[1]) == 4L, "design_rank records n_subjects")
assert_true(identical(as.character(row_cond_design$subject_effect[1]), "fixed"),
            "design_rank records fixed subject effect")
assert_true(!isTRUE(as.logical(row_cond_design$rank_deficient[1])), "paired design full rank")
assert_true(identical(as.character(row_cond_design$effect_status[1]), "ok"),
            "paired contrast effect_status ok")
assert_true(identical(as.character(row_cond_design$paired_status[1]), "ok"),
            "paired_status ok for complete paired model")
row_optout <- design_complete[design_complete$slug == "unpaired_opt_out", , drop = FALSE]
assert_true(nrow(row_optout) == 1L && !isTRUE(as.logical(row_optout$paired[1])),
            "paired: false model treated as unpaired")
assert_true(identical(as.character(row_optout$paired_status[1]), "not_paired"),
            "unpaired opt-out paired_status recorded")
row_invalid_pair <- design_complete[design_complete$slug == "invalid_paired", , drop = FALSE]
assert_true(nrow(row_invalid_pair) == 1L &&
              identical(as.character(row_invalid_pair$status[1]), "invalid_paired_spec"),
            "paired: true with formula omitting subject flagged invalid_paired_spec")
assert_true(has_warn(warn_complete, "design_paired_spec_invalid", "invalid_paired"),
            "invalid paired spec warning emitted")
assert_true(!has_warn(warn_complete, "design_rank_deficient", "condition"),
            "complete paired model has no rank deficiency flag")
assert_true(!has_warn(warn_complete, "design_effect_not_estimable", "condition"),
            "complete paired model has no non-estimable effect flag")

qc_complete_manifest <- read_json(file.path(qc_complete$qc, "qc.manifest.json"))
assert_true(isTRUE(qc_complete_manifest$paired$configured), "QC manifest records paired configured")
assert_true(identical(as_chr1(qc_complete_manifest$paired$subject_column), "Subject"),
            "QC manifest records paired subject_column")
assert_true(identical(as_chr1(qc_complete_manifest$paired$status), "ok"),
            "QC manifest records paired status ok")
assert_true(isTRUE(qc_complete_manifest$paired$complete_paired),
            "QC manifest records complete_paired")
assert_true("paired_design.tsv" %in% as.character(unlist(qc_complete_manifest$files)),
            "QC manifest lists paired_design.tsv")

html_complete <- paste(readLines(file.path(qc_complete$qc, "qc_report.html"), warn = FALSE),
                       collapse = "\n")
assert_true(grepl("Paired and repeated-measures design diagnostics", html_complete, fixed = TRUE),
            "QC HTML report has paired diagnostics section")

# ---- modern_de design stage on complete paired fixture --------------------
md_complete <- run_modern(work, "complete", "Condition", samples_complete_file,
                          counts_complete, model_spec = paired_spec,
                          paired_cfg = paired_cfg_paired)
assert_true(md_complete$status == 0, paste("complete paired modern_de failed:", md_complete$log))
m_complete <- read_json(md_complete$manifest_path)
assert_true(grepl("Subject", as_chr1(m_complete$design_formula), fixed = TRUE) &&
              grepl("Condition", as_chr1(m_complete$design_formula), fixed = TRUE),
            "paired design formula includes Subject and Condition")
assert_true(isTRUE(m_complete$paired$paired_model), "manifest records paired_model TRUE")
assert_true(isTRUE(m_complete$paired$subject_included), "manifest records subject included")
assert_true(identical(as_chr1(m_complete$paired$subject_effect), "fixed"),
            "manifest records fixed subject effect")
assert_true(isTRUE(m_complete$paired$complete_paired), "manifest records complete_paired")
assert_true(identical(as_chr1(m_complete$paired$status), "ok"), "manifest paired status ok")
assert_true(isTRUE(m_complete$paired$effect_estimable), "manifest records effect_estimable TRUE")
assert_true(as.integer(m_complete$paired$n_subjects) == 4L, "manifest records n_subjects 4")
assert_true("Conditiontreatment" %in% as.character(unlist(m_complete$design_columns)),
            "paired design columns include Condition treatment coefficient")

state_complete <- readRDS(md_complete$design_state_path)
ref_complete <- reference_paired(samples_complete[["Sample names"]],
                                  samples_complete$Subject, samples_complete$Condition)
assert_true(identical(colnames(state_complete$design), colnames(ref_complete$X)),
            "RTrans design columns match independent model.matrix reference")
assert_true(isTRUE(all.equal(unname(state_complete$design),
                             unname(ref_complete$X[rownames(state_complete$design), colnames(ref_complete$X), drop = FALSE]),
                             tolerance = 1e-12, check.attributes = FALSE)),
            "RTrans design matrix equals independent model.matrix reference")
assert_true(identical(names(state_complete$contrast_vec), names(ref_complete$contrast)),
            "contrast vector names match reference design columns")
assert_true(isTRUE(all.equal(as.numeric(state_complete$contrast_vec[names(ref_complete$contrast)]),
                             as.numeric(ref_complete$contrast),
                             tolerance = 1e-12, check.attributes = FALSE)),
            "paired contrast vector matches manual model.matrix difference")
assert_true(abs(state_complete$contrast_vec[["Conditiontreatment"]] - 1) < 1e-12,
            "paired Condition contrast is +1 on Condition treatment coefficient")
assert_true(all(abs(state_complete$contrast_vec[setdiff(names(state_complete$contrast_vec), "Conditiontreatment")]) < 1e-12),
            "subject fixed effects cancel in paired contrast vector")
assert_true(isTRUE(m_complete$effect_estimable), "design effect estimable in full-rank paired design")

# Independent numerical reference: synthetic response with subject effects
y_complete <- c(10.1, 12.6, 20.4, 22.8, 30.0, 32.7, 40.9, 43.4)
ref_df_complete <- ref_complete$df
ref_fit_complete <- stats::lm(y_complete ~ Subject + Condition, data = ref_df_complete)
unpaired_fit_complete <- stats::lm(y_complete ~ Condition, data = ref_df_complete)
paired_est_complete <- unname(stats::coef(ref_fit_complete)["Conditiontreatment"])
manual_est_complete <- mean(
  y_complete[ref_df_complete$Condition == "treatment"] -
    y_complete[ref_df_complete$Condition == "control"]
)
assert_true(abs(paired_est_complete - manual_est_complete) < 1e-12,
            "paired lm estimate equals manual mean within-subject difference")
contrast_est_complete <- sum(ref_complete$contrast * stats::coef(ref_fit_complete)[names(ref_complete$contrast)])
assert_true(abs(contrast_est_complete - paired_est_complete) < 1e-12,
            "manual paired contrast estimate equals independent lm coefficient")
t_paired <- summary(ref_fit_complete)$coefficients["Conditiontreatment", "t value"]
t_unpaired <- summary(unpaired_fit_complete)$coefficients["Conditiontreatment", "t value"]
assert_true(t_paired > t_unpaired,
            "paired model t-statistic exceeds unpaired model when subject effects are large")
assert_true(abs(unname(stats::coef(unpaired_fit_complete)["Conditiontreatment"]) - paired_est_complete) < 1e-12,
            "balanced complete paired and unpaired point estimates agree")
# RTrans contrast applied to independent lm coefficients equals reference estimate.
rtrans_est_complete <- sum(state_complete$contrast_vec[names(stats::coef(ref_fit_complete))] *
                             stats::coef(ref_fit_complete))
assert_true(abs(rtrans_est_complete - paired_est_complete) < 1e-12,
            "RTrans contrast vector applied to independent lm coefficients equals reference estimate")

# ===========================================================================
# 2. Unbalanced / missing-pair paired design
# ===========================================================================
samples_unbal <- data.frame(
  "Sample names" = sprintf("U%d", 1:7),
  Subject = c("Subj1", "Subj1", "Subj2", "Subj2", "Subj3", "Subj3", "Subj4"),
  Condition = c("control", "treatment", "control", "treatment",
                "control", "treatment", "control"),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_unbal_file <- file.path(work, "samples_unbal.tsv")
write_tsv(samples_unbal, samples_unbal_file)
counts_unbal <- write_counts(work, "unbal", samples_unbal[["Sample names"]])

qc_unbal <- run_qc(work, "unbal", samples_unbal_file, counts_unbal,
                   models = qc_model_spec(), paired_cfg = paired_cfg_paired)
assert_true(qc_unbal$status == 0, paste("unbalanced paired QC failed:", qc_unbal$log))
pd_u <- read_tsv(file.path(qc_unbal$qc, "paired_design.tsv"))
pdr_u <- pd_u[1, , drop = FALSE]
assert_true(as.integer(pdr_u$n_subjects) == 4L && as.integer(pdr_u$n_conditions) == 2L,
            "unbalanced fixture summary dimensions")
assert_true(as.integer(pdr_u$n_missing_pair_cells) == 1L, "one missing pair cell recorded")
assert_true(as.integer(pdr_u$n_subjects_missing_pair) == 1L, "one subject with missing pair")
assert_true(!isTRUE(as.logical(pdr_u$complete_paired)), "unbalanced fixture complete_paired FALSE")
assert_true(!isTRUE(as.logical(pdr_u$balanced)), "unbalanced fixture balanced FALSE")
assert_true(identical(as.character(pdr_u$status), "unbalanced"),
            "unbalanced fixture status unbalanced")
ps_u <- read_tsv(file.path(qc_unbal$qc, "paired_subjects.tsv"))
row_subj4 <- ps_u[ps_u$subject == "Subj4", , drop = FALSE]
assert_true(nrow(row_subj4) == 1L &&
              identical(as.character(row_subj4$status[1]), "missing_pair") &&
              identical(as.character(row_subj4$missing_conditions[1]), "treatment"),
            "Subj4 marked missing treatment pair")
warn_u <- read_tsv(file.path(qc_unbal$qc, "warning_summary.tsv"))
assert_true(has_warn(warn_u, "paired_missing_pair", "Subject=Subj4"),
            "missing pair warning emitted for Subj4")
assert_true(has_warn(warn_u, "paired_unbalanced", "Subject"),
            "global paired_unbalanced warning emitted")
assert_true(has_warn(warn_u, "paired_partial_confounding", "Subject ~ Condition"),
            "partial subject-condition confounding warning emitted")
pc_u <- read_tsv(file.path(qc_unbal$qc, "paired_confounding.tsv"))
row_cond_u <- pc_u[pc_u$variable == "Condition", , drop = FALSE]
assert_true(identical(as.character(row_cond_u$status[1]), "partial"),
            "unbalanced condition is partially confounded with subject")
assert_true(abs(as.numeric(row_cond_u$fraction_subjects_single_level[1]) - 0.25) < 1e-12,
            "partial confounding fraction recorded as 0.25")
design_u <- read_tsv(file.path(qc_unbal$qc, "design_rank.tsv"))
row_cond_u <- design_u[design_u$slug == "condition", , drop = FALSE]
assert_true(isTRUE(as.logical(row_cond_u$paired[1])) &&
              !isTRUE(as.logical(row_cond_u$rank_deficient[1])) &&
              identical(as.character(row_cond_u$paired_status[1]), "unbalanced"),
            "unbalanced paired model remains full rank with paired_status unbalanced")

md_unbal <- run_modern(work, "unbal", "Condition", samples_unbal_file,
                       counts_unbal, model_spec = paired_spec,
                       paired_cfg = paired_cfg_paired)
assert_true(md_unbal$status == 0, paste("unbalanced paired modern_de failed:", md_unbal$log))
m_unbal <- read_json(md_unbal$manifest_path)
assert_true(identical(as_chr1(m_unbal$paired$status), "unbalanced"),
            "unbalanced manifest paired status")
assert_true(as.integer(m_unbal$paired$n_missing_pair_cells) == 1L,
            "unbalanced manifest records one missing pair cell")
assert_true(as.integer(m_unbal$paired$n_subjects_missing_pair) == 1L,
            "unbalanced manifest records one subject missing pair")
assert_true(isTRUE(m_unbal$paired$effect_estimable), "unbalanced paired effect estimable")
state_unbal <- readRDS(md_unbal$design_state_path)
ref_unbal <- reference_paired(samples_unbal[["Sample names"]],
                              samples_unbal$Subject, samples_unbal$Condition)
assert_true(isTRUE(all.equal(unname(state_unbal$design),
                             unname(ref_unbal$X[rownames(state_unbal$design), colnames(ref_unbal$X), drop = FALSE]),
                             tolerance = 1e-12, check.attributes = FALSE)),
            "unbalanced RTrans design equals independent model.matrix reference")
assert_true(isTRUE(all.equal(as.numeric(state_unbal$contrast_vec[names(ref_unbal$contrast)]),
                             as.numeric(ref_unbal$contrast),
                             tolerance = 1e-12, check.attributes = FALSE)),
            "unbalanced RTrans contrast equals manual reference")

# Synthetic subject baselines make the unpaired estimate strongly biased when
# a pair is missing; the subject-adjusted paired estimate must differ from the
# unpaired estimate and recover the true within-subject effect (2).
y_unbal <- c(0, 2, 10, 12, 20, 22, 100)
ref_df_unbal <- ref_unbal$df
ref_fit_unbal <- stats::lm(y_unbal ~ Subject + Condition, data = ref_df_unbal)
unpaired_fit_unbal <- stats::lm(y_unbal ~ Condition, data = ref_df_unbal)
paired_est_unbal <- unname(stats::coef(ref_fit_unbal)["Conditiontreatment"])
unpaired_est_unbal <- unname(stats::coef(unpaired_fit_unbal)["Conditiontreatment"])
assert_true(abs(paired_est_unbal - 2) < 1e-12,
            "paired model recovers true within-subject effect 2 in unbalanced fixture")
assert_true(abs(paired_est_unbal - unpaired_est_unbal) > 10,
            "paired effect differs strongly from naive unpaired estimate in unbalanced fixture")
rtrans_est_unbal <- sum(state_unbal$contrast_vec[names(stats::coef(ref_fit_unbal))] *
                          stats::coef(ref_fit_unbal))
assert_true(abs(rtrans_est_unbal - paired_est_unbal) < 1e-12,
            "RTrans contrast estimate equals independent paired lm estimate")

# ===========================================================================
# 3. Duplicate observations (same subject x condition cell)
# ===========================================================================
samples_dup <- rbind(
  samples_complete[, c("Sample names", "Subject", "Condition")],
  data.frame("Sample names" = "S9", Subject = "Subj1", Condition = "treatment",
             check.names = FALSE, stringsAsFactors = FALSE)
)
samples_dup_file <- file.path(work, "samples_dup.tsv")
write_tsv(samples_dup, samples_dup_file)
counts_dup <- write_counts(work, "dup", samples_dup[["Sample names"]])

qc_dup <- run_qc(work, "dup", samples_dup_file, counts_dup,
                 models = qc_model_spec(), paired_cfg = paired_cfg_paired)
assert_true(qc_dup$status == 0, paste("duplicate paired QC failed:", qc_dup$log))
pd_d <- read_tsv(file.path(qc_dup$qc, "paired_design.tsv"))[1, , drop = FALSE]
assert_true(as.integer(pd_d$n_duplicate_cells) == 1L, "one duplicate subject x condition cell")
assert_true(as.integer(pd_d$n_duplicate_samples) == 2L, "two samples in duplicate cell")
assert_true(identical(as.character(pd_d$status), "duplicate_observations"),
            "duplicate fixture status duplicate_observations")
assert_true(grepl("duplicate_observations", as.character(pd_d$issues), fixed = TRUE),
            "duplicate issue recorded")
assert_true(identical(as.character(pd_d$observed_design), "repeated_measures"),
            "3 observations for one subject inferred as repeated_measures")
ps_d <- read_tsv(file.path(qc_dup$qc, "paired_subjects.tsv"))
row_subj1_d <- ps_d[ps_d$subject == "Subj1", , drop = FALSE]
assert_true(identical(as.character(row_subj1_d$status[1]), "duplicate_observation"),
            "Subj1 marked duplicate_observation")
assert_true(identical(as.character(row_subj1_d$duplicate_conditions[1]), "treatment"),
            "duplicate condition treatment recorded")
warn_d <- read_tsv(file.path(qc_dup$qc, "warning_summary.tsv"))
assert_true(has_warn(warn_d, "paired_duplicate_observation", "Subject=Subj1:treatment"),
            "duplicate observation warning emitted")
assert_true(has_warn(warn_d, "paired_design_mismatch", "Subject"),
            "design mismatch (paired requested vs repeated_measures observed) flagged")
design_d <- read_tsv(file.path(qc_dup$qc, "design_rank.tsv"))
row_d <- design_d[design_d$slug == "condition", , drop = FALSE]
assert_true(isTRUE(as.logical(row_d$paired[1])) &&
              !isTRUE(as.logical(row_d$rank_deficient[1])),
            "duplicate cell design remains full rank")
assert_true(identical(as.character(row_d$paired_status[1]), "duplicate_observations"),
            "design paired_status duplicate_observations")

md_dup <- run_modern(work, "dup", "Condition", samples_dup_file, counts_dup,
                     model_spec = paired_spec, paired_cfg = paired_cfg_paired)
assert_true(md_dup$status == 0, paste("duplicate paired modern_de failed:", md_dup$log))
m_dup <- read_json(md_dup$manifest_path)
assert_true(identical(as_chr1(m_dup$paired$status), "duplicate_observations"),
            "manifest records duplicate_observations status")
assert_true(as.integer(m_dup$paired$n_duplicate_cells) == 1L &&
              as.integer(m_dup$paired$n_duplicate_samples) == 2L,
            "manifest records duplicate cell/sample counts")
assert_true(isTRUE(m_dup$paired$effect_estimable),
            "duplicate-cell paired effect still estimable with replicates")
assert_true(length(m_dup$paired$diagnostic_warnings) >= 1L,
            "manifest lists paired diagnostic warnings")
assert_true(grepl("Duplicate observation", md_dup$log, fixed = TRUE),
            "duplicate observation logged during design stage")

# ===========================================================================
# 4. Confounding: subject nested in condition (no within-subject variation)
# ===========================================================================
samples_conf <- data.frame(
  "Sample names" = sprintf("C%d", 1:4),
  Subject = c("Subj1", "Subj2", "Subj3", "Subj4"),
  Condition = c("control", "control", "treatment", "treatment"),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_conf_file <- file.path(work, "samples_conf.tsv")
write_tsv(samples_conf, samples_conf_file)
counts_conf <- write_counts(work, "conf", samples_conf[["Sample names"]])

qc_conf <- run_qc(work, "conf", samples_conf_file, counts_conf,
                  models = qc_model_spec(), paired_cfg = paired_cfg_paired)
assert_true(qc_conf$status == 0, paste("confounded paired QC failed:", qc_conf$log))
pd_c <- read_tsv(file.path(qc_conf$qc, "paired_design.tsv"))[1, , drop = FALSE]
assert_true(isTRUE(as.logical(pd_c$subject_condition_confounded)),
            "subject-condition complete confounding detected")
assert_true(identical(as.character(pd_c$subject_condition_confounding_status), "complete"),
            "subject_condition_confounding_status complete")
assert_true(identical(as.character(pd_c$observed_design), "no_repeats"),
            "confounded fixture has no repeated subjects")
assert_true(identical(as.character(pd_c$status), "confounded"),
            "confounded fixture summary status confounded")
assert_true(as.integer(pd_c$n_missing_pair_cells) == 4L,
            "each single-condition subject misses one condition level")
conf_df <- read_tsv(file.path(qc_conf$qc, "paired_confounding.tsv"))
row_cond_c <- conf_df[conf_df$variable == "Condition", , drop = FALSE]
assert_true(identical(as.character(row_cond_c$status[1]), "complete") &&
              abs(as.numeric(row_cond_c$fraction_subjects_single_level[1]) - 1) < 1e-12,
            "confounding table records complete fraction 1")
warn_c <- read_tsv(file.path(qc_conf$qc, "warning_summary.tsv"))
assert_true(has_warn(warn_c, "paired_subject_condition_confounded", "Subject ~ Condition"),
            "complete subject-condition confounding warning emitted")
design_c <- read_tsv(file.path(qc_conf$qc, "design_rank.tsv"))
row_c <- design_c[design_c$slug == "condition", , drop = FALSE]
assert_true(isTRUE(as.logical(row_c$rank_deficient[1])),
            "confounded paired design is rank-deficient")
assert_true(identical(as.character(row_c$effect_status[1]), "non_estimable"),
            "confounded paired contrast marked non_estimable")
assert_true(has_warn(warn_c, "design_effect_not_estimable", "Condition"),
            "non-estimable effect warning emitted")
assert_true(identical(as.character(row_c$paired_status[1]), "rank_deficient"),
            "design paired_status rank_deficient")

md_conf <- run_modern(work, "conf", "Condition", samples_conf_file, counts_conf,
                      model_spec = paired_spec, paired_cfg = paired_cfg_paired)
assert_true(md_conf$status != 0, "confounded paired modern_de must fail explicitly")
assert_true(grepl("rank-deficient", md_conf$log, fixed = TRUE),
            "confounded modern_de error mentions rank deficiency")
assert_true(grepl("subject_column", md_conf$log, fixed = TRUE),
            "confounded modern_de error mentions subject_column")
assert_true(!file.exists(md_conf$manifest_path),
            "failed confounded modern_de must not write final manifest")

# ===========================================================================
# 5. Repeated measures (3 subjects x 3 timepoints = 9 samples)
# ===========================================================================
samples_rep <- data.frame(
  "Sample names" = sprintf("R%d", 1:9),
  Subject = rep(sprintf("Subj%d", 1:3), each = 3),
  Time = rep(c("t0", "t1", "t2"), times = 3),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_rep_file <- file.path(work, "samples_rep.tsv")
write_tsv(samples_rep, samples_rep_file)
counts_rep <- write_counts(work, "rep", samples_rep[["Sample names"]])
paired_cfg_rep <- list(
  subject_column = "Subject", condition_column = "Time",
  design = "repeated_measures", subject_effect = "fixed"
)
models_rep <- list(list(
  name = "Time", slug = "time", formula = "~ Subject + Time",
  contrast = list(factor = "Time", numerator = "t2", denominator = "t0"),
  reference_levels = list(Time = "t0")
))
qc_rep <- run_qc(work, "rep", samples_rep_file, counts_rep,
                 models = models_rep, paired_cfg = paired_cfg_rep)
assert_true(qc_rep$status == 0, paste("repeated-measures QC failed:", qc_rep$log))
pd_r <- read_tsv(file.path(qc_rep$qc, "paired_design.tsv"))[1, , drop = FALSE]
assert_true(as.integer(pd_r$n_subjects) == 3L && as.integer(pd_r$n_conditions) == 3L,
            "repeated measures summary dimensions")
assert_true(identical(as.character(pd_r$observed_design), "repeated_measures"),
            "observed_design repeated_measures")
assert_true(isTRUE(as.logical(pd_r$repeated_measures)) &&
              isTRUE(as.logical(pd_r$complete_repeated_measures)),
            "repeated measures complete flags TRUE")
assert_true(isTRUE(as.logical(pd_r$balanced)) &&
              !isTRUE(as.logical(pd_r$complete_paired)),
            "repeated measures balanced but not simple paired")
assert_true(identical(as.character(pd_r$status), "ok"),
            "complete repeated measures status ok")
warn_r <- read_tsv(file.path(qc_rep$qc, "warning_summary.tsv"))
assert_true(!has_warn(warn_r, "paired_missing_pair") &&
              !has_warn(warn_r, "paired_duplicate_observation") &&
              !has_warn(warn_r, "paired_subject_condition_confounded"),
            "complete repeated measures has no paired completeness/confounding warnings")
design_r <- read_tsv(file.path(qc_rep$qc, "design_rank.tsv"))
row_r <- design_r[design_r$slug == "time", , drop = FALSE]
assert_true(isTRUE(as.logical(row_r$paired[1])) &&
              !isTRUE(as.logical(row_r$rank_deficient[1])) &&
              identical(as.character(row_r$effect_status[1]), "ok") &&
              identical(as.character(row_r$paired_status[1]), "ok"),
            "repeated-measures model design full rank and effect ok")
assert_true(grepl("t2 vs t0", as.character(row_r$effect_description[1]), fixed = TRUE),
            "repeated-measures contrast description recorded")

time_spec <- list(
  name = "Time", slug = "test", formula = "~ Subject + Time",
  contrast = list(factor = "Time", numerator = "t2", denominator = "t0"),
  reference_levels = list(Time = "t0")
)
md_rep <- run_modern(work, "rep", "Time", samples_rep_file, counts_rep,
                     model_spec = time_spec, paired_cfg = paired_cfg_rep)
assert_true(md_rep$status == 0, paste("repeated-measures modern_de failed:", md_rep$log))
m_rep <- read_json(md_rep$manifest_path)
assert_true(isTRUE(m_rep$paired$paired_model) &&
              isTRUE(m_rep$paired$repeated_measures) &&
              isTRUE(m_rep$paired$complete_repeated_measures) &&
              identical(as_chr1(m_rep$paired$status), "ok") &&
              isTRUE(m_rep$paired$effect_estimable),
            "repeated-measures manifest records paired/repeated design and estimability")
state_rep <- readRDS(md_rep$design_state_path)
ref_df_rep <- data.frame(
  Subject = factor(samples_rep$Subject),
  Time = factor(samples_rep$Time, levels = c("t0", "t1", "t2")),
  row.names = samples_rep[["Sample names"]]
)
ref_X_rep <- stats::model.matrix(~ Subject + Time, data = ref_df_rep)
assert_true(isTRUE(all.equal(unname(state_rep$design),
                             unname(ref_X_rep[rownames(state_rep$design), colnames(ref_X_rep), drop = FALSE]),
                             tolerance = 1e-12, check.attributes = FALSE)),
            "repeated-measures design equals independent model.matrix reference")
row_num_r <- ref_df_rep[1, , drop = FALSE]; row_num_r$Time <- factor("t2", levels = levels(ref_df_rep$Time))
row_den_r <- ref_df_rep[1, , drop = FALSE]; row_den_r$Time <- factor("t0", levels = levels(ref_df_rep$Time))
ref_cv_rep <- as.numeric(stats::model.matrix(~ Subject + Time, row_num_r)[1, colnames(ref_X_rep)] -
                           stats::model.matrix(~ Subject + Time, row_den_r)[1, colnames(ref_X_rep)])
names(ref_cv_rep) <- colnames(ref_X_rep)
assert_true(isTRUE(all.equal(as.numeric(state_rep$contrast_vec[names(ref_cv_rep)]),
                             as.numeric(ref_cv_rep),
                             tolerance = 1e-12, check.attributes = FALSE)),
            "repeated-measures contrast vector equals manual reference")
base_by_subj <- c(Subj1 = 5, Subj2 = 10, Subj3 = 15)
time_eff <- c(t0 = 0, t1 = 1, t2 = 3)
noise_mat <- rbind(c(0.1, -0.1, 0.0), c(-0.1, 0.2, -0.1), c(0.0, -0.1, 0.1))
y_rep <- as.numeric(mapply(function(s, t, i) {
  base_by_subj[[s]] + time_eff[[t]] + noise_mat[i, match(t, c("t0", "t1", "t2"))]
}, samples_rep$Subject, samples_rep$Time, rep(1:3, each = 3)))
ref_fit_rep <- stats::lm(y_rep ~ Subject + Time, data = ref_df_rep)
assert_true(abs(unname(stats::coef(ref_fit_rep)["Timet2"]) - 3) < 1e-12,
            "independent repeated-measures lm recovers t2 vs t0 effect 3")
rtrans_est_rep <- sum(state_rep$contrast_vec[names(stats::coef(ref_fit_rep))] *
                        stats::coef(ref_fit_rep))
assert_true(abs(rtrans_est_rep - 3) < 1e-12,
            "RTrans repeated-measures contrast recovers t2 vs t0 effect 3")

# ===========================================================================
# 6. Explicit errors: missing subject ID, paired flags, subject contrast
# ===========================================================================
samples_missing_subj <- samples_complete
samples_missing_subj$Subject[2] <- ""
samples_missing_subj_file <- file.path(work, "samples_missing_subj.tsv")
write_tsv(samples_missing_subj, samples_missing_subj_file)

qc_missing_subj <- run_qc(work, "missing_subj", samples_missing_subj_file, counts_complete,
                          models = qc_model_spec(), paired_cfg = paired_cfg_paired)
assert_true(qc_missing_subj$status == 0, paste("missing-subject QC failed:", qc_missing_subj$log))
pd_ms <- read_tsv(file.path(qc_missing_subj$qc, "paired_design.tsv"))[1, , drop = FALSE]
assert_true(as.integer(pd_ms$n_missing_subject_ids) == 1L,
            "missing subject ID counted in paired summary")
assert_true(identical(as.character(pd_ms$status), "invalid_subject_ids"),
            "missing subject ID status invalid_subject_ids")
warn_ms <- read_tsv(file.path(qc_missing_subj$qc, "warning_summary.tsv"))
assert_true(has_warn(warn_ms, "paired_subject_missing", "S2"),
            "missing subject ID warning emitted with sample name")

md_missing_subj <- run_modern(work, "missing_subj", "Condition", samples_missing_subj_file,
                              counts_complete, model_spec = paired_spec,
                              paired_cfg = paired_cfg_paired)
assert_true(md_missing_subj$status != 0, "modern_de must fail on missing subject IDs")
assert_true(grepl("missing/invalid subject ID", md_missing_subj$log, fixed = TRUE),
            "modern_de missing subject error explicit")
assert_true(!file.exists(md_missing_subj$manifest_path),
            "failed missing-subject run must not write manifest")

spec_paired_true_no_subject <- paired_spec
spec_paired_true_no_subject$formula <- "~ Condition"
spec_paired_true_no_subject$paired <- TRUE
md_true_no_subj <- run_modern(work, "true_no_subj", "Condition", samples_complete_file,
                              counts_complete, model_spec = spec_paired_true_no_subject,
                              paired_cfg = paired_cfg_paired)
assert_true(md_true_no_subj$status != 0,
            "paired: true with formula omitting subject must fail")
assert_true(grepl("paired: true", md_true_no_subj$log, fixed = TRUE) &&
              grepl("subject_column", md_true_no_subj$log, fixed = TRUE),
            "paired: true omission error mentions subject_column")

spec_unpaired_opt_out <- list(
  name = "Condition", slug = "test", formula = "~ Condition", paired = FALSE,
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  reference_levels = list(Condition = "control")
)
md_optout <- run_modern(work, "optout", "Condition", samples_complete_file, counts_complete,
                        model_spec = spec_unpaired_opt_out, paired_cfg = paired_cfg_paired)
assert_true(md_optout$status == 0, paste("paired: false opt-out failed:", md_optout$log))
m_optout <- read_json(md_optout$manifest_path)
assert_true(isTRUE(m_optout$paired$configured) &&
              !isTRUE(m_optout$paired$paired_model) &&
              !isTRUE(m_optout$paired$subject_omitted),
            "paired: false opt-out recorded without subject omission warning")
assert_true(!("SubjectSubj2" %in% as.character(unlist(m_optout$design_columns))),
            "opt-out design has no subject fixed effects")

spec_omitted_null <- list(
  name = "Condition", slug = "test", formula = "~ Condition",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  reference_levels = list(Condition = "control")
)
md_omitted <- run_modern(work, "omitted", "Condition", samples_complete_file, counts_complete,
                         model_spec = spec_omitted_null, paired_cfg = paired_cfg_paired)
assert_true(md_omitted$status == 0, paste("explicit unpaired formula failed:", md_omitted$log))
m_omitted <- read_json(md_omitted$manifest_path)
assert_true(isTRUE(m_omitted$paired$configured) &&
              !isTRUE(m_omitted$paired$paired_model) &&
              isTRUE(m_omitted$paired$subject_omitted),
            "omitted subject_column explicitly recorded (not silently paired)")
assert_true(grepl("does not include paired subject_column", md_omitted$log, fixed = TRUE),
            "omitted subject fixed effect logged")

spec_subject_contrast <- paired_spec
spec_subject_contrast$contrast <- list(factor = "Subject", numerator = "Subj2", denominator = "Subj1")
md_subj_contrast <- run_modern(work, "subject_contrast", "Condition", samples_complete_file,
                               counts_complete, model_spec = spec_subject_contrast,
                               paired_cfg = paired_cfg_paired)
assert_true(md_subj_contrast$status != 0, "contrast on subject_column must be rejected")
assert_true(grepl("contrast factor cannot be the paired subject_column", md_subj_contrast$log,
                  fixed = TRUE),
            "subject contrast rejection error explicit")

# Derived paired formula (no explicit formula) must include the subject fixed effect.
spec_derived <- list(
  name = "Condition", slug = "test",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  reference_levels = list(Condition = "control")
)
md_derived <- run_modern(work, "derived", "Condition", samples_complete_file, counts_complete,
                         model_spec = spec_derived, paired_cfg = paired_cfg_paired)
assert_true(md_derived$status == 0, paste("derived paired formula failed:", md_derived$log))
m_derived <- read_json(md_derived$manifest_path)
assert_true(identical(as_chr1(m_derived$formula_source), "derived_paired"),
            "derived paired formula_source recorded")
assert_true(grepl("Subject", as_chr1(m_derived$design_formula), fixed = TRUE) &&
              isTRUE(m_derived$paired$paired_model) &&
              isTRUE(m_derived$paired$effect_estimable),
            "derived paired formula includes subject fixed effect")

# ===========================================================================
# 7. Large-subject fixed-effect fixture (issue #41 scaling warning/threshold)
# ===========================================================================
large_n <- 64L
samples_large <- data.frame(
  "Sample names" = sprintf("L%03d", seq_len(2L * large_n)),
  Subject = rep(sprintf("Subj%02d", seq_len(large_n)), each = 2L),
  Condition = rep(c("control", "treatment"), times = large_n),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_large_file <- file.path(work, "samples_large.tsv")
write_tsv(samples_large, samples_large_file)
counts_large <- write_counts(work, "large", samples_large[["Sample names"]], n_genes = 8L)

qc_large <- run_qc(work, "large", samples_large_file, counts_large,
                   models = qc_model_spec(), paired_cfg = paired_cfg_paired)
assert_true(qc_large$status == 0, paste("large-subject QC failed:", qc_large$log))
design_large <- read_tsv(file.path(qc_large$qc, "design_rank.tsv"))
row_large <- design_large[design_large$slug == "condition", , drop = FALSE]
assert_true(nrow(row_large) == 1L &&
              isTRUE(as.logical(row_large$paired[1])) &&
              as.integer(row_large$n_subjects[1]) == large_n &&
              as.integer(row_large$design_rows[1]) == 2L * large_n &&
              as.integer(row_large$design_columns[1]) == large_n + 1L &&
              as.integer(row_large$residual_df[1]) == large_n - 1L &&
              !isTRUE(as.logical(row_large$rank_deficient[1])) &&
              identical(as.character(row_large$effect_status[1]), "ok"),
            "large paired design dimensions, full rank and estimable contrast")
warn_large <- read_tsv(file.path(qc_large$qc, "warning_summary.tsv"))
assert_true(has_warn(warn_large, "design_large_paired_fixed_effects", "condition"),
            "large paired fixed-effect design warning emitted in QC")
manifest_large <- read_json(file.path(qc_large$qc, "qc.manifest.json"))
assert_true(as.integer(manifest_large$thresholds$paired_fixed_effect_warn_subjects) == 64L &&
              as.integer(manifest_large$thresholds$paired_fixed_effect_warn_columns) == 65L,
            "QC manifest records paired fixed-effect warning thresholds")

md_large <- run_modern(work, "large", "Condition", samples_large_file,
                       counts_large, model_spec = paired_spec,
                       paired_cfg = paired_cfg_paired)
assert_true(md_large$status == 0, paste("large-subject modern_de failed:", md_large$log))
m_large <- read_json(md_large$manifest_path)
assert_true(isTRUE(m_large$paired$paired_model) &&
              isTRUE(m_large$paired$effect_estimable) &&
              isTRUE(m_large$paired$large_fixed_effect_design) &&
              as.integer(m_large$paired$n_subjects) == large_n &&
              length(as.character(unlist(m_large$design_columns))) == large_n + 1L,
            "large paired modern_de manifest records estimability and scaling")
assert_true(grepl("Large paired fixed-effect design", md_large$log, fixed = TRUE) &&
              grepl("duplicateCorrelation", md_large$log, fixed = TRUE),
            "large paired modern_de logs scaling warning")
state_large <- readRDS(md_large$design_state_path)
assert_true(identical(dim(state_large$design), c(2L * large_n, large_n + 1L)) &&
              isTRUE(state_large$design_scaling$large_design) &&
              abs(state_large$contrast_vec[["Conditiontreatment"]] - 1) < 1e-12 &&
              all(abs(state_large$contrast_vec[setdiff(names(state_large$contrast_vec),
                                                       "Conditiontreatment")]) < 1e-12),
            "large paired design state keeps full matrix and within-subject contrast")
assert_true(isTRUE(state_large$effect_estimable),
            "large paired contrast remains estimable")

cat("OK: R paired/repeated-measures design tests passed\n")
