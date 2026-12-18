#!/usr/bin/env Rscript
# Unit/integration tests for the explicit survival module (issue #24).
# Runs with the lightweight R test environment (survival, jsonlite, yaml,
# base64enc, data.table) and checks:
#   * mandatory explicit metadata validation (time/units/event/censoring),
#   * missing/conflicting records excluded without inferring events,
#   * numerical agreement with an independent synthetic censored reference
#     (Cox PH HR/CI/p, BH FDR, age-adjusted HR, group log-rank and KM medians),
#   * proportional-hazards diagnostics and constant-gene handling,
#   * end-to-end CLI execution and manifest/file output contract.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_survival.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
step_script <- file.path(root, "workflow", "scripts", "step_survival.R")
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "survival.R"))
stopifnot(file.exists(step_script))

for (pkg in c("survival", "jsonlite", "yaml", "base64enc")) {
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

fixture_dir <- file.path(root, "tests", "fixtures", "survival")
ref_samples_path <- file.path(fixture_dir, "reference_samples.tsv")
ref_counts_path <- file.path(fixture_dir, "reference_counts.tsv")
val_samples_path <- file.path(fixture_dir, "validation_samples.tsv")
for (p in c(ref_samples_path, ref_counts_path, val_samples_path)) {
  assert_true(file.exists(p), paste("fixture exists:", p))
}
read_chr_tsv <- function(path) {
  utils::read.delim(path, sep = "\t", header = TRUE, quote = "", comment.char = "",
                    colClasses = "character", check.names = FALSE,
                    stringsAsFactors = FALSE, na.strings = character(0))
}

# ---------------------------------------------------------------------------
# 1. Explicit configuration contract (no defaults/inference for event coding)
# ---------------------------------------------------------------------------
base_raw <- list(
  time_column = "time_days", time_unit = "days", event_column = "event_status",
  event_codes = list(1), censor_codes = list(0),
  event_time_column = "event_time_days", time_unit_column = "unit_label",
  subject_column = "subject_id", group_column = "group"
)
cfg_base <- sv_merge_config(base_raw)
assert_true(cfg_base$time_unit == "days", "time_unit parsed")
assert_true(length(cfg_base$event_codes) == 1L && cfg_base$event_codes[[1]] == "1" &&
              length(cfg_base$censor_codes) == 1L && cfg_base$censor_codes[[1]] == "0",
            "explicit codes normalized")
assert_true(cfg_base$padj_cutoff == 0.05 && cfg_base$ties == "efron" &&
              cfg_base$padj_method == "BH" && cfg_base$min_samples == 10L &&
              cfg_base$min_events == 5L && cfg_base$top_genes == 20L,
            "documented defaults")

assert_error(sv_merge_config(base_raw[setdiff(names(base_raw), "time_unit")]),
             "missing required", "time_unit is mandatory")
assert_error(sv_merge_config(base_raw[setdiff(names(base_raw), "event_codes")]),
             "missing required", "event_codes is mandatory")
assert_error(sv_merge_config(base_raw[setdiff(names(base_raw), "censor_codes")]),
             "missing required", "censor_codes is mandatory")
assert_error(sv_merge_config(modifyList(base_raw, list(time_unit = "fortnights"))),
             "time_unit", "incompatible/unknown time unit rejected")
bad_overlap <- base_raw
bad_overlap$censor_codes <- list(1)
assert_error(sv_merge_config(bad_overlap), "disjoint", "overlapping codes rejected")
bad_empty <- base_raw
bad_empty$event_codes <- list()
assert_error(sv_merge_config(bad_empty), "non-empty", "empty event codes rejected")
assert_error(sv_merge_config(modifyList(base_raw, list(ties = "exact"))),
             "ties", "unsupported ties rejected")
assert_error(sv_merge_config(modifyList(base_raw, list(unknown_key = 1))),
             "unknown", "unknown survival key rejected")
assert_error(sv_merge_config(modifyList(base_raw, list(covariates = list("time_days")))),
             "must not include time/event", "time column cannot be covariate")
assert_error(sv_merge_config(modifyList(base_raw, list(covariates = list("age"),
                                                        reference_levels = list(group = "A")))),
             "not listed in covariates", "reference_levels require covariate")

# ---------------------------------------------------------------------------
# 2. Record-level validation: missing/conflicting records excluded explicitly
# ---------------------------------------------------------------------------
val_samples <- read_chr_tsv(val_samples_path)
val_cfg <- sv_merge_config(modifyList(base_raw, list(covariates = list("age"))))
val <- sv_validate_metadata(val_samples, val_cfg)
assert_true(val$summary$n_rows == 21L, "validation fixture row count")
assert_true(val$summary$n_base_valid == 5L, "base-valid record count")
assert_true(val$summary$n_gene_included == 3L, "gene-included record count")
assert_true(val$summary$n_group_included == 4L, "group-included record count")
assert_true(val$summary$n_events_gene == 1L && val$summary$n_censored_gene == 2L,
            "events/censored counted only from explicit codes")
assert_true(val$summary$n_issues == 19L, "total issue rows")
expected_issue_codes <- c(
  missing_time = 1L, non_numeric_time = 1L, negative_time = 1L, zero_time = 1L,
  unknown_event_code = 1L, missing_event = 1L, event_after_followup = 1L,
  event_time_for_censored = 1L, missing_event_time = 1L,
  duplicate_subject = 2L, incompatible_time_unit = 1L, invalid_time_unit = 1L,
  missing_group = 1L, missing_covariate = 1L, non_numeric_covariate = 1L,
  missing_subject = 1L, duplicate_sample = 2L
)
for (nm in names(expected_issue_codes)) {
  got <- val$summary$issues_by_code[[nm]]
  assert_true(identical(as.integer(got), expected_issue_codes[[nm]]),
              paste("issue count for", nm))
}
# Events are never inferred from follow-up time: unknown event code stays excluded
v07 <- Filter(function(r) r$sample == "V07", val$records)[[1]]
assert_true(is.na(v07$status) && !isTRUE(v07$included_base), "unknown code excluded, no inference")
# Conflicting event after follow-up / censored with event time
v09 <- Filter(function(r) r$sample == "V09", val$records)[[1]]
assert_true("event_after_followup" %in% v09$exclusion_codes && !isTRUE(v09$included_gene),
            "event after follow-up excluded")
v10 <- Filter(function(r) r$sample == "V10", val$records)[[1]]
assert_true("event_time_for_censored" %in% v10$exclusion_codes && !isTRUE(v10$included_gene),
            "censored record with event time excluded")
# Valid event/censored times and effective times
v01 <- Filter(function(r) r$sample == "V01", val$records)[[1]]
v02 <- Filter(function(r) r$sample == "V02", val$records)[[1]]
assert_true(isTRUE(v01$included_gene) && v01$status == 1L && v01$time_used == 10,
            "event record effective time = event time")
assert_true(isTRUE(v02$included_gene) && v02$status == 0L && v02$time_used == 20,
            "censored record effective time = follow-up time")
# Missing group affects only group analysis; missing covariate only gene analysis
v16 <- Filter(function(r) r$sample == "V16", val$records)[[1]]
assert_true(isTRUE(v16$included_base) && isTRUE(v16$included_gene) && !isTRUE(v16$included_group),
            "missing group excludes only group analysis")
v17 <- Filter(function(r) r$sample == "V17", val$records)[[1]]
assert_true(isTRUE(v17$included_base) && !isTRUE(v17$included_gene) && isTRUE(v17$included_group),
            "missing covariate excludes only gene analysis")
# Duplicate sample/subject rows excluded
assert_true(length(Filter(function(r) "duplicate_sample" %in% r$exclusion_codes, val$records)) == 2L,
            "duplicate sample rows excluded")
assert_true(length(Filter(function(r) "duplicate_subject" %in% r$exclusion_codes, val$records)) == 2L,
            "duplicate subject rows excluded")

# ---------------------------------------------------------------------------
# 3. Known-reference synthetic censored dataset
# ---------------------------------------------------------------------------
ref_samples <- read_chr_tsv(ref_samples_path)
ref_raw <- list(
  time_column = "time_days", time_unit = "days", event_column = "event_status",
  event_codes = list(1), censor_codes = list(0),
  event_time_column = "event_time_days", time_unit_column = "unit_label",
  subject_column = "subject_id", group_column = "group",
  padj_cutoff = 0.15, top_genes = 2L
)
cfg_ref <- sv_merge_config(ref_raw)
meta_ref <- sv_validate_metadata(ref_samples, cfg_ref)
assert_true(meta_ref$summary$n_rows == 12L &&
              meta_ref$summary$n_gene_included == 12L &&
              meta_ref$summary$n_events_gene == 8L &&
              meta_ref$summary$n_censored_gene == 4L &&
              meta_ref$summary$n_issues == 0L,
            "reference fixture metadata summary")

ref_counts_df <- utils::read.delim(ref_counts_path, sep = "\t", header = TRUE,
                                   check.names = FALSE, stringsAsFactors = FALSE)
ref_counts <- as.matrix(ref_counts_df[, -1, drop = FALSE])
rownames(ref_counts) <- as.character(ref_counts_df[[1]])
storage.mode(ref_counts) <- "double"
assert_true(all(colSums(ref_counts) == 1000), "reference counts library size = 1000")
recs_ref <- Filter(function(r) isTRUE(r$included_gene), meta_ref$records)
samples_ref <- vapply(recs_ref, function(r) r$sample, character(1))
ref_counts <- ref_counts[, samples_ref, drop = FALSE]
lib_ref <- colSums(ref_counts)
expr_ref <- log2(sweep(ref_counts, 2, lib_ref, "/") * 1e6 + 1)
time_ref <- vapply(recs_ref, function(r) as.numeric(r$time_used), numeric(1))
status_ref <- vapply(recs_ref, function(r) as.integer(r$status), integer(1))
cov_ref <- sv_build_covariates(recs_ref, cfg_ref)
assoc <- sv_fit_gene_associations(expr_ref, time_ref, status_ref, cov_ref, cfg_ref)
atab <- assoc$table
assert_true(nrow(atab) == 5L, "all genes reported in full association table")
assert_true(assoc$summary$n_genes_total == 5L && assoc$summary$n_genes_tested == 3L &&
              assoc$summary$n_genes_skipped_constant == 2L,
            "constant genes explicitly skipped and not tested")
assert_true(assoc$summary$n_significant == 2L, "FDR-significant count at padj_cutoff=0.15")

get_gene <- function(g) atab[atab$gene_id == g, , drop = FALSE]
ga <- get_gene("GENE_A")
gb <- get_gene("GENE_B")
gd <- get_gene("GENE_D")
gc <- get_gene("GENE_C")
gz <- get_gene("GENE_Z")
assert_true(ga$status == "ok" && gb$status == "ok" && gd$status == "ok",
            "variable genes fitted")
assert_true(gc$status == "skipped_constant_expression" &&
              gz$status == "skipped_constant_expression" &&
              is.na(gc$p_value) && is.na(gz$p_value),
            "constant expression genes skipped with NA statistics")
# Reference values computed independently (Python Cox partial-likelihood
# Newton-Raphson on the same log2(CPM+1) matrix; unique event times).
assert_close(ga$coefficient, -0.9459055440, 1e-4, "GENE_A Cox coefficient")
assert_close(ga$se, 0.5426412715, 1e-4, "GENE_A coefficient SE")
assert_close(ga$p_value, 0.0813072842345, 1e-4, "GENE_A Wald p-value")
assert_close(ga$hazard_ratio, 0.3883277638, 1e-4, "GENE_A hazard ratio")
assert_close(ga$ci_low, 0.1340606603, 1e-4, "GENE_A CI low")
assert_close(ga$ci_high, 1.1248523749, 1e-4, "GENE_A CI high")
assert_close(ga$padj, 0.1219609263517, 1e-4, "GENE_A BH padj")
assert_close(gb$coefficient, 0.1482010636, 1e-4, "GENE_B Cox coefficient")
assert_close(gb$hazard_ratio, 1.1597460556, 1e-4, "GENE_B hazard ratio")
assert_close(gb$p_value, 0.910556370383, 1e-4, "GENE_B p-value")
assert_close(gb$padj, 0.910556370383, 1e-4, "GENE_B BH padj")
assert_close(gd$coefficient, 1.6776026641, 1e-4, "GENE_D Cox coefficient")
assert_close(gd$se, 0.9241319743, 1e-4, "GENE_D coefficient SE")
assert_close(gd$hazard_ratio, 5.3527083372, 1e-4, "GENE_D hazard ratio")
assert_close(gd$ci_low, 0.8748850939, 1e-4, "GENE_D CI low")
assert_close(gd$ci_high, 32.7488566698, 1e-4, "GENE_D CI high")
assert_close(gd$p_value, 0.0694735159434, 1e-4, "GENE_D p-value")
assert_close(gd$padj, 0.1219609263517, 1e-4, "GENE_D BH padj")
assert_true(isTRUE(ga$fdr_significant) && isTRUE(gd$fdr_significant) &&
              !isTRUE(gb$fdr_significant), "explicit padj_cutoff decisions")
assert_true(ga$events_per_variable == 8 && isTRUE(ga$low_epv),
            "events-per-variable diagnostic recorded")

top <- sv_top_genes_table(assoc, cfg_ref)
assert_true(nrow(top) == 2L && top$gene_id[1] == "GENE_D" && top$gene_id[2] == "GENE_A",
            "top genes limited to top_genes and sorted by padj/p")
ph <- sv_ph_diagnostics(expr_ref, time_ref, status_ref, cov_ref, top$gene_id, cfg_ref)
assert_true(nrow(ph) == 2L && all(ph$status == "ok") &&
              all(is.finite(ph$ph_p_value)) && all(ph$ph_p_value >= 0 & ph$ph_p_value <= 1),
            "cox.zph diagnostics computed for top genes")

# Age-adjusted reference (GENE_A + continuous age)
cfg_age <- sv_merge_config(modifyList(ref_raw, list(covariates = list("age"))))
meta_age <- sv_validate_metadata(ref_samples, cfg_age)
recs_age <- Filter(function(r) isTRUE(r$included_gene), meta_age$records)
idx_age <- match(colnames(expr_ref), vapply(recs_age, function(r) r$sample, character(1)))
recs_age <- recs_age[idx_age]
time_age <- vapply(recs_age, function(r) as.numeric(r$time_used), numeric(1))
status_age <- vapply(recs_age, function(r) as.integer(r$status), integer(1))
cov_age <- sv_build_covariates(recs_age, cfg_age)
assert_true(nrow(cov_age$specs) == 1L && cov_age$specs$type[1] == "continuous" &&
              cov_age$specs$model_term[1] == "cov1", "continuous covariate encoding")
age_assoc <- sv_fit_gene_associations(expr_ref["GENE_A", , drop = FALSE],
                                      time_age, status_age, cov_age, cfg_age)
ag <- age_assoc$table
assert_true(ag$status == "ok" && ag$n_coefficients == 2L && ag$low_epv,
            "adjusted model reports two coefficients and low EPV flag")
assert_close(ag$coefficient, -1.2721535271, 1e-4, "age-adjusted GENE_A coefficient")
assert_close(ag$se, 0.6348414885, 1e-4, "age-adjusted GENE_A SE")
assert_close(ag$p_value, 0.0450816734188, 1e-4, "age-adjusted GENE_A p")
assert_close(ag$hazard_ratio, 0.2802274940, 1e-4, "age-adjusted GENE_A HR")
assert_close(ag$ci_low, 0.0807481699, 1e-4, "age-adjusted GENE_A CI low")
assert_close(ag$ci_high, 0.9724981813, 1e-4, "age-adjusted GENE_A CI high")

# Categorical covariate requires explicit reference level
cfg_cat <- sv_merge_config(modifyList(ref_raw, list(
  covariates = list("group"), reference_levels = list(group = "B")
)))
meta_cat <- sv_validate_metadata(ref_samples, cfg_cat)
recs_cat <- Filter(function(r) isTRUE(r$included_gene), meta_cat$records)
idx_cat <- match(colnames(expr_ref), vapply(recs_cat, function(r) r$sample, character(1)))
recs_cat <- recs_cat[idx_cat]
cov_cat <- sv_build_covariates(recs_cat, cfg_cat)
grp_vec <- vapply(recs_cat, function(r) as.character(r$group), character(1))
assert_true(nrow(cov_cat$specs) == 1L && cov_cat$specs$type[1] == "categorical" &&
              cov_cat$specs$reference_level[1] == "B" &&
              cov_cat$specs$model_term[1] == "cov1_level1" &&
              identical(as.numeric(cov_cat$df$cov1_level1), as.numeric(grp_vec == "A")),
            "categorical covariate uses explicit reference level")

# ---------------------------------------------------------------------------
# 4. Pre-specified group Kaplan-Meier / log-rank reference
# ---------------------------------------------------------------------------
grp <- sv_run_group_analysis(meta_ref$records, cfg_ref)
assert_true(grp$status == "ok", "group analysis status")
assert_true(nrow(grp$summary) == 2L, "two group KM rows")
gA <- grp$summary[grp$summary$group == "A", , drop = FALSE]
gB <- grp$summary[grp$summary$group == "B", , drop = FALSE]
assert_true(gA$n_samples == 6L && gA$n_events == 4L && gA$n_censored == 2L &&
              gA$median_reached && gA$median_survival == 47, "group A KM reference")
assert_true(gB$n_samples == 6L && gB$n_events == 4L && gB$n_censored == 2L &&
              gB$median_reached && gB$median_survival == 55, "group B KM reference")
assert_close(grp$test$chi_square, 0.0793031064, 1e-4, "log-rank chi-square reference")
assert_true(grp$test$df == 1L, "log-rank df")
assert_close(grp$test$p_value, 0.77824404978, 1e-4, "log-rank p-value reference")

# No group configured -> explicit not_configured status, no fake test
cfg_nogroup <- sv_merge_config(modifyList(ref_raw, list(group_column = NULL)))
grp_none <- sv_run_group_analysis(meta_ref$records, cfg_nogroup)
assert_true(grp_none$status == "not_configured" && nrow(grp_none$summary) == 0L &&
              nrow(grp_none$test) == 0L, "group analysis not_configured without group_column")

# ---------------------------------------------------------------------------
# 5. Multiplicity reference (BH) on a known p-value vector
# ---------------------------------------------------------------------------
p_ref <- c(0.01, 0.04, 0.03, 0.2)
assert_close(stats::p.adjust(p_ref, method = "BH")[1], 0.04, 1e-12, "BH adjustment reference")
assert_true(isTRUE(all.equal(stats::p.adjust(p_ref, method = "BH"),
                             c(0.04, 0.0533333333333333, 0.0533333333333333, 0.2),
                             tolerance = 1e-12)), "BH vector reference")

# ---------------------------------------------------------------------------
# 6. End-to-end CLI: counts via validated reader, manifest/file contract
# ---------------------------------------------------------------------------
work <- tempfile("rtrans_survival_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
out_dir <- file.path(work, "results", "survival")
raw_gl <- list(
  time_column = "time_days", time_unit = "days", event_column = "event_status",
  event_codes = list(1), censor_codes = list(0),
  event_time_column = "event_time_days", time_unit_column = "unit_label",
  subject_column = "subject_id", group_column = "group",
  padj_cutoff = 0.15, top_genes = 2L
)
log_file <- file.path(work, "survival_cli.log")
cli_args <- c(
  step_script, "--root", root, "--out-dir", out_dir,
  "--samples", ref_samples_path, "--counts-table", ref_counts_path,
  "--survival-b64", b64_json(raw_gl)
)
qargs <- vapply(cli_args, shQuote, character(1))
status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
assert_true(status == 0, paste("survival CLI exit status:", status, "\n", log_text))

manifest_path <- file.path(out_dir, "survival.manifest.json")
assert_true(file.exists(manifest_path), "manifest written")
assert_true(file.exists(file.path(out_dir, "survival.html")), "HTML report written")
assert_true(file.info(file.path(out_dir, "survival.html"))$size > 0, "HTML report non-empty")
man <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
assert_true(identical(man$step, "survival"), "manifest step")
assert_true(startsWith(as.character(man$status), "ok"), "manifest status ok/ok_with_warnings")
assert_true(identical(man$time_unit, "days"), "manifest time unit")
assert_true(man$metadata_summary$n_rows == 12L &&
              man$metadata_summary$n_gene_included == 12L &&
              man$metadata_summary$n_events_gene == 8L &&
              man$metadata_summary$n_censored_gene == 4L,
            "manifest metadata summary")
assert_true(man$gene_summary$n_genes_total == 5L &&
              man$gene_summary$n_genes_tested == 3L &&
              man$gene_summary$n_significant == 2L,
            "manifest gene summary")
assert_true(identical(man$group_analysis$status, "ok"), "manifest group analysis status")
assert_true(any(grepl("low_events_per_variable", vapply(man$warnings, function(w) w$code, character(1)))),
            "low EPV diagnostic warning recorded (8 events, EPV heuristic 10)")
expected_files <- c(
  "survival.html", "survival_samples.tsv", "survival_issues.tsv",
  "survival_methods.tsv", "survival_covariates.tsv",
  "survival_gene_associations.tsv", "survival_top_genes.tsv",
  "survival_ph_diagnostics.tsv", "survival_group_summary.tsv",
  "survival_group_tests.tsv"
)
listed_files <- as.character(unlist(man$files))
assert_true(all(expected_files %in% listed_files), "manifest lists all canonical outputs")
assert_true(all(file.exists(file.path(out_dir, expected_files))), "all declared outputs exist")
assert_true(length(man$file_sizes) == length(listed_files), "manifest file_sizes covers files")
for (f in listed_files) {
  assert_true(!is.null(man$file_sizes[[f]]) &&
                as.numeric(man$file_sizes[[f]]) == file.info(file.path(out_dir, f))$size,
              paste("manifest file size matches:", f))
}

cli_assoc <- utils::read.delim(file.path(out_dir, "survival_gene_associations.tsv"),
                               sep = "\t", header = TRUE, check.names = FALSE,
                               stringsAsFactors = FALSE)
cli_a <- cli_assoc[cli_assoc$gene_id == "GENE_A", , drop = FALSE]
assert_close(cli_a$coefficient, -0.9459055440, 1e-4, "CLI GENE_A coefficient")
assert_close(cli_a$hazard_ratio, 0.3883277638, 1e-4, "CLI GENE_A HR")
assert_close(cli_a$padj, 0.1219609263517, 1e-4, "CLI GENE_A padj")
cli_issues <- utils::read.delim(file.path(out_dir, "survival_issues.tsv"),
                                sep = "\t", header = TRUE, check.names = FALSE,
                                stringsAsFactors = FALSE)
assert_true(nrow(cli_issues) == 0L, "reference dataset has zero validation issues")
cli_samples <- utils::read.delim(file.path(out_dir, "survival_samples.tsv"),
                                 sep = "\t", header = TRUE, check.names = FALSE,
                                 stringsAsFactors = FALSE)
assert_true(nrow(cli_samples) == 12L && all(cli_samples$included_gene),
            "CLI sample table includes all 12 reference samples")
cli_methods <- utils::read.delim(file.path(out_dir, "survival_methods.tsv"),
                                 sep = "\t", header = TRUE, check.names = FALSE,
                                 stringsAsFactors = FALSE)
assert_true(any(grepl("proportional", cli_methods$key)) &&
              any(grepl("multiplicity", cli_methods$key)) &&
              any(grepl("uncertainty", cli_methods$key)),
            "methods/assumptions/diagnostics/multiplicity documented in methods table")

cat("OK: survival tests passed\n")
