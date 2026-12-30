#!/usr/bin/env Rscript
# Integration/unit tests for workflow/scripts/step_qc.R.
# Covers: library/detected-gene outliers, incomplete metadata (samples preserved),
# PCA/MDS/correlation/clustering, pairing, confounding, design rank/aliasing/
# constant/ambiguous/missing predictors, unified warning summary, HTML report,
# stale cleanup, low sample count, zero-variance/few genes, one sample, and the
# shared fractional-counts policy.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_qc.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
script <- file.path(root, "workflow", "scripts", "step_qc.R")
stopifnot(file.exists(script))

for (pkg in c("data.table", "jsonlite", "base64enc", "yaml")) {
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

run_qc <- function(work, name, samples, counts_dir, models = list(),
                   qc_cfg = NULL, species = "human", merge_separator = NULL,
                   fractional_policy = NULL, counts_table = NULL) {
  res_dir <- file.path(work, paste0("results_", name))
  log_file <- file.path(work, paste0("log_", name, ".txt"))
  args <- c(
    script, "--root", root, "--results-dir", res_dir, "--species", species,
    "--samples", samples, "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--counts-cache-auto-max-bytes", "0",
    "--models-b64", b64_json(models),
    "--qc-b64", b64_json(if (is.null(qc_cfg)) list() else qc_cfg)
  )
  if (!is.null(counts_table)) args <- c(args, "--counts-table", counts_table)
  if (!is.null(merge_separator)) args <- c(args, "--merge-separator", merge_separator)
  if (!is.null(fractional_policy)) args <- c(args, "--fractional-policy", fractional_policy)
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text, results = res_dir, qc = file.path(res_dir, "qc"))
}

read_tsv <- function(path) {
  assert_true(file.exists(path), paste("missing TSV:", path))
  data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = "NA")
}

read_manifest <- function(run) {
  p <- file.path(run$qc, "qc.manifest.json")
  assert_true(file.exists(p), "qc.manifest.json missing")
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

has_warn <- function(w, code, target = NULL) {
  if (!is.data.frame(w) || !nrow(w)) return(FALSE)
  hit <- w$warning_code == code
  if (!is.null(target)) hit <- hit & grepl(target, w$target, fixed = TRUE)
  any(hit, na.rm = TRUE)
}

work <- tempfile("rtrans_qc_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
# Keep the shared counts cache isolated from the repository tree.
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)

# ---- fixture 1: normal + outliers + incomplete metadata + confounding -------
set.seed(123)
n_genes <- 60L
genes <- sprintf("GENE%03d", seq_len(n_genes))
base_expr <- exp(seq(2, 7, length.out = n_genes))
sample_names <- sprintf("S%d", 1:8)
samples_df <- data.frame(
  "Sample names" = sample_names,
  Condition = c("control", "control", "control", "control",
                "treatment", "treatment", "treatment", "treatment"),
  Batch = c("A", "A", "A", "A", "B", "B", "B", "B"),
  Age = c(40, 50, 60, 70, NA, 51, 61, 71),
  Const = rep("same", 8),
  Patient = c("P1", "P2", "P3", "P4", "P1", "P2", "P3", "P4"),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_file <- file.path(work, "samples_main.tsv")
write_tsv(samples_df, samples_file)

counts_mat <- sapply(seq_len(8), function(j) {
  as.integer(pmax(1, round(base_expr * exp(rnorm(n_genes, 0, 0.12) + (j %% 2) * 0.2))))
})
colnames(counts_mat) <- sample_names
# S8: very high library with unrelated/random profile (outlier)
counts_mat[, "S8"] <- as.integer(round(runif(n_genes, 200, 6000)))
# S7: very low library/detected genes (low outlier), still correlated profile
counts_mat[, "S7"] <- as.integer(round(counts_mat[, "S7"] * 0.01))

counts_dir <- file.path(work, "counts")
dir.create(counts_dir)
for (s in sample_names) {
  write.table(
    data.frame(genes, counts_mat[, s]),
    file.path(counts_dir, paste0(s, ".txt")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

models <- list(
  list(name = "Condition", slug = "condition", formula = "~ Condition"),
  list(name = "Condition + Batch", slug = "condition_batch",
       formula = "~ Condition + Batch", coefficient = "Conditiontreatment"),
  list(name = "Ambiguous", slug = "ambiguous", formula = "~ Condition + Batch"),
  list(name = "Const", slug = "const", formula = "~ Const"),
  list(name = "Contrast", slug = "contrast", formula = "~ Condition",
       contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
       reference_levels = list(Condition = "control")),
  list(name = "Missing predictor", slug = "missing", formula = "~ NoSuchColumn"),
  list(name = "Condition + Age", slug = "condition_age",
       formula = "~ Condition + Age", coefficient = "Conditiontreatment")
)

run <- run_qc(work, "main", samples_file, counts_dir, models = models)
assert_true(run$status == 0, paste("main QC run failed:", run$log))

expected_files <- c(
  "qc_report.html", "warning_summary.tsv", "qc_thresholds.tsv",
  "library_sizes.tsv", "pca_variance.tsv", "pca_coordinates.tsv",
  "mds_coordinates.tsv", "sample_correlations.tsv",
  "sample_correlation_summary.tsv", "sample_clustering.tsv",
  "metadata_gaps.tsv", "sample_metadata_gaps.tsv", "pairing_summary.tsv",
  "pairing_groups.tsv", "confounding_associations.tsv", "design_rank.tsv"
)
for (f in expected_files) {
  assert_true(file.exists(file.path(run$qc, f)), paste("missing expected QC output:", f))
}

manifest <- read_manifest(run)
assert_true(isTRUE(manifest$samples_preserved), "manifest must record samples_preserved=TRUE")
assert_true(identical(as.integer(manifest$n_samples_total), 8L), "n_samples_total recorded")
assert_true(identical(as.integer(manifest$n_samples_preserved), 8L), "all samples preserved")
assert_true(length(manifest$files) >= length(expected_files), "manifest lists produced files")
assert_true(is.list(manifest$counts_cache) &&
              as.character(manifest$counts_cache$status) %in% c("hit", "miss", "fallback", "bypassed"),
            "QC manifest records counts_cache status")
assert_true(grepl("preserved", manifest$removal_policy, ignore.case = TRUE), "removal policy preserved")
assert_true(length(manifest$samples_flagged) >= 1L, "flagged samples listed in manifest")

lib_df <- read_tsv(file.path(run$qc, "library_sizes.tsv"))
assert_true(nrow(lib_df) == 8L, "all 8 samples present in library_sizes (no removal)")
assert_true(setequal(lib_df$sample, sample_names), "library_sizes keeps every sample")
assert_true(lib_df$library_size[lib_df$sample == "S8"] > 4 * median(lib_df$library_size),
            "S8 has high library size")
assert_true(lib_df$detected_genes[lib_df$sample == "S7"] < median(lib_df$detected_genes),
            "S7 has fewer detected genes")
assert_true(!is.na(lib_df$log10_library_size[lib_df$sample == "S1"]), "log10 library recorded")

pca_df <- read_tsv(file.path(run$qc, "pca_coordinates.tsv"))
assert_true(nrow(pca_df) == 8L && all(c("PC1", "PC2") %in% names(pca_df)), "PCA coordinates present for all samples")
assert_true(any(is.finite(pca_df$PC1)), "PCA PC1 computed")
mds_df <- read_tsv(file.path(run$qc, "mds_coordinates.tsv"))
assert_true(nrow(mds_df) == 8L && any(is.finite(mds_df$MDS1)), "MDS coordinates computed")
cor_df <- read_tsv(file.path(run$qc, "sample_correlations.tsv"))
assert_true(nrow(cor_df) == 8L && all(sample_names %in% names(cor_df)),
            "correlation matrix contains all samples")
cor_sum <- read_tsv(file.path(run$qc, "sample_correlation_summary.tsv"))
assert_true(cor_sum$mean_corr[cor_sum$sample == "S8"] < 0.5, "S8 has low mean correlation")
cluster_df <- read_tsv(file.path(run$qc, "sample_clustering.tsv"))
assert_true(nrow(cluster_df) == 8L && any(is.finite(cluster_df$cluster)),
            "clustering assigned samples")

meta_df <- read_tsv(file.path(run$qc, "metadata_gaps.tsv"))
assert_true(meta_df$n_missing[meta_df$column == "Age"] == 1L, "Age missing value reported")
assert_true(isTRUE(meta_df$constant[meta_df$column == "Const"]), "constant metadata column flagged")
sample_meta <- read_tsv(file.path(run$qc, "sample_metadata_gaps.tsv"))
assert_true(isTRUE(sample_meta$incomplete[sample_meta$sample == "S5"]), "S5 incomplete metadata reported")
assert_true(sum(sample_meta$incomplete) == 1L, "exactly one incomplete sample")

pair_sum <- read_tsv(file.path(run$qc, "pairing_summary.tsv"))
assert_true(isTRUE(pair_sum$candidate_pairing[pair_sum$column == "Patient"]),
            "ID-like Patient column detected as pairing candidate")
assert_true(!isTRUE(pair_sum$candidate_pairing[pair_sum$column == "Condition"]),
            "ordinary Condition repeats are not treated as pairing")
pair_groups <- read_tsv(file.path(run$qc, "pairing_groups.tsv"))
assert_true(any(pair_groups$basis == "Patient"), "Patient pairing groups exported")
assert_true(any(pair_groups$samples == "S1;S5"), "paired Patient samples grouped")

conf_df <- read_tsv(file.path(run$qc, "confounding_associations.tsv"))
row_cb <- conf_df[(conf_df$var1 == "Condition" & conf_df$var2 == "Batch") |
                    (conf_df$var1 == "Batch" & conf_df$var2 == "Condition"), , drop = FALSE]
assert_true(nrow(row_cb) == 1L, "Condition-Batch association row present")
assert_true(isTRUE(row_cb$flagged) && isTRUE(row_cb$complete_confounding),
            "perfect Condition-Batch confounding flagged complete")
assert_true(row_cb$estimate >= 0.999, "Cramer's V near 1 for perfect association")

design_df <- read_tsv(file.path(run$qc, "design_rank.tsv"))
row_cond <- design_df[design_df$slug == "condition", , drop = FALSE]
assert_true(nrow(row_cond) == 1L && isTRUE(row_cond$status == "ok" || row_cond$status == "rank_deficient"),
            "Condition design evaluated")
assert_true(isTRUE(row_cond$rank_deficient) == FALSE, "single-predictor Condition design full rank")
assert_true(row_cond$design_rank == row_cond$design_columns, "Condition rank equals columns")
row_cb_design <- design_df[design_df$slug == "condition_batch", , drop = FALSE]
assert_true(isTRUE(row_cb_design$rank_deficient), "confounded Condition+Batch design rank-deficient")
assert_true(row_cb_design$design_rank < row_cb_design$design_columns, "rank < columns recorded")
assert_true(nzchar(row_cb_design$aliased_columns), "aliased columns recorded")
row_amb <- design_df[design_df$slug == "ambiguous", , drop = FALSE]
assert_true(row_amb$effect_status == "ambiguous", "ambiguous multi-coefficient effect flagged")
row_const <- design_df[design_df$slug == "const", , drop = FALSE]
assert_true(grepl("Const", row_const$constant_predictors, fixed = TRUE),
            "constant predictor recorded in design table")
assert_true(row_const$status == "constant_predictor", "constant predictor status recorded")
row_missing <- design_df[design_df$slug == "missing", , drop = FALSE]
assert_true(row_missing$status == "missing_predictor", "missing predictor status recorded")
row_contrast <- design_df[design_df$slug == "contrast", , drop = FALSE]
assert_true(row_contrast$effect_status == "ok" && grepl("treatment vs control", row_contrast$effect_description),
            "valid contrast effect recorded")
row_age <- design_df[design_df$slug == "condition_age", , drop = FALSE]
assert_true(row_age$n_samples_complete == 7L && row_age$n_samples_dropped == 1L,
            "design diagnostic uses complete predictor rows but does not drop samples from QC")

warn_df <- read_tsv(file.path(run$qc, "warning_summary.tsv"))
assert_true(nrow(warn_df) > 0L, "warning summary has rows")
assert_true(all(c("warning_code", "severity", "category", "target", "metric", "value",
                  "threshold", "message", "explanation", "action") %in% names(warn_df)),
            "warning summary columns unified")
assert_true(has_warn(warn_df, "library_size_outlier", "S8"), "high library outlier flagged")
assert_true(has_warn(warn_df, "library_size_outlier", "S7"), "low library outlier flagged")
assert_true(has_warn(warn_df, "low_sample_correlation", "S8"), "low correlation outlier flagged")
assert_true(has_warn(warn_df, "metadata_missing", "Age"), "metadata gap flagged")
assert_true(has_warn(warn_df, "incomplete_metadata", "S5"), "incomplete metadata sample flagged")
assert_true(has_warn(warn_df, "constant_metadata_column", "Const"), "constant metadata flagged")
assert_true(has_warn(warn_df, "pairing_detected", "Patient"), "pairing detected flag present")
assert_true(has_warn(warn_df, "confounding_complete"), "complete confounding flag present")
assert_true(has_warn(warn_df, "design_rank_deficient", "condition_batch"), "design rank deficiency flag present")
assert_true(has_warn(warn_df, "design_ambiguous_effect"), "design ambiguous effect flag present")
assert_true(has_warn(warn_df, "design_constant_predictor", "Const"), "design constant predictor flag present")
assert_true(has_warn(warn_df, "design_predictor_missing", "Missing predictor"), "missing predictor flag present")
assert_true(has_warn(warn_df, "design_incomplete_cases", "Condition + Age"), "incomplete design cases info present")
sample_warn <- warn_df[warn_df$category == "sample", , drop = FALSE]
assert_true(nrow(sample_warn) > 0L, "sample flags present")
assert_true(all(grepl("preserved", sample_warn$action, ignore.case = TRUE)),
            "sample flags explicitly say samples are preserved")
assert_true(all(nzchar(warn_df$explanation) & nzchar(warn_df$threshold)),
            "every flag has explanation and threshold")

html <- paste(readLines(file.path(run$qc, "qc_report.html"), warn = FALSE), collapse = "\n")
assert_true(grepl("Unified warning summary", html, fixed = TRUE), "HTML report has warning section")
assert_true(grepl("Preserve-samples policy", html, fixed = TRUE), "HTML report states preserve policy")
assert_true(grepl("low_sample_correlation", html, fixed = TRUE), "HTML report embeds warning codes")
assert_true(grepl("design_rank_deficient", html, fixed = TRUE), "HTML report embeds design flags")
assert_true(grepl("PCA and MDS", html, fixed = TRUE), "HTML report has PCA/MDS section")
if (any(file.exists(file.path(run$qc, "plots", c("pca.png", "sample_correlations.png"))))) {
  assert_true(grepl("data:image/png;base64,", html, fixed = TRUE),
              "existing plots are embedded as base64 in HTML")
}

# stale cleanup on rerun
stale_path <- file.path(run$qc, "stale_old.tsv")
writeLines("stale", stale_path)
run_rerun <- run_qc(work, "main", samples_file, counts_dir, models = models)
assert_true(run_rerun$status == 0, paste("QC rerun failed:", run_rerun$log))
assert_true(!file.exists(stale_path), "stale files are removed on QC rerun")
rerun_manifest <- read_manifest(run_rerun)
assert_true(identical(as.character(rerun_manifest$counts_cache$status), "hit"),
            "QC rerun reuses cached validated counts")

# failed rerun preserves previous valid outputs and manifest (issue #63)
stale_marker <- file.path(run$qc, "stale_marker.tsv")
writeLines("marker", stale_marker)
before_files <- sort(list.files(run$qc, recursive = TRUE, full.names = TRUE,
                                all.files = TRUE, no.. = TRUE))
before_md5 <- as.character(tools::md5sum(before_files))
run_fail <- run_qc(work, "main", samples_file, counts_dir, models = models,
                   counts_table = file.path(work, "missing_counts_for_tx.tsv"))
assert_true(!identical(as.integer(run_fail$status), 0L),
            "QC rerun with missing counts table must fail")
after_files <- sort(list.files(run$qc, recursive = TRUE, full.names = TRUE,
                               all.files = TRUE, no.. = TRUE))
assert_true(identical(before_files, after_files),
            "failed QC rerun preserved the previous output file set")
assert_true(identical(before_md5, as.character(tools::md5sum(after_files))),
            "failed QC rerun preserved previous QC outputs and manifest bytes")
assert_true(!any(grepl("tx_", list.files(file.path(run$results), all.files = TRUE,
                                         no.. = TRUE))),
            "failed QC rerun cleaned staging directories")
run_recover <- run_qc(work, "main", samples_file, counts_dir, models = models)
assert_true(run_recover$status == 0,
            paste("QC rerun after failure failed:", run_recover$log))
assert_true(!file.exists(stale_marker),
            "successful QC rerun after failure removes stale files")

# ---- fixture 2: low sample count and few genes ------------------------------
samples_low <- data.frame("Sample names" = c("L1", "L2"), Condition = c("a", "b"),
                          check.names = FALSE, stringsAsFactors = FALSE)
samples_low_file <- file.path(work, "samples_low.tsv")
write_tsv(samples_low, samples_low_file)
low_dir <- file.path(work, "counts_low")
dir.create(low_dir)
low_genes <- c("G1", "G2", "G3")
write.table(data.frame(low_genes, c(10, 20, 30)), file.path(low_dir, "L1.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(low_genes, c(12, 18, 35)), file.path(low_dir, "L2.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
run_low <- run_qc(work, "low", samples_low_file, low_dir,
                  models = list(list(name = "Condition", slug = "condition", formula = "~ Condition")))
assert_true(run_low$status == 0, paste("low-sample QC failed:", run_low$log))
low_warn <- read_tsv(file.path(run_low$qc, "warning_summary.tsv"))
assert_true(has_warn(low_warn, "low_sample_count"), "low sample count flagged")
assert_true(has_warn(low_warn, "few_variable_genes"), "few variable genes flagged")
assert_true(nrow(read_tsv(file.path(run_low$qc, "library_sizes.tsv"))) == 2L,
            "low-sample QC preserves both samples")
low_manifest <- read_manifest(run_low)
assert_true(identical(as.integer(low_manifest$n_samples_preserved), 2L), "low-sample manifest preserves samples")

# ---- fixture 3: zero variance genes -> expression diagnostics skipped --------
samples_zero <- data.frame("Sample names" = c("Z1", "Z2", "Z3"),
                           Group = c("a", "b", "a"), check.names = FALSE, stringsAsFactors = FALSE)
samples_zero_file <- file.path(work, "samples_zero.tsv")
write_tsv(samples_zero, samples_zero_file)
zero_dir <- file.path(work, "counts_zero")
dir.create(zero_dir)
zero_genes <- c("G1", "G2", "G3", "G4")
zero_vals <- c(5, 10, 15, 20)
for (s in samples_zero[["Sample names"]]) {
  write.table(data.frame(zero_genes, zero_vals), file.path(zero_dir, paste0(s, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
run_zero <- run_qc(work, "zero", samples_zero_file, zero_dir,
                   models = list(list(name = "Group", slug = "group", formula = "~ Group")))
assert_true(run_zero$status == 0, paste("zero-variance QC failed:", run_zero$log))
zero_warn <- read_tsv(file.path(run_zero$qc, "warning_summary.tsv"))
assert_true(has_warn(zero_warn, "insufficient_variable_genes"), "zero-variance genes flagged")
zero_pca <- read_tsv(file.path(run_zero$qc, "pca_coordinates.tsv"))
assert_true(nrow(zero_pca) == 3L && all(is.na(zero_pca$PC1)),
            "PCA coordinates are NA when expression diagnostics are skipped")
zero_manifest <- read_manifest(run_zero)
assert_true(identical(zero_manifest$pca_status, "skipped"), "PCA status skipped recorded")
assert_true(identical(as.integer(zero_manifest$n_samples_preserved), 3L),
            "zero-variance run preserves all samples")

# ---- fixture 4: one sample -> graceful skips --------------------------------
samples_one <- data.frame("Sample names" = "O1", Condition = "a",
                          check.names = FALSE, stringsAsFactors = FALSE)
samples_one_file <- file.path(work, "samples_one.tsv")
write_tsv(samples_one, samples_one_file)
one_dir <- file.path(work, "counts_one")
dir.create(one_dir)
write.table(data.frame(c("G1", "G2", "G3"), c(5, 10, 15)), file.path(one_dir, "O1.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
run_one <- run_qc(work, "one", samples_one_file, one_dir,
                  models = list(list(name = "Condition", slug = "condition", formula = "~ Condition")))
assert_true(run_one$status == 0, paste("one-sample QC failed:", run_one$log))
one_warn <- read_tsv(file.path(run_one$qc, "warning_summary.tsv"))
assert_true(has_warn(one_warn, "low_sample_count"), "one-sample low count flagged")
assert_true(has_warn(one_warn, "insufficient_samples_for_expression_qc"),
            "one-sample expression skip flagged")
one_manifest <- read_manifest(run_one)
assert_true(identical(one_manifest$correlation_status, "skipped"), "correlation skipped for one sample")

# ---- fixture 5: shared fractional coverage policy ----------------------------
frac_dir <- file.path(work, "counts_frac")
dir.create(frac_dir)
frac_samples <- data.frame("Sample names" = c("F1", "F2"), Condition = c("a", "b"),
                           check.names = FALSE, stringsAsFactors = FALSE)
frac_samples_file <- file.path(work, "samples_frac.tsv")
write_tsv(frac_samples, frac_samples_file)
write.table(data.frame(c("G1", "G2", "G3"), c(1, 2.25, 3)), file.path(frac_dir, "F1.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(c("G1", "G2", "G3"), c(4, 5, 6)), file.path(frac_dir, "F2.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
run_frac_reject <- run_qc(work, "frac_reject", frac_samples_file, frac_dir)
assert_true(run_frac_reject$status != 0, "fractional counts rejected by default")
assert_true(grepl("Non-integer", run_frac_reject$log), "fractional reject error explains policy")
run_frac_round <- run_qc(work, "frac_round", frac_samples_file, frac_dir,
                         fractional_policy = "round")
assert_true(run_frac_round$status == 0, paste("fractional round QC failed:", run_frac_round$log))
frac_manifest <- read_manifest(run_frac_round)
assert_true(identical(as.integer(frac_manifest$counts_validation$fractional_counts$n_affected), 1L),
            "fractional rounding count recorded in QC manifest")

cat("OK: R QC tests passed\n")
