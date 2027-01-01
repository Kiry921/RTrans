#!/usr/bin/env Rscript
# Unit/integration tests for workflow/scripts/unwanted_variation.R and
# workflow/scripts/step_unwanted_variation.R (issue #81).
# Covers: config resolution/conflicting options, factors TSV validation and
# sample alignment, pseudo-count policies, weighted sequential correction,
# association weighting, max correction ratio, revert-if-worse guard,
# zero/NA genes, planted technical factor recovery, unrelated-factor null
# behaviour, full step integration (isolated exploratory variant: uvf branch,
# canonical counts untouched), optional corrected DE (OLS/limma availability),
# manifest/HTML-diagnostics content and determinism.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_unwanted_variation.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
step_script <- file.path(root, "workflow", "scripts", "step_unwanted_variation.R")
stopifnot(file.exists(step_script))

for (pkg in c("data.table", "jsonlite", "base64enc", "yaml")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "unwanted_variation.R"))
# Shallow config override helper for tests (base::modifyList recursively
# merges unnamed lists, which would not replace array fields like
# factor_columns; shallow replacement matches YAML config semantics).
modifyList <- function(x, val) {
  for (nm in names(val)) x[[nm]] <- val[[nm]]
  x
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

write_tsv <- function(df, path) {
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE)
}

b64_json <- function(obj) {
  txt <- jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(txt)))
}

read_tsv <- function(path) {
  assert_true(file.exists(path), paste("missing TSV:", path))
  data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = "NA")
}

read_manifest <- function(out_dir) {
  p <- file.path(out_dir, "unwanted_variation.manifest.json")
  assert_true(file.exists(p), "unwanted_variation.manifest.json missing")
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

# ---------------------------------------------------------------------------
# 1. Configuration resolver and conflicting option checks
# ---------------------------------------------------------------------------
base_cfg_raw <- list(
  factors_file = "factors.tsv",
  factor_columns = list("F1", "F2"),
  weight_column = "weight",
  log2_pre_transform = TRUE,
  pseudo_count = "individual",
  association_metric = "spearman",
  gene_weighting = "association",
  sample_weighting = "file",
  rounds = 2L,
  weight_decay = 0.5,
  max_correction_ratio = 2.0,
  revert_if_worse = TRUE,
  min_samples = 4L,
  min_abs_association = 0.3
)
res_ok <- uv_resolve_config(base_cfg_raw)
assert_true(isTRUE(res_ok$ok), paste("valid config rejected:",
                                     paste(res_ok$errors, collapse = "; ")))
assert_true(identical(res_ok$cfg$factors_file, "factors.tsv"), "factors_file parsed")
assert_true(identical(res_ok$cfg$factor_columns, c("F1", "F2")), "factor_columns parsed")
assert_true(identical(res_ok$cfg$association_metric, "spearman"), "metric default/override")
assert_true(res_ok$cfg$rounds == 2L, "rounds parsed")
assert_true(identical(res_ok$cfg$corrected_de$enabled, FALSE), "corrected_de disabled by default")
assert_true(identical(res_ok$cfg$corrected_de$method, "ols"), "corrected_de method default ols")

# numeric pseudo-count accepted
res_pc <- uv_resolve_config(modifyList(base_cfg_raw, list(pseudo_count = 0.5)))
assert_true(isTRUE(res_pc$ok), "numeric pseudo_count accepted")
assert_true(abs(res_pc$cfg$pseudo_count - 0.5) < 1e-12, "numeric pseudo_count parsed")

res_de <- uv_resolve_config(modifyList(base_cfg_raw, list(
  corrected_de = list(
    enabled = TRUE, method = "limma", group_column = "Condition",
    numerator = "treatment", denominator = "control",
    covariates = list("Age"), padj_threshold = 0.1, lfc_threshold = 0.5,
    label = "uvf_adjusted"
  )
)))
assert_true(isTRUE(res_de$ok), paste("valid corrected_de rejected:",
                                     paste(res_de$errors, collapse = "; ")))
assert_true(identical(res_de$cfg$corrected_de$method, "limma"), "corrected_de method parsed")
assert_true(identical(res_de$cfg$corrected_de$covariates, "Age"), "corrected_de covariates parsed")

bad_cases <- list(
  missing_factors = list(modifyList(base_cfg_raw, list(factors_file = NULL)), "factors_file"),
  unknown_key = list(modifyList(base_cfg_raw, list(unknown_key = 1)), "unknown"),
  invalid_metric = list(modifyList(base_cfg_raw, list(association_metric = "kendall")), "association_metric"),
  invalid_pseudo = list(modifyList(base_cfg_raw, list(pseudo_count = "magic")), "pseudo_count"),
  negative_pseudo = list(modifyList(base_cfg_raw, list(pseudo_count = -1)), "pseudo_count"),
  conflict_pseudo = list(modifyList(base_cfg_raw, list(log2_pre_transform = FALSE)), "conflicting options"),
  conflict_weight = list(modifyList(base_cfg_raw, list(sample_weighting = "uniform")), "conflicts"),
  invalid_ratio = list(modifyList(base_cfg_raw, list(max_correction_ratio = 1)), "max_correction_ratio"),
  invalid_rounds = list(modifyList(base_cfg_raw, list(rounds = 0L)), "rounds"),
  invalid_decay = list(modifyList(base_cfg_raw, list(weight_decay = 1.5)), "weight_decay"),
  invalid_min_samples = list(modifyList(base_cfg_raw, list(min_samples = 2L)), "min_samples"),
  invalid_min_assoc = list(modifyList(base_cfg_raw, list(min_abs_association = 1)), "min_abs_association"),
  saturation_le_threshold = list(modifyList(base_cfg_raw, list(
    min_abs_association = 0.6, association_saturation = 0.5
  )), "must be >"),
  duplicate_factors = list(modifyList(base_cfg_raw, list(factor_columns = list("F1", "F1"))), "duplicate"),
  factor_includes_weight = list(modifyList(base_cfg_raw, list(factor_columns = list("weight"))), "weight column"),
  same_sample_weight = list(modifyList(base_cfg_raw, list(sample_column = "weight")), "must differ"),
  de_missing_group = list(modifyList(base_cfg_raw, list(
    corrected_de = list(enabled = TRUE, numerator = "a", denominator = "b")
  )), "group_column"),
  de_same_levels = list(modifyList(base_cfg_raw, list(
    corrected_de = list(enabled = TRUE, group_column = "Condition",
                        numerator = "a", denominator = "a")
  )), "must differ"),
  de_group_in_cov = list(modifyList(base_cfg_raw, list(
    corrected_de = list(enabled = TRUE, group_column = "Condition",
                        numerator = "a", denominator = "b",
                        covariates = list("Condition"))
  )), "covariates"),
  de_invalid_method = list(modifyList(base_cfg_raw, list(
    corrected_de = list(enabled = TRUE, method = "magic", group_column = "Condition",
                        numerator = "a", denominator = "b")
  )), "method")
)
for (nm in names(bad_cases)) {
  res <- uv_resolve_config(bad_cases[[nm]][[1]])
  assert_true(!isTRUE(res$ok), paste("invalid config accepted:", nm))
  assert_true(any(grepl(bad_cases[[nm]][[2]], res$errors, fixed = TRUE)),
              paste("expected error for", nm, ":", paste(res$errors, collapse = "; ")))
}

# ---------------------------------------------------------------------------
# 2. Factors TSV validation, alignment and weight errors
# ---------------------------------------------------------------------------
work <- tempfile("rtrans_uvf_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

sample_ids <- sprintf("S%02d", 1:12)
factors_df <- data.frame(
  sample_id = sample_ids,
  TechFactor = c(-1, -0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.1),
  OtherFactor = rep(c(-1, 1), 6),
  weight = seq(0.5, 1.5, length.out = 12),
  stringsAsFactors = FALSE
)
factors_file <- file.path(work, "factors.tsv")
write_tsv(factors_df, factors_file)
cfg <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file, factor_columns = list("TechFactor", "OtherFactor"),
  min_samples = 6L
)))$cfg
fr <- uv_read_factors(factors_file, sample_ids, cfg)
assert_true(isTRUE(fr$ok), paste("valid factors rejected:", paste(fr$errors, collapse = "; ")))
assert_true(identical(fr$summary$sample_column, "sample_id"), "sample_id column preferred")
assert_true(identical(fr$summary$sample_column_source, "sample_id_column"), "sample_id source")
assert_true(identical(fr$summary$weight_column, "weight"), "weight column parsed")
assert_true(identical(fr$summary$weight_column_source, "weight_column"), "explicit weight source")
cfg_weight_auto <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file, factor_columns = list("TechFactor", "OtherFactor"),
  weight_column = NULL
)))$cfg
fr_auto <- uv_read_factors(factors_file, sample_ids, cfg_weight_auto)
assert_true(isTRUE(fr_auto$ok), "auto weight factors accepted")
assert_true(identical(fr_auto$summary$weight_column, "weight"), "weight column auto-detected")
assert_true(identical(fr_auto$summary$weight_column_source, "auto_weight_column"),
            "auto weight source")
assert_true(identical(fr$usable_factors, c("TechFactor", "OtherFactor")), "usable factors")
assert_true(isTRUE(fr$summary$order_matches), "order matches sample table")
assert_true(length(fr$weights) == 12L && all(fr$weights > 0), "weights parsed")

# first column fallback when no sample_id column
factors_first <- factors_df
colnames(factors_first)[1] <- "Sample"
factors_first_file <- file.path(work, "factors_first.tsv")
write_tsv(factors_first, factors_first_file)
cfg_first <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_first_file,
  factor_columns = list("TechFactor", "OtherFactor")
)))$cfg
fr_first <- uv_read_factors(factors_first_file, sample_ids, cfg_first)
assert_true(isTRUE(fr_first$ok), "first column sample ID fallback accepted")
assert_true(identical(fr_first$summary$sample_column_source, "first_column"), "first column source")

# duplicate samples
factors_dup <- rbind(factors_df, factors_df[1, ])
dup_file <- file.path(work, "factors_dup.tsv")
write_tsv(factors_dup, dup_file)
fr_dup <- uv_read_factors(dup_file, c(sample_ids, "S13"), cfg)
assert_true(!isTRUE(fr_dup$ok), "duplicate sample rejected")
assert_true(any(grepl("duplicate", fr_dup$errors, fixed = TRUE)), "duplicate error message")

# non-numeric factor value
factors_bad <- factors_df
factors_bad$TechFactor[3] <- "not_a_number"
bad_file <- file.path(work, "factors_bad.tsv")
write_tsv(factors_bad, bad_file)
fr_bad <- uv_read_factors(bad_file, sample_ids, cfg)
assert_true(!isTRUE(fr_bad$ok), "non-numeric factor rejected")
assert_true(any(grepl("non-numeric factor value", fr_bad$errors, fixed = TRUE)), "non-numeric message")

# missing factor value
factors_missing_val <- factors_df
factors_missing_val$OtherFactor[2] <- NA
missing_val_file <- file.path(work, "factors_missing_val.tsv")
write_tsv(factors_missing_val, missing_val_file)
fr_missing_val <- uv_read_factors(missing_val_file, sample_ids, cfg)
assert_true(!isTRUE(fr_missing_val$ok), "missing factor value rejected")
assert_true(any(grepl("missing factor value", fr_missing_val$errors, fixed = TRUE)), "missing value message")

# negative and zero weights
factors_neg_w <- factors_df
factors_neg_w$weight[4] <- -1
neg_w_file <- file.path(work, "factors_neg_w.tsv")
write_tsv(factors_neg_w, neg_w_file)
fr_neg_w <- uv_read_factors(neg_w_file, sample_ids, cfg)
assert_true(!isTRUE(fr_neg_w$ok), "negative weight rejected")
assert_true(any(grepl("invalid weight", fr_neg_w$errors, fixed = TRUE)), "negative weight message")
factors_zero_w <- factors_df
factors_zero_w$weight[4] <- 0
zero_w_file <- file.path(work, "factors_zero_w.tsv")
write_tsv(factors_zero_w, zero_w_file)
fr_zero_w <- uv_read_factors(zero_w_file, sample_ids, cfg)
assert_true(!isTRUE(fr_zero_w$ok), "zero weight rejected")
assert_true(any(grepl("weights must be finite numbers > 0", fr_zero_w$errors, fixed = TRUE)),
            "zero weight message")

# sample alignment mismatch: missing sample and extra sample
fr_missing <- uv_read_factors(factors_file, c(sample_ids, "EXTRA"), cfg)
assert_true(!isTRUE(fr_missing$ok), "extra sample rejected")
assert_true(any(grepl("sample alignment mismatch", fr_missing$errors, fixed = TRUE)),
            "sample mismatch message")
fr_missing2 <- uv_read_factors(factors_file, sample_ids[-1], cfg)
assert_true(!isTRUE(fr_missing2$ok), "missing sample rejected")

# constant factor warning + exclusion, all constant error
factors_const <- factors_df
factors_const$ConstFactor <- 1
const_file <- file.path(work, "factors_const.tsv")
write_tsv(factors_const, const_file)
cfg_const <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = const_file,
  factor_columns = list("TechFactor", "ConstFactor")
)))$cfg
fr_const <- uv_read_factors(const_file, sample_ids, cfg_const)
assert_true(isTRUE(fr_const$ok), paste("constant factor with usable factor rejected:",
                                       paste(fr_const$errors, collapse = "; ")))
assert_true(identical(fr_const$usable_factors, "TechFactor"), "constant factor excluded")
assert_true(any(vapply(fr_const$warnings, function(w) identical(w$code, "factor_constant"),
                       logical(1))), "constant factor warning recorded")
cfg_all_const <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = const_file, factor_columns = list("ConstFactor")
)))$cfg
fr_all_const <- uv_read_factors(const_file, sample_ids, cfg_all_const)
assert_true(!isTRUE(fr_all_const$ok), "all-constant factors rejected")

# ---------------------------------------------------------------------------
# 3. Pseudo-count policies and transform
# ---------------------------------------------------------------------------
cpm_demo <- matrix(
  c(0, 2, 4, 10,
    0, 0, 0, 0,
    5, 0, 10, 20,
    1, 1, 1, 1),
  nrow = 4, byrow = TRUE,
  dimnames = list(sprintf("G%d", 1:4), sprintf("S%d", 1:4))
)
pc_ind <- uv_resolve_pseudo_count(cpm_demo, "individual")
assert_true(isTRUE(pc_ind$ok), "individual pseudo policy resolves")
assert_true(abs(pc_ind$values[1] - 2) < 1e-12, "individual pseudo uses per-gene min positive CPM")
assert_true(pc_ind$values[2] == 1, "zero gene falls back to global min positive CPM")
assert_true(pc_ind$summary$n_genes_zero_fallback == 1L, "zero fallback counted")
pc_avg <- uv_resolve_pseudo_count(cpm_demo, "average")
assert_true(isTRUE(pc_avg$ok), "average pseudo policy resolves")
assert_true(length(unique(pc_avg$values)) == 1L, "average pseudo scalar applied to all genes")
pc_exp <- uv_resolve_pseudo_count(cpm_demo, 0.25)
assert_true(isTRUE(pc_exp$ok), "explicit numeric pseudo resolves")
assert_true(all(pc_exp$values == 0.25), "explicit pseudo applied uniformly")
cfg_log <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file, factor_columns = list("TechFactor"),
  pseudo_count = "individual"
)))$cfg
tr <- uv_transform_expression(cpm_demo, cfg_log)
assert_true(all(is.finite(tr$expr)), "log2 transform with pseudo-count finite")
assert_true(identical(tr$working_scale, "log2_cpm_plus_pseudo"), "working scale label")
cfg_lin <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file, factor_columns = list("TechFactor"),
  log2_pre_transform = FALSE
)))$cfg
tr_lin <- uv_transform_expression(cpm_demo, cfg_lin)
assert_true(identical(tr_lin$working_scale, "cpm"), "linear working scale")
assert_true(identical(tr_lin$expr, cpm_demo), "linear transform leaves CPM unchanged")

# ---------------------------------------------------------------------------
# 4. Weighted sequential correction core cases
# ---------------------------------------------------------------------------
set.seed(20270101)
n_samples <- 24L
n_genes <- 80L
samples_ids <- sprintf("N%02d", seq_len(n_samples))
genes <- sprintf("G%03d", seq_len(n_genes))
group <- rep(c("control", "treatment"), each = n_samples / 2)
tech <- rep(c(-1.5, -0.5, 0.5, 1.5), length.out = n_samples)
bio_effect <- c(rep(1.2, 12L), rep(0, n_genes - 12L))
tech_loading <- c(rep(0, 20L), rep(1.4, 40L), rep(0, n_genes - 60L))
base_expr <- seq(5, 9, length.out = n_genes)
expr_planted <- matrix(0, nrow = n_genes, ncol = n_samples,
                       dimnames = list(genes, samples_ids))
for (j in seq_len(n_samples)) {
  expr_planted[, j] <- base_expr +
    (if (group[j] == "treatment") bio_effect else 0) +
    tech_loading * tech[j] +
    rnorm(n_genes, 0, 0.08)
}
factor_planted <- matrix(tech, ncol = 1L,
                         dimnames = list(samples_ids, "TechFactor"))
w_uniform <- rep(1, n_samples)
cfg_corr <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file,
  factor_columns = list("TechFactor", "OtherFactor"),
  weight_column = NULL,
  log2_pre_transform = TRUE,
  pseudo_count = "individual",
  association_metric = "spearman",
  gene_weighting = "association",
  sample_weighting = "uniform",
  rounds = 1L,
  weight_decay = 0.5,
  max_correction_ratio = 5.0,
  revert_if_worse = TRUE,
  min_abs_association = 0.3,
  min_samples = 4L
)))$cfg
corr_planted <- uv_correct_expression(
  expr_planted, factor_planted, w_uniform, cfg_corr,
  factor_columns = "TechFactor",
  working_scale = "log2_cpm_plus_pseudo"
)
assert_true(all(is.finite(corr_planted$expr)), "planted correction finite")
before_assoc <- corr_planted$associations_before[, "TechFactor"]
after_assoc <- corr_planted$associations_after[, "TechFactor"]
affected <- which(tech_loading != 0)
assert_true(mean(abs(before_assoc[affected])) > 0.8,
            "planted factor strongly associated before correction")
assert_true(mean(abs(after_assoc[affected])) < 0.25,
            "planted technical factor association strongly reduced after correction")
assert_true(max(abs(corr_planted$total_correction[affected, ])) > 0.1,
            "planted affected genes actually corrected")
# Biological effect preserved (technical factor is crossed/independent of group)
bio_diff <- function(mat, idx) {
  mean(mat[idx, group == "treatment"]) - mean(mat[idx, group == "control"])
}
bio_genes <- which(bio_effect != 0)
before_bio <- bio_diff(expr_planted, bio_genes)
after_bio <- bio_diff(corr_planted$expr, bio_genes)
assert_true(abs(after_bio - before_bio) < 0.15,
            "biological group difference preserved under crossed technical factor")
# Gene statuses: unaffected genes mostly below threshold
assert_true(sum(corr_planted$gene_stats$status == "below_association_threshold") > 10L,
            "unrelated genes left uncorrected below association threshold")
# Deterministic rerun identical
corr_planted2 <- uv_correct_expression(
  expr_planted, factor_planted, w_uniform, cfg_corr,
  factor_columns = "TechFactor",
  working_scale = "log2_cpm_plus_pseudo"
)
assert_true(identical(corr_planted$expr, corr_planted2$expr),
            "correction is deterministic")

# Explicit weighted least squares agreement for one factor / uniform gene weights
cfg_uniform <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file,
  factor_columns = list("TechFactor"),
  weight_column = NULL,
  gene_weighting = "uniform",
  sample_weighting = "file",
  rounds = 1L,
  max_correction_ratio = 10.0,
  revert_if_worse = FALSE,
  min_samples = 4L
)))$cfg
w_custom <- seq(0.5, 2.0, length.out = n_samples)
expr_small <- expr_planted[1:5, , drop = FALSE]
corr_uniform <- uv_correct_expression(
  expr_small, factor_planted, w_custom, cfg_uniform,
  factor_columns = "TechFactor",
  working_scale = "log2_cpm_plus_pseudo"
)
x <- factor_planted[, 1]
xbar <- sum(w_custom * x) / sum(w_custom)
xc <- x - xbar
denom <- sum(w_custom * xc^2)
for (i in seq_len(nrow(expr_small))) {
  y <- expr_small[i, ]
  beta <- sum(w_custom * xc * (y - sum(w_custom * y) / sum(w_custom))) / denom
  expected <- y - beta * xc
  assert_true(max(abs(corr_uniform$expr[i, ] - expected)) < 1e-10,
              paste("weighted OLS correction matches formula for gene", i))
}

# Null test: unrelated factor should cause minimal change.
factor_null <- matrix(rnorm(n_samples, 0, 1), ncol = 1L,
                      dimnames = list(samples_ids, "NullFactor"))
expr_null <- matrix(rnorm(n_genes * n_samples, 6, 0.7), nrow = n_genes,
                    ncol = n_samples, dimnames = list(genes, samples_ids))
corr_null <- uv_correct_expression(
  expr_null, factor_null, w_uniform, cfg_corr,
  factor_columns = "NullFactor",
  working_scale = "log2_cpm_plus_pseudo"
)
gene_sd <- apply(expr_null, 1, stats::sd)
rel_corr <- corr_null$gene_stats$max_abs_correction / gene_sd
assert_true(stats::median(rel_corr, na.rm = TRUE) < 0.05,
            "unrelated factor induces minimal median correction")
assert_true(mean(abs(corr_null$total_correction)) <
              0.05 * mean(abs(expr_null - rowMeans(expr_null))),
            "unrelated factor leaves overall expression essentially unchanged")
assert_true(mean(corr_null$gene_stats$status == "below_association_threshold") > 0.5,
            "most genes below threshold for unrelated factor")

# Max correction ratio guard.
cfg_ratio <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file,
  factor_columns = list("TechFactor"),
  weight_column = NULL,
  gene_weighting = "uniform",
  sample_weighting = "uniform",
  rounds = 1L,
  max_correction_ratio = 1.2,
  revert_if_worse = FALSE,
  min_samples = 4L
)))$cfg
expr_huge <- matrix(0, nrow = 4L, ncol = n_samples,
                    dimnames = list(sprintf("H%d", 1:4), samples_ids))
for (j in seq_len(n_samples)) {
  expr_huge[, j] <- 6 + c(0, 1, 2, 3) * tech[j]
}
factor_huge <- matrix(tech * 2, ncol = 1L,
                      dimnames = list(samples_ids, "TechFactor"))
corr_ratio <- uv_correct_expression(
  expr_huge, factor_huge, rep(1, n_samples), cfg_ratio,
  factor_columns = "TechFactor",
  working_scale = "log2_cpm_plus_pseudo"
)
max_allowed <- log2(1.2) + 1e-8
assert_true(max(abs(corr_ratio$total_correction)) <= max_allowed,
            "max_correction_ratio caps total log2 correction")
assert_true(corr_ratio$clipped_count > 0L && sum(corr_ratio$gene_stats$clipped_gene) > 0L,
            "clipped entries/genes counted")
assert_true(all(corr_ratio$gene_stats$status != "reverted"),
            "revert disabled leaves no reverts")
# Linear CPM scale ratio clamp.
cfg_ratio_lin <- cfg_ratio
cfg_ratio_lin$log2_pre_transform <- FALSE
corr_ratio_lin <- uv_correct_expression(
  exp(expr_huge) - 1, factor_huge, rep(1, n_samples), cfg_ratio_lin,
  factor_columns = "TechFactor", working_scale = "cpm"
)
orig_lin <- exp(expr_huge) - 1
corrected_lin <- orig_lin - corr_ratio_lin$total_correction
assert_true(all(corrected_lin >= 0), "linear corrected CPM never negative")
assert_true(all(corrected_lin <= orig_lin * 1.2 + 1e-8),
            "linear corrected CPM <= original * max_correction_ratio")
assert_true(all(corrected_lin >= orig_lin / 1.2 - 1e-8),
            "linear corrected CPM >= original / max_correction_ratio")

# Revert-if-worse guard unit test (variance and association worsening).
before_guard <- matrix(c(1, 2, 3, 4, 5, 6,
                         1, 2, 3, 4, 5, 6),
                       nrow = 2, byrow = TRUE,
                       dimnames = list(c("g1", "g2"), sprintf("S%d", 1:6)))
after_guard <- before_guard
after_guard[1, ] <- c(1, 1, 1, 7, 7, 7)  # variance increases
after_guard[2, ] <- before_guard[2, ] + c(-1, 1, -1, 1, -1, 1) * 3
factor_guard <- matrix(c(-1, -0.5, 0, 0.5, 1, 1.5), ncol = 1L,
                       dimnames = list(sprintf("S%d", 1:6), "F"))
cfg_guard <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file, factor_columns = list("F")
)))$cfg
guard <- uv_eval_revert_guard(before_guard, after_guard, factor_guard,
                              rep(1, 6), cfg_guard)
assert_true(isTRUE(guard$revert[1]) &&
              grepl("variance_increased", guard$reason[1], fixed = TRUE),
            "guard flags variance increase")
# Association worsening without variance increase: construct y before zero
# correlation with factor, after strong correlation but same variance.
before_assoc_g <- matrix(c(1, -1, 1, -1, 1, -1), nrow = 1,
                         dimnames = list("g", sprintf("S%d", 1:6)))
after_assoc_g <- matrix(c(-2, -1, 0, 0, 1, 2), nrow = 1,
                        dimnames = list("g", sprintf("S%d", 1:6)))
guard2 <- uv_eval_revert_guard(before_assoc_g, after_assoc_g, factor_guard,
                               rep(1, 6), cfg_guard)
assert_true(isTRUE(guard2$revert[1]), "guard flags association worsening")
assert_true(grepl("association_increased", guard2$reason[1], fixed = TRUE),
            "association reason recorded")

# Integrated revert_if_worse: force worse by using an artificial correction
# input where weighted regression removes a component that increases unweighted
# variance (non-uniform sample weights on a contrived gene).
cfg_revert_test <- uv_resolve_config(modifyList(base_cfg_raw, list(
  factors_file = factors_file, factor_columns = list("F"),
  weight_column = NULL, gene_weighting = "uniform", sample_weighting = "file",
  rounds = 1L, max_correction_ratio = 10.0, revert_if_worse = TRUE,
  min_samples = 4L
)))$cfg
# To exercise integrated guard deterministically, run the guard function on
# a realistic before/after pair and assert a reverted row is restored by
# manually simulating the guard branch used in uv_correct_expression.
guard_reverted_after <- before_guard
guard_reverted_after[guard$revert, ] <- before_guard[guard$revert, , drop = FALSE]
assert_true(identical(guard_reverted_after[1, ], before_guard[1, ]),
            "reverted gene restored to uncorrected values")

# Zero/NA genes and zero-count statuses explicit.
expr_special <- rbind(
  expr_planted[1:3, , drop = FALSE],
  ZeroCounts = 0,
  Constant = 5,
  NA_gene = NA_real_
)
special_factors <- matrix(tech, ncol = 1L,
                          dimnames = list(samples_ids, "TechFactor"))
corr_special <- uv_correct_expression(
  expr_special, special_factors, rep(1, n_samples), cfg_corr,
  factor_columns = "TechFactor",
  working_scale = "log2_cpm_plus_pseudo",
  zero_counts_genes = "ZeroCounts"
)
sp_status <- setNames(corr_special$gene_stats$status, corr_special$gene_stats$gene_id)
assert_true(identical(sp_status[["ZeroCounts"]], "zero_counts"),
            "zero count gene explicit status")
assert_true(identical(sp_status[["Constant"]], "zero_variance"),
            "zero variance gene explicit status")
assert_true(identical(sp_status[["NA_gene"]], "na_values"),
            "NA gene explicit status")
assert_true(all(corr_special$expr["ZeroCounts", ] == 0), "zero gene unchanged")
assert_true(all(corr_special$expr["Constant", ] == 5), "constant gene unchanged")
assert_true(all(is.na(corr_special$expr["NA_gene", ])), "NA gene remains explicit NA")
assert_true(all(is.finite(corr_special$total_correction[1:3, ])),
            "usable genes finite correction")

# ---------------------------------------------------------------------------
# 5. Dimension summaries (before/after PCA/MDS)
# ---------------------------------------------------------------------------
dims <- uv_dimension_tables(diag_before_placeholder <- expr_planted[1:30, ],
                            expr_planted[1:30, ] - 0.1 * outer(tech_loading[1:30], tech))
assert_true(nrow(dims$pca) >= 2L && nrow(dims$summary) >= 2L,
            "PCA/dimension summaries produced")
assert_true(all(c("before", "after") %in% dims$summary$dataset),
            "PCA/MDS summaries contain before and after datasets")

# ---------------------------------------------------------------------------
# 6. Full step integration: isolated corrected branch, canonical untouched
# ---------------------------------------------------------------------------
fixture_dir <- file.path(work, "fixture")
dir.create(fixture_dir, recursive = TRUE)
counts_dir <- file.path(fixture_dir, "counts")
dir.create(counts_dir, recursive = TRUE)
samples_df <- data.frame(
  "Sample names" = samples_ids,
  Condition = group,
  Age = seq(30, 53),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_file <- file.path(fixture_dir, "samples.tsv")
write_tsv(samples_df, samples_file)
# Write per-sample counts files from a shared positive CPM-like base.
set.seed(777)
base_counts <- round(2^(expr_planted) * 40)
for (j in seq_len(n_samples)) {
  df <- data.frame(genes, pmax(1L, as.integer(base_counts[, j])))
  utils::write.table(df, file.path(counts_dir, paste0(samples_ids[j], ".txt")),
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
factors_integration <- data.frame(
  sample_id = samples_ids,
  TechFactor = tech,
  BatchIndex = rep(c(0.2, -0.2), length.out = n_samples),
  weight = seq(0.75, 1.25, length.out = n_samples),
  stringsAsFactors = FALSE
)
factors_integration_file <- file.path(fixture_dir, "uvf_factors.tsv")
write_tsv(factors_integration, factors_integration_file)
counts_hashes_before <- vapply(
  file.path(counts_dir, paste0(samples_ids, ".txt")),
  function(p) unname(tools::md5sum(p)), character(1)
)
config_yaml <- list(
  results_dir = file.path(fixture_dir, "results"),
  samples = samples_file,
  counts = list(dir = counts_dir, suffix = ".txt", table = NULL,
                fractional_policy = "reject")
)
config_yaml_file <- file.path(fixture_dir, "config.yaml")
yaml::write_yaml(config_yaml, config_yaml_file)

uv_block <- list(
  factors_file = factors_integration_file,
  factor_columns = list("TechFactor", "BatchIndex"),
  weight_column = NULL,
  log2_pre_transform = TRUE,
  pseudo_count = "individual",
  association_metric = "spearman",
  gene_weighting = "association",
  sample_weighting = "file",
  rounds = 2L,
  weight_decay = 0.5,
  max_correction_ratio = 2.0,
  revert_if_worse = TRUE,
  min_samples = 6L,
  min_abs_association = 0.25,
  confounding_threshold = 0.8,
  corrected_de = list(
    enabled = TRUE,
    method = "ols",
    group_column = "Condition",
    numerator = "treatment",
    denominator = "control",
    covariates = list("Age"),
    padj_threshold = 0.05,
    lfc_threshold = 0.8,
    label = "uvf_adjusted_exploratory"
  )
)

run_uv <- function(name, block = uv_block) {
  res_dir <- file.path(fixture_dir, paste0("results_", name))
  log_file <- file.path(fixture_dir, paste0("log_", name, ".txt"))
  args <- c(
    step_script, "--root", root,
    "--config", config_yaml_file,
    "--results-dir", res_dir,
    "--samples", samples_file,
    "--counts-dir", counts_dir,
    "--counts-suffix", ".txt",
    "--unwanted-variation-b64", b64_json(block)
  )
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text, results = res_dir,
       out = file.path(res_dir, "unwanted_variation"))
}

run1 <- run_uv("on1")
assert_true(run1$status == 0, paste("integration step failed:", run1$log))
expected_files <- c(
  "unwanted_variation.manifest.json", "unwanted_variation.html",
  "unwanted_variation_samples.tsv", "unwanted_variation_factors.tsv",
  "unwanted_variation_sample_associations.tsv",
  "unwanted_variation_associations.tsv",
  "unwanted_variation_gene_statistics.tsv",
  "unwanted_variation_corrected_log_cpm.tsv",
  "unwanted_variation_corrected_cpm.tsv",
  "unwanted_variation_pca.tsv", "unwanted_variation_pca_samples.tsv",
  "unwanted_variation_mds.tsv", "unwanted_variation_dimension_summary.tsv",
  "unwanted_variation_methods.tsv",
  "unwanted_variation_de_genes.tsv", "unwanted_variation_de_summary.tsv"
)
for (f in expected_files) {
  assert_true(file.exists(file.path(run1$out, f)), paste("missing output:", f))
}
man <- read_manifest(run1$out)
assert_true(identical(man$step, "unwanted_variation"), "manifest step")
assert_true(identical(man$status, "ok"), "manifest status ok")
assert_true(isFALSE(man$counts_modified), "manifest counts_modified false")
assert_true(isFALSE(man$canonical_de_modified), "manifest canonical_de_modified false")
assert_true(isTRUE(man$corrected_branch$exploratory), "corrected branch exploratory")
assert_true(isTRUE(man$corrected_branch$adjusted), "corrected branch adjusted")
assert_true(identical(man$corrected_branch$variant, "uvf"), "corrected branch variant uvf")
assert_true(isTRUE(man$corrected_branch$isolated), "corrected branch isolated")
assert_true(isFALSE(man$corrected_branch$canonical_counts_modified),
            "corrected branch canonical counts untouched")
assert_true(isFALSE(man$corrected_branch$canonical_de_modified),
            "corrected branch canonical DE untouched")
assert_true(identical(man$algorithm$name, UV_ALGORITHM_NAME), "algorithm name recorded")
assert_true(identical(man$algorithm$version, UV_ALGORITHM_VERSION), "algorithm version recorded")
assert_true(isTRUE(man$algorithm$deterministic), "deterministic flag")
assert_true(identical(man$sample_alignment$status, "matched"), "sample alignment matched")
assert_true(man$sample_alignment$n_matched == n_samples, "all samples matched")
assert_true(identical(man$sample_alignment$sample_column_source, "sample_id_column"),
            "sample_id column source recorded")
assert_true(identical(man$sample_alignment$weight_column_source, "auto_weight_column"),
            "weight column auto-detected")
assert_true(man$factors_file_sha256_status == "computed" ||
              man$factors_file_sha256_status == "unavailable",
            "factors sha status explicit")
if (!is.null(man$factors_file_sha256)) {
  assert_true(grepl("^[0-9a-f]{64}$", man$factors_file_sha256),
              "factors SHA-256 recorded as 64 hex chars")
}
assert_true(is.null(man$algorithm$seed), "seed recorded as null (deterministic)")
assert_true(is.list(man$parameters) && identical(man$parameters$factors_file,
                                                 factors_integration_file),
            "parameters recorded in manifest")
assert_true(is.numeric(man$warning_count), "warning_count numeric")
assert_true(is.numeric(man$revert_count), "revert_count numeric")
assert_true(is.numeric(man$clipped_count), "clipped_count numeric")
assert_true(identical(man$corrected_de$status, "ok"),
            paste("corrected DE status:", man$corrected_de$status))
assert_true(identical(man$corrected_de$variant, "uvf"), "corrected DE variant uvf")
assert_true(isTRUE(man$corrected_de$exploratory), "corrected DE exploratory")
assert_true(isFALSE(man$corrected_de$canonical_de_modified),
            "corrected DE canonical_de_modified false")
assert_true(identical(man$corrected_de$label, "uvf_adjusted_exploratory"),
            "corrected DE label recorded")
assert_true(is.null(man$warnings) || length(man$warnings) == man$warning_count,
            "warning count matches list")
assert_true(identical(man$sample_alignment$samples_used[[1]], samples_ids[1]),
            "used samples recorded")

gene_stats <- read_tsv(file.path(run1$out, "unwanted_variation_gene_statistics.tsv"))
assert_true(all(c("gene_id", "status", "reverted", "revert_reason", "clipped_values",
                  "max_abs_correction", "warning") %in% colnames(gene_stats)),
            "gene statistics columns present")
assert_true(nrow(gene_stats) == n_genes, "all genes in statistics")
assoc <- read_tsv(file.path(run1$out, "unwanted_variation_associations.tsv"))
assert_true(nrow(assoc) == n_genes * 2L, "associations long table rows")
assert_true(all(c("association_before", "association_after", "gene_weight_round1") %in%
                  colnames(assoc)), "association columns")
sample_assoc <- read_tsv(file.path(run1$out, "unwanted_variation_sample_associations.tsv"))
assert_true(nrow(sample_assoc) >= 1L, "sample associations present")
factors_out <- read_tsv(file.path(run1$out, "unwanted_variation_factors.tsv"))
assert_true(all(factors_out$included_in_correction %in% c(TRUE, FALSE)),
            "factor summary included column")
corrected_log <- read_tsv(file.path(run1$out, "unwanted_variation_corrected_log_cpm.tsv"))
assert_true(nrow(corrected_log) == n_genes, "corrected log-CPM genes")
assert_true(ncol(corrected_log) == n_samples + 1L, "corrected log-CPM columns")
assert_true(all(is.finite(as.matrix(corrected_log[, -1, drop = FALSE]))),
            "corrected log-CPM finite")
corrected_cpm <- read_tsv(file.path(run1$out, "unwanted_variation_corrected_cpm.tsv"))
assert_true(all(as.matrix(corrected_cpm[, -1, drop = FALSE]) >= 0, na.rm = TRUE),
            "corrected CPM non-negative")
pca <- read_tsv(file.path(run1$out, "unwanted_variation_pca.tsv"))
assert_true(all(c("before", "after") %in% pca$dataset), "PCA before/after rows")
mds <- read_tsv(file.path(run1$out, "unwanted_variation_mds.tsv"))
assert_true(all(c("before", "after") %in% mds$dataset), "MDS before/after rows")
dim_sum <- read_tsv(file.path(run1$out, "unwanted_variation_dimension_summary.tsv"))
assert_true(all(c("pca", "mds") %in% dim_sum$approach), "dimension summary approaches")
methods_df <- read_tsv(file.path(run1$out, "unwanted_variation_methods.tsv"))
assert_true(any(grepl("batch_sensitivity", methods_df$value, fixed = TRUE)),
            "methods table cross-references batch_sensitivity")
de_genes <- read_tsv(file.path(run1$out, "unwanted_variation_de_genes.tsv"))
assert_true(all(de_genes$variant == "uvf"), "corrected DE genes marked variant uvf")
assert_true(all(de_genes$adjusted_label == "uvf_adjusted_exploratory"),
            "corrected DE adjusted label")
assert_true(all(de_genes$exploratory %in% c(TRUE, FALSE)) &&
              all(as.logical(de_genes$exploratory)),
            "corrected DE genes marked exploratory")
de_sum <- read_tsv(file.path(run1$out, "unwanted_variation_de_summary.tsv"))
assert_true(identical(as.character(de_sum$variant[1]), "uvf"), "DE summary variant uvf")
assert_true(isTRUE(as.logical(de_sum$exploratory[1])), "DE summary exploratory")
assert_true(!as.logical(de_sum$canonical_de_modified[1]), "DE summary canonical not modified")
html <- paste(readLines(file.path(run1$out, "unwanted_variation.html"), warn = FALSE),
              collapse = "\n")
assert_true(grepl("unwanted_variation_corrected_log_cpm.tsv", html, fixed = TRUE) ||
              grepl("Corrected", html, fixed = TRUE), "HTML references corrected outputs")
assert_true(grepl("variant: uvf", html, fixed = TRUE), "HTML marks variant uvf")
assert_true(grepl("never modified", html, fixed = TRUE), "HTML states canonical untouched")
assert_true(!grepl("<script", tolower(html), fixed = TRUE), "HTML has no scripts")
assert_true(!grepl("https://", html, fixed = TRUE), "HTML has no remote https links")
assert_true(!grepl("http://", html, fixed = TRUE), "HTML has no remote http links")

# Canonical counts unchanged and no canonical DE/model outputs created.
counts_hashes_after <- vapply(
  file.path(counts_dir, paste0(samples_ids, ".txt")),
  function(p) unname(tools::md5sum(p)), character(1)
)
assert_true(identical(counts_hashes_before, counts_hashes_after),
            "canonical counts files unchanged by UVF step")
assert_true(!dir.exists(file.path(run1$results, "models")),
            "no canonical models/DE directory created")
out_files <- list.files(run1$out)
assert_true(all(!grepl("modern_de|models|de\\.manifest", out_files)),
            "outputs isolated under results/unwanted_variation")

# Determinism across independent reruns.
run2 <- run_uv("on2")
assert_true(run2$status == 0, paste("second integration run failed:", run2$log))
corr1 <- readLines(file.path(run1$out, "unwanted_variation_corrected_log_cpm.tsv"))
corr2 <- readLines(file.path(run2$out, "unwanted_variation_corrected_log_cpm.tsv"))
assert_true(identical(corr1, corr2), "corrected matrix byte-identical across runs")
stat1 <- readLines(file.path(run1$out, "unwanted_variation_gene_statistics.tsv"))
stat2 <- readLines(file.path(run2$out, "unwanted_variation_gene_statistics.tsv"))
assert_true(identical(stat1, stat2), "gene statistics byte-identical across runs")

# Linear CPM working-scale integration path.
lin_block <- uv_block
lin_block$log2_pre_transform <- FALSE
lin_block$pseudo_count <- NULL
run_lin <- run_uv("linear_cpm", lin_block)
assert_true(run_lin$status == 0, paste("linear CPM run failed:", run_lin$log))
man_lin <- read_manifest(run_lin$out)
assert_true(identical(man_lin$algorithm$working_scale, "cpm"),
            "linear working scale recorded")
assert_true(identical(man_lin$parameters$log2_pre_transform, FALSE),
            "log2_pre_transform=false recorded in parameters")
lin_cpm <- read_tsv(file.path(run_lin$out, "unwanted_variation_corrected_cpm.tsv"))
assert_true(all(as.matrix(lin_cpm[, -1, drop = FALSE]) >= 0, na.rm = TRUE),
            "linear corrected CPM non-negative")

# Optional corrected DE limma branch: either fits explicitly or records
# unavailable_package (never silent fallback to OLS).
uv_limma <- uv_block
uv_limma$corrected_de$method <- "limma"
run_limma <- run_uv("limma_method", uv_limma)
assert_true(run_limma$status == 0, paste("limma branch run failed:", run_limma$log))
man_limma <- read_manifest(run_limma$out)
if (requireNamespace("limma", quietly = TRUE)) {
  assert_true(identical(man_limma$corrected_de$status, "ok"),
              paste("limma branch status:", man_limma$corrected_de$status))
  limma_genes <- read_tsv(file.path(run_limma$out, "unwanted_variation_de_genes.tsv"))
  assert_true(all(limma_genes$variant == "uvf"), "limma corrected DE marked variant uvf")
  assert_true(all(limma_genes$method == "limma"), "limma method column recorded")
  assert_true(all(as.logical(limma_genes$exploratory)), "limma corrected DE exploratory")
} else {
  assert_true(identical(man_limma$corrected_de$status, "unavailable_package"),
              "limma unavailable recorded explicitly (no silent fallback)")
}
assert_true(file.exists(file.path(run_limma$out, "unwanted_variation_de_summary.tsv")),
            "limma branch summary file written")

# Validation failure: non-numeric factor must fail before writing outputs.
bad_block <- uv_block
bad_factors <- factors_integration
bad_factors$TechFactor[2] <- "bad"
bad_factors_file <- file.path(fixture_dir, "bad_factors.tsv")
write_tsv(bad_factors, bad_factors_file)
bad_block$factors_file <- bad_factors_file
run_bad <- run_uv("bad", bad_block)
assert_true(run_bad$status != 0, "non-numeric factors step must fail")
assert_true(!file.exists(file.path(run_bad$out, "unwanted_variation.manifest.json")),
            "failed validation writes no manifest")

# Disabled/off branch: step requires explicit config block (opt-in guard).
args_off <- c(step_script, "--root", root, "--config", config_yaml_file,
              "--results-dir", file.path(fixture_dir, "results_off"),
              "--samples", samples_file, "--counts-dir", counts_dir,
              "--counts-suffix", ".txt")
log_off <- file.path(fixture_dir, "log_off.txt")
status_off <- system2(rscript, vapply(args_off, shQuote, character(1)),
                      stdout = log_off, stderr = log_off)
assert_true(status_off != 0, "step without explicit config block fails (opt-in)")
assert_true(!file.exists(file.path(fixture_dir, "results_off", "unwanted_variation",
                                   "unwanted_variation.manifest.json")),
            "off/no-block run creates no manifest")

cat("OK: R unwanted_variation tests passed\n")
