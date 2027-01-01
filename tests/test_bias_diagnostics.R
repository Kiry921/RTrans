#!/usr/bin/env Rscript
# Unit/integration tests for workflow/scripts/step_bias_diagnostics.R and
# workflow/scripts/bias_diagnostics.R (issue #87).
# Covers: config/validation errors, deterministic binning, planted
# length-dependent effect detection, unrelated-length and strength=0 no-change
# guards, forced slope/intercept, bad-fit ignore/error policies, group
# confounding warnings, isolated adjusted branch, deterministic outputs and
# unchanged default DE/counts.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_bias_diagnostics.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
step_script <- file.path(root, "workflow", "scripts", "step_bias_diagnostics.R")
stopifnot(file.exists(step_script))

for (pkg in c("data.table", "jsonlite", "base64enc", "yaml", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "plot_utils.R"))
source(file.path(root, "workflow", "scripts", "bias_diagnostics.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_contains <- function(txt, needle, msg) {
  if (!any(grepl(needle, txt, fixed = TRUE))) {
    stop("ASSERTION FAILED: ", msg, " (missing '", needle, "')", call. = FALSE)
  }
}
write_tsv <- function(df, path) {
  data.table::fwrite(df, path, sep = "\t", na = "NA", quote = FALSE)
}
b64_json <- function(obj) {
  txt <- jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null", na = "null")
  base64enc::base64encode(charToRaw(as.character(txt)))
}
read_tsv <- function(path) {
  assert_true(file.exists(path), paste("missing TSV:", path))
  data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = "NA")
}
read_manifest <- function(out_dir, name = "bias_diagnostics.manifest.json") {
  p <- file.path(out_dir, name)
  assert_true(file.exists(p), paste("missing manifest:", p))
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}
file_bytes <- function(path) {
  raw <- readBin(path, what = "raw", n = file.info(path)$size)
  paste(as.integer(raw), collapse = ",")
}

# ---- 1. configuration resolver ------------------------------------------------
bd_base <- function(...) {
  cfg <- list(
    transcript_lengths = list(source = "user_tsv", path = "/tmp/lengths.tsv"),
    expression_level = list(pseudocount = 1.0),
    binning = list(n_bins = 5L, method = "quantile", min_genes_per_bin = 2L),
    diagnostics = list(
      min_genes = 20L, min_bins = 3L, min_genes_per_bin = 2L,
      confounding_alpha = 0.05, confounding_threshold = 0.3,
      padj_threshold = 0.05, lfc_threshold = 1.0, plots = FALSE
    ),
    logfc_adjustment = list(
      enabled = FALSE, strength = 0.5, mode = "fit",
      bad_fit_policy = "ignore", min_fit_genes = 10L,
      min_fit_r2 = 0.01, max_fit_pvalue = 0.05
    )
  )
  mods <- list(...)
  for (nm in names(mods)) cfg[[nm]] <- mods[[nm]]
  cfg
}
res_ok <- bd_resolve_config(bd_base())
assert_true(isTRUE(res_ok$ok), paste("valid config rejected:", paste(res_ok$errors, collapse = "; ")))
assert_true(identical(res_ok$cfg$transcript_lengths$source, "user_tsv"), "source parsed")
assert_true(res_ok$cfg$logfc_adjustment$enabled == FALSE, "adjustment disabled by default")

bad_cases <- list(
  missing_tl = list(bd_base(transcript_lengths = NULL), "transcript_lengths"),
  unknown_key = list(bd_base(unknown_key = 1), "unknown"),
  missing_path = list(bd_base(transcript_lengths = list(source = "user_tsv")), "path"),
  annotation_conflict = list(bd_base(transcript_lengths = list(
    source = "user_tsv", path = "/tmp/a.tsv", annotation_table = "/tmp/b.tsv")),
    "annotation_table"),
  invalid_source = list(bd_base(transcript_lengths = list(
    source = "magic", path = "/tmp/a.tsv")), "source"),
  strength_high = list(bd_base(logfc_adjustment = list(enabled = TRUE, strength = 1.5)), "strength"),
  strength_negative = list(bd_base(logfc_adjustment = list(enabled = TRUE, strength = -0.1)), "strength"),
  n_bins_low = list(bd_base(binning = list(n_bins = 1L)), "n_bins"),
  min_bins_gt_n = list(bd_base(diagnostics = list(
    min_genes = 40L, min_bins = 6L, min_genes_per_bin = 2L)), "min_bins"),
  force_fit_conflict = list(bd_base(logfc_adjustment = list(
    enabled = TRUE, strength = 1.0, mode = "fit", forced_slope = 0.2)), "conflicting forced-fit"),
  force_missing_intercept = list(bd_base(logfc_adjustment = list(
    enabled = TRUE, strength = 1.0, mode = "force", forced_slope = 0.2)), "forced_intercept"),
  force_missing_slope = list(bd_base(logfc_adjustment = list(
    enabled = TRUE, strength = 1.0, mode = "force", forced_intercept = 0.1)), "forced_slope"),
  bad_policy = list(bd_base(logfc_adjustment = list(
    enabled = TRUE, bad_fit_policy = "magic")), "bad_fit_policy"),
  pseudocount_neg = list(bd_base(expression_level = list(pseudocount = -1)), "pseudocount")
)
for (nm in names(bad_cases)) {
  res <- bd_resolve_config(bad_cases[[nm]][[1]])
  assert_true(!isTRUE(res$ok), paste("invalid config accepted:", nm))
  assert_contains(paste(res$errors, collapse = "; "), bad_cases[[nm]][[2]],
                  paste("error message for", nm))
}

# forced mode valid when both values provided
res_force <- bd_resolve_config(bd_base(logfc_adjustment = list(
  enabled = TRUE, strength = 0.5, mode = "force",
  forced_slope = 0.4, forced_intercept = 0.1)))
assert_true(isTRUE(res_force$ok), paste("valid force config rejected:", paste(res_force$errors, collapse = "; ")))
assert_true(identical(res_force$cfg$logfc_adjustment$forced_slope, 0.4), "forced slope parsed")

# ---- 2. binning and length-table validation ----------------------------------
lengths_values <- round(exp(seq(log(500), log(8000), length.out = 80)))
bins1 <- bd_assign_bins(log2(lengths_values), n_bins = 5L, method = "quantile",
                        min_bins = 3L, min_genes_per_bin = 2L)
bins2 <- bd_assign_bins(log2(lengths_values), n_bins = 5L, method = "quantile",
                        min_bins = 3L, min_genes_per_bin = 2L)
assert_true(isTRUE(bins1$ok), paste("valid binning rejected:", paste(bins1$errors, collapse = "; ")))
assert_true(identical(bins1$bins, bins2$bins) && identical(bins1$breaks, bins2$breaks),
            "binning must be deterministic")
assert_true(length(bins1$breaks) == 6L, "expected n_bins+1 breaks")
assert_true(sum(bins1$counts) == length(lengths_values), "bin counts sum to n genes")

bad_bins_const <- bd_assign_bins(rep(1.0, 20), n_bins = 5L, method = "quantile",
                                 min_bins = 3L, min_genes_per_bin = 1L)
assert_true(!isTRUE(bad_bins_const$ok), "constant values must yield too-few-bins error")
assert_contains(paste(bad_bins_const$errors, collapse = "; "), "too few bins", "too few bins message")

good_len_df <- data.frame(
  gene_id = sprintf("G%03d", seq_along(lengths_values)),
  transcript_length = lengths_values,
  extra = "ignored",
  stringsAsFactors = FALSE
)
val_ok <- bd_validate_length_table(good_len_df, "gene_id", "transcript_length", res_ok$cfg)
assert_true(isTRUE(val_ok$ok), paste("valid length table rejected:", paste(val_ok$errors, collapse = "; ")))
assert_true(nrow(val_ok$data) == 80L, "all genes retained")
assert_true(val_ok$bin_info$ok, "bin info ok")

dup_df <- rbind(good_len_df, good_len_df[1, , drop = FALSE])
val_dup <- bd_validate_length_table(dup_df, "gene_id", "transcript_length", res_ok$cfg)
assert_true(!isTRUE(val_dup$ok), "duplicate genes must fail")
assert_contains(paste(val_dup$errors, collapse = "; "), "duplicate gene", "duplicate message")

missing_gene_df <- good_len_df
missing_gene_df$gene_id[2] <- "NA"
val_missing <- bd_validate_length_table(missing_gene_df, "gene_id", "transcript_length", res_ok$cfg)
assert_true(!isTRUE(val_missing$ok), "missing gene ID must fail")
assert_contains(paste(val_missing$errors, collapse = "; "), "missing/empty gene ID", "missing gene message")

nonpos_df <- good_len_df
nonpos_df$transcript_length[3] <- 0
val_nonpos <- bd_validate_length_table(nonpos_df, "gene_id", "transcript_length", res_ok$cfg)
assert_true(!isTRUE(val_nonpos$ok), "non-positive length must fail")
assert_contains(paste(val_nonpos$errors, collapse = "; "), "non-positive", "non-positive message")

few_df <- good_len_df[1:5, , drop = FALSE]
val_few <- bd_validate_length_table(few_df, "gene_id", "transcript_length", res_ok$cfg)
assert_true(!isTRUE(val_few$ok), "too few genes must fail")
assert_contains(paste(val_few$errors, collapse = "; "), "too few valid genes", "too few genes message")

few_bins_df <- good_len_df
few_bins_df$transcript_length <- rep(100, nrow(few_bins_df))
val_few_bins <- bd_validate_length_table(few_bins_df, "gene_id", "transcript_length", res_ok$cfg)
assert_true(!isTRUE(val_few_bins$ok), "too few bins must fail")
assert_contains(paste(val_few_bins$errors, collapse = "; "), "too few bins", "too few bins validation")

val_missing_col <- bd_validate_length_table(
  good_len_df[, c("gene_id"), drop = FALSE], "gene_id", "transcript_length", res_ok$cfg
)
assert_true(!isTRUE(val_missing_col$ok), "missing length column must fail")
assert_contains(paste(val_missing_col$errors, collapse = "; "), "missing length column", "missing column message")

# ---- 3. planted effect, unrelated lengths and adjustment core ----------------
set.seed(42)
n <- 120L
genes <- sprintf("G%03d", seq_len(n))
lengths <- round(exp(seq(log(400), log(9000), length.out = n)))
x_kb <- log2(lengths / 1000)
planted_lfc <- 0.75 * x_kb + 0.05 + rnorm(n, 0, 0.03)
fit_planted <- bd_lm_safe(x_kb, planted_lfc)
assert_true(isTRUE(fit_planted$ok), "planted fit ok")
assert_true(fit_planted$slope > 0.65 && fit_planted$slope < 0.85, "planted slope recovered")
assert_true(fit_planted$r2 > 0.9, "planted effect has high R2")
assert_true(fit_planted$pvalue < 1e-10, "planted effect significant")
cor_planted <- bd_cor_safe(x_kb, planted_lfc, "spearman")
assert_true(cor_planted$estimate > 0.85, "planted effect Spearman detected")

unrelated_lfc <- rep(c(-0.7, 0.7), length.out = n)
fit_unrelated <- bd_lm_safe(x_kb, unrelated_lfc)
assert_true(fit_unrelated$r2 < 0.02, "unrelated lengths have negligible R2")
assert_true(fit_unrelated$pvalue > 0.05, "unrelated lengths fit is not significant")
cor_unrelated <- bd_cor_safe(x_kb, unrelated_lfc, "spearman")
assert_true(!isTRUE(cor_unrelated$ok) || cor_unrelated$pvalue > 0.05,
            "unrelated lengths not significant")

# direct adjustment guards
lengths_map <- stats::setNames(as.numeric(lengths), genes)
de_planted <- data.frame(
  gene_id = genes,
  logFC = planted_lfc,
  t = planted_lfc * 5,
  pvalue = rep(0.001, n),
  padj = rep(0.01, n),
  stringsAsFactors = FALSE
)
attr(de_planted, "bd_logfc_col") <- "logFC"
attr(de_planted, "bd_stat_col") <- "t"
attr(de_planted, "bd_pvalue_col") <- "pvalue"
attr(de_planted, "bd_padj_col") <- "padj"
cfg_adj_fit <- res_ok$cfg
cfg_adj_fit$logfc_adjustment$enabled <- TRUE
cfg_adj_fit$logfc_adjustment$strength <- 1.0
cfg_adj_fit$logfc_adjustment$mode <- "fit"
cfg_adj_fit$logfc_adjustment$bad_fit_policy <- "ignore"
cfg_adj_fit$logfc_adjustment$min_fit_genes <- 20L
gate_planted <- bd_evaluate_adjustment_gate(fit_planted, cfg_adj_fit)
assert_true(isTRUE(gate_planted$ok), "planted fit passes guard")
adj_planted <- bd_adjust_table(de_planted, lengths_map, "m1", "limma_voom",
                               "de_limma_voom.tsv", fit_planted, gate_planted,
                               cfg_adj_fit)
assert_true(all(adj_planted$adjustment_applied), "all planted genes adjusted")
expected_adj <- de_planted$logFC - (fit_planted$intercept + fit_planted$slope * x_kb)
assert_true(max(abs(adj_planted$adjusted_logFC - expected_adj)) < 1e-9,
            "adjusted logFC formula matches model prediction subtraction")
assert_true(all(adj_planted$original_logFC == de_planted$logFC),
            "original logFC preserved in adjusted table")

# strength 0 = unchanged
cfg_strength0 <- cfg_adj_fit
cfg_strength0$logfc_adjustment$strength <- 0
gate_s0 <- bd_evaluate_adjustment_gate(fit_unrelated, cfg_strength0)
adj_s0 <- bd_adjust_table(de_planted, lengths_map, "m1", "limma_voom",
                          "de_limma_voom.tsv", fit_unrelated, gate_s0, cfg_strength0)
assert_true(all(adj_s0$adjusted_logFC == de_planted$logFC), "strength 0 leaves logFC unchanged")
assert_true(all(!adj_s0$adjustment_applied), "strength 0 marks nothing applied")
assert_true(all(adj_s0$skip_reason == "strength_zero"), "strength 0 skip reason recorded")
assert_true(attr(adj_s0, "model_status") == "skipped_strength_zero",
            "strength 0 branch status recorded")

# unrelated lengths + ignore -> no change with bad_fit reason
de_unrelated <- de_planted
de_unrelated$logFC <- unrelated_lfc
de_unrelated$t <- unrelated_lfc * 5
gate_unrel <- bd_evaluate_adjustment_gate(fit_unrelated, cfg_adj_fit)
assert_true(!isTRUE(gate_unrel$ok), "unrelated fit rejected by guards")
assert_contains(gate_unrel$reason, "bad_fit:", "unrelated bad-fit reason recorded")
adj_unrel <- bd_adjust_table(de_unrelated, lengths_map, "m1", "limma_voom",
                             "de_limma_voom.tsv", fit_unrelated, gate_unrel,
                             cfg_adj_fit)
assert_true(all(adj_unrel$adjusted_logFC == de_unrelated$logFC),
            "bad-fit ignore leaves logFC unchanged")
assert_true(all(!adj_unrel$adjustment_applied), "bad-fit ignore not applied")
assert_true(all(grepl("^bad_fit:", adj_unrel$skip_reason)), "bad-fit per-gene skip reasons")
assert_true(attr(adj_unrel, "model_status") == "skipped_bad_fit",
            "bad-fit branch status recorded")

# forced slope/intercept
cfg_force <- cfg_adj_fit
cfg_force$logfc_adjustment$mode <- "force"
cfg_force$logfc_adjustment$forced_slope <- 0.4
cfg_force$logfc_adjustment$forced_intercept <- 0.1
cfg_force$logfc_adjustment$strength <- 0.5
gate_force <- bd_evaluate_adjustment_gate(fit_planted, cfg_force)
assert_true(isTRUE(gate_force$ok) && gate_force$source == "forced", "force gate used")
de_force <- de_planted
de_force$logFC <- planted_lfc
adj_force <- bd_adjust_table(de_force, lengths_map, "m1", "limma_voom",
                             "de_limma_voom.tsv", fit_planted, gate_force, cfg_force)
expected_force <- de_force$logFC - 0.5 * (0.1 + 0.4 * x_kb)
assert_true(max(abs(adj_force$adjusted_logFC - expected_force)) < 1e-9,
            "forced slope/intercept adjustment matches documented formula")
assert_true(all(adj_force$fit_source == "forced"), "fit_source forced")

# missing length per gene skipped with reason
de_missing <- de_planted
de_missing$gene_id[1] <- "UNKNOWN_GENE"
adj_missing <- bd_adjust_table(de_missing, lengths_map, "m1", "limma_voom",
                               "de_limma_voom.tsv", fit_planted, gate_planted,
                               cfg_adj_fit)
assert_true(!adj_missing$adjustment_applied[1], "missing length not adjusted")
assert_true(adj_missing$skip_reason[1] == "missing_transcript_length",
            "missing length skip reason recorded")
assert_true(adj_missing$adjusted_logFC[1] == adj_missing$original_logFC[1],
            "missing length keeps original logFC")

# ---- 4. group-confounding diagnostics ---------------------------------------
gc_n <- 100L
gc_genes <- sprintf("GG%03d", seq_len(gc_n))
gc_lengths <- round(exp(seq(log(400), log(8000), length.out = gc_n)))
gc_samples <- c("S1", "S2", "S3", "S4", "S5", "S6")
gc_cond <- c("control", "control", "control", "treatment", "treatment", "treatment")
base_expr <- seq(4.0, 8.0, length.out = gc_n)
x_gc <- log2(gc_lengths / 1000)
set.seed(5)
expr_mat <- matrix(0, nrow = gc_n, ncol = length(gc_samples),
                   dimnames = list(gc_genes, gc_samples))
for (j in seq_along(gc_samples)) {
  slope <- if (gc_cond[j] == "treatment") 1.0 else 0.0
  expr_mat[, j] <- base_expr + slope * x_gc + rnorm(gc_n, 0, 0.08)
}
expr_df_gc <- data.frame(
  gene_id = gc_genes,
  transcript_length = gc_lengths,
  log2_transcript_length = log2(gc_lengths),
  log2_transcript_length_kb = x_gc,
  length_bin = bd_assign_bins(log2(gc_lengths), n_bins = 5L,
                              min_bins = 3L, min_genes_per_bin = 2L)$bins,
  mean_log2_cpm = rowMeans(expr_mat),
  n_samples = length(gc_samples),
  expression_bin = bd_assign_bins(rowMeans(expr_mat), n_bins = 5L,
                                  min_bins = 3L, min_genes_per_bin = 2L)$bins,
  stringsAsFactors = FALSE
)
samples_gc <- data.frame(
  "Sample names" = gc_samples,
  Condition = gc_cond,
  check.names = FALSE, stringsAsFactors = FALSE
)
cfg_gc <- res_ok$cfg
gc_res <- bd_group_confounding(expr_df_gc, expr_mat, samples_gc, gc_samples,
                               "m1", "Condition", cfg_gc)
assert_true(nrow(gc_res$confounding) == 1L, "group confounding row emitted")
assert_true(isTRUE(gc_res$confounding$confounded), "group-specific length slope detected")
assert_true(gc_res$confounding$interaction_pvalue < 0.05, "interaction p significant")
assert_true(gc_res$confounding$max_slope_difference >= 0.3, "slope difference above threshold")
assert_true(nrow(gc_res$slopes) == 2L, "group slopes rows emitted")
assert_true(nrow(gc_res$bins) > 0L, "group bin means emitted")

# ---- 5. full CLI step integration -------------------------------------------
work <- tempfile("rtrans_bias_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

write_de_table <- function(work_dir, genes, logfc, stat = logfc * 5) {
  res <- file.path(work_dir, "results")
  dir.create(file.path(res, "models", "m1", "modern"), recursive = TRUE, showWarnings = FALSE)
  de <- data.frame(
    gene_id = genes,
    logFC = logfc,
    t = stat,
    pvalue = pchisq(abs(stat), df = 1, lower.tail = FALSE),
    padj = p.adjust(pchisq(abs(stat), df = 1, lower.tail = FALSE), method = "BH"),
    stringsAsFactors = FALSE
  )
  de_path <- file.path(res, "models", "m1", "modern", "de_limma_voom.tsv")
  write_tsv(de, de_path)
  manifest <- list(
    step = "modern_de", model = "M1", slug = "m1",
    files = list("de_limma_voom.tsv"),
    method = "deseq2/limma",
    contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
    predictors = list("Condition"),
    design_columns = list("(Intercept)", "Condition"),
    two_sample_groups = NA_character_
  )
  jsonlite::write_json(manifest,
                       file.path(res, "models", "m1", "modern", "modern_de.manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  list(results = res, de_path = de_path, manifest_path = file.path(res, "models", "m1", "modern", "modern_de.manifest.json"))
}

make_counts_project <- function(work_dir, genes, lengths, cond) {
  counts_dir <- file.path(work_dir, "counts")
  dir.create(counts_dir, recursive = TRUE, showWarnings = FALSE)
  base_expr <- seq(4.2, 8.2, length.out = length(genes))
  x <- log2(lengths / 1000)
  set.seed(11)
  for (j in seq_along(cond)) {
    slope <- if (identical(cond[j], "treatment")) 0.9 else 0.0
    log_expr <- base_expr + slope * x + rnorm(length(genes), 0, 0.06)
    counts <- pmax(1L, as.integer(round(2^log_expr * 25)))
    write.table(data.frame(genes, counts),
                file.path(counts_dir, paste0(sprintf("S%02d", j), ".txt")),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
  samples <- data.frame(
    "Sample names" = sprintf("S%02d", seq_along(cond)),
    Condition = cond,
    Batch = rep("B1", length(cond)),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  samples_path <- file.path(work_dir, "samples.tsv")
  write_tsv(samples, samples_path)
  list(counts_dir = counts_dir, samples = samples_path, samples_df = samples)
}

run_bias <- function(project_dir, work_dir, bd_cfg, models = list(list(name = "M1", slug = "m1")),
                     results_dir = NULL) {
  if (is.null(results_dir)) results_dir <- file.path(work_dir, "results")
  log_file <- file.path(work_dir, paste0("log_", basename(tempfile("run_")), ".txt"))
  args <- c(
    step_script, "--root", root, "--results-dir", results_dir,
    "--samples", project_dir$samples,
    "--counts-dir", project_dir$counts_dir, "--counts-suffix", ".txt",
    "--organism-profile-b64", b64_json(list(code = "test", legacy = FALSE)),
    "--bias-diagnostics-b64", b64_json(list(bias_diagnostics = bd_cfg, models = models))
  )
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text, results = results_dir,
       out = file.path(results_dir, "bias_diagnostics"))
}

# shared synthetic data
genes80 <- sprintf("G%03d", seq_len(80))
lens80 <- round(exp(seq(log(450), log(8500), length.out = 80)))
x80 <- log2(lens80 / 1000)
set.seed(123)
planted80 <- 0.8 * x80 + 0.02 + rnorm(80, 0, 0.04)
unrel80 <- rep(c(-0.6, 0.6), length.out = 80)
cond6 <- c("control", "control", "control", "treatment", "treatment", "treatment")

make_fixture <- function(name, lfc) {
  wd <- file.path(work, name)
  dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  lengths_df <- data.frame(gene_id = genes80, transcript_length = lens80,
                           stringsAsFactors = FALSE)
  lengths_path <- file.path(wd, "lengths.tsv")
  write_tsv(lengths_df, lengths_path)
  project <- make_counts_project(wd, genes80, lens80, cond6)
  de_info <- write_de_table(wd, genes80, lfc)
  cfg <- bd_base()
  cfg$transcript_lengths <- list(
    source = "user_tsv", path = lengths_path,
    annotation_table = NULL, gene_column = "gene_id", length_column = "transcript_length"
  )
  cfg$diagnostics$min_genes <- 20L
  cfg$diagnostics$min_bins <- 3L
  cfg$diagnostics$min_genes_per_bin <- 2L
  cfg$binning$min_genes_per_bin <- 2L
  cfg$logfc_adjustment <- list(
    enabled = TRUE, strength = 0.5, mode = "fit",
    bad_fit_policy = "ignore", min_fit_genes = 10L,
    min_fit_r2 = 0.05, max_fit_pvalue = 0.05
  )
  cfg$diagnostics$plots <- FALSE
  list(wd = wd, lengths_path = lengths_path, project = project,
       de_info = de_info, cfg = cfg)
}

# 5a. planted effect full step + isolated branch + unchanged defaults + determinism
fix_planted <- make_fixture("planted", planted80)
fix_planted$cfg$diagnostics$plots <- TRUE
de_hash_before <- bd_sha256_file(fix_planted$de_info$de_path)
counts_hashes_before <- vapply(
  list.files(fix_planted$project$counts_dir, full.names = TRUE),
  bd_sha256_file, character(1)
)
run1 <- run_bias(fix_planted$project, fix_planted$wd, fix_planted$cfg)
assert_true(run1$status == 0L, paste("step failed (run1):", run1$log))
manifest1 <- read_manifest(run1$out)
assert_true(identical(manifest1$step, "bias_diagnostics"), "manifest step")
assert_true(manifest1$input_annotation_hash == bd_sha256_file(fix_planted$lengths_path),
            "input_annotation_hash matches transcript-length input sha256")
assert_true(identical(manifest1$binning_rules$method, "quantile"), "binning method in manifest")
assert_true(as.integer(manifest1$binning_rules$n_bins_requested) == 5L, "n_bins recorded")
assert_true(as.integer(manifest1$sample_counts$n_samples_used) == 6L, "sample count recorded")
assert_true(as.integer(manifest1$gene_counts$n_gene_length_table) == 80L, "gene count recorded")
warn_codes <- vapply(manifest1$warnings, function(w) as.character(w$code), character(1))
assert_true("bias_length_logfc_association_detected" %in% warn_codes,
            "planted length/logFC association warning emitted")
assert_true("bias_expression_confounded_with_group" %in% warn_codes,
            "group confounding warning emitted")
assert_true(isTRUE(manifest1$default_de_modified == FALSE), "default DE not modified flag")
assert_true(isTRUE(manifest1$counts_modified == FALSE), "counts not modified flag")
assert_true(manifest1$adjusted_branch$enabled == TRUE, "adjusted branch enabled")
assert_true(identical(manifest1$adjusted_branch$variant, "transcript_length_adjusted"),
            "adjusted branch variant label")
assert_true(isTRUE(manifest1$adjusted_branch$exploratory), "adjusted branch exploratory label")
assert_true(identical(manifest1$adjusted_branch$status, "ok"),
            paste("adjusted branch status ok:", manifest1$adjusted_branch$status))
assert_true(file.exists(file.path(run1$out, "transcript_length_adjusted",
                                  "branch_manifest.json")), "branch manifest written")
branch1 <- read_manifest(file.path(run1$out, "transcript_length_adjusted"),
                         "branch_manifest.json")
assert_true(identical(branch1$variant, "transcript_length_adjusted"), "branch manifest variant")
assert_true(isTRUE(branch1$exploratory), "branch manifest exploratory")
assert_true(isTRUE(branch1$default_de_modified == FALSE), "branch default_de_modified false")
assert_true(isTRUE(branch1$counts_modified == FALSE), "branch counts_modified false")
assert_true(isTRUE(branch1$pvalues_recomputed == FALSE), "branch pvalues_recomputed false")
adj_path <- file.path(run1$out, "transcript_length_adjusted", "models", "m1",
                      "limma_voom_logfc_adjusted.tsv")
assert_true(file.exists(adj_path), "adjusted table written under isolated branch")
adj_tab1 <- read_tsv(adj_path)
assert_true(all(c("original_logFC", "adjusted_logFC", "adjustment_delta",
                  "adjustment_applied", "skip_reason", "predicted_bias",
                  "variant", "branch_status") %in% names(adj_tab1)),
            "adjusted table columns")
assert_true(all(adj_tab1$variant == "transcript_length_adjusted"), "adjusted rows variant")
assert_true(sum(adj_tab1$adjustment_applied) > 0L, "some genes adjusted")
# association table detects planted slope
assoc1 <- read_tsv(file.path(run1$out, "bias_diagnostics_associations.tsv"))
row_lfc <- assoc1[assoc1$model == "m1" & assoc1$method == "limma_voom" &
                    assoc1$bias_factor == "transcript_length" &
                    assoc1$outcome == "logFC", , drop = FALSE]
assert_true(nrow(row_lfc) == 1L, "association row present")
assert_true(row_lfc$lm_slope > 0.65 && row_lfc$lm_slope < 0.95, "detected slope matches planted effect")
assert_true(row_lfc$spearman_rho > 0.85, "detected spearman association")
bins1 <- read_tsv(file.path(run1$out, "bias_diagnostics_bins.tsv"))
assert_true(any(bins1$bias_factor == "transcript_length"), "length bin table rows")
assert_true(any(bins1$bias_factor == "expression_level"), "expression bin table rows")
assert_true(file.exists(file.path(run1$out, "plots", "length_vs_logfc_m1_limma_voom.png")),
            "length vs logFC plot produced")
assert_true(file.exists(file.path(run1$out, "plots", "expression_vs_logfc_m1_limma_voom.png")),
            "expression vs logFC plot produced")
assert_true(file.exists(file.path(run1$out, "bias_diagnostics.html")), "HTML report produced")
# default DE and counts unchanged; no new files under models/
assert_true(bd_sha256_file(fix_planted$de_info$de_path) == de_hash_before,
            "canonical DE table unchanged")
assert_true(all(vapply(list.files(fix_planted$project$counts_dir, full.names = TRUE),
                       bd_sha256_file, character(1)) == counts_hashes_before),
            "counts files unchanged")
assert_true(length(list.files(file.path(run1$results, "models", "m1", "modern"))) == 2L,
            "no files added to canonical model modern directory")

# deterministic outputs across two runs
fix_planted2 <- make_fixture("planted_det", planted80)
fix_planted2$cfg$diagnostics$plots <- TRUE
run2 <- run_bias(fix_planted2$project, fix_planted2$wd, fix_planted2$cfg)
assert_true(run2$status == 0L, paste("step failed (run2):", run2$log))
for (rel in c(
  "bias_diagnostics_gene_lengths.tsv",
  "bias_diagnostics_expression.tsv",
  "bias_diagnostics_bins.tsv",
  "bias_diagnostics_associations.tsv",
  "bias_diagnostics_group_confounding.tsv",
  "bias_diagnostics_group_slopes.tsv",
  "bias_diagnostics_group_bins.tsv",
  "bias_diagnostics_models.tsv",
  "bias_diagnostics_diagnostics.tsv",
  "bias_diagnostics_methods.tsv",
  "bias_diagnostics_adjustment_summary.tsv",
  "transcript_length_adjusted/models/m1/limma_voom_logfc_adjusted.tsv"
)) {
  assert_true(identical(
    file_bytes(file.path(run1$out, rel)),
    file_bytes(file.path(run2$out, rel))
  ), paste("deterministic output mismatch:", rel))
}

# 5b. strength 0 full step -> unchanged adjusted branch
fix_s0 <- make_fixture("strength0", planted80)
fix_s0$cfg$logfc_adjustment$strength <- 0
run_s0 <- run_bias(fix_s0$project, fix_s0$wd, fix_s0$cfg)
assert_true(run_s0$status == 0L, paste("step failed (strength0):", run_s0$log))
man_s0 <- read_manifest(run_s0$out)
assert_true(man_s0$adjusted_branch$status == "skipped_strength_zero",
            "strength 0 branch status")
adj_s0_full <- read_tsv(file.path(run_s0$out, "transcript_length_adjusted", "models",
                                 "m1", "limma_voom_logfc_adjusted.tsv"))
assert_true(all(adj_s0_full$adjusted_logFC == adj_s0_full$original_logFC),
            "strength 0 full step leaves logFC unchanged")

# 5c. unrelated lengths full step, ignore policy/poor fit and error policy
fix_unrel <- make_fixture("unrelated", unrel80)
run_unrel <- run_bias(fix_unrel$project, fix_unrel$wd, fix_unrel$cfg)
assert_true(run_unrel$status == 0L, paste("step failed (unrelated):", run_unrel$log))
man_unrel <- read_manifest(run_unrel$out)
assert_true(man_unrel$adjusted_branch$status == "skipped_bad_fit",
            paste("unrelated lengths bad-fit branch status:", man_unrel$adjusted_branch$status))
adj_unrel_full <- read_tsv(file.path(run_unrel$out, "transcript_length_adjusted", "models",
                                     "m1", "limma_voom_logfc_adjusted.tsv"))
assert_true(all(adj_unrel_full$adjusted_logFC == adj_unrel_full$original_logFC),
            "unrelated lengths leave logFC unchanged under ignore")
assert_true(all(grepl("^bad_fit:", adj_unrel_full$skip_reason)),
            "unrelated lengths record bad_fit skip reasons")

fix_unrel_err <- make_fixture("unrelated_err", unrel80)
fix_unrel_err$cfg$logfc_adjustment$bad_fit_policy <- "error"
run_unrel_err <- run_bias(fix_unrel_err$project, fix_unrel_err$wd, fix_unrel_err$cfg)
assert_true(run_unrel_err$status != 0L, "bad-fit error policy must fail")
assert_contains(run_unrel_err$log, "poor transcript-length fit", "bad-fit error message")
assert_true(!file.exists(file.path(run_unrel_err$out, "bias_diagnostics.manifest.json")),
            "bad-fit error policy stops before writing canonical outputs")

# 5d. forced slope/intercept full step
fix_force <- make_fixture("forced", planted80)
fix_force$cfg$logfc_adjustment$mode <- "force"
fix_force$cfg$logfc_adjustment$forced_slope <- 0.4
fix_force$cfg$logfc_adjustment$forced_intercept <- 0.1
fix_force$cfg$logfc_adjustment$strength <- 0.5
run_force <- run_bias(fix_force$project, fix_force$wd, fix_force$cfg)
assert_true(run_force$status == 0L, paste("step failed (force):", run_force$log))
man_force <- read_manifest(run_force$out)
assert_true(identical(man_force$adjusted_branch$status, "ok"), "forced branch status ok")
adj_force_full <- read_tsv(file.path(run_force$out, "transcript_length_adjusted", "models",
                                     "m1", "limma_voom_logfc_adjusted.tsv"))
expected_force_full <- adj_force_full$original_logFC -
  0.5 * (0.1 + 0.4 * log2(adj_force_full$transcript_length / 1000))
assert_true(max(abs(adj_force_full$adjusted_logFC - expected_force_full), na.rm = TRUE) < 1e-9,
            "forced adjustment formula matches")
assert_true(all(adj_force_full$fit_source == "forced"), "forced fit source recorded")

# 5e. adjustment disabled branch isolation (no branch dir)
fix_off <- make_fixture("adj_off", planted80)
fix_off$cfg$logfc_adjustment$enabled <- FALSE
run_off <- run_bias(fix_off$project, fix_off$wd, fix_off$cfg)
assert_true(run_off$status == 0L, paste("step failed (adj off):", run_off$log))
man_off <- read_manifest(run_off$out)
assert_true(man_off$adjusted_branch$enabled == FALSE, "adjustment disabled flag")
assert_true(man_off$adjusted_branch$status == "disabled", "adjustment disabled status")
assert_true(!dir.exists(file.path(run_off$out, "transcript_length_adjusted")),
            "no adjusted branch directory when disabled")
assert_true(!file.exists(file.path(run_off$out, "bias_diagnostics_adjustment_summary.tsv")),
            "no adjustment summary when disabled")

cat("All bias_diagnostics R tests passed\n")
