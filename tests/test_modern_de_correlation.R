#!/usr/bin/env Rscript
# Tests for opt-in correlation main-test mode and log-Pearson diagnostics
# (issue #88).  Requires data.table/jsonlite/base64enc/yaml (same lightweight
# dependency set as tests/test_modern_de_stages.R; no Bioconductor required).

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_modern_de_correlation.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
for (pkg in c("data.table", "jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_equal <- function(got, want, msg) {
  if (!identical(got, want)) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s", msg,
                 paste(as.character(want), collapse = ","),
                 paste(as.character(got), collapse = ",")), call. = FALSE)
  }
}
assert_close <- function(got, want, msg, tol = 1e-10) {
  if (!isTRUE(all.equal(as.numeric(got), as.numeric(want), tolerance = tol,
                        check.attributes = FALSE))) {
    stop(sprintf("ASSERTION FAILED: %s | expected %.12g, got %.12g",
                 msg, as.numeric(want), as.numeric(got)), call. = FALSE)
  }
}
write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
}
spec_b64 <- function(spec) {
  js <- jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null", na = "null")
  base64enc::base64encode(charToRaw(as.character(js)))
}
read_manifest <- function(results_dir) {
  p <- file.path(results_dir, "models", "test", "modern", "modern_de.manifest.json")
  assert_true(file.exists(p), paste("manifest missing:", p))
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

# ---- source shared helpers ---------------------------------------------------
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "de_method_registry.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_correlation_impl.R"))

work <- tempfile("rtrans_correlation_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)

# ---- 1. registry accessors ---------------------------------------------------
reg <- de_registry_load(root = root, refresh = TRUE)
assert_equal(as.integer(reg$schema_version), 1L, "registry schema_version")
assert_equal(de_registry_correlation_keys(root),
             c("correlation_spearman", "correlation_pearson", "correlation_log_pearson"),
             "correlation registry keys")
assert_true(de_registry_is_correlation_key("correlation_pearson", root),
            "correlation key recognized")
assert_true(!de_registry_is_correlation_key("deseq2_apeglm", root),
            "log2FC key is not correlation")
assert_equal(de_registry_inferential_keys(root),
             c("deseq2_apeglm", "deseq2_mle", "limma_voom", "limma_trend", "edger_ql"),
             "log2FC inferential keys unchanged")
cs <- de_registry_correlation_spec("correlation_log_pearson", root)
assert_equal(as.character(cs$effect_column)[1], "corr_r", "correlation effect column")
assert_equal(as.character(cs$pvalue_column)[1], "p_value", "correlation pvalue column")
assert_equal(as.character(cs$padj_column)[1], "padj", "correlation padj column")
assert_equal(as.character(cs$n_column)[1], "n", "correlation n column")
assert_equal(as.character(cs$method_column)[1], "method", "correlation method column")
assert_equal(as.character(cs$output_file)[1], "de_correlation.tsv", "correlation output file")
assert_true(!de_registry_is_correlation_key("two_sample_log2fc_only", root),
            "descriptive key is not correlation")

# ---- 2. config normalization validation -------------------------------------
good <- modern_de_correlation_normalize(list(
  enabled = TRUE, method = "log_pearson", predictor = "score",
  log_pearson = list(pseudo_count = 2, main_component_additive = 1,
                     main_component_ratio = 0.5)
), model = "M", root = root)
assert_true(isTRUE(good$enabled), "normalize enabled")
assert_equal(good$method_key, "correlation_log_pearson", "normalize method_key")
assert_close(good$log_pearson$pseudo_count, 2, "normalize pseudo_count")
assert_close(good$log_pearson$main_component_additive, 1, "normalize additive")
assert_close(good$log_pearson$main_component_ratio, 0.5, "normalize ratio")
assert_true(isTRUE(good$log_pearson_options_applied), "log_pearson options applied flag")
assert_equal(good$missing_policy, "listwise", "normalize missing policy")
assert_equal(good$min_n, 3L, "normalize min_n default")
assert_equal(good$padj_method, "BH", "normalize padj method")

expect_error <- function(expr, pattern, msg) {
  ok <- tryCatch({ force(expr); FALSE }, error = function(e) grepl(pattern, conditionMessage(e)))
  if (!ok) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
expect_error(modern_de_correlation_normalize(list(enabled = TRUE, method = "kendall",
                                                  predictor = "score"), root = root),
             "method must be one of", "unsupported correlation method rejected")
expect_error(modern_de_correlation_normalize(list(enabled = TRUE, method = "pearson"), root = root),
             "predictor is required", "missing predictor rejected")
expect_error(modern_de_correlation_normalize(list(enabled = TRUE, method = "pearson",
                                                  predictor = "score", padj_method = "bonferroni"), root = root),
             "padj_method must be", "padj_method BH enforced")
expect_error(modern_de_correlation_normalize(list(enabled = TRUE, method = "log_pearson",
                                                  predictor = "score",
                                                  log_pearson = list(pseudo_count = 0)), root = root),
             "pseudo_count must be > 0", "pseudo_count > 0 enforced")
expect_error(modern_de_correlation_normalize(list(enabled = TRUE, method = "pearson",
                                                  predictor = "score",
                                                  log_pearson = list(main_component_ratio = 0)), root = root),
             "main_component_ratio must be > 0", "main_component_ratio > 0 enforced")
expect_error(modern_de_correlation_normalize(list(enabled = TRUE, method = "pearson",
                                                  precomputed = list(path = "x.tsv", extra = 1)), root = root),
             "unknown key", "precomputed unknown key rejected")
assert_true(is.null(modern_de_correlation_normalize(NULL)), "NULL correlation config disabled")

# ---- 3. direct Pearson / Spearman / log-Pearson reference tests --------------
set.seed(123)
samples <- paste0("S", 1:8)
pred <- c(1.0, 2.0, 3.5, 4.0, 6.0, 7.5, 8.0, 10.0)
names(pred) <- samples
cpm <- matrix(NA_real_, nrow = 5, ncol = 8,
              dimnames = list(c("g_ref", "g_neg", "g_const", "g_short", "g_missing"), samples))
cpm["g_ref", ] <- c(5, 7, 8, 11, 12, 15, 16, 19)
cpm["g_neg", ] <- c(20, 19, 17, 15, 14, 12, 10, 8)
cpm["g_const", ] <- rep(10, 8)
cpm["g_short", ] <- c(1, 2, NA, NA, NA, NA, NA, NA)
cpm["g_missing", ] <- c(5, NA, 8, 11, 12, 15, 16, 19)

make_design_state <- function(method, cpm_matrix, predictor_values,
                              min_n = 3L, log_pearson = list(),
                              precomputed = NULL) {
  raw <- list(enabled = TRUE, method = method, predictor = "score",
              min_n = min_n, log_pearson = log_pearson)
  if (!is.null(precomputed)) {
    raw$predictor <- NULL
    raw$precomputed <- precomputed
  }
  corr <- modern_de_correlation_normalize(raw, model = "M", root = root)
  if (is.null(precomputed)) {
    corr$predictor_values <- predictor_values
    corr$predictor_info <- list(status = "ok")
    corr$samples_predictor_complete <- as.list(names(predictor_values)[is.finite(predictor_values)])
    corr$samples_predictor_missing <- as.list(names(predictor_values)[!is.finite(predictor_values)])
  } else {
    corr$precomputed$resolved_path <- precomputed$path
    if (!is.null(precomputed$sha256)) corr$precomputed$sha256 <- precomputed$sha256
  }
  corr$samples_model <- as.list(colnames(cpm_matrix))
  corr$n_samples_model <- ncol(cpm_matrix)
  corr$interpretation_limits <- list(correlation_is_not_causation = TRUE)
  list(stage = "design", model = "M", slug = "m", root = root,
       cpm_mat = cpm_matrix,
       counts_nz = matrix(0, nrow = nrow(cpm_matrix), ncol = ncol(cpm_matrix),
                          dimnames = dimnames(cpm_matrix)),
       correlation = corr)
}

run_corr <- function(state, prefix) {
  out_dir <- file.path(work, prefix)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  produced <- character()
  out_file <- function(name) {
    produced <<- c(produced, name)
    file.path(out_dir, name)
  }
  res <- modern_de_run_correlation(list(root = root), state, out_file, ann = NULL)
  list(result = res, table = res$table, info = res$info,
       path = file.path(out_dir, "de_correlation.tsv"), produced = produced)
}

# Pearson
st_p <- make_design_state("pearson", cpm, pred)
rp <- run_corr(st_p, "pearson")
assert_true("de_correlation.tsv" %in% rp$produced, "pearson writes de_correlation.tsv")
tbl <- rp$table
assert_equal(names(tbl)[1:7],
             c("gene_id", "corr_r", "p_value", "padj", "n", "method", "status"),
             "correlation table core columns")
assert_equal(as.character(tbl$method), rep("pearson", nrow(tbl)), "method column")
ref_p <- suppressWarnings(stats::cor.test(cpm["g_ref", ], pred, method = "pearson"))
row_p <- tbl[tbl$gene_id == "g_ref", ]
assert_close(row_p$corr_r, unname(ref_p$estimate), "pearson r matches stats::cor.test")
assert_close(row_p$p_value, ref_p$p.value, "pearson p matches stats::cor.test")
assert_equal(as.integer(row_p$n), 8L, "pearson n recorded")
assert_equal(as.character(row_p$status), "ok", "pearson status ok")
# missing-value listwise handling
row_m <- tbl[tbl$gene_id == "g_missing", ]
ref_m <- suppressWarnings(stats::cor.test(cpm["g_missing", -2], pred[-2], method = "pearson"))
assert_equal(as.integer(row_m$n), 7L, "missing row listwise n=7")
assert_close(row_m$corr_r, unname(ref_m$estimate), "missing row r matches listwise reference")
assert_close(row_m$p_value, ref_m$p.value, "missing row p matches listwise reference")
# constant expression / insufficient n are explicit, never fake 0/NA-silent
row_c <- tbl[tbl$gene_id == "g_const", ]
assert_equal(as.character(row_c$status), "constant_expression", "constant expression status")
assert_true(is.na(row_c$corr_r) && is.na(row_c$p_value) && is.na(row_c$padj),
            "constant expression has NA r/p/padj")
row_s <- tbl[tbl$gene_id == "g_short", ]
assert_equal(as.character(row_s$status), "insufficient_n", "insufficient n status")
assert_equal(as.integer(row_s$n), 2L, "insufficient n recorded")
assert_true(is.na(row_s$corr_r) && is.na(row_s$p_value), "insufficient n has NA r/p")
# BH FDR across finite p-values
fin <- is.finite(tbl$p_value)
assert_true(sum(fin) >= 2L, "at least two finite p-values for BH check")
expected_padj <- stats::p.adjust(tbl$p_value[fin], method = "BH")
assert_close(tbl$padj[fin], expected_padj, "BH FDR matches p.adjust")
assert_true(all(is.na(tbl$padj[!fin])), "non-finite p gets NA padj")
assert_equal(as.integer(rp$info$table_summary$n_insufficient_n), 1L,
             "manifest table summary counts insufficient_n")
assert_equal(as.integer(rp$info$table_summary$n_constant_expression), 1L,
             "manifest table summary counts constant_expression")

# Spearman
st_s <- make_design_state("spearman", cpm, pred)
rs <- run_corr(st_s, "spearman")
ref_s <- suppressWarnings(stats::cor.test(cpm["g_ref", ], pred, method = "spearman"))
row_s2 <- rs$table[rs$table$gene_id == "g_ref", ]
assert_close(row_s2$corr_r, unname(ref_s$estimate), "spearman r matches stats::cor.test")
assert_close(row_s2$p_value, ref_s$p.value, "spearman p matches stats::cor.test")
ref_sm <- suppressWarnings(stats::cor.test(cpm["g_missing", -2], pred[-2], method = "spearman"))
row_sm <- rs$table[rs$table$gene_id == "g_missing", ]
assert_equal(as.integer(row_sm$n), 7L, "spearman missing row n=7")
assert_close(row_sm$corr_r, unname(ref_sm$estimate), "spearman missing row r reference")
assert_close(row_sm$p_value, ref_sm$p.value, "spearman missing row p reference")
assert_true(grepl("average ranks", rs$info$tie_handling, fixed = TRUE),
            "spearman tie policy recorded")

# log_pearson transformation with pseudo-count and main-component additive/ratio
lp_opts <- list(pseudo_count = 2.0, main_component_additive = 1.0,
                main_component_ratio = 0.5)
st_lp <- make_design_state("log_pearson", cpm, pred, log_pearson = lp_opts)
rlp <- run_corr(st_lp, "log_pearson")
x_lp <- cpm["g_ref", ]
y_lp <- pred * 0.5 + 1.0
ref_lp <- suppressWarnings(stats::cor.test(log2(x_lp + 2.0), log2(y_lp), method = "pearson"))
row_lp <- rlp$table[rlp$table$gene_id == "g_ref", ]
assert_close(row_lp$corr_r, unname(ref_lp$estimate), "log_pearson r matches synthetic formula")
assert_close(row_lp$p_value, ref_lp$p.value, "log_pearson p matches synthetic formula")
assert_true(isTRUE(rlp$info$log_pearson_options_applied), "log_pearson options applied")
assert_close(rlp$info$log_pearson$pseudo_count, 2.0, "log_pearson pseudo_count recorded")
assert_close(rlp$info$log_pearson$main_component_additive, 1.0,
             "log_pearson additive recorded")
assert_close(rlp$info$log_pearson$main_component_ratio, 0.5, "log_pearson ratio recorded")
assert_true(grepl("log2\\(CPM \\+ pseudo_count\\)", rlp$info$log_pearson$expression_transform),
            "log_pearson expression transform documented")
assert_true(grepl("main_component_ratio", rlp$info$log_pearson$predictor_transform),
            "log_pearson predictor transform documented")

# ---- 4. precomputed correlation table ingestion and schema errors -----------
pc_path <- file.path(work, "precomputed.tsv")
write_tsv(data.frame(
  gene_id = c("g1", "g2", "g3"),
  r = c(0.85, -0.4, 0.1),
  p = c(0.001, 0.05, 0.8),
  n = c(8, 8, 8),
  method = c("spearman", "spearman", "spearman"),
  stringsAsFactors = FALSE
), pc_path)
pc_info <- modern_de_correlation_validate_precomputed(pc_path, method = "spearman", root = root)
assert_equal(as.character(pc_info$info$status), "ok", "precomputed table valid")
sha <- modern_de_correlation_hash_file(pc_path)
sha_pin <- if (identical(sha$algorithm, "sha256")) sha$hash else NULL
pc_spec <- list(path = pc_path)
if (!is.null(sha_pin)) pc_spec$sha256 <- sha_pin
st_pc <- make_design_state("spearman", cpm, pred, precomputed = pc_spec)
rpc <- run_corr(st_pc, "precomputed")
assert_equal(as.character(rpc$table$method), rep("spearman", 3), "precomputed method preserved")
assert_close(rpc$table$corr_r, c(0.85, -0.4, 0.1), "precomputed r preserved")
expected_pc_padj <- stats::p.adjust(c(0.001, 0.05, 0.8), method = "BH")
assert_close(rpc$table$padj[order(rpc$table$gene_id)],
             expected_pc_padj[order(c("g1", "g2", "g3"))],
             "precomputed BH padj recomputed from p")
assert_equal(as.character(rpc$info$source_type), "precomputed", "source_type precomputed")
assert_equal(as.character(rpc$info$precomputed$source_hash),
             as.character(sha$hash), "precomputed source hash recorded")
assert_equal(as.character(rpc$info$precomputed$source_hash_algorithm),
             as.character(sha$algorithm), "precomputed hash algorithm recorded")
assert_equal(as.integer(rpc$info$precomputed$info$n_genes), 3L,
             "precomputed n_genes recorded")

expect_error(modern_de_correlation_validate_precomputed(
  { p <- file.path(work, "bad_missing.tsv"); write_tsv(data.frame(gene_id="g1", r=0.5), p); p
}, method = "spearman", root = root), "missing required column", "precomputed missing p rejected")
expect_error(modern_de_correlation_validate_precomputed(
  { p <- file.path(work, "bad_unknown.tsv");
    write_tsv(data.frame(gene_id="g1", r=0.5, p=0.1, logFC=2), p); p
}, method = "spearman", root = root), "unknown column", "precomputed unknown column rejected")
expect_error(modern_de_correlation_validate_precomputed(
  { p <- file.path(work, "bad_dup.tsv");
    write_tsv(data.frame(gene_id=c("g1","g1"), r=c(0.5,0.2), p=c(0.1,0.2)), p); p
}, method = "spearman", root = root), "duplicate gene_id", "precomputed duplicate gene rejected")
expect_error(modern_de_correlation_validate_precomputed(
  pc_path, method = "pearson", root = root), "does not match configured method",
  "precomputed method mismatch rejected")
expect_error(modern_de_correlation_validate_precomputed(
  pc_path, method = "spearman", sha256_pin = strrep("0", 64), root = root),
  "sha256 mismatch", "precomputed sha256 pin mismatch rejected")

# ---- 5. end-to-end staged/monolithic manifest + downstream integration ------
samples_df <- data.frame(
  `Sample names` = c("s1", "s2", "s3", "s4", "s5", "s6"),
  Condition = c("control", "control", "control", "treatment", "treatment", "treatment"),
  score = c(1.0, 2.0, 4.0, 5.0, 7.0, 9.0),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_file <- file.path(work, "samples.tsv")
write_tsv(samples_df, samples_file)
set.seed(7)
ng <- 16L
genes <- sprintf("GENE%02d", seq_len(ng))
base <- 30 + seq_len(ng) * 4
counts_df <- sapply(seq_len(6), function(j) {
  as.integer(round(base * exp(stats::rnorm(ng, 0, 0.12)) *
                     (1 + 0.08 * (j > 3)) + (j == 5) * seq_len(ng)))
})
colnames(counts_df) <- samples_df[["Sample names"]]
counts_dir <- file.path(work, "counts")
dir.create(counts_dir)
for (s in colnames(counts_df)) {
  write.table(data.frame(genes, counts_df[, s]),
              file.path(counts_dir, paste0(s, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
run_mono <- function(results_dir, spec, label) {
  logf <- file.path(work, paste0("log_", label, ".txt"))
  args <- c(
    file.path(root, "workflow", "scripts", "step_modern_de.R"),
    "--root", root, "--results-dir", results_dir,
    "--species", "arabidopsis", "--model", "Condition", "--slug", "test",
    "--samples", samples_file, "--features", "", "--gene-sets", "none",
    "--merge-separator", ",", "--fractional-policy", "reject",
    "--counts-cache-auto-max-bytes", "0",
    "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--model-spec-b64", spec_b64(spec)
  )
  status <- system2(rscript, vapply(args, shQuote, character(1)), stdout = logf, stderr = logf)
  log_text <- if (file.exists(logf)) paste(readLines(logf, warn = FALSE), collapse = "\n") else ""
  if (!identical(as.integer(status), 0L)) {
    stop("ASSERTION FAILED: etc ", label, " failed: ", log_text, call. = FALSE)
  }
  log_text
}

res_corr <- file.path(work, "results_corr")
run_mono(res_corr, list(
  name = "Condition", slug = "test", formula = "~ Condition",
  coefficient = "Conditiontreatment",
  correlation = list(enabled = TRUE, method = "spearman", predictor = "score",
                     missing_policy = "listwise", min_n = 3, padj_method = "BH")
), "corr")
modern_dir <- file.path(res_corr, "models", "test", "modern")
assert_true(file.exists(file.path(modern_dir, "de_correlation.tsv")),
            "end-to-end de_correlation.tsv exists")
assert_true(!file.exists(file.path(modern_dir, "de_limma_voom.tsv")),
            "features='' emits no LogFC DE tables")
man <- read_manifest(res_corr)
assert_equal(as.character(man$method), "correlation_spearman", "manifest method correlation key")
assert_equal(as.character(man$analysis_mode), "correlation", "manifest analysis_mode")
assert_true("de_correlation.tsv" %in% as.character(unlist(man$files)), "manifest lists correlation table")
assert_true("correlation_spearman" %in% as.character(unlist(man$de_methods_run)),
            "manifest de_methods_run includes correlation key")
cblk <- man$correlation
assert_true(is.list(cblk) && isTRUE(cblk$enabled), "manifest correlation block present")
assert_equal(as.character(cblk$method), "spearman", "manifest correlation method")
assert_equal(as.character(cblk$method_key), "correlation_spearman", "manifest correlation method_key")
assert_equal(as.character(cblk$predictor), "score", "manifest correlation predictor")
assert_equal(as.character(cblk$missing_policy), "listwise", "manifest missing policy")
assert_equal(as.integer(cblk$min_n), 3L, "manifest min_n")
assert_equal(as.character(cblk$padj_method), "BH", "manifest padj method")
assert_equal(as.character(cblk$source_type), "computed", "manifest source_type computed")
assert_true(is.list(cblk$method_metadata), "manifest method metadata present")
assert_equal(as.character(cblk$method_metadata$effect_column), "corr_r",
             "manifest metadata effect column")
assert_true(is.list(cblk$log_pearson), "manifest records log_pearson options block")
assert_close(cblk$log_pearson$pseudo_count, 1.0,
             "manifest records default log_pearson pseudo_count")
assert_true(is.list(cblk$interpretation_limits), "manifest interpretation limits present")
assert_true(isTRUE(cblk$interpretation_limits$correlation_is_not_causation),
            "manifest documents correlation is not causation")

# compare emitted correlation table against reference on emitted CPM matrix
corr_tbl <- data.table::fread(file.path(modern_dir, "de_correlation.tsv"),
                              data.table = FALSE, check.names = FALSE, showProgress = FALSE)
cpm_out <- data.table::fread(file.path(modern_dir, "cpm_matrix.tsv"),
                             data.table = FALSE, check.names = FALSE, showProgress = FALSE)
assert_equal(names(corr_tbl)[1:7],
             c("gene_id", "corr_r", "p_value", "padj", "n", "method", "status"),
             "emitted correlation columns")
assert_true(all(corr_tbl$method == "spearman"), "emitted method column spearman")
gene_ref <- as.character(cpm_out$gene_id[1])
sample_cols <- as.character(samples_df[["Sample names"]])
row_ref <- corr_tbl[corr_tbl$gene_id == gene_ref, , drop = FALSE]
assert_true(nrow(row_ref) == 1L, "reference gene present in correlation table")
x_ref <- as.numeric(cpm_out[1, sample_cols])
y_ref <- samples_df$score
ref_e2e <- suppressWarnings(stats::cor.test(x_ref, y_ref, method = "spearman"))
assert_close(row_ref$corr_r, unname(ref_e2e$estimate), "end-to-end r matches reference")
assert_close(row_ref$p_value, ref_e2e$p.value, "end-to-end p matches reference")
assert_equal(as.integer(row_ref$n), 6L, "end-to-end n recorded")

# staged pipeline parity with the monolithic correlation run
run_stage <- function(stage, results_dir, spec, label) {
  script <- file.path(root, "workflow", "scripts", sprintf("step_modern_de_%s.R", stage))
  logf <- file.path(work, paste0("log_stage_", label, "_", stage, ".txt"))
  args <- c(
    script, "--root", root, "--results-dir", results_dir,
    "--species", "arabidopsis", "--model", "Condition", "--slug", "test",
    "--samples", samples_file, "--features", "", "--gene-sets", "none",
    "--merge-separator", ",", "--fractional-policy", "reject",
    "--counts-cache-auto-max-bytes", "0",
    "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--model-spec-b64", spec_b64(spec)
  )
  status <- system2(rscript, vapply(args, shQuote, character(1)), stdout = logf, stderr = logf)
  log_text <- if (file.exists(logf)) paste(readLines(logf, warn = FALSE), collapse = "\n") else ""
  if (!identical(as.integer(status), 0L)) {
    stop("ASSERTION FAILED: staged ", stage, " failed: ", log_text, call. = FALSE)
  }
  invisible(log_text)
}
staged_spec <- list(
  name = "Condition", slug = "test", formula = "~ Condition",
  coefficient = "Conditiontreatment",
  correlation = list(enabled = TRUE, method = "spearman", predictor = "score",
                     missing_policy = "listwise", min_n = 3, padj_method = "BH")
)
res_staged <- file.path(work, "results_staged_corr")
for (st in c("design", "de", "genesets", "plots", "manifest")) {
  run_stage(st, res_staged, staged_spec, "corr")
}
man_staged <- read_manifest(res_staged)
assert_equal(as.character(man_staged$method), "correlation_spearman",
             "staged manifest method correlation key")
assert_true("de_correlation.tsv" %in% as.character(unlist(man_staged$files)),
            "staged manifest lists correlation table")
staged_tbl <- data.table::fread(file.path(res_staged, "models", "test", "modern", "de_correlation.tsv"),
                                data.table = FALSE, check.names = FALSE, showProgress = FALSE)
assert_close(staged_tbl$corr_r, corr_tbl$corr_r, "staged vs monolithic correlation r parity")
assert_close(staged_tbl$p_value, corr_tbl$p_value, "staged vs monolithic correlation p parity")
assert_equal(staged_tbl$gene_id, corr_tbl$gene_id, "staged vs monolithic correlation gene order")

# default (non-correlation) mode unchanged: no correlation block/table
res_default <- file.path(work, "results_default")
run_mono(res_default, list(
  name = "Condition", slug = "test", formula = "~ Condition",
  coefficient = "Conditiontreatment"
), "default")
man_def <- read_manifest(res_default)
assert_equal(as.character(man_def$method), "deseq2/limma", "default manifest method unchanged")
assert_true(is.null(man_def$correlation), "default manifest has no correlation block")
assert_true(!file.exists(file.path(res_default, "models", "test", "modern", "de_correlation.tsv")),
            "default run emits no de_correlation.tsv")

# precomputed end-to-end manifest records source hash/provenance
res_pc <- file.path(work, "results_precomp")
run_mono(res_pc, list(
  name = "Condition", slug = "test", formula = "~ Condition",
  coefficient = "Conditiontreatment",
  correlation = list(enabled = TRUE, method = "spearman",
                     precomputed = pc_spec)
), "precomputed_e2e")
man_pc <- read_manifest(res_pc)
assert_equal(as.character(man_pc$method), "correlation_spearman", "precomputed manifest method")
assert_equal(as.character(man_pc$correlation$source_type), "precomputed",
             "precomputed manifest source_type")
assert_equal(as.character(man_pc$correlation$precomputed$source_hash),
             as.character(sha$hash), "precomputed manifest source_hash")
assert_equal(as.character(man_pc$correlation$precomputed$source_hash_algorithm),
             as.character(sha$algorithm), "precomputed manifest hash algorithm")
pc_tbl <- data.table::fread(file.path(res_pc, "models", "test", "modern", "de_correlation.tsv"),
                            data.table = FALSE, check.names = FALSE, showProgress = FALSE)
assert_equal(nrow(pc_tbl), 3L, "precomputed e2e table rows")
assert_true(all(pc_tbl$method == "spearman"), "precomputed e2e method column")

# ---- 6. downstream explicit not-applicable states ---------------------------
source(file.path(root, "workflow", "scripts", "de_comparison.R"))
resolved <- dc_resolve_methods(man, modern_dir)
assert_equal(length(resolved), 1L, "de_comparison correlation single entry")
assert_equal(as.character(resolved[[1L]]$key), "correlation_spearman",
             "de_comparison correlation key")
assert_equal(as.character(resolved[[1L]]$family), "correlation",
             "de_comparison correlation family")
assert_equal(as.character(resolved[[1L]]$status), "skipped",
             "de_comparison correlation explicitly skipped/not applicable")
assert_true(grepl("not applicable", resolved[[1L]]$status_reason, fixed = TRUE),
            "de_comparison correlation reason explicit")
assert_true(grepl("never treated as log2FC", resolved[[1L]]$status_reason, fixed = TRUE),
            "de_comparison states r is never log2FC")
dir_info <- dc_direction_info(man)
assert_equal(as.character(dir_info$status), "skipped", "de_comparison direction skipped")
assert_true(grepl("correlation", dir_info$reason, fixed = TRUE),
            "de_comparison direction reason mentions correlation")
built <- dc_build_comparison(man, modern_dir, dc_normalize_thresholds(list()))
assert_equal(as.character(built$overview$status), "skipped",
             "de_comparison overview explicit skipped")
assert_equal(as.character(built$consensus$status), "not_applicable",
             "de_comparison correlation consensus not_applicable")
assert_true(grepl("correlation", built$consensus$reason, fixed = TRUE),
            "de_comparison correlation consensus reason explicit")
assert_equal(length(built$usable_keys), 0L, "de_comparison has no usable log2FC methods")

source(file.path(root, "workflow", "scripts", "enrichplot_inputs.R"))
ep <- enrichplot_resolve_inputs(modern_dir, "Condition", "test", NULL)
assert_equal(as.character(ep$status), "skipped", "enrichplot correlation explicit skipped")
assert_equal(as.character(ep$method_key), "correlation_spearman", "enrichplot correlation key")
assert_true(grepl("correlation", ep$reason, fixed = TRUE), "enrichplot correlation reason")

source(file.path(root, "workflow", "scripts", "cross_model.R"))
cm <- cm_analyze_model(list(name = "Condition", slug = "test"), res_corr)
assert_equal(as.character(cm$summary$model_class), "unavailable",
             "cross_model correlation explicitly excluded from log2FC comparison")
assert_true(grepl("correlation", cm$summary$reason, fixed = TRUE),
            "cross_model correlation reason explicit")

cat("OK: correlation mode tests passed (", work, ")\n", sep = "")
