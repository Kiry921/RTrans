#!/usr/bin/env Rscript
# Integration tests for actual DESeq2 LFC shrinkage reporting in
# workflow/scripts/step_modern_de.R using real DESeq2 + apeglm.
#
# Requires Bioconductor packages DESeq2 and apeglm plus CRAN packages
# data.table, ggplot2, ggrepel, jsonlite, yaml, base64enc.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_deseq2_shrinkage.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
script <- file.path(root, "workflow", "scripts", "step_modern_de.R")
stopifnot(file.exists(script))

for (pkg in c("DESeq2", "apeglm", "data.table", "ggplot2", "ggrepel",
              "jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg,
         " (run tests/test_deseq2_shrinkage.R in the rtrans environment)")
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}
spec_b64 <- function(spec) {
  js <- jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(js)))
}
write_per_sample <- function(dir, genes, mat) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (s in colnames(mat)) {
    write.table(data.frame(genes, as.integer(mat[, s])),
                file.path(dir, paste0(s, ".txt")),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
}
run_modern <- function(work, name, model, samples_file, counts_dir, model_spec,
                       features = "deseq2,plots") {
  res_dir <- file.path(work, paste0("results_", name))
  log_file <- file.path(work, paste0("log_", name, ".txt"))
  args <- c(
    script, "--root", root, "--results-dir", res_dir, "--species", "arabidopsis",
    "--model", model, "--slug", "test", "--samples", samples_file,
    "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--features", features, "--gene-sets", "none",
    "--model-spec-b64", spec_b64(model_spec)
  )
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text, modern = file.path(res_dir, "models", "test", "modern"))
}
read_manifest <- function(run) {
  jsonlite::fromJSON(file.path(run$modern, "modern_de.manifest.json"), simplifyVector = FALSE)
}

work <- tempfile("rtrans_deseq2_shrink_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

set.seed(42)
n_genes <- 120L
genes <- sprintf("GENE%03d", seq_len(n_genes))
base_mu <- 30 + seq_len(n_genes) * 4

# ---- branch 1: contrast maps to a named DESeq2 coefficient -> apeglm --------
s1_samples <- c("ctrl_1", "ctrl_2", "ctrl_3", "treat_1", "treat_2", "treat_3")
s1 <- data.frame("Sample names" = s1_samples,
                 Condition = c(rep("control", 3), rep("treatment", 3)),
                 check.names = FALSE, stringsAsFactors = FALSE)
s1_file <- file.path(work, "samples_apeglm.tsv")
write_tsv(s1, s1_file)
mat1 <- sapply(seq_along(s1_samples), function(j) {
  mult <- if (j > 3) 1.8 else 1
  rnbinom(n_genes, mu = base_mu * mult, size = 15)
})
colnames(mat1) <- s1_samples
dir1 <- file.path(work, "counts_apeglm")
write_per_sample(dir1, genes, mat1)
spec1 <- list(
  name = "Condition", slug = "test", formula = "~ Condition",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  reference_levels = list(Condition = "control")
)
run1 <- run_modern(work, "apeglm", "Condition", s1_file, dir1, spec1)
assert_true(run1$status == 0, paste("apeglm branch run failed:", run1$log))
m1 <- read_manifest(run1)
sh1 <- m1$deseq2_shrinkage
assert_true(is.list(sh1), "deseq2_shrinkage recorded")
assert_true(identical(sh1$requested, "apeglm"), "requested method recorded as apeglm")
assert_true(identical(sh1$actual, "apeglm"), "actual method recorded as apeglm when coef matches")
assert_true(isTRUE(sh1$applied), "apeglm marked applied")
assert_true(identical(sh1$output_file, "de_deseq2_apeglm.tsv") ||
              identical(m1$deseq2_output_file, "de_deseq2_apeglm.tsv"),
            "apeglm output filename recorded")
assert_true(file.exists(file.path(run1$modern, "de_deseq2_apeglm.tsv")),
            "de_deseq2_apeglm.tsv produced")
assert_true(!file.exists(file.path(run1$modern, "de_deseq2_mle.tsv")),
            "no MLE fallback file when apeglm applied")
assert_true(identical(m1$deseq2_coefficient, "Condition_treatment_vs_control"),
            "equivalent named coefficient used for explicit contrast")
d1 <- data.table::fread(file.path(run1$modern, "de_deseq2_apeglm.tsv"), data.table = FALSE)
assert_true(any(abs(d1$log2FoldChange - d1$log2FoldChange_MLE) > 1e-8, na.rm = TRUE),
            "apeglm actually changed at least some log2FC values vs MLE")
assert_true(file.exists(file.path(run1$modern, "plots", "volcano_deseq2.png")),
            "volcano plot produced")

# ---- branch 2: contrast has no equivalent named coef -> MLE fallback --------
s2_samples <- c("A_1", "A_2", "A_3", "B_1", "B_2", "B_3", "C_1", "C_2", "C_3")
s2 <- data.frame("Sample names" = s2_samples,
                 Group = rep(c("A", "B", "C"), each = 3),
                 check.names = FALSE, stringsAsFactors = FALSE)
s2_file <- file.path(work, "samples_mle.tsv")
write_tsv(s2, s2_file)
mat2 <- sapply(seq_along(s2_samples), function(j) {
  grp <- s2$Group[j]
  mult <- if (grp == "B") 1.6 else if (grp == "C") 0.8 else 1
  rnbinom(n_genes, mu = base_mu * mult, size = 15)
})
colnames(mat2) <- s2_samples
dir2 <- file.path(work, "counts_mle")
write_per_sample(dir2, genes, mat2)
spec2 <- list(
  name = "Group", slug = "test", formula = "~ Group",
  contrast = list(factor = "Group", numerator = "B", denominator = "C"),
  reference_levels = list(Group = "A")
)
run2 <- run_modern(work, "mle", "Group", s2_file, dir2, spec2)
assert_true(run2$status == 0, paste("MLE fallback branch run failed:", run2$log))
m2 <- read_manifest(run2)
sh2 <- m2$deseq2_shrinkage
assert_true(is.list(sh2), "fallback deseq2_shrinkage recorded")
assert_true(identical(sh2$requested, "apeglm"), "requested method still apeglm in fallback")
assert_true(identical(sh2$actual, "MLE"), "actual method recorded as MLE in fallback")
assert_true(!isTRUE(sh2$applied), "fallback marked not applied")
assert_true(is.character(sh2$reason) && nzchar(sh2$reason), "fallback reason recorded")
assert_true(grepl("coef", sh2$reason, fixed = TRUE) &&
              grepl("apeglm", sh2$reason, fixed = TRUE),
            "fallback reason explains apeglm coef requirement")
assert_true(!is.null(sh2$method_label) &&
              grepl("MLE", sh2$method_label, fixed = TRUE) &&
              !grepl("^DESeq2 \\+ apeglm$", sh2$method_label),
            "fallback method label does not claim plain apeglm")
assert_true(identical(m2$deseq2_output_file, "de_deseq2_mle.tsv"),
            "fallback output filename recorded")
assert_true(file.exists(file.path(run2$modern, "de_deseq2_mle.tsv")),
            "de_deseq2_mle.tsv produced")
assert_true(!file.exists(file.path(run2$modern, "de_deseq2_apeglm.tsv")),
            "no falsely named apeglm file in fallback")
d2 <- data.table::fread(file.path(run2$modern, "de_deseq2_mle.tsv"), data.table = FALSE)
assert_true(all(abs(d2$log2FoldChange - d2$log2FoldChange_MLE) < 1e-12, na.rm = TRUE),
            "fallback log2FC equals MLE values")
assert_true(grepl("fallback reason", run2$log, ignore.case = TRUE),
            "fallback reason logged")
assert_true(file.exists(file.path(run2$modern, "plots", "volcano_deseq2.png")),
            "fallback volcano plot produced")

cat("OK: R DESeq2 shrinkage tests passed (", work, ")\n", sep = "")
