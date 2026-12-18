#!/usr/bin/env Rscript
# Integration tests for workflow/scripts/step_modern_de.R.
# Runs the script with --features "" (design + counts validation + manifest)
# and in two-sample log2FC-only mode; Bioconductor packages are not required.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_modern_de.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
script <- file.path(root, "workflow", "scripts", "step_modern_de.R")
stopifnot(file.exists(script))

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

spec_b64 <- function(spec) {
  json <- jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(json)))
}

run_modern <- function(work, name, model, samples, counts_dir = NULL,
                       counts_table = NULL, features = "", model_spec = NULL) {
  res_dir <- file.path(work, paste0("results_", name))
  log_file <- file.path(work, paste0("log_", name, ".txt"))
  args <- c(
    script, "--root", root, "--results-dir", res_dir, "--species", "arabidopsis",
    "--model", model, "--slug", "test", "--samples", samples,
    "--features", features, "--gene-sets", "none"
  )
  if (!is.null(counts_dir)) {
    args <- c(args, "--counts-dir", counts_dir, "--counts-suffix", ".txt")
  }
  if (!is.null(counts_table)) args <- c(args, "--counts-table", counts_table)
  if (!is.null(model_spec)) args <- c(args, "--model-spec-b64", spec_b64(model_spec))
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(
    status = status, log = log_text, results = res_dir,
    modern = file.path(res_dir, "models", "test", "modern")
  )
}

read_manifest <- function(run) {
  jsonlite::fromJSON(file.path(run$modern, "modern_de.manifest.json"), simplifyVector = FALSE)
}

work <- tempfile("rtrans_modern_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- fixtures -----------------------------------------------------------------
samples_design <- data.frame(
  "Sample names" = c("ctrl_1", "ctrl_2", "ctrl_3", "treat_1", "treat_2", "treat_3"),
  Condition = c("control", "control", "control", "treatment", "treatment", "treatment"),
  Age = c(21, 22, 23, 22, 24, 25),
  Sex = c("F", "M", "F", "M", "F", "M"),
  check.names = FALSE, stringsAsFactors = FALSE
)
write_tsv(samples_design, file.path(work, "samples_design.tsv"))
samples_space <- samples_design
names(samples_space)[2] <- "Condition label"
write_tsv(samples_space, file.path(work, "samples_space.tsv"))
samples_two <- data.frame(
  "Sample names" = c("ctrl_1", "treat_1"),
  Condition = c("control", "treatment"),
  check.names = FALSE, stringsAsFactors = FALSE
)
write_tsv(samples_two, file.path(work, "samples_two.tsv"))

set.seed(42)
n_genes <- 24L
genes <- sprintf("GENE%02d", seq_len(n_genes))
base <- 40 + seq_len(n_genes) * 5
counts_mat <- sapply(1:6, function(j) {
  as.integer(round(base * exp(rnorm(n_genes, 0, 0.15)) + (if (j > 3) 20 else 0)))
})
colnames(counts_mat) <- samples_design[["Sample names"]]
counts_dir <- file.path(work, "counts")
dir.create(counts_dir)
for (s in colnames(counts_mat)) {
  write.table(
    data.frame(genes, counts_mat[, s]),
    file.path(counts_dir, paste0(s, ".txt")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}
write_tsv(data.frame(gene_id = genes, counts_mat, check.names = FALSE),
          file.path(work, "counts.tsv"))

copy_counts <- function(name) {
  d <- file.path(work, name)
  dir.create(d)
  file.copy(list.files(counts_dir, full.names = TRUE), d)
  d
}
mismatch_dir <- copy_counts("counts_mismatch")
f_mis <- file.path(mismatch_dir, "treat_3.txt")
lines <- readLines(f_mis)
writeLines(lines[-length(lines)], f_mis)

na_dir <- copy_counts("counts_na")
f_na <- file.path(na_dir, "treat_1.txt")
lines <- readLines(f_na)
parts <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
parts[2] <- "NA"
lines[1] <- paste(parts, collapse = "\t")
writeLines(lines, f_na)

dup_dir <- copy_counts("counts_dup")
f_dup <- file.path(dup_dir, "ctrl_1.txt")
lines <- readLines(f_dup)
p1 <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
p2 <- strsplit(lines[2], "\t", fixed = TRUE)[[1]]
p2[1] <- p1[1]
lines[2] <- paste(p2, collapse = "\t")
writeLines(lines, f_dup)

tab_bad <- data.frame(gene_id = genes, counts_mat, check.names = FALSE)
tab_bad[1, "ctrl_1"] <- NA
write_tsv(tab_bad, file.path(work, "counts_bad.tsv"))

# ---- 1. simple factor model, manifest design fields, stale cleanup ------------
s_design <- file.path(work, "samples_design.tsv")
run <- run_modern(work, "base", "Condition", s_design, counts_dir = counts_dir)
assert_true(run$status == 0, paste("base run failed:", run$log))
m <- read_manifest(run)
assert_true(grepl("Condition", m$design_formula, fixed = TRUE), "design_formula recorded")
assert_true("Conditiontreatment" %in% unlist(m$design_columns), "design column recorded")
assert_true(grepl("Conditiontreatment", m$effect_description, fixed = TRUE), "effect_description recorded")
assert_true(length(m$file_sizes) >= 1, "file_sizes recorded")
assert_true(file.exists(file.path(run$modern, "cpm_matrix.tsv")), "cpm_matrix.tsv produced")

writeLines("stale", file.path(run$modern, "stale_old.tsv"))
dir.create(file.path(run$modern, "plots"), showWarnings = FALSE)
writeLines("stale", file.path(run$modern, "plots", "stale_old.png"))
run2 <- run_modern(work, "base", "Condition", s_design, counts_dir = counts_dir)
assert_true(run2$status == 0, paste("base rerun failed:", run2$log))
assert_true(!file.exists(file.path(run$modern, "stale_old.tsv")), "stale root file was not cleaned")
assert_true(!file.exists(file.path(run$modern, "plots", "stale_old.png")), "stale plot file was not cleaned")

# ---- 2. factor contrast + reference levels ------------------------------------
spec_contrast <- list(
  name = "Condition + Age", slug = "test", formula = "~ Condition + Age",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  reference_levels = list(Condition = "control")
)
run <- run_modern(work, "contrast", "Condition + Age", s_design,
                  counts_dir = counts_dir, model_spec = spec_contrast)
assert_true(run$status == 0, paste("contrast run failed:", run$log))
m <- read_manifest(run)
assert_true(identical(m$contrast$factor, "Condition"), "contrast factor recorded")
assert_true(identical(m$contrast$numerator, "treatment"), "contrast numerator recorded")
assert_true(identical(m$contrast$denominator, "control"), "contrast denominator recorded")
assert_true(identical(m$reference_levels$Condition, "control"), "reference level recorded")

# ---- 3. ambiguous multi-coefficient model must fail --------------------------
spec_ambig <- list(name = "Condition + Age", slug = "test", formula = "~ Condition + Age")
run <- run_modern(work, "ambig", "Condition + Age", s_design,
                  counts_dir = counts_dir, model_spec = spec_ambig)
assert_true(run$status != 0, "ambiguous model must fail")
assert_true(grepl("ambiguous", run$log, fixed = TRUE), "ambiguous effect error expected")
assert_true(!file.exists(file.path(run$modern, "modern_de.manifest.json")),
            "failed ambiguous run must not write a manifest")

# ---- 4. explicit coefficient ------------------------------------------------
spec_coef <- list(
  name = "Condition + Age", slug = "test", formula = "~ Condition + Age",
  coefficient = "Conditiontreatment", reference_levels = list(Condition = "control")
)
run <- run_modern(work, "coef", "Condition + Age", s_design,
                  counts_dir = counts_dir, model_spec = spec_coef)
assert_true(run$status == 0, paste("explicit coefficient run failed:", run$log))
m <- read_manifest(run)
assert_true(identical(m$coefficient, "Conditiontreatment"), "explicit coefficient recorded")
assert_true("Conditiontreatment" %in% unlist(m$design_columns), "design columns contain coefficient")

# ---- 5. predictor column name with a space ----------------------------------
run <- run_modern(work, "space", "Condition label", file.path(work, "samples_space.tsv"),
                  counts_dir = counts_dir)
assert_true(run$status == 0, paste("space-name predictor run failed:", run$log))
m <- read_manifest(run)
assert_true(identical(m$predictor_map[["Condition label"]], "Condition.label"),
            "safe predictor mapping recorded")
assert_true("Condition.labeltreatment" %in% unlist(m$design_columns),
            "safe design column recorded")

# ---- 6. invalid counts inputs must fail loudly ------------------------------
run <- run_modern(work, "mismatch", "Condition", s_design, counts_dir = mismatch_dir)
assert_true(run$status != 0, "mismatched gene sets must fail")
assert_true(grepl("different gene sets", run$log, fixed = TRUE), "gene-set mismatch error expected")

run <- run_modern(work, "na", "Condition", s_design, counts_dir = na_dir)
assert_true(run$status != 0, "NA count values must fail")
assert_true(grepl("NA/NaN|Non-numeric", run$log), "NA count error expected")

run <- run_modern(work, "dup", "Condition", s_design, counts_dir = dup_dir)
assert_true(run$status != 0, "duplicate gene IDs must fail")
assert_true(grepl("Duplicate gene IDs", run$log, fixed = TRUE), "duplicate gene error expected")

# ---- 7. counts table path (valid + bad) -------------------------------------
run <- run_modern(work, "table", "Condition", s_design,
                  counts_table = file.path(work, "counts.tsv"))
assert_true(run$status == 0, paste("valid counts table run failed:", run$log))
m <- read_manifest(run)
assert_true(grepl("counts.tsv", m$counts_source, fixed = TRUE), "counts_source recorded for table")

run <- run_modern(work, "table_bad", "Condition", s_design,
                  counts_table = file.path(work, "counts_bad.tsv"))
assert_true(run$status != 0, "bad counts table must fail")
assert_true(grepl("NA/NaN|Non-numeric", run$log), "bad table error expected")

# ---- 8. two-sample log2FC-only mode -----------------------------------------
run <- run_modern(work, "two", "Condition", file.path(work, "samples_two.tsv"),
                  counts_dir = counts_dir)
assert_true(run$status == 0, paste("two-sample run failed:", run$log))
m <- read_manifest(run)
assert_true(identical(m$method, "two_sample_log2fc_only"), "two-sample method recorded")
assert_true(identical(m$two_sample_groups$numerator, "treatment"), "two-sample numerator recorded")
assert_true(identical(m$two_sample_groups$denominator, "control"), "two-sample denominator recorded")
assert_true(file.exists(file.path(run$modern, "de_log2fc_only.tsv")), "log2FC table produced")
assert_true(file.exists(file.path(run$modern, "plots", "log2fc_only.png")), "log2FC plot produced")

cat("OK: R modern_de tests passed (", work, ")\n", sep = "")
