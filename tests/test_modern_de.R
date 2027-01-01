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
                       counts_table = NULL, features = "", model_spec = NULL,
                       species = "arabidopsis", merge_separator = NULL,
                       fractional_policy = NULL, model_overrides = NULL) {
  res_dir <- file.path(work, paste0("results_", name))
  log_file <- file.path(work, paste0("log_", name, ".txt"))
  args <- c(
    script, "--root", root, "--results-dir", res_dir, "--species", species,
    "--model", model, "--slug", "test", "--samples", samples,
    "--features", features, "--gene-sets", "none",
    "--counts-cache-auto-max-bytes", "0"
  )
  if (!is.null(counts_dir)) {
    args <- c(args, "--counts-dir", counts_dir, "--counts-suffix", ".txt")
  }
  if (!is.null(counts_table)) args <- c(args, "--counts-table", counts_table)
  if (!is.null(merge_separator)) args <- c(args, "--merge-separator", merge_separator)
  if (!is.null(fractional_policy)) args <- c(args, "--fractional-policy", fractional_policy)
  if (!is.null(model_spec)) args <- c(args, "--model-spec-b64", spec_b64(model_spec))
  if (!is.null(model_overrides)) {
    args <- c(args, "--model-overrides-b64", spec_b64(model_overrides))
  }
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
# Keep the shared counts cache isolated from the repository tree.
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)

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
assert_true(is.null(m$model_overrides),
            "default modern_de manifest records no model_overrides provenance")
assert_true("Conditiontreatment" %in% unlist(m$design_columns), "design column recorded")
assert_true(grepl("Conditiontreatment", m$effect_description, fixed = TRUE), "effect_description recorded")
assert_true(length(m$file_sizes) >= 1, "file_sizes recorded")
assert_true(!is.null(m$counts_cache) && m$counts_cache$status %in% c("hit", "miss", "fallback", "bypassed"),
            "counts_cache status recorded in modern_de manifest")
assert_true(is.character(m$gene_universe_hash) && nzchar(m$gene_universe_hash),
            "tested-gene universe hash recorded in modern_de manifest")
hash_algo <- as.character(m$gene_universe_hash_algorithm)
assert_true(hash_algo %in% c("sha256", "md5"), "gene universe hash algorithm recorded")
assert_true(nchar(m$gene_universe_hash) == if (identical(hash_algo, "sha256")) 64L else 32L,
            "gene universe hash length matches recorded algorithm")
assert_true(identical(as.integer(m$gene_universe_size), as.integer(m$n_genes_tested)),
            "gene universe size matches n_genes_tested")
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

# ---- 9. reordered genes and fractional counts policy -------------------------
reord_dir <- copy_counts("counts_reordered")
f_reord <- file.path(reord_dir, "treat_2.txt")
lines <- readLines(f_reord)
writeLines(rev(lines), f_reord)
run <- run_modern(work, "reordered", "Condition", s_design, counts_dir = reord_dir)
assert_true(run$status == 0, paste("reordered genes run failed:", run$log))
m <- read_manifest(run)
assert_true(m$n_genes_input == n_genes, "reordered gene files aligned by ID")

frac_dir <- copy_counts("counts_fractional")
f_frac <- file.path(frac_dir, "ctrl_1.txt")
lines <- readLines(f_frac)
parts <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
parts[2] <- "40.25"
lines[1] <- paste(parts, collapse = "\t")
writeLines(lines, f_frac)

run <- run_modern(work, "frac_reject", "Condition", s_design, counts_dir = frac_dir)
assert_true(run$status != 0, "fractional counts must be rejected by default")
assert_true(grepl("Non-integer", run$log, fixed = TRUE), "fractional reject error expected")
assert_true(!file.exists(file.path(run$modern, "modern_de.manifest.json")),
            "failed fractional reject must not write a manifest")

run <- run_modern(work, "frac_round", "Condition", s_design, counts_dir = frac_dir,
                  fractional_policy = "round")
assert_true(run$status == 0, paste("fractional round run failed:", run$log))
m <- read_manifest(run)
fc <- m$counts_validation$fractional_counts
assert_true(identical(fc$policy, "round"), "fractional policy recorded in manifest")
assert_true(as.integer(fc$n_affected) == 1L, "affected fractional count recorded")
assert_true(length(fc$examples) == 1L && identical(fc$examples[[1]]$gene_id, genes[1]),
            "fractional example recorded in manifest")
assert_true(abs(as.numeric(fc$examples[[1]]$value) - 40.25) < 1e-9,
            "affected fractional value recorded")
assert_true(grepl("Fractional counts", run$log, fixed = TRUE), "fractional rounding logged")

# ---- 10. merge_samples_separator: default, custom, disabled ------------------
write_member <- function(dir, name, offset) {
  vals <- as.integer(round(base + offset + seq_len(n_genes)))
  write.table(data.frame(genes, vals), file.path(dir, paste0(name, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
samples_merged <- data.frame(
  "Sample names" = c("A,B", "C,D", "E,F", "G,H"),
  Condition = c("control", "control", "treatment", "treatment"),
  check.names = FALSE, stringsAsFactors = FALSE
)
write_tsv(samples_merged, file.path(work, "samples_merged.tsv"))
merged_parts <- file.path(work, "counts_merged_parts")
dir.create(merged_parts)
for (k in seq_along(LETTERS[1:8])) {
  write_member(merged_parts, LETTERS[k], k * 10)
}
merged_direct <- file.path(work, "counts_merged_direct")
dir.create(merged_direct)
file.copy(list.files(merged_parts, full.names = TRUE), merged_direct)
for (nm in c("A,B", "C,D", "E,F", "G,H")) {
  write_member(merged_direct, nm, 5)
}

# default comma separator joins parts
run <- run_modern(work, "merged_default", "Condition",
                  file.path(work, "samples_merged.tsv"), counts_dir = merged_parts)
assert_true(run$status == 0, paste("default merged separator run failed:", run$log))
m <- read_manifest(run)
assert_true(identical(m$counts_validation$merge_separator, ","),
            "default merge separator recorded")
assert_true(all(c("A,B", "G,H") %in% unlist(m$samples_used)),
            "merged sample names preserved in manifest")
cpm_hdr <- strsplit(readLines(file.path(run$modern, "cpm_matrix.tsv"), n = 1),
                    "\t", fixed = TRUE)[[1]]
assert_true(all(c("A,B", "G,H") %in% cpm_hdr), "merged samples present in CPM matrix")

# custom separator "|"
samples_pipe <- samples_merged
samples_pipe[["Sample names"]] <- gsub(",", "|", samples_merged[["Sample names"]], fixed = TRUE)
write_tsv(samples_pipe, file.path(work, "samples_pipe.tsv"))
run <- run_modern(work, "merged_pipe", "Condition",
                  file.path(work, "samples_pipe.tsv"), counts_dir = merged_parts,
                  merge_separator = "|")
assert_true(run$status == 0, paste("custom separator run failed:", run$log))
m <- read_manifest(run)
assert_true(identical(m$counts_validation$merge_separator, "|"),
            "custom separator recorded in manifest")
run <- run_modern(work, "merged_pipe_wrong", "Condition",
                  file.path(work, "samples_pipe.tsv"), counts_dir = merged_parts)
assert_true(run$status != 0, "default separator must not split custom '|' names")
assert_true(grepl("Counts file not found", run$log, fixed = TRUE),
            "missing direct file for custom separator names expected")

# disabled separator (""): direct composite-name files only
run <- run_modern(work, "merged_disabled_direct", "Condition",
                  file.path(work, "samples_merged.tsv"), counts_dir = merged_direct,
                  merge_separator = "")
assert_true(run$status == 0, paste("disabled separator direct-file run failed:", run$log))
m <- read_manifest(run)
assert_true(identical(m$counts_validation$merge_separator, ""),
            "disabled separator recorded in manifest")
run <- run_modern(work, "merged_disabled_parts", "Condition",
                  file.path(work, "samples_merged.tsv"), counts_dir = merged_parts,
                  merge_separator = "")
assert_true(run$status != 0, "disabled separator must not split composite sample names")
assert_true(grepl("Counts file not found", run$log, fixed = TRUE),
            "disabled separator requires direct file")

# direct file coexisting with parts: direct wins (values differ from sum)
run <- run_modern(work, "merged_both_direct", "Condition",
                  file.path(work, "samples_merged.tsv"), counts_dir = merged_direct)
assert_true(run$status == 0, paste("direct+parts run failed:", run$log))

# missing part file
samples_missing_part <- samples_merged
samples_missing_part[["Sample names"]][4] <- "G,Z"
write_tsv(samples_missing_part, file.path(work, "samples_missing_part.tsv"))
run <- run_modern(work, "merged_missing_part", "Condition",
                  file.path(work, "samples_missing_part.tsv"), counts_dir = merged_parts)
assert_true(run$status != 0, "missing merged part must fail")
assert_true(grepl("not found", run$log, fixed = TRUE), "missing part error expected")

# mismatched gene IDs between parts
bad_part <- file.path(work, "counts_bad_part")
dir.create(bad_part)
file.copy(list.files(merged_parts, full.names = TRUE), bad_part)
lines <- readLines(file.path(bad_part, "B.txt"))
writeLines(lines[-length(lines)], file.path(bad_part, "B.txt"))
run <- run_modern(work, "merged_mismatch_geneparts", "Condition",
                  file.path(work, "samples_merged.tsv"), counts_dir = bad_part)
assert_true(run$status != 0, "mismatched gene IDs across merged parts must fail")
assert_true(grepl("different gene sets", run$log, fixed = TRUE),
            "mismatched gene IDs message expected")

# ---- 11. legacy CPM alignment (human profile + results/CPMs.tsv) -------------
cpm_genes <- genes[1:20]
write_cpms <- function(res_dir, cpm_mat, cpm_genes, samples) {
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  con <- file(file.path(res_dir, "CPMs.tsv"), open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(paste(samples, collapse = "\t"), con)
  for (i in seq_along(cpm_genes)) {
    writeLines(paste(c(cpm_genes[i], as.character(cpm_mat[i, ])),
                     collapse = "\t"), con)
  }
}
cpm_values <- matrix(seq_len(length(cpm_genes) * 6), nrow = length(cpm_genes),
                     dimnames = list(cpm_genes, samples_design[["Sample names"]]))
s_human <- file.path(work, "samples_human.tsv")
write_tsv(samples_design, s_human)
# legacy CPM branch: extra raw genes filtered and reported
res_human <- file.path(work, "results_human_ok")
write_cpms(res_human, cpm_values, cpm_genes, samples_design[["Sample names"]])
run <- run_modern(work, "human_ok", "Condition", s_human, counts_dir = counts_dir,
                  species = "human")
assert_true(run$status == 0, paste("legacy CPM alignment run failed:", run$log))
m <- read_manifest(run)
assert_true(as.integer(m$n_genes_input) == length(cpm_genes), "CPM gene universe used")
assert_true(as.integer(m$legacy_cpm_alignment$n_extra_raw_genes_filtered) == n_genes - length(cpm_genes),
            "extra raw genes filtered and reported in manifest")
assert_true(grepl("extra raw genes filtered", run$log, fixed = TRUE),
            "extra raw genes filtering logged")
assert_true(m$legacy_cpm_alignment$n_missing_cpm_genes == 0L,
            "no missing CPM genes recorded for valid alignment")

# missing CPM gene in raw counts must be rejected (no silent zero row)
cpm_genes_missing <- cpm_genes
cpm_genes_missing[length(cpm_genes_missing)] <- "MISSING_GENE"
res_missing_gene <- file.path(work, "results_human_missing_gene")
write_cpms(res_missing_gene, cpm_values, cpm_genes_missing, samples_design[["Sample names"]])
run <- run_modern(work, "human_missing_gene", "Condition", s_human, counts_dir = counts_dir,
                  species = "human")
assert_true(run$status != 0, "CPM gene missing from raw counts must fail")
assert_true(grepl("missing from raw counts", run$log, fixed = TRUE) &&
              grepl("MISSING_GENE", run$log, fixed = TRUE),
            "missing CPM ID reported in error")

# duplicate/ambiguous CPM gene IDs rejected
cpm_genes_dup <- cpm_genes
cpm_genes_dup[length(cpm_genes_dup)] <- cpm_genes_dup[1]
res_dup_gene <- file.path(work, "results_human_dup_gene")
write_cpms(res_dup_gene, cpm_values, cpm_genes_dup, samples_design[["Sample names"]])
run <- run_modern(work, "human_dup_gene", "Condition", s_human, counts_dir = counts_dir,
                  species = "human")
assert_true(run$status != 0, "duplicate CPM gene IDs must fail")
assert_true(grepl("Duplicate gene IDs", run$log, fixed = TRUE),
            "duplicate CPM gene error expected")

# duplicate CPM sample IDs rejected
dup_samples <- samples_design[["Sample names"]]
dup_samples[2] <- dup_samples[1]
res_dup_sample <- file.path(work, "results_human_dup_sample")
write_cpms(res_dup_sample, cpm_values, cpm_genes, dup_samples)
run <- run_modern(work, "human_dup_sample", "Condition", s_human, counts_dir = counts_dir,
                  species = "human")
assert_true(run$status != 0, "duplicate CPM sample IDs must fail")
assert_true(grepl("Duplicate/ambiguous sample IDs", run$log, fixed = TRUE),
            "duplicate CPM sample error expected")

# ---- 12. failed monolithic rerun preserves previous outputs/state (issue #63)
snap_tree <- function(dir) {
  if (!dir.exists(dir)) return(character())
  fs <- sort(list.files(dir, recursive = TRUE, full.names = TRUE,
                        all.files = TRUE, no.. = TRUE))
  fs <- fs[!dir.exists(fs)]
  if (!length(fs)) return(character())
  stats::setNames(as.character(tools::md5sum(fs)),
                  normalizePath(fs, winslash = "/"))
}
mono_before <- snap_tree(res_human)
bad_spec <- list(
  name = "Condition", slug = "test", formula = "~ Condition",
  contrast = list(factor = "Condition", numerator = "no_such_level",
                  denominator = "treatment")
)
r_fail <- run_modern(work, "human_ok", "Condition", s_human,
                     counts_dir = counts_dir, species = "human",
                     model_spec = bad_spec)
assert_true(r_fail$status != 0, "monolithic rerun with invalid contrast must fail")
assert_true(grepl("Contrast numerator level 'no_such_level' not found",
                  r_fail$log, fixed = TRUE),
            "monolithic validation failure reason explicit")
assert_true(identical(snap_tree(res_human), mono_before),
            "failed monolithic rerun preserved previous outputs, manifests and RDS state")
assert_true(!any(grepl("tx_", list.files(dirname(file.path(res_human, "models",
                                                          "test", "modern")),
                                         all.files = TRUE, no.. = TRUE))),
            "failed monolithic rerun cleaned staging directories")

# ---- 13. per-model override provenance recorded when passed (issue #92) ------
overrides_payload <- list(
  configured = TRUE, model = "test", whitelist_version = 1L,
  whitelist_sha256 = strrep("e", 64),
  overrides = list(modern_de = list(features = list("deseq2"))),
  applied_overrides = stats::setNames(
    list(list("deseq2")), "modern_de.features"
  ),
  effective_config = list(
    modern_de = list(features = list("deseq2"), gene_sets = list("H"))
  ),
  diff = list(
    modern_de.features = list(base = list("deseq2", "limma_voom"),
                              effective = list("deseq2"))
  ),
  changed_keys = list("modern_de.features"),
  effective_config_sha256 = strrep("a", 64),
  base_config_sha256 = strrep("b", 64),
  override_sha256 = strrep("c", 64),
  provenance_sha256 = strrep("d", 64),
  warnings = list()
)
run_ov <- run_modern(work, "overrides", "Condition", s_design,
                     counts_dir = counts_dir, model_overrides = overrides_payload)
assert_true(run_ov$status == 0, paste("model overrides run failed:", run_ov$log))
m_ov <- read_manifest(run_ov)
assert_true(isTRUE(m_ov$model_overrides$configured),
            "model_overrides provenance recorded when configured")
assert_true(identical(as.integer(m_ov$model_overrides$whitelist_version), 1L),
            "model_overrides whitelist_version recorded")
assert_true(identical(unlist(m_ov$model_overrides$applied_overrides[["modern_de.features"]]),
                      "deseq2"),
            "model_overrides applied_overrides recorded")
assert_true(identical(m_ov$model_overrides$effective_config_sha256, strrep("a", 64)),
            "model_overrides effective_config_sha256 recorded")

cat("OK: R modern_de tests passed (", work, ")\n", sep = "")
