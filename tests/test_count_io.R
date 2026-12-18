#!/usr/bin/env Rscript
# Unit tests for workflow/scripts/count_io.R:
# fractional-count policy, validated reads (missing/reordered/duplicate),
# merged-sample separator precedence and legacy CPM alignment.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_count_io.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("R test dependency is not installed: data.table")
}
source(file.path(root, "workflow", "scripts", "count_io.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
expect_error <- function(expr, pattern, msg) {
  err <- tryCatch({
    force(expr)
    NULL
  }, error = function(e) conditionMessage(e))
  if (is.null(err)) stop("ASSERTION FAILED (expected error): ", msg, call. = FALSE)
  if (!grepl(pattern, err, ignore.case = TRUE)) {
    stop("ASSERTION FAILED: ", msg, " | unexpected error: ", err, call. = FALSE)
  }
  invisible(err)
}

work <- tempfile("rtrans_count_io_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

write_pairs <- function(path, genes, vals) {
  write.table(data.frame(genes, vals, stringsAsFactors = FALSE), path,
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

# ---- 1. fractional policy: explicit reject/round with recorded values -------
frac_mat <- matrix(c(1, 2, 3, 4), nrow = 2,
                   dimnames = list(c("G1", "G2"), c("S1", "S2")))
frac_mat[1, 1] <- 2.25
expect_error(apply_fractional_policy(frac_mat, "reject"), "Non-integer", "fractional reject")
# round() warns explicitly; capture the returned value instead of the warning
rp <- withCallingHandlers(
  apply_fractional_policy(frac_mat, "round"),
  warning = function(w) invokeRestart("muffleWarning")
)
assert_true(rp$info$policy == "round", "round policy recorded")
assert_true(rp$info$n_affected == 1L, "round affected count recorded")
assert_true(length(rp$info$examples) == 1L, "round example recorded")
assert_true(rp$info$examples[[1]]$gene_id == "G1" && rp$info$examples[[1]]$sample == "S1",
            "round example gene/sample recorded")
assert_true(abs(rp$info$examples[[1]]$value - 2.25) < 1e-9, "round example original value recorded")
assert_true(rp$matrix["G1", "S1"] == 2, "round applied to nearest integer")
expect_error(apply_fractional_policy(frac_mat, "ceil"), "Unknown fractional", "unknown policy rejected")

# ---- 2. validated per-sample reads: missing / reordered / duplicate / frac --
nz_dir <- file.path(work, "counts_nz")
dir.create(nz_dir)
genes <- c("G1", "G2", "G3")
write_pairs(file.path(nz_dir, "S1.txt"), genes, c(1, 2, 3))
write_pairs(file.path(nz_dir, "S2.txt"), rev(genes), c(6, 5, 4))  # reordered rows
write_pairs(file.path(nz_dir, "S3.txt"), genes, c(7, 8, 9))

out <- read_counts_validated(c("S1", "S2", "S3"), root, nz_dir, ".txt", context = "test")
assert_true(identical(rownames(out), genes), "gene order from first sample preserved")
assert_true(out["G2", "S2"] == 5, "reordered genes aligned by ID, not row position")
assert_true(out["G1", "S2"] == 4 && out["G3", "S2"] == 6, "reordered values aligned by ID")
cv <- attr(out, "counts_validation")
assert_true(!is.null(cv) && cv$fractional_counts$n_affected == 0L, "no fractional values recorded")

expect_error(
  read_counts_validated(c("S1", "MISSING"), root, nz_dir, ".txt", context = "test"),
  "Counts file not found",
  "missing sample file rejected"
)

bad_missing_gene <- file.path(work, "counts_missing_gene")
dir.create(bad_missing_gene)
write_pairs(file.path(bad_missing_gene, "S1.txt"), genes, c(1, 2, 3))
write_pairs(file.path(bad_missing_gene, "S2.txt"), genes[1:2], c(4, 5))
expect_error(
  read_counts_validated(c("S1", "S2"), root, bad_missing_gene, ".txt", context = "test"),
  "different gene sets",
  "missing genes between sample files rejected"
)

dup_dir <- file.path(work, "counts_dup_gene")
dir.create(dup_dir)
write_pairs(file.path(dup_dir, "S1.txt"), c("G1", "G2", "G2"), c(1, 2, 3))
write_pairs(file.path(dup_dir, "S2.txt"), genes, c(4, 5, 6))
expect_error(
  read_counts_validated(c("S1", "S2"), root, dup_dir, ".txt", context = "test"),
  "Duplicate gene IDs",
  "duplicate gene IDs rejected"
)

frac_dir <- file.path(work, "counts_frac")
dir.create(frac_dir)
write_pairs(file.path(frac_dir, "S1.txt"), genes, c(1, 2.25, 3))
write_pairs(file.path(frac_dir, "S2.txt"), genes, c(4, 5, 6))
expect_error(
  read_counts_validated(c("S1", "S2"), root, frac_dir, ".txt", context = "test"),
  "Non-integer",
  "fractional counts rejected by default"
)
out_round <- read_counts_validated(c("S1", "S2"), root, frac_dir, ".txt",
                                   fractional_policy = "round", context = "test")
cvr <- attr(out_round, "counts_validation")
assert_true(cvr$fractional_counts$policy == "round", "fractional policy recorded in attr")
assert_true(cvr$fractional_counts$n_affected == 1L, "fractional affected count recorded in attr")
assert_true(cvr$fractional_counts$examples[[1]]$gene_id == "G2", "fractional example recorded")
assert_true(out_round["G2", "S1"] == 2, "fractional value rounded explicitly")

# fractional values in counts.table follow the same policy
frac_tab <- file.path(work, "counts_frac.tsv")
write.table(data.frame(gene_id = genes, S1 = c(1, 2.25, 3), S2 = c(4, 5, 6),
                       check.names = FALSE),
            frac_tab, sep = "\t", quote = FALSE, row.names = FALSE)
expect_error(
  read_counts_validated(c("S1", "S2"), root, nz_dir, ".txt", counts_table = frac_tab,
                        context = "test"),
  "Non-integer",
  "fractional counts.table rejected by default"
)
out_tab_round <- read_counts_validated(c("S1", "S2"), root, nz_dir, ".txt",
                                       counts_table = frac_tab,
                                       fractional_policy = "round", context = "test")
assert_true(attr(out_tab_round, "counts_validation")$fractional_counts$n_affected == 1L,
            "fractional counts.table round recorded")

# ---- 3. merge_samples_separator: precedence, missing/mismatch, disabled -------
merge_dir <- file.path(work, "counts_merge")
dir.create(merge_dir)
write_pairs(file.path(merge_dir, "A.txt"), c("G1", "G2"), c(1, 2))
write_pairs(file.path(merge_dir, "B.txt"), c("G1", "G2"), c(10, 20))
write_pairs(file.path(merge_dir, "C.txt"), c("G1", "G2"), c(100, 200))
write_pairs(file.path(merge_dir, "A,B.txt"), c("G1", "G2"), c(7, 8))  # direct file

# direct file coexisting with parts: direct wins (default separator ",")
m_direct <- read_counts_validated(c("A,B", "C"), root, merge_dir, ".txt",
                                  merge_sep = ",", context = "test")
assert_true(identical(as.numeric(m_direct[, "A,B"]), c(7, 8)),
            "direct file takes precedence over merged parts")
assert_true(identical(as.numeric(m_direct[, "C"]), c(100, 200)),
            "unmerged sample read directly")

# default separator joins parts when no direct file exists
no_direct_dir <- file.path(work, "counts_merge_nodirect")
dir.create(no_direct_dir)
file.copy(file.path(merge_dir, c("A.txt", "B.txt", "C.txt")), no_direct_dir)
m_joined <- read_counts_validated(c("A,B", "C"), root, no_direct_dir, ".txt",
                                  merge_sep = ",", context = "test")
assert_true(identical(as.numeric(m_joined[, "A,B"]), c(11, 22)),
            "default separator sums parts")
# same data with disabled separator requires a direct file
expect_error(
  read_counts_validated(c("A,B", "C"), root, no_direct_dir, ".txt",
                        merge_sep = "", context = "test"),
  "Counts file not found",
  "disabled separator does not split sample names"
)
expect_error(
  read_counts_validated(c("A,B", "C"), root, no_direct_dir, ".txt",
                        merge_sep = "null", context = "test"),
  "Counts file not found",
  "null separator treated as disabled"
)
# disabled separator works when the composite-name direct file exists
m_disabled_direct <- read_counts_validated(c("A,B", "C"), root, merge_dir, ".txt",
                                           merge_sep = "", context = "test")
assert_true(identical(as.numeric(m_disabled_direct[, "A,B"]), c(7, 8)),
            "disabled separator uses direct composite-name file")

# custom separator "|" joins parts, default "," does not
write_pairs(file.path(merge_dir, "X.txt"), c("G1", "G2"), c(3, 4))
write_pairs(file.path(merge_dir, "Y.txt"), c("G1", "G2"), c(5, 6))
m_custom <- read_counts_validated(c("X|Y", "C"), root, merge_dir, ".txt",
                                  merge_sep = "|", context = "test")
assert_true(identical(as.numeric(m_custom[, "X|Y"]), c(8, 10)),
            "custom separator sums parts")
expect_error(
  read_counts_validated(c("X|Y", "C"), root, merge_dir, ".txt",
                        merge_sep = ",", context = "test"),
  "Counts file not found",
  "wrong separator does not split custom merged name"
)

# missing part file
expect_error(
  read_counts_validated(c("A,Z", "C"), root, no_direct_dir, ".txt",
                        merge_sep = ",", context = "test"),
  "not found",
  "missing merged part file rejected"
)
# repeated component
expect_error(
  read_counts_validated(c("A,A", "C"), root, no_direct_dir, ".txt",
                        merge_sep = ",", context = "test"),
  "repeats component",
  "duplicate merged components rejected"
)
# mismatched gene IDs between parts
write_pairs(file.path(no_direct_dir, "Z.txt"), c("G1"), c(3))
expect_error(
  read_counts_validated(c("A,Z", "C"), root, no_direct_dir, ".txt",
                        merge_sep = ",", context = "test"),
  "different gene sets",
  "mismatched gene IDs between merged parts rejected"
)

# ---- 4. legacy CPM alignment: extra raw genes filtered, missing rejected ------
cpm_mat <- matrix(c(10, 20, 30, 40, 50, 60), nrow = 3,
                  dimnames = list(c("G1", "G2", "G3"), c("S1", "S2")))
raw_mat <- matrix(0, nrow = 4, ncol = 2,
                  dimnames = list(c("G3", "G1", "G4", "G2"), c("S1", "S2")))
raw_mat["G1", ] <- c(1, 2)
raw_mat["G2", ] <- c(3, 4)
raw_mat["G3", ] <- c(5, 6)
raw_mat["G4", ] <- c(7, 8)
al <- align_legacy_cpm(cpm_mat, raw_mat, c("S1", "S2"), cpm_file = "CPMs.tsv")
assert_true(identical(rownames(al$counts_mat), c("G1", "G2", "G3")), "CPM gene order preserved")
assert_true(al$counts_mat["G2", "S1"] == 3 && al$counts_mat["G2", "S2"] == 4,
            "reordered raw genes aligned by gene ID")
assert_true(al$alignment$n_extra_raw_genes_filtered == 1L, "extra raw gene count reported")
assert_true(identical(unlist(al$alignment$extra_raw_genes_examples), "G4"),
            "extra raw gene example reported")
assert_true(al$alignment$n_missing_cpm_genes == 0L, "no missing CPM genes recorded")

cpm_missing <- cpm_mat
rownames(cpm_missing) <- c("G1", "G2", "G9")
expect_error(
  align_legacy_cpm(cpm_missing, raw_mat, c("S1", "S2"), cpm_file = "CPMs.tsv"),
  "missing from raw counts",
  "CPM gene missing from raw counts rejected (no zero fill)"
)
err_msg <- tryCatch(align_legacy_cpm(cpm_missing, raw_mat, c("S1", "S2")),
                    error = function(e) conditionMessage(e))
assert_true(grepl("G9", err_msg, fixed = TRUE), "missing CPM ID reported in error")

cpm_dup_gene <- cpm_mat
rownames(cpm_dup_gene) <- c("G1", " G1", "G2")
expect_error(
  align_legacy_cpm(cpm_dup_gene, raw_mat, c("S1", "S2")),
  "Duplicate gene IDs",
  "ambiguous/duplicate CPM gene IDs rejected"
)
cpm_dup_sample <- cpm_mat
colnames(cpm_dup_sample) <- c("S1", "S1")
expect_error(
  align_legacy_cpm(cpm_dup_sample, raw_mat, c("S1", "S2")),
  "Duplicate/ambiguous sample IDs",
  "duplicate CPM sample IDs rejected"
)
expect_error(
  align_legacy_cpm(cpm_mat, raw_mat, c("S1", "S3")),
  "missing in CPMs.tsv",
  "missing CPM sample rejected"
)
cpm_na <- cpm_mat
cpm_na[1, 1] <- NA_real_
expect_error(
  align_legacy_cpm(cpm_na, raw_mat, c("S1", "S2")),
  "NA/NaN/Inf",
  "NA CPM value rejected"
)

cat("OK: R count_io tests passed (", work, ")\n", sep = "")
