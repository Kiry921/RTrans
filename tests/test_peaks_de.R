#!/usr/bin/env Rscript
# Tests for the peaks_de R/Bioconductor peak DE engine (issue #89).
# Parser/design/error-handling tests run with standard R test dependencies.
# limma/edgeR/DESeq2 method tests run only when the packages are installed;
# missing packages must be reported explicitly (never silently replaced).

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_peaks_de.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
engine <- file.path(root, "workflow", "scripts", "step_peaks_de_de.R")
stopifnot(file.exists(engine))

for (pkg in c("jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

read_json <- function(path) {
  jsonlite::fromJSON(paste(readLines(path, warn = FALSE), collapse = "\n"),
                     simplifyVector = FALSE)
}

work <- tempfile("rtrans_peaks_de_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- fixtures -----------------------------------------------------------------
samples_path <- file.path(work, "samples.tsv")
samples <- data.frame(
  "Sample names" = c("ctrl_1", "ctrl_2", "ctrl_3", "treat_1", "treat_2", "treat_3"),
  Cond = c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"),
  Group = c("A", "A", "B", "A", "A", "B"),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.table(samples, samples_path, sep = "\t", quote = FALSE, row.names = FALSE)

peak_counts <- data.frame(
  peak_id = c("chr1:100-200", "chr1:300-400", "chr2:100-200", "chr2:500-600"),
  ctrl_1 = c(10, 20, 30, 15),
  ctrl_2 = c(12, 22, 28, 14),
  ctrl_3 = c(9, 18, 32, 16),
  treat_1 = c(100, 24, 35, 90),
  treat_2 = c(110, 20, 40, 85),
  treat_3 = c(95, 26, 30, 100),
  check.names = FALSE, stringsAsFactors = FALSE
)
peak_counts_path <- file.path(work, "peak_counts.tsv")
write.table(peak_counts, peak_counts_path, sep = "\t", quote = FALSE, row.names = FALSE)

tasks <- list(
  models = list(
    list(name = "Cond", slug = "cond_ok", formula = NULL, coefficient = NULL,
         contrast = list(factor = "Cond", numerator = "treat", denominator = "ctrl"),
         reference_levels = NULL, paired = NULL,
         out_dir = file.path(work, "out_cond")),
    list(name = "Cond + Group", slug = "ambiguous_effect", formula = NULL,
         coefficient = NULL, contrast = NULL, reference_levels = NULL, paired = NULL,
         out_dir = file.path(work, "out_ambiguous")),
    list(name = "MissingPredictor", slug = "missing_predictor", formula = NULL,
         coefficient = NULL, contrast = NULL, reference_levels = NULL, paired = NULL,
         out_dir = file.path(work, "out_missing"))
  ),
  methods = list("limma_voom", "edger_ql"),
  paired = list()
)
tasks_path <- file.path(work, "tasks.json")
jsonlite::write_json(tasks, tasks_path, auto_unbox = TRUE, null = "null", pretty = TRUE)

log_path <- file.path(work, "engine.log")
status <- system2(
  rscript,
  vapply(c(engine, "--root", root, "--peak-counts", peak_counts_path,
           "--samples", samples_path, "--tasks", tasks_path),
         shQuote, character(1)),
  stdout = log_path, stderr = log_path
)
log_text <- paste(readLines(log_path, warn = FALSE), collapse = "\n")
assert_true(identical(as.integer(status), 0L),
            paste("R peak DE engine exited non-zero:", status, log_text))

# ---- design/validation errors are recorded explicitly per model ----------------
info_ambiguous <- read_json(file.path(work, "out_ambiguous", "peak_de_run_info.json"))
assert_true(identical(info_ambiguous$status, "error"),
            "ambiguous multi-coefficient design must be an explicit error")
assert_true(grepl("ambiguous", info_ambiguous$status_detail, ignore.case = TRUE),
            paste("ambiguous status_detail:", info_ambiguous$status_detail))
assert_true(!file.exists(file.path(work, "out_ambiguous", "peak_de_limma_voom.tsv")),
            "failed model must not write DE tables")

info_missing <- read_json(file.path(work, "out_missing", "peak_de_run_info.json"))
assert_true(identical(info_missing$status, "error"),
            "missing predictor must be an explicit error")
assert_true(grepl("not found in sample sheet", info_missing$status_detail),
            paste("missing predictor detail:", info_missing$status_detail))

# ---- Bioc methods: success when available or explicit failure when missing -----
info_ok <- read_json(file.path(work, "out_cond", "peak_de_run_info.json"))
has_limma <- requireNamespace("limma", quietly = TRUE) &&
  requireNamespace("edgeR", quietly = TRUE)
if (has_limma) {
  assert_true(identical(info_ok$status, "ok"),
              paste("expected ok status with limma/edgeR installed:", info_ok$status_detail))
  for (method in c("limma_voom", "edger_ql")) {
    tbl_path <- file.path(work, "out_cond", sprintf("peak_de_%s.tsv", method))
    assert_true(file.exists(tbl_path), paste("missing table:", tbl_path))
    tbl <- read.delim(tbl_path, check.names = FALSE, stringsAsFactors = FALSE)
    assert_true(nrow(tbl) == 4L, paste("expected 4 peak rows for", method))
    assert_true(all(c("peak_id", "log2FoldChange", "pvalue", "padj",
                      "method", "method_label", "method_version") %in% colnames(tbl)),
                paste("missing harmonized columns for", method))
    sig <- tbl[tbl$peak_id %in% c("chr1:100-200", "chr2:500-600"), , drop = FALSE]
    assert_true(all(sig$log2FoldChange > 1),
                paste("expected strong up-regulation for", method))
    assert_true(all(sig$padj < 0.05), paste("expected significant padj for", method))
    assert_true(all(tbl$padj >= 0 & tbl$padj <= 1, na.rm = TRUE),
                paste("padj values out of range for", method))
  }
  assert_true(identical(info_ok$design$contrast$factor, "Cond"),
              "contrast metadata recorded")
  assert_true(length(info_ok$samples_used) == 6L, "all six samples used")
  assert_true(!is.null(info_ok$package_versions$limma),
              "limma version recorded in run info")
} else {
  assert_true(identical(info_ok$status, "error") || identical(info_ok$status, "partial"),
              "missing Bioc packages must produce explicit non-ok status")
  assert_true(length(info_ok$methods) == 2L,
              "method statuses recorded for missing Bioc packages")
  for (method in names(info_ok$methods)) {
    assert_true(identical(info_ok$methods[[method]]$status, "error"),
                paste("expected explicit error status for", method))
  }
  assert_true(!file.exists(file.path(work, "out_cond", "peak_de_limma_voom.tsv")),
              "no DE table should be written when method failed")
  assert_true(!file.exists(file.path(work, "out_cond", "peak_de_local_welch.tsv")),
              "no silent fallback engine table")
}

# ---- DESeq2 integer-count guard and optional run ------------------------------
tasks_deseq <- list(
  models = list(
    list(name = "Cond", slug = "deseq", formula = "~ Cond", coefficient = NULL,
         contrast = list(factor = "Cond", numerator = "treat", denominator = "ctrl"),
         reference_levels = NULL, paired = NULL,
         out_dir = file.path(work, "out_deseq"))
  ),
  methods = list("deseq2"),
  paired = list()
)
tasks_deseq_path <- file.path(work, "tasks_deseq.json")
jsonlite::write_json(tasks_deseq, tasks_deseq_path, auto_unbox = TRUE, null = "null", pretty = TRUE)
frac_counts <- peak_counts
frac_counts$ctrl_1 <- frac_counts$ctrl_1 + 0.5
frac_path <- file.path(work, "peak_counts_fractional.tsv")
write.table(frac_counts, frac_path, sep = "\t", quote = FALSE, row.names = FALSE)
log2_path <- file.path(work, "engine_deseq.log")
status2 <- system2(
  rscript,
  vapply(c(engine, "--root", root, "--peak-counts", frac_path,
           "--samples", samples_path, "--tasks", tasks_deseq_path),
         shQuote, character(1)),
  stdout = log2_path, stderr = log2_path
)
assert_true(identical(as.integer(status2), 0L),
            paste("DESeq2 fractional run exited non-zero:",
                  paste(readLines(log2_path, warn = FALSE), collapse = "\n")))
info_deseq <- read_json(file.path(work, "out_deseq", "peak_de_run_info.json"))
if (requireNamespace("DESeq2", quietly = TRUE)) {
  assert_true(identical(info_deseq$status, "error"),
              "DESeq2 must reject non-integer counts explicitly")
  assert_true(grepl("integer", info_deseq$status_detail, ignore.case = TRUE) ||
              grepl("integer", info_deseq$methods$deseq2$status_detail, ignore.case = TRUE),
              "non-integer DESeq2 error mentions integer counts")
} else {
  assert_true(identical(info_deseq$status, "error"),
              "missing DESeq2 must be an explicit error")
  assert_true(!file.exists(file.path(work, "out_deseq", "peak_de_deseq2.tsv")),
              "no DESeq2 table on failure")
}

cat("OK: peaks_de R engine tests passed\n")
