#!/usr/bin/env Rscript
# Refresh tests/reference/bioc/baseline.json from a reviewed integration run.
#
# Usage (from the repository root, in workflow/envs/rtrans-bioc-ci.yaml):
#   Rscript tests/bioc/update_baselines.R
#
# This runs tests/test_bioc_integration.R --update-baselines. Review the JSON
# diff and diagnostics before committing; never refresh baselines blindly.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/bioc/update_baselines.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), "..", ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
test_script <- file.path(root, "tests", "test_bioc_integration.R")
if (!file.exists(test_script)) stop("Integration test script not found: ", test_script)

extra <- commandArgs(trailingOnly = TRUE)
args <- c(test_script, "--update-baselines", extra)
qargs <- vapply(args, shQuote, character(1))
status <- system2(rscript, qargs)
if (!identical(as.integer(status), 0L)) {
  quit(save = "no", status = as.integer(status), runLast = FALSE)
}
cat("Baseline update run completed. Review git diff tests/reference/bioc/baseline.json before committing.\n")
