#!/usr/bin/env Rscript
# Issue #31: fast R syntax check for all workflow/test/report R sources.
# Run in CI r-tests job: Rscript bin/check_r_syntax.R [root]

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) args[[1L]] else "."

files <- character(0)
for (sub in c("workflow/scripts", "tests", "reports")) {
  dir <- file.path(root, sub)
  if (dir.exists(dir)) {
    found <- list.files(dir, pattern = "[.]R$", full.names = TRUE, recursive = TRUE)
    files <- c(files, found)
  }
}
files <- sort(unique(normalizePath(files, winslash = "/", mustWork = FALSE)))
if (!length(files)) {
  stop("No R files found under workflow/scripts, tests or reports")
}

errors <- character(0)
for (f in files) {
  tryCatch(
    parse(file = f, keep.source = FALSE),
    error = function(e) {
      errors <<- c(errors, sprintf("%s: %s", f, conditionMessage(e)))
    }
  )
}
if (length(errors)) {
  cat("R syntax check failed:\n", paste0("  - ", errors, collapse = "\n"), "\n", sep = "", file = stderr())
  quit(status = 1L, save = "no")
}
cat(sprintf("OK: R syntax valid for %d files\n", length(files)))
