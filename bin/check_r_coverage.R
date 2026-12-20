#!/usr/bin/env Rscript
# Issue #31: modest, ratcheted R line-coverage gate on core modern modules.
# Run from repository root: Rscript bin/check_r_coverage.R
# Requires the optional `covr` package (installed in CI r-tests); without covr
# the script skips with an explicit message (local lightweight environments).
# Raise thresholds deliberately as coverage improves; never lower silently.

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) args[[1L]] else "."
old_wd <- setwd(root)
on.exit(setwd(old_wd), add = TRUE)

if (!requireNamespace("covr", quietly = TRUE)) {
  cat("SKIP: optional package covr is not installed; R coverage not measured\n")
  quit(status = 0L, save = "no")
}

targets <- list(
  list(
    sources = c("workflow/scripts/common.R", "workflow/scripts/annotation_coverage.R"),
    tests = "tests/test_annotation_coverage.R",
    threshold = 30
  ),
  list(
    sources = c("workflow/scripts/design_spec.R"),
    tests = "tests/test_design_spec.R",
    threshold = 60
  )
)

escape_regex <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
failed <- FALSE
for (target in targets) {
  for (src in target$sources) {
    if (!file.exists(src)) {
      cat(sprintf("FAILED: missing %s\n", src), file = stderr())
      failed <- TRUE
      next
    }
  }
  if (!file.exists(target$tests)) {
    cat(sprintf("FAILED: missing %s\n", target$tests), file = stderr())
    failed <- TRUE
    next
  }
  # covr loads `sources` into an instrumented environment before executing the
  # test file.  The standalone RTrans tests normally `source()` the same files
  # into the global environment, which would replace the instrumented copies;
  # comment those source() calls in a temporary test copy.
  test_lines <- readLines(target$tests, warn = FALSE)
  for (src in target$sources) {
    pat <- sprintf("source\\s*\\(.*%s.*\\)", escape_regex(basename(src)))
    test_lines <- test_lines[!grepl(pat, test_lines)]
  }
  temp_test <- tempfile(fileext = ".R")
  on.exit(unlink(temp_test), add = TRUE)
  writeLines(test_lines, temp_test)

  coverage <- tryCatch(
    covr::file_coverage(
      source_files = target$sources,
      test_files = temp_test
    ),
    error = function(e) {
      cat(sprintf("FAILED: covr error for %s: %s\n",
                  paste(target$sources, collapse = ", "),
                  conditionMessage(e)), file = stderr())
      NULL
    }
  )
  if (is.null(coverage)) {
    failed <- TRUE
    next
  }
  pct <- covr::percent_coverage(coverage)
  cat(sprintf("R coverage %s: %.1f%% (threshold %.0f%%)\n",
              paste(target$sources, collapse = " + "), pct, target$threshold))
  if (!is.finite(pct) || pct < target$threshold) {
    cat(sprintf("FAILED: %s coverage %.1f%% below ratcheted threshold %.0f%%\n",
                paste(target$sources, collapse = " + "), pct,
                target$threshold), file = stderr())
    failed <- TRUE
  }
}

if (failed) {
  quit(status = 1L, save = "no")
}
cat("OK: R coverage thresholds passed\n")
