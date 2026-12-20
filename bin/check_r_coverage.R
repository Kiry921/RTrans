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
  list(source = "workflow/scripts/cross_model.R",
       tests = "tests/test_cross_model.R", threshold = 20),
  list(source = "workflow/scripts/annotation_coverage.R",
       tests = "tests/test_annotation_coverage.R", threshold = 20)
)

failed <- FALSE
for (target in targets) {
  if (!file.exists(target$source) || !file.exists(target$tests)) {
    cat(sprintf("FAILED: missing %s or %s\n", target$source, target$tests), file = stderr())
    failed <- TRUE
    next
  }
  coverage <- tryCatch(
    covr::file_coverage(
      source_files = target$source,
      test_files = target$tests
    ),
    error = function(e) {
      cat(sprintf("FAILED: covr error for %s: %s\n", target$source, conditionMessage(e)),
          file = stderr())
      NULL
    }
  )
  if (is.null(coverage)) {
    failed <- TRUE
    next
  }
  pct <- covr::percent_coverage(coverage)
  cat(sprintf("R coverage %s: %.1f%% (threshold %.0f%%)\n",
              target$source, pct, target$threshold))
  if (!is.finite(pct) || pct < target$threshold) {
    cat(sprintf("FAILED: %s coverage %.1f%% below ratcheted threshold %.0f%%\n",
                target$source, pct, target$threshold), file = stderr())
    failed <- TRUE
  }
}

if (failed) {
  quit(status = 1L, save = "no")
}
cat("OK: R coverage thresholds passed\n")
