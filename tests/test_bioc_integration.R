#!/usr/bin/env Rscript
# Bioconductor integration and numerical regression tests (issue #8).
#
# Runs the real statistical stack on the small committed fixture in
# tests/fixtures/bioc/: DESeq2 + apeglm, limma-voom, limma-trend, WGCNA and
# Quarto model/summary report rendering.  Checks contrast direction, method
# labels, skipped steps, clean/repeated runs, missing artifacts, legacy CPM
# parity and numerical tolerances against tests/reference/bioc/baseline.json.
#
# Requires workflow/envs/rtrans-bioc-ci.yaml (or equivalent) with DESeq2,
# apeglm, limma, edgeR, WGCNA, Quarto and the CRAN helper packages.
#
# Usage:
#   Rscript tests/test_bioc_integration.R [--artifacts-dir DIR] [--update-baselines]
#   Rscript tests/bioc/update_baselines.R
#
# Diagnostics (logs, results, observed_metrics.json, failure_diagnostics.txt)
# are written under --artifacts-dir or $RTRANS_BIOC_ARTIFACT_DIR (or a temp dir)
# and archived by CI on every run, including failures.

parse_test_args <- function(argv) {
  out <- list(update_baselines = FALSE, artifacts_dir = NULL, root = NULL)
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (identical(a, "--update-baselines")) {
      out$update_baselines <- TRUE
      i <- i + 1L
    } else if (identical(a, "--artifacts-dir") && i < length(argv)) {
      out$artifacts_dir <- argv[[i + 1L]]
      i <- i + 2L
    } else if (grepl("^--artifacts-dir=", a)) {
      out$artifacts_dir <- sub("^--artifacts-dir=", "", a)
      i <- i + 1L
    } else if (identical(a, "--root") && i < length(argv)) {
      out$root <- argv[[i + 1L]]
      i <- i + 2L
    } else if (grepl("^--root=", a)) {
      out$root <- sub("^--root=", "", a)
      i <- i + 1L
    } else {
      stop("Unknown argument: ", a)
    }
  }
  out
}

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_bioc_integration.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
test_args <- parse_test_args(commandArgs(trailingOnly = TRUE))
if (!is.null(test_args$root)) root <- normalizePath(test_args$root, winslash = "/", mustWork = TRUE)

rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
script_modern <- file.path(root, "workflow", "scripts", "step_modern_de.R")
script_wgcna <- file.path(root, "workflow", "scripts", "step_wgcna.R")
script_check_results <- file.path(root, "bin", "check_results.py")
script_write_params <- file.path(root, "tests", "bioc", "write_report_params.py")
baseline_path <- file.path(root, "tests", "reference", "bioc", "baseline.json")
fixture_dir <- file.path(root, "tests", "fixtures", "bioc")
samples_file <- file.path(fixture_dir, "samples.tsv")
counts_table <- file.path(fixture_dir, "counts.tsv")
wgcna_groups <- file.path(fixture_dir, "wgcna_groups.tsv")
legacy_cpm_fixture <- file.path(fixture_dir, "legacy", "CPMs.tsv")

artifacts_dir <- test_args$artifacts_dir
if (is.null(artifacts_dir) || !nzchar(artifacts_dir)) {
  artifacts_dir <- Sys.getenv("RTRANS_BIOC_ARTIFACT_DIR", unset = "")
}
if (!nzchar(artifacts_dir)) artifacts_dir <- tempfile("rtrans_bioc_artifacts_")
dir.create(artifacts_dir, recursive = TRUE, showWarnings = FALSE)
artifacts_dir <- normalizePath(artifacts_dir, winslash = "/", mustWork = TRUE)
work <- file.path(artifacts_dir, "work")
if (dir.exists(work)) unlink(work, recursive = TRUE, force = TRUE)
dir.create(work, recursive = TRUE, showWarnings = FALSE)
# Isolate the shared validated-counts cache from the repository tree.
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)
logs_dir <- file.path(work, "logs")
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)
reports_out <- file.path(artifacts_dir, "reports")
dir.create(reports_out, recursive = TRUE, showWarnings = FALSE)

observed_metrics <- list()
update_baselines <- isTRUE(test_args$update_baselines)

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

assert_close <- function(actual, expected, tol, label) {
  if (length(actual) != 1L || is.na(actual) || !is.finite(actual)) {
    stop("ASSERTION FAILED: ", label, " is not a finite scalar: ", paste(actual, collapse = ", "), call. = FALSE)
  }
  if (abs(actual - expected) > tol) {
    stop(sprintf("ASSERTION FAILED: %s: observed %.6f, expected %.6f, abs diff %.6f > tol %.6f",
                 label, actual, expected, abs(actual - expected), tol), call. = FALSE)
  }
}

as_chr <- function(x) {
  if (is.null(x)) return(character())
  as.character(unlist(x, use.names = FALSE))
}

is_null_or_na <- function(x) {
  if (is.null(x) || !length(x)) return(TRUE)
  is.atomic(x) && length(x) == 1L && is.na(x)
}

read_manifest <- function(path) {
  if (!file.exists(path)) stop("Manifest not found: ", path)
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

read_tsv <- function(path) {
  if (!file.exists(path)) stop("TSV not found: ", path)
  data.table::fread(path, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
}

spec_b64 <- function(spec) {
  js <- jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(js)))
}

profile_b64 <- function(profile) {
  js <- jsonlite::toJSON(profile, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(js)))
}

python_cmd <- function() {
  cand <- Sys.which(c("python3", "python"))
  cand <- cand[nzchar(cand)]
  if (!length(cand)) stop("Python interpreter not found for report params/check_results")
  unname(cand[1])
}

run_rscript <- function(args, log_file, label) {
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) {
    paste(readLines(log_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  } else ""
  list(status = status, log = log_text, log_file = log_file, label = label)
}

run_python <- function(args, log_file, label) {
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(python_cmd(), qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) {
    paste(readLines(log_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  } else ""
  list(status = status, log = log_text, log_file = log_file, label = label)
}

run_modern <- function(name, results_dir, model, slug, features, model_spec,
                       species = "arabidopsis", counts = counts_table,
                       organism_profile = NULL, samples = samples_file) {
  args <- c(
    script_modern, "--root", root, "--results-dir", results_dir,
    "--species", species, "--model", model, "--slug", slug,
    "--samples", samples, "--counts-table", counts,
    "--features", features, "--gene-sets", "none",
    "--counts-cache-auto-max-bytes", "0",
    "--model-spec-b64", spec_b64(model_spec)
  )
  if (!is.null(organism_profile)) {
    args <- c(args, "--organism-profile-b64", profile_b64(organism_profile))
  }
  run_rscript(args, file.path(logs_dir, paste0("modern_", name, ".log")), paste0("modern_de:", name))
}

run_wgcna <- function(name, results_dir, species = "arabidopsis",
                      groups = wgcna_groups, max_genes = 80L,
                      min_module_size = 8L, merge_cut = 0.25, hub_n = 3L) {
  args <- c(
    script_wgcna, "--root", root, "--results-dir", results_dir,
    "--species", species, "--groups", groups, "--samples", samples_file,
    "--counts-table", counts_table, "--counts-suffix", ".txt",
    "--merge-separator", ",", "--fractional-policy", "reject",
    "--counts-cache-auto-max-bytes", "0",
    "--max-genes", as.character(max_genes),
    "--min-module-size", as.character(min_module_size),
    "--merge-cut", as.character(merge_cut),
    "--hub-n", as.character(hub_n), "--threads", "1"
  )
  run_rscript(args, file.path(logs_dir, paste0("wgcna_", name, ".log")), paste0("wgcna:", name))
}

assert_manifest_files <- function(manifest_path, manifest, label) {
  base_dir <- dirname(manifest_path)
  listed <- as_chr(manifest$files)
  assert_true(length(listed) > 0L, paste(label, "manifest lists no files"))
  sizes <- manifest$file_sizes
  for (rel in listed) {
    fp <- file.path(base_dir, rel)
    assert_true(file.exists(fp) && !dir.exists(fp),
                sprintf("%s: manifest file missing on disk: %s", label, rel))
    if (!is.null(sizes) && is.list(sizes) && !is.null(sizes[[rel]])) {
      actual <- file.info(fp)$size
      expected <- as.numeric(sizes[[rel]])
      assert_true(is.finite(actual) && abs(actual - expected) < 1e-6,
                  sprintf("%s: manifest size mismatch for %s (disk=%s, manifest=%s)",
                          label, rel, actual, expected))
    }
  }
}

compare_tsv <- function(path_a, path_b, tol, label) {
  a <- read_tsv(path_a)
  b <- read_tsv(path_b)
  assert_true(identical(dim(a), dim(b)),
              sprintf("%s: dimensions differ (%s vs %s)", label,
                      paste(dim(a), collapse = "x"), paste(dim(b), collapse = "x")))
  assert_true(identical(names(a), names(b)), sprintf("%s: column names differ", label))
  for (cn in names(a)) {
    va <- a[[cn]]
    vb <- b[[cn]]
    if (is.numeric(va) && is.numeric(vb)) {
      na_a <- is.na(va)
      na_b <- is.na(vb)
      assert_true(identical(na_a, na_b), sprintf("%s: NA mask differs in column %s", label, cn))
      ok <- !na_a
      if (any(ok)) {
        d <- abs(va[ok] - vb[ok])
        assert_true(all(is.finite(d)), sprintf("%s: non-finite difference in column %s", label, cn))
        mx <- max(d)
        if (mx > tol) {
          stop(sprintf("ASSERTION FAILED: %s: column %s max abs diff %.6g > tol %.6g",
                       label, cn, mx, tol), call. = FALSE)
        }
      }
    } else {
      assert_true(identical(as.character(va), as.character(vb)),
                  sprintf("%s: non-numeric column %s differs", label, cn))
    }
  }
  invisible(TRUE)
}

snapshot_tsvs <- function(dir, out_dir, pattern = "\\.tsv$") {
  if (dir.exists(out_dir)) unlink(out_dir, recursive = TRUE, force = TRUE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  rel_files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = FALSE)
  for (rel in rel_files) {
    src <- file.path(dir, rel)
    if (dir.exists(src)) next
    dst <- file.path(out_dir, rel)
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    file.copy(src, dst, overwrite = TRUE)
  }
  file.path(out_dir, rel_files)
}

check_effect <- function(df, lfc_col, padj_col, label,
                         up_sign = 1, down_sign = -1,
                         min_sig_up = 0, min_sig_down = 0) {
  genes <- as.character(df$gene_id)
  up_vals <- df[[lfc_col]][match(up_genes, genes)]
  down_vals <- df[[lfc_col]][match(down_genes, genes)]
  assert_true(all(!is.na(up_vals)) && length(up_vals) == length(up_genes),
              paste(label, ": missing up genes in DE table"))
  assert_true(all(!is.na(down_vals)) && length(down_vals) == length(down_genes),
              paste(label, ": missing down genes in DE table"))
  up_frac <- mean(if (up_sign > 0) up_vals > 0 else up_vals < 0)
  down_frac <- mean(if (down_sign > 0) down_vals > 0 else down_vals < 0)
  min_frac <- thresholds$min_direction_fraction
  assert_true(up_frac >= min_frac,
              sprintf("%s: up-gene direction fraction %.2f < %.2f", label, up_frac, min_frac))
  assert_true(down_frac >= min_frac,
              sprintf("%s: down-gene direction fraction %.2f < %.2f", label, down_frac, min_frac))
  up_med <- stats::median(up_vals)
  down_med <- stats::median(down_vals)
  assert_true(up_med * up_sign > 0,
              sprintf("%s: median up-gene effect %.4f has wrong direction", label, up_med))
  assert_true(down_med * down_sign > 0,
              sprintf("%s: median down-gene effect %.4f has wrong direction", label, down_med))
  if (!is.null(padj_col) && !is.na(padj_col) && padj_col %in% names(df)) {
    padj_up <- df[[padj_col]][match(up_genes, genes)]
    padj_down <- df[[padj_col]][match(down_genes, genes)]
    sig_up <- sum(!is.na(padj_up) & padj_up < 0.05)
    sig_down <- sum(!is.na(padj_down) & padj_down < 0.05)
    if (min_sig_up > 0) {
      assert_true(sig_up >= min_sig_up,
                  sprintf("%s: %d significant up genes < required %d", label, sig_up, min_sig_up))
    }
    if (min_sig_down > 0) {
      assert_true(sig_down >= min_sig_down,
                  sprintf("%s: %d significant down genes < required %d", label, sig_down, min_sig_down))
    }
  }
  list(up_median = up_med, down_median = down_med,
       up_fraction = up_frac, down_fraction = down_frac)
}

record_expected <- function(name, observed) {
  observed_metrics[[name]] <<- unname(as.numeric(observed)[1])
  if (!update_baselines) {
    expected <- as.numeric(baseline$expected[[name]])
    tol <- as.numeric(baseline$tolerances$log2fc_abs)
    assert_close(observed_metrics[[name]], expected, tol,
                 paste("baseline metric", name))
  }
  invisible(observed_metrics[[name]])
}

render_quarto <- function(qmd_src, params_file, out_html, workdir, log_file, label) {
  q <- Sys.which("quarto")
  if (!nzchar(q)) {
    stop("quarto executable not found; run in workflow/envs/rtrans-bioc-ci.yaml", call. = FALSE)
  }
  if (dir.exists(workdir)) unlink(workdir, recursive = TRUE, force = TRUE)
  dir.create(workdir, recursive = TRUE, showWarnings = FALSE)
  qmd_name <- basename(qmd_src)
  file.copy(qmd_src, file.path(workdir, qmd_name), overwrite = TRUE)
  params_abs <- normalizePath(params_file, winslash = "/", mustWork = TRUE)
  out_name <- basename(out_html)
  share <- normalizePath(file.path(dirname(q), "..", "share", "quarto"), winslash = "/", mustWork = FALSE)
  if (dir.exists(share)) Sys.setenv(QUARTO_SHARE_PATH = share)
  qargs <- c("render", qmd_name, "-P", paste0("params_file:", params_abs), "--output", out_name)
  qargs <- vapply(qargs, shQuote, character(1))
  old <- setwd(workdir)
  on.exit(setwd(old), add = TRUE)
  status <- system2(q, qargs, stdout = log_file, stderr = log_file)
  if (!identical(as.integer(status), 0L)) {
    log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
    stop(sprintf("Quarto render failed for %s (status %s): %s", label, status, log_text), call. = FALSE)
  }
  produced <- file.path(workdir, out_name)
  assert_true(file.exists(produced) && file.info(produced)$size > 0,
              paste(label, "Quarto output missing or empty"))
  dir.create(dirname(out_html), recursive = TRUE, showWarnings = FALSE)
  file.copy(produced, out_html, overwrite = TRUE)
  list(html = out_html, status = status)
}

html_contains <- function(path, needle, label) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  text <- paste(lines, collapse = "\n")
  assert_true(grepl(needle, text, fixed = TRUE),
              sprintf("%s HTML must contain %s", label, sQuote(needle)))
}

write_failure_diagnostics <- function(err) {
  diag_file <- file.path(artifacts_dir, "failure_diagnostics.txt")
  lines <- c(
    paste("Bioconductor integration test FAILED:", conditionMessage(err)),
    paste("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Root:", root),
    paste("Artifacts dir:", artifacts_dir),
    paste("Baseline:", baseline_path),
    ""
  )
  if (length(observed_metrics)) {
    lines <- c(lines, "Observed metrics vs baseline:")
    for (nm in names(observed_metrics)) {
      obs <- as.numeric(observed_metrics[[nm]])[1]
      expv <- tryCatch(as.numeric(baseline$expected[[nm]])[1], error = function(e) NA_real_)
      if (is.finite(expv)) {
        lines <- c(lines, sprintf("  %s: observed=%.6f expected=%.6f diff=%.6f",
                                  nm, obs, expv, obs - expv))
      } else {
        lines <- c(lines, sprintf("  %s: observed=%.6f (no baseline key)", nm, obs))
      }
    }
    lines <- c(lines, "", "Observed metrics JSON:",
               jsonlite::toJSON(observed_metrics, auto_unbox = TRUE, pretty = TRUE))
  }
  work_files <- if (dir.exists(work)) list.files(work, recursive = TRUE) else character()
  lines <- c(lines, "", sprintf("Work files (%d):", length(work_files)),
             utils::head(work_files, 400))
  writeLines(lines, diag_file, useBytes = TRUE)
  invisible(diag_file)
}

missing_packages <- c("DESeq2", "apeglm", "limma", "edgeR", "WGCNA",
                      "data.table", "ggplot2", "ggrepel", "jsonlite",
                      "yaml", "base64enc", "knitr", "rmarkdown")
present <- vapply(missing_packages, function(p) requireNamespace(p, quietly = TRUE), logical(1))
if (!all(present)) {
  stop("Missing R packages for Bioconductor integration tests: ",
       paste(missing_packages[!present], collapse = ", "),
       ". Run in workflow/envs/rtrans-bioc-ci.yaml.")
}

for (f in c(script_modern, script_wgcna, script_check_results, script_write_params,
            baseline_path, samples_file, counts_table, wgcna_groups, legacy_cpm_fixture)) {
  if (!file.exists(f)) stop("Required test input missing: ", f)
}

baseline <- jsonlite::fromJSON(baseline_path, simplifyVector = FALSE)
file.copy(baseline_path, file.path(artifacts_dir, "baseline.json"), overwrite = TRUE)
up_genes <- as_chr(baseline$fixture_design$up_genes)
down_genes <- as_chr(baseline$fixture_design$down_genes)
thresholds <- baseline$thresholds
slug <- "bioc_model"
model_name <- "Condition"

packages_info <- vapply(missing_packages, function(p) {
  tryCatch(paste(p, as.character(utils::packageVersion(p))),
           error = function(e) paste(p, "ERROR:", conditionMessage(e)))
}, character(1))
writeLines(c(capture.output(sessionInfo()), "", packages_info),
           file.path(artifacts_dir, "session_info.txt"), useBytes = TRUE)

run_suite <- function() {
  forward_spec <- list(
    name = model_name, slug = slug, formula = "~ Condition",
    contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
    reference_levels = list(Condition = "control")
  )
  edger_version <- as.character(utils::packageVersion("edgeR"))
  features_all <- "deseq2,limma_voom,limma_trend,edger_ql,plots"

  # ---- 1. forward DESeq2 + apeglm, limma-voom/trend and edgeR QL -------------
  res_fwd <- file.path(work, "results_forward")
  run <- run_modern("forward", res_fwd, model_name, slug, features_all, forward_spec)
  assert_true(run$status == 0, paste("forward modern_de failed:", run$log))
  modern_dir <- file.path(res_fwd, "models", slug, "modern")
  manifest_path <- file.path(modern_dir, "modern_de.manifest.json")
  assert_true(file.exists(manifest_path), "forward manifest missing")
  m <- read_manifest(manifest_path)
  assert_true(identical(m$step, "modern_de"), "manifest step is modern_de")
  assert_true(identical(m$slug, slug), "manifest slug recorded")
  assert_true(identical(m$contrast$factor, "Condition"), "forward contrast factor recorded")
  assert_true(identical(m$contrast$numerator, "treatment"), "forward contrast numerator recorded")
  assert_true(identical(m$contrast$denominator, "control"), "forward contrast denominator recorded")
  assert_true(identical(m$reference_levels$Condition, "control"), "reference level recorded")
  assert_true(identical(m$limma_effect, baseline$labels$limma_voom_effect),
              "limma effect label has requested contrast direction")
  assert_true(identical(m$deseq2_coefficient, "Condition_treatment_vs_control"),
              "DESeq2 equivalent coefficient recorded")
  sh <- m$deseq2_shrinkage
  assert_true(is.list(sh), "deseq2_shrinkage recorded")
  assert_true(identical(sh$requested, baseline$labels$deseq2_requested), "requested shrinkage recorded")
  assert_true(identical(sh$actual, baseline$labels$deseq2_actual), "actual shrinkage recorded")
  assert_true(isTRUE(sh$applied), "apeglm shrinkage marked applied")
  assert_true(identical(sh$method_label, baseline$labels$deseq2_method_label),
              "DESeq2 method label matches reviewed label")
  assert_true(identical(sh$output_file, "de_deseq2_apeglm.tsv"), "apeglm output file recorded")
  assert_true(identical(m$deseq2_output_file, "de_deseq2_apeglm.tsv"), "deseq2_output_file recorded")
  assert_true(as.numeric(sh$coefficient_sign) == 1, "forward coefficient sign is +1")
  # Issue #74: edgeR/limma versions and normalization API recorded accurately.
  expected_edge_version <- as.character(utils::packageVersion("edgeR"))
  expected_limma_version <- as.character(utils::packageVersion("limma"))
  assert_true(is.list(m$software_versions), "modern_de manifest records software_versions")
  assert_true(identical(as.character(m$software_versions$edgeR$version), expected_edge_version),
              "manifest records installed edgeR version")
  assert_true(identical(as.character(m$software_versions$limma$version), expected_limma_version),
              "manifest records installed limma version")
  norm_info <- m$limma_normalization
  expected_norm_fn <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
    "normLibSizes"
  } else {
    "calcNormFactors"
  }
  assert_true(is.list(norm_info), "manifest records limma/edgeR normalization metadata")
  assert_true(identical(norm_info$method, "TMM"), "normalization method TMM recorded")
  assert_true(identical(norm_info$function_name, expected_norm_fn),
              "normalization function matches installed edgeR API")
  assert_true("edger_ql" %in% as_chr(m$de_methods_run),
              "forward manifest de_methods_run includes edger_ql")
  assert_true(identical(as.character(m$edger_ql_version), edger_version),
              "forward manifest records installed edgeR version")
  assert_true(identical(as.character(m$edger_ql_output_file), "de_edger_ql.tsv"),
              "forward manifest records edger_ql output file")
  assert_true(identical(as.character(m$edger_ql_effect), baseline$labels$edger_ql_effect),
              "forward edger_ql effect label has requested contrast direction")
  assert_true(identical(as.character(m$edger_ql$method_label), baseline$labels$edger_ql_method_label),
              "edgeR QL method label matches reviewed label")
  assert_true(identical(as.character(m$edger_ql$package), "edgeR"),
              "edgeR package recorded")
  assert_true(identical(as.character(m$edger_ql$package_version), edger_version),
              "edgeR package version recorded")
  assert_true(identical(as.character(m$edger_ql$package_provenance$edgeR), edger_version),
              "edgeR package provenance recorded")
  assert_true(is.list(m$edger_ql$normalization) &&
                identical(as.character(m$edger_ql$normalization$method), "TMM"),
              "edgeR TMM normalization recorded")
  assert_true(identical(as.character(m$edger_ql$normalization$function_name),
                        "edgeR::normLibSizes"),
              "edgeR normLibSizes recorded (edgeR >= 4.10 capability)")
  assert_true(isFALSE(m$edger_ql$normalization$fallback),
              "normLibSizes compatibility fallback not used when exported")
  assert_true(isTRUE(m$edger_ql$robust) && isFALSE(m$edger_ql$legacy),
              "edgeR robust=TRUE legacy=FALSE recorded")
  assert_true(isFALSE(m$edger_ql$fallback), "no edgeR QL fallback recorded")
  assert_true(identical(as.character(m$edger_ql$dispersion$method), "estimateDisp") &&
                isTRUE(m$edger_ql$dispersion$robust),
              "edgeR estimateDisp(robust=TRUE) recorded")
  assert_true(identical(as.character(m$edger_ql$ql_fit$method), "glmQLFit") &&
                isTRUE(m$edger_ql$ql_fit$robust) && isFALSE(m$edger_ql$ql_fit$legacy),
              "edgeR glmQLFit(robust=TRUE, legacy=FALSE) recorded")
  assert_true(identical(as.character(m$edger_ql$test$method), "glmQLFTest") &&
                identical(as.character(m$edger_ql$test$statistic), "F") &&
                identical(as.character(m$edger_ql$test$adjust_method), "BH") &&
                identical(as.character(m$edger_ql$test$sort_by), "none"),
              "edgeR glmQLFTest topTags settings recorded")
  assert_true(identical(as.character(m$edger_ql$effect$mode), "contrast") &&
                identical(as.character(m$edger_ql$effect$label), baseline$labels$edger_ql_effect),
              "edgeR QL effect mode/label recorded")
  assert_true(identical(as.character(m$edger_ql$contrast$factor), "Condition") &&
                identical(as.character(m$edger_ql$contrast$numerator), "treatment") &&
                identical(as.character(m$edger_ql$contrast$denominator), "control"),
              "edgeR QL contrast metadata recorded")
  assert_true(identical(as.character(m$edger_ql$effect$logfc_scale), "log2"),
              "edgeR logFC scale recorded as log2")
  assert_manifest_files(manifest_path, m, "forward modern_de")

  de_d <- read_tsv(file.path(modern_dir, "de_deseq2_apeglm.tsv"))
  de_v <- read_tsv(file.path(modern_dir, "de_limma_voom.tsv"))
  de_t <- read_tsv(file.path(modern_dir, "de_limma_trend.tsv"))
  de_e <- read_tsv(file.path(modern_dir, "de_edger_ql.tsv"))
  assert_true(!file.exists(file.path(modern_dir, "de_deseq2_mle.tsv")),
              "no MLE fallback file when apeglm applied")
  assert_true(nrow(de_d) >= thresholds$wgcna_min_selected_genes, "enough DE genes tested")
  assert_true(all(c("gene_id", "log2FoldChange", "log2FoldChange_MLE", "padj") %in% names(de_d)),
              "DESeq2 output columns")
  assert_true(all(c("gene_id", "logFC", "padj") %in% names(de_v)), "limma-voom output columns")
  assert_true(all(c("gene_id", "logFC", "padj") %in% names(de_t)), "limma-trend output columns")
  assert_true(all(c("gene_id", "logFC", "logCPM", "F", "pvalue", "padj",
                    "symbol", "biotype") %in% names(de_e)),
              "edgeR QL output contract columns")
  assert_true(nrow(de_e) == nrow(de_d), "edgeR QL tests the same gene universe")
  assert_true(!any(is.na(de_e$padj) & !is.na(de_e$pvalue)),
              "edgeR QL padj derived from pvalue (BH)")
  assert_true(any(abs(de_d$log2FoldChange - de_d$log2FoldChange_MLE) > 1e-8, na.rm = TRUE),
              "apeglm actually changed at least some DESeq2 log2FC values")
  for (method in c("deseq2", "limma_voom", "limma_trend", "edger_ql")) {
    assert_true(file.exists(file.path(modern_dir, "plots", paste0("volcano_", method, ".png"))),
                paste(method, "volcano plot produced"))
    assert_true(file.exists(file.path(modern_dir, "plots", paste0("ma_", method, ".png"))),
                paste(method, "MA plot produced"))
  }

  chk_d <- check_effect(de_d, "log2FoldChange", "padj", "DESeq2 forward", 1, -1,
                        thresholds$deseq2_min_sig_up, thresholds$deseq2_min_sig_down)
  record_expected("deseq2_forward_median_up_log2fc", chk_d$up_median)
  record_expected("deseq2_forward_median_down_log2fc", chk_d$down_median)
  chk_v <- check_effect(de_v, "logFC", "padj", "limma-voom forward", 1, -1,
                        thresholds$limma_voom_min_sig_up, thresholds$limma_voom_min_sig_down)
  record_expected("limma_voom_median_up_logfc", chk_v$up_median)
  record_expected("limma_voom_median_down_logfc", chk_v$down_median)
  chk_t <- check_effect(de_t, "logFC", "padj", "limma-trend forward", 1, -1,
                        thresholds$limma_trend_min_sig_up, thresholds$limma_trend_min_sig_down)
  record_expected("limma_trend_median_up_logfc", chk_t$up_median)
  record_expected("limma_trend_median_down_logfc", chk_t$down_median)
  chk_e <- check_effect(de_e, "logFC", "padj", "edgeR QL forward", 1, -1,
                        thresholds$edger_ql_min_sig_up, thresholds$edger_ql_min_sig_down)
  record_expected("edger_ql_median_up_logfc", chk_e$up_median)
  record_expected("edger_ql_median_down_logfc", chk_e$down_median)
  cross_tol <- as.numeric(baseline$tolerances$cross_method_abs)
  assert_true(abs(chk_d$up_median - chk_v$up_median) <= cross_tol,
              "DESeq2 vs limma-voom up median within cross-method tolerance")
  assert_true(abs(chk_v$up_median - chk_t$up_median) <= cross_tol,
              "limma-voom vs limma-trend up median within cross-method tolerance")
  assert_true(abs(chk_v$up_median - chk_e$up_median) <= cross_tol,
              "limma-voom vs edgeR QL up median within cross-method tolerance")
  assert_true(abs(chk_d$down_median - chk_e$down_median) <= cross_tol,
              "DESeq2 vs edgeR QL down median within cross-method tolerance")

  # ---- 2. reversed contrast direction ---------------------------------------
  res_rev <- file.path(work, "results_reverse")
  reverse_spec <- list(
    name = model_name, slug = slug, formula = "~ Condition",
    contrast = list(factor = "Condition", numerator = "control", denominator = "treatment"),
    reference_levels = list(Condition = "control")
  )
  run <- run_modern("reverse", res_rev, model_name, slug, "deseq2,limma_voom,edger_ql", reverse_spec)
  assert_true(run$status == 0, paste("reverse modern_de failed:", run$log))
  modern_rev <- file.path(res_rev, "models", slug, "modern")
  manifest_rev_path <- file.path(modern_rev, "modern_de.manifest.json")
  m_rev <- read_manifest(manifest_rev_path)
  assert_true(identical(m_rev$contrast$numerator, "control"), "reverse contrast numerator recorded")
  assert_true(identical(m_rev$contrast$denominator, "treatment"), "reverse contrast denominator recorded")
  assert_true(identical(m_rev$limma_effect, baseline$labels$reverse_limma_effect),
              "reverse limma effect label recorded")
  assert_true(identical(as.character(m_rev$edger_ql_effect),
                        baseline$labels$reverse_edger_ql_effect),
              "reverse edgeR QL effect label recorded")
  assert_true(identical(as.character(m_rev$edger_ql$effect$mode), "contrast") &&
                identical(as.character(m_rev$edger_ql$contrast$numerator), "control") &&
                identical(as.character(m_rev$edger_ql$contrast$denominator), "treatment"),
              "reverse edgeR QL contrast metadata recorded")
  assert_true(is.list(m_rev$deseq2_shrinkage) && isTRUE(m_rev$deseq2_shrinkage$applied),
              "reverse apeglm applied")
  assert_true(as.numeric(m_rev$deseq2_shrinkage$coefficient_sign) == -1,
              "reverse contrast uses -1 coefficient sign")
  assert_true(identical(m_rev$deseq2_shrinkage$method_label, baseline$labels$deseq2_method_label),
              "reverse method label remains DESeq2 + apeglm")
  assert_true(identical(m_rev$deseq2_shrinkage$coefficient_used, "Condition_treatment_vs_control"),
              "reverse uses named coefficient with flipped sign")
  assert_manifest_files(manifest_rev_path, m_rev, "reverse modern_de")
  assert_true(!file.exists(file.path(modern_rev, "de_limma_trend.tsv")),
              "unrequested limma_trend output absent in reverse/skipped run")
  de_rev_d <- read_tsv(file.path(modern_rev, "de_deseq2_apeglm.tsv"))
  de_rev_v <- read_tsv(file.path(modern_rev, "de_limma_voom.tsv"))
  de_rev_e <- read_tsv(file.path(modern_rev, "de_edger_ql.tsv"))
  chk_rd <- check_effect(de_rev_d, "log2FoldChange", "padj", "DESeq2 reverse", -1, 1,
                         thresholds$deseq2_min_sig_up, thresholds$deseq2_min_sig_down)
  record_expected("deseq2_reverse_median_up_log2fc", chk_rd$up_median)
  record_expected("deseq2_reverse_median_down_log2fc", chk_rd$down_median)
  chk_rv <- check_effect(de_rev_v, "logFC", "padj", "limma-voom reverse", -1, 1,
                         thresholds$limma_voom_min_sig_up, thresholds$limma_voom_min_sig_down)
  chk_re <- check_effect(de_rev_e, "logFC", "padj", "edgeR QL reverse", -1, 1,
                         thresholds$edger_ql_min_sig_up, thresholds$edger_ql_min_sig_down)
  record_expected("edger_ql_reverse_median_up_logfc", chk_re$up_median)
  record_expected("edger_ql_reverse_median_down_logfc", chk_re$down_median)
  assert_true(sign(chk_rd$up_median) == -sign(chk_d$up_median) &&
                sign(chk_rd$down_median) == -sign(chk_d$down_median),
              "reverse contrast flips DESeq2 effect direction")
  assert_true(sign(chk_rv$up_median) == -sign(chk_v$up_median) &&
                sign(chk_rv$down_median) == -sign(chk_v$down_median),
              "reverse contrast flips limma-voom effect direction")
  assert_true(sign(chk_re$up_median) == -sign(chk_e$up_median) &&
                sign(chk_re$down_median) == -sign(chk_e$down_median),
              "reverse contrast flips edgeR QL effect direction")
  assert_true(max(abs(de_rev_e$logFC + de_e$logFC[match(de_rev_e$gene_id, de_e$gene_id)]),
                  na.rm = TRUE) <= as.numeric(baseline$tolerances$repeated_run_abs),
              "reverse edgeR QL table logFC equals -forward logFC per gene")

  # ---- 2b. edger_ql explicit coefficient mapping (no other DE method) -------
  coef_spec <- list(
    name = model_name, slug = slug, formula = "~ Condition",
    coefficient = "Conditiontreatment",
    reference_levels = list(Condition = "control")
  )
  res_coef <- file.path(work, "results_edger_coef")
  run <- run_modern("edger_coef", res_coef, model_name, slug, "edger_ql,plots",
                    coef_spec)
  assert_true(run$status == 0, paste("edgeR QL coefficient run failed:", run$log))
  modern_coef <- file.path(res_coef, "models", slug, "modern")
  manifest_coef_path <- file.path(modern_coef, "modern_de.manifest.json")
  m_coef <- read_manifest(manifest_coef_path)
  assert_true(identical(as_chr(m_coef$de_methods_run), "edger_ql"),
              "edgeR-only run records only edger_ql in de_methods_run")
  assert_true(identical(as.character(m_coef$edger_ql$effect$mode), "coefficient"),
              "explicit coefficient effect mode recorded")
  assert_true(identical(as.character(m_coef$edger_ql$coefficient), "Conditiontreatment") &&
                identical(as.character(m_coef$edger_ql_effect), "Conditiontreatment") &&
                identical(as.character(m_coef$edger_ql_coefficient), "Conditiontreatment"),
              "explicit coefficient mapped and recorded for edgeR QL")
  assert_true(identical(as.character(m_coef$edger_ql_output_file), "de_edger_ql.tsv"),
              "edgeR-only output file recorded")
  assert_true(isFALSE(m_coef$edger_ql$fallback) &&
                length(as_chr(m_coef$de_methods_run)) == 1L,
              "edgeR-only run uses no fallback to DESeq2/limma")
  assert_manifest_files(manifest_coef_path, m_coef, "edgeR coefficient modern_de")
  for (absent in c("de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv",
                   "de_limma_voom.tsv", "de_limma_trend.tsv")) {
    assert_true(!file.exists(file.path(modern_coef, absent)),
                paste("unrequested DE output absent in edgeR-only run:", absent))
  }
  assert_true(file.exists(file.path(modern_coef, "plots", "volcano_edger_ql.png")),
              "edgeR QL volcano plot produced without other DE methods")
  assert_true(!file.exists(file.path(modern_coef, "plots", "volcano_deseq2.png")),
              "no DESeq2 plot in edgeR-only run")
  de_coef_e <- read_tsv(file.path(modern_coef, "de_edger_ql.tsv"))
  chk_coef <- check_effect(de_coef_e, "logFC", "padj", "edgeR QL coefficient", 1, -1,
                           thresholds$edger_ql_min_sig_up, thresholds$edger_ql_min_sig_down)
  assert_true(abs(chk_coef$up_median - chk_e$up_median) <=
                as.numeric(baseline$tolerances$repeated_run_abs),
              "explicit coefficient and forward contrast agree numerically")

  # ---- 2c. edger_ql interaction design with explicit interaction coefficient -
  groups <- read_tsv(wgcna_groups)
  samples_inter <- read_tsv(samples_file)
  g_idx <- match(samples_inter[["Sample names"]], groups[["Sample names"]])
  assert_true(all(!is.na(g_idx)), "WGCNA groups cover fixture samples for interaction design")
  samples_inter$Batch <- as.character(groups$Batch[g_idx])
  samples_inter_path <- file.path(work, "samples_interaction.tsv")
  data.table::fwrite(samples_inter, samples_inter_path, sep = "\t")
  inter_spec <- list(
    name = "Condition * Batch", slug = slug, formula = "~ Condition * Batch",
    coefficient = "Conditiontreatment:Batch1",
    reference_levels = list(Condition = "control", Batch = "0")
  )
  res_inter <- file.path(work, "results_edger_interaction")
  run <- run_modern("edger_interaction", res_inter, "Condition * Batch", slug,
                    "edger_ql,plots", inter_spec, samples = samples_inter_path)
  assert_true(run$status == 0, paste("edgeR QL interaction run failed:", run$log))
  modern_inter <- file.path(res_inter, "models", slug, "modern")
  manifest_inter_path <- file.path(modern_inter, "modern_de.manifest.json")
  m_inter <- read_manifest(manifest_inter_path)
  assert_true(identical(as.character(m_inter$edger_ql$effect$mode), "coefficient") &&
                identical(as.character(m_inter$edger_ql$coefficient),
                          "Conditiontreatment:Batch1") &&
                identical(as.character(m_inter$edger_ql_effect),
                          "Conditiontreatment:Batch1"),
              "interaction coefficient mapped and recorded for edgeR QL")
  assert_true("Conditiontreatment:Batch1" %in% as_chr(m_inter$design_columns),
              "interaction design column present in manifest")
  assert_manifest_files(manifest_inter_path, m_inter, "edgeR interaction modern_de")
  de_inter_e <- read_tsv(file.path(modern_inter, "de_edger_ql.tsv"))
  assert_true(nrow(de_inter_e) == 80L &&
                all(c("gene_id", "logFC", "logCPM", "F", "pvalue", "padj") %in%
                      names(de_inter_e)),
              "interaction edgeR QL table has contract columns and full gene universe")
  assert_true(any(is.finite(de_inter_e$logFC)) &&
                sum(is.finite(de_inter_e$pvalue)) >= 60L,
              "interaction edgeR QL test returned finite statistics")
  assert_true(file.exists(file.path(modern_inter, "plots", "volcano_edger_ql.png")),
              "interaction edgeR QL volcano plot produced")

  res_ambig <- file.path(work, "results_edger_ambiguous")
  ambig_spec <- list(name = "Condition + Batch", slug = slug,
                     formula = "~ Condition + Batch")
  run <- run_modern("edger_ambiguous", res_ambig, "Condition + Batch", slug,
                    "edger_ql", ambig_spec, samples = samples_inter_path)
  assert_true(run$status != 0, "ambiguous multi-coefficient model must fail for edger_ql")
  assert_true(grepl("ambiguous", run$log, fixed = TRUE),
              "ambiguous multi-coefficient edger_ql error is explicit")
  assert_true(!file.exists(file.path(res_ambig, "models", slug, "modern",
                                     "modern_de.manifest.json")),
              "failed ambiguous edger_ql run writes no manifest")

  # ---- 2d. no-signal fixture: edgeR QL produces no spurious strong signal ----
  fixture_counts <- read_tsv(counts_table)
  fixture_samples <- setdiff(names(fixture_counts), "gene_id")
  fixture_genes <- as.character(fixture_counts$gene_id)
  base_means <- rowMeans(as.matrix(fixture_counts[, fixture_samples, drop = FALSE]))
  set.seed(20261230)
  null_mat <- matrix(
    stats::rnbinom(length(fixture_genes) * length(fixture_samples),
                   size = 20, mu = rep(base_means, times = length(fixture_samples))),
    nrow = length(fixture_genes),
    dimnames = list(fixture_genes, fixture_samples)
  )
  null_counts_path <- file.path(work, "null_counts.tsv")
  data.table::fwrite(
    data.frame(gene_id = fixture_genes, null_mat, check.names = FALSE),
    null_counts_path, sep = "\t"
  )
  res_null <- file.path(work, "results_edger_null")
  run <- run_modern("edger_null", res_null, model_name, slug, "edger_ql,plots",
                    forward_spec, counts = null_counts_path)
  assert_true(run$status == 0, paste("edgeR QL no-signal run failed:", run$log))
  modern_null <- file.path(res_null, "models", slug, "modern")
  manifest_null_path <- file.path(modern_null, "modern_de.manifest.json")
  m_null <- read_manifest(manifest_null_path)
  assert_true(identical(as.character(m_null$edger_ql$effect$mode), "contrast") &&
                isFALSE(m_null$edger_ql$fallback),
              "no-signal run records contrast effect and no fallback")
  assert_manifest_files(manifest_null_path, m_null, "no-signal modern_de")
  de_null_e <- read_tsv(file.path(modern_null, "de_edger_ql.tsv"))
  assert_true(nrow(de_null_e) == 80L, "no-signal run tests the full gene universe")
  n_null_sig <- sum(!is.na(de_null_e$padj) & de_null_e$padj < 0.05)
  assert_true(n_null_sig <= thresholds$edger_ql_null_max_sig,
              sprintf("no-signal run has %d genes with padj < 0.05 (max %s)",
                      n_null_sig, thresholds$edger_ql_null_max_sig))
  null_med <- stats::median(de_null_e$logFC, na.rm = TRUE)
  assert_true(abs(null_med) <= thresholds$edger_ql_null_max_abs_median_logfc,
              sprintf("no-signal median logFC %.4f exceeds reviewed |max| %.4f",
                      null_med, thresholds$edger_ql_null_max_abs_median_logfc))

  # ---- 3. clean + repeated run, stale cleanup, subset (skipped) steps --------
  snapshot_dir <- file.path(work, "snapshot_forward")
  snapshot_tsvs(modern_dir, snapshot_dir)
  writeLines("stale", file.path(modern_dir, "stale_from_previous_run.tsv"))
  stale_plot <- file.path(modern_dir, "plots", "stale_from_previous_run.png")
  file.create(stale_plot)
  run <- run_modern("forward_repeat", res_fwd, model_name, slug, features_all, forward_spec)
  assert_true(run$status == 0, paste("forward repeated run failed:", run$log))
  assert_true(!file.exists(file.path(modern_dir, "stale_from_previous_run.tsv")),
              "stale root output removed on repeated run")
  assert_true(!file.exists(stale_plot), "stale plot removed on repeated run")
  m_rep <- read_manifest(manifest_path)
  assert_manifest_files(manifest_path, m_rep, "forward repeated modern_de")
  snap_files <- list.files(snapshot_dir, pattern = "\\.tsv$", recursive = TRUE, full.names = FALSE)
  assert_true(length(snap_files) >= 3L, "snapshot captured modern_de TSVs")
  for (rel in snap_files) {
    compare_tsv(file.path(snapshot_dir, rel), file.path(modern_dir, rel),
                as.numeric(baseline$tolerances$repeated_run_abs),
                paste("repeated run", rel))
  }
  check_log <- file.path(logs_dir, "check_results_forward.log")
  chk <- run_python(c(script_check_results, "--results", res_fwd), check_log, "check_results forward")
  assert_true(chk$status == 0, paste("check_results failed on forward results:", chk$log))

  res_skip <- file.path(work, "results_skip")
  run <- run_modern("skip_full", res_skip, model_name, slug, features_all, forward_spec)
  assert_true(run$status == 0, paste("skip_full run failed:", run$log))
  run <- run_modern("skip_limma_only", res_skip, model_name, slug, "limma_voom", forward_spec)
  assert_true(run$status == 0, paste("limma-only run failed:", run$log))
  skip_dir <- file.path(res_skip, "models", slug, "modern")
  skip_manifest_path <- file.path(skip_dir, "modern_de.manifest.json")
  m_skip <- read_manifest(skip_manifest_path)
  assert_true(identical(as_chr(m_skip$features), "limma_voom"),
              "manifest records only requested features in subset run")
  assert_true(is_null_or_na(m_skip$deseq2_shrinkage),
              "deseq2_shrinkage absent/null when DESeq2 skipped")
  assert_true(is_null_or_na(m_skip$deseq2_output_file),
              "deseq2_output_file null when DESeq2 skipped")
  assert_true(!file.exists(file.path(skip_dir, "de_deseq2_apeglm.tsv")),
              "DESeq2 output removed when DESeq2 feature is disabled")
  assert_true(!file.exists(file.path(skip_dir, "de_deseq2_mle.tsv")),
              "DESeq2 MLE output absent when DESeq2 feature is disabled")
  assert_true(!file.exists(file.path(skip_dir, "de_limma_trend.tsv")),
              "limma-trend output absent when feature is disabled")
  assert_true(!file.exists(file.path(skip_dir, "de_edger_ql.tsv")),
              "edgeR QL output absent when feature is disabled")
  assert_true(is_null_or_na(m_skip$edger_ql),
              "edger_ql metadata absent/null when edgeR QL skipped")
  assert_true(is_null_or_na(m_skip$edger_ql_output_file),
              "edger_ql_output_file null when edgeR QL skipped")
  assert_true(!file.exists(file.path(skip_dir, "plots", "volcano_deseq2.png")),
              "stale DESeq2 plot removed in subset run")
  assert_true(!file.exists(file.path(skip_dir, "plots", "volcano_edger_ql.png")),
              "stale edgeR QL plot removed in subset run")
  assert_true(file.exists(file.path(skip_dir, "de_limma_voom.tsv")),
              "requested limma-voom output produced in subset run")
  assert_manifest_files(skip_manifest_path, m_skip, "limma-only modern_de")
  chk <- run_python(c(script_check_results, "--results", res_skip),
                    file.path(logs_dir, "check_results_skip.log"), "check_results skip")
  assert_true(chk$status == 0, paste("check_results failed on subset results:", chk$log))

  # ---- 4. missing inputs / missing artifacts fail explicitly -----------------
  res_missing_input <- file.path(work, "results_missing_input")
  run <- run_modern("missing_input", res_missing_input, model_name, slug, "deseq2",
                    forward_spec, counts = file.path(work, "does_not_exist_counts.tsv"))
  assert_true(run$status != 0, "missing counts table must fail")
  assert_true(grepl("Counts table not found|not found", run$log, ignore.case = TRUE),
              "missing counts table error is explicit")
  assert_true(!file.exists(file.path(res_missing_input, "models", slug, "modern",
                                     "modern_de.manifest.json")),
              "failed missing-input run must not write a manifest")

  res_missing_artifact <- file.path(work, "results_missing_artifact")
  dir.create(res_missing_artifact, recursive = TRUE, showWarnings = FALSE)
  src_files <- list.files(res_fwd, recursive = TRUE, full.names = FALSE)
  for (rel in src_files) {
    src <- file.path(res_fwd, rel)
    if (dir.exists(src)) next
    dst <- file.path(res_missing_artifact, rel)
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    file.copy(src, dst, overwrite = TRUE)
  }
  removed_file <- file.path(res_missing_artifact, "models", slug, "modern", "de_limma_trend.tsv")
  assert_true(file.exists(removed_file), "artifact exists before missing-artifact test")
  unlink(removed_file)
  chk <- run_python(c(script_check_results, "--results", res_missing_artifact),
                    file.path(logs_dir, "check_results_missing_artifact.log"),
                    "check_results missing artifact")
  assert_true(chk$status != 0, "missing artifact must make check_results fail")
  assert_true(grepl("missing", chk$log, ignore.case = TRUE) ||
                grepl("changed size", chk$log, ignore.case = TRUE),
              "missing artifact error/diagnostic is explicit")

  # ---- 5. WGCNA module analysis + deterministic repeated run ----------------
  res_wgcna <- file.path(work, "results_wgcna")
  run <- run_wgcna("wgcna", res_wgcna)
  assert_true(run$status == 0, paste("WGCNA failed:", run$log))
  wgcna_dir <- file.path(res_wgcna, "wgcna")
  wgcna_manifest_path <- file.path(wgcna_dir, "wgcna.manifest.json")
  mw <- read_manifest(wgcna_manifest_path)
  assert_true(identical(mw$step, "wgcna"), "WGCNA manifest step recorded")
  assert_true(is.list(mw$counts_cache) &&
                as.character(mw$counts_cache$status) %in% c("hit", "miss", "fallback", "bypassed"),
              "WGCNA manifest records counts_cache status")
  assert_true(all(c("Condition", "Batch") %in% as_chr(mw$traits)),
              "WGCNA traits include Condition and Batch")
  assert_true(as.integer(mw$n_selected_genes) >= thresholds$wgcna_min_selected_genes,
              "WGCNA selected enough variable genes")
  assert_true(as.integer(mw$n_modules) >= thresholds$wgcna_min_modules &&
                as.integer(mw$n_modules) <= thresholds$wgcna_max_modules,
              sprintf("WGCNA module count %s outside reviewed range [%s, %s]",
                      mw$n_modules, thresholds$wgcna_min_modules, thresholds$wgcna_max_modules))
  assert_true(as.numeric(mw$soft_power) >= thresholds$wgcna_min_soft_power &&
                as.numeric(mw$soft_power) <= thresholds$wgcna_max_soft_power,
              "WGCNA soft power within reviewed range")
  assert_true(length(as_chr(mw$samples)) == 8L, "WGCNA used all 8 samples")
  assert_manifest_files(wgcna_manifest_path, mw, "wgcna")
  corr_tab <- read_tsv(file.path(wgcna_dir, "module_trait_correlations.tsv"))
  assert_true(nrow(corr_tab) >= thresholds$wgcna_min_module_trait_rows,
              "WGCNA module-trait correlations present")
  assert_true(all(c("module", "trait", "cor", "pvalue", "n_genes") %in% names(corr_tab)),
              "WGCNA module-trait table columns")
  assign_tab <- read_tsv(file.path(wgcna_dir, "module_assignments.tsv"))
  assert_true(nrow(assign_tab) == as.integer(mw$n_selected_genes),
              "WGCNA module assignments cover selected genes")
  assert_true(all(c("gene_id", "module", "module_label", "own_kME") %in% names(assign_tab)),
              "WGCNA module assignment columns")
  eig_tab <- read_tsv(file.path(wgcna_dir, "module_eigengenes.tsv"))
  assert_true(nrow(eig_tab) == 8L, "WGCNA eigengenes table has 8 samples")

  wgcna_snapshot <- file.path(work, "snapshot_wgcna")
  snapshot_tsvs(wgcna_dir, wgcna_snapshot)
  writeLines("stale", file.path(wgcna_dir, "stale_from_previous_run.tsv"))
  run <- run_wgcna("wgcna_repeat", res_wgcna)
  assert_true(run$status == 0, paste("WGCNA repeated run failed:", run$log))
  assert_true(!file.exists(file.path(wgcna_dir, "stale_from_previous_run.tsv")),
              "stale WGCNA output removed on repeated run")
  mw_rep <- read_manifest(wgcna_manifest_path)
  assert_true(is.list(mw_rep$counts_cache) &&
                identical(as.character(mw_rep$counts_cache$status), "hit"),
              "WGCNA repeated run hits the shared validated counts cache")
  assert_manifest_files(wgcna_manifest_path, mw_rep, "wgcna repeated")
  for (sf in list.files(wgcna_snapshot, pattern = "\\.tsv$", recursive = TRUE, full.names = FALSE)) {
    compare_tsv(file.path(wgcna_snapshot, sf), file.path(wgcna_dir, sf),
                as.numeric(baseline$tolerances$repeated_run_abs),
                paste("repeated WGCNA", sf))
  }
  run <- run_wgcna("missing_groups", file.path(work, "results_wgcna_missing"),
                   groups = file.path(work, "missing_wgcna_groups.tsv"))
  assert_true(run$status != 0, "missing WGCNA groups file must fail")
  assert_true(grepl("WGCNA groups file not found", run$log, fixed = TRUE),
              "missing WGCNA groups error is explicit")

  # ---- 6. legacy parity: same fixture with legacy Prepare CPMs.tsv ----------
  legacy_profile <- list(
    profile_key = "human", code = "tst", name = "Synthetic legacy parity fixture",
    legacy = TRUE, msigdb = FALSE
  )
  legacy_features <- "deseq2,limma_voom,limma_trend,edger_ql"
  res_legacy_plain <- file.path(work, "results_legacy_plain")
  run <- run_modern("legacy_plain", res_legacy_plain, model_name, slug,
                    legacy_features, forward_spec, species = "human",
                    organism_profile = legacy_profile)
  assert_true(run$status == 0, paste("legacy plain run failed:", run$log))
  plain_dir <- file.path(res_legacy_plain, "models", slug, "modern")
  m_plain <- read_manifest(file.path(plain_dir, "modern_de.manifest.json"))
  assert_true(is_null_or_na(m_plain$legacy_cpm_alignment),
              "no legacy CPM alignment recorded when CPMs.tsv is absent")
  assert_true(is.list(m_plain$counts_cache) &&
                as.character(m_plain$counts_cache$status) %in% c("hit", "miss", "fallback", "bypassed"),
              "modern_de manifest records counts_cache status")

  res_legacy_cpm <- file.path(work, "results_legacy_cpm")
  dir.create(res_legacy_cpm, recursive = TRUE, showWarnings = FALSE)
  file.copy(legacy_cpm_fixture, file.path(res_legacy_cpm, "CPMs.tsv"), overwrite = TRUE)
  run <- run_modern("legacy_cpm", res_legacy_cpm, model_name, slug,
                    legacy_features, forward_spec, species = "human",
                    organism_profile = legacy_profile)
  assert_true(run$status == 0, paste("legacy CPM run failed:", run$log))
  assert_true(grepl("Using legacy Prepare CPMs.tsv", run$log, fixed = TRUE),
              "legacy CPM path logged")
  cpm_dir <- file.path(res_legacy_cpm, "models", slug, "modern")
  cpm_manifest_path <- file.path(cpm_dir, "modern_de.manifest.json")
  m_cpm <- read_manifest(cpm_manifest_path)
  align <- m_cpm$legacy_cpm_alignment
  assert_true(is.list(align), "legacy_cpm_alignment recorded")
  assert_true(as.integer(align$n_cpm_genes) == 80L, "legacy CPM gene count recorded")
  assert_true(as.integer(align$n_missing_cpm_genes) == 0L, "no missing legacy CPM genes")
  assert_true(as.integer(align$n_extra_raw_genes_filtered) == 0L,
              "no extra raw genes filtered with full fixture CPMs.tsv")
  assert_manifest_files(cpm_manifest_path, m_cpm, "legacy modern_de")
  for (fn in c("de_deseq2_apeglm.tsv", "de_limma_voom.tsv", "de_limma_trend.tsv",
               "de_edger_ql.tsv")) {
    compare_tsv(file.path(plain_dir, fn), file.path(cpm_dir, fn),
                as.numeric(baseline$tolerances$legacy_parity_abs),
                paste("legacy parity", fn))
  }

  # ---- 7. Quarto model + summary report rendering --------------------------
  model_params <- file.path(work, "report_params_model.json")
  summary_params <- file.path(work, "report_params_summary.json")
  chk <- run_python(c(
    script_write_params, "--root", root, "--results-dir", res_fwd,
    "--slug", slug, "--model", model_name,
    "--organism", "Arabidopsis thaliana (ath)",
    "--model-out", model_params, "--summary-out", summary_params
  ), file.path(logs_dir, "write_report_params.log"), "write_report_params")
  assert_true(chk$status == 0, paste("report params writer failed:", chk$log))
  assert_true(file.exists(model_params) && file.exists(summary_params),
              "validated report params files written")

  model_html <- file.path(reports_out, "model_report.html")
  render_quarto(file.path(root, "reports", "model_report.qmd"), model_params, model_html,
                file.path(work, "render_model"),
                file.path(logs_dir, "quarto_model.log"), "model_report")
  for (needle in c("DESeq2 + apeglm", "limma-voom", "limma-trend",
                   "Condition: treatment vs control",
                   "enrichplot_viz", "disabled_by_config",
                   "legacy_de", "not_applicable_for_organism")) {
    html_contains(model_html, needle, "model_report")
  }

  summary_html <- file.path(reports_out, "summary_report.html")
  render_quarto(file.path(root, "reports", "summary_report.qmd"), summary_params, summary_html,
                file.path(work, "render_summary"),
                file.path(logs_dir, "quarto_summary.log"), "summary_report")
  for (needle in c("Condition", "DESeq2 + apeglm", "limma-voom",
                   "enrichplot_viz", "disabled_by_config")) {
    html_contains(summary_html, needle, "summary_report")
  }

  if (update_baselines) {
    updated_baseline <- baseline
    for (nm in names(observed_metrics)) {
      if (!is.null(updated_baseline$expected[[nm]])) {
        updated_baseline$expected[[nm]] <- observed_metrics[[nm]]
      }
    }
    updated_baseline$reviewed$date <- format(Sys.Date(), "%Y-%m-%d")
    updated_baseline$reviewed$note <- paste(
      "Updated by tests/bioc/update_baselines.R on", updated_baseline$reviewed$date,
      "- review diff before committing; tighten tolerances only with reviewed evidence."
    )
    jsonlite::write_json(updated_baseline, baseline_path, auto_unbox = TRUE, pretty = TRUE,
                         null = "null", na = "null", digits = 8)
    baseline <<- updated_baseline
    cat("Updated baselines in", baseline_path, "\n")
  }

  jsonlite::write_json(observed_metrics, file.path(artifacts_dir, "observed_metrics.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = 8)
  invisible(TRUE)
}

status <- tryCatch({
  run_suite()
  0L
}, error = function(e) {
  message("Error: Bioconductor integration test FAILED: ", conditionMessage(e))
  tryCatch(write_failure_diagnostics(e), error = function(de) {
    message("Could not write failure diagnostics: ", conditionMessage(de))
  })
  1L
})

if (status != 0L) {
  quit(save = "no", status = status, runLast = FALSE)
}
cat("OK: Bioconductor integration and regression tests passed (artifacts:", artifacts_dir, ")\n")
