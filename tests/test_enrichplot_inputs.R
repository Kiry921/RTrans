#!/usr/bin/env Rscript
# Unit tests for workflow/scripts/enrichplot_inputs.R (manifest-driven input
# resolution for step_enrichplot_viz.R). Only jsonlite is required, so these
# tests run in CI without the heavy clusterProfiler/enrichplot stack.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_enrichplot_inputs.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "enrichplot_inputs.R"))

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R test dependency is not installed: jsonlite")
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

expect_error <- function(expr, pattern, msg) {
  err <- tryCatch({
    force(expr)
    NULL
  }, error = function(e) e)
  assert_true(!is.null(err), paste("expected error:", msg))
  assert_true(grepl(pattern, conditionMessage(err)),
              paste0("error message mismatch (", msg, "): got '", conditionMessage(err), "'"))
  conditionMessage(err)
}

touch_file <- function(dir, rel, content = "x\n") {
  fp <- file.path(dir, rel)
  dir.create(dirname(fp), recursive = TRUE, showWarnings = FALSE)
  writeLines(content, fp)
  as.numeric(file.info(fp)$size)
}

write_manifest_fixture <- function(modern_dir, step = "modern_de", model = "M1", slug = "m1",
                                   organism = "ath", method = "deseq2/limma",
                                   files = character(), file_sizes = list(),
                                   features = character(), extra = list()) {
  dir.create(modern_dir, recursive = TRUE, showWarnings = FALSE)
  payload <- c(list(
    step = step, model = model,
    files = as.list(files), file_sizes = file_sizes,
    slug = slug, organism = organism, method = method,
    features = as.list(features)
  ), extra)
  jsonlite::write_json(payload, file.path(modern_dir, "modern_de.manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  invisible(file.path(modern_dir, "modern_de.manifest.json"))
}

work <- tempfile("rtrans_enrichplot_inputs_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- 1. reused directory: old undeclared DE/fgsea files are ignored -----------
d1 <- file.path(work, "reused", "modern")
touch_file(d1, "de_deseq2_apeglm.tsv", "old stale deseq2\n")
touch_file(d1, "de_limma_voom.tsv", "old stale voom\n")
touch_file(d1, "fgsea_old.tsv", "old stale fgsea\n")
s_trend <- touch_file(d1, "de_limma_trend.tsv",
                      "gene_id\tlogFC\tpadj\tt\nG1\t1.2\t0.01\t2.5\n")
s_h <- touch_file(d1, "fgsea_H.tsv",
                  "pathway\tpadj\tpval\tNES\nP1\t0.01\t0.001\t2.0\n")
s_bp <- touch_file(d1, "fgsea_go_bp.tsv",
                   "pathway\tpadj\tpval\tNES\nP2\t0.02\t0.002\t1.5\n")
write_manifest_fixture(
  d1, model = "M1", slug = "m1", organism = "ath", method = "deseq2/limma",
  files = c("de_limma_trend.tsv", "fgsea_H.tsv", "fgsea_go_bp.tsv", "cpm_matrix.tsv"),
  file_sizes = list(de_limma_trend.tsv = s_trend, fgsea_H.tsv = s_h, fgsea_go_bp.tsv = s_bp),
  features = c("limma_trend", "fgsea"))
r1 <- enrichplot_resolve_inputs(d1, "M1", "m1", "ath")
assert_true(identical(r1$status, "ok"), "reused dir limma-trend should resolve ok")
assert_true(identical(r1$method_key, "limma_trend"), "limma-trend selected from manifest")
assert_true(identical(r1$lfc_col, "logFC") && identical(r1$stat_col, "t"),
            "limma-trend uses logFC/t columns")
assert_true(identical(r1$de_rel, "de_limma_trend.tsv"), "declared limma-trend table selected")
assert_true(identical(r1$fgsea_rel, c("fgsea_H.tsv", "fgsea_go_bp.tsv")),
            "only declared fgsea files, H first then sorted")
assert_true(!any(grepl("de_deseq2|de_limma_voom|fgsea_old",
                       c(r1$de_rel, r1$fgsea_rel))),
            "undeclared old DE/fgsea files must not be selected")

# ---- 2. disabled DE / missing manifest: old files present, no manifest --------
d2 <- file.path(work, "disabled", "modern")
touch_file(d2, "de_deseq2_apeglm.tsv", "old deseq2\n")
touch_file(d2, "fgsea_H.tsv", "old fgsea\n")
expect_error(enrichplot_resolve_inputs(d2, "M1", "m1", "ath"),
             "Active modern DE manifest not found",
             "missing manifest must fail even when old DE/fgsea files exist")

# ---- 3. stale / incompatible manifests ---------------------------------------
d3 <- file.path(work, "stale", "modern")
s3 <- touch_file(d3, "de_deseq2_apeglm.tsv", "gene_id\tlog2FoldChange\tpadj\tstat\n")
write_manifest_fixture(d3, model = "OTHER", slug = "m1", organism = "ath",
                       files = "de_deseq2_apeglm.tsv",
                       file_sizes = list(de_deseq2_apeglm.tsv = s3))
expect_error(enrichplot_resolve_inputs(d3, "M1", "m1", "ath"),
             "belongs to model 'OTHER'", "model mismatch must be rejected")

write_manifest_fixture(d3, model = "M1", slug = "other_slug", organism = "ath",
                       files = "de_deseq2_apeglm.tsv",
                       file_sizes = list(de_deseq2_apeglm.tsv = s3))
expect_error(enrichplot_resolve_inputs(d3, "M1", "m1", "ath"),
             "belongs to slug 'other_slug'", "slug mismatch must be rejected")

write_manifest_fixture(d3, model = "M1", slug = "m1", organism = "osa",
                       files = "de_deseq2_apeglm.tsv",
                       file_sizes = list(de_deseq2_apeglm.tsv = s3))
expect_error(enrichplot_resolve_inputs(d3, "M1", "m1", "ath"),
             "belongs to organism 'osa'", "organism mismatch must be rejected")

write_manifest_fixture(d3, step = "other_step", model = "M1", slug = "m1", organism = "ath",
                       files = "de_deseq2_apeglm.tsv",
                       file_sizes = list(de_deseq2_apeglm.tsv = s3))
expect_error(enrichplot_resolve_inputs(d3, "M1", "m1", "ath"),
             "not a modern_de manifest", "wrong step manifest must be rejected")

write_manifest_fixture(d3, model = "M1", slug = "m1", organism = "ath", method = NULL,
                       files = "de_deseq2_apeglm.tsv",
                       file_sizes = list(de_deseq2_apeglm.tsv = s3))
expect_error(enrichplot_resolve_inputs(d3, "M1", "m1", "ath"),
             "has no method field", "manifest without method must fail")

writeLines("{not valid json", file.path(d3, "modern_de.manifest.json"))
expect_error(enrichplot_resolve_inputs(d3, "M1", "m1", "ath"),
             "Cannot parse active modern DE manifest", "invalid JSON manifest must fail")

# ---- 4. missing artifacts / size mismatches ----------------------------------
d4 <- file.path(work, "missing", "modern")
touch_file(d4, "de_deseq2_apeglm.tsv", "old undeclared\n")
write_manifest_fixture(d4, model = "M1", slug = "m1", organism = "ath",
                       files = c("de_limma_voom.tsv", "fgsea_H.tsv"),
                       features = c("limma_voom", "fgsea"))
expect_error(enrichplot_resolve_inputs(d4, "M1", "m1", "ath"),
             "declares DE table for method 'limma_voom' 'de_limma_voom.tsv' but the file is missing",
             "missing declared DE artifact must fail instead of using old file")

d4b <- file.path(work, "missing_fgsea", "modern")
s4b <- touch_file(d4b, "de_limma_voom.tsv",
                  "gene_id\tlogFC\tpadj\tt\nG1\t1\t0.01\t2\n")
touch_file(d4b, "fgsea_old.tsv", "old undeclared\n")
write_manifest_fixture(d4b, model = "M1", slug = "m1", organism = "ath",
                       files = c("de_limma_voom.tsv", "fgsea_H.tsv"),
                       file_sizes = list(de_limma_voom.tsv = s4b, fgsea_H.tsv = 999999),
                       features = c("limma_voom", "fgsea"))
r4b <- enrichplot_resolve_inputs(d4b, "M1", "m1", "ath")
assert_true(identical(r4b$status, "ok"), "DE still resolves when only fgsea artifact missing")
assert_true(identical(r4b$fgsea_missing, "fgsea_H.tsv"),
            "missing declared fgsea file recorded")
assert_true(length(r4b$fgsea_files) == 0 &&
              !("fgsea_old.tsv" %in% r4b$fgsea_declared),
            "missing declared fgsea file must not fall back to undeclared fgsea file")

d4c <- file.path(work, "size_mismatch", "modern")
s4c <- touch_file(d4c, "de_limma_trend.tsv",
                  "gene_id\tlogFC\tpadj\tt\nG1\t1\t0.01\t2\n")
write_manifest_fixture(d4c, model = "M1", slug = "m1", organism = "ath",
                       files = "de_limma_trend.tsv",
                       file_sizes = list(de_limma_trend.tsv = s4c + 77),
                       features = "limma_trend")
expect_error(enrichplot_resolve_inputs(d4c, "M1", "m1", "ath"),
             "size mismatch", "DE artifact size mismatch must fail")

d4d <- file.path(work, "fgsea_changed", "modern")
s4d <- touch_file(d4d, "de_limma_trend.tsv",
                  "gene_id\tlogFC\tpadj\tt\nG1\t1\t0.01\t2\n")
touch_file(d4d, "fgsea_H.tsv", "changed content\n")
write_manifest_fixture(d4d, model = "M1", slug = "m1", organism = "ath",
                       files = c("de_limma_trend.tsv", "fgsea_H.tsv"),
                       file_sizes = list(de_limma_trend.tsv = s4d, fgsea_H.tsv = 1),
                       features = c("limma_trend", "fgsea"))
r4d <- enrichplot_resolve_inputs(d4d, "M1", "m1", "ath")
assert_true(identical(r4d$status, "ok"), "DE resolves when fgsea changed")
assert_true(identical(r4d$fgsea_changed, "fgsea_H.tsv") && length(r4d$fgsea_files) == 0,
            "changed declared fgsea file recorded and not used")

# ---- 5. descriptive two-sample comparisons -----------------------------------
d5 <- file.path(work, "descriptive", "modern")
s5 <- touch_file(d5, "de_log2fc_only.tsv",
                 "gene_id\tlog2FoldChange\tpadj\nG1\t1.0\tNA\n")
touch_file(d5, "de_deseq2_apeglm.tsv", "old undeclared\n")
write_manifest_fixture(d5, model = "M1", slug = "m1", organism = "ath",
                       method = "two_sample_log2fc_only",
                       files = c("de_log2fc_only.tsv", "plots/log2fc_only.png"),
                       file_sizes = list(de_log2fc_only.tsv = s5),
                       features = character())
r5 <- enrichplot_resolve_inputs(d5, "M1", "m1", "ath")
assert_true(identical(r5$status, "skipped"), "descriptive comparison must be skipped")
assert_true(identical(r5$method_key, "two_sample_log2fc_only"), "descriptive method recorded")
assert_true(grepl("descriptive comparison", r5$reason) &&
              grepl("no inferential p-values", r5$reason),
            "descriptive skip reason must be explicit")
assert_true(identical(r5$de_rel, "de_log2fc_only.tsv") && length(r5$fgsea_files) == 0,
            "descriptive comparison uses only declared descriptive table and no GSEA")

d5b <- file.path(work, "descriptive_missing", "modern")
write_manifest_fixture(d5b, model = "M1", slug = "m1", organism = "ath",
                       method = "two_sample_log2fc_only",
                       files = "de_log2fc_only.tsv", features = character())
expect_error(enrichplot_resolve_inputs(d5b, "M1", "m1", "ath"),
             "declares descriptive log2FC table 'de_log2fc_only.tsv' but the file is missing",
             "missing declared descriptive table must fail")

# ---- 6. unsupported / incompatible configurations ---------------------------
d6 <- file.path(work, "unsupported", "modern")
s6 <- touch_file(d6, "de_deseq2_apeglm.tsv", "gene_id\tlog2FoldChange\tpadj\tstat\n")
write_manifest_fixture(d6, model = "M1", slug = "m1", organism = "ath",
                       method = "some_future_method",
                       files = "de_deseq2_apeglm.tsv",
                       file_sizes = list(de_deseq2_apeglm.tsv = s6))
expect_error(enrichplot_resolve_inputs(d6, "M1", "m1", "ath"),
             "Unsupported method 'some_future_method'",
             "unknown manifest method must be an explained error")

d6b <- file.path(work, "no_de_table", "modern")
touch_file(d6b, "fgsea_H.tsv", "pathway\tpadj\tpval\tNES\n")
write_manifest_fixture(d6b, model = "M1", slug = "m1", organism = "ath",
                       files = c("fgsea_H.tsv", "cpm_matrix.tsv"),
                       features = "fgsea")
expect_error(enrichplot_resolve_inputs(d6b, "M1", "m1", "ath"),
             "declares no supported inferential DE table",
             "manifest without DE table must fail and explain configuration")

# ---- 7. explicit method selection and validation ----------------------------
d7 <- file.path(work, "explicit", "modern")
s7a <- touch_file(d7, "de_deseq2_apeglm.tsv",
                  "gene_id\tlog2FoldChange\tpadj\tstat\nG1\t1\t0.01\t2\n")
s7b <- touch_file(d7, "de_limma_voom.tsv",
                  "gene_id\tlogFC\tpadj\tt\nG1\t1\t0.01\t2\n")
write_manifest_fixture(d7, model = "M1", slug = "m1", organism = "ath",
                       files = c("de_deseq2_apeglm.tsv", "de_limma_voom.tsv"),
                       file_sizes = list(de_deseq2_apeglm.tsv = s7a, de_limma_voom.tsv = s7b),
                       features = c("deseq2", "limma_voom"))
r7 <- enrichplot_resolve_inputs(d7, "M1", "m1", "ath")
assert_true(identical(r7$method_key, "deseq2_apeglm"),
            "default selection follows documented priority among declared files")
assert_true(identical(r7$candidates, c("deseq2_apeglm", "limma_voom")),
            "declared candidate methods recorded")
r7b <- enrichplot_resolve_inputs(d7, "M1", "m1", "ath", requested_method = "limma_voom")
assert_true(identical(r7b$method_key, "limma_voom") &&
              identical(r7b$lfc_col, "logFC") && identical(r7b$stat_col, "t"),
            "explicit --de-method limma_voom selects declared limma-voom")
assert_true(grepl("explicit --de-method limma_voom", r7b$selection_rule),
            "explicit selection rule recorded")
expect_error(enrichplot_resolve_inputs(d7, "M1", "m1", "ath", requested_method = "limma_trend"),
             "Requested DE method 'limma_trend' .* is not declared",
             "requested method not declared must fail")
expect_error(enrichplot_resolve_inputs(d7, "M1", "m1", "ath", requested_method = "bogus"),
             "Unsupported --de-method 'bogus'",
             "unknown requested method must fail")

# DESeq2 explicit MLE fallback (issue #2 + #5 integration): dynamic output file
# and honest label/key; explicit --de-method deseq2_apeglm resolves to fallback.
mle_dir <- file.path(work, "deseq2_mle", "modern")
write_manifest_fixture(
  mle_dir, model = "M1", slug = "m1", organism = "ath", method = "deseq2/limma",
  files = c("de_deseq2_mle.tsv"), file_sizes = list("de_deseq2_mle.tsv" = 10),
  features = c("deseq2"),
  extra = list(
    deseq2_output_file = "de_deseq2_mle.tsv",
    deseq2_shrinkage = list(
      requested = "apeglm", actual = "MLE", applied = FALSE,
      estimate = "MLE log2FC (unshrunken)",
      method_label = "DESeq2 (MLE log2FC; no equivalent apeglm coef)",
      reason = "no equivalent coefficient", output_file = "de_deseq2_mle.tsv"
    )
  )
)
mle_de <- file.path(mle_dir, "de_deseq2_mle.tsv")
writeLines(c("gene_id\tlog2FoldChange\tpadj\tstat", "g1\t1\t0.01\t2"), mle_de)
# update recorded size to actual
mf <- jsonlite::fromJSON(file.path(mle_dir, "modern_de.manifest.json"), simplifyVector = FALSE)
mf$file_sizes <- list(de_deseq2_mle.tsv = file.info(mle_de)$size)
jsonlite::write_json(mf, file.path(mle_dir, "modern_de.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
r_mle <- enrichplot_resolve_inputs(mle_dir, "M1", "m1", "ath")
assert_true(identical(r_mle$status, "ok"), "MLE fallback resolution status")
assert_true(identical(r_mle$method_key, "deseq2_mle"), "MLE fallback method key")
assert_true(identical(r_mle$de_rel, "de_deseq2_mle.tsv"), "MLE fallback DE file")
assert_true(grepl("MLE", r_mle$method_label, fixed = TRUE), "MLE fallback method label")
assert_true(identical(r_mle$de_shrinkage$actual, "MLE"), "MLE fallback shrinkage metadata")
r_mle_named <- enrichplot_resolve_inputs(mle_dir, "M1", "m1", "ath", requested_method = "deseq2_apeglm")
assert_true(identical(r_mle_named$de_rel, "de_deseq2_mle.tsv"),
            "explicit deseq2_apeglm resolves to declared MLE fallback file")
assert_true(identical(r_mle_named$method_key, "deseq2_mle"),
            "explicit deseq2_apeglm keeps actual MLE method key")

cat("OK: R enrichplot input resolution tests passed (", work, ")\n", sep = "")
