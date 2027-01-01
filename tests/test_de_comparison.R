#!/usr/bin/env Rscript
# Unit/integration tests for workflow/scripts/de_comparison.R and
# workflow/scripts/step_de_comparison.R (issue #16).
# Covers: explicit thresholds, effect-direction verification (ok/mismatch/
# unknown/two-sample), method resolution and MLE vs apeglm distinction,
# missing methods (NA counts), gene_id alignment/duplicates, log2FC and rank
# correlations, sign disagreements, significant overlaps/UpSet intersection
# data, UpSet plot data truncation, HTML report caveat and manifest outputs.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_de_comparison.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

for (pkg in c("data.table", "jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "de_comparison.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_close <- function(actual, expected, msg, tol = 1e-8) {
  if (length(actual) != 1L || is.na(actual) || !is.finite(actual) ||
      abs(actual - expected) > tol) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s",
                 msg, as.character(expected), paste(as.character(actual), collapse = ",")),
         call. = FALSE)
  }
}
assert_na <- function(actual, msg) {
  if (!(length(actual) == 1L && is.na(actual))) {
    stop(sprintf("ASSERTION FAILED: %s | expected NA, got %s",
                 msg, paste(as.character(actual), collapse = ",")), call. = FALSE)
  }
}
expect_error <- function(expr, pattern, msg) {
  err <- tryCatch({ force(expr); NULL }, error = function(e) e)
  assert_true(!is.null(err), paste("expected error:", msg))
  assert_true(grepl(pattern, conditionMessage(err)),
              sprintf("error message mismatch (%s): got '%s'", msg, conditionMessage(err)))
  invisible(conditionMessage(err))
}

work <- tempfile("rtrans_de_comparison_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(df, path, sep = "\t", na = "NA")
}

# ---- 1. explicit thresholds/defaults/validation ------------------------------
th <- dc_normalize_thresholds(list())
assert_close(th$padj_cutoff, 0.05, "default padj_cutoff")
assert_close(th$lfc_cutoff, 1.0, "default lfc_cutoff")
assert_true(identical(th$max_upset_intersections, 20L), "default max_upset_intersections")
th2 <- dc_normalize_thresholds(list(padj_cutoff = 0.1, lfc_cutoff = 0.5,
                                    max_upset_intersections = 5))
assert_close(th2$padj_cutoff, 0.1, "override padj_cutoff")
assert_close(th2$lfc_cutoff, 0.5, "override lfc_cutoff")
assert_true(identical(th2$max_upset_intersections, 5L), "override max_upset_intersections")
expect_error(dc_normalize_thresholds(list(padj_cutoff = 0)), "padj_cutoff", "padj 0")
expect_error(dc_normalize_thresholds(list(padj_cutoff = 1.5)), "padj_cutoff", "padj >1")
expect_error(dc_normalize_thresholds(list(lfc_cutoff = -1)), "lfc_cutoff", "lfc <=0")
expect_error(dc_normalize_thresholds(list(max_upset_intersections = 2.5)),
             "max_upset_intersections", "non-integer max intersections")
tdf <- dc_thresholds_df(th)
assert_true(all(c("padj_cutoff", "lfc_cutoff", "significant_definition",
                  "sign_disagreement_definition") %in% tdf$parameter),
            "thresholds table lists explicit thresholds/definitions")
assert_true(any(tdf$parameter == "padj_cutoff" & tdf$value == "0.05"),
            "thresholds table records padj_cutoff=0.05")

# ---- 2. effect direction verification ---------------------------------------
m_ok <- list(
  method = "deseq2/limma",
  effect_description = "Condition: treatment vs control",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  deseq2_contrast = c("Condition", "treatment", "control"),
  limma_effect = "Condition:treatment_vs_control",
  coefficient = NULL,
  deseq2_coefficient = "Condition_treatment_vs_control",
  deseq2_shrinkage = list(applied = TRUE, actual = "apeglm",
                          coefficient_sign = -1)
)
dir_ok <- dc_direction_info(m_ok)
assert_true(identical(dir_ok$status, "ok"), "direction ok for consistent contrast manifest")
assert_true(grepl("sign-flipped", dir_ok$sign_adjustment_note),
            "coefficient_sign=-1 sign adjustment is documented")
assert_close(dir_ok$coefficient_sign, -1, "coefficient_sign recorded")

m_bad_limma <- m_ok
m_bad_limma$limma_effect <- "Condition:control_vs_treatment"
dir_bad <- dc_direction_info(m_bad_limma)
assert_true(identical(dir_bad$status, "mismatch"), "limma_effect mismatch detected")
assert_true(grepl("does not match contrast", dir_bad$reason), "mismatch reason explicit")

m_bad_contrast <- m_ok
m_bad_contrast$deseq2_contrast <- c("Condition", "control", "treatment")
dir_bc <- dc_direction_info(m_bad_contrast)
assert_true(identical(dir_bc$status, "mismatch"), "contrast/deseq2_contrast mismatch detected")

m_no_eff <- m_ok
m_no_eff$effect_description <- NULL
dir_no <- dc_direction_info(m_no_eff)
assert_true(identical(dir_no$status, "unknown"), "missing effect_description -> unknown")
assert_true(grepl("effect_description", dir_no$reason), "unknown reason explicit")

m_no_dir <- list(method = "deseq2/limma", effect_description = "effect")
dir_nd <- dc_direction_info(m_no_dir)
assert_true(identical(dir_nd$status, "unknown"),
            "no contrast/coefficient metadata -> direction unknown")

m_two <- list(method = "two_sample_log2fc_only")
dir_two <- dc_direction_info(m_two)
assert_true(identical(dir_two$status, "skipped"), "two-sample mode skipped")

# ---- 3. method resolution, MLE vs apeglm, missing/stale ---------------------
modern_dir <- file.path(work, "modern_fixture")
dir.create(modern_dir, recursive = TRUE)
write_tsv(data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1, -1),
                     padj = c(0.01, 0.02)),
          file.path(modern_dir, "de_deseq2_apeglm.tsv"))
write_tsv(data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1, -1),
                     padj = c(0.01, 0.02),
                     log2FoldChange_MLE = c(1.2, -1.2)),
          file.path(modern_dir, "de_deseq2_mle.tsv"))
write_tsv(data.frame(gene_id = c("G1", "G2"), logFC = c(1, -1),
                     padj = c(0.01, 0.02)),
          file.path(modern_dir, "de_limma_voom.tsv"))
# stale/undeclared table on disk must NOT be used
write_tsv(data.frame(gene_id = c("G1", "G2"), logFC = c(1, -1),
                     padj = c(0.01, 0.02)),
          file.path(modern_dir, "de_limma_trend.tsv"))

m_apeglm <- list(
  step = "modern_de", model = "M1", slug = "m1", organism = "hsa",
  method = "deseq2/limma",
  files = list("de_deseq2_apeglm.tsv", "de_limma_voom.tsv"),
  deseq2_output_file = "de_deseq2_apeglm.tsv",
  deseq2_shrinkage = list(applied = TRUE, actual = "apeglm",
                          method_label = "DESeq2 + apeglm")
)
resolved <- dc_resolve_methods(m_apeglm, modern_dir)
assert_true(length(resolved) == 4L, "four registry candidate methods resolved")
r_deseq <- resolved[[1L]]
r_voom <- resolved[[2L]]
r_trend <- resolved[[3L]]
r_edger <- resolved[[4L]]
assert_true(identical(r_deseq$key, "deseq2_apeglm"), "apeglm method key")
assert_true(isTRUE(r_deseq$is_shrunken), "apeglm marked shrunken")
assert_true(identical(r_deseq$status, "ok"), "apeglm table resolved ok")
assert_true(identical(r_voom$key, "limma_voom") && identical(r_voom$status, "ok"),
            "limma-voom resolved ok")
assert_true(identical(r_trend$key, "limma_trend") && identical(r_trend$status, "missing"),
            "undeclared limma-trend is missing")
assert_true(grepl("not declared", r_trend$status_reason),
            "stale undeclared limma-trend is not used and reason is explicit")
assert_true(identical(r_edger$key, "edger_ql") && identical(r_edger$status, "missing"),
            "registry edgeR QL method missing is explicit when undeclared")

m_mle <- m_apeglm
m_mle$files <- list("de_deseq2_mle.tsv", "de_limma_voom.tsv")
m_mle$deseq2_output_file <- "de_deseq2_mle.tsv"
m_mle$deseq2_shrinkage <- list(applied = FALSE, actual = "MLE",
                               method_label = "DESeq2 (MLE log2FC; unshrunken)")
resolved_mle <- dc_resolve_methods(m_mle, modern_dir)
assert_true(identical(resolved_mle[[1L]]$key, "deseq2_mle"), "MLE method key")
assert_true(!isTRUE(resolved_mle[[1L]]$is_shrunken), "MLE marked not shrunken")
assert_true(identical(resolved_mle[[1L]]$status, "ok"), "MLE table resolved ok")

m_conflict <- m_apeglm
m_conflict$deseq2_shrinkage <- list(applied = FALSE, actual = "MLE",
                                    method_label = "DESeq2 (MLE)")
resolved_conflict <- dc_resolve_methods(m_conflict, modern_dir)
assert_true(identical(resolved_conflict[[1L]]$status, "error"),
            "apeglm file + MLE metadata is an explicit error")

m_two_files <- list(
  step = "modern_de", model = "M1", slug = "m1", method = "two_sample_log2fc_only",
  files = list("de_log2fc_only.tsv")
)
write_tsv(data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1, -1),
                     padj = c(NA, NA)),
          file.path(modern_dir, "de_log2fc_only.tsv"))
res_two <- dc_resolve_methods(m_two_files, modern_dir)
assert_true(length(res_two) == 1L && identical(res_two[[1L]]$key, "two_sample_log2fc_only"),
            "two-sample descriptive mode produces single descriptive entry")
assert_true(identical(res_two[[1L]]$status, "skipped"), "two-sample descriptive entry skipped")

# ---- 4. table preparation: empty/duplicate gene IDs -------------------------
meth_a <- resolved[[1L]]
prep_dup <- dc_prepare_table(
  data.frame(gene_id = c("G1", "G1"), log2FoldChange = c(1, 2), padj = c(0.01, 0.02)),
  meth_a
)
assert_true(!isTRUE(prep_dup$ok), "duplicate gene_id is an explicit error")
assert_true(grepl("duplicate gene_id", prep_dup$reason), "duplicate reason explicit")
prep_missing <- dc_prepare_table(
  data.frame(gene_id = "G1", log2FoldChange = 1), meth_a
)
assert_true(!isTRUE(prep_missing$ok) && grepl("padj", prep_missing$reason),
            "missing padj column is an explicit error")
prep_empty_id <- dc_prepare_table(
  data.frame(gene_id = c("G1", "", NA), log2FoldChange = c(1, 2, 3),
             padj = c(0.01, 0.02, 0.03)),
  meth_a
)
assert_true(isTRUE(prep_empty_id$ok) && nrow(prep_empty_id$df) == 1L,
            "empty gene_id rows dropped with count")
assert_true(identical(prep_empty_id$n_missing_gene_id, 2L),
            "empty gene_id count recorded")

# ---- 5. pairwise metrics: correlations, sign disagreements, overlaps --------
ma <- list(key = "deseq2_apeglm", label = "DESeq2 + apeglm",
           estimate_type = "apeglm-shrunken log2FC", is_shrunken = TRUE)
mb <- list(key = "limma_voom", label = "limma-voom",
           estimate_type = "limma moderated log2FC (unshrunken)", is_shrunken = FALSE)
genes <- paste0("G", 1:8)
a_df <- data.frame(
  gene_id = genes,
  log2FoldChange = c(2, -2, 0.5, 1.5, -1.5, 0.2, 3, 0.3),
  padj = c(0.001, 0.002, 0.01, 0.02, 0.03, 0.04, 0.9, 0.9)
)
b_df <- data.frame(
  gene_id = genes,
  logFC = c(1.5, 1.0, 0.6, -1.2, -0.1, 0.25, 2.5, -0.4),
  padj = c(0.002, 0.01, 0.02, 0.01, 0.5, 0.04, 0.5, 0.9)
)
pa <- dc_prepare_table(a_df, list(lfc_col = "log2FoldChange", padj_col = "padj"))
pb <- dc_prepare_table(b_df, list(lfc_col = "logFC", padj_col = "padj"))
assert_true(isTRUE(pa$ok) && isTRUE(pb$ok), "fixture tables prepared")
cmp <- dc_compare_pair(ma, mb, pa, pb, th)
met <- cmp$metrics
assert_true(identical(met$n_shared_genes, 8L), "shared gene count")
assert_close(met$pearson_log2fc,
             stats::cor(a_df$log2FoldChange, b_df$logFC, method = "pearson"),
             "pearson log2FC correlation")
assert_close(met$spearman_log2fc,
             stats::cor(a_df$log2FoldChange, b_df$logFC, method = "spearman"),
             "spearman rank correlation")
assert_close(met$kendall_log2fc,
             stats::cor(a_df$log2FoldChange, b_df$logFC, method = "kendall"),
             "kendall rank correlation")
assert_true(identical(met$n_sign_disagreements, 3L), "opposite-sign count (G2,G4,G8)")
assert_close(met$fraction_sign_disagreements, 3 / 8, "opposite-sign fraction")
assert_true(identical(met$n_shared_at_least_one_abs_lfc_threshold, 5L),
            "genes with at least one |log2FC| >= 1")
assert_true(identical(met$n_sign_disagreements_threshold, 2L),
            "thresholded sign disagreements")
assert_close(met$fraction_sign_disagreements_threshold, 2 / 5,
             "thresholded sign disagreement fraction")
assert_true(identical(met$n_shared_both_abs_lfc_threshold, 4L),
            "both strong count")
assert_true(identical(met$n_sign_disagreements_both_threshold, 2L),
            "both strong opposite signs")
assert_true(identical(met$n_significant_a, 4L), "significant count method A")
assert_true(identical(met$n_significant_b, 3L), "significant count method B")
assert_true(identical(met$n_both_significant, 3L), "significant overlap")
assert_true(identical(met$n_significant_a_only, 1L), "A only significant")
assert_true(identical(met$n_significant_b_only, 0L), "B only significant")
assert_true(identical(met$n_significant_union, 4L), "union significant")
assert_close(met$jaccard_significant, 3 / 4, "jaccard overlap")
assert_close(met$fraction_of_a_significant_shared, 3 / 4, "overlap fraction of A")
assert_close(met$fraction_of_b_significant_shared, 3 / 3, "overlap fraction of B")
assert_true(identical(met$n_both_significant_same_direction, 1L),
            "same-direction significant overlap (G1)")
assert_true(identical(met$n_both_significant_opposite_direction, 2L),
            "opposite-direction significant overlap (G2,G4)")
assert_true(isTRUE(met$is_shrunken_a) && !isTRUE(met$is_shrunken_b),
            "MLE/shrunken distinction preserved in pair table")
dis <- cmp$disagreements
assert_true(nrow(dis) == 3L, "sign disagreement rows = 3")
assert_true(setequal(dis$gene_id, c("G2", "G4", "G8")),
            "sign disagreement genes correct")
assert_true(!dis$exceeds_lfc_cutoff[dis$gene_id == "G8"],
            "G8 below lfc threshold flagged false")
assert_true(dis$exceeds_lfc_cutoff[dis$gene_id == "G2"],
            "G2 above lfc threshold flagged true")
assert_true(dis$both_significant[dis$gene_id == "G2"],
            "G2 significant in both methods with opposite signs")

# correlation returns NA with <3 shared genes or zero variance
pa2 <- dc_prepare_table(data.frame(gene_id = c("G1", "G2"),
                                   log2FoldChange = c(1, -1),
                                   padj = c(0.01, 0.02)),
                        list(lfc_col = "log2FoldChange", padj_col = "padj"))
pb2 <- dc_prepare_table(data.frame(gene_id = c("G1", "G2"),
                                   logFC = c(1.2, -0.8),
                                   padj = c(0.01, 0.02)),
                        list(lfc_col = "logFC", padj_col = "padj"))
met2 <- dc_compare_pair(ma, mb, pa2, pb2, th)$metrics
assert_na(met2$pearson_log2fc, "pearson NA with <3 shared genes")
assert_na(met2$spearman_log2fc, "spearman NA with <3 shared genes")

# ---- 6. intersections / UpSet data ------------------------------------------
tables <- list(deseq2_apeglm = pa$df, limma_voom = pb$df)
inter <- dc_intersections(tables, list(ma, mb), th)
assert_true(nrow(inter) == 2L, "two nonzero intersections")
assert_true(identical(inter$intersection_id, c("I01", "I02")), "intersection ids")
assert_true(identical(inter$n_genes, c(3L, 1L)), "intersection sizes")
assert_true(identical(inter$set_keys[1L], "deseq2_apeglm & limma_voom"),
            "both-methods intersection label")
assert_true(identical(inter$set_keys[2L], "deseq2_apeglm"),
            "A-only intersection label")
assert_true(identical(inter$in_deseq2_apeglm, c(1L, 1L)) &&
            identical(inter$in_limma_voom, c(1L, 0L)),
            "membership columns")
assert_true(identical(inter$n_genes_consistent_direction, c(1L, 1L)),
            "direction consistency counts")
assert_true(identical(inter$n_genes_discordant_direction, c(2L, 0L)),
            "discordant direction count in shared intersection")
plot_data <- dc_plot_data(inter, list(ma, mb), th)
assert_true(nrow(plot_data$bars) == 2L && !isTRUE(plot_data$truncated),
            "UpSet bars untruncated with default max")
th_one <- dc_normalize_thresholds(list(max_upset_intersections = 1))
plot_data1 <- dc_plot_data(inter, list(ma, mb), th_one)
assert_true(nrow(plot_data1$bars) == 1L && isTRUE(plot_data1$truncated),
            "UpSet plot data truncated to max_upset_intersections")
assert_true(nrow(plot_data1$matrix) == 2L, "membership matrix rows keys x intersections")
assert_true(identical(plot_data1$n_total, 2L), "full intersection count preserved")

# ---- 7. full builder: ok / missing / single method / skipped ----------------
ok_dir <- file.path(work, "results", "models", "m1", "modern")
dir.create(ok_dir, recursive = TRUE)
write_tsv(a_df, file.path(ok_dir, "de_deseq2_apeglm.tsv"))
write_tsv(b_df, file.path(ok_dir, "de_limma_voom.tsv"))
manifest_ok <- list(
  step = "modern_de", model = "M1", slug = "m1", organism = "hsa",
  method = "deseq2/limma",
  effect_description = "Condition: treatment vs control",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  deseq2_contrast = c("Condition", "treatment", "control"),
  limma_effect = "Condition:treatment_vs_control",
  deseq2_coefficient = "Condition_treatment_vs_control",
  deseq2_output_file = "de_deseq2_apeglm.tsv",
  deseq2_shrinkage = list(applied = TRUE, actual = "apeglm",
                          coefficient_sign = 1),
  files = list("de_deseq2_apeglm.tsv", "de_limma_voom.tsv")
)
built <- dc_build_comparison(manifest_ok, ok_dir, th)
assert_true(identical(built$status, "ok") && isTRUE(built$comparison_performed),
            "comparison performed when direction ok and 2 methods usable")
assert_true(nrow(built$pairs) == 1L, "one pair for two usable methods")
assert_true(nrow(built$overview) == 4L, "overview includes missing limma-trend and edger_ql")
ov_trend <- built$overview[built$overview$method_key == "limma_trend", , drop = FALSE]
assert_true(identical(ov_trend$status, "missing"), "missing method status explicit")
assert_na(ov_trend$n_significant, "missing method count is NA (not 0)")
assert_true(identical(built$thresholds_df$parameter[1L], "padj_cutoff"),
            "thresholds table built")

# only 1 usable method -> insufficient_methods, no crash, no pairs
manifest_single <- manifest_ok
manifest_single$files <- list("de_deseq2_apeglm.tsv")
built_single <- dc_build_comparison(manifest_single, ok_dir, th)
assert_true(identical(built_single$status, "insufficient_methods"),
            "single usable method status")
assert_true(!isTRUE(built_single$comparison_performed), "no comparison with 1 method")
assert_true(nrow(built_single$pairs) == 0L, "empty pairs with 1 method")
assert_true(nrow(built_single$overview) == 4L, "overview still lists all candidates")
assert_true(identical(built_single$usable_keys, "deseq2_apeglm"),
            "single usable key recorded")

# no usable methods (none declared) -> no_usable_methods
manifest_none <- manifest_ok
manifest_none$files <- list()
manifest_none$deseq2_output_file <- NULL
manifest_none$deseq2_shrinkage <- NULL
built_none <- dc_build_comparison(manifest_none, ok_dir, th)
assert_true(identical(built_none$status, "no_usable_methods"), "no usable methods status")
assert_true(!isTRUE(built_none$comparison_performed), "no comparison without methods")

# direction not verified -> skipped even when tables exist
manifest_nodir <- manifest_ok
manifest_nodir$effect_description <- NULL
built_nodir <- dc_build_comparison(manifest_nodir, ok_dir, th)
assert_true(identical(built_nodir$status, "skipped"), "missing effect description skips")
assert_true(grepl("effect direction not verified", built_nodir$reason),
            "skip reason mentions direction verification")
assert_true(!isTRUE(built_nodir$comparison_performed), "no comparison when direction unknown")

# two-sample descriptive mode -> skipped, single skipped overview row
two_dir <- file.path(work, "results", "models", "m1", "two_modern")
dir.create(two_dir, recursive = TRUE)
write_tsv(data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1, -1),
                     padj = c(NA, NA)),
          file.path(two_dir, "de_log2fc_only.tsv"))
manifest_two <- list(
  step = "modern_de", model = "M1", slug = "m1", organism = "hsa",
  method = "two_sample_log2fc_only", files = list("de_log2fc_only.tsv")
)
built_two <- dc_build_comparison(manifest_two, two_dir, th)
assert_true(identical(built_two$status, "skipped"), "two-sample comparison skipped")
assert_true(nrow(built_two$overview) == 1L &&
            identical(built_two$overview$status, "skipped"),
            "two-sample overview row skipped")
assert_true(nrow(built_two$pairs) == 0L, "two-sample pairs empty")
assert_true(identical(built_two$consensus$status, "not_applicable"),
            "descriptive two-sample consensus status is not_applicable")
assert_true(identical(built_two$consensus$summary$status, "not_applicable"),
            "descriptive consensus summary status explicit")
assert_true(nrow(built_two$consensus$genes) == 0L,
            "descriptive consensus has no gene rows (no invented values)")
assert_true(is.na(built_two$consensus$summary$n_genes) &&
            is.na(built_two$consensus$summary$n_robust_consensus),
            "descriptive consensus counts are NA (not invented)")
assert_true(grepl("descriptive two-sample", built_two$consensus$summary$status_reason),
            "descriptive consensus reason explains not applicable")

# ---- 8. HTML report contains explicit caveat / MLE-shrunken note -----------
meta <- list(model = "M1", slug = "m1", organism = "hsa",
             generated = "2026-01-01T00:00:00+0000",
             plot_status = "skipped (test)", files = "de_method_pairs.tsv")
html <- paste(dc_html_report(built, meta), collapse = "\n")
assert_true(grepl("not independent validation", html, fixed = TRUE),
            "HTML states agreement is not independent validation")
assert_true(grepl("MLE vs shrunken", html, fixed = TRUE),
            "HTML distinguishes MLE and shrunken estimates")
assert_true(grepl("de_method_pairs.tsv", html, fixed = TRUE),
            "HTML references pairs table")
assert_true(grepl("0.05", html, fixed = TRUE) && grepl("1", html, fixed = TRUE),
            "HTML lists explicit thresholds")
html_empty <- paste(dc_html_report(built_single, meta), collapse = "\n")
assert_true(nchar(html_empty) > 100, "HTML renders for insufficient methods case")

# ---- 9. integration: step_de_comparison.R writes TSV/HTML/manifest ---------
script <- file.path(root, "workflow", "scripts", "step_de_comparison.R")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
res_root <- file.path(work, "results_step")
mkdir <- file.path(res_root, "models", "m1", "modern")
dir.create(mkdir, recursive = TRUE, showWarnings = FALSE)
write_tsv(a_df, file.path(mkdir, "de_deseq2_apeglm.tsv"))
write_tsv(b_df, file.path(mkdir, "de_limma_voom.tsv"))
jsonlite::write_json(
  list(
    step = "modern_de", model = "M1", slug = "m1", organism = "hsa",
    method = "deseq2/limma",
    effect_description = "Condition: treatment vs control",
    contrast = list(factor = "Condition", numerator = "treatment",
                    denominator = "control"),
    deseq2_contrast = c("Condition", "treatment", "control"),
    limma_effect = "Condition:treatment_vs_control",
    deseq2_coefficient = "Condition_treatment_vs_control",
    deseq2_output_file = "de_deseq2_apeglm.tsv",
    deseq2_shrinkage = list(applied = TRUE, actual = "apeglm",
                            coefficient_sign = 1),
    files = list("de_deseq2_apeglm.tsv", "de_limma_voom.tsv")
  ),
  file.path(mkdir, "modern_de.manifest.json"),
  auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"
)
th_json <- jsonlite::toJSON(list(padj_cutoff = 0.05, lfc_cutoff = 1,
                                 max_upset_intersections = 20),
                            auto_unbox = TRUE)
th_b64 <- base64enc::base64encode(charToRaw(as.character(th_json)))
args <- c(
  script, "--root", root, "--results-dir", res_root, "--species", "human",
  "--model", "M1", "--slug", "m1", "--thresholds-b64", th_b64
)
log_file <- file.path(work, "step.log")
status <- system2(rscript, vapply(args, shQuote, character(1)),
                  stdout = log_file, stderr = log_file)
log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
assert_true(status == 0L, paste("step_de_comparison.R failed:", log_text))

dc_out <- file.path(res_root, "models", "m1", "de_comparison")
for (fn in c("de_method_overview.tsv", "de_method_pairs.tsv",
             "de_sign_disagreements.tsv", "de_upset_intersections.tsv",
             "de_consensus.tsv", "de_consensus_summary.tsv",
             "de_comparison_thresholds.tsv", "de_comparison.html",
             "de_comparison.manifest.json")) {
  assert_true(file.exists(file.path(dc_out, fn)) &&
              file.info(file.path(dc_out, fn))$size > 0,
              paste("step output missing/empty:", fn))
}
man <- jsonlite::fromJSON(file.path(dc_out, "de_comparison.manifest.json"),
                          simplifyVector = FALSE)
assert_true(identical(man$step, "de_comparison"), "manifest step")
assert_true(is.null(man$model_overrides),
            "default de_comparison manifest has no model_overrides field")
assert_true(identical(man$status_code, "ok"), "manifest status_code ok")
assert_true(isTRUE(man$comparison_performed), "manifest comparison_performed")
assert_true(identical(as.integer(man$n_methods_usable), 2L), "manifest n_methods_usable")
assert_true("limma_trend" %in% unlist(man$missing_methods), "missing limma_trend recorded")
assert_close(as.numeric(man$thresholds$padj_cutoff), 0.05, "manifest padj threshold")
assert_close(as.numeric(man$thresholds$lfc_cutoff), 1.0, "manifest lfc threshold")
assert_true(isTRUE(man$agreement_is_not_independent_validation),
            "manifest caveat flag")
assert_true(grepl("not independent validation", man$caveat, fixed = TRUE),
            "manifest caveat text")
assert_true(length(man$files) >= 6L && is.list(man$file_sizes),
            "manifest files and file_sizes recorded")
html_text <- paste(readLines(file.path(dc_out, "de_comparison.html"), warn = FALSE),
                   collapse = "\n")
assert_true(grepl("not independent validation", html_text, fixed = TRUE),
            "step HTML contains independence caveat")
assert_true(grepl("MLE vs shrunken", html_text, fixed = TRUE),
            "step HTML distinguishes MLE/shrunken")
assert_true(grepl("Four-method consensus", html_text, fixed = TRUE),
            "step HTML contains consensus section")
assert_true(grepl("Consensus caveat", html_text, fixed = TRUE),
            "step HTML contains consensus caveat")
# consensus manifest contract (issue #76)
assert_true(is.list(man$consensus), "manifest records consensus block")
assert_true(isTRUE(man$consensus$enabled), "manifest consensus enabled default")
assert_true(identical(as.integer(man$consensus$thresholds$min_methods), 2L),
            "manifest consensus default min_methods=2")
assert_close(as.numeric(man$consensus$thresholds$padj_cutoff), 0.05,
             "manifest consensus inherits padj_cutoff")
assert_close(as.numeric(man$consensus$thresholds$lfc_cutoff), 1.0,
             "manifest consensus inherits lfc_cutoff")
assert_true(identical(man$consensus$status, "ok"), "manifest consensus status ok")
assert_true("de_consensus.tsv" %in% unlist(man$files) &&
            "de_consensus_summary.tsv" %in% unlist(man$files),
            "manifest declares consensus output files")
assert_true(grepl("estimator", man$consensus$caveat, ignore.case = TRUE),
            "manifest consensus caveat mentions estimator sensitivity")
assert_true(grepl("insufficient_methods", man$consensus$policy$rule, fixed = TRUE),
            "manifest consensus policy records exact rule")
assert_true(is.list(man$consensus$summary) &&
            identical(man$consensus$summary$status, "ok"),
            "manifest consensus summary row recorded")
assert_true(isTRUE(man$consensus_is_not_independent_validation),
            "manifest consensus independence caveat flag")
cons_tsv <- data.table::fread(file.path(dc_out, "de_consensus.tsv"),
                              data.table = FALSE, showProgress = FALSE)
cons_sum <- data.table::fread(file.path(dc_out, "de_consensus_summary.tsv"),
                              data.table = FALSE, showProgress = FALSE)
assert_true(nrow(cons_sum) == 1L && identical(cons_sum$status[1], "ok"),
            "de_consensus_summary.tsv has one ok model row")
assert_true(all(c("gene_id", "consensus_status", "consensus_direction",
                  "n_methods_available", "consensus_rank") %in% names(cons_tsv)),
            "de_consensus.tsv core columns present")
assert_true(any(grepl("^m_threshold_lfc_", names(cons_tsv))),
            "de_consensus.tsv per-method threshold LFC evidence columns present")

# ---- 10. failed de_comparison rerun preserves previous outputs (issue #63) --
stale_dc <- file.path(dc_out, "stale_old.tsv")
writeLines("stale", stale_dc)
dc_files_before <- sort(list.files(dc_out, recursive = TRUE, full.names = TRUE,
                                   all.files = TRUE, no.. = TRUE))
dc_md5_before <- as.character(tools::md5sum(dc_files_before))
manifest_fixture <- file.path(mkdir, "modern_de.manifest.json")
manifest_orig_lines <- readLines(manifest_fixture, warn = FALSE)
manifest_broken <- jsonlite::fromJSON(manifest_fixture, simplifyVector = FALSE)
manifest_broken$model <- "DifferentModel"
jsonlite::write_json(manifest_broken, manifest_fixture, auto_unbox = TRUE,
                     pretty = TRUE, null = "null", na = "null")
fail_log <- file.path(work, "step_fail.log")
fail_status <- system2(rscript, vapply(args, shQuote, character(1)),
                       stdout = fail_log, stderr = fail_log)
fail_log_text <- if (file.exists(fail_log)) {
  paste(readLines(fail_log, warn = FALSE), collapse = "\n")
} else ""
assert_true(!identical(as.integer(fail_status), 0L),
            "de_comparison rerun with mismatched modern manifest must fail")
assert_true(grepl("belongs to model 'DifferentModel'", fail_log_text, fixed = TRUE),
            "de_comparison failure reason is explicit")
dc_files_after <- sort(list.files(dc_out, recursive = TRUE, full.names = TRUE,
                                  all.files = TRUE, no.. = TRUE))
assert_true(identical(dc_files_before, dc_files_after),
            "failed de_comparison rerun preserved previous output file set")
assert_true(identical(dc_md5_before, as.character(tools::md5sum(dc_files_after))),
            "failed de_comparison rerun preserved previous outputs/manifest bytes")
assert_true(!any(grepl("tx_", list.files(dirname(dc_out), all.files = TRUE,
                                         no.. = TRUE))),
            "failed de_comparison rerun cleaned staging directories")
writeLines(manifest_orig_lines, manifest_fixture, useBytes = TRUE)
recover_log <- file.path(work, "step_recover.log")
recover_status <- system2(rscript, vapply(args, shQuote, character(1)),
                          stdout = recover_log, stderr = recover_log)
recover_log_text <- if (file.exists(recover_log)) {
  paste(readLines(recover_log, warn = FALSE), collapse = "\n")
} else ""
assert_true(identical(as.integer(recover_status), 0L),
            paste("de_comparison rerun after failure failed:", recover_log_text))
assert_true(!file.exists(stale_dc),
            "successful de_comparison rerun after failure removes stale files")
assert_true(file.exists(file.path(dc_out, "de_comparison.manifest.json")),
            "successful de_comparison rerun wrote manifest")
assert_true(is.list(man$lfc_column_policy) &&
              grepl("threshold_lfc_column", man$lfc_column_policy$threshold_lfc_column_rule, fixed = TRUE),
            "step manifest records lfc_column_policy")
assert_true(length(man$lfc_columns) == 4L,
            "step manifest records lfc_columns for all candidate methods")
# The legacy fixture has no log2FoldChange_MLE column -> explicit fallback.
ap_man <- Filter(function(x) identical(x$method_key, "deseq2_apeglm"), man$lfc_columns)[[1L]]
assert_true(identical(ap_man$threshold_lfc_column, "log2FoldChange"),
            "fallback manifest records shrunken column as threshold column")
assert_true(isTRUE(ap_man$threshold_lfc_fallback),
            "fallback manifest flags threshold_lfc_fallback")
assert_true(grepl("log2FoldChange_MLE", ap_man$threshold_lfc_note, fixed = TRUE),
            "fallback manifest records explicit note")

# ---- 10. issue #64: MLE used for significance/overlaps, shrunken kept for
#             correlations/effect sizes; explicit missing-MLE fallback --------
mle_dir <- file.path(work, "results", "models", "m1mle", "modern")
dir.create(mle_dir, recursive = TRUE, showWarnings = FALSE)
mle_deseq <- data.frame(
  gene_id = c("G1", "G2", "G3", "G4", "G5", "G6", "G7"),
  log2FoldChange = c(0.5, -1.5, 2.0, -2.0, 0.2, 1.5, 0.8),
  log2FoldChange_MLE = c(1.5, -0.4, 2.2, -2.2, -0.1, 0.5, 1.2),
  padj = c(0.001, 0.002, 0.001, 0.001, 0.5, 0.01, 0.5)
)
mle_limma <- data.frame(
  gene_id = c("G1", "G2", "G3", "G4", "G5", "G6", "G7"),
  logFC = c(1.2, -1.2, 1.8, -1.8, 0.1, 0.2, -0.5),
  padj = c(0.001, 0.001, 0.001, 0.001, 0.5, 0.5, 0.5)
)
write_tsv(mle_deseq, file.path(mle_dir, "de_deseq2_apeglm.tsv"))
write_tsv(mle_limma, file.path(mle_dir, "de_limma_voom.tsv"))
manifest_mle <- list(
  step = "modern_de", model = "M1MLE", slug = "m1mle", organism = "hsa",
  method = "deseq2/limma",
  effect_description = "Condition: treatment vs control",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  deseq2_contrast = c("Condition", "treatment", "control"),
  limma_effect = "Condition:treatment_vs_control",
  deseq2_coefficient = "Condition_treatment_vs_control",
  deseq2_output_file = "de_deseq2_apeglm.tsv",
  deseq2_shrinkage = list(applied = TRUE, actual = "apeglm", coefficient_sign = 1),
  files = list("de_deseq2_apeglm.tsv", "de_limma_voom.tsv")
)
built_mle <- dc_build_comparison(manifest_mle, mle_dir, th)
assert_true(identical(built_mle$status, "ok") && isTRUE(built_mle$comparison_performed),
            "MLE fixture comparison performed")
ov_ap <- built_mle$overview[built_mle$overview$method_key == "deseq2_apeglm", , drop = FALSE]
assert_true(identical(ov_ap$effect_lfc_column, "log2FoldChange"),
            "apeglm effect_lfc_column remains shrunken log2FoldChange")
assert_true(identical(ov_ap$threshold_lfc_column, "log2FoldChange_MLE"),
            "apeglm threshold_lfc_column is log2FoldChange_MLE")
assert_true(!isTRUE(ov_ap$threshold_lfc_fallback),
            "apeglm with MLE column does not fall back")
# Significance counts follow MLE (G1,G3,G4), not shrunken (G2,G3,G4,G6).
assert_true(identical(ov_ap$n_significant, 3L), "overview n_significant uses MLE")
assert_true(identical(ov_ap$n_significant_up, 2L), "overview up count uses MLE (G1,G3)")
assert_true(identical(ov_ap$n_significant_down, 1L), "overview down count uses MLE (G4)")
pair_mle <- built_mle$pairs[built_mle$pairs$method_key_a == "deseq2_apeglm", , drop = FALSE]
assert_true(nrow(pair_mle) == 1L, "one DESeq2/limma pair in MLE fixture")
assert_true(identical(pair_mle$effect_lfc_column_a, "log2FoldChange") &&
              identical(pair_mle$threshold_lfc_column_a, "log2FoldChange_MLE"),
            "pair table records effect and threshold LFC columns")
assert_true(identical(pair_mle$threshold_lfc_column_b, "logFC") &&
              identical(pair_mle$effect_lfc_column_b, "logFC"),
            "limma pair records logFC for both roles")
assert_true(identical(pair_mle$n_significant_a, 3L), "pair n_significant_a uses MLE")
assert_true(identical(pair_mle$n_significant_b, 4L), "pair n_significant_b from limma")
assert_true(identical(pair_mle$n_both_significant, 3L), "pair overlap uses MLE")
assert_true(identical(pair_mle$n_significant_a_only, 0L), "pair A-only uses MLE (G2 not A-sig)")
assert_true(identical(pair_mle$n_significant_b_only, 1L), "pair B-only is G2")
assert_close(pair_mle$jaccard_significant, 3 / 4, "pair jaccard uses MLE")
assert_close(pair_mle$pearson_log2fc,
             stats::cor(mle_deseq$log2FoldChange, mle_limma$logFC),
             "pair correlation uses shrunken effect LFC")
assert_true(abs(pair_mle$pearson_log2fc -
                  stats::cor(mle_deseq$log2FoldChange_MLE, mle_limma$logFC)) > 1e-6,
            "pair correlation is not silently switched to MLE")
# G7 has opposite signs in DESeq2/limma; MLE |1.2| crosses the LFC cutoff
# while shrunken |0.8| does not, so thresholded disagreement must use MLE.
# G5 is another opposite-sign gene (MLE -0.1 vs limma 0.1) below the cutoff.
assert_true(identical(pair_mle$n_sign_disagreements, 2L),
            "pair sign disagreement count includes G5 and G7")
assert_true(identical(pair_mle$n_shared_at_least_one_abs_lfc_threshold, 5L),
            "thresholded disagreement uses MLE magnitude (G7 crosses cutoff)")
assert_true(identical(pair_mle$n_sign_disagreements_threshold, 1L),
            "thresholded sign disagreement count uses MLE")
dis_mle <- built_mle$disagreements
assert_true(nrow(dis_mle) == 2L && setequal(dis_mle$gene_id, c("G5", "G7")),
            "de_sign_disagreements.tsv uses threshold-scale signs (G5,G7)")
dis_g7 <- dis_mle[dis_mle$gene_id == "G7", , drop = FALSE]
assert_close(dis_g7$lfc_a, 1.2, "disagreement lfc_a is MLE LFC", tol = 1e-12)
assert_close(dis_g7$lfc_b, -0.5, "disagreement lfc_b is limma LFC", tol = 1e-12)
assert_close(dis_g7$lfc_effect_a, 0.8, "disagreement keeps shrunken effect LFC", tol = 1e-12)
assert_true(identical(dis_g7$lfc_a_column, "log2FoldChange_MLE") &&
              identical(dis_g7$lfc_b_column, "logFC"),
            "disagreement records LFC columns used")
assert_true(isTRUE(dis_g7$exceeds_lfc_cutoff),
            "thresholded disagreement flag follows MLE magnitude (|1.2| >= 1)")
assert_true(!isTRUE(dis_g7$both_significant),
            "G7 itself is not significant (padj 0.5)")
dis_g5 <- dis_mle[dis_mle$gene_id == "G5", , drop = FALSE]
assert_true(!isTRUE(dis_g5$exceeds_lfc_cutoff),
            "G5 below LFC cutoff flagged false")
inter_mle <- built_mle$intersections
assert_true(nrow(inter_mle) == 2L, "two MLE-based intersections")
assert_true(identical(inter_mle$set_keys[1L], "deseq2_apeglm & limma_voom") &&
              identical(inter_mle$n_genes[1L], 3L),
            "shared intersection genes follow MLE significance (G1,G3,G4)")
assert_true(identical(inter_mle$set_keys[2L], "limma_voom") &&
              identical(inter_mle$n_genes[2L], 1L),
            "limma-only intersection is G2 under MLE")
assert_true(!"deseq2_apeglm" %in% inter_mle$set_keys[1L] ||
              inter_mle$in_deseq2_apeglm[1L] == 1L, "membership flag present")
assert_true(any(grepl("G2", inter_mle$set_keys) | inter_mle$n_genes[2L] == 1L),
            "G2 not in DESeq2 significant set under MLE")
lfc_cols_mle <- built_mle$lfc_columns
assert_true(identical(lfc_cols_mle$threshold_lfc_column[lfc_cols_mle$method_key == "deseq2_apeglm"],
                      "log2FoldChange_MLE"),
            "lfc_columns table records MLE threshold column")
assert_true(any(built_mle$thresholds_df$parameter == "threshold_lfc_column_policy"),
            "thresholds table documents threshold LFC policy")
assert_true(any(built_mle$thresholds_df$parameter == "effect_lfc_column_policy"),
            "thresholds table documents effect LFC policy")
assert_true(any(built_mle$thresholds_df$parameter == "lfc_column:deseq2_apeglm" &
                  grepl("threshold_lfc_column=log2FoldChange_MLE",
                        built_mle$thresholds_df$value, fixed = TRUE)),
            "thresholds table records actual MLE threshold column per method")
html_mle <- paste(dc_html_report(built_mle, meta), collapse = "\n")
assert_true(grepl("LFC column policy", html_mle, fixed = TRUE),
            "HTML documents LFC column policy")
assert_true(grepl("log2FoldChange_MLE", html_mle, fixed = TRUE),
            "HTML records MLE column usage")

# Explicit missing-MLE fallback warning + manifest/report note.
fb_dir <- file.path(work, "results", "models", "m1fb", "modern")
dir.create(fb_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv(a_df, file.path(fb_dir, "de_deseq2_apeglm.tsv"))
write_tsv(b_df, file.path(fb_dir, "de_limma_voom.tsv"))
warns <- character()
built_fb <- withCallingHandlers(
  dc_build_comparison(manifest_ok, fb_dir, th),
  warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
assert_true(any(grepl("log2FoldChange_MLE", warns, fixed = TRUE)),
            "missing MLE column emits explicit warning")
ov_fb <- built_fb$overview[built_fb$overview$method_key == "deseq2_apeglm", , drop = FALSE]
assert_true(identical(ov_fb$threshold_lfc_column, "log2FoldChange") &&
              isTRUE(ov_fb$threshold_lfc_fallback),
            "fallback recorded in overview")
assert_true(grepl("missing", ov_fb$threshold_lfc_note, fixed = TRUE),
            "fallback reason recorded")
pair_fb <- built_fb$pairs[built_fb$pairs$method_key_a == "deseq2_apeglm", , drop = FALSE]
assert_true(identical(pair_fb$threshold_lfc_column_a, "log2FoldChange") &&
              isTRUE(pair_fb$threshold_lfc_fallback_a),
            "fallback recorded in pair metrics")
assert_true(grepl("log2FoldChange_MLE", pair_fb$threshold_lfc_note_a, fixed = TRUE),
            "fallback note names missing MLE column in pair metrics")

# de_deseq2_mle.tsv uses its own log2FoldChange for both roles, no fallback.
mlefile_dir <- file.path(work, "results", "models", "m1mlefile", "modern")
dir.create(mlefile_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv(a_df, file.path(mlefile_dir, "de_deseq2_mle.tsv"))
write_tsv(b_df, file.path(mlefile_dir, "de_limma_voom.tsv"))
manifest_mlefile <- manifest_mle
manifest_mlefile$files <- list("de_deseq2_mle.tsv", "de_limma_voom.tsv")
manifest_mlefile$deseq2_output_file <- "de_deseq2_mle.tsv"
manifest_mlefile$deseq2_shrinkage <- list(applied = FALSE, actual = "MLE",
                                          method_label = "DESeq2 (MLE log2FC)")
built_mlefile <- dc_build_comparison(manifest_mlefile, mlefile_dir, th)
ov_mf <- built_mlefile$overview[built_mlefile$overview$method_key == "deseq2_mle", , drop = FALSE]
assert_true(identical(ov_mf$threshold_lfc_column, "log2FoldChange") &&
              identical(ov_mf$effect_lfc_column, "log2FoldChange") &&
              !isTRUE(ov_mf$threshold_lfc_fallback),
            "de_deseq2_mle.tsv uses log2FoldChange without fallback")

# Step integration for MLE table: manifest records MLE threshold column.
res_root_mle <- file.path(work, "results_step_mle")
mkdir_mle <- file.path(res_root_mle, "models", "m1mle", "modern")
dir.create(mkdir_mle, recursive = TRUE, showWarnings = FALSE)
write_tsv(mle_deseq, file.path(mkdir_mle, "de_deseq2_apeglm.tsv"))
write_tsv(mle_limma, file.path(mkdir_mle, "de_limma_voom.tsv"))
jsonlite::write_json(
  list(
    step = "modern_de", model = "M1MLE", slug = "m1mle", organism = "hsa",
    method = "deseq2/limma",
    effect_description = "Condition: treatment vs control",
    contrast = list(factor = "Condition", numerator = "treatment",
                    denominator = "control"),
    deseq2_contrast = c("Condition", "treatment", "control"),
    limma_effect = "Condition:treatment_vs_control",
    deseq2_coefficient = "Condition_treatment_vs_control",
    deseq2_output_file = "de_deseq2_apeglm.tsv",
    deseq2_shrinkage = list(applied = TRUE, actual = "apeglm",
                            coefficient_sign = 1),
    files = list("de_deseq2_apeglm.tsv", "de_limma_voom.tsv")
  ),
  file.path(mkdir_mle, "modern_de.manifest.json"),
  auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"
)
args_mle <- c(
  script, "--root", root, "--results-dir", res_root_mle, "--species", "human",
  "--model", "M1MLE", "--slug", "m1mle", "--thresholds-b64", th_b64
)
log_mle <- file.path(work, "step_mle.log")
status_mle <- system2(rscript, vapply(args_mle, shQuote, character(1)),
                      stdout = log_mle, stderr = log_mle)
log_mle_text <- if (file.exists(log_mle)) {
  paste(readLines(log_mle, warn = FALSE), collapse = "\n")
} else ""
assert_true(status_mle == 0L, paste("step_de_comparison.R (MLE) failed:", log_mle_text))
man_mle <- jsonlite::fromJSON(
  file.path(res_root_mle, "models", "m1mle", "de_comparison",
            "de_comparison.manifest.json"),
  simplifyVector = FALSE
)
ap_mle_man <- Filter(function(x) identical(x$method_key, "deseq2_apeglm"),
                     man_mle$lfc_columns)[[1L]]
assert_true(identical(ap_mle_man$threshold_lfc_column, "log2FoldChange_MLE") &&
              !isTRUE(ap_mle_man$threshold_lfc_fallback),
            "step manifest records MLE threshold column without fallback")
assert_true(identical(ap_mle_man$effect_lfc_column, "log2FoldChange"),
            "step manifest records shrunken effect column")
assert_true(grepl("threshold_lfc_column", man_mle$thresholds_definition$significant,
                  fixed = TRUE),
            "step manifest threshold definition references threshold_lfc_column")
assert_true(identical(man_mle$threshold_lfc_column_by_method$deseq2_apeglm,
                      "log2FoldChange_MLE"),
            "step manifest top-level threshold_lfc_column_by_method records MLE")
assert_true(identical(man_mle$effect_lfc_column_by_method$deseq2_apeglm,
                      "log2FoldChange"),
            "step manifest top-level effect_lfc_column_by_method records shrunken LFC")
pair_tsv <- data.table::fread(
  file.path(res_root_mle, "models", "m1mle", "de_comparison", "de_method_pairs.tsv"),
  data.table = FALSE, showProgress = FALSE
)
assert_true(identical(pair_tsv$threshold_lfc_column_a, "log2FoldChange_MLE") &&
              identical(pair_tsv$effect_lfc_column_a, "log2FoldChange"),
            "de_method_pairs.tsv records MLE threshold and shrunken effect columns")
overview_tsv <- data.table::fread(
  file.path(res_root_mle, "models", "m1mle", "de_comparison", "de_method_overview.tsv"),
  data.table = FALSE, showProgress = FALSE
)
assert_true(identical(overview_tsv$threshold_lfc_column[overview_tsv$method_key == "deseq2_apeglm"],
                      "log2FoldChange_MLE"),
            "de_method_overview.tsv records MLE threshold column")
assert_true(identical(overview_tsv$n_significant[overview_tsv$method_key == "deseq2_apeglm"], 3L),
            "de_method_overview.tsv counts significant using MLE")
inter_tsv <- data.table::fread(
  file.path(res_root_mle, "models", "m1mle", "de_comparison", "de_upset_intersections.tsv"),
  data.table = FALSE, showProgress = FALSE
)
assert_true(identical(inter_tsv$n_genes[inter_tsv$set_keys == "deseq2_apeglm & limma_voom"], 3L),
            "de_upset_intersections.tsv uses MLE significance")
# ---- 10b. step integration for descriptive two-sample consensus skip --------
res_root_two <- file.path(work, "results_step_two")
mk_two <- file.path(res_root_two, "models", "m1", "modern")
dir.create(mk_two, recursive = TRUE, showWarnings = FALSE)
write_tsv(data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1, -1),
                     padj = c(NA, NA)),
          file.path(mk_two, "de_log2fc_only.tsv"))
jsonlite::write_json(
  list(step = "modern_de", model = "M1", slug = "m1", organism = "hsa",
       method = "two_sample_log2fc_only", files = list("de_log2fc_only.tsv")),
  file.path(mk_two, "modern_de.manifest.json"),
  auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"
)
args_two <- c(script, "--root", root, "--results-dir", res_root_two,
              "--species", "human", "--model", "M1", "--slug", "m1",
              "--thresholds-b64", th_b64)
log_two <- file.path(work, "step_two.log")
status_two <- system2(rscript, vapply(args_two, shQuote, character(1)),
                      stdout = log_two, stderr = log_two)
log_two_text <- if (file.exists(log_two)) {
  paste(readLines(log_two, warn = FALSE), collapse = "\n")
} else ""
assert_true(status_two == 0L, paste("step_de_comparison.R (two-sample) failed:", log_two_text))
dc_two <- file.path(res_root_two, "models", "m1", "de_comparison")
assert_true(file.exists(file.path(dc_two, "de_consensus.tsv")) &&
            file.exists(file.path(dc_two, "de_consensus_summary.tsv")),
            "descriptive two-sample consensus files written")
cons_two_lines <- readLines(file.path(dc_two, "de_consensus.tsv"), warn = FALSE)
assert_true(length(cons_two_lines) == 1L,
            "descriptive two-sample de_consensus.tsv is header-only (no invented gene rows)")
cons_two_sum <- data.table::fread(file.path(dc_two, "de_consensus_summary.tsv"),
                                  data.table = FALSE, showProgress = FALSE)
assert_true(identical(cons_two_sum$status[1L], "not_applicable"),
            "descriptive two-sample summary status not_applicable")
assert_true(grepl("descriptive two-sample", cons_two_sum$status_reason[1L], fixed = TRUE),
            "descriptive two-sample summary reason explicit")
assert_true(is.na(cons_two_sum$n_genes[1L]) &&
            is.na(cons_two_sum$n_robust_consensus[1L]),
            "descriptive two-sample consensus counts are NA")
man_two <- jsonlite::fromJSON(file.path(dc_two, "de_comparison.manifest.json"),
                              simplifyVector = FALSE)
assert_true(identical(man_two$consensus$status, "not_applicable"),
            "descriptive two-sample manifest consensus status not_applicable")
assert_true(grepl("descriptive two-sample", man_two$consensus$status_reason, fixed = TRUE),
            "descriptive two-sample manifest reason explicit")
assert_true(is.null(man_two$consensus$n_genes),
            "descriptive two-sample manifest n_genes null (not invented)")

# ---- 11. issue #76: four-method consensus/robust DE evidence ----------------
cons_default <- dc_normalize_thresholds(list())
assert_true(isTRUE(cons_default$consensus$enabled),
            "consensus enabled by default")
assert_true(identical(cons_default$consensus$min_methods, 2L),
            "consensus min_methods default 2")
assert_close(cons_default$consensus$padj_cutoff, 0.05,
             "consensus inherits padj_cutoff default")
assert_close(cons_default$consensus$lfc_cutoff, 1.0,
             "consensus inherits lfc_cutoff default")
cons_inherit <- dc_normalize_thresholds(list(
  padj_cutoff = 0.1, lfc_cutoff = 0.5,
  consensus = list(min_methods = 3)
))
assert_close(cons_inherit$consensus$padj_cutoff, 0.1,
             "consensus inherits parent padj_cutoff")
assert_close(cons_inherit$consensus$lfc_cutoff, 0.5,
             "consensus inherits parent lfc_cutoff")
assert_true(identical(cons_inherit$consensus$min_methods, 3L),
            "consensus min_methods override")
cons_override <- dc_normalize_thresholds(list(
  padj_cutoff = 0.1, lfc_cutoff = 0.5,
  consensus = list(enabled = FALSE, min_methods = 1,
                   padj_cutoff = 0.01, lfc_cutoff = 0.25)
))
assert_true(identical(cons_override$consensus$enabled, FALSE),
            "consensus enabled override false")
assert_true(identical(cons_override$consensus$min_methods, 1L),
            "consensus k=1 override")
assert_close(cons_override$consensus$padj_cutoff, 0.01,
             "consensus explicit padj override")
assert_close(cons_override$consensus$lfc_cutoff, 0.25,
             "consensus explicit lfc override")
expect_error(dc_normalize_thresholds(list(consensus = "x")),
             "consensus", "consensus must be mapping")
expect_error(dc_normalize_thresholds(list(consensus = list(unknown = 1))),
             "unknown", "consensus unknown key")
expect_error(dc_normalize_thresholds(list(consensus = list(enabled = "yes"))),
             "consensus.enabled", "consensus enabled must be boolean")
expect_error(dc_normalize_thresholds(list(consensus = list(min_methods = 0))),
             "consensus.min_methods", "consensus k >= 1")
expect_error(dc_normalize_thresholds(list(consensus = list(min_methods = 1.5))),
             "consensus.min_methods", "consensus k integer")
expect_error(dc_normalize_thresholds(list(consensus = list(padj_cutoff = 0))),
             "consensus.padj_cutoff", "consensus padj > 0")
expect_error(dc_normalize_thresholds(list(consensus = list(lfc_cutoff = -1))),
             "consensus.lfc_cutoff", "consensus lfc > 0")
cons_tdf <- dc_thresholds_df(cons_default)
assert_true(all(c("consensus_enabled", "consensus_min_methods",
                  "consensus_rule", "consensus_statuses") %in%
                  cons_tdf$parameter),
            "thresholds table records consensus policy rows")

make_prep_cons <- function(overrides, absent = character()) {
  df <- data.frame(
    gene_id = genes_cons, lfc_threshold = 0.0, lfc = 0.0,
    padj = 0.5, stringsAsFactors = FALSE
  )
  for (g in names(overrides)) {
    i <- match(g, genes_cons)
    vals <- overrides[[g]]
    df$lfc_threshold[i] <- vals[1]
    df$padj[i] <- vals[2]
    df$lfc[i] <- if (length(vals) >= 3L) vals[3] else vals[1]
  }
  if (length(absent)) df <- df[!(df$gene_id %in% absent), , drop = FALSE]
  list(ok = TRUE, df = df)
}
genes_cons <- c(
  "G_robust3", "G_robust2", "G_conflict", "G_disagree", "G_not",
  "G_boundary_padj", "G_boundary_lfc", "G_absent_robust", "G_na",
  "G_tieA", "G_tieB", "G_tieC"
)
cons_methods <- list(
  list(key = "deseq2_apeglm", label = "DESeq2 + apeglm", family = "deseq2",
       estimate_type = "apeglm-shrunken log2FC", is_shrunken = TRUE,
       file = "de_deseq2_apeglm.tsv", lfc_col = "log2FoldChange",
       effect_lfc_column = "log2FoldChange",
       threshold_lfc_column = "log2FoldChange_MLE", padj_col = "padj",
       stat_col = "stat", status = "ok", status_reason = NULL),
  list(key = "limma_voom", label = "limma-voom", family = "limma",
       estimate_type = "limma-voom logFC", is_shrunken = FALSE,
       file = "de_limma_voom.tsv", lfc_col = "logFC",
       effect_lfc_column = "logFC", threshold_lfc_column = "logFC",
       padj_col = "padj", stat_col = "t", status = "ok", status_reason = NULL),
  list(key = "limma_trend", label = "limma-trend", family = "limma",
       estimate_type = "limma-trend logFC", is_shrunken = FALSE,
       file = "de_limma_trend.tsv", lfc_col = "logFC",
       effect_lfc_column = "logFC", threshold_lfc_column = "logFC",
       padj_col = "padj", stat_col = "t", status = "ok", status_reason = NULL),
  list(key = "edger_ql", label = "edgeR QL F-test", family = "edger",
       estimate_type = "edgeR QL logFC", is_shrunken = FALSE,
       file = "de_edger_ql.tsv", lfc_col = "logFC",
       effect_lfc_column = "logFC", threshold_lfc_column = "logFC",
       padj_col = "padj", stat_col = "F", status = "ok", status_reason = NULL)
)
cons_prepared <- list(
  deseq2_apeglm = make_prep_cons(list(
    G_robust3 = c(1.5, 0.001), G_robust2 = c(2.0, 0.01),
    G_conflict = c(1.5, 0.001, 0.5), G_disagree = c(1.5, 0.001),
    G_boundary_padj = c(2.0, 0.05), G_boundary_lfc = c(1.0, 0.01),
    G_absent_robust = c(1.5, 0.001), G_na = c(2.0, NA),
    G_tieA = c(1.0, 0.01), G_tieB = c(1.0, 0.01), G_tieC = c(1.0, 0.01)
  )),
  limma_voom = make_prep_cons(list(
    G_robust3 = c(1.2, 0.002), G_robust2 = c(1.8, 0.02),
    G_conflict = c(1.2, 0.002), G_boundary_padj = c(2.0, 0.05),
    G_boundary_lfc = c(1.0, 0.01), G_absent_robust = c(1.4, 0.002),
    G_na = c(0.2, 0.5), G_tieA = c(1.5, 0.01),
    G_tieB = c(3.0, 0.01), G_tieC = c(1.5, 0.01)
  )),
  limma_trend = make_prep_cons(list(
    G_robust3 = c(1.1, 0.003), G_conflict = c(-1.3, 0.003),
    G_boundary_padj = c(2.0, 0.05)
  ), absent = "G_absent_robust"),
  edger_ql = make_prep_cons(list(
    G_robust3 = c(0.2, 0.5), G_boundary_padj = c(2.0, 0.05)
  ), absent = "G_absent_robust")
)
dir_ok_dummy <- list(status = "ok", reason = NULL,
                     effect_description = "Condition: A vs B")
th_k2 <- dc_normalize_thresholds(list(
  padj_cutoff = 0.05, lfc_cutoff = 1.0,
  consensus = list(enabled = TRUE, min_methods = 2)
))
cc <- dc_compute_consensus(cons_methods, cons_prepared, dir_ok_dummy, th_k2,
                           model_slug = "m1", model_name = "M1")
assert_true(identical(cc$status, "ok"), "consensus computed status ok")
assert_true(nrow(cc$genes) == length(genes_cons), "consensus covers gene universe")
assert_true(all(c("m_threshold_lfc_deseq2_apeglm",
                  "m_effect_lfc_deseq2_apeglm",
                  "m_padj_deseq2_apeglm",
                  "m_significant_deseq2_apeglm",
                  "m_direction_deseq2_apeglm",
                  "m_evidence_status_deseq2_apeglm",
                  "m_evidence_reason_deseq2_apeglm",
                  "m_threshold_lfc_edger_ql") %in% names(cc$genes)),
            "per-method consensus evidence columns present")
cg <- function(id) cc$genes[cc$genes$gene_id == id, , drop = FALSE]
g_r3 <- cg("G_robust3")
assert_true(identical(g_r3$consensus_status, "robust_consensus") &&
            identical(g_r3$consensus_direction, "up"),
            "3 same-direction significant methods -> robust up (k=2)")
assert_true(identical(as.integer(g_r3$n_methods_available), 4L) &&
            identical(as.integer(g_r3$n_methods_significant), 3L) &&
            identical(as.integer(g_r3$n_methods_agreeing), 3L),
            "robust3 counts")
assert_close(g_r3$min_padj, 0.001, "robust3 min_padj")
assert_close(g_r3$max_abs_log2fc, 1.5, "robust3 max_abs_log2fc")
assert_close(g_r3$consensus_score, 3 / 4, "robust3 consensus_score")
g_r2 <- cg("G_robust2")
assert_true(identical(g_r2$consensus_status, "robust_consensus"),
            "exactly k=2 same-direction methods -> robust")
g_cf <- cg("G_conflict")
assert_true(identical(g_cf$consensus_status, "direction_conflict") &&
            identical(g_cf$consensus_direction, "mixed"),
            "opposite significant directions -> direction_conflict")
assert_true(identical(as.integer(g_cf$n_methods_significant_up), 2L) &&
            identical(as.integer(g_cf$n_methods_significant_down), 1L),
            "conflict up/down counts")
assert_close(g_cf$m_threshold_lfc_deseq2_apeglm, 1.5,
             "consensus uses threshold_lfc_column for significance")
assert_close(g_cf$m_effect_lfc_deseq2_apeglm, 0.5,
             "consensus records effect LFC separately")
assert_true(isTRUE(g_cf$m_significant_deseq2_apeglm),
            "conflict threshold-scale significance TRUE despite smaller effect LFC")
g_d1 <- cg("G_disagree")
assert_true(identical(g_d1$consensus_status, "method_disagreement") &&
            identical(g_d1$consensus_direction, "none"),
            "single significant method below k=2 -> method_disagreement")
g_not <- cg("G_not")
assert_true(identical(g_not$consensus_status, "not_significant"),
            "no significant method -> not_significant")
g_bp <- cg("G_boundary_padj")
assert_true(identical(g_bp$consensus_status, "not_significant") &&
            identical(g_bp$m_significant_deseq2_apeglm, FALSE),
            "padj == padj_cutoff is not significant (strict <)")
g_bl <- cg("G_boundary_lfc")
assert_true(identical(g_bl$consensus_status, "robust_consensus") &&
            identical(g_bl$m_significant_deseq2_apeglm, TRUE) &&
            identical(g_bl$m_significant_limma_trend, FALSE),
            "|lfc| == lfc_cutoff is significant (>=), below cutoff is not")
g_ab <- cg("G_absent_robust")
assert_true(identical(g_ab$consensus_status, "robust_consensus") &&
            identical(as.integer(g_ab$n_methods_available), 4L),
            "gene absent from two usable method tables still robust from 2 present")
assert_true(identical(g_ab$m_evidence_status_limma_trend, "gene_absent") &&
            identical(g_ab$m_significant_limma_trend, FALSE),
            "gene_absent evidence status explicit and not significant")
g_na <- cg("G_na")
assert_true(identical(g_na$consensus_status, "not_significant") &&
            identical(g_na$m_evidence_status_deseq2_apeglm, "non_finite"),
            "non-finite padj recorded explicitly")
assert_true(identical(g_na$m_evidence_reason_deseq2_apeglm,
                      "non-finite threshold_lfc_column or padj"),
            "non-finite reason explicit")
# deterministic rank tie-breaking: n_agreeing desc, min_padj asc,
# max_abs desc, gene_id asc
r_tieB <- cg("G_tieB")$consensus_rank
r_tieA <- cg("G_tieA")$consensus_rank
r_tieC <- cg("G_tieC")$consensus_rank
r_r2 <- cg("G_robust2")$consensus_rank
assert_true(r_tieB < r_r2 && r_r2 < r_tieA && r_tieA < r_tieC,
            "consensus_rank tie-breaking deterministic (n_agree, min_padj, max_abs, gene_id)")
assert_true(identical(cc$genes$consensus_rank, seq_len(nrow(cc$genes))),
            "consensus_rank is stable 1..n in output order")
assert_true(identical(as.integer(cc$summary$n_genes), length(genes_cons)) &&
            identical(as.integer(cc$summary$n_robust_consensus), 7L) &&
            identical(as.integer(cc$summary$n_direction_conflict), 1L) &&
            identical(as.integer(cc$summary$n_method_disagreement), 1L) &&
            identical(as.integer(cc$summary$n_not_significant), 3L) &&
            identical(as.integer(cc$summary$n_insufficient_methods), 0L),
            "consensus summary counts by status")
assert_true(identical(as.integer(cc$summary$n_robust_consensus_up), 7L),
            "consensus summary up count")

# k = 1: any single same-direction significant method is robust
th_k1 <- dc_normalize_thresholds(list(consensus = list(min_methods = 1)))
cc_k1 <- dc_compute_consensus(cons_methods, cons_prepared, dir_ok_dummy, th_k1)
assert_true(identical(
  cc_k1$genes$consensus_status[cc_k1$genes$gene_id == "G_disagree"], "robust_consensus"),
  "k=1 single significant method -> robust_consensus")
assert_true(identical(
  cc_k1$genes$consensus_status[cc_k1$genes$gene_id == "G_conflict"], "direction_conflict"),
  "k=1 still direction_conflict when opposite directions significant")
# k = 3: needs 3 same-direction significant methods; N=4
th_k3 <- dc_normalize_thresholds(list(consensus = list(min_methods = 3)))
cc_k3 <- dc_compute_consensus(cons_methods, cons_prepared, dir_ok_dummy, th_k3)
assert_true(identical(
  cc_k3$genes$consensus_status[cc_k3$genes$gene_id == "G_robust3"], "robust_consensus"),
  "k=3 robust with 3 agreeing methods")
assert_true(identical(
  cc_k3$genes$consensus_status[cc_k3$genes$gene_id == "G_robust2"], "method_disagreement"),
  "k=3 two agreeing methods -> method_disagreement")
# missing method excluded from N and never counted as agreement
cons_methods_missing <- cons_methods
cons_methods_missing[[4]]$status <- "missing"
cons_methods_missing[[4]]$status_reason <- "de_edger_ql.tsv is not declared in modern_de manifest"
cons_prepared_missing <- cons_prepared
cons_prepared_missing$edger_ql <- NULL
cc_miss <- dc_compute_consensus(cons_methods_missing, cons_prepared_missing,
                                dir_ok_dummy, th_k2)
assert_true(identical(cc_miss$status, "ok"), "consensus ok with one missing method")
assert_true(identical(as.integer(cc_miss$summary$n_methods_usable), 3L) &&
            identical(as.integer(cc_miss$summary$n_methods_missing), 1L) &&
            identical(cc_miss$summary$missing_methods, "edger_ql") &&
            identical(cc_miss$summary$usable_methods,
                      "deseq2_apeglm;limma_voom;limma_trend"),
            "missing method excluded from N and recorded in summary")
m_r2 <- cc_miss$genes[cc_miss$genes$gene_id == "G_robust2", , drop = FALSE]
assert_true(identical(m_r2$consensus_status, "robust_consensus") &&
            identical(as.integer(m_r2$n_methods_available), 3L) &&
            identical(m_r2$m_evidence_status_edger_ql, "method_missing") &&
            identical(m_r2$m_significant_edger_ql, FALSE) &&
            grepl("not declared", m_r2$m_evidence_reason_edger_ql, fixed = TRUE),
            "missing method never counted as agreement; explicit evidence status/reason")
assert_true(identical(m_r2$missing_methods, "edger_ql"),
            "per-gene missing_methods column explicit")
# insufficient methods when N < k
cons_methods_two <- cons_methods_missing[1:2]
cons_methods_two[[2]]$key <- "limma_voom"
th_k3_two <- dc_normalize_thresholds(list(consensus = list(min_methods = 3)))
prep_two <- list(deseq2_apeglm = cons_prepared$deseq2_apeglm,
                 limma_voom = cons_prepared$limma_voom)
cc_ins <- dc_compute_consensus(cons_methods_two, prep_two, dir_ok_dummy, th_k3_two)
assert_true(all(cc_ins$genes$consensus_status == "insufficient_methods"),
            "N < k marks all genes insufficient_methods")
assert_true(all(cc_ins$genes$consensus_direction == "none"),
            "insufficient_methods consensus_direction none")
assert_true(identical(as.integer(cc_ins$summary$n_insufficient_methods),
                      nrow(cc_ins$genes)),
            "summary counts insufficient_methods")
# disabled consensus -> explicit disabled status, no invented values
th_disabled <- dc_normalize_thresholds(list(
  consensus = list(enabled = FALSE, min_methods = 2)
))
cc_dis <- dc_compute_consensus(cons_methods, cons_prepared, dir_ok_dummy, th_disabled)
assert_true(identical(cc_dis$status, "disabled") &&
            nrow(cc_dis$genes) == 0L &&
            identical(cc_dis$summary$status, "disabled") &&
            is.na(cc_dis$summary$n_genes) &&
            is.na(cc_dis$summary$n_robust_consensus),
            "disabled consensus explicit status and NA counts")
# MLE threshold semantics in consensus for existing MLE fixture
cons_mle <- built_mle$consensus
assert_true(identical(cons_mle$status, "ok"), "MLE fixture consensus computed")
assert_true(identical(as.integer(cons_mle$summary$n_methods_usable), 2L) &&
            identical(cons_mle$summary$missing_methods, "limma_trend;edger_ql"),
            "MLE fixture consensus N=2 and missing methods recorded")
mle_g2 <- cons_mle$genes[cons_mle$genes$gene_id == "G2", , drop = FALSE]
assert_true(identical(mle_g2$consensus_status, "method_disagreement"),
            "MLE fixture G2 disagreement (DESeq2 MLE non-sig, limma sig)")
assert_close(mle_g2$m_threshold_lfc_deseq2_apeglm, -0.4,
             "consensus DESeq2 threshold LFC uses MLE column")
assert_close(mle_g2$m_effect_lfc_deseq2_apeglm, -1.5,
             "consensus DESeq2 effect LFC keeps shrunken column")
mle_g1 <- cons_mle$genes[cons_mle$genes$gene_id == "G1", , drop = FALSE]
assert_true(identical(mle_g1$consensus_status, "robust_consensus") &&
            identical(mle_g1$consensus_direction, "up"),
            "MLE fixture G1 robust up")
# HTML includes consensus rule/status/table and caveat
html_cons <- paste(dc_html_report(built, meta), collapse = "\n")
assert_true(grepl("Four-method consensus", html_cons, fixed = TRUE),
            "HTML renders consensus section")
assert_true(grepl("Consensus caveat", html_cons, fixed = TRUE) &&
            grepl("not independent validation", html_cons, fixed = TRUE),
            "HTML consensus caveat states same-sample methods are not independent validation")
assert_true(grepl("de_consensus.tsv", html_cons, fixed = TRUE) &&
            grepl("de_consensus_summary.tsv", html_cons, fixed = TRUE),
            "HTML references consensus output files")
assert_true(grepl("insufficient_methods", html_cons, fixed = TRUE),
            "HTML documents consensus status names/rule")

# ---- 12. per-model override thresholds/provenance manifest contract (#92) ----
th_ov_json <- jsonlite::toJSON(
  list(padj_cutoff = 0.02, lfc_cutoff = 0.5, max_upset_intersections = 20,
       consensus = list(enabled = TRUE, min_methods = 3, padj_cutoff = 0.01)),
  auto_unbox = TRUE, null = "null"
)
th_ov_b64 <- base64enc::base64encode(charToRaw(as.character(th_ov_json)))
ov_payload <- list(
  configured = TRUE, model = "m1", whitelist_version = 1L,
  whitelist_sha256 = strrep("e", 64),
  overrides = list(
    de_comparison = list(
      padj_cutoff = 0.02, lfc_cutoff = 0.5,
      consensus = list(enabled = TRUE, min_methods = 3L, padj_cutoff = 0.01)
    )
  ),
  applied_overrides = list(
    de_comparison.padj_cutoff = 0.02,
    de_comparison.lfc_cutoff = 0.5,
    de_comparison.consensus.min_methods = 3L,
    de_comparison.consensus.padj_cutoff = 0.01
  ),
  effective_config = list(
    de_comparison = list(
      padj_cutoff = 0.02, lfc_cutoff = 0.5, max_upset_intersections = 20L,
      consensus = list(enabled = TRUE, min_methods = 3L, padj_cutoff = 0.01,
                       lfc_cutoff = 0.5)
    )
  ),
  diff = list(
    de_comparison.padj_cutoff = list(base = 0.05, effective = 0.02)
  ),
  changed_keys = list("de_comparison.padj_cutoff", "de_comparison.lfc_cutoff"),
  effective_config_sha256 = strrep("a", 64),
  base_config_sha256 = strrep("b", 64),
  override_sha256 = strrep("c", 64),
  provenance_sha256 = strrep("d", 64),
  warnings = list()
)
ov_json <- jsonlite::toJSON(ov_payload, auto_unbox = TRUE, null = "null")
ov_b64 <- base64enc::base64encode(charToRaw(as.character(ov_json)))
args_ov <- c(
  script, "--root", root, "--results-dir", res_root, "--species", "human",
  "--model", "M1", "--slug", "m1",
  "--thresholds-b64", th_ov_b64,
  "--model-overrides-b64", ov_b64
)
log_ov <- file.path(work, "step_overrides.log")
status_ov <- system2(rscript, vapply(args_ov, shQuote, character(1)),
                     stdout = log_ov, stderr = log_ov)
log_ov_text <- if (file.exists(log_ov)) {
  paste(readLines(log_ov, warn = FALSE), collapse = "\n")
} else ""
assert_true(status_ov == 0L,
            paste("step_de_comparison.R overrides run failed:", log_ov_text))
man_ov <- jsonlite::fromJSON(file.path(dc_out, "de_comparison.manifest.json"),
                             simplifyVector = FALSE)
assert_close(as.numeric(man_ov$thresholds$padj_cutoff), 0.02,
             "override padj_cutoff applied")
assert_close(as.numeric(man_ov$thresholds$lfc_cutoff), 0.5,
             "override lfc_cutoff applied")
assert_true(identical(as.integer(man_ov$consensus$thresholds$min_methods), 3L),
            "override consensus.min_methods applied")
assert_close(as.numeric(man_ov$consensus$thresholds$padj_cutoff), 0.01,
             "override consensus.padj_cutoff applied")
assert_true(isTRUE(man_ov$model_overrides$configured) &&
            identical(man_ov$model_overrides$effective_config_sha256,
                      strrep("a", 64)),
            "de_comparison manifest records model_overrides provenance")

log_msg("test_de_comparison", "All DE comparison tests passed")
