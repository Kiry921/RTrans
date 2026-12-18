#!/usr/bin/env Rscript
# Integration tests for the cross_model step (workflow/scripts/step_cross_model.R).
# Runs on synthetic results trees without Bioconductor packages; covers mixed
# inferential/descriptive/unavailable models, missing values, separations,
# opposite direction flags, single/empty model sets and a 30-model study.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_cross_model.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
step_script <- file.path(root, "workflow", "scripts", "step_cross_model.R")
source(file.path(root, "workflow", "scripts", "cross_model.R"))
stopifnot(file.exists(step_script))

for (pkg in c("jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

b64_json <- function(x) {
  json <- jsonlite::toJSON(x, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(json)))
}

write_tsv <- function(df, path) {
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA")
}

run_cross <- function(work, results_dir, models = NULL, cfg = NULL,
                      species = "human") {
  log_file <- file.path(work, paste0("cross_model_", format(Sys.time(), "%H%M%OS6"), ".log"))
  out_dir <- file.path(results_dir, "cross_model")
  args <- c(step_script, "--root", root, "--results-dir", results_dir,
            "--out-dir", out_dir, "--species", species)
  if (!is.null(models)) args <- c(args, "--models-b64", b64_json(models))
  if (!is.null(cfg)) args <- c(args, "--cross-model-b64", b64_json(cfg))
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text, out = out_dir, results = results_dir)
}

read_out_manifest <- function(out) {
  jsonlite::fromJSON(file.path(out, "cross_model.manifest.json"), simplifyVector = FALSE)
}

add_model <- function(results_dir, slug, model_name, method, de_df, de_file,
                      gs_df = NULL, gs_file = NULL, extra = list(),
                      write_de = TRUE, manifest_extra = list(), declared_only = character()) {
  modern_dir <- file.path(results_dir, "models", slug, "modern")
  dir.create(modern_dir, recursive = TRUE, showWarnings = FALSE)
  files <- character()
  if (write_de) {
    write_tsv(de_df, file.path(modern_dir, de_file))
    files <- c(files, de_file)
  }
  if (length(declared_only)) files <- c(files, declared_only)
  if (!is.null(gs_df) && !is.null(gs_file)) {
    write_tsv(gs_df, file.path(modern_dir, gs_file))
    files <- c(files, gs_file)
  }
  sizes <- list()
  for (fn in files) sizes[[fn]] <- as.numeric(file.info(file.path(modern_dir, fn))$size)
  payload <- c(list(
    step = "modern_de", model = model_name, slug = slug, organism = "hsa",
    method = method, files = as.list(files), file_sizes = sizes
  ), extra, manifest_extra)
  jsonlite::write_json(payload, file.path(modern_dir, "modern_de.manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null")
}

# ---- 1. configuration helpers ----------------------------------------------
cfg_default <- cm_merge_config(NULL)
assert_true(cfg_default$padj_threshold == 0.05, "default padj threshold")
assert_true(cfg_default$lfc_threshold == 1.0, "default lfc threshold")
cfg_custom <- cm_merge_config(list(padj_threshold = 0.1, similarity_method = "pearson",
                                   top_genes = 12, gene_cluster_k = 3))
assert_true(cfg_custom$padj_threshold == 0.1 && cfg_custom$similarity_method == "pearson" &&
              cfg_custom$top_genes == 12L && cfg_custom$gene_cluster_k == 3L,
            "cross_model config merge")
bad_cfg <- tryCatch({ cm_merge_config(list(unknown = 1)); FALSE }, error = function(e) TRUE)
assert_true(bad_cfg, "unknown cross_model key rejected")

work <- tempfile("rtrans_cross_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- 2. mixed models: inferential + descriptive + unavailable --------------
res_mix <- file.path(work, "results_mix")
de_a <- data.frame(
  gene_id = c("G1", "G2", "G3", "G4", "G5", "G6"),
  log2FoldChange = c(2.0, -1.5, 0.2, NA, 1.2, -0.1),
  padj = c(0.01, 0.02, 0.5, NA, 0.03, 0.8),
  symbol = c("A1", "A2", "", "A4", "", ""),
  stringsAsFactors = FALSE
)
gs_a <- data.frame(
  pathway = c("P1", "P2"), pathway_name = c("Pathway one", "Pathway two"),
  NES = c(2.0, -1.5), padj = c(0.01, 0.03), stringsAsFactors = FALSE
)
add_model(res_mix, "m_a", "Model A", "deseq2/limma", de_a, "de_deseq2_apeglm.tsv",
          gs_a, "fgsea_H.tsv",
          extra = list(
            deseq2_output_file = "de_deseq2_apeglm.tsv",
            deseq2_shrinkage = list(method_label = "DESeq2 + apeglm",
                                    applied = TRUE, output_file = "de_deseq2_apeglm.tsv",
                                    estimate = "apeglm-shrunk log2FC"),
            contrast = list(factor = "Condition", numerator = "treatment",
                            denominator = "control"),
            effect_description = "Condition: treatment vs control"
          ))
de_b <- data.frame(
  gene_id = c("G1", "G2", "G3", "G4", "G5"),
  logFC = c(1.8, -1.4, 0.3, NA, 1.5),
  padj = c(0.02, 0.01, 0.4, NA, 0.04),
  stringsAsFactors = FALSE
)
gs_b <- data.frame(
  pathway = c("P1", "P3"), pathway_name = c("Pathway one", "Pathway three"),
  NES = c(1.5, 0.8), padj = c(0.02, 0.2), stringsAsFactors = FALSE
)
add_model(res_mix, "m_b", "Model B", "deseq2/limma", de_b, "de_limma_voom.tsv",
          gs_b, "fgsea_H.tsv",
          extra = list(
            limma_effect = "Condition:control_vs_treatment",
            contrast = list(factor = "Condition", numerator = "control",
                            denominator = "treatment"),
            effect_description = "Condition: control vs treatment"
          ))
de_c <- data.frame(
  gene_id = c("G1", "G2", "G5"),
  log2FoldChange = c(2.1, -1.6, 1.1),
  stringsAsFactors = FALSE
)
add_model(res_mix, "m_c", "Model C", "two_sample_log2fc_only", de_c,
          "de_log2fc_only.tsv",
          extra = list(
            two_sample_groups = list(denominator = "control", numerator = "treatment"),
            effect_description = "descriptive log2FC: treatment vs control (no p-values)"
          ))
# m_d: missing manifest entirely
# m_e: manifest declares a DE file that is missing on disk
add_model(res_mix, "m_e", "Model E", "deseq2/limma",
          data.frame(gene_id = "G1", log2FoldChange = 1, padj = 0.01),
          "de_deseq2_apeglm.tsv", write_de = FALSE,
          declared_only = "de_deseq2_apeglm.tsv",
          extra = list(deseq2_output_file = "de_deseq2_apeglm.tsv",
                       contrast = list(factor = "Condition", numerator = "treatment",
                                       denominator = "control")))
de_f <- data.frame(
  gene_id = c("G1", "G6", "G7"),
  logFC = c(1.2, 0.5, -1.8),
  padj = c(0.03, 0.2, 0.01),
  stringsAsFactors = FALSE
)
add_model(res_mix, "m_f", "Model F", "deseq2/limma", de_f, "de_limma_trend.tsv",
          extra = list(
            limma_effect = "Condition:treatment_vs_control",
            effect_description = "Condition: treatment vs control"
          ))
models_mix <- list(
  list(name = "Model A", slug = "m_a"),
  list(name = "Model B", slug = "m_b"),
  list(name = "Model C", slug = "m_c"),
  list(name = "Model D", slug = "m_d"),
  list(name = "Model E", slug = "m_e"),
  list(name = "Model F", slug = "m_f")
)
cfg_test <- list(padj_threshold = 0.05, lfc_threshold = 1.0, top_genes = 10L,
                 max_intersections = 5L, min_common_genes = 2L,
                 similarity_method = "spearman",
                 cluster_correlation_threshold = 0.5, gene_cluster_k = 2L)
r_mix <- run_cross(work, res_mix, models_mix, cfg_test)
assert_true(r_mix$status == 0L, paste("mixed run status:", r_mix$status, "\n", r_mix$log))
out <- r_mix$out
must_files <- c(
  "model_summary.tsv", "gene_effect_long.tsv",
  "gene_effect_matrix_inferential.tsv", "gene_effect_matrix_descriptive.tsv",
  "geneset_nes_matrix.tsv", "geneset_padj_matrix.tsv",
  "significant_genes.tsv", "intersection_summary.tsv", "pairwise_overlap.tsv",
  "similarity_inferential.tsv", "similarity_matrix_inferential.tsv",
  "cluster_models_inferential.tsv", "similarity_descriptive.tsv",
  "similarity_matrix_descriptive.tsv", "cluster_models_descriptive.tsv",
  "cluster_genes_inferential.tsv", "warnings.tsv", "cross_model.html",
  "plots/gene_heatmap_inferential.png", "plots/gene_heatmap_descriptive.png",
  "plots/geneset_nes_heatmap.png", "plots/similarity_inferential.png",
  "plots/model_dendrogram_inferential.png", "plots/intersections.png",
  "cross_model.manifest.json"
)
for (fn in must_files) {
  p <- file.path(out, fn)
  assert_true(file.exists(p) && file.info(p)$size > 0, paste("missing/empty output:", fn))
}
man_mix <- read_out_manifest(out)
assert_true(startsWith(man_mix$status, "partial"), "mixed status partial")
assert_true(man_mix$n_models_configured == 6L, "6 configured models")
assert_true(man_mix$n_models_inferential == 3L, "3 inferential models")
assert_true(man_mix$n_models_descriptive == 1L, "1 descriptive model")
assert_true(man_mix$n_models_unavailable == 2L, "2 unavailable models")
assert_true(isTRUE(man_mix$descriptive_separated), "descriptive_separated flag")
listed <- unlist(man_mix$files)
for (fn in listed) {
  assert_true(file.exists(file.path(out, fn)), paste("manifest file missing:", fn))
}
assert_true(all(setdiff(must_files, "cross_model.manifest.json") %in% listed),
            "all expected data/plot files listed in manifest")
warnings_mix <- man_mix$warnings
warn_codes <- vapply(warnings_mix, function(w) as.character(w$warning_code), character(1))
assert_true("opposite_contrast_direction" %in% warn_codes, "opposite direction warning")
assert_true("missing_manifest" %in% warn_codes, "missing manifest warning")
assert_true("missing_de_table" %in% warn_codes, "missing DE table warning")
assert_true("geneset_unavailable" %in% warn_codes, "geneset unavailable warning")
assert_true("descriptive_models_separated" %in% warn_codes, "descriptive separation warning")

ms <- utils::read.delim(file.path(out, "model_summary.tsv"), check.names = FALSE,
                        stringsAsFactors = FALSE, na.strings = "NA")
assert_true(identical(ms$model_class[match("m_a", ms$slug)], "inferential"), "m_a inferential")
assert_true(identical(ms$model_class[match("m_b", ms$slug)], "inferential"), "m_b inferential")
assert_true(identical(ms$model_class[match("m_f", ms$slug)], "inferential"), "m_f inferential")
assert_true(identical(ms$model_class[match("m_c", ms$slug)], "descriptive"), "m_c descriptive")
assert_true(identical(ms$model_class[match("m_d", ms$slug)], "unavailable"), "m_d unavailable")
assert_true(identical(ms$model_class[match("m_e", ms$slug)], "unavailable"), "m_e unavailable")
assert_true(identical(ms$effect_units[match("m_a", ms$slug)], "log2FC"), "m_a effect units")
assert_true(grepl("treatment_vs_control", ms$direction[match("m_a", ms$slug)]), "m_a direction")
assert_true(grepl("m_a", ms$contrast_reversed_of[match("m_b", ms$slug)]) &&
              grepl("m_b", ms$contrast_reversed_of[match("m_a", ms$slug)]),
            "opposite direction pair recorded")
assert_true(grepl("not applicable", ms$significance_status[match("m_c", ms$slug)]),
            "descriptive significance not applicable")
assert_true(grepl("skipped", ms$geneset_status[match("m_f", ms$slug)]),
            "m_f geneset skipped")
assert_true(grepl("missing", ms$reason[match("m_e", ms$slug)]), "m_e missing DE reason")

gi <- utils::read.delim(file.path(out, "gene_effect_matrix_inferential.tsv"),
                        check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA")
assert_true(identical(names(gi), c("gene_id", "m_a", "m_b", "m_f")),
            paste("inferential matrix columns:", paste(names(gi), collapse = ",")))
assert_true(!("m_c" %in% names(gi)), "descriptive model excluded from inferential matrix")
assert_true(isTRUE(all.equal(gi[gi$gene_id == "G6", "m_a"], -0.1)) &&
              is.na(gi[gi$gene_id == "G6", "m_b"]),
            "missing gene stays NA in inferential matrix")
assert_true(is.na(gi[gi$gene_id == "G4", "m_a"]), "NA effect stays NA")
gd <- utils::read.delim(file.path(out, "gene_effect_matrix_descriptive.tsv"),
                        check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA")
assert_true(identical(names(gd), c("gene_id", "m_c")),
            paste("descriptive matrix columns:", paste(names(gd), collapse = ",")))
assert_true(isTRUE(all.equal(gd[gd$gene_id == "G5", "m_c"], 1.1)),
            "descriptive matrix value")

gs_nes <- utils::read.delim(file.path(out, "geneset_nes_matrix.tsv"), check.names = FALSE,
                            stringsAsFactors = FALSE, na.strings = "NA")
assert_true(identical(names(gs_nes), c("gene_set", "m_a", "m_b")),
            paste("geneset matrix columns:", paste(names(gs_nes), collapse = ",")))
assert_true(is.na(gs_nes[gs_nes$gene_set == "P3", "m_a"]) &&
              isTRUE(all.equal(gs_nes[gs_nes$gene_set == "P3", "m_b"], 0.8)),
            "geneset missing values stay NA")
assert_true(startsWith(man_mix$geneset_status, "partial"), "geneset status partial")

sig <- utils::read.delim(file.path(out, "significant_genes.tsv"), check.names = FALSE,
                         stringsAsFactors = FALSE)
assert_true(nrow(sig) > 0L, "significant genes not empty")
assert_true(!("m_c" %in% sig$model_slug), "descriptive model absent from significant genes")
assert_true(all(c("m_a", "m_b", "m_f") %in% sig$model_slug), "inferential models significant")
ints <- utils::read.delim(file.path(out, "intersection_summary.tsv"), check.names = FALSE,
                          stringsAsFactors = FALSE)
p123 <- ints[ints$pattern == "m_a;m_b;m_f", , drop = FALSE]
assert_true(nrow(p123) == 1L && p123$n_genes == 1L && p123$genes == "G1",
            "intersection pattern m_a;m_b;m_f = G1")
pw <- utils::read.delim(file.path(out, "pairwise_overlap.tsv"), check.names = FALSE,
                        stringsAsFactors = FALSE)
ab <- pw[(pw$model_a_slug == "m_a" & pw$model_b_slug == "m_b") |
           (pw$model_a_slug == "m_b" & pw$model_b_slug == "m_a"), , drop = FALSE]
assert_true(nrow(ab) == 1L && ab$overlap == 3L && isTRUE(all.equal(ab$jaccard, 1)), "pairwise overlap m_a/m_b")

sim <- utils::read.delim(file.path(out, "similarity_inferential.tsv"), check.names = FALSE,
                         stringsAsFactors = FALSE, na.strings = "NA")
ab_sim <- sim[(sim$model_a_slug == "m_a" & sim$model_b_slug == "m_b") |
                (sim$model_a_slug == "m_b" & sim$model_b_slug == "m_a"), , drop = FALSE]
assert_true(nrow(ab_sim) == 1L && ab_sim$n_common_genes == 4L &&
              ab_sim$status == "ok" && is.finite(ab_sim$correlation), "similarity m_a/m_b")
sim_desc <- utils::read.delim(file.path(out, "similarity_descriptive.tsv"),
                              check.names = FALSE, stringsAsFactors = FALSE)
assert_true(nrow(sim_desc) == 0L, "single descriptive model has no pairs")
assert_true(startsWith(man_mix$similarity_status$descriptive, "skipped"),
            "descriptive similarity status skipped")
clus <- utils::read.delim(file.path(out, "cluster_models_inferential.tsv"),
                          check.names = FALSE, stringsAsFactors = FALSE)
assert_true(nrow(clus) == 3L, "3 model cluster rows")
assert_true(startsWith(man_mix$gene_cluster_status, "skipped"),
            "gene cluster skipped with only one complete gene across all models")
html <- paste(readLines(file.path(out, "cross_model.html"), warn = FALSE), collapse = "\n")
assert_true(grepl("Separation rule", html) && grepl("descriptive", html),
            "HTML documents separation rule")

# ---- 3. single model --------------------------------------------------------
res_one <- file.path(work, "results_one")
add_model(res_one, "only", "Only model", "deseq2/limma",
          data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1.5, -1.2),
                     padj = c(0.01, 0.04), stringsAsFactors = FALSE),
          "de_limma_voom.tsv",
          extra = list(contrast = list(factor = "Condition", numerator = "treatment",
                                       denominator = "control")))
r_one <- run_cross(work, res_one, list(list(name = "Only model", slug = "only")), cfg_test)
assert_true(r_one$status == 0L, paste("single model run was expected to succeed; log: ", r_one$log))
man_one <- read_out_manifest(r_one$out)
assert_true(man_one$n_models_inferential == 1L && man_one$n_models_unavailable == 0L,
            "single model counts")
assert_true(startsWith(man_one$similarity_status$inferential, "skipped"),
            "single model similarity skipped")
assert_true(startsWith(man_one$cluster_status$inferential, "skipped"),
            "single model cluster skipped")
assert_true(file.exists(file.path(r_one$out, "cross_model.html")), "single model HTML")

# ---- 4. empty model set -----------------------------------------------------
res_empty <- file.path(work, "results_empty")
dir.create(file.path(res_empty, "models"), recursive = TRUE, showWarnings = FALSE)
r_empty <- run_cross(work, res_empty, list(), cfg_test)
assert_true(r_empty$status == 0L, paste("empty run status:", r_empty$status, "\n", r_empty$log))
man_empty <- read_out_manifest(r_empty$out)
assert_true(startsWith(man_empty$status, "empty"), "empty status explicit")
assert_true(man_empty$n_models_configured == 0L, "0 configured models")
empty_warn <- vapply(man_empty$warnings, function(w) as.character(w$warning_code), character(1))
assert_true("no_models_configured" %in% empty_warn, "empty models warning")
em <- utils::read.delim(file.path(r_empty$out, "gene_effect_matrix_inferential.tsv"),
                        check.names = FALSE, stringsAsFactors = FALSE)
assert_true(nrow(em) == 0L && identical(names(em), "gene_id"), "empty matrix header")

# ---- 5. large model set (30 models) ----------------------------------------
res_big <- file.path(work, "results_big")
set.seed(123)
n_genes_big <- 20L
genes_big <- sprintf("B%02d", seq_len(n_genes_big))
models_big <- list()
for (i in seq_len(30L)) {
  slug <- sprintf("model_%02d", i)
  eff <- round(sin((seq_len(n_genes_big) + i) / 3) * (1 + i / 20), 4)
  eff[abs(eff) < 0.35] <- ifelse(eff[abs(eff) < 0.35] >= 0, 0.4, -0.4)
  padj <- ifelse(abs(eff) >= 0.8, 0.01, 0.4)
  df <- data.frame(gene_id = genes_big, logFC = eff, padj = padj,
                   stringsAsFactors = FALSE)
  add_model(res_big, slug, sprintf("Model %02d", i), "deseq2/limma", df,
            "de_limma_trend.tsv",
            extra = list(limma_effect = sprintf("Condition:cond%02d_vs_ref", i),
                         contrast = list(factor = "Condition",
                                         numerator = sprintf("cond%02d", i),
                                         denominator = "ref")))
  models_big[[i]] <- list(name = sprintf("Model %02d", i), slug = slug)
}
cfg_big <- list(padj_threshold = 0.05, lfc_threshold = 1.0, top_genes = 10L,
                max_intersections = 10L, min_common_genes = 5L,
                similarity_method = "pearson",
                cluster_correlation_threshold = 0.5, gene_cluster_k = 3L)
t0 <- Sys.time()
r_big <- run_cross(work, res_big, models_big, cfg_big)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
assert_true(r_big$status == 0L, paste("30-model run status:", r_big$status, "\n", r_big$log))
man_big <- read_out_manifest(r_big$out)
assert_true(man_big$n_models_inferential == 30L, "30 inferential models")
assert_true(identical(man_big$status, "ok"), paste("30-model status:", man_big$status))
sim_big <- utils::read.delim(file.path(r_big$out, "similarity_inferential.tsv"),
                             check.names = FALSE, stringsAsFactors = FALSE)
assert_true(nrow(sim_big) == choose(30L, 2L), "435 model pairs")
clus_big <- utils::read.delim(file.path(r_big$out, "cluster_models_inferential.tsv"),
                              check.names = FALSE, stringsAsFactors = FALSE)
assert_true(nrow(clus_big) == 30L, "30 model cluster assignments")
assert_true(startsWith(man_big$gene_cluster_status, "ok"), "gene clustering runs for 30 models")
gc_big <- utils::read.delim(file.path(r_big$out, "cluster_genes_inferential.tsv"),
                            check.names = FALSE, stringsAsFactors = FALSE)
assert_true(nrow(gc_big) == 10L, "top 10 genes clustered")
big_matrix <- utils::read.delim(file.path(r_big$out, "gene_effect_matrix_inferential.tsv"),
                                check.names = FALSE, stringsAsFactors = FALSE)
assert_true(ncol(big_matrix) == 31L && nrow(big_matrix) == n_genes_big,
            "30-model aligned matrix shape")
cat(sprintf("test_cross_model.R: all checks passed (30-model run %.2f s)\n", elapsed))
