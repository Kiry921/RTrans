#!/usr/bin/env Rscript
# Lightweight drift tests for the canonical DE method registry (issue #75).
# Requires only jsonlite (no Bioconductor packages).

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_de_method_registry.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R test dependency is not installed: jsonlite")
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_equal <- function(got, want, msg) {
  if (!identical(got, want)) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s", msg,
                 paste(as.character(want), collapse = ","),
                 paste(as.character(got), collapse = ",")), call. = FALSE)
  }
}

source(file.path(root, "workflow", "scripts", "de_method_registry.R"))
assert_true(is.function(de_registry_load), "registry accessor loaded")

reg <- de_registry_load(root = root, refresh = TRUE)
assert_equal(as.integer(reg$schema_version), 1L, "registry schema_version")
assert_equal(reg$registry_kind, "rtrans_de_method_registry", "registry kind")

required_fields <- c(
  "key", "feature", "family", "output_file", "label", "inferential",
  "descriptive", "implemented", "priority", "primary_candidate",
  "is_shrunken", "effect_column", "effect_columns", "threshold_effect_column",
  "threshold_effect_fallback", "padj_column", "padj_columns", "stat_column",
  "stat_label", "stat_columns", "pvalue_column", "estimate_type",
  "estimate_display", "effect_estimator", "estimator_semantics", "shrinkage",
  "sheet_name", "provenance"
)
expected_methods <- c(
  "deseq2_apeglm", "deseq2_mle", "limma_voom", "limma_trend",
  "edger_ql", "two_sample_log2fc_only"
)
assert_equal(names(de_registry_methods(root)), expected_methods, "registry method order")
for (key in expected_methods) {
  spec <- de_registry_get(key, root = root)
  assert_equal(spec$key, key, paste("key field", key))
  for (field in required_fields) {
    assert_true(!is.null(names(spec)) && field %in% names(spec),
                sprintf("%s missing registry field %s", key, field))
  }
}

edger <- de_registry_spec("edger_ql", root = root)
assert_equal(edger$feature, "edger_ql", "edger feature")
assert_equal(edger$file, "de_edger_ql.tsv", "edger output file")
assert_equal(edger$effect_col, "logFC", "edger effect column")
assert_equal(edger$padj_col, "padj", "edger padj column")
assert_equal(edger$stat_col, "F", "edger stat column")
assert_equal(edger$label, "edgeR QL F-test", "edger label")
assert_true(identical(edger$is_shrunken, FALSE), "edger not shrunken")
assert_true(grepl("quasi-likelihood", edger$estimator_semantics, ignore.case = TRUE),
            "edger semantics mention quasi-likelihood")
assert_true(grepl("TMM", edger$estimator_semantics, ignore.case = TRUE),
            "edger semantics mention TMM")
assert_true(grepl("no LFC shrinkage", edger$estimator_semantics, ignore.case = TRUE),
            "edger semantics mention no LFC shrinkage")

desc <- de_registry_spec("two_sample_log2fc_only", root = root)
assert_equal(desc$file, "de_log2fc_only.tsv", "descriptive output file")
assert_equal(desc$effect_col, "log2FoldChange", "descriptive effect column")
assert_true(is.null(desc$padj_col) || is.na(desc$padj_col), "descriptive padj missing")
assert_true(desc$descriptive && !desc$inferential, "descriptive flags")

inf_keys <- de_registry_inferential_keys(root = root)
assert_equal(inf_keys,
             c("deseq2_apeglm", "deseq2_mle", "limma_voom", "limma_trend", "edger_ql"),
             "inferential registry order")
assert_equal(de_registry_consumer_keys("gene_panels", root = root),
             c("deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"),
             "gene_panels consumer subset (issue #76 adds edgeR QL)")
assert_equal(de_registry_consumer_keys("de_uncertainty", root = root),
             c("deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"),
             "de_uncertainty consumer subset")

# ---- R consumer: de_comparison.R ------------------------------------------
source(file.path(root, "workflow", "scripts", "de_comparison.R"))

work <- tempfile("rtrans_de_registry_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
modern <- file.path(work, "models", "m", "modern")
dir.create(modern, recursive = TRUE)

declared_active <- c(
  de_registry_output_file("deseq2_apeglm", root = root),
  de_registry_output_file("limma_voom", root = root),
  de_registry_output_file("limma_trend", root = root),
  de_registry_output_file("edger_ql", root = root)
)
manifest_active <- list(
  step = "modern_de", model = "M", slug = "m", method = "deseq2/limma",
  files = as.list(declared_active),
  deseq2_output_file = de_registry_output_file("deseq2_apeglm", root = root)
)
resolved <- dc_resolve_methods(manifest_active, modern)
assert_equal(vapply(resolved, function(x) x$key, character(1)),
             c("deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"),
             "de_comparison resolved keys follow registry priority")
for (m in resolved) {
  sp <- de_registry_spec(m$key, root = root)
  assert_equal(m$label, sp$label, paste("de_comparison label", m$key))
  assert_equal(m$lfc_col, sp$effect_col, paste("de_comparison effect col", m$key))
  assert_equal(m$padj_col, sp$padj_col, paste("de_comparison padj col", m$key))
  assert_equal(m$stat_col, sp$stat_col, paste("de_comparison stat col", m$key))
  assert_equal(m$threshold_lfc_column, sp$threshold_lfc_column,
               paste("de_comparison threshold col", m$key))
  assert_equal(m$estimate_type, sp$estimate_type, paste("de_comparison estimate", m$key))
}
manifest_mle <- list(
  step = "modern_de", model = "M", slug = "m", method = "deseq2/limma",
  files = as.list(c(de_registry_output_file("deseq2_mle", root = root),
                    de_registry_output_file("limma_voom", root = root))),
  deseq2_output_file = de_registry_output_file("deseq2_mle", root = root),
  deseq2_shrinkage = list(applied = FALSE, actual = "MLE")
)
resolved_mle <- dc_resolve_methods(manifest_mle, modern)
assert_equal(resolved_mle[[1L]]$key, "deseq2_mle", "de_comparison MLE key")
assert_equal(resolved_mle[[1L]]$label, de_registry_label("deseq2_mle", root = root),
             "de_comparison MLE label")
assert_true(!isTRUE(resolved_mle[[1L]]$is_shrunken), "de_comparison MLE unshrunken flag")

# ---- R consumer: cross_model.R --------------------------------------------
source(file.path(root, "workflow", "scripts", "cross_model.R"))

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = TRUE, na = "NA")
}
edger_table <- data.frame(
  gene_id = c("G1", "G2"), logFC = c(1.5, -1.2), logCPM = c(3, 4),
  F = c(5.2, 4.1), pvalue = c(0.001, 0.01), padj = c(0.01, 0.05),
  symbol = c("G1", "G2"), biotype = c("pc", "pc")
)
edger_path <- file.path(modern, de_registry_output_file("edger_ql", root = root))
write_tsv(edger_table, edger_path)
manifest_cm <- list(
  step = "modern_de", model = "M", slug = "m", method = "deseq2/limma",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  effect_description = "Condition:treatment_vs_control",
  files = as.list(c(de_registry_output_file("edger_ql", root = root))),
  file_sizes = stats::setNames(list(file.info(edger_path)$size),
                               de_registry_output_file("edger_ql", root = root))
)
jsonlite::write_json(manifest_cm, file.path(modern, "modern_de.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
cm <- cm_analyze_model(list(name = "M", slug = "m"), work)
assert_equal(cm$summary$method_key, "edger_ql", "cross_model selects declared edger_ql")
assert_equal(cm$summary$method_label, de_registry_label("edger_ql", root = root),
             "cross_model edger label")
assert_equal(cm$summary$effect_column, de_registry_spec("edger_ql", root = root)$effect_col,
             "cross_model edger effect column")
assert_equal(cm$summary$effect_estimator,
             de_registry_spec("edger_ql", root = root)$effect_estimator,
             "cross_model edger estimator")
assert_equal(cm$summary$manifest_status, "ok", "cross_model edger manifest status")
assert_equal(cm$summary$model_class, "inferential", "cross_model edger model class")

# priority: declaring limma_voom + edger_ql selects limma_voom (registry priority)
voom_path <- file.path(modern, de_registry_output_file("limma_voom", root = root))
write_tsv(data.frame(gene_id = c("G1", "G2"), logFC = c(1.5, -1.2),
                     padj = c(0.01, 0.05)), voom_path)
manifest_cm2 <- list(
  step = "modern_de", model = "M", slug = "m", method = "deseq2/limma",
  contrast = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  effect_description = "Condition:treatment_vs_control",
  files = as.list(c(de_registry_output_file("edger_ql", root = root),
                    de_registry_output_file("limma_voom", root = root))),
  file_sizes = stats::setNames(
    as.list(c(file.info(edger_path)$size, file.info(voom_path)$size)),
    c(de_registry_output_file("edger_ql", root = root),
      de_registry_output_file("limma_voom", root = root)))
)
jsonlite::write_json(manifest_cm2, file.path(modern, "modern_de.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
cm2 <- cm_analyze_model(list(name = "M", slug = "m"), work)
assert_equal(cm2$summary$method_key, "limma_voom",
             "cross_model priority prefers limma_voom over edger_ql")

# ---- R consumer: enrichplot_inputs.R --------------------------------------
source(file.path(root, "workflow", "scripts", "enrichplot_inputs.R"))
assert_equal(names(ENRICHPLOT_DE_METHODS), inf_keys,
             "enrichplot method list follows registry")
for (key in inf_keys) {
  sp <- de_registry_spec(key, root = root)
  got <- ENRICHPLOT_DE_METHODS[[key]]
  assert_equal(got$file, sp$file, paste("enrichplot file", key))
  assert_equal(got$label, sp$label, paste("enrichplot label", key))
  assert_equal(got$lfc_col, sp$effect_col, paste("enrichplot lfc col", key))
  assert_equal(got$stat_col, sp$stat_col, paste("enrichplot stat col", key))
}

ep_dir <- file.path(work, "enrich_modern")
dir.create(ep_dir, recursive = TRUE)
ep_file <- file.path(ep_dir, de_registry_output_file("edger_ql", root = root))
write_tsv(edger_table, ep_file)
ep_manifest <- list(
  step = "modern_de", model = "M", slug = "m", organism = "ath",
  method = "deseq2/limma",
  files = as.list(de_registry_output_file("edger_ql", root = root)),
  file_sizes = stats::setNames(list(file.info(ep_file)$size),
                               de_registry_output_file("edger_ql", root = root)),
  features = as.list("edger_ql")
)
jsonlite::write_json(ep_manifest, file.path(ep_dir, "modern_de.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
ep <- enrichplot_resolve_inputs(ep_dir, "M", "m", "ath")
assert_equal(ep$status, "ok", "enrichplot edger_ql status")
assert_equal(ep$method_key, "edger_ql", "enrichplot edger_ql key")
assert_equal(ep$method_label, "edgeR QL F-test", "enrichplot edger_ql label")
assert_equal(ep$lfc_col, "logFC", "enrichplot edger_ql lfc column")
assert_equal(ep$stat_col, "F", "enrichplot edger_ql stat column")
assert_equal(ep$de_rel, "de_edger_ql.tsv", "enrichplot edger_ql file")

# descriptive method uses registry key/label/file
desc_dir <- file.path(work, "desc_modern")
dir.create(desc_dir, recursive = TRUE)
desc_file <- file.path(desc_dir, de_registry_output_file("two_sample_log2fc_only", root = root))
write_tsv(data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1.0, -1.0)), desc_file)
desc_manifest <- list(
  step = "modern_de", model = "M", slug = "m", organism = "ath",
  method = de_registry_descriptive_key(root = root),
  files = as.list(de_registry_output_file("two_sample_log2fc_only", root = root)),
  file_sizes = stats::setNames(list(file.info(desc_file)$size),
                               de_registry_output_file("two_sample_log2fc_only", root = root)),
  features = list()
)
jsonlite::write_json(desc_manifest, file.path(desc_dir, "modern_de.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
ep_desc <- enrichplot_resolve_inputs(desc_dir, "M", "m", "ath")
assert_equal(ep_desc$status, "skipped", "enrichplot descriptive skipped")
assert_equal(ep_desc$method_key, de_registry_descriptive_key(root = root),
             "enrichplot descriptive key")
assert_equal(ep_desc$method_label,
             de_registry_label(de_registry_descriptive_key(root = root), root = root),
             "enrichplot descriptive label")
assert_equal(ep_desc$de_rel, de_registry_output_file("two_sample_log2fc_only", root = root),
             "enrichplot descriptive file")

cat("OK: R DE method registry drift tests passed (", work, ")\n", sep = "")
