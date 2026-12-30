#!/usr/bin/env Rscript
# Lightweight tests for correlation-aware gene-set helpers (issue #77).
# Uses only the r-tests dependency set (data.table, jsonlite, yaml, base64enc,
# digest); no Bioconductor package is required.  Real camera/fry/roast and
# kegga/goana execution is covered by tests/test_correlation_genesets_bioc.R.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_correlation_genesets.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

for (pkg in c("data.table", "jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

assert_grepl <- function(pattern, text, msg) {
  if (!grepl(pattern, text)) {
    stop(sprintf("ASSERTION FAILED: %s (pattern %s not found in: %s)",
                 msg, pattern, text), call. = FALSE)
  }
}

source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))

work <- tempfile("rtrans_corr_genesets_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- 1. set-size filters, missing genes and mapping --------------------------
sets_raw <- list(
  genes = list(
    SMALL = c("G1", "G2"),
    KEEP5 = paste0("G", 1:5),
    MISS = c(paste0("G", 1:10), "MISSING1", "MISSING2"),
    BIG = paste0("G", 1:600)
  ),
  genes_all = NULL,
  kind = "cache"
)
sets_raw$genes_all <- sets_raw$genes
universe <- paste0("G", 1:600)
fi <- modern_de_filter_genesets(sets_raw, universe, "toy", as_indices = TRUE)
assert_true(fi$min_size == 5L && fi$max_size == 500L, "default size bounds")
assert_true(fi$n_sets_total == 4L, "total sets recorded")
assert_true(fi$n_sets_kept == 2L, "sets inside size range kept")
assert_true(identical(sort(names(fi$sets)), c("KEEP5", "MISS")), "kept set names")
assert_true(fi$n_below_min == 1L && fi$n_above_max == 1L, "below/above min/max counts")
assert_true(fi$n_genes_missing == 2L, "missing genes counted")
assert_true(identical(unname(fi$raw_sizes[["MISS"]]), 12L), "raw set size preserved")
assert_true(identical(unname(fi$mapped_sizes[["MISS"]]), 10L), "mapped set size recorded")
assert_true(all(fi$sets$KEEP5 == 1:5), "indices mapped to universe rows")
assert_true(fi$size_min_observed == 5L && fi$size_max_observed == 10L,
            "observed filtered size range")
go_bounds <- modern_de_geneset_size_bounds("go_bp", "cache")
assert_true(go_bounds$min_size == 15L, "GO collections use min size 15")
msig_bounds <- modern_de_geneset_size_bounds("H", "msigdb")
assert_true(msig_bounds$min_size == 15L, "MSigDB uses min size 15")

# ---- 2. direction and effect metadata / contrast vectors ---------------------
dirs <- modern_de_normalize_direction(c("Up", "down", "MIXED", "", NA, "positive"))
assert_true(identical(dirs, c("Up", "Down", "Mixed", NA, NA, "Up")),
            "direction normalization")
meta <- model.matrix(~ Condition, data = data.frame(
  Condition = factor(c("control", "control", "treatment", "treatment"))))
colnames(meta) <- c("(Intercept)", "Conditiontreatment")
cv <- c("(Intercept)" = 0, Conditiontreatment = 1)
assert_true(identical(unname(modern_de_method_contrast_vector(meta, cv, NULL)), c(0, 1)),
            "named contrast vector aligned to design columns")
reordered <- cv[c("Conditiontreatment", "(Intercept)")]
assert_true(identical(unname(modern_de_method_contrast_vector(meta, reordered, NULL)), c(0, 1)),
            "contrast vector aligned by column names")
assert_true(is.null(modern_de_method_contrast_vector(meta, c(0, 0), NULL)),
            "zero contrast vector rejected")
assert_true(identical(
  unname(modern_de_method_contrast_vector(meta, NULL, "Conditiontreatment")),
  c(0, 1)), "coefficient vector built")
em <- modern_de_effect_metadata(list(
  contrast_info = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  effect_description = "Condition: treatment vs control"))
assert_true(identical(em$contrast, "Condition:treatment_vs_control"),
            "contrast label metadata")
assert_true(identical(em$effect_type, "factor_contrast"), "effect type metadata")
em2 <- modern_de_effect_metadata(list(coef_col = "Conditiontreatment"))
assert_true(identical(em2$contrast, "Conditiontreatment") &&
              identical(em2$effect_type, "coefficient"),
            "coefficient effect metadata")

# ---- 3. DGEList design validation fails explicitly (no Bioc needed) ----------
design_state_bad <- list(
  counts_nz = matrix(1:12, nrow = 3, dimnames = list(c("G1", "G2", "G3"),
                                                     c("s1", "s2", "s3", "s4"))),
  meta2 = data.frame(Condition = factor(c("a", "a", "b", "b")),
                     row.names = c("s1", "s2", "s3", "s4")),
  design = cbind(a = c(1, 1, 1, 1), b = c(1, 1, 1, 1)),
  contrast_vec = c(a = 0, b = 1), coef_col = NULL
)
bad_res <- modern_de_prepare_dgelist(design_state_bad)
assert_true(!isTRUE(bad_res$ok), "singular design rejected")
assert_grepl("rank-deficient", bad_res$reason, "singular design reason explicit")
missing_sample <- design_state_bad
missing_sample$design <- model.matrix(~ factor(c("a", "a", "b", "b")))
missing_sample$meta2 <- missing_sample$meta2[c("s1", "s2", "s3"), , drop = FALSE]
missing_sample$contrast_vec <- c(0, 1)
missing_res <- modern_de_prepare_dgelist(missing_sample)
assert_true(!isTRUE(missing_res$ok), "design/count sample mismatch rejected")
assert_grepl("do not match active samples", missing_res$reason,
             "sample mismatch reason explicit")

# ---- 4. ORA DE table selection order and column harmonization ----------------
read_dir <- file.path(work, "de_read")
dir.create(read_dir)
write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tsv(data.frame(gene_id = c("G1", "G2"), logFC = c(1.2, -0.8),
                     t = c(3.1, -2.2), pvalue = c(0.001, 0.02),
                     padj = c(0.01, 0.04), stringsAsFactors = FALSE),
          file.path(read_dir, "de_limma_voom.tsv"))
write_tsv(data.frame(gene_id = c("G1", "G2"), log2FoldChange = c(1.1, -0.7),
                     stat = c(2.5, -1.9), pvalue = c(0.002, 0.03),
                     padj = c(0.02, 0.05), stringsAsFactors = FALSE),
          file.path(read_dir, "de_deseq2_apeglm.tsv"))
write_tsv(data.frame(gene_id = c("G1", "G2"), logFC = c(1.0, -0.9),
                     F = c(4.1, 3.2), PValue = c(0.004, 0.01),
                     FDR = c(0.012, 0.03), stringsAsFactors = FALSE),
          file.path(read_dir, "de_edger_ql.tsv"))
de_all <- list(
  de_methods_run = list("limma_voom", "deseq2", "edger_ql"),
  produced = list("de_limma_voom.tsv", "de_deseq2_apeglm.tsv", "de_edger_ql.tsv")
)
sel <- modern_de_resolve_ora_de_stats(read_dir, de_all)
assert_true(isTRUE(sel$ok), "QL DE table resolved")
assert_true(identical(sel$method, "edger_ql") && identical(sel$table, "de_edger_ql.tsv"),
            "edgeR QL selected before DESeq2/limma-voom")
assert_true(identical(sel$statistic_column, "F"), "QL statistic column recorded")
de_no_ql <- list(de_methods_run = list("limma_voom", "deseq2"),
                 produced = list("de_limma_voom.tsv", "de_deseq2_apeglm.tsv"))
sel2 <- modern_de_resolve_ora_de_stats(read_dir, de_no_ql)
assert_true(identical(sel2$method, "deseq2") &&
              identical(sel2$table, "de_deseq2_apeglm.tsv"),
            "DESeq2 selected before limma-voom")
de_only_voom <- list(de_methods_run = list("limma_voom"),
                     produced = list("de_limma_voom.tsv"))
sel3 <- modern_de_resolve_ora_de_stats(read_dir, de_only_voom)
assert_true(identical(sel3$method, "limma_voom") &&
              identical(sel3$statistic_column, "t"),
            "limma-voom fallback selected")
de_declared_missing <- list(de_methods_run = list("limma_voom"),
                            produced = list("other.tsv"))
sel4 <- modern_de_resolve_ora_de_stats(read_dir, de_declared_missing)
assert_true(!isTRUE(sel4$ok), "undeclared DE table not used")
assert_grepl("not declared", sel4$reason, "undeclared DE reason explicit")
# Missing padj column explicitly recomputed with BH and recorded.
read_dir_nopadj <- file.path(work, "de_read_nopadj")
dir.create(read_dir_nopadj)
write_tsv(data.frame(gene_id = c("G1", "G2"), logFC = c(1, -1),
                     t = c(2, -2), pvalue = c(0.01, 0.04), stringsAsFactors = FALSE),
          file.path(read_dir_nopadj, "de_limma_voom.tsv"))
sel5 <- modern_de_resolve_ora_de_stats(
  read_dir_nopadj, list(de_methods_run = list("limma_voom"),
                        produced = list("de_limma_voom.tsv")))
assert_true(isTRUE(sel5$ok), "DE table without padj handled explicitly")
assert_grepl("BH recomputed", sel5$padj_source, "BH padj recomputation recorded")

# ---- 5. kegga/goana applicability decisions (no silent human fallback) ------
pkg_yes <- function(pkg) TRUE
pkg_no_limma <- function(pkg) pkg != "limma"
ann_ok <- data.frame(gene_id = c("G1", "G2"), entrez = c("7157", "1956"),
                     symbol = c("TP53", "EGFR"), stringsAsFactors = FALSE)
kp_none <- modern_de_kegga_rest_plan(list(kegg = list(code = NULL, mode = "none")),
                                     ann_ok, c("G1", "G2"))
assert_true(!isTRUE(kp_none$applicable), "kegga not applicable with KEGG mode none")
assert_grepl("mode: none", kp_none$reason, "kegga mode none reason")
kp_nocode <- modern_de_kegga_rest_plan(list(kegg = list(code = NULL, mode = "rest")),
                                       ann_ok, c("G1", "G2"))
assert_true(!isTRUE(kp_nocode$applicable), "kegga not applicable without KEGG code")
kp_noentrez <- modern_de_kegga_rest_plan(
  list(kegg = list(code = "mtr", mode = "rest")),
  data.frame(gene_id = c("G1"), entrez = NA_character_, stringsAsFactors = FALSE),
  "G1")
assert_true(!isTRUE(kp_noentrez$applicable), "kegga not applicable without Entrez IDs")
kp_ok <- modern_de_kegga_rest_plan(list(kegg = list(code = "hsa", mode = "rest")),
                                   ann_ok, c("G1", "G2"), package_available = pkg_yes)
assert_true(isTRUE(kp_ok$applicable) && identical(kp_ok$species_kegg, "hsa"),
            "kegga applicable for configured KEGG species")
kp_nolimma <- modern_de_kegga_rest_plan(list(kegg = list(code = "hsa", mode = "rest")),
                                        ann_ok, c("G1", "G2"),
                                        package_available = pkg_no_limma)
assert_true(!isTRUE(kp_nolimma$applicable), "kegga not applicable without limma")
kp_noorg <- modern_de_kegga_rest_plan(
  list(kegg = list(code = "hsa", mode = "rest"),
       orgdb = list(package = "org.Hs.eg.db")),
  ann_ok, c("G1", "G2"),
  package_available = function(pkg) pkg != "org.Hs.eg.db")
assert_true(!isTRUE(kp_noorg$applicable), "kegga not applicable without required OrgDb")
assert_grepl("OrgDb package", kp_noorg$reason, "kegga missing OrgDb reason")

gp_at <- modern_de_goana_plan(
  list(orgdb = list(package = "org.At.tair.db", keytype = "TAIR"), code = "ath"),
  ann_ok, c("G1", "G2"), package_available = pkg_yes)
assert_true(!isTRUE(gp_at$applicable), "goana not applicable for non-eg OrgDb")
assert_grepl("not a supported", gp_at$reason, "goana unsupported OrgDb reason")
gp_custom <- modern_de_goana_plan(list(code = "myplant"), ann_ok, c("G1", "G2"),
                                  package_available = pkg_yes)
assert_true(!isTRUE(gp_custom$applicable), "goana not applicable for custom organism")
assert_grepl("no supported OrgDb", gp_custom$reason, "goana custom OrgDb reason")
gp_noentrez <- modern_de_goana_plan(
  list(orgdb = list(package = "org.Hs.eg.db"), code = "hsa"),
  data.frame(gene_id = "G1", entrez = "", stringsAsFactors = FALSE), "G1",
  package_available = pkg_yes)
assert_true(!isTRUE(gp_noentrez$applicable), "goana not applicable without Entrez IDs")
gp_ok <- modern_de_goana_plan(
  list(orgdb = list(package = "org.Hs.eg.db"), code = "hsa"), ann_ok,
  c("G1", "G2"), package_available = pkg_yes)
assert_true(isTRUE(gp_ok$applicable) && identical(gp_ok$species, "Hs") &&
              identical(gp_ok$orgdb_package, "org.Hs.eg.db"),
            "goana applicable for org.*.eg.db profile")
gp_missing_pkg <- modern_de_goana_plan(
  list(orgdb = list(package = "org.Hs.eg.db"), code = "hsa"), ann_ok,
  c("G1", "G2"), package_available = function(pkg) pkg != "org.Hs.eg.db")
assert_true(!isTRUE(gp_missing_pkg$applicable), "goana not applicable when OrgDb missing")
assert_grepl("not installed", gp_missing_pkg$reason, "goana missing OrgDb reason")
# Profile OrgDb wins over code: unsupported OrgDb must not fall back to hsa.
gp_nohuman <- modern_de_goana_plan(
  list(orgdb = list(package = "org.At.tair.db"), code = "hsa"), ann_ok,
  c("G1", "G2"), package_available = pkg_yes)
assert_true(!isTRUE(gp_nohuman$applicable), "goana never silently falls back to human")

# ---- 6. table builders harmonize columns -------------------------------------
camera_res <- data.frame(
  NGenes = c(9L, 5L), Correlation = c(0.02, 0.01),
  Direction = c("Up", "Down"), PValue = c(0.01, 0.2),
  FDR = c(0.02, 0.2), row.names = c("SET_A", "SET_B"),
  stringsAsFactors = FALSE
)
sets_info <- list(
  sets = list(SET_A = 1:9, SET_B = 11:15),
  mapped_sizes = c(SET_A = 9L, SET_B = 5L),
  raw_sizes = c(SET_A = 10L, SET_B = 5L)
)
sets_raw_tbl <- list(kind = "cache",
                     names = c(SET_A = "Set A", SET_B = "Set B"))
em_tbl <- list(contrast = "Condition:trt_vs_ctl", factor = "Condition",
               numerator = "trt", denominator = "ctl",
               effect_description = "Condition: trt vs ctl",
               effect_type = "factor_contrast")
cam_tab <- modern_de_build_correlation_table(
  method = "camera", res = camera_res, sets_info = sets_info,
  sets_raw = sets_raw_tbl, effect_meta = em_tbl, collection = "toy",
  source = "/tmp/toy.tsv.gz", source_version = "v1",
  seed = NA_integer_, nrot = NA_integer_)
assert_true(identical(names(cam_tab), modern_de_correlation_columns()),
            "correlation table columns documented/harmonized")
assert_true(all(c("method", "collection", "set_id", "term", "term_name",
                  "contrast", "factor", "numerator", "denominator",
                  "n_genes", "set_size", "direction", "statistic", "pvalue",
                  "padj", "status", "reason") %in% names(cam_tab)),
            "harmonized correlation columns present")
assert_true(identical(cam_tab$term_name, c("Set A", "Set B")),
            "set names mapped from collection")
assert_true(identical(cam_tab$set_size, c(10L, 5L)), "raw set sizes preserved")
assert_true(identical(cam_tab$n_genes, c(9L, 5L)), "mapped n_genes preserved")
assert_true(identical(cam_tab$direction, c("Up", "Down")), "directions normalized")

ora_res <- data.frame(
  Pathway = c("path1", "path2"), N = c(10L, 20L), Up = c(2L, 0L),
  Down = c(1L, 0L), DE = c(3L, 0L), P.Up = c(0.01, 1),
  P.Down = c(0.05, 1), P.DE = c(0.02, 1),
  row.names = c("path1", "path2"), stringsAsFactors = FALSE
)
gp_map <- data.frame(gene = c("E1", "E2", "E3"),
                     pathway = c("path1", "path1", "path2"),
                     stringsAsFactors = FALSE)
de_stats_fake <- list(method = "deseq2", table = "de_deseq2_apeglm.tsv",
                      statistic_column = "stat", effect_column = "log2FoldChange")
ora_tab <- modern_de_build_ora_table(
  method = "kegga", res = ora_res, id_col = NULL, term_col = "Pathway",
  ontology_col = NULL, gene_pathway_map = gp_map, de_ids = c("E1", "E2"),
  universe_ids = c("E1", "E2", "E3"), symbol_map_method = function(x) x,
  effect_meta = em_tbl, de_stats = de_stats_fake, fdr_threshold = 0.05,
  source = "KEGG REST", source_version = "test", method_collection = "kegg")
assert_true(identical(names(ora_tab), modern_de_table_ora_columns()),
            "ORA table columns harmonized")
assert_true(all(c("Term", "term", "ontology", "N", "n_genes", "de_count",
                  "pvalue", "padj", "pvalue_up", "pvalue_down", "padj_up",
                  "padj_down", "gene_ids", "genes", "de_method", "de_table",
                  "collection_source", "collection_version") %in%
                  names(ora_tab)),
            "harmonized ORA columns present")
assert_true(identical(ora_tab$direction[ora_tab$term == "path1"], "Mixed"),
            "mixed direction derived")
assert_true(identical(ora_tab$gene_ids[ora_tab$term == "path1"], "E1;E2"),
            "per-term DE gene IDs recorded")
assert_true(all(is.finite(ora_tab$padj)), "BH padj computed")

# ---- 7. two-sample mode skips opt-in features explicitly without Bioc --------
two_dir <- file.path(work, "two_sample")
design_state_two <- list(
  stage = "design", model = "Condition", slug = "test", species = "tst",
  org = list(code = "tst", msigdb = FALSE),
  out_dir = file.path(two_dir, "models", "test", "modern"),
  root = work, two_sample_mode = TRUE,
  design = matrix(c(1, 1), nrow = 2, ncol = 1,
                  dimnames = list(c("s1", "s2"), "(Intercept)")),
  contrast_info = NULL, coef_col = NULL, effect_description = "two-sample"
)
ctx_two <- list(
  features = c("fgsea", "gsva", "ssgsea", "camera", "fry", "roast", "kegga", "goana"),
  gene_set_collections = character(),
  out_dir = design_state_two$out_dir,
  read_out_dir = design_state_two$out_dir,
  state_dir = file.path(two_dir, ".modern_de_stages", "test")
)
de_state_two <- list(stage = "de", model = "Condition", slug = "test",
                     de_methods_run = character(), produced = character())
gs_two <- modern_de_genesets_stage(ctx_two, design_state_two, de_state_two)
assert_true(identical(gs_two$status, "skipped (two-sample log2FC-only mode)"),
            "two-sample genesets stage skipped")
assert_true(length(gs_two$produced) == 0L, "no tables produced in two-sample mode")
st_two <- gs_two$collection_status_rows
for (m in c("camera", "fry", "roast", "kegga", "goana")) {
  row <- st_two[st_two$analysis == m, , drop = FALSE]
  assert_true(nrow(row) == 1L, paste("two-sample status row for", m))
  assert_true(identical(row$status[1], "skipped (two-sample log2FC-only mode)"),
              paste("two-sample status text for", m))
  assert_true(identical(gs_two$geneset_settings[[m]]$status,
                        "skipped (two-sample log2FC-only mode)"),
              paste("settings status for", m))
}
assert_true(!any(c("camera", "fry", "roast", "kegga", "goana") %in%
                   gs_two$geneset_settings$dge_list$status),
            "DGEList not run in two-sample mode")
assert_true(identical(gs_two$geneset_settings$fry$seed, 42L),
            "fry deterministic seed recorded")
assert_true(identical(gs_two$geneset_settings$roast$nrot, 1999L),
            "roast nrot recorded")
assert_true(file.exists(file.path(two_dir, "models", "test", "modern", "stages",
                                  "modern_de_genesets.manifest.json")),
            "genesets stage manifest written")

cat("OK: correlation-aware gene-set lightweight tests passed\n")
