#!/usr/bin/env Rscript
# Bioconductor integration tests for correlation-aware gene-set tests (issue #77).
#
# Exercises the real modern_de gene-set stage with limma/edgeR:
#   * camera/fry/roast on a deterministic synthetic count matrix with factor
#     contrast, explicit coefficient and interaction effect;
#   * small set / missing-gene size filtering and provenance;
#   * singular design explicit skip;
#   * applicable kegga (cached organism KEGG TERM2GENE mapping) and goana
#     (when org.*.eg.db + GO.db are available); optional KEGG REST smoke test
#     when RTRANS_TEST_KEGG_REST=1;
#   * non-applicable organism explicit skip (no silent human fallback).
#
# Requires limma and edgeR (present in the Bioconductor integration env).
# GO.db/org.Hs.eg.db are optional: the goana checks assert real output when
# installed and explicit "skipped (not applicable ...)" status otherwise.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_correlation_genesets_bioc.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

for (pkg in c("data.table", "jsonlite", "limma", "edgeR")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Bioconductor test dependency is not installed: ", pkg)
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

assert_grepl <- function(pattern, text, msg) {
  if (!any(grepl(pattern, text))) {
    stop(sprintf("ASSERTION FAILED: %s (pattern %s not found in: %s)",
                 msg, pattern, paste(text, collapse = "; ")), call. = FALSE)
  }
}

source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))

work <- tempfile("rtrans_corr_genesets_bioc_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

read_tsv <- function(path) {
  as.data.frame(data.table::fread(path, sep = "\t", data.table = FALSE,
                                  check.names = FALSE, showProgress = FALSE))
}

read_json <- function(path) {
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

write_gz_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- gzfile(path, open = "w")
  on.exit(close(con), add = TRUE)
  write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE)
}

write_toy_cache <- function(root_dir, code, collection, terms,
                            release = "v1.2.3") {
  rows <- do.call(rbind, lapply(names(terms), function(tid) {
    data.frame(term_id = tid, gene_id = terms[[tid]],
               term_name = paste("Toy term", tid), stringsAsFactors = FALSE)
  }))
  sets_dir <- file.path(root_dir, "resources", "annotation_cache", code, "sets")
  dir.create(sets_dir, recursive = TRUE, showWarnings = FALSE)
  write_gz_tsv(rows, file.path(sets_dir, paste0(collection, ".tsv.gz")))
  manifest <- list(
    step = "annotation_resources", code = code,
    collections = setNames(list(list(status = "ok", n_tests = length(terms),
                                     n_genes = length(unique(rows$gene_id)),
                                     release = release,
                                     provenance = list(release = release))),
                                collection)
  )
  jsonlite::write_json(manifest, file.path(root_dir, "resources",
                                           "annotation_cache", code,
                                           "annotation.manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
}

make_design_state <- function(root_dir, out_dir, model, slug, org, ann,
                              counts, meta2, design, contrast_vec,
                              coef_col = NULL, contrast_info = NULL,
                              effect_description = "", two_sample_mode = FALSE) {
  list(
    stage = "design", model = model, slug = slug, species = "toy",
    org = org, ann = ann, root = root_dir, out_dir = out_dir,
    counts_nz = counts, meta2 = meta2, design = design,
    contrast_vec = contrast_vec, coef_col = coef_col,
    contrast_info = contrast_info, effect_description = effect_description,
    two_sample_mode = two_sample_mode
  )
}

run_stage <- function(root_dir, features, gene_sets, design_state, de_state,
                      tag) {
  out_dir <- file.path(work, paste0("out_", tag), "models", design_state$slug, "modern")
  state_dir <- file.path(work, paste0("state_", tag), design_state$slug)
  read_dir <- file.path(work, paste0("read_", tag))
  if (!dir.exists(read_dir)) dir.create(read_dir, recursive = TRUE)
  ctx <- list(
    features = features, gene_set_collections = gene_sets,
    out_dir = out_dir, read_out_dir = read_dir, state_dir = state_dir
  )
  res <- modern_de_genesets_stage(ctx, design_state, de_state)
  list(res = res, out_dir = out_dir, state_dir = state_dir,
       read_dir = read_dir)
}

# ---- synthetic count/design fixture -----------------------------------------
set.seed(20261230)
n_genes <- 60L
genes <- sprintf("G%03d", seq_len(n_genes))
samples <- paste0("s", 1:6)
counts <- matrix(
  rnbinom(n_genes * length(samples), mu = 120, size = 12),
  nrow = n_genes, dimnames = list(genes, samples)
)
counts[1:5, 4:6] <- counts[1:5, 4:6] + 400L
counts[6:10, 4:6] <- counts[6:10, 4:6] + 250L
meta_fac <- data.frame(
  Condition = factor(c("control", "control", "control",
                       "treatment", "treatment", "treatment"),
                     levels = c("control", "treatment")),
  row.names = samples
)
design_fac <- model.matrix(~ Condition, data = meta_fac)
contrast_fac <- c("(Intercept)" = 0, Conditiontreatment = 1)
org_toy <- list(code = "toy", profile_key = "toy", name = "Synthetic toy",
                legacy = FALSE, msigdb = FALSE, kegg = list(code = NULL, mode = "none"))
ann_toy <- data.frame(gene_id = genes, symbol = genes, entrez = NA_character_,
                      stringsAsFactors = FALSE)
toy_terms <- list(
  SMALL3 = genes[1:3],
  KEEP5 = genes[1:5],
  KEEP10 = c(genes[1:10], "MISSING_GENE_1", "MISSING_GENE_2")
)
write_toy_cache(work, "toy", "toy", toy_terms, release = "v1.2.3")
ds_fac <- make_design_state(
  root_dir = work, out_dir = file.path(work, "out_fac", "models", "Condition", "modern"),
  model = "Condition", slug = "Condition", org = org_toy, ann = ann_toy,
  counts = counts, meta2 = meta_fac, design = design_fac,
  contrast_vec = contrast_fac,
  contrast_info = list(factor = "Condition", numerator = "treatment",
                       denominator = "control"),
  effect_description = "Condition: treatment vs control"
)
de_empty <- list(stage = "de", model = "Condition", slug = "Condition",
                 de_methods_run = character(), produced = character())

# ---- 1. camera / fry / roast real execution + filters + determinism --------
r1 <- run_stage(work, c("camera", "fry", "roast"), "toy", ds_fac, de_empty, "fac1")
assert_true(identical(r1$res$status, "ok"), paste("fac stage status", r1$res$status))
for (m in c("camera", "fry", "roast")) {
  fn <- sprintf("%s_toy.tsv", m)
  assert_true(fn %in% r1$res$produced, paste("produced", fn))
  tab <- read_tsv(file.path(r1$out_dir, fn))
  assert_true(identical(names(tab), modern_de_correlation_columns()),
              paste(m, "harmonized columns"))
  assert_true(all(tab$method == m) && all(tab$collection == "toy"),
              paste(m, "method/collection columns"))
  assert_true(identical(sort(tab$set_id), c("KEEP10", "KEEP5")),
              paste(m, "only sets inside 5-500 size range tested"))
  assert_true(all(tab$n_genes == c(5L, 10L)[match(tab$set_id, c("KEEP5", "KEEP10"))]),
              paste(m, "mapped set sizes recorded"))
  assert_true(all(tab$set_size[tab$set_id == "KEEP10"] == 12L),
              paste(m, "raw set size incl missing genes recorded"))
  assert_true(all(tab$term_name %in% c("Toy term KEEP5", "Toy term KEEP10")),
              paste(m, "set names mapped"))
  assert_true(all(tab$collection_version == "v1.2.3"),
              paste(m, "collection release recorded"))
  assert_true(all(is.finite(tab$pvalue) & tab$pvalue >= 0 & tab$pvalue <= 1),
              paste(m, "finite pvalues"))
  assert_true(all(is.finite(tab$padj)), paste(m, "finite BH FDR"))
  assert_true(all(tab$direction %in% c("Up", "Down", "Mixed", NA)),
              paste(m, "direction normalized"))
  assert_true(all(tab$status == "ok"), paste(m, "status ok"))
  assert_true(identical(unique(tab$contrast), "Condition:treatment_vs_control"),
              paste(m, "contrast metadata"))
  assert_true(identical(unique(tab$factor), "Condition") &&
                identical(unique(tab$numerator), "treatment") &&
                identical(unique(tab$denominator), "control"),
              paste(m, "effect metadata"))
}
cam <- read_tsv(file.path(r1$out_dir, "camera_toy.tsv"))
fry_tab <- read_tsv(file.path(r1$out_dir, "fry_toy.tsv"))
roast_tab <- read_tsv(file.path(r1$out_dir, "roast_toy.tsv"))
assert_true(all(is.finite(cam$statistic)), "camera estimated inter-gene correlation")
assert_true(all(is.na(fry_tab$statistic)), "fry statistic explicitly NA")
assert_true(all(is.na(roast_tab$statistic)), "roast statistic explicitly NA")
assert_true(all(fry_tab$rotation_seed == 42L), "fry seed recorded")
assert_true(all(roast_tab$rotation_seed == 42L), "roast seed recorded")
assert_true(all(roast_tab$nrot == 1999L), "roast nrot recorded")
assert_true(all(is.finite(roast_tab$prop_up) & is.finite(roast_tab$prop_down)),
            "roast active proportions recorded")
st <- r1$res$collection_status_rows
for (m in c("camera", "fry", "roast")) {
  row <- st[st$analysis == m, , drop = FALSE]
  assert_true(nrow(row) == 1L, paste(m, "collection status row"))
  assert_true(identical(row$status, "ok"), paste(m, "collection status ok"))
  assert_true(row$n_sets == 2L, paste(m, "n_sets after filter"))
  assert_true(row$min_size == 5L && row$max_size == 500L,
              paste(m, "size bounds recorded"))
  assert_true(row$n_below_min == 1L, paste(m, "below-min count recorded"))
  assert_true(row$n_genes_missing == 2L, paste(m, "missing genes recorded"))
  assert_true(identical(row$source_version, "v1.2.3"),
              paste(m, "source version recorded"))
}
gs <- r1$res$geneset_settings
assert_true(identical(gs$dge_list$status, "ok"), "DGEList status ok")
assert_true(gs$dge_list$normalization_api %in% c("normLibSizes", "calcNormFactors"),
            "normLibSizes/calcNormFactors API recorded")
assert_true(identical(gs$dge_list$n_genes, 60L) &&
              identical(gs$dge_list$n_samples, 6L),
            "DGEList dimensions recorded")
assert_true(identical(gs$camera$inter_gene_cor_mode, "estimated"),
            "camera inter-gene correlation mode recorded")
assert_true(identical(gs$fry$seed, 42L), "fry seed in settings")
assert_true(identical(gs$roast$nrot, 1999L), "roast nrot in settings")
assert_true(is.list(gs$package_versions) &&
              identical(gs$package_versions$limma, as.character(packageVersion("limma"))),
            "package versions recorded")

# Repeated run must be deterministic for all three methods (fixed seeds).
r1b <- run_stage(work, c("camera", "fry", "roast"), "toy", ds_fac, de_empty, "fac2")
for (m in c("camera", "fry", "roast")) {
  fn <- sprintf("%s_toy.tsv", m)
  md1 <- unname(tools::md5sum(file.path(r1$out_dir, fn)))
  md2 <- unname(tools::md5sum(file.path(r1b$out_dir, fn)))
  assert_true(identical(md1, md2), paste(m, "deterministic repeated run"))
}

# ---- 2. coefficient and interaction effects ---------------------------------
meta_coef <- data.frame(
  Condition = factor(c("control", "control", "control",
                       "treatment", "treatment", "treatment"),
                     levels = c("control", "treatment")),
  Batch = factor(c("A", "B", "A", "B", "A", "B")),
  row.names = samples
)
design_coef <- model.matrix(~ Condition + Batch, data = meta_coef)
ds_coef <- make_design_state(
  root_dir = work, out_dir = file.path(work, "out_coef", "models", "Condition", "modern"),
  model = "Condition + Batch", slug = "Condition", org = org_toy, ann = ann_toy,
  counts = counts, meta2 = meta_coef, design = design_coef,
  contrast_vec = NULL, coef_col = "Conditiontreatment",
  effect_description = "coefficient 'Conditiontreatment'"
)
r_coef <- run_stage(work, "camera", "toy", ds_coef,
                    list(stage = "de", model = "Condition + Batch", slug = "Condition",
                         de_methods_run = character(), produced = character()),
                    "coef")
assert_true(identical(r_coef$res$status, "ok"), "coefficient camera run ok")
coef_tab <- read_tsv(file.path(r_coef$out_dir, "camera_toy.tsv"))
assert_true(all(coef_tab$effect_type == "coefficient") &&
              all(coef_tab$contrast == "Conditiontreatment"),
            "coefficient effect metadata recorded")

meta_int <- data.frame(
  Condition = factor(c("control", "control", "control", "control",
                       "treatment", "treatment", "treatment", "treatment"),
                     levels = c("control", "treatment")),
  Batch = factor(c("A", "B", "A", "B", "A", "B", "A", "B"),
                 levels = c("A", "B")),
  row.names = paste0("s", 1:8)
)
counts_int <- matrix(
  rnbinom(n_genes * 8L, mu = 120, size = 12),
  nrow = n_genes, dimnames = list(genes, rownames(meta_int))
)
counts_int[1:5, 5:8] <- counts_int[1:5, 5:8] + 300L
design_int <- model.matrix(~ Condition * Batch, data = meta_int)
int_coef <- "Conditiontreatment:BatchB"
assert_true(int_coef %in% colnames(design_int), "interaction column present")
ds_int <- make_design_state(
  root_dir = work, out_dir = file.path(work, "out_int", "models", "Condition", "modern"),
  model = "Condition * Batch", slug = "Condition", org = org_toy, ann = ann_toy,
  counts = counts_int, meta2 = meta_int, design = design_int,
  contrast_vec = NULL, coef_col = int_coef,
  effect_description = sprintf("coefficient '%s'", int_coef)
)
r_int <- run_stage(work, "camera", "toy", ds_int,
                   list(stage = "de", model = "Condition * Batch", slug = "Condition",
                        de_methods_run = character(), produced = character()),
                   "int")
assert_true(identical(r_int$res$status, "ok"), "interaction camera run ok")
int_tab <- read_tsv(file.path(r_int$out_dir, "camera_toy.tsv"))
assert_true(all(int_tab$effect_type == "coefficient") &&
              all(int_tab$contrast == int_coef),
            "interaction coefficient metadata recorded")

# ---- 3. singular design skips explicitly ------------------------------------
ds_singular <- ds_fac
ds_singular$design <- cbind(design_fac, duplicated = design_fac[, 2, drop = TRUE])
ds_singular$coef_col <- NULL
ds_singular$contrast_vec <- c("(Intercept)" = 0, Conditiontreatment = 1, duplicated = 0)
r_sing <- run_stage(work, c("camera", "fry", "roast"), "toy", ds_singular,
                    de_empty, "singular")
assert_true(identical(r_sing$res$status, "skipped (no gene-set results produced)"),
            "singular design stage skipped")
assert_true(length(r_sing$res$produced) == 0L, "singular design writes no tables")
for (m in c("camera", "fry", "roast")) {
  row <- r_sing$res$collection_status_rows[
    r_sing$res$collection_status_rows$analysis == m, , drop = FALSE]
  assert_true(nrow(row) == 1L, paste("singular status row", m))
  assert_grepl("rank-deficient", row$status, paste("singular status text", m))
  assert_true(startsWith(r_sing$res$geneset_settings[[m]]$status, "skipped ("),
              paste("singular settings status", m))
}
assert_grepl("rank-deficient", r_sing$res$geneset_settings$dge_list$status,
             "singular DGEList settings reason")

# ---- 4. applicable kegga (cached organism collection) + goana ---------------
human_entrez <- c(
  "7157", "1956", "4609", "5290", "5728", "1029", "5925", "675", "672",
  "3845", "4893", "673", "207", "2475", "2932", "595", "2099", "7422",
  "6774", "6772", "3569", "7124", "3553", "4790", "3065", "3066", "2034",
  "1387", "6606", "6597", "4085", "4176", "5885", "1111", "5428", "5424",
  "5881", "5985", "7965", "1026"
)
human_symbols <- c(
  "TP53", "EGFR", "MYC", "PIK3CA", "PTEN", "CDKN2A", "RB1", "BRCA2", "BRCA1",
  "KRAS", "NRAS", "BRAF", "AKT1", "MTOR", "GSK3B", "CCND1", "ESR1", "VEGFA",
  "STAT3", "STAT1", "IL6", "TNF", "IL1B", "NFKB1", "HDAC1", "HDAC2", "EP300",
  "CREBBP", "SMAD3", "SMARCA4", "MAD2L1", "MCM2", "RAD51", "CDK4", "POLE",
  "POLB", "RAD50", "CHEK2", "TP53BP1", "CDKN1A"
)
stopifnot(length(human_entrez) == length(human_symbols))
human_counts <- matrix(
  rnbinom(length(human_entrez) * 6L, mu = 80, size = 10),
  nrow = length(human_entrez),
  dimnames = list(human_entrez, samples)
)
human_ann <- data.frame(gene_id = human_entrez, symbol = human_symbols,
                        entrez = human_entrez, stringsAsFactors = FALSE)
org_hsa <- list(
  code = "hsa", profile_key = "human", name = "Homo sapiens", legacy = FALSE,
  msigdb = FALSE, kegg = list(code = "hsa", mode = "rest"),
  orgdb = list(package = "org.Hs.eg.db", keytype = "ENSEMBL")
)
human_terms <- list(
  hsa04110 = human_entrez[c(1, 6, 7, 16, 31, 32, 33, 36, 40)],
  hsa04010 = human_entrez[c(2, 10, 11, 12, 13, 18, 19, 20)],
  hsa04060 = human_entrez[c(21, 22, 23, 24, 25, 26, 27)],
  hsa04218 = human_entrez[c(1, 6, 7, 8, 9, 14, 15, 29, 30)]
)
write_toy_cache(work, "hsa", "kegg", human_terms, release = "KEGG-test-release")
human_dir <- file.path(work, "read_human")
dir.create(human_dir, recursive = TRUE)
write.table(data.frame(
  gene_id = human_entrez,
  logFC = c(rep(1.5, 10), rep(-1.2, 5), rep(0.1, 25)),
  F = c(rep(12, 10), rep(9, 5), rep(0.2, 25)),
  PValue = c(rep(1e-6, 15), rep(0.8, 25)),
  FDR = c(rep(0.001, 15), rep(0.9, 25)),
  stringsAsFactors = FALSE
), file.path(human_dir, "de_edger_ql.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
de_human <- list(
  stage = "de", model = "Condition", slug = "hsa_model",
  de_methods_run = list("limma_voom", "deseq2", "edger_ql"),
  produced = list("de_edger_ql.tsv", "de_deseq2_apeglm.tsv", "de_limma_voom.tsv"),
  deseq2_output_file = "de_deseq2_apeglm.tsv"
)
ds_human <- make_design_state(
  root_dir = work, out_dir = file.path(work, "out_human", "models", "hsa_model", "modern"),
  model = "Condition", slug = "hsa_model", org = org_hsa, ann = human_ann,
  counts = human_counts, meta2 = meta_fac, design = design_fac,
  contrast_vec = contrast_fac,
  contrast_info = list(factor = "Condition", numerator = "treatment",
                       denominator = "control"),
  effect_description = "Condition: treatment vs control"
)
have_orgdb <- requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
  requireNamespace("GO.db", quietly = TRUE) &&
  requireNamespace("AnnotationDbi", quietly = TRUE)
out_h <- file.path(work, "out_human", "models", "hsa_model", "modern")
state_h <- file.path(work, "state_human", "hsa_model")
read_h <- file.path(work, "read_human_stage")
dir.create(read_h, recursive = TRUE, showWarnings = FALSE)
invisible(file.copy(file.path(human_dir, "de_edger_ql.tsv"),
                    file.path(read_h, "de_edger_ql.tsv"), overwrite = TRUE))
ctx_h <- list(features = c("kegga", "goana"), gene_set_collections = character(),
              out_dir = out_h, read_out_dir = read_h, state_dir = state_h)
r_h <- list(res = modern_de_genesets_stage(ctx_h, ds_human, de_human),
            out_dir = out_h, state_dir = state_h, read_dir = read_h)
assert_true("kegga_Condition_treatment_vs_control.tsv" %in% r_h$res$produced,
            "kegga output table produced")
assert_true(r_h$res$geneset_settings$kegga$de_method_used == "edger_ql" &&
              r_h$res$geneset_settings$kegga$de_table_used == "de_edger_ql.tsv",
            "kegga deterministic DE table selection (edgeR QL first) recorded")
assert_true(r_h$res$geneset_settings$kegga$mapping_source ==
              "cached KEGG TERM2GENE collection",
            "kegga cached collection source recorded")
kegga_tab <- read_tsv(file.path(r_h$out_dir,
                                "kegga_Condition_treatment_vs_control.tsv"))
assert_true(identical(names(kegga_tab), modern_de_table_ora_columns()),
            "kegga harmonized columns")
assert_true(all(c("Term", "ID", "N", "DE", "P.DE", "FDR", "gene_ids", "genes") %in%
                  names(kegga_tab)), "kegga normalized columns present")
assert_true(nrow(kegga_tab) >= 1L, "kegga tested terms")
assert_true(all(kegga_tab$method == "kegga") &&
              all(kegga_tab$de_method == "edger_ql") &&
              all(kegga_tab$de_table == "de_edger_ql.tsv"),
            "kegga provenance columns")
assert_true(all(is.finite(kegga_tab$pvalue) & is.finite(kegga_tab$padj)),
            "kegga finite p-values")
assert_true(all(kegga_tab$collection_version == "KEGG-test-release"),
            "kegga collection version recorded")
assert_true(any(nzchar(kegga_tab$gene_ids)), "kegga per-term DE gene IDs recorded")
assert_true("kegga" %in% r_h$res$collection_status_rows$analysis &&
              any(r_h$res$collection_status_rows$analysis == "kegga" &
                    r_h$res$collection_status_rows$status == "ok"),
            "kegga collection status ok")
if (have_orgdb) {
  assert_true("goana_Condition_treatment_vs_control.tsv" %in% r_h$res$produced,
              "goana output table produced")
  assert_true(r_h$res$geneset_settings$goana$species == "Hs" &&
                r_h$res$geneset_settings$goana$orgdb_package == "org.Hs.eg.db",
              "goana species/OrgDb recorded")
  assert_true(r_h$res$geneset_settings$goana$de_method_used == "edger_ql",
              "goana deterministic DE table selection recorded")
  goana_tab <- read_tsv(file.path(r_h$out_dir,
                                  "goana_Condition_treatment_vs_control.tsv"))
  assert_true(identical(names(goana_tab), modern_de_table_ora_columns()),
              "goana harmonized columns")
  assert_true(all(c("Term", "ONTOLOGY", "ID", "N", "DE", "P.DE", "FDR") %in%
                    names(goana_tab)), "goana normalized columns present")
  assert_true(nrow(goana_tab) >= 1L, "goana tested terms")
  assert_true(all(goana_tab$ontology %in% c("BP", "CC", "MF")),
              "goana ontology recorded")
  assert_true(any(nzchar(goana_tab$gene_ids)),
              "goana per-term DE gene IDs recorded")
  assert_true(any(r_h$res$collection_status_rows$analysis == "goana" &
                    r_h$res$collection_status_rows$status == "ok"),
              "goana collection status ok")
} else {
  goana_row <- r_h$res$collection_status_rows[
    r_h$res$collection_status_rows$analysis == "goana", , drop = FALSE]
  assert_true(nrow(goana_row) == 1L &&
                startsWith(goana_row$status[1], "skipped (not applicable"),
              "goana explicit not-applicable without OrgDb/GO.db")
  assert_true(!any(grepl("^goana_", r_h$res$produced)),
              "goana writes no table when not applicable")
  cat("NOTE: org.Hs.eg.db/GO.db unavailable; goana applicable test skipped\n")
}

# Optional KEGG REST path smoke test (validated on eimb2 production env).
if (identical(Sys.getenv("RTRANS_TEST_KEGG_REST"), "1")) {
  rest_root <- file.path(work, "rest_root")
  dir.create(file.path(rest_root, "resources", "annotation_cache", "hsa", "sets"),
             recursive = TRUE, showWarnings = FALSE)
  ds_rest <- ds_human
  ds_rest$root <- rest_root
  out_rest <- file.path(work, "out_rest", "models", "hsa_model", "modern")
  state_rest <- file.path(work, "state_rest", "hsa_model")
  read_rest <- file.path(work, "read_rest")
  dir.create(read_rest, recursive = TRUE, showWarnings = FALSE)
  invisible(file.copy(file.path(human_dir, "de_edger_ql.tsv"),
                      file.path(read_rest, "de_edger_ql.tsv"), overwrite = TRUE))
  ctx_rest <- list(features = "kegga", gene_set_collections = character(),
                   out_dir = out_rest, read_out_dir = read_rest, state_dir = state_rest)
  res_rest <- modern_de_genesets_stage(ctx_rest, ds_rest, de_human)
  krow <- res_rest$collection_status_rows[
    res_rest$collection_status_rows$analysis == "kegga", , drop = FALSE]
  if (identical(krow$status[1], "ok")) {
    assert_true(identical(res_rest$geneset_settings$kegga$mapping_source,
                          "KEGG REST (limma::getGeneKEGGLinks/getKEGGPathwayNames)"),
                "kegga REST mapping source recorded")
    assert_true("kegga_Condition_treatment_vs_control.tsv" %in% res_rest$produced,
                "kegga REST output produced")
    cat("NOTE: KEGG REST kegga smoke test ran successfully\n")
  } else {
    assert_grepl("skipped \\(", krow$status[1], "KEGG REST failure explicit")
    cat(sprintf("NOTE: KEGG REST kegga unavailable (%s)\n", krow$status[1]))
  }
}

# ---- 5. non-applicable organism: explicit skip, never human fallback --------
nonroot <- file.path(work, "non_app_root")
dir.create(nonroot, recursive = TRUE, showWarnings = FALSE)
org_ath <- list(
  code = "ath", profile_key = "arabidopsis", name = "Arabidopsis thaliana",
  legacy = FALSE, msigdb = FALSE, kegg = list(code = "ath", mode = "rest"),
  orgdb = list(package = "org.At.tair.db", keytype = "TAIR")
)
ath_ann <- data.frame(gene_id = genes, symbol = genes, entrez = NA_character_,
                      stringsAsFactors = FALSE)
ds_ath <- make_design_state(
  root_dir = nonroot, out_dir = file.path(nonroot, "out", "models", "Condition", "modern"),
  model = "Condition", slug = "Condition", org = org_ath, ann = ath_ann,
  counts = counts, meta2 = meta_fac, design = design_fac,
  contrast_vec = contrast_fac,
  contrast_info = list(factor = "Condition", numerator = "treatment",
                       denominator = "control"),
  effect_description = "Condition: treatment vs control"
)
out_ath <- file.path(nonroot, "out", "models", "Condition", "modern")
state_ath <- file.path(nonroot, "state", "Condition")
read_ath <- file.path(nonroot, "read")
dir.create(read_ath, recursive = TRUE, showWarnings = FALSE)
write.table(data.frame(gene_id = genes, log2FoldChange = c(rep(1, 5), rep(0, 55)),
                       stat = c(rep(2, 5), rep(0, 55)),
                       pvalue = c(rep(0.01, 5), rep(0.5, 55)),
                       padj = c(rep(0.02, 5), rep(0.5, 55)), stringsAsFactors = FALSE),
            file.path(read_ath, "de_deseq2_apeglm.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
de_ath <- list(stage = "de", model = "Condition", slug = "Condition",
               de_methods_run = "deseq2", produced = "de_deseq2_apeglm.tsv",
               deseq2_output_file = "de_deseq2_apeglm.tsv")
ctx_ath <- list(features = c("kegga", "goana"), gene_set_collections = character(),
                out_dir = out_ath, read_out_dir = read_ath, state_dir = state_ath)
res_ath <- modern_de_genesets_stage(ctx_ath, ds_ath, de_ath)
assert_true(identical(res_ath$status, "skipped (no gene-set results produced)"),
            "non-applicable organism stage skipped")
assert_true(length(res_ath$produced) == 0L, "non-applicable writes no tables")
for (m in c("kegga", "goana")) {
  row <- res_ath$collection_status_rows[
    res_ath$collection_status_rows$analysis == m, , drop = FALSE]
  assert_true(nrow(row) == 1L, paste("non-applicable status row", m))
  assert_grepl("^skipped \\(not applicable", row$status[1],
               paste("non-applicable status text", m))
  assert_true(startsWith(res_ath$geneset_settings[[m]]$status, "skipped (not applicable"),
              paste("non-applicable settings status", m))
}
assert_true(!any(grepl("^(kegga|goana)_", res_ath$produced)),
            "no kegga/goana table for non-applicable organism")
assert_true(!grepl("hsa|Hs|human", paste(res_ath$collection_status_rows$status,
                                         collapse = " "), ignore.case = TRUE),
            "non-applicable reason does not claim human fallback")

cat("OK: correlation-aware Bioconductor gene-set tests passed\n")
