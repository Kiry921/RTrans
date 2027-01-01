#!/usr/bin/env Rscript
# Tests for the George-compatible gene-to-GO annotation adapter (issue #83).
# Parser/collection/manifest tests require only the standard R test deps;
# the enrichment integration test runs when clusterProfiler/enrichplot are
# installed (e.g. the server rtrans environment) and is skipped explicitly
# otherwise.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_go_custom.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
for (pkg in c("data.table", "jsonlite", "yaml", "digest", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "annotation_resources.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_equal <- function(actual, expected, msg) {
  if (!identical(actual, expected)) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s",
                 msg, paste(as.character(expected), collapse = ","),
                 paste(as.character(actual), collapse = ",")), call. = FALSE)
  }
}
assert_near <- function(actual, expected, msg, tol = 1e-6) {
  if (length(actual) != 1L || is.na(actual) || !is.finite(actual) ||
      abs(actual - expected) > tol) {
    stop(sprintf("ASSERTION FAILED: %s | expected %s, got %s",
                 msg, as.character(expected), paste(as.character(actual), collapse = ",")),
         call. = FALSE)
  }
}
assert_pin_error <- function(expr, pattern, msg) {
  err <- tryCatch({ force(expr); NULL }, error = function(e) e)
  assert_true(!is.null(err), paste("expected rtrans_pin_error:", msg))
  assert_true(inherits(err, "rtrans_pin_error"),
              paste0("expected rtrans_pin_error class (", msg, "), got: ",
                     paste(class(err), collapse = ",")))
  assert_true(grepl(pattern, conditionMessage(err), fixed = TRUE),
              paste0("pin error message mismatch (", msg, "): ", conditionMessage(err)))
}

write_bytes <- function(path, text) {
  con <- file(path, "wb")
  on.exit(close(con), add = TRUE)
  writeBin(charToRaw(enc2utf8(text)), con)
}

work <- tempfile("rtrans_go_custom_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- parser: canonical format, BOM/CRLF, whitespace, invalid rows ------------
ann_path <- file.path(work, "annotation_canonical.tsv")
bom <- rawToChar(as.raw(c(0xEF, 0xBB, 0xBF)))
write_bytes(ann_path, paste0(
  bom, "# comment line\r\n",
  "G1\t GO:0000001 , GO:0000002 ,GO:0000001 \r\n",
  "G2\tGO:0000003\r\n",
  "G3\t\r\n",
  "G4\tGO:123,GO:0000005\tGO:0000006\r\n",
  "G5\tGO:0000005\r\n",
  "G5\tGO:0000005\r\n",
  "G6\tgo:0000006\r\n",
  "\tGO:0000007\r\n"
))
canon <- suppressWarnings(cust_parse_go_annotation_rows(
  ann_path, list(id = "GO.custom", format = "go_annotation"), "GO.custom"
))
assert_equal(nrow(canon$rows), 6L, "canonical parser keeps 6 unique valid pairs")
assert_equal(sort(paste(canon$rows$gene_raw, canon$rows$term_id, sep = "|")),
             sort(c("G1|GO:0000001", "G1|GO:0000002", "G2|GO:0000003",
                    "G4|GO:0000005", "G5|GO:0000005", "G6|GO:0000006")),
             "canonical parser pairs")
assert_true(all(canon$rows$namespace == "GO"), "default namespace is GO")
assert_equal(canon$rows$term_name, canon$rows$term_id,
             "missing descriptions fall back to GO term IDs")
assert_equal(canon$n_rows, 8L, "data row count excludes blank/comment lines")
assert_equal(canon$n_invalid_rows, 2L, "rows with empty terms/gene are invalid")
assert_equal(canon$n_empty_genes, 1L, "empty gene counted")
assert_equal(canon$n_empty_terms, 1L, "empty term list counted")
assert_equal(canon$n_invalid_go_ids, 1L, "malformed GO identifier counted")
assert_equal(canon$n_duplicate_terms, 2L, "within-row and cross-row duplicates counted")
assert_equal(canon$n_terms_missing_description, 5L, "missing descriptions counted")
warn_text <- paste(canon$warnings, collapse = "\n")
assert_true(grepl("line 5", warn_text, fixed = TRUE) &&
              grepl("GO:123", warn_text, fixed = TRUE) &&
              grepl("invalid GO identifier", warn_text, fixed = TRUE),
            "malformed GO warning includes line number and bad identifier")
assert_true(grepl("line 4", warn_text, fixed = TRUE) &&
              grepl("empty GO term list", warn_text, fixed = TRUE),
            "empty terms warning includes line number")
assert_true(grepl("line 9", warn_text, fixed = TRUE) &&
              grepl("empty gene identifier", warn_text, fixed = TRUE),
            "empty gene warning includes line number")

# ---- parser: descriptions (header, dedup, conflicts, invalid, empty) ---------
desc_path <- file.path(work, "descriptions.tsv")
write_bytes(desc_path, paste0(
  "term\tdescription\r\n",
  "GO:0000001\tterm one\r\n",
  "GO:0000002\t term two \r\n",
  "GO:0000002\tterm two\r\n",
  "GO:0000004\tfirst description\r\n",
  "GO:0000004\tsecond description\r\n",
  "GO:bad\tbad term\r\n",
  "GO:0000003\t\r\n"
))
desc <- suppressWarnings(cust_parse_go_descriptions(
  desc_path, list(id = "GO.custom", format = "go_annotation"), "GO.custom"
))
assert_equal(desc$n_rows, 7L, "descriptions data rows exclude header")
assert_equal(desc$n_terms, 3L, "descriptions map deduplicates terms")
assert_equal(unname(desc$map[["GO:0000001"]]), "term one", "description parsed")
assert_equal(unname(desc$map[["GO:0000002"]]), "term two", "whitespace trimmed")
assert_equal(unname(desc$map[["GO:0000004"]]), "first description",
             "conflicting duplicate keeps first description")
assert_equal(desc$n_duplicate_terms, 2L, "duplicate description rows counted")
assert_equal(desc$n_conflicting_descriptions, 1L, "conflicting descriptions counted")
assert_equal(desc$n_invalid_go_ids, 1L, "invalid description GO id counted")
assert_equal(desc$n_empty_descriptions, 1L, "empty description counted")
assert_true(grepl("GO:bad", paste(desc$warnings, collapse = "\n"), fixed = TRUE),
            "invalid description warning names identifier")

ann_desc_path <- file.path(work, "annotation_small.tsv")
writeLines(c("A\tGO:0000001,GO:0000003", "B\tGO:0000002"), ann_desc_path)
with_desc <- suppressWarnings(cust_parse_go_annotation_rows(
  ann_desc_path, list(id = "GO.custom", namespace = "BP"), "GO.custom",
  descriptions_map = desc$map
))
assert_equal(with_desc$n_terms_with_description, 2L, "described terms counted")
assert_equal(with_desc$n_terms_missing_description, 1L, "missing description counted")
assert_equal(with_desc$rows$term_name[with_desc$rows$term_id == "GO:0000001"][1],
             "term one", "description assigned to term")
assert_equal(with_desc$rows$term_name[with_desc$rows$term_id == "GO:0000003"][1],
             "GO:0000003", "missing description falls back to term ID")
assert_true(all(with_desc$rows$namespace == "BP"), "explicit namespace respected")

# ---- parser: configurable header/columns/separators --------------------------
semi_path <- file.path(work, "annotation_semicolon.tsv")
writeLines(c(
  "gene_id\tsemi_terms\tnote",
  "G1\tGO:0000001;GO:0000002\tx",
  "G2\tGO:0000003;GO:0000003\ty"
), semi_path)
semi <- suppressWarnings(cust_parse_go_annotation_rows(
  semi_path,
  list(id = "GO.custom", format = "go_annotation", header = TRUE,
       sep = "tab", term_sep = ";", gene_id_column = "gene_id",
       term_id_column = "semi_terms"),
  "GO.custom"
))
assert_equal(nrow(semi$rows), 3L, "configurable term separator deduplicates")
assert_equal(sort(unique(semi$rows$gene_raw)), c("G1", "G2"), "named columns parsed")
assert_equal(semi$n_duplicate_terms, 1L, "semicolon duplicate counted")
assert_true(!is.null(semi$header), "header recorded")

desc_semi_path <- file.path(work, "descriptions_semicolon.tsv")
writeLines(c("GO:0000001;name", "GO:0000001;only one"), desc_semi_path)
desc_semi <- suppressWarnings(cust_parse_go_descriptions(
  desc_semi_path,
  list(id = "GO.custom", descriptions_sep = ";", descriptions_header = TRUE),
  "GO.custom"
))
assert_equal(unname(desc_semi$map[["GO:0000001"]]), "only one",
             "descriptions separator/header honoured")

# ---- pins: checksum mismatch is a fatal rtrans_pin_error ---------------------
lookup_ann <- data.frame(
  gene_id = c("G1", "G2", "G3"),
  symbol = c("sym1", "sym2", "sym3"),
  description = c("d1", "d2", "d3"),
  biotype = rep("protein_coding", 3),
  entrez = c("1", "2", "3"),
  stringsAsFactors = FALSE
)
lookup <- build_id_lookup(lookup_ann)
pin_ann <- file.path(work, "pin_annotation.tsv")
writeLines(c("S1\tGO:0000001,GO:0000002", "S2\tGO:0000002,GO:0000003", "SU\tGO:0000003"), pin_ann)
pin_desc <- file.path(work, "pin_descriptions.tsv")
writeLines(c("GO:0000001\tterm one", "GO:0000002\tterm two"), pin_desc)
cache_pin <- file.path(work, "cache_pin")
dir.create(cache_pin, recursive = TRUE, showWarnings = FALSE)
bad_sha <- strrep("0", 64)
assert_pin_error(
  cust_build_custom_gene_sets(
    work,
    list(code = "tst", custom_gene_sets = list(list(
      id = "GO.custom", format = "go_annotation", annotation = pin_ann,
      descriptions = pin_desc, annotation_sha256 = bad_sha
    ))),
    lookup, file.path(work, "raw"), cache_pin, list()
  ),
  "SHA-256 mismatch",
  "annotation checksum pin mismatch"
)
assert_pin_error(
  cust_build_custom_gene_sets(
    work,
    list(code = "tst", custom_gene_sets = list(list(
      id = "GO.custom", format = "go_annotation", annotation = pin_ann,
      descriptions = pin_desc, descriptions_sha256 = bad_sha
    ))),
    lookup, file.path(work, "raw"), cache_pin, list()
  ),
  "SHA-256 mismatch",
  "descriptions checksum pin mismatch"
)
assert_pin_error(
  cust_build_custom_gene_sets(
    work,
    list(code = "tst", custom_gene_sets = list(list(
      id = "GO.custom", format = "go_annotation", annotation = pin_ann,
      descriptions = pin_desc
    )), pins = list(sha256 = list("GO.custom" = bad_sha))),
    lookup, file.path(work, "raw"), cache_pin, list()
  ),
  "SHA-256 mismatch",
  "organism.pins.sha256 checksum pin mismatch"
)
assert_pin_error(
  cust_build_custom_gene_sets(
    work,
    list(code = "tst", custom_gene_sets = list(list(
      id = "GO.custom", format = "go_annotation", annotation = pin_ann,
      descriptions = pin_desc
    )), pins = list(sha256 = list("GO.custom:descriptions" = bad_sha))),
    lookup, file.path(work, "raw"), cache_pin, list()
  ),
  "SHA-256 mismatch",
  "organism.pins.sha256 descriptions key checksum pin mismatch"
)
assert_pin_error(
  cust_build_custom_gene_sets(
    work,
    list(code = "tst", custom_gene_sets = list(list(
      id = "GO.custom", format = "go_annotation", annotation = pin_ann,
      descriptions = pin_desc
    )), pins = list(urls = list("GO.custom" = "https://example.org/go.tsv"))),
    lookup, file.path(work, "raw"), cache_pin, list()
  ),
  "URL pin mismatch",
  "URL pin conflicting with local annotation path"
)

# ---- custom collection build: mapping, counts, provenance --------------------
map_path <- file.path(work, "map.tsv")
writeLines(c("from_id\tto_id", "S1\tG1", "S2\tG2"), map_path)
mapping_dir <- file.path(work, "cache_build", "id_mappings")
dir.create(mapping_dir, recursive = TRUE, showWarnings = FALSE)
ent_map <- list(id = "tbl", method = "table", path = map_path,
                from_column = "from_id", to_column = "to_id")
tbl_res <- cust_run_table_mapping(ent_map, "tbl", work, file.path(work, "raw"),
                                  file.path(work, "cache_build"), mapping_dir)
ann_sha_pin <- ann_sha256_file(pin_ann)
desc_sha_pin <- ann_sha256_file(pin_desc)
cache_build <- file.path(work, "cache_build")
ann_prov_reset(work)
org_build <- list(
  code = "tst", profile_key = "custom", name = "Test", kingdom = "custom", legacy = FALSE,
  gene_sets = list("GO.custom"),
  custom_gene_sets = list(list(
    id = "GO.custom", label = "Curated GO", format = "go_annotation",
    annotation = list(path = pin_ann, sha256 = ann_sha_pin),
    descriptions = pin_desc, namespace = "GO",
    annotation_sha256 = ann_sha_pin, descriptions_sha256 = desc_sha_pin,
    release = "2026-01", id_map = "tbl"
  ))
)
build_res <- cust_build_custom_gene_sets(
  work, org_build, lookup, file.path(work, "raw"), cache_build,
  list(tbl = list(map = tbl_res$map, meta = tbl_res$meta))
)
st_go <- build_res$statuses$`GO.custom`
assert_true(startsWith(st_go$status, "ok (custom go_annotation; projected via tbl)"),
            "GO.custom projected collection status")
assert_equal(st_go$format, "go_annotation", "format recorded")
assert_equal(st_go$namespace, "GO", "namespace recorded")
assert_equal(st_go$n_terms, 3L, "GO.custom terms")
assert_equal(st_go$n_genes, 2L, "GO.custom mapped target genes")
assert_equal(st_go$n_source_genes, 3L, "source genes counted before mapping")
assert_equal(st_go$n_mapped_source_genes, 2L, "mapped source genes counted")
assert_equal(st_go$n_unmapped_source_genes, 1L, "unmapped source genes counted")
assert_equal(st_go$unmapped_examples[[1]], "SU", "unmapped example recorded")
assert_near(st_go$mapping_fraction, 2 / 3, "mapping fraction")
assert_equal(st_go$source_sha256, ann_sha_pin, "annotation sha recorded")
assert_equal(st_go$descriptions_sha256, desc_sha_pin, "descriptions sha recorded")
assert_equal(st_go$source_release, "2026-01", "release recorded")
assert_true(!is.null(st_go$source_mtime_utc) && nzchar(st_go$source_mtime_utc),
            "annotation mtime recorded for local source")
assert_true(!is.null(st_go$descriptions_mtime_utc) && nzchar(st_go$descriptions_mtime_utc),
            "descriptions mtime recorded for local source")
assert_equal(st_go$n_terms_with_description, 2L, "descriptions applied")
assert_equal(st_go$n_terms_missing_description, 1L, "missing description counted")
set_go <- data.table::fread(file.path(cache_build, "sets", "GO.custom.tsv.gz"),
                            data.table = FALSE)
assert_true(all(c("term_id", "term_name", "namespace", "gene_id") %in% names(set_go)),
            "normalized TERM2GENE columns")
assert_equal(sort(unique(set_go$gene_id)), c("G1", "G2"), "mapped target gene ids")
assert_equal(sort(set_go$term_name[set_go$term_id == "GO:0000001"]),
             rep("term one", sum(set_go$term_id == "GO:0000001")),
             "description used as term_name")
assert_equal(unique(set_go$term_name[set_go$term_id == "GO:0000003"]),
             "GO:0000003", "term id fallback for missing description")
recs <- ann_prov_records("GO.custom")
roles <- vapply(recs, function(r) if (is.null(r$role)) "" else as.character(r$role), character(1))
assert_true("go_annotation_source" %in% roles, "annotation provenance role")
assert_true("go_descriptions_source" %in% roles, "descriptions provenance role")

# ---- full build_annotation_resources manifest and load_gene_set_collection ---
full_root <- file.path(work, "full_root")
cache_full <- file.path(full_root, "resources", "annotation_cache", "toy")
input_dir <- file.path(full_root, "resources", "inputs")
dir.create(cache_full, recursive = TRUE, showWarnings = FALSE)
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
full_genes <- sprintf("G%02d", 1:12)
data.table::fwrite(data.frame(
  gene_id = full_genes,
  symbol = paste0("sym", full_genes),
  description = paste0("desc ", full_genes),
  biotype = rep("protein_coding", length(full_genes)),
  entrez = as.character(seq_along(full_genes)),
  stringsAsFactors = FALSE
), file.path(cache_full, "annotation.tsv"), sep = "\t", na = "NA")
full_ann <- file.path(input_dir, "go_annotation.tsv")
writeLines(c(
  paste0(full_genes[1:10], "\tGO:0000001"),
  paste0(full_genes[c(11, 12)], "\tGO:0000002"),
  "G01\tGO:0000003",
  "G02\tGO:0000003"
), full_ann)
full_desc <- file.path(input_dir, "go_descriptions.tsv")
writeLines(c(
  "GO:0000001\tterm one",
  "GO:0000002\tterm two"
), full_desc)
full_org <- list(
  profile_key = "custom", code = "toy", name = "Toy GO", kingdom = "custom",
  legacy = FALSE, gene_sets = list("GO.custom"), kegg = list(mode = "none"),
  wikipathways = NULL,
  custom_gene_sets = list(list(
    id = "GO.custom", label = "Curated GO annotation", format = "go_annotation",
    annotation = "resources/inputs/go_annotation.tsv",
    descriptions = "resources/inputs/go_descriptions.tsv",
    namespace = "GO", release = "2026-01",
    annotation_sha256 = ann_sha256_file(full_ann),
    descriptions_sha256 = ann_sha256_file(full_desc)
  ))
)
manifest <- build_annotation_resources(full_root, full_org)
assert_equal(manifest$step, "annotation_resources", "manifest step")
assert_true("GO.custom" %in% unlist(manifest$gene_sets), "GO.custom listed in manifest gene_sets")
goc <- manifest$collections$`GO.custom`
assert_true(startsWith(goc$status, "ok (custom go_annotation)"), "manifest GO.custom status")
assert_equal(goc$n_terms, 3L, "manifest GO.custom terms")
assert_equal(goc$n_genes, 12L, "manifest GO.custom genes")
assert_equal(goc$n_source_genes, 12L, "manifest GO.custom source genes")
assert_equal(goc$n_mapped_source_genes, 12L, "manifest GO.custom mapped source genes")
assert_equal(goc$n_unmapped_source_genes, 0L, "manifest GO.custom unmapped source genes")
assert_equal(goc$n_terms_with_description, 2L, "manifest descriptions matched")
assert_equal(goc$n_terms_missing_description, 1L, "manifest missing descriptions")
assert_equal(goc$source_sha256, ann_sha256_file(full_ann), "manifest annotation sha")
assert_equal(goc$descriptions_sha256, ann_sha256_file(full_desc), "manifest descriptions sha")
assert_equal(goc$source_release, "2026-01", "manifest release recorded")
assert_equal(goc$descriptions_release, "2026-01", "manifest descriptions release recorded")
assert_true(!is.null(goc$provenance$collection_sha256) &&
              identical(goc$provenance$collection_sha256,
                        ann_sha256_file(file.path(cache_full, "sets", "GO.custom.tsv.gz"))),
            "manifest collection provenance checksum")
prov_roles <- vapply(goc$provenance$sources,
                     function(r) if (is.null(r$role)) "" else as.character(r$role),
                     character(1))
assert_true("go_annotation_source" %in% prov_roles &&
              "go_descriptions_source" %in% prov_roles,
            "manifest provenance records both GO annotation sources")
prov_shas <- vapply(goc$provenance$sources,
                    function(r) if (is.null(r$sha256)) "" else as.character(r$sha256),
                    character(1))
assert_true(ann_sha256_file(full_ann) %in% prov_shas &&
              ann_sha256_file(full_desc) %in% prov_shas,
            "manifest provenance records source checksums")
fingerprint <- custom_annotation_source_fingerprint(full_root, full_org)
assert_equal(length(fingerprint), 2L, "profile fingerprint tracks both GO source files")
assert_true(all(vapply(fingerprint, function(x) {
  isTRUE(x$exists) && !is.na(x$mtime) && nzchar(x$sha256)
}, logical(1))), "fingerprint records path mtime sha256")
manifest_disk <- jsonlite::fromJSON(
  file.path(cache_full, "annotation.manifest.json"), simplifyVector = FALSE
)
assert_true(is.list(manifest_disk$collections$`GO.custom`),
            "GO.custom persisted in annotation.manifest.json")
coll <- load_gene_set_collection(full_root, full_org, "GO.custom")
assert_true(!is.null(coll), "load_gene_set_collection loads GO.custom")
assert_equal(coll$n_terms, 3L, "loaded collection terms")
assert_equal(unname(coll$term_name[["GO:0000001"]]), "term one",
             "loaded TERM2NAME uses description")
assert_equal(unname(coll$term_name[["GO:0000003"]]), "GO:0000003",
             "loaded TERM2NAME falls back to term id")
assert_equal(sort(unique(coll$terms[["GO:0000001"]])), full_genes[1:10],
             "loaded term gene set")

# Case-insensitive GO min-size policy covers GO.custom (id starts with GO.).
if (file.exists(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))) {
  source(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))
  assert_equal(modern_de_geneset_size_bounds("GO.custom", "cache")$min_size, 15L,
               "GO.custom uses GO/MSigDB min-size policy")
}

# ---- integration: enrichment on the synthetic GO.custom collection -----------
if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  cat("SKIP: clusterProfiler not installed; direct GO.custom enrichment test skipped\n")
} else {
  t2g <- as.data.frame(coll$term2gene, stringsAsFactors = FALSE)
  names(t2g) <- c("term", "gene")
  t2n <- as.data.frame(coll$term2name, stringsAsFactors = FALSE)
  names(t2n) <- c("term", "name")
  enr <- clusterProfiler::enricher(
    gene = full_genes[1:10], universe = full_genes,
    TERM2GENE = t2g, TERM2NAME = t2n,
    pvalueCutoff = 1, pAdjustMethod = "BH", qvalueCutoff = 1,
    minGSSize = 1, maxGSSize = 500
  )
  enr_df <- as.data.frame(enr)
  assert_true("GO:0000001" %in% enr_df$ID, "enricher reports GO:0000001")
  assert_equal(enr_df$Description[enr_df$ID == "GO:0000001"][1], "term one",
               "enricher uses GO.custom term description")
  assert_equal(as.integer(enr_df$Count[enr_df$ID == "GO:0000001"][1]), 10L,
               "enricher overlap count for GO:0000001")
}

need_full <- c("clusterProfiler", "enrichplot", "ggplot2", "stringr")
if (!all(vapply(need_full, function(p) requireNamespace(p, quietly = TRUE), logical(1)))) {
  cat("SKIP: enrichplot/stringr stack not installed; full enrichplot_viz GO.custom test skipped\n")
} else {
  ep_root <- file.path(work, "ep_root")
  dir.create(ep_root, recursive = TRUE, showWarnings = FALSE)
  wf_link <- file.path(ep_root, "workflow")
  if (!file.symlink(file.path(root, "workflow"), wf_link)) {
    stop("cannot create workflow symlink for enrichplot integration test: ", wf_link)
  }
  ep_cache <- file.path(ep_root, "resources", "annotation_cache", "toy")
  dir.create(ep_cache, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(ep_root, "resources", "inputs"), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(cache_full, "annotation.tsv"), file.path(ep_cache, "annotation.tsv"))
  file.copy(full_ann, file.path(ep_root, "resources", "inputs", "go_annotation.tsv"))
  file.copy(full_desc, file.path(ep_root, "resources", "inputs", "go_descriptions.tsv"))
  ep_org <- full_org
  ep_org$name <- "Toy GO enrichplot"
  ep_manifest <- build_annotation_resources(ep_root, ep_org)
  assert_true(startsWith(ep_manifest$collections$`GO.custom`$status, "ok (custom go_annotation)"),
              "enrichplot fixture GO.custom built")
  modern_dir <- file.path(ep_root, "results", "models", "m1", "modern")
  dir.create(modern_dir, recursive = TRUE, showWarnings = FALSE)
  de <- data.frame(
    gene_id = full_genes,
    logFC = c(rep(2, 10), rep(0, 2)),
    padj = c(rep(0.001, 10), rep(0.9, 2)),
    t = c(rep(3, 10), rep(0, 2)),
    stringsAsFactors = FALSE
  )
  de_path <- file.path(modern_dir, "de_limma_trend.tsv")
  data.table::fwrite(de, de_path, sep = "\t")
  jsonlite::write_json(list(
    step = "modern_de", model = "M1", slug = "m1", organism = "toy",
    method = "deseq2/limma", files = list("de_limma_trend.tsv"),
    file_sizes = list(de_limma_trend.tsv = file.info(de_path)$size),
    features = list("limma_trend")
  ), file.path(modern_dir, "modern_de.manifest.json"),
  auto_unbox = TRUE, pretty = TRUE, null = "null")
  org_b64 <- base64enc::base64encode(charToRaw(as.character(
    jsonlite::toJSON(ep_org, auto_unbox = TRUE, null = "null")
  )))
  ep_log <- file.path(work, "enrichplot_viz.log")
  ep_status <- suppressWarnings(system2(
    rscript,
    args = c(
      shQuote(file.path(ep_root, "workflow", "scripts", "step_enrichplot_viz.R")),
      "--root", shQuote(ep_root), "--results-dir", shQuote(file.path(ep_root, "results")),
      "--species", "toy", "--organism-profile-b64", shQuote(org_b64),
      "--model", "M1", "--slug", "m1", "--min-ora-genes", "10", "--ora-top-n", "12",
      "--padj-cut", "0.05", "--lfc-cut", "1"
    ),
    stdout = ep_log, stderr = ep_log
  ))
  log_tail <- if (file.exists(ep_log)) paste(tail(readLines(ep_log, warn = FALSE), 20), collapse = "\n") else ""
  assert_equal(as.integer(ep_status), 0L,
               paste0("step_enrichplot_viz.R exit status; log tail: ", log_tail))
  ora_path <- file.path(ep_root, "results", "models", "m1", "enrichplot", "ora_GO.custom.tsv")
  assert_true(file.exists(ora_path), "enrichplot wrote ora_GO.custom.tsv")
  ora <- data.table::fread(ora_path, data.table = FALSE)
  assert_true(nrow(ora) >= 1L, "GO.custom ORA returned at least one term")
  assert_true("GO:0000001" %in% ora$ID, "GO.custom ORA reports GO:0000001")
  assert_equal(ora$Description[ora$ID == "GO:0000001"][1], "term one",
               "GO.custom ORA description from descriptions file")
  ep_manifest_out <- jsonlite::fromJSON(
    file.path(ep_root, "results", "models", "m1", "enrichplot", "enrichplot.manifest.json"),
    simplifyVector = FALSE
  )
  assert_true("GO.custom" %in% unlist(ep_manifest_out$gene_sets),
              "enrichplot manifest records GO.custom")
  flat_ora <- list()
  for (el in ep_manifest_out$ora) {
    if (is.list(el) && is.null(el$database)) {
      for (inner in el) flat_ora[[length(flat_ora) + 1L]] <- inner
    } else {
      flat_ora[[length(flat_ora) + 1L]] <- el
    }
  }
  ora_status <- vapply(flat_ora, function(x) {
    if (identical(unlist(x$database)[1], "GO.custom")) {
      as.character(unlist(x$status)[1])
    } else {
      ""
    }
  }, character(1))
  assert_true(any(grepl("^ok \\(", ora_status)),
              paste0("enrichplot manifest GO.custom status ok; ora=",
                     jsonlite::toJSON(ep_manifest_out$ora, auto_unbox = TRUE)))
  cat("OK: enrichplot_viz integration produced GO.custom ORA results\n")
  unlink(ep_root, recursive = TRUE, force = TRUE)
}

cat("OK: R GO.custom parser/manifest tests passed\n")
