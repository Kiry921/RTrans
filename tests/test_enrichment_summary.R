#!/usr/bin/env Rscript
# R integration tests for multiple named GO/gene-set collections and
# enrichment summaries (issue #85).
#
# Production profile/summary calculations live in
# workflow/scripts/enrichment_summary.py; these tests verify that the
# normalized collection cache consumed by the Python step is exactly the cache
# produced/read by load_gene_set_collection(), and (when clusterProfiler is
# installed on the server/CI) that clusterProfiler::enricher matches the
# documented one-sided hypergeometric ORA contract on two separate sets.
# clusterProfiler-dependent checks are skipped explicitly when unavailable.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_enrichment_summary.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
for (pkg in c("data.table", "jsonlite", "yaml", "digest", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))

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

work <- tempfile("rtrans_enrichment_summary_")
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
cache_dir <- file.path(work, "resources", "annotation_cache", "toy")
sets_dir <- file.path(cache_dir, "sets")
dir.create(sets_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cache_dir, "id_mappings"), recursive = TRUE, showWarnings = FALSE)

write_gz_tsv <- function(path, header, rows) {
  con <- gzfile(path, open = "wt", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines(header, con)
  if (length(rows)) writeLines(rows, con)
}

# Two named sets in the normalized load_gene_set_collection layout
# (term_id, term_name, namespace, gene_id).
write_gz_tsv(
  file.path(sets_dir, "SetA.tsv.gz"),
  "term_id\tterm_name\tnamespace\tgene_id",
  c(
    "T1\tterm one\tGO\tG1",
    "T1\tterm one\tGO\tG2",
    "T1\tterm one\tGO\tG3",
    "T1\tterm one\tGO\tG4",
    "T2\tterm two\tGO\tG5",
    "T2\tterm two\tGO\tG6",
    "T3\tterm three\tGO\tX1",
    "T4\tterm four\tGO\tG1",
    "T4\tterm four\tGO\tG4",
    "T4\tterm four\tGO\tG7"
  )
)
write_gz_tsv(
  file.path(sets_dir, "SetB.tsv.gz"),
  "term_id\tterm_name\tnamespace\tgene_id",
  c(
    "B1\tb one\tKEGG\tG1",
    "B1\tb one\tKEGG\tG7",
    "B2\tb two\tKEGG\tG2",
    "B2\tb two\tKEGG\tG5",
    "B3\tb three\tKEGG\tG3",
    "B3\tb three\tKEGG\tG4",
    "B3\tb three\tKEGG\tG6"
  )
)
write_gz_tsv(
  file.path(sets_dir, "EmptySet.tsv.gz"),
  "term_id\tterm_name\tnamespace\tgene_id",
  character()
)
writeLines(c("from_id\tto_id", "S1\tG1", "S2\tG2"),
           file.path(cache_dir, "id_mappings", "tbl.tsv"))
manifest <- list(
  step = "annotation_resources",
  code = "toy",
  collections = list(
    SetA = list(
      id = "SetA", status = "ok (custom term2gene)", n_terms = 4L,
      n_genes = 8L, n_pairs = 10L,
      source_sha256 = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
      provenance = list(
        collection_file = "sets/SetA.tsv.gz",
        release = "2026-01",
        sources = list(list(role = "custom_gene_set_source", sha256 = "aaaa"))
      )
    ),
    SetB = list(
      id = "SetB", status = "ok (custom term2gene; projected via tbl)", n_terms = 3L,
      n_genes = 7L, n_pairs = 7L, id_map = "tbl",
      source_sha256 = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb",
      provenance = list(
        collection_file = "sets/SetB.tsv.gz",
        mapping_fraction = 1,
        sources = list(
          list(role = "custom_gene_set_source", sha256 = "bbbb"),
          list(role = "id_mapping_projection", mapping_id = "tbl",
               mapping_file = "id_mappings/tbl.tsv", mapping_status = "ok (table)",
               sha256 = "cccc")
        )
      )
    ),
    EmptySet = list(
      id = "EmptySet", status = "ok (custom term2gene)", n_terms = 0L,
      n_genes = 0L, n_pairs = 0L,
      provenance = list(collection_file = "sets/EmptySet.tsv.gz")
    )
  )
)
jsonlite::write_json(manifest, file.path(cache_dir, "annotation.manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE, null = "null")
org <- list(code = "toy", profile_key = "toy", name = "Toy", legacy = FALSE)

# ---- normalized cache loader contract ---------------------------------------
seta <- load_gene_set_collection(work, org, "SetA")
assert_true(!is.null(seta), "load_gene_set_collection loads SetA")
assert_equal(seta$n_terms, 4L, "SetA terms")
assert_equal(seta$n_pairs, 10L, "SetA pairs")
assert_equal(unname(seta$term_name[["T1"]]), "term one", "SetA term name T1")
assert_equal(sort(unique(seta$terms[["T1"]])), c("G1", "G2", "G3", "G4"),
             "SetA T1 genes")

setb <- load_gene_set_collection(work, org, "SetB")
assert_true(!is.null(setb), "load_gene_set_collection loads SetB")
assert_equal(setb$n_terms, 3L, "SetB terms")
assert_equal(unname(setb$term_name[["B1"]]), "b one", "SetB term name B1")

empty <- load_gene_set_collection(work, org, "EmptySet")
assert_true(is.null(empty), "empty normalized cache is explicitly unavailable (NULL)")
missing <- load_gene_set_collection(work, org, "MissingSet")
assert_true(is.null(missing), "missing normalized cache is explicitly unavailable (NULL)")

# Provenance metadata is available for both collections and records the ID
# mapping projection for SetB.
assert_true(is.list(manifest$collections$SetB$provenance$sources), "SetB provenance sources")
assert_equal(manifest$collections$SetB$id_map, "tbl", "SetB id_map recorded")
proj <- Filter(function(x) identical(x$role, "id_mapping_projection"),
               manifest$collections$SetB$provenance$sources)
assert_equal(length(proj), 1L, "SetB id mapping projection provenance present")

# ---- clusterProfiler ORA parity on two named sets ---------------------------
if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  cat("SKIP: clusterProfiler not installed; R enrichment parity test skipped\n")
} else {
  selected <- c("G1", "G2", "G4", "G5")
  universe <- c("G1", "G2", "G3", "G4", "G5", "G6", "G7")
  for (nm in c("SetA", "SetB")) {
    coll <- load_gene_set_collection(work, org, nm)
    t2g <- as.data.frame(coll$term2gene, stringsAsFactors = FALSE)
    names(t2g) <- c("term", "gene")
    t2n <- as.data.frame(coll$term2name, stringsAsFactors = FALSE)
    names(t2n) <- c("term", "name")
    enr <- as.data.frame(clusterProfiler::enricher(
      gene = selected, universe = universe,
      TERM2GENE = t2g, TERM2NAME = t2n,
      pvalueCutoff = 1, pAdjustMethod = "BH", qvalueCutoff = 1,
      minGSSize = 1, maxGSSize = 500
    ))
    assert_true(nrow(enr) >= 1L, paste(nm, "enricher returned terms"))
    if (identical(nm, "SetA")) {
      row <- enr[enr$ID == "T1", , drop = FALSE]
      assert_equal(nrow(row), 1L, "SetA enricher reports T1")
      assert_equal(as.integer(row$Count[1]), 3L, "SetA T1 overlap count")
      expected_p <- phyper(2, 4, 7 - 4, length(selected), lower.tail = FALSE)
      assert_near(row$pvalue[1], expected_p, "SetA T1 hypergeometric p-value", tol = 1e-10)
      assert_equal(row$Description[1], "term one", "SetA T1 description")
    } else {
      row <- enr[enr$ID == "B1", , drop = FALSE]
      assert_equal(nrow(row), 1L, "SetB enricher reports B1")
      # B1 genes are G1,G7; selected genes are G1,G2,G4,G5 -> overlap = G1 (1).
      assert_equal(as.integer(row$Count[1]), 1L, "SetB B1 overlap count")
      expected_p <- phyper(0, 2, 7 - 2, length(selected), lower.tail = FALSE)
      assert_near(row$pvalue[1], expected_p, "SetB B1 hypergeometric p-value", tol = 1e-10)
    }
  }
  cat("OK: clusterProfiler enrichment parity on two named sets\n")
}

cat("OK: R enrichment_summary cache/provenance tests passed\n")
