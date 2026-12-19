#!/usr/bin/env Rscript
# Tests for declarative custom gene sets and ID mapping/orthology projection
# (issue #28).  Synthetic fixtures only: no network access and no real DIAMOND
# binary is required (a small mock executable is generated in tempdir).

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_custom_annotation.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
for (pkg in c("data.table", "jsonlite", "yaml", "digest", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}
source(file.path(root, "workflow", "scripts", "common.R"))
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

work <- tempfile("rtrans_custom_annotation_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- parsing helpers: GMT and term2gene -------------------------------------
gmt_path <- file.path(work, "sets.gmt")
writeLines(c(
  "# comment",
  "Pathway_A\tdescription A\tG1\tG2\tG2",
  "Pathway_B\tdescription B\tG2\tG3",
  "broken line without genes",
  "Pathway_C\tdescription C\t"
), gmt_path)
gmt_rows <- cust_parse_gmt_rows(gmt_path, "custom", list())
assert_true(nrow(gmt_rows$rows) == 4L, "GMT parses 4 valid unique term-gene pairs")
assert_equal(gmt_rows$n_invalid, 2L, "GMT counts invalid lines explicitly")
assert_equal(sort(unique(gmt_rows$rows$term_id)), c("Pathway_A", "Pathway_B"), "GMT term ids")
assert_equal(sort(unique(gmt_rows$rows$gene_raw)), c("G1", "G2", "G3"), "GMT genes")

t2g_path <- file.path(work, "terms.tsv.gz")
con <- gzfile(t2g_path, "wt")
writeLines(c(
  "gene\tGO\tDescription\tlevel",
  "g1\tGO:0001\tterm one\tbiological_process",
  "g1\tGO:0001\tterm one\tbiological_process",
  "g2\tGO:0002\tterm two\tmolecular_function",
  "g3\tGO:0001\tterm one\tmolecular_function"
), con)
close(con)
t2g <- cust_parse_term2gene_rows(
  t2g_path, "GO", list(gene_id_column = "gene", term_id_column = "GO",
                       term_name_column = "Description", namespace_column = "level",
                       filter_column = "level", filter_values = list("biological_process")), "my_go"
)
assert_true(nrow(t2g$rows) == 1L, "term2gene supports gzip, columns, dedup and filter")
assert_equal(t2g$rows$term_id, "GO:0001", "filtered term id")
assert_equal(t2g$rows$namespace, "biological_process", "namespace column retained")
assert_equal(t2g$n_filter_dropped, 2L, "filter drop count recorded")
err <- tryCatch(cust_parse_term2gene_rows(t2g_path, "GO", list(gene_id_column = "missing"), "bad"),
                error = function(e) conditionMessage(e))
assert_true(grepl("missing gene_id_column", err, fixed = TRUE), "missing column raises explicit error")

# ---- table ID mapping: best hit, max_targets, evalue filtering ---------------
id_map_tsv <- file.path(work, "map_table.tsv")
writeLines(c(
  "source_id\ttarget_id\tscore\tevalue",
  "S1\tG1\t200\t1e-20",
  "S1\tG2\t100\t1e-10",
  "S1\tG3\t50\t1e-3",
  "S2\tG2\t300\t1e-30",
  "S2\tG1\t40\t1e-2",
  "S3\tG3\t80\t1e-8",
  "S4\tGG\t10\t1e-1"
), id_map_tsv)
ent_tbl <- list(
  id = "tbl", method = "table", path = id_map_tsv,
  from_column = "source_id", to_column = "target_id",
  score_column = "score", evalue_column = "evalue",
  evalue_threshold = NULL, max_evalue = 1e-2, max_targets = 1
)
mapping_dir <- file.path(work, "cache", "id_mappings")
dir.create(mapping_dir, recursive = TRUE, showWarnings = FALSE)
tbl_res <- cust_run_table_mapping(ent_tbl, "tbl", work, file.path(work, "raw"),
                                  file.path(work, "cache"), mapping_dir)
assert_true(startsWith(tbl_res$meta$status, "ok (table mapping"), "table mapping status ok")
assert_equal(tbl_res$meta$n_pairs, 3L, "table mapping keeps one best target per source")
assert_equal(tbl_res$map$from_id, c("S1", "S2", "S3"), "mapped source ids")
assert_equal(tbl_res$map$to_id, c("G1", "G2", "G3"), "best target by score/evalue")
assert_true(!("S4" %in% tbl_res$map$from_id), "row above max_evalue is filtered out")
assert_true(file.exists(file.path(mapping_dir, "tbl.tsv")), "canonical mapping file written")
assert_equal(tbl_res$meta$n_unmapped_source_ids, 1L, "unmapped table source counted")

ent_tbl2 <- ent_tbl
ent_tbl2$id <- "tbl2"; ent_tbl2$max_targets <- 2L
tbl2 <- cust_run_table_mapping(ent_tbl2, "tbl2", work, file.path(work, "raw"),
                               file.path(work, "cache"), mapping_dir)
assert_equal(tbl2$meta$n_pairs, 5L, "max_targets=2 keeps up to two targets per source")
assert_equal(sum(tbl2$map$from_id == "S1"), 2L, "S1 has two targets with max_targets=2")

# table mapping missing column -> explicit failure, no stale map
bad_map <- file.path(work, "bad_map.tsv")
writeLines(c("aaa\tbbb", "S1\tG1"), bad_map)
ent_bad <- list(id = "bad", method = "table", path = bad_map)
bad_res <- tryCatch(cust_run_table_mapping(ent_bad, "bad", work, file.path(work, "raw"),
                                           file.path(work, "cache"), mapping_dir),
                    error = function(e) list(meta = list(status = paste0("failed (", conditionMessage(e), ")"))))
assert_true(grepl("failed", bad_res$meta$status), "malformed mapping table fails explicitly")
assert_true(!file.exists(file.path(mapping_dir, "bad.tsv")), "failed mapping leaves no canonical file")

# ---- DIAMOND mapping helper with a mocked executable + cache reuse -----------
mock_dir <- file.path(work, "mock_diamond")
dir.create(mock_dir, recursive = TRUE, showWarnings = FALSE)
mock_script <- file.path(mock_dir, "diamond")
writeLines(c(
  "#!/usr/bin/env bash",
  "set -euo pipefail",
  "cmd=\"$1\"; shift || true",
  "printf '%s\\n' \"$cmd\" >> \"$(dirname \"$0\")/calls.log\"",
  "case \"$cmd\" in",
  "  version) echo 'diamond version 9.9.9-mock'; exit 0 ;;",
  "  makedb)",
  "    db=''",
  "    while [ $# -gt 0 ]; do",
  "      case \"$1\" in -d) db=\"$2\"; shift 2 ;; *) shift ;; esac",
  "    done",
  "    printf 'mock-db\\n' > \"${db}.dmnd\"",
  "    exit 0 ;;",
  "  blastp)",
  "    out=''",
  "    while [ $# -gt 0 ]; do",
  "      case \"$1\" in --out) out=\"$2\"; shift 2 ;; *) shift ;; esac",
  "    done",
  "    cat > \"$out\" <<'EOF'",
  "SRC1.t1\tG1\t95\t100\t5\t0\t1\t100\t1\t100\t1e-30\t200",
  "SRC1.t1\tG2\t40\t100\t60\t0\t1\t100\t1\t100\t1e-5\t50",
  "SRC2.t1\tG2\t90\t100\t10\t0\t1\t100\t1\t100\t1e-25\t180",
  "SRC2.t1\tG1\t40\t100\t60\t0\t1\t100\t1\t100\t1e-4\t40",
  "SRC3.t1\tG3\t88\t100\t12\t0\t1\t100\t1\t100\t1e-15\t120",
  "EOF",
  "    exit 0 ;;",
  "  *) echo \"unsupported mock diamond command: $cmd\" >&2; exit 2 ;;",
  "esac"
), mock_script)
Sys.chmod(mock_script, mode = "0755")

query_faa <- file.path(work, "query.faa")
subject_faa <- file.path(work, "subject.faa")
writeLines(c(">SRC1.t1", "MAAA", ">SRC2.t1", "MBBB", ">SRC3.t1", "MCCC"), query_faa)
writeLines(c(">G1", "MXXX", ">G2", "MYYY", ">G3", "MZZZ"), subject_faa)
ent_dia <- list(
  id = "dia", method = "diamond", executable = mock_script,
  query_fasta = query_faa, subject_fasta = subject_faa,
  query_id_strip = "\\.t[0-9]+$", subject_id_strip = "",
  evalue = 1e-5, max_targets = 1, threads = 1, mode = "fast"
)
dia_res <- cust_run_diamond_mapping(ent_dia, "dia", work, file.path(work, "raw"),
                                    file.path(work, "cache"), mapping_dir)
assert_true(identical(dia_res$meta$status, "ok (diamond)"), "diamond mapping status ok")
assert_equal(dia_res$meta$tool_version, "diamond version 9.9.9-mock", "diamond version captured")
assert_equal(sort(dia_res$map$from_id), c("SRC1", "SRC2", "SRC3"), "diamond query ids stripped")
assert_equal(dia_res$map$to_id[match("SRC1", dia_res$map$from_id)], "G1", "diamond best hit SRC1->G1")
assert_equal(dia_res$map$to_id[match("SRC2", dia_res$map$from_id)], "G2", "diamond best hit SRC2->G2")
assert_equal(dia_res$meta$n_query_genes, 3L, "diamond query gene count from FASTA headers")
assert_equal(dia_res$meta$n_mapped_query_genes, 3L, "diamond mapped query count")
assert_equal(dia_res$meta$n_unmapped_query_genes, 0L, "diamond unmapped query count")
assert_true(file.exists(file.path(mapping_dir, "dia.tsv")), "diamond canonical map written")
calls_before <- length(readLines(file.path(mock_dir, "calls.log"), warn = FALSE))
dia_cached <- cust_run_diamond_mapping(ent_dia, "dia", work, file.path(work, "raw"),
                                       file.path(work, "cache"), mapping_dir)
assert_true(isTRUE(dia_cached$meta$cache_hit), "second diamond call reuses cache")
calls_after <- length(readLines(file.path(mock_dir, "calls.log"), warn = FALSE))
assert_equal(calls_after, calls_before, "cached diamond call does not invoke executable")
assert_equal(nrow(dia_cached$map), 3L, "cached diamond map reloaded")

ent_dia_missing <- ent_dia
ent_dia_missing$id <- "dia_missing"
ent_dia_missing$executable <- file.path(work, "no-such-diamond")
dia_missing <- cust_run_diamond_mapping(ent_dia_missing, "dia_missing", work, file.path(work, "raw"),
                                        file.path(work, "cache"), mapping_dir)
assert_true(grepl("skipped \\(diamond executable not found", dia_missing$meta$status),
            "missing diamond executable is an explicit skipped status")

# ---- custom collection build with table mapping + reserved/error statuses ----
ann <- data.frame(
  gene_id = c("G1", "G2", "G3"),
  symbol = c("sym1", "sym2", "sym3"),
  description = c("d1", "d2", "d3"),
  biotype = rep("protein_coding", 3),
  entrez = c("1", "2", "3"),
  stringsAsFactors = FALSE
)
lookup <- build_id_lookup(ann)
sets_dir <- file.path(work, "cache_custom", "sets")
dir.create(sets_dir, recursive = TRUE, showWarnings = FALSE)
cache_custom <- file.path(work, "cache_custom")
orig_path <- file.path(work, "orig.tsv")
writeLines(c(
  "gene\tpathway\tpathname\tlevel",
  "S1\tP1\tPathway one\tBP",
  "S2\tP2\tPathway two\tBP",
  "S3\tP3\tPathway three\tMF",
  "SU\tP4\tUnmapped pathway\tBP"
), orig_path)
id_maps_objects <- list(tbl = list(map = tbl_res$map, meta = tbl_res$meta))
org_custom <- list(
  code = "tst", profile_key = "custom", name = "Test", kingdom = "custom", legacy = FALSE,
  gene_sets = list("proj", "bad_reserved", "unmapped_all"),
  id_mappings = list(ent_tbl),
  custom_gene_sets = list(
    list(id = "proj", label = "Projected pathway", namespace = "kegg",
         path = orig_path, format = "term2gene", gene_id_column = "gene",
         term_id_column = "pathway", term_name_column = "pathname",
         namespace_column = "level", filter_column = "level",
         filter_values = list("BP", "MF"), id_map = "tbl"),
    list(id = "bad_reserved", path = gmt_path, format = "gmt"),
    list(id = "unmapped_all", path = orig_path, format = "term2gene",
         gene_id_column = "gene", term_id_column = "pathway",
         term_name_column = "pathname", id_map = "tbl")
  )
)
# Use the built-in reserved name to verify collision rejection.
org_custom$custom_gene_sets[[2]]$id <- "interpro"
custom_res <- cust_build_custom_gene_sets(work, org_custom, lookup,
                                          file.path(work, "raw"), cache_custom, id_maps_objects)
proj_status <- custom_res$statuses$proj
assert_true(startsWith(proj_status$status, "ok (custom term2gene; projected via tbl)"),
            "projected custom collection status")
assert_equal(proj_status$n_terms, 3L, "projected terms")
assert_equal(proj_status$n_genes, 3L, "projected target genes (S1->G1, S2->G2, S3->G3)")
assert_equal(proj_status$n_source_genes, 4L, "source genes include unmapped SU")
assert_equal(proj_status$n_mapped_source_genes, 3L, "mapped source genes")
assert_equal(proj_status$n_unmapped_source_genes, 1L, "unmapped source genes")
assert_equal(proj_status$unmapped_examples[[1]], "SU", "unmapped example recorded")
assert_near(proj_status$mapping_fraction, 0.75, "mapping fraction")
assert_true(file.exists(file.path(sets_dir, "proj.tsv.gz")), "projected set file written")
set_back <- data.table::fread(file.path(sets_dir, "proj.tsv.gz"), data.table = FALSE)
assert_equal(sort(unique(set_back$gene_id)), c("G1", "G2", "G3"), "set file uses target codon gene ids")
assert_true(all(c("term_id", "term_name", "namespace", "gene_id") %in% names(set_back)),
            "set file has canonical TERM2GENE columns")
res_status <- custom_res$statuses$interpro
assert_true(grepl("collides with a built-in collection", res_status$status, fixed = TRUE),
            "reserved custom collection id rejected")
assert_true(!file.exists(file.path(sets_dir, "interpro.tsv.gz")), "reserved id writes no set file")

# Missing source and malformed source statuses are explicit and remove stale files.
stale <- file.path(sets_dir, "missing_src.tsv.gz")
writeLines("stale", stale)
org_bad <- list(code = "tst", custom_gene_sets = list(
  list(id = "missing_src", path = file.path(work, "nope.tsv"), format = "term2gene"),
  list(id = "bad_cols", path = t2g_path, format = "term2gene", gene_id_column = "nope")
))
bad_custom <- cust_build_custom_gene_sets(work, org_bad, lookup, file.path(work, "raw"),
                                          cache_custom, id_maps_objects)
assert_true(grepl("failed \\(missing source file", bad_custom$statuses$missing_src$status),
            "missing source is explicit failed status")
assert_true(!file.exists(stale), "stale set file removed on failure")
assert_true(grepl("failed \\(missing gene_id_column", bad_custom$statuses$bad_cols$status),
            "missing column is explicit failed status")
# Unknown/missing id_map makes the collection fail explicitly.
org_unknown_map <- list(code = "tst", custom_gene_sets = list(
  list(id = "needs_map", path = orig_path, format = "term2gene",
       gene_id_column = "gene", term_id_column = "pathway", id_map = "nope")
))
unknown_res <- cust_build_custom_gene_sets(work, org_unknown_map, lookup,
                                           file.path(work, "raw"), cache_custom, id_maps_objects)
assert_true(grepl("id mapping 'nope' unavailable", unknown_res$statuses$needs_map$status, fixed = TRUE),
            "unknown id mapping reference fails explicitly")

# ---- full build_annotation_resources manifest integration --------------------
full_root <- file.path(work, "full_root")
cache_full <- file.path(full_root, "resources", "annotation_cache", "tst")
dir.create(cache_full, recursive = TRUE, showWarnings = FALSE)
ann_long <- data.frame(
  gene_id = c("G1", "G2", "G3"),
  symbol = c("sym1", "sym2", "sym3"),
  description = c("desc one", "desc two", "desc three"),
  biotype = rep("protein_coding", 3),
  entrez = c("1", "2", "3"),
  stringsAsFactors = FALSE
)
data.table::fwrite(ann_long, file.path(cache_full, "annotation.tsv"), sep = "\t", na = "NA")
full_org <- list(
  profile_key = "custom", code = "tst", name = "Test", kingdom = "custom", legacy = FALSE,
  gene_sets = list("my_gmt", "proj"),
  kegg = list(mode = "none"), wikipathways = NULL,
  id_mappings = list(ent_tbl),
  custom_gene_sets = list(
    list(id = "my_gmt", path = gmt_path, format = "gmt"),
    list(id = "proj", path = orig_path, format = "term2gene",
         gene_id_column = "gene", term_id_column = "pathway",
         term_name_column = "pathname", id_map = "tbl")
  )
)
manifest <- build_annotation_resources(full_root, full_org)
assert_equal(manifest$step, "annotation_resources", "manifest step")
assert_true(startsWith(manifest$collections$my_gmt$status, "ok (custom gmt)"), "manifest GMT status")
assert_equal(manifest$collections$my_gmt$n_terms, 2L, "manifest GMT terms")
assert_true(startsWith(manifest$collections$proj$status, "ok (custom term2gene; projected via tbl)"),
            "manifest projected status")
assert_true(startsWith(manifest$id_mappings$tbl$status, "ok (table mapping"), "manifest mapping status")
assert_true(file.exists(file.path(cache_full, "sets", "my_gmt.tsv.gz")), "manifest GMT set written")
assert_true(file.exists(file.path(cache_full, "sets", "proj.tsv.gz")), "manifest projected set written")
assert_true(file.exists(file.path(cache_full, "id_mappings", "tbl.tsv")), "manifest mapping file written")
manifest_disk <- jsonlite::fromJSON(file.path(cache_full, "annotation.manifest.json"),
                                    simplifyVector = FALSE)
assert_true(is.list(manifest_disk$id_mappings$tbl), "id_mappings persisted in analysis manifest")

# ---- annotation_coverage CLI receives effective merged config via --config-b64
cov_root <- file.path(work, "cov_effective")
cov_cache <- file.path(cov_root, "resources", "annotation_cache", "tst")
cov_counts <- file.path(cov_root, "custom_counts")
dir.create(cov_cache, recursive = TRUE, showWarnings = FALSE)
dir.create(cov_counts, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(data.frame(
  gene_id = c("G1", "G2"), symbol = c("sym1", "sym2"),
  description = c("d1", "d2"), biotype = c("protein_coding", "protein_coding"),
  entrez = c("1", "2"), stringsAsFactors = FALSE
), file.path(cov_cache, "annotation.tsv"), sep = "\t", na = "NA")
write_json_file(list(
  profile_key = "custom", code = "tst", name = "Coverage test",
  kingdom = "custom", legacy = FALSE, gene_sets = list()
), file.path(cov_cache, "organism_profile.json"))
write_json_file(list(
  step = "annotation_resources", organism = "custom", code = "tst",
  gene_sets = list(), collections = list(), id_mappings = list()
), file.path(cov_cache, "annotation.manifest.json"))
cov_samples <- file.path(cov_root, "samples.tsv")
writeLines(c("Sample names\tCondition", "S1\ta"), cov_samples)
writeLines(c("G1\t1", "G2\t2", "G3\t3"), file.path(cov_counts, "S1.txt"))
cov_cfg <- list(
  species = "other",
  organism = list(profile = "custom", code = "tst"),
  samples = cov_samples,
  counts = list(dir = cov_counts, suffix = ".txt", table = NULL),
  merge_samples_separator = ","
)
cov_cfg_b64 <- base64enc::base64encode(charToRaw(jsonlite::toJSON(cov_cfg, auto_unbox = TRUE)))
cov_out <- file.path(cov_root, "annotation_coverage")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
cov_log <- file.path(cov_root, "coverage_cli.log")
cov_status <- suppressWarnings(system2(
  rscript,
  args = c(shQuote(file.path(root, "workflow", "scripts", "step_annotation_coverage.R")),
           "--root", shQuote(root), "--species", "custom",
           "--config-b64", shQuote(cov_cfg_b64),
           "--cache-dir", shQuote(cov_cache), "--results-dir", shQuote(cov_root),
           "--out-dir", shQuote(cov_out), "--min-set-size", "1", "--max-set-size", "10"),
  stdout = cov_log, stderr = cov_log
))
assert_equal(as.integer(cov_status), 0L,
             paste0("step_annotation_coverage.R --config-b64 exit status; log: ",
                    paste(tail(readLines(cov_log, warn = FALSE), 5), collapse = " | ")))
cov_ids <- data.table::fread(file.path(cov_out, "identifier_mapping.tsv"), data.table = FALSE)
cov_iu <- cov_ids[cov_ids$scope == "input_universe", , drop = FALSE]
assert_equal(cov_iu$status[1], "measured", "config-b64 input universe measured")
assert_equal(as.integer(cov_iu$total[1]), 3L, "config-b64 uses override counts total IDs")
assert_equal(as.integer(cov_iu$matched[1]), 2L, "config-b64 matched annotation IDs")
assert_near(as.numeric(cov_iu$fraction[1]), 2 / 3, "config-b64 input universe mapping fraction", tol = 1e-6)

cat("OK: R custom annotation tests passed (", work, ")\n", sep = "")
