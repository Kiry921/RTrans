#!/usr/bin/env Rscript
# Tests for miRNA input mode R integration (issue #91):
#   * identifier classification preserving mature/pre-miRNA/pri-miRNA IDs
#   * miRBase-style annotation cache builder (no biomaRt/GO/gene-set fallback)
#   * modern_de design stage and QC on a synthetic miRNA count table with
#     explicit --input-mode-b64 metadata and no miRNA annotation configured.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_mirna_mode.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

for (pkg in c("data.table", "jsonlite", "base64enc", "yaml", "ggplot2", "ggrepel")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

b64_json <- function(obj) {
  txt <- jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(txt)))
}

work <- tempfile("rtrans_mirna_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)

# ---- 1. identifier classification preserves mature/precursor/primary -------
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "annotation_resources.R"))

ids <- c("hsa-miR-21-5p", "hsa-mir-21", "hsa-pri-mir-21", "Mir21", "TP53")
cls <- mirna_classify_ids(ids)
assert_true(identical(cls, c("mature", "precursor", "primary", "other", "other")),
            paste("unexpected classes:", paste(cls, collapse = ",")))

# ---- 2. miRBase-style annotation cache builder ------------------------------
ann_root <- file.path(work, "mirna_project")
dir.create(ann_root, recursive = TRUE)
table_path <- file.path(work, "mirna_annotation.tsv")
write_tsv(data.frame(
  mirna_id = c("hsa-miR-21-5p", "hsa-mir-21", "hsa-pri-mir-21", "hsa-let-7a-5p"),
  mirna_type = c("mature", "precursor", "primary", "mature"),
  symbol = c("miR-21-5p", "mir-21", "pri-mir-21", "let-7a-5p"),
  stringsAsFactors = FALSE
), table_path)
targets_path <- file.path(work, "targets.tsv")
write_tsv(data.frame(gene = c("TP53", "EGFR"), mirna = c("hsa-miR-21-5p", "hsa-let-7a-5p"),
                     stringsAsFactors = FALSE), targets_path)
direct_path <- file.path(work, "direct.tsv")
write_tsv(data.frame(mirna_id = "hsa-miR-21-5p", term_id = "GO:0006915",
                     stringsAsFactors = FALSE), direct_path)

org <- list(
  code = "hsa", profile_key = "human", name = "Homo sapiens",
  kingdom = "animal", legacy = TRUE, input_mode = "mirna"
)
mirna_cfg <- list(
  format = "mirbase_tsv",
  table = list(path = table_path),
  id_column = "mirna_id",
  type_column = "mirna_type",
  symbol_column = "symbol",
  target_genes = list(path = targets_path, gene_column = "gene",
                      mirna_column = "mirna", direction = "gene_to_mirna"),
  direct_annotation = list(path = direct_path, mirna_column = "mirna_id",
                           term_column = "term_id")
)
m <- build_mirna_annotation_resources(ann_root, org, mirna_cfg = mirna_cfg)
assert_true(identical(m$input_mode, "mirna"), "annotation manifest must record miRNA mode")
ann_tab <- data.table::fread(
  file.path(ann_root, "resources", "annotation_cache", "hsa", "annotation.tsv"),
  data.table = FALSE, check.names = FALSE
)
assert_true(identical(ann_tab$gene_id, c("hsa-miR-21-5p", "hsa-mir-21", "hsa-pri-mir-21", "hsa-let-7a-5p")),
            "miRNA identifiers must be preserved verbatim")
assert_true(identical(ann_tab$biotype, c("mirna_mature", "mirna_precursor", "mirna_primary", "mirna_mature")),
            paste("identifier classes must stay separate:", paste(ann_tab$biotype, collapse = ",")))
assert_true(identical(m$mirna$target_genes$label, "gene -> miRNA"), "target mapping label must be gene -> miRNA")
assert_true(identical(m$mirna$enrichment_policy$target_relation_label, "gene -> miRNA"),
            "enrichment policy must record gene -> miRNA relation")
assert_true(grepl("skipped", m$collections$go$status, fixed = TRUE),
            "mRNA GO collections must be explicitly skipped")
assert_true(grepl("skipped", m$id_mappings$status, fixed = TRUE),
            "orthology/ID mapping must be explicitly skipped")
assert_true(isTRUE(m$annotation$mrna_annotation_bypassed), "mRNA annotation bypass must be recorded")

# ---- 3. synthetic miRNA counts through modern_de design and QC --------------
samples_path <- file.path(work, "samples.tsv")
write_tsv(data.frame(
  "Sample names" = c("ctrl_1", "ctrl_2", "treat_1", "treat_2"),
  Condition = c("control", "control", "treatment", "treatment"),
  check.names = FALSE, stringsAsFactors = FALSE
), samples_path)
mirna_ids <- c("hsa-miR-21-5p", "hsa-let-7a-5p", "hsa-mir-21", "hsa-pri-mir-21",
               "hsa-miR-155-5p", "hsa-miR-29b-3p")
counts_dir <- file.path(work, "counts")
dir.create(counts_dir)
set.seed(7)
mat <- sapply(seq_len(4), function(j) as.integer(round(50 + seq_along(mirna_ids) * 10 + (j %% 2) * 20 + rnorm(length(mirna_ids), 0, 3))))
for (j in seq_len(4)) {
  s <- c("ctrl_1", "ctrl_2", "treat_1", "treat_2")[j]
  write.table(data.frame(mirna_ids, mat[, j]), file.path(counts_dir, paste0(s, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
input_mode_b64 <- b64_json(list(
  mode = "mirna", source = "explicit",
  labels = list(feature = "miRNA", feature_transition = "gene -> miRNA"),
  detection = list(status = "explicit", reason = "explicit input_type=mirna"),
  annotation = list(configured = FALSE, status = "not_configured")
))

res_dir <- file.path(work, "results_de")
log_file <- file.path(work, "modern_de.log")
args <- c(
  file.path(root, "workflow", "scripts", "step_modern_de.R"),
  "--root", root, "--results-dir", res_dir, "--species", "human",
  "--input-mode-b64", input_mode_b64,
  "--model", "Condition", "--slug", "mirna_model",
  "--samples", samples_path, "--features", "", "--gene-sets", "none",
  "--counts-dir", counts_dir, "--counts-suffix", ".txt",
  "--counts-cache-auto-max-bytes", "0"
)
status <- system2(rscript, vapply(args, shQuote, character(1)), stdout = log_file, stderr = log_file)
log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
assert_true(status == 0, paste("modern_de miRNA run failed:", log_text))
md_manifest <- jsonlite::fromJSON(
  file.path(res_dir, "models", "mirna_model", "modern", "modern_de.manifest.json"),
  simplifyVector = FALSE
)
assert_true(identical(md_manifest$input_mode$mode, "mirna"), "modern_de manifest must record miRNA mode")
assert_true(identical(md_manifest$feature_label, "gene -> miRNA"), "modern_de manifest must record gene -> miRNA label")
assert_true(identical(as.character(md_manifest$annotation_status), "unavailable_in_mirna_mode_no_mirna_annotation"),
            paste("missing miRNA annotation must be explicit, got", md_manifest$annotation_status))

qc_dir <- file.path(work, "results_qc")
qc_log <- file.path(work, "qc.log")
qc_args <- c(
  file.path(root, "workflow", "scripts", "step_qc.R"),
  "--root", root, "--results-dir", qc_dir, "--species", "human",
  "--input-mode-b64", input_mode_b64,
  "--samples", samples_path, "--counts-dir", counts_dir, "--counts-suffix", ".txt",
  "--counts-cache-auto-max-bytes", "0",
  "--models-b64", b64_json(list(list(name = "Condition", slug = "condition", formula = "~ Condition"))),
  "--qc-b64", b64_json(list())
)
status_qc <- system2(rscript, vapply(qc_args, shQuote, character(1)), stdout = qc_log, stderr = qc_log)
qc_log_text <- if (file.exists(qc_log)) paste(readLines(qc_log, warn = FALSE), collapse = "\n") else ""
assert_true(status_qc == 0, paste("QC miRNA run failed:", qc_log_text))
qc_manifest <- jsonlite::fromJSON(file.path(qc_dir, "qc", "qc.manifest.json"), simplifyVector = FALSE)
assert_true(identical(qc_manifest$input_mode$mode, "mirna"), "qc manifest must record miRNA mode")
assert_true(identical(qc_manifest$feature_label, "gene -> miRNA"), "qc manifest must record gene -> miRNA label")

cat("miRNA mode R tests passed\n")
