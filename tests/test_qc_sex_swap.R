#!/usr/bin/env Rscript
# Tests for issue #46 opt-in sex-marker and sample-identity/duplicate-expression
# QC diagnostics in workflow/scripts/step_qc.R.
# Covers: opt-in default (no changes), concordant/mismatched/unavailable/
# ambiguous biological sex metadata, unsupported organism (not_applicable),
# missing marker genes (not_applicable), sample high-similarity unexpected
# pairs, duplicate-expression pairs, expected high-similarity pairs, self-pair
# exclusion, manifest/tsv/html limitations and sample preservation.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_qc_sex_swap.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
script <- file.path(root, "workflow", "scripts", "step_qc.R")
stopifnot(file.exists(script))

for (pkg in c("data.table", "jsonlite", "base64enc", "yaml")) {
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

run_qc <- function(work, name, samples, counts_dir, models = list(),
                   qc_cfg = NULL, species = "human") {
  res_dir <- file.path(work, paste0("results_", name))
  log_file <- file.path(work, paste0("log_", name, ".txt"))
  args <- c(
    script, "--root", root, "--results-dir", res_dir, "--species", species,
    "--samples", samples, "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--models-b64", b64_json(models),
    "--qc-b64", b64_json(if (is.null(qc_cfg)) list() else qc_cfg)
  )
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(status = status, log = log_text, results = res_dir, qc = file.path(res_dir, "qc"))
}

read_tsv <- function(path) {
  assert_true(file.exists(path), paste("missing TSV:", path))
  data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = "NA")
}

read_manifest <- function(run) {
  p <- file.path(run$qc, "qc.manifest.json")
  assert_true(file.exists(p), "qc.manifest.json missing")
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

has_warn <- function(w, code, target = NULL) {
  if (!is.data.frame(w) || !nrow(w)) return(FALSE)
  hit <- w$warning_code == code
  if (!is.null(target)) hit <- hit & grepl(target, w$target, fixed = TRUE)
  any(hit, na.rm = TRUE)
}

warn_row <- function(w, code, target = NULL) {
  hit <- w$warning_code == code
  if (!is.null(target)) hit <- hit & grepl(target, w$target, fixed = TRUE)
  w[hit, , drop = FALSE]
}

write_counts_dir <- function(dir_path, genes, mat, sample_ids) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  for (s in sample_ids) {
    write.table(
      data.frame(genes, as.integer(mat[, s])),
      file.path(dir_path, paste0(s, ".txt")),
      sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
    )
  }
}

work <- tempfile("rtrans_qc_sex_swap_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)

# ---- synthetic sex-marker fixture -------------------------------------------
set.seed(4601)
bg_genes <- sprintf("GENE%03d", seq_len(60L))
x_markers <- c("XIST")
y_markers <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "ZFY", "EIF1AY", "USP9Y", "NLGN4Y")
sex_genes <- c(bg_genes, x_markers, y_markers)
sex_samples <- c("M_OK", "F_OK", "SW_M", "AMB", "MISS", "UNK")
base_expr <- exp(seq(2, 7, length.out = length(bg_genes)))
sex_mat <- sapply(seq_along(sex_samples), function(j) {
  as.integer(pmax(1, round(base_expr * exp(rnorm(length(bg_genes), 0, 0.15) + (j %% 2) * 0.2))))
})
rownames(sex_mat) <- bg_genes
colnames(sex_mat) <- sex_samples
# default marker baseline: all zero
sex_mat <- rbind(sex_mat, matrix(0L, nrow = length(x_markers) + length(y_markers),
                                 ncol = length(sex_samples),
                                 dimnames = list(c(x_markers, y_markers), sex_samples)))
# male-type samples: high Y, zero XIST
for (s in c("M_OK", "SW_M", "AMB", "MISS", "UNK")) {
  sex_mat[y_markers, s] <- 5000L
}
# female-type samples: high XIST, zero Y
for (s in c("F_OK")) {
  sex_mat[x_markers, s] <- 5000L
  sex_mat[y_markers, s] <- 0L
}
# ambiguous-type sample: high XIST and high Y (no dominant margin)
sex_mat[x_markers, "AMB"] <- 5000L
sex_mat[y_markers, "AMB"] <- 5000L
sex_counts <- file.path(work, "counts_sex")
write_counts_dir(sex_counts, sex_genes, sex_mat, sex_samples)

samples_sex <- data.frame(
  "Sample names" = sex_samples,
  Condition = c("control", "control", "treatment", "treatment", "treatment", "treatment"),
  Sex = c("male", "female", "female", "male", NA, "unknown"),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_sex_file <- file.path(work, "samples_sex.tsv")
write_tsv(samples_sex, samples_sex_file)

# ---- 1) default disabled: outputs/warnings unchanged ------------------------
run_default <- run_qc(work, "default", samples_sex_file, sex_counts, species = "human")
assert_true(run_default$status == 0, paste("default QC failed:", run_default$log))
assert_true(!file.exists(file.path(run_default$qc, "sex_check.tsv")),
            "sex_check.tsv not written when disabled")
assert_true(!file.exists(file.path(run_default$qc, "sample_identity_pairs.tsv")),
            "sample_identity_pairs.tsv not written when disabled")
default_warn <- read_tsv(file.path(run_default$qc, "warning_summary.tsv"))
for (code in c("sex_mismatch", "sex_call_ambiguous", "sample_high_similarity_pair",
               "sample_duplicate_expression", "sex_check_not_applicable")) {
  assert_true(!has_warn(default_warn, code), paste("default run must not emit", code))
}
default_manifest <- read_manifest(run_default)
assert_true(identical(default_manifest$sex_check$status, "not_configured"),
            "default manifest sex_check status not_configured")
assert_true(identical(default_manifest$sample_identity$status, "not_configured"),
            "default manifest sample_identity status not_configured")
assert_true(identical(default_manifest$sex_check$enabled, FALSE),
            "default manifest sex_check disabled")
assert_true(identical(default_manifest$sample_identity$enabled, FALSE),
            "default manifest sample_identity disabled")
default_thr <- read_tsv(file.path(run_default$qc, "qc_thresholds.tsv"))
assert_true("sex_check" %in% default_thr$parameter, "qc_thresholds lists sex_check")
assert_true("sample_identity" %in% default_thr$parameter, "qc_thresholds lists sample_identity")

# ---- 2) sex check enabled with concordant/mismatched/unavailable/ambiguous --
sex_cfg <- list(
  sex_check = list(
    enabled = TRUE,
    biological_sex_column = "Sex",
    min_marker_log2_cpm = 1,
    min_call_margin = 1
  )
)
run_sex <- run_qc(work, "sex", samples_sex_file, sex_counts, qc_cfg = sex_cfg, species = "human")
assert_true(run_sex$status == 0, paste("sex check QC failed:", run_sex$log))
assert_true(file.exists(file.path(run_sex$qc, "sex_check.tsv")), "sex_check.tsv written when enabled")
assert_true(!file.exists(file.path(run_sex$qc, "sample_identity_pairs.tsv")),
            "sample identity stays disabled when only sex_check enabled")

sex_df <- read_tsv(file.path(run_sex$qc, "sex_check.tsv"))
assert_true(nrow(sex_df) == length(sex_samples), "sex_check.tsv keeps all samples")
assert_true(setequal(sex_df$sample, sex_samples), "sex_check.tsv contains every sample")
get_row <- function(df, s) df[df$sample == s, , drop = FALSE]
row_m <- get_row(sex_df, "M_OK")
assert_true(row_m$marker_call == "male", "M_OK male marker call")
assert_true(row_m$comparison_status == "concordant" && isTRUE(row_m$concordant),
            "M_OK concordant with male metadata")
row_f <- get_row(sex_df, "F_OK")
assert_true(row_f$marker_call == "female", "F_OK female marker call")
assert_true(row_f$comparison_status == "concordant" && isTRUE(row_f$concordant),
            "F_OK concordant with female metadata")
row_sw <- get_row(sex_df, "SW_M")
assert_true(row_sw$marker_call == "male", "SW_M male marker call")
assert_true(row_sw$metadata_sex == "female", "SW_M female metadata recorded")
assert_true(row_sw$comparison_status == "mismatched" && identical(row_sw$concordant, FALSE),
            "SW_M flagged mismatched")
row_amb <- get_row(sex_df, "AMB")
assert_true(row_amb$marker_call == "ambiguous", "AMB ambiguous marker call")
assert_true(row_amb$comparison_status == "call_ambiguous", "AMB comparison call_ambiguous")
row_miss <- get_row(sex_df, "MISS")
assert_true(row_miss$marker_call == "male", "MISS marker call evaluated")
assert_true(row_miss$metadata_status == "missing", "MISS metadata status missing")
assert_true(row_miss$comparison_status == "metadata_unavailable", "MISS metadata unavailable")
row_unk <- get_row(sex_df, "UNK")
assert_true(row_unk$metadata_status == "ambiguous", "UNK metadata status ambiguous")
assert_true(row_unk$comparison_status == "metadata_ambiguous", "UNK comparison metadata_ambiguous")
assert_true(all(sex_df$n_x_markers_found == 1L), "one X marker found by exact ID")
assert_true(all(sex_df$n_y_markers_found == length(y_markers)), "all Y markers found by exact ID")

sex_warn <- read_tsv(file.path(run_sex$qc, "warning_summary.tsv"))
assert_true(has_warn(sex_warn, "sex_mismatch", "SW_M"), "sex_mismatch warning for SW_M")
assert_true(!has_warn(sex_warn, "sex_mismatch", "M_OK"), "no mismatch warning for M_OK")
assert_true(has_warn(sex_warn, "sex_call_ambiguous", "AMB"), "sex_call_ambiguous warning for AMB")
assert_true(has_warn(sex_warn, "sex_metadata_ambiguous", "UNK"), "sex_metadata_ambiguous warning for UNK")
mm <- warn_row(sex_warn, "sex_mismatch", "SW_M")
assert_true(nrow(mm) == 1L && grepl("preserved", mm$action, ignore.case = TRUE),
            "sex_mismatch action states samples preserved")
assert_true(nrow(mm) == 1L && grepl("tissue", mm$explanation, ignore.case = TRUE),
            "sex_mismatch explanation includes tissue/biological limitations")
assert_true(all(nzchar(sex_warn$threshold) & nzchar(sex_warn$explanation)),
            "all sex warnings carry threshold and explanation")

sex_lib <- read_tsv(file.path(run_sex$qc, "library_sizes.tsv"))
assert_true(nrow(sex_lib) == length(sex_samples) && setequal(sex_lib$sample, sex_samples),
            "sex mismatch does not remove samples")
sex_manifest <- read_manifest(run_sex)
assert_true(identical(sex_manifest$samples_preserved, TRUE), "sex run preserves samples")
assert_true(identical(as.integer(sex_manifest$n_samples_preserved), length(sex_samples)),
            "sex run preserves all sample count")
assert_true(identical(sex_manifest$sex_check$status, "evaluated"), "manifest sex_check evaluated")
assert_true(as.integer(sex_manifest$sex_check$n_mismatched) == 1L, "manifest n_mismatched=1")
assert_true(as.integer(sex_manifest$sex_check$n_concordant) == 2L, "manifest n_concordant=2")
assert_true(as.integer(sex_manifest$sex_check$n_metadata_unavailable) == 1L, "manifest metadata unavailable=1")
assert_true(as.integer(sex_manifest$sex_check$n_metadata_ambiguous) == 1L, "manifest metadata ambiguous=1")
assert_true(as.integer(sex_manifest$sex_check$n_call_ambiguous) == 1L, "manifest call ambiguous=1")
assert_true(length(sex_manifest$sex_check$limitations) >= 3L, "manifest sex_check limitations recorded")
lim_txt <- paste(unlist(sex_manifest$sex_check$limitations), collapse = " ")
assert_true(grepl("tissue", lim_txt, ignore.case = TRUE) &&
              grepl("developmental stage", lim_txt, ignore.case = TRUE) &&
              grepl("organism", lim_txt, ignore.case = TRUE),
            "manifest sex_check limitations mention tissue/developmental stage/species")
assert_true("sex_mismatch" %in% unlist(sex_manifest$sex_check$warning_codes),
            "manifest records sex_mismatch warning code")

sex_thr <- read_tsv(file.path(run_sex$qc, "qc_thresholds.tsv"))
assert_true("sex_check_limitations" %in% sex_thr$parameter, "qc_thresholds has sex_check_limitations")
sex_lim_row <- sex_thr[sex_thr$parameter == "sex_check_limitations", , drop = FALSE]
assert_true(nrow(sex_lim_row) == 1L &&
              grepl("tissue", sex_lim_row$value, ignore.case = TRUE) &&
              grepl("developmental stage", sex_lim_row$value, ignore.case = TRUE),
            "qc_thresholds sex_check_limitations includes tissue/developmental stage")
sex_html <- paste(readLines(file.path(run_sex$qc, "qc_report.html"), warn = FALSE), collapse = "\n")
assert_true(grepl("Sex-marker check (opt-in)", sex_html, fixed = TRUE), "HTML has sex-marker section")
assert_true(grepl("sex_mismatch", sex_html, fixed = TRUE), "HTML embeds sex_mismatch flag")
assert_true(grepl("Limitations:", sex_html, fixed = TRUE), "HTML embeds limitations")
assert_true(grepl("SW_M", sex_html, fixed = TRUE), "HTML shows mismatched sample")

# ---- 3) unsupported organism -> explicit not_applicable ---------------------
run_org <- run_qc(work, "sex_org", samples_sex_file, sex_counts,
                  qc_cfg = sex_cfg, species = "arabidopsis")
assert_true(run_org$status == 0, paste("unsupported organism QC failed:", run_org$log))
assert_true(file.exists(file.path(run_org$qc, "sex_check.tsv")),
            "sex_check.tsv written (not_applicable) for unsupported organism")
org_sex_df <- read_tsv(file.path(run_org$qc, "sex_check.tsv"))
assert_true(all(org_sex_df$status == "not_applicable"), "all rows status not_applicable")
assert_true(all(org_sex_df$marker_call == "not_evaluable"), "unsupported organism marker_call not_evaluable")
org_warn <- read_tsv(file.path(run_org$qc, "warning_summary.tsv"))
assert_true(has_warn(org_warn, "sex_check_not_applicable"), "sex_check_not_applicable flag present")
assert_true(!has_warn(org_warn, "sex_mismatch"), "no mismatch flags for unsupported organism")
org_manifest <- read_manifest(run_org)
assert_true(identical(org_manifest$sex_check$status, "not_applicable"),
            "manifest sex_check status not_applicable")
assert_true(identical(as.integer(org_manifest$n_samples_preserved), length(sex_samples)),
            "unsupported organism preserves all samples")

# ---- 4) human without marker genes in counts -> explicit not_applicable -----
no_marker_genes <- bg_genes
no_marker_mat <- sex_mat[bg_genes, , drop = FALSE]
no_marker_counts <- file.path(work, "counts_no_markers")
write_counts_dir(no_marker_counts, no_marker_genes, no_marker_mat, sex_samples)
run_nom <- run_qc(work, "sex_nomarkers", samples_sex_file, no_marker_counts,
                  qc_cfg = sex_cfg, species = "human")
assert_true(run_nom$status == 0, paste("missing markers QC failed:", run_nom$log))
nom_sex_df <- read_tsv(file.path(run_nom$qc, "sex_check.tsv"))
assert_true(all(nom_sex_df$status == "not_applicable"),
            "missing marker genes -> status not_applicable")
nom_warn <- read_tsv(file.path(run_nom$qc, "warning_summary.tsv"))
assert_true(has_warn(nom_warn, "sex_check_not_applicable"),
            "missing marker genes -> sex_check_not_applicable flag")
nom_manifest <- read_manifest(run_nom)
assert_true(identical(nom_manifest$sex_check$status, "not_applicable"),
            "missing marker genes manifest status not_applicable")

# ---- 5) sample-identity / duplicate-expression diagnostics ------------------
set.seed(4602)
id_genes <- sprintf("G%03d", seq_len(80L))
id_samples <- c("S1", "S2", "S3", "S4", "S5", "S6")
base_profile <- function() pmax(1, round(exp(rnorm(length(id_genes), 4, 1.2))))
id_mat <- matrix(0L, nrow = length(id_genes), ncol = length(id_samples),
                 dimnames = list(id_genes, id_samples))
p1 <- base_profile()
p3 <- base_profile()
p5 <- base_profile()
id_mat[, "S1"] <- p1
id_mat[, "S2"] <- pmax(1, round(p1 * exp(rnorm(length(id_genes), 0, 0.15))))
id_mat[, "S3"] <- p3
id_mat[, "S4"] <- p3  # exact duplicate expression profile
id_mat[, "S5"] <- p5
id_mat[, "S6"] <- pmax(1, round(p5 * exp(rnorm(length(id_genes), 0, 0.08))))
id_counts <- file.path(work, "counts_identity")
write_counts_dir(id_counts, id_genes, id_mat, id_samples)

samples_id <- data.frame(
  "Sample names" = id_samples,
  Condition = c("control", "treatment", "control", "treatment", "other", "other"),
  Batch = c("A", "A", "B", "B", "C", "C"),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_id_file <- file.path(work, "samples_identity.tsv")
write_tsv(samples_id, samples_id_file)

identity_cfg <- list(
  sample_identity = list(
    enabled = TRUE,
    high_similarity_threshold = 0.9,
    duplicate_threshold = 0.9999
  )
)
run_id <- run_qc(work, "identity", samples_id_file, id_counts,
                 qc_cfg = identity_cfg, species = "human")
assert_true(run_id$status == 0, paste("sample identity QC failed:", run_id$log))
assert_true(file.exists(file.path(run_id$qc, "sample_identity_pairs.tsv")),
            "sample_identity_pairs.tsv written when enabled")
assert_true(!file.exists(file.path(run_id$qc, "sex_check.tsv")),
            "sex_check.tsv stays disabled when only sample_identity enabled")
id_pairs <- read_tsv(file.path(run_id$qc, "sample_identity_pairs.tsv"))
assert_true(nrow(id_pairs) >= 3L, "expected at least three high-similarity pairs")
assert_true(!any(id_pairs$sample_a == id_pairs$sample_b), "self-pairs excluded from pair table")
assert_true(!any(paste(id_pairs$sample_a, id_pairs$sample_b) == paste(id_pairs$sample_b, id_pairs$sample_a)),
            "unordered pairs reported once")
pair_row <- function(df, a, b) {
  hit <- (df$sample_a == a & df$sample_b == b) | (df$sample_a == b & df$sample_b == a)
  df[hit, , drop = FALSE]
}
r12 <- pair_row(id_pairs, "S1", "S2")
assert_true(nrow(r12) == 1L, "S1-S2 near-identical pair exported")
assert_true(r12$expected_pair == FALSE && r12$warning_code == "sample_high_similarity_pair",
            "S1-S2 unexpected high-similarity pair flagged")
r34 <- pair_row(id_pairs, "S3", "S4")
assert_true(nrow(r34) == 1L && isTRUE(r34$duplicate_expression), "S3-S4 exact duplicate flagged")
assert_true(r34$warning_code == "sample_duplicate_expression", "S3-S4 warning_code duplicate_expression")
r56 <- pair_row(id_pairs, "S5", "S6")
assert_true(nrow(r56) == 1L && isTRUE(r56$expected_pair), "S5-S6 expected pair classified")
assert_true(r56$warning_code == "sample_high_similarity_expected_pair",
            "S5-S6 expected high-similarity pair informational")

id_warn <- read_tsv(file.path(run_id$qc, "warning_summary.tsv"))
assert_true(has_warn(id_warn, "sample_high_similarity_pair", "S1|S2"),
            "warning sample_high_similarity_pair for S1|S2")
assert_true(has_warn(id_warn, "sample_duplicate_expression", "S3|S4"),
            "warning sample_duplicate_expression for S3|S4")
assert_true(has_warn(id_warn, "sample_high_similarity_expected_pair", "S5|S6"),
            "info sample_high_similarity_expected_pair for S5|S6")
dup_row <- warn_row(id_warn, "sample_duplicate_expression", "S3|S4")
assert_true(nrow(dup_row) == 1L && grepl("preserved", dup_row$action, ignore.case = TRUE),
            "duplicate warning action states samples preserved")
assert_true(nrow(dup_row) == 1L && grepl("not proof", dup_row$explanation, ignore.case = TRUE),
            "duplicate warning explanation is interpretable")
expected_sev <- warn_row(id_warn, "sample_high_similarity_expected_pair", "S5|S6")$severity
assert_true(identical(as.character(expected_sev), "info"),
            "expected high-similarity pair is informational severity")

id_manifest <- read_manifest(run_id)
assert_true(identical(id_manifest$sample_identity$status, "evaluated"),
            "manifest sample_identity evaluated")
assert_true(identical(id_manifest$sample_identity$enabled, TRUE), "manifest sample_identity enabled")
assert_true(identical(as.integer(id_manifest$sample_identity$n_samples), 6L),
            "manifest identity n_samples=6")
assert_true(identical(as.integer(id_manifest$sample_identity$n_self_pairs_excluded), 6L),
            "manifest identity self-pairs excluded=6")
assert_true(identical(as.integer(id_manifest$sample_identity$n_pairs_total), 15L),
            "manifest identity total unordered pairs=15")
assert_true(identical(as.integer(id_manifest$sample_identity$n_pairs_evaluated), 15L),
            "manifest identity evaluated finite pairs=15")
assert_true(as.integer(id_manifest$sample_identity$n_pairs_duplicate_expression) >= 1L,
            "manifest identity duplicate pairs >=1")
assert_true(
  abs(as.numeric(id_manifest$sample_identity$high_similarity_threshold) - 0.9) < 1e-9 &&
    abs(as.numeric(id_manifest$sample_identity$duplicate_threshold) - 0.9999) < 1e-9,
  "manifest identity records configured thresholds"
)
id_man_lim <- paste(unlist(id_manifest$sample_identity$limitations), collapse = " ")
assert_true(grepl("not proof", id_man_lim, ignore.case = TRUE) &&
              grepl("top-variable", id_man_lim, ignore.case = TRUE),
            "manifest identity limitations recorded")
id_thr <- read_tsv(file.path(run_id$qc, "qc_thresholds.tsv"))
assert_true("sample_identity_limitations" %in% id_thr$parameter,
            "qc_thresholds has sample_identity_limitations")
assert_true(grepl("0.9000", id_thr$value[id_thr$parameter == "sample_identity_thresholds"], fixed = TRUE),
            "qc_thresholds records configured high_similarity_threshold")
id_html <- paste(readLines(file.path(run_id$qc, "qc_report.html"), warn = FALSE), collapse = "\n")
assert_true(grepl("Sample identity / duplicate-expression diagnostics (opt-in)", id_html, fixed = TRUE),
            "HTML has sample identity section")
assert_true(grepl("sample_duplicate_expression", id_html, fixed = TRUE),
            "HTML embeds duplicate expression warning")
assert_true(grepl("Limitations:", id_html, fixed = TRUE), "HTML embeds identity limitations")
id_lib <- read_tsv(file.path(run_id$qc, "library_sizes.tsv"))
assert_true(nrow(id_lib) == 6L, "identity diagnostics preserve all samples")

# ---- 6) sample-identity disabled default has no new flags -------------------
run_id_off <- run_qc(work, "identity_off", samples_id_file, id_counts,
                     qc_cfg = list(), species = "human")
assert_true(run_id_off$status == 0, paste("identity disabled QC failed:", run_id_off$log))
assert_true(!file.exists(file.path(run_id_off$qc, "sample_identity_pairs.tsv")),
            "identity pairs not written when disabled")
id_off_warn <- read_tsv(file.path(run_id_off$qc, "warning_summary.tsv"))
assert_true(!has_warn(id_off_warn, "sample_duplicate_expression") &&
              !has_warn(id_off_warn, "sample_high_similarity_pair"),
            "disabled identity run emits no identity flags")

cat("OK: R QC sex/swap tests passed\n")
