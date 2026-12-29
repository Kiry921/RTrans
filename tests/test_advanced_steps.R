#!/usr/bin/env Rscript
# Tests for advanced R steps (issues #69/#70):
# * pathway_activity_de / robustness / isoform_dtu manifest status schema
#   (ok / partial / empty / unavailable / error / skipped) instead of always ok;
# * isoform_dtu exploratory labels, declared-sample column restriction and
#   NA policy (exclude rows, never silent zero imputation).
# Run: Rscript tests/test_advanced_steps.R

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_advanced_steps.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

required_pkgs <- c("jsonlite", "yaml", "limma", "data.table", "rtracklayer",
                   "GenomicAlignments")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs)) {
  cat("SKIP: advanced R step tests require packages: ",
      paste(missing_pkgs, collapse = ", "), "\n", sep = "")
  quit(status = 0L, save = "no")
}

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}

write_json_file <- function(payload, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(payload, path, auto_unbox = TRUE, pretty = TRUE,
                       null = "null", na = "null")
}

read_manifest <- function(path) {
  assert_true(file.exists(path), paste("manifest exists:", path))
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

warning_codes <- function(manifest) {
  vapply(manifest$warnings %||% list(),
         function(w) as.character(w$code %||% ""), character(1))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

run_step <- function(script, args, log_file) {
  qargs <- vapply(c(script, args), shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) {
    paste(readLines(log_file, warn = FALSE), collapse = "\n")
  } else ""
  list(status = status, log = log_text)
}

make_design <- function(path, sample_ids, groups) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  cond <- factor(groups, levels = unique(groups))
  X <- model.matrix(~ cond)
  rownames(X) <- sample_ids
  colnames(X) <- c("(Intercept)", "conditionB")
  saveRDS(list(design = X, contrast_vec = c(0, 1), sample_ids = sample_ids), path)
}

write_de_manifest <- function(results_dir, slug, files) {
  mpath <- file.path(results_dir, "models", slug, "modern", "modern_de.manifest.json")
  write_json_file(list(model = slug, files = as.list(files)), mpath)
}

cfg_path <- function(path, lines = "{}") {
  p <- if (grepl("\\.ya?ml$", path)) path else file.path(path, "config.yaml")
  writeLines(lines, p)
  p
}

sample_ids5 <- paste0("S", 1:5)
group5 <- c("A", "A", "A", "B", "B")

# ---------------------------------------------------------------------------
# pathway_activity_de
# ---------------------------------------------------------------------------
test_pathway_activity <- function(work) {
  script <- file.path(root, "workflow", "scripts", "step_pathway_activity_de.R")
  dir.create(file.path(work, "pathway"), recursive = TRUE, showWarnings = FALSE)
  cfg <- cfg_path(file.path(work, "pathway"))

  # skipped: no models
  res_skip <- file.path(work, "pathway", "res_skip")
  dir.create(file.path(res_skip, "models"), recursive = TRUE, showWarnings = FALSE)
  out_skip <- file.path(work, "pathway", "out_skip")
  r <- run_step(script, c("--root", work, "--results-dir", res_skip,
                          "--config", cfg, "--out-dir", out_skip),
                file.path(work, "pathway", "skip.log"))
  assert_true(r$status == 0, paste("pathway skipped exit", r$log))
  m <- read_manifest(file.path(out_skip, "pathway_activity_de.manifest.json"))
  assert_true(identical(m$status, "skipped"), "pathway: no models -> skipped")

  # unavailable: model manifest without gsva/ssgsea files
  res_unav <- file.path(work, "pathway", "res_unav")
  write_de_manifest(res_unav, "m1", list())
  out_unav <- file.path(work, "pathway", "out_unav")
  r <- run_step(script, c("--root", work, "--results-dir", res_unav,
                          "--config", cfg, "--out-dir", out_unav),
                file.path(work, "pathway", "unav.log"))
  assert_true(r$status == 0, paste("pathway unavailable exit", r$log))
  m <- read_manifest(file.path(out_unav, "pathway_activity_de.manifest.json"))
  assert_true(identical(m$status, "unavailable"),
              "pathway: no score matrices -> unavailable")
  assert_true("missing_score_matrix" %in% warning_codes(m),
              "pathway: missing_score_matrix warning recorded")

  # ok: one model with score matrix + design
  res_ok <- file.path(work, "pathway", "res_ok")
  write_de_manifest(res_ok, "m1", list("gsva_go.tsv"))
  modern <- file.path(res_ok, "models", "m1", "modern")
  scores <- data.frame(
    gene_set = c("GO:0001", "GO:0002", "GO:0003", "GO:0004"),
    S1 = c(1.0, 2.0, 0.5, 1.5),
    S2 = c(1.1, 2.1, 0.6, 1.4),
    S3 = c(0.9, 2.2, 0.4, 1.6),
    S4 = c(5.0, 6.0, 4.5, 5.5),
    S5 = c(5.2, 6.1, 4.6, 5.6),
    check.names = FALSE
  )
  write.table(scores, file.path(modern, "gsva_go.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
  make_design(file.path(res_ok, ".modern_de_stages", "m1", "design.rds"),
              sample_ids5, group5)
  out_ok <- file.path(work, "pathway", "out_ok")
  r <- run_step(script, c("--root", work, "--results-dir", res_ok,
                          "--config", cfg, "--out-dir", out_ok),
                file.path(work, "pathway", "ok.log"))
  assert_true(r$status == 0, paste("pathway ok exit", r$log))
  m <- read_manifest(file.path(out_ok, "pathway_activity_de.manifest.json"))
  assert_true(identical(m$status, "ok"),
              paste("pathway: complete inputs -> ok, got", m$status, m$status_detail))
  assert_true(m$n_rows > 0, "pathway: non-empty rows")

  # partial: add a second model missing design.rds while model 1 still runs
  write_de_manifest(res_ok, "m2", list("gsva_go.tsv"))
  modern2 <- file.path(res_ok, "models", "m2", "modern")
  write.table(scores, file.path(modern2, "gsva_go.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
  out_part <- file.path(work, "pathway", "out_partial")
  r <- run_step(script, c("--root", work, "--results-dir", res_ok,
                          "--config", cfg, "--out-dir", out_part),
                file.path(work, "pathway", "partial.log"))
  assert_true(r$status == 0, paste("pathway partial exit", r$log))
  m <- read_manifest(file.path(out_part, "pathway_activity_de.manifest.json"))
  assert_true(identical(m$status, "partial"),
              paste("pathway: warning with results -> partial, got", m$status))
  assert_true("missing_design_state" %in% warning_codes(m),
              "pathway: missing_design_state warning recorded")
}

# ---------------------------------------------------------------------------
# robustness
# ---------------------------------------------------------------------------
test_robustness <- function(work) {
  script <- file.path(root, "workflow", "scripts", "step_robustness.R")
  dir.create(file.path(work, "robustness"), recursive = TRUE, showWarnings = FALSE)
  cfg <- cfg_path(file.path(work, "robustness"))

  # unavailable: cpm_matrix.tsv declared but missing
  res_unav <- file.path(work, "robustness", "res_unav")
  write_de_manifest(res_unav, "m1", list("cpm_matrix.tsv"))
  make_design(file.path(res_unav, ".modern_de_stages", "m1", "design.rds"),
              sample_ids5, group5)
  out_unav <- file.path(work, "robustness", "out_unav")
  r <- run_step(script, c("--root", work, "--results-dir", res_unav,
                          "--config", cfg, "--out-dir", out_unav),
                file.path(work, "robustness", "unav.log"))
  assert_true(r$status == 0, paste("robustness unavailable exit", r$log))
  m <- read_manifest(file.path(out_unav, "robustness.manifest.json"))
  assert_true(identical(m$status, "unavailable"),
              paste("robustness: missing cpm -> unavailable, got", m$status))
  assert_true("missing_inputs" %in% warning_codes(m),
              "robustness: missing_inputs warning recorded")

  # ok: 15 genes with strong DE between groups
  res_ok <- file.path(work, "robustness", "res_ok")
  write_de_manifest(res_ok, "m1", list("cpm_matrix.tsv"))
  make_design(file.path(res_ok, ".modern_de_stages", "m1", "design.rds"),
              sample_ids5, group5)
  genes <- paste0("G", seq_len(15))
  base <- seq(50, 80, length.out = 15)
  cpm <- data.frame(
    gene_id = genes,
    S1 = base, S2 = base + 1, S3 = base + 2,
    S4 = base * 5, S5 = base * 5 + 2,
    check.names = FALSE
  )
  modern <- file.path(res_ok, "models", "m1", "modern")
  write.table(cpm, file.path(modern, "cpm_matrix.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
  out_ok <- file.path(work, "robustness", "out_ok")
  r <- run_step(script, c("--root", work, "--results-dir", res_ok,
                          "--config", cfg, "--out-dir", out_ok),
                file.path(work, "robustness", "ok.log"))
  assert_true(r$status == 0, paste("robustness ok exit", r$log))
  m <- read_manifest(file.path(out_ok, "robustness.manifest.json"))
  assert_true(identical(m$status, "ok"),
              paste("robustness: complete inputs -> ok, got", m$status, m$status_detail))
  assert_true(m$n_rows > 0, "robustness: non-empty rows")

  # partial: add model with invalid design (model 1 still succeeds)
  write_de_manifest(res_ok, "m2", list("cpm_matrix.tsv"))
  modern2 <- file.path(res_ok, "models", "m2", "modern")
  write.table(cpm, file.path(modern2, "cpm_matrix.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
  out_part <- file.path(work, "robustness", "out_partial")
  r <- run_step(script, c("--root", work, "--results-dir", res_ok,
                          "--config", cfg, "--out-dir", out_part),
                file.path(work, "robustness", "partial.log"))
  assert_true(r$status == 0, paste("robustness partial exit", r$log))
  m <- read_manifest(file.path(out_part, "robustness.manifest.json"))
  assert_true(identical(m$status, "partial"),
              paste("robustness: warning with results -> partial, got", m$status))
}

# ---------------------------------------------------------------------------
# isoform_dtu (issue #70: exploratory labels, sample columns, NA policy)
# ---------------------------------------------------------------------------
make_transcript_table <- function(n_signal = 20L, na_row = TRUE) {
  tx_ids <- c(paste0("T", seq_len(n_signal)), "T_quiet")
  if (na_row) tx_ids <- c(tx_ids, "T_na")
  gene_ids <- rep(c("G1", "G2"), length.out = length(tx_ids))
  n <- length(tx_ids)
  mat <- data.frame(transcript_id = tx_ids, gene_id = gene_ids,
                    stringsAsFactors = FALSE)
  # undeclared metadata columns (must NOT be treated as samples)
  mat$length <- seq(1000, by = 100, length.out = n)
  mat$gene_biotype <- rep("protein_coding", n)
  mat$S1 <- numeric(n)
  mat$S2 <- numeric(n)
  mat$S3 <- numeric(n)
  mat$S4 <- numeric(n)
  mat$S5 <- numeric(n)
  for (i in seq_len(n)) {
    base <- if (grepl("^T_quiet", tx_ids[i])) 100 else 80 + i
    mat$S1[i] <- base
    mat$S2[i] <- base * 1.02
    mat$S3[i] <- base * 0.98
    factor_b <- if (i %% 2 == 1) 30 else 1
    mat$S4[i] <- base * factor_b
    mat$S5[i] <- base * factor_b * 1.02
  }
  if (na_row) {
    idx <- which(mat$transcript_id == "T_na")
    mat$S3[idx] <- NA
  }
  mat
}

test_isoform_dtu <- function(work) {
  script <- file.path(root, "workflow", "scripts", "step_isoform_dtu.R")
  iso_work <- file.path(work, "isoform")
  dir.create(iso_work, recursive = TRUE, showWarnings = FALSE)
  samples_path <- file.path(iso_work, "samples.tsv")
  write.table(
    data.frame("Sample names" = sample_ids5, Condition = group5,
               check.names = FALSE),
    samples_path, sep = "\t", quote = FALSE, row.names = FALSE
  )

  # unavailable: no transcript count matrix configured
  res_unav <- file.path(iso_work, "res_unav")
  write_de_manifest(res_unav, "m1", list())
  cfg_unav <- cfg_path(iso_work, c(
    sprintf("samples: '%s'", samples_path),
    "isoform_dtu:",
    "  transcript_counts: null",
    "  models: [m1]"
  ))
  out_unav <- file.path(iso_work, "out_unav")
  r <- run_step(script, c("--root", work, "--results-dir", res_unav,
                          "--config", cfg_unav, "--out-dir", out_unav),
                file.path(iso_work, "unav.log"))
  assert_true(r$status == 0, paste("isoform unavailable exit", r$log))
  m <- read_manifest(file.path(out_unav, "isoform_dtu.manifest.json"))
  assert_true(identical(m$status, "unavailable"),
              paste("isoform: no counts -> unavailable, got", m$status))
  assert_true("transcript_counts_unavailable" %in% warning_codes(m),
              "isoform: transcript_counts_unavailable warning recorded")
  assert_true(identical(m$evidence_level, "exploratory"),
              "isoform unavailable manifest has evidence_level=exploratory")
  assert_true(identical(m$method_class, "exploratory"),
              "isoform unavailable manifest has method_class=exploratory")
  assert_true(length(m$caveats) > 0, "isoform unavailable manifest has caveats")

  # unavailable: declared samples < 4 (metadata columns must not be promoted)
  res_few <- file.path(iso_work, "res_few")
  write_de_manifest(res_few, "m1", list())
  make_design(file.path(res_few, ".modern_de_stages", "m1", "design.rds"),
              paste0("S", 1:5), group5)
  samples_few <- file.path(iso_work, "samples_few.tsv")
  write.table(
    data.frame("Sample names" = c("S1", "S2"), Condition = c("A", "B"),
               check.names = FALSE),
    samples_few, sep = "\t", quote = FALSE, row.names = FALSE
  )
  few_tab <- make_transcript_table(na_row = FALSE)
  few_tab$metadata_a <- 1
  few_tab$metadata_b <- 2
  few_tab$metadata_c <- 3
  # only S1/S2 are declared; drop other sample columns to prove metadata columns
  # are not silently used as samples.
  few_tab <- few_tab[, c("transcript_id", "gene_id", "length", "gene_biotype",
                         "S1", "S2", "metadata_a", "metadata_b", "metadata_c")]
  counts_few <- file.path(iso_work, "counts_few.tsv")
  write.table(few_tab, counts_few, sep = "\t", quote = FALSE, row.names = FALSE,
              na = "NA")
  cfg_few <- cfg_path(file.path(iso_work, "cfg_few.yaml"), c(
    sprintf("samples: '%s'", samples_few),
    "isoform_dtu:",
    sprintf("  transcript_counts: '%s'", counts_few),
    "  models: [m1]"
  ))
  out_few <- file.path(iso_work, "out_few")
  r <- run_step(script, c("--root", work, "--results-dir", res_few,
                          "--config", cfg_few, "--out-dir", out_few),
                file.path(iso_work, "few.log"))
  assert_true(r$status == 0, paste("isoform few exit", r$log))
  m <- read_manifest(file.path(out_few, "isoform_dtu.manifest.json"))
  assert_true(identical(m$status, "unavailable"),
              paste("isoform: <4 declared samples -> unavailable, got", m$status))
  assert_true(grepl("fewer than 4 declared sample columns", m$status_detail),
              "isoform: metadata columns not promoted to sample columns")

  # ok/partial: declared samples S1..S5, metadata columns ignored, NA row dropped
  res_ok <- file.path(iso_work, "res_ok")
  write_de_manifest(res_ok, "m1", list())
  make_design(file.path(res_ok, ".modern_de_stages", "m1", "design.rds"),
              sample_ids5, group5)
  counts_ok <- file.path(iso_work, "counts_ok.tsv")
  tab <- make_transcript_table(na_row = TRUE)
  write.table(tab, counts_ok, sep = "\t", quote = FALSE, row.names = FALSE,
              na = "NA")
  cfg_ok <- cfg_path(file.path(iso_work, "cfg_ok.yaml"), c(
    sprintf("samples: '%s'", samples_path),
    "isoform_dtu:",
    sprintf("  transcript_counts: '%s'", counts_ok),
    "  models: [m1]"
  ))
  out_ok <- file.path(iso_work, "out_ok")
  r <- run_step(script, c("--root", work, "--results-dir", res_ok,
                          "--config", cfg_ok, "--out-dir", out_ok),
                file.path(iso_work, "ok.log"))
  assert_true(r$status == 0, paste("isoform ok exit", r$log))
  m <- read_manifest(file.path(out_ok, "isoform_dtu.manifest.json"))
  assert_true(identical(m$status, "partial"),
              paste("isoform: dropped NA rows warning + results -> partial, got",
                    m$status, m$status_detail))
  assert_true(identical(m$evidence_level, "exploratory"),
              "isoform manifest evidence_level=exploratory")
  assert_true(identical(m$method_class, "exploratory"),
              "isoform manifest method_class=exploratory")
  assert_true(length(m$caveats) > 0, "isoform manifest has caveats")
  assert_true(identical(m$na_policy, "exclude_rows"),
              "isoform manifest na_policy=exclude_rows")
  assert_true(m$n_na_cells >= 1, "isoform manifest records n_na_cells")
  assert_true(m$n_rows_dropped_na >= 1,
              "isoform manifest records n_rows_dropped_na")
  assert_true(m$n_rows > 0, "isoform: non-empty rows")
  codes <- warning_codes(m)
  assert_true("na_counts_excluded" %in% codes,
              "isoform: na_counts_excluded warning recorded")
  assert_true("ignored_non_sample_columns" %in% codes,
              "isoform: ignored_non_sample_columns warning recorded")
  assert_true(identical(unname(as.character(unlist(m$options$sample_columns))),
                        sample_ids5),
              "isoform: sample_columns equal declared samples S1..S5")
  excluded <- unname(as.character(unlist(m$options$excluded_columns)))
  assert_true(all(c("length", "gene_biotype") %in% excluded),
              "isoform: metadata columns recorded as excluded")
  assert_false_t_na <- function() {
    con <- gzfile(file.path(out_ok, "isoform_dtu.tsv.gz"), "rt")
    on.exit(close(con), add = TRUE)
    detail <- read.delim(con, check.names = FALSE, stringsAsFactors = FALSE)
    assert_true("method_class" %in% names(detail),
                "isoform detail table has method_class column")
    assert_true("evidence_level" %in% names(detail),
                "isoform detail table has evidence_level column")
    assert_true(!("T_na" %in% detail$transcript_id),
                "isoform: NA transcript row excluded (not zero-imputed)")
  }
  assert_false_t_na()
  summary_con <- file.path(out_ok, "isoform_dtu_summary.tsv")
  summary_df <- read.delim(summary_con, check.names = FALSE,
                           stringsAsFactors = FALSE)
  assert_true(all(c("method_class", "evidence_level") %in% names(summary_df)),
              "isoform summary table has exploratory labels")

  # ok: no NA rows; info-level ignored metadata columns must not downgrade ok
  counts_clean <- file.path(iso_work, "counts_clean.tsv")
  tab_clean <- make_transcript_table(na_row = FALSE)
  write.table(tab_clean, counts_clean, sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
  cfg_clean <- cfg_path(file.path(iso_work, "cfg_clean.yaml"), c(
    sprintf("samples: '%s'", samples_path),
    "isoform_dtu:",
    sprintf("  transcript_counts: '%s'", counts_clean),
    "  models: [m1]"
  ))
  out_clean <- file.path(iso_work, "out_clean")
  r <- run_step(script, c("--root", work, "--results-dir", res_ok,
                          "--config", cfg_clean, "--out-dir", out_clean),
                file.path(iso_work, "clean.log"))
  assert_true(r$status == 0, paste("isoform clean exit", r$log))
  m <- read_manifest(file.path(out_clean, "isoform_dtu.manifest.json"))
  assert_true(identical(m$status, "ok"),
              paste("isoform: clean inputs with info warning -> ok, got",
                    m$status, m$status_detail))
  assert_true(m$n_rows > 0, "isoform clean: non-empty rows")
  assert_true(as.integer(m$n_rows_dropped_na) == 0L,
              "isoform clean: no rows dropped")
  assert_true("ignored_non_sample_columns" %in% warning_codes(m),
              "isoform clean: metadata columns recorded as info warning")
}

work <- tempfile("rtrans_advanced_")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(work, recursive = TRUE), add = TRUE)

test_pathway_activity(work)
test_robustness(work)
test_isoform_dtu(work)
cat("OK: advanced R step status/exploratory tests passed\n")
