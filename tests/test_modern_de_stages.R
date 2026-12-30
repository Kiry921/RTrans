#!/usr/bin/env Rscript
# Stage-level tests for the split modern_de pipeline (issue #9).
# Runs the individual stage scripts (design/de/genesets/plots/manifest) with
# the lightweight CRAN dependency set (no Bioconductor packages required),
# verifies parity with the monolithic step_modern_de.R CLI, stage manifests,
# two-sample log2FC mode, skipped stages, missing inputs/states and that
# rerunning the plot stage leaves design/DE outputs untouched.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_modern_de_stages.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
scripts <- list(
  monolithic = file.path(root, "workflow", "scripts", "step_modern_de.R"),
  design = file.path(root, "workflow", "scripts", "step_modern_de_design.R"),
  de = file.path(root, "workflow", "scripts", "step_modern_de_de.R"),
  genesets = file.path(root, "workflow", "scripts", "step_modern_de_genesets.R"),
  plots = file.path(root, "workflow", "scripts", "step_modern_de_plots.R"),
  manifest = file.path(root, "workflow", "scripts", "step_modern_de_manifest.R")
)
for (s in scripts) stopifnot(file.exists(s))

for (pkg in c("data.table", "ggplot2", "ggrepel", "jsonlite", "yaml", "base64enc")) {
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

spec_b64 <- function(spec) {
  json <- jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null")
  base64enc::base64encode(charToRaw(as.character(json)))
}

snapshot_files <- function(files) {
  files <- sort(unique(files))
  files <- files[file.exists(files) & !dir.exists(files)]
  if (!length(files)) return(character())
  stats::setNames(as.character(tools::md5sum(files)),
                  normalizePath(files, winslash = "/"))
}

snapshot_tree <- function(dir) {
  if (!dir.exists(dir)) return(character())
  fs <- list.files(dir, recursive = TRUE, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  snapshot_files(fs)
}

build_args <- function(script, results_dir, samples_file, counts_dir,
                       features = "", gene_sets = "none",
                       model = "Condition", slug = "test",
                       counts_table = NULL, model_spec = NULL) {
  a <- c(
    script, "--root", root, "--results-dir", results_dir,
    "--species", "arabidopsis", "--model", model, "--slug", slug,
    "--samples", samples_file,
    "--features", features, "--gene-sets", gene_sets,
    "--merge-separator", ",", "--fractional-policy", "reject",
    "--counts-cache-auto-max-bytes", "0"
  )
  if (!is.null(counts_table)) {
    a <- c(a, "--counts-table", counts_table)
  } else {
    a <- c(a, "--counts-dir", counts_dir, "--counts-suffix", ".txt")
  }
  if (!is.null(model_spec)) {
    a <- c(a, "--model-spec-b64", spec_b64(model_spec))
  }
  a
}

run_script <- function(script, args, log_file) {
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) {
    paste(readLines(log_file, warn = FALSE), collapse = "\n")
  } else ""
  list(status = status, log = log_text)
}

run_monolithic <- function(work, name, args) {
  logf <- file.path(work, paste0("log_mono_", name, ".txt"))
  r <- run_script(scripts$monolithic, args, logf)
  expect_ok(r, paste("monolithic", name))
  r
}

run_stages <- function(work, name, make_args, stages = c("design", "de", "genesets", "plots", "manifest")) {
  results_dir <- file.path(work, paste0("results_stage_", name))
  logs <- list()
  for (stage in stages) {
    args <- make_args(scripts[[stage]], results_dir)
    logf <- file.path(work, sprintf("log_stage_%s_%s.txt", name, stage))
    r <- run_script(scripts[[stage]], args, logf)
    logs[[stage]] <- r
    expect_ok(r, paste("stage", stage, name))
  }
  list(results_dir = results_dir, logs = logs)
}

expect_ok <- function(r, label) {
  if (!identical(as.integer(r$status), 0L)) {
    stop(sprintf("ASSERTION FAILED: %s failed (status=%s): %s",
                 label, r$status, r$log), call. = FALSE)
  }
  invisible(TRUE)
}

read_manifest <- function(results_dir) {
  p <- file.path(results_dir, "models", "test", "modern", "modern_de.manifest.json")
  assert_true(file.exists(p), paste("manifest missing:", p))
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

read_stage_manifest <- function(results_dir, stage) {
  p <- file.path(results_dir, "models", "test", "modern", "stages",
                 sprintf("modern_de_%s.manifest.json", stage))
  assert_true(file.exists(p), paste("stage manifest missing:", p))
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

as_chr <- function(x) as.character(unlist(x, use.names = FALSE))

assert_manifest_parity <- function(m1, m2, label) {
  keys <- c(
    "step", "model", "slug", "organism", "organism_name", "method",
    "n_samples_used", "features", "gene_sets", "design_formula",
    "design_formula_used", "design_columns", "formula_source",
    "predictors", "predictor_map", "coefficient", "limma_effect",
    "deseq2_coefficient", "deseq2_contrast", "deseq2_output_file",
    "contrast", "two_sample_groups", "effect_description", "samples_used",
    "counts_source", "n_genes_input", "n_genes_tested",
    "gene_universe_hash", "gene_universe_hash_algorithm",
    "gene_universe_size", "gene_universe_definition"
  )
  for (k in keys) {
    if (!identical(m1[[k]], m2[[k]])) {
      stop(sprintf("ASSERTION FAILED: %s field '%s' differs between monolithic and staged: %s vs %s",
                   label, k, paste(as_chr(m1[[k]]), collapse = ","),
                   paste(as_chr(m2[[k]]), collapse = ",")), call. = FALSE)
    }
  }
  assert_true(
    identical(sort(as_chr(m1$files)), sort(as_chr(m2$files))),
    paste(label, "manifest files differ between monolithic and staged")
  )
  invisible(TRUE)
}

compare_tsv_equal <- function(a, b, label, tol = 1e-12) {
  da <- as.data.frame(data.table::fread(a, data.table = FALSE, check.names = FALSE, showProgress = FALSE))
  db <- as.data.frame(data.table::fread(b, data.table = FALSE, check.names = FALSE, showProgress = FALSE))
  assert_true(identical(dim(da), dim(db)), paste(label, "dimensions differ"))
  assert_true(identical(names(da), names(db)), paste(label, "column names differ"))
  eq <- isTRUE(all.equal(da, db, tolerance = tol, check.attributes = FALSE))
  assert_true(eq, paste(label, "table values differ"))
  invisible(TRUE)
}

work <- tempfile("rtrans_modern_stage_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
# Keep the shared counts cache isolated from the repository tree.
Sys.setenv(RTRANS_COUNTS_CACHE_DIR = file.path(work, "counts_cache"))
on.exit(Sys.unsetenv("RTRANS_COUNTS_CACHE_DIR"), add = TRUE)

# ---- fixtures -----------------------------------------------------------------
samples_design <- data.frame(
  "Sample names" = c("ctrl_1", "ctrl_2", "ctrl_3", "treat_1", "treat_2", "treat_3"),
  Condition = c("control", "control", "control", "treatment", "treatment", "treatment"),
  check.names = FALSE, stringsAsFactors = FALSE
)
s_design <- file.path(work, "samples_design.tsv")
write_tsv(samples_design, s_design)

samples_two <- data.frame(
  "Sample names" = c("ctrl_1", "treat_1"),
  Condition = c("control", "treatment"),
  check.names = FALSE, stringsAsFactors = FALSE
)
s_two <- file.path(work, "samples_two.tsv")
write_tsv(samples_two, s_two)

set.seed(42)
n_genes <- 24L
genes <- sprintf("GENE%02d", seq_len(n_genes))
base <- 40 + seq_len(n_genes) * 5
counts_mat <- sapply(1:6, function(j) {
  as.integer(round(base * exp(rnorm(n_genes, 0, 0.15)) + (if (j > 3) 20 else 0)))
})
colnames(counts_mat) <- samples_design[["Sample names"]]
counts_dir <- file.path(work, "counts")
dir.create(counts_dir)
for (s in colnames(counts_mat)) {
  write.table(
    data.frame(genes, counts_mat[, s]),
    file.path(counts_dir, paste0(s, ".txt")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

# ---- 1. staged pipeline parity with monolithic base (features = "") -----------
res_mono <- file.path(work, "results_mono_base")
r <- run_monolithic(work, "base", build_args(scripts$monolithic, res_mono, s_design, counts_dir))
staged <- run_stages(work, "base", function(script, results_dir) {
  build_args(script, results_dir, s_design, counts_dir)
})
m_mono <- read_manifest(res_mono)
m_stage <- read_manifest(staged$results_dir)
assert_manifest_parity(m_mono, m_stage, "base")
assert_true(identical(m_stage$method, "deseq2/limma"), "base staged method recorded")
assert_true(file.exists(file.path(staged$results_dir, "models", "test", "modern", "cpm_matrix.tsv")),
            "staged base cpm_matrix.tsv produced")
compare_tsv_equal(
  file.path(res_mono, "models", "test", "modern", "cpm_matrix.tsv"),
  file.path(staged$results_dir, "models", "test", "modern", "cpm_matrix.tsv"),
  "staged vs monolithic cpm_matrix"
)

sm_design <- read_stage_manifest(staged$results_dir, "design")
sm_de <- read_stage_manifest(staged$results_dir, "de")
sm_genesets <- read_stage_manifest(staged$results_dir, "genesets")
sm_plots <- read_stage_manifest(staged$results_dir, "plots")
assert_true(identical(sm_design$step, "modern_de_design"), "design stage step name")
assert_true(identical(sm_design$stage, "design"), "design stage identifier")
assert_true(identical(sm_design$status, "ok"), "design stage status ok")
assert_true("cpm_matrix.tsv" %in% as_chr(sm_design$files), "design stage lists cpm_matrix.tsv")
assert_true(is.list(sm_design$counts_cache) &&
              as.character(sm_design$counts_cache$status) %in% c("hit", "miss", "fallback", "bypassed"),
            "design stage manifest records counts_cache status")
assert_true(is.list(m_stage$counts_cache) &&
              as.character(m_stage$counts_cache$status) %in% c("hit", "miss", "fallback", "bypassed"),
            "final modern_de manifest records counts_cache status")
assert_true(is.character(m_stage$gene_universe_hash) &&
              nzchar(m_stage$gene_universe_hash),
            "final manifest records tested-gene universe hash (issue #39)")
assert_true(as.character(m_stage$gene_universe_hash_algorithm) %in%
              c("sha256", "md5"),
            "gene universe hash algorithm recorded explicitly")
assert_true(identical(as.integer(m_stage$gene_universe_size),
                      as.integer(m_stage$n_genes_tested)),
            "gene universe size matches n_genes_tested")
assert_true(grepl("sorted unique", as.character(m_stage$gene_universe_definition),
                  fixed = TRUE),
            "gene universe definition documented in manifest")
assert_true(identical(sm_de$step, "modern_de_de"), "de stage step name")
assert_true(grepl("skipped", sm_de$status, fixed = TRUE), "de stage recorded skipped when no DE features")
assert_true(identical(sm_genesets$step, "modern_de_genesets"), "genesets stage step name")
assert_true(grepl("skipped", sm_genesets$status, fixed = TRUE), "genesets stage recorded skipped")
assert_true(identical(sm_plots$step, "modern_de_plots"), "plots stage step name")
assert_true(grepl("skipped", sm_plots$status, fixed = TRUE), "plots stage recorded skipped")
stage_names <- vapply(m_stage$stages, function(x) as.character(x$stage), character(1))
assert_true(identical(stage_names, c("design", "de", "genesets", "plots")),
            "final manifest stages metadata lists all four stages in order")

# ---- 2. rerunning plots must not touch design/DE outputs ----------------------
state_dir <- file.path(staged$results_dir, ".modern_de_stages", "test")
modern_dir <- file.path(staged$results_dir, "models", "test", "modern")
tracked <- c(
  file.path(modern_dir, "cpm_matrix.tsv"),
  file.path(state_dir, "design.rds"),
  file.path(state_dir, "de.rds")
)
before_md5 <- tools::md5sum(tracked)
stale_plot <- file.path(modern_dir, "plots", "stale_old.png")
file.create(stale_plot)
plot_args <- build_args(scripts$plots, staged$results_dir, s_design, counts_dir)
r_plot <- run_script(scripts$plots, plot_args, file.path(work, "log_plots_rerun.txt"))
expect_ok(r_plot, "plots rerun")
after_md5 <- tools::md5sum(tracked)
assert_true(identical(unname(before_md5), unname(after_md5)),
            "plot rerun changed design/DE outputs or state")
assert_true(!file.exists(stale_plot), "plot stage removed stale plot")
# manifest stage still passes on unchanged states
r_man <- run_script(
  scripts$manifest,
  build_args(scripts$manifest, staged$results_dir, s_design, counts_dir),
  file.path(work, "log_manifest_rerun.txt")
)
expect_ok(r_man, "manifest rerun")

# ---- 3. two-sample log2FC-only staged parity ---------------------------------
res_mono_two <- file.path(work, "results_mono_two")
r <- run_monolithic(work, "two", build_args(scripts$monolithic, res_mono_two, s_two, counts_dir))
staged_two <- run_stages(work, "two", function(script, results_dir) {
  build_args(script, results_dir, s_two, counts_dir)
})
m_mono_two <- read_manifest(res_mono_two)
m_stage_two <- read_manifest(staged_two$results_dir)
assert_manifest_parity(m_mono_two, m_stage_two, "two-sample")
assert_true(identical(m_stage_two$method, "two_sample_log2fc_only"),
            "staged two-sample method recorded")
assert_true(identical(m_stage_two$two_sample_groups$numerator, "treatment"),
            "staged two-sample numerator recorded")
assert_true(identical(m_stage_two$two_sample_groups$denominator, "control"),
            "staged two-sample denominator recorded")
assert_true(is.character(m_stage_two$gene_universe_hash) &&
              nzchar(m_stage_two$gene_universe_hash) &&
              identical(as.integer(m_stage_two$gene_universe_size),
                        as.integer(m_stage_two$n_genes_tested)),
            "two-sample manifest records tested-gene universe hash/size")
assert_true(file.exists(file.path(staged_two$results_dir, "models", "test", "modern",
                                  "de_log2fc_only.tsv")),
            "staged two-sample DE table produced")
assert_true(file.exists(file.path(staged_two$results_dir, "models", "test", "modern",
                                  "plots", "log2fc_only.png")),
            "staged two-sample plot produced")
compare_tsv_equal(
  file.path(res_mono_two, "models", "test", "modern", "de_log2fc_only.tsv"),
  file.path(staged_two$results_dir, "models", "test", "modern", "de_log2fc_only.tsv"),
  "staged vs monolithic two-sample DE table"
)
sm_de_two <- read_stage_manifest(staged_two$results_dir, "de")
sm_plots_two <- read_stage_manifest(staged_two$results_dir, "plots")
assert_true("de_log2fc_only.tsv" %in% as_chr(sm_de_two$files),
            "DE stage manifest lists two-sample table")
assert_true(all(c("plots/log2fc_only.png", "plots/log2fc_only.pdf") %in%
                  as_chr(sm_plots_two$files)),
            "plot stage manifest lists two-sample plots")

# ---- 4. missing input in design stage fails explicitly -----------------------
res_bad <- file.path(work, "results_stage_missing_input")
args_bad <- build_args(scripts$design, res_bad, s_design, counts_dir,
                       counts_table = file.path(work, "does_not_exist_counts.tsv"))
r_bad <- run_script(scripts$design, args_bad, file.path(work, "log_missing_input.txt"))
assert_true(!identical(as.integer(r_bad$status), 0L), "missing counts table must fail")
assert_true(grepl("not found", r_bad$log, ignore.case = TRUE),
            "missing counts table error explicit")
assert_true(!file.exists(file.path(res_bad, "models", "test", "modern",
                                   "modern_de.manifest.json")),
            "failed design run must not write final manifest")
assert_true(!file.exists(file.path(res_bad, "models", "test", "modern", "stages",
                                   "modern_de_design.manifest.json")),
            "failed design run must not write design stage manifest")

# ---- 5. missing upstream stage state fails explicitly ------------------------
res_no_design <- file.path(work, "results_stage_no_design")
args_de <- build_args(scripts$de, res_no_design, s_design, counts_dir)
r_de <- run_script(scripts$de, args_de, file.path(work, "log_missing_state.txt"))
assert_true(!identical(as.integer(r_de$status), 0L), "DE stage without design state must fail")
assert_true(grepl("design stage state not found", r_de$log, fixed = TRUE),
            "missing design state error explicit")

# ---- 6. transactional stage reruns (issue #63) -------------------------------
tx_results <- staged_two$results_dir
mod_dir <- file.path(tx_results, "models", "test", "modern")
state_dir_tx <- file.path(tx_results, ".modern_de_stages", "test")
has_tx_leftovers <- function(dir) {
  any(grepl("^(\\..*tx_|.*\\.tx_(out|state|backup)_)",
            list.files(dir, all.files = TRUE, no.. = TRUE)))
}

# 6a. invalid design contrast fails without touching previous outputs/state
before_tree <- snapshot_tree(mod_dir)
before_state <- snapshot_tree(state_dir_tx)
bad_spec <- list(
  name = "Condition", slug = "test", formula = "~ Condition",
  contrast = list(factor = "Condition", numerator = "not_a_level",
                  denominator = "treatment")
)
r_bad_design <- run_script(
  scripts$design,
  build_args(scripts$design, tx_results, s_two, counts_dir,
             model_spec = bad_spec),
  file.path(work, "log_tx_design_fail.txt")
)
assert_true(!identical(as.integer(r_bad_design$status), 0L),
            "design validation failure (unknown contrast level) must fail")
assert_true(grepl("Contrast numerator level 'not_a_level' not found",
                  r_bad_design$log, fixed = TRUE),
            "design validation error is explicit")
assert_true(identical(snapshot_tree(mod_dir), before_tree),
            "failed design rerun preserved previous outputs and manifests")
assert_true(identical(snapshot_tree(state_dir_tx), before_state),
            "failed design rerun preserved previous RDS state")
assert_true(!has_tx_leftovers(dirname(mod_dir)),
            "failed design rerun cleaned staging output directories")
assert_true(!has_tx_leftovers(dirname(state_dir_tx)),
            "failed design rerun cleaned staging state directories")

# 6b. DE-stage failure preserves previous DE tables, manifest and RDS state
design_rds <- file.path(state_dir_tx, "design.rds")
design_backup <- file.path(work, "design.rds.tx_backup")
assert_true(file.copy(design_rds, design_backup, overwrite = TRUE),
            "design state backup for DE failure test")
ds_corrupt <- readRDS(design_rds)
ds_corrupt$counts_nz <- NULL
saveRDS(ds_corrupt, design_rds)
before_de_tree <- snapshot_tree(mod_dir)
before_de_state <- snapshot_tree(state_dir_tx)
r_bad_de <- run_script(
  scripts$de,
  build_args(scripts$de, tx_results, s_two, counts_dir),
  file.path(work, "log_tx_de_fail.txt")
)
assert_true(!identical(as.integer(r_bad_de$status), 0L),
            "DE stage failure must return non-zero status")
assert_true(grepl("counts_nz", r_bad_de$log, fixed = TRUE),
            "DE stage failure log identifies the corrupted input")
assert_true(file.exists(file.path(mod_dir, "de_log2fc_only.tsv")),
            "failed DE rerun preserved previous DE table")
assert_true(identical(snapshot_tree(mod_dir), before_de_tree),
            "failed DE rerun preserved previous outputs and manifests")
assert_true(identical(snapshot_tree(state_dir_tx), before_de_state),
            "failed DE rerun preserved previous RDS state")
assert_true(!has_tx_leftovers(dirname(mod_dir)),
            "failed DE rerun cleaned staging output directories")
assert_true(!has_tx_leftovers(dirname(state_dir_tx)),
            "failed DE rerun cleaned staging state directories")
assert_true(file.copy(design_backup, design_rds, overwrite = TRUE),
            "restore design state after DE failure test")

# 6c. successful reruns replace stale owned files and keep unowned files
stale_de <- file.path(mod_dir, "de_deseq2_mle.tsv")
writeLines("stale", stale_de)
stale_plot <- file.path(mod_dir, "plots", "stale_old.png")
writeLines("stale", stale_plot)
keep_file <- file.path(mod_dir, "keep_unowned.txt")
writeLines("keep", keep_file)
before_upstream <- snapshot_files(c(
  file.path(mod_dir, "cpm_matrix.tsv"),
  file.path(state_dir_tx, "design.rds")
))
r_plot_ok <- run_script(
  scripts$plots,
  build_args(scripts$plots, tx_results, s_two, counts_dir),
  file.path(work, "log_tx_plots_ok.txt")
)
expect_ok(r_plot_ok, "plots rerun after failed runs")
assert_true(!file.exists(stale_plot),
            "successful plots rerun removes stale plots")
assert_true(file.exists(file.path(mod_dir, "plots", "log2fc_only.png")),
            "successful plots rerun regenerated plots")
r_de_ok <- run_script(
  scripts$de,
  build_args(scripts$de, tx_results, s_two, counts_dir),
  file.path(work, "log_tx_de_ok.txt")
)
expect_ok(r_de_ok, "DE rerun after failed runs")
assert_true(!file.exists(stale_de),
            "successful DE rerun removes stale owned DE tables")
assert_true(file.exists(keep_file),
            "DE-stage stale cleanup keeps files it does not own")
assert_true(file.exists(file.path(mod_dir, "de_log2fc_only.tsv")),
            "successful DE rerun regenerated DE table")
assert_true(identical(snapshot_files(c(
  file.path(mod_dir, "cpm_matrix.tsv"),
  file.path(state_dir_tx, "design.rds")
)), before_upstream),
            "DE/plots reruns left design outputs and state untouched")
assert_true(!has_tx_leftovers(dirname(mod_dir)) &&
              !has_tx_leftovers(dirname(state_dir_tx)),
            "successful stage reruns cleaned staging directories")

# 6d. successful design rerun replaces whole output/state and removes stale data
stale_root <- file.path(mod_dir, "stale_root.tsv")
writeLines("stale", stale_root)
writeLines("stale", file.path(mod_dir, "plots", "stale_old.png"))
r_design_ok <- run_script(
  scripts$design,
  build_args(scripts$design, tx_results, s_two, counts_dir),
  file.path(work, "log_tx_design_ok.txt")
)
expect_ok(r_design_ok, "design rerun after failed runs")
assert_true(!file.exists(stale_root),
            "successful design rerun removes stale root files")
assert_true(!file.exists(file.path(mod_dir, "plots", "stale_old.png")),
            "successful design rerun removes stale plots")
assert_true(!file.exists(keep_file),
            "successful design rerun replaces the whole output directory")
assert_true(!file.exists(file.path(mod_dir, "de_log2fc_only.tsv")),
            "successful design rerun drops stale downstream DE tables")
assert_true(file.exists(file.path(mod_dir, "cpm_matrix.tsv")),
            "successful design rerun wrote a new cpm_matrix.tsv")
assert_true(!file.exists(file.path(state_dir_tx, "de.rds")),
            "successful design rerun drops stale downstream RDS state")
assert_true(file.exists(file.path(state_dir_tx, "design.rds")),
            "successful design rerun wrote design RDS state")
assert_true(!has_tx_leftovers(dirname(mod_dir)) &&
              !has_tx_leftovers(dirname(state_dir_tx)),
            "successful design rerun cleaned staging directories")
# ---- 6. issue #65: MSigDB species resolution, cache keys and mock fetch ------
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))

expect_error_r <- function(expr, pattern, msg) {
  err <- tryCatch({ force(expr); NULL }, error = function(e) e)
  assert_true(!is.null(err), paste("expected error:", msg))
  assert_true(grepl(pattern, conditionMessage(err)),
              sprintf("error message mismatch (%s): got '%s'", msg, conditionMessage(err)))
  invisible(conditionMessage(err))
}

assert_true(identical(msigdb_normalize_species("Homo sapiens"), "human"),
            "scientific human alias resolves")
assert_true(identical(modern_de_msig_species_name("hsa"), "human"), "hsa alias resolves")
assert_true(identical(modern_de_msig_species_name("mmu"), "mouse"), "mmu alias resolves")
assert_true(identical(modern_de_msig_species_name("rno"), "rat"), "rno alias resolves")
assert_true(identical(modern_de_msig_species_name("dme"), "fly"), "dme alias resolves")
assert_true(identical(modern_de_msig_species_name("zebrafish"), "zebrafish"),
            "zebrafish profile species resolves")
assert_true(identical(modern_de_msig_species_name("Danio rerio"), "zebrafish"),
            "Danio rerio resolves to zebrafish")
assert_true(identical(modern_de_msig_species_name("worm"), "worm"), "worm resolves")
assert_true(identical(modern_de_msig_species_name("Caenorhabditis elegans"), "worm"),
            "Caenorhabditis elegans resolves to worm")
assert_true(is.null(msigdb_normalize_species("unicorn_species")),
            "unsupported species has no fallback")
expect_error_r(modern_de_msig_species_name("unicorn_species"),
               "Unsupported MSigDB species", "unsupported species errors explicitly")
expect_error_r(modern_de_msig_species_name(NA_character_),
               "Unsupported MSigDB species", "NA species errors explicitly")

# msigdbr-accepted argument mapping (validated against msigdbr 26.x/babelgene).
assert_true(identical(msigdb_species_msigdbr_arg("human"), "human"), "msigdbr human arg")
assert_true(identical(msigdb_species_msigdbr_arg("mouse"), "mouse"), "msigdbr mouse arg")
assert_true(identical(msigdb_species_msigdbr_arg("rat"), "rat"), "msigdbr rat arg")
assert_true(identical(msigdb_species_msigdbr_arg("fly"), "Drosophila melanogaster"),
            "msigdbr fly arg is accepted scientific name")
assert_true(identical(msigdb_species_msigdbr_arg("zebrafish"), "zebrafish"),
            "msigdbr zebrafish arg")
assert_true(identical(msigdb_species_msigdbr_arg("worm"), "Caenorhabditis elegans"),
            "msigdbr worm arg is accepted scientific name")

# Resolver reads org$msigdb_species first, then recognizable org$code only.
rz <- resolve_msigdb_species(list(msigdb = TRUE, msigdb_species = "zebrafish", code = "dre"))
assert_true(identical(rz$species, "zebrafish") &&
              identical(rz$source, "org$msigdb_species") &&
              identical(rz$database_mode, "msigdbr"),
            "zebrafish resolved from org$msigdb_species with mode msigdbr")
rw <- resolve_msigdb_species(list(msigdb = TRUE, msigdb_species = "worm", code = "cel"))
assert_true(identical(rw$species, "worm") &&
              identical(rw$msigdbr_species_arg, "Caenorhabditis elegans"),
            "worm resolved with accepted msigdbr species arg")
rd <- resolve_msigdb_species(list(msigdb = TRUE, code = "dre"))
assert_true(identical(rd$species, "zebrafish") && identical(rd$source, "org$code"),
            "missing msigdb_species falls back to recognizable profile code")
rc <- resolve_msigdb_species(list(msigdb = TRUE, code = "cel"))
assert_true(identical(rc$species, "worm"), "cel profile code resolves worm")
expect_error_r(resolve_msigdb_species(list(msigdb = TRUE, msigdb_species = "unicorn", code = "hsa")),
               "Unsupported MSigDB species",
               "unsupported msigdb_species must not fall back to profile code/human")
expect_error_r(resolve_msigdb_species(list(msigdb = TRUE, code = "not_a_species")),
               "Unsupported MSigDB species",
               "unrecognized profile code errors instead of human")
expect_error_r(resolve_msigdb_species(list(msigdb = TRUE)),
               "MSigDB species cannot be resolved",
               "missing species/code errors instead of human")

# Existing model organism profiles keep resolving (human/mouse/rat/fly).
profiles <- load_organism_profiles(root)
for (pk in c("human", "mouse", "rat", "fly", "zebrafish", "worm")) {
  pr <- profiles[[pk]]
  rr <- resolve_msigdb_species(pr)
  assert_true(is.list(rr) && nzchar(rr$species) && rr$species != "human" || pk == "human",
              paste("profile resolves:", pk))
}
assert_true(identical(resolve_msigdb_species(profiles$human)$species, "human"), "human profile ok")
assert_true(identical(resolve_msigdb_species(profiles$mouse)$species, "mouse"), "mouse profile ok")
assert_true(identical(resolve_msigdb_species(profiles$rat)$species, "rat"), "rat profile ok")
assert_true(identical(resolve_msigdb_species(profiles$fly)$species, "fly"), "fly profile ok")
assert_true(identical(resolve_msigdb_species(profiles$zebrafish)$species, "zebrafish"),
            "zebrafish profile ok")
assert_true(identical(resolve_msigdb_species(profiles$worm)$species, "worm"), "worm profile ok")

# Cache key includes database mode and species; old human cache is not reused.
msig_root <- file.path(work, "msig_cache_root")
old_human_cache <- file.path(msig_root, "resources", "cache", "msigdb",
                             "msigdb_human_H.rds")
dir.create(dirname(old_human_cache), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(genes = list(FAKE_HUMAN = "HUMAN_ONLY")), old_human_cache)
calls <- list()
mock_fetch <- function(sp, coll) {
  calls[[length(calls) + 1L]] <<- list(species = sp, collection = coll)
  data.frame(gs_name = c("HALLMARK_X", "HALLMARK_Y"),
             gene_symbol = c("g1", "g2"),
             ensembl_gene = c("ENSDARG1", "ENSDARG2"),
             stringsAsFactors = FALSE)
}
org_zf <- list(msigdb = TRUE, msigdb_species = "zebrafish", code = "dre")
res_zf <- modern_de_get_msigdb_sets(msig_root, org_zf, "zebrafish", "H", fetch = mock_fetch)
assert_true(length(calls) == 1L, "zebrafish fetch called once (old human cache ignored)")
assert_true(identical(calls[[1L]]$species, "zebrafish") &&
              identical(calls[[1L]]$collection, "H"),
            "zebrafish fetch uses resolved species, not human")
assert_true(identical(res_zf$species, "zebrafish") &&
              identical(res_zf$database_mode, "msigdbr") &&
              identical(res_zf$msigdbr_species, "zebrafish") &&
              identical(res_zf$collection, "H") &&
              identical(res_zf$cache_key, "msigdb_msigdbr_zebrafish_H.rds"),
            "zebrafish result records species and msigdbr database mode")
assert_true(identical(sort(names(res_zf$genes)), c("HALLMARK_X", "HALLMARK_Y")),
            "zebrafish mock gene sets parsed")
zf_cache <- file.path(msig_root, "resources", "cache", "msigdb",
                      "msigdb_msigdbr_zebrafish_H.rds")
assert_true(file.exists(zf_cache), "species/database-mode-qualified zebrafish cache written")
# cache hit must not call fetch again
res_zf2 <- modern_de_get_msigdb_sets(msig_root, org_zf, "dre", "H",
                                     fetch = function(sp, coll) stop("cache should be used"))
assert_true(length(calls) == 1L, "zebrafish cache hit does not refetch")
assert_true(identical(names(res_zf2$genes), names(res_zf$genes)),
            "cached zebrafish sets returned")

# worm uses Caenorhabditis elegans query arg and separate cache key
worm_seen <- NULL
mock_worm <- function(sp, coll) {
  worm_seen <<- sp
  data.frame(gs_name = "HALLMARK_Z", gene_symbol = "w1",
             ensembl_gene = "WBGene00000001", stringsAsFactors = FALSE)
}
org_worm <- list(msigdb = TRUE, msigdb_species = "worm", code = "cel")
res_worm <- modern_de_get_msigdb_sets(msig_root, org_worm, "cel", "H", fetch = mock_worm)
assert_true(identical(worm_seen, "Caenorhabditis elegans"),
            "worm maps to msigdbr-accepted scientific species")
assert_true(identical(res_worm$species, "worm") &&
              identical(res_worm$cache_key, "msigdb_msigdbr_worm_H.rds"),
            "worm cache key records worm species and msigdbr mode")
assert_true(file.exists(file.path(msig_root, "resources", "cache", "msigdb",
                                  "msigdb_msigdbr_worm_H.rds")),
            "worm cache file written")

# human/mouse/rat/fly mocks keep working with accepted args and distinct cache keys
expected_args <- c(human = "human", mouse = "mouse", rat = "rat",
                   fly = "Drosophila melanogaster")
for (nm in names(expected_args)) {
  seen <- NULL
  org_t <- list(msigdb = TRUE, msigdb_species = nm, code = nm)
  root_t <- file.path(work, paste0("msig_cache_", nm))
  res_t <- modern_de_get_msigdb_sets(root_t, org_t, nm, "H", fetch = function(sp, coll) {
    seen <<- sp
    data.frame(gs_name = "HALLMARK_T", gene_symbol = "g1",
               ensembl_gene = "ENSG1", stringsAsFactors = FALSE)
  })
  assert_true(identical(seen, unname(expected_args[[nm]])),
              paste("msigdbr arg for", nm))
  assert_true(identical(res_t$species, nm) &&
                identical(res_t$database_mode, "msigdbr"),
              paste("manifest species/mode for", nm))
  assert_true(file.exists(file.path(root_t, "resources", "cache", "msigdb",
                                    paste0("msigdb_msigdbr_", nm, "_H.rds"))),
              paste("cache key for", nm))
}

# unsupported species: error before mock fetch and before creating cache keys
bad_root <- file.path(work, "msig_bad_root")
org_bad <- list(msigdb = TRUE, msigdb_species = "unicorn_species", code = "hsa")
bad_calls <- 0L
expect_error_r(
  modern_de_get_msigdb_sets(bad_root, org_bad, "unicorn_species", "H",
                            fetch = function(sp, coll) { bad_calls <<- bad_calls + 1L; data.frame() }),
  "Unsupported MSigDB species",
  "unsupported species fails before cache/fetch"
)
assert_true(bad_calls == 0L, "unsupported species never calls msigdbr")
assert_true(!dir.exists(file.path(bad_root, "resources", "cache", "msigdb")),
            "unsupported species leaves no cache directory/keys")
assert_true(!any(grepl("human", list.files(file.path(bad_root, "resources", "cache"),
                                           recursive = TRUE))),
            "unsupported species leaves no human cache keys")

# failing msigdbr fetch must not write a cache file
fail_root <- file.path(work, "msig_fail_root")
expect_error_r(
  modern_de_get_msigdb_sets(fail_root, org_zf, "zebrafish", "C2",
                            fetch = function(sp, coll) stop("mock network failure")),
  "msigdbr\\(\\) failed",
  "msigdbr fetch error propagates"
)
assert_true(!file.exists(file.path(fail_root, "resources", "cache", "msigdb",
                                   "msigdb_msigdbr_zebrafish_C2.rds")),
            "failed fetch leaves no cache file")

# stage itself rejects unsupported species before cleaning/writing/cache and
# before requiring gene-set packages.
bad_stage_root <- file.path(work, "msig_bad_stage")
bad_design <- list(
  stage = "design", model = "M1", slug = "m1",
  org = list(msigdb = TRUE, msigdb_species = "unicorn_species", code = "hsa"),
  two_sample_mode = FALSE, species = "human",
  out_dir = file.path(bad_stage_root, "models", "m1", "modern")
)
bad_ctx <- list(
  features = "fgsea", gene_set_collections = "H",
  state_dir = file.path(bad_stage_root, ".modern_de_stages", "m1")
)
expect_error_r(
  modern_de_genesets_stage(bad_ctx, bad_design, list(stage = "de", de_methods_run = character())),
  "Unsupported MSigDB species",
  "genesets stage rejects unsupported MSigDB species explicitly"
)
assert_true(!dir.exists(bad_design$out_dir),
            "failed genesets stage writes no stage outputs/manifest")
assert_true(!dir.exists(file.path(bad_stage_root, "resources", "cache", "msigdb")),
            "failed genesets stage leaves no misleading cache keys")

cat("OK: R modern_de stage tests passed (", work, ")\n", sep = "")
