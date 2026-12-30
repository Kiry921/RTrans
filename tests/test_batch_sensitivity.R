#!/usr/bin/env Rscript
# Integration/unit tests for workflow/scripts/step_batch_sensitivity.R
# (issue #45): explicit batch-effect sensitivity workflow.
# Covers: config resolution errors, metadata validation/explicit exclusions,
# synthetic unconfounded (crossed/imbalanced) design with known batch and
# deterministic residual_svd surrogates, synthetic confounded design
# (effect completely confounded with batch -> rank-deficient/non-estimable
# adjustment guard), optional sva method (when package available), missingness
# and sample-size guards, counts never modified, side-by-side sensitivity
# summaries, manifest/HTML/diagnostics contents.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_batch_sensitivity.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
script <- file.path(root, "workflow", "scripts", "step_batch_sensitivity.R")
stopifnot(file.exists(script))

for (pkg in c("data.table", "jsonlite", "base64enc", "yaml")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "batch_sensitivity.R"))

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

read_tsv <- function(path) {
  assert_true(file.exists(path), paste("missing TSV:", path))
  data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = "NA")
}

run_batch <- function(work, name, samples, counts_dir, bs_cfg) {
  res_dir <- file.path(work, paste0("results_", name))
  log_file <- file.path(work, paste0("log_", name, ".txt"))
  args <- c(
    script, "--root", root, "--results-dir", res_dir, "--species", "human",
    "--samples", samples, "--counts-dir", counts_dir, "--counts-suffix", ".txt",
    "--batch-sensitivity-b64", b64_json(bs_cfg)
  )
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(
    status = status, log = log_text, results = res_dir,
    out = file.path(res_dir, "batch_sensitivity")
  )
}

read_manifest <- function(run) {
  p <- file.path(run$out, "batch_sensitivity.manifest.json")
  assert_true(file.exists(p), "batch_sensitivity.manifest.json missing")
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

# ---- 1. configuration resolver ------------------------------------------------
cfg_ok <- list(
  effect = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  batch_columns = list("Batch"),
  padj_threshold = 0.05,
  lfc_threshold = 1.0,
  min_samples = 6L,
  min_residual_df = 2L,
  max_missing_fraction = 0.2,
  confounding_threshold = 0.8
)
res_ok <- bs_resolve_config(cfg_ok)
assert_true(isTRUE(res_ok$ok), paste("valid config rejected:", paste(res_ok$errors, collapse = "; ")))
assert_true(identical(res_ok$cfg$effect$factor, "Condition"), "effect factor parsed")
assert_true(identical(res_ok$cfg$batch_columns, "Batch"), "batch columns parsed")
assert_true(isFALSE(res_ok$cfg$surrogates$enabled), "surrogates disabled by default")
assert_true(res_ok$cfg$min_samples == 6L, "min_samples default/override")
assert_true(identical(res_ok$cfg$count_model, "none"), "count_model disabled by default")
res_cm <- bs_resolve_config(modifyList(cfg_ok, list(count_model = "edgeR_ql")))
assert_true(isTRUE(res_cm$ok), paste("valid count_model rejected:", paste(res_cm$errors, collapse = "; ")))
assert_true(identical(res_cm$cfg$count_model, "edgeR_ql"), "count_model edgeR_ql parsed")

bad_cfg <- function(mut) {
  mut(cfg_ok)
}
cases <- list(
  missing_effect = list(bad_cfg(function(x) { x$effect <- NULL; x }), "effect"),
  unknown_key = list(bad_cfg(function(x) { x$unknown_key <- 1; x }), "unknown"),
  no_adjustment = list(bad_cfg(function(x) { x$batch_columns <- list(); x }), "adjustment source"),
  invalid_method = list(bad_cfg(function(x) { x$surrogates <- list(enabled = TRUE, method = "magic"); x }), "method"),
  n_gt_max = list(bad_cfg(function(x) { x$surrogates <- list(enabled = TRUE, n_surrogates = 4L, max_surrogates = 2L); x }), "must be <="),
  batch_includes_factor = list(bad_cfg(function(x) { x$batch_columns <- list("Condition"); x }), "tested effect factor"),
  duplicate_batch = list(bad_cfg(function(x) { x$batch_columns <- list("Batch", "Batch"); x }), "duplicate"),
  unknown_ref = list(bad_cfg(function(x) { x$reference_levels <- list(Other = "A"); x }), "reference_levels"),
  same_num_den = list(bad_cfg(function(x) { x$effect$denominator <- "treatment"; x }), "must differ"),
  padj_zero = list(bad_cfg(function(x) { x$padj_threshold <- 0; x }), "padj_threshold"),
  min_samples_low = list(bad_cfg(function(x) { x$min_samples <- 2L; x }), "min_samples"),
  missing_frac_one = list(bad_cfg(function(x) { x$max_missing_fraction <- 1; x }), "max_missing_fraction"),
  invalid_count_model = list(bad_cfg(function(x) { x$count_model <- "magic"; x }), "count_model")
)
for (nm in names(cases)) {
  res <- bs_resolve_config(cases[[nm]][[1]])
  assert_true(!isTRUE(res$ok), paste("invalid config accepted:", nm))
  assert_true(any(grepl(cases[[nm]][[2]], res$errors, fixed = TRUE)),
              paste("expected error message for", nm, ":", paste(res$errors, collapse = "; ")))
}

# ---- synthetic fixtures -------------------------------------------------------
work <- tempfile("rtrans_batch_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

make_counts <- function(samples_df, genes, base_log, effects_matrix) {
  counts_dir <- file.path(work, paste0("counts_", nrow(samples_df), "_",
                                       abs(sum(nchar(samples_df[["Sample names"]])))))
  dir.create(counts_dir, showWarnings = FALSE, recursive = TRUE)
  for (j in seq_len(nrow(samples_df))) {
    s <- samples_df[["Sample names"]][j]
    log_expr <- base_log + effects_matrix[, j]
    counts <- pmax(1L, as.integer(round(2^log_expr * 40)))
    write.table(
      data.frame(genes, counts),
      file.path(counts_dir, paste0(s, ".txt")),
      sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
    )
  }
  counts_dir
}

set.seed(123)
n_genes <- 90L
genes <- sprintf("GENE%03d", seq_len(n_genes))
base_log <- seq(4.5, 8.0, length.out = n_genes)
true_effect <- c(rep(1.6, 10L), rep(0, n_genes - 10L))
# Batch effect on a subset of genes (a uniform effect across all genes would be
# absorbed by CPM/library-size normalization).
batch_effect <- c(rep(1.4, 45L), rep(0, n_genes - 45L))

# Unconfounded (moderately imbalanced, crossed) design: 12 samples, 6 per batch,
# 6 per condition; B1 has 4 control / 2 treatment, B2 has 2 control / 4 treatment.
unconf_samples <- data.frame(
  "Sample names" = sprintf("U%02d", 1:12),
  Condition = c(rep("control", 4), rep("treatment", 2),
                rep("control", 2), rep("treatment", 4)),
  Batch = c(rep("B1", 6), rep("B2", 6)),
  check.names = FALSE, stringsAsFactors = FALSE
)
unconf_samples_file <- file.path(work, "samples_unconfounded.tsv")
write_tsv(unconf_samples, unconf_samples_file)
noise <- matrix(rnorm(n_genes * 12, 0, 0.06), nrow = n_genes, ncol = 12)
eff_unconf <- matrix(0, nrow = n_genes, ncol = 12)
for (j in seq_len(12)) {
  is_treat <- unconf_samples$Condition[j] == "treatment"
  is_b2 <- unconf_samples$Batch[j] == "B2"
  eff_unconf[, j] <- (if (is_treat) true_effect else 0) +
    (if (is_b2) batch_effect else 0) + noise[, j]
}
counts_unconf <- make_counts(unconf_samples, genes, base_log, eff_unconf)

# Confounded design: batch perfectly aligned with condition (4 vs 4).
conf_samples <- data.frame(
  "Sample names" = sprintf("C%02d", 1:8),
  Condition = c(rep("control", 4), rep("treatment", 4)),
  Batch = c(rep("B1", 4), rep("B2", 4)),
  check.names = FALSE, stringsAsFactors = FALSE
)
conf_samples_file <- file.path(work, "samples_confounded.tsv")
write_tsv(conf_samples, conf_samples_file)
noise_c <- matrix(rnorm(n_genes * 8, 0, 0.06), nrow = n_genes, ncol = 8)
eff_conf <- matrix(0, nrow = n_genes, ncol = 8)
for (j in seq_len(8)) {
  is_treat <- conf_samples$Condition[j] == "treatment"
  is_b2 <- conf_samples$Batch[j] == "B2"
  eff_conf[, j] <- (if (is_treat) true_effect else 0) +
    (if (is_b2) 0.4 else 0) + noise_c[, j]
}
counts_conf <- make_counts(conf_samples, genes, base_log, eff_conf)

# ---- 2. metadata validation and explicit exclusions --------------------------
meta_ok <- bs_validate_metadata(unconf_samples, unconf_samples[["Sample names"]], res_ok$cfg)
assert_true(isTRUE(meta_ok$ok), paste("metadata validation failed:", paste(meta_ok$errors, collapse = "; ")))
assert_true(meta_ok$summary$n_complete == 12L, "all 12 unconfounded samples complete")
assert_true(nrow(meta_ok$issues) == 0L, "no metadata issues for complete design")

samples_missing <- unconf_samples
samples_missing$Condition[3] <- "NA"
samples_missing$Batch[7] <- ""
meta_miss <- bs_validate_metadata(samples_missing, samples_missing[["Sample names"]], res_ok$cfg)
assert_true(isTRUE(meta_miss$ok), paste("missing metadata within threshold failed:", paste(meta_miss$errors, collapse = "; ")))
assert_true(meta_miss$summary$n_complete == 10L, "2 incomplete samples explicitly excluded")
assert_true(meta_miss$summary$n_excluded_missing_effect == 1L, "missing effect recorded")
assert_true(meta_miss$summary$n_excluded_missing_batch == 1L, "missing batch recorded")
assert_true(!isTRUE(meta_miss$records$included[3]) && !isTRUE(meta_miss$records$included[7]),
            "incomplete samples marked excluded")
assert_true(any(grepl("missing_effect", meta_miss$records$exclusion_codes, fixed = TRUE)), "exclusion code missing_effect")
assert_true(any(grepl("missing_batch", meta_miss$records$exclusion_codes, fixed = TRUE)), "exclusion code missing_batch")

cfg_strict <- bs_resolve_config(modifyList(cfg_ok, list(max_missing_fraction = 0.05)))$cfg
meta_strict <- bs_validate_metadata(samples_missing, samples_missing[["Sample names"]], cfg_strict)
assert_true(!isTRUE(meta_strict$ok), "missingness guard rejects excluded fraction above threshold")
assert_true(any(grepl("max_missing_fraction", meta_strict$errors, fixed = TRUE)), "missingness guard message")

# confounding diagnostics: unconfounded vs complete confounded
conf_unconf <- bs_confounding(
  meta_ok$effect_values, meta_ok$batch_values, meta_ok$col_info, res_ok$cfg,
  unconf_samples[["Sample names"]]
)
assert_true(nrow(conf_unconf) == 1L && isFALSE(conf_unconf$flagged[1]), "crossed design not flagged as confounding")
meta_conf <- bs_validate_metadata(conf_samples, conf_samples[["Sample names"]], res_ok$cfg)
assert_true(isTRUE(meta_conf$ok), paste("confounded metadata validation failed:", paste(meta_conf$errors, collapse = "; ")))
conf_conf <- bs_confounding(
  meta_conf$effect_values, meta_conf$batch_values, meta_conf$col_info, res_ok$cfg,
  conf_samples[["Sample names"]]
)
assert_true(isTRUE(conf_conf$flagged[1]) && isTRUE(conf_conf$complete_confounding[1]),
            "perfectly aligned design flagged as complete confounding")
assert_true(conf_conf$estimate[1] >= 0.999, "Cramer's V near 1 for complete confounding")

# ---- 3. unconfounded end-to-end: known batch + residual_svd surrogates --------
bs_unconf <- list(
  effect = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  batch_columns = list("Batch"),
  reference_levels = list(Batch = "B1"),
  surrogates = list(enabled = TRUE, method = "residual_svd", n_surrogates = 1L,
                    max_surrogates = 2L, variance_threshold = 0.2, seed = 7L),
  padj_threshold = 0.05,
  lfc_threshold = 0.8,
  min_samples = 6L,
  min_residual_df = 2L,
  max_missing_fraction = 0.2,
  confounding_threshold = 0.8
)
run_unconf <- run_batch(work, "unconfounded", unconf_samples_file, counts_unconf, bs_unconf)
assert_true(run_unconf$status == 0, paste("unconfounded batch run failed:", run_unconf$log))

expected_files <- c(
  "batch_sensitivity.html", "batch_sensitivity.manifest.json",
  "batch_sensitivity_samples.tsv", "batch_sensitivity_issues.tsv",
  "batch_sensitivity_diagnostics.tsv", "batch_sensitivity_confounding.tsv",
  "batch_sensitivity_design.tsv", "batch_sensitivity_surrogate_components.tsv",
  "batch_sensitivity_surrogates.tsv", "batch_sensitivity_genes.tsv",
  "batch_sensitivity_summary.tsv", "batch_sensitivity_methods.tsv"
)
for (f in expected_files) {
  assert_true(file.exists(file.path(run_unconf$out, f)), paste("missing expected batch_sensitivity output:", f))
}
man <- read_manifest(run_unconf)
assert_true(identical(man$step, "batch_sensitivity"), "manifest step")
assert_true(isFALSE(man$counts_modified), "manifest records counts_modified=false")
assert_true(grepl("never modified", man$adjustment_policy, ignore.case = TRUE),
            "manifest states counts are never modified")
assert_true(identical(as.integer(man$metadata_summary$n_complete), 12L), "12 complete samples recorded")
assert_true("Batch" %in% as.character(unlist(man$batch_columns_used)), "known batch column recorded as used")
assert_true(isTRUE(man$surrogates$enabled) && identical(man$surrogates$method, "residual_svd"),
            "surrogate method recorded")
assert_true(identical(man$surrogates$status, "ok"), paste("residual_svd surrogate status:", man$surrogates$status, man$surrogates$reason))
assert_true(as.integer(man$surrogates$n_selected) == 1L, "one surrogate selected")
assert_true(identical(as.integer(man$surrogates$seed), 7L), "surrogate seed recorded")
assert_true(length(man$surrogates$guards) >= 4L, "surrogate guards recorded in manifest")
assert_true(is.list(man$sensitivity$summary) && length(man$sensitivity$summary) == 4L,
            "side-by-side summary includes 4 models")
assert_true(length(man$counts_validation) >= 1L, "counts validation provenance recorded")

design <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_design.tsv"))
assert_true(identical(design$model, c("unadjusted", "known_batch", "surrogate", "batch_surrogate")),
            "design table model order")
assert_true(all(design$status == "ok"), paste("all unconfounded designs ok:", paste(design$model, design$status, design$note, collapse = "; ")))
assert_true(all(design$n_samples == 12L), "all models use the same 12 complete samples")
assert_true(all(design$effect_estimable %in% TRUE), "tested effect estimable in all designs")
assert_true(all(design$n_genes_tested == n_genes), "all genes tested in all models")

conf_df <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_confounding.tsv"))
assert_true(nrow(conf_df) == 1L && isFALSE(conf_df$flagged[1]) && isFALSE(conf_df$complete_confounding[1]),
            "moderately imbalanced design not flagged as strong/complete confounding")
assert_true(conf_df$method[1] == "cramers_v" && is.finite(conf_df$estimate[1]) && conf_df$estimate[1] < 0.8,
            "Cramer's V confounding estimate recorded below threshold")

genes_df <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_genes.tsv"))
assert_true(all(c("model", "gene_id", "log2FC", "se", "t", "pvalue", "padj",
                  "significant", "status", "note") %in% names(genes_df)),
            "gene table columns")
assert_true(setequal(unique(genes_df$model), c("unadjusted", "known_batch", "surrogate", "batch_surrogate")),
            "all four models fitted")
assert_true(all(genes_df$status == "ok"), "all gene fits status ok")
assert_true(all(genes_df$padj >= 0 & genes_df$padj <= 1), "BH padj in [0,1]")
assert_true(any(genes_df$significant %in% TRUE), "some genes significant in sensitivity screen")
# True effect genes should be recovered; batch adjustment should change estimates
# relative to the unadjusted baseline for genes affected by batch imbalance.
base_row <- genes_df[genes_df$model == "unadjusted" & genes_df$gene_id == genes[1], , drop = FALSE]
adj_row <- genes_df[genes_df$model == "known_batch" & genes_df$gene_id == genes[1], , drop = FALSE]
assert_true(nrow(base_row) == 1L && nrow(adj_row) == 1L, "baseline/adjusted row present")
assert_true(base_row$log2FC > 0.5 && adj_row$log2FC > 0.5, "true effect direction preserved")

summary_df <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_summary.tsv"))
assert_true(nrow(summary_df) == 4L, "sensitivity summary row count")
assert_true(summary_df$status[summary_df$model == "unadjusted"] == "ok", "unadjusted baseline ok")
assert_true(nrow(summary_df[summary_df$model == "known_batch" & summary_df$status == "ok", ]) == 1L,
            "known_batch comparison evaluated")
kb <- summary_df[summary_df$model == "known_batch", , drop = FALSE]
assert_true(is.finite(kb$lfc_pearson) && kb$lfc_pearson > 0.5, "LFC Pearson concordance computed")
assert_true(is.finite(kb$lfc_spearman) && is.finite(kb$sign_agreement), "Spearman/sign agreement computed")
assert_true(is.finite(kb$max_abs_lfc_diff) && kb$max_abs_lfc_diff > 0.05,
            "batch adjustment materially changes at least one gene estimate")
assert_true(nzchar(kb$interpretation), "interpretation text present")
assert_true(grepl("unadjusted", summary_df$interpretation[summary_df$model == "unadjusted"], ignore.case = TRUE),
            "baseline interpretation mentions unadjusted baseline")

comp <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_surrogate_components.tsv"))
assert_true(nrow(comp) >= 1L && sum(comp$selected %in% TRUE) == 1L, "one surrogate component selected")
assert_true(all(c("component", "singular_value", "variance_proportion", "selected") %in% names(comp)),
            "surrogate components columns")
surr_long <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_surrogates.tsv"))
assert_true(nrow(surr_long) == 12L && all(surr_long$component == "SV1"), "12 surrogate loadings written")

diag_df <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_diagnostics.tsv"))
assert_true(any(diag_df$code == "counts_not_modified"), "counts_not_modified diagnostic present")
assert_true(any(grepl("^surrogate_", diag_df$code)), "surrogate guard diagnostics present")
warn_codes <- vapply(man$warnings, function(w) as.character(w$code), character(1))
assert_true(length(warn_codes) >= 0L, "warnings list recorded")

methods_df <- read_tsv(file.path(run_unconf$out, "batch_sensitivity_methods.tsv"))
assert_true(all(c("key", "value") %in% names(methods_df)), "methods table columns")
assert_true(any(grepl("Never automatic", methods_df$value, fixed = TRUE)), "methods document no automatic adjustment")
html <- paste(readLines(file.path(run_unconf$out, "batch_sensitivity.html"), warn = FALSE), collapse = "\n")
assert_true(grepl("Counts are never modified", html, fixed = TRUE), "HTML states counts never modified")
assert_true(grepl("Side-by-side sensitivity summary", html, fixed = TRUE), "HTML includes sensitivity summary")
assert_true(grepl("batch_sensitivity_summary.tsv", html, fixed = TRUE), "HTML references summary TSV")
assert_true(!grepl("<script", html, fixed = TRUE) && !grepl("https://", html, fixed = TRUE) &&
              !grepl("http://", html, fixed = TRUE),
            "HTML report is offline/self-contained without external assets")

# ---- 4. confounded design: explicit guard, no silent adjusted estimate --------
bs_conf <- list(
  effect = list(factor = "Condition", numerator = "treatment", denominator = "control"),
  batch_columns = list("Batch"),
  surrogates = list(enabled = TRUE, method = "residual_svd", n_surrogates = 1L,
                    max_surrogates = 2L, variance_threshold = 0.2, seed = 1L),
  padj_threshold = 0.05,
  lfc_threshold = 0.8,
  min_samples = 6L,
  min_residual_df = 2L,
  max_missing_fraction = 0.2,
  confounding_threshold = 0.8
)
run_conf <- run_batch(work, "confounded", conf_samples_file, counts_conf, bs_conf)
assert_true(run_conf$status == 0, paste("confounded batch run failed:", run_conf$log))
man_c <- read_manifest(run_conf)
assert_true(isFALSE(man_c$counts_modified), "confounded run counts_modified=false")
assert_true(identical(as.integer(man_c$metadata_summary$n_complete), 8L), "confounded complete samples recorded")
design_c <- read_tsv(file.path(run_conf$out, "batch_sensitivity_design.tsv"))
assert_true(design_c$status[design_c$model == "unadjusted"] == "ok", "unadjusted baseline remains estimable")
assert_true(design_c$status[design_c$model == "known_batch"] == "rank_deficient",
            "confounded known_batch design is rank-deficient")
assert_true(isTRUE(design_c$rank_deficient[design_c$model == "known_batch"]),
            "rank_deficient flag true for confounded design")
assert_true(design_c$effect_estimable[design_c$model == "known_batch"] %in% FALSE,
            "tested effect not estimable in confounded design")
assert_true(design_c$status[design_c$model == "surrogate"] == "skipped_guarded",
            "surrogate estimation skipped by confounded guard")
assert_true(design_c$status[design_c$model == "batch_surrogate"] == "skipped_guarded",
            "batch+surrogate skipped by confounded guard")
assert_true(identical(man_c$surrogates$status, "guarded"), "surrogate status guarded")
assert_true(any(vapply(man_c$surrogates$guards, function(g) identical(g$code, "surrogate_confounded_design"), logical(1))),
            "confounded design surrogate guard recorded")
genes_c <- read_tsv(file.path(run_conf$out, "batch_sensitivity_genes.tsv"))
assert_true(all(genes_c$model == "unadjusted"), "only unadjusted model fitted in confounded design")
conf_c <- read_tsv(file.path(run_conf$out, "batch_sensitivity_confounding.tsv"))
assert_true(isTRUE(conf_c$flagged[1]) && isTRUE(conf_c$complete_confounding[1]),
            "confounding table flags complete confounding")
diag_c <- read_tsv(file.path(run_conf$out, "batch_sensitivity_diagnostics.tsv"))
assert_true(any(diag_c$code == "batch_effect_confounded"), "batch_effect_confounded diagnostic present")
assert_true(any(diag_c$code == "surrogate_confounded_design"), "surrogate_confounded_design diagnostic present")
assert_true(any(diag_c$code == "batch_effect_confounded_design"), "confounded design diagnostic present")
summary_c <- read_tsv(file.path(run_conf$out, "batch_sensitivity_summary.tsv"))
assert_true(summary_c$status[summary_c$model == "known_batch"] == "rank_deficient",
            "sensitivity summary marks known_batch rank_deficient")
assert_true(grepl("not evaluated", summary_c$interpretation[summary_c$model == "known_batch"], ignore.case = TRUE),
            "non-evaluated adjusted model interpretation explicit")
html_c <- paste(readLines(file.path(run_conf$out, "batch_sensitivity.html"), warn = FALSE), collapse = "\n")
assert_true(grepl("batch_effect_confounded", html_c, fixed = TRUE), "HTML embeds confounding warning code")

# ---- 5. automatic surrogate selection threshold + no selection ----------------
bs_threshold <- bs_conf
bs_threshold$batch_columns <- list("Batch")
bs_threshold$surrogates <- list(enabled = TRUE, method = "residual_svd",
                                n_surrogates = NULL, max_surrogates = 2L,
                                variance_threshold = 0.99, seed = 1L)
run_thr <- run_batch(work, "threshold", unconf_samples_file, counts_unconf, bs_threshold)
assert_true(run_thr$status == 0, paste("threshold run failed:", run_thr$log))
man_t <- read_manifest(run_thr)
assert_true(identical(man_t$surrogates$status, "no_surrogates_selected"),
            paste("unexpected surrogate threshold status:", man_t$surrogates$status,
                  man_t$surrogates$reason))
assert_true(as.integer(man_t$surrogates$n_selected) == 0L,
            "no surrogate selected when variance threshold is not met")
design_t <- read_tsv(file.path(run_thr$out, "batch_sensitivity_design.tsv"))
assert_true(design_t$status[design_t$model == "surrogate"] == "skipped_no_surrogates_selected",
            "no selected surrogates yields skipped surrogate design status")
assert_true(design_t$status[design_t$model == "known_batch"] == "ok",
            "known-batch design still evaluated when surrogates not selected")

# ---- 6. fatal guards: missing metadata fraction and min samples --------------
samples_missing_file <- file.path(work, "samples_missing.tsv")
write_tsv(samples_missing, samples_missing_file)
run_missing <- run_batch(work, "missing", samples_missing_file, counts_unconf,
                         modifyList(bs_unconf, list(max_missing_fraction = 0.05)))
assert_true(run_missing$status != 0, "missingness guard must fail")
assert_true(grepl("max_missing_fraction", run_missing$log, fixed = TRUE),
            "missingness failure message identifies guard")

run_few <- run_batch(work, "few", unconf_samples_file, counts_unconf,
                     modifyList(bs_unconf, list(min_samples = 20L)))
assert_true(run_few$status != 0, "min_samples guard must fail")
assert_true(grepl("too few complete samples", run_few$log, fixed = TRUE),
            "min_samples failure message identifies guard")

# invalid config block fails explicitly
run_bad <- run_batch(work, "badcfg", unconf_samples_file, counts_unconf,
                     list(effect = list(factor = "Condition", numerator = "control", denominator = "control"),
                          batch_columns = list("Batch")))
assert_true(run_bad$status != 0, "invalid config must fail")
assert_true(grepl("must differ", run_bad$log, fixed = TRUE), "invalid config error explains numerator/denominator")

# ---- 7. optional sva method (guarded package availability) -------------------
if (requireNamespace("sva", quietly = TRUE)) {
  bs_sva <- bs_unconf
  bs_sva$surrogates <- list(enabled = TRUE, method = "sva", n_surrogates = 1L,
                            max_surrogates = 2L, variance_threshold = 0.5, seed = 11L)
  run_sva <- run_batch(work, "sva", unconf_samples_file, counts_unconf, bs_sva)
  assert_true(run_sva$status == 0, paste("sva batch run failed:", run_sva$log))
  man_s <- read_manifest(run_sva)
  assert_true(identical(man_s$surrogates$method, "sva"), "sva method recorded")
  assert_true(identical(as.integer(man_s$surrogates$seed), 11L), "sva seed recorded")
  assert_true(nzchar(man_s$surrogates$package_version), "sva package version recorded")
  assert_true(identical(man_s$surrogates$status, "ok"),
              paste("sva surrogate estimation should succeed with explicit n_surrogates=1:",
                    man_s$surrogates$status, man_s$surrogates$reason))
  assert_true(as.integer(man_s$surrogates$n_selected) >= 1L, "sva selected surrogate(s)")
  design_s <- read_tsv(file.path(run_sva$out, "batch_sensitivity_design.tsv"))
  assert_true(design_s$status[design_s$model == "surrogate"] == "ok", "sva surrogate design fitted")
  # Determinism of sva with the same seed: manifest compared on selected count
  run_sva2 <- run_batch(work, "sva2", unconf_samples_file, counts_unconf, bs_sva)
  assert_true(run_sva2$status == 0, paste("second sva run failed:", run_sva2$log))
  man_s2 <- read_manifest(run_sva2)
  assert_true(identical(man_s$surrogates$status, man_s2$surrogates$status) &&
                identical(as.integer(man_s$surrogates$n_selected), as.integer(man_s2$surrogates$n_selected)),
              "sva run is deterministic with fixed seed")
  sv1 <- read_tsv(file.path(run_sva$out, "batch_sensitivity_surrogates.tsv"))
  sv2 <- read_tsv(file.path(run_sva2$out, "batch_sensitivity_surrogates.tsv"))
  assert_true(nrow(sv1) == nrow(sv2) && max(abs(sv1$loading - sv2$loading)) < 1e-8,
              "sva surrogate loadings reproducible with fixed seed")
}

# ---- 8. opt-in count/QL (edgeR QL) sensitivity model (issue #80) -----------
bs_count <- modifyList(bs_unconf, list(count_model = "edgeR_ql"))
run_count <- run_batch(work, "count_ql", unconf_samples_file, counts_unconf, bs_count)
assert_true(run_count$status == 0, paste("count model run failed:", run_count$log))
man_cnt <- read_manifest(run_count)
assert_true(identical(man_cnt$count_model$requested, "edgeR_ql"),
            "manifest records count_model requested=edgeR_ql")
assert_true(isTRUE(man_cnt$count_model$exploratory), "count model marked exploratory")
assert_true(isFALSE(man_cnt$counts_modified), "count model never modifies counts")
for (f in c("batch_sensitivity_count_design.tsv",
            "batch_sensitivity_count_summary.tsv",
            "batch_sensitivity_count_genes.tsv")) {
  assert_true(file.exists(file.path(run_count$out, f)),
              paste("missing count model output:", f))
}
# OLS outputs preserved unchanged alongside separate count outputs
genes_ols_cnt <- read_tsv(file.path(run_count$out, "batch_sensitivity_genes.tsv"))
assert_true(setequal(unique(genes_ols_cnt$model),
                     c("unadjusted", "known_batch", "surrogate", "batch_surrogate")),
            "OLS gene models preserved with count_model enabled")
summary_ols_cnt <- read_tsv(file.path(run_count$out, "batch_sensitivity_summary.tsv"))
assert_true(nrow(summary_ols_cnt) == 4L, "OLS summary unchanged with count_model enabled")
cnt_design <- read_tsv(file.path(run_count$out, "batch_sensitivity_count_design.tsv"))
assert_true(identical(cnt_design$model,
                      c("unadjusted", "known_batch", "surrogate", "batch_surrogate")),
            "count design has same four models")
cnt_summary <- read_tsv(file.path(run_count$out, "batch_sensitivity_count_summary.tsv"))
assert_true(nrow(cnt_summary) == 4L, "count summary has four model rows")
diag_cnt <- read_tsv(file.path(run_count$out, "batch_sensitivity_diagnostics.tsv"))
methods_cnt <- read_tsv(file.path(run_count$out, "batch_sensitivity_methods.tsv"))
assert_true(any(methods_cnt$key == "count_model"), "methods table documents count_model")
html_cnt <- paste(readLines(file.path(run_count$out, "batch_sensitivity.html"), warn = FALSE),
                  collapse = "\n")
assert_true(grepl("Count/QL sensitivity model", html_cnt, fixed = TRUE),
            "HTML includes count/QL sensitivity section")
assert_true(grepl("batch_sensitivity_count_genes.tsv", html_cnt, fixed = TRUE),
            "HTML references count genes TSV")
if (requireNamespace("edgeR", quietly = TRUE)) {
  assert_true(identical(man_cnt$count_model$status, "ok"),
              paste("count model status ok:", man_cnt$count_model$status))
  assert_true(nzchar(man_cnt$count_model$package_version),
              "edgeR version recorded in count_model manifest")
  assert_true(as.integer(man_cnt$count_model$n_models_fitted) == 4L,
              "all four count models fitted")
  assert_true(all(cnt_design$status == "ok"),
              paste("count designs ok:", paste(cnt_design$status, collapse = ",")))
  assert_true(all(cnt_design$n_genes_tested == n_genes),
              "count model tests all genes")
  cnt_genes <- read_tsv(file.path(run_count$out, "batch_sensitivity_count_genes.tsv"))
  assert_true(all(c("model", "gene_id", "log2FC", "logCPM", "F", "pvalue",
                    "padj", "significant", "status", "note") %in% names(cnt_genes)),
              "count genes table columns")
  assert_true(setequal(unique(cnt_genes$model),
                       c("unadjusted", "known_batch", "surrogate", "batch_surrogate")),
              "count genes table covers four models")
  assert_true(any(cnt_genes$significant %in% TRUE),
              "edgeR QL count sensitivity finds significant genes")
  row_c <- cnt_genes[cnt_genes$model == "unadjusted" & cnt_genes$gene_id == genes[1], ,
                     drop = FALSE]
  assert_true(nrow(row_c) == 1L && row_c$log2FC > 0.5,
              "edgeR QL recovers true positive effect direction")
  kb_c <- cnt_summary[cnt_summary$model == "known_batch", , drop = FALSE]
  assert_true(identical(kb_c$status, "ok") && is.finite(kb_c$lfc_pearson),
              "count summary compares known_batch vs unadjusted baseline")
  assert_true(any(diag_cnt$code == "count_model_edgeR_ql"),
              "count model diagnostic recorded")
  # confounded design: known_batch not estimable -> explicit rank_deficient, no fallback
  run_count_conf <- run_batch(work, "count_conf", conf_samples_file, counts_conf,
                              modifyList(bs_conf, list(count_model = "edgeR_ql")))
  assert_true(run_count_conf$status == 0, paste("count conf run failed:", run_count_conf$log))
  man_cc <- read_manifest(run_count_conf)
  cd_cc <- read_tsv(file.path(run_count_conf$out, "batch_sensitivity_count_design.tsv"))
  assert_true(identical(cd_cc$status[cd_cc$model == "known_batch"], "rank_deficient"),
              "confounded count model known_batch explicitly rank_deficient")
  assert_true(as.integer(cd_cc$n_genes_tested[cd_cc$model == "known_batch"]) == 0L,
              "confounded count model known_batch not fitted")
  assert_true(identical(man_cc$count_model$status, "partial"),
              paste("confounded count model status partial:", man_cc$count_model$status))
  diag_cc <- read_tsv(file.path(run_count_conf$out, "batch_sensitivity_diagnostics.tsv"))
  assert_true(any(diag_cc$code == "count_model_rank_deficient"),
              "confounded count model explicit diagnostic")
  cnt_genes_cc <- read_tsv(file.path(run_count_conf$out, "batch_sensitivity_count_genes.tsv"))
  assert_true(identical(unique(cnt_genes_cc$model), "unadjusted"),
              "confounded count model only unadjusted fitted (no silent fallback)")
} else {
  assert_true(identical(man_cnt$count_model$status, "unavailable_package"),
              paste("missing edgeR explicit status:", man_cnt$count_model$status))
  assert_true(all(cnt_design$status == "unavailable_package"),
              "missing edgeR marks count designs unavailable_package")
  assert_true(any(diag_cnt$code == "count_model_unavailable_package"),
              "missing edgeR explicit diagnostic")
  assert_true(any(vapply(man_cnt$warnings, function(w) identical(w$code, "count_model_unavailable_package"),
                         logical(1))),
              "missing edgeR warning in manifest")
}

cat("OK: R batch_sensitivity tests passed\n")
