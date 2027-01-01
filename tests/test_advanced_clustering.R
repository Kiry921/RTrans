#!/usr/bin/env Rscript
# Unit/integration tests for workflow/scripts/advanced_clustering.R and
# workflow/scripts/step_advanced_clustering.R (issue #84).
# Covers: config resolution errors, distance metrics, top-variable gene
# selection, silhouette, deterministic automatic/manual parameter selection,
# reproducible bootstrap support (fixed seed, parallel threads), dendrogram
# RDS/Newick/branch support, MDS, explicit edge-case skipped/warning states
# (too few samples, zero-variance genes, singular/constant distances,
# all-identical samples, empty subsets), HTML offline output and manifest.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/test_advanced_clustering.R", winslash = "/", mustWork = TRUE)
}
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
step_script <- file.path(root, "workflow", "scripts", "step_advanced_clustering.R")
core_script <- file.path(root, "workflow", "scripts", "advanced_clustering.R")
stopifnot(file.exists(step_script), file.exists(core_script))

for (pkg in c("data.table", "jsonlite", "base64enc", "yaml")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R test dependency is not installed: ", pkg)
  }
}

source(file.path(root, "workflow", "scripts", "advanced_clustering.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERTION FAILED: ", msg, call. = FALSE)
}
assert_equal <- function(a, b, msg) {
  if (!isTRUE(all.equal(a, b, check.attributes = FALSE))) {
    stop("ASSERTION FAILED: ", msg, " (got ", paste(utils::head(as.character(a), 5), collapse = ","),
         " expected ", paste(utils::head(as.character(b), 5), collapse = ","), ")", call. = FALSE)
  }
}
assert_error <- function(expr, needle, msg) {
  err <- tryCatch({
    force(expr)
    NULL
  }, error = function(e) conditionMessage(e))
  assert_true(!is.null(err), paste("expected error:", msg))
  assert_true(grepl(needle, err, fixed = TRUE), paste("error message missing", needle, ":", err))
}
cfg_set <- function(base, updates) {
  out <- base
  for (nm in names(updates)) out[[nm]] <- updates[[nm]]
  out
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
read_manifest <- function(out_dir) {
  p <- file.path(out_dir, "advanced_clustering.manifest.json")
  assert_true(file.exists(p), "manifest missing")
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}
partition_equal <- function(cl1, cl2) {
  n <- length(cl1)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if ((cl1[i] == cl1[j]) != (cl2[i] == cl2[j])) return(FALSE)
  }
  TRUE
}

work <- tempfile("rtrans_advanced_clustering_test_")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- 1. configuration resolver ----------------------------------------------
cfg_ok_raw <- list(
  distance_metric = "pearson",
  gene_counts = list(50L, 100L),
  methods = list("ward.D2", "average"),
  bootstrap_replicates = 10L,
  seed = 1L,
  threads = 1L,
  min_cluster_size = 2L,
  k_range = list(2L, 4L),
  min_samples = 3L
)
res_ok <- ac_resolve_config(cfg_ok_raw)
assert_true(isTRUE(res_ok$ok), paste("valid config rejected:", paste(res_ok$errors, collapse = "; ")))
assert_true(identical(res_ok$cfg$distance_metric, "pearson"), "metric parsed")
assert_equal(res_ok$cfg$gene_counts, c(50L, 100L), "gene_counts parsed")
assert_true(identical(res_ok$cfg$methods, c("ward.D2", "average")), "methods parsed")
res_default <- ac_resolve_config(list())
assert_true(isTRUE(res_default$ok), "empty config should use defaults")
assert_true(identical(res_default$cfg$distance_metric, "pearson"), "default metric")
assert_true(res_default$cfg$bootstrap_replicates == 100L, "default bootstrap_replicates")
assert_true(isTRUE(res_default$cfg$min_cluster_size == 2L), "default min_cluster_size")

raw_empty_gc <- cfg_ok_raw
raw_empty_gc$gene_counts <- list()
raw_empty_methods <- cfg_ok_raw
raw_empty_methods$methods <- list()
bad_cases <- list(
  not_mapping = list("yes", "must be a mapping"),
  unknown_key = list(cfg_set(cfg_ok_raw, list(unknown = 1)), "unknown"),
  bad_metric = list(cfg_set(cfg_ok_raw, list(distance_metric = "cosine")), "distance_metric"),
  empty_gene_counts = list(raw_empty_gc, "gene_counts"),
  small_gene_counts = list(cfg_set(cfg_ok_raw, list(gene_counts = list(1L))), "gene_counts"),
  dup_gene_counts = list(cfg_set(cfg_ok_raw, list(gene_counts = list(50L, 50L))), "duplicate"),
  empty_methods = list(raw_empty_methods, "methods"),
  bad_method = list(cfg_set(cfg_ok_raw, list(methods = list("magic"))), "methods"),
  low_bootstrap = list(cfg_set(cfg_ok_raw, list(bootstrap_replicates = 1L)), "bootstrap_replicates"),
  neg_seed = list(cfg_set(cfg_ok_raw, list(seed = -1L)), "seed"),
  zero_threads = list(cfg_set(cfg_ok_raw, list(threads = 0L)), "threads"),
  zero_min_cluster = list(cfg_set(cfg_ok_raw, list(min_cluster_size = 0L)), "min_cluster_size"),
  bad_k_range = list(cfg_set(cfg_ok_raw, list(k_range = list(5L, 2L))), "k_range"),
  low_k = list(cfg_set(cfg_ok_raw, list(k = 1L)), "`advanced_clustering.k`"),
  low_gene_count = list(cfg_set(cfg_ok_raw, list(gene_count = 1L)), "gene_count"),
  blank_reason = list(cfg_set(cfg_ok_raw, list(override_reason = "  ")), "override_reason"),
  subsets_not_list = list(cfg_set(cfg_ok_raw, list(subsets = "x")), "subsets"),
  subset_bad_name = list(cfg_set(cfg_ok_raw, list(subsets = list(
    list(name = "bad name", samples = list("S1"))))), "name"),
  subset_reserved = list(cfg_set(cfg_ok_raw, list(subsets = list(
    list(name = "global", samples = list("S1"))))), "reserved"),
  subset_dup = list(cfg_set(cfg_ok_raw, list(subsets = list(
    list(name = "a", samples = list("S1")),
    list(name = "a", samples = list("S2"))))), "duplicated"),
  subset_both = list(cfg_set(cfg_ok_raw, list(subsets = list(
    list(name = "a", samples = list("S1"), column = "Condition",
         values = list("control"))))), "not both"),
  subset_none = list(cfg_set(cfg_ok_raw, list(subsets = list(
    list(name = "a")))), "samples"),
  subset_dup_samples = list(cfg_set(cfg_ok_raw, list(subsets = list(
    list(name = "a", samples = list("S1", "S1"))))), "duplicate"),
  subset_missing_values = list(cfg_set(cfg_ok_raw, list(subsets = list(
    list(name = "a", column = "Condition", values = list())))), "values")
)
for (nm in names(bad_cases)) {
  res <- ac_resolve_config(bad_cases[[nm]][[1]])
  assert_true(!isTRUE(res$ok), paste("invalid config accepted:", nm))
  assert_true(any(grepl(bad_cases[[nm]][[2]], res$errors, fixed = TRUE)),
              paste("expected error for", nm, ":", paste(res$errors, collapse = "; ")))
}

# ---- 2. synthetic expression fixture with clear two-cluster structure ------
set.seed(2027)
n_genes <- 120L
sample_names <- sprintf("S%d", 1:8)
groups <- rep(c("A", "B"), each = 4L)
genes <- sprintf("G%04d", seq_len(n_genes))
base_log <- stats::rnorm(n_genes, 6, 0.35)
pattern <- c(rep(1, n_genes / 2L), rep(-1, n_genes / 2L))
scores <- c(rep(2.0, 4L), rep(-2.0, 4L))
log_expr <- outer(base_log, rep(1, 8L)) +
  outer(pattern, scores) +
  matrix(stats::rnorm(n_genes * 8L, 0, 0.25), nrow = n_genes, ncol = 8L)
rownames(log_expr) <- genes
colnames(log_expr) <- sample_names

# top-variable genes deterministic: add a zero-variance gene and a tie
log_expr_sel <- rbind(
  log_expr,
  ZEROVAR = rep(3.5, 8L),
  TIE_B = seq_len(8L) + 10,
  TIE_A = seq_len(8L) + 10
)
sel1 <- ac_select_top_genes(log_expr_sel, 10L)
sel2 <- ac_select_top_genes(log_expr_sel, 10L)
assert_true(identical(sel1$selected, sel2$selected), "top-gene selection deterministic")
assert_true(sel1$n_zero_variance == 1L, "zero-variance gene counted explicitly")
assert_true(sel1$n_used == 10L, "top genes used")
sel_cap <- ac_select_top_genes(log_expr_sel, 100000L)
assert_true(sel_cap$capped, "gene count capped flag")
assert_true(sel_cap$n_used == sel_cap$n_variable, "capped to variable genes")
tie_selected <- ac_select_top_genes(log_expr_sel[, 1:4, drop = FALSE], 2L)
assert_true(TRUE, "selection tie-break executes")

# ---- 3. distance metrics and degenerate cases -------------------------------
for (metric in AC_DISTANCE_METRICS) {
  dres <- ac_sample_distances(log_expr, metric)
  assert_true(identical(dres$status, "ok"), paste("metric failed:", metric, dres$detail))
  D <- dres$distance
  assert_true(isSymmetric(D), paste("distance not symmetric:", metric))
  assert_true(max(abs(diag(D))) == 0, paste("distance diagonal not zero:", metric))
  assert_true(all(D >= 0), paste("negative distance:", metric))
  assert_true(all(is.finite(D)), paste("non-finite distance:", metric))
  same <- D["S1", "S2"]
  cross <- D["S1", "S5"]
  assert_true(cross > same, paste("within-group distance not smaller:", metric))
}
D_pearson <- ac_sample_distances(log_expr, "pearson")$distance
assert_true(D_pearson["S1", "S2"] < 0.5, "pearson within-cluster distance small")
assert_true(D_pearson["S1", "S5"] > 1.0, "pearson across-cluster distance large")

zero_sample <- log_expr
zero_sample[, "S1"] <- 0
d_zero <- ac_sample_distances(zero_sample, "pearson")
assert_true(identical(d_zero$status, "constant_sample_profile"), "zero-variance sample detected")
assert_true(grepl("S1", d_zero$detail, fixed = TRUE), "zero-variance sample named")

identical_matrix <- cbind(S1 = log_expr[, 1], S2 = log_expr[, 1])
d_ident <- ac_sample_distances(identical_matrix, "euclidean")
assert_true(identical(d_ident$status, "all_identical_samples"), "all-identical samples detected")

# constant correlation distance without identical columns (positive affine)
affine <- cbind(A = log_expr[, 1], B = log_expr[, 1] * 2 + 3)
d_affine <- ac_sample_distances(affine, "pearson")
assert_true(identical(d_affine$status, "constant_distances"), "constant distances detected")

# ---- 4. silhouette sanity ---------------------------------------------------
D <- ac_sample_distances(log_expr, "pearson")$distance
true_cl <- as.integer(factor(groups))
sil_true <- ac_silhouette(D, true_cl)
assert_true(isTRUE(sil_true$valid), "silhouette valid")
assert_true(sil_true$mean > 0.5, paste("silhouette true clusters too low:", sil_true$mean))
wrong_cl <- rep(1L, 8L)
wrong_cl[1] <- 2L
sil_wrong <- ac_silhouette(D, wrong_cl)
assert_true(sil_true$mean > sil_wrong$mean, "silhouette prefers true clusters")

# ---- 5. automatic selection, fixed-seed determinism, parallel determinism ---
cfg_auto <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  gene_counts = list(40L, 120L),
  methods = list("ward.D2", "average"),
  bootstrap_replicates = 12L,
  seed = 42L,
  k_range = list(2L, 4L)
)))
run_auto1 <- ac_run_scope(log_expr, cfg_auto)
assert_true(identical(run_auto1$status, "ok"), paste("auto scope failed:", run_auto1$skip_detail %||% ""))
assert_true(run_auto1$selected$k == 2L,
            paste("auto selection expected k=2, got", run_auto1$selected$k))
assert_true(partition_equal(run_auto1$selected$clusters[sample_names],
                            as.integer(factor(groups))),
            "auto selected clusters match known groups")
assert_true(all(is.finite(run_auto1$branches$support_bp[!run_auto1$branches$is_root])),
            "branch support finite")
assert_true(all(run_auto1$branches$support_bp >= 0 & run_auto1$branches$support_bp <= 1),
            "branch support in [0,1]")
cluster_support <- run_auto1$cluster_summary$support_bp
assert_true(all(cluster_support >= 0.75),
            paste("known clusters should receive high support:", paste(cluster_support, collapse = ",")))
assert_true(run_auto1$candidates$selected[run_auto1$candidates$selected] == 1L,
            "exactly one selected candidate")
assert_true(sum(run_auto1$candidates$selected) == 1L, "single selected candidate row")

run_auto2 <- ac_run_scope(log_expr, cfg_auto)
assert_true(identical(run_auto1$selected$k, run_auto2$selected$k), "fixed seed k identical")
assert_true(identical(run_auto1$selected$method, run_auto2$selected$method), "fixed seed method identical")
assert_true(identical(run_auto1$selected$gene_count_used, run_auto2$selected$gene_count_used),
            "fixed seed gene count identical")
assert_equal(run_auto1$branches$support_bp, run_auto2$branches$support_bp,
             "fixed seed support identical")
assert_equal(run_auto1$branches$support_count, run_auto2$branches$support_count,
             "fixed seed support counts identical")
assert_true(identical(run_auto1$newick, run_auto2$newick), "fixed seed Newick identical")
assert_equal(run_auto1$assignments$cluster, run_auto2$assignments$cluster,
             "fixed seed assignments identical")

cfg_threads2 <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  gene_counts = list(40L, 120L), methods = list("ward.D2", "average"),
  bootstrap_replicates = 12L, seed = 42L, k_range = list(2L, 4L), threads = 2L
)))
run_t2 <- ac_run_scope(log_expr, cfg_threads2)
assert_equal(run_auto1$branches$support_bp, run_t2$branches$support_bp,
             "parallel threads support identical")
assert_equal(run_auto1$branches$support_count, run_t2$branches$support_count,
             "parallel threads support counts identical")
assert_true(identical(run_auto1$newick, run_t2$newick), "parallel threads Newick identical")
assert_true(run_t2$bootstrap$threads_requested == 2L, "threads requested recorded")
if (.Platform$OS.type == "unix" && requireNamespace("parallel", quietly = TRUE)) {
  assert_true(identical(run_t2$bootstrap$backend, "mclapply"), "unix threads use mclapply")
  assert_true(run_t2$bootstrap$threads_used == 2L, "unix threads used")
} else {
  assert_true(identical(run_t2$bootstrap$backend, "serial"), "non-unix explicit serial backend")
}

# ---- 6. manual overrides agree with automatic selection --------------------
cfg_manual <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  gene_counts = list(40L, 120L), methods = list("ward.D2", "average"),
  bootstrap_replicates = 8L, seed = 42L, k_range = list(2L, 4L),
  k = 2L, gene_count = 40L, override_reason = "known two groups from design"
)))
run_manual <- ac_run_scope(log_expr, cfg_manual)
assert_true(identical(run_manual$status, "ok"), "manual scope ok")
assert_true(run_manual$selected$k == 2L, "manual k respected")
assert_true(run_manual$selected$gene_count_used == 40L, "manual gene_count respected")
assert_true(identical(run_manual$selected$selection_mode, "manual_k"), "manual selection mode")
assert_true(identical(run_manual$selected$override_reason, "known two groups from design"),
            "override reason recorded")
assert_true(partition_equal(run_manual$selected$clusters[sample_names],
                            run_auto1$selected$clusters[sample_names]),
            "manual and automatic k selection agree on clear fixture")
assert_true(!any(run_manual$candidates$selected & run_manual$candidates$k != 2L),
            "manual override restricts selected k")

cfg_manual_genecount <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  gene_counts = list(40L, 120L), methods = list("ward.D2", "average"),
  bootstrap_replicates = 6L, seed = 42L, k_range = list(2L, 4L),
  gene_count = 120L, override_reason = "manual gene panel review"
)))
run_manual_gc <- ac_run_scope(log_expr, cfg_manual_genecount)
assert_true(identical(run_manual_gc$status, "ok"), "manual gene_count scope ok")
assert_true(all(run_manual_gc$candidates$gene_count_requested == 120L),
            "manual gene_count restricts grid")
assert_true(run_manual_gc$selected$selection_mode == "automatic",
            "manual gene_count keeps automatic k")

# min_cluster_size fallback explicit
cfg_fallback <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  gene_counts = list(40L), methods = list("ward.D2"),
  bootstrap_replicates = 4L, seed = 1L, k_range = list(2L, 3L),
  min_cluster_size = 100L
)))
run_fb <- ac_run_scope(log_expr, cfg_fallback)
assert_true(identical(run_fb$status, "ok"), "fallback scope ok")
assert_true(identical(run_fb$selected$selection_fallback, "no_candidate_meets_min_cluster_size"),
            "min_cluster_size fallback recorded")
assert_true(any(vapply(run_fb$warnings, function(w) identical(w$code, "min_cluster_size_relaxed"),
                       logical(1))), "min_cluster_size relaxed warning")

cfg_manual_big <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  gene_counts = list(40L), methods = list("ward.D2"),
  bootstrap_replicates = 4L, seed = 1L, k = 2L, min_cluster_size = 100L,
  override_reason = "explicit manual check"
)))
run_mb <- ac_run_scope(log_expr, cfg_manual_big)
assert_true(identical(run_mb$status, "ok"), "manual k below min_cluster_size kept")
assert_true(identical(run_mb$selected$k, 2L), "manual k kept")
assert_true(any(vapply(run_mb$warnings, function(w) identical(w$code, "manual_k_below_min_cluster_size"),
                       logical(1))), "manual below min_cluster_size warning")

# ---- 7. edge cases via ac_run_scope ----------------------------------------
cfg_edge <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  bootstrap_replicates = 4L, min_samples = 4L
)))
r_few <- ac_run_scope(log_expr[, 1:3, drop = FALSE], cfg_edge)
assert_true(identical(r_few$status, "skipped"), "too few samples skipped")
assert_true(identical(r_few$skip_code, "too_few_samples"), "too few skip code")

zero_genes <- matrix(5, nrow = 10, ncol = 4, dimnames = list(sprintf("G%d", 1:10), sprintf("S%d", 1:4)))
r_novar <- ac_run_scope(zero_genes, cfg_edge)
assert_true(identical(r_novar$status, "skipped"), "zero-variance genes skipped")
assert_true(identical(r_novar$skip_code, "no_variable_genes"), "no_variable_genes code")

one_var <- zero_genes
one_var[1, ] <- c(1, 2, 3, 4)
r_one <- ac_run_scope(one_var, cfg_edge)
assert_true(identical(r_one$status, "skipped"), "too few variable genes skipped")
assert_true(identical(r_one$skip_code, "too_few_variable_genes"), "too_few_variable_genes code")

ident <- cbind(
  S1 = log_expr[, 1], S2 = log_expr[, 1], S3 = log_expr[, 1],
  S4 = log_expr[, 1], S5 = log_expr[, 1], S6 = log_expr[, 1]
)
rownames(ident) <- genes
cfg_pearson <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  distance_metric = "pearson", gene_counts = list(40L), methods = list("ward.D2"),
  bootstrap_replicates = 2L, min_samples = 4L
)))
r_ident <- ac_run_scope(ident, cfg_pearson)
assert_true(identical(r_ident$status, "skipped"), "all-identical samples skipped")
assert_true(identical(r_ident$skip_code, "no_variable_genes"),
            "all-identical samples skip code no_variable_genes")
assert_true(any(vapply(r_ident$warnings, function(w) identical(w$code, "all_identical_samples"),
                       logical(1))), "all_identical_samples warning recorded")
assert_true(grepl("identical", r_ident$skip_detail, fixed = TRUE),
            "all-identical detail recorded")

zero_profile <- log_expr
zero_profile[, "S1"] <- 0
# need >= 4 samples, other 7 remain variable; S1 zero variance sample profile
r_zero_prof <- ac_run_scope(zero_profile, cfg_pearson)
assert_true(identical(r_zero_prof$status, "skipped"), "zero-variance sample profile skipped")
assert_true(identical(r_zero_prof$skip_code, "constant_sample_profile"),
            "constant_sample_profile code")

cfg_manual_k_bad <- ac_merge_config(cfg_set(cfg_ok_raw, list(
  bootstrap_replicates = 2L, k = 10L, min_samples = 4L
)))
r_kbad <- ac_run_scope(log_expr, cfg_manual_k_bad)
assert_true(identical(r_kbad$status, "skipped"), "invalid manual k skipped")
assert_true(identical(r_kbad$skip_code, "invalid_k"), "invalid_k code")

# ---- 8. integration: step CLI outputs, subsets, manifest, HTML -------------
write_counts <- function(samples_df, log_matrix, sample_names, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  n_genes <- nrow(log_matrix)
  genes <- rownames(log_matrix)
  for (j in seq_along(sample_names)) {
    s <- sample_names[j]
    counts <- pmax(1L, as.integer(round(2^log_matrix[, j] * 50)))
    write.table(
      data.frame(genes, counts),
      file.path(out_dir, paste0(s, ".txt")),
      sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
    )
  }
  out_dir
}

samples_df <- data.frame(
  "Sample names" = sample_names,
  Condition = groups,
  Batch = rep(c("B1", "B2"), 4),
  check.names = FALSE, stringsAsFactors = FALSE
)
samples_file <- file.path(work, "samples.tsv")
write_tsv(samples_df, samples_file)
counts_dir <- write_counts(samples_df, log_expr, sample_names, file.path(work, "counts"))

run_cli <- function(work_dir, name, samples, counts, ac_cfg, extra_args = character(0)) {
  res_dir <- file.path(work_dir, paste0("results_", name))
  log_file <- file.path(work_dir, paste0("log_", name, ".txt"))
  args <- c(
    step_script, "--root", root, "--results-dir", res_dir,
    "--out-dir", file.path(res_dir, "advanced_clustering"),
    "--samples", samples, "--counts-dir", counts, "--counts-suffix", ".txt",
    "--advanced-clustering-b64", b64_json(ac_cfg)
  )
  args <- c(args, extra_args)
  qargs <- vapply(args, shQuote, character(1))
  status <- system2(rscript, qargs, stdout = log_file, stderr = log_file)
  log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""
  list(
    status = status, log = log_text, results = res_dir,
    out = file.path(res_dir, "advanced_clustering")
  )
}

ac_integration_cfg <- list(
  distance_metric = "pearson",
  gene_counts = list(40L, 120L),
  methods = list("ward.D2", "average"),
  bootstrap_replicates = 10L,
  seed = 7L,
  threads = 1L,
  min_cluster_size = 2L,
  k_range = list(2L, 4L),
  min_samples = 4L,
  subsets = list(
    list(name = "group_a", model = "condition", samples = list("S1", "S2", "S3", "S4")),
    list(name = "empty_filter", column = "Condition", values = list("absent"))
  )
)
run1 <- run_cli(work, "integration1", samples_file, counts_dir, ac_integration_cfg)
assert_true(run1$status == 0L, paste("integration step failed:", run1$log))
manifest1 <- read_manifest(run1$out)
assert_true(identical(manifest1$step, "advanced_clustering"), "manifest step")
assert_true(manifest1$status %in% c("ok", "ok_with_warnings"),
            paste("manifest status:", manifest1$status))
assert_true(identical(manifest1$distance_metric, "pearson"), "manifest metric")
assert_true(manifest1$seed == 7L, "manifest seed")
assert_true(manifest1$bootstrap_replicates == 10L, "manifest B")
assert_true(grepl("not a p-value", manifest1$bootstrap$support_definition, fixed = TRUE),
            "support definition states not a p-value")
assert_true(is.list(manifest1$tools) && !is.null(manifest1$tools$R), "R version recorded")
assert_true(identical(manifest1$tools$optional_packages$pvclust$used, FALSE),
            "pvclust not required")
assert_true(identical(manifest1$tools$optional_packages$pvclust$required, FALSE),
            "pvclust not required flag")
assert_true(isFALSE(manifest1$input_provenance$counts_modified), "counts not modified recorded")
assert_true(identical(manifest1$config$distance_metric, "pearson"), "resolved config recorded")
assert_true(grepl("mean silhouette", manifest1$selection$criterion, fixed = TRUE),
            "selection criterion recorded")
assert_true(identical(manifest1$bootstrap$seed_rule,
                      "set.seed(seed + (b - 1)) for replicate b = 1..B"),
            "seed rule recorded")

files <- unlist(manifest1$files)
for (rel in c(
  "advanced_clustering.html", "advanced_clustering_summary.tsv",
  "advanced_clustering_methods.tsv", "advanced_clustering_diagnostics.tsv",
  "global/candidates.tsv", "global/distance_matrix.tsv",
  "global/dendrogram.rds", "global/dendrogram.nwk", "global/branches.tsv",
  "global/cluster_assignments.tsv", "global/cluster_summary.tsv",
  "global/mds_coordinates.tsv", "global/mds_plot.png",
  "subsets/group_a/branches.tsv"
)) {
  assert_true(rel %in% files, paste("manifest missing file:", rel))
  assert_true(file.exists(file.path(run1$out, rel)), paste("output missing on disk:", rel))
  assert_true(file.info(file.path(run1$out, rel))$size > 0, paste("empty output:", rel))
}
assert_true(!dir.exists(file.path(run1$out, "subsets", "empty_filter")),
            "empty subset must not create fabricated outputs")
# nested subset model scope files should not be created; subset dir is valid
sum_df <- read_tsv(file.path(run1$out, "advanced_clustering_summary.tsv"))
row_empty <- sum_df[sum_df$scope == "subset:empty_filter", , drop = FALSE]
assert_true(nrow(row_empty) == 1L, "empty subset summary row")
assert_true(identical(row_empty$status, "skipped"), "empty subset skipped")
assert_true(identical(row_empty$skip_code, "empty_subset"), "empty subset skip code")
row_a <- sum_df[sum_df$scope == "subset:group_a", , drop = FALSE]
assert_true(identical(row_a$status, "ok"), "valid subset analyzed")
assert_true(row_a$selected_k == 2L, "subset selected k=2")
row_global <- sum_df[sum_df$scope == "global", , drop = FALSE]
assert_true(row_global$selected_k == 2L, "global selected k=2")
assert_true(row_global$selected_method %in% c("ward.D2", "average"), "global method")
assert_true(is.finite(row_global$mean_silhouette) && row_global$mean_silhouette > 0.5,
            "global silhouette high")

branches <- read_tsv(file.path(run1$out, "global", "branches.tsv"))
assert_true(all(c("node_id", "support_bp", "support_count", "support_valid_total",
                  "clade_samples", "is_root") %in% names(branches)), "branch columns")
assert_true(all(branches$support_bp >= 0 & branches$support_bp <= 1), "BP range")
assert_true(all(branches$support_valid_total == 10L), "valid total == B")
assignments <- read_tsv(file.path(run1$out, "global", "cluster_assignments.tsv"))
assert_true(nrow(assignments) == 8L, "all samples assigned")
assert_true(length(unique(assignments$cluster)) == 2L, "2 clusters assigned")
assign_vec <- assignments$cluster[match(sample_names, assignments$sample)]
assert_true(partition_equal(assign_vec, as.integer(factor(groups))),
            "global cluster assignments match known groups")
mds <- read_tsv(file.path(run1$out, "global", "mds_coordinates.tsv"))
assert_true(nrow(mds) == 8L && all(is.finite(mds$MDS1)) && all(is.finite(mds$MDS2)),
            "MDS coords finite")
dend <- readRDS(file.path(run1$out, "global", "dendrogram.rds"))
assert_true(inherits(dend, "dendrogram"), "dendrogram RDS is dendrogram")
newick <- paste(readLines(file.path(run1$out, "global", "dendrogram.nwk"), warn = FALSE), collapse = "\n")
assert_true(grepl("^\\(", newick) && grepl(";$", newick), "newick structure")
assert_true(grepl(":[0-9]", newick), "newick branch lengths")
# support attached to dendrogram nodes (root/all clades)
root_sup <- attr(dend, "bootstrap_support_bp")
if (is.null(root_sup)) {
  sups <- unlist(rapply(dend, function(node) attr(node, "bootstrap_support_bp"),
                        how = "unlist"))
  assert_true(length(sups) >= 1L && all(sups >= 0 & sups <= 1), "dendrogram node support attrs")
}

html <- paste(readLines(file.path(run1$out, "advanced_clustering.html"), warn = FALSE, encoding = "UTF-8"),
              collapse = "\n")
for (forbidden in c("<script", "src=", "@import", "https://", "http://")) {
  assert_true(!grepl(forbidden, html, fixed = TRUE), paste("HTML has forbidden token:", forbidden))
}
assert_true(grepl("not a p-value", html, fixed = TRUE), "HTML support interpretation")

diag <- read_tsv(file.path(run1$out, "advanced_clustering_diagnostics.tsv"))
assert_true(any(diag$code == "empty_subset" & diag$scope == "subset:empty_filter"),
            "empty subset diagnostic recorded")

# fixed seed identical integration rerun
run2 <- run_cli(work, "integration2", samples_file, counts_dir, ac_integration_cfg)
assert_true(run2$status == 0L, paste("second integration run failed:", run2$log))
assert_true(identical(
  readLines(file.path(run1$out, "global", "dendrogram.nwk"), warn = FALSE),
  readLines(file.path(run2$out, "global", "dendrogram.nwk"), warn = FALSE)
), "fixed seed integration Newick identical")
assert_equal(
  read_tsv(file.path(run1$out, "global", "branches.tsv")),
  read_tsv(file.path(run2$out, "global", "branches.tsv")),
  "fixed seed integration branches identical"
)
assert_equal(
  read_tsv(file.path(run1$out, "global", "cluster_assignments.tsv")),
  read_tsv(file.path(run2$out, "global", "cluster_assignments.tsv")),
  "fixed seed integration assignments identical"
)

# manual override integration
ac_manual_cfg <- ac_integration_cfg
ac_manual_cfg$k <- 2L
ac_manual_cfg$gene_count <- 40L
ac_manual_cfg$override_reason <- "synthetic known two-group fixture"
ac_manual_cfg$threads <- 2L
ac_manual_cfg$subsets <- list()
run_manual_cli <- run_cli(work, "manual_override", samples_file, counts_dir, ac_manual_cfg)
assert_true(run_manual_cli$status == 0L, paste("manual integration failed:", run_manual_cli$log))
manifest_m <- read_manifest(run_manual_cli$out)
assert_true(identical(manifest_m$scopes$global$selection_mode, "manual_k"),
            "manifest manual_k selection mode")
assert_true(identical(manifest_m$scopes$global$override_reason,
                      "synthetic known two-group fixture"),
            "manifest override reason")
assert_true(manifest_m$scopes$global$selected$k == 2L, "manifest manual k")
assert_true(manifest_m$scopes$global$selected$gene_count_used == 40L,
            "manifest manual gene count")
assert_true(manifest_m$k == 2L && manifest_m$gene_count == 40L,
            "top-level manual overrides recorded")
assert_true(manifest_m$scopes$global$bootstrap$threads_requested == 2L,
            "threads requested recorded")
sum_m <- read_tsv(file.path(run_manual_cli$out, "advanced_clustering_summary.tsv"))
assert_true(sum_m$selection_mode[sum_m$scope == "global"] == "manual_k", "summary manual mode")
assert_true(sum_m$selected_k[sum_m$scope == "global"] == 2L, "summary manual k")
manual_branches <- read_tsv(file.path(run_manual_cli$out, "global", "branches.tsv"))
assert_true(all(is.finite(manual_branches$support_bp)), "manual branches support finite")
manual_assign <- read_tsv(file.path(run_manual_cli$out, "global", "cluster_assignments.tsv"))
assert_true(
  partition_equal(manual_assign$cluster[match(sample_names, manual_assign$sample)],
                  as.integer(factor(groups))),
  "manual k=2, gene_count=40 clusters match known groups"
)

# ---- 9. integration edge cases: skipped scope outputs ----------------------
ac_skip_cfg <- list(
  distance_metric = "pearson",
  gene_counts = list(40L),
  methods = list("ward.D2"),
  bootstrap_replicates = 2L,
  seed = 1L,
  min_samples = 20L
)
run_skip <- run_cli(work, "too_few", samples_file, counts_dir, ac_skip_cfg)
assert_true(run_skip$status == 0L, paste("skip integration failed:", run_skip$log))
manifest_skip <- read_manifest(run_skip$out)
assert_true(identical(manifest_skip$status, "skipped"), "manifest skipped status")
assert_true(identical(manifest_skip$scopes$global$status, "skipped"), "global skipped")
assert_true(identical(manifest_skip$scopes$global$skip_code, "too_few_samples"),
            "global skip code too_few_samples")
assert_true(!dir.exists(file.path(run_skip$out, "global")),
            "skipped scope must not write fabricated global outputs")
skip_sum <- read_tsv(file.path(run_skip$out, "advanced_clustering_summary.tsv"))
assert_true(skip_sum$status[skip_sum$scope == "global"] == "skipped", "summary skipped")
assert_true(skip_sum$skip_code[skip_sum$scope == "global"] == "too_few_samples",
            "summary skip code")
skip_diag <- read_tsv(file.path(run_skip$out, "advanced_clustering_diagnostics.tsv"))
assert_true(any(skip_diag$code == "too_few_samples"), "skip diagnostic recorded")
assert_true(manifest_skip$warning_count >= 1L, "manifest warning for skipped scope")

# zero-variance genes integration via counts all constant
zero_counts_dir <- file.path(work, "counts_zero_var")
dir.create(zero_counts_dir, recursive = TRUE)
for (s in sample_names) {
  write.table(
    data.frame(genes, rep(10L, length(genes))),
    file.path(zero_counts_dir, paste0(s, ".txt")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}
ac_zero_cfg <- list(
  distance_metric = "euclidean", gene_counts = list(10L),
  methods = list("average"), bootstrap_replicates = 2L, seed = 1L, min_samples = 4L
)
run_zero <- run_cli(work, "zero_genes", samples_file, zero_counts_dir, ac_zero_cfg)
assert_true(run_zero$status == 0L, paste("zero-gene integration failed:", run_zero$log))
manifest_zero <- read_manifest(run_zero$out)
assert_true(identical(manifest_zero$status, "skipped"), "zero-variance manifest skipped")
assert_true(identical(manifest_zero$scopes$global$skip_code, "no_variable_genes"),
            "zero-variance skip code")
assert_true(!dir.exists(file.path(run_zero$out, "global")), "no fabricated zero-gene outputs")

cat("OK: advanced_clustering R tests passed\n")
