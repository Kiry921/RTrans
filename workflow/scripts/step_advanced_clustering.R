#!/usr/bin/env Rscript
# Rule: advanced_clustering -- advanced sample clustering with bootstrap
# branch support and deterministic automatic parameter selection (issue #84).
#
# Usage:
#   Rscript workflow/scripts/step_advanced_clustering.R --root <root> \
#       [--results-dir results] [--out-dir results/advanced_clustering] \
#       [--samples config/samples.tsv] [--config config/config.yaml] \
#       [--counts-dir counts_data] [--counts-suffix .txt] \
#       [--counts-table <table.tsv|null>] [--merge-separator ,] \
#       [--fractional-policy reject] \
#       [--advanced-clustering-b64 <base64 json>] [--redaction-b64 ...]
#
# Requires an explicit `advanced_clustering:` configuration block.  Reads
# validated raw counts (count_io.R) and the sample table read-only; default QC
# and DE inference are untouched.  Writes results/advanced_clustering/ with
# distance matrices, dendrograms (RDS/Newick/branch TSV), bootstrap branch
# support (BP = cluster stability, not a p-value), cluster assignments,
# per-scope MDS coordinates/plots, candidates/selection tables, summary,
# diagnostics, methods, standalone offline HTML and manifest.  Edge cases
# (too few samples, zero-variance genes, constant/all-identical samples,
# singular distances, empty subsets) produce explicit skipped/warning states
# instead of fabricated output.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "advanced_clustering.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the advanced_clustering step")
}
if (!requireNamespace("base64enc", quietly = TRUE)) {
  stop("R package 'base64enc' is required to decode --advanced-clustering-b64")
}

# ---- configuration ----------------------------------------------------------
resolve_config_path <- function() {
  config_path <- args[["config"]]
  if (is.null(config_path) || !nzchar(as.character(config_path)[1])) {
    return(file.path(root, "config", "config.yaml"))
  }
  config_path <- as.character(config_path)[1]
  if (!grepl("^(/|[A-Za-z]:)", config_path)) config_path <- file.path(root, config_path)
  config_path
}
config_path <- resolve_config_path()
cfg_yaml <- if (file.exists(config_path)) {
  tryCatch(yaml::read_yaml(config_path), error = function(e) list())
} else list()
if (!is.list(cfg_yaml)) cfg_yaml <- list()

ac_raw <- NULL
b64_arg <- args[["advanced-clustering-b64"]]
if (!is.null(b64_arg) && nzchar(as.character(b64_arg)[1]) &&
    !(toupper(as.character(b64_arg)[1]) %in% c("NULL", "NA", "NONE"))) {
  decoded <- decode_json_b64(b64_arg)
  if (is.null(decoded)) {
    stop("--advanced-clustering-b64 could not be decoded (base64/jsonlite required)")
  }
  if (is.list(decoded) && "advanced_clustering" %in% names(decoded)) {
    ac_raw <- decoded$advanced_clustering
  } else {
    ac_raw <- decoded
  }
} else {
  if (is.null(cfg_yaml$advanced_clustering)) {
    stop("`advanced_clustering:` configuration block is required for the advanced_clustering step")
  }
  ac_raw <- cfg_yaml$advanced_clustering
}
if (is.null(ac_raw) || !is.list(ac_raw)) {
  stop("`advanced_clustering` must be a mapping")
}
cfg <- ac_merge_config(ac_raw)

arg_or_cfg <- function(name, cfg_value) {
  v <- args[[name]]
  if (is.null(v) || !length(v) || !nzchar(as.character(v)[1])) return(cfg_value)
  as.character(v)[1]
}

results_dir <- as.character(arg_or_cfg(
  "results-dir",
  if (!is.null(cfg_yaml$results_dir)) as.character(cfg_yaml$results_dir)[1] else "results"
))[1]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) {
  norm_path(results_dir)
} else {
  norm_path(root, results_dir)
}
out_dir_arg <- args[["out-dir"]]
out_dir <- if (!is.null(out_dir_arg) && nzchar(as.character(out_dir_arg)[1])) {
  p <- as.character(out_dir_arg)[1]
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  norm_path(p)
} else {
  file.path(results_abs, "advanced_clustering")
}

samples_arg <- args[["samples"]]
samples_rel <- if (!is.null(samples_arg) && nzchar(as.character(samples_arg)[1])) {
  as.character(samples_arg)[1]
} else if (!is.null(cfg_yaml$samples)) {
  as.character(cfg_yaml$samples)[1]
} else {
  "config/samples.tsv"
}
samples_path <- if (grepl("^(/|[A-Za-z]:)", samples_rel)) {
  samples_rel
} else {
  file.path(root, samples_rel)
}
if (!file.exists(samples_path)) stop("samples file not found: ", samples_path)

counts_cfg <- if (is.list(cfg_yaml$counts)) cfg_yaml$counts else list()
counts_dir <- as.character(arg_or_cfg(
  "counts-dir", if (!is.null(counts_cfg$dir)) counts_cfg$dir else "counts_data"
))[1]
counts_suffix <- as.character(arg_or_cfg(
  "counts-suffix", if (!is.null(counts_cfg$suffix)) counts_cfg$suffix else ".txt"
))[1]
counts_table_default <- "null"
if (!is.null(counts_cfg$table)) {
  ct <- counts_cfg$table
  if (length(ct) && !is.na(ct[[1]]) && nzchar(as.character(ct[[1]]))) {
    counts_table_default <- as.character(ct[[1]])
  }
}
counts_table <- as.character(arg_or_cfg("counts-table", counts_table_default))[1]
merge_sep_default <- if ("merge_samples_separator" %in% names(cfg_yaml)) {
  if (is.null(cfg_yaml$merge_samples_separator)) "none" else as.character(cfg_yaml$merge_samples_separator)[1]
} else {
  ","
}
merge_sep <- as.character(arg_or_cfg("merge-separator", merge_sep_default[1]))[1]
fractional_policy <- as.character(arg_or_cfg(
  "fractional-policy",
  if (!is.null(counts_cfg$fractional_policy)) as.character(counts_cfg$fractional_policy)[1] else "reject"
))[1]

log_msg("advanced_clustering", sprintf(
  "metric=%s gene_counts=%s methods=%s B=%d seed=%d threads=%d min_cluster_size=%d k=%s gene_count=%s subsets=%d",
  cfg$distance_metric,
  paste(cfg$gene_counts, collapse = ","),
  paste(cfg$methods, collapse = ","),
  as.integer(cfg$bootstrap_replicates), as.integer(cfg$seed),
  as.integer(cfg$threads), as.integer(cfg$min_cluster_size),
  if (is.null(cfg$k)) "auto" else as.character(cfg$k),
  if (is.null(cfg$gene_count)) "auto" else as.character(cfg$gene_count),
  length(cfg$subsets)
))

# ---- read samples table (read-only) ----------------------------------------
samples <- tryCatch(
  utils::read.delim(samples_path, sep = "\t", header = TRUE, quote = "",
                    comment.char = "", colClasses = "character",
                    check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = character(0), fileEncoding = "UTF-8"),
  error = function(e) stop("cannot read samples table ", samples_path, ": ", conditionMessage(e))
)
if (ncol(samples) >= 1L) colnames(samples)[1] <- sub("^\ufeff", "", colnames(samples)[1])
if (!("Sample names" %in% colnames(samples))) {
  stop("Sample table has no 'Sample names' column: ", samples_path)
}
sample_ids <- trimws(as.character(samples[["Sample names"]]))
if (anyNA(sample_ids) || any(!nzchar(sample_ids))) {
  stop("Sample table contains empty sample names: ", samples_path)
}
if (anyDuplicated(sample_ids)) {
  stop("Duplicate sample names in sample table: ",
       paste(unique(sample_ids[duplicated(sample_ids)]), collapse = ", "))
}
header <- colnames(samples)

# ---- validated raw counts -> log2(CPM+1) (never modified) -------------------
counts <- tryCatch(
  read_counts_validated(
    samples_keep = sample_ids, root = root, counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_sep = merge_sep, fractional_policy = fractional_policy,
    context = "advanced_clustering"
  ),
  error = function(e) stop("validated counts read failed for advanced_clustering: ", conditionMessage(e))
)
counts_validation <- attr(counts, "counts_validation")
if (is.null(counts_validation)) {
  counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L))
}
counts_validation$merge_separator <- merge_sep
counts_validation$counts_modified <- FALSE
counts_validation$n_genes <- nrow(counts)
counts_validation$n_samples <- ncol(counts)

global_extra_warnings <- list()
add_global_warning <- function(code, severity, detail, category = "input") {
  global_extra_warnings[[length(global_extra_warnings) + 1L]] <<- list(
    scope = "global", code = code, severity = severity,
    category = category, detail = detail
  )
}

lib_sizes <- colSums(counts)
valid_lib <- is.finite(lib_sizes) & lib_sizes > 0
excluded_zero_lib <- sample_ids[!valid_lib]
if (length(excluded_zero_lib)) {
  add_global_warning(
    "zero_library_size_excluded", "warning",
    sprintf(
      "sample(s) with non-positive/non-finite library size excluded explicitly from all scopes (counts untouched): %s",
      paste(excluded_zero_lib, collapse = ", ")
    )
  )
}
counts_valid <- counts[, sample_ids[valid_lib], drop = FALSE]
available_samples <- colnames(counts_valid)
if (length(available_samples)) {
  lib_valid <- colSums(counts_valid)
  expr_all <- log2(sweep(counts_valid, 2L, lib_valid, "/") * 1e6 + 1)
  storage.mode(expr_all) <- "double"
  if (any(!is.finite(expr_all))) {
    stop("non-finite log2(CPM+1) expression values computed from validated counts")
  }
} else {
  expr_all <- matrix(numeric(0), nrow = nrow(counts_valid), ncol = 0L,
                     dimnames = list(rownames(counts_valid), character(0)))
}

# ---- subset resolution ------------------------------------------------------
resolve_subset_samples <- function(sub, header, samples_df, sample_ids) {
  issues <- list()
  if (!is.null(sub$samples)) {
    requested <- as.character(sub$samples)
    unknown <- requested[!(requested %in% sample_ids)]
    if (length(unknown)) {
      issues[[length(issues) + 1L]] <- list(
        code = "unknown_samples", severity = "warning",
        detail = sprintf("subset '%s' references unknown sample(s): %s",
                         sub$name, paste(unknown, collapse = ", "))
      )
    }
    resolved <- requested[requested %in% sample_ids]
  } else {
    col <- sub$column
    if (is.null(col) || !(col %in% header)) {
      issues[[length(issues) + 1L]] <- list(
        code = "missing_column", severity = "warning",
        detail = sprintf("subset '%s' references column '%s' not found in samples table",
                         sub$name, col %||% "NA")
      )
      return(list(samples = character(0), issues = issues))
    }
    wanted <- as.character(sub$values)
    vals <- trimws(as.character(samples_df[[col]]))
    keep <- trimws(vals) %in% wanted
    resolved <- sample_ids[keep]
  }
  resolved <- unique(resolved[!is.na(resolved) & nzchar(resolved)])
  list(samples = resolved, issues = issues)
}

# ---- analyze all scopes -----------------------------------------------------
scope_specs <- list()
scope_specs[[1L]] <- list(
  scope_id = "global", scope_type = "global", subset_name = NULL,
  subset_model = NULL, description = NULL, requested = sample_ids
)
for (i in seq_along(cfg$subsets)) {
  sub <- cfg$subsets[[i]]
  scope_specs[[length(scope_specs) + 1L]] <- list(
    scope_id = sprintf("subset:%s", sub$name), scope_type = "subset",
    subset_name = sub$name, subset_model = sub$model,
    description = sub$description, subset = sub
  )
}

scope_results <- list()
for (i in seq_along(scope_specs)) {
  spec <- scope_specs[[i]]
  scope_extra_warnings <- list()
  add_scope_warning <- function(code, severity, detail, category = "scope") {
    scope_extra_warnings[[length(scope_extra_warnings) + 1L]] <<- list(
      code = code, severity = severity, category = category, detail = detail
    )
  }
  requested <- spec$requested
  unresolved_issues <- list()
  if (spec$scope_type == "subset") {
    res_sub <- resolve_subset_samples(spec$subset, header, samples, sample_ids)
    requested <- res_sub$samples
    for (issue in res_sub$issues) {
      add_scope_warning(issue$code, "warning", issue$detail, category = "subset")
    }
  }
  n_requested_raw <- length(requested)
  if (spec$scope_type == "global" && length(sample_ids) == 0L) {
    entry <- list(
      spec = spec, status = "skipped", skip_code = "too_few_samples",
      skip_detail = "samples table has no sample rows", warnings = scope_extra_warnings,
      n_samples = 0L, extra_warnings = list(), files = character(0)
    )
    scope_results[[i]] <- entry
    next
  }
  if (spec$scope_type == "subset" && n_requested_raw == 0L) {
    entry <- list(
      spec = spec, status = "skipped", skip_code = "empty_subset",
      skip_detail = sprintf("subset '%s' resolves to zero samples", spec$subset_name),
      warnings = scope_extra_warnings, n_samples = 0L,
      extra_warnings = list(), files = character(0)
    )
    scope_results[[i]] <- entry
    next
  }
  available <- requested[requested %in% available_samples]
  if (n_requested_raw > 0L && length(available) == 0L) {
    entry <- list(
      spec = spec, status = "skipped", skip_code = "too_few_samples",
      skip_detail = sprintf(
        "all %d requested sample(s) excluded/zero-library (available sample columns: %d)",
        n_requested_raw, length(available_samples)
      ),
      warnings = scope_extra_warnings, n_samples = 0L,
      extra_warnings = list(), files = character(0)
    )
    scope_results[[i]] <- entry
    next
  }
  if (spec$scope_type == "global") {
    # preserve sample-table order for the global scope
    available <- sample_ids[sample_ids %in% available]
  }
  scope_expr <- expr_all[, available, drop = FALSE]
  core <- ac_run_scope(scope_expr, cfg)
  entry <- list(
    spec = spec,
    status = core$status,
    skip_code = core$skip_code,
    skip_detail = core$skip_detail,
    n_samples = as.integer(core$n_samples),
    n_genes_input = core$n_genes_input,
    n_genes_variable = core$n_genes_variable,
    n_genes_zero_variance = core$n_genes_zero_variance,
    n_genes_nonfinite = core$n_genes_nonfinite,
    core = core,
    warnings = c(scope_extra_warnings, core$warnings %||% list()),
    files = character(0),
    extra_warnings = list()
  )
  if (identical(core$status, "ok")) {
    scope_dir_rel <- if (spec$scope_type == "global") "global" else file.path("subsets", spec$subset_name)
    scope_dir <- file.path(out_dir, scope_dir_rel)
    # write scope outputs now into out_dir? Computation succeeded; out_dir is
    # cleaned before writing only after all scopes are analyzed.  Defer file
    # writing until after clean_output_dir (store plan only).
    entry$scope_dir_rel <- scope_dir_rel
  }
  scope_results[[i]] <- entry
}

# after analysis, all scopes computed successfully; now prepare final warnings
# for skipped scopes and write outputs (clean previous stale files first).
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write_tsv_file <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("data.table", quietly = TRUE)) {
    data.table::fwrite(df, path, sep = "\t", na = "NA", quote = "auto")
  } else {
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
                       col.names = TRUE, na = "NA")
  }
  path
}

written_files <- character(0)
add_written <- function(rel) {
  written_files <<- unique(c(written_files, rel))
}

for (i in seq_along(scope_results)) {
  entry <- scope_results[[i]]
  spec <- entry$spec
  if (!identical(entry$status, "ok")) {
    entry$warnings <- c(entry$warnings, list(list(
      code = entry$skip_code, severity = "warning", category = "scope",
      detail = sprintf("scope '%s' skipped: %s", spec$scope_id, entry$skip_detail)
    )))
    scope_results[[i]] <- entry
    next
  }
  core <- entry$core
  scope_dir_rel <- entry$scope_dir_rel
  scope_dir <- file.path(out_dir, scope_dir_rel)
  dir.create(scope_dir, recursive = TRUE, showWarnings = FALSE)
  scope_written <- character(0)
  write_scope <- function(df, name) {
    rel <- file.path(scope_dir_rel, name)
    write_tsv_file(df, file.path(out_dir, rel))
    add_written(rel)
    scope_written <<- c(scope_written, name)
  }
  cand_df <- cbind(scope = spec$scope_id, core$candidates)
  cand_df$selected <- as.logical(core$candidates$selected)
  write_scope(cand_df, "candidates.tsv")
  D <- core$selected$distance
  dist_df <- data.frame(sample = rownames(D), D, check.names = FALSE, stringsAsFactors = FALSE)
  write_scope(dist_df, "distance_matrix.tsv")
  rds_rel <- file.path(scope_dir_rel, "dendrogram.rds")
  saveRDS(core$dendrogram, file.path(out_dir, rds_rel))
  add_written(rds_rel)
  scope_written <- c(scope_written, "dendrogram.rds")
  nwk_rel <- file.path(scope_dir_rel, "dendrogram.nwk")
  nwk_path <- file.path(out_dir, nwk_rel)
  writeLines(core$newick, nwk_path, useBytes = TRUE)
  add_written(nwk_rel)
  scope_written <- c(scope_written, "dendrogram.nwk")
  write_scope(core$branches, "branches.tsv")
  write_scope(core$assignments, "cluster_assignments.tsv")
  write_scope(core$cluster_summary, "cluster_summary.tsv")
  scope_extra <- list()
  if (isTRUE(core$mds$ok)) {
    write_scope(core$mds$coords, "mds_coordinates.tsv")
    plot_path <- file.path(scope_dir, "mds_plot.png")
    plot_title <- sprintf("Advanced clustering MDS (%s; method=%s, k=%d)",
                          spec$scope_id, core$selected$method, as.integer(core$selected$k))
    plot_ok <- ac_write_mds_plot(core$mds$coords, plot_path, plot_title)
    if (isTRUE(plot_ok)) {
      plot_rel <- file.path(scope_dir_rel, "mds_plot.png")
      add_written(plot_rel)
      scope_written <- c(scope_written, "mds_plot.png")
    } else {
      scope_extra[[length(scope_extra) + 1L]] <- list(
        code = "mds_plot_failed", severity = "warning", category = "mds",
        detail = "MDS plot PNG device failed; MDS coordinates TSV remains available and no image was fabricated"
      )
    }
  } else if (!is.null(core$mds$warnings)) {
    scope_extra <- c(scope_extra, core$mds$warnings)
  }
  entry$scope_written <- scope_written
  entry$extra_warnings <- scope_extra
  entry$warnings <- c(entry$warnings, scope_extra)
  scope_results[[i]] <- entry
}

# ---- build summary, diagnostics, methods -----------------------------------
summary_rows <- list()
diag_rows <- list()
manifest_scopes <- list()
warnings_list <- list()
add_diag <- function(scope, scope_type, code, severity, category, detail) {
  diag_rows[[length(diag_rows) + 1L]] <<- data.frame(
    scope = as.character(scope), scope_type = as.character(scope_type),
    code = as.character(code), severity = as.character(severity),
    category = as.character(category), detail = as.character(detail),
    stringsAsFactors = FALSE
  )
  if (severity %in% c("warning", "error")) {
    warnings_list[[length(warnings_list) + 1L]] <<- list(
      code = as.character(code), severity = as.character(severity),
      message = as.character(detail), category = as.character(category),
      scope = as.character(scope)
    )
  }
}
for (w in global_extra_warnings) {
  add_diag(w$scope, "global", w$code, w$severity, w$category, w$detail)
}

subset_manifest_entries <- list()
for (entry in scope_results) {
  spec <- entry$spec
  core <- entry$core
  entry_warnings <- entry$warnings %||% list()
  for (w in entry_warnings) {
    add_diag(spec$scope_id, spec$scope_type, w$code %||% "warning",
             w$severity %||% "warning", w$category %||% "scope",
             w$detail %||% "")
  }
  sel <- if (identical(entry$status, "ok")) core$selected else NULL
  boot <- if (identical(entry$status, "ok")) core$bootstrap else NULL
  files_names <- entry$scope_written %||% character(0)
  files_rel <- if (length(files_names) && identical(entry$status, "ok")) {
    as.list(file.path(entry$scope_dir_rel, files_names))
  } else list()
  summary_rows[[length(summary_rows) + 1L]] <- data.frame(
    scope = spec$scope_id,
    scope_type = spec$scope_type,
    subset_name = spec$subset_name %||% NA_character_,
    subset_model = spec$subset_model %||% NA_character_,
    description = spec$description %||% NA_character_,
    status = entry$status,
    skip_code = entry$skip_code %||% NA_character_,
    skip_detail = entry$skip_detail %||% NA_character_,
    n_samples = as.integer(entry$n_samples %||% NA_integer_),
    n_genes_input = as.integer(entry$n_genes_input %||% NA_integer_),
    n_genes_variable = as.integer(entry$n_genes_variable %||% NA_integer_),
    n_genes_zero_variance = as.integer(entry$n_genes_zero_variance %||% NA_integer_),
    distance_metric = cfg$distance_metric,
    selection_mode = if (is.null(sel)) NA_character_ else sel$selection_mode,
    override_reason = if (is.null(sel)) NA_character_ else (sel$override_reason %||% NA_character_),
    selected_gene_count_requested = if (is.null(sel)) NA_integer_ else as.integer(sel$gene_count_requested),
    selected_gene_count_used = if (is.null(sel)) NA_integer_ else as.integer(sel$gene_count_used),
    selected_method = if (is.null(sel)) NA_character_ else sel$method,
    selected_k = if (is.null(sel)) NA_integer_ else as.integer(sel$k),
    mean_silhouette = if (is.null(sel)) NA_real_ else as.numeric(sel$mean_silhouette),
    min_cluster_size_observed = if (is.null(sel)) NA_integer_ else as.integer(sel$min_cluster_size_observed),
    selection_fallback = if (is.null(sel)) NA_character_ else (sel$selection_fallback %||% NA_character_),
    bootstrap_replicates_requested = as.integer(cfg$bootstrap_replicates),
    bootstrap_replicates_valid = if (is.null(boot)) NA_integer_ else as.integer(boot$n_valid),
    bootstrap_replicates_invalid = if (is.null(boot)) NA_integer_ else as.integer(boot$n_invalid),
    min_branch_support_bp = if (is.null(core) || is.null(core$summary_stats)) NA_real_ else as.numeric(core$summary_stats$min_branch_support_bp),
    median_branch_support_bp = if (is.null(core) || is.null(core$summary_stats)) NA_real_ else as.numeric(core$summary_stats$median_branch_support_bp),
    n_clusters = if (is.null(sel)) NA_integer_ else as.integer(sel$n_clusters_observed),
    warnings_count = length(entry_warnings),
    stringsAsFactors = FALSE
  )
  scope_entry <- list(
    scope_id = spec$scope_id,
    scope_type = spec$scope_type,
    subset_name = spec$subset_name,
    subset_model = spec$subset_model,
    description = spec$description,
    status = entry$status,
    skip_code = entry$skip_code,
    skip_detail = entry$skip_detail,
    n_samples = as.integer(entry$n_samples %||% NA_integer_),
    n_genes_input = as.integer(entry$n_genes_input %||% NA_integer_),
    n_genes_variable = as.integer(entry$n_genes_variable %||% NA_integer_),
    n_genes_zero_variance = as.integer(entry$n_genes_zero_variance %||% NA_integer_),
    n_genes_nonfinite = as.integer(entry$n_genes_nonfinite %||% NA_integer_),
    selection_mode = if (is.null(sel)) NULL else sel$selection_mode,
    override_reason = if (is.null(sel)) NULL else sel$override_reason,
    manual_k = if (is.null(sel)) NULL else isTRUE(sel$manual_k),
    manual_gene_count = if (is.null(sel)) NULL else isTRUE(sel$manual_gene_count),
    selection_fallback = if (is.null(sel)) NULL else sel$selection_fallback,
    selected = if (is.null(sel)) NULL else list(
      distance_metric = sel$distance_metric,
      gene_count_requested = as.integer(sel$gene_count_requested),
      gene_count_used = as.integer(sel$gene_count_used),
      method = sel$method,
      k = as.integer(sel$k),
      mean_silhouette = if (is.finite(sel$mean_silhouette)) as.numeric(sel$mean_silhouette) else NULL,
      min_cluster_size_observed = as.integer(sel$min_cluster_size_observed),
      n_clusters_observed = as.integer(sel$n_clusters_observed),
      k_clamped_explicit = FALSE,
      selection_criterion = AC_SELECTION_CRITERION,
      tie_break = sel$tie_break,
      selected_genes = list(first = utils::head(sel$genes, 10L),
                            last = utils::tail(sel$genes, 10L),
                            n_genes_used = as.integer(length(sel$genes)))
    ),
    selected_gene_count_used = if (is.null(sel)) NULL else as.integer(sel$gene_count_used),
    selected_method = if (is.null(sel)) NULL else sel$method,
    selected_k = if (is.null(sel)) NULL else as.integer(sel$k),
    mean_silhouette = if (is.null(sel) || !is.finite(sel$mean_silhouette)) NULL else as.numeric(sel$mean_silhouette),
    selection_tie_rule = selected_tie_rule(),
    bootstrap = if (is.null(boot)) NULL else list(
      method = "nonparametric bootstrap over selected genes (BP/pvclust-style clade frequency)",
      support_definition = AC_SUPPORT_DEFINITION,
      status = boot$support_status,
      replicates_requested = as.integer(boot$n_requested),
      replicates_valid = as.integer(boot$n_valid),
      replicates_invalid = as.integer(boot$n_invalid),
      invalid_replicate_reasons = boot$invalid_reasons,
      invalid_replicate_policy = "invalid replicates excluded from the support denominator and counted explicitly; support is NA if zero valid replicates",
      seed = as.integer(boot$seed),
      seed_rule = boot$seed_rule,
      replicate_seed_first = as.integer(boot$replicate_seeds$first),
      replicate_seed_last = as.integer(boot$replicate_seeds$last),
      threads_requested = as.integer(boot$threads_requested),
      threads_used = as.integer(boot$threads_used),
      parallel_backend = boot$backend,
      ordering_policy = "replicates computed with fixed per-replicate seeds and aggregated in replicate index order (deterministic across thread counts)"
    ),
    mds = if (identical(entry$status, "ok")) list(
      ok = isTRUE(core$mds$ok),
      method = "classical MDS (stats::cmdscale, 2 dimensions on the selected distance matrix)",
      negative_eigenvalues = if (is.null(core$mds$negative_eigenvalues) || is.na(core$mds$negative_eigenvalues)) NULL else as.integer(core$mds$negative_eigenvalues),
      output = if (isTRUE(core$mds$ok)) "mds_coordinates.tsv + mds_plot.png (when plot device succeeded)" else "not produced (explicit warning)"
    ) else NULL,
    files = files_rel,
    warnings = lapply(entry_warnings, function(w) list(
      code = w$code %||% "warning", severity = w$severity %||% "warning",
      category = w$category %||% "scope", message = w$detail %||% ""
    ))
  )
  if (spec$scope_type == "global") {
    manifest_scopes$global <- scope_entry
  } else {
    subset_manifest_entries[[length(subset_manifest_entries) + 1L]] <- scope_entry
  }
}
summary_df <- if (length(summary_rows)) do.call(rbind, summary_rows) else data.frame()
diagnostics_df <- if (length(diag_rows)) do.call(rbind, diag_rows) else data.frame(
  scope = character(), scope_type = character(), code = character(),
  severity = character(), category = character(), detail = character(),
  stringsAsFactors = FALSE
)

n_ok <- sum(vapply(scope_results, function(e) identical(e$status, "ok"), logical(1)))
analysis_status <- if (n_ok == 0L) "skipped" else if (length(warnings_list)) "ok_with_warnings" else "ok"

methods_df <- data.frame(
  key = c(
    "status", "expression_scale", "gene_selection", "distance_metrics",
    "clustering", "selection_criterion", "manual_overrides", "bootstrap_support",
    "bootstrap_definition", "bootstrap_determinism", "subsets", "edge_cases",
    "dependencies", "optional_packages", "cost", "input_policy",
    "support_interpretation", "limitations", "params"
  ),
  value = c(
    "opt-in step (issue #84); default QC/DE inference and inputs are unchanged",
    "log2(CPM + 1) from validated raw counts (count_io.R; identical fractional/merge rules); counts and sample table are never modified",
    paste(
      "Top-variable genes across scope samples ordered by sample variance",
      "(descending) with gene_id as deterministic tie-break; zero-variance and",
      "non-finite-variance genes excluded explicitly; requested gene counts",
      "above the variable gene count are capped explicitly and recorded."
    ),
    paste(
      "Supported metrics:", paste(AC_DISTANCE_METRICS, collapse = ", "),
      "(pearson = 1 - Pearson correlation, spearman = 1 - Spearman correlation;",
      "others via stats::dist). Zero-variance sample profiles make correlation",
      "distance undefined and are reported explicitly."
    ),
    paste(
      "Hierarchical clustering via stats::hclust methods:",
      paste(AC_METHODS, collapse = ", "),
      "(configured methods order is preserved as a tie-break)."
    ),
    AC_SELECTION_CRITERION,
    paste(
      "Manual k and/or gene_count restrict the grid to the requested value(s)",
      "and are recorded with selection_mode + override_reason; a validation",
      "warning is emitted when override_reason is omitted. Manual k is kept",
      "even if min_cluster_size is violated (explicit warning)."
    ),
    paste(
      "Bootstrap replicates resample the selected genes with replacement",
      "(nonparametric bootstrap over features), recompute the same distance",
      "metric and clustering method, and count how often each original clade",
      "appears in the bootstrap dendrogram (BP = support_count / valid_replicates)."
    ),
    AC_SUPPORT_DEFINITION,
    paste(
      "Replicate b uses set.seed(seed + (b - 1)) before resampling; results are",
      "aggregated in replicate index order. On Unix with threads > 1,",
      "parallel::mclapply is used with the same fixed per-replicate seeds; on",
      "Windows/unsupported platforms execution is serial and explicitly recorded.",
      "Outputs are identical across seed-fixed reruns and thread counts."
    ),
    paste(
      "Optional explicit subsets (samples IDs or column + values filter) are",
      "analyzed in addition to the all-samples global scope; each subset may",
      "record a configured model slug. Empty subsets, unknown sample IDs and",
      "missing columns are reported explicitly."
    ),
    paste(
      "Too few samples, zero-variance genes, constant/all-identical samples,",
      "singular/non-finite distances, degenerate MDS and empty subsets produce",
      "explicit skipped/warning states in the summary/diagnostics/manifest;",
      "no dendrogram/cluster/MDS output is fabricated for skipped scopes.",
      "When no automatic candidate satisfies min_cluster_size, the fallback to",
      "the best silhouette candidate is explicit (selection_fallback + warning)."
    ),
    "base R (stats, grDevices, parallel) + jsonlite/base64enc/data.table/yaml for CLI/IO; no new dependencies added",
    paste(
      "Optional packages are NOT used and not required (no silent fallback):",
      "pvclust, dendextend, ggplot2 availability is recorded in the manifest."
    ),
    AC_COST_NOTE,
    AC_ADJUSTMENT_POLICY,
    "Bootstrap support (BP) measures cluster/branch stability (reproducibility under gene resampling), not a p-value or statistical significance test",
    paste(
      "Exploratory clustering only: distance metrics and gene selection are",
      "configuration-dependent, bootstrap resampling over genes is not a",
      "subsampling significance test, no AU/multiscale p-values are computed,",
      "and no biological interpretation is inferred automatically."
    ),
    sprintf(
      paste(
        "distance_metric=%s; gene_counts=%s; methods=%s; bootstrap_replicates=%d;",
        "seed=%d; threads=%d; min_cluster_size=%d; k_range=[%d,%d]; k=%s;",
        "gene_count=%s; override_reason=%s; min_samples=%d; subsets=%d"
      ),
      cfg$distance_metric,
      paste(cfg$gene_counts, collapse = ","),
      paste(cfg$methods, collapse = ","),
      as.integer(cfg$bootstrap_replicates), as.integer(cfg$seed),
      as.integer(cfg$threads), as.integer(cfg$min_cluster_size),
      as.integer(cfg$k_range[1L]), as.integer(cfg$k_range[2L]),
      if (is.null(cfg$k)) "auto" else as.character(cfg$k),
      if (is.null(cfg$gene_count)) "auto" else as.character(cfg$gene_count),
      cfg$override_reason %||% "null",
      as.integer(cfg$min_samples), length(cfg$subsets)
    )
  ),
  stringsAsFactors = FALSE
)

# ---- write top-level tables and HTML ---------------------------------------
summary_rel <- "advanced_clustering_summary.tsv"
methods_rel <- "advanced_clustering_methods.tsv"
diagnostics_rel <- "advanced_clustering_diagnostics.tsv"
write_tsv_file(summary_df, file.path(out_dir, summary_rel))
write_tsv_file(methods_df, file.path(out_dir, methods_rel))
write_tsv_file(diagnostics_df, file.path(out_dir, diagnostics_rel))
add_written(summary_rel)
add_written(methods_rel)
add_written(diagnostics_rel)

scope_previews <- lapply(scope_results, function(entry) {
  spec <- entry$spec
  if (!identical(entry$status, "ok")) {
    return(list(
      scope_id = spec$scope_id, status = entry$status,
      skip_code = entry$skip_code, skip_detail = entry$skip_detail
    ))
  }
  core <- entry$core
  list(
    scope_id = spec$scope_id,
    status = entry$status,
    distance_metric = core$selected$distance_metric,
    gene_count_used = core$selected$gene_count_used,
    gene_count_requested = core$selected$gene_count_requested,
    method = core$selected$method,
    k = core$selected$k,
    mean_silhouette = core$selected$mean_silhouette,
    selection_mode = core$selected$selection_mode,
    selection_fallback = core$selected$selection_fallback,
    branches = core$branches,
    assignments = core$assignments,
    mds_coords = if (isTRUE(core$mds$ok)) core$mds$coords else NULL
  )
})
html <- ac_render_html(
  cfg, summary_df, methods_df, diagnostics_df,
  scope_previews = scope_previews, status = analysis_status,
  warnings_list = warnings_list
)
if (exists("rtrans_redaction_html", mode = "function")) {
  html <- rtrans_redaction_html(redaction_ctx, html)
}
html_rel <- "advanced_clustering.html"
writeLines(html, file.path(out_dir, html_rel), useBytes = TRUE)
add_written(html_rel)

# ---- manifest ---------------------------------------------------------------
pkg_version_or_na <- function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
}
optional_pkg_info <- function(p) {
  available <- requireNamespace(p, quietly = TRUE)
  list(
    required = FALSE, used = FALSE, available = available,
    version = if (available) as.character(utils::packageVersion(p)) else NULL,
    note = "not required; base R implementation used (no silent fallback)"
  )
}
scope_manifest_list <- list()
if (!is.null(manifest_scopes$global)) scope_manifest_list[["global"]] <- manifest_scopes$global
if (length(subset_manifest_entries)) {
  names(subset_manifest_entries) <- vapply(subset_manifest_entries, function(x) x$subset_name, character(1))
  scope_manifest_list[["subsets"]] <- subset_manifest_entries
} else {
  scope_manifest_list[["subsets"]] <- list()
}

manifest_extra <- list(
  status = analysis_status,
  config = cfg,
  distance_metric = cfg$distance_metric,
  gene_counts = as.list(cfg$gene_counts),
  methods = as.list(cfg$methods),
  bootstrap_replicates = as.integer(cfg$bootstrap_replicates),
  seed = as.integer(cfg$seed),
  threads = as.integer(cfg$threads),
  min_cluster_size = as.integer(cfg$min_cluster_size),
  k_range = as.list(as.integer(cfg$k_range)),
  k = if (is.null(cfg$k)) NULL else as.integer(cfg$k),
  gene_count = if (is.null(cfg$gene_count)) NULL else as.integer(cfg$gene_count),
  override_reason = cfg$override_reason,
  min_samples = as.integer(cfg$min_samples),
  selection = list(
    criterion = AC_SELECTION_CRITERION,
    tie_rule = selected_tie_rule(),
    manual_override = list(
      k = if (is.null(cfg$k)) NULL else as.integer(cfg$k),
      gene_count = if (is.null(cfg$gene_count)) NULL else as.integer(cfg$gene_count),
      reason = cfg$override_reason,
      recorded = !is.null(cfg$k) || !is.null(cfg$gene_count)
    )
  ),
  bootstrap = list(
    method = "nonparametric bootstrap over selected genes with replacement (BP/pvclust-style clade frequency)",
    support_definition = AC_SUPPORT_DEFINITION,
    seed = as.integer(cfg$seed),
    seed_rule = "set.seed(seed + (b - 1)) for replicate b = 1..B",
    replicates = as.integer(cfg$bootstrap_replicates),
    replicate_seed_first = as.integer(cfg$seed),
    replicate_seed_last = as.integer(cfg$seed + cfg$bootstrap_replicates - 1L),
    threads_requested = as.integer(cfg$threads),
    parallel_backend = if (cfg$threads > 1L && .Platform$OS.type == "unix") "mclapply (when available)" else "serial",
    ordering_policy = "fixed per-replicate seeds; aggregation in replicate index order; deterministic across thread counts",
    invalid_replicate_policy = "invalid replicates excluded from support denominator and counted explicitly; support NA if zero valid replicates"
  ),
  scopes = scope_manifest_list,
  scope_summary = lapply(seq_len(nrow(summary_df)), function(i) as.list(summary_df[i, , drop = FALSE])),
  diagnostics = list(
    file = diagnostics_rel,
    n_rows = nrow(diagnostics_df),
    warnings = warnings_list
  ),
  warnings = warnings_list,
  warning_count = length(warnings_list),
  summary_file = summary_rel,
  methods_file = methods_rel,
  diagnostics_file = diagnostics_rel,
  html_file = html_rel,
  files_policy = "counts, expression and samples table are never modified; skipped scopes produce explicit states instead of fabricated outputs",
  input_provenance = list(
    samples = basename(samples_path),
    samples_path = samples_rel,
    counts_dir = counts_dir,
    counts_suffix = counts_suffix,
    counts_table = if (tolower(counts_table) %in% c("null", "none", "na")) NULL else counts_table,
    merge_separator = merge_sep,
    fractional_policy = fractional_policy,
    expression_scale = "log2(CPM + 1) from validated raw counts",
    counts_validation = counts_validation,
    counts_modified = FALSE,
    samples_excluded_zero_library = as.list(excluded_zero_lib),
    gene_identifier_source = "validated raw counts table/row names (same identifiers as count_io.R)"
  ),
  tools = list(
    R = R.version.string,
    platform = R.version$platform,
    packages = list(
      stats = pkg_version_or_na("stats"),
      grDevices = pkg_version_or_na("grDevices"),
      parallel = pkg_version_or_na("parallel"),
      jsonlite = pkg_version_or_na("jsonlite"),
      data.table = pkg_version_or_na("data.table"),
      base64enc = pkg_version_or_na("base64enc"),
      yaml = pkg_version_or_na("yaml")
    ),
    optional_packages = list(
      pvclust = optional_pkg_info("pvclust"),
      dendextend = optional_pkg_info("dendextend"),
      ggplot2 = optional_pkg_info("ggplot2")
    ),
    dependencies_note = "base R bootstrap/dendrogram/MDS implementation; no pvclust/dendextend/ggplot2 dependency, no silent fallback"
  ),
  redaction = if (exists("rtrans_redaction_metadata", mode = "function")) {
    rtrans_redaction_metadata(redaction_ctx)
  } else NULL
)

manifest_path <- file.path(out_dir, "advanced_clustering.manifest.json")
write_manifest(
  manifest_path, step = "advanced_clustering", model = NULL,
  files = written_files, extra = manifest_extra
)

log_msg("advanced_clustering", sprintf(
  "Done: status=%s scopes_ok=%d/%d warnings=%d files=%d out=%s",
  analysis_status, n_ok, length(scope_results), length(warnings_list),
  length(written_files), out_dir
))
log_msg("advanced_clustering", sprintf(
  "Manifest: %s | HTML: %s",
  manifest_path, file.path(out_dir, html_rel)
))
