#!/usr/bin/env Rscript
# Rule: cross_model -- study-wide cross-model comparison step.
#
# Usage:
#   Rscript workflow/scripts/step_cross_model.R --root <root> \
#       [--results-dir results] [--out-dir <dir>] [--config config/config.yaml] \
#       [--species human] [--organism-profile-b64 <json>] \
#       [--models-b64 <base64 json>] [--cross-model-b64 <base64 json>]
#
# Reads only the active per-model modern/modern_de.manifest.json files for the
# configured models and writes in results/cross_model/:
#   model_summary.tsv, gene_effect_long.tsv,
#   gene_effect_matrix_inferential.tsv, gene_effect_matrix_descriptive.tsv,
#   geneset_nes_matrix.tsv, geneset_padj_matrix.tsv,
#   significant_genes.tsv, intersection_summary.tsv, pairwise_overlap.tsv,
#   similarity_{inferential,descriptive}.tsv,
#   similarity_matrix_{inferential,descriptive}.tsv,
#   cluster_models_{inferential,descriptive}.tsv, cluster_genes_inferential.tsv,
#   warnings.tsv, plots/*.png, cross_model.html,
#   cross_model.manifest.json (files + file_sizes + explicit statuses).
# Every available model also gets comparability fields and a deterministic
# comparability fingerprint (design formula/coefficients, covariates,
# sample-set membership hash, tested-gene universe hash; issue #39). Pairwise
# mismatches in those components are flagged in similarity/pairwise tables and
# warned about (warn-and-retain policy; no pairs silently dropped).

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "cross_model.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package jsonlite is required for cross_model")
}

config_path <- args[["config"]]
if (is.null(config_path) || !nzchar(as.character(config_path))) {
  config_path <- file.path(root, "config", "config.yaml")
} else if (!grepl("^(/|[A-Za-z]:)", as.character(config_path))) {
  config_path <- file.path(root, as.character(config_path))
}
cfg_yaml <- if (file.exists(config_path)) {
  tryCatch(yaml::read_yaml(config_path), error = function(e) list())
} else list()
if (!is.list(cfg_yaml)) cfg_yaml <- list()

results_dir <- args[["results-dir"]]
if (is.null(results_dir) || !nzchar(as.character(results_dir))) {
  results_dir <- if (!is.null(cfg_yaml$results_dir)) as.character(cfg_yaml$results_dir)[1] else "results"
}
results_dir <- as.character(results_dir)[1]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) {
  norm_path(results_dir)
} else {
  norm_path(root, results_dir)
}

out_dir_arg <- args[["out-dir"]]
out_dir <- if (!is.null(out_dir_arg) && nzchar(as.character(out_dir_arg))) {
  p <- as.character(out_dir_arg)[1]
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  norm_path(p)
} else {
  file.path(results_abs, "cross_model")
}

species <- args[["species"]]
if (is.null(species) || !nzchar(as.character(species))) {
  species <- if (!is.null(cfg_yaml$species)) as.character(cfg_yaml$species)[1] else ""
}
org <- tryCatch(organism_from_cli(args, root, if (nzchar(species)) species else NULL),
                error = function(e) list(code = NULL))
expected_org <- if (!is.null(org$code) && nzchar(as.character(org$code))) {
  tolower(as.character(org$code))
} else NULL

models <- decode_json_b64(args[["models-b64"]])
if (is.null(models)) models <- cfg_yaml$models
if (is.null(models)) models <- list()
if (!is.list(models)) models <- as.list(models)

cm_cfg_raw <- decode_json_b64(args[["cross-model-b64"]])
if (is.null(cm_cfg_raw)) cm_cfg_raw <- cfg_yaml$cross_model
cfg <- tryCatch(cm_merge_config(cm_cfg_raw),
                error = function(e) stop("invalid `cross_model` configuration: ", conditionMessage(e)))

log_msg("cross_model", sprintf(
  "Cross-model analysis: %d configured model(s), organism=%s; results=%s; out=%s",
  length(models), if (is.null(expected_org)) "?" else expected_org, results_abs, out_dir))

removed <- clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
if (length(removed)) {
  log_msg("cross_model", sprintf("Removed %d stale output entries from %s", length(removed), out_dir))
}

produced <- character()
register_out <- function(rel) {
  produced <<- unique(c(produced, rel))
  rel
}
write_tsv_out <- function(df, rel) {
  p <- file.path(out_dir, rel)
  utils::write.table(df, p, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA")
  register_out(rel)
  p
}
write_plot_out <- function(rel, ok) {
  if (isTRUE(ok) && file.exists(file.path(out_dir, rel))) {
    register_out(rel)
    TRUE
  } else {
    FALSE
  }
}

warn_rows <- list()
add_warning <- function(code, severity, target, message) {
  warn_rows[[length(warn_rows) + 1L]] <<- data.frame(
    warning_code = code, severity = severity, target = target,
    message = message, stringsAsFactors = FALSE)
}

# ---- analyse each configured model -----------------------------------------
analyzed <- list()
for (entry in models) {
  res <- tryCatch(
    cm_analyze_model(entry, results_abs, expected_org),
    error = function(e) {
      name <- if (is.list(entry) && !is.null(entry$name)) as.character(entry$name)[1] else
        if (is.character(entry)) as.character(entry)[1] else "?"
      slug <- if (is.list(entry) && !is.null(entry$slug)) as.character(entry$slug)[1] else name
      s <- cm_empty_summary(name, slug)
      s$manifest_status <- "error"
      s$reason <- conditionMessage(e)
      s$comparability_status <- paste0("excluded: ", conditionMessage(e))
      s$significance_status <- "excluded"
      s$geneset_status <- "not available (model unavailable)"
      s$fingerprint_algorithm <- cm_hash_default_algorithm()
      s$design_status <- "not available (analysis error)"
      s$sample_set_status <- "not available (analysis error)"
      s$gene_universe_status <- "not available (analysis error)"
      s$fingerprint_status <- "not available (analysis error)"
      list(summary = s, de = NULL, geneset = NULL,
           warnings = data.frame(
             warning_code = "analysis_error", severity = "warning", target = slug,
             message = sprintf("model '%s' analysis failed: %s", name, conditionMessage(e)),
             stringsAsFactors = FALSE),
           model_name = name, slug = slug)
    })
  if (!is.null(res$slug)) analyzed[[res$slug]] <- res
}
slug_order <- vapply(analyzed, function(x) x$slug, character(1))
if (length(analyzed)) {
  summary_df <- do.call(rbind, lapply(analyzed, function(x) x$summary))
  rownames(summary_df) <- NULL
  names_map <- setNames(vapply(analyzed, function(x) x$model_name, character(1)),
                        vapply(analyzed, function(x) x$slug, character(1)))
} else {
  summary_df <- cm_empty_summary("", "")[0, , drop = FALSE]
  names_map <- character()
}

# ---- collect model warnings and opposite-direction checks ------------------
for (x in analyzed) {
  if (!is.null(x$warnings) && is.data.frame(x$warnings) && nrow(x$warnings)) {
    for (i in seq_len(nrow(x$warnings))) warn_rows[[length(warn_rows) + 1L]] <- x$warnings[i, , drop = FALSE]
  }
}
if (nrow(summary_df) >= 2L) {
  for (i in seq_len(nrow(summary_df) - 1L)) {
    for (j in seq(i + 1L, nrow(summary_df))) {
      di <- summary_df$direction[i]; dj <- summary_df$direction[j]
      if (!nzchar(di) || !nzchar(dj) || !grepl(":", di, fixed = TRUE) ||
          !grepl(":", dj, fixed = TRUE)) next
      fi <- sub(":.*$", "", di); fj <- sub(":.*$", "", dj)
      if (!identical(fi, fj)) next
      bi <- sub("^[^:]+:", "", di); bj <- sub("^[^:]+:", "", dj)
      if (length(gregexpr("_vs_", bi, fixed = TRUE)[[1]]) != 1L) next
      if (length(gregexpr("_vs_", bj, fixed = TRUE)[[1]]) != 1L) next
      pi <- strsplit(bi, "_vs_", fixed = TRUE)[[1]]
      pj <- strsplit(bj, "_vs_", fixed = TRUE)[[1]]
      if (length(pi) == 2L && length(pj) == 2L &&
          identical(pi[1], pj[2]) && identical(pi[2], pj[1])) {
        si <- summary_df$slug[i]; sj <- summary_df$slug[j]
        summary_df$contrast_reversed_of[i] <- if (nzchar(summary_df$contrast_reversed_of[i])) {
          paste(summary_df$contrast_reversed_of[i], sj, sep = ";")
        } else sj
        summary_df$contrast_reversed_of[j] <- if (nzchar(summary_df$contrast_reversed_of[j])) {
          paste(summary_df$contrast_reversed_of[j], si, sep = ";")
        } else si
        add_warning(
          "opposite_contrast_direction", "warning", paste(si, sj, sep = ";"),
          sprintf("models '%s' and '%s' record opposite contrast directions (%s vs %s); values are kept in their own classes with explicit direction labels",
                  summary_df$model[i], summary_df$model[j], di, dj))
      }
    }
  }
}

inf_slugs <- summary_df$slug[summary_df$model_class == "inferential"]
desc_slugs <- summary_df$slug[summary_df$model_class == "descriptive"]
unavail_slugs <- summary_df$slug[summary_df$model_class == "unavailable"]
n_configured <- nrow(summary_df)
n_inferential <- length(inf_slugs)
n_descriptive <- length(desc_slugs)
n_unavailable <- length(unavail_slugs)

if (n_configured == 0L) {
  add_warning("no_models_configured", "warning", "models",
              "no models were configured for cross_model; empty matrices/report were written")
}
if (n_descriptive > 0L) {
  add_warning("descriptive_models_separated", "info", paste(desc_slugs, collapse = ";"),
              sprintf("%d descriptive two-sample model(s) are kept separate from inferential models in all matrices, clusters, similarity plots and intersections",
                      n_descriptive))
}
if (n_configured > 0L && n_inferential + n_descriptive == 0L) {
  add_warning("no_comparable_models", "warning", "models",
              "no comparable models available (all configured models unavailable)")
}

# ---- matrices (inferential and descriptive separated) ----------------------
write_tsv_out(summary_df, "model_summary.tsv")
inf_tables <- setNames(lapply(inf_slugs, function(sl) analyzed[[sl]]$de), inf_slugs)
desc_tables <- setNames(lapply(desc_slugs, function(sl) analyzed[[sl]]$de), desc_slugs)
mat_inf <- cm_matrix_from_tables(inf_tables, inf_slugs)
mat_desc <- cm_matrix_from_tables(desc_tables, desc_slugs)

write_tsv_out(cm_matrix_to_wide_df(mat_inf, "gene_id"), "gene_effect_matrix_inferential.tsv")
write_tsv_out(cm_matrix_to_wide_df(mat_desc, "gene_id"), "gene_effect_matrix_descriptive.tsv")

long_rows <- list()
for (sl in slug_order) {
  a <- analyzed[[sl]]
  d <- a$de
  if (is.null(d) || !nrow(d)) next
  s <- a$summary
  long_rows[[length(long_rows) + 1L]] <- data.frame(
    model = a$model_name, slug = sl, model_class = s$model_class,
    method = s$method, method_key = s$method_key,
    effect_units = s$effect_units, effect_column = s$effect_column,
    direction = s$direction,
    gene_id = as.character(d$gene_id),
    symbol = ifelse(is.na(d$symbol), "", as.character(d$symbol)),
    effect_log2fc = d$effect, padj = d$padj,
    stringsAsFactors = FALSE)
}
long_df <- if (length(long_rows)) do.call(rbind, long_rows) else data.frame(
  model = character(), slug = character(), model_class = character(),
  method = character(), method_key = character(), effect_units = character(),
  effect_column = character(), direction = character(), gene_id = character(),
  symbol = character(), effect_log2fc = numeric(), padj = numeric(),
  stringsAsFactors = FALSE)
write_tsv_out(long_df, "gene_effect_long.tsv")

# ---- gene sets (fgsea NES/padj, inferential only) --------------------------
gs_tables <- setNames(lapply(inf_slugs, function(sl) analyzed[[sl]]$geneset), inf_slugs)
gs_mat <- cm_build_geneset_matrices(gs_tables, inf_slugs)
write_tsv_out(gs_mat$nes_df, "geneset_nes_matrix.tsv")
write_tsv_out(gs_mat$padj_df, "geneset_padj_matrix.tsv")
geneset_status <- if (!length(gs_mat$slugs)) {
  "skipped (no inferential gene-set results available; empty matrix with header written)"
} else if (length(gs_mat$slugs) < length(inf_slugs)) {
  sprintf("partial (%d of %d inferential model(s) with fgsea; missing columns are NA)",
          length(gs_mat$slugs), length(inf_slugs))
} else {
  sprintf("ok (%d inferential model(s); NES and padj matrices exported)",
          length(gs_mat$slugs))
}
if (n_inferential > 0L && !length(gs_mat$slugs)) {
  add_warning("geneset_matrix_empty", "warning", "geneset",
              "no inferential model provided a usable fgsea table; geneset matrices are empty (header only)")
}

# ---- significant genes and intersections (inferential only) ----------------
sig_df <- cm_significant_genes(inf_tables, inf_slugs, summary_df,
                               cfg$padj_threshold, cfg$lfc_threshold)
write_tsv_out(sig_df, "significant_genes.tsv")
intres <- cm_intersections(sig_df, inf_slugs, names_map, summary_df = summary_df)
write_tsv_out(intres$summary, "intersection_summary.tsv")
write_tsv_out(intres$pairwise, "pairwise_overlap.tsv")

# ---- similarity / clustering per model class -------------------------------
class_analysis <- function(slugs, tables, class_label) {
  n <- length(slugs)
  sim <- cm_pairwise_similarity(tables, slugs, names_map, cfg$similarity_method,
                                cfg$min_common_genes, summary_df = summary_df)
  cmp_counts <- list(
    total = nrow(sim$long),
    comparable = if (nrow(sim$long)) sum(sim$long$comparability_status == "comparable", na.rm = TRUE) else 0L,
    incomparable = if (nrow(sim$long)) sum(sim$long$comparability_status == "incomparable", na.rm = TRUE) else 0L,
    unknown = if (nrow(sim$long)) sum(sim$long$comparability_status == "unknown", na.rm = TRUE) else 0L
  )
  if (nrow(sim$long)) {
    for (i in seq_len(nrow(sim$long))) {
      if (identical(sim$long$comparability_status[i], "incomparable")) {
        add_warning(
          "incomparable_model_pair", "warning",
          paste(sim$long$model_a_slug[i], sim$long$model_b_slug[i], sep = ";"),
          sprintf("models '%s' and '%s' are flagged as not directly comparable: %s; pair is retained in matrices/similarity/intersections with explicit comparability columns (warn-and-retain policy)",
                  sim$long$model_a[i], sim$long$model_b[i],
                  sim$long$comparability_details[i]))
      }
    }
    if (cmp_counts$unknown > 0L) {
      add_warning(
        "comparability_unknown_pairs", "warning", class_label,
        sprintf("%d %s model pair(s) have unknown comparability because one or both comparability fingerprints are incomplete; pairs are retained with comparability_status='unknown' and details in similarity_%s.tsv",
                cmp_counts$unknown, class_label, class_label))
    }
  }
  if (n >= 2L) {
    sim_long <- sim$long
    sim_wide <- cm_matrix_to_wide_df(sim$matrix, "model")
    sim_status <- if (any(sim$long$status != "ok")) {
      sprintf("ok (%d pair(s); %d pair(s) with explicit non-ok status)",
              nrow(sim$long), sum(sim$long$status != "ok"))
    } else {
      sprintf("ok (%d/%d model pairs; method=%s)", nrow(sim$long),
              choose(n, 2L), cfg$similarity_method)
    }
    cl <- cm_cluster_models(sim$matrix, names_map, cfg$cluster_correlation_threshold)
    if (is.data.frame(cl$warnings) && nrow(cl$warnings)) {
      for (i in seq_len(nrow(cl$warnings))) warn_rows[[length(warn_rows) + 1L]] <<- cl$warnings[i, , drop = FALSE]
    }
    if (!cl$ok) add_warning("model_cluster_skipped", "warning", class_label, cl$status)
    sim_plot_ok <- cm_similarity_png(
      sim$matrix,
      file.path(out_dir, "plots", sprintf("similarity_%s.png", class_label)),
      sprintf("Model similarity (%s, %s)", class_label, cfg$similarity_method))
    if (isTRUE(sim_plot_ok)) write_plot_out(sprintf("plots/similarity_%s.png", class_label), TRUE)
    else add_warning("plot_failed", "warning", sprintf("similarity_%s", class_label),
                     "similarity heatmap plot generation failed")
    if (cl$ok && !is.null(cl$hc)) {
      dend_ok <- cm_dendrogram_png(
        cl$hc,
        file.path(out_dir, "plots", sprintf("model_dendrogram_%s.png", class_label)),
        sprintf("Model clustering (%s models)", class_label))
      if (isTRUE(dend_ok)) write_plot_out(sprintf("plots/model_dendrogram_%s.png", class_label), TRUE)
      else add_warning("plot_failed", "warning", sprintf("model_dendrogram_%s", class_label),
                       "model dendrogram plot generation failed")
    }
  } else {
    sim_long <- sim$long
    sim_wide <- data.frame(model = character(), stringsAsFactors = FALSE)
    sim_status <- "skipped (fewer than 2 comparable models in this class)"
    cl <- cm_cluster_models(sim$matrix, names_map, cfg$cluster_correlation_threshold)
    sim_plot_ok <- FALSE
  }
  list(long = sim_long, matrix = sim$matrix, matrix_wide = sim_wide,
       similarity_status = sim_status,
       cluster = cl, cluster_status = cl$status,
       cluster_df = cl$cluster_df, hc = cl$hc,
       comparability_counts = cmp_counts,
       pair_comparability = sim$long)
}

ci <- class_analysis(inf_slugs, inf_tables, "inferential")
cd <- class_analysis(desc_slugs, desc_tables, "descriptive")

write_tsv_out(ci$long, "similarity_inferential.tsv")
write_tsv_out(ci$matrix_wide, "similarity_matrix_inferential.tsv")
write_tsv_out(ci$cluster_df, "cluster_models_inferential.tsv")
write_tsv_out(cd$long, "similarity_descriptive.tsv")
write_tsv_out(cd$matrix_wide, "similarity_matrix_descriptive.tsv")
write_tsv_out(cd$cluster_df, "cluster_models_descriptive.tsv")

# ---- gene clustering (inferential genes) -----------------------------------
gene_cl <- cm_cluster_genes(mat_inf, cfg$top_genes, cfg$gene_cluster_k, names_map)
write_tsv_out(gene_cl$cluster_df, "cluster_genes_inferential.tsv")
if (n_inferential >= 2L && nrow(mat_inf) >= 2L) {
  if (gene_cl$ok && !is.null(gene_cl$hc)) {
    gd_ok <- cm_dendrogram_png(
      gene_cl$hc, file.path(out_dir, "plots", "gene_dendrogram_inferential.png"),
      "Top complete genes clustering (inferential models)")
    if (isTRUE(gd_ok)) write_plot_out("plots/gene_dendrogram_inferential.png", TRUE)
    else add_warning("plot_failed", "warning", "gene_dendrogram_inferential",
                     "gene dendrogram plot generation failed")
  } else if (!gene_cl$ok) {
    add_warning("gene_cluster_skipped", "info", "genes_inferential", gene_cl$status)
  }
}

# ---- heatmaps --------------------------------------------------------------
gene_heatmap_note <- if (nrow(mat_inf) > 0L && ncol(mat_inf) > 0L) {
  ok <- cm_heatmap_png(mat_inf, file.path(out_dir, "plots", "gene_heatmap_inferential.png"),
                       "Gene-by-model log2FC (inferential models)",
                       subtitle = sprintf("top %d genes by mean |log2FC|; grey = NA/missing",
                                          min(cfg$top_genes, nrow(mat_inf))),
                       max_rows = cfg$top_genes)
  if (isTRUE(ok)) {
    write_plot_out("plots/gene_heatmap_inferential.png", TRUE)
    "Heatmap generated."
  } else {
    add_warning("plot_failed", "warning", "gene_heatmap_inferential",
                "gene heatmap plot generation failed")
    "Heatmap skipped (plot generation failed)."
  }
} else "Heatmap skipped (no inferential gene-by-model matrix)."

if (nrow(mat_desc) > 0L && ncol(mat_desc) > 0L) {
  ok <- cm_heatmap_png(mat_desc, file.path(out_dir, "plots", "gene_heatmap_descriptive.png"),
                       "Gene-by-model log2FC (descriptive two-sample models, separate)",
                       subtitle = sprintf("top %d genes by mean |log2FC|; grey = NA/missing",
                                          min(cfg$top_genes, nrow(mat_desc))),
                       max_rows = cfg$top_genes)
  if (!isTRUE(ok)) {
    add_warning("plot_failed", "warning", "gene_heatmap_descriptive",
                "descriptive gene heatmap plot generation failed")
  } else write_plot_out("plots/gene_heatmap_descriptive.png", TRUE)
}

if (nrow(gs_mat$nes) > 0L && ncol(gs_mat$nes) > 0L) {
  ok <- cm_heatmap_png(gs_mat$nes, file.path(out_dir, "plots", "geneset_nes_heatmap.png"),
                       "Gene-set NES (fgsea; inferential models)",
                       subtitle = "grey = gene set not tested/available in model",
                       max_rows = min(50L, nrow(gs_mat$nes)))
  if (!isTRUE(ok)) {
    add_warning("plot_failed", "warning", "geneset_nes_heatmap",
                "gene-set NES heatmap plot generation failed")
  } else write_plot_out("plots/geneset_nes_heatmap.png", TRUE)
}

if (nrow(intres$summary) > 0L) {
  ok <- cm_intersections_png(intres$summary,
                             file.path(out_dir, "plots", "intersections.png"),
                             "Intersection patterns of significant inferential genes",
                             max_bars = cfg$max_intersections)
  if (!isTRUE(ok)) {
    add_warning("plot_failed", "warning", "intersections",
                "intersection barplot generation failed")
  } else write_plot_out("plots/intersections.png", TRUE)
}

# ---- warnings table --------------------------------------------------------
if (length(warn_rows)) {
  warnings_df <- do.call(rbind, warn_rows)
  # keep stable column order
  warnings_df <- warnings_df[, c("warning_code", "severity", "target", "message"), drop = FALSE]
  rownames(warnings_df) <- NULL
} else {
  warnings_df <- data.frame(warning_code = character(), severity = character(),
                            target = character(), message = character(),
                            stringsAsFactors = FALSE)
}
write_tsv_out(warnings_df, "warnings.tsv")

# ---- summary status --------------------------------------------------------
overall_status <- if (n_configured == 0L) {
  "empty (no models configured)"
} else if (n_inferential + n_descriptive == 0L) {
  "empty (no comparable models available)"
} else if (n_inferential == 0L) {
  "ok (descriptive two-sample only; no inferential models)"
} else if (n_unavailable > 0L) {
  "partial (some models unavailable; see model_summary.tsv and warnings.tsv)"
} else "ok"

# ---- HTML report -----------------------------------------------------------
matrix_preview <- function(mat, first_col, max_rows = 15L) {
  if (is.null(dim(mat)) || nrow(mat) == 0L || ncol(mat) == 0L) {
    return(data.frame())
  }
  score <- apply(mat, 1, function(v) {
    v <- v[is.finite(v)]
    if (length(v)) mean(abs(v)) else -Inf
  })
  ord <- order(-score, rownames(mat))
  keep <- ord[seq_len(min(as.integer(max_rows), length(ord)))]
  df <- data.frame(rownames(mat)[keep], stringsAsFactors = FALSE)
  names(df)[1] <- first_col
  for (j in seq_len(ncol(mat))) df[[colnames(mat)[j]]] <- unname(mat[keep, j])
  df
}
sim_preview <- function(long_df) {
  if (is.null(long_df) || !nrow(long_df)) return(data.frame())
  utils::head(long_df, 20L)
}
cluster_preview <- function(df) {
  if (is.null(df) || !nrow(df)) return(data.frame())
  utils::head(df, 50L)
}
int_preview <- if (nrow(intres$summary)) {
  utils::head(intres$summary[, c("pattern", "n_models", "n_genes", "model_names"), drop = FALSE], 20L)
} else intres$summary
pair_preview <- if (nrow(intres$pairwise)) utils::head(intres$pairwise, 30L) else intres$pairwise

# ---- comparability summary/report fields (issue #39) -----------------------
fp_algorithm <- cm_hash_default_algorithm()
non_unavail <- summary_df$model_class != "unavailable"
n_fp_ok <- sum(non_unavail & !is.na(summary_df$fingerprint_status) &
                 summary_df$fingerprint_status == "ok", na.rm = TRUE)
n_fp_incomplete <- sum(non_unavail & (is.na(summary_df$fingerprint_status) |
                                        summary_df$fingerprint_status != "ok"), na.rm = TRUE)
comparability_cols <- c(
  "model", "slug", "model_class", "design_formula", "design_formula_used",
  "design_formula_source", "design_coefficients", "covariates", "design_status",
  "samples_used", "n_samples_used", "sample_set_hash", "sample_set_status",
  "gene_universe_size", "gene_universe_hash", "gene_universe_source",
  "gene_universe_status", "comparability_fingerprint", "fingerprint_algorithm",
  "fingerprint_status", "fingerprint_missing")
comparability_df <- summary_df[, intersect(comparability_cols, names(summary_df)), drop = FALSE]
pair_cmp_preview <- function(x, class_label) {
  long <- x$pair_comparability
  if (is.null(long) || !nrow(long)) return(NULL)
  long <- long[long$comparability_status != "comparable", , drop = FALSE]
  if (!nrow(long)) return(NULL)
  data.frame(
    model_class = class_label, model_a = long$model_a, model_b = long$model_b,
    model_a_slug = long$model_a_slug, model_b_slug = long$model_b_slug,
    comparability_status = long$comparability_status,
    comparability_details = long$comparability_details,
    samples_match = long$samples_match, design_match = long$design_match,
    covariates_match = long$covariates_match, universe_match = long$universe_match,
    stringsAsFactors = FALSE)
}
pc_all <- rbind(pair_cmp_preview(ci, "inferential"),
                pair_cmp_preview(cd, "descriptive"))
pair_comparability_preview <- if (is.null(pc_all)) data.frame() else utils::head(pc_all, 100L)
comparability_counts_text <- sprintf(
  "Models with complete comparability fingerprint: %d; incomplete: %d. Inferential pairs: %d total (%d comparable, %d incomparable, %d unknown). Descriptive pairs: %d total (%d comparable, %d incomparable, %d unknown).",
  n_fp_ok, n_fp_incomplete,
  ci$comparability_counts$total, ci$comparability_counts$comparable,
  ci$comparability_counts$incomparable, ci$comparability_counts$unknown,
  cd$comparability_counts$total, cd$comparability_counts$comparable,
  cd$comparability_counts$incomparable, cd$comparability_counts$unknown)
comparability_note <- paste(
  "Fingerprint schema rtrans_cross_model_comparability_v1 (algorithm recorded per model; SHA-256 via digest, explicit MD5 fallback): hash of canonical JSON over whitespace-stripped design_formula_used (fallback design_formula), sorted design_columns (design_coefficients), sorted predictors/covariates, sample-set membership hash (sorted samples_used IDs), and tested-gene universe hash (sorted tested gene_id values from the declared DE table, verified against manifest gene_universe_hash when present; sizes recorded).",
  "Policy (warn-and-retain): pairs with differing samples, design formula/coefficients, covariates/adjustment sets or tested-gene universes, or with incomplete fingerprints, are flagged in model_summary.tsv, similarity_*.tsv and pairwise_overlap.tsv (comparable, comparability_status, comparability_details, samples_match, design_match, covariates_match, universe_match) and reported as warnings; no pair is silently excluded from matrices, correlations, clusters or intersections. Downstream users can filter comparable == TRUE for direct comparisons.",
  "Interpretation limits: a matching fingerprint means the recorded design/coefficients, covariates, sample membership and tested universe match; it does not prove identical effect direction (checked separately), equal estimator/method/shrinkage, equal significance/power, or absence of unrecorded confounding. Incomplete/legacy manifests keep fingerprint and missing components as NA with explicit statuses; pairs involving them are marked unknown."
)

report <- list(
  status = overall_status,
  thresholds = cfg,
  n_configured = n_configured,
  n_inferential = n_inferential,
  n_descriptive = n_descriptive,
  n_unavailable = n_unavailable,
  warnings_df = warnings_df,
  summary_df = summary_df,
  comparability_df = comparability_df,
  comparability_note = comparability_note,
  comparability_counts_text = comparability_counts_text,
  pair_comparability_preview = pair_comparability_preview,
  n_genes_inferential = nrow(mat_inf),
  n_models_inferential = ncol(mat_inf),
  gene_heatmap_note = gene_heatmap_note,
  gene_preview_inferential = matrix_preview(mat_inf, "gene_id"),
  n_genes_descriptive = nrow(mat_desc),
  n_models_descriptive = ncol(mat_desc),
  gene_preview_descriptive = matrix_preview(mat_desc, "gene_id"),
  geneset_status = geneset_status,
  geneset_preview = if (nrow(gs_mat$nes_df)) utils::head(gs_mat$nes_df, 20L) else gs_mat$nes_df,
  similarity_status = list(inferential = ci$similarity_status, descriptive = cd$similarity_status),
  cluster_status = list(inferential = ci$cluster_status, descriptive = cd$cluster_status),
  similarity_preview = list(inferential = sim_preview(ci$long), descriptive = sim_preview(cd$long)),
  cluster_preview = list(inferential = cluster_preview(ci$cluster_df), descriptive = cluster_preview(cd$cluster_df)),
  intersection_status = intres$status,
  intersection_preview = int_preview,
  pairwise_preview = pair_preview,
  gene_cluster_status = gene_cl$status,
  gene_cluster_preview = cluster_preview(gene_cl$cluster_df)
)
html_lines <- cm_render_report(report, out_dir)
if (exists("rtrans_redaction_html", mode = "function")) {
  html_lines <- rtrans_redaction_html(redaction_ctx, paste(html_lines, collapse = "\n"))
}
html_path <- file.path(out_dir, "cross_model.html")
writeLines(html_lines, html_path, useBytes = TRUE)
register_out("cross_model.html")

# ---- manifest --------------------------------------------------------------
warnings_json <- if (nrow(warnings_df)) {
  lapply(seq_len(nrow(warnings_df)), function(i) as.list(warnings_df[i, , drop = FALSE]))
} else list()
manifest_extra <- list(
  status = overall_status,
  organism = if (is.null(expected_org)) "" else expected_org,
  n_models_configured = n_configured,
  n_models_inferential = n_inferential,
  n_models_descriptive = n_descriptive,
  n_models_unavailable = n_unavailable,
  thresholds = as.list(cfg),
  descriptive_separated = TRUE,
  model_classes = list(inferential = as.list(inf_slugs),
                       descriptive = as.list(desc_slugs),
                       unavailable = as.list(unavail_slugs)),
  direction_checks = list(
    n_verified = sum(summary_df$direction_verified, na.rm = TRUE),
    n_unverified = sum(!summary_df$direction_verified & summary_df$model_class != "unavailable", na.rm = TRUE),
    reversed_pairs = lapply(which(nzchar(summary_df$contrast_reversed_of)), function(i) {
      list(slugs = summary_df$slug[i], reversed_of = summary_df$contrast_reversed_of[i])
    })
  ),
  comparability = list(
    effect_units = "log2FC",
    supported_inferential_methods = as.list(c("deseq2_apeglm", "deseq2_mle", "limma_voom", "limma_trend")),
    supported_descriptive_methods = as.list("two_sample_log2fc_only"),
    rule = "inferential and descriptive models are analysed in separate matrices, heatmaps, clusters, similarity plots and intersections; missing values remain NA",
    fingerprint_schema = "rtrans_cross_model_comparability_v1",
    fingerprint_algorithm = fp_algorithm,
    fingerprint_components = as.list(c(
      "design_formula (canonical whitespace-stripped design_formula_used, fallback design_formula)",
      "design_coefficients (sorted unique manifest design_columns)",
      "covariates (sorted unique manifest predictors; adjustment set)",
      "sample_set_hash (sorted unique manifest samples_used IDs)",
      "gene_universe_hash (sorted unique tested gene_id values from the declared DE table, verified against manifest gene_universe_hash when present)"
    )),
    fingerprint_hash_definition = "IDs sorted in C/radix order as UTF-8, joined by '\\n' without trailing newline; hash algorithm SHA-256 via digest with explicit MD5 fallback recorded in gene_universe_hash_algorithm/fingerprint_algorithm; comparability_fingerprint = hash of canonical JSON {schema, design_formula, design_coefficients[], covariates[], sample_set_hash, sample_set_size, gene_universe_hash, gene_universe_size}",
    pair_policy = "warn_and_retain",
    pair_policy_details = "Pairs with differing samples, design formula/coefficients, covariates/adjustment sets or tested-gene universes are flagged in model_summary.tsv, similarity_*.tsv and pairwise_overlap.tsv (comparable, comparability_status, comparability_details, samples_match, design_match, covariates_match, universe_match) and emitted as warnings; they are never silently excluded from matrices, correlations, clusters or intersections. Filter on comparable == TRUE for direct comparisons.",
    interpretation_limits = "A matching fingerprint certifies matching recorded design/coefficients, covariates, sample membership and tested-gene universe only; it does not establish identical effect direction, method/estimator/shrinkage, power/significance, or absence of unrecorded confounding. Incomplete/legacy manifests leave fingerprint fields NA with explicit statuses and make affected pairs unknown.",
    counts = list(
      models_fingerprint_ok = as.integer(n_fp_ok),
      models_fingerprint_incomplete = as.integer(n_fp_incomplete),
      pairs_inferential = ci$comparability_counts,
      pairs_descriptive = cd$comparability_counts
    ),
    models = lapply(seq_len(nrow(summary_df)), function(i) list(
      slug = summary_df$slug[i], model = summary_df$model[i],
      model_class = summary_df$model_class[i],
      design_formula = summary_df$design_formula[i],
      design_formula_used = summary_df$design_formula_used[i],
      design_formula_source = summary_df$design_formula_source[i],
      design_coefficients = summary_df$design_coefficients[i],
      covariates = summary_df$covariates[i],
      design_status = summary_df$design_status[i],
      samples_used = summary_df$samples_used[i],
      n_samples_used = summary_df$n_samples_used[i],
      sample_set_hash = summary_df$sample_set_hash[i],
      sample_set_status = summary_df$sample_set_status[i],
      gene_universe_size = summary_df$gene_universe_size[i],
      gene_universe_hash = summary_df$gene_universe_hash[i],
      gene_universe_source = summary_df$gene_universe_source[i],
      gene_universe_status = summary_df$gene_universe_status[i],
      comparability_fingerprint = summary_df$comparability_fingerprint[i],
      fingerprint_algorithm = summary_df$fingerprint_algorithm[i],
      fingerprint_status = summary_df$fingerprint_status[i],
      fingerprint_missing = summary_df$fingerprint_missing[i]
    ))
  ),
  matrix_sizes = list(
    gene_inferential = list(n_genes = nrow(mat_inf), n_models = ncol(mat_inf)),
    gene_descriptive = list(n_genes = nrow(mat_desc), n_models = ncol(mat_desc)),
    geneset_nes = list(n_sets = nrow(gs_mat$nes), n_models = ncol(gs_mat$nes))
  ),
  geneset_status = geneset_status,
  similarity_status = list(inferential = ci$similarity_status, descriptive = cd$similarity_status),
  cluster_status = list(inferential = ci$cluster_status, descriptive = cd$cluster_status),
  intersection_status = intres$status,
  gene_cluster_status = gene_cl$status,
  warnings = warnings_json,
  redaction = rtrans_redaction_metadata(redaction_ctx),
  created_files = as.list(produced)
)
write_manifest(
  file.path(out_dir, "cross_model.manifest.json"),
  step = "cross_model",
  model = NULL,
  files = as.list(produced),
  extra = manifest_extra
)

log_msg("cross_model", sprintf(
  "Done: status=%s; inferential=%d, descriptive=%d, unavailable=%d; geneset=%s; files=%d in %s",
  overall_status, n_inferential, n_descriptive, n_unavailable, geneset_status,
  length(produced), out_dir))
if (nrow(warnings_df)) {
  log_msg("cross_model", sprintf("Warnings recorded: %d (see warnings.tsv and cross_model.manifest.json)",
                                 nrow(warnings_df)))
}
