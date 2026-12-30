#!/usr/bin/env Rscript
# Rule: de_comparison -- compare differential expression estimates across
# methods (DESeq2 MLE/apeglm-shrunken, limma-voom, limma-trend) for one model.
#
# Inputs are read STRICTLY from the active modern_de.manifest.json and the
# files it declares (never by scanning the modern directory for stale tables).
# The tested effect/direction is taken from the same manifest; if it cannot be
# verified the comparison is skipped with an explicit status.
#
# Outputs (results/models/<slug>/de_comparison/):
#   de_method_overview.tsv           per-method status/counts (missing => NA)
#   de_method_pairs.tsv              pairwise Pearson/Spearman/Kendall log2FC
#                                    correlations, sign disagreements, overlaps
#   de_sign_disagreements.tsv        opposite-sign genes per method pair
#   de_upset_intersections.tsv       significant-gene intersections (UpSet data)
#   de_comparison_thresholds.tsv     explicit thresholds and definitions
#   plots/upset_significant.{png,pdf} UpSet-style plot (>=2 usable methods)
#   de_comparison.html               standalone HTML report
#   de_comparison.manifest.json      manifest with files/file_sizes and statuses
#
# Note: agreement between methods on the same samples is NOT independent
# validation (same counts/samples/design/effect).

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)

for (pkg in c("data.table", "jsonlite", "yaml", "base64enc")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package %s is required for de_comparison", pkg))
  }
}
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "de_comparison.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

locale <- "en"
if (!is.null(args[["locale"]]) && nzchar(as.character(args[["locale"]])[1])) {
  locale <- rtrans_normalize_locale(args[["locale"]])
} else {
  cfg_path_loc <- file.path(root, "config", "config.yaml")
  cfg_loc <- if (file.exists(cfg_path_loc)) {
    tryCatch(yaml::read_yaml(cfg_path_loc), error = function(e) list())
  } else list()
  locale <- rtrans_resolve_locale(cfg_loc, NULL)
}
locale_meta <- rtrans_locale_metadata(locale)

results_dir <- args[["results-dir"]]
if (is.null(results_dir) || !nzchar(as.character(results_dir))) results_dir <- "results"
results_dir <- as.character(results_dir)[1]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) {
  norm_path(results_dir)
} else {
  norm_path(root, results_dir)
}
species <- args[["species"]]
model <- args[["model"]]
slug <- args[["slug"]]
if (is.null(model) || !length(model) || !nzchar(as.character(model))) {
  stop("--model is required")
}
if (is.null(slug) || !length(slug) || !nzchar(as.character(slug))) {
  stop("--slug is required")
}
model <- as.character(model)[1]
slug <- as.character(slug)[1]
org <- organism_from_cli(args, root, if (!is.null(species) && nzchar(as.character(species))) {
  as.character(species)[1]
} else NULL)

# ---- thresholds (explicit; optional `de_comparison:` config overrides) -----
thresholds_raw <- NULL
th_b64 <- args[["thresholds-b64"]]
if (!is.null(th_b64) && length(th_b64) && nzchar(as.character(th_b64)[1])) {
  enc <- as.character(th_b64)[1]
  if (!(toupper(enc) %in% c("TRUE", "FALSE", "NULL", "NA", "NONE"))) {
    txt <- tryCatch(rawToChar(base64enc::base64decode(enc)),
                    error = function(e) stop("Invalid base64 in --thresholds-b64: ",
                                             conditionMessage(e)))
    thresholds_raw <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE),
                               error = function(e) stop("Invalid JSON in --thresholds-b64: ",
                                                        conditionMessage(e)))
  }
}
if (is.null(thresholds_raw)) {
  cfg_path <- file.path(root, "config", "config.yaml")
  if (file.exists(cfg_path)) {
    cfg <- tryCatch(yaml::read_yaml(cfg_path), error = function(e) list())
    if (is.list(cfg$de_comparison)) thresholds_raw <- cfg$de_comparison
  }
}
thresholds <- dc_normalize_thresholds(thresholds_raw)

# ---- output directory -------------------------------------------------------
final_out_dir <- file.path(results_abs, "models", slug, "de_comparison")
# Transactional outputs (issue #63): all comparison artifacts are written to a
# staging directory and the canonical de_comparison directory is replaced only
# after comparison, plot, HTML and manifest generation all succeed.  Failed
# reruns preserve previous valid outputs/manifest.
tx <- stage_tx_begin(final_out_dir, mode = "replace")
out_dir <- tx$staging_out_dir
tryCatch({
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
produced <- character()
out_file <- function(name) {
  p <- file.path(out_dir, name)
  produced <<- c(produced, name)
  p
}
write_tsv <- function(df, name) {
  path <- out_file(name)
  data.table::fwrite(df, path, sep = "\t", na = "NA", quote = "auto")
  invisible(df)
}
rows_as_list <- function(df) {
  if (is.null(df) || !is.data.frame(df) || !nrow(df)) return(list())
  lapply(seq_len(nrow(df)), function(i) {
    row <- df[i, , drop = FALSE]
    lapply(as.list(row), function(v) {
      v <- v[[1L]]
      if (length(v) == 1L && is.na(v)) NULL else v
    })
  })
}

log_msg("de_comparison", sprintf("Model '%s' (slug=%s), organism=%s, results=%s",
                                 model, slug, org$code, final_out_dir))

# ---- active modern_de manifest (strict, identity-checked) ------------------
modern_dir <- file.path(results_abs, "models", slug, "modern")
manifest_path <- file.path(modern_dir, "modern_de.manifest.json")
if (!file.exists(manifest_path) || dir.exists(manifest_path)) {
  stop(sprintf(paste0(
    "Active modern DE manifest not found: %s. de_comparison requires the ",
    "active modern_de manifest (steps.modern_de) and never scans the modern ",
    "directory for old tables."), manifest_path))
}
manifest <- tryCatch(
  jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
  error = function(e) stop(sprintf("Cannot parse modern DE manifest %s: %s",
                                   manifest_path, conditionMessage(e)))
)
if (!is.list(manifest)) stop("Modern DE manifest is not a JSON object: ", manifest_path)
m_step <- dc_scalar(manifest$step)
if (is.null(m_step) || !identical(m_step, "modern_de")) {
  stop(sprintf("Manifest %s is not a modern_de manifest (step=%s)",
               manifest_path, if (is.null(m_step)) "<missing>" else m_step))
}
m_model <- dc_scalar(manifest$model)
if (is.null(m_model) || !identical(m_model, model)) {
  stop(sprintf("Manifest %s belongs to model '%s', expected '%s' (stale manifest)",
               manifest_path, if (is.null(m_model)) "<missing>" else m_model, model))
}
m_slug <- dc_scalar(manifest$slug)
if (is.null(m_slug) || !identical(m_slug, slug)) {
  stop(sprintf("Manifest %s belongs to slug '%s', expected '%s' (stale manifest)",
               manifest_path, if (is.null(m_slug)) "<missing>" else m_slug, slug))
}
m_org <- dc_scalar(manifest$organism)
if (!is.null(m_org) && !is.null(org$code) && nzchar(as.character(org$code)) &&
    !identical(tolower(m_org), tolower(as.character(org$code)))) {
  stop(sprintf("Manifest %s belongs to organism '%s', expected '%s' (stale manifest)",
               manifest_path, m_org, org$code))
}

# ---- comparison -------------------------------------------------------------
result <- dc_build_comparison(manifest, modern_dir, thresholds)
write_tsv(result$overview, "de_method_overview.tsv")
write_tsv(result$pairs, "de_method_pairs.tsv")
write_tsv(result$disagreements, "de_sign_disagreements.tsv")
write_tsv(result$intersections, "de_upset_intersections.tsv")
write_tsv(result$thresholds_df, "de_comparison_thresholds.tsv")

# ---- UpSet-style plot (only when >=2 usable methods) ------------------------
plot_rels <- character()
plot_status <- if (!isTRUE(result$comparison_performed)) {
  sprintf("skipped (comparison not performed: %s)", result$status)
} else if (!nrow(result$intersections)) {
  "skipped (no significant genes in any usable method)"
} else if (!requireNamespace("ggplot2", quietly = TRUE)) {
  "skipped (ggplot2 not installed)"
} else {
  "not attempted"
}
if (identical(plot_status, "not attempted")) {
  plot_data <- dc_plot_data(result$intersections, result$usable_methods, result$thresholds)
  for (ext in c("png", "pdf")) {
    rel <- file.path("plots", paste0("upset_significant.", ext))
    fp <- file.path(out_dir, rel)
    ok <- tryCatch({
      dc_draw_upset_plot(plot_data, fp, width = 9)
      file.exists(fp) && !is.na(file.info(fp)$size) && file.info(fp)$size > 0
    }, error = function(e) {
      warning(sprintf("UpSet plot %s failed: %s", ext, conditionMessage(e)))
      FALSE
    })
    if (ok) {
      produced <- c(produced, rel)
      plot_rels <- c(plot_rels, rel)
    } else if (file.exists(fp)) {
      unlink(fp)
    }
  }
  plot_status <- if (length(plot_rels) == 2L) {
    sprintf("ok (%d intersections plotted%s)", nrow(plot_data$bars),
            if (isTRUE(plot_data$truncated)) {
              sprintf(" of %d; truncated to max_upset_intersections", plot_data$n_total)
            } else "")
  } else if (length(plot_rels) == 1L) {
    sprintf("partial (%s)", plot_rels[1L])
  } else {
    "failed (plot generation error)"
  }
}
log_msg("de_comparison", sprintf("UpSet plot: %s", plot_status))

# ---- HTML report ------------------------------------------------------------
generated <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
plot_png_rel <- if ("plots/upset_significant.png" %in% plot_rels) {
  "plots/upset_significant.png"
} else NULL
planned_files <- c(produced, "de_comparison.html")
meta <- list(
  model = model, slug = slug,
  organism = if (is.null(org$code)) "" else as.character(org$code),
  generated = generated,
  plot_status = plot_status,
  files = planned_files
)
html_lines <- dc_html_report(result, meta, out_dir = out_dir, plot_rel = plot_png_rel,
                             locale = locale)
if (exists("rtrans_redaction_html", mode = "function")) {
  html_lines <- rtrans_redaction_html(redaction_ctx, paste(html_lines, collapse = "\n"))
}
html_path <- out_file("de_comparison.html")
writeLines(html_lines, html_path, useBytes = TRUE)
if (!file.exists(html_path) || is.na(file.info(html_path)$size) ||
    file.info(html_path)$size <= 0) {
  stop("Failed to write de_comparison HTML report: ", html_path)
}

# ---- manifest ---------------------------------------------------------------
overview <- result$overview
missing_methods <- if (nrow(overview)) {
  overview$method_key[!(overview$status %in% c("ok"))]
} else character()
status_code <- result$status
status_txt <- if (is.null(result$reason) || !nzchar(result$reason)) {
  status_code
} else {
  sprintf("%s (%s)", status_code, result$reason)
}
if (identical(status_code, "ok")) {
  status_txt <- sprintf("ok (comparison performed across %d methods)", length(result$usable_keys))
}
lfc_cols_df <- result$lfc_columns
lfc_by_method <- function(col) {
  if (!is.data.frame(lfc_cols_df) || !nrow(lfc_cols_df) || !(col %in% names(lfc_cols_df))) {
    return(list())
  }
  vals <- as.character(lfc_cols_df[[col]])
  names(vals) <- as.character(lfc_cols_df$method_key)
  as.list(vals)
}
write_manifest(
  file.path(out_dir, "de_comparison.manifest.json"),
  step = "de_comparison",
  model = model,
  files = as.list(produced),
  extra = list(
    slug = slug,
    locale = locale_meta$locale,
    locale_version = locale_meta$locale_version,
    locale_catalog = locale_meta$locale_catalog,
    localization = locale_meta$localization,
    organism = if (is.null(org$code)) "" else as.character(org$code),
    organism_name = if (is.null(org$name)) "" else as.character(org$name),
    status = status_txt,
    status_code = status_code,
    status_reason = if (is.null(result$reason)) NA_character_ else result$reason,
    comparison_performed = isTRUE(result$comparison_performed),
    effect_description = if (is.null(result$direction$effect_description) ||
                             is.na(result$direction$effect_description)) {
      NA_character_
    } else result$direction$effect_description,
    direction_check = result$direction,
    thresholds = result$thresholds,
    thresholds_definition = list(
      significant = paste0(
        "padj < padj_cutoff AND abs(threshold_lfc_column) >= lfc_cutoff (both finite; ",
        "DESeq2+apeglm threshold_lfc_column is unshrunken log2FoldChange_MLE when present)"),
      sign_disagreement = paste0(
        "opposite signs (threshold_lfc_a * threshold_lfc_b < 0) on shared genes ",
        "with finite threshold_lfc_column"),
      thresholded_sign_disagreement = paste0(
        "opposite signs among shared finite-threshold_lfc_column genes where ",
        "max(abs(threshold_lfc_a), abs(threshold_lfc_b)) >= lfc_cutoff"),
      correlation_min_shared_genes = DC_MIN_CORRELATION_GENES
    ),
    lfc_column_policy = list(
      threshold_lfc_column_rule = paste0(
        "Significance/overlap/UpSet/sign-disagreement metrics use threshold_lfc_column: ",
        "DESeq2+apeglm log2FoldChange_MLE when present (else explicit fallback to ",
        "shrunken log2FoldChange with warning), de_deseq2_mle.tsv log2FoldChange, ",
        "limma logFC."),
      effect_lfc_column_rule = paste0(
        "log2FC correlations/effect-size summaries use effect_lfc_column ",
        "(shrunken log2FoldChange for DESeq2+apeglm; log2FoldChange for de_deseq2_mle.tsv; ",
        "logFC for limma)."),
      note = DC_LFC_COLUMN_POLICY_NOTE,
      threshold_lfc_fallbacks = as.list(
        if (is.data.frame(result$lfc_columns) && nrow(result$lfc_columns)) {
          result$lfc_columns$method_key[
            which(result$lfc_columns$threshold_lfc_fallback %in% TRUE)
          ]
        } else character()
      )
    ),
    lfc_columns = rows_as_list(result$lfc_columns),
    threshold_lfc_column_by_method = lfc_by_method("threshold_lfc_column"),
    effect_lfc_column_by_method = lfc_by_method("effect_lfc_column"),
    n_methods_candidates = length(result$methods),
    n_methods_usable = length(result$usable_keys),
    usable_methods = as.list(result$usable_keys),
    methods = rows_as_list(overview),
    missing_methods = as.list(missing_methods),
    upset_plot_status = plot_status,
    plot_files = as.list(plot_rels),
    agreement_is_not_independent_validation = TRUE,
    caveat = DC_CAVEAT,
    shrinkage_note = DC_SHRINKAGE_NOTE,
    modern_de_manifest = manifest_path,
    redaction = rtrans_redaction_metadata(redaction_ctx),
    created_files = as.list(produced)
  )
)
stage_tx_commit(tx)
}, error = function(e) {
  stage_tx_abort(tx)
  stop(e)
})
log_msg("de_comparison", sprintf(
  "Done: %d files in %s (status=%s, usable methods=%d, missing/skipped methods=%d)",
  length(produced), final_out_dir, status_code, length(result$usable_keys),
  length(missing_methods)))
