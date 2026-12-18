#!/usr/bin/env Rscript
# Rule: modern_de -- modern differential expression, gene set analyses and
# diagnostic plots for one model (independent of the legacy pipeline).
#
# Analyses (controlled by --features, comma separated):
#   deseq2       DESeq2 + apeglm LFC shrinkage
#   limma_voom   limma-voom
#   limma_trend  limma-trend on log2-CPM
#   fgsea        fast GSEA (MSigDB collections, default: H)
#   gsva         GSVA scores (MSigDB collections)
#   ssgsea       ssGSEA scores (MSigDB collections)
#   plots        volcano / MA plots for DE results
#
# Inputs: results/CPMs.tsv (normalized CPMs and filtered gene set), config
# samples table, raw counts files, cached species annotation.
# Outputs: results/models/<slug>/modern/*.tsv, plots/*.png|pdf, manifest.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
args <- parse_cli(.argv)

results_dir <- args[["results-dir"]]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- args[["species"]]
model <- args[["model"]]
slug <- args[["slug"]]
samples_file <- args[["samples"]]
if (is.null(samples_file)) samples_file <- "config/samples.tsv"
samples_abs <- if (grepl("^(/|[A-Za-z]:)", samples_file)) samples_file else file.path(root, samples_file)
features <- tolower(trimws(strsplit(if (is.null(args[["features"]])) "" else args[["features"]], ",")[[1]]))
features <- features[nzchar(features)]
gs_arg <- args[["gene-sets"]]
if (is.null(gs_arg) || grepl("^--", gs_arg)) {
  gene_set_collections <- "H"
} else if (toupper(trimws(as.character(gs_arg))) %in% c("", "NONE", "NULL", "NA", "TRUE", "FALSE")) {
  gene_set_collections <- character(0)
} else {
  gene_set_collections <- trimws(strsplit(as.character(gs_arg), ",")[[1]])
  gene_set_collections <- gene_set_collections[nzchar(gene_set_collections)]
}
if (any(vapply(list(model, slug), is.null, logical(1)))) stop("--model and --slug are required")
has_feature <- function(f) f %in% features
org <- organism_from_cli(args, root, species)
model_spec <- decode_json_b64(args[["model-spec-b64"]])
if (is.null(model_spec)) model_spec <- list(name = model, slug = slug)

out_dir <- file.path(results_abs, "models", slug, "modern")
# Remove stale outputs from previous runs/configs before writing new results;
# reports only use files listed in the manifest.
removed_stale <- clean_output_dir(out_dir)
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
produced <- character()
out_file <- function(name) {
  p <- file.path(out_dir, name)
  produced <<- c(produced, name)
  p
}
log_msg("modern_de", sprintf("Model '%s' (slug=%s), organism=%s, features: %s", model, slug, org$code, paste(features, collapse = ", ")))
if (length(removed_stale)) {
  log_msg("modern_de", sprintf("Removed %d stale output entries from %s", length(removed_stale), out_dir))
}

# ---- packages ---------------------------------------------------------------
need_pkgs <- c("data.table", "ggplot2", "ggrepel")
if (has_feature("deseq2")) need_pkgs <- c(need_pkgs, "DESeq2", "apeglm")
if (has_feature("limma_voom") || has_feature("limma_trend")) need_pkgs <- c(need_pkgs, "limma", "edgeR")
if ((has_feature("fgsea") || any(c("gsva", "ssgsea") %in% features)) && isTRUE(org$msigdb)) need_pkgs <- c(need_pkgs, "msigdbr")
if (has_feature("fgsea")) need_pkgs <- c(need_pkgs, "fgsea")
if (any(c("gsva", "ssgsea") %in% features)) need_pkgs <- c(need_pkgs, "GSVA")
for (p in unique(need_pkgs)) {
  if (!requireNamespace(p, quietly = TRUE)) stop(sprintf("Package %s is required for modern_de", p))
}
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ---- inputs: samples, model design, raw counts, CPMs -------------------------
spec_text <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  s <- trimws(as.character(x)[1])
  if (is.na(s) || !nzchar(s)) NULL else s
}
bt <- function(x) paste0("`", gsub("`", "\\\\`", x), "`")

samples <- read.delim(samples_abs, check.names = FALSE, stringsAsFactors = FALSE)
if (!("Sample names" %in% colnames(samples))) stop("Sample table has no 'Sample names' column: ", samples_abs)
sample_ids <- trimws(as.character(samples[["Sample names"]]))
if (anyNA(sample_ids) || any(!nzchar(sample_ids))) stop("Sample table contains empty sample names")
if (anyDuplicated(sample_ids)) {
  stop("Duplicate sample names in sample table: ",
       paste(head(unique(sample_ids[duplicated(sample_ids)]), 5), collapse = ", "))
}
rownames(samples) <- sample_ids

# Model definition: optional explicit formula / coefficient / contrast /
# reference_levels from config$models[] (passed as --model-spec-b64); otherwise
# derive the design formula from the model name as before (single predictor or
# "A + B" for multi-predictor legacy models).
formula_explicit <- spec_text(model_spec$formula)
coef_explicit <- spec_text(model_spec$coefficient)
contrast_raw <- model_spec$contrast
if (is.list(contrast_raw) && is.null(names(contrast_raw)) && length(contrast_raw) == 3L) {
  contrast_raw <- vapply(contrast_raw, function(x) as.character(x)[1], character(1))
}
if (is.list(contrast_raw) && !length(contrast_raw)) contrast_raw <- NULL
if (is.character(contrast_raw) && all(!nzchar(trimws(contrast_raw)))) contrast_raw <- NULL
if (!is.null(contrast_raw) && !(is.list(contrast_raw) || (is.character(contrast_raw) && length(contrast_raw) == 3L))) {
  stop("Model '", model, "': invalid `contrast` specification; expected {factor, numerator, denominator} or a 3-item list")
}
if (!is.null(coef_explicit) && !is.null(contrast_raw)) {
  stop("Model '", model, "': specify either `coefficient` or `contrast`, not both")
}
ref_levels_raw <- model_spec$reference_levels
if (is.null(ref_levels_raw)) ref_levels_raw <- list()
if (length(ref_levels_raw) > 0) {
  if (!is.list(ref_levels_raw) || is.null(names(ref_levels_raw)) || any(!nzchar(names(ref_levels_raw)))) {
    stop("Model '", model, "': `reference_levels` must be a mapping predictor -> reference level")
  }
  ref_levels <- lapply(ref_levels_raw, function(x) as.character(x)[1])
  names(ref_levels) <- names(ref_levels_raw)
} else {
  ref_levels <- list()
}

rewrite_formula_expr <- function(expr, map) {
  if (is.symbol(expr)) {
    nm <- as.character(expr)
    if (nm %in% names(map)) return(as.name(map[[nm]]))
    return(expr)
  }
  if (is.call(expr)) {
    for (i in seq_along(expr)) {
      if (i == 1L) next
      ei <- tryCatch(expr[[i]], error = function(e) NULL)
      if (is.null(ei) || identical(ei, quote(expr = ))) next
      expr[[i]] <- rewrite_formula_expr(ei, map)
    }
  }
  expr
}

formula_input <- NULL
if (!is.null(formula_explicit)) {
  fstr <- formula_explicit
  if (!startsWith(fstr, "~")) fstr <- paste("~", fstr)
  formula_input <- tryCatch(as.formula(fstr), error = function(e) stop("Invalid formula for model '", model, "': ", conditionMessage(e)))
  if (attr(terms(formula_input), "response") != 0L) {
    stop("Model '", model, "': formula must not contain a response variable (use e.g. '~ treatment + age')")
  }
  predictors <- unique(all.vars(formula_input))
  formula_source <- "config"
  if (!length(predictors) || any(predictors == ".")) {
    stop("Model '", model, "': formula must reference explicit predictor columns")
  }
  design_formula_display <- fstr
} else {
  model_clean <- gsub("~", "", model, fixed = TRUE)
  predictors <- trimws(strsplit(model_clean, "+", fixed = TRUE)[[1]])
  predictors <- unique(predictors[nzchar(predictors)])
  if (!length(predictors)) stop("Model '", model, "' has no predictors")
  formula_source <- "derived"
  display_pred <- vapply(predictors, function(p) if (identical(make.names(p), p)) p else bt(p), character(1))
  design_formula_display <- paste("~", paste(display_pred, collapse = " + "))
}
if (!length(predictors)) stop("Model '", model, "' has no predictors")
missing_preds <- setdiff(predictors, colnames(samples))
if (length(missing_preds)) {
  stop("Predictor(s) not found in sample table: ", paste(missing_preds, collapse = ", "))
}
unknown_ref <- setdiff(names(ref_levels), predictors)
if (length(unknown_ref)) {
  stop("Model '", model, "': reference_levels refers to predictor(s) not in the model: ",
       paste(unknown_ref, collapse = ", "))
}

# Model matrices / DESeq2 require syntactically valid column names.  Map raw
# sample-table predictor names to safe names for modeling while keeping the
# original names in the design summary / manifest.
safe_predictors <- make.names(predictors, unique = TRUE)
predictor_safe <- stats::setNames(safe_predictors, predictors)
if (!is.null(formula_input)) {
  rhs <- rewrite_formula_expr(formula_input[[length(formula_input)]], predictor_safe)
  design_formula <- eval(call("~", rhs))
} else {
  design_formula <- as.formula(paste("~", paste(safe_predictors, collapse = " + ")))
}

contrast_factor <- contrast_num <- contrast_den <- NULL
contrast_factor_safe <- NULL
if (!is.null(contrast_raw)) {
  if (is.list(contrast_raw) && !is.null(names(contrast_raw))) {
    contrast_factor <- spec_text(contrast_raw$factor)
    contrast_num <- spec_text(contrast_raw$numerator)
    contrast_den <- spec_text(contrast_raw$denominator)
  } else if (is.character(contrast_raw) && length(contrast_raw) == 3L) {
    contrast_factor <- spec_text(contrast_raw[1])
    contrast_num <- spec_text(contrast_raw[2])
    contrast_den <- spec_text(contrast_raw[3])
  }
  if (any(vapply(list(contrast_factor, contrast_num, contrast_den), is.null, logical(1)))) {
    stop("Model '", model, "': `contrast` must define factor, numerator and denominator")
  }
  if (!(contrast_factor %in% predictors)) {
    stop("Model '", model, "': contrast factor '", contrast_factor, "' is not a model predictor")
  }
  if (identical(contrast_num, contrast_den)) {
    stop("Model '", model, "': contrast numerator and denominator must differ")
  }
  tlabels <- attr(terms(design_formula), "term.labels")
  if (any(grepl(":", tlabels, fixed = TRUE))) {
    stop("Model '", model, "': explicit factor `contrast` is not supported with interaction terms; use `coefficient` or a main-effects formula")
  }
  contrast_factor_safe <- predictor_safe[[contrast_factor]]
}

cpm_file <- file.path(results_abs, "CPMs.tsv")
legacy_cpm_available <- isTRUE(org$legacy) && file.exists(cpm_file)
if (legacy_cpm_available) {
  header_line <- readLines(cpm_file, n = 1)
  cpm_header_fields <- trimws(gsub('^"|"$', "", strsplit(header_line, "\t", fixed = TRUE)[[1]]))
  if (anyNA(cpm_header_fields) || any(!nzchar(cpm_header_fields))) {
    stop("CPMs.tsv contains empty or NA sample IDs in header: ", cpm_file)
  }
  dup_cpm_samples <- unique(cpm_header_fields[duplicated(cpm_header_fields)])
  if (length(dup_cpm_samples)) {
    stop("Duplicate/ambiguous sample IDs in CPMs.tsv: ", paste(dup_cpm_samples, collapse = ", "))
  }
  sample_candidates <- cpm_header_fields
  missing_samples <- setdiff(sample_candidates, rownames(samples))
  if (length(missing_samples)) {
    stop("Samples from CPMs.tsv not found in sample table: ", paste(head(missing_samples), collapse = ", "))
  }
} else {
  sample_candidates <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
}

meta <- samples[sample_candidates, predictors, drop = FALSE]
for (cn in names(meta)) {
  v <- meta[[cn]]
  if (is.character(v)) {
    v <- trimws(v)
    v[v == ""] <- NA_character_
    meta[[cn]] <- v
  } else if (is.numeric(v) && any(!is.finite(v) & !is.na(v))) {
    stop("Predictor '", cn, "' contains NaN/Inf values")
  }
}
keep <- complete.cases(meta)
if (sum(keep) < 2) stop("Not enough samples with complete predictor values")
meta <- meta[keep, , drop = FALSE]
log_msg("modern_de", sprintf("Samples used: %d (dropped %d with NA predictors)", nrow(meta), sum(!keep)))

# Coerce predictor types and validate the design before fitting any model.
# Factor predictors use alphabetical levels by default (or the reference level
# configured in `reference_levels`); numeric predictors (incl. 0/1) are scaled
# by range (like legacy Normalize.predictors) so coefficients correspond to
# the full observed range.
factor_preds <- intersect(unique(c(names(ref_levels), contrast_factor)), predictors)
meta2 <- as.data.frame(meta, check.names = FALSE)
colnames(meta2) <- safe_predictors
predictor_info <- list()
for (i in seq_along(predictors)) {
  p <- predictors[i]
  sp <- safe_predictors[i]
  v <- meta[[p]]
  if (p %in% factor_preds) {
    ch <- trimws(as.character(v))
    vals <- sort(unique(ch[!is.na(ch)]))
    if (length(vals) < 2L) {
      stop("Predictor '", p, "' is constant (levels: ", paste(vals, collapse = ", "), "); design is not estimable")
    }
    ref <- if (p %in% names(ref_levels)) ref_levels[[p]] else NULL
    if (!is.null(ref) && !(ref %in% vals)) {
      stop("Reference level '", ref, "' for predictor '", p, "' not found among observed levels: ",
           paste(vals, collapse = ", "))
    }
    lv <- if (!is.null(ref)) c(ref, setdiff(vals, ref)) else vals
    meta2[[sp]] <- factor(ch, levels = lv)
    predictor_info[[p]] <- list(type = "factor", levels = as.list(lv),
                                reference = if (is.null(ref)) lv[1] else ref)
  } else if (is.character(v) || is.factor(v)) {
    ch <- trimws(as.character(v))
    vals <- sort(unique(ch[!is.na(ch)]))
    if (length(vals) < 2L) {
      stop("Predictor '", p, "' is constant (levels: ", paste(vals, collapse = ", "), "); design is not estimable")
    }
    meta2[[sp]] <- factor(ch, levels = vals)
    predictor_info[[p]] <- list(type = "factor", levels = as.list(vals), reference = vals[1])
  } else {
    num <- as.numeric(v)
    if (any(!is.finite(num))) stop("Predictor '", p, "' contains non-finite values")
    u <- unique(num)
    if (length(u) < 2L) {
      stop("Predictor '", p, "' is constant (", u[1], "); design is not estimable")
    }
    rng <- diff(range(num))
    meta2[[sp]] <- if (is.finite(rng) && rng > 0) num / rng else num
    predictor_info[[p]] <- list(type = "numeric", range = as.list(range(num)))
  }
}
design_formula_str <- design_formula_display
design_formula_used <- paste(deparse(design_formula, width.cutoff = 500L), collapse = "")
design <- model.matrix(design_formula, data = meta2)
if (anyNA(design)) stop("Design matrix contains missing values for model '", model, "'")
if (!("(Intercept)" %in% colnames(design))) {
  stop("Model '", model, "': formula must include an intercept (e.g. '~ treatment + age')")
}
design_rank <- qr(design)$rank
if (design_rank < ncol(design)) {
  stop(sprintf("Design matrix is rank-deficient for model '%s' (rank %d < %d columns: %s). Check for constant/collinear/aliased predictors.",
               model, design_rank, ncol(design), paste(colnames(design), collapse = ", ")))
}
non_int_cols <- setdiff(colnames(design), "(Intercept)")

two_sample_mode <- nrow(meta2) < 3L
if (two_sample_mode) {
  if (nrow(meta2) != 2L) {
    stop("Not enough samples with complete predictor values (need >=3, or exactly 2 samples for log2FC-only mode)")
  }
  if (length(predictors) != 1L) {
    stop("Two-sample log2FC-only mode supports a single predictor; model '", model,
         "' has predictors: ", paste(predictors, collapse = ", "))
  }
  if (!is.null(contrast_raw) && !identical(contrast_factor, predictors[1])) {
    stop("Model '", model, "': contrast factor does not match the single predictor")
  }
  if (length(unique(as.character(meta2[[safe_predictors[1]]]))) != 2L) {
    stop("Two-sample log2FC-only mode requires exactly 2 distinct groups (1 sample each)")
  }
  log_msg("modern_de", "Only 2 samples (1 per group): descriptive log2FC-only mode (no p-values; DESeq2/limma skipped)")
}

# Resolve the tested effect explicitly.  A model with one non-intercept
# coefficient is unambiguous; models with several coefficients must declare
# `coefficient` or `contrast` in config so the tested effect is not chosen
# implicitly (e.g. "last coefficient").
contrast_info <- NULL
contrast_vec <- NULL
coef_col <- NULL
effect_description <- NULL
if (!is.null(contrast_raw)) {
  f <- contrast_factor; f_safe <- contrast_factor_safe; num <- contrast_num; den <- contrast_den
  if (!is.factor(meta2[[f_safe]])) {
    stop("Model '", model, "': predictor '", f, "' used in factor contrast must be categorical")
  }
  lv <- levels(meta2[[f_safe]])
  if (!(num %in% lv)) {
    stop("Contrast numerator level '", num, "' not found in predictor '", f, "' levels: ",
         paste(lv, collapse = ", "))
  }
  if (!(den %in% lv)) {
    stop("Contrast denominator level '", den, "' not found in predictor '", f, "' levels: ",
         paste(lv, collapse = ", "))
  }
  tmpl <- meta2[1, , drop = FALSE]
  row_num <- tmpl; row_num[[f_safe]] <- factor(num, levels = lv)
  row_den <- tmpl; row_den[[f_safe]] <- factor(den, levels = lv)
  X2 <- model.matrix(design_formula, data = rbind(row_num, row_den))
  if (!all(colnames(design) %in% colnames(X2))) {
    stop("Failed to align design columns when building contrast vector for model '", model, "'")
  }
  cv <- X2[1, colnames(design)] - X2[2, colnames(design)]
  names(cv) <- colnames(design)
  if (anyNA(cv)) stop("Failed to build contrast vector for model '", model, "'")
  if (all(abs(cv) < 1e-12)) {
    stop("Contrast '", num, "' vs '", den, "' for '", f, "' yields a zero contrast vector")
  }
  contrast_vec <- cv
  contrast_info <- list(factor = f, numerator = num, denominator = den)
  effect_description <- sprintf("%s: %s vs %s", f, num, den)
} else if (!is.null(coef_explicit)) {
  if (!(coef_explicit %in% non_int_cols)) {
    stop("Coefficient '", coef_explicit, "' not found in design matrix for model '", model,
         "'. Available non-intercept coefficients: ", paste(non_int_cols, collapse = ", "))
  }
  coef_col <- coef_explicit
  effect_description <- sprintf("coefficient '%s'", coef_col)
} else {
  if (length(non_int_cols) != 1L) {
    stop(sprintf(paste0("Model '%s' has %d coefficients (%s); the tested effect is ambiguous. ",
                        "Specify `coefficient` or `contrast` explicitly in the model entry in config/config.yaml."),
                 model, length(non_int_cols), paste(non_int_cols, collapse = ", ")))
  }
  coef_col <- non_int_cols[1]
  effect_description <- sprintf("coefficient '%s'", coef_col)
}
log_msg("modern_de", sprintf("Design: %s | effect: %s", design_formula_str, effect_description))

use_samples <- rownames(meta2)
counts_cfg <- args[["counts-dir"]]
counts_suffix <- args[["counts-suffix"]]
counts_table <- args[["counts-table"]]
merge_sep <- normalize_merge_separator(args[["merge-separator"]], default = ",")
fractional_policy <- normalize_fractional_policy(args[["fractional-policy"]])

read_counts_full <- function(samples_keep) {
  read_counts_validated(
    samples_keep, root,
    counts_dir = counts_cfg,
    counts_suffix = counts_suffix,
    counts_table = counts_table,
    merge_sep = merge_sep,
    fractional_policy = fractional_policy,
    context = "modern_de"
  )
}

counts_full <- read_counts_full(use_samples)
counts_validation <- attr(counts_full, "counts_validation")
if (is.null(counts_validation)) {
  counts_validation <- list(fractional_counts = list(policy = fractional_policy, n_affected = 0L,
                                                     action = "none", examples = list()))
}
counts_validation$merge_separator <- merge_sep
counts_validation$merge_precedence <- "direct_file_over_merged_parts"
fc <- counts_validation$fractional_counts
if (!is.null(fc) && isTRUE(as.integer(fc$n_affected) > 0L)) {
  log_msg("modern_de", sprintf("Fractional counts: policy=%s, affected=%d of %d values (rounded/recorded)",
                               fc$policy, fc$n_affected, fc$n_values))
}
log_msg("modern_de", sprintf("Counts matrix validated: %d genes x %d samples (no NA/zero-filled values; merge_separator=%s)",
                             nrow(counts_full), ncol(counts_full),
                             if (nzchar(merge_sep)) paste0("'", merge_sep, "'") else "disabled"))
cpm_mat <- NULL
legacy_cpm_alignment <- NULL
if (legacy_cpm_available) {
  dt <- data.table::fread(cpm_file, sep = "\t", header = FALSE, skip = 1, data.table = FALSE,
                          check.names = FALSE, showProgress = FALSE)
  if (ncol(dt) == length(cpm_header_fields) + 1L) {
    genes_cpm <- as.character(dt[[1]])
    cpm_mat <- as.matrix(dt[, -1, drop = FALSE])
    cpm_cols <- cpm_header_fields
  } else if (ncol(dt) == length(cpm_header_fields)) {
    genes_cpm <- as.character(dt[[1]])
    cpm_mat <- as.matrix(dt[, -1, drop = FALSE])
    cpm_cols <- cpm_header_fields[-1]
  } else {
    stop(sprintf("Unexpected CPMs.tsv layout: %d columns vs %d header fields",
                 ncol(dt), length(cpm_header_fields)))
  }
  rownames(cpm_mat) <- genes_cpm
  colnames(cpm_mat) <- cpm_cols
  storage.mode(cpm_mat) <- "double"
  aligned <- align_legacy_cpm(cpm_mat, counts_full, use_samples, cpm_file = cpm_file)
  cpm_mat <- aligned$cpm_mat
  counts_mat <- aligned$counts_mat
  legacy_cpm_alignment <- aligned$alignment
  log_msg("modern_de", sprintf(
    "Using legacy Prepare CPMs.tsv (%d genes) for %s; extra raw genes filtered: %d%s",
    nrow(cpm_mat), org$code, legacy_cpm_alignment$n_extra_raw_genes_filtered,
    if (legacy_cpm_alignment$n_extra_raw_genes_filtered > 0)
      paste0(" (e.g. ", paste(unlist(legacy_cpm_alignment$extra_raw_genes_examples[1:min(5, length(legacy_cpm_alignment$extra_raw_genes_examples))]), collapse = ", "), ")")
    else ""))
} else {
  # Organism-independent path: filter genes and compute CPMs from raw counts.
  keep_genes <- rep(TRUE, nrow(counts_full))
  if (two_sample_mode) {
    keep_genes <- rowSums(counts_full) >= 10
  } else if (requireNamespace("edgeR", quietly = TRUE)) {
    keep_genes <- tryCatch(edgeR::filterByExpr(counts_full, design = design),
                           error = function(e) NULL)
    if (is.null(keep_genes) || !is.logical(keep_genes) || length(keep_genes) != nrow(counts_full)) {
      keep_genes <- rep(TRUE, nrow(counts_full))
    }
  }
  if (!any(keep_genes)) keep_genes <- rowSums(counts_full) > 0
  counts_work <- counts_full[keep_genes, , drop = FALSE]
  if (requireNamespace("edgeR", quietly = TRUE)) {
    cpm_mat <- edgeR::cpm(counts_work, log = FALSE)
  } else {
    lib <- pmax(colSums(counts_work), 1)
    cpm_mat <- sweep(counts_work, 2, lib, "/") * 1e6
  }
  counts_mat <- counts_work
  cpm_out <- data.frame(gene_id = rownames(cpm_mat), as.data.frame(cpm_mat, check.names = FALSE),
                        check.names = FALSE)
  data.table::fwrite(cpm_out, out_file("cpm_matrix.tsv"), sep = "\t")
  log_msg("modern_de", sprintf("Computed CPM matrix from raw counts for %s: %d genes x %d samples (filterByExpr)",
                               org$code, nrow(cpm_mat), ncol(cpm_mat)))
}

# Drop genes with zero counts across used samples for count-based methods
nz <- rowSums(counts_mat) > 0
log_msg("modern_de", sprintf("Raw counts matrix: %d genes x %d samples (%d zero genes dropped)",
                             nrow(counts_mat), ncol(counts_mat), sum(!nz)))
counts_nz <- counts_mat[nz, , drop = FALSE]

# Annotation for output tables
ann <- tryCatch(load_modern_annotation(root, org), error = function(e) {
  warning("Annotation table unavailable: ", conditionMessage(e))
  NULL
})
add_annotation <- function(df, gene_col = "gene_id") {
  if (is.null(ann) || !nrow(df)) return(df)
  idx <- match(as.character(df[[gene_col]]), ann$gene_id)
  df$symbol <- ann$symbol[idx]
  df$biotype <- ann$biotype[idx]
  df
}

# ---- gene set collections (MSigDB for model animals, cached sets otherwise) --
msig_species_name <- function(sp) {
  key <- tolower(sp)
  if (key %in% c("human", "hsa")) return("human")
  if (key %in% c("mouse", "mmu")) return("mouse")
  if (key %in% c("rat", "rno")) return("rat")
  if (key %in% c("fly", "dme")) return("fly")
  "human"
}
get_msigdb_sets <- function(collection, species_name) {
  if (!isTRUE(org$msigdb)) stop("MSigDB is not applicable to this organism profile")
  cache_dir <- file.path(root, "resources", "cache", "msigdb")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_rds <- file.path(cache_dir, sprintf("msigdb_%s_%s.rds", msig_species_name(species), collection))
  if (file.exists(cache_rds)) return(readRDS(cache_rds))
  tab <- tryCatch(
    suppressMessages(suppressWarnings(
      msigdbr::msigdbr(species = msig_species_name(species), collection = collection)
    )),
    error = function(e) {
      stop(sprintf("msigdbr() failed for collection %s: %s", collection, conditionMessage(e)))
    }
  )
  tab <- as.data.frame(tab)
  if (!nrow(tab)) return(list())
  res <- list(genes = split(tab$ensembl_gene, tab$gs_name),
              symbols = split(tab$gene_symbol, tab$gs_name),
              source = tab)
  try(saveRDS(res, cache_rds), silent = TRUE)
  res
}

# Unified collection loader: cached TERM2GENE sets (plants/fungi/yeast and
# profile collections) or MSigDB (model animals only).  Returns genes keyed by
# term id plus optional readable names / symbols.
get_collection_sets <- function(collection, universe_genes) {
  coll <- load_gene_set_collection(root, org, collection)
  if (!is.null(coll)) {
    genes <- lapply(coll$terms, function(x) intersect(unique(x), universe_genes))
    names(genes) <- names(coll$terms)
    return(list(genes = genes, symbols = list(), names = coll$term_name,
                source = coll$file, kind = "cache"))
  }
  if (isTRUE(org$msigdb)) {
    raw <- get_msigdb_sets(collection, species)
    if (is.null(raw) || !length(raw$genes)) return(NULL)
    return(list(genes = raw$genes, symbols = raw$symbols, names = NULL,
                source = "msigdbr", kind = "msigdb"))
  }
  NULL
}

collection_status_rows <- list()
record_collection_status <- function(analysis, collection, status, n_sets = 0L,
                                     n_genes = 0L, source = "") {
  collection_status_rows[[length(collection_status_rows) + 1L]] <<- data.frame(
    analysis = analysis, collection = collection, n_sets = as.integer(n_sets),
    n_genes = as.integer(n_genes), status = status, source = source,
    stringsAsFactors = FALSE)
}

# ---- analysis outputs registry ----------------------------------------------
de_results_store <- list()
deseq2_coef_name <- NULL
deseq2_contrast_used <- NULL
deseq2_effect_label <- NULL
deseq2_shrinkage <- NULL
deseq2_output_file <- NULL
two_sample_groups <- NULL

# ---- two-sample descriptive log2FC (no replicates: no p-values) ---------------
two_sample_de <- NULL
if (two_sample_mode) {
  p <- predictors[1]
  p_safe <- safe_predictors[1]
  if (!is.null(contrast_info)) {
    grp1 <- contrast_info$denominator; grp2 <- contrast_info$numerator
    raw_ch <- trimws(as.character(meta[[p]]))
    i1 <- which(raw_ch == grp1); i2 <- which(raw_ch == grp2)
  } else if (is.factor(meta2[[p_safe]])) {
    lv <- levels(meta2[[p_safe]])
    grp1 <- lv[1]; grp2 <- lv[2]
    i1 <- which(meta2[[p_safe]] == lv[1]); i2 <- which(meta2[[p_safe]] == lv[2])
  } else {
    u <- sort(unique(meta[[p]]))
    grp1 <- as.character(u[1]); grp2 <- as.character(u[2])
    i1 <- which(meta[[p]] == u[1]); i2 <- which(meta[[p]] == u[2])
  }
  if (length(i1) != 1L || length(i2) != 1L) {
    stop("Two-sample log2FC-only mode requires exactly one sample per group")
  }
  s1 <- rownames(meta2)[i1]; s2 <- rownames(meta2)[i2]
  if (requireNamespace("edgeR", quietly = TRUE)) {
    cpm_two <- edgeR::cpm(counts_nz, log = FALSE)
  } else {
    lib <- pmax(colSums(counts_nz), 1)
    cpm_two <- sweep(counts_nz, 2, lib, "/") * 1e6
  }
  lfc <- log2((cpm_two[, s2] + 1) / (cpm_two[, s1] + 1))
  de_two <- data.frame(
    gene_id = rownames(counts_nz),
    baseMean = rowMeans(counts_nz),
    log2FoldChange = unname(lfc),
    lfcSE = NA_real_, stat = NA_real_, pvalue = NA_real_, padj = NA_real_,
    log2FoldChange_MLE = unname(lfc),
    stringsAsFactors = FALSE
  )
  de_two <- add_annotation(de_two)
  de_two <- de_two[order(-abs(de_two$log2FoldChange)), , drop = FALSE]
  fwrite(de_two, out_file("de_log2fc_only.tsv"), sep = "\t")
  p_ts <- ggplot2::ggplot(de_two[is.finite(de_two$baseMean) & is.finite(de_two$log2FoldChange), , drop = FALSE],
                          ggplot2::aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    ggplot2::geom_point(size = 0.6, alpha = 0.6, colour = "grey35") +
    ggplot2::geom_hline(yintercept = c(-1, 1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    ggplot2::labs(x = "log10(baseMean + 1)", y = "log2 fold change",
                  title = sprintf("%s: log2FC only (2 samples, 1 vs 1)", model),
                  subtitle = sprintf("%s vs %s; p-values not computed (no replicates)", grp2, grp1)) +
    ggplot2::theme_bw(base_size = 11)
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(out_file(file.path("plots", paste0("log2fc_only.", ext))), p_ts,
                    width = 7.5, height = 5.5, dpi = if (ext == "png") 150 else 300)
  }
  log_msg("modern_de", sprintf("Two-sample log2FC table saved: %d genes (%s vs %s; no p-values)",
                               nrow(de_two), grp2, grp1))
  two_sample_de <- de_two
  two_sample_groups <- list(denominator = grp1, numerator = grp2)
  effect_description <- sprintf("descriptive log2FC: %s vs %s (no p-values)", grp2, grp1)
  if (has_feature("fgsea")) record_collection_status("fgsea", "all", "skipped (two-sample log2FC-only mode)")
  if (any(c("gsva", "ssgsea") %in% features)) record_collection_status("gsva", "all", "skipped (two-sample log2FC-only mode)")
}

resolve_deseq_effect <- function(rn) {
  rn_nonint <- setdiff(rn, "Intercept")
  if (!is.null(contrast_info)) {
    f_raw <- contrast_info$factor; f_safe <- contrast_factor_safe
    num <- contrast_info$numerator; den <- contrast_info$denominator
    cand <- rn_nonint[startsWith(rn_nonint, paste0(f_safe, "_")) &
                        endsWith(rn_nonint, paste0("_", num, "_vs_", den))]
    if (length(cand) == 1L) {
      return(list(mode = "name", name = cand, label = cand, sign = 1,
                  contrast = c(f_safe, num, den)))
    }
    cand_rev <- rn_nonint[startsWith(rn_nonint, paste0(f_safe, "_")) &
                            endsWith(rn_nonint, paste0("_", den, "_vs_", num))]
    if (length(cand_rev) == 1L) {
      return(list(mode = "name", name = cand_rev,
                  label = paste0(f_raw, ":", num, "_vs_", den), sign = -1,
                  contrast = c(f_safe, num, den)))
    }
    return(list(mode = "contrast", contrast = c(f_safe, num, den),
                label = paste0(f_raw, ":", num, "_vs_", den), sign = 1))
  }
  if (!is.null(coef_col)) {
    if (coef_col %in% rn_nonint) {
      return(list(mode = "name", name = coef_col, label = coef_col, sign = 1))
    }
    for (i in seq_along(predictors)) {
      p_raw <- predictors[i]
      p_safe <- safe_predictors[i]
      if (!is.factor(meta2[[p_safe]])) next
      lv <- levels(meta2[[p_safe]])
      if (length(lv) < 2L) next
      mmf <- model.matrix(as.formula(paste("~", p_safe)), data = meta2)
      cnames <- setdiff(colnames(mmf), "(Intercept)")
      idx <- match(coef_col, cnames)
      if (!is.na(idx) && idx <= length(lv) - 1L) {
        lev <- lv[idx + 1L]; ref <- lv[1]
        cand <- rn_nonint[startsWith(rn_nonint, paste0(p_safe, "_")) &
                            endsWith(rn_nonint, paste0("_", lev, "_vs_", ref))]
        if (length(cand) == 1L) {
          return(list(mode = "name", name = cand, label = cand, sign = 1))
        }
        return(list(mode = "contrast", contrast = c(p_safe, lev, ref),
                    label = paste0(p_raw, ":", lev, "_vs_", ref), sign = 1))
      }
    }
    stop("Cannot map coefficient '", coef_col, "' to a DESeq2 results name for model '", model,
         "'. Available DESeq2 coefficients: ", paste(rn_nonint, collapse = ", "),
         ". Use `contrast: {factor: ..., numerator: ..., denominator: ...}` in config.")
  }
  if (length(rn_nonint) != 1L) {
    stop("DESeq2: tested coefficient is ambiguous (", paste(rn_nonint, collapse = ", "),
         "); specify `coefficient` or `contrast` in config")
  }
  list(mode = "name", name = rn_nonint[1], label = rn_nonint[1], sign = 1)
}

# ---- DESeq2 ------------------------------------------------------------------
if (has_feature("deseq2") && !two_sample_mode) {
  log_msg("modern_de", "Running DESeq2 (requested LFC shrinkage: apeglm) ...")
  t0 <- Sys.time()
  suppressPackageStartupMessages({ library(DESeq2); library(apeglm) })
  dds <- DESeqDataSetFromMatrix(countData = counts_nz, colData = meta2, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  rn <- resultsNames(dds)
  eff <- resolve_deseq_effect(rn)
  deseq2_effect_label <- eff$label
  eff_sign <- if (!is.null(eff$sign)) eff$sign else 1
  requested_shrinkage <- "apeglm"
  if (identical(eff$mode, "name")) {
    deseq2_coef_name <- eff$name
    deseq2_contrast_used <- if (!is.null(eff$contrast)) eff$contrast else NULL
    # For explicit contrasts use results(contrast=...) so direction matches the
    # requested contrast even when an equivalent coefficient is used with -1.
    res_mle <- if (!is.null(contrast_info) && !is.null(eff$contrast)) {
      results(dds, contrast = eff$contrast, alpha = 0.05)
    } else {
      results(dds, name = eff$name, alpha = 0.05)
    }
    shrink_failed <- NULL
    res_shr <- tryCatch(
      suppressMessages(lfcShrink(dds, coef = eff$name, type = "apeglm", quiet = TRUE)),
      error = function(e) {
        shrink_failed <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(res_shr)) {
      if (eff_sign < 0) res_shr$log2FoldChange <- -res_shr$log2FoldChange
      deseq2_shrinkage <- list(
        requested = requested_shrinkage,
        actual = "apeglm",
        applied = TRUE,
        estimate = "apeglm-shrunk log2FC",
        method_label = "DESeq2 + apeglm",
        reason = NULL,
        fallback = FALSE,
        coefficient_used = eff$name,
        coefficient_sign = eff_sign,
        contrast_used = if (!is.null(eff$contrast)) as.list(eff$contrast) else NULL
      )
    } else {
      reason <- sprintf("apeglm lfcShrink(coef='%s') failed: %s", eff$name, shrink_failed)
      warning(reason, "; using MLE log2FC")
      res_shr <- res_mle
      deseq2_shrinkage <- list(
        requested = requested_shrinkage,
        actual = "MLE",
        applied = FALSE,
        estimate = "MLE log2FC (unshrunken)",
        method_label = "DESeq2 (MLE log2FC; apeglm failed)",
        reason = reason,
        fallback = TRUE,
        coefficient_used = eff$name,
        coefficient_sign = eff_sign,
        contrast_used = if (!is.null(eff$contrast)) as.list(eff$contrast) else NULL
      )
    }
  } else {
    deseq2_coef_name <- NULL
    deseq2_contrast_used <- eff$contrast
    res_mle <- results(dds, contrast = eff$contrast, alpha = 0.05)
    # apeglm requires a single named coefficient (`coef=`); an explicit contrast
    # without an equivalent coefficient cannot be shrunk with apeglm.  Record
    # the actual MLE estimate honestly instead of labeling it as apeglm.
    cvec <- as.character(eff$contrast)
    reason <- sprintf(paste0(
      "contrast %s:%s_vs_%s has no equivalent single DESeq2 coefficient; ",
      "apeglm lfcShrink requires coef= and does not support arbitrary contrast vectors. ",
      "Using unshrunken MLE log2FoldChange."),
      cvec[1], cvec[2], cvec[3])
    warning(reason)
    res_shr <- res_mle
    deseq2_shrinkage <- list(
      requested = requested_shrinkage,
      actual = "MLE",
      applied = FALSE,
      estimate = "MLE log2FC (unshrunken)",
      method_label = "DESeq2 (MLE log2FC; no equivalent apeglm coef)",
      reason = reason,
      fallback = TRUE,
      coefficient_used = NULL,
      contrast_used = as.list(eff$contrast)
    )
  }
  deseq2_output_file <- if (isTRUE(deseq2_shrinkage$applied)) {
    "de_deseq2_apeglm.tsv"
  } else {
    "de_deseq2_mle.tsv"
  }
  deseq2_shrinkage$output_file <- deseq2_output_file
  de_deseq2 <- data.frame(
    gene_id = rownames(res_mle),
    baseMean = res_mle$baseMean,
    log2FoldChange = res_shr$log2FoldChange,
    lfcSE = res_shr$lfcSE,
    stat = res_mle$stat,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    log2FoldChange_MLE = res_mle$log2FoldChange,
    stringsAsFactors = FALSE
  )
  de_deseq2 <- add_annotation(de_deseq2)
  de_deseq2 <- de_deseq2[order(is.na(de_deseq2$padj), de_deseq2$padj), , drop = FALSE]
  fwrite(de_deseq2, out_file(deseq2_output_file), sep = "\t")
  de_results_store[["deseq2"]] <- de_deseq2
  log_msg("modern_de", sprintf(
    "DESeq2 done in %.1f sec (%d genes, %d padj<0.05; effect: %s; LFC estimate: %s [requested shrink: %s])",
    as.numeric(difftime(Sys.time(), t0, units = "secs")),
    nrow(de_deseq2), sum(de_deseq2$padj < 0.05, na.rm = TRUE), eff$label,
    deseq2_shrinkage$estimate, deseq2_shrinkage$requested))
  if (!isTRUE(deseq2_shrinkage$applied)) {
    log_msg("modern_de", sprintf("DESeq2 fallback reason: %s; output table: %s",
                                 deseq2_shrinkage$reason, deseq2_output_file))
  }
}

# ---- limma-voom / limma-trend ------------------------------------------------
apply_limma_effect <- function(fit, trend = FALSE) {
  if (!is.null(contrast_vec)) {
    cm <- matrix(contrast_vec, ncol = 1L, dimnames = list(names(contrast_vec), "contrast"))
    fit <- contrasts.fit(fit, cm)
    fit <- eBayes(fit, trend = isTRUE(trend), robust = TRUE)
    topTable(fit, coef = 1L, number = Inf, sort.by = "none")
  } else {
    fit <- eBayes(fit, trend = isTRUE(trend), robust = TRUE)
    topTable(fit, coef = coef_col, number = Inf, sort.by = "none")
  }
}
if ((has_feature("limma_voom") || has_feature("limma_trend")) && !two_sample_mode) {
  suppressPackageStartupMessages({ library(limma); library(edgeR) })
  dge <- DGEList(counts = counts_nz)
  dge <- calcNormFactors(dge, method = "TMM")
  limma_effect_label <- if (!is.null(contrast_info)) {
    paste0(contrast_info$factor, ":", contrast_info$numerator, "_vs_", contrast_info$denominator)
  } else coef_col
  if (has_feature("limma_voom")) {
    log_msg("modern_de", "Running limma-voom ...")
    t0 <- Sys.time()
    v <- voom(dge, design, plot = FALSE)
    fit <- lmFit(v, design)
    tt <- apply_limma_effect(fit, trend = FALSE)
    de_voom <- data.frame(gene_id = rownames(tt), AveExpr = tt$AveExpr,
                          logFC = tt$logFC, t = tt$t, pvalue = tt$P.Value,
                          padj = tt$adj.P.Val, B = tt$B, stringsAsFactors = FALSE)
    de_voom <- add_annotation(de_voom)
    de_voom <- de_voom[order(is.na(de_voom$padj), de_voom$padj), , drop = FALSE]
    fwrite(de_voom, out_file("de_limma_voom.tsv"), sep = "\t")
    de_results_store[["limma_voom"]] <- de_voom
    log_msg("modern_de", sprintf("limma-voom done in %.1f sec (%d padj<0.05; effect: %s)",
                                 as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                 sum(de_voom$padj < 0.05, na.rm = TRUE), limma_effect_label))
  }
  if (has_feature("limma_trend")) {
    log_msg("modern_de", "Running limma-trend ...")
    t0 <- Sys.time()
    logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
    fit_t <- lmFit(logcpm, design)
    tt <- apply_limma_effect(fit_t, trend = TRUE)
    de_trend <- data.frame(gene_id = rownames(tt), AveExpr = tt$AveExpr,
                           logFC = tt$logFC, t = tt$t, pvalue = tt$P.Value,
                           padj = tt$adj.P.Val, B = tt$B, stringsAsFactors = FALSE)
    de_trend <- add_annotation(de_trend)
    de_trend <- de_trend[order(is.na(de_trend$padj), de_trend$padj), , drop = FALSE]
    fwrite(de_trend, out_file("de_limma_trend.tsv"), sep = "\t")
    de_results_store[["limma_trend"]] <- de_trend
    log_msg("modern_de", sprintf("limma-trend done in %.1f sec (%d padj<0.05; effect: %s)",
                                 as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                 sum(de_trend$padj < 0.05, na.rm = TRUE), limma_effect_label))
  }
}

# ---- volcano / MA plots ------------------------------------------------------
if (has_feature("plots") && !two_sample_mode && length(de_results_store)) {
  suppressPackageStartupMessages(library(ggrepel))
  plot_one <- function(df, lfc_col, p_col, x_lab, method) {
    d <- data.frame(lfc = df[[lfc_col]], padj = df[[p_col]], gene = df$gene_id,
                    symbol = if ("symbol" %in% names(df)) df$symbol else NA,
                    stringsAsFactors = FALSE)
    d <- d[is.finite(d$lfc) & !is.na(d$padj), , drop = FALSE]
    d$neg_log10_padj <- -log10(pmax(d$padj, .Machine$double.xmin))
    thr_lfc <- 1
    d$status <- ifelse(d$padj < 0.05 & d$lfc > thr_lfc, "Up",
                       ifelse(d$padj < 0.05 & d$lfc < -thr_lfc, "Down", "NS"))
    d$label <- ifelse(!is.na(d$symbol) & nzchar(d$symbol), d$symbol, d$gene)
    top <- d[order(d$padj), , drop = FALSE]
    top <- head(top[top$status != "NS", , drop = FALSE], 10)
    p <- ggplot(d, aes(x = lfc, y = neg_log10_padj, color = status)) +
      geom_point(size = 0.9, alpha = 0.7) +
      scale_color_manual(values = c(Up = "#d62728", Down = "#1f77b4", NS = "grey65")) +
      geom_vline(xintercept = c(-thr_lfc, thr_lfc), linetype = "dashed", color = "grey40", linewidth = 0.3) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.3) +
      labs(x = x_lab, y = "-log10(FDR)", color = NULL,
           title = sprintf("%s: %s", model, method)) +
      theme_bw(base_size = 11) +
      theme(legend.position = "top")
    if (nrow(top)) {
      p <- p + geom_text_repel(data = top, aes(label = label), size = 3,
                               max.overlaps = 20, show.legend = FALSE)
    }
    for (ext in c("png", "pdf")) {
      fn <- sprintf("volcano_%s.%s", method, ext)
      ggsave(out_file(file.path("plots", fn)), p,
             width = 7.5, height = 6, dpi = if (ext == "png") 150 else 300)
    }
    if ("baseMean" %in% names(df) || "AveExpr" %in% names(df)) {
      xval <- if ("baseMean" %in% names(df)) log10(df$baseMean + 1) else df$AveExpr
      d2 <- data.frame(x = xval, lfc = df[[lfc_col]])
      p2 <- ggplot(d2[is.finite(d2$x) & is.finite(d2$lfc), , drop = FALSE],
                   aes(x = x, y = lfc)) +
        geom_point(size = 0.7, alpha = 0.5, color = "grey30") +
        geom_hline(yintercept = 0, color = "red", linewidth = 0.4) +
        labs(x = if ("baseMean" %in% names(df)) "log10(baseMean + 1)" else "AveExpr",
             y = x_lab, title = sprintf("%s: %s (MA)", model, method)) +
        theme_bw(base_size = 11)
      for (ext in c("png", "pdf")) {
        fn <- sprintf("ma_%s.%s", method, ext)
        ggsave(out_file(file.path("plots", fn)), p2,
               width = 7.5, height = 5, dpi = if (ext == "png") 150 else 300)
      }
    }
  }
  if (!is.null(de_results_store$deseq2)) {
    deseq_lfc_xlab <- if (!is.null(deseq2_shrinkage) && isTRUE(deseq2_shrinkage$applied)) {
      "log2 fold change (apeglm-shrunk)"
    } else {
      "log2 fold change (MLE, unshrunken)"
    }
    plot_one(de_results_store$deseq2, "log2FoldChange", "padj", deseq_lfc_xlab, "deseq2")
  }
  if (!is.null(de_results_store$limma_voom)) {
    plot_one(de_results_store$limma_voom, "logFC", "padj", "log2 fold change (limma-voom)", "limma_voom")
  }
  if (!is.null(de_results_store$limma_trend)) {
    plot_one(de_results_store$limma_trend, "logFC", "padj", "log2 fold change (limma-trend)", "limma_trend")
  }
}

# Ranked statistic for GSEA: prefer limma-voom, else DESeq2.
rank_stats_ensg <- function() {
  if (!is.null(de_results_store$limma_voom)) {
    d <- de_results_store$limma_voom
    v <- setNames(d$t, d$gene_id)
  } else if (!is.null(de_results_store$deseq2)) {
    d <- de_results_store$deseq2
    v <- setNames(d$stat, d$gene_id)
  } else {
    return(NULL)
  }
  v <- v[is.finite(v)]
  v <- v[order(-abs(v))]
  v <- v[!duplicated(names(v))]
  sort(v, decreasing = TRUE)
}

# ---- fgsea -------------------------------------------------------------------
if (has_feature("fgsea") && !two_sample_mode) {
  suppressPackageStartupMessages(library(fgsea))
  stats <- rank_stats_ensg()
  if (is.null(stats) || length(stats) < 100) {
    warning("No suitable DE ranking available for fgsea; skipping")
  } else {
    for (gs in gene_set_collections) {
      log_msg("modern_de", sprintf("Running fgsea for collection %s ...", gs))
      sets_raw <- get_collection_sets(gs, names(stats))
      if (is.null(sets_raw) || !length(sets_raw$genes)) {
        warning("Collection not available for this organism: ", gs)
        record_collection_status("fgsea", gs, "skipped (collection not available)")
        next
      }
      sets <- lapply(sets_raw$genes, function(x) intersect(unique(x), names(stats)))
      sizes <- lengths(sets)
      min_sz <- if (identical(sets_raw$kind, "msigdb") || startsWith(gs, "go")) 15L else 5L
      sets <- sets[sizes >= min_sz & sizes <= 500]
      if (!length(sets)) {
        warning("No gene sets of suitable size in ", gs)
        record_collection_status("fgsea", gs, sprintf("skipped (no sets of size %d-500)", min_sz), 0L, 0L,
                                 if (is.null(sets_raw$source)) "" else sets_raw$source)
        next
      }
      set.seed(42)
      fg <- fgsea::fgsea(pathways = sets, stats = stats, minSize = min_sz, maxSize = 500,
                         eps = 0, nPermSimple = 10000)
      fg <- as.data.frame(fg)
      fg$pathway <- as.character(fg$pathway)
      fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
      if (identical(sets_raw$kind, "cache")) {
        pn <- unname(sets_raw$names[fg$pathway])
        fg$pathway_name <- ifelse(is.na(pn) | !nzchar(pn), fg$pathway, pn)
      } else {
        fg$pathway_name <- sub("^[A-Z0-9]+_", "", fg$pathway)
      }
      if (!is.null(ann) && length(sets_raw$symbols)) {
        idx <- match(fg$pathway, names(sets_raw$genes))
        sym <- vapply(sets_raw$symbols[names(sets_raw$genes)[idx]], function(x) paste(unique(x), collapse = ";"), character(1))
        fg$genes <- unname(sym)
      }
      fg <- fg[, c(intersect(c("pathway", "pathway_name"), names(fg)),
                   setdiff(names(fg), c("pathway", "pathway_name"))), drop = FALSE]
      fg <- fg[order(fg$padj, fg$pval), , drop = FALSE]
      fwrite(fg, out_file(sprintf("fgsea_%s.tsv", gsub("[^A-Za-z0-9]+", "_", gs))), sep = "\t")
      record_collection_status("fgsea", gs, "ok", length(sets), length(unique(unlist(sets))),
                               if (is.null(sets_raw$source)) "" else as.character(sets_raw$source))
      log_msg("modern_de", sprintf("fgsea %s: %d sets tested, %d padj<0.25", gs, nrow(fg), sum(fg$padj < 0.25, na.rm = TRUE)))
    }
  }
}

# ---- GSVA / ssGSEA -----------------------------------------------------------
if (any(c("gsva", "ssgsea") %in% features) && !two_sample_mode) {
  suppressPackageStartupMessages(library(GSVA))
  expr <- log2(cpm_mat[, rownames(meta2), drop = FALSE] + 1)
  for (gs in gene_set_collections) {
    sets_raw <- get_collection_sets(gs, rownames(expr))
    if (is.null(sets_raw) || !length(sets_raw$genes)) {
      record_collection_status("gsva", gs, "skipped (collection not available)")
      next
    }
    sets <- lapply(sets_raw$genes, function(x) intersect(unique(x), rownames(expr)))
    sizes <- lengths(sets)
    min_sz <- if (identical(sets_raw$kind, "msigdb") || startsWith(gs, "go")) 15L else 5L
    sets <- sets[sizes >= min_sz & sizes <= 500]
    if (!length(sets)) {
      record_collection_status("gsva", gs, sprintf("skipped (no sets of size %d-500)", min_sz))
      next
    }
    if (has_feature("ssgsea")) {
      log_msg("modern_de", sprintf("Running ssGSEA for collection %s ...", gs))
      t0 <- Sys.time()
      param <- ssgseaParam(exprData = expr, geneSets = sets, minSize = min_sz, maxSize = 500,
                           normalize = TRUE, verbose = FALSE)
      sc <- gsva(param, verbose = FALSE)
      df <- data.frame(gene_set = rownames(sc), as.data.frame(sc, check.names = FALSE),
                       check.names = FALSE, stringsAsFactors = FALSE)
      fwrite(df, out_file(sprintf("ssgsea_%s.tsv", gsub("[^A-Za-z0-9]+", "_", gs))), sep = "\t")
      log_msg("modern_de", sprintf("ssGSEA %s done in %.1f sec", gs, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
    if (has_feature("gsva")) {
      log_msg("modern_de", sprintf("Running GSVA for collection %s ...", gs))
      t0 <- Sys.time()
      param <- gsvaParam(exprData = expr, geneSets = sets, minSize = min_sz, maxSize = 500,
                         kcdf = "Gaussian", verbose = FALSE)
      sc <- gsva(param, verbose = FALSE)
      df <- data.frame(gene_set = rownames(sc), as.data.frame(sc, check.names = FALSE),
                       check.names = FALSE, stringsAsFactors = FALSE)
      fwrite(df, out_file(sprintf("gsva_%s.tsv", gsub("[^A-Za-z0-9]+", "_", gs))), sep = "\t")
      log_msg("modern_de", sprintf("GSVA %s done in %.1f sec", gs, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
}

# ---- manifest ----------------------------------------------------------------
collection_status_df <- if (length(collection_status_rows)) do.call(rbind, collection_status_rows) else data.frame()
write_manifest(
  file.path(out_dir, "modern_de.manifest.json"),
  step = "modern_de",
  model = model,
  files = as.list(produced),
  extra = list(
    slug = slug,
    organism = org$code,
    organism_name = if (is.null(org$name)) "" else as.character(org$name),
    method = if (two_sample_mode) "two_sample_log2fc_only" else "deseq2/limma",
    n_samples_used = nrow(meta2),
    features = as.list(features),
    gene_sets = as.list(gene_set_collections),
    design_formula = design_formula_str,
    design_formula_used = design_formula_used,
    design_columns = as.list(colnames(design)),
    formula_source = formula_source,
    predictors = as.list(predictors),
    predictor_map = as.list(predictor_safe),
    predictor_info = predictor_info,
    reference_levels = if (length(ref_levels)) as.list(ref_levels) else list(),
    coefficient = if (!is.null(coef_col)) coef_col else NA_character_,
    limma_effect = if (!is.null(contrast_info)) {
      paste0(contrast_info$factor, ":", contrast_info$numerator, "_vs_", contrast_info$denominator)
    } else coef_col,
    deseq2_coefficient = if (!is.null(deseq2_coef_name)) deseq2_coef_name else NA_character_,
    deseq2_contrast = if (!is.null(deseq2_contrast_used)) as.list(deseq2_contrast_used) else NA_character_,
    deseq2_output_file = if (!is.null(deseq2_output_file)) deseq2_output_file else NA_character_,
    deseq2_shrinkage = if (!is.null(deseq2_shrinkage)) deseq2_shrinkage else NA_character_,
    counts_validation = counts_validation,
    legacy_cpm_alignment = if (!is.null(legacy_cpm_alignment)) legacy_cpm_alignment else NA_character_,
    contrast = if (!is.null(contrast_info)) contrast_info else NA_character_,
    two_sample_groups = if (!is.null(two_sample_groups)) two_sample_groups else NA_character_,
    effect_description = effect_description,
    samples_used = as.list(rownames(meta2)),
    counts_source = if (!is.null(counts_table) && nzchar(counts_table) && counts_table != "null") {
      counts_table
    } else if (legacy_cpm_available) {
      "legacy Prepare CPMs.tsv + raw counts"
    } else if (is.null(counts_cfg)) "counts_data" else counts_cfg,
    n_genes_input = nrow(counts_mat),
    n_genes_tested = nrow(counts_nz),
    collections = if (nrow(collection_status_df)) split(collection_status_df, seq_len(nrow(collection_status_df))) else list(),
    created_files = as.list(produced)
  )
)
log_msg("modern_de", sprintf("Done: %d files in %s", length(produced), out_dir))
