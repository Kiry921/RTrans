#!/usr/bin/env Rscript
# Peak-level differential expression engine for the opt-in peaks_de module
# (issue #89).  Runs limma-voom, edgeR quasi-likelihood F-test and (on integer
# counts only) DESeq2 MLE using configured samples/design/contrast.  Design
# construction reuses the shared design_spec.R helpers and follows the
# modern_de design rules (explicit formulas, coefficient/contrast, reference
# levels, paired subject fixed effects).  All failures are recorded in
# peak_de_run_info.json; there is no silent method fallback.

.fargv <- commandArgs(trailingOnly = TRUE)
parse_args <- function(argv) {
  out <- list()
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (startsWith(a, "--")) {
      key <- sub("^--", "", a)
      if (grepl("=", key, fixed = TRUE)) {
        kv <- strsplit(key, "=", fixed = TRUE)[[1]]
        out[[kv[1]]] <- paste(kv[-1], collapse = "=")
        i <- i + 1L
      } else if (i < length(argv) && !startsWith(argv[[i + 1L]], "--")) {
        out[[key]] <- argv[[i + 1L]]
        i <- i + 2L
      } else {
        out[[key]] <- "TRUE"
        i <- i + 1L
      }
    } else {
      i <- i + 1L
    }
  }
  out
}

args <- parse_args(.fargv)
for (req in c("root", "peak-counts", "samples", "tasks")) {
  if (is.null(args[[req]]) || !nzchar(args[[req]])) {
    stop("missing required argument --", req)
  }
}
root <- normalizePath(args[["root"]], winslash = "/", mustWork = TRUE)
peak_counts_path <- normalizePath(args[["peak-counts"]], winslash = "/", mustWork = TRUE)
samples_path <- normalizePath(args[["samples"]], winslash = "/", mustWork = TRUE)
tasks_path <- normalizePath(args[["tasks"]], winslash = "/", mustWork = TRUE)

for (pkg in c("jsonlite")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R package is required for peaks_de: ", pkg)
  }
}

source(file.path(root, "workflow", "scripts", "common.R"))

log_peak <- function(...) {
  cat(sprintf("[peaks_de] [%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ...)
  cat("\n")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

pkg_version <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(NA_character_)
  as.character(utils::packageVersion(pkg))
}

read_tasks <- function(path) {
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  jsonlite::fromJSON(txt, simplifyVector = FALSE)
}

tasks <- read_tasks(tasks_path)
if (is.null(tasks$models) || !length(tasks$models)) {
  stop("tasks JSON contains no models")
}
methods <- as.character(unlist(tasks$methods))
if (!length(methods)) stop("tasks JSON contains no DE methods")
paired_cfg <- paired_config_normalize(
  if (is.null(tasks$paired)) list() else tasks$paired
)

samples <- read.delim(samples_path, check.names = FALSE, stringsAsFactors = FALSE,
                      quote = "", comment.char = "")
if (!("Sample names" %in% colnames(samples))) {
  stop("sample sheet has no 'Sample names' column: ", samples_path)
}
sample_ids <- trimws(as.character(samples[["Sample names"]]))
if (anyNA(sample_ids) || any(!nzchar(sample_ids))) {
  stop("sample sheet contains empty sample names")
}
if (anyDuplicated(sample_ids)) {
  stop("duplicate sample names in sample sheet: ",
       paste(head(unique(sample_ids[duplicated(sample_ids)]), 5), collapse = ", "))
}
rownames(samples) <- sample_ids

peak_df <- read.delim(peak_counts_path, check.names = FALSE, stringsAsFactors = FALSE,
                      quote = "", comment.char = "")
if (!("peak_id" %in% colnames(peak_df))) {
  stop("internal peak counts table lacks peak_id column")
}
peak_ids <- as.character(peak_df[["peak_id"]])
if (anyDuplicated(peak_ids)) stop("internal peak counts table has duplicate peak ids")
sample_cols <- setdiff(colnames(peak_df), "peak_id")
counts_all <- as.matrix(peak_df[, sample_cols, drop = FALSE])
storage.mode(counts_all) <- "double"
rownames(counts_all) <- peak_ids
if (anyNA(counts_all) || any(!is.finite(counts_all))) {
  stop("internal peak counts table contains NA/non-finite values")
}
if (any(counts_all < 0)) stop("internal peak counts table contains negative values")

safe_text <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  v <- trimws(as.character(x)[1])
  if (is.na(v) || !nzchar(v)) NULL else v
}

peak_spec_text <- function(x) design_spec_text(x)

build_design <- function(model_name, model_spec) {
  formula_explicit <- peak_spec_text(model_spec$formula)
  coef_explicit <- peak_spec_text(model_spec$coefficient)
  model_paired_flag <- model_spec$paired
  if (!is.null(model_paired_flag) && is.list(model_paired_flag)) {
    model_paired_flag <- unlist(model_paired_flag, use.names = FALSE)
  }
  if (!is.null(model_paired_flag)) {
    model_paired_flag <- as.logical(model_paired_flag)[1]
  }
  contrast_spec <- design_normalize_contrast(model_spec$contrast)
  if (identical(contrast_spec$status, "invalid")) {
    stop("Model '", model_name, "': invalid `contrast` specification; expected ",
         "{factor, numerator, denominator} or a 3-item list")
  }
  contrast_raw <- if (identical(contrast_spec$status, "absent")) NULL else model_spec$contrast
  if (!is.null(coef_explicit) && !is.null(contrast_raw)) {
    stop("Model '", model_name, "': specify either `coefficient` or `contrast`, not both")
  }
  ref_levels_raw <- model_spec$reference_levels
  if (is.null(ref_levels_raw)) ref_levels_raw <- list()
  ref_levels <- list()
  if (length(ref_levels_raw) > 0) {
    if (is.null(names(ref_levels_raw)) || any(!nzchar(names(ref_levels_raw)))) {
      stop("Model '", model_name, "': `reference_levels` must map predictor -> level")
    }
    for (nm in names(ref_levels_raw)) {
      ref_levels[[nm]] <- as.character(ref_levels_raw[[nm]])[1]
    }
  }
  if (!is.null(formula_explicit)) {
    formula_info <- design_parse_formula(formula_explicit)
    if (!isTRUE(formula_info$ok)) {
      stop("Model '", model_name, "': invalid formula: ", formula_info$message)
    }
    formula_input <- formula_info$formula_input
    predictors <- formula_info$predictors
    design_formula_display <- formula_info$fstr
  } else {
    derived <- design_derived_predictors(model_name)
    predictors <- derived$predictors
    if (!length(predictors)) stop("Model '", model_name, "' has no predictors")
    formula_input <- NULL
    design_formula_display <- derived$formula
  }
  paired_res <- design_resolve_paired(
    formula_explicit, model_paired_flag, predictors, paired_cfg
  )
  if (!isTRUE(paired_res$ok)) {
    stop("Model '", model_name, "': paired design error: ", paired_res$error)
  }
  if (isTRUE(paired_res$changed)) {
    predictors <- paired_res$predictors
    design_formula_display <- paired_res$formula
  }
  paired_model <- isTRUE(paired_res$paired_model)
  missing_preds <- setdiff(predictors, colnames(samples))
  if (length(missing_preds)) {
    stop("Model '", model_name, "': predictor(s) not found in sample sheet: ",
         paste(missing_preds, collapse = ", "))
  }
  unknown_ref <- setdiff(names(ref_levels), predictors)
  if (length(unknown_ref)) {
    stop("Model '", model_name, "': reference_levels refers to unknown predictor(s): ",
         paste(unknown_ref, collapse = ", "))
  }
  safe_predictors <- make.names(predictors, unique = TRUE)
  predictor_safe <- stats::setNames(safe_predictors, predictors)
  if (!is.null(formula_input)) {
    rhs <- design_rewrite_formula_expr(
      formula_input[[length(formula_input)]], predictor_safe
    )
    design_formula <- eval(call("~", rhs))
  } else {
    design_formula <- as.formula(paste("~", paste(safe_predictors, collapse = " + ")))
  }
  contrast_factor <- contrast_num <- contrast_den <- NULL
  contrast_factor_safe <- NULL
  if (!is.null(contrast_raw)) {
    if (!identical(contrast_spec$status, "ok")) {
      stop("Model '", model_name, "': incomplete or invalid `contrast` specification")
    }
    contrast_factor <- contrast_spec$factor
    contrast_num <- contrast_spec$numerator
    contrast_den <- contrast_spec$denominator
    if (!(contrast_factor %in% predictors)) {
      stop("Model '", model_name, "': contrast factor '", contrast_factor,
           "' is not a model predictor")
    }
    if (identical(contrast_num, contrast_den)) {
      stop("Model '", model_name, "': contrast numerator and denominator must differ")
    }
    contrast_factor_safe <- predictor_safe[[contrast_factor]]
  }
  meta <- samples[sample_ids, predictors, drop = FALSE]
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
  meta <- meta[keep, , drop = FALSE]
  if (nrow(meta) < 3L) {
    stop("Model '", model_name, "': peaks_de R engine requires at least 3 samples ",
         "with complete predictor values; got ", nrow(meta))
  }
  factor_preds <- intersect(
    unique(c(names(ref_levels), contrast_factor,
             if (isTRUE(paired_model)) paired_cfg$subject_column else character())),
    predictors
  )
  meta2 <- as.data.frame(meta, check.names = FALSE)
  colnames(meta2) <- safe_predictors
  for (i in seq_along(predictors)) {
    p <- predictors[i]
    sp <- safe_predictors[i]
    v <- meta[[p]]
    if (p %in% factor_preds) {
      ch <- trimws(as.character(v))
      vals <- sort(unique(ch[!is.na(ch)]))
      if (length(vals) < 2L) {
        stop("Model '", model_name, "': predictor '", p,
             "' is constant; design is not estimable")
      }
      ref <- if (p %in% names(ref_levels)) ref_levels[[p]] else NULL
      if (!is.null(ref) && !(ref %in% vals)) {
        stop("Model '", model_name, "': reference level '", ref,
             "' for predictor '", p, "' not found among observed levels: ",
             paste(vals, collapse = ", "))
      }
      lv <- if (!is.null(ref)) c(ref, setdiff(vals, ref)) else vals
      meta2[[sp]] <- factor(ch, levels = lv)
    } else if (is.character(v) || is.factor(v)) {
      ch <- trimws(as.character(v))
      vals <- sort(unique(ch[!is.na(ch)]))
      if (length(vals) < 2L) {
        stop("Model '", model_name, "': predictor '", p,
             "' is constant; design is not estimable")
      }
      meta2[[sp]] <- factor(ch, levels = vals)
    } else {
      num <- as.numeric(v)
      if (any(!is.finite(num))) {
        stop("Model '", model_name, "': predictor '", p, "' contains non-finite values")
      }
      u <- unique(num)
      if (length(u) < 2L) {
        stop("Model '", model_name, "': predictor '", p, "' is constant; design is not estimable")
      }
      rng <- diff(range(num))
      meta2[[sp]] <- if (is.finite(rng) && rng > 0) num / rng else num
    }
  }
  design <- model.matrix(design_formula, data = meta2)
  if (anyNA(design)) stop("Model '", model_name, "': design matrix contains missing values")
  if (!("(Intercept)" %in% colnames(design))) {
    stop("Model '", model_name, "': formula must include an intercept")
  }
  design_info <- design_matrix_info(design)
  if (isTRUE(design_info$rank_deficient)) {
    stop("Model '", model_name, "': design matrix is rank-deficient (rank ",
         design_info$design_rank, " < ", design_info$design_columns, " columns)")
  }
  non_int_cols <- setdiff(colnames(design), "(Intercept)")
  contrast_info <- NULL
  contrast_vec <- NULL
  coef_col <- NULL
  effect_description <- NULL
  if (!is.null(contrast_raw)) {
    cv_res <- design_contrast_vector(
      design, design_formula, meta2, contrast_factor_safe, contrast_num, contrast_den
    )
    if (!isTRUE(cv_res$status == "ok")) {
      stop("Model '", model_name, "': cannot build contrast ",
           contrast_num, " vs ", contrast_den, " (status: ", cv_res$status, ")")
    }
    contrast_vec <- cv_res$vector
    contrast_info <- list(factor = contrast_factor, numerator = contrast_num,
                          denominator = contrast_den)
    effect_description <- sprintf("%s: %s vs %s", contrast_factor, contrast_num, contrast_den)
  } else if (!is.null(coef_explicit)) {
    if (!(coef_explicit %in% non_int_cols)) {
      stop("Model '", model_name, "': coefficient '", coef_explicit,
           "' not found in design matrix; available: ",
           paste(non_int_cols, collapse = ", "))
    }
    coef_col <- coef_explicit
    effect_description <- sprintf("coefficient '%s'", coef_col)
  } else {
    if (length(non_int_cols) != 1L) {
      stop("Model '", model_name, "': tested effect is ambiguous (",
           paste(non_int_cols, collapse = ", "),
           "); specify `coefficient` or `contrast` in config")
    }
    coef_col <- non_int_cols[1]
    effect_description <- sprintf("coefficient '%s'", coef_col)
  }
  effect_cv <- if (!is.null(contrast_vec)) {
    as.numeric(contrast_vec)
  } else {
    design_coefficient_vector(design, coef_col)
  }
  if (!is.null(effect_cv) && !isTRUE(design_effect_estimable(design, effect_cv))) {
    stop("Model '", model_name, "': tested effect is not estimable in the design matrix")
  }
  list(
    design = design,
    meta2 = meta2,
    samples_used = rownames(meta2),
    predictors = predictors,
    safe_predictors = safe_predictors,
    design_formula = design_formula,
    design_formula_display = design_formula_display,
    design_columns = colnames(design),
    design_rank = design_info$design_rank,
    residual_df = design_info$residual_df,
    contrast_info = contrast_info,
    contrast_vec = contrast_vec,
    coef_col = coef_col,
    effect_description = effect_description,
    paired_model = paired_model
  )
}

edger_norm_fun <- function() {
  if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
    list(name = "edgeR::normLibSizes", fallback = FALSE)
  } else {
    list(name = "edgeR::calcNormFactors", fallback = TRUE)
  }
}

normalize_dge <- function(dge) {
  nf <- edger_norm_fun()
  if (identical(nf$name, "edgeR::normLibSizes")) {
    edgeR::normLibSizes(dge, method = "TMM")
  } else {
    edgeR::calcNormFactors(dge, method = "TMM")
  }
}

align_method_table <- function(df, peak_ids, method, label, version) {
  if (is.null(rownames(df)) || !("peak_id" %in% colnames(df))) {
    df$peak_id <- rownames(df)
  }
  missing <- setdiff(peak_ids, as.character(df$peak_id))
  extra <- setdiff(as.character(df$peak_id), peak_ids)
  if (length(extra)) {
    df <- df[!(as.character(df$peak_id) %in% extra), , drop = FALSE]
  }
  if (length(missing)) {
    fill <- data.frame(
      peak_id = missing,
      baseMean = NA_real_, log2FoldChange = NA_real_, lfcSE = NA_real_,
      stat = NA_real_, pvalue = NA_real_, padj = NA_real_,
      stringsAsFactors = FALSE
    )
    df <- rbind(df[, colnames(fill), drop = FALSE], fill)
  }
  out <- data.frame(
    peak_id = as.character(df$peak_id),
    baseMean = as.numeric(df$baseMean),
    log2FoldChange = as.numeric(df$log2FoldChange),
    lfcSE = as.numeric(df$lfcSE),
    stat = as.numeric(df$stat),
    pvalue = as.numeric(df$pvalue),
    padj = as.numeric(df$padj),
    method = method,
    method_label = label,
    method_version = version,
    stringsAsFactors = FALSE
  )
  idx <- match(peak_ids, out$peak_id)
  out <- out[idx, , drop = FALSE]
  rownames(out) <- NULL
  list(table = out, missing = length(missing))
}

run_limma_voom <- function(counts_used, design_state, peak_ids) {
  if (!requireNamespace("limma", quietly = TRUE) ||
      !requireNamespace("edgeR", quietly = TRUE)) {
    stop("limma and edgeR are required for limma_voom peak DE")
  }
  design <- design_state$design
  dge <- edgeR::DGEList(counts = counts_used)
  dge <- normalize_dge(dge)
  v <- limma::voom(dge, design, plot = FALSE)
  fit <- limma::lmFit(v, design)
  if (!is.null(design_state$contrast_vec)) {
    cm <- matrix(design_state$contrast_vec, ncol = 1L,
                 dimnames = list(names(design_state$contrast_vec), "contrast"))
    fit <- limma::contrasts.fit(fit, cm)
    fit <- limma::eBayes(fit, robust = TRUE)
    tt <- limma::topTable(fit, coef = 1L, number = Inf, sort.by = "none")
  } else {
    fit <- limma::eBayes(fit, robust = TRUE)
    tt <- limma::topTable(fit, coef = design_state$coef_col, number = Inf, sort.by = "none")
  }
  df <- data.frame(
    peak_id = rownames(tt),
    baseMean = rowMeans(counts_used)[match(rownames(tt), rownames(counts_used))],
    log2FoldChange = tt$logFC,
    lfcSE = NA_real_,
    stat = tt$t,
    pvalue = tt$P.Value,
    padj = tt$adj.P.Val,
    stringsAsFactors = FALSE
  )
  label <- sprintf("limma-voom (TMM, eBayes robust=TRUE; %s)", design_state$effect_description)
  version <- sprintf("limma %s; edgeR %s", pkg_version("limma"), pkg_version("edgeR"))
  aligned <- align_method_table(df, peak_ids, "limma_voom", label, version)
  aligned$normalization <- edger_norm_fun()$name
  aligned
}

run_edger_ql <- function(counts_used, design_state, peak_ids) {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("edgeR is required for edger_ql peak DE")
  }
  design <- design_state$design
  dge <- edgeR::DGEList(counts = counts_used)
  dge <- normalize_dge(dge)
  dge <- edgeR::estimateDisp(dge, design, robust = TRUE)
  qlfit <- edgeR::glmQLFit(dge, design, robust = TRUE, legacy = FALSE)
  if (!is.null(design_state$contrast_vec)) {
    cv <- as.numeric(design_state$contrast_vec[colnames(design)])
    names(cv) <- colnames(design)
    qlftest <- edgeR::glmQLFTest(qlfit, contrast = cv)
  } else {
    qlftest <- edgeR::glmQLFTest(qlfit, coef = design_state$coef_col)
  }
  tt <- edgeR::topTags(qlftest, n = Inf, adjust.method = "BH", sort.by = "none")$table
  df <- data.frame(
    peak_id = rownames(tt),
    baseMean = rowMeans(counts_used)[match(rownames(tt), rownames(counts_used))],
    logCPM = tt$logCPM,
    log2FoldChange = tt$logFC,
    lfcSE = NA_real_,
    stat = tt$F,
    pvalue = tt$PValue,
    padj = tt$FDR,
    stringsAsFactors = FALSE
  )
  label <- sprintf("edgeR QL F-test (TMM, estimateDisp robust=TRUE, glmQLFit robust=TRUE legacy=FALSE; %s)",
                   design_state$effect_description)
  version <- sprintf("edgeR %s", pkg_version("edgeR"))
  aligned <- align_method_table(df, peak_ids, "edger_ql", label, version)
  aligned$normalization <- edger_norm_fun()$name
  aligned
}

run_deseq2 <- function(counts_used, design_state, peak_ids) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("DESeq2 is required for deseq2 peak DE")
  }
  if (any(abs(counts_used - round(counts_used)) > 1e-8)) {
    stop("DESeq2 requires integer peak counts; non-integer values detected in the ",
         "abundance table (use limma_voom or edger_ql for non-integer abundance values)")
  }
  counts_int <- matrix(as.integer(round(counts_used)), nrow = nrow(counts_used),
                       ncol = ncol(counts_used),
                       dimnames = dimnames(counts_used))
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts_int, colData = design_state$meta2,
    design = design_state$design_formula
  )
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  if (!is.null(design_state$contrast_info)) {
    ci <- design_state$contrast_info
    res <- DESeq2::results(
      dds,
      contrast = c(design_state$safe_predictors[[ci$factor]], ci$numerator, ci$denominator),
      alpha = 0.05
    )
  } else {
    rn <- DESeq2::resultsNames(dds)
    candidates <- unique(c(
      design_state$coef_col,
      make.names(design_state$coef_col),
      gsub(":", ".", design_state$coef_col, fixed = TRUE)
    ))
    hit <- candidates[candidates %in% rn]
    if (!length(hit)) {
      stop("DESeq2: coefficient '", design_state$coef_col,
           "' not found in resultsNames: ", paste(rn, collapse = ", "),
           "; specify an explicit `contrast` in config")
    }
    res <- DESeq2::results(dds, name = hit[1], alpha = 0.05)
  }
  df <- data.frame(
    peak_id = rownames(res),
    baseMean = res$baseMean,
    log2FoldChange = res$log2FoldChange,
    lfcSE = res$lfcSE,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj,
    stringsAsFactors = FALSE
  )
  label <- sprintf("DESeq2 (MLE, unshrunken log2FC; %s)", design_state$effect_description)
  version <- sprintf("DESeq2 %s", pkg_version("DESeq2"))
  aligned <- align_method_table(df, peak_ids, "deseq2", label, version)
  aligned$shrinkage <- "none (MLE)"
  aligned
}

write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = TRUE, na = "NA")
}

for (task in tasks$models) {
  model_name <- as.character(task$name)[1]
  slug <- as.character(task$slug)[1]
  out_dir <- as.character(task$out_dir)[1]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  info <- list(
    model = slug,
    model_name = model_name,
    engine = "r_bioc",
    status = "error",
    status_detail = NULL,
    methods = list(),
    design = list(),
    samples_used = list(),
    warnings = list(),
    package_versions = list(
      limma = pkg_version("limma"),
      edgeR = pkg_version("edgeR"),
      DESeq2 = pkg_version("DESeq2")
    )
  )
  method_results <- list()
  model_error <- NULL
  tryCatch({
    log_peak("model '", model_name, "' (", slug, "): building design")
    ds <- build_design(model_name, task)
    use_samples <- ds$samples_used
    missing_in_counts <- setdiff(use_samples, colnames(counts_all))
    if (length(missing_in_counts)) {
      stop("peak abundance table lacks sample column(s) required by model '",
           model_name, "': ", paste(missing_in_counts, collapse = ", "))
    }
    counts_used <- counts_all[, use_samples, drop = FALSE]
    info$samples_used <- as.list(use_samples)
    info$design <- list(
      formula = ds$design_formula_display,
      design_columns = as.list(ds$design_columns),
      design_rank = ds$design_rank,
      residual_df = ds$residual_df,
      predictors = as.list(ds$predictors),
      effect_description = ds$effect_description,
      coefficient = ds$coef_col,
      contrast = if (is.null(ds$contrast_info)) NULL else ds$contrast_info,
      paired_model = ds$paired_model,
      n_samples = length(use_samples)
    )
    method_status <- list()
    for (method in methods) {
      res <- tryCatch({
        t0 <- Sys.time()
        log_peak("model '", model_name, "': running ", method)
        if (identical(method, "limma_voom")) {
          run_limma_voom(counts_used, ds, peak_ids)
        } else if (identical(method, "edger_ql")) {
          run_edger_ql(counts_used, ds, peak_ids)
        } else if (identical(method, "deseq2")) {
          run_deseq2(counts_used, ds, peak_ids)
        } else {
          stop("unsupported peak DE method: ", method)
        }
      }, error = function(e) {
        list(error = conditionMessage(e))
      })
      if (!is.null(res$error)) {
        method_status[[method]] <- list(
          status = "error",
          status_detail = res$error
        )
        log_peak("model '", model_name, "': method ", method, " failed: ", res$error)
      } else {
        out_table <- res$table
        table_path <- file.path(out_dir, sprintf("peak_de_%s.tsv", method))
        write_tsv(out_table, table_path)
        method_status[[method]] <- list(
          status = "ok",
          status_detail = NULL,
          n_peaks = nrow(out_table),
          table = basename(table_path),
          n_missing_rows_filled = res$missing
        )
        if (res$missing > 0) {
          info$warnings[[length(info$warnings) + 1L]] <- list(
            code = "de_method_missing_peaks",
            severity = "warning",
            message = sprintf(
              "method %s returned no row for %d peak(s); NA rows were added explicitly",
              method, res$missing
            )
          )
        }
        method_results[[method]] <- table_path
        log_peak("model '", model_name, "': ", method, " wrote ",
                 nrow(out_table), " peak rows")
      }
    }
    info$methods <- method_status
    ok_methods <- sum(vapply(method_status, function(x) identical(x$status, "ok"), logical(1)))
    if (ok_methods == length(methods)) {
      info$status <- "ok"
    } else if (ok_methods > 0L) {
      info$status <- "partial"
      info$status_detail <- sprintf(
        "%d of %d DE method(s) failed", length(methods) - ok_methods, length(methods)
      )
    } else {
      info$status <- "error"
      details <- vapply(method_status, function(x) x$status_detail %||% "failed", character(1))
      info$status_detail <- paste(names(details), details, sep = ": ", collapse = "; ")
    }
  }, error = function(e) {
    model_error <<- conditionMessage(e)
  })
  if (!is.null(model_error)) {
    info$status <- "error"
    info$status_detail <- model_error
    log_peak("model '", model_name, "': error: ", model_error)
  }
  jsonlite::write_json(
    info, file.path(out_dir, "peak_de_run_info.json"),
    auto_unbox = TRUE, null = "null", pretty = TRUE, digits = NA
  )
}
