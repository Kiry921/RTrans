# Differential expression method comparison helpers (issue #16).
#
# Pure functions used by step_de_comparison.R and tests/test_de_comparison.R.
# Compare DESeq2 (apeglm-shrunken or explicit MLE fallback), limma-voom and
# limma-trend estimates produced by step_modern_de.R for the SAME model/effect.
#
# Scientific rules:
#   * gene IDs are aligned exactly on `gene_id`; duplicate/empty IDs are
#     explicit method errors (never silently collapsed);
#   * effect direction is verified from the active modern_de manifest
#     (effect_description + contrast/coefficient metadata); if it cannot be
#     verified the comparison is skipped with an explicit status;
#   * MLE and shrunken DESeq2 estimates are distinguished in every table
#     (`estimate_type`, `is_shrunken`, method_key deseq2_mle vs deseq2_apeglm);
#     DESeq2+apeglm thresholds use the unshrunken log2FoldChange_MLE column
#     when present (registry threshold_effect_column; explicit fallback to
#     log2FoldChange otherwise);
#   * missing methods stay NA with an explicit status (never zero counts);
#   * agreement on shared samples is NOT independent validation: all methods
#     reuse the same counts/samples/design/effect and only differ in estimator.

DC_PADJ_CUTOFF_DEFAULT <- 0.05
DC_LFC_CUTOFF_DEFAULT <- 1.0
DC_MAX_UPSET_INTERSECTIONS_DEFAULT <- 20L
DC_MIN_CORRELATION_GENES <- 3L
DC_CONSENSUS_ENABLED_DEFAULT <- TRUE
DC_CONSENSUS_MIN_METHODS_DEFAULT <- 2L
DC_CONSENSUS_STATUSES <- c(
  "robust_consensus", "direction_conflict", "method_disagreement",
  "not_significant", "insufficient_methods"
)
DC_CONSENSUS_RULE <- paste0(
  "Per gene, each usable inferential method is significant when finite padj < ",
  "consensus.padj_cutoff AND finite |threshold_lfc_column| >= consensus.lfc_cutoff ",
  "(threshold_lfc_column policy from de_method_registry.json; DESeq2+apeglm uses ",
  "unshrunken log2FoldChange_MLE when present with explicit fallback). Direction of a ",
  "significant method is the sign of threshold_lfc_column (up/down). Let N be the number ",
  "of usable inferential methods for the model (missing/skipped/error methods excluded ",
  "from N and never counted as agreement), k = consensus.min_methods. Status precedence: ",
  "insufficient_methods if N < k; else direction_conflict if at least one significant ",
  "up method and at least one significant down method; else robust_consensus if at least ",
  "k significant methods in one direction with no significant opposite-direction method; ",
  "else not_significant if no method is significant; else method_disagreement (some but ",
  "fewer than k same-direction significant methods). consensus_direction is up/down only ",
  "for robust_consensus, mixed for direction_conflict and none otherwise."
)
DC_CONSENSUS_MISSING_TREATMENT <- paste0(
  "Methods that are not usable (missing from the modern_de manifest, missing on disk, ",
  "skipped, or errored) are excluded from N and never counted as agreement; they are ",
  "listed in missing_methods and per-method evidence_status_<key>/evidence_reason_<key> ",
  "columns. A usable method whose table lacks a gene_id contributes evidence_status_<key>=",
  "gene_absent (not significant); non-finite padj/threshold LFC contributes non_finite."
)
DC_CONSENSUS_RANK_RULE <- paste0(
  "consensus_rank is deterministic within a model: n_methods_agreeing descending ",
  "(max of significant up/down counts), min_padj ascending (NA last), max_abs_log2fc ",
  "descending (NA last), gene_id ascending."
)
DC_CONSENSUS_CAVEAT <- paste0(
  "Consensus across DE methods on the same samples measures estimator/model sensitivity, ",
  "NOT independent validation: all methods reuse the same raw counts, samples, design ",
  "and tested effect and differ only in normalization/variance/estimator. Use it to ",
  "flag fragile calls, not as orthogonal replication."
)

# Canonical DE method metadata (issue #75) is read from the shared registry.
if (!exists("de_registry_load", mode = "function")) {
  .de_registry_helper <- if (exists("root", inherits = TRUE)) {
    file.path(get("root", inherits = TRUE), "workflow", "scripts", "de_method_registry.R")
  } else {
    file.path("workflow", "scripts", "de_method_registry.R")
  }
  if (!file.exists(.de_registry_helper)) {
    stop("DE method registry helper not found: ", .de_registry_helper, call. = FALSE)
  }
  source(.de_registry_helper, local = FALSE)
  rm(.de_registry_helper)
}

dc_registry_na <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[[1]])) NA_character_ else as.character(x[[1]])
}

DC_INFERENTIAL_KEYS <- de_registry_inferential_keys()
DC_DESCRIPTIVE_KEY <- de_registry_descriptive_key()
DC_CORRELATION_KEYS <- de_registry_correlation_keys()
DC_CORRELATION_METHOD_KEYS <- DC_CORRELATION_KEYS
dc_correlation_spec <- function(key) {
  de_registry_correlation_spec(key, required = FALSE)
}
dc_is_correlation_key <- function(key) {
  is.character(key) && length(key) == 1L && !is.na(key) && key %in% DC_CORRELATION_KEYS
}
DC_DESEQ2_KEYS <- Filter(function(k) identical(de_registry_field(k, "family"), "deseq2"),
                         DC_INFERENTIAL_KEYS)
DC_APEGLM_KEY <- if ("deseq2_apeglm" %in% DC_DESEQ2_KEYS) "deseq2_apeglm" else DC_DESEQ2_KEYS[[1]]
DC_MLE_KEY <- if ("deseq2_mle" %in% DC_DESEQ2_KEYS) "deseq2_mle" else DC_DESEQ2_KEYS[length(DC_DESEQ2_KEYS)]
DC_APEGLM_FILE <- de_registry_output_file(DC_APEGLM_KEY)
DC_MLE_FILE <- de_registry_output_file(DC_MLE_KEY)
DC_DESEQ2_FILES <- vapply(DC_DESEQ2_KEYS, function(k) de_registry_output_file(k), character(1))

dc_registry_label_list <- function(keys = DC_INFERENTIAL_KEYS) {
  vapply(keys, function(k) de_registry_label(k), character(1))
}

DC_CAVEAT <- paste0(
  "Agreement between methods on the same samples is not independent validation: ",
  paste(dc_registry_label_list(), collapse = ", "),
  " all reuse the same raw counts, samples, design and tested effect and differ ",
  "only in normalization/variance/estimator. Correlated log2FC and overlapping ",
  "significant genes show estimator/model sensitivity, not orthogonal replication; ",
  "independent validation requires new samples/experiments or orthogonal assays."
)

dc_registry_semantics_text <- function(keys = DC_INFERENTIAL_KEYS) {
  paste(vapply(keys, function(k) {
    sprintf("%s: %s", de_registry_label(k), de_registry_field(k, "estimator_semantics"))
  }, character(1)), collapse = " ")
}

DC_SHRINKAGE_NOTE <- paste0(
  "Estimator and LFC shrinkage semantics (DE method registry): ",
  dc_registry_semantics_text(),
  " A shrunken estimate is not independent confirmation of an unshrunken ",
  "(MLE/limma/edgeR) estimate, and shrinkage changes effect-size magnitude, ",
  "not the underlying evidence."
)

dc_registry_lfc_policy <- function(keys = DC_INFERENTIAL_KEYS) {
  thr <- vapply(keys, function(k) {
    s <- de_registry_spec(k)
    if (identical(s$threshold_lfc_column, s$effect_col)) {
      sprintf("%s: %s", s$label, s$effect_col)
    } else {
      sprintf("%s: %s when present (else explicit warning + fallback to %s)",
              s$label, s$threshold_lfc_column, s$effect_col)
    }
  }, character(1))
  eff <- vapply(keys, function(k) {
    s <- de_registry_spec(k)
    sprintf("%s: %s", s$label, s$effect_col)
  }, character(1))
  list(threshold = paste(thr, collapse = "; "), effect = paste(eff, collapse = "; "))
}
DC_LFC_POLICIES <- dc_registry_lfc_policy()
DC_LFC_COLUMN_POLICY_NOTE <- paste0(
  "LFC scales are separated explicitly: significance/overlap/UpSet/sign-disagreement ",
  "metrics use each method's threshold_lfc_column (", DC_LFC_POLICIES$threshold,
  "); log2FC correlations and effect-size summaries use each method's ",
  "effect_lfc_column (", DC_LFC_POLICIES$effect, ")."
)

dc_scalar <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  if (is.list(x) && is.null(names(x))) {
    x <- unlist(x, use.names = FALSE)
    if (!length(x)) return(NULL)
  }
  for (v in x) {
    if (is.null(v) || !length(v)) next
    s <- tryCatch(trimws(as.character(v[[1]])[1]), error = function(e) NA_character_)
    if (is.na(s) || !nzchar(s)) next
    if (toupper(s) %in% c("NA", "NULL", "NONE")) next
    return(s)
  }
  NULL
}

dc_manifest_files <- function(manifest) {
  if (!is.list(manifest) || is.null(manifest$files)) return(character())
  f <- tryCatch(as.character(unlist(manifest$files, use.names = FALSE)),
                error = function(e) character())
  f <- f[!is.na(f) & nzchar(f)]
  unique(f)
}

dc_normalize_consensus <- function(thresholds = NULL) {
  if (is.null(thresholds)) thresholds <- list()
  if (!is.list(thresholds)) stop("de_comparison thresholds must be a list")
  parent_padj <- if (!is.null(thresholds$padj_cutoff)) thresholds$padj_cutoff else DC_PADJ_CUTOFF_DEFAULT
  parent_lfc <- if (!is.null(thresholds$lfc_cutoff)) thresholds$lfc_cutoff else DC_LFC_CUTOFF_DEFAULT
  if (is.logical(parent_padj) || !is.numeric(parent_padj) || length(parent_padj) != 1L ||
      !is.finite(parent_padj) || parent_padj <= 0 || parent_padj > 1) {
    stop("`de_comparison.padj_cutoff` must be a finite number in (0, 1]")
  }
  if (is.logical(parent_lfc) || !is.numeric(parent_lfc) || length(parent_lfc) != 1L ||
      !is.finite(parent_lfc) || parent_lfc <= 0) {
    stop("`de_comparison.lfc_cutoff` must be a finite number > 0")
  }
  raw <- thresholds$consensus
  if (is.null(raw)) raw <- list()
  if (!is.list(raw)) stop("`de_comparison.consensus` must be a mapping")
  # Idempotent: accept an already-normalized policy object (e.g. when
  # dc_thresholds_df/dc_build_comparison receive normalized thresholds).
  if (length(raw) && all(c("enabled", "min_methods", "padj_cutoff", "lfc_cutoff",
                           "rule", "statuses", "status_definitions") %in%
                         names(raw))) {
    return(raw)
  }
  if (length(raw) && (is.null(names(raw)) || any(!nzchar(names(raw))))) {
    stop("`de_comparison.consensus` must be a named mapping")
  }
  allowed <- c("enabled", "min_methods", "padj_cutoff", "lfc_cutoff")
  unknown <- setdiff(names(raw), allowed)
  if (length(unknown)) {
    stop("unknown `de_comparison.consensus` configuration key(s): ",
         paste(unknown, collapse = ", "))
  }
  enabled <- if (!is.null(raw$enabled)) raw$enabled else DC_CONSENSUS_ENABLED_DEFAULT
  if (!is.logical(enabled) || length(enabled) != 1L || is.na(enabled)) {
    stop("`de_comparison.consensus.enabled` must be a boolean")
  }
  k <- if (!is.null(raw$min_methods)) raw$min_methods else DC_CONSENSUS_MIN_METHODS_DEFAULT
  if (is.logical(k) || !is.numeric(k) || length(k) != 1L || !is.finite(k) ||
      k < 1 || k != as.integer(k)) {
    stop("`de_comparison.consensus.min_methods` must be an integer >= 1")
  }
  padj <- if (!is.null(raw$padj_cutoff)) raw$padj_cutoff else parent_padj
  if (is.logical(padj) || !is.numeric(padj) || length(padj) != 1L || !is.finite(padj) ||
      padj <= 0 || padj > 1) {
    stop("`de_comparison.consensus.padj_cutoff` must be a finite number in (0, 1]")
  }
  lfc <- if (!is.null(raw$lfc_cutoff)) raw$lfc_cutoff else parent_lfc
  if (is.logical(lfc) || !is.numeric(lfc) || length(lfc) != 1L || !is.finite(lfc) ||
      lfc <= 0) {
    stop("`de_comparison.consensus.lfc_cutoff` must be a finite number > 0")
  }
  list(
    enabled = isTRUE(enabled),
    min_methods = as.integer(k),
    padj_cutoff = as.numeric(padj),
    lfc_cutoff = as.numeric(lfc),
    rule = DC_CONSENSUS_RULE,
    statuses = as.list(DC_CONSENSUS_STATUSES),
    status_definitions = list(
      robust_consensus = paste0(
        "at least min_methods significant methods in the same direction and no ",
        "significant method in the opposite direction"
      ),
      direction_conflict = paste0(
        "at least one significant up and at least one significant down method"
      ),
      method_disagreement = paste0(
        "some significant method(s) in one direction but fewer than min_methods ",
        "(not reaching robust_consensus; significance threshold disagreement)"
      ),
      not_significant = "no usable inferential method is significant",
      insufficient_methods = paste0(
        "fewer than min_methods usable inferential methods for the model (N < k)"
      )
    ),
    significance_definition = paste0(
      "finite padj < consensus.padj_cutoff AND finite |threshold_lfc_column| >= ",
      "consensus.lfc_cutoff"
    ),
    missing_method_treatment = DC_CONSENSUS_MISSING_TREATMENT,
    rank_definition = DC_CONSENSUS_RANK_RULE,
    inheritance = list(
      padj_source = if (!is.null(raw$padj_cutoff)) "de_comparison.consensus.padj_cutoff" else "de_comparison.padj_cutoff",
      lfc_source = if (!is.null(raw$lfc_cutoff)) "de_comparison.consensus.lfc_cutoff" else "de_comparison.lfc_cutoff"
    )
  )
}

dc_normalize_thresholds <- function(thresholds = NULL) {
  if (is.null(thresholds)) thresholds <- list()
  if (!is.list(thresholds)) stop("de_comparison thresholds must be a list")
  padj <- if (!is.null(thresholds$padj_cutoff)) thresholds$padj_cutoff else DC_PADJ_CUTOFF_DEFAULT
  lfc <- if (!is.null(thresholds$lfc_cutoff)) thresholds$lfc_cutoff else DC_LFC_CUTOFF_DEFAULT
  mx <- if (!is.null(thresholds$max_upset_intersections)) thresholds$max_upset_intersections else DC_MAX_UPSET_INTERSECTIONS_DEFAULT
  if (is.logical(padj) || !is.numeric(padj) || length(padj) != 1L || !is.finite(padj) ||
      padj <= 0 || padj > 1) {
    stop("`de_comparison.padj_cutoff` must be a finite number in (0, 1]")
  }
  if (is.logical(lfc) || !is.numeric(lfc) || length(lfc) != 1L || !is.finite(lfc) ||
      lfc <= 0) {
    stop("`de_comparison.lfc_cutoff` must be a finite number > 0")
  }
  if (is.logical(mx) || !is.numeric(mx) || length(mx) != 1L || !is.finite(mx) ||
      mx < 1 || mx != as.integer(mx)) {
    stop("`de_comparison.max_upset_intersections` must be an integer >= 1")
  }
  list(padj_cutoff = as.numeric(padj),
       lfc_cutoff = as.numeric(lfc),
       max_upset_intersections = as.integer(mx),
       consensus = dc_normalize_consensus(thresholds))
}

dc_thresholds_df <- function(thresholds, lfc_columns = NULL) {
  th <- dc_normalize_thresholds(thresholds)
  out <- data.frame(
    parameter = c(
      "padj_cutoff", "lfc_cutoff", "min_shared_genes_for_correlation",
      "max_upset_intersections", "significant_definition",
      "sign_disagreement_definition", "thresholded_sign_disagreement_definition",
      "threshold_lfc_column_policy", "effect_lfc_column_policy"
    ),
    value = c(
      format(th$padj_cutoff, scientific = FALSE, trim = TRUE),
      format(th$lfc_cutoff, scientific = FALSE, trim = TRUE),
      as.character(DC_MIN_CORRELATION_GENES),
      as.character(th$max_upset_intersections),
      "padj < padj_cutoff AND abs(threshold_lfc_column) >= lfc_cutoff (both finite)",
      "opposite signs of threshold_lfc_column among shared genes with finite threshold_lfc_column in both methods",
      "opposite signs of threshold_lfc_column among shared finite-threshold_lfc_column genes where max(abs(lfc_a), abs(lfc_b)) >= lfc_cutoff",
      DC_LFC_POLICIES$threshold,
      DC_LFC_POLICIES$effect
    ),
    scope = c(
      "significance", "significance", "correlation", "display",
      "definition", "definition", "definition", "definition", "definition"
    ),
    description = c(
      "FDR threshold for significant genes (strictly less than)",
      "Absolute log2 fold-change threshold (at least), applied to threshold_lfc_column",
      "Minimum number of shared finite-effect-log2FC genes required for Pearson/Spearman/Kendall correlations",
      "Maximum number of intersections shown in the UpSet plot (full de_upset_intersections.tsv is not truncated)",
      "Genes called significant per method for overlaps and UpSet intersections (threshold_lfc_column)",
      "Sign disagreement metric over all shared genes with finite threshold_lfc_column",
      "Sign disagreement metric restricted to non-trivial effect magnitudes (threshold_lfc_column)",
      "LFC column used for thresholds, overlaps, UpSet intersections and sign disagreements",
      "LFC column used for log2FC correlations / effect-size summaries"
    ),
    stringsAsFactors = FALSE
  )
  cons <- th$consensus
  cons_df <- data.frame(
    parameter = c(
      "consensus_enabled", "consensus_min_methods",
      "consensus_padj_cutoff", "consensus_lfc_cutoff",
      "consensus_rule", "consensus_statuses",
      "consensus_missing_method_treatment", "consensus_rank_definition",
      "consensus_caveat"
    ),
    value = c(
      if (isTRUE(cons$enabled)) "TRUE" else "FALSE",
      as.character(cons$min_methods),
      format(cons$padj_cutoff, scientific = FALSE, trim = TRUE),
      format(cons$lfc_cutoff, scientific = FALSE, trim = TRUE),
      cons$rule,
      paste(DC_CONSENSUS_STATUSES, collapse = "; "),
      cons$missing_method_treatment,
      cons$rank_definition,
      DC_CONSENSUS_CAVEAT
    ),
    scope = c(
      "consensus", "consensus", "consensus", "consensus",
      "definition", "definition", "definition", "definition", "definition"
    ),
    description = c(
      "Whether multi-method consensus evidence is enabled (de_comparison.consensus.enabled)",
      "Required number k of significant same-direction methods for robust_consensus",
      "Consensus FDR threshold (padj < value; inherits de_comparison.padj_cutoff unless overridden)",
      "Consensus absolute log2FC threshold (|threshold_lfc_column| >= value; inherits de_comparison.lfc_cutoff unless overridden)",
      "Exact deterministic consensus rule and status precedence",
      "Per-gene consensus status values",
      "How missing/skipped/error or gene-absent methods are treated in N and evidence columns",
      "Deterministic consensus_rank ordering",
      "Interpretation caveat: same-sample methods measure estimator sensitivity, not independent validation"
    ),
    stringsAsFactors = FALSE
  )
  out <- rbind(out, cons_df)
  if (is.data.frame(lfc_columns) && nrow(lfc_columns)) {
    extra <- lapply(seq_len(nrow(lfc_columns)), function(i) {
      fb <- lfc_columns$threshold_lfc_fallback[i]
      fb_txt <- if (isTRUE(fb)) "TRUE" else if (is.na(fb)) "NA" else "FALSE"
      note <- lfc_columns$threshold_lfc_note[i]
      val <- sprintf("threshold_lfc_column=%s; effect_lfc_column=%s; threshold_lfc_fallback=%s",
                     lfc_columns$threshold_lfc_column[i],
                     lfc_columns$effect_lfc_column[i], fb_txt)
      if (!is.na(note) && nzchar(note)) val <- paste0(val, "; note=", note)
      data.frame(
        parameter = sprintf("lfc_column:%s", lfc_columns$method_key[i]),
        value = val,
        scope = "lfc_columns",
        description = sprintf("LFC columns actually used for method %s (%s; status=%s)",
                              lfc_columns$method_key[i], lfc_columns$source_file[i],
                              lfc_columns$status[i]),
        stringsAsFactors = FALSE
      )
    })
    out <- rbind(out, do.call(rbind, extra))
  }
  out
}

# ---------------------------------------------------------------------------
# Manifest method resolution and effect-direction verification
# ---------------------------------------------------------------------------

dc_resolve_methods <- function(manifest, modern_dir) {
  if (!is.list(manifest)) manifest <- list()
  declared <- dc_manifest_files(manifest)
  m_method <- dc_scalar(manifest$method)

  file_present <- function(fn) {
    if (is.null(fn) || !nzchar(fn)) return(FALSE)
    fp <- file.path(modern_dir, fn)
    file.exists(fp) && !dir.exists(fp)
  }
  mk <- function(key, label, family, estimate_type, is_shrunken, file,
                 lfc_col, padj_col, stat_col, status, reason,
                 threshold_lfc_column = NULL) {
    if (is.null(threshold_lfc_column)) threshold_lfc_column <- lfc_col
    list(key = key, label = label, family = family,
         estimate_type = estimate_type, is_shrunken = is_shrunken,
         file = file, lfc_col = lfc_col,
         effect_lfc_column = lfc_col,
         threshold_lfc_column = threshold_lfc_column,
         padj_col = padj_col, stat_col = stat_col,
         status = status, status_reason = reason)
  }

  if (!is.null(m_method) && identical(m_method, DC_DESCRIPTIVE_KEY)) {
    dspec <- de_registry_spec(DC_DESCRIPTIVE_KEY)
    fn <- dspec$file
    if (!(fn %in% declared)) {
      st <- "missing"
      rsn <- sprintf("descriptive two-sample log2FC-only mode: %s is not declared in the modern_de manifest", fn)
    } else if (!file_present(fn)) {
      st <- "missing"
      rsn <- sprintf("descriptive two-sample log2FC-only mode: declared %s is missing on disk", fn)
    } else {
      st <- "skipped"
      rsn <- "descriptive two-sample log2FC-only mode (no inferential p-values); method comparison not applicable"
    }
    return(list(mk(dspec$key, dspec$label, dspec$family, dspec$estimate_type,
                   isTRUE(dspec$is_shrunken), fn, dspec$effect_col,
                   dc_registry_na(dspec$padj_col), dc_registry_na(dspec$stat_col),
                   st, rsn, threshold_lfc_column = dspec$threshold_lfc_column)))
  }

  if (!is.null(m_method) && dc_is_correlation_key(m_method)) {
    cspec <- dc_correlation_spec(m_method)
    fn <- as.character(cspec$output_file)[1]
    if (!(fn %in% declared)) {
      st <- "missing"
      rsn <- sprintf(paste0(
        "correlation main-test mode (%s): %s is not declared in the modern_de manifest; ",
        "log2FC method comparison is not applicable"), m_method, fn)
    } else if (!file_present(fn)) {
      st <- "missing"
      rsn <- sprintf(paste0(
        "correlation main-test mode (%s): declared %s is missing on disk; ",
        "log2FC method comparison is not applicable"), m_method, fn)
    } else {
      st <- "skipped"
      rsn <- sprintf(paste0(
        "correlation main-test mode (%s): reports corr_r (r), p_value and BH padj ",
        "rather than log2FC; LFC method comparison/sign/consensus is explicitly ",
        "not applicable (r is never treated as log2FC)"), m_method)
    }
    return(list(mk(
      as.character(cspec$key)[1],
      as.character(cspec$label)[1],
      "correlation",
      as.character(cspec$estimate_type)[1],
      FALSE,
      fn,
      NA_character_,
      as.character(cspec$padj_column)[1],
      as.character(cspec$stat_column)[1],
      st, rsn,
      threshold_lfc_column = NA_character_
    )))
  }

  out <- list()

  # ---- DESeq2 (active table: apeglm-shrunken or MLE fallback) -------------
  shrink <- if (!is.null(manifest$deseq2_shrinkage) && is.list(manifest$deseq2_shrinkage)) {
    manifest$deseq2_shrinkage
  } else NULL
  named <- dc_scalar(manifest$deseq2_output_file)
  if (is.null(named) && !is.null(shrink)) named <- dc_scalar(shrink$output_file)
  actual <- if (!is.null(shrink)) dc_scalar(shrink$actual) else NULL
  applied <- if (!is.null(shrink) && !is.null(shrink$applied)) {
    isTRUE(shrink$applied)
  } else NULL

  d_file <- NULL
  d_status <- NULL
  d_reason <- NULL
  if (!is.null(named)) {
    if (named %in% DC_DESEQ2_FILES) {
      d_file <- named
    } else {
      d_status <- "error"
      d_reason <- sprintf("unsupported DESeq2 output file declared in modern_de manifest: %s", named)
    }
  }
  if (is.null(d_file) && is.null(d_status)) {
    has_ap <- DC_APEGLM_FILE %in% declared
    has_mle <- DC_MLE_FILE %in% declared
    if (has_ap && has_mle) {
      d_status <- "error"
      d_reason <- paste0("ambiguous DESeq2 output: both ", DC_APEGLM_FILE, " and ",
                         DC_MLE_FILE, " are declared in the modern_de manifest")
    } else if (has_ap) {
      d_file <- DC_APEGLM_FILE
    } else if (has_mle) {
      d_file <- DC_MLE_FILE
    } else {
      d_status <- "missing"
      d_reason <- "DESeq2 table is not declared in modern_de manifest (feature disabled or not run)"
    }
  }

  is_mle <- identical(d_file, DC_MLE_FILE)
  if (!is_mle && !is.null(actual) && identical(toupper(actual), "MLE")) is_mle <- TRUE
  if (!is_mle && identical(applied, FALSE)) is_mle <- TRUE

  if (is.null(d_status) && identical(d_file, DC_APEGLM_FILE) && is_mle) {
    d_status <- "error"
    d_reason <- paste0("manifest inconsistency: ", DC_APEGLM_FILE, " declared but ",
                       "deseq2_shrinkage reports MLE / shrinkage not applied")
  }
  if (is.null(d_status) && identical(d_file, DC_MLE_FILE) &&
      ((!is.null(applied) && identical(applied, TRUE)) ||
       (!is.null(actual) && identical(toupper(actual), "APEGLM")))) {
    d_status <- "error"
    d_reason <- paste0("manifest inconsistency: ", DC_MLE_FILE, " declared but ",
                       "deseq2_shrinkage reports apeglm/shrinkage applied")
  }
  if (is.null(d_status)) {
    if (!file_present(d_file)) {
      d_status <- "missing"
      d_reason <- sprintf("declared DESeq2 table %s not found on disk", d_file)
    } else if (!(d_file %in% declared)) {
      d_status <- "missing"
      d_reason <- sprintf(paste0("%s exists on disk but is not declared in the ",
                                 "modern_de manifest (stale/foreign file not used)"), d_file)
    } else {
      d_status <- "ok"
      d_reason <- NULL
    }
  }
  if (is.null(d_file)) {
    d_file <- if (is_mle) DC_MLE_FILE else DC_APEGLM_FILE
  }
  d_key <- if (is_mle) DC_MLE_KEY else DC_APEGLM_KEY
  d_spec <- de_registry_spec(d_key)
  label_manifest <- if (!is.null(shrink)) dc_scalar(shrink$method_label) else NULL
  d_label <- if (!is.null(label_manifest)) {
    label_manifest
  } else {
    d_spec$label
  }
  # Effect (display/correlation) LFC, significance/overlap threshold column and
  # estimator semantics come from the shared DE method registry.
  out[[length(out) + 1L]] <- mk(
    d_key, d_label, d_spec$family, d_spec$estimate_type,
    isTRUE(d_spec$is_shrunken), d_file,
    d_spec$effect_col, d_spec$padj_col, d_spec$stat_col, d_status, d_reason,
    threshold_lfc_column = d_spec$threshold_lfc_column
  )

  # ---- other inferential methods (limma-voom, limma-trend, edgeR QL, ...) --
  for (key in setdiff(DC_INFERENTIAL_KEYS, DC_DESEQ2_KEYS)) {
    sr <- de_registry_spec(key)
    fn <- sr$file
    if (!(fn %in% declared)) {
      st <- "missing"
      rsn <- if (file_present(fn)) {
        sprintf(paste0("%s exists on disk but is not declared in the modern_de ",
                       "manifest (stale/foreign file not used)"), fn)
      } else {
        sprintf("%s is not declared in modern_de manifest (feature disabled or not run)", fn)
      }
    } else if (!file_present(fn)) {
      st <- "missing"
      rsn <- sprintf("declared table %s not found on disk", fn)
    } else {
      st <- "ok"
      rsn <- NULL
    }
    out[[length(out) + 1L]] <- mk(
      sr$key, sr$label, sr$family, sr$estimate_type,
      isTRUE(sr$is_shrunken), fn, sr$effect_col,
      dc_registry_na(sr$padj_col), dc_registry_na(sr$stat_col), st, rsn,
      threshold_lfc_column = sr$threshold_lfc_column
    )
  }
  out
}

dc_norm_contrast <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x)) {
    if (!is.null(names(x)) && any(c("factor", "numerator", "denominator") %in% names(x))) {
      f <- dc_scalar(x$factor)
      n <- dc_scalar(x$numerator)
      d <- dc_scalar(x$denominator)
      if (is.null(f) || is.null(n) || is.null(d)) return("invalid")
      return(c(f, n, d))
    }
    x <- unlist(x, use.names = FALSE)
  }
  if (is.null(x)) return(NULL)
  x <- as.character(x)
  x <- x[!is.na(x)]
  x <- trimws(x)
  x <- x[nzchar(x) & !(toupper(x) %in% c("NA", "NULL", "NONE"))]
  if (!length(x)) return(NULL)
  if (length(x) != 3L) return("invalid")
  x
}

dc_direction_info <- function(manifest) {
  if (!is.list(manifest)) manifest <- list()
  method <- dc_scalar(manifest$method)
  base <- list(
    status = "unknown", reason = NULL,
    effect_description = NA_character_, contrast = NA_character_,
    coefficient = NA_character_, limma_effect = NA_character_,
    deseq2_coefficient = NA_character_, deseq2_contrast = NA_character_,
    coefficient_sign = NA_real_, sign_adjustment_note = NA_character_
  )
  if (!is.null(method) && identical(method, DC_DESCRIPTIVE_KEY)) {
    base$status <- "skipped"
    base$reason <- "descriptive two-sample log2FC-only mode; no inferential method comparison"
    return(base)
  }
  if (!is.null(method) && dc_is_correlation_key(method)) {
    base$status <- "skipped"
    base$reason <- paste0(
      "correlation main-test mode (", method, "): reports r/padj, not log2FC; ",
      "direction/LFC method comparison is not applicable")
    return(base)
  }
  if (is.null(method)) {
    base$reason <- "modern_de manifest method field is missing"
    return(base)
  }
  if (!identical(method, "deseq2/limma")) {
    base$reason <- sprintf("unsupported modern_de manifest method '%s'", method)
    return(base)
  }
  eff <- dc_scalar(manifest$effect_description)
  if (is.null(eff)) {
    base$reason <- paste0("modern_de manifest does not declare effect_description; ",
                          "effect direction cannot be verified")
    return(base)
  }
  base$effect_description <- eff

  c_manifest <- dc_norm_contrast(manifest$contrast)
  c_deseq <- dc_norm_contrast(manifest$deseq2_contrast)
  coeff <- dc_scalar(manifest$coefficient)
  limma_eff <- dc_scalar(manifest$limma_effect)
  deseq_coeff <- dc_scalar(manifest$deseq2_coefficient)
  shrink <- if (!is.null(manifest$deseq2_shrinkage) && is.list(manifest$deseq2_shrinkage)) {
    manifest$deseq2_shrinkage
  } else NULL
  csign <- if (!is.null(shrink) && !is.null(shrink$coefficient_sign)) {
    suppressWarnings(as.numeric(shrink$coefficient_sign[[1]])[1])
  } else NA_real_

  if (!is.na(csign) && !(csign %in% c(1, -1))) {
    base$status <- "unknown"
    base$reason <- sprintf("invalid deseq2_shrinkage.coefficient_sign: %s", csign)
    return(base)
  }
  if (identical(c_manifest, "invalid") || identical(c_deseq, "invalid")) {
    base$status <- "unknown"
    base$reason <- "invalid contrast specification in modern_de manifest"
    return(base)
  }
  if (!is.null(c_manifest) && !is.null(c_deseq)) {
    # step_modern_de stores the raw predictor name in `contrast` but the
    # syntactically safe (make.names) name in `deseq2_contrast`; accept that
    # mapping while still requiring identical numerator/denominator direction.
    same_factor <- identical(unname(c_manifest[1L]), unname(c_deseq[1L])) ||
      identical(unname(make.names(c_manifest[1L])), unname(c_deseq[1L]))
    same_levels <- identical(unname(c_manifest[2:3]), unname(c_deseq[2:3]))
    if (!same_factor || !same_levels) {
      base$status <- "mismatch"
      base$reason <- sprintf(
        "contrast metadata is inconsistent: contrast=%s vs deseq2_contrast=%s",
        paste(c_manifest, collapse = ":"), paste(c_deseq, collapse = ":")
      )
      return(base)
    }
  }
  if (is.null(c_manifest) != is.null(c_deseq)) {
    base$status <- "unknown"
    base$reason <- "contrast metadata is incomplete (one of contrast/deseq2_contrast is missing)"
    return(base)
  }
  if (!is.null(c_manifest)) {
    expected_limma <- sprintf("%s:%s_vs_%s", c_manifest[1], c_manifest[2], c_manifest[3])
    if (!is.null(limma_eff) && !identical(limma_eff, expected_limma)) {
      base$status <- "mismatch"
      base$reason <- sprintf("limma_effect '%s' does not match contrast '%s'",
                             limma_eff, expected_limma)
      return(base)
    }
  } else {
    if (is.null(coeff)) {
      base$status <- "unknown"
      base$reason <- paste0("manifest declares neither contrast nor coefficient; ",
                            "effect direction cannot be verified")
      return(base)
    }
    if (!is.null(limma_eff) && !identical(limma_eff, coeff)) {
      base$status <- "mismatch"
      base$reason <- sprintf("limma_effect '%s' does not match coefficient '%s'",
                             limma_eff, coeff)
      return(base)
    }
  }

  base$contrast <- if (!is.null(c_manifest)) paste(c_manifest, collapse = ":") else NA_character_
  base$coefficient <- if (!is.null(coeff)) coeff else NA_character_
  base$limma_effect <- if (!is.null(limma_eff)) limma_eff else NA_character_
  base$deseq2_coefficient <- if (!is.null(deseq_coeff)) deseq_coeff else NA_character_
  base$deseq2_contrast <- if (!is.null(c_deseq)) paste(c_deseq, collapse = ":") else NA_character_
  base$coefficient_sign <- csign
  if (!is.na(csign) && csign < 0) {
    base$sign_adjustment_note <- paste0(
      "DESeq2 shrunken log2FC was sign-flipped in step_modern_de.R ",
      "(deseq2_shrinkage.coefficient_sign = -1) to match the requested ",
      "effect direction; values used here are already aligned."
    )
  } else {
    base$sign_adjustment_note <- paste0(
      "All method tables are produced by one modern_de run for the declared ",
      "effect; log2FC sign is aligned to effect_description."
    )
  }
  base$status <- "ok"
  base
}

# ---------------------------------------------------------------------------
# Per-method overview and pairwise comparison
# ---------------------------------------------------------------------------

dc_prepare_table <- function(df, method) {
  if (is.null(df) || !is.data.frame(df) || !nrow(df)) {
    return(list(ok = FALSE, reason = "table is empty or unreadable"))
  }
  if (!("gene_id" %in% names(df))) {
    return(list(ok = FALSE, reason = "missing required column gene_id"))
  }
  effect_col <- if (!is.null(method$effect_lfc_column)) {
    method$effect_lfc_column
  } else if (!is.null(method$lfc_col)) {
    method$lfc_col
  } else NULL
  padj_col <- method$padj_col
  if (is.null(effect_col) || !(effect_col %in% names(df))) {
    return(list(ok = FALSE, reason = sprintf("missing required column %s",
                                             if (is.null(effect_col)) "<log2FC>" else effect_col)))
  }
  if (is.null(padj_col) || is.na(padj_col) || !(padj_col %in% names(df))) {
    return(list(ok = FALSE, reason = sprintf("missing required column %s",
                                             if (is.null(padj_col)) "<padj>" else padj_col)))
  }
  threshold_req <- if (!is.null(method$threshold_lfc_column) &&
                       nzchar(as.character(method$threshold_lfc_column)[1])) {
    as.character(method$threshold_lfc_column)[1]
  } else {
    effect_col
  }
  threshold_col <- threshold_req
  threshold_fallback <- FALSE
  threshold_note <- NA_character_
  if (!(threshold_req %in% names(df))) {
    if (!identical(threshold_req, effect_col)) {
      threshold_col <- effect_col
      threshold_fallback <- TRUE
      src <- if (!is.null(method$file)) as.character(method$file)[1] else "DE table"
      threshold_note <- sprintf(paste0(
        "%s column is missing from %s; falling back to %s for LFC ",
        "thresholds/significance/overlaps (shrunken and MLE LFC scales may be mixed)"), threshold_req, src, effect_col)
      warning(threshold_note, call. = FALSE)
    } else {
      return(list(ok = FALSE, reason = sprintf("missing required column %s", threshold_req)))
    }
  }
  gene <- trimws(as.character(df$gene_id))
  lfc <- suppressWarnings(as.numeric(df[[effect_col]]))
  lfc_threshold <- suppressWarnings(as.numeric(df[[threshold_col]]))
  padj <- suppressWarnings(as.numeric(df[[padj_col]]))
  n_rows <- as.integer(nrow(df))
  empty <- is.na(gene) | !nzchar(gene)
  if (any(empty)) {
    gene <- gene[!empty]
    lfc <- lfc[!empty]
    lfc_threshold <- lfc_threshold[!empty]
    padj <- padj[!empty]
  }
  if (!length(gene)) {
    return(list(ok = FALSE, reason = "no non-empty gene_id values in table"))
  }
  dups <- unique(gene[duplicated(gene)])
  if (length(dups)) {
    return(list(ok = FALSE, reason = sprintf(
      "duplicate gene_id values (%d duplicated IDs; e.g. %s)",
      length(dups), paste(utils::head(dups, 5L), collapse = ", ")
    )))
  }
  list(
    ok = TRUE, reason = NULL,
    df = data.frame(gene_id = gene, lfc = lfc, lfc_threshold = lfc_threshold,
                    padj = padj, stringsAsFactors = FALSE),
    n_rows = n_rows, n_missing_gene_id = as.integer(sum(empty)),
    n_duplicates = 0L,
    effect_lfc_col_used = effect_col,
    threshold_lfc_col_used = threshold_col,
    threshold_lfc_fallback = threshold_fallback,
    threshold_lfc_note = threshold_note
  )
}

dc_overview_row <- function(method, prep, direction, thresholds, status, reason,
                            counts = FALSE) {
  prep_ok <- !is.null(prep) && isTRUE(prep$ok)
  effect_col <- if (prep_ok && !is.null(prep$effect_lfc_col_used)) {
    prep$effect_lfc_col_used
  } else if (!is.null(method$effect_lfc_column)) {
    method$effect_lfc_column
  } else if (!is.null(method$lfc_col)) {
    method$lfc_col
  } else NA_character_
  threshold_col <- if (prep_ok && !is.null(prep$threshold_lfc_col_used)) {
    prep$threshold_lfc_col_used
  } else if (!is.null(method$threshold_lfc_column)) {
    method$threshold_lfc_column
  } else effect_col
  threshold_fallback <- if (prep_ok) isTRUE(prep$threshold_lfc_fallback) else NA
  threshold_note <- if (prep_ok && !is.null(prep$threshold_lfc_note)) {
    prep$threshold_lfc_note
  } else NA_character_
  if (isTRUE(counts) && prep_ok) {
    d <- prep$df
    lfc_threshold <- if ("lfc_threshold" %in% names(d)) d$lfc_threshold else d$lfc
    lfc_fin <- is.finite(lfc_threshold)
    padj_fin <- is.finite(d$padj)
    sig <- padj_fin & lfc_fin & d$padj < thresholds$padj_cutoff &
      abs(lfc_threshold) >= thresholds$lfc_cutoff
    n_tab <- as.integer(if (!is.null(prep$n_rows)) prep$n_rows else nrow(d))
    n_used <- as.integer(nrow(d))
    n_fin_lfc <- as.integer(sum(lfc_fin))
    n_fin_padj <- as.integer(sum(padj_fin))
    n_sig <- as.integer(sum(sig))
    n_up <- as.integer(sum(sig & lfc_threshold > 0))
    n_down <- as.integer(sum(sig & lfc_threshold < 0))
  } else {
    n_tab <- NA_integer_; n_used <- NA_integer_
    n_fin_lfc <- NA_integer_; n_fin_padj <- NA_integer_
    n_sig <- NA_integer_; n_up <- NA_integer_; n_down <- NA_integer_
  }
  data.frame(
    method_key = as.character(method$key),
    method_label = as.character(method$label),
    method_family = as.character(method$family),
    estimate_type = as.character(method$estimate_type),
    is_shrunken = isTRUE(method$is_shrunken),
    effect_lfc_column = as.character(effect_col),
    threshold_lfc_column = as.character(threshold_col),
    threshold_lfc_fallback = threshold_fallback,
    threshold_lfc_note = threshold_note,
    source_file = as.character(method$file),
    status = as.character(status),
    status_reason = if (is.null(reason)) NA_character_ else as.character(reason),
    n_genes_table = n_tab, n_genes_used = n_used,
    n_finite_log2fc = n_fin_lfc, n_finite_padj = n_fin_padj,
    n_significant = n_sig, n_significant_up = n_up, n_significant_down = n_down,
    padj_cutoff = thresholds$padj_cutoff, lfc_cutoff = thresholds$lfc_cutoff,
    direction_verified = identical(direction$status, "ok"),
    effect_description = if (!is.null(direction$effect_description) &&
                             !is.na(direction$effect_description)) {
      as.character(direction$effect_description)
    } else NA_character_,
    stringsAsFactors = FALSE
  )
}

dc_overview_df <- function(methods, prepared, direction, thresholds) {
  rows <- lapply(methods, function(m) {
    if (identical(m$status, "skipped")) {
      return(dc_overview_row(m, NULL, direction, thresholds, "skipped",
                             m$status_reason, counts = FALSE))
    }
    if (!identical(m$status, "ok")) {
      return(dc_overview_row(m, NULL, direction, thresholds, m$status,
                             m$status_reason, counts = FALSE))
    }
    prep <- prepared[[m$key]]
    if (is.null(prep) || !isTRUE(prep$ok)) {
      rsn <- if (!is.null(prep) && !is.null(prep$reason)) {
        prep$reason
      } else {
        "table could not be prepared"
      }
      return(dc_overview_row(m, NULL, direction, thresholds, "error", rsn, counts = FALSE))
    }
    dc_overview_row(m, prep, direction, thresholds, "ok", NULL, counts = TRUE)
  })
  if (!length(rows)) {
    return(dc_overview_row(
      list(key = "", label = "", family = "", estimate_type = "", is_shrunken = FALSE, file = ""),
      NULL, direction, thresholds, "missing", "no methods resolved", counts = FALSE
    )[0, , drop = FALSE])
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

dc_empty_disagreements <- function() {
  data.frame(
    pair_id = character(), method_key_a = character(), method_key_b = character(),
    gene_id = character(), lfc_a = numeric(), lfc_b = numeric(),
    abs_lfc_max = numeric(), exceeds_lfc_cutoff = logical(),
    padj_a = numeric(), padj_b = numeric(),
    significant_a = logical(), significant_b = logical(),
    both_significant = logical(), padj_cutoff = numeric(), lfc_cutoff = numeric(),
    lfc_a_column = character(), lfc_b_column = character(),
    lfc_effect_a = numeric(), lfc_effect_b = numeric(),
    stringsAsFactors = FALSE
  )
}

dc_empty_pairs <- function() {
  data.frame(
    pair_id = character(),
    method_key_a = character(), method_label_a = character(),
    estimate_type_a = character(), is_shrunken_a = logical(),
    effect_lfc_column_a = character(), threshold_lfc_column_a = character(),
    threshold_lfc_fallback_a = logical(), threshold_lfc_note_a = character(),
    method_key_b = character(), method_label_b = character(),
    estimate_type_b = character(), is_shrunken_b = logical(),
    effect_lfc_column_b = character(), threshold_lfc_column_b = character(),
    threshold_lfc_fallback_b = logical(), threshold_lfc_note_b = character(),
    n_genes_a = integer(), n_genes_b = integer(), n_shared_genes = integer(),
    n_genes_a_only = integer(), n_genes_b_only = integer(),
    n_shared_finite_log2fc = integer(),
    n_shared_finite_threshold_log2fc = integer(),
    pearson_log2fc = numeric(), spearman_log2fc = numeric(), kendall_log2fc = numeric(),
    n_sign_disagreements = integer(), fraction_sign_disagreements = numeric(),
    n_shared_at_least_one_abs_lfc_threshold = integer(),
    n_sign_disagreements_threshold = integer(),
    fraction_sign_disagreements_threshold = numeric(),
    n_shared_both_abs_lfc_threshold = integer(),
    n_sign_disagreements_both_threshold = integer(),
    fraction_sign_disagreements_both_threshold = numeric(),
    n_significant_a = integer(), n_significant_b = integer(),
    n_both_significant = integer(), n_significant_a_only = integer(),
    n_significant_b_only = integer(), n_significant_union = integer(),
    jaccard_significant = numeric(),
    fraction_of_a_significant_shared = numeric(),
    fraction_of_b_significant_shared = numeric(),
    n_both_significant_same_direction = integer(),
    n_both_significant_opposite_direction = integer(),
    padj_cutoff = numeric(), lfc_cutoff = numeric(),
    stringsAsFactors = FALSE
  )
}

dc_pair_lfc_columns <- function(method, prep) {
  prep_ok <- !is.null(prep) && isTRUE(prep$ok)
  effect_col <- if (prep_ok && !is.null(prep$effect_lfc_col_used)) {
    prep$effect_lfc_col_used
  } else if (!is.null(method$effect_lfc_column)) {
    method$effect_lfc_column
  } else if (!is.null(method$lfc_col)) {
    method$lfc_col
  } else NA_character_
  threshold_col <- if (prep_ok && !is.null(prep$threshold_lfc_col_used)) {
    prep$threshold_lfc_col_used
  } else if (!is.null(method$threshold_lfc_column)) {
    method$threshold_lfc_column
  } else effect_col
  list(
    effect = as.character(effect_col),
    threshold = as.character(threshold_col),
    fallback = if (prep_ok) isTRUE(prep$threshold_lfc_fallback) else NA,
    note = if (prep_ok && !is.null(prep$threshold_lfc_note)) {
      prep$threshold_lfc_note
    } else NA_character_
  )
}

dc_compare_pair <- function(method_a, method_b, prep_a, prep_b, thresholds) {
  th <- dc_normalize_thresholds(thresholds)
  padj_cut <- th$padj_cutoff
  lfc_cut <- th$lfc_cutoff
  a <- prep_a$df
  b <- prep_b$df
  meta_a <- dc_pair_lfc_columns(method_a, prep_a)
  meta_b <- dc_pair_lfc_columns(method_b, prep_b)
  a_thr <- if ("lfc_threshold" %in% names(a)) a$lfc_threshold else a$lfc
  b_thr <- if ("lfc_threshold" %in% names(b)) b$lfc_threshold else b$lfc
  da <- data.frame(gene_id = a$gene_id, lfc_a = a$lfc, lfc_thr_a = a_thr,
                   padj_a = a$padj, stringsAsFactors = FALSE)
  db <- data.frame(gene_id = b$gene_id, lfc_b = b$lfc, lfc_thr_b = b_thr,
                   padj_b = b$padj, stringsAsFactors = FALSE)
  m <- merge(da, db, by = "gene_id", all = FALSE, sort = FALSE)
  n_shared <- as.integer(nrow(m))
  # Effect LFC (shrunken for DESeq2+apeglm) is used for correlations/effect sizes.
  fin_eff <- if (n_shared) is.finite(m$lfc_a) & is.finite(m$lfc_b) else logical(0)
  n_fin_eff <- as.integer(sum(fin_eff))
  # Threshold LFC (unshrunken MLE when available) is used for thresholds/overlaps.
  fin <- if (n_shared) is.finite(m$lfc_thr_a) & is.finite(m$lfc_thr_b) else logical(0)
  n_fin <- as.integer(sum(fin))

  corr <- function(method) {
    if (n_fin_eff < DC_MIN_CORRELATION_GENES) return(NA_real_)
    x <- m$lfc_a[fin_eff]
    y <- m$lfc_b[fin_eff]
    sx <- stats::sd(x); sy <- stats::sd(y)
    if (!is.finite(sx) || sx <= 0 || !is.finite(sy) || sy <= 0) return(NA_real_)
    val <- tryCatch(suppressWarnings(stats::cor(x, y, method = method)),
                    error = function(e) NA_real_)
    if (!is.finite(val)) NA_real_ else as.numeric(val)
  }
  pearson <- corr("pearson")
  spearman <- corr("spearman")
  kendall <- corr("kendall")

  opp <- if (n_shared) {
    fin & ((m$lfc_thr_a > 0 & m$lfc_thr_b < 0) | (m$lfc_thr_a < 0 & m$lfc_thr_b > 0))
  } else logical(0)
  n_opp <- as.integer(sum(opp))
  frac_opp <- if (n_fin > 0L) n_opp / n_fin else NA_real_

  abs_max <- if (n_shared) pmax(abs(m$lfc_thr_a), abs(m$lfc_thr_b)) else numeric(0)
  any_thr <- if (n_shared) fin & (abs_max >= lfc_cut) else logical(0)
  n_any_thr <- as.integer(sum(any_thr))
  n_opp_thr <- as.integer(sum(opp & any_thr))
  frac_opp_thr <- if (n_any_thr > 0L) n_opp_thr / n_any_thr else NA_real_

  both_thr <- if (n_shared) {
    fin & abs(m$lfc_thr_a) >= lfc_cut & abs(m$lfc_thr_b) >= lfc_cut
  } else logical(0)
  n_both_thr <- as.integer(sum(both_thr))
  n_opp_both_thr <- as.integer(sum(opp & both_thr))
  frac_opp_both <- if (n_both_thr > 0L) n_opp_both_thr / n_both_thr else NA_real_

  sig_a <- if (n_shared) {
    is.finite(m$padj_a) & is.finite(m$lfc_thr_a) &
      m$padj_a < padj_cut & abs(m$lfc_thr_a) >= lfc_cut
  } else logical(0)
  sig_b <- if (n_shared) {
    is.finite(m$padj_b) & is.finite(m$lfc_thr_b) &
      m$padj_b < padj_cut & abs(m$lfc_thr_b) >= lfc_cut
  } else logical(0)
  n_sa <- as.integer(sum(sig_a))
  n_sb <- as.integer(sum(sig_b))
  both_sig <- sig_a & sig_b
  n_both_sig <- as.integer(sum(both_sig))
  n_union <- as.integer(sum(sig_a | sig_b))
  same_dir <- if (n_shared) {
    both_sig & ((m$lfc_thr_a > 0 & m$lfc_thr_b > 0) | (m$lfc_thr_a < 0 & m$lfc_thr_b < 0))
  } else logical(0)
  opp_dir <- both_sig & opp
  n_same_dir <- as.integer(sum(same_dir))
  n_opp_dir <- as.integer(sum(opp_dir))
  num_or_na <- function(num, den) if (den > 0) num / den else NA_real_

  metrics <- data.frame(
    pair_id = paste(method_a$key, method_b$key, sep = "__"),
    method_key_a = method_a$key, method_label_a = method_a$label,
    estimate_type_a = method_a$estimate_type, is_shrunken_a = isTRUE(method_a$is_shrunken),
    effect_lfc_column_a = meta_a$effect,
    threshold_lfc_column_a = meta_a$threshold,
    threshold_lfc_fallback_a = meta_a$fallback,
    threshold_lfc_note_a = meta_a$note,
    method_key_b = method_b$key, method_label_b = method_b$label,
    estimate_type_b = method_b$estimate_type, is_shrunken_b = isTRUE(method_b$is_shrunken),
    effect_lfc_column_b = meta_b$effect,
    threshold_lfc_column_b = meta_b$threshold,
    threshold_lfc_fallback_b = meta_b$fallback,
    threshold_lfc_note_b = meta_b$note,
    n_genes_a = as.integer(nrow(a)), n_genes_b = as.integer(nrow(b)),
    n_shared_genes = n_shared,
    n_genes_a_only = as.integer(nrow(a) - n_shared),
    n_genes_b_only = as.integer(nrow(b) - n_shared),
    n_shared_finite_log2fc = n_fin_eff,
    n_shared_finite_threshold_log2fc = n_fin,
    pearson_log2fc = pearson, spearman_log2fc = spearman, kendall_log2fc = kendall,
    n_sign_disagreements = n_opp,
    fraction_sign_disagreements = frac_opp,
    n_shared_at_least_one_abs_lfc_threshold = n_any_thr,
    n_sign_disagreements_threshold = n_opp_thr,
    fraction_sign_disagreements_threshold = frac_opp_thr,
    n_shared_both_abs_lfc_threshold = n_both_thr,
    n_sign_disagreements_both_threshold = n_opp_both_thr,
    fraction_sign_disagreements_both_threshold = frac_opp_both,
    n_significant_a = n_sa, n_significant_b = n_sb,
    n_both_significant = n_both_sig,
    n_significant_a_only = as.integer(n_sa - n_both_sig),
    n_significant_b_only = as.integer(n_sb - n_both_sig),
    n_significant_union = n_union,
    jaccard_significant = num_or_na(n_both_sig, n_union),
    fraction_of_a_significant_shared = num_or_na(n_both_sig, n_sa),
    fraction_of_b_significant_shared = num_or_na(n_both_sig, n_sb),
    n_both_significant_same_direction = n_same_dir,
    n_both_significant_opposite_direction = n_opp_dir,
    padj_cutoff = padj_cut, lfc_cutoff = lfc_cut,
    stringsAsFactors = FALSE
  )

  if (n_shared > 0L && any(opp)) {
    idx <- which(opp)
    dis <- data.frame(
      pair_id = paste(method_a$key, method_b$key, sep = "__"),
      method_key_a = method_a$key, method_key_b = method_b$key,
      gene_id = m$gene_id[idx],
      lfc_a = m$lfc_thr_a[idx], lfc_b = m$lfc_thr_b[idx],
      abs_lfc_max = abs_max[idx],
      exceeds_lfc_cutoff = abs_max[idx] >= lfc_cut,
      padj_a = m$padj_a[idx], padj_b = m$padj_b[idx],
      significant_a = sig_a[idx], significant_b = sig_b[idx],
      both_significant = both_sig[idx],
      padj_cutoff = padj_cut, lfc_cutoff = lfc_cut,
      lfc_a_column = meta_a$threshold, lfc_b_column = meta_b$threshold,
      lfc_effect_a = m$lfc_a[idx], lfc_effect_b = m$lfc_b[idx],
      stringsAsFactors = FALSE
    )
  } else {
    dis <- dc_empty_disagreements()
  }
  list(metrics = metrics, disagreements = dis)
}

dc_empty_intersections <- function(keys = character()) {
  out <- data.frame(
    intersection_id = character(), set_label = character(), set_keys = character(),
    stringsAsFactors = FALSE
  )
  for (k in keys) out[[paste0("in_", k)]] <- integer()
  out$n_genes <- integer()
  out$n_genes_all_up <- integer()
  out$n_genes_all_down <- integer()
  out$n_genes_consistent_direction <- integer()
  out$n_genes_discordant_direction <- integer()
  out
}

dc_intersections <- function(tables, methods, thresholds) {
  th <- dc_normalize_thresholds(thresholds)
  keys <- vapply(methods, function(m) m$key, character(1))
  labels <- vapply(methods, function(m) m$label, character(1))
  if (!length(keys)) return(dc_empty_intersections(character()))
  sig_sets <- lapply(keys, function(k) {
    d <- tables[[k]]
    if (is.null(d) || !nrow(d)) return(character())
    lfc_thr <- if ("lfc_threshold" %in% names(d)) d$lfc_threshold else d$lfc
    keep <- is.finite(lfc_thr) & is.finite(d$padj) &
      d$padj < th$padj_cutoff & abs(lfc_thr) >= th$lfc_cutoff
    as.character(d$gene_id[keep])
  })
  names(sig_sets) <- keys
  all_genes <- sort(unique(unlist(sig_sets, use.names = FALSE)))
  if (!length(all_genes)) return(dc_empty_intersections(keys))
  membership <- vapply(keys, function(k) all_genes %in% sig_sets[[k]],
                       logical(length(all_genes)))
  if (!is.matrix(membership)) {
    membership <- matrix(membership, ncol = length(keys))
  }
  colnames(membership) <- keys
  lfc_lookup <- lapply(keys, function(k) {
    d <- tables[[k]]
    lfc_thr <- if ("lfc_threshold" %in% names(d)) d$lfc_threshold else d$lfc
    stats::setNames(as.numeric(lfc_thr), as.character(d$gene_id))
  })
  names(lfc_lookup) <- keys
  rn <- apply(membership, 1L, function(r) paste(as.integer(r), collapse = ""))
  pattern_levels <- unique(rn)
  membership_cols <- paste0("in_", keys)
  rows <- lapply(pattern_levels, function(pat) {
    idx <- which(rn == pat)
    genes <- all_genes[idx]
    bits <- membership[idx[1L], ]
    members <- keys[bits]
    lfcs <- lapply(members, function(k) unname(lfc_lookup[[k]][genes]))
    if (length(members) >= 2L) {
      mat <- do.call(cbind, lfcs)
      all_up <- apply(mat > 0, 1L, all)
      all_down <- apply(mat < 0, 1L, all)
    } else {
      mat <- matrix(lfcs[[1L]], ncol = 1L)
      all_up <- mat[, 1L] > 0
      all_down <- mat[, 1L] < 0
    }
    consistent <- all_up | all_down
    out <- data.frame(
      set_label = paste(labels[bits], collapse = " & "),
      set_keys = paste(members, collapse = " & "),
      stringsAsFactors = FALSE
    )
    for (j in seq_along(keys)) out[[membership_cols[j]]] <- as.integer(bits[j])
    out$n_genes <- as.integer(length(genes))
    out$n_genes_all_up <- as.integer(sum(all_up, na.rm = TRUE))
    out$n_genes_all_down <- as.integer(sum(all_down, na.rm = TRUE))
    out$n_genes_consistent_direction <- as.integer(sum(consistent, na.rm = TRUE))
    out$n_genes_discordant_direction <- as.integer(sum(!consistent, na.rm = TRUE))
    out
  })
  df <- do.call(rbind, rows)
  df <- df[order(-df$n_genes, df$set_keys), , drop = FALSE]
  df$intersection_id <- sprintf("I%02d", seq_len(nrow(df)))
  df <- df[, c("intersection_id", "set_label", "set_keys", membership_cols,
               "n_genes", "n_genes_all_up", "n_genes_all_down",
               "n_genes_consistent_direction", "n_genes_discordant_direction"),
           drop = FALSE]
  rownames(df) <- NULL
  df
}

# ---------------------------------------------------------------------------
# Four-method consensus/robust DE evidence (issue #76)
# ---------------------------------------------------------------------------
dc_consensus_base_columns <- function() {
  c(
    "model_slug", "model_name", "gene_id",
    "consensus_status", "consensus_direction",
    "n_methods_available", "n_methods_significant",
    "n_methods_significant_up", "n_methods_significant_down",
    "n_methods_agreeing", "min_padj", "max_abs_log2fc",
    "consensus_score", "consensus_rank",
    "significant_methods", "significant_up_methods",
    "significant_down_methods", "missing_methods"
  )
}

dc_consensus_method_columns <- function(key) {
  paste0(
    c("m_threshold_lfc_", "m_effect_lfc_", "m_padj_", "m_significant_",
      "m_direction_", "m_evidence_status_", "m_evidence_reason_"),
    key
  )
}

dc_empty_consensus_genes <- function(keys = character()) {
  df <- data.frame(
    model_slug = character(), model_name = character(), gene_id = character(),
    consensus_status = character(), consensus_direction = character(),
    n_methods_available = integer(), n_methods_significant = integer(),
    n_methods_significant_up = integer(), n_methods_significant_down = integer(),
    n_methods_agreeing = integer(), min_padj = numeric(),
    max_abs_log2fc = numeric(), consensus_score = numeric(),
    consensus_rank = integer(),
    significant_methods = character(), significant_up_methods = character(),
    significant_down_methods = character(), missing_methods = character(),
    stringsAsFactors = FALSE
  )
  for (k in keys) {
    df[[paste0("m_threshold_lfc_", k)]] <- numeric()
    df[[paste0("m_effect_lfc_", k)]] <- numeric()
    df[[paste0("m_padj_", k)]] <- numeric()
    df[[paste0("m_significant_", k)]] <- logical()
    df[[paste0("m_direction_", k)]] <- character()
    df[[paste0("m_evidence_status_", k)]] <- character()
    df[[paste0("m_evidence_reason_", k)]] <- character()
  }
  df
}

dc_consensus_summary_row <- function(model_slug, model_name, status, reason,
                                     policy, keys, usable_keys, missing_keys,
                                     genes = NULL, candidate_keys = keys) {
  ok <- identical(status, "ok") && is.data.frame(genes)
  n_genes <- if (ok) as.integer(nrow(genes)) else NA_integer_
  cnt <- function(pred) {
    if (!ok) return(NA_integer_)
    as.integer(sum(pred))
  }
  st <- if (ok) as.character(genes$consensus_status) else character()
  dir <- if (ok) as.character(genes$consensus_direction) else character()
  up_sig <- if (ok) as.integer(genes$n_methods_significant_up) else integer()
  down_sig <- if (ok) as.integer(genes$n_methods_significant_down) else integer()
  data.frame(
    model_slug = as.character(model_slug),
    model_name = as.character(model_name),
    status = as.character(status),
    status_reason = if (is.null(reason)) NA_character_ else as.character(reason),
    enabled = isTRUE(policy$enabled),
    min_methods = as.integer(policy$min_methods),
    padj_cutoff = as.numeric(policy$padj_cutoff),
    lfc_cutoff = as.numeric(policy$lfc_cutoff),
    rule = DC_CONSENSUS_RULE,
    n_methods_candidates = as.integer(length(candidate_keys)),
    n_methods_usable = as.integer(length(usable_keys)),
    n_methods_missing = as.integer(length(missing_keys)),
    usable_methods = paste(usable_keys, collapse = ";"),
    missing_methods = paste(missing_keys, collapse = ";"),
    n_genes = n_genes,
    n_robust_consensus = cnt(st == "robust_consensus"),
    n_robust_consensus_up = cnt(st == "robust_consensus" & dir == "up"),
    n_robust_consensus_down = cnt(st == "robust_consensus" & dir == "down"),
    n_direction_conflict = cnt(st == "direction_conflict"),
    n_method_disagreement = cnt(st == "method_disagreement"),
    n_method_disagreement_up = cnt(st == "method_disagreement" & up_sig > 0 & down_sig == 0),
    n_method_disagreement_down = cnt(st == "method_disagreement" & down_sig > 0 & up_sig == 0),
    n_not_significant = cnt(st == "not_significant"),
    n_insufficient_methods = cnt(st == "insufficient_methods"),
    stringsAsFactors = FALSE
  )
}

dc_compute_consensus <- function(methods, prepared, direction, thresholds,
                                 model_slug = NA_character_,
                                 model_name = NA_character_) {
  th <- if (!is.null(thresholds$consensus)) thresholds else dc_normalize_thresholds(thresholds)
  policy <- th$consensus
  if (is.null(methods)) methods <- list()
  is_descriptive <- any(vapply(methods, function(m) {
    identical(as.character(m$key), DC_DESCRIPTIVE_KEY) ||
      identical(as.character(m$family), "descriptive")
  }, logical(1)))
  is_correlation <- any(vapply(methods, function(m) {
    dc_is_correlation_key(as.character(m$key)) ||
      identical(as.character(m$family), "correlation")
  }, logical(1)))
  cand <- Filter(function(m) {
    !identical(as.character(m$key), DC_DESCRIPTIVE_KEY) &&
      !identical(as.character(m$family), "descriptive") &&
      !dc_is_correlation_key(as.character(m$key)) &&
      !identical(as.character(m$family), "correlation")
  }, methods)
  candidate_keys <- vapply(cand, function(m) as.character(m$key), character(1))
  method_by_key <- stats::setNames(cand, candidate_keys)
  usable_flag <- vapply(cand, function(m) {
    identical(m$status, "ok") && !is.null(prepared[[m$key]]) && isTRUE(prepared[[m$key]]$ok)
  }, logical(1))
  usable_keys <- candidate_keys[usable_flag]
  missing_keys <- candidate_keys[!usable_flag]

  status <- "ok"
  reason <- NULL
  if (is_descriptive) {
    status <- "not_applicable"
    reason <- paste0(
      "descriptive two-sample log2FC-only mode (no inferential p-values); ",
      "inferential consensus not applicable"
    )
  } else if (is_correlation) {
    status <- "not_applicable"
    reason <- paste0(
      "correlation main-test mode (reports corr_r/p_value/BH padj, not log2FC); ",
      "inferential log2FC consensus not applicable"
    )
  } else if (!isTRUE(policy$enabled)) {
    status <- "disabled"
    reason <- "de_comparison.consensus.enabled=false"
  } else if (identical(direction$status, "skipped")) {
    status <- "skipped"
    reason <- direction$reason
  } else if (!identical(direction$status, "ok")) {
    status <- "skipped"
    reason <- sprintf("effect direction not verified (%s): %s",
                      direction$status, direction$reason)
  } else if (!length(usable_keys)) {
    status <- "skipped"
    reason <- "no usable inferential methods resolved from the modern_de manifest"
  }

  if (!identical(status, "ok")) {
    genes <- dc_empty_consensus_genes(candidate_keys)
    summary <- dc_consensus_summary_row(
      model_slug, model_name, status, reason, policy,
      candidate_keys, usable_keys, missing_keys, NULL, candidate_keys
    )
    return(list(
      genes = genes, summary = summary, status = status, reason = reason,
      policy = policy, n_genes = NA_integer_, usable_keys = usable_keys,
      missing_methods = missing_keys, caveat = DC_CONSENSUS_CAVEAT
    ))
  }

  universe <- sort(unique(unlist(lapply(usable_keys, function(k) {
    prepared[[k]]$df$gene_id
  }), use.names = FALSE)))
  n <- length(universe)
  cols <- list()
  for (k in candidate_keys) {
    m <- method_by_key[[k]]
    if (!(k %in% usable_keys)) {
      st_code <- if (identical(m$status, "skipped")) "method_skipped"
                 else if (identical(m$status, "error")) "method_error"
                 else "method_missing"
      rsn <- if (length(m$status_reason) == 1L && !is.na(m$status_reason) &&
                 nzchar(as.character(m$status_reason))) {
        as.character(m$status_reason)
      } else {
        as.character(m$status)
      }
      cols[[paste0("m_threshold_lfc_", k)]] <- rep(NA_real_, n)
      cols[[paste0("m_effect_lfc_", k)]] <- rep(NA_real_, n)
      cols[[paste0("m_padj_", k)]] <- rep(NA_real_, n)
      cols[[paste0("m_significant_", k)]] <- rep(FALSE, n)
      cols[[paste0("m_direction_", k)]] <- rep(NA_character_, n)
      cols[[paste0("m_evidence_status_", k)]] <- rep(st_code, n)
      cols[[paste0("m_evidence_reason_", k)]] <- rep(rsn, n)
      next
    }
    prep <- prepared[[k]]
    d <- prep$df
    idx <- match(universe, d$gene_id)
    present <- !is.na(idx)
    thr <- rep(NA_real_, n)
    eff <- rep(NA_real_, n)
    padj <- rep(NA_real_, n)
    if (any(present)) {
      thr[present] <- d$lfc_threshold[idx[present]]
      eff[present] <- d$lfc[idx[present]]
      padj[present] <- d$padj[idx[present]]
    }
    finite <- present & is.finite(thr) & is.finite(padj)
    sig <- finite & padj < policy$padj_cutoff & abs(thr) >= policy$lfc_cutoff
    direction_col <- rep(NA_character_, n)
    ok_idx <- which(finite)
    if (length(ok_idx)) {
      direction_col[ok_idx] <- ifelse(
        sig[ok_idx] & thr[ok_idx] > 0, "up",
        ifelse(sig[ok_idx] & thr[ok_idx] < 0, "down", "none")
      )
    }
    ev_status <- rep(NA_character_, n)
    ev_status[!present] <- "gene_absent"
    ev_status[present & !finite] <- "non_finite"
    ev_status[finite] <- "ok"
    ev_reason <- rep(NA_character_, n)
    ev_reason[!present] <- "gene_id absent from method table"
    ev_reason[present & !finite] <- "non-finite threshold_lfc_column or padj"
    cols[[paste0("m_threshold_lfc_", k)]] <- thr
    cols[[paste0("m_effect_lfc_", k)]] <- eff
    cols[[paste0("m_padj_", k)]] <- padj
    cols[[paste0("m_significant_", k)]] <- sig
    cols[[paste0("m_direction_", k)]] <- direction_col
    cols[[paste0("m_evidence_status_", k)]] <- ev_status
    cols[[paste0("m_evidence_reason_", k)]] <- ev_reason
  }

  # Aggregate over usable inferential methods only (N = length(usable_keys)).
  n_available <- length(usable_keys)
  sig_mat <- do.call(cbind, lapply(usable_keys, function(k) cols[[paste0("m_significant_", k)]]))
  if (!is.matrix(sig_mat)) sig_mat <- matrix(sig_mat, nrow = n, ncol = length(usable_keys))
  dir_mat <- do.call(cbind, lapply(usable_keys, function(k) cols[[paste0("m_direction_", k)]]))
  if (!is.matrix(dir_mat)) dir_mat <- matrix(dir_mat, nrow = n, ncol = length(usable_keys))
  padj_mat <- do.call(cbind, lapply(usable_keys, function(k) cols[[paste0("m_padj_", k)]]))
  if (!is.matrix(padj_mat)) padj_mat <- matrix(padj_mat, nrow = n, ncol = length(usable_keys))
  thr_mat <- do.call(cbind, lapply(usable_keys, function(k) cols[[paste0("m_threshold_lfc_", k)]]))
  if (!is.matrix(thr_mat)) thr_mat <- matrix(thr_mat, nrow = n, ncol = length(usable_keys))
  sig_mat[is.na(sig_mat)] <- FALSE
  n_sig <- as.integer(rowSums(sig_mat))
  n_up <- as.integer(rowSums(sig_mat & dir_mat == "up", na.rm = TRUE))
  n_down <- as.integer(rowSums(sig_mat & dir_mat == "down", na.rm = TRUE))
  n_agree <- as.integer(pmax(n_up, n_down))
  k <- as.integer(policy$min_methods)
  insufficient <- rep(n_available < k, n)
  consensus_status <- as.character(ifelse(
    insufficient, "insufficient_methods",
    ifelse(n_up > 0L & n_down > 0L, "direction_conflict",
           ifelse(n_agree >= k, "robust_consensus",
                  ifelse(n_sig == 0L, "not_significant", "method_disagreement")))
  ))
  consensus_direction <- as.character(ifelse(
    consensus_status == "robust_consensus",
    ifelse(n_up >= n_down, "up", "down"),
    ifelse(consensus_status == "direction_conflict", "mixed", "none")
  ))
  if (n == 0L) {
    consensus_status <- character(0)
    consensus_direction <- character(0)
  }
  if (n > 0L) {
    min_padj <- apply(padj_mat, 1L, function(x) {
      x <- x[is.finite(x)]
      if (length(x)) min(x) else NA_real_
    })
    max_abs <- apply(thr_mat, 1L, function(x) {
      x <- x[is.finite(x)]
      if (length(x)) max(abs(x)) else NA_real_
    })
  } else {
    min_padj <- numeric(0)
    max_abs <- numeric(0)
  }
  sig_keys <- lapply(seq_len(n), function(i) usable_keys[which(sig_mat[i, ])])
  up_keys <- lapply(seq_len(n), function(i) usable_keys[which(sig_mat[i, ] & dir_mat[i, ] == "up")])
  down_keys <- lapply(seq_len(n), function(i) usable_keys[which(sig_mat[i, ] & dir_mat[i, ] == "down")])
  consensus_score <- if (n_available > 0L) n_agree / n_available else rep(NA_real_, n)

  out <- data.frame(
    model_slug = rep(as.character(model_slug), n),
    model_name = rep(as.character(model_name), n),
    gene_id = universe,
    consensus_status = as.character(consensus_status),
    consensus_direction = as.character(consensus_direction),
    n_methods_available = rep(as.integer(n_available), n),
    n_methods_significant = n_sig,
    n_methods_significant_up = n_up,
    n_methods_significant_down = n_down,
    n_methods_agreeing = n_agree,
    min_padj = as.numeric(min_padj),
    max_abs_log2fc = as.numeric(max_abs),
    consensus_score = as.numeric(consensus_score),
    consensus_rank = rep(NA_integer_, n),
    significant_methods = vapply(sig_keys, paste, character(1), collapse = ";"),
    significant_up_methods = vapply(up_keys, paste, character(1), collapse = ";"),
    significant_down_methods = vapply(down_keys, paste, character(1), collapse = ";"),
    missing_methods = rep(paste(missing_keys, collapse = ";"), n),
    stringsAsFactors = FALSE
  )
  for (kkey in candidate_keys) {
    for (col in dc_consensus_method_columns(kkey)) out[[col]] <- cols[[col]]
  }
  out <- out[, c(dc_consensus_base_columns(),
                 unlist(lapply(candidate_keys, dc_consensus_method_columns))),
             drop = FALSE]
  if (n > 0L) {
    ord <- order(
      -out$n_methods_agreeing,
      ifelse(is.na(out$min_padj), Inf, out$min_padj),
      -ifelse(is.na(out$max_abs_log2fc), -Inf, out$max_abs_log2fc),
      out$gene_id,
      method = "radix"
    )
    out$consensus_rank <- integer(n)
    out$consensus_rank[ord] <- seq_len(n)
    out <- out[ord, , drop = FALSE]
    rownames(out) <- NULL
  }
  summary <- dc_consensus_summary_row(
    model_slug, model_name, status, reason, policy,
    candidate_keys, usable_keys, missing_keys, out, candidate_keys
  )
  list(
    genes = out, summary = summary, status = status, reason = reason,
    policy = policy, n_genes = as.integer(nrow(out)),
    usable_keys = usable_keys, missing_methods = missing_keys,
    caveat = DC_CONSENSUS_CAVEAT
  )
}

dc_build_comparison <- function(manifest, modern_dir, thresholds = NULL,
                                table_reader = NULL) {
  th <- dc_normalize_thresholds(thresholds)
  if (is.null(table_reader)) {
    table_reader <- function(path) {
      if (!requireNamespace("data.table", quietly = TRUE)) {
        stop("Package data.table is required to read DE tables")
      }
      as.data.frame(data.table::fread(path, sep = "\t", header = TRUE,
                                      data.table = FALSE, showProgress = FALSE))
    }
  }
  methods <- dc_resolve_methods(manifest, modern_dir)
  direction <- dc_direction_info(manifest)
  prepared <- list()
  for (m in methods) {
    if (!identical(m$status, "ok")) next
    fp <- file.path(modern_dir, m$file)
    if (!file.exists(fp) || dir.exists(fp)) {
      prepared[[m$key]] <- list(ok = FALSE,
                                reason = sprintf("DE table not found: %s", m$file))
      next
    }
    df <- tryCatch(table_reader(fp), error = function(e) e)
    if (inherits(df, "error")) {
      prepared[[m$key]] <- list(
        ok = FALSE,
        reason = sprintf("cannot read DE table %s: %s", m$file, conditionMessage(df))
      )
      next
    }
    prepared[[m$key]] <- dc_prepare_table(df, m)
  }
  overview <- dc_overview_df(methods, prepared, direction, th)
  lfc_columns <- if (length(methods)) {
    rows <- lapply(methods, function(m) {
      prep <- prepared[[m$key]]
      meta <- dc_pair_lfc_columns(m, prep)
      data.frame(
        method_key = as.character(m$key),
        source_file = as.character(m$file),
        status = as.character(m$status),
        estimate_type = as.character(m$estimate_type),
        is_shrunken = isTRUE(m$is_shrunken),
        effect_lfc_column = meta$effect,
        threshold_lfc_column = meta$threshold,
        threshold_lfc_fallback = meta$fallback,
        threshold_lfc_note = meta$note,
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
  } else {
    data.frame(
      method_key = character(), source_file = character(), status = character(),
      estimate_type = character(), is_shrunken = logical(),
      effect_lfc_column = character(), threshold_lfc_column = character(),
      threshold_lfc_fallback = logical(), threshold_lfc_note = character(),
      stringsAsFactors = FALSE
    )
  }
  usable_methods <- methods[vapply(methods, function(m) {
    identical(m$status, "ok") && !is.null(prepared[[m$key]]) &&
      isTRUE(prepared[[m$key]]$ok)
  }, logical(1))]
  keys <- vapply(usable_methods, function(m) m$key, character(1))
  tables <- lapply(usable_methods, function(m) prepared[[m$key]]$df)
  names(tables) <- keys

  pairs <- dc_empty_pairs()
  disagreements <- dc_empty_disagreements()
  intersections <- dc_empty_intersections(keys)
  comparison_performed <- FALSE
  status <- "ok"
  reason <- NULL
  if (identical(direction$status, "skipped")) {
    status <- "skipped"
    reason <- direction$reason
  } else if (!identical(direction$status, "ok")) {
    status <- "skipped"
    reason <- sprintf("effect direction not verified (%s): %s",
                      direction$status, direction$reason)
  } else if (length(usable_methods) == 0L) {
    status <- "no_usable_methods"
    reason <- "no usable inferential DE tables resolved from the modern_de manifest"
  } else if (length(usable_methods) < 2L) {
    status <- "insufficient_methods"
    reason <- sprintf(paste0(
      "only %d usable method (%s); pairwise comparison, overlaps and UpSet ",
      "require at least 2 methods"), length(usable_methods), keys[1L])
  } else {
    comparison_performed <- TRUE
    combos <- utils::combn(length(usable_methods), 2L)
    p_list <- list()
    d_list <- list()
    for (j in seq_len(ncol(combos))) {
      ia <- combos[1L, j]
      ib <- combos[2L, j]
      ma <- usable_methods[[ia]]
      mb <- usable_methods[[ib]]
      cmp <- dc_compare_pair(ma, mb, prepared[[ma$key]], prepared[[mb$key]], th)
      p_list[[length(p_list) + 1L]] <- cmp$metrics
      d_list[[length(d_list) + 1L]] <- cmp$disagreements
    }
    pairs <- do.call(rbind, p_list)
    rownames(pairs) <- NULL
    disagreements <- do.call(rbind, d_list)
    rownames(disagreements) <- NULL
    if (nrow(disagreements)) {
      disagreements <- disagreements[order(disagreements$pair_id,
                                           -disagreements$abs_lfc_max,
                                           disagreements$gene_id), , drop = FALSE]
      rownames(disagreements) <- NULL
    }
    intersections <- dc_intersections(tables, usable_methods, th)
  }
  m_slug <- dc_scalar(manifest$slug)
  m_model <- dc_scalar(manifest$model)
  consensus <- dc_compute_consensus(
    methods, prepared, direction, th,
    model_slug = if (is.null(m_slug)) NA_character_ else m_slug,
    model_name = if (is.null(m_model)) NA_character_ else m_model
  )
  list(
    status = status, reason = reason,
    comparison_performed = comparison_performed,
    direction = direction, methods = methods,
    usable_methods = usable_methods, usable_keys = keys,
    overview = overview, pairs = pairs, disagreements = disagreements,
    intersections = intersections, thresholds = th,
    thresholds_df = dc_thresholds_df(th, lfc_columns),
    lfc_columns = lfc_columns,
    lfc_column_policy = DC_LFC_COLUMN_POLICY_NOTE,
    consensus = consensus
  )
}

# ---------------------------------------------------------------------------
# UpSet-like plot data and rendering
# ---------------------------------------------------------------------------

dc_plot_data <- function(intersections, methods, thresholds) {
  th <- dc_normalize_thresholds(thresholds)
  keys <- vapply(methods, function(m) m$key, character(1))
  labels <- vapply(methods, function(m) m$label, character(1))
  empty <- list(
    bars = data.frame(intersection_id = character(), n_genes = integer(),
                      set_label = character(), stringsAsFactors = FALSE),
    matrix = data.frame(intersection_id = character(), method_key = character(),
                        method_label = character(), member = logical(),
                        stringsAsFactors = FALSE),
    n_total = if (is.data.frame(intersections)) nrow(intersections) else 0L,
    truncated = FALSE, keys = keys, labels = labels
  )
  if (!is.data.frame(intersections) || !nrow(intersections) || !length(keys)) {
    return(empty)
  }
  max_n <- th$max_upset_intersections
  n_keep <- min(nrow(intersections), max_n)
  keep <- intersections[seq_len(n_keep), , drop = FALSE]
  bars <- data.frame(
    intersection_id = as.character(keep$intersection_id),
    n_genes = as.integer(keep$n_genes),
    set_label = as.character(keep$set_label),
    stringsAsFactors = FALSE
  )
  mat_rows <- list()
  for (i in seq_len(nrow(keep))) {
    for (j in seq_along(keys)) {
      col <- paste0("in_", keys[j])
      mem <- if (col %in% names(keep)) as.integer(keep[[col]][i]) == 1L else FALSE
      mat_rows[[length(mat_rows) + 1L]] <- data.frame(
        intersection_id = as.character(keep$intersection_id[i]),
        method_key = keys[j], method_label = labels[j],
        member = mem, stringsAsFactors = FALSE
      )
    }
  }
  list(
    bars = bars, matrix = do.call(rbind, mat_rows),
    n_total = nrow(intersections),
    truncated = nrow(intersections) > nrow(keep),
    keys = keys, labels = labels
  )
}

dc_draw_upset_plot <- function(plot_data, path, width = 9, height = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      !requireNamespace("grid", quietly = TRUE)) {
    stop("Packages ggplot2 and grid are required for the UpSet plot")
  }
  if (!is.data.frame(plot_data$bars) || !nrow(plot_data$bars)) {
    stop("No intersections to plot")
  }
  wrap_lab <- function(x, width = 22) {
    vapply(as.character(x), function(s) {
      paste(strwrap(s, width = width), collapse = "\n")
    }, character(1))
  }
  bars <- plot_data$bars
  bars$intersection_id <- factor(bars$intersection_id, levels = bars$intersection_id)
  bars$label_wrapped <- wrap_lab(bars$set_label, 22)
  p_top <- ggplot2::ggplot(bars, ggplot2::aes(x = intersection_id, y = n_genes)) +
    ggplot2::geom_col(fill = "#4c72b0", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = n_genes), vjust = -0.4, size = 3) +
    ggplot2::labs(
      title = "UpSet-style intersections of significant genes",
      subtitle = "Significant: padj < padj_cutoff and |log2FC| >= lfc_cutoff",
      x = NULL, y = "Genes in intersection"
    ) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank()
    )
  mat <- plot_data$matrix
  mat$intersection_id <- factor(mat$intersection_id,
                                levels = levels(bars$intersection_id))
  mat$method_label <- factor(mat$method_label, levels = rev(plot_data$labels))
  mat$member <- as.logical(mat$member)
  lab_map <- stats::setNames(bars$label_wrapped, as.character(bars$intersection_id))
  p_bottom <- ggplot2::ggplot(mat, ggplot2::aes(x = intersection_id, y = method_label)) +
    ggplot2::geom_point(ggplot2::aes(fill = member, size = member),
                        shape = 21, colour = "grey25") +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#1f77b4", `FALSE` = "grey92"),
                               guide = "none") +
    ggplot2::scale_size_manual(values = c(`TRUE` = 3.2, `FALSE` = 2.2),
                               guide = "none") +
    ggplot2::scale_x_discrete(labels = lab_map) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1, size = 7.5),
      panel.grid.major = ggplot2::element_line(colour = "grey93", linewidth = 0.2)
    )
  n_keys <- length(plot_data$labels)
  if (is.null(height)) height <- max(4.2, 2.6 + 0.42 * n_keys)
  draw <- function() {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
      nrow = 2L, ncol = 1L,
      heights = grid::unit(c(3, max(1.2, 0.45 * n_keys)), "null")
    )))
    grid::pushViewport(grid::viewport(layout.pos.row = 1L, layout.pos.col = 1L))
    grid::grid.draw(ggplot2::ggplotGrob(p_top))
    grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = 2L, layout.pos.col = 1L))
    grid::grid.draw(ggplot2::ggplotGrob(p_bottom))
    grid::popViewport()
    grid::popViewport()
  }
  ext <- tolower(tools::file_ext(path))
  if (ext == "pdf") {
    grDevices::pdf(path, width = width, height = height)
  } else {
    grDevices::png(path, width = width, height = height, units = "in", res = 150)
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  draw()
  invisible(path)
}

# ---------------------------------------------------------------------------
# Standalone HTML report
# ---------------------------------------------------------------------------

dc_html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "—"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

dc_cell_fmt <- function(v) {
  if (length(v) == 0L) return("—")
  v <- v[[1L]]
  if (is.null(v) || (length(v) == 1L && is.na(v))) return("—")
  if (is.logical(v)) return(if (isTRUE(v)) "TRUE" else "FALSE")
  if (is.numeric(v)) {
    if (!is.finite(v)) return("—")
    if (abs(v) > 0 && abs(v) < 1e-4) return(formatC(v, format = "e", digits = 2))
    return(format(signif(v, 4), scientific = FALSE, trim = TRUE))
  }
  s <- as.character(v)
  if (is.na(s) || !nzchar(s)) return("—")
  dc_html_escape(s)
}

dc_table_html <- function(df, caption = NULL, max_rows = NULL, locale = "en") {
  if (is.null(df) || !is.data.frame(df) || !nrow(df)) {
    return(paste0(
      if (!is.null(caption)) sprintf("<p><em>%s</em></p>", dc_html_escape(caption)) else "",
      "<p class=\"empty\">",
      dc_html_escape(rtrans_t("dc.empty", locale = locale)),
      "</p>"
    ))
  }
  if (!is.null(max_rows) && nrow(df) > max_rows) {
    df <- df[seq_len(max_rows), , drop = FALSE]
  }
  th <- paste0("<th>", dc_html_escape(names(df)), "</th>", collapse = "")
  body <- vapply(seq_len(nrow(df)), function(i) {
    cells <- vapply(df, function(col) dc_cell_fmt(col[i]), character(1))
    paste0("<tr>", paste0("<td>", cells, "</td>", collapse = ""), "</tr>")
  }, character(1))
  cap <- if (!is.null(caption)) {
    sprintf("<p class=\"caption\"><strong>%s</strong></p>", dc_html_escape(caption))
  } else ""
  sprintf("<div class=\"table-wrap\">%s<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>",
          cap, th, paste(body, collapse = "\n"))
}

dc_html_report <- function(result, meta, out_dir = NULL, plot_rel = NULL, locale = "en") {
  locale <- rtrans_normalize_locale(locale)
  loc_meta <- rtrans_locale_metadata(locale)
  orig_dc_table_html <- dc_table_html
  dc_table_html <- function(df, caption = NULL, max_rows = NULL) {
    orig_dc_table_html(df, caption = caption, max_rows = max_rows, locale = locale)
  }
  esc <- dc_html_escape
  thr <- result$thresholds
  dir_info <- result$direction
  status_txt <- if (is.null(result$reason) || !nzchar(result$reason)) {
    result$status
  } else {
    sprintf("%s: %s", result$status, result$reason)
  }
  lines <- c(
    "<!DOCTYPE html>",
    paste0("<html lang=\"", esc(locale), "\"><head><meta charset=\"utf-8\">"),
    paste0("<meta name=\"rtrans-locale\" content=\"", esc(locale), "\">"),
    paste0("<meta name=\"rtrans-locale-version\" content=\"",
           esc(loc_meta$locale_version), "\">"),
    "<title>RTrans DE method comparison</title>",
    "<style>",
    "body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:1.5rem auto;max-width:1500px;padding:0 1rem;color:#1b1b1b;line-height:1.45}",
    "h1{font-size:1.7rem}h2{font-size:1.25rem;margin-top:2rem;border-bottom:2px solid #e2e2e2;padding-bottom:.25rem}",
    ".table-wrap{overflow-x:auto;max-width:100%;margin:.5rem 0 1rem 0}",
    "table{border-collapse:collapse;font-size:.8rem;width:100%}",
    "th,td{border:1px solid #d7d7d7;padding:.25rem .4rem;text-align:left;vertical-align:top}",
    "th{background:#f3f5f8}",
    "tr:nth-child(even) td{background:#fafbfc}",
    ".empty{color:#666;font-style:italic}.caption{margin:.4rem 0 .15rem 0;font-size:.88rem}",
    ".caveat{background:#fff3e0;border-left:4px solid #e65100;padding:.7rem .9rem;margin:1rem 0}",
    ".note{background:#e8f5e9;border-left:4px solid #2e7d32;padding:.7rem .9rem;margin:1rem 0}",
    "figure{margin:1rem 0;padding:.5rem;border:1px solid #e2e2e2;border-radius:4px;background:#fff}",
    "figcaption{font-size:.82rem;color:#555;margin-top:.4rem}",
    "code{background:#f1f3f5;padding:.1rem .25rem;border-radius:3px;font-size:.85em}",
    "</style></head><body>",
    "<h1>RTrans differential expression method comparison</h1>",
    sprintf(paste0("<p>Model: <strong>%s</strong> (slug <code>%s</code>); organism: <code>%s</code>; ",
                   "generated: %s.</p>"),
            esc(meta$model), esc(meta$slug), esc(meta$organism), esc(meta$generated)),
    sprintf("<p>Status: <strong><code>%s</code></strong>; comparison performed: <strong>%s</strong>; usable methods: <strong>%d</strong>.</p>",
            esc(status_txt), if (isTRUE(result$comparison_performed)) "yes" else "no",
            length(result$usable_keys)),
    sprintf("<p>Tested effect: <code>%s</code>. Direction verification: <code>%s</code>%s</p>",
            esc(ifelse(is.na(dir_info$effect_description), "—", dir_info$effect_description)),
            esc(dir_info$status),
            if (!is.null(dir_info$reason) && nzchar(dir_info$reason)) {
              paste0(" (", esc(dir_info$reason), ")")
            } else ""),
    sprintf("<p>Effect metadata: contrast=<code>%s</code>; coefficient=<code>%s</code>; limma_effect=<code>%s</code>; DESeq2 coefficient=<code>%s</code>; sign note: %s</p>",
            esc(ifelse(is.na(dir_info$contrast), "—", dir_info$contrast)),
            esc(ifelse(is.na(dir_info$coefficient), "—", dir_info$coefficient)),
            esc(ifelse(is.na(dir_info$limma_effect), "—", dir_info$limma_effect)),
            esc(ifelse(is.na(dir_info$deseq2_coefficient), "—", dir_info$deseq2_coefficient)),
            esc(ifelse(is.na(dir_info$sign_adjustment_note), "—", dir_info$sign_adjustment_note))),
    sprintf("<div class=\"caveat\"><strong>Agreement on shared samples is not independent validation.</strong> %s</div>",
            esc(DC_CAVEAT)),
    sprintf("<div class=\"note\"><strong>MLE vs shrunken estimates.</strong> %s</div>",
            esc(DC_SHRINKAGE_NOTE)),
    sprintf("<div class=\"note\"><strong>LFC column policy.</strong> %s</div>",
            esc(DC_LFC_COLUMN_POLICY_NOTE)),
    "<h2>Explicit thresholds and metric definitions</h2>",
    sprintf("<p>Significant gene: <code>padj &lt; %s</code> and <code>|threshold_lfc_column| &gt;= %s</code>. Sign disagreement: opposite signs of <code>threshold_lfc_column</code> on shared genes; thresholded sign disagreement additionally requires <code>max(|threshold_lfc_a|,|threshold_lfc_b|) &gt;= %s</code>. UpSet plot displays at most %d intersections. Consensus uses k = %d same-direction significant methods with consensus thresholds padj &lt; %s and |threshold_lfc_column| &gt;= %s (see consensus section).</p>",
            esc(thr$padj_cutoff), esc(thr$lfc_cutoff), esc(thr$lfc_cutoff),
            as.integer(thr$max_upset_intersections),
            as.integer(thr$consensus$min_methods), esc(thr$consensus$padj_cutoff),
            esc(thr$consensus$lfc_cutoff)),
    dc_table_html(result$thresholds_df, caption = "de_comparison_thresholds.tsv"),
    "<h2>LFC column usage per method</h2>",
    sprintf("<p><code>threshold_lfc_column</code> drives significance, overlaps, UpSet intersections and sign disagreements. <code>effect_lfc_column</code> drives log2FC correlations/effect-size summaries. %s A missing threshold column is recorded as <code>threshold_lfc_fallback=TRUE</code> with the reason in <code>threshold_lfc_note</code> (never silent).</p>",
            esc(DC_LFC_COLUMN_POLICY_NOTE)),
    dc_table_html(result$lfc_columns, caption = "LFC columns used per method (manifest lfc_columns)"),
    "<h2>Methods overview (including missing methods)</h2>",
    "<p>Missing/skipped methods keep NA counts (never zero). <code>is_shrunken=TRUE</code> marks DESeq2 apeglm-shrunken log2FC; <code>deseq2_mle</code> is the explicit unshrunken fallback. Overview counts (<code>n_significant</code>, up/down, finite LFC) use <code>threshold_lfc_column</code>. Gene IDs are aligned exactly on <code>gene_id</code>; duplicate/empty IDs are explicit errors.</p>",
    dc_table_html(result$overview, caption = "de_method_overview.tsv"),
    "<h2>Four-method consensus/robust DE evidence</h2>",
    {
      cons <- result$consensus
      if (is.null(cons)) {
        "<p class=\"empty\">Consensus evidence was not computed for this result.</p>"
      } else {
        cp <- cons$policy
        cstatus <- if (is.null(cons$reason) || !nzchar(cons$reason)) {
          cons$status
        } else {
          sprintf("%s: %s", cons$status, cons$reason)
        }
        c(
          sprintf("<p><strong>Consensus status:</strong> <code>%s</code>; enabled: <strong>%s</strong>; min_methods k = <strong>%d</strong>; consensus thresholds: padj &lt; <strong>%s</strong> and |threshold_lfc_column| &gt;= <strong>%s</strong> (inherited from de_comparison thresholds unless overridden).</p>",
                  esc(cstatus), if (isTRUE(cp$enabled)) "yes" else "no",
                  as.integer(cp$min_methods), esc(cp$padj_cutoff), esc(cp$lfc_cutoff)),
          sprintf("<div class=\"caveat\"><strong>Consensus caveat.</strong> %s</div>",
                  esc(DC_CONSENSUS_CAVEAT)),
          sprintf("<p><strong>Exact rule.</strong> %s</p>", esc(cp$rule)),
          sprintf("<p><strong>Missing/skipped methods.</strong> %s</p>",
                  esc(cp$missing_method_treatment)),
          sprintf("<p><strong>Ranking.</strong> %s</p>", esc(cp$rank_definition)),
          dc_table_html(cons$summary, caption = "de_consensus_summary.tsv"),
          "<p>Per-gene evidence with per-method threshold/effect log2FC, padj, significance, direction and missing/skipped status is in <code>de_consensus.tsv</code> (per-method columns prefixed <code>m_</code> per candidate method). Missing/skipped methods are excluded from N and never counted as agreement.</p>",
          dc_table_html(
            if (is.data.frame(cons$genes) && nrow(cons$genes) &&
                all(c("gene_id", "consensus_status", "consensus_direction") %in%
                    names(cons$genes))) {
              cons$genes[, intersect(c(
                "model_slug", "gene_id", "consensus_status", "consensus_direction",
                "n_methods_available", "n_methods_significant",
                "n_methods_significant_up", "n_methods_significant_down",
                "n_methods_agreeing", "min_padj", "max_abs_log2fc",
                "consensus_score", "consensus_rank",
                "significant_methods", "missing_methods"
              ), names(cons$genes)), drop = FALSE]
            } else cons$genes,
            caption = "de_consensus.tsv (preview; full per-method evidence in file)",
            max_rows = 20L
          )
        )
      }
    },
    "<h2>Pairwise log2FC agreement, sign disagreements and overlaps</h2>",
    "<p>Pearson/Spearman/Kendall correlations are computed on shared genes with finite <code>effect_lfc_column</code> values in both methods (at least 3 genes and non-zero variance; otherwise NA). Threshold, sign-disagreement and overlap metrics use each method's <code>threshold_lfc_column</code> at the explicit thresholds above; <code>n_both_significant_opposite_direction</code> counts genes significant in both methods with opposite threshold-log2FC signs. See the per-pair <code>effect_lfc_column_*</code>/<code>threshold_lfc_column_*</code> fields.</p>",
    dc_table_html(result$pairs, caption = "de_method_pairs.tsv"),
    "<h2>UpSet-style intersections of significant genes</h2>",
    sprintf("<p>Plot status: <code>%s</code>. Full membership table: <code>de_upset_intersections.tsv</code> (not truncated).</p>",
            esc(meta$plot_status))
  )
  if (!is.null(plot_rel) && length(plot_rel) && nzchar(plot_rel)) {
    fp <- if (!is.null(out_dir)) file.path(out_dir, plot_rel) else plot_rel
    if (file.exists(fp)) {
      if (requireNamespace("base64enc", quietly = TRUE)) {
        b64 <- gsub("[\r\n]", "", base64enc::base64encode(fp))
        src <- paste0("data:image/png;base64,", b64)
      } else {
        src <- plot_rel
      }
      lines <- c(lines, sprintf(
        "<figure><img src=\"%s\" alt=\"UpSet intersections\" style=\"max-width:100%%;height:auto;\"><figcaption>Significant gene intersections across usable DE methods (explicit thresholds in de_comparison_thresholds.tsv).</figcaption></figure>",
        src
      ))
    }
  }
  lines <- c(
    lines,
    dc_table_html(result$intersections, caption = "de_upset_intersections.tsv"),
    "<h2>Sign disagreements (preview)</h2>",
    "<p>Full table with all opposite-sign shared genes: <code>de_sign_disagreements.tsv</code>; <code>exceeds_lfc_cutoff</code> marks non-trivial effect magnitudes.</p>",
    dc_table_html(result$disagreements, caption = "de_sign_disagreements.tsv (first 20 rows)",
                  max_rows = 20L),
    "<h2>Files</h2>",
    sprintf("<p>Files listed in <code>de_comparison.manifest.json</code> (sizes recorded): %s</p>",
            paste(sprintf("<code>%s</code>", esc(meta$files)), collapse = ", ")),
    "</body></html>"
  )
  lines
}
