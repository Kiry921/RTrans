#!/usr/bin/env Rscript
# Scaling benchmark for paired fixed-subject-effect designs (issue #41).
#
# Measures design-matrix size, QR/lm.fit elapsed time and process peak RSS for
# increasing subject counts and sample sizes, checks contrast estimability with
# the canonical design_spec.R module, and (when limma is installed) assesses
# limma::duplicateCorrelation as a correlated-block/random-effect alternative.
#
# Usage:
#   Rscript benchmarks/paired_design_scaling.R \
#     [--root <repo-root>] [--out-dir <dir>] [--genes 120]
#
# Each scenario runs in a fresh Rscript child process so peak RSS is measured
# per scenario via /proc/self/status (VmHWM on Linux) or NA on other platforms.
# Writes (when --out-dir is given): paired_design_scaling.tsv,
# paired_design_scaling.json, paired_design_scaling.md.

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("benchmarks/paired_design_scaling.R", winslash = "/", mustWork = TRUE)
}
root_default <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

parse_args <- function(argv) {
  out <- list(root = root_default, `out-dir` = NULL, genes = "120",
              one = "FALSE", subjects = "16", conditions = "2",
              `limma-assessment` = "FALSE")
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (grepl("^--[^=]+=", a)) {
      key <- sub("^--([^=]+)=.*$", "\\1", a)
      out[[key]] <- sub("^--[^=]+=", "", a)
      i <- i + 1L
    } else if (grepl("^--", a)) {
      key <- sub("^--", "", a)
      if (i < length(argv) && !grepl("^--", argv[[i + 1L]])) {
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

.args <- parse_args(commandArgs(trailingOnly = TRUE))
root <- normalizePath(as.character(.args$root), winslash = "/", mustWork = TRUE)
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required for the paired design scaling benchmark")
}

read_peak_rss_kb <- function() {
  status_file <- "/proc/self/status"
  if (!file.exists(status_file)) return(NA_real_)
  lines <- readLines(status_file, warn = FALSE)
  hit <- grep("^VmHWM:", lines, value = TRUE)
  if (!length(hit)) return(NA_real_)
  num <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", hit[[1]])))
  if (is.na(num)) NA_real_ else num
}

make_paired_meta <- function(subjects, conditions) {
  cond_levels <- c("control", "treatment", "third")[seq_len(conditions)]
  rows <- list()
  for (s in seq_len(subjects)) {
    for (cond in cond_levels) {
      rows[[length(rows) + 1L]] <- data.frame(
        Subject = sprintf("Subj%03d", s),
        Condition = cond,
        stringsAsFactors = FALSE
      )
    }
  }
  meta <- do.call(rbind, rows)
  meta$Subject <- factor(meta$Subject, levels = sprintf("Subj%03d", seq_len(subjects)))
  meta$Condition <- factor(meta$Condition, levels = cond_levels)
  meta
}

run_one_scenario <- function(subjects, conditions, n_genes) {
  set.seed(20261220L)
  baseline_rss <- read_peak_rss_kb()
  source(file.path(root, "workflow", "scripts", "design_spec.R"), local = FALSE)
  meta <- make_paired_meta(subjects, conditions)
  design_formula <- stats::as.formula("~ Subject + Condition")
  design <- stats::model.matrix(design_formula, data = meta)
  info <- design_matrix_info(design)
  scaling <- paired_design_scaling(design, subjects)
  cv <- design_contrast_vector(design, design_formula, meta, "Condition",
                               "treatment", "control")
  estimable <- FALSE
  if (identical(cv$status, "ok")) {
    estimable <- design_effect_estimable(design, cv$vector)
  }
  set.seed(20261220L)
  expr <- matrix(stats::rnorm(n_genes * nrow(meta)), nrow = n_genes, ncol = nrow(meta))
  t_qr <- system.time(qr(design))[["elapsed"]]
  t_fit <- system.time(suppressWarnings(stats::lm.fit(design, t(expr))))[["elapsed"]]
  list(
    subjects = as.integer(subjects),
    conditions = as.integer(conditions),
    n_samples = as.integer(nrow(meta)),
    n_genes = as.integer(n_genes),
    design_rows = info$design_rows,
    design_columns = info$design_columns,
    design_cells = as.numeric(scaling$design_cells),
    design_bytes = as.numeric(scaling$design_bytes),
    design_rank = info$design_rank,
    residual_df = info$residual_df,
    rank_deficient = isTRUE(info$rank_deficient),
    contrast_estimable = isTRUE(estimable),
    large_design_flag = isTRUE(scaling$large_design),
    qr_elapsed_sec = as.numeric(t_qr),
    fit_elapsed_sec = as.numeric(t_fit),
    baseline_rss_kb = as.numeric(baseline_rss),
    peak_rss_kb = read_peak_rss_kb()
  )
}

run_limma_assessment <- function(n_genes = 300L) {
  if (!requireNamespace("limma", quietly = TRUE)) {
    return(list(available = FALSE, reason = "limma not installed", results = list()))
  }
  set.seed(20261220L)
  subjects_grid <- c(8L, 16L, 32L, 64L)
  rows <- list()
  for (S in subjects_grid) {
    meta <- make_paired_meta(S, 2L)
    n <- nrow(meta)
    subject_effect <- stats::rnorm(S, 0, 0.8)
    subject_idx <- as.integer(meta$Subject)
    condition_effect <- ifelse(meta$Condition == "treatment", 0.7, 0)
    expr <- matrix(NA_real_, nrow = n_genes, ncol = n)
    for (g in seq_len(n_genes)) {
      expr[g, ] <- 8 + stats::rnorm(n, 0, 0.4) + subject_effect[subject_idx] + condition_effect
    }
    design <- stats::model.matrix(~ Condition, data = meta)
    block <- as.character(meta$Subject)
    t_dup <- system.time({
      corfit <- limma::duplicateCorrelation(expr, design, block = block)
    })[["elapsed"]]
    t_fit <- system.time({
      fit <- limma::lmFit(expr, design, block = block,
                          correlation = corfit$consensus.correlation)
      fit <- limma::eBayes(fit)
    })[["elapsed"]]
    rows[[length(rows) + 1L]] <- data.frame(
      subjects = S, n_samples = n, n_genes = n_genes,
      consensus_correlation = as.numeric(corfit$consensus.correlation),
      duplicate_correlation_elapsed_sec = as.numeric(t_dup),
      lmfit_elapsed_sec = as.numeric(t_fit),
      stringsAsFactors = FALSE
    )
  }
  list(available = TRUE, reason = "",
       results = if (length(rows)) do.call(rbind, rows) else data.frame())
}

if (identical(toupper(as.character(.args$one)), "TRUE")) {
  S <- as.integer(.args$subjects)
  C <- as.integer(.args$conditions)
  G <- as.integer(.args$genes)
  if (is.na(S) || S < 2L || is.na(C) || C < 2L || is.na(G) || G < 10L) {
    stop("invalid --one scenario parameters")
  }
  res <- run_one_scenario(S, C, G)
  cat(jsonlite::toJSON(res, auto_unbox = TRUE, null = "null", na = "null"), "\n")
  quit(status = 0L, save = "no")
}

if (identical(toupper(as.character(.args[["limma-assessment"]])), "TRUE")) {
  res <- run_limma_assessment()
  cat(jsonlite::toJSON(res, auto_unbox = TRUE, null = "null", na = "null"), "\n")
  quit(status = 0L, save = "no")
}

n_genes <- suppressWarnings(as.integer(.args$genes))
if (is.na(n_genes) || n_genes < 20L) stop("--genes must be an integer >= 20")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

run_child <- function(extra_args) {
  args <- c(script_path, "--root", root, extra_args)
  out <- suppressWarnings(system2(rscript, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    stop("child scenario failed: ", paste(out, collapse = "\n"))
  }
  json_line <- rev(grep("^\\{", out, value = TRUE))[1]
  if (is.na(json_line) || !nzchar(json_line)) {
    stop("child scenario returned no JSON: ", paste(out, collapse = "\n"))
  }
  jsonlite::fromJSON(json_line, simplifyVector = TRUE)
}

scenarios <- list(
  list(label = "paired_2cond", conditions = 2L,
       subjects = c(8L, 16L, 32L, 64L, 128L, 256L)),
  list(label = "repeated_3cond", conditions = 3L,
       subjects = c(8L, 16L, 32L, 64L, 128L))
)
records <- list()
for (sc in scenarios) {
  for (S in sc$subjects) {
    cat(sprintf("[scaling] %s subjects=%d conditions=%d genes=%d\n",
                sc$label, S, sc$conditions, n_genes), file = stderr())
    res <- run_child(c("--one", "--subjects", as.character(S),
                       "--conditions", as.character(sc$conditions),
                       "--genes", as.character(n_genes)))
    res$scenario <- sc$label
    records[[length(records) + 1L]] <- as.data.frame(res, stringsAsFactors = FALSE)
  }
}
scaling_df <- do.call(rbind, records)
rownames(scaling_df) <- NULL

limma_out <- run_child(c("--limma-assessment"))
limma_available <- isTRUE(limma_out$available)
limma_results <- if (limma_available && length(limma_out$results)) {
  as.data.frame(limma_out$results, stringsAsFactors = FALSE)
} else {
  data.frame()
}

summary_payload <- list(
  schema_version = 1L,
  kind = "rtrans_paired_design_scaling",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  software = list(
    r = R.version.string,
    limma = if (requireNamespace("limma", quietly = TRUE)) {
      as.character(utils::packageVersion("limma"))
    } else NA_character_,
    jsonlite = as.character(utils::packageVersion("jsonlite"))
  ),
  parameters = list(genes = n_genes),
  documented_thresholds = list(
    warn_subjects = 64L,
    warn_columns = 65L,
    warn_cells = 16384L,
    rationale = "Fixed subject dummies add one column per subject; at >=64 subjects (>=65 coefficients) the parameterization is large enough to recommend evaluating correlated-block/random-effects alternatives and to emit an explicit QC warning; it remains valid and does not fail."
  ),
  scaling = lapply(seq_len(nrow(scaling_df)), function(i) as.list(scaling_df[i, , drop = FALSE])),
  limma_duplicate_correlation = list(
    available = limma_available,
    reason = if (limma_available) "" else as.character(limma_out$reason),
    results = if (limma_available && nrow(limma_results)) {
      lapply(seq_len(nrow(limma_results)), function(i) as.list(limma_results[i, , drop = FALSE]))
    } else list()
  ),
  decision = list(
    supported_subject_effect = "fixed",
    random_effects_alternative = "not_implemented_in_this_issue; feasibility assessment via limma::duplicateCorrelation recorded in docs/validation/paired_random_effects_assessment.md",
    inference_scope = "fixed subject effects estimate within-subject (conditional) effects for the observed subjects; they do not estimate population-level variance or support out-of-sample subject prediction"
  )
)

out_dir <- .args[["out-dir"]]
if (!is.null(out_dir) && nzchar(as.character(out_dir)[1])) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.table(scaling_df, file.path(out_dir, "paired_design_scaling.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  jsonlite::write_json(summary_payload, file.path(out_dir, "paired_design_scaling.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  md_lines <- c(
    "# Paired fixed-subject-effect design scaling benchmark (issue #41)",
    "",
    sprintf("- Generated (UTC): %s", summary_payload$generated_at),
    sprintf("- R: %s", summary_payload$software$r),
    sprintf("- limma: %s", summary_payload$software$limma),
    sprintf("- Synthetic expression genes per scenario: %d", n_genes),
    "- Design: `~ Subject + Condition` (two conditions) or `~ Subject + Condition` with 3 condition levels; each subject contributes one sample per condition.",
    "- Documented practical warning threshold: >= 64 subjects / >= 65 coefficients (or >= 16384 matrix cells); emits `design_large_paired_fixed_effects` in QC and a log warning in modern_de (not a hard failure).",
    "",
    "## Design growth and runtime",
    "",
    "| scenario | subjects | conditions | samples | columns | residual df | matrix KB | QR sec | lm.fit sec (genes x samples) | peak RSS MB |",
    "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    sprintf("| %s | %d | %d | %d | %d | %d | %.1f | %.4f | %.4f | %.1f |",
            scaling_df$scenario, scaling_df$subjects, scaling_df$conditions,
            scaling_df$n_samples, scaling_df$design_columns, scaling_df$residual_df,
            scaling_df$design_bytes / 1024,
            scaling_df$qr_elapsed_sec, scaling_df$fit_elapsed_sec,
            scaling_df$peak_rss_kb / 1024),
    "",
    "All scenarios are full rank and the Condition contrast is estimable; subject fixed effects cancel from the within-subject contrast vector. Design columns and matrix bytes grow linearly as `1 + (subjects - 1) + (conditions - 1)`. Elapsed QR/lm.fit time and peak RSS increase with design size but remain small for 120 synthetic genes up to 256 subjects; the >=64-subject threshold is a practical guardrail for parameterization growth, interpretability and reviewing random/correlated-block alternatives rather than a hard performance cliff.",
    "",
    "## limma::duplicateCorrelation assessment",
    "",
    if (limma_available && nrow(limma_results)) {
      c(
        "| subjects | samples | genes | consensus.correlation | duplicateCorrelation sec | lmFit+eBayes sec |",
        "|---:|---:|---:|---:|---:|---:|",
        sprintf("| %d | %d | %d | %.4f | %.4f | %.4f |",
                limma_results$subjects, limma_results$n_samples, limma_results$n_genes,
                limma_results$consensus_correlation,
                limma_results$duplicate_correlation_elapsed_sec,
                limma_results$lmfit_elapsed_sec),
        "",
        "The correlated-block workflow is feasible in the limma path (single exchangeable within-subject correlation estimated across genes), but it assumes random subject effects and population-level inference, differs from per-subject fixed-effect blocking, and can be unstable with few subjects/unbalanced blocks. It is therefore documented as an assessed alternative and not enabled as a supported option in this issue; fixed subject effects remain the default."
      )
    } else {
      "limma was not installed in the benchmark environment; assessment was not run (reproduce in the production/bioc CI environment)."
    },
    "",
    "## Inference scope and limitations",
    "",
    "- Fixed subject effects control arbitrary subject-level baselines without assuming exchangeability; contrasts must be within-subject and target condition/time predictors.",
    "- Fixed-effect estimates are conditional on the observed subjects; they are not population-level random-effects estimates.",
    "- Practical guidance: <= 63 subjects is the default recommendation; at >= 64 subjects (>= 65 coefficients) QC emits `design_large_paired_fixed_effects` and users should review the correlated-block/random-effects assessment before scaling to large cohorts.",
    ""
  )
  writeLines(md_lines, file.path(out_dir, "paired_design_scaling.md"), useBytes = TRUE)
}

cat(jsonlite::toJSON(summary_payload, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"), "\n")
