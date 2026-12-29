#!/usr/bin/env Rscript
# Independent R Monte-Carlo and edgeR count-GLM reference benchmark for
# rtrans-power validation (issue #58).  Run on the eimb2 server (R 4.5.3,
# edgeR, jsonlite); writes power_server_reference.{tsv,json,md}.
#
# Usage:
#   Rscript benchmarks/power_reference_benchmark.R \
#     --root . --scenarios tests/fixtures/validation/power/scenarios.json \
#     --rtrans-results docs/validation/power_validation_results.tsv \
#     --out-dir docs/validation --edger-sims 1000

.fargs <- commandArgs(trailingOnly = FALSE)
.file_arg <- .fargs[grepl("^--file=", .fargs)]
script_path <- if (length(.file_arg)) {
  normalizePath(sub("^--file=", "", .file_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("benchmarks/power_reference_benchmark.R", winslash = "/", mustWork = TRUE)
}
root_default <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

parse_args <- function(argv) {
  out <- list(
    root = root_default,
    scenarios = NULL,
    `rtrans-results` = NULL,
    `out-dir` = NULL,
    `edger-sims` = NULL,
    `mc-sims` = NULL
  )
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
scenarios_path <- if (is.null(.args$scenarios)) {
  file.path(root, "tests", "fixtures", "validation", "power", "scenarios.json")
} else if (grepl("^(/|[A-Za-z]:)", as.character(.args$scenarios))) {
  as.character(.args$scenarios)
} else {
  file.path(root, .args$scenarios)
}
rtrans_results_path <- if (is.null(.args[["rtrans-results"]])) {
  file.path(root, "docs", "validation", "power_validation_results.tsv")
} else if (grepl("^(/|[A-Za-z]:)", as.character(.args[["rtrans-results"]]))) {
  as.character(.args[["rtrans-results"]])
} else {
  file.path(root, .args[["rtrans-results"]])
}
out_dir <- if (is.null(.args[["out-dir"]])) NULL else as.character(.args[["out-dir"]])
edger_sims_arg <- if (is.null(.args[["edger-sims"]])) 1000L else as.integer(.args[["edger-sims"]])
mc_sims_arg <- if (is.null(.args[["mc-sims"]])) NULL else as.integer(.args[["mc-sims"]])
if (is.na(edger_sims_arg) || edger_sims_arg < 10L) stop("--edger-sims must be an integer >= 10")
if (!is.null(mc_sims_arg) && (is.na(mc_sims_arg) || mc_sims_arg < 10L)) {
  stop("--mc-sims must be an integer >= 10")
}

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required")
}
has_edger <- requireNamespace("edgeR", quietly = TRUE)

scenario_payload <- jsonlite::fromJSON(
  paste(readLines(scenarios_path, warn = FALSE), collapse = "\n"),
  simplifyVector = FALSE
)
if (!identical(scenario_payload$kind, "rtrans_power_validation_scenarios")) {
  stop("unexpected scenario fixture kind in ", scenarios_path)
}
scenarios <- scenario_payload$scenarios
if (!length(scenarios)) stop("scenario fixture contains no scenarios")

reject_from_t <- function(tstat, df, alpha, alternative) {
  p <- if (alternative == "greater") {
    stats::pt(-tstat, df)
  } else if (alternative == "less") {
    stats::pt(tstat, df)
  } else {
    2 * stats::pt(-abs(tstat), df)
  }
  ok <- is.finite(p) & p <= alpha
  list(power = mean(ok), degenerate = sum(!is.finite(p)))
}

sim_two_group <- function(mu_ref, mu_treat, phi, n, alpha, alternative, sims, seed) {
  set.seed(seed)
  y_ref <- matrix(0, nrow = sims, ncol = n)
  y_treat <- matrix(0, nrow = sims, ncol = n)
  size <- 1 / phi
  for (j in seq_len(n)) {
    y_ref[, j] <- log2(stats::rnbinom(sims, size = size, mu = mu_ref) + 1)
    y_treat[, j] <- log2(stats::rnbinom(sims, size = size, mu = mu_treat) + 1)
  }
  mean_ref <- rowMeans(y_ref)
  mean_treat <- rowMeans(y_treat)
  theta <- mean_treat - mean_ref
  v_ref <- apply(y_ref, 1, stats::var)
  v_treat <- apply(y_treat, 1, stats::var)
  s2 <- ((n - 1) * v_ref + (n - 1) * v_treat) / (2 * n - 2)
  se <- sqrt(s2 * (1 / n + 1 / n))
  tstat <- ifelse(is.finite(se) & se > 0, theta / se, NA_real_)
  res <- reject_from_t(tstat, df = 2 * n - 2, alpha = alpha, alternative = alternative)
  list(power = res$power, degenerate = res$degenerate)
}

sim_multi_group <- function(mus, contrast, phi, n, alpha, alternative, sims, seed) {
  set.seed(seed)
  G <- length(mus)
  ys <- vector("list", G)
  size <- 1 / phi
  for (g in seq_len(G)) {
    mat <- matrix(0, nrow = sims, ncol = n)
    for (j in seq_len(n)) {
      mat[, j] <- log2(stats::rnbinom(sims, size = size, mu = mus[[g]]) + 1)
    }
    ys[[g]] <- mat
  }
  means <- lapply(ys, rowMeans)
  theta <- rep(0, sims)
  for (g in seq_len(G)) theta <- theta + contrast[[g]] * means[[g]]
  ss_within <- rep(0, sims)
  for (g in seq_len(G)) ss_within <- ss_within + (n - 1) * apply(ys[[g]], 1, stats::var)
  s2 <- ss_within / (G * n - G)
  se <- sqrt(s2 * sum(contrast^2) / n)
  tstat <- ifelse(is.finite(se) & se > 0, theta / se, NA_real_)
  res <- reject_from_t(tstat, df = G * n - G, alpha = alpha, alternative = alternative)
  list(power = res$power, degenerate = res$degenerate)
}

sim_paired <- function(mu_ref, mu_treat, phi, n, alpha, alternative, sims, seed) {
  set.seed(seed)
  frailty <- matrix(stats::rgamma(sims * n, shape = 1 / phi, scale = phi),
                    nrow = sims, ncol = n)
  lam_ref <- frailty * mu_ref
  lam_treat <- frailty * mu_treat
  counts_ref <- matrix(stats::rpois(sims * n, as.vector(lam_ref)),
                       nrow = sims, ncol = n)
  counts_treat <- matrix(stats::rpois(sims * n, as.vector(lam_treat)),
                         nrow = sims, ncol = n)
  diffs <- log2(counts_treat + 1) - log2(counts_ref + 1)
  mean_d <- rowMeans(diffs)
  sd_d <- apply(diffs, 1, stats::sd)
  se <- sd_d / sqrt(n)
  tstat <- ifelse(is.finite(se) & se > 0, mean_d / se, NA_real_)
  res <- reject_from_t(tstat, df = n - 1, alpha = alpha, alternative = alternative)
  list(power = res$power, degenerate = res$degenerate)
}

edger_one <- function(counts_vec, design, phi, contrast_matrix = NULL, coef = NULL) {
  y <- edgeR::DGEList(
    counts = matrix(counts_vec, nrow = 1),
    lib.size = rep(1, length(counts_vec)),
    norm.factors = rep(1, length(counts_vec))
  )
  fit <- edgeR::glmFit(y, design = design, dispersion = phi)
  test <- if (!is.null(contrast_matrix)) {
    edgeR::glmLRT(fit, contrast = contrast_matrix)
  } else {
    edgeR::glmLRT(fit, coef = coef)
  }
  as.numeric(test$table$PValue[1])
}

edger_power_scenario <- function(design_name, mus, contrast, pairs, phi, n, alpha,
                                 alternative, sims, seed, glm_dispersion = phi) {
  if (!has_edger) {
    return(list(power = NA_real_, errors = NA_integer_, note = "edgeR not installed"))
  }
  if (alternative != "two_sided") {
    return(list(power = NA_real_, errors = NA_integer_,
                note = "edgeR LRT reference is two-sided only; one-sided scenario not compared"))
  }
  set.seed(seed)
  rejections <- 0
  errors <- 0L
  note <- "edgeR glmFit + glmLRT with fixed dispersion, equal library offsets"
  if (design_name == "paired") {
    subject <- factor(rep(sprintf("S%02d", seq_len(n)), each = 2))
    condition <- factor(rep(c("reference", "treatment"), times = n),
                        levels = c("reference", "treatment"))
    design <- stats::model.matrix(~ subject + condition)
    coef_index <- ncol(design)
    size <- 1 / phi
    for (s in seq_len(sims)) {
      frailty <- stats::rgamma(n, shape = size, scale = phi)
      counts_vec <- as.vector(rbind(
        stats::rpois(n, mus[[1]] * frailty),
        stats::rpois(n, mus[[2]] * frailty)
      ))
      p <- tryCatch(
        edger_one(counts_vec, design, glm_dispersion, coef = coef_index),
        error = function(e) NA_real_
      )
      if (!is.finite(p)) {
        errors <- errors + 1L
      } else if (p <= alpha) {
        rejections <- rejections + 1L
      }
    }
    note <- paste(
      "edgeR glmFit + glmLRT with subject fixed effects and conditional Poisson",
      "dispersion=0 (shared gamma frailty is absorbed by subject intercepts)"
    )
  } else {
    G <- length(mus)
    levels <- sprintf("g%02d", seq_len(G))
    group <- factor(rep(levels, each = n), levels = levels)
    design <- stats::model.matrix(~ 0 + group)
    contrast_matrix <- matrix(as.numeric(contrast), ncol = 1)
    counts_mu <- rep(as.numeric(mus), each = n)
    size <- 1 / phi
    for (s in seq_len(sims)) {
      counts_vec <- stats::rnbinom(G * n, size = size, mu = counts_mu)
      p <- tryCatch(
        edger_one(counts_vec, design, glm_dispersion, contrast_matrix = contrast_matrix),
        error = function(e) NA_real_
      )
      if (!is.finite(p)) {
        errors <- errors + 1L
      } else if (p <= alpha) {
        rejections <- rejections + 1L
      }
    }
  }
  list(power = rejections / sims, errors = errors, note = note)
}

rtrans_lookup <- NULL
if (file.exists(rtrans_results_path)) {
  rtrans_df <- utils::read.delim(rtrans_results_path, sep = "\t", header = TRUE,
                                check.names = FALSE, stringsAsFactors = FALSE)
  if (all(c("scenario_id", "rtrans_power") %in% colnames(rtrans_df))) {
    rtrans_lookup <- setNames(
      suppressWarnings(as.numeric(rtrans_df$rtrans_power)),
      as.character(rtrans_df$scenario_id)
    )
  }
}

rows <- list()
for (s in scenarios) {
  id <- as.character(s$id)
  design_name <- as.character(s$design)
  n <- as.integer(s$n_per_group)
  phi <- as.numeric(s$dispersion)
  alpha <- if (is.null(s$alpha)) 0.05 else as.numeric(s$alpha)
  alternative <- if (is.null(s$alternative)) "two_sided" else as.character(s$alternative)
  sims <- if (is.null(mc_sims_arg)) as.integer(s$simulations) else mc_sims_arg
  seed <- as.integer(s$seed)
  edger_seed <- seed + 1000003L

  log2fc_value <- NA_real_
  result <- NULL
  edger <- list(power = NA_real_, errors = NA_integer_, note = "not evaluated")

  if (design_name == "paired" || design_name == "two_group") {
    baseline <- as.numeric(s$baseline_mean)
    log2fc_value <- as.numeric(s$log2fc)
    mu_ref <- baseline
    mu_treat <- baseline * (2 ^ log2fc_value)
    if (design_name == "paired") {
      result <- sim_paired(mu_ref, mu_treat, phi, n, alpha, alternative, sims, seed)
      edger <- edger_power_scenario(
        "paired", c(mu_ref, mu_treat), c(-1, 1), TRUE, phi, n, alpha,
        alternative, min(sims, edger_sims_arg), edger_seed,
        glm_dispersion = 0.0
      )
    } else {
      result <- sim_two_group(mu_ref, mu_treat, phi, n, alpha, alternative, sims, seed)
      edger <- edger_power_scenario(
        "two_group", c(mu_ref, mu_treat), c(-1, 1), FALSE, phi, n, alpha,
        alternative, min(sims, edger_sims_arg), edger_seed
      )
    }
  } else if (design_name == "multi_group") {
    groups <- unlist(s$groups)
    gm <- vapply(groups, function(g) as.numeric(s$group_means[[g]]), numeric(1))
    con <- vapply(groups, function(g) as.numeric(s$contrast[[g]]), numeric(1))
    result <- sim_multi_group(gm, con, phi, n, alpha, alternative, sims, seed)
    edger <- edger_power_scenario(
      "multi_group", gm, con, FALSE, phi, n, alpha,
      alternative, min(sims, edger_sims_arg), edger_seed
    )
  } else {
    stop("unsupported design in scenario fixture: ", design_name)
  }

  mc_power <- result$power
  mc_se <- sqrt(mc_power * (1 - mc_power) / sims)
  edger_power <- edger$power
  edger_se <- if (is.finite(edger_power)) {
    sqrt(edger_power * (1 - edger_power) / min(sims, edger_sims_arg))
  } else {
    NA_real_
  }
  rtrans_power <- if (!is.null(rtrans_lookup) && id %in% names(rtrans_lookup)) {
    unname(rtrans_lookup[[id]])
  } else {
    NA_real_
  }
  rows[[length(rows) + 1L]] <- data.frame(
    scenario_id = id,
    design = design_name,
    dispersion = phi,
    log2fc = log2fc_value,
    n_per_group = n,
    alpha = alpha,
    simulations = sims,
    r_mc_power = mc_power,
    r_mc_se = mc_se,
    r_degenerate_sims = as.integer(result$degenerate),
    edger_sims = min(sims, edger_sims_arg),
    edger_power = edger_power,
    edger_se = edger_se,
    edger_errors = if (is.na(edger$errors)) NA_integer_ else as.integer(edger$errors),
    rtrans_power = rtrans_power,
    discrepancy_rtrans_minus_r_mc = rtrans_power - mc_power,
    discrepancy_rtrans_minus_edger = rtrans_power - edger_power,
    notes = edger$note,
    stringsAsFactors = FALSE
  )
}
metrics <- do.call(rbind, rows)
rownames(metrics) <- NULL

summary_payload <- list(
  schema_version = 1L,
  kind = "rtrans_power_server_reference",
  status = "experimental_validation",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  software = list(
    r = R.version.string,
    jsonlite = as.character(utils::packageVersion("jsonlite")),
    edgeR = if (has_edger) as.character(utils::packageVersion("edgeR")) else NA_character_
  ),
  method = list(
    r_mc = paste(
      "independent vectorised R rnbinom/rgamma+rpois Monte-Carlo simulation with",
      "pooled OLS contrast t-test (or paired t-test) on log2(count+1)"
    ),
    edger = paste(
      "edgeR glmFit + glmLRT on simulated counts with fixed dispersion and",
      "equal library offsets (cell-means design; paired uses subject fixed effects",
      "with conditional Poisson dispersion=0) as an edgeR/DESeq2-style count-GLM reference"
    ),
    note = paste(
      "rtrans-power and R MC use the same log2(count+1) test scale but independent",
      "implementations/RNGs; edgeR tests raw-count NB GLM log-mean contrasts",
      "without the +1 pseudocount, so small systematic differences are expected."
    )
  ),
  parameters = list(
    scenarios = basename(scenarios_path),
    edger_sims_cap = edger_sims_arg,
    mc_sims_override = if (is.null(mc_sims_arg)) NA_integer_ else mc_sims_arg,
    rtrans_results_joined = !is.null(rtrans_lookup)
  ),
  scenarios = lapply(seq_len(nrow(metrics)), function(i) as.list(metrics[i, , drop = FALSE])),
  summary = list(
    n_scenarios = nrow(metrics),
    n_with_rtrans = sum(is.finite(metrics$rtrans_power)),
    n_with_edger = sum(is.finite(metrics$edger_power)),
    max_abs_discrepancy_rtrans_vs_r_mc = suppressWarnings(
      max(abs(metrics$discrepancy_rtrans_minus_r_mc), na.rm = TRUE)
    ),
    max_abs_discrepancy_rtrans_vs_edger = suppressWarnings(
      max(abs(metrics$discrepancy_rtrans_minus_edger), na.rm = TRUE)
    )
  )
)

if (!is.null(out_dir) && nzchar(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.table(metrics, file.path(out_dir, "power_server_reference.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  jsonlite::write_json(summary_payload, file.path(out_dir, "power_server_reference.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")

  md_lines <- c(
    "# Power validation: independent R Monte-Carlo and edgeR reference (issue #58)",
    "",
    "- Status: **experimental validation** (issue #58), run on `eimb2`.",
    sprintf("- Generated (UTC): %s", summary_payload$generated_at),
    sprintf("- R: %s; edgeR: %s; jsonlite: %s",
            summary_payload$software$r,
            summary_payload$software$edgeR,
            summary_payload$software$jsonlite),
    "- R Monte-Carlo: independent vectorised `rnbinom` / gamma-Poisson simulation with the same `log2(count+1)` OLS/paired t test.",
    "- edgeR reference: `edgeR::glmFit` + `edgeR::glmLRT` on simulated raw counts with fixed dispersion and equal library offsets (edgeR/DESeq2-style NB GLM count test; paired design uses subject fixed effects).",
    "",
    "## Per-scenario comparison",
    "",
    "| scenario | design | disp | n | rtrans | R MC | diff vs R MC | edgeR | diff vs edgeR |",
    "|---|---|---|---|---|---|---|---|---|"
  )
  for (i in seq_len(nrow(metrics))) {
    fmt <- function(v) if (is.finite(v)) sprintf("%.4f", v) else "NA"
    md_lines <- c(md_lines, sprintf(
      "| %s | %s | %.4g | %d | %s | %s | %s | %s | %s |",
      metrics$scenario_id[[i]], metrics$design[[i]], metrics$dispersion[[i]],
      metrics$n_per_group[[i]],
      fmt(metrics$rtrans_power[[i]]), fmt(metrics$r_mc_power[[i]]),
      fmt(metrics$discrepancy_rtrans_minus_r_mc[[i]]),
      fmt(metrics$edger_power[[i]]), fmt(metrics$discrepancy_rtrans_minus_edger[[i]])
    ))
  }
  md_lines <- c(
    md_lines,
    "",
    "## Summary",
    "",
    sprintf("- Scenarios: %d; with rtrans-power values: %d; with edgeR values: %d.",
            nrow(metrics), summary_payload$summary$n_with_rtrans,
            summary_payload$summary$n_with_edger),
    sprintf("- Max |rtrans - R MC|: %s.", format(summary_payload$summary$max_abs_discrepancy_rtrans_vs_r_mc, digits = 4)),
    sprintf("- Max |rtrans - edgeR|: %s.", format(summary_payload$summary$max_abs_discrepancy_rtrans_vs_edger, digits = 4)),
    "",
    "## Limits",
    "",
    "- The R Monte-Carlo reference validates implementation/independence of the same log2(count+1) test scale; it does not validate that the test scale is optimal for count data.",
    "- edgeR uses a raw-count NB GLM log-mean contrast (different estimand/scale, no pseudocount) and asymptotic LRT; systematic differences from `log2(count+1)` OLS are expected and recorded, not tuned away.",
    "- Paired edgeR reference uses subject fixed effects with conditional Poisson dispersion=0 because the simulated shared gamma frailty is absorbed by subject intercepts; this matches the conditional model but not an arbitrary real paired dataset with additional biological overdispersion.",
    "- No FDR/multi-gene simulation, library-size normalization or unequal group sizes are covered; rtrans-power remains experimental/opt-in.",
    ""
  )
  writeLines(md_lines, file.path(out_dir, "power_server_reference_report.md"), useBytes = TRUE)
}

cat(jsonlite::toJSON(summary_payload$summary, auto_unbox = TRUE, pretty = TRUE, na = "null"), "\n")
