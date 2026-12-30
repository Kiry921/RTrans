#!/usr/bin/env Rscript
# Rule: annotation_coverage -- measure annotation coverage and identifier
# mapping quality from the cached annotation resources.
#
# Usage:
#   Rscript workflow/scripts/step_annotation_coverage.R --root <root> \
#       [--species human] [--organism-profile-b64 <json>] \
#       [--config-b64 <base64-json>] \
#       [--results-dir results] [--out-dir results/annotation_coverage] \
#       [--config config/config.yaml] [--input-universe <tsv>] \
#       [--input-universe-column gene_id] \
#       [--cache-dir <annotation cache dir>] [--raw-dir <raw cache dir>] \
#       [--min-set-size 15] [--max-set-size 500]
#
# Outputs (in --out-dir):
#   annotation_coverage.tsv          per-source/collection coverage,
#                                    denominators, set sizes, statuses;
#   identifier_mapping.tsv           total/matched/missing/duplicate/ambiguous;
#   resource_versions.tsv            versions/sources from manifest/profile/cache;
#   annotation_coverage.html         standalone HTML report;
#   annotation_coverage.manifest.json manifest with file sizes.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation_coverage.R"))
args <- parse_cli(.argv)
redaction_ctx <- if (exists("rtrans_redaction_from_args", mode = "function")) {
  rtrans_redaction_from_args(args, root)
} else NULL

locale <- "en"
if (!is.null(args[["locale"]]) && nzchar(as.character(args[["locale"]])[1])) {
  locale <- rtrans_normalize_locale(args[["locale"]])
} else {
  cfg_eff <- NULL
  if (!is.null(args[["config-b64"]]) && nzchar(as.character(args[["config-b64"]])[1])) {
    cfg_eff <- tryCatch(decode_json_b64(as.character(args[["config-b64"]])[1]),
                        error = function(e) NULL)
  }
  if (!is.list(cfg_eff)) {
    cfg_path_l <- args[["config"]]
    if (is.null(cfg_path_l) || !nzchar(as.character(cfg_path_l)[1])) {
      cfg_path_l <- file.path(root, "config", "config.yaml")
    } else {
      cfg_path_l <- as.character(cfg_path_l)[1]
      if (!grepl("^(/|[A-Za-z]:)", cfg_path_l)) cfg_path_l <- file.path(root, cfg_path_l)
    }
    cfg_eff <- if (file.exists(cfg_path_l)) {
      tryCatch(yaml::read_yaml(cfg_path_l), error = function(e) list())
    } else list()
  }
  locale <- rtrans_resolve_locale(cfg_eff, NULL)
}

species <- if (is.null(args[["species"]])) "" else args[["species"]]
org <- organism_from_cli(args, root, if (nzchar(species)) species else NULL)

cache_dir_arg <- args[["cache-dir"]]
cache_dir <- if (!is.null(cache_dir_arg) && nzchar(as.character(cache_dir_arg))) {
  p <- as.character(cache_dir_arg)
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  normalizePath(p, winslash = "/", mustWork = TRUE)
} else {
  normalizePath(organism_cache_dir(root, org), winslash = "/", mustWork = TRUE)
}

# Prefer the cached resolved organism profile when present (same artifact used
# by annotation_resources/step_annotation), unless empty/unparseable.
profile_json <- file.path(cache_dir, "organism_profile.json")
if (file.exists(profile_json)) {
  cached_org <- tryCatch(jsonlite::fromJSON(profile_json, simplifyVector = FALSE),
                         error = function(e) NULL)
  if (is.list(cached_org) && length(cached_org)) org <- cached_org
}

raw_dir_arg <- args[["raw-dir"]]
raw_dir <- if (!is.null(raw_dir_arg) && nzchar(as.character(raw_dir_arg))) {
  p <- as.character(raw_dir_arg)
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  normalizePath(p, winslash = "/", mustWork = FALSE)
} else {
  file.path(dirname(cache_dir), "_raw")
}

results_dir <- args[["results-dir"]]
if (is.null(results_dir) || !nzchar(as.character(results_dir))) {
  cfg_for_results <- file.path(root, "config", "config.yaml")
  results_dir <- if (file.exists(cfg_for_results)) {
    tryCatch({
      cc <- yaml::read_yaml(cfg_for_results)
      if (!is.null(cc$results_dir) && nzchar(as.character(cc$results_dir))) as.character(cc$results_dir)[1] else "results"
    }, error = function(e) "results")
  } else "results"
}
results_dir <- as.character(results_dir)[1]
out_dir_arg <- args[["out-dir"]]
out_dir <- if (!is.null(out_dir_arg) && nzchar(as.character(out_dir_arg))) {
  p <- as.character(out_dir_arg)
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
  normalizePath(p, winslash = "/", mustWork = FALSE)
} else {
  file.path(root, results_dir, "annotation_coverage")
}

min_set_size <- if (is.null(args[["min-set-size"]])) 15L else suppressWarnings(as.integer(args[["min-set-size"]]))
max_set_size <- if (is.null(args[["max-set-size"]])) 500L else suppressWarnings(as.integer(args[["max-set-size"]]))
if (is.na(min_set_size) || is.na(max_set_size) || min_set_size < 0L || max_set_size <= 0L || min_set_size > max_set_size) {
  stop("Invalid --min-set-size/--max-set-size: expected 0 <= min <= max, got ", min_set_size, "/", max_set_size)
}

manifest_path <- file.path(cache_dir, "annotation.manifest.json")
manifest <- NULL
if (file.exists(manifest_path)) {
  manifest <- tryCatch(jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
                       error = function(e) stop("Cannot parse annotation manifest ", manifest_path, ": ", conditionMessage(e)))
} else {
  warning("Annotation manifest not found: ", manifest_path)
}
if (is.null(manifest)) manifest <- list()

# Input gene universe: explicit --input-universe wins; otherwise derive from
# configured counts (counts.table or first sample counts file, respecting the
# merge_samples_separator direct-file precedence).  Failure is recorded as an
# explicit unavailable status (never silently replaced by annotation universe).
input_ids <- NULL
input_status <- "not provided"
input_source <- NA_character_
universe_arg <- args[["input-universe"]]
if (!is.null(universe_arg) && nzchar(as.character(universe_arg)) &&
    !(toupper(as.character(universe_arg)) %in% c("NULL", "NA", "NONE"))) {
  up <- as.character(universe_arg)
  if (!grepl("^(/|[A-Za-z]:)", up)) up <- file.path(root, up)
  if (!file.exists(up)) stop("--input-universe file not found: ", up)
  input_ids <- read_universe_ids_file(up, args[["input-universe-column"]])
  input_status <- "ok (explicit --input-universe)"
  input_source <- up
} else {
  cfg_b64 <- args[["config-b64"]]
  cfg_effective <- if (!is.null(cfg_b64) && nzchar(as.character(cfg_b64))) {
    tryCatch(decode_json_b64(as.character(cfg_b64)), error = function(e) NULL)
  } else NULL
  cfg_path_arg <- args[["config"]]
  cfg_path <- if (!is.null(cfg_path_arg) && nzchar(as.character(cfg_path_arg))) {
    p <- as.character(cfg_path_arg)
    if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
    p
  } else {
    file.path(root, "config", "config.yaml")
  }
  if (is.list(cfg_effective)) {
    # Effective merged config passed from Snakemake (--configfile overrides
    # such as replacement custom experiments must not fall back to base config).
    iu <- read_input_universe_from_config(root, cfg_effective)
    input_ids <- iu$ids
    input_status <- iu$status
    input_source <- iu$source
  } else if (file.exists(cfg_path)) {
    cfg <- tryCatch(yaml::read_yaml(cfg_path), error = function(e) NULL)
    if (is.null(cfg)) {
      input_status <- paste0("not available (cannot parse config: ", cfg_path, ")")
    } else {
      iu <- read_input_universe_from_config(root, cfg)
      input_ids <- iu$ids
      input_status <- iu$status
      input_source <- iu$source
    }
  } else {
    input_status <- paste0("not available (config file not found: ", cfg_path, ")")
  }
}

log_msg("annotation_coverage", sprintf("Organism %s (code=%s); cache=%s; input universe: %s",
                                      if (is.null(org$profile_key)) org$code else org$profile_key,
                                      if (is.null(org$code)) "" else org$code,
                                      cache_dir, input_status))

result <- compute_annotation_coverage(
  cache_dir = cache_dir, org = org, manifest = manifest, root = root,
  raw_dir = raw_dir, input_ids = input_ids, input_status = input_status,
  input_source = input_source, min_set_size = min_set_size,
  max_set_size = max_set_size
)

clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- write_annotation_coverage_outputs(
  result, out_dir, root = root, locale = locale,
  redaction_ctx = redaction_ctx
)

n_unav <- sum(!is.na(result$coverage$status) & !startsWith(result$coverage$status, "ok"))
log_msg("annotation_coverage", sprintf(
  "Done: %d collections/sources (%d unavailable/empty), %d annotation genes, %d input IDs; files in %s",
  nrow(result$coverage), n_unav, result$summary$n_annotation_genes,
  if (is.na(result$summary$input_universe_genes)) 0L else result$summary$input_universe_genes,
  out_dir))
log_msg("annotation_coverage", sprintf("Table: %s | HTML: %s | Manifest: %s",
                                      out$table, out$html, out$manifest))
