# Shared infrastructure for the staged modern_de pipeline (issue #9).
#
# Every modern_de stage script and the monolithic CLI wrapper
# (step_modern_de.R) source this file.  It intentionally contains ONLY
# stage-independent plumbing (CLI/config parsing, state/manifest paths,
# package checks, small filesystem helpers).  Stage-specific algorithms live
# in modern_de_<stage>_impl.R so editing a stage script/implementation only
# reruns that stage and its downstream dependents.

modern_de_parse_features <- function(x) {
  if (is.null(x)) x <- ""
  feats <- tolower(trimws(strsplit(as.character(x), ",")[[1]]))
  feats <- feats[nzchar(feats)]
  feats
}

modern_de_parse_gene_sets <- function(gs_arg) {
  if (is.null(gs_arg) || grepl("^--", gs_arg)) {
    return("H")
  }
  if (toupper(trimws(as.character(gs_arg))) %in% c("", "NONE", "NULL", "NA", "TRUE", "FALSE")) {
    return(character(0))
  }
  cols <- trimws(strsplit(as.character(gs_arg), ",")[[1]])
  cols[nzchar(cols)]
}

modern_de_stage_manifest_path <- function(out_dir, stage) {
  file.path(out_dir, "stages", sprintf("modern_de_%s.manifest.json", stage))
}

modern_de_state_dir <- function(results_abs, slug) {
  file.path(results_abs, ".modern_de_stages", slug)
}

modern_de_state_path <- function(state_dir, stage) {
  file.path(state_dir, sprintf("%s.rds", stage))
}

modern_de_parse_context <- function(root, args, require_organism = FALSE) {
  results_dir <- args[["results-dir"]]
  if (is.null(results_dir) || !length(results_dir) || !nzchar(as.character(results_dir)[1])) {
    stop("--results-dir argument is required")
  }
  results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) {
    norm_path(results_dir)
  } else {
    norm_path(root, results_dir)
  }
  species <- args[["species"]]
  model <- args[["model"]]
  slug <- args[["slug"]]
  if (any(vapply(list(model, slug), is.null, logical(1)))) {
    stop("--model and --slug are required")
  }
  samples_file <- args[["samples"]]
  if (is.null(samples_file)) samples_file <- "config/samples.tsv"
  samples_abs <- if (grepl("^(/|[A-Za-z]:)", samples_file)) {
    samples_file
  } else {
    file.path(root, samples_file)
  }
  features <- modern_de_parse_features(args[["features"]])
  gene_set_collections <- modern_de_parse_gene_sets(args[["gene-sets"]])
  org <- NULL
  if (isTRUE(require_organism) ||
      !is.null(args[["organism-profile-b64"]]) ||
      !is.null(species)) {
    org <- organism_from_cli(args, root, species)
  }
  model_spec <- decode_json_b64(args[["model-spec-b64"]])
  if (is.null(model_spec)) model_spec <- list(name = model, slug = slug)
  paired_raw <- decode_json_b64(args[["paired-b64"]])
  if (is.null(paired_raw)) paired_raw <- list()
  paired_cfg <- paired_config_normalize(paired_raw)
  out_dir <- file.path(results_abs, "models", slug, "modern")
  state_dir <- modern_de_state_dir(results_abs, slug)
  list(
    root = root,
    args = args,
    results_abs = results_abs,
    species = species,
    model = model,
    slug = slug,
    samples_abs = samples_abs,
    features = features,
    gene_set_collections = gene_set_collections,
    org = org,
    model_spec = model_spec,
    paired = paired_cfg,
    out_dir = out_dir,
    state_dir = state_dir
  )
}

modern_de_require_packages <- function(features, org) {
  need_pkgs <- c("data.table", "ggplot2", "ggrepel")
  if ("deseq2" %in% features) need_pkgs <- c(need_pkgs, "DESeq2", "apeglm")
  if (any(c("limma_voom", "limma_trend") %in% features)) need_pkgs <- c(need_pkgs, "limma", "edgeR")
  if ("edger_ql" %in% features) need_pkgs <- c(need_pkgs, "edgeR")
  if (any(c("fgsea", "gsva", "ssgsea", "camera", "fry", "roast") %in% features) &&
      isTRUE(org$msigdb)) {
    need_pkgs <- c(need_pkgs, "msigdbr")
  }
  if ("fgsea" %in% features) need_pkgs <- c(need_pkgs, "fgsea")
  if (any(c("gsva", "ssgsea") %in% features)) need_pkgs <- c(need_pkgs, "GSVA")
  if (any(c("camera", "fry", "roast", "kegga", "goana") %in% features)) {
    need_pkgs <- c(need_pkgs, "limma", "edgeR")
  }
  for (p in unique(need_pkgs)) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop(sprintf("Package %s is required for modern_de", p))
    }
  }
  invisible(TRUE)
}

modern_de_require_stage_packages <- function(pkgs, stage) {
  for (p in unique(pkgs)) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop(sprintf("Package %s is required for modern_de stage %s", p, stage))
    }
  }
  invisible(TRUE)
}

# Package provenance recorded in modern_de stage/final manifests (issue #74).
modern_de_package_info <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    return(list(status = "not_installed", version = NA_character_))
  }
  list(status = "available",
       version = as.character(utils::packageVersion(pkg)))
}

modern_de_package_versions <- function(
    pkgs = c("edgeR", "limma", "DESeq2", "apeglm", "fgsea", "GSVA")) {
  out <- lapply(unique(as.character(pkgs)), modern_de_package_info)
  names(out) <- unique(as.character(pkgs))
  out
}

# edgeR 4.10 renamed calcNormFactors() to normLibSizes(); keep a guarded
# fallback for older supported edgeR builds (issue #74).
modern_de_edger_norm_function <- function() {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("Package edgeR is required for modern_de normalization", call. = FALSE)
  }
  if ("normLibSizes" %in% getNamespaceExports("edgeR")) "normLibSizes" else "calcNormFactors"
}

modern_de_norm_lib_sizes <- function(dge, method = "TMM") {
  if (identical(modern_de_edger_norm_function(), "normLibSizes")) {
    edgeR::normLibSizes(dge, method = method)
  } else {
    edgeR::calcNormFactors(dge, method = method)
  }
}

modern_de_save_state <- function(state_dir, stage, state) {
  dir.create(state_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(state, modern_de_state_path(state_dir, stage))
  invisible(modern_de_state_path(state_dir, stage))
}

modern_de_read_state <- function(state_dir, stage, required = TRUE) {
  p <- modern_de_state_path(state_dir, stage)
  if (!file.exists(p)) {
    if (isTRUE(required)) {
      stop(sprintf("modern_de %s stage state not found: %s (run the upstream stage first)",
                   stage, p), call. = FALSE)
    }
    return(NULL)
  }
  readRDS(p)
}

modern_de_assert_state <- function(state, stage, model, slug) {
  if (!is.list(state) || !identical(as.character(state$stage), stage)) {
    stop(sprintf("modern_de '%s' stage state is invalid or from another stage", stage), call. = FALSE)
  }
  if (!identical(as.character(state$model), as.character(model)) ||
      !identical(as.character(state$slug), as.character(slug))) {
    stop(sprintf("modern_de '%s' stage state does not match model/slug (%s/%s)",
                 stage, model, slug), call. = FALSE)
  }
  invisible(TRUE)
}

modern_de_manifest_sizes <- function(out_dir, files_chr) {
  sizes <- list()
  for (f in files_chr) {
    fp <- file.path(out_dir, f)
    if (file.exists(fp) && !dir.exists(fp)) {
      sz <- file.info(fp)$size
      if (!is.na(sz)) sizes[[f]] <- as.numeric(sz)
    }
  }
  sizes
}

# Deterministic hash helpers for the comparability contract (issue #39).
# Canonical inputs: UTF-8 character IDs sorted in C/radix order. SHA-256 is
# used when the `digest` package is installed; otherwise MD5 is used and the
# algorithm is recorded explicitly in the manifest.
modern_de_hash_algorithm <- function() {
  if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5"
}

modern_de_hash_text <- function(text, algorithm = modern_de_hash_algorithm()) {
  text <- enc2utf8(paste(as.character(text), collapse = ""))
  if (identical(algorithm, "sha256")) {
    if (!requireNamespace("digest", quietly = TRUE)) {
      stop("Package digest is required for sha256 gene universe hashes", call. = FALSE)
    }
    return(as.character(digest::digest(object = text, algo = "sha256",
                                      serialize = FALSE)))
  }
  if (identical(algorithm, "md5")) {
    tf <- tempfile("rtrans_modern_de_hash_")
    on.exit(unlink(tf, force = TRUE), add = TRUE)
    con <- file(tf, open = "wb")
    writeBin(charToRaw(text), con)
    close(con)
    return(unname(as.character(tools::md5sum(tf))))
  }
  stop("Unsupported gene universe hash algorithm: ", algorithm, call. = FALSE)
}

modern_de_gene_universe_info <- function(genes,
                                         algorithm = modern_de_hash_algorithm()) {
  ids <- as.character(unlist(genes, use.names = FALSE))
  ids <- enc2utf8(ids[!is.na(ids) & nzchar(ids)])
  ids <- sort(unique(ids), method = "radix")
  list(
    gene_universe_hash = modern_de_hash_text(paste(ids, collapse = "\n"),
                                             algorithm = algorithm),
    gene_universe_hash_algorithm = algorithm,
    gene_universe_size = as.integer(length(ids)),
    gene_universe_definition = paste0(
      "sorted unique tested gene_id values (C/radix order, UTF-8) joined by ",
      "'\\n' without trailing newline; SHA-256 via digest with explicit MD5 ",
      "fallback when digest is unavailable (algorithm recorded)")
  )
}

modern_de_write_stage_manifest <- function(out_dir, stage, model, slug,
                                           files = character(), status = "ok",
                                           extra = list()) {
  files_chr <- as.character(unlist(files, use.names = FALSE))
  files_chr <- unique(files_chr[nzchar(files_chr)])
  payload <- c(list(
    step = paste0("modern_de_", stage),
    stage = stage,
    model = model,
    slug = slug,
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    status = status,
    files = as.list(files_chr),
    file_sizes = modern_de_manifest_sizes(out_dir, files_chr)
  ), extra)
  path <- modern_de_stage_manifest_path(out_dir, stage)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write_json_file(payload, path)
  invisible(path)
}

modern_de_read_stage_manifest <- function(out_dir, stage) {
  p <- modern_de_stage_manifest_path(out_dir, stage)
  if (!file.exists(p)) {
    stop(sprintf("modern_de stage manifest not found: %s", p), call. = FALSE)
  }
  tryCatch(
    jsonlite::fromJSON(p, simplifyVector = FALSE),
    error = function(e) {
      stop(sprintf("modern_de stage manifest cannot be parsed (%s): %s", p, conditionMessage(e)),
           call. = FALSE)
    }
  )
}

modern_de_clean_owned <- function(out_dir, pattern) {
  if (!dir.exists(out_dir)) return(invisible(character()))
  fs <- list.files(out_dir, pattern = pattern, full.names = TRUE, recursive = FALSE)
  fs <- fs[!dir.exists(fs)]
  if (!length(fs)) return(invisible(character()))
  removed <- basename(fs)
  unlink(fs, force = TRUE)
  invisible(removed)
}

modern_de_reset_plots_dir <- function(out_dir) {
  plots_dir <- file.path(out_dir, "plots")
  if (dir.exists(plots_dir)) unlink(plots_dir, recursive = TRUE, force = TRUE)
  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
  plots_dir
}
