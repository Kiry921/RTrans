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
  input_mode_meta <- decode_json_b64(args[["input-mode-b64"]])
  if (is.null(input_mode_meta) || !is.list(input_mode_meta)) {
    input_mode_meta <- list(mode = "mrna", source = "default")
  }
  if (is.null(input_mode_meta$mode) || !nzchar(as.character(input_mode_meta$mode)[1])) {
    input_mode_meta$mode <- "mrna"
  }
  if (is.list(org)) org$input_mode <- as.character(input_mode_meta$mode)[1]
  model_spec <- decode_json_b64(args[["model-spec-b64"]])
  if (is.null(model_spec)) model_spec <- list(name = model, slug = slug)
  model_overrides_meta <- NULL
  mo_arg <- args[["model-overrides-b64"]]
  if (!is.null(mo_arg) && length(mo_arg) && nzchar(as.character(mo_arg)[1])) {
    model_overrides_meta <- decode_json_b64(as.character(mo_arg)[1])
  }
  if (!is.null(model_overrides_meta) &&
      (!is.list(model_overrides_meta) || !isTRUE(model_overrides_meta$configured))) {
    model_overrides_meta <- NULL
  }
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
    input_mode = input_mode_meta,
    model_spec = model_spec,
    model_overrides = model_overrides_meta,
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

# ---- opt-in correlation main-test mode (issue #88) --------------------------
if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
}
modern_de_correlation_allowed_keys <- c(
  "enabled", "method", "predictor", "missing_policy", "min_n",
  "padj_method", "log_pearson", "precomputed"
)
modern_de_correlation_log_pearson_keys <- c(
  "pseudo_count", "main_component_additive", "main_component_ratio"
)
modern_de_correlation_precomputed_keys <- c("path", "sha256")
modern_de_correlation_output_columns <- c(
  "gene_id", "corr_r", "p_value", "padj", "n", "method", "status",
  "symbol", "biotype"
)
modern_de_correlation_defaults <- function() {
  list(
    missing_policy = "listwise",
    min_n = 3L,
    padj_method = "BH",
    log_pearson = list(
      pseudo_count = 1.0,
      main_component_additive = 0.0,
      main_component_ratio = 1.0
    )
  )
}

modern_de_correlation_scalar_chr <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  v <- tryCatch(trimws(as.character(x[[1]])[1]), error = function(e) NA_character_)
  if (is.na(v) || !nzchar(v)) NULL else v
}

modern_de_correlation_is_num <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
}

modern_de_correlation_registry_spec <- function(key, root = NULL) {
  if (exists("de_registry_correlation_spec", mode = "function")) {
    spec <- tryCatch(de_registry_correlation_spec(key, root = root, required = FALSE),
                     error = function(e) NULL)
    if (!is.null(spec)) return(spec)
  }
  # Fallback only when the registry helper was not sourced (kept identical to
  # workflow/scripts/de_method_registry.json; drift is tested in R tests).
  variant <- sub("^correlation_", "", key)
  labels <- c(
    spearman = "Spearman correlation test",
    pearson = "Pearson correlation test",
    log_pearson = "log-Pearson correlation test"
  )
  list(
    key = key,
    variant = variant,
    family = "correlation",
    method_class = "correlation",
    output_file = "de_correlation.tsv",
    label = labels[[variant]] %||% paste(variant, "correlation test"),
    effect_column = "corr_r",
    pvalue_column = "p_value",
    padj_column = "padj",
    n_column = "n",
    method_column = "method",
    effect_units = "correlation_r"
  )
}

modern_de_correlation_normalize <- function(raw, model = NULL, root = NULL) {
  where <- if (!is.null(model)) sprintf("model '%s'", model) else "correlation"
  if (is.null(raw)) return(NULL)
  if (!is.list(raw)) stop(sprintf("%s: correlation configuration must be a mapping", where), call. = FALSE)
  nms <- names(raw)
  if (length(raw) && (is.null(nms) || any(!nzchar(nms)))) {
    stop(sprintf("%s: correlation configuration must be a named mapping", where), call. = FALSE)
  }
  unknown <- setdiff(nms, modern_de_correlation_allowed_keys)
  if (length(unknown)) {
    stop(sprintf("%s: unknown correlation configuration key(s): %s",
                 where, paste(unknown, collapse = ", ")), call. = FALSE)
  }
  enabled <- raw$enabled
  if (is.null(enabled)) enabled <- FALSE
  if (!is.logical(enabled) || length(enabled) != 1L || is.na(enabled)) {
    stop(sprintf("%s.enabled must be a boolean", where), call. = FALSE)
  }
  if (!is.null(raw$method)) {
    m_chr <- modern_de_correlation_scalar_chr(raw$method)
    if (is.null(m_chr) || !(tolower(m_chr) %in% c("spearman", "pearson", "log_pearson"))) {
      stop(sprintf("%s.method must be one of spearman, pearson, log_pearson", where), call. = FALSE)
    }
  }
  if (!is.null(raw$predictor)) {
    p_chr <- modern_de_correlation_scalar_chr(raw$predictor)
    if (is.null(p_chr)) stop(sprintf("%s.predictor must be a non-empty string", where), call. = FALSE)
  }
  if (!is.null(raw$missing_policy) &&
      !identical(as.character(raw$missing_policy)[1], "listwise")) {
    stop(sprintf("%s.missing_policy must be 'listwise'", where), call. = FALSE)
  }
  if (!is.null(raw$min_n)) {
    mn <- raw$min_n
    if (!is.numeric(mn) || length(mn) != 1L || is.na(mn) || !is.finite(mn) ||
        mn != as.integer(mn) || mn < 3) {
      stop(sprintf("%s.min_n must be an integer >= 3", where), call. = FALSE)
    }
  }
  if (!is.null(raw$padj_method) &&
      !identical(as.character(raw$padj_method)[1], "BH")) {
    stop(sprintf("%s.padj_method must be 'BH'", where), call. = FALSE)
  }
  lp_raw <- raw$log_pearson
  if (!is.null(lp_raw) && !is.list(lp_raw)) {
    stop(sprintf("%s.log_pearson must be a mapping", where), call. = FALSE)
  }
  if (is.list(lp_raw)) {
    unknown_lp <- setdiff(names(lp_raw), modern_de_correlation_log_pearson_keys)
    if (length(unknown_lp)) {
      stop(sprintf("%s.log_pearson: unknown key(s): %s", where,
                   paste(unknown_lp, collapse = ", ")), call. = FALSE)
    }
    for (k in names(lp_raw)) {
      if (!modern_de_correlation_is_num(lp_raw[[k]])) {
        stop(sprintf("%s.log_pearson.%s must be a finite number", where, k), call. = FALSE)
      }
    }
    if (!is.null(lp_raw$pseudo_count) && lp_raw$pseudo_count <= 0) {
      stop(sprintf("%s.log_pearson.pseudo_count must be > 0", where), call. = FALSE)
    }
    if (!is.null(lp_raw$main_component_ratio) && lp_raw$main_component_ratio <= 0) {
      stop(sprintf("%s.log_pearson.main_component_ratio must be > 0", where), call. = FALSE)
    }
  }
  pc_raw <- raw$precomputed
  if (!is.null(pc_raw)) {
    if (!is.list(pc_raw)) stop(sprintf("%s.precomputed must be a mapping", where), call. = FALSE)
    unknown_pc <- setdiff(names(pc_raw), modern_de_correlation_precomputed_keys)
    if (length(unknown_pc)) {
      stop(sprintf("%s.precomputed: unknown key(s): %s", where,
                   paste(unknown_pc, collapse = ", ")), call. = FALSE)
    }
    path_chr <- modern_de_correlation_scalar_chr(pc_raw$path)
    if (is.null(path_chr)) stop(sprintf("%s.precomputed.path must be a non-empty string", where), call. = FALSE)
    if (!is.null(pc_raw$sha256)) {
      sha <- modern_de_correlation_scalar_chr(pc_raw$sha256)
      if (is.null(sha) || !grepl("^[0-9a-fA-F]{64}$", sha)) {
        stop(sprintf("%s.precomputed.sha256 must be a 64-character hex SHA-256", where), call. = FALSE)
      }
    }
  }
  if (!isTRUE(enabled)) return(list(enabled = FALSE))
  method <- tolower(modern_de_correlation_scalar_chr(raw$method) %||% "")
  if (!nzchar(method)) stop(sprintf("%s.method is required when correlation mode is enabled", where), call. = FALSE)
  predictor <- modern_de_correlation_scalar_chr(raw$predictor)
  if (is.null(predictor) && is.null(pc_raw)) {
    stop(sprintf("%s.predictor is required when correlation mode is enabled without precomputed table", where), call. = FALSE)
  }
  defs <- modern_de_correlation_defaults()
  min_n <- if (is.null(raw$min_n)) defs$min_n else as.integer(raw$min_n)
  missing_policy <- if (is.null(raw$missing_policy)) defs$missing_policy else "listwise"
  padj_method <- if (is.null(raw$padj_method)) defs$padj_method else "BH"
  lp <- defs$log_pearson
  if (is.list(lp_raw)) {
    if (!is.null(lp_raw$pseudo_count)) lp$pseudo_count <- as.numeric(lp_raw$pseudo_count)
    if (!is.null(lp_raw$main_component_additive)) lp$main_component_additive <- as.numeric(lp_raw$main_component_additive)
    if (!is.null(lp_raw$main_component_ratio)) lp$main_component_ratio <- as.numeric(lp_raw$main_component_ratio)
  }
  lp$expression_transform <- "log2(CPM + pseudo_count)"
  lp$predictor_transform <- "log2(predictor * main_component_ratio + main_component_additive)"
  key <- paste0("correlation_", method)
  spec <- modern_de_correlation_registry_spec(key, root = root)
  precomputed <- NULL
  if (!is.null(pc_raw)) {
    precomputed <- list(
      path = modern_de_correlation_scalar_chr(pc_raw$path),
      sha256 = modern_de_correlation_scalar_chr(pc_raw$sha256)
    )
  }
  list(
    enabled = TRUE,
    method = method,
    method_key = key,
    method_label = as.character(spec$label %||% paste(method, "correlation test"))[1],
    predictor = predictor,
    predictor_used = is.null(precomputed) && !is.null(predictor),
    missing_policy = missing_policy,
    min_n = min_n,
    padj_method = padj_method,
    log_pearson = lp,
    log_pearson_options_applied = is.null(precomputed) && identical(method, "log_pearson"),
    precomputed = precomputed,
    source_type = if (is.null(precomputed)) "computed" else "precomputed",
    output_file = "de_correlation.tsv",
    output_columns = as.list(modern_de_correlation_output_columns),
    effect_column = "corr_r",
    pvalue_column = "p_value",
    padj_column = "padj",
    n_column = "n",
    method_column = "method",
    effect_units = "correlation_r",
    method_metadata = list(
      key = key,
      variant = method,
      method_class = as.character(spec$method_class %||% "correlation")[1],
      family = as.character(spec$family %||% "correlation")[1],
      effect_units = as.character(spec$effect_units %||% "correlation_r")[1],
      effect_column = as.character(spec$effect_column %||% "corr_r")[1],
      pvalue_column = as.character(spec$pvalue_column %||% "p_value")[1],
      padj_column = as.character(spec$padj_column %||% "padj")[1],
      n_column = as.character(spec$n_column %||% "n")[1],
      label = as.character(spec$label %||% paste(method, "correlation test"))[1],
      estimator_semantics = as.character(spec$estimator_semantics %||% "")[1]
    )
  )
}

modern_de_correlation_hash_file <- function(path) {
  algo <- if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5"
  if (identical(algo, "sha256")) {
    return(list(
      hash = as.character(digest::digest(object = path, file = TRUE, algo = "sha256")),
      algorithm = "sha256"
    ))
  }
  list(hash = unname(as.character(tools::md5sum(path))), algorithm = "md5")
}

modern_de_correlation_missing_token <- function(x) {
  is.na(x) | !nzchar(x) | toupper(x) %in% c("NA", "NAN", "NULL", "N/A", "NA_CHARACTER")
}

modern_de_correlation_validate_precomputed <- function(path, method = NULL,
                                                       sha256_pin = NULL, root = NULL) {
  if (is.null(path) || !nzchar(path)) stop("precomputed correlation table path is empty", call. = FALSE)
  if (!file.exists(path) || dir.exists(path)) {
    stop(sprintf("precomputed correlation table not found: %s", path), call. = FALSE)
  }
  h <- modern_de_correlation_hash_file(path)
  if (!is.null(sha256_pin) && nzchar(sha256_pin)) {
    if (!identical(tolower(h$hash), tolower(sha256_pin)) || !identical(h$algorithm, "sha256")) {
      stop(sprintf("precomputed correlation table sha256 mismatch or sha256 unavailable (algorithm=%s, actual=%s, declared=%s)",
                   h$algorithm, h$hash, sha256_pin), call. = FALSE)
    }
  }
  df <- tryCatch(
    utils::read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                      stringsAsFactors = FALSE, colClasses = "character",
                      quote = "", comment.char = ""),
    error = function(e) stop(sprintf("cannot read precomputed correlation table %s: %s", path, conditionMessage(e)), call. = FALSE)
  )
  header <- names(df)
  required <- c("gene_id", "r", "p")
  allowed <- c(required, "n", "method")
  missing <- setdiff(required, header)
  unknown <- setdiff(header, allowed)
  if (length(missing) || length(unknown)) {
    stop(sprintf(paste0(
      "precomputed correlation table %s schema mismatch: missing required column(s): %s; ",
      "unknown column(s): %s (required: %s; optional: %s; column semantics are never guessed)"),
      path,
      if (length(missing)) paste(missing, collapse = ", ") else "<none>",
      if (length(unknown)) paste(unknown, collapse = ", ") else "<none>",
      paste(required, collapse = ", "), paste(c("n", "method"), collapse = ", ")),
      call. = FALSE)
  }
  if (anyDuplicated(header)) {
    stop(sprintf("precomputed correlation table %s has duplicate column names", path), call. = FALSE)
  }
  if (!nrow(df)) stop(sprintf("precomputed correlation table %s has no data rows", path), call. = FALSE)
  gid <- trimws(as.character(df$gene_id))
  if (anyNA(gid) || any(!nzchar(gid))) {
    stop(sprintf("precomputed correlation table %s contains empty gene_id values", path), call. = FALSE)
  }
  if (anyDuplicated(gid)) {
    dups <- unique(gid[duplicated(gid)])
    stop(sprintf("precomputed correlation table %s contains duplicate gene_id values (e.g. %s)",
                 path, paste(utils::head(dups, 5L), collapse = ", ")), call. = FALSE)
  }
  num_strict <- function(vals, col, lo, hi) {
    out <- suppressWarnings(as.numeric(vals))
    bad <- is.na(out) | !is.finite(out) | out < lo | out > hi
    if (any(bad)) {
      stop(sprintf("precomputed correlation table %s column %s has invalid/non-numeric value(s) (must be finite in [%g, %g]; e.g. %s)",
                   path, col, lo, hi, paste(utils::head(vals[bad], 3L), collapse = ", ")), call. = FALSE)
    }
    out
  }
  r_val <- num_strict(df$r, "r", -1, 1)
  p_val <- num_strict(df$p, "p", 0, 1)
  n_val <- rep(NA_integer_, nrow(df))
  if ("n" %in% header) {
    raw_n <- trimws(as.character(df$n))
    for (i in seq_along(raw_n)) {
      if (is.na(raw_n[i]) || !nzchar(raw_n[i])) next
      v <- suppressWarnings(as.numeric(raw_n[i]))
      if (is.na(v) || !is.finite(v) || v < 3 || v != as.integer(v)) {
        stop(sprintf("precomputed correlation table %s column n has invalid value '%s' at row %d (must be integer >= 3)",
                     path, raw_n[i], i + 1L), call. = FALSE)
      }
      n_val[i] <- as.integer(v)
    }
  }
  method_vals <- character()
  if ("method" %in% header) {
    method_vals <- trimws(as.character(df$method))
    if (anyNA(method_vals) || any(!nzchar(method_vals))) {
      stop(sprintf("precomputed correlation table %s method column contains empty values", path), call. = FALSE)
    }
    u <- unique(tolower(method_vals))
    if (length(u) > 1L) {
      stop(sprintf("precomputed correlation table %s method column must contain a single method; found: %s",
                   path, paste(u, collapse = ", ")), call. = FALSE)
    }
    if (!is.null(method) && nzchar(method) && !identical(u, tolower(method))) {
      stop(sprintf("precomputed correlation table %s method '%s' does not match configured method '%s'",
                   path, u, method), call. = FALSE)
    }
  }
  list(
    table = data.frame(gene_id = gid, r = r_val, p = p_val, n = n_val,
                       method = if ("method" %in% header) method_vals else rep(method %||% "", nrow(df)),
                       stringsAsFactors = FALSE),
    info = list(
      path = normalizePath(path, winslash = "/", mustWork = FALSE),
      exists = TRUE,
      sha256 = h$hash,
      sha256_algorithm = h$algorithm,
      pin = sha256_pin,
      pin_verified = if (is.null(sha256_pin) || !nzchar(sha256_pin)) NA else
        identical(tolower(h$hash), tolower(sha256_pin)),
      columns = as.list(header),
      required_columns = as.list(required),
      optional_columns = as.list(c("n", "method")),
      has_n = "n" %in% header,
      has_method = "method" %in% header,
      methods = as.list(unique(tolower(method_vals))),
      n_rows = nrow(df),
      n_genes = nrow(df),
      status = "ok"
    )
  )
}

modern_de_correlation_validate_predictor <- function(samples, use_samples, predictor,
                                                     method, log_pearson, min_n) {
  if (is.null(predictor) || !nzchar(predictor)) {
    stop("correlation predictor is required for computed correlation tests", call. = FALSE)
  }
  if (!(predictor %in% colnames(samples))) {
    stop(sprintf("correlation predictor '%s' not found in sample table columns: %s",
                 predictor, paste(colnames(samples), collapse = ", ")), call. = FALSE)
  }
  raw <- trimws(as.character(samples[use_samples, predictor]))
  missing_tok <- modern_de_correlation_missing_token(raw)
  present <- raw[!missing_tok]
  num <- suppressWarnings(as.numeric(present))
  if (anyNA(num) || any(!is.finite(num))) {
    bad <- present[is.na(num) | !is.finite(num)]
    stop(sprintf("correlation predictor '%s' must be numeric and finite; invalid value(s): %s",
                 predictor, paste(utils::head(bad, 5L), collapse = ", ")), call. = FALSE)
  }
  values <- rep(NA_real_, length(raw))
  values[!missing_tok] <- num
  names(values) <- use_samples
  if (identical(method, "log_pearson")) {
    arg <- values * log_pearson$main_component_ratio + log_pearson$main_component_additive
    bad <- !is.na(values) & (!is.finite(arg) | arg <= 0)
    if (any(bad)) {
      stop(sprintf(paste0(
        "correlation predictor '%s': log_pearson main-component argument ",
        "predictor * main_component_ratio + main_component_additive must be > 0 ",
        "for every observed value (failed for sample(s): %s; adjust log_pearson options)"),
        predictor, paste(names(values)[bad], collapse = ", ")), call. = FALSE)
    }
  }
  complete_vals <- values[!is.na(values) & is.finite(values)]
  if (!length(complete_vals)) {
    stop(sprintf("correlation predictor '%s' has no non-missing numeric values (listwise policy; no imputation)",
                 predictor), call. = FALSE)
  }
  if (length(unique(complete_vals)) < 2L) {
    stop(sprintf("correlation predictor '%s' is constant among complete values (%s); correlation is not estimable",
                 predictor, unique(complete_vals)[1]), call. = FALSE)
  }
  if (length(complete_vals) < as.integer(min_n)) {
    stop(sprintf("correlation predictor '%s' has only %d complete numeric sample(s); min_n=%d required",
                 predictor, length(complete_vals), as.integer(min_n)), call. = FALSE)
  }
  list(
    values = values,
    info = list(
      predictor = predictor,
      type = "numeric",
      n_samples = length(use_samples),
      n_present = length(present),
      n_missing = sum(missing_tok),
      n_complete = length(complete_vals),
      min = min(complete_vals),
      max = max(complete_vals),
      constant = FALSE,
      missing_samples = as.list(use_samples[is.na(values)]),
      status = "ok"
    )
  )
}

modern_de_correlation_manifest_block <- function(correlation_state) {
  if (is.null(correlation_state) || !isTRUE(correlation_state$enabled)) return(NULL)
  out <- correlation_state
  out$predictor_values <- NULL
  out
}

modern_de_correlation_named_list <- function(x) {
  out <- as.list(as.numeric(x))
  names(out) <- names(x)
  out
}
