# Canonical DE method registry accessor for R consumers (issue #75).
#
# Reads the single shared JSON registry `workflow/scripts/de_method_registry.json`
# (also consumed by workflow/scripts/de_method_registry.py).  R scripts must not
# maintain their own DE method lists/labels/column mappings.
#
# Requires jsonlite (already a runtime dependency of RTrans).

.rtrans_de_registry_cache <- new.env(parent = emptyenv())

rtrans_de_registry_path <- function(root = NULL) {
  cand <- character()
  opt <- getOption("rtrans.de_method_registry")
  if (!is.null(opt) && length(opt) && nzchar(as.character(opt)[1])) {
    cand <- c(cand, as.character(opt)[1])
  }
  if (is.null(root) || !is.character(root) || !length(root) || !nzchar(root[1])) {
    if (exists("root", inherits = TRUE)) {
      r <- get("root", inherits = TRUE)
      if (is.character(r) && length(r) && nzchar(r[1])) root <- r[1]
    }
  }
  if (!is.null(root) && is.character(root) && length(root) && nzchar(root[1])) {
    cand <- c(cand, file.path(root[1], "workflow", "scripts", "de_method_registry.json"))
  }
  cand <- c(
    cand,
    file.path(getwd(), "workflow", "scripts", "de_method_registry.json"),
    file.path(getwd(), "de_method_registry.json")
  )
  for (p in unique(cand)) {
    if (file.exists(p) && !dir.exists(p)) {
      return(normalizePath(p, winslash = "/", mustWork = FALSE))
    }
  }
  stop("DE method registry file not found (expected workflow/scripts/de_method_registry.json)")
}

de_registry_load <- function(root = NULL, refresh = FALSE) {
  path <- rtrans_de_registry_path(root)
  cache_key <- paste0("path:", path)
  if (!isTRUE(refresh) && exists(cache_key, envir = .rtrans_de_registry_cache, inherits = FALSE)) {
    return(get(cache_key, envir = .rtrans_de_registry_cache, inherits = FALSE))
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package jsonlite is required to read the DE method registry")
  }
  reg <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) stop("Cannot parse DE method registry ", path, ": ", conditionMessage(e), call. = FALSE)
  )
  if (!is.list(reg) || !is.list(reg$methods) || !length(reg$methods)) {
    stop("DE method registry ", path, " has no methods mapping", call. = FALSE)
  }
  for (key in names(reg$methods)) {
    spec <- reg$methods[[key]]
    if (!is.list(spec) || !identical(spec$key, key)) {
      stop("DE method registry entry key mismatch for '", key, "' in ", path, call. = FALSE)
    }
  }
  assign(cache_key, reg, envir = .rtrans_de_registry_cache)
  reg
}

de_registry_refresh <- function(root = NULL) {
  de_registry_load(root = root, refresh = TRUE)
}

.rtrans_de_registry_order <- function(methods) {
  keys <- names(methods)
  prio <- vapply(keys, function(k) {
    p <- methods[[k]]$priority
    if (is.null(p) || !length(p) || is.na(p[[1]])) Inf else as.numeric(p[[1]])
  }, numeric(1))
  keys[order(prio, keys)]
}

de_registry_methods <- function(root = NULL) {
  reg <- de_registry_load(root)
  methods <- reg$methods
  methods[.rtrans_de_registry_order(methods)]
}

de_registry_keys <- function(root = NULL, inferential = NULL, include_descriptive = TRUE) {
  methods <- de_registry_methods(root)
  keys <- names(methods)
  if (!isTRUE(include_descriptive)) {
    keys <- keys[!vapply(methods[keys], function(m) isTRUE(m$descriptive), logical(1))]
  }
  if (!is.null(inferential)) {
    keys <- keys[vapply(methods[keys], function(m) isTRUE(m$inferential) == isTRUE(inferential), logical(1))]
  }
  keys
}

de_registry_inferential_keys <- function(root = NULL, primary_only = FALSE) {
  methods <- de_registry_methods(root)
  keys <- names(methods)[vapply(methods, function(m) isTRUE(m$inferential), logical(1))]
  if (isTRUE(primary_only)) {
    keys <- keys[vapply(methods[keys], function(m) isTRUE(m$primary_candidate), logical(1))]
  }
  keys
}

de_registry_consumer_keys <- function(consumer, root = NULL) {
  reg <- de_registry_load(root)
  subsets <- reg$consumer_method_keys
  keys <- if (is.list(subsets)) subsets[[consumer]] else NULL
  if (is.null(keys) || !length(keys)) {
    stop("DE method registry has no consumer subset '", consumer, "'", call. = FALSE)
  }
  keys <- as.character(unlist(keys, use.names = FALSE))
  known <- names(de_registry_methods(root))
  missing <- setdiff(keys, known)
  if (length(missing)) {
    stop("DE method registry consumer subset '", consumer, "' references unknown method(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  keys
}

de_registry_correlation_methods <- function(root = NULL) {
  reg <- de_registry_load(root)
  methods <- reg$correlation_methods
  if (is.null(methods) || !is.list(methods) || !length(methods)) return(list())
  for (key in names(methods)) {
    spec <- methods[[key]]
    if (!is.list(spec) || !identical(spec$key, key)) {
      stop("DE method registry correlation entry key mismatch for '", key, "'", call. = FALSE)
    }
  }
  methods
}

de_registry_correlation_keys <- function(root = NULL) {
  names(de_registry_correlation_methods(root))
}

de_registry_is_correlation_key <- function(key, root = NULL) {
  if (is.null(key) || !length(key) || is.na(key[1]) || !nzchar(as.character(key)[1])) return(FALSE)
  as.character(key)[1] %in% de_registry_correlation_keys(root)
}

de_registry_correlation_key_for_variant <- function(variant, root = NULL) {
  v <- tolower(trimws(as.character(variant)[1]))
  methods <- de_registry_correlation_methods(root)
  for (key in names(methods)) {
    if (identical(tolower(as.character(methods[[key]]$variant)[1]), v)) return(key)
  }
  stop("Unknown correlation method variant '", variant, "' (see de_method_registry.json)", call. = FALSE)
}

de_registry_correlation_spec <- function(key, root = NULL, required = TRUE) {
  methods <- de_registry_correlation_methods(root)
  spec <- if (is.null(key) || !length(key) || is.na(key[1])) NULL else methods[[as.character(key)[1]]]
  if (is.null(spec)) {
    if (isTRUE(required)) {
      stop("Unknown correlation method key '", key, "' (see de_method_registry.json)", call. = FALSE)
    }
    return(NULL)
  }
  spec
}

de_registry_descriptive_key <- function(root = NULL) {
  keys <- de_registry_keys(root, inferential = FALSE)
  if (length(keys)) keys[1] else "two_sample_log2fc_only"
}

de_registry_get <- function(key, root = NULL, required = TRUE) {
  if (is.null(key) || !length(key) || !nzchar(as.character(key)[1])) {
    if (isTRUE(required)) stop("DE method key is required", call. = FALSE)
    return(NULL)
  }
  methods <- de_registry_methods(root)
  spec <- methods[[as.character(key)[1]]]
  if (is.null(spec)) {
    if (isTRUE(required)) {
      stop("Unknown DE method key '", key, "' (see workflow/scripts/de_method_registry.json)", call. = FALSE)
    }
    return(NULL)
  }
  spec
}

de_registry_field <- function(key, field, default = NULL, root = NULL) {
  spec <- de_registry_get(key, root = root, required = TRUE)
  val <- spec[[field]]
  if (is.null(val)) default else val
}

de_registry_label <- function(key, root = NULL, default = NULL) {
  v <- de_registry_field(key, "label", default = default, root = root)
  if (is.null(v)) default else as.character(v)[1]
}

de_registry_output_file <- function(key, root = NULL, default = NULL) {
  v <- de_registry_field(key, "output_file", default = default, root = root)
  if (is.null(v)) default else as.character(v)[1]
}

de_registry_feature <- function(key, root = NULL) {
  v <- de_registry_field(key, "feature", default = NULL, root = root)
  if (is.null(v)) NULL else as.character(v)[1]
}

de_registry_priority <- function(key, root = NULL) {
  spec <- de_registry_get(key, root = root, required = FALSE)
  if (is.null(spec)) return(Inf)
  p <- spec$priority
  if (is.null(p) || !length(p) || is.na(p[[1]])) Inf else as.numeric(p[[1]])
}

de_registry_key_for_file <- function(file, root = NULL) {
  if (is.null(file) || !length(file) || is.na(file[1]) || !nzchar(as.character(file)[1])) return(NULL)
  base <- basename(gsub("\\\\", "/", as.character(file)[1]))
  methods <- de_registry_methods(root)
  for (key in names(methods)) {
    if (identical(as.character(methods[[key]]$output_file), base)) return(key)
  }
  NULL
}

de_registry_spec <- function(key, root = NULL) {
  spec <- de_registry_get(key, root = root, required = TRUE)
  lfc <- spec$effect_column
  padj <- spec$padj_column
  stat <- spec$stat_column
  threshold <- spec$threshold_effect_column
  if (is.null(threshold) || !length(threshold) || is.na(threshold[[1]]) || !nzchar(as.character(threshold)[1])) {
    threshold <- lfc
  }
  list(
    key = as.character(spec$key)[1],
    feature = if (is.null(spec$feature)) NULL else as.character(spec$feature)[1],
    family = as.character(spec$family)[1],
    file = as.character(spec$output_file)[1],
    output_file = as.character(spec$output_file)[1],
    label = as.character(spec$label)[1],
    inferential = isTRUE(spec$inferential),
    descriptive = isTRUE(spec$descriptive),
    implemented = isTRUE(spec$implemented),
    priority = if (is.null(spec$priority) || !length(spec$priority) || is.na(spec$priority[[1]])) Inf else as.numeric(spec$priority[[1]]),
    primary_candidate = isTRUE(spec$primary_candidate),
    is_shrunken = isTRUE(spec$is_shrunken),
    effect_col = if (is.null(lfc) || !length(lfc)) NULL else as.character(lfc)[1],
    lfc_col = if (is.null(lfc) || !length(lfc)) NULL else as.character(lfc)[1],
    threshold_lfc_column = as.character(threshold)[1],
    padj_col = if (is.null(padj) || !length(padj)) NULL else as.character(padj)[1],
    stat_col = if (is.null(stat) || !length(stat)) NULL else as.character(stat)[1],
    estimate_type = as.character(spec$estimate_type)[1],
    estimate = as.character(spec$estimate_display)[1],
    effect_estimator = as.character(spec$effect_estimator)[1],
    estimator_semantics = as.character(spec$estimator_semantics)[1],
    provenance = spec$provenance
  )
}

de_registry_legacy_specs <- function(root = NULL) {
  methods <- de_registry_methods(root)
  out <- list()
  for (key in names(methods)) {
    s <- de_registry_spec(key, root = root)
    out[[key]] <- list(
      key = s$key,
      family = s$family,
      label = s$label,
      estimate_type = s$estimate_type,
      estimate = s$estimate,
      is_shrunken = s$is_shrunken,
      lfc_column = s$effect_col,
      effect_column = s$effect_col,
      threshold_lfc_column = s$threshold_lfc_column,
      padj_column = s$padj_col,
      stat_column = s$stat_col,
      inferential = s$inferential,
      descriptive = s$descriptive,
      table_file = s$file,
      file = s$file,
      priority = if (is.finite(s$priority)) s$priority else NULL
    )
  }
  out
}
