# Stage 3 (modern_de_genesets): fgsea, GSVA and ssGSEA gene set analyses.
# Owns fgsea_*.tsv / gsva_*.tsv / ssgsea_*.tsv tables and the gene-set stage
# state/manifest (issue #9).

modern_de_msig_species_name <- function(sp) {
  canon <- msigdb_normalize_species(sp)
  if (is.null(canon)) {
    stop(sprintf(paste0(
      "Unsupported MSigDB species '%s'; refusing to silently default to human. ",
      "Supported species: %s"), paste(as.character(sp), collapse = ","),
      paste(msigdb_supported_species(), collapse = ", ")), call. = FALSE)
  }
  canon
}

modern_de_resolve_msigdb_species <- function(org, species = NULL) {
  resolve_msigdb_species(org, species)
}

modern_de_msigdb_cache_path <- function(root, species_canon, collection,
                                        database_mode = "msigdbr") {
  safe_token <- function(x, lower = TRUE) {
    val <- trimws(as.character(x)[1])
    if (isTRUE(lower)) val <- tolower(val)
    gsub("[^A-Za-z0-9]+", "_", val)
  }
  file.path(root, "resources", "cache", "msigdb",
            sprintf("msigdb_%s_%s_%s.rds",
                    safe_token(database_mode), safe_token(species_canon),
                    safe_token(collection, lower = FALSE)))
}

modern_de_get_msigdb_sets <- function(root, org, species, collection, fetch = NULL) {
  if (!isTRUE(org$msigdb)) {
    stop("MSigDB is not applicable to this organism profile", call. = FALSE)
  }
  # Resolve BEFORE touching cache paths/files so unsupported species never
  # produce a human (or any other) misleading cache key.
  sp_info <- modern_de_resolve_msigdb_species(org, species)
  db_mode <- sp_info$database_mode
  cache_rds <- modern_de_msigdb_cache_path(root, sp_info$species, collection, db_mode)
  if (file.exists(cache_rds)) {
    cached <- tryCatch(readRDS(cache_rds), error = function(e) e)
    if (!inherits(cached, "error")) return(cached)
    warning(sprintf("Unreadable MSigDB cache %s (%s); recomputing",
                    cache_rds, conditionMessage(cached)), call. = FALSE)
  }
  fetch_fun <- if (!is.null(fetch)) {
    fetch
  } else {
    function(sp, coll) msigdbr::msigdbr(species = sp, collection = coll)
  }
  tab <- tryCatch(
    suppressMessages(suppressWarnings(
      fetch_fun(sp_info$msigdbr_species_arg, collection)
    )),
    error = function(e) {
      stop(sprintf("msigdbr() failed for species '%s' (query species '%s'), collection %s: %s",
                   sp_info$species, sp_info$msigdbr_species_arg, collection,
                   conditionMessage(e)), call. = FALSE)
    }
  )
  tab <- as.data.frame(tab)
  meta <- list(species = sp_info$species,
               species_requested = sp_info$requested,
               species_source = sp_info$source,
               msigdbr_species = sp_info$msigdbr_species_arg,
               database_mode = db_mode,
               collection = collection,
               cache_key = basename(cache_rds))
  if (!nrow(tab)) {
    return(c(list(genes = list(), symbols = list(), source = tab), meta))
  }
  res <- c(list(genes = split(tab$ensembl_gene, tab$gs_name),
                symbols = split(tab$gene_symbol, tab$gs_name),
                source = tab), meta)
  dir.create(dirname(cache_rds), recursive = TRUE, showWarnings = FALSE)
  try(saveRDS(res, cache_rds), silent = TRUE)
  res
}

# Unified collection loader: cached TERM2GENE sets (plants/fungi/yeast and
# profile collections) or MSigDB (model animals only).  Returns genes keyed by
# term id plus optional readable names / symbols.
modern_de_get_collection_sets <- function(root, org, species, collection, universe_genes) {
  coll <- load_gene_set_collection(root, org, collection)
  if (!is.null(coll)) {
    genes_all <- lapply(coll$terms, function(x) unique(x))
    names(genes_all) <- names(coll$terms)
    genes <- lapply(genes_all, function(x) intersect(x, universe_genes))
    names(genes) <- names(coll$terms)
    return(list(genes = genes, genes_all = genes_all, symbols = list(),
                names = coll$term_name, source = coll$file, kind = "cache"))
  }
  if (isTRUE(org$msigdb)) {
    raw <- modern_de_get_msigdb_sets(root, org, species, collection)
    if (is.null(raw) || !length(raw$genes)) return(NULL)
    return(list(genes = raw$genes, genes_all = raw$genes,
                symbols = raw$symbols, names = NULL,
                source = "msigdbr", kind = "msigdb"))
  }
  NULL
}

# ---- correlation-aware gene-set helpers (issue #77) -------------------------
MODERN_DE_GENESET_DEFAULT_MIN_SIZE <- 5L
MODERN_DE_GENESET_MSIGDB_GO_MIN_SIZE <- 15L
MODERN_DE_GENESET_MAX_SIZE <- 500L
MODERN_DE_ORA_FDR_THRESHOLD <- 0.05
MODERN_DE_FRY_SEED <- 42L
MODERN_DE_ROAST_SEED <- 42L
MODERN_DE_ROAST_NROT <- 1999L

modern_de_geneset_pkg_version <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    as.character(utils::packageVersion(pkg))
  } else {
    NA_character_
  }
}

modern_de_normalize_direction <- function(x) {
  if (is.null(x)) return(character())
  v <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(v))
  out[v %in% c("up", "upregulated", "positive", "increased")] <- "Up"
  out[v %in% c("down", "downregulated", "negative", "decreased")] <- "Down"
  out[v %in% c("mixed", "both", "up/down", "down/up")] <- "Mixed"
  out
}

modern_de_geneset_size_bounds <- function(collection, kind = NULL) {
  min_sz <- if (identical(kind, "msigdb") ||
                startsWith(tolower(as.character(collection)[1]), "go")) {
    MODERN_DE_GENESET_MSIGDB_GO_MIN_SIZE
  } else {
    MODERN_DE_GENESET_DEFAULT_MIN_SIZE
  }
  list(min_size = as.integer(min_sz), max_size = as.integer(MODERN_DE_GENESET_MAX_SIZE))
}

# Map collection sets to the tested universe, apply explicit size limits and
# keep track of excluded small/large sets and missing genes for provenance.
modern_de_filter_genesets <- function(sets_raw, universe, collection,
                                      min_size = NULL, max_size = NULL,
                                      as_indices = FALSE) {
  empty <- list(
    sets = list(), mapped_sizes = integer(), raw_sizes = integer(),
    n_sets_total = 0L, n_sets_kept = 0L, n_below_min = 0L, n_above_max = 0L,
    n_empty = 0L, n_genes_missing = 0L,
    min_size = as.integer(if (is.null(min_size)) 0L else min_size),
    max_size = as.integer(if (is.null(max_size)) MODERN_DE_GENESET_MAX_SIZE else max_size),
    size_min_observed = NA_integer_, size_max_observed = NA_integer_
  )
  if (is.null(sets_raw) || is.null(sets_raw$genes) || !length(sets_raw$genes)) {
    return(empty)
  }
  raw_list <- if (!is.null(sets_raw$genes_all)) sets_raw$genes_all else sets_raw$genes
  if (!length(raw_list)) return(empty)
  bounds <- modern_de_geneset_size_bounds(collection, sets_raw$kind)
  if (is.null(min_size)) min_size <- bounds$min_size
  if (is.null(max_size)) max_size <- bounds$max_size
  min_size <- as.integer(min_size)
  max_size <- as.integer(max_size)
  universe <- unique(as.character(universe))
  universe <- universe[!is.na(universe) & nzchar(universe)]
  clean <- lapply(raw_list, function(x) {
    v <- unique(as.character(x))
    v[!is.na(v) & nzchar(v)]
  })
  raw_sizes <- lengths(clean)
  mapped <- lapply(clean, function(v) intersect(v, universe))
  sizes <- lengths(mapped)
  keep <- sizes >= min_size & sizes <= max_size
  kept <- mapped[keep]
  if (isTRUE(as_indices)) {
    kept <- lapply(kept, function(v) as.integer(match(v, universe)))
  }
  missing_genes <- unique(setdiff(unlist(clean, use.names = FALSE), universe))
  list(
    sets = kept,
    mapped_sizes = sizes[keep],
    raw_sizes = raw_sizes[keep],
    n_sets_total = length(clean),
    n_sets_kept = sum(keep),
    n_below_min = sum(sizes < min_size),
    n_above_max = sum(sizes > max_size),
    n_empty = sum(sizes == 0L),
    n_genes_missing = length(missing_genes),
    min_size = min_size,
    max_size = max_size,
    size_min_observed = if (sum(keep)) min(sizes[keep]) else NA_integer_,
    size_max_observed = if (sum(keep)) max(sizes[keep]) else NA_integer_
  )
}

modern_de_effect_metadata <- function(design_state) {
  ci <- design_state$contrast_info
  coef_col <- design_state$coef_col
  ed <- design_state$effect_description
  ed_chr <- if (is.null(ed) || !length(ed)) "" else as.character(ed)[1]
  if (!is.null(ci) && is.list(ci)) {
    f <- if (is.null(ci$factor)) "" else as.character(ci$factor)[1]
    num <- if (is.null(ci$numerator)) "" else as.character(ci$numerator)[1]
    den <- if (is.null(ci$denominator)) "" else as.character(ci$denominator)[1]
    return(list(
      contrast = if (nzchar(f)) sprintf("%s:%s_vs_%s", f, num, den) else "",
      factor = f, numerator = num, denominator = den,
      effect_description = ed_chr, effect_type = "factor_contrast"
    ))
  }
  if (!is.null(coef_col) && length(coef_col) && nzchar(as.character(coef_col)[1])) {
    cc <- as.character(coef_col)[1]
    return(list(
      contrast = cc, factor = "", numerator = "", denominator = "",
      effect_description = if (nzchar(ed_chr)) ed_chr else sprintf("coefficient '%s'", cc),
      effect_type = "coefficient"
    ))
  }
  list(contrast = ed_chr, factor = "", numerator = "", denominator = "",
       effect_description = ed_chr, effect_type = "unknown")
}

# Build the tested-effect contrast vector for the active design exactly as
# used by the DE stage (factor contrast, coefficient or interaction term).
modern_de_method_contrast_vector <- function(design, contrast_vec = NULL,
                                             coef_col = NULL) {
  if (is.null(design) || !is.matrix(design) || is.null(colnames(design))) return(NULL)
  design <- as.matrix(design)
  if (!is.null(contrast_vec)) {
    cv <- suppressWarnings(as.numeric(contrast_vec))
    if (!length(cv) || length(cv) != ncol(design) ||
        anyNA(cv) || any(!is.finite(cv))) return(NULL)
    nm <- names(contrast_vec)
    if (!is.null(nm) && length(nm) == length(cv) && any(nzchar(nm))) {
      if (!all(colnames(design) %in% nm)) return(NULL)
      cv <- cv[match(colnames(design), nm)]
    }
    names(cv) <- colnames(design)
    if (all(abs(cv) < 1e-12)) return(NULL)
    return(cv)
  }
  if (!is.null(coef_col) && length(coef_col) && nzchar(as.character(coef_col)[1])) {
    cc <- as.character(coef_col)[1]
    if (!(cc %in% colnames(design))) return(NULL)
    return(design_coefficient_vector(design, cc))
  }
  NULL
}

# Build one validated, TMM-normalized DGEList from the active design samples.
# Uses edgeR::normLibSizes() when available with a guarded calcNormFactors()
# fallback for older edgeR versions.  Singular/non-estimable designs return an
# explicit reason instead of silently running an invalid test.
modern_de_prepare_dgelist <- function(design_state) {
  counts_nz <- design_state$counts_nz
  meta2 <- design_state$meta2
  design <- design_state$design
  if (is.null(counts_nz) || is.null(rownames(counts_nz))) {
    return(list(ok = FALSE, reason = "counts_nz missing or lacks gene IDs"))
  }
  if (is.null(meta2) || !is.data.frame(meta2) || !nrow(meta2)) {
    return(list(ok = FALSE, reason = "design state has no active samples"))
  }
  samples <- rownames(meta2)
  if (is.null(samples) || anyNA(samples) || any(!nzchar(samples))) {
    return(list(ok = FALSE, reason = "active sample IDs missing in design state"))
  }
  missing <- setdiff(samples, colnames(counts_nz))
  if (length(missing)) {
    return(list(ok = FALSE, reason = sprintf(
      "counts matrix lacks %d active design sample(s): %s",
      length(missing), paste(head(missing, 5), collapse = ", "))))
  }
  counts_active <- counts_nz[, samples, drop = FALSE]
  storage.mode(counts_active) <- "double"
  if (anyNA(counts_active) || any(!is.finite(counts_active)) || any(counts_active < 0)) {
    return(list(ok = FALSE, reason = "active count matrix contains non-finite or negative values"))
  }
  if (is.null(design) || !is.matrix(design)) {
    return(list(ok = FALSE, reason = "design matrix missing"))
  }
  design <- as.matrix(design)
  if (nrow(design) != length(samples)) {
    return(list(ok = FALSE, reason = sprintf(
      "design matrix rows (%d) do not match active samples (%d)",
      nrow(design), length(samples))))
  }
  if (is.null(rownames(design))) rownames(design) <- samples
  if (!identical(rownames(design), samples)) {
    if (!setequal(rownames(design), samples)) {
      return(list(ok = FALSE, reason = "design matrix rownames do not match active sample IDs"))
    }
    design <- design[match(samples, rownames(design)), , drop = FALSE]
  }
  di <- design_matrix_info(design)
  if (isTRUE(di$rank_deficient)) {
    return(list(ok = FALSE, reason = sprintf(
      "design matrix is rank-deficient (rank %d < %d columns: %s)",
      di$design_rank, di$design_columns,
      paste(di$aliased_columns, collapse = ", "))))
  }
  if (is.na(di$residual_df) || di$residual_df < 1L) {
    return(list(ok = FALSE, reason = sprintf(
      "design has no residual degrees of freedom (n=%d, p=%d); correlation/t-tests are not estimable",
      di$design_rows, di$design_columns)))
  }
  cv <- modern_de_method_contrast_vector(
    design, design_state$contrast_vec, design_state$coef_col)
  if (is.null(cv)) {
    return(list(ok = FALSE, reason = "tested contrast/coefficient is missing or malformed"))
  }
  if (!isTRUE(design_effect_estimable(design, cv))) {
    return(list(ok = FALSE, reason = "tested contrast/coefficient is not estimable in the design matrix"))
  }
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    return(list(ok = FALSE, reason = "package edgeR is not available"))
  }
  y <- tryCatch(edgeR::DGEList(counts = counts_active), error = function(e) e)
  if (inherits(y, "error")) {
    return(list(ok = FALSE, reason = sprintf("DGEList construction failed: %s", conditionMessage(y))))
  }
  norm_res <- tryCatch({
    if (exists("normLibSizes", envir = asNamespace("edgeR"), inherits = FALSE)) {
      fn <- get("normLibSizes", envir = asNamespace("edgeR"), inherits = FALSE)
      list(y = fn(y, method = "TMM"), api = "normLibSizes", warning = "")
    } else {
      list(y = suppressMessages(edgeR::calcNormFactors(y, method = "TMM")),
           api = "calcNormFactors", warning = "normLibSizes unavailable in this edgeR version")
    }
  }, error = function(e) {
    yr <- tryCatch(suppressMessages(edgeR::calcNormFactors(y, method = "TMM")),
                   error = function(e2) e2)
    if (inherits(yr, "error")) {
      return(list(error = sprintf(
        "TMM normalization failed (normLibSizes: %s; calcNormFactors: %s)",
        conditionMessage(e), conditionMessage(yr))))
    }
    list(y = yr, api = "calcNormFactors",
         warning = sprintf("normLibSizes failed: %s", conditionMessage(e)))
  })
  if (!is.null(norm_res$error)) {
    return(list(ok = FALSE, reason = norm_res$error))
  }
  y <- norm_res$y
  disp_res <- tryCatch(edgeR::estimateDisp(y, design = design), error = function(e) e)
  if (inherits(disp_res, "error")) {
    return(list(ok = FALSE, reason = sprintf("edgeR::estimateDisp failed: %s",
                                             conditionMessage(disp_res))))
  }
  y <- disp_res
  list(ok = TRUE, y = y, design = design, contrast = cv, samples = samples,
       norm_api = norm_res$api, norm_warning = norm_res$warning,
       dispersion = "edgeR::estimateDisp(y, design) (default robust=FALSE)")
}

modern_de_collection_version <- function(root, org, sets_raw, collection) {
  if (is.null(sets_raw)) return("")
  if (identical(sets_raw$kind, "msigdb")) {
    v <- modern_de_geneset_pkg_version("msigdbr")
    return(if (is.na(v)) "" else paste0("msigdbr ", v))
  }
  if (is.list(org) && !is.null(org$code) && length(org$code) &&
      nzchar(as.character(org$code)[1])) {
    p <- file.path(root, "resources", "annotation_cache",
                   as.character(org$code)[1], "annotation.manifest.json")
    if (file.exists(p)) {
      m <- tryCatch(jsonlite::fromJSON(p, simplifyVector = FALSE),
                    error = function(e) NULL)
      st <- if (is.list(m) && is.list(m$collections)) m$collections[[collection]] else NULL
      if (is.list(st)) {
        rel <- st$release
        if (is.null(rel) && is.list(st$provenance)) rel <- st$provenance$release
        if (!is.null(rel) && length(rel) && nzchar(as.character(rel)[1])) {
          return(as.character(rel)[1])
        }
        src <- st$sources
        if (!is.null(src) && length(src)) {
          return(paste0("annotation cache (no release recorded)"))
        }
      }
    }
  }
  ""
}

modern_de_geneset_set_names <- function(sets_raw, ids) {
  ids <- as.character(ids)
  nm <- rep("", length(ids))
  if (!is.null(sets_raw$names)) {
    v <- sets_raw$names[ids]
    v <- as.character(v)
    ok <- !is.na(v) & nzchar(v)
    nm[ok] <- v[ok]
  }
  if (identical(sets_raw$kind, "msigdb")) {
    miss <- !nzchar(nm)
    nm[miss] <- sub("^[A-Z0-9]+_", "", ids[miss])
  }
  nm[!nzchar(nm)] <- ids[!nzchar(nm)]
  nm
}

modern_de_correlation_columns <- function() {
  c("method", "collection", "collection_source", "collection_version",
    "set_id", "term", "term_name",
    "contrast", "factor", "numerator", "denominator", "effect_description", "effect_type",
    "n_genes", "set_size", "direction", "statistic", "effect", "statistic_type",
    "pvalue", "padj", "pvalue_mixed", "padj_mixed", "prop_up", "prop_down",
    "rotation_seed", "nrot", "status", "reason")
}

modern_de_build_correlation_table <- function(method, res, sets_info, sets_raw,
                                              effect_meta, collection,
                                              source, source_version,
                                              seed = NA_integer_, nrot = NA_integer_) {
  res <- as.data.frame(res, stringsAsFactors = FALSE)
  expected <- names(sets_info$sets)
  if (is.null(expected)) expected <- paste0("set", seq_along(sets_info$sets))
  ids <- rownames(res)
  if (is.null(ids) || !length(ids) || anyNA(ids) || any(!nzchar(ids))) ids <- expected
  if (length(ids) != nrow(res)) ids <- expected[seq_len(nrow(res))]
  pos <- match(ids, expected)
  if (anyNA(pos)) {
    if (nrow(res) == length(expected) && (is.null(rownames(res)) || all(!nzchar(rownames(res))))) {
      ids <- expected
      pos <- seq_along(expected)
    } else {
      stop(sprintf("%s result set IDs do not match collection sets", method), call. = FALSE)
    }
  }
  n_genes <- if ("NGenes" %in% names(res)) as.integer(res$NGenes) else as.integer(sets_info$mapped_sizes[pos])
  set_size <- as.integer(sets_info$raw_sizes[pos])
  if (length(set_size) != nrow(res) || all(is.na(set_size))) set_size <- n_genes
  direction <- if ("Direction" %in% names(res)) {
    modern_de_normalize_direction(res$Direction)
  } else rep(NA_character_, nrow(res))
  pvalue <- if ("PValue" %in% names(res)) as.numeric(res$PValue) else rep(NA_real_, nrow(res))
  padj <- if ("FDR" %in% names(res)) as.numeric(res$FDR) else {
    if (any(is.finite(pvalue))) stats::p.adjust(pvalue, method = "BH") else rep(NA_real_, nrow(res))
  }
  p_mixed <- if ("PValue.Mixed" %in% names(res)) as.numeric(res$PValue.Mixed) else rep(NA_real_, nrow(res))
  f_mixed <- if ("FDR.Mixed" %in% names(res)) as.numeric(res$FDR.Mixed) else {
    if (any(is.finite(p_mixed))) stats::p.adjust(p_mixed, method = "BH") else rep(NA_real_, nrow(res))
  }
  prop_up <- if ("PropUp" %in% names(res)) as.numeric(res$PropUp) else rep(NA_real_, nrow(res))
  prop_down <- if ("PropDown" %in% names(res)) as.numeric(res$PropDown) else rep(NA_real_, nrow(res))
  statistic <- rep(NA_real_, nrow(res))
  statistic_type <- switch(
    method,
    camera = {
      if ("Correlation" %in% names(res)) statistic <- as.numeric(res$Correlation)
      "inter_gene_correlation_estimate"
    },
    fry = "not_returned_by_limma_fry",
    roast = "not_returned_by_limma_roast",
    "not_returned"
  )
  out <- data.frame(
    method = rep(method, nrow(res)),
    collection = rep(collection, nrow(res)),
    collection_source = rep(source, nrow(res)),
    collection_version = rep(source_version, nrow(res)),
    set_id = ids,
    term = ids,
    term_name = modern_de_geneset_set_names(sets_raw, ids),
    contrast = rep(effect_meta$contrast, nrow(res)),
    factor = rep(effect_meta$factor, nrow(res)),
    numerator = rep(effect_meta$numerator, nrow(res)),
    denominator = rep(effect_meta$denominator, nrow(res)),
    effect_description = rep(effect_meta$effect_description, nrow(res)),
    effect_type = rep(effect_meta$effect_type, nrow(res)),
    n_genes = n_genes,
    set_size = set_size,
    direction = direction,
    statistic = statistic,
    effect = statistic,
    statistic_type = rep(statistic_type, nrow(res)),
    pvalue = pvalue,
    padj = padj,
    pvalue_mixed = p_mixed,
    padj_mixed = f_mixed,
    prop_up = prop_up,
    prop_down = prop_down,
    rotation_seed = rep(as.integer(seed), nrow(res)),
    nrot = rep(as.integer(nrot), nrow(res)),
    status = rep("ok", nrow(res)),
    reason = rep("", nrow(res)),
    stringsAsFactors = FALSE
  )
  out <- out[, modern_de_correlation_columns(), drop = FALSE]
  ord <- order(is.na(out$padj), out$padj, is.na(out$pvalue), out$pvalue, out$set_id)
  out[ord, , drop = FALSE]
}

modern_de_read_de_table <- function(read_dir, fn) {
  if (is.null(fn) || !nzchar(fn)) return(NULL)
  fp <- file.path(read_dir, fn)
  if (!file.exists(fp)) return(NULL)
  tryCatch(
    as.data.frame(data.table::fread(fp, sep = "\t", header = TRUE,
                                    data.table = FALSE, check.names = FALSE,
                                    showProgress = FALSE)),
    error = function(e) NULL
  )
}

modern_de_find_col <- function(nms, candidates) {
  lc <- tolower(nms)
  for (cand in candidates) {
    idx <- which(lc == tolower(cand))
    if (length(idx)) return(nms[idx[1]])
  }
  NULL
}

# Choose the inferential DE table for ORA deterministically:
# edgeR QL > DESeq2 > limma-voom > limma-trend.
modern_de_resolve_ora_de_stats <- function(read_dir, de_state) {
  methods <- tolower(as.character(if (is.null(de_state$de_methods_run)) character() else de_state$de_methods_run))
  declared <- as.character(if (is.null(de_state$produced)) character() else de_state$produced)
  declared <- declared[nzchar(declared)]
  methods <- methods[nzchar(methods)]
  candidates <- list()
  add_candidate <- function(method, type, file = NULL) {
    candidates[[length(candidates) + 1L]] <<- list(method = method, type = type, file = file)
  }
  ql_methods <- methods[grepl("edger|ql|quasi", methods) & !grepl("deseq|limma", methods)]
  for (m in ql_methods) add_candidate(m, "edger_ql")
  if (!length(ql_methods)) {
    ql_state_fields <- names(de_state)[grepl("(edger|ql).*output_file$", names(de_state), ignore.case = TRUE)]
    ql_files <- character()
    for (fld in ql_state_fields) {
      v <- de_state[[fld]]
      if (!is.null(v) && length(v) && nzchar(as.character(v)[1])) ql_files <- c(ql_files, as.character(v)[1])
    }
    ql_declared <- declared[grepl("edger|(^|_)ql([._]|$)", tolower(declared)) &
                              grepl("\\.tsv$", tolower(declared))]
    ql_files <- unique(c(ql_files, ql_declared))
    if (length(ql_files)) add_candidate("edger_ql", "edger_ql", ql_files[1])
  }
  if ("deseq2" %in% methods) add_candidate("deseq2", "deseq2")
  if ("limma_voom" %in% methods) add_candidate("limma_voom", "limma_voom")
  if ("limma_trend" %in% methods) add_candidate("limma_trend", "limma_trend")
  if (!length(candidates)) {
    return(list(ok = FALSE, reason = "no declared inferential DE table (edgeR QL/DESeq2/limma-voom/limma-trend) available"))
  }
  resolve_file <- function(cand) {
    if (!is.null(cand$file) && nzchar(cand$file)) return(cand$file)
    if (identical(cand$type, "edger_ql")) {
      fld <- paste0(cand$method, "_output_file")
      if (!is.null(de_state[[fld]]) && length(de_state[[fld]]) &&
          nzchar(as.character(de_state[[fld]])[1])) return(as.character(de_state[[fld]])[1])
      fld2 <- names(de_state)[grepl("(edger|ql).*output_file$", names(de_state), ignore.case = TRUE)]
      if (length(fld2)) {
        v <- de_state[[fld2[1]]]
        if (!is.null(v) && length(v) && nzchar(as.character(v)[1])) return(as.character(v)[1])
      }
      cand_files <- declared[grepl("edger|ql", tolower(declared)) &
                               grepl("\\.tsv$", tolower(declared))]
      if (!length(cand_files)) {
        cand_files <- c("de_edger_ql.tsv", "de_edger_qlf.tsv", "de_edger_ql_tsv")
        cand_files <- cand_files[file.exists(file.path(read_dir, cand_files))]
      }
      return(if (length(cand_files)) cand_files[1] else "")
    }
    if (identical(cand$type, "deseq2")) {
      fn <- de_state$deseq2_output_file
      if (!is.null(fn) && length(fn) && nzchar(as.character(fn)[1])) return(as.character(fn)[1])
      cand_files <- c("de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv")
      cand_files <- cand_files[file.exists(file.path(read_dir, cand_files))]
      return(if (length(cand_files)) cand_files[1] else "")
    }
    if (identical(cand$type, "limma_voom")) return("de_limma_voom.tsv")
    if (identical(cand$type, "limma_trend")) return("de_limma_trend.tsv")
    ""
  }
  tried <- character()
  for (cand in candidates) {
    fn <- resolve_file(cand)
    if (!nzchar(fn) || !file.exists(file.path(read_dir, fn))) {
      tried <- c(tried, sprintf("%s:%s missing", cand$method, if (nzchar(fn)) fn else "file"))
      next
    }
    if (length(declared) && !(fn %in% declared)) {
      tried <- c(tried, sprintf("%s:%s not declared in DE state", cand$method, fn))
      next
    }
    df <- modern_de_read_de_table(read_dir, fn)
    if (is.null(df) || !nrow(df)) {
      tried <- c(tried, sprintf("%s:%s unreadable/empty", cand$method, fn))
      next
    }
    gene_col <- modern_de_find_col(names(df), c("gene_id", "gene", "id"))
    lfc_col <- modern_de_find_col(names(df), c("log2FoldChange", "logFC", "log2FC", "log2FoldChange_MLE"))
    stat_col <- modern_de_find_col(names(df), c("stat", "F", "t", "LR", "z"))
    p_col <- modern_de_find_col(names(df), c("pvalue", "PValue", "P.Value", "p.value"))
    padj_col <- modern_de_find_col(names(df), c("padj", "FDR", "adj.P.Val", "p.adjust"))
    if (is.null(gene_col) || is.null(lfc_col) || is.null(stat_col) ||
        (is.null(p_col) && is.null(padj_col))) {
      tried <- c(tried, sprintf("%s:%s missing required columns", cand$method, fn))
      next
    }
    padj_source <- "declared padj/FDR column"
    pv <- if (!is.null(p_col)) suppressWarnings(as.numeric(df[[p_col]])) else rep(NA_real_, nrow(df))
    pj <- if (!is.null(padj_col)) suppressWarnings(as.numeric(df[[padj_col]])) else rep(NA_real_, nrow(df))
    if (is.null(padj_col)) {
      pj <- stats::p.adjust(pv, method = "BH")
      padj_source <- sprintf("BH recomputed from %s (no padj column)", p_col)
    }
    out <- data.frame(
      gene_id = as.character(df[[gene_col]]),
      logFC = suppressWarnings(as.numeric(df[[lfc_col]])),
      statistic = suppressWarnings(as.numeric(df[[stat_col]])),
      pvalue = pv,
      padj = pj,
      stringsAsFactors = FALSE
    )
    if (is.null(p_col)) p_col <- padj_col
    return(list(
      ok = TRUE, method = cand$method, type = cand$type, table = fn,
      statistic_column = stat_col, effect_column = lfc_col,
      pvalue_column = p_col, padj_column = if (is.null(padj_col)) "BH_adjusted" else padj_col,
      padj_source = padj_source, data = out, n_genes = nrow(out),
      tried = tried
    ))
  }
  list(ok = FALSE, reason = paste(c("no suitable inferential DE table found",
                                    if (length(tried)) tried else character()),
                                  collapse = "; "))
}

modern_de_map_entrez <- function(ann, genes) {
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  mapped <- rep(NA_character_, length(genes))
  names(mapped) <- genes
  if (is.null(ann) || !is.data.frame(ann) ||
      !all(c("gene_id", "entrez") %in% names(ann))) {
    return(list(ok = FALSE, reason = "annotation table lacks gene_id/entrez columns",
                mapped = mapped, valid = rep(FALSE, length(genes)),
                n_genes = length(genes), n_mapped = 0L, n_missing = length(genes)))
  }
  idx <- match(genes, as.character(ann$gene_id))
  has <- !is.na(idx)
  ez <- rep(NA_character_, length(genes))
  ez[has] <- as.character(ann$entrez[idx[has]])
  ez <- trimws(ez)
  ok <- !is.na(ez) & nzchar(ez) & toupper(ez) != "NA" & ez != "<NA>"
  mapped[ok] <- ez[ok]
  list(ok = any(ok),
       reason = if (any(ok)) "" else "no Entrez IDs in annotation for tested genes",
       mapped = mapped, valid = ok, n_genes = length(genes),
       n_mapped = sum(ok), n_missing = sum(!ok))
}

modern_de_kegga_rest_plan <- function(org, ann, universe_genes,
                                      package_available = function(pkg) requireNamespace(pkg, quietly = TRUE)) {
  kegg <- if (is.list(org)) org$kegg else NULL
  if (is.null(kegg) || !is.list(kegg)) {
    return(list(applicable = FALSE, reason = "no KEGG configuration in organism profile",
                species_kegg = "", entrez_map = NULL))
  }
  mode <- if (is.null(kegg$mode)) "rest" else tolower(trimws(as.character(kegg$mode)[1]))
  if (identical(mode, "none")) {
    return(list(applicable = FALSE, reason = "KEGG source disabled for organism (mode: none)",
                species_kegg = "", entrez_map = NULL))
  }
  code <- if (is.null(kegg$code)) "" else trimws(as.character(kegg$code)[1])
  if (is.na(code) || !nzchar(code)) {
    return(list(applicable = FALSE, reason = "no KEGG organism/species code in organism profile",
                species_kegg = "", entrez_map = NULL))
  }
  if (!identical(mode, "rest")) {
    return(list(applicable = FALSE, reason = sprintf(
      "KEGG mode '%s' has no species-specific KEGG REST link mapping (species.KEGG)", mode),
      species_kegg = code, entrez_map = NULL))
  }
  if (!isTRUE(package_available("limma"))) {
    return(list(applicable = FALSE, reason = "limma package unavailable",
                species_kegg = code, entrez_map = NULL))
  }
  if (is.list(org$orgdb) && !is.null(org$orgdb$package) &&
      length(org$orgdb$package) && nzchar(as.character(org$orgdb$package)[1])) {
    orgdb_pkg <- as.character(org$orgdb$package)[1]
    if (!isTRUE(package_available(orgdb_pkg))) {
      return(list(applicable = FALSE,
                  reason = sprintf("required OrgDb package %s is not installed", orgdb_pkg),
                  species_kegg = code, entrez_map = NULL))
    }
  }
  emap <- modern_de_map_entrez(ann, universe_genes)
  if (!isTRUE(emap$ok)) {
    return(list(applicable = FALSE, reason = emap$reason,
                species_kegg = code, entrez_map = emap))
  }
  list(applicable = TRUE, reason = "", species_kegg = code, entrez_map = emap,
       mode = mode)
}

modern_de_goana_plan <- function(org, ann, universe_genes,
                                 package_available = function(pkg) requireNamespace(pkg, quietly = TRUE)) {
  pkg <- ""
  pkg_source <- ""
  if (is.list(org) && is.list(org$orgdb) &&
      !is.null(org$orgdb$package) && length(org$orgdb$package) &&
      nzchar(as.character(org$orgdb$package)[1])) {
    pkg <- as.character(org$orgdb$package)[1]
    pkg_source <- "org$orgdb$package"
  } else if (is.list(org) && !is.null(org$code) && length(org$code) &&
             nzchar(as.character(org$code)[1])) {
    code <- tolower(as.character(org$code)[1])
    code_map <- c(hsa = "Hs", mmu = "Mm", rno = "Rn", dme = "Dm", ptr = "Pt")
    if (code %in% names(code_map)) {
      pkg <- sprintf("org.%s.eg.db", unname(code_map[[code]]))
      pkg_source <- "org$code (supported Entrez OrgDb species)"
    }
  }
  if (!nzchar(pkg)) {
    return(list(applicable = FALSE, reason = "no supported OrgDb package configured for organism",
                species = "", orgdb_package = "", package_source = "",
                entrez_map = NULL))
  }
  if (!grepl("^org\\.[A-Za-z0-9]+\\.eg\\.db$", pkg)) {
    return(list(applicable = FALSE, reason = sprintf(
      "OrgDb package %s is not a supported org.*.eg.db Entrez/GO mapping for limma::goana", pkg),
      species = "", orgdb_package = pkg, package_source = pkg_source,
      entrez_map = NULL))
  }
  species <- sub("^org\\.([A-Za-z0-9]+)\\.eg\\.db$", "\\1", pkg)
  if (!isTRUE(package_available(pkg))) {
    return(list(applicable = FALSE, reason = sprintf(
      "required OrgDb package %s is not installed", pkg),
      species = species, orgdb_package = pkg, package_source = pkg_source,
      entrez_map = NULL))
  }
  for (req in c("GO.db", "AnnotationDbi")) {
    if (!isTRUE(package_available(req))) {
      return(list(applicable = FALSE, reason = sprintf(
        "required package %s is not installed", req),
        species = species, orgdb_package = pkg, package_source = pkg_source,
        entrez_map = NULL))
    }
  }
  emap <- modern_de_map_entrez(ann, universe_genes)
  if (!isTRUE(emap$ok)) {
    return(list(applicable = FALSE, reason = emap$reason,
                species = species, orgdb_package = pkg, package_source = pkg_source,
                entrez_map = emap))
  }
  list(applicable = TRUE, reason = "", species = species,
       orgdb_package = pkg, package_source = pkg_source, entrez_map = emap)
}

modern_de_table_ora_columns <- function() {
  c("method", "collection", "collection_source", "collection_version",
    "set_id", "term", "term_name", "ontology",
    "contrast", "factor", "numerator", "denominator", "effect_description", "effect_type",
    "de_method", "de_table", "de_statistic_column", "de_statistic_type",
    "fdr_threshold", "set_size", "n_genes", "overlap",
    "de_count", "de_up", "de_down", "direction",
    "statistic", "effect", "statistic_type",
    "pvalue", "padj", "pvalue_up", "pvalue_down", "padj_up", "padj_down",
    "gene_ids", "genes", "status", "reason",
    "ID", "Term", "ONTOLOGY", "N", "DE", "Up", "Down",
    "P.DE", "P.Up", "P.Down", "FDR", "FDR.Up", "FDR.Down")
}

modern_de_build_ora_table <- function(method, res, id_col, term_col, ontology_col,
                                      gene_pathway_map, de_ids, universe_ids,
                                      symbol_map_method, effect_meta, de_stats,
                                      fdr_threshold, source, source_version,
                                      method_collection) {
  res <- as.data.frame(res, stringsAsFactors = FALSE)
  ids <- if (is.null(id_col)) rownames(res) else as.character(res[[id_col]])
  if (is.null(ids)) ids <- rownames(res)
  n <- nrow(res)
  de_ids <- unique(as.character(de_ids))
  universe_ids <- unique(as.character(universe_ids))
  n_genes <- if ("N" %in% names(res)) as.integer(res$N) else rep(NA_integer_, n)
  up <- if ("Up" %in% names(res)) as.integer(res$Up) else rep(0L, n)
  down <- if ("Down" %in% names(res)) as.integer(res$Down) else rep(0L, n)
  de_counts <- if ("DE" %in% names(res)) as.integer(res$DE) else up + down
  p_de <- if ("P.DE" %in% names(res)) as.numeric(res$P.DE) else
    if ("P.Value" %in% names(res)) as.numeric(res$P.Value) else rep(NA_real_, n)
  p_up <- if ("P.Up" %in% names(res)) as.numeric(res$P.Up) else rep(NA_real_, n)
  p_down <- if ("P.Down" %in% names(res)) as.numeric(res$P.Down) else rep(NA_real_, n)
  padj <- stats::p.adjust(p_de, method = "BH")
  padj_up <- stats::p.adjust(p_up, method = "BH")
  padj_down <- stats::p.adjust(p_down, method = "BH")
  direction <- ifelse(up > 0L & down == 0L, "Up",
                      ifelse(down > 0L & up == 0L, "Down",
                             ifelse(up > 0L & down > 0L, "Mixed", NA_character_)))
  term_name <- if (!is.null(term_col) && term_col %in% names(res)) as.character(res[[term_col]]) else ids
  ontology <- if (!is.null(ontology_col) && ontology_col %in% names(res)) as.character(res[[ontology_col]]) else rep(NA_character_, n)
  gene_ids <- rep("", n)
  genes <- rep("", n)
  if (!is.null(gene_pathway_map) && "gene" %in% names(gene_pathway_map) &&
      "pathway" %in% names(gene_pathway_map) && length(de_ids)) {
    gp <- gene_pathway_map
    gp <- gp[as.character(gp$gene) %in% de_ids & as.character(gp$pathway) %in% ids, , drop = FALSE]
    if (nrow(gp)) {
      sp <- split(as.character(gp$gene), as.character(gp$pathway))
      for (i in seq_len(n)) {
        g <- sp[[ids[i]]]
        if (!is.null(g) && length(g)) {
          g <- unique(g)
          gene_ids[i] <- paste(g, collapse = ";")
          if (is.function(symbol_map_method)) {
            sy <- symbol_map_method(g)
            sy <- as.character(sy)
            sy[is.na(sy) | !nzchar(sy)] <- g[is.na(sy) | !nzchar(sy)]
            genes[i] <- paste(sy, collapse = ";")
          }
        }
      }
    }
  }
  out <- data.frame(
    method = rep(method, n),
    collection = rep(method_collection, n),
    collection_source = rep(source, n),
    collection_version = rep(source_version, n),
    set_id = ids,
    term = ids,
    term_name = term_name,
    ontology = ontology,
    contrast = rep(effect_meta$contrast, n),
    factor = rep(effect_meta$factor, n),
    numerator = rep(effect_meta$numerator, n),
    denominator = rep(effect_meta$denominator, n),
    effect_description = rep(effect_meta$effect_description, n),
    effect_type = rep(effect_meta$effect_type, n),
    de_method = rep(de_stats$method, n),
    de_table = rep(de_stats$table, n),
    de_statistic_column = rep(de_stats$statistic_column, n),
    de_statistic_type = rep("significance_cutoff_on_de_table", n),
    fdr_threshold = rep(as.numeric(fdr_threshold), n),
    set_size = n_genes,
    n_genes = n_genes,
    overlap = de_counts,
    de_count = de_counts,
    de_up = up,
    de_down = down,
    direction = direction,
    statistic = rep(NA_real_, n),
    effect = rep(NA_real_, n),
    statistic_type = rep("not_returned_by_limma_ora", n),
    pvalue = p_de,
    padj = padj,
    pvalue_up = p_up,
    pvalue_down = p_down,
    padj_up = padj_up,
    padj_down = padj_down,
    gene_ids = gene_ids,
    genes = genes,
    status = rep("ok", n),
    reason = rep("", n),
    ID = ids,
    Term = term_name,
    ONTOLOGY = ontology,
    N = n_genes,
    DE = de_counts,
    Up = up,
    Down = down,
    P.DE = p_de,
    P.Up = p_up,
    P.Down = p_down,
    FDR = padj,
    FDR.Up = padj_up,
    FDR.Down = padj_down,
    stringsAsFactors = FALSE
  )
  out <- out[, modern_de_table_ora_columns(), drop = FALSE]
  out[order(is.na(out$padj), out$padj, is.na(out$pvalue), out$pvalue, out$set_id), , drop = FALSE]
}

modern_de_genesets_stage <- function(ctx, design_state, de_state) {
  list2env(design_state, envir = environment())
  model <- design_state$model
  slug <- design_state$slug
  features <- ctx$features
  gene_set_collections <- ctx$gene_set_collections
  has_feature <- function(f) f %in% features
  out_dir <- if (!is.null(ctx$out_dir)) ctx$out_dir else design_state$out_dir
  read_dir <- if (!is.null(ctx$read_out_dir)) ctx$read_out_dir else design_state$out_dir

  collection_set_features <- c("fgsea", "gsva", "ssgsea", "camera", "fry", "roast")
  all_geneset_features <- c(collection_set_features, "kegga", "goana")
  collection_feature_requested <- any(collection_set_features %in% features)
  gene_set_features <- any(all_geneset_features %in% features)
  msigdb_needed <- isTRUE(org$msigdb) && collection_feature_requested && !isTRUE(two_sample_mode)
  msigdb_info <- if (msigdb_needed) {
    # Fail explicitly (and before cleaning/writing outputs or creating cache
    # keys) when the profile requests MSigDB but its species is unsupported.
    modern_de_resolve_msigdb_species(org, species)
  } else NULL
  msigdb_state <- if (!is.null(msigdb_info)) {
    list(
      enabled = TRUE,
      status = "resolved",
      database_mode = msigdb_info$database_mode,
      species = msigdb_info$species,
      requested_species = msigdb_info$requested,
      species_source = msigdb_info$source,
      msigdbr_species_arg = msigdb_info$msigdbr_species_arg,
      cache_key_pattern = sprintf("msigdb_%s_<species>_<collection>.rds",
                                  msigdb_info$database_mode)
    )
  } else {
    list(
      enabled = isTRUE(org$msigdb),
      status = if (!isTRUE(org$msigdb)) {
        "not_applicable"
      } else if (isTRUE(two_sample_mode)) {
        "skipped (two-sample log2FC-only mode)"
      } else if (!collection_feature_requested) {
        "skipped (no collection-based gene-set features requested)"
      } else {
        "not_resolved"
      },
      database_mode = if (isTRUE(org$msigdb)) "msigdbr" else NA_character_,
      species = NA_character_,
      requested_species = NA_character_,
      species_source = NA_character_,
      msigdbr_species_arg = NA_character_
    )
  }

  pkgs <- "data.table"
  if (!isTRUE(two_sample_mode)) {
    if (collection_feature_requested && isTRUE(org$msigdb)) {
      pkgs <- c(pkgs, "msigdbr")
    }
    if (has_feature("fgsea")) pkgs <- c(pkgs, "fgsea")
    if (any(c("gsva", "ssgsea") %in% features)) pkgs <- c(pkgs, "GSVA")
    if (any(c("camera", "fry", "roast", "kegga", "goana") %in% features)) {
      pkgs <- c(pkgs, "limma", "edgeR")
    }
  }
  modern_de_require_stage_packages(pkgs, "genesets")
  suppressPackageStartupMessages(library(data.table))

  # Output/stale-file cleanup is handled by the caller's transactional commit
  # (issue #63); this stage only writes its new files into out_dir.
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  produced <- character()
  out_file <- function(name) {
    p <- file.path(out_dir, name)
    produced <<- c(produced, name)
    p
  }

  effect_meta <- modern_de_effect_metadata(design_state)
  analysis_settings <- list(
    camera = list(
      analysis = "camera", enabled = has_feature("camera"),
      status = if (has_feature("camera")) "pending" else "not_requested",
      reason = "", package_version = modern_de_geneset_pkg_version("limma"),
      inter_gene_cor = "estimated (NA)", inter_gene_cor_mode = "estimated",
      use_ranks = FALSE, allow_neg_cor = FALSE, sort = FALSE
    ),
    fry = list(
      analysis = "fry", enabled = has_feature("fry"),
      status = if (has_feature("fry")) "pending" else "not_requested",
      reason = "", package_version = modern_de_geneset_pkg_version("limma"),
      seed = as.integer(MODERN_DE_FRY_SEED), sort = "directional"
    ),
    roast = list(
      analysis = "roast", enabled = has_feature("roast"),
      status = if (has_feature("roast")) "pending" else "not_requested",
      reason = "", package_version = modern_de_geneset_pkg_version("limma"),
      seed = as.integer(MODERN_DE_ROAST_SEED), nrot = as.integer(MODERN_DE_ROAST_NROT),
      set_statistic = "mean", approx_zscore = TRUE,
      caveats = paste0("self-contained rotation test (limma/edgeR roast); ",
                       "p-value resolution is bounded by nrot and rotations test the ",
                       "competitive null; not equivalent to gene-sampling GSEA")
    ),
    kegga = list(
      analysis = "kegga", enabled = has_feature("kegga"),
      status = if (has_feature("kegga")) "pending" else "not_requested",
      reason = "", package_version = modern_de_geneset_pkg_version("limma"),
      fdr_threshold = MODERN_DE_ORA_FDR_THRESHOLD,
      de_table_selection_order = list("edger_ql", "deseq2", "limma_voom", "limma_trend"),
      de_method_used = NA_character_, de_table_used = NA_character_,
      de_statistic_column = NA_character_, de_effect_column = NA_character_,
      species_kegg = NA_character_, mapping_source = NA_character_,
      collection_source = NA_character_, collection_version = NA_character_,
      return_tables = "limma::kegga (Pathway/N/Up/Down/DE/P.Up/P.Down/P.DE)",
      assumptions = paste0("ORA-like over-representation test using a significance ",
                           "threshold and hypergeometric test; not equivalent to ",
                           "GSEA/camera/fry")
    ),
    goana = list(
      analysis = "goana", enabled = has_feature("goana"),
      status = if (has_feature("goana")) "pending" else "not_requested",
      reason = "", package_version = modern_de_geneset_pkg_version("limma"),
      fdr_threshold = MODERN_DE_ORA_FDR_THRESHOLD,
      de_table_selection_order = list("edger_ql", "deseq2", "limma_voom", "limma_trend"),
      de_method_used = NA_character_, de_table_used = NA_character_,
      de_statistic_column = NA_character_, de_effect_column = NA_character_,
      species = NA_character_, orgdb_package = NA_character_,
      collection_source = NA_character_, collection_version = NA_character_,
      return_tables = "limma::goana (Term/Ont/ID/N/Up/Down/DE/P.Up/P.Down/P.DE)",
      assumptions = paste0("ORA-like over-representation test using a significance ",
                           "threshold and hypergeometric test; not equivalent to ",
                           "GSEA/camera/fry")
    )
  )
  dge_settings <- list(
    status = if (any(c("camera", "fry", "roast") %in% features)) "pending" else "not_requested",
    reason = "", normalization_method = "TMM",
    normalization_api = NA_character_, dispersion = NA_character_,
    n_genes = NA_integer_, n_samples = NA_integer_,
    design_columns = as.list(if (is.null(colnames(design_state$design))) character() else colnames(design_state$design)),
    design_rank = NA_integer_, residual_df = NA_integer_,
    contrast_vector = list(), notes = paste0(
      "TMM-normalized DGEList built once from counts_nz and active design samples; ",
      "edgeR::normLibSizes() with guarded calcNormFactors() fallback")
  )
  contrast_vector_obj <- tryCatch(
    modern_de_method_contrast_vector(design_state$design,
                                     design_state$contrast_vec,
                                     design_state$coef_col),
    error = function(e) NULL
  )
  if (!is.null(contrast_vector_obj)) {
    dge_settings$contrast_vector <- as.list(contrast_vector_obj)
  }

  collection_status_rows <- list()
  record_collection_status <- function(analysis, collection, status, n_sets = 0L,
                                       n_genes = 0L, source = "",
                                       source_version = "",
                                       min_size = NA_integer_, max_size = NA_integer_,
                                       n_below_min = NA_integer_, n_above_max = NA_integer_,
                                       n_genes_missing = NA_integer_, reason = "") {
    collection_status_rows[[length(collection_status_rows) + 1L]] <<- data.frame(
      analysis = analysis, collection = collection, n_sets = as.integer(n_sets),
      n_genes = as.integer(n_genes), status = status, source = source,
      source_version = source_version,
      min_size = as.integer(min_size), max_size = as.integer(max_size),
      n_below_min = as.integer(n_below_min), n_above_max = as.integer(n_above_max),
      n_genes_missing = as.integer(n_genes_missing),
      reason = reason,
      stringsAsFactors = FALSE)
  }

  if (isTRUE(two_sample_mode)) {
    if (has_feature("fgsea")) record_collection_status("fgsea", "all", "skipped (two-sample log2FC-only mode)")
    if (any(c("gsva", "ssgsea") %in% features)) record_collection_status("gsva", "all", "skipped (two-sample log2FC-only mode)")
    for (m in c("camera", "fry", "roast", "kegga", "goana")) {
      if (has_feature(m)) {
        record_collection_status(m, "all", "skipped (two-sample log2FC-only mode)",
                                 reason = "two-sample log2FC-only mode has no inferential p-values")
        analysis_settings[[m]]$status <- "skipped (two-sample log2FC-only mode)"
        analysis_settings[[m]]$reason <- "two-sample log2FC-only mode has no inferential p-values"
      }
    }
    if (dge_settings$status != "not_requested") {
      dge_settings$status <- "skipped (two-sample log2FC-only mode)"
      dge_settings$reason <- "two-sample log2FC-only mode has no inferential p-values"
    }
  }

  # Ranked statistic for GSEA: prefer limma-voom, else DESeq2.  DE tables are
  # read back from the canonical files written by the DE stage.
  rank_stats_ensg <- function() {
    read_de <- function(fn) {
      fp <- file.path(read_dir, fn)
      if (!file.exists(fp)) return(NULL)
      as.data.frame(data.table::fread(fp, sep = "\t", header = TRUE,
                                      data.table = FALSE, check.names = FALSE,
                                      showProgress = FALSE))
    }
    if ("limma_voom" %in% de_state$de_methods_run) {
      d <- read_de("de_limma_voom.tsv")
      if (is.null(d) || !("t" %in% names(d)) || !("gene_id" %in% names(d))) return(NULL)
      v <- stats::setNames(as.numeric(d$t), as.character(d$gene_id))
    } else if ("deseq2" %in% de_state$de_methods_run) {
      fn <- de_state$deseq2_output_file
      if (is.null(fn) || !nzchar(fn)) return(NULL)
      d <- read_de(fn)
      if (is.null(d) || !("stat" %in% names(d)) || !("gene_id" %in% names(d))) return(NULL)
      v <- stats::setNames(as.numeric(d$stat), as.character(d$gene_id))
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
        sets_raw <- modern_de_get_collection_sets(root, org, species, gs, names(stats))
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
      sets_raw <- modern_de_get_collection_sets(root, org, species, gs, rownames(expr))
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

  # ---- camera / fry / roast ---------------------------------------------------
  if (any(c("camera", "fry", "roast") %in% features) && !two_sample_mode) {
    suppressPackageStartupMessages({ library(limma); library(edgeR) })
    dge_res <- modern_de_prepare_dgelist(design_state)
    if (!isTRUE(dge_res$ok)) {
      reason <- if (is.null(dge_res$reason)) "DGEList preparation failed" else dge_res$reason
      dge_settings$status <- paste0("skipped (", reason, ")")
      dge_settings$reason <- reason
      warning(sprintf("Correlation-aware gene-set tests skipped: %s", reason), call. = FALSE)
      for (m in c("camera", "fry", "roast")) {
        if (has_feature(m)) {
          record_collection_status(m, "all", paste0("skipped (", reason, ")"),
                                   reason = reason)
          analysis_settings[[m]]$status <- paste0("skipped (", reason, ")")
          analysis_settings[[m]]$reason <- reason
        }
      }
    } else {
      dge_y <- dge_res$y
      dge_design <- dge_res$design
      dge_contrast <- dge_res$contrast
      di <- design_matrix_info(dge_design)
      dge_settings$status <- "ok"
      dge_settings$reason <- ""
      dge_settings$normalization_api <- dge_res$norm_api
      dge_settings$dispersion <- dge_res$dispersion
      dge_settings$n_genes <- nrow(dge_y$counts)
      dge_settings$n_samples <- ncol(dge_y$counts)
      dge_settings$design_rank <- as.integer(di$design_rank)
      dge_settings$residual_df <- as.integer(di$residual_df)
      dge_settings$contrast_vector <- as.list(dge_contrast)
      if (nzchar(dge_res$norm_warning)) {
        dge_settings$notes <- paste0(dge_settings$notes, "; ", dge_res$norm_warning)
      }
      for (gs in gene_set_collections) {
        sets_raw <- modern_de_get_collection_sets(root, org, species, gs,
                                                  rownames(dge_y$counts))
        if (is.null(sets_raw) || !length(sets_raw$genes)) {
          warning("Collection not available for this organism: ", gs)
          for (m in intersect(c("camera", "fry", "roast"), features)) {
            record_collection_status(m, gs, "skipped (collection not available)",
                                     reason = "collection not available")
          }
          next
        }
        sets_info <- modern_de_filter_genesets(sets_raw, rownames(dge_y$counts), gs,
                                               as_indices = TRUE)
        src <- if (is.null(sets_raw$source)) "" else as.character(sets_raw$source)[1]
        ver <- modern_de_collection_version(root, org, sets_raw, gs)
        if (!sets_info$n_sets_kept) {
          reason <- sprintf("no sets of size %d-%d after mapping to tested universe",
                            sets_info$min_size, sets_info$max_size)
          for (m in intersect(c("camera", "fry", "roast"), features)) {
            record_collection_status(
              m, gs, paste0("skipped (", reason, ")"), n_sets = 0L, n_genes = 0L,
              source = src, source_version = ver,
              min_size = sets_info$min_size, max_size = sets_info$max_size,
              n_below_min = sets_info$n_below_min,
              n_above_max = sets_info$n_above_max,
              n_genes_missing = sets_info$n_genes_missing,
              reason = reason)
          }
          next
        }
        n_genes_used <- length(unique(unlist(sets_info$sets, use.names = FALSE)))
        for (m in intersect(c("camera", "fry", "roast"), features)) {
          log_msg("modern_de", sprintf("Running %s for collection %s ...", m, gs))
          t0 <- Sys.time()
          res <- tryCatch({
            if (identical(m, "camera")) {
              edgeR::camera.DGEList(
                y = dge_y, index = sets_info$sets, design = dge_design,
                contrast = dge_contrast, use.ranks = FALSE,
                allow.neg.cor = FALSE, inter.gene.cor = NA_real_, sort = FALSE)
            } else if (identical(m, "fry")) {
              set.seed(MODERN_DE_FRY_SEED)
              edgeR::fry.DGEList(
                y = dge_y, index = sets_info$sets, design = dge_design,
                contrast = dge_contrast, sort = "directional")
            } else {
              set.seed(MODERN_DE_ROAST_SEED)
              edgeR::roast.DGEList(
                y = dge_y, index = sets_info$sets, design = dge_design,
                contrast = dge_contrast, nrot = MODERN_DE_ROAST_NROT,
                set.statistic = "mean")
            }
          }, error = function(e) e)
          if (inherits(res, "error")) {
            msg <- sprintf("%s failed for collection %s: %s", m, gs,
                           conditionMessage(res))
            warning(msg, call. = FALSE)
            record_collection_status(
              m, gs, sprintf("skipped (%s failed: %s)", m, conditionMessage(res)),
              n_sets = sets_info$n_sets_kept, n_genes = 0L,
              source = src, source_version = ver,
              min_size = sets_info$min_size, max_size = sets_info$max_size,
              n_below_min = sets_info$n_below_min,
              n_above_max = sets_info$n_above_max,
              n_genes_missing = sets_info$n_genes_missing,
              reason = conditionMessage(res))
            if (identical(analysis_settings[[m]]$status, "pending")) {
              analysis_settings[[m]]$status <- sprintf("skipped (%s failed)", m)
              analysis_settings[[m]]$reason <- conditionMessage(res)
            }
            next
          }
          tab <- modern_de_build_correlation_table(
            method = m, res = res, sets_info = sets_info, sets_raw = sets_raw,
            effect_meta = effect_meta, collection = gs, source = src,
            source_version = ver,
            seed = if (identical(m, "fry")) MODERN_DE_FRY_SEED else
              if (identical(m, "roast")) MODERN_DE_ROAST_SEED else NA_integer_,
            nrot = if (identical(m, "roast")) MODERN_DE_ROAST_NROT else NA_integer_
          )
          fwrite(tab, out_file(sprintf("%s_%s.tsv", m,
                                       gsub("[^A-Za-z0-9]+", "_", gs))), sep = "\t")
          record_collection_status(
            m, gs, "ok", nrow(tab), n_genes_used,
            source = src, source_version = ver,
            min_size = sets_info$min_size, max_size = sets_info$max_size,
            n_below_min = sets_info$n_below_min,
            n_above_max = sets_info$n_above_max,
            n_genes_missing = sets_info$n_genes_missing)
          analysis_settings[[m]]$status <- "ok"
          analysis_settings[[m]]$reason <- ""
          log_msg("modern_de", sprintf(
            "%s %s done in %.1f sec (%d sets tested, %d padj<0.05)",
            m, gs, as.numeric(difftime(Sys.time(), t0, units = "secs")),
            nrow(tab), sum(tab$padj < 0.05, na.rm = TRUE)))
        }
      }
      for (m in intersect(c("camera", "fry", "roast"), features)) {
        if (identical(analysis_settings[[m]]$status, "pending")) {
          analysis_settings[[m]]$status <- "skipped (no collection results produced)"
          analysis_settings[[m]]$reason <- "no collection produced a result table"
        }
      }
    }
  }

  # ---- kegga / goana (ORA-like; not equivalent to GSEA/camera/fry) ------------
  if (any(c("kegga", "goana") %in% features) && !two_sample_mode) {
    suppressPackageStartupMessages({ library(limma); library(edgeR) })
    universe_genes <- rownames(counts_nz)
    if (is.null(universe_genes) || !length(universe_genes)) {
      reason <- "counts_nz has no tested gene universe"
      for (m in intersect(c("kegga", "goana"), features)) {
        record_collection_status(m, if (identical(m, "kegga")) "kegg" else "go",
                                 paste0("skipped (not applicable: ", reason, ")"),
                                 reason = reason)
        analysis_settings[[m]]$status <- paste0("skipped (not applicable: ", reason, ")")
        analysis_settings[[m]]$reason <- reason
      }
    } else {
      kegga_setup <- list(applicable = FALSE, reason = "")
      if (has_feature("kegga")) {
        kegg_mode <- if (is.list(org$kegg)) {
          tolower(trimws(as.character(if (is.null(org$kegg$mode)) "rest" else org$kegg$mode)[1]))
        } else "rest"
        coll <- if (identical(kegg_mode, "none")) NULL else {
          tryCatch(load_gene_set_collection(root, org, "kegg"),
                   error = function(e) NULL)
        }
        cache_ok <- FALSE
        if (!is.null(coll) && nrow(coll$term2gene) > 0L &&
            !is.null(ann) && is.data.frame(ann) && ("gene_id" %in% names(ann))) {
          gp <- data.frame(gene = as.character(coll$term2gene$gene_id),
                           pathway = as.character(coll$term2gene$term_id),
                           stringsAsFactors = FALSE)
          pn <- data.frame(pathway = as.character(coll$term2name$term_id),
                           name = as.character(coll$term2name$term_name),
                           stringsAsFactors = FALSE)
          if (any(gp$gene %in% universe_genes)) {
            cache_ok <- TRUE
            sp_arg <- if (is.list(org$kegg) && !is.null(org$kegg$code) &&
                          length(org$kegg$code) && nzchar(as.character(org$kegg$code)[1])) {
              as.character(org$kegg$code)[1]
            } else if (!is.null(org$code) && length(org$code)) {
              as.character(org$code)[1]
            } else "custom"
            kegga_setup <- list(
              applicable = TRUE, reason = "", mapping_source = "cached KEGG TERM2GENE collection",
              gene_pathway = gp, pathway_names = pn, species_kegg = sp_arg,
              gene_id_space = "count_gene_id",
              collection_source = coll$file,
              collection_version = modern_de_collection_version(
                root, org, list(kind = "cache"), "kegg"),
              fetched_utc = NA_character_
            )
          }
        }
        if (!cache_ok) {
          rest <- modern_de_kegga_rest_plan(org, ann, universe_genes)
          if (!isTRUE(rest$applicable)) {
            kegga_setup <- list(applicable = FALSE, reason = rest$reason,
                                species_kegg = rest$species_kegg)
          } else {
            code <- rest$species_kegg
            fetched <- tryCatch({
              gp_raw <- limma::getGeneKEGGLinks(code, convert = FALSE)
              pn_raw <- limma::getKEGGPathwayNames(code, remove.qualifier = TRUE)
              if (is.null(gp_raw) || !nrow(gp_raw) || ncol(gp_raw) < 2L) {
                stop("empty KEGG gene-pathway mapping")
              }
              if (is.null(pn_raw) || !nrow(pn_raw) || ncol(pn_raw) < 2L) {
                stop("empty KEGG pathway-name mapping")
              }
              gp <- data.frame(gene = as.character(gp_raw[[1]]),
                               pathway = as.character(gp_raw[[2]]),
                               stringsAsFactors = FALSE)
              pn <- data.frame(pathway = as.character(pn_raw[[1]]),
                               name = as.character(pn_raw[[2]]),
                               stringsAsFactors = FALSE)
              list(ok = TRUE, gp = gp, pn = pn)
            }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
            if (!isTRUE(fetched$ok)) {
              kegga_setup <- list(
                applicable = FALSE,
                reason = sprintf("KEGG REST mapping failed for species.KEGG=%s: %s",
                                 code, fetched$error),
                species_kegg = code, api_failed = TRUE)
            } else {
              kegga_setup <- list(
                applicable = TRUE, reason = "",
                mapping_source = "KEGG REST (limma::getGeneKEGGLinks/getKEGGPathwayNames)",
                gene_pathway = fetched$gp, pathway_names = fetched$pn,
                species_kegg = code, gene_id_space = "entrez_id",
                collection_source = "KEGG REST https://rest.kegg.jp",
                collection_version = sprintf(
                  "live REST accessed %s; limma %s",
                  format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                  modern_de_geneset_pkg_version("limma")),
                fetched_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                entrez_map = rest$entrez_map
              )
            }
          }
        }
        if (!isTRUE(kegga_setup$applicable)) {
          status_msg <- if (isTRUE(kegga_setup$api_failed)) {
            paste0("skipped (kegga API failed: ", kegga_setup$reason, ")")
          } else {
            paste0("skipped (not applicable: ", kegga_setup$reason, ")")
          }
          record_collection_status("kegga", "kegg", status_msg, reason = kegga_setup$reason)
          analysis_settings$kegga$status <- status_msg
          analysis_settings$kegga$reason <- kegga_setup$reason
          analysis_settings$kegga$species_kegg <- if (is.null(kegga_setup$species_kegg)) NA_character_ else kegga_setup$species_kegg
        } else {
          analysis_settings$kegga$species_kegg <- kegga_setup$species_kegg
          analysis_settings$kegga$mapping_source <- kegga_setup$mapping_source
          analysis_settings$kegga$collection_source <- kegga_setup$collection_source
          analysis_settings$kegga$collection_version <- kegga_setup$collection_version
        }
      }
      goana_setup <- list(applicable = FALSE, reason = "")
      if (has_feature("goana")) {
        gplan <- modern_de_goana_plan(org, ann, universe_genes)
        if (!isTRUE(gplan$applicable)) {
          status_msg <- paste0("skipped (not applicable: ", gplan$reason, ")")
          record_collection_status("goana", "go", status_msg, reason = gplan$reason)
          analysis_settings$goana$status <- status_msg
          analysis_settings$goana$reason <- gplan$reason
          if (!is.null(gplan$orgdb_package) && nzchar(gplan$orgdb_package)) {
            analysis_settings$goana$orgdb_package <- gplan$orgdb_package
          }
          if (!is.null(gplan$species) && nzchar(gplan$species)) {
            analysis_settings$goana$species <- gplan$species
          }
        } else {
          goana_setup <- list(applicable = TRUE, reason = "",
                              species = gplan$species,
                              orgdb_package = gplan$orgdb_package,
                              entrez_map = gplan$entrez_map)
          analysis_settings$goana$species <- gplan$species
          analysis_settings$goana$orgdb_package <- gplan$orgdb_package
        }
      }
      kegga_run <- isTRUE(kegga_setup$applicable) && has_feature("kegga")
      goana_run <- isTRUE(goana_setup$applicable) && has_feature("goana")
      if (kegga_run || goana_run) {
        de_stats <- modern_de_resolve_ora_de_stats(read_dir, de_state)
        if (!isTRUE(de_stats$ok)) {
          reason <- if (is.null(de_stats$reason)) "no suitable inferential DE table" else de_stats$reason
          for (m in c("kegga", "goana")) {
            if ((identical(m, "kegga") && kegga_run) ||
                (identical(m, "goana") && goana_run)) {
              record_collection_status(m, if (identical(m, "kegga")) "kegg" else "go",
                                       paste0("skipped (no inferential DE table: ", reason, ")"),
                                       reason = reason)
              analysis_settings[[m]]$status <- paste0("skipped (no inferential DE table: ", reason, ")")
              analysis_settings[[m]]$reason <- reason
            }
          }
        } else {
          for (m in c("kegga", "goana")) {
            if ((identical(m, "kegga") && kegga_run) ||
                (identical(m, "goana") && goana_run)) {
              analysis_settings[[m]]$de_method_used <- de_stats$method
              analysis_settings[[m]]$de_table_used <- de_stats$table
              analysis_settings[[m]]$de_statistic_column <- de_stats$statistic_column
              analysis_settings[[m]]$de_effect_column <- de_stats$effect_column
              if (!is.null(de_stats$tried) && length(de_stats$tried)) {
                analysis_settings[[m]]$de_selection_notes <- as.list(as.character(de_stats$tried))
              }
            }
          }
          df <- de_stats$data
          df <- df[as.character(df$gene_id) %in% universe_genes, , drop = FALSE]
          df <- df[!duplicated(df$gene_id), , drop = FALSE]
          padj_v <- suppressWarnings(as.numeric(df$padj))
          lfc_v <- suppressWarnings(as.numeric(df$logFC))
          sig <- is.finite(padj_v) & padj_v < MODERN_DE_ORA_FDR_THRESHOLD &
            is.finite(lfc_v)
          up_ids <- unique(as.character(df$gene_id[sig & lfc_v > 0]))
          down_ids <- unique(as.character(df$gene_id[sig & lfc_v < 0]))
          de_ids <- unique(c(up_ids, down_ids))
          n_zero_fc <- sum(sig & lfc_v == 0)
          if (!length(de_ids)) {
            reason <- sprintf(
              "no DE genes at FDR < %s in %s (%s; finite padj=%d of %d tested)",
              format(MODERN_DE_ORA_FDR_THRESHOLD), de_stats$table, de_stats$method,
              sum(is.finite(padj_v)), nrow(df))
            for (m in c("kegga", "goana")) {
              if ((identical(m, "kegga") && kegga_run) ||
                  (identical(m, "goana") && goana_run)) {
                record_collection_status(m, if (identical(m, "kegga")) "kegg" else "go",
                                         paste0("skipped (", reason, ")"),
                                         reason = reason)
                analysis_settings[[m]]$status <- paste0("skipped (", reason, ")")
                analysis_settings[[m]]$reason <- reason
                analysis_settings[[m]]$n_de_genes <- 0L
              }
            }
          } else {
            ann_sym_for <- function(ids, key_col = "entrez") {
              ids <- as.character(ids)
              if (is.null(ann) || !is.data.frame(ann) ||
                  !(key_col %in% names(ann))) return(ids)
              sym_col <- if ("symbol" %in% names(ann)) "symbol" else NULL
              if (is.null(sym_col)) return(ids)
              sy <- as.character(ann[[sym_col]][match(ids, as.character(ann[[key_col]]))])
              sy[is.na(sy) | !nzchar(sy)] <- ids[is.na(sy) | !nzchar(sy)]
              unname(sy)
            }
            if (kegga_run) {
              kp <- kegga_setup
              if (identical(kp$gene_id_space, "count_gene_id")) {
                universe_used <- intersect(unique(universe_genes),
                                           unique(as.character(kp$gene_pathway$gene)))
                de_used <- intersect(unique(de_ids),
                                     unique(as.character(kp$gene_pathway$gene)))
                up_used <- intersect(up_ids, unique(as.character(kp$gene_pathway$gene)))
                down_used <- intersect(down_ids, unique(as.character(kp$gene_pathway$gene)))
                symbol_map <- function(ids) ann_sym_for(ids, "gene_id")
              } else {
                emap_all <- modern_de_map_entrez(ann, unique(c(universe_genes, de_ids)))
                universe_map <- modern_de_map_entrez(ann, universe_genes)
                de_map <- modern_de_map_entrez(ann, de_ids)
                up_map <- modern_de_map_entrez(ann, up_ids)
                down_map <- modern_de_map_entrez(ann, down_ids)
                map_valid <- function(m, ids) {
                  v <- m$mapped[ids]
                  unique(as.character(v[!is.na(v) & nzchar(v)]))
                }
                universe_used <- intersect(map_valid(universe_map, universe_genes),
                                           unique(as.character(kp$gene_pathway$gene)))
                de_used <- intersect(map_valid(emap_all, de_ids),
                                     unique(as.character(kp$gene_pathway$gene)))
                up_used <- intersect(map_valid(up_map, up_ids),
                                     unique(as.character(kp$gene_pathway$gene)))
                down_used <- intersect(map_valid(down_map, down_ids),
                                       unique(as.character(kp$gene_pathway$gene)))
                symbol_map <- function(ids) ann_sym_for(ids, "entrez")
              }
              analysis_settings$kegga$n_entrez_or_ids_universe <- length(universe_used)
              analysis_settings$kegga$n_de_ids <- length(de_used)
              if (!length(universe_used) || !length(de_used)) {
                reason <- "mapped KEGG gene IDs do not overlap the tested universe or DE genes"
                status_msg <- paste0("skipped (not applicable: ", reason, ")")
                record_collection_status("kegga", "kegg", status_msg,
                                         reason = reason,
                                         source = kp$collection_source,
                                         source_version = kp$collection_version)
                analysis_settings$kegga$status <- status_msg
                analysis_settings$kegga$reason <- reason
              } else {
                log_msg("modern_de", sprintf("Running kegga (%s; %s) ...",
                                             kp$mapping_source, de_stats$table))
                kg <- tryCatch(
                  limma::kegga(
                    de = list(Up = up_used, Down = down_used, DE = de_used),
                    universe = universe_used,
                    gene.pathway = kp$gene_pathway,
                    pathway.names = kp$pathway_names,
                    species.KEGG = kp$species_kegg,
                    convert = FALSE, restrict.universe = TRUE),
                  error = function(e) e)
                if (inherits(kg, "error")) {
                  msg <- conditionMessage(kg)
                  warning(sprintf("kegga failed: %s", msg), call. = FALSE)
                  record_collection_status("kegga", "kegg",
                                           paste0("skipped (kegga failed: ", msg, ")"),
                                           n_sets = 0L, n_genes = length(universe_used),
                                           source = kp$collection_source,
                                           source_version = kp$collection_version,
                                           reason = msg)
                  analysis_settings$kegga$status <- paste0("skipped (kegga failed: ", msg, ")")
                  analysis_settings$kegga$reason <- msg
                } else if (is.null(kg) || !nrow(as.data.frame(kg))) {
                  reason <- "kegga returned no pathways overlapping the universe/DE genes"
                  record_collection_status("kegga", "kegg",
                                           paste0("skipped (not applicable: ", reason, ")"),
                                           n_sets = 0L, n_genes = length(universe_used),
                                           source = kp$collection_source,
                                           source_version = kp$collection_version,
                                           reason = reason)
                  analysis_settings$kegga$status <- paste0("skipped (not applicable: ", reason, ")")
                  analysis_settings$kegga$reason <- reason
                } else {
                  kg_df <- as.data.frame(kg, stringsAsFactors = FALSE)
                  tab <- modern_de_build_ora_table(
                    method = "kegga", res = kg_df,
                    id_col = if ("PathwayID" %in% names(kg_df)) "PathwayID" else NULL,
                    term_col = "Pathway", ontology_col = NULL,
                    gene_pathway_map = kp$gene_pathway, de_ids = de_used,
                    universe_ids = universe_used, symbol_map_method = symbol_map,
                    effect_meta = effect_meta, de_stats = de_stats,
                    fdr_threshold = MODERN_DE_ORA_FDR_THRESHOLD,
                    source = kp$collection_source,
                    source_version = kp$collection_version,
                    method_collection = "kegg")
                  contrast_tag <- gsub(
                    "[^A-Za-z0-9]+", "_",
                    if (nzchar(effect_meta$contrast)) effect_meta$contrast else model)
                  contrast_tag <- gsub("^_+|_+$", "", contrast_tag)
                  if (!nzchar(contrast_tag)) contrast_tag <- "contrast"
                  fwrite(tab, out_file(sprintf("kegga_%s.tsv", contrast_tag)), sep = "\t")
                  record_collection_status(
                    "kegga", "kegg", "ok", nrow(tab), length(universe_used),
                    source = kp$collection_source,
                    source_version = kp$collection_version)
                  analysis_settings$kegga$status <- "ok"
                  analysis_settings$kegga$reason <- ""
                  analysis_settings$kegga$n_terms <- nrow(tab)
                  log_msg("modern_de", sprintf(
                    "kegga done: %d terms tested (%d DE IDs; source: %s)",
                    nrow(tab), length(de_used), kp$mapping_source))
                }
              }
            }
            if (goana_run) {
              gp <- goana_setup
              universe_map <- modern_de_map_entrez(ann, universe_genes)
              de_map <- modern_de_map_entrez(ann, de_ids)
              up_map <- modern_de_map_entrez(ann, up_ids)
              down_map <- modern_de_map_entrez(ann, down_ids)
              map_valid <- function(m, ids) {
                v <- m$mapped[ids]
                unique(as.character(v[!is.na(v) & nzchar(v)]))
              }
              universe_used <- map_valid(universe_map, universe_genes)
              de_used <- map_valid(de_map, de_ids)
              up_used <- map_valid(up_map, up_ids)
              down_used <- map_valid(down_map, down_ids)
              analysis_settings$goana$n_entrez_universe <- length(universe_used)
              analysis_settings$goana$n_entrez_de <- length(de_used)
              if (!length(universe_used) || !length(de_used)) {
                reason <- "mapped Entrez IDs do not overlap the tested universe or DE genes"
                status_msg <- paste0("skipped (not applicable: ", reason, ")")
                record_collection_status("goana", "go", status_msg, reason = reason)
                analysis_settings$goana$status <- status_msg
                analysis_settings$goana$reason <- reason
              } else {
                log_msg("modern_de", sprintf(
                  "Running goana (species=%s, orgdb=%s; %s) ...",
                  gp$species, gp$orgdb_package, de_stats$table))
                go <- tryCatch(
                  limma::goana(
                    de = list(Up = up_used, Down = down_used, DE = de_used),
                    universe = universe_used, species = gp$species),
                  error = function(e) e)
                if (inherits(go, "error")) {
                  msg <- conditionMessage(go)
                  warning(sprintf("goana failed: %s", msg), call. = FALSE)
                  record_collection_status("goana", "go",
                                           paste0("skipped (goana failed: ", msg, ")"),
                                           n_sets = 0L, n_genes = length(universe_used),
                                           reason = msg)
                  analysis_settings$goana$status <- paste0("skipped (goana failed: ", msg, ")")
                  analysis_settings$goana$reason <- msg
                } else if (is.null(go) || !nrow(as.data.frame(go))) {
                  reason <- "goana returned no GO terms overlapping the universe/DE genes"
                  record_collection_status("goana", "go",
                                           paste0("skipped (not applicable: ", reason, ")"),
                                           n_sets = 0L, n_genes = length(universe_used),
                                           reason = reason)
                  analysis_settings$goana$status <- paste0("skipped (not applicable: ", reason, ")")
                  analysis_settings$goana$reason <- reason
                } else {
                  go_df <- as.data.frame(go, stringsAsFactors = FALSE)
                  go_gene_map <- NULL
                  tryCatch({
                    org_obj <- getExportedValue(gp$orgdb_package, gp$orgdb_package)
                    gm <- suppressMessages(AnnotationDbi::select(
                      org_obj, keys = de_used, keytype = "ENTREZID",
                      columns = "GOALL"))
                    if (is.data.frame(gm) && nrow(gm) &&
                        all(c("ENTREZID", "GOALL") %in% names(gm))) {
                      go_gene_map <- data.frame(
                        gene = as.character(gm$ENTREZID),
                        pathway = as.character(gm$GOALL),
                        stringsAsFactors = FALSE)
                      go_gene_map <- go_gene_map[
                        !is.na(go_gene_map$pathway) & nzchar(go_gene_map$pathway), ,
                        drop = FALSE]
                    }
                  }, error = function(e) NULL)
                  tab <- modern_de_build_ora_table(
                    method = "goana", res = go_df, id_col = NULL,
                    term_col = "Term", ontology_col = "Ont",
                    gene_pathway_map = go_gene_map, de_ids = de_used,
                    universe_ids = universe_used,
                    symbol_map_method = function(ids) ann_sym_for(ids, "entrez"),
                    effect_meta = effect_meta, de_stats = de_stats,
                    fdr_threshold = MODERN_DE_ORA_FDR_THRESHOLD,
                    source = sprintf("Bioconductor OrgDb %s + GO.db (limma::goana)",
                                     gp$orgdb_package),
                    source_version = sprintf("%s %s; GO.db %s",
                                             gp$orgdb_package,
                                             modern_de_geneset_pkg_version(gp$orgdb_package),
                                             modern_de_geneset_pkg_version("GO.db")),
                    method_collection = "go")
                  contrast_tag <- gsub(
                    "[^A-Za-z0-9]+", "_",
                    if (nzchar(effect_meta$contrast)) effect_meta$contrast else model)
                  contrast_tag <- gsub("^_+|_+$", "", contrast_tag)
                  if (!nzchar(contrast_tag)) contrast_tag <- "contrast"
                  fwrite(tab, out_file(sprintf("goana_%s.tsv", contrast_tag)), sep = "\t")
                  record_collection_status(
                    "goana", "go", "ok", nrow(tab), length(universe_used),
                    source = sprintf("Bioconductor OrgDb %s + GO.db",
                                     gp$orgdb_package),
                    source_version = sprintf("%s %s; GO.db %s",
                                             gp$orgdb_package,
                                             modern_de_geneset_pkg_version(gp$orgdb_package),
                                             modern_de_geneset_pkg_version("GO.db")))
                  analysis_settings$goana$status <- "ok"
                  analysis_settings$goana$reason <- ""
                  analysis_settings$goana$n_terms <- nrow(tab)
                  analysis_settings$goana$collection_source <- sprintf(
                    "Bioconductor OrgDb %s + GO.db (limma::goana)", gp$orgdb_package)
                  analysis_settings$goana$collection_version <- sprintf(
                    "%s %s; GO.db %s", gp$orgdb_package,
                    modern_de_geneset_pkg_version(gp$orgdb_package),
                    modern_de_geneset_pkg_version("GO.db"))
                  log_msg("modern_de", sprintf(
                    "goana done: %d terms tested (%d DE Entrez IDs; orgdb=%s)",
                    nrow(tab), length(de_used), gp$orgdb_package))
                }
              }
            }
          }
        }
      }
    }
  }

  collection_status_df <- if (length(collection_status_rows)) {
    do.call(rbind, collection_status_rows)
  } else {
    data.frame()
  }
  status <- if (length(produced)) {
    "ok"
  } else if (isTRUE(two_sample_mode) &&
             any(c(all_geneset_features) %in% features)) {
    "skipped (two-sample log2FC-only mode)"
  } else if (!any(all_geneset_features %in% features)) {
    "skipped (no gene-set features requested)"
  } else {
    "skipped (no gene-set results produced)"
  }

  for (m in c("camera", "fry", "roast", "kegga", "goana")) {
    if (identical(analysis_settings[[m]]$status, "pending")) {
      analysis_settings[[m]]$status <- "skipped (no results produced)"
      analysis_settings[[m]]$reason <- "feature requested but no result table was produced"
    }
  }
  package_versions <- list(
    limma = modern_de_geneset_pkg_version("limma"),
    edgeR = modern_de_geneset_pkg_version("edgeR"),
    fgsea = modern_de_geneset_pkg_version("fgsea"),
    GSVA = modern_de_geneset_pkg_version("GSVA"),
    msigdbr = modern_de_geneset_pkg_version("msigdbr"),
    GO.db = modern_de_geneset_pkg_version("GO.db"),
    AnnotationDbi = modern_de_geneset_pkg_version("AnnotationDbi"),
    KEGGREST = modern_de_geneset_pkg_version("KEGGREST")
  )
  geneset_settings <- list(
    set_size_filters = list(
      default_min_size = as.integer(MODERN_DE_GENESET_DEFAULT_MIN_SIZE),
      msigdb_or_go_min_size = as.integer(MODERN_DE_GENESET_MSIGDB_GO_MIN_SIZE),
      max_size = as.integer(MODERN_DE_GENESET_MAX_SIZE)
    ),
    fdr_threshold = as.numeric(MODERN_DE_ORA_FDR_THRESHOLD),
    de_table_selection_order = list("edger_ql", "deseq2", "limma_voom", "limma_trend"),
    effect = effect_meta,
    dge_list = dge_settings,
    camera = analysis_settings$camera,
    fry = analysis_settings$fry,
    roast = analysis_settings$roast,
    kegga = analysis_settings$kegga,
    goana = analysis_settings$goana,
    package_versions = package_versions
  )

  gs_state <- list(
    stage = "genesets",
    model = model,
    slug = slug,
    features = features,
    gene_set_collections = gene_set_collections,
    produced = unique(produced),
    collection_status_rows = collection_status_df,
    msigdb = msigdb_state,
    msigdb_species = msigdb_state$species,
    msigdbr_database_mode = msigdb_state$database_mode,
    geneset_settings = geneset_settings,
    status = status
  )
  modern_de_save_state(ctx$state_dir, "genesets", gs_state)
  collections_extra <- if (nrow(collection_status_df)) {
    split(collection_status_df, seq_len(nrow(collection_status_df)))
  } else {
    list()
  }
  modern_de_write_stage_manifest(
    out_dir, "genesets", model, slug,
    files = gs_state$produced,
    status = status,
    extra = list(
      features = as.list(features),
      gene_sets = as.list(gene_set_collections),
      collections = collections_extra,
      msigdb = msigdb_state,
      msigdb_species = msigdb_state$species,
      msigdbr_database_mode = msigdb_state$database_mode,
      geneset_settings = geneset_settings
    )
  )
  gs_state
}
