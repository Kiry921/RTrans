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
    genes <- lapply(coll$terms, function(x) intersect(unique(x), universe_genes))
    names(genes) <- names(coll$terms)
    return(list(genes = genes, symbols = list(), names = coll$term_name,
                source = coll$file, kind = "cache"))
  }
  if (isTRUE(org$msigdb)) {
    raw <- modern_de_get_msigdb_sets(root, org, species, collection)
    if (is.null(raw) || !length(raw$genes)) return(NULL)
    return(list(genes = raw$genes, symbols = raw$symbols, names = NULL,
                source = "msigdbr", kind = "msigdb"))
  }
  NULL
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

  gene_set_features <- any(c("fgsea", "gsva", "ssgsea") %in% features)
  msigdb_needed <- isTRUE(org$msigdb) && gene_set_features && !isTRUE(two_sample_mode)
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
      } else if (!gene_set_features) {
        "skipped (no gene-set features requested)"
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
  if (gene_set_features && isTRUE(org$msigdb)) {
    pkgs <- c(pkgs, "msigdbr")
  }
  if (has_feature("fgsea")) pkgs <- c(pkgs, "fgsea")
  if (any(c("gsva", "ssgsea") %in% features)) pkgs <- c(pkgs, "GSVA")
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

  collection_status_rows <- list()
  record_collection_status <- function(analysis, collection, status, n_sets = 0L,
                                       n_genes = 0L, source = "") {
    collection_status_rows[[length(collection_status_rows) + 1L]] <<- data.frame(
      analysis = analysis, collection = collection, n_sets = as.integer(n_sets),
      n_genes = as.integer(n_genes), status = status, source = source,
      stringsAsFactors = FALSE)
  }

  if (isTRUE(two_sample_mode)) {
    if (has_feature("fgsea")) record_collection_status("fgsea", "all", "skipped (two-sample log2FC-only mode)")
    if (any(c("gsva", "ssgsea") %in% features)) record_collection_status("gsva", "all", "skipped (two-sample log2FC-only mode)")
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

  collection_status_df <- if (length(collection_status_rows)) {
    do.call(rbind, collection_status_rows)
  } else {
    data.frame()
  }
  status <- if (length(produced)) {
    "ok"
  } else if (isTRUE(two_sample_mode) && any(c("fgsea", "gsva", "ssgsea") %in% features)) {
    "skipped (two-sample log2FC-only mode)"
  } else if (!any(c("fgsea", "gsva", "ssgsea") %in% features)) {
    "skipped (no gene-set features requested)"
  } else {
    "skipped (no gene-set results produced)"
  }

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
      msigdbr_database_mode = msigdb_state$database_mode
    )
  )
  gs_state
}
