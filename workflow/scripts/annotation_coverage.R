# Annotation coverage and identifier-mapping quality report.
#
# Pure helper functions used by step_annotation_coverage.R and
# tests/test_annotation_coverage.R.  No network access and no Bioconductor
# dependencies are required: the report measures the cached annotation table
# (annotation.tsv), the cached TERM2GENE sets (sets/<collection>.tsv.gz),
# the annotation manifest (collection statuses/sources), the resolved
# organism profile (organism_profile.json) and an optional input gene universe
# (counts table / counts files / explicit TSV).
#
# Scientific rules:
#   * unavailable sources are never reported as zero: their status is explicit
#     and count/fraction columns stay NA;
#   * every fraction is written together with its denominator;
#   * partial mappings are reported explicitly (matched vs missing IDs);
#   * an empty collection (file present, 0 pairs) has an explicit status and
#     zero counts, with fractions defined only when the denominator is > 0.

COVERAGE_COLUMNS <- c(
  "source", "collection", "status", "status_reason",
  "annotation_universe_genes", "annotation_universe_covered_genes",
  "coverage_annotation_universe",
  "genes_in_collection_total", "genes_in_collection_matched_annotation",
  "genes_in_collection_missing_annotation", "collection_mapping_fraction",
  "input_universe_status", "input_universe_genes",
  "input_genes_matched_annotation", "input_genes_in_collection",
  "coverage_input_universe",
  "n_terms", "n_genes", "n_pairs", "valid_pairs", "duplicate_pairs",
  "invalid_pairs", "ambiguous_terms",
  "set_size_universe", "set_size_min", "set_size_median", "set_size_max",
  "size_filter_min", "size_filter_max",
  "n_sets_before_filter", "n_sets_in_size_range", "n_sets_below_min",
  "n_sets_above_max",
  "source_url", "resource_version"
)

IDENTIFIER_COLUMNS <- c(
  "scope", "identifier", "status", "total", "unique", "present", "missing",
  "duplicate", "ambiguous", "matched", "unmatched", "denominator",
  "fraction", "details"
)

VERSION_COLUMNS <- c(
  "resource", "kind", "version", "source", "status", "modified", "bytes"
)

cov_str <- function(x) {
  if (is.null(x) || !length(x)) return(NA_character_)
  x <- as.character(x)[1]
  if (is.na(x)) return(NA_character_)
  x <- trimws(x)
  if (!nzchar(x) || x %in% c("NA", "null", "NULL", "none", "None")) return(NA_character_)
  x
}

cov_or <- function(x, default) {
  v <- cov_str(x)
  if (is.na(v)) default else v
}

coverage_clean_ids <- function(x) {
  v <- trimws(as.character(x))
  v[is.na(v) | !nzchar(v) | v %in% c("NA", "NaN", "None")] <- NA_character_
  v
}

coverage_normalize_key <- function(x) {
  raw <- trimws(as.character(x))
  s <- toupper(gsub("[^A-Za-z0-9]", "", raw))
  s[is.na(x) | !nzchar(raw)] <- NA_character_
  s
}

coverage_fraction <- function(num, den) {
  if (is.null(num) || is.null(den) || length(num) != 1L || length(den) != 1L) {
    return(NA_real_)
  }
  if (is.na(num) || is.na(den) || !is.finite(num) || !is.finite(den) || den <= 0) {
    return(NA_real_)
  }
  as.numeric(num) / as.numeric(den)
}

coverage_examples <- function(x, max_n = 5L) {
  x <- as.character(x)
  x <- unique(x[!is.na(x) & nzchar(trimws(x))])
  if (!length(x)) return("")
  x <- head(x, max_n)
  paste(x, collapse = ", ")
}

bind_rows_fill <- function(rows, columns) {
  if (!length(rows)) {
    out <- as.data.frame(setNames(replicate(length(columns), character(), simplify = FALSE), columns),
                         stringsAsFactors = FALSE)
    return(out)
  }
  dt <- data.table::rbindlist(lapply(rows, function(r) data.table::as.data.table(r)), fill = TRUE)
  for (cn in columns) {
    if (!(cn %in% names(dt))) dt[, (cn) := NA]
  }
  as.data.frame(dt[, columns, with = FALSE])
}

sanitize_tsv_df <- function(df) {
  for (cn in names(df)) {
    if (is.character(df[[cn]])) {
      v <- gsub("[\t\r\n]+", " ", df[[cn]])
      df[[cn]] <- v
    }
  }
  df
}

# ---------------------------------------------------------------------------
# Identifier mapping quality
# ---------------------------------------------------------------------------

ambiguous_key_count <- function(values, ids) {
  keep <- !is.na(values) & nzchar(trimws(as.character(values))) &
    !is.na(ids) & nzchar(trimws(as.character(ids)))
  if (!any(keep)) return(0L)
  key <- coverage_normalize_key(values[keep])
  gid <- as.character(ids[keep])
  keep2 <- !is.na(key) & nzchar(key)
  if (!any(keep2)) return(0L)
  pairs <- unique(data.frame(key = key[keep2], id = gid[keep2], stringsAsFactors = FALSE))
  groups <- split(pairs$id, pairs$key)
  as.integer(sum(vapply(groups, function(z) length(unique(z)) > 1L, logical(1))))
}

ambiguous_key_examples <- function(values, ids, max_n = 5L) {
  keep <- !is.na(values) & nzchar(trimws(as.character(values))) &
    !is.na(ids) & nzchar(trimws(as.character(ids)))
  if (!any(keep)) return("")
  key <- coverage_normalize_key(values[keep])
  gid <- as.character(ids[keep])
  keep2 <- !is.na(key) & nzchar(key)
  if (!any(keep2)) return("")
  pairs <- unique(data.frame(key = key[keep2], id = gid[keep2], stringsAsFactors = FALSE))
  groups <- split(pairs$id, pairs$key)
  bad <- names(groups)[vapply(groups, function(z) length(unique(z)) > 1L, logical(1))]
  if (!length(bad)) return("")
  paste(vapply(head(bad, max_n), function(k) {
    sprintf("%s->{%s}", k, paste(head(sort(unique(pairs$id[pairs$key == k])), 4L), collapse = ","))
  }, character(1)), collapse = "; ")
}

# First non-missing value of `values` for each unique gene ID.
first_value_by_gene <- function(values, gene_ids, unique_ids) {
  vals <- coverage_clean_ids(values)
  gid <- coverage_clean_ids(gene_ids)
  if (length(vals) != length(gid)) vals <- rep(NA_character_, length(gid))
  has <- !is.na(gid) & !is.na(vals)
  if (!any(has)) return(rep(NA_character_, length(unique_ids)))
  g_has <- gid[has]
  v_has <- vals[has]
  first <- !duplicated(g_has)
  idx <- match(unique_ids, g_has[first])
  v_has[first][idx]
}

compute_annotation_identifier_metrics <- function(ann) {
  if (is.null(ann) || !nrow(ann)) {
    return(data.frame(
      scope = character(), identifier = character(), status = character(),
      total = integer(), unique = integer(), present = integer(),
      missing = integer(), duplicate = integer(), ambiguous = integer(),
      matched = integer(), unmatched = integer(), denominator = integer(),
      fraction = numeric(), details = character(), stringsAsFactors = FALSE
    ))
  }
  if (!("gene_id" %in% names(ann))) {
    stop("Annotation table has no gene_id column")
  }
  raw_total <- as.integer(nrow(ann))
  gid <- coverage_clean_ids(ann$gene_id)
  nonempty <- !is.na(gid)
  present_rows <- as.integer(sum(nonempty))
  unique_ids <- unique(gid[nonempty])
  n_unique <- as.integer(length(unique_ids))
  dup_rows <- as.integer(present_rows - n_unique)
  missing_rows <- as.integer(raw_total - present_rows)
  amb_gid <- if (n_unique) {
    key <- coverage_normalize_key(unique_ids)
    sum(table(key[!is.na(key)]) > 1L)
  } else 0L
  amb_gid <- as.integer(amb_gid)
  gid_ex <- ambiguous_key_examples(unique_ids, unique_ids)

  rows <- list()
  rows[[length(rows) + 1L]] <- list(
    scope = "annotation", identifier = "gene_id", status = "measured",
    total = raw_total, unique = n_unique, present = present_rows,
    missing = missing_rows, duplicate = dup_rows, ambiguous = amb_gid,
    matched = n_unique, unmatched = missing_rows, denominator = raw_total,
    fraction = coverage_fraction(present_rows, raw_total),
    details = paste0("rows in annotation.tsv; unique non-empty gene_id; ambiguous = normalized keys mapping >1 gene_id",
                     if (nzchar(gid_ex)) paste0("; examples: ", gid_ex) else "")
  )

  for (cn in c("symbol", "description", "biotype", "entrez")) {
    vals <- if (cn %in% names(ann)) as.character(ann[[cn]]) else rep(NA_character_, raw_total)
    v_unique <- first_value_by_gene(vals, ann$gene_id, unique_ids)
    present <- as.integer(sum(!is.na(v_unique)))
    missing <- as.integer(n_unique - present)
    unique_vals <- length(unique(v_unique[!is.na(v_unique)]))
    duplicate <- as.integer(present - unique_vals)
    is_identifier <- cn %in% c("symbol", "entrez", "gene_id")
    ambiguous <- if (is_identifier) ambiguous_key_count(v_unique, unique_ids) else 0L
    ex_amb <- if (is_identifier) ambiguous_key_examples(v_unique, unique_ids) else ""
    dup_ex <- if (duplicate > 0) coverage_examples(v_unique[duplicated(v_unique) | duplicated(v_unique, fromLast = TRUE)]) else ""
    det <- paste0("unique genes with non-empty ", cn)
    if (duplicate > 0 || nzchar(dup_ex)) det <- paste0(det, "; duplicated values: ", dup_ex)
    if (nzchar(ex_amb)) det <- paste0(det, "; ambiguous: ", ex_amb)
    rows[[length(rows) + 1L]] <- list(
      scope = "annotation", identifier = cn,
      status = if (present > 0) "measured" else "empty (all missing)",
      total = n_unique, unique = as.integer(unique_vals), present = present,
      missing = missing, duplicate = duplicate, ambiguous = as.integer(ambiguous),
      matched = present, unmatched = missing, denominator = n_unique,
      fraction = coverage_fraction(present, n_unique), details = det
    )
  }
  out <- bind_rows_fill(rows, IDENTIFIER_COLUMNS)
  for (cn in c("total", "unique", "present", "missing", "duplicate", "ambiguous",
               "matched", "unmatched", "denominator")) {
    out[[cn]] <- as.integer(out[[cn]])
  }
  out$fraction <- as.numeric(out$fraction)
  out
}

compute_input_universe_row <- function(input_ids, annotation_ids, input_status, input_source = NULL) {
  status_txt <- if (!is.null(input_status) && length(input_status) && !is.na(input_status) &&
                    nzchar(as.character(input_status)[1])) {
    as.character(input_status)[1]
  } else "not provided"
  available <- !is.null(input_ids) &&
    identical(substr(tolower(status_txt), 1, 2), "ok")
  if (!available) {
    return(list(
      scope = "input_universe", identifier = "gene_id", status = status_txt,
      total = NA_integer_, unique = NA_integer_, present = NA_integer_,
      missing = NA_integer_, duplicate = NA_integer_, ambiguous = NA_integer_,
      matched = NA_integer_, unmatched = NA_integer_, denominator = NA_integer_,
      fraction = NA_real_,
      details = paste0("input gene universe unavailable",
                       if (!is.null(input_source) && length(input_source)) paste0("; source: ", as.character(input_source)[1]) else "")
    ))
  }
  raw <- as.character(input_ids)
  total_raw <- as.integer(length(raw))
  clean <- coverage_clean_ids(raw)
  nonempty <- clean[!is.na(clean)]
  present <- as.integer(length(nonempty))
  uniq <- unique(nonempty)
  n_unique <- as.integer(length(uniq))
  duplicate <- as.integer(present - n_unique)
  empty_rows <- as.integer(total_raw - present)
  ann_ids <- unique(coverage_clean_ids(annotation_ids))
  ann_ids <- ann_ids[!is.na(ann_ids)]
  matched_exact <- sum(uniq %in% ann_ids)
  # normalized matching: how many input IDs match one or several annotation IDs
  keys_ann <- coverage_normalize_key(ann_ids)
  ok_ann <- !is.na(keys_ann)
  ann_by_key <- split(ann_ids[ok_ann], keys_ann[ok_ann])
  ann_key_n <- vapply(ann_by_key, function(z) length(unique(z)), integer(1))
  keys_in <- coverage_normalize_key(uniq)
  hit_n <- rep(0L, n_unique)
  has_key <- !is.na(keys_in) & keys_in %in% names(ann_key_n)
  if (any(has_key)) hit_n[has_key] <- as.integer(ann_key_n[keys_in[has_key]])
  matched_any <- as.integer(sum(hit_n > 0L))
  ambiguous <- as.integer(sum(hit_n > 1L))
  normalized_only <- as.integer(sum(hit_n > 0L & !(uniq %in% ann_ids)))
  unmatched <- as.integer(n_unique - matched_exact)
  details <- sprintf(paste0("input IDs from %s; empty rows: %d; exact matches: %d; ",
                            "normalized matches (including ambiguous): %d; normalized-only matches: %d; ",
                            "ambiguous normalized matches (>1 annotation gene_id): %d"),
                     if (!is.null(input_source) && length(input_source)) as.character(input_source)[1] else "configured source",
                     empty_rows, as.integer(matched_exact), matched_any, normalized_only, ambiguous)
  list(
    scope = "input_universe", identifier = "gene_id", status = "measured",
    total = total_raw, unique = n_unique, present = present,
    missing = unmatched, duplicate = duplicate, ambiguous = ambiguous,
    matched = as.integer(matched_exact), unmatched = unmatched,
    denominator = n_unique, fraction = coverage_fraction(matched_exact, n_unique),
    details = details
  )
}

# ---------------------------------------------------------------------------
# Set collection coverage
# ---------------------------------------------------------------------------

collection_source_label <- function(collection) {
  if (collection %in% c("go_bp", "go_cc", "go_mf", "go")) return("GO")
  switch(collection,
         kegg = "KEGG",
         interpro = "InterPro",
         plant_reactome = "Plant Reactome",
         mapman = "MapMan",
         wikipathways = "WikiPathways",
         collection)
}

collection_file_version <- function(path) {
  if (is.null(path) || !file.exists(path) || dir.exists(path)) return(NA_character_)
  info <- file.info(path)
  md5 <- tryCatch(unname(tools::md5sum(path)), error = function(e) NA_character_)
  bytes <- info$size
  mt <- format(info$mtime, "%Y-%m-%dT%H:%M:%S%z")
  if (!is.na(md5)) sprintf("md5=%s; bytes=%s; modified=%s", md5, format(bytes, scientific = FALSE), mt)
  else sprintf("bytes=%s; modified=%s", format(bytes, scientific = FALSE), mt)
}

read_set_collection_file <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    return(list(state = "missing", df = NULL, error = NULL, bytes = NA_real_))
  }
  info <- file.info(path)
  bytes <- as.numeric(info$size)
  if (is.na(bytes) || bytes == 0) {
    return(list(state = "empty", df = data.frame(), error = NULL, bytes = bytes))
  }
  df <- tryCatch(
    data.table::fread(path, sep = "\t", header = TRUE, data.table = FALSE,
                      showProgress = FALSE, colClasses = "character"),
    error = function(e) e
  )
  if (inherits(df, "error")) {
    return(list(state = "error", df = NULL, error = conditionMessage(df), bytes = bytes))
  }
  if (is.null(df) || !is.data.frame(df) || !nrow(df)) {
    return(list(state = "empty", df = if (is.data.frame(df)) df else data.frame(),
                error = NULL, bytes = bytes))
  }
  if (!all(c("term_id", "gene_id") %in% names(df))) {
    return(list(state = "error", df = NULL,
                error = "missing required columns term_id/gene_id", bytes = bytes))
  }
  list(state = "ok", df = df, error = NULL, bytes = bytes)
}

empty_coverage_row <- function(source, collection, status, status_reason,
                               ann_n, input_n, input_status, filter_min, filter_max,
                               set_universe = if (is.na(input_n)) "annotation_universe" else "input_universe",
                               source_url = NA_character_, resource_version = NA_character_) {
  list(
    source = source, collection = collection,
    status = status, status_reason = status_reason,
    annotation_universe_genes = as.integer(ann_n),
    annotation_universe_covered_genes = NA_integer_,
    coverage_annotation_universe = NA_real_,
    genes_in_collection_total = NA_integer_,
    genes_in_collection_matched_annotation = NA_integer_,
    genes_in_collection_missing_annotation = NA_integer_,
    collection_mapping_fraction = NA_real_,
    input_universe_status = input_status,
    input_universe_genes = if (is.na(input_n)) NA_integer_ else as.integer(input_n),
    input_genes_matched_annotation = NA_integer_,
    input_genes_in_collection = NA_integer_,
    coverage_input_universe = NA_real_,
    n_terms = NA_integer_, n_genes = NA_integer_, n_pairs = NA_integer_,
    valid_pairs = NA_integer_, duplicate_pairs = NA_integer_,
    invalid_pairs = NA_integer_, ambiguous_terms = NA_integer_,
    set_size_universe = set_universe,
    set_size_min = NA_real_, set_size_median = NA_real_, set_size_max = NA_real_,
    size_filter_min = as.integer(filter_min), size_filter_max = as.integer(filter_max),
    n_sets_before_filter = NA_integer_, n_sets_in_size_range = NA_integer_,
    n_sets_below_min = NA_integer_, n_sets_above_max = NA_integer_,
    source_url = source_url, resource_version = resource_version
  )
}

compute_collection_coverage <- function(collection, set_path, annotation_ids,
                                        input_ids = NULL, input_status = "not provided",
                                        input_universe_count = NA_integer_,
                                        manifest_entry = NULL,
                                        profile_gene_sets = character(),
                                        min_set_size = 15L, max_set_size = 500L) {
  ann_ids <- unique(coverage_clean_ids(annotation_ids))
  ann_ids <- ann_ids[!is.na(ann_ids)]
  ann_n <- as.integer(length(ann_ids))
  input_available <- identical(substr(tolower(as.character(input_status)[1]), 1, 2), "ok") &&
    !is.null(input_ids)
  input_ids_clean <- if (input_available) {
    z <- unique(coverage_clean_ids(input_ids)); z[!is.na(z)]
  } else character()
  input_n <- if (input_available) as.integer(input_universe_count) else NA_integer_
  if (input_available && (is.na(input_n) || input_n != length(input_ids_clean))) {
    input_n <- as.integer(length(input_ids_clean))
  }
  set_universe <- if (input_available) input_ids_clean else ann_ids
  set_universe_label <- if (input_available) "input_universe" else "annotation_universe"
  source <- collection_source_label(collection)

  entry_status <- NA_character_
  entry_source_url <- NA_character_
  if (!is.null(manifest_entry) && is.list(manifest_entry)) {
    entry_status <- cov_str(manifest_entry$status)
    entry_source_url <- cov_str(manifest_entry$source_url)
    if (is.na(entry_source_url)) {
      srcs <- cov_str(unlist(manifest_entry$sources, use.names = FALSE))
      if (!all(is.na(srcs))) entry_source_url <- paste(srcs[!is.na(srcs)], collapse = "; ")
    }
  }
  configured <- collection %in% as.character(profile_gene_sets)
  file_version <- collection_file_version(set_path)
  read <- read_set_collection_file(set_path)

  if (identical(read$state, "missing")) {
    reason <- NULL
    if (!is.na(entry_status)) {
      if (startsWith(tolower(entry_status), "ok")) {
        status <- "not available (manifest reports ok but set file is missing)"
        reason <- sprintf("manifest status: %s; expected file: %s", entry_status, set_path)
      } else {
        status <- entry_status
        reason <- sprintf("manifest status: %s; set file: %s", entry_status, set_path)
      }
    } else if (configured) {
      status <- "not available (configured in organism profile but no cached set file or manifest entry)"
      reason <- sprintf("profile gene_sets includes %s; expected file: %s", collection, set_path)
    } else {
      status <- "not available (not configured in organism profile gene_sets)"
      reason <- sprintf("collection %s is absent from profile gene_sets and no cached set file/manifest entry exists", collection)
    }
    return(empty_coverage_row(source, collection, status, reason,
                              ann_n, input_n, input_status, min_set_size, max_set_size,
                              set_universe = if (input_available) "input_universe" else "annotation_universe",
                              source_url = entry_source_url,
                              resource_version = file_version))
  }

  if (identical(read$state, "error")) {
    status <- sprintf("unavailable (cannot read set file: %s)", read$error)
    reason <- sprintf("failed to parse %s", set_path)
    return(empty_coverage_row(source, collection, status, reason,
                              ann_n, input_n, input_status, min_set_size, max_set_size,
                              set_universe = if (input_available) "input_universe" else "annotation_universe",
                              source_url = entry_source_url,
                              resource_version = file_version))
  }

  if (identical(read$state, "empty")) {
    # Present but empty collection: explicit status and real zero counts;
    # coverage is 0 only when the denominator is positive, otherwise NA.
    cov_ann <- if (ann_n > 0L) 0 else NA_real_
    cov_in <- if (input_available && !is.na(input_n) && input_n > 0L) 0 else NA_real_
    row <- empty_coverage_row(source, collection, "empty collection (0 pairs)",
                              sprintf("set file present but contains no annotation pairs: %s", set_path),
                              ann_n, input_n, input_status, min_set_size, max_set_size,
                              set_universe = set_universe_label,
                              source_url = entry_source_url,
                              resource_version = file_version)
    row$annotation_universe_covered_genes <- if (ann_n > 0L) 0L else NA_integer_
    row$coverage_annotation_universe <- cov_ann
    row$genes_in_collection_total <- 0L
    row$genes_in_collection_matched_annotation <- 0L
    row$genes_in_collection_missing_annotation <- 0L
    row$collection_mapping_fraction <- NA_real_
    row$input_genes_matched_annotation <- if (input_available) 0L else NA_integer_
    row$input_genes_in_collection <- if (input_available) 0L else NA_integer_
    row$coverage_input_universe <- cov_in
    row$n_terms <- 0L; row$n_genes <- 0L; row$n_pairs <- 0L
    row$valid_pairs <- 0L; row$duplicate_pairs <- 0L; row$invalid_pairs <- 0L
    row$ambiguous_terms <- 0L
    row$n_sets_before_filter <- 0L; row$n_sets_in_size_range <- 0L
    row$n_sets_below_min <- 0L; row$n_sets_above_max <- 0L
    return(row)
  }

  df <- read$df
  term <- trimws(as.character(df$term_id))
  gene <- trimws(as.character(df$gene_id))
  tname <- if ("term_name" %in% names(df)) trimws(as.character(df$term_name)) else rep(NA_character_, nrow(df))
  n_pairs <- as.integer(nrow(df))
  valid <- !is.na(term) & nzchar(term) & !is.na(gene) & nzchar(gene)
  valid_pairs_raw <- sum(valid)
  invalid_pairs <- as.integer(n_pairs - valid_pairs_raw)
  vdf <- unique(data.frame(term_id = term[valid], gene_id = gene[valid], stringsAsFactors = FALSE))
  valid_pairs <- as.integer(nrow(vdf))
  duplicate_pairs <- as.integer(valid_pairs_raw - valid_pairs)
  n_terms <- as.integer(length(unique(vdf$term_id)))
  n_genes <- as.integer(length(unique(vdf$gene_id)))

  if (valid_pairs == 0L) {
    cov_ann <- if (ann_n > 0L) 0 else NA_real_
    cov_in <- if (input_available && !is.na(input_n) && input_n > 0L) 0 else NA_real_
    row <- empty_coverage_row(
      source, collection, "empty collection (0 valid pairs)",
      sprintf("set file present but contains no valid term_id/gene_id pairs (invalid rows: %d): %s",
              invalid_pairs, set_path),
      ann_n, input_n, input_status, min_set_size, max_set_size,
      set_universe = set_universe_label,
      source_url = entry_source_url, resource_version = file_version)
    row$annotation_universe_covered_genes <- if (ann_n > 0L) 0L else NA_integer_
    row$coverage_annotation_universe <- cov_ann
    row$genes_in_collection_total <- 0L
    row$genes_in_collection_matched_annotation <- 0L
    row$genes_in_collection_missing_annotation <- 0L
    row$collection_mapping_fraction <- NA_real_
    row$input_genes_matched_annotation <- if (input_available) 0L else NA_integer_
    row$input_genes_in_collection <- if (input_available) 0L else NA_integer_
    row$coverage_input_universe <- cov_in
    row$n_terms <- 0L; row$n_genes <- 0L; row$n_pairs <- n_pairs
    row$valid_pairs <- 0L; row$duplicate_pairs <- 0L; row$invalid_pairs <- invalid_pairs
    row$ambiguous_terms <- 0L
    row$n_sets_before_filter <- 0L; row$n_sets_in_size_range <- 0L
    row$n_sets_below_min <- 0L; row$n_sets_above_max <- 0L
    return(row)
  }

  # ambiguous term mappings: same term_id mapped to >1 distinct non-empty term_name
  nk <- !is.na(term) & nzchar(term) & !is.na(tname) & nzchar(tname)
  ambiguous_terms <- 0L
  amb_term_ex <- ""
  if (any(nk)) {
    tp <- unique(data.frame(term_id = term[nk], name = tname[nk], stringsAsFactors = FALSE))
    gr <- split(tp$name, tp$term_id)
    bad <- names(gr)[vapply(gr, function(z) length(unique(z)) > 1L, logical(1))]
    ambiguous_terms <- as.integer(length(bad))
    if (length(bad)) {
      amb_term_ex <- paste(vapply(head(bad, 5L), function(k) {
        sprintf("%s->{%s}", k, paste(head(sort(unique(gr[[k]])), 4L), collapse = ","))
      }, character(1)), collapse = "; ")
    }
  }

  coll_genes <- unique(vdf$gene_id)
  coll_total <- as.integer(length(coll_genes))
  matched_ann <- as.integer(length(intersect(coll_genes, ann_ids)))
  missing_ann <- as.integer(coll_total - matched_ann)
  cov_ann <- coverage_fraction(matched_ann, ann_n)
  mapping_frac <- coverage_fraction(matched_ann, coll_total)

  sizes <- integer(0)
  if (nrow(vdf)) {
    by_term <- split(vdf$gene_id, vdf$term_id)
    eff_universe <- if (input_available) input_ids_clean else ann_ids
    sizes <- vapply(by_term, function(g) length(unique(intersect(g, eff_universe))), integer(1))
  }
  n_sets <- as.integer(length(sizes))
  if (n_sets > 0L) {
    s_min <- as.numeric(min(sizes)); s_med <- as.numeric(stats::median(sizes)); s_max <- as.numeric(max(sizes))
  } else {
    s_min <- NA_real_; s_med <- NA_real_; s_max <- NA_real_
  }
  n_below <- as.integer(sum(sizes < as.integer(min_set_size)))
  n_above <- as.integer(sum(sizes > as.integer(max_set_size)))
  n_in_range <- as.integer(sum(sizes >= as.integer(min_set_size) & sizes <= as.integer(max_set_size)))

  input_genes_matched_annotation <- NA_integer_
  input_genes_in_collection <- NA_integer_
  cov_input <- NA_real_
  if (input_available) {
    input_genes_matched_annotation <- as.integer(length(intersect(input_ids_clean, ann_ids)))
    input_genes_in_collection <- as.integer(length(intersect(input_ids_clean, coll_genes)))
    cov_input <- coverage_fraction(input_genes_in_collection, input_n)
  }

  note <- character()
  if (missing_ann > 0L) {
    note <- c(note, sprintf("partial mapping: %d of %d collection gene IDs are absent from annotation.tsv", missing_ann, coll_total))
  }
  if (duplicate_pairs > 0L) note <- c(note, sprintf("%d duplicate term-gene pairs collapsed", duplicate_pairs))
  if (invalid_pairs > 0L) note <- c(note, sprintf("%d rows with empty term_id/gene_id ignored", invalid_pairs))
  if (ambiguous_terms > 0L) {
    note <- c(note, sprintf("%d term_id mapped to multiple term_name values (%s)", ambiguous_terms, amb_term_ex))
  }
  status <- if (missing_ann > 0L) "ok (partial mapping)" else "ok"

  list(
    source = source, collection = collection,
    status = status,
    status_reason = paste(note, collapse = "; "),
    annotation_universe_genes = ann_n,
    annotation_universe_covered_genes = matched_ann,
    coverage_annotation_universe = cov_ann,
    genes_in_collection_total = coll_total,
    genes_in_collection_matched_annotation = matched_ann,
    genes_in_collection_missing_annotation = missing_ann,
    collection_mapping_fraction = mapping_frac,
    input_universe_status = input_status,
    input_universe_genes = if (input_available) input_n else NA_integer_,
    input_genes_matched_annotation = input_genes_matched_annotation,
    input_genes_in_collection = input_genes_in_collection,
    coverage_input_universe = cov_input,
    n_terms = n_terms, n_genes = n_genes, n_pairs = n_pairs,
    valid_pairs = valid_pairs, duplicate_pairs = duplicate_pairs,
    invalid_pairs = invalid_pairs, ambiguous_terms = ambiguous_terms,
    set_size_universe = set_universe_label,
    set_size_min = s_min, set_size_median = s_med, set_size_max = s_max,
    size_filter_min = as.integer(min_set_size), size_filter_max = as.integer(max_set_size),
    n_sets_before_filter = n_sets, n_sets_in_size_range = n_in_range,
    n_sets_below_min = n_below, n_sets_above_max = n_above,
    source_url = entry_source_url,
    resource_version = file_version
  )
}

# ---------------------------------------------------------------------------
# Resource versions / source metadata
# ---------------------------------------------------------------------------

file_version_fields <- function(path, compute_md5 = TRUE, large_md5_bytes = 50 * 1024^2) {
  if (is.null(path) || !file.exists(path) || dir.exists(path)) {
    return(list(version = NA_character_, modified = NA_character_, bytes = NA_real_))
  }
  info <- file.info(path)
  bytes <- as.numeric(info$size)
  modified <- format(info$mtime, "%Y-%m-%dT%H:%M:%S%z")
  version <- NA_character_
  if (isTRUE(compute_md5) && (is.na(bytes) || bytes <= large_md5_bytes)) {
    md5 <- tryCatch(unname(tools::md5sum(path)), error = function(e) NA_character_)
    if (!is.na(md5)) version <- md5
  }
  if (is.na(version)) {
    version <- sprintf("bytes=%s; modified=%s", format(bytes, scientific = FALSE), modified)
  }
  list(version = version, modified = modified, bytes = bytes)
}

as_profile_entries <- function(x) {
  if (is.null(x) || !length(x)) return(list())
  if (is.list(x) && !is.null(x$url)) return(list(x))
  if (is.list(x)) return(x)
  lapply(as.character(x), function(u) list(url = u))
}

collect_resource_versions <- function(root, org, manifest, cache_dir, raw_dir = NULL) {
  rows <- list()
  add_row <- function(resource, kind, version, source, status, modified = NA_character_, bytes = NA_real_) {
    rows[[length(rows) + 1L]] <<- list(
      resource = resource, kind = kind,
      version = if (is.null(version) || !length(version) || is.na(version)) NA_character_ else as.character(version)[1],
      source = if (is.null(source) || !length(source) || is.na(source)) NA_character_ else as.character(source)[1],
      status = status, modified = modified, bytes = bytes
    )
  }
  profile_json <- file.path(cache_dir, "organism_profile.json")
  pv <- file_version_fields(profile_json)
  add_row("organism_profile", "organism_profile",
          if (!is.na(pv$version)) pv$version else NA_character_,
          profile_json,
          if (file.exists(profile_json)) "ok (cached organism_profile.json)" else "not available (organism_profile.json not found)",
          pv$modified, pv$bytes)
  ann_path <- file.path(cache_dir, "annotation.tsv")
  av <- file_version_fields(ann_path)
  add_row("annotation.tsv", "annotation_table", av$version, ann_path,
          if (file.exists(ann_path)) "ok" else "not available (annotation.tsv not found)",
          av$modified, av$bytes)

  sets_dir <- file.path(cache_dir, "sets")
  if (dir.exists(sets_dir)) {
    set_files <- sort(list.files(sets_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE))
    for (sf in set_files) {
      fv <- file_version_fields(sf)
      add_row(paste0("sets/", basename(sf)), "gene_sets", fv$version, sf,
              "ok (cached set file)", fv$modified, fv$bytes)
    }
  }
  if (is.list(manifest) && is.list(manifest$id_mappings) && length(manifest$id_mappings)) {
    for (mid in names(manifest$id_mappings)) {
      ent <- manifest$id_mappings[[mid]]
      if (!is.list(ent)) next
      rel <- cov_str(ent$file)
      mp <- if (!is.na(rel)) file.path(cache_dir, rel) else NA_character_
      if (!is.na(mp) && file.exists(mp)) {
        fv <- file_version_fields(mp)
        add_row(paste0("id_mappings/", mid), "id_mapping",
                if (!is.null(ent$mapping_sha256)) ent$mapping_sha256 else if (!is.null(ent$file_sha256)) ent$file_sha256 else fv$version,
                if (!is.null(ent$source_file)) ent$source_file else mp,
                cov_str(ent$status), fv$modified, fv$bytes)
      } else {
        add_row(paste0("id_mappings/", mid), "id_mapping", NA_character_,
                if (!is.null(ent$source_file)) ent$source_file else mp,
                cov_str(ent$status))
      }
    }
  }

  if (is.null(raw_dir)) raw_dir <- file.path(cache_dir, "..", "_raw")
  if (dir.exists(raw_dir)) raw_dir <- normalizePath(raw_dir, winslash = "/", mustWork = TRUE)
  if (dir.exists(raw_dir)) {
    raw_files <- sort(list.files(raw_dir, recursive = TRUE, full.names = TRUE, all.files = FALSE))
    raw_files <- raw_files[!dir.exists(raw_files)]
    for (rf in raw_files) {
      rf_norm <- normalizePath(rf, winslash = "/", mustWork = FALSE)
      rel <- substring(rf_norm, nchar(raw_dir) + 2L)
      if (!nzchar(rel)) rel <- basename(rf_norm)
      fv <- file_version_fields(rf, compute_md5 = TRUE, large_md5_bytes = 50 * 1024^2)
      add_row(rel, "raw_download", fv$version, rf, "ok (cached raw file)", fv$modified, fv$bytes)
    }
  } else {
    add_row("_raw", "raw_download", NA_character_, raw_dir,
            "not available (raw download cache directory not found)", NA_character_, NA_real_)
  }

  # R package versions relevant for annotation/ontology mapping
  for (pkg in c("GO.db", "AnnotationDbi", "data.table")) {
    installed <- nzchar(system.file(package = pkg))
    if (installed) {
      ver <- tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
      add_row(pkg, "package", ver, paste0("R package ", pkg), "installed")
    } else {
      add_row(pkg, "package", NA_character_, paste0("R package ", pkg),
              "not available (package not installed)")
    }
  }

  org <- if (is.list(org)) org else list()
  ens <- org$ensembl
  if (is.list(ens)) {
    src <- cov_str(ens$source)
    url <- cov_str(ens$url); local <- cov_str(ens$local_path); dir <- cov_str(ens$dir)
    configured <- (!is.na(local)) || (!is.na(url)) ||
      (!is.na(src) && !(tolower(src) %in% c("none", "")))
    version <- paste(Filter(Negate(is.na), c(
      if (!is.na(src)) paste0("source=", src),
      if (!is.na(dir)) paste0("dir=", dir),
      if (!is.na(url)) paste0("url=", url),
      if (!is.na(local)) paste0("local_path=", local),
      if (!is.na(filename <- cov_str(ens$filename))) paste0("filename=", filename)
    )), collapse = "; ")
    add_row("ensembl_gtf", "source_config",
            if (nzchar(version)) version else NA_character_,
            if (!is.na(local)) local else if (!is.na(url)) url else if (!is.na(dir)) dir else NA_character_,
            if (configured) "configured" else "not available (no Ensembl/custom GTF configured)")
  } else {
    add_row("ensembl_gtf", "source_config", NA_character_, NA_character_,
            "not available (no Enssembl/custom GTF configured)")
  }

  tid <- cov_str(org$go_quickgo_taxid)
  add_row("go_quickgo", "source_config",
          if (!is.na(tid)) paste0("taxid:", tid) else NA_character_,
          if (!is.na(tid)) sprintf("https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=%s&format=gaf", tid) else NA_character_,
          if (!is.na(tid)) "configured" else "not available (go_quickgo_taxid not configured)")

  gaf_entries <- as_profile_entries(org$go_gaf)
  if (length(gaf_entries)) {
    for (ent in gaf_entries) {
      u <- cov_str(if (is.list(ent)) ent$url else ent)
      add_row("go_gaf", "source_config", if (!is.na(u)) paste0("url=", u) else NA_character_,
              u, if (!is.na(u)) "configured" else "not available (empty go_gaf URL)")
    }
  } else {
    add_row("go_gaf", "source_config", NA_character_, NA_character_,
            "not available (no go_gaf configured)")
  }

  for (nm in c("go_tsv", "ko_tsv")) {
    entries <- as_profile_entries(org[[nm]])
    if (!length(entries)) {
      add_row(nm, "source_config", NA_character_, NA_character_,
              sprintf("not available (no %s configured)", nm))
    } else {
      for (ent in entries) {
        u <- cov_str(if (is.list(ent)) ent$url else ent)
        add_row(nm, "source_config", if (!is.na(u)) paste0("url=", u) else NA_character_,
                u, if (!is.na(u)) "configured" else sprintf("not available (empty %s URL)", nm))
      }
    }
  }

  fs <- org$functional_source
  if (is.list(fs) && !is.na(cov_str(fs$type))) {
    add_row("functional_source", "source_config",
            paste0("type=", cov_str(fs$type)),
            paste(Filter(Negate(is.na), c(cov_str(fs$readable_csv), cov_str(fs$eggnog_tsv), cov_str(fs$mercator_tsv))), collapse = "; "),
            "configured")
  } else {
    add_row("functional_source", "source_config", NA_character_, NA_character_,
            "not available (no functional_source configured)")
  }

  kegg <- org$kegg
  if (is.list(kegg)) {
    kcode <- cov_str(kegg$code)
    kmode <- cov_str(kegg$mode)
    if (is.na(kmode)) kmode <- "rest"
    configured <- !(tolower(kmode) == "none") && (!is.na(kcode) || tolower(kmode) == "ko")
    add_row("kegg_source", "source_config",
            paste(Filter(Negate(is.na), c(paste0("mode=", kmode),
                                          if (!is.na(kcode)) paste0("code=", kcode))), collapse = "; "),
            if (!is.na(kcode)) sprintf("https://rest.kegg.jp/link/pathway/%s", kcode) else NA_character_,
            if (configured) "configured" else "not available (KEGG mode none/no code configured)")
  } else {
    add_row("kegg_source", "source_config", NA_character_, NA_character_,
            "not available (kegg block not configured)")
  }

  pr <- org$plant_reactome
  if (is.list(pr) && !is.na(cov_str(pr$species))) {
    u <- cov_str(pr$url)
    if (is.na(u)) u <- "https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome.txt"
    add_row("plant_reactome", "source_config",
            paste0("species=", cov_str(pr$species), "; url=", u), u, "configured")
  } else {
    add_row("plant_reactome", "source_config", NA_character_, NA_character_,
            "not available (not applicable/not configured for organism)")
  }

  pz <- org$plaza
  if (is.list(pz) && !is.na(cov_str(pz$species))) {
    base <- cov_str(pz$base_url)
    if (is.na(base)) base <- "https://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_05"
    add_row("plaza", "source_config", paste0("species=", cov_str(pz$species), "; base_url=", base), base, "configured")
  } else {
    add_row("plaza", "source_config", NA_character_, NA_character_,
            "not available (not configured for organism)")
  }

  wp <- cov_str(org$wikipathways)
  add_row("wikipathways", "source_config",
          if (!is.na(wp)) paste0("species=", wp) else NA_character_,
          if (!is.na(wp)) paste0("WikiPathways GMT for ", wp) else NA_character_,
          if (!is.na(wp)) "configured" else "not available (not configured for organism)")

  ann_tsv <- cov_str(org$annotation_tsv)
  add_row("annotation_tsv", "source_config",
          if (!is.na(ann_tsv)) ann_tsv else NA_character_, ann_tsv,
          if (!is.na(ann_tsv)) "configured" else "not available (no external annotation_tsv configured)")

  od <- org$orgdb
  if (is.list(od) && !is.na(cov_str(od$package))) {
    pkg <- cov_str(od$package)
    installed <- nzchar(system.file(package = pkg))
    ver <- if (installed) tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_) else NA_character_
    add_row(paste0("orgdb:", pkg), "source_config",
            if (!is.na(ver)) paste0("package_version=", ver, "; keytype=", cov_or(od$keytype, "ENSEMBL")) else NA_character_,
            paste0("R package ", pkg),
            if (installed) "configured (installed)" else "not available (configured package not installed)")
  } else {
    add_row("orgdb", "source_config", NA_character_, NA_character_,
            "not available (no OrgDb package configured)")
  }

  # Manifest collection statuses/sources (explicit versions for sources when present)
  if (is.list(manifest) && is.list(manifest$collections)) {
    for (coll in names(manifest$collections)) {
      ent <- manifest$collections[[coll]]
      if (!is.list(ent)) next
      st <- cov_or(ent$status, "unknown")
      src <- cov_str(ent$source_url)
      if (is.na(src)) {
        ss <- cov_str(unlist(ent$sources, use.names = FALSE))
        if (!all(is.na(ss))) src <- paste(ss[!is.na(ss)], collapse = "; ")
      }
      add_row(paste0("collection:", coll), "collection_manifest",
              st, src, st)
    }
  }

  out <- bind_rows_fill(rows, VERSION_COLUMNS)
  out$bytes <- as.numeric(out$bytes)
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------------
# Full coverage computation
# ---------------------------------------------------------------------------

compute_collection_specs <- function(profile_gene_sets, manifest, sets_dir) {
  base <- c("go_bp", "go_cc", "go_mf", "kegg", "interpro")
  gs <- as.character(profile_gene_sets)
  gs <- gs[!is.na(gs) & nzchar(gs)]
  mcols <- if (is.list(manifest) && is.list(manifest$collections)) names(manifest$collections) else character()
  # keep manifest aggregate "go" only when no per-aspect GO collections exist yet
  mcols_use <- mcols
  if ("go" %in% mcols_use && any(c("go_bp", "go_cc", "go_mf") %in% c(base, gs, mcols))) {
    mcols_use <- setdiff(mcols_use, "go")
  }
  discovered <- character()
  if (dir.exists(sets_dir)) {
    fs <- list.files(sets_dir, pattern = "\\.tsv\\.gz$")
    if (length(fs)) discovered <- sub("\\.tsv\\.gz$", "", fs)
  }
  unique(c(base, gs, mcols_use, discovered))
}

compute_annotation_coverage <- function(cache_dir, org = list(), manifest = NULL,
                                        root = NULL, raw_dir = NULL,
                                        input_ids = NULL, input_status = "not provided",
                                        input_source = NULL,
                                        min_set_size = 15L, max_set_size = 500L) {
  cache_dir <- normalizePath(cache_dir, winslash = "/", mustWork = TRUE)
  ann_path <- file.path(cache_dir, "annotation.tsv")
  if (!file.exists(ann_path)) stop("annotation.tsv not found in cache: ", cache_dir)
  ann <- tryCatch(
    as.data.frame(data.table::fread(ann_path, sep = "\t", header = TRUE, data.table = FALSE,
                                    showProgress = FALSE, colClasses = "character")),
    error = function(e) stop("Cannot read annotation.tsv: ", conditionMessage(e)))
  for (cn in c("gene_id", "symbol", "description", "biotype", "entrez")) {
    if (!(cn %in% names(ann))) ann[[cn]] <- NA_character_
  }
  if (is.null(manifest)) {
    mf <- file.path(cache_dir, "annotation.manifest.json")
    manifest <- if (file.exists(mf)) {
      tryCatch(jsonlite::fromJSON(mf, simplifyVector = FALSE),
               error = function(e) stop("Cannot parse annotation manifest ", mf, ": ", conditionMessage(e)))
    } else list()
  }
  if (!is.list(org) || !length(org)) {
    pj <- file.path(cache_dir, "organism_profile.json")
    if (file.exists(pj)) {
      org <- tryCatch(jsonlite::fromJSON(pj, simplifyVector = FALSE), error = function(e) list())
    }
  }
  profile_gene_sets <- as.character(unlist(org$gene_sets))
  profile_gene_sets <- profile_gene_sets[!is.na(profile_gene_sets) & nzchar(profile_gene_sets)]
  ann_ids <- unique(coverage_clean_ids(ann$gene_id))
  ann_ids <- ann_ids[!is.na(ann_ids)]
  ann_n <- as.integer(length(ann_ids))

  input_available <- identical(substr(tolower(as.character(input_status)[1]), 1, 2), "ok") &&
    !is.null(input_ids)
  input_unique_n <- if (input_available) {
    z <- unique(coverage_clean_ids(input_ids)); as.integer(sum(!is.na(z)))
  } else NA_integer_
  input_ids_clean <- if (input_available) {
    z <- unique(coverage_clean_ids(input_ids)); z[!is.na(z)]
  } else NULL

  # identifier mapping table
  id_rows <- list()
  id_ann <- compute_annotation_identifier_metrics(ann)
  id_rows[[length(id_rows) + 1L]] <- id_ann
  id_input <- compute_input_universe_row(input_ids, ann_ids, input_status, input_source)
  id_rows[[length(id_rows) + 1L]] <- as.data.frame(id_input, stringsAsFactors = FALSE)
  # per-collection gene-id mapping rows (unique collection genes vs annotation universe)
  specs <- compute_collection_specs(profile_gene_sets, manifest, file.path(cache_dir, "sets"))
  coll_rows <- list()
  for (coll in specs) {
    set_path <- file.path(cache_dir, "sets", paste0(coll, ".tsv.gz"))
    entry <- if (is.list(manifest) && is.list(manifest$collections)) manifest$collections[[coll]] else NULL
    # Do not duplicate identifier rows for unavailable files; note them with status only.
    read <- read_set_collection_file(set_path)
    if (identical(read$state, "ok") || identical(read$state, "empty")) {
      if (identical(read$state, "ok")) {
        df <- read$df
        gene <- trimws(as.character(df$gene_id))
        term <- trimws(as.character(df$term_id))
        ok <- !is.na(gene) & nzchar(gene) & !is.na(term) & nzchar(term)
        genes <- unique(gene[ok])
        if (length(genes)) {
          matched <- sum(genes %in% ann_ids)
          coll_rows[[length(coll_rows) + 1L]] <- list(
            scope = "collection", identifier = coll, status = if (matched < length(genes)) "ok (partial mapping)" else "ok",
            total = as.integer(length(genes)), unique = as.integer(length(unique(genes))),
            present = as.integer(length(genes)), missing = as.integer(length(genes) - matched),
            duplicate = NA_integer_, ambiguous = NA_integer_,
            matched = as.integer(matched), unmatched = as.integer(length(genes) - matched),
            denominator = as.integer(length(genes)),
            fraction = coverage_fraction(matched, length(genes)),
            details = sprintf("unique collection gene_ids matched exactly in annotation.tsv; source file: %s", set_path)
          )
        }
      } else {
        coll_rows[[length(coll_rows) + 1L]] <- list(
          scope = "collection", identifier = coll, status = "empty collection (0 pairs)",
          total = 0L, unique = 0L, present = 0L, missing = 0L,
          duplicate = 0L, ambiguous = 0L, matched = 0L, unmatched = 0L,
          denominator = 0L, fraction = NA_real_,
          details = sprintf("set file present but contains no annotation pairs: %s", set_path)
        )
      }
    } else {
      # explicit unavailable row with status, no zero counts
      entry_status <- if (!is.null(entry) && is.list(entry)) cov_str(entry$status) else NA_character_
      configured <- coll %in% as.character(profile_gene_sets)
      st <- if (identical(read$state, "error")) {
        sprintf("unavailable (cannot read set file: %s)", read$error)
      } else if (!is.na(entry_status)) {
        if (startsWith(tolower(entry_status), "ok")) {
          "not available (manifest reports ok but set file is missing)"
        } else {
          entry_status
        }
      } else if (configured) {
        "not available (configured in organism profile but no cached set file or manifest entry)"
      } else {
        "not available (not configured in organism profile gene_sets)"
      }
      coll_rows[[length(coll_rows) + 1L]] <- list(
        scope = "collection", identifier = coll, status = st,
        total = NA_integer_, unique = NA_integer_, present = NA_integer_,
        missing = NA_integer_, duplicate = NA_integer_, ambiguous = NA_integer_,
        matched = NA_integer_, unmatched = NA_integer_, denominator = NA_integer_,
        fraction = NA_real_, details = sprintf("set file unavailable: %s", set_path)
      )
    }
  }
  if (length(coll_rows)) id_rows[[length(id_rows) + 1L]] <- bind_rows_fill(coll_rows, IDENTIFIER_COLUMNS)
  identifiers <- bind_rows_fill(lapply(id_rows, function(d) as.list(d)), IDENTIFIER_COLUMNS)
  for (cn in c("total", "unique", "present", "missing", "duplicate", "ambiguous",
               "matched", "unmatched", "denominator")) {
    identifiers[[cn]] <- as.integer(identifiers[[cn]])
  }
  identifiers$fraction <- as.numeric(identifiers$fraction)

  # coverage per collection/source
  cov_rows <- list()
  for (coll in specs) {
    set_path <- file.path(cache_dir, "sets", paste0(coll, ".tsv.gz"))
    entry <- if (is.list(manifest) && is.list(manifest$collections)) manifest$collections[[coll]] else NULL
    cov_rows[[length(cov_rows) + 1L]] <- compute_collection_coverage(
      collection = coll, set_path = set_path, annotation_ids = ann_ids,
      input_ids = input_ids_clean, input_status = input_status,
      input_universe_count = input_unique_n,
      manifest_entry = entry, profile_gene_sets = profile_gene_sets,
      min_set_size = min_set_size, max_set_size = max_set_size
    )
  }
  coverage <- bind_rows_fill(cov_rows, COVERAGE_COLUMNS)
  for (cn in c("annotation_universe_genes", "annotation_universe_covered_genes",
               "genes_in_collection_total", "genes_in_collection_matched_annotation",
               "genes_in_collection_missing_annotation", "input_universe_genes",
               "input_genes_matched_annotation", "input_genes_in_collection",
               "n_terms", "n_genes", "n_pairs", "valid_pairs", "duplicate_pairs",
               "invalid_pairs", "ambiguous_terms", "size_filter_min", "size_filter_max",
               "n_sets_before_filter", "n_sets_in_size_range", "n_sets_below_min",
               "n_sets_above_max")) {
    if (cn %in% names(coverage)) coverage[[cn]] <- as.integer(coverage[[cn]])
  }
  for (cn in c("coverage_annotation_universe", "collection_mapping_fraction",
               "coverage_input_universe", "set_size_min", "set_size_median", "set_size_max")) {
    if (cn %in% names(coverage)) coverage[[cn]] <- as.numeric(coverage[[cn]])
  }

  versions <- collect_resource_versions(root = root, org = org, manifest = manifest,
                                        cache_dir = cache_dir, raw_dir = raw_dir)

  summary <- list(
    organism = if (!is.null(org$profile_key) && length(org$profile_key)) as.character(org$profile_key)[1] else
      cov_or(org$code, "unknown"),
    code = cov_or(org$code, "unknown"),
    name = cov_or(org$name, ""),
    kingdom = cov_or(org$kingdom, "unknown"),
    legacy = isTRUE(org$legacy),
    cache_dir = cache_dir,
    annotation_table = ann_path,
    annotation_manifest = if (is.list(manifest)) cov_str(manifest$created) else NA_character_,
    n_annotation_rows = as.integer(nrow(ann)),
    n_annotation_genes = ann_n,
    profile_gene_sets = profile_gene_sets,
    input_universe_status = as.character(input_status)[1],
    input_universe_source = if (!is.null(input_source) && length(input_source)) as.character(input_source)[1] else NA_character_,
    input_universe_genes = input_unique_n,
    min_set_size = as.integer(min_set_size),
    max_set_size = as.integer(max_set_size),
    generated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
  list(coverage = coverage, identifiers = identifiers, versions = versions, summary = summary)
}

# ---------------------------------------------------------------------------
# HTML rendering (standalone, inline CSS, no external assets)
# ---------------------------------------------------------------------------

html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "—"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

fmt_ratio_cell <- function(num, den) {
  if (is.na(den)) return(if (is.na(num)) "—" else as.character(num))
  if (is.na(num)) return(sprintf("— (n/a / %s)", format(den, scientific = FALSE, trim = TRUE)))
  if (den <= 0) return(sprintf("— (numerator %s / denominator 0)", num))
  sprintf("%.1f%% (%s / %s)", 100 * as.numeric(num) / as.numeric(den),
          format(num, scientific = FALSE, trim = TRUE),
          format(den, scientific = FALSE, trim = TRUE))
}

fmt_num_cell <- function(x) {
  ifelse(is.na(x), "—", format(x, scientific = FALSE, trim = TRUE, big.mark = ""))
}

fmt_set_sizes_cell <- function(mn, md, mx) {
  if (is.na(mn) && is.na(md) && is.na(mx)) return("—")
  paste(format(c(mn, md, mx), scientific = FALSE, trim = TRUE, digits = 4), collapse = " / ")
}

html_table <- function(df, caption = NULL, locale = "en") {
  if (is.null(df) || !nrow(df)) {
    return(paste0("<p><em>", html_escape(rtrans_t("ac.no_rows", locale = locale)), "</em></p>"))
  }
  th <- paste0("<th>", html_escape(names(df)), "</th>", collapse = "")
  body <- character(nrow(df))
  for (i in seq_len(nrow(df))) {
    cells <- vapply(df[i, , drop = FALSE], function(col) html_escape(col), character(1))
    body[i] <- paste0("<tr><td>", paste(cells, collapse = "</td><td>"), "</td></tr>")
  }
  cap <- if (!is.null(caption) && nzchar(caption)) paste0("<caption>", html_escape(caption), "</caption>") else ""
  paste0("<div class=\"table-wrap\"><table>", cap, "<thead><tr>", th, "</tr></thead><tbody>",
         paste(body, collapse = "\n"), "</tbody></table></div>")
}

render_annotation_coverage_html <- function(cov, ids, versions, summary, locale = "en") {
  locale <- rtrans_normalize_locale(locale)
  tr <- function(key) rtrans_t(key, locale = locale)
  sets_filter_fmt <- function(n_in, n_all, lo, hi, below, above) {
    sprintf(tr("ac.sets_after_filter_fmt"), n_in, n_all, lo, hi, below, above)
  }
  cov_disp <- data.frame(
    cov$source,
    cov$collection,
    cov$status,
    cov$status_reason,
    fmt_num_cell(cov$n_terms),
    fmt_num_cell(cov$genes_in_collection_total),
    mapply(fmt_ratio_cell, cov$annotation_universe_covered_genes, cov$annotation_universe_genes),
    mapply(fmt_ratio_cell, cov$genes_in_collection_matched_annotation, cov$genes_in_collection_total),
    mapply(fmt_ratio_cell, cov$input_genes_in_collection, cov$input_universe_genes),
    mapply(fmt_set_sizes_cell, cov$set_size_min, cov$set_size_median, cov$set_size_max),
    ifelse(is.na(cov$n_sets_before_filter), "—",
           mapply(sets_filter_fmt,
                  fmt_num_cell(cov$n_sets_in_size_range), fmt_num_cell(cov$n_sets_before_filter),
                  fmt_num_cell(cov$size_filter_min), fmt_num_cell(cov$size_filter_max),
                  fmt_num_cell(cov$n_sets_below_min), fmt_num_cell(cov$n_sets_above_max))),
    fmt_num_cell(cov$duplicate_pairs),
    fmt_num_cell(cov$ambiguous_terms),
    ifelse(is.na(cov$resource_version), "—", cov$resource_version),
    ifelse(is.na(cov$source_url), "—", cov$source_url),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  names(cov_disp) <- c(
    tr("ac.col.source"), tr("ac.col.collection"), tr("ac.col.status"), tr("ac.col.reason"),
    tr("ac.col.n_terms"), tr("ac.col.genes_in_collection"), tr("ac.col.annotation_coverage"),
    tr("ac.col.collection_mapping"), tr("ac.col.input_coverage"), tr("ac.col.set_sizes"),
    tr("ac.col.sets_after_filter"), tr("ac.col.duplicate_pairs"), tr("ac.col.ambiguous_terms"),
    tr("ac.col.version_source"), tr("ac.col.source_url")
  )
  id_disp <- data.frame(
    ids$scope,
    ids$identifier,
    ids$status,
    fmt_num_cell(ids$total),
    fmt_num_cell(ids$unique),
    fmt_num_cell(ids$present),
    fmt_num_cell(ids$missing),
    fmt_num_cell(ids$duplicate),
    fmt_num_cell(ids$ambiguous),
    fmt_num_cell(ids$matched),
    fmt_num_cell(ids$unmatched),
    mapply(fmt_ratio_cell, ids$matched, ids$denominator),
    ids$details,
    check.names = FALSE, stringsAsFactors = FALSE
  )
  names(id_disp) <- c(
    tr("ac.col.scope"), tr("ac.col.identifier"), tr("ac.col.status"), tr("ac.col.total"),
    tr("ac.col.unique"), tr("ac.col.present"), tr("ac.col.missing"), tr("ac.col.duplicates"),
    tr("ac.col.ambiguous"), tr("ac.col.matched"), tr("ac.col.unmatched"),
    tr("ac.col.matched_fraction"), tr("ac.col.details")
  )
  ver_disp <- data.frame(
    versions$resource,
    versions$kind,
    versions$version,
    versions$source,
    versions$status,
    versions$modified,
    fmt_num_cell(versions$bytes),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  names(ver_disp) <- c(
    tr("ac.col.resource"), tr("ac.col.kind"), tr("ac.col.version"), tr("ac.col.source"),
    tr("ac.col.status"), tr("ac.col.modified"), tr("ac.col.bytes")
  )

  unav <- cov[!is.na(cov$status) & !startsWith(cov$status, "ok"), c("source", "collection", "status", "status_reason"), drop = FALSE]
  unav_html <- if (nrow(unav)) {
    items <- paste0("<li><code>", html_escape(unav$source), " / ", html_escape(unav$collection),
                    "</code>: ", html_escape(unav$status),
                    ifelse(is.na(unav$status_reason) | !nzchar(unav$status_reason), "",
                           paste0(" — ", html_escape(unav$status_reason))), "</li>")
    paste0("<ul>", paste(items, collapse = "\n"), "</ul>")
  } else {
    paste0("<p>", html_escape(tr("ac.all_sources_ok")), "</p>")
  }

  org_name <- if (!is.na(summary$name) && nzchar(summary$name)) summary$name else summary$organism
  org_label <- sprintf("%s (%s%s%s)", org_name,
                       summary$organism,
                       if (!is.na(summary$code)) paste0(", code=", summary$code) else "",
                       if (!is.na(summary$kingdom)) paste0(", kingdom=", summary$kingdom) else "")
  input_label <- if (!is.null(summary$input_universe_genes) && !is.na(summary$input_universe_genes)) {
    sprintf(tr("ac.input_genes_fmt"), fmt_num_cell(summary$input_universe_genes),
            summary$input_universe_status,
            if (!is.na(summary$input_universe_source)) {
              paste0(tr("ac.input_source_suffix"), summary$input_universe_source)
            } else "")
  } else {
    sprintf(tr("ac.input_unavailable_fmt"), summary$input_universe_status)
  }
  css <- paste0(
    "body{font-family:-apple-system,Segoe UI,Roboto,Arial,sans-serif;margin:24px auto;max-width:1500px;",
    "line-height:1.45;color:#1f2328;padding:0 16px}",
    "h1,h2,h3{line-height:1.25}",
    ".table-wrap{overflow-x:auto;margin:0 0 1.2rem 0;border:1px solid #d0d7de;border-radius:6px}",
    "table{border-collapse:collapse;width:100%;font-size:12px}",
    "caption{caption-side:top;text-align:left;font-weight:600;padding:8px 10px;background:#f6f8fa;border-bottom:1px solid #d0d7de}",
    "th,td{border-bottom:1px solid #eaeef2;padding:6px 8px;vertical-align:top;text-align:left}",
    "th{background:#f6f8fa;position:sticky;top:0}",
    "code{background:#f6f8fa;padding:1px 4px;border-radius:4px}",
    ".meta{background:#f6f8fa;border:1px solid #d0d7de;border-radius:6px;padding:12px 16px;margin-bottom:16px}",
    ".warn{background:#fff8c5;border:1px solid #d4a72c;border-radius:6px;padding:10px 14px;margin:12px 0}",
    "ul{margin-top:4px}"
  )
  loc_meta <- rtrans_locale_metadata(locale)
  meta_items <- c(
    sprintf(tr("ac.meta.organism"), html_escape(org_label), html_escape(summary$cache_dir)),
    sprintf(tr("ac.meta.annotation"),
            fmt_num_cell(summary$n_annotation_rows), fmt_num_cell(summary$n_annotation_genes)),
    sprintf(tr("ac.meta.annotation_manifest"), html_escape(cov_or(summary$annotation_manifest, "—"))),
    sprintf(tr("ac.meta.input_universe"), html_escape(input_label)),
    sprintf(tr("ac.meta.size_filter"),
            fmt_num_cell(summary$min_set_size), fmt_num_cell(summary$max_set_size),
            html_escape(summary$generated)),
    sprintf("<li>%s: <code>%s</code> (%s %s)</li>",
            html_escape(rtrans_t("report.locale", locale = locale)),
            html_escape(locale), html_escape(loc_meta$locale_version),
            html_escape(loc_meta$locale_catalog))
  )
  paste0(
    "<!DOCTYPE html>\n<html lang=\"", html_escape(locale), "\">\n<head>\n<meta charset=\"utf-8\">\n",
    "<meta name=\"rtrans-locale\" content=\"", html_escape(locale), "\">\n",
    "<meta name=\"rtrans-locale-version\" content=\"", html_escape(loc_meta$locale_version), "\">\n",
    "<title>", html_escape(tr("ac.title")), "</title>\n",
    "<style>", css, "</style>\n</head>\n<body>\n",
    "<h1>", html_escape(tr("ac.h1")), "</h1>\n",
    "<div class=\"meta\"><ul>\n", paste(meta_items, collapse = "\n"), "\n</ul></div>\n",
    tr("ac.howto"), "\n",
    "<h2>", html_escape(tr("ac.h2.sources")), "</h2>\n", unav_html, "\n",
    "<h2>", html_escape(tr("ac.h2.coverage")), "</h2>\n",
    html_table(cov_disp, tr("ac.caption.coverage"), locale = locale),
    "\n<h2>", html_escape(tr("ac.h2.identifiers")), "</h2>\n",
    html_table(id_disp, tr("ac.caption.identifiers"), locale = locale),
    "\n<h2>", html_escape(tr("ac.h2.versions")), "</h2>\n",
    html_table(ver_disp, tr("ac.caption.versions"), locale = locale),
    "\n</body>\n</html>\n"
  )
}

write_annotation_coverage_outputs <- function(result, out_dir, root = NULL,
                                              extra_manifest = list(),
                                              locale = "en",
                                              redaction_ctx = NULL) {
  locale <- rtrans_normalize_locale(locale)
  loc_meta <- rtrans_locale_metadata(locale)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cov <- sanitize_tsv_df(result$coverage)
  ids <- sanitize_tsv_df(result$identifiers)
  ver <- sanitize_tsv_df(result$versions)
  tsv_cov <- file.path(out_dir, "annotation_coverage.tsv")
  tsv_ids <- file.path(out_dir, "identifier_mapping.tsv")
  tsv_ver <- file.path(out_dir, "resource_versions.tsv")
  html_path <- file.path(out_dir, "annotation_coverage.html")
  data.table::fwrite(cov, tsv_cov, sep = "\t", na = "NA", quote = FALSE)
  data.table::fwrite(ids, tsv_ids, sep = "\t", na = "NA", quote = FALSE)
  data.table::fwrite(ver, tsv_ver, sep = "\t", na = "NA", quote = FALSE)
  html <- render_annotation_coverage_html(cov, ids, ver, result$summary, locale = locale)
  if (exists("rtrans_redaction_html", mode = "function")) {
    html <- rtrans_redaction_html(redaction_ctx, html)
  }
  writeLines(html, html_path, useBytes = TRUE)
  produced <- c("annotation_coverage.tsv", "identifier_mapping.tsv",
                "resource_versions.tsv", "annotation_coverage.html")
  manifest_path <- file.path(out_dir, "annotation_coverage.manifest.json")
  if (exists("write_manifest", mode = "function")) {
    write_manifest(
      manifest_path, step = "annotation_coverage", files = produced,
      extra = c(list(
        organism = result$summary$organism,
        code = result$summary$code,
        name = result$summary$name,
        kingdom = result$summary$kingdom,
        legacy = result$summary$legacy,
        cache_dir = result$summary$cache_dir,
        annotation_manifest_created = result$summary$annotation_manifest,
        n_annotation_rows = result$summary$n_annotation_rows,
        n_annotation_genes = result$summary$n_annotation_genes,
        profile_gene_sets = as.list(result$summary$profile_gene_sets),
        input_universe_status = result$summary$input_universe_status,
        input_universe_source = result$summary$input_universe_source,
        input_universe_genes = result$summary$input_universe_genes,
        min_set_size = result$summary$min_set_size,
        max_set_size = result$summary$max_set_size,
        unavailable_sources = as.list(result$coverage$collection[
          !is.na(result$coverage$status) & !startsWith(result$coverage$status, "ok")
        ]),
        locale = loc_meta$locale,
        locale_version = loc_meta$locale_version,
        locale_catalog = loc_meta$locale_catalog,
        localization = loc_meta$localization,
        redaction = if (exists("rtrans_redaction_metadata", mode = "function")) {
          rtrans_redaction_metadata(redaction_ctx)
        } else NULL
      ), extra_manifest)
    )
  } else {
    sizes <- list()
    for (f in produced) {
      fp <- file.path(out_dir, f)
      if (file.exists(fp)) sizes[[f]] <- as.numeric(file.info(fp)$size)
    }
    payload <- c(list(
      step = "annotation_coverage",
      model = NULL,
      created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      files = as.list(produced), file_sizes = sizes,
      organism = result$summary$organism,
      code = result$summary$code,
      n_annotation_genes = result$summary$n_annotation_genes,
      input_universe_status = result$summary$input_universe_status,
      input_universe_genes = result$summary$input_universe_genes,
      locale = loc_meta$locale,
      locale_version = loc_meta$locale_version,
      locale_catalog = loc_meta$locale_catalog,
      localization = loc_meta$localization,
      redaction = if (exists("rtrans_redaction_metadata", mode = "function")) {
        rtrans_redaction_metadata(redaction_ctx)
      } else NULL
    ), extra_manifest)
    jsonlite::write_json(payload, manifest_path, auto_unbox = TRUE, pretty = TRUE,
                         null = "null", na = "null")
  }
  invisible(list(table = tsv_cov, identifiers = tsv_ids, versions = tsv_ver,
                 html = html_path, manifest = manifest_path))
}

# ---------------------------------------------------------------------------
# Input universe helpers (counts table / first sample counts / explicit TSV)
# ---------------------------------------------------------------------------

read_universe_ids_file <- function(path, column = NULL) {
  if (!file.exists(path)) stop("Input universe file not found: ", path)
  first <- readLines(path, n = 1L, warn = FALSE)
  if (!length(first) || !nzchar(trimws(first))) return(character())
  hdr <- tolower(trimws(strsplit(first, "\t", fixed = TRUE)[[1]]))
  has_header <- any(hdr %in% c("gene_id", "gene", "id", "symbol", "ensembl_gene_id"))
  df <- data.table::fread(path, sep = "\t", header = has_header, data.table = FALSE,
                          showProgress = FALSE, colClasses = "character", fill = TRUE)
  if (!ncol(df)) return(character())
  nms <- tolower(trimws(names(df)))
  if (!is.null(column) && length(column) && nzchar(as.character(column)[1])) {
    idx <- match(tolower(trimws(as.character(column)[1])), nms)
    if (is.na(idx)) stop("Column '", column[1], "' not found in input universe file: ", path)
  } else {
    idx <- match(TRUE, nms %in% c("gene_id", "gene", "ensembl_gene_id", "id", "symbol"))
    if (is.na(idx)) idx <- 1L
  }
  as.character(df[[idx]])
}

read_counts_table_gene_ids <- function(path) {
  if (!file.exists(path)) return(list(ids = NULL, error = paste0("counts.table not found: ", path)))
  df <- tryCatch(data.table::fread(path, sep = "\t", header = TRUE, data.table = FALSE,
                                   showProgress = FALSE, colClasses = "character"),
                 error = function(e) e)
  if (inherits(df, "error")) return(list(ids = NULL, error = conditionMessage(df)))
  nms <- tolower(trimws(names(df)))
  idx <- match(TRUE, nms %in% c("gene_id", "gene", "id", "ensembl_gene_id"))
  if (is.na(idx)) idx <- 1L
  list(ids = as.character(df[[idx]]), error = NULL)
}

read_counts_gene_ids <- function(path) {
  if (!file.exists(path)) return(list(ids = NULL, error = paste0("counts file not found: ", path)))
  df <- tryCatch(data.table::fread(path, sep = "\t", header = FALSE, select = 1L,
                                   data.table = FALSE, showProgress = FALSE, colClasses = "character"),
                 error = function(e) e)
  if (inherits(df, "error")) return(list(ids = NULL, error = conditionMessage(df)))
  if (!ncol(df)) return(list(ids = character(), error = NULL))
  ids <- trimws(as.character(df[[1]]))
  if (length(ids) && tolower(ids[1]) %in% c("gene_id", "gene", "id")) ids <- ids[-1]
  list(ids = ids, error = NULL)
}

resolve_root_path <- function(root, path) {
  if (is.null(path) || !length(path) || is.na(path) || !nzchar(as.character(path)[1])) return(NA_character_)
  p <- as.character(path)[1]
  if (grepl("^(/|[A-Za-z]:)", p)) p else file.path(root, p)
}

read_input_universe_from_config <- function(root, cfg) {
  if (is.null(cfg) || !is.list(cfg)) {
    return(list(ids = NULL, status = "not available (config.yaml not available)", source = NA_character_))
  }
  counts <- cfg$counts
  if (is.null(counts) || !is.list(counts)) {
    return(list(ids = NULL, status = "not available (counts block not configured)", source = NA_character_))
  }
  table_path <- cov_str(counts$table)
  if (!is.na(table_path) && nzchar(table_path)) {
    tp <- resolve_root_path(root, table_path)
    rr <- read_counts_table_gene_ids(tp)
    if (!is.null(rr$error)) {
      return(list(ids = NULL, status = paste0("not available (cannot read counts.table: ", rr$error, ")"), source = tp))
    }
    return(list(ids = rr$ids, status = "ok (counts.table)", source = tp))
  }
  samples_rel <- cov_str(cfg$samples)
  if (is.na(samples_rel)) {
    return(list(ids = NULL, status = "not available (samples not configured)", source = NA_character_))
  }
  samples_path <- resolve_root_path(root, samples_rel)
  if (!file.exists(samples_path)) {
    return(list(ids = NULL, status = paste0("not available (samples file not found: ", basename(samples_path), ")"), source = samples_path))
  }
  samples <- tryCatch(utils::read.delim(samples_path, check.names = FALSE, stringsAsFactors = FALSE),
                      error = function(e) e)
  if (inherits(samples, "error")) {
    return(list(ids = NULL, status = paste0("not available (cannot read samples: ", conditionMessage(samples), ")"), source = samples_path))
  }
  if (!("Sample names" %in% names(samples))) {
    return(list(ids = NULL, status = "not available (samples table has no 'Sample names' column)", source = samples_path))
  }
  sn <- trimws(as.character(samples[["Sample names"]]))
  sn <- sn[!is.na(sn) & nzchar(sn)]
  if (!length(sn)) {
    return(list(ids = NULL, status = "not available (samples table has no sample names)", source = samples_path))
  }
  first <- sn[1]
  counts_dir <- cov_or(counts$dir, "counts_data")
  counts_dir_abs <- resolve_root_path(root, counts_dir)
  suffix <- cov_or(counts$suffix, ".txt")
  sep <- ","
  if ("merge_samples_separator" %in% names(cfg)) {
    v <- cfg$merge_samples_separator
    if (is.null(v)) sep <- "" else {
      vv <- tolower(trimws(as.character(v)[1]))
      sep <- if (vv %in% c("", "null", "none", "na", "false")) "" else as.character(v)[1]
    }
  }
  direct <- file.path(counts_dir_abs, paste0(first, suffix))
  paths <- direct
  if (nzchar(sep) && grepl(sep, first, fixed = TRUE)) {
    if (!file.exists(direct)) {
      parts <- trimws(strsplit(first, sep, fixed = TRUE)[[1]])
      if (!length(parts) || any(!nzchar(parts))) paths <- direct
      else paths <- file.path(counts_dir_abs, paste0(parts, suffix))
    }
  }
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    return(list(ids = NULL,
                status = sprintf("not available (counts file(s) missing: %s)", paste(basename(missing), collapse = ", ")),
                source = paste(paths, collapse = "; ")))
  }
  lists <- lapply(paths, read_counts_gene_ids)
  errs <- vapply(lists, function(z) !is.null(z$error), logical(1))
  if (any(errs)) {
    return(list(ids = NULL,
                status = sprintf("not available (cannot read counts: %s)", lists[[which(errs)[1]]]$error),
                source = paste(paths, collapse = "; ")))
  }
  ids <- lists[[1]]$ids
  if (length(paths) > 1L) {
    same <- all(vapply(lists, function(z) setequal(trimws(as.character(z$ids)), trimws(as.character(ids))), logical(1)))
    if (!same) {
      return(list(ids = NULL,
                  status = "not available (merged sample parts have different gene ID sets)",
                  source = paste(paths, collapse = "; ")))
    }
  }
  list(ids = ids, status = "ok (counts universe from first sample)", source = paste(paths, collapse = "; "))
}
