# Validated raw-count loading helpers shared by modern_de and WGCNA.
#
# Rules:
#   * gene IDs must be non-empty, unique and non-missing;
#   * sample IDs must be non-empty and unique (including CPMs.tsv columns);
#   * count values must be numeric, finite and non-negative (no NA/NaN/Inf);
#   * per-sample files must have identical gene sets (no silent gene loss);
#   * missing values are never replaced by zero;
#   * fractional counts are rejected by default (policy "reject"); an explicit
#     counts.fractional_policy: round rounds them and records the affected
#     values/count in the step manifest and log;
#   * a direct count file `<sample><suffix>` takes precedence over merged
#     parts split by merge_sep (same rule in Snakemake counts_inputs).

# Incremented whenever parsing/validation semantics in count_io.R change in a
# way that can alter validated matrix values or validation reports.  The shared
# counts cache (count_cache.R) keys entries by this version and by content
# hashes of count_io.R/count_cache.R.
COUNT_IO_READER_VERSION <- "1"
COUNT_IO_MERGE_PRECEDENCE <- "direct_file_over_merged_parts"

validate_gene_ids <- function(ids, source) {
  ids <- as.character(ids)
  if (!length(ids)) stop("No genes found in counts source: ", source)
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) {
    stop("Counts source ", source, " contains empty or NA gene IDs")
  }
  ids <- trimws(ids)
  dups <- unique(ids[duplicated(ids)])
  if (length(dups)) {
    stop("Duplicate gene IDs in ", source, ": ", paste(head(dups, 5), collapse = ", "),
         if (length(dups) > 5) sprintf(" ... (%d duplicated IDs total)", length(dups)) else "")
  }
  ids
}

validate_count_vector <- function(raw, source, gene_ids) {
  if (inherits(raw, "integer64")) raw <- as.numeric(raw)
  if (!is.numeric(raw)) {
    num <- suppressWarnings(as.numeric(raw))
    bad <- which(is.na(num) | !is.finite(num))
    if (length(bad)) {
      stop("Non-numeric count value(s) in ", source, " at row(s) ",
           paste(head(bad, 5), collapse = ", "), " (e.g. '",
           as.character(raw[bad[1]]), "' for gene ", gene_ids[bad[1]], ")")
    }
    raw <- num
  }
  bad_na <- is.na(raw) | is.nan(raw)
  if (any(bad_na)) {
    stop("NA/NaN count value(s) in ", source, " at row(s) ",
         paste(head(which(bad_na), 5), collapse = ", "), " (e.g. gene ",
         gene_ids[which(bad_na)[1]], "); missing values are not allowed in counts")
  }
  bad_inf <- !is.finite(raw)
  if (any(bad_inf)) {
    stop("Non-finite count value(s) in ", source, " at row(s) ",
         paste(head(which(bad_inf), 5), collapse = ", "))
  }
  neg <- raw < 0
  if (any(neg)) {
    stop("Negative count value(s) in ", source, " at row(s) ",
         paste(head(which(neg), 5), collapse = ", "), " (e.g. gene ",
         gene_ids[which(neg)[1]], ", value ", raw[which(neg)[1]], ")")
  }
  raw
}

normalize_merge_separator <- function(merge_sep, default = ",") {
  if (is.null(merge_sep) || !length(merge_sep)) return(default)
  if (length(merge_sep) > 1L) merge_sep <- merge_sep[1]
  if (is.na(merge_sep)) return("")
  s <- as.character(merge_sep)
  key <- tolower(trimws(s))
  if (key %in% c("", "null", "none", "na", "false")) return("")
  s
}

normalize_fractional_policy <- function(policy) {
  if (is.null(policy) || !length(policy)) policy <- "reject"
  if (length(policy) > 1L) policy <- policy[1]
  if (is.na(policy)) policy <- "reject"
  p <- tolower(trimws(as.character(policy)))
  if (p %in% c("", "null", "none", "na")) p <- "reject"
  if (!(p %in% c("reject", "round"))) {
    stop("Unknown fractional counts policy '", policy,
         "'; expected 'reject' (default) or 'round'")
  }
  p
}

# Apply the configured fractional-count policy.  "reject" stops with the
# number and examples of affected values; "round" rounds explicitly and returns
# the affected-value report (stored in the manifest and logged by the caller).
apply_fractional_policy <- function(mat, policy = "reject", context = "modern_de") {
  policy <- normalize_fractional_policy(policy)
  non_int <- abs(mat - round(mat)) > 1e-8
  n_affected <- as.integer(sum(non_int))
  info <- list(
    policy = policy,
    n_values = as.integer(length(mat)),
    n_affected = n_affected,
    action = if (policy == "reject") "rejected" else "rounded",
    examples = list()
  )
  if (n_affected == 0L) {
    info$action <- "none"
    return(list(matrix = mat, info = info))
  }
  idx <- which(non_int, arr.ind = TRUE)
  lim <- min(nrow(idx), 10L)
  info$examples <- lapply(seq_len(lim), function(k) {
    r <- idx[k, 1L]; c <- idx[k, 2L]
    list(gene_id = rownames(mat)[r], sample = colnames(mat)[c],
         value = as.numeric(mat[r, c]), rounded = as.numeric(round(mat[r, c])))
  })
  ex_txt <- paste(vapply(info$examples, function(e) {
    sprintf("%s/%s=%s", e$gene_id, e$sample, format(e$value, digits = 12))
  }, character(1)), collapse = ", ")
  if (policy == "reject") {
    stop(sprintf(paste0(
      "Non-integer (fractional) count values in %s: %d of %d values; ",
      "policy='reject' (default). Refusing to round silently; affected values: %s%s. ",
      "Provide integer raw counts or set counts.fractional_policy: round explicitly ",
      "(the number/examples of rounded values will be recorded in the manifest)."),
      context, n_affected, length(mat), ex_txt,
      if (n_affected > lim) sprintf(" ... (%d total)", n_affected) else ""))
  }
  warning(sprintf(paste0(
    "Fractional count values rounded to nearest integer in %s: %d of %d values ",
    "(policy='round'; affected values recorded in manifest counts_validation). ",
    "First affected: %s"), context, n_affected, length(mat), ex_txt))
  list(matrix = round(mat), info = info)
}

combine_count_columns <- function(cols, samples_keep, context = "modern_de") {
  ref_ids <- names(cols[[1]])
  ref_sample <- samples_keep[1]
  same_sets <- vapply(seq_along(cols), function(i) {
    ids <- names(cols[[i]])
    length(ids) == length(ref_ids) && !anyNA(match(ids, ref_ids)) && !anyNA(match(ref_ids, ids))
  }, logical(1))
  if (!all(same_sets)) {
    details <- vapply(which(!same_sets), function(i) {
      ids <- names(cols[[i]])
      missing <- setdiff(ref_ids, ids); extra <- setdiff(ids, ref_ids)
      sprintf("%s: %d missing%s, %d extra%s", samples_keep[i], length(missing),
              if (length(missing)) paste0(" (e.g. ", paste(head(missing, 3), collapse = ", "), ")") else "",
              length(extra),
              if (length(extra)) paste0(" (e.g. ", paste(head(extra, 3), collapse = ", "), ")") else "")
    }, character(1))
    stop("Count files have different gene sets (reference: ", ref_sample, ", ", length(ref_ids),
         " genes): ", paste(details, collapse = "; "),
         ". Align annotation/count files before running ", context,
         "; genes are never dropped or zero-filled silently.")
  }
  cols <- lapply(cols, function(v) v[ref_ids])
  out <- do.call(cbind, cols)
  rownames(out) <- ref_ids
  colnames(out) <- samples_keep
  out
}

read_count_table_validated <- function(tab_path, samples_keep) {
  if (!file.exists(tab_path)) stop("Counts table not found: ", tab_path)
  raw <- data.table::fread(tab_path, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  if (ncol(raw) < 2L) stop("Counts table must contain a gene_id column and sample columns: ", tab_path)
  gene_ids <- validate_gene_ids(raw[[1]], tab_path)
  sample_cols <- colnames(raw)[-1]
  if (anyDuplicated(sample_cols)) {
    stop("Duplicate sample columns in counts table ", tab_path, ": ",
         paste(unique(sample_cols[duplicated(sample_cols)]), collapse = ", "))
  }
  miss_cols <- setdiff(samples_keep, sample_cols)
  if (length(miss_cols)) stop("Samples not found in counts table: ", paste(miss_cols, collapse = ", "))
  out <- matrix(NA_real_, nrow = length(gene_ids), ncol = length(samples_keep),
                dimnames = list(gene_ids, samples_keep))
  for (s in samples_keep) {
    out[, s] <- validate_count_vector(raw[[s]], paste0(tab_path, " [", s, "]"), gene_ids)
  }
  storage.mode(out) <- "numeric"
  if (any(!is.finite(out))) stop("Counts matrix contains non-finite values after validation")
  out
}

# Resolve which count file(s) are actually used for every requested sample,
# mirroring read_per_sample_counts_validated() precedence exactly.  This is
# shared with the validated-counts cache (count_cache.R) so the cache key is
# computed over the same direct files / merged parts that a direct read uses.
resolve_per_sample_sources <- function(counts_abs, samples_keep, suffix,
                                       merge_sep = ",") {
  merge_sep <- normalize_merge_separator(merge_sep)
  lapply(samples_keep, function(sample) {
    sample <- as.character(sample)
    direct <- file.path(counts_abs, paste0(sample, suffix))
    # Precedence: an existing direct file always wins over merged parts.
    if (file.exists(direct)) {
      return(list(sample = sample, kind = "direct", parts = sample, files = direct))
    }
    if (!nzchar(merge_sep) || !grepl(merge_sep, sample, fixed = TRUE)) {
      return(list(sample = sample, kind = "direct", parts = sample, files = direct))
    }
    parts <- trimws(strsplit(sample, merge_sep, fixed = TRUE)[[1]])
    if (!length(parts) || any(!nzchar(parts))) {
      stop("Sample '", sample, "' contains an empty component after splitting by separator '",
           merge_sep, "'")
    }
    if (anyDuplicated(parts)) {
      stop("Sample '", sample, "' repeats component(s) after splitting by separator '",
           merge_sep, "': ", paste(unique(parts[duplicated(parts)]), collapse = ", "))
    }
    files <- file.path(counts_abs, paste0(parts, suffix))
    missing_files <- files[!file.exists(files)]
    if (length(missing_files)) {
      stop("Count file(s) not found for merged sample '", sample, "': ",
           paste(missing_files, collapse = ", "),
           if (!file.exists(direct)) paste0(" (direct file '", direct, "' is also absent)") else "")
    }
    list(sample = sample, kind = "merged", parts = parts, files = files)
  })
}

read_per_sample_counts_validated <- function(counts_abs, samples_keep, suffix,
                                             merge_sep = ",", context = "modern_de") {
  read_one_file <- function(f) {
    if (!file.exists(f)) stop("Counts file not found: ", f)
    d <- data.table::fread(f, header = FALSE, data.table = FALSE, showProgress = FALSE)
    if (ncol(d) < 2L) stop("Counts file must have at least 2 columns (gene_id, count): ", f)
    ids <- validate_gene_ids(d[[1]], f)
    v <- validate_count_vector(d[[2]], f, ids)
    names(v) <- ids
    v
  }
  sources <- resolve_per_sample_sources(counts_abs, samples_keep, suffix, merge_sep = merge_sep)
  read_one_sample <- function(src) {
    if (identical(src$kind, "direct")) {
      return(read_one_file(src$files))
    }
    sample <- src$sample
    files <- src$files
    vecs <- lapply(files, read_one_file)
    ref_ids <- names(vecs[[1]])
    for (i in seq_along(vecs)[-1]) {
      ids <- names(vecs[[i]])
      if (length(ids) != length(ref_ids) || anyNA(match(ids, ref_ids)) || anyNA(match(ref_ids, ids))) {
        stop("Count files merged into sample '", sample, "' have different gene sets: ", files[1], " vs ", files[i])
      }
    }
    v <- Reduce(`+`, lapply(vecs, function(x) x[ref_ids]))
    names(v) <- ref_ids
    v
  }
  cols <- lapply(sources, read_one_sample)
  names(cols) <- samples_keep
  combine_count_columns(cols, samples_keep, context = context)
}

resolve_counts_path <- function(root, path) {
  if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
}

read_counts_validated <- function(samples_keep, root, counts_dir, counts_suffix,
                                  counts_table = NULL, merge_sep = ",",
                                  fractional_policy = "reject", context = "modern_de") {
  has_table <- !is.null(counts_table) && length(counts_table) == 1L &&
    !is.na(counts_table) && nzchar(counts_table) && counts_table != "null"
  merge_sep <- normalize_merge_separator(merge_sep)
  out <- if (has_table) {
    read_count_table_validated(resolve_counts_path(root, counts_table), samples_keep)
  } else {
    cdir <- if (is.null(counts_dir) || !nzchar(counts_dir)) "counts_data" else counts_dir
    sfx <- if (is.null(counts_suffix) || !nzchar(counts_suffix)) ".txt" else counts_suffix
    read_per_sample_counts_validated(resolve_counts_path(root, cdir), samples_keep, sfx,
                                     merge_sep = merge_sep, context = context)
  }
  storage.mode(out) <- "numeric"
  if (any(!is.finite(out))) stop("Counts matrix contains non-finite values after validation")
  fp <- apply_fractional_policy(out, fractional_policy, context = context)
  out <- fp$matrix
  attr(out, "counts_validation") <- list(fractional_counts = fp$info)
  out
}

# Validate CPMs.tsv identifiers/values and align legacy CPM genes to raw counts.
# Extra raw genes (not present in CPMs.tsv) are filtered and reported; CPM genes
# missing from raw counts are an error (never zero-filled silently).
validate_cpm_matrix <- function(cpm_mat, cpm_file = "CPMs.tsv") {
  if (!is.matrix(cpm_mat)) cpm_mat <- as.matrix(cpm_mat)
  if (!ncol(cpm_mat) || !nrow(cpm_mat)) stop("CPMs table is empty: ", cpm_file)
  gene_ids <- validate_gene_ids(rownames(cpm_mat), cpm_file)
  sample_ids <- colnames(cpm_mat)
  if (is.null(sample_ids) || !length(sample_ids)) stop("CPMs table has no sample columns: ", cpm_file)
  sample_ids <- trimws(as.character(sample_ids))
  if (anyNA(sample_ids) || any(!nzchar(sample_ids))) {
    stop("CPMs table ", cpm_file, " contains empty or NA sample IDs")
  }
  dup_s <- unique(sample_ids[duplicated(sample_ids)])
  if (length(dup_s)) {
    stop("Duplicate/ambiguous sample IDs in ", cpm_file, ": ", paste(dup_s, collapse = ", "))
  }
  if (!is.numeric(cpm_mat)) {
    num <- suppressWarnings(matrix(as.numeric(cpm_mat), nrow = nrow(cpm_mat)))
    if (anyNA(num)) stop("Non-numeric CPM values in ", cpm_file)
    cpm_mat <- num
  }
  storage.mode(cpm_mat) <- "double"
  bad <- is.na(cpm_mat) | is.nan(cpm_mat) | !is.finite(cpm_mat)
  if (any(bad)) stop("NA/NaN/Inf CPM values in ", cpm_file, " (", sum(bad), " values)")
  neg <- cpm_mat < 0
  if (any(neg)) stop("Negative CPM values in ", cpm_file, " (", sum(neg), " values)")
  rownames(cpm_mat) <- gene_ids
  colnames(cpm_mat) <- sample_ids
  cpm_mat
}

align_legacy_cpm <- function(cpm_mat, counts_full, samples, cpm_file = "CPMs.tsv") {
  cpm_mat <- validate_cpm_matrix(cpm_mat, cpm_file)
  samples <- trimws(as.character(samples))
  if (anyNA(samples) || any(!nzchar(samples))) stop("Empty or NA sample IDs in sample list")
  if (anyDuplicated(samples)) {
    stop("Duplicate/ambiguous sample IDs for CPM alignment: ",
         paste(unique(samples[duplicated(samples)]), collapse = ", "))
  }
  counts_full <- as.matrix(counts_full)
  raw_genes <- rownames(counts_full)
  if (is.null(raw_genes)) stop("Raw counts matrix has no gene IDs")
  raw_genes <- validate_gene_ids(raw_genes, "raw counts")
  rownames(counts_full) <- raw_genes
  raw_samples <- colnames(counts_full)
  if (is.null(raw_samples) || anyNA(raw_samples) || any(!nzchar(raw_samples))) {
    stop("Raw counts matrix has empty/NA sample IDs")
  }
  if (anyDuplicated(raw_samples)) {
    stop("Duplicate/ambiguous sample IDs in raw counts: ",
         paste(unique(raw_samples[duplicated(raw_samples)]), collapse = ", "))
  }
  cpm_genes <- rownames(cpm_mat)
  missing_samples_cpm <- setdiff(samples, colnames(cpm_mat))
  if (length(missing_samples_cpm)) {
    stop("Sample(s) required for analysis are missing in ", cpm_file, ": ",
         paste(missing_samples_cpm, collapse = ", "))
  }
  missing_samples_raw <- setdiff(samples, raw_samples)
  if (length(missing_samples_raw)) {
    stop("Sample(s) required for analysis are missing in raw counts: ",
         paste(missing_samples_raw, collapse = ", "))
  }
  missing_cpm_genes <- setdiff(cpm_genes, raw_genes)
  if (length(missing_cpm_genes)) {
    stop(sprintf(paste0(
      "CPMs table %s contains %d gene ID(s) missing from raw counts: %s%s. ",
      "Unmatched CPM genes are never zero-filled; align annotation/raw counts or remove ",
      "these IDs explicitly."), cpm_file, length(missing_cpm_genes),
      paste(head(missing_cpm_genes, 10), collapse = ", "),
      if (length(missing_cpm_genes) > 10) sprintf(" ... (%d total)", length(missing_cpm_genes)) else ""))
  }
  extra_raw_genes <- setdiff(raw_genes, cpm_genes)
  # Any remaining duplicate after normalization would be ambiguous; validate_*
  # above already rejected duplicates, keep an explicit guard.
  if (anyDuplicated(intersect(cpm_genes, raw_genes))) {
    stop("Ambiguous gene ID matches between ", cpm_file, " and raw counts")
  }
  counts_mat <- matrix(0, nrow = length(cpm_genes), ncol = length(samples),
                       dimnames = list(cpm_genes, samples))
  counts_mat[, samples] <- counts_full[cpm_genes, samples, drop = FALSE]
  alignment <- list(
    cpm_file = cpm_file,
    n_cpm_genes = length(cpm_genes),
    n_raw_genes = length(raw_genes),
    n_extra_raw_genes_filtered = length(extra_raw_genes),
    extra_raw_genes_examples = as.list(head(extra_raw_genes, 20)),
    n_missing_cpm_genes = 0L,
    samples = as.list(samples),
    match_policy = "exact unique gene IDs; extra raw genes filtered and reported; missing CPM genes rejected; duplicates rejected"
  )
  list(counts_mat = counts_mat,
       cpm_mat = cpm_mat[cpm_genes, samples, drop = FALSE],
       alignment = alignment)
}

compute_cpm_matrix <- function(counts, log = FALSE) {
  counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  if (!nrow(counts)) stop("No genes with positive counts")
  if (requireNamespace("edgeR", quietly = TRUE)) {
    return(edgeR::cpm(counts, log = log))
  }
  if (isTRUE(log)) {
    lib <- pmax(colSums(counts), 1)
    return(log2(sweep(counts, 2, lib, "/") * 1e6 + 1))
  }
  lib <- pmax(colSums(counts), 1)
  sweep(counts, 2, lib, "/") * 1e6
}
