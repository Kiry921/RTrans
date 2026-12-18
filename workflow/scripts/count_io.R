# Validated raw-count loading helpers shared by modern_de and WGCNA.
#
# Rules:
#   * gene IDs must be non-empty, unique and non-missing;
#   * count values must be numeric, finite and non-negative (no NA/NaN/Inf);
#   * per-sample files must have identical gene sets (no silent gene loss);
#   * missing values are never replaced by zero.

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

read_per_sample_counts_validated <- function(counts_abs, samples_keep, suffix,
                                             merge_sep = "", context = "modern_de") {
  read_one_file <- function(f) {
    if (!file.exists(f)) stop("Counts file not found: ", f)
    d <- data.table::fread(f, header = FALSE, data.table = FALSE, showProgress = FALSE)
    if (ncol(d) < 2L) stop("Counts file must have at least 2 columns (gene_id, count): ", f)
    ids <- validate_gene_ids(d[[1]], f)
    v <- validate_count_vector(d[[2]], f, ids)
    names(v) <- ids
    v
  }
  read_one_sample <- function(sample) {
    direct <- file.path(counts_abs, paste0(sample, suffix))
    if (file.exists(direct) || is.null(merge_sep) || !nzchar(merge_sep) ||
        !grepl(merge_sep, sample, fixed = TRUE)) {
      return(read_one_file(direct))
    }
    parts <- trimws(strsplit(sample, merge_sep, fixed = TRUE)[[1]])
    parts <- parts[nzchar(parts)]
    if (!length(parts)) stop("Empty sample name in counts source")
    files <- file.path(counts_abs, paste0(parts, suffix))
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
  cols <- lapply(samples_keep, read_one_sample)
  names(cols) <- samples_keep
  combine_count_columns(cols, samples_keep, context = context)
}

resolve_counts_path <- function(root, path) {
  if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
}

read_counts_validated <- function(samples_keep, root, counts_dir, counts_suffix,
                                  counts_table = NULL, merge_sep = "", context = "modern_de") {
  has_table <- !is.null(counts_table) && length(counts_table) == 1L &&
    !is.na(counts_table) && nzchar(counts_table) && counts_table != "null"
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
  non_int <- abs(out - round(out)) > 1e-8
  if (any(non_int)) {
    warning(sprintf("Non-integer count values detected (%d values); rounding to nearest integer", sum(non_int)))
  }
  round(out)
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
