# Sensitive-metadata redaction helper for R report scripts (issue #52).
#
# Mirrors workflow/scripts/report_redaction.py: report copies (HTML, tables,
# free text/links, publication outputs) can be redacted while local raw
# machine-readable results remain untouched.  Default mode is local (disabled).
# Redaction is not a substitute for access control; see docs/report_redaction.md.

rtrans_redaction_default_mask <- function() "[REDACTED]"
rtrans_redaction_sample_prefix <- function() "REDACTED_SAMPLE_"
rtrans_redaction_pseudonym_prefix <- function() "REDACTED_"

rtrans_redaction_sample_columns <- function() {
  c("sample names", "sample name", "sample_id", "sample id", "samplename", "sample")
}

rtrans_redaction_auto_tokens <- function() {
  c("subject", "patient", "donor", "individual", "participant", "clinical",
    "phenotype", "diagnosis", "disease", "medical", "health", "sex",
    "gender", "age", "bmi", "race", "ethnicity")
}

rtrans_redaction_is_sample_column <- function(name) {
  if (is.null(name) || !length(name) || is.na(name[[1]])) return(FALSE)
  norm <- tolower(trimws(gsub("\\s+", " ", as.character(name[[1]]))))
  norm %in% rtrans_redaction_sample_columns()
}

rtrans_redaction_semantic_tokens <- function(name) {
  txt <- trimws(as.character(name[[1]]))
  txt <- gsub("([a-z0-9])([A-Z])", "\\1_\\2", txt, perl = TRUE)
  txt <- gsub("[^A-Za-z0-9]+", "_", txt, perl = TRUE)
  toks <- strsplit(tolower(txt), "_", fixed = TRUE)[[1]]
  toks[nzchar(toks)]
}

rtrans_redaction_is_auto_sensitive <- function(name, sample_metadata = FALSE) {
  if (is.null(name) || !length(name) || is.na(name[[1]])) return(FALSE)
  txt <- trimws(as.character(name[[1]]))
  if (!nzchar(txt)) return(FALSE)
  if (rtrans_redaction_is_sample_column(txt)) return(TRUE)
  tokens <- rtrans_redaction_semantic_tokens(txt)
  if (!length(tokens)) return(FALSE)
  auto_toks <- rtrans_redaction_auto_tokens()
  suffixes <- c("id", "ids", "name", "names", "status", "group", "type",
                "category", "value", "code", "stage", "score", "label",
                "number", "date")
  safe_prefixes <- c("gene", "transcript", "protein", "model", "method",
                     "step", "file", "path", "source", "feature", "ensembl",
                     "entrez", "uniprot", "contrast", "coefficient", "analysis",
                     "task", "job", "run", "config", "condition", "batch",
                     "replicate", "pair", "block", "time", "event", "pathway",
                     "collection", "family", "module")
  for (tok in tokens) {
    if (tok %in% auto_toks) return(TRUE)
    for (a in auto_toks) {
      if (startsWith(tok, a)) {
        rest <- substring(tok, nchar(a) + 1L)
        if (rest %in% suffixes) return(TRUE)
      }
    }
  }
  if (isTRUE(sample_metadata)) {
    if (length(tokens) >= 2L && tokens[length(tokens)] %in% c("id", "ids")) {
      prefix <- tokens[-length(tokens)]
      if (!any(prefix %in% safe_prefixes)) return(TRUE)
    }
    if (length(tokens) == 1L && endsWith(tokens[1], "id") && nchar(tokens[1]) > 2L) {
      stem <- substr(tokens[1], 1L, nchar(tokens[1]) - 2L)
      if (!(stem %in% safe_prefixes)) {
        for (a in auto_toks) {
          if (identical(stem, a) || startsWith(stem, a)) return(TRUE)
        }
      }
    }
  }
  FALSE
}

rtrans_redaction_norm_list <- function(x, field) {
  if (is.null(x) || !length(x)) return(character())
  if (is.character(x) && length(x) == 1L && !nzchar(trimws(x))) return(character())
  vals <- as.character(unlist(x, use.names = FALSE))
  vals <- trimws(vals)
  if (any(is.na(vals) | !nzchar(vals))) {
    stop(sprintf("`%s` must be a list of non-empty column names", field), call. = FALSE)
  }
  unique(vals)
}

rtrans_redaction_update_list <- function(base, extra) {
  unique(c(base, extra))
}

rtrans_redaction_resolve_config <- function(config = NULL, share = FALSE, redact = FALSE) {
  base <- list()
  samples <- NULL
  mode_explicit <- NULL
  enabled_explicit <- NULL
  policy_keys <- c(
    "enabled", "mode", "share_mode", "sensitive_columns", "identifier_columns",
    "mask_columns", "auto_identifiers", "mask_value", "samples_path", "status",
    "redaction_status", "masked_columns", "identifier_columns_observed",
    "n_values_redacted", "n_tables_redacted", "warnings",
    "configured_sensitive_columns", "configured_identifier_columns",
    "contains_sensitive_metadata", "sample_ids_redacted",
    "auto_sensitive_columns", "pseudonym_prefix", "limitations"
  )
  config_indicators <- c(
    "ui", "reports", "locale", "overview", "dashboard", "publication",
    "samples", "models", "species", "results_dir", "steps", "counts",
    "organism", "parameters_file", "run_manifest", "qc", "survival",
    "time_course", "batch_sensitivity", "unwanted_variation", "bias_diagnostics",
    "log_dir", "preset"
  )
  if (is.list(config) && length(config)) {
    if ("reporting" %in% names(config)) {
      rep <- config$reporting
      if (!is.list(rep)) rep <- list()
      if (is.list(rep$redaction)) base <- rep$redaction
      if (!is.null(rep$share_mode)) base$share_mode <- rep$share_mode
      if (!is.null(rep$enabled) && is.null(base$enabled)) base$enabled <- rep$enabled
      if (!is.null(rep$mode) && is.null(base$mode)) base$mode <- rep$mode
      if (!is.null(rep$sensitive_columns)) {
        base$sensitive_columns <- rtrans_redaction_update_list(
          base$sensitive_columns, rep$sensitive_columns)
      }
      if (!is.null(rep$identifier_columns)) {
        base$identifier_columns <- rtrans_redaction_update_list(
          base$identifier_columns, rep$identifier_columns)
      }
      if (!is.null(rep$mask_columns)) {
        base$mask_columns <- rtrans_redaction_update_list(
          base$mask_columns, rep$mask_columns)
      }
      if (!is.null(rep$auto_identifiers) && is.null(base$auto_identifiers)) {
        base$auto_identifiers <- rep$auto_identifiers
      }
      if (!is.null(config$samples)) samples <- config$samples
    } else if ("redaction" %in% names(config) && is.list(config$redaction)) {
      base <- config$redaction
      if (!is.null(config$samples)) samples <- config$samples
    } else {
      nms <- names(config)
      if (length(nms) && any(nms %in% config_indicators) &&
          !all(nms %in% policy_keys)) {
        # Full configuration mapping without a reporting section: local mode.
        base <- list()
        if (!is.null(config$samples)) samples <- config$samples
      } else {
        base <- config
        if (!is.null(config$samples_path)) samples <- config$samples_path
        if (is.null(samples) && !is.null(config$samples)) samples <- config$samples
      }
    }
  }
  allowed <- c("enabled", "mode", "share_mode", "sensitive_columns",
               "identifier_columns", "mask_columns", "auto_identifiers",
               "mask_value", "samples_path", "status", "redaction_status",
               "masked_columns", "identifier_columns_observed",
               "n_values_redacted", "n_tables_redacted", "warnings",
               "configured_sensitive_columns", "configured_identifier_columns",
               "contains_sensitive_metadata", "sample_ids_redacted",
               "auto_sensitive_columns", "pseudonym_prefix", "limitations")
  unknown <- setdiff(names(base), allowed)
  if (length(unknown)) {
    stop("unknown reporting.redaction key(s): ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  if (!is.null(base$enabled)) {
    if (!is.logical(base$enabled) || length(base$enabled) != 1L || is.na(base$enabled)) {
      stop("`reporting.redaction.enabled` must be true or false", call. = FALSE)
    }
    enabled_explicit <- isTRUE(base$enabled)
  }
  if (!is.null(base$share_mode)) {
    if (!is.logical(base$share_mode) || length(base$share_mode) != 1L || is.na(base$share_mode)) {
      stop("`reporting.redaction.share_mode` must be true or false", call. = FALSE)
    }
  }
  mode <- if (is.null(base$mode)) "local" else tolower(trimws(as.character(base$mode)[1]))
  if (!(mode %in% c("local", "share"))) {
    stop("`reporting.redaction.mode` must be 'local' or 'share'", call. = FALSE)
  }
  if (isTRUE(base$share_mode)) mode <- "share"
  if (identical(mode, "share") && identical(enabled_explicit, FALSE)) {
    stop("`reporting.redaction.enabled=false` conflicts with mode='share'", call. = FALSE)
  }
  enabled <- isTRUE(enabled_explicit) || identical(mode, "share") ||
    isTRUE(base$share_mode) || isTRUE(share) || isTRUE(redact)
  if (enabled && identical(mode, "local")) mode <- "share"
  sensitive <- rtrans_redaction_norm_list(
    base$sensitive_columns, "reporting.redaction.sensitive_columns")
  mask <- rtrans_redaction_norm_list(
    base$mask_columns, "reporting.redaction.mask_columns")
  identifiers <- rtrans_redaction_norm_list(
    base$identifier_columns, "reporting.redaction.identifier_columns")
  sensitive <- unique(c(sensitive, mask))
  auto <- if (is.null(base$auto_identifiers)) TRUE else {
    if (!is.logical(base$auto_identifiers) || length(base$auto_identifiers) != 1L ||
        is.na(base$auto_identifiers)) {
      stop("`reporting.redaction.auto_identifiers` must be true or false", call. = FALSE)
    }
    isTRUE(base$auto_identifiers)
  }
  mask_value <- if (is.null(base$mask_value)) rtrans_redaction_default_mask() else {
    if (!is.character(base$mask_value) || length(base$mask_value) != 1L ||
        !nzchar(trimws(base$mask_value))) {
      stop("`reporting.redaction.mask_value` must be a non-empty string", call. = FALSE)
    }
    trimws(base$mask_value)
  }
  samples_path <- if (!is.null(base$samples_path)) base$samples_path else samples
  list(
    enabled = enabled,
    mode = if (enabled || identical(mode, "share")) "share" else "local",
    sensitive_columns = sensitive,
    identifier_columns = identifiers,
    mask_columns = mask,
    auto_identifiers = auto,
    mask_value = mask_value,
    samples_path = if (is.null(samples_path)) NULL else as.character(samples_path)[1]
  )
}

rtrans_redaction_context <- function(policy, root = NULL) {
  ctx <- new.env(parent = emptyenv())
  ctx$policy <- rtrans_redaction_resolve_config(policy)
  ctx$enabled <- isTRUE(ctx$policy$enabled)
  ctx$mode <- ctx$policy$mode
  ctx$mask_value <- ctx$policy$mask_value
  ctx$sensitive_columns <- tolower(ctx$policy$sensitive_columns)
  ctx$identifier_columns <- tolower(ctx$policy$identifier_columns)
  ctx$auto_identifiers <- isTRUE(ctx$policy$auto_identifiers) && isTRUE(ctx$enabled)
  ctx$column_modes <- new.env(hash = TRUE, parent = emptyenv())
  ctx$column_values <- new.env(hash = TRUE, parent = emptyenv())
  ctx$value_map <- new.env(hash = TRUE, parent = emptyenv())
  ctx$sample_map <- new.env(hash = TRUE, parent = emptyenv())
  ctx$value_order <- character()
  ctx$counters <- new.env(hash = TRUE, parent = emptyenv())
  ctx$masked_columns <- character()
  ctx$identifier_observed <- character()
  ctx$auto_sensitive_columns <- character()
  ctx$n_values_redacted <- 0L
  ctx$n_tables_redacted <- 0L
  ctx$samples_available <- FALSE
  ctx$warnings <- character()
  ctx$root <- root

  ctx$set_column_mode <- function(column, mode) {
    key <- tolower(trimws(as.character(column)[1]))
    if (!nzchar(key)) return(invisible(NULL))
    assign(key, mode, envir = ctx$column_modes)
    invisible(NULL)
  }
  ctx$column_mode <- function(column) {
    if (is.null(column) || !length(column) || is.na(column[[1]])) return(NULL)
    key <- tolower(trimws(as.character(column)[1]))
    if (!nzchar(key)) return(NULL)
    if (key %in% ctx$sensitive_columns) return("sensitive")
    if (key %in% ctx$identifier_columns) return("identifier")
    if (exists(key, envir = ctx$column_modes, inherits = FALSE)) {
      return(get(key, envir = ctx$column_modes, inherits = FALSE))
    }
    if (rtrans_redaction_is_sample_column(column)) return("identifier")
    if (isTRUE(ctx$enabled) && isTRUE(ctx$auto_identifiers) &&
        rtrans_redaction_is_auto_sensitive(column)) {
      return("sensitive")
    }
    NULL
  }
  ctx$record_observed <- function(column, mode) {
    col <- as.character(column)[1]
    if (identical(mode, "sensitive")) {
      if (!(col %in% ctx$masked_columns)) ctx$masked_columns <- c(ctx$masked_columns, col)
    } else if (identical(mode, "identifier")) {
      if (!(col %in% ctx$identifier_observed)) {
        ctx$identifier_observed <- c(ctx$identifier_observed, col)
      }
    }
    invisible(NULL)
  }
  ctx$register_value <- function(raw, repl) {
    if (is.null(raw) || is.na(raw)) return(invisible(NULL))
    s <- trimws(as.character(raw)[1])
    if (!nzchar(s)) return(invisible(NULL))
    if (nchar(s) < 3L && grepl("^[0-9]+$", s)) return(invisible(NULL))
    if (!exists(s, envir = ctx$value_map, inherits = FALSE)) {
      assign(s, repl, envir = ctx$value_map)
      ctx$value_order <- c(ctx$value_order, s)
    }
    invisible(NULL)
  }
  ctx$make_pseudonym <- function(column, number) {
    token <- gsub("[^a-z0-9]+", "_", tolower(as.character(column)[1]))
    token <- gsub("^_+|_+$", "", token)
    if (!nzchar(token)) token <- "value"
    sprintf("%s%s_%03d", rtrans_redaction_pseudonym_prefix(), toupper(token),
            as.integer(number))
  }
  ctx$format_value <- function(value, column = NULL) {
    if (is.null(value) || !length(value)) return(value)
    if (is.na(value[[1]])) return(NA_character_)
    if (!isTRUE(ctx$enabled)) return(value[[1]])
    if (!is.null(column)) {
      mode <- ctx$column_mode(column)
      if (!is.null(mode)) {
        raw <- trimws(as.character(value[[1]]))
        if (identical(mode, "sensitive")) {
          if (!nzchar(raw)) return(raw)
          ctx$n_values_redacted <- ctx$n_values_redacted + 1L
          ctx$record_observed(column, mode)
          return(ctx$mask_value)
        }
        if (!nzchar(raw)) return(raw)
        ctx$record_observed(column, mode)
        if (identical(raw, ctx$mask_value) ||
            startsWith(raw, rtrans_redaction_sample_prefix()) ||
            startsWith(raw, rtrans_redaction_pseudonym_prefix())) {
          return(raw)
        }
        if (exists(raw, envir = ctx$sample_map, inherits = FALSE)) {
          ctx$n_values_redacted <- ctx$n_values_redacted + 1L
          return(get(raw, envir = ctx$sample_map, inherits = FALSE))
        }
        key <- paste(tolower(trimws(as.character(column)[1])), raw, sep = "\x1f")
        if (exists(key, envir = ctx$column_values, inherits = FALSE)) {
          ctx$n_values_redacted <- ctx$n_values_redacted + 1L
          return(get(key, envir = ctx$column_values, inherits = FALSE))
        }
        lcol <- tolower(trimws(as.character(column)[1]))
        cnt <- if (exists(lcol, envir = ctx$counters, inherits = FALSE)) {
          get(lcol, envir = ctx$counters, inherits = FALSE)
        } else 0L
        cnt <- cnt + 1L
        assign(lcol, cnt, envir = ctx$counters)
        repl <- ctx$make_pseudonym(column, cnt)
        assign(key, repl, envir = ctx$column_values)
        ctx$register_value(raw, repl)
        ctx$n_values_redacted <- ctx$n_values_redacted + 1L
        return(repl)
      }
    }
    raw <- trimws(as.character(value[[1]]))
    if (nzchar(raw) && exists(raw, envir = ctx$sample_map, inherits = FALSE)) {
      ctx$n_values_redacted <- ctx$n_values_redacted + 1L
      return(get(raw, envir = ctx$sample_map, inherits = FALSE))
    }
    ctx$free_text(value[[1]])
  }
  ctx$free_text <- function(text) {
    if (!isTRUE(ctx$enabled) || is.null(text) || !length(text) || is.na(text[[1]])) {
      return(text)
    }
    out <- as.character(text[[1]])
    if (!nzchar(out)) return(out)
    keys <- ctx$value_order
    if (!length(keys)) return(out)
    keys <- keys[order(nchar(keys), decreasing = TRUE)]
    for (raw in keys) {
      if (!nzchar(raw)) next
      repl <- get(raw, envir = ctx$value_map, inherits = FALSE)
      if (identical(raw, repl)) next
      m <- gregexpr(raw, out, fixed = TRUE)[[1]]
      if (m[1] > 0L) {
        out <- gsub(raw, repl, out, fixed = TRUE)
        ctx$n_values_redacted <- ctx$n_values_redacted + length(m)
      }
    }
    out
  }

  # Load configured samples table (if any) to build consistent mappings.
  samples_path <- ctx$policy$samples_path
  if (!is.null(samples_path) && nzchar(as.character(samples_path)[1])) {
    sp <- as.character(samples_path)[1]
    if (!grepl("^(/|[A-Za-z]:)", sp) && !is.null(root)) {
      sp <- file.path(root, sp)
    }
    if (file.exists(sp) && !dir.exists(sp)) {
      tab <- tryCatch({
        if (requireNamespace("data.table", quietly = TRUE)) {
          data.table::fread(sp, data.table = FALSE, check.names = FALSE,
                            colClasses = "character", showProgress = FALSE)
        } else {
          utils::read.delim(sp, check.names = FALSE, colClasses = "character",
                            quote = "", comment.char = "")
        }
      }, error = function(e) NULL)
      if (is.data.frame(tab) && ncol(tab) > 0L) {
        ctx$samples_available <- TRUE
        header <- trimws(names(tab))
        names(tab) <- header
        sample_idx <- which(vapply(header, rtrans_redaction_is_sample_column, logical(1)))
        if (!length(sample_idx)) sample_idx <- 1L else sample_idx <- sample_idx[1]
        sample_col <- header[sample_idx]
        sample_ids <- unique(trimws(as.character(tab[[sample_idx]])))
        sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids) &
                                   !(toupper(sample_ids) %in% c("NA", "NAN", "NULL", "NONE"))]
        sample_ids <- sort(sample_ids)
        if (isTRUE(ctx$enabled)) {
          ctx$set_column_mode(sample_col, "identifier")
          ctx$record_observed(sample_col, "identifier")
          for (nm in rtrans_redaction_sample_columns()) ctx$set_column_mode(nm, "identifier")
          if (length(sample_ids)) {
            for (i in seq_along(sample_ids)) {
              repl <- sprintf("%s%03d", rtrans_redaction_sample_prefix(), as.integer(i))
              assign(sample_ids[i], repl, envir = ctx$sample_map)
              ctx$register_value(sample_ids[i], repl)
            }
          }
        }
        for (ci in seq_len(ncol(tab))) {
          if (ci == sample_idx) next
          col <- header[ci]
          lower <- tolower(col)
          mode <- NULL
          if (lower %in% ctx$sensitive_columns) mode <- "sensitive"
          else if (lower %in% ctx$identifier_columns) mode <- "identifier"
          else if (isTRUE(ctx$policy$auto_identifiers) &&
                   rtrans_redaction_is_auto_sensitive(col, sample_metadata = TRUE)) {
            if (!(col %in% ctx$auto_sensitive_columns)) {
              ctx$auto_sensitive_columns <- c(ctx$auto_sensitive_columns, col)
            }
            if (isTRUE(ctx$enabled)) mode <- "sensitive"
          }
          if (is.null(mode)) next
          ctx$set_column_mode(col, mode)
          vals <- unique(trimws(as.character(tab[[ci]])))
          vals <- vals[!is.na(vals) & nzchar(vals) &
                         !(toupper(vals) %in% c("NA", "NAN", "NULL", "NONE"))]
          vals <- sort(vals)
          if (identical(mode, "sensitive")) {
            for (raw in vals) {
              key <- paste(lower, raw, sep = "\x1f")
              assign(key, ctx$mask_value, envir = ctx$column_values)
              ctx$register_value(raw, ctx$mask_value)
            }
          } else {
            for (i in seq_along(vals)) {
              repl <- ctx$make_pseudonym(col, i)
              key <- paste(lower, vals[i], sep = "\x1f")
              assign(key, repl, envir = ctx$column_values)
              ctx$register_value(vals[i], repl)
            }
          }
          if (isTRUE(ctx$enabled)) ctx$record_observed(col, mode)
        }
      }
    }
  }
  ctx
}

rtrans_redaction_data_frame <- function(ctx, df) {
  if (is.null(ctx) || !isTRUE(ctx$enabled) || !is.data.frame(df)) return(df)
  out <- df
  for (cn in names(out)) {
    mode <- ctx$column_mode(cn)
    if (!is.null(mode)) {
      vals <- as.character(out[[cn]])
      vals <- vapply(vals, function(v) {
        if (is.na(v)) NA_character_ else as.character(ctx$format_value(v, column = cn))
      }, character(1))
      out[[cn]] <- vals
    } else if (is.character(out[[cn]])) {
      out[[cn]] <- vapply(out[[cn]], function(v) {
        if (is.na(v) || !nzchar(v)) v else as.character(ctx$free_text(v))
      }, character(1))
    }
  }
  if (ncol(out) > 0L) ctx$n_tables_redacted <- ctx$n_tables_redacted + 1L
  out
}

rtrans_redaction_html_escape <- function(text) {
  x <- as.character(text)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&#39;", x, fixed = TRUE)
  x
}

.rtrans_strip_tags <- function(x) {
  x <- gsub("(?is)<[^>]+>", "", x, perl = TRUE)
  x <- gsub("&amp;", "&", x, fixed = TRUE)
  x <- gsub("&lt;", "<", x, fixed = TRUE)
  x <- gsub("&gt;", ">", x, fixed = TRUE)
  x <- gsub("&quot;", "\"", x, fixed = TRUE)
  x <- gsub("&#39;", "'", x, fixed = TRUE)
  trimws(x)
}

rtrans_redaction_redact_table <- function(ctx, table_html) {
  thm <- gregexpr("(?is)<th\\b[^>]*>.*?</th>", table_html, perl = TRUE)[[1]]
  if (identical(thm[1], -1L)) return(table_html)
  headers <- regmatches(table_html, list(thm))[[1]]
  headers <- vapply(headers, .rtrans_strip_tags, character(1), USE.NAMES = FALSE)
  modes <- lapply(headers, ctx$column_mode)
  if (all(vapply(modes, is.null, logical(1)))) return(table_html)
  trm <- gregexpr("(?is)<tr\\b[^>]*>.*?</tr>", table_html, perl = TRUE)
  trs <- regmatches(table_html, trm)[[1]]
  if (!length(trs)) return(table_html)
  touched <- FALSE
  new_trs <- vapply(trs, function(tr) {
    if (grepl("(?is)<th\\b", tr, perl = TRUE)) return(tr)
    cell_m <- gregexpr("(?is)<td\\b[^>]*>.*?</td>", tr, perl = TRUE)
    cells <- regmatches(tr, cell_m)[[1]]
    if (!length(cells)) return(tr)
    new_cells <- cells
    for (i in seq_along(cells)) {
      mode <- if (i <= length(modes)) modes[[i]] else NULL
      if (is.null(mode)) next
      inner <- sub("(?is)^<td\\b[^>]*>(.*?)</td>$", "\\1", cells[i], perl = TRUE)
      raw <- .rtrans_strip_tags(inner)
      if (identical(mode, "sensitive")) {
        if (is.na(raw) || !nzchar(raw) || toupper(raw) == "NA") next
        repl <- ctx$mask_value
      } else {
        if (is.na(raw) || !nzchar(raw)) next
        repl <- as.character(ctx$format_value(raw, column = headers[i]))
      }
      repl_esc <- rtrans_redaction_html_escape(repl)
      new_cells[i] <- sub(
        "(?is)^(<td\\b[^>]*>).*(</td>)$",
        paste0("\\1", repl_esc, "\\2"),
        cells[i], perl = TRUE
      )
      touched <<- TRUE
    }
    regmatches(tr, cell_m) <- list(new_cells)
    tr
  }, character(1), USE.NAMES = FALSE)
  if (touched) ctx$n_tables_redacted <- ctx$n_tables_redacted + 1L
  regmatches(table_html, trm) <- list(new_trs)
  table_html
}

rtrans_redaction_html <- function(ctx, html_text) {
  if (is.null(ctx) || !isTRUE(ctx$enabled) || is.null(html_text) || !length(html_text)) {
    return(html_text)
  }
  out <- as.character(html_text)[1]
  if (grepl("(?is)<table\\b", out, perl = TRUE)) {
    tm <- gregexpr("(?is)<table\\b[^>]*>.*?</table>", out, perl = TRUE)
    tables <- regmatches(out, tm)[[1]]
    if (length(tables)) {
      new_tables <- vapply(tables, function(tb) rtrans_redaction_redact_table(ctx, tb),
                           character(1), USE.NAMES = FALSE)
      regmatches(out, tm) <- list(new_tables)
    }
  }
  keys <- ctx$value_order
  if (length(keys)) {
    keys <- keys[order(nchar(keys), decreasing = TRUE)]
    replacements <- list()
    for (raw in keys) {
      if (!nzchar(raw)) next
      repl <- get(raw, envir = ctx$value_map, inherits = FALSE)
      if (identical(raw, repl)) next
      variants <- unique(c(
        raw,
        rtrans_redaction_html_escape(raw),
        utils::URLencode(raw, reserved = TRUE),
        gsub(" ", "%20", raw, fixed = TRUE),
        gsub(" ", "+", raw, fixed = TRUE)
      ))
      variants <- variants[nzchar(variants)]
      variants <- variants[order(nchar(variants), decreasing = TRUE)]
      for (v in variants) {
        if (!identical(v, repl)) replacements[[length(replacements) + 1L]] <- list(v, repl)
      }
    }
    apply_replacements <- function(segment) {
      seg <- segment
      for (pair in replacements) {
        v <- pair[[1]]
        repl <- pair[[2]]
        m <- gregexpr(v, seg, fixed = TRUE)[[1]]
        if (m[1] > 0L) {
          seg <- gsub(v, repl, seg, fixed = TRUE)
          ctx$n_values_redacted <- ctx$n_values_redacted + length(m)
        }
      }
      seg
    }
    protected <- "(?is)<script\\b[^>]*(?:data-encoding=\"gzip\\+base64\"|type=\"application/octet-stream\")[^>]*>.*?</script>|data:image/[^;\"'\\s]+;base64,[A-Za-z0-9+/=\\s]+"
    pm <- gregexpr(protected, out, perl = TRUE)
    if (pm[[1]][1] > 0L) {
      starts <- pm[[1]]
      lens <- attr(pm[[1]], "match.length")
      parts <- character()
      last <- 1L
      for (i in seq_along(starts)) {
        if (starts[i] > last) {
          parts <- c(parts, apply_replacements(substr(out, last, starts[i] - 1L)))
        }
        parts <- c(parts, substr(out, starts[i], starts[i] + lens[i] - 1L))
        last <- starts[i] + lens[i]
      }
      if (last <= nchar(out)) parts <- c(parts, apply_replacements(substr(out, last, nchar(out))))
      out <- paste(parts, collapse = "")
    } else {
      out <- apply_replacements(out)
    }
  }
  if (!grepl("id=\"rtrans-redaction-meta\"", out, fixed = TRUE)) {
    meta <- sprintf(
      paste0('<div id="rtrans-redaction-meta" hidden data-redaction-status="redacted" ',
             'data-redaction-mode="%s" data-masked-columns="%s" ',
             'data-identifier-columns="%s"></div>\n'),
      rtrans_redaction_html_escape(ctx$mode),
      rtrans_redaction_html_escape(paste(ctx$masked_columns, collapse = ",")),
      rtrans_redaction_html_escape(paste(ctx$identifier_observed, collapse = ","))
    )
    if (grepl("(?is)</body>", out, perl = TRUE)) {
      out <- sub("(?is)</body>", paste0(meta, "</body>"), out, perl = TRUE)
    } else {
      out <- paste0(out, "\n", meta)
    }
  }
  out
}

rtrans_redaction_metadata <- function(ctx) {
  if (is.null(ctx)) {
    return(list(
      status = "disabled", redaction_status = "disabled", enabled = FALSE,
      mode = "local", mask_value = rtrans_redaction_default_mask(),
      masked_columns = list(), identifier_columns = list(),
      configured_sensitive_columns = list(), configured_identifier_columns = list(),
      auto_sensitive_columns = list(), n_values_redacted = 0L,
      n_tables_redacted = 0L, sample_ids_redacted = 0L,
      contains_sensitive_metadata = FALSE, warnings = list(),
      limitations = list(
        "Redaction is not access control; raw local results remain unmodified.",
        "Raster plots/images are not pixel-redacted."
      )
    ))
  }
  contains_sensitive <- length(ctx$sensitive_columns) > 0L ||
    length(ctx$identifier_columns) > 0L ||
    length(ctx$auto_sensitive_columns) > 0L ||
    isTRUE(ctx$samples_available) ||
    length(ls(ctx$sample_map)) > 0L
  warnings <- as.list(ctx$warnings)
  if (!isTRUE(ctx$enabled) && contains_sensitive) {
    cols <- unique(c(ctx$auto_sensitive_columns, ctx$policy$sensitive_columns,
                     ctx$policy$identifier_columns))
    msg <- paste0(
      "potentially sensitive sample metadata/identifiers detected",
      if (length(cols)) paste0(" (", paste(utils::head(cols, 20), collapse = ", "), ")") else "",
      "; report is unredacted (local mode). Enable reporting.redaction.mode=share ",
      "or pass --redact/--share for shareable copies."
    )
    warnings <- c(warnings, list(msg))
  }
  list(
    status = if (isTRUE(ctx$enabled)) "redacted" else "disabled",
    redaction_status = if (isTRUE(ctx$enabled)) "applied" else "disabled",
    enabled = isTRUE(ctx$enabled),
    mode = ctx$mode,
    mask_value = ctx$mask_value,
    auto_identifiers = isTRUE(ctx$auto_identifiers),
    configured_sensitive_columns = as.list(ctx$policy$sensitive_columns),
    configured_identifier_columns = as.list(ctx$policy$identifier_columns),
    auto_sensitive_columns = as.list(ctx$auto_sensitive_columns),
    masked_columns = as.list(ctx$masked_columns),
    identifier_columns = as.list(ctx$identifier_observed),
    n_values_redacted = as.integer(ctx$n_values_redacted),
    n_tables_redacted = as.integer(ctx$n_tables_redacted),
    sample_ids_redacted = as.integer(length(ls(ctx$sample_map))),
    contains_sensitive_metadata = isTRUE(contains_sensitive),
    pseudonym_prefix = rtrans_redaction_sample_prefix(),
    warnings = warnings,
    limitations = list(
      "Redaction applies only to generated report copies; raw machine-readable results remain unmodified locally.",
      "Redaction is not access control: anyone with access to local results, raw plots or source data can still see original metadata.",
      "Raster plots/images (PNG/PDF/base64) are not pixel-redacted; sample labels in existing raster figures should be regenerated or reviewed before sharing."
    )
  )
}

rtrans_redaction_from_args <- function(args, root = NULL, config = NULL) {
  b64 <- args[["redaction-b64"]]
  share_flag <- isTRUE(cli_flag(args, "share")) || isTRUE(cli_flag(args, "redact"))
  decoded <- NULL
  if (!is.null(b64) && length(b64) && nzchar(as.character(b64)[1]) &&
      !(toupper(as.character(b64)[1]) %in% c("NULL", "NA", "NONE", "FALSE"))) {
    if (exists("decode_json_b64", mode = "function")) {
      decoded <- decode_json_b64(as.character(b64)[1])
    } else if (requireNamespace("base64enc", quietly = TRUE) &&
               requireNamespace("jsonlite", quietly = TRUE)) {
      txt <- tryCatch(rawToChar(base64enc::base64decode(as.character(b64)[1])),
                      error = function(e) NULL)
      if (!is.null(txt)) {
        decoded <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE),
                            error = function(e) NULL)
      }
    }
  }
  cfg <- if (is.list(decoded)) decoded else config
  if (!is.list(cfg)) {
    cfg <- list()
    if (!is.null(root)) {
      cfg_path <- file.path(root, "config", "config.yaml")
      if (file.exists(cfg_path) && requireNamespace("yaml", quietly = TRUE)) {
        cfg <- tryCatch(yaml::read_yaml(cfg_path), error = function(e) list())
        if (!is.list(cfg)) cfg <- list()
      }
    }
  }
  policy <- rtrans_redaction_resolve_config(cfg, share = share_flag, redact = share_flag)
  if (is.null(policy$samples_path) && is.list(cfg) && !is.null(cfg$samples)) {
    policy$samples_path <- cfg$samples
  }
  rtrans_redaction_context(policy, root = root)
}

rtrans_redaction_from_report_params <- function(report_params, root = NULL) {
  red <- NULL
  if (is.list(report_params) && !is.null(report_params$redaction)) {
    red <- report_params$redaction
  }
  policy <- rtrans_redaction_resolve_config(red)
  if (is.null(policy$samples_path) && !is.null(root)) {
    cfg_path <- file.path(root, "config", "config.yaml")
    if (file.exists(cfg_path) && requireNamespace("yaml", quietly = TRUE)) {
      cfg <- tryCatch(yaml::read_yaml(cfg_path), error = function(e) list())
      if (is.list(cfg) && !is.null(cfg$samples)) policy$samples_path <- cfg$samples
    }
  }
  rtrans_redaction_context(policy, root = root)
}
