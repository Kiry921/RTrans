# Shared plotting helpers for RTrans modern visualizations and legacy wrappers.
#
# Goals:
#   * never let long pathway/GO descriptions run over the canvas or neighbouring
#     panels: wrap them to a fixed width, cap the number of lines and ellipsize;
#   * size the device from the number of categories that are actually drawn;
#   * keep a consistent look for enrichplot panels in PNG and PDF.

plot_utils_available <- function() TRUE

# Wrap long labels onto several lines, optionally capping the number of lines.
wrap_labels <- function(x, width = 42L, max_lines = 3L, ellipsis = "...") {
  x <- as.character(x)
  out <- x
  for (i in seq_along(x)) {
    if (is.na(x[i])) {
      out[i] <- NA_character_
      next
    }
    s <- gsub("[[:space:]]+", " ", trimws(x[i]))
    if (!nzchar(s)) {
      out[i] <- ""
      next
    }
    if (requireNamespace("stringr", quietly = TRUE)) {
      w <- stringr::str_wrap(s, width = width)
    } else {
      w <- paste(strwrap(s, width = width), collapse = "\n")
    }
    lines <- strsplit(w, "\n", fixed = TRUE)[[1]]
    if (length(lines) > max_lines) {
      lines <- lines[seq_len(max_lines)]
      lines[max_lines] <- paste0(sub("[[:space:]]+$", "", lines[max_lines]), ellipsis)
    }
    out[i] <- paste(lines, collapse = "\n")
  }
  out
}

# Single-line truncation with ellipsis.
truncate_labels <- function(x, width = 55L, ellipsis = "...") {
  x <- as.character(x)
  too_long <- !is.na(x) & nchar(x) > width
  if (any(too_long)) {
    x[too_long] <- paste0(substr(x[too_long], 1L, max(1L, width - nchar(ellipsis))), ellipsis)
  }
  x
}

# Clamp a numeric value into [lo, hi].
clamp_value <- function(x, lo, hi) max(lo, min(hi, x))

# Device dimensions (inches) for one enrichplot panel type given the number of
# drawn terms.  Labels are wrapped to ~2-3 lines, so each category needs a bit
# more vertical room than a single line.
plot_size <- function(kind = c("dotplot", "barplot", "cnetplot", "emapplot",
                               "heatplot", "ridgeplot"),
                      n_terms = 10L, width = NULL, height = NULL) {
  kind <- match.arg(kind)
  n_terms <- max(1L, as.integer(n_terms))
  dims <- switch(
    kind,
    dotplot = c(9.0, clamp_value(2.4 + 0.46 * min(n_terms, 25L), 4.5, 13.5)),
    barplot = c(9.0, clamp_value(2.4 + 0.46 * min(n_terms, 25L), 4.5, 13.5)),
    cnetplot = c(11.0, clamp_value(7.0 + 0.25 * n_terms, 7.5, 12.0)),
    emapplot = c(10.0, clamp_value(7.0 + 0.20 * n_terms, 7.0, 11.5)),
    heatplot = c(11.0, clamp_value(4.8 + 0.32 * min(n_terms, 20L), 5.5, 11.5)),
    ridgeplot = c(10.0, clamp_value(2.6 + 0.42 * min(n_terms, 20L), 4.5, 11.5))
  )
  if (!is.null(width)) dims[1] <- width
  if (!is.null(height)) dims[2] <- height
  list(width = unname(dims[1]), height = unname(dims[2]))
}

# Extract the result data.frame of an enrichResult / gseaResult /
# compareClusterResult or plain data.frame.
enrich_result_df <- function(res) {
  if (is.null(res)) return(NULL)
  if (is.data.frame(res)) return(res)
  if (methods::is(res, "compareClusterResult") &&
      "compareClusterResult" %in% methods::slotNames(res)) {
    return(as.data.frame(methods::slot(res, "compareClusterResult")))
  }
  if (methods::is(res, "enrichResult") || methods::is(res, "gseaResult")) {
    return(as.data.frame(methods::slot(res, "result")))
  }
  tryCatch(as.data.frame(res), error = function(e) NULL)
}

# Replace the Description column of an enrichResult-like object with wrapped
# labels.  Returns the modified object (or the input untouched for unknown
# classes).
wrap_enrich_descriptions <- function(res, width = 40L, max_lines = 3L) {
  if (is.null(res)) return(res)
  if (is.data.frame(res)) {
    if ("Description" %in% names(res)) {
      res$Description <- wrap_labels(res$Description, width = width, max_lines = max_lines)
    }
    return(res)
  }
  if (methods::is(res, "compareClusterResult") &&
      "compareClusterResult" %in% methods::slotNames(res)) {
    df <- methods::slot(res, "compareClusterResult")
    if ("Description" %in% names(df)) {
      df$Description <- wrap_labels(df$Description, width = width, max_lines = max_lines)
      methods::slot(res, "compareClusterResult") <- df
    }
    return(res)
  }
  if ((methods::is(res, "enrichResult") || methods::is(res, "gseaResult")) &&
      "result" %in% methods::slotNames(res)) {
    df <- methods::slot(res, "result")
    if ("Description" %in% names(df)) {
      df$Description <- wrap_labels(df$Description, width = width, max_lines = max_lines)
      methods::slot(res, "result") <- df
    }
    return(res)
  }
  res
}

# Apply a compact theme to an enrichplot ggplot so titles/labels fit.
polish_enrich_plot <- function(p, base_size = 10, title = NULL) {
  if (is.null(p)) return(NULL)
  if (!inherits(p, "ggplot")) return(p)
  p <- p + ggplot2::theme(
    plot.title = ggplot2::element_text(size = base_size + 1, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = base_size - 1),
    axis.text = ggplot2::element_text(size = base_size - 1, colour = "grey15"),
    legend.text = ggplot2::element_text(size = base_size - 2),
    legend.title = ggplot2::element_text(size = base_size - 1),
    plot.margin = ggplot2::margin(8, 12, 8, 8)
  )
  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}

# Save a ggplot as PNG + PDF with explicit dimensions.
save_plot_pair <- function(p, png_path, pdf_path = NULL, width = 9, height = 6,
                           dpi = 150, limitsize = FALSE) {
  ok <- TRUE
  tryCatch({
    dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(png_path, p, width = width, height = height, dpi = dpi,
                    limitsize = limitsize, bg = "white")
    if (!is.null(pdf_path)) {
      dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
      ggplot2::ggsave(pdf_path, p, width = width, height = height,
                      limitsize = limitsize, bg = "white")
    }
  }, error = function(e) {
    warning(sprintf("Failed to save %s: %s", png_path, conditionMessage(e)))
    ok <<- FALSE
  })
  ok
}

# Readable label for a database / collection key.
collection_label <- function(key) {
  labels <- c(
    go = "GO", go_bp = "GO BP", go_cc = "GO CC", go_mf = "GO MF",
    kegg = "KEGG", ko_pathway = "KEGG (KO)", kegg_ko = "KEGG (KO)",
    reactome = "Reactome", plant_reactome = "Plant Reactome",
    mapman = "MapMan", plaza = "PLAZA", interpro = "InterPro",
    fungifun = "FungiFun3", fungidb = "FungiDB", wikipathways = "WikiPathways",
    hallmark = "MSigDB Hallmark", dgn = "DisGeNET (DOSE)", ncg = "NCG (DOSE)",
    do = "Disease Ontology (DOSE)", role = "role"
  )
  if (key %in% names(labels)) unname(labels[[key]]) else key
}
