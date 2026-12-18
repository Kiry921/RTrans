#!/usr/bin/env Rscript
# Rule: enrichplot_viz -- organism-independent modern enrichment visualization.
#
# ORA engine:
#   * profile gene_sets (GO BP/CC/MF, KEGG REST/KO, Plant Reactome, MapMan,
#     WikiPathways, ...) are run with clusterProfiler::enricher() using cached
#     TERM2GENE/TERM2NAME collections for the organism;
#   * animal-model-only databases (ReactomePA, DisGeNET/NCG/Disease Ontology
#     via DOSE, MSigDB Hallmark) are run only when the organism profile enables
#     them and are otherwise recorded as `skipped (not applicable for organism)`;
#   * plots: dotplot, cnetplot, emapplot, heatplot and running-ES GSEA panels
#     with wrapped labels and canvas sizes derived from the number of terms.
#
# Outputs: results/models/<slug>/enrichplot/
#   ora_<db>.tsv, ora_summary.tsv, plots/<db>_{dotplot,cnetplot,emapplot,heatplot}.{png,pdf},
#   plots/gsea_<pathway>.{png,pdf}, enrichplot.manifest.json

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "plot_utils.R"))
source(file.path(root, "workflow", "scripts", "enrichplot_inputs.R"))
args <- parse_cli(.argv)

results_dir <- args[["results-dir"]]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- args[["species"]]
model <- args[["model"]]
slug <- args[["slug"]]
padj_cut <- if (is.null(args[["padj-cut"]])) 0.05 else as.numeric(args[["padj-cut"]])
lfc_cut <- if (is.null(args[["lfc-cut"]])) 1 else as.numeric(args[["lfc-cut"]])
if (any(vapply(list(model, slug), is.null, logical(1)))) stop("--model and --slug are required")
org <- organism_from_cli(args, root, species)

out_dir <- file.path(results_abs, "models", slug, "enrichplot")
# Remove stale files from previous runs/configs before writing new results;
# reports only use files listed in the manifest.
removed_stale <- clean_output_dir(out_dir)
plots_dir <- file.path(out_dir, "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
produced <- character()
out_file <- function(name) {
  produced <<- c(produced, name)
  file.path(out_dir, name)
}

log_msg("enrichplot_viz", sprintf("Model '%s' (slug=%s), organism=%s", model, slug, org$code))
if (length(removed_stale)) {
  log_msg("enrichplot_viz", sprintf("Removed %d stale output entries from %s", length(removed_stale), out_dir))
}

# ---- resolve active DE inputs strictly from modern_de.manifest.json ----------
modern_dir <- file.path(results_abs, "models", slug, "modern")
ep_inputs <- tryCatch(
  enrichplot_resolve_inputs(
    modern_dir, model = model, slug = slug, organism = org$code,
    requested_method = args[["de-method"]]
  ),
  error = function(e) {
    stop(sprintf("enrichplot_viz: cannot use active modern DE manifest: %s",
                 conditionMessage(e)), call. = FALSE)
  }
)
log_msg("enrichplot_viz", sprintf(
  "Active DE manifest: %s (method=%s, selection=%s; fgsea declared=%d, usable=%d)",
  ep_inputs$manifest_path, ep_inputs$manifest_method, ep_inputs$selection_rule,
  length(ep_inputs$fgsea_declared), length(ep_inputs$fgsea_files)))
if (length(ep_inputs$fgsea_missing)) {
  log_msg("enrichplot_viz", sprintf("WARNING: declared fgsea files missing on disk (ignored, no directory scan): %s",
                                    paste(ep_inputs$fgsea_missing, collapse = ", ")))
}
if (length(ep_inputs$fgsea_changed)) {
  log_msg("enrichplot_viz", sprintf("WARNING: declared fgsea files changed size vs manifest (ignored): %s",
                                    paste(ep_inputs$fgsea_changed, collapse = ", ")))
}

if (identical(ep_inputs$status, "skipped")) {
  log_msg("enrichplot_viz", sprintf("Skipping enrichment: %s", ep_inputs$reason))
  empty_summary <- data.frame(database = character(), n_sig_input = integer(),
                              n_universe = integer(), n_terms = integer(),
                              status = character(), stringsAsFactors = FALSE)
  utils::write.table(empty_summary, out_file("ora_summary.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE, col.names = TRUE)
  write_manifest(
    file.path(out_dir, "enrichplot.manifest.json"),
    step = "enrichplot_viz",
    model = model,
    files = as.list(produced),
    extra = list(
      slug = slug,
      organism = org$code,
      status = sprintf("skipped (%s)", ep_inputs$reason),
      skip_reason = ep_inputs$reason,
      de_manifest = ep_inputs$manifest_path,
      de_manifest_method = ep_inputs$manifest_method,
      de_selection_rule = ep_inputs$selection_rule,
      de_source = ep_inputs$de_file,
      de_source_rel = ep_inputs$de_rel,
      de_method_key = ep_inputs$method_key,
      de_method = ep_inputs$method_label,
      fgsea_declared = as.list(ep_inputs$fgsea_declared),
      fgsea_used = as.list(character()),
      gsea_status = "skipped (descriptive comparison; no inferential DE table)"
    )
  )
  log_msg("enrichplot_viz", "Done: skipped (descriptive comparison)")
  quit(save = "no", status = 0)
}

need <- c("clusterProfiler", "enrichplot", "ggplot2", "data.table", "stringr")
for (p in need) if (!requireNamespace(p, quietly = TRUE)) stop("Package required but not installed: ", p)
suppressPackageStartupMessages({
  library(clusterProfiler); library(enrichplot); library(ggplot2)
  library(data.table); library(stringr)
})

# ---- load active DE results ---------------------------------------------------
de_file <- ep_inputs$de_file
lfc_col <- ep_inputs$lfc_col
stat_col <- ep_inputs$stat_col
method_key <- ep_inputs$method_key
method_used <- ep_inputs$method_label
de <- data.table::fread(de_file, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
required_cols <- unique(c("gene_id", lfc_col, "padj", stat_col))
missing_cols <- setdiff(required_cols, names(de))
if (length(missing_cols)) {
  stop(sprintf("DE table '%s' declared for method '%s' lacks required column(s): %s",
               ep_inputs$de_rel, method_key, paste(missing_cols, collapse = ", ")), call. = FALSE)
}
de <- de[!is.na(de$gene_id), , drop = FALSE]
if (!nrow(de)) {
  stop(sprintf("DE table '%s' declared for method '%s' contains no genes with gene_id",
               ep_inputs$de_rel, method_key), call. = FALSE)
}
if (is.null(de$symbol)) de$symbol <- NA_character_
log_msg("enrichplot_viz", sprintf(
  "DE source: %s (%s; selection: %s; candidates: %s), %d genes; lfc=%s, stat=%s",
  ep_inputs$de_rel, method_used, ep_inputs$selection_rule,
  paste(ep_inputs$candidates, collapse = " > "), nrow(de), lfc_col, stat_col))

# ---- annotation and identifiers ------------------------------------------------
ann <- tryCatch(load_modern_annotation(root, org), error = function(e) {
  warning("Annotation cache unavailable: ", conditionMessage(e)); NULL
})
if (is.null(ann)) {
  ann <- data.frame(gene_id = de$gene_id, symbol = de$symbol, entrez = NA_character_,
                    stringsAsFactors = FALSE)
}
ann$symbol <- as.character(ann$symbol)
ann$entrez <- if ("entrez" %in% names(ann)) as.character(ann$entrez) else NA_character_
id_to_symbol <- setNames(ann$symbol, ann$gene_id)
id_to_entrez <- setNames(ann$entrez, ann$gene_id)
de$symbol_ann <- unname(id_to_symbol[de$gene_id])
de$entrez <- unname(id_to_entrez[de$gene_id])
de$symbol[is.na(de$symbol) | !nzchar(de$symbol)] <- de$symbol_ann[is.na(de$symbol) | !nzchar(de$symbol)]
de$symbol[!nzchar(de$symbol)] <- NA_character_
de$entrez[!nzchar(de$entrez)] <- NA_character_

sig_mask <- !is.na(de$padj) & de$padj < padj_cut & abs(de[[lfc_col]]) >= lfc_cut
n_sig_strict <- sum(sig_mask)
min_ora_genes <- if (is.null(args[["min-ora-genes"]])) 150L else as.integer(args[["min-ora-genes"]])
ora_top_n <- if (is.null(args[["ora-top-n"]])) 300L else as.integer(args[["ora-top-n"]])
# Strict FDR+|LFC| lists can be small for subtle contrasts; ORA with <150 genes
# often yields no terms at p<0.05. Extend by top-ranked genes (padj) up to 300
# genes so enrichplot panels remain informative. The exact numbers are recorded
# in the manifest and ora_summary.tsv.
if (sum(sig_mask) < min_ora_genes) {
  ord <- order(de$padj, na.last = NA)
  sig_mask <- seq_len(nrow(de)) %in% head(ord, ora_top_n)
  log_msg("enrichplot_viz", sprintf("Strict significant genes: %d (< %d); using top %d genes by padj for ORA",
                                    n_sig_strict, min_ora_genes, sum(sig_mask)))
} else {
  log_msg("enrichplot_viz", sprintf("Using %d significant genes for ORA (padj < %g, |LFC| >= %g)",
                                    sum(sig_mask), padj_cut, lfc_cut))
}
sig <- de[sig_mask, , drop = FALSE]
sig_genes <- unique(as.character(stats::na.omit(sig$gene_id)))
univ_genes <- unique(as.character(stats::na.omit(de$gene_id)))
entrez_sig <- unique(as.character(stats::na.omit(sig$entrez)))
entrez_univ <- unique(as.character(stats::na.omit(de$entrez)))
sym_sig <- unique(as.character(stats::na.omit(sig$symbol)))
sym_univ <- unique(as.character(stats::na.omit(de$symbol)))
log_msg("enrichplot_viz", sprintf("ORA input genes: %d (strict FDR+LFC: %d); mapped: %d symbols, %d Entrez",
                                  length(sig_genes), n_sig_strict, length(sym_sig), length(entrez_sig)))

# ---- ORA helpers ---------------------------------------------------------------
status_rows <- list()
empty_ora_df <- function() {
  data.frame(ID = character(), Description = character(), GeneRatio = character(),
             BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
             qvalue = numeric(), geneID = character(), Count = integer(),
             stringsAsFactors = FALSE)
}
save_res <- function(res, db, status, n_sig = length(sig_genes), n_univ = length(univ_genes)) {
  df <- NULL
  if (!is.null(res)) df <- tryCatch(as.data.frame(res), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) df <- empty_ora_df()
  fwrite(df, out_file(sprintf("ora_%s.tsv", db)), sep = "\t")
  status_rows[[length(status_rows) + 1L]] <<- data.frame(
    database = db, n_sig_input = as.integer(n_sig), n_universe = as.integer(n_univ),
    n_terms = nrow(df), status = status, stringsAsFactors = FALSE)
  res
}

run_ora <- function(db, expr, n_sig = length(sig_genes), n_univ = length(univ_genes)) {
  log_msg("enrichplot_viz", sprintf("ORA: %s ...", db))
  empty_sets <- FALSE
  res <- tryCatch(expr, error = function(e) {
    msg <- conditionMessage(e)
    if (grepl("No gene sets have size", msg, fixed = FALSE)) {
      empty_sets <<- TRUE
      log_msg("enrichplot_viz", sprintf("ORA %s: no gene sets of suitable size among input genes", db))
      return(NULL)
    }
    warning(sprintf("ORA %s failed: %s", db, msg))
    log_msg("enrichplot_viz", sprintf("ORA %s FAILED: %s", db, msg))
    NULL
  })
  status <- if (empty_sets) "ok (0 terms; no gene sets of suitable size in input)" else
    if (is.null(res)) "failed" else sprintf("ok (%d terms)", nrow(as.data.frame(res)))
  save_res(res, db, status, n_sig, n_univ)
}

# Generic TERM2GENE collection ORA (enricher + cached sets)
run_collection_ora <- function(db, genes, universe) {
  coll <- load_gene_set_collection(root, org, db)
  if (is.null(coll)) {
    log_msg("enrichplot_viz", sprintf("ORA %s: collection not available for organism, skipped", db))
    return(save_res(NULL, db, "skipped (not available for organism)", length(genes), length(universe)))
  }
  t2g <- as.data.frame(coll$term2gene, stringsAsFactors = FALSE)
  names(t2g) <- c("term", "gene")
  t2n <- as.data.frame(coll$term2name, stringsAsFactors = FALSE)
  names(t2n) <- c("term", "name")
  min_sz <- if (startsWith(db, "go")) 10L else 5L
  term_counts <- table(t2g$term[t2g$gene %in% genes])
  if (!length(term_counts) || max(as.integer(term_counts)) < min_sz) {
    msg <- if (!any(genes %in% t2g$gene)) "ok (0 terms; no input genes in collection)" else
      sprintf("ok (0 terms; no gene sets >= %d input genes)", min_sz)
    log_msg("enrichplot_viz", sprintf("ORA %s: %s", db, msg))
    return(save_res(NULL, db, msg, length(genes), length(universe)))
  }
  log_msg("enrichplot_viz", sprintf("ORA %s: enricher with %d terms, %d pairs", db, coll$n_terms, coll$n_pairs))
  run_ora(db, clusterProfiler::enricher(
    gene = genes, universe = universe, TERM2GENE = t2g, TERM2NAME = t2n,
    pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1,
    minGSSize = min_sz, maxGSSize = 500), length(genes), length(universe))
}

# ---- ORA: profile collections + model-only databases ----------------------------
ORA <- list()
gene_sets <- as.character(unlist(org$gene_sets))
if (!length(gene_sets)) gene_sets <- character()
for (db in gene_sets) {
  ORA[[db]] <- run_collection_ora(db, sig_genes, univ_genes)
}

special <- as.character(unlist(org$special_sets))
special_skip <- "skipped (not applicable for organism)"

# Reactome (animal, ReactomePA)
if ("reactome" %in% special && !is.null(org$reactome) && identical(tolower(as.character(org$reactome$mode)), "reactomepa")) {
  if (length(entrez_sig) && requireNamespace("ReactomePA", quietly = TRUE)) {
    reactome_org <- if (!is.null(org$reactome$organism)) as.character(org$reactome$organism) else "human"
    ORA$reactome <- run_ora("reactome", ReactomePA::enrichPathway(
      gene = entrez_sig, universe = entrez_univ, organism = reactome_org,
      pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE),
      length(entrez_sig), length(entrez_univ))
  } else if (!requireNamespace("ReactomePA", quietly = TRUE)) {
    ORA$reactome <- save_res(NULL, "reactome", "skipped (ReactomePA not installed)", length(entrez_sig), length(entrez_univ))
  } else {
    ORA$reactome <- save_res(NULL, "reactome", "skipped (no Entrez IDs)", 0, 0)
  }
} else {
  ORA$reactome <- save_res(NULL, "reactome", special_skip, 0, 0)
}

# DOSE databases (DisGeNET / NCG / Disease Ontology)
dose_dbs <- c(dgn = "enrichDGN", ncg = "enrichNCG", do = "enrichDO")
for (db in names(dose_dbs)) {
  if (db %in% special && isTRUE(org$dose)) {
    if (length(entrez_sig) && requireNamespace("DOSE", quietly = TRUE)) {
      ORA[[db]] <- run_ora(db, {
        if (db == "dgn") DOSE::enrichDGN(gene = entrez_sig, universe = entrez_univ,
                                         pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE)
        else if (db == "ncg") DOSE::enrichNCG(gene = entrez_sig, universe = entrez_univ,
                                              pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE)
        else DOSE::enrichDO(gene = entrez_sig, universe = entrez_univ, ont = "HDO", organism = org$code,
                            pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE)
      }, length(entrez_sig), length(entrez_univ))
    } else if (!requireNamespace("DOSE", quietly = TRUE)) {
      ORA[[db]] <- save_res(NULL, db, "skipped (DOSE not installed)", length(entrez_sig), length(entrez_univ))
    } else {
      ORA[[db]] <- save_res(NULL, db, "skipped (no Entrez IDs)", 0, 0)
    }
  } else {
    ORA[[db]] <- save_res(NULL, db, special_skip, 0, 0)
  }
}

# MSigDB Hallmark (animal model organisms only)
if ("hallmark" %in% special && isTRUE(org$msigdb)) {
  msig_species_ora <- c(human = "human", hsa = "human", mouse = "mouse", mmu = "mouse",
                        rat = "rat", rno = "rat", fly = "fly", dme = "fly")[tolower(species)]
  if (is.null(msig_species_ora) || is.na(msig_species_ora)) {
    msig_species_ora <- if (!is.null(org$msigdb_species)) as.character(org$msigdb_species) else "human"
  } else {
    msig_species_ora <- unname(msig_species_ora)
  }
  ORA$hallmark <- run_ora("hallmark", {
    if (!requireNamespace("msigdbr", quietly = TRUE)) stop("msigdbr package is not installed")
    hm <- as.data.frame(msigdbr::msigdbr(species = msig_species_ora, collection = "H"))
    clusterProfiler::enricher(
      gene = sym_sig, universe = sym_univ,
      TERM2GENE = data.frame(term = hm$gs_name, gene = hm$gene_symbol),
      pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1,
      minGSSize = 10, maxGSSize = 500)
  }, length(sym_sig), length(sym_univ))
} else {
  ORA$hallmark <- save_res(NULL, "hallmark", special_skip, 0, 0)
}

ora_summary <- if (length(status_rows)) do.call(rbind, status_rows) else data.frame()
fwrite(ora_summary, out_file("ora_summary.tsv"), sep = "\t")
log_msg("enrichplot_viz", "ORA summary: ", paste(sprintf("%s=%s", ora_summary$database, ora_summary$status), collapse = "; "))

# ---- enrichplot panels -----------------------------------------------------------
save_ggplot <- function(p, rel_base, width, height, dpi = 150) {
  if (is.null(p)) return(FALSE)
  ok <- save_plot_pair(p, out_file(paste0(rel_base, ".png")),
                       out_file(paste0(rel_base, ".pdf")),
                       width = width, height = height, dpi = dpi)
  ok
}

for (db in names(ORA)) {
  res <- ORA[[db]]
  if (is.null(res)) next
  df <- tryCatch(as.data.frame(res), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) next
  log_msg("enrichplot_viz", sprintf("Plots for %s (%d terms) ...", db, nrow(df)))
  lbl <- collection_label(db)

  # dotplot: up to 20 wrapped terms, canvas height from number of categories
  p <- tryCatch({
    show <- min(20L, nrow(df))
    res_w <- wrap_enrich_descriptions(res, width = 36, max_lines = 2)
    dims <- plot_size("dotplot", show)
    pp <- dotplot(res_w, showCategory = show, label_format = 100)
    pp <- polish_enrich_plot(pp, base_size = 10, title = sprintf("%s: %s ORA", model, lbl))
    save_ggplot(pp, file.path("plots", paste0(db, "_dotplot")), dims$width, dims$height)
    pp
  }, error = function(e) { warning(sprintf("dotplot %s: %s", db, conditionMessage(e))); NULL })

  # cnetplot: at most 4 categories, wrapped labels, smaller node labels
  p <- tryCatch({
    show <- min(4L, nrow(df))
    res_w <- wrap_enrich_descriptions(res, width = 28, max_lines = 2)
    pp <- cnetplot(res_w, showCategory = show, node_label_size = 2.5)
    pp <- polish_enrich_plot(pp, base_size = 10, title = sprintf("%s: %s ORA (gene-concept network)", model, lbl))
    dims <- plot_size("cnetplot", show)
    save_ggplot(pp, file.path("plots", paste0(db, "_cnetplot")), dims$width, dims$height)
    pp
  }, error = function(e) { warning(sprintf("cnetplot %s: %s", db, conditionMessage(e))); NULL })

  # emapplot: needs >=3 terms; at most 12 labels with reduced text sizes
  if (nrow(df) >= 3) {
    p <- tryCatch({
      show <- min(12L, nrow(df))
      res_w <- wrap_enrich_descriptions(res, width = 26, max_lines = 2)
      res_ts <- tryCatch(pairwise_termsim(res_w), error = function(e) res_w)
      pp <- tryCatch(
        emapplot(res_ts, showCategory = show, cex_label_category = 0.7, cex_label_gene = 0.45),
        error = function(e) emapplot(res_ts, showCategory = show)
      )
      pp <- polish_enrich_plot(pp, base_size = 10, title = sprintf("%s: %s ORA (enrichment map)", model, lbl))
      dims <- plot_size("emapplot", show)
      save_ggplot(pp, file.path("plots", paste0(db, "_emapplot")), dims$width, dims$height)
      pp
    }, error = function(e) { warning(sprintf("emapplot %s: %s", db, conditionMessage(e))); NULL })
  }

  # heatplot: up to 12 terms
  p <- tryCatch({
    show <- min(12L, nrow(df))
    res_w <- wrap_enrich_descriptions(res, width = 30, max_lines = 2)
    pp <- tryCatch(heatplot(res_w, showCategory = show, label_format = 100),
                   error = function(e) heatplot(res_w, showCategory = show))
    pp <- polish_enrich_plot(pp, base_size = 10, title = sprintf("%s: %s ORA (heatplot)", model, lbl))
    dims <- plot_size("heatplot", show)
    save_ggplot(pp, file.path("plots", paste0(db, "_heatplot")), dims$width, dims$height)
    pp
  }, error = function(e) { warning(sprintf("heatplot %s: %s", db, conditionMessage(e))); NULL })
}

# ---- GSEA plots (top fgsea pathways from active manifest-declared files) --------
# Only fgsea tables listed in the active modern_de.manifest.json are used, and
# ranked statistics always come from the selected active DE table.
fgsea_plot_files <- ep_inputs$fgsea_files
gsea_status <- if (length(fgsea_plot_files)) {
  "pending"
} else if (length(ep_inputs$fgsea_declared)) {
  "skipped (declared fgsea artifacts missing or changed; no directory scan)"
} else {
  "skipped (no fgsea_*.tsv declared in active modern_de.manifest.json)"
}
if (length(fgsea_plot_files)) {
  log_msg("enrichplot_viz", sprintf("GSEA plots (running enrichment) from %d declared fgsea table(s) ...",
                                    length(fgsea_plot_files)))
  n_gsea_plots <- 0L
  gsea_status <- tryCatch({
    stats <- setNames(as.numeric(de[[stat_col]]), de$gene_id)
    stats <- stats[is.finite(stats)]
    stats <- stats[order(-abs(stats))]
    stats <- stats[!duplicated(names(stats))]
    stats <- sort(stats, decreasing = TRUE)
    if (length(stats) <= 100) {
      log_msg("enrichplot_viz", sprintf("GSEA plots skipped: only %d finite ranked statistics (need > 100)",
                                        length(stats)))
    }

    custom_gsea_plot <- function(stats, set_genes, title, subtitle = "") {
      N <- length(stats)
      hit <- names(stats) %in% set_genes
      Nh <- sum(hit)
      if (Nh < 1 || Nh >= N) return(NULL)
      w <- abs(stats) * hit
      rw <- cumsum(w) / sum(w)
      nrw <- cumsum(!hit) / (N - Nh)
      running <- rw - nrw
      es <- running[which.max(abs(running))]
      df <- data.frame(rank = seq_len(N), running = running, hit = hit)
      hit_df <- df[df$hit, , drop = FALSE]
      title_wrapped <- paste(strwrap(title, width = 55), collapse = "\n")
      ggplot2::ggplot(df, ggplot2::aes(x = rank, y = running)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
        ggplot2::geom_vline(xintercept = hit_df$rank, colour = "forestgreen", alpha = 0.25, linewidth = 0.2) +
        ggplot2::geom_line(colour = "forestgreen", linewidth = 0.8) +
        ggplot2::labs(x = "Gene rank", y = "Running enrichment score",
                      title = title_wrapped,
                      subtitle = sprintf("%s (ES = %.2f, hits = %d)", subtitle, es, Nh)) +
        ggplot2::theme_bw(base_size = 11)
    }

    if (length(stats) > 100) {
      cand <- list()
      set_cache <- list()
      for (fg_file in fgsea_plot_files) {
        coll <- sub("^fgsea_(.*)\\.tsv$", "\\1", basename(fg_file))
        fg <- tryCatch(data.table::fread(fg_file, data.table = FALSE, showProgress = FALSE),
                       error = function(e) NULL)
        if (is.null(fg) || !nrow(fg)) next
        if (!("pathway" %in% names(fg))) next
        fg$pathway <- as.character(fg$pathway)
        fg$pathway_name <- if ("pathway_name" %in% names(fg)) as.character(fg$pathway_name) else NA_character_
        # gene sets for this collection
        coll_obj <- tryCatch(load_gene_set_collection(root, org, coll), error = function(e) NULL)
        if (!is.null(coll_obj)) {
          sets <- lapply(coll_obj$terms, function(x) unique(as.character(x)))
        } else if (isTRUE(org$msigdb) && requireNamespace("msigdbr", quietly = TRUE)) {
          msig_sp <- c(human = "human", hsa = "human", mouse = "mouse", mmu = "mouse",
                       rat = "rat", rno = "rat", fly = "fly", dme = "fly")[tolower(species)]
          if (is.null(msig_sp) || is.na(msig_sp)) msig_sp <- if (!is.null(org$msigdb_species)) as.character(org$msigdb_species) else "human"
          hm <- as.data.frame(msigdbr::msigdbr(species = unname(msig_sp), collection = coll))
          sets <- split(hm$ensembl_gene, hm$gs_name)
        } else {
          sets <- list()
        }
        set_cache[[coll]] <- sets
        top_fg <- head(fg[order(fg$padj, fg$pval), , drop = FALSE], 8)
        if (nrow(top_fg)) {
          top_fg$collection <- coll
          cand[[length(cand) + 1L]] <- top_fg[, c("pathway", "pathway_name", "padj", "NES", "collection"), drop = FALSE]
        }
      }
      if (length(cand)) {
        cand_df <- do.call(rbind, cand)
        cand_df <- cand_df[order(cand_df$padj), , drop = FALSE]
        cand_df <- head(cand_df[!duplicated(cand_df$pathway), , drop = FALSE], 3)
        for (i in seq_len(nrow(cand_df))) {
          pw <- cand_df$pathway[i]
          coll <- cand_df$collection[i]
          sets <- set_cache[[coll]]
          set_genes <- if (!is.null(sets) && pw %in% names(sets)) sets[[pw]] else character()
          set_genes <- intersect(set_genes, names(stats))
          if (length(set_genes) < 5) next
          pname <- cand_df$pathway_name[i]
          if (is.na(pname) || !nzchar(pname)) pname <- pw
          p <- tryCatch(custom_gsea_plot(
            stats, set_genes, title = pname,
            subtitle = sprintf("%s | %s | NES=%.2f, padj=%s", model, coll,
                               cand_df$NES[i], formatC(cand_df$padj[i], format = "e", digits = 2))
          ), error = function(e) { warning(sprintf("GSEA plot %s: %s", pw, conditionMessage(e))); NULL })
          if (!is.null(p)) {
            fn <- paste0("gsea_", gsub("[^A-Za-z0-9]+", "_", pw))
            if (isTRUE(save_ggplot(p, file.path("plots", fn), width = 9, height = 5.5))) {
              n_gsea_plots <<- n_gsea_plots + 1L
            }
          }
        }
      }
    }
    if (length(stats) <= 100) {
      "skipped (fewer than 100 finite ranked statistics)"
    } else {
      sprintf("ok (%d plot(s) from %d declared fgsea table(s))",
              n_gsea_plots, length(fgsea_plot_files))
    }
  }, error = function(e) {
    warning(sprintf("GSEA plotting block skipped: %s", conditionMessage(e)))
    sprintf("failed (%s)", conditionMessage(e))
  })
}

# ---- manifest -------------------------------------------------------------------
write_manifest(
  file.path(out_dir, "enrichplot.manifest.json"),
  step = "enrichplot_viz",
  model = model,
  files = as.list(produced),
  extra = list(
    slug = slug,
    organism = org$code,
    organism_name = if (is.null(org$name)) "" else as.character(org$name),
    de_manifest = ep_inputs$manifest_path,
    de_manifest_method = ep_inputs$manifest_method,
    de_selection_rule = ep_inputs$selection_rule,
    de_candidates = as.list(ep_inputs$candidates),
    de_source = de_file,
    de_source_rel = ep_inputs$de_rel,
    de_method_key = method_key,
    de_method = method_used,
    de_lfc_column = lfc_col,
    de_stat_column = stat_col,
    de_shrinkage = if (!is.null(ep_inputs$de_shrinkage)) ep_inputs$de_shrinkage else NA_character_,
    fgsea_declared = as.list(ep_inputs$fgsea_declared),
    fgsea_used = as.list(ep_inputs$fgsea_rel),
    fgsea_missing = as.list(ep_inputs$fgsea_missing),
    fgsea_changed = as.list(ep_inputs$fgsea_changed),
    gsea_status = gsea_status,
    padj_cutoff = padj_cut,
    lfc_cutoff = lfc_cut,
    n_significant_strict = n_sig_strict,
    n_ora_input = nrow(sig),
    min_ora_genes = min_ora_genes,
    ora_top_n = ora_top_n,
    gene_sets = as.list(gene_sets),
    ora = as.list(status_rows)
  )
)
log_msg("enrichplot_viz", sprintf("Done: %d files in %s", length(produced), out_dir))
