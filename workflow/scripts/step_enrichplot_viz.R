#!/usr/bin/env Rscript
# Rule: enrichplot_viz -- modern enrichment visualization layer (enrichplot 4.x).
#
# Runs up-to-date over-representation analyses with current Bioconductor/web data
# (GO via OrgDb, KEGG via KEGG REST, Reactome via ReactomePA/reactome.db,
# DisGeNET/NCG/Disease Ontology via current DOSE, MSigDB Hallmark via msigdbr)
# on significant genes from modern_de, then renders enrichplot graphics:
#   dotplot, cnetplot, emapplot (pairwise_termsim), heatplot, gseaplot2.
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
args <- parse_cli(.argv)

results_dir <- args[["results-dir"]]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- args[["species"]]
model <- args[["model"]]
slug <- args[["slug"]]
padj_cut <- if (is.null(args[["padj-cut"]])) 0.05 else as.numeric(args[["padj-cut"]])
lfc_cut <- if (is.null(args[["lfc-cut"]])) 1 else as.numeric(args[["lfc-cut"]])
if (any(vapply(list(model, slug), is.null, logical(1)))) stop("--model and --slug are required")

out_dir <- file.path(results_abs, "models", slug, "enrichplot")
plots_dir <- file.path(out_dir, "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
produced <- character()
out_file <- function(name) {
  rel <- if (identical(dirname(name), ".")) name else name
  produced <<- c(produced, rel)
  file.path(out_dir, rel)
}

need <- c("clusterProfiler", "enrichplot", "ReactomePA", "DOSE", "msigdbr", "ggplot2", "data.table", "stringr")
for (p in need) if (!requireNamespace(p, quietly = TRUE)) stop("Package required but not installed: ", p)
suppressPackageStartupMessages({
  library(clusterProfiler); library(enrichplot); library(ReactomePA); library(DOSE)
  library(msigdbr); library(ggplot2); library(data.table); library(stringr)
})
log_msg("enrichplot_viz", sprintf("Model '%s' (slug=%s)", model, slug))

# ---- load DE results ---------------------------------------------------------
modern_dir <- file.path(results_abs, "models", slug, "modern")
de_file <- file.path(modern_dir, "de_deseq2_apeglm.tsv")
lfc_col <- "log2FoldChange"
method_used <- "DESeq2 + apeglm"
if (!file.exists(de_file)) {
  de_file <- file.path(modern_dir, "de_limma_voom.tsv")
  lfc_col <- "logFC"
  method_used <- "limma-voom"
}
if (!file.exists(de_file)) stop("No modern DE table found in ", modern_dir, "; run modern_de_all first")
de <- data.table::fread(de_file, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
de <- de[!is.na(de$gene_id), , drop = FALSE]
if (is.null(de$symbol)) de$symbol <- NA_character_
log_msg("enrichplot_viz", sprintf("DE source: %s (%s), %d genes", basename(de_file), method_used, nrow(de)))

# ---- annotation (Entrez IDs) --------------------------------------------------
ann <- build_species_annotation(species, root)
ens_to_entrez <- setNames(as.character(ann$entrezgene_id), ann$ensembl_gene_id)
ens_to_symbol <- setNames(as.character(ann$external_gene_name), ann$ensembl_gene_id)
sp_code <- species_to_code(species)

de$entrez <- unname(ens_to_entrez[de$gene_id])
de$symbol_ann <- unname(ens_to_symbol[de$gene_id])
de$symbol[is.na(de$symbol) | !nzchar(de$symbol)] <- de$symbol_ann[is.na(de$symbol) | !nzchar(de$symbol)]
de$entrez[!nzchar(de$entrez)] <- NA_character_
de$symbol[!nzchar(de$symbol)] <- NA_character_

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
log_msg("enrichplot_viz", sprintf("ORA input genes: %d (strict FDR+LFC significant: %d)", nrow(sig), n_sig_strict))

entrez_sig <- unique(as.character(stats::na.omit(sig$entrez)))
entrez_univ <- unique(as.character(stats::na.omit(de$entrez)))
sym_sig <- unique(as.character(stats::na.omit(sig$symbol)))
sym_univ <- unique(as.character(stats::na.omit(de$symbol)))
log_msg("enrichplot_viz", sprintf("Mapped IDs: %d sig / %d universe Entrez; %d sig / %d universe symbols",
                                  length(entrez_sig), length(entrez_univ), length(sym_sig), length(sym_univ)))

# ---- ORA helper ---------------------------------------------------------------
status_rows <- list()
save_res <- function(res, db, status) {
  df <- NULL
  if (!is.null(res)) {
    df <- tryCatch(as.data.frame(res), error = function(e) NULL)
  }
  if (is.null(df) || !nrow(df)) {
    df <- data.frame(ID = character(), Description = character(), GeneRatio = character(),
                     BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
                     qvalue = numeric(), geneID = character(), Count = integer(),
                     stringsAsFactors = FALSE)
  }
  fwrite(df, out_file(sprintf("ora_%s.tsv", db)), sep = "\t")
  status_rows[[length(status_rows) + 1L]] <<- data.frame(
    database = db, n_sig_input = length(entrez_sig), n_universe = length(entrez_univ),
    n_terms = nrow(df), status = status, stringsAsFactors = FALSE)
  res
}

run_ora <- function(db, expr) {
  log_msg("enrichplot_viz", sprintf("ORA: %s ...", db))
  res <- tryCatch(expr, error = function(e) {
    warning(sprintf("ORA %s failed: %s", db, conditionMessage(e)))
    log_msg("enrichplot_viz", sprintf("ORA %s FAILED: %s", db, conditionMessage(e)))
    NULL
  })
  status <- if (is.null(res)) "failed" else sprintf("ok (%d terms)", nrow(as.data.frame(res)))
  save_res(res, db, status)
}

org_db_name <- org_db_for_species(sp_code)
org_obj <- NULL
if (requireNamespace(org_db_name, quietly = TRUE)) org_obj <- getExportedValue(org_db_name, org_db_name)
reactome_org <- c(hsa = "human", mmu = "mouse", rno = "rat", dme = "fly", ptr = "human")[[sp_code]]
if (is.null(reactome_org)) reactome_org <- "human"

ORA <- list()
if (!is.null(org_obj) && length(entrez_sig)) {
  ORA$go_bp <- run_ora("go_bp", enrichGO(
    gene = entrez_sig, universe = entrez_univ, OrgDb = org_obj, keyType = "ENTREZID",
    ont = "BP", pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1,
    minGSSize = 10, maxGSSize = 500, readable = TRUE))
} else {
  ORA$go_bp <- save_res(NULL, "go_bp", "skipped (no Entrez IDs)")
}
if (length(entrez_sig)) {
  ORA$kegg <- run_ora("kegg", enrichKEGG(
    gene = entrez_sig, universe = entrez_univ, organism = sp_code, keyType = "ncbi-geneid",
    pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1))
  ORA$reactome <- run_ora("reactome", enrichPathway(
    gene = entrez_sig, universe = entrez_univ, organism = reactome_org,
    pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE))
  ORA$dgn <- run_ora("dgn", DOSE::enrichDGN(
    gene = entrez_sig, universe = entrez_univ, pvalueCutoff = 0.05, pAdjustMethod = "BH",
    qvalueCutoff = 1, readable = TRUE))
  ORA$ncg <- run_ora("ncg", DOSE::enrichNCG(
    gene = entrez_sig, universe = entrez_univ, pvalueCutoff = 0.05, pAdjustMethod = "BH",
    qvalueCutoff = 1, readable = TRUE))
  ORA$do <- run_ora("do", DOSE::enrichDO(
    gene = entrez_sig, universe = entrez_univ, ont = "HDO", organism = sp_code,
    pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1, readable = TRUE))
} else {
  for (db in c("kegg", "reactome", "dgn", "ncg", "do")) ORA[[db]] <- save_res(NULL, db, "skipped (no Entrez IDs)")
}

# MSigDB Hallmark ORA (symbols)
msig_species <- c(human = "human", hsa = "human", mouse = "mouse", mmu = "mouse",
                  rat = "rat", rno = "rat", fly = "fly", dme = "fly")[[tolower(species)]]
if (is.null(msig_species)) msig_species <- "human"
ORA$hallmark <- run_ora("hallmark", {
  hm <- as.data.frame(msigdbr::msigdbr(species = msig_species, collection = "H"))
  enricher(gene = sym_sig, universe = sym_univ,
           TERM2GENE = data.frame(term = hm$gs_name, gene = hm$gene_symbol),
           pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 1,
           minGSSize = 10, maxGSSize = 500)
})

ora_summary <- if (length(status_rows)) do.call(rbind, status_rows) else data.frame()
fwrite(ora_summary, out_file("ora_summary.tsv"), sep = "\t")
log_msg("enrichplot_viz", "ORA summary: ", paste(sprintf("%s=%s", ora_summary$database, ora_summary$status), collapse = "; "))

# ---- enrichplot plots ---------------------------------------------------------
plot_specs <- list(
  go_bp = list(width = 9, height = 7, cnet = 5, heat = 12),
  kegg = list(width = 9, height = 6.5, cnet = 5, heat = 10),
  reactome = list(width = 9, height = 6.5, cnet = 5, heat = 10),
  hallmark = list(width = 9, height = 6.5, cnet = 5, heat = 10),
  dgn = list(width = 9, height = 6.5, cnet = 5, heat = 10),
  ncg = list(width = 9, height = 6.5, cnet = 5, heat = 10),
  do = list(width = 9, height = 6.5, cnet = 5, heat = 10)
)

save_ggplot <- function(p, rel_base, width, height) {
  ok <- FALSE
  tryCatch({
    ggsave(out_file(paste0(rel_base, ".png")), p, width = width, height = height, dpi = 150, limitsize = FALSE)
    ggsave(out_file(paste0(rel_base, ".pdf")), p, width = width, height = height, limitsize = FALSE)
    ok <- TRUE
  }, error = function(e) {
    warning(sprintf("Failed to save %s: %s", rel_base, conditionMessage(e)))
  })
  ok
}

for (db in names(ORA)) {
  res <- ORA[[db]]
  if (is.null(res)) next
  df <- tryCatch(as.data.frame(res), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) next
  spec <- plot_specs[[db]]
  if (is.null(spec)) spec <- list(width = 9, height = 6.5, cnet = 5, heat = 10)
  log_msg("enrichplot_viz", sprintf("Plots for %s (%d terms) ...", db, nrow(df)))

  p <- tryCatch(dotplot(res, showCategory = min(20, nrow(df))) + ggplot2::ggtitle(sprintf("%s: %s ORA", model, db)),
                error = function(e) { warning(sprintf("dotplot %s: %s", db, conditionMessage(e))); NULL })
  if (!is.null(p)) save_ggplot(p, file.path("plots", paste0(db, "_dotplot")), spec$width, spec$height)

  p <- tryCatch(cnetplot(res, showCategory = min(spec$cnet, nrow(df))),
                error = function(e) { warning(sprintf("cnetplot %s: %s", db, conditionMessage(e))); NULL })
  if (!is.null(p)) save_ggplot(p, file.path("plots", paste0(db, "_cnetplot")), 10, 8)

  if (nrow(df) >= 3) {
    p <- tryCatch({
      res_ts <- tryCatch(pairwise_termsim(res), error = function(e) res)
      emapplot(res_ts, showCategory = min(20, nrow(df)))
    }, error = function(e) { warning(sprintf("emapplot %s: %s", db, conditionMessage(e))); NULL })
    if (!is.null(p)) save_ggplot(p, file.path("plots", paste0(db, "_emapplot")), 10, 8)
  }

  p <- tryCatch(heatplot(res, showCategory = min(spec$heat, nrow(df))),
                error = function(e) { warning(sprintf("heatplot %s: %s", db, conditionMessage(e))); NULL })
  if (!is.null(p)) save_ggplot(p, file.path("plots", paste0(db, "_heatplot")), 11, 7)
}

# ---- GSEA plots (top fgsea Hallmark pathways) ----------------------------------
fg_file <- file.path(modern_dir, "fgsea_H.tsv")
if (file.exists(fg_file)) {
  log_msg("enrichplot_viz", "GSEA plots (gseaplot2) for top fgsea Hallmark pathways ...")
  tryCatch({
    fg <- data.table::fread(fg_file, data.table = FALSE)
    voom_file <- file.path(modern_dir, "de_limma_voom.tsv")
    deseq_file <- file.path(modern_dir, "de_deseq2_apeglm.tsv")
    stats <- NULL
    if (file.exists(voom_file)) {
      d <- data.table::fread(voom_file, data.table = FALSE)
      stats <- setNames(d$t, d$gene_id)
    } else if (file.exists(deseq_file)) {
      d <- data.table::fread(deseq_file, data.table = FALSE)
      stats <- setNames(d$stat, d$gene_id)
    }
    stats <- stats[is.finite(stats)]
    stats <- stats[order(-abs(stats))]
    stats <- stats[!duplicated(names(stats))]
    stats <- sort(stats, decreasing = TRUE)
    if (length(stats) > 100 && nrow(fg)) {
      hm <- as.data.frame(msigdbr::msigdbr(species = msig_species, collection = "H"))
      sets <- split(hm$ensembl_gene, hm$gs_name)
      sets <- lapply(sets, function(x) intersect(unique(x), names(stats)))
      sets <- sets[lengths(sets) >= 15 & lengths(sets) <= 500]
      fg_ok <- fg[fg$pathway %in% names(sets), , drop = FALSE]
      fg_ok <- head(fg_ok[order(fg_ok$padj), , drop = FALSE], 3)
      # enrichplot::gseaplot2 in enrichplot 1.30 expects the removed S4
      # fgseaResult class (fgsea >= 1.36 returns data.table), so draw the
      # classic running-enrichment panel directly with ggplot2.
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
        ggplot2::ggplot(df, ggplot2::aes(x = rank, y = running)) +
          ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
          ggplot2::geom_vline(xintercept = hit_df$rank, colour = "forestgreen", alpha = 0.25, linewidth = 0.2) +
          ggplot2::geom_line(colour = "forestgreen", linewidth = 0.8) +
          ggplot2::labs(x = "Gene rank", y = "Running enrichment score",
                        title = title, subtitle = sprintf("%s (ES = %.2f, hits = %d)", subtitle, es, Nh)) +
          ggplot2::theme_bw(base_size = 11)
      }
      for (i in seq_len(nrow(fg_ok))) {
        pw <- fg_ok$pathway[i]
        p <- tryCatch({
          custom_gsea_plot(stats, sets[[pw]], title = pw,
                           subtitle = sprintf("%s | NES=%.2f, padj=%.2g", model,
                                              fg_ok$NES[i], fg_ok$padj[i]))
        }, error = function(e) { warning(sprintf("GSEA plot %s: %s", pw, conditionMessage(e))); NULL })
        if (!is.null(p)) {
          fn <- paste0("gsea_", gsub("[^A-Za-z0-9]+", "_", pw))
          save_ggplot(p, file.path("plots", fn), 9, 5.5)
        }
      }
    }
  }, error = function(e) warning(sprintf("GSEA plotting block skipped: %s", conditionMessage(e))))
}

# ---- manifest -----------------------------------------------------------------
write_manifest(
  file.path(out_dir, "enrichplot.manifest.json"),
  step = "enrichplot_viz",
  model = model,
  files = as.list(produced),
  extra = list(
    slug = slug,
    de_source = de_file,
    de_method = method_used,
    padj_cutoff = padj_cut,
    lfc_cutoff = lfc_cut,
    n_significant_strict = n_sig_strict,
    n_ora_input = nrow(sig),
    min_ora_genes = min_ora_genes,
    ora_top_n = ora_top_n,
    ora = as.list(status_rows)
  )
)
log_msg("enrichplot_viz", sprintf("Done: %d files in %s", length(produced), out_dir))
