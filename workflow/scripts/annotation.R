# Offline gene annotation builder (replacement for online biomaRt queries).
#
# The legacy pipeline queries Ensembl BioMart for every gene in the dataset.
# BioMart/biomaRt proved unreliable from the compute server (timeouts/resets),
# so annotations are built once per species from:
#   1) Ensembl GTF (ftp.ensembl.org, current release) - gene_id, gene_name,
#      gene_biotype;
#   2) the species OrgDb package (org.*.eg.db) - Entrez IDs, missing symbols,
#      gene descriptions;
#   3) legacy RefSeq summary table <species>.Ensembl.Genes.Info.txt (if present).
#
# The resulting table has the biomaRt columns expected by legacy code:
#   ensembl_gene_id, external_gene_name, description, gene_biotype, entrezgene_id
# and is cached under resources/annotation_cache/maRt.<species>.tsv

ENSEMBL_FTP_DIRS <- c(
  hsa = "homo_sapiens",
  mmu = "mus_musculus",
  ptr = "pan_troglodytes",
  dme = "drosophila_melanogaster",
  rno = "rattus_norvegicus",
  dre = "danio_rerio",
  cel = "caenorhabditis_elegans",
  sce = "saccharomyces_cerevisiae",
  ath = "arabidopsis_thaliana"
)

annotation_cache_dir <- function(root) {
  d <- file.path(root, "resources", "annotation_cache")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

fetch_ensembl_gtf <- function(species, cache_dir) {
  sp_dir <- ENSEMBL_FTP_DIRS[[tolower(species)]]
  if (is.null(sp_dir)) return(NULL)
  base_url <- sprintf("https://ftp.ensembl.org/pub/current/gtf/%s/", sp_dir)
  listing <- tryCatch({
    # Bound network calls so offline/blocked hosts (tests, CI, firewalled
    # servers) fail explicitly instead of hanging annotation loading.
    h <- curl::new_handle(connecttimeout = 10L, timeout = 30L)
    res <- curl::curl_fetch_memory(base_url, handle = h)
    if (res$status_code != 200) stop("HTTP ", res$status_code)
    rawToChar(res$content)
  }, error = function(e) {
    warning(sprintf("Cannot list %s: %s", base_url, conditionMessage(e)))
    NULL
  })
  if (is.null(listing)) return(NULL)
  files <- unique(sub('.*href="([^"]+\\.gtf\\.gz)".*', "\\1", regmatches(listing, gregexpr('href="[^"]+\\.gtf\\.gz"', listing))[[1]]))
  files <- files[!grepl("(chr_patch|abinitio|chromosome|\\.chr\\.)", files)]
  if (!length(files)) return(NULL)
  gtf_file <- files[which.min(nchar(files))]
  dest <- file.path(cache_dir, sp_dir, gtf_file)
  if (!file.exists(dest) || file.info(dest)$size < 1e6) {
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    log_msg("annotation", sprintf("Downloading %s%s ...", base_url, gtf_file))
    ok <- tryCatch({
      dl_handle <- curl::new_handle(connecttimeout = 10L, timeout = 120L)
      curl::curl_download(paste0(base_url, gtf_file), dest, quiet = TRUE,
                          handle = dl_handle)
      TRUE
    }, error = function(e) {
      warning(sprintf("Failed to download GTF %s: %s", paste0(base_url, gtf_file), conditionMessage(e)))
      FALSE
    })
    if (!ok) return(NULL)
  }
  dest
}

parse_gtf_gene_attributes <- function(gtf_file) {
  cmd <- sprintf("gzip -dc %s | awk -F'\\t' '$3 == \"gene\" {print $9}'", shQuote(gtf_file))
  lines <- data.table::fread(cmd = cmd, sep = "\n", header = FALSE, quote = "",
                             showProgress = FALSE, data.table = FALSE)[[1]]
  if (!length(lines)) return(data.frame())
  grab <- function(pattern) {
    res <- regmatches(lines, regexec(pattern, lines, perl = TRUE))
    vapply(res, function(x) if (length(x) >= 2L) x[[2L]] else NA_character_,
           character(1))
  }
  data.frame(
    ensembl_gene_id = sub("\\.[0-9]+$", "", grab('gene_id "([^"]+)"')),
    external_gene_name_gtf = grab('gene_name "([^"]+)"'),
    gene_biotype = grab('gene_biotype "([^"]+)"'),
    stringsAsFactors = FALSE
  )
}

orgdb_select_annotation <- function(species, ensembl_ids) {
  org_db <- org_db_for_species(species)
  if (!requireNamespace(org_db, quietly = TRUE)) return(NULL)
  org <- getExportedValue(org_db, org_db)
  cols <- c("SYMBOL", "ENTREZID", "GENENAME")
  if ("GENETYPE" %in% AnnotationDbi::keytypes(org)) cols <- c(cols, "GENETYPE")
  tab <- tryCatch(
    suppressMessages(suppressWarnings(
      AnnotationDbi::select(org, keys = ensembl_ids, keytype = "ENSEMBL", columns = cols)
    )),
    error = function(e) NULL
  )
  if (is.null(tab) || !nrow(tab)) return(NULL)
  names(tab)[names(tab) == "ENSEMBL"] <- "ensembl_gene_id"
  tab
}

build_species_annotation <- function(species, root) {
  species <- species_to_code(as.character(species))
  cache_dir <- annotation_cache_dir(root)
  out_file <- file.path(cache_dir, sprintf("maRt.%s.tsv", species))
  if (file.exists(out_file) && file.info(out_file)$size > 1000) {
    return(read.delim(out_file, sep = "\t", header = TRUE, quote = "", stringsAsFactors = FALSE, check.names = FALSE))
  }

  ann <- NULL
  gtf <- fetch_ensembl_gtf(species, cache_dir)
  if (!is.null(gtf)) {
    log_msg("annotation", sprintf("Parsing Ensembl GTF %s ...", basename(gtf)))
    ann <- parse_gtf_gene_attributes(gtf)
    ann <- ann[nzchar(ann$ensembl_gene_id), , drop = FALSE]
    ann <- ann[!duplicated(ann$ensembl_gene_id), , drop = FALSE]
  }

  ens_ids <- if (!is.null(ann)) ann$ensembl_gene_id else character()
  if (!is.null(ann)) {
    org_tab <- orgdb_select_annotation(species, ens_ids)
    if (!is.null(org_tab)) {
      org_first <- org_tab[!duplicated(org_tab$ensembl_gene_id), , drop = FALSE]
      idx <- match(ann$ensembl_gene_id, org_first$ensembl_gene_id)
      ann$external_gene_name <- ifelse(
        is.na(ann$external_gene_name_gtf) | ann$external_gene_name_gtf == "",
        org_first$SYMBOL[idx], ann$external_gene_name_gtf)
      ann$entrezgene_id <- org_first$ENTREZID[idx]
      ann$description <- org_first$GENENAME[idx]
      if ("GENETYPE" %in% names(org_first) ) {
        empty_bt <- is.na(ann$gene_biotype) | ann$gene_biotype == ""
        ann$gene_biotype[empty_bt] <- org_first$GENETYPE[idx][empty_bt]
      }
    } else {
      ann$external_gene_name <- ann$external_gene_name_gtf
      ann$entrezgene_id <- NA_character_
      ann$description <- NA_character_
    }
    ann$external_gene_name_gtf <- NULL
  } else {
    # No GTF available: build from OrgDb alone
    org_db <- org_db_for_species(species)
    if (!requireNamespace(org_db, quietly = TRUE)) {
      stop(sprintf("No annotation source available for species '%s' (no Ensembl GTF mapping and no %s)", species, org_db))
    }
    org <- getExportedValue(org_db, org_db)
    cols <- c("SYMBOL", "ENTREZID", "GENENAME")
    if ("GENETYPE" %in% AnnotationDbi::keytypes(org)) cols <- c(cols, "GENETYPE")
    tab <- suppressMessages(suppressWarnings(
      AnnotationDbi::select(org, keys = AnnotationDbi::keys(org, keytype = "ENSEMBL"),
                            keytype = "ENSEMBL", columns = cols)))
    names(tab)[names(tab) == "ENSEMBL"] <- "ensembl_gene_id"
    tab <- tab[!duplicated(tab$ensembl_gene_id), , drop = FALSE]
    ann <- data.frame(
      ensembl_gene_id = tab$ensembl_gene_id,
      external_gene_name = tab$SYMBOL,
      description = tab$GENENAME,
      entrezgene_id = tab$ENTREZID,
      stringsAsFactors = FALSE
    )
    ann$gene_biotype <- if ("GENETYPE" %in% names(tab)) tab$GENETYPE else NA_character_
  }

  # Merge legacy RefSeq descriptions (more detailed than OrgDb GENENAME)
  refseq_file <- file.path(root, "legacy", "RTrans_main_scripts",
                           sprintf("%s.Ensembl.Genes.Info.txt", species))
  if (file.exists(refseq_file)) {
    rs <- tryCatch(
      read.delim(refseq_file, header = FALSE, skip = 1, sep = "\t", quote = "",
                 col.names = c("ensembl_gene_id", "rs_symbol", "rs_description"),
                 stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL)
    if (!is.null(rs) && nrow(rs)) {
      rs <- rs[!duplicated(rs$ensembl_gene_id), , drop = FALSE]
      idx <- match(ann$ensembl_gene_id, rs$ensembl_gene_id)
      use_rs <- !is.na(idx) & !is.na(rs$rs_description[idx]) & nzchar(rs$rs_description[idx])
      ann$description[use_rs] <- rs$rs_description[idx][use_rs]
      empty_sym <- is.na(ann$external_gene_name) | ann$external_gene_name == ""
      fill_sym <- empty_sym & !is.na(idx) & !is.na(rs$rs_symbol[idx]) & nzchar(rs$rs_symbol[idx])
      ann$external_gene_name[fill_sym] <- rs$rs_symbol[idx][fill_sym]
    }
  }

  # Normalise missing values to NA and column order
  ann$external_gene_name[!nzchar(ann$external_gene_name) | is.na(ann$external_gene_name)] <- NA_character_
  ann$description[!nzchar(ann$description) | is.na(ann$description)] <- NA_character_
  ann$gene_biotype[!nzchar(ann$gene_biotype) | is.na(ann$gene_biotype)] <- NA_character_
  ann$entrezgene_id[!nzchar(ann$entrezgene_id) | is.na(ann$entrezgene_id)] <- NA_character_
  ann <- ann[, c("ensembl_gene_id", "external_gene_name", "description", "gene_biotype", "entrezgene_id")]
  write.table(ann, out_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  log_msg("annotation", sprintf("Annotation table for %s saved: %s (%d genes)", species, out_file, nrow(ann)))
  ann
}

# ---------------------------------------------------------------------------
# Modern generic annotation helpers (organism-independent stack)
# ---------------------------------------------------------------------------
# Read the cached annotation table built by rule `annotation_resources`.
# Legacy model organisms fall back to the legacy maRt cache if the generic
# cache has not been built yet (useful for standalone script runs).
load_modern_annotation <- function(root, org) {
  cache_dir <- organism_cache_dir(root, org)
  f <- file.path(cache_dir, "annotation.tsv")
  if (file.exists(f)) {
    ann <- as.data.frame(data.table::fread(f, sep = "\t", data.table = FALSE,
                                           check.names = FALSE, showProgress = FALSE))
    for (cn in c("symbol", "description", "biotype", "entrez")) {
      if (!(cn %in% names(ann))) ann[[cn]] <- NA_character_
    }
    return(ann)
  }
  if (identical(as.character(org$input_mode)[1], "mirna")) {
    stop(sprintf(paste0("miRNA annotation cache not found for organism '%s' (%s). ",
                        "miRNA mode does not fall back to biomaRt/Ensembl/OrgDb mRNA ",
                        "annotation; configure mirna_annotation.table or ",
                        "organism.annotation_tsv."),
                 if (is.null(org$profile_key)) org$code else org$profile_key, f),
         call. = FALSE)
  }
  if (isTRUE(org$legacy)) {
    old <- build_species_annotation(org$code, root)
    names(old)[names(old) == "ensembl_gene_id"] <- "gene_id"
    names(old)[names(old) == "external_gene_name"] <- "symbol"
    names(old)[names(old) == "entrezgene_id"] <- "entrez"
    names(old)[names(old) == "gene_biotype"] <- "biotype"
    return(as.data.frame(old))
  }
  stop(sprintf("Annotation cache not found for organism '%s' (%s). Run the annotation rule / `snakemake annotations_all` first.",
               if (is.null(org$profile_key)) org$code else org$profile_key, f))
}

# Read a TERM2GENE collection from resources/annotation_cache/<code>/sets/.
# Returns NULL when the collection is not available for this organism.
load_gene_set_collection <- function(root, org, collection) {
  cache_dir <- organism_cache_dir(root, org)
  f <- file.path(cache_dir, "sets", sprintf("%s.tsv.gz", collection))
  if (!file.exists(f) || file.info(f)$size < 10) return(NULL)
  df <- tryCatch(as.data.frame(data.table::fread(f, sep = "\t", data.table = FALSE,
                                                 showProgress = FALSE)),
                 error = function(e) NULL)
  if (is.null(df) || !nrow(df) || !all(c("term_id", "gene_id") %in% names(df))) return(NULL)
  df$term_id <- as.character(df$term_id)
  df$gene_id <- as.character(df$gene_id)
  if (!("term_name" %in% names(df))) df$term_name <- df$term_id
  df$term_name[is.na(df$term_name) | !nzchar(as.character(df$term_name))] <- df$term_id[is.na(df$term_name) | !nzchar(as.character(df$term_name))]
  t2n <- df[!duplicated(df$term_id), c("term_id", "term_name"), drop = FALSE]
  list(
    file = f,
    collection = collection,
    term2gene = df[, c("term_id", "gene_id"), drop = FALSE],
    term2name = t2n,
    term_name = setNames(as.character(t2n$term_name), t2n$term_id),
    terms = split(df$gene_id, df$term_id),
    n_terms = length(unique(df$term_id)),
    n_pairs = nrow(df)
  )
}

# Drop-in replacement for legacy Get.BiomaRt.table() (offline, cached).
Get.BiomaRt.table <- function(complete.gene.list, Pars, DB.data, forced.maRt.table = NULL,
                              use.official.gene.symbol = FALSE) {
  if (!is.null(forced.maRt.table)) {
    tab <- read.delim(forced.maRt.table, header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE)
    key_col <- if (use.official.gene.symbol) "external_gene_name" else "ensembl_gene_id"
    if (!is.null(rownames(tab)) && !identical(rownames(tab), as.character(seq_len(nrow(tab))))) {
      # already keyed
    } else if (key_col %in% names(tab)) {
      rownames(tab) <- tab[[key_col]]
    }
    return(tab)
  }
  root <- getOption("RTRANS_ROOT")
  if (is.null(root)) root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  ann <- build_species_annotation(Pars$Species, root)
  key_col <- if (use.official.gene.symbol) "external_gene_name" else "ensembl_gene_id"
  wanted <- as.character(complete.gene.list)
  idx <- match(wanted, ann[[key_col]])
  out <- ann[idx[!is.na(idx)], , drop = FALSE]
  out <- out[!duplicated(out[[key_col]]), , drop = FALSE]
  rownames(out) <- out[[key_col]]
  out
}
