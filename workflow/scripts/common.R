# Shared helpers for RTrans Snakemake rule scripts.
# All scripts are executed from the project root (or receive --root).
# Requires the jsonlite package; annotation.R is sourced by load_legacy().
if (!exists("log_msg", mode = "function")) {
  # placeholder so annotation.R can be sourced standalone if ever needed
}

parse_cli <- function(argv = commandArgs(trailingOnly = TRUE)) {
  out <- list()
  i <- 1L
  n <- length(argv)
  while (i <= n) {
    a <- argv[[i]]
    if (grepl("^--[^=]+=", a)) {
      key <- sub("^--([^=]+)=.*$", "\\1", a)
      out[[key]] <- sub("^--[^=]+=", "", a)
      i <- i + 1L
    } else if (grepl("^--", a)) {
      key <- sub("^--", "", a)
      if (i < n && !grepl("^--", argv[[i + 1L]])) {
        out[[key]] <- argv[[i + 1L]]
        i <- i + 2L
      } else {
        out[[key]] <- "TRUE"
        i <- i + 1L
      }
    } else {
      i <- i + 1L
    }
  }
  out
}

cli_flag <- function(args, name, default = FALSE) {
  if (is.null(args[[name]])) return(default)
  tolower(as.character(args[[name]])) %in% c("true", "1", "yes", "y")
}

log_msg <- function(step, ...) {
  cat(sprintf("[%s] [%s] ", step, format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ...)
  cat("\n")
}

# Map a user-facing species name to a 3-letter KEGG/Ensembl code.
species_to_code <- function(species) {
  key <- tolower(trimws(as.character(species)))
  if (key %in% c("human", "hsa", "hsapiens", "homo sapiens")) return("hsa")
  if (key %in% c("mouse", "mmu", "mmusculus", "mus musculus")) return("mmu")
  if (key %in% c("fly", "fruitfly", "dmel", "drosophila melanogaster", "dmelanogaster", "dme")) return("dme")
  if (key %in% c("rat", "rno", "rattus", "rattus norvegicus")) return("rno")
  if (nchar(key) == 3L) return(key)
  key
}

# Map a user-facing species name to a Bioconductor OrgDb package.
org_db_for_species <- function(species) {
  key <- tolower(trimws(as.character(species)))
  if (key %in% c("human", "hsa", "hsapiens", "homo sapiens")) return("org.Hs.eg.db")
  if (key %in% c("mouse", "mmu", "mmusculus", "mus musculus")) return("org.Mm.eg.db")
  if (key %in% c("fly", "fruitfly", "dmel", "drosophila melanogaster", "dmelanogaster", "dme")) return("org.Dm.eg.db")
  if (key %in% c("rat", "rno", "rattus", "rattus norvegicus")) return("org.Rn.eg.db")
  if (nchar(key) == 3L) {
    return(sprintf("org.%s%s.eg.db", toupper(substr(key, 1, 1)), tolower(substr(key, 2, 2))))
  }
  stop(sprintf("Cannot map species '%s' to a Bioconductor OrgDb package", species))
}

# Attach the packages used by legacy RTrans code. Missing optional packages are
# skipped with a warning instead of aborting.
attach_legacy_packages <- function(org_db = NULL, quiet = FALSE) {
  std <- c(
    "gplots", "chemometrics", "ggdendro", "digest", "lme4", "readxl", "dendextend",
    "ggplot2", "dplyr", "tidyr", "stringr", "forcats", "pheatmap", "magrittr",
    "RColorBrewer", "foreach", "doParallel", "parallel", "fs", "eulerr", "venn",
    "jsonlite", "yaml", "optparse"
  )
  bio <- c(
    org_db, "GO.db", "ReactomePA", "Rgraphviz", "edgeR", "DESeq2", "biomaRt",
    "topGO", "clusterProfiler", "GSEABase", "DOSE", "reactome.db",
    "AnnotationDbi", "GOSemSim", "WGCNA", "goseq", "pathview"
  )
  bio <- bio[!is.na(bio) & nzchar(bio)]
  missing <- character()
  suppressPackageStartupMessages({
    for (p in unique(c(std, bio))) {
      if (requireNamespace(p, quietly = TRUE)) {
        library(p, character.only = TRUE)
      } else {
        missing <- c(missing, p)
      }
    }
  })
  if (length(missing) && !quiet) {
    warning(sprintf("Optional R packages not installed and skipped: %s",
                    paste(missing, collapse = ", ")))
  }
  invisible(missing)
}

# Expose internal/renamed functions that legacy code calls unqualified and
# replace runtime package installation with plain loading from the environment.
install_legacy_compat <- function() {
  if (!exists("prepare_KEGG", mode = "function", inherits = TRUE) &&
      requireNamespace("clusterProfiler", quietly = TRUE)) {
    ns <- getNamespace("clusterProfiler")
    if ("prepare_KEGG" %in% ls(ns, all.names = TRUE)) {
      assign("prepare_KEGG", get("prepare_KEGG", envir = ns), envir = globalenv())
    }
  }

  # Modern replacement of the legacy loader: packages come from the pinned
  # conda environment, nothing is installed at runtime.
  Load.RTrans.packages__internal <<- function(Pars, org.DB.name, force.re.install = FALSE, emit.message = TRUE) {
    pkgs <- unique(c(
      org.DB.name, "GO.db", "ReactomePA",
      "gplots", "chemometrics", "ggdendro", "digest", "lme4", "readxl",
      "dendextend", "ggplot2", "dplyr", "stringr", "forcats", "pheatmap",
      "magrittr", "RColorBrewer", "foreach", "doParallel", "parallel",
      "fs", "eulerr", "venn",
      "Rgraphviz", "edgeR", "DESeq2", "biomaRt", "topGO", "clusterProfiler",
      "GSEABase", "DOSE", "reactome.db", "AnnotationDbi", "GOSemSim",
      "WGCNA", "goseq", "pathview"
    ))
    pkgs <- pkgs[!is.na(pkgs) & nzchar(pkgs)]
    missing <- character()
    suppressPackageStartupMessages({
      for (p in pkgs) {
        if (requireNamespace(p, quietly = TRUE)) {
          library(p, character.only = TRUE)
        } else {
          missing <- c(missing, p)
        }
      }
    })
    if (length(missing) && emit.message) {
      warning(sprintf("Packages not available in environment: %s", paste(missing, collapse = ", ")))
    }
    # The bundled pathviewmod fork (CPM-aware KEGG coloring) is not compatible
    # with the modern Bioconductor stack; use stock pathview for now.
    pathviewmod_ok <- "pathviewmod" %in% rownames(installed.packages())
    if (!pathviewmod_ok) {
      suppressPackageStartupMessages(library("pathview"))
    }
    pathviewmod_ok
  }
  invisible(TRUE)
}

# Source legacy RTrans methods and attach expected packages.
# Returns a list with legacy paths.
load_legacy <- function(root, species, quiet = FALSE) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  script_dir <- file.path(root, "legacy", "RTrans_main_scripts")
  if (!dir.exists(script_dir)) stop("legacy/RTrans_main_scripts not found under ", root)
  org_db <- org_db_for_species(species)
  if (!requireNamespace(org_db, quietly = TRUE)) {
    stop(sprintf("OrgDb package %s for species '%s' is not installed", org_db, species))
  }
  attach_legacy_packages(org_db, quiet = quiet)
  methods_file <- list.files(script_dir, pattern = "^RTrans\\.methods.*\\.R$", full.names = TRUE)
  if (!length(methods_file)) stop("RTrans.methods*.R not found in ", script_dir)
  methods_file <- sort(methods_file, decreasing = TRUE)[1]
  source(methods_file, local = FALSE)
  # Offline annotation builder override of legacy Get.BiomaRt.table()
  source(file.path(root, "workflow", "scripts", "annotation.R"), local = FALSE)
  options(RTRANS_ROOT = root)
  install_legacy_compat()
  list(root = root, script_dir = script_dir, base_dir = script_dir,
       methods_file = methods_file, org_db = org_db)
}

# Read Startup.Data.rds and make sure paths point to the current results dir.
read_startup <- function(results_dir) {
  results_dir <- normalizePath(results_dir, winslash = "/", mustWork = TRUE)
  f <- file.path(results_dir, "Startup.Data.rds")
  if (!file.exists(f)) stop("Startup.Data.rds not found in ", results_dir)
  sd <- readRDS(f)
  sd$Pars$results.dir <- results_dir
  sd$Pars$counts.dir <- sd$Pars$counts.dir
  sd$Completed.steps.file <- file.path(results_dir, "Completed.steps.list")
  sd
}

# Compute the legacy working directory for a model, e.g. "~ M1c vs M1b, results".
legacy_model_dir <- function(results_dir, model) {
  analysis_name <- Cleanup.Model.Name(model)
  file.path(results_dir, sprintf("~ %s, results", analysis_name))
}

analysis_name_for_model <- function(model) {
  Cleanup.Model.Name(gsub("~", "", model, fixed = TRUE))
}

write_json_file <- function(x, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
}

# Record a step manifest next to its outputs.
write_manifest <- function(path, step, model = NULL, files = character(), extra = list()) {
  payload <- c(list(
    step = step,
    model = model,
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    files = as.list(files)
  ), extra)
  write_json_file(payload, path)
  invisible(path)
}

# List files in a directory relative to it (helper for manifests).
list_relative_files <- function(dir, pattern = NULL, recursive = TRUE) {
  if (!dir.exists(dir)) return(character())
  fs <- list.files(dir, pattern = pattern, recursive = recursive, full.names = TRUE)
  fs <- fs[!dir.exists(fs)]
  sub(paste0("^", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", normalizePath(dir, winslash = "/")), "/?"), "",
      normalizePath(fs, winslash = "/"))
}

# Normalize a directory path with forward slashes.
norm_path <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = FALSE)

# Read results/CPMs.tsv (genes x samples) produced by Prepare().
# Returns list(genes = character, mat = numeric matrix genes x samples).
read_cpms_matrix <- function(cpm_file) {
  if (!file.exists(cpm_file)) stop("CPMs.tsv not found: ", cpm_file)
  header_line <- readLines(cpm_file, n = 1)
  cpm_cols <- gsub('^"|"$', "", strsplit(header_line, "\t", fixed = TRUE)[[1]])
  dt <- data.table::fread(cpm_file, sep = "\t", header = FALSE, skip = 1,
                          data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  if (ncol(dt) == length(cpm_cols) + 1L) {
    genes <- as.character(dt[[1]])
    mat <- as.matrix(dt[, -1, drop = FALSE])
  } else if (ncol(dt) == length(cpm_cols)) {
    genes <- as.character(dt[[1]])
    mat <- as.matrix(dt[, -1, drop = FALSE])
    cpm_cols <- cpm_cols[-1]
  } else {
    stop(sprintf("Unexpected CPMs.tsv layout: %d columns vs %d header fields",
                 ncol(dt), length(cpm_cols)))
  }
  storage.mode(mat) <- "double"
  rownames(mat) <- genes
  colnames(mat) <- cpm_cols
  list(genes = genes, mat = mat)
}
