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
  if (key %in% c("sce", "yeast", "saccharomyces cerevisiae", "s. cerevisiae")) return("org.Sc.sgd.db")
  if (key %in% c("ath", "arabidopsis", "arabidopsis thaliana", "a. thaliana")) return("org.At.tair.db")
  if (nchar(key) == 3L) {
    return(sprintf("org.%s%s.eg.db", toupper(substr(key, 1, 1)), tolower(substr(key, 2, 2))))
  }
  stop(sprintf("Cannot map species '%s' to a Bioconductor OrgDb package", species))
}

# ---------------------------------------------------------------------------
# Organism profiles (workflow/organisms.yaml + optional config overrides)
# ---------------------------------------------------------------------------
deep_merge_lists <- function(base, override) {
  if (is.null(override)) return(base)
  if (is.null(base)) return(override)
  if (!is.list(base) || !is.list(override)) return(override)
  out <- base
  for (nm in names(override)) {
    if (!is.null(nm) && nzchar(nm)) {
      if (is.list(out[[nm]]) && is.list(override[[nm]]) &&
          !is.null(names(out[[nm]])) && !is.null(names(override[[nm]]))) {
        out[[nm]] <- deep_merge_lists(out[[nm]], override[[nm]])
      } else {
        out[[nm]] <- override[[nm]]
      }
    }
  }
  out
}

find_profile_key <- function(profiles, key) {
  if (is.null(key) || !nzchar(key)) return(NULL)
  k <- tolower(trimws(as.character(key)))
  if (k %in% names(profiles)) return(k)
  for (nm in names(profiles)) {
    pr <- profiles[[nm]]
    aliases <- c(nm, as.character(unlist(pr$aliases)))
    if (k %in% tolower(trimws(aliases))) return(nm)
  }
  if (nzchar(k)) {
    for (nm in names(profiles)) {
      if (!is.null(profiles[[nm]]$code) && identical(tolower(profiles[[nm]]$code), k)) return(nm)
    }
  }
  NULL
}

load_organism_profiles <- function(root, profiles_file = NULL) {
  candidates <- c(
    profiles_file,
    file.path(root, "config", "organisms.yaml"),
    file.path(root, "workflow", "organisms.yaml")
  )
  candidates <- candidates[!is.null(candidates) & nzchar(candidates)]
  for (f in candidates) {
    if (file.exists(f)) {
      y <- yaml::read_yaml(f)
      if (!is.null(y$profiles)) return(y$profiles)
      if (!is.null(y[[1]]) && is.list(y[[1]])) return(y)
    }
  }
  stop("Organism profiles file not found (expected workflow/organisms.yaml)")
}

# Resolve the organism profile for this run.  Precedence:
#   explicit override > config$organism > config$species (by key/alias/code).
resolve_organism <- function(root, species = NULL, config_file = NULL,
                             organism_override = NULL) {
  profiles <- load_organism_profiles(root)
  if (is.null(config_file)) {
    cf <- file.path(root, "config", "config.yaml")
    if (file.exists(cf)) config_file <- cf
  }
  cfg <- if (!is.null(config_file) && file.exists(config_file)) {
    tryCatch(yaml::read_yaml(config_file), error = function(e) list())
  } else list()
  species_explicit <- !is.null(species)
  if (is.null(species)) species <- cfg$species
  if (is.null(organism_override) && !species_explicit) organism_override <- cfg$organism

  key <- NULL
  override <- list()
  if (is.character(organism_override) && length(organism_override) == 1L) {
    key <- trimws(organism_override)
    if (!nzchar(key)) key <- NULL
  } else if (is.list(organism_override)) {
    override <- organism_override
    key <- override$profile
    if (is.null(key)) key <- override$extends
    if (is.null(key) && !is.null(override$code)) key <- override$code
    if (!is.null(key)) {
      key <- trimws(as.character(key)[1])
      if (!nzchar(key)) key <- NULL
    }
    if (is.null(key)) {
      stop(sprintf("`organism` mapping must define `profile` (or `extends`); got keys: %s",
                   paste(sort(names(override)), collapse = ", ")))
    }
  }
  known <- paste(sort(names(profiles)), collapse = ", ")
  if (!is.null(key)) {
    # Explicitly requested profiles must resolve; never silently fall back to
    # `species` (that could run a different organism than requested).
    matched <- find_profile_key(profiles, key)
    if (is.null(matched)) {
      stop(sprintf("Explicit organism profile '%s' is not defined in workflow/organisms.yaml. Known profiles: %s.",
                   key, known))
    }
  } else {
    matched <- find_profile_key(profiles, species)
    if (is.null(matched)) {
      stop(sprintf("Cannot resolve organism profile for species='%s'. Known profiles: %s. Set `organism:` in config/config.yaml to one of them (or define a new profile in workflow/organisms.yaml).",
                   paste(as.character(species), collapse = ","), known))
    }
  }
  prof <- profiles[[matched]]
  if (!is.null(override$profile) && !is.null(profiles[[tolower(as.character(override$profile))]])) {
    override$profile <- NULL
  } else if (!is.null(override$profile)) {
    override$profile <- NULL
  }
  override$extends <- NULL
  prof$profile_key <- matched
  if (length(override)) prof <- deep_merge_lists(prof, override)
  if (is.null(prof$code) || !nzchar(as.character(prof$code))) prof$code <- matched
  prof$code <- tolower(as.character(prof$code))
  prof$aliases <- as.character(unlist(prof$aliases))
  prof$species_input <- if (is.null(species)) "" else as.character(species)
  prof
}

organism_cache_dir <- function(root, org) {
  file.path(root, "resources", "annotation_cache", as.character(org$code))
}

# Snakemake rules pass the fully resolved profile as base64-encoded JSON
# (--organism-profile-b64), so alternative --configfile runs use the same
# profile as the DAG.  Standalone script runs can omit it; the profile is then
# resolved from config/config.yaml + workflow/organisms.yaml.
decode_json_b64 <- function(s) {
  if (is.null(s) || !length(s) || !nzchar(as.character(s))) return(NULL)
  s <- as.character(s)[1]
  if (toupper(s) %in% c("TRUE", "FALSE", "NULL", "NA", "NONE")) return(NULL)
  if (!requireNamespace("base64enc", quietly = TRUE)) return(NULL)
  txt <- tryCatch(rawToChar(base64enc::base64decode(s)), error = function(e) NULL)
  if (is.null(txt)) return(NULL)
  tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE), error = function(e) NULL)
}

decode_organism_profile_b64 <- function(s) {
  decode_json_b64(s)
}

organism_from_cli <- function(args, root, species = NULL) {
  org <- decode_organism_profile_b64(args[["organism-profile-b64"]])
  if (!is.null(org)) return(org)
  resolve_organism(root, species, organism_override = args[["organism"]])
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

  install_legacy_plot_wrappers()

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
  source(file.path(root, "workflow", "scripts", "plot_utils.R"), local = FALSE)
  options(RTRANS_ROOT = root)
  install_legacy_compat()
  list(root = root, script_dir = script_dir, base_dir = script_dir,
       methods_file = methods_file, org_db = org_db)
}

# Thin wrapper around file.link() that falls back to a copy when hardlinks are
# not supported (e.g. different filesystems).
link_or_copy_file <- function(src, dst, overwrite = TRUE) {
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(dst)) {
    same <- isTRUE(file.info(dst)$size == file.info(src)$size) &&
      tryCatch(identical(tools::md5sum(src), tools::md5sum(dst)), error = function(e) FALSE)
    if (same) return(TRUE)
    unlink(dst)
  }
  ok <- suppressWarnings(file.link(src, dst))
  if (!isTRUE(ok) || !file.exists(dst)) {
    ok <- file.copy(src, dst, overwrite = TRUE)
  }
  isTRUE(ok) && file.exists(dst)
}

# Hidden scratch root for legacy working directories.  Legacy RTrans code
# writes everything into "<results>/~ <Model>, results"; keeping that tree out
# of the user-visible results folder avoids duplicate/confusing directories.
# Canonical per-step outputs are linked/copied into results/models/<slug>/...
legacy_scratch_root <- function(results_dir) {
  root <- file.path(results_dir, ".legacy")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  root
}

# Make root-level legacy inputs (CPMs.rds, CPMs.tsv, Startup.Data.rds) visible
# inside the scratch root for legacy functions that use Pars$results.dir.
ensure_legacy_root_links <- function(results_dir, scratch_root) {
  for (fname in c("CPMs.rds", "CPMs.tsv", "Startup.Data.rds")) {
    src <- file.path(results_dir, fname)
    dst <- file.path(scratch_root, fname)
    if (file.exists(src) && (!file.exists(dst) || file.info(dst)$size != file.info(src)$size)) {
      link_or_copy_file(src, dst)
    }
  }
  invisible(scratch_root)
}

# Read Startup.Data.rds and redirect Pars$results.dir to the hidden legacy
# scratch root so legacy steps work inside results/.legacy/.
read_startup <- function(results_dir) {
  results_dir <- normalizePath(results_dir, winslash = "/", mustWork = TRUE)
  f <- file.path(results_dir, "Startup.Data.rds")
  if (!file.exists(f)) stop("Startup.Data.rds not found in ", results_dir)
  sd <- readRDS(f)
  scratch <- legacy_scratch_root(results_dir)
  ensure_legacy_root_links(results_dir, scratch)
  sd$Pars$results.dir <- scratch
  sd$Pars$counts.dir <- sd$Pars$counts.dir
  sd$Completed.steps.file <- file.path(scratch, "Completed.steps.list")
  sd
}

# Compute the legacy working directory for a model, e.g.
# "<results>/.legacy/~ M1c vs M1b, results".
legacy_model_dir <- function(results_dir, model) {
  analysis_name <- Cleanup.Model.Name(model)
  file.path(legacy_scratch_root(results_dir), sprintf("~ %s, results", analysis_name))
}

# Serialize legacy steps of the same model: concurrent legacy functions share
# one working directory and overwrite each other's summary plots.
lock_owner_pid <- function(lock_dir) {
  f <- file.path(lock_dir, "owner.txt")
  if (!file.exists(f)) return(NA_integer_)
  txt <- tryCatch(readLines(f, warn = FALSE)[1], error = function(e) NA_character_)
  if (is.na(txt)) return(NA_integer_)
  suppressWarnings(as.integer(sub(".*pid=([0-9]+).*", "\\1", txt)))
}

pid_is_alive <- function(pid) {
  if (is.na(pid)) return(TRUE)
  if (dir.exists("/proc")) return(dir.exists(file.path("/proc", pid)))
  TRUE
}

acquire_dir_lock <- function(lock_dir, timeout = 7200, stale_after = 14400) {
  dir.create(dirname(lock_dir), recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()
  repeat {
    if (dir.create(lock_dir, showWarnings = FALSE)) {
      writeLines(sprintf("pid=%d time=%s", Sys.getpid(), format(Sys.time(), "%Y-%m-%dT%H:%M:%S")),
                 file.path(lock_dir, "owner.txt"))
      return(TRUE)
    }
    owner_pid <- lock_owner_pid(lock_dir)
    owner_file <- file.path(lock_dir, "owner.txt")
    mt <- file.info(lock_dir)$mtime
    stale <- (!is.na(mt) && difftime(Sys.time(), mt, units = "secs") > stale_after)
    if (!is.na(owner_pid) && !pid_is_alive(owner_pid)) stale <- TRUE
    # Fresh lock whose owner has not yet written owner.txt: wait unless very old
    if (!file.exists(owner_file) && !is.na(mt) &&
        difftime(Sys.time(), mt, units = "secs") < 60) stale <- FALSE
    if (stale) {
      unlink(lock_dir, recursive = TRUE, force = TRUE)
      next
    }
    if (difftime(Sys.time(), t0, units = "secs") > timeout) {
      stop("Timed out waiting for legacy step lock: ", lock_dir)
    }
    Sys.sleep(1)
  }
}

release_dir_lock <- function(lock_dir) {
  unlink(lock_dir, recursive = TRUE, force = TRUE)
  invisible(TRUE)
}

# Link/copy relative files from src_dir into dst_dir preserving subfolders.
relocate_relative_files <- function(src_dir, dst_dir, rel_files) {
  rel_files <- unique(as.character(rel_files))
  rel_files <- rel_files[nzchar(rel_files)]
  dir.create(dst_dir, recursive = TRUE, showWarnings = FALSE)
  done <- character()
  for (rel in rel_files) {
    src <- file.path(src_dir, rel)
    if (!file.exists(src) || dir.exists(src)) next
    dst <- file.path(dst_dir, rel)
    if (link_or_copy_file(src, dst)) done <- c(done, rel)
  }
  done
}

analysis_name_for_model <- function(model) {
  Cleanup.Model.Name(gsub("~", "", model, fixed = TRUE))
}

write_json_file <- function(x, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
}

# Record a step manifest next to its outputs.  File sizes are stored so that
# check_results.py / reports can detect truncated or replaced files.
write_manifest <- function(path, step, model = NULL, files = character(), extra = list()) {
  files_chr <- as.character(unlist(files, use.names = FALSE))
  files_chr <- files_chr[nzchar(files_chr)]
  base_dir <- dirname(path)
  sizes <- list()
  for (f in files_chr) {
    fp <- file.path(base_dir, f)
    if (file.exists(fp) && !dir.exists(fp)) {
      sz <- file.info(fp)$size
      if (!is.na(sz)) sizes[[f]] <- as.numeric(sz)
    }
  }
  payload <- c(list(
    step = step,
    model = model,
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    files = as.list(files_chr),
    file_sizes = sizes
  ), extra)
  write_json_file(payload, path)
  invisible(path)
}

# Remove old outputs of a step before a fresh run.  Prevents mixing files from
# previous runs with different configs (e.g. disabled features/methods still
# present on disk).  `keep` is an optional regex passed to grepl().
clean_output_dir <- function(dir, keep = NULL) {
  if (!dir.exists(dir)) return(invisible(character()))
  fs <- list.files(dir, all.files = TRUE, full.names = TRUE, no.. = TRUE)
  removed <- character()
  for (f in fs) {
    bn <- basename(f)
    if (!is.null(keep) && grepl(keep, bn)) next
    unlink(f, recursive = TRUE, force = TRUE)
    removed <- c(removed, bn)
  }
  invisible(removed)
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

# ---------------------------------------------------------------------------
# Visual compatibility wrappers for legacy enrichplot calls.
#
# Legacy RTrans plots pass up to 30-70 categories, long GO/pathway
# descriptions and fixed canvas sizes (12x7 in at 300 dpi).  The wrappers
# below wrap descriptions, cap the number of categories and slightly enlarge
# the legacy png.mod canvas for the affected plot types; the data written by
# the legacy steps are untouched.
# ---------------------------------------------------------------------------
install_legacy_plot_wrappers <- function() {
  if (isTRUE(getOption("rtrans.legacy.plot.wrappers", FALSE))) return(invisible(TRUE))
  if (!requireNamespace("enrichplot", quietly = TRUE)) return(invisible(FALSE))
  if (!exists("wrap_enrich_descriptions", mode = "function")) {
    root_guess <- getOption("RTRANS_ROOT", ".")
    pu <- file.path(root_guess, "workflow", "scripts", "plot_utils.R")
    if (file.exists(pu)) source(pu, local = FALSE)
  }

  # --- png.mod: enlarge canvases for crowded enrichplot panels -------------
  orig_png_mod <- get("png.mod", envir = globalenv())
  if (is.function(orig_png_mod)) {
    assign("png.mod", function(filename, width = 480, height = 480, pointsize = 12,
                               res = NA, units = "in", ...) {
      base <- basename(as.character(filename))
      if (grepl("\\[(barplot|dotplot|cneplot|heatplot|ridgeplot|enrichMap)\\]", base)) {
        width <- max(width, 12)
        height <- max(height, 9.5)
      } else if (grepl("\\[MS dotplot\\]", base)) {
        width <- max(width, 14)
        height <- max(height, 9.5)
      }
      orig_png_mod(filename = filename, width = width, height = height,
                   pointsize = pointsize, res = res, units = units, ...)
    }, envir = globalenv())
  }

  # --- barplot (enrichResult S4 method vs graphics::barplot) ---------------
  assign("barplot", function(height, ...) {
    if (methods::is(height, "enrichResult")) {
      args <- list(...)
      obj <- wrap_enrich_descriptions(height, width = 34, max_lines = 2)
      show <- if (!is.null(args$showCategory)) args$showCategory else 8L
      args$showCategory <- min(as.integer(show), 15L)
      if (is.null(args$font.size)) args$font.size <- 9 else args$font.size <- min(args$font.size, 9)
      args$label_format <- max(100, as.numeric(if (is.null(args$label_format)) 100 else args$label_format))
      f <- get("barplot.enrichResult", envir = asNamespace("enrichplot"))
      return(polish_enrich_plot(do.call(f, c(list(height = obj), args)), base_size = 9))
    }
    graphics::barplot(height, ...)
  }, envir = globalenv())

  # --- dotplot --------------------------------------------------------------
  assign("dotplot", function(object, ...) {
    args <- list(...)
    if (methods::is(object, "compareClusterResult")) {
      obj <- wrap_enrich_descriptions(object, width = 34, max_lines = 2)
      show <- if (!is.null(args$showCategory)) args$showCategory else 15L
      args$showCategory <- min(as.integer(show), 20L)
      p <- tryCatch(do.call(enrichplot::dotplot, c(list(object = obj), args)),
                    error = function(e) do.call(enrichplot::dotplot, c(list(object = object), args)))
      return(polish_enrich_plot(p, base_size = 9))
    }
    if (methods::is(object, "enrichResult") || methods::is(object, "gseaResult")) {
      obj <- wrap_enrich_descriptions(object, width = 36, max_lines = 2)
      show <- if (!is.null(args$showCategory)) args$showCategory else 10L
      args$showCategory <- min(as.integer(show), 18L)
      args$label_format <- max(100, as.numeric(if (is.null(args$label_format)) 100 else args$label_format))
      p <- tryCatch(do.call(enrichplot::dotplot, c(list(object = obj), args)),
                    error = function(e) do.call(enrichplot::dotplot, c(list(object = object), args)))
      return(polish_enrich_plot(p, base_size = 9))
    }
    do.call(enrichplot::dotplot, c(list(object = object), args))
  }, envir = globalenv())

  # --- cnetplot -------------------------------------------------------------
  assign("cnetplot", function(x, ...) {
    args <- list(...)
    if (methods::is(x, "enrichResult") || methods::is(x, "gseaResult")) {
      obj <- wrap_enrich_descriptions(x, width = 28, max_lines = 2)
      show <- if (!is.null(args$showCategory)) args$showCategory else 5L
      args$showCategory <- min(as.integer(show), 5L)
      if (is.null(args$node_label_size)) args$node_label_size <- 2.6
      p <- tryCatch(do.call(enrichplot::cnetplot, c(list(x = obj), args)),
                    error = function(e) do.call(enrichplot::cnetplot, c(list(x = x), args)))
      return(p)
    }
    do.call(enrichplot::cnetplot, c(list(x = x), args))
  }, envir = globalenv())

  # --- emapplot -------------------------------------------------------------
  assign("emapplot", function(x, ...) {
    args <- list(...)
    if (methods::is(x, "enrichResult") || methods::is(x, "gseaResult") ||
        methods::is(x, "compareClusterResult")) {
      obj <- wrap_enrich_descriptions(x, width = 28, max_lines = 2)
      # termsim is keyed by Description; recompute it after wrapping labels
      if (exists("pairwise_termsim", mode = "function")) {
        obj <- tryCatch(pairwise_termsim(obj), error = function(e) x)
      }
      show <- if (!is.null(args$showCategory)) args$showCategory else 15L
      args$showCategory <- min(as.integer(show), 15L)
      args2 <- args
      if (is.null(args2$cex_label_category)) args2$cex_label_category <- 0.7
      if (is.null(args2$cex_label_gene)) args2$cex_label_gene <- 0.45
      args2$cex_label_category <- min(as.numeric(args2$cex_label_category), 0.8)
      args2$cex_label_gene <- min(as.numeric(args2$cex_label_gene), 0.5)
      p <- tryCatch(do.call(enrichplot::emapplot, c(list(x = obj), args2)),
                    error = function(e) tryCatch(
                      do.call(enrichplot::emapplot, c(list(x = obj), args)),
                      error = function(e2) NULL))
      if (!is.null(p)) return(p)
      return(NULL)
    }
    do.call(enrichplot::emapplot, c(list(x = x), args))
  }, envir = globalenv())

  # --- heatplot -------------------------------------------------------------
  assign("heatplot", function(x, ...) {
    args <- list(...)
    if (methods::is(x, "enrichResult") || methods::is(x, "gseaResult")) {
      obj <- wrap_enrich_descriptions(x, width = 32, max_lines = 2)
      show <- if (!is.null(args$showCategory)) args$showCategory else 15L
      args$showCategory <- min(as.integer(show), 15L)
      args$label_format <- max(100, as.numeric(if (is.null(args$label_format)) 100 else args$label_format))
      p <- tryCatch(do.call(enrichplot::heatplot, c(list(x = obj), args)),
                    error = function(e) do.call(enrichplot::heatplot, c(list(x = x), args)))
      return(polish_enrich_plot(p, base_size = 9))
    }
    do.call(enrichplot::heatplot, c(list(x = x), args))
  }, envir = globalenv())

  # --- ridgeplot ------------------------------------------------------------
  assign("ridgeplot", function(x, ...) {
    args <- list(...)
    if (methods::is(x, "gseaResult") || methods::is(x, "enrichResult")) {
      obj <- wrap_enrich_descriptions(x, width = 34, max_lines = 2)
      show <- if (!is.null(args$showCategory)) args$showCategory else 15L
      args$showCategory <- min(as.integer(show), 15L)
      args$label_format <- max(100, as.numeric(if (is.null(args$label_format)) 100 else args$label_format))
      p <- tryCatch(do.call(enrichplot::ridgeplot, c(list(x = obj), args)),
                    error = function(e) do.call(enrichplot::ridgeplot, c(list(x = x), args)))
      return(p)
    }
    do.call(enrichplot::ridgeplot, c(list(x = x), args))
  }, envir = globalenv())

  options(rtrans.legacy.plot.wrappers = TRUE)
  invisible(TRUE)
}
