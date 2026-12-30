# Shared helpers for RTrans Snakemake rule scripts.
# All scripts are executed from the project root (or receive --root).
# Requires the jsonlite package; annotation.R is sourced by load_legacy().
if (!exists("log_msg", mode = "function")) {
  # placeholder so annotation.R can be sourced standalone if ever needed
}

# Canonical design-spec helpers (issue #30): formula/contrast normalization,
# paired-design resolution, design rank and effect estimability.
if (!exists("design_matrix_info", mode = "function")) {
  .design_spec_path <- if (exists("root", inherits = TRUE)) {
    file.path(root, "workflow", "scripts", "design_spec.R")
  } else {
    file.path("workflow", "scripts", "design_spec.R")
  }
  if (!file.exists(.design_spec_path)) {
    stop("design_spec.R not found: ", .design_spec_path)
  }
  source(.design_spec_path, local = FALSE)
  rm(.design_spec_path)
}

# Shared localization helper (issue #50): en default, ru selectable.
if (!exists("rtrans_t", mode = "function")) {
  .i18n_path <- if (exists("root", inherits = TRUE)) {
    file.path(root, "workflow", "scripts", "i18n.R")
  } else {
    file.path("workflow", "scripts", "i18n.R")
  }
  if (file.exists(.i18n_path)) {
    source(.i18n_path, local = FALSE)
  }
  rm(.i18n_path)
}

# Shared sensitive-metadata redaction helper (issue #52).
if (!exists("rtrans_redaction_from_args", mode = "function")) {
  .redaction_path <- if (exists("root", inherits = TRUE)) {
    file.path(root, "workflow", "scripts", "report_redaction.R")
  } else {
    file.path("workflow", "scripts", "report_redaction.R")
  }
  if (file.exists(.redaction_path)) {
    source(.redaction_path, local = FALSE)
  }
  rm(.redaction_path)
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

# covr's annotation-coverage gate runs tests/test_annotation_coverage.R only;
# MSigDB species resolution is exercised by tests/test_modern_de_stages.R and
# tests/test_enrichplot_inputs.R.
# nocov start
# ---------------------------------------------------------------------------
# MSigDB species resolution (issue #65)
# ---------------------------------------------------------------------------
# Canonical species key -> accepted aliases (profile codes, common and
# scientific names).  The canonical key is recorded in manifests/cache keys;
# msigdb_species_msigdbr_arg() maps it to a value accepted by msigdbr()
# (scientific names for species where babelgene/msigdbr reject short common
# aliases such as "worm" or "fly").
msigdb_species_alias_map <- function() {
  list(
    human = c("human", "hsa", "hs", "hsapiens", "homo sapiens", "homo_sapiens"),
    mouse = c("mouse", "mmu", "mmusculus", "mus musculus", "mus_musculus",
              "house mouse"),
    rat = c("rat", "rno", "rnorvegicus", "rattus norvegicus", "rattus_norvegicus",
            "brown rat", "norway rat"),
    fly = c("fly", "fruitfly", "fruit fly", "dme", "dmel",
            "drosophila melanogaster", "drosophila_melanogaster"),
    zebrafish = c("zebrafish", "zebra fish", "zebra danio", "leopard danio",
                  "dre", "danio rerio", "danio_rerio"),
    worm = c("worm", "cel", "celegans", "caenorhabditis elegans",
             "caenorhabditis_elegans", "nematode"),
    chimp = c("chimp", "chimpanzee", "ptr", "pan troglodytes", "pan_troglodytes"),
    pig = c("pig", "swine", "ssc", "sus scrofa", "sus_scrofa"),
    cow = c("cow", "cattle", "bovine", "bta", "bos taurus", "bos_taurus"),
    dog = c("dog", "cfa", "canis lupus familiaris", "canis_lupus_familiaris"),
    chicken = c("chicken", "gga", "gallus gallus", "gallus_gallus"),
    macaque = c("macaque", "rhesus", "mcc", "macaca mulatta", "macaca_mulatta"),
    xenopus = c("xenopus", "frog", "xtr", "xenopus tropicalis", "xenopus_tropicalis"),
    anole = c("anole", "anolis", "anolis carolinensis", "anolis_carolinensis"),
    horse = c("horse", "equine", "eca", "equus caballus", "equus_caballus"),
    cat = c("cat", "fca", "felis catus", "felis_catus"),
    opossum = c("opossum", "monodelphis domestica", "monodelphis_domestica"),
    platypus = c("platypus", "ornithorhynchus anatinus", "ornithorhynchus_anatinus"),
    yeast = c("yeast", "sce", "saccharomyces cerevisiae", "saccharomyces_cerevisiae",
              "s. cerevisiae"),
    pombe = c("pombe", "schizosaccharomyces pombe", "schizosaccharomyces_pombe",
              "schizosaccharomyces pombe 972h-")
  )
}

msigdb_normalize_species_key <- function(sp) {
  if (is.null(sp) || !length(sp)) return("")
  x <- tolower(trimws(as.character(sp)[1]))
  if (is.na(x) || !nzchar(x)) return("")
  x <- gsub("[_-]+", " ", x)
  x <- gsub("\\s+", " ", x)
  x
}

msigdb_normalize_species <- function(sp) {
  key <- msigdb_normalize_species_key(sp)
  if (!nzchar(key)) return(NULL)
  aliases <- msigdb_species_alias_map()
  for (canon in names(aliases)) {
    vals <- vapply(aliases[[canon]], msigdb_normalize_species_key, character(1))
    if (key %in% vals) return(canon)
  }
  NULL
}

msigdb_species_msigdbr_arg <- function(canonical) {
  canon <- msigdb_normalize_species(canonical)
  if (is.null(canon)) {
    stop(sprintf("Unsupported MSigDB species '%s'", paste(as.character(canonical), collapse = ",")),
         call. = FALSE)
  }
  # Values accepted by msigdbr::msigdbr()/babelgene::species().
  switch(canon,
    human = "human",
    mouse = "mouse",
    rat = "rat",
    fly = "Drosophila melanogaster",
    zebrafish = "zebrafish",
    worm = "Caenorhabditis elegans",
    chimp = "Pan troglodytes",
    pig = "Sus scrofa",
    cow = "Bos taurus",
    dog = "Canis lupus familiaris",
    chicken = "Gallus gallus",
    macaque = "Macaca mulatta",
    xenopus = "Xenopus tropicalis",
    anole = "Anolis carolinensis",
    horse = "Equus caballus",
    cat = "Felis catus",
    opossum = "Monodelphis domestica",
    platypus = "Ornithorhynchus anatinus",
    yeast = "Saccharomyces cerevisiae",
    pombe = "Schizosaccharomyces pombe 972h-",
    stop(sprintf("Unsupported MSigDB species '%s'", canon), call. = FALSE)
  )
}

msigdb_supported_species <- function() sort(names(msigdb_species_alias_map()))

resolve_msigdb_species <- function(org, species = NULL) {
  if (is.null(org) || !is.list(org)) org <- list()
  ms_raw <- org$msigdb_species
  if (!is.null(ms_raw) && length(ms_raw) &&
      !is.na(ms_raw[[1L]]) && nzchar(trimws(as.character(ms_raw[[1L]])))) {
    raw <- as.character(ms_raw[[1L]])
    source <- "org$msigdb_species"
  } else if (!is.null(org$code) && length(org$code) &&
             !is.na(org$code[[1L]]) && nzchar(trimws(as.character(org$code[[1L]])))) {
    raw <- as.character(org$code[[1L]])
    source <- "org$code"
  } else if (!is.null(species) && length(species) &&
             !is.na(species[[1L]]) && nzchar(trimws(as.character(species[[1L]])))) {
    raw <- as.character(species[[1L]])
    source <- "species"
  } else {
    stop(paste0(
      "MSigDB species cannot be resolved: organism profile has no `msigdb_species` ",
      "and no recognizable profile code/species; refusing to silently default to human. ",
      "Supported species: ", paste(msigdb_supported_species(), collapse = ", ")),
      call. = FALSE)
  }
  canon <- msigdb_normalize_species(raw)
  if (is.null(canon)) {
    stop(sprintf(paste0(
      "Unsupported MSigDB species '%s' (from %s); refusing to silently default to human. ",
      "Supported species: %s"), raw, source,
      paste(msigdb_supported_species(), collapse = ", ")), call. = FALSE)
  }
  list(
    species = canon,
    requested = raw,
    source = source,
    msigdbr_species_arg = msigdb_species_msigdbr_arg(canon),
    database_mode = "msigdbr"
  )
}
# nocov end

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
  # Write to a sibling temp file first and replace the target atomically so a
  # failed write never truncates a previously valid manifest (issue #63).
  tmp <- tempfile(pattern = paste0(".", basename(path), ".tmp_"), tmpdir = dirname(path))
  on.exit(if (file.exists(tmp)) unlink(tmp, force = TRUE), add = TRUE)
  jsonlite::write_json(x, tmp, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  if (!file.exists(tmp)) stop("Failed to write temporary JSON file: ", tmp, call. = FALSE)
  backup <- NULL
  if (file.exists(path)) {
    backup <- tempfile(pattern = paste0(".", basename(path), ".bak_"), tmpdir = dirname(path))
    if (!file.rename(path, backup)) {
      stop("Failed to back up existing JSON file before replacing: ", path, call. = FALSE)
    }
  }
  if (!file.rename(tmp, path)) {
    if (!is.null(backup) && file.exists(backup)) file.rename(backup, path)
    stop("Failed to replace JSON file: ", path, call. = FALSE)
  }
  if (!is.null(backup) && file.exists(backup)) unlink(backup, force = TRUE)
  invisible(path)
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

# Transactional helpers are exercised by tests/test_modern_de_stages.R,
# tests/test_qc.R and tests/test_de_comparison.R; exclude them from the
# annotation-coverage covr gate which runs only test_annotation_coverage.R.
# nocov start
# ---------------------------------------------------------------------------
# Transactional output directories (issue #63).
#
# Output-producing R steps write into a staging directory (and, where used, a
# staging state directory) on the same filesystem.  Canonical outputs are
# untouched until stage_tx_commit() succeeds, so a failed rerun (validation
# error, missing input, model failure) preserves the previous valid outputs,
# manifests and RDS state.  Stale-file cleanup happens only during commit.
#
# Modes for out_dir:
#   * "replace": the whole canonical directory is swapped for the staging
#     directory on commit (used by complete output sets such as modern_de
#     design, qc and de_comparison).
#   * "merge":   only files written by the stage are promoted into the shared
#     canonical directory; files matching owned_patterns / owned_dirs from an
#     older run are removed on commit (used by modern_de DE/gene-sets/plots
#     stages that share results/models/<slug>/modern/).
#
# State directory modes: "none", "merge" (replace the stage's RDS file(s)) or
# "replace" (swap the whole state directory; used when design commits and
# stale downstream stage state must disappear).
# ---------------------------------------------------------------------------

stage_tx_rel_files <- function(root) {
  if (!dir.exists(root)) return(character())
  fs <- list.files(root, recursive = TRUE, full.names = FALSE,
                   all.files = TRUE, no.. = TRUE)
  if (!length(fs)) return(character())
  fs <- fs[!dir.exists(file.path(root, fs))]
  gsub("\\\\", "/", fs)
}

stage_tx_begin <- function(out_dir, state_dir = NULL, mode = c("replace", "merge"),
                           state_mode = c("none", "merge", "replace"),
                           owned_patterns = character(), owned_dirs = character()) {
  mode <- match.arg(mode)
  state_mode <- match.arg(state_mode)
  if (is.null(state_dir) && !identical(state_mode, "none")) {
    stop("stage_tx_begin: state_mode requires state_dir")
  }
  if (!is.null(state_dir) && identical(state_mode, "none")) {
    stop("stage_tx_begin: state_dir requires state_mode 'merge' or 'replace'")
  }
  out_dir <- gsub("\\\\", "/", as.character(out_dir)[1])
  dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)
  staging_out <- tempfile(pattern = paste0(".", basename(out_dir), ".tx_out_"),
                          tmpdir = dirname(out_dir))
  if (!dir.create(staging_out, recursive = TRUE, showWarnings = FALSE)) {
    stop("stage_tx_begin: cannot create staging directory: ", staging_out)
  }
  staging_state <- NULL
  if (!is.null(state_dir)) {
    state_dir <- gsub("\\\\", "/", as.character(state_dir)[1])
    dir.create(dirname(state_dir), recursive = TRUE, showWarnings = FALSE)
    staging_state <- tempfile(pattern = paste0(".", basename(state_dir), ".tx_state_"),
                              tmpdir = dirname(state_dir))
    if (!dir.create(staging_state, recursive = TRUE, showWarnings = FALSE)) {
      unlink(staging_out, recursive = TRUE, force = TRUE)
      stop("stage_tx_begin: cannot create staging state directory: ", staging_state)
    }
  }
  list(
    out_dir = out_dir,
    staging_out_dir = staging_out,
    state_dir = state_dir,
    staging_state_dir = staging_state,
    mode = mode,
    state_mode = state_mode,
    owned_patterns = as.character(owned_patterns),
    owned_dirs = as.character(owned_dirs),
    committed = FALSE
  )
}

stage_tx_abort <- function(tx) {
  if (is.null(tx) || !is.list(tx) || isTRUE(tx$committed)) return(invisible(FALSE))
  for (p in c(tx$staging_out_dir, tx$staging_state_dir)) {
    if (!is.null(p) && dir.exists(p)) unlink(p, recursive = TRUE, force = TRUE)
  }
  invisible(TRUE)
}

stage_tx_commit <- function(tx) {
  if (is.null(tx) || !is.list(tx)) stop("stage_tx_commit: invalid transaction")
  if (isTRUE(tx$committed)) return(invisible(tx))
  out_dir <- tx$out_dir
  staging_out <- tx$staging_out_dir
  state_dir <- tx$state_dir
  staging_state <- tx$staging_state_dir
  if (!dir.exists(staging_out)) {
    stop("stage_tx_commit: staging output directory is missing: ", staging_out, call. = FALSE)
  }
  dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)
  backup_root <- tempfile(pattern = paste0(".", basename(out_dir), ".tx_backup_"),
                          tmpdir = dirname(out_dir))
  if (!dir.create(backup_root, recursive = TRUE, showWarnings = FALSE)) {
    stop("stage_tx_commit: cannot create backup directory: ", backup_root, call. = FALSE)
  }
  actions <- list()
  backup_counter <- 0L
  next_backup <- function(tag) {
    backup_counter <<- backup_counter + 1L
    file.path(backup_root, sprintf("%s_%03d", tag, backup_counter))
  }
  record <- function(action) {
    actions[[length(actions) + 1L]] <<- action
  }
  place_file <- function(src, dst, tag = "file") {
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    bak <- NULL
    if (file.exists(dst) || dir.exists(dst)) {
      if (dir.exists(dst)) {
        stop("stage_tx_commit: cannot replace directory with file: ", dst, call. = FALSE)
      }
      bak <- next_backup(paste0(tag, "_bak"))
      if (!file.rename(dst, bak)) {
        stop("stage_tx_commit: failed to back up ", dst, call. = FALSE)
      }
    }
    record(list(type = "file", target = dst, source = src, backup = bak))
    if (!file.rename(src, dst)) {
      stop("stage_tx_commit: failed to move staged file into place: ", dst, call. = FALSE)
    }
  }
  replace_dir <- function(src, dst, tag = "dir") {
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    bak <- NULL
    if (file.exists(dst) || dir.exists(dst)) {
      bak <- next_backup(paste0(tag, "_bak"))
      if (!file.rename(dst, bak)) {
        stop("stage_tx_commit: failed to back up ", dst, call. = FALSE)
      }
    }
    record(list(type = "dir", target = dst, source = src, backup = bak))
    if (!is.null(src)) {
      if (!file.rename(src, dst)) {
        stop("stage_tx_commit: failed to move staged directory into place: ", dst, call. = FALSE)
      }
    }
  }
  remove_stale <- function(path) {
    if (!file.exists(path) || dir.exists(path)) return(invisible(NULL))
    bak <- next_backup("stale_bak")
    if (!file.rename(path, bak)) {
      stop("stage_tx_commit: failed to back up stale file: ", path, call. = FALSE)
    }
    record(list(type = "removed", target = path, source = NULL, backup = bak))
  }
  rollback <- function() {
    if (!length(actions)) return(invisible(NULL))
    for (i in rev(seq_along(actions))) {
      a <- actions[[i]]
      if (identical(a$type, "file") || identical(a$type, "dir")) {
        if (!is.null(a$source) && (file.exists(a$target) || dir.exists(a$target))) {
          unlink(a$target, recursive = TRUE, force = TRUE)
        }
        if (!is.null(a$backup) && (file.exists(a$backup) || dir.exists(a$backup))) {
          file.rename(a$backup, a$target)
        }
      } else if (identical(a$type, "removed")) {
        if (file.exists(a$target)) unlink(a$target, force = TRUE)
        if (!is.null(a$backup) && (file.exists(a$backup) || dir.exists(a$backup))) {
          file.rename(a$backup, a$target)
        }
      }
    }
    invisible(NULL)
  }
  tryCatch({
    if (identical(tx$mode, "replace")) {
      replace_dir(staging_out, out_dir, tag = "out")
    } else if (identical(tx$mode, "merge")) {
      new_rel <- stage_tx_rel_files(staging_out)
      owned_dirs <- sub("/+$", "", gsub("\\\\", "/", tx$owned_dirs))
      owned_dirs <- owned_dirs[nzchar(owned_dirs)]
      for (od in owned_dirs) {
        staged_od <- file.path(staging_out, od)
        replace_dir(if (dir.exists(staged_od)) staged_od else NULL,
                    file.path(out_dir, od), tag = "owned_dir")
        prefix <- paste0(od, "/")
        new_rel <- new_rel[!startsWith(new_rel, prefix) & new_rel != od]
      }
      for (rel in new_rel) {
        src <- file.path(staging_out, rel)
        if (!file.exists(src) || dir.exists(src)) next
        place_file(src, file.path(out_dir, rel), tag = "out")
      }
      pats <- tx$owned_patterns
      pats <- pats[!is.na(pats) & nzchar(pats)]
      if (length(pats) && dir.exists(out_dir)) {
        existing <- list.files(out_dir, full.names = FALSE, recursive = FALSE,
                               all.files = FALSE, no.. = TRUE)
        existing <- existing[!dir.exists(file.path(out_dir, existing))]
        stale <- unique(unlist(lapply(pats, function(p) existing[grepl(p, existing)])))
        stale <- setdiff(stale, new_rel)
        for (rel in stale) remove_stale(file.path(out_dir, rel))
      }
    } else {
      stop("stage_tx_commit: unsupported out_dir mode: ", tx$mode, call. = FALSE)
    }
    if (identical(tx$state_mode, "replace")) {
      if (!dir.exists(staging_state)) {
        stop("stage_tx_commit: staging state directory is missing", call. = FALSE)
      }
      replace_dir(staging_state, state_dir, tag = "state")
    } else if (identical(tx$state_mode, "merge")) {
      state_rel <- stage_tx_rel_files(staging_state)
      for (rel in state_rel) {
        src <- file.path(staging_state, rel)
        if (!file.exists(src) || dir.exists(src)) next
        place_file(src, file.path(state_dir, rel), tag = "state")
      }
    }
  }, error = function(e) {
    try(rollback(), silent = TRUE)
    unlink(backup_root, recursive = TRUE, force = TRUE)
    stop(e)
  })
  unlink(backup_root, recursive = TRUE, force = TRUE)
  for (p in c(staging_out, staging_state)) {
    if (!is.null(p) && dir.exists(p)) unlink(p, recursive = TRUE, force = TRUE)
  }
  tx$committed <- TRUE
  invisible(tx)
}
# nocov end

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

# ---------------------------------------------------------------------------
# Paired / repeated-measures study design helpers (issue #22)
#
# Supported model: subject IDs are declared explicitly (config `paired:` ->
# subject_column) and modelled as a categorical fixed effect (subject
# blocking) in the design formula, e.g. `~ Subject + Condition`.  Random /
# correlated-block effects (e.g. limma duplicateCorrelation, mixed models) are
# NOT implemented and are rejected explicitly.  Contrasts target within-
# subject condition/time effects; subject fixed-effect coefficients are
# nuisance terms.
# ---------------------------------------------------------------------------
paired_config_normalize <- function(x) {
  inactive <- list(
    active = FALSE, subject_column = "", condition_column = "",
    design = "auto", subject_effect = "fixed"
  )
  if (is.null(x) || length(x) == 0L) return(inactive)
  if (!is.list(x) || is.null(names(x))) {
    stop("`paired` configuration must be a mapping such as `paired: {subject_column: Subject}`")
  }
  allowed <- c("subject_column", "condition_column", "design", "subject_effect")
  unknown <- setdiff(names(x), allowed)
  if (length(unknown)) {
    stop("unknown `paired` configuration key(s): ", paste(unknown, collapse = ", "))
  }
  sc <- x$subject_column
  if (is.null(sc) || !is.character(sc) || length(sc) != 1L || !nzchar(trimws(sc))) {
    stop("`paired.subject_column` is required and must be a non-empty string")
  }
  cc <- x$condition_column
  if (is.null(cc)) cc <- ""
  if (!is.character(cc) || length(cc) != 1L) {
    stop("`paired.condition_column` must be a string or null")
  }
  cc <- trimws(cc)
  design <- x$design
  if (is.null(design) || !length(design)) design <- "auto"
  design <- tolower(trimws(as.character(design)[1]))
  if (!(design %in% c("auto", "paired", "repeated_measures"))) {
    stop("`paired.design` must be one of: auto, paired, repeated_measures")
  }
  se <- x$subject_effect
  if (is.null(se) || !length(se)) se <- "fixed"
  se <- tolower(trimws(as.character(se)[1]))
  if (!identical(se, "fixed")) {
    stop("`paired.subject_effect`='", se, "' is not supported; only fixed subject effects are implemented",
         " (random/correlated blocking effects such as limma duplicateCorrelation are not implemented)")
  }
  list(
    active = TRUE, subject_column = trimws(sc), condition_column = cc,
    design = design, subject_effect = se
  )
}

paired_config_from_args <- function(args) {
  raw <- NULL
  if (!is.null(args[["paired-b64"]])) raw <- decode_json_b64(args[["paired-b64"]])
  if (is.null(raw)) raw <- list()
  paired_config_normalize(raw)
}

normalize_missing_token <- function(v) {
  v <- trimws(as.character(v))
  v[is.na(v) | !nzchar(v) | toupper(v) %in% c("NA", "NAN", "NULL", "N/A")] <- NA_character_
  v
}

paired_extract_sample_values <- function(samples, sample_ids, paired_cfg,
                                         error_on_missing_subject = TRUE,
                                         error_on_missing_condition = FALSE) {
  if (!isTRUE(paired_cfg$active)) {
    return(list(
      subject = NULL, condition = NULL, has_condition = FALSE,
      condition_column = "", subject_missing = character(),
      condition_missing = character()
    ))
  }
  if (!(paired_cfg$subject_column %in% colnames(samples))) {
    stop("paired.subject_column '", paired_cfg$subject_column,
         "' not found in sample table; available columns: ",
         paste(colnames(samples), collapse = ", "))
  }
  subject <- normalize_missing_token(samples[[paired_cfg$subject_column]])
  if (length(subject) != length(sample_ids)) {
    stop("internal error: subject column length does not match sample_ids")
  }
  missing_subj_ids <- sample_ids[is.na(subject)]
  if (isTRUE(error_on_missing_subject) && length(missing_subj_ids)) {
    stop("Paired design subject_column '", paired_cfg$subject_column,
         "' has missing/invalid subject ID(s) for sample(s): ",
         paste(utils::head(missing_subj_ids, 10), collapse = ", "))
  }
  condition <- NULL
  has_cond <- FALSE
  cond_col <- ""
  missing_cond_ids <- character()
  if (nzchar(paired_cfg$condition_column)) {
    cond_col <- paired_cfg$condition_column
    if (!(cond_col %in% colnames(samples))) {
      stop("paired.condition_column '", cond_col,
           "' not found in sample table; available columns: ",
           paste(colnames(samples), collapse = ", "))
    }
    condition <- normalize_missing_token(samples[[cond_col]])
    if (length(condition) != length(sample_ids)) {
      stop("internal error: condition column length does not match sample_ids")
    }
    has_cond <- TRUE
    missing_cond_ids <- sample_ids[is.na(condition)]
    if (isTRUE(error_on_missing_condition) && length(missing_cond_ids)) {
      stop("Paired design condition_column '", cond_col,
           "' has missing/invalid value(s) for sample(s): ",
           paste(utils::head(missing_cond_ids, 10), collapse = ", "))
    }
  }
  list(
    subject = subject, condition = condition, has_condition = has_cond,
    condition_column = cond_col, subject_missing = missing_subj_ids,
    condition_missing = missing_cond_ids
  )
}

paired_empty_subjects_df <- function() {
  data.frame(
    subject = character(), n_observations = integer(), n_conditions = integer(),
    conditions = character(), samples = character(), missing_conditions = character(),
    duplicate_conditions = character(), duplicate_samples = character(),
    n_missing_conditions = integer(), n_duplicate_cells = integer(),
    n_duplicate_samples = integer(), status = character(), notes = character(),
    stringsAsFactors = FALSE
  )
}

paired_empty_confounding_df <- function() {
  data.frame(
    subject_column = character(), variable = character(), n_subjects = integer(),
    n_levels = integer(), n_subjects_single_level = integer(),
    fraction_subjects_single_level = numeric(), n_levels_single_subject = integer(),
    fraction_levels_single_subject = numeric(), status = character(),
    note = character(), stringsAsFactors = FALSE
  )
}

paired_empty_summary_df <- function() {
  data.frame(
    subject_column = character(), condition_column = character(),
    requested_design = character(), subject_effect = character(),
    observed_design = character(), n_samples = integer(),
    n_missing_subject_ids = integer(), n_missing_condition_ids = integer(),
    n_subjects = integer(), n_conditions = integer(),
    min_observations_per_subject = integer(), max_observations_per_subject = integer(),
    n_singleton_subjects = integer(), n_subjects_missing_pair = integer(),
    n_missing_pair_cells = integer(), n_duplicate_cells = integer(),
    n_duplicate_samples = integer(), complete_paired = logical(),
    balanced = logical(), repeated_measures = logical(),
    complete_repeated_measures = logical(), subject_condition_confounded = logical(),
    subject_condition_confounding_status = character(),
    design_matches_requested = logical(), status = character(), issues = character(),
    notes = character(), stringsAsFactors = FALSE
  )
}

paired_effect_estimable <- function(design, cvec) {
  design_effect_estimable(design, cvec)
}

paired_diagnose_values <- function(sample_ids, subject, condition = NULL,
                                   condition_column = "", metadata = NULL,
                                   paired_cfg) {
  subject <- normalize_missing_token(subject)
  subj_col <- if (isTRUE(paired_cfg$active)) paired_cfg$subject_column else "subject"
  warnings_list <- list()
  add_pw <- function(code, target = "", metric = "", value = "",
                     threshold = "", message = "", explanation = "",
                     severity = "warning") {
    warnings_list[[length(warnings_list) + 1L]] <<- list(
      code = as.character(code)[1], target = as.character(target)[1],
      metric = as.character(metric)[1],
      value = if (is.null(value) || !length(value)) "" else paste(as.character(value), collapse = ","),
      threshold = as.character(threshold)[1], message = as.character(message)[1],
      explanation = as.character(explanation)[1], severity = as.character(severity)[1]
    )
    invisible(NULL)
  }

  miss_subj <- is.na(subject)
  n_missing_subject <- as.integer(sum(miss_subj))
  if (n_missing_subject > 0L) {
    miss_ids <- sample_ids[miss_subj]
    add_pw(
      "paired_subject_missing", target = paste(utils::head(miss_ids, 10), collapse = ","),
      metric = "n_missing_subject_ids", value = n_missing_subject,
      threshold = "0 missing subject IDs", severity = "warning",
      message = sprintf("Paired design subject_column '%s' has %d sample(s) with missing/invalid subject ID: %s.",
                        subj_col, n_missing_subject, paste(utils::head(miss_ids, 10), collapse = ", ")),
      explanation = "Missing subject IDs cannot be assigned to a subject fixed effect; modern_de fails explicitly and QC preserves samples without imputation."
    )
  }
  keep <- !miss_subj
  ids <- sample_ids[keep]
  subj <- as.character(subject[keep])
  has_cond <- !is.null(condition) && length(condition) == length(sample_ids)
  cond_col <- if (has_cond) condition_column else ""
  cond <- if (has_cond) normalize_missing_token(condition)[keep] else NULL
  missing_cond_ids <- if (has_cond) ids[is.na(cond)] else character()
  n_missing_cond <- as.integer(length(missing_cond_ids))
  if (n_missing_cond > 0L) {
    add_pw(
      "paired_condition_missing", target = paste(utils::head(missing_cond_ids, 10), collapse = ","),
      metric = "n_missing_condition_ids", value = n_missing_cond,
      threshold = "0 missing condition values", severity = "warning",
      message = sprintf("Paired design condition_column '%s' has %d sample(s) with missing value: %s.",
                        cond_col, n_missing_cond, paste(utils::head(missing_cond_ids, 10), collapse = ", ")),
      explanation = "Samples with missing condition values cannot be placed in a subject x condition cell; they remain in QC tables and paired completeness is evaluated on non-missing values."
    )
  }
  subjects <- sort(unique(subj))
  n_subjects <- as.integer(length(subjects))
  levels_cond <- if (has_cond) sort(unique(cond[!is.na(cond)])) else character()
  n_conditions <- as.integer(length(levels_cond))

  subject_rows <- list()
  for (s in subjects) {
    idx <- which(subj == s)
    s_ids <- ids[idx]
    row <- list(
      subject = s, n_observations = as.integer(length(idx)),
      n_conditions = NA_integer_, conditions = "",
      samples = paste(s_ids, collapse = ";"),
      missing_conditions = "", duplicate_conditions = "",
      duplicate_samples = "", n_missing_conditions = NA_integer_,
      n_duplicate_cells = 0L, n_duplicate_samples = 0L,
      status = "", notes = ""
    )
    if (has_cond) {
      cv <- cond[idx]
      tab <- table(cv[!is.na(cv)])
      obs_levels <- names(tab)
      row$n_conditions <- as.integer(length(obs_levels))
      row$conditions <- paste(obs_levels, collapse = ";")
      dup_levels <- names(tab)[as.integer(tab) > 1L]
      miss_levels <- setdiff(levels_cond, obs_levels)
      row$missing_conditions <- paste(miss_levels, collapse = ";")
      row$n_missing_conditions <- as.integer(length(miss_levels))
      row$duplicate_conditions <- paste(dup_levels, collapse = ";")
      row$n_duplicate_cells <- as.integer(length(dup_levels))
      dup_samples <- character()
      for (dl in dup_levels) {
        dl_ids <- s_ids[!is.na(cv) & cv == dl]
        dup_samples <- c(dup_samples, dl_ids)
        add_pw(
          "paired_duplicate_observation",
          target = paste0(subj_col, "=", s, ":", dl),
          metric = "n_samples_in_cell", value = length(dl_ids),
          threshold = "> 1 sample per subject x condition cell", severity = "warning",
          message = sprintf("Duplicate observation(s) for %s '%s' at condition '%s': %d samples (%s).",
                            subj_col, s, dl, length(dl_ids), paste(dl_ids, collapse = ", ")),
          explanation = "Multiple samples in one subject x condition cell are retained as separate observations (not aggregated/removed); review whether they are technical replicates or duplicated metadata."
        )
      }
      row$duplicate_samples <- paste(dup_samples, collapse = ";")
      row$n_duplicate_samples <- as.integer(length(dup_samples))
      na_ids <- s_ids[is.na(cv)]
      if (length(na_ids)) {
        row$notes <- paste0("samples with missing condition: ", paste(na_ids, collapse = ","))
      }
      if (length(miss_levels) && length(levels_cond) >= 2L) {
        add_pw(
          "paired_missing_pair", target = paste0(subj_col, "=", s),
          metric = "missing_condition_levels", value = length(miss_levels),
          threshold = "> 0 missing condition level(s) within subject", severity = "warning",
          message = sprintf("Subject '%s' has %d missing condition level(s): %s (observed: %s).",
                            s, length(miss_levels), paste(miss_levels, collapse = ", "),
                            if (length(obs_levels)) paste(obs_levels, collapse = ", ") else "none"),
          explanation = "Incomplete pairs/visits reduce within-subject information; samples are not imputed and the design is reported as unbalanced."
        )
      }
      if (length(dup_levels)) {
        row$status <- "duplicate_observation"
      } else if (length(miss_levels) && length(levels_cond) >= 2L) {
        row$status <- "missing_pair"
      } else if (length(obs_levels) <= 1L && length(levels_cond) >= 2L) {
        row$status <- "singleton"
      } else {
        row$status <- "complete"
      }
    } else {
      row$status <- if (length(idx) <= 1L) "singleton" else "repeated_subject"
    }
    subject_rows[[length(subject_rows) + 1L]] <- as.data.frame(row, stringsAsFactors = FALSE)
  }
  subjects_df <- if (length(subject_rows)) do.call(rbind, subject_rows) else paired_empty_subjects_df()

  n_missing_pair_cells <- if (has_cond) as.integer(sum(subjects_df$n_missing_conditions, na.rm = TRUE)) else NA_integer_
  n_subjects_missing_pair <- if (has_cond) as.integer(sum(subjects_df$n_missing_conditions > 0L, na.rm = TRUE)) else NA_integer_
  n_duplicate_cells <- if (has_cond) as.integer(sum(subjects_df$n_duplicate_cells, na.rm = TRUE)) else 0L
  n_duplicate_samples <- if (has_cond) as.integer(sum(subjects_df$n_duplicate_samples, na.rm = TRUE)) else 0L
  obs_counts <- subjects_df$n_observations
  n_singleton <- as.integer(sum(obs_counts <= 1L))
  min_obs <- if (n_subjects) as.integer(min(obs_counts)) else 0L
  max_obs <- if (n_subjects) as.integer(max(obs_counts)) else 0L
  repeated_measures <- isTRUE(max_obs > 2L || (has_cond && n_conditions > 2L))
  observed_design <- if (max_obs <= 1L) {
    "no_repeats"
  } else if (repeated_measures) {
    "repeated_measures"
  } else {
    "paired"
  }
  complete_paired <- isTRUE(
    has_cond && n_subjects > 0L && n_conditions == 2L && max_obs == 2L &&
      min_obs == 2L && n_missing_pair_cells == 0L && n_duplicate_cells == 0L
  )
  complete_repeated <- isTRUE(
    has_cond && n_subjects > 0L && n_conditions >= 2L && repeated_measures &&
      n_missing_pair_cells == 0L && n_duplicate_cells == 0L
  )
  balanced <- isTRUE(
    n_subjects > 0L && length(unique(obs_counts)) == 1L &&
      (!has_cond || (n_missing_pair_cells == 0L && n_duplicate_cells == 0L))
  )
  if (has_cond && n_subjects_missing_pair > 0L) {
    add_pw(
      "paired_unbalanced", target = subj_col, metric = "n_subjects_missing_pair",
      value = n_subjects_missing_pair,
      threshold = "> 0 subjects with incomplete condition set", severity = "warning",
      message = sprintf("%d of %d subject(s) have missing condition levels (%d missing subject x condition cell(s)).",
                        n_subjects_missing_pair, n_subjects, n_missing_pair_cells),
      explanation = "The design is unbalanced/missing pairs; complete-case fitting and the design matrix determine which effects remain estimable. No values are imputed."
    )
  }

  # ---- subject x metadata confounding / nesting ----------------------------
  conf_rows <- list()
  if (!is.null(metadata) && is.data.frame(metadata) && ncol(metadata) > 0L) {
    meta_keep <- metadata[keep, , drop = FALSE]
    for (v in colnames(meta_keep)) {
      vals <- normalize_missing_token(meta_keep[[v]])
      ok <- !is.na(vals) & nzchar(vals)
      n_subj_eval <- 0L
      n_single <- 0L
      level_to_subjects <- list()
      for (s in subjects) {
        vv <- unique(vals[subj == s & ok])
        if (!length(vv)) next
        n_subj_eval <- n_subj_eval + 1L
        if (length(vv) == 1L) n_single <- n_single + 1L
        for (x in vv) level_to_subjects[[x]] <- unique(c(level_to_subjects[[x]], s))
      }
      n_levels <- length(level_to_subjects)
      n_levels_single <- if (n_levels) as.integer(sum(vapply(level_to_subjects, length, integer(1)) == 1L)) else 0L
      frac_subj <- if (n_subj_eval) n_single / n_subj_eval else NA_real_
      frac_levels <- if (n_levels) n_levels_single / n_levels else NA_real_
      status <- if (n_subj_eval == 0L || n_levels == 0L) {
        "none"
      } else if (n_levels < 2L) {
        "constant"
      } else if (n_single == n_subj_eval) {
        "complete"
      } else if (n_single > 0L) {
        "partial"
      } else {
        "none"
      }
      note <- if (status == "constant") "constant variable across non-missing samples" else ""
      conf_rows[[length(conf_rows) + 1L]] <- data.frame(
        subject_column = subj_col, variable = v,
        n_subjects = as.integer(n_subj_eval), n_levels = as.integer(n_levels),
        n_subjects_single_level = as.integer(n_single),
        fraction_subjects_single_level = if (is.finite(frac_subj)) as.numeric(frac_subj) else NA_real_,
        n_levels_single_subject = as.integer(n_levels_single),
        fraction_levels_single_subject = if (is.finite(frac_levels)) as.numeric(frac_levels) else NA_real_,
        status = status, note = note, stringsAsFactors = FALSE
      )
      if (has_cond && identical(v, cond_col) && status == "complete") {
        add_pw(
          "paired_subject_condition_confounded",
          target = paste0(subj_col, " ~ ", v),
          metric = "fraction_subjects_single_level", value = round(frac_subj, 4),
          threshold = "== 1 (every subject observed at a single condition level)", severity = "warning",
          message = sprintf("Complete subject x condition confounding: every subject is observed at a single level of '%s' (%d/%d subjects).",
                            v, n_single, n_subj_eval),
          explanation = "With subject fixed effects, a within-subject condition that never varies within a subject is aliased with the subject terms; the paired contrast is not estimable."
        )
      } else if (has_cond && identical(v, cond_col) && status == "partial") {
        add_pw(
          "paired_partial_confounding",
          target = paste0(subj_col, " ~ ", v),
          metric = "fraction_subjects_single_level", value = round(frac_subj, 4),
          threshold = "0 < fraction < 1", severity = "info",
          message = sprintf("Partial subject x condition confounding: %d of %d subject(s) are observed at a single level of '%s' (fraction %.3f).",
                            n_single, n_subj_eval, v, frac_subj),
          explanation = "Subjects with a single condition level (missing pairs) contribute no within-subject contrast; the design may still be estimable for complete subjects."
        )
      } else if (status == "complete" && n_levels >= 2L) {
        add_pw(
          "paired_subject_variable_nested",
          target = paste0(subj_col, " ~ ", v),
          metric = "fraction_subjects_single_level", value = round(frac_subj, 4),
          threshold = "== 1 (variable constant within every subject)", severity = "info",
          message = sprintf("Variable '%s' is constant within every subject (between-subject variable); with subject fixed effects it is aliased with the subject terms.", v),
          explanation = "Between-subject metadata cannot be estimated jointly with subject fixed effects; use it only in models without subject blocking or interpret it as subject-level annotation."
        )
      } else if (status == "partial") {
        add_pw(
          "paired_subject_partial_confounding",
          target = paste0(subj_col, " ~ ", v),
          metric = "fraction_subjects_single_level", value = round(frac_subj, 4),
          threshold = "0 < fraction < 1", severity = "info",
          message = sprintf("Variable '%s' varies within only part of the subjects (%d/%d subjects have a single level).", v, n_single, n_subj_eval),
          explanation = "Partial within-subject variation may make subject-adjusted effects weak or non-estimable in subsets of subjects."
        )
      }
    }
  }
  conf_df <- if (length(conf_rows)) do.call(rbind, conf_rows) else paired_empty_confounding_df()
  cond_conf_row <- conf_df[conf_df$variable == cond_col, , drop = FALSE]
  cond_conf_status <- if (has_cond && nrow(cond_conf_row)) as.character(cond_conf_row$status[1]) else "not_assessed"
  subj_cond_confounded <- identical(cond_conf_status, "complete")

  design_matches <- isTRUE(
    paired_cfg$design == "auto" ||
      (paired_cfg$design == "paired" && observed_design == "paired") ||
      (paired_cfg$design == "repeated_measures" && observed_design == "repeated_measures")
  )
  if (!design_matches) {
    add_pw(
      "paired_design_mismatch", target = subj_col, metric = "observed_design",
      value = observed_design,
      threshold = sprintf("requested paired.design = %s", paired_cfg$design),
      severity = "warning",
      message = sprintf("Requested paired design '%s' does not match observed design '%s' (max observations per subject = %d).",
                        paired_cfg$design, observed_design, max_obs),
      explanation = "The configured design declaration is not changed automatically; review paired.design, duplicates and repeated observations."
    )
  }
  issues <- character()
  if (n_missing_subject > 0L) issues <- c(issues, "missing_subject_ids")
  if (n_missing_cond > 0L) issues <- c(issues, "missing_condition_values")
  if (subj_cond_confounded) issues <- c(issues, "subject_condition_confounded")
  if (has_cond && n_duplicate_cells > 0L) issues <- c(issues, "duplicate_observations")
  if (has_cond && n_subjects_missing_pair > 0L) issues <- c(issues, "missing_pairs")
  if (observed_design == "no_repeats") issues <- c(issues, "no_repeated_subjects")
  if (!design_matches) issues <- c(issues, "design_mismatch")
  status <- if (n_missing_subject > 0L) {
    "invalid_subject_ids"
  } else if (subj_cond_confounded) {
    "confounded"
  } else if (has_cond && n_duplicate_cells > 0L) {
    "duplicate_observations"
  } else if (has_cond && n_subjects_missing_pair > 0L) {
    "unbalanced"
  } else if (observed_design == "no_repeats") {
    "no_repeats"
  } else if (!design_matches) {
    "design_mismatch"
  } else {
    "ok"
  }
  notes <- character()
  if (n_subjects == 0L) notes <- c(notes, "no samples with valid subject IDs")
  if (!has_cond) notes <- c(notes, "no condition/time column configured; missing-pair and duplicate-cell diagnostics not evaluated")
  if (n_missing_cond > 0L) notes <- c(notes, sprintf("%d sample(s) with missing condition value", n_missing_cond))
  summary_df <- data.frame(
    subject_column = subj_col,
    condition_column = cond_col,
    requested_design = paired_cfg$design,
    subject_effect = paired_cfg$subject_effect,
    observed_design = observed_design,
    n_samples = as.integer(length(sample_ids)),
    n_missing_subject_ids = n_missing_subject,
    n_missing_condition_ids = n_missing_cond,
    n_subjects = n_subjects,
    n_conditions = n_conditions,
    min_observations_per_subject = min_obs,
    max_observations_per_subject = max_obs,
    n_singleton_subjects = n_singleton,
    n_subjects_missing_pair = if (has_cond) n_subjects_missing_pair else NA_integer_,
    n_missing_pair_cells = n_missing_pair_cells,
    n_duplicate_cells = n_duplicate_cells,
    n_duplicate_samples = n_duplicate_samples,
    complete_paired = complete_paired,
    balanced = balanced,
    repeated_measures = repeated_measures,
    complete_repeated_measures = complete_repeated,
    subject_condition_confounded = subj_cond_confounded,
    subject_condition_confounding_status = cond_conf_status,
    design_matches_requested = design_matches,
    status = status,
    issues = paste(issues, collapse = ";"),
    notes = paste(notes, collapse = "; "),
    stringsAsFactors = FALSE
  )
  list(summary = summary_df, subjects = subjects_df,
       confounding = conf_df, warnings = warnings_list,
       condition_column = cond_col)
}

paired_choose_condition_column <- function(paired_cfg, predictors,
                                           subject_column = NULL,
                                           contrast_factor = NULL) {
  if (!isTRUE(paired_cfg$active)) return("")
  if (nzchar(paired_cfg$condition_column)) return(paired_cfg$condition_column)
  if (is.null(subject_column)) subject_column <- paired_cfg$subject_column
  non_subj <- setdiff(as.character(predictors), subject_column)
  if (!is.null(contrast_factor) && nzchar(as.character(contrast_factor)[1]) &&
      contrast_factor %in% non_subj) {
    return(as.character(contrast_factor)[1])
  }
  if (length(non_subj) == 1L) return(non_subj)
  ""
}
