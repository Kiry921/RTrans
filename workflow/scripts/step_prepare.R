#!/usr/bin/env Rscript
# Rule: prepare
# Runs legacy Prepare(): reads parameters/counts, normalizes expression, builds
# Startup.Data.rds and CPM tables in the results directory.
#
# Usage:
#   Rscript workflow/scripts/step_prepare.R --root <project_root> \
#       --parameters <RTrans.parameters.xlsx> --results-dir results \
#       --species human [--excel true|false]

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
args <- parse_cli(.argv)
if (length(args) == 0) stop("No arguments supplied")

results_dir <- args[["results-dir"]]
if (is.null(results_dir)) stop("--results-dir is required")
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) {
  norm_path(results_dir)
} else {
  norm_path(root, results_dir)
}
dir.create(results_abs, recursive = TRUE, showWarnings = FALSE)

parameters <- args[["parameters"]]
if (is.null(parameters)) stop("--parameters is required")
parameters_abs <- if (grepl("^(/|[A-Za-z]:)", parameters)) {
  norm_path(parameters)
} else {
  norm_path(root, parameters)
}
if (!file.exists(parameters_abs)) stop("Parameters workbook not found: ", parameters_abs)

species <- args[["species"]]
if (is.null(species)) stop("--species is required")
excel <- cli_flag(args, "excel", default = TRUE)
disable_biomart <- if (is.null(args[["disable-biomart"]])) NULL else cli_flag(args, "disable-biomart", default = FALSE)

log_msg("prepare", "Loading legacy RTrans methods...")
leg <- load_legacy(root, species)

# Prepare() calls Read.Parameters() internally. Intercept it to redirect outputs
# to the Snakemake-managed results directory and to apply CLI overrides.
.orig_Read.Parameters <- Read.Parameters
Read.Parameters <- function(...) {
  p <- .orig_Read.Parameters(...)
  p$results.dir <- results_abs
  if (!is.null(disable_biomart)) p$disable.biomaRt <- disable_biomart
  # pathviewmod (legacy bundled fork) is unavailable in the modern environment;
  # fall back to stock Bioconductor pathview.
  if (isTRUE(p$Pathway.Visualization___CPM.aware)) p$Pathway.Visualization___CPM.aware <- FALSE
  p
}

log_msg("prepare", "Running Prepare() for species=", species,
        ", parameters=", parameters_abs, ", results=", results_abs)
Startup.Data <- Prepare(
  Parameters.xlsx.file.name = parameters_abs,
  write.CPM.tables = TRUE,
  script.dir = leg$script_dir,
  base.dir = leg$base_dir,
  current.dir = leg$root,
  disable.excel = !excel,
  emit.package.message = FALSE
)

startup_rds <- file.path(results_abs, "Startup.Data.rds")
cpm_tsv <- file.path(results_abs, "CPMs.tsv")
if (!file.exists(startup_rds)) stop("Prepare() finished without creating Startup.Data.rds")
if (!file.exists(cpm_tsv)) warning("CPMs.tsv was not created by Prepare()")

models <- as.character(Startup.Data$Pars$Models.to.Test)
log_msg("prepare", "Models to test: ", paste(models, collapse = " | "))
log_msg("prepare", "Preparing completed successfully.")

files <- intersect(c("Startup.Data.rds", "CPMs.tsv", "CPMs.rds"), list.files(results_abs))
write_manifest(
  file.path(results_abs, "prepare.manifest.json"),
  step = "prepare",
  files = files,
  extra = list(
    species = species,
    models = as.list(models),
    startup_hash = Startup.Data$Startup.hashmd5,
    parameters_file = parameters_abs
  )
)
