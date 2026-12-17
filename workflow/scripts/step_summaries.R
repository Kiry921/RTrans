#!/usr/bin/env Rscript
# Rule: summaries -- cross-model summary reports (legacy
# Summarize.results.by.Analyses.groups()).

args <- parse_cli()
if (length(args) == 0) stop("No arguments supplied")

root <- normalizePath(args[["root"]], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))

results_dir <- args[["results-dir"]]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- args[["species"]]

log_msg("summaries", "Loading legacy RTrans methods...")
leg <- load_legacy(root, species)
sd <- read_startup(results_abs)

t0 <- Sys.time()
log_msg("summaries", "Running Summarize.results.by.Analyses.groups()...")
res <- Summarize.results.by.Analyses.groups(sd, joint.GLM.results = TRUE, include.with.spaces = TRUE)

all_files <- list.files(results_abs, recursive = TRUE, full.names = FALSE)
all_files <- all_files[!grepl("^models(/|$)", all_files)]
info <- file.info(file.path(results_abs, all_files))
changed <- all_files[!is.na(info$mtime) & info$mtime >= (t0 - 1)]
log_msg("summaries", sprintf("Done: %d files created/updated", length(changed)))

write_manifest(
  file.path(results_abs, "summaries.manifest.json"),
  step = "summaries",
  files = as.list(changed),
  extra = list(species = species)
)
