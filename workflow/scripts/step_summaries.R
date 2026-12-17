#!/usr/bin/env Rscript
# Rule: summaries -- cross-model summary reports (legacy
# Summarize.results.by.Analyses.groups()).
#
# Legacy code writes into Pars$results.dir; read_startup() points that to the
# hidden scratch root results/.legacy.  Files produced by the summary step are
# linked into the canonical results/summaries/ directory.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
args <- parse_cli(.argv)
if (length(args) == 0) stop("No arguments supplied")

results_dir <- args[["results-dir"]]
results_abs <- if (grepl("^(/|[A-Za-z]:)", results_dir)) norm_path(results_dir) else norm_path(root, results_dir)
species <- args[["species"]]

log_msg("summaries", "Loading legacy RTrans methods...")
leg <- load_legacy(root, species)
sd <- read_startup(results_abs)
scratch <- legacy_scratch_root(results_abs)

list_summary_candidates <- function(scratch_dir) {
  all <- list_relative_files(scratch_dir)
  if (!length(all)) return(character())
  first <- sub("/.*$", "", all)
  skip <- grepl("^~ ", first) | grepl("^\\.", first) |
    first %in% c("CPMs.rds", "CPMs.tsv", "Startup.Data.rds", "Completed.steps.list")
  all[!skip]
}

existing_before <- list_summary_candidates(scratch)
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)

t0 <- Sys.time()
log_msg("summaries", "Running Summarize.results.by.Analyses.groups()...")
res <- Summarize.results.by.Analyses.groups(sd, joint.GLM.results = TRUE, include.with.spaces = TRUE)

existing_after <- list_summary_candidates(scratch)
changed <- setdiff(existing_after, existing_before)
info <- file.info(file.path(scratch, existing_after))
modified <- existing_after[!is.na(info$mtime) & info$mtime >= (t0 - 1)]
changed <- unique(c(changed, modified))

out_dir <- file.path(results_abs, "summaries")
clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
relocated <- relocate_relative_files(scratch, out_dir, changed)
log_msg("summaries", sprintf("Done: %d files created/updated (%d linked into %s)",
                             length(changed), length(relocated), out_dir))

write_manifest(
  file.path(out_dir, "summaries.manifest.json"),
  step = "summaries",
  files = as.list(relocated),
  extra = list(
    species = species,
    n_files = length(relocated),
    status = if (length(relocated)) "ok" else "empty"
  )
)
