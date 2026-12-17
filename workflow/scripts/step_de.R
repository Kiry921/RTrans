#!/usr/bin/env Rscript
# Rule: de -- differential expression / GLM analysis for one model.
# Wraps legacy Analyze.GLM() and exports canonical artifacts under
# results/models/<slug>/de/.
#
# Usage:
#   Rscript workflow/scripts/step_de.R --root <root> --results-dir results \
#       --species human --model "M1c vs M1b" --slug m1c_vs_m1b [--excel true]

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
model <- args[["model"]]
slug <- args[["slug"]]
if (is.null(model) || is.null(slug)) stop("--model and --slug are required")
excel <- cli_flag(args, "excel", default = TRUE)

log_msg("de", sprintf("Model '%s' (slug=%s)", model, slug))
leg <- load_legacy(root, species)
sd <- read_startup(results_abs)

# Apply optional parameter overrides from the Snakemake config (future home of
# all legacy Pars overrides). For now only the Excel results flag is wired.
analysis <- Analyze.GLM(
  sd,
  model,
  script.dir = leg$script_dir,
  base.dir = leg$base_dir,
  current.dir = leg$root,
  Create.Excel.results = excel,
  verbose = FALSE
)

analysis_name <- analysis_name_for_model(model)
legacy_dir <- legacy_model_dir(results_abs, model)
de_rds <- file.path(legacy_dir, "DE.results.rds")
if (!file.exists(de_rds)) stop("Analyze.GLM() finished without DE.results.rds in ", legacy_dir)

de_pkg <- sd$Pars$DE.package
combined_src <- file.path(legacy_dir, sprintf("%s_%s_combined.txt", analysis_name, de_pkg))
if (!file.exists(combined_src)) {
  candidates <- list.files(legacy_dir, pattern = "_combined\\.txt$", full.names = TRUE)
  if (length(candidates)) {
    combined_src <- candidates[1]
  } else {
    stop("Combined DE table not found in ", legacy_dir)
  }
}

out_dir <- file.path(results_abs, "models", slug, "de")
clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dst_tsv <- file.path(out_dir, "de_results.tsv")
dst_rds <- file.path(out_dir, "de_results.rds")
ok <- file.copy(combined_src, dst_tsv, overwrite = TRUE)
if (!ok) stop("Failed to copy ", combined_src, " -> ", dst_tsv)
ok <- file.copy(de_rds, dst_rds, overwrite = TRUE)
if (!ok) stop("Failed to copy ", de_rds, " -> ", dst_rds)

xlsx_files <- list.files(legacy_dir, pattern = "\\.xlsx$", full.names = TRUE)
log_msg("de", sprintf("Done. Canonical outputs in %s", out_dir))

write_manifest(
  file.path(out_dir, "de.manifest.json"),
  step = "de",
  model = model,
  files = c("de_results.tsv", "de_results.rds"),
  extra = list(
    slug = slug,
    analysis_name = analysis_name,
    legacy_dir = legacy_dir,
    de_package = de_pkg,
    main_test = as.character(analysis$Main.test),
    excel_files = as.list(basename(xlsx_files))
  )
)
