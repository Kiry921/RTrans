#!/usr/bin/env Rscript
# Generic wrapper around legacy per-model RTrans step functions.
# Runs one step for one model and writes a manifest with produced files.
#
# Usage:
#   Rscript workflow/scripts/step_legacy.R --root <root> --results-dir results \
#       --species human --model "M1c vs M1b" --slug m1c_vs_m1b \
#       --step <heatmaps|indetails|enrichment|kegg_viz|profile|summaries|wgcna> \
#       [--db <go|kegg|reactome|disease_ontology|wikipathways|disgenet|ncg|topgo|topgo_enriched>] \
#       [--kind <classic|trends>]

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
step <- args[["step"]]
db <- args[["db"]]
kind <- args[["kind"]]
if (any(vapply(list(model, slug, step), is.null, logical(1)))) {
  stop("--model, --slug and --step are required")
}

log_msg(step, sprintf("Model '%s' (slug=%s)%s%s", model, slug,
                      if (!is.null(db)) paste0(", db=", db) else "",
                      if (!is.null(kind)) paste0(", kind=", kind) else ""))

leg <- load_legacy(root, species)
sd <- read_startup(results_abs)
# Use the freshly downloaded WikiPathways GMT (rule wikipathways_gmt) instead of
# the 2019-09-10 files bundled with legacy RTrans.
wp_gmt <- args[["wikipathways-gmt"]]
if (!is.null(wp_gmt) && nzchar(wp_gmt) && !(toupper(wp_gmt) %in% c("TRUE", "FALSE", "NULL", "NA"))) {
  if (!file.exists(wp_gmt)) stop("WikiPathways GMT file not found: ", wp_gmt)
  sd$Pars$WikiPathways.GMT.file <- normalizePath(wp_gmt, winslash = "/", mustWork = TRUE)
  log_msg(step, "Using current WikiPathways GMT: ", sd$Pars$WikiPathways.GMT.file)
}
legacy_dir <- legacy_model_dir(results_abs, model)
dir.create(legacy_dir, recursive = TRUE, showWarnings = FALSE)

step_key <- step
if (step == "enrichment") {
  if (is.null(db)) stop("--db is required for enrichment")
  if (db == "topgo") {
    step_key <- "enrichment_topgo"
  } else {
    if (is.null(kind)) stop("--kind is required for enrichment (except db=topgo)")
    step_key <- paste0("enrichment_", db, "_", kind)
  }
} else if (step == "profile") {
  if (is.null(db)) stop("--db is required for profile")
  step_key <- paste0("profile_", db)
}

# Legacy steps for one model share the same working directory and overwrite
# shared summary plots; serialize them with a per-model directory lock.
lock_dir <- file.path(legacy_scratch_root(results_abs), ".locks", paste0(slug, ".lock"))
acquire_dir_lock(lock_dir)
on.exit(release_dir_lock(lock_dir), add = TRUE)

existing_before <- list_relative_files(legacy_dir)
t0 <- Sys.time()
res <- switch(
  step,
  heatmaps = {
    Create.Heatmaps(sd, GLM.model = model)
  },
  indetails = {
    inDetails(sd, GLM.model = model, verbose = FALSE,
              do.create.Heatmaps = isTRUE(sd$Pars$Create.heatmaps.for.inDetails.analyses),
              add.biotypes = sd$Pars$inDetails.additional.biotypes)
  },
  enrichment = {
    if (db == "topgo") {
      topGO.Enrichment(sd, GLM.model = model, GO.types = sd$Pars$topGO.enrichment.namespaces)
    } else {
      fn_names <- c(
        go = "GO", kegg = "KEGG", reactome = "Reactome",
        disease_ontology = "Disease_Ont", wikipathways = "WikiPathways",
        disgenet = "DisGeNET", ncg = "NCG"
      )
      if (!(db %in% names(fn_names))) stop("Unknown enrichment database: ", db)
      if (!(kind %in% c("classic", "trends"))) stop("Unknown enrichment kind: ", kind)
      fname <- sprintf("%s.%s.Enrichment", fn_names[[db]], kind)
      fn <- get(fname, mode = "function")
      if (db == "go") {
        fn(sd, GLM.model = model, GO.types = c("BP", "CC", "MF"))
      } else {
        fn(sd, GLM.model = model)
      }
    }
  },
  kegg_viz = {
    KEGG.Pathways.Visualization(sd, GLM.model = model)
  },
  profile = {
    switch(
      db,
      go = GO.Expression.Profiles.Custom(sd, GLM.model = model),
      kegg = KEGG.Expression.Profiles.Custom(sd, GLM.model = model),
      reactome = Reactome.Expression.Profiles.Custom(sd, GLM.model = model),
      topgo = topGO.Expression.Profiles.Custom(
        sd, GLM.model = model,
        GO.type = sd$Pars$topGO_centric.expression.profiles__namespace),
      topgo_enriched = topGO.Expression.Profiles.Enriched(
        sd, GLM.model = model,
        GO.type = sd$Pars$topGO_centric.expression.profiles.for.enriched.terms__namespace),
      stop("Unknown profile database: ", db)
    )
  },
  summaries = {
    Summarize.results.by.Analyses.groups(sd, joint.GLM.results = TRUE, include.with.spaces = TRUE)
  },
  wgcna = {
    if (is.null(sd$WGCNA.schema) || !nrow(sd$WGCNA.schema)) {
      stop("WGCNA groups sheet is not defined; WGCNA step is unavailable")
    }
    WGCNA.groups <- colnames(sd$WGCNA.schema)[-1]
    Perform.WGCNA(sd, WGCNA.groups[1])
  },
  stop("Unknown step: ", step)
)

existing_after <- list_relative_files(legacy_dir)
produced <- setdiff(existing_after, existing_before)
# Files overwritten by the step keep their names; include files modified since t0.
info <- file.info(file.path(legacy_dir, existing_after))
modified <- existing_after[!is.na(info$mtime) & info$mtime >= (t0 - 1)]
produced <- unique(c(produced, modified))

out_dir <- file.path(results_abs, "models", slug, step_key)
# Replace the canonical folder contents with this run's outputs so files from
# previous runs/configs cannot be mixed into reports.
clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
manifest_path <- file.path(out_dir, paste0(step_key, ".manifest.json"))
# Place real files (including subfolders) into the canonical step directory;
# legacy scratch keeps its own copies for downstream legacy steps.
relocated <- relocate_relative_files(legacy_dir, out_dir, produced)
log_msg(step_key, sprintf("Done: %d files produced in legacy dir %s (%d linked into %s)",
                          length(produced), legacy_dir, length(relocated), out_dir))

write_manifest(
  manifest_path,
  step = step_key,
  model = model,
  files = as.list(relocated),
  extra = list(
    slug = slug,
    n_files = length(relocated),
    status = if (length(relocated)) "ok" else "empty",
    legacy_dir_rel = sub(paste0("^", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", results_abs), "/?"), "",
                         normalizePath(legacy_dir, winslash = "/", mustWork = FALSE)),
    db = if (is.null(db)) NULL else db,
    kind = if (is.null(kind)) NULL else kind
  )
)
