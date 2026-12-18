#!/usr/bin/env Rscript
# Rule: modern_de (final comparison/manifest stage, issue #9).
# Aggregates the design, DE, gene-set and plot stage states/manifests into the
# backward-compatible modern_de.manifest.json contract.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_manifest_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = FALSE)

design_state <- modern_de_read_state(ctx$state_dir, "design")
de_state <- modern_de_read_state(ctx$state_dir, "de")
genesets_state <- modern_de_read_state(ctx$state_dir, "genesets")
plots_state <- modern_de_read_state(ctx$state_dir, "plots")
modern_de_manifest_stage(ctx, design_state, de_state, genesets_state, plots_state)
