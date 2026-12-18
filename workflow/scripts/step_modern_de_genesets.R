#!/usr/bin/env Rscript
# Rule: modern_de_genesets -- stage 3 of modern_de (issue #9).
# Runs fgsea/GSVA/ssGSEA using the design state and DE tables/state.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = FALSE)

design_state <- modern_de_read_state(ctx$state_dir, "design")
modern_de_assert_state(design_state, "design", ctx$model, ctx$slug)
de_state <- modern_de_read_state(ctx$state_dir, "de")
modern_de_assert_state(de_state, "de", ctx$model, ctx$slug)
modern_de_genesets_stage(ctx, design_state, de_state)
