#!/usr/bin/env Rscript
# Rule: modern_de_de -- stage 2 of modern_de (issue #9).
# Runs DESeq2/apeglm, limma-voom, limma-trend and the two-sample descriptive
# log2FC table using the design state from modern_de_design.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_de_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = FALSE)

design_state <- modern_de_read_state(ctx$state_dir, "design")
modern_de_assert_state(design_state, "design", ctx$model, ctx$slug)
modern_de_de_stage(ctx, design_state)
